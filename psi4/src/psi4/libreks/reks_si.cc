/*
 * @BEGIN LICENSE
 *
 * Psi4: an open-source quantum chemistry software package
 *
 * Copyright (c) 2007-2025 The Psi4 Developers.
 *
 * The copyrights for code used from other parties are included in
 * the corresponding files.
 *
 * This file is part of Psi4.
 *
 * Psi4 is free software; you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, version 3.
 *
 * Psi4 is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License along
 * with Psi4; if not, write to the Free Software Foundation, Inc.,
 * 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
 *
 * @END LICENSE
 */

#include "reks_si.h"
#include "reks_si_types.h"
#include "reks_davidson.h"
#include "reks_math.h"
#include "reks_report.h"
#include "reks_report_level.h"
#include "reks_stage.h"
#include "reks_studio_eval.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace psi {
namespace reks {
namespace si {

using report::reports;

namespace {

/// Connected components of the SI configs under the pair-overlap graph (edges are pairs
/// with a nonempty overlap channel), numbered by the first index they claim, and the
/// in-cassette pair count of each row: row_ptr[i+1] - row_ptr[i] = pairs (i, j >= 0) the
/// cursor visits under K_indices[i].
std::vector<std::vector<int>> overlap_blocks(const studio::Cassette& si_cassette,
                                             std::vector<size_t>& row_ptr) {
    const int n = static_cast<int>(si_cassette.K_indices.size());
    std::vector<int> parent(n);
    for (int i = 0; i < n; ++i) parent[i] = i;
    auto find = [&parent](int x) {
        while (parent[x] != x) { parent[x] = parent[parent[x]]; x = parent[x]; }
        return x;
    };

    // Rows are walked in parallel into per-row pair counts and overlap partners; the
    // unions then run serially in row order.
    row_ptr.assign(static_cast<size_t>(n) + 1, 0);
    std::vector<std::vector<int>> partners(n);
    const studio::PairRowCursor cur0 = si_cassette.pair_cursor(0u);
#pragma omp parallel
    {
        studio::PairRowCursor cur = cur0;
#pragma omp for schedule(dynamic, 64)
        for (int i = 0; i < n; ++i) {
            cur.seek_row(si_cassette.K_indices[i]);
            size_t count = 0;
            while (cur.next()) {
                const int j = si_cassette.local_index(cur.key_j());
                if (j < 0) continue;
                ++count;
                if (cur.shape().n_overlap_ref != 0) partners[i].push_back(j);
            }
            row_ptr[i + 1] = count;
        }
    }
    for (int i = 0; i < n; ++i) {
        row_ptr[i + 1] += row_ptr[i];
        for (int j : partners[i]) {
            const int ri = find(i), rj = find(j);
            if (ri != rj) parent[ri] = rj;
        }
    }

    std::vector<std::vector<int>> comps;
    std::vector<int> comp_of(n, -1);
    for (int i = 0; i < n; ++i) {
        const int r = find(i);
        if (comp_of[r] < 0) {
            comp_of[r] = static_cast<int>(comps.size());
            comps.emplace_back();
        }
        comps[comp_of[r]].push_back(i);
    }
    return comps;
}

}  // namespace

std::vector<double> damping_arg_derivs(int n, int n_var, const double* inv_S, const double* e_cfg,
                                       const std::vector<double>& dH, const std::vector<double>& dS) {
    std::vector<double> de(static_cast<size_t>(n) * n_var, 0.0);
    for (int i = 0; i < n; ++i)
        for (int v = 0; v < n_var; ++v) {
            const size_t iv = static_cast<size_t>(i) * n_var + v;
            de[iv] = inv_S[i] * (dH[iv] - e_cfg[i] * dS[iv]);
        }
    return de;
}

ConfigWeights config_weights(const studio::Cassette& cassette, const studio::FONSnapshot& fons,
                             const std::vector<double>& E_L, const double* fon_cache,
                             const studio::coupling::CouplingPools* cp) {
    const int n = static_cast<int>(cassette.K_indices.size());
    ConfigWeights cw;
    cw.off.assign(static_cast<size_t>(n) + 1, 0);
    for (int i = 0; i < n; ++i)
        cw.off[i + 1] = cw.off[i] + cassette.config_microstate_writes(cassette.K_indices[i]).n;
    cw.C.assign(static_cast<size_t>(cw.off[n]), 0.0);
    cw.Hdiag.assign(static_cast<size_t>(n), 0.0);
    if (cp) {
        cw.S.assign(static_cast<size_t>(n), 0.0);
        cw.inv_S.assign(static_cast<size_t>(n), 0.0);
        cw.e_cfg.assign(static_cast<size_t>(n), 0.0);
    }
    // C_K holds C_L(K_i); compute_C_L sizes it on first touch per thread.
    thread_local std::vector<double> C_K;
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        const int K = cassette.K_indices[i];
        cassette.compute_C_L(K, fons, C_K, fon_cache);
        const studio::IntSpan Ls = cassette.config_microstate_writes(K);
        double* Ci = cw.C.data() + cw.off[i];
        double E = 0.0;
        for (int k = 0; k < Ls.n; ++k) {
            Ci[k] = C_K[Ls[k]];
            E += Ci[k] * E_L[Ls[k]];
        }
        cw.Hdiag[i] = E;
        if (!cp) continue;
        const double S_ii = studio::coupling::eval_pair_S(cassette.config_overlap_rows(K), *cp, fons, fon_cache);
        cw.S[i] = S_ii;
        cw.inv_S[i] = S_ii != 0.0 ? 1.0 / S_ii : 0.0;
        cw.e_cfg[i] = E * cw.inv_S[i];
    }
    return cw;
}

void build_hamiltonian_overlap(const studio::Reel&             reel,
                            const studio::Cassette&             si_cassette,
                            const studio::SelectorPacks&      packs,
                            const std::vector<double>&        E_L,
                            double                            hf_exchange_fraction,
                            SIHamiltonian&                    H,
                            BlockedMatrix&                    S,
                            const ActiveEriTiles*             active_eri) {
    si_cassette.prefetch(studio::CatalogFile::Need::couplings);
    const int n = static_cast<int>(si_cassette.K_indices.size());
    H.n = n;
    H.diag.assign(n, 0.0);
    H.inv_S.assign(n, 0.0);
    H.e_cfg.assign(n, 0.0);
    S.reset(n, overlap_blocks(si_cassette, H.row_ptr));
    H.blocks.reset(n, S.blocks);
    H.allocate_pairs();

    const studio::FONSnapshot& fons = reel.fon_state[si_cassette.sector()];

    // FON factors depend only on the snapshot, not on the config or pair.
    std::vector<double> fon_cache;
    studio::build_fon_cache(si_cassette.factor(), si_cassette.n_factor(),
                            si_cassette.fon_value(), si_cassette.fon_value_ref(),
                            fons, &f_interp, fon_cache);

    const studio::coupling::CouplingPools cp = si_cassette.coupling_pools();

    // Diagonal: H[i,i] = sum_L C_L(K_i) E_L, S[i,i] = the config's diagonal overlap rows,
    // e_i = H[i,i] / S[i,i] (0 at S[i,i] = 0).
    // At report level 4, norm_err = max_i |sum_L C_L(K_i) - S[i,i]| (H[i,i] at E_L = 1).
    ConfigWeights cw = config_weights(si_cassette, fons, E_L, fon_cache.data(), &cp);
    H.diag = std::move(cw.Hdiag);
    H.inv_S = std::move(cw.inv_S);
    H.e_cfg = std::move(cw.e_cfg);
    const bool check_norm = reports(4);
    double norm_err = 0.0;
    for (int i = 0; i < n; ++i) {
        const int c = S.block_of[i];
        const size_t ii = static_cast<size_t>(S.pos_of[i]) * S.dim(c) + S.pos_of[i];
        S.tile(c)[ii] = cw.S[i];
        H.blocks.tile(c)[ii] = H.diag[i];
        if (!check_norm) continue;
        double C_sum = 0.0;
        for (int k = cw.off[i]; k < cw.off[i + 1]; ++k) C_sum += cw.C[k];
        norm_err = std::max(norm_err, std::abs(C_sum - cw.S[i]));
    }
    if (check_norm)
        outfile->Printf("\n  SI overlap diagonal: max_K |sum_L C_L(K) - S_KK| = %.3e over %d configs\n",
                        norm_err, n);
    H.cfg_off = std::move(cw.off);
    H.cfg_C = std::move(cw.C);

    // Off-diagonals: one slot per in-cassette pair; damped pairs scale H_ij by
    // b50_factor(e_i - e_j), e_i = H.e_cfg[i].
    const bool b50_active = b50_live(hf_exchange_fraction);

    // The pair windows name microstates in the file's ids.
    const studio::FileLView<double> E_file(si_cassette, E_L);
    const studio::FileLView<int>    fock_row_file(si_cassette, reel.fock_act_row);
    const std::vector<double> x3 = studio::threeorb_values(
        cp, packs, fock_row_file.data(), reel.fock_act, si_cassette.n_active_orbitals());

    // One visit per pair, one window decode for both channels; writes disjoint
    // across iterations. Row lengths vary widely -- dynamic scheduling.
    int row_mismatch = 0;
    size_t n_intra = 0;
#pragma omp parallel
    {
        studio::PairRowCursor cur = si_cassette.pair_cursor(studio::PairRowCursor::kValues);
#pragma omp for schedule(dynamic, 8) reduction(max : row_mismatch) reduction(+ : n_intra)
        for (int i = 0; i < n; ++i) {
            const int c = S.block_of[i];
            const int b = S.dim(c);
            double* const tile = S.tile(c);
            double* const h_tile = H.blocks.tile(c);
            const size_t slot0 = H.row_ptr[i];
            size_t k = 0;
            cur.seek_row(si_cassette.K_indices[i]);
            while (cur.next()) {
                const int j = si_cassette.local_index(cur.key_j());
                if (j < 0) continue;

                const studio::coupling::PairShape& sh = cur.shape();
                const studio::coupling::PairValues& win = cur.values();
                double H_ij = studio::coupling::eval_pair_H(
                    win, cp, packs, fons, E_file.data(), x3.data(), *active_eri, fon_cache.data());

                if (b50_active && sh.damped) H_ij *= b50_factor(H.e_cfg[i] - H.e_cfg[j]);

                if (k < H.row_ptr[i + 1] - slot0) {
                    H.col[slot0 + k] = j;
                    H.val[slot0 + k] = H_ij;
                }
                ++k;

                // A pair inside one overlap block, overlap channel or not, enters the H tile.
                if (S.block_of[j] != c) continue;
                ++n_intra;
                const size_t ij = static_cast<size_t>(S.pos_of[i]) * b + S.pos_of[j];
                const size_t ji = static_cast<size_t>(S.pos_of[j]) * b + S.pos_of[i];
                h_tile[ij] = H_ij;
                h_tile[ji] = H_ij;

                // No overlap channel: the sum is the tile's preset 0.0.
                if (sh.n_overlap_ref == 0) continue;
                const double S_ij =
                    studio::coupling::eval_pair_S(win.overlap_ref, cp, fons, fon_cache.data());
                tile[ij] = S_ij;
                tile[ji] = S_ij;
            }
            if (k != H.row_ptr[i + 1] - slot0) row_mismatch = 1;
        }
    }
    if (row_mismatch)
        throw PSIEXCEPTION("reks::si::build_hamiltonian_overlap: a pair row visits a different "
                           "number of in-cassette pairs than the counting pass");
    H.n_intra = n_intra;
}

std::vector<double> PolarizerTables::active_block(const std::vector<double>& v) const {
    std::vector<double> G(static_cast<size_t>(n_active) * n_active, 0.0);
    span_to_block(v.data(), 1, n_active, G.data());
    return G;
}

PolarizerTables polarizer_walk(const studio::Reel&          reel,
                               const studio::Cassette&       si_cassette,
                               const studio::SelectorPacks&  packs,
                               const studio::Cassette&       occ_cassette,
                               const SIHamiltonian&          H,
                               double                        hf_exchange_fraction,
                               const double*                 c,
                               const PolarizerFinalInputs*   fin) {
    const int n = H.n;
    const int na = si_cassette.n_active_orbitals();
    const int n_b = na * (na + 1) / 2;
    const bool final_form = fin != nullptr;
    const int n_var = final_form && fin->index ? fin->index->n_var() : 0;
    PolarizerTables tab;
    tab.n_active = na;
    tab.n_var = n_var;
    tab.g.assign(static_cast<size_t>(n_b), 0.0);
    tab.g_b50.assign(static_cast<size_t>(n_b), 0.0);
    if (final_form) {
        tab.Q.assign(static_cast<size_t>(n) * n_b, 0.0);
        tab.dQ.assign(static_cast<size_t>(n_var) * n_b, 0.0);
        tab.X.assign(static_cast<size_t>(n_b) * n_b, 0.0);
        tab.Dr.assign(static_cast<size_t>(n) * na, 0.0);
    }
    if (n == 0 || na == 0) return tab;
    if (static_cast<int>(si_cassette.K_indices.size()) != n || !H.has_pairs() ||
        H.cfg_off.size() != static_cast<size_t>(n) + 1)
        throw PSIEXCEPTION("reks::si::polarizer_walk: H is not the SI Hamiltonian of the cassette with its pair "
                           "slots.");
    si_cassette.prefetch(studio::CatalogFile::Need::couplings);

    // H holds C_L(K_i), e_cfg, inv_S and the damped H_ij at reel.fon_state of the sector; a snapshot that is that same
    // object reads them from H, any other one evaluates them here.
    const studio::FONSnapshot& fons_H = reel.fon_state[si_cassette.sector()];
    const studio::FONSnapshot& fons = final_form && fin->fons ? *fin->fons : fons_H;
    const bool own_diag = &fons != &fons_H;
    std::vector<double> fon_cache;
    studio::build_fon_cache(si_cassette.factor(), si_cassette.n_factor(), si_cassette.fon_value(),
                            si_cassette.fon_value_ref(), fons, &f_interp, fon_cache);
    const studio::coupling::CouplingPools cp = si_cassette.coupling_pools();

    // Span index of E_pp.
    std::vector<int> b_diag(static_cast<size_t>(na));
    for (int p = 0; p < na; ++p) b_diag[p] = pair_index(p, p, na);

    // File microstate id -> run L.
    const int n_run = si_cassette.n_total_microstates();
    std::vector<int> run_ids(static_cast<size_t>(n_run));
    for (int L = 0; L < n_run; ++L) run_ids[L] = L;
    const studio::FileLView<int> run_of(si_cassette, run_ids);
    const int* const run = run_of.data();

    // Three-orbital rows at fock_act = 1 in both spin blocks (one Fock row for every microstate);
    // along Y_b the row (p, q) reads x3_b = x3[1] (Y_b)_pq, (Y_b)_pq = 1 (p = q) or 1/2.
    const std::vector<int> zero_rows(static_cast<size_t>(n_run), 0);
    const studio::FileLView<int> row_file(si_cassette, zero_rows);
    const std::vector<double> ones(2 * static_cast<size_t>(na) * na, 1.0);
    const std::vector<double> x3_one = studio::threeorb_values(cp, packs, row_file.data(), ones, na);
    std::vector<int> x3_b(x3_one.size());
    std::vector<double> x3_v(x3_one.size());
    for (size_t r = 0; r < x3_one.size(); ++r) {
        const studio::coupling::ThreeOrbIndex& ip = cp.threeorb_index[r];
        x3_b[r] = pair_index(std::min(ip.p, ip.q), std::max(ip.p, ip.q), na);
        x3_v[r] = x3_one[r] * (ip.p == ip.q ? 1.0 : 0.5);
    }

    // Diagonal along E_pp: Rd[i Na + p] = sum_L C_L(K_i) n_{L,p}; C_L(K_i) from H at its snapshot, at a
    // snapshot of its own from config_weights with S_ii, inv_S_i, e_i = H_ii / S_ii (as build_hamiltonian_overlap).
    const ConfigWeights cw =
        own_diag ? config_weights(si_cassette, fons, reel.E_L, fon_cache.data(), &cp) : ConfigWeights{};
    const int* const cfg_off = own_diag ? cw.off.data() : H.cfg_off.data();
    const double* const cfg_C = own_diag ? cw.C.data() : H.cfg_C.data();
    std::vector<double> Rd(static_cast<size_t>(n) * na, 0.0);
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        const studio::IntSpan Ls = si_cassette.config_microstate_writes(si_cassette.K_indices[i]);
        const double* const Ci = cfg_C + cfg_off[i];
        double* r = Rd.data() + static_cast<size_t>(i) * na;
        for (int k = 0; k < Ls.n; ++k) {
            const double w = Ci[k];
            if (w == 0.0) continue;
            const studio::Microstate& m = occ_cassette.microstate(Ls[k]);
            for (int p = 0; p < na; ++p) r[p] += w * (m.alpha[p] + m.beta[p]);
        }
    }
    const double* const e_cfg = own_diag ? cw.e_cfg.data() : H.e_cfg.data();
    const double* const inv_S = own_diag ? cw.inv_S.data() : H.inv_S.data();
    if (final_form) {
        tab.inv_S.assign(inv_S, inv_S + n);
        tab.e_cfg.assign(e_cfg, e_cfg + n);
    }
    const bool b50 = b50_live(hf_exchange_fraction);

    // FON derivatives of the final form over the variables of fin->index, config-major:
    //   dRd[(i Na + p) n_var + v] = dRd_i,p/dn_v;  with B50 live dS[i n_var + v] = dS_ii/dn_v and
    //   de[i n_var + v] = de_i/dn_v = inv_S_i (dH_ii/dn_v - e_i dS_ii/dn_v).
    studio::grad::FonDerivCache fon_deriv;
    std::vector<double> dRd, dS, de;
    if (n_var > 0) {
        const studio::grad::FonVarIndex& index = *fin->index;
        studio::grad::build_fon_deriv_cache(cp.factor, si_cassette.n_factor(), cp.fon_value, cp.fon_value_ref,
                                            index, fons, &f_interp, &f_interp_jet, fon_deriv);
        // Payloads: n_{L,p} for p < Na, then E_L.
        std::vector<double> occ(static_cast<size_t>(na) * n_run);
        for (int L = 0; L < n_run; ++L) {
            const studio::Microstate& m = occ_cassette.microstate(L);
            for (int p = 0; p < na; ++p) occ[static_cast<size_t>(p) * n_run + L] = m.alpha[p] + m.beta[p];
        }
        std::vector<const double*> E(static_cast<size_t>(na) + 1);
        for (int p = 0; p < na; ++p) E[p] = occ.data() + static_cast<size_t>(p) * n_run;
        E[na] = reel.E_L.data();
        const int n_E = b50 ? na + 1 : na;
        dRd.assign(static_cast<size_t>(n) * na * n_var, 0.0);
        std::vector<double> dH(b50 ? static_cast<size_t>(n) * n_var : 0);
#pragma omp parallel
        {
            std::vector<double> dC(static_cast<size_t>(si_cassette.n_catalog_microstates()), 0.0);
            std::vector<double> d2C(dC.size(), 0.0);
            std::vector<double> out(static_cast<size_t>(n_E) * n_var);
#pragma omp for schedule(dynamic, 8)
            for (int i = 0; i < n; ++i) {
                studio::grad::diag_dH_all(si_cassette, si_cassette.K_indices[i], fons, E.data(), n_E, index, dC,
                                          d2C, out.data());
                std::copy(out.begin(), out.begin() + static_cast<size_t>(na) * n_var,
                          dRd.begin() + static_cast<size_t>(i) * na * n_var);
                if (b50)
                    std::copy(out.begin() + static_cast<size_t>(na) * n_var, out.end(),
                              dH.begin() + static_cast<size_t>(i) * n_var);
            }
        }
        if (b50) {
            dS = studio::grad::diag_dS_all(si_cassette, cp, fon_cache.data(), fon_deriv, n_var);
            de = damping_arg_derivs(n, n_var, inv_S, e_cfg, dH, dS);
        }
    }

    // Per thread the rows [first[t], first[t+1]) of H.row_partition. Pair (i, j), coefficient cc = 2 c_i c_j,
    // its span vector r = R_ij (touched entries listed):
    //   g += c_i^2 R_ii + cc r,  Q[i] += c_i R_ii + c_j r,  Q[j] += c_i r (scatter buffer of the chunk),
    //   dQ[v] += c_i^2 dR_ii/dn_v + cc dr/dn_v.
    // Damped pair, D = e_i - e_j, l = d ln(b50)/dD, l' = dl/dD, dA_p = A_i,p - A_j,p:
    //   r_p = H_ij l dA_p,  X += w dA dA^T,  Dr[i] += w dA,  Dr[j] -= w dA,  w = cc H_ij (l^2 + l'),
    //   dr_p/dn_v = (d du_v + H_ij l dD_v) l dA_p + H_ij l' dD_v dA_p + H_ij l d(dA_p)/dn_v,
    //   d = b50(D), du_v = du_ij/dn_v, dD_v = de_i,v - de_j,v, dA_i,p/dn_v = inv_S_i (dRd_i,p,v - A_i,p dS_ii,v).
    int n_thr = 1;
#ifdef _OPENMP
    n_thr = omp_get_max_threads();
#endif
    const std::vector<int> first = H.row_partition(n_thr);
    // Q columns per walk: the n x w_chunk scatter buffers of all threads within the memory free now.
    const int w_chunk =
        final_form ? static_cast<int>(std::clamp(static_cast<double>(free_doubles()) / (static_cast<double>(n) * n_thr),
                                                 1.0, static_cast<double>(n_b)))
                   : 0;
    const int n_walk = final_form ? (n_b + w_chunk - 1) / w_chunk : 1;
    const studio::FileLView<double> E_file(si_cassette, reel.E_L);
    std::vector<double> acc(2 * static_cast<size_t>(n_b) * n_thr, 0.0);
    std::vector<double> dQ_t(final_form ? static_cast<size_t>(n_var) * n_b * n_thr : 0, 0.0);
    std::vector<double> X_t(final_form ? static_cast<size_t>(na) * na * n_thr : 0, 0.0);
    struct CrossRow {
        int j, i;
        double w;
    };
    std::vector<std::vector<CrossRow>> cross(static_cast<size_t>(n_thr));
    std::vector<std::vector<double>> buf(final_form ? static_cast<size_t>(n_thr) : 0);
    int missing_eri = 0;
    for (int k = 0; k < n_walk; ++k) {
        const int b0 = k * w_chunk;
        const int w = final_form ? std::min(w_chunk, n_b - b0) : 0;
        const bool first_walk = k == 0;
        const bool dq_on = first_walk && n_var > 0;
#pragma omp parallel num_threads(n_thr)
        {
            int t = 0;
#ifdef _OPENMP
            t = omp_get_thread_num();
#endif
            double* const g = acc.data() + 2 * static_cast<size_t>(n_b) * t;
            double* const g50 = g + n_b;
            double* const dQ = final_form ? dQ_t.data() + static_cast<size_t>(n_var) * n_b * t : nullptr;
            double* const Xt = final_form ? X_t.data() + static_cast<size_t>(na) * na * t : nullptr;
            double* sc = nullptr;
            if (final_form) {
                buf[t].assign(static_cast<size_t>(n) * w, 0.0);
                sc = buf[t].data();
            }
            std::vector<double> r(static_cast<size_t>(n_b), 0.0);
            std::vector<int> touched;
            std::vector<char> is_touched(static_cast<size_t>(n_b), 0);
            auto add = [&](int b, double x) {
                r[b] += x;
                if (!is_touched[b]) {
                    is_touched[b] = 1;
                    touched.push_back(b);
                }
            };
            std::vector<double> dA(static_cast<size_t>(na));
            studio::grad::FonDerivAcc term_acc(n_var), du(n_var);
            studio::PairRowCursor cur = si_cassette.pair_cursor(studio::PairRowCursor::kValues);
            for (int i = first[t]; i < first[t + 1]; ++i) {
                const double ci = c[i];
                const double* const Ri = Rd.data() + static_cast<size_t>(i) * na;
                if (first_walk) {
                    for (int p = 0; p < na; ++p) g[b_diag[p]] += ci * ci * Ri[p];
                    if (dq_on) {
                        const double* dRi = dRd.data() + static_cast<size_t>(i) * na * n_var;
                        for (int p = 0; p < na; ++p)
                            for (int v = 0; v < n_var; ++v)
                                dQ[static_cast<size_t>(v) * n_b + b_diag[p]] +=
                                    ci * ci * dRi[static_cast<size_t>(p) * n_var + v];
                    }
                }
                if (final_form) {
                    for (int p = 0; p < na; ++p) {
                        const int b = b_diag[p];
                        if (b >= b0 && b < b0 + w) tab.Q[static_cast<size_t>(i) * n_b + b] += ci * Ri[p];
                    }
                } else if (ci == 0.0) {
                    continue;
                }
                size_t slot = H.row_ptr[i];
                cur.seek_row(si_cassette.K_indices[i]);
                while (cur.next()) {
                    const int j = si_cassette.local_index(cur.key_j());
                    if (j < 0) continue;
                    const size_t s = slot++;
                    const double cj = c[j];
                    const double cc = 2.0 * ci * cj;
                    if (final_form ? (ci == 0.0 && cj == 0.0) : cc == 0.0) continue;
                    const studio::coupling::PairValues& win = cur.values();
                    const bool damped = b50 && cur.shape().damped;
                    if (!damped) {
                        studio::coupling::for_each_pair_H_term(
                            win, cp, packs, fons, fon_cache.data(),
                            [&](double wt, int64_t l, const studio::coupling::ValTerm& e) {
                                const studio::Microstate& m = occ_cassette.microstate(run[l]);
                                for (int p = 0; p < na; ++p)
                                    if (const int occ = m.alpha[p] + m.beta[p]) add(b_diag[p], wt * occ);
                                if (!dq_on) return;
                                studio::grad::grad_fon_product_deriv_terms(
                                    cp.factor_ref, e.fon_off, e.fon_n, fon_cache.data(), fon_deriv, term_acc,
                                    [&](int v, double d) {
                                        const double x = cc * e.coeff * d;
                                        for (int p = 0; p < na; ++p)
                                            if (const int occ = m.alpha[p] + m.beta[p])
                                                dQ[static_cast<size_t>(v) * n_b + b_diag[p]] += x * occ;
                                    });
                            },
                            [&](double wt, const studio::coupling::ThreeOrbTerm& f) {
                                add(x3_b[f.index], wt * x3_v[f.index]);
                                if (!dq_on) return;
                                studio::grad::grad_fon_product_deriv_terms(
                                    cp.factor_ref, f.fon_off, f.fon_n, fon_cache.data(), fon_deriv, term_acc,
                                    [&](int v, double d) {
                                        dQ[static_cast<size_t>(v) * n_b + x3_b[f.index]] +=
                                            cc * f.coeff * d * x3_v[f.index];
                                    });
                            },
                            nullptr);
                    } else {
                        if (final_form && !fin->active_eri) {
#pragma omp atomic write
                            missing_eri = 1;
                            continue;
                        }
                        const double D = e_cfg[i] - e_cfg[j];
                        const double d = b50_factor(D);
                        const double l = b50_log_derivative(D);
                        const double lp = b50_log_derivative2(D);
                        // The SI builder's damped element: eval_pair_H times the B50 factor (the window carries
                        // the four-orbital channel alone, so x3 is not read); H's slot at its own snapshot.
                        const double H_ij = own_diag ? studio::coupling::eval_pair_H(win, cp, packs, fons,
                                                                                   E_file.data(), nullptr,
                                                                                   *fin->active_eri,
                                                                                   fon_cache.data()) * d
                                                     : H.val[s];
                        const double* const Rj = Rd.data() + static_cast<size_t>(j) * na;
                        for (int p = 0; p < na; ++p) {
                            dA[p] = inv_S[i] * Ri[p] - inv_S[j] * Rj[p];
                            add(b_diag[p], H_ij * l * dA[p]);
                        }
                        if (final_form && first_walk) {
                            const double wx = cc * H_ij * (l * l + lp);
                            for (int p = 0; p < na; ++p) {
                                for (int q = 0; q < na; ++q) Xt[static_cast<size_t>(p) * na + q] += wx * dA[p] * dA[q];
                                tab.Dr[static_cast<size_t>(i) * na + p] += wx * dA[p];
                            }
                            cross[t].push_back({j, i, wx});
                        }
                        if (dq_on) {
                            studio::grad::eval_pair_dH_dn_all(win, cp, packs, E_file.data(), nullptr,
                                                              *fin->active_eri, fon_cache.data(), fon_deriv, du);
                            const double* dRi = dRd.data() + static_cast<size_t>(i) * na * n_var;
                            const double* dRj = dRd.data() + static_cast<size_t>(j) * na * n_var;
                            for (int v = 0; v < n_var; ++v) {
                                const size_t iv = static_cast<size_t>(i) * n_var + v;
                                const size_t jv = static_cast<size_t>(j) * n_var + v;
                                const double dD = de[iv] - de[jv];
                                const double dHd = d * du.out[v] + H_ij * l * dD;
                                for (int p = 0; p < na; ++p) {
                                    const double ddA =
                                        inv_S[i] * (dRi[static_cast<size_t>(p) * n_var + v] -
                                                    inv_S[i] * Ri[p] * dS[iv]) -
                                        inv_S[j] * (dRj[static_cast<size_t>(p) * n_var + v] -
                                                    inv_S[j] * Rj[p] * dS[jv]);
                                    dQ[static_cast<size_t>(v) * n_b + b_diag[p]] +=
                                        cc * (dHd * l * dA[p] + H_ij * lp * dD * dA[p] + H_ij * l * ddA);
                                }
                            }
                            du.clear();
                        }
                    }
                    for (int b : touched) {
                        const double x = r[b];
                        if (first_walk) {
                            g[b] += cc * x;
                            if (damped) g50[b] += cc * x;
                        }
                        if (final_form && b >= b0 && b < b0 + w) {
                            tab.Q[static_cast<size_t>(i) * n_b + b] += cj * x;
                            sc[static_cast<size_t>(j) * w + (b - b0)] += ci * x;
                        }
                        r[b] = 0.0;
                        is_touched[b] = 0;
                    }
                    touched.clear();
                }
            }
        }
        if (missing_eri)
            throw PSIEXCEPTION("reks::si::polarizer_walk: the final form visits a B50-damped pair and needs the "
                               "active ERIs of its coupling.");
        if (!final_form) continue;
        // Partner rows of the chunk: Q[j, b0 + x] += sum_t buf_t[j w + x], threads in order.
#pragma omp parallel for schedule(static)
        for (int j = 0; j < n; ++j)
            for (int t = 0; t < n_thr; ++t)
                for (int x = 0; x < w; ++x)
                    tab.Q[static_cast<size_t>(j) * n_b + b0 + x] += buf[t][static_cast<size_t>(j) * w + x];
    }
    for (int t = 0; t < n_thr; ++t) {
        const double* const a = acc.data() + 2 * static_cast<size_t>(n_b) * t;
        for (int b = 0; b < n_b; ++b) {
            tab.g[b] += a[b];
            tab.g_b50[b] += a[n_b + b];
        }
    }
    if (!final_form) return tab;
    for (int t = 0; t < n_thr; ++t) {
        const double* const d = dQ_t.data() + static_cast<size_t>(n_var) * n_b * t;
        for (size_t x = 0; x < tab.dQ.size(); ++x) tab.dQ[x] += d[x];
        const double* const xt = X_t.data() + static_cast<size_t>(na) * na * t;
        for (int p = 0; p < na; ++p)
            for (int q = 0; q < na; ++q)
                tab.X[static_cast<size_t>(b_diag[p]) * n_b + b_diag[q]] += xt[static_cast<size_t>(p) * na + q];
        // Partner rows of the damping rows: Dr[j] -= w (A_i - A_j).
        for (const CrossRow& cr : cross[t]) {
            const double* const Ri = Rd.data() + static_cast<size_t>(cr.i) * na;
            const double* const Rj = Rd.data() + static_cast<size_t>(cr.j) * na;
            for (int p = 0; p < na; ++p)
                tab.Dr[static_cast<size_t>(cr.j) * na + p] -= cr.w * (inv_S[cr.i] * Ri[p] - inv_S[cr.j] * Rj[p]);
        }
    }
    tab.Rd = std::move(Rd);
    return tab;
}

namespace {
// State-axis counts of `req` over `cap` available roots; -1 = all_roots(iterative, cap).
void resolve_counts(const StateRequest& req, int cap, bool iterative, SIResult& r) {
    const int all = all_roots(iterative, cap);
    auto count = [&](int want) { return want < 0 ? all : std::min(cap, want); };
    r.n_store = count(req.store);
    r.n_print = count(req.print);
    r.n_prop = std::max(r.n_store, r.n_print);
    r.n_vec = std::min(cap, std::max({1, r.n_prop, count(req.rows)}));
}
}  // namespace

reks::SIResult diagonalize(SIHamiltonian H, BlockedMatrix S, double overlap_cutoff,
                           const StateRequest& states, const SolverChoice& solver) {
    reks::SIResult result;
    const int n = H.n;
    result.n_states    = n;
    result.iterative   = solver.iterative(n);
    if (n == 0) {
        resolve_counts(states, 0, result.iterative, result);
        result.hamiltonian = std::move(H);
        result.overlap     = std::move(S);
        return result;
    }

    // Blocked eigendecomposition of S, computed whenever S has a block of size > 1.
    if (S.n_blocks() < n) {
        timer_on("REKS: si_diagonalize_overlap");
        lapack_diagonalize_blocked(S, result.s_evals, result.s_evecs);
        timer_off("REKS: si_diagonalize_overlap");
    }

    // Off-block entries are structural zeros; the sweep covers only the tiles. Block sizes
    // vary widely across the catalog; dynamic scheduling balances load.
    double max_offdiag = 0.0;
#pragma omp parallel for schedule(dynamic, 1) reduction(max : max_offdiag)
    for (int c = 0; c < S.n_blocks(); ++c) {
        const int b = S.dim(c);
        const double* const tile = S.tile(c);
        double blk_max = 0.0;
        for (int r = 0; r < b; ++r)
            for (int s = r + 1; s < b; ++s)
                blk_max = std::max(blk_max, std::abs(tile[static_cast<size_t>(r) * b + s]));
        max_offdiag = std::max(max_offdiag, blk_max);
    }

    // S == I (numeric test): the standard problem; otherwise the generalized one through the
    // rank-revealing canonical (Lowdin) factor of the blocked S eigendecomposition.
    const bool s_identity = max_offdiag < 1e-12 && S.max_diagonal_deviation() < 1e-12;
    double sigma = 0.0, mu = 0.0;
    if (s_identity) {
        if (reports(4))
            outfile->Printf("\n  SI Eigenproblem: standard (S = I), dimension %d\n", n);
        result.s_rank = n;  // S == I: full rank.
    } else {
        // S is block-diagonal under the catalog's overlap graph: each block diagonalizes
        // independently; the Lowdin transform keeps that block structure.
        if (result.s_evals.empty()) {
            timer_on("REKS: si_diagonalize_overlap");
            lapack_diagonalize_blocked(S, result.s_evals, result.s_evecs);
            timer_off("REKS: si_diagonalize_overlap");
        }
        const std::vector<double>& s_evals = result.s_evals;

        // Directions below sigma = overlap_cutoff * s_max are truncated and marked by the
        // sentinel energy mu/sigma.
        const double s_min = *std::min_element(s_evals.begin(), s_evals.end());
        const double s_max = *std::max_element(s_evals.begin(), s_evals.end());
        sigma = overlap_cutoff * s_max;
        mu    = constants::SI_SENTINEL_ENERGY * sigma;
        result.overlap_sigma = sigma;
        int n_near_null = 0;
        for (int i = 0; i < n; ++i) {
            if (s_evals[i] <= sigma) ++n_near_null;
        }

        if (reports(4)) {
            outfile->Printf("\n  SI Eigenproblem: generalized (S != I), dimension %d\n", n);
            outfile->Printf("  Regularization: rank-revealing Lowdin, null-space truncation + "
                            "sentinel penalty (sigma = %.2e = %.0e * s_max, mu = %.0e, "
                            "E_penalty = %.0f)\n",
                            sigma, sigma / s_max, mu, mu / sigma);
        }
        if (reports(4)) {
            outfile->Printf("  Overlap S eigenvalues:\n");
            for (int i = 0; i < n; ++i) {
                const char* flag = (s_evals[i] <= sigma) ? "  [NULL-SPACE]" : "";
                outfile->Printf("    s[%2d] = %14.6e%s\n", i, s_evals[i], flag);
            }
        }
        if (reports(4)) {
            outfile->Printf("  Linearly independent: %d / %d states, null space: %d (s <= sigma)\n",
                            n - n_near_null, n, n_near_null);
            outfile->Printf("  s_min = %.6e, s_max = %.6e\n", s_min, s_max);
        }

        result.s_rank = n - n_near_null;  // eigenvalues of S above sigma
    }

    // evals: ascending roots; eigenvectors either as LAPACK columns of evecs (stride
    // evec_stride; generalized_diagonalize builds only the n_vec leading ones, n_vec counted
    // over rank(S) before the ghost demotion below, which can only lower it) or, from the
    // Davidson solver, as rows of evec_rows (n_vec x n).
    std::vector<double> evals, evecs, evec_rows;
    int evec_stride = n;
    resolve_counts(states, result.s_rank, result.iterative, result);
    if (result.iterative) {
        DavidsonSettings ds;
        ds.n_vec      = result.n_vec;
        ds.tol        = solver.tol;
        ds.degen_tol  = solver.degen_tol;
        ds.s_identity = s_identity;
        ds.sigma      = sigma;
        ds.cassette   = solver.cassette;
        ds.guess      = solver.guess;
        ds.all_vectors = solver.all_vectors;
        timer_on("REKS: si_diagonalize");
        DavidsonResult dr = davidson(H, S, result.s_evals, result.s_evecs, ds);
        timer_off("REKS: si_diagonalize");
        evals = std::move(dr.energies);
        evec_rows = std::move(dr.coeffs);
        result.n_physical = static_cast<int>(evals.size());
    } else if (s_identity) {
        timer_on("REKS: si_diagonalize");
        timer_on("REKS: si_diag_dense");
        std::vector<double> H_dense = H.dense();
        timer_off("REKS: si_diag_dense");
        lapack_diagonalize_consume(std::move(H_dense), n, evals, evecs);
        timer_off("REKS: si_diagonalize");
        result.n_physical = n;  // every state physical
    } else {
        timer_on("REKS: si_diagonalize");
        timer_on("REKS: si_diag_dense");
        std::vector<double> H_dense = H.dense();
        timer_off("REKS: si_diag_dense");
        generalized_diagonalize(std::move(H_dense), n, result.s_evals, result.s_evecs, S.blocks,
                                sigma, mu, result.n_vec, evals, evecs);
        timer_off("REKS: si_diagonalize");
        evec_stride = result.n_vec;
        result.n_physical = result.s_rank;
    }

    // Ghost roots: a nearly dependent configuration (s just above sigma) stays in the
    // variational space -- it lowers the physical roots by a stable second-order
    // amount -- but its own root, ~ c^T H c / s, sits far above the manifold and moves
    // with the FON/orbital convergence. Roots more than SI_GHOST_WINDOW above the
    // lowest one are demoted to the sentinel tail; the physical roots are sorted
    // ascending, so they are the last of the prefix.
    while (result.n_physical > 1 &&
           evals[result.n_physical - 1] - evals[0] > constants::SI_GHOST_WINDOW) {
        const int i = result.n_physical - 1;
        if (reports(4))
            outfile->Printf("  Ghost state %d: E = %.6f Eh, %.1f Eh above the lowest state "
                            "(nearly dependent configurations), removed from the states\n",
                            i, evals[i], evals[i] - evals[0]);
        if (solver.keep_ghosts && !result.iterative) result.ghost_energies.insert(result.ghost_energies.begin(), evals[i]);
        evals[i] = constants::SI_SENTINEL_ENERGY;
        --result.n_physical;
        ++result.n_ghost;
    }

    result.energies = std::move(evals);

    // Invariant: physical roots occupy the prefix [0, n_physical); the suffix carries
    // the sentinel energy.
    {
        constexpr double kSentinelFloor = 0.1 * constants::SI_SENTINEL_ENERGY;  // physical SI energies ~ -2 Ha
        for (int i = 0; i < result.n_physical; ++i)
            if (!(result.energies[i] < kSentinelFloor))
                throw PSIEXCEPTION("reks::si::diagonalize: physical state " +
                    std::to_string(i) + " carries sentinel energy -- ordering invariant broken");
        for (int i = result.n_physical; i < static_cast<int>(result.energies.size()); ++i)
            if (!(result.energies[i] > kSentinelFloor))
                throw PSIEXCEPTION("reks::si::diagonalize: null-space state " +
                    std::to_string(i) + " lacks sentinel energy -- ordering invariant broken");
    }

    // coeffs holds the first n_vec states as rows.
    resolve_counts(states, result.n_physical, result.iterative, result);
    if (result.iterative) {
        if (solver.all_vectors)
            result.n_vec = std::max(result.n_vec,
                                    std::min(result.n_physical, static_cast<int>(evec_rows.size() / static_cast<size_t>(n))));
        if (evec_rows.size() < static_cast<size_t>(result.n_vec) * n)
            throw PSIEXCEPTION("reks::si::diagonalize: the Davidson solver returned fewer eigenvectors "
                               "than the resolved state count");
        evec_rows.resize(static_cast<size_t>(result.n_vec) * n);
        result.coeffs = std::move(evec_rows);
    } else {
        // Rows: the n_vec kept states, then the ghost roots when kept (columns n_physical.. of evecs).
        const int n_ghost_rows = static_cast<int>(result.ghost_energies.size());
        if (n_ghost_rows > 0 && result.n_physical + n_ghost_rows > evec_stride)
            throw PSIEXCEPTION("reks::si::diagonalize: the ghost roots kept for the polarizer response have no "
                               "computed eigenvectors (the direct path needs every root requested).");
        result.coeffs.resize(static_cast<size_t>(result.n_vec) * n);
        result.ghost_coeffs.resize(static_cast<size_t>(n_ghost_rows) * n);
#pragma omp parallel for schedule(static)
        for (int i = 0; i < result.n_vec + n_ghost_rows; ++i) {
            const int col = i < result.n_vec ? i : result.n_physical + (i - result.n_vec);
            double* const c_row_i = i < result.n_vec ? result.coeffs.data() + static_cast<size_t>(i) * n
                                                     : result.ghost_coeffs.data() + static_cast<size_t>(i - result.n_vec) * n;
            const double* const ev = evecs.data() + col;
            for (int j = 0; j < n; ++j) c_row_i[j] = ev[static_cast<size_t>(j) * evec_stride];
        }
    }

    result.hamiltonian = std::move(H);
    result.overlap     = std::move(S);

    return result;
}

/// Counts of coupled pairs and coupling terms per channel over the cassette states;
/// distinct[c] = number of distinct value indices hit in channel c.
HamiltonianStats hamiltonian_stats(const studio::Cassette& si_cassette,
                                   const studio::SelectorPacks& packs) {
    namespace cp = studio::coupling;
    constexpr int kC = HamiltonianStats::kChannels;
    const int n = static_cast<int>(si_cassette.K_indices.size());
    HamiltonianStats st;
    for (int K : si_cassette.K_indices) st.diag_terms += si_cassette.config_microstate_writes(K).n;

    const cp::CouplingPools pools = si_cassette.coupling_pools();

    // Per thread: counts, and one mark per value index of each channel (grown on demand),
    // OR-merged afterwards into the distinct counts.
    std::vector<HamiltonianStats> part;
    std::vector<std::array<std::vector<uint8_t>, kC>> seen;
#pragma omp parallel
    {
#pragma omp single
        {
            int nt = 1;
#ifdef _OPENMP
            nt = omp_get_num_threads();
#endif
            part.assign(nt, HamiltonianStats{});
            seen.assign(nt, {});
        }
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        HamiltonianStats& s = part[tid];
        auto& mark = seen[tid];
        auto hit = [&](int c, int64_t id) {
            auto& m = mark[c];
            if (id >= static_cast<int64_t>(m.size())) m.resize(static_cast<size_t>(id) + 1, 0);
            m[id] = 1;
        };
        studio::PairRowCursor cur = si_cassette.pair_cursor(studio::PairRowCursor::kValues);
#pragma omp for schedule(dynamic, 8)
        for (int i = 0; i < n; ++i) {
            cur.seek_row(si_cassette.K_indices[i]);
            while (cur.next()) {
                if (si_cassette.local_index(cur.key_j()) < 0) continue;
                const cp::PairShape& sh = cur.shape();
                ++s.n_coupled;
                if (sh.damped) ++s.n_damped;
                if (sh.n_overlap_ref > 0) {
                    ++s.overlap_pairs;
                    s.overlap_terms += sh.n_overlap_ref;
                }
                const cp::PairValues& win = cur.values();
                const int n_ms = win.msenergy_ref.n / 2;
                const int counts[kC] = {n_ms, win.threeorb_ref.n, win.fourorb_ref.n};
                for (int c = 0; c < kC; ++c) {
                    if (counts[c] == 0) continue;
                    ++s.pairs[c];
                    s.terms[c] += counts[c];
                }
                for (int t = 0; t < n_ms; ++t) {
                    hit(0, win.msenergy_ref[2 * t]);
                    s.fon_factors += pools.val(pools.msenergy_value, win.msenergy_ref[2 * t + 1]).fon_n;
                }
                for (int t = 0; t < win.threeorb_ref.n; ++t) {
                    const cp::ThreeOrbTerm f =
                        cp::gather_threeorb(pools, packs.threeorb, win.threeorb_ref[t]);
                    hit(1, f.index);
                    s.fon_factors += f.fon_n;
                }
                for (int t = 0; t < win.fourorb_ref.n; ++t) {
                    const cp::FourOrbTerm g =
                        cp::gather_fourorb(pools, packs.fourorb, win.fourorb_ref[t]);
                    hit(2, g.index);
                    s.fon_factors += g.fon_n;
                }
            }
        }
    }

    std::array<std::vector<uint8_t>, kC> all;
    for (size_t t = 0; t < part.size(); ++t) {
        const HamiltonianStats& s = part[t];
        st.n_coupled += s.n_coupled;
        st.n_damped += s.n_damped;
        st.fon_factors += s.fon_factors;
        st.overlap_pairs += s.overlap_pairs;
        st.overlap_terms += s.overlap_terms;
        for (int c = 0; c < kC; ++c) {
            st.pairs[c] += s.pairs[c];
            st.terms[c] += s.terms[c];
            const auto& m = seen[t][c];
            if (m.size() > all[c].size()) all[c].resize(m.size(), 0);
            for (size_t k = 0; k < m.size(); ++k) all[c][k] |= m[k];
        }
    }
    for (int c = 0; c < kC; ++c)
        st.distinct[c] = static_cast<int>(std::count(all[c].begin(), all[c].end(), uint8_t{1}));
    return st;
}

std::vector<double> PolarizerResponse::full() const {
    std::vector<double> L = lambda0;
    // L -= c_a G_a^T / gap_a per near partner a.
    for (size_t a = 0; a < near.size(); ++a)
        C_DGER(n, n_b, -1.0 / near_gap[a], const_cast<double*>(near_c.data() + a * static_cast<size_t>(n)), 1,
               const_cast<double*>(near_G.data() + a * static_cast<size_t>(n_b)), 1, L.data(), n_b);
    return L;
}

SIRootView SIRootView::of(const reks::SIResult& sir) {
    SIRootView v;
    v.sir = &sir;
    v.n_rows = sir.n_vec;
    v.E = sir.energies.data();
    v.rows = sir.coeffs.data();
    v.n_ghost = static_cast<int>(sir.ghost_energies.size());
    v.ghost_E = sir.ghost_energies.data();
    v.ghost_rows = sir.ghost_coeffs.data();
    v.complete = !sir.iterative && sir.n_vec == sir.n_physical && v.n_ghost == sir.n_ghost;
    return v;
}

PolarizerResponse polarizer_response(const SIRootView& v, int e0, int ne, const std::vector<double>& Q, int n_b,
                                     const double* E_col, const double* M, double tol, double degen_tol) {
    const reks::SIResult& sir = *v.sir;
    PolarizerResponse out;
    const int n = sir.n_states;
    out.n = n;
    out.n_b = n_b;
    const bool single = E_col == nullptr;
    if (e0 < 0 || ne < 1 || e0 + ne > v.n_rows)
        throw PSIEXCEPTION("reks::si::polarizer_response: roots [" + std::to_string(e0) + ", " +
                           std::to_string(e0 + ne) + ") have no kept eigenvectors.");
    if (single && ne != 1)
        throw PSIEXCEPTION("reks::si::polarizer_response: one energy for all columns needs one excluded root.");
    if (!single && (M != nullptr || sir.iterative))
        throw PSIEXCEPTION("reks::si::polarizer_response: column energies need the direct path and no kernel.");
    if (Q.size() != static_cast<size_t>(n) * n_b)
        throw PSIEXCEPTION("reks::si::polarizer_response: Q is not n x n_b.");
    const int root = single ? e0 : -1;
    const double E_P = single ? v.E[root] : 0.0;
    const int n_ghost = v.n_ghost;
    if (sir.iterative) {
        // Requires every root at or below E_P and P's degeneracy cluster among the kept rows, or every retained
        // root computed.
        const bool every_root = static_cast<int>(sir.energies.size()) >= sir.s_rank;
        if (!every_root && (root + 1 >= v.n_rows || v.E[v.n_rows - 1] - E_P <= degen_tol))
            throw PSIEXCEPTION("reks::si::polarizer_response: the Davidson rows end inside the degeneracy cluster "
                               "of root " + std::to_string(root) + ".");
    } else if (!v.complete) {
        throw PSIEXCEPTION("reks::si::polarizer_response: the direct path needs every retained root (" +
                           std::to_string(sir.n_physical) + " physical + " + std::to_string(sir.n_ghost) +
                           " ghost); kept " + std::to_string(v.n_rows) + " + " + std::to_string(n_ghost) + ".");
    }

    // Gt = C Q, rows c_J^T Q (n_b each), for the excluded rows (excl_G), the kept partners J outside [e0, e0 + ne)
    // stored compactly in Gk (compact row r <-> J = r < e0 ? r : r + ne), and the ghost rows (Gg).
    // With the kernel M: kappa_J = Gt_J M Gt_J^T, from GM = Gk M.
    const int n_vec = v.n_rows;
    const int n_lo = e0, n_hi = n_vec - e0 - ne, n_part = n_lo + n_hi;
    const double* const rows_hi = v.rows + static_cast<size_t>(e0 + ne) * n;
    out.excl_G.assign(static_cast<size_t>(ne) * n_b, 0.0);
    std::vector<double> Gk(static_cast<size_t>(n_part) * n_b, 0.0), Gg(static_cast<size_t>(n_ghost) * n_b, 0.0);
    if (n_b > 0) {
        C_DGEMM('N', 'N', ne, n_b, n, 1.0, const_cast<double*>(v.rows + static_cast<size_t>(e0) * n), n,
                const_cast<double*>(Q.data()), n_b, 0.0, out.excl_G.data(), n_b);
        if (n_lo > 0)
            C_DGEMM('N', 'N', n_lo, n_b, n, 1.0, const_cast<double*>(v.rows), n, const_cast<double*>(Q.data()), n_b,
                    0.0, Gk.data(), n_b);
        if (n_hi > 0)
            C_DGEMM('N', 'N', n_hi, n_b, n, 1.0, const_cast<double*>(rows_hi), n, const_cast<double*>(Q.data()), n_b,
                    0.0, Gk.data() + static_cast<size_t>(n_lo) * n_b, n_b);
        if (n_ghost > 0)
            C_DGEMM('N', 'N', n_ghost, n_b, n, 1.0, const_cast<double*>(v.ghost_rows), n,
                    const_cast<double*>(Q.data()), n_b, 0.0, Gg.data(), n_b);
    }
    std::vector<double> GM(M && n_b > 0 && n_part > 0 ? Gk.size() : 0);
    if (!GM.empty())
        C_DGEMM('N', 'N', n_part, n_b, n_b, 1.0, Gk.data(), n_b, const_cast<double*>(M), n_b, 0.0, GM.data(), n_b);

    // Gt -> Gs in place: Gs = Gt / gap_J on the spectral partners, 0 on the near partners (Gt saved to near_G);
    // lambda0 = -C^T Gs. gap_J = E_J - E_P (one energy), E_J - E_col[b] per column otherwise.
    for (int r = 0; r < n_part; ++r) {
        const int J = r < e0 ? r : r + ne;
        double* const G = Gk.data() + static_cast<size_t>(r) * n_b;
        double* const Gs = G;
        ++out.n_spectral;
        if (!single) {
            for (int b = 0; b < n_b; ++b) {
                const double gap = v.E[J] - E_col[b];
                if (std::abs(gap) <= degen_tol)
                    throw PSIEXCEPTION("reks::si::polarizer_response: root " + std::to_string(J) +
                                       " outside the excluded set lies within REKS_GRAD_DEGEN_TOL of a column energy.");
                Gs[b] = G[b] / gap;
            }
            continue;
        }
        const double gap = v.E[J] - E_P;
        if (out.nearest < 0 || std::abs(gap) < std::abs(out.gap)) {
            out.nearest = J;
            out.gap = gap;
        }
        const double kappa = GM.empty() ? 0.0 : C_DDOT(n_b, GM.data() + static_cast<size_t>(r) * n_b, 1,
                                                        const_cast<double*>(G), 1);
        if (std::abs(gap) <= degen_tol || (M && std::abs(gap) <= 2.0 * std::abs(kappa))) {
            --out.n_spectral;
            out.near.push_back(J);
            out.near_gap.push_back(gap);
            out.near_c.insert(out.near_c.end(), v.rows + static_cast<size_t>(J) * n, v.rows + static_cast<size_t>(J + 1) * n);
            out.near_G.insert(out.near_G.end(), G, G + n_b);
            std::fill_n(Gs, n_b, 0.0);
            continue;
        }
        for (int b = 0; b < n_b; ++b) Gs[b] = G[b] / gap;
    }
    out.min_ghost_gap = n_ghost > 0 ? std::numeric_limits<double>::infinity() : 0.0;
    for (int g = 0; g < n_ghost; ++g) {
        ++out.n_spectral;
        ++out.n_ghost;
        double* const G = Gg.data() + static_cast<size_t>(g) * n_b;
        double* const Gs = G;
        if (single) {
            const double gap = v.ghost_E[g] - E_P;
            out.min_ghost_gap = std::min(out.min_ghost_gap, std::abs(gap));
            for (int b = 0; b < n_b; ++b) Gs[b] = G[b] / gap;
        } else {
            for (int b = 0; b < n_b; ++b) {
                const double gap = v.ghost_E[g] - E_col[b];
                out.min_ghost_gap = std::min(out.min_ghost_gap, std::abs(gap));
                Gs[b] = G[b] / gap;
            }
        }
    }
    out.lambda0.assign(static_cast<size_t>(n) * n_b, 0.0);
    if (n_b > 0) {
        if (n_lo > 0)
            C_DGEMM('T', 'N', n, n_b, n_lo, -1.0, const_cast<double*>(v.rows), n, Gk.data(), n_b, 0.0,
                    out.lambda0.data(), n_b);
        if (n_hi > 0)
            C_DGEMM('T', 'N', n, n_b, n_hi, -1.0, const_cast<double*>(rows_hi), n,
                    Gk.data() + static_cast<size_t>(n_lo) * n_b, n_b, n_lo > 0 ? 1.0 : 0.0, out.lambda0.data(), n_b);
        if (n_ghost > 0)
            C_DGEMM('T', 'N', n, n_b, n_ghost, -1.0, const_cast<double*>(v.ghost_rows), n, Gg.data(), n_b, 1.0,
                    out.lambda0.data(), n_b);
    }
    std::vector<double>().swap(Gk);
    std::vector<double>().swap(Gg);

    if (sir.iterative) {
        // Complement: lambda0[:, b] -= x_b, x_b = (H - E_P S)^+ Q[:, b] above the kept rows.
        DavidsonSettings set;
        set.s_identity = sir.overlap_sigma == 0.0;
        set.sigma = sir.overlap_sigma;
        set.tol = tol;
        std::vector<double> rhs(static_cast<size_t>(n_b) * n);
        for (int i = 0; i < n; ++i)
            for (int b = 0; b < n_b; ++b) rhs[static_cast<size_t>(b) * n + i] = Q[static_cast<size_t>(i) * n_b + b];
        const std::vector<double> computed(v.rows, v.rows + static_cast<size_t>(n_vec) * n);
        out.pcg = complement_solve(sir.hamiltonian, sir.overlap, sir.s_evals, sir.s_evecs, set, E_P, computed, rhs);
        out.complement = true;
        for (int i = 0; i < n; ++i)
            for (int b = 0; b < n_b; ++b)
                out.lambda0[static_cast<size_t>(i) * n_b + b] -= out.pcg.x[static_cast<size_t>(b) * n + i];
    }

    // S-orthogonalization against the excluded rows C_E = rows [e0, e0 + ne) (S-orthogonal eigenvectors of the pencil):
    //   T = (S C_E^T)^T lambda0 (ne x n_b),  T[e, :] /= c_e^T S c_e,  lambda0 -= C_E^T T.
    // Without partners, ghosts or complement lambda0 is identically zero and nothing is projected.
    const bool lambda_zero = n_part == 0 && n_ghost == 0 && !out.complement;
    const double* const CE = v.rows + static_cast<size_t>(e0) * n;
    if (n_b > 0 && !lambda_zero) {
        std::vector<double> SC(static_cast<size_t>(ne) * n), T(static_cast<size_t>(ne) * n_b);
        for (int a = 0; a < ne; ++a)
            sir.overlap.multiply(CE + static_cast<size_t>(a) * n, SC.data() + static_cast<size_t>(a) * n, n);
        C_DGEMM('N', 'N', ne, n_b, n, 1.0, SC.data(), n, out.lambda0.data(), n_b, 0.0, T.data(), n_b);
        for (int a = 0; a < ne; ++a) {
            const double cSc = C_DDOT(n, const_cast<double*>(CE + static_cast<size_t>(a) * n), 1,
                                      SC.data() + static_cast<size_t>(a) * n, 1);
            double* const Ta = T.data() + static_cast<size_t>(a) * n_b;
            for (int b = 0; b < n_b; ++b) {
                out.max_projected = std::max(out.max_projected, std::abs(Ta[b]));
                Ta[b] /= cSc;
            }
        }
        C_DGEMM('T', 'N', n, n_b, ne, -1.0, const_cast<double*>(CE), n, T.data(), n_b, 1.0, out.lambda0.data(), n_b);
    }

    // Capacitance of the kernel coupling, far roots through lambda0 (Gt_f^T D_f^-1 Gt_f = -Q^T lambda0), bordered
    // by the near partners:
    //   Cap = [ I - 2 M Q^T lambda0   -2 M Gt_N^T ]
    //         [ Gt_N                   D_N        ],   N empty: Cap = I + 2 M Gt^T D^-1 Gt;
    // rcond by LU + DGECON (1-norm, column-major).
    if (M) {
        const int nn = static_cast<int>(out.near.size());
        const int nc = n_b + nn;
        std::vector<double> QL(static_cast<size_t>(n_b) * n_b), MQL(QL.size());
        C_DGEMM('T', 'N', n_b, n_b, n, 1.0, const_cast<double*>(Q.data()), n_b, out.lambda0.data(), n_b, 0.0,
                QL.data(), n_b);
        C_DGEMM('N', 'N', n_b, n_b, n_b, 1.0, const_cast<double*>(M), n_b, QL.data(), n_b, 0.0, MQL.data(), n_b);
        std::vector<double> cap(static_cast<size_t>(nc) * nc, 0.0), MG(static_cast<size_t>(n_b));
        auto at = [&](int i, int j) -> double& { return cap[static_cast<size_t>(j) * nc + i]; };
        for (int a = 0; a < n_b; ++a)
            for (int b = 0; b < n_b; ++b) at(a, b) = (a == b ? 1.0 : 0.0) - 2.0 * MQL[static_cast<size_t>(a) * n_b + b];
        for (int j = 0; j < nn; ++j) {
            const double* const G = out.near_G.data() + static_cast<size_t>(j) * n_b;
            C_DGEMV('N', n_b, n_b, 1.0, const_cast<double*>(M), n_b, const_cast<double*>(G), 1, 0.0, MG.data(), 1);
            for (int a = 0; a < n_b; ++a) {
                at(a, n_b + j) = -2.0 * MG[a];
                at(n_b + j, a) = G[a];
            }
            at(n_b + j, n_b + j) = out.near_gap[j];
        }
        std::vector<int> ipiv(nc);
        lu_rcond(nc, cap.data(), ipiv.data(), out.rcond);
    }
    return out;
}

/// w[i*n + j] = c_ij (S c_i)_j for the first n_vec states, n = n_states.
std::vector<double> state_weights(const reks::SIResult& sir) {
    const int n = sir.n_states;
    const int n_rep = sir.n_vec;
    const BlockedMatrix& S = sir.overlap;
    // S is block-diagonal: each block of c is gathered, multiplied by its tile in one
    // GEMM, and scattered back.
    std::vector<double> w(static_cast<size_t>(n_rep) * n, 0.0);
    if (n_rep == 0) return w;
    std::vector<double> c_blk, sc_blk;
    for (int c = 0; c < S.n_blocks(); ++c) {
        const std::vector<int>& idx = S.blocks[c];
        const int b = static_cast<int>(idx.size());
        c_blk.assign(static_cast<size_t>(n_rep) * b, 0.0);
        sc_blk.assign(static_cast<size_t>(n_rep) * b, 0.0);
        for (int i = 0; i < n_rep; ++i)
            for (int r = 0; r < b; ++r)
                c_blk[static_cast<size_t>(i) * b + r] =
                    sir.coeffs[static_cast<size_t>(i) * n + idx[r]];
        C_DGEMM('N', 'T', n_rep, b, b, 1.0, c_blk.data(), b, const_cast<double*>(S.tile(c)), b,
                0.0, sc_blk.data(), b);
        for (int i = 0; i < n_rep; ++i)
            for (int r = 0; r < b; ++r) {
                const size_t ij = static_cast<size_t>(i) * n + idx[r];
                w[ij] = sir.coeffs[ij] * sc_blk[static_cast<size_t>(i) * b + r];
            }
    }
    return w;
}

}  // namespace si
}  // namespace reks
}  // namespace psi
