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

std::vector<std::vector<double>> family_rotations(const studio::FamilyBlocks& F, const studio::FONSnapshot& fons,
                                                  const studio::GeminalTemplate* T) {
    const int nf = F.n_family();
    std::vector<std::vector<double>> Ut(static_cast<size_t>(nf));
#pragma omp parallel for schedule(dynamic, 4)
    for (int p = 0; p < nf; ++p) Ut[p] = F.rotation_t(p, fons, T);
    return Ut;
}

void rotate_block(const studio::FamilyBlocks& F, int p, int q, const std::vector<std::vector<double>>& Ut,
                  const double* A, std::vector<double>& AU, std::vector<double>& B) {
    const int mxp = F.x_size(p), mpp = F.p_size(p), mxq = F.x_size(q), mpq = F.p_size(q);
    AU.resize(static_cast<size_t>(mxp) * mpq);
    B.resize(static_cast<size_t>(mpp) * mpq);
    C_DGEMM('N', 'T', mxp, mpq, mxq, 1.0, const_cast<double*>(A), mxq, const_cast<double*>(Ut[q].data()), mxq, 0.0,
            AU.data(), mpq);
    C_DGEMM('N', 'N', mpp, mpq, mxp, 1.0, const_cast<double*>(Ut[p].data()), mxp, AU.data(), mpq, 0.0, B.data(),
            mpq);
}

void CrossWeights::spread(int q, std::vector<double>& W) {
    const int mxp = F_.x_size(p_), mpp = F_.p_size(p_), mxq = F_.x_size(q), mpq = F_.p_size(q);
    W.assign(static_cast<size_t>(mxp) * mxq * nT_, 0.0);
    Xt_.resize(static_cast<size_t>(mpp) * mpq);
    T1_.resize(static_cast<size_t>(mxp) * mpq);
    Wt_.resize(static_cast<size_t>(mxp) * mxq);
    for (int t = 0; t < nT_; ++t) {
        bool any = false;
        for (size_t e = 0; e < Xt_.size(); ++e) {
            Xt_[e] = X_[e * nT_ + t];
            any = any || Xt_[e] != 0.0;
        }
        if (!any) continue;
        // T1 = Ut_p^T Xt (mxp x mpq), Wt = T1 Ut_q (mxp x mxq).
        C_DGEMM('T', 'N', mxp, mpq, mpp, 1.0, const_cast<double*>(Ut_[p_].data()), mxp, Xt_.data(), mpq, 0.0,
                T1_.data(), mpq);
        C_DGEMM('N', 'N', mxp, mxq, mpq, 1.0, T1_.data(), mpq, const_cast<double*>(Ut_[q].data()), mxq, 0.0,
                Wt_.data(), mxq);
        for (size_t e = 0; e < Wt_.size(); ++e) W[e * nT_ + t] = Wt_[e];
    }
}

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
    cw.C.assign(cw.off[n], 0.0);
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
        const double S_ii = studio::with_reader_cache(fons, K, fon_cache, [&](const auto& v, const double* fac) {
            return studio::coupling::eval_pair_S(cassette.config_overlap_rows(K), *cp, v,
                                                 studio::EvalCtx{cassette.fon_delta(), fac});
        });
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
    const studio::FamilyBlocks& F = si_cassette.family_blocks();
    const int n = F.n;
    H.n = n;
    H.diag.assign(n, 0.0);
    H.inv_S.assign(n, 0.0);
    H.e_cfg.assign(n, 0.0);
    S.reset(n, F.overlap_comps);
    H.blocks.reset(n, S.blocks);
    H.row_ptr = F.row_ptr;
    H.allocate_pairs();

    // Diagonals and intra-family pairs read the family FONs (the symbol-space fon_cache serves the primary
    // families); cross-family pairs read n_ref (F.ref_cache) and are rotated per block below.
    const studio::FONSnapshot& fons = reel.fon_state[si_cassette.sector()];
    const double fon_delta = si_cassette.fon_delta();
    std::vector<double> fon_cache;
    studio::build_fon_cache(si_cassette.factor(), si_cassette.n_factor(),
                            si_cassette.fon_value(), si_cassette.fon_value_ref(),
                            fons, fon_delta, fon_cache);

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
        for (size_t k = cw.off[i]; k < cw.off[i + 1]; ++k) C_sum += cw.C[k];
        norm_err = std::max(norm_err, std::abs(C_sum - cw.S[i]));
    }
    if (check_norm)
        outfile->Printf("\n  SI overlap diagonal: max_K |sum_L C_L(K) - S_KK| = %.3e over %d configs\n",
                        norm_err, n);
    H.cfg_off = std::move(cw.off);
    H.cfg_C = std::move(cw.C);

    // Damped elements scale H_ij by b50_factor(e_i - e_j), e_i = H.e_cfg[i].
    const bool b50_active = b50_live(hf_exchange_fraction);

    // The pair windows name microstates in the file's ids.
    const studio::FileLView<double> E_file(si_cassette, E_L);
    const studio::FileLView<int>    fock_row_file(si_cassette, reel.fock_act_row);
    const std::vector<double> x3 = studio::threeorb_values(
        cp, packs, fock_row_file.data(), reel.fock_act, si_cassette.n_active_orbitals());

    // (i, j) of one overlap block: H_ij into the H tile, S_ij into the S tile.
    auto put_tiles = [&](int i, int j, double H_ij, const double* S_ij) {
        const int c = S.block_of[i];
        const size_t b = static_cast<size_t>(S.dim(c));
        const size_t ij = static_cast<size_t>(S.pos_of[i]) * b + S.pos_of[j];
        const size_t ji = static_cast<size_t>(S.pos_of[j]) * b + S.pos_of[i];
        H.blocks.tile(c)[ij] = H_ij;
        H.blocks.tile(c)[ji] = H_ij;
        if (!S_ij) return;
        S.tile(c)[ij] = *S_ij;
        S.tile(c)[ji] = *S_ij;
    };
    // Catalog pairs of the rows of the pool and of the rotation partners, one window decode each:
    //   intra-family pool pair -> its slot at the family FONs (damped: times the B50 factor), tiles;
    //   cross-family pair      -> A_H = H(n_ref), A_S = S(n_ref) at its place in the block's ref_H / ref_S.
    H.ref_H.assign(F.ref_n, 0.0);
    H.ref_S.assign(F.ref_n, 0.0);
    size_t n_intra = 0;
#pragma omp parallel
    {
        studio::PairRowCursor cur = si_cassette.pair_cursor(studio::PairRowCursor::kValues);
#pragma omp for schedule(dynamic, 8) reduction(+ : n_intra)
        for (int x = 0; x < F.n_x; ++x) {
            size_t k_intra = 0;
            cur.seek_row(F.ext_K[x]);
            while (cur.next()) {
                const int y = F.ext_index(cur.key_j());
                if (y < 0) continue;
                const studio::coupling::PairShape& sh = cur.shape();
                const studio::coupling::PairValues& win = cur.values();
                if (F.fam[x] == F.fam[y]) {
                    if (x >= F.n || y >= F.n) continue;
                    double S_ij = 0.0;
                    auto eval = [&](const auto& v, const double* fc) {
                        const studio::EvalCtx ctx{fon_delta, fc};
                        if (sh.n_overlap_ref != 0) S_ij = studio::coupling::eval_pair_S(win.overlap_ref, cp, v, ctx);
                        return studio::coupling::eval_pair_H(win, cp, packs, v, E_file.data(), x3.data(), *active_eri,
                                                             ctx);
                    };
                    double H_ij = studio::with_reader_cache(fons, F.ext_K[x], fon_cache.data(), eval);
                    if (b50_active && sh.damped) H_ij *= b50_factor(H.e_cfg[x] - H.e_cfg[y]);
                    const size_t slot = F.row_ptr[x] + k_intra++;
                    H.col[slot] = y;
                    H.val[slot] = H_ij;
                    if (S.block_of[x] != S.block_of[y]) continue;
                    ++n_intra;
                    put_tiles(x, y, H_ij, &S_ij);
                    continue;
                }
                const studio::EvalCtx ref_ctx{fon_delta, F.ref_cache.data()};
                const double H_ref = studio::coupling::eval_pair_H(win, cp, packs, F.ref_fons, E_file.data(),
                                                                   x3.data(), *active_eri, ref_ctx);
                const int a = F.fam[x] < F.fam[y] ? x : y, b = a == x ? y : x;
                const size_t o = F.blk_ref[F.block(F.fam[a], F.fam[b])] +
                                 static_cast<size_t>(F.xpos[a]) * F.x_size(F.fam[b]) + F.xpos[b];
                H.ref_H[o] = H_ref;
                if (sh.n_overlap_ref != 0)
                    H.ref_S[o] = studio::coupling::eval_pair_S(win.overlap_ref, cp, F.ref_fons, ref_ctx);
            }
        }
    }

    // Coupled family block (p, q > p): B = Ut_p A Ut_q^T over the pool members into the block's slots (damped
    // block: B_ij b50_factor(e_i - e_j)), the same for S without damping.
    const std::vector<std::vector<double>> Ut = family_rotations(F, fons, si_cassette.geminal_templates());
    const int nf = F.n_family();
#pragma omp parallel reduction(+ : n_intra)
    {
        std::vector<double> AU, B, BS;
#pragma omp for schedule(dynamic, 1)
        for (int p = 0; p < nf; ++p) {
            for (size_t k = F.blk_off[p]; k < F.blk_off[p + 1]; ++k) {
                const int q = F.blk_q[k];
                const int mpq = F.p_size(q);
                const bool with_s = F.blk_overlap[k] != 0;
                rotate_block(F, p, q, Ut, H.ref_H.data() + F.blk_ref[k], AU, B);
                if (with_s) rotate_block(F, p, q, Ut, H.ref_S.data() + F.blk_ref[k], AU, BS);
                const bool damp = b50_active && F.blk_damped[k] != 0;
                F.for_pool_pairs(p, q, [&](int ib, int jb, int i, int j) {
                    const size_t slot = F.cross0[i] + F.blk_coff[k] + jb;
                    double H_ij = B[static_cast<size_t>(ib) * mpq + jb];
                    if (damp) H_ij *= b50_factor(H.e_cfg[i] - H.e_cfg[j]);
                    H.col[slot] = j;
                    H.val[slot] = H_ij;
                    if (S.block_of[i] != S.block_of[j]) return;
                    ++n_intra;
                    put_tiles(i, j, H_ij, with_s ? &BS[static_cast<size_t>(ib) * mpq + jb] : nullptr);
                });
            }
        }
    }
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
    const studio::FamilyBlocks& fb = si_cassette.family_blocks();
    const int n_x = fb.n_x;
    const int nf = fb.n_family();
    const studio::GeminalTemplate* const T = si_cassette.geminal_templates();

    // H holds C_L(K_i), e_cfg, inv_S and the damped H_ij at reel.fon_state of the sector; a snapshot that is that same
    // object reads them from H, any other one evaluates them here.
    const studio::FONSnapshot& fons_H = reel.fon_state[si_cassette.sector()];
    const studio::FONSnapshot& fons = final_form && fin->fons ? *fin->fons : fons_H;
    const bool own_diag = &fons != &fons_H;
    const studio::coupling::CouplingPools cp = si_cassette.coupling_pools();
    const double fon_delta = si_cassette.fon_delta();
    // Factor values of every FON reader with their derivatives (rc) when the final form has variables, else the
    // symbol-space values alone; sym_cache = the symbol-space values.
    studio::grad::ReaderCaches rc;
    std::vector<double> fon_cache;
    if (n_var > 0)
        rc = studio::grad::make_reader_caches(si_cassette, cp, si_cassette.n_factor(), fons, fin->index);
    else
        studio::build_fon_cache(si_cassette.factor(), si_cassette.n_factor(), si_cassette.fon_value(),
                                si_cassette.fon_value_ref(), fons, fon_delta, fon_cache);
    const double* const sym_cache = n_var > 0 ? rc.fac0.data() : fon_cache.data();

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
        own_diag ? config_weights(si_cassette, fons, reel.E_L, sym_cache, &cp) : ConfigWeights{};
    const size_t* const cfg_off = own_diag ? cw.off.data() : H.cfg_off.data();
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
    std::vector<double> dRd, dS, de;
    if (n_var > 0) {
        const studio::grad::FonVarIndex& index = *fin->index;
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
            dS = studio::grad::diag_dS_all(si_cassette, cp, rc, n_var);
            de = damping_arg_derivs(n, n_var, inv_S, e_cfg, dH, dS);
        }
    }

    // An intra-family pair reads the FONs of its family: through rc with dQ, else sym_cache (primary family) or the
    // family view evaluated directly. fn(reader, fac).
    auto with_reader = [&](int K, auto&& fn) {
        if (n_var > 0) return fn(fons, rc.fac_of(K));
        return studio::with_reader_cache(fons, K, sym_cache, fn);
    };

    // Cross-family family-basis element (i of p, j of q): H_ij = D_ij B_ij, B = Ut_p A Ut_q^T, A = H(n_ref) over the ext
    // members (FON-free, H.ref_H), D_ij = b50(e_i - e_j) on a damped block, else 1. An undamped block enters g and Q
    // through d = U c over the ext members,
    //   c_p^T R_b,pq c_q = d_p^T R_b(A) d_q,   d_x = sum_i Ut_p[ppos i, xpos x] c_i,
    // R_b(A) the catalog pairs on the unit inputs at n_ref; a damped block carries the four-orbital channel alone
    // (R_b(A) = 0), its R_b is the damping chain of each family-basis element.
    const std::vector<std::vector<double>> Ut = family_rotations(fb, fons, T);
    std::vector<double> dc(static_cast<size_t>(n_x), 0.0);
#pragma omp parallel for schedule(dynamic, 4)
    for (int p = 0; p < nf; ++p) {
        const int mxp = fb.x_size(p);
        for (int ib = 0; ib < fb.p_size(p); ++ib) {
            const double ci = c[fb.p_mem[fb.p_off[p] + ib]];
            if (ci == 0.0) continue;
            const double* u = Ut[p].data() + static_cast<size_t>(ib) * mxp;
            for (int a = 0; a < mxp; ++a) dc[fb.x_mem[fb.x_off[p] + a]] += u[a] * ci;
        }
    }

    // FON variables of the closed units of each family p: v = index.at(gen, cell, comp) of unit k, with
    // dU = dUt_p/dx_v (rotation_t_deriv).
    struct UnitVar {
        int v;
        std::vector<double> dU;
    };
    std::vector<std::vector<UnitVar>> fam_vars(n_var > 0 ? static_cast<size_t>(nf) : 0);
#pragma omp parallel for schedule(dynamic, 4)
    for (int p = 0; p < static_cast<int>(fam_vars.size()); ++p)
        fb.for_unit_vars(p, fons, *fin->index, [&](int k, int comp, int v) {
            fam_vars[p].push_back({v, fb.rotation_t_deriv(p, k, comp, fons, T)});
        });

    // Damped cross-family blocks (B50 live), entry e = e0 + ib mpq + jb of block k = (p, q):
    //   hd[e]                 H_ij at the walk's snapshot (own_diag; at H's snapshot H.val holds it),
    //   dB[db0 + e' nv + a]   with dQ, dB_ij/dx_v over the nv variables of p then q (e' = e - e0):
    //                         (dUt_p A Ut_q^T)_ij for v of p,  (Ut_p A dUt_q^T)_ij for v of q.
    struct DampedBlock {
        int    p;
        size_t k, e0, db0, nv;
    };
    std::vector<DampedBlock> dblk;
    std::vector<int64_t> dblk_of(b50 ? fb.blk_q.size() : 0, -1);
    size_t n_e = 0, n_db = 0;
    if (b50)
        for (int p = 0; p < nf; ++p)
            for (size_t k = fb.blk_off[p]; k < fb.blk_off[p + 1]; ++k) {
                if (!fb.blk_damped[k]) continue;
                const int q = fb.blk_q[k];
                const size_t m = static_cast<size_t>(fb.p_size(p)) * fb.p_size(q);
                const size_t nv = n_var > 0 ? fam_vars[p].size() + fam_vars[q].size() : 0;
                dblk_of[k] = static_cast<int64_t>(dblk.size());
                dblk.push_back({p, k, n_e, n_db, nv});
                n_e += m;
                n_db += m * nv;
            }
    std::vector<double> hd(own_diag ? n_e : 0), dB(n_db);
#pragma omp parallel
    {
        std::vector<double> B, AU, UA, M;
#pragma omp for schedule(dynamic, 1)
        for (size_t a = 0; a < dblk.size(); ++a) {
            const DampedBlock& db = dblk[a];
            const int p = db.p, q = fb.blk_q[db.k];
            const int mpp = fb.p_size(p), mpq = fb.p_size(q), mxp = fb.x_size(p), mxq = fb.x_size(q);
            const size_t m = static_cast<size_t>(mpp) * mpq;
            double* const A = const_cast<double*>(H.ref_H.data() + fb.blk_ref[db.k]);
            // AU = A Ut_q^T (mxp x mpq), UA = Ut_p A (mpp x mxq).
            if (own_diag) {
                rotate_block(fb, p, q, Ut, A, AU, B);
                fb.for_pool_pairs(p, q, [&](int ib, int jb, int i, int j) {
                    const size_t e = static_cast<size_t>(ib) * mpq + jb;
                    hd[db.e0 + e] = B[e] * b50_factor(e_cfg[i] - e_cfg[j]);
                });
            }
            if (db.nv == 0) continue;
            if (!own_diag) {
                AU.resize(static_cast<size_t>(mxp) * mpq);
                C_DGEMM('N', 'T', mxp, mpq, mxq, 1.0, A, mxq, const_cast<double*>(Ut[q].data()), mxq, 0.0,
                        AU.data(), mpq);
            }
            UA.resize(static_cast<size_t>(mpp) * mxq);
            M.resize(m);
            C_DGEMM('N', 'N', mpp, mxq, mxp, 1.0, const_cast<double*>(Ut[p].data()), mxp, A, mxq, 0.0, UA.data(),
                    mxq);
            size_t col = 0;
            auto put = [&]() {
                for (size_t e = 0; e < m; ++e) dB[db.db0 + e * db.nv + col] = M[e];
                ++col;
            };
            for (const UnitVar& uv : fam_vars[p]) {
                C_DGEMM('N', 'N', mpp, mpq, mxp, 1.0, const_cast<double*>(uv.dU.data()), mxp, AU.data(), mpq, 0.0,
                        M.data(), mpq);
                put();
            }
            for (const UnitVar& uv : fam_vars[q]) {
                C_DGEMM('N', 'T', mpp, mpq, mxq, 1.0, UA.data(), mxq, const_cast<double*>(uv.dU.data()), mxq, 0.0,
                        M.data(), mpq);
                put();
            }
        }
    }

    // Per thread the pool rows [first[t], first[t+1]) of H.row_partition, then the rotation-partner rows
    // n + t, n + t + n_thr, ... family-basis element (i, j) of one family or of a damped block, coefficient cc = 2 c_i c_j,
    // its span vector r = R_ij (touched entries listed):
    //   g += c_i^2 R_ii + cc r,  Q[i] += c_i R_ii + c_j r,  Q[j] += c_i r (scatter buffer of the chunk),
    //   dQ[v] += c_i^2 dR_ii/dn_v + cc dr/dn_v.
    // Damped element, D = e_i - e_j, l = d ln(b50)/dD, l' = dl/dD, dA_p = A_i,p - A_j,p:
    //   r_p = H_ij l dA_p,  X += w dA dA^T,  Dr[i] += w dA,  Dr[j] -= w dA,  w = cc H_ij (l^2 + l'),
    //   dr_p/dn_v = (d du_v + H_ij l dD_v) l dA_p + H_ij l' dD_v dA_p + H_ij l d(dA_p)/dn_v,
    //   d = b50(D), du_v = du_ij/dn_v, dD_v = de_i,v - de_j,v, dA_i,p/dn_v = inv_S_i (dRd_i,p,v - A_i,p dS_ii,v).
    // Catalog pair (x, y) of an undamped cross block, r = R_b(A)_xy:
    //   g += 2 d_x d_y r,  Q_ext[x] += d_y r,  Q_ext[y] += d_x r (scatter rows n + y);
    // after the walk Q[i] += sum_x Ut_p[ppos i, xpos x] Q_ext[x] and dQ[v] += 2 sum_x (dUt_p/dx_v^T c_p)_x Q_ext[x].
    int n_thr = 1;
#ifdef _OPENMP
    n_thr = omp_get_max_threads();
#endif
    const std::vector<int> first = H.row_partition(n_thr);
    // Scatter rows: Q of the pool, then Q_ext of the ext members.
    const size_t n_sc = static_cast<size_t>(n) + n_x;
    std::vector<double> Q_ext(final_form ? static_cast<size_t>(n_x) * n_b : 0, 0.0);
    // Q columns per walk: the n_sc x w_chunk scatter buffers of all threads within the free memory.
    const int w_chunk =
        final_form ? static_cast<int>(std::clamp(static_cast<double>(free_doubles()) /
                                                     (static_cast<double>(n_sc) * n_thr),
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
                buf[t].assign(n_sc * w, 0.0);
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
            // use(b, r_b) over the touched entries of r, then r = 0.
            auto flush = [&](auto&& use) {
                for (int b : touched) {
                    use(b, r[b]);
                    r[b] = 0.0;
                    is_touched[b] = 0;
                }
                touched.clear();
            };
            // Family-basis element (i, j) of the pool, row i of this thread.
            auto flush_pool = [&](int i, int j, double ci, double cj, bool damped) {
                const double cc = 2.0 * ci * cj;
                flush([&](int b, double x) {
                    if (first_walk) {
                        g[b] += cc * x;
                        if (damped) g50[b] += cc * x;
                    }
                    if (final_form && b >= b0 && b < b0 + w) {
                        tab.Q[static_cast<size_t>(i) * n_b + b] += cj * x;
                        sc[static_cast<size_t>(j) * w + (b - b0)] += ci * x;
                    }
                });
            };
            std::vector<double> dA(static_cast<size_t>(na));
            studio::grad::FonDerivAcc term_acc(n_var), du(n_var);
            studio::PairRowCursor cur = si_cassette.pair_cursor(studio::PairRowCursor::kValues);
            // E_L -> sum_r n_{L,r} (Y_b)_rr of a term of weight wt at file microstate l.
            auto add_e = [&](double wt, int64_t l) {
                const studio::Microstate& m = occ_cassette.microstate(run[l]);
                for (int p = 0; p < na; ++p)
                    if (const int occ = m.alpha[p] + m.beta[p]) add(b_diag[p], wt * occ);
            };
            // Catalog pair (x, y) of two families on the cursor: R_b(A)_xy at n_ref; nothing on a damped pair.
            auto cross_pair = [&](int x, int y) {
                if (cur.shape().damped) return;
                const double ax = dc[x], ay = dc[y];
                if (final_form ? (ax == 0.0 && ay == 0.0) : ax * ay == 0.0) return;
                studio::coupling::for_each_pair_H_term(
                    cur.values(), cp, packs, fb.ref_fons, studio::EvalCtx{fon_delta, fb.ref_cache.data()},
                    [&](double wt, int64_t l, const studio::coupling::ValTerm&) { add_e(wt, l); },
                    [&](double wt, const studio::coupling::ThreeOrbTerm& f) {
                        add(x3_b[f.index], wt * x3_v[f.index]);
                    },
                    nullptr);
                flush([&](int b, double v) {
                    if (first_walk) g[b] += 2.0 * ax * ay * v;
                    if (final_form && b >= b0 && b < b0 + w) {
                        Q_ext[static_cast<size_t>(x) * n_b + b] += ay * v;
                        sc[(static_cast<size_t>(n) + y) * w + (b - b0)] += ax * v;
                    }
                });
            };
            // Damped family-basis element (i, j) of value H_ij, du = du_ij/dx_v of its undamped value (read with dQ).
            auto damped_element = [&](int i, int j, double H_ij) {
                const double cc = 2.0 * c[i] * c[j];
                const double D = e_cfg[i] - e_cfg[j];
                const double d = b50_factor(D);
                const double l = b50_log_derivative(D);
                const double lp = b50_log_derivative2(D);
                const double* const Ri = Rd.data() + static_cast<size_t>(i) * na;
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
                if (!dq_on) return;
                const double* dRi = dRd.data() + static_cast<size_t>(i) * na * n_var;
                const double* dRj = dRd.data() + static_cast<size_t>(j) * na * n_var;
                for (int v = 0; v < n_var; ++v) {
                    const size_t iv = static_cast<size_t>(i) * n_var + v;
                    const size_t jv = static_cast<size_t>(j) * n_var + v;
                    const double dD = de[iv] - de[jv];
                    const double dHd = d * du.out[v] + H_ij * l * dD;
                    for (int p = 0; p < na; ++p) {
                        const double ddA =
                            inv_S[i] * (dRi[static_cast<size_t>(p) * n_var + v] - inv_S[i] * Ri[p] * dS[iv]) -
                            inv_S[j] * (dRj[static_cast<size_t>(p) * n_var + v] - inv_S[j] * Rj[p] * dS[jv]);
                        dQ[static_cast<size_t>(v) * n_b + b_diag[p]] +=
                            cc * (dHd * l * dA[p] + H_ij * lp * dD * dA[p] + H_ij * l * ddA);
                    }
                }
            };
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
                } else if (ci == 0.0 && dc[i] == 0.0) {
                    continue;
                }
                const int K_i = si_cassette.K_indices[i];
                const int p_i = fb.fam[i];
                size_t k_intra = 0;
                cur.seek_row(K_i);
                while (cur.next()) {
                    const int j = fb.ext_index(cur.key_j());
                    if (j < 0) continue;
                    if (fb.fam[j] != p_i) {
                        cross_pair(i, j);
                        continue;
                    }
                    if (j >= n) continue;
                    const size_t s = fb.row_ptr[i] + k_intra++;
                    const double cj = c[j];
                    const double cc = 2.0 * ci * cj;
                    if (final_form ? (ci == 0.0 && cj == 0.0) : cc == 0.0) continue;
                    const studio::coupling::PairValues& win = cur.values();
                    const bool damped = b50 && cur.shape().damped;
                    if (!damped) {
                        with_reader(K_i, [&](const auto& reader, const double* fac) {
                            studio::coupling::for_each_pair_H_term(
                                win, cp, packs, reader, studio::EvalCtx{fon_delta, fac},
                                [&](double wt, int64_t l, const studio::coupling::ValTerm& e) {
                                    add_e(wt, l);
                                    if (!dq_on) return;
                                    const studio::Microstate& m = occ_cassette.microstate(run[l]);
                                    studio::grad::grad_fon_product_deriv_terms(
                                        cp.factor_ref, e.fon_off, e.fon_n, fac, rc.dfac_of(K_i), term_acc,
                                        [&](int v, double dv) {
                                            const double x = cc * e.coeff * dv;
                                            for (int p = 0; p < na; ++p)
                                                if (const int occ = m.alpha[p] + m.beta[p])
                                                    dQ[static_cast<size_t>(v) * n_b + b_diag[p]] += x * occ;
                                        });
                                },
                                [&](double wt, const studio::coupling::ThreeOrbTerm& f) {
                                    add(x3_b[f.index], wt * x3_v[f.index]);
                                    if (!dq_on) return;
                                    studio::grad::grad_fon_product_deriv_terms(
                                        cp.factor_ref, f.fon_off, f.fon_n, fac, rc.dfac_of(K_i), term_acc,
                                        [&](int v, double dv) {
                                            dQ[static_cast<size_t>(v) * n_b + x3_b[f.index]] +=
                                                cc * f.coeff * dv * x3_v[f.index];
                                        });
                                },
                                nullptr);
                        });
                    } else {
                        if (final_form && !fin->active_eri) {
#pragma omp atomic write
                            missing_eri = 1;
                            continue;
                        }
                        // The SI builder's damped element: eval_pair_H times the B50 factor (the window carries
                        // the four-orbital channel alone, so x3 is not read); H's slot at its own snapshot.
                        const double H_ij =
                            own_diag ? with_reader(K_i,
                                                   [&](const auto& reader, const double* fac) {
                                                       return studio::coupling::eval_pair_H(
                                                           win, cp, packs, reader, E_file.data(), nullptr,
                                                           *fin->active_eri, studio::EvalCtx{fon_delta, fac});
                                                   }) *
                                           b50_factor(e_cfg[i] - e_cfg[j])
                                     : H.val[s];
                        if (dq_on)
                            studio::grad::eval_pair_dH_dn_all(win, cp, packs, E_file.data(), nullptr,
                                                              *fin->active_eri, rc.fac_of(K_i), rc.dfac_of(K_i), du);
                        damped_element(i, j, H_ij);
                        du.clear();
                    }
                    flush_pool(i, j, ci, cj, damped);
                }
                if (!b50) continue;
                // Damped cross-family elements of row i: the blocks (p_i, q > p_i) it owns.
                fb.for_cross_slots(i, [&](size_t k) { return fb.blk_damped[k] != 0; }, [&](int j, size_t s, size_t k) {
                    const double cj = c[j];
                    if (final_form ? (ci == 0.0 && cj == 0.0) : ci * cj == 0.0) return;
                    const DampedBlock& db = dblk[static_cast<size_t>(dblk_of[k])];
                    const size_t e = static_cast<size_t>(fb.ppos[i]) * fb.p_size(fb.fam[j]) + fb.ppos[j];
                    if (dq_on) {
                        const std::vector<UnitVar>& vp = fam_vars[p_i];
                        const std::vector<UnitVar>& vq = fam_vars[fb.fam[j]];
                        const double* row = dB.data() + db.db0 + e * db.nv;
                        for (size_t a = 0; a < vp.size(); ++a) du.add(vp[a].v, row[a]);
                        for (size_t a = 0; a < vq.size(); ++a) du.add(vq[a].v, row[vp.size() + a]);
                    }
                    damped_element(i, j, own_diag ? hd[db.e0 + e] : H.val[s]);
                    du.clear();
                    flush_pool(i, j, ci, cj, true);
                });
            }
            for (int x = n + t; x < n_x; x += n_thr) {
                if (!final_form && dc[x] == 0.0) continue;
                cur.seek_row(fb.ext_K[x]);
                while (cur.next()) {
                    const int y = fb.ext_index(cur.key_j());
                    if (y >= 0 && fb.fam[y] != fb.fam[x]) cross_pair(x, y);
                }
            }
        }
        if (missing_eri)
            throw PSIEXCEPTION("reks::si::polarizer_walk: the final form visits a B50-damped pair and needs the "
                               "active ERIs of its coupling.");
        if (!final_form) continue;
        // Partner rows of the chunk, threads in order: Q[j, b0 + x] (rows j < n), Q_ext[y, b0 + x] (rows n + y).
#pragma omp parallel for schedule(static)
        for (size_t row = 0; row < n_sc; ++row) {
            double* const dst = row < static_cast<size_t>(n) ? tab.Q.data() + row * n_b + b0
                                                             : Q_ext.data() + (row - n) * n_b + b0;
            for (int t = 0; t < n_thr; ++t)
                for (int x = 0; x < w; ++x) dst[x] += buf[t][row * w + x];
        }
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
    // Undamped cross blocks per family p (Qx = Q_ext rows of p's ext members, mxp x n_b):
    //   Q[p_mem] += Ut_p Qx,   dQ[v] += 2 (dUt_p/dx_v^T c_p)^T Qx   for v a variable of p.
#pragma omp parallel
    {
        std::vector<double> Qx, Qp, dd;
#pragma omp for schedule(dynamic, 1)
        for (int p = 0; p < nf; ++p) {
            const int mpp = fb.p_size(p), mxp = fb.x_size(p);
            Qx.resize(static_cast<size_t>(mxp) * n_b);
            Qp.resize(static_cast<size_t>(mpp) * n_b);
            for (int a = 0; a < mxp; ++a)
                std::copy_n(Q_ext.data() + static_cast<size_t>(fb.x_mem[fb.x_off[p] + a]) * n_b, n_b,
                            Qx.data() + static_cast<size_t>(a) * n_b);
            C_DGEMM('N', 'N', mpp, n_b, mxp, 1.0, const_cast<double*>(Ut[p].data()), mxp, Qx.data(), n_b, 0.0,
                    Qp.data(), n_b);
            for (int ib = 0; ib < mpp; ++ib) {
                double* const q = tab.Q.data() + static_cast<size_t>(fb.p_mem[fb.p_off[p] + ib]) * n_b;
                for (int b = 0; b < n_b; ++b) q[b] += Qp[static_cast<size_t>(ib) * n_b + b];
            }
            if (n_var == 0) continue;
            dd.resize(static_cast<size_t>(mxp));
            for (const UnitVar& uv : fam_vars[p]) {
                std::fill(dd.begin(), dd.end(), 0.0);
                for (int ib = 0; ib < mpp; ++ib) {
                    const double ci = c[fb.p_mem[fb.p_off[p] + ib]];
                    for (int a = 0; a < mxp; ++a) dd[a] += uv.dU[static_cast<size_t>(ib) * mxp + a] * ci;
                }
                C_DGEMV('T', mxp, n_b, 2.0, Qx.data(), n_b, dd.data(), 1, 1.0,
                        tab.dQ.data() + static_cast<size_t>(uv.v) * n_b, 1);
            }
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
    if (!single && M != nullptr)
        throw PSIEXCEPTION("reks::si::polarizer_response: column energies take no kernel.");
    if (Q.size() != static_cast<size_t>(n) * n_b)
        throw PSIEXCEPTION("reks::si::polarizer_response: Q is not n x n_b.");
    const int root = single ? e0 : -1;
    const double E_P = single ? v.E[root] : 0.0;
    const int n_ghost = v.n_ghost;
    if (sir.iterative) {
        // Requires every root at or below the column energies among the kept rows: the chain of neighbours
        // E_j - E_{j-1} <= degen_tol from the top excluded root e0 + ne - 1 ends below the last kept row, or every
        // retained root computed.
        const bool every_root = static_cast<int>(sir.energies.size()) >= sir.s_rank;
        const int top = e0 + ne - 1;
        if (!every_root && cluster_cut(v.E, v.n_rows, top + 1, v.n_rows, top + 1, degen_tol) == v.n_rows)
            throw PSIEXCEPTION("reks::si::polarizer_response: the Davidson rows end inside the degeneracy chain "
                               "of root " + std::to_string(top) + ".");
    } else if (!v.complete) {
        throw PSIEXCEPTION("reks::si::polarizer_response: the direct path needs every retained root (" +
                           std::to_string(sir.n_physical) + " physical + " + std::to_string(sir.n_ghost) +
                           " ghost); kept " + std::to_string(v.n_rows) + " + " + std::to_string(n_ghost) + ".");
    }

    // Gt = C Q (n_vec x n_b), rows c_J^T Q; the excluded rows [e0, e0 + ne) moved to excl_G and zeroed in Gt;
    // the ghost rows in Gg. With the kernel M: kappa_J = Gt_J M Gt_J^T, from GM = Gt M.
    const int n_vec = v.n_rows;
    const int n_part = n_vec - ne;
    out.n_rows = n_vec;
    std::vector<double> Gt(static_cast<size_t>(n_vec) * n_b, 0.0), Gg(static_cast<size_t>(n_ghost) * n_b, 0.0);
    double* const Gt_excl = Gt.data() + static_cast<size_t>(e0) * n_b;
    if (n_b > 0) {
        C_DGEMM('N', 'N', n_vec, n_b, n, 1.0, const_cast<double*>(v.rows), n, const_cast<double*>(Q.data()), n_b, 0.0,
                Gt.data(), n_b);
        if (n_ghost > 0)
            C_DGEMM('N', 'N', n_ghost, n_b, n, 1.0, const_cast<double*>(v.ghost_rows), n,
                    const_cast<double*>(Q.data()), n_b, 0.0, Gg.data(), n_b);
    }
    out.excl_G.assign(Gt_excl, Gt_excl + static_cast<size_t>(ne) * n_b);
    std::fill_n(Gt_excl, static_cast<size_t>(ne) * n_b, 0.0);
    std::vector<double> GM(M && n_b > 0 && n_part > 0 ? Gt.size() : 0);
    if (!GM.empty())
        C_DGEMM('N', 'N', n_vec, n_b, n_b, 1.0, Gt.data(), n_b, const_cast<double*>(M), n_b, 0.0, GM.data(), n_b);

    // Gt -> Gs in place: Gs = Gt / gap_J on the spectral partners, 0 on the near partners (Gt saved to near_G);
    // lambda0 = -C^T Gs. gap_J = E_J - E_P (one energy), E_J - E_col[b] per column otherwise.
    auto E_of = [&](int b) { return single ? E_P : E_col[b]; };
    for (int J = 0; J < n_vec; ++J) {
        if (J == e0) {
            J += ne - 1;
            continue;
        }
        double* const G = Gt.data() + static_cast<size_t>(J) * n_b;
        if (single) {
            const double gap = v.E[J] - E_P;
            if (out.nearest < 0 || std::abs(gap) < std::abs(out.gap)) {
                out.nearest = J;
                out.gap = gap;
            }
            const double kappa = GM.empty() ? 0.0 : C_DDOT(n_b, GM.data() + static_cast<size_t>(J) * n_b, 1,
                                                            const_cast<double*>(G), 1);
            if (std::abs(gap) <= degen_tol || (M && std::abs(gap) <= 2.0 * std::abs(kappa))) {
                out.near.push_back(J);
                out.near_gap.push_back(gap);
                out.near_c.insert(out.near_c.end(), v.rows + static_cast<size_t>(J) * n,
                                  v.rows + static_cast<size_t>(J + 1) * n);
                out.near_G.insert(out.near_G.end(), G, G + n_b);
                std::fill_n(G, n_b, 0.0);
                continue;
            }
        }
        ++out.n_spectral;
        for (int b = 0; b < n_b; ++b) {
            const double gap = v.E[J] - E_of(b);
            if (!single && std::abs(gap) <= degen_tol)
                throw PSIEXCEPTION("reks::si::polarizer_response: root " + std::to_string(J) +
                                   " outside the excluded set lies within REKS_GRAD_DEGEN_TOL of a column energy.");
            G[b] /= gap;
        }
    }
    out.n_spectral += n_ghost;
    out.n_ghost = n_ghost;
    out.min_ghost_gap = n_ghost > 0 ? std::numeric_limits<double>::infinity() : 0.0;
    for (int g = 0; g < n_ghost; ++g) {
        double* const G = Gg.data() + static_cast<size_t>(g) * n_b;
        for (int b = 0; b < n_b; ++b) {
            const double gap = v.ghost_E[g] - E_of(b);
            out.min_ghost_gap = std::min(out.min_ghost_gap, std::abs(gap));
            G[b] /= gap;
        }
    }
    out.lambda0.assign(static_cast<size_t>(n) * n_b, 0.0);
    if (n_b > 0) {
        if (n_part > 0)
            C_DGEMM('T', 'N', n, n_b, n_vec, -1.0, const_cast<double*>(v.rows), n, Gt.data(), n_b, 0.0,
                    out.lambda0.data(), n_b);
        if (n_ghost > 0)
            C_DGEMM('T', 'N', n, n_b, n_ghost, -1.0, const_cast<double*>(v.ghost_rows), n, Gg.data(), n_b, 1.0,
                    out.lambda0.data(), n_b);
    }
    std::vector<double>().swap(Gt);
    std::vector<double>().swap(Gg);

    if (sir.iterative) {
        // Complement: lambda0[:, b] -= x_b, x_b = (H - E_b S)^+ Q[:, b] above the kept rows, E_b = E_P or E_col[b].
        DavidsonSettings set;
        set.s_identity = sir.overlap_sigma == 0.0;
        set.sigma = sir.overlap_sigma;
        set.tol = tol;
        std::vector<double> rhs(static_cast<size_t>(n_b) * n);
        for (int i = 0; i < n; ++i)
            for (int b = 0; b < n_b; ++b) rhs[static_cast<size_t>(b) * n + i] = Q[static_cast<size_t>(i) * n_b + b];
        const std::vector<double> E_b = single ? std::vector<double>(n_b, E_P) : std::vector<double>(E_col, E_col + n_b);
        out.pcg = complement_solve(sir.hamiltonian, sir.overlap, sir.s_evals, sir.s_evecs, set, E_b, v.rows, n_vec, rhs);
        out.complement = true;
        C_DAXPY(out.pcg.x.size(), -1.0, out.pcg.x.data(), 1, out.lambda0.data(), 1);
        std::vector<double>().swap(out.pcg.x);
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
