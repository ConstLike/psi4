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
#include "reks_studio_eval.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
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
    S.reset(n, overlap_blocks(si_cassette, H.row_ptr));
    H.blocks.reset(n, S.blocks);
    H.allocate_pairs();

    const studio::FONSnapshot& fons = reel.fon_state[si_cassette.sector()];

    // C_K holds C_L(K_i); compute_C_L sizes it on first touch per thread.
    thread_local std::vector<double> C_K;

    // FON factors depend only on the snapshot, not on the config or pair.
    std::vector<double> fon_cache;
    studio::build_fon_cache(si_cassette.factor(), si_cassette.n_factor(),
                            si_cassette.fon_value(), si_cassette.fon_value_ref(),
                            fons, &f_interp, fon_cache);

    const studio::coupling::CouplingPools cp = si_cassette.coupling_pools();

    // Diagonal: H[i,i] = sum_L C_L(K_i) E_L, S[i,i] = the config's diagonal overlap rows.
    // At report level 4, norm_err = max_i |sum_L C_L(K_i) - S[i,i]| (H[i,i] at E_L = 1).
    const bool check_norm = reports(4);
    double norm_err = 0.0;
    double* const H_diag = H.diag.data();
#pragma omp parallel for schedule(static) reduction(max : norm_err)
    for (int i = 0; i < n; ++i) {
        const int K_i = si_cassette.K_indices[i];
        si_cassette.compute_C_L(K_i, fons, C_K, fon_cache.data());
        double E_K = 0.0, C_sum = 0.0;
        for (int L : si_cassette.config_microstate_writes(K_i)) {
            E_K += C_K[L] * E_L[L];
            C_sum += C_K[L];
        }
        H_diag[i] = E_K;
        const double S_ii = studio::coupling::eval_pair_S(si_cassette.config_overlap_rows(K_i), cp,
                                                          fons, fon_cache.data());
        const int c = S.block_of[i];
        const size_t ii = static_cast<size_t>(S.pos_of[i]) * S.dim(c) + S.pos_of[i];
        S.tile(c)[ii] = S_ii;
        H.blocks.tile(c)[ii] = E_K;
        if (check_norm) norm_err = std::max(norm_err, std::abs(C_sum - S_ii));
    }
    if (check_norm)
        outfile->Printf("\n  SI overlap diagonal: max_K |sum_L C_L(K) - S_KK| = %.3e over %d configs\n",
                        norm_err, n);

    // Off-diagonals: one slot per in-cassette pair; B50 damping uses the diagonal filled
    // above and the pair's damped flag.
    const bool b50_active = hf_exchange_fraction < 1.0 - 1e-10;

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

                // H_ii, H_jj: written by the earlier loop, already final here.
                if (b50_active && sh.damped) {
                    const double dE = H_diag[i] - H_diag[j];
                    const double dE4 = dE * dE * dE * dE;
                    H_ij *= kDampScale * std::exp(-kDampExponent * dE4);
                }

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
    result.iterative   = solver.mode == SolverChoice::Mode::Davidson ||
                       (solver.mode == SolverChoice::Mode::Auto && n > kDirectMaxDim);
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
        if (evec_rows.size() < static_cast<size_t>(result.n_vec) * n)
            throw PSIEXCEPTION("reks::si::diagonalize: the Davidson solver returned fewer eigenvectors "
                               "than the resolved state count");
        evec_rows.resize(static_cast<size_t>(result.n_vec) * n);
        result.coeffs = std::move(evec_rows);
    } else {
        result.coeffs.resize(static_cast<size_t>(result.n_vec) * n);
#pragma omp parallel for schedule(static)
        for (int i = 0; i < result.n_vec; ++i) {
            double* const c_row_i = result.coeffs.data() + static_cast<size_t>(i) * n;
            const double* const ev = evecs.data() + i;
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
