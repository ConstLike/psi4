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
#include "reks_math.h"
#include "reks_report.h"
#include "reks_report_level.h"
#include "reks_studio_eval.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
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
/// with a nonempty overlap channel). Numbered by the first index they claim.
std::vector<std::vector<int>> overlap_blocks(const studio::Cassette& si_cassette) {
    const int n = static_cast<int>(si_cassette.K_indices.size());
    std::vector<int> parent(n);
    for (int i = 0; i < n; ++i) parent[i] = i;
    auto find = [&parent](int x) {
        while (parent[x] != x) { parent[x] = parent[parent[x]]; x = parent[x]; }
        return x;
    };

    const int* row_ptr = si_cassette.pair_row_ptr();
    const int* key_j   = si_cassette.pair_key_j();
    if (row_ptr != nullptr && key_j != nullptr) {
        for (int i = 0; i < n; ++i) {
            const int K_i = si_cassette.K_indices[i];
            for (long long p = row_ptr[K_i]; p < row_ptr[K_i + 1]; ++p) {
                const int j = si_cassette.local_index(key_j[p]);
                if (j < 0 || si_cassette.pair_ref(p).sh->n_overlap_ref == 0) continue;
                const int ri = find(i), rj = find(j);
                if (ri != rj) parent[ri] = rj;
            }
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
                            const std::vector<double>&        lagrangians,
                            double                            hf_exchange_fraction,
                            std::vector<double>&              H,
                            BlockedMatrix&                    S,
                            int&                              n_out,
                            const ActiveEriTiles*             active_eri) {
    const int n = static_cast<int>(si_cassette.K_indices.size());
    n_out = n;
    H.assign(static_cast<size_t>(n) * static_cast<size_t>(n), 0.0);
    S.reset(n, overlap_blocks(si_cassette));

    const studio::FONSnapshot& fons = reel.fon_state[si_cassette.sector()];

    // S[i,i] = 1 by normalization.
    for (int i = 0; i < n; ++i) {
        const int c = S.block_of[i];
        S.tile(c)[static_cast<size_t>(S.pos_of[i]) * S.dim(c) + S.pos_of[i]] = 1.0;
    }

    // C_K holds C_L(K_i); compute_C_L sizes it on first touch per thread.
    thread_local std::vector<double> C_K;

    // FON factors depend only on the snapshot, not on the config or pair; cache once.
    std::vector<double> fon_cache;
    studio::build_fon_cache(si_cassette.factor(), si_cassette.n_factor(),
                            si_cassette.fon_value(), si_cassette.fon_value_ref(),
                            fons, &f_interp, fon_cache);

    double* const H_data = H.data();
    const size_t stride = static_cast<size_t>(n);
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        const int K_i = si_cassette.K_indices[i];
        si_cassette.compute_C_L(K_i, fons, C_K, fon_cache.data());
        double E_K = 0.0;
        for (int L : si_cassette.config_microstate_writes(K_i))
            E_K += C_K[L] * E_L[L];
        H_data[static_cast<size_t>(i) * stride + i] = E_K;
    }

    // Off-diagonals: uncoupled (i,j) keep 0.0 from assign(); B50 damping uses the
    // diagonal filled above and the pair's damped flag.
    const bool b50_active = hf_exchange_fraction < 1.0 - 1e-10;

    const int* row_ptr = si_cassette.pair_row_ptr();
    const int* key_j   = si_cassette.pair_key_j();
    thread_local std::vector<int> win_scratch;

    // One visit per pair, one window decode for both channels; writes disjoint
    // across iterations. Row lengths vary widely -- dynamic scheduling.
#pragma omp parallel for schedule(dynamic, 8)
    for (int i = 0; i < n; ++i) {
        const int K_i = si_cassette.K_indices[i];
        double* const H_row_i = H_data + static_cast<size_t>(i) * stride;
        const int c = S.block_of[i];
        const int b = S.dim(c);
        double* const tile = S.tile(c);
        for (long long p = row_ptr[K_i]; p < row_ptr[K_i + 1]; ++p) {
            const int j = si_cassette.local_index(key_j[p]);
            if (j < 0) continue;

            const studio::coupling::PairRef pr = si_cassette.pair_ref(p);
            const studio::coupling::PairValues win =
                si_cassette.pair_values(p, win_scratch);
            double H_ij = studio::coupling::eval_pair_H(
                win, si_cassette.factor(),
                si_cassette.factor_ref(),
                si_cassette.fon_value(), si_cassette.fon_value_ref(),
                si_cassette.coeff_palette(), si_cassette.msenergy_value(),
                si_cassette.threeorb_index(), si_cassette.threeorb_value(),
                packs.threeorb.data(),
                si_cassette.fourorb_index(), si_cassette.fourorb_value(),
                packs.fourorb.data(),
                si_cassette.oneorb_row(), fons, E_L,
                reel.fock_aa_row, reel.fock_aa, si_cassette.n_active_orbitals(),
                *active_eri, lagrangians, fon_cache.data());

            // H_ii, H_jj: written by the earlier loop, already final here.
            if (b50_active && pr.sh->damped) {
                const double dE = H_row_i[i] - H_data[static_cast<size_t>(j) * stride + j];
                const double dE4 = dE * dE * dE * dE;
                H_ij *= kDampScale * std::exp(-kDampExponent * dE4);
            }

            H_row_i[j] = H_ij;
            H_data[static_cast<size_t>(j) * stride + i] = H_ij;

            // No overlap channel: the sum is the tile's preset 0.0. Otherwise i and j
            // share this block (overlap_blocks), so pos_of[j] indexes within the tile.
            if (pr.sh->n_overlap_ref == 0) continue;
            const double S_ij = studio::coupling::eval_pair_S(
                win.overlap_ref, si_cassette.factor(),
                si_cassette.factor_ref(), si_cassette.fon_value(),
                si_cassette.fon_value_ref(), si_cassette.coeff_palette(),
                si_cassette.overlap_value(), fons, fon_cache.data());
            tile[static_cast<size_t>(S.pos_of[i]) * b + S.pos_of[j]] = S_ij;
            tile[static_cast<size_t>(S.pos_of[j]) * b + S.pos_of[i]] = S_ij;
        }
    }
}

namespace {
// State-axis counts of `req` over n_physical roots (-1 = all).
void resolve_counts(const StateRequest& req, int n_physical, SIResult& r) {
    auto count = [&](int want) { return want < 0 ? n_physical : std::min(n_physical, want); };
    r.n_store = count(req.store);
    r.n_print = count(req.print);
    r.n_prop = std::max(r.n_store, r.n_print);
    r.n_vec = std::min(n_physical, std::max({1, r.n_prop, count(req.rows)}));
}
}  // namespace

reks::SIResult diagonalize(std::vector<double> H, BlockedMatrix S, int n,
                           const StateRequest& states) {
    reks::SIResult result;
    result.n_states    = n;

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

    // generalized_diagonalize (reks_math.h) builds only the n_vec leading eigenvectors, n_vec
    // counted over rank(S) before the ghost-root demotion below (which can only lower it);
    // evec_stride = n for lapack_diagonalize, that column count otherwise.
    std::vector<double> evals, evecs;
    int evec_stride = n;
    if (max_offdiag < 1e-12) {
        if (reports(4))
            outfile->Printf("\n  SI Eigenproblem: standard (S = I), dimension %d\n", n);
        timer_on("REKS: si_diagonalize");
        lapack_diagonalize(H.data(), n, evals, evecs);
        timer_off("REKS: si_diagonalize");
        result.n_physical = n;  // S == I: full rank, every state physical.
    } else {
        // S is block-diagonal under the catalog's overlap graph: each block diagonalizes
        // independently; the Lowdin transform keeps that block structure.
        const std::vector<std::vector<int>>& comps = S.blocks;
        std::vector<double> s_evals;
        BlockedEigenvectors s_evecs;
        timer_on("REKS: si_diagonalize_overlap");
        lapack_diagonalize_blocked(S, s_evals, s_evecs);
        timer_off("REKS: si_diagonalize_overlap");

        // Directions below the overlap threshold (reks_math.h, SI_OVERLAP_SIGMA) are
        // truncated and marked by the sentinel energy mu/sigma.
        constexpr double sigma = constants::SI_OVERLAP_SIGMA;
        constexpr double mu    = constants::SI_SENTINEL_ENERGY * sigma;
        double s_min = *std::min_element(s_evals.begin(), s_evals.end());
        double s_max = *std::max_element(s_evals.begin(), s_evals.end());
        int n_near_null = 0;
        for (int i = 0; i < n; ++i) {
            if (s_evals[i] < sigma) ++n_near_null;
        }

        if (reports(4)) {
            outfile->Printf("\n  SI Eigenproblem: generalized (S != I), dimension %d\n", n);
            outfile->Printf("  Regularization: rank-revealing Lowdin, null-space truncation + "
                            "sentinel penalty (sigma = %.0e, mu = %.0e, E_penalty = %.0f)\n",
                            sigma, mu, mu / sigma);
        }
        if (reports(4)) {
            outfile->Printf("  Overlap S eigenvalues:\n");
            for (int i = 0; i < n; ++i) {
                const char* flag = (s_evals[i] < sigma) ? "  [NULL-SPACE]" : "";
                outfile->Printf("    s[%2d] = %14.6e%s\n", i, s_evals[i], flag);
            }
        }
        if (reports(4)) {
            outfile->Printf("  Linearly independent: %d / %d states, null space: %d (s < sigma)\n",
                            n - n_near_null, n, n_near_null);
            outfile->Printf("  s_min = %.6e, s_max = %.6e\n", s_min, s_max);
        }

        // n_physical = rank of S (eigenvalues >= sigma).
        result.n_physical = n - n_near_null;
        resolve_counts(states, result.n_physical, result);

        timer_on("REKS: si_diagonalize");
        generalized_diagonalize(H.data(), n, s_evals, s_evecs, comps, sigma, mu, result.n_vec,
                                evals, evecs);
        timer_off("REKS: si_diagonalize");
        evec_stride = result.n_vec;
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
                throw std::runtime_error("reks::si::diagonalize: physical state " +
                    std::to_string(i) + " carries sentinel energy -- ordering invariant broken");
        for (int i = result.n_physical; i < n; ++i)
            if (!(result.energies[i] > kSentinelFloor))
                throw std::runtime_error("reks::si::diagonalize: null-space state " +
                    std::to_string(i) + " lacks sentinel energy -- ordering invariant broken");
    }

    // evecs holds states as columns (LAPACK layout); coeffs holds the first n_vec as rows.
    resolve_counts(states, result.n_physical, result);
    result.coeffs.resize(static_cast<size_t>(result.n_vec) * n);
#pragma omp parallel for schedule(static)
    for (int i = 0; i < result.n_vec; ++i) {
        double* const c_row_i = result.coeffs.data() + static_cast<size_t>(i) * n;
        const double* const ev = evecs.data() + i;
        for (int j = 0; j < n; ++j) c_row_i[j] = ev[static_cast<size_t>(j) * evec_stride];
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

    const int* row_ptr = si_cassette.pair_row_ptr();
    const int* key_j = si_cassette.pair_key_j();
    if (row_ptr == nullptr || key_j == nullptr) return st;
    const cp::ValueRow* ms_value = si_cassette.msenergy_value();
    const cp::ValueRow* three_value = si_cassette.threeorb_value();
    const cp::ValueRow* four_value = si_cassette.fourorb_value();
    const cp::OneOrbRow* one_row = si_cassette.oneorb_row();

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
        auto hit = [&](int c, int id) {
            auto& m = mark[c];
            if (id >= static_cast<int>(m.size())) m.resize(static_cast<size_t>(id) + 1, 0);
            m[id] = 1;
        };
        std::vector<int> scratch;
#pragma omp for schedule(dynamic, 8)
        for (int i = 0; i < n; ++i) {
            const int K_i = si_cassette.K_indices[i];
            for (long long p = row_ptr[K_i]; p < row_ptr[K_i + 1]; ++p) {
                if (si_cassette.local_index(key_j[p]) < 0) continue;
                const cp::PairShape& sh = *si_cassette.pair_ref(p).sh;
                ++s.n_coupled;
                if (sh.n_overlap_ref > 0) {
                    ++s.overlap_pairs;
                    s.overlap_terms += sh.n_overlap_ref;
                }
                const cp::PairValues win = si_cassette.pair_values(p, scratch);
                const int n_ms = win.msenergy_ref.n / 2;
                const int counts[kC] = {n_ms, win.threeorb_ref.n, win.oneorb_ref.n,
                                        win.fourorb_ref.n};
                for (int c = 0; c < kC; ++c) {
                    if (counts[c] == 0) continue;
                    ++s.pairs[c];
                    s.terms[c] += counts[c];
                }
                for (int t = 0; t < n_ms; ++t) {
                    hit(0, win.msenergy_ref[2 * t]);
                    s.fon_factors += cp::word_fon_n(ms_value[win.msenergy_ref[2 * t + 1]].word);
                }
                for (int t = 0; t < win.threeorb_ref.n; ++t) {
                    const int sel = win.threeorb_ref[t];
                    hit(1, packs.threeorb[2 * sel]);
                    s.fon_factors += cp::word_fon_n(three_value[packs.threeorb[2 * sel + 1]].word);
                }
                for (int t = 0; t < win.oneorb_ref.n; ++t) {
                    const cp::OneOrbRow& w = one_row[win.oneorb_ref[t]];
                    hit(2, w.pair);
                    s.fon_factors += cp::word_fon_n(w.word);
                }
                for (int t = 0; t < win.fourorb_ref.n; ++t) {
                    const int sel = win.fourorb_ref[t];
                    hit(3, packs.fourorb[2 * sel]);
                    s.fon_factors += cp::word_fon_n(four_value[packs.fourorb[2 * sel + 1]].word);
                }
            }
        }
    }

    std::array<std::vector<uint8_t>, kC> all;
    for (size_t t = 0; t < part.size(); ++t) {
        const HamiltonianStats& s = part[t];
        st.n_coupled += s.n_coupled;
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

/// Coupled pairs of the cassette states whose catalog shape carries the damped flag.
int damped_pairs(const studio::Cassette& si_cassette) {
    const int n = static_cast<int>(si_cassette.K_indices.size());
    const int* row_ptr = si_cassette.pair_row_ptr();
    const int* key_j = si_cassette.pair_key_j();
    if (row_ptr == nullptr || key_j == nullptr) return 0;
    int n_damped = 0;
    for (int i = 0; i < n; ++i) {
        const int K_i = si_cassette.K_indices[i];
        for (long long p = row_ptr[K_i]; p < row_ptr[K_i + 1]; ++p)
            if (si_cassette.local_index(key_j[p]) >= 0 && si_cassette.pair_ref(p).sh->damped)
                ++n_damped;
    }
    return n_damped;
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
