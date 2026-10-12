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

#pragma once

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace psi {
namespace reks {

/// Max columns per block when printing wide SI matrices.
inline constexpr int kSIBlockColumns = 18;

/// Default store count of an SI cassette when SI_REKS_STORE_STATES is absent: cassettes of
/// kStoreCapMinActive or more active orbitals whose dimension exceeds kStoreCapStates
/// store their first kStoreCapStates states; every other cassette stores all of them.
/// The per-state arrays (adiabatic 1-RDM n^2 N_act^2, its n x n_si x N_act^2 build
/// temporary, dipoles, naturals) scale with the stored count.
inline constexpr int kStoreCapMinActive = 6;
inline constexpr int kStoreCapStates    = 10;

/// Position of pair (I < J) in the upper-triangular packing over n states.
inline int si_pair_index(int I, int J, int n) { return I * n - I * (I + 1) / 2 + (J - I - 1); }

/// Symmetric n x n matrix that is block-diagonal under a permutation: block c is the
/// b_c x b_c row-major tile at data[off[c]], carrying the indices blocks[c] in that
/// order, and everything outside the blocks is exactly zero. Costs sum_c b_c^2 instead
/// of n^2.
struct BlockedMatrix {
    int n = 0;
    std::vector<std::vector<int>> blocks;  ///< partition of [0, n), ascending inside each
    std::vector<int> block_of;             ///< n entries: index -> its block
    std::vector<int> pos_of;               ///< n entries: index -> its position in that block
    std::vector<double> data;              ///< tiles back to back
    std::vector<size_t> off;               ///< n_blocks + 1 offsets into data

    int n_blocks() const { return static_cast<int>(blocks.size()); }
    int dim(int c) const { return static_cast<int>(blocks[c].size()); }
    double* tile(int c) { return data.data() + off[c]; }
    const double* tile(int c) const { return data.data() + off[c]; }
    bool empty() const { return n == 0; }

    /// Element (i, j); zero whenever the two indices sit in different blocks.
    double at(int i, int j) const {
        const int c = block_of[i];
        if (block_of[j] != c) return 0.0;
        return data[off[c] + static_cast<size_t>(pos_of[i]) * blocks[c].size() + pos_of[j]];
    }

    /// max_i |M[i,i] - 1|.
    double max_diagonal_deviation() const {
        double d = 0.0;
        for (int c = 0; c < n_blocks(); ++c) {
            const size_t b = blocks[c].size();
            for (size_t r = 0; r < b; ++r) d = std::max(d, std::abs(data[off[c] + r * b + r] - 1.0));
        }
        return d;
    }

    /// Lay the tiles out over `parts` and zero them.
    void reset(int dim_n, std::vector<std::vector<int>> parts) {
        n = dim_n;
        blocks = std::move(parts);
        block_of.assign(n, 0);
        pos_of.assign(n, 0);
        off.assign(blocks.size() + 1, 0);
        for (size_t c = 0; c < blocks.size(); ++c) {
            off[c + 1] = off[c] + blocks[c].size() * blocks[c].size();
            for (size_t r = 0; r < blocks[c].size(); ++r) {
                block_of[blocks[c][r]] = static_cast<int>(c);
                pos_of[blocks[c][r]]   = static_cast<int>(r);
            }
        }
        data.assign(off.back(), 0.0);
    }
};

/// What the SI Hamiltonian of a cassette is built from, counted over the catalog pairs.
/// Channels: 0 microstate energies E_L, 1 microstate Fock elements F^sigma_L(p,q) (one
/// spin block or F^a - F^b), 2 active ERI (pq|rs). A term is one coeff * FON monomial *
/// value summand; distinct = different values of the channel read by the terms.
struct HamiltonianStats {
    static constexpr int kChannels = 3;
    long long diag_terms = 0;          ///< summands C_L(K) E_L of the diagonal elements
    int n_coupled = 0;                 ///< configuration pairs with a catalog entry
    int n_damped = 0;                  ///< pairs coupled through (pq|rs) alone
    long long fon_factors = 0;         ///< FON factors of the off-diagonal terms
    int pairs[kChannels] = {};         ///< pairs using the channel
    long long terms[kChannels] = {};   ///< off-diagonal terms of the channel
    int distinct[kChannels] = {};      ///< distinct values the channel reads
    int overlap_pairs = 0;             ///< pairs with an overlap channel
    long long overlap_terms = 0;       ///< overlap terms
};

/// SI Hamiltonian result. Square n_states x n_states, one row/col per SI config.
struct SIResult {
    int n_states = 0;                ///< Config-space dimension (= number of SI configs); stride of coeffs/H/S
    int n_physical = 0;              ///< Number of physical eigenstates: rank of S minus the ghost roots;
                                     ///< prefix [0, n_physical) is physical, the rest carry the sentinel
                                     ///< energy (ghosts first, then the null space); equals n_states iff
                                     ///< no S eigenvalue lies at or below overlap_sigma and no root
                                     ///< lies above the ghost window.
    int n_ghost = 0;                 ///< Roots demoted as ghosts of nearly dependent configurations
                                     ///< (more than SI_GHOST_WINDOW above the lowest root).
    double overlap_sigma = 0.0;      ///< Null-space threshold on the S eigenvalues; 0 when S == I
    std::vector<double> energies;   ///< Eigenvalues (adiabatic state energies) [n_states]
    std::vector<double> coeffs;      ///< Eigenvectors, row-major [n_vec * n_states]
                                     ///< (row = presented state, col = config)
    std::vector<double> hamiltonian; ///< H matrix, row-major [n_states * n_states]
    BlockedMatrix overlap;           ///< S; nonzero only inside the catalog's overlap blocks
    HamiltonianStats stats;          ///< how H was built (filled at REKS_REPORT_LEVEL >= 3)

    // State-axis counts (n_states is the config-axis size), resolved from the
    // cassette's StateRequest once n_physical is known:
    int n_store = 0;  ///< states whose properties are stored on the wavefunction
    int n_print = 0;  ///< states whose property tables are printed
    int n_prop  = 0;  ///< max(n_store, n_print): states the properties are computed for; the
                      ///< packing count of every per-state and per-pair property array
    int n_vec   = 0;  ///< eigenvector rows kept in coeffs: n_prop, the ordered roots, >= 1
};

/// Overlap of the normalized configurations i and j, S_ij / sqrt(S_ii S_jj); 0 when S_ii or
/// S_jj lies at or below overlap_sigma (a configuration inside the overlap null space).
inline double normalized_overlap(const SIResult& sir, int i, int j) {
    const double s_ii = sir.overlap.at(i, i), s_jj = sir.overlap.at(j, j);
    if (s_ii <= sir.overlap_sigma || s_jj <= sir.overlap_sigma) return 0.0;
    return sir.overlap.at(i, j) / std::sqrt(s_ii * s_jj);
}

/// State counts an SI cassette asks for before the eigensolve; -1 = every physical root.
struct StateRequest {
    int store  = -1;  ///< SI_REKS_STORE_STATES entry
    int print  = 5;   ///< SI_REKS_PRINT_STATES
    int rows   = 0;   ///< 1 + highest root ordered by SI_REKS_GRAD / _NAC / _PROPERTY_FOR
};

/// Natural occupations + orbitals (active basis) of the property states, row-major
/// with n_states = SIResult::n_prop, N = n_active:
///   occupations[k*N + alpha]          descending occ
///   orbitals   [k*N*N + p*N + alpha]  column alpha = u_alpha
///   rdm        [k*N*N + p*N + q]      pre-diag rho^(k)
struct StateNaturalOrbitals {
    int n_states = 0;
    int n_active = 0;
    std::vector<double> occupations;
    std::vector<double> orbitals;
    std::vector<double> rdm;
};

/// Sparse-by-pair, dense-within-tile storage for active-space (ij|kl) tiles.
/// Each canonical pair (k <= l) owns one contiguous N*N row-major tile.
/// Default-constructed instance is empty (n_pairs()==0).
class ActiveEriTiles {
    int N_ = 0;
    /// Canonical (k<=l) keys, lexicographically sorted; parallel to the tiles.
    std::vector<std::pair<int,int>> keys_;
    /// All tiles in one buffer: tile p occupies [p*N*N, (p+1)*N*N), row-major N x N,
    /// so (ij|kl) is one indexed load. Flat rather than a vector per tile: `at` then
    /// costs no pointer chase.
    std::vector<double> tiles_;
    /// tile_of_[k*N + l] == tile index of the pair, symmetric in (k,l); -1 when the
    /// pair is unregistered. Built once, so the lookup is never a search.
    std::vector<int> tile_of_;

    /// First element of the tile covering (k,l).
    size_t tile_base_(int k, int l) const {
        return static_cast<size_t>(tile_of_[static_cast<size_t>(k) * N_ + l]) *
               static_cast<size_t>(N_) * N_;
    }

   public:
    ActiveEriTiles() = default;
    ActiveEriTiles(int N, std::vector<std::pair<int,int>> canonical_keys);

    bool empty() const { return tiles_.empty(); }
    int n_active() const { return N_; }
    int n_pairs() const { return static_cast<int>(keys_.size()); }

    /// Read (ij|kl); (k,l) may come in either order, the index is symmetric.
    /// Unchecked: i, j, k, l are assumed valid active-space indices for N and a
    /// registered pair.
    [[nodiscard]] double at(int i, int j, int k, int l) const {
        return tiles_[tile_base_(k, l) + static_cast<size_t>(i) * N_ + j];
    }

    /// Mutable tile of (k,l), N*N row-major.
    double* tile_data(int k, int l) { return tiles_.data() + tile_base_(k, l); }
};

}  // namespace reks
}  // namespace psi
