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

#ifndef REKS_SI_TYPES_H
#define REKS_SI_TYPES_H

#include "reks_arch.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

namespace psi {
namespace reks {

/// Max columns per block when printing wide SI matrices.
inline constexpr int kSIBlockColumns = 18;

/// Roots a state count of -1 ("all") stands for over `cap` available roots: every one on the
/// direct path, the kDavidsonAllRoots lowest on the Davidson path.
inline constexpr int kDavidsonAllRoots = 50;
inline int all_roots(bool iterative, int cap) {
    return iterative ? std::min(kDavidsonAllRoots, cap) : cap;
}

/// Largest active space whose SI Hamiltonian and overlap are printed and exported as dense
/// config-space matrices; cassettes of a larger catalog print and export neither.
inline constexpr int kSIMatrixMaxActive = 8;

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

    /// y = M x over the tiles (n entries each); an empty matrix acts as the identity on x.
    void multiply(const double* x, double* y, int dim_n) const {
        if (empty()) {
            std::copy_n(x, dim_n, y);
            return;
        }
        // Per tile: gather x over the block, y_c = M_c x_c (DGEMV), scatter.
        std::vector<double> xb, yb;
        for (int c = 0; c < n_blocks(); ++c) {
            const std::vector<int>& idx = blocks[c];
            const int b = static_cast<int>(idx.size());
            xb.resize(b);
            yb.resize(b);
            for (int r = 0; r < b; ++r) xb[r] = x[idx[r]];
            C_DGEMV('N', b, b, 1.0, const_cast<double*>(tile(c)), b, xb.data(), 1, 0.0, yb.data(), 1);
            for (int r = 0; r < b; ++r) y[idx[r]] = yb[r];
        }
    }
};

/// Eigenvectors of a block-diagonal matrix, kept one block at a time: component c owns
/// `data[off[c] .. off[c+1])` as a b_c x b_c row-major matrix, and global eigenvector j is
/// its column `local_col[j]`, nonzero only on the rows comps[block_of[j]]. Storage is
/// sum_c b_c^2 instead of n^2.
struct BlockedEigenvectors {
    std::vector<double> data;
    std::vector<size_t> off;        ///< nb + 1 offsets into data
    std::vector<int>    block_of;   ///< n entries: eigenvector -> component
    std::vector<int>    local_col;  ///< n entries: eigenvector -> its column in that component

    /// Row `row` of component c, i.e. the coefficients of comps[c][row] over c's eigenvectors.
    const double* block_row(int c, int row, int b) const {
        return data.data() + off[c] + static_cast<size_t>(row) * b;
    }
};

/// Row-compressed sparse matrix: row r holds col[e], val[e] for e in [row_ptr[r], row_ptr[r+1]).
struct CsrMatrix {
    int rows = 0;
    int cols = 0;
    std::vector<size_t> row_ptr;
    std::vector<int>    col;
    std::vector<double> val;

    size_t nnz() const { return val.size(); }
    /// The transpose, columns ascending inside each row.
    CsrMatrix transpose() const;
    /// Longest row.
    size_t max_row() const;
};

/// Y[r, :] (=, or += with accumulate) sum_e M_e X[col_e, :] over the rows r of M, in slot order;
/// |M| and |X| with absolute. X: M.cols rows of stride ldx; Y: M.rows rows of stride ldy; nv columns each.
void csr_gather(const CsrMatrix& M, int nv, const double* X, int ldx, double* Y, int ldy, bool accumulate,
                bool absolute);

struct Dressing;

/// SI Hamiltonian over the n configurations of a cassette, stored sparse.
///   diag[i]                         = H_ii
///   row i, slots row_ptr[i] .. row_ptr[i+1]: the pair slots of the cassette's FamilyBlocks, col =
///   partner j (j < i possible), val = H_ij; each unordered pair holds one slot, zero values
///   included: the intra-family pairs of row i, then its cross-family slots (FamilyBlocks::for_cross_slots).
///   blocks                          = H restricted to the overlap blocks of S (same layout),
///   diagonal and every pair inside one block.
struct SIHamiltonian {
    /// Columns of X carried per CSR pass of multiply.
    static constexpr int kChunk = 8;

    int n = 0;
    std::vector<double> diag;
    std::vector<double> inv_S;   ///< 1 / S_ii, 0 for a configuration of zero norm
    std::vector<double> e_cfg;   ///< e_i = H_ii / S_ii
    /// Microstate weights C_L(K_i) of config i at cfg_C[cfg_off[i], cfg_off[i+1]), in the order of
    /// config_microstate_writes(K_i) (si::ConfigWeights off / C at the snapshot of H).
    std::vector<size_t> cfg_off;
    std::vector<double> cfg_C;
    std::vector<size_t> row_ptr;
    studio::UninitVector<int>    col;
    studio::UninitVector<double> val;
    BlockedMatrix       blocks;
    size_t              n_intra = 0;  ///< pair slots with both configurations in one overlap block
    /// H(n_ref), S(n_ref) of every coupled family block over its ext members, at FamilyBlocks::blk_ref.
    std::vector<double> ref_H;
    std::vector<double> ref_S;
    /// Inter-geminal dressing D (reks_dress.h), or null: diag and blocks carry its diagonal and
    /// in-block part (attach_dressing), multiply and dense add the rest.
    std::shared_ptr<const Dressing> dressing;

    size_t nnz() const { return val.size(); }
    bool has_pairs() const { return !row_ptr.empty(); }

    /// Row ranges of equal pair count over n_thr threads: thread t owns rows [first[t], first[t+1]).
    std::vector<int> row_partition(int n_thr) const;

    /// Page size assumed by the first touch of allocate_pairs (4 KiB divides the larger pages).
    static constexpr size_t kPageBytes = 4096;

    /// Size col / val to the row_ptr[n] slots, left unset: the caller writes every slot. The pages
    /// of the slots of rows [first[t], first[t+1]) of row_partition are first touched by thread t,
    /// the thread that reads them in multiply.
    void allocate_pairs();

    /// Per-thread scatter buffers of multiply (cache-line aligned).
    using ScatterBuffers = std::vector<studio::UninitVector<double>>;

    /// Y = H X over the diagonal and every pair (block_of == nullptr), or Y = H_x X over the
    /// pairs with block_of[i] != block_of[j] only (block_of: the overlap blocks of `blocks`); with a
    /// dressing, + (D - diag D) X or + (D - D_blk) X (absolute: + the bound of D, an upper bound).
    /// X and Y are row-major n x nv with row stride ld >= nv. The transposed half of each pair scatters into per-thread buffers of n x kChunk
    /// columns (`work`, one per thread), reduced in thread order. For ld != w (chunk width),
    /// X[:, chunk] is first copied into x_panel (n x w); a thread sweeps its rows once per
    /// column panel (panel_off). absolute: H enters by |H_ij| and |H_ii|.
    void multiply(int nv, int ld, const double* X, double* Y, ScatterBuffers& work, const int* block_of = nullptr,
                  bool absolute = false) const;

    /// Y[i, :] = sum_e val[e] X[col[e], :] over the slots e of row i, in slot order (diag not used).
    /// Requires both slots (i, j) and (j, i) of every pair stored. X and Y are row-major n x nv, row stride ld >= nv.
    void gather(int nv, int ld, const double* X, double* Y) const;

    /// H as a dense row-major n x n matrix: H_ii, H_ij = H_ji from the pair slots, plus D off the diagonal;
    /// D_dense: dressing->dense() when the caller already formed it, else formed here.
    std::vector<double> dense(const std::vector<double>* D_dense = nullptr) const;

    /// Drop the pair slots, the config weights and the dressing; diag and blocks stay.
    void release_pairs() {
        dressing.reset();
        std::vector<size_t>().swap(cfg_off);
        std::vector<double>().swap(cfg_C);
        std::vector<size_t>().swap(row_ptr);
        decltype(col)().swap(col);
        decltype(val)().swap(val);
        span_thr = 0;
        decltype(panel_off)().swap(panel_off);
        decltype(x_panel)().swap(x_panel);
    }

    /// Columns per column panel; a panel of B_t plus the staged X, 2 x kPanelRows x kChunk x 8 B,
    /// fits a 1 MiB L2.
    static constexpr int kPanelRows = 8192;
    int n_panels() const { return (n + kPanelRows - 1) / kPanelRows; }

    /// Size panel_off to (n_panels() - 1) x n, left unset; build_panel_rows fills the rows.
    void allocate_panels() const;
    /// panel_off of rows [i0, i1): o_p(i) = first slot of row i with col >= p kPanelRows, relative to
    /// row_ptr[i], for a row sorted by col; the row length otherwise (p = 1..P-1).
    void build_panel_rows(int i0, int i1) const;

    /// multiply: rows [span[2t], span[2t + 1]) of B_t that thread t writes, for span_thr threads: the rows
    /// [first[t], first[t+1]) of row_partition and every col of them. Filled by the first multiply at that
    /// thread count or by the Davidson setup pass over the pairs (calls on one H are serial).
    mutable std::vector<int> span;
    mutable int              span_thr = 0;
    /// Slots [row_ptr[i] + o_p(i), row_ptr[i] + o_{p+1}(i)) of row i belong to column panel p,
    /// o_p(i) = panel_off[(p - 1) n + i], o_0 = 0, o_P = row length, P = n_panels(); filled by the
    /// first multiply after allocate_pairs or by the Davidson setup pass over the pairs.
    mutable studio::UninitVector<uint32_t> panel_off;
    /// Staged columns of X for one chunk (n x w).
    mutable studio::UninitVector<double> x_panel;
};

/// What the SI Hamiltonian of a cassette is built from, counted over the catalog pairs.
/// Channels: 0 microstate energies E_L, 1 microstate Fock elements F^sigma_L(p,q) (one
/// spin block or F^a - F^b), 2 active ERI (pq|rs). A term is one coeff * FON monomial *
/// value summand; distinct = different values of the channel read by the terms.
struct HamiltonianStats {
    static constexpr int kChannels = 3;
    long long diag_terms = 0;          ///< summands C_L(K) E_L of the diagonal elements
    long long n_coupled = 0;           ///< configuration pairs with a catalog entry
    long long n_damped = 0;            ///< pairs coupled through (pq|rs) alone
    long long fon_factors = 0;         ///< FON factors of the off-diagonal terms
    long long pairs[kChannels] = {};   ///< pairs using the channel
    long long terms[kChannels] = {};   ///< off-diagonal terms of the channel
    int distinct[kChannels] = {};      ///< distinct values the channel reads
    long long overlap_pairs = 0;       ///< pairs with an overlap channel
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
    std::vector<double> ghost_energies;  ///< the n_ghost demoted roots, ascending (kept only when
                                         ///< SolverChoice::keep_ghosts, direct path)
    std::vector<double> ghost_coeffs;    ///< their eigenvectors, row-major [n_ghost * n_states]
    double overlap_sigma = 0.0;      ///< Null-space threshold on the S eigenvalues; 0 when S == I
    std::vector<double> energies;    ///< Eigenvalues (adiabatic state energies) [n_states]
    std::vector<double> coeffs;      ///< Eigenvectors, row-major [n_vec * n_states]
                                     ///< (row = presented state, col = config)
    SIHamiltonian hamiltonian;       ///< H: diagonal, block tiles, and the pair slots until released; the operator
                                     ///< of the SI solve: the rows are its eigenpairs with the Scalar source,
                                     ///< not with the Spectral one (H = H_SI, rows = H_eff states, heff::HeffResult)
    BlockedMatrix overlap;           ///< S; nonzero only inside the catalog's overlap blocks
    int s_rank = 0;                  ///< rank of S: eigenvalues above overlap_sigma (n_states when S == I)
    bool iterative = false;          ///< roots from the Davidson solver: energies holds the lowest computed
                                     ///< roots only, n_physical counts the physical ones among them
    std::vector<double> s_evals;     ///< eigenvalues of S, ascending; empty when every block is 1 x 1
    BlockedEigenvectors s_evecs;     ///< eigenvectors of S by block, as lapack_diagonalize_blocked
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
    int print  = 5;   ///< SI_REKS_REPORT_STATES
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

#endif  // REKS_SI_TYPES_H
