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

#include "reks_si_types.h"
#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_reel.h"
#include "psi4/libmints/typedefs.h"

#include <cmath>
#include <vector>

namespace psi {
namespace reks {

class ActiveEriTiles;

namespace si {

/// B50 damping of a DFT coupling carried by (pq|rs) alone:
///   H_ij *= b50_factor(e_i - e_j) = kDampScale * exp(-kDampExponent * (e_i - e_j)^4),
///   e_i = H_ii / S_ii (SIHamiltonian::e_cfg), the energy of configuration i per unit norm.
inline constexpr double kDampScale = 0.619;
inline constexpr double kDampExponent = 3.27;

inline double b50_factor(double dE) {
    const double dE4 = dE * dE * dE * dE;
    return kDampScale * std::exp(-kDampExponent * dE4);
}

/// H and S over si_cassette.K_indices in one walk of the pair rows; each pair's
/// coupling window is decoded once and feeds both channels.
///   H[i,i] = sum_L C_L(K_i) * E_L[L]
///   H[i,j] = coupling tables over factor(), reel.fock_act and active_eri; 0 uncoupled
///   S[i,i] = pure-FON diagonal overlap rows of K_i (config_overlap_rows), the FON norm
///            of an unnormalized configuration; 1 for a self-normalized one
///   S[i,j] = pure-FON overlap channel; 0 when the pair carries none
/// At REKS_REPORT_LEVEL 4 prints max_i |sum_L C_L(K_i) - S[i,i]|.
/// B50 scaling fires when hf_exchange_fraction < 1. H holds n = K_indices.size()
/// configurations: diagonal, one pair slot per in-cassette catalog pair (SIHamiltonian), and
/// the overlap-block tiles; S is sized to its overlap blocks.
/// `packs`: the bound sector's three- and four-orbital selector rows, sector numbering.
void build_hamiltonian_overlap(const studio::Reel&             reel,
                            const studio::Cassette&             si_cassette,
                            const studio::SelectorPacks&      packs,
                            const std::vector<double>&        E_L,
                            double                            hf_exchange_fraction,
                            SIHamiltonian&                    H,
                            BlockedMatrix&                    S,
                            const ActiveEriTiles*             active_eri = nullptr);

/// Largest dimension the SI_REKS_SOLVER AUTO choice diagonalizes directly (LAPACK); above it
/// the Davidson solver computes the lowest roots.
inline constexpr int kDirectMaxDim = 4000;

/// SI eigensolver choice (SI_REKS_SOLVER) and Davidson tolerances.
struct SolverChoice {
    enum class Mode { Auto, Direct, Davidson };
    Mode   mode = Mode::Auto;
    double tol = 1e-12;       ///< SI_REKS_DAVIDSON_R_CONVERGENCE
    double degen_tol = 1e-6;  ///< REKS_GRAD_DEGEN_TOL: cluster spacing at the edge of the computed roots
    int    cassette = 0;      ///< SI cassette index
};

/// Solve the n x n SI eigenproblem H c = E S c. S == I (|S_ij|, i != j, and |S_ii - 1| below
/// 1e-12) gives the standard problem, otherwise the generalized one through the
/// rank-revealing Lowdin factor, whose null space is s_k <= sigma = overlap_cutoff * max_k s_k
/// over the eigenvalues s_k of S (SIResult.overlap_sigma). Direct path (n <= kDirectMaxDim
/// under AUTO, or DIRECT): LAPACK over the dense H formed inside this call, every root.
/// Davidson path: the lowest roots only (SIResult.iterative; davidson in reks_davidson.h).
///
/// H and S are consumed and handed to the returned SIResult in .hamiltonian / .overlap,
/// together with the blocked eigendecomposition of S whenever S has a block of size > 1.
/// `states` sets the state-axis counts (n_store, n_print, n_prop, n_vec) and so the
/// eigenvector rows kept; -1 = all_roots (every physical root direct, the lowest
/// kDavidsonAllRoots on the Davidson path).
reks::SIResult diagonalize(SIHamiltonian H, BlockedMatrix S, double overlap_cutoff,
                           const StateRequest& states, const SolverChoice& solver);

/// Counters of the SI Hamiltonian of si_cassette: diagonal and off-diagonal
/// terms per coupling channel, the distinct values each channel reads, FON factors,
/// overlap pairs, coupled pairs whose catalog shape is damped (packs = the selector band
/// of the cassette's sector, as for build_hamiltonian_overlap).
HamiltonianStats hamiltonian_stats(const studio::Cassette& si_cassette,
                                   const studio::SelectorPacks& packs);

/// Configuration weights of the reported states, w[i*n + j] = c_ij (S c_i)_j
/// (n = sir.n_states, i < sir.n_vec); each row sums to c_i^T S c_i = 1.
std::vector<double> state_weights(const reks::SIResult& sir);

}  // namespace si
}  // namespace reks
}  // namespace psi
