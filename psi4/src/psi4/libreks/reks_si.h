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

#include <vector>

namespace psi {
namespace reks {

class ActiveEriTiles;

namespace si {

/// B50 damping of a DFT coupling carried by (pq|rs) alone:
///   H_ij *= kDampScale * exp(-kDampExponent * (H_ii - H_jj)^4).
inline constexpr double kDampScale = 0.619;
inline constexpr double kDampExponent = 3.27;

/// H and S over si_cassette.K_indices in one walk of the pair rows; each pair's
/// coupling window is decoded once and feeds both channels.
///   H[i,i] = sum_L C_L(K_i) * E_L[L]
///   H[i,j] = coupling tables over factor(), reel.fock_aa and active_eri; 0 uncoupled
///   S[i,i] = pure-FON diagonal overlap rows of K_i (config_overlap_rows), the FON norm
///            of an unnormalized configuration; 1 for a self-normalized one
///   S[i,j] = pure-FON overlap channel; 0 when the pair carries none
/// At REKS_REPORT_LEVEL 4 prints max_i |sum_L C_L(K_i) - S[i,i]|.
/// `packs`: the bound sector's three- and four-orbital selector rows, sector numbering.
/// B50 scaling fires when hf_exchange_fraction < 1. H sized n*n, S to its overlap
/// blocks, n_out = K_indices.size().
void build_hamiltonian_overlap(const studio::Reel&             reel,
                            const studio::Cassette&             si_cassette,
                            const studio::SelectorPacks&      packs,
                            const std::vector<double>&        E_L,
                            const std::vector<double>&        lagrangians,
                            double                            hf_exchange_fraction,
                            std::vector<double>&              H,
                            BlockedMatrix&                    S,
                            int&                              n_out,
                            const ActiveEriTiles*             active_eri = nullptr);

/// Solve the n x n SI eigenproblem H c = E S c. Branches to standard LAPACK
/// diagonalization when S == I (|S_ij|, i != j, and |S_ii - 1| below 1e-12) and to
/// rank-revealing Lowdin generalized diagonalization otherwise, whose null space is
/// s_k <= sigma = overlap_cutoff * max_k s_k over the eigenvalues s_k of S (SIResult.overlap_sigma).
///
/// H and S are consumed and handed to the returned SIResult in .hamiltonian / .overlap;
/// `states` sets its state-axis counts (n_store, n_print, n_prop, n_vec) and so the
/// eigenvector rows kept.
reks::SIResult diagonalize(std::vector<double> H, BlockedMatrix S, int n, double overlap_cutoff,
                           const StateRequest& states);

/// Counters of the SI Hamiltonian of si_cassette: diagonal and off-diagonal
/// terms per coupling channel, the distinct values each channel reads, FON factors,
/// overlap pairs (packs = the selector band of the cassette's sector, as for
/// build_hamiltonian_overlap). n_damped is left 0: damped_pairs fills it.
HamiltonianStats hamiltonian_stats(const studio::Cassette& si_cassette,
                                   const studio::SelectorPacks& packs);

/// Number of coupled pairs of si_cassette whose catalog shape is damped (B50 applies to
/// them when hf_exchange_fraction < 1); one pass over the pair rows, no value decode.
int damped_pairs(const studio::Cassette& si_cassette);

/// Configuration weights of the reported states, w[i*n + j] = c_ij (S c_i)_j
/// (n = sir.n_states, i < sir.n_vec); each row sums to c_i^T S c_i = 1.
std::vector<double> state_weights(const reks::SIResult& sir);

}  // namespace si
}  // namespace reks
}  // namespace psi
