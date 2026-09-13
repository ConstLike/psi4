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

/// H and S over si_cassette.K_indices in one walk of the pair rows; each pair's
/// coupling window is decoded once and feeds both channels.
///   H[i,i] = sum_L C_L(K_i) * E_L[L]
///   H[i,j] = coupling tables over factor(), reel.fock_aa and active_eri; 0 uncoupled
///   S[i,i] = 1; S[i,j] = pure-FON overlap channel; 0 when the pair carries none
/// `packs`: the bound sector's three- and four-orbital selector rows, sector numbering
/// (decode_selector_packs over the cassette's catalog sector).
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
/// diagonalization when S == I (off-diagonal magnitude below 1e-12) and to
/// rank-revealing Lowdin generalized diagonalization otherwise.
///
/// H and S are consumed and handed to the returned SIResult in .hamiltonian / .overlap.
reks::SIResult diagonalize(const studio::Cassette&  si_cassette,
                                          std::vector<double>    H,
                                          BlockedMatrix          S,
                                          int                    n);

}  // namespace si
}  // namespace reks
}  // namespace psi
