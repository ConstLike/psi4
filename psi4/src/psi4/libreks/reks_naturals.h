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

#ifndef REKS_NATURALS_H
#define REKS_NATURALS_H

#include "reks_si_types.h"
#include "reks_cassette.h"

namespace psi {
namespace reks {
namespace naturals {

/// Natural occupations (descending, in [0,2]) and orbitals (columns, active-MO
/// basis) of each property state k in [0, sir.n_prop), diagonalizing rho^(k),
/// the diagonal block of rho_adiab (rdm::adiabatic over n_prop states).
/// Returns an empty result when sir.n_states < 1, n_prop < 1, or
/// si_cassette.n_active_orbitals() == 0.
/// Throws unless rho_adiab is sized n_prop^2 * n_active^2.
reks::StateNaturalOrbitals
compute(const std::vector<double>& rho_adiab,
        const studio::Cassette&  si_cassette,
        const reks::SIResult& sir);

/// Columns of RadicalIndices::indices.
enum RadicalColumn { kRadY0 = 0, kRadY1, kRadND, kRadNU, kRadNUnl, kRadColumns };

/// Radical character of each state from its natural occupations n_k (descending,
/// spin-summed), with h = (n_el + 1)/2 - 1 the HONO or SOMO (0-based):
///   y_i    = n_{h+1+i}, i = 0, 1            (0 when h+1+i >= N)
///   N_D    = sum_k n_k (2 - n_k)
///   N_U    = sum_k min(n_k, 2 - n_k)
///   N_U,nl = sum_k n_k^2 (2 - n_k)^2
/// References: y_i, Dohnert, D.; Koutecky, J. J. Am. Chem. Soc. 1980, 102, 1789;
/// N_D, Takatsuka, K. et al. Theor. Chim. Acta 1978, 48, 175;
/// N_U, N_U,nl, Head-Gordon, M. Chem. Phys. Lett. 2003, 372, 508.
/// and the Lowdin atomic partition of the unpaired density U = V diag(min(n, 2-n)) V^T,
///   u_A = sum_pq U_pq gL^A_pq,  sum_A u_A = N_U  (sum_A gL^A = 1 on the active space).
/// For 2S > 0 the same formulas act on the spin-summed density; y_i keep the singlet
/// definition.
struct RadicalIndices {
    int n_states = 0;
    int n_atom = 0;
    int n_y = 0;                    ///< number of defined y_i (0, 1 or 2)
    std::vector<double> indices;    ///< [k * kRadColumns + c], c in RadicalColumn
    std::vector<double> unpaired;   ///< [k * n_atom + A] u_A
};

/// Radical indices of the states in nos; n_el the active electrons, gL the Lowdin
/// atomic operators [A * N^2 + p * N + q]. Empty when nos is empty.
RadicalIndices radical_indices(const reks::StateNaturalOrbitals& nos, int n_el,
                               const std::vector<double>& gL);

}  // namespace naturals
}  // namespace reks
}  // namespace psi

#endif  // REKS_NATURALS_H
