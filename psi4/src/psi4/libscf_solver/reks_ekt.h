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

#include "psi4/libmints/typedefs.h"

#include <string>
#include <vector>

namespace psi {
namespace reks {
namespace ekt {

/// Extended Koopmans' theorem of one REKS/SSR state from its energy-derivative
/// pair (W, D): the energy-weighted (Pulay) density W and the relaxed density D
/// of the analytic gradient (Filatov, M.; Lee, S.; Choi, C. H. J. Chem. Theory
/// Comput. 2020, 16, 4276, Eq. 15-16; Cioslowski, J.; Piskorz, P.; Liu, G. J.
/// Chem. Phys. 1997, 107, 6804). Both are spin-summed nmo x nmo symmetric
/// matrices in one MO basis.
///
///     W c_k = eps_k D c_k,   c_k^T D c_k = 1,   eps_k = -IP_k,
///     d_k = D c_k (Dyson vector, spin-summed),   pole_k = |d_k|^2 / 2 (per spin).
///
/// D is nearly singular: the solve runs in the natural orbitals of D whose
/// occupation exceeds tau (the paper's 1e-6 rule); every dropped eigenvalue is
/// recorded and every pole is reported as computed.
struct EktResult {
    std::vector<double> ip;            ///< ionization energies, Hartree, ascending
    std::vector<double> pole;          ///< per-spin pole strength |d_k|^2 / 2
    SharedMatrix        dyson_mo;      ///< nmo x n_kept, column k = d_k / sqrt(2) (|.|^2 = pole_k)
    SharedMatrix        ctilde;        ///< n_kept x n_kept eigenvectors in the kept-NO basis
    SharedMatrix        nat_orb;       ///< nmo x n_kept kept natural orbitals of D
    std::vector<double> nat_occ;       ///< kept eigenvalues of D, descending
    std::vector<double> dropped_occ;   ///< eigenvalues of D below tau within its range, descending
    int                 n_null = 0;    ///< exact null vectors of D (nmo - n_occ - rank of the o-v block)
    double              tau = 0.0;     ///< the threshold used
};

/// Largest |A_uv - A_vu| of a square matrix.
double max_asymmetry(const Matrix& A);

/// Solve the EKT problem of the symmetric pair (W, D). n_occ bounds the
/// occupied space: D[v][w] = 0 for v, w >= n_occ (checked), so D = U T U^T with
/// T of order n_occ + rank(D_ov) <= 2 n_occ and the natural orbitals come from
/// that reduced problem (column-pivoted QR of the o-v block, ov_range_basis),
/// cost O(nmo n_occ^2) instead of an nmo^3 eigenproblem, plus O(nmo^2 n_kept) for
/// the projected W. Neither input is modified.
EktResult solve(const SharedMatrix& W, const SharedMatrix& D, int n_occ, double tau);

/// EKT table of one state as the subsection "=> state_label <=": one row per pole in
/// ascending IP with the MO composition of its Dyson orbital (mo_labels[p] names MO p),
/// the pole sum against tr(D_kept)/2 and the dropped-eigenvalue summary in words
/// (`density` names D). spin_averaged marks a non-singlet ensemble (the pair is
/// spin-summed, so the poles are the spin average). Level 3 adds the dropped eigenvalues.
void print_table(const EktResult& res, const std::string& state_label,
                 const std::vector<std::string>& mo_labels, const std::string& density,
                 bool spin_averaged);

/// Legend under the EKT tables of one section; n_active names the active letters a.. .
void print_legend(int n_active);

}  // namespace ekt
}  // namespace reks
}  // namespace psi
