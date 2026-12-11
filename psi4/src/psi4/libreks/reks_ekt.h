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

#ifndef REKS_EKT_H
#define REKS_EKT_H

#include "psi4/libmints/typedefs.h"

#include <string>
#include <vector>

namespace psi {
namespace reks {
namespace ekt {

/// Extended Koopmans' theorem of one REKS/SSR state from its energy-derivative
/// pair (W, D): the energy-weighted (Pulay) density W and the relaxed density D
/// of the analytic gradient (Filatov, M.; Lee, S.; Choi, C. H. J. Chem. Theory
/// Comput. 2020, 16, 4489, Eq. 15-16; Cioslowski, J.; Piskorz, P.; Liu, G. J.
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

/// EKT result of one state with its caption label; spin_averaged marks a non-singlet state
/// (the pair is spin-summed, so the poles are the spin average); mo_occ[p] = occupation
/// (0..2) of MO p in the unrelaxed density of the state (empty: not known); E_rel = E(state) -
/// E(reference state) [Eh], read when print_section gets a reference label.
struct EktState {
    std::string         label;
    EktResult           res;
    bool                spin_averaged = false;
    std::vector<double> mo_occ;
    double              E_rel = 0.0;
};

/// EKT tables of one section, one per state under its caption line: one row per pole in
/// ascending IP, numbered peaks first, then low-occupation and unphysical poles unnumbered,
/// with IP + E_rel when ref_label is not empty (column E(cation)-E(ref_label)), mo_occ of the
/// leading MO of its Dyson orbital ("-" when unknown), the MO composition of the Dyson orbital
/// (mo_labels[p] names MO p) and the Flag column last (unphysical / low-occ, active, off occ/2,
/// weak, joined by " + "); then a foot line: the pole sum, the kept natural orbitals of D
/// (`density` names D) and its most negative dropped eigenvalue. All rules of the section
/// share the width of the widest table. Level 3 adds the dropped eigenvalues and the Dyson
/// orbitals. Then the section legend. active_mos = MO indices of the active orbitals a, b, ...
/// in order: they select the rows flagged active and checked against occ/2; density "D" is the
/// SA-REKS ensemble density, any other name a relaxed state density (the legend names W and D).
/// xc_functional = the run uses an XC functional (not HF exchange only): the legend then
/// states the offset of absolute IPs. Prints nothing below report level 2.
void print_section(const std::vector<EktState>& states, const std::vector<std::string>& mo_labels,
                   const std::string& density, const std::vector<int>& active_mos,
                   const std::string& ref_label, bool xc_functional);

}  // namespace ekt
}  // namespace reks
}  // namespace psi

#endif  // REKS_EKT_H
