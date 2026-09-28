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

#include "psi4/libmints/matrix.h"

#include <vector>

namespace psi {
namespace reks {
namespace pop {

/// Atomic population analysis of spin-summed AO densities D (trace tr(D S) = N_e),
/// restricted-branch formulas of OEProp (Da = Db = D/2):
///   Mulliken  q_A = Z_A - sum_{mu in A} (D S)_mumu
///   Lowdin    q_A = Z_A - sum_{mu in A} (S^1/2 D S^1/2)_mumu
///   Mayer     B_AB = sum_{mu in A, nu in B} (D S)_munu (D S)_numu
///   Wiberg    W_AB = sum_{mu in A, nu in B} L_munu L_numu,  L = S^1/2 D S^1/2
/// Bond-index matrices are n_atom x n_atom, row-major, symmetric, zero diagonal.

/// The two metric views of one density: DS = D S and L = S^1/2 D S^1/2 (nso x nso).
struct DensityViews {
    SharedMatrix DS;
    SharedMatrix L;
};

/// Pieces shared by every state density of a frozen orbital set,
///   D_I = 2 C_core C_core^T + C_act rho_I C_act^T,
///   D_I S           = DcS + C_act rho_I SC_act^T,
///   S^1/2 D_I S^1/2 = Lc  + HC_act rho_I HC_act^T.
struct BondViews {
    SharedMatrix DcS;     ///< 2 C_core (S C_core)^T, nso x nso
    SharedMatrix Lc;      ///< 2 (S^1/2 C_core)(S^1/2 C_core)^T, nso x nso
    SharedMatrix C_act;   ///< active columns of C, nso x N
    SharedMatrix SC_act;  ///< S C_act
    SharedMatrix HC_act;  ///< S^1/2 C_act
};

/// BondViews of the orbitals C (nso x nmo): core = columns [0, n_core), active =
/// columns [n_core, n_core + n_act).
BondViews make_bond_views(const Matrix& C, int n_core, int n_act, const Matrix& S,
                          const Matrix& S_half);

/// Atomic population operators in the active space,
///   g^A_pq = 1/2 sum_{mu in A} (X_mu,p W_mu,q + W_mu,p X_mu,q),
/// stored [A * N^2 + p * N + q]; X, W are nso x N. Mulliken: X = C_act, W = S C_act;
/// Lowdin: X = W = S^1/2 C_act.
std::vector<double> atom_operators(const Matrix& X, const Matrix& W,
                                   const std::vector<std::vector<int>>& atom_to_ao);

/// Atomic diagonal sums t_A = sum_{mu in A} M_mumu.
std::vector<double> atom_traces(const Matrix& M, const std::vector<std::vector<int>>& atom_to_ao);

/// Views of D_I = 2 D_core + C_act rho C_act^T, rho the N x N row-major active 1-RDM.
DensityViews state_views(const BondViews& bv, const double* rho);

/// Views of a full AO density P.
DensityViews ao_views(const Matrix& S, const Matrix& S_half, const Matrix& P);

struct Charges {
    std::vector<double> mulliken;  ///< [n_atom]
    std::vector<double> lowdin;    ///< [n_atom]
};

/// Mulliken and Lowdin charges; Z the nuclear charges per atom.
Charges charges(const DensityViews& v, const std::vector<std::vector<int>>& atom_to_ao,
                const std::vector<double>& Z);

struct BondIndices {
    std::vector<double> mayer;   ///< [A * n_atom + B]
    std::vector<double> wiberg;  ///< [A * n_atom + B]
};

/// Mayer and Wiberg-Lowdin bond indices; atom_of[mu] = atom of AO mu.
BondIndices bond_indices(const DensityViews& v, const std::vector<int>& atom_of, int n_atom);

}  // namespace pop
}  // namespace reks
}  // namespace psi
