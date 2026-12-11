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

#ifndef REKS_POPULATION_H
#define REKS_POPULATION_H

#include "psi4/libmints/matrix.h"

#include <array>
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
/// Open shell (OEProp UHF branch), Q = D^alpha - D^beta: B_AB[D] + B_AB[Q], W_AB[D] + W_AB[Q].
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

/// Columns [c0, c0 + n) of C as an nso x n matrix.
SharedMatrix column_block(const Matrix& C, int c0, int n);

/// Columns cols of C as an nso x cols.size() matrix: B[mu][k] = C[mu][cols[k]].
SharedMatrix column_gather(const Matrix& C, const std::vector<int>& cols);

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

/// Unsymmetrized atomic products y^A_pq = sum_{mu in A} X_mu,p W_mu,q, stored as
/// atom_operators (whose g^A = (y^A + y^A^T) / 2).
std::vector<double> atom_products(const Matrix& X, const Matrix& W,
                                  const std::vector<std::vector<int>>& atom_to_ao);

/// Atomic diagonal sums t_A = sum_{mu in A} M_mumu.
std::vector<double> atom_traces(const Matrix& M, const std::vector<std::vector<int>>& atom_to_ao);

/// Views of D_I = 2 D_core + C_act rho C_act^T, rho the N x N row-major active 1-RDM,
/// written into v (its matrices allocated on first use, reused on later calls).
void state_views(const BondViews& bv, const double* rho, DensityViews& v);

/// Bond-index term of an active-only density Q_AO = C_act q C_act^T, q symmetric N x N
/// row-major, without forming Q_AO:
///   b_AB = sum_{mu in A, nu in B} X_munu X_numu = tr(Y_A q Y_B q),  A != B,  b_AA = 0,
/// Mayer X = Q_AO S with Y = atom_products(C_act, S C_act), Wiberg X = S^1/2 Q_AO S^1/2 with
/// Y = atom_products(S^1/2 C_act, S^1/2 C_act); Y stored as atom_products returns it.
std::vector<double> active_pair_products(const std::vector<double>& Y, const double* q, int N,
                                         int n_atom);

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

/// Columns of ExcitonDescriptors::moments.
enum ExcitonColumn { kExcOmega = 0, kExcDhe, kExcSigmaH, kExcSigmaE, kExcDexc, kExcReh, kExcPromotion,
                     kExcColumns };
/// Columns of ExcitonDescriptors::fragment.
enum FragmentColumn { kFragCT = 0, kFragPRi, kFragPRf, kFragPR, kFragDEL, kFragPOS, kFragColumns };

/// Charge-transfer and exciton descriptors of one transition I -> J (I < J) from its
/// ordered spin-summed transition 1-RDM T_pq = <I|E_pq|J> (row p = hole, column q =
/// particle) in the active space, X = S^1/2 C_act, gL^A = X_A^T X_A:
///   Omega       = |T|_F^2 / 2   (1 for a CIS singlet, <0|E_ia|S> = sqrt2 c_ia; 1/2 for
///                 one unpaired electron moved when 2S > 0, the TheoDORE MR convention)
///   Omega_AB    = |X_A T X_B^T|_F^2 / 2 = <T^T gL^A T, gL^B>_F / 2, A hole, B particle
///                 (Lowdin, TheoDORE Om_formula = 2; sum_AB Omega_AB = Omega)
///   h_A = sum_B Omega_AB, e_B = sum_A Omega_AB   (hole / particle populations;
///                 sum_A h_A = sum_B e_B = Omega)
///   h_F = sum_{A in F} h_A, e_G = sum_{B in G} e_B   (fragment populations)
/// With OmNorm_FG = sum_{A in F, B in G} Omega_AB / Omega over fragments F, G (1-based):
///   CT  = sum_{F != G} OmNorm_FG
///   PRi = 1 / sum_F (sum_G OmNorm_FG)^2,  PRf = 1 / sum_F (sum_G OmNorm_GF)^2,
///   PR  = (PRi + PRf) / 2,  DEL = 1 / sum_F (sum_G (OmNorm_FG + OmNorm_GF) / 2)^2,
///   POS = sum_F F (sum_G OmNorm_FG + sum_G OmNorm_GF) / 2          (TheoDORE)
/// Position moments with x = -d_act (electron charge removed) and x_a x_a = -q_act[aa]
/// (the x_a^2 operator on the active space), G_h = T T^T, G_e = T^T T:
///   <r_h>_a = <x_a, G_h>_F / |T|^2,  <r_e>_a = <x_a, G_e>_F / |T|^2,
///   <r_h^2> = sum_a <x_a x_a, G_h>_F / |T|^2,  <r_e^2> likewise with G_e,
///   <r_h . r_e> = sum_a tr(T^T x_a T x_a) / |T|^2,
///   d_h->e = |<r_e> - <r_h>|,  sigma_h^2 = <r_h^2> - |<r_h>|^2 (sigma_e likewise),
///   d_exc^2 = <r_h^2> + <r_e^2> - 2 <r_h . r_e>,
///   R_eh = (<r_h . r_e> - <r_h> . <r_e>) / (sigma_h sigma_e)
///   (libwfa; Bappler, S. A. et al. Phys. Rev. A 2014, 90, 052521)
/// Difference density Delta = rho^(JJ) - rho^(II) = V diag(lambda) V^T: eigenvalues
/// ascending, natural difference orbitals V, promotion number p = sum_{lambda > 0} lambda
/// = tr A = tr D with attachment A = sum_{lambda > 0} lambda v v^T and detachment
/// D = -sum_{lambda < 0} lambda v v^T (Head-Gordon, M. et al. J. Phys. Chem. 1995, 99, 14261).
/// State population change of fragment F (Lowdin; core cancels), filled for >= 2 fragments:
///   dN_F = N_F(J) - N_F(I) = sum_{A in F} <Delta, gL^A>_F   (electrons gained by F from I to J)
/// T = 0 exactly leaves every moment, population and fragment descriptor 0 (defined = false);
/// dN_F, p and the difference-density eigenpairs are still set.
struct ExcitonDescriptors {
    bool defined = false;
    std::array<double, kExcColumns> moments{};  ///< ExcitonColumn order, bohr
    std::vector<double> omega_atoms;            ///< [A * n_atom + B]
    std::vector<double> hole_atoms;             ///< [A] h_A
    std::vector<double> particle_atoms;         ///< [B] e_B
    std::vector<double> fragment;               ///< FragmentColumn order; empty for < 2 fragments
    std::vector<double> hole_fragments;         ///< [F] h_F; empty for < 2 fragments
    std::vector<double> particle_fragments;     ///< [G] e_G; empty for < 2 fragments
    std::vector<double> charge_fragments;       ///< [F] dN_F; empty for < 2 fragments
    std::vector<double> delta_eigenvalues;      ///< [N] ascending
    std::vector<double> delta_eigenvectors;     ///< [p * N + k] component p of NDO k
};

/// Active Lowdin population of each fragment in the N x N row-major 1-RDM rho:
///   N_F = sum_{A in F} <rho, gL^A>_F,   [F], n_frag entries.
std::vector<double> fragment_populations(const double* rho, int N, const std::vector<double>& gL,
                                         const std::vector<int>& atom_fragment, int n_frag);

/// Descriptors of one transition; T and delta are N x N row-major, gL [A * N^2 + pq],
/// d_act / q_act the active dipole and quadrupole blocks [comp][pq] (electron charge
/// included), atom_fragment[A] the 0-based fragment of atom A (empty: no fragments),
/// n_frag the fragment count, pop_I / pop_J the fragment_populations of states I and J
/// (read for n_frag >= 2 only).
ExcitonDescriptors exciton_descriptors(const double* T, const double* delta, int N,
                                       const std::vector<double>& gL,
                                       const std::array<std::vector<double>, 3>& d_act,
                                       const std::array<std::vector<double>, 6>& q_act,
                                       const std::vector<int>& atom_fragment, int n_frag,
                                       const double* pop_I, const double* pop_J);

/// Two-state diabatic couplings between fragments F < G (0-based), fragment charge
/// difference (FCD) and fragment excitation difference (FED):
///   Voityuk, A. A.; Rosch, N. J. Chem. Phys. 2002, 117, 5607.
///   Hsu, C.-P. et al. J. Phys. Chem. C 2008, 112, 1204.
/// FCD over states m, n = 0..n_rep-1, q^F_mn = sum_{A in F} q_A(m) (m = n, state charge)
/// or q_A(m,n) (m != n, transition charge), Dq_mn = q^F_mn - q^G_mn.
/// FED over excited states m, n = 1..n_rep-1, T_m = rho^(0m), G^F = sum_{A in F} gL^A:
///   x^F_mn = (1/2)[tr(T_m^T G^F T_n) + tr(T_m G^F T_n^T)] = (1/2) <T_m, G^F T_n + T_n G^F>,
///   Dx_mn = x^F_mn - x^G_mn   (x^F_mm = h_F + e_F of the pair 0 -> m).
/// FSD over states m, n = 0..n_rep-1 of a 2S > 0 sector (You, Z.-Q.; Hsu, C.-P. J. Chem.
/// Phys. 2010, 133, 074105), the Lowdin spin populations in place of the charges of FCD:
///   s^F_mn = sum_{A in F} s_A(m) (m = n) or <m|s_A|n> (m != n),  Ds_mn = s^F_mn - s^G_mn.
/// FED is computed in the lowest manifold only, 2S < 2 (its reference state 0 is the ground state).
/// Coupling of m < n with D = Dq, Dx or Ds, stored symmetric (V_nm = V_mn), diagonal 0:
///   V_mn = (E_n - E_m) D_mn / sqrt((D_mm - D_nn)^2 + 4 D_mn^2),
/// invariant to the scale of D, so the M_S of s cancels in FSD.
/// NaN where the denominator is below 1e-10 e (roundoff). Each V has a contrast
/// |D_mm - D_nn| at the same index: the difference of the two states in fragment
/// charge (FCD), excitation (FED) or spin (FSD).
struct FragmentCouplings {
    int F = 0, G = 0;
    int n_rep = 0;
    std::vector<double> fcd_lowdin;    ///< [m * n_rep + n]
    std::vector<double> fcd_mulliken;  ///< [m * n_rep + n]
    std::vector<double> fed;           ///< [(m-1) * (n_rep-1) + (n-1)]; empty for n_rep < 3 or 2S > 0
    std::vector<double> fsd;           ///< [m * n_rep + n]; empty for 2S = 0
    std::vector<double> fcd_lowdin_contrast;    ///< |D_mm - D_nn|, indexed as fcd_lowdin
    std::vector<double> fcd_mulliken_contrast;  ///< |D_mm - D_nn|, indexed as fcd_mulliken
    std::vector<double> fed_contrast;           ///< |D_mm - D_nn|, indexed as fed
    std::vector<double> fsd_contrast;           ///< |D_mm - D_nn|, indexed as fsd
};

/// Couplings of every fragment pair F < G. charges_* are [n_rep * n_atom] state charges,
/// tr_charges_* [n_pairs * n_atom] transition charges (rows si_pair_index), rho_adiab the
/// ordered adiabatic 1-RDM blocks [(I * n_rep + J) * N^2], gL [A * N^2 + pq], energies
/// [>= n_rep], atom_fragment[A] the 0-based fragment of atom A; spins_L / tr_spins_L the
/// Lowdin spin populations laid out as the charges, non-empty for a 2S > 0 sector (FSD
/// instead of FED). Empty for n_frag < 2, empty atom_fragment, empty rho_adiab or charges,
/// or n_rep < 2.
std::vector<FragmentCouplings> fragment_couplings(
    const std::vector<double>& charges_L, const std::vector<double>& charges_M,
    const std::vector<double>& tr_charges_L, const std::vector<double>& tr_charges_M,
    const std::vector<double>& rho_adiab, const std::vector<double>& gL,
    const std::vector<double>& energies, int n_rep, int N, const std::vector<int>& atom_fragment,
    int n_frag, int spin2, const std::vector<double>& spins_L, const std::vector<double>& tr_spins_L);

}  // namespace pop
}  // namespace reks
}  // namespace psi

#endif  // REKS_POPULATION_H
