/*
 * @BEGIN LICENSE
 *
 * Psi4: an open-source quantum chemistry software package
 *
 * Copyright (c) 2007-2026 The Psi4 Developers.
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

#ifndef REKS_ENV_RESPONSE_H
#define REKS_ENV_RESPONSE_H

#include "psi4/libmints/environment.h"
#include "psi4/libmints/typedefs.h"

#include <algorithm>
#include <functional>
#include <vector>

namespace psi {
namespace reks {

/// The density at which the environment terms are evaluated, on the frame orbitals:
///   D = 2 C_core C_core^T + C_act G C_act^T.
/// SA polarizer: D = D_SA, G = diag(f) (diagonal). SI-state polarizer: G = G_P of the state P.
struct EnvPolarizerDensity {
    SharedMatrix D;         ///< AO density, nso x nso
    std::vector<double> G;  ///< active MO block, row-major n_active x n_active
    bool diagonal = true;   ///< G is diagonal
};

/// D = 2 C_core C_core^T + C_act G C_act^T over the window [core | active] = the leading Ncore + n_active
/// columns of C; G row-major n_active x n_active.
SharedMatrix polarizer_density(const SharedMatrix& C, int Ncore, int n_active, const std::vector<double>& G);

/// A density in factored form X = C_p W C_p^T over a window of n_p orbitals: C_p (nso x n_p, a copy of the
/// window columns) and W (row-major n_p x n_p, symmetric).
struct FactoredDensity {
    SharedMatrix C_p;
    std::vector<double> W;
    /// <X, Y> = tr(X Y) = tr(W_X A W_Y A^T), A = C_X^T C_Y.
    [[nodiscard]] double dot(const FactoredDensity& Y) const;
    /// D += scale C_p W C_p^T (D nso x nso).
    void to_ao(double scale, Matrix& D) const;
};

/// X = C_p blockdiag(2 I_core, G) C_p^T over the window [core | active] = the leading Ncore + n_active columns
/// of C (the factored form of polarizer_density).
FactoredDensity factored_polarizer(const SharedMatrix& C, int Ncore, int n_active, const std::vector<double>& G);

/// Pulay DIIS of a fixed point D = rho(D) over densities in factored form. Every input and output is a
/// combination of the stored densities X_j; pair k holds its input a_k (coefficients over X) and its output
/// X_{o_k}, error e_k = X_{o_k} - sum_j a_kj X_j, so <e_k, e_l> = (u_k - a_k)^T Gx (u_l - a_l) with
/// Gx_ij = <X_i, X_j>. The next input is sum_k c_k X_{o_k}, c = argmin |sum_k c_k e_k|, sum_k c_k = 1, over
/// the last max_vectors pairs; while |c|^2 > coeff_norm_max the oldest pair leaves the window and c is
/// solved again; densities no kept pair reads are dropped.
class PolarizerDiis {
   public:
    PolarizerDiis(int max_vectors, double coeff_norm_max)
        : max_vectors_(std::max(1, max_vectors)), coeff_norm_max_(coeff_norm_max) {}
    /// The input of the first pair.
    void seed(FactoredDensity X0);
    /// Stores the output rho of the current input; returns the next input in the AO basis.
    SharedMatrix push(FactoredDensity rho);
    /// Pairs of the last extrapolation and |c|^2 of its coefficients.
    [[nodiscard]] int n_pairs() const { return static_cast<int>(pairs_.size()); }
    [[nodiscard]] double coeff_norm_sq() const { return c_norm_sq_; }

   private:
    struct Pair {
        std::vector<double> a;
        int out;
    };
    void add(FactoredDensity X);
    void prune();
    int max_vectors_;
    double coeff_norm_max_;
    double c_norm_sq_ = 1.0;
    std::vector<FactoredDensity> X_;
    std::vector<double> gram_;  ///< row-major n_X x n_X
    std::vector<Pair> pairs_;
    std::vector<double> a_cur_;
};

/// What the response of the environment terms reads of an SA-REKS solution: the terms, the polarizer
/// (the density the terms are evaluated at), the orbitals, and the SA trial window: the occupations
/// f_u of the SA ensemble through which an orbital rotation changes the SA density.
struct EnvFrame {
    std::vector<EnvironmentTerm> terms;
    EnvPolarizerDensity pol;
    SharedMatrix C;      ///< MO coefficients, nso x nmo
    SharedMatrix C_occ;  ///< the occupied window: the core columns of C, then the active ones
    int Ncore = 0;
    int n_active = 0;
    /// SA trial window: occupations of the window orbitals, 2 for a core orbital, f_i for active i.
    std::vector<double> f_occ;
    /// df_i/dn_v of the FON variables of the FON channel, row-major n_fon x n_active.
    std::vector<double> df;
    int n_fon = 0;

    /// SA trial window: f_occ[u] C_occ[:, u], nso x n_p; D_SA = C_scaled C_occ^T.
    SharedMatrix C_scaled;
    /// C_act A C_act^T of an active-block matrix A (row-major n_active x n_active).
    SharedMatrix active_density(const std::vector<double>& A) const;
};

/// Response of the environment to a batch of AO density changes.
struct EnvRows {
    /// Per density X: rows = Pi (C_occ^T dV C)[:, col0 : col0 + ncol], dV = sum_terms (dV_t/dD) X,
    /// n_p x ncol, Pi = blockdiag(2 I_core, G) of the polarizer: the change of the polarizer's
    /// Lagrangian-Fock rows.
    std::vector<SharedMatrix> rows;
    /// Per density X: fon[v] = sum_i (df_i/dn_v) (C^T dV C)[i][i] = tr((dD/dn_v) dV), length n_fon.
    std::vector<std::vector<double>> fon;
    /// Span images (env_response with span = true), per density X:
    ///   act[b] = g_b(dV) = <E_b, dV>: (C_act^T dV C_act)_pp at b = (p, p), 2 (C_act^T dV C_act)_pq at b = (p, q),
    ///            p < q, b = p Na - p (p - 1) / 2 + q - p (n_b = Na (Na + 1) / 2 entries).
    std::vector<std::vector<double>> act;
    /// Polarizer dots (env_response with pol = true), per density X: <D_pol, dV> = tr(D_pol dV), D_pol = frame.pol.D.
    std::vector<double> pol;
};

/// The response of the environment terms to the densities X_c = density(c), c in [0, n), in the MO
/// columns [col0, col0 + ncol); with span / pol, also their span images (EnvRows::act) / polarizer dots
/// (EnvRows::pol) from the same kernel call. Each term's kernel is called once per batch; a batch holds as many
/// densities as fit the free memory (X and dV, two nso x nso matrices, and the terms'
/// EnvironmentTerm::bytes_per_density per density), at least one.
EnvRows env_response(const EnvFrame& frame, int n, const std::function<SharedMatrix(int)>& density, int col0,
                     int ncol, bool span = false, bool pol = false);

/// Densities of the active span in coordinates: X_c = sum_b B[b, c] E_b, E_pp = c_p c_p^T,
/// E_pq = c_p c_q^T + c_q c_p^T (p < q), b = p Na - p (p - 1) / 2 + q - p; B row-major n_b x n.
struct KernelBasis {
    int n_active = 0;
    int n = 0;
    std::vector<double> B;
    /// B = I over the n_b span densities E_b.
    static KernelBasis span(int n_active);
    /// Diagonal columns: X_c = C_act diag(d_c) C_act^T, d row-major n x n_active.
    static KernelBasis diagonal(int n_active, const std::vector<double>& d);
    /// The symmetric active block A (row-major n_active x n_active) of X_c = C_act A C_act^T.
    void active_block(int c, std::vector<double>& A) const;
};

/// env_response over the densities of a kernel basis: X_c = frame.active_density(A_c), all MO columns.
EnvRows kernel_images(const EnvFrame& frame, const KernelBasis& basis, bool span, bool pol = false);

}  // namespace reks
}  // namespace psi

#endif  // REKS_ENV_RESPONSE_H
