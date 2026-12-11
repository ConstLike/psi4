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

#ifndef REKS_DAVIDSON_H
#define REKS_DAVIDSON_H

#include "reks_si_types.h"

#include <string>
#include <vector>

namespace psi {
namespace reks {
namespace si {

/// What the block Davidson solver of the SI eigenproblem is asked for.
struct DavidsonSettings {
    int    n_vec = 1;          ///< eigenvector rows returned (the lowest roots)
    double tol = 1e-12;        ///< residual tolerance ||A x - theta x||_2 (Eh)
    double degen_tol = 1e-6;   ///< spacing below which roots at the edge of the computed set form one cluster
    bool   s_identity = false; ///< S taken as I (the direct path's numeric S == I test)
    double sigma = 0.0;        ///< null threshold on the S eigenvalues
    int    cassette = 0;       ///< SI cassette index
    /// Config-space start rows (n each, at most k_t used), e.g. the eigenvectors of a nearby problem;
    /// their Lowdin coordinates x = X'^T S c join the start basis.
    std::vector<double> guess;
    bool   all_vectors = false;  ///< coeffs holds every computed root (k_t rows), not the n_vec lowest
};

/// Lowest roots of the SI eigenproblem from the block Davidson solver.
struct DavidsonResult {
    std::vector<double> energies;  ///< k_t computed roots, ascending (Eh)
    std::vector<double> coeffs;    ///< n_vec x n row-major, config-space eigenvectors (k_t rows with all_vectors)
    int       n_vec = 0;
    int       iterations = 0;
    long long matvecs = 0;         ///< operator applications, counted per vector
    int       collapses = 0;       ///< GD+k collapses of the basis
    double    max_residual = 0.0;  ///< largest verified residual of the computed roots
    double    max_floor = 0.0;     ///< largest rounding floor phi_k of the computed roots
};

/// Lowest eigenpairs of H c = E S c through the operator A = X'^T (H - shift S) X' on the
/// block-rotated canonical (Lowdin) basis X' (X'^T S X' = I over the active space s > sigma):
///   per overlap block c, X_c = U_c s_c^(-1/2) (S == I: X_c = I),
///   M_c = X_c^T (H_cc - shift S_cc) X_c = Q_c Lambda_c Q_c^T,  X'_c = X_c Q_c,
///   A v = Lambda v + X'^T H_x X' v,  H_x = the pairs of H joining two different blocks,
/// shift = min_i H_ii / S_ii. Block Davidson-Liu with GD+k restart and an inner Jacobi-Davidson
/// correction on a sparsified operator; a root converges when its verified residual <= max(tol, phi_k),
/// phi_k = componentwise rounding bound of the computed residual.
/// s_evals / s_evecs: the blocked eigendecomposition of S (unused when s_identity).
DavidsonResult davidson(const SIHamiltonian& H, const BlockedMatrix& S,
                        const std::vector<double>& s_evals, const BlockedEigenvectors& s_evecs,
                        const DavidsonSettings& settings);

/// Solutions of the shifted SI systems on the complement of computed roots.
struct ComplementSolution {
    std::vector<double> x;          ///< n x nrhs row-major config-space solutions, column j = x_j
    int       iterations = 0;       ///< PCG iterations of the longest column
    long long matvecs = 0;          ///< operator applications, counted per vector
    int       restarts = 0;         ///< restarts from an explicit residual
    int       n_deflated = 0;       ///< computed rows kept as the deflation space
    int       n_unconverged = 0;    ///< columns stopped above max(tol, phi)
    int       n_breakdown = 0;      ///< steps with p^T K p <= 0
    double    max_residual = 0.0;   ///< largest explicit residual of the columns
    double    max_floor = 0.0;      ///< largest rounding floor phi of the columns

    /// "<iterations> iterations (longest column), <matvecs> matvecs, <restarts> restarts, <n> unconverged,
    /// <n> breakdowns, max residual <r>, max floor <phi>"
    std::string summary() const;
};

/// x_j in range(X'), S-orthogonal to the computed rows c_k, with
///   X'^T (H - energy_j S) x_j = X'^T (q_j - S C C^T q_j),   C = [c_k] (S-orthonormal computed eigenvectors),
/// i.e. x_j = (H - energy_j S)^+ applied to q_j on the retained (Lowdin) subspace minus the computed roots. Requires,
/// for every column j, every root at or below energy_j among the computed rows (the operator of column j is then SPD
/// on the complement).
/// computed: n_comp x n rows; rhs: nrhs x n rows q_j; energy: the nrhs column energies energy_j; settings: s_identity,
/// sigma (as the eigensolve), tol (residual in the Lowdin coordinates). Returns x as n x nrhs.
ComplementSolution complement_solve(const SIHamiltonian& H, const BlockedMatrix& S,
                                    const std::vector<double>& s_evals, const BlockedEigenvectors& s_evecs,
                                    const DavidsonSettings& settings, const std::vector<double>& energy,
                                    const double* computed, int n_comp, const std::vector<double>& rhs);

/// Cut n through the ascending ev[0..len): from n0, +1 while ev[n] - ev[n - 1] <= tol and n < cap, then -1 while
/// that gap holds and n > lo; a tol cluster is never split unless it reaches cap. Requires n0 >= 1 or n0 >= len.
int cluster_cut(const double* ev, int len, int n0, int cap, int lo, double tol);

}  // namespace si
}  // namespace reks
}  // namespace psi

#endif  // REKS_DAVIDSON_H
