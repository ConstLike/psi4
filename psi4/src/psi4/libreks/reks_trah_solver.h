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

#ifndef REKS_TRAH_SOLVER_H
#define REKS_TRAH_SOLVER_H

/// @file reks_trah_solver.h
/// @brief Trust-region Newton step to a stationary point of the joint (kappa, FON)
///        SA-REKS energy -- pure math.
///
/// The target is the stationary point g = 0 of E_SA(kappa, n), not its minimum: the
/// symmetry-adapted (delocalized) SA-REKS solution is a saddle of E_SA along the
/// inter-pair active rotations, so every Hessian mode is followed to its own
/// stationary value (eigenvector following with the mode set read off the current
/// Hessian signature). Solves the box-constrained damped Newton step
///
///     s(mu) = -sum_i  V_i  (V_i^T g) / (lambda_i + sgn(lambda_i) mu),   mu >= 0
///     s.t.    ||s|| <= trust_radius
///             lower <= x + s <= upper
///
/// with H = V diag(lambda) V^T. mu = 0 is the pure Newton step; ||s(mu)|| decreases
/// monotonically in mu, so a bisection on mu lands the step on the trust radius when
/// the Newton step overshoots it. Near-singular modes (|lambda| ~ 0) carry a
/// gradient component only through the damping, so a redundant rotation never
/// produces a runaway step.
///
/// Box constraints handled by single-pass active-set: fix violated variables at
/// their bounds, fold their coupling into the gradient, re-solve the reduced step.
///
/// The trust radius is driven by the residual, not the energy: rho compares the
/// achieved reduction of ||g||^2 with the reduction the linear model g + H s
/// predicted for the step (the energy can rise on the way to a saddle).
/// After a hard-case step (s <- s + sigma tau v_nc along a negative-curvature mode v_nc of
/// the minimization block, filling the trust radius) the residual grows by design, so rho is
/// the energy ratio (E_prev - E_now) / (-(g^T s + s^T H s / 2)) with the unmodified Hessian.
///
/// References:
///   Nocedal, J.; Wright, S. J. Numerical Optimization, 2nd ed.; Springer: New York, 2006;
///     Ch. 4 (trust region), Ch. 11 (trust region for nonlinear equations)
///   Baker, J. J. Comput. Chem. 1986, 7, 385 (eigenvector following)
///   Cerjan, C. J.; Miller, W. H. J. Chem. Phys. 1981, 75, 2800
///   Helmich-Paris, B. J. Chem. Phys. 2021, 154, 164104

#include <vector>
#include <cmath>
#include <algorithm>

#include "reks_math.h"

namespace psi {
namespace reks {

/// Result of a single TRAH step computation.
///
/// predicted_decrease = pred_orb + sum_b pred_fon[b] + sum_b pred_cross[b] is the
/// quadratic-model energy change -(g^T s + 0.5 s^T H s); it is negative for a step
/// climbing to a saddle and is reported for diagnostics only. The FON x FON terms
/// between different FON blocks are zero without environment terms (the FON blocks
/// decouple); the environment block adds them to predicted_decrease only, not to the
/// parts. pred_fon/pred_cross indexed by FON block b, parallel to
/// CombinedGradient::fon_blocks.
struct TRAHResult {
    std::vector<double> step;       ///< Step vector (size N)
    double predicted_decrease;      ///< Quadratic-model energy decrease (positive = down)
    double pred_orb = 0.0;          ///< Orbital subspace contribution
    std::vector<double> pred_fon;     ///< FON subspace contribution, per FON block
    std::vector<double> pred_cross;   ///< Orbital x FON cross contribution, per FON block
    double mu;                      ///< Damping shift (0 = pure Newton step)
    double pred_gnorm_sq;           ///< ||g + H s||^2 predicted by the linear residual model
    int n_active_bounds;            ///< Number of variables fixed at bounds
    bool step_on_boundary;          ///< Step reached trust region boundary
};

/// Persistent state across macro-iterations for trust-radius management
struct TRAHState {
    double trust_radius = 0.4;     ///< Current trust radius
    double prev_gnorm_sq = 0.0;    ///< ||g||^2 the previous step started from
    double prev_pred_gnorm_sq = 0.0;  ///< ||g + H s||^2 the previous step predicted
    double prev_pred_orb = 0.0;        ///< Previous pred: orbital contribution
    std::vector<double> prev_pred_fon;     ///< Previous pred: FON per FON block
    std::vector<double> prev_pred_cross;   ///< Previous pred: orbital x FON cross per FON block
    bool initialized = false;      ///< Has a step been taken?
    double prev_rho = 1.0;         ///< rho from previous step (actual/predicted residual reduction)
    bool prev_step_on_boundary = false;  ///< Whether previous step hit TR boundary
    /// Previous step carried a negative-curvature component: its rho is the energy ratio
    /// (E_prev - E_now) / prev_pred_energy_decrease, prev_pred_energy_decrease = -(g^T s + s^T H s / 2)
    /// with the unmodified Hessian.
    bool prev_nc_step = false;
    double prev_energy = 0.0;
    double prev_pred_energy_decrease = 0.0;

    static constexpr double TR_MIN = 0.01;  ///< Minimum trust radius
    static constexpr double TR_MAX = 2.0;   ///< Maximum trust radius
};

/// Pure-math trust-region Newton solver for the joint stationary point.
/// All methods are static. Cost: O(N^3) for the eigendecomposition.
class TrustRegionSolver {
   public:
    /// Compute the damped Newton step with box constraints.
    ///
    /// @param g       Gradient vector (size N)
    /// @param H       Hessian matrix (N*N, row-major)
    /// @param lower   Lower bounds on x (size N; use -1e30 for unconstrained)
    /// @param upper   Upper bounds on x (size N; use +1e30 for unconstrained)
    /// @param x       Current point (size N)
    /// @param state   Trust region state (read-only: uses trust_radius)
    /// @return        TRAHResult with step, predicted quantities, diagnostics
    static TRAHResult compute_step(const std::vector<double>& g, const std::vector<double>& H,
                                   const std::vector<double>& lower, const std::vector<double>& upper,
                                   const std::vector<double>& x, const TRAHState& state) {
        int N = static_cast<int>(g.size());

        TRAHResult result;
        result.step.assign(N, 0.0);
        result.predicted_decrease = 0.0;
        result.mu = 0.0;
        result.pred_gnorm_sq = 0.0;
        result.n_active_bounds = 0;
        result.step_on_boundary = false;

        if (N == 0 || state.trust_radius < 1e-14) return result;

        // Unconstrained damped Newton step over all N variables.
        double mu_val = 0.0;
        solve_damped_newton(g.data(), H.data(), N, state.trust_radius, result.step.data(), mu_val);
        result.mu = mu_val;

        // Box-constraint check: clamp steps that exit [lower, upper].
        std::vector<bool> fixed(N, false);
        for (int i = 0; i < N; ++i) {
            double x_new = x[i] + result.step[i];
            if (x_new < lower[i]) {
                result.step[i] = lower[i] - x[i];
                fixed[i] = true;
            } else if (x_new > upper[i]) {
                result.step[i] = upper[i] - x[i];
                fixed[i] = true;
            }
        }

        int n_fixed = 0;
        for (int i = 0; i < N; ++i) {
            if (fixed[i]) n_fixed++;
        }
        result.n_active_bounds = n_fixed;

        // Re-solve on the free subspace, folding fixed-variable coupling into the gradient.
        if (n_fixed > 0 && n_fixed < N) {
            std::vector<int> free_idx;
            for (int i = 0; i < N; ++i) {
                if (!fixed[i]) free_idx.push_back(i);
            }
            int M = static_cast<int>(free_idx.size());

            // Effective gradient: g_eff[a] = g[ia] + sum_{fixed j} H[ia,j] * step[j]
            std::vector<double> g_eff(M);
            for (int a = 0; a < M; ++a) {
                int ia = free_idx[a];
                g_eff[a] = g[ia];
                for (int j = 0; j < N; ++j) {
                    if (fixed[j]) {
                        g_eff[a] += H[ia * N + j] * result.step[j];
                    }
                }
            }

            std::vector<double> H_red(M * M);
            for (int a = 0; a < M; ++a) {
                for (int b = 0; b < M; ++b) {
                    H_red[a * M + b] = H[free_idx[a] * N + free_idx[b]];
                }
            }

            // h_eff = sqrt(trust_radius^2 - fixed_norm_sq): L2 step budget left for the free block
            double fixed_norm_sq = 0.0;
            for (int i = 0; i < N; ++i) {
                if (fixed[i]) fixed_norm_sq += result.step[i] * result.step[i];
            }
            double h_sq = state.trust_radius * state.trust_radius - fixed_norm_sq;
            if (h_sq > 1e-14) {
                double h_eff = std::sqrt(h_sq);
                std::vector<double> s_red(M, 0.0);
                double mu2 = 0.0;
                solve_damped_newton(g_eff.data(), H_red.data(), M, h_eff, s_red.data(), mu2);
                for (int a = 0; a < M; ++a) {
                    result.step[free_idx[a]] = s_red[a];
                }
            }
        }

        double step_norm_sq = 0.0;
        for (int i = 0; i < N; ++i) step_norm_sq += result.step[i] * result.step[i];
        result.step_on_boundary = (std::sqrt(step_norm_sq) >= 0.99 * state.trust_radius);

        // Model quantities on the actual (post-clamp) step.
        result.predicted_decrease = predicted_decrease(g.data(), H.data(), result.step.data(), N);
        result.pred_gnorm_sq = predicted_gnorm_sq(g.data(), H.data(), result.step.data(), N);

        return result;
    }

    /// Update trust radius from the observed residual reduction.
    ///
    ///   rho = (||g_prev||^2 - ||g_now||^2) / (||g_prev||^2 - ||g_prev + H s||^2)
    ///
    /// Schedule (Nocedal-Wright with boundary-aware expansion):
    ///   rho > 0.75 AND step on boundary :  TR *= 2.0  (model accurate, TR was binding)
    ///   rho > 0.75 AND step interior     :  TR *= 1.2  (model accurate, TR not binding)
    ///   0.25 < rho <= 0.75               :  TR *= 1.05 (gentle growth)
    ///   0 <= rho <= 0.25                 :  TR *= 0.7  (poor model, shrink)
    ///   rho < 0                          :  TR *= 0.5, step always accepted (no-reject policy)
    ///
    /// No-reject: a rejected step wastes an SCF iteration; TR shrinkage alone is
    /// sufficient safety. A vanishing predicted reduction (converged residual) leaves
    /// the radius unchanged.
    ///
    /// @param gnorm_sq  ||g||^2 at the point the previous step arrived at
    /// @param state     Modified: trust_radius and prev_rho updated
    static void update_trust_radius(double gnorm_sq, TRAHState& state) {
        const double pred_reduction = state.prev_gnorm_sq - state.prev_pred_gnorm_sq;
        if (pred_reduction <= 1e-24) return;
        update_trust_radius_rho((state.prev_gnorm_sq - gnorm_sq) / pred_reduction, state);
    }

    /// Trust-radius schedule above for a given agreement ratio rho.
    static void update_trust_radius_rho(double rho, TRAHState& state) {
        state.prev_rho = rho;

        if (rho > 0.75) {
            state.trust_radius *= state.prev_step_on_boundary ? 2.0 : 1.2;
        } else if (rho > 0.25) {
            state.trust_radius *= 1.05;
        } else if (rho >= 0.0) {
            state.trust_radius *= 0.7;
        } else {
            state.trust_radius *= 0.5;
        }

        state.trust_radius = std::clamp(state.trust_radius, TRAHState::TR_MIN, TRAHState::TR_MAX);
    }

    /// Quadratic-model energy decrease for a given step.
    /// pred = -(g^T s + 0.5 s^T H s).  Positive if the model energy goes down.
    static double predicted_decrease(const double* g, const double* H, const double* step, int N) {
        if (N == 0) return 0.0;
        // C_DGEMV, not C_DSYMV: H is only symmetric up to rounding and the full
        // product averages the two triangles, which DSYMV would discard.
        std::vector<double> Hs(N, 0.0);
        C_DGEMV('N', N, N, 1.0, const_cast<double*>(H), N, const_cast<double*>(step), 1, 0.0,
                Hs.data(), 1);
        const double gs  = C_DDOT(N, const_cast<double*>(g), 1, const_cast<double*>(step), 1);
        const double sHs = C_DDOT(N, const_cast<double*>(step), 1, Hs.data(), 1);
        return -(gs + 0.5 * sHs);
    }

    /// ||g + H s||^2: the residual the linear model predicts after the step.
    static double predicted_gnorm_sq(const double* g, const double* H, const double* step, int N) {
        if (N == 0) return 0.0;
        std::vector<double> r(g, g + N);
        C_DGEMV('N', N, N, 1.0, const_cast<double*>(H), N, const_cast<double*>(step), 1, 1.0,
                r.data(), 1);
        return C_DDOT(N, r.data(), 1, r.data(), 1);
    }

   private:
    /// Damped Newton step to the stationary point (file-level algorithm above).
    ///
    /// @param g     Gradient (size N)
    /// @param H     Hessian (NxN row-major)
    /// @param N     Problem dimension
    /// @param h     Trust radius
    /// @param step  Output: step vector (size N, caller-allocated)
    /// @param mu    Output: damping shift (mu = 0 for the pure Newton step)
    static void solve_damped_newton(const double* g, const double* H, int N, double h, double* step,
                                    double& mu) {
        double g_norm_sq = 0.0;
        for (int i = 0; i < N; ++i) g_norm_sq += g[i] * g[i];
        if (g_norm_sq < 1e-28) {
            std::fill(step, step + N, 0.0);
            mu = 0.0;
            return;
        }

        std::vector<double> lambda, V;
        lapack_diagonalize(H, N, lambda, V);
        // lambda: eigenvalues sorted ascending
        // V[k*N+i] = k-th component of i-th eigenvector

        // gt = V^T g, gradient rotated into eigenvector basis; transa='T' since
        // eigenvectors are columns of row-major V.
        std::vector<double> gt(N, 0.0);
        C_DGEMV('T', N, N, 1.0, V.data(), N, const_cast<double*>(g), 1, 0.0, gt.data(), 1);

        // ||s(mu)||^2 = sum_i gt[i]^2 / (|lambda[i]| + mu)^2, decreasing in mu >= 0.
        auto step_norm_at = [&](double trial_mu) -> double {
            double norm_sq = 0.0;
            for (int i = 0; i < N; ++i) {
                const double d = std::abs(lambda[i]) + trial_mu;
                norm_sq += (d > 0.0) ? gt[i] * gt[i] / (d * d) : 0.0;
            }
            return std::sqrt(norm_sq);
        };

        // Pure Newton step when every mode is resolved and the step fits.
        constexpr double lambda_singular = 1e-10;
        bool singular = false;
        for (int i = 0; i < N; ++i)
            if (std::abs(lambda[i]) <= lambda_singular && std::abs(gt[i]) > 1e-14) singular = true;
        if (!singular && step_norm_at(0.0) <= h) {
            mu = 0.0;
            build_step_from_eigdecomp(gt, lambda, V, N, 0.0, step);
            return;
        }

        // Bisection on mu in [0, mu_hi], mu_hi = ||g|| / h bounding ||s(mu_hi)|| <= h.
        double mu_lo = 0.0;
        double mu_hi = std::sqrt(g_norm_sq) / h;
        static constexpr int MAX_BISECT = 60;
        mu = mu_hi;
        for (int iter = 0; iter < MAX_BISECT; ++iter) {
            const double mu_mid = 0.5 * (mu_lo + mu_hi);
            const double sn = step_norm_at(mu_mid);
            if (sn > h) {
                mu_lo = mu_mid;  // Step too large: damp harder
            } else {
                mu_hi = mu_mid;  // Step fits: damp less
                mu = mu_mid;
            }
            // Converged: step norm within 0.1% of trust radius
            if (std::abs(sn / h - 1.0) < 1e-3) {
                mu = mu_mid;
                break;
            }
        }

        build_step_from_eigdecomp(gt, lambda, V, N, mu, step);
    }

    /// Compute step from H eigendecomposition and damping shift:
    ///   s = -sum_i gt[i] / (lambda[i] + sgn(lambda[i]) mu) * V[:,i]
    static void build_step_from_eigdecomp(const std::vector<double>& gt, const std::vector<double>& lambda,
                                          const std::vector<double>& V, int N, double mu, double* step) {
        std::vector<double> coeff(N);
        for (int i = 0; i < N; ++i) {
            const double sgn = (lambda[i] < 0.0) ? -1.0 : 1.0;
            const double d = lambda[i] + sgn * mu;
            coeff[i] = (d != 0.0) ? -gt[i] / d : 0.0;
        }
        // s = V coeff; transa='N' since eigenvector i is column i of row-major V.
        // beta = 0 overwrites every entry of step.
        C_DGEMV('N', N, N, 1.0, const_cast<double*>(V.data()), N, coeff.data(), 1, 0.0, step, 1);
    }
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_TRAH_SOLVER_H
