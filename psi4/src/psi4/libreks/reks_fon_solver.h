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

#ifndef REKS_FON_SOLVER_H
#define REKS_FON_SOLVER_H

#include "reks_report_level.h"
#include "reks_math.h"
#include "reks_simplex.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libqt/qt.h"

#include <functional>
#include <cmath>
#include <algorithm>
#include <limits>
#include <string>
#include <vector>

namespace psi {
namespace reks {

/// FON optimization objective. Each callback sets FON state from its trial
/// point internally before evaluating; the solver holds no FON state.
struct FONObjective {
    int ndim;
    std::function<double(const std::vector<double>&)> energy;
    std::function<std::vector<double>(const std::vector<double>&)> gradient;
    std::function<std::vector<double>(const std::vector<double>&)> hessian;
    /// Magnitude S(x) whose eps-multiple bounds the rounding of energy(x): for E = sum_t e_t,
    /// S = sum_t |e_t|. Unset: S = max(1, |E|).
    std::function<double(const std::vector<double>&)> energy_scale;
};

struct MicroSolverIterInfo {
    int iter;
    double energy;
    double residual;   ///< KKT residual ||P(x - g) - x|| at the iterate the step left
    double step_norm;
    std::vector<double> fon;
};

/// One per-geminal feasible block over a contiguous run of the flat FON vector:
/// x[offset+i] >= lb[i] for i in [0, width), and sum_i x[offset+i] <= budget.
/// A width-1 block is the box [lb, budget] of a pair geminal's free occupation.
struct FonBlockSpec {
    int offset;
    int width;
    double budget;
    std::vector<double> lb;
};

/// Slack within which a facet counts as active: a coordinate this close to its
/// bound, or a block sum this close to its budget, is on the facet.
constexpr double kFacetWindow = 1e-10;

/// Lower edge of a generation's FON box [lo, 2 - margin]: lo = floor (REKS_<G>_FON)
/// if set (>= 0), else margin (REKS_FON_MICRO_BOUND_MARGIN).
inline double fon_lower_bound(double floor, double margin) { return floor >= 0.0 ? floor : margin; }

/// x <- P(x), the Euclidean projection onto the feasible set: per block the interval
/// [lb, budget] (width 1) or the simplex {x_i >= lb_i, sum_i x_i <= budget} (width > 1).
inline void project_fon_blocks(std::vector<double>& x, const std::vector<FonBlockSpec>& blocks) {
    thread_local std::vector<double> sub;
    for (const FonBlockSpec& b : blocks) {
        if (b.width == 1) {
            x[b.offset] = std::max(b.lb[0], std::min(b.budget, x[b.offset]));
            continue;
        }
        sub.assign(x.begin() + b.offset, x.begin() + b.offset + b.width);
        simplex::simplex_project(sub, b.lb, b.budget);
        for (int i = 0; i < b.width; ++i) x[b.offset + i] = sub[i];
    }
}

/// y = P(x - g), the projected-gradient point; returns the KKT residual ||y - x||.
inline double fon_projected_step(const std::vector<double>& x, const std::vector<double>& g,
                                 const std::vector<FonBlockSpec>& blocks, std::vector<double>& y) {
    y.resize(x.size());
    for (size_t i = 0; i < x.size(); ++i) y[i] = x[i] - g[i];
    project_fon_blocks(y, blocks);
    double s = 0.0;
    for (size_t i = 0; i < x.size(); ++i) s += (y[i] - x[i]) * (y[i] - x[i]);
    return std::sqrt(s);
}

/// Coordinate i held on its bound: g_i = 0, row and column i of H (n x n, row-major) zero, H_ii = 1.
inline void freeze_coordinate(std::vector<double>& g, std::vector<double>& H, int n, int i) {
    for (int k = 0; k < n; ++k) {
        H[i * n + k] = 0.0;
        H[k * n + i] = 0.0;
    }
    H[i * n + i] = 1.0;
    g[i] = 0.0;
}

/// Vector part of the sum-facet projection over the coordinates F:  g <- P g,  P = I - u u^T,
/// u = 1_F / sqrt(|F|).
inline void project_sum_facet_vector(std::vector<double>& g, const std::vector<int>& F) {
    const double inv = 1.0 / static_cast<double>(F.size());
    double gm = 0.0;
    for (int i : F) gm += g[i];
    gm *= inv;
    for (int i : F) g[i] -= gm;
}

/// Matrix part of the sum-facet projection:  H <- P H P  (H n x n, row-major).
inline void project_sum_facet_matrix(std::vector<double>& H, int n, const std::vector<int>& F) {
    const double inv = 1.0 / static_cast<double>(F.size());
    for (int k = 0; k < n; ++k) {
        double cm = 0.0;
        for (int i : F) cm += H[i * n + k];
        cm *= inv;
        for (int i : F) H[i * n + k] -= cm;
    }
    for (int i = 0; i < n; ++i) {
        double rm = 0.0;
        for (int k : F) rm += H[i * n + k];
        rm *= inv;
        for (int k : F) H[i * n + k] -= rm;
    }
}

/// Sum facet over the coordinates F:  g <- P g,  H <- P H P,  P = I - u u^T,  u = 1_F / sqrt(|F|)
/// (H n x n, row-major).
inline void project_sum_facet(std::vector<double>& g, std::vector<double>& H, int n, const std::vector<int>& F) {
    project_sum_facet_vector(g, F);
    project_sum_facet_matrix(H, n, F);
}

/// Matrix of the Newton system restricted to the tangent of the sum facet F:  H <- P H P + u u^T,
/// so the solution x of H x = P g has u^T x = 0 (H n x n, row-major).
inline void restrict_matrix_to_sum_facet(std::vector<double>& H, int n, const std::vector<int>& F) {
    project_sum_facet_matrix(H, n, F);
    const double inv = 1.0 / static_cast<double>(F.size());
    for (int a : F)
        for (int b : F) H[a * n + b] += inv;
}

/// Newton system restricted to the tangent of the sum facet F:  g <- P g,  H <- P H P + u u^T.
inline void restrict_to_sum_facet(std::vector<double>& g, std::vector<double>& H, int n,
                                  const std::vector<int>& F) {
    project_sum_facet_vector(g, F);
    restrict_matrix_to_sum_facet(H, n, F);
}

struct MicroSolverConfig {
    int max_nr_iter = 50;
    int max_ls_iter = 20;
    double lower_bound = 0.0;
    double upper_bound = 2.0;
    /// Per-geminal simplex blocks; empty => per-coordinate box [lower_bound, upper_bound].
    std::vector<FonBlockSpec> blocks;
    bool collect_history = false;    ///< fills MicroSolverResult::history

    double gradient_tol = 0.0;       ///< KKT residual ||P(x - g) - x|| (0 = disabled)
    double convergence_tol = 1e-12;  ///< projected Newton step ||P(x + d) - x|| (0 = disabled)

    double min_eigenvalue = 1e-8;    ///< floor on |eigenvalue| of the reduced Hessian
    double max_step = 0.0;           ///< cap on ||d|| (0 = unlimited)
};

struct MicroSolverResult {
    std::vector<double> fon;
    double energy = 0.0;
    double residual = 0.0;   ///< KKT residual at the last gradient evaluation
    bool converged = false;
    int nr_iterations = 0;
    std::vector<MicroSolverIterInfo> history;  ///< populated if cfg.collect_history
};

/// Projected Newton minimizer of a FON energy over the product P of the
/// per-geminal blocks P_b = { x_i >= lb_i, sum_i x_i <= budget_b } (two-metric
/// projection, Bertsekas, D. P. SIAM J. Control Optim. 1982, 20, 221, on the
/// facets of the blocks). Per iteration at x, with g = grad E(x), H = hess E(x):
///
///   1. y = P(x - g);  r = ||y - x||  is the KKT residual: r = 0 iff -g lies in
///      the normal cone of P at x. Converged when r < gradient_tol.
///   2. Working set W = facets active at x (within kFacetWindow) that y keeps,
///      i.e. those whose multiplier in the projection is nonnegative. A facet
///      active at x that y leaves is released.
///   3. Newton direction on the face of W: freeze the coordinates of W's lower
///      bounds (row/column i of H -> e_i, g_i -> 0) and project each block whose
///      sum facet is in W onto the tangent space of that facet, u = 1_F/sqrt|F|
///      over its free coordinates F:  g <- (I - uu^T) g,  H <- (I - uu^T) H (I - uu^T).
///      H is made positive definite by |w| on its eigenvalues (floored at
///      min_eigenvalue), so d = -H_mod^{-1} g is a descent direction on the face
///      also at a saddle, with the Newton scale along negative curvature.
///      A released facet that d would cross (a lower bound with d_i < 0, a sum
///      facet with sum_F d > 0) joins W and d is recomputed on the smaller face.
///   4. Projected full step s = P(x + d) - x. Converged when ||s|| <= convergence_tol:
///      the residual test alone is unreachable in a stiff direction (H ~ 1e6 at the
///      n = 2 cap puts the minimum within 1e-16 of x at |g| = 1e-10). When the
///      predicted change g^T s is below the resolution of E, 10 eps S(x)
///      (FONObjective::energy_scale), the step is taken as is: Newton converges on the
///      analytic gradient where an energy comparison is noise.
///   5. Otherwise Armijo backtracking along the projection arc x(a) = P(x + a d),
///      a = 1, 1/2, 1/4, ...:  E(x(a)) <= E(x) + c g^T (x(a) - x), c = 1e-4. Facets
///      d crosses at a < 1 are entered exactly by the projection, so the next
///      iteration sees them active.
///
/// An iteration whose line search finds no acceptable step, and the iteration cap,
/// return converged = false.
class FONMicroSolver {
public:
    /// Predicted |dE| below kEnergyResolution * eps * S(x) is not resolvable by an
    /// energy comparison.
    static constexpr double kEnergyResolution = 10.0;

    /// kEnergyResolution * eps * S(x), E = obj.energy(x);
    /// S = obj.energy_scale(x) if set, else max(1, |E|).
    static double energy_resolution(const FONObjective& obj, const std::vector<double>& x, double E) {
        const double scale = obj.energy_scale ? obj.energy_scale(x) : std::max(1.0, std::abs(E));
        return kEnergyResolution * std::numeric_limits<double>::epsilon() * scale;
    }

    explicit FONMicroSolver(int ndim) : ndim_(ndim) {}

    MicroSolverResult solve(const FONObjective& obj,
                            const std::vector<double>& start,
                            const MicroSolverConfig& cfg) {
        std::vector<FonBlockSpec> box;
        if (cfg.blocks.empty()) {
            box.reserve(ndim_);
            for (int i = 0; i < ndim_; ++i)
                box.push_back({i, 1, cfg.upper_bound, std::vector<double>(1, cfg.lower_bound)});
        }
        const std::vector<FonBlockSpec>& blocks = cfg.blocks.empty() ? box : cfg.blocks;
        const int nb = static_cast<int>(blocks.size());

        MicroSolverResult result;
        result.fon = start;
        project_fon_blocks(result.fon, blocks);
        std::vector<double>& x = result.fon;

        double E = obj.energy(x);
        result.energy = E;

        std::vector<double> y(ndim_), d(ndim_), x_trial(ndim_), g, H;
        std::vector<char> frozen(ndim_), sum_on(nb);

        for (int iter = 0; iter < cfg.max_nr_iter; ++iter) {
            g = obj.gradient(x);

            const double r = fon_projected_step(x, g, blocks, y);
            result.residual = r;

            if (cfg.gradient_tol > 0.0 && r < cfg.gradient_tol) {
                result.energy = E;
                result.converged = true;
                result.nr_iterations = iter;
                return result;
            }

            // Hessian only needed for the Newton step; skip it on the converged iter.
            H = obj.hessian(x);

            working_set(x, y, blocks, frozen, sum_on);
            do {
                newton_direction(g, H, blocks, frozen, sum_on, cfg.min_eigenvalue, d);
            } while (freeze_crossed(x, d, blocks, frozen, sum_on));

            if (cfg.max_step > 0.0) {
                const double dnorm = norm(d);
                if (dnorm > cfg.max_step) {
                    const double scale = cfg.max_step / dnorm;
                    for (int i = 0; i < ndim_; ++i) d[i] *= scale;
                }
            }

            // Projected full step: the step test, and the energy-resolution test.
            for (int i = 0; i < ndim_; ++i) x_trial[i] = x[i] + d[i];
            project_fon_blocks(x_trial, blocks);
            double dE_full = 0.0, sq_full = 0.0;
            for (int i = 0; i < ndim_; ++i) {
                const double s = x_trial[i] - x[i];
                dE_full += g[i] * s;
                sq_full += s * s;
            }
            const double step_full = std::sqrt(sq_full);
            if (cfg.convergence_tol > 0.0 && step_full <= cfg.convergence_tol) {
                result.energy = E;
                result.converged = true;
                result.nr_iterations = iter;
                return result;
            }
            const double dE_res = energy_resolution(obj, x, E);

            double step_norm = step_full;
            if (std::abs(dE_full) < dE_res) {
                E = obj.energy(x_trial);
            } else {
                // Armijo backtracking along the projection arc; ls = 0 is the full step.
                bool accepted = false;
                double alpha = 1.0;
                double dE_lin = dE_full, sq = sq_full;
                for (int ls = 0; ls < cfg.max_ls_iter; ++ls) {
                    if (ls > 0) {
                        alpha *= 0.5;
                        dE_lin = 0.0;
                        sq = 0.0;
                        for (int i = 0; i < ndim_; ++i) {
                            x_trial[i] = x[i] + alpha * d[i];
                        }
                        project_fon_blocks(x_trial, blocks);
                        for (int i = 0; i < ndim_; ++i) {
                            const double s = x_trial[i] - x[i];
                            dE_lin += g[i] * s;
                            sq += s * s;
                        }
                    }
                    if (sq == 0.0) continue;
                    const double E_trial = obj.energy(x_trial);
                    if (E_trial <= E + kArmijo * dE_lin) {
                        accepted = true;
                        step_norm = std::sqrt(sq);
                        E = E_trial;
                        break;
                    }
                }
                if (!accepted) {
                    result.energy = E;
                    result.converged = false;
                    result.nr_iterations = iter + 1;
                    return result;
                }
            }
            x.swap(x_trial);

            if (cfg.collect_history) {
                MicroSolverIterInfo info;
                info.iter = iter;
                info.energy = E;
                info.residual = r;
                info.step_norm = step_norm;
                info.fon = x;
                result.history.push_back(info);
            }
        }

        result.energy = E;
        result.converged = false;
        result.nr_iterations = cfg.max_nr_iter;
        return result;
    }

private:
    int ndim_;

    static constexpr double kArmijo = 1e-4;

    /// W = facets active at x that the projection y = P(x - g) keeps.
    static void working_set(const std::vector<double>& x, const std::vector<double>& y,
                            const std::vector<FonBlockSpec>& blocks,
                            std::vector<char>& frozen, std::vector<char>& sum_on) {
        for (size_t b = 0; b < blocks.size(); ++b) {
            const FonBlockSpec& blk = blocks[b];
            double sx = 0.0, sy = 0.0;
            for (int c = 0; c < blk.width; ++c) {
                const int i = blk.offset + c;
                frozen[i] = (x[i] - blk.lb[c] <= kFacetWindow) && (y[i] - blk.lb[c] <= kFacetWindow);
                sx += x[i];
                sy += y[i];
            }
            sum_on[b] = (blk.budget - sx <= kFacetWindow) && (blk.budget - sy <= kFacetWindow);
        }
    }

    /// Adds to W every released active facet that d crosses; true if W grew.
    static bool freeze_crossed(const std::vector<double>& x, const std::vector<double>& d,
                               const std::vector<FonBlockSpec>& blocks,
                               std::vector<char>& frozen, std::vector<char>& sum_on) {
        bool grew = false;
        for (size_t b = 0; b < blocks.size(); ++b) {
            const FonBlockSpec& blk = blocks[b];
            double sx = 0.0, sd = 0.0;
            for (int c = 0; c < blk.width; ++c) {
                const int i = blk.offset + c;
                if (!frozen[i] && x[i] - blk.lb[c] <= kFacetWindow && d[i] < 0.0) {
                    frozen[i] = 1;
                    grew = true;
                }
                sx += x[i];
                sd += d[i];
            }
            if (!sum_on[b] && blk.budget - sx <= kFacetWindow && sd > 0.0) {
                sum_on[b] = 1;
                grew = true;
            }
        }
        return grew;
    }

    /// d = -H_mod^{-1} g on the face of W (see the class comment, step 3).
    void newton_direction(const std::vector<double>& g_in, const std::vector<double>& H_in,
                          const std::vector<FonBlockSpec>& blocks,
                          const std::vector<char>& frozen, const std::vector<char>& sum_on,
                          double min_eigenvalue, std::vector<double>& d) const {
        const int n = ndim_;
        std::vector<double> g = g_in;
        std::vector<double> H = H_in;

        for (int i = 0; i < n; ++i)
            if (frozen[i]) freeze_coordinate(g, H, n, i);
        for (size_t b = 0; b < blocks.size(); ++b) {
            if (!sum_on[b]) continue;
            const FonBlockSpec& blk = blocks[b];
            std::vector<int> F;
            for (int c = 0; c < blk.width; ++c)
                if (!frozen[blk.offset + c]) F.push_back(blk.offset + c);
            if (!F.empty()) project_sum_facet(g, H, n, F);
        }

        if (n == 1) {
            const double h = std::max(std::abs(H[0]), min_eigenvalue);
            d[0] = -g[0] / h;
        } else {
            std::vector<double> w(n);
            const int lwork = std::max(3 * n - 1, 1);
            std::vector<double> work(lwork);
            const int info = C_DSYEV('V', 'L', n, H.data(), n, w.data(), work.data(), lwork);
            if (info != 0)
                throw PSIEXCEPTION("REKS FONMicroSolver: DSYEV on the " + std::to_string(n) +
                                         "x" + std::to_string(n) + " FON Hessian failed, info = " +
                                         std::to_string(info));
            // d = V diag(-1/|w|) V^T g; V column-major in H after DSYEV.
            std::fill(d.begin(), d.end(), 0.0);
            for (int e = 0; e < n; ++e) {
                double ge = 0.0;
                for (int j = 0; j < n; ++j) ge += H[j + e * n] * g[j];
                const double coef = -ge / std::max(std::abs(w[e]), min_eigenvalue);
                for (int i = 0; i < n; ++i) d[i] += H[i + e * n] * coef;
            }
        }

        // Back onto the face: roundoff of the frozen rows and of the sum-facet
        // null direction.
        for (int i = 0; i < n; ++i)
            if (frozen[i]) d[i] = 0.0;
        for (size_t b = 0; b < blocks.size(); ++b) {
            if (!sum_on[b]) continue;
            const FonBlockSpec& blk = blocks[b];
            double dm = 0.0;
            int nf = 0;
            for (int c = 0; c < blk.width; ++c)
                if (!frozen[blk.offset + c]) { dm += d[blk.offset + c]; ++nf; }
            if (nf == 0) continue;
            dm /= static_cast<double>(nf);
            for (int c = 0; c < blk.width; ++c)
                if (!frozen[blk.offset + c]) d[blk.offset + c] -= dm;
        }
    }

    static double norm(const std::vector<double>& v) {
        double s = 0.0;
        for (double x : v) s += x * x;
        return std::sqrt(s);
    }
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_FON_SOLVER_H
