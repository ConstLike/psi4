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

#ifndef REKS_SIMPLEX_H
#define REKS_SIMPLEX_H

/// @file reks_simplex.h
/// @brief Constraint geometry for a 2-electron geminal simplex. A geminal spreads
/// 2 electrons over `width` orbitals, occupations n_0..n_{width-1} with sum n = 2.
/// The free variables are x_i = n_i for i in [0, width-2] (d = width-1 of them); the
/// dependent occupation is n_{width-1} = 2 - sum_i x_i. The feasible region of x is
///     P = { x_i >= lb_i, sum_i x_i <= budget },   budget = 2 - lb_dep,
/// so the dependent occupation obeys n_{width-1} >= lb_dep.

#include <vector>
#include <array>
#include <cmath>
#include <algorithm>

namespace psi {
namespace reks {
namespace simplex {

/// Euclidean projection of x onto P, in place.
///
/// Clamp x_i = max(x_i, lb_i); if sum x <= budget the clamp already lies in P.
/// Otherwise water-fill onto the affine face sum x = budget: find lambda >= 0 with
///     sum_i max(lb_i, x_i - lambda) = budget.
/// In shifted variables z_i = x_i - lb_i >= 0 (post-clamp), cap = budget - sum_i lb_i,
/// this is the projection of z onto { w >= 0, sum w = cap }, solved by the
/// sorted-breakpoint rule (Duchi et al., Proc. ICML, 272-279 (2008)) in O(d log d):
/// sort z descending into u, take the largest rho with
/// u_rho - (1/rho)(sum_{r<=rho} u_r - cap) > 0, set the water level
/// lambda = (1/rho)(sum_{r<=rho} u_r - cap), then x_i = lb_i + max(0, z_i - lambda).
///
/// Precondition: budget >= sum_i lb_i (P nonempty); cap <= 0 returns x = lb.
inline void simplex_project(std::vector<double>& x, const std::vector<double>& lb, double budget) {
    const int d = static_cast<int>(x.size());
    double sum = 0.0;
    for (int i = 0; i < d; ++i) {
        if (x[i] < lb[i]) x[i] = lb[i];
        sum += x[i];
    }
    if (sum <= budget) return;

    double sum_lb = 0.0;
    for (int i = 0; i < d; ++i) sum_lb += lb[i];
    const double cap = budget - sum_lb;
    if (cap <= 0.0) {
        for (int i = 0; i < d; ++i) x[i] = lb[i];
        return;
    }

    std::vector<double> u(d);
    for (int i = 0; i < d; ++i) u[i] = x[i] - lb[i];
    std::sort(u.begin(), u.end(), [](double a, double b) { return a > b; });

    double cumsum = 0.0;
    double lambda = 0.0;
    for (int j = 0; j < d; ++j) {
        cumsum += u[j];
        const double t = (cumsum - cap) / static_cast<double>(j + 1);
        if (u[j] - t > 0.0) lambda = t;
    }

    for (int i = 0; i < d; ++i) {
        const double w = (x[i] - lb[i]) - lambda;
        x[i] = lb[i] + (w > 0.0 ? w : 0.0);
    }
}

/// Largest step t >= 0 with x + t*dir still in P: minimum over the facets dir crosses
/// (lower bound i when dir_i < 0, the sum facet when sum(dir) > 0), or the sentinel
/// 1e30 if none binds. Precondition: x feasible; a negative t (x numerically outside P)
/// is clamped to 0.
inline double max_feasible_step(const std::vector<double>& x, const std::vector<double>& dir,
                                const std::vector<double>& lb, double budget) {
    const int d = static_cast<int>(x.size());
    double t = 1e30;
    double sum_x = 0.0;
    double sum_dir = 0.0;
    for (int i = 0; i < d; ++i) {
        sum_x += x[i];
        sum_dir += dir[i];
        if (dir[i] < 0.0) {
            const double ti = (lb[i] - x[i]) / dir[i];
            if (ti < t) t = ti;
        }
    }
    if (sum_dir > 0.0) {
        const double ts = (budget - sum_x) / sum_dir;
        if (ts < t) t = ts;
    }
    return t < 0.0 ? 0.0 : t;
}

/// Facets of P active at x within slack eps.
struct Facets {
    std::vector<int> lower;   ///< indices i with x_i - lb_i <= eps
    bool sum_active;          ///< (budget - sum x) <= eps
};

inline Facets active_facets(const std::vector<double>& x, const std::vector<double>& lb,
                            double budget, double eps) {
    Facets f;
    f.sum_active = false;
    const int d = static_cast<int>(x.size());
    double sum_x = 0.0;
    for (int i = 0; i < d; ++i) {
        sum_x += x[i];
        if (x[i] - lb[i] <= eps) f.lower.push_back(i);
    }
    f.sum_active = (budget - sum_x) <= eps;
    return f;
}

/// Reduce the quadratic model (Hessian H, gradient g) onto the subspace tangent to the
/// active facets.
///
/// Active lower-bound facet i: freeze coordinate i - row i and column i of H become e_i,
/// g_i = 0; the unit diagonal keeps the frozen row nonsingular.
/// Active sum facet: project out its normal u = (1,..,1)/sqrt(d), Q = u u^T = (1/d) 11^T,
///     g <- (I - Q) g,   H <- (I - Q) H (I - Q),
/// carried out as subtracting the mean of g, then each column mean and each row mean of H.
inline void facet_reduce(std::vector<std::vector<double>>& H, std::vector<double>& g,
                         const Facets& f) {
    const int d = static_cast<int>(g.size());
    for (int i : f.lower) {
        for (int k = 0; k < d; ++k) {
            H[i][k] = 0.0;
            H[k][i] = 0.0;
        }
        H[i][i] = 1.0;
        g[i] = 0.0;
    }
    if (f.sum_active && d > 0) {
        const double inv_d = 1.0 / static_cast<double>(d);

        double gmean = 0.0;
        for (int i = 0; i < d; ++i) gmean += g[i];
        gmean *= inv_d;
        for (int i = 0; i < d; ++i) g[i] -= gmean;

        std::vector<double> colmean(d, 0.0);
        for (int k = 0; k < d; ++k) {
            double s = 0.0;
            for (int i = 0; i < d; ++i) s += H[i][k];
            colmean[k] = s * inv_d;
        }
        for (int i = 0; i < d; ++i)
            for (int k = 0; k < d; ++k) H[i][k] -= colmean[k];

        std::vector<double> rowmean(d, 0.0);
        for (int i = 0; i < d; ++i) {
            double s = 0.0;
            for (int k = 0; k < d; ++k) s += H[i][k];
            rowmean[i] = s * inv_d;
        }
        for (int i = 0; i < d; ++i)
            for (int k = 0; k < d; ++k) H[i][k] -= rowmean[i];
    }
}

/// The `width` vertices of the 2-electron simplex in FULL occupation space (each of length
/// `width`, not the d free vars): vertex k has n_k = 2 - (width-1)*eps and n_j = eps for
/// j != k, so sum n = 2 exactly.
inline std::vector<std::vector<double>> simplex_vertices(int width, double eps) {
    std::vector<std::vector<double>> verts(width, std::vector<double>(width, eps));
    for (int k = 0; k < width; ++k)
        verts[k][k] = 2.0 - static_cast<double>(width - 1) * eps;
    return verts;
}

/// Centroid of the 2-electron simplex in FULL occupation space (length `width`, not the
/// d free vars): n_i = 2/width, so sum n = 2.
inline std::vector<double> simplex_centroid(int width) {
    return std::vector<double>(width, 2.0 / static_cast<double>(width));
}

}  // namespace simplex
}  // namespace reks
}  // namespace psi

#endif  // REKS_SIMPLEX_H
