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

/// The `width` vertices of the 2-electron simplex in FULL occupation space (each of length
/// `width`, not the d free vars): vertex k has n_k = 2 - (width-1)*eps and n_j = eps for
/// j != k, so sum n = 2 exactly.
inline std::vector<std::vector<double>> simplex_vertices(int width, double eps) {
    std::vector<std::vector<double>> verts(width, std::vector<double>(width, eps));
    for (int k = 0; k < width; ++k)
        verts[k][k] = 2.0 - static_cast<double>(width - 1) * eps;
    return verts;
}

/// Vertex inset eps from the simplex corners; the C_K interpolant's curvature diverges as
/// (2 - n)^-3/2 at n = 2.
constexpr double kSeedInset = 0.01;

/// Multistart seeds over several geminals: the cartesian product of each geminal's
/// simplex_vertices(w_g, eps), free occupations n_0..n_{w_g-2} only. prod_g w_g vectors of
/// length sum_g (w_g - 1); the first geminal varies slowest, vertex k = 0 first.
inline std::vector<std::vector<double>> simplex_vertex_product(const std::vector<int>& widths, double eps) {
    std::vector<std::vector<double>> seeds{std::vector<double>{}};
    for (int w : widths) {
        const auto verts = simplex_vertices(w, eps);
        std::vector<std::vector<double>> expanded;
        expanded.reserve(seeds.size() * verts.size());
        for (const auto& prefix : seeds)
            for (const auto& vert : verts) {
                std::vector<double> s = prefix;
                s.insert(s.end(), vert.begin(), vert.end() - 1);
                expanded.push_back(std::move(s));
            }
        seeds = std::move(expanded);
    }
    return seeds;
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
