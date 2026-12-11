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

#ifndef REKS_INTERP_H
#define REKS_INTERP_H

/// FON interpolant f(x) of REKS and its first and second derivatives.

#include <cmath>

namespace psi {
namespace reks {

/// f(x) = x^e(x), e = 1 - c (x + delta), c = 1/(2(1+delta)), x = n_p*n_q in [0,1].
/// f = 0 for x <= 0, f = 1 for x >= 1.
inline double f_interp(double x, double delta) {
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return 1.0;

    const double c = 0.5 / (1.0 + delta);
    const double exponent = 1.0 - c * (x + delta);

    return std::pow(x, exponent);
}

/// Value and first two derivatives of f_interp at one point.
struct FJet { double f, d1, d2; };

/// f = f_interp(x), d1 = f'(x) = f t1, d2 = f''(x) = f (t1^2 + t2) on (0,1] with
/// t1 = e/x - c ln x, t2 = -e/x^2 - 2c/x; d1 = d2 = 0 for x <= 1e-14 and x > 1.
/// f'(1) = 1/2 (left derivative): the pair window x = n(2-n) peaks at x = 1 for n = 1.
inline FJet f_interp_jet(double x, double delta) {
    if (x > 1.0) return {1.0, 0.0, 0.0};
    if (x <= 1e-14) return {f_interp(x, delta), 0.0, 0.0};

    const double c = 0.5 / (1.0 + delta);
    const double exponent = 1.0 - c * (x + delta);
    const double f = std::pow(x, exponent);
    const double log_x = std::log(x);

    const double term1 = exponent / x - c * log_x;
    const double term2 = -exponent / (x * x) - 2.0 * c / x;

    return {f, f * term1, f * (term1 * term1 + term2)};
}

}  // namespace reks
}  // namespace psi

#endif  // REKS_INTERP_H
