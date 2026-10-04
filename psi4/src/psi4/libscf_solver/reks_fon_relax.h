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

#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_report_level.h"

#include <array>
#include <map>
#include <vector>

namespace psi {
namespace reks {
namespace fon_relax {

/// The FON box a relaxation moves a geminal's occupations in. Upper bound
/// inside 2.0: the scheme>0 C_K weight has a df_interp singularity at
/// occupancy 2.0 (dC/d2C undefined there); the gap (1e-8) is below the
/// outer Gauss-Seidel tolerance. A pair geminal's occupation n_a runs in
/// [kPairFloor, kUpperBound] (n_b = 2 - n_a); a wide geminal's free
/// occupations each sit above kSimplexFloor with kUpperBound as the budget on
/// their sum, so every occupation, the dependent one included, stays off the
/// singularity.
constexpr double kUpperBound   = 2.0 - 1e-8;
constexpr double kPairFloor    = 1.0;
constexpr double kSimplexFloor = 1e-8;

/// Convergence record of one generation's relaxation: primary-K groups and geminals
/// relaxed (their slots, ascending), outer Gauss-Seidel sweeps run, the last sweep's
/// max |x_new - x_old| with its stopping threshold, and the largest KKT residual of that
/// sweep's group solves.
struct SideConvergence {
    int n_groups = 0;
    int n_geminals = 0;
    std::vector<int> geminals;
    int sweeps = 0;
    double max_delta = 0.0;
    double tol = 0.0;
    double max_residual = 0.0;
};

/// Per-SI-cassette FON output.
/// layers[gen] is the relaxed FON vector of generation gen (n, m, u, ...);
/// convergence[gen] its record (n_groups = 0: nothing relaxed in that generation).
struct Result {
    std::array<std::vector<studio::GeminalFON>, studio::kMaxGen> layers;
    std::array<SideConvergence, studio::kMaxGen> convergence;
};

/// Geminal slots held fixed while an SI cassette relaxes, one list per FON
/// generation. The caller names them, because the two callers freeze different
/// sets: an SI relaxation moves one run sector's FON state and freezes that
/// sector's SA-converged geminals, while the gradient deck's relax variables must
/// be the exact complement of its SA variables, which span the whole SCF pool.
/// Passing the wrong one double-counts a geminal that is SA-active in another
/// sector: it lands in both variable sets.
using FrozenGeminals = std::array<std::vector<int>, studio::kMaxGen>;

/// Relax variable attribution of one SI cassette against a frozen set:
/// groups[gen] maps a primary config K (min-index reader of the geminal,
/// invariant under pool reordering) to the generation-gen geminal slots relaxed
/// against its diagonal (SI.active \ frozen[gen]). Single source of the
/// relax-variable set.
std::array<std::map<int, std::vector<int>>, studio::kMaxGen>
relax_groups(const studio::Cassette& si_cassette,
             const FrozenGeminals&   frozen);

/// State-specific FON relaxation for one si_cassette (all its configs in run
/// sector sa_sector). Relaxes every geminal this SI cassette adds on top of the
/// SCF pool for that sector (SI.active \ SA.geminals_active[sa_sector]) to a
/// box-constrained local energy minimum; geminals in that sector's SA active
/// set keep their SA-converged FON (re-relaxing destroys the SA minimum).
/// sa_sector: run sector ordinal whose SA active set is frozen.
/// E_L: per-microstate energy vector, global-L indexed.
Result optimize(const studio::Cassette&      si_cassette,
                           const studio::Cassette&      sa_cassette,
                           int                        sa_sector,
                           const studio::FONSnapshot&   fons_initial,
                           const std::vector<double>& E_L);

}  // namespace fon_relax
}  // namespace reks
}  // namespace psi
