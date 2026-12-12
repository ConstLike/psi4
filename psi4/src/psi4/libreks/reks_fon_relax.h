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

#ifndef REKS_FON_RELAX_H
#define REKS_FON_RELAX_H

#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_report_level.h"

#include <array>
#include <map>
#include <vector>

namespace psi {
namespace reks {
namespace fon_relax {

/// Convergence record of one generation's relaxation: family groups and FON cells
/// relaxed (ascending), outer Gauss-Seidel sweeps run, the last sweep's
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

/// FON cells held fixed while an SI cassette relaxes, one list per FON
/// generation.
using FrozenGeminals = std::array<std::vector<int>, studio::kMaxGen>;

/// The frozen set of run sector s: the SA-converged FON cells of sector s, the cells of
/// the families of its SA configs (none when the SA pool has no configs there). Every run
/// sector owns its FON snapshot, so a cell SA-active only in another sector is relaxed in
/// sector s. The post-SCF relaxation and the gradient deck's relax variables both use this set.
FrozenGeminals sector_frozen(const studio::Cassette& sa_cassette, int s);

/// Relax variable attribution of one SI cassette against a frozen set: for every family of
/// the cassette's configs, groups[gen] maps the family root K (inside or outside the pool) to
/// the family's generation-gen FON cells not in frozen[gen], relaxed against the root's
/// diagonal energy. A family with SA members is frozen whole. Single source of the
/// relax-variable set.
std::array<std::map<int, std::vector<int>>, studio::kMaxGen>
relax_groups(const studio::Cassette&    si_cassette,
             const studio::FonFamilies& families,
             const FrozenGeminals&      frozen);

/// State-specific FON relaxation for one si_cassette (all its configs in run
/// sector sa_sector, fons_initial carrying the sector's FON families). Every family
/// of the cassette's configs without SA members takes the FONs of the box-constrained
/// local minimum of its root's diagonal energy; the cells of SA families keep their
/// SA-converged FON (re-relaxing destroys the SA minimum). An unconverged relaxation returns
/// its lowest-energy FONs; convergence[gen] holds its last change and residual.
/// sa_sector: run sector ordinal whose SA active set is frozen.
/// E_L: per-microstate energy vector, global-L indexed.
/// margin: FON box of the relaxation, m = REKS_FON_MIN in (0, 1):
///   pair geminal : n_a in [m, 2 - m], n_b = 2 - n_a
///   wide geminal : each free occupation >= m; their sum, the dependent one
///                  included, <= 2 - m
Result optimize(const studio::Cassette&      si_cassette,
                           const studio::Cassette&      sa_cassette,
                           int                        sa_sector,
                           const studio::FONSnapshot&   fons_initial,
                           const std::vector<double>& E_L,
                           double                     margin);

}  // namespace fon_relax
}  // namespace reks
}  // namespace psi

#endif  // REKS_FON_RELAX_H
