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

#ifndef REKS_OBJECTIVES_H
#define REKS_OBJECTIVES_H

#include "reks_report_level.h"
#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_fon_solver.h"

#include <memory>
#include <vector>

namespace psi {
namespace reks {

/// CI-based FON initialization of generation 0 over run sector s's microstates, a GVB-PP CI
/// over the geminals of the gen-0 FON cells sa_cassette.geminals_active(s, 0).
/// Returns the free occupations n_0..n_{w-2} of every gen-0 FON cell of `cells` in that
/// order, each cell at its geminal's result (hole occupations h for a hole geminal),
/// sum (w - 1) entries, each in [eps, 2-eps]; a geminal with weak couplings is localized
/// on its reference slot (pair occupation 2 - (w_g-1) eps).
/// Diradical (all geminals weak), unresolved closed-shell GVB structure and a failed
/// eigensolve return the equal occupancy 2 / w_g.
/// narrate = false suppresses report output.
std::vector<double> fon_init_from_ci(int s,
                                     const std::vector<int>&      cells,
                                     const studio::Cassette&      sa_cassette,
                                     const std::vector<double>& E_L,
                                     int iteration, bool narrate = true);

/// Multi-dim FON objective for run sector s, generation gen (n=0, m=1, u=2, ...), over the
/// FON cells `cells` (SA cells of generation gen; all of geminals_active(s, gen) or the
/// cells of one SA family). A cell of width w carries w - 1 free occupations, the last fixed
/// by sum_j n[j] = 2, so ndim = sum over the cells of (w - 1). The trial vector is read in
/// that order -- the free occupations of cells[0], then the next cell's -- and each cell's
/// dependent occupation is written from its own free ones into snap->layers[gen][c]. The
/// energy is sector s's partial SA energy; snap must carry sector s's own FON state. Its
/// out-parameter B bounds its rounding for occupations >= margin
/// (Cassette::weight_rounding_depth).
/// Precondition: sa_cassette, E_L must outlive the returned objective (captured
/// by reference); snap must outlive it (shared).
FONObjective
build_geminal_objective(int                                s,
                        int                                gen,
                        std::vector<int>                   cells,
                        const studio::Cassette&              sa_cassette,
                        std::shared_ptr<studio::FONSnapshot> snap,
                        const std::vector<double>&         E_L,
                        double                             margin);

}  // namespace reks
}  // namespace psi

#endif  // REKS_OBJECTIVES_H
