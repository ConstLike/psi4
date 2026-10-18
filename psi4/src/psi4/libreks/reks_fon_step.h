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
#include "reks_fon_solver.h"
#include "reks_reel.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/vector.h"

#include <array>
#include <vector>

namespace psi {
namespace reks {

/// FON box of the geminals `gems` as projection blocks, one per geminal over its width - 1 free
/// occupations from `offset` on: x_i >= lo, sum_i x_i <= budget (so the dependent occupation
/// 2 - sum_i x_i >= 2 - budget).
inline std::vector<FonBlockSpec> fon_block_specs(const studio::Cassette& cass, const std::vector<int>& gems,
                                                 double lo, double budget, int offset = 0) {
    std::vector<FonBlockSpec> specs;
    for (int g : gems) {
        const int wf = cass.geminal_width(g) - 1;
        specs.push_back({offset, wf, budget, std::vector<double>(wf, lo)});
        offset += wf;
    }
    return specs;
}

/// fon_block_specs over the active geminals of block (sector s, generation gen).
inline std::vector<FonBlockSpec> fon_block_specs(const studio::Cassette& cass, int s, int gen, double lo,
                                                 double budget, int offset = 0) {
    return fon_block_specs(cass, cass.geminals_active(s, gen), lo, budget, offset);
}

/// Inputs of one FonStep::relax call; the references are valid for that call only.
struct FonStepContext {
    int iteration;
    const std::vector<int>& active;                        ///< active MO indices (absolute, 0-based)
    const studio::Cassette& sa_cassette;
    studio::Reel& reel;                                    ///< E_L read; fon_state written
    const std::array<double, studio::kMaxGen>& fon_lower;  ///< REKS_<G>_FON per generation, < 0 = unset
    SharedMatrix Ca;                                       ///< MO coefficients; geminal columns permuted in place
    bool swapped = false;                                  ///< OUT: any geminal column permutation
};

/// FON relaxation over each (sector, generation) block's free FON DOFs (sum_g (width_g - 1); the
/// dependent n[width-1] = 2 - sum is not a DOF). First call: per-sector multi-start NR over
/// {(1,...,1), CI-init, per-geminal simplex vertices when any width > 2}, keeping the lowest-E_SA
/// interior candidate (lowest overall when none is interior). Later calls: per-(sector, generation)
/// joint NR from the current FON snapshot. Each call ends with a relabel of every active gen-0
/// geminal wider than 2 to descending SA occupation, Ca columns together with their occupations (all
/// sectors and generations). A width-2 geminal keeps its orbital slots, also at n = 1.
class FonStep {
   public:
    /// Micro-solver settings and the boundary skin of the gen-0 multi-start scan.
    void configure(const MicroSolverConfig& cfg, double boundary_skin);

    /// One relaxation of the FON snapshot from the computed microstate energies; false when those
    /// energies are not computed yet (nothing changed).
    bool relax(FonStepContext& ctx);

    /// Marks the FON as seeded (relaxed outside relax(), e.g. a TRAH step): the next relax() skips the
    /// multi-start and runs the joint NR from the current FON.
    void mark_seeded() { initialized_ = true; }

   private:
    bool initialized_ = false;

    /// Settings shared by both relax() micro-solves; block-local overrides are the
    /// per-generation lower bound and the history switch.
    MicroSolverConfig cfg_;
    /// Distance from a FON bound inside which the gen-0 multi-start scan calls a minimum
    /// boundary-trapped and prefers the interior one.
    double boundary_skin_ = 0.05;
};

}  // namespace reks
}  // namespace psi
