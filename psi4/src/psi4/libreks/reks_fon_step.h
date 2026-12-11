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

#ifndef REKS_FON_STEP_H
#define REKS_FON_STEP_H

#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_fon_solver.h"
#include "reks_reel.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/vector.h"

#include <array>
#include <limits>
#include <string>
#include <vector>

namespace psi {
namespace reks {

/// FON box of the FON cells `cells` of generation gen as projection blocks, one per cell over its
/// width - 1 free occupations from `offset` on: x_i >= lo, sum_i x_i <= budget (so the dependent
/// occupation 2 - sum_i x_i >= 2 - budget).
inline std::vector<FonBlockSpec> fon_block_specs(const studio::FonFamilies& fam, int gen,
                                                 const std::vector<int>& cells, double lo, double budget,
                                                 int offset = 0) {
    std::vector<FonBlockSpec> specs;
    for (int c : cells) {
        const int wf = fam.width(gen, c) - 1;
        specs.push_back({offset, wf, budget, std::vector<double>(wf, lo)});
        offset += wf;
    }
    return specs;
}

/// fon_block_specs over the active FON cells of block (sector s, generation gen).
inline std::vector<FonBlockSpec> fon_block_specs(const studio::Cassette& cass, int s, int gen, double lo,
                                                 double budget, int offset = 0) {
    return fon_block_specs(cass.fon_families(s), gen, cass.geminals_active(s, gen), lo, budget, offset);
}

/// Root signs s[0..kMaxGemOrb-1] of one geminal (GeminalFON::s).
using RootSigns = std::array<double, studio::kMaxGemOrb>;

/// Anchor slot of a geminal of width w: electron 0, hole w - 1. Its root sign is +1 in every
/// pattern (the catalog default there), so a pattern is fixed by the w - 1 other signs.
inline int root_sign_anchor(int w, bool hole) { return hole ? w - 1 : 0; }

/// Pattern code of the root signs s[0..w-1]: bit j set <-> the j-th non-anchor slot (slot order)
/// has s = -1. Codes run over [0, 2^(w-1)).
inline unsigned root_sign_code(const RootSigns& s, int w, bool hole) {
    const int a = root_sign_anchor(w, hole);
    unsigned code = 0;
    for (int p = 0, j = 0; p < w; ++p) {
        if (p == a) continue;
        if (s[p] < 0.0) code |= 1u << j;
        ++j;
    }
    return code;
}

/// Writes the root signs of pattern code into s[0..w-1] (inverse of root_sign_code).
inline void set_root_sign_code(RootSigns& s, int w, bool hole, unsigned code) {
    const int a = root_sign_anchor(w, hole);
    for (int p = 0, j = 0; p < w; ++p) {
        if (p == a) {
            s[p] = 1.0;
            continue;
        }
        s[p] = (code >> j & 1u) ? -1.0 : 1.0;
        ++j;
    }
}

/// "+-.." of the root signs s[0..w-1].
inline std::string root_sign_string(const RootSigns& s, int w) {
    std::string out;
    for (int p = 0; p < w; ++p) out += s[p] < 0.0 ? '-' : '+';
    return out;
}

/// s[0..w-1] <- s[anchor] s[0..w-1]: the representative with s[anchor] = +1. The weights read the
/// signs of one geminal only through products s_p s_q, so E is unchanged.
inline void anchor_root_signs(RootSigns& s, int w, bool hole) {
    const double t = s[root_sign_anchor(w, hole)];
    for (int p = 0; p < w; ++p) s[p] *= t;
}

/// Inputs of one FonStep::relax / FonStep::choose_root_signs call; the references are valid for that
/// call only.
struct FonStepContext {
    int iteration;
    const std::vector<int>& active;                        ///< active MO indices (absolute, 0-based)
    const studio::Cassette& sa_cassette;
    studio::Reel& reel;                                    ///< E_L read; fon_state written
    const std::array<double, studio::kMaxGen>& fon_lower;  ///< REKS_<G>_FON per generation, < 0 = unset
    SharedMatrix Ca;                                       ///< MO coefficients; geminal columns permuted in place
    bool swapped = false;                                  ///< OUT: any geminal column permutation
    bool pattern_changed = false;                          ///< OUT: any root sign pattern changed
};

/// FON relaxation over the free FON DOFs of each (sector, generation, SA family) block: the FON
/// cells one SA family reads in that generation (sum_c (width_c - 1); the dependent n[width-1] =
/// 2 - sum is not a DOF). The sector's SA energy is a sum over families with disjoint cells, so
/// the blocks of one (sector, generation) are independent. First call: per-sector gen-0
/// multi-start NR over {(1,...,1), CI-init, per-cell simplex vertices when any width > 2}, keeping
/// the lowest-E_SA interior candidate (lowest overall when none is interior). Later calls: joint
/// NR of each block from the current FON snapshot.
///
/// Root sign pattern of every geminal of width K >= 3 in a block: after the solve at the current
/// pattern, every other pattern of each such geminal (2^(K-1) - 1, anchor fixed) is solved from x0
/// (the block's FON on entry) and the start set above; an unconverged solve is no candidate. The key
/// of a block minimum is (b, E), b = 1 for a boundary result at the first call and 0 otherwise; a
/// pattern replaces the kept one when its key is lexicographically lower, at equal b by more than the
/// sum of the two minima's energy_error bounds (lower_beyond_noise). Coordinate sweeps over the wide geminals repeat until a sweep
/// changes no pattern; the block continues from the winner's (s, n). A sweep that ends at the entry
/// pattern keeps the step's own minimum. Generations >= 1 are not solved at the first call and get
/// no choice there.
///
/// Each relax call ends with a relabel of every active gen-0 geminal wider than 2 to descending SA
/// occupation, Ca columns together with their occupations and root signs (all sectors and
/// generations), the signs then anchored (anchor_root_signs). A width-2 geminal keeps its orbital
/// slots, also at n = 1.
class FonStep {
   public:
    /// Micro-solver settings and the boundary skin of the gen-0 multi-start scan.
    void configure(const MicroSolverConfig& cfg, double boundary_skin);

    /// One relaxation of the FON snapshot from the computed microstate energies; false when those
    /// energies are not computed yet (nothing changed).
    bool relax(FonStepContext& ctx);

    /// Root sign choice of relax() without its FON step, for a solver that moves the FONs itself
    /// (TRAH): the current pattern is solved for the comparison only, and (s, n) of a block is
    /// written only when its pattern changes. Its first call is the seed (generation 0 only, key b
    /// active). False when the microstate energies are not computed yet.
    bool choose_root_signs(FonStepContext& ctx);

    /// Marks the FON as seeded (relaxed outside relax(), e.g. a TRAH step): the next relax() skips the
    /// multi-start and runs the joint NR from the current FON.
    void mark_seeded() { initialized_ = true; }

    /// True once the gen-0 seed has run (or mark_seeded was called).
    bool seeded() const { return initialized_; }

   private:
    /// Minimum of one (sector, generation) block objective at one root sign pattern; key (b, E).
    struct BlockMinimum {
        std::vector<double> fon;
        double E = std::numeric_limits<double>::infinity();
        int b = 0;
        double energy_error = 0.0;  ///< rounding bound B of FONObjective::energy at fon
        int start = -1;       ///< index of the start it came from
        int nr_iterations = 0;
        bool found() const { return !fon.empty(); }
    };

    /// Micro-solver settings of block (sec, gen, cells): first call (seed) or later call.
    MicroSolverConfig block_config(const FonStepContext& ctx, int sec, int gen, const std::vector<int>& cells,
                                   bool seed) const;

    /// Start set of block (sec, gen, cells): all-1.0, the CI seed (fon_init_from_ci at ctx.reel.E_L,
    /// generation 0 only) when it differs from all-1.0, and the per-cell simplex vertices when
    /// any cell is wider than 2.
    std::vector<std::vector<double>> seed_starts(const FonStepContext& ctx, int sec, int gen,
                                                 const std::vector<int>& cells) const;

    /// Solves obj from every start. seed: rank by the key (b, E), the interior minimum before a boundary
    /// one; otherwise each result snaps to a bound it crossed from x0 and the lowest E wins (b = 0).
    /// require_converged drops unconverged solves; narrate prints every start.
    BlockMinimum minimize_block(const FonStepContext& ctx, const FONObjective& obj,
                                const std::vector<std::vector<double>>& starts, const MicroSolverConfig& cfg,
                                bool seed, const std::vector<double>& x0, bool require_converged,
                                bool narrate) const;

    /// Pattern sweep of block (sec, gen, cells) from the kept minimum win (see the class comment). Writes
    /// the winning signs into ctx.reel and the winner into win; true when the final pattern differs from
    /// the entry one (otherwise win is left as passed in). Prints the [ROOT-SIGN] rows.
    bool choose_block_pattern(FonStepContext& ctx, int sec, int gen, const std::vector<int>& cells, bool seed,
                              const std::vector<double>& x0, const MicroSolverConfig& cfg,
                              const std::vector<std::vector<double>>& starts, BlockMinimum& win);

    bool initialized_ = false;
    /// choose_root_signs has run its seed call.
    bool choice_seeded_ = false;
    bool legend_printed_ = false;

    /// Settings shared by both relax() micro-solves; the block-local override is the
    /// per-generation lower bound.
    MicroSolverConfig cfg_;
    /// Distance from a FON bound inside which the gen-0 multi-start scan calls a minimum
    /// boundary-trapped and prefers the interior one.
    double boundary_skin_ = 0.05;
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_FON_STEP_H
