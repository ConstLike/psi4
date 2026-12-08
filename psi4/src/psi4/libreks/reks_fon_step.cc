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

#include "reks_fon_step.h"

#include "reks_gradient_engine.h"
#include "reks_math.h"
#include "reks_objectives.h"
#include "reks_report.h"
#include "reks_report_level.h"
#include "reks_simplex.h"
#include "psi4/libpsi4util/PsiOutStream.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace psi {
namespace reks {

using report::reports;

namespace {

// Apply perm to the occupations and root signs of every run sector's and generation's geminal
// sharing g0's orbital span, leaving the Ca columns alone, then anchor the signs. perm indexes
// geminal_orbital_span(g0) positions: new slot k takes old slot perm[k].
void permute_geminal_fons(FonStepContext& ctx, int g0, const std::vector<int>& perm) {
    // The catalog weights are a symmetric function of the signed amplitudes a_p = s_p sqrt(n_p)
    // (per-pair s_p s_q f(n_p n_q)), and orbital labels are shared across generations:
    // co-permuting (n, s) of every generation on this span leaves E_SA and its gradient
    // invariant, and so does the anchor product. The shared span identifies the co-permuted
    // geminals, and the columns they name belong to every run sector alike, so all sectors follow.
    const auto& cass = ctx.sa_cassette;
    const auto& span = cass.geminal_orbital_span(g0);
    const int w = span.size();
    const int n_gen = cass.n_generations();
    for (int sec = 0; sec < cass.n_sectors(); ++sec)
        for (int gen = 0; gen < n_gen; ++gen)
            for (int c : cass.geminals_active(sec, gen)) {
                const int gg = cass.fon_families(sec).slot(gen, c);
                const auto gs = cass.geminal_orbital_span(gg);
                if (gs.size() != w || !std::is_permutation(gs.begin(), gs.end(), span.begin())) continue;
                auto& cell = ctx.reel.fon_state[sec].layers[gen][c];
                apply_perm(cell.n.data(), perm, w);
                apply_perm(cell.s.data(), perm, w);
                anchor_root_signs(cell.s, w, cass.is_hole(gg));
                if (gen >= 1 && reports(4))
                    outfile->Printf(
                        "  [GVB-FON] iter=%d %s-geminal %d occupations synced with geminal %d relabel\n",
                        ctx.iteration, studio::fon_channel_name(gen, sec).c_str(), gg, g0);
            }
}

// Relabel the orbitals of geminal g0 (any width w) by perm: new orbital k = old orbital perm[k]
// of its span, for the Ca columns and the (n, s) of every generation's geminal on that span.
// The energy is invariant.
void relabel_geminal(FonStepContext& ctx, int g0, const std::vector<int>& perm) {
    const auto& span = ctx.sa_cassette.geminal_orbital_span(g0);
    const int w = span.size();
    const int nso = ctx.Ca->rowdim();
    double** C = ctx.Ca->pointer();
    std::vector<int> mo(w);
    for (int k = 0; k < w; ++k) mo[k] = ctx.active[span[k]];
    std::vector<double> tmp(w);
    for (int row = 0; row < nso; ++row) {
        for (int k = 0; k < w; ++k) tmp[k] = C[row][mo[perm[k]]];
        for (int k = 0; k < w; ++k) C[row][mo[k]] = tmp[k];
    }
    permute_geminal_fons(ctx, g0, perm);
}

// Relabel each active gen-0 geminal wider than 2 to descending SA occupation (relabel_geminal),
// only where the order changes; the FON variable of a hole geminal is h = 2 - n, so its slots
// sort by ascending h. A width-2 geminal keeps its slots: the SI configurations are defined on
// the slots.
void relabel_descending(FonStepContext& ctx, const char* what) {
    const auto& cass = ctx.sa_cassette;
    const auto& fons = ctx.reel.fon_state[cass.sector()];
    for (int g : cass.geminals_active_gen(0)) {
        const int w = cass.geminal_width(g);
        if (w == 2) continue;
        const auto perm = descending_perm(fons.layers[0][g].n.data(), w, cass.is_hole(g));
        if (std::is_sorted(perm.begin(), perm.end())) continue;
        if (reports(4))
            outfile->Printf("  [GVB-FON] iter=%d %s geminal %d (descending occupation)\n", ctx.iteration, what, g);
        relabel_geminal(ctx, g, perm);
        ctx.swapped = true;
    }
}

// True when any of the family cells `cells` of generation gen is wider than 2.
bool any_wide(const studio::FonFamilies& fam, int gen, const std::vector<int>& cells) {
    for (int c : cells)
        if (fam.width(gen, c) > 2) return true;
    return false;
}

}  // namespace

void FonStep::configure(const MicroSolverConfig& cfg, double boundary_skin) {
    cfg_ = cfg;
    boundary_skin_ = boundary_skin;
}

bool FonStep::relax(FonStepContext& ctx) {
    const auto& cass = ctx.sa_cassette;
    auto& reel = ctx.reel;
    const int iteration = ctx.iteration;

    // A computed microstate energy carries E_nuc: a near-zero first-active-microstate
    // energy means the microstate energies have not been computed yet.
    const auto& sa_micro = cass.microstates();
    if (sa_micro.empty() || std::abs(reel.E_L[sa_micro.front()]) < constants::ENERGY_THRESHOLD) return false;

    const int n_sec = cass.n_sectors();
    const int n_gen = cass.n_generations();
    const int P = static_cast<int>(cass.geminals_active_gen(0).size());

    if (!initialized_) {
        // SA pool with no active n-geminals (OSS-only, extra-determinant-only,
        // DOSS_SPS-only): no n-FON to seed. A zero-dimension FONMicroSolver would
        // call LAPACK DSYEV with N=0.
        if (P == 0) {
            initialized_ = true;
            return true;
        }

        // Per-sector gen-0 seed: multi-start over seed_starts, preferring the interior
        // minimum over a boundary basin (boundary basins are typically wrong-character traps
        // before the orbitals adapt), then the root sign choice.
        for (int sec = 0; sec < n_sec; ++sec) {
            const studio::FonFamilies& fam = cass.fon_families(sec);
            if (reports(4) && n_sec > 1)
                outfile->Printf("  [GVB-FON] iter=%d sector %d init\n", iteration, sec);
            for (const std::vector<int>& cells : fam.by_family(0, cass.geminals_active(sec, 0))) {
                const int n_dof_s = n_free_fon_dofs(fam, 0, cells);

                const std::vector<double> x0 = fon_vector(reel, cass, sec, 0, cells);
                auto snap = std::make_shared<studio::FONSnapshot>(reel.fon_state[sec]);
                auto obj  = build_geminal_objective(sec, 0, cells, cass, snap, reel.E_L, cfg_.lower_bound);
                const MicroSolverConfig init_blk_cfg = block_config(ctx, sec, 0, cells, /*seed=*/true);

                auto starts = seed_starts(ctx, sec, 0, cells);

                BlockMinimum win = minimize_block(ctx, obj, starts, init_blk_cfg, /*seed=*/true, x0,
                                                  /*require_converged=*/false, reports(4));
                if (reports(4) && starts.size() > 1) {
                    outfile->Printf("  [GVB-FON] iter=%d multi-start picked branch %d (E=%.10f, %s)\n",
                                    iteration, win.start, win.E,
                                    win.b ? "no interior found, using best E" : "interior preferred");
                }

                if (any_wide(fam, 0, cells)) {
                    starts.insert(starts.begin(), x0);
                    if (choose_block_pattern(ctx, sec, 0, cells, /*seed=*/true, x0, init_blk_cfg, starts, win))
                        ctx.pattern_changed = true;
                }

                write_free_fons(reel.fon_state[sec].layers[0], fam, 0, cells, win.fon);
                if (reports(4)) {
                    outfile->Printf("  [GVB-FON] iter=%d init: FON=(", iteration);
                    for (int p = 0; p < n_dof_s; ++p)
                        outfile->Printf("%.6f%s", win.fon[p], p + 1 < n_dof_s ? "," : "");
                    outfile->Printf(")\n");
                }
            }
        }

        relabel_descending(ctx, "seed relabel");

        initialized_ = true;
        return true;
    }

    // Per-(sector, generation, SA family) joint Newton-Raphson over the block's FONs, including
    // the within-block off-diagonal FON-FON Hessian (compute_mixed_weight_derivs). The FON-FON
    // Hessian is block-diagonal across (sector, generation, family) and a config's weight
    // depends only on its own family's FONs, so each block solves against its sector's
    // snapshot with the other blocks fixed; the loop order is irrelevant.
    for (int sec = 0; sec < n_sec; ++sec) {
        if (reports(4) && n_sec > 1)
            outfile->Printf("  [GVB-FON] iter=%d sector %d\n", iteration, sec);
        const studio::FonFamilies& fam = cass.fon_families(sec);
        for (int gen = 0; gen < n_gen; ++gen)
          for (const std::vector<int>& cells : fam.by_family(gen, cass.geminals_active(sec, gen))) {
            const int n_dof_gen = n_free_fon_dofs(fam, gen, cells);

            const std::vector<double> x0 = fon_vector(reel, cass, sec, gen, cells);
            auto snap = std::make_shared<studio::FONSnapshot>(reel.fon_state[sec]);
            auto obj  = build_geminal_objective(sec, gen, cells, cass, snap, reel.E_L, cfg_.lower_bound);
            const MicroSolverConfig cfg = block_config(ctx, sec, gen, cells, /*seed=*/false);

            BlockMinimum win = minimize_block(ctx, obj, {x0}, cfg, /*seed=*/false, x0,
                                              /*require_converged=*/false, false);

            if (any_wide(fam, gen, cells)) {
                auto starts = seed_starts(ctx, sec, gen, cells);
                starts.insert(starts.begin(), x0);
                if (choose_block_pattern(ctx, sec, gen, cells, /*seed=*/false, x0, cfg, starts, win))
                    ctx.pattern_changed = true;
            }

            write_free_fons(reel.fon_state[sec].layers[gen], fam, gen, cells, win.fon);

            if (reports(4)) {
                const std::string chan = studio::fon_channel_name(gen, sec);
                outfile->Printf("  [GVB-FON] iter=%d %s-NR_iters=%d %s-FON=(",
                                iteration, chan.c_str(), win.nr_iterations, chan.c_str());
                for (int k = 0; k < n_dof_gen; ++k)
                    outfile->Printf("%.8f%s", win.fon[k], k + 1 < n_dof_gen ? ", " : "");
                outfile->Printf(") %s-prev=(", chan.c_str());
                for (int k = 0; k < n_dof_gen; ++k)
                    outfile->Printf("%.8f%s", x0[k], k + 1 < n_dof_gen ? ", " : "");
                outfile->Printf(")\n");
            }
        }
    }

    // Relabel only on a rank change, so orbital identities stay stable for DIIS.
    relabel_descending(ctx, "relabel");

    return true;
}

bool FonStep::choose_root_signs(FonStepContext& ctx) {
    const auto& cass = ctx.sa_cassette;
    auto& reel = ctx.reel;

    const auto& sa_micro = cass.microstates();
    if (sa_micro.empty() || std::abs(reel.E_L[sa_micro.front()]) < constants::ENERGY_THRESHOLD) return false;

    const bool seed = !choice_seeded_;
    choice_seeded_ = true;
    const int n_gen = seed ? 1 : cass.n_generations();
    for (int sec = 0; sec < cass.n_sectors(); ++sec) {
        const studio::FonFamilies& fam = cass.fon_families(sec);
        for (int gen = 0; gen < n_gen; ++gen)
            for (const std::vector<int>& cells : fam.by_family(gen, cass.geminals_active(sec, gen))) {
                if (!any_wide(fam, gen, cells)) continue;

                const std::vector<double> x0 = fon_vector(reel, cass, sec, gen, cells);
                auto snap = std::make_shared<studio::FONSnapshot>(reel.fon_state[sec]);
                auto obj  = build_geminal_objective(sec, gen, cells, cass, snap, reel.E_L, cfg_.lower_bound);
                const MicroSolverConfig cfg = block_config(ctx, sec, gen, cells, seed);
                auto starts = seed_starts(ctx, sec, gen, cells);

                BlockMinimum win = seed ? minimize_block(ctx, obj, starts, cfg, true, x0, false, false)
                                        : minimize_block(ctx, obj, {x0}, cfg, false, x0, false, false);
                starts.insert(starts.begin(), x0);
                if (choose_block_pattern(ctx, sec, gen, cells, seed, x0, cfg, starts, win)) {
                    write_free_fons(reel.fon_state[sec].layers[gen], fam, gen, cells, win.fon);
                    ctx.pattern_changed = true;
                }
            }
    }
    return true;
}

MicroSolverConfig FonStep::block_config(const FonStepContext& ctx, int sec, int gen, const std::vector<int>& cells,
                                        bool seed) const {
    MicroSolverConfig cfg = cfg_;
    // seed: box [margin, 2 - margin]; otherwise [fon_lower_bound(REKS_<G>_FON, margin), 2 - margin].
    if (!seed) {
        cfg.lower_bound = fon_lower_bound(ctx.fon_lower[gen], cfg_.lower_bound);
        cfg.collect_history = reports(5);
    }
    cfg.blocks = fon_block_specs(ctx.sa_cassette.fon_families(sec), gen, cells, cfg.lower_bound, cfg.upper_bound);
    return cfg;
}

std::vector<std::vector<double>> FonStep::seed_starts(const FonStepContext& ctx, int sec, int gen,
                                                      const std::vector<int>& cells) const {
    const auto& cass = ctx.sa_cassette;
    const studio::FonFamilies& fam = cass.fon_families(sec);
    const int n_dof = n_free_fon_dofs(fam, gen, cells);
    // Starts: all-ones, the CI-derived FON (gen 0 only, when it differs), then simplex vertices.
    const std::vector<double> fon_ci =
        gen == 0 ? fon_init_from_ci(sec, cells, cass, ctx.reel.E_L, ctx.iteration, /*narrate=*/false)
                 : std::vector<double>{};
    std::vector<std::vector<double>> starts;
    starts.push_back(std::vector<double>(n_dof, 1.0));
    if (static_cast<int>(fon_ci.size()) == n_dof) {
        bool different = false;
        for (int p = 0; p < n_dof; ++p)
            if (std::abs(fon_ci[p] - 1.0) > 1e-6) { different = true; break; }
        if (different) starts.push_back(fon_ci);
    }
    // Simplex-vertex seeds: product over geminals g of the width_g vertices of the 2-electron
    // simplex (free vars n[0..w-2]) -> prod_g width_g starts of length n_dof. Skipped when all
    // widths are 2 (vertices = interval endpoints).
    if (any_wide(fam, gen, cells)) {
        std::vector<int> widths;
        for (int c : cells) widths.push_back(fam.width(gen, c));
        for (auto& s : simplex::simplex_vertex_product(widths, simplex::kSeedInset)) starts.push_back(std::move(s));
    }
    return starts;
}

FonStep::BlockMinimum FonStep::minimize_block(const FonStepContext& ctx, const FONObjective& obj,
                                              const std::vector<std::vector<double>>& starts,
                                              const MicroSolverConfig& cfg, bool seed,
                                              const std::vector<double>& x0, bool require_converged,
                                              bool narrate) const {
    const int n = obj.ndim;
    const double bnd_skin = boundary_skin_;
    // Boundary: a free occupation within bnd_skin of 0 or 2, or the dependent occupation
    // 2 - sum of a wide geminal's free occupations within bnd_skin of 0.
    auto is_boundary = [&](const std::vector<double>& f) {
        for (int p = 0; p < n; ++p)
            if (std::min(f[p], 2.0 - f[p]) <= bnd_skin) return true;
        for (const FonBlockSpec& b : cfg.blocks) {
            if (b.width < 2) continue;
            double sum = 0.0;
            for (int c = 0; c < b.width; ++c) sum += f[b.offset + c];
            if (2.0 - sum <= bnd_skin) return true;
        }
        return false;
    };

    FONMicroSolver solver(n);
    BlockMinimum best_any, best_interior;
    if (!require_converged) best_any.fon = starts[0];
    best_any.b = seed ? 1 : 0;
    for (size_t st = 0; st < starts.size(); ++st) {
        auto res = solver.solve(obj, starts[st], cfg);
        // Non-seed: snap to the boundary only on a fresh crossing from x0 (per free DOF).
        bool snapped = false;
        if (!seed)
            for (int k = 0; k < n; ++k) {
                double& f = res.fon[k];
                const double f_in = f;
                if (f >= cfg.upper_bound && x0[k] < cfg.upper_bound) f = cfg.upper_bound;
                if (f <= cfg.lower_bound && x0[k] > cfg.lower_bound) f = cfg.lower_bound;
                snapped = snapped || f != f_in;
            }
        // Solver energy and its error bound B are reused unless snapping moved fon.
        double B = res.energy_error;
        const double E = snapped ? obj.energy(res.fon, B) : res.energy;
        const bool boundary = seed && is_boundary(res.fon);
        if (narrate) {
            outfile->Printf("  [GVB-FON] iter=%d multi-start %zu: start=(", ctx.iteration, st);
            for (int p = 0; p < n; ++p) outfile->Printf("%.4f%s", starts[st][p], p + 1 < n ? "," : "");
            outfile->Printf(") -> FON=(");
            for (int p = 0; p < n; ++p) outfile->Printf("%.6f%s", res.fon[p], p + 1 < n ? "," : "");
            outfile->Printf(") E=%.10f%s\n", E, boundary ? " [boundary]" : "");
        }
        if (require_converged && !res.converged) continue;
        auto take = [&](BlockMinimum& m) {
            m.fon = res.fon;
            m.E = E;
            m.energy_error = B;
            m.start = static_cast<int>(st);
            m.nr_iterations = res.nr_iterations;
        };
        if (E < best_any.E) take(best_any);
        if (!boundary && E < best_interior.E) take(best_interior);
    }
    return best_interior.found() ? best_interior : best_any;
}

bool FonStep::choose_block_pattern(FonStepContext& ctx, int sec, int gen, const std::vector<int>& cells, bool seed,
                                   const std::vector<double>& x0, const MicroSolverConfig& cfg,
                                   const std::vector<std::vector<double>>& starts, BlockMinimum& win) {
    const auto& cass = ctx.sa_cassette;
    auto& layer = ctx.reel.fon_state[sec].layers[gen];
    const studio::FonFamilies& fam = cass.fon_families(sec);

    // Wide family cells of the block with their offsets in the block FON vector (cfg.blocks follows
    // geminals_active order), their kept signs, and per cell the lowest other pattern of the
    // last sweep.
    std::vector<int> wide, wide_off;
    for (size_t k = 0; k < cells.size(); ++k)
        if (fam.width(gen, cells[k]) > 2) {
            wide.push_back(cells[k]);
            wide_off.push_back(cfg.blocks[k].offset);
        }
    const int n_wide = static_cast<int>(wide.size());
    std::vector<RootSigns> s_kept(n_wide), s_entry(n_wide), s_other(n_wide);
    std::vector<double> E_other(n_wide);
    for (int i = 0; i < n_wide; ++i) s_kept[i] = s_entry[i] = layer[wide[i]].s;
    const BlockMinimum entry = win;

    // (b, E) of cand below that of win: b lower, or b equal and E lower beyond the energy_error bounds.
    auto lower_key = [](const BlockMinimum& cand, const BlockMinimum& w) {
        return cand.b < w.b || (cand.b == w.b && lower_beyond_noise(cand.E, cand.energy_error, w.E, w.energy_error));
    };

    // won[i]: a candidate pattern of geminal i replaced the kept minimum in this step.
    std::vector<char> won(n_wide, 0);
    for (bool changed = true; changed;) {
        changed = false;
        for (int i = 0; i < n_wide; ++i) {
            const int g = wide[i];
            const int w = fam.width(gen, g);
            const bool hole = cass.is_hole(fam.slot(gen, g));
            E_other[i] = std::numeric_limits<double>::infinity();
            unsigned kept_code = root_sign_code(s_kept[i], w, hole);
            for (unsigned code = 0; code < (1u << (w - 1)); ++code) {
                if (code == kept_code) continue;
                auto snap = std::make_shared<studio::FONSnapshot>(ctx.reel.fon_state[sec]);
                for (int j = 0; j < n_wide; ++j) snap->layers[gen][wide[j]].s = s_kept[j];
                set_root_sign_code(snap->layers[gen][g].s, w, hole, code);
                const auto s_cand = snap->layers[gen][g].s;
                // One objective per pattern: its derivative memo is keyed on x, not on s.
                auto obj = build_geminal_objective(sec, gen, cells, cass, snap, ctx.reel.E_L, cfg_.lower_bound);
                BlockMinimum cand = minimize_block(ctx, obj, starts, cfg, seed, x0, /*require_converged=*/true, false);
                if (!cand.found()) continue;
                if (lower_key(cand, win)) {
                    win = std::move(cand);
                    s_kept[i] = s_cand;
                    kept_code = code;
                    won[i] = 1;
                    changed = true;
                } else if (cand.E < E_other[i]) {
                    // The last sweep changes nothing, so its record is over the final pattern's others.
                    E_other[i] = cand.E;
                    s_other[i] = s_cand;
                }
            }
        }
    }

    // Sweep ended on the entry pattern: restore the entry minimum.
    const bool changed_any = s_kept != s_entry;
    if (changed_any)
        for (int i = 0; i < n_wide; ++i) layer[wide[i]].s = s_kept[i];
    else
        win = entry;

    if (reports(4)) {
        // Occupations of geminal g at win.fon: its free entries, then 2 - their sum.
        for (int i = 0; i < n_wide; ++i) {
            const int g = wide[i];
            const int w = fam.width(gen, g);
            const int off = wide_off[i];
            std::string n_str;
            double sum = 0.0;
            for (int c = 0; c < w - 1; ++c) {
                sum += win.fon[off + c];
                report::append_printf(n_str, "%s%.8f", c ? "," : "", win.fon[off + c]);
            }
            report::append_printf(n_str, ",%.8f", 2.0 - sum);
            const bool has_other = std::isfinite(E_other[i]);
            const char* change = s_kept[i] != s_entry[i] ? "yes" : won[i] ? "back" : "no";
            outfile->Printf("  [ROOT-SIGN] iter=%d sector=%d gen=%d geminal=%d K=%d s=(%s) E=% .10f n=(%s) | best other "
                            "s=(%s) dE=% .3e change=%s\n",
                            ctx.iteration, sec, gen, g, w, root_sign_string(s_kept[i], w).c_str(), win.E,
                            n_str.c_str(), has_other ? root_sign_string(s_other[i], w).c_str() : "none",
                            has_other ? E_other[i] - win.E : 0.0, change);
        }
        if (!legend_printed_) {
            legend_printed_ = true;
            outfile->Printf(
                "  [ROOT-SIGN] legend: s = root signs of the geminal's slots, FON atom a_p = s_p sqrt(n_p) (hole: "
                "h_p); E, n = block minimum of the FON objective at the kept pattern; best other = lowest other "
                "pattern, dE = its E - E; change = yes: pattern changed in this step, back: another pattern beat the "
                "step's minimum and lost to the entry pattern from another start, the step's own minimum kept, "
                "no: no other pattern beat the step's minimum.\n");
        }
    }
    return changed_any;
}

}  // namespace reks
}  // namespace psi
