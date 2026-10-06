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
#include "reks_report_level.h"
#include "reks_simplex.h"
#include "psi4/libpsi4util/PsiOutStream.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace psi {
namespace reks {

using report::reports;

namespace {

// Apply perm to the occupations of every run sector's and generation's geminal sharing g0's
// orbital span, leaving the Ca columns alone. perm indexes geminal_orbital_span(g0) positions:
// new slot k takes old slot perm[k]. pair_idx names the geminal in the trace.
void permute_geminal_fons(FonStepContext& ctx, int g0, const std::vector<int>& perm, int pair_idx) {
    // The catalog weights are a symmetric function of the occupations (per-pair
    // f(n_i*n_j)), and orbital labels are shared across generations: co-permuting every
    // generation on this span leaves E_SA and its gradient invariant. The shared span
    // identifies the co-permuted geminals, and the columns they name belong to every run
    // sector alike, so all sectors follow.
    const auto& cass = ctx.sa_cassette;
    const auto& span = cass.geminal_orbital_span(g0);
    const int w = span.size();
    std::vector<int> ref(span.begin(), span.end());
    std::sort(ref.begin(), ref.end());
    const int n_gen = cass.n_generations();
    for (int sec = 0; sec < cass.n_sectors(); ++sec)
        for (int gen = 0; gen < n_gen; ++gen)
            for (int gg : cass.geminals_active(sec, gen)) {
                const auto gs = cass.geminal_orbital_span(gg);
                if (gs.size() != w) continue;
                std::vector<int> cur(gs.begin(), gs.end());
                std::sort(cur.begin(), cur.end());
                if (cur != ref) continue;
                apply_perm(ctx.reel.fon_state[sec].layers[gen][gg].n.data(), perm, w);
                if (gen >= 1 && reports(4))
                    outfile->Printf(
                        "  [GVB-FON] iter=%d %s-geminal %d occupations synced with geminal %d swap\n",
                        ctx.iteration, studio::fon_channel_name(gen, sec).c_str(), gg, pair_idx);
            }
}

// Relabel geminal g0's orbitals by perm: permutes the Ca columns of its orbital span and the
// n[] of every generation's geminal on that span, leaving the energy invariant.
void relabel_wide_geminal(FonStepContext& ctx, int g0, const std::vector<int>& perm) {
    const auto& span = ctx.sa_cassette.geminal_orbital_span(g0);
    const int w = span.size();
    const int nso = ctx.Ca->rowdim();
    std::vector<int> mo(w);
    for (int k = 0; k < w; ++k) mo[k] = ctx.active[span[k]];
    for (int row = 0; row < nso; ++row) {
        std::vector<double> tmp(w);
        for (int k = 0; k < w; ++k) tmp[k] = ctx.Ca->get(row, mo[perm[k]]);
        for (int k = 0; k < w; ++k) ctx.Ca->set(row, mo[k], tmp[k]);
    }
    permute_geminal_fons(ctx, g0, perm, g0);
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
    const int nso = ctx.Ca->rowdim();

    // A computed microstate energy carries E_nuc: a near-zero first-active-microstate
    // energy means the microstate energies have not been computed yet.
    const auto& sa_micro = cass.microstates();
    if (sa_micro.empty() || std::abs(reel.E_L[sa_micro.front()]) < constants::ENERGY_THRESHOLD) return false;

    const int n_sec = cass.n_sectors();
    const int n_gen = cass.n_generations();
    const int P = static_cast<int>(cass.geminals_active_gen(0).size());
    const auto& gen0_pool = cass.geminals_active_gen(0);

    // The swap dedup is per orbital pair, so each width-2 gen-0 geminal must own a
    // distinct pair (union of every sector's gen-0 geminals; templates are M-scoped
    // shared). Wider geminals are relabelled by permutation, not by pair swap.
#ifndef NDEBUG
    {
        std::set<std::pair<int, int>> seen_pairs;
        for (int p = 0; p < P; ++p) {
            if (cass.geminal_width(gen0_pool[p]) != 2) continue;
            const auto o = cass.geminal_orbital_span(gen0_pool[p]);
            auto key = std::minmax(o[0], o[1]);
            assert(seen_pairs.emplace(key.first, key.second).second &&
                   "width-2 gen-0 geminal <-> orbital-pair is not 1:1");
        }
    }
#endif

    if (!initialized_) {
#ifndef NDEBUG
        // A single-sector run must leave a pre-seeded higher-generation FON untouched
        // by the fgap loop: snapshot before, compare after.
        std::vector<std::vector<double>> dbg_fon_pre;
        if (n_sec == 1) dbg_fon_pre = capture_fons(reel, cass, ctx.fon_blocks);
#endif
        // Order each active geminal's Ca columns by eps ascending (a READ guess can
        // arrive inverted). Multi-sector runs permute all sectors' FONs so they stay
        // consistent with the shared column swap.
        bool any_swap = false;
        if (ctx.epsilon) {
            double* eps = ctx.epsilon->pointer(0);
            for (int p = 0; p < P; ++p) {
                const int g = gen0_pool[p];
                const int w = cass.geminal_width(g);
                const auto orbs = cass.geminal_orbital_span(g);
                std::vector<int> mo(w);
                for (int j = 0; j < w; ++j) mo[j] = ctx.active[orbs[j]];
                // Bubble the geminal's columns into ascending-eps order; at width 2
                // this is the single bonding/antibonding swap.
                for (int a = 0; a < w - 1; ++a) {
                    for (int b = 0; b < w - 1 - a; ++b) {
                        const int i_idx = mo[b];
                        const int j_idx = mo[b + 1];
                        const double gap = eps[j_idx] - eps[i_idx];
                        if (gap >= 0.0) continue;
                        if (reports(4)) {
                            outfile->Printf(
                                "  [GVB-FON] iter=%d INV-SWAP pair %d (fgap=%+.6f -> swap MO %d <-> %d)\n",
                                iteration, p, gap, i_idx, j_idx);
                        }
                        for (int row = 0; row < nso; ++row) {
                            double tmp = ctx.Ca->get(row, i_idx);
                            ctx.Ca->set(row, i_idx, ctx.Ca->get(row, j_idx));
                            ctx.Ca->set(row, j_idx, tmp);
                        }
                        double e_tmp = eps[i_idx];
                        eps[i_idx] = eps[j_idx];
                        eps[j_idx] = e_tmp;
                        ctx.swapped = true;
                        any_swap = true;
                        // The two columns just traded places, so the occupations naming
                        // them must trade too -- for any width, not only for a pair.
                        // Single-sector runs solve the FONs from scratch below and must
                        // not have a pre-seeded higher generation mutated here.
                        if (n_sec > 1) {
                            std::vector<int> swap(w);
                            for (int k = 0; k < w; ++k) swap[k] = k;
                            swap[b] = b + 1;
                            swap[b + 1] = b;
                            permute_geminal_fons(ctx, g, swap, p);
                        }
                    }
                }
            }
        }
#ifndef NDEBUG
        if (n_sec == 1)
            assert(capture_fons(reel, cass, ctx.fon_blocks) == dbg_fon_pre &&
                   "site-1 fgap swap reflected a FON in a single-sector run");
#endif

        // SA pool with no active n-geminals (OSS-only, extra-determinant-only,
        // DOSS_SPS-only): no n-FON to seed. A zero-dimension FONMicroSolver would
        // call LAPACK DSYEV with N=0.
        if (P == 0) {
            initialized_ = true;
            return true;
        }

        // Boundary basins are typically wrong-character traps before the
        // orbitals adapt, so the candidate scan below keeps the interior minimum.
        const MicroSolverConfig init_cfg = cfg_;

        const double bnd_skin = boundary_skin_;

        // Per-sector gen-0 seed: multi-start (all-1.0, GVB-PP CI, and the per-geminal
        // simplex vertices when any geminal is wider than 2), preferring the interior
        // minimum over a boundary basin.
        for (int sec = 0; sec < n_sec; ++sec) {
            const auto& gen0 = cass.geminals_active(sec, 0);
            const int P_s = static_cast<int>(gen0.size());
            if (P_s == 0) continue;
            const int n_dof_s = n_free_fon_dofs(sec, 0, cass);

            if (reports(4) && n_sec > 1)
                outfile->Printf("  [GVB-FON] iter=%d sector %d init\n", iteration, sec);

            auto snap = std::make_shared<studio::FONSnapshot>(reel.fon_state[sec]);
            auto obj  = build_geminal_objective(sec, 0, cass, snap, reel.E_L);
            FONMicroSolver init_solver(n_dof_s);

            // One simplex block per geminal, over its free vars
            // [off, off + width_g - 1) of the flat FON vector.
            MicroSolverConfig init_blk_cfg = init_cfg;
            for (int off = 0, gi = 0; gi < P_s; ++gi) {
                const int wf = cass.geminal_width(gen0[gi]) - 1;
                init_blk_cfg.blocks.push_back({off, wf, init_blk_cfg.upper_bound,
                                               std::vector<double>(wf, init_blk_cfg.lower_bound)});
                off += wf;
            }

            auto is_boundary = [&](const std::vector<double>& f) {
                for (int p = 0; p < n_dof_s; ++p)
                    if (std::min(f[p], 2.0 - f[p]) <= bnd_skin) return true;
                return false;
            };

            std::vector<std::vector<double>> starts;
            starts.push_back(std::vector<double>(n_dof_s, 1.0));
            // One CI value per geminal: a usable start only where every geminal of
            // this block has width 2, so the size test also gates the width.
            auto fon_ci = fon_init_from_ci(sec, cass, reel.E_L, iteration, /*narrate=*/false);
            if (static_cast<int>(fon_ci.size()) == n_dof_s) {
                bool different = false;
                for (int p = 0; p < n_dof_s; ++p)
                    if (std::abs(fon_ci[p] - 1.0) > 1e-6) { different = true; break; }
                if (different) starts.push_back(fon_ci);
            }
            // Simplex-vertex seeds: cartesian product over this block's geminals of
            // each one's 2-electron simplex vertices (width_g corners, free vars
            // n[0..w-2] of each) -> prod_g width_g start vectors of length n_dof_s.
            // Skipped when every geminal has width 2: the vertices are then the
            // interval endpoints, which do not change the converged result.
            bool any_wide_geminal = false;
            for (int g : gen0)
                if (cass.geminal_width(g) > 2) { any_wide_geminal = true; break; }
            if (any_wide_geminal) {
                constexpr double veps = 0.01;
                std::vector<std::vector<double>> corners{ std::vector<double>{} };
                for (int gi = 0; gi < P_s; ++gi) {
                    const int wg = cass.geminal_width(gen0[gi]);
                    const auto verts = simplex::simplex_vertices(wg, veps);
                    std::vector<std::vector<double>> expanded;
                    expanded.reserve(corners.size() * verts.size());
                    for (const auto& prefix : corners)
                        for (const auto& vert : verts) {
                            std::vector<double> s = prefix;
                            for (int c = 0; c < wg - 1; ++c) s.push_back(vert[c]);
                            expanded.push_back(std::move(s));
                        }
                    corners = std::move(expanded);
                }
                for (auto& s : corners) starts.push_back(std::move(s));
            }

            std::vector<double> best_interior_fon;
            double best_interior_E = std::numeric_limits<double>::infinity();
            std::vector<double> best_any_fon = starts[0];
            double best_any_E = std::numeric_limits<double>::infinity();
            int best_idx_any = -1, best_idx_int = -1;
            for (size_t st = 0; st < starts.size(); ++st) {
                auto res = init_solver.solve(obj, starts[st], init_blk_cfg);
                double E_try = obj.energy(res.fon);
                bool boundary = is_boundary(res.fon);
                if (reports(4)) {
                    outfile->Printf("  [GVB-FON] iter=%d multi-start %zu: start=(", iteration, st);
                    for (int p = 0; p < n_dof_s; ++p)
                        outfile->Printf("%.4f%s", starts[st][p], p + 1 < n_dof_s ? "," : "");
                    outfile->Printf(") -> FON=(");
                    for (int p = 0; p < n_dof_s; ++p)
                        outfile->Printf("%.6f%s", res.fon[p], p + 1 < n_dof_s ? "," : "");
                    outfile->Printf(") E=%.10f%s\n", E_try, boundary ? " [boundary]" : "");
                }
                if (E_try < best_any_E) {
                    best_any_E = E_try;
                    best_any_fon = res.fon;
                    best_idx_any = static_cast<int>(st);
                }
                if (!boundary && E_try < best_interior_E) {
                    best_interior_E = E_try;
                    best_interior_fon = res.fon;
                    best_idx_int = static_cast<int>(st);
                }
            }
            std::vector<double> best_fon = best_interior_fon.empty() ? best_any_fon : best_interior_fon;
            double best_E = best_interior_fon.empty() ? best_any_E : best_interior_E;
            int best_idx = best_interior_fon.empty() ? best_idx_any : best_idx_int;
            if (reports(4) && starts.size() > 1) {
                outfile->Printf("  [GVB-FON] iter=%d multi-start picked branch %d (E=%.10f, %s)\n",
                                iteration, best_idx, best_E,
                                best_interior_fon.empty() ? "no interior found, using best E" : "interior preferred");
            }

            set_fon_vector(reel, cass, sec, 0, best_fon);
            if (reports(4)) {
                outfile->Printf("  [GVB-FON] iter=%d init: FON=(", iteration);
                for (int p = 0; p < n_dof_s; ++p)
                    outfile->Printf("%.6f%s", best_fon[p], p + 1 < n_dof_s ? "," : "");
                outfile->Printf(")%s\n", any_swap ? " (after fgap inv-swap)" : "");
            }
        }

        initialized_ = true;
        return true;
    }

    constexpr double fon_bnd_margin = 1e-8;
    // Per-generation FON floor: REKS_<G>_FON if set (>= 0), else open lower 1e-8.
    auto fon_lower = [&](int gen) {
        return ctx.fon_lower[gen] >= 0.0 ? ctx.fon_lower[gen] : 1e-8;
    };

    // gen-0 crossing record, keyed by the aggregate pair position (union of all
    // sectors' gen-0 pairs); ORs across sectors that share the pair.
    std::vector<int> g0_to_pos(cass.n_geminals(), -1);
    for (int p = 0; p < P; ++p) g0_to_pos[gen0_pool[p]] = p;
    std::vector<char> crossed(P, 0);
    std::vector<double> swap_before(P, 0.0), swap_after(P, 0.0);

    // Per-(sector, generation) joint multidim Newton-Raphson. The joint Hessian carries
    // the within-block off-diagonal FON-FON coupling (compute_mixed_weight_derivs). The
    // FON-FON Hessian is block-diagonal across (sector, generation), so the loop order
    // is irrelevant; each solve holds the other blocks fixed at their snapshot value.
    // A config's weight depends only on its own sector's FONs, so each block solves
    // against its sector's snapshot.
    for (int sec = 0; sec < n_sec; ++sec) {
        if (reports(4) && n_sec > 1)
            outfile->Printf("  [GVB-FON] iter=%d sector %d\n", iteration, sec);
        for (int gen = 0; gen < n_gen; ++gen) {
            const auto& gem = cass.geminals_active(sec, gen);
            const int Pg = static_cast<int>(gem.size());
            if (Pg == 0) continue;  // no active geminals: skip the zero-dim DSYEV.
            const int n_dof_gen = n_free_fon_dofs(sec, gen, cass);

            const double lo = fon_lower(gen);
            std::vector<double> x0 = fon_vector(reel, cass, sec, gen);

            auto snap = std::make_shared<studio::FONSnapshot>(reel.fon_state[sec]);
            auto obj  = build_geminal_objective(sec, gen, cass, snap, reel.E_L);

            FONMicroSolver solver(n_dof_gen);
            MicroSolverConfig cfg = cfg_;
            cfg.lower_bound = lo;
            cfg.collect_history = reports(5);
            // One simplex block per geminal, over its free vars
            // [off, off + width_g - 1) of the flat FON vector.
            for (int off = 0, gi = 0; gi < Pg; ++gi) {
                const int wf = cass.geminal_width(gem[gi]) - 1;
                cfg.blocks.push_back({off, wf, cfg.upper_bound,
                                      std::vector<double>(wf, cfg.lower_bound)});
                off += wf;
            }

            auto res = solver.solve(obj, x0, cfg);

            // Snap to the boundary only on a fresh crossing (per free DOF).
            for (int k = 0; k < n_dof_gen; ++k) {
                if (res.fon[k] >= 2.0 - fon_bnd_margin && x0[k] < 2.0 - fon_bnd_margin)
                    res.fon[k] = 2.0 - fon_bnd_margin;
                if (res.fon[k] <= lo && x0[k] > lo)
                    res.fon[k] = lo;
            }

            set_fon_vector(reel, cass, sec, gen, res.fon);

            // A width-2 gen-0 FON crossing 1.0 flags the shared pair for an orbital
            // swap; wider geminals are reordered by the descending-occupation
            // permutation below instead.
            if (gen == 0) {
                for (int k = 0, off = 0; k < Pg; ++k) {
                    const int w = cass.geminal_width(gem[k]);
                    const bool cr =
                        w == 2 && ((x0[off] > 1.0 && res.fon[off] < 1.0) ||
                                   (x0[off] < 1.0 && res.fon[off] > 1.0));
                    if (cr) {
                        const int p = g0_to_pos[gem[k]];
                        crossed[p] = 1;
                        swap_before[p] = x0[off];
                        swap_after[p] = res.fon[off];
                    }
                    off += w - 1;
                }
            }

            if (reports(4)) {
                const std::string chan = studio::fon_channel_name(gen, sec);
                outfile->Printf("  [GVB-FON] iter=%d %s-NR_iters=%d %s-FON=(",
                                iteration, chan.c_str(), res.nr_iterations, chan.c_str());
                for (int k = 0; k < n_dof_gen; ++k)
                    outfile->Printf("%.8f%s", res.fon[k], k + 1 < n_dof_gen ? ", " : "");
                outfile->Printf(") %s-prev=(", chan.c_str());
                for (int k = 0; k < n_dof_gen; ++k)
                    outfile->Printf("%.8f%s", x0[k], k + 1 < n_dof_gen ? ", " : "");
                outfile->Printf(")\n");
            }
        }
    }

    // Post-solve relabel to descending occupation, per gen-0 geminal (energy-neutral):
    //   width > 2 : permute the orbitals by the descending-occupation perm, carrying
    //               every sector's and generation's occupations of that span with them.
    //   width = 2 : the same reordering reduces to a swap, triggered when the gen-0 FON
    //               crosses 1.0 -- exchange the shared pair's Ca columns once and
    //               reflect f -> 2 - f for every (sector, generation) FON on that pair.
    const auto& sa_fons = reel.fon_state[cass.sector()];
    for (int p = 0; p < P; ++p) {
        const int g0 = gen0_pool[p];
        const int w  = cass.geminal_width(g0);

        if (w > 2) {
            // Relabel only on a genuine rank change (perm != identity), so orbital
            // identities stay stable for DIIS across iterations. The SA sector's
            // occupations set the order; the Ca columns are shared by all sectors.
            auto perm = descending_perm(sa_fons.layers[0][g0].n.data(), w);
            bool ordered = true;
            for (int k = 0; k < w; ++k) if (perm[k] != k) { ordered = false; break; }
            if (!ordered) {
                if (reports(4))
                    outfile->Printf("  [GVB-FON] iter=%d relabel geminal %d (descending occupation)\n",
                                    iteration, g0);
                relabel_wide_geminal(ctx, g0, perm);
                ctx.swapped = true;
            }
            continue;
        }

        if (!crossed[p]) continue;

        if (reports(4)) {
            outfile->Printf("  [GVB-FON] iter=%d swap pair %d (FON %.6f -> %.6f)\n",
                            iteration, p, swap_before[p], swap_after[p]);
        }
        const auto orbs = cass.geminal_orbital_span(g0);
        const int i_idx = ctx.active[orbs[0]];
        const int j_idx = ctx.active[orbs[1]];
        for (int row = 0; row < nso; ++row) {
            double tmp = ctx.Ca->get(row, i_idx);
            ctx.Ca->set(row, i_idx, ctx.Ca->get(row, j_idx));
            ctx.Ca->set(row, j_idx, tmp);
        }
        ctx.swapped = true;
        permute_geminal_fons(ctx, g0, {1, 0}, p);
    }

    return true;
}

}  // namespace reks
}  // namespace psi
