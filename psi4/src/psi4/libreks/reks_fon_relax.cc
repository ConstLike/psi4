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

#include "reks_fon_relax.h"

#include "reks_fon_solver.h"
#include "reks_fon_step.h"
#include "reks_gradient_engine.h"
#include "reks_report.h"
#include "reks_simplex.h"

#include "psi4/libpsi4util/PsiOutStream.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <limits>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace psi {
namespace reks {
namespace fon_relax {

namespace {

// Scratch of one thread, reused across the family groups of a side. snap starts as the side's
// entry snapshot; a group solve writes its own cells alone, which no other group reads. The
// microstate-length buffers are read only on config_microstate_writes(K) of the group's root K.
struct SeedScratch {
    studio::FONSnapshot snap;
    std::vector<double> C_K;
    std::vector<double> d2C_mixed;
    std::vector<std::vector<double>> dC;
    std::vector<std::vector<double>> d2C;
};

// Generation `gen` of the snapshot and its FON families. `name` is this side's FON channel
// display name.
struct SideOps {
    int  gen;
    std::string name;
    const studio::FonFamilies* fam;

    std::vector<studio::GeminalFON>& fons(studio::FONSnapshot& s) const {
        return s.layers[gen];
    }
    int width(int c) const { return fam->width(gen, c); }
};

// Minimum of one family group: its cells (n, s) in group order, the KKT residual and the Newton
// iterations of the winning solve, the level-4 rows.
struct GroupMinimum {
    std::vector<studio::GeminalFON> cells;
    double residual = 0.0;
    int iterations = 0;
    std::string log;
};

// Micro solver settings of the post-SCF relaxation: box [margin, 2 - margin], KKT
// residual 1e-10, or a projected Newton step of 1e-12 (stiff directions at the n = 2 cap).
MicroSolverConfig relax_config(double margin) {
    MicroSolverConfig mcfg;
    mcfg.max_nr_iter     = 50;
    mcfg.max_ls_iter     = 20;
    mcfg.lower_bound     = margin;
    mcfg.upper_bound     = 2.0 - margin;
    mcfg.gradient_tol    = 1e-10;
    mcfg.convergence_tol = 1e-12;
    mcfg.min_eigenvalue  = 1e-8;
    mcfg.max_step        = 0.5;
    mcfg.collect_history = report::reports(4);
    return mcfg;
}

// "g0,g1,...".
std::string join_ints(const std::vector<int>& v) {
    std::string s;
    for (size_t i = 0; i < v.size(); ++i) s += (i ? "," : "") + std::to_string(v[i]);
    return s;
}

// E_K(x) - E_ref = sum_L C_L^{K}(x) dE_L[L] of group (K, gs) on side.gen over sc.snap (its root
// signs included), L over Ls = K's microstate writes; sc.dC/sc.d2C hold the derivatives at x_swept.
// sc, x_swept and the arguments outlive the result.
// Rounding bound of the energy: B = u sum_k [ |s_k| + p1 |t_k| ], u unit roundoff, t_k = C_k dE_k,
// s_k the partial sums, p1 = 1 + P with P = si_cassette.weight_rounding_depth(margin).
FONObjective group_objective(const studio::Cassette& si_cassette, int K, const std::vector<int>& gs,
                             const SideOps& side, const std::vector<double>& dE_L, const studio::IntSpan& Ls,
                             const std::vector<studio::FonDof>& dofs, double p1, SeedScratch& sc,
                             std::vector<double>& x_swept) {
    const int M = static_cast<int>(dofs.size());
    const int gen = side.gen;
    // dC[d]/d2C[d]: first/second derivative of C_K[L] wrt DOF d.
    if (static_cast<int>(sc.dC.size()) < M) sc.dC.resize(M);
    if (static_cast<int>(sc.d2C.size()) < M) sc.d2C.resize(M);

    auto write_t = [&gs, &side, &sc](const std::vector<double>& x) {
        write_free_fons(side.fons(sc.snap), *side.fam, side.gen, gs, x);
    };
    // Recomputes dC/d2C only if x != x_swept; assumes write_t(x) already ran.
    auto sweep = [&si_cassette, &dofs, &sc, &x_swept, K, gen, M](const std::vector<double>& x) {
        if (x_swept == x) return;
        for (int d = 0; d < M; ++d)
            si_cassette.compute_weight_derivs(gen, K, dofs[d].g, dofs[d].comp, sc.snap, sc.dC[d], sc.d2C[d]);
        x_swept = x;
    };

    FONObjective obj;
    obj.ndim = M;
    obj.energy = [&si_cassette, &dE_L, &Ls, &sc, write_t, K, p1](const std::vector<double>& x, double& B) {
        write_t(x);
        si_cassette.compute_C_L(K, sc.snap, sc.C_K);
        RunningSum sum;
        for (int L : Ls) {
            const double t = sc.C_K[L] * dE_L[L];
            sum.add(t, p1 * std::abs(t));
        }
        B = sum.bound();
        return sum.E;
    };
    obj.gradient = [&dE_L, &Ls, &sc, write_t, sweep, M](const std::vector<double>& x) {
        write_t(x);
        sweep(x);
        std::vector<double> grad(M, 0.0);
        for (int d = 0; d < M; ++d) {
            double dE = 0.0;
            for (int L : Ls) dE += sc.dC[d][L] * dE_L[L];
            grad[d] = dE;
        }
        return grad;
    };
    obj.hessian = [&si_cassette, &dE_L, &Ls, &dofs, &sc, write_t, sweep, K, gen, M](const std::vector<double>& x) {
        write_t(x);
        sweep(x);
        std::vector<double> H(static_cast<size_t>(M) * M, 0.0);
        for (int d = 0; d < M; ++d) {
            double d2E = 0.0;
            for (int L : Ls) d2E += sc.d2C[d][L] * dE_L[L];
            H[static_cast<size_t>(d) * M + d] = d2E;
        }
        for (int d = 0; d < M; ++d) {
            for (int e = d + 1; e < M; ++e) {
                si_cassette.compute_mixed_weight_derivs(K, gen, dofs[d].g, dofs[d].comp, gen, dofs[e].g,
                                                        dofs[e].comp, sc.snap, sc.d2C_mixed);
                double d2E_de = 0.0;
                for (int L : Ls) d2E_de += sc.d2C_mixed[L] * dE_L[L];
                H[static_cast<size_t>(d) * M + e] = d2E_de;
                H[static_cast<size_t>(e) * M + d] = d2E_de;
            }
        }
        return H;
    };
    return obj;
}

// Projected Newton solve of group (K, gs) from every seed at the root signs sc.snap holds.
std::vector<MicroSolverResult> solve_seeds(const studio::Cassette& si_cassette, int K, const std::vector<int>& gs,
                                           const SideOps& side, const std::vector<double>& dE_L,
                                           const std::vector<std::vector<double>>& seeds,
                                           const MicroSolverConfig& mcfg, SeedScratch& sc) {
    // C_L and its derivatives vanish outside config_dep(K).microstate_writes.
    const studio::IntSpan Ls = si_cassette.config_microstate_writes(K);
    const std::vector<studio::FonDof> dofs = fon_dofs(*side.fam, side.gen, gs);
    const double p1 = 1.0 + si_cassette.weight_rounding_depth(mcfg.lower_bound);
    std::vector<double> x_swept;
    const FONObjective obj = group_objective(si_cassette, K, gs, side, dE_L, Ls, dofs, p1, sc, x_swept);
    FONMicroSolver solver(static_cast<int>(dofs.size()));
    // Every objective call opens with write_t, so seeds are independent.
    std::vector<MicroSolverResult> results;
    for (const std::vector<double>& seed : seeds) results.push_back(solver.solve(obj, seed, mcfg));
    return results;
}

// M-dimensional NR (M = free FON DOFs of gs) for one family group (K, gs) on generation side.gen:
// K the family root, gs its FON cells. Minimises E_K(x) - E_ref = sum_L C_L^{K}(x) * dE_L[L] over
// the per-cell 2-electron simplex; L runs over K's microstate writes (C_L^{K} = 0 elsewhere).
// Coordinates are the free comps: x[d] = n[c] of cell gs[i] for c < w-1, w its width, with the
// dependent n[w-1] = 2 - sum_{c<w-1} n[c] recomputed on every write (pair geminal:
// x = n[0], n[1] = 2 - x). Simplex-vertex multistart (each cell's w corners inset
// kSeedInset, cartesian product, + the entry point) with the projected Newton solver
// enforcing the simplex; keeps the lowest-energy result.
//
// Root sign pattern of every cell of gs wider than 2: each other pattern (anchor fixed) is
// solved from the same seeds, its lowest converged result a candidate; a candidate replaces the
// kept pattern when its E is lower by more than B_kept + B_cand, the energy_error of the two minima.
// Coordinate sweeps over the wide cells repeat until one changes no pattern.
// sc.snap holds the group's entry FONs on entry.
GroupMinimum relax_group(const studio::Cassette& si_cassette, int K, const std::vector<int>& gs, const SideOps& side,
                         const std::vector<double>& dE_L, double E_ref, double margin, SeedScratch& sc) {
    const int N   = static_cast<int>(gs.size());
    const int gen = side.gen;
    std::vector<studio::GeminalFON>& layer = side.fons(sc.snap);
    GroupMinimum out;

    std::vector<int> widths(N);
    for (int i = 0; i < N; ++i) widths[i] = side.width(gs[i]);

    auto seeds = simplex::simplex_vertex_product(widths, simplex::kSeedInset);
    seeds.push_back(read_free_fons(layer, *side.fam, gen, gs));

    auto mcfg = relax_config(margin);
    mcfg.blocks = fon_block_specs(*side.fam, gen, gs, mcfg.lower_bound, mcfg.upper_bound);

    // Comma-joined FON vector at .16f: resolves 2 - n down to ulp(2) at any box margin.
    auto fmt_vec = [](const std::vector<double>& v) {
        std::string s;
        for (size_t i = 0; i < v.size(); ++i) report::append_printf(s, "%s%.16f", i ? "," : "", v[i]);
        return s;
    };

    const int n_seeds = static_cast<int>(seeds.size());
    const auto results = solve_seeds(si_cassette, K, gs, side, dE_L, seeds, mcfg, sc);

    if (report::reports(4)) {
        const std::string g_str = join_ints(gs);
        for (int s = 0; s < n_seeds; ++s) {
            const std::string seed_str = fmt_vec(seeds[s]);
            for (const auto& it : results[s].history) {
                report::append_printf(out.log,
                                      "  fon_relax %s K=%d g=[%s] seed=[%s] "
                                      "iter=%d fon=[%s] energy=%.10f residual=%.2e step_norm=%.2e\n",
                                      side.name.c_str(), K, g_str.c_str(), seed_str.c_str(), it.iter,
                                      fmt_vec(it.fon).c_str(), it.energy + E_ref, it.residual, it.step_norm);
            }
            report::append_printf(out.log,
                                  "  fon_relax %s K=%d g=[%s] seed=[%s] "
                                  "FINAL iter=%d fon=[%s] energy=%.10f residual=%.2e conv=%d\n",
                                  side.name.c_str(), K, g_str.c_str(), seed_str.c_str(), results[s].nr_iterations,
                                  fmt_vec(results[s].fon).c_str(), results[s].energy + E_ref, results[s].residual,
                                  results[s].converged ? 1 : 0);
        }
    }

    // Lowest-energy seed, converged or not; on a tie the lowest-index one.
    MicroSolverResult win = *std::min_element(
        results.begin(), results.end(),
        [](const MicroSolverResult& a, const MicroSolverResult& b) { return a.energy < b.energy; });

    // Root sign choice over the wide geminals of the group; layer carries the kept signs between
    // candidates.
    std::vector<int> wide;
    for (int g : gs)
        if (side.width(g) > 2) wide.push_back(g);
    if (!wide.empty()) {
        std::vector<RootSigns> s_kept(wide.size()), s_other(wide.size());
        std::vector<double> E_other(wide.size());
        for (size_t i = 0; i < wide.size(); ++i) s_kept[i] = layer[wide[i]].s;
        const std::vector<RootSigns> s_entry = s_kept;

        // Sweep geminals until stable: a sign code replaces the kept one when its best converged energy
        // is lower by more than the energy_error of both; E_other[i] = lowest rejected energy.
        for (bool changed = true; changed;) {
            changed = false;
            for (size_t i = 0; i < wide.size(); ++i) {
                const int g = wide[i];
                const int w = side.width(g);
                const bool hole = si_cassette.is_hole(side.fam->slot(gen, g));
                E_other[i] = std::numeric_limits<double>::infinity();
                unsigned kept_code = root_sign_code(s_kept[i], w, hole);
                RootSigns probe{};
                for (unsigned code = 0; code < (1u << (w - 1)); ++code) {
                    if (code == kept_code) continue;
                    set_root_sign_code(probe, w, hole, code);
                    layer[g].s = probe;
                    const auto res = solve_seeds(si_cassette, K, gs, side, dE_L, seeds, mcfg, sc);
                    const MicroSolverResult* best = nullptr;
                    for (const auto& r : res)
                        if (r.converged && (!best || r.energy < best->energy)) best = &r;
                    if (!best) continue;
                    if (lower_beyond_noise(best->energy, best->energy_error, win.energy, win.energy_error)) {
                        win = *best;
                        s_kept[i] = probe;
                        kept_code = code;
                        changed = true;
                    } else if (best->energy < E_other[i]) {
                        E_other[i] = best->energy;
                        s_other[i] = probe;
                    }
                }
                layer[g].s = s_kept[i];
            }
        }

        if (report::reports(4)) {
            for (size_t i = 0; i < wide.size(); ++i) {
                const int w = side.width(wide[i]);
                const bool has_other = std::isfinite(E_other[i]);
                report::append_printf(out.log,
                                      "  [ROOT-SIGN] fon_relax %s config=%d cell=%d w=%d s=(%s) E=% .10f | best other "
                                      "s=(%s) dE=% .3e change=%s\n",
                                      side.name.c_str(), K, wide[i], w, root_sign_string(s_kept[i], w).c_str(),
                                      win.energy + E_ref, has_other ? root_sign_string(s_other[i], w).c_str() : "none",
                                      has_other ? E_other[i] - win.energy : 0.0,
                                      s_kept[i] != s_entry[i] ? "yes" : "no");
            }
        }
    }

    write_free_fons(layer, *side.fam, gen, gs, win.fon);
    for (int g : gs) out.cells.push_back(layer[g]);
    out.residual = win.residual;
    out.iterations = win.nr_iterations;
    return out;
}

// One side (generation): every family group relaxed once, the groups shared out over the threads.
// A root reads the cells of its own family alone and a cell belongs to one family, so the groups
// are independent. Returns the side's convergence record.
SideConvergence optimize_side(const studio::Cassette& si_cassette, const SideOps& side,
                              const std::map<int, std::vector<int>>& groups, const std::vector<double>& dE_L,
                              double E_ref, double margin, studio::FONSnapshot& snap) {
    SideConvergence conv;
    const std::vector<std::pair<int, std::vector<int>>> list(groups.begin(), groups.end());
    const int n_groups = static_cast<int>(list.size());
    if (n_groups == 0) return conv;

    std::vector<GroupMinimum> minima(list.size());
    std::vector<std::exception_ptr> errors(list.size());
#pragma omp parallel
    {
        SeedScratch sc;
        sc.snap = snap;
        // Group cost varies with the number of seeds and Newton iterations.
#pragma omp for schedule(dynamic, 1)
        for (int j = 0; j < n_groups; ++j) {
            try {
                minima[j] = relax_group(si_cassette, list[j].first, list[j].second, side, dE_L, E_ref, margin, sc);
            } catch (...) {
                errors[j] = std::current_exception();
            }
        }
    }
    // Rethrows the exception of the first failed group.
    for (const std::exception_ptr& e : errors)
        if (e) std::rethrow_exception(e);

    for (int j = 0; j < n_groups; ++j) {
        const std::vector<int>& gs = list[j].second;
        const GroupMinimum& m = minima[j];
        if (!m.log.empty()) outfile->Printf(m.log);
        for (size_t i = 0; i < gs.size(); ++i) side.fons(snap)[gs[i]] = m.cells[i];
        conv.geminals.insert(conv.geminals.end(), gs.begin(), gs.end());
        conv.max_iterations = std::max(conv.max_iterations, m.iterations);
        conv.max_residual = std::max(conv.max_residual, m.residual);
    }
    std::sort(conv.geminals.begin(), conv.geminals.end());
    return conv;
}

}  // namespace

std::array<std::map<int, std::vector<int>>, studio::kMaxGen>
relax_groups(const studio::Cassette& si_cassette, const studio::FonFamilies& families,
             const FrozenGeminals& frozen) {
    std::array<std::map<int, std::vector<int>>, studio::kMaxGen> groups;
    std::vector<int> fams;
    for (int K : si_cassette.K_indices) fams.push_back(families.family(K));
    std::sort(fams.begin(), fams.end());
    fams.erase(std::unique(fams.begin(), fams.end()), fams.end());
    for (int f : fams) {
        const studio::FonFamilies::Family& fam = families.families[f];
        for (int i = fam.cell_off; i < fam.cell_off + fam.cell_n; ++i) {
            const studio::FonCell& cell = families.cells[i];
            const std::vector<int>& sa_active = frozen[cell.gen];
            if (std::find(sa_active.begin(), sa_active.end(), cell.c) != sa_active.end()) continue;
            groups[cell.gen][fam.root].push_back(cell.c);
        }
    }
    return groups;
}

Result optimize(const studio::Cassette& si_cassette, const studio::Cassette& sa_cassette,
                const studio::FONSnapshot& fons_initial, const std::vector<double>& E_L, double margin) {
    studio::FONSnapshot snap = fons_initial;
    // sum_L C_L^K(n) = 1 at every FON, so E_K - E_ref = sum_L C_L^K dE_L with dE_L = E_L - E_ref;
    // derivatives sum_L dC_L dE_L carry no common |E| offset (sum_L dC_L = 0).
    const double E_ref = si_cassette.microstates_active.empty() ? 0.0 : E_L[si_cassette.microstates_active.front()];
    std::vector<double> dE_L(E_L.size());
    for (size_t L = 0; L < E_L.size(); ++L) dE_L[L] = E_L[L] - E_ref;
    const auto groups = relax_groups(si_cassette, *snap.families, sector_frozen(sa_cassette, si_cassette.sector()));
    // A family reads the cells of one generation, its openness order, so the generations are independent.
    Result out;
    for (int gen = 0; gen < si_cassette.n_generations(); ++gen) {
        SideOps side{ gen, studio::fon_channel_name(gen, si_cassette.sector()), snap.families.get() };
        out.convergence[gen] = optimize_side(si_cassette, side, groups[gen], dE_L, E_ref, margin, snap);
    }
    out.layers = std::move(snap.layers);
    return out;
}

FrozenGeminals sector_frozen(const studio::Cassette& sa_cassette, int s) {
    FrozenGeminals frozen;
    if (s < sa_cassette.n_sectors())
        for (int gen = 0; gen < studio::kMaxGen; ++gen)
            frozen[gen] = sa_cassette.geminals_active(s, gen);
    return frozen;
}

}  // namespace fon_relax
}  // namespace reks
}  // namespace psi
