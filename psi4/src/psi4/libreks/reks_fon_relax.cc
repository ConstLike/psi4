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
#include "reks_simplex.h"

#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>
#include <map>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace psi {
namespace reks {
namespace fon_relax {

namespace {

// Scratch of one thread, reused across the primary-K groups of a side. snap equals the
// shared snapshot at every group entry (resync_scratch). The microstate-length buffers
// are read only on config_microstate_writes(K) of the group's K.
struct SeedScratch {
    studio::FONSnapshot snap;
    std::vector<double> C_K;
    std::vector<double> d2C_mixed;
    std::vector<std::vector<double>> dC;
    std::vector<std::vector<double>> d2C;
};

// Restores slots gs of generation gen in every thread snapshot from the shared one.
void resync_scratch(std::vector<SeedScratch>& scratch, const studio::FONSnapshot& snap,
                    int gen, const std::vector<int>& gs) {
    for (SeedScratch& sc : scratch)
        for (int g : gs) sc.snap.layers[gen][g] = snap.layers[gen][g];
}

/// Outer Gauss-Seidel convergence: max |n_new - n_old| over all groups.
constexpr double OUTER_TOL = 1e-7;
/// Outer Gauss-Seidel sweeps before the relaxation is declared stuck.
constexpr int    OUTER_MAX = 100;

// Accessors into the generation-indexed snapshot/cassette/ConfigDep storage,
// keyed by `gen`. `name` is this side's FON channel display name.
struct SideOps {
    int  gen;
    std::string name;

    std::vector<studio::GeminalFON>& fons(studio::FONSnapshot& s) const {
        return s.layers[gen];
    }
    const std::vector<int>& active(const studio::Cassette& c) const {
        return c.geminals_active_gen(gen);
    }
    studio::IntSpan reads(const studio::ConfigDepView& d) const {
        return d.geminal_reads[gen];
    }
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

// Lowest-energy multistart result; every seed is a full Newton run, so the
// winner must have converged -- an unconverged winner is a solver failure, not
// a FON. Result energies are relative to E_ref; E_ref is added back in the message.
const MicroSolverResult& multistart_winner(const std::vector<MicroSolverResult>& results,
                                           const SideOps& side, int K,
                                           const std::vector<int>& gs, double E_ref) {
    // Strict <, ascending seed order: on a tie the lowest-index seed wins.
    size_t best = 0;
    for (size_t s = 1; s < results.size(); ++s)
        if (results[s].energy < results[best].energy) best = s;
    const MicroSolverResult& win = results[best];
    if (!win.converged) {
        const std::string g_str = join_ints(gs);
        char tail[96];
        std::snprintf(tail, sizeof(tail), "%d Newton iterations, KKT residual %.2e, E = %.10f",
                      win.nr_iterations, win.residual, win.energy + E_ref);
        throw PSIEXCEPTION(
            "REKS fon_relax: the lowest-energy multistart seed of channel " + side.name +
            ", primary K " + std::to_string(K) + ", geminals [" + g_str +
            "] did not converge: " + tail);
    }
    return win;
}

// Primary-K of every geminal slot g: the config in si_cassette.K_indices that reads g on the
// selected side, minimal in (doublet off its aufbau placement, global config index). The catalog
// orders a geminal's reference config ahead of its excited mirrors within one doublet placement;
// the minimum is invariant under pool reordering.
// primary[g] = -1 if no config reads g (geminal inactive in this cassette).
std::vector<int> primary_K(const studio::Cassette& si_cassette, const SideOps& side) {
    const size_t n_gem = static_cast<size_t>(si_cassette.n_geminals());
    std::vector<int> primary(n_gem, -1);
    std::vector<std::pair<bool, int>> best(n_gem);
    for (int K : si_cassette.K_indices) {
        const std::pair<bool, int> key{
            studio::doublet_placement_pos(si_cassette.config_label(K)) != std::string::npos, K};
        for (int g : side.reads(si_cassette.config_dep(K)))
            if (primary[g] < 0 || key < best[g]) {
                primary[g] = K;
                best[g]    = key;
            }
    }
    return primary;
}

// Evaluation state of one group objective on one thread's scratch: derivatives cached at
// x_swept; S_E = sum_L |C_L dE_L| of the last energy evaluation, at x_E.
struct GroupEval {
    std::vector<double> x_swept;
    std::vector<double> x_E;
    double S_E = 0.0;
};

// E_K(x) - E_ref = sum_L C_L^{K}(x) dE_L[L] of group (K, gs) on side.gen over sc.snap (its root
// signs included), L over Ls = K's microstate writes. sc, ev and the arguments outlive the result.
FONObjective group_objective(const studio::Cassette& si_cassette, int K, const std::vector<int>& gs,
                             const SideOps& side, const std::vector<double>& dE_L, const studio::IntSpan& Ls,
                             const std::vector<studio::FonDof>& dofs, SeedScratch& sc, GroupEval& ev) {
    const int M = static_cast<int>(dofs.size());
    const int gen = side.gen;
    // dC[d]/d2C[d]: first/second derivative of C_K[L] wrt DOF d.
    if (static_cast<int>(sc.dC.size()) < M) sc.dC.resize(M);
    if (static_cast<int>(sc.d2C.size()) < M) sc.d2C.resize(M);

    auto write_t = [&si_cassette, &gs, &side, &sc](const std::vector<double>& x) {
        write_free_fons(side.fons(sc.snap), si_cassette, gs, x);
    };
    // Recomputes dC/d2C only if x != x_swept; assumes write_t(x) already ran.
    auto sweep = [&si_cassette, &dofs, &sc, &ev, K, gen, M](const std::vector<double>& x) {
        if (ev.x_swept == x) return;
        for (int d = 0; d < M; ++d)
            si_cassette.compute_weight_derivs(gen, K, dofs[d].g, dofs[d].comp, sc.snap, sc.dC[d], sc.d2C[d]);
        ev.x_swept = x;
    };

    FONObjective obj;
    obj.ndim = M;
    obj.energy = [&si_cassette, &dE_L, &Ls, &sc, &ev, write_t, K](const std::vector<double>& x) {
        write_t(x);
        si_cassette.compute_C_L(K, sc.snap, sc.C_K);
        double E = 0.0, S = 0.0;
        for (int L : Ls) {
            const double t = sc.C_K[L] * dE_L[L];
            E += t;
            S += std::abs(t);
        }
        ev.x_E = x;
        ev.S_E = S;
        return E;
    };
    obj.energy_scale = [energy = obj.energy, &ev](const std::vector<double>& x) {
        if (ev.x_E != x) energy(x);
        return ev.S_E;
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

// Projected Newton solve of group (K, gs) from every seed, the seeds shared out over the threads,
// each on its own scratch snapshot (root signs as the scratch holds them).
std::vector<MicroSolverResult> solve_seeds(const studio::Cassette& si_cassette, int K, const std::vector<int>& gs,
                                           const SideOps& side, const std::vector<double>& dE_L,
                                           const std::vector<std::vector<double>>& seeds,
                                           const MicroSolverConfig& mcfg, std::vector<SeedScratch>& scratch) {
    // C_L and its derivatives vanish outside config_dep(K).microstate_writes.
    const studio::IntSpan Ls = si_cassette.config_microstate_writes(K);
    const std::vector<studio::FonDof> dofs = fon_dofs(si_cassette, gs);
    const int M = static_cast<int>(dofs.size());

    // Every objective call opens with write_t, so seeds are independent.
    const int n_seeds = static_cast<int>(seeds.size());
    std::vector<MicroSolverResult> results(static_cast<size_t>(n_seeds));
    std::vector<std::exception_ptr> errors(static_cast<size_t>(n_seeds));
#pragma omp parallel num_threads(std::min(static_cast<int>(scratch.size()), n_seeds))
    {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        GroupEval ev;
        const FONObjective obj = group_objective(si_cassette, K, gs, side, dE_L, Ls, dofs, scratch[tid], ev);

        // Seed cost varies by an order of magnitude with how far the corner sits from
        // the minimum, so the seeds are handed out one at a time.
#pragma omp for schedule(dynamic, 1)
        for (int s = 0; s < n_seeds; ++s) {
            try {
                FONMicroSolver solver(M);
                results[s] = solver.solve(obj, seeds[s], mcfg);
            } catch (...) {
                errors[s] = std::current_exception();
            }
        }
    }
    // A solver failure leaves the region as data; the lowest-index seed's is raised,
    // as a serial seed loop would.
    for (const std::exception_ptr& e : errors)
        if (e) std::rethrow_exception(e);
    return results;
}

// M-dimensional NR (M = free FON DOFs of gs) for one primary-K group (K, gs) on generation side.gen.
// Minimises E_K(x) - E_ref = sum_L C_L^{K}(x) * dE_L[L] over the per-geminal 2-electron simplex;
// L runs over K's microstate writes (C_L^{K} = 0 elsewhere). Coordinates are the free
// comps: x[d] = n[c] of geminal gs[i] for c < w-1, w = geminal_width(gs[i]), with the
// dependent n[w-1] = 2 - sum_{c<w-1} n[c] recomputed on every write (pair geminal:
// x = n[0], n[1] = 2 - x). Simplex-vertex multistart (each geminal's w corners inset
// kSeedInset, cartesian product, + the current point) with the projected Newton solver
// enforcing the simplex; keeps the lowest-energy result.
//
// Root sign pattern of every geminal of gs wider than 2: each other pattern (anchor fixed) is
// solved from the same seeds, its lowest converged result a candidate; a candidate replaces the
// kept pattern when its E is lower by more than the energy resolution at the kept minimum.
// Coordinate sweeps over the wide geminals repeat until one changes no pattern. The winner's
// (n, s) is written into snap. Returns max_d |x_new - x_old|; residual receives the KKT residual
// of the winning seed.
double run_nd_group(const studio::Cassette&      si_cassette,
                    int                        K,
                    const std::vector<int>&    gs,
                    const SideOps&             side,
                    const std::vector<double>& dE_L,
                    double                     E_ref,
                    double                     margin,
                    studio::FONSnapshot&         snap,
                    std::vector<SeedScratch>&  scratch,
                    double&                    residual) {
    const int N   = static_cast<int>(gs.size());
    const int gen = side.gen;

    const std::vector<studio::FonDof> dofs = fon_dofs(si_cassette, gs);
    const int M = static_cast<int>(dofs.size());
    std::vector<int> widths(N);
    for (int i = 0; i < N; ++i) widths[i] = si_cassette.geminal_width(gs[i]);

    std::vector<double> x_old(M);
    {
        auto& fons = side.fons(snap);
        for (int d = 0; d < M; ++d) x_old[d] = fons[dofs[d].g].n[dofs[d].comp];
    }

    auto seeds = simplex::simplex_vertex_product(widths, simplex::kSeedInset);
    seeds.push_back(x_old);

    auto mcfg = relax_config(margin);
    mcfg.blocks = fon_block_specs(si_cassette, gs, mcfg.lower_bound, mcfg.upper_bound);

    // Comma-joined FON vector at .16f: resolves 2 - n down to ulp(2) at any box margin.
    auto fmt_vec = [](const std::vector<double>& v) {
        std::string s;
        char buf[32];
        for (size_t i = 0; i < v.size(); ++i) {
            if (i) s += ",";
            std::snprintf(buf, sizeof(buf), "%.16f", v[i]);
            s += buf;
        }
        return s;
    };

    const int n_seeds = static_cast<int>(seeds.size());
    const auto results = solve_seeds(si_cassette, K, gs, side, dE_L, seeds, mcfg, scratch);

    if (report::reports(4)) {
        const std::string g_str = join_ints(gs);
        for (int s = 0; s < n_seeds; ++s) {
            const std::string seed_str = fmt_vec(seeds[s]);
            for (const auto& it : results[s].history) {
                outfile->Printf("  fon_relax %s K=%d g=[%s] seed=[%s] "
                                "iter=%d fon=[%s] energy=%.10f residual=%.2e step_norm=%.2e\n",
                                side.name.c_str(), K, g_str.c_str(), seed_str.c_str(),
                                it.iter, fmt_vec(it.fon).c_str(), it.energy + E_ref,
                                it.residual, it.step_norm);
            }
            outfile->Printf("  fon_relax %s K=%d g=[%s] seed=[%s] "
                            "FINAL iter=%d fon=[%s] energy=%.10f residual=%.2e conv=%d\n",
                            side.name.c_str(), K, g_str.c_str(), seed_str.c_str(),
                            results[s].nr_iterations, fmt_vec(results[s].fon).c_str(),
                            results[s].energy + E_ref, results[s].residual,
                            results[s].converged ? 1 : 0);
        }
    }

    const MicroSolverResult& win0 = multistart_winner(results, side, K, gs, E_ref);
    std::vector<double> best_x = win0.fon;
    double best_E = win0.energy;
    residual = win0.residual;

    // Root sign choice over the wide geminals of the group; the scratch snapshots carry the kept
    // signs between candidates.
    std::vector<int> wide;
    for (int g : gs)
        if (si_cassette.geminal_width(g) > 2) wide.push_back(g);
    if (!wide.empty()) {
        const studio::IntSpan Ls = si_cassette.config_microstate_writes(K);
        // Energy resolution of the group objective at the kept minimum, scratch[0] holding its signs.
        auto resolution_at = [&](const std::vector<double>& x, double E) {
            GroupEval ev;
            const FONObjective obj = group_objective(si_cassette, K, gs, side, dE_L, Ls, dofs, scratch[0], ev);
            return FONMicroSolver::energy_resolution(obj, x, E);
        };
        auto set_signs = [&](int g, const RootSigns& s) {
            for (SeedScratch& sc : scratch) side.fons(sc.snap)[g].s = s;
        };
        std::vector<RootSigns> s_kept(wide.size()), s_entry(wide.size()), s_other(wide.size());
        std::vector<double> E_other(wide.size());
        for (size_t i = 0; i < wide.size(); ++i) s_kept[i] = s_entry[i] = side.fons(snap)[wide[i]].s;
        double dE_res = resolution_at(best_x, best_E);

        // Sweep geminals until stable: a sign code replaces the kept one when its best converged
        // energy is lower by more than dE_res; E_other[i] is the lowest rejected energy.
        for (bool changed = true; changed;) {
            changed = false;
            for (size_t i = 0; i < wide.size(); ++i) {
                const int g = wide[i];
                const int w = si_cassette.geminal_width(g);
                const bool hole = si_cassette.is_hole(g);
                E_other[i] = std::numeric_limits<double>::infinity();
                unsigned kept_code = root_sign_code(s_kept[i], w, hole);
                RootSigns probe{};
                for (unsigned code = 0; code < (1u << (w - 1)); ++code) {
                    if (code == kept_code) continue;
                    set_root_sign_code(probe, w, hole, code);
                    set_signs(g, probe);
                    const auto res = solve_seeds(si_cassette, K, gs, side, dE_L, seeds, mcfg, scratch);
                    const MicroSolverResult* best = nullptr;
                    for (const auto& r : res)
                        if (r.converged && (!best || r.energy < best->energy)) best = &r;
                    if (!best) continue;
                    if (best->energy < best_E - dE_res) {
                        best_x = best->fon;
                        best_E = best->energy;
                        residual = best->residual;
                        s_kept[i] = probe;
                        kept_code = code;
                        dE_res = resolution_at(best_x, best_E);
                        changed = true;
                    } else if (best->energy < E_other[i]) {
                        E_other[i] = best->energy;
                        s_other[i] = probe;
                    }
                }
                set_signs(g, s_kept[i]);
            }
        }

        for (size_t i = 0; i < wide.size(); ++i) {
            const int g = wide[i];
            side.fons(snap)[g].s = s_kept[i];
            if (report::reports(4)) {
                const int w = si_cassette.geminal_width(g);
                const bool has_other = std::isfinite(E_other[i]);
                outfile->Printf("  [ROOT-SIGN] fon_relax %s config=%d geminal=%d K=%d s=(%s) E=% .10f | best other "
                                "s=(%s) dE=% .3e change=%s\n",
                                side.name.c_str(), K, g, w, root_sign_string(s_kept[i], w).c_str(), best_E + E_ref,
                                has_other ? root_sign_string(s_other[i], w).c_str() : "none",
                                has_other ? E_other[i] - best_E : 0.0, s_kept[i] != s_entry[i] ? "yes" : "no");
            }
        }
    }

    write_free_fons(side.fons(snap), si_cassette, gs, best_x);
    double max_delta = 0.0;
    for (int d = 0; d < M; ++d) max_delta = std::max(max_delta, std::abs(best_x[d] - x_old[d]));
    return max_delta;
}

// One side (generation): outer Gauss-Seidel sweeps over the primary-K groups
// until max_delta < OUTER_TOL.
// Returns the side's convergence record.
SideConvergence optimize_side(const studio::Cassette&      si_cassette,
                              const SideOps&             side,
                              const std::map<int, std::vector<int>>& groups,
                              const std::vector<double>& dE_L,
                              double                     E_ref,
                              double                     margin,
                              studio::FONSnapshot&         snap) {
    SideConvergence conv;
    conv.tol = OUTER_TOL;
    if (groups.empty()) return conv;
    conv.n_groups = static_cast<int>(groups.size());
    for (const auto& kv : groups)
        conv.geminals.insert(conv.geminals.end(), kv.second.begin(), kv.second.end());
    std::sort(conv.geminals.begin(), conv.geminals.end());
    conv.n_geminals = static_cast<int>(conv.geminals.size());

    int n_threads = 1;
#ifdef _OPENMP
    n_threads = omp_get_max_threads();
#endif
    std::vector<SeedScratch> scratch(static_cast<size_t>(n_threads));
    for (SeedScratch& sc : scratch) sc.snap = snap;

    for (int outer = 0; ; ++outer) {
        double max_delta = 0.0;
        double max_residual = 0.0;
        for (const auto& kv : groups) {
            double residual = 0.0;
            max_delta = std::max(max_delta,
                run_nd_group(si_cassette, kv.first, kv.second, side, dE_L, E_ref, margin, snap,
                             scratch, residual));
            max_residual = std::max(max_residual, residual);
            resync_scratch(scratch, snap, side.gen, kv.second);
        }
        if (report::reports(4)) {
            outfile->Printf("  fon_relax %s outer=%d max_delta=%.2e\n",
                            side.name.c_str(), outer, max_delta);
        }
        conv.sweeps = outer + 1;
        conv.max_delta = max_delta;
        conv.max_residual = max_residual;
        if (max_delta < OUTER_TOL) break;
        if (outer + 1 >= OUTER_MAX) {
            char buf[64];
            std::snprintf(buf, sizeof(buf), "%.2e", max_delta);
            throw PSIEXCEPTION(
                "REKS fon_relax: channel " + side.name + " Gauss-Seidel over " +
                std::to_string(groups.size()) + " primary-K groups still moves max_delta = " +
                buf + " after " + std::to_string(OUTER_MAX) + " sweeps.");
        }
    }
    return conv;
}

}  // namespace

std::array<std::map<int, std::vector<int>>, studio::kMaxGen>
relax_groups(const studio::Cassette& si_cassette,
             const FrozenGeminals&   frozen) {
    std::array<std::map<int, std::vector<int>>, studio::kMaxGen> groups;
    for (int gen = 0; gen < si_cassette.n_generations(); ++gen) {
        SideOps side{ gen, studio::fon_channel_name(gen, si_cassette.sector()) };
        const std::vector<int>& sa_active = frozen[gen];
        const std::vector<int> primary = primary_K(si_cassette, side);
        for (int g : side.active(si_cassette)) {
            if (std::find(sa_active.begin(), sa_active.end(), g) != sa_active.end())
                continue;
            const int K = primary[g];
            if (K < 0) continue;
            groups[gen][K].push_back(g);
        }
    }
    return groups;
}

Result optimize(const studio::Cassette&      si_cassette,
                           const studio::Cassette&      sa_cassette,
                           int                        sa_sector,
                           const studio::FONSnapshot&   fons_initial,
                           const std::vector<double>& E_L,
                           double                     margin) {
    studio::FONSnapshot snap = fons_initial;
    // sum_L C_L^K(n) = 1 at every FON, so E_K - E_ref = sum_L C_L^K dE_L with dE_L = E_L - E_ref;
    // derivatives sum_L dC_L dE_L carry no common |E| offset (sum_L dC_L = 0).
    const double E_ref = si_cassette.microstates_active.empty()
                             ? 0.0 : E_L[si_cassette.microstates_active.front()];
    std::vector<double> dE_L(E_L.size());
    for (size_t L = 0; L < E_L.size(); ++L) dE_L[L] = E_L[L] - E_ref;
    const auto groups = relax_groups(si_cassette, sector_frozen(sa_cassette, sa_sector));
    // Every FON generation of the SI cassette is an independent block-coordinate side.
    Result out;
    for (int gen = 0; gen < si_cassette.n_generations(); ++gen) {
        SideOps side{ gen, studio::fon_channel_name(gen, si_cassette.sector()) };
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
