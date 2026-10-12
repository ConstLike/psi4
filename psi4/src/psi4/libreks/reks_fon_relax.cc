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

#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

namespace psi {
namespace reks {
namespace fon_relax {

namespace {

constexpr double OUTER_TOL = 1e-7;
/// Outer Gauss-Seidel sweeps before the relaxation is declared stuck.
constexpr int    OUTER_MAX = 100;
/// Inset of the multistart vertices from the n = 2 cap: the C_K interpolant's
/// curvature diverges as (2 - n)^-3/2 there, and a seed on the cap costs tens of
/// Newton iterations to leave it.
constexpr double kSeedInset = 0.01;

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

// Micro solver settings of the post-SCF relaxation: KKT residual 1e-10, or a
// projected Newton step of 1e-12 (stiff directions at the n = 2 cap).
MicroSolverConfig relax_config() {
    MicroSolverConfig mcfg;
    mcfg.max_nr_iter     = 50;
    mcfg.max_ls_iter     = 20;
    mcfg.lower_bound     = kPairFloor;
    mcfg.upper_bound     = kUpperBound;
    mcfg.gradient_tol    = 1e-10;
    mcfg.convergence_tol = 1e-12;
    mcfg.min_eigenvalue  = 1e-8;
    mcfg.max_step        = 0.5;
    mcfg.collect_history = report::reports(4);
    return mcfg;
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
        std::string g_str;
        for (size_t i = 0; i < gs.size(); ++i) g_str += (i ? "," : "") + std::to_string(gs[i]);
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

// Primary-K: minimum global config index in si_cassette.K_indices that reads
// geminal g on the selected side. The catalog orders a geminal's reference
// config ahead of its excited mirrors; the minimum is invariant under pool
// reordering. Returns -1 if no config reads g (geminal inactive in this
// cassette).
int find_primary_K(const studio::Cassette&  si_cassette,
                   const SideOps&         side,
                   int                    g) {
    int primary = -1;
    for (int K : si_cassette.K_indices) {
        const auto& reads = side.reads(si_cassette.config_dep(K));
        if (std::find(reads.begin(), reads.end(), g) != reads.end()) {
            if (primary < 0 || K < primary) primary = K;
        }
    }
    return primary;
}

// Width>2 SI FON relaxation for one primary-K group (K, gs) on generation side.gen.
// Minimises E_K(x) - E_ref = sum_L C_L^{K}(x) * dE_L[L] over the per-geminal 2-electron simplex;
// L runs over K's microstate writes (C_L^{K} = 0 elsewhere). Coordinates are the free
// comps: x[d] = n[c] of geminal gs[i] for c < w-1, w = geminal_width(gs[i]), with the
// dependent n[w-1] = 2 - sum_{c<w-1} n[c] recomputed on every write. Simplex-vertex
// multistart (each geminal's w corners, cartesian product, + the current point) with the
// projected Newton solver enforcing the simplex. Returns max_d |x_new - x_old|; residual
// receives the KKT residual of the winning seed.
double run_nd_group_wide(const studio::Cassette&      si_cassette,
                         int                        K,
                         const std::vector<int>&    gs,
                         const SideOps&             side,
                         const std::vector<double>& dE_L,
                         double                     E_ref,
                         studio::FONSnapshot&         snap,
                         double&                    residual) {
    const int N   = static_cast<int>(gs.size());
    const int gen = side.gen;
    const studio::IntSpan Ls = si_cassette.config_microstate_writes(K);
    const int n_micro = static_cast<int>(dE_L.size());

    // Flatten (geminal-in-gs i, comp c) -> DOF d; gem_off[i] is geminal i's first DOF.
    std::vector<int> dof_gi, dof_ci, gem_off(N);
    int M = 0;
    for (int i = 0; i < N; ++i) {
        gem_off[i] = M;
        const int w = si_cassette.geminal_width(gs[i]);
        for (int c = 0; c < w - 1; ++c) { dof_gi.push_back(i); dof_ci.push_back(c); ++M; }
    }

    std::vector<double> C_K(n_micro), d2C_mixed(n_micro);
    // dC[d]/d2C[d]: first/second derivative of C_K[L] wrt DOF d, swept once per x.
    std::vector<std::vector<double>> dC(M, std::vector<double>(n_micro));
    std::vector<std::vector<double>> d2C(M, std::vector<double>(n_micro));
    std::vector<double> x_swept;

    auto write_x = [&](const std::vector<double>& x) {
        auto& fons = side.fons(snap);
        for (int d = 0; d < M; ++d) fons[gs[dof_gi[d]]].n[dof_ci[d]] = x[d];
        for (int i = 0; i < N; ++i) {
            auto& f = fons[gs[i]];
            const int w = si_cassette.geminal_width(gs[i]);
            double s = 0.0;
            for (int c = 0; c < w - 1; ++c) s += f.n[c];
            f.n[w - 1] = 2.0 - s;
        }
    };
    // Recomputes dC/d2C only if x != x_swept; assumes write_x(x) already ran.
    auto sweep = [&](const std::vector<double>& x) {
        if (x_swept == x) return;
        for (int d = 0; d < M; ++d)
            si_cassette.compute_weight_derivs(gen, K, gs[dof_gi[d]], dof_ci[d], snap, dC[d], d2C[d]);
        x_swept = x;
    };

    FONObjective obj;
    obj.ndim = M;
    obj.energy = [&](const std::vector<double>& x) {
        write_x(x);
        si_cassette.compute_C_L(K, snap, C_K);
        double E = 0.0;
        for (int L : Ls) E += C_K[L] * dE_L[L];
        return E;
    };
    obj.gradient = [&](const std::vector<double>& x) {
        write_x(x);
        sweep(x);
        std::vector<double> g(M, 0.0);
        for (int d = 0; d < M; ++d) {
            double dE = 0.0;
            for (int L : Ls) dE += dC[d][L] * dE_L[L];
            g[d] = dE;
        }
        return g;
    };
    obj.hessian = [&](const std::vector<double>& x) {
        write_x(x);
        sweep(x);
        std::vector<double> H(static_cast<size_t>(M) * M, 0.0);
        for (int d = 0; d < M; ++d) {
            double d2E = 0.0;
            for (int L : Ls) d2E += d2C[d][L] * dE_L[L];
            H[static_cast<size_t>(d) * M + d] = d2E;
        }
        for (int d = 0; d < M; ++d)
            for (int e = d + 1; e < M; ++e) {
                si_cassette.compute_mixed_weight_derivs(K, gen, gs[dof_gi[d]], dof_ci[d],
                                                        gen, gs[dof_gi[e]], dof_ci[e], snap,
                                                        d2C_mixed);
                double h = 0.0;
                for (int L : Ls) h += d2C_mixed[L] * dE_L[L];
                H[static_cast<size_t>(d) * M + e] = h;
                H[static_cast<size_t>(e) * M + d] = h;
            }
        return H;
    };

    std::vector<double> x_old(M);
    {
        auto& fons = side.fons(snap);
        for (int d = 0; d < M; ++d) x_old[d] = fons[gs[dof_gi[d]]].n[dof_ci[d]];
    }

    auto mcfg = relax_config();
    for (int i = 0; i < N; ++i) {
        const int wfree = si_cassette.geminal_width(gs[i]) - 1;
        mcfg.blocks.push_back({gem_off[i], wfree, kUpperBound,
                               std::vector<double>(wfree, kSimplexFloor)});
    }

    std::vector<std::vector<double>> seeds{ std::vector<double>{} };
    for (int i = 0; i < N; ++i) {
        const int w = si_cassette.geminal_width(gs[i]);
        const auto verts = simplex::simplex_vertices(w, kSeedInset);
        std::vector<std::vector<double>> expanded;
        expanded.reserve(seeds.size() * verts.size());
        for (const auto& prefix : seeds)
            for (const auto& vert : verts) {
                std::vector<double> s = prefix;
                for (int c = 0; c < w - 1; ++c) s.push_back(vert[c]);
                expanded.push_back(std::move(s));
            }
        seeds = std::move(expanded);
    }
    seeds.push_back(x_old);

    std::vector<MicroSolverResult> results;
    results.reserve(seeds.size());
    for (const auto& seed : seeds) {
        FONMicroSolver solver(M);
        results.push_back(solver.solve(obj, seed, mcfg));
    }
    const MicroSolverResult& win = multistart_winner(results, side, K, gs, E_ref);
    const std::vector<double>& best_x = win.fon;
    residual = win.residual;

    write_x(best_x);
    double max_delta = 0.0;
    for (int d = 0; d < M; ++d) max_delta = std::max(max_delta, std::abs(best_x[d] - x_old[d]));
    return max_delta;
}

// N-dimensional NR for one primary-K group (K, gs) on generation side.gen.
// Minimises E_K(x) - E_ref = sum_L C_L^{K}(x) * dE_L[L] over x in [LB, UB]^N where
// x[i] = side_fons[gs[i]].n[0]; every geminal of gs is 2 orbitals wide, wider
// groups are handed to run_nd_group_wide.
// Multistart from the 2^N corners of the box (cap corners inset by kSeedInset) +
// start point; keeps the lowest-energy result. Returns max_i |x_new[i] - x_old[i]|;
// residual receives the KKT residual of the winning seed.
// Hessian diag d2E/dx_i^2 via compute_weight_derivs, off-diag d2E/dx_i dx_j
// via compute_mixed_weight_derivs.
double run_nd_group(const studio::Cassette&      si_cassette,
                    int                        K,
                    const std::vector<int>&    gs,
                    const SideOps&             side,
                    const std::vector<double>& dE_L,
                    double                     E_ref,
                    studio::FONSnapshot&         snap,
                    double&                    residual) {
    const int N       = static_cast<int>(gs.size());
    for (int i = 0; i < N; ++i)
        if (si_cassette.geminal_width(gs[i]) > 2)
            return run_nd_group_wide(si_cassette, K, gs, side, dE_L, E_ref, snap, residual);
    const int n_micro = static_cast<int>(dE_L.size());
    // compute_C_L / weight_derivs touch only config_dep(K).microstate_writes;
    // elsewhere outputs are 0. Sum only over that set.
    const studio::IntSpan Ls = si_cassette.config_microstate_writes(K);
    const int gen = side.gen;
    auto weight_derivs = [&si_cassette, gen](int Kc, int g,
                                             const studio::FONSnapshot& f,
                                             std::vector<double>& dC_,
                                             std::vector<double>& d2C_) {
        si_cassette.compute_weight_derivs(gen, Kc, g, 0, f, dC_, d2C_);
    };
    auto mixed_derivs = [&si_cassette, gen](int Kc, int gi, int gj,
                                            const studio::FONSnapshot& f,
                                            std::vector<double>& d2Cm) {
        si_cassette.compute_mixed_weight_derivs(Kc, gen, gi, 0, gen, gj, 0, f, d2Cm);
    };

    std::vector<double> x_old(N);
    {
        auto& fons = side.fons(snap);
        for (int i = 0; i < N; ++i) x_old[i] = fons[gs[i]].n[0];
    }

    const double lb = kPairFloor;
    const double ub = kUpperBound - kSeedInset;

    // Multistart seeds: 2^N corners of [lb, ub]^N plus x_old.
    std::vector<std::vector<double>> seeds;
    const int n_corners = 1 << N;
    seeds.reserve(static_cast<size_t>(n_corners) + 1);
    for (int mask = 0; mask < n_corners; ++mask) {
        std::vector<double> s(N);
        for (int i = 0; i < N; ++i) s[i] = ((mask >> i) & 1) ? ub : lb;
        seeds.push_back(std::move(s));
    }
    seeds.push_back(x_old);

    const auto mcfg = relax_config();

    auto fmt_g_list = [&gs, N]() {
        std::string s;
        for (int i = 0; i < N; ++i) {
            if (i) s += ",";
            s += std::to_string(gs[i]);
        }
        return s;
    };
    // Comma-joined FON vector at .8f -- resolves the near-boundary regime (UB = 2 - 1e-8).
    auto fmt_vec = [](const std::vector<double>& v) {
        std::string s;
        char buf[32];
        for (size_t i = 0; i < v.size(); ++i) {
            if (i) s += ",";
            std::snprintf(buf, sizeof(buf), "%.8f", v[i]);
            s += buf;
        }
        return s;
    };

    // Every objective call opens with write_x, so a seed reads nothing a previous seed
    // left behind: the seeds are independent. Each thread therefore carries its own
    // snapshot and derivative scratch, and the results are reduced in seed order below.
    const int n_seeds = static_cast<int>(seeds.size());
    std::vector<MicroSolverResult> results(static_cast<size_t>(n_seeds));
#pragma omp parallel
    {
        studio::FONSnapshot snap_t = snap;
        // Scratch (n_micro) for compute_C_L / mixed_derivs.
        std::vector<double> C_K(n_micro);
        std::vector<double> d2C_mixed(n_micro);
        // dC[i]/d2C[i]: first/second derivative of C_K[L] wrt geminal gs[i].
        std::vector<std::vector<double>> dC(N, std::vector<double>(n_micro));
        std::vector<std::vector<double>> d2C(N, std::vector<double>(n_micro));
        std::vector<double> x_swept;

        auto write_x = [&side, &gs, &snap_t, N](const std::vector<double>& x) {
            auto& fons = side.fons(snap_t);
            for (int i = 0; i < N; ++i) fons[gs[i]].set_pair(x[i]);
        };
        // Recomputes dC/d2C only if x != x_swept; assumes write_x(x) already ran.
        auto sweep = [&](const std::vector<double>& x) {
            if (x_swept == x) return;
            for (int i = 0; i < N; ++i) weight_derivs(K, gs[i], snap_t, dC[i], d2C[i]);
            x_swept = x;
        };

        FONObjective obj;
        obj.ndim = N;
        obj.energy = [&si_cassette, K, &dE_L, &snap_t, &Ls, write_x, &C_K]
                     (const std::vector<double>& x) {
            write_x(x);
            si_cassette.compute_C_L(K, snap_t, C_K);
            double E = 0.0;
            for (int L : Ls) E += C_K[L] * dE_L[L];
            return E;
        };
        obj.gradient = [&, N]
                       (const std::vector<double>& x) {
            write_x(x);
            sweep(x);
            std::vector<double> grad(N, 0.0);
            for (int i = 0; i < N; ++i) {
                double dE = 0.0;
                for (int L : Ls) dE += dC[i][L] * dE_L[L];
                grad[i] = dE;
            }
            return grad;
        };
        obj.hessian = [&, K, mixed_derivs, N]
                      (const std::vector<double>& x) {
            write_x(x);
            sweep(x);
            std::vector<double> H(N * N, 0.0);
            for (int i = 0; i < N; ++i) {
                double d2E = 0.0;
                for (int L : Ls) d2E += d2C[i][L] * dE_L[L];
                H[i * N + i] = d2E;
            }
            for (int i = 0; i < N; ++i) {
                for (int j = i + 1; j < N; ++j) {
                    mixed_derivs(K, gs[i], gs[j], snap_t, d2C_mixed);
                    double d2E_ij = 0.0;
                    for (int L : Ls) d2E_ij += d2C_mixed[L] * dE_L[L];
                    H[i * N + j] = d2E_ij;
                    H[j * N + i] = d2E_ij;
                }
            }
            return H;
        };

        // Seed cost varies by an order of magnitude with how far the corner sits from
        // the minimum, so the seeds are handed out one at a time.
#pragma omp for schedule(dynamic, 1)
        for (int s = 0; s < n_seeds; ++s) {
            FONMicroSolver solver(N);
            results[s] = solver.solve(obj, seeds[s], mcfg);
        }
    }

    if (report::reports(4)) {
        const std::string g_str = fmt_g_list();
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

    const MicroSolverResult& win = multistart_winner(results, side, K, gs, E_ref);
    const std::vector<double>& best_x = win.fon;
    residual = win.residual;
    {
        auto& fons = side.fons(snap);
        for (int i = 0; i < N; ++i) fons[gs[i]].set_pair(best_x[i]);
    }
    double max_delta = 0.0;
    for (int i = 0; i < N; ++i) {
        max_delta = std::max(max_delta, std::abs(best_x[i] - x_old[i]));
    }
    return max_delta;
}

// One side (generation): outer Gauss-Seidel sweeps over the primary-K groups
// relax_groups() built for this side, until max_delta < OUTER_TOL.
// Returns the side's convergence record.
SideConvergence optimize_side(const studio::Cassette&      si_cassette,
                              const SideOps&             side,
                              const std::map<int, std::vector<int>>& groups,
                              const std::vector<double>& dE_L,
                              double                     E_ref,
                              studio::FONSnapshot&         snap) {
    SideConvergence conv;
    conv.tol = OUTER_TOL;
    if (groups.empty()) return conv;
    conv.n_groups = static_cast<int>(groups.size());
    for (const auto& kv : groups)
        conv.geminals.insert(conv.geminals.end(), kv.second.begin(), kv.second.end());
    std::sort(conv.geminals.begin(), conv.geminals.end());
    conv.n_geminals = static_cast<int>(conv.geminals.size());

    for (int outer = 0; ; ++outer) {
        double max_delta = 0.0;
        double max_residual = 0.0;
        for (const auto& kv : groups) {
            double residual = 0.0;
            max_delta = std::max(max_delta,
                run_nd_group(si_cassette, kv.first, kv.second, side, dE_L, E_ref, snap, residual));
            max_residual = std::max(max_residual, residual);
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
        for (int g : side.active(si_cassette)) {
            if (std::find(sa_active.begin(), sa_active.end(), g) != sa_active.end())
                continue;
            int K = find_primary_K(si_cassette, side, g);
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
                           const std::vector<double>& E_L) {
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
        out.convergence[gen] = optimize_side(si_cassette, side, groups[gen], dE_L, E_ref, snap);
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
