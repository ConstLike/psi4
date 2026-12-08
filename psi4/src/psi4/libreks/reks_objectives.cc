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

#include "reks_objectives.h"

#include "reks_gradient_engine.h"
#include "reks_math.h"
#include "reks_simplex.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace psi {
namespace reks {

// File-local FON evaluators. They read the FONs the snapshot holds; the trial
// values must be written into it before any call.
namespace {

// Run sector s's partial SA energy at a trial FON snapshot, over all generations
// the snapshot carries, and its rounding bound B:
//   E = sum_L C_L E_L,  C_L = sum_{K in sector s} w_K C_L^(K)(fons)
//   B = u [ sum_L |s_L| + p1 A ],  A = sum_K |w_K| sum_L |C_L^(K) E_L|
// u = unit roundoff, s_L = partial sums of E, p1 = rounding depth of C_L E_L. A is taken per
// config (|w_K C_L^(K)|), not per |C_L|, since configs cancel in C_L but their rounding stays.
// Extra determinants are fixed in x and add no A term.
double geminal_target_energy(int s,
                             const studio::Cassette& sa_cassette,
                             const studio::FONSnapshot& fons,
                             const std::vector<double>& E_L,
                             double p1,
                             std::vector<double>& C_K_buf,
                             std::vector<double>& C_L_buf,
                             double& B) {
    const int n_micro = static_cast<int>(E_L.size());
    const auto& positions = sa_cassette.sector_config_positions(s);

    if (static_cast<int>(C_K_buf.size()) < n_micro) C_K_buf.resize(n_micro);
    C_L_buf.assign(n_micro, 0.0);
    double A = 0.0;
    for (int pos : positions) {
        const int    K   = sa_cassette.K_indices[pos];
        const double w_K = sa_cassette.K_weights[pos];
        sa_cassette.compute_C_L(K, fons, C_K_buf);
        double a = 0.0;
        for (int L : sa_cassette.config_dep(K).microstate_writes) {
            C_L_buf[L] += w_K * C_K_buf[L];
            a += std::abs(C_K_buf[L] * E_L[L]);
        }
        A += std::abs(w_K) * a;
    }
    const int n_catalog = sa_cassette.n_catalog_microstates();
    const int n_extra   = sa_cassette.n_extra_microstates();
    for (int e = 0; e < n_extra; ++e)
        C_L_buf[n_catalog + e] = sa_cassette.extra_weights[e];
    RunningSum sum;
    for (int L : sa_cassette.microstates_active) sum.add(C_L_buf[L] * E_L[L], 0.0);
    sum.R += p1 * A;
    B = sum.bound();
    return sum.E;
}

// Weight-derivative sweep cached at its trial point x.
struct WeightDerivsMemo {
    std::vector<double>              x;
    REKSGradientEngine::WeightDerivs wd;
    bool                             valid = false;
};

}  // anonymous namespace

FONObjective
build_geminal_objective(int s,
                        int gen,
                        std::vector<int> cells,
                        const studio::Cassette& sa_cassette,
                        std::shared_ptr<studio::FONSnapshot> snap,
                        const std::vector<double>& E_L,
                        double margin) {
    FONObjective obj;
    const studio::FonFamilies& fam = sa_cassette.fon_families(s);
    obj.ndim = n_free_fon_dofs(fam, gen, cells);

    // Energy-evaluator scratch; shared_ptr keeps it alive in the returned
    // lambdas. Gradient/hessian use the engine's own scratch.
    const int n_micro = sa_cassette.n_catalog_microstates();
    auto C_K_buf = std::make_shared<std::vector<double>>(n_micro);
    auto C_L_buf = std::make_shared<std::vector<double>>(n_micro);
    // p1 = 1 (product C_L E_L) + P (depth of C_L^(K) and w_K C_L^(K)) + n_K (sum over the
    // n_K configs of sector s).
    const double p1 = 1.0 + sa_cassette.weight_rounding_depth(margin) +
                      static_cast<double>(sa_cassette.sector_config_positions(s).size());

    // x holds only the free occupations of the cells; the last occupation of each cell is
    // dependent: n_{w-1} = 2 - sum_{c < w-1} n_c.
    auto block = std::make_shared<const std::vector<int>>(std::move(cells));
    auto write = [snap, &fam, block, gen](const std::vector<double>& x) {
        write_free_fons(snap->layers[gen], fam, gen, *block, x);
    };

    auto memo  = std::make_shared<WeightDerivsMemo>();
    auto sweep = [snap, &sa_cassette, s, gen, block, memo](const std::vector<double>& x) {
        if (!memo->valid || memo->x != x ||
            memo->wd.gen_ != REKSGradientEngine::sweep_generation()) {
            memo->wd    = REKSGradientEngine::accumulate_weight_derivs(s, gen, *block, sa_cassette, *snap);
            memo->x     = x;
            memo->valid = true;
        }
        return memo->wd;
    };

    // energy, gradient, hessian evaluate the same sector-s partial SA energy;
    // extras are a FON-independent offset, omitted from gradient/hessian.
    obj.energy = [snap, &sa_cassette, &E_L, write, s, p1, C_K_buf, C_L_buf]
                 (const std::vector<double>& x, double& B) {
        write(x);
        return geminal_target_energy(s, sa_cassette, *snap, E_L, p1, *C_K_buf, *C_L_buf, B);
    };
    obj.gradient = [&sa_cassette, &E_L, write, sweep]
                   (const std::vector<double>& x) {
        write(x);
        return REKSGradientEngine::fon_gradient_from(sweep(x), sa_cassette, E_L);
    };
    obj.hessian = [snap, &sa_cassette, &E_L, write, sweep, block, s, gen]
                  (const std::vector<double>& x) {
        write(x);
        return REKSGradientEngine::fon_hessian_from(sweep(x), s, gen, *block, sa_cassette, *snap, E_L);
    };
    return obj;
}

std::vector<double> fon_init_from_ci(int s,
                                     const std::vector<int>&      cells,
                                     const studio::Cassette&      sa_cassette,
                                     const std::vector<double>& E_L,
                                     int iteration, bool narrate) {
    // GVB-PP CI Hamiltonian H (N x N): CS microstate energies on the diagonal,
    // OS energy differences as off-diagonal couplings between CS states that
    // differ in one geminal. FON is read from the ground-state eigenvector.
    // U = active n-geminals of run sector s, N = prod_gi width_gi CS configurations
    // (one orbital of each geminal doubly occupied). Returns the free occupations
    // n_0..n_{w-2} of every geminal (hole occupations h for a hole geminal); the dependent
    // n_{w-1} = 2 - sum is not stored. The geminals are the distinct slots of the gen-0 FON
    // cells of run sector s; every cell of `cells` takes the result of its slot, in fon_dofs order.
    const studio::FonFamilies& fam = sa_cassette.fon_families(s);
    const std::vector<int>& cells0 = sa_cassette.geminals_active(s, 0);
    std::vector<int> gems;
    for (int c : cells0) gems.push_back(fam.slot(0, c));
    std::sort(gems.begin(), gems.end());
    gems.erase(std::unique(gems.begin(), gems.end()), gems.end());
    const int U = static_cast<int>(gems.size());           // active geminal count
    const int M = sa_cassette.n_active_orbitals();         // active orbital count

    if (U == 0) return {};

    // Runtime extra determinants (index >= n_catalog) carry no FON; the loops
    // below run over the catalog GVB-PP structure only.
    const int n_catalog = sa_cassette.n_catalog_microstates();

    // in_sector[L] = 1 iff L is in sector s's catalog microstate set: union of
    // config_dep(K).microstate_writes over sector s's configs.
    std::vector<char> in_sector(sa_cassette.n_total_microstates(), 0);
    for (int pos : sa_cassette.sector_config_positions(s)) {
        const int K = sa_cassette.K_indices[pos];
        for (int L : sa_cassette.config_dep(K).microstate_writes) in_sector[L] = 1;
    }

    // POD-microstate helpers over active orbitals [0, M). An orbital of a hole unit (hole
    // geminal, hole doublet) is read through the conjugate spin-swapped view
    // alpha' = 1 - beta, beta' = 1 - alpha (Sz kept), so the occupations of a hole geminal
    // below are hole occupations and its result is the variable h. dbl_orb marks the
    // doublet orbitals of the schemes of the active geminals; dbl_aufbau the orbital that holds
    // the doublet's odd particle at its aufbau placement (electron doublet: the electron on the
    // first window orbital; hole doublet: the hole on the last), occupation 1 in the view.
    std::vector<char> conj(M, 0), dbl_orb(M, 0), dbl_aufbau(M, 0);
    for (int g : gems) {
        if (sa_cassette.is_hole(g))
            for (int o : sa_cassette.geminal_orbital_span(g)) conj[o] = 1;
        const int scheme = sa_cassette.geminal_templates()[g].scheme;
        const studio::DoubletTemplate* d = sa_cassette.doublet(scheme);
        if (d == nullptr) continue;
        const studio::IntSpan dbl = sa_cassette.doublet_orbitals(scheme);
        const bool hole = studio::is_hole_unit(*d);
        for (int o : dbl) {
            dbl_orb[o] = 1;
            if (hole) conj[o] = 1;
        }
        dbl_aufbau[dbl[sa_cassette.doublet_aufbau_slot(scheme)]] = 1;
    }
    auto alpha_at = [&](int L, int o) {
        const auto& ms = sa_cassette.microstate(L);
        return conj[o] ? 1 - static_cast<int>(ms.beta[o]) : static_cast<int>(ms.alpha[o]);
    };
    auto beta_at = [&](int L, int o) {
        const auto& ms = sa_cassette.microstate(L);
        return conj[o] ? 1 - static_cast<int>(ms.alpha[o]) : static_cast<int>(ms.beta[o]);
    };
    auto occ = [&](int L, int o) { return alpha_at(L, o) + beta_at(L, o); };
    // Doublet of microstate L at its aufbau placement (always true for the SOMO).
    auto doublet_aufbau = [&](int L) {
        for (int o = 0; o < M; ++o)
            if (dbl_orb[o] && occ(L, o) != dbl_aufbau[o]) return false;
        return true;
    };
    // Sz over the geminal orbitals, the doublet orbitals excluded.
    auto sz = [&](int L) {
        int d = 0;
        for (int i = 0; i < M; ++i)
            if (!dbl_orb[i]) d += alpha_at(L, i) - beta_at(L, i);
        return 0.5 * d;
    };
    // Absolute orbital index j (in [0, width)) of active n-geminal gi (pool position).
    auto gem_orb = [&](int gi, int j) { return sa_cassette.geminal_orbital(gems[gi], j); };
    auto geminal_width = [&](int gi) { return sa_cassette.geminal_width(gems[gi]); };
    // Slot of geminal gi holding the pair in its reference: 0 for an electron geminal,
    // w-1 (h = 2) for a hole geminal.
    auto ref_slot = [&](int gi) { return sa_cassette.is_hole(gems[gi]) ? geminal_width(gi) - 1 : 0; };
    // Per-geminal free occupations free_of[gi] spread over `cells`, in fon_dofs order.
    auto per_cell = [&](const std::vector<std::vector<double>>& free_of) {
        std::vector<double> f;
        for (int c : cells) {
            const int gi = static_cast<int>(std::lower_bound(gems.begin(), gems.end(), fam.slot(0, c)) - gems.begin());
            f.insert(f.end(), free_of[gi].begin(), free_of[gi].end());
        }
        return f;
    };
    auto equal_occupancy = [&]() {
        std::vector<std::vector<double>> free_of(U);
        for (int gi = 0; gi < U; ++gi) free_of[gi].assign(geminal_width(gi) - 1, 2.0 / geminal_width(gi));
        return per_cell(free_of);
    };

    int N = 1;
    for (int gi = 0; gi < U; ++gi) N *= geminal_width(gi);

    // cs_cfg[i][gi] = which orbital (in [0, width)) of geminal gi is doubly occupied in CS i.
    std::vector<int> cs_indices;
    std::vector<std::vector<int>> cs_cfg;
    cs_indices.reserve(N);
    cs_cfg.reserve(N);
    for (int L : sa_cassette.microstates_active) {
        if (L >= n_catalog) continue;  // skip runtime extra determinants
        if (!in_sector[L]) continue;   // sector s's determinants only
        if (!doublet_aufbau(L)) continue;
        bool gvb_cs = true;
        std::vector<int> cfg(U);
        for (int gi = 0; gi < U; ++gi) {
            int n_doubly = 0;
            cfg[gi] = 0;
            const int w = geminal_width(gi);
            for (int j = 0; j < w; ++j) {
                int o = gem_orb(gi, j);
                if (occ(L, o) == 2) { cfg[gi] = j; n_doubly++; }
                else if (occ(L, o) != 0) { gvb_cs = false; break; }
            }
            if (!gvb_cs || n_doubly != 1) { gvb_cs = false; break; }
        }
        if (!gvb_cs) continue;
        cs_indices.push_back(L);
        cs_cfg.push_back(std::move(cfg));
    }

    if (static_cast<int>(cs_indices.size()) != N) {
        if (narrate && report::reports(4))
            outfile->Printf("  [CI-INIT] iter=%d Expected %d CS microstates (U=%d), found %zu; returning FON=2/w\n",
                            iteration, N, U, cs_indices.size());
        return equal_occupancy();
    }

    // Per-pair coupling = E[Sz=0] - E[Sz=1] over OS microstates that single-occupy
    // orbitals (j1, j2) of geminal gi while spectator geminals stay in their reference
    // (occupation 2 at ref_slot, 0 elsewhere, in the conjugate view) and the doublet at aufbau.
    auto matches_coupling_pattern = [&](int L, int gi, int j1, int j2) -> bool {
        if (!doublet_aufbau(L)) return false;
        int o_j1 = gem_orb(gi, j1), o_j2 = gem_orb(gi, j2);
        if (alpha_at(L, o_j1) != 1) return false;
        if (occ(L, o_j2) != 1) return false;
        for (int m = 0; m < geminal_width(gi); ++m) {
            if (m == j1 || m == j2) continue;
            if (occ(L, gem_orb(gi, m)) != 0) return false;
        }
        for (int gj = 0; gj < U; ++gj) {
            if (gj == gi) continue;
            const int r = ref_slot(gj);
            for (int m = 0; m < geminal_width(gj); ++m)
                if (occ(L, gem_orb(gj, m)) != (m == r ? 2 : 0)) return false;
        }
        return true;
    };

    // coupling_mat[gi][j1*width + j2] symmetric, width x width per geminal.
    std::vector<std::vector<double>> coupling_mat(U);
    for (int gi = 0; gi < U; ++gi) {
        const int w = geminal_width(gi);
        coupling_mat[gi].assign(w * w, 0.0);
        for (int j1 = 0; j1 < w; ++j1) {
            for (int j2 = j1 + 1; j2 < w; ++j2) {
                int Sz0_L = -1, Sz1_L = -1;
                for (int L : sa_cassette.microstates_active) {
                    if (L >= n_catalog) continue;
                    if (!in_sector[L]) continue;
                    if (!matches_coupling_pattern(L, gi, j1, j2)) continue;
                    double s = sz(L);
                    if (std::fabs(s) < 0.01) Sz0_L = L;
                    if (std::fabs(s - 1.0) < 0.01) Sz1_L = L;
                }
                if (Sz0_L >= 0 && Sz1_L >= 0) {
                    double c = E_L[Sz0_L] - E_L[Sz1_L];
                    coupling_mat[gi][j1 * w + j2] = c;
                    coupling_mat[gi][j2 * w + j1] = c;
                } else if (narrate && report::reports(4)) {
                    outfile->Printf("  [CI-INIT] iter=%d Missing coupling for geminal[%d] pair (%d,%d)\n",
                                    iteration, gi, j1, j2);
                }
            }
        }
    }

    // Weak-coupling check: max coupling per geminal vs threshold.
    const double coupling_threshold = 1.0e-8;
    std::vector<bool> fix_unit(U, false);
    bool all_weak = true;
    for (int gi = 0; gi < U; ++gi) {
        const int w = geminal_width(gi);
        double max_coupling = 0.0;
        for (int j1 = 0; j1 < w; ++j1)
            for (int j2 = j1 + 1; j2 < w; ++j2)
                max_coupling = std::max(max_coupling, std::fabs(coupling_mat[gi][j1 * w + j2]));
        fix_unit[gi] = (max_coupling <= coupling_threshold);
        if (!fix_unit[gi]) all_weak = false;
    }
    if (all_weak) {
        if (narrate && report::reports(4))
            outfile->Printf("  [CI-INIT] iter=%d All couplings below threshold; defaulting to FON=2/w (diradical)\n",
                            iteration);
        return equal_occupancy();
    }

    // H stored column-major for C_DSYEV; both triangles filled explicitly.
    std::vector<double> H(N * N, 0.0);
    for (int i = 0; i < N; i++) {
        H[i + N * i] = E_L[cs_indices[i]];
        for (int j = i + 1; j < N; j++) {
            int diff_unit = -1, n_diff = 0;
            for (int gi = 0; gi < U; gi++) {
                if (cs_cfg[i][gi] != cs_cfg[j][gi]) { diff_unit = gi; n_diff++; }
            }
            if (n_diff == 1) {
                const int wd = geminal_width(diff_unit);
                double c = coupling_mat[diff_unit][cs_cfg[i][diff_unit] * wd + cs_cfg[j][diff_unit]];
                H[j + N * i] = c;
                H[i + N * j] = c;
            }
        }
    }

    std::vector<double> w(N);
    int lwork = std::max(3 * N - 1, 1);
    std::vector<double> work(lwork);
    int info = C_DSYEV('V', 'L', N, H.data(), N, w.data(), work.data(), lwork);
    if (info != 0) {
        if (narrate && report::reports(4))
            outfile->Printf("  [CI-INIT] iter=%d dsyev failed (info=%d), returning FON=2/w\n", iteration, info);
        return equal_occupancy();
    }

    // Per-geminal occupation n_k = 2 * sum_{i: cs_cfg[i][gi]==k} c_i^2 over the
    // ground-state eigenvector c (column 0 of H after C_DSYEV).
    std::vector<std::vector<double>> free_of(U);
    for (int gi = 0; gi < U; gi++) {
        const int wg = geminal_width(gi);
        std::vector<double> occ_g(wg, 0.0);
        for (int k = 0; k < wg; ++k) {
            double sum_sq = 0.0;
            for (int i = 0; i < N; i++)
                if (cs_cfg[i][gi] == k) sum_sq += H[i] * H[i];
            occ_g[k] = 2.0 * sum_sq;
        }
        // Weak-coupling override: pair localized on ref_slot.
        if (fix_unit[gi]) {
            const int k_pair = ref_slot(gi);
            for (int k = 0; k < wg; ++k) occ_g[k] = constants::FON_BOUNDARY_EPS;
            occ_g[k_pair] = 2.0 - (wg - 1) * constants::FON_BOUNDARY_EPS;
        }
        // eps = FON_BOUNDARY_EPS: the budget 2 - eps keeps the dependent occupation
        // n_{w-1} = 2 - sum >= eps.
        std::vector<double> free_g(occ_g.begin(), occ_g.begin() + (wg - 1));
        std::vector<double> lb(wg - 1, constants::FON_BOUNDARY_EPS);
        simplex::simplex_project(free_g, lb, 2.0 - constants::FON_BOUNDARY_EPS);
        free_of[gi] = std::move(free_g);
    }
    const std::vector<double> fon = per_cell(free_of);

    if (narrate && report::reports(4)) {
        outfile->Printf("  [CI-INIT] iter=%d result: FON =", iteration);
        for (double v : fon) outfile->Printf(" %.10f", v);
        outfile->Printf("\n");
    }

    return fon;
}

}  // namespace reks
}  // namespace psi
