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

#include "reks_trah.h"

#include "reks_fon_solver.h"
#include "reks_fon_step.h"
#include "reks_gradient_engine.h"
#include "reks_math.h"
#include "reks_objectives.h"
#include "reks_report.h"
#include "reks_report_level.h"
#include "reks_scf.h"
#include "reks_simplex.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

namespace psi {
namespace reks {

using report::reports;

double kkt_fon_gradient_norm(const std::vector<studio::FonBlock>& fon_blocks,
                             const std::array<double, studio::kMaxGen>& fon_lower, double fon_margin,
                             const studio::Cassette& sa_cassette, const studio::Reel& reel) {
    double norm_sq = 0.0;
    for (const auto& blk : fon_blocks) {
        if (blk.count == 0) continue;
        const double lo = fon_lower_bound(fon_lower[blk.gen], fon_margin);
        const auto g = REKSGradientEngine::compute_fon_gradient(blk.s, blk.gen, sa_cassette,
                                                                reel.fon_state[blk.s], reel.E_L);
        const auto fon = fon_vector(reel, sa_cassette, blk.s, blk.gen);
        std::vector<double> y;
        const double r =
            fon_projected_step(fon, g, fon_block_specs(sa_cassette, blk.s, blk.gen, lo, 2.0 - fon_margin), y);
        norm_sq += r * r;
    }
    return std::sqrt(norm_sq);
}

void rotate_active_columns(Matrix& Ca, int Ncore, int n_act, const Matrix& U, SharedMatrix& scratch) {
    const int nso = Ca.rowspi()[0];
    const int nmo = Ca.colspi()[0];
    if (!scratch) scratch = std::make_shared<Matrix>("trah Ca_act_rot", nso, n_act);
    double** Cp = Ca.pointer(0);
    double** Rp = scratch->pointer(0);
    C_DGEMM('N', 'N', nso, n_act, n_act, 1.0, &Cp[0][Ncore], nmo, U.pointer(0)[0], n_act, 0.0,
            Rp[0], n_act);
    for (int mu = 0; mu < nso; ++mu) C_DCOPY(n_act, Rp[mu], 1, &Cp[mu][Ncore], 1);
}

std::vector<double> environment_hessian(EnvFrame frame, const studio::Cassette& sa_cassette,
                                        const studio::Reel& reel, const std::vector<studio::FonBlock>& blocks,
                                        int N, const std::vector<char>& skip, double* asymmetry) {
    const int n_act = frame.n_active;
    const int n_rot = n_act * (n_act - 1) / 2;
    const int n_fon = N - n_rot;

    // df_i/dn_v = sum_L (dC_L/dn_v) (n^a_Li + n^b_Li), rows in joint-vector order.
    frame.n_fon = n_fon;
    frame.df.assign(static_cast<size_t>(n_fon) * n_act, 0.0);
    for (const auto& blk : blocks) {
        const auto wd = REKSGradientEngine::accumulate_weight_derivs(
            blk.s, blk.gen, sa_cassette.geminals_active(blk.s, blk.gen), sa_cassette, reel.fon_state[blk.s]);
        for (int k = 0; k < blk.count; ++k) {
            const double* dC = wd.dC_row(k);
            double* df = frame.df.data() + static_cast<size_t>(blk.offset - n_rot + k) * n_act;
            for (int L : sa_cassette.microstates_active) {
                if (dC[L] == 0.0) continue;
                const auto& m = sa_cassette.microstate(L);
                for (int i = 0; i < n_act; ++i) df[i] += dC[L] * (m.alpha[i] + m.beta[i]);
            }
        }
    }

    std::vector<std::pair<int, int>> rot_pairs;
    rot_pairs.reserve(static_cast<size_t>(n_rot));
    for (int p = 0; p < n_act; ++p)
        for (int q = p + 1; q < n_act; ++q) rot_pairs.emplace_back(p, q);

    // Coordinates with a density: all but the skipped ones.
    std::vector<int> kept;
    for (int a = 0; a < N; ++a)
        if (!skip[a]) kept.push_back(a);
    const int n_kept = static_cast<int>(kept.size());

    const double* f = frame.f_occ.data() + frame.Ncore;
    std::vector<double> A(static_cast<size_t>(n_act) * n_act);
    const EnvRows resp = env_response(
        frame, n_kept,
        [&](int c) {
            const int a = kept[c];
            std::fill(A.begin(), A.end(), 0.0);
            if (a < n_rot) {
                const auto [p, q] = rot_pairs[a];
                A[static_cast<size_t>(p) * n_act + q] = A[static_cast<size_t>(q) * n_act + p] = f[q] - f[p];
            } else {
                const double* df = frame.df.data() + static_cast<size_t>(a - n_rot) * n_act;
                for (int i = 0; i < n_act; ++i) A[static_cast<size_t>(i) * n_act + i] = df[i];
            }
            return frame.active_density(A);
        },
        frame.Ncore, n_act);

    std::vector<double> H(static_cast<size_t>(N) * N, 0.0);
    for (int c = 0; c < n_kept; ++c) {
        const int b = kept[c];
        double** R = resp.rows[c]->pointer(0) + frame.Ncore;
        for (int a : kept) {
            if (a < n_rot) {
                const auto [p, q] = rot_pairs[a];
                H[static_cast<size_t>(a) * N + b] = 2.0 * (R[q][p] - R[p][q]);
            } else {
                H[static_cast<size_t>(a) * N + b] = resp.fon[c][a - n_rot];
            }
        }
    }
    for (int a = 0; a < N; ++a)
        for (int b = a + 1; b < N; ++b) {
            if (asymmetry)
                *asymmetry = std::max(*asymmetry,
                                      std::abs(H[static_cast<size_t>(a) * N + b] - H[static_cast<size_t>(b) * N + a]));
            const double s = 0.5 * (H[static_cast<size_t>(a) * N + b] + H[static_cast<size_t>(b) * N + a]);
            H[static_cast<size_t>(a) * N + b] = s;
            H[static_cast<size_t>(b) * N + a] = s;
        }
    return H;
}

void TrahDriver::configure() {
    state_ = TRAHState();
    state_.trust_radius = 0.1;
    nc_step_ = false;
}

void TrahDriver::reset_history() {
    // Clears the previous-step record; no predicted reduction is carried over.
    state_.prev_energy = 0.0;
    state_.prev_gnorm_sq = 0.0;
    state_.prev_pred_gnorm_sq = 0.0;
    state_.prev_pred_orb = 0.0;
    state_.prev_pred_fon.clear();
    state_.prev_pred_cross.clear();
    state_.prev_pred_energy_decrease = 0.0;
    state_.prev_nc_step = false;
}

void TrahDriver::step(TrahStepContext& ctx) {
    timer_on("REKS: combined_step");
    ScopedStage _ss_cs(ctx.stage, "combined_step");

    const auto& cass = ctx.sa_cassette;
    auto& reel = ctx.reel;
    const auto& active = ctx.active;
    const int iter = ctx.iteration;
    const bool read_guess = ctx.read_guess;

    int n_act = static_cast<int>(active.size());
    int n_rot = n_act * (n_act - 1) / 2;
    // Joint vector [n_rot | FON blocks in lexicographic (s, gen) order]; each block
    // spans [blk.offset, blk.offset + blk.count), and blk.count = sum_g (width_g - 1)
    // over the block's active geminals: the free occupations, geminal-major and
    // component-ascending, the dependent n[width-1] = 2 - sum not being a DOF.
    std::vector<studio::FonBlock> blocks = ctx.fon_blocks;
    int N = n_rot;
    for (auto& blk : blocks) { blk.offset = N; N += blk.count; }
    // FON box [fon_floor(gen), fon_ceiling]: floor = fon_lower_bound(REKS_<G>_FON, margin);
    // ceiling = 2 - margin. Floors depend on generation only.
    auto fon_floor = [&](int gen) { return fon_lower_bound(ctx.fon_lower[gen], ctx.fon_margin); };
    const double fon_ceiling = 2.0 - ctx.fon_margin;
    // SA-sector and gen 0 (n, PPS) FON count.
    const int sa_s = cass.sector();
    const int n_fon = static_cast<int>(cass.geminals_active_gen(0).size());

    if (reports(4) && iter <= 2) {
        int n_sa = ctx.n_sa_microstates;
        std::string fon_counts;
        for (const auto& blk : blocks)
            fon_counts += " " + studio::fon_channel_name(blk.gen, blk.s) +
                          "fon=" + std::to_string(blk.count);
        outfile->Printf("  [COMBINED_STEP] entry iter=%d  n_act=%d n_rot=%d%s n_sa=%d N=%d\n",
                        iter, n_act, n_rot, fon_counts.c_str(), n_sa, N);
        outfile->Printf("  [COMBINED_STEP]   trah_state_.initialized=%d trust_radius=%.6f\n",
                        state_.initialized ? 1 : 0, state_.trust_radius);
        outfile->Printf("  [COMBINED_STEP]   guess_Ca_=%s  gvb_diis_active=%d\n",
                        ctx.has_guess_Ca ? "SET" : "nullptr", ctx.gvb_active ? 1 : 0);
        outfile->Printf("  [E_MICRO] iter=%d", iter);
        { int shown = 0;
          for (int L : cass.microstates()) {
              if (shown++ >= 8) break;
              outfile->Printf(" E[%s]=%.6f", report::microstate_label(cass, L).c_str(), reel.E_L[L]);
          } }
        outfile->Printf("\n");
        outfile->Printf("  [C_MICRO] iter=%d", iter);
        { int shown = 0;
          for (int L : cass.microstates()) {
              if (shown++ >= 8) break;
              outfile->Printf(" C[%s]=%.6f", report::microstate_label(cass, L).c_str(), reel.C_L[L]);
          } }
        outfile->Printf("\n");
        outfile->Printf("  [FON] iter=%d", iter);
        for (const auto& blk : blocks) {
            const auto& gem = cass.geminals_active(blk.s, blk.gen);
            const studio::FonFamilies& fam = cass.fon_families(blk.s);
            for (size_t k = 0; k < gem.size(); ++k) {
                const auto& fon = reel.fon_state[blk.s].layers[blk.gen][gem[k]];
                const int w = fam.width(blk.gen, gem[k]);
                outfile->Printf(" %s-FON%zu=(", cass.fon_channel(blk.gen, fam.slot(blk.gen, gem[k]), blk.s).c_str(),
                                k);
                for (int j = 0; j < w; ++j)
                    outfile->Printf("%.8f%s", fon.n[j], j + 1 < w ? ", " : "");
                outfile->Printf(")");
            }
        }
        outfile->Printf("\n");
    }

    // First-call FON seed (gen 0): READ guess kept as-is, else set to the simplex
    // centroid n_j = 2/width (equal occupancy); the CI-Hamiltonian-diag seed is
    // computed for debug print only.
    if (!state_.initialized) {
        // Equal-occupancy seed of the SA sector's generation-0 FON cells: n_j = 2 / width,
        // the centroid of the 2-electron simplex (1.0, 1.0 at width 2).
        auto seed_gen0_equal_occupancy = [&]() {
            const studio::FonFamilies& fam = cass.fon_families(sa_s);
            for (int c : cass.geminals_active(sa_s, 0)) {
                const int w = fam.width(0, c);
                const auto centroid = simplex::simplex_centroid(w);
                for (int j = 0; j < w; ++j) reel.fon_state[sa_s].layers[0][c].n[j] = centroid[j];
            }
        };
        if (read_guess) {
            // FON already holds the restored READ guess; keep as-is.
            if (reports(4)) {
                outfile->Printf(
                    "  [TRAH] iter=%d CI-init SKIPPED: FON restored from READ guess, keeping",
                    iter);
                auto fv = fon_vector(reel, cass, sa_s, 0);
                for (size_t k = 0; k < fv.size(); ++k)
                    outfile->Printf(" %.10f", fv[k]);
                outfile->Printf("\n");
            }
        } else {
            // Cold path: CI-init from noisy early E_L is unreliable; start at
            // equal occupancy and let the gradients find the FON.
            seed_gen0_equal_occupancy();
            if (reports(4)) {
                auto ci_fon = fon_init_from_ci(sa_s, cass.geminals_active(sa_s, 0), cass, reel.E_L, iter);
                outfile->Printf("  [TRAH] iter=%d CI-init FON (raw):", iter);
                for (size_t k = 0; k < ci_fon.size(); ++k) outfile->Printf(" %.6f", ci_fon[k]);
                outfile->Printf(" -> reset to equal occupancy (cold path)\n");
            }
        }
    }

    auto F_gen = ctx.build_F_gen();

    // Active-MO ERI tiles for all canonical pairs p <= q: the 2e part of the
    // act-act orbital Hessian, off the DF backend's half transform or one J-only pass.
    ActiveEriTiles hess_eri;
    if (n_act >= 2) {
        std::vector<std::pair<int, int>> canonical_pairs;
        canonical_pairs.reserve(static_cast<size_t>(n_act) * (n_act + 1) / 2);
        for (int p = 0; p < n_act; ++p)
            for (int q = p; q < n_act; ++q) canonical_pairs.emplace_back(p, q);
        hess_eri = ctx.active_eri(canonical_pairs);
    }
    // XC-kernel block of the act-act Hessian (empty for HF content).
    const std::vector<double> hess_xc = ctx.xc_hessian();
    // Same-role inter-geminal rotations (not stepped).
    const std::vector<char> aa_frozen = ctx.aa_frozen();
    // Environment block over rotations and FON (empty without environment terms). No density for a
    // rotation that is not stepped (its row and column are replaced below) or that joins orbitals of
    // equal occupation (dD/dkappa = 0); the FON locks follow the gradient of the engine and are not
    // known here.
    std::vector<double> hess_env;
    if (EnvFrame frame = ctx.env_frame(); !frame.terms.empty()) {
        ScopedStage _ss_env(ctx.stage, "env_hessian");
        std::vector<char> skip(N, 0);
        {
            const double* f = frame.f_occ.data() + frame.Ncore;
            int r = 0;
            for (int p = 0; p < n_act; ++p)
                for (int q = p + 1; q < n_act; ++q, ++r) skip[r] = aa_frozen[r] || f[p] == f[q];
        }
        const int n_densities = N - static_cast<int>(std::count(skip.begin(), skip.end(), 1));
        double asymmetry = 0.0;
        hess_env = environment_hessian(std::move(frame), cass, reel, blocks, N, skip, &asymmetry);
        if (reports(4)) {
            double largest = 0.0;
            for (double h : hess_env) largest = std::max(largest, std::abs(h));
            outfile->Printf("  [TRAH] iter=%d H_env: %d densities of %d coordinates, max|H_env| = %.3e, "
                            "raw max|H - H^T| = %.3e\n",
                            iter, n_densities, N, largest, asymmetry);
            if (N <= report::kTrahHessianReportDim)
                for (int a = 0; a < N; ++a) {
                    outfile->Printf("  [TRAH] iter=%d H_env:", iter);
                    for (int b = 0; b < N; ++b) outfile->Printf(" %.16e", hess_env[static_cast<size_t>(a) * N + b]);
                    outfile->Printf("\n");
                }
        }
    }

    // Joint gradient + Hessian, one FON block per active (sector, generation).
    auto gh = REKSGradientEngine::compute(F_gen, reel, cass, reel.F_MO_arows_a_L, reel.F_MO_arows_b_L,
                                          reel.E_L, reel.C_L, active, reports(4), &hess_eri, ctx.x_alpha,
                                          &hess_xc, &hess_env);

    // Engine and host must agree on the joint-vector length.
    if (gh.N != N)
        throw PSIEXCEPTION(
            "combined_step: gradient engine joint size " + std::to_string(gh.N) +
            " != combined_step joint size " + std::to_string(N) +
            "; engine/host FON layout mismatch.");

    // x_current = [kappa=0..., FON blocks in (s, gen) order...].
    std::vector<double> x_current(N, 0.0);
    for (const auto& blk : blocks) {
        const auto fv = fon_vector(reel, cass, blk.s, blk.gen);
        for (int k = 0; k < blk.count; ++k) x_current[blk.offset + k] = fv[k];
    }

    // Bounds: kappa in [-max_kappa, max_kappa]; FON in [fon_floor(gen), fon_ceiling].
    double max_kappa = 0.3;
    std::vector<double> lower(N), upper(N);
    for (int i = 0; i < n_rot; ++i) {
        lower[i] = -max_kappa;
        upper[i] = max_kappa;
    }
    for (const auto& blk : blocks) {
        const double lo = fon_floor(blk.gen);
        for (int k = 0; k < blk.count; ++k) {
            lower[blk.offset + k] = lo;
            upper[blk.offset + k] = fon_ceiling;
        }
    }

    // KKT elimination: a FON on a bound with the gradient pushing outward gets g = 0, zero
    // Hessian row/column and unit diagonal, so it does not couple into other variables.
    std::vector<char> fon_locked(N, 0);
    for (const auto& blk : blocks) {
        const std::string chan = studio::fon_channel_name(blk.gen, blk.s);
        for (int k = 0; k < blk.count; ++k) {
            int idx = blk.offset + k;
            double fon_k = x_current[idx];
            double g_fon_k = gh.g[idx];
            bool locked_upper = (fon_k >= upper[idx] - kFacetWindow) && (g_fon_k < 0);
            bool locked_lower = (fon_k <= lower[idx] + kFacetWindow) && (g_fon_k > 0);
            if (locked_upper || locked_lower) {
                fon_locked[idx] = 1;
                freeze_coordinate(gh.g, gh.H, N, idx);
                if (reports(4)) {
                    outfile->Printf("  [TRAH] iter=%d KKT-eliminate %sfon%d (f=%.6f, g=%+.6f)\n",
                                    iter, chan.c_str(), k, fon_k, g_fon_k);
                }
            }
        }
    }

    // Sum facet of a wide geminal (sum of its free occupations at fon_ceiling, i.e. the dependent
    // occupation at its bound) with the gradient pushing outward (mean_F g < 0 over the free coordinates F
    // not locked above): the step is restricted to the facet. With u = 1_F / sqrt(|F|) and P = I - u u^T on F,
    //   g <- P g,   H <- P H P + u u^T,
    // so the normal component of the Newton step vanishes and couplings leak only within the facet.
    for (const auto& blk : blocks) {
        for (const auto& spec : fon_block_specs(cass, blk.s, blk.gen, fon_floor(blk.gen), fon_ceiling, blk.offset)) {
            if (spec.width < 2) continue;
            std::vector<int> F;
            double sum = 0.0, g_mean = 0.0;
            for (int c = 0; c < spec.width; ++c) {
                const int idx = spec.offset + c;
                sum += x_current[idx];
                if (!fon_locked[idx]) F.push_back(idx);
            }
            if (F.empty() || spec.budget - sum > kFacetWindow) continue;
            for (int idx : F) g_mean += gh.g[idx];
            g_mean /= static_cast<double>(F.size());
            if (g_mean >= 0.0) continue;
            restrict_to_sum_facet(gh.g, gh.H, N, F);
            if (reports(4))
                outfile->Printf("  [TRAH] iter=%d KKT-eliminate %s sum facet at offset %d (sum=%.6f, mean g=%+.6f)\n",
                                iter, studio::fon_channel_name(blk.gen, blk.s).c_str(), spec.offset, sum, g_mean);
        }
    }

    // Same-role inter-geminal rotations: zero gradient and couplings, unit diagonal.
    {
        int n_rot_frozen = 0;
        for (int i = 0; i < n_rot; ++i) {
            if (!aa_frozen[i]) continue;
            ++n_rot_frozen;
            gh.g[i] = 0.0;
            for (int j = 0; j < N; ++j) {
                gh.H[i * N + j] = 0.0;
                gh.H[j * N + i] = 0.0;
            }
            gh.H[i * N + i] = 1.0;
        }
        if (reports(4) && n_rot_frozen > 0 && iter <= 2)
            outfile->Printf("  [COMBINED_STEP] iter=%d same-role projection: %d of %d rotations fixed\n",
                            iter, n_rot_frozen, n_rot);
    }

    // Two kinds of variables share the joint step. A geminal's own degrees of freedom
    // -- its intra-pair rotation and its occupations -- are minimized (the pair
    // function is variational), while the inter-pair rotations seek a stationary
    // point: the symmetry-adapted ensemble is a saddle along them. The block of the
    // minimization set is rebuilt from |lambda| of its own spectrum, so a concave
    // direction there (the cold-start centroid n = 1 sits on a maximum of E(n), the
    // bonding/antibonding rotation far from the pair's optimum) is walked down, and
    // the joint solve follows only the inter-pair modes to their stationary value.
    // v_nc: lowest eigenvector of the concave minimization block, embedded in the joint vector;
    // H_true: the joint Hessian before the |lambda| rebuild.
    double lam_nc = 0.0;
    std::vector<double> v_nc, H_true;
    {
        std::vector<int> unit_of(n_act, -1);
        const auto& gem0 = cass.geminals_active_gen(0);
        for (int u = 0; u < static_cast<int>(gem0.size()); ++u)
            for (int orb : cass.geminal_orbital_span(gem0[u])) unit_of[orb] = u;
        std::vector<int> min_set;
        {
            int r = 0;
            for (int i = 0; i < n_act; ++i)
                for (int j = i + 1; j < n_act; ++j, ++r)
                    if (unit_of[i] >= 0 && unit_of[i] == unit_of[j]) min_set.push_back(r);
        }
        for (int i = n_rot; i < N; ++i) min_set.push_back(i);
        const int nm = static_cast<int>(min_set.size());
        if (nm > 0) {
            std::vector<double> Hmm(static_cast<size_t>(nm) * nm), evals, evecs;
            for (int a = 0; a < nm; ++a)
                for (int b = 0; b < nm; ++b) Hmm[a * nm + b] = gh.H[min_set[a] * N + min_set[b]];
            lapack_diagonalize(Hmm.data(), nm, evals, evecs);
            if (evals.front() < 0.0) {
                H_true = gh.H;
                // Hmm' = V |Lambda| V^T; V[k*nm + i] = k-th component of eigenvector i.
                for (int a = 0; a < nm; ++a)
                    for (int b = 0; b < nm; ++b) {
                        double h = 0.0;
                        for (int i = 0; i < nm; ++i)
                            h += evecs[a * nm + i] * std::abs(evals[i]) * evecs[b * nm + i];
                        gh.H[min_set[a] * N + min_set[b]] = h;
                    }
                lam_nc = evals.front();
                v_nc.assign(N, 0.0);
                for (int a = 0; a < nm; ++a) v_nc[min_set[a]] = evecs[a * nm];
                if (reports(4)) {
                    outfile->Printf("  [TRAH] iter=%d minimization block concave, |H| applied; evals:", iter);
                    for (double ev : evals) outfile->Printf(" %+.4e", ev);
                    outfile->Printf("\n");
                }
            }
        }
    }

    // Trust radius from the previous step's residual prediction: the KKT-reduced
    // gradient is the residual the step solver drives to zero. A step along negative
    // curvature leaves a stationary point downhill, where the residual grows by design:
    // it is judged by the energy, rho = (E_prev - E_now) / predicted energy decrease.
    const double gnorm_sq = C_DDOT(N, gh.g.data(), 1, gh.g.data(), 1);
    const double e_now = scf::compute_E_SA(cass, reel.E_L, reel.C_L);
    if (state_.initialized) {
        if (!state_.prev_nc_step)
            TrustRegionSolver::update_trust_radius(gnorm_sq, state_);
        else if (state_.prev_pred_energy_decrease > 0.0)
            TrustRegionSolver::update_trust_radius_rho(
                (state_.prev_energy - e_now) / state_.prev_pred_energy_decrease, state_);
        if (reports(4)) {
            outfile->Printf("  [TRAH] iter=%d |g|^2 prev=%.3e pred=%.3e now=%.3e rho=%8.4f TR=%.4f\n",
                            iter, state_.prev_gnorm_sq, state_.prev_pred_gnorm_sq, gnorm_sq,
                            state_.prev_rho, state_.trust_radius);
        }
    }

    auto step_result = TrustRegionSolver::compute_step(gh.g, gh.H, lower, upper, x_current, state_);

    // Negative curvature of the minimization block (trust-region hard case): the true quadratic model
    // falls without bound along v_nc, so the step is filled up to the trust radius along it,
    //   s <- s + sigma tau v_nc,   tau = sqrt(TR^2 - ||s||^2),   sigma = -sign(g . v_nc) (+1 at g . v_nc = 0),
    // tau cut back to the box [lower, upper]. A stationary point that is concave in the minimization
    // block is thereby left instead of returned as converged. A mode whose model gain over the trust
    // radius, |lambda| TR^2 / 2, is below E_CONVERGENCE (a null mode, lambda at roundoff) gives no step.
    nc_step_ = false;
    if (0.5 * std::abs(lam_nc) * state_.trust_radius * state_.trust_radius > ctx.e_convergence && lam_nc < 0.0) {
        auto& s = step_result.step;
        const double tau2 = state_.trust_radius * state_.trust_radius - C_DDOT(N, s.data(), 1, s.data(), 1);
        if (tau2 > 0.0) {
            const double sigma = (C_DDOT(N, gh.g.data(), 1, v_nc.data(), 1) > 0.0) ? -1.0 : 1.0;
            double tau = std::sqrt(tau2);
            for (int i = 0; i < N; ++i) {
                const double d = sigma * v_nc[i];
                if (d > 0.0) tau = std::min(tau, (upper[i] - x_current[i] - s[i]) / d);
                if (d < 0.0) tau = std::min(tau, (lower[i] - x_current[i] - s[i]) / d);
            }
            if (tau > 0.0) {
                for (int i = 0; i < N; ++i) s[i] += sigma * tau * v_nc[i];
                nc_step_ = true;
                step_result.step_on_boundary = true;
                step_result.predicted_decrease =
                    TrustRegionSolver::predicted_decrease(gh.g.data(), gh.H.data(), s.data(), N);
                step_result.pred_gnorm_sq = TrustRegionSolver::predicted_gnorm_sq(gh.g.data(), gh.H.data(), s.data(), N);
                state_.prev_pred_energy_decrease =
                    TrustRegionSolver::predicted_decrease(gh.g.data(), H_true.data(), s.data(), N);
                if (reports(4))
                    outfile->Printf("  [TRAH] iter=%d negative-curvature step: lambda=%+.4e tau=%.4e\n", iter, lam_nc,
                                    tau);
            }
        }
    }

    if (reports(4) && step_result.n_active_bounds > 0) {
        outfile->Printf("  [AUTOPILOT] iter=%d BOUNDS: %d vars clamped.", iter, step_result.n_active_bounds);
        for (const auto& blk : blocks) {
            const std::string chan = studio::fon_channel_name(blk.gen, blk.s);
            for (int k = 0; k < blk.count; ++k) {
                int idx = blk.offset + k;
                double fon = x_current[idx];
                double s_fon = step_result.step[idx];
                double fon_new = fon + s_fon;
                if (std::abs(s_fon) < 1e-12 &&
                    (fon >= upper[idx] - kFacetWindow || fon <= lower[idx] + kFacetWindow)) {
                    outfile->Printf(" %sfon%d=%.4f(clamped,delta=0)", chan.c_str(), k, fon);
                } else {
                    outfile->Printf(" %sfon%d=%.4f->%.4f(delta=%+.6f)", chan.c_str(), k, fon, fon_new, s_fon);
                }
            }
        }
        double s_orb_sq = 0.0, s_fon_sq = 0.0;
        for (int i = 0; i < n_rot; ++i) s_orb_sq += step_result.step[i] * step_result.step[i];
        for (int c = n_rot; c < N; ++c) s_fon_sq += step_result.step[c] * step_result.step[c];
        double s_total = std::sqrt(s_orb_sq + s_fon_sq);
        outfile->Printf(" orb_frac=%.4f\n", s_total > 1e-15 ? std::sqrt(s_orb_sq) / s_total : 0.0);
    }

    // Store |g|^2 and its step-predicted value after the step.
    state_.initialized = true;
    state_.prev_gnorm_sq = gnorm_sq;
    state_.prev_pred_gnorm_sq = step_result.pred_gnorm_sq;

    // Decompose the quadratic model -dE = -(g^T s + 0.5 s^T H s) by subspace block:
    // orb (rotation block), one FON term per (sector, generation) block (its own
    // diagonal block), and one orbital x FON cross term per block (s_orb^T H_of
    // s_fon). FON x FON entries between different blocks (nonzero only with
    // environment terms) enter none of these parts.
    {
        const auto& s = step_result.step;
        const auto& g = gh.g;
        const auto& H = gh.H;

        double pred_orb = 0.0;
        for (int i = 0; i < n_rot; ++i) {
            pred_orb += g[i] * s[i];
            for (int j = 0; j < n_rot; ++j) {
                pred_orb += 0.5 * s[i] * H[i * N + j] * s[j];
            }
        }

        std::vector<double> pred_fon(blocks.size(), 0.0), pred_cross(blocks.size(), 0.0);
        for (size_t bi = 0; bi < blocks.size(); ++bi) {
            const int b = blocks[bi].offset;
            const int e = b + blocks[bi].count;
            for (int i = b; i < e; ++i) {
                pred_fon[bi] += g[i] * s[i];
                for (int j = b; j < e; ++j) {
                    pred_fon[bi] += 0.5 * s[i] * H[i * N + j] * s[j];
                }
            }
            // Cross orbital-FON predicted-decrease term: debug print only.
            if (reports(4)) {
                for (int i = 0; i < n_rot; ++i) {
                    for (int j = b; j < e; ++j) {
                        pred_cross[bi] += s[i] * H[i * N + j] * s[j];
                    }
                }
            }
        }

        // Sign flip: positive = decrease.
        step_result.pred_orb = -pred_orb;
        state_.prev_pred_orb = step_result.pred_orb;
        step_result.pred_fon.assign(blocks.size(), 0.0);
        step_result.pred_cross.assign(blocks.size(), 0.0);
        state_.prev_pred_fon.assign(blocks.size(), 0.0);
        state_.prev_pred_cross.assign(blocks.size(), 0.0);
        for (size_t bi = 0; bi < blocks.size(); ++bi) {
            step_result.pred_fon[bi]   = -pred_fon[bi];
            step_result.pred_cross[bi] = -pred_cross[bi];
            state_.prev_pred_fon[bi]   = step_result.pred_fon[bi];
            state_.prev_pred_cross[bi] = step_result.pred_cross[bi];
        }
        state_.prev_step_on_boundary = step_result.step_on_boundary;
        state_.prev_nc_step = nc_step_;
        state_.prev_energy = e_now;
    }

    // Apply FON step, one block per (sector, generation): fon_post = P(fon_pre + step), P the
    // projection onto the FON box of the micro-solver (per geminal: free occupations >= fon_floor(gen),
    // their sum <= fon_ceiling); a FON pushed past its bound stops on it.
    std::vector<std::vector<double>> fon_pre(blocks.size()), fon_post(blocks.size());
    for (size_t bi = 0; bi < blocks.size(); ++bi) {
        const auto& blk = blocks[bi];
        fon_pre[bi].resize(blk.count);
        fon_post[bi].resize(blk.count);
        for (int k = 0; k < blk.count; ++k) {
            fon_pre[bi][k] = x_current[blk.offset + k];
            fon_post[bi][k] = fon_pre[bi][k] + step_result.step[blk.offset + k];
        }
        project_fon_blocks(fon_post[bi], fon_block_specs(cass, blk.s, blk.gen, fon_floor(blk.gen), fon_ceiling));
        set_fon_vector(reel, cass, blk.s, blk.gen, fon_post[bi]);
    }

    // Apply orbital rotation Ca <- Ca * exp(K) (antisymmetric K).
    // K is nonzero only in the active x active block, so exp(K) is identity
    // outside it and the rotation only mixes the n_act active columns of Ca.
    // Work the n_act x n_act block directly: O(nso*n_act^2), not O(nso^3).
    if (n_rot > 0) {
        if (!reel.trah_K)
            reel.trah_K = std::make_shared<Matrix>("trah K", n_act, n_act);

        double** Kp = reel.trah_K->pointer(0);
        reel.trah_K->zero();

        int idx = 0;
        double max_kappa = 0.0;
        for (int i = 0; i < n_act; ++i) {
            for (int j = i + 1; j < n_act; ++j) {
                double kappa_ij = step_result.step[idx];
                Kp[i][j] = kappa_ij;
                Kp[j][i] = -kappa_ij;
                if (std::abs(kappa_ij) > max_kappa) max_kappa = std::abs(kappa_ij);
                ++idx;
            }
        }

        reel.trah_K->expm(4, true);  // K_act -> U = exp(K_act)

        rotate_active_columns(*ctx.Ca, ctx.Ncore, n_act, *reel.trah_K, reel.trah_Ca_act_rot);

        if (reports(4)) {
            outfile->Printf("  [TRAH] iter=%d Applied orbital rotation: max|kappa|=%.6f\n", iter, max_kappa);
        }
    }

    if (reports(4)) {
        int it = iter;

        outfile->Printf("  [TRAH] iter=%d\n", it);

        double g_norm = 0.0;
        for (int i = 0; i < N; ++i) g_norm += gh.g[i] * gh.g[i];
        g_norm = std::sqrt(g_norm);

        double step_norm = 0.0;
        for (int i = 0; i < N; ++i) step_norm += step_result.step[i] * step_result.step[i];
        step_norm = std::sqrt(step_norm);

        double step_over_tr = (state_.trust_radius > 1e-15) ? step_norm / state_.trust_radius : 0.0;
        outfile->Printf("  [TRAH] iter=%d ||g||=%10.6f ||step||=%10.6f TR=%6.3f step/TR=%.4f mu=%10.6f pred=%12.8f", it,
                        g_norm, step_norm, state_.trust_radius, step_over_tr, step_result.mu,
                        step_result.predicted_decrease);
        if (step_result.n_active_bounds > 0) outfile->Printf(" bounds=%d", step_result.n_active_bounds);
        outfile->Printf("\n");

        // Step-gradient alignment per subspace (cos=-1 steepest descent, ~0 TR fighting Newton).
        {
            double dot_orb = 0.0, sn_orb = 0.0, gn_orb = 0.0;
            for (int i = 0; i < n_rot; ++i) {
                dot_orb += step_result.step[i] * gh.g[i];
                sn_orb  += step_result.step[i] * step_result.step[i];
                gn_orb  += gh.g[i] * gh.g[i];
            }
            double dot_total = 0.0;
            for (int i = 0; i < N; ++i) dot_total += step_result.step[i] * gh.g[i];
            double denom_orb   = std::sqrt(sn_orb) * std::sqrt(gn_orb);
            double denom_total = step_norm * g_norm;
            outfile->Printf("  [TRAH] iter=%d cos(step,g): total=%+.4f orb=%+.4f", it,
                            denom_total > 1e-15 ? dot_total / denom_total : 0.0,
                            denom_orb   > 1e-15 ? dot_orb   / denom_orb   : 0.0);
            for (const auto& blk : blocks) {
                if (blk.count == 0) continue;
                double dot = 0.0, sn = 0.0, gn = 0.0;
                for (int i = blk.offset; i < blk.offset + blk.count; ++i) {
                    dot += step_result.step[i] * gh.g[i];
                    sn  += step_result.step[i] * step_result.step[i];
                    gn  += gh.g[i] * gh.g[i];
                }
                double denom = std::sqrt(sn) * std::sqrt(gn);
                outfile->Printf(" %sfon=%+.4f", studio::fon_channel_name(blk.gen, blk.s).c_str(),
                                denom > 1e-15 ? dot / denom : 0.0);
            }
            outfile->Printf("\n");
        }

        std::vector<std::string> labels(N);
        {
            int idx = 0;
            for (int i = 0; i < n_act; ++i) {
                for (int j = i + 1; j < n_act; ++j) {
                    labels[idx] = "k(" + std::to_string(active[i]) + "," + std::to_string(active[j]) + ")";
                    ++idx;
                }
            }
            // One label per free occupation: the channel, the geminal's orbital
            // tuple, and -- for a geminal wider than 2, whose free occupations
            // share that tuple -- the component index.
            for (const auto& blk : blocks) {
                int k = 0;
                for (int c : cass.geminals_active(blk.s, blk.gen)) {
                    const int g = cass.fon_families(blk.s).slot(blk.gen, c);
                    const std::string chan = cass.fon_channel(blk.gen, g, blk.s);
                    const auto orbs = cass.geminal_orbital_span(g);
                    std::string tuple = "(";
                    for (int j = 0; j < orbs.size(); ++j)
                        tuple += (j ? "," : "") + std::to_string(active[orbs[j]]);
                    tuple += ")";
                    for (int c = 0; c + 1 < orbs.size(); ++c, ++k)
                        labels[blk.offset + k] =
                            chan + tuple + (orbs.size() > 2 ? "." + std::to_string(c) : "");
                }
            }
        }

        int lw = 0;
        for (const auto& lb : labels) lw = std::max(lw, static_cast<int>(lb.size()));
        lw = std::max(lw, 10);

        outfile->Printf("  [TRAH] iter=%d g = [", it);
        for (int i = 0; i < N; ++i) {
            outfile->Printf(" %10.6f", gh.g[i]);
        }
        outfile->Printf(" ]\n");

        outfile->Printf("  [TRAH] iter=%d H_diag = [", it);
        for (int i = 0; i < N; ++i) {
            outfile->Printf(" %10.6f", gh.H[i * N + i]);
        }
        outfile->Printf(" ]\n");

        outfile->Printf("  [TRAH] iter=%d h_oo_intra:", it);
        for (int k = 0; k < n_fon; ++k) {
            const int g = cass.geminals_active_gen(0)[k];
            const auto orbs = cass.geminal_orbital_span(g);
            const int k0 = cass.strongest_pair_slot(g);
            int p = orbs[k0], q = orbs[k0 + 1];
            int idx = p * (2 * n_act - p - 1) / 2 + (q - p - 1);
            outfile->Printf(" unit%d=%.6f", k, gh.H[idx * N + idx]);
        }
        outfile->Printf("\n");

        if (n_rot > 1) {
            outfile->Printf("  [TRAH] iter=%d step_diag_only = [", it);
            for (int i = 0; i < n_rot; ++i) {
                double hii = gh.H[i * N + i];
                double s_diag = (std::abs(hii) > 1e-15) ? -gh.g[i] / hii : 0.0;
                outfile->Printf(" %+.6f", s_diag);
            }
            outfile->Printf(" ]\n");
            outfile->Printf("  [TRAH] iter=%d step_actual   = [", it);
            for (int i = 0; i < n_rot; ++i) {
                outfile->Printf(" %+.6f", step_result.step[i]);
            }
            outfile->Printf(" ]\n");
        }

        outfile->Printf("  [TRAH] iter=%d h_of_cross:", it);
        for (const auto& blk : blocks) {
            const std::string chan = studio::fon_channel_name(blk.gen, blk.s);
            for (int k = 0; k < blk.count; ++k) {
                int fon_idx = blk.offset + k;
                double max_cross = 0.0;
                for (int r = 0; r < n_rot; ++r) {
                    double v = std::abs(gh.H[r * N + fon_idx]);
                    if (v > max_cross) max_cross = v;
                }
                outfile->Printf(" %sfon%d_max=%.6f", chan.c_str(), k, max_cross);
            }
        }
        outfile->Printf("\n");

        if (!gh.hoo_evals_raw.empty()) {
            outfile->Printf("  [TRAH] iter=%d H_oo evals:", it);
            for (size_t i = 0; i < gh.hoo_evals_raw.size(); ++i) {
                outfile->Printf(" %.6f", gh.hoo_evals_raw[i]);
            }
            outfile->Printf("\n");
        }

        // Per (sector, generation) block: FON-Hessian eigenvalue spectrum, then the block matrix.
        for (size_t bi = 0; bi < gh.fon_blocks.size(); ++bi) {
            const auto& fblk = gh.fon_blocks[bi];
            const std::string chan = studio::fon_channel_name(fblk.gen, fblk.s);
            if (!gh.fon_hess_evals[bi].empty()) {
                outfile->Printf("  [TRAH] iter=%d H_%sf evals:", it, chan.c_str());
                for (double ev : gh.fon_hess_evals[bi]) outfile->Printf(" %.6f", ev);
                outfile->Printf("\n");
            }
            if (gh.fon_hess_block[bi].empty()) continue;
            const int nf  = fblk.count;
            const int off = fblk.offset;
            const std::vector<double>& hblk = gh.fon_hess_block[bi];
            outfile->Printf("  [TRAH] iter=%d H_%sf: %*s", it, chan.c_str(), lw, "");
            for (int j = 0; j < nf; ++j) {
                outfile->Printf(" %*s", lw, labels[off + j].c_str());
            }
            outfile->Printf("\n");
            for (int i = 0; i < nf; ++i) {
                outfile->Printf("  [TRAH] iter=%d H_%sf: %*s", it, chan.c_str(), lw, labels[off + i].c_str());
                for (int j = 0; j < nf; ++j) {
                    outfile->Printf(" %*.6f", lw, hblk[i * nf + j]);
                }
                outfile->Printf("\n");
            }
        }

        if (N <= report::kTrahHessianReportDim) {
            outfile->Printf("  [TRAH] iter=%d H: %*s", it, lw, "");
            for (int j = 0; j < N; ++j) {
                outfile->Printf(" %*s", lw, labels[j].c_str());
            }
            outfile->Printf("\n");
            for (int i = 0; i < N; ++i) {
                outfile->Printf("  [TRAH] iter=%d H: %*s", it, lw, labels[i].c_str());
                for (int j = 0; j < N; ++j) {
                    outfile->Printf(" %.16e", gh.H[i * N + j]);
                }
                outfile->Printf("\n");
            }
        }

        outfile->Printf("  [TRAH] iter=%d kappa:", it);
        for (int i = 0; i < n_rot; ++i) outfile->Printf(" %s=%+.6f", labels[i].c_str(), step_result.step[i]);
        outfile->Printf("\n");

        for (size_t bi = 0; bi < blocks.size(); ++bi) {
            const auto& blk = blocks[bi];
            if (blk.count == 0) continue;
            outfile->Printf("  [TRAH] iter=%d %s-FON:", it, studio::fon_channel_name(blk.gen, blk.s).c_str());
            for (int k = 0; k < blk.count; ++k) {
                int idx = blk.offset + k;
                outfile->Printf(" %s=%.6f%+.6f->%.6f(delta=%+.6f)",
                                labels[idx].c_str(), fon_pre[bi][k], step_result.step[idx],
                                fon_post[bi][k], fon_post[bi][k] - fon_pre[bi][k]);
            }
            outfile->Printf("\n");
        }
    }

    timer_off("REKS: combined_step");
}

}  // namespace reks
}  // namespace psi
