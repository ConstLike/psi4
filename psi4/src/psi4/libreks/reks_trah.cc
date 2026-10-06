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

#include "reks_gradient_engine.h"
#include "reks_math.h"
#include "reks_objectives.h"
#include "reks_report.h"
#include "reks_report_level.h"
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
                             const std::array<double, studio::kMaxGen>& fon_lower,
                             const studio::Cassette& sa_cassette, const studio::Reel& reel) {
    double norm_sq = 0.0;
    for (const auto& blk : fon_blocks) {
        if (blk.count == 0) continue;
        const double lo = fon_lower[blk.gen] >= 0.0 ? fon_lower[blk.gen] : 0.0;
        const auto g = REKSGradientEngine::compute_fon_gradient(blk.s, blk.gen, sa_cassette,
                                                                reel.fon_state[blk.s], reel.E_L);
        const auto fon = fon_vector(reel, sa_cassette, blk.s, blk.gen);
        for (int k = 0; k < blk.count; ++k) {
            const bool locked = (fon[k] >= 2.0 - 1e-8 && g[k] < 0.0) || (fon[k] <= lo + 1e-8 && g[k] > 0.0);
            if (!locked) norm_sq += g[k] * g[k];
        }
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

void TrahDriver::configure() {
    state_ = TRAHState();
    state_.trust_radius = 0.1;
    read_boundary_trap_ = false;
}

void TrahDriver::step(TrahStepContext& ctx) {
    timer_on("REKS: combined_step");
    ScopedStage _ss_cs(ctx.stage, "combined_step");

    const auto& cass = ctx.sa_cassette;
    auto& reel = ctx.reel;
    const auto& active = ctx.active;
    const int iter = ctx.iteration;
    bool read_guess = ctx.read_guess;

    int n_act = static_cast<int>(active.size());
    int n_rot = n_act * (n_act - 1) / 2;
    // Joint vector [n_rot | FON blocks in lexicographic (s, gen) order]; each block
    // spans [blk.offset, blk.offset + blk.count), and blk.count = sum_g (width_g - 1)
    // over the block's active geminals: the free occupations, geminal-major and
    // component-ascending, the dependent n[width-1] = 2 - sum not being a DOF.
    std::vector<studio::FonBlock> blocks = ctx.fon_blocks;
    int N = n_rot;
    for (auto& blk : blocks) { blk.offset = N; N += blk.count; }
    // Per-generation FON floor: REKS_<G>_FON if set (>= 0), else open lower 0.
    // Floors are uniform across sectors, so they key on generation only.
    auto fon_floor = [&](int gen) {
        return ctx.fon_lower[gen] >= 0.0 ? ctx.fon_lower[gen] : 0.0;
    };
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
            const std::string chan = studio::fon_channel_name(blk.gen, blk.s);
            const auto& gem = cass.geminals_active(blk.s, blk.gen);
            for (size_t k = 0; k < gem.size(); ++k) {
                const auto& fon = reel.fon_state[blk.s].layers[blk.gen][gem[k]];
                const int w = cass.geminal_width(gem[k]);
                outfile->Printf(" %s-FON%zu=(", chan.c_str(), k);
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
        const auto& sa_gem0 = cass.geminals_active_gen(0);
        // Equal-occupancy seed of the SA sector's generation 0: n_j = 2 / width,
        // the centroid of the 2-electron simplex (1.0, 1.0 at width 2).
        auto seed_gen0_equal_occupancy = [&]() {
            for (int g : sa_gem0) {
                const int w = cass.geminal_width(g);
                const auto centroid = simplex::simplex_centroid(w);
                for (int j = 0; j < w; ++j) reel.fon_state[sa_s].layers[0][g].n[j] = centroid[j];
            }
        };
        if (read_guess && !read_boundary_trap_) {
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
        } else if (read_guess && read_boundary_trap_) {
            // READ boundary trap escape: prev step was zero (KKT + g_orb=0), so
            // reset to equal occupancy and let TRAH explore the full landscape.
            seed_gen0_equal_occupancy();
            read_boundary_trap_ = false;
            read_guess = false;
            ctx.clear_read_guess = true;
            if (reports(4)) {
                auto ci_fon = fon_init_from_ci(sa_s, cass, reel.E_L, iter);
                outfile->Printf("  [TRAH] iter=%d BOUNDARY TRAP ESCAPE: CI-init FON (raw):", iter);
                for (size_t k = 0; k < ci_fon.size(); ++k) outfile->Printf(" %.6f", ci_fon[k]);
                outfile->Printf(" -> reset to equal occupancy (explore full landscape)\n");
            }
        } else {
            // Cold path: CI-init from noisy early E_L is unreliable; start at
            // equal occupancy and let the gradients find the FON.
            seed_gen0_equal_occupancy();
            if (reports(4)) {
                auto ci_fon = fon_init_from_ci(sa_s, cass, reel.E_L, iter);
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

    // Joint gradient + Hessian, one FON block per active (sector, generation).
    auto gh = REKSGradientEngine::compute(F_gen, reel, cass, reel.F_MO_arows_a_L, reel.F_MO_arows_b_L,
                                          reel.E_L, reel.C_L, active, reports(4), &hess_eri, ctx.x_alpha,
                                          &hess_xc);

    // Engine and host must agree on the joint-vector length.
    if (gh.N != N)
        throw PSIEXCEPTION(
            "combined_step: gradient engine joint size " + std::to_string(gh.N) +
            " != combined_step joint size " + std::to_string(N) +
            "; engine/host FON layout mismatch.");

    // IPR penalty Hessian (gradient already routed through F_gen).
    ctx.ipr_hessian(gh.H, N);

    if (ctx.ipr_report) {
        double g_orb_max = 0.0;
        for (int i = 0; i < n_rot; ++i)
            g_orb_max = std::max(g_orb_max, std::abs(gh.g[i]));
        ctx.ipr_report(g_orb_max);
    }

    // x_current = [kappa=0..., FON blocks in (s, gen) order...].
    std::vector<double> x_current(N, 0.0);
    for (const auto& blk : blocks) {
        const auto fv = fon_vector(reel, cass, blk.s, blk.gen);
        for (int k = 0; k < blk.count; ++k) x_current[blk.offset + k] = fv[k];
    }

    // Bounds: kappa in [-max_kappa, max_kappa]; FON in [fon_floor(gen), 2].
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
            upper[blk.offset + k] = 2.0;
        }
    }

    // KKT elimination: zero gradient/row/col for boundary-locked FON;
    // prevents phantom leakage through H_of into other variables. Each
    // generation honours its own lower bound (e.g. the REKS_M_FON floor on m).
    for (const auto& blk : blocks) {
        const std::string chan = studio::fon_channel_name(blk.gen, blk.s);
        for (int k = 0; k < blk.count; ++k) {
            int idx = blk.offset + k;
            double fon_k = x_current[idx];
            double g_fon_k = gh.g[idx];
            bool locked_upper = (fon_k >= upper[idx] - 1e-8) && (g_fon_k < 0);
            bool locked_lower = (fon_k <= lower[idx] + 1e-8) && (g_fon_k > 0);
            if (locked_upper || locked_lower) {
                gh.g[idx] = 0.0;
                for (int j = 0; j < N; ++j) {
                    gh.H[idx * N + j] = 0.0;
                    gh.H[j * N + idx] = 0.0;
                }
                gh.H[idx * N + idx] = 1.0;
                if (reports(4)) {
                    outfile->Printf("  [TRAH] iter=%d KKT-eliminate %sfon%d (f=%.6f, g=%+.6f)\n",
                                    iter, chan.c_str(), k, fon_k, g_fon_k);
                }
            }
        }
    }

    // Same-role inter-geminal rotations: zero gradient and couplings, unit diagonal.
    {
        const auto aa_frozen = ctx.aa_frozen();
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
                // Hmm' = V |Lambda| V^T; V[k*nm + i] = k-th component of eigenvector i.
                for (int a = 0; a < nm; ++a)
                    for (int b = 0; b < nm; ++b) {
                        double h = 0.0;
                        for (int i = 0; i < nm; ++i)
                            h += evecs[a * nm + i] * std::abs(evals[i]) * evecs[b * nm + i];
                        gh.H[min_set[a] * N + min_set[b]] = h;
                    }
                if (reports(4)) {
                    outfile->Printf("  [TRAH] iter=%d minimization block concave, |H| applied; evals:", iter);
                    for (double ev : evals) outfile->Printf(" %+.4e", ev);
                    outfile->Printf("\n");
                }
            }
        }
    }

    // Trust radius from the previous step's residual prediction: the KKT-reduced
    // gradient is the residual the step solver drives to zero.
    const double gnorm_sq = C_DDOT(N, gh.g.data(), 1, gh.g.data(), 1);
    if (state_.initialized) {
        TrustRegionSolver::update_trust_radius(gnorm_sq, state_);
        if (reports(4)) {
            outfile->Printf("  [TRAH] iter=%d |g|^2 prev=%.3e pred=%.3e now=%.3e rho=%8.4f TR=%.4f\n",
                            iter, state_.prev_gnorm_sq, state_.prev_pred_gnorm_sq, gnorm_sq,
                            state_.prev_rho, state_.trust_radius);
        }
    }

    auto step_result = TrustRegionSolver::compute_step(gh.g, gh.H, lower, upper, x_current, state_);

    if (reports(4) && step_result.n_active_bounds > 0) {
        outfile->Printf("  [AUTOPILOT] iter=%d BOUNDS: %d vars clamped.", iter, step_result.n_active_bounds);
        for (const auto& blk : blocks) {
            const std::string chan = studio::fon_channel_name(blk.gen, blk.s);
            for (int k = 0; k < blk.count; ++k) {
                int idx = blk.offset + k;
                double fon = x_current[idx];
                double s_fon = step_result.step[idx];
                double fon_new = fon + s_fon;
                if (std::abs(s_fon) < 1e-12 && (fon >= 2.0 - 1e-8 || fon <= 1e-8)) {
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

    // READ boundary trap: zero step + all-FON KKT-locked = wrong basin.
    if (read_guess && !state_.initialized) {
        double step_norm_trap = 0.0;
        for (int i = 0; i < N; ++i) step_norm_trap += step_result.step[i] * step_result.step[i];
        step_norm_trap = std::sqrt(step_norm_trap);
        if (step_norm_trap < 1e-10) {
            read_boundary_trap_ = true;
            // Do NOT mark initialized; CI-init must re-run.
            if (reports(4)) {
                outfile->Printf(
                    "  [TRAH] iter=%d BOUNDARY TRAP DETECTED: ||step||=%.2e, "
                    "will restart FON via CI-init on next iteration\n",
                    iter, step_norm_trap);
            }
            timer_off("REKS: combined_step");
            return;
        }
    }

    // Store |g|^2 and its step-predicted value after the step.
    state_.initialized = true;
    state_.prev_gnorm_sq = gnorm_sq;
    state_.prev_pred_gnorm_sq = step_result.pred_gnorm_sq;

    // Decompose the quadratic model -dE = -(g^T s + 0.5 s^T H s) by subspace block:
    // orb (rotation block), one FON term per (sector, generation) block (its own
    // diagonal block), and one orbital x FON cross term per block (s_orb^T H_of
    // s_fon). Cross-block FON x FON entries are identically zero (block-diagonal
    // Hessian).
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
    }

    // Apply FON step, one block per (sector, generation): fon_post = clamp(fon_pre
    // + step, [0,2]). Margin guard caps the first entry into the margin zone at
    // +/- fon_bnd_margin from a bound; once inside, small steps reach it naturally.
    constexpr double fon_bnd_margin = 1e-8;
    std::vector<std::vector<double>> fon_pre(blocks.size()), fon_post(blocks.size());
    for (size_t bi = 0; bi < blocks.size(); ++bi) {
        const auto& blk = blocks[bi];
        fon_pre[bi].resize(blk.count);
        fon_post[bi].resize(blk.count);
        for (int k = 0; k < blk.count; ++k) {
            fon_pre[bi][k] = x_current[blk.offset + k];
            double new_fon = fon_pre[bi][k] + step_result.step[blk.offset + k];
            new_fon = std::max(0.0, std::min(2.0, new_fon));
            if (new_fon >= 2.0 - fon_bnd_margin && fon_pre[bi][k] < 2.0 - fon_bnd_margin) {
                new_fon = 2.0 - fon_bnd_margin;
            }
            if (new_fon <= fon_bnd_margin && fon_pre[bi][k] > fon_bnd_margin) {
                new_fon = fon_bnd_margin;
            }
            fon_post[bi][k] = new_fon;
        }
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
                const std::string chan = studio::fon_channel_name(blk.gen, blk.s);
                int k = 0;
                for (int g : cass.geminals_active(blk.s, blk.gen)) {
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
            const auto orbs = cass.geminal_orbital_span(cass.geminals_active_gen(0)[k]);
            int p = orbs[0], q = orbs[1];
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
