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

#include "reks_gvb_driver.h"

#include "reks_diis_monitors.h"
#include "reks_diis_step.h"
#include "reks_gradient_engine.h"
#include "reks_report_level.h"
#include "reks_scf.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <vector>

namespace psi {
namespace reks {

using report::reports;

void GvbDiisDriver::configure(const GvbDriverConfig& cfg) {
    const DiisConfig& dcfg = cfg.diis;
    gvb_diis_ = GVBDIISEngine(dcfg);
    gvb_diis_.reset();
    gvb_diis_start_ = cfg.start_iteration;
    diis_orb_base_map_damp_ = dcfg.orb_base_map_damp;
    diis_controller_.configure(dcfg);
    diis_controller_.bind(&cfm_adapter_, &orb_adapter_);
    gvb_d_conv_ = cfg.d_convergence;
    gvb_e_conv_ = cfg.e_convergence;
    gvb_gate_d_conv_ = cfg.d_convergence;
    gvb_gate_e_conv_ = cfg.e_convergence;
    gvb_scf_maxiter_ = cfg.maxiter;
    gvb_gate_streak_req_ = cfg.gate_streak;
    cfm_activation_gorb_ = cfg.cfm_activation_gorb;
    activation_gradient_ = cfg.activation_gradient;
    // Energy band = max(e_convergence, model energy decrease of the Newton step at the best iterate).
    outcome_guard_.configure(cfg.e_convergence, dcfg.fon_branch_tol,
                             dcfg.guard_latch_grace, dcfg.restart_budget,
                             dcfg.mon_progress_eps, dcfg.mon_nonmonotone_m);

    // ORBITAL (default; Ionova, I. V.; Carter, E. A. J. Chem. Phys. 1995, 102, 1251;
    // Sethio, D. et al. J. Phys. Chem. A 2024, 128, 2472) vs CFM (Muller, R. P. et al.
    // J. Chem. Phys. 1994, 100, 1226).
    diis_formulation_ = cfg.orbital_formulation ? DIISFormulation::ORBITAL : DIISFormulation::CFM;
    orbital_cap_fired_this_iter_ = false;
    if (diis_formulation_ == DIISFormulation::ORBITAL) {
        if (reports(4)) {
            outfile->Printf("  GVB-DIIS formulation: ORBITAL (Ionova & Carter 1995; Sethio et al. 2024) "
                            "with limit-cycle re-anchored restart\n");
        }
        orbital_diis_ = OrbitalDIISEngine(dcfg);
        orbital_diis_.reset();
        orbital_diis_cum_kappa_.clear();
        Ca_ref_.reset();
    }
}

void GvbDiisDriver::clear_best() {
    gvb_best_gorb_ = -1.0;
    gvb_best_Ca_.reset();
    gvb_best_eps_.reset();
    gvb_best_fons_.clear();
    gvb_best_signs_.clear();
    diis_controller_.arm();
}

void GvbDiisDriver::activate(GvbFockContext& ctx) {
    active_ = true;
    gate_streak_ = 0;
    cfm_adapter_.reset();
    clear_best();
    gvb_landed_iter_ = -1;
    gvb_fock_redefined_ = false;
    outcome_guard_.arm();
    diis_controller_.select(diis_formulation_ == DIISFormulation::ORBITAL);

    if (diis_formulation_ == DIISFormulation::ORBITAL) {
        int nmo_act = ctx.Ca->colspi()[0];
        int n_act = static_cast<int>(ctx.active.size());
        int first_virt = (n_act > 0) ? ctx.active.back() + 1 : ctx.Ncore;
        int n_virt = nmo_act - first_virt;
        orb_adapter_.reset();
        orbital_diis_cum_kappa_.assign(OrbAdapter::n_nonred(ctx.Ncore, n_act, n_virt), 0.0);
        // Activation anchor: Ca_ref_ = Ca, cum_kappa = 0.
        StepContext anchor_ctx;
        anchor_ctx.Ca = &ctx.Ca;
        anchor_ctx.Ca_ref = &Ca_ref_;
        anchor_ctx.cum_kappa = &orbital_diis_cum_kappa_;
        anchor_ctx.Ncore = ctx.Ncore;
        orb_adapter_.anchor_here(anchor_ctx);
        orbital_cap_fired_this_iter_ = false;
    }
}

bool GvbDiisDriver::on_fock(GvbFockContext& ctx) {
    // Activation gate: ORBITAL activates immediately, or after a TRAH warmup with
    // activation_gradient_ once gorb < gorb_thresh; CFM waits for gorb < gorb_thresh unless
    // TRAH is off.
    // f_gen_current: the gate already built this iteration's generalized Fock into F_gen.
    SharedMatrix F_gen;
    bool f_gen_current = false;
    if (!active_ && ctx.iteration >= gvb_diis_start_) {
        bool gate_passes = false;
        double gorb_check = 0.0;
        if (diis_formulation_ == DIISFormulation::ORBITAL && !(activation_gradient_ && ctx.use_trah)) {
            gate_passes = true;
        } else {
            F_gen = ctx.build_F_gen();
            f_gen_current = true;
            gorb_check = orbital_gradient_norm(F_gen->pointer(0), ctx.active, ctx.Ncore, ctx.nmo,
                                               ctx.aa_frozen(), nullptr);
            const double gorb_thresh = cfm_activation_gorb_;
            gate_passes = (gorb_check < gorb_thresh || !ctx.use_trah);
            if (!gate_passes && reports(4)) {
                outfile->Printf("  [GVB-DIIS] iter=%d WAITING: gorb=%.3e > thresh=%.3e\n",
                                ctx.iteration, gorb_check, gorb_thresh);
            }
        }

        if (gate_passes) {
            activate(ctx);
            if (diis_formulation_ == DIISFormulation::ORBITAL) {
                if (reports(4)) {
                    outfile->Printf("  [GVB-DIIS] iter=%d SWITCH: %s -> ORBITAL-DIIS (n_kappa=%d)\n",
                                    ctx.iteration, ctx.use_trah ? "TRAH" : "burn-in",
                                    static_cast<int>(orbital_diis_cum_kappa_.size()));
                }
            } else if (reports(4)) {
                outfile->Printf("  [GVB-DIIS] iter=%d SWITCH: %s -> GVB-DIIS (gorb=%.3e)\n",
                                ctx.iteration, ctx.use_trah ? "TRAH" : "burn-in", gorb_check);
            }
        }
    }

    if (!active_) return false;

    timer_on("REKS: gvb_diis_step");
    // Orbital swaps change MO ordering, invalidating the stored error vectors and the
    // cumulative kappa.
    const bool swap_detected = gvb_diis_had_swaps_;
    gvb_diis_had_swaps_ = false;
    if (swap_detected && reports(4))
        outfile->Printf("  [GVB-DIIS] iter=%d RESET: orbital swap detected\n", ctx.iteration);

    if (!f_gen_current) F_gen = ctx.build_F_gen();

    // Orbital gradient at the current point (= the result of the previous step).
    gvb_diis_gorb_norm_ =
        orbital_gradient_norm(F_gen->pointer(0), ctx.active, ctx.Ncore, ctx.nmo, {}, nullptr);
    gvb_report_gorb_ = gvb_diis_gorb_norm_;

    // Frame handles for restart(); the build inputs are filled before the solve.
    StepContext step_ctx;
    step_ctx.Ca = &ctx.Ca;
    step_ctx.Ca_ref = &Ca_ref_;
    step_ctx.cum_kappa = &orbital_diis_cum_kappa_;
    step_ctx.orb_base_map_damp = diis_orb_base_map_damp_;

    // Fock definition changed: best iterate, guard references and DIIS history belong to the
    // previous objective; re-arm them and restart the base map from the current frame.
    if (gvb_fock_redefined_) {
        gvb_fock_redefined_ = false;
        clear_best();
        outcome_guard_.arm();
        diis_controller_.active()->restart(step_ctx);
        gate_streak_ = 0;
        if (reports(4))
            outfile->Printf("  [DIIS-CTRL] iter=%d FOCK REDEFINED: best iterate and DIIS history "
                            "dropped, base map restarted\n", ctx.iteration);
    }

    // e_sa_cur = SA energy of the current frame;
    // fon_disp = max_{b,i} |fon_cur[b][i] - fon_best[b][i]|, 0 until a best exists.
    const double e_sa_cur = scf::compute_E_SA(ctx.sa_cassette, ctx.reel.E_L, ctx.reel.C_L);
    double fon_disp = 0.0;
    if (gvb_best_gorb_ >= 0.0) {
        const auto fons_cur = capture_fons(ctx.reel, ctx.sa_cassette, ctx.fon_blocks);
        for (size_t b = 0; b < fons_cur.size() && b < gvb_best_fons_.size(); ++b)
            for (size_t i = 0; i < fons_cur[b].size() && i < gvb_best_fons_[b].size(); ++i)
                fon_disp = std::max(fon_disp, std::abs(fons_cur[b][i] - gvb_best_fons_[b][i]));
    }
    outcome_guard_.observe(e_sa_cur, fon_disp);

    // Basin transition: the FON branch moved off the tracked one -- invalidate best (capture
    // re-seeds on the current iterate this iteration) and re-arm detection; the base map
    // restarts from the current frame.
    bool basin_fire = false;
    if (outcome_guard_.basin_transition_fire()) {
        basin_fire = true;
        clear_best();
        outcome_guard_.on_best_invalidated();
        if (reports(4))
            outfile->Printf(
                "  [DIIS-CTRL] iter=%d BASIN TRANSITION #%d: FON branch moved (fon_disp %.3e), "
                "re-baseline from current frame\n",
                ctx.iteration, outcome_guard_.b_fire_count(), fon_disp);
    }

    // Base-map restart at the current frame on a structural event (basin transition, orbital
    // swap) or a CycleMonitor restart (no-progress stall, ORB cap-streak). Once the restart
    // budget is spent the CycleMonitor restart is dropped; structural restarts stay live.
    TrajectoryView traj;
    traj.gorb = gvb_diis_gorb_norm_;
    traj.best_gorb = gvb_best_gorb_;
    traj.cap_fired = orbital_cap_fired_this_iter_;
    traj.energy_descent = outcome_guard_.energy_descent();

    const char* structural = basin_fire ? "basin-transition" : swap_detected ? "orbital-swap" : nullptr;
    MonitorAction cyc = diis_controller_.review(traj);
    if (outcome_guard_.budget_exhausted()) cyc = {};
    if (cyc.restart) outcome_guard_.on_monitor_restart();
    if (structural || cyc.restart) {
        diis_controller_.active()->restart(step_ctx);
        if (reports(4))
            outfile->Printf("  [DIIS-CTRL] iter=%d RESTART_BASE_MAP (%s)\n", ctx.iteration,
                            structural ? structural : cyc.reason);
    }

    // Terminal MAXITER landing: an SCF that exhausts MAXITER unconverged ends on the best
    // iterate; the SCF stops on this iteration, so no step is taken.
    if (ctx.iteration >= gvb_scf_maxiter_ && gvb_diis_gorb_norm_ / ctx.nmo >= gvb_d_conv_ &&
        gvb_best_Ca_ && gvb_best_gorb_ < gvb_diis_gorb_norm_) {
        const double gorb_last = gvb_diis_gorb_norm_;
        ctx.Ca->copy(gvb_best_Ca_);
        ctx.Cb->copy(gvb_best_Ca_);
        ctx.eps->copy(*gvb_best_eps_);
        restore_fons(ctx.reel, ctx.sa_cassette, ctx.fon_blocks, gvb_best_fons_);
        restore_root_signs(ctx.reel, ctx.sa_cassette, ctx.fon_blocks, gvb_best_signs_);
        gvb_landed_iter_ = ctx.iteration;
        if (reports(4))
            outfile->Printf("  [DIIS-CTRL] iter=%d MAXITER: landing on best (gorb %.3e -> %.3e)\n",
                            ctx.iteration, gorb_last, gvb_best_gorb_);
        timer_off("REKS: gvb_diis_step");
        return true;
    }

    // Best-iterate capture (lowest gorb seen this SCF): the landing target.
    const bool captured = !outcome_guard_.refuse_capture() &&
                          (gvb_best_gorb_ < 0.0 || gvb_diis_gorb_norm_ < gvb_best_gorb_);
    if (captured) {
        gvb_best_gorb_ = gvb_diis_gorb_norm_;
        if (!gvb_best_Ca_)
            gvb_best_Ca_ = ctx.Ca->clone();
        else
            gvb_best_Ca_->copy(ctx.Ca);
        if (!gvb_best_eps_)
            gvb_best_eps_ = std::make_shared<Vector>(*ctx.eps);
        else
            gvb_best_eps_->copy(*ctx.eps);
        gvb_best_fons_ = capture_fons(ctx.reel, ctx.sa_cassette, ctx.fon_blocks);
        gvb_best_signs_ = capture_root_signs(ctx.reel, ctx.sa_cassette, ctx.fon_blocks);
    }

    // Solve through the active adapter: build payload + error, store, extrapolate (else base
    // map), apply -- CFM diagonalizes F^opt, ORB accumulates kappa for the deferred expm
    // rotation.
    std::vector<double> gamma_aa, gamma_ca;
    scf::compute_gamma_vectors(ctx.Ncore, static_cast<int>(ctx.active.size()), ctx.reel, ctx.sa_cassette,
                               ctx.x_alpha, ctx.iteration, gamma_aa, gamma_ca);

    std::vector<double> fon_dbg;
    if (reports(4) && diis_formulation_ == DIISFormulation::CFM)
        fon_dbg = fon_vector(ctx.reel, ctx.sa_cassette, ctx.sa_cassette.sector(), 0);

    step_ctx.F_gen             = F_gen;
    step_ctx.curv_diag         = &ctx.reel.curv_diag;
    step_ctx.active_mo_indices = &ctx.active;
    step_ctx.Ncore             = ctx.Ncore;
    step_ctx.nmo               = ctx.nmo;
    step_ctx.gamma_aa          = &gamma_aa;
    step_ctx.gamma_ca          = &gamma_ca;
    step_ctx.SC                = ctx.SC;
    step_ctx.F_reks_MO         = ctx.reel.F_reks_MO;
    step_ctx.reel_F_reks       = ctx.reel.F_reks;
    step_ctx.Fa                = &ctx.Fa;
    step_ctx.Fb                = &ctx.Fb;
    step_ctx.iteration         = ctx.iteration;
    step_ctx.gorb              = gvb_diis_gorb_norm_;
    step_ctx.n_fon_dbg         = fon_dbg.empty() ? nullptr : &fon_dbg;

    StepResult sr = diis_controller_.step(step_ctx);
    if (captured) outcome_guard_.on_capture(e_sa_cur, gvb_best_gorb_, sr.model_decrease);
    orbital_cap_fired_this_iter_ = sr.cap_fired;
    timer_off("REKS: gvb_diis_step");
    return true;
}

void GvbDiisDriver::apply_orbital_rotation(const SharedMatrix& Ca_out, const std::vector<int>& active, int Ncore,
                                           int N) {
    orb_adapter_.apply_rotation(Ca_ref_, Ca_out, orbital_diis_cum_kappa_, active, Ncore, N);
}

double GvbDiisDriver::report_energy(const std::map<std::string, double>& energies, int iteration) {
    const double E_report = energies.at("Total Energy");

    // dE latch: shifts prev <- cur only on the first call of a new iteration.
    if (gvb_gate_E_iter_ != iteration) {
        gvb_gate_dE_valid_ = (gvb_gate_E_iter_ >= 0);
        gvb_gate_E_prev_ = gvb_gate_E_cur_;
        gvb_gate_E_iter_ = iteration;
    }
    gvb_gate_E_cur_ = E_report;
    if (gvb_gate_dE_valid_) gvb_gate_dE_ = E_report - gvb_gate_E_prev_;

    return E_report;
}

void GvbDiisDriver::advance_gate(int iteration, double gate_rms) {
    // Streak advances once per iteration; repeat calls this iteration are no-ops.
    if (gvb_gate_streak_iter_ != iteration) {
        gvb_gate_streak_iter_ = iteration;
        const bool joint =
            gvb_gate_dE_valid_ && std::abs(gvb_gate_dE_) < gvb_gate_e_conv_ && gate_rms < gvb_gate_d_conv_;
        gate_streak_ = joint ? gate_streak_ + 1 : 0;
    }
}

void GvbDiisDriver::set_terminal_report(double gorb) {
    gvb_report_gorb_ = gorb;
}

GvbDiisDriver::Quality GvbDiisDriver::quality(int nmo) const {
    Quality q;
    q.gorb_fro = gvb_report_gorb_;
    q.gorb_rms = q.gorb_fro / nmo;
    q.landings = gvb_landed_iter_ >= 0 ? 1 : 0;
    q.basin_fires = outcome_guard_.b_fire_count();
    q.grazing = (gvb_gate_dE_valid_ && std::abs(gvb_gate_dE_) > 0.1 * gvb_e_conv_) ||
                (q.gorb_rms > 0.1 * gvb_d_conv_);
    return q;
}

void GvbDiisDriver::release() {
    gvb_diis_.reset();
    orbital_diis_.reset();
    gvb_best_Ca_.reset();
    gvb_best_eps_.reset();
    Ca_ref_.reset();
}

}  // namespace reks
}  // namespace psi
