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

#ifndef REKS_DIIS_CONTROLLER_H
#define REKS_DIIS_CONTROLLER_H

#include "reks_diis_config.h"
#include "reks_diis_monitors.h"
#include "reks_diis_adapters.h"

namespace psi {
namespace reks {

/// Owns one CycleMonitor; routes each step to the CFM or ORBITAL adapter chosen by select().
class DiisController {
   public:
    void configure(const DiisConfig& cfg) {
        monitor_ = CycleMonitor(cfg.mon_cycle, cfg.cycle_window, cfg.cycle_cap_streak, cfg.mon_progress_eps);
    }

    /// Non-owning; both adapters must outlive the controller. CFM is active until select().
    void bind(CfmAdapter* cfm, OrbAdapter* orb) {
        cfm_ = cfm;
        orb_ = orb;
        active_ = cfm;
    }

    void select(bool orbital) {
        active_ = orbital ? static_cast<IEngineAdapter*>(orb_) : static_cast<IEngineAdapter*>(cfm_);
    }

    IEngineAdapter* active() const { return active_; }

    StepResult step(const StepContext& ctx) { return active_->run_step(ctx); }

    void arm() { monitor_.arm(); }

    MonitorAction review(const TrajectoryView& t) { return monitor_.review(t); }

   private:
    CycleMonitor    monitor_;
    CfmAdapter*     cfm_ = nullptr;
    OrbAdapter*     orb_ = nullptr;
    IEngineAdapter* active_ = nullptr;
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_DIIS_CONTROLLER_H
