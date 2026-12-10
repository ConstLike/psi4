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

#ifndef REKS_DIIS_MONITORS_H
#define REKS_DIIS_MONITORS_H

namespace psi {
namespace reks {

/// A base-map restart directive; reason must have static storage duration (a string literal).
struct MonitorAction {
    bool        restart = false;
    const char* reason  = "";
};

struct TrajectoryView {
    double gorb = 0.0;          ///< ||g_orb||_F at the current iterate (result of the previous step)
    double best_gorb = -1.0;    ///< lowest gorb seen this SCF (-1 = unset)
    bool   cap_fired = false;   ///< ORB step cap fired on the previous step (ORB-only signal)
    bool   energy_descent = false;  ///< E_SA fell beyond tau_E against min(E_SA over the last M)
};

/// No-progress / cap-streak restart monitor (Toth-Kelley 2015 bounded-progress window; Pratapa-
/// Suryanarayana 2015 and Zhang-O'Donoghue-Boyd 2020 no-progress restart). Two triggers, both
/// directing a base-map restart:
///   - no-progress: `window` consecutive iterations that neither descend in E_SA against its
///     nonmonotone reference nor reach gorb <= (1-progress_eps)*best_gorb (a stalled fixed point
///     or a limit cycle)
///   - cap-streak: `cap_streak` consecutive ORB step-cap fires (max_i |kappa_i| > max_step_kappa)
/// review() reads the trajectory alone and updates only the detection counters.
class CycleMonitor {
   public:
    CycleMonitor() = default;
    CycleMonitor(bool enabled, int window, int cap_streak, double progress_eps)
        : enabled_(enabled), window_(window), cap_streak_max_(cap_streak),
          progress_eps_(progress_eps) {}

    void arm() {
        no_progress_count_ = 0;
        cap_streak_ = 0;
    }

    MonitorAction review(const TrajectoryView& t) {
        if (!enabled_) return {};

        cap_streak_ = t.cap_fired ? cap_streak_ + 1 : 0;
        if (cap_streak_ >= cap_streak_max_) {
            cap_streak_ = 0;
            return {true, "cap-streak"};
        }

        // A descending iterate is progressing, however slowly, so it does not feed the
        // no-progress counter. It does not suppress cap-streak, which counts a different event.
        const bool progress = t.energy_descent || t.best_gorb < 0.0 ||
                              t.gorb <= (1.0 - progress_eps_) * t.best_gorb;
        no_progress_count_ = progress ? 0 : no_progress_count_ + 1;
        if (no_progress_count_ >= window_) {
            no_progress_count_ = 0;
            return {true, "no-progress"};
        }
        return {};
    }

   private:
    bool   enabled_ = false;
    int    window_ = 12;
    int    cap_streak_max_ = 3;
    double progress_eps_ = 1e-2;
    int    no_progress_count_ = 0;
    int    cap_streak_ = 0;
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_DIIS_MONITORS_H
