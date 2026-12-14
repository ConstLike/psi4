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

#include "reks_reel.h"

#include <algorithm>

namespace psi {
namespace reks {
namespace studio {

void allocate_reel(Reel& reel,
                   Catalog catalog,
                   const Dimension& nsopi,
                   int nso,
                   int n_extra) {
    const int n_micro = catalog.n_microstates();
    const int n_micro_total = n_micro + n_extra;
    const int n_act   = catalog.n_active_orbitals();
    const int n_base  = 1 << n_act;  // 2^M occupation patterns over the active space

    reel.E_L.assign(n_micro_total, 0.0);
    reel.C_L.assign(n_micro_total, 0.0);

    // Outer global-L vectors only; per-L contents stay empty here.
    reel.F_MO_diag_a_L .assign(n_micro_total, std::vector<double>{});
    reel.F_MO_diag_b_L .assign(n_micro_total, std::vector<double>{});
    reel.F_MO_arows_a_L.assign(n_micro_total, SharedMatrix{});
    reel.F_MO_arows_b_L.assign(n_micro_total, SharedMatrix{});

    reel.fock_act_row.assign(n_micro_total, -1);
    reel.fock_act.clear();

    reel.F_alpha_AO_buffer = std::make_shared<Matrix>(
        "F_alpha_AO_buffer", nsopi, nsopi);

    reel.F_acc_AO = std::make_shared<Matrix>("F_acc_AO", nsopi, nsopi);
    // F_acc_MO is MO-sized (nmo x nmo); sized lazily at first Fock build.

    reel.E_Fa_L      .assign(n_micro_total, 0.0);
    reel.E_Fb_L      .assign(n_micro_total, 0.0);
    reel.tr_D_Vxc_a_L.assign(n_micro_total, 0.0);
    reel.tr_D_Vxc_b_L.assign(n_micro_total, 0.0);

    // Per-microstate XC: outer global-L vectors only; per-L MO arows stay null here.
    reel.Vxc_arows_a_L.assign(n_micro_total, SharedMatrix{});
    reel.Vxc_arows_b_L.assign(n_micro_total, SharedMatrix{});
    reel.E_xc_L       .assign(n_micro_total, 0.0);
    // Weighted-AO accumulators: single matrices, not per-L; the curvature ones are
    // sized at the first Fock build that asks for them.
    reel.V_acc_xc = std::make_shared<Matrix>("V_acc_xc", nsopi, nsopi);
    reel.Vxc_R.clear();
    reel.pair_k.clear();
    reel.pair_k_stride = 0;
    reel.curv_diag.clear();
    reel.curv_diag_stride = 0;

    reel.F_reks = std::make_shared<Matrix>("F_REKS (coupling)", nsopi, nsopi);

    // Only the core density is materialized; every other occupation pattern is
    // carried by its one-electron trace, indexed by the same bitmask.
    reel.D_core = std::make_shared<Matrix>("D_core", nsopi, nsopi);
    reel.base_density_e1.assign(n_base, 0.0);

    reel.lagrangians.clear();

    reel.temp_buffer = std::make_shared<Matrix>("temp_buffer", nso, nso);
}

void OrbitalPoint::capture(const Matrix& C, const Vector& eps_C, const Reel& reel) {
    if (Ca) {
        Ca->copy(C);
        eps->copy(eps_C);
    } else {
        Ca = C.clone();
        eps = std::make_shared<Vector>(eps_C);
    }
    fons = reel.fon_state;
}

void OrbitalPoint::restore(Matrix& C, Vector& eps_C, Reel& reel) const {
    C.copy(*Ca);
    eps_C.copy(*eps);
    reel.fon_state = fons;
}

void release_fock_workspace(Reel& reel) {
    reel.J_core.reset();
    reel.K_core.reset();
    reel.wK_core.reset();
    reel.J_act.clear();
    reel.K_act.clear();
    reel.wK_act.clear();
    reel.J_pair.clear();
    reel.K_pair.clear();
    reel.wK_pair.clear();

    reel.V_acc_xc.reset();
    reel.Vxc_R.clear();
    reel.F_acc_AO.reset();
    reel.F_alpha_AO_buffer.reset();
    reel.curv_AO_buffer.reset();
    reel.F_reks.reset();
    reel.F_reks_MO.reset();
    reel.D_core.reset();

    reel.temp_buffer.reset();
    reel.C_core_buffer.reset();
    reel.c_act_buffer.clear();
}

void release_fock_act(Reel& reel) {
    std::vector<double>().swap(reel.fock_act);
    std::fill(reel.fock_act_row.begin(), reel.fock_act_row.end(), -1);
}

void release_vxc_rows(Reel& reel) {
    reel.Vxc_arows_a_L.clear();
    reel.Vxc_arows_b_L.clear();
}

void release_workspace(Reel& reel) {
    release_fock_workspace(reel);
    release_fock_act(reel);
    release_vxc_rows(reel);

    reel.F_MO_diag_a_L.clear();
    reel.F_MO_diag_b_L.clear();
    reel.slot_diag.clear();
    reel.pair_k.clear();
    reel.curv_diag.clear();
}

}  // namespace studio
}  // namespace reks
}  // namespace psi
