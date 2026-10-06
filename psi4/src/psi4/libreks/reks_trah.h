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

#pragma once

#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_reel.h"
#include "reks_si_types.h"
#include "reks_stage.h"
#include "reks_trah_solver.h"
#include "psi4/libmints/matrix.h"

#include <array>
#include <functional>
#include <utility>
#include <vector>

namespace psi {
namespace reks {

/// Inputs of one TrahDriver::step call; the references are valid for that call only.
struct TrahStepContext {
    int iteration;
    const std::vector<int>& active;                        ///< active MO indices (absolute, 0-based)
    const studio::Cassette& sa_cassette;
    studio::Reel& reel;                                    ///< E_L, C_L, F_MO_arows_*_L read; fon_state, trah_K, trah_Ca_act_rot written
    const std::vector<studio::FonBlock>& fon_blocks;       ///< (sector, gen) blocks; offsets reassigned on a local copy
    const std::array<double, studio::kMaxGen>& fon_lower;  ///< REKS_<G>_FON per generation, < 0 = unset
    SharedMatrix Ca;                                       ///< MO coefficients; active columns rotated in place
    int Ncore;
    double x_alpha;                                        ///< hybrid exact-exchange coefficient
    bool read_guess;                                       ///< READ MO guess and a READ FON guess present on entry
    bool has_guess_Ca;                                     ///< READ MO guess present (print only)
    bool gvb_active;                                       ///< GVB-DIIS active (print only)
    int n_sa_microstates;                                  ///< print only
    StageBucket* stage;                                    ///< bucket of the "combined_step" stage; null = off

    std::function<SharedMatrix()> build_F_gen;             ///< generalized Fock at the current MOs, after the FON seed
    /// Active-MO ERI tiles for the given canonical active pairs (p <= q).
    std::function<ActiveEriTiles(const std::vector<std::pair<int, int>>&)> active_eri;
    std::function<std::vector<double>()> xc_hessian;       ///< XC-kernel act-act Hessian block (empty for HF)
    std::function<void(std::vector<double>&, int)> ipr_hessian;  ///< adds the IPR Hessian into H (N x N)
    std::function<void(double)> ipr_report;                ///< IPR print with max|g_orb|; null = off
    std::function<std::vector<char>()> aa_frozen;          ///< same-role aa rotations (i<j packing), not stepped

    bool clear_read_guess = false;                         ///< OUT: READ FON guess consumed by a boundary-trap escape
};

/// ||dE/dn|| over the free FON DOFs of every FON block, a DOF at its bound with the gradient
/// pointing outward excluded: n >= 2 - 1e-8 with g < 0, n <= lo + 1e-8 with g > 0.
double kkt_fon_gradient_norm(const std::vector<studio::FonBlock>& fon_blocks,
                             const std::array<double, studio::kMaxGen>& fon_lower,
                             const studio::Cassette& sa_cassette, const studio::Reel& reel);

/// Ca(:, Ncore:Ncore+n_act) <- Ca(:, Ncore:Ncore+n_act) U, U n_act x n_act; scratch nso x n_act,
/// allocated when null.
void rotate_active_columns(Matrix& Ca, int Ncore, int n_act, const Matrix& U, SharedMatrix& scratch);

/// Joint kappa+FON trust-region step to the stationary point of E_SA: KKT elimination of
/// bound-locked FON, same-role aa projection, |lambda| rebuild of the minimization block
/// (intra-geminal rotations and all FON), READ boundary-trap escape.
class TrahDriver {
   public:
    /// Fresh trust-region state with the starting radius.
    void configure();

    /// One step: writes ctx.reel.fon_state and rotates the active columns of ctx.Ca.
    void step(TrahStepContext& ctx);

   private:
    TRAHState state_;
    /// READ guess with all FON pinned at a bound gave a zero step; the next call resets FON.
    bool read_boundary_trap_ = false;
};

}  // namespace reks
}  // namespace psi
