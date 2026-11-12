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
#include "reks_env_response.h"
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
    double fon_margin;                                     ///< FON box [fon_lower or margin, 2 - margin]
    SharedMatrix Ca;                                       ///< MO coefficients; active columns rotated in place
    int Ncore;
    double x_alpha;                                        ///< hybrid exact-exchange coefficient
    bool read_guess;                                       ///< READ MO guess and a READ FON guess present on entry
    bool has_guess_Ca;                                     ///< READ MO guess present (print only)
    bool gvb_active;                                       ///< GVB-DIIS active (print only)
    int n_sa_microstates;                                  ///< print only
    StageBucket* stage;                                    ///< bucket of the "combined_step" stage; null = off
    double e_convergence = 0.0;                            ///< E_CONVERGENCE: energy scale of a negative-curvature step

    std::function<SharedMatrix()> build_F_gen;             ///< generalized Fock at the current MOs, after the FON seed
    /// Active-MO ERI tiles for the given canonical active pairs (p <= q).
    std::function<ActiveEriTiles(const std::vector<std::pair<int, int>>&)> active_eri;
    std::function<std::vector<double>()> xc_hessian;       ///< XC-kernel act-act Hessian block (empty for HF)
    std::function<std::vector<char>()> aa_frozen;          ///< same-role aa rotations (i<j packing), not stepped
    /// The environment terms on the orbitals and weights of the frame; a frame without terms
    /// when the run has none.
    std::function<EnvFrame()> env_frame;
};

/// Environment block of the joint Hessian, N x N row-major, N = n_rot + sum of blocks' counts:
///   H_env[a, b] = tr((dD/dx_a) K (dD/dx_b)),   K = sum_terms dV/dD,
///   dD/dkappa_pq = (f_q - f_p) (c_p c_q^T + c_q c_p^T),   dD/dn_v = sum_i (df_i/dn_v) c_i c_i^T,
/// rotations in p < q packing, FON variables in the order of blocks (offsets set). One env_response
/// call over the densities of the coordinates a with skip[a] == 0, in the active window: with
/// R_b = f_u (C^T K[dD/dx_b] C)[u, i],
///   H_env[(p, q), b] = 2 (R_b[q, p] - R_b[p, q]),   H_env[v, b] = FON channel of column b.
/// Rows and columns of the skipped coordinates are zero. Symmetrized; asymmetry, when given,
/// receives max|H - H^T| of the block before that (start it at 0).
std::vector<double> environment_hessian(EnvFrame frame, const studio::Cassette& sa_cassette,
                                        const studio::Reel& reel, const std::vector<studio::FonBlock>& blocks,
                                        int N, const std::vector<char>& skip, double* asymmetry = nullptr);

/// Projected-gradient residual of the FONs, ||P(n - g) - n||, g = dE/dn, P the projection onto the FON
/// box of fon_block_specs with lo = fon_lower[gen] if set, else margin, and budget 2 - margin.
/// n - g inside the box -> |g|; FON on its bound with g pointing outward -> 0; otherwise the distance
/// from n to the bound.
double kkt_fon_gradient_norm(const std::vector<studio::FonBlock>& fon_blocks,
                             const std::array<double, studio::kMaxGen>& fon_lower, double fon_margin,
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

    /// Objective redefined (root sign pattern changed): drops the previous step's energy, gradient
    /// and predictions, so the next step does not update the trust radius from them; the trust
    /// radius and the first-call seed flag stay.
    void reset_history();

    /// The last step carried a component along a negative-curvature mode of the minimization block.
    [[nodiscard]] bool negative_curvature_step() const { return nc_step_; }

   private:
    TRAHState state_;
    bool nc_step_ = false;
};

}  // namespace reks
}  // namespace psi
