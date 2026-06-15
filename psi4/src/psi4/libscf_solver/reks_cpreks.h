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
#include "reks_grad_arch.h"
#include "reks_reel.h"
#include "reks_scf.h"

#include <array>
#include <utility>
#include <vector>

namespace psi {
namespace reks {

class ActiveEriTiles;

namespace cpreks {

/// One FON response variable (gen, g) of the deck's v-range.
struct FonVar {
    int gen;
    int g;
};

/// The FON block of the CP-REKS response: the run's variable lists with the
/// SA-side Hessian H_nn (per-generation dense, cross-generation zero) and the
/// fon_relax Jacobian J (nonsymmetric, primary-config rows, relax x relax).
/// Flat y-ordering: all SA variables (gen-major, slot-ascending) then all
/// relax variables (same order as deck.relax_vars).
struct FonSystem {
    std::vector<FonVar> sa;
    std::vector<FonVar> relax;
    std::vector<int>    relax_primary;   ///< K_prim per relax var

    /// H_nn over the SA variables of one generation: row-major over that
    /// generation's slice of `sa` (H_nn[v,w] = sum_L d2C^SA_L/dn_v dn_w E_L).
    std::array<std::vector<double>, studio::kMaxGen> H_nn;
    std::array<int, studio::kMaxGen>                 n_sa_gen{};

    /// Relax Jacobian J[r,s] = dG_r/dn_s, G_r = dH_{K_prim(r)}/dn_r over the
    /// union SI cassette; row-major |relax| x |relax|. Within-generation
    /// entries analytic (primary-config second weight derivatives);
    /// cross-generation entries central-FD of the analytic G_r (no analytic
    /// cross-generation API).
    std::vector<double> J;

    int n_sa() const { return static_cast<int>(sa.size()); }
    int n_relax() const { return static_cast<int>(relax.size()); }
};

/// Build the FON block from the deck's v-range. union_si_cassette must be the
/// same union-of-all-SI-cassettes pool the energy run's fon_relax used (the
/// deck derived relax_vars from it). Throws if the fon_relax stationarity
/// residual |G_r| at the converged FON exceeds stat_tol -- a nonzero residual
/// means the deck's primary-K attribution disagrees with what fon_relax
/// actually converged.
FonSystem build_fon_system(const studio::grad::GradDeck& deck,
                           const studio::Cassette& sa_cassette,
                           const studio::Cassette& union_si_cassette,
                           const studio::FONSnapshot& fons,
                           const std::vector<double>& E_L,
                           double stat_tol = 1e-5);

/// Y_m of one target over the full flat v-range (sa then relax):
/// Y_m[v] = sum_K c_K^2 dH_KK/dn_v
///        + 2 sum_{K<L} c_K c_L ( d(D_KL H_KL)/dn_v - E_m dS_KL/dn_v ),
/// with the damping chain D dH + H dD on has_b50 pairs under fractional HF
/// exchange (mirrors si::build_hamiltonian), bare dH otherwise.
std::vector<double> assemble_Y(const studio::grad::GradDeck& deck,
                               int target_idx,
                               const FonSystem& fsys,
                               const studio::Cassette& si_cassette,
                               const studio::Cassette& sa_cassette,
                               const studio::FONSnapshot& fons,
                               const std::vector<double>& E_L,
                               const std::vector<SharedMatrix>& F_arows_a_L,
                               const std::vector<SharedMatrix>& F_arows_b_L,
                               const std::vector<int>& active_mo_indices,
                               const ActiveEriTiles& active_eri,
                               const std::vector<double>& lagrangians,
                               double hf_exchange_fraction);

/// Relax multipliers, solved first (the n_relax Lagrangian row has no Z/y_SA
/// coupling): y1 = -J^{-T} Y[relax]. Y is the flat assemble_Y vector; returns
/// y1 of length n_relax (empty when the run has no relax variables).
std::vector<double> solve_relax_multipliers(const FonSystem& fsys,
                                            const std::vector<double>& Y);

/// Non-redundant orbital rotation space: core-active, core-virtual,
/// active-virtual and active-active pairs (p < q, MO indices). Core-core and
/// virtual-virtual rotations leave every microstate determinant invariant.
struct RotationSpace {
    std::vector<std::pair<int, int>> pairs;
    std::vector<int> index;   ///< flat nmo*nmo lookup; -1 = redundant pair

    int n() const { return static_cast<int>(pairs.size()); }
    int at(int p, int q, int nmo) const { return index[p * nmo + q]; }
};

RotationSpace make_rotation_space(int nmo, int Ncore,
                                  const std::vector<int>& active_mo_indices);

/// One potential-response carrier of X_m's kernel channel (and nuclear
/// channel (E)): weight * C_s C_r^T one-sided transition density of
/// microstate L, spin s. weight folds 2 c_K c_K', the term coefficient, the
/// FON prefactor, the damping factor, and (lagrangian expansion) C^SA_L n^s.
struct FockCarrier {
    int L;
    int spin;
    int r;        ///< active-orbital indices (active order)
    int s;
    double weight;
};

/// One Coulomb carrier of a K2c ERI term's rotation channel (and nuclear
/// channel (F)): the four index-rotation positions of (p,q|r,s) read MO
/// elements of J(C_x C_y^T) over the term's orbital pairs.
struct EriCarrier {
    int p;
    int q;
    int r;
    int s;
    double weight;
};

/// X_m of one target over the rotation space, WITHOUT the potential-response
/// (kernel) channel -- that channel contracts the carrier lists through the
/// batched JK/f_xc kernel apply. X holds the occupation-difference channel
/// (diagonal + off-diagonal E + damping chain) and the stored-arows rotation
/// entries of the Fock/lagrangian channels.
struct XResult {
    std::vector<double> X;                ///< X_m[pq] = d(c^T H c)/dtheta_pq,
                                          ///< absolute
    SharedMatrix M_value;                 ///< value-channel Lagrangian Fock (MO),
                                          ///< crew rows (1/2) M_Delta^T;
                                          ///< X = -2 x antisym, the Pulay
                                          ///< weights take the symmetric part
    std::vector<FockCarrier> fock_carriers;
    std::vector<EriCarrier> eri_carriers;
};

XResult assemble_X(const studio::grad::GradDeck& deck,
                   int target_idx,
                   const RotationSpace& rot,
                   const studio::Cassette& si_cassette,
                   const studio::Cassette& sa_cassette,
                   const studio::Reel& reel,
                   const SharedMatrix& H_core,
                   const scf::FockExchangePolicy& pol,
                   int Ncore,
                   const std::vector<int>& active_mo_indices,
                   const ActiveEriTiles& active_eri,
                   double hf_exchange_fraction);

/// Self-check: the aggregated-pattern weighted Fock must reproduce
/// the stored per-L MO active rows for ensemble and selector weight vectors
/// (machine precision; HF content -- V_xc rows are added identically on both
/// sides). Throws on mismatch, prints a PASS line otherwise.
void selfcheck_ensemble_fock(const studio::Cassette& sa_cassette,
                             const studio::Reel& reel,
                             const SharedMatrix& H_core,
                             const scf::FockExchangePolicy& pol,
                             int Ncore,
                             const std::vector<int>& active_mo_indices);

/// Matrix-free SA response operator A_eff = A - Omega H_nn^{-1} Omega^T
/// over the full rotation space, absolute convention, plus the
/// carrier-kernel RHS channel. Precomputes every target-independent piece:
/// the SA-ensemble weighted Focks (full MO; 1e commutator channel), the
/// per-variable Omega vectors (FON fold), and the per-generation H_nn
/// factors. The 2e channel runs one multi-density JK per apply; with XC
/// content it adds the per-microstate f_xc kernel (UV::compute_Vx at each
/// L's densities, alpha-beta coupled) to the same row aggregates.
class AEffEngine {
   public:
    AEffEngine(const RotationSpace& rot,
               const FonSystem& fsys,
               const studio::Cassette& sa_cassette,
               const studio::Reel& reel,
               const SharedMatrix& H_core,
               const scf::FockExchangePolicy& pol,
               int Ncore,
               const std::vector<int>& active_mo_indices,
               psi::JK& jk,
               double x_alpha,
               std::shared_ptr<psi::UV> uv_potential = nullptr);

    /// A_eff * Y, absolute: -2 x the crew-row antisym of
    /// lagrangian_fock_B, minus the Omega H_nn^{-1} Omega^T fold.
    /// fon_fold=false applies the bare orbital Hessian A = d2E_SA/dtheta2
    /// (validation against the dense TRAH block at scale exactly 1).
    std::vector<double> apply(const std::vector<double>& Y,
                              bool fon_fold = true) const;

    /// Block apply: one multi-density JK serves every column of Ys; per-column
    /// math identical to apply().
    std::vector<std::vector<double>> apply_block(
        const std::vector<std::vector<double>>& Ys, bool fon_fold = true) const;

    /// Crew-row theta-directional derivative of the SA Lagrangian-Fock rows
    /// along antisymmetric Y: row-class rows of the 1e commutators [G, Yt]
    /// + the 2e trial-density kernel rows. apply() reads -2 x antisym (the
    /// Jacobian dg/dtheta); the stationarity assert reads the same matrix.
    SharedMatrix lagrangian_fock_B(const std::vector<double>& Y) const;

    /// Block variant: one jk_.compute() for all Ys (the per-(L,spin) trial
    /// slots are Y-independent; only the left factors differ per column).
    std::vector<SharedMatrix> lagrangian_fock_B_block(
        const std::vector<std::vector<double>>& Ys) const;

    /// Pulay correction of the Z channel: delta = [Zt, B0] with
    /// B0 the class-row crew matrix at C^SA weights (core rows of G_tot,
    /// active row i of G_i, virtual rows zero). lagrangian_fock_B(Z) + delta
    /// = the crew form (1/2) M^{Zg,T} -- same 2e rows, the 1e
    /// class-row terms cancel in the difference. antisym(delta) =
    /// [Zt, antisym(B0)] = O(|g_SA|), so the W~ Pulay weights read the
    /// corrected matrix while the multiplier algebra keeps the Jacobian form.
    SharedMatrix lagrangian_fock_W_delta(const std::vector<double>& Z) const;

    /// Kernel (potential-response) channel of the RHS: J - g K contraction of
    /// the carrier lists, occupation-pattern rows of each carrier's
    /// microstate, accumulated onto X.
    /// M_out (optional) also receives the kernel Lagrangian-Fock rows for the
    /// Pulay weights.
    void add_carrier_kernel(const std::vector<FockCarrier>& fock_carriers,
                            const std::vector<EriCarrier>& eri_carriers,
                            std::vector<double>& X,
                            SharedMatrix M_out = nullptr) const;

    /// Block variant: one jk_.compute() for every target's carrier lists;
    /// per-target accumulation into Xs[t] / M_outs[t] identical to the
    /// single call.
    void add_carrier_kernel_block(
        const std::vector<std::vector<FockCarrier>>& fock_lists,
        const std::vector<std::vector<EriCarrier>>& eri_lists,
        std::vector<std::vector<double>*>& Xs,
        const std::vector<SharedMatrix>& M_outs) const;

    /// Omega_v . Y for every free SA variable (flat fsys.sa order).
    std::vector<double> omega_dot(const std::vector<double>& Y) const;

    /// Omega_v[t] = d2E_SA/dn_v dtheta_t, absolute.
    double omega_at(int v, int t) const { return omega_[v][t]; }

    /// Rough diagonal of H_oo for preconditioning (generalized-Fock orbital
    /// energy differences; never used for convergence decisions).
    std::vector<double> diagonal() const;

    const RotationSpace& rot() const { return rot_; }

   private:
    void build_weighted_rows(const std::vector<double>& W_L_a,
                             const std::vector<double>& W_L_b,
                             SharedMatrix core_rows,
                             std::vector<std::vector<double>>& act_rows) const;

    const RotationSpace& rot_;
    const FonSystem& fsys_;
    const studio::Cassette& sa_cassette_;
    const studio::Reel& reel_;
    SharedMatrix H_core_;
    scf::FockExchangePolicy pol_;
    int Ncore_;
    std::vector<int> active_mo_;
    psi::JK& jk_;
    double x_alpha_;
    std::shared_ptr<psi::UV> uv_;          ///< f_xc kernel; null = HF content
    bool kernel_xc_ = false;               ///< any worklist L carries XC

    /// Spin base density of any global microstate L (kernel evaluation
    /// point), resolved through the Reel bitmask table; throws when absent.
    SharedMatrix base_density(int L, bool beta) const;

    /// Per-request f_xc kernel: request k gets (V^a, V^b) = f_xc[D_{Ls[k]}]
    /// applied to the SYMMETRIC AO trial pair (R_a[k], R_b[k]); one
    /// UV::compute_Vx per distinct L (per-microstate kernel), alpha-beta
    /// coupled. Null R entries mean a zero trial density for that spin.
    std::vector<std::pair<SharedMatrix, SharedMatrix>> xc_kernel_batch(
        const std::vector<int>& Ls,
        const std::vector<SharedMatrix>& R_a,
        const std::vector<SharedMatrix>& R_b) const;

    int nmo_ = 0;
    int nso_ = 0;
    int n_active_ = 0;
    std::vector<int> cls_;        ///< 0 core, 1 active, 2 virt
    std::vector<int> act_order_;  ///< MO -> active order, -1 otherwise
    std::vector<double> C_sa_;    ///< SA-ensemble per-L weights (incl. extras)

    /// Full MO weighted SA Focks: G_tot = sum_{L,s} C^SA_L F^s_L and
    /// G_i = sum_{L,s} C^SA_L n^s_{i,L} F^s_L (1e commutator channel).
    SharedMatrix G_tot_;
    std::vector<SharedMatrix> G_act_;

    /// Omega_v rotation-space vectors, absolute, one per free SA variable.
    std::vector<std::vector<double>> omega_;
};

/// Batched preconditioned CG on A_eff, one RHS per target; returns Z_t with
/// |A Z_t + RHS_t| <= tol * max(1, |RHS_t|). RHS convention: solves
/// A_eff Z = -RHS (the multiplier equation, doc 5.5). Per-target recurrences
/// run in lockstep: every round applies A_eff ONCE (apply_block) to the
/// vector each unconverged target requests (CG direction, MINRES Lanczos
/// vector, or MINRES verify point), so the JK cost per round is flat in the
/// target count. Curvature probe per target: p^T A p < 0 (saddle-type SA
/// solution) restarts that target with preconditioned MINRES (true-residual
/// acceptance, thresh_pre tightening); |pAp| < 1e-30 stops it silently.
/// n_iters[t] counts that target's applies (CG steps + MINRES applies incl.
/// verifies); resid_norms[t] receives the achieved |A Z_t + RHS_t|.
std::vector<std::vector<double>> solve_cg_block(
    const AEffEngine& A,
    const std::vector<std::vector<double>>& RHSs,
    double tol, int max_iter,
    std::vector<int>& n_iters,
    std::vector<double>& resid_norms,
    int print_lvl = 0,
    int reks_debug = 0);

/// Single-RHS wrapper over solve_cg_block; identical semantics.
std::vector<double> solve_cg(const AEffEngine& A,
                             const std::vector<double>& RHS,
                             double tol, int max_iter, int& n_iter,
                             double* resid_norm = nullptr);

/// Occupation-pattern Lagrangian-Fock rows of a per-microstate weight
/// vector W_L over the cassette's microstates: row u core = sum_{L,s} W_L
/// F^s_L[u,:], row active i = sum_{L,s} W_L n^s_{i,L} F^s_L[i,:], virtual
/// rows zero. One cache accumulation + row transform per row class.
SharedMatrix occupation_fock_rows(const studio::Cassette& cassette,
                                  const studio::Reel& reel,
                                  const SharedMatrix& H_core,
                                  const scf::FockExchangePolicy& pol,
                                  int Ncore,
                                  const std::vector<int>& active_mo_indices,
                                  const std::vector<double>& W_L);

/// Per-microstate weights of one target's SI-element value channel: c_K^2
/// diagonal weights + 2 c_K c_K' damped E-term weights + the damping-chain
/// diagonal fold. The d'E_L/dl coefficients of the element values -- the
/// C~_L base before the y/y1 response folds.
std::vector<double> element_weights(const studio::grad::GradDeck& deck,
                                    int target_idx,
                                    const studio::Cassette& si_cassette,
                                    const studio::FONSnapshot& fons,
                                    const std::vector<double>& E_L,
                                    const std::vector<SharedMatrix>& F_arows_a_L,
                                    const std::vector<SharedMatrix>& F_arows_b_L,
                                    const std::vector<int>& active_mo_indices,
                                    const ActiveEriTiles& active_eri,
                                    const std::vector<double>& lagrangians,
                                    double hf_exchange_fraction);

/// One target's response solution: Z over the rotation space, the SA FON
/// multipliers y, the relax multipliers y1 (all absolute).
struct TargetSolution {
    std::vector<double> Z;
    std::vector<double> y;
    std::vector<double> y1;
    std::vector<FockCarrier> fock_carriers;   ///< from the RHS assembly
    std::vector<EriCarrier> eri_carriers;
    SharedMatrix M_value;    ///< value-channel crew rows incl. y1 theta rows
    SharedMatrix M_kernel;   ///< carrier-kernel crew rows
    int cg_iters = 0;
    double rhs_norm = 0.0;
    double cg_resid = 0.0;   ///< achieved |A_eff Z + RHS|
};

/// Full response solve of EVERY deck target, batched:
///   per target: Y_m -> y1 (triangular relax rows) -> X_m (occupation/rotation
///   channels); ONE carrier-kernel JK serves all targets; per target: relax
///   theta forcing -> Schur fold A_eff Z = -X' + Omega H_nn^{-1} Y'; ONE
///   block-CG solves all targets (one A_eff application per round); per
///   target: back-substitution y = -H_nn^{-1} (Y' + Omega^T Z).
/// si_cassettes is the host's full cassette list (each target indexes its
/// own); returns one TargetSolution per deck target, deck order.
std::vector<TargetSolution> solve_targets(
    const studio::grad::GradDeck& deck,
    const RotationSpace& rot,
    const FonSystem& fsys,
    const AEffEngine& A,
    const std::vector<studio::Cassette>& si_cassettes,
    const studio::Cassette& sa_cassette,
    const studio::Cassette& union_si_cassette,
    const studio::Reel& reel,
    const SharedMatrix& H_core,
    const scf::FockExchangePolicy& pol,
    int Ncore,
    const std::vector<int>& active_mo_indices,
    const ActiveEriTiles& active_eri,
    double hf_exchange_fraction,
    double cg_tol = 1e-9,
    int cg_max_iter = 200,
    int print_lvl = 1,
    int reks_debug = 0);

/// apply(e_pq, fon_fold=false) restricted to the active-active block against
/// the dense FD-validated TRAH Hessian (compute_orbital_hessian_exact). In
/// the absolute convention the two are the SAME object: the fitted scale
/// must be exactly 1 and uniform across ALL entries (1e and 2e channels).
/// Throws on scale or structure mismatch.
void selfcheck_aeff_vs_dense(const AEffEngine& A,
                             const studio::Cassette& sa_cassette,
                             const studio::Reel& reel,
                             const ActiveEriTiles& active_eri,
                             const std::vector<int>& active_mo_indices,
                             double x_alpha);

/// FD self-validation of the FON block (REKS_GRAD_SELFCHECK path):
/// (1) FD of g_fon[v] = sum_L dC^SA_L/dn_v E_L over every variable pair (v,w)
///     incl. CROSS-generation pairs vs H_nn (cross-gen entries must FD to
///     zero -- the block-diagonality the fold relies on);
/// (2) FD of G_r over relax variables vs the stored J, restricted to columns
///     far enough from the FON box edge for FD truncation to be trustworthy.
/// Prints a per-entry breakdown of every mismatch and throws; prints a
/// one-line PASS summary otherwise.
void selfcheck_fon_system(const FonSystem& fsys,
                          const studio::Cassette& sa_cassette,
                          const studio::Cassette& union_si_cassette,
                          const studio::FONSnapshot& fons,
                          const std::vector<double>& E_L);

}  // namespace cpreks
}  // namespace reks
}  // namespace psi
