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

#ifndef REKS_CPREKS_H
#define REKS_CPREKS_H

#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_dress.h"
#include "reks_env_response.h"
#include "reks_grad_arch.h"
#include "reks_reel.h"
#include "reks_scf.h"
#include "reks_si.h"
#include "reks_stage.h"
#include "reks_xc.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <array>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace psi {

class JK;

namespace reks {

class ActiveEriTiles;

/// CP-REKS coupled-perturbed response: FON and orbital-rotation Lagrange
/// multipliers for state and NAC-pair targets (Y/X assembly, batched
/// A_eff CG, back-substitution).
namespace cpreks {

/// FON response variable: run sector s (its FON snapshot reel.fon_state[s]),
/// generation gen, geminal slot g, free occupation comp in [0, width(g)-1)
/// (n_{width-1} is the slot's dependent occupation). Only the configs of sector s
/// read it.
struct FonVar {
    int s;
    int gen;
    int g;
    int comp = 0;
};

/// out[L] += scale * dC^K_L/dn_v of the primary config K of a relax variable v:
/// the weights of K in the SI pool of v's sector, at that sector's snapshot.
/// relax_pools[s] = union of the SI cassettes of run sector s. dC, d2C: scratch.
void relax_weight_derivs_add(const std::vector<studio::Cassette>& relax_pools, int K,
                             const FonVar& v, const std::vector<studio::FONSnapshot>& fon_state,
                             double scale, std::vector<double>& out, std::vector<double>& dC,
                             std::vector<double>& d2C);

/// The relax fold of a target: W[L] += sum_r y1[r] dC^{K_prim(r)}_L/dn_r over the relax variables vars[r]
/// (primary[r] = K_prim(r)), relax_weight_derivs_add per r with y1[r] != 0.
void add_relax_fold(const std::vector<studio::Cassette>& relax_pools, const std::vector<int>& primary,
                    const std::vector<FonVar>& vars, const std::vector<studio::FONSnapshot>& fon_state,
                    const std::vector<double>& y1, std::vector<double>& W);

/// Response of the environment terms to the SA FON variables of one CP-REKS run, over the
/// deck's SA variables (deck.sa_vars order: gen-major, then the order within a gen), pinned
/// ones included:
///   K_nn[a, b] = tr((dD/dn_a) K (dD/dn_b)),  dD/dn_v = sum_i (df_i/dn_v) c_i c_i^T,
///   rows[v]    = f_u (C_occ^T (K dD/dn_v) C)[u, :]   (n_p x nmo),
/// K the summed kernel of the terms. frame.df holds df_i/dn_v of the same variables.
struct EnvKernel {
    EnvFrame frame;
    std::vector<double> K_nn;        ///< row-major n x n, symmetric
    std::vector<SharedMatrix> rows;
    int n() const { return static_cast<int>(rows.size()); }
};

/// EnvKernel of the deck's SA variables at the SA weights of fon_state (KernelBasis::diagonal of df):
/// ONE kernel call of each term for all variables. frame arrives without the FON channel (df, n_fon), which is set here.
EnvKernel build_env_kernel(EnvFrame frame,
                           const studio::grad::GradDeck& deck,
                           const studio::Cassette& sa_cassette,
                           const std::vector<studio::FONSnapshot>& fon_state);

/// df[k * n_active + i] = df_i/dn_k = sum_L (dC^SA_L/dn_k) (n^a_{L,i} + n^b_{L,i}) of each SA variable k.
std::vector<double> sa_occupation_derivs(const studio::Cassette& sa_cassette, const std::vector<FonVar>& vars,
                                         const std::vector<studio::FONSnapshot>& fon_state);

/// The FON block of the CP-REKS response: the run's variable lists with the
/// SA-side Hessian H_nn (dense over the free SA variables) and the fon_relax
/// Jacobian J (nonsymmetric, primary-config rows, relax x relax).
/// Flat y-ordering: all SA variables (deck.sa_vars order: gen-major, then
/// sector, slot and comp ascending) then all relax variables (same order as
/// deck.relax_vars). Without environment terms H_nn and J couple variables of one
/// sector only: a config reads the snapshot of its own sector. The environment
/// terms read the SA density of all sectors and couple the SA variables across them.
struct FonSystem {
    std::vector<FonVar> sa;
    std::vector<int>    sa_deck;         ///< position of each free SA variable among the deck's SA variables
    std::vector<FonVar> relax;
    std::vector<int>    relax_primary;   ///< K_prim per relax var

    /// H_nn over the free SA variables, row-major n_sa x n_sa in the order of
    /// `sa` (H_nn[v,w] = sum_L d2C^SA_L/dn_v dn_w E_L + K_nn[v,w] of the environment terms).
    std::vector<double> H_nn;

    /// g_n[v] = dE_SA/dn_v = sum_L dC^SA_L/dn_v E_L of the free SA variables, in the order of `sa`.
    std::vector<double> g_n;

    /// Sum facets of SA slots (width >= 3) with the dependent occupation 2 - sum_comp n
    /// on its lower bound: each entry holds the positions in `sa` of the slot's free
    /// components (>= 2), whose sum the response keeps fixed.
    std::vector<std::vector<int>> sa_facets;

    /// Same for the relax variables of one slot and primary config; positions in `relax`.
    std::vector<std::vector<int>> relax_facets;

    /// LU factor (LAPACK DGETRF, with its pivots) of H_nn restricted to the tangents of
    /// sa_facets, P H_nn P + sum_F u_F u_F^T.
    std::vector<double> H_nn_lu;
    std::vector<int>    H_nn_piv;

    /// Relax Jacobian J[r,s] = dG_r/dn_s, G_r = dH_{K_prim(r)}/dn_r over the
    /// SI pool of r's sector; row-major |relax| x |relax|. Every entry analytic
    /// (primary-config second weight derivatives, mixed across DOFs of any
    /// generations).
    std::vector<double> J;

    int n_sa() const { return static_cast<int>(sa.size()); }
    int n_relax() const { return static_cast<int>(relax.size()); }
};

/// Build the FON block from the deck's v-range, each DOF classified against the
/// box its optimizer converged it in: frozen when clamped on a box edge with the
/// residual, above stat_tol, pushing through it, or when the box has zero width; free
/// otherwise. The SA box is the SCF's,
/// [fon_lower_bound(sa_fon_floor[gen], fon_margin), 2 - fon_margin] with
/// sa_fon_floor = REKS_<G>_FON and fon_margin = REKS_FON_MIN,
/// applied to every occupation of a slot including the dependent one, 2 - sum_comp n;
/// a dependent occupation on its lower bound makes the slot's sum a facet
/// (FonSystem::sa_facets) and the components are classified on its tangent.
/// The relax box is fon_relax's, [fon_margin, 2 - fon_margin] (relax_facets likewise).
/// relax_pools[s] must be the SI pool of run sector s the energy run's fon_relax used (the
/// deck derived relax_vars from it); variable (s, ...) is read in fon_state[s]. env (null
/// without environment terms) adds K_nn to the SA curvatures: to the diagonal and the mixed
/// elements the classification reads and to H_nn.
FonSystem build_fon_system(const studio::grad::GradDeck& deck,
                           const studio::Cassette& sa_cassette,
                           const std::vector<studio::Cassette>& relax_pools,
                           const std::vector<studio::FONSnapshot>& fon_state,
                           const std::vector<double>& E_L,
                           const std::array<double, studio::kMaxGen>& sa_fon_floor,
                           double fon_margin,
                           const EnvKernel* env = nullptr,
                           double stat_tol = 1e-5);

/// Shared half of the rank-deficient factors of one SI cassette: the rows of its truncated overlap blocks (blocks
/// with an eigenvalue s <= overlap_sigma), the near-null modes N of each (the dropped eigenvectors of block c with
/// |s_i| > tau_c, tau_c = max(1e-12 min s_ret(c), 10 b_c eps s_max(c)); s_ret(c), s_max(c) the retained and largest
/// eigenvalues of the block, b_c its size, eps the machine epsilon), and on those rows g_u = (I - P) x_u for the
/// x-columns and p_u = S^+ z_u for the z-columns of one rd_factors call (P = S S^+, the projector on the retained
/// eigenvectors).
struct RdLayout {
    std::vector<int> rows;     ///< rows of the truncated blocks, block by block
    std::vector<int> pos;      ///< n entries: position of row i in rows, -1 outside the truncated blocks
    std::vector<int> n1_off;   ///< rows.size() + 1 offsets into u1: d'_c = |N| of the row's block per row
    std::vector<double> u1;    ///< u_i[row] of the near-null modes i of the row's block
    int mx = 0;                ///< x-columns
    int mz = 0;                ///< z-columns
    std::vector<double> g;     ///< rows x mx
    std::vector<double> p;     ///< rows x mz
    int n_near = 0;            ///< |N| over all blocks
    double drop_ratio = 0.0;   ///< max over the truncated blocks with retained modes of max |s_drop| / min s_ret
};

/// One bilinear (scale x_u, z_v) of a target: x-column u, z-column v of the rd_factors call.
struct RdBilinear {
    int x;
    double scale;
    int z;
};

/// Factors of the rank-deficient term of one response target: the factor matrix F_RD = F_0 + F_1 whose
/// contraction with dS/dn is sum_k scale_k x_k^T T(dS/dn) z_k over the target's bilinears, with the kernel
///   T(dS) = (I - P) dS S^+ + sum_{i in N, j retained} u_i u_i^T dS u_j u_j^T s_i / (s_j (s_j - s_i)):
///   F_0 = sum_k scale_k g_k p_k^T  (g, p of the shared layout);
///   F_1 = sum_{i in N} u_i wt_i^T,  wt_i = U_r M[i, :]^T,  M = K1 o (U_N^T X Z^T U_r),  K1_ij = s_i / (s_j (s_j - s_i)),
/// per block. Values on the rows of the truncated blocks only: dS is block diagonal and (I - P) vanishes on the
/// other blocks.
struct RdFactors {
    std::shared_ptr<const RdLayout> layout;
    std::vector<RdBilinear> bil;
    std::vector<double> w1;    ///< wt_i[row], laid out as layout->u1

    /// F_ij + F_ji for configurations i, j of one overlap block.
    double pair(int i, int j) const {
        const RdLayout& L = *layout;
        const int qi = L.pos[i], qj = L.pos[j];
        if (qi < 0 || qj < 0) return 0.0;
        const double* gi = L.g.data() + static_cast<size_t>(qi) * L.mx;
        const double* gj = L.g.data() + static_cast<size_t>(qj) * L.mx;
        const double* pi = L.p.data() + static_cast<size_t>(qi) * L.mz;
        const double* pj = L.p.data() + static_cast<size_t>(qj) * L.mz;
        double s = 0.0;
        for (const RdBilinear& b : bil) s += b.scale * (gi[b.x] * pj[b.z] + gj[b.x] * pi[b.z]);
        const int oi = L.n1_off[qi], oj = L.n1_off[qj], d = L.n1_off[qi + 1] - oi;
        for (int e = 0; e < d; ++e) s += L.u1[oi + e] * w1[oj + e] + L.u1[oj + e] * w1[oi + e];
        return s;
    }
    /// F_ii.
    double diag(int i) const {
        const RdLayout& L = *layout;
        const int q = L.pos[i];
        if (q < 0) return 0.0;
        const double* gq = L.g.data() + static_cast<size_t>(q) * L.mx;
        const double* pq = L.p.data() + static_cast<size_t>(q) * L.mz;
        double s = 0.0;
        for (const RdBilinear& b : bil) s += b.scale * gq[b.x] * pq[b.z];
        for (int e = L.n1_off[q]; e < L.n1_off[q + 1]; ++e) s += L.u1[e] * w1[e];
        return s;
    }
};

/// Rank-deficient factors of several targets from one SI result: X (n x mx) and Z (n x mz) row-major
/// (configuration-major) hold the distinct x- and z-columns; bil the bilinears of all targets, target t owning
/// bil[ends[t - 1], ends[t]) (ends[-1] = 0). The retained and dropped modes are sir's blocked S eigenvectors split at
/// overlap_sigma (the rule of the SI solve). Every factor shares one RdLayout. Empty factors (no layout) when S has
/// full rank or no block of size > 1.
std::vector<RdFactors> rd_factors(const reks::SIResult& sir, int mx, const double* X, int mz, const double* Z,
                                  const std::vector<RdBilinear>& bil, const std::vector<int>& ends);

/// Y_m of every listed target of one SI cassette over the full flat v-range
/// (sa then relax), one vector per target in list order:
/// Y_m[v] = sum_K w_KK dH_KK/dn_v
///        + sum_{K<L} w_KL ( d(D_KL H_KL)/dn_v - E_m dS_KL/dn_v ) + F_RD . dS/dn_v,
/// with the damping chain D dH + H dD on damped pairs (PairShape::damped) under
/// fractional HF exchange (mirrors si::build_hamiltonian), bare dH otherwise.
/// Weights: state target w_KK = c_K^2, w_KL = 2 c_K c_L; transition column
/// (c_bra set) w_KK = b_K c_K, w_KL = b_K c_L + b_L c_K with b = c_bra; composite target
/// (GradTarget::n_slot > 0) w = Gamma_H of its slots, and its S factor sum_s u_s v_s^T adds to F_RD.
/// F_RD (rank-deficient S, RdFactors): the target's explicit rd when set (a composite target never takes the
/// implicit slot), otherwise the implicit slot (b, c) with
/// the bilinears (H c, b), (H b, c) -- for a state target 2 r^T T(dS) c (r = (I - P) H c, the eigenvalue
/// derivative on the retained pencil), for a transition column (a_I, a_J) the term
/// r_J^T T(dS) a_I + r_I^T T(dS) a_J of a_I^T S da_J (E_J - E_I).
/// The pair derivatives dH/dn, dS/dn depend on the cassette alone and are
/// evaluated once for all targets. target_idx lists deck targets of si_cassette.
/// sir: the cassette's SI result; its damped Hamiltonian feeds the damping chain,
/// its blocked overlap the rank-deficient-S term, its eigenpairs are the targets'
/// (c, E_m), built at the snapshot fon_state[s] of the cassette's run sector s.
/// The derivatives reach the SA and relax variables of sector s (sa_cassette
/// supplies the geminal widths of the variable index).
/// A target may carry empty c and c_bra only with an explicit rd (weight F_RD alone).
/// fock_act_row/fock_act: the active blocks of each microstate's MO Fock of both spins.
/// n_y: Y_m is formed for the first n_y listed targets; the rest return zero Y_m (their dS_rows only).
/// dS_rows (optional): per target its dES channel alone over the same flat range,
/// sum_K w_KK dS_KK/dn_v + sum_{K<L} w_KL dS_KL/dn_v (= c^T (dS/dn_v) c for bra = ket = c), plus the explicit rd.
/// dress (optional): the dressing response of the listed targets (dress_response, target t = column pair 2t, 2t+1);
/// adds the FON channel of the dressing's amplitudes C[K, d] (factor windows at the cassette's snapshot),
///   Y_v += sum_{K,d} dC[K,d]/dn_v (cb_K r_d + c_K rb_d)  (Spectral: sum_n a_n,K rt^t[d, n], a_n the slot rows u).
std::vector<std::vector<double>> assemble_Y(const studio::grad::GradDeck& deck,
                                            const std::vector<int>& target_idx,
                                            const FonSystem& fsys,
                                            const studio::Cassette& si_cassette,
                                            const studio::Cassette& sa_cassette,
                                            const reks::SIResult& sir,
                                            const std::vector<studio::FONSnapshot>& fon_state,
                                            const std::vector<double>& E_L,
                                            const std::vector<int>& fock_act_row,
                                            const std::vector<double>& fock_act,
                                            const ActiveEriTiles& active_eri,
                                            double hf_exchange_fraction,
                                            int n_y,
                                            std::vector<std::vector<double>>* dS_rows = nullptr,
                                            const DressResponse* dress = nullptr);

/// Relax multipliers, solved first (the n_relax Lagrangian row has no Z/y_SA
/// coupling): y1 = -J^{-T} Y[relax]. Y is the flat assemble_Y vector; returns
/// y1 of length n_relax (empty when the run has no relax variables).
std::vector<double> solve_relax_multipliers(const FonSystem& fsys,
                                            const std::vector<double>& Y);

/// dG_r/dn_sa: the relax Jacobian rows of every relax variable over the SA variables of its own sector,
/// row-major n_relax x n_sa (relax_pools[s] the pool fon_relax used in sector s).
std::vector<double> relax_sa_rows(const FonSystem& fsys, const std::vector<studio::Cassette>& relax_pools,
                                  const studio::Reel& reel);

/// The FON side of one target's response RHS: Y (assemble_Y with the relax
/// forcing y1 . dG/dn_sa folded into its SA block) and the relax multipliers y1.
struct FonRhs {
    std::vector<double> Y;
    std::vector<double> y1;
};

/// E0 = E_PPS = sum_L C_L(K_PPS) E_L of the dressing at the SA sector's snapshot: a target with E0 weight e
/// (DressResponse::e) adds e C_L(K_PPS) to W_L and e dE_PPS/dn_v to its flat Y.
struct DressE0 {
    std::vector<int>    L;    ///< the microstate writes of K_PPS (run L)
    std::vector<double> C;    ///< C_L(K_PPS) on L
    std::vector<double> dE;   ///< dE_PPS/dn over the flat FON variables (SA then relax; relax entries zero)
};
DressE0 dress_e0_terms(const FonSystem& fsys, const studio::Cassette& sa_cassette, int K_pps,
                       const studio::Reel& reel);

/// Y and y1 of every solve column: Y_m of each deck target (assemble_Y), plus
/// pair_Y[p] (full v-range, sa then relax) added to the Y of the deck target
/// n_targets - n_pairs + p (coupling-pair column p);
/// for every column y1 = -J^{-T} Y[relax] -> Y[sa] += y1 . dG/dn_sa (the
/// relax Jacobian rows over the SA variables of the relax variable's sector, same
/// policy as J). Each target indexes its own entry of si_cassettes; si_results is
/// in the same order; dG_sa = relax_sa_rows of the run.
/// dress (optional, with e0): per SI cassette its targets' dressing response (null: undressed cassette), the
/// targets of a cassette in deck order; adds the dressing's FON channels to Y before the relax solve.
std::vector<FonRhs> assemble_fon_rhs(const studio::grad::GradDeck& deck,
                                     const FonSystem& fsys,
                                     const std::vector<studio::Cassette>& si_cassettes,
                                     const std::vector<reks::SIResult>& si_results,
                                     const studio::Cassette& sa_cassette,
                                     const std::vector<double>& dG_sa,
                                     const studio::Reel& reel,
                                     const ActiveEriTiles& active_eri,
                                     double hf_exchange_fraction,
                                     const std::vector<std::vector<double>>& pair_Y,
                                     const std::vector<const DressResponse*>* dress,
                                     const DressE0* e0);

/// Per shared determinant D (row d, holders [row[d], row[d+1])), each in-pool
/// holder h with SI position pos[h], c[h] = c_hD and dc[h * n_var + k] = dc_hD/dn_k
/// over the FON variables vars, at the snapshot of the cassette's sector (zero for a
/// variable of another sector). Determinants with fewer than two in-pool holders are
/// omitted. dS_diag[p * n_var + k] = dS_KK/dn_k of the config at SI position p, from
/// its diagonal overlap rows (zero for a variable of another sector).
struct ResidualFonTable {
    int n_var = 0;
    std::vector<int64_t> row;
    std::vector<int> pos;
    std::vector<double> c;
    std::vector<double> dc;
    std::vector<double> dS_diag;
};
ResidualFonTable residual_fon_table(const studio::Cassette& si_cassette,
                                    const studio::FONSnapshot& fons,
                                    const std::vector<FonVar>& vars);

/// Configuration-function FON weight w of the coupling pair (I, J):
///   w_k = sum_D sum_{h != h' in D} a_hI c_hD a_h'J dc_h'D/dn_k + 1/2 sum_K a_KI a_KJ dS_KK/dn_k
///       = sum_D [ (sum_h a_hI c_hD)(sum_h' a_h'J dc_h'D/dn_k) - sum_h a_hI a_hJ c_hD dc_hD/dn_k ]
///         + 1/2 sum_K a_KI a_KJ dS_KK/dn_k,
/// with a_hI = sir.coeffs[I*n_si + pos[h]], n_si = sir.n_states. Length n_var,
/// indexed like the vars the table was built from.
std::vector<double> residual_fon_weight(const ResidualFonTable& table,
                                        const reks::SIResult& sir, int I, int J);

/// Non-redundant orbital rotation space: core-active, core-virtual,
/// active-virtual and active-active pairs (p < q, MO indices). Core-core and
/// virtual-virtual rotations leave every microstate determinant invariant.
struct RotationSpace {
    std::vector<std::pair<int, int>> pairs;
    std::vector<int> index;   ///< flat nmo*nmo lookup; -1 = redundant pair

    int n() const { return static_cast<int>(pairs.size()); }
    int at(int p, int q, int nmo) const { return index[p * nmo + q]; }
};

/// Pairs (p < q) of different orbital classes: cls[p] != cls[q], one entry per MO.
RotationSpace make_rotation_space(const std::vector<int>& cls);

/// Builds `pairs`/`index` for MOs 0..nmo-1: core = [0, Ncore), active =
/// active_mo_indices, virtual = the remainder.
RotationSpace make_rotation_space(int nmo, int Ncore,
                                  const std::vector<int>& active_mo_indices);

/// Rows [0, n_p) (n_p x nmo, n_p = number of core and active MOs) of the antisymmetric
/// matrix M of a vector over rot: M_pq = v[t] = -M_qp for t = (p, q). Its
/// virtual-virtual block is zero.
SharedMatrix rotation_rows(const RotationSpace& rot, const std::vector<double>& v, int n_p, int nmo);

/// out[t] += scale [Y, Gam]_pq for t = (p, q) of rot; Y, Gam antisymmetric, given by rotation_rows.
void add_commutator(const RotationSpace& rot, double scale, const SharedMatrix& Y, const SharedMatrix& Gam,
                    std::vector<double>& out);

/// Potential-response carriers of one target (X_m's kernel channel, nuclear
/// channels (E) and (F)), summed over its coupling terms. A term weight folds the
/// config-pair weight (2 c_K c_K' for a state target, b_K c_K' + b_K' c_K for a
/// transition column), the term coefficient, the FON prefactor and the damping
/// factor.
///
/// fock: one entry per written (microstate L of the global SA space, spin s),
/// ascending in (L, s). A is the symmetric nact x nact row-major aggregate of the
/// three-orbital terms' weight * C_s' C_r^T one-sided transition densities,
/// A[r][s'] = A[s'][r] = sum of the term weights at (r, s') and (s', r); blocks
/// whose weights cancel exactly are dropped by drop_zero_fock.
///
/// eri_W: the K2c ERI terms' Coulomb weights, nact^2 x nact^2 row-major,
/// W[(p,q)][(r,s)] = sum of the term weights at the raw index positions of
/// (p,q|r,s); the rotation channel reads MO elements of J(C_x C_y^T) over the
/// term's orbital pairs, the nuclear channel (F) the cross-Coulomb pair bilinears.
struct CarrierAggregates {
    int n_active = 0;
    std::vector<xc::ResponseColumn::Carrier> fock;
    std::vector<double> eri_W;

    /// Zeroed aggregates over nact active orbitals: one Fock block per key 2 L + s.
    void allocate(int nact, std::vector<int> keys) {
        n_active = nact;
        std::sort(keys.begin(), keys.end());
        keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
        fock.assign(keys.size(), {});
        for (size_t k = 0; k < keys.size(); ++k) {
            fock[k].L = keys[k] / 2;
            fock[k].spin = keys[k] % 2;
            fock[k].A.assign(static_cast<size_t>(nact) * nact, 0.0);
        }
        eri_W.assign(static_cast<size_t>(nact) * nact * nact * nact, 0.0);
    }
    /// The (L, spin) block must be one of the allocated keys.
    void add_fock(int L, int spin, int r, int s, double weight) {
        auto it = std::lower_bound(fock.begin(), fock.end(), std::make_pair(L, spin),
                                   [](const xc::ResponseColumn::Carrier& c, const std::pair<int, int>& k) {
                                       return std::make_pair(c.L, c.spin) < k;
                                   });
        double* A = it->A.data();
        A[static_cast<size_t>(s) * n_active + r] += weight;
        A[static_cast<size_t>(r) * n_active + s] += weight;
    }
    void add_eri(int p, int q, int r, int s, double weight) {
        const size_t na2 = static_cast<size_t>(n_active) * n_active;
        eri_W[(static_cast<size_t>(p) * n_active + q) * na2 + static_cast<size_t>(r) * n_active + s] += weight;
    }
    /// Removes the all-zero Fock blocks.
    void drop_zero_fock() {
        fock.erase(std::remove_if(fock.begin(), fock.end(),
                                  [](const xc::ResponseColumn::Carrier& c) {
                                      return std::all_of(c.A.begin(), c.A.end(),
                                                         [](double a) { return a == 0.0; });
                                  }),
                   fock.end());
    }
    bool any_eri() const {
        for (double w : eri_W)
            if (w != 0.0) return true;
        return false;
    }
};

/// Row layout of a crew-row Lagrangian Fock: an n_p x nmo matrix (n_p = Ncore + n_active) whose row r
/// holds MO row u, r = u for a core orbital and Ncore + i for active orbital i = active_mo_indices[i];
/// virtual rows are zero and not stored.
struct CrewRows {
    int n_p = 0;
    std::vector<int> row_of;  ///< MO -> stored row, -1 for a virtual orbital (length nmo)

    CrewRows(int nmo, int Ncore, const std::vector<int>& active_mo_indices)
        : n_p(Ncore + static_cast<int>(active_mo_indices.size())), row_of(static_cast<size_t>(nmo), -1) {
        for (int u = 0; u < Ncore; ++u) row_of[u] = u;
        for (size_t i = 0; i < active_mo_indices.size(); ++i) row_of[active_mo_indices[i]] = Ncore + static_cast<int>(i);
    }
    /// Zero n_p x nmo matrix.
    SharedMatrix make(const std::string& name) const {
        return std::make_shared<Matrix>(name, n_p, static_cast<int>(row_of.size()));
    }
    /// Element (u, w) of the full MO matrix the crew rows M stand for.
    double at(const Matrix& M, int u, int w) const { return row_of[u] >= 0 ? M.get(0, row_of[u], w) : 0.0; }
    /// full[u][:] += M[row_of[u]][:] over the stored rows.
    void add_to(const Matrix& M, Matrix& full) const {
        const int nmo = static_cast<int>(row_of.size());
        for (int u = 0; u < nmo; ++u)
            if (row_of[u] >= 0) C_DAXPY(nmo, 1.0, M.pointer(0)[row_of[u]], 1, full.pointer(0)[u], 1);
    }
};

/// X_m of one target over the rotation space, without the potential-response
/// (kernel) channel. X holds the occupation-difference channel (diagonal +
/// off-diagonal E + damping chain) and the carrier rotation entries of the
/// Fock channel.
struct XResult {
    std::vector<double> X;                ///< X_m[pq] = d(c^T H c)/dtheta_pq
                                          ///< (transition column:
                                          ///< d(c_bra^T H c)/dtheta_pq), absolute
    SharedMatrix M_value;                 ///< value-channel Lagrangian Fock, CrewRows layout
                                          ///< (n_p x nmo), (1/2) M_Delta^T; X = -2 x antisym.
    CarrierAggregates carriers;
    /// Per-microstate weights of the occupation-difference channel over the
    /// global L space (n_total of the SA cassette; zero beyond the SI pool).
    std::vector<double> W_L;
};

/// Adds the orbital source of the configuration-function part of a coupling numerator to the column xr:
/// M_active = (E_J - E_I) M, M the N_act x N_act antisymmetric block of the ordered adiabatic transition 1-RDM,
///   X += vec(M_active) over the active p < q rotations,
///   M_value -= M_active / 4 at the active MO block (CrewRows layout, X = -2 antisym(M_value));
/// W_L and the carriers of xr are untouched.
void add_config_source(XResult& xr, const RotationSpace& rot, int nmo, int Ncore,
                       const std::vector<int>& active_mo_indices, const std::vector<double>& M_active);

/// Weight vectors of the class-row Fock patterns of one response run, each over the
/// global L space of the SA cassette (length n_total, zero where the pattern has no
/// weight): [sa_full] = C^SA_L (the SA-ensemble Fock, also read as the (1 + Na) full
/// matrices), [omega[v]] = dC^SA_L/dn_v, [targets[t]] = XResult::W_L of solve-deck
/// target t plus its relax fold sum_r y1_t[r] dC^{K_prim(r)}_L/dn_r (the class rows
/// are linear in the weights, so the y1-weighted relax patterns join the target's).
/// rows[p] are the XC class rows (n_p x nmo) of pattern p (MicrostateXC::compute_patterns;
/// null at sa_full; a target's rows carry its XC carrier rows, XResult::carriers) and
/// ao_xc the (1 + Na) full AO XC class matrices of sa_full; both empty for HF content.
/// [fold[l]] = XResult::W_L of fold column l of the SI-state polarizer (PolarizerFold).
struct FockPatternBook {
    std::vector<std::vector<double>> W;
    int sa_full = -1;
    std::vector<int> omega;
    std::vector<int> targets;
    std::vector<int> fold;
    std::vector<SharedMatrix> rows;
    std::vector<SharedMatrix> ao_xc;
    /// XC energy gradients of the patterns flagged in the pattern sweep (empty without one).
    xc::PatternGradient xc_energy;
};

/// A linear combination of book patterns: (pattern index, coefficient) terms.
using PatternCoefs = std::vector<std::pair<int, double>>;

/// sum_{(p, c) in coef} c book.W[p][L] for L in [0, n).
std::vector<double> pattern_weights(const FockPatternBook& book, const PatternCoefs& coef, int n);

/// The weights of every pattern (rows/ao_xc left empty). xrs / rhs are the
/// solve-deck targets' XResults and FON RHS, in deck order; fold the fold columns', each with its relax
/// fold sum_r fold_y1[f][r] dC^{K_prim(r)}_L/dn_r (fold_y1 empty or one n_relax vector per fold column).
FockPatternBook build_fock_patterns(const FonSystem& fsys,
                                    const studio::Cassette& sa_cassette,
                                    const std::vector<studio::Cassette>& relax_pools,
                                    const studio::Reel& reel,
                                    const std::vector<XResult>& xrs,
                                    const std::vector<FonRhs>& rhs,
                                    const std::vector<XResult>& fold = {},
                                    const std::vector<std::vector<double>>& fold_y1 = {});

/// The Reel JK cache elements the exchange policy uses, each transformed to the full
/// MO basis once (nmo x nmo): every weighted Fock of the response is a scalar
/// combination of them. Null where the reel holds no element (no core, no exact or
/// range-separated exchange).
struct FockCacheMO {
    SharedMatrix H, J_core, K_core, wK_core;
    std::vector<SharedMatrix> J_act, K_act, wK_act;
};

FockCacheMO build_fock_cache_mo(const studio::Reel& reel,
                                const SharedMatrix& H_core,
                                const scf::FockExchangePolicy& pol,
                                int Ncore);

/// Class rows (n_p x nmo, MO) of the pattern W over the global L space:
///   row u < Ncore:  (sum_L W_L (F^a_L + F^b_L))[u][:]
///   row Ncore + i:  (sum_{L,s} W_L n^s_{L,i} F^s_L)[Ncore+i][:]
/// from the MO cache, plus xc_rows (the pattern's XC class rows; null for HF content).
SharedMatrix class_rows(const FockCacheMO& cache,
                        const scf::FockExchangePolicy& pol,
                        const studio::Cassette& sa_cassette,
                        int Ncore,
                        const std::vector<double>& W,
                        const SharedMatrix& xc_rows);

/// Full MO weighted Fock sum_L (V_a[L] F^a_L + V_b[L] F^b_L) from the MO cache, plus
/// xc_mo (the MO transform of the pattern's AO XC matrix; null for HF content).
SharedMatrix full_fock(const FockCacheMO& cache,
                       const scf::FockExchangePolicy& pol,
                       const studio::Cassette& sa_cassette,
                       int Ncore,
                       const std::vector<double>& V_a,
                       const std::vector<double>& V_b,
                       const SharedMatrix& xc_mo);

/// Assembles the XResult (see above) of every listed deck target of si_cassette
/// over the rotation space `rot`, one per target in list order. A pair's term
/// values are the cassette's and are formed once; each target contributes its
/// pair weight cb_i c_j + cb_j c_i (a composite target: Gamma_H of its slots). The damping chain reads the damped SI
/// element from sir (the cassette's SI result). The Fock channel reads the JK part
/// of the microstate Focks through the MO cache under the exchange policy pol; its
/// XC part is a carrier row of the target's pattern (FockPatternBook::rows).
///
/// dress (non-null, with e0): the dressing response of the listed targets (dress_response); adds the orbital
/// channels of the dressing: the dress_hq cells B[d,q] with weight ub_d z_q + u_d zb_q and H_QQ[q,q'] with
/// zb_q z_q' + zb_q' z_q (microstate-energy, Fock-carrier and ERI terms), zb_q z_q on E_L(dress_q_ms[q]) and
/// e C_L(K_PPS) on W_L; a Spectral response (DressResponse::spectral) its cell weights and no E0 term.
///
/// damping (non-null, B50 live): Na results appended after the targets, the orbital derivative of the damping
/// chain of the SI-state polarizer's density along the span direction b(p, p): with
/// g_b = sum_damped 2 c_i c_j H_ij l(Delta_ij) dA_ij,b (polarizer_walk), l = d ln b50 / dDelta,
///   dg_b/dtheta|_connection-free = sum_i Dr[i][p] de_i/dtheta + sum_damped 2 c_i c_j l dA_ij,p D_ij du_ij/dtheta,
/// i.e. config weights inv_S_i Dr[i][p] on H_ii and pair weights 2 c_i c_j l dA_ij,p on the damped value at fixed
/// factor D_ij (no chain of its own); dA_ij,p = inv_S_i Rd[i][p] - inv_S_j Rd[j][p].
struct DampingChainInput {
    const double* c = nullptr;   ///< c_P (n)
    const double* Rd = nullptr;  ///< n x Na, config-diagonal span rows (polarizer_walk)
    const double* Dr = nullptr;  ///< n x Na, damping rows dg/de_i (polarizer_walk)
};
std::vector<XResult> assemble_X(const studio::grad::GradDeck& deck,
                                const std::vector<int>& target_idx,
                                const RotationSpace& rot,
                                const studio::Cassette& si_cassette,
                                const studio::Cassette& sa_cassette,
                                const reks::SIResult& sir,
                                const studio::Reel& reel,
                                const FockCacheMO& cache,
                                const scf::FockExchangePolicy& pol,
                                int Ncore,
                                const std::vector<int>& active_mo_indices,
                                double hf_exchange_fraction,
                                const DampingChainInput* damping = nullptr,
                                const DressResponse* dress = nullptr,
                                const DressE0* e0 = nullptr);

/// Occupied-row producer of the response JK over the window Cocc = Ca[:, 0:n_p]
/// (core block then the active orbitals). Rows are n_p x nmo:
///   rows(J[B]) = Cocc^T J[B] Ca,
///   rows(X[B]) = Cocc^T sym(k_scale K[B + B^T] + wk_scale wK[B + B^T]) Ca,
///   sym(A) = (A + A^T) / 2 (the SCF's exchange Fock of a symmetric density),
/// of the one-sided class densities B = CY[:, cls] Cocc[:, cls]^T of a rotated
/// column CY = Ca Yt (cls = the core block, then each active orbital) and of the
/// canonical active pair densities E_pq = C_p C_q^T (p <= q; for them the
/// response to E_pq + E_qp). With a kernel symmetric under bra/ket exchange,
/// sym(K[B + B^T]) = K[B] + K[B]^T; the fitted erf kernel and the seminumerical
/// exchange are not. The exchange rows
/// carry the Fock's exchange policy (the exact and the range-separated term at
/// the functional's fractions; wcombine folds both into wK at scale 1). Two
/// integral backends behind one interface, chosen by the SCF JK type: rows of
/// K and wK on the three-index tensors (the plain one and, for wK, the fitted
/// erf right factor beside it) of a MemDFJK, DiskDFJK (in core or on disk) or CDJK,
/// streamed in blocks of the auxiliary index with the sums over it as BLAS-3;
/// generic rows otherwise (jk.compute() on the densities plus row transforms:
/// PK / DIRECT and the composite backends; a DF backend that carries no wK tensor
/// when the policy asks for one has no wK and is refused).
class RowJK {
   public:
    virtual ~RowJK() = default;

    /// rows_J[c][k], rows_X[c][k] (n_p x nmo) for column c of CYs (nso x n_p,
    /// the window columns of Ca Yt) and class k (the core block when Ncore > 0,
    /// then active i). rows_X stays empty without exchange.
    virtual void column_rows(const std::vector<SharedMatrix>& CYs,
                             std::vector<std::vector<SharedMatrix>>& rows_J,
                             std::vector<std::vector<SharedMatrix>>& rows_X) = 0;

    /// Jrows[k], Xrows[k] (n_p x nmo) of the active pairs p <= q in the order
    /// p outer, q from p (k = p Na - p (p - 1) / 2 + q - p); Xrows stays empty
    /// without exchange. Served by a backend made with the pair rows (make_row_jk).
    virtual void pair_rows(std::vector<SharedMatrix>& Jrows,
                           std::vector<SharedMatrix>& Xrows) = 0;
};

/// The RowJK backend of the SCF's JK object: rows of K, and of wK on the two
/// fitted factors, on the half transform scf::half_transform_source gives for the
/// SCF's DF backend; generic rows otherwise (4-index backends, and a DF backend
/// holding no wK tensor when the policy applies wK). The exchange rows follow
/// the policy's terms and scales. with_pairs: the backend serves pair_rows.
/// release_source: a DF pass short of memory may move the JK object's in-core
/// tensors to disk (HalfTransformSource::release) and reports it; otherwise it
/// takes one auxiliary shell and prints nothing.
std::unique_ptr<RowJK> make_row_jk(psi::JK& jk,
                                   const SharedMatrix& Ca,
                                   int Ncore,
                                   const std::vector<int>& active_mo_indices,
                                   const scf::FockExchangePolicy& pol,
                                   bool with_pairs,
                                   bool release_source);

/// What the SI-state polarizer P adds to the response, shared by every column.
/// The environment change of a column is kappa = Delta_theta(Z) + E . beta' over the span E_b (b < n_b),
///   beta' = d_n(y) + sigma + Pi r,   r = g(K kappa) = w + M beta',   lambda = Lambda0 r,
///   w = g(K Delta_theta(Z)),  d_n(y) = Dn y (span coordinates of dD_SA/dn . y),
///   Pi = 2 Q^T Lambda0 + X + D_m Y_m,  B = (1 - Pi M)^-1:  beta' = B (d_n(y) + sigma + Pi w).
/// Relax multipliers (relax rows): y1 = y1_0 + Y_m r,  Y_m = -J^-T U^r_m,
///   U^r_m[:, b] = 2 Phi_m^T Lambda0 e_b + dQ_m[:, b] - s_m G_P[b],  D_m[:, r] = span coordinates of the relax
///   constraint density d rho^(K_prim(r))/dm_r - (dS_KK/dm_r) rho_pol.
/// The normalization term (d rho_P/dp)^T K kappa - <rho_P, K kappa> s_p reads only the span: the core parts
/// 2 s_p <D_core, K kappa> of both cancel, leaving dQ_p . r - s_p G_P . r (G_P the span coordinates of rho_P).
/// Fold column f carries the coefficient (T r)_f: sum_f T[f, b] (fold column f) = 2 Gamma[Lambda0 e_b, c_P]
/// + sum_r Y_m[r, b] (relax pattern r); column f = transition columns (bra V e_l, ket c_P, E_P) of the range
/// basis V of Lambda0 combined with the relax patterns dC^(K_prim(r))/dm_r (weights y1[f]), compressed to the
/// rank of [2 V^T Lambda0; Y_m].
/// Its rows in the (theta | SA FON) equations, per span direction b:
///   U^r[:, b]    = sum_f T[f, b] (fold column f: theta rows | SA FON rows) + [0 | dQ[:, b] - s G_P[b]],
///   U^beta[:, b] = [R_theta(K E_b) | 0];
///   Ueff = U^r (1 + M B Pi) + U^beta B Pi  (acts on w),  Usig = U^r M B + U^beta B  (acts on sigma and Dn y).
/// The FON Schur fold reads Omega_L = Omega + Usig_theta Dn and B_ss = H_nn + Usig_n Dn (nonsymmetric).
struct PolarizerFold {
    int n_b = 0;
    int n_l = 0;
    int n_sa = 0;
    std::vector<XResult> columns;         ///< fold columns: W_L, carriers, M_value (X released into Ueff_th)
    std::vector<std::vector<double>> y1;   ///< relax weights of each fold column (n_relax each; empty: none)
    std::vector<SharedMatrix> M_kernel;    ///< carrier-kernel crew rows per fold column (null without carriers)
    std::vector<double> T;                 ///< n_l x n_b
    std::vector<SharedMatrix> span_rows;   ///< rows of K E_b on the polarizer window, G_P-scaled (CrewRows layout)
    std::vector<double> M, Pi, B;          ///< n_b x n_b
    std::vector<double> Dn;                ///< n_b x n_sa
    std::vector<std::vector<double>> sigma;    ///< span coordinates of each solve column's source (n_b each)
    std::vector<double> Ueff_th;           ///< n_b x n_rot (row c: the theta part of column c)
    std::vector<double> Ueff_n;            ///< n_sa x n_b
    std::vector<std::vector<double>> omega_L;  ///< n_sa x n_rot
    std::vector<double> Bss_lu;            ///< LU (row-major DGETRF) of B_ss on the SA sum-facet tangents
    std::vector<int> Bss_piv;
    double rcond = -1.0;                   ///< 1-norm reciprocal condition number of 1 - Pi M (DGECON)
};

/// The inputs of build_polarizer_fold at the SI-state polarizer P (cassette of P, root P, vector c_P).
///   Q, Lambda0: n_SI x n_b (polarizer walk, si::polarizer_response); X: n_b x n_b; dQ: n_sa x n_b, the rows
///   c_P^T (dR_b/dn_v) c_P of the free SA variables; span: kernel_images of the span (rows, act = M); s: SA rows
///   of the dES channel at bra = ket = c_P; gP: span coordinates of G_P; Dn: n_b x n_sa; Pi_m = D_m Y_m (n_b x n_b);
///   columns / Y / y1 / T: the fold columns (theta rows, SA FON rows, relax weights) and their coefficients.
struct PolarizerFoldInput {
    int n_b = 0;
    std::vector<double> Q, Lambda0, X, dQ, T, s, gP, Dn, Pi_m;
    std::vector<double> M;  ///< n_b x n_b span kernel, M[a][b] = <E_a, K E_b> = span.act[b][a]
    EnvRows span;
    std::vector<XResult> columns;
    std::vector<std::vector<double>> Y, y1;
    si::PolarizerResponse response;  ///< Lambda0 with its near partners and conditioning
};

/// The PolarizerFoldInput of root `root` of SI cassette `cassette` (si_cassette, its SI result sir with pair
/// slots and every retained root; Davidson path: the computed roots) at the polarizer of frame: one final
/// polarizer walk over the response variables of the cassette's sector (relax FONs included); one env_response
/// over the n_b span densities (kernel_images); si::polarizer_response (tol: complement solve, degen_tol: near
/// partners); the range basis of Lambda0 (DGEQP3, rank at roundoff); the fold deck -- the column bra = ket = c_P
/// for the dES channel s and the transition columns (bra V e_l, ket c_P, E_P) -- through assemble_Y (reads
/// reel.fock_act) and assemble_X; with relax variables of the sector the relax correction Y_m, Pi_m and the merged
/// fold columns (PolarizerFold). relax_pools[s]: the pool fon_relax used in sector s; dG_sa: relax_sa_rows.
PolarizerFoldInput polarizer_setup(const studio::grad::GradDeck& deck,
                                   int cassette,
                                   int root,
                                   const FonSystem& fsys,
                                   const RotationSpace& rot,
                                   const studio::Cassette& si_cassette,
                                   const studio::Cassette& sa_cassette,
                                   const std::vector<studio::Cassette>& relax_pools,
                                   const std::vector<double>& dG_sa,
                                   const reks::SIResult& sir,
                                   const studio::Reel& reel,
                                   const EnvFrame& frame,
                                   const FockCacheMO& cache,
                                   const scf::FockExchangePolicy& pol,
                                   int Ncore,
                                   const std::vector<int>& active_mo_indices,
                                   const ActiveEriTiles& active_eri,
                                   double hf_exchange_fraction,
                                   double tol,
                                   double degen_tol);

class AEffEngine;

/// Completes the fold columns (class rows of book.fold, carrier kernel through A) and forms every matrix of
/// PolarizerFold; one DGETRF + DGECON of 1 - Pi M and one DGETRF of B_ss. cache: the MO Fock cache of the run.
/// sigma (env_source_coords of the solve columns) is kept; the RHS correction Usig sigma_t is applied to every
/// solve column here (xrs[t].X, rhs[t].Y[sa]), Usig formed per rotation block and not stored.
PolarizerFold build_polarizer_fold(PolarizerFoldInput in,
                                   const AEffEngine& A,
                                   const FonSystem& fsys,
                                   const FockPatternBook& book,
                                   const FockCacheMO& cache,
                                   const studio::Cassette& sa_cassette,
                                   const scf::FockExchangePolicy& pol,
                                   int Ncore,
                                   const std::vector<int>& active_mo_indices,
                                   std::vector<std::vector<double>> sigma,
                                   std::vector<XResult>& xrs,
                                   std::vector<FonRhs>& rhs);

/// Active block (row-major Na x Na) of dGamma = Gamma[W] - s D_pol + (1/2) sum of the carriers' A of a pattern W
/// (global L space), s = sum_L W_L: diag(g_i) - s G_pol (+ carriers); the core parts cancel.
std::vector<double> env_source_block(const studio::Cassette& sa_cassette, const std::vector<double>& W,
                                     const CarrierAggregates* carriers, const EnvFrame& frame);

/// Span coordinates sigma_t of the source dGamma_t of every solve column t (pattern book.W[book.targets[t]],
/// carriers xrs[t].carriers).
std::vector<std::vector<double>> env_source_coords(const FockPatternBook& book, const std::vector<XResult>& xrs,
                                                   const studio::Cassette& sa_cassette, const EnvFrame& frame);

/// Matrix-free SA response operator A_eff = A - Omega H_nn^{-1} Omega^T
/// over the full rotation space, absolute convention, plus the
/// carrier-kernel RHS channel. Precomputes every target-independent piece
/// from the pattern book and the MO JK cache: the SA-ensemble weighted Focks
/// (full MO; 1e commutator channel) and the per-variable Omega class rows and
/// vectors (FON fold); every apply's Schur fold solves with the LU factor of
/// H_nn kept in fsys (FonSystem::H_nn_lu). The 2e
/// channel runs one RowJK round per apply; with XC content (the book carries
/// pattern rows) it adds the per-microstate f_xc kernel (xc::MicrostateXC::compute_response
/// at each L's densities, alpha-beta coupled) to the same row aggregates over
/// `set`, the microstates of the global L space. With environment terms (env not
/// null) every apply adds the rows of env_response at the SA density change of the
/// rotation, one kernel call per term for all columns, and the Omega class rows
/// carry env->rows of their variables.
class AEffEngine {
   public:
    /// release_source: make_row_jk.
    AEffEngine(const RotationSpace& rot,
               const FonSystem& fsys,
               const studio::Cassette& sa_cassette,
               const studio::Reel& reel,
               const scf::FockExchangePolicy& pol,
               int Ncore,
               const std::vector<int>& active_mo_indices,
               psi::JK& jk,
               xc::MicrostateXC* xc,
               const FockPatternBook& book,
               const FockCacheMO& cache,
               xc::MicrostateSet set,
               const EnvKernel* env,
               bool release_source);

    /// A_eff * Y per column of Ys, absolute: -2 x the crew-row antisym of
    /// lagrangian_fock_B_block, minus the Omega H_nn^{-1} Omega^T fold. One
    /// RowJK round serves every column. Bs receives the B(Y) matrices the
    /// fold read (one per column); applied to a converged Z it is B(Z).
    /// With a polarizer fold: A_eff Y = A Y + Ueff_th w - Omega_L B_ss^{-1} Omega_R(Y),
    /// Omega_R(Y) = Omega^T Y + Ueff_n w, w the span image of the column's kernel call.
    std::vector<std::vector<double>> apply_block(
        const std::vector<std::vector<double>>& Ys,
        std::vector<SharedMatrix>& Bs) const;

    /// Crew-row theta-directional derivative of the SA Lagrangian-Fock rows
    /// along each antisymmetric Y: row-class rows of the 1e commutators
    /// [G, Yt] + the 2e trial-density kernel rows. One RowJK round for all
    /// Ys (the per-(L,spin) trial slots are Y-independent; only the left
    /// factors differ per column). span (non-null, environment terms): per
    /// column the span image w (EnvRows::act) of the same kernel call.
    std::vector<SharedMatrix> lagrangian_fock_B_block(
        const std::vector<std::vector<double>>& Ys,
        std::vector<std::vector<double>>* span = nullptr) const;

    /// SI-state polarizer (null: the SA polarizer).
    void set_polarizer_fold(std::shared_ptr<PolarizerFold> fold) { fold_ = std::move(fold); }
    const PolarizerFold* polarizer_fold() const { return fold_.get(); }
    /// Frees the operator rows of the polarizer fold (Ueff_th, Omega_L, kernel rows of the span, fold columns)
    /// once the solve has merged them into its columns; the sizes and matrices of n_b stay.
    void release_polarizer_rows();
    /// Span image w (n_b values) of the column whose B(Y) the last apply_block returned; zeros for any other
    /// matrix.
    std::vector<double> span_image(const SharedMatrix& B) const;
    /// (FON block)^{-1} b over the free SA variables: H_nn, or B_ss with a polarizer fold.
    std::vector<double> fon_solve(const std::vector<double>& b) const;
    /// Theta row of FON variable v in the Schur fold: Omega_v, Omega_L[v] with a polarizer fold.
    const std::vector<double>& omega_left(int v) const { return fold_ ? fold_->omega_L[v] : omega_[v]; }
    /// FON rows of the operator on Y: Omega^T Y, plus Ueff_n w of the span image w with a polarizer fold.
    std::vector<double> fon_rows(const std::vector<double>& Y, const std::vector<double>& span) const;
    /// Environment kernel use of lagrangian_fock_B_block: densities and env_response calls.
    long long env_densities() const { return env_densities_; }
    int env_calls() const { return env_calls_; }

    /// Pulay correction of the Z channel: delta = [Zt, B0] with
    /// B0 the class-row crew matrix at C^SA weights (core rows of G_tot,
    /// active row i of G_i, virtual rows zero). B(Z) + delta
    /// = the crew form (1/2) M^{Zg,T} -- same 2e rows, the 1e
    /// class-row terms cancel in the difference. antisym(delta) =
    /// [Zt, antisym(B0)] = O(|g_SA|), so the W~ Pulay weights read the
    /// corrected matrix while the multiplier algebra keeps the Jacobian form.
    SharedMatrix lagrangian_fock_W_delta(const std::vector<double>& Z) const;

    /// Kernel (potential-response) channel of the RHS: J - g K contraction of
    /// each target's carrier aggregates (xrs[t].carriers), occupation-pattern
    /// rows of each carrier's microstate, accumulated onto xrs[t].X; M_outs[t]
    /// (nullable) also receives the kernel Lagrangian-Fock rows for the Pulay
    /// weights. One RowJK pair round for every target.
    void add_carrier_kernel_block(std::vector<XResult>& xrs,
                                  const std::vector<SharedMatrix>& M_outs) const;

    /// Omega_v . Y for every free SA variable (flat fsys.sa order).
    std::vector<double> omega_dot(const std::vector<double>& Y) const;

    /// Omega_v[t] = d2E_SA/dn_v dtheta_t, absolute.
    const std::vector<double>& omega_row(int v) const { return omega_[v]; }

    /// Exact 1e + Schur-fold diagonal of A_eff per rotation pair (the 2e channel is left out).
    std::vector<double> signed_diagonal() const;
    /// Preconditioner diagonal of solve_gcr_block: |signed_diagonal()|.
    std::vector<double> diagonal() const;

    /// Orbital gradient dE_SA/dtheta_pq = -2 (G^(p)_pq - G^(q)_pq) at fixed FONs, absolute: G^(u) the
    /// weighted SA Fock of the class of u (G_tot core, G_i active, zero virtual).
    std::vector<double> gradient() const;

    /// f_xc functional-derivative slices at the base densities of the
    /// weighted SA microstates (the pattern sweep's memo; null or partial):
    /// keys without a slab are evaluated per grid block in every response apply.
    void set_memo(std::shared_ptr<xc::MicrostateKernelMemo> memo) { memo_ = std::move(memo); }

    /// Occupation-pattern Lagrangian-Fock rows of the SA fold sum_v y_v
    /// dC^SA_L/dn_v (nmo x nmo): row u core = sum_v y_v R_v[u][:], row
    /// active i = sum_v y_v R_v[Ncore+i][:] with R_v the Omega class rows,
    /// virtual rows zero.
    SharedMatrix sa_fold_fock(const std::vector<double>& y) const;

    /// Stage bucket for the per-apply split (grad_cg_jk / grad_cg_xc /
    /// grad_cg_algebra) and the solve_targets pre-CG stages; null disables
    /// the timers.
    void set_stage_bucket(StageBucket* bucket) { stages_ = bucket; }
    StageBucket* stage_bucket() const { return stages_; }

    const RotationSpace& rot() const { return rot_; }
    int nmo() const { return nmo_; }

   private:
    StageBucket* stages_ = nullptr;
    const RotationSpace& rot_;
    const FonSystem& fsys_;
    const studio::Cassette& sa_cassette_;
    const studio::Reel& reel_;
    scf::FockExchangePolicy pol_;
    int Ncore_;
    std::vector<int> active_mo_;
    std::unique_ptr<RowJK> row_jk_;        ///< occupied JK rows of the 2e channels
    bool use_x_ = false;                   ///< the policy carries an exchange term
    xc::MicrostateXC* xc_ = nullptr;       ///< f_xc kernel; null = HF content
    bool kernel_xc_ = false;               ///< the book carries XC pattern rows
    const EnvKernel* env_ = nullptr;       ///< environment terms; null = none
    SharedMatrix env_window_;              ///< f_u C_occ[:, u] of the environment frame (nso x n_p)
    std::shared_ptr<PolarizerFold> fold_;  ///< SI-state polarizer; null = the SA polarizer
    /// Span images of the columns of the last apply_block, keyed by their B(Y).
    mutable std::vector<std::pair<const Matrix*, std::vector<double>>> last_span_;
    mutable long long env_densities_ = 0;
    mutable int env_calls_ = 0;

    /// Every global microstate L (catalog + extras) as occupation strings over
    /// the active window: the f_xc base densities, indexed by L.
    xc::MicrostateSet set_;
    /// f_xc slices memoized at the weighted SA base densities; null when none fit.
    std::shared_ptr<xc::MicrostateKernelMemo> memo_;

    int nmo_ = 0;
    int nso_ = 0;
    int n_active_ = 0;
    std::vector<int> cls_;        ///< 0 core, 1 active, 2 virt
    std::vector<int> act_order_;  ///< MO -> active order, -1 otherwise
    std::vector<double> C_sa_;    ///< SA-ensemble per-L weights (incl. extras)
    std::vector<int> Ls_;         ///< the SA microstates of nonzero weight
    std::vector<double> w_sa_;    ///< C_sa_ on Ls_, zero elsewhere: the response columns' w
    /// Occupation pattern sums of the SA ensemble over its microstates L
    /// (na, nb the active occupations of L): S0 = sum_L C_L,
    /// S1_i = sum_L C_L (na_i + nb_i), S2_ij = sum_L C_L (na_i + nb_i)(na_j + nb_j),
    /// T2_ij = sum_L C_L (na_i na_j + nb_i nb_j) -- the weights that fold the
    /// occupied JK rows of any density of the form C_L (B N^s_L + transpose).
    double S0_ = 0.0;
    std::vector<double> S1_, S2_, T2_;

    /// Full MO weighted SA Focks: G_tot = sum_{L,s} C^SA_L F^s_L and
    /// G_i = sum_{L,s} C^SA_L n^s_{i,L} F^s_L (1e commutator channel).
    SharedMatrix G_tot_;
    std::vector<SharedMatrix> G_act_;

    /// Class rows (n_p x nmo) of the Omega patterns W = dC^SA_L/dn_v and the
    /// Omega_v rotation-space vectors, absolute, one per free SA variable.
    std::vector<SharedMatrix> omega_rows_;
    std::vector<std::vector<double>> omega_;
};

/// First and second derivatives of Et(C) = min_x E_SA(C, x), the SA-REKS energy with relaxed FONs, over the
/// orbital rotations at the orbitals C and FONs x of the live reel:
///   gt = g - Om^T H_nn^{-1} g_n,
///   Et(C exp(Y)) = Et(C) + gt . Y + 1/2 Y . Ht Y + O(Y^3),
///   Ht Y = At Y + 1/2 [Y, Gam],                            Ht symmetric,
///   gt(C exp(t Y)) = gt(C) + t At Y + O(t^2),              At = A - Om^T H_nn^{-1} Om,
/// g the orbital gradient and g_n the FON gradient of E_SA at (C, x), Gam the antisymmetric matrix of g,
/// Om = d2E_SA/dn dtheta, H_nn the FON Hessian over the free FONs with the environment curvature (FonSystem);
/// A = AEffEngine without the fold. No assumption is made on g.
/// Reads the reel and releases nothing in it. Valid until the next Fock build of the reel; with XC content
/// it holds the chi cache of xc, so one instance lives at a time. The JK object keeps its in-core integrals.
class SaJacobian {
   public:
    /// H, E_L: the core Hamiltonian with the environment potential V[D_SA(C, x)], and the microstate energies in
    /// it up to a constant common to every L. env: the environment terms that enter At (every one with a
    /// kernel); without terms none does. fon_floor, fon_margin: the SA box (build_fon_system). jk, xc (null
    /// without XC content): the engines of the SCF.
    SaJacobian(const studio::Cassette& sa_cassette, const studio::Reel& reel, const SharedMatrix& H,
               const std::vector<double>& E_L, EnvFrame env, const scf::FockExchangePolicy& pol, int Ncore,
               const std::vector<int>& active_mo_indices, const std::array<double, studio::kMaxGen>& fon_floor,
               double fon_margin, psi::JK& jk, xc::MicrostateXC* xc);
    ~SaJacobian();
    SaJacobian(const SaJacobian&) = delete;
    SaJacobian& operator=(const SaJacobian&) = delete;

    /// Rotations (p, q) of the gradient and of Ht. A pair with n^s_Lp = n^s_Lq (core 1, virtual 0) in every
    /// microstate L that E_SA or a derivative dE_SA/dn_v of a free FON weights has g_pq = (Ht Y)_pq = 0 for
    /// every Y and is left out.
    const RotationSpace& space() const { return rot_; }
    /// gt over space().
    const std::vector<double>& gradient() const { return gt_; }
    /// Gam: rotation_rows of g, the rows of core and active MOs.
    const SharedMatrix& gradient_matrix() const { return Gam_; }
    /// Ht Y.
    std::vector<double> apply(const std::vector<double>& Y) const;
    /// At and its diagonal.
    const AEffEngine& engine() const { return *engine_; }

   private:
    xc::MicrostateXC* xc_;
    std::unique_ptr<EnvKernel> env_;  ///< null without environment terms
    FonSystem fsys_;                  ///< free SA FONs, no relax variables
    RotationSpace rot_;
    std::unique_ptr<AEffEngine> engine_;  ///< refers to env_, fsys_, rot_
    std::vector<double> gt_;
    SharedMatrix Gam_;
};

/// Shared-subspace minimum-residual solve (GCR with full orthogonalization,
/// Eisenstat, S. C.; Elman, H. C.; Schultz, M. H. SIAM J. Numer. Anal. 1983,
/// 20, 345) of A_eff Z_t = -RHS_t for every target at once; returns Z_t with
/// |A Z_t + RHS_t| <= tol * max(1, |RHS_t|). All targets share one search
/// space span{p_j} whose images q_j = A p_j are kept orthonormal; each Z_t is
/// the least-squares solution over that space, so the residual of every
/// target is minimal over every direction any target has generated. A round
/// adds the Jacobi-preconditioned residual of each open target through ONE
/// batched apply_block, minus the residuals dependent on the round's earlier
/// ones, which propose no column (roots whose SI energies sum to the SA energy
/// have antiparallel RHSs); the dependence threshold follows tol, since a
/// direction orthogonalized down to eta of its norm carries the apply's
/// roundoff into the recursive residual as eps/eta. A_eff need be neither definite
/// (saddle-type SA solutions) nor exactly symmetric: a target whose residual a
/// round moves by no more than eta |R_t| (R_t . A M^{-1} R_t = 0) goes on with
/// M^{-1} q_j of its own last image q_j.
/// Converged solutions are applied once more, batched: Bs[t] receives B(Z_t),
/// the Lagrangian-Fock Jacobian matrix of the solution, and resid_norms[t]
/// the explicit |A Z_t + RHS_t| (a target whose recursive residual drifted
/// below tol continues from the explicit one). n_applies[t] counts that
/// target's columns in the applies, n_rounds the rounds to convergence.
/// max_iter caps the rounds (throws).
/// print_lvl > 0 prints header ("key = value" lines), solver settings, the
/// convergence table and the number of rounds.
std::vector<std::vector<double>> solve_gcr_block(
    const AEffEngine& A,
    const std::vector<std::vector<double>>& RHSs,
    double tol, int max_iter,
    std::vector<int>& n_applies,
    std::vector<double>& resid_norms,
    std::vector<SharedMatrix>& Bs,
    int& n_rounds,
    int print_lvl = 0,
    int reks_debug = 0,
    const std::string& header = "");

/// One target's response solution: Z over the rotation space, the SA FON
/// multipliers y, the relax multipliers y1 (all absolute).
struct TargetSolution {
    std::vector<double> Z;
    std::vector<double> y;
    std::vector<double> y1;
    CarrierAggregates carriers;
    /// Effective microstate weights C_eff = sum coef W_p over the book's patterns: the target
    /// pattern (1), the SA weight derivative patterns (y), the polarizer fold patterns.
    PatternCoefs coef;
    SharedMatrix M_value;    ///< value-channel crew rows incl. y1 theta rows, CrewRows layout (n_p x nmo)
    SharedMatrix M_kernel;   ///< carrier-kernel crew rows; null without carriers
    SharedMatrix B;          ///< B(Z): Lagrangian-Fock Jacobian rows along Z (Jacobian form)
    int solve_applies = 0;   ///< this target's columns in the A_eff applies
    double rhs_norm = 0.0;
    double solve_resid = 0.0;  ///< explicit |A_eff Z + RHS| of the solution
    int solve_rounds = 0;      ///< rounds of the batched solve that produced Z
};

/// Full response solve of EVERY deck target, batched:
///   per target: X_m (the assembled XResult xrs[t] plus the occupation
///   channel's class rows, relax fold included); ONE carrier-kernel JK serves
///   all targets; per target: Schur fold A_eff Z = -X' + Omega H_nn^{-1} Y';
///   ONE block GCR solves all targets (one A_eff application per round); per
///   target: back-substitution y = -H_nn^{-1} (Y' + Omega^T Z).
/// xrs / rhs are consumed; the class rows of the target patterns come from
/// book / cache, and cache (consumed) is released once they are folded.
/// Returns one TargetSolution per deck target, deck order.
///
/// The last n_pairs entries of xrs are the coupling-pair columns, each solved as an
/// ordinary target with source h_IJ = (E_J - E_I) d_IJ.
/// header ("key = value" lines) gains an "Equations" line;
/// target_labels (one per xrs entry, e.g. "S1 (cassette 0)", "S0-S1 (cassette 0)"
/// for a pair) name the equations in the printout; missing entries get
/// positional names.
///
/// With environment terms (env not null) one kernel call per term serves every target:
/// the density dGamma_t = Gamma_t - s_t D of target t (Gamma_t: the occupations of its
/// pattern plus the active pair densities of its Fock carriers, s_t = sum_L W^t_L) gives
/// rows folded like the class rows and a FON channel added to Y[sa]. With a polarizer fold on A
/// (SI-state polarizer) no kernel call is made here: the span coordinates sigma_t of dGamma_t entered
/// X and Y[sa] at build_polarizer_fold, the FON Schur fold reads Omega_L and B_ss, and after the solve each
/// column gains its fold-column combination (lambda pattern, relax weights, damping-chain rows with the Xi part
/// of its density) and its state-P rows (PolarizerFold).
std::vector<TargetSolution> solve_targets(
    const RotationSpace& rot,
    const FonSystem& fsys,
    const AEffEngine& A,
    std::vector<XResult> xrs,
    std::vector<FonRhs> rhs,
    const FockPatternBook& book,
    FockCacheMO cache,
    const studio::Cassette& sa_cassette,
    const studio::Reel& reel,
    const scf::FockExchangePolicy& pol,
    int Ncore,
    const std::vector<int>& active_mo_indices,
    int n_pairs = 0,
    double solve_tol = 1e-9,
    int solve_max_iter = 200,
    int print_lvl = 1,
    int reks_debug = 0,
    const std::string& header = "",
    const std::vector<std::string>& target_labels = {},
    const EnvKernel* env = nullptr);

}  // namespace cpreks
}  // namespace reks
}  // namespace psi

#endif  // REKS_CPREKS_H
