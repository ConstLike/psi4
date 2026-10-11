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
#include "reks_stage.h"
#include "reks_xc.h"

#include <array>
#include <map>
#include <memory>
#include <utility>
#include <vector>

namespace psi {

class JK;

namespace reks {

class ActiveEriTiles;

/// CP-REKS coupled-perturbed response: FON and orbital-rotation Lagrange
/// multipliers for state and residual-NAC targets (Y/X assembly, batched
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

/// The FON block of the CP-REKS response: the run's variable lists with the
/// SA-side Hessian H_nn (dense over the free SA variables) and the fon_relax
/// Jacobian J (nonsymmetric, primary-config rows, relax x relax).
/// Flat y-ordering: all SA variables (deck.sa_vars order: gen-major, then
/// sector, slot and comp ascending) then all relax variables (same order as
/// deck.relax_vars). H_nn and J couple variables of one sector only: a config
/// reads the snapshot of its own sector.
struct FonSystem {
    std::vector<FonVar> sa;
    std::vector<FonVar> relax;
    std::vector<int>    relax_primary;   ///< K_prim per relax var

    /// H_nn over the free SA variables, row-major n_sa x n_sa in the order of
    /// `sa` (H_nn[v,w] = sum_L d2C^SA_L/dn_v dn_w E_L).
    std::vector<double> H_nn;

    /// Relax Jacobian J[r,s] = dG_r/dn_s, G_r = dH_{K_prim(r)}/dn_r over the
    /// SI pool of r's sector; row-major |relax| x |relax|. Every entry analytic
    /// (primary-config second weight derivatives, mixed across DOFs of any
    /// generations).
    std::vector<double> J;

    int n_sa() const { return static_cast<int>(sa.size()); }
    int n_relax() const { return static_cast<int>(relax.size()); }
};

/// Build the FON block from the deck's v-range, each DOF classified against the
/// box its optimizer converged it in: frozen when clamped on a box edge with
/// the residual pushing through it, free when stationary within stat_tol in
/// the DOF's own units. The SA box is the SCF's, [lo, sa_fon_ceiling]:
/// ceiling = 2 - REKS_FON_MICRO_BOUND_MARGIN, lo = sa_fon_floor[gen] (REKS_<G>_FON)
/// if >= 0, else 2 - ceiling (= the margin).
/// The relax box is fon_relax's. relax_pools[s] must be the SI pool of run sector
/// s the energy run's fon_relax used (the deck derived relax_vars from it); every
/// variable is read in its own sector's snapshot fon_state[s]. Throws on a DOF
/// that is neither -- an unconverged FON, or a primary-K attribution that
/// disagrees with what fon_relax actually converged.
FonSystem build_fon_system(const studio::grad::GradDeck& deck,
                           const studio::Cassette& sa_cassette,
                           const std::vector<studio::Cassette>& relax_pools,
                           const std::vector<studio::FONSnapshot>& fon_state,
                           const std::vector<double>& E_L,
                           const std::array<double, studio::kMaxGen>& sa_fon_floor,
                           double sa_fon_ceiling,
                           double stat_tol = 1e-5);

/// Y_m of every listed target of one SI cassette over the full flat v-range
/// (sa then relax), one vector per target in list order:
/// Y_m[v] = sum_K w_KK dH_KK/dn_v
///        + sum_{K<L} w_KL ( d(D_KL H_KL)/dn_v - E_m dS_KL/dn_v ),
/// with the damping chain D dH + H dD on damped pairs (PairShape::damped) under
/// fractional HF exchange (mirrors si::build_hamiltonian), bare dH otherwise.
/// Weights: state target w_KK = c_K^2, w_KL = 2 c_K c_L; transition column
/// (c_bra set) w_KK = b_K c_K, w_KL = b_K c_L + b_L c_K with b = c_bra --
/// the frozen-coefficient FON rows of a_I^T (H - E_J S) a_J. The
/// rank-deficient-S eigenvalue correction applies to state targets only.
/// The pair derivatives dH/dn, dS/dn depend on the cassette alone, so they are
/// evaluated once and every target's weights are applied to them in the same
/// pass. target_idx lists deck targets of si_cassette. sir is the cassette's SI
/// result: its damped Hamiltonian feeds the damping chain and, with its blocked
/// overlap, the rank-deficient-S correction (H c, S c, S^+ c); the targets'
/// (c, E_m) are its eigenpairs, built at the snapshot fon_state[s] of the
/// cassette's run sector s. The FON channel reaches the variables of sector s;
/// the lagrangian channel (SI couplings through the SA lagrangians) reaches the
/// SA variables of every sector through dW, the lagrangian derivatives over the SA
/// variables (dW.var = positions in fsys.sa), each at its own snapshot.
/// fock_aa_row/fock_aa are reel.fock_aa_row/reel.fock_aa: the active block of each
/// microstate's MO Fock spin difference, which is what the SI coupling channels read.
std::vector<std::vector<double>> assemble_Y(const studio::grad::GradDeck& deck,
                                            const std::vector<int>& target_idx,
                                            const FonSystem& fsys,
                                            const studio::Cassette& si_cassette,
                                            const studio::Cassette& sa_cassette,
                                            const reks::SIResult& sir,
                                            const std::vector<studio::FONSnapshot>& fon_state,
                                            const std::vector<double>& E_L,
                                            const studio::grad::LagrangianDerivs& dW,
                                            const std::vector<int>& fock_aa_row,
                                            const std::vector<double>& fock_aa,
                                            const ActiveEriTiles& active_eri,
                                            const std::vector<double>& lagrangians,
                                            double hf_exchange_fraction);

/// Relax multipliers, solved first (the n_relax Lagrangian row has no Z/y_SA
/// coupling): y1 = -J^{-T} Y[relax]. Y is the flat assemble_Y vector; returns
/// y1 of length n_relax (empty when the run has no relax variables).
std::vector<double> solve_relax_multipliers(const FonSystem& fsys,
                                            const std::vector<double>& Y);

/// The FON side of one target's response RHS: Y (assemble_Y with the relax
/// forcing y1 . dG/dn_sa folded into its SA block) and the relax multipliers y1.
struct FonRhs {
    std::vector<double> Y;
    std::vector<double> y1;
};

/// Y and y1 of every solve column: Y_m of each deck target (assemble_Y), then the
/// given extra_Y (full v-range, sa then relax; the residual-NAC columns' -w) in
/// order; for every column y1 = -J^{-T} Y[relax] -> Y[sa] += y1 . dG/dn_sa (the
/// relax Jacobian rows over the SA variables of the relax variable's sector, same
/// policy as J). Each target indexes its own entry of si_cassettes; si_results is
/// in the same order; relax_pools[s] is the pool fon_relax used in sector s.
std::vector<FonRhs> assemble_fon_rhs(const studio::grad::GradDeck& deck,
                                     const FonSystem& fsys,
                                     const std::vector<studio::Cassette>& si_cassettes,
                                     const std::vector<reks::SIResult>& si_results,
                                     const studio::Cassette& sa_cassette,
                                     const std::vector<studio::Cassette>& relax_pools,
                                     const studio::Reel& reel,
                                     const std::vector<int>& active_mo_indices,
                                     const ActiveEriTiles& active_eri,
                                     double hf_exchange_fraction,
                                     std::vector<std::vector<double>> extra_Y = {});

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

/// Residual-NAC FON weight w for the adiabatic state pair (I, J):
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

/// Builds `pairs`/`index` above for MOs 0..nmo-1: core = [0, Ncore), active =
/// active_mo_indices, virtual = the remainder.
RotationSpace make_rotation_space(int nmo, int Ncore,
                                  const std::vector<int>& active_mo_indices);

/// The potential-response carriers of one target (X_m's kernel channel, nuclear
/// channels (E) and (F)), summed at emission over its coupling terms -- every
/// consumer reads only these sums, which are linear in the term weights. A term
/// weight folds the config-pair weight (2 c_K c_K' for a state target,
/// b_K c_K' + b_K' c_K for a transition column), the term coefficient, the FON
/// prefactor and the damping factor.
///
/// fock_A: per (microstate L of the global SA space, spin s) the symmetric
/// nact x nact aggregate of the three-orbital (K2b) terms' weight * C_s' C_r^T
/// one-sided transition densities, S^{L,s}[r][s'] = S^{L,s}[s'][r] = sum of the
/// term weights at (r, s') and at (s', r); row-major block (2 L + s) nact^2, an
/// all-zero block = no carrier of that (L, s).
///
/// lag_W: the one-orbital (lagrangian) terms' weights per lagrangian pair,
/// W[from][to] row-major. The pair's expansion over the SA ensemble is
/// rank-structured: every weighted SA microstate L carries per spin the
/// aggregate C^SA_L (N^s_L W + W^T N^s_L), N^s_L its active occupations, i.e.
/// the density C^SA_L (Ca_act W^T N^s_L Ca_act^T + transpose) -- the shape of a
/// xc::ResponseColumn with w = C^SA and CY_occ = [0_core | Ca_act W^T], and
/// every ensemble contraction of it is a pattern sum over C^SA_L n^s_{L,from}.
///
/// eri_W: the K2c ERI terms' Coulomb weights, nact^2 x nact^2 row-major,
/// W[(p,q)][(r,s)] = sum of the term weights at the raw index positions of
/// (p,q|r,s); the rotation channel reads MO elements of J(C_x C_y^T) over the
/// term's orbital pairs, the nuclear channel (F) the cross-Coulomb pair bilinears.
struct CarrierAggregates {
    int n_active = 0;
    std::vector<double> fock_A;
    std::vector<double> lag_W;
    std::vector<double> eri_W;

    /// Zeroed tables for n_total microstates over nact active orbitals.
    void allocate(int n_total, int nact) {
        n_active = nact;
        fock_A.assign(static_cast<size_t>(n_total) * 2 * nact * nact, 0.0);
        lag_W.assign(static_cast<size_t>(nact) * nact, 0.0);
        eri_W.assign(static_cast<size_t>(nact) * nact * nact * nact, 0.0);
    }
    int n_total() const {
        const size_t na2 = static_cast<size_t>(n_active) * n_active;
        return na2 ? static_cast<int>(fock_A.size() / (2 * na2)) : 0;
    }
    const double* fock_block(int L, int spin) const {
        return fock_A.data() + (static_cast<size_t>(L) * 2 + spin) * n_active * n_active;
    }
    void add_fock(int L, int spin, int r, int s, double weight) {
        double* A = fock_A.data() + (static_cast<size_t>(L) * 2 + spin) * n_active * n_active;
        A[static_cast<size_t>(s) * n_active + r] += weight;
        A[static_cast<size_t>(r) * n_active + s] += weight;
    }
    void add_lag(int from, int to, double weight) {
        lag_W[static_cast<size_t>(from) * n_active + to] += weight;
    }
    void add_eri(int p, int q, int r, int s, double weight) {
        const size_t na2 = static_cast<size_t>(n_active) * n_active;
        eri_W[(static_cast<size_t>(p) * n_active + q) * na2 + static_cast<size_t>(r) * n_active + s] += weight;
    }
    bool fock_block_nonzero(int L, int spin) const {
        const double* A = fock_block(L, spin);
        const size_t na2 = static_cast<size_t>(n_active) * n_active;
        for (size_t k = 0; k < na2; ++k)
            if (A[k] != 0.0) return true;
        return false;
    }
    bool any_lag() const {
        for (double w : lag_W)
            if (w != 0.0) return true;
        return false;
    }
    bool any_eri() const {
        for (double w : eri_W)
            if (w != 0.0) return true;
        return false;
    }
    /// [0_core | Ca_act W^T] over the occupied window [0, Ncore + nact): the CY_occ
    /// of the lagrangian channel's response column (Ca's active columns at
    /// [Ncore, Ncore + nact)), scaled; null when W == 0.
    SharedMatrix lag_CY_occ(const SharedMatrix& Ca, int Ncore, double scale) const;
};

/// X_m of one target over the rotation space, WITHOUT the potential-response
/// (kernel) channel -- that channel contracts the carrier aggregates through
/// the batched JK/f_xc kernel apply. X holds the occupation-difference channel
/// (diagonal + off-diagonal E + damping chain) and the stored-arows rotation
/// entries of the Fock/lagrangian channels.
struct XResult {
    std::vector<double> X;                ///< X_m[pq] = d(c^T H c)/dtheta_pq
                                          ///< (transition column:
                                          ///< d(c_bra^T H c)/dtheta_pq), absolute
    SharedMatrix M_value;                 ///< value-channel Lagrangian Fock (MO),
                                          ///< crew rows (1/2) M_Delta^T; X = -2 x antisym.
    CarrierAggregates carriers;
    /// Per-microstate weights of the occupation-difference channel over the
    /// global L space (n_total of the SA cassette; zero beyond the SI pool).
    std::vector<double> W_L;
};

/// Orbital source of a residual-NAC column as a response target: M_active is the
/// N_act x N_act antisymmetric block M of the ordered adiabatic transition 1-RDM.
///   X = -vec(M) over the active p < q rotations,
///   M_value = M / 4 at the active MO block (crew rows, X = -2 antisym(M_value)),
///   W_L = 0 over the n_total global microstates, no carriers.
/// With the FON RHS Y = -w the column solves A z = vec(M) - Omega H_nn^{-1} w[sa]
/// (relax part through assemble_fon_rhs) like any target.
XResult residual_source(const RotationSpace& rot, int nmo,
                        const std::vector<int>& active_mo_indices,
                        const std::vector<double>& M_active, int n_total);

/// Weight vectors of the class-row Fock patterns of one response run, each over the
/// global L space of the SA cassette (length n_total, zero where the pattern has no
/// weight): [sa_full] = C^SA_L (the SA-ensemble Fock, also read as the (1 + Na) full
/// matrices), [omega[v]] = dC^SA_L/dn_v, [targets[t]] = XResult::W_L of solve-deck
/// target t plus its relax fold sum_r y1_t[r] dC^{K_prim(r)}_L/dn_r (the class rows
/// are linear in the weights, so the y1-weighted relax patterns join the target's).
/// rows[p] are the XC class rows (n_p x nmo) of pattern p (assemble_pattern_rows) and
/// ao_xc the (1 + Na) full AO XC class matrices of sa_full that the pattern sweep
/// returns; empty for HF content.
struct FockPatternBook {
    std::vector<std::vector<double>> W;
    int sa_full = -1;
    std::vector<int> omega;
    std::vector<int> targets;
    std::vector<SharedMatrix> rows;
    std::vector<SharedMatrix> ao_xc;
};

/// The weights of every pattern (rows/ao_xc left empty). xrs / rhs are the
/// solve-deck targets' XResults and FON RHS, in deck order.
FockPatternBook build_fock_patterns(const FonSystem& fsys,
                                    const studio::Cassette& sa_cassette,
                                    const std::vector<studio::Cassette>& relax_pools,
                                    const studio::Reel& reel,
                                    const std::vector<XResult>& xrs,
                                    const std::vector<FonRhs>& rhs);

/// The XC class rows of every pattern from the stored MO potential rows of its
/// microstates. With V^s_L the XC potential of microstate L, spin s, the class potential
/// of pattern p is V_cls^p = sum_{L,s} W_p[L] n^s_{L,cls} V^s_L (n = 1 for the core class,
/// the active occupation otherwise), and its rows are linear in the microstates':
///   rows[p][c][:]       = sum_{L,s} W_p[L] (C^T V^s_L C)[c][:]                    c < Ncore
///   rows[p][Ncore+i][:] = sum_{L,s} W_p[L] n^s_{L,i} (C^T V^s_L C)[Ncore+i][:]
/// read from reel.Vxc_crows_*_L / Vxc_arows_*_L over the full MO range (nmo columns).
/// Throws when a weighted microstate holds no such rows.
std::vector<SharedMatrix> assemble_pattern_rows(const std::vector<std::vector<double>>& W,
                                                const studio::Cassette& sa_cassette,
                                                const studio::Reel& reel,
                                                int Ncore,
                                                int nmo);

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
/// pair weight cb_i c_j + cb_j c_i. The damping chain reads the damped SI
/// element from sir (the cassette's SI result). The occupation-difference
/// channel's class rows (the pattern W_L) are folded in by solve_targets once
/// the pattern rows exist.
std::vector<XResult> assemble_X(const studio::grad::GradDeck& deck,
                                const std::vector<int>& target_idx,
                                const RotationSpace& rot,
                                const studio::Cassette& si_cassette,
                                const studio::Cassette& sa_cassette,
                                const reks::SIResult& sir,
                                const studio::Reel& reel,
                                const std::vector<int>& active_mo_indices,
                                double hf_exchange_fraction);

/// Occupied-row producer of the response JK over the window Cocc = Ca[:, 0:n_p]
/// (core block then the active orbitals). Every consumer reads n_p x nmo rows
///   rows(J[B]) = Cocc^T J[B] Ca,
///   rows(X[B]) = Cocc^T (k_scale (K[B] + K[B]^T) + wk_scale sym(wK[B + B^T])) Ca,
///   sym(wK[D]) = (wK[D] + wK[D]^T) / 2 (the SCF's range-separated Fock of D),
/// of the one-sided class densities B = CY[:, cls] Cocc[:, cls]^T of a rotated
/// column CY = Ca Yt (cls = the core block, then each active orbital) and of the
/// canonical active pair densities E_pq = C_p C_q^T (p <= q; for them the
/// response to E_pq + E_qp). With a kernel symmetric under bra/ket exchange,
/// sym(wK[B + B^T]) = wK[B] + wK[B]^T; the fitted erf kernel is not. The exchange rows
/// carry the Fock's exchange policy (the exact and the range-separated term at
/// the functional's fractions; wcombine folds both into wK at scale 1). Two
/// integral backends behind one interface, chosen by the SCF JK type: rows of
/// K and wK on the three-index tensors (the plain one and, for wK, the fitted
/// erf right factor beside it) of a MemDFJK, DiskDFJK (in core or on disk) or CDJK,
/// streamed in blocks of the auxiliary index with the sums over it as BLAS-3;
/// generic rows otherwise (jk.compute() on the densities plus row transforms:
/// the 4-index backends PK / DIRECT; a DF backend that carries no wK tensor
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
    /// without exchange.
    virtual void pair_rows(std::vector<SharedMatrix>& Jrows,
                           std::vector<SharedMatrix>& Xrows) = 0;
};

/// The RowJK backend of the SCF's JK object: rows of K, and of wK on the two
/// fitted factors, on the half transform scf::half_transform_source gives for the
/// SCF's DF backend; generic rows otherwise (4-index backends, and a DF backend
/// holding no wK tensor when the policy applies wK). The exchange rows follow
/// the policy's terms and scales.
std::unique_ptr<RowJK> make_row_jk(psi::JK& jk,
                                   const SharedMatrix& Ca,
                                   int Ncore,
                                   const std::vector<int>& active_mo_indices,
                                   const scf::FockExchangePolicy& pol);

/// Matrix-free SA response operator A_eff = A - Omega H_nn^{-1} Omega^T
/// over the full rotation space, absolute convention, plus the
/// carrier-kernel RHS channel. Precomputes every target-independent piece
/// from the pattern book and the MO JK cache: the SA-ensemble weighted Focks
/// (full MO; 1e commutator channel) and the per-variable Omega class rows and
/// vectors (FON fold); H_nn itself stays in fsys and is re-solved per
/// generation (DGESV, no cached factor) on every apply's Schur fold. The 2e
/// channel runs one RowJK round per apply; with XC content (the book carries
/// pattern rows) it adds the per-microstate f_xc kernel (xc::MicrostateXC::compute_response
/// at each L's densities, alpha-beta coupled) to the same row aggregates over
/// `set`, the microstates of the global L space.
class AEffEngine {
   public:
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
               xc::MicrostateSet set);

    /// A_eff * Y per column of Ys, absolute: -2 x the crew-row antisym of
    /// lagrangian_fock_B_block, minus the Omega H_nn^{-1} Omega^T fold. One
    /// RowJK round serves every column. Bs receives the B(Y) matrices the
    /// fold read (one per column); applied to a converged Z it is B(Z).
    std::vector<std::vector<double>> apply_block(
        const std::vector<std::vector<double>>& Ys,
        std::vector<SharedMatrix>& Bs) const;

    /// Crew-row theta-directional derivative of the SA Lagrangian-Fock rows
    /// along each antisymmetric Y: row-class rows of the 1e commutators
    /// [G, Yt] + the 2e trial-density kernel rows. One RowJK round for all
    /// Ys (the per-(L,spin) trial slots are Y-independent; only the left
    /// factors differ per column).
    std::vector<SharedMatrix> lagrangian_fock_B_block(
        const std::vector<std::vector<double>>& Ys) const;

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
    double omega_at(int v, int t) const { return omega_[v][t]; }

    /// Preconditioner diagonal: |exact 1e + Schur-fold diagonal of A_eff|
    /// per rotation pair, floored (the 2e channel is left out; never used
    /// for convergence decisions).
    std::vector<double> diagonal() const;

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
/// roundoff into the recursive residual as eps/eta; A_eff need be neither definite
/// (saddle-type SA solutions are reported, not special-cased) nor exactly
/// symmetric.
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
    std::vector<double> W_L; ///< value-channel microstate weights (XResult::W_L)
    SharedMatrix M_value;    ///< value-channel crew rows incl. y1 theta rows
    SharedMatrix M_kernel;   ///< carrier-kernel crew rows; null without carrier tables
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
/// The last 2 n_pairs entries of xrs are the coupling pairs' transition columns,
/// then their residual columns (residual_source with FON RHS Y = -w), each an
/// ordinary target here. header ("key = value" lines) gains an "Equations" line;
/// target_labels (one per xrs entry, e.g. "S1 (cassette 0)", "S0-S1 (cassette 0)"
/// for a pair) name the equations in the printout; missing entries get
/// positional names.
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
    const std::vector<std::string>& target_labels = {});

}  // namespace cpreks
}  // namespace reks
}  // namespace psi
