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

#ifndef REKS_SCF_H
#define REKS_SCF_H

#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_reel.h"

#include "psi4/libmints/dimension.h"

#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace psi {
class JK;
class SuperFunctional;
class RV;

namespace reks {
namespace xc {
class MicrostateXC;
}
namespace scf {

/// Ensemble occupation of every active orbital per spin:
///   f_i = 1/2 sum_L C_L (alpha_i[L] + beta_i[L]), L over the SA pool, extras included.
std::vector<double> active_occupations(const studio::Cassette& sa_cassette,
                                       const std::vector<double>& C_L);

/// The window of C scaled by occupations: its leading occupations.size() columns, column u times
/// occupations[u] (nso x n_p, a new matrix).
SharedMatrix scaled_window(const SharedMatrix& C, const std::vector<double>& occupations);

/// D = Cw C[:, :n_p]^T for a scaled window Cw (nso x n_p) of C: the density of the window orbitals at the
/// occupations of the scaling.
void window_density(const SharedMatrix& Cw, const SharedMatrix& C, const SharedMatrix& D);

/// Aggregate per-K weights into the per-microstate C_L vector (sized
/// n_total_microstates: catalog L's from compute_C_L, extra determinants at
/// their fixed ensemble weight). Pre: reel.fon_state is current.
void compute_weights(const studio::Reel&       reel,
                     const studio::Cassette&   sa_cassette,
                     std::vector<double>&    C_L);

/// State-averaged energy scalar, summed over the SCF pool:
///   E_SA = sum_{L in sa_cassette.microstates()} C_L[L] * E_L[L]
double compute_E_SA(const studio::Cassette&      sa_cassette,
                    const std::vector<double>& E_L,
                    const std::vector<double>& C_L);

struct MicrostateEnergy {
    double total;          ///< E_1e + E_2e + E_const (+ xc_correction)
    double E_1e;           ///< tr(Da H) + tr(Db H)
    double E_2e;           ///< 1/2 (E_Fa + E_Fb - E_1e)
    double xc_correction;  ///< E_xc[L] - 1/2 tr(D V_xc)[L]; 0 when apply_xc is false
};

/// Energy of microstate L from the cached Fock scalars (reel.E_Fa_L/E_Fb_L) and
/// one-electron traces (reel.base_density_e1[alpha_idx/beta_idx]); E_const is the part common to all
/// microstates: E_nuc + E_-D + U[D] - tr(D V[D]) of the environment terms.
MicrostateEnergy microstate_energy(const studio::Reel& reel, int L,
                                   int alpha_idx, int beta_idx, double E_const,
                                   bool apply_xc);

/// Refresh the core density and the one-electron trace of every referenced
/// occupation pattern:
///   reel.D_core            = sum_{c<Ncore} c_c c_c^T
///   D_p                    = D_core + sum_{i: p>>i & 1} c_act_i c_act_i^T
///   reel.base_density_e1[p] = tr(D_p . H) = tr(D_core . H) + sum_{i in p} c_i^T H c_i
/// Only D_core is materialized; every other pattern is carried by its scalar trace.
///
/// Pre:
///   reel.D_core allocated and reel.base_density_e1 sized to 2^n_active_orbitals.
///   referenced_bitmasks: alpha/beta occupation bitmasks to populate (caller-selected).
///   active_mo: MO indices of the active orbitals (size = n_active).
///   Ca: SO-basis MO coefficients (only the core columns and active_mo read).
///   H: one-electron Hamiltonian.
/// Post:
///   reel.D_core rebuilt from Ca; reel.base_density_e1[p] populated for p in
///   referenced_bitmasks (and 0).
void build_base_densities(const studio::Cassette&   cassette,
                          const std::vector<int>& referenced_bitmasks,
                          studio::Reel&             reel,
                          int                     Ncore,
                          const std::vector<int>& active_mo,
                          const SharedMatrix&     Ca,
                          const SharedMatrix&     H);

/// The tensor a piece of a pass reads: Plain is the fitted tensor B^Q_mn of the full-range
/// operator; Right is the factor used alongside Plain to build range-separated exchange,
/// Right^Q_mn = sum_P (Q|P)^-1/2 (P|w|mn).
enum class PassTensor { Plain, Right };

/// One piece of a pass: the tensor to read and the space L (nbf x n_o), contracted over
/// its AO rows; each column o of L gives one output column.
struct PassChunk {
    PassTensor tensor;
    SharedMatrix space;
};

/// The half transform of a DF backend's fitted tensors, streamed piece by piece into a
/// caller-owned buffer.
struct HalfTransformSource {
    /// run(chunks, H, H_size, sink) streams the pieces over blocks [Q0, Q0 + nQ) of the
    /// auxiliary index into H and calls sink(Q0, nQ, H) once per block; the layout of H
    /// and its equation are those of DFHelper::transform_half and DiskDFJK::transform_half.
    std::function<void(const std::vector<PassChunk>&, double*, size_t,
                       const std::function<void(size_t, size_t, double*)>&)>
        run;
    /// need(n_o, nQ) is the buffer size that lets a space of n_o columns go in blocks of at
    /// most nQ rows; affine in both arguments.
    std::function<size_t(size_t, size_t)> need;
    size_t min_rows;  ///< smallest block the source should be asked for (one auxiliary shell)
    size_t naux;      ///< the tensor's rows
    std::function<std::string()> label;  ///< names the backend and where its tensors live
    /// Moves the backend's in-core tensors to its files and frees them, returning the bytes
    /// freed (0 when nothing is held in core or the backend has no files to move them to),
    /// after which run reads the files and need grows by their rows.
    std::function<size_t()> release;
};

/// The half transform of the SCF's DF backend: MemDFJK's DFHelper (in core or on its file),
/// DiskDFJK's Qmn_ or its psio file, CDJK's Cholesky vectors. need_right asks for the
/// right factor of range-separated exchange as well; a backend that does not hold it, or
/// a backend without a three-index tensor (PK, direct), gives no source. The source
/// captures the backend by pointer: precondition, the JK object outlives it.
std::optional<HalfTransformSource> half_transform_source(psi::JK& jk, bool need_right);

/// JK build + per-orbital cache + closed-shell HF G assembly (HF part only;
/// XC not included in G_out):
///   G_out = 2 J_at_c_occ - alpha K_at_c_occ - beta wK_at_c_occ
/// Clones JK output into reel.J_core/.K_core/.wK_core/.J_act/.K_act/.wK_act;
/// aliases (not clones) the closed-shell HF slot J_at_c_occ/K_at_c_occ/wK_at_c_occ.
///
/// `pair_k_demand` requests the pair exchange (pk|pk) irrespective of the functional:
/// a build without exact exchange then reads it off the DF backend's half transform
/// into reel.pair_k, or, on a backend without a three-index tensor, pays one extra
/// J-off pass over the n_active columns that fills reel.K_act.
///
/// `active_pairs` (i, j) of active slots fill reel.J_pair/.K_pair/.wK_pair from one more density each in the batch.
///
/// Pre:
///   C_occ_cache: SO-basis occupied orbital block.
/// Post:
///   reel.J_core/.K_core/.wK_core/.J_act/.K_act/.wK_act populated.
///   reel.K_act holds plain exchange K(c_i c_i^T) or is empty; a wcombine JK folds K
///     into wK and leaves it empty.
///   reel.K_core populated only when the Fock itself applies exact exchange.
///   J_at_c_occ/K_at_c_occ/wK_at_c_occ and G_out populated only when
///     functional.needs_xc() && functional.is_gga() && functional.x_alpha() < 0.01;
///     left untouched otherwise.
void build_jk_cache(
    const studio::Cassette&         cassette,
    studio::Reel&                   reel,
    int                           Ncore,
    const std::vector<int>&       active_mo,
    const SharedMatrix&           Ca,
    const SharedMatrix&           C_occ_cache,
    psi::JK&                      jk,
    psi::SuperFunctional&         functional,
    SharedMatrix&                 J_at_c_occ,
    SharedMatrix&                 K_at_c_occ,
    SharedMatrix&                 wK_at_c_occ,
    SharedMatrix                  G_out,
    bool                          pair_k_demand,
    const std::vector<std::pair<int, int>>& active_pairs);

/// J, K and wK of reel.*_act and reel.*_pair taken from the active orbitals c_i to c'_j = sum_i c_i V_ij.
/// active_pairs: the pairs of the last build_jk_cache; V (n_active x n_active) is zero between two slots that are
/// no pair of that list.
void turn_jk_cache(studio::Reel& reel, const std::vector<std::pair<int, int>>& active_pairs, const Matrix& V);

/// G = 2 J - alpha K - beta wK: the K term for an x-hybrid functional when K is given, the wK term
/// when wK is given. Under wcombine wK holds alpha K + beta wK: K is skipped and wK enters at -1.
void form_closed_shell_G(const SharedMatrix& G, const SharedMatrix& J, const SharedMatrix& K,
                         const SharedMatrix& wK, const psi::SuperFunctional& functional, bool wcombine);

/// Per-L grid-direct microstate XC, without forming a per-L AO V_xc:
///   reel.Vxc_arows_a/b_L = active rows of C^T V_xc^L C
///   reel.tr_D_Vxc_a/b_L  = tr(rho^L_s V_xc^L_s)
///   reel.E_xc_L          = grid quadrature XC energy
/// Accumulates the C_L-weighted AO back-projection Sum_L C_L (V_xc^L_a + V_xc^L_b) into
/// reel.V_acc_xc (want_v_acc) and the curvature back-projections
/// Sum_L C_L (na_k V_xc^L_a + nb_k V_xc^L_b) into reel.Vxc_R[k] (want_R_acc).
///
/// Allocations of reel.Vxc_arows_*_L/E_xc_L/tr_D_Vxc_*_L stay sized to
/// n_total_microstates; only the cassette-listed slots are filled per call.
///
/// Pre:
///   Ca_full: Fock-basis MOs (reel.Ca_fock_transform); active columns [Ncore, Ncore + n_active).
///   microstate_Ls: work set in the run-wide (global) L numbering (catalog
///     records, then extras tail).
/// Post:
///   no-op (nothing written) when !needs_xc, xc null, or microstate_Ls empty.
///   xc->grid_electrons() refreshed with the C_L-weighted density integral
///     (grid-electron diagnostic).
/// `mo_lo` / `mo_width` select the MO column window the active rows carry; the SA pool
/// takes the full row (0, nmo), every other pool the active block (Ncore, n_active).
/// `want_v_acc` writes reel.V_acc_xc, `want_R_acc` reel.Vxc_R; without both the
/// grid sweep drops the whole AO back-projection.
void build_microstate_xc(
    studio::Reel&                   reel,
    const studio::Cassette&         sa_cassette,
    const std::vector<int>&         microstate_Ls,
    int                           Ncore,
    psi::SuperFunctional&         functional,
    xc::MicrostateXC*             xc,
    const SharedMatrix&           Ca_full,
    const std::vector<double>&    C_L,
    int                           mo_lo,
    int                           mo_width,
    bool                          want_v_acc,
    bool                          want_R_acc);

/// Which exchange terms enter the Fock, and at what scale.
struct FockExchangePolicy {
    bool   apply_K  = false;   ///< is_x_hybrid && !reel.K_act.empty() && !wcombine
    double k_scale  = 0.0;     ///< functional.x_alpha()
    bool   apply_wK = false;   ///< is_x_lrc && !reel.wK_act.empty()
    double wk_scale = 0.0;     ///< wcombine ? 1.0 : functional.x_beta()
};
FockExchangePolicy fock_exchange_policy(const studio::Reel& reel,
                                        psi::SuperFunctional& functional,
                                        psi::JK& jk);

/// Add the Coulomb pattern to out: out += wJcore*J_core + sum_i wJ[i]*J_act[i].
/// J_core added only when Ncore>0 and present; wJ has length n_active.
void add_coulomb_pattern(SharedMatrix out, const studio::Reel& reel,
                         int Ncore, int n_active, double wJcore, const double* wJ);

/// Subtract the exchange pattern from out, per policy:
///   out -= k_scale *(wKcore*K_core  + sum_i wK[i]*K_act[i])   when pol.apply_K
///   out -= wk_scale*(wKcore*wK_core + sum_i wK[i]*wK_act[i])  when pol.apply_wK.
/// wK has length n_active; core terms added only when Ncore>0 and present.
void add_exchange_pattern(SharedMatrix out, const studio::Reel& reel,
                          int Ncore, int n_active,
                          const FockExchangePolicy& pol, double wKcore, const double* wK);

/// Per-microstate AO Fock assembly + AO->MO transform.
/// For each L in microstate_Ls:
///   - assembles F_AO = H + J_pattern + (hybrid)*K_pattern + (lrc)*wK_pattern
///     (V_xc is NOT in the AO Fock; it enters the MO Fock as the grid-direct
///     diagonal + active rows)
///   - caches reel.E_Fa/Fb_L[L] = D_a/b . F_AO (+ tr(D.V_xc) when needs_xc)
///   - extracts the MO Fock (diagonal + active rows) into
///     reel.F_MO_diag_*_L[L] / reel.F_MO_arows_*_L[L].
/// Only the active diagonal and active rows of F_MO are formed; the off-diagonal
/// (uniform-weight) bulk is never materialized here.
/// `microstate_Ls`: work set in the run-wide (global) L numbering.
/// `want_curvature` also forms the GVB-DIIS curvature inputs: reel.slot_diag (the
/// pair ERIs (qq|kk), (qk|qk) of the gamma correction over the core+active MOs) and
/// reel.curv_diag (T and R_k over all nmo MOs, see reks_reel.h), whose XC part is
/// read off reel.V_acc_xc and reel.Vxc_R. Pass it together with build_microstate_xc's
/// `want_R_acc`.
///
/// Pre:
///   reel.Ca_fock_transform = clone of the Fock-basis Ca.
///   reel.J_core/.K_core/.wK_core/.J_act/.K_act/.wK_act populated
///     (scf::build_jk_cache).
///   reel.Vxc_arows_a/b_L populated for those L's by build_microstate_xc when
///     functional.needs_xc(); with want_curvature also reel.V_acc_xc and reel.Vxc_R.
///   D_core = C_core C_core^T over the FIRST Ncore columns of
///     reel.Ca_fock_transform. Read when Ncore > 0; may be null otherwise.
/// `mo_lo` / `mo_width` select the MO column window every per-L row carries, and must
/// match the window build_microstate_xc was given for the same L's. The window has to
/// cover the active block, so mo_lo <= Ncore and mo_lo + mo_width >= Ncore + n_active.
/// Post:
///   reel.E_Fa_L[L] / reel.E_Fb_L[L] populated for the L's.
///   reel.F_MO_arows_*_L[L] populated for the L's, n_active x mo_width.
///   reel.F_MO_diag_*_L[L] sized mo_width for the L's, valid over the active window
///     [Ncore, Ncore + n_active) and zero outside it.
///   reel.fock_act_row[L] / reel.fock_act carry the active blocks of F_MO_a and F_MO_b.
///   reel.slot_diag (stride Ncore + n_active) / reel.curv_diag (stride nmo) filled when
///     want_curvature, their strides zero otherwise; reel.temp_buffer and
///     reel.curv_AO_buffer clobbered when want_curvature.
void build_sa_focks_MO(
    studio::Reel&                        reel,
    const studio::Cassette&              sa_cassette,
    const std::vector<int>&              microstate_Ls,
    int                                Ncore,
    psi::SuperFunctional&              functional,
    psi::JK&                           jk,
    const SharedMatrix&                H,
    const SharedMatrix&                D_core,
    bool                               want_curvature,
    int                                mo_lo,
    int                                mo_width);

/// Fills the per-L Fock cache for si_cassettes' microstates not in the SA
/// cassette's active set, occupation read via sa_cassette. Uses the existing JK
/// cache (Ca/Da unchanged); no build_jk_cache call. The MO Fock rows are built
/// over the active block only, MO window [Ncore, Ncore + n_active), with no MO
/// diagonal.
///
/// Pre:
///   reel.Ca_fock_transform: the Ca of the JK cache; shared MO basis for SA and
///     SI L's.
///   reel JK cache (J_core/J_act/...) valid for that Ca.
/// Post:
///   reel.fock_act_row[L] / reel.fock_act carry the active Fock blocks of both spins
///   for each si_cassette microstate not in the SA cassette's active set;
///   reel.E_Fa/Fb_L, reel.E_xc_L, reel.tr_D_Vxc_*_L filled for them.
///   reel.F_MO_*/Vxc_* rows of those L's released again.
///   reel.temp_buffer clobbered.
void fill_missing_si_focks(
    studio::Reel&                          reel,
    const studio::Cassette&                sa_cassette,
    const std::vector<const studio::Cassette*>& si_cassettes,
    int                                Ncore,
    psi::SuperFunctional&              functional,
    xc::MicrostateXC*                  xc,
    const SharedMatrix&                Ca_full,
    psi::JK&                           jk,
    const SharedMatrix&                H);

/// Populate E_L[Ls] for catalog L's listed in cassette.microstates_active
/// but NOT in the SA cassette's active set, from cached per-L Fock and XC
/// scalars. No JK or XC compute calls.
///
/// Pre:
///   reel.E_Fa_L / .E_Fb_L / .tr_D_Vxc_a/b_L sized n_total_microstates and
///   populated for SI L's (build_sa_focks_MO + build_microstate_xc).
///   reel.E_xc_L sized n_total_microstates when needs_xc.
///   reel.base_density_e1 indexed by occupation bitmask (size 2^n_active_orbitals),
///   populated by scf::build_base_densities.
/// Post:
///   E_L[Ls] written for Ls in cassette \ SA cassette's active set.
void build_si_microstate_focks(const studio::Reel&                  reel,
                               const studio::Cassette&              cassette,
                               const studio::Cassette&              sa_cassette,
                               double                             E_const,
                               bool                               needs_xc,
                               std::vector<double>&               E_L);

/// Build coupling Fock F_reks_MO. Driven over the SCF pool sa_cassette.microstates().
///
/// Pre:
///   reel.fon_state is current.
///   reel.F_MO_diag_*_L[L] / F_MO_arows_*_L[L] populated by scf::build_sa_focks_MO,
///   reel.F_acc_MO populated by REKS::build_F_acc_MO (supplies the uniform bulk).
///   C_L[L] populated by scf::compute_weights; size = n_total_microstates.
/// Post:
///   F_reks_MO is symmetric, MO-basis coupling Fock.
void assemble_F_reks_MO(studio::Reel&                        reel,
                        const studio::Cassette&              sa_cassette,
                        const std::vector<double>&         C_L,
                        const std::vector<int>&            active_mo,
                        int                                Ncore,
                        int                                N,
                        SharedMatrix                       F_reks_MO);

/// Two-electron Hessian diagonals gamma_aa (n_act*(n_act-1)/2, i<j packing) and gamma_ca
/// (Ncore*n_act, c-major), SA-averaged with the weights C_L, over the pair ERIs (pp|kk) and (pk|pk):
/// the MO diagonals of the J_act/K_act Fock slots on reel.slot_diag, or (pk|pk) off the DF
/// tensor (reel.pair_k) when no K slot exists; a wcombine JK leaves no plain K to read and
/// throws. iteration labels the reports(5) print.
void compute_gamma_vectors(int                        Ncore,
                           int                        n_act,
                           const studio::Reel&        reel,
                           const studio::Cassette&    sa_cassette,
                           double                     x_alpha,
                           int                        iteration,
                           std::vector<double>&       gamma_aa,
                           std::vector<double>&       gamma_ca);

}  // namespace scf
}  // namespace reks
}  // namespace psi

#endif  // REKS_SCF_H
