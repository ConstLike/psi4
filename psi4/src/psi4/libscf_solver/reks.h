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

#ifndef REKS_H
#define REKS_H

#include "hf.h"
#include "psi4/libreks/reks_analysis.h"
#include "psi4/libreks/reks_si_types.h"
#include "psi4/libreks/reks_arch.h"
#include "psi4/libreks/reks_cassette.h"
#include "psi4/libreks/reks_reel.h"
#include "psi4/libreks/reks_rdm.h"
#include "psi4/libreks/reks_convergence.h"
#include "psi4/libreks/reks_trah_solver.h"
#include "psi4/libreks/reks_gradient_engine.h"
#include "psi4/libreks/reks_fon_solver.h"
#include "psi4/libreks/reks_gvb_diis.h"
#include "psi4/libreks/reks_orbital_diis.h"
#include "psi4/libreks/reks_diis_adapters.h"
#include "psi4/libreks/reks_diis_controller.h"
#include "psi4/libreks/reks_diis_outcome.h"
#include "psi4/libreks/reks_diis_state.h"
#include "psi4/libreks/reks_scf.h"
#include "psi4/libreks/reks_si.h"
#include "psi4/libreks/reks_ekt.h"
#include "psi4/libreks/reks_naturals.h"
#include "psi4/libreks/reks_population.h"
#include "psi4/libreks/reks_report.h"
#include "psi4/libreks/reks_fon_relax.h"
#include "psi4/libreks/reks_grad_arch.h"
#include "psi4/libreks/reks_stage.h"
#include "psi4/libfock/v.h"
#include <algorithm>
#include <vector>
#include <memory>
#include <utility>
#include <array>
#include <chrono>
#include <functional>
#include <map>
#include <string>

namespace psi {
namespace reks { struct FONObjective; }
namespace scf {


/// @class REKS
/// @brief Restricted Ensemble-referenced Kohn-Sham (REKS) SCF engine.
///
/// SCF over the Catalog/Cassette/Reel active space; the SCF flow is
/// the same across all REKS(N,M) variants.
class REKS : public HF {
   protected:
    SharedMatrix G_;
    SharedMatrix J_;
    SharedMatrix K_;
    SharedMatrix wK_;

    /// Offset-ABI view of the loaded catalog blob (base pointer + header).
    reks::studio::Catalog catalog_{};

    /// Mutable runtime state owned by REKS for the Catalog path (FONs,
    /// per-microstate Focks/energies, lagrangians, base densities, ...).
    /// Sized from catalog_ + nsopi_/nso_.
    reks::studio::Reel reel_;

    /// SA cassette: the SCF ensemble pool (union over the run's declared sectors)
    /// plus the sector-less extra determinants at the tail; sole dispatcher over
    /// the global-L space, with per-sector config sublists for FON attribution.
    reks::studio::Cassette sa_cassette_;

    /// SI cassettes: one per user SI_REKS_CONFIGS entry, in canonical order (ascending 2S of
    /// the group, typed order within a group); the index is the published K.
    std::vector<reks::studio::Cassette> si_cassettes_;

    /// Canonical cassette indices in the order the SI groups were typed; the print order.
    /// The lowest root of si_print_order_[0] is the energy reference of every SI table.
    std::vector<int> si_print_order_;

    /// SI_REKS_PRINT_STATES: states per cassette the per-state and pair tables print (0 = all).
    int si_print_states_ = 5;

    /// SI_REKS_ANALYSIS: the state-property blocks computed, printed and stored.
    reks::analysis::Request si_analysis_ = reks::analysis::all_tasks();

    /// Built once at init from the SA cassette and si_cassettes_ (see CallSheet).
    reks::studio::CallSheet call_sheet_;

    /// Joint-optimizer FON block table: one entry per (run sector s, generation gen)
    /// with gen in [0, sa_cassette_.n_generations()). The offset field is unset here
    /// (0); each optimizer pass lays out offsets after the orbital-rotation block.
    /// Rebuilt once per init from the SA cassette.
    std::vector<reks::studio::FonBlock> fon_blocks_;

    /// Blob sector -> run sector ordinal, -1 when a blob sector is not part of this
    /// run. Built once at init.
    std::vector<int> blob_to_run_sector_;

    /// Run sector ordinal s -> blob sector index (the inverse of blob_to_run_sector_
    /// over declared sectors). Size = number of declared run sectors.
    std::vector<int> run_to_blob_;

    /// Build fon_blocks_ from the SA cassette. Idempotent.
    void build_fon_blocks();

    /// 2S of the spin manifold a cassette lives in.
    [[nodiscard]] int cassette_spin2(const reks::studio::Cassette& c) const {
        return catalog_.sector_entry(run_to_blob_[c.sector()]).spin2;
    }

    /// Run sector ordinal owning global config index K; -1 if K is outside the run's sectors.
    [[nodiscard]] int run_sector_of_config(int K) const {
        const int b = catalog_.sector_of_config(K);
        return (b >= 0 && b < static_cast<int>(blob_to_run_sector_.size()))
            ? blob_to_run_sector_[b] : -1;
    }

    /// Catalog view bound to run sector s's blob manifold: sector-local config
    /// indices and names resolve within that sector's block, and n_generations()
    /// reflects it. Cheap value copy (the blob buffer is shared by pointer).
    [[nodiscard]] reks::studio::Catalog catalog_sector_view(int s) const {
        reks::studio::Catalog c = catalog_;
        c.active_sector = run_to_blob_[s];
        return c;
    }

    /// Assemble the symmetrized F_REKS_MO = sum_L C_L-weighted microstate Focks
    /// into reel_.F_reks_MO (symmetric).
    void assemble_F_reks_MO();

    /// assemble_F_reks_MO(), then the pure-GGA virt-virt block of F_reks_MO from H + G.
    void assemble_F_reks();

    /// Build the core density into reel_.D_core and the one-electron trace of
    /// every SA-referenced occupation pattern into reel_.base_density_e1.
    void build_base_densities();

    /// Da_ = reel_.D_core + sum_{i in [Ncore_, nalphapi_[0])} c_i c_i^T, the
    /// aufbau-proxy closed-shell density over the occupied columns of Ca_.
    /// Requires reel_.D_core current for the same Ca_.
    void form_Da_from_core();

    /// Da_ (= Db_) = half the SA-ensemble density on Ca_ (core at 1, active i at
    /// (1/2) sum_L C_L (n^a_{L,i} + n^b_{L,i})); the density of record after the SCF.
    void form_sa_densities();

    /// Build the SA per-L Focks (AO + MO) for the SA cassette's active microstate set.
    /// SI-only L's outside that set are left unfilled until post-SCF.
    void build_sa_focks();

    /// Alpha/beta base-density bitmask for microstate L: sum_i occ[i] << i over
    /// the active orbitals, read from sa_cassette_.microstate(L).
    [[nodiscard]] int base_idx(int L, bool alpha) const;

    int Ncore_ = -1;                       ///< Number of core (doubly occupied) orbitals
    /// active_mo_indices_[i] = Ca_ column of active orbital i.
    std::vector<int> active_mo_indices_;

    bool si_computed_ = false;

    /// Per-cassette SI diagonalization result, indexed like si_cassettes_.
    std::vector<reks::SIResult> si_results_;

    /// SI response deck, built at the end of compute_si() when SI_REKS_GRAD
    /// orders targets, SI_REKS_NAC orders pairs or SI_REKS_PROPERTY_FOR names
    /// states; a self-contained record (eigenvector copies).
    reks::studio::grad::GradDeck grad_deck_;
    bool grad_deck_built_ = false;

   public:
    /// What a nuclear-sweep target is; the electronic contraction is the same
    /// for every kind, the kind decides the nuclear/dispersion terms, the
    /// symmetrization, the scale and the published name.
    enum class SweepKind {
        State,        ///< SI state gradient (deck target)
        NacModel,     ///< Hellmann-Feynman coupling numerator / (E_J - E_I)
        NacResidual,  ///< orbital + FON response part of the coupling
        SA            ///< SA-REKS ensemble gradient (no deck)
    };

    /// One nuclear-sweep target, AO basis throughout:
    ///   g = [nuclear + dispersion] + tr(P h^x) + ext(P) - tr(W S^x)
    ///       + sum_L C_eff[L] (J^x - g_hf K^x - g_lr wK^x + V_xc^x)[D_L]
    ///       + (D)+(E) bilinears + (F) cross-Coulomb + XC response of (D)+(E)
    ///       [+ W_anti half-derivative overlap],  times scale.
    struct SweepTarget {
        SweepKind kind = SweepKind::State;
        int cassette = -1;              ///< index into si_cassettes_
        int root = -1;                 ///< State
        int I = -1;                    ///< NacModel / NacResidual
        int J = -1;
        bool followed = false;         ///< the returned gradient (State / SA)
        double E = 0.0;                ///< report only
        double scale = 1.0;            ///< NacModel: 1 / (E_J - E_I)
        std::vector<double> C_eff;     ///< channel (C) per-microstate weights, global L
        SharedMatrix P_ao;             ///< channel (A) density
        SharedMatrix W_ao;             ///< channel (B) energy-weighted (Pulay) density
        /// Channels (D)+(E), factored: the derivative-Fock contraction
        /// sum_{L,s} tr(R^s_L T^{s,l(2e)}_L) with
        ///   R^s_L = w[L] (CY_occ N^s_L Ca_occ^T + transpose) + Ca_act A^{L,s} Ca_act^T,
        /// w = C^SA_L over the SA microstates, CY_occ = (Ca Zt)[:, 0:n_p] the response
        /// column over the occupied window, A^{L,s} the symmetric carrier aggregate
        /// (0.5 x weight both ways). Empty w and no carriers: no response.
        UV::ResponseColumn resp;
        [[nodiscard]] bool has_response() const {
            return (!resp.w.empty() && resp.CY_occ) || !resp.carriers.empty();
        }
        /// Channel (F): the K2c cross-Coulomb bilinears sum_{pq,rs} W[(p,q)][(r,s)]
        /// d'(E_pq|E_rs)_J, E_xy = C_act E^{xy} C_act^T over the active orbitals
        /// of Ca; tile_W is the n_active^2 x n_active^2 raw ERI weight tensor of
        /// the target's carrier aggregates (null without K2c terms), one JKGrad
        /// active tile over the window family's active columns.
        SharedMatrix tile_W;
        [[nodiscard]] bool has_tile() const { return static_cast<bool>(tile_W); }
        /// NacResidual only: antisymmetric transition density contracted with
        /// the ket half-derivative overlap <mu|nabla nu>.
        SharedMatrix W_anti_ao;
    };

    /// True once compute_si() has built a deck with gradient or NAC targets.
    [[nodiscard]] bool has_si_gradient_deck() const {
        return grad_deck_built_ && grad_deck_.has_gradient();
    }

    /// True when the input asks for an analytic SI gradient, a nonadiabatic
    /// coupling or relaxed properties. A necessary condition for the deck,
    /// readable before it is built: the post-SCF Fock fill needs it to decide
    /// whether the SI-only microstates' full-MO rows must be retained for the
    /// rotation channel.
    [[nodiscard]] bool si_response_requested() const;

    /// SI_REKS_GRAD roots, SI_REKS_PROPERTY_FOR states (labels resolved against each
    /// cassette's spin) and SI_REKS_NAC pairs, one list per SI cassette.
    struct ResponseRequest {
        std::vector<std::vector<int>> grad_orders;
        std::vector<std::vector<int>> prop_orders;
        std::vector<std::array<int, 2>> nac_orders;
        bool nac_all = false;
        [[nodiscard]] bool any_properties() const {
            for (const auto& r : prop_orders)
                if (!r.empty()) return true;
            return false;
        }
        [[nodiscard]] bool any() const {
            if (nac_all || !nac_orders.empty() || any_properties()) return true;
            for (const auto& r : grad_orders)
                if (!r.empty()) return true;
            return false;
        }
        /// Eigenvector rows cassette e needs: 1 + its highest ordered root (gradient,
        /// property or NAC pair), -1 when a list orders every root, 0 when none.
        [[nodiscard]] int rows(size_t e) const {
            int top = -1;
            for (const auto* lists : {&grad_orders, &prop_orders}) {
                if (e >= lists->size()) continue;
                for (int m : (*lists)[e]) {
                    if (m == -1) return -1;
                    top = std::max(top, m);
                }
            }
            if (static_cast<int>(e) == reks::studio::grad::nac_cassette(grad_orders))
                for (const auto& p : nac_orders) top = std::max({top, p[0], p[1]});
            return top + 1;
        }
    };
    [[nodiscard]] ResponseRequest parse_response_request() const;

    /// "State analysis" (SI_REKS_ANALYSIS tasks, SI_REKS_PROPERTY_FOR, REKS_EKT, the property
    /// states) and "Gradient request" subsections of the Setup.
    void print_requests(const ResponseRequest& req) const;

    /// True when the driver ordered a first derivative (global DERTYPE FIRST,
    /// set by run_scf_gradient): finalize() then runs the CP-REKS response
    /// while the SCF engines are alive. SI_REKS_GRAD alone selects roots and
    /// the followed surface; it does not order the response.
    [[nodiscard]] bool response_ordered() const;

    /// Nuclear-sweep targets of the SI deck, packed by the response run inside
    /// finalize(): the ordered state targets, then each NAC pair's residual,
    /// then each pair's model column. Throws when no response was run (no
    /// deck, or the derivative was not ordered at energy time).
    const std::vector<SweepTarget>& sweep_targets() const;
    /// Iterations of the Z-vector solve behind sweep_targets(); 0 before it runs.
    int zvector_rounds() const { return zvector_rounds_; }

    /// The SA ensemble as a sweep target (no deck): C_eff = C_L, P = sum_L C_L
    /// (Da_L + Db_L), W = sym(C F_gen C^T) from the generalized Fock. Throws
    /// when the IPR penalty is on (it enters E_SA but has no derivative here).
    SweepTarget build_sa_sweep_target();

    /// Post-SCF stage bucket; null below report level 4.
    reks::StageBucket* stage_bucket() const;
    /// [TIME]/[MEM] summary of the post-SCF stages recorded so far.
    void log_post_scf_summary(const char* phase_label) const;

   protected:

    /// Run the CP-REKS response in one batched solve and publish the relaxed
    /// properties of the property targets. With gradient_follows every deck
    /// target is solved and the gradient/NAC targets are packed as nuclear-sweep
    /// targets (AO); without it only the property targets are solved and
    /// nothing is packed. Needs the deck, the SCF JK and XC engines and the
    /// collocation cache alive; throws for MGGA functionals.
    std::vector<SweepTarget> build_response_data(bool gradient_follows);

    /// The Z-vector solver's "key = value" header lines: what the solve serves (relaxed
    /// properties, gradients when gradient_follows, NAC), the deck's states and NAC pairs;
    /// empty below reports(2).
    std::string response_header(const reks::studio::grad::GradDeck& deck,
                                bool gradient_follows) const;

    /// Packed by the response run of a gradient deck, which always carries a
    /// swept target, so empty means "no gradient response was run".
    std::vector<SweepTarget> sweep_targets_;
    int zvector_rounds_ = 0;

    /// Primary (first) cassette result; empty while compute_si() has not run.
    [[nodiscard]] const reks::SIResult& primary_si_result() const;

    /// (ij|kl) tiles over the canonical union of the SI coupling pairs and the
    /// full off-diagonal active pair set. Rebuilt on every compute_si() run.
    reks::ActiveEriTiles active_eri_pool_;

    /// Persistent workspace for build_generalized_fock(). Aliased to its return
    /// value. Callers must not hold the SharedMatrix across another call.
    mutable SharedMatrix F_gen_workspace_;

    /// Per-iter Ca_subset("SO","OCC") cache, valid within one SCF iter (Ca_ does
    /// not change between fill and use).
    SharedMatrix C_occ_cache_;

    /// Stepped state of the last form_C step (Ca, eps, FONs).
    SharedMatrix stage_Ca_;
    SharedVector stage_eps_;
    std::vector<reks::studio::FONSnapshot> stage_fons_;
    /// True between a form_C step and the head of the next form_G.
    bool staged_ = false;

    /// UKS XC for microstates whose D_alpha may differ from D_beta.
    std::shared_ptr<psi::UV> uv_potential_;

    /// f_xc kernel slices at the weighted SA base densities; null when none fit
    /// or without XC content.
    std::shared_ptr<psi::UV::MicrostateKernelMemo> kernel_memo_;

    /// (A|B)^-1/2 of the SCF's DF fitting (MemDFJK's factor over its auxiliary basis and
    /// fitting condition), kept for the SI gradient's DF engine when it follows; null
    /// otherwise.
    SharedMatrix df_metric_half_inverse_;

    /// RKS XC for the closed-shell SCF density Da_ (Db_ aliases Da_).
    std::shared_ptr<psi::RV> rv_potential_;

    /// Polarized (spin-unrestricted) version of the functional.
    std::shared_ptr<SuperFunctional> polarized_functional_;

    /// Stage records (parallel to timer_on/off; gated by report level 4).
    mutable reks::StageBucket scf_iter_times_;
    mutable reks::StageBucket scf_total_times_;  ///< sum over all SCF iterations
    mutable reks::StageBucket post_scf_times_;   ///< post-SCF accumulator (compute_si, gradient)
    mutable std::chrono::steady_clock::time_point iter_start_time_;
    mutable std::chrono::steady_clock::time_point scf_start_time_;
    mutable std::chrono::steady_clock::time_point post_scf_start_time_;  ///< post-SCF span anchor
    mutable int last_logged_iter_ = -1;
    mutable int n_iters_logged_ = 0;
    mutable bool scf_summary_printed_ = false;

    void log_iter_timings_(int iter, double iter_total_seconds) const;
    void log_scf_summary_() const;
    /// Flush the SCF summary once and open the post-SCF span.
    void begin_post_scf_() const;
    void log_jk_xc_summary_(const char* phase_label,
                            const reks::StageBucket& bucket,
                            double phase_total_seconds) const;

    SharedMatrix                      S_half_;           ///< S^{1/2} (IPR, population analysis), built in reks_common_init
    std::vector<int>                  ao2atom_;          ///< AO -> atom center
    std::vector<std::vector<int>>     atom_to_ao_;       ///< inverse map
    int                               n_atoms_ipr_ = 0;  ///< molecule_->natom()

    double      lambda_ipr_ = 0.0;       ///< REKS_DELOC_IPR_PENALTY (constant over SCF)
    std::string ipr_method_ = "LOWDIN";  ///< LOWDIN | MULLIKEN

    /// Last-computed IPR diagnostics: total penalty, energy term, max gradient.
    mutable double last_ipr_total_ = 0.0;
    mutable double last_ipr_epen_  = 0.0;
    mutable double last_ipr_gmax_  = 0.0;

    /// Lowdin-population memo keyed on a clone of the active columns of Ca_:
    /// p_A/a_A reused while those columns compare equal, recomputed when Ca_ rotates.
    mutable SharedMatrix                          ipr_pop_Ca_act_;
    mutable std::vector<std::vector<double>>      ipr_pop_p_A_;
    mutable std::vector<std::vector<double>>      ipr_pop_a_A_;

    /// Rolling IPR history (2-slot): previous and previous-previous iteration.
    double ipr_prev_     = -1.0;
    double ipr_prevprev_ = -1.0;

    /// Streak fail-safe: guard disables itself when target basin is unreachable.
    int    ipr_guard_streak_           = 0;
    double ipr_guard_streak_start_ipr_ = -1.0;
    bool   ipr_guard_disabled_         = false;
    int    ipr_guard_streak_limit_     = 10;  ///< REKS_DELOC_IPR_GUARD_STREAK_LIMIT

    /// Build S^{1/2}, ao2atom, atom_to_ao. Throws on non-c1 or singular S.
    void build_ipr_static_data();

    /// Loewdin populations + pair overlaps for current Ca.
    ///   p_A[i][A] = sum_{mu in A} Ctil_{mu i}^2
    ///   a_A[pair_idx(i,j)][A] = sum_{mu in A} Ctil_{mu i} Ctil_{mu j}  (upper-triangle)
    /// LOWDIN uses Ctil = S^{1/2} * Ca; MULLIKEN uses the symmetric mixed-product form.
    void compute_loewdin_populations(
        std::vector<std::vector<double>>& p_A,
        std::vector<std::vector<double>>& a_A) const;

    /// Smallest active-MO participation ratio, PR_i = 1 / sum_A p_A(i)^2, over the
    /// populations of compute_loewdin_populations. -1.0 when no active space is set.
    double active_pr_min() const;

    /// Return E_pen = lambda * IPR_total. Populates last_ipr_{total,epen}.
    double compute_ipr_penalty_energy() const;

    /// Add IPR contribution to the MO-basis generalized Fock active-active
    /// block:  F_gen[p,q] += 2*lambda * sum_A p_A(p) * a_A(p,q).
    void add_ipr_contribution_to_F_gen(SharedMatrix F_gen) const;

    /// Add full IPR Hessian contribution (on- and off-diagonal) into hess
    /// active-active block. hess is row-major [N x N] with N the joint dimension
    /// CombinedGradient carries; only [0..n_rot) x [0..n_rot) is touched.
    void add_ipr_contribution_to_hessian(
        std::vector<double>& hess, int N) const;

    /// Diagonal of the active-active IPR Hessian, one entry per rotation pair
    /// (p<q), in the same units as add_ipr_contribution_to_hessian.
    void ipr_hessian_diag_aa(std::vector<double>& diag_out) const;

    /// Per-iteration IPR diagnostic: summary line, plus n/m-FON line and, at report
    /// level 5, the per-pair gradient dump.
    void print_ipr_iteration_diagnostic(int iter, double g_orb_max) const;

    /// Advances the IPR history/streak; returns true on a basin-divide crossing.
    /// Never fires unless lambda_ipr > 0.
    bool ipr_basin_guard_prestep();

    /// Final summary after SCF convergence.
    void print_ipr_final_diagnostic() const;

    /// Per-geminal orbital widths from the REKS_GEMINAL_WIDTHS array option. Empty =
    /// all geminals 2-orbital (standard REKS). When set, for REKS(N,M): one width per
    /// 2-electron geminal (length N/2), widths summing to M.
    std::vector<int> reks_geminal_widths_;

    /// Per-generation FON lower bound, indexed by generation (0=n, 1=m, 2=u, ...).
    /// reks_fon_lower_[g] >= 0 pins active generation-g geminal FONs to
    /// [reks_fon_lower_[g], 2]; < 0 disables. Set from REKS_<G>_FON options,
    /// each defaulting to -1.
    std::array<double, reks::studio::kMaxGen> reks_fon_lower_{};


    std::vector<double> prev_fon_;       ///< prev-iter gen-0 FON, all sectors concatenated, for the printed df delta
    double prev_E_total_ = 0.0;          ///< prev-iter E_SA for dE / oscillation
    double prev_dE_ = 0.0;               ///< prev dE for sign-flip detection
    double last_computed_dE_ = 0.0;      ///< dE before prev_E_total_ is updated
    int energy_oscillation_count_ = 0;   ///< cumulative dE sign-flip count

    /// Adaptive level-shift + MOM-style reorder applied around the F_MO diagonalization.
    reks::OrbitalGuard orbital_guard_;

    /// TRAH combined solver (joint orbital+FON) toggle.
    bool use_trah_ = false;
    /// True only while GVB-DIIS has not activated (ctrl_state_ inactive); use_trah_ itself
    /// never resets after a TRAH warmup hands off.
    bool trah_live() const { return use_trah_ && !ctrl_state_.is_active(); }
    reks::TRAHState trah_state_;               ///< Trust region persistent state
    bool trah_kappa_disabled_ = false;         ///< Kappa rotations disabled after persistent cycle

    double trah_gorb_norm_ = 0.0;              ///< ||g_orb||_F at the current Fock
    double trah_gfon_norm_ = 0.0;              ///< kkt_fon_gradient_norm() at the current Fock

    /// ||dE/dn|| over the free FON DOFs of every FON block, a DOF at its bound with the
    /// gradient pointing outward excluded: n >= 2 - 1e-8 with g < 0, n <= lo + 1e-8 with g > 0.
    double kkt_fon_gradient_norm() const;

    /// READ guess with all FON pinned at boundary -> zero TRAH step (KKT-OK but
    /// wrong basin). On detection, CI-init restarts FON to escape the trap.
    bool read_boundary_trap_ = false;

    /// TRAH combined FON+orbital step.
    void combined_step();

    /// Fixed base-sector ordinal of the SA cassette; the default sector for calls
    /// that take no explicit run-sector argument.
    int sa_sector() const { return sa_cassette_.sector(); }
    /// SA-context FON snapshot (reel_.fon_state[sa_sector()]).
    const reks::studio::FONSnapshot& sa_fons() const { return reel_.fon_state[sa_sector()]; }
    reks::studio::FONSnapshot&       sa_fons()       { return reel_.fon_state[sa_sector()]; }

    /// Free FON occupations of block (sector s, generation gen), in
    /// reks::sector_fon_dofs(s, gen, ...) order: position i <-> DOF (geminal d.g, comp
    /// d.comp) of reel_.fon_state[s]. Each geminal exposes comps [0, width-1);
    /// n[width-1] = 2 - sum(free) is dependent, not a DOF.
    std::vector<double> fon_vector(int s, int gen) const {
        const auto dofs = reks::sector_fon_dofs(s, gen, sa_cassette_);
        const auto& layer = reel_.fon_state[s].layers[gen];
        std::vector<double> v;
        v.reserve(dofs.size());
        for (const auto& d : dofs) v.push_back(layer[d.g].n[d.comp]);
        return v;
    }
    void set_fon_vector(int s, int gen, const std::vector<double>& fons) {
        const auto dofs = reks::sector_fon_dofs(s, gen, sa_cassette_);
        if (fons.size() != dofs.size())
            throw PSIEXCEPTION("set_fon_vector: size does not match FON DOF count");
        auto& layer = reel_.fon_state[s].layers[gen];
        for (size_t i = 0; i < dofs.size(); ++i)
            layer[dofs[i].g].n[dofs[i].comp] = fons[i];
        for (int g : sa_cassette_.geminals_active(s, gen)) {
            const int w = sa_cassette_.geminal_width(g);
            double sum = 0.0;
            for (int c = 0; c < w - 1; ++c) sum += layer[g].n[c];
            layer[g].n[w - 1] = 2.0 - sum;
        }
    }
    /// Named wrappers for the SA sector's two lowest generations: n = gen 0, m = gen 1.
    std::vector<double> n_fon_vector() const { return fon_vector(sa_sector(), 0); }
    std::vector<double> m_fon_vector() const { return fon_vector(sa_sector(), 1); }

    /// FON snapshot indexed by FON block (parallel to fon_blocks_); entry b holds
    /// fon_vector(fon_blocks_[b].s, fon_blocks_[b].gen).
    std::vector<std::vector<double>> capture_all_fons() const {
        std::vector<std::vector<double>> out(fon_blocks_.size());
        for (size_t b = 0; b < fon_blocks_.size(); ++b)
            out[b] = fon_vector(fon_blocks_[b].s, fon_blocks_[b].gen);
        return out;
    }
    void restore_all_fons(const std::vector<std::vector<double>>& fons) {
        for (size_t b = 0; b < fons.size() && b < fon_blocks_.size(); ++b)
            set_fon_vector(fon_blocks_[b].s, fon_blocks_[b].gen, fons[b]);
    }

    /// GVB-DIIS (Muller, R. P. et al. J. Chem. Phys. 1994, 100, 1226).
    bool use_gvb_diis_ = false;                ///< Use GVB-DIIS convergence accelerator
    reks::ControllerState ctrl_state_;          ///< Activation x quiescence axes + landing accounting
    bool use_plain_ = false;                   ///< No accelerator: plain F_reks diag + FON Newton
    reks::GVBDIISEngine gvb_diis_;             ///< DIIS engine (F^g storage + extrapolation)
    SharedMatrix F_gen_;                       ///< Cached generalized Fock for reuse within the iter
    double gvb_diis_gorb_norm_ = 0.0;          ///< Orbital gradient Frobenius norm ||g_orb||_F (not rms)
    bool gvb_diis_had_swaps_ = false;          ///< Prev-iter orbital swaps occurred
    int gvb_diis_start_ = 5;                   ///< First iteration to use F^g (burn-in with F_reks)
    bool gvb_fon_initialized_ = false;         ///< First gvb_fon_step() call sets FON=1.0

    /// Settings shared by both gvb_fon_step() micro-solves; block-local overrides are the
    /// per-generation lower bound and the history switch.
    reks::MicroSolverConfig fon_micro_cfg_;
    /// Distance from a FON bound inside which the gen-0 multi-start scan calls a minimum
    /// boundary-trapped and prefers the interior one.
    double fon_micro_boundary_skin_ = 0.05;

    /// Best-iterate memento: the lowest-gorb iterate seen this SCF. Orbitals, orbital energies,
    /// FONs and engine frame form one snapshot, captured and restored together.
    SharedMatrix gvb_best_Ca_;
    SharedVector gvb_best_eps_;
    std::vector<std::vector<double>> gvb_best_fons_;  ///< [block][i] as capture_all_fons()
    reks::EngineMemento gvb_best_engine_memento_;
    double gvb_best_gorb_ = -1.0;                  ///< -1 = no best captured yet
    bool gvb_prev_did_extrap_ = false;
    int gvb_verdict_trips_ = 0;                    ///< Monitor-verdict rewinds this SCF
    int gvb_landing_count_ = 0;                    ///< Executed landings this SCF (any path)
    bool gvb_null_step_ = false;                   ///< One-shot: this iteration takes no step
    int gvb_landed_iter_ = -1;                     ///< iteration of the last executed landing; -1 = none
    bool gvb_fock_redefined_ = false;              ///< Fock definition changed since the last form_F
    double gvb_best_E_ = 0.0;                      ///< E_SA at the best iterate (valid when best is set)
    int gvb_best_iter_ = -1;                       ///< iteration of the best capture; -1 = none
    std::map<std::string, double> gvb_best_energies_;  ///< energy components of the best iterate

    /// Which single iterate the reported (E, gorb) pair describes: CURRENT = the live one,
    /// REJECTED (bad/bad) on a null-step rewind, BEST (best/best) on stand-on-best paths.
    enum class GvbReportWitness { CURRENT, REJECTED, BEST };
    GvbReportWitness gvb_report_witness_ = GvbReportWitness::CURRENT;
    bool gvb_report_E_override_armed_ = false;     ///< One-shot compute_E best-iterate energies (BEST pair)
    double gvb_report_gorb_ = 0.0;                 ///< ||g_orb||_F of the witnessed iterate (reported, not gated)

    /// Frobenius orbital gradient -> rms per matrix element (D_CONVERGENCE units).
    double gorb_rms(double gorb_fro) const { return gorb_fro / nmopi_[0]; }

    /// Persistence latch: streak of consecutive iterations where both
    /// |dE| < E_CONVERGENCE and rms < D_CONVERGENCE hold. The streak counter itself
    /// lives in ctrl_state_, which every landing/restart path clears.
    int gvb_gate_streak_iter_ = -1;                ///< iteration_ of the last streak update
    int gvb_gate_streak_req_ = 2;                  ///< REKS_GVB_GATE_STREAK option: confirmation depth
    double gvb_gate_E_cur_ = 0.0;                  ///< compute_E return this iteration
    double gvb_gate_E_prev_ = 0.0;                 ///< compute_E return the previous iteration
    double gvb_gate_dE_ = 0.0;                     ///< gvb_gate_E_cur_ - gvb_gate_E_prev_
    bool gvb_gate_dE_valid_ = false;               ///< A previous-iteration energy exists
    int gvb_gate_E_iter_ = -1;                     ///< iteration_ of the last energy record

    /// Analysis methods with a printed table.
    enum PrintedAnalysis : int {
        kPrintedChirgwinCoulson = 0,
        kPrintedMayer,
        kPrintedWiberg,
        kPrintedRadical,
        kPrintedNto,
        kPrintedExciton,
        kPrintedFragmentCt,
        kPrintedFcd,
        kPrintedFed,
        kPrintedEkt,
        kPrintedAnalysisCount
    };
    mutable std::array<bool, kPrintedAnalysisCount> printed_analysis_{};
    void mark_printed(PrintedAnalysis a) const { printed_analysis_[a] = true; }

    /// Restore the best iterate (orbitals, orbital energies, FONs, engine frame), flush the engine's
    /// DIIS history, flag the null step, record the landing iteration in gvb_landed_iter_ and the witness.
    /// retain_history keeps the subspace minus its newest vector instead of flushing; for the
    /// frame-relative ORB history it holds only when the best memento anchor bitwise-matches
    /// the current anchor.
    void execute_landed_rewind(GvbReportWitness witness, bool retain_history = false);
    /// Drop the best iterate and its engine memento, and re-arm the trajectory monitors.
    void clear_gvb_best();

    /// Per-run convergence quality: wfn variables + the [QUALITY] trace line.
    void report_convergence_quality();
    /// Apply the witness to the reported pair: gvb_report_gorb_ takes gvb_best_gorb_ under BEST,
    /// which also arms the one-shot compute_E override, or gvb_diis_gorb_norm_ under
    /// CURRENT/REJECTED, which disarms it. The gated member is never written here.
    /// A landing at MAXITER overrides the pair after it with the re-evaluated landed frame.
    void gvb_report_pair(GvbReportWitness witness);

    reks::DiisController diis_controller_;
    reks::OutcomeGuard outcome_guard_;
    double gvb_d_conv_ = 1e-5;                     ///< D_CONVERGENCE option
    double gvb_e_conv_ = 1e-6;                     ///< E_CONVERGENCE option
    int gvb_scf_maxiter_ = 0;                      ///< MAXITER option
    /// Anti-cycling ladder past the restart budget: ARMED -> RETAIN (rewind to best keeping
    /// the DIIS subspace, damped base map) -> FALLBACK (live DIIS, monitor verdicts
    /// discarded). Reset at activation and on basin transition. Held in ctrl_state_.
    using QuiesceLadder = reks::ControllerState::Rung;
    double diis_orb_base_map_damp_ = 0.6;          ///< ORB re-anchored base-map damping alpha

    /// Orbital-rotation DIIS (Ionova, I. V.; Carter, E. A. J. Chem. Phys. 1995, 102, 1251;
    /// Sethio, D. et al. J. Phys. Chem. A 2024, 128, 2472); coexists with CFM (composite Fock
    /// matrix), selected by REKS_DIIS_FORMULATION = ORBITAL (default) or CFM.
    enum class DIISFormulation { CFM, ORBITAL };
    DIISFormulation diis_formulation_ = DIISFormulation::ORBITAL;
    reks::OrbitalDIISEngine orbital_diis_;
    reks::CfmAdapter cfm_adapter_{&gvb_diis_};
    reks::OrbAdapter orb_adapter_{&orbital_diis_};
    /// ORBITAL frame of the stepped state: Ca_ = Ca_ref_ * exp(K(orbital_diis_cum_kappa_)); holds for the
    /// live Ca_ from the head of form_G to the step, not between the step and the next head. Ca_ref_ is set
    /// at ORBITAL activation and re-anchored to Ca_ (kappa -> 0) on every engine restart.
    SharedMatrix Ca_ref_;
    std::vector<double> orbital_diis_cum_kappa_;   ///< Packed non-redundant pairs (size n_nonred)
    bool orbital_runtime_active_ = false;          ///< ORBITAL formulation live (vs CFM fall-back)
    /// Previous ORBITAL step's cap-fire flag.
    bool orbital_cap_fired_this_iter_ = false;

    /// Orbital-gradient norm over the rotation pairs (aa, ca, cv, av); frozen flags aa pairs
    /// to drop over the i<j packing, empty measures every rotation. A non-null blocks
    /// receives the per-block breakdown of the same pass.
    double compute_full_gradient_norm(SharedMatrix F_gen, const std::vector<char>& frozen = {},
                                      reks::GradientBlocks* blocks = nullptr) const;

    /// Role of every active slot: role_key[k] = (width, r) of the gen-0 geminal holding slot k,
    /// r = rank of its SA occupation inside that geminal (0 = highest occupancy); -1 for a slot
    /// outside every open geminal. Two slots share a role when their keys are equal.
    /// unit, if non-null, receives the open-geminal index of every slot (-1 outside).
    std::vector<int> active_role_keys(std::vector<int>* unit = nullptr) const;

    /// Same-role inter-geminal rotations over the active i<j packing: 1 for a pair of slots
    /// with equal role keys in two different geminals. Length n_act*(n_act-1)/2, all zero
    /// below two open geminals.
    std::vector<char> same_role_aa_frozen() const;

    /// AO Fock of the uniform active density, invariant under every active-active rotation:
    ///   F_avg = h + J[2 D_core + q sum_k D_k] - x K[D_core + (q/2) sum_k D_k],  q = N_act / n_act
    /// from the reel J/K cache (no JK build). Null when that cache is absent.
    SharedMatrix build_uniform_active_fock() const;

    /// Active-space rotation V: identity outside the role blocks, eigenvectors of the active
    /// block of build_uniform_active_fock() inside every role block, each eigenvector placed in
    /// the slot of largest overlap, positive diagonal. Null below two open geminals or without
    /// the reel J/K cache. eigs / offdiag_norm receive the role-block eigenvalues and the
    /// Frobenius norm of the role blocks' off-diagonal part.
    SharedMatrix same_role_canonicalizer(std::vector<double>* eigs = nullptr,
                                         double* offdiag_norm = nullptr) const;

    /// Ca_(active) <- Ca_(active) U, U n_act x n_act; scratch reel_.trah_Ca_act_rot.
    void rotate_active_columns(const Matrix& U);

    /// Ca_(active) <- Ca_(active) V of same_role_canonicalizer(); active eps <- Fock diagonal
    /// c_a^T Fa c_a. No-op when the canonicalizer is null.
    void canonicalize_same_role_frame();

    /// Whether the SCF Fock build also forms the GVB-DIIS curvature inputs: the pair
    /// ERIs of the gamma correction (reel_.slot_diag / pair_k) and the T / R_k
    /// diagonals of the Newton denominators over all nmo MOs (reel_.curv_diag).
    bool want_curvature_diagonals() const { return use_gvb_diis_; }

    /// FON Newton solve with trust region + boundary guard (GVB-DIIS mode).
    void gvb_fon_step();

    /// Apply perm to the occupations of every run sector's and generation's geminal
    /// sharing g0's orbital span, leaving the Ca columns alone. perm indexes
    /// geminal_orbital_span(g0) positions, not MO indices: new slot k takes old slot
    /// perm[k]. Use when the columns have already been permuted and only the
    /// occupations still have to follow. pair_idx names the geminal in the trace.
    void permute_geminal_fons(int g0, const std::vector<int>& perm, int pair_idx);

    /// Relabel geminal g0's orbitals by perm: permutes the Ca columns of its orbital
    /// span and, through permute_geminal_fons, the n[] of every generation's geminal
    /// on that same span, leaving the energy invariant.
    void relabel_wide_geminal(int g0, const std::vector<int>& perm);

    /// Track E_SA across iterations: update last_computed_dE_, flag sign-flip oscillations.
    void print_sa_diagnostics();

    /// One-line per-iter diagnostic: "[REKS] iter=.. E_SA=.. dE=.." + FON + Fock gaps (grep-friendly).
    void print_iteration_diagnostics();

    /// READ-guess FON channel bypassing the reks_common_init reset of reel_.fon_state
    /// to FON=1.0: one gen-0 (n) matrix per run sector s. Presence of any sector's
    /// gen-0 guess + guess_Ca_ marks the loaded basis as trusted (resets skipped).
    std::vector<SharedMatrix> guess_fon_;

    /// READ guesses for the higher FON generations (gen >= 1: m, u, ...), per run
    /// sector s: guess_fon_upper_[s][gen] holds that generation's saved FON, null
    /// when absent.
    std::vector<std::array<SharedMatrix, reks::studio::kMaxGen>> guess_fon_upper_;

    /// True when any run sector carries a gen-0 READ FON guess (trusted-basis sentinel).
    [[nodiscard]] bool has_read_fon_guess() const {
        for (const auto& m : guess_fon_) if (m) return true;
        return false;
    }
    /// Clear every sector's READ FON guess (boundary-trap escape).
    void clear_read_fon_guess() {
        for (auto& m : guess_fon_) m.reset();
    }

    /// Allocates SCF matrices with beta aliased to alpha (REKS is restricted);
    /// sets the report level from REKS_REPORT_LEVEL, then dispatches to subclass_init().
    void reks_common_init();

    /// iter<=0 form_C on a trusted READ guess: no-op on Ca_, copies F_MO diagonal
    /// into epsilon_a_.
    void form_C_read_guess_update();

    /// Copies the live Ca_, epsilon_a_ and reel_.fon_state into the stage buffers.
    void stage_in();
    /// Swaps live state and stage buffers in place and sets staged_.
    void stage_out();
    /// Orbital step of form_C for iteration > 0: ORB-DIIS rotation, or TRAH step and F_MO diag.
    void form_C_step(double shift);

    /// Core/base densities and Da_ of the live Ca_.
    void form_frame_densities();
    /// form_frame_densities, then the SA microstate Focks, C_L and E_L of the live state.
    void evaluate_frame();

    /// Validate reel_ array sizes against the catalog (base-density count,
    /// SA microstate count); throws on mismatch. Allocates nothing.
    void allocate_reks_matrices();

    /// Print per-pool memory footprint of REKS-owned matrices.
    /// `tag` is appended to the header.
    void print_memory_footprint(const std::string& tag) const;

    /// Compute microstate energies E_L
    void compute_sa_energies();

    /// Compute the per-microstate weighting factors C_L.
    void compute_weighting_factors();

    /// Build each SI cassette's Hamiltonian from the converged SCF orbitals into
    /// si_results_. No-op if already run (si_computed_).
    void compute_si();

    /// Result of state-property computation, all in atomic units. Transition
    /// quantities are packed over pairs I < J (si_pair_index) and read the ordered
    /// block <I|E_pq|J> with I the lower state: the electric moment is even under
    /// I <-> J, the magnetic and velocity moments and the rotatory strengths odd.
    struct SIProperties {
        /// Every member is sized over the property states n_rep = SIResult::n_prop:
        /// n_pairs = n_rep*(n_rep-1)/2, and si_pair_index takes n_rep as its bound. A
        /// member of a block SI_REKS_ANALYSIS does not compute is empty.
        std::vector<std::array<double, 3>> perm_dipole;   ///< [n_rep]
        std::vector<std::array<double, 3>> trans_dipole;  ///< [n_pairs] <I|mu|J>, mu = -r
        std::vector<std::array<double, 3>> vel_dipole;    ///< [n_pairs] <I|nabla|J>
        /// [n_pairs] m_IJ = 0.5 <I|-(r x nabla)|J>, the real vector Im<J|m|I> of the
        /// magnetic moment m = -L/2 (unit e hbar/m_e = 2 mu_B); origin of the frame.
        std::vector<std::array<double, 3>> mag_dipole;
        std::vector<double> osc_str;    ///< [n_pairs] f = 2/3 dE |mu|^2
        std::vector<double> osc_vel;    ///< [n_pairs] f = 2/(3 dE) |<nabla>|^2
        std::vector<double> rot_len;    ///< [n_pairs] R = mu . m
        std::vector<double> rot_vel;    ///< [n_pairs] R = -(<nabla> . m)/dE
        /// [n_rep] Cartesian quadrupole xx,xy,xz,yy,yz,zz (nuclear + electronic, origin 0).
        std::vector<std::array<double, 6>> quad;
        std::vector<std::array<double, 6>> tr_quad;  ///< [n_pairs] <I|Q|J>
        /// Atomic charges, row-major [state or pair][atom]: states Z_A - N_A, pairs
        /// -<I|N_A|J> with N_A the Mulliken or Lowdin population operator of atom A.
        std::vector<double> charges_M, charges_L;        ///< [n_rep * n_atom]
        std::vector<double> tr_charges_M, tr_charges_L;  ///< [n_pairs * n_atom]
        /// Mayer and Wiberg-Lowdin bond indices of the state densities, [n_rep * n_atom^2].
        std::vector<double> mayer, wiberg;
        /// Moments of order l = 3..multipole_order, entry l - 3, Cartesian components in
        /// ao_multipoles order (n_comp = (l+1)(l+2)/2, nuclear + electronic, origin 0):
        /// states [n_rep * n_comp], transitions <I|M|J> [n_pairs * n_comp].
        std::vector<std::vector<double>> mpole, tr_mpole;
    };

    /// Cassette-independent one-electron property integrals over the frozen orbitals
    /// (Ca_fock_transform): nuclear + core dipole and the active blocks of the dipole
    /// (electron charge included), of -(r x nabla) as libmints stores it, and of
    /// nabla; the two derivative operators are antisymmetric, so only their active
    /// blocks carry cross-state content. Origin (0,0,0) of the frame throughout.
    /// The quadrupole Q_ab = -r_a r_b follows the same pattern (components xx,xy,xz,
    /// yy,yz,zz); the atomic population operators g^A_pq (reks::pop::atom_operators)
    /// carry the core populations separately. Each group is built only when a computed
    /// SI_REKS_ANALYSIS block reads it (reks::analysis::Request::needs_*); the others
    /// stay empty.
    struct PropertyIntegralCache {
        std::array<double, 3> mu_nuc  = {0.0, 0.0, 0.0};
        std::array<double, 3> mu_core = {0.0, 0.0, 0.0};
        std::array<std::vector<double>, 3> d_act;   ///< [axis][p*N_act+q] dipole
        std::array<std::vector<double>, 3> l_act;   ///< [axis][p*N_act+q] -(r x nabla)
        std::array<std::vector<double>, 3> n_act;   ///< [axis][p*N_act+q] nabla
        std::array<double, 6> q_nuc  = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        std::array<double, 6> q_core = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        std::array<std::vector<double>, 6> q_act;   ///< [comp][p*N_act+q] quadrupole
        std::vector<double> gM, gL;         ///< [A*N_act^2 + p*N_act+q] Mulliken / Lowdin
        std::vector<double> qM_core, qL_core;  ///< [A] core populations
        std::vector<double> Z;              ///< [A] nuclear charges
        std::vector<SharedMatrix> ao_dipole;      ///< AO dipole integrals (3)
        std::vector<SharedMatrix> ao_quadrupole;  ///< AO quadrupole integrals (6)
        /// Components of the orders l = 3..multipole_order in ao_multipoles order:
        /// active blocks [comp][p*N_act+q], nuclear and core parts [comp].
        int multipole_order = 0;
        std::vector<std::vector<double>> mp_act;
        std::vector<double> mp_nuc, mp_core;
    };

    /// Post-SI results the CP-REKS response (build_response_data) reads again, kept from
    /// the property pass in finalize() and released by the response: the adiabatic 1-RDM
    /// of every SI cassette (empty without a diabatic RDM), the diagonal of each property
    /// state's active 1-RDM (active_occ[K][k * N_act + p], k < n_prop of cassette K) and the
    /// AO multipole integrals.
    struct PostSiReuse {
        std::vector<std::vector<double>> rho_adiab;
        std::vector<std::vector<double>> active_occ;
        std::vector<SharedMatrix> ao_dipole, ao_quadrupole;
    };
    PostSiReuse post_si_reuse_;

    /// Velocity transition moments p = <I|nabla|J> of each SI cassette (canonical index)
    /// from the property pass in finalize(), packed over the pairs I < J < n of its property
    /// states (si_pair_index); p empty when not computed.
    struct VelocityMoments {
        int n = 0;
        std::vector<std::array<double, 3>> p;
    };
    std::vector<VelocityMoments> si_velocity_moments_;

    /// Build the cassette-independent property integrals the blocks of si_analysis_
    /// read; bv supplies the metric views of the same orbitals for the population
    /// operators.
    PropertyIntegralCache build_property_integral_cache(const reks::pop::BondViews& bv) const;

    /// Pure: the task groups of si_analysis_ over the adiabatic 1-RDM rho_adiab (block-row
    /// stride sir.n_prop) -- permanent multipoles; electric transition moments with f_len;
    /// velocity / magnetic moments with f_vel and rotatory strengths; atomic charges of
    /// states and pairs; bond indices of the states. A group not computed stays empty.
    SIProperties compute_state_properties(const reks::SIResult& sir,
                                          const std::vector<double>& rho_adiab,
                                          const PropertyIntegralCache& ints,
                                          const reks::pop::BondViews& bv) const;

    /// Natural transition orbitals of every pair I < J of the reported states, rows
    /// t = si_pair_index(I, J, n_rep): SVD of the ordered transition 1-RDM
    /// T = rho^(IJ) = U diag(s) V^T, holes = U (bra index p), particles = V (ket index q),
    /// columns by descending s.
    struct StateNTO {
        int n_rep = 0;
        int n_trans = 0;                ///< n_rep (n_rep - 1) / 2
        int n_active = 0;
        std::vector<double> weights;    ///< [n_trans * n_active] w_k = s_k^2 / sum s^2
        std::vector<double> norm2;      ///< [n_trans] sum s^2 = |T|_F^2
        std::vector<double> pr;         ///< [n_trans] (sum s^2)^2 / sum s^4
        std::vector<double> holes;      ///< [n_trans * n_active^2] U, row p, column k
        std::vector<double> particles;  ///< [n_trans * n_active^2] V, row q, column k
    };

    /// Pure; empty when rho_adiab is empty or n_prop < 2.
    StateNTO compute_state_nto(const reks::SIResult& sir,
                               const std::vector<double>& rho_adiab) const;

    /// Transition quadrupoles, atomic and transition charges and bond indices of the first
    /// n_print states and the pairs among them, each table when si_analysis_ requests it;
    /// props is packed over n_rep states.
    void print_state_populations(const SIProperties& props,
                                 const reks::studio::Cassette& cassette, int n_rep,
                                 int n_print) const;

    /// NTO weights, participation ratio and Omega (exc) of the pairs among the first
    /// n_print states.
    void print_state_nto(const StateNTO& nto, const std::vector<reks::pop::ExcitonDescriptors>& exc,
                         const reks::studio::Cassette& cassette, int n_print) const;

    /// Register "SSR NTO WEIGHTS" (rows = pairs) and the AO holes/particles C_act U, C_act V
    /// of every pair as "SSR NTO HOLES/PARTICLES AO ROOT I -> ROOT J" under " K=<K>",
    /// sector-qualified; primary_alias adds the bare names of the weights and of the
    /// pairs I = 0 (set_array_variable clones, so pairs I > 0 carry the K name only).
    /// Only pairs among the leading n_store states are registered.
    void register_nto_wfn_variables(int K, int s, const StateNTO& nto, int n_store,
                                    const SharedMatrix& C_act, bool primary_alias);

    /// MO-consistency block: Ca vs Ca_fock_transform in a window around the active orbitals.
    void print_mo_consistency() const;

    /// Debug-only F_REKS_MO block (off-diag occ/act -> 0 at convergence).
    void print_f_reks_mo_debug() const;

    /// `==> State interaction: cassette K, METHOD <==` banner of an SI block; the label
    /// reflects the cassette's own pool dimension. A later cassette of a spin adds one line
    /// comparing its configuration count with the first cassette of that spin.
    void print_si_block_header(const reks::studio::Cassette& cassette, int K) const;

    /// Width of the "Pair" column of the pair tables over the first n_print states of SI
    /// cassette K (labels of report::pair_label with the cassette argument).
    int pair_label_width(int spin2, int n_print, int K) const;

    /// Index K of `cassette` in si_cassettes_; `cassette` must be an element of it.
    int si_cassette_index(const reks::studio::Cassette& cassette) const;

    /// Subsection title inside the block of `cassette`: `title`, plus ", cassette K" when
    /// the run has more than one SI cassette.
    std::string cassette_title(const reks::studio::Cassette& cassette, const std::string& title) const;

    /// Print the SI Hamiltonian + Overlap matrices.
    void print_si_hamiltonian_overlap(const reks::studio::Cassette& cassette,
                                      const reks::SIResult& sir) const;

    /// Per-active-orbital occupations plus orbital energies and the geminal pair
    /// partitioning of every scheme the cassette spans. One FON row per (active
    /// generation, scheme) the cassette populates, labelled by generation_letter.
    void print_fon_table(const reks::studio::Cassette& cassette) const;

    /// Transitions (dE, electric moment, f_len; TRANSITION_DIPOLE) and velocity / magnetic
    /// moments (f_vel, R_vel; E_TDM_VEL or M_TDM) of the pairs among the first n_print
    /// states.
    void print_state_transitions(const SIProperties& props,
                                 const reks::studio::Cassette& cassette,
                                 const reks::SIResult& sir, int n_print) const;

    /// Register SI-module data as wfn variables under "<BASE> K=<K>" (and bare
    /// base when primary_alias). Run sector s qualifies the names for s > 0
    /// ("REKS SECTOR s ..."); s == 0 keeps the byte-stable single-sector names.
    /// Arrays over the config axis (coefficients, Hamiltonian, overlap, diabatic
    /// 1-RDM) are exported from REKS_REPORT_LEVEL 3 up and carry no bare alias; the
    /// property arrays of the blocks si_analysis_ requests.
    void register_si_wfn_variables(int K, int s,
                                   const reks::SIResult& sir,
                                   const SIProperties& props,
                                   bool primary_alias,
                                   const reks::rdm::DiabaticRdm& rho_diab);

    /// DENSITIES: "SSR 1-RDM ACTIVE STATE=k" (N_act x N_act, bare alias when
    /// primary_alias) of the leading n_store states and "SSR 1-RDM ADIABATIC" (K-suffixed
    /// only; rows I*n_store+J, cols p*N_act+q) gathered from rho_adiab (stride n_prop).
    void register_density_wfn_variables(int K, int s, const std::vector<double>& rho_adiab,
                                        int n_prop, int n_store, bool primary_alias);

    /// Pure; returns empty when SI data is missing or the catalog carries no diabatic RDM.
    /// rho_adiab is the adiabatic 1-RDM tensor from rdm::adiabatic.
    reks::StateNaturalOrbitals compute_state_natural(
        const reks::studio::Cassette& cassette, const reks::SIResult& sir,
        const std::vector<double>& rho_adiab) const;

    /// Natural occupations and orbitals of the first n_print states; the state 1-RDMs
    /// (level 5) and the integrity block (level 4) as debug output.
    void print_state_natural(const reks::StateNaturalOrbitals& nos, int K,
                             const reks::studio::Cassette& cassette,
                             const reks::SIResult& sir,
                             const reks::rdm::DiabaticRdm& rho_diab, int n_print) const;

    /// Register NO data as wfn variables (natural occupations, natural orbitals in the
    /// active and AO basis): " K=<K>" per module, " STATE=<k>" per state; also bare
    /// aliases when primary_alias. Run sector s qualifies the names for
    /// s > 0 ("REKS SECTOR s ..."); s == 0 keeps the byte-stable single-sector names.
    /// Exports the leading min(n_store, nos.n_states) states; C_act = the active AO
    /// columns (nso x N) the AO natural orbitals are expanded over.
    void register_natural_wfn_variables(
        int K, int s,
        const reks::StateNaturalOrbitals& nos,
        int n_store, const SharedMatrix& C_act,
        bool primary_alias);

    /// Radical indices of the first n_print states; atomic unpaired populations are
    /// exported only.
    void print_state_radical(const reks::naturals::RadicalIndices& rad,
                             const reks::studio::Cassette& cassette, int n_print) const;

    /// Register "SSR RADICAL INDICES" (n x [y0, y1, N_D, N_U, N_U,nl], bare alias when
    /// primary_alias) and "SSR UNPAIRED ATOMIC POPULATIONS" (n x n_atom, K-suffixed
    /// only), sector-qualified, for the leading n = min(n_store, rad.n_states) states.
    void register_radical_wfn_variables(int K, int s, const reks::naturals::RadicalIndices& rad,
                                        int n_store, bool primary_alias);

    /// Exciton and charge-transfer descriptors and natural difference orbitals of every
    /// pair I < J of the reported states (reks::pop::exciton_descriptors), from the
    /// ordered blocks rho^(IJ) and the difference densities rho^(JJ) - rho^(II), entries
    /// ordered by si_pair_index(I, J, n_rep); atom_fragment maps atoms to the molecule's
    /// fragments (empty for one fragment). Empty when rho_adiab is empty or n_prop < 2.
    std::vector<reks::pop::ExcitonDescriptors> compute_state_exciton(
        const reks::SIResult& sir, const std::vector<double>& rho_adiab,
        const PropertyIntegralCache& ints, const std::vector<int>& atom_fragment) const;

    /// Exciton descriptors, hole/particle populations per atom and, for a fragmented
    /// molecule (atom_fragment), the fragment CT and population tables over the pairs among
    /// the first n_print states; exc holds the pairs I < J of n_rep reported states.
    /// fragment_skip, when set, says why the fragment tables are absent.
    void print_state_exciton(const std::vector<reks::pop::ExcitonDescriptors>& exc, int n_rep,
                             const reks::studio::Cassette& cassette, int n_print,
                             const std::vector<int>& atom_fragment,
                             const std::string& fragment_skip) const;

    /// Register, rows = pairs (si_pair_index), sector-qualified: "SSR EXCITON DESCRIPTORS",
    /// "SSR DIFFERENCE DENSITY EIGENVALUES" and, for a fragmented molecule, "SSR CT
    /// FRAGMENT DESCRIPTORS" (bare alias when primary_alias); K-suffixed only: "SSR CT
    /// OMEGA ATOMS", "SSR EXCITON HOLE/PARTICLE POPULATIONS" (n_pairs x n_atom), "SSR CT
    /// FRAGMENT HOLE/PARTICLE POPULATIONS" (n_pairs x n_frag) and the AO natural difference
    /// orbitals C_act V as "SSR NDO AO ROOT I -> ROOT J" (nso x n_active); exc holds the
    /// pairs I < J of n_rep states, the pairs of the leading n_store are registered.
    void register_exciton_wfn_variables(int K, int s,
                                        const std::vector<reks::pop::ExcitonDescriptors>& exc,
                                        int n_rep, int n_store, const SharedMatrix& C_act,
                                        bool primary_alias);

    /// FCD (Lowdin, Mulliken) couplings of the pairs among the first n_print states and FED
    /// couplings of the pairs of excited ones, per fragment pair F < G, in Eh and meV.
    void print_fragment_couplings(const std::vector<reks::pop::FragmentCouplings>& cpl,
                                  const reks::studio::Cassette& cassette, int n_print) const;

    /// Register K-suffixed, sector-qualified, F and G 1-based: "SSR FCD LOWDIN COUPLINGS F G",
    /// "SSR FCD MULLIKEN COUPLINGS F G" (m x m) and "SSR FED COUPLINGS F G"
    /// ((m-1) x (m-1), excited states 1..m-1), m = min(n_store, n_rep): the leading blocks
    /// of the couplings computed over the n_rep states.
    void register_coupling_wfn_variables(int K, int s,
                                         const std::vector<reks::pop::FragmentCouplings>& cpl,
                                         int n_store);

    /// Occupation (0..2) of each of the nmo MOs in the unrelaxed density of state `root` of SI
    /// cassette K: 2 for core MOs, the diagonal of the state's active 1-RDM for active MOs
    /// (post_si_reuse_.active_occ, else contracted from rho_diab, the diabatic RDM of cassette
    /// K, built here when empty), 0 for virtual MOs; empty when the catalog has no diabatic RDM.
    std::vector<double> state_mo_occupations(int K, int root, int nmo,
                                             reks::rdm::DiabaticRdm& rho_diab) const;

    /// Extended Koopmans' theorem of one state from its energy-derivative pair
    /// (W, D) in the reel_.Ca_fock_transform MO basis (reks_ekt.h): solve at
    /// REKS_EKT_OCC_TOL and export the arrays named by
    /// name_of("EKT IONIZATION ENERGIES" | "EKT POLE STRENGTHS" |
    /// "EKT NATURAL OCCUPATIONS" | "DYSON ORBITALS MO" | "DYSON ORBITALS AO").
    /// sector selects the spin manifold (a non-singlet one is spin-averaged). Returns the
    /// result under the caption state_label for reks::ekt::print_section.
    reks::ekt::EktState publish_ekt(const SharedMatrix& W_mo, const SharedMatrix& D_mo, int sector,
                                    const std::string& state_label,
                                    const std::function<std::string(const std::string&)>& name_of);

    /// MO labels "<energy rank><irrep>", active MOs with their letter: "8A(b)".
    std::vector<std::string> mo_labels() const;

    /// EKT of the SA-REKS ensemble (REKS_EKT without an SI gradient deck): the
    /// Z = 0 limit of the SI-state pair, W = sym(generalized Fock), D = 2 f^SA.
    void publish_ensemble_ekt();

    void setup_potential() override;  ///< Create UV potential instead of RV
    void save_density_and_energy() override;
    double compute_initial_E() override;
    /// REKS-specific guess: READ propagates full Ca (incl. active virtuals)
    /// without touching nalphapi_/nalpha_; all other types delegate to HF::guess().
    void guess() override;
    /// S>0: symmetric occupation proxy nalphapi_ = nbetapi_ = Ncore_ + n_active_orbitals()
    /// (Ms=0 densities are spin-symmetric); S=0 delegates to the HF aufbau.
    void find_occupation() override;
    /// Makes C a full S-orthonormal basis on irrep h: S-metric MGS over the loaded cols
    /// 0..n_loaded-1 (dropping linearly dependent ones, survivors compacted to the front
    /// in order), then seeds the remaining cols from X. Returns the surviving loaded count.
    static int complete_orbital_basis(SharedMatrix C, SharedMatrix S, SharedMatrix X,
                                      int n_loaded, int h);
    void form_D() override;           ///< form_frame_densities unless the live state is staged (already evaluated)
    void form_G() override;
    void form_V() override;           ///< Use UV for spin-polarized XC
    void form_F() override;
    void form_initial_F() override;  ///< SAD iteration: H + G of the SAD density; otherwise form_F()
    SharedMatrix form_FDSmSDF(SharedMatrix Fso, SharedMatrix Dso) override;  ///< rms = TRAH / GVB-DIIS gate rms
    void form_C(double shift = 0.0) override;
    double compute_E() override;
    void finalize() override;         ///< Clean up UV potential
    void print_orbitals() override;   ///< 3-section print: Core / Active (with FON) / Virtual

    /// Global 0-based energy rank of every MO (irrep 0; REKS is C1).
    std::vector<int> mo_energy_rank() const;

    /// Energy-rank symmetry label ("5A","10A",...) for each active slot
    /// k = 0..n_active_orbitals()-1.
    std::vector<std::string> active_orbital_labels() const;

    /// (ij|kl) MO ERI tiles for the canonical pairs (k<=l) in rank1_pairs.
    /// Precondition: rank1_pairs canonical and strictly sorted.
    /// stage_bucket records the JK call under key "jk_compute_active_eri".
    [[nodiscard]] reks::ActiveEriTiles compute_active_mo_eri(
        const std::vector<int>& active_mo_indices,
        const std::vector<std::pair<int,int>>& rank1_pairs,
        reks::StageBucket* stage_bucket);

    /// XC-kernel block of the act-act orbital Hessian, n_rot x n_rot row-major over the
    /// canonical rotation pairs (i<j), grid-direct through the SA microstate response
    /// sweep (UV::compute_Vx_microstates_mo): the trial density of rotation (p,q) in
    /// microstate L, spin s is C_L (n^s_q - n^s_p)(phi_p phi_q + phi_q phi_p), the
    /// kernel response rows of every rotation are antisymmetrized over (i,j) and
    ///   H_xc[(ij),(pq)] = -2 (R^{(pq)}_ij - R^{(pq)}_ji),  R = sum_{L,s} n^s_{L,i} (C^T f_xc[rho_L] rho_trial C)_ij,
    /// the same second-derivative structure as the Coulomb part of A2e. Empty when the
    /// functional carries no XC. stage_bucket records the sweep under "xc_hessian_aa".
    [[nodiscard]] std::vector<double> compute_active_xc_hessian(reks::StageBucket* stage_bucket);

    /// Two-electron Hessian diagonals gamma_aa and gamma_ca, 2 sum_L C_L A2e(L,pq)
    /// over the pair ERIs (pp|kk) and (pk|pk). Those are the MO diagonals of the
    /// J_act/K_act Fock slots, built this iteration by build_sa_focks_MO and kept on
    /// reel_.slot_diag, or (pk|pk) off the DF tensor (reel_.pair_k) when no K slot
    /// exists; a wcombine JK leaves no plain K to read and throws.
    void compute_gamma_vectors(
        std::vector<double>& gamma_aa,
        std::vector<double>& gamma_ca) const;

    /// Build reel_.F_acc_MO = transform of Sum_L C_L (Fa_AO_L + Fb_AO_L), the
    /// C_L-weighted accumulated MO Fock.
    void build_F_acc_MO();

   public:
    REKS(SharedWavefunction ref_wfn, std::shared_ptr<SuperFunctional> functional);
    REKS(SharedWavefunction ref_wfn, std::shared_ptr<SuperFunctional> functional,
         Options& options, std::shared_ptr<PSIO> psio);
    ~REKS() override;

    /// Create C1 symmetry deep copy
    std::shared_ptr<REKS> c1_deep_copy(std::shared_ptr<BasisSet> basis);

    std::shared_ptr<VBase> V_potential() const override { return rv_potential_; }

    /// Seed the generation-0 (n) active-space FON from a saved wavefunction
    /// (READ-guess path). Matrix must have sa_cassette_.geminals_active_gen(0).size()
    /// entries; values within 1e-8 of {0,2} are clamped inside to avoid boundary
    /// traps. When unset (e.g. RHF->REKS cross-read or pre-FON .npy), form_C iter=0
    /// diagonalizes without an active-active freeze.
    void guess_fon(SharedMatrix fon, int s = 0) {
        if (s >= static_cast<int>(guess_fon_.size())) guess_fon_.resize(s + 1);
        guess_fon_[s] = fon;
    }

    /// Seed a higher-generation (gen >= 1: m, u, ...) active FON of run sector s from
    /// a saved wavefunction. Size must equal sa_cassette_.geminals_active_gen(gen).size().
    void guess_fon_upper(int gen, SharedMatrix fon, int s = 0) {
        if (s >= static_cast<int>(guess_fon_upper_.size())) guess_fon_upper_.resize(s + 1);
        guess_fon_upper_[s][gen] = fon;
    }

    /// Total microstate count (Catalog basis).
    [[nodiscard]] int n_microstates() const {
        return sa_cassette_.n_catalog_microstates();
    }

    /// SA microstate count = cardinality of sa_cassette_'s F_MO build set.
    [[nodiscard]] int n_sa_microstates() const {
        return static_cast<int>(sa_cassette_.microstates().size());
    }

    [[nodiscard]] double get_microstate_energy(int L) const {
        return reel_.E_L[L];
    }

    /// Occupation label of microstate L, e.g. "|a,b,c,a_,b_,d_|" (active MOs a.., beta barred).
    [[nodiscard]] std::string get_microstate_label(int L) const {
        return reks::report::microstate_label(sa_cassette_, L);
    }

    /// Get f_interp value for n-geminal g of run sector s.
    [[nodiscard]] double get_f_value(int g = 0, int s = 0) const {
        if (s < 0 || s >= static_cast<int>(reel_.fon_state.size())) return 0.0;
        const auto& layer = reel_.fon_state[s].layers[0];
        if (g < 0 || g >= static_cast<int>(layer.size())) return 0.0;
        const auto& fon = layer[g];
        return reks::f_interp(fon.n[0] * fon.n[1]);
    }

    /// Get SI Hamiltonian matrix (pre-diagonalization)
    [[nodiscard]] SharedMatrix SI_hamiltonian() const;
    /// Get SI eigenvalues (adiabatic state energies)
    [[nodiscard]] SharedVector SI_energies() const;
    /// Get SI eigenvectors (rows = states)
    [[nodiscard]] SharedMatrix SI_coefficients() const;
    [[nodiscard]] SharedMatrix SI_overlap() const;

    /// FON of orbital k of geminal g in generation gen (0=n, 1=m, 2=u, ...) of run
    /// sector s; 0 if out of range.
    [[nodiscard]] double get_fon(int g, int k, int gen = 0, int s = 0) const {
        if (gen < 0 || gen >= reks::studio::kMaxGen) return 0.0;
        if (k < 0 || k >= reks::studio::kMaxGemOrb) return 0.0;
        if (s < 0 || s >= static_cast<int>(reel_.fon_state.size())) return 0.0;
        const auto& layer = reel_.fon_state[s].layers[gen];
        return (g >= 0 && g < static_cast<int>(layer.size())) ? layer[g].n[k] : 0.0;
    }

    /// p = bonding orbital, the geminal's first orbital.
    [[nodiscard]] double get_fon_p(int g, int gen = 0, int s = 0) const {
        return get_fon(g, 0, gen, s);
    }

    /// q = antibonding orbital, the geminal's second orbital.
    [[nodiscard]] double get_fon_q(int g, int gen = 0, int s = 0) const {
        return get_fon(g, 1, gen, s);
    }

    /// Per-spin MO occupations with sector 0's n-FON written onto its active n-geminal orbitals.
    [[nodiscard]] SharedVector occupation_a() const override;
    [[nodiscard]] SharedVector occupation_b() const override { return occupation_a(); }

    [[nodiscard]] double get_lagrangian(int idx) const {
        const auto& l = reel_.lagrangians;
        return (idx >= 0 && idx < static_cast<int>(l.size())) ? l[idx] : 0.0;
    }

    /// Configuration energy E_K = sum_L C_L(K, fons) * E_L[L], evaluated against run
    /// sector s's FON snapshot; C_L, config_microstate_writes and the microstate
    /// count are catalog-global.
    [[nodiscard]] double get_config_energy(int K, int s = 0) const {
        if (K < 0 || K >= sa_cassette_.n_configs()) return 0.0;
        if (s < 0 || s >= static_cast<int>(reel_.fon_state.size())) return 0.0;
        std::vector<double> C_K(sa_cassette_.n_catalog_microstates(), 0.0);
        sa_cassette_.compute_C_L(K, reel_.fon_state[s], C_K);
        double E = 0.0;
        for (int L : sa_cassette_.config_microstate_writes(K))
            E += C_K[L] * reel_.E_L[L];
        return E;
    }

    /// Public per-sector FON vector accessors (active bonding p values of run sector s,
    /// generation gen). set mutates the live snapshot without re-running SCF.
    [[nodiscard]] std::vector<double> get_fon_vector(int s, int gen) const {
        return fon_vector(s, gen);
    }
    void put_fon_vector(int s, int gen, const std::vector<double>& fons) {
        set_fon_vector(s, gen, fons);
    }

    /// Total geminal slots in the catalog (generation-independent).
    [[nodiscard]] int n_pairs() const { return sa_cassette_.n_geminals(); }

    /// Scheme tag of geminal slot g (0 = SCF-optimized, >0 = post-SCF).
    [[nodiscard]] int get_n_scheme(int g) const {
        return (g >= 0 && g < sa_cassette_.n_geminals())
            ? sa_cassette_.geminal_templates()[g].scheme : -1;
    }

    /// Total configuration count (variant-global codegen constant).
    [[nodiscard]] int n_configs() const { return sa_cassette_.n_configs(); }

    /// Number of Lagrangian elements (variant-global).
    [[nodiscard]] int n_lagrangians() const {
        return sa_cassette_.n_lagrangian_pairs();
    }

    /// Dimension of the SI Hamiltonian (variant config count, HS excluded).
    [[nodiscard]] int n_si_states() const { return sa_cassette_.n_configs(); }

    /// Number of doubly-occupied core orbitals (MOs below the active space).
    [[nodiscard]] int get_Ncore() const { return Ncore_; }

    [[nodiscard]] int n_active_orbitals() const {
        return sa_cassette_.n_active_orbitals();
    }

    /// MO indices of active orbitals (length n_active_orbitals).
    [[nodiscard]] std::vector<int> get_active_mo_indices() const {
        return active_mo_indices_;
    }

    /// Active accelerators of this SCF iteration, in {"CFM-GVB-DIIS","ORB-GVB-DIIS","TRAH","PLAIN"};
    /// empty at iter<=0.
    [[nodiscard]] std::vector<std::string> iteration_labels() const override;

    /// Asymmetric generalized Fock for orbital gradient G[i,a] = 2*(F_gen[i,a]-F_gen[a,i]):
    ///   F_gen[p,q] = sum_L C_L * (n_alpha_L[p] * Fa_L[p,q] + n_beta_L[p] * Fb_L[p,q]).
    /// Asymmetric because row occupation weights differ across core/active/virt.
    SharedMatrix build_generalized_fock() const;

    /// SA pool manifest (immutable after make_cassette).
    [[nodiscard]] const reks::studio::Cassette& sa_cassette() const { return sa_cassette_; }

    /// 2S of SI cassette K (canonical index).
    [[nodiscard]] int si_cassette_spin2(int K) const { return cassette_spin2(si_cassettes_[K]); }

    /// Velocity transition moment p = <I|nabla|J> (1/a0) of states I != J of SI cassette K
    /// (canonical index), from the energy phase (SI_REKS_ANALYSIS E_TDM_VEL or M_TDM);
    /// p_JI = -p_IJ. False (p untouched) when it was not computed for this pair.
    bool si_velocity_moment(int K, int I, int J, std::array<double, 3>& p) const;

    /// Name of SI cassette K's array variable `base`: "<base> K=K", sector-qualified.
    [[nodiscard]] std::string si_array_name(int K, const std::string& base) const;

    /// The response deck: targets with their gradient / property / NAC flags.
    [[nodiscard]] const reks::studio::grad::GradDeck& response_deck() const { return grad_deck_; }

    /// AO base density of global microstate L, one spin, formed on demand as C C^T
    /// over its occupied Fock-snapshot orbitals. The reel keeps only the
    /// one-electron trace per occupation pattern, so the density lives in that
    /// factorization; a pattern with no occupied orbital gives the zero matrix.
    [[nodiscard]] SharedMatrix microstate_density(int L, bool alpha) const {
        SharedMatrix C = microstate_occupied_orbitals(L, alpha);
        return linalg::doublet(C, C, false, true);
    }

    /// Occupied-orbital factor of microstate L, one spin: Fock-snapshot
    /// (reel_.Ca_fock_transform) columns [0..Ncore_) +
    /// {active_mo_indices_[i] : occ_spin[i] = 1}, so that
    /// microstate_density(L, s) == C C^T exactly. May have zero columns.
    [[nodiscard]] SharedMatrix microstate_occupied_orbitals(int L, bool alpha) const;

    /// SA orbitals in the reel layout (AO x MO).
    [[nodiscard]] SharedMatrix sa_orbitals() const { return reel_.Ca_fock_transform; }

    /// Polarized two-spin clone of the functional; null until built.
    [[nodiscard]] std::shared_ptr<SuperFunctional> polarized_functional() const {
        return polarized_functional_;
    }

    /// The energy-phase UV potential (grid and point workers), kept through the SI
    /// gradient sweep when a response was run; null otherwise.
    [[nodiscard]] std::shared_ptr<psi::UV> uv_potential() const { return uv_potential_; }

    /// The f_xc memo of the response run, kept with the UV potential; null otherwise.
    [[nodiscard]] std::shared_ptr<psi::UV::MicrostateKernelMemo> kernel_memo() const {
        return kernel_memo_;
    }

    /// Hands the SCF's DF (A|B)^-1/2 to the gradient phase (null when the energy phase
    /// did not fit with MemDFJK or no SI gradient follows); the wavefunction drops it.
    [[nodiscard]] SharedMatrix take_df_metric_half_inverse() { return std::move(df_metric_half_inverse_); }

    /// Drops the f_xc memo and finalizes and releases the UV potential: at the end of
    /// the energy phase when no gradient sweep follows, else right after that sweep.
    void release_uv_potential();

    /// The "==> References <==" output block (one blank line before the heading), empty below
    /// REKS_REPORT_LEVEL 3: the primary reference of each method this run used, ACS style;
    /// nac = nonadiabatic couplings were computed.
    [[nodiscard]] std::string references_block(bool nac) const;
    /// IPR delocalization-penalty strength; 0.0 = penalty off.
    [[nodiscard]] double lambda_ipr() const { return lambda_ipr_; }

    /// Gradient-tract print verbosity, 0=silent, 1=flow/energies, 2=matrices, 3=all,
    /// read off REKS_REPORT_LEVEL: level 2 is the plain run report and the silent
    /// baseline here, and every level above it opens one more tier.
    [[nodiscard]] int reks_debug() const {
        const int extra = reks::report::level() - 2;
        return extra > 0 ? extra : 0;
    }

    /// True while the GVB-DIIS joint (dE, rms) gate still needs further consecutive iterations
    /// to reach REKS_GVB_GATE_STREAK, and on an iteration that executed a GVB-DIIS landing;
    /// false otherwise, and whenever the controller is inactive.
    [[nodiscard]] bool convergence_held() const override {
        return ctrl_state_.is_active() &&
               (ctrl_state_.gate_streak() < gvb_gate_streak_req_ || gvb_landed_iter_ == iteration_);
    }

    /// Marks the GVB-DIIS state for re-arming at the next form_F.
    void fock_definition_changed() override { gvb_fock_redefined_ = true; }
};

}  // namespace scf
}  // namespace psi

#endif  // REKS_H
