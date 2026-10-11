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
#include "psi4/libreks/reks_gradient_engine.h"
#include "psi4/libreks/reks_fon_solver.h"
#include "psi4/libreks/reks_diis_step.h"
#include "psi4/libreks/reks_scf.h"
#include "psi4/libreks/reks_si.h"
#include "psi4/libreks/reks_ekt.h"
#include "psi4/libreks/reks_naturals.h"
#include "psi4/libreks/reks_population.h"
#include "psi4/libreks/reks_properties.h"
#include "psi4/libreks/reks_report.h"
#include "psi4/libreks/reks_fon_relax.h"
#include "psi4/libreks/reks_grad_arch.h"
#include "psi4/libreks/reks_stage.h"
#include "psi4/libreks/reks_xc.h"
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
namespace reks {
struct FONObjective;
class GvbDiisDriver;
class FonStep;
class TrahDriver;
}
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

    /// Per run sector s: the SI pool, i.e. the sector's one SI cassette or the union of its
    /// cassettes; empty when the sector has none. The post-SCF fon_relax of sector s and the
    /// gradient deck's relax variables are both built over it.
    std::vector<reks::studio::Cassette> si_pools_;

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

    /// Catalog (shelf) sector -> run sector ordinal, -1 when a catalog sector is not
    /// part of this run. Built once at init.
    std::vector<int> blob_to_run_sector_;

    /// Run sector ordinal s -> catalog (shelf) sector index (the inverse of
    /// blob_to_run_sector_ over declared sectors). Size = number of declared run sectors.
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

    /// Catalog view bound to run sector s's catalog manifold: sector-local config
    /// indices and names resolve within that sector's block, and n_generations()
    /// reflects it. Cheap value copy (the shelf is shared by pointer).
    [[nodiscard]] reks::studio::Catalog catalog_sector_view(int s) const {
        reks::studio::Catalog c = catalog_;
        c.bind(run_to_blob_[s]);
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
        reks::xc::ResponseColumn resp;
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
        std::vector<reks::studio::grad::NacOrder> nac_orders;
        [[nodiscard]] bool any_properties() const {
            for (const auto& r : prop_orders)
                if (!r.empty()) return true;
            return false;
        }
        [[nodiscard]] bool any_nac() const {
            for (const auto& o : nac_orders)
                if (!o.empty()) return true;
            return false;
        }
        [[nodiscard]] bool any() const {
            if (any_nac() || any_properties()) return true;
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
            if (e < nac_orders.size())
                for (const auto& p : nac_orders[e].pairs) top = std::max({top, p[0], p[1]});
            return top + 1;
        }
    };
    [[nodiscard]] ResponseRequest parse_response_request() const;

    /// The followed SI state (cassette, root) of SI_REKS_GRAD / SI_REKS_NAC, the
    /// state make_grad_deck follows; {-1, -1} = the SA ensemble.
    [[nodiscard]] std::array<int, 2> followed_state() const {
        const ResponseRequest req = parse_response_request();
        return reks::studio::grad::followed_state(req.grad_orders, req.nac_orders);
    }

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

    /// Spin-polarized XC of the microstates over rv_potential_'s grid and point workers,
    /// with the f_xc memo of the response run.
    std::unique_ptr<reks::xc::MicrostateXC> ms_xc_;

    /// (A|B)^-1/2 of the SCF's DF fitting (MemDFJK's factor over its auxiliary basis and
    /// fitting condition), kept for the SI gradient's DF engine when it follows; null
    /// otherwise.
    SharedMatrix df_metric_half_inverse_;

    /// RKS XC for the closed-shell SCF density Da_ (Db_ aliases Da_).
    std::shared_ptr<psi::RV> rv_potential_;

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
    /// [reks_fon_lower_[g], 2 - fon_bound_margin_]; < 0 disables. Set from REKS_<G>_FON options,
    /// each defaulting to -1.
    std::array<double, reks::studio::kMaxGen> reks_fon_lower_{};
    /// SCF FON box [floor_g or margin, 2 - margin], margin = REKS_FON_MICRO_BOUND_MARGIN; shared by the
    /// FON micro-solver, the TRAH step and the READ-FON restore.
    double fon_bound_margin_ = 1e-8;


    reks::ConvergenceTrace trace_;

    /// Adaptive level-shift + MOM-style reorder applied around the F_MO diagonalization.
    reks::OrbitalGuard orbital_guard_;

    /// TRAH combined solver (joint orbital+FON) toggle.
    bool use_trah_ = false;
    /// True only while GVB-DIIS has not activated; use_trah_ itself never resets after a
    /// TRAH warmup hands off.
    bool trah_live() const;
    /// TRAH joint kappa+FON step driver; exists from init whenever use_trah_.
    std::unique_ptr<reks::TrahDriver> trah_;

    double trah_gorb_norm_ = 0.0;              ///< ||g_orb||_F at the current Fock
    double trah_gfon_norm_ = 0.0;              ///< reks::kkt_fon_gradient_norm at the current Fock

    /// Fixed base-sector ordinal of the SA cassette; the default sector for calls
    /// that take no explicit run-sector argument.
    int sa_sector() const { return sa_cassette_.sector(); }
    /// SA-context FON snapshot (reel_.fon_state[sa_sector()]).
    const reks::studio::FONSnapshot& sa_fons() const { return reel_.fon_state[sa_sector()]; }
    reks::studio::FONSnapshot&       sa_fons()       { return reel_.fon_state[sa_sector()]; }

    /// GVB-DIIS (Muller, R. P. et al. J. Chem. Phys. 1994, 100, 1226).
    bool use_gvb_diis_ = false;                ///< Use GVB-DIIS convergence accelerator
    /// GVB-DIIS driver; exists from init whenever use_gvb_diis_.
    std::unique_ptr<reks::GvbDiisDriver> gvb_;
    bool use_plain_ = false;                   ///< No accelerator: plain F_reks diag + FON Newton
    SharedMatrix F_gen_;                       ///< Cached generalized Fock for reuse within the iter
    /// FON Newton relaxation of the SCF iterations outside TRAH; exists from init.
    std::unique_ptr<reks::FonStep> fon_step_;

    /// FON micro-solver settings (REKS_FON_MICRO_*), shared by fon_step_ and the response.
    reks::MicroSolverConfig fon_micro_cfg_;

    /// Frobenius orbital gradient -> rms per matrix element (D_CONVERGENCE units).
    double gorb_rms(double gorb_fro) const { return gorb_fro / nmopi_[0]; }

    /// Analysis methods with a printed table (references_block cites them).
    mutable std::array<bool, reks::properties::kPrintedAnalysisCount> printed_analysis_{};
    void mark_printed(reks::properties::PrintedAnalysis a) const { printed_analysis_[a] = true; }

    /// Per-run convergence quality: wfn variables + the [QUALITY] trace line.
    void report_convergence_quality();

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

    /// Ca_(active) <- Ca_(active) V of same_role_canonicalizer(); active eps <- Fock diagonal
    /// c_a^T Fa c_a. No-op when the canonicalizer is null.
    void canonicalize_same_role_frame();

    /// Whether the SCF Fock build also forms the GVB-DIIS curvature inputs: the pair
    /// ERIs of the gamma correction (reel_.slot_diag / pair_k) and the T / R_k
    /// diagonals of the Newton denominators over all nmo MOs (reel_.curv_diag).
    bool want_curvature_diagonals() const { return use_gvb_diis_; }

    /// Const snapshot of the SCF state read by the reks::report printers.
    reks::report::ReportFrame report_frame() const;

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

    /// report::print_memory_footprint over the reel, the wavefunction / HF matrices and jk_.
    void print_memory_footprint(const std::string& tag) const;

    /// E_-D: the transient "-D Energy" input while it is set (energies_["-D"] keeps it),
    /// energies_["-D"] after scf_print_energies has removed it.
    double dispersion_energy();

    /// Compute microstate energies E_L
    void compute_sa_energies();

    /// Compute the per-microstate weighting factors C_L.
    void compute_weighting_factors();

    /// Build each SI cassette's Hamiltonian from the converged SCF orbitals into
    /// si_results_. No-op if already run (si_computed_).
    void compute_si();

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

    /// EKT of the SA-REKS ensemble (REKS_EKT without an SI gradient deck): the
    /// Z = 0 limit of the SI-state pair, W = sym(generalized Fock), D = 2 f^SA.
    void publish_ensemble_ekt();

    void setup_potential() override;  ///< RV potential and the microstate XC on its grid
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
    void form_V() override;           ///< RV XC of the closed-shell density Da_
    void form_F() override;
    void form_initial_F() override;  ///< SAD iteration: H + G of the SAD density; otherwise form_F()
    SharedMatrix form_FDSmSDF(SharedMatrix Fso, SharedMatrix Dso) override;  ///< rms = TRAH / GVB-DIIS gate rms
    void form_C(double shift = 0.0) override;
    double compute_E() override;
    void finalize() override;         ///< Releases workspaces; the microstate XC too unless the SI gradient follows
    void print_orbitals() override;   ///< 3-section print: Core / Active (with FON) / Virtual

    /// (ij|kl) MO ERI tiles for the canonical pairs (k<=l) in rank1_pairs.
    /// Precondition: rank1_pairs canonical and strictly sorted.
    /// stage_bucket records the JK call under key "jk_compute_active_eri".
    [[nodiscard]] reks::ActiveEriTiles compute_active_mo_eri(
        const std::vector<int>& active_mo_indices,
        const std::vector<std::pair<int,int>>& rank1_pairs,
        reks::StageBucket* stage_bucket);

    /// XC-kernel block of the act-act orbital Hessian, n_rot x n_rot row-major over the
    /// canonical rotation pairs (i<j), grid-direct through the SA microstate response
    /// sweep (reks::xc::MicrostateXC::compute_response): the trial density of rotation
    /// (p,q) in microstate L, spin s is C_L (n^s_q - n^s_p)(phi_p phi_q + phi_q phi_p), the
    /// kernel response rows of every rotation are antisymmetrized over (i,j) and
    ///   H_xc[(ij),(pq)] = -2 (R^{(pq)}_ij - R^{(pq)}_ji),  R = sum_{L,s} n^s_{L,i} (C^T f_xc[rho_L] rho_trial C)_ij,
    /// the same second-derivative structure as the Coulomb part of A2e. Empty when the
    /// functional carries no XC. stage_bucket records the sweep under "xc_hessian_aa".
    [[nodiscard]] std::vector<double> compute_active_xc_hessian(reks::StageBucket* stage_bucket);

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
    /// generation gen). put mutates the live snapshot without re-running SCF.
    [[nodiscard]] std::vector<double> get_fon_vector(int s, int gen) const {
        return reks::fon_vector(reel_, sa_cassette_, s, gen);
    }
    void put_fon_vector(int s, int gen, const std::vector<double>& fons) {
        reks::set_fon_vector(reel_, sa_cassette_, s, gen, fons);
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

    /// The energy-phase microstate XC (grid, point workers, f_xc memo), kept through the
    /// SI gradient sweep when a response was run; null otherwise.
    [[nodiscard]] reks::xc::MicrostateXC* microstate_xc() const { return ms_xc_.get(); }

    /// Hands the SCF's DF (A|B)^-1/2 to the gradient phase (null when the energy phase
    /// did not fit with MemDFJK or no SI gradient follows); the wavefunction drops it.
    [[nodiscard]] SharedMatrix take_df_metric_half_inverse() { return std::move(df_metric_half_inverse_); }

    /// Releases the microstate XC with its f_xc memo: at the end of the energy phase
    /// when no gradient sweep follows, else right after that sweep.
    void release_microstate_xc() { ms_xc_.reset(); }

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
    [[nodiscard]] bool convergence_held() const override;

    /// Marks the GVB-DIIS state for re-arming at the next form_F.
    void fock_definition_changed() override;
};

}  // namespace scf
}  // namespace psi

#endif  // REKS_H
