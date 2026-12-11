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
#include "psi4/libreks/reks_heff.h"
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
#include "psi4/libreks/reks_env_response.h"
#include "psi4/libreks/reks_naturals.h"
#include "psi4/libreks/reks_population.h"
#include "psi4/libreks/reks_properties.h"
#include "psi4/libreks/reks_report.h"
#include "psi4/libreks/reks_report_level.h"
#include "psi4/libreks/reks_fon_relax.h"
#include "psi4/libreks/reks_grad_arch.h"
#include "psi4/libreks/reks_stage.h"
#include "psi4/libreks/reks_xc.h"
#include "psi4/libfock/v.h"
#include <algorithm>
#include <vector>
#include <memory>
#include <optional>
#include <utility>
#include <array>
#include <chrono>
#include <functional>
#include <map>
#include <string>
#include <tuple>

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

    /// The lowest root of the first typed SI cassette, si_print_order_[0].
    [[nodiscard]] reks::report::EnergyReference si_energy_reference() const;

    /// SI_REKS_PRINT_STATES: states per cassette the per-state and pair tables print (0 = all).
    int si_print_states_ = 5;

    /// SI_REKS_ANALYSIS: the state-property blocks computed, printed and stored.
    reks::analysis::Request si_analysis_ = reks::analysis::default_tasks();

    /// REKS_MOLDEN_FOR: the Molden file families written under MOLDEN_WRITE.
    reks::analysis::MoldenRequest molden_for_{};
    /// Molden files are written: MOLDEN_WRITE when given, else REKS_MOLDEN_FOR given.
    bool molden_write_ = false;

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

    /// 2S of the spin manifold a cassette lives in.
    [[nodiscard]] int cassette_spin2(const reks::studio::Cassette& c) const { return spin2_of_sector(c.sector()); }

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

    /// Da_ = (D^a + D^b) / 2 of the aufbau determinant over the columns of Ca_.
    /// Requires reel_.D_core current for the same Ca_.
    void form_Da_from_core();

    /// D = half the SA-ensemble density on the orbitals C: core at 1, active i at
    /// (1/2) sum_L C_L (n^a_{L,i} + n^b_{L,i}) of the current C_L.
    void sa_half_density(const SharedMatrix& C, const SharedMatrix& D) const;

    /// Da_ (= Db_) = sa_half_density on Ca_.
    void form_sa_densities();

    /// Total SA density D = sum_L C_L D_L on the orbitals C, a new matrix.
    SharedMatrix sa_density(const SharedMatrix& C) const;

    /// Occupations of the window [core | active] of the current C_L times scale: scale for a core
    /// orbital, scale times the per-spin ensemble occupation for an active one.
    std::vector<double> window_occupations(double scale) const;
    /// Active block of the SA polarizer, diag(f_i) of window_occupations(2), row-major n_active x n_active.
    std::vector<double> sa_polarizer_block() const;

    /// One-electron Hamiltonian of the microstate Focks and energies: H_ + V[D] of the
    /// environment terms at the SA density of the last frame; H_ without terms and before
    /// the first frame.
    const SharedMatrix& h_eff() const { return H_env_ ? H_env_ : H_; }

    /// Environment terms at the polarizer density D:
    /// H_env_ = H_ + sum_t V_t[D], E_env_const_ = sum_t U_t[D] - tr(D sum_t V_t[D]).
    void build_environment(const SharedMatrix& D);

    /// E_nuc + E_-D + E_env_const_: the part of a microstate energy common to all microstates.
    double microstate_energy_constant();

    /// H_ + V[D] of the last frame; empty without environment terms.
    SharedMatrix H_env_;
    /// U[D] - tr(D V[D]) of the last frame.
    double E_env_const_ = 0.0;
    /// tr(D V[D]) of the last frame and (name, U_t[D]) of each term of that frame.
    double env_tr_DV_ = 0.0;
    std::vector<std::pair<std::string, double>> env_energies_;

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

    /// Parameter delta of the FON interpolant f(x) (REKS_FON_INTERP_DELTA).
    double fon_interp_delta_ = 0.0;

    /// REKS_REPORT_LEVEL of this wavefunction.
    int report_level_ = 2;

    /// Per-cassette SI diagonalization result, indexed like si_cassettes_.
    std::vector<reks::SIResult> si_results_;
    /// Per-cassette H_eff result of the Spectral source (SI_REKS_DH_SOURCE), indexed like si_cassettes_; a
    /// Scalar cassette holds an empty one (spectral false).
    std::vector<reks::heff::HeffResult> heff_results_;

    /// SI response deck, built at the end of compute_si() when SI_REKS_GRAD
    /// orders targets, SI_REKS_NAC orders pairs or SI_REKS_PROPERTY_FOR names
    /// states; a self-contained record (eigenvector copies).
    reks::studio::grad::GradDeck grad_deck_;
    bool grad_deck_built_ = false;

    /// The SI state polarizing the environment terms (SI_REKS_ENV_STATE): its canonical SI
    /// cassette, the root as given in the input, and the energy index of the followed state at
    /// the current step; cassette -1 = the SA polarizer.
    struct EnvPolarizer {
        int cassette = -1;
        int input_root = -1;
        int root = -1;
    };
    EnvPolarizer env_pol_;
    /// Frozen polarizer of the SI-state mode: the density rho_P the potentials of the last
    /// environment pass were built from, on the record orbitals. Unused by the SA polarizer.
    reks::EnvPolarizerDensity env_state_density_;

    /// Macro-iteration of the SI-state polarizer: an SCF pass in the frozen V[D_pol], then one
    /// env_state_step (SI of P's cassette, rho_P, outer DIIS, new D_pol).
    struct EnvStateLoop {
        int steps = 0;                ///< env_state_step calls that ran the SI of P
        int passes = 1;               ///< SCF passes run (the first one before any step)
        int iter_mark = 0;            ///< iteration_ at the end of the previous pass
        bool current = false;         ///< P's sector FONs and P's SI result are those of the state of record
        bool labels_changed = false;  ///< configurations relabelled during the pass
        bool hot = false;             ///< c_P holds the transported SI vector of P (hot start, first step)
        bool hot_density = false;     ///< rho_P holds the transported polarizer, no c_P (hot start, first step)
        std::string start_rule;       ///< how P is selected at the first step, printed with that step
        double e_conv = 0.0;          ///< inner E threshold of the running pass
        double d_conv = 0.0;          ///< inner D threshold of the running pass
        double E_P = 0.0;             ///< E_P of the last step
        double residual = 0.0;        ///< outer residual max|rho_P - D_pol| of the last step
        int rows = 0;                 ///< Davidson path: roots of P's cassette, P + its cluster + the root above
        double si_tol = 0.0;          ///< Davidson path: residual tolerance floor of the running step
        std::vector<double> guess;    ///< Davidson path: the computed SI vectors of P's cassette, last solve
        std::vector<double> c_P;      ///< S-normalized SI vector of P of the last step
        reks::FactoredDensity rho_P;  ///< rho_P of the last step (hot start: the transported one)
        std::shared_ptr<reks::PolarizerDiis> diis;
        reks::SIResult si;              ///< P's cassette of the last step
        reks::fon_relax::Result relax;  ///< P's sector FONs of the last step
    };
    EnvStateLoop env_loop_;

    /// Polarizer data of a saved SI-state run (guess_env_state): G_P on the guess orbitals' active
    /// window, c_P over the configurations K of its cassette, and the identity of that polarizer.
    struct EnvHotStart {
        std::vector<double> G;        ///< n_active x n_active, row-major; empty = not transported
        bool G_first = true;          ///< G is also the first polarizer (else D_SA, G for the selection only)
        std::vector<double> c;        ///< c_P; empty = not transported
        std::vector<int> K;           ///< global configuration ids of c
        double catalog_id = -1.0;     ///< env_state_catalog_id() of the saved run
        int spin2 = -1;
        int cassette = -1;
        int input_root = -1;
        int root = -1;                ///< energy index of P at the end of the saved run
    };
    EnvHotStart env_hot_;

    /// Identity of the bound catalog as a double: FNV-1a of its file stem, low 52 bits.
    [[nodiscard]] double env_state_catalog_id() const;
    /// First frame of an SI-state run: the frozen polarizer of the first pass. With transported data of
    /// the same catalog, cassette (configurations), 2S and input root: rho_P,old = 2 D_core + C_act G_P
    /// C_act^T on the guess orbitals is the first polarizer (D_SA when G_first is false), and P is followed
    /// at the first step from c_P by overlap, or without c_P by density, min |rho_J - rho_P,old|. No
    /// transported data or a changed request (catalog, cassette, 2S, input root): D_SA, P by energy index.
    /// Returns the active block of the first polarizer and whether it is diagonal (D_SA).
    std::pair<std::vector<double>, bool> env_state_first_polarizer();
    /// Publishes the polarizer of record: "REKS ENV STATE ACTIVE DENSITY" (G_P on the active orbitals of
    /// Ca_), "REKS ENV STATE VECTOR" (row 0 c_P, row 1 the global configuration ids), "REKS ENV STATE
    /// META" [catalog id, 2S, cassette, n_SI, input root, energy index], and the input root and the
    /// energy index as scalars.
    void publish_env_state();
    /// Scalars "REKS ENV STATE INPUT ROOT" and "REKS ENV STATE ROOT" (energy index of the followed state).
    void publish_env_state_roots();

    /// Inner E threshold of the running SCF pass: E_CONVERGENCE, or that of an SI-state pass after
    /// the first.
    [[nodiscard]] double inner_e_convergence() const;

    /// si_pools_[s]: the SI pool of run sector s, its one SI cassette or the union of its cassettes.
    void build_si_pools();

    /// active_eri_pool_ over the SI coupling pairs and, at report level 4 after an SA run with two or
    /// more active orbitals, every off-diagonal active pair.
    void build_active_eri_pool();

    /// SI_REKS_ENV_STATE -> env_pol_ (cassette, input root = current root). Refuses a request
    /// without SI cassettes, more lists than SI cassettes, more than one root in total, a
    /// negative root, a root at or above the configuration count of its cassette, and a
    /// polarizing state with SI_REKS_DH.
    void parse_env_state();

    /// The gradient catalog of this REKS variant exists for the spin manifold of the SA run
    /// sector.
    [[nodiscard]] bool si_grad_catalog_available() const;

   public:
    /// What a nuclear-sweep target is; the electronic contraction is the same
    /// for every kind, the kind decides the nuclear/dispersion terms, the
    /// symmetrization, the scale and the published name.
    enum class SweepKind {
        State,        ///< SI state gradient (deck target)
        Nac,          ///< SI coupling: target is h_IJ = (E_J - E_I) d_IJ, scale = 1 / (E_J - E_I)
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
        int I = -1;                    ///< Nac
        int J = -1;
        bool followed = false;         ///< the returned gradient (State / SA)
        double E = 0.0;                ///< report only
        double scale = 1.0;            ///< Nac: 1 / (E_J - E_I)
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
        /// Nac only: (E_J - E_I) times the antisymmetric transition density, contracted
        /// with the ket half-derivative overlap <mu|nabla nu>.
        SharedMatrix W_anti_ao;
        /// XC energy term of channel (C), sum_L C_eff[L] dE_xc[rho_L]/dR, from the pattern
        /// sweep's energy gradients over the target's coefficient record (null without XC):
        /// xc_gradient without the partition-weight term, xc_integrand that term's integrand
        /// over the grid points (reks::xc::PatternGradient).
        SharedMatrix xc_gradient;
        std::vector<double> xc_integrand;
    };

    /// The polarizer density the environment terms are evaluated at: the SA density
    /// D = sum_L C_L D_L on the Fock-snapshot orbitals (SA polarizer), or the frozen rho_P
    /// (SI-state polarizer).
    [[nodiscard]] SharedMatrix environment_density() const;

    /// One polarizer walk over the SI pair rows of `cassette` for its root `root` (S-normalized
    /// eigenvector of the finished SI; pair slots kept): the one-electron response density
    /// rho = dE_root/dh = 2 D_core + C_act G C_act^T on the Fock-snapshot orbitals.
    /// Returns (G, G_b50, rho): G n_active x n_active, G_b50 the part of G carried by the B50
    /// damping law, rho in the AO basis.
    [[nodiscard]] std::tuple<SharedMatrix, SharedMatrix, SharedMatrix> polarizer_walk_density(int cassette,
                                                                                            int root) const;

    /// Diagnostic: the active block of the relax fold the response adds to the pattern of the state
    /// target (cassette, root), W_fold = sum_r y1[r] dC^{K_prim(r)}_L/dn_r over global L:
    ///   G_fold = diag(sum_L W_fold[L] (n^a_{L,i} + n^b_{L,i})) - (sum_L W_fold[L]) diag(f),
    /// n_active x n_active; zero without relax variables. Needs a response run with that target.
    [[nodiscard]] SharedMatrix relax_fold_density(int cassette, int root) const;

    /// Diagnostic: the final form of the polarizer walk (reks::si::PolarizerTables) over the SI pair rows of
    /// `cassette` for the vector c (None: the root's S-normalized eigenvector), the FON variables = every DOF
    /// (gen, g, comp) the cassette's configurations read, the snapshot displaced along variable `var` by h
    /// (n_comp += h, n_{width-1} -= h; var < 0: none). Keys: Q (n x n_b), dQ (n_var x n_b), Rd (n x Na),
    /// X (n_b x n_b), Dr (n x Na), g, g_b50 (1 x n_b), inv_S, e_cfg (1 x n), vars (n_var x 5: gen, g, comp,
    /// n_comp, n_{width-1} at the walk's snapshot), C_act (nso x Na, the active orbitals of the span).
    /// With B50 live the damped couplings need the active ERIs, built from the kept JK (SAVE_JK true).
    [[nodiscard]] std::map<std::string, SharedMatrix> polarizer_tables(int cassette, int root, SharedVector c, int var,
                                                                       double h);

    /// Diagnostic: the SI-vector response of root `root` of SI cassette `cassette` (reks::si::polarizer_response)
    /// at the finished run, Q from polarizer_tables, the span kernel M when every environment term has a kernel;
    /// prints the path, the nearest partner gap, the near partners with the capacitance rcond and the complement
    /// solve. Keys: Lambda0 (n x n_b, full response), Lambda0_far (near partners excluded), near (|N| x (2 + n_b):
    /// root, E_J - E_P, Gt_J), H, S (n x n dense), scalars nearest, gap, rcond, n_spectral, n_ghost, complement,
    /// pcg_iterations, pcg_matvecs, pcg_restarts, pcg_residual, pcg_floor, pcg_unconverged, pcg_breakdown,
    /// pcg_deflated, max_projected.
    [[nodiscard]] std::map<std::string, SharedMatrix> polarizer_response(int cassette, int root);

    /// Diagnostic: the SI-state instance of the kernel basis (KernelBasis::span) at the environment frame of the
    /// finished run: M (n_b x n_b), M[a][b] = <E_a, K E_b>, and m (1 x n_b), m[b] = <D_pol, K E_b>.
    [[nodiscard]] std::map<std::string, SharedMatrix> env_span_kernel() const;
    /// Diagnostic: the relaxed one-electron densities (AO) of the finished response's sweep targets, keys
    /// "STATE <cassette> <root>", "NAC <cassette> <I> <J>" (a NAC density is that of the numerator
    /// h_IJ = (E_J - E_I) d_IJ, before the 1 / (E_J - E_I) scale).
    [[nodiscard]] std::map<std::string, SharedMatrix> response_densities() const;

    /// Input check of the environment terms against the ordered REKS paths (no frame evaluated);
    /// each refusal names the terms: an ordered first derivative with a term without gradient;
    /// REKS_USE_TRAH (environment block of the TRAH Hessian, SA polarizer only) or a CP-REKS
    /// response (SI_REKS_PROPERTY_FOR, or an ordered first derivative with SI_REKS_GRAD or
    /// SI_REKS_NAC targets, or with an SI polarizer) with a term without kernel. With an SI
    /// polarizer also: no environment term, REKS_GEMINAL_DELOC, and an ordered first derivative
    /// without a gradient catalog (the SA-REKS gradient is no state's gradient there).
    void check_environment() const;

    /// SI_REKS_DH input error at catalog load: a catalog without the dressing record.
    void check_dress_request() const;
    /// SI_REKS_DH value.
    bool si_dress_ = false;
    /// SI_REKS_DH with some SI cassette of the Scalar source: E0 = E_PPS is needed.
    [[nodiscard]] bool scalar_dress() const;
    /// The Spectral H_eff result of SI cassette k, or null when its source is Scalar.
    [[nodiscard]] const reks::heff::HeffResult* heff_of(size_t k) const {
        return k < heff_results_.size() && heff_results_[k].spectral ? &heff_results_[k] : nullptr;
    }
    /// Global config index of the PPS configuration of pairing scheme `scheme` in the SA cassette, -1 when none.
    [[nodiscard]] int sa_pps_config(int scheme) const;
    /// sa_pps_config(0), whose energy is the E0 of the dressing (Q space built on the scheme-0 geminals); an SA
    /// ensemble without it is an input error.
    [[nodiscard]] int dress_pps_config() const;
    /// E0 of the dressing: E_PPS = sum_L w_L(PPS) E_L, w_L the microstate weights of the PPS configuration at the
    /// FON snapshot of the SA sector (not the determinant amplitudes C[K, d] of the dressing).
    [[nodiscard]] double dress_e0() const { return get_config_energy(dress_pps_config(), sa_sector()); }
    /// The H_eff-correction data of the current SI phase (SI_REKS_DH), built before the SI cassettes are solved.
    reks::heff::Phase heff_phase_;

    /// True when SI_REKS_ENV_STATE names an SI state: every environment term is polarized by
    /// that state's density instead of the SA density.
    [[nodiscard]] bool env_state_mode() const { return env_pol_.cassette >= 0; }

    /// The SA-REKS solution as the response of the environment terms reads it: the terms, the
    /// polarizer (environment_density() and its active block: diag(f) of the SA polarizer, G_P of
    /// the SI-state polarizer), the occupied window of the Fock-snapshot orbitals and the SA trial
    /// window (occupations f_u, scaled window) (EnvFrame::df left empty).
    [[nodiscard]] reks::EnvFrame environment_frame() const;

    /// True once compute_si() has built a deck with gradient or NAC targets.
    [[nodiscard]] bool has_si_gradient_deck() const {
        return grad_deck_built_ && grad_deck_.has_gradient();
    }

    /// True when the input asks for an analytic SI gradient, a nonadiabatic
    /// coupling or relaxed properties, or orders a first derivative with an SI
    /// polarizer (its gradient). A necessary condition for the deck, readable
    /// before the deck is built.
    [[nodiscard]] bool si_response_requested() const;

    /// SI_REKS_GRAD roots, SI_REKS_PROPERTY_FOR states (labels resolved against each
    /// cassette's spin) and SI_REKS_NAC pairs, one list per SI cassette, indexed by the
    /// canonical cassette index; the option element t (typed order) lands on cassette
    /// order[t] = si_print_order_[t]. polarizer = (cassette, current root) of the SI
    /// polarizer, {-1, -1} for the SA polarizer; under DERTYPE FIRST its root is in
    /// grad_orders of its cassette.
    struct ResponseRequest {
        std::vector<std::vector<int>> grad_orders;
        std::vector<std::vector<int>> prop_orders;
        std::vector<reks::studio::grad::NacOrder> nac_orders;
        std::vector<int> order;
        std::array<int, 2> polarizer{-1, -1};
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
        /// property or NAC pair; the polarizer root + 1, the root above it), -1 when a
        /// list orders every root, 0 when none.
        [[nodiscard]] int rows(size_t e) const {
            int top = static_cast<int>(e) == polarizer[0] ? polarizer[1] + 1 : -1;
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

    /// The followed SI state (cassette, root): the SI polarizer of SI_REKS_ENV_STATE, else
    /// that of SI_REKS_GRAD / SI_REKS_NAC; {-1, -1} = the SA ensemble.
    [[nodiscard]] std::array<int, 2> followed_state() const {
        const ResponseRequest req = parse_response_request();
        return reks::studio::grad::followed_state(req.grad_orders, req.nac_orders, req.order,
                                                  req.polarizer);
    }

    /// "State analysis" (SI_REKS_ANALYSIS tasks, SI_REKS_PROPERTY_FOR, REKS_EKT, the property
    /// states) and "Gradient request" subsections of the Setup.
    void print_requests(const ResponseRequest& req) const;

    /// True when the driver ordered a first derivative (global DERTYPE FIRST,
    /// set by the driver). SI_REKS_GRAD alone selects roots and the followed
    /// surface; it does not order the response.
    [[nodiscard]] bool response_ordered() const;

    /// Nuclear-sweep targets of the SI deck: the ordered state targets, then one
    /// coupling column per NAC pair (numerator h_IJ = (E_J - E_I) d_IJ). Throws when no
    /// response was run (no deck, or no derivative ordered).
    const std::vector<SweepTarget>& sweep_targets() const;
    /// Iterations of the Z-vector solve behind sweep_targets(); 0 before it runs.
    int zvector_rounds() const { return zvector_rounds_; }

    /// The SA ensemble as a sweep target (no deck): C_eff = C_L, P = sum_L C_L
    /// (Da_L + Db_L), W = sym(C F_gen C^T) from the generalized Fock.
    SweepTarget build_sa_sweep_target();

    /// Post-SCF stage bucket; null below report level 4.
    reks::StageBucket* stage_bucket() const;
    /// [TIME]/[MEM] summary of the post-SCF stages recorded so far.
    void log_post_scf_summary(const char* phase_label) const;

    /// One macro step of the SI-state polarizer after an SCF pass in the frozen V[D_pol]
    /// (inner_converged: the pass met its thresholds). At the state of record: the SI of P's
    /// cassette (its sector's FONs relaxed from the previous step), P followed by overlap,
    /// rho_P = dE_P/dh by the polarizer walk. Stops when the pass did not converge, or from the
    /// second step on when max|rho_P - D_pol| < D_CONVERGENCE and |dE_P| < E_CONVERGENCE;
    /// otherwise freezes the next D_pol (outer DIIS), rebuilds the environment once and re-arms
    /// the orbital solvers. Returns (continue, inner E threshold, inner D threshold) of the next
    /// pass, below E/D_CONVERGENCE.
    std::tuple<bool, double, double> env_state_step(bool inner_converged);

   protected:

    /// H/S build and eigensolve of SI cassette k at the state of record (diagonalize_si_cassette).
    reks::SIResult solve_si_cassette(size_t k, const ResponseRequest& req);

    /// Eigensolve of SI cassette k for `rows` ordered roots (StateRequest::rows). The SI polarizer's
    /// cassette keeps every root on the direct path; on the Davidson path it asks for
    /// max(rows, env_loop_.rows) roots (rows = -1 kept), keeps the vectors of every computed physical root,
    /// starts from env_loop_.guess and converges to max(SI_REKS_DAVIDSON_R_CONVERGENCE, env_loop_.si_tol).
    reks::SIResult diagonalize_si_cassette(size_t k, reks::SIHamiltonian H, reks::BlockedMatrix S, int rows);

    /// Run the CP-REKS response in one batched solve and publish the relaxed
    /// properties of the property targets. With gradient_follows every deck
    /// target is solved and the gradient/NAC targets are packed as nuclear-sweep
    /// targets (AO); without it only the property targets are solved and
    /// nothing is packed. Needs the deck, the SCF JK and XC engines and the
    /// collocation cache alive.
    std::vector<SweepTarget> build_response_data(bool gradient_follows);

    /// The Z-vector solver's "key = value" header lines: what the solve serves (relaxed
    /// properties, gradients when gradient_follows, NAC), the deck's states and NAC pairs;
    /// empty below reports(2).
    std::string response_header(const reks::studio::grad::GradDeck& deck,
                                bool gradient_follows) const;
    /// Block of the first-order SCF-convergence errors of the deck's state energies (error[t] of
    /// state target t, Eh) and of the gaps of its NAC pairs, in eV; g_rms = |g|_F / nmo.
    std::string target_scf_error_report(const reks::studio::grad::GradDeck& deck, const std::vector<double>& error,
                                        double g_rms) const;

    /// Packed by the response run of a gradient deck, which always carries a
    /// swept target, so empty means "no gradient response was run".
    std::vector<SweepTarget> sweep_targets_;
    int zvector_rounds_ = 0;
    /// Relax multipliers of the state targets of the last response: the relax variables
    /// (s, gen, g, comp), their primary configs, and per target (cassette, root) its y1.
    struct RelaxMultipliers {
        std::vector<std::array<int, 4>> vars;
        std::vector<int> primary;
        std::vector<std::array<int, 2>> targets;
        std::vector<std::vector<double>> y1;
    };
    RelaxMultipliers relax_y1_;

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
    /// True once finalize() has released the SCF iteration state; the SCF hooks then refuse.
    bool scf_released_ = false;
    /// Throws for an SCF hook called after finalize(): the iteration state it reads is released.
    void require_scf_iteration_state(const char* hook) const;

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
    mutable reks::StageBucket post_scf_times_;   ///< post-SCF accumulator
    mutable std::chrono::steady_clock::time_point iter_start_time_;
    mutable std::chrono::steady_clock::time_point scf_start_time_;
    mutable std::chrono::steady_clock::time_point post_scf_start_time_;  ///< post-SCF span anchor
    mutable int last_logged_iter_ = -1;
    /// SCF iteration whose timers form_G opened (iteration 0 included); form_D logs it.
    mutable int opened_iter_ = -1;
    mutable int n_iters_logged_ = 0;
    mutable bool scf_summary_printed_ = false;
    /// Catalog read totals at the start of reks_common_init; reports print the change since.
    reks::studio::CatalogIoTotals catalog_io_init_;

    void log_iter_timings_(int iter, double iter_total_seconds) const;
    void log_scf_summary_() const;
    /// Flush the SCF summary once and open the post-SCF span.
    void begin_post_scf_() const;
    void log_jk_xc_summary_(const char* phase_label,
                            const reks::StageBucket& bucket,
                            double phase_total_seconds) const;

    SharedMatrix                      S_half_;       ///< S^{1/2} (population analysis), built in reks_common_init
    std::vector<int>                  ao2atom_;      ///< AO -> atom center
    std::vector<std::vector<int>>     atom_to_ao_;   ///< inverse map
    int                               n_atoms_ = 0;  ///< molecule_->natom()

    /// Loewdin-population memo keyed on a clone of the active columns of Ca_:
    /// p_A/a_A reused while those columns compare equal, recomputed when Ca_ rotates.
    mutable SharedMatrix                          loewdin_memo_Ca_act_;
    mutable std::vector<std::vector<double>>      loewdin_memo_p_A_;
    mutable std::vector<std::vector<double>>      loewdin_memo_a_A_;

    /// Build S^{1/2}, ao2atom, atom_to_ao.
    void build_population_maps();

    /// Loewdin populations of the active MOs and their pair transition populations,
    /// Ctil = S^{1/2} Ca:
    ///   p_A[i][A] = sum_{mu in A} Ctil_{mu i}^2
    ///   a_A[pair_idx(i,j)][A] = sum_{mu in A} Ctil_{mu i} Ctil_{mu j}  (i < j)
    void compute_loewdin_populations(
        std::vector<std::vector<double>>& p_A,
        std::vector<std::vector<double>>& a_A) const;

    /// Smallest active-MO participation ratio, PR_i = 1 / sum_A p_A(i)^2, over the
    /// populations of compute_loewdin_populations. -1.0 when no active space is set.
    double active_pr_min() const;

    /// Units of the active space from the REKS_GEMINAL_WIDTHS array option (parse_units),
    /// in unit order, the SOMO implicit. Empty = all units 2-orbital electron geminals
    /// (standard REKS).
    reks::studio::UnitSpec reks_units_;

    /// Per-generation FON lower bound, indexed by generation (0=n, 1=m, 2=u, ...).
    /// reks_fon_lower_[g] >= 0 pins active generation-g geminal FONs to
    /// [reks_fon_lower_[g], 2 - fon_bound_margin_]; < 0 disables. Set from REKS_<G>_FON options,
    /// each defaulting to -1.
    std::array<double, reks::studio::kMaxGen> reks_fon_lower_{};
    /// SCF FON box [floor_g or margin, 2 - margin], margin = REKS_FON_MICRO_BOUND_MARGIN; shared by the
    /// FON micro-solver, the TRAH step and the READ-FON restore.
    double fon_bound_margin_ = 1e-8;
    /// SI FON relaxation box [margin, 2 - margin], margin = SI_REKS_FON_BOUND_MARGIN; shared by
    /// fon_relax and the CP-REKS at-bound classification of the relaxed FONs.
    double si_fon_bound_margin_ = 1e-8;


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

    /// Fresh fon_step_, trah_ (use_trah_) and gvb_ (use_gvb_diis_, settings REKS_GVB_* / REKS_DIIS_*).
    void build_orbital_solvers();
    /// State of a fresh start from the orbitals C alone: new orbital solvers, no staged step, no SAD
    /// iteration, no READ FON guess, Ca_ = C, iteration_ = -1. The FON is relaxed from these orbitals.
    void restart_orbital_solvers(const SharedMatrix& C);

    /// Geminal delocalization: converged orbitals, root signs (as reks::capture_root_signs) and SA
    /// energy before the rotation.
    SharedMatrix geminal_deloc_C0_;
    std::vector<std::vector<std::array<double, reks::studio::kMaxGemOrb>>> geminal_deloc_signs0_;
    double geminal_deloc_E0_ = 0.0;

    /// Iteration whose FON step changed a root sign pattern (-1: none).
    int root_sign_change_iter_ = -1;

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

    /// Role of every active slot: role_key[k] = (width, r) of the SCF pair (Cassette::scf_pairs)
    /// holding slot k, r = rank of its SA occupation inside that geminal (0 = highest occupancy); -1 for
    /// a slot outside every SCF pair. Two slots share a role when their keys are equal.
    /// unit, if non-null, receives the SCF-pair index of every slot (-1 outside).
    std::vector<int> active_role_keys(std::vector<int>* unit = nullptr) const;

    /// Same-role inter-geminal rotations over the active i<j packing: 1 for a pair of slots
    /// with equal role keys in two different geminals. Length n_act*(n_act-1)/2, all zero
    /// below two SCF pairs.
    std::vector<char> same_role_aa_frozen() const;

    /// AO Fock of the active occupations occ_k over the active slots k:
    ///   F = h + J[2 D_core + sum_k occ_k D_k] - x K[D_core + sum_k (occ_k/2) D_k]
    /// from the reel J/K cache (no JK build). Null when that cache is absent. occ_k = N_act / n_act
    /// gives the Fock of the uniform active density, invariant under every active-active rotation.
    SharedMatrix build_active_fock(const std::vector<double>& occ) const;

    /// Inside every degenerate set of virtual-class MOs (diagonal of the KS Fock F_g of the guess
    /// determinant, MOs [0, nelectron/2) doubly occupied) that holds an active slot x with partners,
    /// rotates the set to maximal sum_x sum_y K(y, x); y runs over the members of the SCF-pair
    /// geminal holding x on the doubly occupied side. Doublet orbitals stay out of every set.
    /// Re-evaluates the frame when any set rotated.
    void align_degenerate_partners();

    /// Guess kind that triggers align_degenerate_partners() at the first full form_G;
    /// Off = no alignment pending.
    enum class PartnerAlign { Off, Read, Cold };
    PartnerAlign partner_align_ = PartnerAlign::Off;

    /// Active-space rotation V: identity outside the role blocks; inside every role block the
    /// eigenvectors of the active block of build_active_fock(q = N_act / n_act) (a degenerate
    /// eigenspace in its basis closest to the current orbitals), each placed in the slot of
    /// largest overlap, positive diagonal. Null below two open geminals or without the reel J/K
    /// cache. eigs / offdiag_norm, when non-null, receive the role-block eigenvalues and the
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

    /// Const snapshot of the SCF state for reks::report.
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

    /// Copies the live Ca_, epsilon_a_ and reel_.fon_state into the stage buffers.
    void stage_in();
    /// Swaps live state and stage buffers in place and sets staged_.
    void stage_out();
    /// Orbital step of form_C for iteration > 0: ORB-DIIS rotation, or TRAH step and F_MO diag.
    void form_C_step(double shift);

    /// Core/base densities and Da_ of the live Ca_.
    void form_frame_densities();
    /// C_L, the environment terms, form_frame_densities, then the SA microstate Focks and E_L
    /// of the live state.
    void evaluate_frame();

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
    /// Makes C a full S-orthonormal basis on irrep h: S-metric MGS over the loaded cols
    /// 0..n_loaded-1 (dropping linearly dependent ones, survivors compacted to the front
    /// in order), then seeds the remaining cols from X. Returns the surviving loaded count.
    static int complete_orbital_basis(SharedMatrix C, SharedMatrix S, SharedMatrix X,
                                      int n_loaded, int h);
    void form_D() override;           ///< form_frame_densities unless the live state is staged (already evaluated)
    void form_G() override;
    void form_F() override;
    void form_initial_F() override;  ///< SAD iteration: H + G of the SAD density
    /// SCF Dnorm: ||g||_F / nmo, g the orbital gradient of E_SA (Lagrangian asymmetry); no DIIS entry.
    double compute_orbital_gradient(bool save_diis, int max_diis_vectors) override;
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

    /// Makes report_level_ the level every reks::report::reports() call reads.
    void install_report_level() const { reks::report::set_level(report_level_); }

    std::shared_ptr<VBase> V_potential() const override { return rv_potential_; }

    /// 2S of run sector s.
    [[nodiscard]] int spin2_of_sector(int s) const { return catalog_.sector_entry(run_to_blob_[s]).spin2; }

    /// Run sector of spin 2S = two_s; sector 0 when two_s is empty; -1 when the run has no such sector.
    [[nodiscard]] int run_sector_of_2s(std::optional<int> two_s) const {
        if (!two_s) return 0;
        for (int s = 0; s < static_cast<int>(run_to_blob_.size()); ++s)
            if (spin2_of_sector(s) == *two_s) return s;
        return -1;
    }

    /// Generation-0 (n) active-space FON guess of run sector s. Columns = the sector's active
    /// generation-0 FON cells, rows = free occupations; values are clamped into the SCF FON box.
    /// When unset, form_C iter=0 diagonalizes without an active-active freeze.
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

    /// Seed the SI-state polarizer from a saved wavefunction (READ-guess path): G = the active block of the
    /// saved rho_P on the guess orbitals (null: not transported), vec = "REKS ENV STATE VECTOR" (null: not
    /// transported), meta = "REKS ENV STATE META", G_first = G is also the first polarizer. Read at the
    /// first frame of an SI-state run.
    void guess_env_state(SharedMatrix G, SharedMatrix vec, SharedMatrix meta, bool G_first = true);

    /// REKS_GEMINAL_DELOC, after the SCF converged: rotates every intra-geminal orbital pair whose
    /// Loewdin frame lies past the midpoint of its IPR rotation curve (x > 1/2) to the IPR minimum and
    /// restarts the orbital solvers from the rotated orbitals. False when no pair rotated.
    bool geminal_deloc_start();
    /// After the SCF from the rotated orbitals: keeps it when converged with E_SA below the
    /// pre-rotation E_SA by more than E_CONVERGENCE; otherwise restarts the orbital solvers from the
    /// pre-rotation orbitals and returns true (one more SCF rebuilds that solution).
    bool geminal_deloc_finish(bool converged);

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
        return reks::f_interp(fon.n[0] * fon.n[1], fon_interp_delta_);
    }

    /// Get SI Hamiltonian matrix (pre-diagonalization)
    [[nodiscard]] SharedMatrix SI_hamiltonian() const;
    /// Get SI eigenvalues (adiabatic state energies)
    [[nodiscard]] SharedVector SI_energies() const;
    /// Get SI eigenvectors (rows = states)
    [[nodiscard]] SharedMatrix SI_coefficients() const;
    [[nodiscard]] SharedMatrix SI_overlap() const;

    /// FON variable of orbital k of FON cell g in generation gen (0=n, 1=m, 2=u, ...) of
    /// run sector s (the hole occupation h for a hole geminal); 0 if out of range. Cell
    /// g < n_pairs() is geminal slot g of the first family reading it, a later family's
    /// cell lies past n_pairs() (FonFamilies).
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
    /// sector s's FON snapshot at the FON cells of K's family; a config of another sector
    /// reads the snapshot's symbol slots. C_L, config_microstate_writes and the microstate
    /// count are catalog-global.
    [[nodiscard]] double get_config_energy(int K, int s = 0) const {
        if (K < 0 || K >= sa_cassette_.n_configs()) return 0.0;
        if (s < 0 || s >= static_cast<int>(reel_.fon_state.size())) return 0.0;
        std::vector<double> C_K(sa_cassette_.n_catalog_microstates(), 0.0);
        const reks::studio::FONSnapshot& fons = reel_.fon_state[s];
        const reks::studio::FonFamilies& fam = *fons.families;
        if (K >= fam.K0 && K < fam.K0 + static_cast<int>(fam.family_of.size()))
            sa_cassette_.compute_C_L(K, fons, C_K);
        else
            sa_cassette_.compute_C_L(K, reks::studio::FONSnapshot{fons.layers, nullptr}, C_K);
        double E = 0.0;
        for (int L : sa_cassette_.config_microstate_writes(K))
            E += C_K[L] * reel_.E_L[L];
        return E;
    }

    /// Public per-sector FON vector accessors: the free occupations of the SA FON cells of
    /// run sector s, generation gen (sector_fon_dofs order). put mutates the live snapshot
    /// without re-running SCF.
    [[nodiscard]] std::vector<double> get_fon_vector(int s, int gen) const {
        return reks::fon_vector(reel_, sa_cassette_, s, gen);
    }
    void put_fon_vector(int s, int gen, const std::vector<double>& fons) {
        reks::set_fon_vector(reel_, sa_cassette_, s, gen, fons);
    }

    /// Total geminal slots in the catalog (generation-independent).
    [[nodiscard]] int n_pairs() const { return sa_cassette_.n_geminals(); }

    /// Pairing scheme of geminal slot g, -1 when g is out of range.
    [[nodiscard]] int get_n_scheme(int g) const {
        return (g >= 0 && g < sa_cassette_.n_geminals())
            ? sa_cassette_.geminal_templates()[g].scheme : -1;
    }

    /// Total configuration count (variant-global codegen constant).
    [[nodiscard]] int n_configs() const { return sa_cassette_.n_configs(); }

    /// Number of Lagrangian elements (variant-global).
    [[nodiscard]] int n_lagrangians() const {
        return static_cast<int>(sa_cassette_.lagrangian_pairs().size());
    }

    /// Number of doubly-occupied core orbitals (MOs below the active space).
    [[nodiscard]] int get_Ncore() const { return Ncore_; }

    [[nodiscard]] int n_active_orbitals() const {
        return sa_cassette_.n_active_orbitals();
    }

    /// MO indices of active orbitals (length n_active_orbitals).
    [[nodiscard]] std::vector<int> get_active_mo_indices() const {
        return active_mo_indices_;
    }

    /// Active columns (0-based in the active window) of each unit of the SCF pairing scheme:
    /// its geminals in template order, then its doublet (Cassette::scf_units).
    [[nodiscard]] std::vector<std::vector<int>> active_units() const {
        std::vector<std::vector<int>> units;
        for (const auto& u : sa_cassette_.scf_units()) units.emplace_back(u.begin(), u.end());
        return units;
    }

    /// Active accelerators of this SCF iteration, in {"CFM-GVB-DIIS","ORB-GVB-DIIS","TRAH","PLAIN"};
    /// empty at iter<=0.
    [[nodiscard]] std::vector<std::string> iteration_labels() const override;

    /// REKS occupations are the FONs of the SA ensemble; the Aufbau occupation is bookkeeping only.
    [[nodiscard]] bool aufbau_occupation_reported() const override { return false; }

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
    /// REKS_MOLDEN_FOR: (file kind token "no" / "nto" / "ndo" / "dyson", option name, summary
    /// label, options its data need) of each selected Molden family, in MoldenKind order.
    [[nodiscard]] std::vector<std::array<std::string, 4>> molden_kinds() const;
    [[nodiscard]] bool molden_write() const { return molden_write_; }
    /// Gradient-tract print verbosity, 0=silent, 1=flow/energies, 2=matrices, 3=all,
    /// read off REKS_REPORT_LEVEL: level 2 is the plain run report and the silent
    /// baseline here, and every level above it opens one more tier.
    [[nodiscard]] int reks_debug() const {
        const int extra = report_level_ - 2;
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
