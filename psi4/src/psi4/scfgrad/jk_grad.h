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

#ifndef JK_GRAD_H
#define JK_GRAD_H

#include "psi4/libmints/typedefs.h"
#include <map>
#include <memory>
#include <vector>
#include <string>

namespace psi {

class BasisSet;
class PSIO;
class TwoBodyAOInt;
class MintsHelper;

namespace scfgrad {

/// One output slot of a density set with its J and K weights.
struct JKGradSlotWeight {
    int slot;
    double wJ;
    double wK;
};

/// One weighted density set of the integral-direct engine's expanded
/// representation: the engine accumulates
///   wJ * dJ[D]/dx  and  wK * dK[D]/dx
/// into every listed slot with that slot's weights, all sets in a single
/// derivative-integral sweep. Weights may be negative; every contraction is
/// linear in the accumulated tensors. The wK gradient (LRC) reuses wK.
struct JKGradDensitySet {
    SharedMatrix Da;
    SharedMatrix Db;
    SharedMatrix Dt;
    std::vector<JKGradSlotWeight> slots;
};

/// One bilinear (cross) density set of the expanded representation: the
/// engine accumulates into its slot
///   wJ * dJx(D1, D2)/dx + wK * dKx(D1, D2)/dx
/// defined as the polarization of the quadratic path,
///   cross(D1, D2) == quad(D1 + D2) - quad(D1) - quad(D2),
/// with D1 placed on the K-paired spin of the source set D2. J pairs D1 with
/// the source total density D2t; K pairs it with the same-spin source
/// density D2s (null for a J-only set, wK == 0). Cross sets have no wK (LRC)
/// path.
struct JKGradCrossSet {
    SharedMatrix D1;
    SharedMatrix D2s;
    SharedMatrix D2t;
    double wJ;
    double wK;
    int slot;
};

/// One active tile of the expanded representation: the J-only cross-Coulomb
/// bilinears
///   sum_{(p,q),(r,s)} W[(p,q)][(r,s)] dJx(E_pq, E_rs)/dx,
///   E_xy = C_act E^{xy} C_act^T,  E^{xy} = 0.5 (e_x e_y^T + e_y e_x^T)
/// over the active orbitals C_act (nso x Na), W the Na^2 x Na^2 weight tensor
/// (row-major pair indices over the columns of C_act), accumulated into its
/// slot's Coulomb gradient; the direct engine expands each nonzero W entry
/// into a J-only cross set of AO pair densities.
struct JKGradActiveTile {
    SharedMatrix C_act;
    SharedMatrix W;
    int slot;
};

/// The REKS gradient payload: one occupied window C_win = Ca[:, 0:n_p]
/// (n_p = Ncore + nact, active columns [Ncore, n_p)), the microstate
/// occupations over its active columns, and per output slot the energy
/// weights, the response (CY_t, w_t, carriers) and the active tile. Slot t
/// receives
///   sum_L C_eff[L] (dJ - dK)[D_L]              D_L = C_win diag(n_L) C_win^T per spin
///   + the (D)+(E) bilinears  R^s_L = w[L] (CY N^s_L C_win^T + h.c.) + C_act A^{L,s} C_act^T
///     crossed with the (L, s) densities
///   + the tile's cross-Coulomb pair bilinears W[(p,q)][(r,s)] over the active columns.
/// The same content the XC sweep receives, in JK form and libfock-free.
struct JKGradWindowFamily {
    SharedMatrix C_win;
    int Ncore = 0;
    int nact = 0;
    /// Per microstate L over the nact active columns (0/1).
    std::vector<std::vector<double>> occ_a, occ_b;
    /// Symmetric nact x nact carrier aggregate of one (L, spin), row-major.
    struct Carrier {
        int L;
        int spin;
        std::vector<double> A;
    };
    struct Slot {
        /// Per L (energy weights; J and K).
        std::vector<double> C_eff;
        /// nso x n_p response orbitals, or null.
        SharedMatrix CY;
        /// Per L, Z-block weight (empty with null CY).
        std::vector<double> w;
        std::vector<Carrier> carriers;
        /// nact^2 x nact^2 cross-Coulomb weight tensor over the active columns
        /// of C_win, or null.
        SharedMatrix tile;
    };
    std::vector<Slot> slots;
    /// Exchange fractions of the slot gradients: slot t publishes the one
    /// matrix slot_gradients(t)["JK"] = J^x + k_scale K^x + wk_scale wK^x
    /// (the consumer passes -x_alpha / -x_beta of its functional; each
    /// must be nonzero under do_K / do_wK).
    double k_scale = 0.0;
    double wk_scale = 0.0;
};

/// Base J/K/wK nuclear-gradient engine: the single density set via
/// set_Ca/set_Cb/set_Da/set_Db/set_Dt (slot 0) or a window family, one slot
/// per family entry, formed in one derivative-integral sweep into
/// slot_gradients().
class JKGrad {

protected:
    /// Print flag, defaults to 1
    int print_;
    /// Debug flag, defaults to 0
    int debug_;
    /// Bench flag, defaults to 0
    int bench_;
    /// Memory available, in doubles, defaults to 256 MB (32 M doubles)
    size_t memory_;
    /// Number of OpenMP threads (defaults to 1 in no OpenMP, Process::environment.get_n_threads() otherwise)
    int omp_num_threads_;
    /// Integral cutoff (defaults to 0.0)
    double cutoff_;
    /// Maximum derivative level
    int deriv_;

    std::shared_ptr<BasisSet> primary_;

    SharedMatrix Ca_;
    SharedMatrix Cb_;

    SharedMatrix Da_;
    SharedMatrix Db_;
    SharedMatrix Dt_;

    /// Window family set by set_window_family(); gradient-only.
    std::unique_ptr<JKGradWindowFamily> family_;

    /// Expanded working lists of the integral-direct engine (density sets
    /// tagged by slot, bilinear cross sets, active tiles): the family
    /// expanded per microstate, or the single Da_/Db_/Dt_ set (set_Da/
    /// set_Db/set_Dt) at weight 1 in slot 0.
    std::vector<JKGradDensitySet> dens_;
    std::vector<JKGradCrossSet> cross_;
    std::vector<JKGradActiveTile> tiles_;

    /// Fills the expanded lists and sizes slot_gradients_: one slot per
    /// family entry, else the single Da_/Db_/Dt_ set. Throws when that set
    /// is incomplete.
    void stage_densities();

    /// Slot count staged for this call.
    int n_slots_ = 1;

    /// Per-slot gradient maps: "Coulomb"/"Exchange"/"Exchange,LR" on the
    /// single-density path, the one scaled sum "JK" per window slot;
    /// gradients_ aliases slot 0 after compute_gradient.
    std::vector<std::map<std::string, SharedMatrix>> slot_gradients_;

    bool do_J_;
    bool do_K_;
    bool do_wK_;

    double omega_;

    std::map<std::string, SharedMatrix> gradients_;
    std::map<std::string, SharedMatrix> hessians_;

    void common_init();

public:
    JKGrad(int deriv, std::shared_ptr<BasisSet> primary);
    virtual ~JKGrad();

    /**
    * Static instance constructor, used to get prebuilt DFJK/DirectJK objects
    * using knobs in options.
    * @param options Options reference, with preset parameters
    * @return abstract JK object, tuned in with preset options
    */
    static std::shared_ptr<JKGrad> build_JKGrad(int deriv, std::shared_ptr<MintsHelper> mints);

    void set_Ca(SharedMatrix Ca) { Ca_ = Ca; }
    void set_Cb(SharedMatrix Cb) { Cb_ = Cb; }
    void set_Da(SharedMatrix Da) { Da_ = Da; }
    void set_Db(SharedMatrix Db) { Db_ = Db; }
    void set_Dt(SharedMatrix Dt) { Dt_ = Dt; }

    /**
    * Set the window family of a REKS gradient: compute_gradient then forms
    * slot_gradients(t) for every family slot in one sweep. Validates the
    * dimensions and index ranges. Gradient-only: compute_hessian throws
    * when a family is set.
    */
    void set_window_family(const JKGradWindowFamily& fam);

    /**
     * Cutoff for individual contributions to the J/K matrices,
     * screened by the Schwarz bound on shell-quartet magnitude.
     * @param cutoff ceiling of magnitude of elements to be
     *        ignored if possible
     */
    void set_cutoff(double cutoff) { cutoff_ = cutoff; }
    /**
     * Maximum memory to use, in doubles (for tensor-based methods,
     * integral generation objects typically ignore this)
     * @param memory maximum number of doubles to allocate
     */
    void set_memory(size_t memory) { memory_ = memory; }
    /**
     * Maximum number of OpenMP threads to use. It may be necessary
     * to clamp this to some value smaller than the total number of
     * cores for machines with a high core-to-memory ratio to avoid
     * running out of memory due to integral generation objects
     * @param omp_nthread Maximum number of threads to use in
     *        integral generation objects (BLAS/LAPACK can still
     *        run with their original maximum number)
     */
    void set_omp_num_threads(int omp_nthread) { omp_num_threads_ = omp_nthread; }
    /// Print flag (defaults to 1)
    void set_print(int print) { print_ = print; }
    /// Debug flag (defaults to 0)
    void set_debug(int debug) { debug_ = debug; }
    /// Bench flag (defaults to 0)
    void set_bench(int bench) { bench_ = bench; }
    /**
    * Set to do J tasks
    * @param do_J do J matrices or not,
    *        defaults to true
    */
    void set_do_J(bool do_J) { do_J_ = do_J; }
    /**
    * Set to do K tasks
    * @param do_K do K matrices or not,
    *        defaults to true
    */
    void set_do_K(bool do_K) { do_K_ = do_K; }
    /**
    * Set to do wK tasks
    * @param do_wK do wK matrices or not,
    *        defaults to false
    */
    void set_do_wK(bool do_wK) { do_wK_ = do_wK; }
    /**
    * Set the omega value for wK
    * @param omega range-separation parameter
    */
    void set_omega(double omega) { omega_ = omega; }

    std::map<std::string, SharedMatrix>& gradients() { return gradients_; }
    std::map<std::string, SharedMatrix>& hessians() { return hessians_; }

    /// Per-slot gradients of the last compute_gradient; slot 0 == gradients().
    std::map<std::string, SharedMatrix>& slot_gradients(int slot) { return slot_gradients_.at(slot); }

    virtual void compute_gradient() = 0;
    virtual void compute_hessian() = 0;

    virtual void print_header() const = 0;
};

/// Three-index intermediates of the single-density DF gradient
/// (set_Ca..set_Dt path: one entry per K stream, (A|ij) and (A|w|ij) under
/// LRC) and of the window path (W, Ww, Y_t, Yw_t), each naux x cols row-major,
/// identified by (PSIO unit, name). Each entry is held in core while it fits
/// what is left of the budget, in declaration order, else striped on its PSIO
/// unit; consumers address row blocks through write_rows() / rows() and
/// transform through metric_transform() without seeing the backend.
class DFJKGradStripes;

/// Density-fitted J/K/wK gradient engine. Single-density path (set_Ca..set_Dt,
/// Psi4's RHF/UHF gradient): the occupied-orbital stripes (A|ij) of each
/// spin (DFJKGradStripes) contracted through the fitting metric. Window path
/// (set_window_family): the fitted window tensors W^A_IJ / Y^A_t,IJ over the
/// occupied window and per slot the window factors of the scaled stripe
/// Jmn^A + k_scale Kmn^A (+ wK) and its aux-space density, with no
/// per-microstate three-index work; the integral sweeps and the derivative
/// contractions are shared.
class DFJKGrad : public JKGrad {

protected:
    std::shared_ptr<BasisSet> auxiliary_;
    std::shared_ptr<MintsHelper> mints_;

    std::shared_ptr<PSIO> psio_;

    /// The three-index intermediates of the current call: the (A|ij)-type
    /// stripes of the single-density path, the window tensors of the window path.
    std::unique_ptr<DFJKGradStripes> stripes_;
    /// One window tensor on stripes_: "W" / "Ww" (slot -1) and "Y <t>" / "Yw <t>"
    /// per response slot, plain or erf, each on its own PSIO unit unit_a_ + k
    /// (k = declaration order): psio grows only the last entry of a unit and the
    /// sweep writes the tensors block by block, interleaved. Over the occupied
    /// window C_win (n_p = Ncore + nact columns), naux x n_p^2 row-major per aux
    /// row:
    ///   W^A_IJ = (A|B)^-1 C_win^T (B|mn) C_win,  Y^A_t,IJ = (A|B)^-1 CY_t^T (B|mn) C_win
    /// (raw in build_Amn_terms, fitted in build_AB_inv_terms); Ww / Yw the same
    /// with the erf integrals under do_wK. Entries exist only when some slot has
    /// exchange content (one Y_t/Yw_t per slot with a response); a Coulomb-only
    /// slot needs just the small columns of WindowSmall below.
    struct WindowEntry {
        std::string name;
        size_t unit;
        int slot;
        bool erf;
    };
    std::vector<WindowEntry> window_entries_;
    /// The in-core matrix of a declared window tensor, null when undeclared or
    /// on disk.
    SharedMatrix window_tensor(const std::string& name) const;
    /// Doubles of the small window matrices (win_small_ and the per-slot
    /// Coulomb factors).
    size_t window_small_doubles() const;
    /// Doubles of memory_ held by the intermediates of the current call: the
    /// in-core stripes and, on the window path, the per-slot aux-space
    /// densities with the metric factor and the small matrices.
    size_t held_doubles() const;
    /// Doubles of memory_ left for block buffers.
    size_t block_memory() const;

    /// Number of threads for DF integrals
    int df_ints_num_threads_;
    /// Condition cutoff in fitting metric, defaults to 1.0E-12
    double condition_;
    /// Fitting metric factor (A|B)^-1/2 supplied by the caller (set_metric_half_inverse) for
    /// the window path; null when this object forms its own at condition_.
    SharedMatrix metric_half_inverse_;

    void common_init();

    /// One sweep of the three-index integrals, regular (erf = false) or erf
    /// (erf = true, under do_wK): the stripes of the single-density path, the
    /// window tensors of the window path.
    void build_Amn_terms(bool erf);
    void build_AB_inv_terms();
    void build_UV_terms();
    void build_window_terms();
    void build_AB_x_terms();
    void build_Amn_x_terms();

    /// PSIO unit of the alpha (A|ij) stripes; base unit of the window tensors.
    size_t unit_a_;
    /// PSIO unit of the beta (A|ij) stripes.
    size_t unit_b_;

    /// Single-density path: the fitting vector c_A = (A|mn) Dt_mn of
    /// build_Amn_terms, metric-transformed in place to d_A = (A|B)^-1 c_B
    /// in build_AB_inv_terms.
    SharedVector dvec_;

    /// Window path: the diagonal and active-block columns of the raw window
    /// tensors, gathered in the sweep and fitted like them:
    ///   Wd[A][I] = W^A_II (naux x n_p),  Wact[A][ij] = W^A_(Ncore+i)(Ncore+j) (naux x nact^2),
    ///   Yd[t][A][I] = Y_t^A_II (naux x n_p, per slot with a response).
    struct WindowSmall {
        SharedMatrix Wd, Wact;
        std::vector<SharedMatrix> Yd;
    };
    WindowSmall win_small_;

    /// Window path, per slot: its content and the small factors of
    /// build_window_terms that form_window_rows expands per aux block. hasK:
    /// exchange content under do_K / do_wK (the band factors from W, Y_t);
    /// active: contributes at all. OmK, OmZ (n_p^2) and T3 (nact^2 x n_p) are
    /// the occupation-weight tables of the exchange band; MJd, NJd (naux x
    /// n_p) the diagonals and MJc (naux x nact^2) the active block of the
    /// Coulomb factors.
    struct WindowSlotFactors {
        bool active = false;
        bool hasK = false;
        bool has_z = false;
        bool has_car = false;
        bool has_tile = false;
        std::vector<double> OmK, OmZ, T3;
        SharedMatrix MJd, MJc, NJd;
    };
    std::vector<WindowSlotFactors> win_slots_;

    /// Sets the per-slot content flags of the window family; returns whether
    /// any slot has exchange content (the window tensors are needed).
    bool stage_window_slots();

    /// The buffers of one aux block of the window path, rows x n_p^2 each:
    /// the outputs M, N (with a response), Mw, Nw (under do_wK) of one slot,
    /// the band work buffers a, b, c, e of the exchange factors, and ybuf
    /// for the rows of a disk-backed Y_t.
    struct WindowRows {
        double** M = nullptr;
        double** N = nullptr;
        double** Mw = nullptr;
        double** Nw = nullptr;
        double** a = nullptr;
        double** b = nullptr;
        double** c = nullptr;
        double** e = nullptr;
        double** ybuf = nullptr;
    };
    /// Rows [p0, p0 + np) of slot t's window-basis factors of its scaled
    /// three-index stripe
    ///   Xmn^A = [C_win | CY] [[M^A, N^A],[N^A, 0]] [C_win | CY]^T
    ///         = Jmn^A + k_scale Kmn^A + 0.5 wk_scale wKmn^A
    /// (against (A|mn)^x) and, under do_wK, of Xwmn^A = 0.5 wk_scale Kmn^A
    /// (against (A|w|mn)^x), from the tensor rows and the slot's small
    /// factors; adds the rows of the slot's raw aux-space density to ab_jk_[t].
    void form_window_rows(int t, int p0, int np, const WindowRows& r);

    /// Per-slot aux-space densities of the metric-derivative term
    /// (naux x naux, symmetric, null = no content). Single-density path
    /// (set_Ca/set_Cb/set_Da/set_Db/set_Dt + gradients()) of Psi4's RHF/UHF
    /// gradients, slot 0: Coulomb d d^T-type, exchange V_AB and long-range
    /// exchange W_AB; window path per slot: their scaled sum.
    std::vector<SharedMatrix> ab_J_, ab_K_, ab_wK_, ab_jk_;

public:
    DFJKGrad(int deriv, std::shared_ptr<MintsHelper> mints);
    ~DFJKGrad() override;

    void compute_gradient() override;
    void compute_hessian() override;

    void print_header() const override;

    /**
     * Minimum relative eigenvalue to retain in fitting inverse
     * All eigenvectors with epsilon_i < condition * epsilon_max
     * will be discarded
     * @param condition, minimum relative eigenvalue allowed,
     *        defaults to 1.0E-12
     */
    void set_condition(double condition) { condition_ = condition; }
    /**
     * Window path: fit with this (A|B)^-1/2 (naux x naux) applied twice instead of forming
     * the factor here; it must be the pseudo-inverse square root at this object's
     * condition over the same auxiliary basis (e.g. the SCF's DF fitting factor).
     */
    void set_metric_half_inverse(SharedMatrix Jh) { metric_half_inverse_ = std::move(Jh); }
    /**
     * Which file number should the Alpha (Q|mn) integrals go in
     * @param unit Unit number
     */
    void set_unit_a(size_t unit) { unit_a_ = unit; }
    /**
     * Which file number should the Beta (Q|mn) integrals go in
     * @param unit Unit number
     */
    void set_unit_b(size_t unit) { unit_b_ = unit; }

    /**
     * What number of threads to compute integrals on
     * @param val a positive integer
     */
    void set_df_ints_num_threads(int val) { df_ints_num_threads_ = val; }
};

/// Direct (exact-ERI) J/K/wK gradient engine: contracts derivative
/// shell-quartet integrals against the AO densities without density fitting.
class DirectJKGrad : public JKGrad {

protected:
    /// Number of threads to use
    int ints_num_threads_;

    void common_init();

    /// Per-slot J/K derivative contractions: vals["J"][slot], vals["K"][slot].
    std::map<std::string, std::vector<SharedMatrix>> compute1(std::vector<std::shared_ptr<TwoBodyAOInt> >& ints);
    /// Single-density J/K second-derivative (Hessian) blocks: vals["J"], vals["K"].
    std::map<std::string, std::shared_ptr<Matrix> > compute2(std::vector<std::shared_ptr<TwoBodyAOInt> >& ints);
public:
    DirectJKGrad(int deriv, std::shared_ptr<BasisSet> primary);
    ~DirectJKGrad() override;

    void compute_gradient() override;
    void compute_hessian() override;

    void print_header() const override;

    /**
     * What number of threads to compute integrals on
     * @param val a positive integer
     */
    void set_ints_num_threads(int val) { ints_num_threads_ = val; }


};

}} // Namespaces
#endif
