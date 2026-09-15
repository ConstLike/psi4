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

/// One weighted density set for the JK gradient: the engine forms the set's
/// contractions once and accumulates
///   wJ * dJ[D]/dx  and  wK * dK[D]/dx
/// into every listed slot with that slot's weights, all sets in a single
/// derivative-integral sweep. Cb == Ca (same object) marks a restricted set;
/// nb <= na is required (swap spins at the call site). Weights may be
/// negative; every contraction is linear in the accumulated tensors. The wK
/// gradient (LRC) reuses wK.
struct JKGradDensitySet {
    SharedMatrix Ca;
    SharedMatrix Cb;
    SharedMatrix Da;
    SharedMatrix Db;
    SharedMatrix Dt;
    std::vector<JKGradSlotWeight> slots;
};

/// One bilinear (cross) density set: the engine accumulates into its slot
///   wJ * dJx(D1, D2)/dx + wK * dKx(D1, D2)/dx
/// defined as the polarization of the quadratic path,
///   cross(D1, D2) == quad(D1 + D2) - quad(D1) - quad(D2),
/// with D1 placed on the K-paired spin of the source set D2. D1 is the
/// symmetrized bilinear (U V^T + V U^T)/2 when factors are present, else the
/// dense D1 member. J pairs D1 with the source total density D2t; K pairs it
/// with the same-spin source density D2s = C2 C2^T. wK != 0 requires U, V,
/// C2 and D2s; J-only sets (wK == 0) need only D1 and D2t. Cross sets have
/// no wK (LRC) path. Cross streams carry wK verbatim: no restricted
/// doubling applies.
struct JKGradCrossSet {
    SharedMatrix U;
    SharedMatrix V;
    SharedMatrix D1;
    SharedMatrix C2;
    SharedMatrix D2s;
    SharedMatrix D2t;
    double wJ;
    double wK;
    int slot;
};

/// One carrier of an active tile: the J-only bilinear
///   weight * dJx(E_pq, E_rs)/dx,   E_xy = C_act E^{xy} C_act^T,
///   E^{xy} = 0.5 (e_x e_y^T + e_y e_x^T)
/// over the tile's active orbitals (p, q, r, s index the columns of C_act).
struct ActiveTileCarrier {
    int p;
    int q;
    int r;
    int s;
    double weight;
};

/// One active tile: the cross-Coulomb bilinears of its carriers over the
/// active orbitals C_act (nso x Na), accumulated into its slot's Coulomb
/// gradient. The DF engine contracts the tile in the active basis and never
/// forms the AO pair densities; the direct engine expands each carrier into
/// a J-only cross set.
struct JKGradActiveTile {
    SharedMatrix C_act;
    std::vector<ActiveTileCarrier> carriers;
    int slot;
};

/// Base J/K/wK nuclear-gradient engine over density/cross/tile sets tagged
/// by output slot; compute_gradient() forms them in one sweep into slot_gradients().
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

    /// Density list filled by add_density(); gradient-only.
    std::vector<JKGradDensitySet> density_sets_;

    /// Cross (bilinear) list filled by add_cross_density(); gradient-only.
    std::vector<JKGradCrossSet> cross_sets_;

    /// Active tiles filled by add_active_tile(); gradient-only.
    std::vector<JKGradActiveTile> active_tiles_;

    /// Working lists for one compute_gradient call: density_sets_,
    /// cross_sets_ and active_tiles_, or the single legacy Ca_/Cb_/Da_/Db_/Dt_
    /// set at weight 1 when all lists are empty. Validates cross sets, forms
    /// any missing dense D1 from the factors, and sizes slot_gradients_.
    /// Throws on an incomplete set and on cross sets under do_wK.
    std::vector<JKGradDensitySet> dens_;
    std::vector<JKGradCrossSet> cross_;
    std::vector<JKGradActiveTile> tiles_;
    void stage_densities();

    /// Slot count staged for this call: 1 + max slot over the lists.
    int n_slots_ = 1;

    /// Per-slot gradient maps ("Coulomb"/"Exchange"/"Exchange,LR");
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
    * Append one weighted density set for a multi-density gradient; the
    * computed gradients are  sum_d weight_d * dE_JK[D_d]/dx  from one
    * derivative-integral sweep, accumulated into slot 0. Requires nb <= na
    * per set (swap spins at the call site); pass Cb = Ca (same object) for
    * a restricted set. Gradient-only: compute_hessian throws when the list
    * is non-empty.
    */
    void add_density(SharedMatrix Ca, SharedMatrix Cb, SharedMatrix Da, SharedMatrix Db,
                     SharedMatrix Dt, double weight);

    /**
    * Slot-addressed variant with split J/K weights: accumulates
    * wJ * dJ[D]/dx and wK * dK[D]/dx into slot_gradients(slot).
    */
    void add_density(int slot, SharedMatrix Ca, SharedMatrix Cb, SharedMatrix Da,
                     SharedMatrix Db, SharedMatrix Dt, double wJ, double wK);

    /**
    * Multi-slot variant: the set's contractions are formed once and land in
    * every listed slot with that slot's weights (a density shared by several
    * targets costs one K stream). Slots may repeat; an empty list is an error.
    */
    void add_density(SharedMatrix Ca, SharedMatrix Cb, SharedMatrix Da, SharedMatrix Db,
                     SharedMatrix Dt, const std::vector<JKGradSlotWeight>& slots);

    /**
    * Append one bilinear (cross) set, accumulated into slot_gradients(slot):
    * wJ * dJx(D1, D2t)/dx + wK * dKx(D1, D2s)/dx with
    * cross(D1, D2) == quad(D1+D2) - quad(D1) - quad(D2) of the quadratic
    * path and D1 on the K-paired spin. D1 = (U V^T + V U^T)/2 when factors
    * are given (D1 may be null then); wK != 0 requires U, V, C2 (with
    * D2s = C2 C2^T) and D2s; J-only sets may pass null for all of U, V, C2,
    * D2s. Gradient-only; incompatible with do_wK.
    */
    void add_cross_density(int slot, SharedMatrix U, SharedMatrix V, SharedMatrix D1,
                           SharedMatrix C2, SharedMatrix D2s, SharedMatrix D2t,
                           double wJ, double wK);

    /**
    * Append one active tile, accumulated into slot_gradients(slot)["Coulomb"]:
    * sum over carriers of weight * dJx(E_pq, E_rs)/dx with the pair densities
    * E_xy = C_act E^{xy} C_act^T, E^{xy} = 0.5 (e_x e_y^T + e_y e_x^T), over
    * the columns of C_act (nso x Na). Equals add_cross_density(slot, null,
    * null, E_pq, null, null, E_rs, weight, 0) per carrier without forming the
    * AO pair densities. Gradient-only.
    */
    void add_active_tile(int slot, SharedMatrix C_act,
                         const std::vector<ActiveTileCarrier>& carriers);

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

/// Three-index intermediates of the DF gradient: one entry per K stream
/// ((A|ij), and (A|w|ij) under LRC) and per cross-stream side ((A|Uj),
/// (A|Vj)), each naux x cols row-major, identified by (PSIO unit, name).
/// Held in core when every declared entry fits the budget, else striped on
/// the PSIO units; consumers address row blocks through write_rows() /
/// rows() and transform through metric_transform() without seeing the
/// backend.
class DFJKGradStripes;

/// Density-fitted J/K/wK gradient engine: builds the (A|mn)-type three-index
/// stripes (DFJKGradStripes) and contracts them through the fitting metric.
class DFJKGrad : public JKGrad {

protected:
    std::shared_ptr<BasisSet> auxiliary_;
    std::shared_ptr<MintsHelper> mints_;

    std::shared_ptr<PSIO> psio_;

    /// The (A|ij)-type intermediates of the current compute_gradient call.
    std::unique_ptr<DFJKGradStripes> stripes_;
    /// Doubles of memory_ left for block buffers after the in-core stripes.
    size_t block_memory() const;

    /// Number of threads for DF integrals
    int df_ints_num_threads_;
    /// Condition cutoff in fitting metric, defaults to 1.0E-12
    double condition_;

    void common_init();

    void build_Amn_terms();
    void build_Amn_lr_terms();
    void build_AB_inv_terms();
    void build_UV_terms();
    void build_AB_x_terms();
    void build_Amn_x_terms();

    /// File number for Alpha (Q|mn) tensor
    size_t unit_a_;
    /// File number for Beta (Q|mn) tensor
    size_t unit_b_;
    /// File number for J tensors
    size_t unit_c_;

    /// Per-density fitting vectors: c_A = (A|mn) Dt_mn in build_Amn_terms,
    /// metric-transformed in place to d_A = (A|B)^-1 c_B in build_AB_inv_terms.
    std::vector<SharedVector> dvec_;

    /// Per-cross-set fitting vectors: x1 from D1, x2 from D2t; same lifecycle
    /// as dvec_.
    std::vector<SharedVector> dvec_x1_;
    std::vector<SharedVector> dvec_x2_;

    /// Per-tile active pair integrals (A|xy) = C_act^T (A|mn) C_act as
    /// naux x Na^2 in build_Amn_terms, metric-transformed in place to
    /// d^A_xy = (A|B)^-1 (B|xy) in build_AB_inv_terms, where the carrier
    /// contraction G^A_xy = sum_c w_c [d^A_rs E^{pq}_xy + d^A_pq E^{rs}_xy]
    /// (= d Ws with the symmetric Na^2 x Na^2 carrier weight matrix Ws) is
    /// formed as well. Gamma^A = C_act G^A C_act^T is the tile's Coulomb
    /// stripe (build_Amn_x_terms) and d Ws d^T = G d^T its aux-space density
    /// (build_AB_x_terms).
    std::vector<SharedMatrix> tile_d_;
    std::vector<SharedMatrix> tile_G_;

public:
    DFJKGrad(int deriv, std::shared_ptr<MintsHelper> mints);
    ~DFJKGrad() override;

    void compute_gradient() override;
    void compute_hessian() override;

    void print_header() const override;

    /**
     * Minimum relative eigenvalue to retain in fitting inverse
     * All eigenvectors with \epsilon_i < condition * \epsilon_max
     * will be discarded
     * @param condition, minimum relative eigenvalue allowed,
     *        defaults to 1.0E-12
     */
    void set_condition(double condition) { condition_ = condition; }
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
     * Which file number should the J tensors go in
     * @param unit Unit number
     */
    void set_unit_c(size_t unit) { unit_c_ = unit; }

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
    // Number of threads to use
    int ints_num_threads_;

    void common_init();

    /// Per-slot J/K derivative contractions: vals["J"][slot], vals["K"][slot].
    std::map<std::string, std::vector<SharedMatrix>> compute1(std::vector<std::shared_ptr<TwoBodyAOInt> >& ints);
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
