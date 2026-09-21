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

#ifndef LIBFOCK_DFT_H
#define LIBFOCK_DFT_H
#include "psi4/libmints/typedefs.h"
#include "psi4/libfock/points.h"
#include "psi4/pragma.h"
#include <vector>
#include <map>
#include <unordered_map>
#include <string>

namespace psi {
class BasisSet;
class Options;
class DFTGrid;
class SuperFunctional;
class BlockOPoints;
namespace vmicro {
struct ExchangeStrings;
struct CoreRowWork;
}

// => BASE CLASS <= //

/**
 * Class VBase
 *
 * Class to compute KS-V matrices and
 * K-matrix-vector products
 **/

class PSI_API VBase {
   protected:
    /// Debug flag
    int debug_;
    /// Print flag
    int print_;
    /// Number of threads
    int num_threads_;
    /// Number of basis functions;
    int nbf_;
    /// Rho threshold for the second derivative;
    double v2_rho_cutoff_;
    /// VV10 interior kernel threshold
    double vv10_rho_cutoff_;
    /// Options object, used to build grid
    Options& options_;
    /// Basis set used in the integration
    std::shared_ptr<BasisSet> primary_;
    /// Desired superfunctional kernel
    std::shared_ptr<SuperFunctional> functional_;
    /// Desired superfunctional kernel
    std::vector<std::shared_ptr<SuperFunctional>> functional_workers_;
    /// Point function computer (densities, gammas, basis values)
    std::vector<std::shared_ptr<PointFunctions>> point_workers_;
    /// Integration grid, built by KSPotential
    std::shared_ptr<DFTGrid> grid_;
    /// Quadrature values obtained during integration
    std::map<std::string, double> quad_values_;
    /// This object's collocation cache; other VBase objects may alias it
    /// via share_collocation_cache_from (raw pointer: this object must
    /// outlive them).
    BasisCollocationCache collocation_cache_;

    /// AO2USO matrix (if not C1)
    SharedMatrix AO2USO_;
    SharedMatrix USO2AO_;

    /// Vector of C1 D matrices (built by USO2AO)
    std::vector<SharedMatrix> D_AO_;

    // GRAC data
    bool grac_initialized_;

    // VV10 dispersion, return vv10_nlc energy
    void prepare_vv10_cache(DFTGrid& nlgrid, SharedMatrix D,
                            std::vector<std::map<std::string, SharedVector>>& vv10_cache,
                            std::vector<std::shared_ptr<PointFunctions>>& nl_point_workers, int ansatz = 1);
    double vv10_nlc(SharedMatrix D, SharedMatrix ret);
    SharedMatrix vv10_nlc_gradient(SharedMatrix D);

    /// Rebuild the per-thread point workers if a subclass drops them; a no-op by default.
    virtual void ensure_point_workers() {}
    /// Set things up
    void common_init();

   public:
    VBase(std::shared_ptr<SuperFunctional> functional, std::shared_ptr<BasisSet> primary, Options& options);
    virtual ~VBase();

    static std::shared_ptr<VBase> build_V(std::shared_ptr<BasisSet> primary,
                                          std::shared_ptr<SuperFunctional> functional, Options& options,
                                          const std::string& type = "RV");

    std::shared_ptr<BasisSet> basis() const { return primary_; }
    std::shared_ptr<SuperFunctional> functional() const { return functional_; }
    std::vector<std::shared_ptr<PointFunctions>> properties() const { return point_workers_; }
    std::shared_ptr<DFTGrid> grid() const { return grid_; }
    /// Adopt a grid built for the same molecule, basis and options instead of building one.
    /// Must be called before initialize(), which only builds a grid when none is set.
    void set_grid(std::shared_ptr<DFTGrid> grid) { grid_ = grid; }
    std::shared_ptr<BlockOPoints> get_block(int block);
    size_t nblocks();
    std::map<std::string, double>& quadrature_values() { return quad_values_; }

    /// Builds the collocation cache within a memory budget of doubles; not
    /// every block is necessarily cached. deriv >= 0 builds at that
    /// basis-derivative level (point workers are switched for the build
    /// and restored); deriv == -1 uses the workers' current level. Workers
    /// consult this object's cache after the call.
    void build_collocation_cache(size_t memory, int deriv = -1);
    void clear_collocation_cache() {
        collocation_cache_.entries.clear();
        collocation_cache_.deriv = -1;
    }

    void share_collocation_cache_from(VBase& source);

    // Set the D matrix, get it back if needed
    void set_D(std::vector<SharedMatrix> Dvec);
    const std::vector<SharedMatrix>& Dao() const { return D_AO_; }

    // Set the site of the grac shift
    void set_grac_shift(double value);

    /// Throws by default
    virtual void compute_V(std::vector<SharedMatrix> ret);
    /// Throws by default. Compute the orbital derivative of the KS potential for each spin,
    /// contract against Dx, and putting the result in ret.
    virtual void compute_Vx(const std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret);
    virtual std::vector<SharedMatrix> compute_fock_derivatives();
    virtual SharedMatrix compute_gradient();
    virtual SharedMatrix compute_hessian();

    void set_print(int print) { print_ = print; }
    void set_debug(int debug) { debug_ = debug; }

    virtual void initialize();
    virtual void finalize();

    virtual void print_header() const;
};

// => Derived Classes <= //
class SAP : public VBase {
   protected:
   public:
    SAP(std::shared_ptr<SuperFunctional> functional, std::shared_ptr<BasisSet> primary, Options& options);
    ~SAP() override;

    void initialize() override;
    void finalize() override;

    void compute_V(std::vector<SharedMatrix> ret) override;
    void print_header() const override;
};

class RV : public VBase {
   protected:
    /// Build one RKSFunctions per thread over the current grid extents.
    void build_point_workers();
    void ensure_point_workers() override { if (point_workers_.empty()) build_point_workers(); }

   public:
    /// Drop the per-thread point workers; every RV sweep rebuilds them if they are gone.
    void release_point_workers() { point_workers_.clear(); }
    RV(std::shared_ptr<SuperFunctional> functional, std::shared_ptr<BasisSet> primary, Options& options);
    ~RV() override;

    void initialize() override;
    void finalize() override;

    // compute_V assuming same orbitals for different spin. Computes V_alpha, not spin-summed V.
    void compute_V(std::vector<SharedMatrix> ret) override;
    /// Compute the orbital derivative of the KS potential, contract against Dx, and
    /// putting the result in ret. ret[i] is Vx where x = Dx[i]. The "true" vector has
    /// 2^-0.5 Dx[i] for each input spin case and returns **half** the alpha component of the output.
    /// The singlet flag controls whether to assume singlet spin-integration (beta components
    /// are the alpha components) or triplet (beta components are -alpha components)
    void compute_Vx_full(const std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret, bool singlet);
    /// A convenience function to call compute_Vx_full for singlets.
    /// And no, we can't just make singlet a default argument. Then compute_Vx has different signatures for
    /// different VBase subclasses, so we can't call compute_Vx from VBase, which breaks the hessian code.
    void compute_Vx(const std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret) override { compute_Vx_full(Dx, ret, true); };
    std::vector<SharedMatrix> compute_fock_derivatives() override;
    SharedMatrix compute_gradient() override;
    SharedMatrix compute_hessian() override;

    void print_header() const override;
};

class UV : public VBase {
   protected:
    /// Per-thread scratch, retained across calls and rebuilt only when Shape changes.
    /// Buffers are zeroed before use; retention alone does not clear them.
    struct MicrostateScratch {
        /// Every extent the buffers depend on. A mismatch rebuilds the whole set.
        struct Shape {
            int nbf = -1;
            int nmo = -1;
            int n_p = -1;
            int nact = -1;
            int n_micro = -1;
            int n_strings = -1;
            int max_points = -1;
            int max_functions = -1;
            int chunk = -1;
            int ansatz = -1;
            int num_threads = -1;
            int need_diag = -1;
            int nrow = -1;       ///< MO rows formed per microstate and spin: nact, or n_p with core rows
            int acc_w = -1;      ///< second axis of the weighted row accumulator
            int project_in_block = -1;  ///< 1 when MO window == active block
            int tap_rows = -1;   ///< 1 when the rows go through the per-slice weighted AO potential
            int want_e1 = -1;    ///< 1 when the C_L-weighted AO back-projection is accumulated
            bool operator==(const Shape& o) const {
                return nbf == o.nbf && nmo == o.nmo && n_p == o.n_p && nact == o.nact &&
                       n_micro == o.n_micro && n_strings == o.n_strings && max_points == o.max_points &&
                       max_functions == o.max_functions && chunk == o.chunk && ansatz == o.ansatz &&
                       num_threads == o.num_threads && need_diag == o.need_diag && nrow == o.nrow &&
                       acc_w == o.acc_w && project_in_block == o.project_in_block && tap_rows == o.tap_rows &&
                       want_e1 == o.want_e1;
            }
        };
        /// One thread's buffers.
        struct Thread {
            SharedMatrix Cloc, chi, chix, chiy, chiz;
            SharedMatrix Sd, TapAcc_a, TapAcc_b, Vloc, MbpT;
            SharedMatrix SDrho, SDgx, SDgy, SDgz, SDgam, SDtau;
            /// Row staging: TAwide/M1w inside the active block, TapWide/TAwide/M1w/M2S on
            /// the Tap path, wa with Q4/phi4 (project_class_rows) or core_work (a wide row
            /// window, project_core_rows: every row of a slice reads the slice's one
            /// coefficient set, the staged slices in one batch) on the coefficient path;
            /// M3 the meta-GGA tau rows, Vcof the point coefficients of every slice, E1cof
            /// the C_L-weighted point coefficient sums of the two spins that the E1
            /// back-projection reads.
            SharedMatrix TapWide, TAwide, M1w, M2S, Q4, phi4, wa, M3, Vcof, E1cof;
            std::shared_ptr<vmicro::CoreRowWork> core_work;
            std::map<std::string, SharedVector> bin;
            std::shared_ptr<SuperFunctional> bworker;
            /// With the exchange split off (UV::split_exchange): the exchange worker of the
            /// strings and their per-block exchange table; xstrings is null when the
            /// functional is evaluated whole per microstate.
            std::map<std::string, SharedVector> bin_x;
            std::shared_ptr<SuperFunctional> bworker_x;
            std::shared_ptr<vmicro::ExchangeStrings> xstrings;
            std::vector<double> diA, diB, trA, trB, exc, stauA, stauB;
            /// MO-diagonal staging: point-local products, and the per-slice diagonal.
            std::vector<double> Zd, Dd;
        };
        Shape shape;
        std::vector<Thread> threads;
        /// Call-level scratch shared by every thread: weighted-AO active rows per spin,
        /// written under one lock per microstate, and the MO-projection buffer.
        std::vector<double> wa_a_all, wa_b_all, proj;
    };
    MicrostateScratch ms_scratch_;

    /// Per-thread scratch of the two class-row sweeps (compute_Vx_microstates_mo,
    /// compute_V_microstates_patterns), retained across calls and rebuilt only when Shape
    /// changes. Accumulators are zeroed per call or per block by the sweep.
    struct ResponseScratch {
        struct Shape {
            int sweep = -1;      ///< 0: f_xc response columns, 1: potential patterns
            int nbf = -1;
            int nmo = -1;
            int n_p = -1;
            int nact = -1;
            int n_micro = -1;
            int n_strings = -1;
            int ncols = -1;      ///< response columns, or patterns
            int n_eval = -1;     ///< keys evaluated on the fly per block (response: f_xc; patterns: potential)
            int chunk = -1;      ///< keys per batched call of the on-the-fly worker; 0 when n_eval == 0
            int n_memo = -1;     ///< pattern sweep: memo keys evaluated at deriv 2 per block
            int chunk_memo = -1; ///< keys per batched call of the memo worker; 0 when n_memo == 0
            int n_ao = -1;       ///< pattern sweep: patterns with full AO matrices
            int n_slots = -1;    ///< response sweep: carrier factor slots of one microstate range
            int n_rows = -1;     ///< pattern sweep: key core rows per projection call; 0 when none are asked
            int win_lo = -1;     ///< response sweep: first occupied MO of the window (OccupiedWindow)
            int win_n = -1;      ///< response sweep: occupied MOs in the window
            int max_points = -1;
            int max_functions = -1;
            int ansatz = -1;
            int num_threads = -1;
            bool operator==(const Shape& o) const {
                return sweep == o.sweep && nbf == o.nbf && nmo == o.nmo && n_p == o.n_p && nact == o.nact &&
                       n_micro == o.n_micro && n_strings == o.n_strings && ncols == o.ncols &&
                       n_eval == o.n_eval && chunk == o.chunk && n_memo == o.n_memo &&
                       chunk_memo == o.chunk_memo && n_ao == o.n_ao && n_slots == o.n_slots &&
                       n_rows == o.n_rows && win_lo == o.win_lo && win_n == o.win_n &&
                       max_points == o.max_points && max_functions == o.max_functions &&
                       ansatz == o.ansatz && num_threads == o.num_threads;
            }
        };
        struct Thread {
            /// MO values of the occupied window on the block when the chi cache does not
            /// hold it: chi4 [nb][max_points][n_p] (value, x, y, z), chi_rows its nb
            /// max_points row pointers, re-pointed per block (vmicro::chi_rows); nb the
            /// basis channels (1 or 4).
            SharedMatrix Cloc;
            std::vector<double> chi4;
            std::vector<double*> chi_rows;
            /// Response sweep: lam = phi CY_occ of every column over the occupied window
            /// (win_n columns) with its gradient, the columns side by side: ClocY
            /// max_functions x (ncols win_n), lam4 [nb][max_points][ncols win_n] with its
            /// row pointers.
            SharedMatrix ClocY;
            std::vector<double> lam4;
            std::vector<double*> lam_rows;
            SharedMatrix SDrho, SDgx, SDgy, SDgz, SDgam, SDtau;
            /// Row projections. A wide LDA/GGA core (vmicro::shared_core_rows over the core
            /// rows of the window) goes through project_core_rows (core_work: the sets of
            /// a call in one batch) and only the active rows of the response sweep through
            /// project_class_rows (Q4 (nb max_points) x (ncols x active rows)); a narrow
            /// core sends every row through project_class_rows (Q4 x (ncols win_n), or
            /// x n_rows in the pattern sweep). wa collects the rows over the local AO
            /// index, ncols win_n (response sweep) or n_rows (pattern sweep) of them.
            std::shared_ptr<vmicro::CoreRowWork> core_work;
            SharedMatrix Q4, wa;
            /// Response sweep: trial-density pieces per column [ncols][1+nact][ng][max_points];
            /// both sweeps: class potentials per column [ncols][1+nact][ng][max_points], ng the
            /// coefficient channels (1, 4, or 5 with the meta-GGA tau channel).
            std::vector<double> pieces, acc;
            /// Response sweep: string trial densities per column [ncols][n_strings][ng]
            /// [max_points], the string coefficient accumulators of the same shape, one
            /// (L, column) pair's carrier-bearing trial densities [2][ng][max_points], the
            /// quadrature weight screened for one microstate [max_points], and the carrier
            /// factors of one microstate range [nb][max_points][n_slots x nact].
            std::vector<double> dstr, accs, trial, w_eff, ucar;
            /// Functional values of the keys on the current block: response sweep
            /// [n_eval][nslices][npoints] (kernel slices), pattern sweep
            /// [n_memo + n_eval][ne][npoints] (first derivatives).
            std::vector<double> eval_slab;
            std::map<std::string, SharedVector> bin;
            std::shared_ptr<SuperFunctional> bworker;
            /// Pattern sweep: the deriv-2 worker of the memo keys, the point-coefficient
            /// table S [(key, spin)][ng][max_points], the AO projection work (T npoints x
            /// nlocal, Vloc nlocal x nlocal) and the full AO accumulators [n_ao][1+nact].
            std::map<std::string, SharedVector> bin_memo;
            std::shared_ptr<SuperFunctional> bworker_memo;
            /// Pattern sweep with the exchange split off (UV::split_exchange): the exchange
            /// worker of the strings and their per-block exchange table; xstrings is null
            /// when the functional is evaluated whole per key.
            std::map<std::string, SharedVector> bin_x;
            std::shared_ptr<SuperFunctional> bworker_x;
            std::shared_ptr<vmicro::ExchangeStrings> xstrings;
            std::vector<double> S;
            SharedMatrix T, Vloc;
            std::vector<SharedMatrix> ao;
            /// Weighted-AO occupied rows per column over the window: [ncols][win_n][nbf].
            std::vector<double> wrows;
        };
        Shape shape;
        std::vector<Thread> threads;
    };
    ResponseScratch rx_scratch_;
    /// Rebuilds rx_scratch_ for shape when it differs from the retained one.
    void build_response_scratch(const ResponseScratch::Shape& shape);

    /// Per-thread scratch of compute_gradient_microstates_mo, retained across calls and
    /// rebuilt only when Shape changes. Accumulators are zeroed per block by the sweep.
    struct GradientScratch {
        struct Shape {
            int nbf = -1;
            int nmo = -1;
            int n_p = -1;
            int nact = -1;
            int n_micro = -1;
            int n_strings = -1;
            int n_d1 = -1;       ///< canonical pairs evaluated at deriv 1 per block
            int chunk_d1 = -1;   ///< pairs per batched call of the deriv-1 worker; 0 when n_d1 == 0
            int n_d2 = -1;       ///< canonical pairs evaluated at deriv 2 per block (no slab, responding)
            int chunk_d2 = -1;   ///< pairs per batched call of the deriv-2 worker; 0 when n_d2 == 0
            int ntargets = -1;
            int n_resp = -1;     ///< targets carrying a response column
            int n_slots = -1;    ///< carrier factor slots of one microstate range
            int max_points = -1;
            int max_functions = -1;
            int ansatz = -1;
            int num_threads = -1;
            int natom = -1;
            bool operator==(const Shape& o) const {
                return nbf == o.nbf && nmo == o.nmo && n_p == o.n_p && nact == o.nact &&
                       n_micro == o.n_micro && n_strings == o.n_strings && n_d1 == o.n_d1 &&
                       chunk_d1 == o.chunk_d1 && n_d2 == o.n_d2 && chunk_d2 == o.chunk_d2 &&
                       ntargets == o.ntargets && n_resp == o.n_resp && n_slots == o.n_slots &&
                       max_points == o.max_points && max_functions == o.max_functions &&
                       ansatz == o.ansatz && num_threads == o.num_threads && natom == o.natom;
            }
        };
        struct Thread {
            /// MO values of the occupied window on the block when the chi cache does not
            /// hold it: chi4 [ng][max_points][n_p], chi_rows its row pointers (as in
            /// ResponseScratch::Thread).
            SharedMatrix Cloc;
            std::vector<double> chi4;
            std::vector<double*> chi_rows;
            /// Response columns on the block, the responding targets side by side: ClocY
            /// max_functions x (n_resp n_p), lam4 = phi ClocY with its gradient
            /// [ng][max_points][n_resp n_p] and its row pointers.
            SharedMatrix ClocY;
            std::vector<double> lam4;
            std::vector<double*> lam_rows;
            SharedMatrix SDrho, SDgx, SDgy, SDgz, SDgam, SDtau;
            /// Functional values per canonical pair on the block: vals1 [n_d1][ne1][npoints]
            /// holds the first derivatives of the deriv-1 pairs, vals2 [n_d2][ne1 + nslices]
            /// [npoints] those of the deriv-2 pairs followed by their kernel slices in
            /// KernelSlice order.
            std::vector<double> vals1, vals2;
            /// Energy-term GGA vectors of one microstate per spin: [2][3][max_points].
            std::vector<double> vec1;
            /// Response pieces per responding target [n_resp][1+nact][4][max_points], the
            /// string trial densities built from them [n_resp][n_strings][4][max_points], one
            /// (target, L) trial density [8][max_points], its coefficients [9][max_points], the
            /// carrier factors of one microstate range [4][max_points][n_slots x nact].
            std::vector<double> pieces, dstr, trial, rcoef, ucar;
            /// String accumulators: base-density family per target [ntargets][n_strings][ngD]
            /// [max_points], response-density family per responding target [n_resp][n_strings]
            /// [4][max_points]; their class folds accD [ntargets][1+nact][ngD][max_points] and
            /// accP [n_resp][1+nact][4][max_points]; carrier factors [n_resp][max_points][nact]
            /// and [n_resp][3][max_points][nact]; partition-weight integrand per target
            /// [ntargets][max_points].
            std::vector<double> accE, accPS, accD, accP, R, R2, I;
            /// Per-target contraction work: term-1 factors and U, term-2 stacks and T2.
            SharedMatrix TA, tC, U1, Q, Q2, T2;
            std::vector<double> colsum, dw;
            std::vector<SharedMatrix> G;
            /// The deriv-1 worker of the pairs (memoized or without response) and the
            /// deriv-2 worker of the pairs whose kernel slices no memo slab provides.
            std::map<std::string, SharedVector> bin_d1, bin_d2;
            std::shared_ptr<SuperFunctional> bworker_d1, bworker_d2;
            /// With the exchange split off (UV::split_exchange): the exchange worker of the
            /// strings and their per-block exchange table; xstrings is null when the
            /// functional is evaluated whole per key.
            std::map<std::string, SharedVector> bin_x;
            std::shared_ptr<SuperFunctional> bworker_x;
            std::shared_ptr<vmicro::ExchangeStrings> xstrings;
        };
        Shape shape;
        std::vector<Thread> threads;
    };
    GradientScratch gx_scratch_;

   public:
    /// Microstates over one MO basis: Ca (nbf x nmo), core columns [0, Ncore) occupied in
    /// both spins, active columns [Ncore, Ncore+nact) occupied per string; occ_a[L] / occ_b[L]
    /// are the 0/1 occupations of the nact active orbitals.
    struct MicrostateSet {
        SharedMatrix Ca;
        int Ncore = 0;
        int nact = 0;
        std::vector<std::vector<double>> occ_a, occ_b;
    };

    /// One output column of compute_Vx_microstates_mo. Its trial density for set
    /// microstate L and spin s is
    ///   rho^{c,s}_L = w[L] (CY_occ N^s_L Ca_occ^T + transpose) + Ca_act A^{c,L,s} Ca_act^T
    /// with N^s_L the occupation of the n_p = Ncore+nact occupied columns (core 1), and
    /// A^{c,L,s} the symmetric nact x nact aggregate of the carriers with that (L, spin).
    /// Empty w or null CY_occ drops the first part; no carriers drops the second.
    struct ResponseColumn {
        std::vector<double> w;
        SharedMatrix CY_occ;
        struct Carrier {
            int L = -1;
            int spin = 0;
            std::vector<double> A;
        };
        std::vector<Carrier> carriers;
    };

    /// Half-open range of occupied-MO indices [lo, lo + n); n < 0 selects every index
    /// from lo through n_p - 1 ({0, -1} is the full range).
    struct OccupiedWindow {
        int lo;
        int n;
    };

    /// Functional-derivative slices (vmicro::KernelSlice order) at the base densities of
    /// distinct occupation-string pairs, one block-major slab per canonical key: key
    /// (occ_a, occ_b) over the n_p occupied columns with occ_a <= occ_b lexicographically;
    /// the mirror pair reads the same slab through vmicro::kernel_slice_mirror.
    struct MicrostateKernelMemo {
        int nslices = 0;
        size_t total_points = 0;
        /// Slab offset of each grid block: nslices x (points before the block).
        std::vector<size_t> block_offset;
        std::map<std::pair<std::vector<double>, std::vector<double>>, int> key_slab;
        std::vector<std::vector<double>> slabs;
        size_t doubles = 0;
        /// Slab of the (possibly mirrored) key, or -1 when it is not memoized; swapped
        /// reports whether the stored orientation is the mirror of (occ_a, occ_b).
        int find(const std::vector<double>& occ_a, const std::vector<double>& occ_b, bool& swapped) const;
    };

    UV(std::shared_ptr<SuperFunctional> functional, std::shared_ptr<BasisSet> primary, Options& options);
    ~UV() override;

    void initialize() override;
    /// Releases the per-thread scratch of the SCF and class-row microstate sweeps while
    /// the grid and the point workers stay for the gradient sweep.
    void release_sweep_scratch();
    void finalize() override;

    void compute_V(std::vector<SharedMatrix> ret) override;
    /// Orbital derivative of the KS potential, contracted against Dx.
    /// ret[i] is Vx where x = Dx[i].
    /// ret[2n], ret[2n+1] are alpha and beta Vx where x concatenates Dx[2n] (alpha) and Dx[2n+1] (beta).
    void compute_Vx(const std::vector<SharedMatrix> Dx, std::vector<SharedMatrix> ret) override;
    std::vector<SharedMatrix> compute_fock_derivatives() override;
    SharedMatrix compute_gradient() override;
    SharedMatrix compute_hessian() override;

    /// Grid-direct microstate XC. For K microstates sharing the MO basis Ca_full
    /// (all nmo columns), computes WITHOUT materializing a per-microstate AO V_xc:
    ///   - E_xc[L], tr_a[L]=tr(rho^L_a V_xc^L_a), tr_b[L]   (self-trace, grid form);
    ///   - arows_{a,b}[L] [n_active x mo_width]: active MO rows of C^T V_xc^L C over the
    ///     MO column window [mo_lo, mo_lo + mo_width), mo_width taken from the arows;
    ///   - crows_{a,b}[L] [Ncore x mo_width]: the core MO rows over the same window, only
    ///     when the crows vectors are given (one matrix per microstate); requires the
    ///     window to reach beyond the active block;
    ///   - diag_{a,b}[L]  [nmo]: diagonal of C^T V_xc^L C, only when need_diag; left
    ///     empty otherwise;
    ///   - V_acc_{a,b} [nbf x nbf]: ONE C_L-weighted AO back-projection sum_L C_L V_xc^L_{a,b},
    ///     skipped entirely when the pair is null;
    ///   - quad_values_["RHO_A"/"RHO_B"] = quadrature integral of the C_L-weighted
    ///     total density (grid-electron diagnostic, closed-shell RHO convention).
    /// occ over the first n_p = Ncore+n_active columns (active contiguous: active_mo[i]=Ncore+i).
    /// Adds its phases to mo_sweep_split().
    void compute_V_microstates_mo(SharedMatrix Ca_full,
                                  int Ncore, int n_active,
                                  const std::vector<int>& active_mo,
                                  const std::vector<std::vector<double>>& occ_alpha,
                                  const std::vector<std::vector<double>>& occ_beta,
                                  const std::vector<double>& C_L,
                                  std::vector<SharedMatrix>& arows_a,
                                  std::vector<SharedMatrix>& arows_b,
                                  std::vector<SharedMatrix>& crows_a,
                                  std::vector<SharedMatrix>& crows_b,
                                  std::vector<std::vector<double>>& diag_a,
                                  std::vector<std::vector<double>>& diag_b,
                                  std::vector<double>& tr_a,
                                  std::vector<double>& tr_b,
                                  std::vector<double>& E_xc,
                                  SharedMatrix V_acc_a,
                                  SharedMatrix V_acc_b,
                                  bool need_diag,
                                  int mo_lo = 0);

    /// Wall time of the microstate MO sweep's block phases summed over threads and over
    /// every call since the last reset (seconds): the prologue (collocation, chi, string
    /// densities), the exchange per string when it is split off, the functional per
    /// microstate chunk (inputs packed, exchange added in), the microstate loop (traces,
    /// the weighted-AO potential of every channel slice with its point coefficients and
    /// the E1 accumulation), the row GEMMs with their scatter (flush; scatter is the part
    /// of it that adds the rows onto the global-AO accumulators under the microstate
    /// locks), the meta-GGA tau rows, the full MO diagonal, the E1 back-projection; proj
    /// is the wall time of the MO projection after the sweep, and calls counts the sweeps.
    struct MoSweepSplit {
        double prologue = 0.0, xc_x = 0.0, xc_d1 = 0.0, tap = 0.0, flush = 0.0, scatter = 0.0, meta = 0.0,
               diag = 0.0, e1 = 0.0, proj = 0.0;
        int calls = 0;
    };
    const MoSweepSplit& mo_sweep_split() const { return mo_split_; }
    void reset_mo_sweep_split() { mo_split_ = MoSweepSplit(); }

    /// One weight vector over the set microstates (set order, length n_micro).
    struct FockPattern {
        std::vector<double> W;
    };

    /// Output of compute_V_microstates_patterns. ao[p] are the (1 + nact) nbf x nbf AO XC
    /// class matrices of pattern p: [0] = sum_L W_L (V^a_L + V^b_L), [1+i] = sum_L W_L
    /// (n^a_{L,i} V^a_L + n^b_{L,i} V^b_L); memo holds the f_xc slabs of the memo keys that
    /// fit the budget (null when none fit); crows_{a,b}[L] [Ncore x nmo] are the core MO
    /// rows of C^T V^s_L C of every set microstate flagged for them (null elsewhere), a
    /// microstate and its mirror sharing the two matrices with the spins exchanged.
    struct PatternResult {
        std::vector<std::vector<SharedMatrix>> ao;
        std::shared_ptr<MicrostateKernelMemo> memo;
        std::vector<SharedMatrix> crows_a, crows_b;
        /// Wall time of the sweep's block phases summed over threads (seconds): the
        /// prologue (collocation, chi, string densities), the functional at second
        /// (memo keys) and first (on-the-fly keys) derivative level, the exchange part
        /// per string when it is split off, the copies of the outputs into the memo
        /// slabs and the eval slab (with the exchange add-ins), the coefficient table S,
        /// the class-coefficient DGEMM acc = CW S, the full AO class matrices, the core
        /// rows of the keys.
        struct Split {
            double prologue = 0.0, strings = 0.0, xc_d2 = 0.0, xc_d1 = 0.0, xc_x = 0.0, copy = 0.0, coef = 0.0,
                   cw = 0.0, ao = 0.0, rows = 0.0;
        } split;
    };

    /// Full AO class matrices of weighted potential patterns over the set microstates,
    /// grid-direct, with V^s_L = V_xc^s[rho_L], in ONE block-outer sweep. The same sweep
    /// memoizes the f_xc kernel slices (KernelSlice order) of the canonical keys of the set
    /// microstates flagged in memo_key_of_L, in set order, as many as fit
    /// memo_budget_doubles; every other key a pattern weights is evaluated at
    /// first-derivative level only. The microstates flagged in core_rows_of_L (empty:
    /// none) join the sweep and get the core MO rows of their potentials off the same
    /// point coefficients. LDA/GGA; throws for MGGA and VV10. Prints one summary line for
    /// the memo.
    PatternResult compute_V_microstates_patterns(const MicrostateSet& set, const std::vector<FockPattern>& patterns,
                                                 const std::vector<char>& memo_key_of_L, size_t memo_budget_doubles,
                                                 const std::vector<char>& core_rows_of_L = {});

    /// One target of compute_gradient_microstates_mo: the microstate-weighted XC energy
    /// gradient sum_L C_eff[L] dE_xc[rho_L]/dR and, when resp is set, the XC response
    /// sum_{L,s} d/dR tr(R^{s}_L V_xc^s[rho_L]) of the column's trial densities
    /// (ResponseColumn, carriers with A = 0.5 w symmetric). C_eff is indexed by set
    /// microstate and may be shorter than the set (missing entries are zero).
    struct GradientTarget {
        std::vector<double> C_eff;
        const ResponseColumn* resp = nullptr;
    };

    /// MO values of the occupied window on the grid, chi = phi Ca[:, 0:n_p) with its
    /// gradient, shared by every microstate sweep over one MO basis (patterns, response
    /// columns, gradient): block Q < n_blocks holds [ng][npoints][n_p] at values +
    /// block_offset[Q], ng = 1 (LDA) or 4; the blocks beyond n_blocks (those the budget
    /// did not cover) are formed per sweep. The first sweep on the basis fills the slices
    /// as it forms them (filled turns true after it), every later sweep reads them.
    struct MicrostateChiCache {
        const Matrix* Ca = nullptr;
        int n_p = 0;
        int ansatz = -1;
        size_t n_blocks = 0;
        bool filled = false;
        std::vector<size_t> block_offset;
        std::vector<double> values;
    };
    /// Reserves the chi cache of set's MO basis over the leading grid blocks whose slices
    /// fit budget_doubles (none when the first does not); a reserved cache of another
    /// basis or window is dropped. The sweeps fill and read it on their own.
    void reserve_chi_cache(const MicrostateSet& set, size_t budget_doubles);
    void release_chi_cache() { chi_cache_ = MicrostateChiCache(); }

    /// Wall time of the gradient sweep's block phases summed over threads (seconds):
    /// the prologue (collocation at hessian level, chi), the string densities, the
    /// functional at first and second derivative level, the exchange part per string
    /// when it is split off, the energy term over the microstates, the response terms
    /// over the responding pairs, the class folds with the per-target contractions and
    /// binning, and the partition-weight response.
    struct GradientSplit {
        double prologue = 0.0, strings = 0.0, xc_d1 = 0.0, xc_d2 = 0.0, xc_x = 0.0, energy = 0.0,
               response = 0.0, contract = 0.0, weights = 0.0;
    };
    const GradientSplit& gradient_split() const { return gx_split_; }

    /// XC nuclear gradient (natom x 3) of every target in ONE block-outer sweep over the
    /// host grid: basis-function derivatives plus the grid response (partition-weight
    /// derivatives and rigid translation of every point with its parent atom). The
    /// energy term supports LDA/GGA/MGGA; a target with a response requires LDA/GGA.
    /// Every canonical key in use is evaluated at first-derivative level per block; the
    /// kernel slices of the response come from memo (may be null or partial) where the
    /// key has a slab and are evaluated at deriv 2 otherwise. Throws for VV10 and for
    /// non-C1 symmetry. Fills gradient_split().
    std::vector<SharedMatrix> compute_gradient_microstates_mo(const MicrostateSet& set,
                                                              const std::vector<GradientTarget>& targets,
                                                              const MicrostateKernelMemo* memo);

    /// Wall time of the response sweep's block phases summed over threads and over every
    /// call since the last reset (seconds): the prologue (collocation, chi), the string
    /// densities, the on-the-fly functional (the LibXC call, then the copy of its output
    /// slices), the column pieces and string trials, the microstate kernel loop, the class
    /// folds with the class-row projection; calls counts the sweeps.
    struct ResponseSplit {
        double prologue = 0.0, strings = 0.0, xc_eval = 0.0, xc_copy = 0.0, pieces = 0.0, kernel = 0.0,
               project = 0.0;
        int calls = 0;
    };
    const ResponseSplit& response_split() const { return rx_split_; }
    void reset_response_split() { rx_split_ = ResponseSplit(); }

    /// Occupied MO rows of the class-weighted f_xc response of every column, grid-direct:
    /// with V^{c,s}_L = f_xc[rho_L] applied to the column's trial density (ResponseColumn),
    ///   rows[c][u][:]       = (Ca^T sum_L (V^{c,a}_L + V^{c,b}_L) Ca)[u][:]              u < Ncore
    ///   rows[c][Ncore+i][:] = (Ca^T sum_L (N^a_{L,i} V^{c,a}_L + N^b_{L,i} V^{c,b}_L) Ca)[Ncore+i][:]
    /// over the occupied window [window.lo, window.lo + window.n): rows[c] is allocated
    /// window.n x nmo, its row r the occupied MO window.lo + r, and only the CY_occ columns
    /// of the window enter the trial densities (the caller keeps the others zero). Kernel
    /// slices come from memo (may be null or partial); the rest are evaluated per block.
    /// LDA/GGA/MGGA; throws for VV10. Adds its phases to response_split().
    void compute_Vx_microstates_mo(const MicrostateSet& set, const std::vector<ResponseColumn>& cols,
                                   const MicrostateKernelMemo* memo, std::vector<SharedMatrix>& rows,
                                   OccupiedWindow window = {0, -1});

    /// Divides the functional into its exchange and correlation parts
    /// (SuperFunctional::split_xc) on the first call; later calls return at once. After it,
    /// split_exchange() tells whether x_functional_ / c_functional_ are set, and
    /// xc_split_description() names the parts or the reason the functional stays whole.
    void xc_split();
    bool split_exchange() const { return x_functional_ != nullptr; }
    const std::string& xc_split_description() const { return xc_split_description_; }

    void print_header() const override;

   protected:
    MoSweepSplit mo_split_;
    GradientSplit gx_split_;
    ResponseSplit rx_split_;
    MicrostateChiCache chi_cache_;
    /// The chi cache when it serves set's basis at window n_p, else null.
    MicrostateChiCache* chi_cache_for(const MicrostateSet& set, int n_p);

    /// Exchange and correlation halves of functional_, both null when it does not split or
    /// has no exchange component.
    std::shared_ptr<SuperFunctional> x_functional_, c_functional_;
    bool xc_split_done_ = false;
    std::string xc_split_description_;
};
}
#endif
