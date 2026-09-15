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
    /// 2^-0.5 Dx[i] for each input spin case and returns **half** the α component of the output.
    /// The singlet flag controls whether to assume singlet spin-integration (β components
    /// are the α components) or triplet (β components are -α components)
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
            int acc_w = -1;      ///< second axis of the weighted active-row accumulator
            int project_in_block = -1;  ///< 1 when MO window == active block; TapWide is then one slice wide, not several
            bool operator==(const Shape& o) const {
                return nbf == o.nbf && nmo == o.nmo && n_p == o.n_p && nact == o.nact &&
                       n_micro == o.n_micro && n_strings == o.n_strings && max_points == o.max_points &&
                       max_functions == o.max_functions && chunk == o.chunk && ansatz == o.ansatz &&
                       num_threads == o.num_threads && need_diag == o.need_diag &&
                       acc_w == o.acc_w && project_in_block == o.project_in_block;
            }
        };
        /// One thread's buffers.
        struct Thread {
            SharedMatrix Cloc, chi, chix, chiy, chiz;
            SharedMatrix Sd, TapAcc_a, TapAcc_b, Vloc, MbpT;
            SharedMatrix SDrho, SDgx, SDgy, SDgz, SDgam, SDtau;
            SharedMatrix TapWide, TAwide, M1w, M2S, M3, Vcof;
            std::map<std::string, SharedVector> bin;
            std::shared_ptr<SuperFunctional> bworker;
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

    /// Per-thread scratch of compute_Vx_microstates_mo, retained across calls and rebuilt
    /// only when Shape changes. Accumulators are zeroed per call or per block by the sweep.
    struct ResponseScratch {
        struct Shape {
            int nbf = -1;
            int nmo = -1;
            int n_p = -1;
            int nact = -1;
            int n_micro = -1;
            int n_strings = -1;
            int ncols = -1;
            int n_eval = -1;     ///< keys evaluated on the fly per block (not memoized)
            int chunk = -1;      ///< keys per batched functional call; 0 when n_eval == 0
            int max_points = -1;
            int max_functions = -1;
            int ansatz = -1;
            int num_threads = -1;
            bool operator==(const Shape& o) const {
                return nbf == o.nbf && nmo == o.nmo && n_p == o.n_p && nact == o.nact &&
                       n_micro == o.n_micro && n_strings == o.n_strings && ncols == o.ncols &&
                       n_eval == o.n_eval && chunk == o.chunk && max_points == o.max_points &&
                       max_functions == o.max_functions && ansatz == o.ansatz &&
                       num_threads == o.num_threads;
            }
        };
        struct Thread {
            SharedMatrix Cloc, chi, chix, chiy, chiz;
            SharedMatrix ClocY, lam, lamx, lamy, lamz;
            SharedMatrix SDrho, SDgx, SDgy, SDgz, SDgam;
            SharedMatrix Q0, Qx, Qy, Qz, wa;
            /// Trial-density pieces and class potentials per column: [ncols][1+nact][4][max_points].
            std::vector<double> pieces, acc;
            /// One (L, column) pair's trial densities, gamma contractions and coefficients.
            std::vector<double> trial, coef;
            /// Kernel slices of the on-the-fly keys on the current block: [n_eval][nslices][npoints].
            std::vector<double> eval_slab;
            std::map<std::string, SharedVector> bin;
            std::shared_ptr<SuperFunctional> bworker;
            /// Weighted-AO occupied rows per column: [ncols][n_p][nbf].
            std::vector<double> wrows;
        };
        Shape shape;
        std::vector<Thread> threads;
    };
    ResponseScratch rx_scratch_;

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
            int n_keys = -1;
            int ntargets = -1;
            int n_resp = -1;     ///< targets carrying a response column
            int chunk = -1;      ///< keys per batched functional call
            int max_points = -1;
            int max_functions = -1;
            int ansatz = -1;
            int fderiv = -1;     ///< functional derivative level (2 when any target responds)
            int num_threads = -1;
            int natom = -1;
            bool operator==(const Shape& o) const {
                return nbf == o.nbf && nmo == o.nmo && n_p == o.n_p && nact == o.nact &&
                       n_micro == o.n_micro && n_strings == o.n_strings && n_keys == o.n_keys &&
                       ntargets == o.ntargets && n_resp == o.n_resp && chunk == o.chunk &&
                       max_points == o.max_points && max_functions == o.max_functions &&
                       ansatz == o.ansatz && fderiv == o.fderiv && num_threads == o.num_threads &&
                       natom == o.natom;
            }
        };
        struct Thread {
            SharedMatrix Cloc, chi, chix, chiy, chiz;
            /// Response columns on the block, one per responding target: local CY_occ and
            /// lam = phi CY_occ with its gradient.
            std::vector<SharedMatrix> ClocY, lam, lamx, lamy, lamz;
            SharedMatrix SDrho, SDgx, SDgy, SDgz, SDgam, SDtau;
            /// Functional values per key on the block [n_keys][nval][npoints]: the first
            /// derivatives, then (at fderiv 2) the kernel slices in KernelSlice order.
            std::vector<double> vals_slab;
            /// Energy-term GGA vectors of one microstate per spin: [2][3][max_points].
            std::vector<double> vec1;
            /// Response pieces per responding target [n_resp][1+nact][4][max_points], one
            /// (target, L) trial density [8][max_points], its coefficients [9][max_points].
            std::vector<double> pieces, trial, rcoef;
            /// Class accumulators: base-density family per target [ntargets][1+nact][ngD][max_points],
            /// response-density family per responding target [n_resp][1+nact][4][max_points],
            /// carrier factors [n_resp][max_points][nact] and [n_resp][3][max_points][nact],
            /// partition-weight integrand per target [ntargets][max_points].
            std::vector<double> accD, accP, R, R2, I;
            /// Per-target contraction work: term-1 factors and U, term-2 stacks and T2.
            SharedMatrix TA, tC, U1, Q, Q2, T2;
            std::vector<double> colsum, dw;
            std::vector<SharedMatrix> G;
            std::map<std::string, SharedVector> bin;
            std::shared_ptr<SuperFunctional> bworker;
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
    ///   - diag_{a,b}[L]  [nmo]: diagonal of C^T V_xc^L C, only when need_diag; left
    ///     empty otherwise;
    ///   - V_acc_{a,b} [nbf x nbf]: ONE C_L-weighted AO back-projection Sum_L C_L V_xc^L_{a,b},
    ///     skipped entirely when the pair is null;
    ///   - quad_values_["RHO_A"/"RHO_B"] = quadrature integral of the C_L-weighted
    ///     total density (grid-electron diagnostic, closed-shell RHO convention).
    /// occ over the first n_p = Ncore+n_active columns (active contiguous: active_mo[i]=Ncore+i).
    /// Vfull_a/Vfull_b (optional): per-L FULL AO V_xc^L into caller-allocated
    /// nbf x nbf matrices (LDA/GGA only; throws for MGGA).
    void compute_V_microstates_mo(SharedMatrix Ca_full,
                                  int Ncore, int n_active,
                                  const std::vector<int>& active_mo,
                                  const std::vector<std::vector<double>>& occ_alpha,
                                  const std::vector<std::vector<double>>& occ_beta,
                                  const std::vector<double>& C_L,
                                  std::vector<SharedMatrix>& arows_a,
                                  std::vector<SharedMatrix>& arows_b,
                                  std::vector<std::vector<double>>& diag_a,
                                  std::vector<std::vector<double>>& diag_b,
                                  std::vector<double>& tr_a,
                                  std::vector<double>& tr_b,
                                  std::vector<double>& E_xc,
                                  SharedMatrix V_acc_a,
                                  SharedMatrix V_acc_b,
                                  bool need_diag,
                                  int mo_lo = 0,
                                  std::vector<SharedMatrix>* Vfull_a = nullptr,
                                  std::vector<SharedMatrix>* Vfull_b = nullptr);

    /// f_xc kernel memo over the distinct (occ_a, occ_b) keys of the set, canonical keys in
    /// set order until the next slab would exceed budget_doubles; keys left out are
    /// evaluated on the fly by compute_Vx_microstates_mo. One block-outer sweep: MO values,
    /// string densities, one batched deriv-2 functional call per chunk of keys. LDA/GGA;
    /// throws for MGGA and VV10. Prints one summary line.
    std::shared_ptr<MicrostateKernelMemo> build_kernel_memo(const MicrostateSet& set, size_t budget_doubles);

    /// One target of compute_gradient_microstates_mo: the microstate-weighted XC energy
    /// gradient sum_L C_eff[L] dE_xc[rho_L]/dR and, when resp is set, the XC response
    /// sum_{L,s} d/dR tr(R^{s}_L V_xc^s[rho_L]) of the column's trial densities
    /// (ResponseColumn, carriers with A = 0.5 w symmetric). C_eff is indexed by set
    /// microstate and may be shorter than the set (missing entries are zero).
    struct GradientTarget {
        std::vector<double> C_eff;
        const ResponseColumn* resp = nullptr;
    };

    /// XC nuclear gradient (natom x 3) of every target in ONE block-outer sweep over the
    /// host grid: basis-function derivatives plus the grid response (partition-weight
    /// derivatives and rigid translation of every point with its parent atom). The
    /// energy term supports LDA/GGA/MGGA; a target with a response requires LDA/GGA.
    /// Throws for VV10 and for non-C1 symmetry.
    std::vector<SharedMatrix> compute_gradient_microstates_mo(const MicrostateSet& set,
                                                              const std::vector<GradientTarget>& targets);

    /// Occupied MO rows of the class-weighted f_xc response of every column, grid-direct:
    /// with V^{c,s}_L = f_xc[rho_L] applied to the column's trial density (ResponseColumn),
    ///   rows[c][u][:]       = (Ca^T sum_L (V^{c,a}_L + V^{c,b}_L) Ca)[u][:]              u < Ncore
    ///   rows[c][Ncore+i][:] = (Ca^T sum_L (N^a_{L,i} V^{c,a}_L + N^b_{L,i} V^{c,b}_L) Ca)[Ncore+i][:]
    /// rows[c] is allocated n_p x nmo. Kernel slices come from memo (may be null or
    /// partial); the rest are evaluated per block. LDA/GGA; throws for MGGA and VV10.
    void compute_Vx_microstates_mo(const MicrostateSet& set, const std::vector<ResponseColumn>& cols,
                                   const MicrostateKernelMemo* memo, std::vector<SharedMatrix>& rows);

    void print_header() const override;
};
}
#endif
