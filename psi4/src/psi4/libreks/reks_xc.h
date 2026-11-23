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
#include "psi4/libmints/typedefs.h"

#include <map>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace psi {
class BasisSet;
class DFTGrid;
class Options;
class PointFunctions;
class SuperFunctional;
class VBase;
namespace vmicro {
struct ExchangeStrings;
struct CoreRowWork;

/// Batched functional inputs and the worker of one thread at derivative level deriv;
/// the clock accumulates the wall time of its functional calls and output copies. An
/// unpolarized functional reads the total-density inputs RHO_A, GAMMA_AA, TAU_A only.
struct KernelWorker {
    std::map<std::string, SharedVector> bin;
    std::shared_ptr<SuperFunctional> worker;
    double t_functional = 0.0;
    double t_copy = 0.0;
    inline void build(SuperFunctional& functional, int ansatz, int deriv, int bpts);
    void reset_clock() {
        t_functional = 0.0;
        t_copy = 0.0;
    }
};
}  // namespace vmicro

namespace reks {
namespace studio {
struct Cassette;
}  // namespace studio
namespace xc {

/// Microstates over one MO basis: Ca (nbf x nmo), core columns [0, Ncore) occupied in
/// both spins, active columns [Ncore, Ncore+nact) occupied per string; occ_a[L] / occ_b[L]
/// are the 0/1 occupations of the nact active orbitals.
struct MicrostateSet {
    SharedMatrix Ca;
    int Ncore = 0;
    int nact = 0;
    std::vector<std::vector<double>> occ_a, occ_b;
};

/// The set over a cassette's global L space [0, n_total_microstates): microstate L of
/// the set has the alpha / beta occupations of cassette.microstate(L) on its nact active
/// orbitals.
MicrostateSet cassette_microstate_set(const studio::Cassette& cassette, SharedMatrix Ca, int Ncore, int nact);

/// One output column of MicrostateXC::compute_response. Its trial density for set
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

/// Per-point functional values at the base densities of distinct occupation-string pairs,
/// width doubles per point, one block-major record per canonical key: key (occ_a, occ_b)
/// over the n_p occupied columns with occ_a <= occ_b lexicographically. Value f of a
/// block's points sits at record(m) + block_offset[Q] + f x npoints.
struct MemoTable {
    int width = 0;
    /// Record offset of each grid block: width x (points before the block).
    std::vector<size_t> block_offset;
    std::map<std::pair<std::vector<double>, std::vector<double>>, int> key_index;
    /// n x record_doubles; uninitialized, every element read is written by compute_patterns first.
    studio::UninitVector<double> values;
    size_t record_doubles = 0;
    int n = 0;
    double* record(int m) { return values.data() + (size_t)m * record_doubles; }
    const double* record(int m) const { return values.data() + (size_t)m * record_doubles; }
    /// Record of the (possibly mirrored) key, or -1 when it is not stored; swapped
    /// reports whether the stored orientation is the mirror of (occ_a, occ_b).
    int find(const std::vector<double>& occ_a, const std::vector<double>& occ_b, bool& swapped) const;
};

/// Functional values of the post-SCF microstate sweeps on one MO basis, one record per key
/// in kernel: the f_xc slices (vmicro::KernelSlice order; the mirror pair reads them through
/// vmicro::kernel_slice_mirror; V_GAMMA_AA/AB/BB are slices 3-5), at the extended width
/// (memo_record_width) followed by the first derivatives V_RHO_A, V_RHO_B[, V_TAU_A,
/// V_TAU_B] (the mirror pair reads each pair with A and B exchanged).
struct MicrostateKernelMemo {
    size_t total_points = 0;
    MemoTable kernel;
};

/// Doubles per point of a memo record of the ansatz: the kernel slices, with potentials
/// the appended first derivatives (memo_potential_names) as well.
int memo_record_width(int ansatz, bool potentials);
/// The first derivatives appended to an extended memo record, in record order.
std::vector<const char*> memo_potential_names(int ansatz);

/// One AO back-projection of the microstate MO sweep: V = sum_L (W_a[L] V_xc^L_alpha +
/// W_b[L] V_xc^L_beta) over the sweep's microstates (weights in sweep order).
struct MicrostateAccumulator {
    std::vector<double> W_a, W_b;
    SharedMatrix V;
};

/// One weighted potential pattern over the set microstates: W in set order (length
/// n_micro). Its output is its MO class rows (Rows), its full AO class matrices (Ao) or
/// nothing (None). carriers (Rows patterns only; null or empty: none) are aggregates
/// A^{L,s} (nact x nact, symmetric, ResponseColumn::Carrier) whose rows join the
/// pattern's active rows:
///   rows[Ncore+p][:] += 0.5 sum_{(L,s)} sum_q A^{L,s}[p][q] (Ca^T V^s_L Ca)[Ncore+q][:].
/// With energy_gradient the sweep also forms the pattern's XC energy gradient
/// (PatternGradient; the carriers do not enter it).
struct FockPattern {
    enum class Output { Rows, Ao, None };
    std::vector<double> W;
    Output output = Output::Rows;
    bool energy_gradient = false;
    const std::vector<ResponseColumn::Carrier>* carriers = nullptr;
};

/// XC energy gradients of the energy_gradient patterns of one pattern sweep:
///   G[p] = sum_L W_L dE_xc[rho_L]/dR   (natom x 3; null for a pattern without the flag)
/// from the basis-function derivatives and the rigid translation of every point with its
/// parent atom, and the integrand of its partition-weight term, sum_L W_L e_L(P) with e_L
/// the functional's energy density, over every grid point (block-major in grid order) at
/// integrand + row[p] total_points (row -1 without the flag).
struct PatternGradient {
    std::vector<SharedMatrix> G;
    std::vector<int> row;
    std::vector<double> integrand;
    size_t total_points = 0;
    /// sum_{(p, c)} c G[p] into G_t (natom x 3) and sum c I_p into I_t (total_points); a term
    /// on a pattern without the flag throws.
    void combine(const std::vector<std::pair<int, double>>& coef, SharedMatrix& G_t, std::vector<double>& I_t) const;
};

/// Output of MicrostateXC::compute_patterns. For an Ao pattern p, ao[p] are the (1 + nact)
/// nbf x nbf AO XC class matrices: [0] = sum_L W_L (V^a_L + V^b_L), [1+i] = sum_L W_L
/// (n^a_{L,i} V^a_L + n^b_{L,i} V^b_L); for a Rows pattern rows[p] (n_p x nmo) are the MO
/// class rows
///   rows[p][c][:]       = (Ca^T [0] Ca)[c][:]                 c < Ncore
///   rows[p][Ncore+i][:] = (Ca^T [1+i] Ca)[Ncore+i][:] + the carrier rows (FockPattern).
/// memo holds the records of the keys that fit the budget (null when it holds none);
/// energy the energy gradients.
struct PatternResult {
    std::vector<std::vector<SharedMatrix>> ao;
    std::vector<SharedMatrix> rows;
    std::shared_ptr<MicrostateKernelMemo> memo;
    PatternGradient energy;
    /// Key batches of the sweep, canonical keys, carriers over all patterns and their
    /// nonzero entries p <= q.
    int batches = 0;
    int keys = 0;
    size_t carriers = 0;
    size_t carrier_nnz = 0;
    /// Wall time of the sweep's block phases summed over threads (seconds): the
    /// prologue (collocation, chi, string densities), the functional at second
    /// (memo keys) and first (on-the-fly keys) derivative level, the exchange part
    /// per string when it is split off, the copies of the outputs into the memo
    /// slabs and the eval slab (with the exchange add-ins), the coefficient table S,
    /// the class-coefficient DGEMM acc = CW S, the full AO class matrices, the point
    /// tables of the MO rows, and their AO products with the scatter and the MO
    /// projection after the sweep; grad the energy gradients (weight integrands, core
    /// tables, contractions and binning).
    struct Split {
        double prologue = 0.0, strings = 0.0, xc_d2 = 0.0, xc_d1 = 0.0, xc_x = 0.0, copy = 0.0, coef = 0.0,
               cw = 0.0, ao = 0.0, rows = 0.0, proj = 0.0, grad = 0.0;
    } split;
};

/// One target of MicrostateXC::compute_gradient: when resp is set, the XC response
/// sum_{L,s} d/dR tr(R^{s}_L V_xc^s[rho_L]) of the column's trial densities
/// (ResponseColumn, carriers with A = 0.5 w symmetric); integrand (null: none) is a
/// partition-weight integrand over every grid point (block-major in grid order) whose
/// weight term joins the target's (the energy term's, PatternGradient).
struct GradientTarget {
    const ResponseColumn* resp = nullptr;
    const double* integrand = nullptr;
};

/// Budgets of a pattern sweep from the free memory at call time (the memory limit less
/// the resident set), in doubles: the memo up to half of it, the per-thread key tables of
/// MicrostateXC::compute_patterns up to a sixteenth.
struct SweepBudget {
    size_t memo_doubles = 0;
    size_t key_doubles = 0;
};
SweepBudget sweep_budget();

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

/// Grid-direct spin-polarized XC of REKS microstates over a host RV potential: the grid
/// (one reference held here, so it outlives the host's finalize), the host's point
/// workers with their collocation cache, the host functional's spin-polarized twin and
/// its exchange/correlation split. C1 only; GRAC and VV10 are refused.
class MicrostateXC {
   public:
    /// host: an initialized RV. v2_rho_cutoff from DFT_V2_RHO_CUTOFF when set, else the
    /// functional's density tolerance.
    MicrostateXC(std::shared_ptr<VBase> host, Options& options);
    ~MicrostateXC();

    /// Releases the per-thread scratch of the SCF and class-row sweeps while the grid
    /// and the point workers stay for the gradient sweep.
    void release_sweep_scratch();

    /// Grid-direct microstate XC. For K microstates sharing the MO basis Ca_full
    /// (all nmo columns), computes WITHOUT materializing a per-microstate AO V_xc:
    ///   - E_xc[L], tr_a[L]=tr(rho^L_a V_xc^L_a), tr_b[L]   (self-trace, grid form);
    ///   - arows_{a,b}[L] [n_active x mo_width]: active MO rows of C^T V_xc^L C over the
    ///     MO column window [mo_lo, mo_lo + mo_width), mo_width taken from the arows;
    ///   - acc[p].V [nbf x nbf]: the AO back-projection sum_L (W_a[L] V_xc^L_alpha +
    ///     W_b[L] V_xc^L_beta) of every accumulator, zeroed here; an empty list drops the
    ///     chain;
    ///   - grid_electrons() = quadrature integral of the C_L-weighted total density.
    /// occ_alpha/occ_beta cover the first n_p = Ncore+n_active columns; the active orbitals
    /// are contiguous (active_mo[i] = Ncore+i). Adds its phases to mo_sweep_split().
    void compute_mo(SharedMatrix Ca_full, int Ncore, int n_active, const std::vector<int>& active_mo,
                    const std::vector<std::vector<double>>& occ_alpha,
                    const std::vector<std::vector<double>>& occ_beta, const std::vector<double>& C_L,
                    std::vector<SharedMatrix>& arows_a, std::vector<SharedMatrix>& arows_b,
                    std::vector<double>& tr_a, std::vector<double>& tr_b, std::vector<double>& E_xc,
                    std::vector<MicrostateAccumulator>& acc, int mo_lo = 0);

    /// Quadrature integral of the C_L-weighted total density of the last compute_mo;
    /// empty before the first.
    std::optional<double> grid_electrons() const { return grid_electrons_; }

    /// Wall time of the microstate MO sweep's block phases summed over threads and over
    /// every call since the last reset (seconds): the prologue (collocation, chi, string
    /// densities), the exchange per string when it is split off, the functional per
    /// microstate chunk (inputs packed, exchange added in), the microstate loop (traces,
    /// the weighted-AO potential of every channel slice with its point coefficients and
    /// the E1 accumulation), the row GEMMs with their scatter (flush; scatter is the part
    /// of it that adds the rows onto the global-AO accumulators under the microstate
    /// locks), the meta-GGA tau rows, the E1 back-projection of the accumulators; proj
    /// is the wall time of the MO projection after the sweep, and calls counts the sweeps.
    struct MoSweepSplit {
        double prologue = 0.0, xc_x = 0.0, xc_d1 = 0.0, tap = 0.0, flush = 0.0, scatter = 0.0, meta = 0.0,
               e1 = 0.0, proj = 0.0;
        int calls = 0;
    };
    const MoSweepSplit& mo_sweep_split() const { return mo_split_; }
    void reset_mo_sweep_split() { mo_split_ = MoSweepSplit(); }

    /// AO class matrices or MO class rows (PatternResult) of weighted potential patterns
    /// over the set microstates, grid-direct, with V^s_L = V_xc^s[rho_L]. The functional
    /// is evaluated once per canonical key. Keys run in batches (memo keys, other keys of
    /// patterns without carriers, then the rest) inside one block-outer sweep; the
    /// per-thread functional and coefficient tables hold as many keys as key_budget_doubles
    /// allows (at least one) after the class weights of all batches, which are charged at
    /// no more than half of it. When they exceed that half, the batches run as consecutive
    /// groups whose class weights fit, one sweep each.
    /// Memo, within memo_budget_doubles: one record of the canonical keys of the
    /// microstates with memo_key_of_L > 0, higher value first (a key takes the highest of
    /// its microstates), set order within a value. With energy_gradient patterns the
    /// records take the extended width (memo_record_width) when every such key fits at it,
    /// else the kernel slices alone. Keys without a record are evaluated at
    /// first-derivative level only. The energy_gradient patterns get their energy
    /// gradients (PatternResult::energy) from the same class coefficients, the sweep's
    /// collocation then at hessian level (GGA / meta-GGA; gradient level for LDA).
    /// LDA/GGA/MGGA; throws for VV10 and GRAC. Prints one summary line for the memo and
    /// the batches.
    PatternResult compute_patterns(const MicrostateSet& set, const std::vector<FockPattern>& patterns,
                                   const std::vector<char>& memo_key_of_L, size_t memo_budget_doubles,
                                   size_t key_budget_doubles);

    /// Post-SCF functional-value memo (PatternResult::memo).
    void set_kernel_memo(std::shared_ptr<MicrostateKernelMemo> memo) { kernel_memo_ = std::move(memo); }
    const std::shared_ptr<MicrostateKernelMemo>& kernel_memo() const { return kernel_memo_; }

    /// Wall time of the gradient sweep's block phases summed over threads (seconds):
    /// the prologue (collocation at hessian level, chi), the string densities, the
    /// functional at first and second derivative level, the exchange part per string
    /// when it is split off, the response terms over the responding pairs (with the GGA
    /// vectors of their potentials), the carrier products, trial densities, matrices and
    /// rows, the class folds with the per-target contractions and binning, and the
    /// partition-weight response.
    struct GradientSplit {
        double prologue = 0.0, strings = 0.0, xc_d1 = 0.0, xc_d2 = 0.0, xc_x = 0.0, response = 0.0,
               carriers = 0.0, contract = 0.0, weights = 0.0;
    };
    const GradientSplit& gradient_split() const { return gx_split_; }

    /// XC response gradient (natom x 3) of every target in ONE block-outer sweep over the
    /// grid: basis-function derivatives plus the grid response (partition-weight
    /// derivatives and rigid translation of every point with its parent atom) of the
    /// response terms for LDA/GGA/MGGA, and the partition-weight term of every target's
    /// integrand. Only the keys some target responds on are visited: a key without a memo
    /// record is evaluated at deriv 2 per block; a key with one reads its kernel slices
    /// there and its first derivatives too from an extended record, from a deriv-1 call
    /// otherwise (memo may be null or partial). Throws for VV10, GRAC and non-C1
    /// symmetry. Fills gradient_split().
    std::vector<SharedMatrix> compute_gradient(const MicrostateSet& set, const std::vector<GradientTarget>& targets,
                                               const MicrostateKernelMemo* memo);

    /// Partition-weight term (natom x 3) of every integrand (each over every grid point,
    /// block-major in grid order; null: zero), one pass over the grid.
    std::vector<SharedMatrix> weight_gradient(const std::vector<const double*>& integrands);

    /// Wall time of the response sweep's block phases summed over threads and over every
    /// call since the last reset (seconds): the prologue (collocation, chi), the string
    /// densities, the on-the-fly functional (the LibXC call, then the copy of its output
    /// slices), the column pieces, the microstate kernel loop with its class folds, the
    /// class-row projection; calls counts the sweeps.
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
    void compute_response(const MicrostateSet& set, const std::vector<ResponseColumn>& cols,
                          const MicrostateKernelMemo* memo, std::vector<SharedMatrix>& rows,
                          OccupiedWindow window = {0, -1});

    /// Reserves the chi cache of set's MO basis over the leading grid blocks whose slices
    /// fit budget_doubles (none when the first does not); a reserved cache of another
    /// basis or window is dropped.
    void reserve_chi_cache(const MicrostateSet& set, size_t budget_doubles);
    void release_chi_cache() { chi_cache_ = MicrostateChiCache(); }

    /// Whether the exchange is evaluated per spin string (x_functional_ / c_functional_
    /// set); xc_split_description() names the parts or the reason the functional stays whole.
    bool split_exchange() const { return x_functional_ != nullptr; }
    const std::string& xc_split_description() const { return xc_split_description_; }

   private:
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
            int nrow = -1;              ///< MO rows formed per microstate and spin (nact)
            int acc_w = -1;             ///< second axis of the weighted row accumulator
            int project_in_block = -1;  ///< 1 when MO window == active block
            int tap_rows = -1;          ///< 1 when the rows go through the per-slice weighted AO potential
            int n_acc = -1;             ///< AO back-projections accumulated (0 drops the E1 chain)
            bool operator==(const Shape& o) const {
                return nbf == o.nbf && nmo == o.nmo && n_p == o.n_p && nact == o.nact &&
                       n_micro == o.n_micro && n_strings == o.n_strings && max_points == o.max_points &&
                       max_functions == o.max_functions && chunk == o.chunk && ansatz == o.ansatz &&
                       num_threads == o.num_threads && nrow == o.nrow &&
                       acc_w == o.acc_w && project_in_block == o.project_in_block && tap_rows == o.tap_rows &&
                       n_acc == o.n_acc;
            }
        };
        struct Thread {
            SharedMatrix Cloc, chi, chix, chiy, chiz;
            SharedMatrix Sd, TapAcc, Vloc;
            SharedMatrix SDrho, SDgx, SDgy, SDgz, SDgam, SDtau;
            /// Row staging: TAwide/M1w inside the active block, TapWide/TAwide/M1w/M2S on
            /// the Tap path, wa with Q4/phi4 (project_class_rows) or core_work (a wide row
            /// window, project_core_rows: every row of a slice reads the slice's one
            /// coefficient set, the staged slices in one batch) on the coefficient path;
            /// M3 the meta-GGA tau rows, Vcof the point coefficients of every slice, E1cof
            /// the weighted point coefficient sums of every accumulator (ncof rows each)
            /// that the E1 back-projection reads.
            SharedMatrix TapWide, TAwide, M1w, M2S, Q4, phi4, wa, M3, Vcof, E1cof;
            std::shared_ptr<vmicro::CoreRowWork> core_work;
            vmicro::KernelWorker kw;
            /// With the exchange split off (split_exchange): the exchange worker of the
            /// strings and their per-block exchange table; xstrings is null when the
            /// functional is evaluated whole per microstate.
            vmicro::KernelWorker kw_x;
            std::shared_ptr<vmicro::ExchangeStrings> xstrings;
            /// Per-microstate scalars, and per accumulator the weighted meta-GGA v_tau w
            /// of the block (n_acc rows of max_points).
            std::vector<double> trA, trB, exc, stau;
        };
        Shape shape;
        std::vector<Thread> threads;
        /// Pass-level scratch shared by every thread: wa_a_all/wa_b_all the weighted-AO
        /// rows per spin of one pass's microstates (one lock per microstate on write);
        /// proj the MO-projection buffer of that pass.
        std::vector<double> wa_a_all, wa_b_all, proj;
    };

    using Doubles = studio::UninitVector<double>;

    /// Per-thread buffers of the response and pattern sweeps, rebuilt only when Shape
    /// changes. Doubles buffers are uninitialized: the sweep writes every element
    /// before it reads it.
    struct ResponseScratch {
        struct Shape {
            int sweep = -1;      ///< 0: f_xc response columns, 1: potential patterns
            int nbf = -1;
            int nmo = -1;
            int n_p = -1;
            int nact = -1;
            int n_micro = -1;
            int n_strings = -1;
            int ncols = -1;      ///< response columns, or the class-weight rows of all patterns (pattern sweep)
            int n_eval = -1;     ///< keys evaluated on the fly per block (response: f_xc; patterns: first
                                 ///< derivatives, per key batch)
            int chunk = -1;      ///< keys per batched call of the on-the-fly worker; 0 when n_eval == 0
            int n_memo = -1;     ///< pattern sweep: memo keys evaluated at deriv 2 per block and key batch
            int chunk_memo = -1; ///< keys per batched call of the memo worker; 0 when n_memo == 0
            int n_keys = -1;     ///< pattern sweep: keys of one key batch (sizes the eval slab and S)
            int n_ao = -1;       ///< pattern sweep: patterns with full AO matrices (sizes the projection work)
            int n_slots = -1;    ///< response sweep: carrier slots of one microstate range
            int n_rows = -1;     ///< pattern sweep: MO rows of one row pattern (n_p); 0 when none asks for rows
            int win_lo = -1;     ///< response sweep: first occupied MO of the window (OccupiedWindow)
            int win_n = -1;      ///< response sweep: occupied MOs in the window
            int n_grad = -1;     ///< pattern sweep: energy_gradient patterns (sizes the gradient work)
            int natom = -1;
            int max_points = -1;
            int max_functions = -1;
            int ansatz = -1;
            int num_threads = -1;
            bool operator==(const Shape& o) const {
                return sweep == o.sweep && nbf == o.nbf && nmo == o.nmo && n_p == o.n_p && nact == o.nact &&
                       n_micro == o.n_micro && n_strings == o.n_strings && ncols == o.ncols &&
                       n_eval == o.n_eval && chunk == o.chunk && n_memo == o.n_memo &&
                       chunk_memo == o.chunk_memo && n_keys == o.n_keys && n_ao == o.n_ao && n_slots == o.n_slots &&
                       n_rows == o.n_rows && win_lo == o.win_lo && win_n == o.win_n && n_grad == o.n_grad &&
                       natom == o.natom && max_points == o.max_points && max_functions == o.max_functions &&
                       ansatz == o.ansatz && num_threads == o.num_threads;
            }
        };
        struct Thread {
            /// MO values of the occupied window on the block when the chi cache does not
            /// hold it: chi4 [nb][max_points][n_p] (value, x, y, z), chi_rows its nb
            /// max_points row pointers, re-pointed per block (vmicro::chi_rows); nb the
            /// basis channels (1 or 4).
            SharedMatrix Cloc;
            Doubles chi4;
            std::vector<double*> chi_rows;
            /// Response sweep: lam = phi CY_occ of every column over the occupied window
            /// (win_n columns) with its gradient, the columns side by side: ClocY
            /// max_functions x (ncols win_n), lam4 [nb][max_points][ncols win_n] with its
            /// row pointers.
            SharedMatrix ClocY;
            Doubles lam4;
            std::vector<double*> lam_rows;
            SharedMatrix SDrho, SDgx, SDgy, SDgz, SDgam, SDtau;
            /// Row projections. A wide LDA/GGA core (vmicro::shared_core_rows over the core
            /// rows of the window) goes through project_core_rows (core_work: the sets of
            /// a call in one batch) and only the active rows through the point tables Q4
            /// (nb max_points) x (ncols x active rows) of the response sweep, x n_rows of
            /// one pattern in the pattern sweep; a narrow core sends every row through
            /// Q4. wa collects the rows over the local AO index, ncols win_n (response
            /// sweep) or n_rows (pattern sweep) of them. Pattern sweep: phi4 (nb
            /// max_points) x max_functions, the block's basis values stacked along the
            /// points (vmicro::stack_basis_values) for one product per row projection.
            std::shared_ptr<vmicro::CoreRowWork> core_work;
            SharedMatrix Q4, wa, phi4;
            /// Response sweep: trial-density pieces per column [ncols][1+nact][ng][max_points]
            /// and class potentials of the same shape; pattern sweep: the class-weighted
            /// coefficient sets of every pattern summed over the key batches of a block
            /// [ncols][ng][max_points]. ng: coefficient channels (1, 4, or 5 with the
            /// meta-GGA tau channel).
            Doubles pieces, acc;
            /// Response sweep: one (L, column) pair's trial densities [2][ng][max_points]
            /// (alpha, beta) assembled from the column's pieces, the beta kernel output of the
            /// pair [ng][max_points] before its class fold; per column over a run of
            /// microstates with one alpha string, the string's unscaled trial density srun and
            /// the alpha kernel output orun summed over the run [ncols][ng][max_points]; the
            /// quadrature weight screened for one microstate [max_points], the packed active
            /// products of the block [nact (nact + 1) / 2][ng][npoints] and the carrier trial
            /// densities of one microstate range [n_slots][ng][npoints].
            Doubles trial, out, srun, orun, w_eff, xcar, tcar;
            /// Functional values of the keys on the current block: response sweep
            /// [n_eval][nslices][npoints] (kernel slices), pattern sweep
            /// [n_keys][ne][npoints] (first derivatives of the key batch).
            Doubles eval_slab;
            vmicro::KernelWorker kw;
            /// Pattern sweep: the deriv-2 worker of the memo keys, the point-coefficient
            /// table S [(key, spin)][ng][max_points] of the key batch and the AO projection
            /// work (T npoints x nlocal: the tap rows of the DSYR2K, then the add_tau_ao
            /// rows of the meta-GGA tau term; Vloc nlocal x nlocal). The full AO class
            /// matrices belong to the result, shared by the threads under one lock per matrix.
            vmicro::KernelWorker kw_memo;
            /// Pattern sweep with the exchange split off (split_exchange): the exchange
            /// worker of the strings and their per-block exchange table; xstrings is null
            /// when the functional is evaluated whole per key.
            vmicro::KernelWorker kw_x;
            std::shared_ptr<vmicro::ExchangeStrings> xstrings;
            Doubles S;
            SharedMatrix T, Vloc;
            /// Pattern sweep with energy gradients: the orbital rows TA, Q, the AO rows U1,
            /// T2, the block's core tables K (null without core orbitals), the bin column sums,
            /// the integrands of one key batch's energy_gradient patterns Ib [n_grad][max_points]
            /// and the thread's gradient of every energy_gradient pattern (natom x 3).
            SharedMatrix TA, Q, U1, T2, K;
            Doubles colsum, Ib;
            std::vector<SharedMatrix> G;
        };
        Shape shape;
        std::vector<Thread> threads;
    };
    /// Rebuilds rx_scratch_ for shape when it differs from the retained one.
    void build_response_scratch(const ResponseScratch::Shape& shape);

    /// Per-thread buffers of the gradient sweep, rebuilt only when Shape changes.
    /// Doubles buffers are uninitialized: the sweep writes every element before it
    /// reads it.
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
            int n_slots = -1;    ///< carrier slots of one microstate range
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
            /// hold it: chi4 [nb][max_points][n_p], chi_rows its row pointers (as in
            /// ResponseScratch::Thread).
            SharedMatrix Cloc;
            Doubles chi4;
            std::vector<double*> chi_rows;
            /// Response columns on the block, the responding targets side by side: ClocY
            /// max_functions x (n_resp n_p), lam4 = phi ClocY with its gradient
            /// [nb][max_points][n_resp n_p] and its row pointers.
            SharedMatrix ClocY;
            Doubles lam4;
            std::vector<double*> lam_rows;
            SharedMatrix SDrho, SDgx, SDgy, SDgz, SDgam, SDtau;
            /// Functional values per canonical pair on the block: vals1 [n_d1][npot][npoints]
            /// holds the first derivatives of the deriv-1 pairs not among the kernel slices
            /// (memo_potential_names), vals2 [n_d2][width][npoints] the deriv-2 pairs' values
            /// in the extended memo record layout.
            Doubles vals1, vals2;
            /// GGA vectors of one microstate's potentials per spin (potential_gradient_vectors):
            /// [2][3][max_points].
            Doubles vec1;
            /// Response pieces per responding target [n_resp][1+nact][ng][max_points], one
            /// (target, L) trial density built from them [2][ng][max_points], its coefficients
            /// (sD^a, sD^b, vD^a, vD^b, zkI[, tD^a, tD^b]) [9 or 11][max_points]; the packed
            /// active products of the block [npk][ng][npoints] (npk = nact (nact + 1) / 2), the carrier slots of
            /// one microstate range [n_slots][ng][npoints] (trial density, then coefficient
            /// row), the carrier matrices of one target [ng][npoints][npk] and the coefficient
            /// rows of one microstate [2][ng][npoints]; ng the coefficient channels (1, 4, or 5
            /// with t).
            Doubles pieces, trial, rcoef, xcar, tcar, mcar, fcar;
            /// Over a run of microstates with one alpha string, per responding target: its
            /// unscaled trial density srun [n_resp][ng][max_points], and the alpha parts summed
            /// over the run of the base-density family drun and of the response-density family
            /// prun [n_resp][ng][max_points].
            Doubles srun, drun, prun;
            /// Class accumulators per responding target: base-density family accD [n_resp]
            /// [1+nact][ng][max_points], response-density family accP [n_resp][1+nact][ng]
            /// [max_points]; carrier rows R [n_resp][max_points][nact] and R2
            /// [n_resp][3][max_points][nact]; partition-weight integrand per target
            /// [ntargets][max_points].
            Doubles accD, accP, R, R2, I;
            /// Per-target contraction work: term-1 factors and U, term-2 stacks and T2; the
            /// block's core tables K0, Kd (null without core orbitals).
            SharedMatrix TA, tC, U1, Q, Q2, T2, K;
            Doubles colsum, dw;
            std::vector<SharedMatrix> G;
            /// The deriv-1 worker of the pairs (memoized or without response) and the
            /// deriv-2 worker of the pairs whose kernel slices no memo slab provides.
            vmicro::KernelWorker kw_d1, kw_d2;
            /// With the exchange split off (split_exchange): the exchange worker of the
            /// strings and their per-block exchange table; xstrings is null when the
            /// functional is evaluated whole per key.
            vmicro::KernelWorker kw_x;
            std::shared_ptr<vmicro::ExchangeStrings> xstrings;
        };
        Shape shape;
        std::vector<Thread> threads;
    };

    /// The chi cache when it serves set's basis at window n_p, else null.
    MicrostateChiCache* chi_cache_for(const MicrostateSet& set, int n_p);

    /// The host owns the collocation cache the point workers read.
    std::shared_ptr<VBase> host_;
    std::shared_ptr<BasisSet> primary_;
    std::shared_ptr<DFTGrid> grid_;
    /// The host's per-thread point workers.
    std::vector<std::shared_ptr<PointFunctions>> point_workers_;
    /// Spin-polarized twin of the host functional.
    std::shared_ptr<SuperFunctional> functional_;
    /// Exchange and correlation halves of functional_, both null when it does not split or
    /// has no exchange component.
    std::shared_ptr<SuperFunctional> x_functional_, c_functional_;
    std::string xc_split_description_;
    int num_threads_ = 1;
    int nbf_ = 0;
    /// Rho threshold of the second-derivative terms.
    double v2_rho_cutoff_ = 0.0;

    MicrostateScratch ms_scratch_;
    ResponseScratch rx_scratch_;
    GradientScratch gx_scratch_;
    MicrostateChiCache chi_cache_;
    std::shared_ptr<MicrostateKernelMemo> kernel_memo_;
    MoSweepSplit mo_split_;
    GradientSplit gx_split_;
    ResponseSplit rx_split_;
    std::optional<double> grid_electrons_;
};

}  // namespace xc
}  // namespace reks
}  // namespace psi
