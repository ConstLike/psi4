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

/// SCF microstate MO sweep (MicrostateXC::compute_mo): per microstate the XC energy,
/// self-traces and MO rows of V_xc, plus weighted AO back-projections, without a
/// per-microstate AO potential.

#include "reks_xc.h"
#include "reks_xc_kernels.h"

#include "psi4/libfock/cubature.h"
#include "psi4/libfock/points.h"
#include "psi4/libfunctional/superfunctional.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/vector.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <mutex>
#include <numeric>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace psi {
namespace reks {
namespace xc {

using vmicro::CoefLayout;
using vmicro::ExchangeStrings;
using vmicro::KernelWorker;
using vmicro::MicrostateChannelSums;
using vmicro::StringDensities;
using vmicro::seconds_since;
using vmicro::accumulate_microstate_rho_channel;
using vmicro::batch_chunk;
using vmicro::build_exchange_strings;
using vmicro::build_microstate_chi;
using vmicro::evaluate_strings;
using vmicro::intern_strings;
using vmicro::pack_string_point_values;
using vmicro::project_class_rows;
using vmicro::project_core_rows;
using vmicro::stack_basis_values;

namespace {
/// Largest local basis (grid max_functions) for which compute_mo forms its MO rows
/// through the per-slice weighted AO potential rather than the point coefficients: a
/// stage of Tap rows, max_points x max_functions per slice, then still fits the
/// first-level cache.
constexpr int kTapRowsMaxFunctions = 32;
/// Bytes of weighted-AO rows (both spins) one microstate pass of compute_mo holds on the
/// shared-row path; the pass count is n_micro * row bytes / this budget.
constexpr size_t kMicrostatePassBytes = 64ull << 20;
}  // namespace

void MicrostateXC::compute_mo(SharedMatrix Ca_full, int Ncore, int n_active, const std::vector<int>& active_mo,
                              const std::vector<std::vector<double>>& occ_alpha,
                              const std::vector<std::vector<double>>& occ_beta, const std::vector<double>& C_L,
                              std::vector<SharedMatrix>& arows_a, std::vector<SharedMatrix>& arows_b,
                              std::vector<SharedMatrix>& crows_a, std::vector<SharedMatrix>& crows_b,
                              std::vector<double>& tr_a, std::vector<double>& tr_b, std::vector<double>& E_xc,
                              std::vector<MicrostateAccumulator>& acc, int mo_lo) {
    timer_on("REKS: xc mo sweep");

    const int n_micro = static_cast<int>(occ_alpha.size());
    if (n_micro == 0) { timer_off("REKS: xc mo sweep"); return; }
    if (Ca_full->nirrep() != 1) throw PSIEXCEPTION("MicrostateXC::compute_mo: symmetry not supported; REKS runs C1.");
    if (functional_->needs_grac()) throw PSIEXCEPTION("MicrostateXC::compute_mo: GRAC not supported.");

    const int nmo   = Ca_full->colspi()[0];
    const int n_p   = Ncore + n_active;        // occupied+active columns participating in rho
    const int nact  = n_active;
    const int ansatz = functional_->ansatz();
    const int max_functions = grid_->max_functions();
    const int max_points = grid_->max_points();
    if (Ca_full->rowspi()[0] != nbf_)
        throw PSIEXCEPTION("MicrostateXC::compute_mo: Ca_full row count must equal nbf.");
    // The accumulators are shared nbf x nbf AO back-projections; an empty list drops the
    // whole E1 chain.
    const int n_acc = static_cast<int>(acc.size());
    const bool want_e1 = n_acc > 0;
    for (const MicrostateAccumulator& a : acc) {
        if (!a.V || a.V->rowspi()[0] != nbf_ || a.V->colspi()[0] != nbf_)
            throw PSIEXCEPTION("MicrostateXC::compute_mo: every accumulator needs an nbf x nbf matrix.");
        if ((int)a.W_a.size() != n_micro || (int)a.W_b.size() != n_micro)
            throw PSIEXCEPTION("MicrostateXC::compute_mo: accumulator weights must be one per microstate.");
    }
    // Projection window: the arows carry MO columns [mo_lo, mo_lo + mo_width).
    const int mo_width = n_micro > 0 ? arows_a[0]->colspi()[0] : 0;
    if (mo_lo < 0 || mo_width < 0 || mo_lo + mo_width > nmo)
        throw PSIEXCEPTION("MicrostateXC::compute_mo: MO window [" + std::to_string(mo_lo) +
                           ", " + std::to_string(mo_lo + mo_width) + ") outside [0, " +
                           std::to_string(nmo) + ").");
    // project_in_block: the MO window equals the active block, so the weighted-AO rows
    // accumulate directly in the nact-wide active basis instead of the nbf_-wide AO buffer.
    const bool project_in_block = (mo_lo == Ncore && mo_width == nact);
    const int  acc_w = project_in_block ? nact : nbf_;
    // Rows outside the active block are formed either through the weighted AO potential
    // of every slice (tap_rows: Tap = a0 phi + a . grad phi per slice, two GEMMs) or
    // through the point coefficients alone (project_class_rows: one GEMM over the four
    // basis components with twice the flops, no Tap). The Tap pass is bound by the
    // bandwidth to its staged rows, which stay in the first-level cache only for a tiny
    // local basis; there its two lean GEMMs win, everywhere else the coefficient path.
    const bool tap_rows = !project_in_block && max_functions <= kTapRowsMaxFunctions;
    // Rows of C^T V C formed per microstate and spin: the active rows [Ncore, n_p), or with
    // the core rows asked for the whole occupied window [0, n_p), split at Ncore into
    // crows and arows after the MO projection.
    const bool want_crows = !crows_a.empty();
    const int r0 = want_crows ? 0 : Ncore;
    const int nrow = n_p - r0;
    // The slice coefficients carry no tau channel (the meta-GGA tau term goes through
    // meta_dir on every path), so the row projections read them at the GGA level.
    const int slice_ansatz = std::min(ansatz, 1);
    // On the coefficient path every row of a slice reads the slice's one (a0, a): a wide
    // row window takes the two-product form of project_core_rows.
    const bool shared_rows = !project_in_block && !tap_rows && vmicro::shared_core_rows(nrow, slice_ansatz);
    if (want_crows && (crows_a.size() != (size_t)n_micro || crows_b.size() != (size_t)n_micro))
        throw PSIEXCEPTION("MicrostateXC::compute_mo: crows must hold one matrix per microstate.");
    if (want_crows && project_in_block)
        throw PSIEXCEPTION("MicrostateXC::compute_mo: core rows need an MO window beyond the active block.");
    for (int L = 0; L < n_micro; ++L) {
        if ((int)occ_alpha[L].size() != n_p || (int)occ_beta[L].size() != n_p)
            throw PSIEXCEPTION("MicrostateXC::compute_mo: occupation length must equal Ncore+n_active.");
        // arows / crows are overwritten wholesale by the MO projection; they must match this
        // shape exactly.
        if (arows_a[L]->rowspi()[0] != nact || arows_a[L]->colspi()[0] != mo_width ||
            arows_b[L]->rowspi()[0] != nact || arows_b[L]->colspi()[0] != mo_width)
            throw PSIEXCEPTION("MicrostateXC::compute_mo: every arows must be "
                               "n_active x mo_width.");
        if (want_crows && (crows_a[L]->rowspi()[0] != Ncore || crows_a[L]->colspi()[0] != mo_width ||
                           crows_b[L]->rowspi()[0] != Ncore || crows_b[L]->colspi()[0] != mo_width))
            throw PSIEXCEPTION("MicrostateXC::compute_mo: every crows must be Ncore x mo_width.");
    }
    // The active-row contraction reads chi columns [Ncore, Ncore+n_active); that requires
    // the active MOs to be exactly the contiguous block after the core.
    for (int i = 0; i < n_active; ++i)
        if (active_mo[i] != Ncore + i)
            throw PSIEXCEPTION("MicrostateXC::compute_mo: active MOs must be contiguous (active_mo[i]==Ncore+i).");

    // Distinct spin strings: a channel density depends only on its occupation vector.
    // Each string's density is accumulated once per block and shared by every microstate
    // channel that carries it.
    std::vector<std::vector<double>> string_occ;
    std::vector<int> str_a, str_b;
    intern_strings(occ_alpha, occ_beta, string_occ, str_a, str_b);
    const int n_strings = static_cast<int>(string_occ.size());

    // The core columns carry the same partial sum in every string, accumulated once per block
    // and seeded into each string; that requires unit core occupations.
    for (int s = 0; s < n_strings; ++s)
        for (int i = 0; i < Ncore; ++i)
            if (string_occ[s][i] != 1.0)
                throw PSIEXCEPTION("MicrostateXC::compute_mo: core occupations must be 1.0.");
    const std::vector<double> core_occ(Ncore, 1.0);

    // Closed-shell microstate (occ_alpha==occ_beta): beta XC channel equals alpha. Compute alpha
    // only and mirror beta; skips the redundant beta Tap build and arows GEMMs.
    std::vector<char> closed_ms(n_micro);
    for (int L = 0; L < n_micro; ++L) closed_ms[L] = (str_a[L] == str_b[L]) ? 1 : 0;

    // Microstate chunk: one batched functional call and one batched active-row GEMM set per
    // chunk (up to 2 channel slices per microstate). Cap keeps per-thread Tap scratch bounded.
    int chunk = static_cast<int>((8ull << 20) / ((size_t)max_points * max_functions * 8 * 2));
    chunk = std::max(4, std::min(chunk, 32));
    chunk = std::min(chunk, n_micro);
    const int max_slices = 2 * chunk;

    // Microstate passes: the sweep runs over order[p0, p0 + pass_n), each pass holding the
    // weighted-AO rows of its own microstates only and projecting them before the next.
    // On the shared-row path (rows over the whole occupied window) a pass is sized to
    // kMicrostatePassBytes and the microstates are ordered by (str_a, str_b), so a pass
    // carries few alpha strings; every other path is one pass over all microstates.
    std::vector<int> order(n_micro);
    std::iota(order.begin(), order.end(), 0);
    int pass_n = n_micro;
    if (shared_rows) {
        std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
            return str_a[a] != str_a[b] ? str_a[a] < str_a[b] : str_b[a] < str_b[b];
        });
        const size_t row_bytes = 2 * (size_t)nrow * acc_w * sizeof(double);
        pass_n = static_cast<int>(std::max<size_t>(chunk, kMicrostatePassBytes / row_bytes / chunk * chunk));
        pass_n = std::min(pass_n, n_micro);
    }
    std::vector<int> slot(n_micro, -1);  // microstate L -> its row block in the current pass
    std::vector<int> pass_strings;       // strings carried by the current pass, ascending
    // Slices held before their row GEMMs run. The chunk above is sized for one batched
    // functional call, whose buffers scale with the point count alone; the staging
    // buffers carry nrow entries per point per slice (four of them for GGA on the
    // coefficient path), a local AO row per staged MO row and, on the Tap path, a local
    // AO row per point per slice, so their width takes its own budget. A wide row window
    // holds as many slices as the work of project_core_rows batches (the longer the
    // batch, the longer its products' long side), up to the chunk's slices.
    const size_t slice_doubles = (size_t)nrow * ((size_t)(ansatz >= 1 && !tap_rows ? 4 : 1) * max_points + max_functions)
                               + (tap_rows ? (size_t)max_points * max_functions : 0);
    int stage = shared_rows ? vmicro::CoreRowWork::sets_within(max_points, max_functions, nrow)
                            : static_cast<int>((2ull << 20) / (slice_doubles * 8));
    stage = std::max(2, std::min(stage, max_slices));
    // With the exchange split off, the functional worker of the microstates holds the
    // correlation part and the exchange of every string is evaluated once per block at
    // its symmetric point, chunk_x strings per call, and added into the microstate outputs
    // through the spin-scaling map of ExchangeStrings.
    const int chunk_x = split_exchange() ? batch_chunk(n_strings, max_points) : 0;

    for (int L = 0; L < n_micro; ++L) tr_a[L] = tr_b[L] = E_xc[L] = 0.0;
    for (MicrostateAccumulator& a : acc) a.V->zero();

    // Weighted-AO rows of one pass (already the active MO block when project_in_block),
    // reduced over threads and moved into arows / crows at the end of the pass.
    ms_scratch_.wa_a_all.assign((size_t)pass_n * nrow * acc_w, 0.0);
    ms_scratch_.wa_b_all.assign((size_t)pass_n * nrow * acc_w, 0.0);
    std::vector<double>& wa_a_all = ms_scratch_.wa_a_all;
    std::vector<double>& wa_b_all = ms_scratch_.wa_b_all;

    // MO columns the chi tensor carries: the core+active window [0, n_p) that feeds rho
    // and the active rows.
    const int nchi = n_p;
    const int bpts = chunk * max_points;
    // Tap coefficients per point: the phi multiplier and the three gradient multipliers.
    const int ncof = 4;

    MicrostateScratch::Shape shape;
    shape.nbf = nbf_;
    shape.nmo = nmo;
    shape.n_p = n_p;
    shape.nact = nact;
    shape.n_micro = n_micro;
    shape.n_strings = n_strings;
    shape.max_points = max_points;
    shape.max_functions = max_functions;
    shape.chunk = chunk;
    shape.ansatz = ansatz;
    shape.num_threads = num_threads_;
    shape.nrow = nrow;
    shape.acc_w = acc_w;
    shape.project_in_block = project_in_block ? 1 : 0;
    shape.tap_rows = tap_rows ? 1 : 0;
    shape.n_acc = n_acc;

    // Thread scratch, rebuilt only when the shape changes.
    MicrostateScratch& sc = ms_scratch_;
    if (!(sc.shape == shape)) {
        sc.threads.clear();
        sc.threads.resize(num_threads_);
        sc.shape = shape;
        for (int t = 0; t < num_threads_; ++t) {
            auto& ts = sc.threads[t];
            ts.Cloc = std::make_shared<Matrix>("Cloc", max_functions, nchi);
            ts.chi = std::make_shared<Matrix>("chi", max_points, nchi);
            // E1 back-projection: the weighted point coefficient sums of every accumulator
            // (rows ncof*p .. ncof*p+3), the weighted AO potential of one accumulator per
            // block, and its local AO block.
            if (want_e1) {
                ts.E1cof = std::make_shared<Matrix>("E1cof", n_acc * ncof, max_points);
                ts.TapAcc = std::make_shared<Matrix>("TapAcc", max_points, max_functions);
                ts.Vloc = std::make_shared<Matrix>("Vloc", max_functions, max_functions);
                if (ansatz >= 2) ts.MbpT = std::make_shared<Matrix>("MbpT", max_points, max_functions);
            }
            if (ansatz >= 1) {
                ts.chix = std::make_shared<Matrix>("chix", max_points, nchi);
                ts.chiy = std::make_shared<Matrix>("chiy", max_points, nchi);
                ts.chiz = std::make_shared<Matrix>("chiz", max_points, nchi);
            }
            if (ansatz >= 2) {
                ts.Sd = std::make_shared<Matrix>("Sd", max_points, nrow);
                // Holds either an AO-local row (nlocal) or the projected active block (nact).
                ts.M3 = std::make_shared<Matrix>("M3", nrow, std::max(max_functions, nact));
            }
            // Distinct-string channel densities (row = string): rho, grad, gamma_ss, tau. Row
            // n_strings holds the core partial sums the strings are seeded from.
            const int nsd = n_strings + 1;
            ts.SDrho = std::make_shared<Matrix>("SDrho", nsd, max_points);
            if (ansatz >= 1) {
                ts.SDgx = std::make_shared<Matrix>("SDgx", nsd, max_points);
                ts.SDgy = std::make_shared<Matrix>("SDgy", nsd, max_points);
                ts.SDgz = std::make_shared<Matrix>("SDgz", nsd, max_points);
                ts.SDgam = std::make_shared<Matrix>("SDgam", nsd, max_points);
            }
            if (ansatz >= 2) ts.SDtau = std::make_shared<Matrix>("SDtau", nsd, max_points);
            // Row per channel slice of the chunk: the four Tap coefficients (a0, ax, ay, az)
            // of each point.
            ts.Vcof = std::make_shared<Matrix>("Vcof", max_slices, ncof * max_points);
            // Staging scratch, stage slices wide. project_in_block: TAwide holds the staged
            // slices projected onto the active MO basis (slice j at column offset j*nact) and
            // M1w the active block of each from one GEMM against chi_act. tap_rows: TapWide
            // holds the staged slices' weighted AO potentials side by side in local AO
            // (slice j at column offset j*nlocal), TAwide the same slices projected onto the
            // row window, M1w/M2S the two row GEMMs. Otherwise the rows stop at the local AO
            // index (wa per staged row): a wide row window through project_core_rows
            // (core_work; every row of a slice reads the slice's one coefficient set, the
            // staged slices in one batch), a narrow one through project_class_rows (Q4 per
            // stacked point and component, phi4 the basis values stacked alike). Outside
            // the active block the rows are scattered into the global-AO wa_s(L), which
            // is multiplied by Ca after the block loop.
            if (project_in_block) {
                ts.TAwide = std::make_shared<Matrix>("TAwide", max_points, nrow * stage);
                ts.M1w = std::make_shared<Matrix>("M1w", nrow, nact * stage);
            } else if (tap_rows) {
                ts.TapWide = std::make_shared<Matrix>("TapWide", max_points, max_functions * stage);
                ts.TAwide = std::make_shared<Matrix>("TAwide", max_points, nrow * stage);
                ts.M1w = std::make_shared<Matrix>("M1w", nrow, max_functions * stage);
                ts.M2S = std::make_shared<Matrix>("M2S", nrow * stage, max_functions);
            } else if (shared_rows) {
                ts.core_work = std::make_shared<vmicro::CoreRowWork>();
                ts.core_work->allocate(max_points, max_functions, nrow);
                ts.wa = std::make_shared<Matrix>("wa", nrow * stage, max_functions);
            } else {
                const int ng = (ansatz >= 1) ? 4 : 1;
                ts.Q4 = std::make_shared<Matrix>("Q4", ng * max_points, nrow * stage);
                ts.phi4 = std::make_shared<Matrix>("phi4", ng * max_points, max_functions);
                ts.wa = std::make_shared<Matrix>("wa", nrow * stage, max_functions);
            }
            // Batched functional evaluation: one compute_functional call per chunk over stacked
            // per-microstate point slices (slot j at offset j*npoints). The workers inherit
            // the derivative level of functional_.
            {
                KernelWorker kw;
                kw.build(split_exchange() ? *c_functional_ : *functional_, ansatz, functional_->deriv(), bpts);
                ts.bin = std::move(kw.bin);
                ts.bworker = std::move(kw.worker);
            }
            if (split_exchange())
                build_exchange_strings(*x_functional_, ansatz, functional_->deriv(), n_strings, max_points, ts.bin_x,
                                       ts.bworker_x, ts.xstrings);
            ts.trA.resize(n_micro);
            ts.trB.resize(n_micro);
            ts.exc.resize(n_micro);
            // meta E1 per point, one row per accumulator
            if (ansatz >= 2 && want_e1) ts.stau.resize((size_t)n_acc * max_points);
        }
    }
    std::vector<double> nqT(num_threads_, 0.0);  // C_L-weighted quadrature electron count

    double** Ca_p = Ca_full->pointer();
    std::vector<double**> acc_p(n_acc);
    for (int p = 0; p < n_acc; ++p) acc_p[p] = acc[p].V->pointer();

    // One lock per microstate: threads scatter their block contributions straight into the
    // shared weighted-AO rows, and only same-microstate writes collide; likewise one lock
    // per accumulator for the E1 back-projection. std::mutex rather than omp_lock_t:
    // omp_lock_t is an opaque struct whose size must match the OpenMP runtime that is
    // linked, and an include path may hand this file a foreign omp.h.
    std::vector<std::mutex> wa_lock(n_micro);
    auto wa_set = [&wa_lock](int L) { wa_lock[L].lock(); };
    auto wa_unset = [&wa_lock](int L) { wa_lock[L].unlock(); };
    std::vector<std::mutex> acc_lock(n_acc);

    // MO projection of the weighted-AO rows of one pass: rows = wa Ca. The pass's wa_*_all is
    // (pass rows * nrow) x acc_w; project_in_block copies it straight into arows (already the
    // active block), otherwise a contiguous run of pass rows [k0, k0 + nk) is one GEMM against
    // Ca columns [mo_lo, mo_lo+mo_width), its flat result split across the crows (the first
    // Ncore rows of a microstate, when asked for) and arows of microstates order[p0 + k].
    sc.proj.resize(project_in_block ? 0 : (size_t)pass_n * nrow * mo_width);
    std::vector<double>& proj = sc.proj;
    auto project_run = [&](double* wa, std::vector<SharedMatrix>& arows, std::vector<SharedMatrix>& crows, int p0,
                           int k0, int nk) {
        if (nk <= 0 || mo_width <= 0) return;
        if (project_in_block) {
            for (int k = k0; k < k0 + nk; ++k)
                C_DCOPY((size_t)nact*nact, wa + (size_t)k*nact*nact, 1, arows[order[p0 + k]]->pointer()[0], 1);
            return;
        }
        C_DGEMM('N','N', nk*nrow, mo_width, nbf_, 1.0, wa + (size_t)k0*nrow*nbf_, nbf_,
                &Ca_p[0][mo_lo], nmo, 0.0, proj.data(), mo_width);
        for (int k = 0; k < nk; ++k) {
            const int L = order[p0 + k0 + k];
            double* rows = proj.data() + (size_t)k*nrow*mo_width;
            if (want_crows) C_DCOPY((size_t)Ncore*mo_width, rows, 1, crows[L]->pointer()[0], 1);
            C_DCOPY((size_t)nact*mo_width, rows + (size_t)(Ncore - r0)*mo_width, 1, arows[L]->pointer()[0], 1);
        }
    };

    std::vector<MoSweepSplit> split_t(num_threads_);
    for (int p0 = 0; p0 < n_micro; p0 += pass_n) {
        const int p1 = std::min(n_micro, p0 + pass_n);
        if (p0 > 0) {
            std::fill(wa_a_all.begin(), wa_a_all.end(), 0.0);
            std::fill(wa_b_all.begin(), wa_b_all.end(), 0.0);
        }
        pass_strings.clear();
        for (int k = p0; k < p1; ++k) {
            const int L = order[k];
            slot[L] = k - p0;
            pass_strings.push_back(str_a[L]);
            pass_strings.push_back(str_b[L]);
        }
        std::sort(pass_strings.begin(), pass_strings.end());
        pass_strings.erase(std::unique(pass_strings.begin(), pass_strings.end()), pass_strings.end());

        timer_on("REKS: xc_grid");
#pragma omp parallel num_threads(num_threads_)
        {
            int rank = 0;
#ifdef _OPENMP
            rank = omp_get_thread_num();
#endif
            auto pworker = point_workers_[rank];
            auto& ts = sc.threads[rank];
            MoSweepSplit& split = split_t[rank];

            // Per-call reset of this thread's accumulators. Every other buffer is written in full
            // before it is read, either by a beta=0 GEMM or by an explicit per-block fill.
            std::fill(ts.trA.begin(), ts.trA.end(), 0.0);
            std::fill(ts.trB.begin(), ts.trB.end(), 0.0);
            std::fill(ts.exc.begin(), ts.exc.end(), 0.0);

            auto bworker = ts.bworker;
            double** Cloc = ts.Cloc->pointer();
            double** chi  = ts.chi->pointer();
            double** chix = (ansatz >= 1) ? ts.chix->pointer() : nullptr;
            double** chiy = (ansatz >= 1) ? ts.chiy->pointer() : nullptr;
            double** chiz = (ansatz >= 1) ? ts.chiz->pointer() : nullptr;
            double** Sd   = (ansatz >= 2) ? ts.Sd->pointer() : nullptr;
            double** E1cof    = want_e1 ? ts.E1cof->pointer() : nullptr;
            double** TapAcc   = want_e1 ? ts.TapAcc->pointer() : nullptr;
            double** Vloc_p   = want_e1 ? ts.Vloc->pointer() : nullptr;
            double** MbpT     = (want_e1 && ansatz >= 2) ? ts.MbpT->pointer() : nullptr;
            double** SDrho = ts.SDrho->pointer();
            double** SDgx  = (ansatz >= 1) ? ts.SDgx->pointer() : nullptr;
            double** SDgy  = (ansatz >= 1) ? ts.SDgy->pointer() : nullptr;
            double** SDgz  = (ansatz >= 1) ? ts.SDgz->pointer() : nullptr;
            double** SDgam = (ansatz >= 1) ? ts.SDgam->pointer() : nullptr;
            double** SDtau = (ansatz >= 2) ? ts.SDtau->pointer() : nullptr;
            double** Vcof = ts.Vcof->pointer();
            const bool coef_rows = !project_in_block && !tap_rows;
            double** TapWide = tap_rows ? ts.TapWide->pointer() : nullptr;
            double** TAwide = coef_rows ? nullptr : ts.TAwide->pointer();
            double** M1w  = coef_rows ? nullptr : ts.M1w->pointer();
            double** M2S  = tap_rows ? ts.M2S->pointer() : nullptr;
            double** Q4   = (coef_rows && !shared_rows) ? ts.Q4->pointer() : nullptr;
            double** phi4 = (coef_rows && !shared_rows) ? ts.phi4->pointer() : nullptr;
            double** wa   = coef_rows ? ts.wa->pointer() : nullptr;
            double** M3   = (ansatz >= 2) ? ts.M3->pointer() : nullptr;
            const int ld_tw  = max_functions * stage;
            const int ld_taw = nrow * stage;
            const int ld_m1w = (project_in_block ? nact : max_functions) * stage;
            const int ld_m3  = std::max(max_functions, nact);
            // The Vcof rows of the staged slices as one-class coefficient sets, a point's four
            // coefficients side by side.
            CoefLayout slice_layout;
            slice_layout.set_stride = (size_t)ncof * max_points;
            slice_layout.cls_stride = 0;
            slice_layout.pt_stride = ncof;
            slice_layout.comp_stride = 1;
            double* waA = wa_a_all.data();
            double* waB = wa_b_all.data();
            double* trAr = ts.trA.data();
            double* trBr = ts.trB.data();
            double* excr = ts.exc.data();
            double* stau = (ansatz >= 2 && want_e1) ? ts.stau.data() : nullptr;
            // Accumulator weights of a slice: alpha reads W_a, beta W_b, and the single slice of
            // a closed microstate stands for both spins.
            auto acc_weight = [&](int p, int L, bool beta, bool closed) {
                if (beta) return acc[p].W_b[L];
                return closed ? acc[p].W_a[L] + acc[p].W_b[L] : acc[p].W_a[L];
            };
            auto& bin = ts.bin;
            double* brho_a = bin.at("RHO_A")->pointer();
            double* brho_b = bin.at("RHO_B")->pointer();
            double* bgaa = (ansatz >= 1) ? bin.at("GAMMA_AA")->pointer() : nullptr;
            double* bgab = (ansatz >= 1) ? bin.at("GAMMA_AB")->pointer() : nullptr;
            double* bgbb = (ansatz >= 1) ? bin.at("GAMMA_BB")->pointer() : nullptr;
            double* btau_a = (ansatz >= 2) ? bin.at("TAU_A")->pointer() : nullptr;
            double* btau_b = (ansatz >= 2) ? bin.at("TAU_B")->pointer() : nullptr;
            std::vector<int> slice_L(2 * n_micro), slice_beta(2 * n_micro);
            // The per-string density tables as one view; row n_strings carries the core prefix.
            StringDensities sd;
            sd.rho = SDrho;
            sd.gx = SDgx; sd.gy = SDgy; sd.gz = SDgz; sd.gam = SDgam;
            sd.tau = SDtau;
            const MicrostateChannelSums core_sums = sd.row(n_strings, ansatz);
            // Exchange per string: the worker, the table, and the add-ins of every output the
            // microstate loop reads (V from both strings at weight 0.5, the alpha names from the
            // alpha string, the beta names from the beta string; V_GAMMA_AB has no exchange part
            // and is left out). Empty when the functional is evaluated whole.
            KernelWorker kw_x;
            kw_x.bin = ts.bin_x;
            kw_x.worker = ts.bworker_x;
            ExchangeStrings* xs = ts.xstrings.get();
            std::vector<std::pair<const char*, ExchangeStrings::AddIn>> xadd;
            if (xs) {
                std::vector<const char*> names = {"V", "V_RHO_A", "V_RHO_B"};
                if (ansatz >= 1) names.insert(names.end(), {"V_GAMMA_AA", "V_GAMMA_AB", "V_GAMMA_BB"});
                if (ansatz >= 2) names.insert(names.end(), {"V_TAU_A", "V_TAU_B"});
                for (const char* name : names) {
                    const ExchangeStrings::AddIn a = xs->add_in(name);
                    if (a.col_a >= 0 || a.col_b >= 0) xadd.emplace_back(name, a);
                }
            }

#pragma omp for schedule(guided)
            for (size_t Q = 0; Q < grid_->blocks().size(); ++Q) {
                auto block = grid_->blocks()[Q];
                const int npoints = block->npoints();
                const double* w = block->w();
                const auto& function_map = block->functions_local_to_global();
                const int nlocal = static_cast<int>(function_map.size());

                auto mark = std::chrono::steady_clock::now();
                pworker->prepare_basis_only(block, false);
                auto phi_mat = pworker->basis_value("PHI");
                const int coll_funcs = phi_mat->ncol();
                double** phi = phi_mat->pointer();
                double** phix = nullptr; double** phiy = nullptr; double** phiz = nullptr;
                if (ansatz >= 1) {
                    phix = pworker->basis_value("PHI_X")->pointer();
                    phiy = pworker->basis_value("PHI_Y")->pointer();
                    phiz = pworker->basis_value("PHI_Z")->pointer();
                }
                // chi = phi @ Cloc over the first nchi MO columns (Cloc = local AO rows of Ca_full).
                build_microstate_chi(npoints, nlocal, nchi, ansatz, coll_funcs, Ca_p, function_map,
                                     phi, phix, phiy, phiz, Cloc, chi, chix, chiy, chiz);
                if (phi4) stack_basis_values(npoints, nlocal, ansatz, phi, phix, phiy, phiz, phi4);

                // Per-block E1 coefficient sums (reset).
                if (want_e1) {
                    for (int r = 0; r < n_acc * ncof; ++r) std::fill(E1cof[r], E1cof[r] + npoints, 0.0);
                    if (ansatz >= 2)
                        for (int p = 0; p < n_acc; ++p)
                            std::fill(stau + (size_t)p * max_points, stau + (size_t)p * max_points + npoints, 0.0);
                }

                // Core partial sums over columns [0, Ncore), once per block, and the distinct-string
                // channel densities that open on them and run over [Ncore, n_p); every microstate
                // channel carrying string s reads row s.
                accumulate_microstate_rho_channel(npoints, 0, Ncore, ansatz, 1.0, 1.0, core_occ.data(),
                                                  chi, chix, chiy, chiz,
                                                  MicrostateChannelSums(), core_sums);
                for (int s : pass_strings) {
                    accumulate_microstate_rho_channel(npoints, Ncore, n_p, ansatz, 1.0, 0.5,
                                                      string_occ[s].data(), chi, chix, chiy, chiz,
                                                      core_sums, sd.row(s, ansatz));
                }
                split.prologue += seconds_since(mark);
                // The exchange of every string of the pass at its symmetric point, into the table rows.
                if (xs) {
                    mark = std::chrono::steady_clock::now();
                    xs->set_block(npoints);
                    evaluate_strings(kw_x, chunk_x, npoints, ansatz, sd, *xs, &pass_strings);
                    split.xc_x += seconds_since(mark);
                }

                int sbase = 0;  // slices staged so far in this block
                for (int c0 = p0; c0 < p1; c0 += chunk) {
                    const int nc = std::min(chunk, p1 - c0);

                    // Pack stacked functional inputs (slot j = microstate order[c0+j]).
                    mark = std::chrono::steady_clock::now();
                    for (int j = 0; j < nc; ++j) {
                        const int L = order[c0 + j];
                        pack_string_point_values(npoints, ansatz, (size_t)j * npoints, str_a[L], str_b[L],
                                                 SDrho, SDgx, SDgy, SDgz, SDgam, SDtau,
                                                 brho_a, brho_b, bgaa, bgab, bgbb, btau_a, btau_b);
                    }

                    // One functional evaluation for the whole chunk: the functional is pointwise,
                    // stacked slices give the per-microstate values.
                    auto& bvals = bworker->compute_functional(bin, nc * npoints);
                    // The exchange of the chunk's microstates from the string table, added onto
                    // the worker's outputs in place.
                    for (const auto& x : xadd) {
                        const ExchangeStrings::AddIn& a = x.second;
                        double* dst = bvals.at(x.first)->pointer();
                        for (int j = 0; j < nc; ++j) {
                            const int L = order[c0 + j];
                            double* d = dst + (size_t)j * npoints;
                            if (a.col_a >= 0)
                                C_DAXPY(npoints, a.weight, xs->row[str_a[L]] + (size_t)a.col_a * npoints, 1, d, 1);
                            if (a.col_b >= 0)
                                C_DAXPY(npoints, a.weight, xs->row[str_b[L]] + (size_t)a.col_b * npoints, 1, d, 1);
                        }
                    }
                    double* zk = bvals["V"]->pointer();
                    double* v_rho_a = bvals["V_RHO_A"]->pointer();
                    double* v_rho_b = bvals["V_RHO_B"]->pointer();
                    double* v_gamma_aa=nullptr;double* v_gamma_ab=nullptr;double* v_gamma_bb=nullptr;
                    double* v_tau_a=nullptr;double* v_tau_b=nullptr;
                    if (ansatz >= 1) { v_gamma_aa=bvals["V_GAMMA_AA"]->pointer(); v_gamma_ab=bvals["V_GAMMA_AB"]->pointer(); v_gamma_bb=bvals["V_GAMMA_BB"]->pointer(); }
                    if (ansatz >= 2) { v_tau_a=bvals["V_TAU_A"]->pointer(); v_tau_b=bvals["V_TAU_B"]->pointer(); }
                    split.xc_d1 += seconds_since(mark);

                    int ns = 0;  // channel slices opened this chunk; indexes Vcof and slice_L
                    int nw = 0;  // slices currently held (their Vcof rows written)
                    int w0 = 0;  // chunk-relative index of the first slice held

                    // Row GEMMs of the slices held, then the staging buffers are free again. With
                    // the slice's weighted AO potential V = phi^T T + T^T phi, T_P = a0 phi_P +
                    // a . grad phi_P, its MO rows over the window (q = r0 + i) are
                    //   wa_s(L)[i][nu] = (chi_rows^T T)[i][nu] + (TA^T phi)[i][nu],
                    //   TA[P][i] = a0 chi[P][q] + a . grad chi[P][q]
                    // on the Tap path (T staged per slice in TapWide, two GEMMs), or
                    //   wa_s(L)[i][nu] = sum_P [q0_i(P) phi[P][nu] + q_i(P) . grad phi[P][nu]],
                    //   q0_i = 2 a0 chi_q + a . grad chi_q,  q_i = chi_q a,
                    // on the coefficient path (no AO row per slice): project_class_rows over the
                    // stacked components, or for a wide row window project_core_rows, which
                    // folds the slice's one (a0, a) into U = 2 a0 phi + a . grad phi and Vc = a
                    // . grad chi (two products, half the flops). Both carry a local AO index
                    // nu, scattered into wa_s(L) at global AO column function_map[nu].
                    //
                    // Projected onto MO column Ncore+j the two Tap terms collapse onto quantities
                    // this loop already holds: sum_nu T[P][nu] Ca[nu][Ncore+j] is TAwide[P][sj,j]
                    // and sum_nu phi[P][nu] Ca[nu][Ncore+j] is chi[P][Ncore+j], so with
                    //   A(i,j) = sum_P chi_act[P][i] TAwide[P][sj,j]
                    // the MO active block of the slice is A + A^T from one GEMM.
                    auto fill_TAwide = [&]() {
                        for (int P = 0; P < npoints; ++P) {
                            const double* ch = chi[P];
                            const double* cx = (ansatz >= 1) ? chix[P] : nullptr;
                            const double* cy = (ansatz >= 1) ? chiy[P] : nullptr;
                            const double* cz = (ansatz >= 1) ? chiz[P] : nullptr;
                            double* taw = TAwide[P];
                            for (int sj = 0; sj < nw; ++sj) {
                                const double* cf = Vcof[w0 + sj] + (size_t)ncof*P;
                                double* t = taw + (size_t)sj*nrow;
                                const double a0 = cf[0];
                                if (ansatz >= 1) {
                                    const double ax = cf[1], ay = cf[2], az = cf[3];
                                    for (int i = 0; i < nrow; ++i) {
                                        const int q = r0 + i;
                                        t[i] = a0*ch[q] + ax*cx[q] + ay*cy[q] + az*cz[q];
                                    }
                                } else {
                                    for (int i = 0; i < nrow; ++i) t[i] = a0*ch[r0 + i];
                                }
                            }
                        }
                    };
                    auto flush_stage = [&]() {
                        if (nw == 0) return;
                        const auto flush_mark = std::chrono::steady_clock::now();
                        if (nlocal > 0 && project_in_block) {
                            fill_TAwide();
                            C_DGEMM('T','N', nact, nw*nact, npoints, 1.0, &chi[0][Ncore], nchi,
                                    TAwide[0], ld_taw, 0.0, M1w[0], ld_m1w);
                            for (int sj = 0; sj < nw; ++sj) {
                                const int Ls = slice_L[sbase + w0 + sj];
                                double* tgt = (slice_beta[sbase + w0 + sj] ? waB : waA)
                                            + (size_t)slot[Ls]*nact*nact;
                                wa_set(Ls);
                                for (int i = 0; i < nact; ++i) {
                                    const double* Ai = M1w[i] + (size_t)sj*nact;
                                    double* trow = tgt + (size_t)i*nact;
                                    for (int j = 0; j < nact; ++j)
                                        trow[j] += Ai[j] + M1w[j][(size_t)sj*nact + i];
                                }
                                wa_unset(Ls);
                            }
                        } else if (nlocal > 0 && tap_rows) {
                            fill_TAwide();
                            C_DGEMM('T','N', nrow, nw*nlocal, npoints, 1.0, &chi[0][r0], nchi,
                                    TapWide[0], ld_tw, 0.0, M1w[0], ld_m1w);
                            C_DGEMM('T','N', nw*nrow, nlocal, npoints, 1.0, TAwide[0], ld_taw,
                                    phi[0], coll_funcs, 0.0, M2S[0], max_functions);
                            for (int sj = 0; sj < nw; ++sj) {
                                const int Ls = slice_L[sbase + w0 + sj];
                                double* tgt = (slice_beta[sbase + w0 + sj] ? waB : waA)
                                            + (size_t)slot[Ls]*nrow*nbf_;
                                wa_set(Ls);
                                for (int i = 0; i < nrow; ++i) {
                                    const double* r1 = M1w[i] + (size_t)sj*nlocal;
                                    const double* r2 = M2S[(size_t)sj*nrow + i];
                                    double* trow = tgt + (size_t)i*nbf_;
                                    for (int k = 0; k < nlocal; ++k) trow[function_map[k]] += r1[k] + r2[k];
                                }
                                wa_unset(Ls);
                            }
                        } else if (nlocal > 0) {
                            if (shared_rows)
                                project_core_rows(npoints, nlocal, nrow, slice_ansatz, nw, Vcof[w0], slice_layout, r0,
                                                  coll_funcs, phi, phix, phiy, phiz, chi, chix, chiy, chiz, nchi,
                                                  *ts.core_work, nrow, 0, wa);
                            else
                                project_class_rows(npoints, nlocal, nrow, nrow, slice_ansatz, nw, Vcof[w0], slice_layout,
                                                   r0, coll_funcs, max_functions, phi, phix, phiy, phiz, phi4, chi, chix,
                                                   chiy, chiz, Q4, ld_taw, nrow, 0, wa);
                            const auto scatter_mark = std::chrono::steady_clock::now();
                            for (int sj = 0; sj < nw; ++sj) {
                                const int Ls = slice_L[sbase + w0 + sj];
                                double* tgt = (slice_beta[sbase + w0 + sj] ? waB : waA)
                                            + (size_t)slot[Ls]*nrow*nbf_;
                                wa_set(Ls);
                                vmicro::scatter_local_rows(nrow, nlocal, nbf_, function_map, wa + (size_t)sj*nrow, tgt);
                                wa_unset(Ls);
                            }
                            split.scatter += seconds_since(scatter_mark);
                        }
                        w0 += nw;
                        nw = 0;
                        split.flush += seconds_since(flush_mark);
                    };
                    // Tap path: the weighted AO potential of one slice from its point coefficients,
                    // into the TapWide column block at scol.
                    auto tap_slice = [&](const double* cof, size_t scol) {
                        for (int P = 0; P < npoints; ++P) {
                            const double* cf = cof + (size_t)ncof*P;
                            double* tap = TapWide[P] + scol;
                            const double* ph = phi[P];
                            if (ansatz >= 1) {
                                const double* px = phix[P]; const double* py = phiy[P]; const double* pz = phiz[P];
                                for (int k = 0; k < nlocal; ++k)
                                    tap[k] = cf[0]*ph[k] + cf[1]*px[k] + cf[2]*py[k] + cf[3]*pz[k];
                            } else {
                                for (int k = 0; k < nlocal; ++k) tap[k] = cf[0]*ph[k];
                            }
                        }
                    };

                    // The microstate loop is timed as one phase (traces and slices) net of the
                    // flushes it triggers, which the lambda books on its own.
                    const double flush_before = split.flush;
                    mark = std::chrono::steady_clock::now();
                    for (int j = 0; j < nc; ++j) {
                        const int L = order[c0 + j];
                        const double cl = C_L[L];
                        const bool closed = closed_ms[L];
                        const size_t off = (size_t)j * npoints;
                        const double* ra = SDrho[str_a[L]];
                        const double* rb = SDrho[str_b[L]];
                        const double* vra = v_rho_a + off;
                        const double* vrb = v_rho_b + off;
                        const double* vgaa = (ansatz >= 1) ? v_gamma_aa + off : nullptr;
                        const double* vgab = (ansatz >= 1) ? v_gamma_ab + off : nullptr;
                        const double* vgbb = (ansatz >= 1) ? v_gamma_bb + off : nullptr;
                        const double* gab = (ansatz >= 1) ? bgab + off : nullptr;

                        excr[L] += C_DDOT(npoints, w, 1, zk + off, 1);

                        // trace tr(D_base^s V_xc^s) = sum_P w[v_rho rho + 2 v_gamma_ss|grad|^2 + v_gamma_os grad.grad + 2 v_tau tau].
                        // meta factor 2: tau = 0.5 sum_d D phid phid, so tr(D V^tau) = sum_P v_tau w (2 tau).
                        double ta = 0.0, tb = 0.0;
                        for (int P = 0; P < npoints; ++P) { ta += w[P]*vra[P]*ra[P]; tb += w[P]*vrb[P]*rb[P]; }
                        if (ansatz >= 1) {
                            const double* gaa = SDgam[str_a[L]];
                            const double* gbb = SDgam[str_b[L]];
                            for (int P = 0; P < npoints; ++P) {
                                ta += w[P]*(2.0*vgaa[P]*gaa[P] + vgab[P]*gab[P]);
                                tb += w[P]*(2.0*vgbb[P]*gbb[P] + vgab[P]*gab[P]);
                            }
                        }
                        if (ansatz >= 2) {
                            const double* tua = SDtau[str_a[L]];
                            const double* tub = SDtau[str_b[L]];
                            const double* vta = v_tau_a + off;
                            const double* vtb = v_tau_b + off;
                            for (int P = 0; P < npoints; ++P) { ta += 2.0*w[P]*vta[P]*tua[P]; tb += 2.0*w[P]*vtb[P]*tub[P]; }
                        }
                        trAr[L] += ta; trBr[L] += tb;

                        double nq = 0.0;
                        for (int P = 0; P < npoints; ++P) nq += w[P]*(ra[P] + rb[P]);
                        nqT[rank] += cl * nq;

                        // Per channel slice s (same-spin density gradient gs, opposite-spin go), the
                        // four point coefficients of its weighted AO potential
                        //   Tap[P][k] = 0.5 v_rho w phi_k + [w(2 v_gamma_ss grad rho_s + v_gamma_os grad rho_os)].grad phi_k
                        // into the slice's Vcof row and, at its accumulator weight, into the E1 sums
                        // of every accumulator; Tap itself is formed only on the Tap path, into the
                        // slice's TapWide column block.
                        const double* gax = (ansatz >= 1) ? SDgx[str_a[L]] : nullptr;
                        const double* gay = (ansatz >= 1) ? SDgy[str_a[L]] : nullptr;
                        const double* gaz = (ansatz >= 1) ? SDgz[str_a[L]] : nullptr;
                        const double* gbx = (ansatz >= 1) ? SDgx[str_b[L]] : nullptr;
                        const double* gby = (ansatz >= 1) ? SDgy[str_b[L]] : nullptr;
                        const double* gbz = (ansatz >= 1) ? SDgz[str_b[L]] : nullptr;
                        auto emit_slice = [&](bool beta, const double* vr, const double* vgss,
                                              const double* gsx, const double* gsy, const double* gsz,
                                              const double* gox, const double* goy, const double* goz) {
                            if (nw == stage) flush_stage();
                            double* cof = Vcof[ns];
                            const size_t scol = (size_t)nw * nlocal;
                            slice_L[sbase + ns] = L; slice_beta[sbase + ns] = beta ? 1 : 0; ++ns; ++nw;
                            for (int P = 0; P < npoints; ++P) {
                                const double a0 = 0.5 * vr[P] * w[P];
                                double ax = 0.0, ay = 0.0, az = 0.0;
                                if (ansatz >= 1) {
                                    ax = w[P]*(2.0*vgss[P]*gsx[P] + vgab[P]*gox[P]);
                                    ay = w[P]*(2.0*vgss[P]*gsy[P] + vgab[P]*goy[P]);
                                    az = w[P]*(2.0*vgss[P]*gsz[P] + vgab[P]*goz[P]);
                                }
                                double* cf = cof + (size_t)ncof*P;
                                cf[0] = a0; cf[1] = ax; cf[2] = ay; cf[3] = az;
                            }
                            if (tap_rows) tap_slice(cof, scol);
                            if (!want_e1) return;
                            for (int p = 0; p < n_acc; ++p) {
                                const double wp = acc_weight(p, L, beta, closed);
                                if (wp == 0.0) continue;
                                for (int d = 0; d < ncof; ++d)
                                    C_DAXPY(npoints, wp, cof + d, ncof, E1cof[ncof * p + d], 1);
                            }
                        };
                        emit_slice(false, vra, vgaa, gax, gay, gaz, gbx, gby, gbz);
                        if (!closed) emit_slice(true, vrb, vgbb, gbx, gby, gbz, gax, gay, gaz);
                    }  // end microstates in chunk
                    split.tap += seconds_since(mark) - (split.flush - flush_before);

                    // meta contribution: sum_d (v_tau w) chi_d_i chi_d_q, d = x,y,z.
                    // Sd[P][i] = (v_tau w) chi_d[P][Ncore+i] carries the point weight on the active
                    // side; the active-row GEMM contracts Sd against phi_d (chid_act in the projected
                    // block) into waL.
                    if (ansatz >= 2) {
                        mark = std::chrono::steady_clock::now();
                        for (int j = 0; j < nc; ++j) {
                            const int L = order[c0 + j];
                            const bool closed = closed_ms[L];
                            const size_t off = (size_t)j * npoints;
                            const double* vta = v_tau_a + off;
                            const double* vtb = v_tau_b + off;
                            double* waAL = waA + (size_t)slot[L]*nrow*acc_w;
                            double* waBL = waB + (size_t)slot[L]*nrow*acc_w;
                            double** chid_arr[3] = {chix, chiy, chiz};
                            double** phid_arr[3] = {phix, phiy, phiz};
                            // The three directions accumulate into M3 before the single locked
                            // scatter below.
                            const int m3w = project_in_block ? nact : nlocal;
                            auto meta_dir = [&](const double* vt, double* waL) {
                                for (int i = 0; i < nrow; ++i) std::fill(M3[i], M3[i] + m3w, 0.0);
                                for (int d = 0; d < 3; ++d) {
                                    double** chid = chid_arr[d];
                                    double** phid = phid_arr[d];
                                    for (int P = 0; P < npoints; ++P) {
                                        const double s = vt[P]*w[P];
                                        const double* cd = chid[P];
                                        double* sd = Sd[P];
                                        for (int i = 0; i < nrow; ++i) sd[i] = s*cd[r0 + i];
                                    }
                                    if (project_in_block) {
                                        // sum_nu phid[P][nu] Ca[nu][Ncore+j] is chid[P][Ncore+j],
                                        // so the active block is Sd^T chid_act directly.
                                        C_DGEMM('T','N', nact, nact, npoints, 1.0, Sd[0], nrow,
                                                &chid[0][Ncore], nchi, 1.0, M3[0], ld_m3);
                                    } else {
                                        C_DGEMM('T','N', nrow, nlocal, npoints, 1.0, Sd[0], nrow,
                                                phid[0], coll_funcs, 1.0, M3[0], ld_m3);
                                    }
                                }
                                wa_set(L);
                                if (project_in_block) {
                                    for (int i = 0; i < nact; ++i) {
                                        const double* r = M3[i];
                                        double* trow = waL + (size_t)i*nact;
                                        for (int j = 0; j < nact; ++j) trow[j] += r[j];
                                    }
                                } else {
                                    vmicro::scatter_local_rows(nrow, nlocal, nbf_, function_map, M3, waL);
                                }
                                wa_unset(L);
                            };
                            meta_dir(vta, waAL);
                            if (!closed) meta_dir(vtb, waBL);
                            // E1 meta: STau[p] += W v_tau w at the accumulator weights of the
                            // slices (the closed microstate's alpha slice stands for both spins).
                            if (want_e1) for (int p = 0; p < n_acc; ++p) {
                                double* st = stau + (size_t)p * max_points;
                                const double wa_p = acc_weight(p, L, false, closed);
                                if (wa_p != 0.0) for (int P = 0; P < npoints; ++P) st[P] += wa_p*vta[P]*w[P];
                                if (closed) continue;
                                const double wb_p = acc_weight(p, L, true, closed);
                                if (wb_p != 0.0) for (int P = 0; P < npoints; ++P) st[P] += wb_p*vtb[P]*w[P];
                            }
                        }
                        split.meta += seconds_since(mark);
                    }

                    flush_stage();
                    sbase += ns;
                }  // end chunks

                // E1 back-projection of the weighted AO potential (ONE per accumulator and
                // block) from the accumulator's coefficient sums,
                //   TapAcc[P][k] = A0[P] phi_k + A[P] . grad phi_k,  A = sum_slices W (a0, a),
                // formed once per block instead of per slice.
                if (want_e1) mark = std::chrono::steady_clock::now();
                for (int p = 0; want_e1 && p < n_acc; ++p) {
                    double** Vp = acc_p[p];
                    const double* st = (ansatz >= 2) ? stau + (size_t)p * max_points : nullptr;
                    const double* A0 = E1cof[p * ncof];
                    const double* Ax = E1cof[p * ncof + 1];
                    const double* Ay = E1cof[p * ncof + 2];
                    const double* Az = E1cof[p * ncof + 3];
                    vmicro::tap_rows(npoints, nlocal, ansatz, A0, Ax, Ay, Az, phi, phix, phiy, phiz, TapAcc);
                    // V_loc = phi^T TapAcc + TapAcc^T phi (LSDA+GGA), upper triangle, plus the
                    // symmetric sum_d phid^T diag(STau) phid (meta) over the whole square.
                    C_DSYR2K('U', 'T', nlocal, npoints, 1.0, phi[0], coll_funcs, TapAcc[0], max_functions, 0.0,
                             Vloc_p[0], max_functions);
                    if (ansatz >= 2) {
                        double** phid_arr[3] = {phix, phiy, phiz};
                        for (int d = 0; d < 3; ++d) {
                            double** phid = phid_arr[d];
                            for (int P = 0; P < npoints; ++P)
                                for (int ml = 0; ml < nlocal; ++ml) MbpT[P][ml] = st[P]*phid[P][ml];
                            C_DGEMM('T','N', nlocal, nlocal, npoints, 1.0, phid[0], coll_funcs, MbpT[0], max_functions, 1.0, Vloc_p[0], max_functions);
                        }
                    }
                    // The accumulator is shared; only the scatter of this block into it is
                    // serialized, and only against the same accumulator.
                    acc_lock[p].lock();
                    vmicro::scatter_upper(nlocal, Vloc_p, function_map, Vp);
                    acc_lock[p].unlock();
                }
                if (want_e1) split.e1 += seconds_since(mark);
            }  // end blocks

#pragma omp critical
            {
                // Per-L scalars; the weighted-AO rows and the accumulators were already
                // scattered into their shared buffers.
                for (int L = 0; L < n_micro; ++L) {
                    E_xc[L] += excr[L]; tr_a[L] += trAr[L]; tr_b[L] += trBr[L];
                }
            }
        }  // end omp parallel
        timer_off("REKS: xc_grid");

        timer_on("REKS: xc_proj");
        const auto proj_mark = std::chrono::steady_clock::now();
        const int np = p1 - p0;
        project_run(wa_a_all.data(), arows_a, crows_a, p0, 0, np);
        // Closed-shell beta is mirrored from alpha below (its weighted-AO block stays zero);
        // project_run here runs only over the stretches of consecutive open microstates.
        for (int k0 = 0; k0 < np;) {
            if (closed_ms[order[p0 + k0]]) { ++k0; continue; }
            int k1 = k0;
            while (k1 < np && !closed_ms[order[p0 + k1]]) ++k1;
            project_run(wa_b_all.data(), arows_b, crows_b, p0, k0, k1 - k0);
            k0 = k1;
        }
        mo_split_.proj += seconds_since(proj_mark);
        timer_off("REKS: xc_proj");
    }  // end passes

    ++mo_split_.calls;
    for (const MoSweepSplit& s : split_t) {
        mo_split_.prologue += s.prologue;
        mo_split_.xc_x += s.xc_x;
        mo_split_.xc_d1 += s.xc_d1;
        mo_split_.tap += s.tap;
        mo_split_.flush += s.flush;
        mo_split_.scatter += s.scatter;
        mo_split_.meta += s.meta;
        mo_split_.e1 += s.e1;
    }

    grid_electrons_ = std::accumulate(nqT.begin(), nqT.end(), 0.0);

    // Closed-shell microstates: mirror beta rows = alpha.
    for (int L = 0; L < n_micro; ++L) {
        if (!closed_ms[L]) continue;
        arows_b[L]->copy(arows_a[L]);
        if (want_crows) crows_b[L]->copy(crows_a[L]);
    }

    for (int L = 0; L < n_micro; ++L)
        if (std::isnan(E_xc[L]))
            throw PSIEXCEPTION("MicrostateXC::compute_mo: XC energy NaN.");

    timer_off("REKS: xc mo sweep");
}

}  // namespace xc
}  // namespace reks
}  // namespace psi
