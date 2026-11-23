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

#include "reks_si_types.h"
#include "reks_dress.h"
#include "psi4/libpsi4util/exception.h"

#include <algorithm>
#include <array>
#include <string>
#include <utility>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace psi {
namespace reks {

namespace {

/// For each column panel p = 0..P-1, for rows i in [i0, i1), each stored pair (i, j = col[e]) of the
/// slots of panel p (SIHamiltonian::panel_off) with h = val[e] (|val[e]| if absolute), skipped when
/// block_of != nullptr and block_of[i] == block_of[j]:
///   B[i, :] += h X[j, :],  B[j, :] += h X[i, :].
/// X and B have row stride W.
template <int W>
void pair_sweep(int i0, int i1, int n, int P, const uint32_t* off, const size_t* row_ptr, const int* col,
                const double* val, const int* block_of, bool absolute, const double* __restrict X,
                double* __restrict B) {
    for (int p = 0; p < P; ++p) {
        const uint32_t* const lo = p > 0 ? off + static_cast<size_t>(p - 1) * n : nullptr;
        const uint32_t* const hi = p < P - 1 ? off + static_cast<size_t>(p) * n : nullptr;
        for (int i = i0; i < i1; ++i) {
            const size_t e0 = lo ? row_ptr[i] + lo[i] : row_ptr[i];
            const size_t e1 = hi ? row_ptr[i] + hi[i] : row_ptr[i + 1];
            if (e0 == e1) continue;
            const double* const xi = X + static_cast<size_t>(i) * W;
            double acc[W] = {};
            for (size_t e = e0; e < e1; ++e) {
                const int j = col[e];
                if (block_of != nullptr && block_of[i] == block_of[j]) continue;
                const double h = absolute ? std::abs(val[e]) : val[e];
                const double* const xj = X + static_cast<size_t>(j) * W;
                double* const bj = B + static_cast<size_t>(j) * W;
                for (int v = 0; v < W; ++v) {
                    acc[v] += h * xj[v];
                    bj[v] += h * xi[v];
                }
            }
            double* const bi = B + static_cast<size_t>(i) * W;
            for (int v = 0; v < W; ++v) bi[v] += acc[v];
        }
    }
}

using PairSweep = void (*)(int, int, int, int, const uint32_t*, const size_t*, const int*, const double*, const int*,
                           bool, const double*, double*);

/// pair_sweep<w> for w = 1..W.
template <int... Ws>
constexpr std::array<PairSweep, sizeof...(Ws)> pair_sweeps(std::integer_sequence<int, Ws...>) {
    return {&pair_sweep<Ws + 1>...};
}

constexpr auto kPairSweep = pair_sweeps(std::make_integer_sequence<int, SIHamiltonian::kChunk>{});

/// Rows i in [i0, i1): Y[i, c0 : c0 + W] (=, or += with accumulate) sum_e val[e] X[col[e], c0 : c0 + W] over the
/// slots of row i in order (absolute: |val| and |X|). X has row stride ldx, Y row stride ldy.
template <int W>
void gather_sweep(int i0, int i1, const size_t* row_ptr, const int* col, const double* val, const double* __restrict X,
                  int ldx, int ldy, int c0, bool accumulate, bool absolute, double* __restrict Y) {
    for (int i = i0; i < i1; ++i) {
        double acc[W] = {};
        for (size_t e = row_ptr[i]; e < row_ptr[i + 1]; ++e) {
            const double* const xj = X + static_cast<size_t>(col[e]) * ldx + c0;
            if (absolute) {
                const double h = std::abs(val[e]);
                for (int v = 0; v < W; ++v) acc[v] += h * std::abs(xj[v]);
            } else {
                const double h = val[e];
                for (int v = 0; v < W; ++v) acc[v] += h * xj[v];
            }
        }
        double* const yi = Y + static_cast<size_t>(i) * ldy + c0;
        if (accumulate)
            for (int v = 0; v < W; ++v) yi[v] += acc[v];
        else
            for (int v = 0; v < W; ++v) yi[v] = acc[v];
    }
}

using GatherSweep = void (*)(int, int, const size_t*, const int*, const double*, const double*, int, int, int, bool,
                             bool, double*);

/// gather_sweep<w> for w = 1..W.
template <int... Ws>
constexpr std::array<GatherSweep, sizeof...(Ws)> gather_sweeps(std::integer_sequence<int, Ws...>) {
    return {&gather_sweep<Ws + 1>...};
}

constexpr auto kGatherSweep = gather_sweeps(std::make_integer_sequence<int, SIHamiltonian::kChunk>{});

/// Rows i in [i0, i1): Y[i, 0:nv] (=, or += with accumulate) sum_e val[e] X[col[e], 0:nv], in chunks of kChunk
/// columns (gather_sweep).
void gather_rows(int i0, int i1, const size_t* row_ptr, const int* col, const double* val, int nv, const double* X,
                 int ldx, double* Y, int ldy, bool accumulate, bool absolute) {
    for (int c0 = 0; c0 < nv; c0 += SIHamiltonian::kChunk) {
        const int w = std::min(SIHamiltonian::kChunk, nv - c0);
        kGatherSweep[w - 1](i0, i1, row_ptr, col, val, X, ldx, ldy, c0, accumulate, absolute, Y);
    }
}

}  // namespace

CsrMatrix CsrMatrix::transpose() const {
    CsrMatrix T;
    T.rows = cols;
    T.cols = rows;
    T.row_ptr.assign(static_cast<size_t>(cols) + 1, 0);
    for (int c : col) ++T.row_ptr[static_cast<size_t>(c) + 1];
    for (int c = 0; c < cols; ++c) T.row_ptr[c + 1] += T.row_ptr[c];
    T.col.resize(nnz());
    T.val.resize(nnz());
    std::vector<size_t> next(T.row_ptr.begin(), T.row_ptr.end() - 1);
    // Rows of this matrix in ascending order: the columns of each transposed row come out ascending.
    for (int r = 0; r < rows; ++r)
        for (size_t e = row_ptr[r]; e < row_ptr[r + 1]; ++e) {
            const size_t s = next[col[e]]++;
            T.col[s] = r;
            T.val[s] = val[e];
        }
    return T;
}

size_t CsrMatrix::max_row() const {
    size_t m = 0;
    for (int r = 0; r < rows; ++r) m = std::max(m, row_ptr[r + 1] - row_ptr[r]);
    return m;
}

void csr_gather(const CsrMatrix& M, int nv, const double* X, int ldx, double* Y, int ldy, bool accumulate,
                bool absolute) {
    // Rows in fixed blocks of kRows; each row of Y is written by one thread.
    constexpr int kRows = 64;
    const int n_blk = (M.rows + kRows - 1) / kRows;
#pragma omp parallel for schedule(dynamic, 1)
    for (int b = 0; b < n_blk; ++b) {
        const int i0 = b * kRows, i1 = std::min(M.rows, i0 + kRows);
        gather_rows(i0, i1, M.row_ptr.data(), M.col.data(), M.val.data(), nv, X, ldx, Y, ldy, accumulate, absolute);
    }
}

std::vector<double> SIHamiltonian::dense(const std::vector<double>* D_dense) const {
    const size_t stride = static_cast<size_t>(n);
    std::vector<double> dense_H(stride * stride, 0.0);
    double* const H = dense_H.data();
    for (int i = 0; i < n; ++i) H[static_cast<size_t>(i) * stride + i] = diag[i];
    // Each unordered pair holds one slot, so every element is written by one thread.
    if (has_pairs()) {
#pragma omp parallel for schedule(dynamic, 16)
        for (int i = 0; i < n; ++i)
            for (size_t e = row_ptr[i]; e < row_ptr[i + 1]; ++e) {
                const size_t j = static_cast<size_t>(col[e]);
                H[static_cast<size_t>(i) * stride + j] = val[e];
                H[j * stride + i] = val[e];
            }
    }
    // H += D off the diagonal; the diagonal already carries d.
    if (dressing) {
        std::vector<double> D_own;
        if (D_dense == nullptr) D_own = dressing->dense();
        const std::vector<double>& Dd = D_dense != nullptr ? *D_dense : D_own;
        for (size_t i = 0; i < stride; ++i)
            for (size_t j = 0; j < stride; ++j)
                if (i != j) H[i * stride + j] += Dd[i * stride + j];
    }
    return dense_H;
}

std::vector<int> SIHamiltonian::row_partition(int n_thr) const {
    std::vector<int> first(n_thr + 1, n);
    first[0] = 0;
    const bool pairs = has_pairs();
    const size_t total = pairs ? row_ptr[n] : 0;
    for (int t = 1; t < n_thr && pairs; ++t) {
        const size_t target = total * static_cast<size_t>(t) / static_cast<size_t>(n_thr);
        first[t] = static_cast<int>(
            std::lower_bound(row_ptr.begin(), row_ptr.begin() + n, target) - row_ptr.begin());
        first[t] = std::max(first[t], first[t - 1]);
    }
    return first;
}

void SIHamiltonian::allocate_pairs() {
    const size_t total = row_ptr[n];
    col.resize(total);
    val.resize(total);
    std::vector<int> first;
#pragma omp parallel
    {
#pragma omp single
        {
            int n_thr = 1;
#ifdef _OPENMP
            n_thr = omp_get_num_threads();
#endif
            first = row_partition(n_thr);
        }
        int t = 0;
#ifdef _OPENMP
        t = omp_get_thread_num();
#endif
        // First touch: one write per page of slots [lo, hi) plus slot hi - 1, so each thread places its own rows.
        const size_t lo = row_ptr[first[t]], hi = row_ptr[first[t + 1]];
        if (lo < hi) {
            for (size_t e = lo; e < hi; e += kPageBytes / sizeof(int)) col[e] = 0;
            for (size_t e = lo; e < hi; e += kPageBytes / sizeof(double)) val[e] = 0.0;
            col[hi - 1] = 0;
            val[hi - 1] = 0.0;
        }
    }
    span_thr = 0;
    decltype(panel_off)().swap(panel_off);
}

void SIHamiltonian::allocate_panels() const {
    panel_off.resize(static_cast<size_t>(n) * std::max(0, n_panels() - 1));
}

void SIHamiltonian::build_panel_rows(int i0, int i1) const {
    const int P = n_panels();
    if (P <= 1) return;
    for (int i = i0; i < i1; ++i) {
        const int* const c = col.data() + row_ptr[i];
        const uint32_t len = static_cast<uint32_t>(row_ptr[i + 1] - row_ptr[i]);
        const bool sorted = std::is_sorted(c, c + len);
        uint32_t e = 0;
        for (int p = 1; p < P; ++p) {
            if (sorted) {
                const long long bound = static_cast<long long>(p) * kPanelRows;
                while (e < len && c[e] < bound) ++e;
            } else {
                e = len;
            }
            panel_off[static_cast<size_t>(p - 1) * n + i] = e;
        }
    }
}

void SIHamiltonian::multiply(int nv, int ld, const double* X, double* Y, ScatterBuffers& work,
                             const int* block_of, bool absolute) const {
    const size_t nn = static_cast<size_t>(n);
    const bool pairs = has_pairs();
    const int P = n_panels();
    const bool build_panels = pairs && P > 1 && panel_off.size() != nn * (P - 1);
    // Chunks with ld != w read X from the staged copy x_panel.
    const bool stage = pairs && (nv > kChunk || ld != nv);
    std::vector<int> first;
    int n_thr = 1;

    // Per chunk of w <= kChunk columns, thread t owns rows i in first[t]..first[t+1]:
    //   x_panel = X[:, chunk] (n x w) when ld != w
    //   for p = 0..P-1: B_t[i] += H_ij x_j (own i), B_t[j] += H_ij x_i over the slots of panel p,
    //   nonzero only on rows [lo_t, hi_t)
    //   Y[i] = diag_i x_i + sum_{s: lo_s <= i < hi_s} B_s[i], summed in thread order, by thread t
    //   for the rows [a_t, b_t) = [n t / n_thr, n (t + 1) / n_thr).
#pragma omp parallel
    {
#pragma omp single
        {
#ifdef _OPENMP
            n_thr = omp_get_num_threads();
#endif
            first = row_partition(n_thr);
            if (work.size() < static_cast<size_t>(n_thr)) work.resize(n_thr);
            if (span_thr != n_thr) span.assign(static_cast<size_t>(2) * n_thr, 0);
            if (build_panels) allocate_panels();
            if (stage && x_panel.size() < nn * kChunk) x_panel.resize(nn * kChunk);
        }
        int t = 0;
#ifdef _OPENMP
        t = omp_get_thread_num();
#endif
        // span[2t], span[2t + 1] = lo_t, hi_t: the own rows and every column of them (one CSR pass
        // per thread count).
        if (span_thr != n_thr) {
            int lo = first[t], hi = first[t + 1];
            if (pairs && lo < hi)
                for (size_t e = row_ptr[first[t]]; e < row_ptr[first[t + 1]]; ++e) {
                    lo = std::min(lo, col[e]);
                    hi = std::max(hi, col[e] + 1);
                }
            span[2 * t] = lo;
            span[2 * t + 1] = hi;
#pragma omp barrier
#pragma omp single
            span_thr = n_thr;
        }
        // Thread t builds and reads the panel offsets of its own rows only.
        if (build_panels) build_panel_rows(first[t], first[t + 1]);
        const int lo_t = span[2 * t], hi_t = span[2 * t + 1];
        const int a_t = static_cast<int>(nn * t / n_thr), b_t = static_cast<int>(nn * (t + 1) / n_thr);
        // Each thread sizes and first touches its own buffer.
        if (work[t].size() < nn * kChunk) work[t].resize(nn * kChunk);
        for (int c0 = 0; c0 < nv; c0 += kChunk) {
            const int w = std::min(kChunk, nv - c0);
            const bool staged = pairs && ld != w;
            const double* Xw = X;
            if (staged) {
                double* const xp = x_panel.data();
                for (int i = a_t; i < b_t; ++i)
                    std::copy_n(X + static_cast<size_t>(i) * ld + c0, w, xp + static_cast<size_t>(i) * w);
                Xw = xp;
            }
            double* const B = work[t].data();
            if (lo_t < hi_t) std::fill(B + static_cast<size_t>(lo_t) * w, B + static_cast<size_t>(hi_t) * w, 0.0);
            if (pairs) {
                // Every row of x_panel is written before any thread reads it.
                if (staged) {
#pragma omp barrier
                }
                kPairSweep[w - 1](first[t], first[t + 1], n, P, panel_off.data(), row_ptr.data(), col.data(),
                                  val.data(), block_of, absolute, Xw, B);
            }
#pragma omp barrier
            for (int i = a_t; i < b_t; ++i) {
                double* const yi = Y + static_cast<size_t>(i) * ld + c0;
                if (block_of != nullptr) {
                    std::fill_n(yi, w, 0.0);
                    continue;
                }
                const double* const xi = X + static_cast<size_t>(i) * ld + c0;
                const double d = absolute ? std::abs(diag[i]) : diag[i];
                for (int v = 0; v < w; ++v) yi[v] = d * xi[v];
            }
            for (int s = 0; s < n_thr; ++s) {
                const int i0 = std::max(a_t, span[2 * s]), i1 = std::min(b_t, span[2 * s + 1]);
                const double* const Bs = work[s].data();
                for (int i = i0; i < i1; ++i) {
                    double* const yi = Y + static_cast<size_t>(i) * ld + c0;
                    const double* const bi = Bs + static_cast<size_t>(i) * w;
                    for (int v = 0; v < w; ++v) yi[v] += bi[v];
                }
            }
            // Keeps the next chunk from clearing B before every thread has read it.
#pragma omp barrier
        }
    }
    if (!dressing) return;
    // diag and blocks already carry diag D and D_blk: full product + (D - diag D) X, cross-block + (D - D_blk) X;
    // the absolute bound adds |D| whole (an upper bound).
    dressing->apply(nv, ld, X, Y, absolute);
    if (absolute) return;
    if (block_of != nullptr) {
        dressing->apply_blocks(nv, ld, X, Y, -1.0);
        return;
    }
    const std::vector<double>& d = dressing->d;
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        const double* const xi = X + static_cast<size_t>(i) * ld;
        double* const yi = Y + static_cast<size_t>(i) * ld;
        for (int v = 0; v < nv; ++v) yi[v] -= d[i] * xi[v];
    }
}

void SIHamiltonian::gather(int nv, int ld, const double* X, double* Y) const {
    if (!has_pairs()) {
#pragma omp parallel for schedule(static)
        for (int i = 0; i < n; ++i) std::fill_n(Y + static_cast<size_t>(i) * ld, nv, 0.0);
        return;
    }
    std::vector<int> first;
    // Thread t owns rows first[t]..first[t+1] of row_partition and writes only those rows of Y.
#pragma omp parallel
    {
#pragma omp single
        {
            int n_thr = 1;
#ifdef _OPENMP
            n_thr = omp_get_num_threads();
#endif
            first = row_partition(n_thr);
        }
        int t = 0;
#ifdef _OPENMP
        t = omp_get_thread_num();
#endif
        gather_rows(first[t], first[t + 1], row_ptr.data(), col.data(), val.data(), nv, X, ld, Y, ld, false, false);
    }
}

ActiveEriTiles::ActiveEriTiles(int N, std::vector<std::pair<int,int>> canonical_keys)
    : N_(N), keys_(std::move(canonical_keys)) {
    if (N_ < 0) {
        throw PSIEXCEPTION("ActiveEriTiles: N must be non-negative");
    }
    for (size_t p = 0; p < keys_.size(); ++p) {
        const auto& kv = keys_[p];
        if (kv.first < 0 || kv.second < kv.first || kv.second >= N_) {
            throw PSIEXCEPTION(
                "ActiveEriTiles: invalid pair (" + std::to_string(kv.first) + "," +
                std::to_string(kv.second) + ") for N=" + std::to_string(N_) +
                "; expected 0 <= k <= l < N");
        }
        if (p > 0 && !(keys_[p - 1] < kv)) {
            throw PSIEXCEPTION(
                "ActiveEriTiles: keys must be lexicographically strictly sorted "
                "(no duplicates)");
        }
    }
    tiles_.assign(keys_.size() * static_cast<size_t>(N_) * N_, 0.0);

    tile_of_.assign(static_cast<size_t>(N_) * N_, -1);
    for (size_t p = 0; p < keys_.size(); ++p) {
        const auto& kv = keys_[p];
        tile_of_[static_cast<size_t>(kv.first) * N_ + kv.second] = static_cast<int>(p);
        tile_of_[static_cast<size_t>(kv.second) * N_ + kv.first] = static_cast<int>(p);
    }
}

}  // namespace reks
}  // namespace psi
