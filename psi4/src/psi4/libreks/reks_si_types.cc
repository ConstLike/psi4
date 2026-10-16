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
#include "psi4/libpsi4util/exception.h"

#include <array>
#include <string>
#include <utility>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace psi {
namespace reks {

namespace {

/// For rows i in [i0, i1), each stored pair (i, j = col[e]) with h = val[e] (|val[e]| if absolute),
/// skipped when block_of != nullptr and block_of[i] == block_of[j]:
///   B[i, :] += h X[j, c0 : c0 + W],  B[j, :] += h X[i, c0 : c0 + W].
/// X has row stride ld, B has row stride W.
template <int W>
void pair_sweep(int i0, int i1, const size_t* row_ptr, const int* col, const double* val, const int* block_of,
                bool absolute, const double* __restrict X, int ld, int c0, double* __restrict B) {
    for (int i = i0; i < i1; ++i) {
        const double* const xi = X + static_cast<size_t>(i) * ld + c0;
        double acc[W] = {};
        for (size_t e = row_ptr[i]; e < row_ptr[i + 1]; ++e) {
            const int j = col[e];
            if (block_of != nullptr && block_of[i] == block_of[j]) continue;
            const double h = absolute ? std::abs(val[e]) : val[e];
            const double* const xj = X + static_cast<size_t>(j) * ld + c0;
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

using PairSweep = void (*)(int, int, const size_t*, const int*, const double*, const int*, bool, const double*, int,
                           int, double*);

/// pair_sweep<w> for w = 1..W.
template <int... Ws>
constexpr std::array<PairSweep, sizeof...(Ws)> pair_sweeps(std::integer_sequence<int, Ws...>) {
    return {&pair_sweep<Ws + 1>...};
}

constexpr auto kPairSweep = pair_sweeps(std::make_integer_sequence<int, SIHamiltonian::kChunk>{});

/// Rows i in [i0, i1): Y[i, c0 : c0 + W] = sum_e val[e] X[col[e], c0 : c0 + W] over the slots of row i in order.
/// X and Y have row stride ld.
template <int W>
void gather_sweep(int i0, int i1, const size_t* row_ptr, const int* col, const double* val, const double* __restrict X,
                  int ld, int c0, double* __restrict Y) {
    for (int i = i0; i < i1; ++i) {
        double acc[W] = {};
        for (size_t e = row_ptr[i]; e < row_ptr[i + 1]; ++e) {
            const double h = val[e];
            const double* const xj = X + static_cast<size_t>(col[e]) * ld + c0;
            for (int v = 0; v < W; ++v) acc[v] += h * xj[v];
        }
        double* const yi = Y + static_cast<size_t>(i) * ld + c0;
        for (int v = 0; v < W; ++v) yi[v] = acc[v];
    }
}

using GatherSweep = void (*)(int, int, const size_t*, const int*, const double*, const double*, int, int, double*);

/// gather_sweep<w> for w = 1..W.
template <int... Ws>
constexpr std::array<GatherSweep, sizeof...(Ws)> gather_sweeps(std::integer_sequence<int, Ws...>) {
    return {&gather_sweep<Ws + 1>...};
}

constexpr auto kGatherSweep = gather_sweeps(std::make_integer_sequence<int, SIHamiltonian::kChunk>{});

}  // namespace

std::vector<double> SIHamiltonian::dense() const {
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
        // One write per 4 KiB of the slots [lo, hi) and one to slot hi - 1: every page of the range.
        const size_t lo = row_ptr[first[t]], hi = row_ptr[first[t + 1]];
        if (lo < hi) {
            for (size_t e = lo; e < hi; e += kPageBytes / sizeof(int)) col[e] = 0;
            for (size_t e = lo; e < hi; e += kPageBytes / sizeof(double)) val[e] = 0.0;
            col[hi - 1] = 0;
            val[hi - 1] = 0.0;
        }
    }
    span_thr = 0;
}

void SIHamiltonian::multiply(int nv, int ld, const double* X, double* Y, ScatterBuffers& work,
                             const int* block_of, bool absolute) const {
    const size_t nn = static_cast<size_t>(n);
    const bool pairs = has_pairs();
    std::vector<int> first;
    int n_thr = 1;

    // Per chunk of w <= kChunk columns, thread t owns rows i in first[t]..first[t+1]:
    //   B_t[i] += H_ij x_j (own i), B_t[j] += H_ij x_i (any j), nonzero only on rows [lo_t, hi_t)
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
        const int lo_t = span[2 * t], hi_t = span[2 * t + 1];
        const int a_t = static_cast<int>(nn * t / n_thr), b_t = static_cast<int>(nn * (t + 1) / n_thr);
        // Each thread sizes and first touches its own buffer.
        if (work[t].size() < nn * kChunk) work[t].resize(nn * kChunk);
        for (int c0 = 0; c0 < nv; c0 += kChunk) {
            const int w = std::min(kChunk, nv - c0);
            double* const B = work[t].data();
            if (lo_t < hi_t) std::fill(B + static_cast<size_t>(lo_t) * w, B + static_cast<size_t>(hi_t) * w, 0.0);
            if (pairs)
                kPairSweep[w - 1](first[t], first[t + 1], row_ptr.data(), col.data(), val.data(), block_of,
                                  absolute, X, ld, c0, B);
#pragma omp barrier
            for (int i = a_t; i < b_t; ++i) {
                double* const yi = Y + static_cast<size_t>(i) * ld + c0;
                const double* const xi = X + static_cast<size_t>(i) * ld + c0;
                const double d = block_of != nullptr ? 0.0 : (absolute ? std::abs(diag[i]) : diag[i]);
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
        for (int c0 = 0; c0 < nv; c0 += kChunk) {
            const int w = std::min(kChunk, nv - c0);
            kGatherSweep[w - 1](first[t], first[t + 1], row_ptr.data(), col.data(), val.data(), X, ld, c0, Y);
        }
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
