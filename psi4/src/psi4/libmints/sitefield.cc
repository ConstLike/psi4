/*
 * @BEGIN LICENSE
 *
 * Psi4: an open-source quantum chemistry software package
 *
 * Copyright (c) 2007-2026 The Psi4 Developers.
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

#include "psi4/libmints/sitefield.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libmints/integral.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/mcmurchiedavidson.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/vector.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libpsi4util/process.h"
#include "psi4/libqt/qt.h"
#include "libint2/boys.h"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <mutex>
#include <numeric>
#include <random>
#include <span>
#include <tuple>
#include <utility>

#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(__AVX__)
#include <immintrin.h>
#elif defined(__ARM_NEON)
#include <arm_neon.h>
#endif

namespace psi {

namespace {

using Complex = std::complex<double>;

/// (thread index, team size) of the calling thread; (0, 1) without OpenMP.
std::pair<int, int> thread_team() {
#ifdef _OPENMP
    return {omp_get_thread_num(), omp_get_num_threads()};
#else
    return {0, 1};
#endif
}

/// Sites of one register chunk of the block contractions; blocks are padded to a multiple of it.
constexpr size_t kLane = 8;
/// Adjacent site blocks whose level selection shares one descent of the tree (<= 32: a 32-bit mask of blocks).
constexpr size_t kItemBundle = 16;
/// Largest Hermite table of one (sub-)block, doubles (64 KB).
constexpr size_t kBlockDoubles = 8192;

size_t padded_count(size_t count) { return (count + kLane - 1) / kLane * kLane; }

/// Sites per evaluation of order n: kSiteBlock, or kSiteBlock / 2 when count(n) x kSiteBlock doubles exceed
/// kBlockDoubles.
size_t sub_block(int n) {
    return static_cast<size_t>(SiteFieldHermite::count(n)) * kSiteBlock > kBlockDoubles ? kSiteBlock / 2 : kSiteBlock;
}

/// Primitives K per stacked evaluation of order n: the largest K with K count(n) <= ntot (the rows of T) and
/// K count(n) sub_block(n) <= kBlockDoubles, at least 1.
size_t stack_size(int n, size_t ntot) {
    const size_t rows = std::min(ntot, kBlockDoubles / sub_block(n));
    return std::max<size_t>(1, rows / SiteFieldHermite::count(n));
}

/// Sites of the block [first, last): rows[3 s + a] = xyz[first + s][a], the last site repeated up to the padded
/// count; for m > 0 the charges q[x kSiteBlock + s] = C[order[first + s]][x], x < m (zero on the padding).
/// Returns the padded count.
size_t block_setup(double** xyz, double** C, const std::vector<size_t>& order, size_t first, size_t last, size_t m,
                   double* rows, double* q) {
    const size_t count = last - first;
    const size_t padded = padded_count(count);
    for (size_t s = 0; s < padded; ++s) {
        const double* r = xyz[first + std::min(s, count - 1)];
        std::copy(r, r + 3, &rows[3 * s]);
    }
    if (m > 0) {
        std::fill(q, q + m * kSiteBlock, 0.0);
        for (size_t s = 0; s < count; ++s)
            for (size_t x = 0; x < m; ++x) q[x * kSiteBlock + s] = C[order[first + s]][x];
    }
    return padded;
}

/// f(s0, S) for the sub-blocks of sub_block(order) sites of the padded block, with T[(k nt + c) S + s] =
/// T_c(P_k - r_{s0 + s}) for the K primitives k (centre P[k], exponent p[k]), nt = count(order), c < nt, s < S.
template <typename F>
void for_sub_blocks(const SiteFieldHermite& H, int order, size_t K, const std::array<double, 3>* P, const double* p,
                    double t0, const double* rows, size_t padded, double* work, double* T, F f) {
    const size_t width = sub_block(order);
    const size_t nt = SiteFieldHermite::count(order);
    for (size_t s0 = 0; s0 < padded; s0 += width) {
        const size_t S = std::min(width, padded - s0);
        for (size_t k = 0; k < K; ++k)
            H.potentials(order, P[k].data(), p[k], t0, &rows[3 * s0], S, work, &T[k * nt * S]);
        f(s0, S);
    }
}

/// Doubles per SIMD register (kVec) and density columns per register tile (kTile); the tile holds kTile x kLane /
/// kVec register accumulators: 8 on AVX-512 (32 zmm) and AVX (16 ymm), 16 on NEON (32 q), 8 on SSE2 (16 xmm).
/// weigh_block register tile: kWeighC orders c by kWeighX columns x, 16 accumulators with 32 registers, 8 with 16.
#if defined(__AVX512F__)
constexpr size_t kVec = 8, kTile = 8, kWeighC = 4, kWeighX = 4;
#elif defined(__AVX__)
constexpr size_t kVec = 4, kTile = 4, kWeighC = 2, kWeighX = 4;
#elif defined(__ARM_NEON)
constexpr size_t kVec = 2, kTile = 4, kWeighC = 4, kWeighX = 4;
#else
constexpr size_t kVec = 2, kTile = 2, kWeighC = 4, kWeighX = 2;
#endif
static_assert(kLane % kVec == 0, "a register chunk holds whole SIMD registers");

/// One SIMD register of kVec doubles; SimdRegU loads and stores it at any double-aligned address, straight from and
/// to memory.
typedef double SimdReg __attribute__((vector_size(kVec * sizeof(double))));
typedef double SimdRegU __attribute__((vector_size(kVec * sizeof(double)), aligned(alignof(double)), may_alias));

/// Lane-wise fma(x, y, z) of SIMD registers: one vector fused multiply-add instruction where the target has one.
inline SimdReg fma_reg(SimdReg x, SimdReg y, SimdReg z) {
#if defined(__AVX512F__)
    return (SimdReg)_mm512_fmadd_pd((__m512d)x, (__m512d)y, (__m512d)z);
#elif defined(__AVX__) && defined(__FMA__)
    return (SimdReg)_mm256_fmadd_pd((__m256d)x, (__m256d)y, (__m256d)z);
#elif defined(__ARM_NEON)
    return (SimdReg)vfmaq_f64((float64x2_t)z, (float64x2_t)x, (float64x2_t)y);
#else
    SimdReg r;
    for (size_t l = 0; l < kVec; ++l) r[l] = std::fma(x[l], y[l], z[l]);
    return r;
#endif
}

/// SIMD register with every lane d: one broadcast instruction where the target has one.
inline SimdReg broadcast(double d) {
#if defined(__AVX512F__)
    return (SimdReg)_mm512_set1_pd(d);
#elif defined(__AVX__)
    return (SimdReg)_mm256_set1_pd(d);
#elif defined(__ARM_NEON)
    return (SimdReg)vdupq_n_f64(d);
#else
    SimdReg r;
    for (size_t l = 0; l < kVec; ++l) r[l] = d;
    return r;
#endif
}

/// Sum of the kVec lanes of v.
inline double hsum(SimdReg v) {
#if defined(__AVX512F__)
    return _mm512_reduce_add_pd((__m512d)v);
#elif defined(__AVX__)
    __m128d h = _mm_add_pd(_mm256_castpd256_pd128((__m256d)v), _mm256_extractf128_pd((__m256d)v, 1));
    return _mm_cvtsd_f64(_mm_add_sd(h, _mm_unpackhi_pd(h, h)));
#elif defined(__ARM_NEON)
    return vaddvq_f64((float64x2_t)v);
#else
    double s = v[0];
    for (size_t l = 1; l < kVec; ++l) s += v[l];
    return s;
#endif
}

/// out[i stride + l] += sign sum_{k, c} D[(k nt + c) m + x0 + i] row(k, c)[l], i < W, l < kLane, k < K, c < nt in
/// increasing order of k nt + c, sign = +1 or -1; one register accumulator per (i, kVec sites), each term one fused
/// multiply-add fma(d, sign t, a).
template <size_t W, int sign, typename Row>
void tile(size_t K, size_t nt, size_t m, size_t x0, const double* D, const Row& row, double* out, size_t stride) {
    constexpr size_t J = kLane / kVec;
    SimdReg a[W][J];
#pragma GCC unroll 16
    for (size_t i = 0; i < W; ++i)
#pragma GCC unroll 16
        for (size_t j = 0; j < J; ++j) a[i][j] = *reinterpret_cast<const SimdRegU*>(&out[i * stride + j * kVec]);
    const double* dc = &D[x0];
    for (size_t k = 0; k < K; ++k)
        for (size_t c = 0; c < nt; ++c, dc += m) {
            const double* r = row(k, c);
            SimdReg t[J];
#pragma GCC unroll 16
            for (size_t j = 0; j < J; ++j) {
                t[j] = *reinterpret_cast<const SimdRegU*>(&r[j * kVec]);
                if constexpr (sign < 0) t[j] = -t[j];
            }
#pragma GCC unroll 16
            for (size_t i = 0; i < W; ++i) {
                const SimdReg d = broadcast(dc[i]);
#pragma GCC unroll 16
                for (size_t j = 0; j < J; ++j) a[i][j] = fma_reg(d, t[j], a[i][j]);
            }
        }
#pragma GCC unroll 16
    for (size_t i = 0; i < W; ++i)
#pragma GCC unroll 16
        for (size_t j = 0; j < J; ++j) *reinterpret_cast<SimdRegU*>(&out[i * stride + j * kVec]) = a[i][j];
}

/// tile<r> for the last r < kTile density columns.
template <size_t W, int sign, typename Row>
void tile_rest(size_t r, size_t K, size_t nt, size_t m, size_t x0, const double* D, const Row& row, double* out,
               size_t stride) {
    if constexpr (W > 0) {
        if (r == W)
            tile<W, sign>(K, nt, m, x0, D, row, out, stride);
        else
            tile_rest<W - 1, sign>(r, K, nt, m, x0, D, row, out, stride);
    }
}

/// out[x stride + l] += sign sum_{k, c} D[(k nt + c) m + x] row(k, c)[l] for x < m, l < kLane, kTile densities per
/// pass over the rows.
template <int sign, typename Row>
void tile_columns(size_t K, size_t nt, size_t m, const double* D, const Row& row, double* out, size_t stride) {
    size_t x0 = 0;
    for (; x0 + kTile <= m; x0 += kTile) tile<kTile, sign>(K, nt, m, x0, D, row, &out[x0 * stride], stride);
    if (x0 < m) tile_rest<kTile - 1, sign>(m - x0, K, nt, m, x0, D, row, &out[x0 * stride], stride);
}

/// acc[x stride + s] -= sum_c D[c m + x] T[c S + s] for s < S (S a multiple of kLane), x < m, c < nt; per (x, s)
/// the sum runs over c in increasing order.
void contract_block(size_t nt, size_t m, const double* D, const double* T, size_t S, double* acc, size_t stride) {
    for (size_t s0 = 0; s0 < S; s0 += kLane)
        tile_columns<-1>(1, nt, m, D, [T, S, s0](size_t, size_t c) { return &T[c * S + s0]; }, &acc[s0], stride);
}

/// g[(a m + x) stride + s] += sum_{k, c} D[(k nt + c) m + x] T[(k ntd + raise[c][a]) S + s] for s < S (S a multiple
/// of kLane), a < 3, x < m, k < K, c < nt; per (a, x, s) the sum runs over k nt + c in increasing order.
void raise_block(size_t K, size_t nt, size_t ntd, size_t m, const double* D,
                 const std::vector<std::array<int, 3>>& raise, const double* T, size_t S, double* g, size_t stride) {
    const std::array<int, 3>* up = raise.data();
    for (size_t s0 = 0; s0 < S; s0 += kLane)
        for (int a = 0; a < 3; ++a)
            tile_columns<1>(
                K, nt, m, D, [up, a, T, S, s0, ntd](size_t k, size_t c) { return &T[(k * ntd + up[c][a]) * S + s0]; },
                &g[a * m * stride + s0], stride);
}

/// Target count of independent register accumulators of a weigh_block tile (see weigh_registers).
constexpr size_t kWeighChains = 8;

/// Registers per (c, x) of a Wc x Wx tile: the largest power of two J <= kLane / kVec with J Wc Wx <= kWeighChains,
/// at least 1.
constexpr size_t weigh_registers(size_t Wc, size_t Wx) {
    size_t J = 1;
    while (2 * J <= kLane / kVec && 2 * J * Wc * Wx <= kWeighChains) J *= 2;
    return J;
}

/// w[(c0 + i) m + x0 + k] += sum_s q[(x0 + k) stride + s] T[(c0 + i) S + s] for i < Wc, k < Wx, s < S (S a multiple
/// of kLane); per (i, k) the sites in J kVec register partial sums a[j][l] += q_s T_s, s = J kVec r + kVec j + l (one
/// fma per term), then a pairwise register sum a[j] += a[j + h], h = J/2, J/4, ..., 1, and hsum(a[0]).
template <size_t Wc, size_t Wx>
void weigh_tile(size_t c0, size_t x0, size_t m, const double* q, size_t stride, const double* T, size_t S, double* w) {
    constexpr size_t J = weigh_registers(Wc, Wx);
    SimdReg a[Wc][Wx][J];
#pragma GCC unroll 16
    for (size_t i = 0; i < Wc; ++i)
#pragma GCC unroll 16
        for (size_t k = 0; k < Wx; ++k)
#pragma GCC unroll 16
            for (size_t j = 0; j < J; ++j) a[i][k][j] = SimdReg{};
    for (size_t s = 0; s < S; s += J * kVec) {
        SimdReg t[Wc][J], u[Wx][J];
#pragma GCC unroll 16
        for (size_t i = 0; i < Wc; ++i)
#pragma GCC unroll 16
            for (size_t j = 0; j < J; ++j) t[i][j] = *reinterpret_cast<const SimdRegU*>(&T[(c0 + i) * S + s + j * kVec]);
#pragma GCC unroll 16
        for (size_t k = 0; k < Wx; ++k)
#pragma GCC unroll 16
            for (size_t j = 0; j < J; ++j)
                u[k][j] = *reinterpret_cast<const SimdRegU*>(&q[(x0 + k) * stride + s + j * kVec]);
#pragma GCC unroll 16
        for (size_t i = 0; i < Wc; ++i)
#pragma GCC unroll 16
            for (size_t k = 0; k < Wx; ++k)
#pragma GCC unroll 16
                for (size_t j = 0; j < J; ++j) a[i][k][j] = fma_reg(u[k][j], t[i][j], a[i][k][j]);
    }
#pragma GCC unroll 16
    for (size_t i = 0; i < Wc; ++i)
#pragma GCC unroll 16
        for (size_t k = 0; k < Wx; ++k) {
#pragma GCC unroll 16
            for (size_t h = J / 2; h > 0; h /= 2)
#pragma GCC unroll 16
                for (size_t j = 0; j < h; ++j) a[i][k][j] += a[i][k][j + h];
            w[(c0 + i) * m + x0 + k] += hsum(a[i][k][0]);
        }
}

/// weigh_tile<Wc, r> for the last r < kWeighX columns.
template <size_t Wc, size_t Wx>
void weigh_tile_rest(size_t r, size_t c0, size_t x0, size_t m, const double* q, size_t stride, const double* T,
                     size_t S, double* w) {
    if constexpr (Wx > 0) {
        if (r == Wx)
            weigh_tile<Wc, Wx>(c0, x0, m, q, stride, T, S, w);
        else
            weigh_tile_rest<Wc, Wx - 1>(r, c0, x0, m, q, stride, T, S, w);
    }
}

/// Orders c0 .. c0 + Wc - 1 over the columns x0 .. m - 1, kWeighX columns per tile.
template <size_t Wc>
void weigh_rows(size_t c0, size_t x0, size_t m, const double* q, size_t stride, const double* T, size_t S, double* w) {
    for (; x0 + kWeighX <= m; x0 += kWeighX) weigh_tile<Wc, kWeighX>(c0, x0, m, q, stride, T, S, w);
    if (x0 < m) weigh_tile_rest<Wc, kWeighX - 1>(m - x0, c0, x0, m, q, stride, T, S, w);
}

/// weigh_rows<r> for the last r < kWeighC orders.
template <size_t Wc>
void weigh_rows_rest(size_t r, size_t c0, size_t x0, size_t m, const double* q, size_t stride, const double* T,
                     size_t S, double* w) {
    if constexpr (Wc > 0) {
        if (r == Wc)
            weigh_rows<Wc>(c0, x0, m, q, stride, T, S, w);
        else
            weigh_rows_rest<Wc - 1>(r, c0, x0, m, q, stride, T, S, w);
    }
}

/// Columns of weigh_block with x in the register: m rounded down to a multiple of kVec on AVX-512, none elsewhere.
size_t register_columns(size_t m) { return kVec == 8 ? m / kVec * kVec : 0; }

/// w[(c0 + i) m + x0 + l] += sum_s T[(c0 + i) S + s] qs[s mv + x0 + l] for i < Wc, l < kVec, s < S (S a multiple of
/// kLane): P = bit_floor(kWeighChains / Wc) register partial sums per row, a[i][p] += T_s qs_s over s = P r + p (one
/// broadcast fma per term), then a pairwise register sum a[i][p] += a[i][p + h], h = P/2, ..., 1, added to w.
template <size_t Wc>
void weigh_xtile(size_t c0, size_t x0, size_t m, const double* qs, size_t mv, const double* T, size_t S, double* w) {
    constexpr size_t P = std::bit_floor(kWeighChains / Wc);
    SimdReg a[Wc][P];
#pragma GCC unroll 16
    for (size_t i = 0; i < Wc; ++i)
#pragma GCC unroll 16
        for (size_t p = 0; p < P; ++p) a[i][p] = SimdReg{};
    for (size_t s = 0; s < S; s += P) {
#pragma GCC unroll 16
        for (size_t p = 0; p < P; ++p) {
            const SimdReg u = *reinterpret_cast<const SimdRegU*>(&qs[(s + p) * mv + x0]);
#pragma GCC unroll 16
            for (size_t i = 0; i < Wc; ++i) a[i][p] = fma_reg(broadcast(T[(c0 + i) * S + s + p]), u, a[i][p]);
        }
    }
#pragma GCC unroll 16
    for (size_t i = 0; i < Wc; ++i) {
#pragma GCC unroll 16
        for (size_t h = P / 2; h > 0; h /= 2)
#pragma GCC unroll 16
            for (size_t p = 0; p < h; ++p) a[i][p] += a[i][p + h];
        SimdRegU* out = reinterpret_cast<SimdRegU*>(&w[(c0 + i) * m + x0]);
        *out = *out + a[i][0];
    }
}

/// weigh_xtile<r> for the last r < kWeighChains orders.
template <size_t Wc>
void weigh_xtile_rest(size_t r, size_t c0, size_t x0, size_t m, const double* qs, size_t mv, const double* T, size_t S,
                      double* w) {
    if constexpr (Wc > 0) {
        if (r == Wc)
            weigh_xtile<Wc>(c0, x0, m, qs, mv, T, S, w);
        else
            weigh_xtile_rest<Wc - 1>(r, c0, x0, m, qs, mv, T, S, w);
    }
}

/// w[c m + x] += sum_s q_s,x T[c S + s] for s < S (S a multiple of kLane), x < m, c < nt. The columns x < mv =
/// register_columns(m) from qs[s mv + x] (site-major) in tiles of kWeighChains orders c by one register of kVec
/// columns; the columns x >= mv from q[x stride + s] in register tiles of kWeighC x kWeighX (c, x).
void weigh_block(size_t nt, size_t m, const double* q, size_t stride, const double* qs, const double* T, size_t S,
                 double* w) {
    const size_t mv = register_columns(m);
    for (size_t x0 = 0; x0 < mv; x0 += kVec) {
        size_t c0 = 0;
        for (; c0 + kWeighChains <= nt; c0 += kWeighChains) weigh_xtile<kWeighChains>(c0, x0, m, qs, mv, T, S, w);
        if (c0 < nt) weigh_xtile_rest<kWeighChains - 1>(nt - c0, c0, x0, m, qs, mv, T, S, w);
    }
    if (mv == m) return;
    size_t c0 = 0;
    for (; c0 + kWeighC <= nt; c0 += kWeighC) weigh_rows<kWeighC>(c0, mv, m, q, stride, T, S, w);
    if (c0 < nt) weigh_rows_rest<kWeighC - 1>(nt - c0, c0, mv, m, q, stride, T, S, w);
}

/// qs[s mv + x] = q[x kSiteBlock + s] for s < kSiteBlock, x < mv: the first mv charge columns of a block site-major.
void site_major(const double* q, size_t mv, double* qs) {
    for (size_t s = 0; s < kSiteBlock; ++s)
        for (size_t x = 0; x < mv; ++x) qs[s * mv + x] = q[x * kSiteBlock + s];
}

/// Position of the Hermite component (t, u, v) of order n = t + u + v: count(n - 1) components of lower order, then
/// CCA order inside order n (t decreasing, then v increasing), (n - t)(n - t + 1)/2 + v.
constexpr int hermite_position(int t, int u, int v) {
    const int n = t + u + v;
    return SiteFieldHermite::count(n - 1) + (n - t) * (n - t + 1) / 2 + v;
}

/// Recursion of a component x = (t, u, v) of order > 0 on its first nonzero axis a (SiteFieldHermite):
/// m1 = position of x - e_a, m2 = position of x - 2 e_a (-1 for x_a = 1), coef = x_a - 1.
struct HermiteStep {
    int axis, m1, m2, coef;
};
constexpr HermiteStep hermite_step(std::array<int, 3> x) {
    const int a = x[0] > 0 ? 0 : (x[1] > 0 ? 1 : 2);
    HermiteStep step{a, -1, -1, x[a] - 1};
    --x[a];
    step.m1 = hermite_position(x[0], x[1], x[2]);
    if (x[a] >= 1) {
        --x[a];
        step.m2 = hermite_position(x[0], x[1], x[2]);
    }
    return step;
}

/// Highest order whose recursion potentials runs in registers, kVec sites at a time.
constexpr int kRegisterOrder = 8;

/// hermite_step of every component of order 1 .. kRegisterOrder at its position (position 0 unused).
constexpr std::array<HermiteStep, SiteFieldHermite::count(kRegisterOrder)> register_steps() {
    std::array<HermiteStep, SiteFieldHermite::count(kRegisterOrder)> steps{};
    for (int n = 1; n <= kRegisterOrder; ++n)
        for (int t = n; t >= 0; --t)
            for (int v = 0; v <= n - t; ++v) steps[hermite_position(t, n - t - v, v)] = hermite_step({t, n - t - v, v});
    return steps;
}
constexpr auto kRegisterSteps = register_steps();

/// The levels of SiteFieldHermite::potentials of order N for kVec sites at a time (S a multiple of kVec), with
/// R^(j)_c of the kVec sites held in registers: PC[a S + s] = (P - r_s)_a, base[j S + s] = R^(j)_000; T[c S + s] =
/// R^(0)_c. Each element takes the operations of the loop over S in potentials.
template <int N>
void register_levels(const double* PC, const double* base, size_t S, double* T) {
    constexpr int nt = SiteFieldHermite::count(N);
    for (size_t s0 = 0; s0 < S; s0 += kVec) {
        const SimdReg pc[3] = {*reinterpret_cast<const SimdRegU*>(&PC[s0]),
                               *reinterpret_cast<const SimdRegU*>(&PC[S + s0]),
                               *reinterpret_cast<const SimdRegU*>(&PC[2 * S + s0])};
        SimdReg R[nt];
#pragma GCC unroll 64
        for (int j = N; j >= 0; --j) {
#pragma GCC unroll 1024
            for (int c = SiteFieldHermite::count(N - j) - 1; c >= 1; --c) {
                const HermiteStep& step = kRegisterSteps[c];
                const SimdReg pa = pc[step.axis];
                if (step.m2 >= 0) {
                    const double k = step.coef;
                    for (size_t l = 0; l < kVec; ++l) R[c][l] = std::fma(k, R[step.m2][l], pa[l] * R[step.m1][l]);
                } else {
                    R[c] = pa * R[step.m1];
                }
            }
            R[0] = *reinterpret_cast<const SimdRegU*>(&base[j * S + s0]);
        }
#pragma GCC unroll 1024
        for (int c = 0; c < nt; ++c) *reinterpret_cast<SimdRegU*>(&T[c * S + s0]) = R[c];
    }
}

/// register_levels<n> for n <= N.
template <int N>
void register_levels_upto(int n, const double* PC, const double* base, size_t S, double* T) {
    if constexpr (N >= 0) {
        if (n == N)
            register_levels<N>(PC, base, S, T);
        else
            register_levels_upto<N - 1>(n, PC, base, S, T);
    }
}

/// Grid of the split exponents theta of the screening bound.
constexpr int kNtheta = 10;
constexpr double kTheta[kNtheta] = {0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50};
/// theta = 0: the only split of the value factor of an s shell (its factor is 1 for every theta).
constexpr double kThetaZero[1] = {0.0};
/// Split of the shell-pair prefilter.
constexpr double kThetaPrefilter = 0.25;

/// log of max_r r^n exp(-theta alpha r^2) = (n / (2 e theta alpha))^(n/2); 0 for n = 0.
double log_power_max(int n, double theta, double alpha) {
    return n == 0 ? 0.0 : 0.5 * n * std::log(n / (2.0 * M_E * theta * alpha));
}

/// log of the value factor (l / (2 e theta alpha))^(l/2) of a primitive of angular momentum l.
double log_value_factor(int l, double theta, double alpha) { return log_power_max(l, theta, alpha); }

/// log of the derivative factor l ((l-1)/(2 e theta alpha))^((l-1)/2) + 2 alpha ((l+1)/(2 e theta alpha))^((l+1)/2)
/// of a primitive of angular momentum l (first term absent for l = 0).
double log_derivative_factor(int l, double theta, double alpha) {
    const double low = l == 0 ? 0.0 : l * std::exp(log_power_max(l - 1, theta, alpha));
    return std::log(low + 2.0 * alpha * std::exp(log_power_max(l + 1, theta, alpha)));
}

/// Screening data of one shell: log|c_i| of the primitives, log value factors on the value thetas
/// (nprim x nvalue) and log derivative factors on kTheta (nprim x kNtheta), the prefilter sums S, S' and the
/// smallest exponent.
struct ShellBound {
    int l = 0;
    int nprim = 0;
    int nfunction = 0;
    std::array<double, 3> O{};
    const double* alpha = nullptr;
    double log_g = 0.0;
    std::vector<double> log_c;
    const double* value_theta = nullptr;
    int nvalue = 0;
    std::vector<double> log_value;
    std::vector<double> log_derivative;
    double alpha_min = 0.0;
    double S = 0.0;
    double S_derivative = 0.0;
};

/// min over theta_a, theta_b of fa[a] + fb[b] + log(2 pi / p') - mu' AB^2,
/// alpha' = (1 - theta_a) alpha, beta' = (1 - theta_b) beta, p' = alpha' + beta', mu' = alpha' beta' / p'.
double min_log_bound(double alpha, const double* ta, const double* fa, int na, double beta, const double* tb,
                     const double* fb, int nb, double ab2) {
    double best = std::numeric_limits<double>::infinity();
    for (int a = 0; a < na; ++a) {
        const double a1 = (1.0 - ta[a]) * alpha;
        for (int b = 0; b < nb; ++b) {
            const double b1 = (1.0 - tb[b]) * beta;
            const double p = a1 + b1;
            best = std::min(best, fa[a] + fb[b] + std::log(2.0 * M_PI / p) - a1 * b1 / p * ab2);
        }
    }
    return best;
}

/// Interleaves the low 21 bits of x with two zero bits between each.
std::uint64_t spread_bits(std::uint64_t x) {
    x &= 0x1fffffULL;
    x = (x | x << 32) & 0x1f00000000ffffULL;
    x = (x | x << 16) & 0x1f0000ff0000ffULL;
    x = (x | x << 8) & 0x100f00f00f00f00fULL;
    x = (x | x << 4) & 0x10c30c30c30c30c3ULL;
    x = (x | x << 2) & 0x1249249249249249ULL;
    return x;
}

/// A candidate of the drop order: primitive pair (i, j) of shell pair `pair`, or the whole shell pair
/// (i = j = kWhole) for a prefiltered one.
struct DropItem {
    double w;
    size_t pair;
    std::uint16_t i, j;
};
constexpr std::uint16_t kWhole = std::numeric_limits<std::uint16_t>::max();

/// Sorts v by the strict weak order less: nchunk contiguous chunks sorted in parallel, then ceil(log2 nchunk) rounds
/// of pairwise std::merge (parallel over the pairs) between v and one buffer; std::sort without OpenMP. Under a total
/// order of distinct keys the result does not depend on nchunk.
template <class Item, class Less>
void parallel_sort(std::vector<Item>& v, Less less, int nthreads) {
#ifdef _OPENMP
    const size_t nchunk = std::max<size_t>(1, std::min<size_t>(nthreads, v.size() / 16384));
#else
    const size_t nchunk = 1;
#endif
    if (nchunk == 1) {
        std::sort(v.begin(), v.end(), less);
        return;
    }
    std::vector<size_t> bound(nchunk + 1);
    for (size_t c = 0; c <= nchunk; ++c) bound[c] = v.size() * c / nchunk;
#pragma omp parallel for schedule(static, 1) num_threads(nthreads)
    for (size_t c = 0; c < nchunk; ++c) std::sort(v.begin() + bound[c], v.begin() + bound[c + 1], less);
    std::vector<Item> buffer(v.size());
    Item* from = v.data();
    Item* to = buffer.data();
    for (size_t width = 1; width < nchunk; width *= 2) {
        const size_t npair = (nchunk + 2 * width - 1) / (2 * width);
#pragma omp parallel for schedule(static, 1) num_threads(nthreads)
        for (size_t k = 0; k < npair; ++k) {
            const size_t lo = bound[2 * k * width];
            const size_t mid = bound[std::min(nchunk, (2 * k + 1) * width)];
            const size_t hi = bound[std::min(nchunk, (2 * k + 2) * width)];
            std::merge(from + lo, from + mid, from + mid, from + hi, to + lo, less);
        }
        std::swap(from, to);
    }
    if (from != v.data()) v.swap(buffer);
}

/// Concatenation of rows[0], rows[1], ... (parallel copy at the row offsets).
template <class Item>
std::vector<Item> concatenate(const std::vector<std::vector<Item>>& rows, int nthreads) {
    std::vector<size_t> offset(rows.size() + 1, 0);
    for (size_t r = 0; r < rows.size(); ++r) offset[r + 1] = offset[r] + rows[r].size();
    std::vector<Item> out(offset.back());
#pragma omp parallel for schedule(dynamic, 16) num_threads(nthreads)
    for (size_t r = 0; r < rows.size(); ++r) std::copy(rows[r].begin(), rows[r].end(), out.begin() + offset[r]);
    return out;
}

/// Q(n + 1/2, T) = erfc(sqrt T) + exp(-T) sum_{j<n} T^(j+1/2) / Gamma(j + 3/2), the relative error of the
/// asymptotic F_n(T) = Gamma(n + 1/2) / (2 T^(n+1/2)).
double upper_gamma_half(int n, double T) {
    double sum = std::erfc(std::sqrt(T));
    for (int j = 0; j < n; ++j) sum += std::exp(-T + (j + 0.5) * std::log(T) - std::lgamma(j + 1.5));
    return sum;
}

/// T0 with Q(n + 1/2, T0) = target, by bisection (Q decreases in T).
double asymptotic_threshold(int n, double target) {
    double lo = 0.0;
    double hi = 1.0;
    while (upper_gamma_half(n, hi) > target) hi *= 2.0;
    for (int it = 0; it < 200 && hi - lo > 1e-12 * hi; ++it) {
        const double mid = 0.5 * (lo + hi);
        (upper_gamma_half(n, mid) > target ? lo : hi) = mid;
    }
    return hi;
}

/// Per-thread buffers of the Hermite coefficients E of one primitive pair (angular momenta <= max_am) and of
/// one derivative factor E'.
struct HermiteE {
    std::vector<double> x, y, z, d;
    explicit HermiteE(int max_am) {
        const size_t size = (max_am + 1) * (max_am + 2) * (2 * max_am + 2);
        x.resize(size);
        y.resize(size);
        z.resize(size);
        d.resize(2 * max_am + 2);
    }
};

/// f(c1 ncart_Q + c2, index, value) for every Cartesian pair (c1, c2) of the primitive pair (i, j) of shells
/// s1, s2 (CCA order) and every Hermite component (t, u, v), t <= l1x + l2x, ...:
///     value = H^{c1 c2}_tuv = (pi/p)^(3/2) c_i c_j E^x_t E^y_u E^z_v,   index = tuv_index[(t D + u) D + v].
template <typename F>
void for_each_hermite(const libint2::Shell& s1, const libint2::Shell& s2, int i, int j,
                      const std::array<double, 3>& Pk, const std::vector<std::vector<std::array<int, 3>>>& cca,
                      const std::vector<int>& tuv_index, int D, HermiteE& E, F f) {
    const int l1 = s1.contr[0].l;
    const int l2 = s2.contr[0].l;
    const double a = s1.alpha[i];
    const double b = s2.alpha[j];
    const double p = a + b;
    const double pref = std::pow(M_PI / p, 1.5) * s1.contr[0].coeff[i] * s2.contr[0].coeff[j];
    mdintegrals::fill_E_matrix(l1, l2, Pk, s1.O, s2.O, a, b, E.x, E.y, E.z);
    const int edim2 = l2 + 1;
    const int edim3 = l1 + l2 + 2;
    const auto& comps1 = cca[l1];
    const auto& comps2 = cca[l2];
    const int nc2 = comps2.size();
    for (int c1 = 0; c1 < static_cast<int>(comps1.size()); ++c1)
        for (int c2 = 0; c2 < nc2; ++c2) {
            const auto& x1 = comps1[c1];
            const auto& x2 = comps2[c2];
            const double* ex = &E.x[edim3 * (x2[0] + edim2 * x1[0])];
            const double* ey = &E.y[edim3 * (x2[1] + edim2 * x1[1])];
            const double* ez = &E.z[edim3 * (x2[2] + edim2 * x1[2])];
            const int cc = c1 * nc2 + c2;
            for (int t = 0; t <= x1[0] + x2[0]; ++t)
                for (int u = 0; u <= x1[1] + x2[1]; ++u) {
                    const double etu = pref * ex[t] * ey[u];
                    const int base = (t * D + u) * D;
                    for (int v = 0; v <= x1[2] + x2[2]; ++v) f(cc, tuv_index[base + v], etu * ez[v]);
                }
        }
}

/// f(c1 ncart_Q + c2, d, index, value) for the six atom derivative distributions d = 3 centre + axis (centre 0
/// the centre A of s1, 1 the centre B of s2) of every Cartesian pair (c1, c2) of the primitive pair (i, j):
///     value = (pi/p)^(3/2) c_i c_j E'_t E_u E_v, the factor E' on the axis of d,
///     E'^{ab}_t = 2 alpha E^{a+1,b}_t - a E^{a-1,b}_t (A),   E'^{ab}_t = 2 beta E^{a,b+1}_t - b E^{a,b-1}_t (B),
/// t <= a + b + 1 on that axis; E comes from fill_E_matrix(l1 + 1, l2 + 1) at the same P_k, so E (HermiteE)
/// must be sized for max_am + 1.
template <typename F>
void for_each_hermite_derivative(const libint2::Shell& s1, const libint2::Shell& s2, int i, int j,
                                 const std::array<double, 3>& Pk,
                                 const std::vector<std::vector<std::array<int, 3>>>& cca,
                                 const std::vector<int>& tuv_index, int D, HermiteE& E, F f) {
    const int l1 = s1.contr[0].l;
    const int l2 = s2.contr[0].l;
    const double a = s1.alpha[i];
    const double b = s2.alpha[j];
    const double p = a + b;
    const double pref = std::pow(M_PI / p, 1.5) * s1.contr[0].coeff[i] * s2.contr[0].coeff[j];
    mdintegrals::fill_E_matrix(l1 + 1, l2 + 1, Pk, s1.O, s2.O, a, b, E.x, E.y, E.z);
    const int edim2 = l2 + 2;
    const int edim3 = l1 + l2 + 4;
    const std::vector<double>* table[3] = {&E.x, &E.y, &E.z};
    // E^{ia,ib}_t of an axis; zero beyond t = ia + ib.
    auto row = [&](int axis, int ia, int ib) { return &(*table[axis])[edim3 * (ib + edim2 * ia)]; };
    const auto& comps1 = cca[l1];
    const auto& comps2 = cca[l2];
    const int nc2 = comps2.size();
    for (int c1 = 0; c1 < static_cast<int>(comps1.size()); ++c1)
        for (int c2 = 0; c2 < nc2; ++c2) {
            const auto& x1 = comps1[c1];
            const auto& x2 = comps2[c2];
            const int cc = c1 * nc2 + c2;
            for (int centre = 0; centre < 2; ++centre)
                for (int ax = 0; ax < 3; ++ax) {
                    const int ia = x1[ax], ib = x2[ax];
                    const double* up = centre == 0 ? row(ax, ia + 1, ib) : row(ax, ia, ib + 1);
                    const int low = centre == 0 ? ia : ib;
                    const double* down = low > 0 ? (centre == 0 ? row(ax, ia - 1, ib) : row(ax, ia, ib - 1)) : nullptr;
                    const double two = 2.0 * (centre == 0 ? a : b);
                    for (int t = 0; t <= ia + ib + 1; ++t) E.d[t] = two * up[t] - (down ? low * down[t] : 0.0);
                    const double* f1[3];
                    int n1[3];
                    for (int k = 0; k < 3; ++k) {
                        f1[k] = k == ax ? E.d.data() : row(k, x1[k], x2[k]);
                        n1[k] = x1[k] + x2[k] + (k == ax ? 1 : 0);
                    }
                    for (int t = 0; t <= n1[0]; ++t)
                        for (int u = 0; u <= n1[1]; ++u) {
                            const double etu = pref * f1[0][t] * f1[1][u];
                            const int base = (t * D + u) * D;
                            for (int v = 0; v <= n1[2]; ++v) f(cc, 3 * centre + ax, tuv_index[base + v], etu * f1[2][v]);
                        }
                }
        }
}

std::vector<std::vector<std::array<int, 3>>> cca_components(int max_am) {
    std::vector<std::vector<std::array<int, 3>>> cca;
    for (int l = 0; l <= max_am; ++l) cca.push_back(mdintegrals::generate_am_components_cca(l));
    return cca;
}

double distance(const double* x, const double* y) {
    return std::sqrt((x[0] - y[0]) * (x[0] - y[0]) + (x[1] - y[1]) * (x[1] - y[1]) + (x[2] - y[2]) * (x[2] - y[2]));
}

/// A block sphere (centre, radius) lies outside the bounding sphere of a pair: |C_pair - C_block| - r_block >= r_pair.
bool outside(const std::array<double, 4>& pair, const std::array<double, 4>& block) {
    return distance(pair.data(), block.data()) - block[3] >= pair[3];
}

/// Regroups items given block by block by their key: for_items(b, f) calls f(key, value) for each item of block b;
/// on return out[offset[k] .. offset[k + 1]) = (b, value) of key k in increasing b. The blocks are split into one
/// contiguous chunk per thread; at[c nkey + k] counts the items of key k in chunk c, then becomes their position
/// within key k (the items of the chunks before c), so every chunk fills its own places in block order, without
/// shared counters. A key occurs at most once per block (positions within a key fit 32 bits as block indices do).
template <class Value, class ForItems>
void group_by_key(size_t nblock, size_t nkey, int nthreads, ForItems for_items, std::vector<size_t>& offset,
                  std::vector<std::pair<std::uint32_t, Value>>& out) {
    const size_t nchunk = std::max<size_t>(1, std::min<size_t>(nthreads, nblock));
    auto first = [&](size_t c) { return c * nblock / nchunk; };
    std::vector<std::uint32_t> at(nchunk * nkey, 0);
#pragma omp parallel for schedule(static, 1) num_threads(nthreads)
    for (size_t c = 0; c < nchunk; ++c) {
        std::uint32_t* count = &at[c * nkey];
        for (size_t b = first(c); b < first(c + 1); ++b) for_items(b, [&](size_t k, Value) { ++count[k]; });
    }
    offset.assign(nkey + 1, 0);
#pragma omp parallel for schedule(static) num_threads(nthreads)
    for (size_t k = 0; k < nkey; ++k) {
        std::uint32_t total = 0;
        for (size_t c = 0; c < nchunk; ++c) {
            const std::uint32_t n = at[c * nkey + k];
            at[c * nkey + k] = total;
            total += n;
        }
        offset[k + 1] = total;
    }
    for (size_t k = 0; k < nkey; ++k) offset[k + 1] += offset[k];
    out.resize(offset[nkey]);
#pragma omp parallel for schedule(static, 1) num_threads(nthreads)
    for (size_t c = 0; c < nchunk; ++c) {
        std::uint32_t* place = &at[c * nkey];
        for (size_t b = first(c); b < first(c + 1); ++b)
            for_items(b, [&](size_t k, Value v) { out[offset[k] + place[k]++] = {static_cast<std::uint32_t>(b), v}; });
    }
}

// Scaled solid harmonics. Full tables hold m = -l .. l at l^2 + l + m; packed real tables hold m >= 0 at
// l^2 (m = 0, real part) and l^2 + 2m - 1, l^2 + 2m (real and imaginary parts of m > 0): (L + 1)^2 reals.
// Every table of this file satisfies X_{l,-m} = (-1)^m conj(X_lm); the pairing of two of them is
//     <A, B> = sum_l sum_{m=-l..l} A_lm B_lm = sum_l (A_l0 B_l0 + 2 sum_{m>0} Re(A_lm B_lm)).

int full_index(int l, int m) { return l * l + l + m; }
int packed_size(int L) { return (L + 1) * (L + 1); }

/// R_lm(r), l <= L, all m:
///     R_00 = 1, R_ll = -(x + i y) R_{l-1,l-1} / (2l),
///     R_lm = ((2l - 1) z R_{l-1,m} - r^2 R_{l-2,m}) / ((l + m)(l - m)) (m < l), R_{l,-m} = (-1)^m conj(R_lm).
void regular_harmonics(int L, const double* r, Complex* R) {
    const double r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
    const Complex xy(r[0], r[1]);
    R[0] = 1.0;
    for (int l = 1; l <= L; ++l) {
        R[full_index(l, l)] = -xy * R[full_index(l - 1, l - 1)] / (2.0 * l);
        for (int m = 0; m < l; ++m) {
            const Complex prev2 = (m <= l - 2) ? R[full_index(l - 2, m)] : Complex(0.0);
            R[full_index(l, m)] = ((2 * l - 1) * r[2] * R[full_index(l - 1, m)] - r2 * prev2) /
                                  static_cast<double>((l + m) * (l - m));
        }
        for (int m = 1; m <= l; ++m) R[full_index(l, -m)] = (m % 2 ? -1.0 : 1.0) * std::conj(R[full_index(l, m)]);
    }
}

/// Register groups of kVec sites per sweep of irregular_rows and far_charge_block.
constexpr size_t kSweep = 4;
static_assert(kSiteBlock % (kSweep * kVec) == 0, "a block holds whole sweeps");

/// Far kernels, kFarFused = kVec >= 4 (AVX-512, AVX2): the harmonics are contracted from the registers for every
/// density / charge column count. kVec = 2 (NEON, SSE2): from the registers only for one density / one charge column;
/// more columns go through stored rows (irregular_rows) and C_DGEMM.
constexpr bool kFarFused = kVec >= 4;

/// Packed plain I_lm(r_s), l <= L, of the G kVec sites r_s = (X[s], Y[s], Z[s]), by (r^2 = x^2 + y^2 + z^2)
///     I_00 = 1/r, I_mm = -(2m - 1)(x + i y) I_{m-1,m-1} / r^2,
///     I_lm = ((2l - 1) z I_{l-1,m} - ((l - 1)^2 - m^2) I_{l-2,m}) / r^2 (l > m, I_{m-1,m} = 0),
/// the real (m = 0) or real and imaginary (m > 0) components each by the same real recurrence; m outer, l inner,
/// in registers. Each packed slot p (l^2 for m = 0; l^2 + 2m - 1 real, l^2 + 2m imaginary for m > 0) is formed
/// once, in that order, and handed to use(p, I) with I[g], g < G, the register of the sites
/// g kVec .. g kVec + kVec - 1 of the sweep; I is valid only during the call.
template <size_t G, typename Use>
inline void irregular_sweep(int L, const double* X, const double* Y, const double* Z, Use use) {
    auto load = [](const double* p) { return *reinterpret_cast<const SimdRegU*>(p); };
    alignas(64) double inv2[G * kVec], inv[G * kVec];
    for (size_t s = 0; s < G * kVec; ++s) {
        inv2[s] = 1.0 / (X[s] * X[s] + Y[s] * Y[s] + Z[s] * Z[s]);
        inv[s] = std::sqrt(inv2[s]);
    }
    SimdReg x[G], y[G], z[G], i2[G], dre[G], dim[G], a1r[G], a1i[G], a2r[G], a2i[G];
#pragma GCC unroll 8
    for (size_t g = 0; g < G; ++g) {
        x[g] = load(&X[g * kVec]);
        y[g] = load(&Y[g * kVec]);
        z[g] = load(&Z[g * kVec]);
        i2[g] = load(&inv2[g * kVec]);
        dre[g] = load(&inv[g * kVec]);
        dim[g] = SimdReg{};
    }
    for (int m = 0; m <= L; ++m) {
        if (m > 0) {
            const SimdReg c = broadcast(-(2.0 * m - 1.0));
#pragma GCC unroll 8
            for (size_t g = 0; g < G; ++g) {
                const SimdReg cx = c * x[g], cy = c * y[g];
                const SimdReg re = (cx * dre[g] - cy * dim[g]) * i2[g];
                dim[g] = (cx * dim[g] + cy * dre[g]) * i2[g];
                dre[g] = re;
            }
        }
#pragma GCC unroll 8
        for (size_t g = 0; g < G; ++g) {
            a1r[g] = dre[g];
            a1i[g] = dim[g];
            a2r[g] = SimdReg{};
            a2i[g] = SimdReg{};
        }
        for (int l = m; l <= L; ++l) {
            if (l > m) {
                const SimdReg t = broadcast(2.0 * l - 1.0);
                const SimdReg k = broadcast(static_cast<double>((l - 1) * (l - 1) - m * m));
#pragma GCC unroll 8
                for (size_t g = 0; g < G; ++g) {
                    const SimdReg tz = t * z[g];
                    const SimdReg re = (tz * a1r[g] - k * a2r[g]) * i2[g];
                    a2r[g] = a1r[g];
                    a1r[g] = re;
                    if (m > 0) {
                        const SimdReg im = (tz * a1i[g] - k * a2i[g]) * i2[g];
                        a2i[g] = a1i[g];
                        a1i[g] = im;
                    }
                }
            }
            if (m == 0) {
                use(l * l, a1r);
            } else {
                use(l * l + 2 * m - 1, a1r);
                use(l * l + 2 * m, a1i);
            }
        }
    }
}

/// Packed plain I_lm(r_s), l <= L, of the kSiteBlock sites r_s = (X[s], Y[s], Z[s]) of a block, site index
/// innermost: rows[p kSiteBlock + s].
void irregular_rows(int L, const double* X, const double* Y, const double* Z, double* rows) {
    constexpr size_t S = kSiteBlock;
    for (size_t s0 = 0; s0 < S; s0 += kSweep * kVec)
        irregular_sweep<kSweep>(L, &X[s0], &Y[s0], &Z[s0], [&](int p, const SimdReg* v) {
#pragma GCC unroll 8
            for (size_t g = 0; g < kSweep; ++g) *reinterpret_cast<SimdRegU*>(&rows[p * S + s0 + g * kVec]) = v[g];
        });
}

/// Register groups of far_potential_chunk for C densities: C x G accumulators next to the 10 G registers of the
/// recurrence.
constexpr size_t potential_groups(size_t C) { return C == 1 ? kSweep : C <= 3 ? 2 : 1; }

/// out[s ldo + c] -= sum_p Mw[p nd + c] I_p(r_s), c < C, for the kSiteBlock sites r_s = r[a kSiteBlock + s] of a
/// block, Mw pairing-weighted packed moments of order L with nd columns; per sweep of G kVec sites the register
/// accumulators acc[c][g] += Mw_p,c I_p(g) over the slots p, then out -= acc.
template <size_t C>
void far_potential_chunk(int L, const double* r, const double* Mw, size_t nd, double* out, size_t ldo) {
    constexpr size_t G = potential_groups(C);
    for (size_t s0 = 0; s0 < kSiteBlock; s0 += G * kVec) {
        SimdReg acc[C][G] = {};
        irregular_sweep<G>(L, &r[s0], &r[kSiteBlock + s0], &r[2 * kSiteBlock + s0], [&](int p, const SimdReg* v) {
            const double* w = &Mw[p * nd];
#pragma GCC unroll 16
            for (size_t c = 0; c < C; ++c) {
                const SimdReg b = broadcast(w[c]);
#pragma GCC unroll 8
                for (size_t g = 0; g < G; ++g) acc[c][g] = fma_reg(v[g], b, acc[c][g]);
            }
        });
        for (size_t g = 0; g < G; ++g)
            for (size_t c = 0; c < C; ++c)
                for (size_t l = 0; l < kVec; ++l) out[(s0 + g * kVec + l) * ldo + c] -= acc[c][g][l];
    }
}

/// Densities per far_potential_chunk call at most.
constexpr size_t kFarChunk = 16;

template <size_t... C>
constexpr auto potential_chunks(std::index_sequence<C...>) {
    using Chunk = void (*)(int, const double*, const double*, size_t, double*, size_t);
    return std::array<Chunk, sizeof...(C)>{&far_potential_chunk<C + 1>...};
}

/// out[s nd + x] -= <Mw_x, I(r_s)> for the kSiteBlock sites r_s = r[a kSiteBlock + s] of a block (count of them
/// valid) and the nd columns of the pairing-weighted packed moments Mw of order L. kFarFused or nd = 1: register
/// chunks, nd split into ceil(nd / kFarChunk) chunks of balanced width; otherwise one product (sites x (L + 1)^2)
/// times ((L + 1)^2 x nd) through rows (kSiteBlock packed_size(L) doubles).
void far_potential_block(int L, const double* r, const double* Mw, size_t nd, size_t count, double* rows,
                         double* out) {
    if constexpr (kFarFused) {
        static constexpr auto chunk = potential_chunks(std::make_index_sequence<kFarChunk>());
        const size_t n = (nd + kFarChunk - 1) / kFarChunk;
        for (size_t k = 0; k < n; ++k) {
            const size_t x0 = k * nd / n, x1 = (k + 1) * nd / n;
            chunk[x1 - x0 - 1](L, r, Mw + x0, nd, out + x0, nd);
        }
    } else if (nd == 1) {
        far_potential_chunk<1>(L, r, Mw, 1, out, 1);
    } else {
        irregular_rows(L, &r[0], &r[kSiteBlock], &r[2 * kSiteBlock], rows);
        C_DGEMM('T', 'N', count, nd, packed_size(L), -1.0, rows, kSiteBlock, const_cast<double*>(Mw), nd, 1.0, out,
                nd);
    }
}

/// Packed slots per contraction of the charge buffer of far_charge_block.
constexpr size_t kChargeRows = 8;

/// W[p nq + x] += sum_s q[s nq + x] I_p(r_s), p < (L + 1)^2, x < nq, over the kSiteBlock sites r_s = r[a kSiteBlock
/// + s] of a block (count of them valid), q the block's charges site-major, zero on the padding sites. nq = 1: W
/// holds kVec lane partials per slot, W[p kVec + v] += sum_{s = v mod kVec} q_s I_p(r_s), W_p = sum_v W[p kVec + v]
/// (registers on every ISA). nq > 1, kFarFused (nq padded with zero columns to a multiple of kVec): the slots of a
/// sweep pass through a buffer of kChargeRows slots x the sweep sites, each buffer (zero-padded rows when partly
/// filled) contracted by a kChargeRows x kVec register tile per kVec columns. Otherwise one product
/// ((L + 1)^2 x sites) times (sites x nq) through rows (kSiteBlock packed_size(L) doubles).
void far_charge_block(int L, const double* r, const double* q, size_t nq, size_t count, double* rows, double* W) {
    constexpr size_t S = kSweep * kVec;
    auto load = [](const double* p) { return *reinterpret_cast<const SimdRegU*>(p); };
    if (nq == 1) {
        for (size_t s0 = 0; s0 < kSiteBlock; s0 += S) {
            SimdReg qg[kSweep];
#pragma GCC unroll 8
            for (size_t g = 0; g < kSweep; ++g) qg[g] = load(&q[s0 + g * kVec]);
            irregular_sweep<kSweep>(L, &r[s0], &r[kSiteBlock + s0], &r[2 * kSiteBlock + s0],
                                    [&](int p, const SimdReg* v) {
                                        SimdRegU* w = reinterpret_cast<SimdRegU*>(&W[p * kVec]);
                                        SimdReg a = *w;
#pragma GCC unroll 8
                                        for (size_t g = 0; g < kSweep; ++g) a = fma_reg(qg[g], v[g], a);
                                        *w = a;
                                    });
        }
    } else if constexpr (kFarFused) {
        for (size_t s0 = 0; s0 < kSiteBlock; s0 += S) {
            alignas(64) double buf[kChargeRows * S];
            int slot[kChargeRows];
            size_t used = 0;
            const double* qb = &q[s0 * nq];
            // W[slot_j nq + x] += sum_s buf[j S + s] qb[s nq + x], j < used.
            auto flush = [&]() {
                for (size_t x = 0; x < nq; x += kVec) {
                    SimdReg a[kChargeRows] = {};
#pragma GCC unroll 4
                    for (size_t s = 0; s < S; ++s) {
                        const SimdReg u = load(&qb[s * nq + x]);
#pragma GCC unroll 8
                        for (size_t j = 0; j < kChargeRows; ++j) a[j] = fma_reg(broadcast(buf[j * S + s]), u, a[j]);
                    }
                    for (size_t j = 0; j < used; ++j) {
                        SimdRegU* w = reinterpret_cast<SimdRegU*>(&W[slot[j] * nq + x]);
                        *w = *w + a[j];
                    }
                }
            };
            irregular_sweep<kSweep>(L, &r[s0], &r[kSiteBlock + s0], &r[2 * kSiteBlock + s0],
                                    [&](int p, const SimdReg* v) {
#pragma GCC unroll 8
                                        for (size_t g = 0; g < kSweep; ++g)
                                            *reinterpret_cast<SimdRegU*>(&buf[used * S + g * kVec]) = v[g];
                                        slot[used++] = p;
                                        if (used == kChargeRows) {
                                            flush();
                                            used = 0;
                                        }
                                    });
            if (used > 0) {
                std::fill(&buf[used * S], &buf[kChargeRows * S], 0.0);
                flush();
            }
        }
    } else {
        irregular_rows(L, &r[0], &r[kSiteBlock], &r[2 * kSiteBlock], rows);
        C_DGEMM('N', 'N', packed_size(L), nq, count, 1.0, rows, kSiteBlock, const_cast<double*>(q), nq, 1.0, W, nq);
    }
}

/// Pairing-weighted packed table: Y[p nd + x] = w_p X[p nd + x], w = 1 (m = 0), 2 (Re, m > 0), -2 (Im, m > 0),
/// so that <X, B> = sum_p Y_p B_p for a packed plain B. Y holds 2 conj(X_lm) in the slots of m > 0.
void weigh_packed(int L, const double* X, size_t nd, double* Y) {
    for (int l = 0; l <= L; ++l) {
        for (size_t x = 0; x < nd; ++x) Y[l * l * nd + x] = X[l * l * nd + x];
        for (int m = 1; m <= l; ++m) {
            const size_t re = (l * l + 2 * m - 1) * nd, im = re + nd;
            for (size_t x = 0; x < nd; ++x) {
                Y[re + x] = 2.0 * X[re + x];
                Y[im + x] = -2.0 * X[im + x];
            }
        }
    }
}

/// Pairing-weighted G^a, a = x, y, z, of order L + 1 from the pairing-weighted packed moments Mw of order L with
/// nd densities, G[p 3 nd + a nd + x]: sum_lm M_lm d_a I_lm(r) = <G^a, I(r)>, by
///     d_x I_lm = (I_{l+1,m+1} - I_{l+1,m-1}) / 2,  d_y I_lm = (I_{l+1,m+1} + I_{l+1,m-1}) / (2i),
///     d_z I_lm = -I_{l+1,m}:
///     G^x_lm = (M_{l-1,m-1} - M_{l-1,m+1}) / 2,  G^y_lm = (M_{l-1,m-1} + M_{l-1,m+1}) / (2i),
///     G^z_lm = -M_{l-1,m},
/// M_{l,-m} = (-1)^m conj(M_lm), M_lm = 0 for |m| > l. In weighted slots, with c_m = conj(M_{l-1,m}) (zero above
/// l - 1; c_0 = Mw_{l-1,0}, c_m = Mw_{l-1,m} / 2 for m > 0):
///     m = 0:  G^x = -Re c_1,  G^y = -Im c_1,  G^z = -Mw_{l-1,0};
///     m > 0:  2 conj G^x = c_{m-1} - c_{m+1},  2 conj G^y = i (c_{m-1} + c_{m+1}),
///             2 conj G^z = -Mw_{l-1,m}.
void gradient_moments(int L, const double* Mw, size_t nd, double* G) {
    const size_t nd3 = 3 * nd;
    std::fill(G, G + nd3, 0.0);
    for (int l = 1; l <= L + 1; ++l) {
        const int j = l - 1;
        auto slot = [&](int m, int comp) { return &Mw[(j * j + (m == 0 ? 0 : 2 * m - 1 + comp)) * nd]; };
        const double* m0 = slot(0, 0);
        double* g = &G[l * l * nd3];
        for (size_t x = 0; x < nd; ++x) {
            g[x] = j >= 1 ? -0.5 * slot(1, 0)[x] : 0.0;
            g[nd + x] = j >= 1 ? -0.5 * slot(1, 1)[x] : 0.0;
            g[2 * nd + x] = -m0[x];
        }
        for (int m = 1; m <= l; ++m) {
            double* gr = &G[(l * l + 2 * m - 1) * nd3];
            double* gi = gr + nd3;
            const double* lo_r = m == 1 ? m0 : slot(m - 1, 0);
            const double* lo_i = m == 1 ? nullptr : slot(m - 1, 1);
            const double lo_scale = m == 1 ? 1.0 : 0.5;
            const bool hi = m + 1 <= j;
            const bool own = m <= j;
            for (size_t x = 0; x < nd; ++x) {
                const double cr = lo_scale * lo_r[x], ci = lo_i ? 0.5 * lo_i[x] : 0.0;
                const double hr = hi ? 0.5 * slot(m + 1, 0)[x] : 0.0, hm = hi ? 0.5 * slot(m + 1, 1)[x] : 0.0;
                gr[x] = cr - hr;
                gi[x] = ci - hm;
                gr[nd + x] = -(ci + hm);
                gi[nd + x] = cr + hr;
                gr[2 * nd + x] = own ? -slot(m, 0)[x] : 0.0;
                gi[2 * nd + x] = own ? -slot(m, 1)[x] : 0.0;
            }
        }
    }
}

/// Sites of the block [first, first + count), SoA: A[a kSiteBlock + s], the last site repeated up to kSiteBlock.
void gather_block(double** xyz, size_t first, size_t count, double* A) {
    for (size_t s = 0; s < kSiteBlock; ++s) {
        const double* r = xyz[first + std::min(s, count - 1)];
        for (int a = 0; a < 3; ++a) A[a * kSiteBlock + s] = r[a];
    }
}

/// Offsets X[a kSiteBlock + s] = A[a kSiteBlock + s] - C[a] of the gathered sites A of a block from the centre C.
void shift_block(const double* A, const double* C, double* X) {
    for (int a = 0; a < 3; ++a)
        for (size_t s = 0; s < kSiteBlock; ++s) X[a * kSiteBlock + s] = A[a * kSiteBlock + s] - C[a];
}

/// Offsets X[a kSiteBlock + s] = r_{first + s, a} - C[a] of the sites of the block [first, first + count) from the
/// centre C, the last site repeated up to kSiteBlock.
void gather_shift(double** xyz, size_t first, size_t count, const double* C, double* X) {
    for (size_t s = 0; s < kSiteBlock; ++s) {
        const double* r = xyz[first + std::min(s, count - 1)];
        for (int a = 0; a < 3; ++a) X[a * kSiteBlock + s] = r[a] - C[a];
    }
}

/// X_lm of a packed table with nd densities (X[p nd + x]), any m.
Complex packed_value(const double* X, size_t nd, size_t x, int l, int m) {
    if (m == 0) return {X[l * l * nd + x], 0.0};
    const int a = std::abs(m);
    const Complex v(X[(l * l + 2 * a - 1) * nd + x], X[(l * l + 2 * a) * nd + x]);
    return m > 0 ? v : (a % 2 ? -1.0 : 1.0) * std::conj(v);
}

void packed_add(double* X, size_t nd, size_t x, int l, int m, Complex v) {
    if (m == 0) {
        X[l * l * nd + x] += v.real();
        return;
    }
    X[(l * l + 2 * m - 1) * nd + x] += v.real();
    X[(l * l + 2 * m) * nd + x] += v.imag();
}

/// F[full_index(l, m) nd + x] = X_lm of density x, l <= L, all m, from a packed table.
std::vector<Complex> unpack(int L, const double* X, size_t nd) {
    std::vector<Complex> F(packed_size(L) * nd);
    for (int l = 0; l <= L; ++l)
        for (int m = -l; m <= l; ++m)
            for (size_t x = 0; x < nd; ++x) F[full_index(l, m) * nd + x] = packed_value(X, nd, x, l, m);
    return F;
}

/// M2M: M'_lm += sum_{j <= l} sum_k M_jk conj(R_{l-j,m-k}(d)), l <= L, d = C_child - C_parent, R full table of d.
void moments_up(int L, const double* M, size_t nd, const Complex* R, double* Mp) {
    const std::vector<Complex> F = unpack(L, M, nd);
    for (int l = 0; l <= L; ++l)
        for (int m = 0; m <= l; ++m)
            for (size_t x = 0; x < nd; ++x) {
                Complex sum = 0.0;
                for (int j = 0; j <= l; ++j)
                    for (int k = std::max(-j, m - (l - j)); k <= std::min(j, m + (l - j)); ++k)
                        sum += F[full_index(j, k) * nd + x] * std::conj(R[full_index(l - j, m - k)]);
                packed_add(Mp, nd, x, l, m, sum);
            }
}

/// L2L, the transpose of M2M under <.,.>: W_jk += sum_{l = j..L} sum_m W'_lm conj(R_{l-j,m-k}(d)).
void locals_down(int L, const double* Wp, size_t nd, const Complex* R, double* W) {
    const std::vector<Complex> F = unpack(L, Wp, nd);
    for (int j = 0; j <= L; ++j)
        for (int k = 0; k <= j; ++k)
            for (size_t x = 0; x < nd; ++x) {
                Complex sum = 0.0;
                for (int l = j; l <= L; ++l)
                    for (int m = std::max(-l, k - (l - j)); m <= std::min(l, k + (l - j)); ++m)
                        sum += F[full_index(l, m) * nd + x] * std::conj(R[full_index(l - j, m - k)]);
                packed_add(W, nd, x, j, k, sum);
            }
}

/// P2M of the Hermite point multipoles D (D[c nd + x], c < count(n)) at a = P - C:
///     M_lm += conj(sum_{n'} sum_d q_{n'd} R_{l-n', m+d}(a)),  q_{n'd} = sum_{|c| = n'} D_c ladder[c][d + n'].
void moments_from_hermite(int L, int n, const SiteFieldHermite& H, const double* D, size_t nd, const Complex* R,
                          Complex* q, double* M) {
    const int width = 2 * n + 1;
    for (int o = 0; o <= n; ++o)
        for (int d = -o; d <= o; ++d)
            for (size_t x = 0; x < nd; ++x) {
                Complex sum = 0.0;
                for (int c = SiteFieldHermite::count(o - 1); c < SiteFieldHermite::count(o); ++c)
                    sum += D[c * nd + x] * H.ladder[c][d + o];
                q[(o * width + d + n) * nd + x] = sum;
            }
    for (int l = 0; l <= L; ++l)
        for (int m = 0; m <= l; ++m)
            for (size_t x = 0; x < nd; ++x) {
                Complex sum = 0.0;
                for (int o = 0; o <= std::min(n, l); ++o)
                    for (int d = std::max(-o, -(l - o) - m); d <= std::min(o, (l - o) - m); ++d)
                        sum += q[(o * width + d + n) * nd + x] * R[full_index(l - o, m + d)];
                packed_add(M, nd, x, l, m, std::conj(sum));
            }
}

/// L2P, the transpose of P2M: w_c += Re sum_d conj(ladder[c][d + n']) G_{n'd},
///     G_{n'd} = sum_{l, m >= 0} f_m conj(R_{l-n', m+d}(a)) W_lm,  f_0 = 1, f_m = 2.
void hermite_from_locals(int L, int n, const SiteFieldHermite& H, const double* W, size_t nd, const Complex* R,
                         Complex* G, double* w) {
    const int width = 2 * n + 1;
    for (int o = 0; o <= n; ++o)
        for (int d = -o; d <= o; ++d)
            for (size_t x = 0; x < nd; ++x) {
                Complex sum = 0.0;
                for (int l = o; l <= L; ++l)
                    for (int m = std::max(0, -(l - o) - d); m <= std::min(l, (l - o) - d); ++m)
                        sum += (m == 0 ? 1.0 : 2.0) * std::conj(R[full_index(l - o, m + d)]) *
                               packed_value(W, nd, x, l, m);
                G[(o * width + d + n) * nd + x] = sum;
            }
    for (int o = 0; o <= n; ++o)
        for (int c = SiteFieldHermite::count(o - 1); c < SiteFieldHermite::count(o); ++c)
            for (size_t x = 0; x < nd; ++x) {
                Complex sum = 0.0;
                for (int d = -o; d <= o; ++d) sum += std::conj(H.ladder[c][d + o]) * G[(o * width + d + n) * nd + x];
                w[c * nd + x] += sum.real();
            }
}

/// ln binom(l0, m), l0 = max(Lmax + 1, m): the first term of tail_series without x. Not for parallel loops:
/// std::lgamma also stores the sign of Gamma in the global signgam, one cache line written by every calling thread.
double tail_log_binomial(int Lmax, int m) {
    const int l0 = std::max(Lmax + 1, m);
    return std::lgamma(l0 + 1.0) - std::lgamma(m + 1.0) - std::lgamma(l0 - m + 1.0);
}

/// S(L, m, x) = sum_{l > L} binom(l, m) x^(l-m) for L = 0 .. Lmax into S[L], 0 <= x < 1: the terms from
/// l = max(Lmax + 1, m) are summed forward until they fall below the machine epsilon of the sum, the rest bounded
/// by the geometric series of the current ratio (l + 1) x / (l + 1 - m), which decreases with l; then
/// S(L - 1) = S(L) + binom(L, m) x^(L-m). log_binomial = tail_log_binomial(Lmax, m).
void tail_series(int Lmax, int m, double x, double log_binomial, double* S) {
    if (x == 0.0) {
        for (int L = 0; L <= Lmax; ++L) S[L] = L < m ? 1.0 : 0.0;
        return;
    }
    const int l0 = std::max(Lmax + 1, m);
    const double first = std::exp(log_binomial + (l0 - m) * std::log(x));
    double term = first;
    double sum = 0.0;
    for (int l = l0;; ++l) {
        sum += term;
        const double ratio = (l + 1.0) * x / (l + 1.0 - m);
        if (ratio < 1.0 && term <= std::numeric_limits<double>::epsilon() * sum) {
            sum += term * ratio / (1.0 - ratio);
            break;
        }
        term *= ratio;
    }
    S[Lmax] = sum;
    // t_L = binom(L, m) x^(L-m) for L = m .. Lmax from t_m = 1, t_{L+1} = t_L (L + 1) x / (L + 1 - m);
    // S(L - 1) = S(L) + t_L.
    std::array<double, SiteField::kMaxOrder + 1> t{};
    if (m <= Lmax) {
        t[m] = 1.0;
        for (int L = m; L < Lmax; ++L) t[L + 1] = t[L] * (L + 1.0) * x / (L + 1.0 - m);
    }
    for (int L = Lmax; L > 0; --L) S[L - 1] = S[L] + (L >= m ? t[L] : 0.0);
}

}  // namespace

SiteFieldHermite::SiteFieldHermite(int n) : nmax(n) {
    const int D = nmax + 1;
    index.assign(D * D * D, -1);
    for (int L = 0; L <= nmax; ++L)
        for (const auto& c : mdintegrals::generate_am_components_cca(L)) {
            index[(c[0] * D + c[1]) * D + c[2]] = tuv.size();
            tuv.push_back(c);
        }
    const size_t ntuv = tuv.size();
    axis.assign(ntuv, 0);
    m1.assign(ntuv, -1);
    m2.assign(ntuv, -1);
    coef.assign(ntuv, 0);
    for (size_t c = 1; c < ntuv; ++c) {
        const HermiteStep step = hermite_step(tuv[c]);
        axis[c] = step.axis;
        m1[c] = step.m1;
        m2[c] = step.m2;
        coef[c] = step.coef;
    }
    raise.assign(ntuv, {-1, -1, -1});
    for (size_t c = 0; c < ntuv; ++c) {
        const auto& x = tuv[c];
        if (x[0] + x[1] + x[2] == nmax) continue;
        raise[c] = {hermite_position(x[0] + 1, x[1], x[2]), hermite_position(x[0], x[1] + 1, x[2]),
                    hermite_position(x[0], x[1], x[2] + 1)};
    }
    // d/dx = (D+ + D-)/2, d/dy = (D+ - D-)/(2i), D+^p D-^q d/dz^v R_lm = (-1)^q R_{l-p-q-v, m+p-q}.
    for (const auto& c : tuv) {
        const int t = c[0], u = c[1], n = c[0] + c[1] + c[2];
        // poly[p]: coefficient of D+^p D-^(k - p) after k factors (D+ + D-)/2 (t of them), then
        // (D+ - D-)/(2i) = -i/2 (D+ - D-) (u of them).
        std::vector<Complex> poly(1, 1.0);
        for (int f = 0; f < t + u; ++f) {
            const Complex plus = f < t ? Complex(0.5, 0.0) : Complex(0.0, -0.5);
            const Complex minus = f < t ? Complex(0.5, 0.0) : Complex(0.0, 0.5);
            std::vector<Complex> next(poly.size() + 1, 0.0);
            for (size_t p = 0; p < poly.size(); ++p) {
                next[p + 1] += poly[p] * plus;
                next[p] += poly[p] * minus;
            }
            poly.swap(next);
        }
        std::vector<Complex> lad(2 * n + 1, 0.0);
        const int k = t + u;
        for (int p = 0; p <= k; ++p) {
            const int q = k - p;
            lad[p - q + n] += poly[p] * (q % 2 ? -1.0 : 1.0);
        }
        ladder.push_back(std::move(lad));
    }
    boys = libint2::FmEval_Chebyshev7<double>::instance(nmax);
}

void SiteFieldHermite::potentials(int n, const double* P, double p, double t0, const double* sites, size_t S,
                                  double* work, double* T) const {
    if (S % kVec != 0) throw PSIEXCEPTION("SiteFieldHermite::potentials: S must be a multiple of the SIMD width.");
    // work: (P - r)_a at a S + s, 1/|P - r|^2 at 3 S + s, R^(j)_000 at (4 + j) S + s, F_j at (n + 5) S + j.
    // Asymptotic R^(j)_000 = (-1)^j (2j - 1)!! / |P - r|^(2j + 1) at every site, then, where p |P - r|^2 < t0,
    // R^(j)_000 = 2 (p / pi)^(1/2) (-2p)^j F_j(p |P - r|^2) in its place.
    double* PC = work;
    double* inv2 = work + 3 * S;
    double* base = work + 4 * S;
    {
        double* __restrict px = PC;
        double* __restrict py = PC + S;
        double* __restrict pz = PC + 2 * S;
        double* __restrict pb = base;
        double* __restrict pi2 = inv2;
        const double* __restrict r = sites;
        const double P0 = P[0], P1 = P[1], P2 = P[2];
        for (size_t s = 0; s < S; ++s) {
            const double x = P0 - r[3 * s], y = P1 - r[3 * s + 1], z = P2 - r[3 * s + 2];
            px[s] = x;
            py[s] = y;
            pz[s] = z;
            const double b = 1.0 / std::sqrt(std::fma(z, z, std::fma(y, y, x * x)));
            pb[s] = b;
            pi2[s] = b * b;
        }
    }
    for (int j = 0; j < n; ++j) {
        const double* b = base + j * S;
        double* up = base + (j + 1) * S;
        const double f = -(2 * j + 1);
        for (size_t s = 0; s < S; ++s) up[s] = b[s] * (f * inv2[s]);
    }
    if (t0 > 0.0) {
        double* F = work + (n + 5) * S;
        const double scale = 2.0 * std::sqrt(p / M_PI);
        const double step = -2.0 * p;
        for (size_t s = 0; s < S; ++s) {
            const double x = PC[s], y = PC[S + s], z = PC[2 * S + s];
            const double arg = p * std::fma(z, z, std::fma(y, y, x * x));
            if (arg >= t0) continue;
            boys->eval(F, arg, n);
            double factor = scale;
            for (int j = 0; j <= n; ++j) {
                base[j * S + s] = factor * F[j];
                factor *= step;
            }
        }
    }
    if (n <= kRegisterOrder) {
        register_levels_upto<kRegisterOrder>(n, PC, base, S, T);
        return;
    }
    for (int j = n; j >= 0; --j) {
        for (int c = count(n - j) - 1; c >= 1; --c) {
            double* out = T + c * S;
            const double* pa = PC + axis[c] * S;
            const double* t1 = T + m1[c] * S;
            if (m2[c] >= 0) {
                const double* t2 = T + m2[c] * S;
                const double k = coef[c];
                for (size_t s = 0; s < S; ++s) out[s] = std::fma(k, t2[s], pa[s] * t1[s]);
            } else {
                for (size_t s = 0; s < S; ++s) out[s] = pa[s] * t1[s];
            }
        }
        std::copy(base + j * S, base + (j + 1) * S, T);
    }
}

SiteWorkList SiteWorkList::whole(const std::vector<std::pair<int, int>>& pairs, size_t nsite) {
    SiteWorkList work;
    work.pairs = pairs;
    work.offset.reserve(pairs.size() + 1);
    if (nsite > 0) work.ranges.reserve(pairs.size());
    for (size_t i = 0; i < pairs.size(); ++i) {
        if (nsite > 0) work.ranges.emplace_back(0, nsite);
        work.offset.push_back(work.ranges.size());
    }
    return work;
}

SiteField::SiteField(std::shared_ptr<BasisSet> basis, const SharedMatrix& sites, int max_derivative)
    : basis_(basis),
      factory_(std::make_shared<IntegralFactory>(basis, basis, basis, basis)),
      max_derivative_(max_derivative),
      nsite_(sites->nrow()),
      nmax_(2 * basis->max_am() + max_derivative),
      hermite_(2 * basis->max_am() + max_derivative) {
    const auto start = std::chrono::steady_clock::now();
    if (max_derivative != 0 && max_derivative != 1)
        throw PSIEXCEPTION("SiteField: max_derivative must be 0 or 1.");
    check_site_batch(*basis, sites, {});
    if (basis->max_nprimitive() >= kWhole)
        throw PSIEXCEPTION("SiteField: a shell has more primitives than the screening data can index.");
    for (int n = 0; n <= nmax_; ++n) t0_.push_back(asymptotic_threshold(n, kAsymptotic));
    for (int m = 0; m <= nmax_; ++m) {
        far_log_binomial_.push_back(tail_log_binomial(kMaxOrder, m));
        far_factorial_.push_back(std::tgamma(m + 1.0));
    }
    pure_tables();
    sort_sites(sites);
    screen();
    classify();
    build_tree();
    build_items();
    share_threads_ = Process::environment.get_n_threads();
    share_ = deal_by_cost(unit_cost_, share_threads_);
    hermite_size_ = walk_offsets(0, false, hermite_offset_);
    construction_seconds_ = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

SiteField::~SiteField() = default;

void SiteField::pure_tables() {
    // Cartesian-to-pure coefficients of the factory's spherical transforms.
    for (int l = 0; l <= basis_->max_am(); ++l) {
        const SphericalTransform* transform = factory_->spherical_transform(l);
        const int ncart = (l + 1) * (l + 2) / 2;
        std::vector<double> C((2 * l + 1) * ncart, 0.0);
        for (int c = 0; c < transform->n(); ++c)
            C[transform->pureindex(c) * ncart + transform->cartindex(c)] += transform->coef(c);
        pure_.push_back(std::move(C));
    }
}

void SiteField::to_cartesian(int P, int Q, const double* Xg, size_t stride, size_t m, double* tmp, double* Xc) const {
    const auto& sP = basis_->shell(P);
    const auto& sQ = basis_->shell(Q);
    const int nP = sP.nfunction(), nQ = sQ.nfunction();
    const int cP = sP.ncartesian(), cQ = sQ.ncartesian();
    const bool pP = sP.is_pure() && sP.am() > 0;
    const bool pQ = sQ.is_pure() && sQ.am() > 0;
    const double* CP = pure_[sP.am()].data();
    const double* CQ = pure_[sQ.am()].data();
    for (size_t k = 0; k < m; ++k) {
        const double* X = Xg + k * stride;
        // tmp[a][c2] = sum_b X[a][b] C_Q[b][c2]
        for (int a = 0; a < nP; ++a)
            for (int c2 = 0; c2 < cQ; ++c2) {
                double sum = 0.0;
                if (pQ)
                    for (int b = 0; b < nQ; ++b) sum += X[a * nQ + b] * CQ[b * cQ + c2];
                else
                    sum = X[a * nQ + c2];
                tmp[a * cQ + c2] = sum;
            }
        // Xc[c1][c2] = sum_a C_P[a][c1] tmp[a][c2]
        for (int c1 = 0; c1 < cP; ++c1)
            for (int c2 = 0; c2 < cQ; ++c2) {
                double sum = 0.0;
                if (pP)
                    for (int a = 0; a < nP; ++a) sum += CP[a * cP + c1] * tmp[a * cQ + c2];
                else
                    sum = tmp[c1 * cQ + c2];
                Xc[(c1 * cQ + c2) * m + k] = sum;
            }
    }
}

void SiteField::to_pure(int P, int Q, const double* Vc, size_t m, double* tmp, double* Vg, size_t stride) const {
    const auto& sP = basis_->shell(P);
    const auto& sQ = basis_->shell(Q);
    const int nP = sP.nfunction(), nQ = sQ.nfunction();
    const int cP = sP.ncartesian(), cQ = sQ.ncartesian();
    const bool pP = sP.is_pure() && sP.am() > 0;
    const bool pQ = sQ.is_pure() && sQ.am() > 0;
    const double* CP = pure_[sP.am()].data();
    const double* CQ = pure_[sQ.am()].data();
    for (size_t k = 0; k < m; ++k) {
        // tmp[a][c2] = sum_c1 C_P[a][c1] Vc[c1][c2]
        for (int a = 0; a < nP; ++a)
            for (int c2 = 0; c2 < cQ; ++c2) {
                double sum = 0.0;
                if (pP)
                    for (int c1 = 0; c1 < cP; ++c1) sum += CP[a * cP + c1] * Vc[(c1 * cQ + c2) * m + k];
                else
                    sum = Vc[(a * cQ + c2) * m + k];
                tmp[a * cQ + c2] = sum;
            }
        // V[a][b] = sum_c2 tmp[a][c2] C_Q[b][c2]
        double* V = Vg + k * stride;
        for (int a = 0; a < nP; ++a)
            for (int b = 0; b < nQ; ++b) {
                double sum = 0.0;
                if (pQ)
                    for (int c2 = 0; c2 < cQ; ++c2) sum += tmp[a * cQ + c2] * CQ[b * cQ + c2];
                else
                    sum = tmp[a * cQ + b];
                V[a * nQ + b] = sum;
            }
    }
}

void SiteField::sort_sites(const SharedMatrix& sites) {
    // Morton code of the site position quantised to 21 bits per axis in the bounding box (one scale for the
    // three axes); a box of zero extent (one site, coincident sites) gives code 0 for every site.
    double** xyz = sites->pointer();
    std::array<double, 3> lo{}, hi{};
    for (int k = 0; k < 3; ++k) {
        lo[k] = std::numeric_limits<double>::infinity();
        hi[k] = -std::numeric_limits<double>::infinity();
    }
    for (size_t s = 0; s < nsite_; ++s)
        for (int k = 0; k < 3; ++k) {
            lo[k] = std::min(lo[k], xyz[s][k]);
            hi[k] = std::max(hi[k], xyz[s][k]);
        }
    double extent = 0.0;
    for (int k = 0; k < 3; ++k) extent = std::max(extent, nsite_ > 0 ? hi[k] - lo[k] : 0.0);
    const double top = static_cast<double>((1u << 21) - 1);
    const double scale = extent > 0.0 ? top / extent : 0.0;
    std::vector<std::uint64_t> code(nsite_);
    for (size_t s = 0; s < nsite_; ++s) {
        std::uint64_t c = 0;
        for (int k = 0; k < 3; ++k)
            c |= spread_bits(static_cast<std::uint64_t>(std::min(top, (xyz[s][k] - lo[k]) * scale))) << k;
        code[s] = c;
    }
    order_.resize(nsite_);
    std::iota(order_.begin(), order_.end(), 0);
    std::stable_sort(order_.begin(), order_.end(), [&](size_t a, size_t b) { return code[a] < code[b]; });
    sorted_sites_ = std::make_shared<Matrix>("Sites in Morton order", nsite_, 3);
    double** out = sorted_sites_->pointer();
    for (size_t s = 0; s < nsite_; ++s) std::copy(xyz[order_[s]], xyz[order_[s]] + 3, out[s]);
}

void SiteField::screen() {
    const BasisSet& basis = *basis_;
    const int nshell = basis.nshell();
    const bool derivative = max_derivative_ == 1;

    // g_l = max over the pure functions of sum |Cartesian-to-pure coefficient|; 1 for Cartesian shells.
    std::vector<double> g_pure(basis.max_am() + 1, 0.0);
    for (int l = 0; l <= basis.max_am(); ++l) {
        const SphericalTransform* transform = factory_->spherical_transform(l);
        std::vector<double> sum(2 * l + 1, 0.0);
        for (int c = 0; c < transform->n(); ++c) sum[transform->pureindex(c)] += std::fabs(transform->coef(c));
        g_pure[l] = *std::max_element(sum.begin(), sum.end());
    }

    std::vector<ShellBound> shells(nshell);
    for (int P = 0; P < nshell; ++P) {
        const libint2::Shell& l2 = basis.l2_shell(P);
        ShellBound& sb = shells[P];
        sb.l = basis.shell(P).am();
        sb.nprim = basis.shell(P).nprimitive();
        sb.nfunction = basis.shell(P).nfunction();
        sb.O = l2.O;
        sb.alpha = l2.alpha.data();
        sb.log_g = basis.shell(P).is_pure() ? std::log(g_pure[sb.l]) : 0.0;
        sb.value_theta = sb.l == 0 ? kThetaZero : kTheta;
        sb.nvalue = sb.l == 0 ? 1 : kNtheta;
        sb.log_c.resize(sb.nprim);
        sb.log_value.resize(sb.nprim * sb.nvalue);
        sb.log_derivative.resize(sb.nprim * kNtheta);
        sb.alpha_min = *std::min_element(l2.alpha.begin(), l2.alpha.end());
        for (int i = 0; i < sb.nprim; ++i) {
            const double alpha = sb.alpha[i];
            sb.log_c[i] = std::log(std::fabs(l2.contr[0].coeff[i]));
            for (int t = 0; t < sb.nvalue; ++t)
                sb.log_value[i * sb.nvalue + t] = log_value_factor(sb.l, sb.value_theta[t], alpha);
            for (int t = 0; t < kNtheta; ++t)
                sb.log_derivative[i * kNtheta + t] = log_derivative_factor(sb.l, kTheta[t], alpha);
            const double c = std::exp(sb.log_g + sb.log_c[i]);
            sb.S += c * std::exp(log_value_factor(sb.l, kThetaPrefilter, alpha));
            sb.S_derivative += c * std::exp(log_derivative_factor(sb.l, kThetaPrefilter, alpha));
        }
    }

    auto pair_index = [](int P, int Q) { return static_cast<size_t>(P) * (P + 1) / 2 + Q; };
    auto distance2 = [&](int P, int Q) {
        double d2 = 0.0;
        for (int k = 0; k < 3; ++k) d2 += (shells[P].O[k] - shells[Q].O[k]) * (shells[P].O[k] - shells[Q].O[k]);
        return d2;
    };
    auto multiplicity = [&](int P, int Q) {
        return (P == Q ? 1.0 : 2.0) * shells[P].nfunction * shells[Q].nfunction;
    };
    nshellpair_ = static_cast<size_t>(nshell) * (nshell + 1) / 2;
    nprimpair_ = 0;
    for (int P = 0; P < nshell; ++P)
        for (int Q = 0; Q <= P; ++Q) nprimpair_ += static_cast<size_t>(shells[P].nprim) * shells[Q].nprim;

    // Row P holds items of the shell pairs (P, Q <= P) in (pair, i, j) order. Every key (w, pair, i, j) is unique
    // (whole items only for prefiltered pairs, which have no primitive items), so the sorted order is the same
    // whatever the sort algorithm or chunking.
    const int nthreads = Process::environment.get_n_threads();
    auto by_weight = [](const DropItem& x, const DropItem& y) {
        return std::tie(x.w, x.pair, x.i, x.j) < std::tie(y.w, y.pair, y.i, y.j);
    };

    // Shell-pair prefilter: W_PQ = (2 - delta_PQ) n_P n_Q B_PQ; the shortest increasing prefix with
    // sum <= kScreen becomes one drop candidate per shell pair.
    std::vector<std::vector<DropItem>> whole(nshell);
#pragma omp parallel for schedule(dynamic, 16) num_threads(nthreads)
    for (int P = 0; P < nshell; ++P)
        for (int Q = 0; Q <= P; ++Q) {
            const ShellBound& a = shells[P];
            const ShellBound& b = shells[Q];
            const double a1 = (1.0 - kThetaPrefilter) * a.alpha_min;
            const double b1 = (1.0 - kThetaPrefilter) * b.alpha_min;
            const double p = a1 + b1;
            double S = a.S * b.S;
            if (derivative) S += a.S_derivative * b.S + a.S * b.S_derivative;
            const double W = multiplicity(P, Q) * S * 2.0 * M_PI / p * std::exp(-a1 * b1 / p * distance2(P, Q));
            if (W <= kScreen) whole[P].push_back({W, pair_index(P, Q), kWhole, kWhole});
        }
    std::vector<DropItem> candidates = concatenate(whole, nthreads);
    parallel_sort(candidates, by_weight, nthreads);
    {
        double sum = 0.0;
        size_t n = 0;
        while (n < candidates.size() && sum + candidates[n].w <= kScreen) sum += candidates[n++].w;
        candidates.resize(n);
    }
    std::vector<char> prefiltered(nshellpair_, 0);
    for (const auto& item : candidates) prefiltered[item.pair] = 1;

    // Primitive bounds w_k of the other shell pairs; a primitive pair whose lower bound (every theta at its
    // most favourable end: the factors at theta = 1/2, the exponent at theta = 0) exceeds kScreen is kept
    // without the theta minimisation, since it can never enter a dropped prefix. A prefiltered pair contributes its
    // whole item at its place in the row.
    const double log_screen = std::log(kScreen);
    std::vector<std::vector<DropItem>> rows(nshell);
#pragma omp parallel for schedule(dynamic) num_threads(nthreads)
    for (int P = 0; P < nshell; ++P) {
        const ShellBound& a = shells[P];
        std::vector<DropItem>& row = rows[P];
        auto whole_item = whole[P].begin();
        for (int Q = 0; Q <= P; ++Q) {
            const size_t index = pair_index(P, Q);
            if (prefiltered[index]) {
                while (whole_item->pair != index) ++whole_item;
                row.push_back(*whole_item);
                continue;
            }
            const ShellBound& b = shells[Q];
            const double ab2 = distance2(P, Q);
            const double log_weight = std::log(multiplicity(P, Q)) + a.log_g + b.log_g;
            for (int i = 0; i < a.nprim; ++i)
                for (int j = 0; j < b.nprim; ++j) {
                    const double alpha = a.alpha[i];
                    const double beta = b.alpha[j];
                    const double p = alpha + beta;
                    const double log_pre = log_weight + a.log_c[i] + b.log_c[j];
                    const double* va = &a.log_value[i * a.nvalue];
                    const double* vb = &b.log_value[j * b.nvalue];
                    const double lower = log_pre + va[a.nvalue - 1] + vb[b.nvalue - 1] + std::log(2.0 * M_PI / p) -
                                         alpha * beta / p * ab2;
                    if (lower > log_screen) continue;
                    double w = std::exp(log_pre + min_log_bound(alpha, a.value_theta, va, a.nvalue, beta,
                                                                b.value_theta, vb, b.nvalue, ab2));
                    if (derivative) {
                        const double* da = &a.log_derivative[i * kNtheta];
                        const double* db = &b.log_derivative[j * kNtheta];
                        const double bra =
                            min_log_bound(alpha, kTheta, da, kNtheta, beta, b.value_theta, vb, b.nvalue, ab2);
                        const double ket =
                            min_log_bound(alpha, a.value_theta, va, a.nvalue, beta, kTheta, db, kNtheta, ab2);
                        w = std::max(w, std::exp(log_pre + bra) + std::exp(log_pre + ket));
                    }
                    if (w <= kScreen)
                        row.push_back({w, index, static_cast<std::uint16_t>(i), static_cast<std::uint16_t>(j)});
                }
        }
    }
    std::vector<std::vector<DropItem>>().swap(whole);

    // Drop in increasing w while the dropped sum stays <= kScreen: with K the first item that does not fit, the
    // dropped set is {x : x < K} in the weight order; each row keeps only its dropped items, concatenated in
    // (pair, i, j) order.
    candidates = concatenate(rows, nthreads);
    parallel_sort(candidates, by_weight, nthreads);
    dropped_ = 0.0;
    size_t ndrop = 0;
    while (ndrop < candidates.size() && dropped_ + candidates[ndrop].w <= kScreen) dropped_ += candidates[ndrop++].w;
    const bool cut = ndrop < candidates.size();
    const DropItem K = cut ? candidates[ndrop] : DropItem{};
    std::vector<DropItem>().swap(candidates);
    if (cut) {
#pragma omp parallel for schedule(dynamic, 16) num_threads(nthreads)
        for (int P = 0; P < nshell; ++P) {
            std::vector<DropItem>& row = rows[P];
            row.erase(std::remove_if(row.begin(), row.end(), [&](const DropItem& x) { return !by_weight(x, K); }),
                      row.end());
        }
    }
    candidates = concatenate(rows, nthreads);
    std::vector<std::vector<DropItem>>().swap(rows);

    // same[P]: the first shell of the atom of P with the exponent list of P.
    std::vector<int> same(nshell);
    for (int P = 0; P < nshell; ++P) {
        const auto& alpha = basis.l2_shell(P).alpha;
        same[P] = P;
        for (int R = basis.shell_on_center(basis.shell(P).ncenter(), 0); R < P; ++R) {
            const auto& other = basis.l2_shell(R).alpha;
            if (std::equal(alpha.begin(), alpha.end(), other.begin(), other.end())) {
                same[P] = R;
                break;
            }
        }
    }

    // Kept shell pairs in the order P >= Q with their dropped items candidates[first .. last), grouped into
    // classes of key (same[P], same[Q]) in the order of their first member. same[P] lies on the atom of P and the
    // shells of an atom are contiguous, so the keys of the rows of one atom live in slot[(same[P] - first shell of
    // the atom) nshell + same[Q]], cleared when the next atom starts.
    struct KeptPair {
        int P, Q;
        size_t first, last;
    };
    constexpr size_t kNoClass = std::numeric_limits<size_t>::max();
    int atom_shells = 0;
    for (int A = 0; A < basis.molecule()->natom(); ++A) atom_shells = std::max(atom_shells, basis.nshell_on_center(A));
    std::vector<size_t> slot(static_cast<size_t>(atom_shells) * nshell, kNoClass);
    std::vector<size_t> touched;
    std::vector<KeptPair> kept;
    std::vector<size_t> class_of;
    size_t nclass = 0;
    size_t cursor = 0;
    int atom = -1;
    int atom_first = 0;
    for (int P = 0; P < nshell; ++P) {
        if (basis.shell(P).ncenter() != atom) {
            atom = basis.shell(P).ncenter();
            atom_first = basis.shell_on_center(atom, 0);
            for (size_t s : touched) slot[s] = kNoClass;
            touched.clear();
        }
        for (int Q = 0; Q <= P; ++Q) {
            const size_t index = pair_index(P, Q);
            if (cursor < candidates.size() && candidates[cursor].pair == index && candidates[cursor].i == kWhole) {
                ++cursor;
                continue;
            }
            const size_t first = cursor;
            while (cursor < candidates.size() && candidates[cursor].pair == index) ++cursor;
            if (cursor - first == static_cast<size_t>(shells[P].nprim) * shells[Q].nprim) continue;
            const size_t s = static_cast<size_t>(same[P] - atom_first) * nshell + same[Q];
            if (slot[s] == kNoClass) {
                slot[s] = nclass++;
                touched.push_back(s);
            }
            class_of.push_back(slot[s]);
            kept.push_back({P, Q, first, cursor});
        }
    }
    std::vector<size_t>().swap(slot);

    // Members of class n: member[class_start[n] .. class_start[n + 1]), kept order (stable counting sort).
    std::vector<size_t> class_start(nclass + 1, 0);
    for (size_t n : class_of) ++class_start[n + 1];
    for (size_t n = 0; n < nclass; ++n) class_start[n + 1] += class_start[n];
    std::vector<size_t> member(kept.size());
    {
        std::vector<size_t> fill(class_start.begin(), class_start.end() - 1);
        for (size_t r = 0; r < kept.size(); ++r) member[fill[class_of[r]]++] = r;
    }

    // A class keeps the union of the kept primitive pairs of its members; a member's dropped item inside the
    // union is kept and leaves dropped_.
    primitive_offset_.assign(1, 0);
    member_offset_.assign(1, 0);
    std::vector<size_t> drops;
    for (size_t n = 0; n < nclass; ++n) {
        const std::span<const size_t> members(member.data() + class_start[n], class_start[n + 1] - class_start[n]);
        const int nq = shells[kept[members[0]].Q].nprim;
        drops.assign(static_cast<size_t>(shells[kept[members[0]].P].nprim) * nq, 0);
        int order = 0;
        for (size_t r : members) {
            members_.emplace_back(kept[r].P, kept[r].Q);
            order = std::max(order, shells[kept[r].P].l + shells[kept[r].Q].l);
            for (size_t c = kept[r].first; c < kept[r].last; ++c) ++drops[candidates[c].i * nq + candidates[c].j];
        }
        for (size_t r : members)
            for (size_t c = kept[r].first; c < kept[r].last; ++c)
                if (drops[candidates[c].i * nq + candidates[c].j] < members.size()) dropped_ -= candidates[c].w;
        for (size_t ij = 0; ij < drops.size(); ++ij)
            if (drops[ij] < members.size())
                primitives_.push_back({static_cast<std::uint16_t>(ij / nq), static_cast<std::uint16_t>(ij % nq)});
        pair_order_.push_back(order);
        primitive_offset_.push_back(primitives_.size());
        member_offset_.push_back(members_.size());
    }
    primitives_.shrink_to_fit();
}

void SiteField::classify() {
    const BasisSet& basis = *basis_;
    const size_t nkept = pair_order_.size();
    const size_t nblock = (nsite_ + kSiteBlock - 1) / kSiteBlock;

    // Bounding spheres of the site blocks: centre of the bounding box, largest distance to it.
    double** xyz = sorted_sites_->pointer();
    blocks_.resize(nblock);
    for (size_t b = 0; b < nblock; ++b) {
        const size_t first = b * kSiteBlock;
        const size_t last = std::min(nsite_, first + kSiteBlock);
        std::array<double, 4>& sphere = blocks_[b];
        for (int k = 0; k < 3; ++k) {
            double lo = xyz[first][k], hi = xyz[first][k];
            for (size_t s = first; s < last; ++s) {
                lo = std::min(lo, xyz[s][k]);
                hi = std::max(hi, xyz[s][k]);
            }
            sphere[k] = 0.5 * (lo + hi);
        }
        sphere[3] = 0.0;
        for (size_t s = first; s < last; ++s) sphere[3] = std::max(sphere[3], distance(xyz[s], sphere.data()));
    }

    // Centres P_k of the kept primitive pairs; classical sphere of a kept pair: centre A and radius max_k r_k
    // (one-centre) or C_PQ = (A + B)/2 and R_PQ = max_k (|P_k - C_PQ| + r_k) (two-centre),
    // r_k = sqrt(T0(n_k + delta)/p_k); the first member gives the centres and exponents of the class.
    centres_.resize(primitives_.size());
    exponents_.resize(primitives_.size());
    radii_.resize(primitives_.size());
    spheres_.resize(nkept);
#pragma omp parallel for schedule(dynamic, 64) num_threads(Process::environment.get_n_threads())
    for (size_t n = 0; n < nkept; ++n) {
        const auto [P, Q] = members_[member_offset_[n]];
        const auto& s1 = basis.l2_shell(P);
        const auto& s2 = basis.l2_shell(Q);
        const double t0 = t0_[pair_order_[n] + max_derivative_];
        const bool one_centre = basis.shell(P).ncenter() == basis.shell(Q).ncenter();
        std::array<double, 4>& sphere = spheres_[n];
        for (int k = 0; k < 3; ++k) sphere[k] = one_centre ? s1.O[k] : 0.5 * (s1.O[k] + s2.O[k]);
        double R = 0.0;
        for (size_t kk = primitive_offset_[n]; kk < primitive_offset_[n + 1]; ++kk) {
            const double a = s1.alpha[primitives_[kk][0]];
            const double b = s2.alpha[primitives_[kk][1]];
            const double p = a + b;
            exponents_[kk] = p;
            radii_[kk] = std::sqrt(t0 / p);
            for (int k = 0; k < 3; ++k) centres_[kk][k] = one_centre ? s1.O[k] : (a * s1.O[k] + b * s2.O[k]) / p;
            R = std::max(R, (one_centre ? 0.0 : distance(centres_[kk].data(), sphere.data())) + radii_[kk]);
        }
        sphere[3] = R;
    }

    // One-centre groups: the one-centre kept pairs of every atom by increasing radius, the prefix per block.
    const int natom = basis.molecule()->natom();
    std::vector<int> group_of_atom(natom, -1);
    centre_atom_.assign(nkept, -1);
    for (size_t n = 0; n < nkept; ++n) {
        const int A = basis.shell(members_[member_offset_[n]].first).ncenter();
        if (A != basis.shell(members_[member_offset_[n]].second).ncenter()) continue;
        centre_atom_[n] = A;
        if (group_of_atom[A] < 0) {
            group_of_atom[A] = groups_.size();
            groups_.push_back({A, {spheres_[n][0], spheres_[n][1], spheres_[n][2]}, {}, {}, {}, {}});
        }
        groups_[group_of_atom[A]].pairs.push_back(n);
    }
    for (auto& g : groups_) {
        std::stable_sort(g.pairs.begin(), g.pairs.end(),
                         [&](size_t x, size_t y) { return spheres_[x][3] < spheres_[y][3]; });
        g.order.assign(1, 0);
        for (size_t n : g.pairs) {
            g.radius.push_back(spheres_[n][3]);
            g.order.push_back(std::max(g.order.back(), pair_order_[n]));
        }
        g.prefix.resize(nblock);
        for (size_t b = 0; b < nblock; ++b) {
            const double d = distance(g.A.data(), blocks_[b].data()) - blocks_[b][3];
            g.prefix[b] = std::upper_bound(g.radius.begin(), g.radius.end(), d) - g.radius.begin();
        }
    }
}

void SiteField::build_tree() {
    const BasisSet& basis = *basis_;
    // Two-centre pairs by extent class floor(log2 R_PQ); one root per class.
    std::map<int, std::vector<size_t>> classes;
    for (size_t n = 0; n < pair_order_.size(); ++n)
        if (centre_atom_[n] < 0) classes[static_cast<int>(std::floor(std::log2(spheres_[n][3])))].push_back(n);
    for (const auto& item : classes) {
        const size_t first = tree_pairs_.size();
        tree_pairs_.insert(tree_pairs_.end(), item.second.begin(), item.second.end());
        nodes_.push_back({{0.0, 0.0, 0.0}, 0.0, 0.0, first, tree_pairs_.size(), -1, 0, -1, 0, -1, -1});
    }
    // Breadth-first split at the centre of the bounding box of the pair centres: octants of a node are
    // contiguous in tree_pairs_ and its children contiguous in nodes_. A node whose pairs all fall into one
    // octant (extent of a few ulps, where the midpoint rounds to a bound) stays a leaf, so every child holds
    // strictly fewer pairs than its parent and the splitting ends.
    for (size_t N = 0; N < nodes_.size(); ++N) {
        const size_t first = nodes_[N].first_pair, last = nodes_[N].last_pair;
        std::array<double, 3> lo, hi;
        for (int k = 0; k < 3; ++k) {
            lo[k] = std::numeric_limits<double>::infinity();
            hi[k] = -std::numeric_limits<double>::infinity();
        }
        for (size_t i = first; i < last; ++i)
            for (int k = 0; k < 3; ++k) {
                lo[k] = std::min(lo[k], spheres_[tree_pairs_[i]][k]);
                hi[k] = std::max(hi[k], spheres_[tree_pairs_[i]][k]);
            }
        double side = 0.0;
        for (int k = 0; k < 3; ++k) side = std::max(side, hi[k] - lo[k]);
        if (last - first <= kLeafPairs || side == 0.0) continue;
        auto octant = [&](size_t n) {
            int o = 0;
            for (int k = 0; k < 3; ++k)
                if (spheres_[n][k] > 0.5 * (lo[k] + hi[k])) o |= 1 << k;
            return o;
        };
        std::stable_sort(tree_pairs_.begin() + first, tree_pairs_.begin() + last,
                         [&](size_t x, size_t y) { return octant(x) < octant(y); });
        if (octant(tree_pairs_[first]) == octant(tree_pairs_[last - 1])) continue;
        nodes_[N].first_child = nodes_.size();
        for (size_t i = first; i < last;) {
            size_t j = i;
            const int o = octant(tree_pairs_[i]);
            while (j < last && octant(tree_pairs_[j]) == o) ++j;
            nodes_.push_back({{0.0, 0.0, 0.0}, 0.0, 0.0, i, j, -1, 0, static_cast<int>(N), nodes_[N].level + 1, -1, -1});
            i = j;
        }
        nodes_[N].nchild = nodes_.size() - nodes_[N].first_child;
    }

    // Node geometry and B_m(N) over the kept primitive pairs of its pairs: b_m(k) = a_{m - delta}(k) +
    // delta a'_m(k), a_n(k) = (2 - delta_PQ) sum_ab sum_{|tuv| = n} |H^{ab,k}_tuv|, a'_m(k) the largest over the
    // six derivative distributions of (2 - delta_PQ) sum_ab sum_{|tuv| = m} |G^{ab,k}_tuv|, with the pure
    // transform of the Cartesian H and G; A_0(N) = sum_k a_0(k).
    const size_t nnode = nodes_.size();
    const int nB = nmax_ + 1;
    const int delta = max_derivative_;
    node_B_.assign(nnode * nB, 0.0);
    node_A0_.assign(nnode, 0.0);
    std::vector<double> prim_B(primitives_.size() * nB, 0.0), prim_A0(primitives_.size(), 0.0);
    const int max_am = basis.max_am();
    const auto cca = cca_components(max_am);
    const size_t ncart = (max_am + 1) * (max_am + 2) / 2;
    const size_t npair = ShellPairRange::max_size(basis);
    const int D = nmax_ + 1;
#pragma omp parallel num_threads(Process::environment.get_n_threads())
    {
        HermiteE E(max_am + 1);
        const size_t nt_max = SiteFieldHermite::count(nmax_);
        std::vector<double> Hc(6 * ncart * ncart * nt_max), Hp(npair * nt_max), tmp(ncart * ncart);
        std::vector<double> sums(6 * nB);
#pragma omp for schedule(dynamic, 16)
        for (size_t i = 0; i < tree_pairs_.size(); ++i) {
            const size_t n = tree_pairs_[i];
            // b_m and a_0 of a class: sums over its members.
            for (size_t r = member_offset_[n]; r < member_offset_[n + 1]; ++r) {
                const auto [P, Q] = members_[r];
                const auto& s1 = basis.l2_shell(P);
                const auto& s2 = basis.l2_shell(Q);
                const size_t nt = SiteFieldHermite::count(s1.contr[0].l + s2.contr[0].l);
                const size_t ntd = SiteFieldHermite::count(s1.contr[0].l + s2.contr[0].l + 1);
                const size_t nab = basis.shell(P).nfunction() * basis.shell(Q).nfunction();
                const size_t ncc = static_cast<size_t>(s1.cartesian_size()) * s2.cartesian_size();
                const double mult = P == Q ? 1.0 : 2.0;
                for (size_t kk = primitive_offset_[n]; kk < primitive_offset_[n + 1]; ++kk) {
                    double* b = &prim_B[kk * nB];
                    std::fill(Hc.begin(), Hc.begin() + ncc * nt, 0.0);
                    for_each_hermite(s1, s2, primitives_[kk][0], primitives_[kk][1], centres_[kk], cca, hermite_.index,
                                     D, E, [&](int cc, int c, double h) { Hc[cc * nt + c] += h; });
                    to_pure(P, Q, Hc.data(), nt, tmp.data(), Hp.data(), nab);
                    for (size_t c = 0; c < nt; ++c) {
                        const auto& x = hermite_.tuv[c];
                        double sum = 0.0;
                        for (size_t ab = 0; ab < nab; ++ab) sum += std::fabs(Hp[c * nab + ab]);
                        b[x[0] + x[1] + x[2] + delta] += mult * sum;
                        if (c == 0) prim_A0[kk] += mult * sum;
                    }
                    if (delta == 0) continue;
                    std::fill(Hc.begin(), Hc.begin() + 6 * ncc * ntd, 0.0);
                    for_each_hermite_derivative(
                        s1, s2, primitives_[kk][0], primitives_[kk][1], centres_[kk], cca, hermite_.index, D, E,
                        [&](int cc, int d, int c, double g) { Hc[(d * ncc + cc) * ntd + c] += g; });
                    std::fill(sums.begin(), sums.end(), 0.0);
                    for (int d = 0; d < 6; ++d) {
                        to_pure(P, Q, &Hc[d * ncc * ntd], ntd, tmp.data(), Hp.data(), nab);
                        for (size_t c = 0; c < ntd; ++c) {
                            const auto& x = hermite_.tuv[c];
                            double sum = 0.0;
                            for (size_t ab = 0; ab < nab; ++ab) sum += std::fabs(Hp[c * nab + ab]);
                            sums[d * nB + x[0] + x[1] + x[2]] += mult * sum;
                        }
                    }
                    for (int mo = 0; mo < nB; ++mo) {
                        double largest = 0.0;
                        for (int d = 0; d < 6; ++d) largest = std::max(largest, sums[d * nB + mo]);
                        b[mo] += largest;
                    }
                }
            }
        }
    }
#pragma omp parallel for schedule(dynamic, 4) num_threads(Process::environment.get_n_threads())
    for (size_t N = 0; N < nnode; ++N) {
        TreeNode& node = nodes_[N];
        std::array<double, 3> lo, hi;
        for (int k = 0; k < 3; ++k) {
            lo[k] = std::numeric_limits<double>::infinity();
            hi[k] = -std::numeric_limits<double>::infinity();
        }
        for (size_t i = node.first_pair; i < node.last_pair; ++i) {
            const size_t n = tree_pairs_[i];
            for (size_t kk = primitive_offset_[n]; kk < primitive_offset_[n + 1]; ++kk)
                for (int k = 0; k < 3; ++k) {
                    lo[k] = std::min(lo[k], centres_[kk][k]);
                    hi[k] = std::max(hi[k], centres_[kk][k]);
                }
        }
        for (int k = 0; k < 3; ++k) node.C[k] = 0.5 * (lo[k] + hi[k]);
        node.rho = node.lambda = 0.0;
        for (size_t i = node.first_pair; i < node.last_pair; ++i) {
            const size_t n = tree_pairs_[i];
            for (size_t kk = primitive_offset_[n]; kk < primitive_offset_[n + 1]; ++kk) {
                const double d = distance(centres_[kk].data(), node.C.data());
                node.rho = std::max(node.rho, d);
                node.lambda = std::max(node.lambda, d + radii_[kk]);
                for (int mo = 0; mo < nB; ++mo) node_B_[N * nB + mo] += prim_B[kk * nB + mo];
                node_A0_[N] += prim_A0[kk];
            }
        }
    }
    for (size_t N = 0; N < nnode; ++N) {
        if (nodes_[N].nchild == 0) leaves_.push_back(N);
        if (nodes_[N].parent < 0) roots_.push_back(N);
    }
}

/// Smallest far order L <= kMaxOrder of node N for block b, -1 if none passes or none costs less than cost_limit.
int SiteField::far_order(int N, size_t b, double cost_limit) const {
    const TreeNode& node = nodes_[N];
    const double R = distance(node.C.data(), blocks_[b].data()) - blocks_[b][3];
    if (R < node.lambda) return -1;
    // sum_m B_m m! R^(delta - m) S(L, m, rho/R) <= kFarEps A_0 for the smallest L <= kMaxOrder.
    const int nB = nmax_ + 1;
    const double* B = &node_B_[N * nB];
    const double x = node.rho / R;
    // The term m = delta alone is >= A_0 x^(L + 1 - delta) at order L (B_delta >= A_0): no order can pass
    // unless x^(kMaxOrder + 1 - delta) <= kFarEps (this also keeps x <= 0.33 below), and an accepted L has
    // L >= ln(kFarEps)/ln(x) - 1 + delta, so no order is cheaper than cost_limit when that bound is not.
    if (!(std::pow(x, kMaxOrder + 1 - max_derivative_) <= kFarEps)) return -1;
    if (x > 0.0) {
        const int lowest =
            std::max(0, static_cast<int>(std::ceil(std::log(kFarEps) / std::log(x) - 1.0 + max_derivative_ - 1e-9)));
        if (!(kFarCost * packed_size(lowest) < cost_limit)) return -1;
    }
    std::array<double, kMaxOrder + 1> tail{}, S{};
    double factor = max_derivative_ == 1 ? R : 1.0;
    for (int mo = 0; mo < nB; ++mo) {
        if (B[mo] > 0.0) {
            tail_series(kMaxOrder, mo, x, far_log_binomial_[mo], S.data());
            const double fact = far_factorial_[mo];
            for (int L = 0; L <= kMaxOrder; ++L) tail[L] += B[mo] * fact * factor * S[L];
        }
        factor /= R;
    }
    const double target = kFarEps * node_A0_[N];
    if (!(tail[kMaxOrder] <= target)) return -1;
    int L = kMaxOrder;
    while (L > 0 && tail[L - 1] <= target) --L;
    return L;
}

size_t SiteField::block_sites(size_t b) const { return std::min(nsite_, (b + 1) * kSiteBlock) - b * kSiteBlock; }

void SiteField::build_items() {
    const size_t nblock = blocks_.size();
    const size_t nnode = nodes_.size();
    const int delta = max_derivative_;
    // Cost per site of a pair (cost model, see kFarCost): classical_cost for the level choice, deal_cost (the
    // components of order n_k + delta) for the deal; a near pair adds boys_cost(n, b) to both.
    std::vector<double> classical_cost(pair_order_.size()), deal_cost(pair_order_.size());
    for (size_t n = 0; n < pair_order_.size(); ++n) {
        const double kept = primitive_offset_[n + 1] - primitive_offset_[n];
        classical_cost[n] = kClassicalCost * kept * SiteFieldHermite::count(pair_order_[n]);
        deal_cost[n] = kClassicalCost * kept * SiteFieldHermite::count(pair_order_[n] + delta);
    }
    auto boys_cost = [&](size_t n, size_t b) {
        return kBoysCost * (pair_order_[n] + delta + 1) * static_cast<double>(boys_primitives(n, b));
    };
    // Per block, from the roots down (each node with its far order L, -1 when not far, cost
    // kFarCost (L + 1)^2): a leaf takes far when it is cheaper than its pairs on the classical or near level,
    // else it is a (leaf, block) item; an internal far node is taken when its cost does not exceed the sum over
    // its children of a leaf child's cheapest level or an internal child's far cost (infinite when not far);
    // otherwise, and for an internal node that is not far, its children are visited. A leaf carries the
    // selection and deal costs per site of its pairs for the block.
    // One descent serves a bundle of up to kItemBundle adjacent (Morton order) blocks: a stack entry is a node with
    // the mask of the bundle blocks open at it and their visit data, so the node and pair data are read once per
    // bundle; each block takes the decisions, sums and item order of its own descent (preorder of its subtree).
    struct Visit {
        int L;
        double pairs, deal;
    };
    // Pair data in tree order: sphere, classical_cost, deal_cost and kept index of tree_pairs_[p].
    struct TreePair {
        std::array<double, 4> sphere;
        double classical, deal;
        size_t n;
    };
    const int nthreads = Process::environment.get_n_threads();
    std::vector<TreePair> tree_pair(tree_pairs_.size());
#pragma omp parallel for schedule(static) num_threads(nthreads)
    for (size_t p = 0; p < tree_pairs_.size(); ++p) {
        const size_t n = tree_pairs_[p];
        tree_pair[p] = {spheres_[n], classical_cost[n], deal_cost[n], n};
    }
    // Bundles of nblock / (2 threads) blocks (1 .. kItemBundle): two bundles per thread at least.
    const size_t bundle = std::clamp<size_t>(nblock / (2 * nthreads), 1, kItemBundle);
    const size_t nbundle = (nblock + bundle - 1) / bundle;
    // Items per block, filled by the descent threads; freed on the calling thread on return, since a free on a worker
    // thread moves the chunk into that thread's allocator cache.
    std::vector<std::vector<std::pair<std::uint32_t, std::uint32_t>>> far(nblock);
    std::vector<std::vector<std::pair<std::uint32_t, double>>> leaf_items(nblock);
    std::vector<size_t> visited(nblock, 0);
    // far_cost[L + 1] = kFarCost packed_size(L), infinite at L = -1. Stored so that the sums below add table values,
    // with no product contractible into an fma (an exact tie cost(L) == below is decided by the rounded sum).
    std::array<double, kMaxOrder + 2> far_cost;
    far_cost[0] = std::numeric_limits<double>::infinity();
    for (int L = 0; L <= kMaxOrder; ++L) far_cost[L + 1] = kFarCost * packed_size(L);
    auto cost = [&](int L) { return far_cost[L + 1]; };
#pragma omp parallel num_threads(nthreads)
    {
        // Entry i of the stack: (node, open mask), its visit data at slots[i bundle + j] for bundle block j.
        std::vector<std::pair<int, std::uint32_t>> stack;
        std::vector<Visit> slots, kids, cur(bundle);
        std::vector<double> below(bundle);
#pragma omp for schedule(dynamic)
        for (size_t u = 0; u < nbundle; ++u) {
            const size_t b0 = u * bundle;
            const std::uint32_t all = (std::uint32_t{1} << std::min(bundle, nblock - b0)) - 1;
            // Visit data of leaf N for the blocks of mask: its pairs' selection and deal costs per site.
            auto leaf_visit = [&](int N, std::uint32_t mask, Visit* v) {
                for (std::uint32_t m = mask; m; m &= m - 1) v[std::countr_zero(m)] = {-1, 0.0, 0.0};
                for (size_t p = nodes_[N].first_pair; p < nodes_[N].last_pair; ++p) {
                    const TreePair& t = tree_pair[p];
                    for (std::uint32_t m = mask; m; m &= m - 1) {
                        const int j = std::countr_zero(m);
                        const double boys = outside(t.sphere, blocks_[b0 + j]) ? 0.0 : boys_cost(t.n, b0 + j);
                        v[j].pairs += t.classical + boys;
                        v[j].deal += t.deal + boys;
                    }
                }
            };
            stack.clear();
            slots.clear();
            for (auto it = roots_.rbegin(); it != roots_.rend(); ++it) {
                stack.emplace_back(*it, all);
                slots.resize(slots.size() + bundle);
                Visit* v = &slots[slots.size() - bundle];
                if (nodes_[*it].nchild == 0) leaf_visit(*it, all, v);
                for (std::uint32_t m = all; m; m &= m - 1) {
                    const int j = std::countr_zero(m);
                    if (nodes_[*it].nchild != 0) v[j] = {-1, 0.0, 0.0};
                    v[j].L = far_order(*it, b0 + j);
                }
            }
            for (std::uint32_t m = all; m; m &= m - 1) visited[b0 + std::countr_zero(m)] += roots_.size();
            while (!stack.empty()) {
                const auto [N, mask] = stack.back();
                stack.pop_back();
                std::copy(slots.end() - bundle, slots.end(), cur.begin());
                slots.resize(slots.size() - bundle);
                const TreeNode& node = nodes_[N];
                if (node.nchild == 0) {
                    for (std::uint32_t m = mask; m; m &= m - 1) {
                        const int j = std::countr_zero(m);
                        if (cur[j].L >= 0 && cost(cur[j].L) < cur[j].pairs)
                            far[b0 + j].emplace_back(N, cur[j].L);
                        else
                            leaf_items[b0 + j].emplace_back(N, cur[j].deal);
                    }
                    continue;
                }
                // A leaf child takes far only below its pair cost, so its far order is searched below that cost.
                kids.resize(node.nchild * bundle);
                for (std::uint32_t m = mask; m; m &= m - 1) below[std::countr_zero(m)] = 0.0;
                for (int i = 0; i < node.nchild; ++i) {
                    const int c = node.first_child + i;
                    Visit* k = &kids[i * bundle];
                    const bool leaf = nodes_[c].nchild == 0;
                    if (leaf) leaf_visit(c, mask, k);
                    for (std::uint32_t m = mask; m; m &= m - 1) {
                        const int j = std::countr_zero(m);
                        if (leaf) {
                            k[j].L = far_order(c, b0 + j, k[j].pairs);
                            below[j] += std::min(cost(k[j].L), k[j].pairs);
                        } else {
                            k[j] = {far_order(c, b0 + j), 0.0, 0.0};
                            below[j] += cost(k[j].L);
                        }
                    }
                }
                std::uint32_t open = 0;
                for (std::uint32_t m = mask; m; m &= m - 1) {
                    const int j = std::countr_zero(m);
                    visited[b0 + j] += node.nchild;
                    if (cur[j].L >= 0 && cost(cur[j].L) <= below[j])
                        far[b0 + j].emplace_back(N, cur[j].L);
                    else
                        open |= std::uint32_t{1} << j;
                }
                if (open == 0) continue;
                for (int i = node.nchild - 1; i >= 0; --i) {
                    stack.emplace_back(node.first_child + i, open);
                    slots.insert(slots.end(), kids.begin() + i * bundle, kids.begin() + (i + 1) * bundle);
                }
            }
        }
    }
    visited_ = std::accumulate(visited.begin(), visited.end(), static_cast<size_t>(0));
    far_offset_.assign(nblock + 1, 0);
    for (size_t b = 0; b < nblock; ++b) far_offset_[b + 1] = far_offset_[b] + far[b].size();
    far_.resize(far_offset_[nblock]);
#pragma omp parallel for schedule(dynamic, 16) num_threads(nthreads)
    for (size_t b = 0; b < nblock; ++b) std::copy(far[b].begin(), far[b].end(), far_.begin() + far_offset_[b]);
    // The same far items by node; lfar of a node = the highest order of its far items.
    group_by_key<std::uint32_t>(
        nblock, nnode, nthreads,
        [&](size_t b, auto&& f) {
            for (const auto& [N, L] : far[b]) f(N, L);
        },
        far_node_offset_, far_by_node_);
#pragma omp parallel for schedule(dynamic, 256) num_threads(nthreads)
    for (size_t N = 0; N < nnode; ++N)
        for (size_t i = far_node_offset_[N]; i < far_node_offset_[N + 1]; ++i)
            nodes_[N].lfar = std::max(nodes_[N].lfar, static_cast<int>(far_by_node_[i].second));
    // Active block ranges of every leaf; deal costs of the units: a leaf sums (sites of b) x its deal cost per
    // site over its blocks b, a one-centre group (sites of b) x (kClassicalCost count(order[j] + delta) for its
    // multipole, j = prefix[b] > 0, + the near deal costs of its pairs from j on).
    const size_t nleaf = leaves_.size();
    std::vector<int> leaf_index(nnode, -1);
    for (size_t i = 0; i < nleaf; ++i) leaf_index[leaves_[i]] = i;
    std::vector<size_t> item_offset;
    std::vector<std::pair<std::uint32_t, double>> leaf_blocks;
    group_by_key<double>(
        nblock, nleaf, nthreads,
        [&](size_t b, auto&& f) {
            for (const auto& [N, deal] : leaf_items[b]) f(leaf_index[N], deal);
        },
        item_offset, leaf_blocks);
    unit_cost_.assign(nleaf + groups_.size(), 0.0);
    leaf_offset_.assign(nleaf + 1, 0);
#pragma omp parallel for schedule(dynamic, 64) num_threads(nthreads)
    for (size_t i = 0; i < nleaf; ++i) {
        size_t nrange = 0;
        double unit = 0.0;
        for (size_t r = item_offset[i]; r < item_offset[i + 1]; ++r) {
            const size_t b = leaf_blocks[r].first;
            if (r == item_offset[i] || leaf_blocks[r - 1].first + 1 != b) ++nrange;
            unit += block_sites(b) * leaf_blocks[r].second;
        }
        leaf_offset_[i + 1] = nrange;
        unit_cost_[i] = unit;
    }
    for (size_t i = 0; i < nleaf; ++i) leaf_offset_[i + 1] += leaf_offset_[i];
    leaf_ranges_.resize(leaf_offset_[nleaf]);
#pragma omp parallel for schedule(dynamic, 64) num_threads(nthreads)
    for (size_t i = 0; i < nleaf; ++i) {
        size_t c = leaf_offset_[i];
        for (size_t r = item_offset[i]; r < item_offset[i + 1]; ++r) {
            const std::uint32_t b = leaf_blocks[r].first;
            if (r == item_offset[i] || leaf_blocks[r - 1].first + 1 != b)
                leaf_ranges_[c++] = {b, b + 1};
            else
                leaf_ranges_[c - 1].second = b + 1;
        }
    }
#pragma omp parallel for schedule(dynamic) num_threads(nthreads)
    for (size_t gi = 0; gi < groups_.size(); ++gi) {
        const CentreGroup& g = groups_[gi];
        double cost = 0.0;
        for (size_t b = 0; b < nblock; ++b) {
            const size_t j = g.prefix[b];
            double block = j > 0 ? kClassicalCost * SiteFieldHermite::count(g.order[j] + delta) : 0.0;
            for (size_t i = j; i < g.pairs.size(); ++i) block += deal_cost[g.pairs[i]] + boys_cost(g.pairs[i], b);
            cost += block_sites(b) * block;
        }
        unit_cost_[leaves_.size() + gi] = cost;
    }
    // Orders the moments of the traversals are needed to: max(lfar, lreq of the parent); parents come before
    // children. Stored per pass: (lfar + 1)^2 for the nodes with far items.
    for (size_t N = 0; N < nnode; ++N) {
        const int up = nodes_[N].parent >= 0 ? nodes_[nodes_[N].parent].lreq : -1;
        nodes_[N].lreq = std::max(nodes_[N].lfar, up);
        if (nodes_[N].lreq >= 0 && up < 0) tops_.push_back(N);
    }
    moment_offset_.assign(1, 0);
    for (size_t N = 0; N < nnode; ++N)
        moment_offset_.push_back(moment_offset_.back() + (nodes_[N].lfar >= 0 ? packed_size(nodes_[N].lfar) : 0));
}

size_t SiteField::hermite_doubles() const {
    size_t n = hermite_size_;
    for (const auto& g : groups_) {
        const size_t count = g.prefix.empty() ? 0 : *std::max_element(g.prefix.begin(), g.prefix.end());
        n += (count + 1) * SiteFieldHermite::count(g.order.back());
    }
    return n;
}

size_t SiteField::doubles_per_density() const { return hermite_doubles() + moment_offset_.back(); }

SiteFieldStats SiteField::stats() const {
    SiteFieldStats s{};
    s.classical_order_work.assign(nmax_ + 1, 0.0);
    s.near_order_work.assign(nmax_ + 1, 0.0);
    s.centre_order_work.assign(nmax_ + 1, 0.0);
    s.shell_pairs = nshellpair_;
    s.primitive_pairs = nprimpair_;
    s.kept_shell_pairs = members_.size();
    s.pair_classes = pair_order_.size();
    s.kept_primitive_pairs = primitives_.size();
    s.dropped_bound = dropped_;
    s.sites = nsite_;
    s.blocks = blocks_.size();
    s.nodes = nodes_.size();
    s.leaves = leaves_.size();
    s.bytes_sites = nsite_ * 3 * sizeof(double) + order_.capacity() * sizeof(size_t);
    s.bytes_primitives = primitives_.capacity() * sizeof(primitives_[0]) +
                         (primitive_offset_.capacity() + member_offset_.capacity()) * sizeof(size_t) +
                         members_.capacity() * sizeof(members_[0]);
    s.bytes_work = far_.capacity() * sizeof(far_[0]) + far_by_node_.capacity() * sizeof(far_by_node_[0]) +
                   (far_offset_.capacity() + far_node_offset_.capacity() + leaf_offset_.capacity()) * sizeof(size_t) +
                   leaf_ranges_.capacity() * sizeof(leaf_ranges_[0]);
    s.bytes_classical = centres_.capacity() * sizeof(centres_[0]) +
                        (exponents_.capacity() + radii_.capacity()) * sizeof(double) +
                        blocks_.capacity() * sizeof(blocks_[0]) + spheres_.capacity() * sizeof(spheres_[0]) +
                        hermite_offset_.capacity() * sizeof(size_t) + centre_atom_.capacity() * sizeof(int);
    s.bytes_tree = nodes_.capacity() * sizeof(TreeNode) +
                   (node_B_.capacity() + node_A0_.capacity()) * sizeof(double) +
                   tree_pairs_.capacity() * sizeof(size_t) + moment_offset_.capacity() * sizeof(size_t) +
                   (leaves_.capacity() + roots_.capacity() + tops_.capacity()) * sizeof(int);
    s.hermite_doubles = hermite_doubles();
    for (const auto& g : groups_)
        s.bytes_classical += g.pairs.capacity() * sizeof(size_t) + g.radius.capacity() * sizeof(double) +
                             g.order.capacity() * sizeof(int) + g.prefix.capacity() * sizeof(std::uint32_t);
    s.moment_doubles = moment_offset_.back();
    // Moments held by one traversal path: every node on it with the moments of its children.
    {
        std::vector<size_t> path(nodes_.size(), 0);
        for (size_t N = 0; N < nodes_.size(); ++N) {
            const TreeNode& node = nodes_[N];
            if (node.lreq < 0) continue;
            size_t own = packed_size(node.lreq);
            for (int c = node.first_child; c < node.first_child + node.nchild; ++c)
                own += nodes_[c].lreq >= 0 ? packed_size(nodes_[c].lreq) : 0;
            path[N] = own + (node.parent >= 0 ? path[node.parent] : 0);
            s.moment_stack_doubles = std::max(s.moment_stack_doubles, path[N]);
        }
    }
    s.visited_nodes = visited_;
    double order_sum = 0.0;
    for (size_t b = 0; b < blocks_.size(); ++b)
        for (size_t i = far_offset_[b]; i < far_offset_[b + 1]; ++i) {
            const int N = far_[i].first;
            const TreeNode& node = nodes_[N];
            ++s.far_items;
            order_sum += far_[i].second;
            s.far_node_sites += block_sites(b);
            s.far_work += static_cast<double>(block_sites(b)) * packed_size(far_[i].second);
            s.far_pair_sites += (node.last_pair - node.first_pair) * block_sites(b);
            const double R = distance(node.C.data(), blocks_[b].data()) - blocks_[b][3];
            s.far_gradient_scale += block_sites(b) * node_A0_[N] / std::pow(R, 1 + max_derivative_);
        }
    s.far_mean_order = s.far_items > 0 ? order_sum / s.far_items : 0.0;
    for (size_t i = 0; i < leaves_.size(); ++i) {
        const TreeNode& node = nodes_[leaves_[i]];
        for (size_t r = leaf_offset_[i]; r < leaf_offset_[i + 1]; ++r)
            for (size_t b = leaf_ranges_[r].first; b < leaf_ranges_[r].second; ++b)
                for (size_t p = node.first_pair; p < node.last_pair; ++p) {
                    const size_t n = tree_pairs_[p];
                    if (classical(n, b)) {
                        const double kept_sites =
                            static_cast<double>(block_sites(b)) * (primitive_offset_[n + 1] - primitive_offset_[n]);
                        const int order = pair_order_[n] + max_derivative_;
                        s.classical_pair_sites += block_sites(b);
                        s.classical_work += kept_sites * SiteFieldHermite::count(pair_order_[n]);
                        s.classical_order_work[order] += kept_sites * SiteFieldHermite::count(order);
                    } else {
                        s.near_pair_sites += block_sites(b);
                    }
                }
    }
    for (const auto& g : groups_)
        for (size_t b = 0; b < blocks_.size(); ++b) {
            s.centre_pair_sites += g.prefix[b] * block_sites(b);
            s.near_pair_sites += (g.pairs.size() - g.prefix[b]) * block_sites(b);
            if (g.prefix[b] > 0) {
                s.centre_group_sites += block_sites(b);
                const int order = g.order[g.prefix[b]] + max_derivative_;
                s.classical_work += static_cast<double>(block_sites(b)) * SiteFieldHermite::count(g.order[g.prefix[b]]);
                s.centre_order_work[order] += static_cast<double>(block_sites(b)) * SiteFieldHermite::count(order);
            }
        }
    // (kept primitive pair, site) of the near items: Boys where p_k |P_k - r_s|^2 < T0(n_k + delta).
    {
        double** xyz = sorted_sites_->pointer();
        const size_t nleaf = leaves_.size();
        size_t prim_sites = 0, boys_sites = 0;
        double boys_orders = 0.0;
        double* ow = s.near_order_work.data();
        auto near_item = [&](size_t n, size_t b, size_t& ps, size_t& bs, double& bo, double* w) {
            const int order = pair_order_[n] + max_derivative_;
            const double t0 = t0_[order];
            const size_t first = b * kSiteBlock, last = std::min(nsite_, first + kSiteBlock);
            for (size_t kk = primitive_offset_[n]; kk < primitive_offset_[n + 1]; ++kk) {
                const double p = exponents_[kk];
                for (size_t i = first; i < last; ++i) {
                    const double d = distance(centres_[kk].data(), xyz[i]);
                    ++ps;
                    if (p * d * d < t0) {
                        ++bs;
                        bo += order + 1;
                    }
                }
            }
            w[order] += static_cast<double>(primitive_offset_[n + 1] - primitive_offset_[n]) * (last - first) *
                        SiteFieldHermite::count(order);
        };
#pragma omp parallel for schedule(dynamic) reduction(+ : prim_sites, boys_sites, boys_orders, ow[:nmax_ + 1]) \
    num_threads(Process::environment.get_n_threads())
        for (size_t u = 0; u < nleaf + groups_.size(); ++u) {
            if (u < nleaf) {
                const TreeNode& node = nodes_[leaves_[u]];
                for (size_t r = leaf_offset_[u]; r < leaf_offset_[u + 1]; ++r)
                    for (size_t b = leaf_ranges_[r].first; b < leaf_ranges_[r].second; ++b)
                        for (size_t p = node.first_pair; p < node.last_pair; ++p)
                            if (!classical(tree_pairs_[p], b))
                                near_item(tree_pairs_[p], b, prim_sites, boys_sites, boys_orders, ow);
            } else {
                const CentreGroup& g = groups_[u - nleaf];
                for (size_t b = 0; b < blocks_.size(); ++b)
                    for (size_t i = g.prefix[b]; i < g.pairs.size(); ++i)
                        near_item(g.pairs[i], b, prim_sites, boys_sites, boys_orders, ow);
            }
        }
        s.near_primitive_sites = prim_sites;
        s.near_boys_sites = boys_sites;
        s.near_boys_orders = boys_orders;
        s.near_primitive_work = std::accumulate(s.near_order_work.begin(), s.near_order_work.end(), 0.0);
    }
    s.construction_seconds = construction_seconds_;
    return s;
}

void SiteField::hermite_densities(const std::vector<SharedMatrix>& X, std::vector<double>& D2,
                                  std::vector<std::vector<double>>& DG) const {
    const size_t m = X.size();
    const int max_am = basis_->max_am();
    const size_t npair = ShellPairRange::max_size(*basis_);
    const size_t ncart = (max_am + 1) * (max_am + 2) / 2;
    const int D = nmax_ + 1;
    const auto cca = cca_components(max_am);
    D2.assign(hermite_size_ * m, 0.0);
    DG.resize(groups_.size());
    for (size_t g = 0; g < groups_.size(); ++g) {
        const size_t count = *std::max_element(groups_[g].prefix.begin(), groups_[g].prefix.end());
        DG[g].assign((count + 1) * SiteFieldHermite::count(groups_[g].order.back()) * m, 0.0);
    }
    const size_t nleaf = leaves_.size();
#pragma omp parallel num_threads(Process::environment.get_n_threads())
    {
        std::vector<double> Xg(m * npair), tmp(ncart * ncart), Xc(ncart * ncart * m);
        HermiteE E(max_am);
        // out[(k stride + c) m + x] += D^k_c(X_x) over the kept primitive pairs k of kept pair n, member by member.
        auto contract = [&](size_t n, double* out, size_t stride) {
            for (size_t r = member_offset_[n]; r < member_offset_[n + 1]; ++r) {
                const auto [P, Q] = members_[r];
                const ShellPairRange range(*basis_, P, Q);
                for (size_t x = 0; x < m; ++x) range.gather(X[x]->pointer(), &Xg[x * npair]);
                to_cartesian(P, Q, Xg.data(), npair, m, tmp.data(), Xc.data());
                const auto& s1 = basis_->l2_shell(P);
                const auto& s2 = basis_->l2_shell(Q);
                for (size_t kk = primitive_offset_[n]; kk < primitive_offset_[n + 1]; ++kk) {
                    double* Dk = out + (kk - primitive_offset_[n]) * stride * m;
                    for_each_hermite(s1, s2, primitives_[kk][0], primitives_[kk][1], centres_[kk], cca, hermite_.index,
                                     D, E, [&](int cc, int c, double h) {
                                         for (size_t x = 0; x < m; ++x) Dk[c * m + x] += h * Xc[cc * m + x];
                                     });
                }
            }
        };
#pragma omp for schedule(dynamic)
        for (size_t u = 0; u < nleaf + groups_.size(); ++u) {
            if (u < nleaf) {
                const TreeNode& node = nodes_[leaves_[u]];
                for (size_t p = node.first_pair; p < node.last_pair; ++p) {
                    const size_t n = tree_pairs_[p];
                    contract(n, &D2[hermite_offset_[n] * m], SiteFieldHermite::count(pair_order_[n]));
                }
            } else {
                // Every pair of the group by its primitive pairs; slot j + 1 = slot j + sum_k D^k of pair j (all
                // P_k = A) for j < count.
                const size_t g = u - nleaf;
                const size_t nt = SiteFieldHermite::count(groups_[g].order.back());
                const size_t count = DG[g].size() / (nt * m) - 1;
                for (size_t j = 0; j < groups_[g].pairs.size(); ++j) {
                    const size_t n = groups_[g].pairs[j];
                    const size_t ntj = SiteFieldHermite::count(pair_order_[n]);
                    const double* Dn = &D2[hermite_offset_[n] * m];
                    contract(n, &D2[hermite_offset_[n] * m], ntj);
                    if (j >= count) continue;
                    double* slot = &DG[g][(j + 1) * nt * m];
                    std::copy(slot - nt * m, slot, slot);
                    for (size_t k = 0; k < primitive_offset_[n + 1] - primitive_offset_[n]; ++k)
                        for (size_t i = 0; i < ntj * m; ++i) slot[i] += Dn[k * ntj * m + i];
                }
            }
        }
    }
}

bool SiteField::classical(size_t n, size_t b) const { return outside(spheres_[n], blocks_[b]); }

size_t SiteField::boys_primitives(size_t n, size_t b) const {
    size_t count = 0;
    for (size_t kk = primitive_offset_[n]; kk < primitive_offset_[n + 1]; ++kk)
        count += distance(centres_[kk].data(), blocks_[b].data()) - blocks_[b][3] < radii_[kk];
    return count;
}

SiteField::UnitDeal SiteField::unit_deal() const {
    UnitDeal deal{Process::environment.get_n_threads(), {}, {leaf_offset_.begin(), leaf_offset_.end() - 1}};
    if (deal.nthreads != share_threads_) deal.share = deal_by_cost(unit_cost_, deal.nthreads);
    return deal;
}

size_t SiteField::walk_offsets(int raise, bool two_centre, std::vector<size_t>& offset) const {
    offset.assign(pair_order_.size(), std::numeric_limits<size_t>::max());
    size_t size = 0;
    auto place = [&](size_t n) {
        offset[n] = size;
        size += (primitive_offset_[n + 1] - primitive_offset_[n]) * SiteFieldHermite::count(pair_order_[n] + raise);
    };
    const size_t nleaf = leaves_.size();
    for (const auto& units : share_)
        for (size_t u : units) {
            if (u < nleaf) {
                const TreeNode& node = nodes_[leaves_[u]];
                for (size_t p = node.first_pair; p < node.last_pair; ++p) place(tree_pairs_[p]);
            } else if (!two_centre) {
                for (size_t n : groups_[u - nleaf].pairs) place(n);
            }
        }
    return size;
}

template <typename Begin, typename Pair, typename Centre, typename End>
void SiteField::walk_units(UnitDeal& deal, int thread, int team, size_t start, Begin begin, Pair pair,
                           Centre centre, End end) const {
    const auto& share = deal.share.empty() ? share_ : deal.share;
    const size_t nleaf = leaves_.size();
    auto near = [&](size_t n) { pair(n, t0_[pair_order_[n] + max_derivative_]); };
    const size_t nb = blocks_.size();
    for (size_t k = 0; k < nb; ++k) {
        const size_t b = start + k < nb ? start + k : start + k - nb;
        // Wrap to block 0: the leaf cursors of this thread's units restart at their first range.
        if (b == 0 && k > 0)
            for (int mine = thread; mine < deal.nthreads; mine += team)
                for (size_t u : share[mine])
                    if (u < nleaf) deal.cursor[u] = leaf_offset_[u];
        const size_t first = b * kSiteBlock, last = std::min(nsite_, first + kSiteBlock);
        bool open = false;
        for (int mine = thread; mine < deal.nthreads; mine += team)
            for (size_t u : share[mine]) {
                if (u < nleaf) {
                    // The leaf cursor of unit u (owned by this thread) moves to the first range ending after b.
                    size_t& c = deal.cursor[u];
                    while (c < leaf_offset_[u + 1] && leaf_ranges_[c].second <= b) ++c;
                    if (c == leaf_offset_[u + 1] || leaf_ranges_[c].first > b) continue;
                } else if (groups_[u - nleaf].prefix[b] == 0 && groups_[u - nleaf].pairs.empty()) {
                    continue;
                }
                if (!open) begin(b, first, last);
                open = true;
                if (u < nleaf) {
                    const TreeNode& node = nodes_[leaves_[u]];
                    for (size_t p = node.first_pair; p < node.last_pair; ++p) {
                        const size_t n = tree_pairs_[p];
                        if (classical(n, b))
                            pair(n, 0.0);
                        else
                            near(n);
                    }
                } else {
                    const CentreGroup& g = groups_[u - nleaf];
                    const size_t j = g.prefix[b];
                    if (j > 0) centre(u - nleaf, j);
                    for (size_t i = j; i < g.pairs.size(); ++i) near(g.pairs[i]);
                }
            }
        if (open) end(b, first, last);
    }
}

void SiteField::unit_potentials(size_t m, const std::vector<double>& D2, const std::vector<std::vector<double>>& DG,
                                double** phi) const {
    const size_t ntot = hermite_.tuv.size();
    UnitDeal deal = unit_deal();
    double** xyz = sorted_sites_->pointer();
    // Thread t of the team walks the blocks from t nb / team (cyclically); block b is flushed under locks[b].
    const size_t nb = blocks_.size();
    std::vector<std::mutex> locks(nb);

#pragma omp parallel num_threads(deal.nthreads)
    {
        const auto [thread, team] = thread_team();
        std::vector<double> acc(kSiteBlock * m, 0.0), rows(3 * kSiteBlock), T(ntot * kSiteBlock),
            work(SiteFieldHermite::work_size(nmax_, kSiteBlock));
        size_t padded = 0;
        // acc[x kSiteBlock + s] -= sum_{k, c} Dk[(k nt + c) m + x] T_c(P_k - r_s) over the sites of the block for
        // K primitives k (centre P[k], exponent p[k], threshold t0 of the initialiser), K nt <= ntot.
        auto multipole = [&](size_t K, const std::array<double, 3>* P, const double* p, double t0, int order,
                             const double* Dk) {
            const size_t nt = SiteFieldHermite::count(order);
            for_sub_blocks(hermite_, order, K, P, p, t0, rows.data(), padded, work.data(), T.data(),
                           [&](size_t s0, size_t S) {
                               contract_block(K * nt, m, Dk, T.data(), S, &acc[s0], kSiteBlock);
                           });
        };
        auto begin = [&](size_t, size_t first, size_t last) {
            padded = block_setup(xyz, nullptr, order_, first, last, 0, rows.data(), nullptr);
        };
        // The primitives of the class in stacks of at most stack_size(n_k).
        auto pair = [&](size_t n, double t0) {
            const size_t nt = SiteFieldHermite::count(pair_order_[n]);
            const size_t cap = stack_size(pair_order_[n], ntot);
            const size_t first = primitive_offset_[n], last = primitive_offset_[n + 1];
            for (size_t kk = first; kk < last; kk += cap)
                multipole(std::min(cap, last - kk), &centres_[kk], &exponents_[kk], t0, pair_order_[n],
                          &D2[(hermite_offset_[n] + (kk - first) * nt) * m]);
        };
        const double zero = 0.0;
        auto centre = [&](size_t g, size_t j) {
            const size_t nt = SiteFieldHermite::count(groups_[g].order.back());
            multipole(1, &groups_[g].A, &zero, 0.0, groups_[g].order[j], &DG[g][j * nt * m]);
        };
        auto end = [&](size_t b, size_t first, size_t last) {
            {
                std::lock_guard<std::mutex> hold(locks[b]);
                for (size_t s = first; s < last; ++s)
                    for (size_t x = 0; x < m; ++x) phi[order_[s]][x] += acc[x * kSiteBlock + s - first];
            }
            std::fill(acc.begin(), acc.end(), 0.0);
        };
        walk_units(deal, thread, team, thread * nb / team, begin, pair, centre, end);
    }
}

std::vector<double> SiteField::node_moments(int N, size_t m, const std::vector<double>& D2,
                                            std::vector<double>& M) const {
    const TreeNode& node = nodes_[N];
    const int L = node.lreq;
    std::vector<double> out(packed_size(L) * m, 0.0);
    std::vector<Complex> R(packed_size(L));
    if (node.nchild == 0) {
        // P2M of the Hermite point multipoles of the kept primitive pairs of the leaf.
        const int nmax = 2 * basis_->max_am();
        std::vector<Complex> q((nmax + 1) * (2 * nmax + 1) * m);
        for (size_t p = node.first_pair; p < node.last_pair; ++p) {
            const size_t n = tree_pairs_[p];
            const int order = pair_order_[n];
            const size_t nt = SiteFieldHermite::count(order);
            for (size_t kk = primitive_offset_[n]; kk < primitive_offset_[n + 1]; ++kk) {
                const double a[3] = {centres_[kk][0] - node.C[0], centres_[kk][1] - node.C[1],
                                     centres_[kk][2] - node.C[2]};
                regular_harmonics(L, a, R.data());
                moments_from_hermite(L, order, hermite_, &D2[(hermite_offset_[n] + (kk - primitive_offset_[n]) * nt) * m],
                                     m, R.data(), q.data(), out.data());
            }
        }
    } else {
        // The children (lreq >= L) as tasks, then M2M of each to order L.
        std::vector<std::vector<double>> child(node.nchild);
        for (int i = 0; i < node.nchild; ++i) {
#pragma omp task default(shared) firstprivate(i)
            child[i] = node_moments(node.first_child + i, m, D2, M);
        }
#pragma omp taskwait
        for (int i = 0; i < node.nchild; ++i) {
            const TreeNode& c = nodes_[node.first_child + i];
            const double d[3] = {c.C[0] - node.C[0], c.C[1] - node.C[1], c.C[2] - node.C[2]};
            regular_harmonics(L, d, R.data());
            moments_up(L, child[i].data(), m, R.data(), out.data());
            std::vector<double>().swap(child[i]);
        }
    }
    if (node.lfar >= 0) weigh_packed(node.lfar, out.data(), m, &M[moment_offset_[N] * m]);
    return out;
}

std::vector<double> SiteField::far_moments(size_t m, const std::vector<double>& D2) const {
    std::vector<double> M(moment_offset_.back() * m, 0.0);
    if (far_.empty()) return M;
#pragma omp parallel num_threads(Process::environment.get_n_threads())
#pragma omp single
    for (int N : tops_) {
#pragma omp task default(shared) firstprivate(N)
        node_moments(N, m, D2, M);
    }
    return M;
}

/// For every site block with far items: out (kSiteBlock x width) zeroed, then for each item (N, L) the sites shifted
/// to the node centre, r = A - C_N (SoA, kSiteBlock), and eval(N, L, count, r, work, out); then
/// scatter(first, count, out). work is a per-thread buffer of `scratch` doubles.
template <typename Eval, typename Scatter>
void SiteField::far_blocks(size_t width, size_t scratch, Eval eval, Scatter scatter) const {
    double** xyz = sorted_sites_->pointer();
#pragma omp parallel num_threads(Process::environment.get_n_threads())
    {
        std::vector<double> sites(3 * kSiteBlock), r(3 * kSiteBlock), out(kSiteBlock * width), work(scratch);
#pragma omp for schedule(dynamic)
        for (size_t b = 0; b < blocks_.size(); ++b) {
            if (far_offset_[b] == far_offset_[b + 1]) continue;
            const size_t first = b * kSiteBlock;
            const size_t count = std::min(nsite_, first + kSiteBlock) - first;
            gather_block(xyz, first, count, sites.data());
            std::fill(out.begin(), out.end(), 0.0);
            for (size_t i = far_offset_[b]; i < far_offset_[b + 1]; ++i) {
                const int N = far_[i].first;
                shift_block(sites.data(), nodes_[N].C.data(), r.data());
                eval(N, static_cast<int>(far_[i].second), count, r.data(), work.data(), out.data());
            }
            scatter(first, count, out.data());
        }
    }
}

void SiteField::far_potentials(size_t m, const std::vector<double>& M, double** phi) const {
    if (far_.empty()) return;
    // phi_s -= sum_p Mw_p I_p(r_s - C_N) over the far items (M = Mw, weighted), far_potential_block per item.
    far_blocks(
        m, kFarFused || m == 1 ? 0 : kSiteBlock * packed_size(kMaxOrder),
        [&](int N, int L, size_t count, const double* r, double* rows, double* out) {
            far_potential_block(L, r, &M[moment_offset_[N] * m], m, count, rows, out);
        },
        [&](size_t first, size_t count, const double* out) {
            for (size_t s = 0; s < count; ++s)
                for (size_t x = 0; x < m; ++x) phi[order_[first + s]][x] += out[s * m + x];
        });
}

SharedMatrix SiteField::potentials(const std::vector<SharedMatrix>& X) const {
    check_site_batch(*basis_, sorted_sites_, X);
    const size_t m = X.size();
    auto phi = std::make_shared<Matrix>("Site potentials", nsite_, m);
    if (nsite_ == 0 || m == 0) return phi;
    std::vector<double> D2;
    std::vector<std::vector<double>> DG;
    hermite_densities(X, D2, DG);
    unit_potentials(m, D2, DG, phi->pointer());
    far_potentials(m, far_moments(m, D2), phi->pointer());
    return phi;
}

void SiteField::unit_matrices(const SharedMatrix& Q, std::vector<double>& w2, std::vector<std::vector<double>>& G) const {
    const size_t m = Q->ncol();
    const size_t ntot = hermite_.tuv.size();
    UnitDeal deal = unit_deal();
    double** xyz = sorted_sites_->pointer();
    double** Qp = Q->pointer();

#pragma omp parallel num_threads(deal.nthreads)
    {
        const auto [thread, team] = thread_team();
        const size_t mv = register_columns(m);
        std::vector<double> q(m * kSiteBlock, 0.0), qs(mv * kSiteBlock), rows(3 * kSiteBlock), T(ntot * kSiteBlock),
            work(SiteFieldHermite::work_size(nmax_, kSiteBlock));
        size_t padded = 0;
        // wk[(k nt + c) m + x] += sum_s q_s,x T_c(P_k - r_s) over the sites of the block for K primitives k,
        // c < nt = count(order), K nt <= ntot.
        auto multipole = [&](size_t K, const std::array<double, 3>* P, const double* p, double t0, int order,
                             double* wk) {
            const size_t nt = SiteFieldHermite::count(order);
            for_sub_blocks(hermite_, order, K, P, p, t0, rows.data(), padded, work.data(), T.data(),
                           [&](size_t s0, size_t S) {
                               weigh_block(K * nt, m, &q[s0], kSiteBlock, qs.data() + s0 * mv, T.data(), S, wk);
                           });
        };
        auto begin = [&](size_t, size_t first, size_t last) {
            padded = block_setup(xyz, Qp, order_, first, last, m, rows.data(), q.data());
            site_major(q.data(), mv, qs.data());
        };
        // The primitives of the class in stacks of at most stack_size(n_k).
        auto pair = [&](size_t n, double t0) {
            const size_t nt = SiteFieldHermite::count(pair_order_[n]);
            const size_t cap = stack_size(pair_order_[n], ntot);
            const size_t first = primitive_offset_[n], last = primitive_offset_[n + 1];
            for (size_t kk = first; kk < last; kk += cap)
                multipole(std::min(cap, last - kk), &centres_[kk], &exponents_[kk], t0, pair_order_[n],
                          &w2[(hermite_offset_[n] + (kk - first) * nt) * m]);
        };
        const double zero = 0.0;
        auto centre = [&](size_t g, size_t j) {
            const size_t nt = SiteFieldHermite::count(groups_[g].order.back());
            multipole(1, &groups_[g].A, &zero, 0.0, groups_[g].order[j], &G[g][j * nt * m]);
        };
        walk_units(deal, thread, team, 0, begin, pair, centre, [](size_t, size_t, size_t) {});
    }
}

void SiteField::node_locals(int N, size_t m, std::vector<double>& W, const std::vector<double>& Wfar,
                            std::vector<double>& w, const std::vector<size_t>& offset, int raise) const {
    const TreeNode& node = nodes_[N];
    const int L = node.lreq;
    std::vector<Complex> R(packed_size(L));
    // W (order L) = inherited part + the far items of N (order lfar <= L, a prefix of the packed table).
    if (node.lfar >= 0)
        for (size_t i = 0; i < static_cast<size_t>(packed_size(node.lfar)) * m; ++i) W[i] += Wfar[moment_offset_[N] * m + i];
    if (node.nchild == 0) {
        // L2P into the Hermite potentials (order n_k + raise) of the kept primitive pairs of the leaf.
        std::vector<Complex> g((nmax_ + 1) * (2 * nmax_ + 1) * m);
        for (size_t p = node.first_pair; p < node.last_pair; ++p) {
            const size_t n = tree_pairs_[p];
            const int order = pair_order_[n] + raise;
            const size_t nt = SiteFieldHermite::count(order);
            for (size_t kk = primitive_offset_[n]; kk < primitive_offset_[n + 1]; ++kk) {
                const double a[3] = {centres_[kk][0] - node.C[0], centres_[kk][1] - node.C[1],
                                     centres_[kk][2] - node.C[2]};
                regular_harmonics(L, a, R.data());
                hermite_from_locals(L, order, hermite_, W.data(), m, R.data(), g.data(),
                                    &w[(offset[n] + (kk - primitive_offset_[n]) * nt) * m]);
            }
        }
        return;
    }
    // L2L of W to every child (order lreq(child) >= L), then the children as tasks.
    std::vector<std::vector<double>> child(node.nchild);
    for (int i = 0; i < node.nchild; ++i) {
        const TreeNode& c = nodes_[node.first_child + i];
        child[i].assign(packed_size(c.lreq) * m, 0.0);
        const double d[3] = {c.C[0] - node.C[0], c.C[1] - node.C[1], c.C[2] - node.C[2]};
        regular_harmonics(L, d, R.data());
        locals_down(L, W.data(), m, R.data(), child[i].data());
    }
    std::vector<double>().swap(W);
    for (int i = 0; i < node.nchild; ++i) {
#pragma omp task default(shared) firstprivate(i)
        node_locals(node.first_child + i, m, child[i], Wfar, w, offset, raise);
    }
#pragma omp taskwait
}

void SiteField::far_locals(const SharedMatrix& Q, std::vector<double>& w, const std::vector<size_t>& offset,
                           int raise) const {
    if (far_.empty()) return;
    const size_t m = Q->ncol();
    const int nthreads = Process::environment.get_n_threads();
    double** xyz = sorted_sites_->pointer();
    double** Qp = Q->pointer();
    std::vector<double> W(moment_offset_.back() * m, 0.0);
    // Site-ordered charge copy of nq columns (m, rounded up to kVec when kFarFused and m > 1): qs[k nq + x] =
    // Q[order_[k]][x], k the sorted site index; the block b starts at b kSiteBlock nq, zero on the padding.
    const size_t nq = kFarFused && m > 1 ? (m + kVec - 1) / kVec * kVec : m;
    std::vector<double> qs(blocks_.size() * kSiteBlock * nq, 0.0);
#pragma omp parallel for num_threads(nthreads)
    for (size_t k = 0; k < nsite_; ++k) std::copy(Qp[order_[k]], Qp[order_[k]] + m, &qs[k * nq]);
    // W_N = sum_s q_s I(r_s - C_N) over the far blocks of node N by far_charge_block into the per-thread acc (nq
    // columns per slot, kVec lane partials for m = 1), then W_N,p,x = acc[p nq + x] (m = 1: sum_v acc[p kVec + v]).
    const size_t width = m == 1 ? kVec : nq;
#pragma omp parallel num_threads(nthreads)
    {
        std::vector<double> r(3 * kSiteBlock), rows(kFarFused || m == 1 ? 0 : kSiteBlock * packed_size(kMaxOrder)),
            acc(packed_size(kMaxOrder) * width);
#pragma omp for schedule(dynamic)
        for (size_t N = 0; N < nodes_.size(); ++N) {
            if (far_node_offset_[N] == far_node_offset_[N + 1]) continue;
            double* WN = &W[moment_offset_[N] * m];
            const size_t nc = packed_size(nodes_[N].lfar);
            std::fill(acc.begin(), acc.begin() + nc * width, 0.0);
            for (size_t i = far_node_offset_[N]; i < far_node_offset_[N + 1]; ++i) {
                const size_t first = far_by_node_[i].first * kSiteBlock;
                const size_t count = std::min(nsite_, first + kSiteBlock) - first;
                gather_shift(xyz, first, count, nodes_[N].C.data(), r.data());
                far_charge_block(far_by_node_[i].second, r.data(), &qs[first * nq], nq, count, rows.data(),
                                 acc.data());
            }
            for (size_t p = 0; p < nc; ++p) {
                if (m == 1)
                    WN[p] = hsum(*reinterpret_cast<const SimdRegU*>(&acc[p * kVec]));
                else
                    std::copy(&acc[p * nq], &acc[p * nq] + m, &WN[p * m]);
            }
        }
    }
    // L2L in pre-order from every top, L2P at the leaves.
#pragma omp parallel num_threads(nthreads)
#pragma omp single
    for (int N : tops_) {
#pragma omp task default(shared) firstprivate(N)
        {
            std::vector<double> top(packed_size(nodes_[N].lreq) * m, 0.0);
            node_locals(N, m, top, W, w, offset, raise);
        }
    }
}

void SiteField::contract_matrices(size_t m, const std::vector<double>& w2, const std::vector<std::vector<double>>& G,
                                  std::vector<SharedMatrix>& V) const {
    const int max_am = basis_->max_am();
    const size_t npair = ShellPairRange::max_size(*basis_);
    const size_t ncart = (max_am + 1) * (max_am + 2) / 2;
    const int D = nmax_ + 1;
    const auto cca = cca_components(max_am);
    const size_t nleaf = leaves_.size();
#pragma omp parallel num_threads(Process::environment.get_n_threads())
    {
        std::vector<double> Vc(ncart * ncart * m), tmp(ncart * ncart), Vg(m * npair), running, own;
        HermiteE E(max_am);
        // V_x,ab -= sum_k sum_c H^{ab,k}_c w^k_c,x for every member of kept pair n, w^k at wk + (k stride) m.
        auto contract = [&](size_t n, const double* wk, size_t stride) {
            for (size_t r = member_offset_[n]; r < member_offset_[n + 1]; ++r) {
                const auto [P, Qs] = members_[r];
                const auto& s1 = basis_->l2_shell(P);
                const auto& s2 = basis_->l2_shell(Qs);
                std::fill(Vc.begin(), Vc.end(), 0.0);
                for (size_t kk = primitive_offset_[n]; kk < primitive_offset_[n + 1]; ++kk) {
                    const double* wkk = wk + (kk - primitive_offset_[n]) * stride * m;
                    for_each_hermite(s1, s2, primitives_[kk][0], primitives_[kk][1], centres_[kk], cca, hermite_.index,
                                     D, E, [&](int cc, int c, double h) {
                                         for (size_t x = 0; x < m; ++x) Vc[cc * m + x] -= h * wkk[c * m + x];
                                     });
                }
                to_pure(P, Qs, Vc.data(), m, tmp.data(), Vg.data(), npair);
                const ShellPairRange range(*basis_, P, Qs);
                for (size_t x = 0; x < m; ++x) range.scatter(&Vg[x * npair], V[x]->pointer());
            }
        };
#pragma omp for schedule(dynamic)
        for (size_t u = 0; u < nleaf + groups_.size(); ++u) {
            if (u < nleaf) {
                const TreeNode& node = nodes_[leaves_[u]];
                for (size_t p = node.first_pair; p < node.last_pair; ++p) {
                    const size_t n = tree_pairs_[p];
                    contract(n, &w2[hermite_offset_[n] * m], SiteFieldHermite::count(pair_order_[n]));
                }
            } else {
                // Primitive pair k of pair i of a group takes the sum of the slots j > i (the blocks where pair i
                // is inside the one-centre multipole) plus its own w^k (the blocks where it is near).
                const CentreGroup& g = groups_[u - nleaf];
                const size_t nt = SiteFieldHermite::count(g.order.back());
                const size_t count = G[u - nleaf].size() / (nt * m) - 1;
                running.assign(nt * m, 0.0);
                for (size_t i = g.pairs.size(); i-- > 0;) {
                    if (i < count)
                        for (size_t c = 0; c < nt * m; ++c) running[c] += G[u - nleaf][(i + 1) * nt * m + c];
                    const size_t n = g.pairs[i];
                    const size_t nti = SiteFieldHermite::count(pair_order_[n]);
                    const size_t nk = primitive_offset_[n + 1] - primitive_offset_[n];
                    const double* wn = &w2[hermite_offset_[n] * m];
                    own.resize(nk * nti * m);
                    for (size_t k = 0; k < nk; ++k)
                        for (size_t c = 0; c < nti * m; ++c) own[k * nti * m + c] = running[c] + wn[k * nti * m + c];
                    contract(n, own.data(), nti);
                }
            }
        }
    }
}

std::vector<SharedMatrix> SiteField::matrices(const SharedMatrix& Q) const {
    check_charge_sets(sorted_sites_, Q);
    const size_t m = Q->ncol();
    const int nbf = basis_->nbf();
    std::vector<SharedMatrix> V;
    for (size_t k = 0; k < m; ++k) V.push_back(std::make_shared<Matrix>("Site potential matrix", nbf, nbf));
    if (nsite_ == 0 || m == 0) return V;
    std::vector<double> w2(hermite_size_ * m, 0.0);
    std::vector<std::vector<double>> G(groups_.size());
    for (size_t g = 0; g < groups_.size(); ++g) {
        const size_t count = *std::max_element(groups_[g].prefix.begin(), groups_[g].prefix.end());
        G[g].assign((count + 1) * SiteFieldHermite::count(groups_[g].order.back()) * m, 0.0);
    }
    unit_matrices(Q, w2, G);
    far_locals(Q, w2, hermite_offset_, 0);
    contract_matrices(m, w2, G, V);
    return V;
}

void SiteField::unit_derivatives(size_t md, const SharedMatrix& C, bool dterm, const std::vector<double>& D2,
                                 const std::vector<std::vector<double>>& DG, const std::vector<size_t>& offset,
                                 std::vector<double>& wd, std::vector<std::vector<double>>& Ga,
                                 SitePotentialDerivatives& result) const {
    const size_t mc = C->ncol();
    // Target t: density X[d0 + t], weights W_t in column t of C (dterm); q in column cq.
    const size_t d0 = dterm ? 1 : 0;
    const size_t ntarget = md - d0;
    const size_t cq = mc - 1;
    const int natom = basis_->molecule()->natom();
    const size_t ntot = hermite_.tuv.size();
    UnitDeal deal = unit_deal();
    double** xyz = sorted_sites_->pointer();
    double** Cp = C->pointer();
    // Thread t of the team walks the blocks from t nb / team (cyclically); block b is flushed under locks[b].
    const size_t nb = blocks_.size();
    std::vector<std::mutex> locks(nb);

#pragma omp parallel num_threads(deal.nthreads)
    {
        const auto [thread, team] = thread_team();
        const size_t mv = register_columns(mc);
        std::vector<double> rows(3 * kSiteBlock), T(ntot * kSiteBlock),
            work(SiteFieldHermite::work_size(nmax_, kSiteBlock)), g(3 * md * kSiteBlock), cb(mc * kSiteBlock, 0.0),
            cs(mv * kSiteBlock);
        std::vector<double> acc(kSiteBlock * ntarget * 3, 0.0);
        double* ga = Ga[thread].data();
        size_t nreal = 0, padded = 0;
        // Over the sites of the block for K primitives k (centre P[k], exponent p[k], threshold t0 of the
        // initialiser), with T to order + 1, nt = count(order), ntd = count(order + 1), K ntd <= ntot:
        //     g[(a md + x) kSiteBlock + s] += tr(X_x dJ_s/dr_s,a)
        //                                   = sum_{k, c} Dk[(k nt + c) md + x] T_{c + e_a}(P_k - r_s),
        //     wk[(k ntd + c) mc + j] += sum_s C_s,j T_c(P_k - r_s), c < ntd (when wk is given).
        auto multipole = [&](size_t K, const std::array<double, 3>* P, const double* p, double t0, int order,
                             const double* Dk, double* wk) {
            const size_t nt = SiteFieldHermite::count(order);
            const size_t ntd = SiteFieldHermite::count(order + 1);
            for_sub_blocks(hermite_, order + 1, K, P, p, t0, rows.data(), padded, work.data(), T.data(),
                           [&](size_t s0, size_t S) {
                               raise_block(K, nt, ntd, md, Dk, hermite_.raise, T.data(), S, &g[s0], kSiteBlock);
                               if (wk)
                                   weigh_block(K * ntd, mc, &cb[s0], kSiteBlock, cs.data() + s0 * mv, T.data(), S, wk);
                           });
        };
        // Site s of target t gets W_st g(D) + q_s g(P_t); an atom (one-centre multipole at it) minus that.
        auto add_sites = [&](int atom) {
            for (size_t s = 0; s < nreal; ++s) {
                double* row = &acc[s * ntarget * 3];
                const double qs = cb[cq * kSiteBlock + s];
                for (size_t t = 0; t < ntarget; ++t)
                    for (int a = 0; a < 3; ++a) {
                        const double gp = g[(a * md + d0 + t) * kSiteBlock + s];
                        const double v =
                            dterm ? cb[t * kSiteBlock + s] * g[a * md * kSiteBlock + s] + qs * gp : qs * gp;
                        row[t * 3 + a] += v;
                        if (atom >= 0) ga[(t * natom + atom) * 3 + a] -= v;
                    }
            }
        };
        auto begin = [&](size_t, size_t first, size_t last) {
            nreal = last - first;
            padded = block_setup(xyz, Cp, order_, first, last, mc, rows.data(), cb.data());
            site_major(cb.data(), mv, cs.data());
        };
        // Site terms from D^k, the primitives of the class in stacks of at most stack_size(n_k + 1); a two-centre pair
        // accumulates w^k_c += C_s T_c(P_k - r_s), c < count(n + 1), for its atoms, a one-centre pair moves with its
        // atom.
        auto pair = [&](size_t n, double t0) {
            const int order = pair_order_[n];
            const size_t nt = SiteFieldHermite::count(order);
            const size_t ntd = SiteFieldHermite::count(order + 1);
            const int atom = centre_atom_[n];
            const size_t cap = stack_size(order + 1, ntot);
            const size_t first = primitive_offset_[n], last = primitive_offset_[n + 1];
            std::fill(g.begin(), g.end(), 0.0);
            for (size_t kk = first; kk < last; kk += cap) {
                const size_t k = kk - first;
                multipole(std::min(cap, last - kk), &centres_[kk], &exponents_[kk], t0, order,
                          &D2[(hermite_offset_[n] + k * nt) * md],
                          atom < 0 ? &wd[(offset[n] + k * ntd) * mc] : nullptr);
            }
            add_sites(atom);
        };
        const double zero = 0.0;
        auto centre = [&](size_t gi, size_t j) {
            const CentreGroup& gr = groups_[gi];
            const size_t nt = SiteFieldHermite::count(gr.order.back());
            std::fill(g.begin(), g.end(), 0.0);
            multipole(1, &gr.A, &zero, 0.0, gr.order[j], &DG[gi][j * nt * md], nullptr);
            add_sites(gr.atom);
        };
        auto end = [&](size_t b, size_t first, size_t last) {
            {
                std::lock_guard<std::mutex> hold(locks[b]);
                for (size_t s = first; s < last; ++s)
                    for (size_t t = 0; t < ntarget; ++t)
                        for (int a = 0; a < 3; ++a)
                            result.sites[t]->add(order_[s], a, acc[((s - first) * ntarget + t) * 3 + a]);
            }
            std::fill(acc.begin(), acc.end(), 0.0);
        };
        walk_units(deal, thread, team, thread * nb / team, begin, pair, centre, end);
    }
}

void SiteField::far_site_derivatives(size_t m, const std::vector<double>& M, const SharedMatrix& C, bool dterm,
                                     SitePotentialDerivatives& result) const {
    if (far_.empty()) return;
    const size_t d0 = dterm ? 1 : 0;
    const size_t ntarget = m - d0;
    const size_t cq = C->ncol() - 1;
    double** Cp = C->pointer();
    // grad_s,a -= <M_N, d_a I(r_s - C_N)> = -<G^a_N, I(r_s - C_N)> over the far items of every block, G^a of
    // order L + 1 from the weighted moments (gradient_moments), far_potential_block of the 3m columns of G^a at
    // order L + 1 per item; work = [rows | G].
    const size_t m3 = 3 * m;
    const size_t nrows = kFarFused ? 0 : kSiteBlock * packed_size(kMaxOrder + 1);
    far_blocks(
        m3, nrows + packed_size(kMaxOrder + 1) * m3,
        [&](int N, int L, size_t count, const double* r, double* work, double* out) {
            double* G = work + nrows;
            gradient_moments(L, &M[moment_offset_[N] * m], m, G);
            far_potential_block(L + 1, r, G, m3, count, work, out);
        },
        [&](size_t first, size_t count, const double* out) {
            for (size_t s = 0; s < count; ++s) {
                const double* cs = Cp[order_[first + s]];
                for (size_t t = 0; t < ntarget; ++t)
                    for (int a = 0; a < 3; ++a) {
                        const double* o = &out[s * m3 + a * m];
                        result.sites[t]->add(order_[first + s], a,
                                             dterm ? cs[t] * o[0] + cs[cq] * o[1 + t] : cs[cq] * o[t]);
                    }
            }
        });
}

void SiteField::contract_derivatives(const std::vector<SharedMatrix>& X, bool dterm, const std::vector<double>& wd,
                                     const std::vector<size_t>& offset, std::vector<std::vector<double>>& Ga) const {
    const size_t md = X.size();
    const size_t d0 = dterm ? 1 : 0;
    const size_t ntarget = md - d0;
    const size_t mc = dterm ? ntarget + 1 : 1;
    const size_t cq = mc - 1;
    const int natom = basis_->molecule()->natom();
    const int max_am = basis_->max_am();
    const size_t npair = ShellPairRange::max_size(*basis_);
    const size_t ncart = (max_am + 1) * (max_am + 2) / 2;
    const int D = nmax_ + 1;
    const auto cca = cca_components(max_am);
#pragma omp parallel num_threads(Process::environment.get_n_threads())
    {
        double* ga = Ga[thread_team().first].data();
        std::vector<double> Xg(md * npair), tmp(ncart * ncart), Xc(ncart * ncart * md), S(6 * ncart * ncart * mc);
        HermiteE E(max_am + 1);
        // S[d][cc][j] = sum_k sum_c G^{cc,k,d}_c w^k_c(C_j); atom of d -= sum_cc (Xc_D[cc] S[d][cc][t] +
        // Xc_Pt[cc] S[d][cc][q]).
#pragma omp for schedule(dynamic)
        for (size_t u = 0; u < leaves_.size(); ++u) {
            const TreeNode& node = nodes_[leaves_[u]];
            for (size_t p = node.first_pair; p < node.last_pair; ++p) {
                const size_t n = tree_pairs_[p];
                const size_t ntd = SiteFieldHermite::count(pair_order_[n] + 1);
                for (size_t r = member_offset_[n]; r < member_offset_[n + 1]; ++r) {
                    const auto [P, Q] = members_[r];
                    const ShellPairRange range(*basis_, P, Q);
                    for (size_t x = 0; x < md; ++x) range.gather(X[x]->pointer(), &Xg[x * npair]);
                    to_cartesian(P, Q, Xg.data(), npair, md, tmp.data(), Xc.data());
                    const auto& s1 = basis_->l2_shell(P);
                    const auto& s2 = basis_->l2_shell(Q);
                    const size_t ncc = static_cast<size_t>(s1.cartesian_size()) * s2.cartesian_size();
                    std::fill(S.begin(), S.begin() + 6 * ncc * mc, 0.0);
                    for (size_t kk = primitive_offset_[n]; kk < primitive_offset_[n + 1]; ++kk) {
                        const double* wk = &wd[(offset[n] + (kk - primitive_offset_[n]) * ntd) * mc];
                        for_each_hermite_derivative(s1, s2, primitives_[kk][0], primitives_[kk][1], centres_[kk], cca,
                                                    hermite_.index, D, E, [&](int cc, int d, int c, double gv) {
                                                        double* sd = &S[(d * ncc + cc) * mc];
                                                        for (size_t j = 0; j < mc; ++j) sd[j] += gv * wk[c * mc + j];
                                                    });
                    }
                    for (int d = 0; d < 6; ++d) {
                        const int atom = d < 3 ? range.cP : range.cQ;
                        for (size_t t = 0; t < ntarget; ++t) {
                            double sum = 0.0;
                            for (size_t cc = 0; cc < ncc; ++cc) {
                                const double* sd = &S[(d * ncc + cc) * mc];
                                sum += dterm ? Xc[cc * md] * sd[t] + Xc[cc * md + 1 + t] * sd[cq]
                                             : Xc[cc * md + t] * sd[cq];
                            }
                            ga[(t * natom + atom) * 3 + d % 3] -= sum;
                        }
                    }
                }
            }
        }
    }
}

SitePotentialDerivatives SiteField::derivatives(const SharedMatrix& D, const std::vector<SharedMatrix>& P,
                                                const SharedVector& q, const SharedMatrix& W) const {
    if (max_derivative_ < 1) throw PSIEXCEPTION("SiteField: derivatives need a SiteField with max_derivative 1.");
    check_site_batch(*basis_, sorted_sites_, P);
    check_site_batch(*basis_, sorted_sites_, {D});
    const size_t ntarget = P.size();
    check_site_weights(sorted_sites_, q, W, ntarget);
    const int natom = basis_->molecule()->natom();
    SitePotentialDerivatives result;
    for (size_t t = 0; t < ntarget; ++t) {
        result.atoms.push_back(std::make_shared<Matrix>("Site potential gradient", natom, 3));
        result.sites.push_back(std::make_shared<Matrix>("Site potential gradient on sites", nsite_, 3));
    }
    if (nsite_ == 0 || ntarget == 0) return result;
    const int nthreads = Process::environment.get_n_threads();
    // Densities X = {D, P_1 .. P_T} and charge sets C = [W_1 .. W_T, q] (caller's site order); with W = 0 the D
    // terms vanish: X = {P_1 .. P_T}, C = [q].
    const double* Wp = W->pointer()[0];
    const bool dterm = std::any_of(Wp, Wp + nsite_ * ntarget, [](double w) { return w != 0.0; });
    std::vector<SharedMatrix> X;
    if (dterm) X.push_back(D);
    X.insert(X.end(), P.begin(), P.end());
    const size_t mc = dterm ? ntarget + 1 : 1;
    auto C = std::make_shared<Matrix>("Site weights", nsite_, mc);
    for (size_t s = 0; s < nsite_; ++s) {
        if (dterm)
            for (size_t t = 0; t < ntarget; ++t) C->set(s, t, W->get(s, t));
        C->set(s, mc - 1, q->get(s));
    }
    // Hermite potentials of order n_k + 1 of the kept two-centre primitive pairs.
    std::vector<size_t> offset;
    const size_t size = walk_offsets(1, true, offset);
    std::vector<double> wd(size * mc, 0.0);
    std::vector<double> D2;
    std::vector<std::vector<double>> DG;
    hermite_densities(X, D2, DG);
    std::vector<std::vector<double>> Ga(nthreads, std::vector<double>(ntarget * natom * 3, 0.0));
    unit_derivatives(X.size(), C, dterm, D2, DG, offset, wd, Ga, result);
    far_site_derivatives(X.size(), far_moments(X.size(), D2), C, dterm, result);
    far_locals(C, wd, offset, 1);
    contract_derivatives(X, dterm, wd, offset, Ga);

    for (int thread = 0; thread < nthreads; ++thread)
        for (size_t t = 0; t < ntarget; ++t) {
            double** ap = result.atoms[t]->pointer();
            for (int A = 0; A < natom; ++A)
                for (int k = 0; k < 3; ++k) ap[A][k] += Ga[thread][(t * natom + A) * 3 + k];
        }
    return result;
}

SiteFieldSelfTest site_field_selftest() {
    SiteFieldSelfTest out{};
    std::mt19937_64 engine(7);
    std::uniform_real_distribution<double> uniform(-1.0, 1.0);
    auto random_point = [&](double radius) {
        std::array<double, 3> v;
        double norm = 0.0;
        do {
            for (int k = 0; k < 3; ++k) v[k] = uniform(engine);
            norm = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        } while (norm > 1.0 || norm < 1e-3);
        for (int k = 0; k < 3; ++k) v[k] *= radius / norm;
        return v;
    };
    const int L = 30;
    constexpr size_t S = kSiteBlock;
    std::vector<Complex> R(packed_size(L));
    std::vector<double> rows(packed_size(L + 1) * S), xyz(3 * S), Mw(packed_size(L)), G(3 * packed_size(L + 1));
    // irregular_rows of order Lr with every site at r; lane 0 is read.
    auto rows_at = [&](int Lr, const std::array<double, 3>& r) {
        for (int a = 0; a < 3; ++a) std::fill(&xyz[a * S], &xyz[(a + 1) * S], r[a]);
        irregular_rows(Lr, &xyz[0], &xyz[S], &xyz[2 * S], rows.data());
    };
    // <X, I(r_s)> = sum_p Xw_p rows[p S + s] of a packed plain table X of order Lr.
    auto pairing_at = [&](int Lr, const std::vector<double>& X, size_t s) {
        weigh_packed(Lr, X.data(), 1, Mw.data());
        double value = 0.0;
        for (int p = 0; p < packed_size(Lr); ++p) value += Mw[p] * rows[p * S + s];
        return value;
    };

    // Addition theorem, S sites b of one block per evaluation.
    for (int batch = 0; batch < 7; ++batch) {
        std::vector<std::array<double, 3>> a(S), b(S);
        for (size_t s = 0; s < S; ++s) {
            a[s] = random_point(0.25 * (0.2 + 0.8 * std::fabs(uniform(engine))));
            b[s] = random_point(1.0);
            for (int k = 0; k < 3; ++k) xyz[k * S + s] = b[s][k];
        }
        irregular_rows(L, &xyz[0], &xyz[S], &xyz[2 * S], rows.data());
        for (size_t s = 0; s < S; ++s) {
            regular_harmonics(L, a[s].data(), R.data());
            std::vector<double> Ma(packed_size(L), 0.0);
            for (int l = 0; l <= L; ++l)
                for (int m = 0; m <= l; ++m) packed_add(Ma.data(), 1, 0, l, m, std::conj(R[full_index(l, m)]));
            const double d = distance(a[s].data(), b[s].data());
            out.addition = std::max(out.addition, std::fabs(pairing_at(L, Ma, s) - 1.0 / d) * d);
        }
    }

    // <M2M(M), W> = <M, L2L(W)>.
    {
        std::vector<double> M(packed_size(L)), W(packed_size(L)), MW(packed_size(L), 0.0), WM(packed_size(L), 0.0);
        for (auto& v : M) v = uniform(engine);
        for (auto& v : W) v = uniform(engine);
        const auto d = random_point(0.7);
        regular_harmonics(L, d.data(), R.data());
        moments_up(L, M.data(), 1, R.data(), MW.data());
        locals_down(L, W.data(), 1, R.data(), WM.data());
        auto pairing = [&](const std::vector<double>& A, const std::vector<double>& B) {
            double sum = 0.0;
            for (int l = 0; l <= L; ++l) {
                sum += A[l * l] * B[l * l];
                for (int m = 1; m <= l; ++m)
                    sum += 2.0 * (A[l * l + 2 * m - 1] * B[l * l + 2 * m - 1] - A[l * l + 2 * m] * B[l * l + 2 * m]);
            }
            return sum;
        };
        double nM = 0.0, nW = 0.0;
        for (int p = 0; p < packed_size(L); ++p) {
            nM += M[p] * M[p];
            nW += W[p] * W[p];
        }
        out.translation = std::fabs(pairing(MW, W) - pairing(M, WM)) / std::sqrt(nM * nW);
    }

    // Hermite point multipoles of orders 0..4 at P near a child centre, P2M, M2M to the parent, evaluated at
    // r against the exact T_tuv(P - r); and the tail bound for n = 0..10. potentials runs on kVec copies of r,
    // T_c(P - r) = T[c kVec].
    const SiteFieldHermite H(10);
    std::vector<double> T(H.tuv.size() * kVec), work(SiteFieldHermite::work_size(10, kVec)), rk(3 * kVec);
    auto potentials_at = [&](int n, const std::array<double, 3>& P, const std::array<double, 3>& r) {
        for (size_t s = 0; s < kVec; ++s) std::copy(r.begin(), r.end(), &rk[3 * s]);
        H.potentials(n, P.data(), 0.0, 0.0, rk.data(), kVec, work.data(), T.data());
    };
    std::vector<Complex> q(11 * 21);
    // Charge 1 at site 0 in one column (lane partials) and in every one of nq columns (nq = 2 kVec: two register
    // tiles on the fused path); potentials of nd = 1, 2, 17 equal columns (17 > kFarChunk: two chunks on the fused path).
    const size_t nq = kFarFused ? 2 * kVec : 2;
    const size_t ndmax = 17;
    std::vector<double> out1(ndmax * S), Mw2(ndmax * packed_size(L)), lanes(packed_size(L) * kVec),
        W2(packed_size(L) * nq), unit(S, 0.0), unit2(S * nq, 0.0), scratch(packed_size(L + 1) * S);
    unit[0] = 1.0;
    std::fill(unit2.begin(), unit2.begin() + nq, 1.0);
    for (int sample = 0; sample < 20; ++sample) {
        const auto child = random_point(0.07);
        const auto offset = random_point(0.05);
        const std::array<double, 3> P = {child[0] + offset[0], child[1] + offset[1], child[2] + offset[2]};
        const auto r = random_point(1.0);
        // Rows of order L + 1: those of order L are their prefix.
        rows_at(L + 1, r);
        const int nmax = 4;
        for (int c = 0; c < SiteFieldHermite::count(nmax); ++c) {
            const int n = H.tuv[c][0] + H.tuv[c][1] + H.tuv[c][2];
            std::vector<double> Dc(SiteFieldHermite::count(n), 0.0);
            Dc[c] = 1.0;
            std::vector<double> Mc(packed_size(L), 0.0), Mp(packed_size(L), 0.0);
            regular_harmonics(L, offset.data(), R.data());
            moments_from_hermite(L, n, H, Dc.data(), 1, R.data(), q.data(), Mc.data());
            regular_harmonics(L, child.data(), R.data());
            moments_up(L, Mc.data(), 1, R.data(), Mp.data());
            const double value = pairing_at(L, Mp, 0);
            // The same value through the far kernels: -far_potential_block of 1, 2 and 17 equal columns, and
            // <Mw, W> with W from far_charge_block for the charge 1 at site 0 (lane partials, and nq columns).
            std::vector<double> values{value};
            for (size_t nd : {size_t(1), size_t(2), ndmax}) {
                for (int p = 0; p < packed_size(L); ++p) std::fill(&Mw2[nd * p], &Mw2[nd * p] + nd, Mw[p]);
                std::fill(out1.begin(), out1.end(), 0.0);
                far_potential_block(L, xyz.data(), Mw2.data(), nd, S, scratch.data(), out1.data());
                for (size_t x = 0; x < nd; ++x) values.push_back(-out1[x]);
            }
            std::fill(lanes.begin(), lanes.end(), 0.0);
            far_charge_block(L, xyz.data(), unit.data(), 1, S, scratch.data(), lanes.data());
            std::fill(W2.begin(), W2.end(), 0.0);
            far_charge_block(L, xyz.data(), unit2.data(), nq, S, scratch.data(), W2.data());
            double charge = 0.0;
            std::vector<double> charges(nq, 0.0);
            for (int p = 0; p < packed_size(L); ++p) {
                for (size_t v = 0; v < kVec; ++v) charge += Mw[p] * lanes[p * kVec + v];
                for (size_t x = 0; x < nq; ++x) charges[x] += Mw[p] * W2[p * nq + x];
            }
            values.push_back(charge);
            values.insert(values.end(), charges.begin(), charges.end());
            potentials_at(n + 1, P, r);
            const double scale = std::tgamma(n + 1.0) * std::pow(std::fabs(T[0]), n + 1);
            for (double e : values) out.multipole = std::max(out.multipole, std::fabs(e - T[c * kVec]) / scale);
            // d/dr_a of the same expansion = <M, d_a I> = <G^a, I> (order L + 1) against d/dr_a T_c(P - r) =
            // -T_{c + e_a}, by the rows and by far_potential_block of the 3 columns of G; Mw holds the weighted Mp.
            gradient_moments(L, Mw.data(), 1, G.data());
            std::fill(out1.begin(), out1.end(), 0.0);
            far_potential_block(L + 1, xyz.data(), G.data(), 3, S, scratch.data(), out1.data());
            for (int a = 0; a < 3; ++a) {
                double g = 0.0;
                for (int p = 0; p < packed_size(L + 1); ++p) g += G[p * 3 + a] * rows[p * S];
                for (double e : {g, -out1[a]})
                    out.gradient = std::max(
                        out.gradient, std::fabs(e + T[H.raise[c][a] * kVec]) / (scale * (n + 1) * std::fabs(T[0])));
            }
        }
    }
    std::vector<double> tail(17);
    for (int n = 0; n <= 10; ++n)
        for (double x : {0.2, 0.45, 0.7})
            for (int Lt : {4, 8, 16})
                for (int sample = 0; sample < 4; ++sample) {
                    const auto a = random_point(x);
                    const auto r = random_point(1.0);
                    potentials_at(n, a, r);
                    regular_harmonics(Lt, a.data(), R.data());
                    rows_at(Lt, r);
                    tail_series(Lt, n, x, tail_log_binomial(Lt, n), tail.data());
                    const double bound = std::tgamma(n + 1.0) * tail[Lt];
                    for (int c = SiteFieldHermite::count(n - 1); c < SiteFieldHermite::count(n); ++c) {
                        std::vector<double> Dc(SiteFieldHermite::count(n), 0.0), M(packed_size(Lt), 0.0);
                        Dc[c] = 1.0;
                        moments_from_hermite(Lt, n, H, Dc.data(), 1, R.data(), q.data(), M.data());
                        out.tail = std::max(out.tail, std::fabs(T[c * kVec] - pairing_at(Lt, M, 0)) / bound);
                    }
                }
    for (int n = 0; n <= 10; ++n) out.t0.push_back(asymptotic_threshold(n, SiteField::kAsymptotic));
    return out;
}

}  // namespace psi
