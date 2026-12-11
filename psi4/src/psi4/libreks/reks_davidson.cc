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

#include "reks_davidson.h"
#include "reks_dress.h"
#include "reks_math.h"
#include "reks_report.h"
#include "reks_report_level.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <map>
#include <random>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace psi {
namespace reks {
namespace si {

namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();
/// Smallest |theta - Lambda_q| a preconditioner denominator may take (Eh).
constexpr double kDenomFloor = 1e-4;
/// A correction whose norm after two Gram-Schmidt passes falls below this fraction of its
/// normalized input lies in the span of the basis and is dropped.
constexpr double kLinDep = 1e-8;
/// Residual record: a root's residual below this fraction of its best so far.
constexpr double kResidualRecord = 0.9;
constexpr unsigned long long kRandomSeed = 20261014ULL;
/// Basis limit per computed root: m_max = min(na, max(40, kSpaceFactor k_t)).
constexpr int kSpaceFactor = 16;
/// P-space size of the preconditioner and start basis: m = min(na, max(8 k_t, kPSpace)).
constexpr int kPSpace = 1000;
/// Fraction of the nonzero cross-block pairs kept in the sparsified pair matrix H_f of the correction operator K'.
constexpr double kSparseFraction = 0.02;
/// GMRES steps of the inner correction solve on K'.
constexpr int kInnerSteps = 2;
/// Inner GMRES stops at ||residual|| <= kInnerRelTol ||r_j||.
constexpr double kInnerRelTol = 1e-2;
/// Minimum columns per thread in the parallel region of orthogonalize_new_rows (each reduction there
/// costs one barrier).
constexpr int kOrthMinCols = 2048;
/// Bins of the |H_ij| histogram: key = IEEE bits of |h| >> 48 (11 exponent and 4 leading mantissa bits).
constexpr int kMagnitudeBins = 1 << 15;

/// Histogram bin of |h|, monotone in |h|.
int magnitude_bin(double h) {
    const double a = std::abs(h);
    std::uint64_t b;
    std::memcpy(&b, &a, sizeof b);
    return static_cast<int>(b >> 48);
}

/// Smallest |h| of bin key + 1: pairs with magnitude_bin(h) > key satisfy |h| >= magnitude_edge(key).
double magnitude_edge(int key) {
    const std::uint64_t b = static_cast<std::uint64_t>(key + 1) << 48;
    double a;
    std::memcpy(&a, &b, sizeof a);
    return a;
}

double gamma_n(double m) { return m * kEps / (1.0 - m * kEps); }

int max_threads() {
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

int thread_num() {
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

double norm2(const double* v, int n) { return std::sqrt(C_DDOT(n, const_cast<double*>(v), 1, const_cast<double*>(v), 1)); }

/// M <- (M + M^T) / 2 for a row-major m x m matrix (the LAPACK eigensolvers read one triangle).
void symmetrize(std::vector<double>& M, int m) {
    for (int a = 0; a < m; ++a)
        for (int b = a + 1; b < m; ++b) {
            const double avg = 0.5 * (M[static_cast<size_t>(a) * m + b] + M[static_cast<size_t>(b) * m + a]);
            M[static_cast<size_t>(a) * m + b] = M[static_cast<size_t>(b) * m + a] = avg;
        }
}

/// The block-rotated canonical basis X' and the operator A = Lambda + X'^T H_x X'.
class LowdinOperator {
   public:
    LowdinOperator(const SIHamiltonian& H, const BlockedMatrix& S, const std::vector<double>& s_evals,
                   const BlockedEigenvectors& s_evecs, const DavidsonSettings& set)
        : H_(H), S_(S) {
        const int n = H.n;
        const int nb = S.n_blocks();
        // shift = min_i H_ii / S_ii: removes the common total-energy level.
        shift_ = std::numeric_limits<double>::infinity();
        for (int i = 0; i < n; ++i) {
            const double s_ii = set.s_identity ? 1.0 : S.at(i, i);
            if (s_ii > 0.0) shift_ = std::min(shift_, H.diag[i] / s_ii);
        }

        // Canonical factor X_c per block: U_c s_c^(-1/2) over s > sigma (lowdin_factor), or I
        // when S == I.
        LowdinFactor L;
        if (!set.s_identity) L = lowdin_factor(s_evals, s_evecs, S.blocks, set.sigma);
        col_off_.assign(nb + 1, 0);
        for (int c = 0; c < nb; ++c)
            col_off_[c + 1] = set.s_identity ? col_off_[c] + S.dim(c) : L.col_off[c + 1];
        na_ = col_off_[nb];
        x_off_.assign(nb + 1, 0);
        for (int c = 0; c < nb; ++c)
            x_off_[c + 1] = x_off_[c] + static_cast<size_t>(S.dim(c)) * (col_off_[c + 1] - col_off_[c]);
        Xp_.assign(x_off_[nb], 0.0);
        lambda_.assign(na_, 0.0);

        // M_c = X_c^T (H_cc - shift S_cc) X_c = Q_c Lambda_c Q_c^T,  X'_c = X_c Q_c.
        // A LAPACK failure is recorded per block and thrown after the parallel region.
        std::vector<EigenStatus> blk_status(nb);
#pragma omp parallel for schedule(dynamic, 1)
        for (int c = 0; c < nb; ++c) {
            const int b = S.dim(c);
            const int p = col_off_[c + 1] - col_off_[c];
            if (p == 0) continue;
            std::vector<double> T(static_cast<size_t>(b) * b);
            const double* const Hc = H.blocks.tile(c);
            const double* const Sc = S.tile(c);
            for (int r = 0; r < b; ++r)
                for (int s = 0; s < b; ++s) {
                    const size_t rs = static_cast<size_t>(r) * b + s;
                    const double s_rs = set.s_identity ? (r == s ? 1.0 : 0.0) : Sc[rs];
                    T[rs] = Hc[rs] - shift_ * s_rs;
                }
            // S == I: X_c = I, so M_c = T and X'_c = Q_c.
            std::vector<double> M;
            double* const Xc = set.s_identity ? nullptr : L.X.data() + L.x_off[c];
            if (set.s_identity) {
                M = std::move(T);
            } else {
                std::vector<double> W(static_cast<size_t>(b) * p);
                M.assign(static_cast<size_t>(p) * p, 0.0);
                C_DGEMM('N', 'N', b, p, b, 1.0, T.data(), b, Xc, p, 0.0, W.data(), p);
                C_DGEMM('T', 'N', p, p, b, 1.0, Xc, p, W.data(), p, 0.0, M.data(), p);
            }
            symmetrize(M, p);
            std::vector<double> lam, Q;
            blk_status[c] = lapack_diagonalize_consume_status(std::move(M), p, lam, Q);
            if (blk_status[c].info != 0) continue;
            if (set.s_identity)
                std::copy_n(Q.data(), static_cast<size_t>(b) * p, Xp_.data() + x_off_[c]);
            else
                C_DGEMM('N', 'N', b, p, p, 1.0, Xc, p, Q.data(), p, 0.0, Xp_.data() + x_off_[c], p);
            for (int q = 0; q < p; ++q) lambda_[col_off_[c] + q] = lam[q];
        }
        for (const EigenStatus& status : blk_status) throw_on_lapack_failure(status);
    }

    int na() const { return na_; }
    double shift() const { return shift_; }
    const std::vector<double>& lambda() const { return lambda_; }

    /// W = X' V^T: config-space rows (n x nv, row stride ld) of the nv Lowdin-space vectors V
    /// (rows of na). Per block c: W[idx_c, :] = X'_c V[:, cols_c]^T (b x nv).
    void expand(int nv, int ld, const double* V, double* W, bool absolute = false) const {
        const int n_thr = max_threads();
        const Parts& P = parts(n_thr, false);
        const int n_parts = static_cast<int>(P.order.size());
        if (scratch_.size() < static_cast<size_t>(n_thr)) scratch_.resize(n_thr);
#pragma omp parallel
        {
            RowBuffer& T = scratch_[thread_num()];
#pragma omp for schedule(dynamic, 1)
            for (int o = 0; o < n_parts; ++o) {
                const int k = P.order[o];
                for (int e = P.off[k]; e < P.off[k + 1]; ++e) expand_piece(P.pieces[e], nv, ld, V, W, T, absolute);
            }
        }
    }

    /// X = C S X': Lowdin coordinates (rows of na) of the nv config-space rows C (rows of n), the
    /// inverse of expand on the span of X' (X'^T S X' = I). Per block c:
    ///   X[:, cols_c] = (C[:, idx_c] S_cc) X'_c.
    /// metric false: X = C X', the Lowdin components of the config-space covectors C (S_cc -> I).
    void coordinates(int nv, const double* C, double* X, bool metric = true) const {
        const int n = H_.n;
        std::fill_n(X, static_cast<size_t>(nv) * na_, 0.0);
#pragma omp parallel for schedule(dynamic, 1)
        for (int c = 0; c < S_.n_blocks(); ++c) {
            const int b = S_.dim(c);
            const int p = col_off_[c + 1] - col_off_[c];
            if (p == 0) continue;
            const std::vector<int>& idx = S_.blocks[c];
            // Cb = C[:, idx_c]; CS = Cb S_cc (metric) or Cb.
            std::vector<double> Cb(static_cast<size_t>(nv) * b), CS;
            for (int v = 0; v < nv; ++v)
                for (int s = 0; s < b; ++s) Cb[static_cast<size_t>(v) * b + s] = C[static_cast<size_t>(v) * n + idx[s]];
            if (metric) {
                CS.resize(Cb.size());
                C_DGEMM('N', 'N', nv, b, b, 1.0, Cb.data(), b, const_cast<double*>(S_.tile(c)), b, 0.0, CS.data(), b);
            }
            std::vector<double> T(static_cast<size_t>(nv) * p);
            C_DGEMM('N', 'N', nv, p, b, 1.0, metric ? CS.data() : Cb.data(), b,
                    const_cast<double*>(Xp_.data() + x_off_[c]), p, 0.0, T.data(), p);
            for (int v = 0; v < nv; ++v)
                std::copy_n(T.data() + static_cast<size_t>(v) * p, p, X + static_cast<size_t>(v) * na_ + col_off_[c]);
        }
    }

    /// Y = A V for the nv vectors V (rows of na), Y the same layout (absolute: |A|-bound
    /// |X'|^T |H_x| |X'| |V| + |Lambda| |V|, V taken as |V|).
    /// Per block c: Y[:, cols_c] = Z[idx_c, :]^T X'_c, Z = H_x W; then Y += V Lambda.
    void apply(int nv, const double* V, double* Y, bool absolute = false) const {
        timer_on("REKS: si_davidson_matvec");
        ++calls_by_width_[nv];
        if (H_.has_pairs()) csr_passes_ += (nv + SIHamiltonian::kChunk - 1) / SIHamiltonian::kChunk;
        apply_pairs(nv, V, Y, absolute, [&](int ld, const double* W, double* Z) {
            H_.multiply(nv, ld, W, Z, work_, S_.block_of.data(), absolute);
        });
        timer_off("REKS: si_davidson_matvec");
    }

    /// Y = K V, K = Lambda + X'^T H_f X', for H_f holding both slots of every pair (SIHamiltonian::gather),
    /// cross-block pairs only; same layout as apply.
    void apply_sparse(const SIHamiltonian& Hf, int nv, const double* V, double* Y) const {
        apply_pairs(nv, V, Y, false, [&](int ld, const double* W, double* Z) { Hf.gather(nv, ld, W, Z); });
    }

    /// Number of apply calls per vector count nv.
    const std::map<int, long long>& calls_by_width() const { return calls_by_width_; }
    /// CSR passes of multiply over all apply calls: sum of ceil(nv / kChunk).
    long long csr_passes() const { return csr_passes_; }

    /// Pair (i, j) with value h enters K: h != 0, block(i) != block(j), both blocks with p > 0 Lowdin columns.
    bool k_pair(int i, int j, double h) const {
        const int c = S_.block_of[i], d = S_.block_of[j];
        return h != 0.0 && c != d && col_off_[c + 1] > col_off_[c] && col_off_[d + 1] > col_off_[d];
    }

    /// Length m of the longest addition chain into one component of the computed A v:
    /// m = (pairs touching one configuration) + (threads) + 2 b_max + 2.
    /// cross_hist (kMagnitudeBins): counts of magnitude_bin(H_ij) over the pairs with k_pair.
    /// The same pass stores the multiply spans of H for the team of this call (SIHamiltonian::span) and
    /// the column-panel offsets (SIHamiltonian::panel_off).
    double chain_length(std::vector<long long>& cross_hist) const {
        const int n = H_.n;
        const int n_thr = max_threads();
        int deg_max = 0;
        cross_hist.assign(kMagnitudeBins, 0);
        if (H_.has_pairs()) {
            // Thread t of the team of n_team sweeps the rows [first[t], first[t+1]) of row_partition:
            //   part[t][i]: its counts over the stored pairs (i, col), deg_max = max_i sum_t part[t][i] (heap
            //   n_thr x n, rows t < n_team zeroed by thread t); hist_t: its histogram, summed after the sweep;
            //   span_t = [min(first[t], col), max(first[t+1], col + 1)) over its slots;
            //   panel_off: allocated once, row i filled by the thread owning i (build_panel_rows).
            studio::UninitVector<int> part(static_cast<size_t>(n_thr) * n);
            std::vector<long long> hist(static_cast<size_t>(n_thr) * kMagnitudeBins, 0);
            std::vector<int> first;
            int n_team = 1;
            const size_t* const row_ptr = H_.row_ptr.data();
            const int* const col = H_.col.data();
            const double* const val = H_.val.data();
#pragma omp parallel num_threads(n_thr)
            {
#pragma omp single
                {
#ifdef _OPENMP
                    n_team = omp_get_num_threads();
#endif
                    first = H_.row_partition(n_team);
                    H_.span.assign(static_cast<size_t>(2) * n_team, 0);
                    H_.allocate_panels();
                }
                const int tid = thread_num();
                int* const d = part.data() + static_cast<size_t>(tid) * n;
                long long* const ht = hist.data() + static_cast<size_t>(tid) * kMagnitudeBins;
                std::fill(d, d + n, 0);
                int lo = first[tid], hi = first[tid + 1];
                for (int i = first[tid]; i < first[tid + 1]; ++i) {
                    d[i] += static_cast<int>(row_ptr[i + 1] - row_ptr[i]);
                    for (size_t e = row_ptr[i]; e < row_ptr[i + 1]; ++e) {
                        const int j = col[e];
                        ++d[j];
                        lo = std::min(lo, j);
                        hi = std::max(hi, j + 1);
                        if (k_pair(i, j, val[e])) ++ht[magnitude_bin(val[e])];
                    }
                    H_.build_panel_rows(i, i + 1);
                }
                H_.span[2 * tid] = lo;
                H_.span[2 * tid + 1] = hi;
#pragma omp barrier
#pragma omp for schedule(static) reduction(max : deg_max)
                for (int i = 0; i < n; ++i) {
                    int deg_i = 0;
                    for (int t = 0; t < n_team; ++t) deg_i += part[static_cast<size_t>(t) * n + i];
                    deg_max = std::max(deg_max, deg_i);
                }
#pragma omp for schedule(static)
                for (int b = 0; b < kMagnitudeBins; ++b)
                    for (int t = 0; t < n_team; ++t) cross_hist[b] += hist[static_cast<size_t>(t) * kMagnitudeBins + b];
            }
            H_.span_thr = n_team;
        }
        int b_max = 0;
        for (int c = 0; c < S_.n_blocks(); ++c) b_max = std::max(b_max, S_.dim(c));
        // The dressing D X is added after the pair sum: its chain adds to the pair chain.
        const double m_dress = H_.dressing ? H_.dressing->chain_length() : 0.0;
        return static_cast<double>(deg_max) + n_thr + 2.0 * b_max + 2.0 + m_dress;
    }

    /// H_f: the pairs of H with k_pair and magnitude_bin(H_ij) > key, both slots of each pair stored (row i
    /// lists all its partners), diag and blocks empty. Row i: the kept pairs stored under row i in slot order,
    /// then the kept pairs stored under other rows j, ascending in j (the parts of row_partition are contiguous
    /// and ascending, so the content does not depend on the thread count).
    SIHamiltonian sparsified(int key) const {
        const int n = H_.n;
        SIHamiltonian Hf;
        Hf.n = n;
        Hf.row_ptr.assign(static_cast<size_t>(n) + 1, 0);
        if (!H_.has_pairs()) return Hf;
        const int n_thr = max_threads();
        const std::vector<int> first = H_.row_partition(n_thr);
        const size_t* const row_ptr = H_.row_ptr.data();
        const int* const col = H_.col.data();
        const double* const val = H_.val.data();
        auto kept = [&](int i, size_t e) { return k_pair(i, col[e], val[e]) && magnitude_bin(val[e]) > key; };
        // own[i]: kept slots stored under row i; tc[t][j]: kept slots (i, j) with i in part t, turned into the
        // offset of part t among the transposed slots of row j; tc[t] zeroed by the thread of part t.
        std::vector<std::uint32_t> own(n, 0);
        studio::UninitVector<std::uint32_t> tc(static_cast<size_t>(n_thr) * n);
#pragma omp parallel for schedule(static, 1) num_threads(n_thr)
        for (int t = 0; t < n_thr; ++t) {
            std::uint32_t* const o = tc.data() + static_cast<size_t>(t) * n;
            std::fill(o, o + n, 0u);
            for (int i = first[t]; i < first[t + 1]; ++i)
                for (size_t e = row_ptr[i]; e < row_ptr[i + 1]; ++e)
                    if (kept(i, e)) {
                        ++own[i];
                        ++o[col[e]];
                    }
        }
        std::vector<size_t> len(n);
#pragma omp parallel for schedule(static)
        for (int j = 0; j < n; ++j) {
            std::uint32_t s = 0;
            for (int t = 0; t < n_thr; ++t) {
                std::uint32_t& c = tc[static_cast<size_t>(t) * n + j];
                const std::uint32_t cnt = c;
                c = s;
                s += cnt;
            }
            len[j] = static_cast<size_t>(own[j]) + s;
        }
        for (int i = 0; i < n; ++i) Hf.row_ptr[i + 1] = Hf.row_ptr[i] + len[i];
        Hf.allocate_pairs();
#pragma omp parallel for schedule(static, 1) num_threads(n_thr)
        for (int t = 0; t < n_thr; ++t) {
            std::uint32_t* const o = tc.data() + static_cast<size_t>(t) * n;
            for (int i = first[t]; i < first[t + 1]; ++i) {
                size_t s_own = Hf.row_ptr[i];
                for (size_t e = row_ptr[i]; e < row_ptr[i + 1]; ++e) {
                    if (!kept(i, e)) continue;
                    const int j = col[e];
                    Hf.col[s_own] = j;
                    Hf.val[s_own++] = val[e];
                    const size_t s = Hf.row_ptr[j] + own[j] + o[j]++;
                    Hf.col[s] = i;
                    Hf.val[s] = val[e];
                }
            }
        }
        return Hf;
    }

    /// A_PP = E_P^T A E_P (m x m row-major, m = |sel|) for the columns sel, ascending, each block's
    /// columns in sel a prefix of its columns, from the pair slots of `pairs` without an apply:
    ///   A_PP = Lambda_P + (Tm + Tm^T) / slots,  Tm = X'_P^T H_x^s X'_P,
    /// H_x^s the slots of `pairs` with block(i) != block(j), both in T = rows of the blocks holding sel columns;
    /// slots = 1 when each pair holds one slot (H), 2 when it holds both (sparsified). Per block c of T, rows i:
    ///   U_c[i, P(d)] = sum_j h_ij X'[j, P(d)],  d = block(j);   Tm[P(c), :] = X'_c[:, P(c)]^T U_c.
    /// t_rows = |T|.
    std::vector<double> sub_matrix(const SIHamiltonian& pairs, int slots, const std::vector<int>& sel,
                                   int& t_rows) const {
        const int m = static_cast<int>(sel.size());
        const int nb = S_.n_blocks();
        // P(c) = sel[p_off[c] .. p_off[c] + p_cnt[c]) = columns col_off_[c] .. col_off_[c] + p_cnt[c].
        std::vector<int> p_cnt(nb, 0), p_off(nb + 1, 0);
        for (int a = 0, c = 0; a < m; ++a) {
            while (sel[a] >= col_off_[c + 1]) ++c;
            if (sel[a] != col_off_[c] + p_cnt[c])
                throw PSIEXCEPTION("reks::si::davidson: P columns of a block are not a prefix of its columns");
            ++p_cnt[c];
        }
        for (int c = 0; c < nb; ++c) p_off[c + 1] = p_off[c] + p_cnt[c];
        t_rows = 0;
        for (int c = 0; c < nb; ++c)
            if (p_cnt[c] > 0) t_rows += S_.dim(c);
        std::vector<double> Tm(static_cast<size_t>(m) * m, 0.0);
        if (pairs.has_pairs()) {
            const size_t* const row_ptr = pairs.row_ptr.data();
            const int* const col = pairs.col.data();
            const double* const val = pairs.val.data();
            const int* const block_of = S_.block_of.data();
            // Row r of U_c (rows of m) for configuration i of block c.
            auto fill_row = [&](int c, int i, double* u) {
                std::fill_n(u, m, 0.0);
                for (size_t e = row_ptr[i]; e < row_ptr[i + 1]; ++e) {
                    const int j = col[e];
                    const int d = block_of[j];
                    const int pd = p_cnt[d];
                    if (d == c || pd == 0) continue;
                    const double h = val[e];
                    const double* const xj = Xp_.data() + x_off_[d] +
                                             static_cast<size_t>(S_.pos_of[j]) * (col_off_[d + 1] - col_off_[d]);
                    double* const ud = u + p_off[d];
                    for (int b = 0; b < pd; ++b) ud[b] += h * xj[b];
                }
            };
            auto block_rows = [&](int c, std::vector<double>& U, bool threaded) {
                const int b = S_.dim(c), p = col_off_[c + 1] - col_off_[c];
                U.resize(static_cast<size_t>(b) * m);
                const std::vector<int>& idx = S_.blocks[c];
#pragma omp parallel for schedule(static) if (threaded)
                for (int r = 0; r < b; ++r) fill_row(c, idx[r], U.data() + static_cast<size_t>(r) * m);
                C_DGEMM('T', 'N', p_cnt[c], m, b, 1.0, const_cast<double*>(Xp_.data() + x_off_[c]), p, U.data(), m,
                        0.0, Tm.data() + static_cast<size_t>(p_off[c]) * m, m);
            };
            // A block with more than its per-thread share of the T rows (b_c n_thr > |T|) runs on the whole
            // team with one shared U_c; the others run one per thread, so the thread-local U_c stay below
            // |T| m / n_thr entries each.
            const int n_thr = max_threads();
            auto shared = [&](int c) { return static_cast<long long>(S_.dim(c)) * n_thr > t_rows; };
            std::vector<double> U;
            for (int c = 0; c < nb; ++c)
                if (p_cnt[c] > 0 && shared(c)) block_rows(c, U, true);
#pragma omp parallel
            {
                std::vector<double> Ul;
#pragma omp for schedule(dynamic, 1)
                for (int c = 0; c < nb; ++c)
                    if (p_cnt[c] > 0 && !shared(c)) block_rows(c, Ul, false);
            }
        }
        const double w = 1.0 / slots;
        std::vector<double> App(static_cast<size_t>(m) * m);
        for (int a = 0; a < m; ++a) {
            for (int b = 0; b < m; ++b)
                App[static_cast<size_t>(a) * m + b] =
                    w * (Tm[static_cast<size_t>(a) * m + b] + Tm[static_cast<size_t>(b) * m + a]);
            App[static_cast<size_t>(a) * m + a] += lambda_[sel[a]];
        }
        return App;
    }

   private:
    using RowBuffer = studio::UninitVector<double>;

    /// Y = Lambda V + X'^T Z, Z = mult(ld, W, Z) the config-space pair product of W = X' V^T (n x nv, row
    /// stride ld); absolute: |Lambda|, |X'| and |V|.
    /// Per block c: Y[:, cols_c] = Z[idx_c, :]^T X'_c, then Y += V Lambda.
    template <class Mult>
    void apply_pairs(int nv, const double* V, double* Y, bool absolute, Mult&& mult) const {
        std::vector<double> Vabs;
        const double* Vin = V;
        if (absolute) {
            Vabs.assign(V, V + static_cast<size_t>(na_) * nv);
            for (double& x : Vabs) x = std::abs(x);
            Vin = Vabs.data();
        }
        if (absolute && Xp_abs_.empty()) {
            Xp_abs_.resize(Xp_.size());
            for (size_t i = 0; i < Xp_.size(); ++i) Xp_abs_[i] = std::abs(Xp_[i]);
        }
        // W and Z: n x nv with row stride ld = nv rounded up to kChunk (every chunk of a row in one
        // cache line); columns < nv written by expand / mult.
        constexpr int kc = SIHamiltonian::kChunk;
        const int ld = (nv + kc - 1) / kc * kc;
        grow_rows(W_, ld, true);
        grow_rows(Z_, ld, false);
        double* const W = W_.data();
        double* const Z = Z_.data();
        timer_on("REKS: si_davidson_expand");
        expand(nv, ld, Vin, W, absolute);
        timer_off("REKS: si_davidson_expand");
        timer_on("REKS: si_davidson_multiply");
        mult(ld, static_cast<const double*>(W), Z);
        timer_off("REKS: si_davidson_multiply");
        timer_on("REKS: si_davidson_project");
        const int n_thr = max_threads();
        const Parts& P = parts(n_thr, true);
        const int n_parts = static_cast<int>(P.order.size());
        // Rows Z[idx_c, :] of each cut block c gathered once into Zs_ (b_c x nv at row0 nv).
        const size_t zs_len = P.cut_rows * nv;
        if (Zs_.size() < zs_len) {
            RowBuffer().swap(Zs_);
            Zs_.resize(zs_len);
        }
        double* const Zs = Zs_.data();
        if (scratch_.size() < static_cast<size_t>(n_thr)) scratch_.resize(n_thr);
#pragma omp parallel
        {
            if (!P.cuts.empty()) {
                for (const Cut& u : P.cuts) {
                    const std::vector<int>& idx = S_.blocks[u.c];
                    const int b = static_cast<int>(idx.size());
                    double* const dst = Zs + u.row0 * nv;
#pragma omp for schedule(static) nowait
                    for (int r = 0; r < b; ++r)
                        std::copy_n(Z + static_cast<size_t>(idx[r]) * ld, nv, dst + static_cast<size_t>(r) * nv);
                }
#pragma omp barrier
            }
            RowBuffer& Zc = scratch_[thread_num()];
#pragma omp for schedule(dynamic, 1)
            for (int o = 0; o < n_parts; ++o) {
                const int k = P.order[o];
                for (int e = P.off[k]; e < P.off[k + 1]; ++e) {
                    const Piece& pc = P.pieces[e];
                    const double* const Zg = pc.cut < 0 ? nullptr : Zs + P.cuts[pc.cut].row0 * nv;
                    project_piece(pc, nv, ld, Z, Zg, Vin, Y, Zc, absolute);
                }
            }
        }
        timer_off("REKS: si_davidson_project");
    }

    /// Grow buf to n rows of ld, content dropped. Rows are first touched by the thread that uses
    /// them in multiply at this width: by_pairs, the rows [first[t], first[t+1]) of
    /// H_.row_partition (reads x_i of W); otherwise the static row schedule of the Y loop (writes
    /// of Z). A narrower later apply uses the leading n ld' elements of the buffer.
    void grow_rows(RowBuffer& buf, int ld, bool by_pairs) const {
        const size_t len = static_cast<size_t>(H_.n) * ld;
        if (buf.size() >= len) return;
        RowBuffer().swap(buf);
        buf.resize(len);
        double* const p = buf.data();
        if (!by_pairs) {
#pragma omp parallel for schedule(static)
            for (int i = 0; i < H_.n; ++i) std::fill_n(p + static_cast<size_t>(i) * ld, ld, 0.0);
            return;
        }
        std::vector<int> first;
#pragma omp parallel
        {
#pragma omp single
            {
                int n_thr = 1;
#ifdef _OPENMP
                n_thr = omp_get_num_threads();
#endif
                first = H_.row_partition(n_thr);
            }
            const int t = thread_num();
            std::fill(p + static_cast<size_t>(first[t]) * ld, p + static_cast<size_t>(first[t + 1]) * ld, 0.0);
        }
    }

    /// Tile c of X' (absolute: of |X'|, built by apply before its first absolute use).
    const double* block_x(int c, bool absolute) const {
        return (absolute ? Xp_abs_.data() : Xp_.data()) + x_off_[c];
    }

    /// Rows (expand) or Lowdin columns (project) [lo, hi) of block c; cut: index into Parts::cuts of a cut
    /// block, -1 for a whole block.
    struct Piece {
        int c, lo, hi, cut;
    };
    /// Cut block c; project gathers its rows Z[idx_c, :] at Zs_[row0 nv ..] (b_c x nv).
    struct Cut {
        int c;
        size_t row0;
    };
    /// Part k = pieces[off[k] .. off[k + 1]); order: the parts by descending cost; cut_rows = sum of b_c
    /// over the cut blocks.
    struct Parts {
        std::vector<Piece> pieces;
        std::vector<int> off, order;
        std::vector<Cut> cuts;
        size_t cut_rows = 0;
    };
    static constexpr int kPartsPerThread = 4;
    /// Minimum rows (expand) or columns (project) of a piece of a cut block. Each piece's DGEMM packs a whole
    /// operand panel (expand: V[:, cols_c], p x nv; project: Z[idx_c, :], b x nv) and reuses it over the
    /// piece's >= kMinCut output rows / columns: >= 2 kMinCut flops per packed element.
    static constexpr int kMinCut = 16;

    /// Work parts of expand (by_cols false) and project (by_cols true) for n_thr threads, built once per
    /// n_thr. Cost of block c: w_c = b_c (p_c + 1); part target t = w / (kPartsPerThread n_thr),
    /// w = sum_c w_c (project: over blocks with p_c > 0). Consecutive whole blocks fill a part up to t (a
    /// part covers consecutive Lowdin columns); a block with w_c n_thr > w is cut into
    /// k = min(ceil(w_c / t), floor(e / kMinCut)) pieces of e = b_c rows (expand) or e = p_c columns
    /// (project), one part each, when k > 1. n_thr = 1 cuts no block.
    const Parts& parts(int n_thr, bool by_cols) const {
        Parts& P = parts_[by_cols];
        if (parts_thr_[by_cols] == n_thr) return P;
        const int nb = S_.n_blocks();
        auto p_of = [&](int c) { return col_off_[c + 1] - col_off_[c]; };
        auto used = [&](int c) { return !by_cols || p_of(c) > 0; };
        double w = 0.0;
        for (int c = 0; c < nb; ++c)
            if (used(c)) w += static_cast<double>(S_.dim(c)) * (p_of(c) + 1);
        const double t = w / (static_cast<double>(kPartsPerThread) * n_thr);
        P = Parts();
        P.off.push_back(0);
        std::vector<double> part_cost;
        double acc = 0.0;
        auto close = [&]() {
            if (static_cast<int>(P.pieces.size()) > P.off.back()) {
                P.off.push_back(static_cast<int>(P.pieces.size()));
                part_cost.push_back(acc);
            }
            acc = 0.0;
        };
        for (int c = 0; c < nb; ++c) {
            if (!used(c)) continue;
            const int b = S_.dim(c), p = p_of(c), e = by_cols ? p : b;
            const double wc = static_cast<double>(b) * (p + 1);
            const int k = wc * n_thr > w ? static_cast<int>(std::min<double>(std::ceil(wc / t), e / kMinCut)) : 1;
            if (k > 1) {
                close();
                const int u = static_cast<int>(P.cuts.size());
                P.cuts.push_back({c, P.cut_rows});
                P.cut_rows += b;
                for (int j = 0; j < k; ++j) {
                    const int lo = static_cast<int>(static_cast<long long>(j) * e / k);
                    const int hi = static_cast<int>(static_cast<long long>(j + 1) * e / k);
                    P.pieces.push_back({c, lo, hi, u});
                    acc = by_cols ? static_cast<double>(b) * (hi - lo + 1) : static_cast<double>(hi - lo) * (p + 1);
                    close();
                }
            } else {
                P.pieces.push_back({c, 0, e, -1});
                acc += wc;
                if (acc >= t) close();
            }
        }
        close();
        P.order.resize(part_cost.size());
        for (size_t k = 0; k < part_cost.size(); ++k) P.order[k] = static_cast<int>(k);
        std::stable_sort(P.order.begin(), P.order.end(), [&](int a, int b) { return part_cost[a] > part_cost[b]; });
        parts_thr_[by_cols] = n_thr;
        return P;
    }

    /// Rows r in [lo, hi) of block c: W[idx_c[r], :] = X'_c[r, :] V[:, cols_c]^T through T ((hi - lo) x nv),
    /// V rows of na, W rows of ld (absolute: |X'|, V given as |V|); zero rows for a block inside the S null
    /// space (p = 0).
    void expand_piece(const Piece& pc, int nv, int ld, const double* V, double* W, RowBuffer& T,
                      bool absolute) const {
        const int c = pc.c, m = pc.hi - pc.lo, p = col_off_[c + 1] - col_off_[c];
        const int* const idx = S_.blocks[c].data() + pc.lo;
        if (p == 0) {
            for (int r = 0; r < m; ++r) std::fill_n(W + static_cast<size_t>(idx[r]) * ld, nv, 0.0);
            return;
        }
        if (T.size() < static_cast<size_t>(m) * nv) T.resize(static_cast<size_t>(m) * nv);
        C_DGEMM('N', 'T', m, nv, p, 1.0, const_cast<double*>(block_x(c, absolute)) + static_cast<size_t>(pc.lo) * p,
                p, const_cast<double*>(V) + col_off_[c], na_, 0.0, T.data(), nv);
        for (int r = 0; r < m; ++r)
            std::copy_n(T.data() + static_cast<size_t>(r) * nv, nv, W + static_cast<size_t>(idx[r]) * ld);
    }

    /// Columns q = col_off_c + [lo, hi) of block c: Y[:, q] = Z[idx_c, :]^T X'_c[:, q] + V[:, q] Lambda_q
    /// (absolute: |X'|, |Lambda|, V given as |V|), Z rows of ld, Y and V rows of na. Zg: the rows Z[idx_c, :]
    /// gathered (b x nv), or nullptr to gather them into Zc.
    void project_piece(const Piece& pc, int nv, int ld, const double* Z, const double* Zg, const double* V, double* Y,
                       RowBuffer& Zc, bool absolute) const {
        const int c = pc.c, b = S_.dim(c), p = col_off_[c + 1] - col_off_[c];
        if (Zg == nullptr) {
            const std::vector<int>& idx = S_.blocks[c];
            if (Zc.size() < static_cast<size_t>(b) * nv) Zc.resize(static_cast<size_t>(b) * nv);
            for (int r = 0; r < b; ++r)
                std::copy_n(Z + static_cast<size_t>(idx[r]) * ld, nv, Zc.data() + static_cast<size_t>(r) * nv);
            Zg = Zc.data();
        }
        const int q0 = col_off_[c] + pc.lo, q1 = col_off_[c] + pc.hi;
        C_DGEMM('T', 'N', nv, q1 - q0, b, 1.0, const_cast<double*>(Zg), nv,
                const_cast<double*>(block_x(c, absolute)) + pc.lo, p, 0.0, Y + q0, na_);
        for (int v = 0; v < nv; ++v)
            for (int q = q0; q < q1; ++q) {
                const size_t vq = static_cast<size_t>(v) * na_ + q;
                Y[vq] += (absolute ? std::abs(lambda_[q]) : lambda_[q]) * V[vq];
            }
    }

    const SIHamiltonian& H_;
    const BlockedMatrix& S_;
    double shift_ = 0.0;
    int na_ = 0;
    std::vector<int> col_off_;
    std::vector<size_t> x_off_;
    std::vector<double> Xp_;
    std::vector<double> lambda_;
    mutable SIHamiltonian::ScatterBuffers work_;      // multiply scatter buffers
    mutable RowBuffer W_, Z_;                         // config-space n x ld of apply
    mutable RowBuffer Zs_;                            // gathered rows of the cut blocks of project
    mutable SIHamiltonian::ScatterBuffers scratch_;   // per-thread T (expand) / Zc (project)
    mutable Parts parts_[2];                          // work parts of expand [0] / project [1]
    mutable int parts_thr_[2] = {0, 0};               // thread count of parts_
    mutable std::vector<double> Xp_abs_;              // |X'|, same layout as Xp_
    mutable std::map<int, long long> calls_by_width_;
    mutable long long csr_passes_ = 0;
};

/// Columns per panel of the in-place collapse (m x kColPanel input and m_keep x kColPanel output sized for L2).
constexpr int kColPanel = 64;

/// Orthonormal basis rows V (m x na) and their images AV under the operator, in buffers of cap rows
/// (rows m..cap free for appended rows), and the Gram matrix G = V AV^T (m x m, row-major),
/// extended over appended rows and carried through collapses.
class Subspace {
   public:
    explicit Subspace(int na) : na_(na), n_panels_((na + kColPanel - 1) / kColPanel) {}
    int m() const { return m_; }
    double* V(int i = 0) { return V_.data() + static_cast<size_t>(i) * na_; }
    double* AV(int i = 0) { return AV_.data() + static_cast<size_t>(i) * na_; }

    /// Buffers of at least cap rows, the m live rows kept. Every row is first touched by the static
    /// column-panel partition of collapse.
    void reserve(int cap) {
        if (cap <= cap_) return;
        Buffer V(static_cast<size_t>(cap) * na_), AV(V.size());
#pragma omp parallel for schedule(static)
        for (int p = 0; p < n_panels_; ++p) {
            const int q0 = p * kColPanel, w = std::min(kColPanel, na_ - q0);
            for (int i = 0; i < cap; ++i) {
                const size_t o = static_cast<size_t>(i) * na_ + q0;
                if (i < m_) {
                    std::copy_n(V_.data() + o, w, V.data() + o);
                    std::copy_n(AV_.data() + o, w, AV.data() + o);
                } else {
                    std::fill_n(V.data() + o, w, 0.0);
                    std::fill_n(AV.data() + o, w, 0.0);
                }
            }
        }
        V_.swap(V);
        AV_.swap(AV);
        cap_ = cap;
    }
    /// The m rows written into V and AV from row 0 replace the basis.
    void set_rows(int m) {
        m_ = m;
        G_.clear();
        g_m_ = 0;
    }
    /// The k rows written at m..m+k join the basis.
    void grow(int k) { m_ += k; }

    /// G = V AV^T: the g_m x g_m block kept; G[:, new] = V AV_new^T (one pass over V), G[new, old]
    /// its transpose (A symmetric).
    const std::vector<double>& gram() {
        const int m = m_, g = g_m_;
        if (g == m) return G_;
        const int k = m - g;
        std::vector<double> G(static_cast<size_t>(m) * m);
        for (int a = 0; a < g; ++a)
            std::copy_n(G_.data() + static_cast<size_t>(a) * g, g, G.data() + static_cast<size_t>(a) * m);
        C_DGEMM('N', 'T', m, k, na_, 1.0, V_.data(), na_, AV(g), na_, 0.0, G.data() + g, m);
        for (int b = g; b < m; ++b)
            for (int a = 0; a < g; ++a) G[static_cast<size_t>(b) * m + a] = G[static_cast<size_t>(a) * m + b];
        G_.swap(G);
        g_m_ = m;
        return G_;
    }

    /// In place, per column panel through an m_keep x w buffer: V <- C V, AV <- C AV (C m_keep x m,
    /// orthonormal rows), V[m_keep + i] <- V[m + i] for i < n_tail (m_keep < m); G <- C G C^T.
    /// Returns max_i ||(C AV)_i||.
    double collapse(const std::vector<double>& C, int m_keep, int n_tail) {
        gram();
        const int m = m_;
        double* const Cp = const_cast<double*>(C.data());
        // Squared row norms of C AV per thread, summed in thread order.
        std::vector<double> part;
        int n_thr = 1;
#pragma omp parallel
        {
#pragma omp single
            {
#ifdef _OPENMP
                n_thr = omp_get_num_threads();
#endif
                part.assign(static_cast<size_t>(n_thr) * m_keep, 0.0);
            }
            int tid = 0;
#ifdef _OPENMP
            tid = omp_get_thread_num();
#endif
            double* const nl = part.data() + static_cast<size_t>(tid) * m_keep;
            std::vector<double> T(static_cast<size_t>(m_keep) * kColPanel);
#pragma omp for schedule(static)
            for (int p = 0; p < n_panels_; ++p) {
                const int q0 = p * kColPanel, w = std::min(kColPanel, na_ - q0);
                C_DGEMM('N', 'N', m_keep, w, m, 1.0, Cp, m, V_.data() + q0, na_, 0.0, T.data(), w);
                for (int i = 0; i < m_keep; ++i)
                    std::copy_n(T.data() + static_cast<size_t>(i) * w, w, V(i) + q0);
                for (int i = 0; i < n_tail; ++i) std::copy_n(V(m + i) + q0, w, V(m_keep + i) + q0);
                C_DGEMM('N', 'N', m_keep, w, m, 1.0, Cp, m, AV_.data() + q0, na_, 0.0, T.data(), w);
                for (int i = 0; i < m_keep; ++i) {
                    const double* const t = T.data() + static_cast<size_t>(i) * w;
                    std::copy_n(t, w, AV(i) + q0);
                    for (int v = 0; v < w; ++v) nl[i] += t[v] * t[v];
                }
            }
        }
        std::vector<double> norms(m_keep, 0.0);
        for (int t = 0; t < n_thr; ++t)
            for (int i = 0; i < m_keep; ++i) norms[i] += part[static_cast<size_t>(t) * m_keep + i];
        std::vector<double> CG(static_cast<size_t>(m_keep) * m), G(static_cast<size_t>(m_keep) * m_keep);
        C_DGEMM('N', 'N', m_keep, m, m, 1.0, Cp, m, G_.data(), m, 0.0, CG.data(), m);
        C_DGEMM('N', 'T', m_keep, m_keep, m, 1.0, CG.data(), m, Cp, m, 0.0, G.data(), m_keep);
        G_.swap(G);
        m_ = g_m_ = m_keep;
        return std::sqrt(*std::max_element(norms.begin(), norms.end()));
    }

   private:
    using Buffer = studio::UninitVector<double>;
    int na_;
    int n_panels_;
    int m_ = 0, cap_ = 0;
    Buffer V_, AV_;
    std::vector<double> G_;
    int g_m_ = 0;  // rows and columns of G_ computed
};

/// t <- t - V^T (V t), twice, against the m rows of V; returns ||t|| afterwards. coef (m entries,
/// optional) accumulates the projections onto V: t_out = t_in - V^T coef.
double orthogonalize(double* t, const double* V, int m, int na, double* coef = nullptr) {
    std::vector<double> c(static_cast<size_t>(m) + 1);
    for (int pass = 0; pass < 2 && m > 0; ++pass) {
        C_DGEMV('N', m, na, 1.0, const_cast<double*>(V), na, t, 1, 0.0, c.data(), 1);
        C_DGEMV('T', m, na, -1.0, const_cast<double*>(V), na, c.data(), 1, 1.0, t, 1);
        if (coef)
            for (int i = 0; i < m; ++i) coef[i] += c[i];
    }
    return norm2(t, na);
}

/// Block CGS2 of the nt unit rows T = rows m..m+nt of the buffer V against its first m rows and
/// among themselves; the kept rows move to rows m..m+kept. Returns kept.
///   T <- T - (T V^T) V twice (DGEMM);  s_j = ||t_j||.
///   Panels P of p = round(sqrt(nt)) rows in order (traffic 2 nt na (nt/p + p)):
///     P <- P - (P K^T) K twice, K the new rows kept from earlier panels (DGEMM);
///     t_j <- orthogonalize(t_j, rows of P kept before j); ||t_j|| < kLinDep: dropped, else
///     t_j / ||t_j|| kept;
///     a kept row with ||t_j|| < s_j / sqrt(2) (Daniel, J. W.; Gragg, W. B.; Kaufman, L.; Stewart, G. W.
///     Math. Comp. 1976, 30, 772): the kept rows of P get P <- P - (P B^T) B, B = [V; K]
///     (rows 0..m+|K|), and are renormalized.
/// Everything after the first two products runs in one parallel region of n_thr = min(threads,
/// max(1, na / kOrthMinCols)) threads: thread t owns the columns [na t / n_thr, na (t + 1) / n_thr) of
/// every row and calls BLAS on them; an inner product is the sum of the per-thread partial products in
/// thread order, one barrier per reduction. Requires na > 0 (every slice holds >= 1 column).
int orthogonalize_new_rows(double* V, int m, int nt, int na) {
    if (nt == 0) return 0;
    timer_on("REKS: si_davidson_orth");
    double* const T = V + static_cast<size_t>(m) * na;
    auto row = [&](int j) { return T + static_cast<size_t>(j) * na; };
    if (m > 0) {
        std::vector<double> C(static_cast<size_t>(nt) * m);
        for (int pass = 0; pass < 2; ++pass) {
            C_DGEMM('N', 'T', nt, m, na, 1.0, T, na, V, na, 0.0, C.data(), m);
            C_DGEMM('N', 'N', nt, na, m, -1.0, C.data(), m, V, na, 1.0, T, na);
        }
    }
    const int p = std::max(1, static_cast<int>(std::lround(std::sqrt(static_cast<double>(nt)))));
    // Partial products: two alternating buffers of n_thr rows of len_max (a row per thread).
    const size_t len_max = (std::max<size_t>(nt, static_cast<size_t>(p) * (m + nt)) + 7) / 8 * 8;
    studio::UninitVector<double> part;
    int n_thr = 1, kept_out = 0;
#pragma omp parallel num_threads(std::max(1, std::min(max_threads(), na / kOrthMinCols)))
    {
#pragma omp single
        {
#ifdef _OPENMP
            n_thr = omp_get_num_threads();
#endif
            part.resize(2 * static_cast<size_t>(n_thr) * len_max);
        }
        const int t = thread_num();
        const int q0 = static_cast<int>(static_cast<long long>(na) * t / n_thr);
        const int w = static_cast<int>(static_cast<long long>(na) * (t + 1) / n_thr) - q0;
        std::vector<double> c(len_max);
        int buf = 0;
        // c[0, len) = sum over threads of the partials fill(P) writes from the own columns to P[0, len).
        // A buffer is written again two reductions later, after the barrier of the next one.
        auto reduce = [&](size_t len, auto&& fill) {
            fill(part.data() + (static_cast<size_t>(buf) * n_thr + t) * len_max);
#pragma omp barrier
            const double* const P = part.data() + static_cast<size_t>(buf) * n_thr * len_max;
            for (size_t i = 0; i < len; ++i) {
                double s = P[i];
                for (int u = 1; u < n_thr; ++u) s += P[static_cast<size_t>(u) * len_max + i];
                c[i] = s;
            }
            buf ^= 1;
        };
        // R <- R - (R B^T) B for the r rows R against the b rows B.
        auto project = [&](double* R, int r, const double* B, int b) {
            if (r == 0 || b == 0) return;
            double* const Bq = const_cast<double*>(B) + q0;
            reduce(static_cast<size_t>(r) * b,
                   [&](double* P) { C_DGEMM('N', 'T', r, b, w, 1.0, R + q0, na, Bq, na, 0.0, P, b); });
            C_DGEMM('N', 'N', r, w, b, -1.0, c.data(), b, Bq, na, 1.0, R + q0, na);
        };
        // c[0, r) = ||rows j0..j0+r||^2.
        auto squared_norms = [&](int j0, int r) {
            reduce(static_cast<size_t>(r), [&](double* P) {
                for (int j = 0; j < r; ++j) P[j] = C_DDOT(w, row(j0 + j) + q0, 1, row(j0 + j) + q0, 1);
            });
        };
        squared_norms(0, nt);
        std::vector<double> s(nt);
        for (int j = 0; j < nt; ++j) s[j] = std::sqrt(c[j]);
        int kept = 0;
        for (int j0 = 0; j0 < nt; j0 += p) {
            const int j1 = std::min(nt, j0 + p);
            project(row(j0), j1 - j0, T, kept);
            project(row(j0), j1 - j0, T, kept);
            const int k0 = kept;
            bool reorth = false;
            for (int j = j0; j < j1; ++j) {
                double* const tq = row(j) + q0;
                // t <- t - K^T (K t) twice against the rows K kept from this panel.
                const int b = kept - k0;
                double* const Kq = row(k0) + q0;
                for (int pass = 0; pass < 2 && b > 0; ++pass) {
                    reduce(static_cast<size_t>(b),
                           [&](double* P) { C_DGEMV('N', b, w, 1.0, Kq, na, tq, 1, 0.0, P, 1); });
                    C_DGEMV('T', b, w, -1.0, Kq, na, c.data(), 1, 1.0, tq, 1);
                }
                squared_norms(j, 1);
                const double r = std::sqrt(c[0]);
                if (r < kLinDep) continue;
                if (r < s[j] / std::sqrt(2.0)) reorth = true;
                C_DSCAL(w, 1.0 / r, tq, 1);
                if (kept != j) std::copy_n(tq, w, row(kept) + q0);
                ++kept;
            }
            if (reorth) {
                project(row(k0), kept - k0, V, m + k0);
                squared_norms(k0, kept - k0);
                for (int j = k0; j < kept; ++j) C_DSCAL(w, 1.0 / std::sqrt(c[j - k0]), row(j) + q0, 1);
            }
        }
        if (t == 0) kept_out = kept;
    }
    timer_off("REKS: si_davidson_orth");
    return kept_out;
}

/// Orthonormal rows Q from the n rows of length len in `rows`, in order: the first n_orth rows,
/// orthonormal, as they are (T_j = e_j); then b_j / ||b_j||, CGS2 against the rows kept so far, rows
/// with ||t|| < kLinDep after it dropped. T (optional): coefficient rows with Q = T B,
/// T_j = (e_j / ||b_j|| - T^T c) / ||t||, c the projections of orthogonalize. Returns the number of
/// rows of Q.
int orthonormal_rows(const std::vector<double>& rows, int n, int len, std::vector<double>& Q,
                     std::vector<double>* T, int n_orth = 0) {
    Q.assign(rows.begin(), rows.begin() + static_cast<size_t>(n_orth) * len);
    if (T) {
        T->assign(static_cast<size_t>(n_orth) * n, 0.0);
        for (int j = 0; j < n_orth; ++j) (*T)[static_cast<size_t>(j) * n + j] = 1.0;
    }
    int m = n_orth;
    std::vector<double> t(len), tc(T ? n : 0), coef(T ? n : 0);
    for (int j = n_orth; j < n; ++j) {
        std::copy_n(rows.data() + static_cast<size_t>(j) * len, len, t.data());
        const double nt = norm2(t.data(), len);
        if (nt == 0.0) continue;
        for (double& x : t) x /= nt;
        if (T) std::fill(coef.begin(), coef.end(), 0.0);
        const double r = orthogonalize(t.data(), Q.data(), m, len, T ? coef.data() : nullptr);
        if (r < kLinDep) continue;
        for (double& x : t) x /= r;
        Q.insert(Q.end(), t.begin(), t.end());
        if (T) {
            std::fill(tc.begin(), tc.end(), 0.0);
            tc[j] = 1.0 / nt;
            if (m > 0) C_DGEMV('T', m, n, -1.0, T->data(), n, coef.data(), 1, 1.0, tc.data(), 1);
            for (double& x : tc) x /= r;
            T->insert(T->end(), tc.begin(), tc.end());
        }
        ++m;
    }
    return m;
}

}  // namespace

int cluster_cut(const double* ev, int len, int n0, int cap, int lo, double tol) {
    auto in_cluster = [&](int l) { return l < len && ev[l] - ev[l - 1] <= tol; };
    int n = n0;
    while (in_cluster(n) && n < cap) ++n;
    while (n > lo && in_cluster(n)) --n;
    return n;
}

namespace {

/// ||B B^T - I||_F for the r x c row-major rows B, from the upper triangle of B B^T:
/// sum_a (G_aa - 1)^2 + 2 sum_{a<b} G_ab^2.
double orth_defect(const double* B, int r, int c) {
    if (r == 0) return 0.0;
    std::vector<double> G(static_cast<size_t>(r) * r);
    C_DSYRK('U', 'N', r, c, 1.0, const_cast<double*>(B), c, 0.0, G.data(), r);
    double s = 0.0;
    for (int a = 0; a < r; ++a) {
        const double d = G[static_cast<size_t>(a) * r + a] - 1.0;
        s += d * d;
        for (int b = a + 1; b < r; ++b) s += 2.0 * G[static_cast<size_t>(a) * r + b] * G[static_cast<size_t>(a) * r + b];
    }
    return std::sqrt(s);
}

/// Rows buffer that fit grows to at least len entries (content dropped on growth).
using WorkRows = studio::UninitVector<double>;
void fit(WorkRows& b, size_t len) {
    if (b.size() >= len) return;
    WorkRows().swap(b);
    b.resize(len);
}

/// P space of a preconditioner: cols = the mp = min(na, max(8 k, p)) columns of lowest
/// (Lambda_q, q), ascending; A_PP = E_P^T A E_P (LowdinOperator::sub_matrix) = vecs diag(ev) vecs^T
/// (vecs mp x mp row-major, column l the eigenvector of ev[l]); Q = the other columns; p = kPSpace.
struct PSpace {
    std::vector<int> cols;
    std::vector<double> ev, vecs;
    std::vector<double> a_pp;  ///< A_PP (mp x mp)
    int t_rows = 0;            ///< configurations of the blocks holding P columns (rows read by sub_matrix)
};

PSpace build_p_space(const LowdinOperator& A, const SIHamiltonian& H, int k) {
    PSpace ps;
    const int na = A.na();
    const std::vector<double>& lambda = A.lambda();
    std::vector<int>& sel = ps.cols;
    sel.resize(na);
    for (int q = 0; q < na; ++q) sel[q] = q;
    const int mp = std::min(na, std::max(8 * k, kPSpace));
    std::partial_sort(sel.begin(), sel.begin() + mp, sel.end(),
                      [&](int a, int b) { return lambda[a] < lambda[b] || (lambda[a] == lambda[b] && a < b); });
    sel.resize(mp);
    std::sort(sel.begin(), sel.end());
    timer_on("REKS: si_davidson_psub");
    ps.a_pp = A.sub_matrix(H, 1, sel, ps.t_rows);
    timer_off("REKS: si_davidson_psub");
    timer_on("REKS: si_davidson_peig");
    lapack_diagonalize_consume(std::vector<double>(ps.a_pp), mp, ps.ev, ps.vecs);
    timer_off("REKS: si_davidson_peig");
    return ps;
}

/// o[u] = D_u in[u] for nb rows of na, D_u = diag(f(u, Lambda_q)) on Q and vecs diag(f(u, ev_l)) vecs^T on
/// P (one DGEMM pair over the nb rows); bp, cp work buffers.
template <class F>
void scale_p_space(const PSpace& ps, const std::vector<double>& lambda, int nb, const double* const* in,
                   double* const* o, F&& f, WorkRows& bp, WorkRows& cp) {
    const int na = static_cast<int>(lambda.size());
#pragma omp parallel for schedule(static)
    for (int u = 0; u < nb; ++u)
        for (int q = 0; q < na; ++q) o[u][q] = f(u, lambda[q]) * in[u][q];
    const int mp = static_cast<int>(ps.cols.size());
    if (mp == 0 || nb == 0) return;
    fit(bp, static_cast<size_t>(mp) * nb);
    fit(cp, static_cast<size_t>(mp) * nb);
    double* const BP = bp.data();
    double* const CP = cp.data();
#pragma omp parallel for schedule(static)
    for (int a = 0; a < mp; ++a)
        for (int u = 0; u < nb; ++u) BP[static_cast<size_t>(a) * nb + u] = in[u][ps.cols[a]];
    double* const Y = const_cast<double*>(ps.vecs.data());
    C_DGEMM('T', 'N', mp, nb, mp, 1.0, Y, mp, BP, nb, 0.0, CP, nb);
#pragma omp parallel for schedule(static)
    for (int l = 0; l < mp; ++l)
        for (int u = 0; u < nb; ++u) CP[static_cast<size_t>(l) * nb + u] *= f(u, ps.ev[l]);
    C_DGEMM('N', 'N', mp, nb, mp, 1.0, Y, mp, CP, nb, 0.0, BP, nb);
#pragma omp parallel for schedule(static)
    for (int u = 0; u < nb; ++u)
        for (int a = 0; a < mp; ++a) o[u][ps.cols[a]] = BP[static_cast<size_t>(a) * nb + u];
}

}  // namespace

// Block Davidson-Liu for the lowest k_t roots of A x = theta x, A = Lambda + X'^T H_x X'
// (Davidson, E. R. J. Comput. Phys. 1975, 17, 87; Liu, B. In Numerical Algorithms in Chemistry:
// Algebraic Methods; Moler, C., Shavitt, I., Eds.; LBL-8158; Lawrence Berkeley Laboratory, 1978; p 49).
// P space: the mp = min(na, max(8 k_t, kPSpace)) columns of lowest (Lambda_q, q), ascending;
//   A_PP = E_P^T A E_P from the stored pairs (LowdinOperator::sub_matrix) = Z diag(ev) Z^T.
// Start basis: [Z_0 embedded on P (m0 columns); u], orthogonalized (orthogonalize_new_rows),
//   AV by one apply; m0 = k_t raised through a degen_tol cluster of ev while m0 < min(m_max - 1, mp),
//   then lowered below it, not below k_t; u the random vector on the window columns,
//   u_q = rand_q / g(ev_0 - Lambda_q). A grown k_t with m < k_t appends columns [0, k_t) of Z orthogonalized against V.
// Per iteration, with orthonormal basis V and A V stored:
//   G = V^T A V = Y theta Y^T,  x_j = V y_j,  r_j = A x_j - theta_j x_j
//   P-space preconditioner M_j = g(theta_j - A_PP (+) Lambda_QQ)^-1, g(d) = d with |d| raised to kDenomFloor:
//     M_j = Z diag(1/g(theta_j - ev_l)) Z^T on P (one DGEMM pair over the rows of all roots),
//     diag(1/g(theta_j - Lambda_q)) on Q;
//   projected preconditioner (skew) z = M_j v - M_j x (x^T M_j v)/(x^T M_j x), or z = (I - x x^T) M_j v
//   when |x^T M_j x| < 1e-12 ||M_j x||;
//   correction: inner Jacobi-Davidson solve (Sleijpen, G. L. G.; Van der Vorst, H. A. SIAM J. Matrix Anal.
//   Appl. 1996, 17, 401) on the sparsified operator K' = Lambda + X'^T H_f X' (+ A_PP - K_PP on P),
//   H_f = the cross-block pairs above the |H_ij| bin that keeps at most kSparseFraction of them:
//     (I - x x^T)(theta_j - K')(I - x x^T) t = r_j,  x^T t = 0,
//   kInnerSteps of right-preconditioned GMRES from t = 0 (Saad, Y.; Schultz, M. H. SIAM J. Sci. Stat.
//   Comput. 1986, 7, 856), preconditioner the projected M_j; without kept pairs t = projected M_j r_j,
//   the Olsen correction (Olsen, J. et al. Chem. Phys. Lett. 1990, 169, 463).
//   K' only builds corrections: theta, residuals and verification use A.
//   The corrections, written into the free rows of V, are block-orthogonalized against V and among
//   themselves (orthogonalize_new_rows) and appended with A t in the same rows of AV.
// Space overflow (m + n_new > m_max = min(na, max(40, kSpaceFactor k_t))): GD+k collapse in
// coefficient space (Stathopoulos, A.; Saad, Y.; Wu, K. SIAM J. Sci. Comput. 1998, 19, 227;
// Stathopoulos, A. SIAM J. Sci. Comput. 2007, 29, 481):
//   keep rows in R^m, in order [y_l (l < n_keep), y_prev of the unconverged roots, c_rand],
//   n_keep = m_min = max(k_t, 2 m_max / 5) (Stathopoulos, A.; McCombs, J. R. ACM Trans. Math. Softw.
//   2010, 37, 21), raised through a degen_tol cluster of G's eigenvalues while the rows fit with
//   y_prev, then lowered below it, not below k;
//   C (m_keep x m, orthonormal rows) = the Ritz rows y_l as they are, y_prev and c_rand by CGS2 against
//   the rows before them;  V <- C V,  AV <- C AV,  G <- C G C^T,  y <- C y,
//   c_rand <- C c_rand; the pending corrections stay orthogonal to C V.
//   y_prev: Ritz coefficients of the previous iteration, c_rand: coefficients of the random start
//   vector u = V^T c_rand; both zero-padded on append.
//   Drift of AV from A V after n_c collapses without an explicit rebuild:
//     drift = sqrt(n_c) max(||C C^T - I||_F, ||V V^T - I||_F, gamma_m) max_i ||(AV)_i||;
//   the loop test is ||r_j|| <= max(tol, drift) for every root.
// Restart after a failed verification: V = T B, AV = T (A B) from the verified Ritz vectors
//   (restart_from_ritz); n_c = 0.
// Ritz order: a root whose theta moves by more than the gap to its nearest neighbour outside
//   degen_tol drops its residual record and y_prev.
// Termination: explicit A x_j gives ||r_j||; rounding floor
//   phi_j = gamma_m (|| |A| |x_j| ||_2 + |theta_j|) + gamma_k ||G||,  gamma_n = n eps/(1 - n eps),
//   m = chain_length(), k = dim V (Higham, Accuracy and Stability of Numerical Algorithms,
//   2nd ed., SIAM, 2002, Ch. 3); a root passes at ||r_j|| <= max(tol, phi_j).
// Growth: if in a verified set the chain theta_j - theta_{j-1} <= degen_tol from root n_vec - 1
//   reaches root k_t - 1, k_t += margin (at most na) and the iteration continues.
// Records: sum of theta lowered by more than sum phi, or a residual below kResidualRecord of
// its best. Two collapse cycles (or a step with no new direction) without a record trigger the
// verification; failing it twice without a record in between throws. A failed verification
// of the loop test restarts; it throws when a restart already followed the previous failure
// without a record.
// Whole space (m_max = na): V = all columns, G = A, every root is computed.
DavidsonResult davidson(const SIHamiltonian& H, const BlockedMatrix& S,
                        const std::vector<double>& s_evals, const BlockedEigenvectors& s_evecs,
                        const DavidsonSettings& set) {
    timer_on("REKS: si_davidson");
    const auto start = std::chrono::steady_clock::now();
    DavidsonResult out;
    const LowdinOperator A(H, S, s_evals, s_evecs, set);
    const int na = A.na();
    const int n = H.n;
    if (na == 0 || set.n_vec <= 0) {
        timer_off("REKS: si_davidson");
        return out;
    }
    const std::vector<double>& lambda = A.lambda();
    const double lambda_min = *std::min_element(lambda.begin(), lambda.end());
    // Window: columns with Lambda_q - min Lambda <= SI_GHOST_WINDOW, the support of the random
    // start vector (ghost columns have Lambda ~ coupling / s).
    std::vector<int> window;
    for (int q = 0; q < na; ++q)
        if (lambda[q] - lambda_min <= constants::SI_GHOST_WINDOW) window.push_back(q);
    std::vector<long long> cross_hist;
    const double gamma_op = gamma_n(A.chain_length(cross_hist));

    const int n_vec = std::min(set.n_vec, na);
    const int margin = std::max(4, (n_vec + 3) / 4);
    auto max_space = [&](int k) { return std::min(na, std::max(40, kSpaceFactor * k)); };
    int k_t = std::min(na, n_vec + margin);
    int m_max = max_space(k_t);
    if (m_max == na) k_t = na;
    // Ritz vectors kept by a collapse: m_min = max(k_t, 2 m_max / 5).
    auto min_space = [&]() { return std::max(k_t, 2 * m_max / 5); };

    // Basis rows: m_max plus room for one block of corrections; the whole space builds none.
    auto capacity = [&]() { return m_max == na ? na : m_max + k_t; };
    Subspace sp(na);
    sp.reserve(capacity());
    // Coefficients in V of the random start vector (empty: none), kept through collapses until convergence.
    std::vector<double> c_rand;
    // out_rows = A rows for k vectors (rows of na).
    auto apply_rows = [&](const double* rows, int k, double* out_rows) {
        A.apply(k, rows, out_rows);
        out.matvecs += k;
    };
    auto guarded = [](double d) { return std::abs(d) < kDenomFloor ? (d < 0.0 ? -kDenomFloor : kDenomFloor) : d; };

    // Whole space: V = I (orthonormal as it stands), AV = A.
    auto set_full_space = [&]() {
        sp.reserve(na);
        std::fill_n(sp.V(), static_cast<size_t>(na) * na, 0.0);
        for (int q = 0; q < na; ++q) sp.V(q)[q] = 1.0;
        apply_rows(sp.V(), na, sp.AV());
        sp.set_rows(na);
        c_rand.clear();
    };
    // P space of the preconditioner and the start basis (PSpace; A_PP kept until the correction operator
    // is built).
    PSpace ps;
    std::vector<int>& p_cols = ps.cols;
    std::vector<double>& p_ev = ps.ev;
    std::vector<double>& p_vecs = ps.vecs;
    std::vector<double>& a_pp = ps.a_pp;
    // v = column l of p_vecs embedded on the P columns (zero elsewhere).
    auto embed_p = [&](int l, double* v) {
        const int mp = static_cast<int>(p_cols.size());
        std::fill_n(v, na, 0.0);
        for (int a = 0; a < mp; ++a) v[p_cols[a]] = p_vecs[static_cast<size_t>(a) * mp + l];
    };
    if (m_max == na) {
        set_full_space();
    } else {
        ps = build_p_space(A, H, k_t);
        const int mp = static_cast<int>(p_cols.size());
        // Start basis [guess rows; Z_0 on P; u]; c_rand = V u. At most k_t guess rows, so the m0 + k_t + 1
        // rows fit the capacity m_max + k_t.
        const int n_guess = std::min(k_t, static_cast<int>(set.guess.size() / static_cast<size_t>(n)));
        if (n_guess > 0) {
            A.coordinates(n_guess, set.guess.data(), sp.V(0));
            for (int j = 0; j < n_guess; ++j) {
                const double nx = norm2(sp.V(j), na);
                if (nx > 0.0) C_DSCAL(na, 1.0 / nx, sp.V(j), 1);
            }
        }
        const int m0 = cluster_cut(p_ev.data(), mp, k_t, std::min(m_max - 1, mp), k_t, set.degen_tol);
        for (int j = 0; j < m0; ++j) embed_p(j, sp.V(n_guess + j));
        std::mt19937_64 gen(kRandomSeed);
        std::uniform_real_distribution<double> uni(-1.0, 1.0);
        std::vector<double> u(na, 0.0);
        for (int q : window) u[q] = uni(gen) / guarded(p_ev[0] - lambda[q]);
        const double nu = norm2(u.data(), na);
        // V0 = [guess; Z_0] orthonormalized (dependent rows dropped), then u against V0.
        const int head = orthogonalize_new_rows(sp.V(), 0, n_guess + m0, na);
        int kept = head;
        if (nu > 0.0) {
            for (int q = 0; q < na; ++q) sp.V(head)[q] = u[q] / nu;
            kept += orthogonalize_new_rows(sp.V(), head, 1, na);
        }
        apply_rows(sp.V(), kept, sp.AV());
        sp.set_rows(kept);
        if (kept > head) {  // otherwise u lies in the span of V0
            c_rand.resize(kept);
            C_DGEMV('N', kept, na, 1.0, sp.V(), na, u.data(), 1, 0.0, c_rand.data(), 1);
        }
    }

    // Yr: Ritz coefficients y_j in the current V (k x m rows); Yprev: y_prev of the roots
    // prev_unconv (rows of length m).
    // Yall: eigenvectors of G of the last Ritz step (m x m, row l for G_evals[l]).
    std::vector<double> theta(k_t), Xr, AXr, Yr, Yprev, theta_prev, Yall;
    std::vector<int> prev_unconv;
    std::vector<double> best_res(k_t, std::numeric_limits<double>::infinity());
    double best_sum = std::numeric_limits<double>::infinity();
    int cycles_without_record = 0;
    bool armed = false, record = false;
    bool restarted = false;  // a restart since the last record
    std::vector<double> res(k_t), phi(k_t, 0.0);
    int n_since_rebuild = 0;  // collapses since V / AV were built from explicit products
    double drift = 0.0;
    std::vector<double> ver_AB;  // A x_1..x_k of the last verification (+ A u on restart)

    // Correction operator K' = Lambda + X'^T H_f X' + E_P D E_P^T, D = A_PP - K_PP (mp x mp), K_PP = E_P^T K E_P
    // without D; H_f = the k_pair pairs with magnitude_bin > k_key, both slots per pair. Built at the
    // first correction; m_in = kInnerSteps when H_f keeps a pair, else 1 (correction without inner solve).
    SIHamiltonian Hf;
    std::vector<double> d_pp;
    // Work rows of the corrections, reused across iterations.
    // ver_abs: |A| |x_1..x_k| of the last verification.
    WorkRows w_r, w_mx, w_q, w_z, w_kz, kp_vp, kp_dp, pc_bp, pc_cp, ver_abs;
    bool k_built = false;
    int m_in = 1;
    long long k_calls = 0, k_vectors = 0, k_kept = 0, k_cross = 0;
    int k_key = kMagnitudeBins - 1;
    // k_key: bins from the top, the first whose cumulative count exceeds kSparseFraction of the k_pair
    // pairs; the kept pairs (bins above it) are at most that fraction.
    auto build_k = [&]() {
        timer_on("REKS: si_davidson_kbuild");
        k_built = true;
        for (long long c : cross_hist) k_cross += c;
        long long cum = 0;
        for (int b = kMagnitudeBins - 1; b >= 0; --b) {
            cum += cross_hist[b];
            if (static_cast<double>(cum) > kSparseFraction * static_cast<double>(k_cross)) {
                k_key = b;
                k_kept = cum - cross_hist[b];
                break;
            }
        }
        if (k_kept > 0) {
            Hf = A.sparsified(k_key);
            int k_rows = 0;
            d_pp = A.sub_matrix(Hf, 2, p_cols, k_rows);
            for (size_t e = 0; e < d_pp.size(); ++e) d_pp[e] = a_pp[e] - d_pp[e];
            m_in = kInnerSteps;
        }
        std::vector<double>().swap(a_pp);
        timer_off("REKS: si_davidson_kbuild");
    };
    // out_rows = K' rows for nv vectors (rows of na): K V by apply_sparse, then out[:, P] += V[:, P] D.
    auto apply_kp = [&](int nv, const double* rows, double* out_rows) {
        timer_on("REKS: si_davidson_kapply");
        ++k_calls;
        k_vectors += nv;
        A.apply_sparse(Hf, nv, rows, out_rows);
        const int mp = static_cast<int>(p_cols.size());
        fit(kp_vp, static_cast<size_t>(nv) * mp);
        fit(kp_dp, static_cast<size_t>(nv) * mp);
        double* const VP = kp_vp.data();
        double* const DP = kp_dp.data();
#pragma omp parallel for collapse(2) schedule(static)
        for (int v = 0; v < nv; ++v)
            for (int a = 0; a < mp; ++a)
                VP[static_cast<size_t>(v) * mp + a] = rows[static_cast<size_t>(v) * na + p_cols[a]];
        C_DGEMM('N', 'N', nv, mp, mp, 1.0, VP, mp, d_pp.data(), mp, 0.0, DP, mp);
#pragma omp parallel for collapse(2) schedule(static)
        for (int v = 0; v < nv; ++v)
            for (int a = 0; a < mp; ++a)
                out_rows[static_cast<size_t>(v) * na + p_cols[a]] += DP[static_cast<size_t>(v) * mp + a];
        timer_off("REKS: si_davidson_kapply");
    };
    // o[u] = M_j in[u], j = roots[u], for nb rows of na:
    //   M_j = Z diag(1/g(theta_j - ev_l)) Z^T on P (one DGEMM pair over the nb rows),
    //   diag(1/g(theta_j - Lambda_q)) on Q, g(d) = d with |d| raised to kDenomFloor.
    auto precond = [&](int nb, const int* roots, const double* const* in, double* const* o) {
        scale_p_space(
            ps, lambda, nb, in, o, [&](int u, double x) { return 1.0 / guarded(theta[roots[u]] - x); }, pc_bp, pc_cp);
    };

    // G = Y theta Y^T, eigenvectors y_l as the rows of Yall.
    auto ritz = [&](std::vector<double>& G_evals) {
        const int m = sp.m();
        const int k = std::min(k_t, m);
        Yall = sp.gram();
        symmetrize(Yall, m);
        lapack_eigenvector_rows(Yall, m, G_evals);
        Xr.resize(static_cast<size_t>(k) * na);
        AXr.resize(static_cast<size_t>(k) * na);
        C_DGEMM('N', 'N', k, na, m, 1.0, Yall.data(), m, sp.V(), na, 0.0, Xr.data(), na);
        C_DGEMM('N', 'N', k, na, m, 1.0, Yall.data(), m, sp.AV(), na, 0.0, AXr.data(), na);
        Yr.assign(Yall.begin(), Yall.begin() + static_cast<size_t>(k) * m);
        for (int j = 0; j < k; ++j) theta[j] = G_evals[j];
    };
    auto residuals = [&](const std::vector<double>& AX) {
        const int k = static_cast<int>(Xr.size() / na);
#pragma omp parallel for schedule(static)
        for (int j = 0; j < k; ++j) {
            double s = 0.0;
            for (int q = 0; q < na; ++q) {
                const double r = AX[static_cast<size_t>(j) * na + q] - theta[j] * Xr[static_cast<size_t>(j) * na + q];
                s += r * r;
            }
            res[j] = std::sqrt(s);
        }
    };
    // Explicit A x_k and the rounding bound phi_k; true when every root passes at max(tol, phi_k).
    double g_norm = 0.0;
    auto verify = [&]() {
        timer_on("REKS: si_davidson_verify");
        const int k = static_cast<int>(Xr.size() / na);
        // Explicit A X and |A| |X| (phi).
        ver_AB.resize(static_cast<size_t>(k) * na);
        apply_rows(Xr.data(), k, ver_AB.data());
        residuals(ver_AB);
        fit(ver_abs, static_cast<size_t>(k) * na);
        double* const B_abs = ver_abs.data();
        A.apply(k, Xr.data(), B_abs, true);
        out.matvecs += k;
        const double gamma_sub = gamma_n(static_cast<double>(sp.m()));
        bool ok = (k == k_t);
        for (int j = 0; j < k; ++j) {
            phi[j] = gamma_op * (norm2(B_abs + static_cast<size_t>(j) * na, na) + std::abs(theta[j])) +
                     gamma_sub * g_norm;
            if (res[j] > std::max(set.tol, phi[j])) ok = false;
        }
        timer_off("REKS: si_davidson_verify");
        return ok;
    };
    // Restart from the last verification: B = [x_1..x_k; u / ||u||], u = V^T c_rand the random
    // vector, A B from the verification (X unchanged since) plus one apply of u; V = T B by
    // orthonormal_rows, AV = T (A B), c_rand = V u; drift = gamma_kb max_i ||T_i||_1 max_l ||(A B)_l||.
    // Records restart at the verified residuals and sum theta.
    auto restart_from_ritz = [&]() {
        timer_on("REKS: si_davidson_collapse");
        std::vector<double> B(Xr), u;
        if (!c_rand.empty()) {
            u.resize(na);
            C_DGEMV('T', sp.m(), na, 1.0, sp.V(), na, c_rand.data(), 1, 0.0, u.data(), 1);
            C_DSCAL(na, 1.0 / norm2(u.data(), na), u.data(), 1);
            const size_t kx = ver_AB.size();
            ver_AB.resize(kx + na);
            apply_rows(u.data(), 1, ver_AB.data() + kx);
            B.insert(B.end(), u.begin(), u.end());
        }
        const int kb = static_cast<int>(B.size() / na);
        std::vector<double> V, T;
        const int m = orthonormal_rows(B, kb, na, V, &T);
        std::copy(V.begin(), V.end(), sp.V());
        if (m > 0) C_DGEMM('N', 'N', m, na, kb, 1.0, T.data(), kb, ver_AB.data(), na, 0.0, sp.AV(), na);
        sp.set_rows(m);
        if (!c_rand.empty()) {
            c_rand.resize(m);
            C_DGEMV('N', m, na, 1.0, sp.V(), na, u.data(), 1, 0.0, c_rand.data(), 1);
        }
        Yprev.clear();
        prev_unconv.clear();
        const int k = static_cast<int>(Xr.size() / na);
        best_sum = 0.0;
        for (int j = 0; j < k; ++j) {
            best_res[j] = res[j];
            best_sum += theta[j];
        }
        n_since_rebuild = 0;
        double t_max = 0.0, ab_max = 0.0;
        for (int i = 0; i < m; ++i) {
            double s = 0.0;
            for (int j = 0; j < kb; ++j) s += std::abs(T[static_cast<size_t>(i) * kb + j]);
            t_max = std::max(t_max, s);
        }
        for (int l = 0; l < kb; ++l) ab_max = std::max(ab_max, norm2(ver_AB.data() + static_cast<size_t>(l) * na, na));
        drift = gamma_n(kb) * t_max * ab_max;
        restarted = true;
        timer_off("REKS: si_davidson_collapse");
    };

    // Convergence table: one row per iteration, rule as wide as its header.
    const bool table = report::reports(2);
    const bool trace = report::reports(4);
    std::string rule;
    if (table) {
        std::string head, conv, roots;
        report::append_printf(head, "%4s  %12s  %12s  %7s  %13s  %9s", "Iter", "Mean |R|", "Max |R|", "Remain",
                              "Applications", "Time [s]");
        rule = report::table_rule(static_cast<int>(head.size()));
        if (k_t == na)
            report::append_printf(roots, "%d (whole space, %d requested)", k_t, n_vec);
        else
            report::append_printf(roots, "%d (%d requested + %d margin) of %d", k_t, n_vec, k_t - n_vec, na);
        report::append_printf(conv, "%.3e", set.tol);
        std::string buf;
        report::append_printf(buf, "\n  ==> SI Davidson solver (cassette %d) <==\n\n", set.cassette);
        report::append_key_value(buf, "Roots", roots);
        report::append_key_value(buf, "Convergence", conv);
        buf += "\n      " + head + "\n" + rule;
        outfile->Printf("%s", buf.c_str());
    }
    for (;;) {
        ++out.iterations;
        timer_on("REKS: si_davidson_ritz");
        std::vector<double> G_evals;
        ritz(G_evals);
        g_norm = std::max(std::abs(G_evals.front()), std::abs(G_evals.back()));
        residuals(AXr);
        timer_off("REKS: si_davidson_ritz");
        const int k = static_cast<int>(Xr.size() / na);
        if (table) {
            // Mean / max |r| over the roots above tol; over all k roots once none remains.
            const bool all = std::none_of(res.begin(), res.begin() + k, [&](double r) { return r > set.tol; });
            int n_mean = 0;
            double sum_r = 0.0, max_r = 0.0;
            for (int j = 0; j < k; ++j)
                if (all || res[j] > set.tol) {
                    ++n_mean;
                    sum_r += res[j];
                    max_r = std::max(max_r, res[j]);
                }
            const int remain = all ? 0 : n_mean;
            outfile->Printf("      %4d  %12.3e  %12.3e  %7d  %13lld  %9.2f\n", out.iterations,
                            n_mean > 0 ? sum_r / n_mean : 0.0, max_r, remain, out.matvecs,
                            std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
        }

        // Ritz order change: |theta_j - theta_prev_j| above the gap from theta_prev_j to its
        // nearest neighbour outside degen_tol; root j then restarts its record and drops y_prev.
        if (theta_prev.size() == static_cast<size_t>(k)) {
            for (int j = 0; j < k; ++j) {
                double gap = std::numeric_limits<double>::infinity();
                for (int i = j - 1; i >= 0; --i)
                    if (theta_prev[j] - theta_prev[i] > set.degen_tol) {
                        gap = theta_prev[j] - theta_prev[i];
                        break;
                    }
                for (int i = j + 1; i < k; ++i)
                    if (theta_prev[i] - theta_prev[j] > set.degen_tol) {
                        gap = std::min(gap, theta_prev[i] - theta_prev[j]);
                        break;
                    }
                if (std::abs(theta[j] - theta_prev[j]) <= gap) continue;
                best_res[j] = res[j];
                const auto it = std::find(prev_unconv.begin(), prev_unconv.end(), j);
                if (it == prev_unconv.end()) continue;
                const size_t u = static_cast<size_t>(it - prev_unconv.begin());
                const size_t len = Yprev.size() / prev_unconv.size();
                Yprev.erase(Yprev.begin() + u * len, Yprev.begin() + (u + 1) * len);
                prev_unconv.erase(it);
            }
        }
        theta_prev.assign(theta.begin(), theta.begin() + k);

        record = false;
        double sum = 0.0;
        for (int j = 0; j < k; ++j) sum += theta[j];
        double delta_s = 0.0;
        for (int j = 0; j < k; ++j) delta_s += phi[j];
        if (delta_s == 0.0) delta_s = kEps * std::abs(sum);
        if (sum < best_sum - delta_s) { best_sum = sum; record = true; }
        for (int j = 0; j < k; ++j)
            if (res[j] < kResidualRecord * best_res[j]) { best_res[j] = res[j]; record = true; }
        if (record) {
            armed = false;
            restarted = false;
        }

        // Loop test at max(tol, drift): below drift the loop residual is not resolved.
        const double loop_tol = std::max(set.tol, drift);
        bool all_sub = (k == k_t);
        for (int j = 0; j < k; ++j)
            if (res[j] > loop_tol) all_sub = false;
        const bool full_mode = (m_max == na);
        const bool complete = (sp.m() >= na);

        // Verification outcome: converged, k_t grown (Growth), or failed.
        enum class Check { Converged, Grown, Failed };
        auto try_finish = [&]() -> Check {
            if (!verify()) return Check::Failed;
            if (k_t < na && cluster_cut(theta.data(), k_t, n_vec, k_t, n_vec, set.degen_tol) == k_t) {
                k_t = std::min(na, k_t + margin);
                m_max = max_space(k_t);
                if (m_max == na) k_t = na;
                sp.reserve(capacity());
                theta.assign(k_t, 0.0);
                res.assign(k_t, 0.0);
                phi.assign(k_t, 0.0);
                best_res.assign(k_t, std::numeric_limits<double>::infinity());
                best_sum = std::numeric_limits<double>::infinity();
                cycles_without_record = 0;
                armed = false;
                restarted = false;
                Yprev.clear();
                prev_unconv.clear();
                theta_prev.clear();
                const int mp = static_cast<int>(p_cols.size());
                if (m_max == na) {
                    set_full_space();
                    n_since_rebuild = 0;
                    drift = 0.0;
                    // The whole space builds no corrections.
                    Hf = SIHamiltonian();
                    std::vector<double>().swap(d_pp);
                    std::vector<double>().swap(a_pp);
                    m_in = 1;
                } else if (sp.m() < k_t) {
                    // Columns [0, min(k_t, mp)) of p_vecs embedded, orthogonalized against V (those in its
                    // span drop out), applied.
                    const int m = sp.m(), n_app = std::min(k_t, mp);
                    for (int j = 0; j < n_app; ++j) embed_p(j, sp.V(m + j));
                    const int kept = orthogonalize_new_rows(sp.V(), m, n_app, na);
                    if (kept > 0) {
                        apply_rows(sp.V(m), kept, sp.AV(m));
                        sp.grow(kept);
                        if (!c_rand.empty()) c_rand.resize(sp.m(), 0.0);
                    }
                }
                return Check::Grown;
            }
            return Check::Converged;
        };
        auto stagnated = [&](const char* why) {
            std::string msg = std::string("reks::si::davidson: no progress (") + why +
                              "); residual / accepted level per root:";
            for (int j = 0; j < static_cast<int>(Xr.size() / na); ++j) {
                char buf[64];
                std::snprintf(buf, sizeof buf, " %.3e/%.3e", res[j], std::max(set.tol, phi[j]));
                msg += buf;
            }
            timer_off("REKS: si_davidson");
            throw PSIEXCEPTION(msg);
        };

        if (all_sub || full_mode) {
            const Check c = try_finish();
            if (c == Check::Converged) break;
            if (c == Check::Grown) continue;
            if (complete) stagnated("the full space fails verification");
            if (!full_mode) {
                if (restarted) stagnated("a failed verification after a restart without a record");
                armed = true;
                restart_from_ritz();
                continue;
            }
        }

        // Corrections for the roots above tol, one normalized row per root in the free rows m.. of V
        // (zero rows dropped), then block CGS2 against V and among themselves.
        std::vector<int> unconv;
        for (int j = 0; j < k; ++j)
            if (res[j] > set.tol) unconv.push_back(j);
        const int n_unc = static_cast<int>(unconv.size());
        double* const news = sp.V(sp.m());
        std::vector<char> nonzero(n_unc);
        if (!k_built) build_k();
        timer_on("REKS: si_davidson_correction");
        // R: r_u = A x_j - theta_j x_j; news <- M_j r_u, MX <- M_j x_j (one batched precond).
        fit(w_r, static_cast<size_t>(n_unc) * na);
        fit(w_mx, static_cast<size_t>(n_unc) * na);
        WorkRows& R = w_r;
        WorkRows& MX = w_mx;
        auto x_of = [&](int u) { return Xr.data() + static_cast<size_t>(unconv[u]) * na; };
        auto row = [&](WorkRows& B, int u) { return B.data() + static_cast<size_t>(u) * na; };
        {
#pragma omp parallel for schedule(static)
            for (int u = 0; u < n_unc; ++u) {
                const int j = unconv[u];
                const double* const ax = AXr.data() + static_cast<size_t>(j) * na;
                const double* const x = x_of(u);
                double* const r = row(R, u);
                for (int q = 0; q < na; ++q) r[q] = ax[q] - theta[j] * x[q];
            }
            std::vector<int> roots(2 * n_unc);
            std::vector<const double*> in(2 * n_unc);
            std::vector<double*> o(2 * n_unc);
            for (int u = 0; u < n_unc; ++u) {
                roots[2 * u] = roots[2 * u + 1] = unconv[u];
                in[2 * u] = row(R, u);
                in[2 * u + 1] = x_of(u);
                o[2 * u] = news + static_cast<size_t>(u) * na;
                o[2 * u + 1] = row(MX, u);
            }
            precond(2 * n_unc, roots.data(), in.data(), o.data());
        }
        // Projected preconditioner of root u on z = M_j v:
        //   skew: z <- z - M x (x^T z) / (x^T M x)  when |x^T M x| >= 1e-12 ||M x||,
        //   else z <- z - x (x^T z);  both leave x^T z = 0.
        std::vector<double> xmx(n_unc);
        std::vector<char> skew_ok(n_unc);
#pragma omp parallel for schedule(static)
        for (int u = 0; u < n_unc; ++u) {
            const double* const x = x_of(u);
            const double* const mx = row(MX, u);
            double xPx = 0.0, pxn = 0.0;
            for (int q = 0; q < na; ++q) {
                xPx += x[q] * mx[q];
                pxn += mx[q] * mx[q];
            }
            xmx[u] = xPx;
            skew_ok[u] = std::abs(xPx) >= 1e-12 * std::sqrt(pxn);
        }
        auto project = [&](int u, double* z) {
            const double* const x = x_of(u);
            double xz = 0.0;
            for (int q = 0; q < na; ++q) xz += x[q] * z[q];
            if (skew_ok[u]) {
                const double e = xz / xmx[u];
                const double* const mx = row(MX, u);
                for (int q = 0; q < na; ++q) z[q] -= e * mx[q];
            } else {
                for (int q = 0; q < na; ++q) z[q] -= xz * x[q];
            }
        };
        // z0_u = projected M_j r_u in news (m_in = 1: the correction).
#pragma omp parallel for schedule(static)
        for (int u = 0; u < n_unc; ++u) project(u, news + static_cast<size_t>(u) * na);
        if (m_in > 1) {
            // Inner solve per root, t orthogonal to x:  (I - x x^T)(theta - K')(I - x x^T) t = r,
            // right-preconditioned GMRES from t = 0, Krylov rows q_s (q_0 = r / beta, beta = ||r||),
            // z_s = projected M_j q_s (z_0 = z0 / beta), w = (I - x x^T)(theta z_s - K' z_s), CGS2 against
            // q_0..q_s -> column s of the Hessenberg h, Givens rotations on h and g = beta e_0;
            // stop at |g_(s+1)| <= kInnerRelTol beta, at h_(s+1,s) <= kLinDep ||w||, or after m_in steps;
            // t = projected M_j (Q y), R y = g over the ns accepted columns.
            // Lockstep: per step one precond and one K' apply over the active roots.
            fit(w_q, static_cast<size_t>(n_unc) * m_in * na);
            auto q_row = [&](int u, int s) { return w_q.data() + (static_cast<size_t>(u) * m_in + s) * na; };
            std::vector<double> h(static_cast<size_t>(n_unc) * (m_in + 1) * m_in, 0.0);
            std::vector<double> cs(static_cast<size_t>(n_unc) * m_in), sn(cs.size());
            std::vector<double> g(static_cast<size_t>(n_unc) * (m_in + 1), 0.0), beta(n_unc);
            std::vector<int> ns(n_unc, 0);
#pragma omp parallel for schedule(static)
            for (int u = 0; u < n_unc; ++u) {
                const double* const r = row(R, u);
                beta[u] = norm2(r, na);
                g[static_cast<size_t>(u) * (m_in + 1)] = beta[u];
                double* const q0 = q_row(u, 0);
                for (int q = 0; q < na; ++q) q0[q] = r[q] / beta[u];
            }
            std::vector<int> act(n_unc);
            for (int u = 0; u < n_unc; ++u) act[u] = u;
            fit(w_z, static_cast<size_t>(n_unc) * na);
            fit(w_kz, static_cast<size_t>(n_unc) * na);
            WorkRows& Zs = w_z;
            WorkRows& KZ = w_kz;
            for (int s = 0; s < m_in && !act.empty(); ++s) {
                const int n_act = static_cast<int>(act.size());
                if (s == 0) {
#pragma omp parallel for schedule(static)
                    for (int a = 0; a < n_act; ++a) {
                        const double* const z0 = news + static_cast<size_t>(act[a]) * na;
                        double* const z = row(Zs, a);
                        const double b = beta[act[a]];
                        for (int q = 0; q < na; ++q) z[q] = z0[q] / b;
                    }
                } else {
                    std::vector<int> roots(n_act);
                    std::vector<const double*> in(n_act);
                    std::vector<double*> o(n_act);
                    for (int a = 0; a < n_act; ++a) {
                        roots[a] = unconv[act[a]];
                        in[a] = q_row(act[a], s);
                        o[a] = row(Zs, a);
                    }
                    precond(n_act, roots.data(), in.data(), o.data());
#pragma omp parallel for schedule(static)
                    for (int a = 0; a < n_act; ++a) project(act[a], row(Zs, a));
                }
                apply_kp(n_act, Zs.data(), KZ.data());
                std::vector<char> stop(n_act);
#pragma omp parallel for schedule(static)
                for (int a = 0; a < n_act; ++a) {
                    const int u = act[a];
                    const double th = theta[unconv[u]];
                    const double* const x = x_of(u);
                    const double* const z = row(Zs, a);
                    double* const w = row(KZ, a);
                    double xw = 0.0;
                    for (int q = 0; q < na; ++q) {
                        w[q] = th * z[q] - w[q];
                        xw += x[q] * w[q];
                    }
                    for (int q = 0; q < na; ++q) w[q] -= xw * x[q];
                    const double w0 = norm2(w, na);
                    double* const hs = h.data() + static_cast<size_t>(u) * (m_in + 1) * m_in;  // h[i * m_in + s]
                    double c[kInnerSteps] = {};
                    const double h_next = orthogonalize(w, q_row(u, 0), s + 1, na, c);
                    for (int i = 0; i <= s; ++i) hs[static_cast<size_t>(i) * m_in + s] += c[i];
                    hs[static_cast<size_t>(s + 1) * m_in + s] = h_next;
                    double* const cu = cs.data() + static_cast<size_t>(u) * m_in;
                    double* const su = sn.data() + static_cast<size_t>(u) * m_in;
                    double* const gu = g.data() + static_cast<size_t>(u) * (m_in + 1);
                    for (int i = 0; i < s; ++i) {
                        const double a0 = hs[static_cast<size_t>(i) * m_in + s];
                        const double a1 = hs[static_cast<size_t>(i + 1) * m_in + s];
                        hs[static_cast<size_t>(i) * m_in + s] = cu[i] * a0 + su[i] * a1;
                        hs[static_cast<size_t>(i + 1) * m_in + s] = -su[i] * a0 + cu[i] * a1;
                    }
                    const double hss = hs[static_cast<size_t>(s) * m_in + s];
                    const double rho = std::hypot(hss, h_next);
                    if (rho == 0.0) {
                        stop[a] = 1;
                        continue;
                    }
                    cu[s] = hss / rho;
                    su[s] = h_next / rho;
                    hs[static_cast<size_t>(s) * m_in + s] = rho;
                    hs[static_cast<size_t>(s + 1) * m_in + s] = 0.0;
                    gu[s + 1] = -su[s] * gu[s];
                    gu[s] = cu[s] * gu[s];
                    ns[u] = s + 1;
                    stop[a] =
                        std::abs(gu[s + 1]) <= kInnerRelTol * beta[u] || h_next <= kLinDep * w0 || s + 1 == m_in;
                    if (!stop[a]) {
                        double* const qn = q_row(u, s + 1);
                        for (int q = 0; q < na; ++q) qn[q] = w[q] / h_next;
                    }
                }
                std::vector<int> next;
                for (int a = 0; a < n_act; ++a)
                    if (!stop[a]) next.push_back(act[a]);
                act.swap(next);
            }
            // Q y per root into Zs (row u), then news <- projected M_j (Q y); a root without an accepted
            // column (ns = 0) keeps z0.
#pragma omp parallel for schedule(static)
            for (int u = 0; u < n_unc; ++u) {
                const double* const hs = h.data() + static_cast<size_t>(u) * (m_in + 1) * m_in;
                const double* const gu = g.data() + static_cast<size_t>(u) * (m_in + 1);
                double y[kInnerSteps];
                for (int i = ns[u] - 1; i >= 0; --i) {
                    double v = gu[i];
                    for (int l = i + 1; l < ns[u]; ++l) v -= hs[static_cast<size_t>(i) * m_in + l] * y[l];
                    y[i] = v / hs[static_cast<size_t>(i) * m_in + i];
                }
                double* const z = row(Zs, u);
                std::fill_n(z, na, 0.0);
                for (int i = 0; i < ns[u]; ++i) {
                    const double* const qi = q_row(u, i);
                    for (int q = 0; q < na; ++q) z[q] += y[i] * qi[q];
                }
            }
            std::vector<int> solved, roots;
            std::vector<const double*> in;
            std::vector<double*> o;
            for (int u = 0; u < n_unc; ++u) {
                if (ns[u] == 0) continue;
                solved.push_back(u);
                roots.push_back(unconv[u]);
                in.push_back(row(Zs, u));
                o.push_back(news + static_cast<size_t>(u) * na);
            }
            const int n_sol = static_cast<int>(solved.size());
            precond(n_sol, roots.data(), in.data(), o.data());
#pragma omp parallel for schedule(static)
            for (int a = 0; a < n_sol; ++a) project(solved[a], news + static_cast<size_t>(solved[a]) * na);
        }
#pragma omp parallel for schedule(static)
        for (int u = 0; u < n_unc; ++u) {
            double* const t = news + static_cast<size_t>(u) * na;
            const double nt = norm2(t, na);
            nonzero[u] = nt != 0.0;
            if (nt != 0.0)
                for (int q = 0; q < na; ++q) t[q] /= nt;
        }
        timer_off("REKS: si_davidson_correction");
        int n_new = 0;
        for (int u = 0; u < n_unc; ++u) {
            if (!nonzero[u]) continue;
            if (n_new != u)
                std::copy_n(news + static_cast<size_t>(u) * na, na, news + static_cast<size_t>(n_new) * na);
            ++n_new;
        }
        n_new = orthogonalize_new_rows(sp.V(), sp.m(), n_new, na);

        if (n_new == 0) {
            const Check c = try_finish();
            if (c == Check::Converged) break;
            if (c == Check::Grown) continue;
            if (armed || full_mode) stagnated("no new direction");
            armed = true;
            restart_from_ritz();
            continue;
        }

        if (sp.m() + n_new > m_max && m_max < na) {
            // GD+k collapse in coefficient space: keep rows [y_l (l < n_keep), y_prev, c_rand] in R^m.
            // n_fit = m_max - n_new - n_r (n_r = 1 with c_rand, else 0), n_ritz = max(k, n_fit - |y_prev|); n_keep from
            // min(m_min, n_ritz): +1 while G_evals[n_keep] - G_evals[n_keep - 1] <= degen_tol and
            // n_keep < n_ritz; then -1 while that gap holds and n_keep > k.
            // The Ritz rows are orthonormal and taken as they are; y_prev and c_rand are orthogonalized.
            timer_on("REKS: si_davidson_collapse");
            ++out.collapses;
            ++n_since_rebuild;
            const int m = sp.m();
            const int n_r = c_rand.empty() ? 0 : 1;
            const int n_fit = m_max - n_new - n_r;
            const int n_ritz = std::max(k, n_fit - static_cast<int>(prev_unconv.size()));
            const int n_keep = cluster_cut(G_evals.data(), m, std::min(min_space(), n_ritz), n_ritz, k, set.degen_tol);
            std::vector<double> rows(Yall.begin(), Yall.begin() + static_cast<size_t>(n_keep) * m);
            const int room = n_fit - n_keep;
            for (size_t u = 0; u < prev_unconv.size() && static_cast<int>(u) < room; ++u)
                rows.insert(rows.end(), Yprev.begin() + static_cast<size_t>(u) * m,
                            Yprev.begin() + static_cast<size_t>(u + 1) * m);
            rows.insert(rows.end(), c_rand.begin(), c_rand.end());
            std::vector<double> C;
            const int m_keep = orthonormal_rows(rows, static_cast<int>(rows.size() / m), m, C, nullptr, n_keep);
            std::vector<double> Yc(static_cast<size_t>(k) * m_keep);
            C_DGEMM('N', 'T', k, m_keep, m, 1.0, Yr.data(), m, C.data(), m, 0.0, Yc.data(), m_keep);
            Yr.swap(Yc);
            if (!c_rand.empty()) {
                std::vector<double> cc(m_keep);
                C_DGEMV('N', m_keep, m, 1.0, C.data(), m, c_rand.data(), 1, 0.0, cc.data(), 1);
                c_rand.swap(cc);
            }
            // Corrections (orthogonal to V, hence to C V): rows m.. -> rows m_keep.. inside collapse.
            const double av_max = sp.collapse(C, m_keep, n_new);
            const double e_c = orth_defect(C.data(), m_keep, m);
            const double e_v = orth_defect(sp.V(), m_keep, na);
            drift = std::max(drift, std::sqrt(static_cast<double>(n_since_rebuild)) *
                                        std::max({e_c, e_v, gamma_n(m)}) * av_max);
            if (trace)
                outfile->Printf("    collapse %d: m %d -> %d, ||C C^T - I|| = %.2e, ||V V^T - I|| = %.2e, drift = %.2e\n",
                                out.collapses, m, m_keep, e_c, e_v, drift);
            timer_off("REKS: si_davidson_collapse");
            if (!record) ++cycles_without_record;
            else cycles_without_record = 0;
            if (cycles_without_record >= 2) {
                const Check c = try_finish();
                if (c == Check::Converged) break;
                if (c == Check::Grown) continue;
                if (armed) stagnated("two restart cycles without a record");
                armed = true;
                cycles_without_record = 0;
            }
        }

        // y_prev: this iteration's Ritz coefficients of the unconverged roots, zero-padded over
        // the appended rows; c_rand zero-padded likewise.
        const int m_old = sp.m();
        if (n_new > 0) {
            apply_rows(sp.V(m_old), n_new, sp.AV(m_old));
            sp.grow(n_new);
        }
        const int m_now = sp.m();
        if (!c_rand.empty()) c_rand.resize(m_now, 0.0);
        Yprev.assign(unconv.size() * static_cast<size_t>(m_now), 0.0);
        for (size_t u = 0; u < unconv.size(); ++u)
            std::copy_n(Yr.data() + static_cast<size_t>(unconv[u]) * m_old, m_old, Yprev.data() + u * m_now);
        prev_unconv.swap(unconv);
    }

    // Output: theta + shift, config-space vectors c = X' x for the first n_out roots (n_vec, or every
    // computed root with all_vectors), each signed so that its largest |component| (lowest index on ties)
    // is positive.
    out.energies.resize(k_t);
    for (int j = 0; j < k_t; ++j) out.energies[j] = theta[j] + A.shift();
    const int n_out = set.all_vectors ? k_t : n_vec;
    out.n_vec = n_out;
    std::vector<double> W(static_cast<size_t>(n) * n_out);
    A.expand(n_out, n_out, Xr.data(), W.data());
    out.coeffs.assign(static_cast<size_t>(n_out) * n, 0.0);
#pragma omp parallel for schedule(static)
    for (int j = 0; j < n_out; ++j) {
        double* const row = out.coeffs.data() + static_cast<size_t>(j) * n;
        for (int i = 0; i < n; ++i) row[i] = W[static_cast<size_t>(i) * n_out + j];
        orient_by_largest(row, n);
    }
    for (int j = 0; j < k_t; ++j) {
        out.max_residual = std::max(out.max_residual, res[j]);
        out.max_floor = std::max(out.max_floor, phi[j]);
    }
    if (table) {
        outfile->Printf("%s      %d roots converged in %d iterations, %lld operator applications.\n", rule.c_str(), k_t,
                        out.iterations, out.matvecs);
        // Roots accepted above tol: verified at their rounding floor phi_j.
        const int n_floor =
            static_cast<int>(std::count_if(res.begin(), res.begin() + k_t, [&](double r) { return r > set.tol; }));
        if (n_floor > 0)
            outfile->Printf("      %d root(s) closed at the roundoff floor (max |R| = %.3e, max phi = %.3e).\n", n_floor,
                            out.max_residual, out.max_floor);
    }
    if (trace) {
        outfile->Printf("  SI Davidson: %d collapses, shift %.10f Eh\n", out.collapses, A.shift());
        if (!p_cols.empty())
            outfile->Printf("    P space: m = %zu columns; rows read: %d configurations (blocks holding P columns)\n",
                            p_cols.size(), ps.t_rows);
        if (k_built && k_kept > 0)
            outfile->Printf("    K': %lld of %lld cross-block pairs kept (|H_ij| >= %.3e), %d inner steps; "
                            "%lld K' calls, %lld K' vectors\n",
                            k_kept, k_cross, magnitude_edge(k_key), m_in, k_calls, k_vectors);
        else if (k_built)
            outfile->Printf("    K': 0 of %lld cross-block pairs kept, %d inner steps\n", k_cross, m_in);
        for (int j = 0; j < k_t; ++j)
            outfile->Printf("    root %3d  E = %18.12f  |r| = %.3e  phi = %.3e\n", j, out.energies[j], res[j], phi[j]);
        std::string hist;
        for (const auto& [nv, calls] : A.calls_by_width()) report::append_printf(hist, " %lld x %d", calls, nv);
        outfile->Printf("    apply calls (count x vectors per call):%s\n", hist.c_str());
        const size_t nnz = H.has_pairs() ? H.nnz() : 0;
        const double intra_fraction = nnz > 0 ? static_cast<double>(H.n_intra) / static_cast<double>(nnz) : 0.0;
        outfile->Printf("    CSR passes: %lld (%d vectors per pass); intra-block pair fraction f = %.4f of %zu pairs\n",
                        A.csr_passes(), SIHamiltonian::kChunk, intra_fraction, nnz);
    }
    timer_off("REKS: si_davidson");
    return out;
}

// Deflated block PCG on the Lowdin basis W = X' (W^T S W = I), e_j = energy_j - shift per column j:
//   U (rows) = CGS2-orthonormalized W^T S c_k of the computed rows, Pc = I - U^T U,
//   b_j = Pc W^T q_j,   K_j = Pc (A - e_j) Pc,   K_j v_j = b_j,  v_j in range(Pc),   x_j = W v_j.
// K_j is SPD on range(Pc) when the computed rows hold every root at or below energy_j.
// Preconditioner Pc M_j Pc, M_j = diag(1/g(Lambda_q - e_j)) on Q, Z diag(1/g(ev_l - e_j)) Z^T on the P space
// (PSpace of k = computed rows), g(d) = max(|d|, kDenomFloor).
// Per column (Hestenes, M. R.; Stiefel, E. J. Res. Natl. Bur. Stand. 1952, 49, 409):
//   w = K_j p, alpha = (r.z)/(p.w), v += alpha p, r -= alpha w, z = Pc M_j r, p = z + ((r.z)_new/(r.z)) p.
// A column with ||r|| <= tol is verified: t = b - K_j v, floor phi = gamma_m (|| |A| |v| || + |e_j| ||v||);
// converged at ||t|| <= max(tol, phi); otherwise restarted from r = t while ||t|| sets a record below
// kResidualRecord of the previous explicit residual, else stopped. p.w <= 0 (K_j not SPD on the column's Krylov
// space: a root at or below energy_j is missing from the computed rows) stops the column; so does
// reaching na iterations (the Krylov dimension). A column with ||b_j|| <= tol (every column when the computed rows
// span the Lowdin space, K = 0) keeps v_j = 0. Active columns are the leading rows of the work blocks, applied in
// one call per iteration. The solutions are projected once more, v_j <- Pc v_j. Work: five nrhs x na blocks
// (b, v, r, p, w; z shares w).
ComplementSolution complement_solve(const SIHamiltonian& H, const BlockedMatrix& S, const std::vector<double>& s_evals,
                                    const BlockedEigenvectors& s_evecs, const DavidsonSettings& set,
                                    const std::vector<double>& energy, const double* computed, int n_comp,
                                    const std::vector<double>& rhs) {
    const int n = H.n;
    const int nrhs = static_cast<int>(rhs.size() / static_cast<size_t>(n));
    if (energy.size() != static_cast<size_t>(nrhs))
        throw PSIEXCEPTION("reks::si::complement_solve: " + std::to_string(energy.size()) + " column energies for " +
                           std::to_string(nrhs) + " right-hand sides.");
    timer_on("REKS: si_complement_solve");
    ComplementSolution out;
    out.x.assign(static_cast<size_t>(nrhs) * n, 0.0);
    const LowdinOperator A(H, S, s_evals, s_evecs, set);
    const int na = A.na();
    if (na == 0 || nrhs == 0) {
        timer_off("REKS: si_complement_solve");
        return out;
    }
    std::vector<long long> cross_hist;
    const double gamma_op = gamma_n(A.chain_length(cross_hist));
    const std::vector<double>& lambda = A.lambda();
    // Slot s of the work blocks holds column col[s]; its shifted energy is e_slot(s) = e_col[col[s]].
    std::vector<double> e_col(nrhs);
    for (int j = 0; j < nrhs; ++j) e_col[j] = energy[j] - A.shift();
    std::vector<int> col(nrhs);
    for (int s = 0; s < nrhs; ++s) col[s] = s;
    auto e_slot = [&](int s) { return e_col[col[s]]; };

    std::vector<double> U(static_cast<size_t>(std::max(n_comp, 1)) * na);
    int n_u = 0;
    if (n_comp > 0) {
        A.coordinates(n_comp, computed, U.data());
        n_u = orthogonalize_new_rows(U.data(), 0, n_comp, na);
    }
    // R <- R - (R U^T) U twice for r rows R.
    std::vector<double> RU;
    auto deflate = [&](double* R, int r) {
        if (n_u == 0 || r == 0) return;
        RU.resize(static_cast<size_t>(r) * n_u);
        for (int pass = 0; pass < 2; ++pass) {
            C_DGEMM('N', 'T', r, n_u, na, 1.0, R, na, U.data(), na, 0.0, RU.data(), n_u);
            C_DGEMM('N', 'N', r, na, n_u, -1.0, RU.data(), n_u, U.data(), na, 1.0, R, na);
        }
    };
    const PSpace ps = build_p_space(A, H, std::max(n_comp, 1));
    WorkRows pc_bp, pc_cp;
    // o = Pc M_s in for the rows of slots 0..r-1.
    auto precond_rows = [&](int r, const double* in, double* o) {
        std::vector<const double*> pin(r);
        std::vector<double*> pout(r);
        for (int u = 0; u < r; ++u) {
            pin[u] = in + static_cast<size_t>(u) * na;
            pout[u] = o + static_cast<size_t>(u) * na;
        }
        scale_p_space(
            ps, lambda, r, pin.data(), pout.data(),
            [&](int u, double x) { return 1.0 / std::max(std::abs(x - e_slot(u)), kDenomFloor); }, pc_bp, pc_cp);
        deflate(o, r);
    };
    // Y_u = K_s V_u for r rows, row u of slot s = slot(u).
    auto apply_k = [&](int r, const double* V, double* Y, const auto& slot) {
        A.apply(r, V, Y);
        out.matvecs += r;
        for (int u = 0; u < r; ++u)
            C_DAXPY(na, -e_slot(slot(u)), const_cast<double*>(V + static_cast<size_t>(u) * na), 1,
                    Y + static_cast<size_t>(u) * na, 1);
        deflate(Y, r);
    };
    auto same_slot = [](int u) { return u; };
    auto row = [&](std::vector<double>& M, int j) { return M.data() + static_cast<size_t>(j) * na; };
    auto dot = [&](const double* a, const double* b) {
        return C_DDOT(na, const_cast<double*>(a), 1, const_cast<double*>(b), 1);
    };

    // Work blocks b, v, r, p, w (w also holds z = Pc M r), slot s holds column col[s]; slots [0, n_act) are
    // active.
    std::vector<double> B(static_cast<size_t>(nrhs) * na), V(B.size(), 0.0), R, P, W(B.size());
    A.coordinates(nrhs, rhs.data(), B.data(), false);
    deflate(B.data(), nrhs);
    R = B;
    precond_rows(nrhs, R.data(), W.data());
    P = W;
    std::vector<int> its(nrhs, 0);
    std::vector<double> rz(nrhs), best(nrhs, std::numeric_limits<double>::infinity()), res(nrhs, 0.0),
        phi(nrhs, 0.0);
    for (int s = 0; s < nrhs; ++s) rz[s] = dot(row(R, s), row(W, s));
    int n_act = nrhs;
    // Slot s leaves the active set: its rows move to slot n_act - 1, the first inactive one afterwards.
    auto retire = [&](int s) {
        const int t = --n_act;
        if (s == t) return;
        for (std::vector<double>* M : {&B, &V, &R, &P, &W}) std::swap_ranges(row(*M, s), row(*M, s) + na, row(*M, t));
        std::swap(col[s], col[t]);
        std::swap(its[s], its[t]);
        std::swap(rz[s], rz[t]);
        std::swap(best[s], best[t]);
        std::swap(res[s], res[t]);
        std::swap(phi[s], phi[t]);
    };
    // ||b_j|| <= tol: v_j = 0 (an empty complement gives b = 0 to roundoff, where K = 0).
    for (int s = n_act - 1; s >= 0; --s) {
        res[s] = norm2(row(B, s), na);
        if (n_u >= na || res[s] <= set.tol) {
            std::fill_n(row(V, s), na, 0.0);
            out.max_residual = std::max(out.max_residual, res[s]);
            retire(s);
        }
    }
    std::vector<double> T, Tabs, Vc;
    while (n_act > 0) {
        apply_k(n_act, P.data(), W.data(), same_slot);
        std::vector<int> check;
        for (int s = 0; s < n_act; ++s) {
            ++its[s];
            out.iterations = std::max(out.iterations, its[s]);
            const double pw = dot(row(P, s), row(W, s));
            if (!(pw > 0.0)) {
                ++out.n_breakdown;
                check.push_back(s);
                continue;
            }
            const double alpha = rz[s] / pw;
            C_DAXPY(na, alpha, row(P, s), 1, row(V, s), 1);
            C_DAXPY(na, -alpha, row(W, s), 1, row(R, s), 1);
            if (norm2(row(R, s), na) <= set.tol || its[s] >= na) check.push_back(s);
        }
        // Explicit residuals t = b - K v and floors of the columns to check (one K and one |A| call);
        // state 0: next CG direction, 1: done, 2: restart from r = t.
        const int nc = static_cast<int>(check.size());
        std::vector<char> state(n_act, 0);
        if (nc > 0) {
            Vc.resize(static_cast<size_t>(nc) * na);
            for (int c = 0; c < nc; ++c) std::copy_n(row(V, check[c]), na, Vc.data() + static_cast<size_t>(c) * na);
            T.resize(Vc.size());
            Tabs.resize(Vc.size());
            apply_k(nc, Vc.data(), T.data(), [&](int c) { return check[c]; });
            A.apply(nc, Vc.data(), Tabs.data(), true);
            for (int c = 0; c < nc; ++c) {
                const int s = check[c];
                double* const t = T.data() + static_cast<size_t>(c) * na;
                for (int q = 0; q < na; ++q) t[q] = row(B, s)[q] - t[q];
                const double tn = norm2(t, na);
                const double vn = norm2(Vc.data() + static_cast<size_t>(c) * na, na);
                phi[s] = gamma_op * (norm2(Tabs.data() + static_cast<size_t>(c) * na, na) + std::abs(e_slot(s)) * vn);
                res[s] = tn;
                if (tn <= std::max(set.tol, phi[s])) {
                    state[s] = 1;
                } else if (tn < kResidualRecord * best[s] && its[s] < na) {
                    best[s] = tn;
                    ++out.restarts;
                    std::copy_n(t, na, row(R, s));
                    state[s] = 2;
                } else {
                    state[s] = 1;
                    ++out.n_unconverged;
                }
            }
        }
        // z = Pc M r into W (K p is used up), one call over the active rows; then p = z (restart) or
        // p = z + beta p, beta = (r.z)_new / (r.z).
        precond_rows(n_act, R.data(), W.data());
        for (int s = 0; s < n_act; ++s) {
            if (state[s] == 1) continue;
            const double rz_new = dot(row(R, s), row(W, s));
            const double beta = state[s] == 2 ? 0.0 : rz_new / rz[s];
            rz[s] = rz_new;
            for (int q = 0; q < na; ++q) row(P, s)[q] = row(W, s)[q] + beta * row(P, s)[q];
        }
        for (int s = n_act - 1; s >= 0; --s)
            if (state[s] == 1) {
                out.max_residual = std::max(out.max_residual, res[s]);
                out.max_floor = std::max(out.max_floor, phi[s]);
                retire(s);
            }
    }

    // v_j <- Pc v_j (range of K); rows swapped back to slot s = column s; x = X' V^T (n x nrhs, column j = x_j).
    deflate(V.data(), nrhs);
    for (int s = 0; s < nrhs; ++s)
        while (col[s] != s) {
            const int t = col[s];
            std::swap_ranges(row(V, s), row(V, s) + na, row(V, t));
            std::swap(col[s], col[t]);
        }
    A.expand(nrhs, nrhs, V.data(), out.x.data());
    out.n_deflated = n_u;
    timer_off("REKS: si_complement_solve");
    return out;
}

std::string ComplementSolution::summary() const {
    std::string s;
    report::append_printf(s,
                          "%d iterations (longest column), %lld matvecs, %d restarts, %d unconverged, %d breakdowns, "
                          "max residual %.3e, max floor %.3e",
                          iterations, matvecs, restarts, n_unconverged, n_breakdown, max_residual, max_floor);
    return s;
}

}  // namespace si
}  // namespace reks
}  // namespace psi
