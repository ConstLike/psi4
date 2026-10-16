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
#include "reks_math.h"
#include "reks_report.h"
#include "reks_report_level.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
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

double gamma_n(double m) { return m * kEps / (1.0 - m * kEps); }

int max_threads() {
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

double norm2(const double* v, int n) { return std::sqrt(C_DDOT(n, const_cast<double*>(v), 1, const_cast<double*>(v), 1)); }

/// M <- (M + M^T) / 2 for a row-major m x m matrix (lapack_diagonalize_consume reads one triangle).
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
            lapack_diagonalize_consume(std::move(M), p, lam, Q);
            if (set.s_identity)
                std::copy_n(Q.data(), static_cast<size_t>(b) * p, Xp_.data() + x_off_[c]);
            else
                C_DGEMM('N', 'N', b, p, p, 1.0, Xc, p, Q.data(), p, 0.0, Xp_.data() + x_off_[c], p);
            for (int q = 0; q < p; ++q) lambda_[col_off_[c] + q] = lam[q];
        }
        for (int c = 0; c < nb; ++c) sum_bp_ += static_cast<double>(S.dim(c)) * (col_off_[c + 1] - col_off_[c]);
    }

    int na() const { return na_; }
    double shift() const { return shift_; }
    const std::vector<double>& lambda() const { return lambda_; }

    /// W = X' V^T: config-space rows (n x nv, row stride ld) of the nv Lowdin-space vectors V
    /// (rows of na). Per block c: W[idx_c, :] = X'_c V[:, cols_c]^T (b x nv).
    void expand(int nv, int ld, const double* V, double* W, bool absolute = false) const {
        const int nb = S_.n_blocks();
        const int n_thr = max_threads();
        std::vector<double> T;
        for (int c = 0; c < nb; ++c)
            if (large(c, n_thr)) expand_block(c, nv, ld, V, W, T, absolute, true);
#pragma omp parallel
        {
            std::vector<double> Tl;
#pragma omp for schedule(dynamic, 4)
            for (int c = 0; c < nb; ++c)
                if (!large(c, n_thr)) expand_block(c, nv, ld, V, W, Tl, absolute, false);
        }
    }

    /// Y = A V for the nv vectors V (rows of na), Y the same layout (absolute: |A|-bound
    /// |X'|^T |H_x| |X'| |V| + |Lambda| |V|, V taken as |V|).
    /// Per block c: Y[:, cols_c] = Z[idx_c, :]^T X'_c, Z = H_x W; then Y += V Lambda.
    void apply(int nv, const double* V, double* Y, bool absolute = false) const {
        const int n = H_.n, nb = S_.n_blocks();
        timer_on("REKS: si_davidson_matvec");
        ++calls_by_width_[nv];
        if (H_.has_pairs()) csr_passes_ += (nv + SIHamiltonian::kChunk - 1) / SIHamiltonian::kChunk;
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
        // cache line); columns < nv written by expand / multiply.
        constexpr int kc = SIHamiltonian::kChunk;
        const int ld = (nv + kc - 1) / kc * kc;
        grow_rows(W_, ld, true);
        grow_rows(Z_, ld, false);
        double* const W = W_.data();
        double* const Z = Z_.data();
        expand(nv, ld, Vin, W, absolute);
        H_.multiply(nv, ld, W, Z, work_, S_.block_of.data(), absolute);
        const int n_thr = max_threads();
        std::vector<double> Zc;
        for (int c = 0; c < nb; ++c)
            if (large(c, n_thr)) project_block(c, nv, ld, Z, Y, Zc, absolute, true);
#pragma omp parallel
        {
            std::vector<double> Zl;
#pragma omp for schedule(dynamic, 4)
            for (int c = 0; c < nb; ++c)
                if (!large(c, n_thr)) project_block(c, nv, ld, Z, Y, Zl, absolute, false);
        }
#pragma omp parallel for collapse(2) schedule(static)
        for (int v = 0; v < nv; ++v)
            for (int q = 0; q < na_; ++q) {
                const size_t vq = static_cast<size_t>(v) * na_ + q;
                Y[vq] += (absolute ? std::abs(lambda_[q]) : lambda_[q]) * Vin[vq];
            }
        timer_off("REKS: si_davidson_matvec");
    }

    /// Number of apply calls per vector count nv.
    const std::map<int, long long>& calls_by_width() const { return calls_by_width_; }
    /// CSR passes of multiply over all apply calls: sum of ceil(nv / kChunk).
    long long csr_passes() const { return csr_passes_; }

    /// Length m of the longest addition chain into one component of the computed A v:
    /// m = (pairs touching one configuration) + (threads) + 2 b_max + 2.
    double chain_length() const {
        const int n = H_.n;
        const int n_thr = max_threads();
        std::vector<int> deg(n, 0);
        if (H_.has_pairs()) {
            // deg_i = sum_t part[t][i]: per-thread counts over the stored pairs (i, col), heap n_thr x n.
            std::vector<int> part(static_cast<size_t>(n_thr) * n, 0);
            const size_t* const row_ptr = H_.row_ptr.data();
            const int* const col = H_.col.data();
#pragma omp parallel num_threads(n_thr)
            {
                int tid = 0;
#ifdef _OPENMP
                tid = omp_get_thread_num();
#endif
                int* const d = part.data() + static_cast<size_t>(tid) * n;
#pragma omp for schedule(dynamic, 256)
                for (int i = 0; i < n; ++i) {
                    d[i] += static_cast<int>(row_ptr[i + 1] - row_ptr[i]);
                    for (size_t e = row_ptr[i]; e < row_ptr[i + 1]; ++e) ++d[col[e]];
                }
#pragma omp for schedule(static)
                for (int i = 0; i < n; ++i)
                    for (int t = 0; t < n_thr; ++t) deg[i] += part[static_cast<size_t>(t) * n + i];
            }
        }
        int deg_max = 0;
        for (int d : deg) deg_max = std::max(deg_max, d);
        int b_max = 0;
        for (int c = 0; c < S_.n_blocks(); ++c) b_max = std::max(b_max, S_.dim(c));
        return static_cast<double>(deg_max) + n_thr + 2.0 * b_max + 2.0;
    }

    /// A_PP = E_P^T A E_P (m x m row-major, m = |sel|) for the columns sel, ascending, each block's
    /// columns in sel a prefix of its columns, from the stored pairs without an apply:
    ///   A_PP = Lambda_P + Tm + Tm^T,  Tm = X'_P^T H_x^up X'_P,
    /// H_x^up the stored pair slots (one per pair) with block(i) != block(j), both in T = rows of the blocks
    /// holding sel columns. Per block c of T, rows i:
    ///   U_c[i, P(d)] = sum_j h_ij X'[j, P(d)],  d = block(j);   Tm[P(c), :] = X'_c[:, P(c)]^T U_c.
    /// t_rows = |T|.
    std::vector<double> sub_matrix(const std::vector<int>& sel, int& t_rows) const {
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
        if (H_.has_pairs()) {
            const size_t* const row_ptr = H_.row_ptr.data();
            const int* const col = H_.col.data();
            const double* const val = H_.val.data();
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
        std::vector<double> App(static_cast<size_t>(m) * m);
        for (int a = 0; a < m; ++a) {
            for (int b = 0; b < m; ++b)
                App[static_cast<size_t>(a) * m + b] = Tm[static_cast<size_t>(a) * m + b] + Tm[static_cast<size_t>(b) * m + a];
            App[static_cast<size_t>(a) * m + a] += lambda_[sel[a]];
        }
        return App;
    }

   private:
    using RowBuffer = std::vector<double, studio::DefaultInitAllocator<double>>;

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
            int t = 0;
#ifdef _OPENMP
            t = omp_get_thread_num();
#endif
            std::fill(p + static_cast<size_t>(first[t]) * ld, p + static_cast<size_t>(first[t + 1]) * ld, 0.0);
        }
    }

    /// Tile c of X' (absolute: of |X'|, built by apply before its first absolute use).
    const double* block_x(int c, bool absolute) const {
        return (absolute ? Xp_abs_.data() : Xp_.data()) + x_off_[c];
    }

    /// Block c (b configurations, p Lowdin columns) runs as one threaded BLAS call outside the
    /// OpenMP block loop when its product cost 2 b p nv exceeds the per-thread share of all
    /// blocks: b p n_thr > sum_c b_c p_c.
    bool large(int c, int n_thr) const {
        return static_cast<double>(S_.dim(c)) * (col_off_[c + 1] - col_off_[c]) * n_thr > sum_bp_;
    }

    /// W[idx_c, :] = X'_c V[:, cols_c]^T through the buffer T (b x nv), V rows of na, W rows of ld;
    /// zero rows for a block inside the S null space (p = 0). threaded: rows copied by a thread team.
    void expand_block(int c, int nv, int ld, const double* V, double* W, std::vector<double>& T, bool absolute,
                      bool threaded) const {
        const int b = S_.dim(c), p = col_off_[c + 1] - col_off_[c];
        const std::vector<int>& idx = S_.blocks[c];
        if (p == 0) {
            for (int i : idx) std::fill_n(W + static_cast<size_t>(i) * ld, nv, 0.0);
            return;
        }
        T.resize(static_cast<size_t>(b) * nv);
        C_DGEMM('N', 'T', b, nv, p, 1.0, const_cast<double*>(block_x(c, absolute)), p,
                const_cast<double*>(V) + col_off_[c], na_, 0.0, T.data(), nv);
#pragma omp parallel for schedule(static) if (threaded)
        for (int r = 0; r < b; ++r)
            std::copy_n(T.data() + static_cast<size_t>(r) * nv, nv, W + static_cast<size_t>(idx[r]) * ld);
    }

    /// Y[:, cols_c] = Z[idx_c, :]^T X'_c (nv x p) through the gathered rows Zc (b x nv), Z rows of
    /// ld, Y rows of na. threaded: rows gathered by a thread team.
    void project_block(int c, int nv, int ld, const double* Z, double* Y, std::vector<double>& Zc, bool absolute,
                       bool threaded) const {
        const int b = S_.dim(c), p = col_off_[c + 1] - col_off_[c];
        if (p == 0) return;
        const std::vector<int>& idx = S_.blocks[c];
        Zc.resize(static_cast<size_t>(b) * nv);
#pragma omp parallel for schedule(static) if (threaded)
        for (int r = 0; r < b; ++r)
            std::copy_n(Z + static_cast<size_t>(idx[r]) * ld, nv, Zc.data() + static_cast<size_t>(r) * nv);
        C_DGEMM('T', 'N', nv, p, b, 1.0, Zc.data(), nv, const_cast<double*>(block_x(c, absolute)), p, 0.0,
                Y + col_off_[c], na_);
    }

    const SIHamiltonian& H_;
    const BlockedMatrix& S_;
    double shift_ = 0.0;
    int na_ = 0;
    double sum_bp_ = 0.0;  // sum_c b_c p_c
    std::vector<int> col_off_;
    std::vector<size_t> x_off_;
    std::vector<double> Xp_;
    std::vector<double> lambda_;
    mutable SIHamiltonian::ScatterBuffers work_;      // multiply scatter buffers
    mutable RowBuffer W_, Z_;                         // config-space n x ld of apply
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
    using Buffer = std::vector<double, studio::DefaultInitAllocator<double>>;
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
///     a kept row with ||t_j|| < s_j / sqrt(2) (Daniel, Gragg, Kaufman, Stewart criterion): the kept
///     rows of P get P <- P - (P B^T) B, B = [V; K] (rows 0..m+|K|), and are renormalized.
int orthogonalize_new_rows(double* V, int m, int nt, int na) {
    if (nt == 0) return 0;
    timer_on("REKS: si_davidson_orth");
    double* const T = V + static_cast<size_t>(m) * na;
    auto row = [&](int j) { return T + static_cast<size_t>(j) * na; };
    // R <- R - (R B^T) B for the r rows R against the b rows B.
    auto project = [&](double* R, int r, const double* B, int b) {
        if (r == 0 || b == 0) return;
        std::vector<double> C(static_cast<size_t>(r) * b);
        C_DGEMM('N', 'T', r, b, na, 1.0, R, na, const_cast<double*>(B), na, 0.0, C.data(), b);
        C_DGEMM('N', 'N', r, na, b, -1.0, C.data(), b, const_cast<double*>(B), na, 1.0, R, na);
    };
    project(T, nt, V, m);
    project(T, nt, V, m);
    std::vector<double> s(nt);
    for (int j = 0; j < nt; ++j) s[j] = norm2(row(j), na);
    const int p = std::max(1, static_cast<int>(std::lround(std::sqrt(static_cast<double>(nt)))));
    int kept = 0;
    for (int j0 = 0; j0 < nt; j0 += p) {
        const int j1 = std::min(nt, j0 + p);
        project(row(j0), j1 - j0, T, kept);
        project(row(j0), j1 - j0, T, kept);
        const int k0 = kept;
        bool reorth = false;
        for (int j = j0; j < j1; ++j) {
            double* const t = row(j);
            const double r = orthogonalize(t, row(k0), kept - k0, na);
            if (r < kLinDep) continue;
            if (r < s[j] / std::sqrt(2.0)) reorth = true;
            C_DSCAL(na, 1.0 / r, t, 1);
            if (kept != j) std::copy_n(t, na, row(kept));
            ++kept;
        }
        if (reorth) {
            project(row(k0), kept - k0, V, m + k0);
            for (int j = k0; j < kept; ++j) C_DSCAL(na, 1.0 / norm2(row(j), na), row(j), 1);
        }
    }
    timer_off("REKS: si_davidson_orth");
    return kept;
}

/// Orthonormal rows Q from the n rows of length len in `rows`, in order: b_j / ||b_j||, CGS2
/// against the rows kept so far, rows with ||t|| < kLinDep after it dropped. T (optional):
/// coefficient rows with Q = T B, T_j = (e_j / ||b_j|| - T^T c) / ||t||, c the projections of
/// orthogonalize. Returns the number of rows of Q.
int orthonormal_rows(const std::vector<double>& rows, int n, int len, std::vector<double>& Q,
                     std::vector<double>* T) {
    Q.clear();
    if (T) T->clear();
    int m = 0;
    std::vector<double> t(len), tc(T ? n : 0), coef(T ? n : 0);
    for (int j = 0; j < n; ++j) {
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

/// Cut n through the ascending ev[0..len): from n0, +1 while ev[n] - ev[n - 1] <= tol and n < cap, then -1 while
/// that gap holds and n > lo; a degen_tol cluster is never split unless it reaches cap.
int cluster_cut(const std::vector<double>& ev, int len, int n0, int cap, int lo, double tol) {
    auto in_cluster = [&](int l) { return l < len && ev[l] - ev[l - 1] <= tol; };
    int n = n0;
    while (in_cluster(n) && n < cap) ++n;
    while (n > lo && in_cluster(n)) --n;
    return n;
}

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
//   Olsen correction (Olsen, J.; Jorgensen, P.; Simons, J. Chem. Phys. Lett. 1990, 169, 463)
//   with the P-space preconditioner M = g(theta_j - K)^-1, K = A_PP (+) Lambda_QQ,
//   g(d) = d with |d| raised to kDenomFloor:
//     M = Z diag(1/g(theta_j - ev_l)) Z^T on P (one DGEMM pair over [r_P x_P] of all roots),
//     diag(1/g(theta_j - Lambda_q)) on Q,
//     t = M r - e M x,  e = (x^T M r)/(x^T M x)
//   the corrections, written into the free rows of V, are block-orthogonalized against V and among
//   themselves (orthogonalize_new_rows) and appended with A t in the same rows of AV.
// Space overflow (m + n_new > m_max = min(na, max(40, kSpaceFactor k_t))): GD+k collapse in
// coefficient space (Stathopoulos, A.; Saad, Y.; Wu, K. SIAM J. Sci. Comput. 1998, 19, 227;
// Stathopoulos, A. SIAM J. Sci. Comput. 2007, 29, 481):
//   keep rows in R^m, in order [y_l (l < n_keep), y_prev of the unconverged roots, c_rand],
//   n_keep = m_min = max(k_t, 2 m_max / 5) (Stathopoulos, A.; McCombs, J. R. ACM Trans. Math. Softw.
//   2010, 37, 21), raised through a degen_tol cluster of G's eigenvalues while the rows fit with
//   y_prev, then lowered below it, not below k;
//   CGS2 -> C (m_keep x m, orthonormal rows);  V <- C V,  AV <- C AV,  G <- C G C^T,  y <- C y,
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
    const double gamma_op = gamma_n(A.chain_length());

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
    // P space of the preconditioner and the start basis: p_cols = the mp lowest-Lambda columns
    // ((Lambda_q, q) order), ascending; A_PP = p_vecs diag(p_ev) p_vecs^T (p_vecs mp x mp
    // row-major, column l the eigenvector of p_ev[l]); Q = the other columns.
    std::vector<int> p_cols;
    std::vector<double> p_ev, p_vecs;
    // v = column l of p_vecs embedded on the P columns (zero elsewhere).
    auto embed_p = [&](int l, double* v) {
        const int mp = static_cast<int>(p_cols.size());
        std::fill_n(v, na, 0.0);
        for (int a = 0; a < mp; ++a) v[p_cols[a]] = p_vecs[static_cast<size_t>(a) * mp + l];
    };
    int t_rows = 0;  // configurations of the blocks holding P columns (rows read by sub_matrix)
    if (m_max == na) {
        set_full_space();
    } else {
        std::vector<int>& sel = p_cols;
        sel.resize(na);
        for (int q = 0; q < na; ++q) sel[q] = q;
        const int mp = std::min(na, std::max(8 * k_t, kPSpace));
        std::partial_sort(sel.begin(), sel.begin() + mp, sel.end(),
                          [&](int a, int b) { return lambda[a] < lambda[b] || (lambda[a] == lambda[b] && a < b); });
        sel.resize(mp);
        std::sort(sel.begin(), sel.end());
        timer_on("REKS: si_davidson_psub");
        std::vector<double> App = A.sub_matrix(sel, t_rows);
        timer_off("REKS: si_davidson_psub");
        timer_on("REKS: si_davidson_peig");
        lapack_diagonalize_consume(std::move(App), mp, p_ev, p_vecs);
        timer_off("REKS: si_davidson_peig");
        // Start basis [Z_0 on P; u]; c_rand = V u.
        const int m0 = cluster_cut(p_ev, mp, k_t, std::min(m_max - 1, mp), k_t, set.degen_tol);
        for (int j = 0; j < m0; ++j) embed_p(j, sp.V(j));
        std::mt19937_64 gen(kRandomSeed);
        std::uniform_real_distribution<double> uni(-1.0, 1.0);
        std::vector<double> u(na, 0.0);
        for (int q : window) u[q] = uni(gen) / guarded(p_ev[0] - lambda[q]);
        const double nu = norm2(u.data(), na);
        int n_t = m0;
        if (nu > 0.0) {
            for (int q = 0; q < na; ++q) sp.V(m0)[q] = u[q] / nu;
            ++n_t;
        }
        const int kept = orthogonalize_new_rows(sp.V(), 0, n_t, na);
        apply_rows(sp.V(), kept, sp.AV());
        sp.set_rows(kept);
        if (kept > m0) {  // otherwise u lies in the span of V0
            c_rand.resize(kept);
            C_DGEMV('N', kept, na, 1.0, sp.V(), na, u.data(), 1, 0.0, c_rand.data(), 1);
        }
    }

    // Yr: Ritz coefficients y_j in the current V (k x m rows); Yprev: y_prev of the roots
    // prev_unconv (rows of length m).
    // Yall: eigenvectors of G of the last Ritz step (m x m row-major, column l for G_evals[l]).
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

    auto ritz = [&](std::vector<double>& G_evals) {
        const int m = sp.m();
        std::vector<double> G(sp.gram());
        symmetrize(G, m);
        std::vector<double>& Y = Yall;
        lapack_diagonalize_consume(std::move(G), m, G_evals, Y);
        const int k = std::min(k_t, m);
        Xr.resize(static_cast<size_t>(k) * na);
        AXr.resize(static_cast<size_t>(k) * na);
        C_DGEMM('T', 'N', k, na, m, 1.0, Y.data(), m, sp.V(), na, 0.0, Xr.data(), na);
        C_DGEMM('T', 'N', k, na, m, 1.0, Y.data(), m, sp.AV(), na, 0.0, AXr.data(), na);
        Yr.resize(static_cast<size_t>(k) * m);
        for (int j = 0; j < k; ++j)
            for (int a = 0; a < m; ++a) Yr[static_cast<size_t>(j) * m + a] = Y[static_cast<size_t>(a) * m + j];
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
        // Explicit A X (residuals, restart basis) and |A| |X| (phi).
        ver_AB.resize(static_cast<size_t>(k) * na);
        apply_rows(Xr.data(), k, ver_AB.data());
        residuals(ver_AB);
        std::vector<double> B_abs(static_cast<size_t>(k) * na);
        A.apply(k, Xr.data(), B_abs.data(), true);
        out.matvecs += k;
        const double gamma_sub = gamma_n(static_cast<double>(sp.m()));
        bool ok = (k == k_t);
        for (int j = 0; j < k; ++j) {
            phi[j] = gamma_op * (norm2(B_abs.data() + static_cast<size_t>(j) * na, na) + std::abs(theta[j])) +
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

        // Verification outcome: converged, k_t grown (a cluster at the edge of the computed
        // set), or failed.
        enum class Check { Converged, Grown, Failed };
        auto try_finish = [&]() -> Check {
            if (!verify()) return Check::Failed;
            if (k_t < na && theta[k_t - 1] - theta[n_vec - 1] <= set.degen_tol) {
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

        // Olsen corrections for the roots above tol, one normalized row per root in the free rows
        // m.. of V (zero rows dropped), then block CGS2 against V and among themselves.
        std::vector<int> unconv;
        for (int j = 0; j < k; ++j)
            if (res[j] > set.tol) unconv.push_back(j);
        const int n_unc = static_cast<int>(unconv.size());
        double* const news = sp.V(sp.m());
        std::vector<char> nonzero(n_unc);
        timer_on("REKS: si_davidson_correction");
        const int mp = static_cast<int>(p_cols.size());
        // P part over all roots, B (mp x 2 n_unc), columns 2u, 2u + 1 = r_P, x_P of root unconv[u]:
        // B <- Z D Z^T B (Z = p_vecs),
        // D_u = diag(1/g(theta_j - p_ev_l)) on columns 2u, 2u + 1; its columns replace the P
        // columns of M r, M x.
        const int nbp = 2 * n_unc;
        std::vector<double> BP(static_cast<size_t>(mp) * nbp), CP(BP.size());
        if (mp > 0 && n_unc > 0) {
#pragma omp parallel for schedule(static)
            for (int a = 0; a < mp; ++a) {
                const int q = p_cols[a];
                for (int u = 0; u < n_unc; ++u) {
                    const int j = unconv[u];
                    const double xq = Xr[static_cast<size_t>(j) * na + q];
                    BP[static_cast<size_t>(a) * nbp + 2 * u] = AXr[static_cast<size_t>(j) * na + q] - theta[j] * xq;
                    BP[static_cast<size_t>(a) * nbp + 2 * u + 1] = xq;
                }
            }
            double* const Y = p_vecs.data();
            C_DGEMM('T', 'N', mp, nbp, mp, 1.0, Y, mp, BP.data(), nbp, 0.0, CP.data(), nbp);
#pragma omp parallel for schedule(static)
            for (int l = 0; l < mp; ++l)
                for (int u = 0; u < n_unc; ++u) {
                    const double d = 1.0 / guarded(theta[unconv[u]] - p_ev[l]);
                    CP[static_cast<size_t>(l) * nbp + 2 * u] *= d;
                    CP[static_cast<size_t>(l) * nbp + 2 * u + 1] *= d;
                }
            C_DGEMM('N', 'N', mp, nbp, mp, 1.0, Y, mp, CP.data(), nbp, 0.0, BP.data(), nbp);
        }
#pragma omp parallel
        {
            std::vector<double> Px;
#pragma omp for schedule(static)
            for (int u = 0; u < n_unc; ++u) {
                Px.resize(na);
                const int j = unconv[u];
                const double* x = Xr.data() + static_cast<size_t>(j) * na;
                const double* ax = AXr.data() + static_cast<size_t>(j) * na;
                double* const t = news + static_cast<size_t>(u) * na;
                // Diagonal on all columns, then the P columns overwritten by M r, M x.
                for (int q = 0; q < na; ++q) {
                    const double p = 1.0 / guarded(theta[j] - lambda[q]);
                    t[q] = p * (ax[q] - theta[j] * x[q]);
                    Px[q] = p * x[q];
                }
                for (int a = 0; a < mp; ++a) {
                    t[p_cols[a]] = BP[static_cast<size_t>(a) * nbp + 2 * u];
                    Px[p_cols[a]] = BP[static_cast<size_t>(a) * nbp + 2 * u + 1];
                }
                double xPr = 0.0, xPx = 0.0, pxn = 0.0;
                for (int q = 0; q < na; ++q) {
                    xPr += x[q] * t[q];
                    xPx += x[q] * Px[q];
                    pxn += Px[q] * Px[q];
                }
                if (std::abs(xPx) >= 1e-12 * std::sqrt(pxn)) {
                    const double e = xPr / xPx;
                    for (int q = 0; q < na; ++q) t[q] -= e * Px[q];
                }
                const double nt = norm2(t, na);
                nonzero[u] = nt != 0.0;
                if (nt != 0.0)
                    for (int q = 0; q < na; ++q) t[q] /= nt;
            }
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
            timer_on("REKS: si_davidson_collapse");
            ++out.collapses;
            ++n_since_rebuild;
            const int m = sp.m();
            const int n_r = c_rand.empty() ? 0 : 1;
            const int n_fit = m_max - n_new - n_r;
            const int n_ritz = std::max(k, n_fit - static_cast<int>(prev_unconv.size()));
            const int n_keep = cluster_cut(G_evals, m, std::min(min_space(), n_ritz), n_ritz, k, set.degen_tol);
            std::vector<double> rows(static_cast<size_t>(n_keep) * m);
            for (int l = 0; l < n_keep; ++l)
                for (int a = 0; a < m; ++a) rows[static_cast<size_t>(l) * m + a] = Yall[static_cast<size_t>(a) * m + l];
            const int room = n_fit - n_keep;
            for (size_t u = 0; u < prev_unconv.size() && static_cast<int>(u) < room; ++u)
                rows.insert(rows.end(), Yprev.begin() + static_cast<size_t>(u) * m,
                            Yprev.begin() + static_cast<size_t>(u + 1) * m);
            rows.insert(rows.end(), c_rand.begin(), c_rand.end());
            std::vector<double> C;
            const int m_keep = orthonormal_rows(rows, static_cast<int>(rows.size() / m), m, C, nullptr);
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

    // Output: theta + shift, config-space vectors c = X' x for the first n_vec roots,
    // each signed so that its largest |component| (lowest index on ties) is positive.
    out.energies.resize(k_t);
    for (int j = 0; j < k_t; ++j) out.energies[j] = theta[j] + A.shift();
    out.n_vec = n_vec;
    std::vector<double> W(static_cast<size_t>(n) * n_vec);
    A.expand(n_vec, n_vec, Xr.data(), W.data());
    out.coeffs.assign(static_cast<size_t>(n_vec) * n, 0.0);
#pragma omp parallel for schedule(static)
    for (int j = 0; j < n_vec; ++j) {
        int i_max = 0;
        for (int i = 1; i < n; ++i)
            if (std::abs(W[static_cast<size_t>(i) * n_vec + j]) > std::abs(W[static_cast<size_t>(i_max) * n_vec + j])) i_max = i;
        const double sgn = W[static_cast<size_t>(i_max) * n_vec + j] < 0.0 ? -1.0 : 1.0;
        for (int i = 0; i < n; ++i) out.coeffs[static_cast<size_t>(j) * n + i] = sgn * W[static_cast<size_t>(i) * n_vec + j];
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
                            p_cols.size(), t_rows);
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

}  // namespace si
}  // namespace reks
}  // namespace psi
