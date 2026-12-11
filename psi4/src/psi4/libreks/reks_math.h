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

#ifndef REKS_MATH_H
#define REKS_MATH_H

/// @file reks_math.h
/// @brief Pure math primitives for REKS(N,M): symmetric and generalized (Lowdin)
/// eigensolvers; the f(x) interpolant via reks_interp.h. All functions inline.

#include <vector>
#include <cmath>
#include <string>
#include "reks_interp.h"
#include "reks_si_types.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libqt/qt.h"
#include <algorithm>
#include <climits>
#include <utility>
#include <limits>

namespace psi {
namespace reks {

/// Unit roundoff of double, u = eps / 2.
constexpr double kUnitRoundoff = 0.5 * std::numeric_limits<double>::epsilon();

/// Running error bound of E = sum_k t_k summed in order (Higham 2002, Sec. 3.3):
///   R = sum_k [ |s_k| + a_k ],  s_k the partial sums, a_k the rounding weight of t_k;
///   |fl(E) - E| <= u R.
struct RunningSum {
    double E = 0.0, R = 0.0;
    void add(double t, double a) {
        E += t;
        R += std::abs(E) + a;
    }
    double bound() const { return kUnitRoundoff * R; }
};

/// Numerical thresholds for FON optimization and convergence checks.
namespace constants {
constexpr double ENERGY_THRESHOLD = 1e-10;
constexpr double FON_THRESHOLD = 1e-10;

/// FON box-constraint slack: FON clamped to [eps, 2-eps]. 0.0 = full [0,2] box.
constexpr double FON_BOUNDARY_EPS = 0.0;

/// Sentinel energy (Hartree) of the SI roots that are not states: the null-space
/// directions of S and the ghost roots above SI_GHOST_WINDOW.
constexpr double SI_SENTINEL_ENERGY = 1e11;

/// Ghost window (Hartree) above the lowest SI root: a root that far above the manifold
/// is the ghost of a nearly dependent configuration (overlap eigenvalue s just above the
/// overlap cutoff sigma, energy ~ c^T H c / s). The direction stays in the variational
/// space; only its root is demoted to the sentinel tail.
constexpr double SI_GHOST_WINDOW = 100.0;
}  // namespace constants

/// Index of the symmetric pair (p, q), p <= q, of nact orbitals in the row-major upper
/// triangle: p nact - p (p - 1) / 2 + (q - p).
inline int pair_index(int p, int q, int nact) { return p * nact - p * (p - 1) / 2 + (q - p); }

/// Number of symmetric pairs (p, q), p <= q, of nact orbitals: nact (nact + 1) / 2.
inline int packed_pair_count(int nact) { return nact * (nact + 1) / 2; }

/// Symmetric n x n block A (row-major) of the span coordinates v: A_pq = A_qp = v[pair_index(p, q, n) * stride].
inline void span_to_block(const double* v, int stride, int n, double* A) {
    size_t b = 0;
    for (int p = 0; p < n; ++p)
        for (int q = p; q < n; ++q, ++b) {
            const double x = v[b * stride];
            A[static_cast<size_t>(p) * n + q] = x;
            A[static_cast<size_t>(q) * n + p] = x;
        }
}

/// Span coordinates of a symmetric n x n block A (row-major): v[pair_index(p, q, n) * stride] = A_pq, p <= q.
inline void block_to_span(const double* A, int n, double* v, int stride) {
    size_t b = 0;
    for (int p = 0; p < n; ++p)
        for (int q = p; q < n; ++q, ++b) v[b * stride] = A[static_cast<size_t>(p) * n + q];
}

/// Stable permutation ordering occ[0..width-1] non-increasing:
/// occ[perm[0]] >= occ[perm[1]] >= ... >= occ[perm[width-1]], ties keeping their
/// original index order; non-decreasing instead when ascending is true.
inline std::vector<int> descending_perm(const double* occ, int width, bool ascending = false) {
    std::vector<int> perm(width);
    for (int i = 0; i < width; ++i) perm[i] = i;
    std::stable_sort(perm.begin(), perm.end(),
                     [occ, ascending](int a, int b) { return ascending ? occ[a] < occ[b] : occ[a] > occ[b]; });
    return perm;
}

/// Reorder the leading width entries of a in place: a[k] <- a_old[perm[k]]. perm must
/// be a permutation of {0,...,width-1}.
inline void apply_perm(double* a, const std::vector<int>& perm, int width) {
    std::vector<double> tmp(width);
    for (int k = 0; k < width; ++k) tmp[k] = a[perm[k]];
    for (int k = 0; k < width; ++k) a[k] = tmp[k];
}

/// Sign of the vector x[0..n): x <- -x when its leading component x_l is negative,
///   l = min { i : |x_i| >= (1 - sqrt(eps)) max_j |x_j| }.
/// Magnitudes within the relative window sqrt(eps) are ties, resolved by the lowest index: an eigenvector
/// is fixed only to the square root of the precision of its eigenvalue, so components equal by symmetry
/// differ by rounding below sqrt(eps) and their order is not a property of the state.
inline void orient_by_largest(double* x, int n) {
    double x_max = 0.0;
    for (int i = 0; i < n; ++i) x_max = std::max(x_max, std::abs(x[i]));
    const double lead = (1.0 - std::sqrt(std::numeric_limits<double>::epsilon())) * x_max;
    int l = 0;
    while (l < n && std::abs(x[l]) < lead) ++l;
    if (l < n && x[l] < 0.0)
        for (int i = 0; i < n; ++i) x[i] = -x[i];
}

/// Outcome of one symmetric LAPACK eigensolve: info of the routine that ran (0 = success).
struct EigenStatus {
    int info = 0;
    const char* routine = "";
};

/// Throws PSIEXCEPTION when status reports a LAPACK failure.
inline void throw_on_lapack_failure(const EigenStatus& status) {
    if (status.info != 0)
        throw PSIEXCEPTION("reks: " + std::string(status.routine) + " failed, info=" +
                           std::to_string(status.info));
}

inline EigenStatus lapack_diagonalize_consume_status(std::vector<double>&& a, int n,
                                                     std::vector<double>& eigenvalues,
                                                     std::vector<double>& eigenvectors);

/// Orthonormal basis Q (column-major, ld = number of rows) in its leading m columns.
struct OvRangeBasis {
    std::vector<double> Q;
    int m = 0;
};

/// Orthonormal basis of the column range of A (column-major nr x nc, ld = nr): column-pivoted
/// Householder QR, rank m = count of leading |R_kk| above tol(|R_00|). A is overwritten (moved into out.Q).
template <typename Tol>
inline OvRangeBasis range_basis(std::vector<double> A, int nr, int nc, Tol&& tol) {
    OvRangeBasis out;
    out.Q = std::move(A);
    const int kmax = std::min(nr, nc);
    if (kmax == 0) return out;

    std::vector<int> jpvt(nc, 0);
    std::vector<double> tau(kmax);
    double wkopt = 0.0;
    C_DGEQP3(nr, nc, out.Q.data(), nr, jpvt.data(), tau.data(), &wkopt, -1);
    int lwork = std::max(1, static_cast<int>(wkopt));
    std::vector<double> work(lwork);
    C_DGEQP3(nr, nc, out.Q.data(), nr, jpvt.data(), tau.data(), work.data(), lwork);

    const double t = tol(std::abs(out.Q[0]));
    while (out.m < kmax && std::abs(out.Q[static_cast<size_t>(out.m) * nr + out.m]) > t) ++out.m;

    if (out.m > 0) {
        C_DORGQR(nr, out.m, out.m, out.Q.data(), nr, tau.data(), &wkopt, -1);
        lwork = std::max(1, static_cast<int>(wkopt));
        work.resize(lwork);
        C_DORGQR(nr, out.m, out.m, out.Q.data(), nr, tau.data(), work.data(), lwork);
    }
    return out;
}

/// range_basis of B^T (nv x no), B = M[0:no, no:no+nv] the occupied-virtual block of a
/// row-major matrix with row pointers Mp; tolerance max(1e-12, 1e-12 |R_00| sqrt(nv)).
inline OvRangeBasis ov_range_basis(const double* const* Mp, int no, int nv) {
    std::vector<double> Bt(static_cast<size_t>(nv) * no);
    for (int o = 0; o < no; ++o)
        for (int v = 0; v < nv; ++v) Bt[static_cast<size_t>(o) * nv + v] = Mp[o][no + v];
    return range_basis(std::move(Bt), nv, no, [nv](double r00) {
        return std::max(1e-12, 1e-12 * r00 * std::sqrt(static_cast<double>(nv)));
    });
}

/// Diagonalize a real symmetric matrix stored by its blocks. Each block's eigenvectors,
/// zero outside the block, are eigenvectors of the whole matrix, so blocks solve
/// independently at cost sum(b^3) instead of n^3. A partition coarser than the nonzeros
/// only merges blocks and stays correct. Eigenvalues come out ascending as from
/// lapack_diagonalize; the eigenvectors keep their block form.
inline void lapack_diagonalize_blocked(const BlockedMatrix& A,
                                       std::vector<double>& eigenvalues,
                                       BlockedEigenvectors& eigenvectors) {
    const std::vector<std::vector<int>>& comps = A.blocks;
    const int n  = A.n;
    const int nb = static_cast<int>(comps.size());
    eigenvalues.assign(n, 0.0);
    eigenvectors.block_of.assign(n, 0);
    eigenvectors.local_col.assign(n, 0);
    eigenvectors.off.assign(std::max(nb, 1) + 1, 0);
    for (int c = 0; c < nb; ++c)
        eigenvectors.off[c + 1] = eigenvectors.off[c] + comps[c].size() * comps[c].size();
    eigenvectors.data.assign(eigenvectors.off[std::max(nb, 0)], 0.0);
    if (n == 0) return;

    // Components are independent eigenproblems writing disjoint slices; block sizes span
    // orders of magnitude, hence dynamic scheduling. A LAPACK failure is recorded per block
    // and thrown after the parallel region.
    std::vector<int> eval_off(nb + 1, 0);
    for (int c = 0; c < nb; ++c) eval_off[c + 1] = eval_off[c] + static_cast<int>(comps[c].size());
    std::vector<double> blk_evals(n, 0.0);
    std::vector<EigenStatus> blk_status(nb);
#pragma omp parallel
    {
        std::vector<double> c_evals, c_evecs;
#pragma omp for schedule(dynamic, 1)
        for (int c = 0; c < nb; ++c) {
            const int b = static_cast<int>(comps[c].size());
            double* const dst = eigenvectors.data.data() + eigenvectors.off[c];
            if (b == 1) {
                // 1x1 block: the entry is the eigenvalue, the eigenvector is 1.
                dst[0] = 1.0;
                blk_evals[eval_off[c]] = A.tile(c)[0];
                continue;
            }
            blk_status[c] = lapack_diagonalize_consume_status(
                std::vector<double>(A.tile(c), A.tile(c) + static_cast<size_t>(b) * b), b, c_evals, c_evecs);
            if (blk_status[c].info != 0) continue;
            std::copy(c_evecs.begin(), c_evecs.end(), dst);
            std::copy(c_evals.begin(), c_evals.end(), blk_evals.begin() + eval_off[c]);
        }
    }
    for (const EigenStatus& status : blk_status) throw_on_lapack_failure(status);

    // Order all eigenpairs by eigenvalue as LAPACK would.
    std::vector<std::pair<double, std::pair<int, int>>> order;  // (eigenvalue, (comp, local col))
    order.reserve(n);
    for (int c = 0; c < nb; ++c)
        for (int q = 0; q < static_cast<int>(comps[c].size()); ++q)
            order.emplace_back(blk_evals[eval_off[c] + q], std::make_pair(c, q));
    // stable: ties keep deterministic (component, column) order.
    std::stable_sort(order.begin(), order.end(),
                     [](const auto& a, const auto& b) { return a.first < b.first; });

    for (int col = 0; col < n; ++col) {
        eigenvalues[col] = order[col].first;
        eigenvectors.block_of[col]  = order[col].second.first;
        eigenvectors.local_col[col] = order[col].second.second;
    }
}

/// Diagonalize a real symmetric matrix via LAPACK C_DSYEVD (divide and conquer) in place in `a`
/// (row-major n x n; symmetric, so no transpose). Eigenvalues ascending; on return
/// a[j*n + i] = i-th component of the j-th eigenvector (row j of a). A LAPACK failure is returned,
/// the outputs are then unspecified.
inline EigenStatus lapack_eigenvector_rows_status(std::vector<double>& a, int n,
                                                  std::vector<double>& eigenvalues) {
    eigenvalues.assign(n, 0.0);
    if (n == 0) return {};

    // DSYEVD workspace 2n^2 + 6n + 1 must fit the 32-bit int lwork; otherwise DSYEV (3n - 1).
    const long long lwork_dc = 1 + 6LL * n + 2LL * n * n;
    const bool use_divide_conquer = lwork_dc <= static_cast<long long>(INT_MAX);

    if (use_divide_conquer) {
        double wkopt = 0.0;
        int iwkopt = 0;
        C_DSYEVD('V', 'U', n, a.data(), n, eigenvalues.data(), &wkopt, -1, &iwkopt, -1);
        int lwork  = std::max(static_cast<int>(lwork_dc), static_cast<int>(wkopt));
        int liwork = std::max(3 + 5 * n, iwkopt);
        std::vector<double> work(lwork);
        std::vector<int>    iwork(liwork);
        const int info = C_DSYEVD('V', 'U', n, a.data(), n, eigenvalues.data(), work.data(), lwork,
                                  iwork.data(), liwork);
        return {info, "C_DSYEVD"};
    }
    double wkopt = 0.0;
    C_DSYEV('V', 'U', n, a.data(), n, eigenvalues.data(), &wkopt, -1);
    int lwork = std::max(3 * n - 1, static_cast<int>(wkopt));
    std::vector<double> work(lwork);
    const int info = C_DSYEV('V', 'U', n, a.data(), n, eigenvalues.data(), work.data(), lwork);
    return {info, "C_DSYEV"};
}

/// lapack_eigenvector_rows_status that throws PSIEXCEPTION on LAPACK failure.
inline void lapack_eigenvector_rows(std::vector<double>& a, int n, std::vector<double>& eigenvalues) {
    throw_on_lapack_failure(lapack_eigenvector_rows_status(a, n, eigenvalues));
}

/// lapack_eigenvector_rows_status on the buffer `a`, which it overwrites and frees.
/// Eigenvalues ascending; eigenvectors[i*n + j] = i-th component of the j-th eigenvector.
/// Safe inside an OpenMP region: a LAPACK failure is returned, not thrown.
inline EigenStatus lapack_diagonalize_consume_status(std::vector<double>&& a, int n,
                                                     std::vector<double>& eigenvalues,
                                                     std::vector<double>& eigenvectors) {
    eigenvectors.assign(static_cast<size_t>(n) * static_cast<size_t>(n), 0.0);
    const EigenStatus status = lapack_eigenvector_rows_status(a, n, eigenvalues);
    if (n == 0 || status.info != 0) return status;
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i) {
        double* const row_i = eigenvectors.data() + static_cast<size_t>(i) * n;
        const double* const col_i = a.data() + i;
        for (int j = 0; j < n; ++j) row_i[j] = col_i[static_cast<size_t>(j) * n];
    }
    std::vector<double>().swap(a);
    return status;
}

/// lapack_diagonalize_consume_status that throws PSIEXCEPTION on LAPACK failure.
inline void lapack_diagonalize_consume(std::vector<double>&& a, int n,
                                       std::vector<double>& eigenvalues,
                                       std::vector<double>& eigenvectors) {
    throw_on_lapack_failure(lapack_diagonalize_consume_status(std::move(a), n, eigenvalues, eigenvectors));
}

/// lapack_diagonalize_consume on a copy of A; A is not modified.
inline void lapack_diagonalize(const double* A, int n,
                               std::vector<double>& eigenvalues,
                               std::vector<double>& eigenvectors) {
    lapack_diagonalize_consume(std::vector<double>(A, A + static_cast<size_t>(n) * static_cast<size_t>(n)),
                               n, eigenvalues, eigenvectors);
}

/// s = -sum_i gt[i] / d_i V[:, i], d_i = denom(lambda[i]) (d_i = 0 drops mode i), gt = V^T g,
/// V row-major eigenvectors from lapack_diagonalize.
template <class Denom>
inline void eigen_step(const std::vector<double>& gt, const std::vector<double>& lambda,
                       const std::vector<double>& V, int N, Denom&& denom, double* step) {
    std::vector<double> coeff(N);
    for (int i = 0; i < N; ++i) {
        const double d = denom(lambda[i]);
        coeff[i] = (d != 0.0) ? -gt[i] / d : 0.0;
    }
    // s = V coeff (transa='N': eigenvector i is column i of row-major V).
    C_DGEMV('N', N, N, 1.0, const_cast<double*>(V.data()), N, coeff.data(), 1, 0.0, step, 1);
}

/// M[j][i] = sign M[i][j] for i < j < n (sign = 1 symmetric, -1 skew), in 64 x 64 tiles so the
/// transposed writes stay inside one tile's cache lines.
inline void mirror_upper_to_lower(double** M, int n, double sign = 1.0) {
    constexpr int kTile = 64;
    for (int i0 = 0; i0 < n; i0 += kTile) {
        const int i1 = std::min(i0 + kTile, n);
        for (int j0 = i0; j0 < n; j0 += kTile) {
            const int j1 = std::min(j0 + kTile, n);
            for (int i = i0; i < i1; ++i)
                for (int j = std::max(j0, i + 1); j < j1; ++j) M[j][i] = sign * M[i][j];
        }
    }
}

/// Canonical orthonormal basis of the span of columns [c0, c0 + m) of V (n x n, row-major,
/// V[i*n + c] = component i of vector c), overwritten in place. With P' the projector onto the
/// part of the span not yet covered, the next vector is P' e_j / |P' e_j| for the first j with
/// |P' e_j|^2 >= 0.5 / n (exists: sum_j |P' e_j|^2 = rank P' >= 1), so its component j is
/// positive. The result depends on the span alone, not on the basis or phases of the input.
inline void canonical_span(std::vector<double>& V, int n, int c0, int m) {
    std::vector<double> P(static_cast<size_t>(n) * n, 0.0);
    for (int i = 0; i < n; ++i)
        for (int k = 0; k < n; ++k) {
            double s = 0.0;
            for (int c = c0; c < c0 + m; ++c) s += V[static_cast<size_t>(i) * n + c] * V[static_cast<size_t>(k) * n + c];
            P[static_cast<size_t>(i) * n + k] = s;
        }
    const double floor = 0.5 / n;
    std::vector<double> u(n);
    int c = c0;
    for (int j = 0; j < n && c < c0 + m; ++j) {
        double w2 = 0.0;
        for (int i = 0; i < n; ++i) w2 += P[static_cast<size_t>(i) * n + j] * P[static_cast<size_t>(i) * n + j];
        if (w2 < floor) continue;
        const double inv = 1.0 / std::sqrt(w2);
        for (int i = 0; i < n; ++i) u[i] = P[static_cast<size_t>(i) * n + j] * inv;
        for (int i = 0; i < n; ++i) V[static_cast<size_t>(i) * n + c] = u[i];
        for (int i = 0; i < n; ++i)
            for (int k = 0; k < n; ++k) P[static_cast<size_t>(i) * n + k] -= u[i] * u[k];
        ++c;
    }
}

/// Eigenvalue spacing below which eigenvectors are treated as one degenerate subspace.
inline constexpr double kDegenerateEigen = 1e-10;

/// Brings eigenvectors of lapack_diagonalize (ascending eigenvalues, row-major as there) to
/// canonical form: each run of eigenvalues with consecutive spacing < tol is one span,
/// replaced by canonical_span.
inline void canonical_eigenbasis(const std::vector<double>& eigenvalues, std::vector<double>& eigenvectors,
                                 int n, double tol) {
    for (int c0 = 0; c0 < n;) {
        int c1 = c0 + 1;
        while (c1 < n && eigenvalues[c1] - eigenvalues[c1 - 1] < tol) ++c1;
        canonical_span(eigenvectors, n, c0, c1 - c0);
        c0 = c1;
    }
}

/// Bordered constrained-least-squares DIIS coefficients (Pulay equations).
///
/// Solves  min_c c^T G c  s.t.  1^T c = 1,  G the error-Gram (G_ij = <e_i,e_j>),
/// dense m x m as G[i*m + j], via the (m+1) x (m+1) bordered system solved by C_DGESV:
///     [  0  -1^T ] [ l ]   [ -1 ]
///     [ -1   G   ] [ c ] = [  0 ]
/// l the Lagrange multiplier. c is sized m and c_norm_sq set on every path; false (c all-zero)
/// if the system is singular or m <= 0. Throws on an illegal DGESV argument.
///
/// Ref: Pulay, P. Chem. Phys. Lett. 1980, 73, 393; J. Comput. Chem. 1982, 3, 556.
inline bool diis_bordered_coefficients(const double* G, int m,
                                       std::vector<double>& c, double& c_norm_sq) {
    c.assign(std::max(m, 0), 0.0);
    c_norm_sq = 0.0;
    if (m <= 0) return false;
    if (m == 1) {  // constraint forces c = [1]
        c[0] = 1.0;
        c_norm_sq = 1.0;
        return true;
    }
    const int dim = m + 1;
    std::vector<double> A(static_cast<size_t>(dim) * dim, 0.0);
    std::vector<double> rhs(dim, 0.0);
    std::vector<int> ipiv(dim);

    for (int i = 1; i <= m; ++i) {
        A[i] = -1.0;                                  // row 0
        A[static_cast<size_t>(i) * dim] = -1.0;       // col 0
    }
    rhs[0] = -1.0;
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j)
            A[static_cast<size_t>(i + 1) * dim + (j + 1)] = G[static_cast<size_t>(i) * m + j];

    int info = C_DGESV(dim, 1, A.data(), dim, ipiv.data(), rhs.data(), dim);
    if (info < 0)
        throw PSIEXCEPTION("reks::diis_bordered_coefficients: C_DGESV illegal argument, "
                                 "info=" + std::to_string(info));
    if (info > 0) return false;

    for (int i = 0; i < m; ++i) {
        c[i] = rhs[i + 1];
        c_norm_sq += c[i] * c[i];
    }
    return true;
}

/// Pollock-Rebholz angle filter over the difference columns of a set of Pulay error vectors.
///
///   d_i     = e_i - e_a,  a = newest (anchor)
///   sigma_i = |orthogonal component of d_i vs span of newer surviving d| / |d_i|
///           = sin(angle to that span); drop e_i when sigma_i < angle_tol.
///
/// min |sum_i c_i e_i| s.t. sum_i c_i = 1 is min_g |e_a + sum_{i != a} g_i d_i|; the filter
/// bounds the angles between the column-normalised d_i (Pollock-Rebholz Alg. 2.4).
/// Swept newest-first (largest seq); the anchor is always kept. Before the angle test e_i is
/// dropped when
///   |e_i|^2 >= |e_a|^2 / stale_delta     (Chupin stale-drop), or
///   |d_i|^2 <= |e_a|^2 / coeff_norm_max  (short difference: its LS coefficient
///                                         |g_i| ~ |e_a| / |d_i| >= sqrt(coeff_norm_max)).
/// Survivors are returned in ascending physical-index order with co-sorted sigmas
/// (anchor sigma = +inf). Empty survivors signals a zero-norm anchor.
///
/// E: n row pointers, E[i] = e_i and err_size long; seq[i]: store sequence of slot i.
///
/// Ref: Pollock, S.; Rebholz, L. G. SIAM J. Sci. Comput. 2023, 45, A1571, Alg. 2.4
///      (angle filter); Chupin, M. et al. ESAIM: M2AN 2021, 55, 2785, Alg. 4 (stale-drop).
inline void diis_angle_filter(const double* const* E, const long* seq, int n, int err_size,
                              double angle_tol, double stale_delta, double coeff_norm_max,
                              std::vector<int>& survivors, std::vector<double>& sigmas,
                              std::vector<double>& q_scratch) {
    survivors.clear();
    sigmas.clear();
    if (n <= 0) return;

    std::vector<int> ord(n);
    for (int i = 0; i < n; ++i) ord[i] = i;
    std::sort(ord.begin(), ord.end(), [seq](int a, int b) { return seq[a] > seq[b]; });
    const int anchor = ord[0];

    // norm2[i] = |e_i|^2; enew2 is the anchor's, used by the stale-drop test below.
    std::vector<double> norm2(n);
    for (int i = 0; i < n; ++i) norm2[i] = C_DDOT(err_size, E[i], 1, E[i], 1);
    const double enew2 = norm2[anchor];

    // Orthonormal residuals of the kept differences, n x err_size, sized once so the row pointers
    // taken below stay valid as n_q grows; only the first n_q rows are ever written.
    q_scratch.resize(static_cast<size_t>(n) * err_size);
    std::vector<double>& Q = q_scratch;
    int n_q = 0;
    std::vector<double> r(err_size);
    for (int idx : ord) {
        const double enorm = std::sqrt(norm2[idx]);
        if (idx == anchor && !(enorm > 0.0)) {
            survivors.clear();
            sigmas.clear();
            return;
        }
        if (idx != anchor && !(enorm > 0.0)) continue;
        if (!survivors.empty() && stale_delta * enorm * enorm >= enew2) continue;  // Chupin stale-drop

        if (idx == anchor) {
            sigmas.push_back(std::numeric_limits<double>::infinity());
            survivors.push_back(idx);
            continue;
        }

        std::copy_n(E[idx], err_size, r.data());
        C_DAXPY(err_size, -1.0, E[anchor], 1, r.data(), 1);
        const double dnorm2 = C_DDOT(err_size, r.data(), 1, r.data(), 1);
        if (coeff_norm_max * dnorm2 <= enew2) continue;  // short-difference drop
        const double dnorm = std::sqrt(dnorm2);
        // Modified Gram-Schmidt: projections are subtracted from the running r one by one.
        for (int q = 0; q < n_q; ++q) {
            double* qk = Q.data() + static_cast<size_t>(q) * err_size;
            const double proj = C_DDOT(err_size, r.data(), 1, qk, 1);
            C_DAXPY(err_size, -proj, qk, 1, r.data(), 1);
        }
        // sqrt of the plain sum of squares, not C_DNRM2: the scaled recurrence returns
        // a slightly different value.
        const double rnorm = std::sqrt(C_DDOT(err_size, r.data(), 1, r.data(), 1));
        const double sigma = rnorm / dnorm;

        if (sigma >= angle_tol) {
            // Element-wise divide, not a C_DSCAL by the reciprocal: that would add a rounding.
            double* qnew = Q.data() + static_cast<size_t>(n_q) * err_size;
            for (int k = 0; k < err_size; ++k) qnew[k] = r[k] / rnorm;
            ++n_q;
            sigmas.push_back(sigma);
            survivors.push_back(idx);
        }
    }

    // Co-sort (survivors, sigmas) to ascending physical index.
    std::vector<int> perm(survivors.size());
    for (size_t i = 0; i < perm.size(); ++i) perm[i] = static_cast<int>(i);
    std::sort(perm.begin(), perm.end(),
              [&](int a, int b) { return survivors[a] < survivors[b]; });
    std::vector<int> s2(survivors.size());
    std::vector<double> g2(sigmas.size());
    for (size_t i = 0; i < perm.size(); ++i) {
        s2[i] = survivors[perm[i]];
        g2[i] = sigmas[perm[i]];
    }
    survivors.swap(s2);
    sigmas.swap(g2);
}

/// Constrained-least-squares DIIS coefficients by NULL-SPACE elimination on the residual
/// matrix F (columns = error vectors), solved via SVD (C_DGELSS): the solve conditions on
/// cond(F).
///
/// Solves  min_c || F_w c ||_2  s.t.  1^T c = 1,  F_w = F diag(w),  by eliminating the
/// constraint:
///   c0 = e_anchor (unit at column anchor);  Z = orthonormal basis of {z : 1^T z = 0}
///   (a fixed Householder from the all-ones vector);  c = c0 + Z y with y from the unconstrained
///   LS  min_y || (F_w Z) y - (-F_w c0) ||_2.  delta > 0 ridges via [F_w Z; delta I] over
///   [-F_w c0; 0] (augmented-LS Tikhonov). Truncation drops singular values with
///   sigma_k/sigma_max < svd_rcond.
///   Z orthonormal => |y| = |c - c0|: ridge and rank truncation pull c toward c0.
///
///   Fcol: column-major es x m (Fcol[a*es + k] = component k of survivor column a).
///   weights: size m COLUMN scale of F.
///   anchor: local column index setting c0 = e_anchor.
///   c_out: size-m coefficients (survivor-indexed); c_norm_sq = |c|^2.
///
/// Ref: Pollock, S.; Rebholz, L. G. SIAM J. Sci. Comput. 2023, 45, A1571, Thm. 3.1;
///      Golub, G. H.; Van Loan, C. F. Matrix Computations, 4th ed.; Johns Hopkins University
///      Press: Baltimore, 2013; constrained LS via null-space basis.
inline void diis_constrained_lstsq_svd(const double* Fcol, int es, int m,
                                       const double* weights, int anchor,
                                       double tikhonov_delta, double svd_rcond,
                                       std::vector<double>& c_out, double& c_norm_sq) {
    c_out.assign(m, 0.0);
    c_norm_sq = 0.0;
    if (m <= 0) return;
    if (m == 1) {  // single survivor: constraint forces c = [1].
        c_out[0] = 1.0;
        c_norm_sq = 1.0;
        return;
    }

    // Householder reflector mapping ones -> multiple of e1; its columns 1..m-1 form Z.
    const double alpha = std::sqrt(static_cast<double>(m));  // ||ones||
    std::vector<double> hv(m, 1.0);
    hv[0] = 1.0 + alpha;  // ones + sign(ones[0])*alpha*e1, sign = +1
    double vtv = 0.0;
    for (int i = 0; i < m; ++i) vtv += hv[i] * hv[i];
    auto Z = [&](int i, int t) {
        double e = (i == t + 1) ? 1.0 : 0.0;
        return e - 2.0 * hv[i] * hv[t + 1] / vtv;
    };

    const int ncol = m - 1;
    // Zt[t*m + a] = Z(a,t), independent of k; read in the A-build and c-reconstruction below.
    std::vector<double> Zt(static_cast<size_t>(m) * std::max(ncol, 0), 0.0);
    for (int t = 0; t < ncol; ++t)
        for (int a = 0; a < m; ++a) Zt[static_cast<size_t>(t) * m + a] = Z(a, t);

    const bool ridge = (tikhonov_delta > 0.0);
    const int la_m = ridge ? (es + ncol) : es;
    const int la_n = ncol;
    const int lda = la_m;
    const int ldb = std::max(la_m, la_n);

    // Zw[t*m + a] = weights[a] * Z(a,t); Zt itself stays unweighted for the
    // c reconstruction below.
    std::vector<double> Zw(static_cast<size_t>(m) * std::max(ncol, 0), 0.0);
    for (int t = 0; t < ncol; ++t)
        for (int a = 0; a < m; ++a)
            Zw[static_cast<size_t>(t) * m + a] = weights[a] * Zt[static_cast<size_t>(t) * m + a];

    // A = F_w Z, column-major la_m x ncol (bottom ncol rows = delta*I when ridged).
    // Row-major view: A(ncol x es, ld = lda) = Zw(ncol x m, ld = m) * Fcol(m x es, ld = es);
    // the column-major es x m Fcol buffer is that row-major m x es block byte for byte.
    // beta = 0 writes only the leading es entries of each row, so the ridge tail below
    // lands in storage the GEMM never touches.
    std::vector<double> A(static_cast<size_t>(lda) * la_n, 0.0);
    if (ncol > 0 && es > 0)
        C_DGEMM('N', 'N', ncol, es, m, 1.0, Zw.data(), m, const_cast<double*>(Fcol), es, 0.0,
                A.data(), lda);
    if (ridge)
        for (int t = 0; t < ncol; ++t) A[static_cast<size_t>(t) * lda + es + t] = tikhonov_delta;

    // rhs = -F_w c0 = -weights[anchor] * F[:,anchor]; ridge tail = 0.
    std::vector<double> b(ldb, 0.0);
    for (int k = 0; k < es; ++k)
        b[k] = -weights[anchor] * Fcol[static_cast<size_t>(anchor) * es + k];

    std::vector<double> s(std::min(la_m, la_n), 0.0);
    int rank = 0;

    double wkopt = 0.0;
    C_DGELSS(la_m, la_n, 1, A.data(), lda, b.data(), ldb, s.data(), svd_rcond, &rank, &wkopt, -1);
    int lwork = std::max(1, static_cast<int>(wkopt));
    std::vector<double> work(lwork);
    C_DGELSS(la_m, la_n, 1, A.data(), lda, b.data(), ldb, s.data(), svd_rcond, &rank, work.data(),
             lwork);

    // c = c0 + Z y,  y = b[0..ncol-1] (DGELSS solution, in place).
    for (int a = 0; a < m; ++a) {
        double val = (a == anchor) ? 1.0 : 0.0;
        for (int t = 0; t < ncol; ++t) val += Zt[static_cast<size_t>(t) * m + a] * b[t];
        c_out[a] = val;
        c_norm_sq += val * val;
    }
}

/// Block-structured canonical (Lowdin) factor X = U_active diag(1/sqrt(s_active)) of a
/// blocked S eigendecomposition: the active eigenvectors (s > sigma) grouped by block, block c
/// owning columns [col_off[c], col_off[c+1]) and the b_c x p_c row-major tile
/// X[x_off[c] ..], X_c[r, q] = U[comps[c][r], k] / sqrt(s[k]), k = active_idx[col_off[c] + q];
/// null_idx lists the eigenvectors with s <= sigma. X^T S X = I on the active space.
struct LowdinFactor {
    std::vector<int>    active_idx;
    std::vector<int>    null_idx;
    std::vector<int>    col_off;   ///< nb + 1
    std::vector<size_t> x_off;     ///< nb + 1
    std::vector<double> X;
    int na() const { return static_cast<int>(active_idx.size()); }
};

/// The LowdinFactor of (s_evals, s_evecs) over the blocks `comps` at null threshold sigma.
inline LowdinFactor lowdin_factor(const std::vector<double>& s_evals,
                                  const BlockedEigenvectors& s_evecs,
                                  const std::vector<std::vector<int>>& comps, double sigma) {
    const int nb = static_cast<int>(comps.size());
    const int n = static_cast<int>(s_evals.size());
    LowdinFactor L;
    std::vector<std::vector<int>> cols_of(nb);
    for (int k = 0; k < n; ++k) {
        if (s_evals[k] > sigma) cols_of[s_evecs.block_of[k]].push_back(k);
        else                    L.null_idx.push_back(k);
    }
    L.active_idx.reserve(n);
    L.col_off.assign(nb + 1, 0);
    for (int c = 0; c < nb; ++c) {
        L.col_off[c] = static_cast<int>(L.active_idx.size());
        L.active_idx.insert(L.active_idx.end(), cols_of[c].begin(), cols_of[c].end());
    }
    L.col_off[nb] = L.na();
    L.x_off.assign(nb + 1, 0);
    for (int c = 0; c < nb; ++c)
        L.x_off[c + 1] = L.x_off[c] +
            comps[c].size() * static_cast<size_t>(L.col_off[c + 1] - L.col_off[c]);
    L.X.assign(L.x_off[nb], 0.0);
    // The reciprocal is formed once per column: x * (1/y) and x / y differ in the last ulp.
#pragma omp parallel for schedule(dynamic, 1)
    for (int c = 0; c < nb; ++c) {
        const int b = static_cast<int>(comps[c].size());
        const int p = L.col_off[c + 1] - L.col_off[c];
        double* const Xc = L.X.data() + L.x_off[c];
        for (int q = 0; q < p; ++q) {
            const int k = L.active_idx[L.col_off[c] + q];
            const double inv = 1.0 / std::sqrt(s_evals[k]);
            const int lc = s_evecs.local_col[k];
            for (int r = 0; r < b; ++r)
                Xc[static_cast<size_t>(r) * p + q] = s_evecs.block_row(c, r, b)[lc] * inv;
        }
    }
    return L;
}

/// Solve H*c = E*S*c via rank-revealing Lowdin (canonical orthogonalization
/// with truncation of S-null modes).
///
/// Diagonalize S = U diag(s) U^T. Partition s_i into active (s_i > sigma) and
/// null (s_i <= sigma). Build X = U_active diag(1/sqrt(s_active)). Project
/// Hp = X^T H X (size na x na) and diagonalize Hp.
///
/// Output eigvecs: column j of eigenvectors[i*n+j] is the j-th eigvec.
/// First na entries: physical eigvals (sorted ascending); last n-na entries:
/// sentinel value (mu/sigma) with eigvec set to the S-null direction, giving
/// c^T S c ~ 0.
///
/// H_in: row-major n*n symmetric; freed once Hp is formed. Eigenvalues are sized n;
/// eigenvectors are n x n_out, holding only the `n_out` leading columns: physical roots
/// up to n_out, then null directions from column na on. The full n x n form is n_out = n.
/// s_evals/s_evecs are the S eigendecomposition and `comps` the block structure it came
/// out of -- all three are what lapack_diagonalize_blocked returns.
/// An S eigenvector is zero outside its own block, so X is block-structured and every
/// product below runs on b_c x p_c factors: the transform costs sum_c b_c*p_c per column
/// instead of the dense n*na, and only the na x na eigenproblem stays dense.
inline void generalized_diagonalize(std::vector<double>&& H_in, int n,
                                     const std::vector<double>& s_evals,
                                     const BlockedEigenvectors& s_evecs,
                                     const std::vector<std::vector<int>>& comps,
                                     double sigma, double mu, int n_out,
                                     std::vector<double>& eigenvalues,
                                     std::vector<double>& eigenvectors) {
    const int nb = static_cast<int>(comps.size());

    // Active S-eigenvectors, grouped by block; the rest is the null space. Grouping
    // permutes the columns of X and with them the basis of Hp, and c = X cp comes out in
    // that same basis, so nothing has to be permuted back.
    timer_on("REKS: si_diag_lowdin");
    LowdinFactor L = lowdin_factor(s_evals, s_evecs, comps, sigma);
    const std::vector<int>& null_idx = L.null_idx;
    const std::vector<int>& col_off = L.col_off;
    const std::vector<size_t>& x_off = L.x_off;
    std::vector<double>& X = L.X;
    const int na = L.na();
    const int nn = static_cast<int>(null_idx.size());

    eigenvalues.assign(n, 0.0);
    eigenvectors.assign(static_cast<size_t>(n) * std::max(n_out, 0), 0.0);

    if (na == 0) timer_off("REKS: si_diag_lowdin");
    if (na > 0) {

        // Hp = X^T H X, one block pair at a time: Hp[rows_a, cols_b] = X_a^T H[a,b] X_b.
        // Nothing of size n x na is ever formed -- the largest live buffer is one b_a x b_b
        // tile of H. Rows of Hp are disjoint across a, so the a-loop is the parallel one.
        std::vector<double> Hp(static_cast<size_t>(na) * na, 0.0);
#pragma omp parallel
        {
            std::vector<double> H_tile, W;
#pragma omp for schedule(dynamic, 1)
            for (int a = 0; a < nb; ++a) {
                const std::vector<int>& idx_a = comps[a];
                const int ba = static_cast<int>(idx_a.size());
                const int pa = col_off[a + 1] - col_off[a];
                if (pa == 0) continue;
                for (int b = 0; b < nb; ++b) {
                    const std::vector<int>& idx_b = comps[b];
                    const int bb = static_cast<int>(idx_b.size());
                    const int pb = col_off[b + 1] - col_off[b];
                    if (pb == 0) continue;

                    // A single component covers every row and column in order, so H is
                    // already the tile.
                    double* Hab = H_in.data();
                    int ldh = n;
                    if (nb > 1) {
                        H_tile.assign(static_cast<size_t>(ba) * bb, 0.0);
                        for (int r = 0; r < ba; ++r) {
                            const double* const h_row = H_in.data() + static_cast<size_t>(idx_a[r]) * n;
                            double* const dst = H_tile.data() + static_cast<size_t>(r) * bb;
                            for (int s = 0; s < bb; ++s) dst[s] = h_row[idx_b[s]];
                        }
                        Hab = H_tile.data();
                        ldh = bb;
                    }
                    W.assign(static_cast<size_t>(pa) * bb, 0.0);
                    C_DGEMM('T', 'N', pa, bb, ba, 1.0, X.data() + x_off[a], pa, Hab, ldh,
                            0.0, W.data(), bb);
                    C_DGEMM('N', 'N', pa, pb, bb, 1.0, W.data(), bb, X.data() + x_off[b], pb,
                            0.0, Hp.data() + static_cast<size_t>(col_off[a]) * na + col_off[b],
                            na);
                }
            }
        }
        std::vector<double>().swap(H_in);

        // Symmetrize: FP noise can break exact symmetry. Load-bearing, not hygiene --
        // lapack_diagonalize_consume hands this row-major buffer to a column-major C_DSYEV with
        // uplo='U', which physically reads the lower triangle.
#pragma omp parallel for schedule(guided)
        for (int i = 0; i < na; ++i) {
            double* const hp_row_i = Hp.data() + static_cast<size_t>(i) * na;
            for (int j = i + 1; j < na; ++j) {
                double& upper = hp_row_i[j];
                double& lower = Hp[static_cast<size_t>(j) * na + i];
                const double avg = 0.5 * (upper + lower);
                upper = lower = avg;
            }
        }

        timer_off("REKS: si_diag_lowdin");

        std::vector<double> hp_evals, hp_evecs;
        timer_on("REKS: si_diag_eigen");
        lapack_diagonalize_consume(std::move(Hp), na, hp_evals, hp_evecs);
        timer_off("REKS: si_diag_eigen");

        // c = X cp; column j of eigenvectors is the j-th physical eigvec in n-dim. Block c
        // owns rows comps[c] and reads the cp rows its own columns occupy. Only the
        // columns the caller asked for are built; the rest of [0, na) is never written.
        for (int j = 0; j < na; ++j) eigenvalues[j] = hp_evals[j];
        const int nv = std::min(na, std::max(n_out, 0));
        timer_on("REKS: si_diag_backtransform");
#pragma omp parallel
        {
            std::vector<double> C_block;
#pragma omp for schedule(dynamic, 1)
            for (int c = 0; c < nb; ++c) {
                const std::vector<int>& idx = comps[c];
                const int b = static_cast<int>(idx.size());
                const int p = col_off[c + 1] - col_off[c];
                if (p == 0 || nv == 0) continue;
                double* const cp = hp_evecs.data() + static_cast<size_t>(col_off[c]) * na;
                if (b == n) {
                    C_DGEMM('N', 'N', n, nv, p, 1.0, X.data() + x_off[c], p, cp, na, 0.0,
                            eigenvectors.data(), n_out);
                    continue;
                }
                C_block.assign(static_cast<size_t>(b) * nv, 0.0);
                C_DGEMM('N', 'N', b, nv, p, 1.0, X.data() + x_off[c], p, cp, na, 0.0,
                        C_block.data(), nv);
                for (int r = 0; r < b; ++r)
                    std::copy_n(C_block.data() + static_cast<size_t>(r) * nv, nv,
                                eigenvectors.data() + static_cast<size_t>(idx[r]) * n_out);
            }
        }
        timer_off("REKS: si_diag_backtransform");
    }

    // Null states: column = original S-null eigvec; eigval = sentinel mu/sigma. A null
    // eigenvector is nonzero only on its own block's rows, so it is scattered there.
    const double sentinel = mu / sigma;
    for (int kn = 0; kn < nn; ++kn) eigenvalues[na + kn] = sentinel;
    for (int kn = 0; kn < nn && na + kn < n_out; ++kn) {
        const int k = null_idx[kn];
        const int c = s_evecs.block_of[k];
        const std::vector<int>& idx = comps[c];
        const int b = static_cast<int>(idx.size());
        const int lc = s_evecs.local_col[k];
        for (int r = 0; r < b; ++r)
            eigenvectors[static_cast<size_t>(idx[r]) * n_out + na + kn] =
                s_evecs.block_row(c, r, b)[lc];
    }
}

/// In-place LU of the n x n matrix A (DGETRF, pivots ipiv) and rcond = reciprocal 1-norm
/// condition number of A (DGECON); rcond = 0 when A is exactly singular (info > 0).
/// Returns the DGETRF info.
inline int lu_rcond(int n, double* A, int* ipiv, double& rcond) {
    double anorm = 0.0;
    for (int j = 0; j < n; ++j) {
        double s = 0.0;
        for (int i = 0; i < n; ++i) s += std::abs(A[static_cast<size_t>(j) * n + i]);
        anorm = std::max(anorm, s);
    }
    rcond = 0.0;
    const int info = C_DGETRF(n, n, A, n, ipiv);
    if (info > 0) return info;
    std::vector<int> iwork(static_cast<size_t>(n));
    std::vector<double> work(4 * static_cast<size_t>(n));
    C_DGECON('1', n, A, n, anorm, &rcond, work.data(), iwork.data());
    return info;
}

}  // namespace reks
}  // namespace psi

#endif  // REKS_MATH_H
