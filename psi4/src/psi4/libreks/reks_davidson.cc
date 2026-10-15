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

double gamma_n(double m) { return m * kEps / (1.0 - m * kEps); }

double norm2(const double* v, int n) { return std::sqrt(C_DDOT(n, const_cast<double*>(v), 1, const_cast<double*>(v), 1)); }

/// M <- (M + M^T) / 2 for a row-major m x m matrix (lapack_diagonalize_consume reads one triangle).
void symmetrize(std::vector<double>& M, int m) {
    for (int a = 0; a < m; ++a)
        for (int b = a + 1; b < m; ++b) {
            const double avg = 0.5 * (M[static_cast<size_t>(a) * m + b] + M[static_cast<size_t>(b) * m + a]);
            M[static_cast<size_t>(a) * m + b] = M[static_cast<size_t>(b) * m + a] = avg;
        }
}

/// B = A^T for a row-major r x c matrix A (B is c x r).
void transpose(const double* A, int r, int c, double* B) {
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < c; ++j) B[static_cast<size_t>(j) * r + i] = A[static_cast<size_t>(i) * c + j];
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
    }

    int na() const { return na_; }
    double shift() const { return shift_; }
    const std::vector<double>& lambda() const { return lambda_; }

    /// W = X' V: config-space rows (n x nv) of the Lowdin-space rows V (na x nv).
    void expand(int nv, const double* V, double* W, bool absolute = false) const {
        const int nb = S_.n_blocks();
#pragma omp parallel
        {
            std::vector<double> tmp;
#pragma omp for schedule(dynamic, 4)
            for (int c = 0; c < nb; ++c) {
                const int b = S_.dim(c);
                const int p = col_off_[c + 1] - col_off_[c];
                if (p == 0) {  // a block inside the S null space: its rows of W are zero
                    for (int i : S_.blocks[c]) std::fill_n(W + static_cast<size_t>(i) * nv, nv, 0.0);
                    continue;
                }
                const double* Xc = block_x(c, absolute);
                tmp.assign(static_cast<size_t>(b) * nv, 0.0);
                C_DGEMM('N', 'N', b, nv, p, 1.0, const_cast<double*>(Xc), p,
                        const_cast<double*>(V) + static_cast<size_t>(col_off_[c]) * nv, nv, 0.0, tmp.data(), nv);
                const std::vector<int>& idx = S_.blocks[c];
                for (int r = 0; r < b; ++r)
                    std::copy_n(tmp.data() + static_cast<size_t>(r) * nv, nv, W + static_cast<size_t>(idx[r]) * nv);
            }
        }
    }

    /// Y = A V (absolute: |A|-bound |X'|^T |H_x| |X'| |V| + |Lambda| |V|, V taken as |V|),
    /// rows na x nv.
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
        // W and Z: n x nv, every element written by expand / multiply.
        if (W_.size() < static_cast<size_t>(n) * nv) W_.resize(static_cast<size_t>(n) * nv);
        if (Z_.size() < static_cast<size_t>(n) * nv) Z_.resize(static_cast<size_t>(n) * nv);
        double* const W = W_.data();
        double* const Z = Z_.data();
        expand(nv, Vin, W, absolute);
        H_.multiply(nv, W, Z, work_, S_.block_of.data(), absolute);
#pragma omp parallel
        {
            std::vector<double> Zc;
#pragma omp for schedule(dynamic, 4)
            for (int c = 0; c < nb; ++c) {
                const int b = S_.dim(c);
                const int p = col_off_[c + 1] - col_off_[c];
                if (p == 0) continue;
                const double* Xc = block_x(c, absolute);
                const std::vector<int>& idx = S_.blocks[c];
                Zc.resize(static_cast<size_t>(b) * nv);
                for (int r = 0; r < b; ++r)
                    std::copy_n(Z + static_cast<size_t>(idx[r]) * nv, nv, Zc.data() + static_cast<size_t>(r) * nv);
                double* const Yc = Y + static_cast<size_t>(col_off_[c]) * nv;
                C_DGEMM('T', 'N', p, nv, b, 1.0, const_cast<double*>(Xc), p, Zc.data(), nv, 0.0, Yc, nv);
                for (int q = 0; q < p; ++q) {
                    const double lam = absolute ? std::abs(lambda_[col_off_[c] + q]) : lambda_[col_off_[c] + q];
                    const double* vq = Vin + static_cast<size_t>(col_off_[c] + q) * nv;
                    double* yq = Yc + static_cast<size_t>(q) * nv;
                    for (int v = 0; v < nv; ++v) yq[v] += lam * vq[v];
                }
            }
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
        std::vector<long long> deg(n, 0);
        if (H_.has_pairs())
            for (int i = 0; i < n; ++i) {
                deg[i] += static_cast<long long>(H_.row_ptr[i + 1] - H_.row_ptr[i]);
                for (size_t e = H_.row_ptr[i]; e < H_.row_ptr[i + 1]; ++e) ++deg[H_.col[e]];
            }
        long long deg_max = 0;
        for (long long d : deg) deg_max = std::max(deg_max, d);
        int b_max = 0;
        for (int c = 0; c < S_.n_blocks(); ++c) b_max = std::max(b_max, S_.dim(c));
        int n_thr = 1;
#ifdef _OPENMP
        n_thr = omp_get_max_threads();
#endif
        return static_cast<double>(deg_max + n_thr + 2LL * b_max + 2);
    }

   private:
    /// Tile c of X' (absolute: of |X'|, built by apply before its first absolute use).
    const double* block_x(int c, bool absolute) const {
        return (absolute ? Xp_abs_.data() : Xp_.data()) + x_off_[c];
    }

    const SIHamiltonian& H_;
    const BlockedMatrix& S_;
    double shift_ = 0.0;
    int na_ = 0;
    std::vector<int> col_off_;
    std::vector<size_t> x_off_;
    std::vector<double> Xp_;
    std::vector<double> lambda_;
    mutable std::vector<std::vector<double>> work_;  // multiply scatter buffers
    mutable std::vector<double> W_, Z_;               // config-space n x nv of apply
    mutable std::vector<double> Xp_abs_;              // |X'|, same layout as Xp_
    mutable std::map<int, long long> calls_by_width_;
    mutable long long csr_passes_ = 0;
};

/// Orthonormal basis rows (m x na) with their images AV under the operator.
struct Subspace {
    int na = 0;
    std::vector<double> V, AV;
    int m() const { return na == 0 ? 0 : static_cast<int>(V.size() / static_cast<size_t>(na)); }
    double* row(int k) { return V.data() + static_cast<size_t>(k) * na; }
    void clear() { V.clear(); AV.clear(); }
};

/// t <- t - V^T (V t), twice, against the rows of V and then of `extra` (k rows); returns
/// ||t|| afterwards. t is normalized on entry.
double orthogonalize(std::vector<double>& t, const std::vector<double>& V, int m,
                     const std::vector<double>& extra, int k, int na) {
    timer_on("REKS: si_davidson_orth");
    std::vector<double> c(static_cast<size_t>(std::max(m, k)) + 1);
    for (int pass = 0; pass < 2; ++pass) {
        if (m > 0) {
            C_DGEMV('N', m, na, 1.0, const_cast<double*>(V.data()), na, t.data(), 1, 0.0, c.data(), 1);
            C_DGEMV('T', m, na, -1.0, const_cast<double*>(V.data()), na, c.data(), 1, 1.0, t.data(), 1);
        }
        if (k > 0) {
            C_DGEMV('N', k, na, 1.0, const_cast<double*>(extra.data()), na, t.data(), 1, 0.0, c.data(), 1);
            C_DGEMV('T', k, na, -1.0, const_cast<double*>(extra.data()), na, c.data(), 1, 1.0, t.data(), 1);
        }
    }
    const double r = norm2(t.data(), na);
    timer_off("REKS: si_davidson_orth");
    return r;
}

}  // namespace

// Block Davidson-Liu for the lowest k_t roots of A x = theta x, A = Lambda + X'^T H_x X'
// (Davidson, E. R. J. Comput. Phys. 1975, 17, 87; Liu, B. In Numerical Algorithms in Chemistry:
// Algebraic Methods; Moler, C., Shavitt, I., Eds.; LBL-8158; Lawrence Berkeley Laboratory, 1978; p 49).
// Per iteration, with orthonormal basis V and A V stored:
//   G = V^T A V = Y theta Y^T,  x_j = V y_j,  r_j = A x_j - theta_j x_j
//   Olsen correction (Olsen, J.; Jorgensen, P.; Simons, J. Chem. Phys. Lett. 1990, 169, 463):
//     P = diag(1/(theta_j - Lambda_q)),  t = P r - e P x,  e = (x^T P r)/(x^T P x)
//   t is orthogonalized twice against V (classical Gram-Schmidt) and appended.
// Space overflow: GD+k collapse to {x_j, random vector, previous x of unconverged roots}
// (Stathopoulos, A.; Saad, Y.; Wu, K. SIAM J. Sci. Comput. 1998, 19, 227;
//  Stathopoulos, A. SIAM J. Sci. Comput. 2007, 29, 481).
// Termination: explicit A x_j gives ||r_j||; rounding floor
//   phi_j = gamma_m (|| |A| |x_j| ||_2 + |theta_j|) + gamma_k ||G||,  gamma_n = n eps/(1 - n eps),
//   m = chain_length(), k = dim V (Higham, Accuracy and Stability of Numerical Algorithms,
//   2nd ed., SIAM, 2002, Ch. 3); a root passes at ||r_j|| <= max(tol, phi_j).
// Records: sum of theta lowered by more than sum phi, or a residual below kResidualRecord of
// its best. Two collapse cycles (or a step with no new direction) without a record trigger the
// verification; failing it twice without a record in between throws.
// Whole space (m_max = na): V = all columns, G = A, every root is computed.
DavidsonResult davidson(const SIHamiltonian& H, const BlockedMatrix& S,
                        const std::vector<double>& s_evals, const BlockedEigenvectors& s_evecs,
                        const DavidsonSettings& set) {
    timer_on("REKS: si_davidson");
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
    auto max_space = [&](int k) { return std::min(na, std::max(40, 6 * k)); };
    int k_t = std::min(na, n_vec + margin);
    int m_max = max_space(k_t);
    if (m_max == na) k_t = na;

    Subspace sp;
    sp.na = na;
    std::vector<double> rand_vec;  // kept through collapses until convergence
    auto apply_rows = [&](const std::vector<double>& rows, int k, std::vector<double>& out_rows) {
        // rows: k x na (one vector per row); the operator works on na x k.
        std::vector<double> Vt(static_cast<size_t>(na) * k), Yt(static_cast<size_t>(na) * k);
        transpose(rows.data(), k, na, Vt.data());
        A.apply(k, Vt.data(), Yt.data());
        out_rows.assign(static_cast<size_t>(k) * na, 0.0);
        transpose(Yt.data(), na, k, out_rows.data());
        out.matvecs += k;
    };
    // Basis from `rows` (k x na): orthonormalized in order, near-dependent rows dropped; AV explicit.
    auto set_basis = [&](const std::vector<double>& rows, int k) {
        sp.clear();
        std::vector<double> kept;
        int m = 0;
        std::vector<double> t(na);
        for (int j = 0; j < k; ++j) {
            std::copy_n(rows.data() + static_cast<size_t>(j) * na, na, t.data());
            const double nt = norm2(t.data(), na);
            if (nt == 0.0) continue;
            for (double& x : t) x /= nt;
            const double r = orthogonalize(t, kept, m, {}, 0, na);
            if (r < kLinDep) continue;
            for (double& x : t) x /= r;
            kept.insert(kept.end(), t.begin(), t.end());
            ++m;
        }
        sp.V = std::move(kept);
        apply_rows(sp.V, m, sp.AV);
    };
    auto guarded = [](double d) { return std::abs(d) < kDenomFloor ? (d < 0.0 ? -kDenomFloor : kDenomFloor) : d; };

    // Whole space: V = I (orthonormal as it stands), AV = A.
    auto set_full_space = [&]() {
        sp.V.assign(static_cast<size_t>(na) * na, 0.0);
        for (int q = 0; q < na; ++q) sp.V[static_cast<size_t>(q) * na + q] = 1.0;
        apply_rows(sp.V, na, sp.AV);
    };
    if (m_max == na) {
        set_full_space();
    } else {
        // Guess: A on the m lowest-Lambda columns, A_sub = E^T A E, its lowest eigenvectors
        // embedded; AV of the embedded vectors is the same combination of A E.
        std::vector<int> sel(na);
        for (int q = 0; q < na; ++q) sel[q] = q;
        const int m = std::min(na, std::max(8 * k_t, 200));
        std::partial_sort(sel.begin(), sel.begin() + m, sel.end(),
                          [&](int a, int b) { return lambda[a] < lambda[b]; });
        sel.resize(m);
        // A E with E the m unit columns e_sel, built directly in the operator layout (na x m).
        std::vector<double> AE(static_cast<size_t>(m) * na);
        {
            std::vector<double> Et(static_cast<size_t>(na) * m, 0.0), AEt(static_cast<size_t>(na) * m);
            for (int j = 0; j < m; ++j) Et[static_cast<size_t>(sel[j]) * m + j] = 1.0;
            A.apply(m, Et.data(), AEt.data());
            transpose(AEt.data(), na, m, AE.data());
            out.matvecs += m;
        }
        std::vector<double> Asub(static_cast<size_t>(m) * m);
        for (int a = 0; a < m; ++a)
            for (int b = 0; b < m; ++b) Asub[static_cast<size_t>(a) * m + b] = AE[static_cast<size_t>(b) * na + sel[a]];
        symmetrize(Asub, m);
        std::vector<double> ev, Y;
        lapack_diagonalize_consume(std::move(Asub), m, ev, Y);
        // The embedded eigenvectors are orthonormal; V = Y_0^T E, AV = Y_0^T (A E).
        const int m0 = std::min(m, m_max - k_t - 1);
        sp.V.assign(static_cast<size_t>(m0) * na, 0.0);
        for (int j = 0; j < m0; ++j)
            for (int a = 0; a < m; ++a) sp.V[static_cast<size_t>(j) * na + sel[a]] = Y[static_cast<size_t>(a) * m + j];
        sp.AV.assign(static_cast<size_t>(m0) * na, 0.0);
        C_DGEMM('T', 'N', m0, na, m, 1.0, Y.data(), m, AE.data(), na, 0.0, sp.AV.data(), na);
        // Random vector on the window columns, one preconditioner step at the lowest A_sub root.
        std::mt19937_64 gen(kRandomSeed);
        std::uniform_real_distribution<double> uni(-1.0, 1.0);
        rand_vec.assign(na, 0.0);
        for (int q : window) rand_vec[q] = uni(gen) / guarded(ev[0] - lambda[q]);
        std::vector<double> t(rand_vec);
        const double nt = norm2(t.data(), na);
        double r = 0.0;
        if (nt > 0.0) {
            for (double& v : t) v /= nt;
            r = orthogonalize(t, sp.V, m0, {}, 0, na);
        }
        if (r < kLinDep) {
            rand_vec.clear();  // the window lies in the span of the guess
        } else {
            for (double& v : t) v /= r;
            std::vector<double> At;
            apply_rows(t, 1, At);
            sp.V.insert(sp.V.end(), t.begin(), t.end());
            sp.AV.insert(sp.AV.end(), At.begin(), At.end());
        }
    }

    std::vector<double> theta(k_t), Xr, AXr, Xprev;
    std::vector<int> prev_unconv;
    std::vector<double> best_res(k_t, std::numeric_limits<double>::infinity());
    double best_sum = std::numeric_limits<double>::infinity();
    int cycles_without_record = 0;
    bool armed = false, record = false;
    std::vector<double> res(k_t), phi(k_t, 0.0);

    auto ritz = [&](std::vector<double>& G_evals) {
        const int m = sp.m();
        std::vector<double> G(static_cast<size_t>(m) * m);
        C_DGEMM('N', 'T', m, m, na, 1.0, sp.V.data(), na, sp.AV.data(), na, 0.0, G.data(), m);
        symmetrize(G, m);
        std::vector<double> Y;
        lapack_diagonalize_consume(std::move(G), m, G_evals, Y);
        const int k = std::min(k_t, m);
        Xr.assign(static_cast<size_t>(k) * na, 0.0);
        AXr.assign(static_cast<size_t>(k) * na, 0.0);
        C_DGEMM('T', 'N', k, na, m, 1.0, Y.data(), m, sp.V.data(), na, 0.0, Xr.data(), na);
        C_DGEMM('T', 'N', k, na, m, 1.0, Y.data(), m, sp.AV.data(), na, 0.0, AXr.data(), na);
        for (int j = 0; j < k; ++j) theta[j] = G_evals[j];
    };
    auto residuals = [&](const std::vector<double>& AX) {
        const int k = static_cast<int>(Xr.size() / na);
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
        std::vector<double> AX;
        apply_rows(Xr, k, AX);
        residuals(AX);
        std::vector<double> Vt(static_cast<size_t>(na) * k), Bt(static_cast<size_t>(na) * k);
        transpose(Xr.data(), k, na, Vt.data());
        A.apply(k, Vt.data(), Bt.data(), true);
        out.matvecs += k;
        const double gamma_sub = gamma_n(static_cast<double>(sp.m()));
        bool ok = (k == k_t);
        for (int j = 0; j < k; ++j) {
            double s = 0.0;
            for (int q = 0; q < na; ++q) s += Bt[static_cast<size_t>(q) * k + j] * Bt[static_cast<size_t>(q) * k + j];
            phi[j] = gamma_op * (std::sqrt(s) + std::abs(theta[j])) + gamma_sub * g_norm;
            if (res[j] > std::max(set.tol, phi[j])) ok = false;
        }
        timer_off("REKS: si_davidson_verify");
        return ok;
    };
    auto restart_from_ritz = [&]() {
        std::vector<double> rows(Xr);
        if (!rand_vec.empty()) rows.insert(rows.end(), rand_vec.begin(), rand_vec.end());
        set_basis(rows, static_cast<int>(rows.size() / na));
    };

    const bool trace = report::reports(4);
    if (trace)
        outfile->Printf("  SI Davidson iterations (%d roots, basis limit %d, na %d):\n"
                        "     iter       m   conv    max |r|      min |r|    applications\n",
                        k_t, m_max, na);
    for (;;) {
        ++out.iterations;
        timer_on("REKS: si_davidson_ritz");
        std::vector<double> G_evals;
        ritz(G_evals);
        g_norm = std::max(std::abs(G_evals.front()), std::abs(G_evals.back()));
        residuals(AXr);
        timer_off("REKS: si_davidson_ritz");
        const int k = static_cast<int>(Xr.size() / na);
        if (trace) {
            int n_conv = 0;
            double r_max = 0.0, r_min = std::numeric_limits<double>::infinity();
            for (int j = 0; j < k; ++j) {
                if (res[j] <= set.tol) {
                    ++n_conv;
                } else {
                    r_max = std::max(r_max, res[j]);
                    r_min = std::min(r_min, res[j]);
                }
            }
            if (n_conv < k)
                outfile->Printf("    %5d  %6d  %5d   %.3e    %.3e   %10lld\n", out.iterations, sp.m(), n_conv, r_max,
                                r_min, out.matvecs);
            else
                outfile->Printf("    %5d  %6d  %5d   %9s    %9s   %10lld\n", out.iterations, sp.m(), n_conv, "-", "-",
                                out.matvecs);
        }

        record = false;
        double sum = 0.0;
        for (int j = 0; j < k; ++j) sum += theta[j];
        double delta_s = 0.0;
        for (int j = 0; j < k; ++j) delta_s += phi[j];
        if (delta_s == 0.0) delta_s = kEps * std::abs(sum);
        if (sum < best_sum - delta_s) { best_sum = sum; record = true; }
        for (int j = 0; j < k; ++j)
            if (res[j] < kResidualRecord * best_res[j]) { best_res[j] = res[j]; record = true; }
        if (record) armed = false;

        bool all_sub = (k == k_t);
        for (int j = 0; j < k; ++j)
            if (res[j] > set.tol) all_sub = false;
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
                theta.assign(k_t, 0.0);
                res.assign(k_t, 0.0);
                phi.assign(k_t, 0.0);
                best_res.assign(k_t, std::numeric_limits<double>::infinity());
                best_sum = std::numeric_limits<double>::infinity();
                cycles_without_record = 0;
                armed = false;
                if (m_max == na) set_full_space();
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
                restart_from_ritz();
                continue;
            }
        }

        // Olsen corrections for the roots above tol.
        std::vector<double> news;  // accepted corrections, n_new rows
        int n_new = 0;
        std::vector<int> unconv;
        std::vector<double> t(na), Px(na);
        for (int j = 0; j < k; ++j) {
            if (res[j] <= set.tol) continue;
            unconv.push_back(j);
            timer_on("REKS: si_davidson_correction");
            const double* x = Xr.data() + static_cast<size_t>(j) * na;
            const double* ax = AXr.data() + static_cast<size_t>(j) * na;
            double xPr = 0.0, xPx = 0.0, pxn = 0.0;
            for (int q = 0; q < na; ++q) {
                const double p = 1.0 / guarded(theta[j] - lambda[q]);
                const double r = ax[q] - theta[j] * x[q];
                t[q] = p * r;
                Px[q] = p * x[q];
                xPr += x[q] * t[q];
                xPx += x[q] * Px[q];
                pxn += Px[q] * Px[q];
            }
            if (std::abs(xPx) >= 1e-12 * std::sqrt(pxn)) {
                const double e = xPr / xPx;
                for (int q = 0; q < na; ++q) t[q] -= e * Px[q];
            }
            const double nt = norm2(t.data(), na);
            if (nt != 0.0)
                for (double& v : t) v /= nt;
            timer_off("REKS: si_davidson_correction");
            if (nt == 0.0) continue;
            const double r = orthogonalize(t, sp.V, sp.m(), news, n_new, na);
            if (r < kLinDep) continue;
            for (double& v : t) v /= r;
            news.insert(news.end(), t.begin(), t.end());
            ++n_new;
        }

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
            // GD+k collapse: Ritz vectors, the random vector, previous Ritz vectors of the
            // unconverged roots; AV explicit.
            timer_on("REKS: si_davidson_collapse");
            ++out.collapses;
            std::vector<double> rows(Xr);
            if (!rand_vec.empty()) rows.insert(rows.end(), rand_vec.begin(), rand_vec.end());
            const int room = m_max - n_new - static_cast<int>(rows.size() / na);
            for (size_t u = 0; u < prev_unconv.size() && static_cast<int>(u) < room; ++u)
                rows.insert(rows.end(), Xprev.begin() + static_cast<size_t>(prev_unconv[u]) * na,
                            Xprev.begin() + static_cast<size_t>(prev_unconv[u] + 1) * na);
            set_basis(rows, static_cast<int>(rows.size() / na));
            // Corrections were orthogonal to the old space; reorthogonalize against the new one.
            std::vector<double> kept;
            int m_new = 0;
            for (int j = 0; j < n_new; ++j) {
                std::copy_n(news.data() + static_cast<size_t>(j) * na, na, t.data());
                const double r = orthogonalize(t, sp.V, sp.m(), kept, m_new, na);
                if (r < kLinDep) continue;
                for (double& v : t) v /= r;
                kept.insert(kept.end(), t.begin(), t.end());
                ++m_new;
            }
            news.swap(kept);
            n_new = m_new;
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

        if (n_new > 0) {
            std::vector<double> AN;
            apply_rows(news, n_new, AN);
            sp.V.insert(sp.V.end(), news.begin(), news.end());
            sp.AV.insert(sp.AV.end(), AN.begin(), AN.end());
        }
        Xprev.swap(Xr);  // the next ritz() rebuilds Xr
        prev_unconv.swap(unconv);
    }

    // Output: theta + shift, config-space vectors c = X' x for the first n_vec roots,
    // each signed so that its largest |component| (lowest index on ties) is positive.
    out.energies.resize(k_t);
    for (int j = 0; j < k_t; ++j) out.energies[j] = theta[j] + A.shift();
    out.n_vec = n_vec;
    std::vector<double> Vt(static_cast<size_t>(na) * n_vec), W(static_cast<size_t>(n) * n_vec);
    transpose(Xr.data(), n_vec, na, Vt.data());
    A.expand(n_vec, Vt.data(), W.data());
    out.coeffs.assign(static_cast<size_t>(n_vec) * n, 0.0);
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
    if (trace) {
        outfile->Printf("  m: basis size; conv: roots with |r| <= %.1e; max / min |r|: over the unconverged roots;"
                        " applications: operator applications so far, counted per vector.\n",
                        set.tol);
        outfile->Printf("  SI Davidson: %d roots, %d iterations, %lld operator applications, %d collapses, shift %.10f Eh\n",
                        k_t, out.iterations, out.matvecs, out.collapses, A.shift());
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
