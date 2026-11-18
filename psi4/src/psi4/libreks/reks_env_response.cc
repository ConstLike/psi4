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

#include "reks_env_response.h"
#include "reks_math.h"
#include "reks_population.h"
#include "reks_stage.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <string>

namespace psi {
namespace reks {

SharedMatrix EnvFrame::active_density(const std::vector<double>& A) const {
    const int nso = C_occ->rowspi()[0];
    const int n_p = C_occ->colspi()[0];
    auto X = std::make_shared<Matrix>("X", nso, nso);
    if (n_active == 0) return X;
    // C_act A, then (C_act A) C_act^T.
    std::vector<double> CA(static_cast<size_t>(nso) * n_active);
    const double* C_act = C_occ->pointer(0)[0] + Ncore;
    C_DGEMM('N', 'N', nso, n_active, n_active, 1.0, const_cast<double*>(C_act), n_p, const_cast<double*>(A.data()),
            n_active, 0.0, CA.data(), n_active);
    C_DGEMM('N', 'T', nso, nso, n_active, 1.0, CA.data(), n_active, const_cast<double*>(C_act), n_p, 0.0,
            X->pointer(0)[0], nso);
    return X;
}

SharedMatrix polarizer_density(const SharedMatrix& C, int Ncore, int n_active, const std::vector<double>& G) {
    const int nso = C->rowspi()[0];
    auto D = std::make_shared<Matrix>("polarizer density", nso, nso);
    factored_polarizer(C, Ncore, n_active, G).to_ao(1.0, *D);
    return D;
}

void FactoredDensity::to_ao(double scale, Matrix& D) const {
    const int nso = C_p->rowspi()[0];
    const int n_p = C_p->colspi()[0];
    if (n_p == 0) return;
    // T = scale C_p W, D += T C_p^T.
    std::vector<double> T(static_cast<size_t>(nso) * n_p);
    C_DGEMM('N', 'N', nso, n_p, n_p, scale, C_p->pointer(0)[0], n_p, const_cast<double*>(W.data()), n_p, 0.0,
            T.data(), n_p);
    C_DGEMM('N', 'T', nso, nso, n_p, 1.0, T.data(), n_p, C_p->pointer(0)[0], n_p, 1.0, D.pointer(0)[0], nso);
}

double FactoredDensity::dot(const FactoredDensity& Y) const {
    const int nso = C_p->rowspi()[0];
    const int m = C_p->colspi()[0];
    const int n = Y.C_p->colspi()[0];
    if (m == 0 || n == 0) return 0.0;
    // A = C_X^T C_Y; tr(W_X A W_Y A^T) = sum_ab (W_X A)_ab (A W_Y)_ab.
    std::vector<double> A(static_cast<size_t>(m) * n), T(A.size()), U(A.size());
    C_DGEMM('T', 'N', m, n, nso, 1.0, C_p->pointer(0)[0], m, Y.C_p->pointer(0)[0], n, 0.0, A.data(), n);
    C_DGEMM('N', 'N', m, n, m, 1.0, const_cast<double*>(W.data()), m, A.data(), n, 0.0, T.data(), n);
    C_DGEMM('N', 'N', m, n, n, 1.0, A.data(), n, const_cast<double*>(Y.W.data()), n, 0.0, U.data(), n);
    return C_DDOT(A.size(), T.data(), 1, U.data(), 1);
}

FactoredDensity factored_polarizer(const SharedMatrix& C, int Ncore, int n_active, const std::vector<double>& G) {
    const int n_p = Ncore + n_active;
    FactoredDensity X;
    X.C_p = pop::column_block(*C, 0, n_p);
    X.W.assign(static_cast<size_t>(n_p) * n_p, 0.0);
    for (int u = 0; u < Ncore; ++u) X.W[static_cast<size_t>(u) * n_p + u] = 2.0;
    for (int i = 0; i < n_active; ++i)
        for (int j = 0; j < n_active; ++j)
            X.W[static_cast<size_t>(Ncore + i) * n_p + Ncore + j] = G[static_cast<size_t>(i) * n_active + j];
    return X;
}

void PolarizerDiis::seed(FactoredDensity X0) {
    X_.clear();
    gram_.clear();
    pairs_.clear();
    add(std::move(X0));
    a_cur_ = {1.0};
}

void PolarizerDiis::add(FactoredDensity X) {
    const size_t n = X_.size();
    std::vector<double> g((n + 1) * (n + 1));
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) g[i * (n + 1) + j] = gram_[i * n + j];
    for (size_t i = 0; i < n; ++i) g[i * (n + 1) + n] = g[n * (n + 1) + i] = X_[i].dot(X);
    g[n * (n + 1) + n] = X.dot(X);
    gram_ = std::move(g);
    X_.push_back(std::move(X));
}

SharedMatrix PolarizerDiis::push(FactoredDensity rho) {
    add(std::move(rho));
    const size_t n_X = X_.size();
    a_cur_.resize(n_X, 0.0);
    pairs_.push_back({a_cur_, static_cast<int>(n_X) - 1});
    while (static_cast<int>(pairs_.size()) > max_vectors_) pairs_.erase(pairs_.begin());
    for (Pair& p : pairs_) p.a.resize(n_X, 0.0);

    // e_k = u_{o_k} - a_k over X; B_kl = e_k^T G e_l, G_ij = <X_i, X_j> = gram_.
    const int m0 = static_cast<int>(pairs_.size());
    std::vector<std::vector<double>> e(m0);
    for (int k = 0; k < m0; ++k) {
        e[k].assign(n_X, 0.0);
        for (size_t j = 0; j < n_X; ++j) e[k][j] = -pairs_[k].a[j];
        e[k][pairs_[k].out] += 1.0;
    }
    std::vector<double> Ge(n_X), B0(static_cast<size_t>(m0) * m0);
    for (int l = 0; l < m0; ++l) {
        C_DGEMV('N', n_X, n_X, 1.0, gram_.data(), n_X, e[l].data(), 1, 0.0, Ge.data(), 1);
        for (int k = 0; k < m0; ++k) B0[static_cast<size_t>(k) * m0 + l] = C_DDOT(n_X, e[k].data(), 1, Ge.data(), 1);
    }
    // Solve over the newest m pairs; an unsolvable system or |c|^2 > coeff_norm_max drops the oldest.
    std::vector<double> c;
    int m = m0;
    for (;; --m) {
        const int f = m0 - m;
        std::vector<double> B(static_cast<size_t>(m) * m);
        for (int k = 0; k < m; ++k)
            for (int l = 0; l < m; ++l) B[static_cast<size_t>(k) * m + l] = B0[static_cast<size_t>(f + k) * m0 + f + l];
        // m = 1 solves to c = [1].
        if (diis_bordered_coefficients(B.data(), m, c, c_norm_sq_) && (c_norm_sq_ <= coeff_norm_max_ || m == 1))
            break;
    }
    pairs_.erase(pairs_.begin(), pairs_.begin() + (m0 - m));
    std::vector<double> a_next(n_X, 0.0);
    for (int k = 0; k < m; ++k) a_next[pairs_[k].out] += c[k];
    a_cur_ = std::move(a_next);
    prune();

    const int nso = X_.front().C_p->rowspi()[0];
    auto D = std::make_shared<Matrix>("polarizer density", nso, nso);
    for (size_t j = 0; j < X_.size(); ++j)
        if (a_cur_[j] != 0.0) X_[j].to_ao(a_cur_[j], *D);
    return D;
}

void PolarizerDiis::prune() {
    const size_t n_X = X_.size();
    std::vector<char> keep(n_X, 0);
    for (size_t j = 0; j < n_X; ++j) keep[j] = a_cur_[j] != 0.0;
    for (const Pair& p : pairs_) {
        keep[p.out] = 1;
        for (size_t j = 0; j < n_X; ++j) keep[j] = keep[j] || p.a[j] != 0.0;
    }
    std::vector<int> new_of(n_X, -1);
    int n_new = 0;
    for (size_t j = 0; j < n_X; ++j)
        if (keep[j]) new_of[j] = n_new++;
    if (n_new == static_cast<int>(n_X)) return;
    std::vector<FactoredDensity> X;
    std::vector<double> g(static_cast<size_t>(n_new) * n_new);
    for (size_t i = 0; i < n_X; ++i) {
        if (new_of[i] < 0) continue;
        X.push_back(std::move(X_[i]));
        for (size_t j = 0; j < n_X; ++j)
            if (new_of[j] >= 0) g[static_cast<size_t>(new_of[i]) * n_new + new_of[j]] = gram_[i * n_X + j];
    }
    auto remap = [&](std::vector<double>& a) {
        std::vector<double> b(static_cast<size_t>(n_new), 0.0);
        for (size_t j = 0; j < n_X; ++j)
            if (new_of[j] >= 0) b[new_of[j]] = a[j];
        a = std::move(b);
    };
    for (Pair& p : pairs_) {
        remap(p.a);
        p.out = new_of[p.out];
    }
    remap(a_cur_);
    X_ = std::move(X);
    gram_ = std::move(g);
}

EnvRows env_response(const EnvFrame& frame, int n, const std::function<SharedMatrix(int)>& density, int col0,
                     int ncol, bool span, bool pol) {
    EnvRows out;
    out.rows.resize(static_cast<size_t>(n));
    out.fon.resize(static_cast<size_t>(n));
    if (span) out.act.resize(static_cast<size_t>(n));
    if (pol) out.pol.assign(static_cast<size_t>(n), 0.0);
    if (n == 0) return out;

    const int nso = frame.C->rowspi()[0];
    const int nmo = frame.C->colspi()[0];
    const int n_p = frame.Ncore + frame.n_active;
    const int na = frame.n_active;

    // Densities per kernel call: X, dV and the terms' own work of each, within the memory free now.
    double per_density = 2.0 * nso * nso;
    for (const auto& term : frame.terms) per_density += static_cast<double>(term.bytes_per_density) / sizeof(double);
    const int per_call = static_cast<int>(
        std::clamp(static_cast<double>(free_doubles()) / per_density, 1.0, static_cast<double>(n)));
    std::vector<double> blk(span ? static_cast<size_t>(na) * na : 0);

    auto half = std::make_shared<Matrix>("dV C_occ", nso, n_p);
    std::vector<double> act;
    for (int c0 = 0; c0 < n; c0 += per_call) {
        const int nc = std::min(per_call, n - c0);
        std::vector<SharedMatrix> X(static_cast<size_t>(nc));
        for (int c = 0; c < nc; ++c) X[c] = density(c0 + c);

        // dV_c = sum_t (dV_t/dD) X_c.
        std::vector<SharedMatrix> dV;
        for (const auto& term : frame.terms) {
            if (!term.kernel)
                throw PSIEXCEPTION("REKS env_response: the environment term " + term.name +
                                   " has no response kernel.");
            std::vector<SharedMatrix> dV_t = term.kernel(frame.pol.D, X);
            if (static_cast<int>(dV_t.size()) != nc)
                throw PSIEXCEPTION("REKS env_response: the kernel of the environment term " + term.name +
                                   " returned " + std::to_string(dV_t.size()) + " matrices for " +
                                   std::to_string(nc) + " densities.");
            if (dV.empty()) {
                dV = std::move(dV_t);
            } else {
                for (int c = 0; c < nc; ++c) dV[c]->add(dV_t[c]);
            }
        }
        X.clear();

        for (int c = 0; c < nc; ++c) {
            // half = dV C_occ (dV symmetric); T[u][w] = (C_occ^T dV C)[u][col0 + w].
            C_DGEMM('N', 'N', nso, n_p, nso, 1.0, dV[c]->pointer(0)[0], nso, frame.C_occ->pointer(0)[0], n_p, 0.0,
                    half->pointer(0)[0], n_p);
            if (pol)
                out.pol[c0 + c] = C_DDOT(static_cast<size_t>(nso) * nso, frame.pol.D->pointer(0)[0], 1,
                                         dV[c]->pointer(0)[0], 1);
            if (span) {
                // blk = C_act^T dV C_act; act[b(p, q)] = blk_pq + blk_qp (p < q), blk_pp.
                std::vector<double>& a = out.act[c0 + c];
                a.assign(static_cast<size_t>(na) * (na + 1) / 2, 0.0);
                if (na > 0)
                    C_DGEMM('T', 'N', na, na, nso, 1.0, frame.C_occ->pointer(0)[0] + frame.Ncore, n_p,
                            half->pointer(0)[0] + frame.Ncore, n_p, 0.0, blk.data(), na);
                size_t b = 0;
                for (int p = 0; p < na; ++p)
                    for (int q = p; q < na; ++q, ++b)
                        a[b] = p == q ? blk[static_cast<size_t>(p) * na + p]
                                      : blk[static_cast<size_t>(p) * na + q] + blk[static_cast<size_t>(q) * na + p];
            }
            dV[c].reset();
            auto rows = std::make_shared<Matrix>("env rows", n_p, ncol);
            C_DGEMM('T', 'N', n_p, ncol, nso, 1.0, half->pointer(0)[0], n_p, frame.C->pointer(0)[0] + col0, nmo, 0.0,
                    rows->pointer(0)[0], ncol);

            // FON channel: sum_i (df_i/dn_v) c_i^T dV c_i.
            std::vector<double> diag(static_cast<size_t>(frame.n_active));
            for (int i = 0; i < frame.n_active; ++i)
                diag[i] = C_DDOT(nso, frame.C_occ->pointer(0)[0] + frame.Ncore + i, n_p,
                                 half->pointer(0)[0] + frame.Ncore + i, n_p);
            std::vector<double> fon(static_cast<size_t>(frame.n_fon), 0.0);
            for (int v = 0; v < frame.n_fon; ++v)
                fon[v] = C_DDOT(frame.n_active, const_cast<double*>(frame.df.data()) + static_cast<size_t>(v) * frame.n_active,
                                1, diag.data(), 1);

            // rows <- blockdiag(2 I_core, G) rows.
            double** Rp = rows->pointer(0);
            for (int u = 0; u < frame.Ncore; ++u) C_DSCAL(ncol, 2.0, Rp[u], 1);
            if (frame.pol.diagonal) {
                for (int i = 0; i < frame.n_active; ++i)
                    C_DSCAL(ncol, frame.pol.G[static_cast<size_t>(i) * frame.n_active + i], Rp[frame.Ncore + i], 1);
            } else if (frame.n_active > 0) {
                act.resize(static_cast<size_t>(frame.n_active) * ncol);
                C_DCOPY(act.size(), Rp[frame.Ncore], 1, act.data(), 1);
                C_DGEMM('N', 'N', frame.n_active, ncol, frame.n_active, 1.0, const_cast<double*>(frame.pol.G.data()),
                        frame.n_active, act.data(), ncol, 0.0, Rp[frame.Ncore], ncol);
            }
            out.rows[c0 + c] = rows;
            out.fon[c0 + c] = std::move(fon);
        }
    }
    return out;
}

KernelBasis KernelBasis::span(int n_active) {
    KernelBasis kb;
    kb.n_active = n_active;
    kb.n = n_active * (n_active + 1) / 2;
    kb.B.assign(static_cast<size_t>(kb.n) * kb.n, 0.0);
    for (int b = 0; b < kb.n; ++b) kb.B[static_cast<size_t>(b) * kb.n + b] = 1.0;
    return kb;
}

KernelBasis KernelBasis::diagonal(int n_active, const std::vector<double>& d) {
    KernelBasis kb;
    kb.n_active = n_active;
    kb.n = n_active > 0 ? static_cast<int>(d.size()) / n_active : 0;
    const int n_b = n_active * (n_active + 1) / 2;
    kb.B.assign(static_cast<size_t>(n_b) * kb.n, 0.0);
    for (int c = 0; c < kb.n; ++c)
        for (int p = 0; p < n_active; ++p)
            kb.B[static_cast<size_t>(pair_index(p, p, n_active)) * kb.n + c] = d[static_cast<size_t>(c) * n_active + p];
    return kb;
}

void KernelBasis::active_block(int c, std::vector<double>& A) const {
    A.assign(static_cast<size_t>(n_active) * n_active, 0.0);
    span_to_block(B.data() + c, n, n_active, A.data());
}

EnvRows kernel_images(const EnvFrame& frame, const KernelBasis& basis, bool span, bool pol) {
    std::vector<double> A;
    return env_response(
        frame, basis.n,
        [&](int c) {
            basis.active_block(c, A);
            return frame.active_density(A);
        },
        0, frame.C->colspi()[0], span, pol);
}

}  // namespace reks
}  // namespace psi
