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

#include "reks_population.h"

#include "psi4/libqt/qt.h"

#include <cstddef>
#include <memory>
#include <vector>

namespace psi {
namespace reks {
namespace pop {

namespace {

// Columns [c0, c0 + n) of C as an nso x n matrix.
SharedMatrix column_block(const Matrix& C, int c0, int n) {
    const int nso = C.rowdim(0);
    auto B = std::make_shared<Matrix>(nso, n);
    if (n == 0) return B;
    double** src = C.pointer(0);
    double** dst = B->pointer(0);
    for (int mu = 0; mu < nso; ++mu)
        for (int k = 0; k < n; ++k) dst[mu][k] = src[mu][c0 + k];
    return B;
}

// M (nso x n) = A (nso x nso) B (nso x n).
SharedMatrix left_apply(const Matrix& A, const Matrix& B) {
    const int nso = A.rowdim(0);
    const int n = B.coldim(0);
    auto M = std::make_shared<Matrix>(nso, n);
    if (n > 0)
        C_DGEMM('N', 'N', nso, n, nso, 1.0, A.pointer(0)[0], nso, B.pointer(0)[0], n, 0.0,
                M->pointer(0)[0], n);
    return M;
}

// scale X Y^T (nso x nso), X and Y nso x n.
SharedMatrix outer(double scale, const Matrix& X, const Matrix& Y) {
    const int nso = X.rowdim(0);
    const int n = X.coldim(0);
    auto M = std::make_shared<Matrix>(nso, nso);
    if (n > 0)
        C_DGEMM('N', 'T', nso, nso, n, scale, X.pointer(0)[0], n, Y.pointer(0)[0], n, 0.0,
                M->pointer(0)[0], nso);
    return M;
}

// base + (X rho) Y^T, rho N x N row-major, X and Y nso x N.
SharedMatrix rank_n_update(const Matrix& base, const Matrix& X, const double* rho, const Matrix& Y) {
    const int nso = X.rowdim(0);
    const int N = X.coldim(0);
    auto M = base.clone();
    if (N == 0) return M;
    std::vector<double> T(static_cast<size_t>(nso) * N);
    C_DGEMM('N', 'N', nso, N, N, 1.0, X.pointer(0)[0], N, const_cast<double*>(rho), N, 0.0, T.data(), N);
    C_DGEMM('N', 'T', nso, nso, N, 1.0, T.data(), N, Y.pointer(0)[0], N, 1.0, M->pointer(0)[0], nso);
    return M;
}

// b[A * n_atom + B] = sum_{mu in A, nu in B, A != B} M_munu M_numu over the pairs nu < mu,
// each added to (A, B) and (B, A).
std::vector<double> pair_products(const Matrix& M, const std::vector<int>& atom_of, int n_atom) {
    const int nso = M.rowdim(0);
    double** m = M.pointer(0);
    std::vector<double> b(static_cast<size_t>(n_atom) * n_atom, 0.0);
    for (int mu = 0; mu < nso; ++mu) {
        const int A = atom_of[mu];
        for (int nu = 0; nu < mu; ++nu) {
            const int B = atom_of[nu];
            if (A == B) continue;
            const double v = m[mu][nu] * m[nu][mu];
            b[static_cast<size_t>(A) * n_atom + B] += v;
            b[static_cast<size_t>(B) * n_atom + A] += v;
        }
    }
    return b;
}

}  // namespace

BondViews make_bond_views(const Matrix& C, int n_core, int n_act, const Matrix& S,
                          const Matrix& S_half) {
    BondViews bv;
    SharedMatrix C_core = column_block(C, 0, n_core);
    bv.DcS = outer(2.0, *C_core, *left_apply(S, *C_core));
    SharedMatrix HC_core = left_apply(S_half, *C_core);
    bv.Lc = outer(2.0, *HC_core, *HC_core);
    bv.C_act = column_block(C, n_core, n_act);
    bv.SC_act = left_apply(S, *bv.C_act);
    bv.HC_act = left_apply(S_half, *bv.C_act);
    return bv;
}

std::vector<double> atom_operators(const Matrix& X, const Matrix& W,
                                   const std::vector<std::vector<int>>& atom_to_ao) {
    const int N = X.coldim(0);
    const size_t N2 = static_cast<size_t>(N) * N;
    double** x = X.pointer(0);
    double** w = W.pointer(0);
    std::vector<double> g(atom_to_ao.size() * N2, 0.0);
    for (size_t A = 0; A < atom_to_ao.size(); ++A) {
        double* gA = &g[A * N2];
        for (int mu : atom_to_ao[A])
            for (int p = 0; p < N; ++p)
                for (int q = 0; q < N; ++q)
                    gA[static_cast<size_t>(p) * N + q] += 0.5 * (x[mu][p] * w[mu][q] + w[mu][p] * x[mu][q]);
    }
    return g;
}

std::vector<double> atom_traces(const Matrix& M, const std::vector<std::vector<int>>& atom_to_ao) {
    double** m = M.pointer(0);
    std::vector<double> t(atom_to_ao.size(), 0.0);
    for (size_t A = 0; A < atom_to_ao.size(); ++A)
        for (int mu : atom_to_ao[A]) t[A] += m[mu][mu];
    return t;
}

DensityViews state_views(const BondViews& bv, const double* rho) {
    DensityViews v;
    v.DS = rank_n_update(*bv.DcS, *bv.C_act, rho, *bv.SC_act);
    v.L = rank_n_update(*bv.Lc, *bv.HC_act, rho, *bv.HC_act);
    return v;
}

DensityViews ao_views(const Matrix& S, const Matrix& S_half, const Matrix& P) {
    DensityViews v;
    v.DS = left_apply(P, S);
    v.L = left_apply(S_half, *left_apply(P, S_half));
    return v;
}

Charges charges(const DensityViews& v, const std::vector<std::vector<int>>& atom_to_ao,
                const std::vector<double>& Z) {
    Charges q;
    q.mulliken = atom_traces(*v.DS, atom_to_ao);
    q.lowdin = atom_traces(*v.L, atom_to_ao);
    for (size_t A = 0; A < Z.size(); ++A) {
        q.mulliken[A] = Z[A] - q.mulliken[A];
        q.lowdin[A] = Z[A] - q.lowdin[A];
    }
    return q;
}

BondIndices bond_indices(const DensityViews& v, const std::vector<int>& atom_of, int n_atom) {
    BondIndices b;
    b.mayer = pair_products(*v.DS, atom_of, n_atom);
    b.wiberg = pair_products(*v.L, atom_of, n_atom);
    return b;
}

}  // namespace pop
}  // namespace reks
}  // namespace psi
