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

#include "reks_math.h"
#include "reks_si_types.h"

#include "psi4/libqt/qt.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

namespace psi {
namespace reks {
namespace pop {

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

SharedMatrix column_gather(const Matrix& C, const std::vector<int>& cols) {
    const int nso = C.rowdim(0);
    const int n = static_cast<int>(cols.size());
    auto B = std::make_shared<Matrix>(nso, n);
    if (n == 0) return B;
    double** src = C.pointer(0);
    double** dst = B->pointer(0);
    for (int mu = 0; mu < nso; ++mu)
        for (int k = 0; k < n; ++k) dst[mu][k] = src[mu][cols[k]];
    return B;
}

namespace {

// Two-state denominator sqrt((D_mm - D_nn)^2 + 4 D_mn^2) below which V_mn is undefined (NaN),
// in electrons: D entries carry ~1e-13 roundoff, so a smaller denominator is roundoff over roundoff.
constexpr double kTwoStateDenFloor = 1.0e-10;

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

// M = base + (X rho) Y^T, rho N x N row-major, X and Y nso x N; M is allocated on first use
// and overwritten afterwards.
void rank_n_update(const Matrix& base, const Matrix& X, const double* rho, const Matrix& Y,
                   SharedMatrix& M) {
    const int nso = X.rowdim(0);
    const int N = X.coldim(0);
    if (M)
        M->copy(base);
    else
        M = base.clone();
    if (N == 0) return;
    std::vector<double> T(static_cast<size_t>(nso) * N);
    C_DGEMM('N', 'N', nso, N, N, 1.0, X.pointer(0)[0], N, const_cast<double*>(rho), N, 0.0, T.data(), N);
    C_DGEMM('N', 'T', nso, nso, N, 1.0, T.data(), N, Y.pointer(0)[0], N, 1.0, M->pointer(0)[0], nso);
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

std::vector<double> atom_products(const Matrix& X, const Matrix& W,
                                  const std::vector<std::vector<int>>& atom_to_ao) {
    const int N = X.coldim(0);
    const size_t N2 = static_cast<size_t>(N) * N;
    double** x = X.pointer(0);
    double** w = W.pointer(0);
    std::vector<double> y(atom_to_ao.size() * N2, 0.0);
    for (size_t A = 0; A < atom_to_ao.size(); ++A) {
        double* yA = &y[A * N2];
        for (int mu : atom_to_ao[A])
            for (int p = 0; p < N; ++p)
                for (int q = 0; q < N; ++q) yA[static_cast<size_t>(p) * N + q] += x[mu][p] * w[mu][q];
    }
    return y;
}

std::vector<double> atom_operators(const Matrix& X, const Matrix& W,
                                   const std::vector<std::vector<int>>& atom_to_ao) {
    const int N = X.coldim(0);
    const size_t N2 = static_cast<size_t>(N) * N;
    std::vector<double> g = atom_products(X, W, atom_to_ao);
    for (size_t A = 0; A < atom_to_ao.size(); ++A) {
        double* gA = &g[A * N2];
        for (int p = 0; p < N; ++p)
            for (int q = p; q < N; ++q) {
                const double s = 0.5 * (gA[static_cast<size_t>(p) * N + q] + gA[static_cast<size_t>(q) * N + p]);
                gA[static_cast<size_t>(p) * N + q] = s;
                gA[static_cast<size_t>(q) * N + p] = s;
            }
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

void state_views(const BondViews& bv, const double* rho, DensityViews& v) {
    rank_n_update(*bv.DcS, *bv.C_act, rho, *bv.SC_act, v.DS);
    rank_n_update(*bv.Lc, *bv.HC_act, rho, *bv.HC_act, v.L);
}

std::vector<double> active_pair_products(const std::vector<double>& Y, const double* q, int N,
                                         int n_atom) {
    const size_t N2 = static_cast<size_t>(N) * N;
    std::vector<double> b(static_cast<size_t>(n_atom) * n_atom, 0.0);
    if (N == 0 || n_atom == 0) return b;
    // P_A = Y_A q (one GEMM over the stacked atoms), P'_A = P_A^T, b_AB = <P_A, P'_B>_F.
    std::vector<double> P(static_cast<size_t>(n_atom) * N2), Pt(P.size());
    C_DGEMM('N', 'N', n_atom * N, N, N, 1.0, const_cast<double*>(Y.data()), N, const_cast<double*>(q),
            N, 0.0, P.data(), N);
    for (int A = 0; A < n_atom; ++A)
        for (int s = 0; s < N; ++s)
            for (int t = 0; t < N; ++t)
                Pt[A * N2 + static_cast<size_t>(s) * N + t] = P[A * N2 + static_cast<size_t>(t) * N + s];
    C_DGEMM('N', 'T', n_atom, n_atom, static_cast<int>(N2), 1.0, P.data(), static_cast<int>(N2),
            Pt.data(), static_cast<int>(N2), 0.0, b.data(), n_atom);
    for (int A = 0; A < n_atom; ++A) b[static_cast<size_t>(A) * n_atom + A] = 0.0;
    return b;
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

std::vector<double> fragment_populations(const double* rho, int N, const std::vector<double>& gL,
                                         const std::vector<int>& atom_fragment, int n_frag) {
    const size_t N2 = static_cast<size_t>(N) * N;
    const int n_atom = N > 0 ? static_cast<int>(gL.size() / N2) : 0;
    std::vector<double> pop(n_frag, 0.0);
    for (int A = 0; A < n_atom; ++A) {
        const double* g = &gL[static_cast<size_t>(A) * N2];
        double p = 0.0;
        for (size_t pq = 0; pq < N2; ++pq) p += rho[pq] * g[pq];
        pop[atom_fragment[A]] += p;
    }
    return pop;
}

ExcitonDescriptors exciton_descriptors(const double* T, const double* delta, int N,
                                       const std::vector<double>& gL,
                                       const std::array<std::vector<double>, 3>& d_act,
                                       const std::array<std::vector<double>, 6>& q_act,
                                       const std::vector<int>& atom_fragment, int n_frag,
                                       const double* pop_I, const double* pop_J) {
    ExcitonDescriptors out;
    const size_t N2 = static_cast<size_t>(N) * N;
    const int n_atom = N > 0 ? static_cast<int>(gL.size() / N2) : 0;
    out.omega_atoms.assign(static_cast<size_t>(n_atom) * n_atom, 0.0);
    out.hole_atoms.assign(n_atom, 0.0);
    out.particle_atoms.assign(n_atom, 0.0);
    if (n_frag >= 2) {
        out.hole_fragments.assign(n_frag, 0.0);
        out.particle_fragments.assign(n_frag, 0.0);
    }

    lapack_diagonalize(delta, N, out.delta_eigenvalues, out.delta_eigenvectors);
    canonical_eigenbasis(out.delta_eigenvalues, out.delta_eigenvectors, N, kDegenerateEigen);
    for (double lambda : out.delta_eigenvalues)
        if (lambda > 0.0) out.moments[kExcPromotion] += lambda;

    if (n_frag >= 2) {
        out.charge_fragments.resize(n_frag);
        for (int F = 0; F < n_frag; ++F) out.charge_fragments[F] = pop_J[F] - pop_I[F];
    }

    double norm2 = 0.0;
    for (size_t pq = 0; pq < N2; ++pq) norm2 += T[pq] * T[pq];
    out.moments[kExcOmega] = 0.5 * norm2;
    out.defined = norm2 > 0.0;
    if (!out.defined) return out;

    // Y = [gL^A T]_A and W = [gL^B T^T]_B stacked (n_atom N x N); gL^B is symmetric, so
    // T gL^B = W_B^T and Omega_AB = <gL^A T, T gL^B>_F / 2 = <Y_A, W_B^T>_F / 2.
    if (n_atom > 0) {
        std::vector<double> Y(static_cast<size_t>(n_atom) * N2);
        std::vector<double> W(static_cast<size_t>(n_atom) * N2);
        C_DGEMM('N', 'N', n_atom * N, N, N, 1.0, const_cast<double*>(gL.data()), N,
                const_cast<double*>(T), N, 0.0, Y.data(), N);
        C_DGEMM('N', 'T', n_atom * N, N, N, 1.0, const_cast<double*>(gL.data()), N,
                const_cast<double*>(T), N, 0.0, W.data(), N);
        for (int B = 0; B < n_atom; ++B) {
            double* w = &W[static_cast<size_t>(B) * N2];
            for (int p = 0; p < N; ++p)
                for (int q = p + 1; q < N; ++q) std::swap(w[p * N + q], w[q * N + p]);
        }
        C_DGEMM('N', 'T', n_atom, n_atom, static_cast<int>(N2), 0.5, Y.data(), static_cast<int>(N2), W.data(),
                static_cast<int>(N2), 0.0, out.omega_atoms.data(), n_atom);
        for (int A = 0; A < n_atom; ++A)
            for (int B = 0; B < n_atom; ++B) {
                const double om = out.omega_atoms[static_cast<size_t>(A) * n_atom + B];
                out.hole_atoms[A] += om;
                out.particle_atoms[B] += om;
            }
    }

    // G_h = T T^T, G_e = T^T T.
    std::vector<double> Gh(N2), Ge(N2), P(N2), W(N2);
    C_DGEMM('N', 'T', N, N, N, 1.0, const_cast<double*>(T), N, const_cast<double*>(T), N, 0.0, Gh.data(), N);
    C_DGEMM('T', 'N', N, N, N, 1.0, const_cast<double*>(T), N, const_cast<double*>(T), N, 0.0, Ge.data(), N);
    auto frob = [&](const double* a, const double* b, double scale) {
        double s = 0.0;
        for (size_t pq = 0; pq < N2; ++pq) s += a[pq] * b[pq];
        return scale * s;
    };
    // Diagonal quadrupole components xx, yy, zz in the packed xx,xy,xz,yy,yz,zz order.
    constexpr std::array<int, 3> kQuadDiagonal = {0, 3, 5};
    std::array<double, 3> rh{}, re{};
    double rh2 = 0.0, re2 = 0.0, rhre = 0.0;
    const double inv = 1.0 / norm2;
    for (int a = 0; a < 3; ++a) {
        const double* d = d_act[a].data();
        rh[a] = frob(d, Gh.data(), -inv);
        re[a] = frob(d, Ge.data(), -inv);
        const double* q = q_act[kQuadDiagonal[a]].data();
        rh2 += frob(q, Gh.data(), -inv);
        re2 += frob(q, Ge.data(), -inv);
        // tr(T^T x T x) = <T, x T x>_F; the two sign flips of x = -d cancel.
        C_DGEMM('N', 'N', N, N, N, 1.0, const_cast<double*>(d), N, const_cast<double*>(T), N, 0.0, P.data(), N);
        C_DGEMM('N', 'N', N, N, N, 1.0, P.data(), N, const_cast<double*>(d), N, 0.0, W.data(), N);
        rhre += frob(T, W.data(), inv);
    }
    double dhe2 = 0.0, rh_sq = 0.0, re_sq = 0.0, rh_re = 0.0;
    for (int a = 0; a < 3; ++a) {
        dhe2 += (re[a] - rh[a]) * (re[a] - rh[a]);
        rh_sq += rh[a] * rh[a];
        re_sq += re[a] * re[a];
        rh_re += rh[a] * re[a];
    }
    const double sigma_h = std::sqrt(rh2 - rh_sq);
    const double sigma_e = std::sqrt(re2 - re_sq);
    out.moments[kExcDhe] = std::sqrt(dhe2);
    out.moments[kExcSigmaH] = sigma_h;
    out.moments[kExcSigmaE] = sigma_e;
    out.moments[kExcDexc] = std::sqrt(rh2 + re2 - 2.0 * rhre);
    out.moments[kExcReh] = (rhre - rh_re) / (sigma_h * sigma_e);

    if (n_frag < 2) return out;
    // OmNorm_FG over fragments, row F = hole, column G = particle; h_F, e_G unnormalized.
    std::vector<double> om(static_cast<size_t>(n_frag) * n_frag, 0.0);
    const double inv_omega = 1.0 / out.moments[kExcOmega];
    for (int A = 0; A < n_atom; ++A)
        for (int B = 0; B < n_atom; ++B) {
            const double om_ab = out.omega_atoms[static_cast<size_t>(A) * n_atom + B];
            om[static_cast<size_t>(atom_fragment[A]) * n_frag + atom_fragment[B]] += om_ab * inv_omega;
            out.hole_fragments[atom_fragment[A]] += om_ab;
            out.particle_fragments[atom_fragment[B]] += om_ab;
        }
    double ct = 0.0, sum_i = 0.0, sum_f = 0.0, sum_del = 0.0, pos = 0.0;
    for (int F = 0; F < n_frag; ++F) {
        double row = 0.0, col = 0.0;
        for (int G = 0; G < n_frag; ++G) {
            row += om[static_cast<size_t>(F) * n_frag + G];
            col += om[static_cast<size_t>(G) * n_frag + F];
            if (G != F) ct += om[static_cast<size_t>(F) * n_frag + G];
        }
        sum_i += row * row;
        sum_f += col * col;
        sum_del += 0.25 * (row + col) * (row + col);
        pos += (F + 1) * 0.5 * (row + col);
    }
    out.fragment.assign(kFragColumns, 0.0);
    out.fragment[kFragCT] = ct;
    out.fragment[kFragPRi] = 1.0 / sum_i;
    out.fragment[kFragPRf] = 1.0 / sum_f;
    out.fragment[kFragPR] = 0.5 * (out.fragment[kFragPRi] + out.fragment[kFragPRf]);
    out.fragment[kFragDEL] = 1.0 / sum_del;
    out.fragment[kFragPOS] = pos;
    return out;
}

std::vector<FragmentCouplings> fragment_couplings(
    const std::vector<double>& charges_L, const std::vector<double>& charges_M,
    const std::vector<double>& tr_charges_L, const std::vector<double>& tr_charges_M,
    const std::vector<double>& rho_adiab, const std::vector<double>& gL,
    const std::vector<double>& energies, int n_rep, int N, const std::vector<int>& atom_fragment,
    int n_frag, int spin2, const std::vector<double>& spins_L, const std::vector<double>& tr_spins_L) {
    std::vector<FragmentCouplings> out;
    if (n_frag < 2 || atom_fragment.empty() || n_rep < 2 || N < 1 || rho_adiab.empty() ||
        charges_L.empty() || charges_M.empty())
        return out;
    const int n_atom = static_cast<int>(atom_fragment.size());
    const size_t N2 = static_cast<size_t>(N) * N;

    // V_mn = (E_n - E_m) D_mn / sqrt((D_mm - D_nn)^2 + 4 D_mn^2) over the n states s0..s0+n-1,
    // D row-major n x n; contrast[m * n + k] = |D_mm - D_kk|, both symmetric.
    auto two_state = [&](const std::vector<double>& D, int n, int s0, std::vector<double>& V,
                         std::vector<double>& contrast) {
        V.assign(static_cast<size_t>(n) * n, 0.0);
        contrast.assign(static_cast<size_t>(n) * n, 0.0);
        for (int m = 0; m < n; ++m)
            for (int k = m + 1; k < n; ++k) {
                const double dmk = D[static_cast<size_t>(m) * n + k];
                const double diff = D[static_cast<size_t>(m) * n + m] - D[static_cast<size_t>(k) * n + k];
                const double den = std::sqrt(diff * diff + 4.0 * dmk * dmk);
                const double v = den >= kTwoStateDenFloor ? (energies[s0 + k] - energies[s0 + m]) * dmk / den
                                           : std::numeric_limits<double>::quiet_NaN();
                V[static_cast<size_t>(m) * n + k] = v;
                V[static_cast<size_t>(k) * n + m] = v;
                contrast[static_cast<size_t>(m) * n + k] = std::abs(diff);
                contrast[static_cast<size_t>(k) * n + m] = std::abs(diff);
            }
    };

    // Fragment sums q^F_mn, [F][m * n_rep + n].
    auto fragment_charges = [&](const std::vector<double>& st, const std::vector<double>& tr) {
        std::vector<double> qf(static_cast<size_t>(n_frag) * n_rep * n_rep, 0.0);
        for (int m = 0; m < n_rep; ++m)
            for (int n = m; n < n_rep; ++n) {
                const double* q = m == n ? &st[static_cast<size_t>(m) * n_atom]
                                         : &tr[static_cast<size_t>(si_pair_index(m, n, n_rep)) * n_atom];
                for (int A = 0; A < n_atom; ++A) {
                    double* f = &qf[static_cast<size_t>(atom_fragment[A]) * n_rep * n_rep];
                    f[static_cast<size_t>(m) * n_rep + n] += q[A];
                    if (n != m) f[static_cast<size_t>(n) * n_rep + m] += q[A];
                }
            }
        return qf;
    };
    const auto qL = fragment_charges(charges_L, tr_charges_L);
    const auto qM = fragment_charges(charges_M, tr_charges_M);
    const bool spin = !spins_L.empty();
    const auto sL = spin ? fragment_charges(spins_L, tr_spins_L) : std::vector<double>{};

    // x^F = (1/2) T W_F^T with T the stacked T_m (rows m = 1..n_rep-1, N^2 columns) and
    // W_F rows G^F T_n + T_n G^F.
    const int n_exc = n_rep - 1;
    std::vector<double> xf;
    if (n_rep >= 3 && spin2 < 2) {
        std::vector<double> Tst(static_cast<size_t>(n_exc) * N2);
        for (int m = 1; m < n_rep; ++m)
            std::copy_n(&rho_adiab[static_cast<size_t>(m) * N2], N2, &Tst[static_cast<size_t>(m - 1) * N2]);
        xf.assign(static_cast<size_t>(n_frag) * n_exc * n_exc, 0.0);
        std::vector<double> GF(N2), W(static_cast<size_t>(n_exc) * N2);
        for (int F = 0; F < n_frag; ++F) {
            std::fill(GF.begin(), GF.end(), 0.0);
            for (int A = 0; A < n_atom; ++A)
                if (atom_fragment[A] == F)
                    for (size_t pq = 0; pq < N2; ++pq) GF[pq] += gL[static_cast<size_t>(A) * N2 + pq];
            C_DGEMM('N', 'N', n_exc * N, N, N, 1.0, Tst.data(), N, GF.data(), N, 0.0, W.data(), N);
            for (int m = 0; m < n_exc; ++m)
                C_DGEMM('N', 'N', N, N, N, 1.0, GF.data(), N, &Tst[static_cast<size_t>(m) * N2], N, 1.0,
                        &W[static_cast<size_t>(m) * N2], N);
            C_DGEMM('N', 'T', n_exc, n_exc, static_cast<int>(N2), 0.5, Tst.data(), static_cast<int>(N2),
                    W.data(), static_cast<int>(N2), 0.0, &xf[static_cast<size_t>(F) * n_exc * n_exc], n_exc);
        }
    }

    const size_t nq = static_cast<size_t>(n_rep) * n_rep;
    const size_t nx = static_cast<size_t>(n_exc) * n_exc;
    std::vector<double> D;
    for (int F = 0; F < n_frag; ++F)
        for (int G = F + 1; G < n_frag; ++G) {
            FragmentCouplings c;
            c.F = F;
            c.G = G;
            c.n_rep = n_rep;
            D.resize(nq);
            for (size_t k = 0; k < nq; ++k) D[k] = qL[F * nq + k] - qL[G * nq + k];
            two_state(D, n_rep, 0, c.fcd_lowdin, c.fcd_lowdin_contrast);
            for (size_t k = 0; k < nq; ++k) D[k] = qM[F * nq + k] - qM[G * nq + k];
            two_state(D, n_rep, 0, c.fcd_mulliken, c.fcd_mulliken_contrast);
            if (spin) {
                for (size_t k = 0; k < nq; ++k) D[k] = sL[F * nq + k] - sL[G * nq + k];
                two_state(D, n_rep, 0, c.fsd, c.fsd_contrast);
            }
            if (!xf.empty()) {
                D.resize(nx);
                for (size_t k = 0; k < nx; ++k) D[k] = xf[F * nx + k] - xf[G * nx + k];
                two_state(D, n_exc, 1, c.fed, c.fed_contrast);
            }
            out.push_back(std::move(c));
        }
    return out;
}

}  // namespace pop
}  // namespace reks
}  // namespace psi
