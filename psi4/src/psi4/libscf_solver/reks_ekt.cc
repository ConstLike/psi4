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

#include "reks_ekt.h"
#include "reks_math.h"
#include "reks_report.h"

#include "psi4/psi4-dec.h"
#include "psi4/physconst.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/vector.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <string>
#include <vector>

namespace psi {
namespace reks {
namespace ekt {

namespace {

/// Poles below this are flagged in the table.
constexpr double kWeakPole = 0.05;

}  // namespace

double max_asymmetry(const Matrix& A) {
    const int n = A.rowdim(0);
    double** a = A.pointer(0);
    double m = 0.0;
    for (int u = 0; u < n; ++u)
        for (int v = u + 1; v < n; ++v) m = std::max(m, std::abs(a[u][v] - a[v][u]));
    return m;
}

EktResult solve(const SharedMatrix& W, const SharedMatrix& D, int n_occ, double tau) {
    const int nmo = D->rowdim(0);
    if (D->nirrep() != 1 || W->nirrep() != 1 || D->coldim(0) != nmo ||
        W->rowdim(0) != nmo || W->coldim(0) != nmo)
        throw PSIEXCEPTION("reks::ekt::solve: W and D must be square C1 matrices of one size.");
    if (n_occ < 1 || n_occ > nmo)
        throw PSIEXCEPTION("reks::ekt::solve: n_occ = " + std::to_string(n_occ) +
                           " outside [1, nmo = " + std::to_string(nmo) + "].");
    const int no = n_occ;
    const int nv = nmo - no;
    double** Dp = D->pointer(0);

    {
        // The reduction below needs D[v][w] = 0 for v, w >= n_occ: the relaxed
        // density's virtual-virtual block is never written (the orbital response
        // couples occupied to virtual only), so its range lies in the occupied
        // space plus the span of the occupied-virtual rows.
        double vv = 0.0;
        for (int v = no; v < nmo; ++v)
            for (int w = no; w < nmo; ++w) vv = std::max(vv, std::abs(Dp[v][w]));
        if (vv > 1e-14 * std::max(1.0, D->absmax()))
            throw PSIEXCEPTION("reks::ekt::solve: D has a virtual-virtual block, max |D_vv| = " +
                               std::to_string(vv) + "; n_occ = " + std::to_string(no) +
                               " does not bound its occupied space.");
    }

    EktResult res;
    res.tau = tau;

    // W c_k = eps_k D c_k, c_k^T D c_k = 1 (eps_k = -IP_k), solved in the
    // natural orbitals of D whose occupation exceeds tau. Dyson vector
    // d_k = D c_k (spin-summed), pole_k = |d_k|^2 / 2 (per spin).
    //
    // Natural orbitals: with U = [[I_no, 0], [0, Qb]], Qb an orthonormal basis of
    // range(D_ov^T) (nv x m, m <= no), D = U T U^T with T = [[D_oo, D_ov Qb],
    // [(D_ov Qb)^T, 0]] of order r = no + m; the nmo - r directions orthogonal
    // to range(U) are exact null vectors of D.
    OvRangeBasis ov = ov_range_basis(Dp, no, nv);
    double* Qb = ov.Q.data();
    const int m = ov.m;
    const int r = no + m;
    res.n_null = nmo - r;
    auto T = std::make_shared<Matrix>("EKT reduced density", r, r);
    {
        double** Tp = T->pointer(0);
        for (int i = 0; i < no; ++i) std::copy(Dp[i], Dp[i] + no, Tp[i]);
        if (m > 0) {
            C_DGEMM('N', 'T', no, m, nv, 1.0, &Dp[0][no], nmo, Qb, nv, 0.0, &Tp[0][no], r);
            for (int i = 0; i < no; ++i)
                for (int j = 0; j < m; ++j) Tp[no + j][i] = Tp[i][no + j];
        }
    }
    auto V = std::make_shared<Matrix>("EKT reduced natural orbitals", r, r);
    auto p = std::make_shared<Vector>("EKT natural occupations", r);
    T->diagonalize(V, p, descending);
    int n_kept = 0;
    while (n_kept < r && p->get(n_kept) > tau) ++n_kept;
    if (n_kept == 0)
        throw PSIEXCEPTION("reks::ekt::solve: no eigenvalue of D exceeds REKS_EKT_OCC_TOL = " +
                           std::to_string(tau) + ".");
    res.nat_occ.assign(p->pointer(), p->pointer() + n_kept);
    res.dropped_occ.assign(p->pointer() + n_kept, p->pointer() + r);
    // N_k = U V_k: occupied rows verbatim, virtual rows through Qb.
    res.nat_orb = std::make_shared<Matrix>("EKT kept natural orbitals", nmo, n_kept);
    {
        double** Vp = V->pointer(0);
        double** Nk = res.nat_orb->pointer(0);
        for (int i = 0; i < no; ++i) std::copy(Vp[i], Vp[i] + n_kept, Nk[i]);
        if (m > 0)
            C_DGEMM('T', 'N', nv, n_kept, m, 1.0, Qb, nv, &Vp[no][0], r, 0.0,
                    &Nk[no][0], n_kept);
    }

    // Wt = p^-1/2 N_k^T W N_k p^-1/2, the metric-orthonormalized pencil.
    auto Wt = linalg::triplet(res.nat_orb, W, res.nat_orb, true, false, false);
    {
        std::vector<double> ps(n_kept);
        for (int a = 0; a < n_kept; ++a) ps[a] = 1.0 / std::sqrt(res.nat_occ[a]);
        double** w = Wt->pointer(0);
        for (int a = 0; a < n_kept; ++a)
            for (int b = 0; b < n_kept; ++b) w[a][b] *= ps[a] * ps[b];
    }
    // eps descending = IP ascending.
    res.ctilde = std::make_shared<Matrix>("EKT eigenvectors (kept-NO basis)", n_kept, n_kept);
    auto eps = std::make_shared<Vector>("EKT eps", n_kept);
    Wt->diagonalize(res.ctilde, eps, descending);
    res.ip.resize(n_kept);
    for (int k = 0; k < n_kept; ++k) res.ip[k] = -eps->get(k);

    // d_k = D c_k = N_k p^1/2 ct_k; the per-spin Dyson orbital is d_k / sqrt(2),
    // its norm squared the pole.
    auto S = std::make_shared<Matrix>("EKT scaled eigenvectors", n_kept, n_kept);
    res.pole.assign(n_kept, 0.0);
    {
        double** c = res.ctilde->pointer(0);
        double** s = S->pointer(0);
        for (int a = 0; a < n_kept; ++a) {
            const double f = std::sqrt(0.5 * res.nat_occ[a]);
            for (int k = 0; k < n_kept; ++k) {
                s[a][k] = f * c[a][k];
                res.pole[k] += s[a][k] * s[a][k];
            }
        }
    }
    res.dyson_mo = linalg::doublet(res.nat_orb, S);
    res.dyson_mo->set_name("EKT Dyson orbitals (MO)");
    return res;
}

void print_table(const EktResult& res, const std::string& state_label,
                 const std::vector<std::string>& mo_labels, const std::string& density,
                 bool spin_averaged) {
    if (!report::reports(2)) return;
    const int n_kept = static_cast<int>(res.ip.size());
    const int nmo = res.nat_orb->rowdim(0);
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { report::append_printf(buf, fmt, args...); };
    const std::string rule = report::table_rule(68);

    report::append_subsection(buf, state_label);
    buf.append("      k     IP [eV]         -IP [Eh]      pole   Dyson orbital (weight [%])\n");
    buf.append(rule);
    double** d = res.dyson_mo->pointer(0);
    std::vector<int> order(nmo);
    double pole_sum = 0.0;
    for (int k = 0; k < n_kept; ++k) {
        pole_sum += res.pole[k];
        // MO weights of the Dyson orbital, w_p = d_pk^2 / pole_k: the largest, then any above 5 %.
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(),
                         [&](int a, int b) { return std::abs(d[a][k]) > std::abs(d[b][k]); });
        std::string comp;
        for (int r = 0; r < nmo; ++r) {
            const int p = order[r];
            const double w = res.pole[k] > 0.0 ? 100.0 * d[p][k] * d[p][k] / res.pole[k] : 0.0;
            if (r > 0 && w <= 5.0) break;
            report::append_printf(comp, "%s%s %.1f", r ? ", " : "", mo_labels[p].c_str(), w);
        }
        put("      %-2d%11.3f%17.10f%10.5f   %s%s\n", k + 1, res.ip[k] * pc_hartree2ev, -res.ip[k],
            res.pole[k], comp.c_str(), res.pole[k] < kWeakPole ? "   weak" : "");
    }
    buf.append(rule);
    double tr_kept = 0.0;
    for (double p : res.nat_occ) tr_kept += p;
    // Eigenvalues below -tau are genuinely negative; |p| <= tau is the zero band.
    int n_neg = 0;
    double min_dropped = 0.0;
    for (double p : res.dropped_occ) {
        if (p < -res.tau) ++n_neg;
        min_dropped = std::min(min_dropped, p);
    }
    std::string foot;
    report::append_printf(foot, "Sum of poles %.5f = tr(%s)/2 over the %d kept natural orbitals of "
                                "%s (of %d: %d exact null, %zu dropped below REKS_EKT_OCC_TOL %.0e",
                          pole_sum, density.c_str(), n_kept, density.c_str(), nmo, res.n_null,
                          res.dropped_occ.size(), res.tau);
    if (n_neg > 0) report::append_printf(foot, ", %d of those negative, min %.3e", n_neg, min_dropped);
    foot += ").";
    if (std::abs(pole_sum - 0.5 * tr_kept) > 1e-8)
        report::append_printf(foot, " tr(%s_kept)/2 = %.10f differs.", density.c_str(), 0.5 * tr_kept);
    if (spin_averaged) foot += " Non-singlet ensemble: spin-averaged EKT.";
    report::append_legend(buf, foot);
    outfile->Printf(buf);
    if (report::reports(3) && !res.dropped_occ.empty()) {
        outfile->Printf("      dropped eigenvalues:");
        for (size_t i = 0; i < res.dropped_occ.size(); ++i)
            outfile->Printf("%s %.3e", (i && i % 6 == 0) ? "\n                          " : "",
                            res.dropped_occ[i]);
        outfile->Printf("\n");
    }
    if (report::reports(3)) res.dyson_mo->print();
}

void print_legend(int n_active) {
    if (!report::reports(2)) return;
    std::string buf("\n");
    std::string legend = "Ionization of the state, peak k of its photoelectron spectrum. IP = "
                         "ionization energy; pole = intensity of the peak (0..1, weak below 0.05); "
                         "Dyson orbital = the MOs the electron leaves from, with their share in %";
    if (n_active > 0)
        legend += "; (a).." + std::string("(") + report::orbital_label(n_active - 1) +
                  ") = active labels of Post-Iterations";
    report::append_legend(buf, legend + ".");
    outfile->Printf(buf);
}

}  // namespace ekt
}  // namespace reks
}  // namespace psi
