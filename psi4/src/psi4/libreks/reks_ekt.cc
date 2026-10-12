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
#include <string>
#include <vector>

namespace psi {
namespace reks {
namespace ekt {

namespace {

/// Poles below this are flagged in the table.
constexpr double kWeakPole = 0.05;

/// Smallest margin outside [0, 1] a strength may take before its row is flagged unphysical.
constexpr double kStrengthMargin = 1.0e-2;

/// Poles whose leading MO has an unrelaxed occupation below this are flagged.
constexpr double kLowOccupation = 0.1;

/// Header of the Dyson-composition column.
const std::string kDysonHead = "Dyson orbital (MO share [%])";

/// V (n x n, columns) = eigenvectors of Matrix::diagonalize(..., descending), eigenvalues e.
/// In place: canonical_eigenbasis on -e (ascending), i.e. canonical basis per degenerate span,
/// fixed phases.
void canonical_descending_eigenbasis(Matrix& V, const Vector& e) {
    const int n = V.rowdim(0);
    std::vector<double> neg_e(n);
    for (int c = 0; c < n; ++c) neg_e[c] = -e.get(c);
    double* v = V.pointer(0)[0];
    std::vector<double> vecs(v, v + static_cast<size_t>(n) * n);
    canonical_eigenbasis(neg_e, vecs, n, kDegenerateEigen);
    std::copy(vecs.begin(), vecs.end(), v);
}

/// Row groups of an EKT table, in print order: numbered peaks, low-occupation poles,
/// unphysical poles.
enum RowGroup { kPeak = 0, kLowOcc, kUnphysical, kGroups };

/// One pole of an EKT table: IP (Eh), strength, occ cell, flag text, Dyson composition.
struct Row {
    double ip = 0.0;
    double pole = 0.0;
    std::string occ, flag, comp;
    RowGroup group = kPeak;
};

/// EKT table of one state: rows by IP, foot text, e_rel = EktState::E_rel; unphysical /
/// low_occ = a row is in that group; active / off_half / weak = a row carries that flag.
struct Table {
    std::vector<Row> rows;
    std::string foot;
    double e_rel = 0.0;
    bool unphysical = false;
    bool low_occ = false;
    bool active = false;
    bool off_half = false;
    bool weak = false;
};

// Rows by IP ascending. occ of pole k = st.mo_occ[p] of the MO p with the largest |d_pk| (the
// leading MO of its Dyson orbital); group kLowOcc for occ < kLowOccupation, kUnphysical for
// IP < 0 or a strength outside [0, 1] by more than the margin. A row that is not unphysical is
// flagged "active" when its leading MO is active (is_active[p] != 0), and "off occ/2" when in
// addition |strength - occ/2| exceeds the margin.
Table format_table(const EktState& st, const std::vector<std::string>& mo_labels, int label_w,
                   const std::vector<char>& is_active, const std::string& density) {
    const EktResult& res = st.res;
    const int n_kept = static_cast<int>(res.ip.size());
    const int nmo = res.nat_orb->rowdim(0);
    Table t;
    t.e_rel = st.E_rel;
    double** d = res.dyson_mo->pointer(0);
    std::vector<int> order;
    order.reserve(nmo);
    double pole_sum = 0.0;
    // Dropped occupations p < -tau are counted as negative; |p| <= tau is the zero band.
    int n_neg = 0;
    double min_dropped = 0.0;
    for (double p : res.dropped_occ) {
        if (p < -res.tau) ++n_neg;
        min_dropped = std::min(min_dropped, p);
    }
    // Strengths leave [0, 1] by up to the most negative eigenvalue of a non-N-representable
    // density; a row is flagged beyond that margin (at least kStrengthMargin) or for IP < 0.
    const double margin = std::max(kStrengthMargin, -min_dropped);
    for (int k = 0; k < n_kept; ++k) {
        pole_sum += res.pole[k];
        // MO weights of the Dyson orbital, w_p = d_pk^2 / pole_k: the largest (first index on a
        // tie), then the others above 5 % by |d_pk| descending, index order on ties.
        auto weight = [&](int p) {
            return res.pole[k] > 0.0 ? 100.0 * d[p][k] * d[p][k] / res.pole[k] : 0.0;
        };
        int lead = 0;
        for (int p = 1; p < nmo; ++p)
            if (std::abs(d[p][k]) > std::abs(d[lead][k])) lead = p;
        order.clear();
        order.push_back(lead);
        for (int p = 0; p < nmo; ++p)
            if (p != lead && weight(p) > 5.0) order.push_back(p);
        std::stable_sort(order.begin() + 1, order.end(),
                         [&](int a, int b) { return std::abs(d[a][k]) > std::abs(d[b][k]); });
        std::string comp;
        report::append_printf(comp, "%-*s %5.1f", label_w, mo_labels[lead].c_str(), weight(lead));
        for (size_t r = 1; r < order.size(); ++r)
            report::append_printf(comp, ", %s %.1f", mo_labels[order[r]].c_str(), weight(order[r]));
        const bool known = !st.mo_occ.empty();
        const double occ = known ? st.mo_occ[order[0]] : 0.0;
        std::string occ_cell = "-";
        if (known) {
            occ_cell.clear();
            report::append_printf(occ_cell, "%.5f", occ);
        }
        Row row;
        row.ip = res.ip[k];
        row.pole = res.pole[k];
        row.occ = occ_cell;
        row.comp = comp;
        auto add_flag = [&](const char* f) {
            row.flag += (row.flag.empty() ? "" : " + ") + std::string(f);
        };
        if (res.ip[k] < 0.0 || res.pole[k] < -margin || res.pole[k] > 1.0 + margin) {
            row.group = kUnphysical;
            add_flag("unphysical");
        } else {
            if (known && occ < kLowOccupation) {
                row.group = kLowOcc;
                add_flag("low-occ");
            }
            if (is_active[order[0]]) {
                add_flag("active");
                t.active = true;
            }
            if (known && is_active[order[0]] && std::abs(res.pole[k] - 0.5 * occ) > margin) {
                add_flag("off occ/2");
                t.off_half = true;
            }
            if (res.pole[k] < kWeakPole) {
                add_flag("weak");
                t.weak = true;
            }
        }
        t.unphysical = t.unphysical || row.group == kUnphysical;
        t.low_occ = t.low_occ || row.group == kLowOcc;
        t.rows.push_back(std::move(row));
    }
    // Sum rule: sum_k pole_k = (1/2) sum_i n_i over the kept natural occupations n_i.
    double tr_kept = 0.0;
    for (double p : res.nat_occ) tr_kept += p;
    report::append_printf(t.foot,
                          "%d rows = one per natural orbital of %s with occupation > %.0e; sum of strengths = %.5f "
                          "(sum rule: half the sum of these occupations).",
                          n_kept, density.c_str(), res.tau, pole_sum);
    if (std::abs(pole_sum - 0.5 * tr_kept) > 1e-8)
        report::append_printf(t.foot, "\nSum rule violated: half the sum of occupations = %.10f.", 0.5 * tr_kept);
    if (n_neg > 0)
        report::append_printf(t.foot,
                              "\n%s: %d negative natural occupations, lowest %.3e; strengths may leave 0..1 by as much.",
                              density.c_str(), n_neg, min_dropped);
    if (st.spin_averaged)
        t.foot += "\nNon-singlet state: spin-averaged EKT; strength = alpha/beta average of the pole strengths.";
    return t;
}

// Header and body of table t: Peak (4) + IP (11) + E(cation)-E(<ref_label>) (cat_w, when
// ref_label is not empty and t.e_rel != 0, i.e. not the reference state's own table:
// IP + t.e_rel) + eps (13) + Strength (10) + occ(MO) (9) + Dyson
// composition (comp_w) + Flag. Groups in RowGroup order, by IP within a group; kPeak rows
// numbered 1, 2, ..., the others Peak "-".
void render_table(const Table& t, const std::string& ref_label, int comp_w, std::string& head,
                  std::string& body) {
    const std::string cat_head = "E(cation)-E(" + ref_label + ") [eV]";
    const int cat_w = ref_label.empty() || t.e_rel == 0.0 ? 0 : static_cast<int>(cat_head.size()) + 2;
    auto line = [&](std::string& out, const std::string& s) {
        out += s;
        while (!out.empty() && out.back() == ' ') out.pop_back();
        out.push_back('\n');
    };
    std::string h;
    report::append_printf(h, "      %4s%11s", "Peak", "IP [eV]");
    if (cat_w > 0) report::append_printf(h, "%*s", cat_w, cat_head.c_str());
    report::append_printf(h, "%13s%10s%9s   %-*s", "eps [Eh]", "Strength", "occ(MO)", comp_w,
                          kDysonHead.c_str());
    h += "   Flag";
    line(head, h);
    int peak = 0;
    for (int g = kPeak; g < kGroups; ++g)
        for (const Row& r : t.rows) {
            if (r.group != g) continue;
            const std::string peak_cell = g == kPeak ? std::to_string(++peak) : "-";
            std::string s;
            report::append_printf(s, "      %4s%11.3f", peak_cell.c_str(), r.ip * pc_hartree2ev);
            if (cat_w > 0)
                report::append_printf(s, "%*.3f", cat_w, (r.ip + t.e_rel) * pc_hartree2ev);
            report::append_printf(s, "%13.6f%10.5f%9s   %-*s", -r.ip, r.pole, r.occ.c_str(), comp_w,
                                  r.comp.c_str());
            s += "   " + r.flag;
            line(body, s);
        }
}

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
    canonical_descending_eigenbasis(*V, *p);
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
    canonical_descending_eigenbasis(*res.ctilde, *eps);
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

void print_section(const std::vector<EktState>& states, const std::vector<std::string>& mo_labels,
                   const std::string& density, const std::vector<int>& active_mos,
                   const std::string& ref_label, bool xc_functional) {
    if (!report::reports(2) || states.empty()) return;
    std::vector<char> is_active(mo_labels.size(), 0);
    for (int p : active_mos) is_active[p] = 1;
    std::vector<Table> tables;
    tables.reserve(states.size());
    bool unphysical = false;
    bool low_occ = false;
    bool active = false;
    bool off_half = false;
    bool weak = false;
    int comp_w = static_cast<int>(kDysonHead.size());
    // The leading MO label is padded to the widest label so its share lines up across rows.
    int label_w = 0;
    for (const auto& l : mo_labels) label_w = std::max(label_w, static_cast<int>(l.size()));
    for (const EktState& st : states) {
        tables.push_back(format_table(st, mo_labels, label_w, is_active, density));
        const Table& t = tables.back();
        unphysical = unphysical || t.unphysical;
        low_occ = low_occ || t.low_occ;
        active = active || t.active;
        off_half = off_half || t.off_half;
        weak = weak || t.weak;
        for (const Row& r : t.rows) comp_w = std::max(comp_w, static_cast<int>(r.comp.size()));
    }
    // One rule for every table of the section, as wide as its widest line.
    std::vector<std::string> heads(states.size()), bodies(states.size());
    std::string all_lines;
    for (size_t i = 0; i < states.size(); ++i) {
        render_table(tables[i], ref_label, comp_w, heads[i], bodies[i]);
        all_lines += heads[i] + bodies[i];
    }
    const std::string rule = report::fitted_rule(all_lines);

    for (size_t i = 0; i < states.size(); ++i) {
        const Table& t = tables[i];
        std::string buf = std::string(i ? "\n" : "") + "      " + states[i].label + "\n";
        buf.append(heads[i]).append(rule).append(bodies[i]).append(rule);
        report::append_legend(buf, t.foot);
        report::strip_negative_zeros(buf);
        outfile->Printf(buf);
        const EktResult& res = states[i].res;
        if (report::reports(3) && !res.dropped_occ.empty()) {
            outfile->Printf("      dropped eigenvalues:");
            for (size_t j = 0; j < res.dropped_occ.size(); ++j)
                outfile->Printf("%s %.3e", (j && j % 6 == 0) ? "\n                          " : "",
                                res.dropped_occ[j]);
            outfile->Printf("\n");
        }
        if (report::reports(3)) res.dyson_mo->print();
    }

    std::string legend = "IP = EKT vertical ionization energy";
    const bool cat_col = !ref_label.empty() && std::any_of(tables.begin(), tables.end(),
                                                           [](const Table& t) { return t.e_rel != 0.0; });
    if (cat_col)
        legend += "; E(cation)-E(" + ref_label + ") = IP + E(state) - E(" + ref_label + ")";
    legend += "; eps = -IP.\n"
              "Strength = pole strength per spin orbital (0..1), ~ occ(MO)/2 for a Dyson orbital dominated by one MO;\n"
              "occ(MO) = unrelaxed occupation of the leading MO; Dyson orbital = MO shares d_p^2/Strength in %.";
    std::vector<std::string> flag_items;
    if (active) flag_items.push_back("active = ionization from an active MO, IP error of order 1 eV possible");
    if (off_half) flag_items.push_back("off occ/2 = strength differs from occ(MO)/2");
    if (low_occ) flag_items.push_back("low-occ = ionization from a weakly occupied MO (occ(MO) < 0.1), not numbered");
    if (weak) flag_items.push_back("weak = strength < 0.05");
    if (unphysical) flag_items.push_back("unphysical = IP < 0 or strength outside 0..1, not numbered");
    // One flag per line, aligned after "Flag: ".
    for (size_t i = 0; i < flag_items.size(); ++i)
        legend += (i ? ";\n      " : "\nFlag: ") + flag_items[i];
    if (!flag_items.empty()) legend += ".";
    legend += density == "D"
                  ? "\nW, D = generalized Fock matrix and fractional-occupation density of the SA-REKS ensemble."
                  : "\nW, " + density + " = relaxed energy-weighted density and relaxed density of the state.";
    legend += xc_functional ? "\nAbsolute IPs carry a functional-dependent shift; only peak spacings are reliable."
                            : "\nHF exchange: absolute IPs need no shift (Koopmans' theorem).";
    std::string buf("\n");
    report::append_legend(buf, legend);
    outfile->Printf(buf);
}

}  // namespace ekt
}  // namespace reks
}  // namespace psi
