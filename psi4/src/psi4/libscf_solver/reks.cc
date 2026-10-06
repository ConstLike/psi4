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

#include "reks.h"
#include "reks_arch.h"
#include "reks_cpreks.h"
#include "reks_grad_arch.h"
#include "reks_diis_step.h"
#include "reks_objectives.h"
#include "reks_response.h"
#include "reks_ekt.h"
#include "reks_simplex.h"
#include "reks_si.h"
#include "reks_rdm.h"
#include "reks_naturals.h"
#include "reks_report.h"
#include "reks_fon_relax.h"

#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/process.h"
#include "psi4/libpsio/psio.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/vector.h"
#include "psi4/libmints/factory.h"
#include "psi4/lib3index/dfhelper.h"
#include "psi4/libfock/jk.h"
#include "psi4/libfock/v.h"
#include "psi4/libfunctional/superfunctional.h"
#include "psi4/libqt/qt.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libmints/gshell.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/mintshelper.h"
#include "psi4/libmints/multipoles.h"
#include "psi4/libmints/quadrupole.h"
#include "psi4/physconst.h"

#include <cmath>
#include <cctype>
#include <algorithm>
#include <string>
#include <array>
#include <limits>
#include <map>
#include <set>
#include <unordered_set>
#include <cassert>
#include <chrono>
#include <tuple>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <numeric>

namespace psi {
namespace scf {

using reks::report::reports;
using reks::ScopedStage;

namespace {

// Bond-index table rows: atom pairs with a Mayer or Wiberg index at or above this.
constexpr double kBondIndexPrintMin = 0.1;
// Leading NTO weights printed per transition.
constexpr int kNtoPrintWeights = 3;
// NTO weights, PR and exciton shape descriptors print "-" for a transition with Omega below
// this (no orbital picture).
constexpr double kOrbitalPictureOmegaMin = 0.05;
// A fragment coupling prints "-" when the two states differ by less than this in fragment
// charge (FCD, e) or excitation (FED), |D_II - D_JJ|: the two-state formula
// V = dE D_IJ / sqrt((D_II - D_JJ)^2 + 4 D_IJ^2) then tends to dE/2 or divides noise.
constexpr double kFragmentContrastMin = 0.1;
// An FCD row is marked ill-conditioned when its Lowdin and Mulliken V_F differ in sign or
// in magnitude by more than this factor.
constexpr double kFragmentPartitionRatio = 2.0;

// Writes a finished table buffer to outfile, "-0.0..0" values without their sign.
void print_text(std::string& buf) {
    reks::report::strip_negative_zeros(buf);
    outfile->Printf(buf);
}

// Orbital energy list of Post-Iterations: "header", then "<rank><irrep> <energy>" entries,
// three per line; "header (none)" when empty.
void print_orbital_list(const std::string& header,
                        const std::vector<std::pair<double, std::pair<std::string, int>>>& orbs) {
    if (orbs.empty()) {
        outfile->Printf("      %s (none)\n\n", header.c_str());
        return;
    }
    std::string buf = "      " + header + "\n\n";
    for (size_t i = 0; i < orbs.size(); ++i) {
        buf += i % 3 == 0 ? "      " : "  ";
        reks::report::append_printf(buf, "%4d%-4s%11.6f", orbs[i].second.second,
                                    orbs[i].second.first.c_str(), orbs[i].first);
        if (i % 3 == 2 || i + 1 == orbs.size()) buf.push_back('\n');
    }
    buf.push_back('\n');
    outfile->Printf(buf);
}

// Length- and velocity-form oscillator strengths of one pair disagree: either exceeds 1e-3 and
// f_vel / f_len lies outside [1/3, 3].
bool gauge_mismatch(double f_len, double f_vel) {
    constexpr double kGaugeFlagMin = 1.0e-3;
    constexpr double kGaugeFlagRatio = 3.0;
    return (f_len > kGaugeFlagMin || f_vel > kGaugeFlagMin) &&
           (f_vel * kGaugeFlagRatio < f_len || f_vel > kGaugeFlagRatio * f_len);
}

// Legend clause of the "*" gauge flag on f_len and f_vel.
const char* const kGaugeFlagLegend =
    "* = length and velocity forms differ by more than a factor of 3 (tested when f_len or f_vel > 1e-3):\n"
    "the hypervirial relation |p| = dE |mu| does not hold for these approximate states; f is qualitative only.";

// Sign clause of every transition quantity (state-vector signs carry no convention).
const std::string kStateSignClause =
    "sign set by the arbitrary phases of the state vectors (Adiabatic states)";

// Origin of every unrelaxed state or transition property.
const std::string kModelDensityClause =
    "densities of the model wavefunction (Adiabatic states)";

// Main configurations of a State summary row: the one of largest |w_j| when |w_j| >= 0.1 %,
// then every further one of |w_j| >= 25 %.
constexpr double kSummaryLeadFloor = 0.1;
constexpr double kSummaryLeadMin = 25.0;

// `exc` with the active letter after each active MO label: "8A->9A" -> "8A(b)->9A(c)" for
// active_mo_indices = {6, 7, 8, 9} (MO p + 1 labelled "<p + 1>A", letter orbital_label).
std::string with_active_letters(const std::string& exc, const std::vector<int>& active_mo_indices) {
    std::string out;
    const size_t n = exc.size();
    for (size_t i = 0; i < n;) {
        const bool starts = std::isdigit(static_cast<unsigned char>(exc[i])) &&
                            (i == 0 || !std::isalnum(static_cast<unsigned char>(exc[i - 1])));
        if (!starts) {
            out.push_back(exc[i++]);
            continue;
        }
        size_t j = i;
        while (j < n && std::isdigit(static_cast<unsigned char>(exc[j]))) ++j;
        if (j == n || exc[j] != 'A') {
            out.append(exc, i, j - i);
            i = j;
            continue;
        }
        const int mo = std::stoi(exc.substr(i, j - i)) - 1;
        out.append(exc, i, j + 1 - i);
        const auto it = std::find(active_mo_indices.begin(), active_mo_indices.end(), mo);
        if (it != active_mo_indices.end())
            out += "(" +
                   reks::report::orbital_label(static_cast<int>(it - active_mo_indices.begin())) +
                   ")";
        i = j + 1;
    }
    return out;
}

// Active-orbital content of configuration K of cassette c when its catalog definition is a
// combination of pair products (config_excitation covers the single products): the pairs of
// one pairing scheme, the scheme of the geminals whose FONs K reads (scheme 0 when it reads
// none). A read geminal (p,q) is closed shell: Phi_0 (nothing printed) or, for a DES type,
// Phi_2 "p,p->q,q"; every other pair of the scheme is a triplet pair "p->q".
// Active orbital p is MO active_mo_indices[p] (0-based), printed 1-based with irrep "A". ""
// unless every pair has two orbitals, the name has no open-shell singlet pair and
// 2 x (triplet pairs) = spin2.
std::string combination_excitation(const reks::studio::Cassette& c, int K, int spin2,
                                   const std::vector<int>& active_mo_indices) {
    const char* def = c.config_definition(K);
    if (def == nullptr || std::string(def).compare(0, 2, "A[") == 0) return "";
    const std::string name = reks::report::si_config_name(c, K);
    if (name.find("OSS") != std::string::npos) return "";
    const reks::studio::GeminalTemplate* tpl = c.geminal_templates();
    if (tpl == nullptr) return "";
    const reks::studio::ConfigDepView dep = c.config_dep(K);
    std::vector<int> closed;
    for (int gen = 0; gen < reks::studio::kMaxGen; ++gen)
        for (int g : dep.geminal_reads[gen])
            if (std::find(closed.begin(), closed.end(), g) == closed.end()) closed.push_back(g);
    const int scheme = closed.empty() ? 0 : tpl[closed[0]].scheme;
    for (int g : closed)
        if (tpl[g].scheme != scheme) return "";
    const int n_act = static_cast<int>(active_mo_indices.size());
    auto mo = [&](int p) { return std::to_string(active_mo_indices[p] + 1) + "A"; };
    const bool excited = name.find("DES") != std::string::npos;
    std::string doubles, triplets;
    int n_triplet = 0;
    for (int g = 0; g < c.n_geminals(); ++g) {
        if (tpl[g].scheme != scheme) continue;
        if (tpl[g].orb_n != 2) return "";
        const int p = c.geminal_orbital(g, 0);
        const int q = c.geminal_orbital(g, 1);
        if (p < 0 || q < 0 || p >= n_act || q >= n_act) return "";
        if (std::find(closed.begin(), closed.end(), g) != closed.end()) {
            if (excited)
                doubles += (doubles.empty() ? "" : ", ") + mo(p) + "," + mo(p) + "->" + mo(q) +
                           "," + mo(q);
        } else {
            triplets += (triplets.empty() ? "" : ", ") + mo(p) + "->" + mo(q);
            ++n_triplet;
        }
    }
    if (n_triplet == 0 || 2 * n_triplet != spin2) return "";
    return doubles + (doubles.empty() ? "" : ", ") + triplets;
}

// One row of the State summary: a printed SI state, its energy E, the lowest energy E_low of
// its cassette K, root k; lambda and f_len of the absorption from the reference state (empty
// off the reference cassette); lead = its leading configurations; weights = (catalog index,
// max(w_j, 0)) of each of its configurations, w_j the Chirgwin-Coulson weight as a fraction;
// alt = K is a later cassette of its spin; gauge_flag = f_len carries the "*" of
// gauge_mismatch (f_len then ends in " *" or two blanks).
struct StateSummaryRow {
    double E = 0.0;
    double E_low = 0.0;
    int K = 0;
    int k = 0;
    bool alt = false;
    bool gauge_flag = false;
    std::string label, spin, lambda, f_len, lead;
    std::vector<std::pair<int, double>> weights;
};

// Configurations of one SI cassette with overlap |S| >= kTwinOverlapMin count as one class in
// the weight similarity; an alternative-list state without a first-list state of similarity
// >= kClosestMin has no closest state.
constexpr double kTwinOverlapMin = 0.95;
constexpr double kClosestMin = 0.5;

// Pairs of catalog indices (K_a, K_b) of the configurations of `cassette` with
// |S_ab| >= kTwinOverlapMin, S = the SI overlap matrix of `sir`.
std::vector<std::pair<int, int>> twin_configurations(const reks::studio::Cassette& cassette,
                                                     const reks::SIResult& sir) {
    std::vector<std::pair<int, int>> twins;
    const reks::BlockedMatrix& S = sir.overlap;
    for (int c = 0; c < S.n_blocks(); ++c) {
        const std::vector<int>& idx = S.blocks[c];
        const int b = S.dim(c);
        const double* tile = S.tile(c);
        for (int r = 0; r < b; ++r)
            for (int s = r + 1; s < b; ++s)
                if (std::abs(tile[static_cast<size_t>(r) * b + s]) >= kTwinOverlapMin)
                    twins.emplace_back(cassette.K_indices[idx[r]], cassette.K_indices[idx[s]]);
    }
    return twins;
}

// Twin classes of the cassettes of rows a and b: catalog indices K joined by the twin pairs of
// either cassette (union-find); class ids 0..n-1 ascend with the root index. of_a[j] = class of
// a.weights[j], of_b[j] = class of b.weights[j]; every row of a cassette lists its
// configurations in the same order, so the classes serve all row pairs of the two cassettes.
struct TwinClasses {
    int n = 0;
    std::vector<int> of_a, of_b;
};

TwinClasses twin_classes(const StateSummaryRow& a, const StateSummaryRow& b,
                         const std::vector<std::pair<int, int>>& twins_a,
                         const std::vector<std::pair<int, int>>& twins_b) {
    std::map<int, int> parent;
    for (const auto& w : a.weights) parent[w.first] = w.first;
    for (const auto& w : b.weights) parent[w.first] = w.first;
    auto root = [&](int K) {
        while (parent[K] != K) K = parent[K] = parent[parent[K]];
        return K;
    };
    for (const auto* twins : {&twins_a, &twins_b})
        for (const auto& [Ka, Kb] : *twins) {
            if (parent.count(Ka) == 0 || parent.count(Kb) == 0) continue;
            parent[root(Ka)] = root(Kb);
        }
    std::map<int, int> id;
    for (const auto& w : a.weights) id[root(w.first)] = 0;
    for (const auto& w : b.weights) id[root(w.first)] = 0;
    TwinClasses out;
    for (auto& kv : id) kv.second = out.n++;
    out.of_a.reserve(a.weights.size());
    out.of_b.reserve(b.weights.size());
    for (const auto& w : a.weights) out.of_a.push_back(id[root(w.first)]);
    for (const auto& w : b.weights) out.of_b.push_back(id[root(w.first)]);
    return out;
}

// Weight similarity of states a and b over the twin classes C of their cassettes:
//   sim = sum_C min(W_a(C), W_b(C)),   W_x(C) = sum_{K in C} weights_x[K].
double weight_similarity(const StateSummaryRow& a, const StateSummaryRow& b,
                         const TwinClasses& classes) {
    std::vector<double> Wa(classes.n, 0.0), Wb(classes.n, 0.0);
    for (size_t j = 0; j < a.weights.size(); ++j) Wa[classes.of_a[j]] += a.weights[j].second;
    for (size_t j = 0; j < b.weights.size(); ++j) Wb[classes.of_b[j]] += b.weights[j].second;
    double sim = 0.0;
    for (int c = 0; c < classes.n; ++c) sim += std::min(Wa[c], Wb[c]);
    return sim;
}

// Text table of `cells` under `heads` at the six-space indent: columns separated by two
// spaces (three before the free-text last column), left[c] = left-aligned; rules as wide as
// the widest of header and rows.
std::string summary_table(const std::vector<std::string>& heads, const std::vector<bool>& left,
                          const std::vector<std::vector<std::string>>& cells) {
    std::vector<size_t> w(heads.size());
    for (size_t c = 0; c + 1 < heads.size(); ++c) {
        w[c] = heads[c].size();
        for (const auto& row : cells) w[c] = std::max(w[c], row[c].size());
    }
    auto line = [&](std::string& out, const std::vector<std::string>& v) {
        out += "      ";
        for (size_t c = 0; c < v.size(); ++c) {
            if (c > 0) out += c + 1 == v.size() ? "   " : "  ";
            if (c + 1 == v.size())
                out += v[c];
            else
                reks::report::append_printf(out, left[c] ? "%-*s" : "%*s", static_cast<int>(w[c]),
                                            v[c].c_str());
        }
        while (!out.empty() && out.back() == ' ') out.pop_back();
        out.push_back('\n');
    };
    std::string head, body;
    line(head, heads);
    for (const auto& row : cells) line(body, row);
    const std::string rule = reks::report::fitted_rule(head + body);
    return head + rule + body + rule;
}

// "State summary": the states of the first cassette of each spin sorted by energy (ties by
// cassette, then root), E - E_ref in eV and kcal/mol from the reference state ref_label; then
// "Alternative configuration lists": the states of later cassettes of a spin, by cassette and
// root, with E - E_ref, E - E_low and the closest first-list state: the printed state of the
// first cassette of the same spin of largest weight_similarity (twins[K] = the
// twin_configurations of cassette K), none below kClosestMin.
void print_state_summary(std::vector<StateSummaryRow> rows, double E_ref,
                         const std::string& ref_label,
                         const std::vector<std::vector<std::pair<int, int>>>& twins) {
    if (rows.empty()) return;
    std::vector<StateSummaryRow> main_rows, alt_rows;
    for (auto& r : rows) (r.alt ? alt_rows : main_rows).push_back(std::move(r));
    std::stable_sort(main_rows.begin(), main_rows.end(),
                     [](const StateSummaryRow& a, const StateSummaryRow& b) {
                         if (a.E != b.E) return a.E < b.E;
                         if (a.K != b.K) return a.K < b.K;
                         return a.k < b.k;
                     });
    std::stable_sort(alt_rows.begin(), alt_rows.end(),
                     [](const StateSummaryRow& a, const StateSummaryRow& b) {
                         if (a.K != b.K) return a.K < b.K;
                         return a.k < b.k;
                     });
    auto ev = [](double dE) {
        std::string s;
        reks::report::append_printf(s, "%.3f", dE * pc_hartree2ev);
        return s;
    };
    auto eh = [](double E) {
        std::string s;
        reks::report::append_printf(s, "%.12f", E);
        return s;
    };
    auto kcal = [](double dE) {
        std::string s;
        reks::report::append_printf(s, "%.2f", dE * pc_hartree2kcalmol);
        return s;
    };
    const std::string de_head = "E-E(" + ref_label + ") [eV]";
    const std::string dk_head = "E-E(" + ref_label + ") [kcal/mol]";
    const std::string lead_head = "Main configurations (w_j in %)";
    const bool gauge_flag = std::any_of(main_rows.begin(), main_rows.end(),
                                        [](const StateSummaryRow& r) { return r.gauge_flag; });
    // f_len cells of a gauge-checked cassette end in the flag column (" *" or two blanks); the
    // header and the "-" cells then carry two blanks there so they align with the digits.
    const bool f_flag_col =
        std::any_of(main_rows.begin(), main_rows.end(), [](const StateSummaryRow& r) {
            return !r.f_len.empty() && (r.f_len.back() == '*' || r.f_len.back() == ' ');
        });
    const std::string f_pad = f_flag_col ? "  " : "";

    // Closest first-list state of each alternative state (index into main_rows, -1 = none):
    // the state of the same spin of largest weight_similarity >= kClosestMin; d_exc = (E - E_low)
    // of the alternative state minus that of its closest state.
    // first_K = the first cassette of the alternative rows' spins when it is one cassette, -1
    // otherwise.
    std::vector<int> closest_of(alt_rows.size(), -1);
    std::vector<double> closest_sim(alt_rows.size(), 0.0), d_exc(alt_rows.size(), 0.0);
    int first_K = -2;
    std::map<std::pair<int, int>, TwinClasses> classes;
    for (size_t a = 0; a < alt_rows.size(); ++a) {
        const StateSummaryRow& s = alt_rows[a];
        double best = kClosestMin;
        for (size_t m = 0; m < main_rows.size(); ++m) {
            const StateSummaryRow& r = main_rows[m];
            if (r.spin != s.spin) continue;
            first_K = first_K == -2 || first_K == r.K ? r.K : -1;
            auto it = classes.find({s.K, r.K});
            if (it == classes.end())
                it = classes.emplace(std::make_pair(s.K, r.K),
                                     twin_classes(s, r, twins[s.K], twins[r.K]))
                         .first;
            const double sim = weight_similarity(s, r, it->second);
            if (sim >= best && (closest_of[a] < 0 || sim > best)) {
                closest_of[a] = static_cast<int>(m);
                best = sim;
            }
        }
        if (closest_of[a] < 0) continue;
        const StateSummaryRow& c = main_rows[closest_of[a]];
        closest_sim[a] = best;
        d_exc[a] = (s.E - s.E_low) - (c.E - c.E_low);
    }

    std::vector<std::vector<std::string>> cells;
    for (const StateSummaryRow& s : main_rows)
        cells.push_back({s.label, eh(s.E), ev(s.E - E_ref), kcal(s.E - E_ref),
                         s.lambda.empty() ? "-" : s.lambda, s.f_len.empty() ? "-" + f_pad : s.f_len,
                         s.lead});
    std::string buf = "\n  ==> State summary <==\n\n" +
                      summary_table({"State", "E [Eh]", de_head, dk_head, "lambda [nm]",
                                     "f_len" + f_pad, lead_head},
                                    {true, false, false, false, false, false, true}, cells);
    reks::report::append_legend(
        buf, "Printed states of the first cassette of each spin multiplicity, ordered by energy.\n"
             "lambda, f_len: - for a spin multiplicity other than " + ref_label + "'s (no spin-orbit coupling).\n"
             "Main configurations: the largest |w_j| (>= 0.1 %), then every further |w_j| >= 25 %." +
                 (gauge_flag ? "\n" + std::string(kGaugeFlagLegend) : std::string()));

    if (!alt_rows.empty()) {
        cells.clear();
        for (size_t a = 0; a < alt_rows.size(); ++a) {
            const StateSummaryRow& s = alt_rows[a];
            std::string closest_cell = "-", d_cell = "-";
            if (closest_of[a] >= 0) {
                closest_cell.clear();
                reks::report::append_printf(closest_cell, "%s (%.0f %%)",
                                            main_rows[closest_of[a]].label.c_str(),
                                            100.0 * closest_sim[a]);
                d_cell = ev(d_exc[a]);
            }
            cells.push_back({s.label, eh(s.E), ev(s.E - E_ref), kcal(s.E - E_ref),
                             ev(s.E - s.E_low), closest_cell, d_cell, s.lead});
        }
        const std::string in_first =
            first_K >= 0 ? "cassette " + std::to_string(first_K) : "the first list of its spin";
        reks::report::append_subsection(buf, "Alternative configuration lists");
        buf += summary_table({"State", "E [Eh]", de_head, dk_head, "E-E(own lowest) [eV]",
                              "Closest in " + in_first, "dE_exc - closest [eV]", lead_head},
                             {true, false, false, false, false, true, false, true}, cells);
        reks::report::append_legend(
            buf, "Closest = state of the first list of largest weight overlap sum_j min(w_j(A), w_j(B)) >= 50 %\n"
                 "(configurations of |S| >= 0.95 merged); dE_exc = E-E(own lowest).");
    }
    print_text(buf);
}

// nrow x ncol matrix from the row-major array v[r * ncol + c].
SharedMatrix flat_matrix(const std::string& name, const double* v, int nrow, int ncol) {
    auto M = std::make_shared<Matrix>(name, nrow, ncol);
    const size_t n = static_cast<size_t>(nrow) * ncol;
    if (n > 0) std::copy(v, v + n, M->pointer(0)[0]);
    return M;
}

// Rows of an array packed over the pairs I < J < n (si_pair_index) that hold the pairs
// I < J < m, in their packed order over m.
std::vector<int> leading_pair_rows(int m, int n) {
    std::vector<int> rows;
    rows.reserve(static_cast<size_t>(std::max(0, m * (m - 1) / 2)));
    for (int I = 0; I < m; ++I)
        for (int J = I + 1; J < m; ++J) rows.push_back(reks::si_pair_index(I, J, n));
    return rows;
}

// rows.size() x ncol matrix of the listed rows of the row-major array v (row stride ncol).
SharedMatrix gathered_rows(const std::string& name, const double* v, int ncol,
                           const std::vector<int>& rows) {
    auto M = std::make_shared<Matrix>(name, static_cast<int>(rows.size()), ncol);
    if (ncol == 0) return M;
    for (size_t r = 0; r < rows.size(); ++r)
        std::copy(v + static_cast<size_t>(rows[r]) * ncol,
                  v + static_cast<size_t>(rows[r] + 1) * ncol, M->pointer(0)[r]);
    return M;
}

// "<rank + 1><irrep>" of an MO of 0-based energy rank.
std::string mo_rank_label(int rank, const std::string& irrep) {
    return std::to_string(rank + 1) + irrep;
}

// Fragment descriptors exist only for a molecule of >= 2 real fragments (atom_fragments).
bool has_fragments(const std::vector<reks::pop::ExcitonDescriptors>& exc) {
    return std::any_of(exc.begin(), exc.end(),
                       [](const reks::pop::ExcitonDescriptors& e) { return !e.fragment.empty(); });
}

// AO columns C_act X (nso x N) of an active-space matrix X (N x N, row-major).
SharedMatrix ao_columns(const std::string& name, const SharedMatrix& C_act, const double* X, int N) {
    const int nso = C_act->rowdim(0);
    auto M = std::make_shared<Matrix>(name, nso, N);
    C_DGEMM('N', 'N', nso, N, N, 1.0, C_act->pointer(0)[0], N, const_cast<double*>(X), N, 0.0,
            M->pointer(0)[0], N);
    return M;
}

// Atom labels "<symbol><1-based index>", e.g. C1, H3.
std::vector<std::string> atom_labels(const Molecule& mol) {
    std::vector<std::string> atom(mol.natom());
    for (int A = 0; A < mol.natom(); ++A) atom[A] = mol.label(A) + std::to_string(A + 1);
    return atom;
}

// Theta = Q - tr(Q)/3 * 1 of a quadrupole packed xx,xy,xz,yy,yz,zz.
std::array<double, 6> traceless(const std::array<double, 6>& q) {
    const double t = (q[0] + q[3] + q[5]) / 3.0;
    return {q[0] - t, q[1], q[2], q[3] - t, q[4], q[5] - t};
}

// Fragment (0-based) of every atom of mol, in the atoms_ order Molecule builds: the
// fragments' full-atom ranges in turn, dummy atoms ("X") skipped. Empty for a
// molecule of one fragment. Empty, with the reason in `skipped`, when a fragment is
// ghost or absent or an atom is a ghost (Z = 0): such atoms leave the real atom list
// or carry basis functions without electrons, so the fragment descriptors are not
// defined.
std::vector<int> atom_fragments(const Molecule& mol, std::string& skipped) {
    skipped.clear();
    const auto& ranges = mol.get_fragments();
    if (ranges.size() < 2) return {};
    const auto& types = mol.get_fragment_types();
    std::vector<int> frag;
    frag.reserve(mol.natom());
    for (size_t f = 0; f < ranges.size(); ++f) {
        if (types[f] != Molecule::Real) {
            skipped = "fragment " + std::to_string(f + 1) + " is ghost or absent";
            return {};
        }
        for (int a = ranges[f].first; a < ranges[f].second; ++a)
            if (mol.fsymbol(a) != "X") frag.push_back(static_cast<int>(f));
    }
    for (int A = 0; A < mol.natom(); ++A)
        if (mol.Z(A) == 0.0) {
            skipped = "atom " + std::to_string(A + 1) + " is a ghost";
            return {};
        }
    return frag;
}

// Nuclear charges Z_A (ECP-reduced, as OEProp).
std::vector<double> nuclear_charges(const Molecule& mol) {
    std::vector<double> Z(mol.natom());
    for (int A = 0; A < mol.natom(); ++A) Z[A] = mol.Z(A);
    return Z;
}

// RAII guard for the global timer_on/timer_off registry. A throw between on
// and off would leave the timer running and poison every later run in the
// same process ("Timer ... is already on"); scope exit always turns it off.
class ScopedTimer {
   public:
    explicit ScopedTimer(const char* key) : key_(key) { timer_on(key_); }
    ~ScopedTimer() { timer_off(key_); }
    ScopedTimer(const ScopedTimer&) = delete;
    ScopedTimer& operator=(const ScopedTimer&) = delete;

   private:
    std::string key_;
};

// Returns true iff user assigned a value to either form of an alias pair.
bool alias_changed(Options& opts,
                   const std::string& primary,
                   const std::string& alias) {
    return opts[primary].has_changed() || opts[alias].has_changed();
}

// Returns the Data entry for whichever alias the user set; throws if both
// were set. Precondition: alias_changed() holds, else returns primary's
// (default-valued) Data.
Data& read_alias(Options& opts,
                 const std::string& primary,
                 const std::string& alias) {
    const bool p = opts[primary].has_changed();
    const bool a = opts[alias].has_changed();
    if (p && a) {
        reks::report::input_error("Specify only one of '" + primary + "' and '" + alias +
                                  "' (both were set).");
    }
    return a ? opts[alias] : opts[primary];
}

// One config-pool entry -> the global K indices it names. A bulk token ("full" =
// whole sector block; a config type = every config of that type; "sps" = the
// spin-projected base; "single-scheme[:N]" / "mixed-scheme[:N]" = the pairing-
// scheme selections; a pattern with '*' or '?' = the names it matches) expands to
// many, a config name to one.
std::vector<int> resolve_config_entry(const reks::studio::Catalog& cat,
                                      const std::string& tok) {
    std::vector<int> bulk = reks::studio::expand_config_token(cat, tok);
    if (!bulk.empty()) return bulk;
    const int K = reks::studio::find_config_index(cat, tok);
    if (K < 0)
        reks::report::input_error(
            "Unknown REKS config token '" + tok +
            "'. Use the keyword 'full', 'sps', 'single-scheme[:N]', 'mixed-scheme[:N]', "
            "a name pattern with '*' or '?', a config type (" +
            reks::studio::config_types_csv(cat) +
            "), or a config name (" +
            reks::studio::config_names_csv(cat) + ").");
    return {K};
}

// "exclude:X" (also 'exclude-X' / 'exclude_X', since the PSithon array parser
// splits an element on ':') -> X, else empty.
std::string exclude_payload(const std::string& tok) {
    const std::string key = "exclude";
    if (tok.size() <= key.size() + 1) return {};
    for (size_t i = 0; i < key.size(); ++i)
        if (std::tolower(static_cast<unsigned char>(tok[i])) != key[i]) return {};
    const char sep = tok[key.size()];
    if (sep != ':' && sep != '-' && sep != '_') return {};
    return tok.substr(key.size() + 1);
}

// One config-pool array (flat SA list or one SI row) -> global K indices. A
// string element is a config-pool entry, or "exclude:<entry>", which subtracts
// what that entry names from everything the list adds, whatever their order. A
// numeric element is a sector-LOCAL int index (shifted by the selected sector's
// config_start). No range/dup validation here.
std::vector<int> parse_config_indices(Data& arr, const reks::studio::Catalog& cat,
                                      bool allow_exclude) {
    const int config_start = cat.sector_config_start();
    std::vector<int> out;
    std::set<int> dropped;
    const int n = static_cast<int>(arr.size());
    out.reserve(n);
    for (int i = 0; i < n; ++i) {
        const std::string t = arr[i].type();
        if (t != "string" && t != "istring") {
            out.push_back(config_start + static_cast<int>(arr[i].to_double()));
            continue;
        }
        const std::string tok = arr[i].to_string();
        const std::string drop = exclude_payload(tok);
        if (drop.empty()) {
            const std::vector<int> add = resolve_config_entry(cat, tok);
            out.insert(out.end(), add.begin(), add.end());
            continue;
        }
        if (!allow_exclude)
            reks::report::input_error(
                "SA_REKS_CONFIGS: '" + tok +
                "' is not allowed in an SA block, whose weights follow the typed "
                "order; list the configs the block keeps instead.");
        const std::vector<int> gone = resolve_config_entry(cat, drop);
        dropped.insert(gone.begin(), gone.end());
    }
    if (!dropped.empty()) {
        std::vector<int> kept;
        kept.reserve(out.size());
        for (int K : out)
            if (dropped.count(K) == 0) kept.push_back(K);
        out.swap(kept);
    }
    return out;
}

// Nesting depth of one option entry: scalar = 0, list of scalars (or empty
// list) = 1, list of lists = 2, and so on.
int entry_depth(Data& d) {
    if (!d.is_array()) return 0;
    int mx = 0;
    for (int i = 0; i < static_cast<int>(d.size()); ++i) mx = std::max(mx, entry_depth(d[i]));
    return 1 + mx;
}

// Roots named by one inner list of SI_REKS_PROPERTY_FOR for a cassette of spin 2S.
// Entries are root indices or strings of comma-separated items, each a root or an
// inclusive range a..b; a root is a 0-based index or a state label
// (report::state_label: S{k}, or X{k+1} for 2S > 0) whose letter must be the cassette's.
std::vector<int> parse_state_list(Data& list, int spin2, int cassette) {
    const std::string where = "SI_REKS_PROPERTY_FOR (cassette " + std::to_string(cassette) + ")";
    const std::string letter = reks::report::state_letter(spin2);
    auto upper = [](std::string s) {
        for (char& c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        return s;
    };
    auto parse_root = [&](const std::string& tok) {
        size_t d = 0;
        while (d < tok.size() && std::isalpha(static_cast<unsigned char>(tok[d]))) ++d;
        const std::string num = tok.substr(d);
        if (num.empty() || num.find_first_not_of("0123456789") != std::string::npos)
            reks::report::input_error(where + ": '" + tok + "' is neither a state index nor a "
                                      "state label.");
        const int k = std::stoi(num);
        if (d == 0) return k;
        if (upper(tok.substr(0, d)) != upper(letter))
            reks::report::input_error(where + ": label '" + tok + "' does not name a state of a " +
                                      reks::report::spin_name(spin2) + " cassette (letter " +
                                      letter + ").");
        if (spin2 > 0 && k < 1)
            reks::report::input_error(where + ": " + reks::report::spin_name(spin2) +
                                      " states count from " + letter + "1.");
        return spin2 == 0 ? k : k - 1;
    };
    std::vector<int> roots;
    for (int i = 0; i < static_cast<int>(list.size()); ++i) {
        const std::string t = list[i].type();
        if (t != "string" && t != "istring") {
            roots.push_back(list[i].to_integer());
            continue;
        }
        std::string s = list[i].to_string();
        s.erase(std::remove_if(s.begin(), s.end(),
                               [](unsigned char c) { return std::isspace(c); }),
                s.end());
        size_t pos = 0;
        while (pos <= s.size()) {
            const size_t comma = std::min(s.find(',', pos), s.size());
            const std::string item = s.substr(pos, comma - pos);
            const size_t dots = item.find("..");
            if (dots == std::string::npos) {
                roots.push_back(parse_root(item));
            } else {
                const int a = parse_root(item.substr(0, dots));
                const int b = parse_root(item.substr(dots + 2));
                if (b < a) reks::report::input_error(where + ": empty range '" + item + "'.");
                for (int k = a; k <= b; ++k) roots.push_back(k);
            }
            pos = comma + 1;
        }
    }
    return roots;
}

// Qualify a wavefunction-variable name by run sector s. Sector 0 keeps the exact
// existing name (byte-stable single-sector output). Sector s > 0 becomes
// "REKS SECTOR s <tail>", where <tail> drops a leading "REKS " when present so
// REKS-prefixed names do not stutter ("REKS FON" -> "REKS SECTOR 1 FON"; SSR-
// prefixed names keep their prefix -> "REKS SECTOR 1 SSR ENERGIES K=0").
std::string sector_psivar_name(int s, const std::string& name) {
    if (s == 0) return name;
    const std::string reks_prefix = "REKS ";
    const std::string tail =
        (name.rfind(reks_prefix, 0) == 0) ? name.substr(reks_prefix.size()) : name;
    return "REKS SECTOR " + std::to_string(s) + " " + tail;
}

// Free FON variables of block (run sector s, generation gen), counted off the same
// layout the gradient engine lays the joint vector out in.
int n_free_fon_dofs(int s, int gen, const reks::studio::Cassette& cass) {
    return static_cast<int>(reks::sector_fon_dofs(s, gen, cass).size());
}

// Phases of the microstate MO sweeps (UV::compute_V_microstates_mo) run since the last
// reset, then the counter starts over for the next phase's sweeps.
void log_mo_sweep_split(psi::UV* uv, const char* label) {
    if (!uv) return;
    const psi::UV::MoSweepSplit& s = uv->mo_sweep_split();
    if (s.calls == 0) return;
    outfile->Printf("[TIME] %s microstate sweeps (%d calls, thread-summed s): prologue=%.2f xc_x=%.2f "
                    "xc_d1=%.2f tap=%.2f flush=%.2f (scatter %.2f) meta=%.2f e1=%.2f | proj wall=%.2f\n",
                    label, s.calls, s.prologue, s.xc_x, s.xc_d1, s.tap, s.flush, s.scatter, s.meta, s.e1,
                    s.proj);
    uv->reset_mo_sweep_split();
    const psi::UV::ResponseSplit& r = uv->response_split();
    if (r.calls == 0) return;
    outfile->Printf("[TIME] %s kernel response sweeps (%d calls, thread-summed s): prologue=%.2f strings=%.2f "
                    "xc_eval=%.2f xc_copy=%.2f pieces=%.2f kernel=%.2f project=%.2f\n",
                    label, r.calls, r.prologue, r.strings, r.xc_eval, r.xc_copy, r.pieces, r.kernel, r.project);
    uv->reset_response_split();
}

}  // anonymous namespace

REKS::REKS(SharedWavefunction ref_wfn, std::shared_ptr<SuperFunctional> func)
    : HF(ref_wfn, func, Process::environment.options, PSIO::shared_object()) {
    reks_common_init();
}

REKS::REKS(SharedWavefunction ref_wfn, std::shared_ptr<SuperFunctional> func, Options& options,
           std::shared_ptr<PSIO> psio)
    : HF(ref_wfn, func, options, psio) {
    reks_common_init();
}

REKS::~REKS() {
    if (uv_potential_) {
        uv_potential_->finalize();
    }
    if (rv_potential_) {
        rv_potential_->finalize();
    }
}

void REKS::setup_potential() {
    if (functional_->needs_xc()) {
        // The microstate XC sweeps evaluate the semilocal functional at each
        // microstate density. GRAC reshapes the potential after this clone is
        // taken (HF::subclass_init sets the shift on the RV potential only), and
        // VV10 is a nonlocal functional of one density with no per-microstate
        // energy or potential here: both would be silently dropped from the
        // ensemble energy and Focks.
        if (options_.get_double("DFT_GRAC_SHIFT") != 0.0)
            reks::report::input_error(
                "DFT_GRAC_SHIFT is not available with REKS: the asymptotic correction "
                "enters no microstate XC potential.", false);
        if (functional_->needs_vv10())
            reks::report::input_error(
                "VV10 nonlocal correlation (" + functional_->name() + ") is not available "
                "with REKS: no per-microstate VV10 energy or potential; choose a "
                "functional without the -V/NL term.", false);
        polarized_functional_ = functional_->build_polarized();
        uv_potential_ = std::make_shared<psi::UV>(polarized_functional_, basisset_, options_);
        uv_potential_->initialize();
        uv_potential_->xc_split();

        // Both potentials integrate the same molecule with the same options, so one grid serves both.
        rv_potential_ = std::make_shared<psi::RV>(functional_, basisset_, options_);
        rv_potential_->set_grid(uv_potential_->grid());
        rv_potential_->initialize();

        uv_potential_->share_collocation_cache_from(*rv_potential_);

        if (reports(4)) {
            outfile->Printf("\n  REKS: Initialized UV potential for spin-polarized XC\n");
            outfile->Printf("        Functional: %s -> %s (polarized)\n", functional_->name().c_str(),
                            polarized_functional_->name().c_str());
            outfile->Printf("  REKS: Initialized RV potential for closed-shell XC on Da_\n");
        }
    }
}

void REKS::release_uv_potential() {
    kernel_memo_.reset();
    if (uv_potential_) {
        uv_potential_->finalize();
        uv_potential_.reset();
    }
}

// REKS keeps no previous density: it has no damping step, the only reader of one.
void REKS::save_density_and_energy() {}

double REKS::compute_initial_E() { return nuclearrep_ + Da_->vector_dot(H_); }

int REKS::complete_orbital_basis(SharedMatrix C, SharedMatrix S, SharedMatrix X,
                                  int n_loaded, int h) {
    const int nso = C->rowspi()[h];
    const int nmo = C->colspi()[h];
    if (!S || !X) {
        throw PSIEXCEPTION(
            "REKS::complete_orbital_basis: S_ or X_ is null at guess time");
    }

    double** Cp = C->pointer(h);
    double** Sp = S->pointer(h);
    double** Xp = X->pointer(h);

    // S-metric MGS on irrep h: c <- c - sum_k (c_k^T S c) c_k over accepted cols c_k,
    // then c <- c / sqrt(c^T S c). Loaded cols 0..n_loaded-1 seed the set (kept iff
    // c^T S c > DEP_TOL after projection, skipped entirely if already orthonormal to
    // SKIP_TOL); cols kept..nmo-1 fill from X through the same projection, threshold
    // FILL_TOL.
    constexpr double FILL_TOL = 1.0e-8;
    // Squared S-norm below which a loaded column is spanned by its predecessors. Looser
    // than FILL_TOL: normalizing such a column amplifies noise by 1/sqrt(DEP_TOL).
    constexpr double DEP_TOL = 1.0e-6;
    // max|Cl^T S Cl - I|, Cl = C[:, 0..n_loaded-1], under which the loaded block needs
    // no repair.
    constexpr double SKIP_TOL = 1.0e-10;

    // G = Cl^T S Cl, worst = max|G - I|; the lda=nmo stride selects Cl's columns out of C.
    // T = S Cl survives the check: the loaded_ok branch below reads its columns instead
    // of re-forming S c per column.
    bool loaded_ok = false;
    std::vector<double> T;
    if (n_loaded > 0) {
        T.assign((size_t)nso * n_loaded, 0.0);
        std::vector<double> G((size_t)n_loaded * n_loaded);
        C_DGEMM('N', 'N', nso, n_loaded, nso, 1.0, Sp[0], nso, Cp[0], nmo, 0.0,
                T.data(), n_loaded);
        C_DGEMM('T', 'N', n_loaded, n_loaded, nso, 1.0, Cp[0], nmo, T.data(), n_loaded,
                0.0, G.data(), n_loaded);
        double worst = 0.0;
        for (int i = 0; i < n_loaded; ++i)
            for (int j = 0; j < n_loaded; ++j)
                worst = std::max(worst,
                                 std::abs(G[(size_t)i * n_loaded + j] - (i == j ? 1.0 : 0.0)));
        loaded_ok = (worst <= SKIP_TOL);
    }
    if (loaded_ok && n_loaded == nmo) return n_loaded;

    // Column-major scratch: C columns are strided by nmo, MGS inner loops need them
    // contiguous.
    std::vector<double> Ck((size_t)nmo * nso);
    std::vector<double> SCk((size_t)nmo * nso);
    std::vector<double> c(nso);

    std::vector<double> Sc(nso);

    // Sc = S c. Row-major wrapper over S (nso x nso); S is symmetric so the
    // transpose flag is immaterial.
    auto form_Sc = [&]() {
        C_DGEMV('N', nso, nso, 1.0, Sp[0], nso, c.data(), 1, 0.0, Sc.data(), 1);
    };
    // Accept column k as inv*c, taking S c from the Sc formed for the same c.
    // Callers must have run form_Sc() (directly or through s_norm_sq) on this c.
    auto accept = [&](int k, double inv) {
        double* ck  = &Ck[(size_t)k * nso];
        double* sck = &SCk[(size_t)k * nso];
        C_DCOPY(nso, c.data(), 1, ck, 1);
        C_DCOPY(nso, Sc.data(), 1, sck, 1);
        if (inv != 1.0) {
            C_DSCAL(nso, inv, ck, 1);
            C_DSCAL(nso, inv, sck, 1);
        }
    };
    // Modified Gram-Schmidt, two passes, against accepted cols 0..upto-1. Sequential in
    // k, c updated in place:  c <- c - (sck . c) ck,  sck = S ck.
    auto orthogonalize = [&](int upto) {
        for (int pass = 0; pass < 2; ++pass) {
            for (int k = 0; k < upto; ++k) {
                const double* sck = &SCk[(size_t)k * nso];
                const double ov = C_DDOT(nso, sck, 1, c.data(), 1);
                if (ov == 0.0) continue;
                C_DAXPY(nso, -ov, &Ck[(size_t)k * nso], 1, c.data(), 1);
            }
        }
    };
    auto s_norm_sq = [&]() {
        form_Sc();
        return C_DDOT(nso, c.data(), 1, Sc.data(), 1);
    };

    // loaded_ok trusts the loaded columns as orthonormal; else each is re-projected via MGS.
    int kept = 0;
    if (loaded_ok) {
        // Already orthonormal; the fill below still needs S times each loaded column,
        // and column j of T is exactly that.
        for (int j = 0; j < n_loaded; ++j) {
            for (int mu = 0; mu < nso; ++mu) c[mu] = Cp[mu][j];
            C_DCOPY(nso, &T[j], n_loaded, Sc.data(), 1);
            accept(j, 1.0);
        }
        kept = n_loaded;
    } else {
        for (int j = 0; j < n_loaded; ++j) {
            for (int mu = 0; mu < nso; ++mu) c[mu] = Cp[mu][j];
            orthogonalize(kept);
            const double sq = s_norm_sq();
            if (sq > DEP_TOL) {
                accept(kept, 1.0 / std::sqrt(sq));
                ++kept;
            }
        }
    }

    int x_cursor = 0;
    for (int j = kept; j < nmo; ++j) {
        bool placed = false;

        while (!placed && x_cursor < X->colspi()[h]) {
            for (int mu = 0; mu < nso; ++mu) c[mu] = Xp[mu][x_cursor];
            ++x_cursor;

            orthogonalize(j);

            const double sq = s_norm_sq();
            if (sq > FILL_TOL) {
                accept(j, 1.0 / std::sqrt(sq));
                placed = true;
            }
        }

        if (!placed) {
            throw PSIEXCEPTION(
                "REKS::complete_orbital_basis: ran out of canonical-orthogonalizer "
                "columns before filling Ca_. Possible degenerate AO basis.");
        }
    }

    // Every column 0..nmo-1 is written, so dropped columns leave no stale data.
    for (int mu = 0; mu < nso; ++mu)
        for (int j = 0; j < nmo; ++j) Cp[mu][j] = Ck[(size_t)j * nso + mu];
    return kept;
}

// The whole proxy occupation lands in irrep 0: REKS forces C1.
void REKS::find_occupation() {
    if (multiplicity_ > 1) {
        const int n_occ_proxy = Ncore_ + catalog_.data->n_active_orbitals;
        for (int h = 0; h < nirrep_; ++h) {
            nalphapi_[h] = (h == 0) ? n_occ_proxy : 0;
            nbetapi_[h] = nalphapi_[h];
        }
    } else {
        HF::find_occupation();
    }
}

void REKS::guess() {
    std::string guess_type = options_.get_str("GUESS");

    if (guess_type != "READ" || !guess_Ca_) {
        HF::guess();
        return;
    }

    if (print_ && reports(2)) {
        outfile->Printf(
            "  SCF Guess: REKS orbitals restored from previous computation "
            "(REKS::guess override).\n\n");
    }

    // Cb_ aliases Ca_ (reks_common_init, same_a_b_orbs_ holds): only alpha is read.
    // A restricted source loses nothing; an unrestricted one drops its beta.
    if (guess_Cb_ && guess_Cb_ != guess_Ca_ && !guess_Cb_->equal(guess_Ca_) && reports(2)) {
        outfile->Printf(
            "  REKS READ: WARNING -- the guess wavefunction is unrestricted (Cb != Ca).\n"
            "    REKS optimizes a single orbital set, so only the ALPHA coefficients are\n"
            "    read; the beta set is discarded.\n");
    }

    if (guess_Ca_->nirrep() != nirrep_) {
        throw PSIEXCEPTION("REKS::guess READ: irrep count of guess orbitals does not match wavefunction.");
    }
    if (guess_Ca_->rowspi() != nsopi_) {
        throw PSIEXCEPTION("REKS::guess READ: nsopi of guess orbitals does not match wavefunction.");
    }

    int n_loaded_a[8] = {0};
    for (int h = 0; h < nirrep_; ++h) {
        const int ncols = std::min(guess_Ca_->colspi()[h], nmopi_[h]);
        n_loaded_a[h] = ncols;
        // Both sides are row-major: a row segment of the leading ncols columns is contiguous.
        for (int mu = 0; mu < nsopi_[h]; ++mu) {
            C_DCOPY(ncols, guess_Ca_->pointer(h)[mu], 1, Ca_->pointer(h)[mu], 1);
        }
    }

    auto report_dropped = [&](const char* label, int h, int kept, int n_loaded) {
        if (kept >= n_loaded || !reports(2)) return;
        outfile->Printf(
            "  REKS READ: WARNING -- %s irrep %d: %d of %d loaded MOs were linearly "
            "dependent in the current AO metric and were dropped; refilled from the\n"
            "    canonical orthogonalizer. Columns after the first drop shifted, so the\n"
            "    active-window layout may no longer match guess_active_window.\n",
            label, h, n_loaded - kept, n_loaded);
    };
    for (int h = 0; h < nirrep_; ++h) {
        int kept = complete_orbital_basis(Ca_, S_, X_, n_loaded_a[h], h);
        report_dropped("Ca", h, kept, n_loaded_a[h]);
    }

    // Write the READ guess into reel_.fon_state[s] per FON generation and run sector:
    // gen 0 from guess_fon_[s], gen >= 1 from guess_fon_upper_[s][gen]. src[r][k] =
    // free occupation n[r] of active geminal k (r < width_k - 1; rows short of that
    // read 0), the dependent n[width-1] = 2 - sum_r n[r]. Free occupations clamp into
    // (0, 2); a column-count mismatch clears that generation's guess.
    if (catalog_.data) {
        constexpr double fon_bnd_margin = 1e-8;
        // One entry "n: n_a = 1.970714, n_b = 1.390406" per restored FON set, each value
        // labelled by its active orbital.
        std::vector<std::string> restored;
        auto restore_fon_layer = [&](int s, int gen, SharedMatrix& src) {
            if (!src) return;
            const auto& act = sa_cassette_.geminals_active(s, gen);
            const int n    = static_cast<int>(act.size());
            const int rows = src->nrow();
            const std::string chan = reks::studio::fon_channel_name(gen, s);
            if (src->ncol() != n) {
                if (reports(2))
                    outfile->Printf(
                        "      Warning: saved FON set %s has %d columns, the active space %d "
                        "geminals; FON set %s starts from 1.0.\n\n",
                        chan.c_str(), src->ncol(), n, chan.c_str());
                src.reset();
                return;
            }
            double** Gp = src->pointer(0);
            const bool narrate = reports(2);
            if (narrate) restored.push_back(chan + ":");
            int fv = 0;
            for (int k = 0; k < n; ++k) {
                const int g = act[k];
                const int w = sa_cassette_.geminal_width(g);
                double sum = 0.0;
                for (int r = 0; r < w - 1; ++r) {
                    const double f_raw = (r < rows) ? Gp[r][k] : 0.0;
                    double f = f_raw;
                    if (f > 2.0 - fon_bnd_margin) f = 2.0 - fon_bnd_margin;
                    if (f < 0.0 + fon_bnd_margin) f = 0.0 + fon_bnd_margin;
                    // A FON saved at the boundary reloads equal to it; report only real moves.
                    const bool clamped = (f != f_raw);
                    reel_.fon_state[s].layers[gen][g].n[r] = f;
                    sum += f;
                    if (narrate) {
                        reks::report::append_printf(
                            restored.back(), "%s %c_%s = %.6f", fv ? "," : "", chan[0],
                            reks::report::orbital_label(sa_cassette_.geminal_orbital(g, r)).c_str(),
                            f);
                        if (clamped)
                            reks::report::append_printf(restored.back(), " (clamped from %.6f)", f_raw);
                    }
                    ++fv;
                }
                reel_.fon_state[s].layers[gen][g].n[w - 1] = 2.0 - sum;

                // The clamps above bound each free occupation but not their sum, so a
                // restored guess can leave the dependent n[w-1] < 0. Project onto the
                // 2-electron simplex {n_i >= margin, sum = 2}. Width 2 is feasible by
                // construction (n[1] = 2 - n[0] with n[0] clamped).
                if (w > 2) {
                    auto& cell = reel_.fon_state[s].layers[gen][g];
                    std::vector<double> occ(cell.n.begin(), cell.n.begin() + w);
                    reks::simplex::simplex_project(occ, std::vector<double>(w, fon_bnd_margin), 2.0);
                    for (int r = 0; r < w; ++r) cell.n[r] = occ[r];
                }
            }
        };
        for (int s = 0; s < sa_cassette_.n_sectors(); ++s) {
            if (s < static_cast<int>(guess_fon_.size()))
                restore_fon_layer(s, 0, guess_fon_[s]);
            for (int gen = 1; gen < sa_cassette_.n_generations(); ++gen)
                if (s < static_cast<int>(guess_fon_upper_.size()))
                    restore_fon_layer(s, gen, guess_fon_upper_[s][gen]);
        }
        if (!restored.empty()) {
            // Heading line, then one FON set per line.
            std::string buf = "      FON sets restored from the saved wavefunction:\n";
            for (size_t i = 0; i < restored.size(); ++i)
                buf += "      " + restored[i] + (i + 1 < restored.size() ? ";\n" : ".\n");
            outfile->Printf("%s\n", buf.c_str());
        }
    }

    if (reports(4) && catalog_.data) {
        for (int s = 0; s < sa_cassette_.n_sectors(); ++s)
            for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen) {
                const auto& act = sa_cassette_.geminals_active(s, gen);
                if (act.empty()) continue;
                const char letter = reks::studio::generation_letter(gen);
                const std::string chan = reks::studio::fon_channel_name(gen, s);
                outfile->Printf("  [READ_DBG] REKS::guess() post-restore %s-FON:", chan.c_str());
                for (int k = 0; k < static_cast<int>(act.size()); ++k) {
                    const int w = sa_cassette_.geminal_width(act[k]);
                    for (int j = 0; j < w; ++j)
                        outfile->Printf(" %c%d.%d=%.15f", letter, k, j,
                                        reel_.fon_state[s].layers[gen][act[k]].n[j]);
                }
                outfile->Printf("\n");
            }
    }

    // Seed Fa_ from the saved wavefunction; skip on shape mismatch.
    if (guess_Fa_) {
        if (guess_Fa_->nirrep() == nirrep_ && guess_Fa_->rowspi() == nsopi_
                && guess_Fa_->colspi() == nsopi_) {
            Fa_->copy(guess_Fa_);
            if (Fb_ && Fb_.get() != Fa_.get()) {
                Fb_->copy(guess_Fa_);
            }
            if (reports(4)) {
                // Fa_ is square (C1): rms() * nrow() = sqrt(sum A_ij^2) = ||Fa||_F.
                outfile->Printf("  [READ_DBG] REKS::guess() seeded Fa_ from guess_Fa_, "
                                "||Fa||_F=%.4e trace=%.6e\n",
                                Fa_->rms() * Fa_->nrow(), Fa_->trace());
            }
        } else if (reports(2)) {
            outfile->Printf(
                "  REKS READ: WARNING -- guess_Fa_ shape (%dx%d) does not "
                "match Fa_; Fa transport skipped.\n",
                guess_Fa_->nrow(), guess_Fa_->ncol());
        }
    }

    if (S_) {
        // Orthonormality in the AO metric: G = C^T S C must equal I.
        // Diagnostic only, no side effects on the wavefunction.
        auto G_ortho = linalg::triplet(Ca_, S_, Ca_, true, false, false);
        const int nmo = G_ortho->colspi()[0];
        double** Gp = G_ortho->pointer(0);
        double max_diag_err = 0.0, max_offdiag = 0.0;
        for (int i = 0; i < nmo; ++i) {
            for (int j = 0; j < nmo; ++j) {
                const double s = Gp[i][j];
                if (i == j) max_diag_err = std::max(max_diag_err, std::abs(s - 1.0));
                else max_offdiag = std::max(max_offdiag, std::abs(s));
            }
        }
        constexpr double ORTHO_TOL = 1e-8;
        if ((max_diag_err > ORTHO_TOL || max_offdiag > ORTHO_TOL) && reports(2)) {
            outfile->Printf("  REKS READ: WARNING -- Ca is NOT orthonormal in the current "
                            "AO metric after re-orthonormalization:\n");
            outfile->Printf("    max|diag(C^T S C) - 1| = %.3e\n", max_diag_err);
            outfile->Printf("    max|offdiag(C^T S C)|  = %.3e\n", max_offdiag);
            outfile->Printf("    complete_orbital_basis failed to repair the guess metric; "
                            "the SCF cannot recover it.\n");
        } else if (reports(4)) {
            outfile->Printf("  [READ_DBG] REKS::guess() orthonormality check: "
                            "max|diag-1|=%.2e  max|off|=%.2e (OK)\n",
                            max_diag_err, max_offdiag);
        }
    }

    format_guess();
    form_D();
    iteration_ = -1;
}

void REKS::form_V() {
    if (!rv_potential_) return;

    rv_potential_->set_D({Da_});
    rv_potential_->compute_V({Va_});  // Vb_ aliases Va_
}

void REKS::finalize() {
    begin_post_scf_();
    if (reports(4)) print_memory_footprint("converged SCF");

    // Re-anchor the base densities on the Fock-snapshot orbitals. The SCF loop
    // applies the solver's orbital step (form_C) and rebuilds densities
    // (form_D) AFTER the Fock build that passed convergence, so at exit
    // base_densities sit one never-evaluated step ahead of the state of
    // record (reel: E_L, Focks, lagrangians, FONs, Ca_fock_transform). Every
    // post-SCF consumer -- SI Hamiltonian gap states, properties, SA and SI
    // gradient sweeps -- must read densities of the SAME orbital set as the
    // multipliers, or the gradient identity inherits an O(d_convergence)
    // inconsistency (exposed by the two-form gate at 1e-10; invisible to FD).
    if (catalog_.data && reel_.Ca_fock_transform &&
        !call_sheet_.sa_referenced_bitmask.empty()) {
        reks::scf::build_base_densities(
            sa_cassette_, call_sheet_.sa_referenced_bitmask, reel_, Ncore_,
            active_mo_indices_, reel_.Ca_fock_transform, H_);
    }

    // Print the converged E[SA-REKS] energy decomposition (per-config + extra-microstate terms).
    if (catalog_.data && !sa_cassette_.K_indices.empty()) {
        std::vector<double> e_config;
        e_config.reserve(sa_cassette_.K_indices.size());
        // Each config's energy is evaluated against its owning sector's FON snapshot,
        // resolved through the init-time run-sector map (identity at n_sectors==1).
        for (int K : sa_cassette_.K_indices)
            e_config.push_back(get_config_energy(K, run_sector_of_config(K)));
        std::vector<double> e_extra;
        const int n_extra = sa_cassette_.n_extra_microstates();
        e_extra.reserve(n_extra);
        for (int e = 0; e < n_extra; ++e)
            e_extra.push_back(reel_.E_L[sa_cassette_.n_catalog_microstates() + e]);
        reks::report::print_sa_energy_decomposition(
            sa_cassette_, e_config, e_extra,
            energies_["REKS SA"], energies_["IPR Penalty"]);
    }

    print_ipr_final_diagnostic();

    const double pr_min = active_pr_min();
    if (pr_min >= 0.0 && reports(4))
        outfile->Printf("  [PR] final: PR_min=%.6f over %d active MOs (%s populations)\n",
                        pr_min, static_cast<int>(active_mo_indices_.size()),
                        ipr_method_.c_str());

    if (use_gvb_diis_ && gvb_verdict_trips_ > 0 && reports(4))
        outfile->Printf("  [GVB-VERDICT] iter=%d rollbacks=%d best_gorb=%.3e\n", iteration_,
                        gvb_verdict_trips_, gvb_best_gorb_);

    if (use_gvb_diis_) report_convergence_quality();

    reel_.lagrangians_frozen = true;

    // Persists each active FON generation + active-space metadata, and the sector
    // count as "REKS N SECTORS": sector 0 keeps unqualified names (byte-stable
    // single-sector output), s > 0 prefixes "SECTOR s ".
    if (catalog_.data) {
        set_scalar_variable("REKS N SECTORS", static_cast<double>(sa_cassette_.n_sectors()));
        for (int s = 0; s < sa_cassette_.n_sectors(); ++s) {
            for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen) {
                const auto& act = sa_cassette_.geminals_active(s, gen);
                const int n = static_cast<int>(act.size());
                if (n == 0) continue;
                const std::string base =
                    sector_psivar_name(s, reks::studio::fon_array_name(gen));
                // Rows sized to the widest geminal: the width-1 free occupations
                // n[0..w-2] per geminal (dependent n[w-1] = 2 - sum), meta
                // [scheme, orb_0..orb_{w-1}]; unused cells pad -1.
                int max_free = 1, max_orb = 2;
                for (int k = 0; k < n; ++k) {
                    const int w = sa_cassette_.geminal_width(act[k]);
                    max_free = std::max(max_free, w - 1);
                    max_orb  = std::max(max_orb, w);
                }
                auto fon_mat  = std::make_shared<Matrix>(base, max_free, n);
                auto fon_meta = std::make_shared<Matrix>(base + " META", 1 + max_orb, n);
                for (int k = 0; k < n; ++k) {
                    const int g = act[k];
                    const auto& tmpl = sa_cassette_.geminal_templates()[g];
                    const int w = sa_cassette_.geminal_width(g);
                    for (int r = 0; r < max_free; ++r)
                        fon_mat->set(r, k,
                                     r < w - 1 ? reel_.fon_state[s].layers[gen][g].n[r] : -1.0);
                    fon_meta->set(0, 0, k, static_cast<double>(tmpl.scheme));
                    for (int r = 0; r < max_orb; ++r)
                        fon_meta->set(0, 1 + r, k,
                                      r < w ? static_cast<double>(sa_cassette_.geminal_orbital(g, r))
                                            : -1.0);
                }
                set_array_variable(base, fon_mat);
                set_array_variable(base + " META", fon_meta);
            }
        }
        set_scalar_variable("REKS N ACTIVE ELECTRONS",
                            static_cast<double>(sa_cassette_.n_electrons()));
        set_scalar_variable("REKS N ACTIVE ORBITALS",
                            static_cast<double>(sa_cassette_.n_active_orbitals()));
        set_scalar_variable("REKS G",
                            static_cast<double>(sa_cassette_.n_orbitals_per_geminal()));
        // W_PPS only exists for catalogs that carry a PPS1 config (S=0 sectors).
        const int k_pps = reks::studio::find_config_index(catalog_, "PPS1");
        if (k_pps >= 0)
            set_scalar_variable("REKS W_PPS", sa_cassette_.w_configs[k_pps]);
        if (!sa_cassette_.K_weights.empty()) {
            const auto& saw = sa_cassette_.K_weights;
            auto saw_mat = std::make_shared<Matrix>("REKS SA_WEIGHTS", 1,
                                                    static_cast<int>(saw.size()));
            for (size_t i = 0; i < saw.size(); ++i) {
                saw_mat->set(0, static_cast<int>(i), saw[i]);
            }
            set_array_variable("REKS SA_WEIGHTS", saw_mat);
        }
        if (reports(4)) {
            outfile->Printf("  REKS SAVE: persisted FON vectors and active-space metadata (");
            for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen)
                outfile->Printf("%s%s=%zu", gen ? ", " : "",
                                reks::studio::fon_channel_name(gen, sa_sector()).c_str(),
                                sa_cassette_.geminals_active_gen(gen).size());
            outfile->Printf(")\n");
        }
    }

    if (!si_cassettes_.empty()) {
        {
            // Entry i = the cassette's position in SI_REKS_CONFIGS (0..N-1).
            const int N = static_cast<int>(si_cassettes_.size());
            auto list = std::make_shared<Matrix>("SSR SI LIST", 1, N);
            for (int i = 0; i < N; ++i)
                list->set(0, 0, i, static_cast<double>(i));
            set_array_variable("SSR SI LIST", list);
            for (int i = 0; i < N; ++i)
                set_scalar_variable("SSR CASSETTE 2S K=" + std::to_string(i),
                                    static_cast<double>(cassette_spin2(si_cassettes_[i])));
        }

        si_computed_ = false;
        compute_si();

        // Per cassette: stored state count, active orbitals and run sector.
        for (size_t i = 0; i < si_cassettes_.size(); ++i) {
            const std::string suf = " K=" + std::to_string(i);
            set_scalar_variable("SSR STORED STATES" + suf,
                                static_cast<double>(si_results_[i].n_store));
            set_scalar_variable("SSR ACTIVE ORBITALS" + suf,
                                static_cast<double>(si_cassettes_[i].n_active_orbitals()));
            set_scalar_variable("SSR CASSETTE SECTOR" + suf,
                                static_cast<double>(si_cassettes_[i].sector()));
        }

        namespace an = reks::analysis;
        const an::Request& tasks = si_analysis_;
        const bool any_props = std::any_of(si_results_.begin(), si_results_.end(),
                                           [](const reks::SIResult& r) { return r.n_prop > 0; });
        const bool have_props =
            reks::studio::has_diabatic_rdm(catalog_) && tasks.any() && any_props;

        // Cassette-independent property integrals and views of the frozen orbitals the
        // requested blocks read: the active columns C_act for every block, the metric
        // views (S, S^1/2) for population operators and bond indices.
        PropertyIntegralCache prop_ints;
        reks::pop::BondViews bond_views;
        std::vector<int> atom_fragment;
        std::string fragment_skip;  // why the fragment descriptors are undefined, if they are
        if (have_props) {
            timer_on("REKS: property_mo_cache");
            ScopedStage _ss_pc(reports(4) ? &post_scf_times_ : nullptr, "property_cache");
            const SharedMatrix C = reel_.Ca_fock_transform ? reel_.Ca_fock_transform : Ca_;
            const int N_act = sa_cassette_.n_active_orbitals();
            if (tasks.needs_populations() || tasks.needs_bonds())
                bond_views = reks::pop::make_bond_views(*C, Ncore_, N_act, *S_, *S_half_);
            else
                bond_views.C_act = reks::pop::column_block(*C, Ncore_, N_act);
            prop_ints = build_property_integral_cache(bond_views);
            if (tasks.needs(an::kExciton) || tasks.needs(an::kFragmentCouplings))
                atom_fragment = atom_fragments(*molecule_, fragment_skip);
            timer_off("REKS: property_mo_cache");
        }

        bool mo_consistency_printed = false;
        reks::report::EnergyReference e_ref;
        e_ref.K = si_print_order_.front();
        e_ref.spin2 = cassette_spin2(si_cassettes_[e_ref.K]);
        e_ref.E = si_results_[e_ref.K].energies.front();
        e_ref.n_cassettes = static_cast<int>(si_cassettes_.size());
        post_si_reuse_ = PostSiReuse{};
        post_si_reuse_.rho_adiab.resize(si_cassettes_.size());
        post_si_reuse_.active_occ.resize(si_cassettes_.size());
        si_velocity_moments_.assign(si_cassettes_.size(), VelocityMoments{});
        std::vector<StateSummaryRow> state_summary;
        std::vector<std::vector<std::pair<int, int>>> summary_twins(si_cassettes_.size());
        // Cassettes in typed order.
        for (const int ic : si_print_order_) {
            const size_t i = static_cast<size_t>(ic);
            const reks::studio::Cassette& cassette = si_cassettes_[i];
            const reks::SIResult&         sir      = si_results_[i];
            const int si_cassette_pos = static_cast<int>(i);

            // State properties of n_prop = max(stored, printed) states; none for n_prop = 0.
            reks::rdm::DiabaticRdm rho_diab;
            if (reks::studio::has_diabatic_rdm(catalog_) && (sir.n_prop > 0 || reports(3))) {
                timer_on("REKS: build_diabatic_rdm");
                ScopedStage _ss_bdr(reports(4) ? &post_scf_times_ : nullptr,
                                    "build_diabatic_rdm");
                rho_diab = reks::rdm::diabatic(reel_, cassette);
                timer_off("REKS: build_diabatic_rdm");
            }

            // Ordered adiabatic 1-RDM rho^(IJ) = sum_{K,L} c_I^K c_J^L rho^(KL), bra I, over
            // the n_prop property states.
            std::vector<double> rho_adiab;
            if (have_props && sir.n_prop > 0) {
                ScopedTimer _st_adiab("REKS: build_adiabatic_rdm");
                ScopedStage _ss_adiab(reports(4) ? &post_scf_times_ : nullptr,
                                      "build_adiabatic_rdm");
                rho_adiab = reks::rdm::adiabatic(rho_diab, cassette, sir, sir.n_prop);
            }

            const auto& sa_micro = sa_cassette_.microstates();
            const bool print_tables =
                !sa_micro.empty() &&
                std::abs(reel_.E_L[sa_micro.front()]) >= reks::constants::ENERGY_THRESHOLD &&
                reports(2);

            const SIProperties props =
                compute_state_properties(sir, rho_adiab, prop_ints, bond_views);
            si_velocity_moments_[i] = VelocityMoments{sir.n_prop, props.vel_dipole};
            StateNTO nto;
            if (tasks.needs(an::kNto)) nto = compute_state_nto(sir, rho_adiab);
            // Exciton descriptors: their own block, or the Omega column of a printed NTO table.
            std::vector<reks::pop::ExcitonDescriptors> exc;
            if (tasks.wants(an::kExciton) ||
                (tasks.wants(an::kNto) && print_tables && sir.n_print >= 2))
                exc = compute_state_exciton(sir, rho_adiab, prop_ints, atom_fragment);
            std::vector<reks::pop::FragmentCouplings> cpl;
            if (tasks.needs(an::kFragmentCouplings))
                cpl = reks::pop::fragment_couplings(
                    props.charges_L, props.charges_M, props.tr_charges_L, props.tr_charges_M,
                    rho_adiab, prop_ints.gL, sir.energies, sir.n_prop,
                    sa_cassette_.n_active_orbitals(), atom_fragment,
                    atom_fragment.empty() ? 1 : molecule_->nfragments());
            reks::StateNaturalOrbitals nos;
            if (tasks.needs(an::kNoOccupations)) nos = compute_state_natural(cassette, sir, rho_adiab);
            reks::naturals::RadicalIndices rad;
            if (tasks.needs(an::kRadical))
                rad = reks::naturals::radical_indices(nos, sa_cassette_.n_electrons(), prop_ints.gL);

            if (print_tables) {
                if (reports(5) && !mo_consistency_printed) {
                    print_mo_consistency();
                    mo_consistency_printed = true;
                }
                if (reports(5)) print_f_reks_mo_debug();

                const int n_print = sir.n_print;
                print_si_block_header(cassette, si_cassette_pos);
                if (reports(4)) {
                    reks::report::print_microstate_energies(
                        sa_cassette_, cassette.microstates_active, reel_.E_L);
                    print_fon_table(cassette);
                    reks::report::print_lagrangian_eri_table(
                        sa_cassette_, reel_.lagrangians, active_eri_pool_);
                    print_si_hamiltonian_overlap(cassette, sir);
                }
                reks::report::print_si_hamiltonian(sir, cassette, si_cassette_pos, e_ref.n_cassettes);
                reks::report::print_si_eigenproblem(sir);
                const std::vector<double> wts = reks::si::state_weights(sir);
                reks::report::print_adiabatic_states(sir, wts, cassette, si_cassette_pos,
                                                     cassette_spin2(cassette), e_ref);
                if (sir.n_vec > 0) mark_printed(kPrintedChirgwinCoulson);
                print_state_transitions(props, cassette, sir, n_print);
                if (tasks.wants(an::kNoOccupations))
                    print_state_natural(nos, si_cassette_pos, cassette, sir, rho_diab, n_print);
                if (tasks.wants(an::kRadical)) print_state_radical(rad, cassette, n_print);
                print_state_populations(props, cassette, sir.n_prop, n_print);
                if (tasks.wants(an::kNto)) print_state_nto(nto, exc, cassette, n_print);
                if (tasks.wants(an::kExciton))
                    print_state_exciton(exc, sir.n_prop, cassette, n_print, atom_fragment,
                                        fragment_skip);
                if (tasks.wants(an::kFragmentCouplings))
                    print_fragment_couplings(cpl, cassette, n_print);

                // State-summary rows: the Adiabatic states rows of this cassette.
                if (e_ref.n_cassettes > 1) {
                    const int spin2 = cassette_spin2(cassette);
                    const int n_cfg = sir.n_states;
                    const bool absorption =
                        tasks.wants(an::kTransitionDipole) && !props.osc_str.empty();
                    // f_len carries the "*" of the velocity table when that table is printed.
                    const bool gauge = absorption &&
                                       (tasks.wants(an::kETdmVel) || tasks.wants(an::kMTdm)) &&
                                       !props.vel_dipole.empty() && !props.osc_vel.empty();
                    summary_twins[i] = twin_configurations(cassette, sir);
                    // First cassette of its spin: the plain root label.
                    const bool alt = reks::report::state_label(spin2, 0, si_cassette_pos) !=
                                     reks::report::state_label(spin2, 0);
                    const bool from_ref = si_cassette_pos == e_ref.K;
                    std::vector<int> order(n_cfg);
                    for (int k = 0; k < std::min(sir.n_vec, n_print); ++k) {
                        StateSummaryRow row;
                        row.E = sir.energies[k];
                        row.E_low = sir.energies[0];
                        row.K = si_cassette_pos;
                        row.k = k;
                        row.alt = alt;
                        row.label = reks::report::state_label(spin2, k, si_cassette_pos);
                        row.spin = reks::report::spin_name(spin2);
                        if (from_ref && k > 0) {
                            const double dE = sir.energies[k] - sir.energies[0];
                            if (dE * pc_hartree2ev >= 5.0e-4)
                                reks::report::append_printf(row.lambda, "%.1f",
                                                            1.0e7 / (dE * pc_hartree2wavenumbers));
                            else
                                row.lambda = "-";
                            if (absorption) {
                                const int idx = reks::si_pair_index(0, k, sir.n_prop);
                                reks::report::append_printf(row.f_len, "%.5f", props.osc_str[idx]);
                                if (gauge) {
                                    row.gauge_flag =
                                        gauge_mismatch(props.osc_str[idx], props.osc_vel[idx]);
                                    row.f_len += row.gauge_flag ? " *" : "  ";
                                }
                            }
                        }
                        // Configurations by |w_j|, largest first: the first of |w_j| >=
                        // kSummaryLeadFloor %, the others of |w_j| >= kSummaryLeadMin %.
                        const double* wk = wts.data() + static_cast<size_t>(k) * n_cfg;
                        std::iota(order.begin(), order.end(), 0);
                        std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
                            return std::abs(wk[a]) > std::abs(wk[b]);
                        });
                        row.weights.reserve(n_cfg);
                        for (int j = 0; j < n_cfg; ++j)
                            row.weights.emplace_back(cassette.K_indices[j], std::max(wk[j], 0.0));
                        for (int r = 0; r < n_cfg; ++r) {
                            const int j = order[r];
                            const double w = 100.0 * std::abs(wk[j]);
                            if (r == 0 ? w < kSummaryLeadFloor : w < kSummaryLeadMin) continue;
                            const int K_cfg = cassette.K_indices[j];
                            std::string exc =
                                reks::report::config_excitation(cassette, K_cfg, active_mo_indices_);
                            if (exc.empty())
                                exc = combination_excitation(cassette, K_cfg, spin2,
                                                             active_mo_indices_);
                            reks::report::append_printf(
                                row.lead, "%s%s(%.1f)", row.lead.empty() ? "" : "; ",
                                reks::report::si_config_name(cassette, K_cfg).c_str(), 100.0 * wk[j]);
                            if (!exc.empty())
                                row.lead += " " + with_active_letters(exc, active_mo_indices_);
                        }
                        state_summary.push_back(std::move(row));
                    }
                }
            }

            const int s = cassette.sector();
            const bool alias = i == 0;
            register_si_wfn_variables(si_cassette_pos, s, sir, props, alias, rho_diab);
            if (tasks.wants(an::kDensities))
                register_density_wfn_variables(si_cassette_pos, s, rho_adiab, sir.n_prop,
                                               sir.n_store, alias);
            if (tasks.wants(an::kNto))
                register_nto_wfn_variables(si_cassette_pos, s, nto, sir.n_store,
                                           bond_views.C_act, alias);
            if (tasks.wants(an::kExciton))
                register_exciton_wfn_variables(si_cassette_pos, s, exc, sir.n_prop, sir.n_store,
                                               bond_views.C_act, alias);
            if (tasks.wants(an::kFragmentCouplings))
                register_coupling_wfn_variables(si_cassette_pos, s, cpl, sir.n_store);
            if (tasks.wants(an::kNoOccupations))
                register_natural_wfn_variables(si_cassette_pos, s, nos, sir.n_store,
                                               bond_views.C_act, alias);
            if (tasks.wants(an::kRadical))
                register_radical_wfn_variables(si_cassette_pos, s, rad, sir.n_store, alias);
            if (!rho_adiab.empty()) {
                const int N = sa_cassette_.n_active_orbitals();
                const size_t N2 = static_cast<size_t>(N) * N;
                std::vector<double>& occ = post_si_reuse_.active_occ[i];
                occ.resize(static_cast<size_t>(sir.n_prop) * N);
                for (int k = 0; k < sir.n_prop; ++k)
                    for (int p = 0; p < N; ++p)
                        occ[static_cast<size_t>(k) * N + p] =
                            rho_adiab[(static_cast<size_t>(k) * sir.n_prop + k) * N2 +
                                      static_cast<size_t>(p) * N + p];
            }
            post_si_reuse_.rho_adiab[i] = std::move(rho_adiab);
        }
        post_si_reuse_.ao_dipole = std::move(prop_ints.ao_dipole);
        post_si_reuse_.ao_quadrupole = std::move(prop_ints.ao_quadrupole);
        print_state_summary(std::move(state_summary), e_ref.E,
                            reks::report::state_label(e_ref.spin2, 0, e_ref.K), summary_twins);

        // Heisenberg J between neighbouring spin manifolds: lowest reported root of each
        // 2S over its cassettes.
        std::map<int, reks::report::SpinManifoldLow> low_of;
        for (size_t i = 0; i < si_cassettes_.size(); ++i) {
            const reks::SIResult& sir = si_results_[i];
            if (sir.n_physical < 1) continue;
            const int spin2 = cassette_spin2(si_cassettes_[i]);
            const auto it = low_of.find(spin2);
            if (it == low_of.end() || sir.energies[0] < it->second.E) {
                const size_t n = static_cast<size_t>(sir.n_states);
                double e_cfg = sir.hamiltonian[0];
                for (size_t j = 1; j < n; ++j) e_cfg = std::min(e_cfg, sir.hamiltonian[j * n + j]);
                low_of[spin2] = {spin2, static_cast<int>(i), sir.energies[0], e_cfg};
            }
        }
        std::vector<reks::report::SpinManifoldLow> lows;
        for (const auto& kv : low_of) lows.push_back(kv.second);
        const auto couplings = reks::report::heisenberg(lows);
        reks::report::print_spin_state_energetics(lows, couplings);
        if (!couplings.empty()) {
            const int n_c = static_cast<int>(couplings.size());
            auto J = std::make_shared<Matrix>("REKS HEISENBERG J", 1, n_c);
            auto spins = std::make_shared<Matrix>("REKS HEISENBERG J SPINS", n_c, 2);
            for (int c = 0; c < n_c; ++c) {
                J->set(0, 0, c, couplings[c].J);
                spins->set(0, c, 0, static_cast<double>(couplings[c].lo.spin2));
                spins->set(0, c, 1, static_cast<double>(couplings[c].hi.spin2));
            }
            set_array_variable("REKS HEISENBERG J", J);
            set_array_variable("REKS HEISENBERG J SPINS", spins);
        }
    }

    // EKT: the SI_REKS_PROPERTY_FOR states' relaxed pairs exist only inside the
    // response below (build_response_data publishes them); without such states
    // the SA-REKS ensemble is the target.
    const bool properties_ordered = grad_deck_built_ && grad_deck_.has_properties();
    if (options_.get_bool("REKS_EKT") && !properties_ordered) publish_ensemble_ekt();

    // SCF-iteration state the post-SCF phase never reads: the HF working
    // matrices, the DIIS histories and the solver's orbital snapshots.
    G_.reset();
    J_.reset();
    K_.reset();
    wK_.reset();
    gvb_diis_.reset();
    orbital_diis_.reset();
    gvb_best_Ca_.reset();
    Ca_ref_.reset();

    // CP-REKS response carries no derivative integrals, so it runs here in the
    // energy phase, while the SCF JK/XC engines and the driver's collocation
    // cache are still alive. It covers relaxed properties for energy() and
    // gradient() alike, and builds the gradient/NAC sweep base when a first
    // derivative is ordered, for gradient() to contract with its own
    // derivative integrals.
    const bool si_gradient_follows = has_si_gradient_deck() && response_ordered();
    if (si_gradient_follows || properties_ordered) {
        sweep_targets_ = build_response_data(si_gradient_follows);
        if (reports(4)) log_post_scf_summary("response");
    }
    post_si_reuse_ = PostSiReuse{};
    if (si_gradient_follows) {
        // The gradient's DF engine fits with (A|B)^-1/2 applied twice, at the SCF's fitting
        // condition over the same auxiliary basis: MemDFJK's stored factor is exactly that,
        // sparing a second naux^3 eigendecomposition.
        if (auto* mem_df = dynamic_cast<MemDFJK*>(jk_.get())) {
            std::shared_ptr<DFHelper> dfh = mem_df->dfh();
            if (std::fabs(dfh->get_metric_pow() + 0.5) < 1e-13 &&
                std::fabs(dfh->get_fitting_condition() - options_.get_double("DF_FITTING_CONDITION")) < 1e-30)
                df_metric_half_inverse_ = dfh->metric_power_matrix(-0.5);
        }
    }

    // The density of record for the driver's properties (oeprop, Da()/Db()):
    // half the SA-ensemble density (1/2) sum_L C_L (D^a_L + D^b_L) on the
    // orbitals the driver reads back (Ca_). The SCF loop leaves Da_ at the
    // aufbau occupation of the active window, which is not the ensemble
    // density once a FON leaves 2.
    if (catalog_.data && !sa_cassette_.microstates().empty()) form_sa_densities();

    // SCF workspace and engines are released; state the gradient phase and
    // the driver still need stays untouched.
    reks::studio::release_workspace(reel_);
    active_eri_pool_ = reks::ActiveEriTiles();
    C_occ_cache_.reset();
    F_gen_.reset();
    F_gen_workspace_.reset();
    // If the SI gradient sweep follows, uv_potential_ only drops its sweep
    // scratch: the grid, point workers and f_xc memo stay for the gradient's
    // own XC sweep and release right after it. Otherwise it releases now.
    if (si_gradient_follows && uv_potential_) {
        uv_potential_->release_sweep_scratch();
    } else {
        release_uv_potential();
    }
    // rv_potential_ is finalized but not reset: the driver clears its
    // collocation cache through V_potential() after finalize() returns.
    if (rv_potential_) {
        rv_potential_->finalize();
    }

    // L = (C_occ diag(eps_occ)) C_occ^T over the occupied orbitals, i.e.
    // L_mn = sum_{i < nalphapi_[h]} eps_i C_mi C_ni. C_occ is the leading
    // nalphapi_[h] columns of Ca_, read in place at row stride nmopi_[h].
    // C_DGEMM leaves its output untouched at nocc == 0, so the zero comes first.
    Lagrangian_->zero();
    for (int h = 0; h < nirrep_; ++h) {
        const int nrow = Lagrangian_->rowdim(h);
        const int ncol = Lagrangian_->coldim(h);
        const int nocc = nalphapi_[h];
        if (nrow == 0 || ncol == 0 || nocc == 0) continue;

        double**      Cp  = Ca_->pointer(h);
        const double* eps = epsilon_a_->pointer(h);
        std::vector<double> Ceps(static_cast<size_t>(nrow) * nocc);
        for (int m = 0; m < nrow; ++m)
            for (int i = 0; i < nocc; ++i)
                Ceps[static_cast<size_t>(m) * nocc + i] = eps[i] * Cp[m][i];

        C_DGEMM('N', 'T', nrow, ncol, nocc, 1.0, Ceps.data(), nocc, Cp[0],
                Ca_->coldim(h), 0.0, Lagrangian_->pointer(h)[0], ncol);
    }

    HF::finalize();
}

SharedMatrix REKS::build_generalized_fock() const {
    ScopedStage _ss_bgf(reports(4) ? &scf_iter_times_ : nullptr, "build_generalized_fock");

    timer_on("REKS: build_generalized_fock");

    int nmo = Ca_->colspi()[0];
    int n_active = sa_cassette_.n_active_orbitals();

    if (!F_gen_workspace_ || F_gen_workspace_->rowdim(0) != nmo ||
        F_gen_workspace_->coldim(0) != nmo) {
        F_gen_workspace_ = std::make_shared<Matrix>("Generalized Fock", nmo, nmo);
    }
    // Single-writer workspace: only F_gen_workspace_ and, when F_gen_ aliases it,
    // F_gen_ may hold the SharedMatrix; any extra ref would be silently overwritten.
    const long expected_refs = 1 + (F_gen_.get() == F_gen_workspace_.get() ? 1 : 0);
    if (F_gen_workspace_.use_count() > expected_refs) {
        throw PSIEXCEPTION(
            "build_generalized_fock: workspace SharedMatrix is still held by an "
            "outside caller (use_count=" +
            std::to_string(F_gen_workspace_.use_count()) + ", expected<=" +
            std::to_string(expected_refs) +
            "). Do not retain the returned matrix across another call.");
    }
    SharedMatrix F_gen = F_gen_workspace_;
    F_gen->zero();
    double** Fgp = F_gen->pointer(0);

    // L is the global microstate index.
    for (int L : sa_cassette_.microstates()) {
        double C_L = reel_.C_L[L];

        if (std::abs(C_L) < 1e-14) continue;

        // row a_idx = MO active_mo_indices_[a_idx].
        double** Farows_a = reel_.F_MO_arows_a_L[L]->pointer(0);
        double** Farows_b = reel_.F_MO_arows_b_L[L]->pointer(0);
        const auto& m = sa_cassette_.microstate(L);

        for (int a_idx = 0; a_idx < n_active; ++a_idx) {
            const int n_alpha = m.alpha[a_idx];
            const int n_beta  = m.beta[a_idx];
            if (!n_alpha && !n_beta) continue;

            // n_alpha / n_beta are 0/1 occupations: an unoccupied spin contributes nothing.
            const int a = active_mo_indices_[a_idx];
            if (n_alpha) C_DAXPY(nmo, C_L, Farows_a[a_idx], 1, Fgp[a], 1);
            if (n_beta) C_DAXPY(nmo, C_L, Farows_b[a_idx], 1, Fgp[a], 1);
        }

        // Virtual rows: n_alpha = n_beta = 0, no contribution.
    }

    // F_gen[i,q] = F_acc_MO[i,q] for i < Ncore_: n_alpha = n_beta = 1 for core in
    // every microstate, so sum_L C_L (Fa_L[i,q]+Fb_L[i,q]) is exactly F_acc_MO[i,q].
    {
        double** Facc = reel_.F_acc_MO->pointer(0);
        for (int i = 0; i < Ncore_; ++i) C_DAXPY(nmo, 1.0, Facc[i], 1, Fgp[i], 1);
    }

    if (reports(5)) {
        outfile->Printf("\n  === Generalized Fock Matrix Asymmetry ===\n");

        double max_asym_ca = 0.0;
        for (int i = 0; i < Ncore_; ++i) {
            for (int a_idx = 0; a_idx < n_active; ++a_idx) {
                int a = active_mo_indices_[a_idx];
                double asym = std::abs(Fgp[i][a] - Fgp[a][i]);
                if (asym > max_asym_ca) max_asym_ca = asym;
            }
        }
        outfile->Printf("  Max core-active asymmetry: %.6e\n", max_asym_ca);

        double max_asym_aa = 0.0;
        for (int i = 0; i < n_active; ++i) {
            for (int j = i + 1; j < n_active; ++j) {
                int ai = active_mo_indices_[i];
                int aj = active_mo_indices_[j];
                double asym = std::abs(Fgp[ai][aj] - Fgp[aj][ai]);
                if (asym > max_asym_aa) max_asym_aa = asym;
            }
        }
        outfile->Printf("  Max active-active asymmetry: %.6e\n", max_asym_aa);

        int last_active = active_mo_indices_.back();
        double max_asym_av = 0.0;
        for (int a_idx = 0; a_idx < n_active; ++a_idx) {
            int a = active_mo_indices_[a_idx];
            for (int v = last_active + 1; v < nmo; ++v) {
                double asym = std::abs(Fgp[a][v] - Fgp[v][a]);
                if (asym > max_asym_av) max_asym_av = asym;
            }
        }
        outfile->Printf("  Max active-virtual asymmetry: %.6e\n", max_asym_av);
    }

    // IPR delocalization penalty (no-op when lambda_ipr_ == 0).
    add_ipr_contribution_to_F_gen(F_gen);

    timer_off("REKS: build_generalized_fock");
    return F_gen;
}

void REKS::build_F_acc_MO() {
    timer_on("REKS: build_F_acc_MO");

    const int  n_active = sa_cassette_.n_active_orbitals();
    const bool needs_xc = functional_->needs_xc();
    const reks::scf::FockExchangePolicy pol =
        reks::scf::fock_exchange_policy(reel_, *functional_, *jk_);

    // sumC = Sum_L C_L; wJ[i] = Sum_L C_L*(na_i+nb_i).
    double sumC = 0.0;
    std::vector<double> wJ(n_active, 0.0);
    for (int L : sa_cassette_.microstates()) {
        const double C_L = reel_.C_L[L];
        sumC += C_L;
        const auto& m = sa_cassette_.microstate(L);
        for (int i = 0; i < n_active; ++i)
            wJ[i] += C_L * (m.alpha[i] + m.beta[i]);
    }
    std::vector<double> wJ2(n_active);
    for (int i = 0; i < n_active; ++i) wJ2[i] = 2.0 * wJ[i];

    // F_acc_AO = Sum_L C_L (Fa_AO_L + Fb_AO_L). Coulomb weight 2*wJ (spin-shared,
    // doubled by the both-spin add), exchange weight wJ; core weights 4*sumC : 2*sumC.
    SharedMatrix F_acc_AO = reel_.F_acc_AO;
    F_acc_AO->copy(H_);
    F_acc_AO->scale(2.0 * sumC);
    reks::scf::add_coulomb_pattern(F_acc_AO, reel_, Ncore_, n_active, 4.0 * sumC, wJ2.data());
    reks::scf::add_exchange_pattern(F_acc_AO, reel_, Ncore_, n_active, pol, 2.0 * sumC, wJ.data());
    if (needs_xc) {
        // reel_.V_acc_xc already holds Sum_L C_L (V_xc_a^L + V_xc_b^L) as a single AO
        // back-projection; no per-L AO V_xc to sum here.
        F_acc_AO->add(reel_.V_acc_xc);
    }

    // AO -> MO: F_acc_MO = C^T F_acc_AO C (single transform, both spins folded in).
    const SharedMatrix& Ca = reel_.Ca_fock_transform;
    const int N  = Ca->rowspi()[0];   // nso (AO extent)
    const int Mn = Ca->colspi()[0];   // nmo (MO extent, reduced after form_Shalf)
    if (!reel_.F_acc_MO || reel_.F_acc_MO->coldim(0) != Mn) {
        reel_.F_acc_MO = std::make_shared<Matrix>("F_acc_MO", Mn, Mn);
    }
    double** Cp  = Ca->pointer(0);
    double** Tp  = reel_.temp_buffer->pointer(0);
    double** Aap = F_acc_AO->pointer(0);
    double** Amp = reel_.F_acc_MO->pointer(0);
    // T(nso x nmo) = F_AO(nso x nso) C(nso x nmo); F_acc_MO(nmo x nmo) = C^T T.
    C_DGEMM('N', 'N', N, Mn, N, 1.0, Aap[0], N, Cp[0], Mn, 0.0, Tp[0], N);
    C_DGEMM('T', 'N', Mn, Mn, N, 1.0, Cp[0], Mn, Tp[0], N, 0.0, Amp[0], Mn);

    timer_off("REKS: build_F_acc_MO");
}

double REKS::compute_full_gradient_norm(SharedMatrix F_gen, const std::vector<char>& frozen,
                                        reks::GradientBlocks* blocks) const {
    return reks::orbital_gradient_norm(F_gen->pointer(0), active_mo_indices_, Ncore_, nmopi_[0],
                                       frozen, blocks);
}

double REKS::kkt_fon_gradient_norm() const {
    double norm_sq = 0.0;
    for (const auto& blk : fon_blocks_) {
        if (blk.count == 0) continue;
        const double lo = reks_fon_lower_[blk.gen] >= 0.0 ? reks_fon_lower_[blk.gen] : 0.0;
        const auto g = reks::REKSGradientEngine::compute_fon_gradient(
            blk.s, blk.gen, sa_cassette_, reel_.fon_state[blk.s], reel_.E_L);
        const auto fon = fon_vector(blk.s, blk.gen);
        for (int k = 0; k < blk.count; ++k) {
            const bool locked = (fon[k] >= 2.0 - 1e-8 && g[k] < 0.0) || (fon[k] <= lo + 1e-8 && g[k] > 0.0);
            if (!locked) norm_sq += g[k] * g[k];
        }
    }
    return std::sqrt(norm_sq);
}

std::vector<int> REKS::active_role_keys(std::vector<int>* unit) const {
    const int n_act = static_cast<int>(active_mo_indices_.size());
    std::vector<int> key(n_act, -1);
    if (unit) unit->assign(n_act, -1);
    if (!catalog_.data) return key;
    const auto& gems = sa_cassette_.geminals_active_gen(0);
    const auto& layer = sa_fons().layers[0];
    constexpr int kWidthStride = 64;
    for (int u = 0; u < static_cast<int>(gems.size()); ++u) {
        const auto span = sa_cassette_.geminal_orbital_span(gems[u]);
        const int w = static_cast<int>(span.size());
        const auto& n = layer[gems[u]].n;
        // rank[i] = number of orbitals of the geminal with a larger occupation (ties: lower i).
        for (int i = 0; i < w; ++i) {
            int rank = 0;
            for (int j = 0; j < w; ++j)
                if (n[j] > n[i] || (n[j] == n[i] && j < i)) ++rank;
            key[span[i]] = w * kWidthStride + rank;
            if (unit) (*unit)[span[i]] = u;
        }
    }
    return key;
}

std::vector<char> REKS::same_role_aa_frozen() const {
    const int n_act = static_cast<int>(active_mo_indices_.size());
    std::vector<char> frozen(static_cast<size_t>(n_act) * (n_act - 1) / 2, 0);
    if (frozen.empty() || !catalog_.data || sa_cassette_.geminals_active_gen(0).size() < 2)
        return frozen;
    std::vector<int> unit;
    const auto key = active_role_keys(&unit);
    int r = 0;
    for (int i = 0; i < n_act; ++i)
        for (int j = i + 1; j < n_act; ++j, ++r)
            if (key[i] >= 0 && key[i] == key[j] && unit[i] != unit[j]) frozen[r] = 1;
    return frozen;
}

SharedMatrix REKS::build_uniform_active_fock() const {
    const int n_act = static_cast<int>(active_mo_indices_.size());
    if (n_act == 0 || static_cast<int>(reel_.J_act.size()) != n_act) return nullptr;

    const double q = static_cast<double>(nelectron_ - 2 * Ncore_) / static_cast<double>(n_act);
    const std::vector<double> w_ab(n_act, q), w_a(n_act, 0.5 * q);
    const auto pol = reks::scf::fock_exchange_policy(reel_, *functional_, *jk_);

    auto F_avg = std::make_shared<Matrix>("F_avg AO", nsopi_, nsopi_);
    F_avg->copy(H_);
    reks::scf::add_coulomb_pattern(F_avg, reel_, Ncore_, n_act, 2.0, w_ab.data());
    reks::scf::add_exchange_pattern(F_avg, reel_, Ncore_, n_act, pol, 1.0, w_a.data());
    return F_avg;
}

SharedMatrix REKS::same_role_canonicalizer(std::vector<double>* eigs, double* offdiag_norm) const {
    if (eigs) eigs->clear();
    if (offdiag_norm) *offdiag_norm = 0.0;
    const int n_act = static_cast<int>(active_mo_indices_.size());
    if (n_act < 2 || !catalog_.data || sa_cassette_.geminals_active_gen(0).size() < 2)
        return nullptr;
    auto F_avg = build_uniform_active_fock();
    if (!F_avg) return nullptr;

    // Role blocks: slots sharing a role key, ascending slot order, in ascending key order.
    const auto key = active_role_keys();
    std::map<int, std::vector<int>> block;
    for (int k = 0; k < n_act; ++k)
        if (key[k] >= 0) block[key[k]].push_back(k);

    // F_act = C_act^T F_avg C_act.
    const auto C_act = reks::pop::column_block(*Ca_, Ncore_, n_act);
    auto F_act = linalg::triplet(C_act, F_avg, C_act, true, false, false);
    double** Fap = F_act->pointer(0);

    auto V = std::make_shared<Matrix>("role canonicalizer", n_act, n_act);
    V->identity();
    double** Vp = V->pointer(0);
    double offdiag_sq = 0.0;
    for (const auto& [k, sl] : block) {
        const int m = static_cast<int>(sl.size());
        if (m < 2) continue;
        auto B = std::make_shared<Matrix>("F_avg role block", m, m);
        double** Bp = B->pointer(0);
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < m; ++j) {
                Bp[i][j] = 0.5 * (Fap[sl[i]][sl[j]] + Fap[sl[j]][sl[i]]);
                if (i != j) offdiag_sq += Bp[i][j] * Bp[i][j];
            }
        auto Bv = std::make_shared<Matrix>("role evecs", m, m);
        auto Be = std::make_shared<Vector>("role evals", m);
        B->diagonalize(Bv, Be, ascending);
        double** Bvp = Bv->pointer(0);
        // Eigenvector c goes to slot best[c], best = argmax_P sum_c Bv[P(c)][c]^2.
        std::vector<int> perm(m), best(m);
        std::iota(perm.begin(), perm.end(), 0);
        double best_overlap = -1.0;
        do {
            double s = 0.0;
            for (int c = 0; c < m; ++c) s += Bvp[perm[c]][c] * Bvp[perm[c]][c];
            if (s > best_overlap) {
                best_overlap = s;
                best = perm;
            }
        } while (std::next_permutation(perm.begin(), perm.end()));
        for (int c = 0; c < m; ++c) {
            const double sign = Bvp[best[c]][c] < 0.0 ? -1.0 : 1.0;
            for (int i = 0; i < m; ++i) Vp[sl[i]][sl[best[c]]] = sign * Bvp[i][c];
        }
        if (eigs)
            for (int c = 0; c < m; ++c) eigs->push_back(Be->get(c));
    }
    if (offdiag_norm) *offdiag_norm = std::sqrt(offdiag_sq);
    return V;
}

void REKS::rotate_active_columns(const Matrix& U) {
    const int n_act = static_cast<int>(active_mo_indices_.size());
    const int nso = Ca_->rowspi()[0];
    const int nmo = Ca_->colspi()[0];
    if (!reel_.trah_Ca_act_rot)
        reel_.trah_Ca_act_rot = std::make_shared<Matrix>("trah Ca_act_rot", nso, n_act);
    double** Cp = Ca_->pointer(0);
    double** Rp = reel_.trah_Ca_act_rot->pointer(0);
    C_DGEMM('N', 'N', nso, n_act, n_act, 1.0, &Cp[0][Ncore_], nmo, U.pointer(0)[0], n_act, 0.0,
            Rp[0], n_act);
    for (int mu = 0; mu < nso; ++mu) C_DCOPY(n_act, Rp[mu], 1, &Cp[mu][Ncore_], 1);
}

void REKS::canonicalize_same_role_frame() {
    std::vector<double> eig_report;
    double offdiag = 0.0;
    auto V = same_role_canonicalizer(&eig_report, &offdiag);
    if (!V) return;

    const int n_act = static_cast<int>(active_mo_indices_.size());
    const int nso = Ca_->rowspi()[0];
    const int nmo = Ca_->colspi()[0];
    double** Vp = V->pointer(0);

    double dev_max = 0.0;
    for (int i = 0; i < n_act; ++i)
        for (int j = 0; j < n_act; ++j)
            dev_max = std::max(dev_max, std::abs(Vp[i][j] - (i == j ? 1.0 : 0.0)));

    rotate_active_columns(*V);

    // T = Fa C_act; eps_a = c_a^T T_a.
    double** Cp = Ca_->pointer(0);
    double* eps_a = epsilon_a_->pointer(0);
    std::vector<double> T(static_cast<size_t>(nso) * n_act);
    C_DGEMM('N', 'N', nso, n_act, nso, 1.0, Fa_->pointer(0)[0], nso, &Cp[0][Ncore_], nmo, 0.0,
            T.data(), n_act);
    for (int k = 0; k < n_act; ++k)
        eps_a[Ncore_ + k] = C_DDOT(nso, &Cp[0][Ncore_ + k], nmo, T.data() + k, n_act);
    epsilon_b_->copy(*epsilon_a_);

    if (reports(4)) {
        outfile->Printf("  [CANON] iter=%d F_avg role offdiag=%.3e max|V-I|=%.3e eps_avg=",
                        iteration_, offdiag, dev_max);
        for (double e : eig_report) outfile->Printf(" %+.6f", e);
        outfile->Printf("\n");
    }
}

void REKS::print_orbitals() {
    if (!reports(2)) return;
    if (nirrep_ > 1) {
        throw PSIEXCEPTION("REKS::print_orbitals requires c1 symmetry (nirrep_=1)");
    }
    if (!catalog_.data || Ncore_ < 0) {
        HF::print_orbitals();
        return;
    }

    const int h = 0;
    const int nmo = nmopi_[h];
    const auto labels_irrep = molecule_->irrep_labels();
    const int n_active = static_cast<int>(active_mo_indices_.size());

    std::vector<int> mo_to_active(nmo, -1);
    for (int k = 0; k < n_active; ++k) {
        const int mo = active_mo_indices_[k];
        if (mo >= 0 && mo < nmo) mo_to_active[mo] = k;
    }

    const std::vector<int> rank = mo_energy_rank();

    using OrbEntry = std::pair<double, std::pair<std::string, int>>;
    std::vector<OrbEntry> core, vir;
    std::vector<std::tuple<double, int, int>> active;
    for (int a = 0; a < nmo; ++a) {
        const double e = epsilon_a_->get(h, a);
        const int rk = rank[a] + 1;
        if (mo_to_active[a] >= 0) {
            active.emplace_back(e, rk, mo_to_active[a]);
        } else if (a < Ncore_) {
            core.emplace_back(e, std::make_pair(labels_irrep[h], rk));
        } else {
            vir.emplace_back(e, std::make_pair(labels_irrep[h], rk));
        }
    }
    std::sort(core.begin(), core.end());
    std::sort(vir.begin(), vir.end());
    // Sorted by active-window slot (apos), not energy: labels a,b,c,... stay
    // fixed to their geminal slots.
    std::sort(active.begin(), active.end(),
              [](const std::tuple<double, int, int>& x, const std::tuple<double, int, int>& y) {
                  return std::get<2>(x) < std::get<2>(y);
              });

    {
        std::string buf;
        reks::report::append_legend(buf, "Orbital energies [Eh] = diagonal of the SA-REKS coupling "
                                         "Fock matrix in the MO basis.");
        outfile->Printf(buf + "\n");
    }

    char hdr[80];
    std::snprintf(hdr, sizeof(hdr), "Core, doubly occupied (%d):", static_cast<int>(core.size()));
    print_orbital_list(hdr, core);

    if (!active.empty()) {
        std::snprintf(hdr, sizeof(hdr), "Active, fractionally occupied (%d):",
                      static_cast<int>(active.size()));
        outfile->Printf("      %s\n\n", hdr);

        // One column per (sector, generation, scheme) with an active geminal; a
        // (sector, generation) with none is skipped. A single global scheme labels
        // columns n, m, u, ...; extra schemes or sectors add tags (nt1, mt1, ...).
        // Entries outside a column's partition read NaN.
        struct FonColumn {
            int sector;
            int gen;
            int scheme;
            std::vector<double> fon;
        };
        std::vector<FonColumn> cols;
        for (int sec = 0; sec < sa_cassette_.n_sectors(); ++sec) {
            for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen) {
                const auto& act = sa_cassette_.geminals_active(sec, gen);
                if (act.empty()) continue;
                std::vector<int> gen_schemes;
                for (int g : act) {
                    const int s = sa_cassette_.geminal_templates()[g].scheme;
                    if (std::find(gen_schemes.begin(), gen_schemes.end(), s) == gen_schemes.end())
                        gen_schemes.push_back(s);
                }
                std::sort(gen_schemes.begin(), gen_schemes.end());
                for (int s : gen_schemes) {
                    FonColumn col;
                    col.sector = sec;
                    col.gen = gen;
                    col.scheme = s;
                    col.fon.assign(n_active, std::numeric_limits<double>::quiet_NaN());
                    for (int g : act) {
                        if (sa_cassette_.geminal_templates()[g].scheme != s) continue;
                        const auto orbs = sa_cassette_.geminal_orbital_span(g);
                        for (int j = 0; j < orbs.size(); ++j)
                            col.fon[orbs[j]] = reel_.fon_state[sec].layers[gen][g].n[j];
                    }
                    cols.push_back(std::move(col));
                }
            }
        }

        std::vector<int> all_schemes;
        for (const auto& c : cols)
            if (std::find(all_schemes.begin(), all_schemes.end(), c.scheme) == all_schemes.end())
                all_schemes.push_back(c.scheme);
        std::sort(all_schemes.begin(), all_schemes.end());
        const bool multi_scheme = all_schemes.size() > 1;
        const int ncol = static_cast<int>(cols.size());

        // Slot-letter partition "(a,f) & ..." for scheme s and its energy-rank
        // twin, pooled over all generations and de-duplicated. A geminal of width
        // w prints its w orbitals in window order. Returns the geminal count.
        auto partition_strings = [&](int s, std::string& slots, std::string& ranks) {
            std::vector<std::vector<int>> gems;
            for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen)
                for (int g : sa_cassette_.geminals_active_gen(gen)) {
                    if (sa_cassette_.geminal_templates()[g].scheme != s) continue;
                    const auto span = sa_cassette_.geminal_orbital_span(g);
                    std::vector<int> orbs(span.begin(), span.end());
                    if (std::find(gems.begin(), gems.end(), orbs) == gems.end())
                        gems.push_back(std::move(orbs));
                }
            std::sort(gems.begin(), gems.end());
            slots.clear();
            ranks.clear();
            for (size_t i = 0; i < gems.size(); ++i) {
                if (i) { slots += " & "; ranks += " & "; }
                slots += "(";
                ranks += "(";
                for (size_t j = 0; j < gems[i].size(); ++j) {
                    const int p = gems[i][j];
                    if (j) { slots += ","; ranks += ","; }
                    slots += reks::report::orbital_label(p);
                    ranks += std::to_string(rank[active_mo_indices_[p]] + 1) + labels_irrep[h];
                }
                slots += ")";
                ranks += ")";
            }
            return gems.size();
        };

        if (ncol > 1) {
            // Header: one shared scheme line when a single pairing scheme spans
            // all generations, else a per-scheme legend.
            if (!multi_scheme) {
                std::string slots, ranks;
                if (partition_strings(all_schemes[0], slots, ranks) > 0)
                    outfile->Printf("        Pairing scheme %d: %s = %s\n\n", all_schemes[0],
                                    slots.c_str(), ranks.c_str());
            } else {
                for (size_t i = 0; i < all_schemes.size(); ++i) {
                    std::string slots, ranks;
                    partition_strings(all_schemes[i], slots, ranks);
                    outfile->Printf("        Pairing scheme %d: %s = %s\n", all_schemes[i],
                                    slots.c_str(), ranks.c_str());
                }
                outfile->Printf("\n");
            }

            // Cell body "<label> = <fon>"; label carries a scheme index only when
            // more than one pairing scheme is present.
            auto make_body = [&](const FonColumn& c, const std::string& orb, double v) {
                std::string lab = reks::studio::fon_channel_name(
                    c.gen, c.sector, multi_scheme ? c.scheme : -1);
                lab += "_" + orb;
                char buf[64];
                std::snprintf(buf, sizeof(buf), "%s = %9.6f", lab.c_str(), v);
                return std::string(buf);
            };

            // Uniform value-cell width so the columns line up.
            size_t body_w = 0;
            for (const auto& it : active) {
                const int apos = std::get<2>(it);
                const std::string orb = reks::report::orbital_label(apos);
                for (const auto& c : cols)
                    if (!std::isnan(c.fon[apos]))
                        body_w = std::max(body_w, make_body(c, orb, c.fon[apos]).size());
            }

            constexpr int col_gap = 4;
            for (const auto& it : active) {
                const double e = std::get<0>(it);
                const int rk = std::get<1>(it);
                const int apos = std::get<2>(it);
                const std::string orb = reks::report::orbital_label(apos);
                char prefix[64];
                std::snprintf(prefix, sizeof(prefix), "      %4d%-4s%11.6f  (%s)",
                              rk, labels_irrep[h].c_str(), e, orb.c_str());
                std::string row = prefix;
                for (const auto& c : cols) {
                    row += std::string(col_gap, ' ');
                    std::string body = std::isnan(c.fon[apos])
                                           ? std::string()
                                           : make_body(c, orb, c.fon[apos]);
                    body.resize(body_w, ' ');
                    row += body;
                }
                while (!row.empty() && row.back() == ' ') row.pop_back();
                outfile->Printf("%s\n", row.c_str());
            }
        } else {
            std::vector<double> fon_of_active_pos(
                n_active, std::numeric_limits<double>::quiet_NaN());
            for (int g : sa_cassette_.geminals_active_gen(0)) {
                const auto orbs = sa_cassette_.geminal_orbital_span(g);
                for (int j = 0; j < orbs.size(); ++j)
                    fon_of_active_pos[orbs[j]] = sa_fons().layers[0][g].n[j];
            }
            if (!all_schemes.empty()) {
                std::string slots, ranks;
                if (partition_strings(all_schemes[0], slots, ranks) > 0)
                    outfile->Printf("        Pairing scheme %d: %s = %s\n\n", all_schemes[0],
                                    slots.c_str(), ranks.c_str());
            }

            for (const auto& it : active) {
                const double e = std::get<0>(it);
                const int rk = std::get<1>(it);
                const int apos = std::get<2>(it);
                const std::string lbl = reks::report::orbital_label(apos);
                outfile->Printf("      %4d%-4s%11.6f  (%s)    n_%s = %9.6f\n",
                                rk, labels_irrep[h].c_str(), e, lbl.c_str(), lbl.c_str(),
                                fon_of_active_pos[apos]);
            }
        }
        outfile->Printf("\n");
    }

    std::snprintf(hdr, sizeof(hdr), "Virtual (%d):", static_cast<int>(vir.size()));
    print_orbital_list(hdr, vir);
}

// rank[mo] = position of mo when all MOs are sorted by (epsilon_a_, mo_index)
// ascending, on irrep 0.
std::vector<int> REKS::mo_energy_rank() const {
    const int h = 0;
    const int nmo = nmopi_[h];
    std::vector<std::pair<double, int>> orb_e(nmo);
    for (int a = 0; a < nmo; ++a) orb_e[a] = std::make_pair(epsilon_a_->get(h, a), a);
    std::sort(orb_e.begin(), orb_e.end());
    std::vector<int> rank(nmo);
    for (int a = 0; a < nmo; ++a) rank[orb_e[a].second] = a;
    return rank;
}

// Irrep is always "A": REKS forces C1.
std::vector<std::string> REKS::active_orbital_labels() const {
    const auto rank = mo_energy_rank();
    const std::string irrep = molecule_->irrep_labels()[0];
    std::vector<std::string> out(active_mo_indices_.size());
    for (size_t k = 0; k < active_mo_indices_.size(); ++k)
        out[k] = mo_rank_label(rank[active_mo_indices_[k]], irrep);
    return out;
}

std::string REKS::si_array_name(int K, const std::string& base) const {
    return sector_psivar_name(si_cassettes_[K].sector(), base + " K=" + std::to_string(K));
}

bool REKS::si_velocity_moment(int K, int I, int J, std::array<double, 3>& p) const {
    if (K < 0 || K >= static_cast<int>(si_velocity_moments_.size()) || I == J) return false;
    const VelocityMoments& v = si_velocity_moments_[K];
    const int lo = std::min(I, J), hi = std::max(I, J);
    if (v.p.empty() || lo < 0 || hi >= v.n) return false;
    const auto& q = v.p[reks::si_pair_index(lo, hi, v.n)];
    const double sign = I < J ? 1.0 : -1.0;
    for (int a = 0; a < 3; ++a) p[a] = sign * q[a];
    return true;
}

std::vector<std::string> REKS::mo_labels() const {
    const auto rank = mo_energy_rank();
    const std::string irrep = molecule_->irrep_labels()[0];
    std::vector<std::string> out(rank.size());
    for (size_t p = 0; p < rank.size(); ++p) out[p] = mo_rank_label(rank[p], irrep);
    for (size_t k = 0; k < active_mo_indices_.size(); ++k)
        out[active_mo_indices_[k]] += "(" + reks::report::orbital_label(static_cast<int>(k)) + ")";
    return out;
}

void REKS::build_fon_blocks() {
    // fon_blocks_ = { (s, gen, 0, count) : count = free FON DOFs of (s, gen) > 0 },
    // ordered lexicographically by (s, gen); offset is assigned later and left 0
    // here.
    fon_blocks_.clear();
    for (int s = 0; s < sa_cassette_.n_sectors(); ++s)
        for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen) {
            const int count = n_free_fon_dofs(s, gen, sa_cassette_);
            if (count == 0) continue;
            fon_blocks_.push_back(reks::studio::FonBlock{s, gen, 0, count});
        }
}

void REKS::combined_step() {
    timer_on("REKS: combined_step");
    ScopedStage _ss_cs(reports(4) ? &scf_iter_times_ : nullptr, "combined_step");

    int n_act = static_cast<int>(active_mo_indices_.size());
    int n_rot = n_act * (n_act - 1) / 2;
    // Joint vector [n_rot | FON blocks in lexicographic (s, gen) order]; each block
    // spans [blk.offset, blk.offset + blk.count), and blk.count = sum_g (width_g - 1)
    // over the block's active geminals: the free occupations, geminal-major and
    // component-ascending, the dependent n[width-1] = 2 - sum not being a DOF.
    // N == gh.N.
    std::vector<reks::studio::FonBlock> blocks = fon_blocks_;
    int N = n_rot;
    for (auto& blk : blocks) { blk.offset = N; N += blk.count; }
    // Per-generation FON floor: REKS_<G>_FON if set (>= 0), else open lower 0.
    // Floors are uniform across sectors, so they key on generation only.
    auto fon_lower = [&](int gen) {
        return reks_fon_lower_[gen] >= 0.0 ? reks_fon_lower_[gen] : 0.0;
    };
    // SA-sector and gen 0 (n, PPS) FON count.
    const int sa_s = sa_sector();
    const int n_fon = static_cast<int>(sa_cassette_.geminals_active_gen(0).size());

    if (reports(4) && iteration_ <= 2) {
        int n_sa = n_sa_microstates();
        std::string fon_counts;
        for (const auto& blk : blocks)
            fon_counts += " " + reks::studio::fon_channel_name(blk.gen, blk.s) +
                          "fon=" + std::to_string(blk.count);
        outfile->Printf("  [COMBINED_STEP] entry iter=%d  n_act=%d n_rot=%d%s n_sa=%d N=%d\n",
                        iteration_, n_act, n_rot, fon_counts.c_str(), n_sa, N);
        outfile->Printf("  [COMBINED_STEP]   trah_state_.initialized=%d trust_radius=%.6f\n",
                        trah_state_.initialized ? 1 : 0, trah_state_.trust_radius);
        outfile->Printf("  [COMBINED_STEP]   guess_Ca_=%s  kappa_disabled=%d gvb_diis_active=%d\n",
                        guess_Ca_ ? "SET" : "nullptr",
                        trah_kappa_disabled_ ? 1 : 0, ctrl_state_.is_active() ? 1 : 0);
        outfile->Printf("  [E_MICRO] iter=%d", iteration_);
        { int shown = 0;
          for (int L : sa_cassette_.microstates()) {
              if (shown++ >= 8) break;
              outfile->Printf(" E[%s]=%.6f",
                              reks::report::microstate_label(sa_cassette_, L).c_str(), reel_.E_L[L]);
          } }
        outfile->Printf("\n");
        outfile->Printf("  [C_MICRO] iter=%d", iteration_);
        { int shown = 0;
          for (int L : sa_cassette_.microstates()) {
              if (shown++ >= 8) break;
              outfile->Printf(" C[%s]=%.6f",
                              reks::report::microstate_label(sa_cassette_, L).c_str(), reel_.C_L[L]);
          } }
        outfile->Printf("\n");
        outfile->Printf("  [FON] iter=%d", iteration_);
        for (const auto& blk : blocks) {
            const std::string chan = reks::studio::fon_channel_name(blk.gen, blk.s);
            const auto& gem = sa_cassette_.geminals_active(blk.s, blk.gen);
            for (size_t k = 0; k < gem.size(); ++k) {
                const auto& fon = reel_.fon_state[blk.s].layers[blk.gen][gem[k]];
                const int w = sa_cassette_.geminal_width(gem[k]);
                outfile->Printf(" %s-FON%zu=(", chan.c_str(), k);
                for (int j = 0; j < w; ++j)
                    outfile->Printf("%.8f%s", fon.n[j], j + 1 < w ? ", " : "");
                outfile->Printf(")");
            }
        }
        outfile->Printf("\n");
    }

    // First-call FON seed (gen 0): READ guess kept as-is, else set to the simplex
    // centroid n_j = 2/width (equal occupancy); the CI-Hamiltonian-diag seed is
    // computed for debug print only.
    if (!trah_state_.initialized) {
        const auto& sa_gem0 = sa_cassette_.geminals_active_gen(0);
        // Equal-occupancy seed of the SA sector's generation 0: n_j = 2 / width,
        // the centroid of the 2-electron simplex (1.0, 1.0 at width 2).
        auto seed_gen0_equal_occupancy = [&]() {
            for (int g : sa_gem0) {
                const int w = sa_cassette_.geminal_width(g);
                const auto centroid = reks::simplex::simplex_centroid(w);
                for (int j = 0; j < w; ++j) reel_.fon_state[sa_s].layers[0][g].n[j] = centroid[j];
            }
        };
        if (guess_Ca_ && has_read_fon_guess() && !read_boundary_trap_) {
            // FON already holds the restored READ guess; keep as-is.
            if (reports(4)) {
                outfile->Printf(
                    "  [TRAH] iter=%d CI-init SKIPPED: FON restored from READ guess, keeping",
                    iteration_);
                auto fv = n_fon_vector();
                for (size_t k = 0; k < fv.size(); ++k)
                    outfile->Printf(" %.10f", fv[k]);
                outfile->Printf("\n");
            }
        } else if (guess_Ca_ && has_read_fon_guess() && read_boundary_trap_) {
            // READ boundary trap escape: prev step was zero (KKT + g_orb=0), so
            // reset to equal occupancy and let TRAH explore the full landscape.
            seed_gen0_equal_occupancy();
            read_boundary_trap_ = false;
            clear_read_fon_guess();
            if (reports(4)) {
                auto ci_fon = reks::fon_init_from_ci(sa_sector(), sa_cassette_, reel_.E_L, iteration_);
                outfile->Printf("  [TRAH] iter=%d BOUNDARY TRAP ESCAPE: CI-init FON (raw):", iteration_);
                for (size_t k = 0; k < ci_fon.size(); ++k) outfile->Printf(" %.6f", ci_fon[k]);
                outfile->Printf(" -> reset to equal occupancy (explore full landscape)\n");
            }
        } else {
            // Cold path: CI-init from noisy early E_L is unreliable; start at
            // equal occupancy and let the gradients find the FON.
            seed_gen0_equal_occupancy();
            if (reports(4)) {
                auto ci_fon = reks::fon_init_from_ci(sa_sector(), sa_cassette_, reel_.E_L, iteration_);
                outfile->Printf("  [TRAH] iter=%d CI-init FON (raw):", iteration_);
                for (size_t k = 0; k < ci_fon.size(); ++k) outfile->Printf(" %.6f", ci_fon[k]);
                outfile->Printf(" -> reset to equal occupancy (cold path)\n");
            }
        }
    }

    auto F_gen = build_generalized_fock();

    // Active-MO ERI tiles for all canonical pairs p <= q: the 2e part of the
    // act-act orbital Hessian, off the DF backend's half transform or one J-only pass.
    reks::ActiveEriTiles hess_eri;
    if (n_act >= 2) {
        std::vector<std::pair<int, int>> canonical_pairs;
        canonical_pairs.reserve(static_cast<size_t>(n_act) * (n_act + 1) / 2);
        for (int p = 0; p < n_act; ++p)
            for (int q = p; q < n_act; ++q) canonical_pairs.emplace_back(p, q);
        hess_eri = compute_active_mo_eri(active_mo_indices_, canonical_pairs,
                                         &scf_iter_times_);
    }
    // XC-kernel block of the act-act Hessian (empty for HF content).
    const std::vector<double> hess_xc = compute_active_xc_hessian(&scf_iter_times_);

    // Joint gradient + Hessian, one FON block per active (sector, generation).
    auto gh = reks::REKSGradientEngine::compute(F_gen, reel_, sa_cassette_,
                                                reel_.F_MO_arows_a_L, reel_.F_MO_arows_b_L,
                                                reel_.E_L, reel_.C_L, active_mo_indices_,
                                                reports(4), &hess_eri,
                                                functional_->x_alpha(), &hess_xc);

    // Engine and host must agree on the joint-vector length.
    if (gh.N != N)
        throw PSIEXCEPTION(
            "combined_step: gradient engine joint size " + std::to_string(gh.N) +
            " != combined_step joint size " + std::to_string(N) +
            "; engine/host FON layout mismatch.");

    // IPR penalty Hessian (gradient already routed through F_gen).
    add_ipr_contribution_to_hessian(gh.H, N);

    if (reports(4) && lambda_ipr_ > 0.0) {
        double g_orb_max = 0.0;
        for (int i = 0; i < n_rot; ++i)
            g_orb_max = std::max(g_orb_max, std::abs(gh.g[i]));
        print_ipr_iteration_diagnostic(iteration_, g_orb_max);
    }

    // x_current = [kappa=0..., FON blocks in (s, gen) order...].
    std::vector<double> x_current(N, 0.0);
    for (const auto& blk : blocks) {
        const auto fv = fon_vector(blk.s, blk.gen);
        for (int k = 0; k < blk.count; ++k) x_current[blk.offset + k] = fv[k];
    }

    // Bounds: kappa in [-max_kappa, max_kappa]; FON in [fon_lower(gen), 2].
    double max_kappa = 0.3;
    std::vector<double> lower(N), upper(N);
    for (int i = 0; i < n_rot; ++i) {
        lower[i] = -max_kappa;
        upper[i] = max_kappa;
    }
    for (const auto& blk : blocks) {
        const double lo = fon_lower(blk.gen);
        for (int k = 0; k < blk.count; ++k) {
            lower[blk.offset + k] = lo;
            upper[blk.offset + k] = 2.0;
        }
    }

    // KKT elimination: zero gradient/row/col for boundary-locked FON;
    // prevents phantom leakage through H_of into other variables. Each
    // generation honours its own lower bound (e.g. the REKS_M_FON floor on m).
    for (const auto& blk : blocks) {
        const std::string chan = reks::studio::fon_channel_name(blk.gen, blk.s);
        for (int k = 0; k < blk.count; ++k) {
            int idx = blk.offset + k;
            double fon_k = x_current[idx];
            double g_fon_k = gh.g[idx];
            bool locked_upper = (fon_k >= upper[idx] - 1e-8) && (g_fon_k < 0);
            bool locked_lower = (fon_k <= lower[idx] + 1e-8) && (g_fon_k > 0);
            if (locked_upper || locked_lower) {
                gh.g[idx] = 0.0;
                for (int j = 0; j < N; ++j) {
                    gh.H[idx * N + j] = 0.0;
                    gh.H[j * N + idx] = 0.0;
                }
                gh.H[idx * N + idx] = 1.0;
                if (reports(4)) {
                    outfile->Printf("  [TRAH] iter=%d KKT-eliminate %sfon%d (f=%.6f, g=%+.6f)\n",
                                    iteration_, chan.c_str(), k, fon_k, g_fon_k);
                }
            }
        }
    }

    // Same-role inter-geminal rotations: zero gradient and couplings, unit diagonal.
    {
        const auto aa_frozen = same_role_aa_frozen();
        int n_rot_frozen = 0;
        for (int i = 0; i < n_rot; ++i) {
            if (!aa_frozen[i]) continue;
            ++n_rot_frozen;
            gh.g[i] = 0.0;
            for (int j = 0; j < N; ++j) {
                gh.H[i * N + j] = 0.0;
                gh.H[j * N + i] = 0.0;
            }
            gh.H[i * N + i] = 1.0;
        }
        if (reports(4) && n_rot_frozen > 0 && iteration_ <= 2)
            outfile->Printf("  [COMBINED_STEP] iter=%d same-role projection: %d of %d rotations fixed\n",
                            iteration_, n_rot_frozen, n_rot);
    }

    // Two kinds of variables share the joint step. A geminal's own degrees of freedom
    // -- its intra-pair rotation and its occupations -- are minimized (the pair
    // function is variational), while the inter-pair rotations seek a stationary
    // point: the symmetry-adapted ensemble is a saddle along them. The block of the
    // minimization set is rebuilt from |lambda| of its own spectrum, so a concave
    // direction there (the cold-start centroid n = 1 sits on a maximum of E(n), the
    // bonding/antibonding rotation far from the pair's optimum) is walked down, and
    // the joint solve follows only the inter-pair modes to their stationary value.
    {
        std::vector<int> unit_of(n_act, -1);
        const auto& gem0 = sa_cassette_.geminals_active_gen(0);
        for (int u = 0; u < static_cast<int>(gem0.size()); ++u)
            for (int orb : sa_cassette_.geminal_orbital_span(gem0[u])) unit_of[orb] = u;
        std::vector<int> min_set;
        {
            int r = 0;
            for (int i = 0; i < n_act; ++i)
                for (int j = i + 1; j < n_act; ++j, ++r)
                    if (unit_of[i] >= 0 && unit_of[i] == unit_of[j]) min_set.push_back(r);
        }
        for (int i = n_rot; i < N; ++i) min_set.push_back(i);
        const int nm = static_cast<int>(min_set.size());
        if (nm > 0) {
            std::vector<double> Hmm(static_cast<size_t>(nm) * nm), evals, evecs;
            for (int a = 0; a < nm; ++a)
                for (int b = 0; b < nm; ++b) Hmm[a * nm + b] = gh.H[min_set[a] * N + min_set[b]];
            reks::lapack_diagonalize(Hmm.data(), nm, evals, evecs);
            if (evals.front() < 0.0) {
                // Hmm' = V |Lambda| V^T; V[k*nm + i] = k-th component of eigenvector i.
                for (int a = 0; a < nm; ++a)
                    for (int b = 0; b < nm; ++b) {
                        double h = 0.0;
                        for (int i = 0; i < nm; ++i)
                            h += evecs[a * nm + i] * std::abs(evals[i]) * evecs[b * nm + i];
                        gh.H[min_set[a] * N + min_set[b]] = h;
                    }
                if (reports(4)) {
                    outfile->Printf("  [TRAH] iter=%d minimization block concave, |H| applied; evals:", iteration_);
                    for (double ev : evals) outfile->Printf(" %+.4e", ev);
                    outfile->Printf("\n");
                }
            }
        }
    }

    // Trust radius from the previous step's residual prediction: the KKT-reduced
    // gradient is the residual the step solver drives to zero.
    const double gnorm_sq = C_DDOT(N, gh.g.data(), 1, gh.g.data(), 1);
    if (trah_state_.initialized) {
        reks::TrustRegionSolver::update_trust_radius(gnorm_sq, trah_state_);
        if (reports(4)) {
            outfile->Printf("  [TRAH] iter=%d |g|^2 prev=%.3e pred=%.3e now=%.3e rho=%8.4f TR=%.4f\n",
                            iteration_, trah_state_.prev_gnorm_sq, trah_state_.prev_pred_gnorm_sq,
                            gnorm_sq, trah_state_.prev_rho, trah_state_.trust_radius);
        }
    }

    auto step_result = reks::TrustRegionSolver::compute_step(gh.g, gh.H, lower, upper, x_current, trah_state_);

    if (reports(4) && step_result.n_active_bounds > 0) {
        outfile->Printf("  [AUTOPILOT] iter=%d BOUNDS: %d vars clamped.", iteration_, step_result.n_active_bounds);
        for (const auto& blk : blocks) {
            const std::string chan = reks::studio::fon_channel_name(blk.gen, blk.s);
            for (int k = 0; k < blk.count; ++k) {
                int idx = blk.offset + k;
                double fon = x_current[idx];
                double s_fon = step_result.step[idx];
                double fon_new = fon + s_fon;
                if (std::abs(s_fon) < 1e-12 && (fon >= 2.0 - 1e-8 || fon <= 1e-8)) {
                    outfile->Printf(" %sfon%d=%.4f(clamped,delta=0)", chan.c_str(), k, fon);
                } else {
                    outfile->Printf(" %sfon%d=%.4f->%.4f(delta=%+.6f)", chan.c_str(), k, fon, fon_new, s_fon);
                }
            }
        }
        double s_orb_sq = 0.0, s_fon_sq = 0.0;
        for (int i = 0; i < n_rot; ++i) s_orb_sq += step_result.step[i] * step_result.step[i];
        for (int c = n_rot; c < N; ++c) s_fon_sq += step_result.step[c] * step_result.step[c];
        double s_total = std::sqrt(s_orb_sq + s_fon_sq);
        outfile->Printf(" orb_frac=%.4f\n", s_total > 1e-15 ? std::sqrt(s_orb_sq) / s_total : 0.0);
    }

    // trah_kappa_disabled (DIIS takeover): kappa zeroed, FON-only step.
    if (trah_kappa_disabled_) {
        for (int k = 0; k < n_rot; ++k) {
            step_result.step[k] = 0.0;
        }
        step_result.predicted_decrease =
            reks::TrustRegionSolver::predicted_decrease(gh.g.data(), gh.H.data(), step_result.step.data(), N);
        step_result.pred_gnorm_sq =
            reks::TrustRegionSolver::predicted_gnorm_sq(gh.g.data(), gh.H.data(), step_result.step.data(), N);
    }

    // READ boundary trap: zero step + all-FON KKT-locked = wrong basin.
    if (guess_Ca_ && has_read_fon_guess() && !trah_state_.initialized) {
        double step_norm_trap = 0.0;
        for (int i = 0; i < N; ++i) step_norm_trap += step_result.step[i] * step_result.step[i];
        step_norm_trap = std::sqrt(step_norm_trap);
        if (step_norm_trap < 1e-10) {
            read_boundary_trap_ = true;
            // Do NOT mark initialized; CI-init must re-run.
            if (reports(4)) {
                outfile->Printf(
                    "  [TRAH] iter=%d BOUNDARY TRAP DETECTED: ||step||=%.2e, "
                    "will restart FON via CI-init on next iteration\n",
                    iteration_, step_norm_trap);
            }
            timer_off("REKS: combined_step");
            return;
        }
    }

    // Residual bookkeeping for the next iteration's trust-radius update.
    trah_state_.initialized = true;
    trah_state_.prev_gnorm_sq = gnorm_sq;
    trah_state_.prev_pred_gnorm_sq = step_result.pred_gnorm_sq;

    // Decompose the quadratic model -dE = -(g^T s + 0.5 s^T H s) by subspace block:
    // orb (rotation block), one FON term per (sector, generation) block (its own
    // diagonal block), and one orbital x FON cross term per block (s_orb^T H_of
    // s_fon). Cross-block FON x FON entries are identically zero (block-diagonal
    // Hessian).
    {
        const auto& s = step_result.step;
        const auto& g = gh.g;
        const auto& H = gh.H;

        double pred_orb = 0.0;
        for (int i = 0; i < n_rot; ++i) {
            pred_orb += g[i] * s[i];
            for (int j = 0; j < n_rot; ++j) {
                pred_orb += 0.5 * s[i] * H[i * N + j] * s[j];
            }
        }

        std::vector<double> pred_fon(blocks.size(), 0.0), pred_cross(blocks.size(), 0.0);
        for (size_t bi = 0; bi < blocks.size(); ++bi) {
            const int b = blocks[bi].offset;
            const int e = b + blocks[bi].count;
            for (int i = b; i < e; ++i) {
                pred_fon[bi] += g[i] * s[i];
                for (int j = b; j < e; ++j) {
                    pred_fon[bi] += 0.5 * s[i] * H[i * N + j] * s[j];
                }
            }
            // Cross orbital-FON predicted-decrease term: debug print only.
            if (reports(4)) {
                for (int i = 0; i < n_rot; ++i) {
                    for (int j = b; j < e; ++j) {
                        pred_cross[bi] += s[i] * H[i * N + j] * s[j];
                    }
                }
            }
        }

        // Sign flip: positive = decrease.
        step_result.pred_orb = -pred_orb;
        trah_state_.prev_pred_orb = step_result.pred_orb;
        step_result.pred_fon.assign(blocks.size(), 0.0);
        step_result.pred_cross.assign(blocks.size(), 0.0);
        trah_state_.prev_pred_fon.assign(blocks.size(), 0.0);
        trah_state_.prev_pred_cross.assign(blocks.size(), 0.0);
        for (size_t bi = 0; bi < blocks.size(); ++bi) {
            step_result.pred_fon[bi]   = -pred_fon[bi];
            step_result.pred_cross[bi] = -pred_cross[bi];
            trah_state_.prev_pred_fon[bi]   = step_result.pred_fon[bi];
            trah_state_.prev_pred_cross[bi] = step_result.pred_cross[bi];
        }
        trah_state_.prev_step_on_boundary = step_result.step_on_boundary;
    }

    // Apply FON step, one block per (sector, generation): fon_post = clamp(fon_pre
    // + step, [0,2]). Margin guard caps the first entry into the margin zone at
    // +/- fon_bnd_margin from a bound; once inside, small steps reach it naturally.
    constexpr double fon_bnd_margin = 1e-8;
    std::vector<std::vector<double>> fon_pre(blocks.size()), fon_post(blocks.size());
    for (size_t bi = 0; bi < blocks.size(); ++bi) {
        const auto& blk = blocks[bi];
        fon_pre[bi].resize(blk.count);
        fon_post[bi].resize(blk.count);
        for (int k = 0; k < blk.count; ++k) {
            fon_pre[bi][k] = x_current[blk.offset + k];
            double new_fon = fon_pre[bi][k] + step_result.step[blk.offset + k];
            new_fon = std::max(0.0, std::min(2.0, new_fon));
            if (new_fon >= 2.0 - fon_bnd_margin && fon_pre[bi][k] < 2.0 - fon_bnd_margin) {
                new_fon = 2.0 - fon_bnd_margin;
            }
            if (new_fon <= fon_bnd_margin && fon_pre[bi][k] > fon_bnd_margin) {
                new_fon = fon_bnd_margin;
            }
            fon_post[bi][k] = new_fon;
        }
        set_fon_vector(blk.s, blk.gen, fon_post[bi]);
    }

    // Apply orbital rotation Ca_ <- Ca_ * exp(K) (antisymmetric K).
    // K is nonzero only in the active x active block, so exp(K) is identity
    // outside it and the rotation only mixes the n_act active columns of Ca_.
    // Work the n_act x n_act block directly: O(nso*n_act^2), not O(nso^3).
    if (n_rot > 0) {
        if (!reel_.trah_K)
            reel_.trah_K = std::make_shared<Matrix>("trah K", n_act, n_act);

        double** Kp = reel_.trah_K->pointer(0);
        reel_.trah_K->zero();

        int idx = 0;
        double max_kappa = 0.0;
        for (int i = 0; i < n_act; ++i) {
            for (int j = i + 1; j < n_act; ++j) {
                double kappa_ij = step_result.step[idx];
                Kp[i][j] = kappa_ij;
                Kp[j][i] = -kappa_ij;
                if (std::abs(kappa_ij) > max_kappa) max_kappa = std::abs(kappa_ij);
                ++idx;
            }
        }

        reel_.trah_K->expm(4, true);  // K_act -> U = exp(K_act)

        rotate_active_columns(*reel_.trah_K);

        if (reports(4)) {
            outfile->Printf("  [TRAH] iter=%d Applied orbital rotation: max|kappa|=%.6f\n", iteration_, max_kappa);
        }
    }

    if (reports(4)) {
        int it = iteration_;

        outfile->Printf("  [TRAH] iter=%d%s\n", it, trah_kappa_disabled_ ? " (kappa disabled)" : "");

        double g_norm = 0.0;
        for (int i = 0; i < N; ++i) g_norm += gh.g[i] * gh.g[i];
        g_norm = std::sqrt(g_norm);

        double step_norm = 0.0;
        for (int i = 0; i < N; ++i) step_norm += step_result.step[i] * step_result.step[i];
        step_norm = std::sqrt(step_norm);

        double step_over_tr = (trah_state_.trust_radius > 1e-15) ? step_norm / trah_state_.trust_radius : 0.0;
        outfile->Printf("  [TRAH] iter=%d ||g||=%10.6f ||step||=%10.6f TR=%6.3f step/TR=%.4f mu=%10.6f pred=%12.8f", it,
                        g_norm, step_norm, trah_state_.trust_radius, step_over_tr, step_result.mu,
                        step_result.predicted_decrease);
        if (step_result.n_active_bounds > 0) outfile->Printf(" bounds=%d", step_result.n_active_bounds);
        outfile->Printf("\n");

        // Step-gradient alignment per subspace (cos=-1 steepest descent, ~0 TR fighting Newton).
        {
            double dot_orb = 0.0, sn_orb = 0.0, gn_orb = 0.0;
            for (int i = 0; i < n_rot; ++i) {
                dot_orb += step_result.step[i] * gh.g[i];
                sn_orb  += step_result.step[i] * step_result.step[i];
                gn_orb  += gh.g[i] * gh.g[i];
            }
            double dot_total = 0.0;
            for (int i = 0; i < N; ++i) dot_total += step_result.step[i] * gh.g[i];
            double denom_orb   = std::sqrt(sn_orb) * std::sqrt(gn_orb);
            double denom_total = step_norm * g_norm;
            outfile->Printf("  [TRAH] iter=%d cos(step,g): total=%+.4f orb=%+.4f", it,
                            denom_total > 1e-15 ? dot_total / denom_total : 0.0,
                            denom_orb   > 1e-15 ? dot_orb   / denom_orb   : 0.0);
            for (const auto& blk : blocks) {
                if (blk.count == 0) continue;
                double dot = 0.0, sn = 0.0, gn = 0.0;
                for (int i = blk.offset; i < blk.offset + blk.count; ++i) {
                    dot += step_result.step[i] * gh.g[i];
                    sn  += step_result.step[i] * step_result.step[i];
                    gn  += gh.g[i] * gh.g[i];
                }
                double denom = std::sqrt(sn) * std::sqrt(gn);
                outfile->Printf(" %sfon=%+.4f",
                                reks::studio::fon_channel_name(blk.gen, blk.s).c_str(),
                                denom > 1e-15 ? dot / denom : 0.0);
            }
            outfile->Printf("\n");
        }

        std::vector<std::string> labels(N);
        {
            int idx = 0;
            for (int i = 0; i < n_act; ++i) {
                for (int j = i + 1; j < n_act; ++j) {
                    labels[idx] = "k(" + std::to_string(active_mo_indices_[i]) + "," +
                                  std::to_string(active_mo_indices_[j]) + ")";
                    ++idx;
                }
            }
            // One label per free occupation: the channel, the geminal's orbital
            // tuple, and -- for a geminal wider than 2, whose free occupations
            // share that tuple -- the component index.
            for (const auto& blk : blocks) {
                const std::string chan = reks::studio::fon_channel_name(blk.gen, blk.s);
                int k = 0;
                for (int g : sa_cassette_.geminals_active(blk.s, blk.gen)) {
                    const auto orbs = sa_cassette_.geminal_orbital_span(g);
                    std::string tuple = "(";
                    for (int j = 0; j < orbs.size(); ++j)
                        tuple += (j ? "," : "") + std::to_string(active_mo_indices_[orbs[j]]);
                    tuple += ")";
                    for (int c = 0; c + 1 < orbs.size(); ++c, ++k)
                        labels[blk.offset + k] =
                            chan + tuple + (orbs.size() > 2 ? "." + std::to_string(c) : "");
                }
            }
        }

        int lw = 0;
        for (const auto& lb : labels) lw = std::max(lw, static_cast<int>(lb.size()));
        lw = std::max(lw, 10);

        outfile->Printf("  [TRAH] iter=%d g = [", it);
        for (int i = 0; i < N; ++i) {
            outfile->Printf(" %10.6f", gh.g[i]);
        }
        outfile->Printf(" ]\n");

        outfile->Printf("  [TRAH] iter=%d H_diag = [", it);
        for (int i = 0; i < N; ++i) {
            outfile->Printf(" %10.6f", gh.H[i * N + i]);
        }
        outfile->Printf(" ]\n");

        outfile->Printf("  [TRAH] iter=%d h_oo_intra:", it);
        for (int k = 0; k < n_fon; ++k) {
            const auto orbs = sa_cassette_.geminal_orbital_span(sa_cassette_.geminals_active_gen(0)[k]);
            int p = orbs[0], q = orbs[1];
            int idx = p * (2 * n_act - p - 1) / 2 + (q - p - 1);
            outfile->Printf(" unit%d=%.6f", k, gh.H[idx * N + idx]);
        }
        outfile->Printf("\n");

        if (n_rot > 1) {
            outfile->Printf("  [TRAH] iter=%d step_diag_only = [", it);
            for (int i = 0; i < n_rot; ++i) {
                double hii = gh.H[i * N + i];
                double s_diag = (std::abs(hii) > 1e-15) ? -gh.g[i] / hii : 0.0;
                outfile->Printf(" %+.6f", s_diag);
            }
            outfile->Printf(" ]\n");
            outfile->Printf("  [TRAH] iter=%d step_actual   = [", it);
            for (int i = 0; i < n_rot; ++i) {
                outfile->Printf(" %+.6f", step_result.step[i]);
            }
            outfile->Printf(" ]\n");
        }

        outfile->Printf("  [TRAH] iter=%d h_of_cross:", it);
        for (const auto& blk : blocks) {
            const std::string chan = reks::studio::fon_channel_name(blk.gen, blk.s);
            for (int k = 0; k < blk.count; ++k) {
                int fon_idx = blk.offset + k;
                double max_cross = 0.0;
                for (int r = 0; r < n_rot; ++r) {
                    double v = std::abs(gh.H[r * N + fon_idx]);
                    if (v > max_cross) max_cross = v;
                }
                outfile->Printf(" %sfon%d_max=%.6f", chan.c_str(), k, max_cross);
            }
        }
        outfile->Printf("\n");

        if (!gh.hoo_evals_raw.empty()) {
            outfile->Printf("  [TRAH] iter=%d H_oo evals:", it);
            for (size_t i = 0; i < gh.hoo_evals_raw.size(); ++i) {
                outfile->Printf(" %.6f", gh.hoo_evals_raw[i]);
            }
            outfile->Printf("\n");
        }

        // Per (sector, generation) block: FON-Hessian eigenvalue spectrum, then the block matrix.
        for (size_t bi = 0; bi < gh.fon_blocks.size(); ++bi) {
            const auto& fblk = gh.fon_blocks[bi];
            const std::string chan = reks::studio::fon_channel_name(fblk.gen, fblk.s);
            if (!gh.fon_hess_evals[bi].empty()) {
                outfile->Printf("  [TRAH] iter=%d H_%sf evals:", it, chan.c_str());
                for (double ev : gh.fon_hess_evals[bi]) outfile->Printf(" %.6f", ev);
                outfile->Printf("\n");
            }
            if (gh.fon_hess_block[bi].empty()) continue;
            const int nf  = fblk.count;
            const int off = fblk.offset;
            const std::vector<double>& hblk = gh.fon_hess_block[bi];
            outfile->Printf("  [TRAH] iter=%d H_%sf: %*s", it, chan.c_str(), lw, "");
            for (int j = 0; j < nf; ++j) {
                outfile->Printf(" %*s", lw, labels[off + j].c_str());
            }
            outfile->Printf("\n");
            for (int i = 0; i < nf; ++i) {
                outfile->Printf("  [TRAH] iter=%d H_%sf: %*s", it, chan.c_str(), lw, labels[off + i].c_str());
                for (int j = 0; j < nf; ++j) {
                    outfile->Printf(" %*.6f", lw, hblk[i * nf + j]);
                }
                outfile->Printf("\n");
            }
        }

        if (N <= reks::report::kTrahHessianReportDim) {
            outfile->Printf("  [TRAH] iter=%d H: %*s", it, lw, "");
            for (int j = 0; j < N; ++j) {
                outfile->Printf(" %*s", lw, labels[j].c_str());
            }
            outfile->Printf("\n");
            for (int i = 0; i < N; ++i) {
                outfile->Printf("  [TRAH] iter=%d H: %*s", it, lw, labels[i].c_str());
                for (int j = 0; j < N; ++j) {
                    outfile->Printf(" %.16e", gh.H[i * N + j]);
                }
                outfile->Printf("\n");
            }
        }

        outfile->Printf("  [TRAH] iter=%d kappa:", it);
        for (int i = 0; i < n_rot; ++i) outfile->Printf(" %s=%+.6f", labels[i].c_str(), step_result.step[i]);
        outfile->Printf("\n");

        for (size_t bi = 0; bi < blocks.size(); ++bi) {
            const auto& blk = blocks[bi];
            if (blk.count == 0) continue;
            outfile->Printf("  [TRAH] iter=%d %s-FON:", it,
                            reks::studio::fon_channel_name(blk.gen, blk.s).c_str());
            for (int k = 0; k < blk.count; ++k) {
                int idx = blk.offset + k;
                outfile->Printf(" %s=%.6f%+.6f->%.6f(delta=%+.6f)",
                                labels[idx].c_str(), fon_pre[bi][k], step_result.step[idx],
                                fon_post[bi][k], fon_post[bi][k] - fon_pre[bi][k]);
            }
            outfile->Printf("\n");
        }
    }

    timer_off("REKS: combined_step");
}

// One-shot setup: reads REKS options, builds the (N,M) catalog/cassette pool and
// run-sector partition, allocates REKS matrices, and configures the FON/DIIS/TRAH solvers.
void REKS::reks_common_init() {
    Fa_ = SharedMatrix(factory_->create_matrix("F"));
    Ca_ = SharedMatrix(factory_->create_matrix("MO coefficients (C)"));
    Da_ = SharedMatrix(factory_->create_matrix("SCF density"));
    epsilon_a_ = SharedVector(factory_->create_vector());
    epsilon_a_->set_name("orbital energies");
    Lagrangian_ = SharedMatrix(factory_->create_matrix("X"));
    Va_ = SharedMatrix(factory_->create_matrix("V"));

    // REKS is restricted: beta aliases alpha for the whole run; no path gives the beta
    // handles their own storage.
    Fb_ = Fa_;
    Cb_ = Ca_;
    Db_ = Da_;
    epsilon_b_ = epsilon_a_;
    Vb_ = Va_;

    G_ = SharedMatrix(factory_->create_matrix("G"));
    J_ = SharedMatrix(factory_->create_matrix("J"));
    K_ = SharedMatrix(factory_->create_matrix("K"));
    wK_ = SharedMatrix(factory_->create_matrix("wK"));

    same_a_b_orbs_ = true;
    same_a_b_dens_ = true;

    // Set before subclass_init() so setup_potential()'s diagnostics honor it.
    const int report_level = options_.get_int("REKS_REPORT_LEVEL");
    if (report_level < reks::report::kMinLevel || report_level > reks::report::kMaxLevel)
        reks::report::input_error(
            "REKS_REPORT_LEVEL must be " + std::to_string(reks::report::kMinLevel) + ".." +
            std::to_string(reks::report::kMaxLevel) + ", got " + std::to_string(report_level),
            false);
    reks::report::set_level(report_level);

    subclass_init();

    name_ = "REKS";


    si_computed_ = false;

    // FON interpolant delta (process-wide global).
    reks::delta_interp = options_.get_double("REKS_FON_INTERP_DELTA");
    if (reks::delta_interp < 0.0)
        reks::report::input_error("REKS_FON_INTERP_DELTA must be >= 0.", false);

    // Per-generation FON floor from REKS_<G>_FON (G = N/M/U/V/W/X/Y/Z for gen 0..7).
    // floor >= 0 pins generation g FONs to [floor, fon_floor_max]; -1 disables.
    constexpr double fon_floor_max = 2.0 - 1e-8;
    for (int gen = 0; gen < reks::studio::kMaxGen; ++gen) {
        char up = static_cast<char>(reks::studio::generation_letter(gen) - 'a' + 'A');
        std::string opt = std::string("REKS_") + up + "_FON";
        double floor = options_.get_double(opt);
        if (floor > fon_floor_max) {
            if (reports(2))
                outfile->Printf("  [REKS] WARNING: %s=%.8f exceeds maximum valid floor "
                                "%.8f; clamped (FON frozen at upper boundary).\n",
                                opt.c_str(), floor, fon_floor_max);
            floor = fon_floor_max;
        }
        reks_fon_lower_[gen] = floor;
        if (floor >= 0.0 && reports(4))
            outfile->Printf("  [REKS] %s lower bound = %.8f (experimental limiter active)\n",
                            opt.c_str(), floor);
    }
    // Micro-Newton FON solver defaults; lower_bound and collect_history are placeholders,
    // replaced per-generation and per-call before each solve.
    fon_micro_cfg_ = reks::MicroSolverConfig();
    fon_micro_cfg_.max_nr_iter     = options_.get_int   ("REKS_FON_MICRO_MAX_NR_ITER");
    fon_micro_cfg_.max_ls_iter     = options_.get_int   ("REKS_FON_MICRO_MAX_LS_ITER");
    fon_micro_cfg_.convergence_tol = options_.get_double("REKS_FON_MICRO_CONV_TOL");
    fon_micro_cfg_.min_eigenvalue  = options_.get_double("REKS_FON_MICRO_MIN_EIGENVALUE");
    fon_micro_cfg_.lower_bound     = options_.get_double("REKS_FON_MICRO_BOUND_MARGIN");
    fon_micro_cfg_.upper_bound     = 2.0 - fon_micro_cfg_.lower_bound;
    fon_micro_cfg_.collect_history = false;
    fon_micro_boundary_skin_ = options_.get_double("REKS_FON_MICRO_BOUNDARY_SKIN");

    if (nirrep_ != 1)
        reks::report::input_error(
            "REKS requires C1 symmetry, but the molecule has " + std::to_string(nirrep_) +
            " irreps. Add 'symmetry c1' to the molecule.", false);

    // Stock SCF features that act on the aufbau density or the single-determinant
    // occupation, which the ensemble Fock build never reads: the SCF iterator adds
    // the PCM/DDX/PE reaction-field potential to external_potentials_ (folded into
    // the Fock by RHF/UHF only) from Da_, and MOM/FRAC reorder or fractionalize the
    // aufbau occupation of Ca_.
    for (const char* opt : {"PCM", "DDX", "PE"})
        if (options_.get_bool(opt))
            reks::report::input_error(
                std::string(opt) + " is not available with REKS: the reaction-field potential "
                "enters no microstate Fock and its energy would read the aufbau density.", false);
    if (options_.get_int("MOM_START") != 0)
        reks::report::input_error(
            "MOM_START is not available with REKS: the ensemble has no single-determinant "
            "occupation to follow.", false);
    if (options_.get_int("FRAC_START") != 0)
        reks::report::input_error(
            "FRAC_START is not available with REKS: fractional occupations are the "
            "ensemble's own FONs.", false);

    lambda_ipr_ = options_.get_double("REKS_DELOC_IPR_PENALTY");
    ipr_method_ = options_.get_str   ("REKS_DELOC_IPR_METHOD");
    if (lambda_ipr_ < 0.0)
        reks::report::input_error("REKS_DELOC_IPR_PENALTY must be >= 0.", false);

    ipr_prev_ = -1.0;
    ipr_prevprev_ = -1.0;
    ipr_guard_streak_ = 0;
    ipr_guard_streak_start_ipr_ = -1.0;
    ipr_guard_disabled_ = false;
    ipr_guard_streak_limit_ = options_.get_int("REKS_DELOC_IPR_GUARD_STREAK_LIMIT");

    // S^{1/2} + AO->atom maps; built unconditionally since PR diagnostics print
    // regardless of lambda_ipr_.
    build_ipr_static_data();
    if (lambda_ipr_ > 0.0 && reports(4)) {
        outfile->Printf("\n  === REKS IPR Penalty ===\n");
        outfile->Printf("  [IPR] init: method=%s lambda=%.3e nso=%d n_atoms=%d\n",
                        ipr_method_.c_str(), lambda_ipr_,
                        static_cast<int>(ao2atom_.size()), n_atoms_ipr_);
    }

    orbital_guard_.set_adaptive(options_.get_bool("LEVEL_SHIFT_ADAPT"));

    if (!options_["REKS"].has_changed()) {
        reks::report::input_error(
            "REKS active space not specified: set the 'reks' option to [N, M].");
    }
    // Active space [N, M]. Spin manifolds are declared through SA_REKS_2SPIN /
    // SI_REKS_2SPIN or the ladder order of nested config blocks; the molecule
    // multiplicity is always canonical (even N -> 1, odd N -> 2).
    if (options_["REKS"].size() == 3) {
        reks::report::input_error(
            "REKS: the spin element was removed; 'reks' is [N, M] (2 elements). "
            "Select spin manifolds with SA_REKS_2SPIN / SI_REKS_2SPIN "
            "(e.g. a triplet-manifold run: sa_reks_2spin [2]).");
    }
    if (options_["REKS"].size() != 2) {
        reks::report::input_error(
            "REKS: the 'reks' option must have exactly 2 elements [N, M], got " +
            std::to_string(options_["REKS"].size()) + ".");
    }
    const int reks_N = static_cast<int>(options_["REKS"][0].to_double());
    const int reks_M = static_cast<int>(options_["REKS"][1].to_double());
    const int expected_mult = (reks_N % 2 == 0) ? 1 : 2;
    if (multiplicity_ != expected_mult) {
        reks::report::input_error(
            "REKS requires the canonical symmetric-Ms reference: N=" + std::to_string(reks_N) +
            " implies molecule multiplicity " + std::to_string(expected_mult) +
            " (even N -> 1, odd N -> 2), but the molecule multiplicity is " +
            std::to_string(multiplicity_) + ". Do not set the multiplicity to 2S+1; keep "
            "the canonical value and pick spin manifolds via SA_REKS_2SPIN / SI_REKS_2SPIN.");
    }
    // Build the SCF reference at symmetric Ms for odd-electron active spaces.
    const bool use_symmetric_proxy = (reks_N % 2 != 0);

    // Optional per-geminal widths, one per 2-electron geminal. Empty = all geminals
    // 2-orbital (standard REKS); the widths also name the blob file.
    reks_geminal_widths_.clear();
    if (options_["REKS_GEMINAL_WIDTHS"].has_changed()) {
        const int nu = options_["REKS_GEMINAL_WIDTHS"].size();
        reks_geminal_widths_.resize(nu);
        for (int i = 0; i < nu; ++i)
            reks_geminal_widths_[i] = static_cast<int>(options_["REKS_GEMINAL_WIDTHS"][i].to_double());
        if (nu != reks_N / 2)
            reks::report::input_error(
                "REKS_GEMINAL_WIDTHS: length must equal N/2 (one width per 2-electron geminal); got " +
                std::to_string(nu) + " for N=" + std::to_string(reks_N) + ".");
        int sum_w = 0;
        for (int w : reks_geminal_widths_) {
            if (w < 2 || w > reks::studio::kMaxGemOrb)
                reks::report::input_error(
                    "REKS_GEMINAL_WIDTHS: each geminal width must be in [2, " +
                    std::to_string(reks::studio::kMaxGemOrb) + "]; got " + std::to_string(w) + ".");
            sum_w += w;
        }
        if (sum_w != reks_M)
            reks::report::input_error(
                "REKS_GEMINAL_WIDTHS: widths must sum to M=" + std::to_string(reks_M) + "; got sum " +
                std::to_string(sum_w) + ".");
    }

    // Form probe: the first non-empty element fixes the nesting depth; every other
    // non-empty element must match it. Returns -1 when all elements are empty lists
    // (or the option itself is an empty list).
    auto probe_form = [&](const char* optname, Data& src, int max_depth) {
        int form = -1, first_i = -1;
        for (int i = 0; i < static_cast<int>(src.size()); ++i) {
            Data& e = src[i];
            if (e.is_array() && e.size() == 0) continue;
            const int d = entry_depth(e);
            if (form < 0) {
                form = d;
                first_i = i;
            } else if (d != form) {
                reks::report::input_error(
                    std::string(optname) + ": mixed nesting depth: element " +
                    std::to_string(first_i) + " has depth " + std::to_string(form) +
                    " but element " + std::to_string(i) + " has depth " +
                    std::to_string(d) + ".");
            }
        }
        if (form > max_depth) {
            reks::report::input_error(
                std::string(optname) + ": element " + std::to_string(first_i) +
                " is nested too deeply (depth " + std::to_string(form) + ", maximum " +
                std::to_string(max_depth) + " for this option).");
        }
        return form;
    };

    // Extras-only run: SA_REKS_CONFIGS and SI_REKS_CONFIGS set with every entry empty
    // and SA_REKS_EXTRA set. No config is read, so the catalog is the empty one and
    // no installed blob is needed.
    auto set_and_empty = [&](const char* name, const char* alias, int max_depth) {
        return alias_changed(options_, name, alias) &&
               probe_form(name, read_alias(options_, name, alias), max_depth) < 0;
    };
    const bool extras_only = set_and_empty("SA_REKS_CONFIGS", "REKS_SA_CONFIGS", 1) &&
                             set_and_empty("SI_REKS_CONFIGS", "REKS_SI_CONFIGS", 2) &&
                             alias_changed(options_, "SA_REKS_EXTRA", "REKS_SA_EXTRA");
    timer_on("REKS: make_catalog");
    if (extras_only) {
        catalog_ = reks::studio::make_empty_catalog(reks_N, reks_M);
    } else {
        if (!reks::studio::variant_supported(reks_N, reks_M, reks_geminal_widths_)) {
            reks::report::input_error(
                "REKS active space [N=" + std::to_string(reks_N) + ", M=" + std::to_string(reks_M) +
                "] is not installed. Installed [N,M] active spaces: " +
                reks::studio::supported_variants_str() + ".");
        }
        // Load the merged (N,M[,widths]) blob bound to the singlet manifold, 2S = 0: the
        // active space holds an even electron count, so that is the lowest sector and the
        // table ascends from it in steps of 2. Binding it by its 2S label rather than by
        // sector ordinal makes a catalog that lacks the manifold fail closed, listing the
        // ones it has. The manifolds the run actually uses are declared later through
        // SA_REKS_2SPIN / SI_REKS_2SPIN and resolved against that same table.
        catalog_ = reks::studio::make_catalog(reks_N, reks_M, 0, reks_geminal_widths_);
    }
    timer_off("REKS: make_catalog");

    // Core = Ncore doubly occupied orbitals holding nelectron - N electrons:
    // require (nelectron - N) even and >= 0, and Ncore + M <= nmo.
    if ((nelectron_ - reks_N) % 2 != 0) {
        reks::report::input_error(
            "REKS active space mismatch: total electrons (" + std::to_string(nelectron_) +
            ") minus active electrons N=" + std::to_string(reks_N) + " = " +
            std::to_string(nelectron_ - reks_N) +
            " is odd, so the closed core cannot be doubly occupied. Check N in 'reks'.");
    }
    Ncore_ = (nelectron_ - reks_N) / 2;
    if (Ncore_ < 0) {
        reks::report::input_error(
            "REKS active space mismatch: active electrons N=" + std::to_string(reks_N) +
            " exceed the molecule's " + std::to_string(nelectron_) +
            " total electrons (implied core orbitals = " + std::to_string(Ncore_) + " < 0).");
    }
    if (Ncore_ + reks_M > nmo_) {
        reks::report::input_error(
            "REKS active space does not fit the basis: core (" + std::to_string(Ncore_) +
            ") + active orbitals M=" + std::to_string(reks_M) + " = " +
            std::to_string(Ncore_ + reks_M) + " exceed the " + std::to_string(nmo_) +
            " molecular orbitals available. Enlarge the basis or shrink the active space.");
    }

    // Catalog view bound to blob sector b: sector-local config indices and names
    // resolve within that manifold's config block.
    auto blob_view = [this](int b) {
        reks::studio::Catalog c = catalog_;
        c.active_sector = b;
        return c;
    };

    const int n_avail = catalog_.n_sectors_available();
    // Available manifolds as "0, 2, 4" for error text.
    auto avail_2s_csv = [&]() {
        std::string avail;
        for (int b = 0; b < n_avail; ++b) {
            if (b) avail += ", ";
            avail += std::to_string(catalog_.sector_entry(b).spin2);
        }
        return avail;
    };
    // Ladder assignment as "block 0 -> 2S=0, ..." for error text.
    auto ladder_map_csv = [&](const char* unit) {
        std::string s;
        for (int b = 0; b < n_avail; ++b) {
            if (b) s += ", ";
            s += std::string(unit) + " " + std::to_string(b) + " -> 2S=" +
                 std::to_string(catalog_.sector_entry(b).spin2);
        }
        return s;
    };

    // Label/ladder resolution trace appended to resolution-failure error text.
    std::string label_trace;
    auto trace_label = [&](const char* unit, int i, int spin2, bool ladder) {
        label_trace += std::string("  ") + unit + " " + std::to_string(i) + " -> 2S=" +
                       std::to_string(spin2) + (ladder ? " (ladder)" : " (explicit)") + "\n";
    };
    auto with_trace = [&](const std::string& msg) {
        return label_trace.empty() ? msg : msg + "\n  Resolved so far:\n" + label_trace;
    };

    // Flat list of 2S labels: >= 0, pairwise distinct; manifold existence is
    // checked at blob resolution.
    auto parse_2spin = [&](const char* optname, Data& src) {
        const int n = static_cast<int>(src.size());
        if (n == 0) {
            reks::report::input_error(std::string(optname) +
                ": set but empty; omit it or list one 2S value per block/group.");
        }
        std::vector<int> labels;
        std::set<int> seen;
        for (int i = 0; i < n; ++i) {
            const int t = static_cast<int>(src[i].to_double());
            if (t < 0) {
                reks::report::input_error(std::string(optname) +
                    ": entries are 2S >= 0; got " + std::to_string(t) + ".");
            }
            if (!seen.insert(t).second) {
                reks::report::input_error(std::string(optname) +
                    ": entries must be pairwise distinct; 2S=" + std::to_string(t) +
                    " is repeated.");
            }
            labels.push_back(t);
        }
        return labels;
    };
    // Blob sector whose manifold is 2S=t, fail-closed with the available listing.
    auto blob_of_2s = [&](const char* optname, int t) {
        for (int b = 0; b < n_avail; ++b)
            if (catalog_.sector_entry(b).spin2 == t) return b;
        reks::report::input_error(with_trace(
            std::string(optname) + ": active space [" + std::to_string(reks_N) + ", " +
            std::to_string(reks_M) + "] has no 2S=" + std::to_string(t) +
            " spin manifold (available 2S: " + avail_2s_csv() + ")."));
    };

    // Parse+validate one SA block's local-index/name list into global K indices.
    auto parse_block_sa = [&](Data& list, int b, const std::string& where) {
        const reks::studio::Catalog cv = blob_view(b);
        const int start = cv.sector_config_start();
        const int count = cv.sector_config_count();
        std::vector<int> Ks = parse_config_indices(list, cv, /*allow_exclude=*/false);
        std::set<int> seen;
        for (int K : Ks) {
            if (K < start || K >= start + count) {
                reks::report::input_error(
                    "SA_REKS_CONFIGS: config index (local) " + std::to_string(K - start) +
                    " is out of range [0, " + std::to_string(count) + ") for " + where + ".");
            }
            if (!seen.insert(K).second) {
                reks::report::input_error(
                    "SA_REKS_CONFIGS: duplicate config (local) " + std::to_string(K - start) +
                    " in " + where + " (each config at most once per block).");
            }
        }
        return Ks;
    };
    // Parse+validate one SI cassette's local-index/name list into global K indices.
    // A cassette is the basis of one SI subspace, so it is a SET: an entry repeated
    // by overlapping bulk tokens or by hand keeps its first position and drops the
    // rest. The SA pool stays a weighted list, where a repeat is an error.
    auto parse_cassette_si = [&](Data& list, int b, const std::string& where) {
        const reks::studio::Catalog cv = blob_view(b);
        const int start = cv.sector_config_start();
        const int count = cv.sector_config_count();
        const std::vector<int> parsed = parse_config_indices(list, cv, /*allow_exclude=*/true);
        std::set<int> seen;
        std::vector<int> Ks;
        Ks.reserve(parsed.size());
        for (int K : parsed) {
            if (K < start || K >= start + count) {
                reks::report::input_error(
                    "SI_REKS_CONFIGS: config index (local) " + std::to_string(K - start) +
                    " is out of range [0, " + std::to_string(count) + ") for " + where + ".");
            }
            if (seen.insert(K).second) Ks.push_back(K);
        }
        return Ks;
    };

    // Typed SA blocks bound to blob sectors, in typed order. A ladder-mode empty
    // block skips its rung; an explicitly labeled block declares its manifold even
    // when empty.
    struct SaBlockBind {
        int blob;
        std::vector<int> Ks;
    };
    std::vector<SaBlockBind> sa_blocks;
    bool sa_default_deferred = false;  // default pool lands on run sector 0 (resolved below)

    const bool have_sa       = alias_changed(options_, "SA_REKS_CONFIGS", "REKS_SA_CONFIGS");
    const bool have_sa_2spin = alias_changed(options_, "SA_REKS_2SPIN", "REKS_SA_2SPIN");
    std::vector<int> sa_labels;
    if (have_sa_2spin)
        sa_labels = parse_2spin("SA_REKS_2SPIN",
                                read_alias(options_, "SA_REKS_2SPIN", "REKS_SA_2SPIN"));

    if (have_sa) {
        Data& src = read_alias(options_, "SA_REKS_CONFIGS", "REKS_SA_CONFIGS");
        const int form = probe_form("SA_REKS_CONFIGS", src, 1);
        const bool flat = (form == 0);  // flat list of scalars/names = one block
        const int n_blocks = flat ? 1 : static_cast<int>(src.size());
        if (have_sa_2spin) {
            if (static_cast<int>(sa_labels.size()) != n_blocks) {
                std::string msg =
                    "SA_REKS_2SPIN: " + std::to_string(sa_labels.size()) + " label(s) for " +
                    std::to_string(n_blocks) + " typed SA block(s) in SA_REKS_CONFIGS; "
                    "lengths must match.";
                if (n_blocks == 0)
                    msg += " To request the default pool of manifold x, OMIT sa_reks_configs "
                           "and set sa_reks_2spin [x].";
                reks::report::input_error(msg);
            }
            for (int i = 0; i < n_blocks; ++i) {
                const int b = blob_of_2s("SA_REKS_2SPIN", sa_labels[i]);
                trace_label("SA block", i, sa_labels[i], false);
                Data& blk = flat ? src : src[i];
                sa_blocks.push_back({b, parse_block_sa(
                    blk, b, "SA block " + std::to_string(i) + " (2S=" +
                    std::to_string(sa_labels[i]) + ")")});
            }
        } else {
            if (n_blocks > n_avail) {
                reks::report::input_error(
                    "SA_REKS_CONFIGS: active space [" + std::to_string(reks_N) + ", " +
                    std::to_string(reks_M) + "] has " + std::to_string(n_avail) +
                    " spin manifolds, got " + std::to_string(n_blocks) + " SA blocks. "
                    "Ladder mode maps block i to the i-th available manifold (" +
                    ladder_map_csv("block") + "); use SA_REKS_2SPIN for explicit labels.");
            }
            for (int i = 0; i < n_blocks; ++i) {
                Data& blk = flat ? src : src[i];
                if (static_cast<int>(blk.size()) == 0) continue;  // ladder []: skip rung
                const int spin2 = catalog_.sector_entry(i).spin2;
                trace_label("SA block", i, spin2, true);
                sa_blocks.push_back({i, parse_block_sa(
                    blk, i, "SA block " + std::to_string(i) + " (2S=" +
                    std::to_string(spin2) + ")")});
            }
        }
    } else if (have_sa_2spin) {
        if (sa_labels.size() != 1) {
            reks::report::input_error(
                "SA_REKS_2SPIN: " + std::to_string(sa_labels.size()) + " labels but "
                "SA_REKS_CONFIGS is absent (one synthesized default block); a single "
                "label [x] puts the default SA pool on manifold x.");
        }
        const int b = blob_of_2s("SA_REKS_2SPIN", sa_labels[0]);
        trace_label("SA block", 0, sa_labels[0], false);
        const reks::studio::Catalog cv = blob_view(b);
        const int* sa_def = cv.sector_sa_default(cv.base, cv.active_sector);
        SaBlockBind bind{b, {}};
        for (int i = 0; i < cv.sector_n_sa_default(); ++i) bind.Ks.push_back(sa_def[i]);
        sa_blocks.push_back(std::move(bind));
    } else {
        sa_default_deferred = true;
    }

    // SI groups bound to blob sectors. 2-level = one implicit group of cassettes;
    // 3-level = one group per outer entry. An explicitly labeled empty group
    // declares its manifold; ladder mode declares only via content.
    struct SiGroupBind {
        int blob;
        std::vector<std::vector<int>> cassettes;
    };
    std::vector<SiGroupBind> si_groups;
    bool si_default_deferred = false;  // default cassette on run sector 0 (resolved below)
    Data* si_implicit_src = nullptr;   // 2-level form; the group's sector is run sector 0

    const bool have_si       = alias_changed(options_, "SI_REKS_CONFIGS", "REKS_SI_CONFIGS");
    const bool have_si_2spin = alias_changed(options_, "SI_REKS_2SPIN", "REKS_SI_2SPIN");
    std::vector<int> si_labels;
    if (have_si_2spin)
        si_labels = parse_2spin("SI_REKS_2SPIN",
                                read_alias(options_, "SI_REKS_2SPIN", "REKS_SI_2SPIN"));

    // Per-cassette count of stored SI states; entry i governs the cassette printed
    // as K=i. Validated once the final cassette list is known.
    const bool have_si_store =
        alias_changed(options_, "SI_REKS_STORE_STATES", "REKS_SI_STORE_STATES");
    std::vector<int> si_store;
    if (have_si_store) {
        Data& src = read_alias(options_, "SI_REKS_STORE_STATES", "REKS_SI_STORE_STATES");
        const int n_entries = static_cast<int>(src.size());
        si_store.reserve(n_entries);
        for (int i = 0; i < n_entries; ++i)
            si_store.push_back(static_cast<int>(src[i].to_double()));
    }

    // One 3-level group entry -> its non-empty cassettes.
    auto parse_si_group = [&](Data& grp, int b, int gi, int spin2) {
        std::vector<std::vector<int>> cassettes;
        for (int j = 0; j < static_cast<int>(grp.size()); ++j) {
            Data& cass = grp[j];
            if (!cass.is_array()) {
                reks::report::input_error(
                    "SI_REKS_CONFIGS: in the 3-level form, group " + std::to_string(gi) +
                    "'s entry must be a list of SI cassettes ([[...], ...]); each cassette "
                    "is itself a list of config indices or names.");
            }
            std::vector<int> Ks = parse_cassette_si(
                cass, b, "SI group " + std::to_string(gi) + " (2S=" +
                std::to_string(spin2) + ")");
            if (Ks.empty()) continue;
            cassettes.push_back(std::move(Ks));
        }
        return cassettes;
    };

    if (have_si) {
        Data& src = read_alias(options_, "SI_REKS_CONFIGS", "REKS_SI_CONFIGS");
        const int form = probe_form("SI_REKS_CONFIGS", src, 2);
        const int n_elems = static_cast<int>(src.size());
        if (form == 0) {
            reks::report::input_error(
                "SI_REKS_CONFIGS: scalar elements are not a cassette form; use a list of "
                "cassettes [[...], ...] (2-level) or cassette groups [[[...]], ...] "
                "(3-level).");
        }
        if (static_cast<int>(si_labels.size()) > 1 && form == 1) {
            reks::report::input_error(
                "SI_REKS_2SPIN has " + std::to_string(si_labels.size()) + " labels (one per "
                "SI group), which requires the 3-level SI_REKS_CONFIGS form [[[...]], ...] "
                "(one group of cassettes per label); got a 2-level list of cassettes.");
        }
        if (have_si_2spin) {
            if (form == 1) {
                // 2-level with one label: the implicit group lands on that manifold.
                const int b = blob_of_2s("SI_REKS_2SPIN", si_labels[0]);
                trace_label("SI group", 0, si_labels[0], false);
                SiGroupBind g{b, {}};
                for (int j = 0; j < n_elems; ++j) {
                    std::vector<int> Ks = parse_cassette_si(
                        src[j], b, "SI group 0 (2S=" + std::to_string(si_labels[0]) + ")");
                    if (Ks.empty()) continue;
                    g.cassettes.push_back(std::move(Ks));
                }
                si_groups.push_back(std::move(g));
            } else {
                // 3-level (or all-empty): one group per outer entry, one label per group.
                if (static_cast<int>(si_labels.size()) != n_elems) {
                    std::string msg =
                        "SI_REKS_2SPIN: " + std::to_string(si_labels.size()) +
                        " label(s) for " + std::to_string(n_elems) + " SI group(s) in "
                        "SI_REKS_CONFIGS; lengths must match.";
                    if (n_elems == 0)
                        msg += " To request the default SI cassette of manifold x, OMIT "
                               "si_reks_configs and set si_reks_2spin [x].";
                    reks::report::input_error(msg);
                }
                for (int i = 0; i < n_elems; ++i) {
                    const int b = blob_of_2s("SI_REKS_2SPIN", si_labels[i]);
                    trace_label("SI group", i, si_labels[i], false);
                    si_groups.push_back({b, parse_si_group(src[i], b, i, si_labels[i])});
                }
            }
        } else {
            if (form < 0) {
                // Present but all-empty: explicitly no SI anywhere; no default.
            } else if (form == 1) {
                si_implicit_src = &src;  // sector known once the run set is built
            } else {
                if (n_elems > n_avail) {
                    reks::report::input_error(
                        "SI_REKS_CONFIGS: active space [" + std::to_string(reks_N) + ", " +
                        std::to_string(reks_M) + "] has " + std::to_string(n_avail) +
                        " spin manifolds, got " + std::to_string(n_elems) + " SI groups. "
                        "Ladder mode maps group i to the i-th available manifold (" +
                        ladder_map_csv("group") + "); use SI_REKS_2SPIN for explicit labels.");
                }
                for (int i = 0; i < n_elems; ++i) {
                    Data& grp = src[i];
                    if (static_cast<int>(grp.size()) == 0) continue;  // ladder []: skip rung
                    const int spin2 = catalog_.sector_entry(i).spin2;
                    trace_label("SI group", i, spin2, true);
                    SiGroupBind g{i, parse_si_group(grp, i, i, spin2)};
                    if (g.cassettes.empty()) continue;  // content-free: declares nothing
                    si_groups.push_back(std::move(g));
                }
            }
        }
    } else if (have_si_2spin) {
        if (si_labels.size() != 1) {
            reks::report::input_error(
                "SI_REKS_2SPIN: " + std::to_string(si_labels.size()) + " labels but "
                "SI_REKS_CONFIGS is absent (one default cassette); a single label [x] "
                "puts the default SI cassette on manifold x.");
        }
        const int b = blob_of_2s("SI_REKS_2SPIN", si_labels[0]);
        trace_label("SI group", 0, si_labels[0], false);
        SiGroupBind g{b, {}};
        for (auto& sl : reks::studio::default_si_indices(blob_view(b))) {
            if (sl.empty()) continue;
            g.cassettes.push_back(std::move(sl));
        }
        si_groups.push_back(std::move(g));
    } else {
        si_default_deferred = true;
    }

    // RUN SET: manifolds declared by SA blocks and SI groups; empty -> the lowest
    // available manifold. Run ordinals ascend in 2S (std::set iterates ascending,
    // and the blob sector table is ascending in 2S).
    std::set<int> run_blobs;
    for (const auto& blk : sa_blocks) run_blobs.insert(blk.blob);
    for (const auto& g : si_groups) run_blobs.insert(g.blob);
    if (run_blobs.empty()) run_blobs.insert(0);

    std::vector<int> declared_2S;  // run sector s -> 2S of its manifold
    const int n_run_sectors = static_cast<int>(run_blobs.size());
    run_to_blob_.assign(n_run_sectors, -1);
    blob_to_run_sector_.assign(n_avail, -1);
    {
        int s = 0;
        for (int b : run_blobs) {
            run_to_blob_[s] = b;
            blob_to_run_sector_[b] = s;
            declared_2S.push_back(catalog_.sector_entry(b).spin2);
            ++s;
        }
    }
    catalog_.active_sector = run_to_blob_[0];

    // Deferred defaults land on run sector 0 (the run's lowest manifold).
    if (sa_default_deferred) {
        const reks::studio::Catalog cv = catalog_sector_view(0);
        const int* sa_def = cv.sector_sa_default(cv.base, cv.active_sector);
        SaBlockBind bind{run_to_blob_[0], {}};
        for (int i = 0; i < cv.sector_n_sa_default(); ++i) bind.Ks.push_back(sa_def[i]);
        sa_blocks.push_back(std::move(bind));
    }
    if (si_implicit_src) {
        const int b = run_to_blob_[0];
        SiGroupBind g{b, {}};
        Data& src = *si_implicit_src;
        for (int j = 0; j < static_cast<int>(src.size()); ++j) {
            std::vector<int> Ks = parse_cassette_si(
                src[j], b, "SI group 0 (2S=" + std::to_string(declared_2S[0]) + ")");
            if (Ks.empty()) continue;
            g.cassettes.push_back(std::move(Ks));
        }
        if (!g.cassettes.empty()) si_groups.push_back(std::move(g));
    }
    if (si_default_deferred) {
        SiGroupBind g{run_to_blob_[0], {}};
        for (auto& sl : reks::studio::default_si_indices(catalog_sector_view(0))) {
            if (sl.empty()) continue;
            g.cassettes.push_back(std::move(sl));
        }
        si_groups.push_back(std::move(g));
    }

    // SA pool in canonical order: blocks sorted by ascending manifold, config order
    // preserved within each block. weight_perm maps each canonical config position
    // to its typed position so explicit SA_REKS_WEIGHTS (given as typed) follow.
    std::vector<int> sa_Ks;
    std::vector<int> sa_sector_counts(n_run_sectors, 0);
    std::vector<int> weight_perm;
    {
        const int nb = static_cast<int>(sa_blocks.size());
        std::vector<int> typed_off(nb, 0);
        for (int j = 1; j < nb; ++j)
            typed_off[j] = typed_off[j - 1] + static_cast<int>(sa_blocks[j - 1].Ks.size());
        std::vector<int> order(nb);
        for (int j = 0; j < nb; ++j) order[j] = j;
        std::sort(order.begin(), order.end(),
                  [&](int a, int b) { return sa_blocks[a].blob < sa_blocks[b].blob; });
        for (int j : order) {
            const auto& blk = sa_blocks[j];
            sa_sector_counts[blob_to_run_sector_[blk.blob]] = static_cast<int>(blk.Ks.size());
            for (int k = 0; k < static_cast<int>(blk.Ks.size()); ++k) {
                sa_Ks.push_back(blk.Ks[k]);
                weight_perm.push_back(typed_off[j] + k);
            }
        }
    }

    // SA extra determinants: runtime Slater determinants added to the SA ensemble
    // (orbital optimization only; absent from SI). One microstate each, occupation
    // vector [alpha(M) | beta(M)].
    const int n_active_orb = catalog_.data->n_active_orbitals;
    const int n_active_elec = catalog_.data->n_electrons;
    std::vector<reks::studio::Microstate> extra_microstates;
    if (alias_changed(options_, "SA_REKS_EXTRA", "REKS_SA_EXTRA")) {
        Data& src = read_alias(options_, "SA_REKS_EXTRA", "REKS_SA_EXTRA");
        const int n = static_cast<int>(src.size());
        extra_microstates.reserve(n);
        for (int i = 0; i < n; ++i) {
            Data& occ = src[i];
            if (static_cast<int>(occ.size()) != 2 * n_active_orb) {
                reks::report::input_error(
                    "SA_REKS_EXTRA[" + std::to_string(i) + "]: expected " +
                    std::to_string(2 * n_active_orb) +
                    " occupation entries [alpha(M)|beta(M)] for the M=" +
                    std::to_string(n_active_orb) + " active orbitals, got " +
                    std::to_string(occ.size()) + ".");
            }
            reks::studio::Microstate m{};
            int n_e = 0;
            for (int j = 0; j < 2 * n_active_orb; ++j) {
                const int v = static_cast<int>(occ[j].to_double());
                if (v != 0 && v != 1) {
                    reks::report::input_error(
                        "SA_REKS_EXTRA[" + std::to_string(i) + "][" + std::to_string(j) +
                        "] = " + std::to_string(v) + ": occupations must be 0 or 1.");
                }
                if (j < n_active_orb) m.alpha[j] = static_cast<int8_t>(v);
                else                  m.beta[j - n_active_orb] = static_cast<int8_t>(v);
                n_e += v;
            }
            if (n_e != n_active_elec) {
                reks::report::input_error(
                    "SA_REKS_EXTRA[" + std::to_string(i) + "]: microstate has " +
                    std::to_string(n_e) + " electrons but the active space holds N=" +
                    std::to_string(n_active_elec) + ".");
            }
            extra_microstates.push_back(m);
        }
    }
    const int n_extra = static_cast<int>(extra_microstates.size());

    // SA weights over the full pool: config weights first, then extra-determinant
    // weights. Length = n_configs_selected + n_extra; non-negative, sum to 1.
    const int n_pool = static_cast<int>(sa_Ks.size()) + n_extra;
    if (n_pool == 0) {
        reks::report::input_error(
            "The REKS SA ensemble is empty: SA_REKS_CONFIGS selected no configurations "
            "and SA_REKS_EXTRA supplied no microstates. The SA ensemble needs at least one.");
    }
    std::vector<double> sa_weights;
    std::vector<double> extra_weights;
    if (alias_changed(options_, "SA_REKS_WEIGHTS", "REKS_SA_WEIGHTS")) {
        Data& src = read_alias(options_, "SA_REKS_WEIGHTS", "REKS_SA_WEIGHTS");
        if (static_cast<int>(src.size()) != n_pool) {
            reks::report::input_error(
                "SA_REKS_WEIGHTS: expected " + std::to_string(n_pool) +
                " weights (SA_REKS_CONFIGS=" + std::to_string(sa_Ks.size()) +
                " + SA_REKS_EXTRA=" + std::to_string(n_extra) +
                "), got " + std::to_string(src.size()) + ".");
        }
        std::vector<double> all;
        all.reserve(n_pool);
        for (int i = 0; i < n_pool; ++i) all.push_back(src[i].to_double());
        double sum = 0.0;
        for (int i = 0; i < n_pool; ++i) {
            if (all[i] < 0.0) {
                reks::report::input_error(
                    "SA_REKS_WEIGHTS[" + std::to_string(i) +
                    "] = " + std::to_string(all[i]) + ": weights must be non-negative.");
            }
            sum += all[i];
        }
        if (std::abs(sum - 1.0) > 1.0e-8) {
            reks::report::input_error(
                "SA_REKS_WEIGHTS: weights sum to " + std::to_string(sum) +
                ", which differs from 1.0 by more than 1e-8.");
        }
        // Config weights arrive in typed block order; place each at its canonical
        // position. Extras stay at the tail.
        sa_weights.resize(sa_Ks.size());
        for (size_t i = 0; i < sa_Ks.size(); ++i) sa_weights[i] = all[weight_perm[i]];
        extra_weights.assign(all.begin() + sa_Ks.size(), all.end());
    } else {
        std::vector<double> all = reks::studio::uniform_weights(n_pool);
        sa_weights.assign(all.begin(), all.begin() + sa_Ks.size());
        extra_weights.assign(all.begin() + sa_Ks.size(), all.end());
    }

    // Zero-weight members leave the SA pool: they do not enter the SA-REKS
    // ensemble, so their FON is not SA-optimized. A config that is also an SI
    // member has its SI-only geminals relaxed post-SCF; an extra determinant
    // has no SI role and is dropped.
    {
        // sa_Ks is sector-contiguous: run sector s owns the next sa_sector_counts[s] entries.
        std::vector<int> kept_Ks;
        std::vector<double> kept_w;
        std::vector<int> kept_counts(n_run_sectors, 0);
        size_t i = 0;
        for (int s = 0; s < n_run_sectors; ++s) {
            for (int k = 0; k < sa_sector_counts[s]; ++k, ++i) {
                if (sa_weights[i] != 0.0) {
                    kept_Ks.push_back(sa_Ks[i]);
                    kept_w.push_back(sa_weights[i]);
                    ++kept_counts[s];
                    continue;
                }
                if (!reports(2)) continue;
                const int K = sa_Ks[i];
                outfile->Printf("  REKS: SA config K=%d (%s, 2S=%d) excluded from the SA pool: "
                                "zero weight.\n", K,
                                reks::report::si_config_name(catalog_, K).c_str(), declared_2S[s]);
            }
        }
        sa_sector_counts = std::move(kept_counts);
        sa_Ks = std::move(kept_Ks);
        sa_weights = std::move(kept_w);

        std::vector<reks::studio::Microstate> kept_m;
        std::vector<double> kept_ew;
        for (size_t e = 0; e < extra_microstates.size(); ++e) {
            if (extra_weights[e] != 0.0) {
                kept_m.push_back(extra_microstates[e]);
                kept_ew.push_back(extra_weights[e]);
                continue;
            }
            if (reports(2))
                outfile->Printf("  REKS: SA_REKS_EXTRA[%zu] excluded from the SA pool: zero weight "
                                "(extra microstates are not SI members).\n", e);
        }
        extra_microstates = std::move(kept_m);
        extra_weights = std::move(kept_ew);
    }
    const int n_extra_sa = static_cast<int>(extra_microstates.size());

    // SI cassettes in canonical group order (ascending manifold), cassette order
    // preserved within each group. si_lists[i] holds cassette i's global-K configs;
    // si_sectors[i] its run sector for FON dispatch; si_print_order_ lists the canonical
    // indices in typed group order.
    std::vector<std::vector<int>> si_lists;
    std::vector<int>              si_sectors;
    {
        const int ng = static_cast<int>(si_groups.size());
        std::vector<int> typed_first(ng, 0);
        for (int j = 1; j < ng; ++j)
            typed_first[j] = typed_first[j - 1] + static_cast<int>(si_groups[j - 1].cassettes.size());
        std::vector<int> order(ng);
        for (int j = 0; j < ng; ++j) order[j] = j;
        std::stable_sort(order.begin(), order.end(),
                         [&](int a, int b) { return si_groups[a].blob < si_groups[b].blob; });
        for (int j : order) {
            const int s = blob_to_run_sector_[si_groups[j].blob];
            for (auto& Ks : si_groups[j].cassettes) {
                si_lists.push_back(std::move(Ks));
                si_sectors.push_back(s);
            }
        }
        si_print_order_.assign(si_lists.size(), 0);
        int canonical = 0;
        for (int j : order)
            for (size_t m = 0; m < si_groups[j].cassettes.size(); ++m)
                si_print_order_[typed_first[j] + m] = canonical++;
    }

    si_print_states_ = options_.get_int("SI_REKS_PRINT_STATES");
    if (si_print_states_ < -1)
        reks::report::input_error("SI_REKS_PRINT_STATES: " + std::to_string(si_print_states_) +
                                  "; give the number of states to print, 0 = none, -1 = all.",
                                  false);
    si_analysis_ = reks::analysis::parse(options_);

    // One store count per SI cassette, each within its cassette's dimension.
    if (have_si_store) {
        if (si_store.empty()) {
            reks::report::input_error(
                "SI_REKS_STORE_STATES: set but empty; omit it or list one value per SI cassette.");
        }
        if (si_lists.empty()) {
            reks::report::input_error(
                "SI_REKS_STORE_STATES: set but the run has no SI cassettes.");
        }
        if (si_store.size() != si_lists.size()) {
            reks::report::input_error(
                "SI_REKS_STORE_STATES: " + std::to_string(si_store.size()) + " value(s) for " +
                std::to_string(si_lists.size()) +
                " SI cassette(s); list exactly one per cassette.");
        }
        for (size_t i = 0; i < si_store.size(); ++i) {
            if (si_store[i] < -1) {
                reks::report::input_error(
                    "SI_REKS_STORE_STATES: entry " + std::to_string(i) + " is " +
                    std::to_string(si_store[i]) + "; each value is a state count, 0 = none, "
                    "-1 = all.");
            }
            const int dim = static_cast<int>(si_lists[i].size());
            if (si_store[i] > dim) {
                reks::report::input_error(
                    "SI_REKS_STORE_STATES: entry " + std::to_string(i) + " is " +
                    std::to_string(si_store[i]) + " but SI cassette " + std::to_string(i) +
                    " has dimension " + std::to_string(dim) + ".");
            }
        }
    }

    // Symmetric-Ms proxy: the reference occupation would silently ignore user DOCC/SOCC.
    if ((input_docc_ || input_socc_) && use_symmetric_proxy) {
        reks::report::input_error(
            "DOCC/SOCC cannot be combined with a symmetric-Ms REKS reference: "
            "occupations are fixed by the symmetric proxy. Remove DOCC/SOCC.");
    }
    if (use_symmetric_proxy) find_occupation();

    use_trah_ = options_.get_bool("REKS_USE_TRAH");
    if (use_trah_) {
        trah_state_ = reks::TRAHState();
        trah_state_.trust_radius = 0.1;
    }

    use_gvb_diis_ = options_.get_bool("REKS_GVB_DIIS");

    // Plain solver: no accelerator, plain F_reks diag + FON Newton.
    use_plain_ = !use_trah_ && !use_gvb_diis_;
    if (use_plain_ && reports(2)) {
        outfile->Printf("  REKS: plain solver (no GVB-DIIS/TRAH).\n");
    }
    if (use_gvb_diis_) {
        if (use_trah_) {
            if (reports(4))
                outfile->Printf("  GVB-DIIS hybrid: TRAH warmup, switching to GVB-DIIS at iteration %d.\n",
                                options_.get_int("REKS_GVB_DIIS_START"));
        } else {
            if (reports(4))
                outfile->Printf("  GVB-DIIS: pure mode (no TRAH warmup).\n");
        }
        reks::DiisConfig dcfg;
        dcfg.max_vectors       = options_.get_int("DIIS_MAX_VECS");
        dcfg.level_shift       = options_.get_double("REKS_GVB_LEVEL_SHIFT");
        dcfg.cond_angle_filter = options_.get_bool("REKS_DIIS_COND_ANGLE_FILTER");
        dcfg.angle_tol         = options_.get_double("REKS_DIIS_COND_ANGLE_TOL");
        dcfg.stale_delta       = options_.get_double("REKS_DIIS_COND_STALE_DELTA");
        dcfg.kappa_bypass      = options_.get_double("REKS_DIIS_COND_KAPPA_BYPASS");
        dcfg.svd_rcond         = options_.get_double("REKS_DIIS_COND_SVD_RCOND");
        dcfg.coeff_norm_max    = options_.get_double("REKS_DIIS_COND_COEFF_NORM_MAX");
        dcfg.cond_tikhonov     = options_.get_bool("REKS_DIIS_COND_TIKHONOV");
        dcfg.tikhonov_scale    = options_.get_double("REKS_DIIS_COND_TIKHONOV_SCALE");
        dcfg.mon_verdict       = options_.get_bool("REKS_GVB_ROBUST_VERDICT");
        dcfg.verdict_rho       = options_.get_double("REKS_DIIS_MON_VERDICT_RHO");
        dcfg.verdict_rewind_streak = options_.get_int("REKS_DIIS_MON_VERDICT_STREAK");
        dcfg.mon_suppress_window = options_.get_int("REKS_DIIS_MON_SUPPRESS_WINDOW");
        dcfg.mon_nonmonotone_m = options_.get_int("REKS_DIIS_MON_NONMONOTONE_M");
        dcfg.guard_latch_grace = options_.get_int("REKS_DIIS_GUARD_LATCH_GRACE");
        dcfg.guard_band_B      = options_.get_double("REKS_DIIS_GUARD_BAND_B");
        dcfg.guard_landing_rtol = options_.get_double("REKS_DIIS_GUARD_LANDING_RTOL");
        dcfg.mon_progress_eps  = options_.get_double("REKS_DIIS_MON_PROGRESS_EPS");
        dcfg.fon_branch_tol    = options_.get_double("REKS_DIIS_FON_BRANCH_TOL");
        dcfg.restart_budget    = options_.get_int("REKS_DIIS_RESTART_BUDGET");
        dcfg.mon_cycle         = options_.get_bool("REKS_DIIS_MON_CYCLE");
        dcfg.cycle_window      = options_.get_int("REKS_DIIS_MON_CYCLE_WINDOW");
        dcfg.cycle_cap_streak  = options_.get_int("REKS_DIIS_MON_CYCLE_CAP_STREAK");
        dcfg.orb_base_map_damp = options_.get_double("REKS_DIIS_ORB_BASE_MAP_DAMP");
        gvb_diis_ = reks::GVBDIISEngine(dcfg);
        gvb_diis_.reset();
        gvb_diis_start_ = options_.get_int("REKS_GVB_DIIS_START");
        diis_orb_base_map_damp_ = dcfg.orb_base_map_damp;
        diis_controller_.configure(dcfg);
        diis_controller_.bind(&cfm_adapter_, &orb_adapter_);
        gvb_d_conv_ = options_.get_double("D_CONVERGENCE");
        gvb_e_conv_ = options_.get_double("E_CONVERGENCE");
        gvb_scf_maxiter_ = options_.get_int("MAXITER");
        gvb_gate_streak_req_ = options_.get_int("REKS_GVB_GATE_STREAK");
        // The adjudication band is the quadratic-model energy of one Newton step at
        // curvature guard_band_B, the guard's own threshold.
        outcome_guard_.configure(options_.get_double("E_CONVERGENCE"), dcfg.fon_branch_tol,
                                 dcfg.guard_band_B, dcfg.guard_latch_grace, dcfg.restart_budget,
                                 dcfg.mon_progress_eps, dcfg.guard_landing_rtol,
                                 dcfg.mon_nonmonotone_m);

        // ORBITAL (default; Ionova, I. V.; Carter, E. A. J. Chem. Phys. 1995, 102, 1251;
        // Sethio, D. et al. J. Phys. Chem. A 2024, 128, 2472) vs CFM (Muller, R. P. et al.
        // J. Chem. Phys. 1994, 100, 1226).
        std::string diis_form = options_.get_str("REKS_DIIS_FORMULATION");
        diis_formulation_ = (diis_form == "ORBITAL") ? DIISFormulation::ORBITAL
                                                     : DIISFormulation::CFM;
        orbital_runtime_active_ = false;
        orbital_cap_fired_this_iter_ = false;
        if (diis_formulation_ == DIISFormulation::ORBITAL) {
            if (reports(4)) {
                outfile->Printf("  GVB-DIIS formulation: ORBITAL (Ionova & Carter 1995; Sethio et al. 2024) "
                                "with limit-cycle re-anchored restart\n");
            }
            orbital_diis_ = reks::OrbitalDIISEngine(dcfg);
            orbital_diis_.reset();
            orbital_diis_cum_kappa_.clear();
            Ca_ref_.reset();
        }
    }

    active_mo_indices_.resize(catalog_.data->n_active_orbitals);
    for (int i = 0; i < catalog_.data->n_active_orbitals; ++i)
        active_mo_indices_[i] = Ncore_ + i;

    reks::studio::allocate_reel(reel_, catalog_, nsopi_, nso_, n_extra_sa);

    si_cassettes_.clear();

    // SA cassette: the SCF ensemble pool with the sector-less extras at the tail.
    // Source vectors are not read again, so move them in.
    sa_cassette_ = reks::studio::make_cassette(
        catalog_, std::move(sa_Ks), std::move(sa_weights),
        reks::studio::CassetteRole::SA,
        std::move(extra_microstates), std::move(extra_weights));

    // Multi-sector: install the host's declared-sector partition. positions[s] are
    // the contiguous positions into K_indices of sector s's config block (in the
    // sector-block-first concatenation order); an SA-empty sector has an empty list.
    // Single-sector keeps make_cassette's construction default (bit-identical).
    if (n_run_sectors > 1) {
        std::vector<std::vector<int>> positions(n_run_sectors);
        std::vector<int> ngen(n_run_sectors);
        int off = 0;
        for (int s = 0; s < n_run_sectors; ++s) {
            positions[s].reserve(sa_sector_counts[s]);
            for (int i = 0; i < sa_sector_counts[s]; ++i) positions[s].push_back(off + i);
            off += sa_sector_counts[s];
            ngen[s] = catalog_.sector_entry(run_to_blob_[s]).n_generations;
        }
        sa_cassette_.install_sector_partition(std::move(positions), ngen);
    }

    // One FON snapshot per run sector; each entry's populated layers span its
    // sector's generations (shared n_geminals). Reset here, including SA-empty
    // sectors, to the equal-occupancy point of each geminal: its two electrons
    // spread over its width orbitals, n[j] = 2/w. Width 2 gives closed-shell (1,1).
    const int n_gem = catalog_.data->n_geminals;
    reel_.fon_state.assign(n_run_sectors, reks::studio::FONSnapshot{});
    for (int s = 0; s < n_run_sectors; ++s) {
        const int ngen_s = catalog_.sector_entry(run_to_blob_[s]).n_generations;
        for (int gen = 0; gen < ngen_s; ++gen) {
            auto& layer = reel_.fon_state[s].layers[gen];
            layer.assign(n_gem, reks::studio::GeminalFON{});
            for (int g = 0; g < n_gem; ++g) {
                const int w = sa_cassette_.geminal_width(g);
                for (int j = 0; j < w; ++j) layer[g].n[j] = 2.0 / w;
            }
        }
    }

    build_fon_blocks();

    // Per-config geminal weight dependencies (ConfigDep) and the unioned active
    // geminal set per FON generation.
    if (reports(4)) {
        auto print_geminal_set = [&](const std::vector<int>& gset) {
            outfile->Printf("{");
            for (size_t i = 0; i < gset.size(); ++i) {
                const int g = gset[i];
                outfile->Printf("g%d(%c,%c)%s", g, 'a' + sa_cassette_.geminal_orbital(g, 0),
                                'a' + sa_cassette_.geminal_orbital(g, 1), i + 1 < gset.size() ? ", " : "");
            }
            outfile->Printf("}");
        };
        outfile->Printf("  [POOL] SA pool: %zu configs -> FON dependency union\n",
                        sa_cassette_.K_indices.size());
        for (int K : sa_cassette_.K_indices) {
            const auto& d = sa_cassette_.config_dep(K);
            const char* nm = sa_cassette_.config_label(K);
            outfile->Printf("  [POOL]   K=%-2d %-12s reads", K, nm ? nm : "?");
            for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen) {
                const auto& reads = d.geminal_reads[gen];
                outfile->Printf(" %s={", reks::studio::fon_channel_name(gen, sa_sector()).c_str());
                for (size_t j = 0; j < reads.size(); ++j)
                    outfile->Printf("%d%s", reads[j], j + 1 < reads.size() ? "," : "");
                outfile->Printf("}");
            }
            outfile->Printf("\n");
        }
        for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen) {
            const auto& act = sa_cassette_.geminals_active_gen(gen);
            outfile->Printf("  [POOL]   => %s-FON (%zu) active = ",
                            reks::studio::fon_channel_name(gen, sa_sector()).c_str(), act.size());
            print_geminal_set(act);
            outfile->Printf("\n");
        }
    }

    si_cassettes_.reserve(si_lists.size());
    for (size_t i = 0; i < si_lists.size(); ++i) {
        const int s = si_sectors[i];
        std::vector<int> sl_copy(si_lists[i]);
        reks::studio::Cassette c = reks::studio::make_cassette(
            catalog_sector_view(s), std::move(sl_copy), {},
            reks::studio::CassetteRole::SI);
        c.run_sector = s;
        if (!si_store.empty()) {
            c.store_states = si_store[i];
        } else if (c.n_active_orbitals() >= reks::kStoreCapMinActive &&
                   static_cast<int>(c.K_indices.size()) > reks::kStoreCapStates) {
            c.store_states = reks::kStoreCapStates;
        }
        si_cassettes_.push_back(std::move(c));
    }
    {
        std::vector<int> spin2_of_cassette;
        spin2_of_cassette.reserve(si_cassettes_.size());
        for (const reks::studio::Cassette& c : si_cassettes_)
            spin2_of_cassette.push_back(cassette_spin2(c));
        reks::report::set_cassette_spins(spin2_of_cassette);
    }

    call_sheet_ = reks::studio::build_call_sheet(sa_cassette_, si_cassettes_);

    if (reports(4)) {
        if (n_run_sectors == 1) {
            outfile->Printf("  [REKS_INIT] N=%d M=%d S=%d | "
                            "sa_Ks.size=%zu si_cassettes=%zu G=%d\n",
                            reks_N, reks_M, declared_2S[0],
                            sa_cassette_.K_indices.size(), si_cassettes_.size(),
                            sa_cassette_.n_orbitals_per_geminal());
        } else {
            std::string sec2S;
            for (int s = 0; s < n_run_sectors; ++s)
                sec2S += (s ? "," : "") + std::to_string(declared_2S[s]);
            outfile->Printf("  [REKS_INIT] N=%d M=%d sectors=%d 2S=[%s] | "
                            "sa_Ks.size=%zu si_cassettes=%zu G=%d\n",
                            reks_N, reks_M, n_run_sectors, sec2S.c_str(),
                            sa_cassette_.K_indices.size(), si_cassettes_.size(),
                            sa_cassette_.n_orbitals_per_geminal());
        }
    }

    allocate_reks_matrices();
    if (reports(4)) print_memory_footprint("after allocate_reks_matrices");

    if (functional_->needs_xc()) {
        Vb_ = SharedMatrix(factory_->create_matrix("V beta"));
    }

    reks::report::print_studio_banner();
    {
        // Orbital and FON solvers, XC evaluation: the lines that say how E[SA-REKS] is made.
        std::string orbital;
        if (use_plain_)
            orbital = "plain F_reks diagonalization";
        else if (use_gvb_diis_) {
            orbital = std::string(use_trah_ ? "TRAH warmup + " : "") + "GVB-DIIS (" +
                      (diis_formulation_ == DIISFormulation::ORBITAL ? "ORBITAL" : "CFM") + ")";
        } else {
            orbital = "TRAH (orbitals and FON jointly)";
        }
        const double shift = options_.get_double("LEVEL_SHIFT");
        if (shift > 0.0) {
            std::string s;
            reks::report::append_printf(s, ", level shift %.2f Eh%s", shift,
                                        options_.get_bool("LEVEL_SHIFT_ADAPT")
                                            ? ", adaptive (decreases as the SCF stabilizes)"
                                            : "");
            orbital += s;
        }
        std::string fon = (use_trah_ && !use_gvb_diis_) ? "joint with the orbitals (TRAH)"
                                                        : "projected Newton";
        reks::report::append_printf(fon, ", interpolation delta %.2f", reks::delta_interp);
        std::vector<std::pair<std::string, std::string>> solver = {{"Orbital solver", orbital},
                                                                   {"FON solver", fon}};
        if (uv_potential_) {
            std::string xc = uv_potential_->xc_split_description();
            // The evaluation granularity (per spin string / per microstate key) is shown at
            // report level 3 and above.
            if (!reks::report::reports(3))
                for (const std::string tag : {" per string", " per key"})
                    for (size_t pos; (pos = xc.find(tag)) != std::string::npos;) xc.erase(pos, tag.size());
            reks::report::append_printf(xc, ", exact exchange x %.2f", functional_->x_alpha());
            solver.emplace_back("XC evaluation", xc);
        }
        reks::report::print_studio_setup(sa_cassette_, declared_2S[0], Ncore_, active_mo_indices_,
                                         solver);
    }
    const bool show_triplet =
        std::any_of(declared_2S.begin(), declared_2S.end(), [](int s2) { return s2 > 0; });
    reks::report::print_pairing_schemes(sa_cassette_, show_triplet);
    reks::report::print_sa_pool(sa_cassette_);
    reks::report::print_si_pool(si_cassettes_, si_print_order_, sa_cassette_, declared_2S);
    print_requests(parse_response_request());

    if (reports(4)) {
        outfile->Printf("    Run diagnostics\n");
        outfile->Printf("    ---------------\n");
        outfile->Printf("      Initial FONs:       ");
        for (int u = 0; u < static_cast<int>(sa_cassette_.geminals_active_gen(0).size()); ++u) {
            int g = sa_cassette_.geminals_active_gen(0)[u];
            const int w = sa_cassette_.geminal_width(g);
            outfile->Printf("  unit %d: (", u);
            for (int j = 0; j < w; ++j)
                outfile->Printf("%.6f%s", sa_fons().layers[0][g].n[j], j + 1 < w ? ", " : "");
            outfile->Printf(")");
        }
        outfile->Printf("\n");
        outfile->Printf("      Report level:        %d\n",
                        static_cast<int>(reks::report::level()));
        outfile->Printf("      f_interp sanity:     f(0)=%.4f f(0.25)=%.4f f(0.5)=%.4f f(1)=%.4f\n",
                        reks::f_interp(0.0), reks::f_interp(0.25), reks::f_interp(0.5), reks::f_interp(1.0));
        outfile->Printf("\n");
    }

}

void REKS::allocate_reks_matrices() {
    int n_sa = n_sa_microstates();
    int n_base = (1 << sa_cassette_.n_active_orbitals());

    if (static_cast<int>(reel_.base_density_e1.size()) != n_base) {
        throw PSIEXCEPTION(
            "REKS aliasing: reel_.base_density_e1 size " +
            std::to_string(reel_.base_density_e1.size()) +
            " != n_base " + std::to_string(n_base));
    }
    if (static_cast<int>(reel_.F_MO_arows_a_L.size()) < n_sa) {
        throw PSIEXCEPTION(
            "REKS aliasing: reel_.F_MO_arows_a_L size " +
            std::to_string(reel_.F_MO_arows_a_L.size()) +
            " < n_sa_microstates " + std::to_string(n_sa));
    }
}

void REKS::print_memory_footprint(const std::string& tag) const {
    auto mat_elems = [](const SharedMatrix& M) -> std::size_t {
        if (!M) return 0;
        std::size_t n = 0;
        for (int h = 0; h < M->nirrep(); ++h) {
            n += static_cast<std::size_t>(M->rowspi()[h]) *
                 static_cast<std::size_t>(M->colspi()[h]);
        }
        return n;
    };
    auto vec_elems = [&](const std::vector<SharedMatrix>& v) -> std::size_t {
        std::size_t n = 0;
        for (const auto& M : v) n += mat_elems(M);
        return n;
    };
    auto elems_to_mib = [](std::size_t n) -> double {
        return static_cast<double>(n) * 8.0 / 1048576.0;
    };

    const int nso = nsopi_[0];
    const int n_sa = n_sa_microstates();
    const int n_micro = sa_cassette_.n_total_microstates();  // per-L reel arrays are this long
    const int n_active = sa_cassette_.n_active_orbitals();
    const int n_base = (1 << sa_cassette_.n_active_orbitals());

    auto diag_elems = [](const std::vector<std::vector<double>>& v) -> std::size_t {
        std::size_t n = 0;
        for (const auto& d : v) n += d.size();
        return n;
    };
    const std::size_t e_F_AO_a = mat_elems(reel_.F_alpha_AO_buffer);
    const std::size_t e_F_MO_a = vec_elems(reel_.F_MO_arows_a_L)
                               + diag_elems(reel_.F_MO_diag_a_L);
    const std::size_t e_F_MO_b = vec_elems(reel_.F_MO_arows_b_L)
                               + diag_elems(reel_.F_MO_diag_b_L);
    const std::size_t e_F_acc  = mat_elems(reel_.F_acc_AO) + mat_elems(reel_.F_acc_MO);
    const std::size_t e_Vxc_a  = vec_elems(reel_.Vxc_arows_a_L);
    const std::size_t e_Vxc_b  = vec_elems(reel_.Vxc_arows_b_L);
    const std::size_t e_Vacc   = mat_elems(reel_.V_acc_xc);
    const std::size_t e_Vxc_R  = vec_elems(reel_.Vxc_R);
    const std::size_t e_Vxc_ca = vec_elems(reel_.Vxc_crows_a_L);
    const std::size_t e_Vxc_cb = vec_elems(reel_.Vxc_crows_b_L);
    const std::size_t e_Dcore  = mat_elems(reel_.D_core);
    const std::size_t e_J_act  = vec_elems(reel_.J_act);
    const std::size_t e_K_act  = vec_elems(reel_.K_act);
    const std::size_t e_wK_act = vec_elems(reel_.wK_act);
    const std::size_t e_J_core = mat_elems(reel_.J_core);
    const std::size_t e_K_core = mat_elems(reel_.K_core);
    const std::size_t e_wK_core= mat_elems(reel_.wK_core);
    const std::size_t e_Freks  = mat_elems(reel_.F_reks) + mat_elems(reel_.F_reks_MO);
    const std::size_t e_Twork  = mat_elems(reel_.temp_buffer);
    const std::size_t e_curv   = mat_elems(reel_.curv_AO_buffer);
    const std::size_t e_Cfock  = mat_elems(reel_.Ca_fock_transform);
    const std::size_t e_Ca     = mat_elems(Ca_);
    const std::size_t e_Cb     = mat_elems(Cb_);
    const std::size_t e_Da     = mat_elems(Da_);
    const std::size_t e_Db     = mat_elems(Db_);
    const std::size_t e_H      = mat_elems(H_);
    const std::size_t e_S      = mat_elems(S_);
    // The HF base's working set: Fock, potential, guess-path G/J/K/wK and the
    // orthogonalizer.
    const std::vector<std::pair<const char*, SharedMatrix>> hf_base = {
        {"Fa_", Fa_},   {"Fb_", Fb_},   {"Va_", Va_},   {"Vb_", Vb_},   {"G_", G_},
        {"J_", J_},     {"K_", K_},     {"wK_", wK_},   {"X_", X_},
        {"T_", T_},     {"V_", V_},     {"Lagrangian_", Lagrangian_}, {"S_half_", S_half_}};
    std::size_t e_hf = 0;
    for (const auto& kv : hf_base) e_hf += mat_elems(kv.second);
    // The JK object's own densities and results, one N^2 each per pushed density.
    const std::size_t e_jk = jk_ ? vec_elems(jk_->D()) + vec_elems(jk_->J()) + vec_elems(jk_->K()) +
                                       vec_elems(jk_->wK())
                                 : 0;

    const std::size_t e_total =
        e_F_AO_a + e_F_MO_a + e_F_MO_b + e_F_acc +
        e_Vxc_a  + e_Vxc_b  + e_Vxc_ca + e_Vxc_cb + e_Vacc + e_Vxc_R +
        e_Dcore  +
        e_J_act  + e_K_act  + e_wK_act +
        e_J_core + e_K_core + e_wK_core +
        e_Freks  + e_Twork  + e_curv + e_Cfock +
        e_Ca + e_Cb + e_Da + e_Db + e_H + e_S + e_hf + e_jk;

    outfile->Printf("\n  ==> REKS Memory Footprint (%s) <==\n\n", tag.c_str());
    outfile->Printf("    Dimensions: nso=%d  Ncore=%d  n_active=%d  n_sa=%d  n_micro=%d  n_base=%d\n",
                    nso, Ncore_, n_active, n_sa, n_micro, n_base);
    outfile->Printf("    %-22s  %6s  %20s  %12s\n", "Pool", "Count", "Dim", "MiB");
    outfile->Printf("    ---------------------------------------------------------------------\n");

    auto row_vec = [&](const char* name, const std::vector<SharedMatrix>& v, std::size_t e) {
        const int cnt = static_cast<int>(v.size());
        int r = 0, c = 0;
        for (const auto& M : v) { if (M) { r = M->rowspi()[0]; c = M->colspi()[0]; break; } }
        char dim[24];
        std::snprintf(dim, sizeof(dim), "%d x %d", r, c);
        outfile->Printf("    %-22s  %6d  %20s  %12.2f\n", name, cnt, dim, elems_to_mib(e));
    };
    auto row_mat = [&](const char* name, const SharedMatrix& M, std::size_t e) {
        int r = M ? M->rowspi()[0] : 0;
        int c = M ? M->colspi()[0] : 0;
        char dim[24];
        std::snprintf(dim, sizeof(dim), "%d x %d", r, c);
        outfile->Printf("    %-22s  %6d  %20s  %12.2f\n", name, M ? 1 : 0, dim, elems_to_mib(e));
    };

    row_mat("reel_.F_alpha_AO_buffer",  reel_.F_alpha_AO_buffer, e_F_AO_a);
    row_vec("F_MO_arows_a (MO)",     reel_.F_MO_arows_a_L, e_F_MO_a);
    row_vec("F_MO_arows_b (MO)",     reel_.F_MO_arows_b_L, e_F_MO_b);
    row_mat("reel_.F_acc_MO",        reel_.F_acc_MO,       e_F_acc);
    row_vec("Vxc_arows_a (MO)",   reel_.Vxc_arows_a_L, e_Vxc_a);
    row_vec("Vxc_arows_b (MO)",   reel_.Vxc_arows_b_L, e_Vxc_b);
    row_vec("Vxc_crows_a (MO)",   reel_.Vxc_crows_a_L, e_Vxc_ca);
    row_vec("Vxc_crows_b (MO)",   reel_.Vxc_crows_b_L, e_Vxc_cb);
    row_mat("reel_.V_acc_xc",          reel_.V_acc_xc, e_Vacc);
    row_vec("reel_.Vxc_R",             reel_.Vxc_R,    e_Vxc_R);
    row_mat("reel_.D_core",            reel_.D_core, e_Dcore);
    row_vec("reel_.J_act",              reel_.J_act,  e_J_act);
    row_vec("reel_.K_act",              reel_.K_act,  e_K_act);
    row_vec("reel_.wK_act",             reel_.wK_act, e_wK_act);
    row_mat("reel_.J_core",             reel_.J_core,  e_J_core);
    row_mat("reel_.K_core",             reel_.K_core,  e_K_core);
    row_mat("reel_.wK_core",            reel_.wK_core, e_wK_core);
    row_mat("reel_.F_reks (+MO)",       reel_.F_reks,  e_Freks);
    row_mat("reel_.temp_buffer",          reel_.temp_buffer, e_Twork);
    row_mat("reel_.curv_AO_buffer",     reel_.curv_AO_buffer, e_curv);
    row_mat("reel_.Ca_fock_transform",  reel_.Ca_fock_transform, e_Cfock);
    row_mat("Ca_",                 Ca_, e_Ca);
    row_mat("Cb_",                 Cb_, e_Cb);
    row_mat("Da_",                 Da_, e_Da);
    row_mat("Db_",                 Db_, e_Db);
    row_mat("H_",                  H_,  e_H);
    row_mat("S_",                  S_,  e_S);
    for (const auto& kv : hf_base) row_mat(kv.first, kv.second, mat_elems(kv.second));
    if (jk_) {
        row_vec("jk_->D()",  jk_->D(),  vec_elems(jk_->D()));
        row_vec("jk_->J()",  jk_->J(),  vec_elems(jk_->J()));
        row_vec("jk_->K()",  jk_->K(),  vec_elems(jk_->K()));
        row_vec("jk_->wK()", jk_->wK(), vec_elems(jk_->wK()));
    }
    outfile->Printf("    ---------------------------------------------------------------------\n");
    outfile->Printf("    %-22s  %6s  %20s  %12.2f\n", "TOTAL", "", "", elems_to_mib(e_total));
    outfile->Printf("    [MEM] rss=%.1fMiB  peak=%.1fMiB\n\n", reks::rss_now() / 1048576.0,
                    reks::rss_peak() / 1048576.0);
}

// The occupied MO block is [0, nalphapi_[0]); its first Ncore_ columns already sit
// in D_core. nalphapi_[0] - Ncore_ is the active electron pair count; zero pairs
// skips the update below.
void REKS::form_Da_from_core() {
    const int nso  = Ca_->rowspi()[0];
    const int nmo  = Ca_->colspi()[0];
    const int nocc = nalphapi_[0];
    double**  Cp   = Ca_->pointer(0);

    Da_->copy(reel_.D_core);
    double** Dp = Da_->pointer(0);
    // D_core + C_occ C_occ^T over the active-occupied columns, one rank-k update.
    if (nocc > Ncore_)
        C_DGEMM('N', 'T', nso, nso, nocc - Ncore_, 1.0, &Cp[0][Ncore_], nmo, &Cp[0][Ncore_], nmo,
                1.0, Dp[0], nso);
}

// Da_ (= Db_) <- half the SA-ensemble density on Ca_: the core columns at
// occupation 1 plus every active orbital at half its ensemble occupation
// (1/2) sum_L C_L (n^a_{L,i} + n^b_{L,i}) over the SA pool, the FON of
// compute_all_f_eff. The pool folds each spin-mirror pair into one stored
// microstate at twice the weight, so only the spin-summed occupation is
// physical; the restricted aliasing Db_ = Da_ stays.
void REKS::form_sa_densities() {
    const int nso = Ca_->rowspi()[0];
    const int n_active = sa_cassette_.n_active_orbitals();
    const int n_p = Ncore_ + n_active;
    std::vector<double> occ(static_cast<size_t>(n_active), 0.0);
    for (int L : sa_cassette_.microstates()) {
        const double c = reel_.C_L[L];
        if (c == 0.0) continue;
        const auto& m = sa_cassette_.microstate(L);
        for (int i = 0; i < n_active; ++i) occ[i] += 0.5 * c * (m.alpha[i] + m.beta[i]);
    }
    // The window C_win = [core | active] of Ca_ and its occupation-weighted copy.
    auto C_win = std::make_shared<Matrix>("C_win", nso, n_p);
    double** Cp = Ca_->pointer(0);
    for (int mu = 0; mu < nso; ++mu) {
        for (int u = 0; u < Ncore_; ++u) C_win->pointer(0)[mu][u] = Cp[mu][u];
        for (int i = 0; i < n_active; ++i) C_win->pointer(0)[mu][Ncore_ + i] = Cp[mu][active_mo_indices_[i]];
    }
    auto W_win = C_win->clone();
    for (int i = 0; i < n_active; ++i) W_win->scale_column(0, Ncore_ + i, occ[i]);
    C_DGEMM('N', 'T', nso, nso, n_p, 1.0, W_win->pointer(0)[0], n_p, C_win->pointer(0)[0], n_p, 0.0,
            Da_->pointer(0)[0], nso);
}

void REKS::build_base_densities() {
    timer_on("REKS: build_base_densities");
    ScopedStage _ss(reports(4) ? &scf_iter_times_ : nullptr,
                    "build_base_densities");
    reks::scf::build_base_densities(sa_cassette_, call_sheet_.sa_referenced_bitmask,
                                         reel_, Ncore_, active_mo_indices_, Ca_, H_);
    timer_off("REKS: build_base_densities");
}

int REKS::base_idx(int L, bool alpha) const {
    return reks::studio::base_density_index(
        sa_cassette_.microstate(L), sa_cassette_.n_active_orbitals(), /*beta=*/!alpha);
}

SharedMatrix REKS::microstate_occupied_orbitals(int L, bool alpha) const {
    const auto& m = sa_cassette_.microstate(L);
    const int nso = nsopi_[0];
    const int n_active = sa_cassette_.n_active_orbitals();

    std::vector<int> cols(Ncore_);
    for (int c = 0; c < Ncore_; ++c) cols[c] = c;
    for (int i = 0; i < n_active; ++i)
        if (alpha ? m.alpha[i] : m.beta[i]) cols.push_back(active_mo_indices_[i]);

    auto C = std::make_shared<Matrix>("C_occ microstate L=" + std::to_string(L),
                                      nso, static_cast<int>(cols.size()));
    if (!cols.empty()) {
        // Fock-snapshot orbitals: base_densities were built from these, so the
        // factorization contract C C^T == microstate_density holds exactly
        // (live Ca_ carries the solver's post-convergence orbital update).
        const SharedMatrix& C_src =
            reel_.Ca_fock_transform ? reel_.Ca_fock_transform : Ca_;
        double** Cp = C_src->pointer(0);
        double** Op = C->pointer(0);
        for (int mu = 0; mu < nso; ++mu)
            for (size_t j = 0; j < cols.size(); ++j)
                Op[mu][j] = Cp[mu][cols[j]];
    }
    return C;
}

void REKS::assemble_F_reks_MO() {
    const int nmo = Ca_->colspi()[0];
    // F_reks_MO is the MO-space coupling Fock (nmo x nmo); sized lazily here at
    // its first touch, since nmo is set only after form_Shalf.
    if (!reel_.F_reks_MO || reel_.F_reks_MO->coldim(0) != nmo) {
        reel_.F_reks_MO = std::make_shared<Matrix>("F_REKS_MO", nmo, nmo);
    }

    reks::scf::assemble_F_reks_MO(
        reel_, sa_cassette_,
        reel_.C_L, active_mo_indices_, Ncore_, nmo, reel_.F_reks_MO);
}

void REKS::compute_weighting_factors() {
    timer_on("REKS: compute_weighting_factors");
    ScopedStage _ss_cwf(reports(4) ? &scf_iter_times_ : nullptr, "compute_weighting_factors");
    reks::scf::compute_weights(reel_, sa_cassette_, reel_.C_L);

    if (reports(5)) {
        outfile->Printf("\n  === REKS Weighting Factors C_L ===\n");
        for (int u = 0; u < static_cast<int>(sa_cassette_.geminals_active_gen(0).size()); ++u) {
            int g = sa_cassette_.geminals_active_gen(0)[u];
            const int w = sa_cassette_.geminal_width(g);
            double prod = 1.0;
            outfile->Printf("  unit %d: fon = (", u);
            for (int j = 0; j < w; ++j) {
                const double nj = sa_fons().layers[0][g].n[j];
                outfile->Printf("%.6f%s", nj, j + 1 < w ? ", " : "");
                prod *= nj;
            }
            outfile->Printf("), f = %.6f\n", reks::f_interp(prod));
        }
        outfile->Printf("  SA config weights:");
        for (int K : sa_cassette_.K_indices) {
            outfile->Printf(" w[%d]=%.4f", K, sa_cassette_.w_configs[K]);
        }
        outfile->Printf("\n");

        int n_micro = sa_cassette_.n_total_microstates();
        double sum = 0.0;
        for (int L = 0; L < n_micro; ++L) {
            outfile->Printf("  C_L[%d] = %12.8f\n", L, reel_.C_L[L]);
            sum += reel_.C_L[L];
        }
        outfile->Printf("  Sum C_L = %12.8f (should be ~1.0)\n", sum);
    }
    timer_off("REKS: compute_weighting_factors");
}

void REKS::build_sa_focks() {
    timer_on("REKS: build_sa_focks");
    ScopedStage _ss(reports(4) ? &scf_iter_times_ : nullptr,
                    "build_sa_focks");

    if (!C_occ_cache_) {
        throw PSIEXCEPTION(
            "build_sa_focks: C_occ_cache_ not populated; form_D() "
            "must run first");
    }

    // Refreshes C_L from the current FON.
    reks::scf::compute_weights(reel_, sa_cassette_, reel_.C_L);

    {
        ScopedStage _ss_jk(reports(4) ? &scf_iter_times_ : nullptr, "jk_compute_sa");
        reks::scf::build_jk_cache(
            sa_cassette_, reel_, Ncore_, active_mo_indices_, Ca_, C_occ_cache_,
            *jk_, *functional_, J_, K_, wK_, G_, want_curvature_diagonals());
    }

    // Closed-shell RV grid sweep: needed for the pure-GGA virt-virt XC block
    // only (folds Va_ into G_, x_alpha < 0.01); a hybrid skips the sweep.
    const bool rv_G_gga = functional_->needs_xc() && rv_potential_ && functional_->is_gga() &&
                          functional_->x_alpha() < 0.01;
    if (rv_G_gga) {
        timer_on("REKS: xc_compute (sa rv)");
        ScopedStage _ss_rv(reports(4) ? &scf_iter_times_ : nullptr, "xc_compute_sa_rv");
        rv_potential_->set_D({Da_});
        rv_potential_->compute_V({Va_});
        G_->add(Va_);
        timer_off("REKS: xc_compute (sa rv)");
    } else {
        // This functional never sweeps RV; its point workers rebuild lazily if one is asked for.
        if (rv_potential_) rv_potential_->release_point_workers();
    }

    // Snapshot Ca once per SCF iter so this iteration's XC build and the
    // AO->MO transform below share one MO basis.
    if (!reel_.Ca_fock_transform ||
        reel_.Ca_fock_transform->rowspi() != Ca_->rowspi() ||
        reel_.Ca_fock_transform->colspi() != Ca_->colspi()) {
        reel_.Ca_fock_transform = Ca_->clone();
    } else {
        reel_.Ca_fock_transform->copy(Ca_);
    }

    // The sweep reads the active rows of every microstate and back-projects the
    // C_L-weighted potential; GVB-DIIS also asks for the curvature back-projections
    // Vxc_R of its Newton denominators. The Newton-Krylov gradient probe reads neither
    // (F_gen comes from the active rows and F_acc_MO). The SI gradient also reads the
    // core rows of these microstates; its pattern sweep takes them off the same
    // potentials after the SCF, so no iteration carries them.
    {
        ScopedStage _ss_uv(reports(4) ? &scf_iter_times_ : nullptr, "xc_compute_sa_uv");
        reks::scf::build_microstate_xc(
            reel_, sa_cassette_, sa_cassette_.microstates(), Ncore_, *functional_,
            uv_potential_, reel_.Ca_fock_transform, active_mo_indices_, reel_.C_L,
            /*mo_lo=*/0, /*mo_width=*/reel_.Ca_fock_transform->colspi()[0],
            /*want_v_acc=*/true, /*want_R_acc=*/want_curvature_diagonals());
    }

    // Copies UV's converged RHO_A/RHO_B into RV's quadrature_values, since
    // the RV branch above may have skipped its own compute_V pass.
    if (functional_->needs_xc() && uv_potential_ && rv_potential_) {
        const auto& uvq = uv_potential_->quadrature_values();
        const auto it = uvq.find("RHO_A");
        if (it != uvq.end()) {
            auto& rvq = rv_potential_->quadrature_values();
            rvq["RHO_A"] = it->second;
            rvq["RHO_B"] = uvq.at("RHO_B");
        }
    }

    {
        ScopedStage _ss_mo(reports(4) ? &scf_iter_times_ : nullptr, "build_sa_focks_MO");
        // Ca_fock_transform is the copy of Ca_ taken above, and D_core is
        // C_core C_core^T over that same Ca_, so it is the core density of the
        // transform basis.
        reks::scf::build_sa_focks_MO(
            reel_, sa_cassette_, sa_cassette_.microstates(), Ncore_, *functional_, *jk_, H_,
            reel_.D_core, /*want_curvature=*/want_curvature_diagonals(),
            /*mo_lo=*/0, /*mo_width=*/reel_.Ca_fock_transform->colspi()[0]);
    }

    timer_off("REKS: build_sa_focks");
}

bool REKS::si_response_requested() const {
    return options_["SI_REKS_GRAD"].has_changed() || options_["SI_REKS_NAC"].has_changed() ||
           options_["SI_REKS_PROPERTY_FOR"].has_changed();
}

bool REKS::response_ordered() const {
    return options_.get_str("DERTYPE") == "FIRST";
}

const std::vector<REKS::SweepTarget>& REKS::sweep_targets() const {
    if (sweep_targets_.empty())
        throw PSIEXCEPTION(
            "REKS::sweep_targets: no response was run at energy time. The "
            "CP-REKS response runs inside finalize() when a gradient deck exists "
            "(SI_REKS_GRAD / SI_REKS_NAC) and a first derivative is ordered "
            "(DERTYPE FIRST, set by gradient()); an energy() wavefunction cannot "
            "be reused through gradient(ref_wfn=...).");
    return sweep_targets_;
}

REKS::SweepTarget REKS::build_sa_sweep_target() {
    // The IPR penalty enters E_SA through F_gen but has no nuclear derivative.
    if (lambda_ipr() != 0.0)
        throw PSIEXCEPTION(
            "REKS::build_sa_sweep_target: REKS_DELOC_IPR_PENALTY != 0 contributes "
            "to the energy but not to the analytic gradient; use dertype=0.");

    SweepTarget sa;
    sa.kind = SweepKind::SA;
    sa.followed = true;
    sa.E = energies_["REKS SA"];

    // P_SA = sum_L C_L (Da_L + Db_L) over the weighted SA microstates.
    sa.C_eff.assign(reel_.C_L.size(), 0.0);
    for (int L : sa_cassette_.microstates()) {
        const double C_L = reel_.C_L[L];
        if (std::abs(C_L) < 1e-14) continue;
        sa.C_eff[L] = C_L;
        SharedMatrix Da_L = microstate_density(L, true);
        SharedMatrix Db_L = microstate_density(L, false);
        if (!sa.P_ao) {
            sa.P_ao = Da_L->clone();
            sa.P_ao->set_name("REKS P_SA");
            sa.P_ao->zero();
        }
        sa.P_ao->axpy(C_L, Da_L);
        sa.P_ao->axpy(C_L, Db_L);
    }
    if (!sa.P_ao) throw PSIEXCEPTION("REKS::build_sa_sweep_target: empty SA microstate set");

    // W_SA = sym(C F_gen C^T): F_gen occupation is row-indexed (Filatov), so the
    // asymmetry survives into the AO transform before the symmetrization.
    {
        SharedMatrix F_gen = build_generalized_fock();
        SharedMatrix C = sa_orbitals();
        sa.W_ao = linalg::triplet(C, F_gen, C, false, false, true);
        SharedMatrix Wt = sa.W_ao->transpose();
        sa.W_ao->add(Wt);
        sa.W_ao->scale(0.5);
        sa.W_ao->set_name("REKS W_SA");
    }

    // tr(P_SA S) must equal the electron count.
    const double tr = sa.P_ao->vector_dot(S_);
    const double expected = static_cast<double>(nalpha_ + nbeta_);
    if (std::abs(tr - expected) > 1.0e-6)
        throw PSIEXCEPTION("REKS::build_sa_sweep_target: tr(P_SA S) = " + std::to_string(tr) +
                           " != N_e = " + std::to_string(expected));
    return sa;
}

// Post-SCF state interaction: builds SI-only base densities/Focks, relaxes
// per-sector SI FON, then for each SI cassette solves the generalized
// eigenproblem H_si c = E S_si c over its configurations K.
REKS::ResponseRequest REKS::parse_response_request() const {
    ResponseRequest req;
    {
        Data& src = options_["SI_REKS_GRAD"];
        const int n = static_cast<int>(src.size());
        req.grad_orders.reserve(n);
        for (int i = 0; i < n; ++i) {
            std::vector<int> roots;
            const int n_inner = static_cast<int>(src[i].size());
            roots.reserve(n_inner);
            for (int j = 0; j < n_inner; ++j) roots.push_back(src[i][j].to_integer());
            req.grad_orders.push_back(std::move(roots));
        }
    }
    {
        Data& src = options_["SI_REKS_PROPERTY_FOR"];
        const int n = static_cast<int>(src.size());
        if (n > static_cast<int>(si_cassettes_.size()))
            reks::report::input_error("SI_REKS_PROPERTY_FOR: " + std::to_string(n) +
                                      " list(s) for " + std::to_string(si_cassettes_.size()) +
                                      " SI cassette(s).");
        for (int e = 0; e < n; ++e)
            req.prop_orders.push_back(parse_state_list(src[e], cassette_spin2(si_cassettes_[e]), e));
    }
    // SI_REKS_NAC: [I, J] root-pair entries, or the single entry ALL.
    {
        Data& src = options_["SI_REKS_NAC"];
        const int n = static_cast<int>(src.size());
        for (int i = 0; i < n; ++i) {
            const std::string t = src[i].type();
            if (t == "string" || t == "istring") {
                std::string s = src[i].to_string();
                std::transform(s.begin(), s.end(), s.begin(),
                               [](unsigned char c) { return std::toupper(c); });
                if (s != "ALL")
                    reks::report::input_error("SI_REKS_NAC: unknown entry '" + src[i].to_string() +
                                              "'; entries are [I, J] state pairs or the single "
                                              "entry ALL.");
                req.nac_all = true;
            } else if (t == "array") {
                if (src[i].size() != 2)
                    reks::report::input_error("SI_REKS_NAC: entry " + std::to_string(i) + " has " +
                                              std::to_string(src[i].size()) +
                                              " element(s); a state pair is [I, J].");
                req.nac_orders.push_back({src[i][0].to_integer(), src[i][1].to_integer()});
            } else {
                reks::report::input_error("SI_REKS_NAC: entry " + std::to_string(i) +
                                          " is neither an [I, J] state pair nor ALL.");
            }
        }
        if (req.nac_all && n > 1)
            reks::report::input_error("SI_REKS_NAC: ALL must be the only entry.");
    }
    return req;
}

void REKS::print_requests(const ResponseRequest& req) const {
    if (!reports(2)) return;
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { reks::report::append_printf(buf, fmt, args...); };

    auto label = [&](int e, int k) {
        return reks::report::state_label(cassette_spin2(si_cassettes_[e]), k, e);
    };
    auto states =[&](int e, const std::vector<int>& roots) {
        if (roots.size() == 1 && roots[0] == -1) return std::string("all");
        std::string s;
        for (size_t i = 0; i < roots.size(); ++i) s += (i ? ", " : "") + label(e, roots[i]);
        return s;
    };

    // Request table: header, rule, rows, rule; column 0 (Cassette) right-aligned, the others
    // left-aligned, the last one free text; two spaces between columns.
    auto request_table = [&](const std::vector<std::string>& head,
                             const std::vector<std::vector<std::string>>& rows) {
        std::vector<size_t> w(head.size());
        for (size_t c = 0; c + 1 < head.size(); ++c) {
            w[c] = head[c].size();
            for (const auto& r : rows) w[c] = std::max(w[c], r[c].size());
        }
        auto line = [&](std::string& out, const std::vector<std::string>& v) {
            out += "      ";
            for (size_t c = 0; c < v.size(); ++c) {
                if (c > 0) out += "  ";
                if (c + 1 == v.size())
                    out += v[c];
                else
                    reks::report::append_printf(out, c == 0 ? "%*s" : "%-*s",
                                                static_cast<int>(w[c]), v[c].c_str());
            }
            while (!out.empty() && out.back() == ' ') out.pop_back();
            out.push_back('\n');
        };
        std::string h, body;
        line(h, head);
        for (const auto& r : rows) line(body, r);
        const std::string rule = reks::report::fitted_rule(h + body);
        buf += h + rule + body + rule;
    };

    // State analysis: one line per option name as typed in the input, struck through (each
    // character followed by U+0336, as psi4 prints its addons) when not run; then the states
    // of SI_REKS_PROPERTY_FOR.
    const bool analysis = !si_cassettes_.empty() && reks::studio::has_diabatic_rdm(catalog_);
    if (analysis || req.any_properties()) {
        reks::report::append_subsection(buf, "State analysis");
        auto option = [&](const std::string& name, const std::string& what, bool on) {
            std::string shown = name;
            if (!on) {
                shown.clear();
                for (char ch : name) (shown += ch) += "\xcc\xb6";
            }
            buf += "      " + shown + std::string(name.size() < 24 ? 24 - name.size() : 1, ' ') +
                   what + "\n";
        };
        if (analysis) {
            namespace an = reks::analysis;
            for (const auto& t : an::task_names()) option(t.name, t.covers, si_analysis_.wants(t.task));
            const int n = si_analysis_.multipole_order;
            option(n > 0 ? "MULTIPOLE(" + std::to_string(n) + ")" : std::string("MULTIPOLE(n)"),
                   "multipoles of order 3..n of the states and transitions", n > 0);
        }
        const bool props = req.any_properties();
        option("SI_REKS_PROPERTY_FOR",
               "relaxed dipole, quadrupole and atomic charges (density P^r) of the states below", props);
        option("REKS_EKT", "ionization energies and Dyson orbitals (EKT) of the states below",
               props && options_.get_bool("REKS_EKT"));
        if (props) {
            buf.push_back('\n');
            std::vector<std::vector<std::string>> rows;
            for (size_t e = 0; e < req.prop_orders.size(); ++e)
                if (!req.prop_orders[e].empty())
                    rows.push_back({std::to_string(e), states(static_cast<int>(e), req.prop_orders[e])});
            request_table({"Cassette", "States"}, rows);
        }
    }

    const bool nac = req.nac_all || !req.nac_orders.empty();
    int e_first = -1;
    for (size_t e = 0; e < req.grad_orders.size() && e_first < 0; ++e)
        if (!req.grad_orders[e].empty()) e_first = static_cast<int>(e);
    if (e_first >= 0 || nac) {
        // NAC pairs live in the first cassette with gradient roots, else cassette 0.
        const int e_nac = e_first >= 0 ? e_first : 0;
        std::string pairs;
        std::vector<int> partners;
        if (req.nac_all) pairs = "all pairs of the gradient states";
        for (const auto& p : req.nac_orders) {
            pairs += (pairs.empty() ? "" : ", ") +
                     reks::report::nac_label(cassette_spin2(si_cassettes_[e_nac]), p[0], p[1], e_nac);
            for (int m : p) {
                const auto& g = e_nac < static_cast<int>(req.grad_orders.size())
                                    ? req.grad_orders[e_nac] : std::vector<int>{};
                const bool all = g.size() == 1 && g[0] == -1;
                if (!all && std::find(g.begin(), g.end(), m) == g.end() &&
                    std::find(partners.begin(), partners.end(), m) == partners.end())
                    partners.push_back(m);
            }
        }
        reks::report::append_subsection(buf, "Gradient request");
        const int n_rows = std::max(static_cast<int>(req.grad_orders.size()), e_nac + 1);
        auto roots_of = [&](int e) {
            return e < static_cast<int>(req.grad_orders.size()) ? req.grad_orders[e]
                                                                 : std::vector<int>{};
        };
        // Followed state (make_grad_deck): the first root listed in the first nonempty
        // order list (all -> the lowest), else the lowest root of the NAC pairs.
        int follow_root = -1;
        if (e_first >= 0) {
            const int m = req.grad_orders[e_first][0];
            follow_root = m == -1 ? 0 : m;
        } else {
            for (const auto& p : req.nac_orders)
                for (int m : p) follow_root = follow_root < 0 ? m : std::min(follow_root, m);
        }
        const int follow_e = e_first >= 0 ? e_first : e_nac;
        auto marked_states = [&](int e, const std::vector<int>& roots) {
            if (e != follow_e) return states(e, roots);
            if (roots.size() == 1 && roots[0] == -1) return "all (" + label(e, follow_root) + " *)";
            std::string s;
            for (size_t i = 0; i < roots.size(); ++i)
                s += (i ? ", " : "") + label(e, roots[i]) + (roots[i] == follow_root ? " *" : "");
            return s;
        };
        std::vector<std::vector<std::string>> rows;
        for (int e = 0; e < n_rows; ++e) {
            const std::vector<int> roots = roots_of(e);
            if (roots.empty() && !(nac && e == e_nac)) continue;
            const std::string s = roots.empty() ? "-" : marked_states(e, roots);
            if (nac)
                rows.push_back({std::to_string(e), s, e == e_nac ? pairs : std::string()});
            else
                rows.push_back({std::to_string(e), s});
        }
        if (nac)
            request_table({"Cassette", "States", "NAC pairs"}, rows);
        else
            request_table({"Cassette", "States"}, rows);
        reks::report::append_legend(
            buf, std::string("States = SI states whose nuclear gradient is computed.") +
                     (follow_root >= 0 ? " * = followed state, returned by gradient()."
                                       : ""));
        for (int m : partners)
            put("      %s%s (cassette %d) added to the gradient targets (NAC partner).\n",
                label(e_nac, m).c_str(), e_first < 0 && m == follow_root ? " *" : "", e_nac);
    }
    if (!buf.empty()) buf.push_back('\n');
    outfile->Printf(buf);
}

void REKS::compute_si() {
    if (si_computed_) return;
    ScopedTimer si_timer("REKS: compute_si");
    // Do NOT refresh reel_.Ca_fock_transform to the live Ca_ here. finalize()
    // re-anchored the SA base densities onto this Fock-snapshot (the state of
    // record: E_L, Focks, lagrangians, FONs all evaluated from it), and the live
    // Ca_ carries the solver's last never-evaluated orbital step. Copying it in
    // would desync the snapshot from base_densities and break the SA/SI gradient
    // two-form identity microstate_density(L) == microstate_occupied_orbitals(L) C^T.
    // Every post-SCF consumer below (SI-only densities, fill_missing_si_focks, the
    // gradient deck) must read the SAME snapshot the multipliers were built from.
    begin_post_scf_();
    ScopedStage _ss_csi(reports(4) ? &post_scf_times_ : nullptr, "compute_si");

    si_results_.assign(si_cassettes_.size(), reks::SIResult{});
    const bool needs_xc = functional_->needs_xc();

    // One-line record of each stage over the union of the SI cassettes, printed with the
    // FON table after the active-MO ERIs are built.
    std::string setup_buf;
    auto setup_line = [&](const char* stage, const std::string& text) {
        reks::report::append_printf(setup_buf, "      %-30s%s\n", stage, text.c_str());
    };
    {
        std::set<int> si_micro;
        for (const reks::studio::Cassette& c : si_cassettes_)
            si_micro.insert(c.microstates().begin(), c.microstates().end());
        const std::set<int> sa_micro(sa_cassette_.microstates().begin(),
                                     sa_cassette_.microstates().end());
        int n_shared = 0;
        for (int L : si_micro) n_shared += static_cast<int>(sa_micro.count(L));
        const int n_si_only = static_cast<int>(si_micro.size()) - n_shared;
        std::string t;
        reks::report::append_printf(t, "%zu: %d in the SA ensemble, %d SI-only", si_micro.size(),
                                    n_shared, n_si_only);
        setup_line("Microstates", t);
        t.clear();
        reks::report::append_printf(t, "%zu: %zu from the SCF, %zu built",
                                    call_sheet_.sa_referenced_bitmask.size() +
                                        call_sheet_.si_only_bitmask.size(),
                                    call_sheet_.sa_referenced_bitmask.size(),
                                    call_sheet_.si_only_bitmask.size());
        setup_line("Spin-string densities", t);
        setup_line("Fock matrices, energies", std::to_string(n_si_only) + " SI-only microstates");
    }

    // SCF form_D built only the SA-referenced patterns; build the SI-only patterns
    // here from the Reel's Fock-snapshot orbitals. The live Ca_ carries the
    // solver's last (never re-evaluated) orbital update past the convergence
    // check, so only the snapshot is consistent with the frozen E_L / Focks /
    // SA densities the SI Hamiltonian and the gradient deck read.
    if (!call_sheet_.si_only_bitmask.empty()) {
        reks::scf::build_base_densities(sa_cassette_, call_sheet_.si_only_bitmask,
                                        reel_, Ncore_, active_mo_indices_,
                                        reel_.Ca_fock_transform ? reel_.Ca_fock_transform : Ca_,
                                        H_);
    }

    // SCF cached per-L Focks only for the SA cassette's L set; SI Hamiltonians
    // also need L's outside it. Reuses the SCF JK cache and the Ca snapshot
    // in Ca_fock_transform.
    {
        ScopedStage _ss_xsi(reports(4) ? &post_scf_times_ : nullptr, "xc_compute_si");
        reks::scf::fill_missing_si_focks(
            reel_, sa_cassette_, si_cassettes_, Ncore_, *functional_,
            uv_potential_, reel_.Ca_fock_transform, active_mo_indices_, *jk_, H_,
            /*keep_full_mo_rows=*/si_response_requested());
    }
    if (reports(4)) log_mo_sweep_split(uv_potential_.get(), "compute_si");


    // E_L[L] is FON-independent and L-keyed, so filling it per real cassette
    // is dedup-safe. Driven by the real cassettes only -- the union cassette's
    // cross-cassette pairs reference microstates with no per-L Fock.
    for (const reks::studio::Cassette& cassette : si_cassettes_) {
        reks::scf::build_si_microstate_focks(
            reel_, cassette, sa_cassette_,
            nuclearrep_, needs_xc, reel_.E_L);
    }

    // Per-sector SI FON: one relaxation over the union of the sector's SI cassettes.
    // One FON per sector, invariant under the pool partition. Sectors decouple at
    // frozen orbitals -- exact block decomposition. Reads only allocated E_L scalars.
    std::string fon_buf;
    {
        timer_on("REKS: fon_relax");
        ScopedStage _ss_fr(reports(4) ? &post_scf_times_ : nullptr, "fon_relax");
        const int n_run_sectors = static_cast<int>(reel_.fon_state.size());
        // Convergence rows of the relaxed FON sets: set, geminals, sweeps, last change,
        // KKT residual; tol = the sweep stopping threshold.
        std::vector<std::array<std::string, 5>> relax_rows;
        double relax_tol = 0.0;
        // relaxed_occ[g] = (row of relax_rows, "n_p/n_q") of geminal slot g per relaxed set,
        // the SA geminals of that set marked "*".
        std::map<int, std::vector<std::pair<size_t, std::string>>> relaxed_occ;
        for (int s = 0; s < n_run_sectors; ++s) {
            std::vector<const reks::studio::Cassette*> in_sector;
            for (const reks::studio::Cassette& cassette : si_cassettes_)
                if (cassette.sector() == s) in_sector.push_back(&cassette);
            if (in_sector.empty()) continue;

            // One cassette is its own union: same K set, same dependency sets.
            // K order is unobservable -- find_primary_K takes the minimum.
            // Several need the union built: its cross-cassette pairs reach
            // geminals no member does.
            reks::studio::Cassette merged;
            const reks::studio::Cassette* pool = in_sector.front();
            if (in_sector.size() > 1) {
                std::vector<int> union_K;
                for (const reks::studio::Cassette* c : in_sector)
                    union_K.insert(union_K.end(),
                                   c->K_indices.begin(), c->K_indices.end());
                std::sort(union_K.begin(), union_K.end());
                union_K.erase(std::unique(union_K.begin(), union_K.end()), union_K.end());
                merged = reks::studio::make_cassette(
                    catalog_sector_view(s), std::move(union_K), {},
                    reks::studio::CassetteRole::SI);
                merged.run_sector = s;
                pool = &merged;
            }

            // Seed from the sector's SA-converged FON, relax the sector's SI-only
            // geminals, write back into its snapshot; SA geminals keep their value.
            auto post = reks::fon_relax::optimize(
                *pool, sa_cassette_, s, reel_.fon_state[s], reel_.E_L);
            reel_.fon_state[s].layers = std::move(post.layers);
            for (int gen = 0; gen < reks::studio::kMaxGen; ++gen) {
                const auto& cv = post.convergence[gen];
                if (cv.n_groups < 1) continue;
                std::array<std::string, 5> row{reks::studio::fon_channel_name(gen, s),
                                               std::to_string(cv.n_geminals),
                                               std::to_string(cv.sweeps), "", ""};
                reks::report::append_printf(row[3], "%.1e", cv.max_delta);
                reks::report::append_printf(row[4], "%.1e", cv.max_residual);
                // Occupations n_p/n_q/... of each relaxed and each SA geminal, in window order.
                auto occupations = [&](int g, const char* mark) {
                    std::string occ;
                    for (int j = 0; j < sa_cassette_.geminal_orbital_span(g).size(); ++j)
                        reks::report::append_printf(occ, "%s%.6f", j ? "/" : "",
                                                    reel_.fon_state[s].layers[gen][g].n[j]);
                    relaxed_occ[g].emplace_back(relax_rows.size(), occ + mark);
                };
                for (int g : cv.geminals) occupations(g, "");
                for (int g : sa_cassette_.geminals_active(s, gen)) occupations(g, "*");
                relax_rows.push_back(std::move(row));
                relax_tol = cv.tol;
            }
        }
        timer_off("REKS: fon_relax");
        setup_line("FON optimization", relax_rows.empty()
                                           ? std::string("none (no SI-only geminals)")
                                           : std::to_string(relax_rows.size()) + " FON sets, table below");
        if (reports(2) && !relax_rows.empty()) {
            std::string head, body;
            reks::report::append_printf(head, "      %-6s%10s%12s%14s%14s\n", "Set", "Geminals",
                                        "Iterations", "Last change", "Residual");
            for (const auto& r : relax_rows)
                reks::report::append_printf(body, "      %-6s%10s%12s%14s%14s\n", r[0].c_str(),
                                            r[1].c_str(), r[2].c_str(), r[3].c_str(), r[4].c_str());
            std::string rule = reks::report::fitted_rule(head + body);
            std::string buf;
            reks::report::append_subsection(buf, "FON optimization after the SCF");
            buf += head + rule + body + rule;

            // Occupations: one row per relaxed geminal (scheme, orbitals), one column per set.
            size_t occ_w = 0;
            for (const auto& r : relax_rows) occ_w = std::max(occ_w, r[0].size());
            for (const auto& [g, cells] : relaxed_occ)
                for (const auto& cell : cells) occ_w = std::max(occ_w, cell.second.size());
            std::string occ_head, occ_body;
            bool dashed = false;
            reks::report::append_printf(occ_head, "      %6s  %-10s", "Scheme", "Geminal");
            for (const auto& r : relax_rows)
                reks::report::append_printf(occ_head, "  %-*s", static_cast<int>(occ_w),
                                            r[0].c_str());
            for (const auto& [g, cells] : relaxed_occ) {
                std::string pair = "(";
                const auto span = sa_cassette_.geminal_orbital_span(g);
                for (int j = 0; j < span.size(); ++j)
                    pair += (j ? "," : "") + reks::report::orbital_label(span[j]);
                pair += ")";
                std::vector<std::string> col(relax_rows.size(), "-");
                for (const auto& cell : cells) col[cell.first] = cell.second;
                dashed = dashed || std::find(col.begin(), col.end(), "-") != col.end();
                std::string line;
                reks::report::append_printf(line, "      %6d  %-10s",
                                            sa_cassette_.geminal_templates()[g].scheme,
                                            pair.c_str());
                for (const auto& c : col)
                    reks::report::append_printf(line, "  %-*s", static_cast<int>(occ_w), c.c_str());
                while (!line.empty() && line.back() == ' ') line.pop_back();
                occ_body += line + "\n";
            }
            while (!occ_head.empty() && occ_head.back() == ' ') occ_head.pop_back();
            occ_head += "\n";
            rule = reks::report::fitted_rule(occ_head + occ_body);
            buf += "\n" + occ_head + rule + occ_body + rule;

            std::string tol;
            reks::report::append_printf(tol, "%.0e", relax_tol);
            reks::report::append_legend(
                buf, "Geminals entering only SI configurations, FONs optimized after the SCF at fixed SA orbitals.\n"
                     "Iterations = passes until no occupation changes by more than " + tol +
                     "; Last change = largest change in the last pass;\nResidual = largest first-order optimality residual.\n"
                     "Second table: n_p/n_q of each geminal (p,q) per FON set; * = SA geminal, optimized in the SCF" +
                     std::string(dashed ? "; - = not in that set." : "."));
            fon_buf = std::move(buf);
        }
    }

    // Sorted, deduplicated union of call_sheet_.eri_pairs and, when sa_ran
    // and n_act >= 2, every canonical (p < q) active-MO pair; std::set
    // enforces the (k <= l) order compute_active_mo_eri requires. Empty
    // union -> empty pool, no JK pass.
    {
        std::set<std::pair<int,int>> pair_set(call_sheet_.eri_pairs.begin(),
                                              call_sheet_.eri_pairs.end());
        const auto& sa_micro = sa_cassette_.microstates();
        const bool sa_ran = !sa_micro.empty() &&
            std::abs(reel_.E_L[sa_micro.front()]) >= reks::constants::ENERGY_THRESHOLD;
        const int n_act = static_cast<int>(active_mo_indices_.size());
        if (sa_ran && n_act >= 2)
            for (int p = 0; p < n_act; ++p)
                for (int q = p + 1; q < n_act; ++q) pair_set.emplace(p, q);
        active_eri_pool_ = compute_active_mo_eri(
            active_mo_indices_,
            std::vector<std::pair<int,int>>(pair_set.begin(), pair_set.end()),
            &post_scf_times_);
        setup_line("Active-MO ERIs (pq|rs)", std::to_string(pair_set.size()) + " active MO pairs pq");
    }
    if (reports(2)) {
        reks::report::append_legend(
            setup_buf, "Spin-string densities = densities of the microstate occupation bitmasks.");
        outfile->Printf("\n  ==> State interaction: setup over the union of the SI cassettes <==\n\n");
        outfile->Printf(setup_buf);
        outfile->Printf(fon_buf);
    }

    const ResponseRequest response_req = parse_response_request();

    // SI H/S built from the catalog's coupling tables via the cassette's pair rows.
    for (size_t k = 0; k < si_cassettes_.size(); ++k) {
        const reks::studio::Cassette& cassette = si_cassettes_[k];

        std::vector<double> H_si;
        reks::BlockedMatrix S_si;
        reks::HamiltonianStats h_stats;
        int n_out = 0;
        {
            timer_on("REKS: compute_SI_energies");
            ScopedStage _ss_cse(reports(4) ? &post_scf_times_ : nullptr, "compute_SI_energies");
            {
                // selector_packs holds the cassette's sector band of the selector
                // columns, decoded here and released with this scope; serial, timed
                // apart from the parallel H/S build pass below.
                ScopedStage _ss_sp(reports(4) ? &post_scf_times_ : nullptr,
                                   "si_selector_packs");
                timer_on("REKS: si_selector_packs");
                const reks::studio::SelectorPacks selector_packs =
                    reks::studio::decode_selector_packs(
                        catalog_sector_view(cassette.sector()));
                timer_off("REKS: si_selector_packs");
                _ss_sp.release();
                ScopedStage _ss_bh(reports(4) ? &post_scf_times_ : nullptr,
                                   "si_build_hamiltonian_overlap");
                timer_on("REKS: si_build_hamiltonian_overlap");
                reks::si::build_hamiltonian_overlap(
                    reel_, cassette, selector_packs, reel_.E_L,
                    reel_.lagrangians, functional_->x_alpha(), H_si, S_si, n_out,
                    &active_eri_pool_);
                timer_off("REKS: si_build_hamiltonian_overlap");
                if (reports(3)) {
                    h_stats = reks::si::hamiltonian_stats(cassette, selector_packs);
                    h_stats.n_damped = reks::si::damped_pairs(cassette);
                }
            }
            {
                ScopedStage _ss_dg(reports(4) ? &post_scf_times_ : nullptr,
                                   "si_diagonalize");
                const reks::StateRequest states{cassette.store_states, si_print_states_,
                                                response_req.rows(k)};
                si_results_[k] =
                    reks::si::diagonalize(std::move(H_si), std::move(S_si), n_out, states);
                si_results_[k].stats = h_stats;
            }
            timer_off("REKS: compute_SI_energies");
        }
    }

    si_computed_ = true;

    // Gradient deck: built when SI_REKS_GRAD orders targets or SI_REKS_NAC
    // orders coupling pairs, or SI_REKS_PROPERTY_FOR names states.
    if (si_response_requested() && !si_results_.empty()) {
        const ResponseRequest& req = response_req;
        const bool any_nac = req.nac_all || !req.nac_orders.empty();
        const bool any_prop = req.any_properties();
        bool any = req.any();
        // The deck is built against the SA cassette, so the gradient catalog is
        // probed for the spin manifold that cassette's run sector is bound to.
        if (any && !reks::studio::grad::grad_catalog_available(
                       catalog_.data->n_electrons, catalog_.data->n_active_orbitals,
                       catalog_.sector_entry(run_to_blob_[sa_sector()]).spin2,
                       reks_geminal_widths_)) {
            // Couplings and relaxed properties have no dertype=0 fallback:
            // refuse rather than silently drop the request.
            if (any_nac || any_prop)
                reks::report::input_error(
                    std::string(any_nac ? "SI_REKS_NAC" : "SI_REKS_PROPERTY_FOR") +
                    ": no analytic gradient catalog is registered for this REKS "
                    "variant; the CP-REKS response it needs is unavailable.");
            outfile->Printf(
                "  SI_REKS_GRAD ordered, but no gradient catalog is registered for "
                "this REKS variant; no gradient deck built (dertype=0 available).\n");
            any = false;
        }
        if (any) {
            grad_deck_ = reks::studio::grad::make_grad_deck(
                catalog_, sa_cassette_, si_cassettes_, si_results_, req.grad_orders,
                req.prop_orders, options_.get_double("REKS_GRAD_DEGEN_TOL"), req.nac_orders,
                req.nac_all);
            grad_deck_built_ = true;
        }
    }

    _ss_csi.release();
    if (reports(4)) log_post_scf_summary("compute_si");
}

namespace {

// Two-electron nuclear-sweep entries of one response column Z over the
// rotation space (a state Z, a transition column, or a NAC residual z_M).
// Channels (D)+(E), factored per (microstate L, spin): with Zt the
// antisymmetric MO matrix of Z and N^s_L the occupation vector of L (core 1,
// active from the microstate, virtual 0), the bilinear density is
//   R^s_L = Ca [C^SA_L Zt o (N^s_v - N^s_u) + carrier aggregate] Ca^T
//         = C^SA_L (CZ N^s_L Ca^T + transpose) + Ca_act A^{L,s} Ca_act^T,  CZ = Ca Zt,
// carried as one ResponseColumn {w = C^SA, CY_occ = CZ over the occupied
// window, carriers A}. The lagrangian channel's aggregate is itself of the
// first form, 0.5 C^SA_L (Ca_act W^T N^s_L Ca_act^T + transpose), so it rides
// CY_occ as CZ + 0.5 [0 | Ca_act W^T]. Channel (F): the K2c cross-Coulomb
// pair-density bilinears of the ERI weight tensor as one active tile over the
// active window.
void pack_two_electron_entries(
    const SharedMatrix& Ca, const std::vector<double>& C_sa,
    const reks::cpreks::RotationSpace& rot, const std::vector<double>& Z,
    const reks::cpreks::CarrierAggregates& carriers,
    const reks::studio::Cassette& sa_cassette, int Ncore,
    const std::vector<int>& active_mo_indices, const char* rt_name,
    UV::ResponseColumn& resp, SharedMatrix& tile_W) {
    const int nmo = Ca->colspi()[0];
    const int nso = Ca->rowspi()[0];
    const int n_active = static_cast<int>(active_mo_indices.size());
    const int n_p = Ncore + n_active;
    const size_t na2 = static_cast<size_t>(n_active) * n_active;
    for (int i = 0; i < n_active; ++i)
        if (active_mo_indices[i] != Ncore + i)
            throw PSIEXCEPTION("pack_two_electron_entries: active orbitals must be the "
                               "contiguous window [Ncore, Ncore + n_active).");
    if (!carriers.fock_A.empty() && carriers.n_active != n_active)
        throw PSIEXCEPTION("pack_two_electron_entries: carrier aggregates are not over the "
                           "active window.");

    auto Zt = std::make_shared<Matrix>("Zt", nmo, nmo);
    double** Zp = Zt->pointer(0);
    for (int r = 0; r < rot.n(); ++r) {
        const auto& pq = rot.pairs[r];
        Zp[pq.first][pq.second] = Z[r];
        Zp[pq.second][pq.first] = -Z[r];
    }

    // Factored response column: the SA weights over the global L space, the
    // response orbitals CZ = Ca Zt over the occupied window, and one symmetric
    // carrier aggregate per (L, spin), 0.5 x weight both ways.
    resp.w.assign(C_sa.size(), 0.0);
    bool any_w = false;
    for (int L : sa_cassette.microstates()) {
        resp.w[L] = C_sa[L];
        any_w = any_w || C_sa[L] != 0.0;
    }
    if (any_w) {
        resp.CY_occ = std::make_shared<Matrix>(std::string(rt_name) + " CZ_occ", nso, n_p);
        C_DGEMM('N', 'N', nso, n_p, nmo, 1.0, Ca->pointer(0)[0], nmo, Zp[0], nmo, 0.0,
                resp.CY_occ->pointer(0)[0], n_p);
        if (const SharedMatrix lag = carriers.lag_CY_occ(Ca, Ncore, 0.5)) resp.CY_occ->add(lag);
    } else {
        resp.w.clear();
        resp.CY_occ.reset();
    }
    resp.carriers.clear();
    for (int L = 0; L < carriers.n_total(); ++L) {
        for (int s = 0; s < 2; ++s) {
            if (!carriers.fock_block_nonzero(L, s)) continue;
            UV::ResponseColumn::Carrier car;
            car.L = L;
            car.spin = s;
            car.A.resize(na2);
            const double* A = carriers.fock_block(L, s);
            for (size_t k = 0; k < na2; ++k) car.A[k] = 0.5 * A[k];
            resp.carriers.push_back(std::move(car));
        }
    }

    // Channel (F): the K2c cross-Coulomb bilinears as one active tile over the
    // active window of Ca, the raw weight tensor as emitted.
    tile_W.reset();
    if (carriers.any_eri()) {
        tile_W = std::make_shared<Matrix>(std::string(rt_name) + " K2c W", static_cast<int>(na2),
                                          static_cast<int>(na2));
        std::copy(carriers.eri_W.begin(), carriers.eri_W.end(), tile_W->pointer(0)[0]);
    }
}

}  // namespace

std::string REKS::references_block(bool nac) const {
    if (!reports(3)) return "";
    // (method, reference) in the order the methods build on each other; an empty method
    // continues the one above.
    const std::string ssr44 = "Filatov, M.; Martinez, T. J.; Kim, K. S. J. Chem. Phys. 2017, 147, 064104.";
    const bool ssr = !si_cassettes_.empty();
    const bool four_orbitals = sa_cassette_.n_active_orbitals() >= 4;
    // Three or more GVB pairs in the active space (N_act / 2 >= 3): the (4,4) papers give the
    // form this run generalizes.
    const bool several_pairs = sa_cassette_.n_active_orbitals() >= 6;
    // Some cassette damped at least one coupled pair.
    bool damped = false;
    for (const auto& sir : si_results_) damped = damped || sir.stats.n_damped > 0;
    std::vector<std::pair<std::string, std::string>> refs;
    refs.emplace_back("REKS", "Filatov, M.; Shaik, S. Chem. Phys. Lett. 1999, 304, 429.");
    if (sa_cassette_.K_indices.size() >= 2)
        refs.emplace_back("SA-REKS", "Kazaryan, A.; Heuver, J.; Filatov, M. J. Phys. Chem. A 2008, 112, 12980.");
    if (four_orbitals)
        refs.emplace_back(several_pairs ? "Several GVB pairs (REKS(4,4) form)" : "REKS(4,4)",
                          "Filatov, M.; Liu, F.; Kim, K. S.; Martinez, T. J. J. Chem. Phys. 2016, 145, 244104.");
    if (ssr) {
        refs.emplace_back("SSR", "Filatov, M. J. Chem. Theory Comput. 2013, 9, 4526.");
        refs.emplace_back("", "Huix-Rotllant, M.; Filatov, M.; Gozem, S.; Schapiro, I.; Olivucci, M.; Ferre, N. "
                              "J. Chem. Theory Comput. 2013, 9, 3917.");
        if (four_orbitals)
            refs.emplace_back(several_pairs ? "SSR, several pairs (SSR(4,4) form)" : "SSR(4,4)", ssr44);
        // The B50 damping condition of the SI Hamiltonian.
        if (functional_->x_alpha() < 1.0 - 1e-10 && damped) {
            refs.emplace_back("Coupling damping (DFT)", "Eq. (B50) of " + ssr44);
            bool high_spin = false;
            for (const auto& c : si_cassettes_) high_spin = high_spin || cassette_spin2(c) > 0;
            refs.emplace_back("", std::string(high_spin ? "constants (one set for all spins) from "
                                                        : "constants from ") +
                                      "Grimme, S.; Waletzke, M. J. Chem. Phys. 1999, 111, 5645.");
        }
    }
    if (zvector_rounds_ > 0)
        refs.emplace_back("CP-REKS, gradients",
                          "Filatov, M.; Liu, F.; Martinez, T. J. J. Chem. Phys. 2017, 147, 034113.");
    if (nac)
        refs.emplace_back("NAC", "Filatov, M.; Min, S. K.; Kim, K. S. J. Chem. Theory Comput. 2018, 14, 4499.");
    if (options_.get_bool("REKS_EKT"))
        refs.emplace_back("EKT", "Filatov, M.; Lee, S.; Choi, C. H. J. Chem. Theory Comput. 2020, 16, 4489.");
    // Analysis methods whose tables this run printed.
    std::vector<std::pair<std::string, std::string>> analysis;
    auto printed = [&](PrintedAnalysis a) { return printed_analysis_[a]; };
    if (printed(kPrintedChirgwinCoulson))
        analysis.emplace_back("Chirgwin-Coulson weights",
                              "Chirgwin, B. H.; Coulson, C. A. Proc. R. Soc. London, Ser. A 1950, "
                              "201, 196.");
    if (printed(kPrintedMayer))
        analysis.emplace_back("Mayer bond index", "Mayer, I. Chem. Phys. Lett. 1983, 97, 270.");
    if (printed(kPrintedWiberg))
        analysis.emplace_back("Wiberg bond index", "Wiberg, K. B. Tetrahedron 1968, 24, 1083.");
    if (printed(kPrintedRadical)) {
        analysis.emplace_back("N_D", "Takatsuka, K.; Fueno, T.; Yamaguchi, K. Theor. Chim. Acta "
                                     "1978, 48, 175.");
        analysis.emplace_back("N_U, N_U,nl", "Head-Gordon, M. Chem. Phys. Lett. 2003, 372, 508.");
    }
    if (printed(kPrintedNto))
        analysis.emplace_back("Natural transition orbitals",
                              "Martin, R. L. J. Chem. Phys. 2003, 118, 4775.");
    if (printed(kPrintedExciton)) {
        analysis.emplace_back("Exciton descriptors",
                              "Plasser, F.; Wormit, M.; Dreuw, A. J. Chem. Phys. 2014, 141, 024106.");
        analysis.emplace_back("", "Bappler, S. A.; Plasser, F.; Wormit, M.; Dreuw, A. Phys. Rev. A "
                                  "2014, 90, 052521.");
    }
    if (printed(kPrintedFragmentCt)) {
        analysis.emplace_back("Fragment CT descriptors",
                              "Plasser, F.; Lischka, H. J. Chem. Theory Comput. 2012, 8, 2777.");
        analysis.emplace_back("", "Plasser, F. J. Chem. Phys. 2020, 152, 084108.");
    }
    if (printed(kPrintedFcd))
        analysis.emplace_back("FCD", "Voityuk, A. A.; Rosch, N. J. Chem. Phys. 2002, 117, 5607.");
    if (printed(kPrintedFed))
        analysis.emplace_back("FED", "Hsu, C.-P.; You, Z.-Q.; Chen, H.-C. J. Phys. Chem. C 2008, "
                                     "112, 1204.");
    if (printed(kPrintedEkt)) {
        analysis.emplace_back("Extended Koopmans' theorem",
                              "Smith, D. W.; Day, O. W. J. Chem. Phys. 1975, 62, 113.");
        analysis.emplace_back("", "Morrell, M. M.; Parr, R. G.; Levy, M. J. Chem. Phys. 1975, 62, "
                                  "549.");
    }
    // One line per reference, never wrapped; method column as wide as its longest name.
    int width = 0;
    for (const auto* list : {&refs, &analysis})
        for (const auto& r : *list) width = std::max(width, static_cast<int>(r.first.size()));
    std::string buf = "\n  ==> References <==\n\n";
    for (const auto& r : refs)
        reks::report::append_printf(buf, "      %-*s  %s\n", width, r.first.c_str(), r.second.c_str());
    if (!analysis.empty()) {
        buf += "\n      Analysis\n";
        for (const auto& r : analysis)
            reks::report::append_printf(buf, "      %-*s  %s\n", width, r.first.c_str(),
                                        r.second.c_str());
    }
    buf.push_back('\n');
    reks::report::append_legend(
        buf, "Primary references of the REKS/SSR methods used in this run" +
                 std::string(analysis.empty() ? "" : " and, under Analysis, of the analysis\n"
                                                     "methods whose tables were printed") +
                 " (ACS style).");
    return buf;
}

std::string REKS::response_header(const reks::studio::grad::GradDeck& deck,
                                  bool gradient_follows) const {
    if (!reports(2)) return "";
    // "S0, S4 (cassette 1); T1 (cassette 2)": the deck is cassette-ascending.
    auto join = [&](const std::vector<std::pair<int, std::string>>& items) {
        std::string out;
        for (size_t i = 0; i < items.size(); ++i) {
            const bool first = i == 0 || items[i - 1].first != items[i].first;
            if (!first) out += ", ";
            else if (i > 0) out += "; ";
            out += items[i].second;
            if (i + 1 == items.size() || items[i + 1].first != items[i].first)
                out += " (cassette " + std::to_string(items[i].first) + ")";
        }
        return out;
    };
    std::vector<std::pair<int, std::string>> states, pairs, prop_states, grad_states;
    for (const auto& tg : deck.targets) {
        const std::pair<int, std::string> item(
            tg.cassette, reks::report::state_label(cassette_spin2(si_cassettes_[tg.cassette]),
                                                   tg.root, tg.cassette));
        states.push_back(item);
        if (tg.properties) prop_states.push_back(item);
        if (gradient_follows && tg.gradient) grad_states.push_back(item);
    }
    for (const auto& pr : deck.nac_pairs) {
        const int spin2 = cassette_spin2(si_cassettes_[pr.cassette]);
        pairs.emplace_back(pr.cassette, reks::report::nac_label(spin2, pr.I, pr.J, pr.cassette));
    }
    // What the solve serves, one class per line: relaxed properties, gradients, NAC vectors.
    std::vector<std::string> serves;
    if (!prop_states.empty()) serves.push_back("relaxed properties of " + join(prop_states));
    if (!grad_states.empty()) serves.push_back("gradients of " + join(grad_states));
    if (!pairs.empty()) serves.push_back("NAC " + join(pairs));
    // "States" only when some target serves none of the above (a state read by a NAC
    // alone); "For" already names the NAC pairs.
    size_t n_served = 0;
    for (const auto& tg : deck.targets)
        if (tg.properties || (gradient_follows && tg.gradient)) ++n_served;
    std::string h;
    for (size_t i = 0; i < serves.size(); ++i)
        reks::report::append_printf(h, "    %-20s=      %s%s\n", i ? "" : "For", serves[i].c_str(),
                                    i + 1 < serves.size() ? ";" : "");
    if (serves.empty() || n_served < states.size())
        reks::report::append_printf(h, "    %-20s=      %s\n", "States", join(states).c_str());
    return h;
}

// Solves the batched CP-REKS response (cpreks::solve_targets) for the response
// deck, publishes the relaxed properties of its property targets and, when the
// gradient follows, builds one SweepTarget per swept state root, per NAC
// residual and per NAC model coupling: the shared B(Z) Lagrangian-Fock block,
// then each target's relaxed and energy-weighted AO densities plus two-electron
// response entries.
std::vector<REKS::SweepTarget> REKS::build_response_data(bool gradient_follows) {
    if (!grad_deck_built_) {
        throw PSIEXCEPTION("REKS::build_response_data: no response deck.");
    }
    if (functional_->needs_xc() && functional_->ansatz() >= 2)
        throw PSIEXCEPTION(
            "REKS::build_response_data: no analytic CP-REKS response for "
            "MGGA functionals; use dertype=0.");
    ScopedStage _ss_grd(stage_bucket(), "grad_response_data");

    // Without a following gradient only the property targets are solved.
    reks::studio::grad::GradDeck deck = grad_deck_;
    if (!gradient_follows) {
        deck.targets.erase(std::remove_if(deck.targets.begin(), deck.targets.end(),
                                          [](const reks::studio::grad::GradTarget& t) {
                                              return !t.properties;
                                          }),
                           deck.targets.end());
        deck.nac_pairs.clear();
        deck.followed = -1;
    }
    const std::string zvector_header = response_header(deck, gradient_follows);

    // (ij|kl) tiles: the compute_si() pool covers every pair the response
    // reads (its keys are a superset of call_sheet_.eri_pairs).
    const reks::ActiveEriTiles& eri_pool = active_eri_pool_;

    std::vector<int> union_K;
    for (const reks::studio::Cassette& cassette : si_cassettes_)
        union_K.insert(union_K.end(), cassette.K_indices.begin(),
                       cassette.K_indices.end());
    std::sort(union_K.begin(), union_K.end());
    union_K.erase(std::unique(union_K.begin(), union_K.end()), union_K.end());
    reks::studio::Cassette union_cassette = reks::studio::make_cassette(
        catalog_, std::move(union_K), {}, reks::studio::CassetteRole::SI);

    // Solve deck: the ordered state targets plus one transition column per
    // coupling pair (directed I -> J: bra a_I, ket a_J, dS rows weighted by
    // the ket energy E_J). The pair columns ride the same batched CG;
    // deck itself stays states-only for the sweep and publication paths, so
    // the state indices [0, n_state_targets) coincide in both.
    reks::studio::grad::GradDeck solve_deck = deck;
    for (const auto& pr : deck.nac_pairs) {
        reks::studio::grad::GradTarget tg;
        tg.cassette = pr.cassette;
        tg.root = pr.J;
        tg.c = pr.c_J;
        tg.E_m = pr.E_J;
        tg.c_bra = pr.c_I;
        solve_deck.targets.push_back(tg);
    }
    const size_t n_state_targets = deck.targets.size();

    ScopedStage _ss_gfs(stage_bucket(), "grad_fon_system");
    ScopedStage _ss_gfj(stage_bucket(), "grad_fon_jacobian");
    const auto fsys = reks::cpreks::build_fon_system(
        deck, sa_cassette_, union_cassette, sa_fons(), reel_.E_L, reks_fon_lower_,
        fon_micro_cfg_.upper_bound);
    _ss_gfj.release();
    const auto pol = reks::scf::fock_exchange_policy(reel_, *functional_, *jk_);
    const SharedMatrix& Ca = reel_.Ca_fock_transform;
    const int nmo = Ca->colspi()[0];
    const int n_active = static_cast<int>(active_mo_indices_.size());
    const auto rot =
        reks::cpreks::make_rotation_space(nmo, Ncore_, active_mo_indices_);

    // The FON side of every solve-deck target's RHS: Y, the relax multipliers
    // y1 and the relax forcing of Y's SA block.
    ScopedStage _ss_gay(stage_bucket(), "grad_assemble_Y");
    auto fon_rhs = reks::cpreks::assemble_fon_rhs(
        solve_deck, fsys, si_cassettes_, si_results_, sa_cassette_, union_cassette, reel_,
        active_mo_indices_, eri_pool, functional_->x_alpha());
    _ss_gay.release();

    // Every weighted Fock of the response is a class-row pattern over the global
    // L space: the solve-deck X assemblies give the target patterns (their y1
    // relax fold included), the book collects them with the SA and Omega
    // patterns, and the JK part reads the MO-transformed cache.
    std::vector<reks::cpreks::XResult> xrs(solve_deck.targets.size());
    ScopedStage _ss_gxd(stage_bucket(), "grad_assemble_X_deck");
    {
        // The pair term values are the cassette's: one assembly per cassette
        // over all of its targets.
        std::vector<std::vector<int>> targets_of(si_cassettes_.size());
        for (size_t t = 0; t < solve_deck.targets.size(); ++t)
            targets_of[solve_deck.targets[t].cassette].push_back(static_cast<int>(t));
        for (size_t ce = 0; ce < si_cassettes_.size(); ++ce) {
            if (targets_of[ce].empty()) continue;
            std::vector<reks::cpreks::XResult> xs = reks::cpreks::assemble_X(
                solve_deck, targets_of[ce], rot, si_cassettes_[ce], sa_cassette_,
                si_results_[ce], reel_, active_mo_indices_, functional_->x_alpha());
            for (size_t k = 0; k < targets_of[ce].size(); ++k)
                xrs[targets_of[ce][k]] = std::move(xs[k]);
        }
    }
    _ss_gxd.release();
    ScopedStage _ss_gfb(stage_bucket(), "grad_fock_book");
    reks::cpreks::FockPatternBook book = reks::cpreks::build_fock_patterns(
        fsys, sa_cassette_, union_cassette, reel_, xrs, fon_rhs);
    reks::cpreks::FockCacheMO cache =
        reks::cpreks::build_fock_cache_mo(reel_, H_, pol, Ncore_);
    // The MO Fock cache is the response's only view of the SCF's JK and XC
    // matrices; the AO Fock-build workspace behind it is dead from here on.
    reks::studio::release_fock_workspace(reel_);
    _ss_gfb.release();

    // XC part: every pattern's XC class rows are the W-weighted sums of the stored
    // MO potential rows of its microstates (SCF and compute_si sweeps, one Fock
    // snapshot); ONE grid sweep over the SA microstates gives the (1 + n_active)
    // full AO XC matrices of the SA pattern, the f_xc kernel memo of the weighted
    // SA base densities (as many keys as fit half of the free memory; the rest
    // stays with the solve workspaces) and, off the same potentials, the core rows
    // of the SA microstates, which the SCF does not hold (its iterations keep only
    // the active rows). The sweep reads the SCF collocation cache (built by the
    // driver, shared RV -> UV), still alive here.
    psi::UV::MicrostateSet set;
    const psi::UV::MicrostateSet chi_key{Ca, Ncore_, n_active, {}, {}};
    if (functional_->needs_xc()) {
        if (!uv_potential_)
            throw PSIEXCEPTION(
                "REKS::build_response_data: XC content needs the UV potential "
                "of the energy phase for the pattern sweep (none alive).");
        ScopedStage _ss_gxp(stage_bucket(), "grad_xc_patterns");
        // The window MO values on the grid, shared by this sweep (which fills it), every
        // response sweep of the solve and the gradient's XC sweep (all on this Ca and
        // window): as many blocks as fit half of the free memory, the rest formed per
        // sweep. It comes before the kernel memo: a stored MO value saves a DGEMM row of
        // 2 nlocal flops per sweep, a stored kernel value a share of one functional
        // evaluation, so its worth per byte is the higher one on any real basis.
        {
            const uint64_t mem_limit = Process::environment.get_memory();
            const uint64_t used = reks::rss_now();
            const size_t chi_budget = (mem_limit > used ? mem_limit - used : 0) / 16;
            uv_potential_->reserve_chi_cache(chi_key, chi_budget);
        }
        const int n_total = sa_cassette_.n_total_microstates();
        set.Ca = Ca;
        set.Ncore = Ncore_;
        set.nact = n_active;
        for (int L = 0; L < n_total; ++L) {
            const auto& m = sa_cassette_.microstate(L);
            std::vector<double> oa(n_active), ob(n_active);
            for (int i = 0; i < n_active; ++i) {
                oa[i] = m.alpha[i];
                ob[i] = m.beta[i];
            }
            set.occ_a.push_back(std::move(oa));
            set.occ_b.push_back(std::move(ob));
        }
        std::vector<psi::UV::FockPattern> patterns(1);
        patterns[0].W = book.W[book.sa_full];
        std::vector<char> memo_key(n_total, 0), core_rows(n_total, 0);
        for (int L : sa_cassette_.microstates()) {
            if (book.W[book.sa_full][L] != 0.0) memo_key[L] = 1;
            core_rows[L] = 1;
        }
        const uint64_t mem_limit = Process::environment.get_memory();
        const uint64_t used = reks::rss_now();
        const size_t budget = (mem_limit > used ? mem_limit - used : 0) / 16;
        psi::UV::PatternResult pr =
            uv_potential_->compute_V_microstates_patterns(set, patterns, memo_key, budget, core_rows);
        if (reports(4)) {
            const auto& s = pr.split;
            outfile->Printf(
                "  [TIME] pattern sweep (thread-summed s): prologue=%.2f strings=%.2f xc_d2=%.2f xc_d1=%.2f "
                "copy=%.2f coef=%.2f cw=%.2f ao=%.2f rows=%.2f xc_x=%.2f\n",
                s.prologue, s.strings, s.xc_d2, s.xc_d1, s.copy, s.coef, s.cw, s.ao, s.rows, s.xc_x);
        }
        book.ao_xc = std::move(pr.ao[0]);
        kernel_memo_ = pr.memo;
        for (int L : sa_cassette_.microstates()) {
            reel_.Vxc_crows_a_L[L] = pr.crows_a[L];
            reel_.Vxc_crows_b_L[L] = pr.crows_b[L];
        }
        book.rows = reks::cpreks::assemble_pattern_rows(book.W, sa_cassette_, reel_, Ncore_, Ca->colspi()[0]);
    }

    ScopedStage _ss_gen(stage_bucket(), "grad_engine");
    reks::cpreks::AEffEngine aeff(rot, fsys, sa_cassette_, reel_, pol, Ncore_,
                                  active_mo_indices_, *jk_, uv_potential_, book, cache,
                                  std::move(set));
    aeff.set_memo(kernel_memo_);
    aeff.set_stage_bucket(stage_bucket());
    // The engine holds the SA pattern's XC matrices in MO form and the book its
    // class rows; the AO matrices and the key core rows they came from are done.
    book.ao_xc.clear();
    reel_.Vxc_crows_a_L.clear();
    reel_.Vxc_crows_b_L.clear();
    _ss_gen.release();
    _ss_gfs.release();

    if (reports(4)) {
        outfile->Printf("       active orbitals: %d   nmo: %d\n", n_active, nmo);
        outfile->Printf("       active-ERI pool pairs: %d\n", eri_pool.n_pairs());
        outfile->Printf("       union SI cassette microstates (K): %zu\n",
                        union_cassette.K_indices.size());
        outfile->Printf("       FON response: n_sa = %d   n_relax = %d\n",
                        fsys.n_sa(), fsys.n_relax());
        outfile->Printf("       rotation space pairs (Z dim): %d\n", rot.n());
    }

    // SA-ensemble weights C_sa[L] over the global L space (extras included).
    const std::vector<double>& C_sa = book.W[book.sa_full];

    // Residual-NAC ingredients per coupling pair: the antisymmetric block M of the
    // ordered adiabatic transition RDM (orbital channel) and the sa-space FON
    // weight w (FON channel).
    std::vector<std::vector<double>> pair_M_active;
    std::vector<std::vector<double>> pair_w;
    pair_M_active.reserve(deck.nac_pairs.size());
    pair_w.reserve(deck.nac_pairs.size());
    if (!deck.nac_pairs.empty()) {
        ScopedStage _ss_grf(stage_bucket(), "grad_residual_fon");
        // Adiabatic 1-RDM of each NAC cassette over the states its pairs reach; the stored
        // rho_adiab is reused when its n_prop covers them.
        std::vector<int> need(si_cassettes_.size(), 0);
        for (const auto& pr : deck.nac_pairs)
            need[pr.cassette] = std::max({need[pr.cassette], pr.I + 1, pr.J + 1});
        std::vector<std::vector<double>> adiab(si_cassettes_.size());
        std::vector<int> stride(si_cassettes_.size(), 0);
        for (size_t ce = 0; ce < si_cassettes_.size(); ++ce) {
            if (need[ce] == 0) continue;
            const auto& sir = si_results_[ce];
            std::vector<double>& kept = post_si_reuse_.rho_adiab[ce];
            if (!kept.empty() && need[ce] <= sir.n_prop) {
                adiab[ce] = std::move(kept);
                stride[ce] = sir.n_prop;
            } else {
                const auto& cassette = si_cassettes_[ce];
                adiab[ce] = reks::rdm::adiabatic(reks::rdm::diabatic(reel_, cassette), cassette,
                                                 sir, need[ce]);
                stride[ce] = need[ce];
            }
        }
        for (const auto& pr : deck.nac_pairs) {
            const int ce = pr.cassette;
            const auto& cassette = si_cassettes_[ce];
            const auto& sir = si_results_[ce];
            pair_M_active.push_back(reks::rdm::residual_antisym_block(
                adiab[ce], pr.I, pr.J, stride[ce], cassette.n_active_orbitals()));
            pair_w.push_back(reks::cpreks::residual_fon_weight(
                cassette, sir, reel_.fon_state[cassette.sector()], pr.I, pr.J,
                fsys.sa));
        }
    }
    std::vector<reks::cpreks::PairResidual> pair_resids;

    // Equation names of the solver printout: one per state target, then one per NAC pair.
    std::vector<std::string> target_labels;
    for (const auto& tg : deck.targets)
        target_labels.push_back(
            reks::report::state_label(cassette_spin2(si_cassettes_[tg.cassette]), tg.root,
                                      tg.cassette) +
            " (cassette " + std::to_string(tg.cassette) + ")");
    for (const auto& pr : deck.nac_pairs)
        target_labels.push_back(reks::report::nac_label(cassette_spin2(si_cassettes_[pr.cassette]),
                                                        pr.I, pr.J, pr.cassette) +
                                " (cassette " + std::to_string(pr.cassette) + ")");

    // Every target's CP-REKS response system solved in one batched Krylov run.
    ScopedStage _ss_gst(stage_bucket(), "grad_solve_targets");
    if (uv_potential_) uv_potential_->reset_response_split();
    const auto sols = reks::cpreks::solve_targets(
        rot, fsys, aeff, std::move(xrs), std::move(fon_rhs), book, std::move(cache),
        sa_cassette_, reel_, pol, Ncore_, active_mo_indices_, pair_M_active,
        pair_w, &pair_resids, options_.get_double("REKS_CPREKS_CONV"),
        options_.get_int("REKS_CPREKS_MAXITER"), options_.get_int("PRINT"),
        reports(4) ? 1 : 0, zvector_header, target_labels);
    _ss_gst.release();
    zvector_rounds_ = sols.empty() ? 0 : sols.front().solve_rounds;
    if (reports(4) && uv_potential_) {
        const auto& s = uv_potential_->response_split();
        outfile->Printf(
            "  [TIME] response sweeps (%d calls, thread-summed s): prologue=%.2f strings=%.2f xc_eval=%.2f "
            "xc_copy=%.2f pieces=%.2f kernel=%.2f project=%.2f\n",
            s.calls, s.prologue, s.strings, s.xc_eval, s.xc_copy, s.pieces, s.kernel, s.project);
    }

    // Residual-NAC sweep inputs per coupling pair: FON-response weights,
    // residual relaxed density (channels A/C), and the antisymmetric
    // transition density for the half-derivative-overlap channel.
    std::vector<SweepTarget> residuals;
    residuals.reserve(deck.nac_pairs.size());
    if (!deck.nac_pairs.empty()) {
        ScopedStage _ss_grn(stage_bucket(), "grad_residual_nac");
        const int N_act = static_cast<int>(active_mo_indices_.size());
        const SharedMatrix C_active = reks::pop::column_block(*Ca, Ncore_, N_act);

        for (size_t pidx = 0; pidx < deck.nac_pairs.size(); ++pidx) {
            const auto& pr = deck.nac_pairs[pidx];
            const auto rdens = reks::response::build_residual_densities(
                rot, fsys, aeff, pair_resids[pidx].B, sa_cassette_, reel_,
                Ncore_, active_mo_indices_, pair_resids[pidx].z_M,
                pair_resids[pidx].zeta_n);

            SweepTarget rd;
            rd.kind = SweepKind::NacResidual;
            rd.cassette = pr.cassette;
            rd.I = pr.I;
            rd.J = pr.J;
            rd.C_eff = rdens.C_eff;
            rd.P_ao = linalg::triplet(Ca, rdens.P_zM, Ca, false, false, true);
            rd.P_ao->set_name("SI NAC residual P_zM AO");
            rd.W_ao = linalg::triplet(Ca, rdens.W_resid, Ca, false, false, true);
            rd.W_ao->set_name("SI NAC residual W_resid AO");

            // Upper triangle of M only (p < q). The half-derivative overlap
            // channel sum_{mu,nu} (C M C^T) <mu|nabla_ket nu> contracts M against
            // the RAW (asymmetric) ket half-derivative; with the full antisymmetric
            // M it would evaluate sum_{p<q} M_pq (AO_pq - AO_qp), i.e. each active
            // pair counted in BOTH orderings. The residual sum_{p<q} M_pq d_pq counts
            // each pair ONCE -- the same convention the z_M channel uses (vec(M) via
            // add_rot over p<q). Keeping only p<q here gives sum_{p<q} M_pq AO_pq.
            auto M_anti = std::make_shared<Matrix>("M_anti", N_act, N_act);
            for (int p = 0; p < N_act; ++p)
                for (int q = p + 1; q < N_act; ++q)
                    M_anti->set(p, q,
                        pair_M_active[pidx][static_cast<size_t>(p) * N_act + q]);
            rd.W_anti_ao =
                linalg::triplet(C_active, M_anti, C_active, false, false, true);
            rd.W_anti_ao->set_name("SI NAC residual W_anti AO");

            // Two-electron (Coulomb/exchange/XC) response of z_M: channel (D)
            // only (a pure orbital multiplier carries no (E)/(F) terms).
            // Supplies the two-electron cancellation that core_h(P_zM)
            // (channel A) is missing on its own.
            pack_two_electron_entries(
                Ca, C_sa, rot, pair_resids[pidx].z_M, {}, sa_cassette_, Ncore_,
                active_mo_indices_, "SI NAC residual", rd.resp, rd.tile_W);

            residuals.push_back(std::move(rd));
        }
    }

    // Relaxed properties of the property targets: P^r (AO), the dipole
    // mu = mu_nuc + tr(P^r d) and quadrupole Q = q_nuc + tr(P^r Q_ao) (AO
    // integrals with the electron charge included, origin 0), the Mulliken/Lowdin
    // charges and Mayer/Wiberg indices of P^r; with REKS_EKT the EKT on the pair
    // (W, P^r).
    struct PropertyState {
        int cassette;
        int root;
        SharedMatrix P_mo;
        SharedMatrix W_mo;
        std::array<double, 3> mu;
        std::array<double, 6> quad;
        reks::pop::Charges charges;
        reks::pop::BondIndices bonds;
    };
    std::vector<PropertyState> props;
    std::vector<SharedMatrix> ao_dipole, ao_quadrupole;
    Vector3 mu_nuc;
    SharedVector q_nuc;
    const std::vector<double> Z = nuclear_charges(*molecule_);
    if (deck.has_properties()) {
        ao_dipole = std::move(post_si_reuse_.ao_dipole);
        ao_quadrupole = std::move(post_si_reuse_.ao_quadrupole);
        if (ao_dipole.empty()) {
            auto mints = std::make_shared<MintsHelper>(basisset_);
            ao_dipole = mints->ao_dipole();
            ao_quadrupole = mints->ao_quadrupole();
        }
        mu_nuc = molecule_->nuclear_dipole();
        q_nuc = QuadrupoleInt::nuclear_contribution(molecule_, Vector3(0.0, 0.0, 0.0));
    }

    std::vector<SweepTarget> out;
    ScopedStage _ss_gax(stage_bucket(), "grad_assemble_X");
    for (size_t t = 0; t < deck.targets.size(); ++t) {
        const auto& tg = deck.targets[t];
        const auto& sol = sols[t];
        const auto dens = reks::response::build_target_densities(
            rot, fsys, aeff, sol, sol.B, si_cassettes_[tg.cassette], sa_cassette_,
            union_cassette, reel_, Ncore_, active_mo_indices_);

        SweepTarget d;
        d.kind = SweepKind::State;
        d.cassette = tg.cassette;
        d.root = tg.root;
        d.followed = (static_cast<int>(t) == deck.followed);
        d.E = tg.E_m;
        d.C_eff = dens.C_eff;
        d.P_ao = linalg::triplet(Ca, dens.P_relax, Ca, false, false, true);
        d.P_ao->set_name("SI P_relax AO");

        if (tg.properties) {
            auto root_name = [&](const std::string& what) {
                return "SSR ROOT " + std::to_string(tg.root) + " " + what + " CASSETTE " +
                       std::to_string(tg.cassette);
            };
            PropertyState ps{tg.cassette, tg.root, dens.P_relax, dens.W_ew, {}, {}, {}, {}};
            auto mu = std::make_shared<Matrix>("SI Relaxed Dipole", 1, 3);
            for (int k = 0; k < 3; ++k) {
                ps.mu[k] = mu_nuc[k] + d.P_ao->vector_dot(ao_dipole[k]);
                mu->set(0, 0, k, ps.mu[k]);
            }
            set_array_variable(root_name("RELAXED DIPOLE"), mu);
            set_array_variable(root_name("RELAXED DENSITY"), d.P_ao);
            const int n_atom = molecule_->natom();
            auto q = std::make_shared<Matrix>("SI Relaxed Quadrupoles", 1, 6);
            for (int c = 0; c < 6; ++c) {
                ps.quad[c] = q_nuc->get(c) + d.P_ao->vector_dot(ao_quadrupole[c]);
                q->set(0, 0, c, ps.quad[c]);
            }
            const auto views = reks::pop::ao_views(*S_, *S_half_, *d.P_ao);
            ps.charges = reks::pop::charges(views, atom_to_ao_, Z);
            ps.bonds = reks::pop::bond_indices(views, ao2atom_, n_atom);
            auto publish = [&](const std::string& what, const std::vector<double>& v, int nrow,
                               int ncol) {
                set_array_variable(root_name(what),
                                   flat_matrix(root_name(what), v.data(), nrow, ncol));
            };
            set_array_variable(root_name("RELAXED QUADRUPOLES"), q);
            publish("RELAXED MULLIKEN CHARGES", ps.charges.mulliken, 1, n_atom);
            publish("RELAXED LOWDIN CHARGES", ps.charges.lowdin, 1, n_atom);
            publish("RELAXED MAYER INDICES", ps.bonds.mayer, n_atom, n_atom);
            publish("RELAXED WIBERG LOWDIN INDICES", ps.bonds.wiberg, n_atom, n_atom);
            props.push_back(std::move(ps));
        }

        if (reports(4)) {
            double z2 = 0.0;
            for (double z : sol.Z) z2 += z * z;
            const int c_nz = static_cast<int>(std::count_if(
                d.C_eff.begin(), d.C_eff.end(),
                [](double w) { return std::abs(w) > 1e-14; }));
            outfile->Printf(
                "       response root %d: |Z| = %.3e  C_eff nonzero = %d  "
                "|P_relax| = %.3e  |W_ew| = %.3e\n",
                tg.root, std::sqrt(z2), c_nz, dens.P_relax->absmax(),
                dens.W_ew->absmax());
            outfile->Printf(
                "                       tr(P_relax . S) = %.10f  (N_e = %d)\n",
                d.P_ao->vector_dot(S_), nalpha_ + nbeta_);
        }
        if (reports(5)) {
            dens.P_relax->print();
            dens.W_ew->print();
        }

        if (!gradient_follows || !tg.swept()) continue;
        d.W_ao = linalg::triplet(Ca, dens.W_ew, Ca, false, false, true);
        d.W_ao->set_name("SI W_ew AO");
        pack_two_electron_entries(
            Ca, C_sa, rot, sol.Z, sol.carriers, sa_cassette_,
            Ncore_, active_mo_indices_, "SI", d.resp, d.tile_W);

        out.push_back(std::move(d));
    }
    _ss_gax.release();

    // Dipole, quadrupole and charge tables per cassette; props is built in target order,
    // so rows sharing a cassette id are contiguous. The relaxed bond indices are
    // published only: P^r is not the density of a wavefunction.
    for (size_t i = 0; i < props.size() && reports(2); ++i) {
        const int ce = props[i].cassette;
        if (i > 0 && props[i - 1].cassette == ce) continue;
        size_t i_end = i;
        while (i_end < props.size() && props[i_end].cassette == ce) ++i_end;
        const reks::studio::Cassette& cassette = si_cassettes_[ce];
        const int spin2 = cassette_spin2(cassette);
        auto lab = [&](size_t j) { return reks::report::state_label(spin2, props[j].root, ce); };
        int lab_w = 0;
        for (size_t j = i; j < i_end; ++j) lab_w = std::max(lab_w, static_cast<int>(lab(j).size()));
        std::string buf;
        auto put = [&](const char* fmt, auto... args) { reks::report::append_printf(buf, fmt, args...); };

        put("\n  ==> Relaxed properties, cassette %d <==\n", ce);

        // Row = label (w) + 5 x 13.
        const int w_mu = std::max(8, lab_w + 2);
        std::string rule = reks::report::table_rule(w_mu + 5 * 13);
        reks::report::append_subsection(buf, cassette_title(cassette, "Dipole moment (relaxed density matrix P^r)"));
        put("      %-*s%13s%13s%13s%13s%13s\n", w_mu, "State", "mu_x [e a0]", "mu_y [e a0]",
            "mu_z [e a0]", "|mu| [e a0]", "|mu| [D]");
        buf.append(rule);
        for (size_t j = i; j < i_end; ++j) {
            const auto& m = props[j].mu;
            const double norm = std::sqrt(m[0] * m[0] + m[1] * m[1] + m[2] * m[2]);
            put("      %-*s%13.6f%13.6f%13.6f%13.6f%13.6f\n", w_mu, lab(j).c_str(), m[0], m[1],
                m[2], norm, norm * pc_dipmom_au2debye);
        }
        buf.append(rule);
        reks::report::append_legend(buf, "Dipole moment of each state with orbital relaxation, mu = -dE/d(field).");

        // Row = state label (w) + tensor label (10) + 6 x 12.
        const int w_q = std::max(6, lab_w + 2);
        rule = reks::report::table_rule(w_q + 10 + 6 * 12);
        reks::report::append_subsection(
            buf, cassette_title(cassette, "Quadrupole moment (relaxed density matrix P^r)"));
        put("      %-*s%12s%12s%12s%12s%12s%12s\n", w_q + 10, "State", "xx", "xy", "xz", "yy", "yz",
            "zz");
        buf.append(rule);
        for (size_t j = i; j < i_end; ++j) {
            const auto& q = props[j].quad;
            const auto t = traceless(q);
            put("      %-*s%-10s%12.6f%12.6f%12.6f%12.6f%12.6f%12.6f\n", w_q, lab(j).c_str(),
                "Q_ij", q[0], q[1], q[2], q[3], q[4], q[5]);
            put("      %-*s%-10s%12.6f%12.6f%12.6f%12.6f%12.6f%12.6f\n", w_q, "", "Q_tl_ij", t[0],
                t[1], t[2], t[3], t[4], t[5]);
        }
        buf.append(rule);
        reks::report::append_legend(buf, "Quadrupole moment of each state with orbital relaxation (e a0^2). Q_ij = full Cartesian\n"
                                         "tensor (nuclei + electrons); Q_tl = traceless part, Q_tl_ij = Q_ij - tr(Q)/3 delta_ij.");

        reks::report::append_subsection(buf,
                                        cassette_title(cassette, "Atomic charges (relaxed density matrix P^r)"));
        std::vector<std::string> head;
        for (size_t j = i; j < i_end; ++j) head.push_back(lab(j));
        const std::vector<std::string> atom = atom_labels(*molecule_);
        for (const bool lowdin : {false, true}) {
            if (lowdin) buf.push_back('\n');
            put("      %s\n", lowdin ? "Lowdin" : "Mulliken");
            reks::report::append_value_table(buf, "Atom", atom, head, [&](int A, int c) {
                const auto& q = props[i + static_cast<size_t>(c)].charges;
                return lowdin ? q.lowdin[A] : q.mulliken[A];
            });
        }
        print_text(buf);
    }
    // EKT-SSR of each property state on its own energy-derivative pair (W~, D);
    // Filatov, M. et al. J. Chem. Theory Comput. 2020, 16, 4489, Eq. 15-16.
    if (options_.get_bool("REKS_EKT")) {
        const std::vector<std::string> ekt_mo_labels = mo_labels();
        // Reference of the cation scale: the lowest state of the first printed cassette.
        const int K_ref = si_print_order_.front();
        const double E_ref = si_results_[K_ref].energies.front();
        const std::string ref_label =
            reks::report::state_label(cassette_spin2(si_cassettes_[K_ref]), 0, K_ref);
        std::vector<reks::ekt::EktState> section;
        reks::rdm::DiabaticRdm rho_diab;
        for (size_t i = 0; i < props.size(); ++i) {
            const auto& ps = props[i];
            const auto& cassette = si_cassettes_[ps.cassette];
            if (i > 0 && props[i - 1].cassette != ps.cassette) rho_diab = {};
            if ((i == 0 || props[i - 1].cassette != ps.cassette) && reports(2))
                outfile->Printf(
                    "\n  ==> Ionization energies (EKT) and Dyson orbitals, cassette %d <==\n\n",
                    ps.cassette);
            const std::string tail =
                " ROOT " + std::to_string(ps.root) + " CASSETTE " + std::to_string(ps.cassette);
            section.push_back(publish_ekt(
                ps.W_mo, ps.P_mo, cassette.sector(),
                reks::report::state_label(cassette_spin2(cassette), ps.root, ps.cassette),
                [&](const std::string& what) { return "SSR " + what + tail; }));
            section.back().mo_occ = state_mo_occupations(ps.cassette, ps.root, ps.P_mo->rowdim(0), rho_diab);
            section.back().E_rel = si_results_[ps.cassette].energies[ps.root] - E_ref;
            if (i + 1 == props.size() || props[i + 1].cassette != ps.cassette) {
                reks::ekt::print_section(section, ekt_mo_labels, "P^r", active_mo_indices_,
                                         ref_label, functional_->needs_xc());
                section.clear();
                if (reports(2)) mark_printed(kPrintedEkt);
            }
        }
    }

    // Residuals ride behind the states: the sweep publishes each pair's
    // residual before its model composes d_full = model + residual.
    for (auto& rd : residuals) out.push_back(std::move(rd));

    // MODEL-NAC per coupling pair: the bilinear transition-density channels of
    // the Hellmann-Feynman coupling N_IJ = a_I^T (dH - E_J dS) a_J. sol/dens
    // come from this pair's transition column sols[n_state_targets + pidx]
    // (bra a_I, ket a_J, E_J baked in); the sweep scales by 1 / (E_J - E_I).
    ScopedStage _ss_gmn(deck.nac_pairs.empty() ? nullptr : stage_bucket(),
                        "grad_model_nac");
    for (size_t pidx = 0; pidx < deck.nac_pairs.size(); ++pidx) {
        const auto& pr = deck.nac_pairs[pidx];
        const size_t ti = n_state_targets + pidx;
        const auto& tg = solve_deck.targets[ti];
        const auto& sol = sols[ti];
        const auto dens = reks::response::build_target_densities(
            rot, fsys, aeff, sol, sol.B, si_cassettes_[tg.cassette], sa_cassette_,
            union_cassette, reel_, Ncore_, active_mo_indices_);

        SweepTarget m;
        m.kind = SweepKind::NacModel;
        m.cassette = pr.cassette;
        m.I = pr.I;
        m.J = pr.J;
        m.scale = 1.0 / (pr.E_J - pr.E_I);
        m.C_eff = dens.C_eff;
        m.P_ao = linalg::triplet(Ca, dens.P_relax, Ca, false, false, true);
        m.P_ao->set_name("SI NAC model P_relax AO");
        m.W_ao = linalg::triplet(Ca, dens.W_ew, Ca, false, false, true);
        m.W_ao->set_name("SI NAC model W_ew AO");

        pack_two_electron_entries(
            Ca, C_sa, rot, sol.Z, sol.carriers, sa_cassette_,
            Ncore_, active_mo_indices_, "SI NAC model", m.resp, m.tile_W);

        out.push_back(std::move(m));
    }

    return out;
}

reks::ActiveEriTiles REKS::compute_active_mo_eri(
    const std::vector<int>& active_mo_indices,
    const std::vector<std::pair<int,int>>& rank1_pairs,
    reks::StageBucket* stage_bucket) {
    const int N = static_cast<int>(active_mo_indices.size());
    if (N == 0 || rank1_pairs.empty()) {
        return reks::ActiveEriTiles(N, {});
    }

    // Validate canonical sorted unique input (codegen invariant).
    for (size_t p = 0; p < rank1_pairs.size(); ++p) {
        const auto& kv = rank1_pairs[p];
        if (kv.first < 0 || kv.second < kv.first || kv.second >= N) {
            throw PSIEXCEPTION(
                "compute_active_mo_eri: pair (" + std::to_string(kv.first) + "," +
                std::to_string(kv.second) + ") out of range for N=" + std::to_string(N));
        }
        if (p > 0 && !(rank1_pairs[p - 1] < kv)) {
            throw PSIEXCEPTION(
                "compute_active_mo_eri: pairs must be canonical (k<=l) and "
                "lexicographically strictly sorted; got duplicate or unsorted entry");
        }
    }

    // Active-space MO ERI tiles tile(k,l)[i][j] = (ij|kl). With a DF backend's plain
    // tensor: B^Q_ab = sum_mn C_ma C_nb B^Q_mn from one streamed half transform over the N
    // active columns (the fitting metric is folded into the stored tensor), then
    // (ij|kl) = sum_Q B^Q_ij B^Q_kl. Otherwise a pair-driven J pass: for each canonical
    // pair (k<=l) the rank-1 densities c_k (k == l) or u_+ = (c_k+c_l)/sqrt(2),
    // u_- = (c_l-c_k)/sqrt(2) (k < l), all pairs in one jk_->compute() call, with
    // R(u) = C_active^T J(u) C_active and tile(k,l) = R(u) if k==l, else (R(u_+) - R(u_-))/2.
    timer_on("REKS: compute_active_mo_eri");
    reks::ActiveEriTiles result(N, rank1_pairs);

    const int nso = Ca_->rowspi()[0];

    // Same MOs used to build F_MO and Lagrangians.
    auto C_source = reel_.Ca_fock_transform ? reel_.Ca_fock_transform : Ca_;
    auto C_active = std::make_shared<Matrix>("C_active", nso, N);
    for (int i = 0; i < N; ++i) {
        const int mo = active_mo_indices[i];
        for (int mu = 0; mu < nso; ++mu) {
            C_active->set(mu, i, C_source->get(mu, mo));
        }
    }
    double** Ca = C_active->pointer();

    // Every DF backend (MemDFJK, DiskDFJK in core or on disk, CDJK) holds the plain tensor;
    // PK and direct expose none: they take the J pass.
    if (auto src = reks::scf::half_transform_source(*jk_, false)) {
        timer_on("REKS: jk_compute (active_eri)");
        ScopedStage _ss_df(reports(4) ? stage_bucket : nullptr, "jk_compute_active_eri");
        const size_t naux = src->naux;
        const size_t NN = static_cast<size_t>(N) * N;
        std::vector<double> Bab(naux * NN, 0.0);
        // The half transform streams over Q blocks sized to fit this buffer (H, AO rows and the
        // threads' rows of the space): the whole nso x N x naux H when it is within 2^24
        // doubles (128 MiB), else that cap, and never less than one auxiliary shell's worth.
        std::vector<double> H(std::min(src->need(N, naux),
                                       std::max<size_t>(1ull << 24, src->need(N, src->min_rows))));
        src->run({{reks::scf::PassTensor::Plain, C_active}}, H.data(), H.size(), [&](size_t Q0, size_t nQ, double* Hb) {
            // Column a of H[n][a][q] is (nso x nQ) at row stride N*nQ; contracted with
            // C_active(n,b): B^{Q0+q}_ab = sum_n H[n][a][q] C[n][b], row stride N*N.
            for (int a = 0; a < N; ++a)
                C_DGEMM('T', 'N', static_cast<int>(nQ), N, nso, 1.0, Hb + static_cast<size_t>(a) * nQ,
                        static_cast<int>(N * nQ), Ca[0], N, 0.0, Bab.data() + Q0 * NN + static_cast<size_t>(a) * N,
                        static_cast<int>(NN));
        });
        std::vector<double> G(NN * NN, 0.0);
        C_DGEMM('T', 'N', static_cast<int>(NN), static_cast<int>(NN), static_cast<int>(naux), 1.0, Bab.data(),
                static_cast<int>(NN), Bab.data(), static_cast<int>(NN), 0.0, G.data(), static_cast<int>(NN));
        for (const auto& kv : rank1_pairs) {
            double* tile = result.tile_data(kv.first, kv.second);
            const size_t kl = static_cast<size_t>(kv.first) * N + kv.second;
            for (size_t ij = 0; ij < NN; ++ij) tile[ij] = G[ij * NN + kl];
        }
        timer_off("REKS: jk_compute (active_eri)");
        timer_off("REKS: compute_active_mo_eri");
        return result;
    }

    // slot_meta tags each column's role (diag/plus/minus) for the tile-fill step below.
    enum SlotKind { Diag, Plus, Minus };
    struct SlotMeta { SlotKind kind; int k, l; };

    std::vector<SharedMatrix> col_alpha;
    col_alpha.reserve(rank1_pairs.size() * 2);
    std::vector<SlotMeta> slot_meta;
    slot_meta.reserve(rank1_pairs.size() * 2);

    const double inv_sqrt2 = 1.0 / std::sqrt(2.0);
    for (const auto& kv : rank1_pairs) {
        const int k = kv.first;
        const int l = kv.second;
        if (k == l) {
            auto col = std::make_shared<Matrix>("u_diag", nso, 1);
            double* up = col->pointer()[0];
            for (int mu = 0; mu < nso; ++mu) up[mu] = Ca[mu][k];
            col_alpha.push_back(col);
            slot_meta.push_back({Diag, k, l});
        } else {
            auto cp = std::make_shared<Matrix>("u_plus",  nso, 1);
            auto cm = std::make_shared<Matrix>("u_minus", nso, 1);
            double* p_plus  = cp->pointer()[0];
            double* p_minus = cm->pointer()[0];
            for (int mu = 0; mu < nso; ++mu) {
                p_plus [mu] = inv_sqrt2 * (Ca[mu][k] + Ca[mu][l]);
                p_minus[mu] = inv_sqrt2 * (Ca[mu][l] - Ca[mu][k]);
            }
            col_alpha.push_back(cp);
            slot_meta.push_back({Plus,  k, l});
            col_alpha.push_back(cm);
            slot_meta.push_back({Minus, k, l});
        }
    }

    // Push to C_left only -> JK runs lr_symmetric_=true.
    const bool prev_do_K = jk_->get_do_K();
    const bool prev_do_wK = jk_->get_do_wK();

    auto& C_left  = jk_->C_left();
    auto& C_right = jk_->C_right();
    C_left.clear();
    C_right.clear();
    for (const auto& cm : col_alpha) C_left.push_back(cm);

    jk_->set_do_J(true);
    jk_->set_do_K(false);
    jk_->set_do_wK(false);
    {
        timer_on("REKS: jk_compute (active_eri)");
        ScopedStage _ss_jk(reports(4) ? stage_bucket : nullptr, "jk_compute_active_eri");
        jk_->compute();
        timer_off("REKS: jk_compute (active_eri)");
    }

    const std::vector<SharedMatrix>& Jvec = jk_->J();

    auto Tmp = std::make_shared<Matrix>("Tmp", nso, N);
    auto Tij = std::make_shared<Matrix>("Tij", N,   N);

    auto compute_T_alpha = [&](size_t alpha, double** Rij) {
        Tmp->gemm(false, false, 1.0, Jvec[alpha], C_active, 0.0);
        Tij->gemm(true,  false, 1.0, C_active,    Tmp,      0.0);
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                Rij[i][j] = Tij->get(i, j);
    };

    auto Rplus_buf  = std::make_shared<Matrix>("Rij+", N, N);
    auto Rminus_buf = std::make_shared<Matrix>("Rij-", N, N);
    double** Rp = Rplus_buf->pointer();
    double** Rm = Rminus_buf->pointer();

    // slot_meta order: each off-diag pair emits Plus then Minus contiguously.
    for (size_t alpha = 0; alpha < slot_meta.size(); ++alpha) {
        const SlotMeta& sm = slot_meta[alpha];
        if (sm.kind == Diag) {
            compute_T_alpha(alpha, Rp);
            double* tile = result.tile_data(sm.k, sm.l);
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j)
                    tile[static_cast<size_t>(i) * N + j] = Rp[i][j];
        } else if (sm.kind == Plus) {
            compute_T_alpha(alpha, Rp);
            // Defer write until paired Minus is available (next slot).
        } else {  // Minus
            compute_T_alpha(alpha, Rm);
            double* tile = result.tile_data(sm.k, sm.l);
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j)
                    tile[static_cast<size_t>(i) * N + j] = 0.5 * (Rp[i][j] - Rm[i][j]);
        }
    }

    C_left.clear();
    C_right.clear();
    jk_->set_do_K(prev_do_K);
    jk_->set_do_wK(prev_do_wK);
    timer_off("REKS: compute_active_mo_eri");

    return result;
}

std::vector<double> REKS::compute_active_xc_hessian(reks::StageBucket* stage_bucket) {
    const int n_act = static_cast<int>(active_mo_indices_.size());
    const int n_rot = n_act * (n_act - 1) / 2;
    if (!functional_->needs_xc() || n_rot == 0) return {};
    if (!uv_potential_)
        throw PSIEXCEPTION(
            "compute_active_xc_hessian: the functional carries XC but no UV potential is alive.");
    for (int i = 0; i < n_act; ++i)
        if (active_mo_indices_[i] != Ncore_ + i)
            throw PSIEXCEPTION(
                "compute_active_xc_hessian: active MOs must be contiguous after the core "
                "(active_mo[" + std::to_string(i) + "]=" + std::to_string(active_mo_indices_[i]) +
                ", expected " + std::to_string(Ncore_ + i) + ").");
    timer_on("REKS: compute_active_xc_hessian");
    ScopedStage _ss(stage_bucket, "xc_hessian_aa");

    // Same MOs used to build F_MO and the ERI tiles.
    const SharedMatrix Ca = reel_.Ca_fock_transform ? reel_.Ca_fock_transform : Ca_;
    const int nso = Ca->rowspi()[0];
    const int n_p = Ncore_ + n_act;
    double** Cp = Ca->pointer(0);

    // The SA microstates as the kernel's base densities; every other global L has
    // weight zero and is never visited.
    const int n_total = sa_cassette_.n_total_microstates();
    psi::UV::MicrostateSet set;
    set.Ca = Ca;
    set.Ncore = Ncore_;
    set.nact = n_act;
    set.occ_a.reserve(n_total);
    set.occ_b.reserve(n_total);
    for (int L = 0; L < n_total; ++L) {
        const auto& m = sa_cassette_.microstate(L);
        set.occ_a.emplace_back(m.alpha.begin(), m.alpha.begin() + n_act);
        set.occ_b.emplace_back(m.beta.begin(), m.beta.begin() + n_act);
    }
    std::vector<double> w(n_total, 0.0);
    for (int L : sa_cassette_.microstates()) w[L] = reel_.C_L[L];

    // One response column per rotation (p,q): CY = Ca K_pq over the occupied window,
    // K_pq[ap][aq] = +1, so column ap = -phi_q and column aq = +phi_p; the sweep forms
    // the (L, s) trial densities C_L (CY N^s_L Ca_occ^T + transpose).
    std::vector<psi::UV::ResponseColumn> cols(n_rot);
    {
        int r = 0;
        for (int p = 0; p < n_act; ++p) {
            for (int q = p + 1; q < n_act; ++q, ++r) {
                cols[r].w = w;
                cols[r].CY_occ = std::make_shared<Matrix>("CY", nso, n_p);
                double** CY = cols[r].CY_occ->pointer(0);
                const int ap = active_mo_indices_[p];
                const int aq = active_mo_indices_[q];
                for (int mu = 0; mu < nso; ++mu) {
                    CY[mu][Ncore_ + p] = -Cp[mu][aq];
                    CY[mu][Ncore_ + q] = Cp[mu][ap];
                }
            }
        }
    }
    // Windowed to {Ncore_, n_act}: CY_occ's core columns are zero and only active
    // rows are read below, so rows[c] row i is active MO i (no core row offset).
    std::vector<SharedMatrix> rows;
    uv_potential_->compute_Vx_microstates_mo(set, cols, nullptr, rows, {Ncore_, n_act});

    // H_xc[(ij),(pq)] = -2 (R^{(pq)}_ij - R^{(pq)}_ji) with R the occupation-weighted
    // active rows of the kernel response, then symmetrized over the two rotations.
    std::vector<double> H(static_cast<size_t>(n_rot) * n_rot, 0.0);
    {
        int r2 = 0;
        for (int p = 0; p < n_act; ++p) {
            for (int q = p + 1; q < n_act; ++q, ++r2) {
                double** R = rows[r2]->pointer(0);
                int r1 = 0;
                for (int i = 0; i < n_act; ++i) {
                    for (int j = i + 1; j < n_act; ++j, ++r1) {
                        const double Rij = R[i][active_mo_indices_[j]];
                        const double Rji = R[j][active_mo_indices_[i]];
                        H[static_cast<size_t>(r1) * n_rot + r2] = -2.0 * (Rij - Rji);
                    }
                }
            }
        }
    }
    // The raw block is symmetric when the kernel response is variationally
    // consistent; its asymmetry localizes a defective kernel term.
    if (reports(4) && n_rot <= reks::report::kTrahHessianReportDim) {
        double asym = 0.0;
        for (int r1 = 0; r1 < n_rot; ++r1)
            for (int r2 = r1 + 1; r2 < n_rot; ++r2)
                asym = std::max(asym, std::abs(H[static_cast<size_t>(r1) * n_rot + r2] -
                                               H[static_cast<size_t>(r2) * n_rot + r1]));
        outfile->Printf("  [TRAH] iter=%d H_xc raw: max|H - H^T| = %.3e\n", iteration_, asym);
        for (int r1 = 0; r1 < n_rot; ++r1) {
            outfile->Printf("  [TRAH] iter=%d H_xc raw:", iteration_);
            for (int r2 = 0; r2 < n_rot; ++r2)
                outfile->Printf(" %.16e", H[static_cast<size_t>(r1) * n_rot + r2]);
            outfile->Printf("\n");
        }
    }
    for (int r1 = 0; r1 < n_rot; ++r1)
        for (int r2 = r1 + 1; r2 < n_rot; ++r2) {
            const double s = 0.5 * (H[static_cast<size_t>(r1) * n_rot + r2] + H[static_cast<size_t>(r2) * n_rot + r1]);
            H[static_cast<size_t>(r1) * n_rot + r2] = s;
            H[static_cast<size_t>(r2) * n_rot + r1] = s;
        }

    timer_off("REKS: compute_active_xc_hessian");
    return H;
}

void REKS::compute_gamma_vectors(std::vector<double>& gamma_aa,
                                 std::vector<double>& gamma_ca) const {
    const int n_act = static_cast<int>(active_mo_indices_.size());
    const int n_p = reel_.slot_diag_stride;

    // J(p,k) = (pp|kk), K(p,k) = (pk|pk) over the core+active MOs p and the active k:
    // MO-diagonal slices of the J_act/K_act Fock slots (reks_reel.h), or, for a
    // functional without exact exchange on a DF backend, the pair exchange read off the
    // backend's half transform (reel_.pair_k).
    const bool pair_from_slots = reel_.slot_diag_K >= 0;
    if (!pair_from_slots && reel_.pair_k.empty())
        throw PSIEXCEPTION(
            "compute_gamma_vectors: no plain (pk|pk) available. A wcombine JK folds "
            "exact exchange into wK, leaving no K to read; set WCOMBINE false.");
    if (n_p != Ncore_ + n_act)
        throw PSIEXCEPTION(
            "compute_gamma_vectors: the SA Fock MO transform formed no curvature this "
            "iteration, so no slot diagonals cover the core+active MOs.");
    auto J_pk = [&](int p, int k) {
        return reel_.slot_diag[static_cast<size_t>(reel_.slot_diag_J + k) * n_p + p];
    };
    auto K_pk = [&](int p, int k) {
        return pair_from_slots ? reel_.slot_diag[static_cast<size_t>(reel_.slot_diag_K + k) * n_p + p]
                               : reel_.pair_k[static_cast<size_t>(k) * reel_.pair_k_stride + p];
    };

    // loc < Ncore -> core (1,1); else active occupations.
    auto get_occ = [&](int L, int loc) -> std::pair<int, int> {
        if (loc < Ncore_) return {1, 1};
        int act = loc - Ncore_;
        return {sa_cassette_.microstate(L).alpha[act], sa_cassette_.microstate(L).beta[act]};
    };

    // Diagonal of the 2e orbital Hessian on the pair (i,j), SA-averaged over the
    // microstates with weight C_L. Setting r2 = r1 in A2e (reks_gradient_engine.h)
    // collapses its ERIs onto the pair quantities held here, (ij|ij) = K_ij and
    // (ii|jj) = J_ij, so with dna = na_i - na_j and dnb = nb_i - nb_j:
    //   coul = K_ij,  exch = x_alpha (J_ij + K_ij) / 2
    //   gamma_ij = 2 sum_L C_L [ (dna^2 + dnb^2)(coul - exch) + 2 dna dnb coul ]
    // coul carries full weight for every functional; exact exchange enters the energy
    // at x_alpha and leaves the curvature scaled the same way. Not represented: the
    // erf-attenuated exchange of a range-separated functional (no (pp|kk)_omega slot),
    // and the XC kernel -- the same limits A2e itself carries.
    const double x_alpha = functional_ ? functional_->x_alpha() : 1.0;
    auto compute_gamma = [&](int i_loc, int j_loc, double J_ij, double K_ij) -> double {
        const double coul = K_ij;
        const double exch = 0.5 * x_alpha * (J_ij + K_ij);
        double h2e = 0.0;

        for (int L : sa_cassette_.microstates()) {
            const double CL = reel_.C_L[L];
            if (std::abs(CL) < 1e-14) continue;

            auto [na_i, nb_i] = get_occ(L, i_loc);
            auto [na_j, nb_j] = get_occ(L, j_loc);
            const double dna = na_i - na_j;
            const double dnb = nb_i - nb_j;

            h2e += CL * ((dna * dna + dnb * dnb) * (coul - exch) + 2.0 * dna * dnb * coul);
        }

        return 2.0 * h2e;
    };

    int n_rot_aa = n_act * (n_act - 1) / 2;
    gamma_aa.resize(n_rot_aa);
    {
        int idx = 0;
        for (int i = 0; i < n_act; ++i) {
            for (int j = i + 1; j < n_act; ++j) {
                gamma_aa[idx++] = compute_gamma(Ncore_ + i, Ncore_ + j,
                                                J_pk(Ncore_ + i, j), K_pk(Ncore_ + i, j));
            }
        }
    }

    // Core orbitals carry (na, nb) = (1, 1) in every microstate, so the SA-averaged
    // coefficients of a core-active pair depend on the active index alone: one core row
    // fixes them for all of them, and only the pair ERIs vary with c.
    gamma_ca.resize(Ncore_ * n_act);
    if (Ncore_ > 0) {
        for (int k = 0; k < n_act; ++k) {
            const double g_J = compute_gamma(0, Ncore_ + k, 1.0, 0.0);
            const double g_K = compute_gamma(0, Ncore_ + k, 0.0, 1.0);
            for (int c = 0; c < Ncore_; ++c)
                gamma_ca[c * n_act + k] = g_J * J_pk(c, k) + g_K * K_pk(c, k);
        }
    }

    if (reports(5)) {
        outfile->Printf("  [GVB-DIIS] iter=%d gamma_aa (%d pairs):", iteration_, n_rot_aa);
        for (int i = 0; i < n_rot_aa; ++i) outfile->Printf(" %.6f", gamma_aa[i]);
        outfile->Printf("\n");
        if (Ncore_ > 0) {
            outfile->Printf("  [GVB-DIIS] iter=%d gamma_ca (%d pairs): min=%.6f max=%.6f\n", iteration_, Ncore_ * n_act,
                            *std::min_element(gamma_ca.begin(), gamma_ca.end()),
                            *std::max_element(gamma_ca.begin(), gamma_ca.end()));
        }
    }
}

void REKS::compute_sa_energies() {
    timer_on("REKS: compute_sa_energies");
    ScopedStage _ss_csae(reports(4) ? &scf_iter_times_ : nullptr, "compute_sa_energies");
    // E_L = tr(Da H) + tr(Db H) + 1/2 [tr(Da Fa) + tr(Db Fb) - E_1e] + E_nuc
    //       + (E_xc - 1/2 tr(D V_xc))   (DFT correction)

    double E_nuc = nuclearrep_;
    bool needs_xc = functional_->needs_xc();
    double alpha = functional_->x_alpha();

    if (reports(5)) {
        outfile->Printf("\n  Microstate energy computation:\n");
        outfile->Printf("  E_nuc = %.10f, needs_xc = %d, alpha = %.4f\n", E_nuc, needs_xc, alpha);
    }

    // alpha_idx/beta_idx (from base_idx) key the base-density scalar table;
    // E_Fa_L/E_Fb_L, reel_.E_L and the XC scalars are indexed directly by L.
    const bool apply_xc = needs_xc && uv_potential_;
    for (int L : sa_cassette_.microstates()) {
        const int alpha_idx = base_idx(L, /*alpha=*/true);
        const int beta_idx  = base_idx(L, /*alpha=*/false);
        const auto e = reks::scf::microstate_energy(
            reel_, L, alpha_idx, beta_idx, E_nuc, apply_xc);
        reel_.E_L[L] = e.total;

        if (apply_xc && reports(5)) {
            const double tr_D_Vxc = reel_.tr_D_Vxc_a_L[L] + reel_.tr_D_Vxc_b_L[L];
            outfile->Printf("  L=%d: E_1e=%.10f, E_2e=%.10f, E_nuc=%.10f\n", L, e.E_1e, e.E_2e, E_nuc);
            outfile->Printf("        E_L(before XC)=%.10f\n", e.E_1e + e.E_2e + E_nuc);
            outfile->Printf("        E_xc=%.10f, tr(D*Vxc)=%.10f, 0.5*tr=%.10f\n", reel_.E_xc_L[L], tr_D_Vxc,
                            0.5 * tr_D_Vxc);
            outfile->Printf("        xc_correction=%.10f\n", e.xc_correction);
            outfile->Printf("        E_L(after XC)=%.10f\n", reel_.E_L[L]);
        }
    }

    if (reports(5)) {
        outfile->Printf("  Microstate energies:");
        for (int L : sa_cassette_.microstates()) {
            outfile->Printf(" E[%s]=%.10f",
                            reks::report::microstate_label(sa_cassette_, L).c_str(), reel_.E_L[L]);
        }
        outfile->Printf("\n");
        outfile->Printf("  Microstate weights: ");
        for (int L : sa_cassette_.microstates()) {
            outfile->Printf(" C[%s]=%.10f",
                            reks::report::microstate_label(sa_cassette_, L).c_str(), reel_.C_L[L]);
        }
        outfile->Printf("\n");
    }

    if (reports(4)) {
        outfile->Printf("  [E_MICRO] iter=%d", iteration_);
        for (int L : sa_cassette_.microstates()) {
            outfile->Printf(" E[%s]=%.10f",
                            reks::report::microstate_label(sa_cassette_, L).c_str(), reel_.E_L[L]);
        }
        outfile->Printf("\n");
        outfile->Printf("  [C_MICRO] iter=%d", iteration_);
        for (int L : sa_cassette_.microstates()) {
            outfile->Printf(" C[%s]=%.10f",
                            reks::report::microstate_label(sa_cassette_, L).c_str(), reel_.C_L[L]);
        }
        outfile->Printf("\n");
        // FON pairs (fon_p, fon_q) per generation: n (PPS), m (OSS), u (DOSS), ...
        outfile->Printf("  [FON] iter=%d", iteration_);
        for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen) {
            const std::string chan = reks::studio::fon_channel_name(gen, sa_sector());
            const auto& gem = sa_cassette_.geminals_active_gen(gen);
            for (size_t p = 0; p < gem.size(); ++p) {
                const auto& fon = sa_fons().layers[gen][gem[p]];
                const int w = sa_cassette_.geminal_width(gem[p]);
                outfile->Printf(" %s-FON%zu=(", chan.c_str(), p);
                for (int j = 0; j < w; ++j)
                    outfile->Printf("%.8f%s", fon.n[j], j + 1 < w ? ", " : "");
                outfile->Printf(")");
            }
        }
        outfile->Printf("\n");
    }
    timer_off("REKS: compute_sa_energies");
}

// GVB-DIIS FON relaxation over each (sector, generation) block's free FON DOFs
// (sum_g (width_g - 1); the dependent n[width-1] = 2 - sum is not a DOF). First
// entry: per-sector multi-start NR over {(1,...,1), CI-init, per-geminal simplex
// vertices when any width > 2}, keep the lowest-E_SA interior candidate (boundary
// basins rejected). Thereafter: per-(sector, generation) joint NR from the current
// FON snapshot.
void REKS::gvb_fon_step() {
    timer_on("REKS: gvb_fon_step");
    ScopedStage _ss_gfs(reports(4) ? &scf_iter_times_ : nullptr, "gvb_fon_step");

    // A computed microstate energy carries E_nuc: a near-zero first-active-microstate
    // energy means compute_sa_energies has not run yet.
    const auto& sa_micro = sa_cassette_.microstates();
    if (sa_micro.empty() ||
        std::abs(reel_.E_L[sa_micro.front()]) < reks::constants::ENERGY_THRESHOLD) {
        timer_off("REKS: gvb_fon_step");
        return;
    }

    const int n_sec = sa_cassette_.n_sectors();
    const int n_gen = sa_cassette_.n_generations();
    const int P = static_cast<int>(sa_cassette_.geminals_active_gen(0).size());
    const auto& gen0_pool = sa_cassette_.geminals_active_gen(0);

    // The swap dedup is per orbital pair, so each width-2 gen-0 geminal must own a
    // distinct pair (union of every sector's gen-0 geminals; templates are M-scoped
    // shared). Wider geminals are relabelled by permutation, not by pair swap.
#ifndef NDEBUG
    {
        std::set<std::pair<int, int>> seen_pairs;
        for (int p = 0; p < P; ++p) {
            if (sa_cassette_.geminal_width(gen0_pool[p]) != 2) continue;
            const auto o = sa_cassette_.geminal_orbital_span(gen0_pool[p]);
            auto key = std::minmax(o[0], o[1]);
            assert(seen_pairs.emplace(key.first, key.second).second &&
                   "width-2 gen-0 geminal <-> orbital-pair is not 1:1");
        }
    }
#endif

    if (!gvb_fon_initialized_) {
#ifndef NDEBUG
        // Site-1 must reflect no FON in a single-sector run: an unconditional
        // reflect would mutate a pre-SCF-seeded higher-generation FON. Snapshot
        // before the fgap loop and re-check after.
        std::vector<std::vector<double>> dbg_fon_pre;
        if (n_sec == 1) dbg_fon_pre = capture_all_fons();
#endif
        // Pre-NR fgap inv-swap: order each active geminal's Ca_ columns by eps
        // ascending (a READ guess carried across a state boundary arrives inverted).
        // Multi-sector reflects all sectors' FONs so restart-loaded higher-sector
        // FONs stay consistent with the shared column swap.
        bool any_swap = false;
        if (epsilon_a_) {
            double* eps = epsilon_a_->pointer(0);
            for (int p = 0; p < P; ++p) {
                const int g = gen0_pool[p];
                const int w = sa_cassette_.geminal_width(g);
                const auto orbs = sa_cassette_.geminal_orbital_span(g);
                std::vector<int> mo(w);
                for (int j = 0; j < w; ++j) mo[j] = active_mo_indices_[orbs[j]];
                // Bubble the geminal's columns into ascending-eps order; at width 2
                // this is the single bonding/antibonding swap.
                for (int a = 0; a < w - 1; ++a) {
                    for (int b = 0; b < w - 1 - a; ++b) {
                        const int i_idx = mo[b];
                        const int j_idx = mo[b + 1];
                        const double gap = eps[j_idx] - eps[i_idx];
                        if (gap >= 0.0) continue;
                        if (reports(4)) {
                            outfile->Printf(
                                "  [GVB-FON] iter=%d INV-SWAP pair %d (fgap=%+.6f -> swap MO %d <-> %d)\n",
                                iteration_, p, gap, i_idx, j_idx);
                        }
                        for (int row = 0; row < nso_; ++row) {
                            double tmp = Ca_->get(row, i_idx);
                            Ca_->set(row, i_idx, Ca_->get(row, j_idx));
                            Ca_->set(row, j_idx, tmp);
                        }
                        double e_tmp = eps[i_idx];
                        eps[i_idx] = eps[j_idx];
                        eps[j_idx] = e_tmp;
                        gvb_diis_had_swaps_ = true;
                        any_swap = true;
                        // The two columns just traded places, so the occupations naming
                        // them must trade too -- for any width, not only for a pair.
                        // Single-sector runs solve the FONs from scratch below and must
                        // not have a pre-seeded higher generation mutated here.
                        if (n_sec > 1) {
                            std::vector<int> swap(w);
                            for (int k = 0; k < w; ++k) swap[k] = k;
                            swap[b] = b + 1;
                            swap[b + 1] = b;
                            permute_geminal_fons(g, swap, p);
                        }
                    }
                }
            }
        }
#ifndef NDEBUG
        if (n_sec == 1)
            assert(capture_all_fons() == dbg_fon_pre &&
                   "site-1 fgap swap reflected a FON in a single-sector run");
#endif

        // SA pool with no active n-geminals (OSS-only, extra-determinant-only,
        // DOSS_SPS-only): no n-FON to seed. A zero-dimension FONMicroSolver would
        // call LAPACK DSYEV with N=0.
        if (P == 0) {
            gvb_fon_initialized_ = true;
            compute_weighting_factors();
            timer_off("REKS: gvb_fon_step");
            return;
        }

        // Boundary basins are typically wrong-character traps before the
        // orbitals adapt, so the candidate scan below keeps the interior minimum.
        const reks::MicroSolverConfig init_cfg = fon_micro_cfg_;

        const double bnd_skin = fon_micro_boundary_skin_;

        // Per-sector gen-0 seed: multi-start (all-1.0, GVB-PP CI, and the per-geminal
        // simplex vertices when any geminal is wider than 2), preferring the interior
        // minimum over a boundary basin.
        for (int sec = 0; sec < n_sec; ++sec) {
            const auto& gen0 = sa_cassette_.geminals_active(sec, 0);
            const int P_s = static_cast<int>(gen0.size());
            if (P_s == 0) continue;
            const int n_dof_s = n_free_fon_dofs(sec, 0, sa_cassette_);

            if (reports(4) && n_sec > 1)
                outfile->Printf("  [GVB-FON] iter=%d sector %d init\n", iteration_, sec);

            auto snap = std::make_shared<reks::studio::FONSnapshot>(reel_.fon_state[sec]);
            auto obj  = reks::build_geminal_objective(sec, 0, sa_cassette_, snap, reel_.E_L);
            reks::FONMicroSolver init_solver(n_dof_s);

            // One simplex block per geminal, over its free vars
            // [off, off + width_g - 1) of the flat FON vector.
            reks::MicroSolverConfig init_blk_cfg = init_cfg;
            for (int off = 0, gi = 0; gi < P_s; ++gi) {
                const int wf = sa_cassette_.geminal_width(gen0[gi]) - 1;
                init_blk_cfg.blocks.push_back({off, wf, init_blk_cfg.upper_bound,
                                               std::vector<double>(wf, init_blk_cfg.lower_bound)});
                off += wf;
            }

            auto is_boundary = [&](const std::vector<double>& f) {
                for (int p = 0; p < n_dof_s; ++p)
                    if (std::min(f[p], 2.0 - f[p]) <= bnd_skin) return true;
                return false;
            };

            std::vector<std::vector<double>> starts;
            starts.push_back(std::vector<double>(n_dof_s, 1.0));
            // One CI value per geminal: a usable start only where every geminal of
            // this block has width 2, so the size test also gates the width.
            auto fon_ci = reks::fon_init_from_ci(sec, sa_cassette_, reel_.E_L, iteration_,
                                                 /*narrate=*/false);
            if (static_cast<int>(fon_ci.size()) == n_dof_s) {
                bool different = false;
                for (int p = 0; p < n_dof_s; ++p)
                    if (std::abs(fon_ci[p] - 1.0) > 1e-6) { different = true; break; }
                if (different) starts.push_back(fon_ci);
            }
            // Simplex-vertex seeds: cartesian product over this block's geminals of
            // each one's 2-electron simplex vertices (width_g corners, free vars
            // n[0..w-2] of each) -> prod_g width_g start vectors of length n_dof_s.
            // Skipped when every geminal has width 2: the vertices are then the
            // interval endpoints, which do not change the converged result.
            bool any_wide_geminal = false;
            for (int g : gen0)
                if (sa_cassette_.geminal_width(g) > 2) { any_wide_geminal = true; break; }
            if (any_wide_geminal) {
                constexpr double veps = 0.01;
                std::vector<std::vector<double>> corners{ std::vector<double>{} };
                for (int gi = 0; gi < P_s; ++gi) {
                    const int wg = sa_cassette_.geminal_width(gen0[gi]);
                    const auto verts = reks::simplex::simplex_vertices(wg, veps);
                    std::vector<std::vector<double>> expanded;
                    expanded.reserve(corners.size() * verts.size());
                    for (const auto& prefix : corners)
                        for (const auto& vert : verts) {
                            std::vector<double> s = prefix;
                            for (int c = 0; c < wg - 1; ++c) s.push_back(vert[c]);
                            expanded.push_back(std::move(s));
                        }
                    corners = std::move(expanded);
                }
                for (auto& s : corners) starts.push_back(std::move(s));
            }

            std::vector<double> best_interior_fon;
            double best_interior_E = std::numeric_limits<double>::infinity();
            std::vector<double> best_any_fon = starts[0];
            double best_any_E = std::numeric_limits<double>::infinity();
            int best_idx_any = -1, best_idx_int = -1;
            for (size_t st = 0; st < starts.size(); ++st) {
                auto res = init_solver.solve(obj, starts[st], init_blk_cfg);
                double E_try = obj.energy(res.fon);
                bool boundary = is_boundary(res.fon);
                if (reports(4)) {
                    outfile->Printf("  [GVB-FON] iter=%d multi-start %zu: start=(", iteration_, st);
                    for (int p = 0; p < n_dof_s; ++p)
                        outfile->Printf("%.4f%s", starts[st][p], p + 1 < n_dof_s ? "," : "");
                    outfile->Printf(") -> FON=(");
                    for (int p = 0; p < n_dof_s; ++p)
                        outfile->Printf("%.6f%s", res.fon[p], p + 1 < n_dof_s ? "," : "");
                    outfile->Printf(") E=%.10f%s\n", E_try, boundary ? " [boundary]" : "");
                }
                if (E_try < best_any_E) {
                    best_any_E = E_try;
                    best_any_fon = res.fon;
                    best_idx_any = static_cast<int>(st);
                }
                if (!boundary && E_try < best_interior_E) {
                    best_interior_E = E_try;
                    best_interior_fon = res.fon;
                    best_idx_int = static_cast<int>(st);
                }
            }
            std::vector<double> best_fon = best_interior_fon.empty() ? best_any_fon : best_interior_fon;
            double best_E = best_interior_fon.empty() ? best_any_E : best_interior_E;
            int best_idx = best_interior_fon.empty() ? best_idx_any : best_idx_int;
            if (reports(4) && starts.size() > 1) {
                outfile->Printf("  [GVB-FON] iter=%d multi-start picked branch %d (E=%.10f, %s)\n",
                                iteration_, best_idx, best_E,
                                best_interior_fon.empty() ? "no interior found, using best E" : "interior preferred");
            }

            set_fon_vector(sec, 0, best_fon);
            if (reports(4)) {
                outfile->Printf("  [GVB-FON] iter=%d init: FON=(", iteration_);
                for (int p = 0; p < n_dof_s; ++p)
                    outfile->Printf("%.6f%s", best_fon[p], p + 1 < n_dof_s ? "," : "");
                outfile->Printf(")%s\n", any_swap ? " (after fgap inv-swap)" : "");
            }
        }

        gvb_fon_initialized_ = true;
        compute_weighting_factors();
        timer_off("REKS: gvb_fon_step");
        return;
    }

    constexpr double fon_bnd_margin = 1e-8;
    // Per-generation FON floor: REKS_<G>_FON if set (>= 0), else open lower 1e-8.
    auto fon_lower = [&](int gen) {
        return reks_fon_lower_[gen] >= 0.0 ? reks_fon_lower_[gen] : 1e-8;
    };

    // gen-0 crossing record, keyed by the aggregate pair position (union of all
    // sectors' gen-0 pairs); ORs across sectors that share the pair.
    std::vector<int> g0_to_pos(sa_cassette_.n_geminals(), -1);
    for (int p = 0; p < P; ++p) g0_to_pos[gen0_pool[p]] = p;
    std::vector<char> crossed(P, 0);
    std::vector<double> swap_before(P, 0.0), swap_after(P, 0.0);

    // Per-(sector, generation) joint multidim Newton-Raphson, mirroring the TRAH
    // fon_blocks_ walk. The joint Hessian carries the within-block off-diagonal
    // FON-FON coupling (compute_mixed_weight_derivs). The FON-FON Hessian is
    // block-diagonal across (sector, generation), so the loop order is irrelevant;
    // each solve holds the other blocks fixed at their current snapshot value. A
    // config's weight depends only on its own sector's FONs, so each block solves
    // against its sector's snapshot.
    for (int sec = 0; sec < n_sec; ++sec) {
        if (reports(4) && n_sec > 1)
            outfile->Printf("  [GVB-FON] iter=%d sector %d\n", iteration_, sec);
        for (int gen = 0; gen < n_gen; ++gen) {
            const auto& gem = sa_cassette_.geminals_active(sec, gen);
            const int Pg = static_cast<int>(gem.size());
            if (Pg == 0) continue;  // no active geminals: skip the zero-dim DSYEV.
            const int n_dof_gen = n_free_fon_dofs(sec, gen, sa_cassette_);

            const double lo = fon_lower(gen);
            std::vector<double> x0 = fon_vector(sec, gen);

            auto snap = std::make_shared<reks::studio::FONSnapshot>(reel_.fon_state[sec]);
            auto obj  = reks::build_geminal_objective(sec, gen, sa_cassette_, snap, reel_.E_L);

            reks::FONMicroSolver solver(n_dof_gen);
            reks::MicroSolverConfig cfg = fon_micro_cfg_;
            cfg.lower_bound = lo;
            cfg.collect_history = reports(5);
            // One simplex block per geminal, over its free vars
            // [off, off + width_g - 1) of the flat FON vector.
            for (int off = 0, gi = 0; gi < Pg; ++gi) {
                const int wf = sa_cassette_.geminal_width(gem[gi]) - 1;
                cfg.blocks.push_back({off, wf, cfg.upper_bound,
                                      std::vector<double>(wf, cfg.lower_bound)});
                off += wf;
            }

            auto res = solver.solve(obj, x0, cfg);

            // Snap to the boundary only on a fresh crossing (per free DOF).
            for (int k = 0; k < n_dof_gen; ++k) {
                if (res.fon[k] >= 2.0 - fon_bnd_margin && x0[k] < 2.0 - fon_bnd_margin)
                    res.fon[k] = 2.0 - fon_bnd_margin;
                if (res.fon[k] <= lo && x0[k] > lo)
                    res.fon[k] = lo;
            }

            set_fon_vector(sec, gen, res.fon);

            // A width-2 gen-0 FON crossing 1.0 flags the shared pair for an orbital
            // swap; wider geminals are reordered by the descending-occupation
            // permutation below instead.
            if (gen == 0) {
                for (int k = 0, off = 0; k < Pg; ++k) {
                    const int w = sa_cassette_.geminal_width(gem[k]);
                    const bool cr =
                        w == 2 && ((x0[off] > 1.0 && res.fon[off] < 1.0) ||
                                   (x0[off] < 1.0 && res.fon[off] > 1.0));
                    if (cr) {
                        const int p = g0_to_pos[gem[k]];
                        crossed[p] = 1;
                        swap_before[p] = x0[off];
                        swap_after[p] = res.fon[off];
                    }
                    off += w - 1;
                }
            }

            if (reports(4)) {
                const std::string chan = reks::studio::fon_channel_name(gen, sec);
                outfile->Printf("  [GVB-FON] iter=%d %s-NR_iters=%d %s-FON=(",
                                iteration_, chan.c_str(), res.nr_iterations, chan.c_str());
                for (int k = 0; k < n_dof_gen; ++k)
                    outfile->Printf("%.8f%s", res.fon[k], k + 1 < n_dof_gen ? ", " : "");
                outfile->Printf(") %s-prev=(", chan.c_str());
                for (int k = 0; k < n_dof_gen; ++k)
                    outfile->Printf("%.8f%s", x0[k], k + 1 < n_dof_gen ? ", " : "");
                outfile->Printf(")\n");
            }
        }
    }

    // Post-solve relabel to descending occupation, per gen-0 geminal (energy-neutral):
    //   width > 2 : permute the orbitals by the descending-occupation perm, carrying
    //               every sector's and generation's occupations of that span with them.
    //   width = 2 : the same reordering reduces to a swap, triggered when the gen-0 FON
    //               crosses 1.0 -- exchange the shared pair's Ca columns once and
    //               reflect f -> 2 - f for every (sector, generation) FON on that pair.
    for (int p = 0; p < P; ++p) {
        const int g0 = gen0_pool[p];
        const int w  = sa_cassette_.geminal_width(g0);

        if (w > 2) {
            // Relabel only on a genuine rank change (perm != identity), so orbital
            // identities stay stable for DIIS across iterations. The SA sector's
            // occupations set the order; the Ca_ columns are shared by all sectors.
            auto perm = reks::descending_perm(sa_fons().layers[0][g0].n.data(), w);
            bool ordered = true;
            for (int k = 0; k < w; ++k) if (perm[k] != k) { ordered = false; break; }
            if (!ordered) {
                if (reports(4))
                    outfile->Printf("  [GVB-FON] iter=%d relabel geminal %d (descending occupation)\n",
                                    iteration_, g0);
                relabel_wide_geminal(g0, perm);
                gvb_diis_had_swaps_ = true;
            }
            continue;
        }

        if (!crossed[p]) continue;

        if (reports(4)) {
            outfile->Printf("  [GVB-FON] iter=%d swap pair %d (FON %.6f -> %.6f)\n",
                            iteration_, p, swap_before[p], swap_after[p]);
        }
        const auto orbs = sa_cassette_.geminal_orbital_span(g0);
        const int i_idx = active_mo_indices_[orbs[0]];
        const int j_idx = active_mo_indices_[orbs[1]];
        for (int row = 0; row < nso_; ++row) {
            double tmp = Ca_->get(row, i_idx);
            Ca_->set(row, i_idx, Ca_->get(row, j_idx));
            Ca_->set(row, j_idx, tmp);
        }
        gvb_diis_had_swaps_ = true;
        permute_geminal_fons(g0, {1, 0}, p);
    }

    compute_weighting_factors();
    timer_off("REKS: gvb_fon_step");
}

void REKS::permute_geminal_fons(int g0, const std::vector<int>& perm, int pair_idx) {
    // The catalog weights are a symmetric function of the occupations (per-pair
    // f(n_i*n_j)), and orbital labels are shared across generations: co-permuting every
    // generation on this span leaves E_SA and its gradient invariant. The shared span
    // identifies the co-permuted geminals, and the columns they name belong to every run
    // sector alike, so all sectors follow.
    const auto& span = sa_cassette_.geminal_orbital_span(g0);
    const int w = span.size();
    std::vector<int> ref(span.begin(), span.end());
    std::sort(ref.begin(), ref.end());
    const int n_gen = sa_cassette_.n_generations();
    for (int sec = 0; sec < sa_cassette_.n_sectors(); ++sec)
        for (int gen = 0; gen < n_gen; ++gen)
            for (int gg : sa_cassette_.geminals_active(sec, gen)) {
                const auto gs = sa_cassette_.geminal_orbital_span(gg);
                if (gs.size() != w) continue;
                std::vector<int> cur(gs.begin(), gs.end());
                std::sort(cur.begin(), cur.end());
                if (cur != ref) continue;
                reks::apply_perm(reel_.fon_state[sec].layers[gen][gg].n.data(), perm, w);
                if (gen >= 1 && reports(4))
                    outfile->Printf(
                        "  [GVB-FON] iter=%d %s-geminal %d occupations synced with geminal %d swap\n",
                        iteration_, reks::studio::fon_channel_name(gen, sec).c_str(), gg, pair_idx);
            }
}

void REKS::relabel_wide_geminal(int g0, const std::vector<int>& perm) {
    const auto& span = sa_cassette_.geminal_orbital_span(g0);
    const int w = span.size();
    std::vector<int> mo(w);
    for (int k = 0; k < w; ++k) mo[k] = active_mo_indices_[span[k]];
    for (int row = 0; row < nso_; ++row) {
        std::vector<double> tmp(w);
        for (int k = 0; k < w; ++k) tmp[k] = Ca_->get(row, mo[perm[k]]);
        for (int k = 0; k < w; ++k) Ca_->set(row, mo[k], tmp[k]);
    }
    permute_geminal_fons(g0, perm, g0);
}

void REKS::form_D() {
    timer_on("REKS: form_D");
    ScopedStage _ss_form_D(reports(4) ? &scf_iter_times_ : nullptr, "form_D");
    // C_occ_cache_ stays valid for the rest of this SCF iter: Ca_ does not
    // change between form_D and build_sa_focks.
    C_occ_cache_ = Ca_subset("SO", "OCC");
    if (reports(4) && iteration_ <= 1) {
        outfile->Printf("  [READ_DBG] form_D iter=%d: C_occ cols=%d  nalphapi_[0]=%d  Ncore+n_active=%d\n",
                        iteration_, C_occ_cache_->colspi()[0], nalphapi_[0],
                        Ncore_ + sa_cassette_.n_active_orbitals());
        int nso = Ca_->rowspi()[0];
        int ncol = std::min(nmopi_[0], 8);
        outfile->Printf("  [READ_DBG]   Ca_ col norms at form_D iter=%d:", iteration_);
        double** Cp = Ca_->pointer(0);
        for (int i = 0; i < ncol; ++i) {
            double nn = 0.0;
            for (int mu = 0; mu < nso; ++mu) nn += Cp[mu][i] * Cp[mu][i];
            outfile->Printf(" c%d=%.4f", i, std::sqrt(nn));
        }
        outfile->Printf("\n");
    }
    build_base_densities();
    form_Da_from_core();

    if (reports(5)) {
        outfile->Printf("\n  === Active Orbitals (after form_D) ===\n");

        int active_r = active_mo_indices_[0];
        int active_s = active_mo_indices_[1];

        // Overlap <r|s> = C_r^T * S * C_s
        int nso = nsopi_[0];
        double** Cp = Ca_->pointer(0);
        double** Sp = S_->pointer(0);
        double overlap_rs = 0.0;
        for (int mu = 0; mu < nso; ++mu) {
            for (int nu = 0; nu < nso; ++nu) {
                overlap_rs += Cp[mu][active_r] * Sp[mu][nu] * Cp[nu][active_s];
            }
        }
        outfile->Printf("  <r|s> = %12.8f (should be ~0)\n", overlap_rs);

        // Norms <r|r>, <s|s>
        double norm_r = 0.0, norm_s = 0.0;
        for (int mu = 0; mu < nso; ++mu) {
            for (int nu = 0; nu < nso; ++nu) {
                norm_r += Cp[mu][active_r] * Sp[mu][nu] * Cp[nu][active_r];
                norm_s += Cp[mu][active_s] * Sp[mu][nu] * Cp[nu][active_s];
            }
        }
        outfile->Printf("  <r|r> = %12.8f, <s|s> = %12.8f (should be 1.0)\n", norm_r, norm_s);
    }
    _ss_form_D.release();
    if (reports(4) && iteration_ > 0 && iteration_ != last_logged_iter_) {
        double iter_total = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - iter_start_time_).count();
        log_iter_timings_(iteration_, iter_total);
        for (const auto& kv : scf_iter_times_) scf_total_times_[kv.first].add(kv.second);
        ++n_iters_logged_;
        last_logged_iter_ = iteration_;
    }
    timer_off("REKS: form_D");
}

void REKS::form_G() {
    timer_on("REKS: form_G");
    // One-shot: a stand-on-best reported pair lives exactly one iteration.
    gvb_report_E_override_armed_ = false;
    // SCF-iter boundary: reset per-iter timer.
    if (reports(4) && iteration_ > 0 && iteration_ != last_logged_iter_) {
        if (n_iters_logged_ == 0) {
            scf_start_time_ = std::chrono::steady_clock::now();
        }
        scf_iter_times_.clear();
        iter_start_time_ = std::chrono::steady_clock::now();
    }
    ScopedStage _ss_form_G(reports(4) ? &scf_iter_times_ : nullptr, "form_G");
    if (reports(4) && iteration_ <= 2) {
        outfile->Printf("  [READ_DBG] form_G entry: iter=%d sad_=%d  Ca_subset(OCC).colspi=%d  nalphapi_[0]=%d\n",
                        iteration_, sad_ ? 1 : 0,
                        Ca_subset("SO", "OCC")->colspi()[0], nalphapi_[0]);
    }
    // SAD guess iteration: inline JK build.
    if (sad_ && iteration_ <= 0) {
        auto C_occ_sad = Ca_subset("SO", "OCC");
        jk_->C_left().clear();
        jk_->C_left().push_back(C_occ_sad);
        {
            timer_on("REKS: jk_compute (sad)");
            ScopedStage _ss_jk(reports(4) ? &scf_iter_times_ : nullptr, "jk_compute_sad");
            jk_->compute();
            timer_off("REKS: jk_compute (sad)");
        }
        J_->copy(jk_->J()[0]);
        G_->copy(J_);
        G_->scale(2.0);
        if (functional_->is_x_hybrid()) {
            K_->copy(jk_->K()[0]);
            G_->axpy(-functional_->x_alpha(), K_);
        }
        if (functional_->is_x_lrc()) {
            wK_->copy(jk_->wK()[0]);
            G_->axpy(jk_->get_wcombine() ? -1.0 : -functional_->x_beta(), wK_);
        }
        if (functional_->needs_xc() && rv_potential_) {
            rv_potential_->set_D({Da_});
            {
                timer_on("REKS: xc_compute (sad)");
                ScopedStage _ss_xc(reports(4) ? &scf_iter_times_ : nullptr, "xc_compute_sad");
                rv_potential_->compute_V({Va_});
                timer_off("REKS: xc_compute (sad)");
            }
            G_->add(Va_);
        }
        timer_off("REKS: form_G");
        return;
    }

    // SA microstate Focks in a single JK batch.
    build_sa_focks();

    compute_sa_energies();

    if (reports(4)) {
        print_sa_diagnostics();
    }

    // FON relaxation: TRAH already moved it in combined_step -> refresh weights only;
    // otherwise gvb_fon_step (a Newton solver despite the GVB name) relaxes it.
    const bool trah_owns_fon = use_trah_ && !ctrl_state_.is_active();
    if (trah_owns_fon) {
        compute_weighting_factors();
    } else {
        gvb_fon_step();
    }

    if (use_gvb_diis_ && reports(4)) {
        const int n_sec = sa_cassette_.n_sectors();
        // Gen-0 (n) free FONs, gradient, and Hessian diagonal per sector; the sector
        // token is empty in a single-sector run.
        for (int sec = 0; sec < n_sec; ++sec) {
            const int np = n_free_fon_dofs(sec, 0, sa_cassette_);
            if (np == 0) continue;
            auto fon_vec = fon_vector(sec, 0);
            auto fon_grad = reks::REKSGradientEngine::compute_fon_gradient(
                sec, 0, sa_cassette_, reel_.fon_state[sec], reel_.E_L);
            auto fon_hess = reks::REKSGradientEngine::compute_fon_hessian(
                sec, 0, sa_cassette_, reel_.fon_state[sec], reel_.E_L);
            const std::string sec_tok = (n_sec > 1) ? ("sector " + std::to_string(sec) + " ") : "";
            outfile->Printf("  [GVB-FON] iter=%d %sFON=(", iteration_, sec_tok.c_str());
            for (int p = 0; p < np; ++p)
                outfile->Printf("%.8f%s", fon_vec[p], p + 1 < np ? ", " : "");
            outfile->Printf(") grad=(");
            for (int p = 0; p < np; ++p)
                outfile->Printf("%+.6e%s", fon_grad[p], p + 1 < np ? ", " : "");
            outfile->Printf(") hess_diag=(");
            for (int p = 0; p < np; ++p)
                outfile->Printf("%+.6e%s", fon_hess[p * np + p], p + 1 < np ? ", " : "");
            outfile->Printf(")\n");

            for (int p = 0; p < np; ++p) {
                if (fon_vec[p] > 1.99 || fon_vec[p] < 1.01) {
                    double newton_step = (std::abs(fon_hess[p * np + p]) > 1e-10)
                        ? -fon_grad[p] / fon_hess[p * np + p] : 0.0;
                    outfile->Printf("  [GVB-FON] iter=%d %sBOUNDARY pair %d: f=%.8f g=%+.6e h=%+.6e newton_step=%+.6e\n",
                                    iteration_, sec_tok.c_str(), p, fon_vec[p], fon_grad[p], fon_hess[p * np + p], newton_step);
                }
            }
        }
    }

    if (reports(4)) {
        print_iteration_diagnostics();
    }

    timer_off("REKS: form_G");
}

// Convergence quality of the finished GVB-DIIS run: writes wfn variables and one
// trace line.
//
//   crossing  CLEAN   the final iterate cleared both gates with margin
//             GRAZING it landed within a decade of one of them
void REKS::report_convergence_quality() {
    const double gorb_fro = gvb_report_gorb_;
    const double rms = gorb_rms(gorb_fro);
    const int rung = static_cast<int>(ctrl_state_.rung());

    const bool grazing = (gvb_gate_dE_valid_ && std::abs(gvb_gate_dE_) > 0.1 * gvb_e_conv_) ||
                         (rms > 0.1 * gvb_d_conv_);

    set_scalar_variable("REKS QUALITY GORB FRO", gorb_fro);
    set_scalar_variable("REKS QUALITY GORB RMS", rms);
    set_scalar_variable("REKS QUALITY LANDINGS", static_cast<double>(gvb_landing_count_));
    set_scalar_variable("REKS QUALITY VERDICT TRIPS", static_cast<double>(gvb_verdict_trips_));
    set_scalar_variable("REKS QUALITY MAX RUNG", static_cast<double>(rung));
    set_scalar_variable("REKS QUALITY BASIN FIRES",
                        static_cast<double>(outcome_guard_.b_fire_count()));
    set_scalar_variable("REKS QUALITY GRAZING", grazing ? 1.0 : 0.0);

    if (reports(4)) {
        static const char* kRung[] = {"ARMED", "RETAIN", "FALLBACK"};
        outfile->Printf(
            "  [QUALITY] iter=%d gorb_fro=%.3e gorb_rms=%.3e landings=%d trips=%d rung=%s "
            "basin_fires=%d crossing=%s\n",
            iteration_, gorb_fro, rms, gvb_landing_count_, gvb_verdict_trips_, kRung[rung],
            outcome_guard_.b_fire_count(), grazing ? "GRAZING" : "CLEAN");
    }
}

// Rejected step = null step (Conn, A. R.; Gould, N. I. M.; Toint, P. L. Trust-Region
// Methods; SIAM: Philadelphia, 2000).
void REKS::execute_landed_rewind(GvbReportWitness witness, bool retain_history) {
    Ca_->copy(gvb_best_Ca_);
    Cb_->copy(gvb_best_Ca_);
    restore_all_fons(gvb_best_fons_);
    reks::StepContext ctx;
    ctx.Ca = &Ca_;
    ctx.Ca_ref = &Ca_ref_;
    ctx.cum_kappa = &orbital_diis_cum_kappa_;
    ctx.Ncore = Ncore_;
    // Frame guard: a frame-relative (ORB) history survives only in its own anchor frame,
    // compared by frame identity (epoch) and evaluated before restore().
    bool retain = retain_history;
    if (retain && gvb_best_engine_memento_.Ca_ref &&
        gvb_best_engine_memento_.epoch != diis_controller_.active()->epoch())
        retain = false;
    diis_controller_.active()->restore(gvb_best_engine_memento_, ctx);
    if (retain)
        diis_controller_.active()->on_rewind_retain(ctx);
    else
        diis_controller_.active()->on_rewind(ctx);
    ctrl_state_.on_landing_or_restart(iteration_);
    ++gvb_landing_count_;
    gvb_null_step_ = true;
    gvb_report_witness_ = witness;
}

void REKS::gvb_report_pair(GvbReportWitness witness) {
    switch (witness) {
        case GvbReportWitness::CURRENT:
        case GvbReportWitness::REJECTED:
            gvb_report_gorb_ = gvb_diis_gorb_norm_;
            gvb_report_E_override_armed_ = false;
            break;
        case GvbReportWitness::BEST:
            gvb_report_gorb_ = gvb_best_gorb_;
            gvb_report_E_override_armed_ = true;
            gvb_report_E_override_ = gvb_best_E_;
            break;
    }
}

// Builds the REKS coupling Fock (reel_.F_reks_MO/F_reks); once GVB-DIIS is active
// (ctrl_state_) also runs the orbital-update step, else leaves Fa_/Fb_ = F_reks.
void REKS::form_F() {
    timer_on("REKS: form_F");
    ScopedStage _ss_form_F(reports(4) ? &scf_iter_times_ : nullptr, "form_F");
    // Snapshot INCOMING Fa_ on iter<=0 before form_F overwrites it.
    if (reports(4) && iteration_ <= 0 && Fa_) {
        int nmo = Ca_->colspi()[0];
        int n_act = static_cast<int>(active_mo_indices_.size());
        if (n_act > 0 && nmo >= n_act) {
            auto F_MO_in = linalg::triplet(Ca_, Fa_, Ca_, true, false, false);
            double** Fmo = F_MO_in->pointer(0);
            double max_off_aa = 0.0;
            for (int i = 0; i < n_act; ++i) {
                for (int j = i + 1; j < n_act; ++j) {
                    max_off_aa = std::max(max_off_aa,
                                          std::abs(Fmo[active_mo_indices_[i]][active_mo_indices_[j]]));
                }
            }
            double max_av_in = 0.0;
            int last_active = active_mo_indices_.back();
            for (int ai : active_mo_indices_) {
                for (int v = last_active + 1; v < nmo; ++v) {
                    max_av_in = std::max(max_av_in, std::abs(Fmo[ai][v]));
                }
            }
            outfile->Printf("  [READ_DBG] form_F iter=%d INCOMING Fa_ in MO: "
                            "max_off_aa=%.3e max_av=%.3e (sad=%d guess_Ca=%s)\n",
                            iteration_, max_off_aa, max_av_in,
                            sad_ ? 1 : 0, guess_Ca_ ? "SET" : "null");
        }
    }

    if (reports(4) && iteration_ <= 2) {
        int n_act = static_cast<int>(active_mo_indices_.size());
        outfile->Printf("  [READ_DBG] form_F entry: iter=%d sad_=%d guess_Ca_=%s\n",
                        iteration_, sad_ ? 1 : 0, guess_Ca_ ? "SET" : "nullptr");
        outfile->Printf("  [READ_DBG]   nalphapi_[0]=%d nbetapi_[0]=%d\n", nalphapi_[0], nbetapi_[0]);
        outfile->Printf("  [E_MICRO] iter=%d", iteration_);
        { int shown = 0;
          for (int L : sa_cassette_.microstates()) {
              if (shown++ >= 8) { outfile->Printf(" ..."); break; }
              outfile->Printf(" E[%s]=%.6f",
                              reks::report::microstate_label(sa_cassette_, L).c_str(), reel_.E_L[L]);
          } }
        outfile->Printf("\n");
        outfile->Printf("  [C_MICRO] iter=%d", iteration_);
        { int shown = 0;
          for (int L : sa_cassette_.microstates()) {
              if (shown++ >= 8) { outfile->Printf(" ..."); break; }
              outfile->Printf(" C[%s]=%.6f",
                              reks::report::microstate_label(sa_cassette_, L).c_str(), reel_.C_L[L]);
          } }
        outfile->Printf("\n");
        outfile->Printf("  [FON] iter=%d", iteration_);
        for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen) {
            const std::string chan = reks::studio::fon_channel_name(gen, sa_sector());
            const auto& gem = sa_cassette_.geminals_active_gen(gen);
            for (size_t k = 0; k < gem.size(); ++k) {
                const auto& fon = sa_fons().layers[gen][gem[k]];
                const int w = sa_cassette_.geminal_width(gem[k]);
                outfile->Printf(" %s-FON%zu=(", chan.c_str(), k);
                for (int j = 0; j < w; ++j)
                    outfile->Printf("%.8f%s", fon.n[j], j + 1 < w ? ", " : "");
                outfile->Printf(")");
            }
        }
        outfile->Printf("\n");
        int nso = Ca_->rowspi()[0];
        int nmo = Ca_->colspi()[0];
        double** Cp = Ca_->pointer(0);
        auto col_norm = [&](int a) {
            double nn = 0.0;
            for (int mu = 0; mu < nso; ++mu) nn += Cp[mu][a] * Cp[mu][a];
            return std::sqrt(nn);
        };
        outfile->Printf("  [READ_DBG] iter=%d Ca_ col norms:", iteration_);
        for (int c = 0; c < Ncore_; ++c)
            outfile->Printf(" core[%d]=%.4f", c, col_norm(c));
        for (int k = 0; k < n_act; ++k) {
            int a = active_mo_indices_[k];
            outfile->Printf(" act[%d]=%.4f", a, col_norm(a));
        }
        int first_virt = n_act > 0 ? active_mo_indices_.back() + 1 : Ncore_;
        for (int v = first_virt; v < nmo; ++v)
            outfile->Printf(" virt[%d]=%.4f", v, col_norm(v));
        outfile->Printf("\n");
    }
    if (sad_ && iteration_ <= 0) {
        if (reports(4)) {
            outfile->Printf("\n  form_F: SAD iteration\n");
        }
        Fa_->copy(H_);
        Fa_->add(G_);
        timer_off("REKS: form_F");
        return;
    }

    if (reports(4)) {
        outfile->Printf("\n  form_F: REKS iteration %d\n", iteration_);
    }

    int N = nmopi_[0];

    // C_L-weighted accumulated MO Fock for the uniform off-diagonal blocks.
    build_F_acc_MO();

    if (reports(4) && iteration_ > 0) {
        auto F_gen = build_generalized_fock();
        double** Fg = F_gen->pointer(0);
        int n_act = active_mo_indices_.size();

        double g_orb_sq = 0.0;
        std::vector<std::tuple<int, int, double>> g_orb_elems;
        for (int i = 0; i < n_act; ++i) {
            for (int j = i + 1; j < n_act; ++j) {
                int ai = active_mo_indices_[i];
                int aj = active_mo_indices_[j];
                double g_ij = -2.0 * (Fg[ai][aj] - Fg[aj][ai]);
                g_orb_elems.emplace_back(ai, aj, g_ij);
                g_orb_sq += g_ij * g_ij;
            }
        }

        auto g_fon = reks::REKSGradientEngine::compute_fon_gradient(
            0, 0, sa_cassette_, sa_fons(), reel_.E_L);

        outfile->Printf("  [TRAH] iter=%d grad_check ||g_orb||=%.5e", iteration_, std::sqrt(g_orb_sq));
        for (size_t k = 0; k < g_fon.size(); ++k) {
            outfile->Printf(" g_fon%zu=%+.5e", k, g_fon[k]);
        }
        outfile->Printf(" g_orb:");
        for (auto& [ai, aj, g] : g_orb_elems) {
            outfile->Printf(" (%d,%d)=%+.5e", ai, aj, g);
        }
        outfile->Printf("\n");
    }

    // TRAH gate: ||g_orb|| over TRAH's variational rotations, ||g_fon|| over the free FON DOFs.
    if (trah_live() && iteration_ > 0) {
        trah_gorb_norm_ = compute_full_gradient_norm(build_generalized_fock(), same_role_aa_frozen());
        trah_gfon_norm_ = kkt_fon_gradient_norm();
    }

    assemble_F_reks_MO();

    // Pure-GGA virt-virt: replace F_reks block with the closed-shell RKS Fock to avoid
    // pathological virtual energies from negative microstate weights. Transform only the
    // virtual columns (O(nso^2 n_virt)), not the full MO Fock.
    if (functional_ && functional_->needs_xc() && functional_->is_gga() && functional_->x_alpha() < 0.01) {
        const int first_virt = active_mo_indices_.back() + 1;
        const int n_virt = N - first_virt;
        if (n_virt > 0) {
            const int nso = Ca_->rowspi()[0];
            // G_ is the closed-shell Fock contribution (2J - x_alpha K - .. wK + Vxc).
            auto F_rhf_AO = std::make_shared<Matrix>("F_rhf_AO", nsopi_, nsopi_);
            F_rhf_AO->copy(H_);
            F_rhf_AO->add(G_);

            // Cv is the trailing column block of Ca_, used in place with lda = nmo; the
            // result (Cv^T F_rhf_AO) Cv is written into F_reks_MO with ldc = nmo.
            const int nmo_c = Ca_->colspi()[0];
            double** Cap = Ca_->pointer(0);
            double* Cv0 = &Cap[0][first_virt];
            std::vector<double> Tvv(static_cast<size_t>(n_virt) * nso);
            double** Freks = reel_.F_reks_MO->pointer(0);
            C_DGEMM('T', 'N', n_virt, nso, nso, 1.0, Cv0, nmo_c, F_rhf_AO->pointer(0)[0], nso, 0.0,
                    Tvv.data(), nso);
            C_DGEMM('N', 'N', n_virt, n_virt, nso, 1.0, Tvv.data(), nso, Cv0, nmo_c, 0.0,
                    &Freks[first_virt][first_virt], nmo_c);
        }
    }

    // SC = S*Ca, the AO<-MO map: F_AO = SC F_MO SC^T.
    auto SC = linalg::doublet(S_, Ca_, false, false);

    // Activation gate: ORBITAL activates immediately; CFM waits for gorb < gorb_thresh
    // unless TRAH is off.
    // True once the CFM activation gate already built this iteration's generalized Fock
    // into F_gen_ (build_generalized_fock's single-writer workspace).
    bool f_gen_current = false;
    if (use_gvb_diis_ && !ctrl_state_.is_active() && iteration_ >= gvb_diis_start_) {
        bool gate_passes = false;
        double gorb_check = 0.0;
        if (diis_formulation_ == DIISFormulation::ORBITAL) {
            gate_passes = true;
        } else {
            F_gen_ = build_generalized_fock();
            f_gen_current = true;
            gorb_check = compute_full_gradient_norm(F_gen_, same_role_aa_frozen());
            const double gorb_thresh = options_.get_double("REKS_DIIS_CFM_ACTIVATION_GORB");
            gate_passes = (gorb_check < gorb_thresh || !use_trah_);
            if (!gate_passes && reports(4)) {
                outfile->Printf("  [GVB-DIIS] iter=%d WAITING: gorb=%.3e > thresh=%.3e\n",
                                iteration_, gorb_check, gorb_thresh);
            }
        }

        if (gate_passes) {
            // Activation resets both axes and the landing accounting in one place.
            ctrl_state_.activate();
            cfm_adapter_.reset();
            gvb_best_Ca_.reset();
            gvb_best_fons_.clear();
            gvb_best_engine_memento_ = reks::EngineMemento{};
            gvb_best_gorb_ = -1.0;
            gvb_best_E_ = 0.0;
            gvb_prev_did_extrap_ = false;
            gvb_verdict_trips_ = 0;
            gvb_landing_count_ = 0;
            gvb_null_step_ = false;
            gvb_report_witness_ = GvbReportWitness::CURRENT;
            gvb_report_E_override_armed_ = false;
            diis_controller_.arm();
            outcome_guard_.arm();

            if (diis_formulation_ == DIISFormulation::ORBITAL) {
                int nmo_act = Ca_->colspi()[0];
                int n_act = static_cast<int>(active_mo_indices_.size());
                int first_virt = (n_act > 0) ? active_mo_indices_.back() + 1 : Ncore_;
                int n_virt = nmo_act - first_virt;
                orb_adapter_.reset();
                orbital_diis_cum_kappa_.assign(
                    reks::OrbAdapter::n_nonred(Ncore_, n_act, n_virt), 0.0);
                // Mints the activation anchor through the adapter: same epoch owner
                // and projection as every other anchor event.
                {
                    reks::StepContext anchor_ctx;
                    anchor_ctx.Ca = &Ca_;
                    anchor_ctx.Ca_ref = &Ca_ref_;
                    anchor_ctx.cum_kappa = &orbital_diis_cum_kappa_;
                    anchor_ctx.Ncore = Ncore_;
                    orb_adapter_.anchor_here(anchor_ctx);
                }
                orbital_runtime_active_ = true;
                orbital_cap_fired_this_iter_ = false;
                if (reports(4)) {
                    outfile->Printf(
                        "  [GVB-DIIS] iter=%d SWITCH: %s -> ORBITAL-DIIS (n_kappa=%d)\n",
                        iteration_, use_trah_ ? "TRAH" : "burn-in",
                        static_cast<int>(orbital_diis_cum_kappa_.size()));
                }
            } else if (reports(4)) {
                outfile->Printf("  [GVB-DIIS] iter=%d SWITCH: %s -> GVB-DIIS (gorb=%.3e)\n",
                                iteration_, use_trah_ ? "TRAH" : "burn-in", gorb_check);
            }
        }
    }

    if (ctrl_state_.is_active()) {
        timer_on("REKS: gvb_diis_step");
        // Orbital swaps change MO ordering, invalidating the stored error vectors and the
        // cumulative kappa.
        const bool swap_detected = gvb_diis_had_swaps_;
        gvb_diis_had_swaps_ = false;
        if (swap_detected && reports(4))
            outfile->Printf("  [GVB-DIIS] iter=%d RESET: orbital swap detected\n", iteration_);

        diis_controller_.select(orbital_runtime_active_);

        if (!f_gen_current) F_gen_ = build_generalized_fock();
        int nmo = Ca_->colspi()[0];

        // Orbital gradient at the current point (= the result of the previous step).
        reks::GradientBlocks gblocks;
        gvb_diis_gorb_norm_ = compute_full_gradient_norm(F_gen_, {}, &gblocks);
        gvb_report_witness_ = GvbReportWitness::CURRENT;

        // Frame handles only: the verdict path passes ctx to restart(). The build inputs are
        // filled in the solve branch, which a null step skips.
        reks::StepContext ctx;
        ctx.Ca = &Ca_;
        ctx.Ca_ref = &Ca_ref_;
        ctx.cum_kappa = &orbital_diis_cum_kappa_;
        ctx.orb_base_map_damp = diis_orb_base_map_damp_;

        // e_sa_cur = SA energy of the current frame;
        // fon_disp = max_{b,i} |fon_cur[b][i] - fon_best[b][i]|, 0 until a best exists.
        const double e_sa_cur = reks::scf::compute_E_SA(sa_cassette_, reel_.E_L, reel_.C_L);
        double fon_disp = 0.0;
        if (gvb_best_gorb_ >= 0.0) {
            const auto fons_cur = capture_all_fons();
            for (size_t b = 0; b < fons_cur.size() && b < gvb_best_fons_.size(); ++b)
                for (size_t i = 0; i < fons_cur[b].size() && i < gvb_best_fons_[b].size(); ++i)
                    fon_disp =
                        std::max(fon_disp, std::abs(fons_cur[b][i] - gvb_best_fons_[b][i]));
        }
        outcome_guard_.observe(e_sa_cur, fon_disp);

        // Convergence refusal: the D-gate would pass at a localization signature (a FON-silent
        // lower well against a stationary-grade best) -- land on best (null step) and restart the
        // accelerator instead. Supersedes the iterate, so the monitor review below is skipped.
        bool s_adjudicated = false;
        if (gorb_rms(gvb_diis_gorb_norm_) < gvb_d_conv_ && outcome_guard_.localization_signature()) {
            const double gorb_refused = gvb_diis_gorb_norm_;
            execute_landed_rewind(GvbReportWitness::BEST);
            // Past the restart budget the refusal keeps the rewind but drops the accelerator
            // restart and the budget count.
            if (!outcome_guard_.budget_exhausted()) {
                diis_controller_.active()->restart(ctx);
                outcome_guard_.on_monitor_restart();
            }
            s_adjudicated = true;
            if (reports(4))
                outfile->Printf(
                    "  [DIIS-CTRL] iter=%d CONVERGENCE REFUSED: orbital symmetry breaking detected "
                    "(gorb %.3e, E_sa %.10f below stationary best %.10f, fon_disp %.3e)\n",
                    iteration_, gorb_refused, e_sa_cur, gvb_best_E_, fon_disp);
        }

        // Basin transition: the FON branch moved off the tracked one -- invalidate best (capture
        // re-seeds on the current iterate this iteration) and re-arm detection. Structural
        // directive: the base map restarts from the current frame, with no rewind.
        bool basin_fire = false;
        if (!s_adjudicated && outcome_guard_.basin_transition_fire()) {
            basin_fire = true;
            gvb_best_gorb_ = -1.0;
            gvb_best_E_ = 0.0;
            gvb_best_Ca_.reset();
            gvb_best_fons_.clear();
            gvb_best_engine_memento_ = reks::EngineMemento{};
            outcome_guard_.on_best_invalidated();
            diis_controller_.arm();
            ctrl_state_.set_rung(QuiesceLadder::ARMED);
            if (reports(4))
                outfile->Printf(
                    "  [DIIS-CTRL] iter=%d BASIN TRANSITION #%d: FON branch moved (fon_disp %.3e), "
                    "re-baseline from current frame\n",
                    iteration_, outcome_guard_.b_fire_count(), fon_disp);
        }

        // Trajectory verdict on the step just applied: VerdictMonitor rewinds to the best iterate
        // on a ||g_orb|| increase beyond rho and escalates a rewind streak to a restart;
        // CycleMonitor restarts the base map on a no-progress stall or an ORB cap-streak.
        // Pre-step directives (basin transition, orbital swap, IPR basin guard) are evaluated
        // before the review and compose rewind-before-restart.
        if (!s_adjudicated) {
            reks::TrajectoryView traj;
            traj.iteration = iteration_;
            traj.gorb = gvb_diis_gorb_norm_;
            traj.best_gorb = gvb_best_gorb_;
            traj.prev_did_extrap = gvb_prev_did_extrap_;
            traj.best_available = (gvb_best_Ca_ != nullptr);
            traj.cap_fired = orbital_runtime_active_ && orbital_cap_fired_this_iter_;
            traj.last_rollback_iter = ctrl_state_.last_rollback_iter();
            traj.energy_descent = outcome_guard_.energy_descent();

            reks::MonitorAction pre = diis_controller_.pre_step_directive(
                swap_detected, ipr_basin_guard_prestep(), basin_fire);
            const reks::ResolvedAction act = diis_controller_.review(traj);

            // Quiescence ladder: past the restart budget, monitor verdicts escalate
            // deterministically. RETAIN: rewind to best keeping the DIIS subspace minus its
            // newest vector (damped base map) -- the surviving history breaks the rewind
            // replay. FALLBACK: once a landing recurs on an unchanged best in RETAIN, DIIS
            // keeps running with monitor verdicts discarded until convergence or MAXITER.
            // Structural directives (basin transition, swap, IPR) stay live throughout.
            reks::QuiesceInputs qin;
            qin.rung = ctrl_state_.rung();
            qin.quiesced = outcome_guard_.budget_exhausted();
            qin.landing_repeat = outcome_guard_.landing_repeat(gvb_best_E_, gvb_best_gorb_);
            qin.best_below_current = (gvb_best_Ca_ != nullptr) && gvb_best_gorb_ >= 0.0 &&
                                     gvb_best_gorb_ < gvb_diis_gorb_norm_;

            const reks::ResolvedAction dec = diis_controller_.apply_quiescence(act, qin);

            const double gorb_bad = gvb_diis_gorb_norm_;

            if (dec.set_rung) ctrl_state_.set_rung(dec.rung_target);
            if (dec.rewind)
                execute_landed_rewind(
                    dec.landed_on_best ? GvbReportWitness::BEST : GvbReportWitness::REJECTED,
                    dec.retain_history);
            if (dec.record_landing) outcome_guard_.record_landing(gvb_best_E_, gvb_best_gorb_);
            if (dec.count_toward_budget) outcome_guard_.on_monitor_restart();
            if (dec.verdict_trip) ++gvb_verdict_trips_;

            if (dec.set_rung && dec.rung_target == QuiesceLadder::FALLBACK) {
                if (reports(4))
                    outfile->Printf(
                        "  [DIIS-CTRL] iter=%d QUIESCE FALLBACK: retain restart landed on an "
                        "unchanged best; monitor verdicts discarded until convergence or "
                        "MAXITER (%s)\n",
                        iteration_, dec.reason);
            } else if (dec.set_rung && dec.rung_target == QuiesceLadder::RETAIN) {
                if (reports(4))
                    outfile->Printf(
                        "  [DIIS-CTRL] iter=%d QUIESCE RETAIN: restart budget exhausted (%d); "
                        "rewind to best keeping DIIS history (%s)\n",
                        iteration_, outcome_guard_.restarts_since_improvement(), dec.reason);
            } else if (dec.rewind) {
                if (dec.repeat_landing && reports(4))
                    outfile->Printf(
                        "  [DIIS-CTRL] iter=%d REWIND_REPEAT: landing on unchanged best "
                        "(gorb %.3e) counted toward restart budget (%d)\n",
                        iteration_, gvb_best_gorb_, outcome_guard_.restarts_since_improvement());
                if (reports(4))
                    outfile->Printf(
                        "  [DIIS-CTRL] iter=%d REWIND_TO_BEST (%s): gorb %.3e "
                        "-> best %.3e (null step)\n",
                        iteration_, dec.reason, gorb_bad, gvb_best_gorb_);
            }

            if (dec.restart) {
                diis_controller_.active()->restart(ctx);
                ctrl_state_.on_landing_or_restart(iteration_);
                if (reports(4))
                    outfile->Printf("  [DIIS-CTRL] iter=%d RESTART_BASE_MAP (%s)\n", iteration_,
                                    dec.reason);
            }

            // Structural directives run regardless of the monitor verdict: idempotent history
            // flush + re-anchor from the current frame.
            if (pre.verdict == reks::MonitorVerdict::RESTART_BASE_MAP) {
                diis_controller_.active()->restart(ctx);
                ctrl_state_.on_landing_or_restart(iteration_);
                ctrl_state_.set_gate_streak(0);
                if (reports(4))
                    outfile->Printf("  [DIIS-CTRL] iter=%d RESTART_BASE_MAP (%s)\n", iteration_,
                                    pre.reason);
            }
        }

        // Terminal MAXITER landing: exhaustion without convergence ends on the best iterate in a
        // consistent frame.
        if (iteration_ >= gvb_scf_maxiter_ && gorb_rms(gvb_diis_gorb_norm_) >= gvb_d_conv_ &&
            gvb_best_Ca_ && gvb_best_gorb_ >= 0.0) {
            if (gvb_null_step_) {
                gvb_report_witness_ = GvbReportWitness::BEST;
            } else if (gvb_best_gorb_ < gvb_diis_gorb_norm_) {
                const double gorb_last = gvb_diis_gorb_norm_;
                execute_landed_rewind(GvbReportWitness::BEST);
                if (reports(4))
                    outfile->Printf("  [DIIS-CTRL] iter=%d MAXITER: landing on best (gorb %.3e -> %.3e)\n",
                                    iteration_, gorb_last, gvb_best_gorb_);
            }
        }

        // Best-iterate capture (lowest gorb seen this SCF): the rewind target. Skipped on a null
        // step -- the reported gorb belongs to the rejected iterate, not the restored frame.
        if (!gvb_null_step_ && !outcome_guard_.refuse_capture() &&
            (gvb_best_gorb_ < 0.0 || gvb_diis_gorb_norm_ < gvb_best_gorb_)) {
            gvb_best_gorb_ = gvb_diis_gorb_norm_;
            gvb_best_E_ = e_sa_cur;
            gvb_best_Ca_ = Ca_->clone();
            gvb_best_fons_ = capture_all_fons();
            reks::StepContext snap_ctx;
            snap_ctx.Ca_ref = &Ca_ref_;
            snap_ctx.cum_kappa = &orbital_diis_cum_kappa_;
            gvb_best_engine_memento_ = diis_controller_.active()->snapshot(snap_ctx);
            outcome_guard_.on_capture(gvb_best_E_, gvb_best_gorb_);
        }

        if (reports(4) && lambda_ipr_ > 0.0) {
            double** Fg_ptr = F_gen_->pointer(0);
            int n_act_loc = static_cast<int>(active_mo_indices_.size());
            double g_orb_max = 0.0;
            for (int i = 0; i < n_act_loc; ++i)
                for (int j = i + 1; j < n_act_loc; ++j) {
                    int ai = active_mo_indices_[i];
                    int aj = active_mo_indices_[j];
                    double g = -2.0 * (Fg_ptr[ai][aj] - Fg_ptr[aj][ai]);
                    g_orb_max = std::max(g_orb_max, std::abs(g));
                }
            print_ipr_iteration_diagnostic(iteration_, g_orb_max);
        }

        if (!gvb_null_step_) {
            // Collapsed solve through the active adapter: build payload + error, store,
            // extrapolate (else base map), apply -- CFM diagonalizes F^opt, ORB accumulates
            // kappa for the deferred expm rotation.
            std::vector<double> gamma_aa, gamma_ca;
            compute_gamma_vectors(gamma_aa, gamma_ca);
            std::vector<double> ipr_diag_aa;
            ipr_hessian_diag_aa(ipr_diag_aa);

            std::vector<double> fon_dbg;
            if (reports(4) && !orbital_runtime_active_) fon_dbg = n_fon_vector();

            ctx.F_gen             = F_gen_;
            ctx.curv_diag         = &reel_.curv_diag;
            ctx.active_mo_indices = &active_mo_indices_;
            ctx.Ncore             = Ncore_;
            ctx.nmo               = nmo;
            ctx.gamma_aa          = &gamma_aa;
            ctx.gamma_ca          = &gamma_ca;
            ctx.ipr_diag_aa       = &ipr_diag_aa;
            ctx.SC                = SC;
            ctx.F_reks_MO         = reel_.F_reks_MO;
            ctx.reel_F_reks       = reel_.F_reks;
            ctx.Fa                = &Fa_;
            ctx.Fb                = &Fb_;
            ctx.iteration         = iteration_;
            ctx.gorb              = gvb_diis_gorb_norm_;
            ctx.n_fon_dbg         = fon_dbg.empty() ? nullptr : &fon_dbg;

            reks::StepResult sr = diis_controller_.step(ctx);
            gvb_prev_did_extrap_         = sr.extrap_ok;
            orbital_cap_fired_this_iter_ = sr.cap_fired;
        } else {
            // Null step: no solve.
            gvb_prev_did_extrap_ = false;
            orbital_cap_fired_this_iter_ = false;
        }
        gvb_report_pair(gvb_report_witness_);
        timer_off("REKS: gvb_diis_step");
    } else {
        auto F_reks_AO = linalg::triplet(SC, reel_.F_reks_MO, SC, false, false, true);
        reel_.F_reks->copy(F_reks_AO);
        Fa_->copy(reel_.F_reks);
        Fb_->copy(Fa_);
    }

    if (reports(4)) {
        double** Fmo = reel_.F_reks_MO->pointer(0);
        int n_act = active_mo_indices_.size();

        outfile->Printf("  [F_REKS] iter=%d        ", iteration_);
        for (int j = 0; j < n_act; ++j) {
            outfile->Printf("    %4d        ", active_mo_indices_[j]);
        }
        outfile->Printf("\n");
        for (int i = 0; i < n_act; ++i) {
            int mi = active_mo_indices_[i];
            outfile->Printf("  [F_REKS] iter=%d %4d", iteration_, mi);
            for (int j = 0; j < n_act; ++j) {
                int mj = active_mo_indices_[j];
                outfile->Printf("  %12.6f  ", Fmo[mi][mj]);
            }
            outfile->Printf("\n");
        }

        // Pair gaps + max off-diag (active block) + max core-active/active-virt couplings.
        int np_local = static_cast<int>(sa_cassette_.geminals_active_gen(0).size());
        outfile->Printf("  [F_REKS] iter=%d", iteration_);
        for (int p = 0; p < np_local; ++p) {
            int g = sa_cassette_.geminals_active_gen(0)[p];
            const auto orbs = sa_cassette_.geminal_orbital_span(g);
            int pp = orbs[0];
            int qq = orbs[1];
            int ip = active_mo_indices_[pp];
            int iq = active_mo_indices_[qq];
            outfile->Printf(" GVB(%d,%d)[%d,%d]=%.6f", pp, qq, ip, iq, Fmo[ip][ip] - Fmo[iq][iq]);
        }

        double maxOff = 0.0;
        for (int i = 0; i < n_act; ++i) {
            for (int j = i + 1; j < n_act; ++j) {
                maxOff = std::max(maxOff, std::abs(Fmo[active_mo_indices_[i]][active_mo_indices_[j]]));
            }
        }
        outfile->Printf(" maxoff=%.6f", maxOff);

        double max_ca = 0.0, max_av = 0.0;
        int first_active = active_mo_indices_.front();
        int last_active = active_mo_indices_.back();
        for (int a : active_mo_indices_) {
            for (int c = 0; c < first_active; ++c) {
                max_ca = std::max(max_ca, std::abs(Fmo[c][a]));
            }
            for (int v = last_active + 1; v < N; ++v) {
                max_av = std::max(max_av, std::abs(Fmo[a][v]));
            }
        }
        outfile->Printf(" max_ca=%.6f max_av=%.6f\n", max_ca, max_av);

        const double pr_min = active_pr_min();
        if (pr_min >= 0.0)
            outfile->Printf("  [PR] iter=%d PR_min=%.6f\n", iteration_, pr_min);
    }

    if (reports(5)) {
        outfile->Printf("\n  === REKS Coupling Fock Matrix ===\n");
        outfile->Printf("  tr(F_reks_AO) = %15.10f\n", reel_.F_reks->trace());
        outfile->Printf("  tr(F_reks_MO) = %15.10f\n", reel_.F_reks_MO->trace());
        const auto& lagr = reel_.lagrangians;
        for (size_t i = 0; i < lagr.size(); ++i) {
            outfile->Printf("  lagrangian[%zu] = %15.10f\n", i, lagr[i]);
        }

        double** Fmo = reel_.F_reks_MO->pointer(0);
        outfile->Printf("  REKS Fock diagonal: ");
        for (int i = 0; i < std::min(8, N); ++i) {
            outfile->Printf("F(%d)=%10.6f ", i, Fmo[i][i]);
        }
        outfile->Printf("\n");
        outfile->Printf("  REKS Fock active block:\n");
        for (size_t i = 0; i < active_mo_indices_.size(); ++i) {
            int mi = active_mo_indices_[i];
            for (size_t j = 0; j < active_mo_indices_.size(); ++j) {
                int mj = active_mo_indices_[j];
                outfile->Printf("    F(%d,%d)=%10.6f", mi, mj, Fmo[mi][mj]);
            }
            outfile->Printf("\n");
        }

        double max_asym = 0.0;
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                double asym = std::abs(Fmo[i][j] - Fmo[j][i]);
                if (asym > max_asym) max_asym = asym;
            }
        }
        outfile->Printf("  Max MO asymmetry: %.3e\n", max_asym);
    }

    timer_off("REKS: form_F");
}

// [F,D]_S via HF::form_FDSmSDF, rescaled to the gate rms under TRAH or GVB-DIIS.
SharedMatrix REKS::form_FDSmSDF(SharedMatrix Fso, SharedMatrix Dso) {
    auto result = HF::form_FDSmSDF(Fso, Dso);

    // TRAH: rms = max(sqrt(||g_orb||^2 + ||g_fon||^2), ||V - I||_F) / nmo, V the same-role
    // canonicalizer of the current orbitals.
    if (trah_live() && iteration_ > 0) {
        double canon_residual = 0.0;
        if (auto V = same_role_canonicalizer()) {
            double** Vp = V->pointer(0);
            for (int k = 0; k < V->rowdim(); ++k) Vp[k][k] -= 1.0;
            canon_residual = std::sqrt(V->sum_of_squares());
        }
        const double g_joint = std::hypot(trah_gorb_norm_, trah_gfon_norm_);
        const double gate_rms = gorb_rms(std::max(g_joint, canon_residual));
        set_scalar_variable("REKS GORB FRO", trah_gorb_norm_);
        set_scalar_variable("REKS GATE RMS", gate_rms);
        const double current_rms = result->rms();
        if (current_rms > 1e-15)
            result->scale(gate_rms / current_rms);
        else
            result->set(gate_rms);
        if (reports(4))
            outfile->Printf("  [TRAH] iter=%d gate ||g_orb||=%.2e ||g_fon||=%.2e ||V-I||=%.2e\n",
                            iteration_, trah_gorb_norm_, trah_gfon_norm_, canon_residual);
    }

    // GVB-DIIS: rescale the commutator so rms(result) == ||g_orb||_F / nmo
    // (stock D_CONVERGENCE units).
    if (ctrl_state_.is_active() && gvb_diis_gorb_norm_ > 0.0) {
        set_scalar_variable("REKS GORB FRO", gvb_diis_gorb_norm_);
        const double true_rms = gorb_rms(gvb_diis_gorb_norm_);
        // Streak advances once per iteration_; repeat calls this iteration_ are no-ops.
        if (gvb_gate_streak_iter_ != iteration_) {
            gvb_gate_streak_iter_ = iteration_;
            const bool joint = gvb_gate_dE_valid_ && std::abs(gvb_gate_dE_) < gvb_e_conv_ &&
                               true_rms < gvb_d_conv_;
            ctrl_state_.set_gate_streak(joint ? ctrl_state_.gate_streak() + 1 : 0);
        }
        set_scalar_variable("REKS GATE RMS", true_rms);
        double current_rms = result->rms();
        if (current_rms > 1e-15) {
            result->scale(true_rms / current_rms);
        }
    }

    return result;
}

// Build Ca_ from Fa_: iter<=0 dispatch, optional TRAH/ORB-DIIS, F_MO diag with staircase shift, SwapOrbs.
void REKS::form_C(double shift) {
    timer_on("REKS: form_C");
    ScopedStage _ss_form_C(reports(4) ? &scf_iter_times_ : nullptr, "form_C");
    // iter<=0 dispatch: READ-guess path if guess_Ca_ provided (keeps user MO layout),
    // else cold-start blind-diag of Fa_.
    if (iteration_ <= 0) {
        if (guess_Ca_) {
            if (reports(4)) {
                outfile->Printf(
                    "  [FORM_C] iter=%d READ-guess path: frozen active block (guess_fon_=%s)\n",
                    iteration_, has_read_fon_guess() ? "SET" : "nullptr");
            }
            form_C_read_guess_update();
            timer_off("REKS: form_C");
            return;
        }

        if (reports(4)) {
            outfile->Printf("  [FORM_C] iter=%d cold path: blind-diag of Fa_\n", iteration_);
        }
        diagonalize_F(Fa_, Ca_, epsilon_a_);
        find_occupation();

        if (reports(4)) {
            int N_guess = nmopi_[0];
            int first_virt_g = active_mo_indices_.empty() ? Ncore_ : (active_mo_indices_.back() + 1);
            double* eps_g = epsilon_a_->pointer(0);
            outfile->Printf("  [LEVEL_SHIFT] iter=%d GUESS eps:", iteration_);
            for (int c = std::max(0, Ncore_ - 4); c < Ncore_; ++c)
                outfile->Printf(" core[%d]=%+.6f", c, eps_g[c]);
            for (int a : active_mo_indices_) outfile->Printf(" act[%d]=%+.6f", a, eps_g[a]);
            for (int v = first_virt_g; v < N_guess && v < first_virt_g + 4; ++v)
                outfile->Printf(" virt[%d]=%+.6f", v, eps_g[v]);
            outfile->Printf("\n");
        }

        timer_off("REKS: form_C");
        return;
    }

    // Null step: form_F already restored the state -- hold Ca_/Cb_/epsilons untouched.
    if (ctrl_state_.is_active() && gvb_null_step_) {
        gvb_null_step_ = false;
        if (reports(4))
            outfile->Printf("  [GVB-DIIS] iter=%d form_C: null step, orbitals held\n", iteration_);
        timer_off("REKS: form_C");
        return;
    }

    // ORBITAL-DIIS path (Ionova-Carter): cumulative kappa rotates Ca_, bypassing Fock-diag.
    if (ctrl_state_.is_active() && orbital_runtime_active_) {
        const int N_orb = Ca_->colspi()[0];
        auto Ca_new = orb_adapter_.apply_rotation(
            Ca_ref_, orbital_diis_cum_kappa_, active_mo_indices_, Ncore_, N_orb);
        Ca_->copy(Ca_new);

        // Eigenvalue placeholder: eps_i = (Ca_^T Fa_ Ca_)_ii via Y = Fa_ Ca_ once and a
        // column dot per i; no full nmo x nmo congruence product is built.
        {
            const int nso_orb = Ca_->rowspi()[0];
            std::vector<double> Y(static_cast<size_t>(nso_orb) * N_orb);
            double** Cap_orb = Ca_->pointer(0);
            C_DGEMM('N', 'N', nso_orb, N_orb, nso_orb, 1.0, Fa_->pointer(0)[0], nso_orb,
                    Cap_orb[0], N_orb, 0.0, Y.data(), N_orb);
            double* eps_a_orb = epsilon_a_->pointer(0);
            for (int i = 0; i < N_orb; ++i)
                eps_a_orb[i] = C_DDOT(nso_orb, &Cap_orb[0][i], N_orb, Y.data() + i, N_orb);
        }
        epsilon_b_->copy(*epsilon_a_);

        find_occupation();
        if (reports(4)) {
            double max_kappa = 0.0;
            for (double v : orbital_diis_cum_kappa_) max_kappa = std::max(max_kappa, std::abs(v));
            outfile->Printf("  [ORB-DIIS] iter=%d form_C: applied expm(K), max|kappa_cum|=%.4f\n",
                            iteration_, max_kappa);
        }
        timer_off("REKS: form_C");
        return;
    }

    // TRAH joint kappa+FON step before Fock diag, so F_MO sees rotated Ca_.
    if (trah_live() && iteration_ > 0) {
        combined_step();
    }

    int N = nmopi_[0];

    // F_MO = Ca^T Fa Ca: diagonalize in current MO basis (numerical stability vs raw Fa).
    auto F_MO_diis = linalg::triplet(Ca_, Fa_, Ca_, true, false, false);

    // Freeze active-active off-diag so Fock diag does not undo TRAH rotations.
    if (use_trah_ && iteration_ > 0 && !trah_kappa_disabled_ && !ctrl_state_.is_active()) {
        int n_act = static_cast<int>(active_mo_indices_.size());
        double** Fmo = F_MO_diis->pointer(0);
        for (int i = 0; i < n_act; ++i)
            for (int j = 0; j < n_act; ++j)
                if (i != j) Fmo[active_mo_indices_[i]][active_mo_indices_[j]] = 0.0;
    }

    auto U = std::make_shared<Matrix>("Eigenvectors", N, N);
    auto eps = std::make_shared<Vector>("Eigenvalues", N);

    double** Fmo_guard = F_MO_diis->pointer(0);

    std::vector<int> ls_window;
    for (int c = std::max(0, Ncore_ - 4); c < Ncore_; ++c) ls_window.push_back(c);
    for (int a : active_mo_indices_) ls_window.push_back(a);
    int ls_first_virt = active_mo_indices_.empty() ? Ncore_ : (active_mo_indices_.back() + 1);
    for (int v = ls_first_virt; v < N && v < ls_first_virt + 4; ++v) ls_window.push_back(v);

    auto ls_print_diag = [&](const char* stage, double* eps_or_diag, bool is_eps) {
        outfile->Printf("  [LEVEL_SHIFT] iter=%d %s", iteration_, stage);
        for (int idx : ls_window) {
            const char* tag = (idx < Ncore_) ? "core" : (idx >= ls_first_virt) ? "virt" : "act";
            double val = is_eps ? eps_or_diag[idx] : Fmo_guard[idx][idx];
            outfile->Printf(" %s[%d]=%+.6f", tag, idx, val);
        }
        outfile->Printf("\n");
    };

    if (reports(4)) {
        ls_print_diag("before_shift F_diag:", nullptr, false);
    }

    // Staircase level-shift (orbital_guard_.pre_diag/post_diag) prevents near-degenerate
    // active/virtual F_MO eigenvalues from swapping orbital identity across iterations:
    //   F_MO[i][i] += shift[i]     shift[i] = (k+1)*user_shift for active slot k, re-dealt
    //                               within a GVB unit by diagonal-F rank; flat virtual
    //                               shift = (n_act+1)*user_shift
    //   diagonalize F_MO -> U, eps_raw
    //   eps_raw[j] -= sum_i U[i][j]^2 * shift[i]        (undo the shift)
    //   MOM: reorder U columns / eps_raw by max_i |U[i][j]|
    // A unit is one geminal's active-position orbital indices, so a geminal of any
    // width is one unit.
    std::vector<std::vector<int>> gvb_units;
    for (int u = 0; u < static_cast<int>(sa_cassette_.geminals_active_gen(0).size()); ++u) {
        int g = sa_cassette_.geminals_active_gen(0)[u];
        const auto orbs = sa_cassette_.geminal_orbital_span(g);
        gvb_units.emplace_back(orbs.begin(), orbs.end());
    }
    double applied_shift = orbital_guard_.pre_diag(Fmo_guard, N, Ncore_, active_mo_indices_, gvb_units,
                                                   iteration_, shift);

    if (reports(4)) {
        ls_print_diag("after_shift  F_diag:", nullptr, false);
    }

    if (reports(4) && applied_shift > 0.0) {
        if (std::abs(applied_shift - shift) > 1e-6) {
            outfile->Printf("  [FORM_C] iter=%d adaptive_shift: %.4f (user=%.3f)\n", iteration_, applied_shift, shift);
        }
        for (const auto& inv : orbital_guard_.inverted_pairs()) {
            outfile->Printf("  [FORM_C] iter=%d staircase_swap: pair(%d,%d) F(%d)=%.6f > F(%d)=%.6f\n", iteration_,
                            inv.p, inv.q, active_mo_indices_[inv.p], inv.F_p, active_mo_indices_[inv.q], inv.F_q);
        }
    }

    F_MO_diis->diagonalize(U, eps);

    double** Up = U->pointer(0);
    double* eps_raw = eps->pointer();

    if (reports(4)) {
        outfile->Printf("  [LEVEL_SHIFT] iter=%d after_diag (shifted) eps:", iteration_);
        for (int idx : ls_window) {
            const char* tag = (idx < Ncore_) ? "core" : (idx >= ls_first_virt) ? "virt" : "act";
            outfile->Printf(" %s[%d]=%+.6f", tag, idx, eps_raw[idx]);
        }
        outfile->Printf("\n");

        // U eigenvector block: rows = old MO (basis index), cols = new MO (slot index)
        outfile->Printf("  [LEVEL_SHIFT] iter=%d U overlap (rows=old MO, cols=new MO):\n", iteration_);
        outfile->Printf("                       ");
        for (int j : ls_window) outfile->Printf(" %9d", j);
        outfile->Printf("\n");
        for (int i : ls_window) {
            const char* tag = (i < Ncore_) ? "core" : (i >= ls_first_virt) ? "virt" : "act ";
            outfile->Printf("           %s[%4d]", tag, i);
            for (int j : ls_window) outfile->Printf(" %+9.4f", Up[i][j]);
            outfile->Printf("\n");
        }
    }

    // Exact level-shift undo: eps[j] -= sum_i |U[i][j]|^2 * shift[i].
    if (applied_shift > 0.0) {
        const std::vector<double>& shifts = orbital_guard_.applied_shifts();
        // i-outer: U is row-major, so each row is one contiguous stream.
        std::vector<double> sub(N, 0.0);
        for (int i = 0; i < N; ++i) {
            if (shifts[i] == 0.0) continue;
            const double s = shifts[i];
            const double* ui = Up[i];
            for (int j = 0; j < N; ++j) sub[j] += s * ui[j] * ui[j];
        }
        for (int j = 0; j < N; ++j) eps_raw[j] -= sub[j];
        if (reports(4)) {
            outfile->Printf("  [LEVEL_SHIFT] iter=%d shift_undo  eps:", iteration_);
            for (int idx : ls_window) {
                const char* tag = (idx < Ncore_) ? "core" : (idx >= ls_first_virt) ? "virt" : "act";
                outfile->Printf(" %s[%d]=%+.6f", tag, idx, eps_raw[idx]);
            }
            outfile->Printf("\n");
        }
    }

    auto mixing = orbital_guard_.post_diag(Up, eps_raw, N, Ncore_, active_mo_indices_);

    if (reports(4)) {
        outfile->Printf("  [LEVEL_SHIFT] iter=%d after_reorder eps:", iteration_);
        for (int idx : ls_window) {
            const char* tag = (idx < Ncore_) ? "core" : (idx >= ls_first_virt) ? "virt" : "act";
            outfile->Printf(" %s[%d]=%+.6f", tag, idx, eps_raw[idx]);
        }
        outfile->Printf("\n");

        // Final U after phase fix + MOM reorder (rows=old MO, cols=new slot).
        outfile->Printf("  [LEVEL_SHIFT] iter=%d U overlap final (after phase+MOM):\n", iteration_);
        outfile->Printf("                       ");
        for (int j : ls_window) outfile->Printf(" %9d", j);
        outfile->Printf("\n");
        for (int i : ls_window) {
            const char* tag = (i < Ncore_) ? "core" : (i >= ls_first_virt) ? "virt" : "act ";
            outfile->Printf("           %s[%4d]", tag, i);
            for (int j : ls_window) outfile->Printf(" %+9.4f", Up[i][j]);
            outfile->Printf("\n");
        }
    }

    if (use_gvb_diis_ && mixing.n_swaps > 0) {
        gvb_diis_had_swaps_ = true;
    }

    if (reports(4)) {
        int n_act = static_cast<int>(active_mo_indices_.size());
        outfile->Printf("  [FORM_C] iter=%d post_diag: eps=", iteration_);
        for (int k = 0; k < n_act; ++k) outfile->Printf(" %.6f", eps_raw[active_mo_indices_[k]]);
        outfile->Printf(" max_mix=%.4f mix_target=%d swaps=%d\n", mixing.max_active_mixing, mixing.max_mixing_target,
                        mixing.n_swaps);

        if (mixing.max_active_mixing > 0.1) {
            int first_virt = active_mo_indices_.back() + 1;
            for (int a : active_mo_indices_) {
                double max_mix = 0.0;
                int max_j = -1;
                for (int j = 0; j < N; ++j) {
                    if (j == a) continue;
                    if (std::abs(Up[a][j]) > max_mix) {
                        max_mix = std::abs(Up[a][j]);
                        max_j = j;
                    }
                }
                if (max_mix > 0.1) {
                    const char* block = (max_j < Ncore_) ? "core" : (max_j >= first_virt) ? "virt" : "active";
                    outfile->Printf("  [FORM_C] iter=%d mixing: MO %d diag=%.3f max_offdiag=%.3f -> MO %d (%s)\n",
                                    iteration_, a, Up[a][a], max_mix, max_j, block);
                }
            }
        }
    }

    auto C_new = linalg::doublet(Ca_, U, false, false);
    Ca_->copy(C_new);

    // eps already shift-clean: level-shift undo + reorder applied.
    double* eps_p = eps->pointer();
    double* eps_a = epsilon_a_->pointer(0);
    if (ctrl_state_.is_active() && !orbital_runtime_active_ && reel_.F_reks_MO) {
        // CFM runtime (native CFM or ORBITAL fallen back to CFM): Fa_=F^g carries an
        // artificial diag i*ls, so take eps from F_reks projected to the new MO basis:
        // F_phys_new = U^T reel_.F_reks_MO U, eps_i = u_i . (F_reks_MO U)[:,i]. Only the
        // diagonal is read; no full nmo x nmo congruence product is built.
        double** Up_c = U->pointer(0);
        std::vector<double> Y(static_cast<size_t>(N) * N);
        C_DGEMM('N', 'N', N, N, N, 1.0, reel_.F_reks_MO->pointer(0)[0], N, Up_c[0], N, 0.0,
                Y.data(), N);
        for (int i = 0; i < N; ++i) eps_a[i] = C_DDOT(N, &Up_c[0][i], N, Y.data() + i, N);
    } else {
        for (int i = 0; i < N; ++i) {
            eps_a[i] = eps_p[i];
        }
    }
    epsilon_b_->copy(*epsilon_a_);

    if (trah_live()) canonicalize_same_role_frame();

    if (reports(4)) {
        int n_act = active_mo_indices_.size();
        // U diagonal: 1.0 = no rotation, cos(theta) for rotation angle theta.
        char buf[48];
        std::string u_str;
        snprintf(buf, sizeof(buf), "  [FORM_C] iter=%d U_diag:", iteration_);
        u_str = buf;
        for (int i = 0; i < n_act; ++i) {
            int mi = active_mo_indices_[i];
            snprintf(buf, sizeof(buf), " U(%d,%d)=%.6f", mi, mi, Up[mi][mi]);
            u_str += buf;
        }
        u_str += " | offdiag:";
        for (int i = 0; i < n_act; ++i) {
            for (int j = i + 1; j < n_act; ++j) {
                int mi = active_mo_indices_[i];
                int mj = active_mo_indices_[j];
                snprintf(buf, sizeof(buf), " U(%d,%d)=%.6f", mi, mj, Up[mi][mj]);
                u_str += buf;
            }
        }
        outfile->Printf("%s\n", u_str.c_str());
    }

    if (reports(5)) {
        outfile->Printf("\n  === MO-basis Orbital Update ===\n");
        int first_active = active_mo_indices_.front();
        int last_active = active_mo_indices_.back();
        outfile->Printf("  Eigenvalues around active space:\n");
        for (int i = std::max(0, first_active - 2); i < std::min(N, last_active + 3); ++i) {
            outfile->Printf("    eps(%d) = %10.6f\n", i, eps_p[i]);
        }
    }

    timer_off("REKS: form_C");
}

void REKS::form_C_read_guess_update() {
    timer_on("REKS: form_C_read_guess_update");
    ScopedStage _ss_fcrgu(reports(4) ? &scf_iter_times_ : nullptr, "form_C_read_guess_update");
    const int N = nmopi_[0];
    const int n_act = static_cast<int>(active_mo_indices_.size());

    // F_MO is built only for diagnostics + epsilon_a_ estimate; Ca_ untouched.
    auto F_MO = linalg::triplet(Ca_, Fa_, Ca_, true, false, false);
    double** Fmo = F_MO->pointer(0);

    double max_off_aa = 0.0;
    double max_off_av = 0.0;
    int last_active = (n_act > 0) ? active_mo_indices_.back() : -1;
    for (int i = 0; i < n_act; ++i) {
        int mi = active_mo_indices_[i];
        for (int j = 0; j < n_act; ++j) {
            if (i == j) continue;
            int mj = active_mo_indices_[j];
            max_off_aa = std::max(max_off_aa, std::abs(Fmo[mi][mj]));
        }
        for (int v = last_active + 1; v < N; ++v) {
            max_off_av = std::max(max_off_av, std::abs(Fmo[mi][v]));
        }
    }

    // F_MO diagonal -> epsilon_a_ (exact for selfread, 1st-order otherwise).
    double* eps_a = epsilon_a_->pointer(0);
    for (int i = 0; i < N; ++i) {
        eps_a[i] = Fmo[i][i];
    }
    epsilon_b_->copy(*epsilon_a_);

    find_occupation();

    if (reports(4)) {
        outfile->Printf(
            "  [FORM_C] iter=%d read_guess_update: NO-OP on Ca_ (joint kappa+FON "
            "delegated to combined_step iter>=1)\n",
            iteration_);
        outfile->Printf(
            "  [FORM_C] iter=%d read_guess_update: F_MO max_off_aa=%.3e max_off_av=%.3e\n",
            iteration_, max_off_aa, max_off_av);
        outfile->Printf("  [FORM_C] iter=%d read_guess_update: F_MO active diag =",
                        iteration_);
        for (int i = 0; i < n_act; ++i) {
            int mi = active_mo_indices_[i];
            outfile->Printf(" %+.6f", Fmo[mi][mi]);
        }
        outfile->Printf("\n");

        int first_virt_r = active_mo_indices_.empty() ? Ncore_ : (active_mo_indices_.back() + 1);
        outfile->Printf("  [LEVEL_SHIFT] iter=%d GUESS_read eps:", iteration_);
        for (int c = std::max(0, Ncore_ - 4); c < Ncore_; ++c)
            outfile->Printf(" core[%d]=%+.6f", c, eps_a[c]);
        for (int a : active_mo_indices_) outfile->Printf(" act[%d]=%+.6f", a, eps_a[a]);
        for (int v = first_virt_r; v < N && v < first_virt_r + 4; ++v)
            outfile->Printf(" virt[%d]=%+.6f", v, eps_a[v]);
        outfile->Printf("\n");
    }
    timer_off("REKS: form_C_read_guess_update");
}

// SAD-guess branch returns the RHF-style component energy of Da_; the converged
// branch returns the SA total E_total = E_SA + E_pen (E_SA = sum_L C_L E_L),
// or the stand-on-best override when armed.
double REKS::compute_E() {
    if (sad_ && iteration_ <= 0) {
        double one_electron_E = 2.0 * Da_->vector_dot(H_);
        double kinetic_E = 2.0 * Da_->vector_dot(T_);
        double coulomb_E = 2.0 * Da_->vector_dot(J_);

        double XC_E = 0.0;
        if (functional_->needs_xc() && rv_potential_) {
            XC_E = rv_potential_->quadrature_values()["FUNCTIONAL"];
        }

        double exchange_E = 0.0;
        double alpha = functional_->x_alpha();
        double beta_lrc = functional_->x_beta();

        if (functional_->is_x_hybrid() && K_) {
            exchange_E -= alpha * Da_->vector_dot(K_);
        }
        if (functional_->is_x_lrc()) {
            if (jk_->get_do_wK() && jk_->get_wcombine()) {
                exchange_E -= Da_->vector_dot(wK_);
            } else {
                exchange_E -= beta_lrc * Da_->vector_dot(wK_);
            }
        }

        double dashD_E = scalar_variable("-D Energy");

        energies_["Nuclear"] = nuclearrep_;
        energies_["Kinetic"] = kinetic_E;
        energies_["One-Electron"] = one_electron_E;
        energies_["Two-Electron"] = coulomb_E + exchange_E;
        energies_["XC"] = XC_E;
        energies_["-D"] = dashD_E;

        return nuclearrep_ + one_electron_E + coulomb_E + exchange_E + XC_E + dashD_E;
    }

    double kinetic_E = 2.0 * Da_->vector_dot(T_);
    energies_["Kinetic"] = kinetic_E;

    // E_SA = sum over the SCF pool of C_L * E_L (SI-only microstates are not
    // in sa_cassette_.microstates() and so do not contribute).
    double E_SA = reks::scf::compute_E_SA(sa_cassette_, reel_.E_L, reel_.C_L);

    // SA-decomposed energy components, weighted by C_L:
    //   E_1e_L = tr(Da*H) + tr(Db*H)
    //   E_2e_pure_L = 0.5*(Da*Fa + Db*Fb - E_1e_L) - 0.5*tr(D_L*V_xc_L)   (pure 2e, RHF/UHF convention)
    const bool needs_xc = functional_->needs_xc();
    double one_electron_E = 0.0;
    double two_electron_E = 0.0;
    double xc_E = 0.0;
    for (int L : sa_cassette_.microstates()) {
        double C_L = reel_.C_L[L];
        if (C_L == 0.0) continue;
        int alpha_idx = base_idx(L, /*alpha=*/true);
        int beta_idx  = base_idx(L, /*alpha=*/false);

        double E_1e_L = reel_.base_density_e1[alpha_idx] + reel_.base_density_e1[beta_idx];
        double E_Fa   = reel_.E_Fa_L[L];
        double E_Fb   = reel_.E_Fb_L[L];
        double E_2e_L_code = 0.5 * (E_Fa + E_Fb - E_1e_L);

        double tr_D_Vxc = 0.0;
        if (needs_xc && uv_potential_) {
            tr_D_Vxc = reel_.tr_D_Vxc_a_L[L] + reel_.tr_D_Vxc_b_L[L];
        }
        double E_2e_pure_L = E_2e_L_code - 0.5 * tr_D_Vxc;

        one_electron_E += C_L * E_1e_L;
        two_electron_E += C_L * E_2e_pure_L;
        if (needs_xc) {
            xc_E += C_L * reel_.E_xc_L[L];
        }
    }

    double dashD_E = scalar_variable("-D Energy");
    double E_pen   = compute_ipr_penalty_energy();
    double E_total = E_SA + E_pen + dashD_E;

    energies_["Nuclear"]      = nuclearrep_;
    energies_["One-Electron"] = one_electron_E;
    energies_["Two-Electron"] = two_electron_E;
    energies_["XC"]           = xc_E;
    energies_["-D"]           = dashD_E;
    energies_["REKS SA"]      = E_SA;
    energies_["IPR Penalty"]  = E_pen;
    energies_["Total Energy"] = E_total;

    if (reports(5)) {
        outfile->Printf("\n  === REKS State-Averaged Energy ===\n");
        outfile->Printf("  E_SA    = %20.12f\n", E_SA);
        outfile->Printf("  E_pen   = %20.12f\n", E_pen);
        outfile->Printf("  E_total = %20.12f\n", E_total);
    }

    // Stand-on-best: report the best iterate's energy so the SCF gate sees one coherent
    // (E, Dnorm) pair.
    const double E_report = gvb_report_E_override_armed_ ? gvb_report_E_override_ : E_total;

    // dE latch: shifts prev <- cur only on the first compute_E() call of a new iteration_.
    if (gvb_gate_E_iter_ != iteration_) {
        gvb_gate_dE_valid_ = (gvb_gate_E_iter_ >= 0);
        gvb_gate_E_prev_ = gvb_gate_E_cur_;
        gvb_gate_E_iter_ = iteration_;
    }
    gvb_gate_E_cur_ = E_report;
    if (gvb_gate_dE_valid_) gvb_gate_dE_ = E_report - gvb_gate_E_prev_;

    return E_report;
}

void REKS::print_sa_diagnostics() {
    int n_sa = n_sa_microstates();
    if (n_sa < 2) return;
    if (!catalog_.data || reel_.E_L.empty()) return;

    double E_SA = reks::scf::compute_E_SA(sa_cassette_, reel_.E_L, reel_.C_L);

    // last_computed_dE_ must be set before prev_E_total_ is overwritten below.
    last_computed_dE_ = (iteration_ > 1 && std::abs(prev_E_total_) > 1e-10) ? (E_SA - prev_E_total_) : 0.0;
    if (iteration_ > 1 && std::abs(prev_E_total_) > 1e-10) {
        if (iteration_ > 2 && std::abs(prev_dE_) > 1e-10 && last_computed_dE_ * prev_dE_ < 0) {
            energy_oscillation_count_++;
            outfile->Printf("  *** E_SA OSCILLATION (total: %d) ***\n", energy_oscillation_count_);
        }
        prev_dE_ = last_computed_dE_;
    }
    prev_E_total_ = E_SA;
}

void REKS::print_iteration_diagnostics() {
    double E_SA = reks::scf::compute_E_SA(sa_cassette_, reel_.E_L, reel_.C_L);
    double dE = last_computed_dE_;

    outfile->Printf("  [REKS] iter=%d E_SA=%.14f dE=%+.6e", iteration_, E_SA, dE);

    // Per-sector gen-0 free FON value + delta vs previous iteration. prev_fon_ stores
    // every sector's gen-0 free FONs concatenated in sector order (df is a printed
    // delta only, no gate); the sector tag is emitted only in a multi-sector run.
    const int n_sec = sa_cassette_.n_sectors();
    std::vector<double> cur_fon;
    int flat = 0;
    for (int sec = 0; sec < n_sec; ++sec) {
        const auto fv = fon_vector(sec, 0);
        if (fv.empty()) continue;
        if (n_sec > 1) outfile->Printf(" sector%d", sec);
        for (size_t p = 0; p < fv.size(); ++p) {
            const double fp = fv[p];
            const double prev_fp =
                (flat < static_cast<int>(prev_fon_.size())) ? prev_fon_[flat] : fp;
            outfile->Printf(" f%zu=%.8f df%zu=%+.4e", p, fp, p, fp - prev_fp);
            cur_fon.push_back(fp);
            ++flat;
        }
    }

    // Fock eigenvalue gap eps[q] - eps[p] over the shared active spectrum; the gen-0
    // pair union is sector-agnostic (one orbital set).
    {
        double* eps = epsilon_a_->pointer(0);
        const auto& gen0_pool = sa_cassette_.geminals_active_gen(0);
        const int npair = static_cast<int>(gen0_pool.size());
        for (int p = 0; p < npair; ++p) {
            const auto orbs = sa_cassette_.geminal_orbital_span(gen0_pool[p]);
            int mo_p = active_mo_indices_[orbs[0]];
            int mo_q = active_mo_indices_[orbs[1]];
            outfile->Printf(" fgap%d=%+.6f", p, eps[mo_q] - eps[mo_p]);
        }
    }

    if (energy_oscillation_count_ > 0) outfile->Printf(" osc=%d", energy_oscillation_count_);
    outfile->Printf("\n");

    prev_fon_ = std::move(cur_fon);
}

SharedVector REKS::fon_occupation(int s) const {
    SharedVector occ = occupation_a();
    if (s < 0 || s >= static_cast<int>(reel_.fon_state.size())) return occ;
    for (int g : sa_cassette_.geminals_active_gen(0)) {    // gen 0 = n
        const auto& tpl = sa_cassette_.geminal_templates()[g];
        if (tpl.scheme != 0) continue;                 // scheme 0 = canonical SCF pairs
        const int w = sa_cassette_.geminal_width(g);
        for (int k = 0; k < w; ++k)
            occ->set(0, active_mo_indices_[sa_cassette_.geminal_orbital(g, k)],
                     0.5 * get_fon(g, k, 0, s));
    }
    return occ;
}

const reks::SIResult& REKS::primary_si_result() const {
    static const reks::SIResult empty;
    return si_results_.empty() ? empty : si_results_.front();
}

SharedMatrix REKS::SI_hamiltonian() const {
    const reks::SIResult& sir = primary_si_result();
    return flat_matrix("SI Hamiltonian", sir.hamiltonian.data(), sir.n_states, sir.n_states);
}

SharedVector REKS::SI_energies() const {
    const reks::SIResult& sir = primary_si_result();
    int n = sir.n_physical;
    auto E = std::make_shared<Vector>("SI Energies", n);
    std::copy(sir.energies.begin(), sir.energies.begin() + n, E->pointer());
    return E;
}

SharedMatrix REKS::SI_coefficients() const {
    // Rows are the n_vec kept states; columns stay at the config dimension.
    const reks::SIResult& sir = primary_si_result();
    return flat_matrix("SI Coefficients", sir.coeffs.data(), sir.n_vec, sir.n_states);
}

SharedMatrix REKS::SI_overlap() const {
    // sir.overlap is stored by blocks; assembled here into a dense n x n matrix.
    const reks::SIResult& sir = primary_si_result();
    const reks::BlockedMatrix& blocked = sir.overlap;
    const int n = sir.n_states;
    auto S = std::make_shared<Matrix>("SI Overlap", n, n);
    for (int c = 0; c < blocked.n_blocks(); ++c) {
        const std::vector<int>& idx = blocked.blocks[c];
        const int b = static_cast<int>(idx.size());
        const double* const tile = blocked.tile(c);
        for (int r = 0; r < b; ++r)
            for (int s = 0; s < b; ++s)
                S->set(0, idx[r], idx[s], tile[static_cast<size_t>(r) * b + s]);
    }
    return S;
}

REKS::PropertyIntegralCache REKS::build_property_integral_cache(
    const reks::pop::BondViews& bv) const {
    PropertyIntegralCache ints;
    const reks::analysis::Request& tasks = si_analysis_;
    const int N_act  = sa_cassette_.n_active_orbitals();
    const size_t N2  = static_cast<size_t>(N_act) * N_act;

    auto mints = std::make_shared<MintsHelper>(basisset_);

    // AO -> MO. Must use reel_.Ca_fock_transform (same MOs as F_MO / active_mo_indices_).
    auto C = reel_.Ca_fock_transform ? reel_.Ca_fock_transform : Ca_;
    int nso = C->rowspi()[0];
    int nmo = C->colspi()[0];

    // Each AO operator is half-transformed onto the active columns [Ncore_, Ncore_ + N_act)
    // of C and contracted back over them; the full MO matrix is never formed. The core part
    // of a symmetric operator is 2 sum_{p<Ncore_} O_pp = 2 tr(O_ao D_core),
    // D_core = C_core C_core^T.
    double** Cp_d = C->pointer(0);
    const size_t nso2 = static_cast<size_t>(nso) * nso;
    std::vector<double> D_core(Ncore_ > 0 && tasks.needs_moments() ? nso2 : 0);
    if (!D_core.empty())
        C_DGEMM('N', 'T', nso, nso, Ncore_, 1.0, Cp_d[0], nmo, Cp_d[0], nmo, 0.0, D_core.data(),
                nso);
    std::vector<double> T(static_cast<size_t>(nso) * N_act);
    // Operators ao[first .. first + act.size()) -> act, core parts added into core.
    auto active_blocks = [&](const std::vector<SharedMatrix>& ao, size_t first, auto& act,
                             double* core) {
        for (size_t axis = 0; axis < act.size(); ++axis) {
            double* O = ao[first + axis]->pointer(0)[0];
            if (core && Ncore_ > 0) core[axis] += 2.0 * C_DDOT(nso2, O, 1, D_core.data(), 1);
            // act[axis] = C_act^T (O_ao C_act)   (N_act x N_act)
            C_DGEMM('N', 'N', nso, N_act, nso, 1.0, O, nso,
                    &Cp_d[0][Ncore_], nmo, 0.0, T.data(), N_act);
            act[axis].resize(N2);
            C_DGEMM('T', 'N', N_act, N_act, nso, 1.0, &Cp_d[0][Ncore_], nmo, T.data(), N_act,
                    0.0, act[axis].data(), N_act);
        }
    };

    // Multipoles l = 1..L_max, L_max = max(2, order), components concatenated by l in
    // lexicographic Cartesian order (electron charge included): offset of order l is
    // sum_{k<l} (k+1)(k+2)/2 - 1, so dipole = [0, 3), quadrupole = [3, 9), l >= 3 from 9.
    if (tasks.needs_moments()) {
        const int L_max = std::max(2, tasks.multipole_order);
        const Vector3 origin(0.0, 0.0, 0.0);
        std::vector<SharedMatrix> ao_mp = mints->ao_multipoles(L_max, {0.0, 0.0, 0.0});
        const SharedVector nuc = MultipoleInt::nuclear_contribution(molecule_, L_max, origin);
        for (int axis = 0; axis < 3; ++axis) ints.mu_nuc[axis] = nuc->get(axis);
        for (int c = 0; c < 6; ++c) ints.q_nuc[c] = nuc->get(3 + c);
        ints.ao_dipole.assign(ao_mp.begin(), ao_mp.begin() + 3);
        ints.ao_quadrupole.assign(ao_mp.begin() + 3, ao_mp.begin() + 9);
        active_blocks(ao_mp, 0, ints.d_act, ints.mu_core.data());
        active_blocks(ao_mp, 3, ints.q_act, ints.q_core.data());
        if (tasks.multipole_order >= 3) {
            const size_t n_high = ao_mp.size() - 9;
            ints.multipole_order = tasks.multipole_order;
            ints.mp_act.resize(n_high);
            ints.mp_core.assign(n_high, 0.0);
            ints.mp_nuc.assign(nuc->pointer() + 9, nuc->pointer() + 9 + n_high);
            active_blocks(ao_mp, 9, ints.mp_act, ints.mp_core.data());
        }
    }
    if (tasks.needs_velocity()) {
        active_blocks(mints->ao_angular_momentum(), 0, ints.l_act, nullptr);
        active_blocks(mints->ao_nabla(), 0, ints.n_act, nullptr);
    }

    // Populations: N_A(D_I) = N_A(core) + sum_pq rho^(II)_pq g^A_pq.
    if (tasks.needs_populations()) {
        ints.gM = reks::pop::atom_operators(*bv.C_act, *bv.SC_act, atom_to_ao_);
        ints.gL = reks::pop::atom_operators(*bv.HC_act, *bv.HC_act, atom_to_ao_);
        ints.qM_core = reks::pop::atom_traces(*bv.DcS, atom_to_ao_);
        ints.qL_core = reks::pop::atom_traces(*bv.Lc, atom_to_ao_);
        ints.Z = nuclear_charges(*molecule_);
    }
    return ints;
}

REKS::SIProperties REKS::compute_state_properties(
    const reks::SIResult& sir, const std::vector<double>& rho_adiab,
    const PropertyIntegralCache& ints, const reks::pop::BondViews& bv) const {
    namespace an = reks::analysis;
    timer_on("REKS: compute_state_properties");
    ScopedStage _ss_csp(reports(4) ? &post_scf_times_ : nullptr, "state_properties");
    SIProperties out;
    const an::Request& tasks = si_analysis_;

    if (rho_adiab.empty() || sir.n_prop < 1) {
        timer_off("REKS: compute_state_properties");
        return out;
    }

    const int n_rep   = sir.n_prop;
    const int N_act   = sa_cassette_.n_active_orbitals();
    const int n_pairs = n_rep * (n_rep - 1) / 2;
    const size_t N2   = static_cast<size_t>(N_act) * N_act;
    const int n_atom  = molecule_->natom();

    // <I|O|J> = sum_pq rho^(IJ)_pq O_pq, elementwise: a symmetric O reads the
    // symmetric part of the block, an antisymmetric one (nabla, r x nabla) its
    // antisymmetric part, so the same ordered block serves every operator.
    auto block = [&](int I, int J) { return &rho_adiab[(static_cast<size_t>(I) * n_rep + J) * N2]; };
    auto contract = [&](int I, int J, const auto& op, double scale) {
        const double* blk = block(I, J);
        std::array<double, std::tuple_size<std::decay_t<decltype(op)>>::value> v{};
        for (size_t axis = 0; axis < v.size(); ++axis)
            v[axis] = scale * C_DDOT(N2, blk, 1, op[axis].data(), 1);
        return v;
    };
    auto dot = [](const std::array<double, 3>& a, const std::array<double, 3>& b) {
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    };

    // Permanent multipoles: M_I = M_nuc + M_core + <I|M_act|I>.
    if (tasks.needs(an::kDipole)) {
        out.perm_dipole.assign(n_rep, {0.0, 0.0, 0.0});
        for (int I = 0; I < n_rep; ++I) {
            const auto mu_act = contract(I, I, ints.d_act, 1.0);
            for (int axis = 0; axis < 3; ++axis)
                out.perm_dipole[I][axis] = ints.mu_nuc[axis] + ints.mu_core[axis] + mu_act[axis];
        }
    }
    if (tasks.needs(an::kQuadrupole)) {
        out.quad.assign(n_rep, {});
        for (int I = 0; I < n_rep; ++I) {
            const auto q_act = contract(I, I, ints.q_act, 1.0);
            for (int c = 0; c < 6; ++c) out.quad[I][c] = ints.q_nuc[c] + ints.q_core[c] + q_act[c];
        }
    }

    // Transition moments of the pair (I, J), I the lower state, as TDSCF defines
    // them (scf_response.py): mu = <I|mu|J>, p = <I|nabla|J>, m = 0.5 <I|-(r x nabla)|J>
    // with 0.5 the Bohr magneton; f_len = 2/3 dE |mu|^2, f_vel = 2/(3 dE) |p|^2,
    // R_len = mu . m, R_vel = -(p . m)/dE. A degenerate pair has no velocity-gauge
    // strengths (dE = 0 gives non-finite values).
    if (tasks.needs(an::kTransitionDipole)) {
        out.trans_dipole.assign(n_pairs, {0.0, 0.0, 0.0});
        out.osc_str.assign(n_pairs, 0.0);
        for (int I = 0; I < n_rep; ++I)
            for (int J = I + 1; J < n_rep; ++J) {
                const int idx = reks::si_pair_index(I, J, n_rep);
                const auto mu = contract(I, J, ints.d_act, 1.0);
                out.trans_dipole[idx] = mu;
                out.osc_str[idx] = (2.0 / 3.0) * (sir.energies[J] - sir.energies[I]) * dot(mu, mu);
            }
    }
    if (tasks.needs(an::kETdmVel)) {
        out.vel_dipole.assign(n_pairs, {0.0, 0.0, 0.0});
        out.mag_dipole.assign(n_pairs, {0.0, 0.0, 0.0});
        out.osc_vel.assign(n_pairs, 0.0);
        out.rot_len.assign(n_pairs, 0.0);
        out.rot_vel.assign(n_pairs, 0.0);
        for (int I = 0; I < n_rep; ++I)
            for (int J = I + 1; J < n_rep; ++J) {
                const int idx = reks::si_pair_index(I, J, n_rep);
                const auto p = contract(I, J, ints.n_act, 1.0);
                const auto m = contract(I, J, ints.l_act, 0.5);
                const double dE = sir.energies[J] - sir.energies[I];
                out.vel_dipole[idx] = p;
                out.mag_dipole[idx] = m;
                out.osc_vel[idx] = 2.0 / (3.0 * dE) * dot(p, p);
                out.rot_len[idx] = dot(out.trans_dipole[idx], m);
                out.rot_vel[idx] = -dot(p, m) / dE;
            }
    }
    // Q_IJ = <I|Q_act|J> (<I|J> = 0).
    if (tasks.needs(an::kTransitionQuadrupole)) {
        out.tr_quad.assign(n_pairs, {});
        for (int I = 0; I < n_rep; ++I)
            for (int J = I + 1; J < n_rep; ++J)
                out.tr_quad[reks::si_pair_index(I, J, n_rep)] = contract(I, J, ints.q_act, 1.0);
    }

    // Orders l = 3..L: states M_I = M_nuc + M_core + <I|M_act|I>, pairs <I|M_act|J>;
    // component c of order l sits at ints.mp_*[off_l + c].
    if (ints.multipole_order >= 3) {
        const int n_order = ints.multipole_order - 2;
        out.mpole.resize(n_order);
        out.tr_mpole.resize(n_order);
        size_t off = 0;
        for (int l = 3; l <= ints.multipole_order; ++l) {
            const int nc = (l + 1) * (l + 2) / 2;
            std::vector<double>& st = out.mpole[l - 3];
            std::vector<double>& tr = out.tr_mpole[l - 3];
            st.assign(static_cast<size_t>(n_rep) * nc, 0.0);
            tr.assign(static_cast<size_t>(n_pairs) * nc, 0.0);
            for (int I = 0; I < n_rep; ++I) {
                for (int c = 0; c < nc; ++c)
                    st[static_cast<size_t>(I) * nc + c] =
                        ints.mp_nuc[off + c] + ints.mp_core[off + c] +
                        C_DDOT(N2, block(I, I), 1, ints.mp_act[off + c].data(), 1);
                for (int J = I + 1; J < n_rep; ++J) {
                    const size_t row = static_cast<size_t>(reks::si_pair_index(I, J, n_rep)) * nc;
                    for (int c = 0; c < nc; ++c)
                        tr[row + c] = C_DDOT(N2, block(I, J), 1, ints.mp_act[off + c].data(), 1);
                }
            }
            off += nc;
        }
    }

    // Charges: pop[b*n_atom + A] = sum_pq rho^(b)_pq g^A_pq over the blocks b, then
    // q_A(I) = Z_A - N_A(core) - pop(I,I) and q_A(I,J) = -pop(I,J). With transition
    // charges every block (I*n_rep+J) enters one DGEMM; without, only the diagonal
    // blocks, rows at stride (n_rep+1) N_act^2.
    const bool pair_charges = tasks.needs(an::kTransitionCharges);
    auto charges_of = [&](const std::vector<double>& g, const std::vector<double>& core,
                          std::vector<double>& states, std::vector<double>& pairs) {
        const int n_blk = pair_charges ? n_rep * n_rep : n_rep;
        const int lda = static_cast<int>(pair_charges ? N2 : (n_rep + 1) * N2);
        const int diag = pair_charges ? n_rep + 1 : 1;
        std::vector<double> pop(static_cast<size_t>(n_blk) * n_atom);
        C_DGEMM('N', 'T', n_blk, n_atom, static_cast<int>(N2), 1.0,
                const_cast<double*>(rho_adiab.data()), lda, const_cast<double*>(g.data()),
                static_cast<int>(N2), 0.0, pop.data(), n_atom);
        states.assign(static_cast<size_t>(n_rep) * n_atom, 0.0);
        for (int I = 0; I < n_rep; ++I) {
            const double* pII = &pop[static_cast<size_t>(I) * diag * n_atom];
            for (int A = 0; A < n_atom; ++A)
                states[static_cast<size_t>(I) * n_atom + A] = ints.Z[A] - core[A] - pII[A];
        }
        if (!pair_charges) return;
        pairs.assign(static_cast<size_t>(n_pairs) * n_atom, 0.0);
        for (int I = 0; I < n_rep; ++I)
            for (int J = I + 1; J < n_rep; ++J) {
                const double* pIJ = &pop[static_cast<size_t>(I * n_rep + J) * n_atom];
                const size_t row = static_cast<size_t>(reks::si_pair_index(I, J, n_rep)) * n_atom;
                for (int A = 0; A < n_atom; ++A) pairs[row + A] = -pIJ[A];
            }
    };
    if (tasks.needs(an::kMullikenCharges) || pair_charges)
        charges_of(ints.gM, ints.qM_core, out.charges_M, out.tr_charges_M);
    if (tasks.needs(an::kLowdinCharges) || pair_charges)
        charges_of(ints.gL, ints.qL_core, out.charges_L, out.tr_charges_L);

    // Bond indices of the state densities, one state's metric views at a time.
    if (tasks.needs_bonds()) {
        const size_t n_atom2 = static_cast<size_t>(n_atom) * n_atom;
        out.mayer.assign(static_cast<size_t>(n_rep) * n_atom2, 0.0);
        out.wiberg.assign(static_cast<size_t>(n_rep) * n_atom2, 0.0);
        reks::pop::DensityViews views;
        for (int I = 0; I < n_rep; ++I) {
            reks::pop::state_views(bv, block(I, I), views);
            const auto b = reks::pop::bond_indices(views, ao2atom_, n_atom);
            std::copy(b.mayer.begin(), b.mayer.end(), out.mayer.begin() + I * n_atom2);
            std::copy(b.wiberg.begin(), b.wiberg.end(), out.wiberg.begin() + I * n_atom2);
        }
    }

    timer_off("REKS: compute_state_properties");
    _ss_csp.release();
    if (reports(4)) log_post_scf_summary("state_properties");
    return out;
}

void REKS::print_si_block_header(const reks::studio::Cassette& cassette, int K) const {
    std::string ml = reks::report::method_label(sa_cassette_,
                                                static_cast<int>(cassette.K_indices.size()));
    // Multi-sector runs tag the title with the cassette's spin manifold.
    if (sa_cassette_.n_sectors() > 1) ml += ", " + reks::report::spin_tag(cassette_spin2(cassette));
    outfile->Printf("\n  ==> State interaction: cassette %d, %s <==\n", K, ml.c_str());
    // A later cassette of a spin: its configuration count against the first cassette of it.
    const int spin2 = cassette_spin2(cassette);
    for (int j = 0; j < K; ++j) {
        if (cassette_spin2(si_cassettes_[j]) != spin2) continue;
        const size_t n = cassette.K_indices.size();
        const size_t n0 = si_cassettes_[j].K_indices.size();
        const char* length = n < n0 ? "shorter" : n > n0 ? "longer" : "equal-length";
        std::string note;
        reks::report::append_printf(note,
                                    "Same spin multiplicity as cassette %d: alternative, %s configuration "
                                    "list (%zu vs %zu configurations);\nthe State summary reports cassette %d.",
                                    j, length, n, n0, j);
        std::string buf = "\n";
        reks::report::append_legend(buf, note);
        outfile->Printf(buf);
        break;
    }
}

int REKS::pair_label_width(int spin2, int n_print, int K) const {
    if (n_print < 2) return 10;
    const int w =
        static_cast<int>(reks::report::pair_label(spin2, n_print - 2, n_print - 1, K).size());
    return std::max(10, w + 2);
}

int REKS::si_cassette_index(const reks::studio::Cassette& cassette) const {
    const std::ptrdiff_t K = &cassette - si_cassettes_.data();
    if (K < 0 || K >= static_cast<std::ptrdiff_t>(si_cassettes_.size()))
        throw PSIEXCEPTION("REKS::si_cassette_index: cassette is not an SI cassette of this run.");
    return static_cast<int>(K);
}

std::string REKS::cassette_title(const reks::studio::Cassette& cassette,
                                 const std::string& title) const {
    if (si_cassettes_.size() < 2) return title;
    return title + ", cassette " + std::to_string(si_cassette_index(cassette));
}

void REKS::print_state_transitions(const SIProperties& props,
                                   const reks::studio::Cassette& cassette,
                                   const reks::SIResult& sir, int n_print) const {
    namespace an = reks::analysis;
    const int n_rep = sir.n_prop;
    const bool length = si_analysis_.wants(an::kTransitionDipole) && !props.trans_dipole.empty();
    const bool velocity = (si_analysis_.wants(an::kETdmVel) || si_analysis_.wants(an::kMTdm)) &&
                          !props.vel_dipole.empty();
    if (n_print < 2 || !(length || velocity)) return;
    const int spin2 = cassette_spin2(cassette);
    const int K = si_cassette_index(cassette);
    const int w = pair_label_width(spin2, n_print, K);
    auto norm = [](const std::array<double, 3>& v) {
        return std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    };
    std::string buf;

    // f_len and f_vel carry "*" (gauge_mismatch) when both tables are printed.
    const bool gauge = length && velocity && !props.osc_vel.empty();
    bool flagged = false;
    for (int I = 0; gauge && I < n_print; ++I)
        for (int J = I + 1; J < n_print; ++J) {
            const int idx = reks::si_pair_index(I, J, n_rep);
            flagged = flagged || gauge_mismatch(props.osc_str[idx], props.osc_vel[idx]);
        }

    // Electric transition dipole and length-form oscillator strength.
    if (length) {
        std::string head, body;
        reks::report::append_printf(head, "      %-*s%10s%13s%13s%13s%13s%13s%11s%11s\n", w, "Transition",
                                    "dE [eV]", "lambda [nm]", "mu_x [e a0]", "mu_y [e a0]",
                                    "mu_z [e a0]", "|mu| [e a0]", "|mu| [D]", "f_len");
        reks::report::append_pair_rows(body, n_print, [&](int I, int J) {
            const int idx = reks::si_pair_index(I, J, n_rep);
            const auto& mu = props.trans_dipole[idx];
            const double dE = sir.energies[J] - sir.energies[I];
            reks::report::append_printf(body, "      %-*s%10.3f", w,
                                        reks::report::pair_label(spin2, I, J, K).c_str(),
                                        dE * pc_hartree2ev);
            // lambda = 1e7 / (dE in cm^-1); "-" for a gap that prints as 0.000 eV.
            if (dE * pc_hartree2ev >= 5.0e-4)
                reks::report::append_printf(body, "%13.1f", 1.0e7 / (dE * pc_hartree2wavenumbers));
            else
                reks::report::append_printf(body, "%13s", "-");
            reks::report::append_printf(body, "%13.6f%13.6f%13.6f%13.6f%11.6f%11.5f", mu[0], mu[1],
                                        mu[2], norm(mu), norm(mu) * pc_dipmom_au2debye,
                                        props.osc_str[idx]);
            if (gauge && gauge_mismatch(props.osc_str[idx], props.osc_vel[idx])) body += " *";
            body += '\n';
        });
        const std::string rule = reks::report::fitted_rule(head + body);
        reks::report::append_subsection(buf, cassette_title(cassette, "Transitions"));
        buf += head + rule + body + rule;
        std::string kind = "Absorption";
        if (spin2 != 0) {
            kind = reks::report::spin_name(spin2);
            kind[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(kind[0])));
            kind += "-" + reks::report::spin_name(spin2) + " absorption";
        }
        reks::report::append_legend(
            buf, kind + " between the printed states. dE = E_J - E_I, lambda = hc/dE; "
                        "mu = <I|mu|J>, mu = -sum_i r_i,\n"
                        "from the unrelaxed transition densities of the model wavefunction "
                        "(adiabatic states); |mu| in e a0 and D;\n"
                        "f_len = 2/3 dE |mu|^2 (dE in Eh) = length-form oscillator strength (bright: f > ~0.01)." +
                     (flagged ? "\n" + std::string(kGaugeFlagLegend) : std::string()));
    }

    // Velocity and magnetic transition moments, velocity-form f and rotatory strength.
    if (velocity) {
        std::string head, body;
        reks::report::append_printf(head, "      %-*s%12s%12s%12s%12s%12s%12s%12s  %12s\n", w,
                                    "Transition", "p_x", "p_y", "p_z", "m_x", "m_y", "m_z", "f_vel",
                                    "R_vel");
        reks::report::append_pair_rows(body, n_print, [&](int I, int J) {
            const int idx = reks::si_pair_index(I, J, n_rep);
            const auto& p = props.vel_dipole[idx];
            const auto& m = props.mag_dipole[idx];
            const double fv = props.osc_vel[idx];
            const bool flag = gauge && gauge_mismatch(props.osc_str[idx], fv);
            reks::report::append_printf(
                body, "      %-*s%12.6f%12.6f%12.6f%12.6f%12.6f%12.6f%12.6f %c%12.6f\n", w,
                reks::report::pair_label(spin2, I, J, K).c_str(), p[0], p[1], p[2], m[0], m[1],
                m[2], fv, flag ? '*' : ' ', props.rot_vel[idx]);
        });
        const std::string rule = reks::report::fitted_rule(head + body);
        reks::report::append_subsection(
            buf, cassette_title(cassette, "Velocity and magnetic transition moments"));
        buf += head + rule + body + rule;
        reks::report::append_legend(
            buf, std::string("p = <I|nabla|J> (momentum operator = -i nabla); m = -(1/2) <I|r x nabla|J> "
                             "= magnetic transition moment (a.u.).\n"
                             "f_vel = 2/(3 dE) |p|^2 = velocity-form oscillator strength; "
                             "f_len is the reported oscillator strength.\n"
                             "R_vel = -(p.m)/dE = rotatory strength (CD, a.u.).") +
                     (flagged ? "\n" + std::string(kGaugeFlagLegend) : std::string()));
    }
    print_text(buf);
}

void REKS::print_state_populations(const SIProperties& props,
                                   const reks::studio::Cassette& cassette, int n_rep,
                                   int n_print) const {
    namespace an = reks::analysis;
    const an::Request& tasks = si_analysis_;
    const bool tr_quad = tasks.wants(an::kTransitionQuadrupole) && !props.tr_quad.empty();
    const bool mulliken = tasks.wants(an::kMullikenCharges) && !props.charges_M.empty();
    const bool lowdin = tasks.wants(an::kLowdinCharges) && !props.charges_L.empty();
    const bool tr_charges = tasks.wants(an::kTransitionCharges) && !props.tr_charges_M.empty();
    const bool mayer = tasks.wants(an::kMayerIndices) && !props.mayer.empty();
    const bool wiberg = tasks.wants(an::kWibergLowdinIndices) && !props.wiberg.empty();
    const bool mpole = !props.mpole.empty();
    if (n_print < 1 || !(tr_quad || mulliken || lowdin || tr_charges || mayer || wiberg || mpole)) return;
    const int n_atom = molecule_->natom();
    const std::vector<std::string> atom = atom_labels(*molecule_);
    const int spin2 = cassette_spin2(cassette);
    const int K = si_cassette_index(cassette);
    const int w = pair_label_width(spin2, n_print, K);
    auto lab = [&](int k) { return reks::report::state_label(spin2, k, K); };
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { reks::report::append_printf(buf, fmt, args...); };

    std::vector<int> pair_row;
    std::vector<std::string> pair_head;
    reks::report::pair_columns(spin2, n_print, n_rep, pair_row, pair_head, K);

    if (tr_quad && n_print > 1) {
        const std::string rule = reks::report::table_rule(w + 6 * 12);
        reks::report::append_subsection(buf, cassette_title(cassette, "Transition second moments"));
        put("      %-*s%12s%12s%12s%12s%12s%12s\n", w, "Transition", "xx", "xy", "xz", "yy", "yz", "zz");
        buf.append(rule);
        reks::report::append_pair_rows(buf, n_print, [&](int I, int J) {
            const auto& q = props.tr_quad[reks::si_pair_index(I, J, n_rep)];
            put("      %-*s%12.6f%12.6f%12.6f%12.6f%12.6f%12.6f\n", w,
                reks::report::pair_label(spin2, I, J, K).c_str(), q[0], q[1], q[2], q[3], q[4],
                q[5]);
        });
        buf.append(rule);
        reks::report::append_legend(buf, "Transition second moment <I|-sum r_i r_j|J> (i, j = x, y, z; e a0^2), trace included.\n"
                                         "Its traceless part governs electric-quadrupole transitions, not contained in f_len.");
    }

    std::vector<std::string> state_head(n_print);
    for (int k = 0; k < n_print; ++k) state_head[k] = lab(k);

    // Multipoles of order l >= 3: states and pairs I < J, components x^a y^b z^c (a + b + c = l)
    // in lexicographic order, the order of props.mpole[l - 3].
    for (size_t o = 0; o < props.mpole.size(); ++o) {
        const int l = static_cast<int>(o) + 3;
        std::vector<std::string> comp;
        for (int a = l; a >= 0; --a)
            for (int c = 0; c <= l - a; ++c)
                comp.push_back(std::string(a, 'x') + std::string(l - a - c, 'y') + std::string(c, 'z'));
        const int nc = static_cast<int>(comp.size());
        reks::report::append_subsection(
            buf, cassette_title(cassette, "Multipole moments of order " + std::to_string(l) +
                                              " (unrelaxed state density matrix)"));
        reks::report::append_value_table(buf, "State", state_head, comp, [&](int k, int c) {
            return props.mpole[o][static_cast<size_t>(k) * nc + c];
        });
        if (n_print > 1) {
            std::vector<std::string> pair_lab;
            std::vector<int> pair_idx;
            for (int I = 0; I < n_print; ++I)
                for (int J = I + 1; J < n_print; ++J) {
                    pair_lab.push_back(reks::report::pair_label(spin2, I, J, K));
                    pair_idx.push_back(reks::si_pair_index(I, J, n_rep));
                }
            buf.push_back('\n');
            reks::report::append_value_table(buf, "Transition", pair_lab, comp, [&](int p, int c) {
                return props.tr_mpole[o][static_cast<size_t>(pair_idx[p]) * nc + c];
            });
        }
        reks::report::append_legend(
            buf, "Cartesian multipole moment of order " + std::to_string(l) + " (e a0^" + std::to_string(l) +
                     ", origin 0), column x^a y^b z^c (e.g. xxy = x^2 y), trace included:\n"
                     "state M = sum_A Z_A x_A^a y_A^b z_A^c - <I|sum_i x_i^a y_i^b z_i^c|I>" +
                     (n_print > 1 ? "; transition <I|-sum_i x_i^a y_i^b z_i^c|J>." : "."));
    }

    // Charges: rows atoms, columns printed states (or pairs).
    // Changes X(j, r) - X(i, r) between printed states i < j: one table per i, columns
    // Si->Sj; rows with |change| >= change_min (SI_REKS_ANALYSIS_CHANGE_MIN) in some column,
    // smaller changes "-"; a table without such a row is omitted.
    const double change_min = options_.get_double("SI_REKS_ANALYSIS_CHANGE_MIN");
    auto change_table = [&](const char* method, const char* corner,
                            const std::vector<std::string>& labels,
                            const std::function<double(int, int)>& x) {
        if (n_print < 2) return;
        put("\n      %s, change X(Sj) - X(Si); - = |change| < %g; unchanged rows and tables omitted\n",
            method, change_min);
        for (int i = 0; i + 1 < n_print; ++i) {
            std::vector<std::string> head, rows;
            std::vector<int> rows_r;
            for (int j = i + 1; j < n_print; ++j)
                head.push_back(reks::report::pair_label(spin2, i, j, K));
            for (int r = 0; r < static_cast<int>(labels.size()); ++r)
                for (int j = i + 1; j < n_print; ++j)
                    if (std::abs(x(r, j) - x(r, i)) >= change_min) {
                        rows.push_back(labels[r]);
                        rows_r.push_back(r);
                        break;
                    }
            if (rows.empty()) continue;
            reks::report::append_value_table(buf, corner, rows, head, [&](int q, int c) {
                const double d = x(rows_r[q], i + 1 + c) - x(rows_r[q], i);
                return std::abs(d) >= change_min ? d : std::numeric_limits<double>::quiet_NaN();
            });
        }
    };
    auto charges = [&](const char* method, const std::vector<double>& q, bool pairs) {
        put("      %s\n", method);
        reks::report::append_value_table(buf, "Atom", atom, pairs ? pair_head : state_head,
                                         [&](int A, int c) {
                                             const int row = pairs ? pair_row[c] : c;
                                             return q[static_cast<size_t>(row) * n_atom + A];
                                         });
        if (!pairs)
            change_table(method, "Atom", atom,
                         [&](int A, int k) { return q[static_cast<size_t>(k) * n_atom + A]; });
    };
    if (mulliken || lowdin) {
        reks::report::append_subsection(
            buf, cassette_title(cassette, "Atomic charges (unrelaxed state density matrix)"));
        if (mulliken) charges("Mulliken", props.charges_M, false);
        if (mulliken && lowdin) buf.push_back('\n');
        if (lowdin) charges("Lowdin", props.charges_L, false);
    }
    if (tr_charges && n_print > 1) {
        reks::report::append_subsection(buf, cassette_title(cassette, "Transition charges"));
        charges("Mulliken", props.tr_charges_M, true);
        buf.push_back('\n');
        charges("Lowdin", props.tr_charges_L, true);
        reks::report::append_legend(buf, "Transition charge of each atom for I -> J (e); measures "
                                         "the localization of the transition density.");
    }

    // Bond indices: rows atom pairs with a printed index >= kBondIndexPrintMin in a printed
    // state.
    const size_t n_atom2 = static_cast<size_t>(n_atom) * n_atom;
    std::vector<std::string> bond;
    std::vector<size_t> bond_ab;
    for (int A = 0; A < n_atom && (mayer || wiberg); ++A)
        for (int B = A + 1; B < n_atom; ++B) {
            const size_t ab = static_cast<size_t>(A) * n_atom + B;
            bool shown = false;
            for (int k = 0; k < n_print && !shown; ++k)
                shown = (mayer && props.mayer[k * n_atom2 + ab] >= kBondIndexPrintMin) ||
                        (wiberg && props.wiberg[k * n_atom2 + ab] >= kBondIndexPrintMin);
            if (!shown) continue;
            bond.push_back(atom[A] + "-" + atom[B]);
            bond_ab.push_back(ab);
        }
    if (!bond.empty()) {
        reks::report::append_subsection(
            buf, cassette_title(cassette, "Bond indices (unrelaxed state density matrix)"));
        // Index table of each printed state, then its state-to-state changes.
        auto bonds = [&](const char* method, const std::vector<double>& x) {
            auto index = [&](int r, int k) { return x[k * n_atom2 + bond_ab[r]]; };
            put("      %s\n", method);
            reks::report::append_value_table(buf, "Bond", bond, state_head, index);
            change_table(method, "Bond", bond, index);
        };
        if (mayer) {
            bonds("Mayer", props.mayer);
            mark_printed(kPrintedMayer);
        }
        if (mayer && wiberg) buf.push_back('\n');
        if (wiberg) {
            bonds("Wiberg-Lowdin", props.wiberg);
            mark_printed(kPrintedWiberg);
        }
        std::string min;
        reks::report::append_printf(min, "%.2f", kBondIndexPrintMin);
        const std::string indices = mayer && wiberg ? "Mayer and Wiberg-Lowdin indices"
                                    : mayer         ? "Mayer index"
                                                    : "Wiberg-Lowdin index";
        reks::report::append_legend(
            buf, "Bond order of each atom pair in each state: " + indices + "; pairs with index >= " +
                     min + " in any state.\n" +
                     "Qualitative for correlated states; compare between states, not with integer bond orders.");
    } else if (mayer || wiberg) {
        reks::report::append_subsection(
            buf, cassette_title(cassette, "Bond indices (unrelaxed state density matrix)"));
        reks::report::append_printf(buf, "      Bond indices: no pair >= %.2f (none printed)\n",
                                    kBondIndexPrintMin);
    }
    print_text(buf);
}

void REKS::register_si_wfn_variables(int K, int s,
                                     const reks::SIResult& sir,
                                     const SIProperties& props,
                                     bool primary_alias,
                                     const reks::rdm::DiabaticRdm& rho_diab) {
    // Array names must not end in "DIPOLE" (Psi4 reshapes to (3,)); use "DIPOLES".
    const std::string suf = " K=" + std::to_string(K);
    const int n      = sir.n_states;  // config-space dimension (C/H/S matrices, diabatic RDM)
    const int n_prop = sir.n_prop;    // packing count of the props arrays
    const int n_rep  = sir.n_store;   // stored states: the leading n_rep of props
    if (n < 1) return;

    // set_array_variable clones, so the bare alias costs a second full copy of what it names.
    auto record = [&](const std::string& base, SharedMatrix M) {
        set_array_variable(sector_psivar_name(s, base + suf), M);
        if (primary_alias) set_array_variable(sector_psivar_name(s, base), M);
    };

    // Bulk arrays carry the K-suffixed name alone; the alias would clone them.
    auto record_k_only = [&](const std::string& base, SharedMatrix M) {
        set_array_variable(sector_psivar_name(s, base + suf), M);
    };

    // Arrays carrying the config axis (coefficients, Hamiltonian, overlap, diabatic RDM)
    // scale as O(n^2); exported only with the extended report.
    const bool export_config_space = reports(3);

    // SI eigensystem.
    record("SSR ENERGIES",
           flat_matrix("SSR ENERGIES" + suf, sir.energies.data(), 1, sir.n_physical));

    if (export_config_space) {
        record_k_only("SSR COEFFICIENTS",
                      flat_matrix("SSR COEFFICIENTS" + suf, sir.coeffs.data(), sir.n_vec, n));
        // pre-diagonalization
        record_k_only("SSR HAMILTONIAN",
                      flat_matrix("SSR HAMILTONIAN" + suf, sir.hamiltonian.data(), n, n));

        // S is nonzero only where a catalog pair with a nonempty overlap channel joins two
        // configs; exported as (flat index, value) pairs rather than a dense n x n matrix.
        const reks::BlockedMatrix& S = sir.overlap;
        size_t nnz = 0;
        for (double v : S.data)
            if (v != 0.0) ++nnz;
        auto S_sp = std::make_shared<Matrix>("SSR OVERLAP SPARSE" + suf,
                                             static_cast<int>(nnz), 2);
        double** dst = S_sp->pointer(0);
        size_t j = 0;
        for (int c = 0; c < S.n_blocks(); ++c) {
            const std::vector<int>& idx = S.blocks[c];
            const int b = static_cast<int>(idx.size());
            const double* const tile = S.tile(c);
            for (int r = 0; r < b; ++r)
                for (int s = 0; s < b; ++s) {
                    const double v = tile[static_cast<size_t>(r) * b + s];
                    if (v == 0.0) continue;
                    // flat index idx[r]*n + idx[s], exact below 2^53
                    dst[j][0] = static_cast<double>(static_cast<size_t>(idx[r]) * n + idx[s]);
                    dst[j][1] = v;
                    ++j;
                }
        }
        record_k_only("SSR OVERLAP SPARSE", S_sp);  // pre-diagonalization
    }

    // State properties (physical states only), atomic units throughout, of the blocks
    // si_analysis_ requests; a block not computed (or a catalog without a diabatic RDM)
    // leaves its members empty.
    namespace an = reks::analysis;
    const an::Request& tasks = si_analysis_;
    auto stored = [&](an::Task t, const auto& v) { return tasks.wants(t) && !v.empty() && n_rep > 0; };
    // std::array<double, k> rows of a vector are one contiguous run of doubles.
    static_assert(sizeof(std::array<double, 6>) == 6 * sizeof(double) &&
                      sizeof(std::array<double, 3>) == 3 * sizeof(double),
                  "multipole rows must be contiguous");
    auto rows = [&](const std::string& base, const double* v, int nrow, int ncol) {
        record(base, flat_matrix(base + suf, v, nrow, ncol));
    };
    auto vec3 = [](const std::vector<std::array<double, 3>>& v) {
        return reinterpret_cast<const double*>(v.data());
    };
    const int n_atom = molecule_->natom();
    const int n_atom2 = n_atom * n_atom;

    // Pair arrays are packed upper-triangular over n_prop (si_pair_index); the stored ones
    // hold the pairs of the leading n_rep states, packed over n_rep. The pair (I, J) is read
    // with I the lower state as bra: the electric moment is even under I <-> J, the
    // magnetic/velocity moments and the rotatory strengths odd.
    const std::vector<int> pair_rows = leading_pair_rows(n_rep, n_prop);
    const int n_pairs = static_cast<int>(pair_rows.size());
    auto pair_array = [&](const std::string& base, const double* v, int ncol) {
        record(base, gathered_rows(base + suf, v, ncol, pair_rows));
    };

    if (stored(an::kDipole, props.perm_dipole)) {
        rows("SSR PERMANENT DIPOLES", vec3(props.perm_dipole), n_rep, 3);
        if (n_rep > 1) {
            auto ddm = std::make_shared<Matrix>("SSR DIFFERENCE DIPOLES" + suf, n_rep - 1, 3);
            for (int I = 1; I < n_rep; ++I)
                for (int a = 0; a < 3; ++a)
                    ddm->set(0, I - 1, a, props.perm_dipole[I][a] - props.perm_dipole[0][a]);
            record("SSR DIFFERENCE DIPOLES", ddm);
        }
    }
    if (n_pairs > 0 && stored(an::kTransitionDipole, props.trans_dipole)) {
        pair_array("SSR TRANSITION DIPOLES", vec3(props.trans_dipole), 3);
        pair_array("SSR OSCILLATOR STRENGTHS", props.osc_str.data(), 1);
    }
    if (n_pairs > 0 && stored(an::kETdmVel, props.vel_dipole)) {
        pair_array("SSR VELOCITY TRANSITION DIPOLES", vec3(props.vel_dipole), 3);
        pair_array("SSR OSCILLATOR STRENGTHS VELOCITY", props.osc_vel.data(), 1);
    }
    if (n_pairs > 0 && stored(an::kMTdm, props.mag_dipole)) {
        pair_array("SSR MAGNETIC TRANSITION DIPOLES", vec3(props.mag_dipole), 3);
        auto rot = std::make_shared<Matrix>("SSR ROTATORY STRENGTHS" + suf, n_pairs, 2);
        for (int t = 0; t < n_pairs; ++t) {
            rot->set(0, t, 0, props.rot_len[pair_rows[t]]);
            rot->set(0, t, 1, props.rot_vel[pair_rows[t]]);
        }
        record("SSR ROTATORY STRENGTHS", rot);
    }

    // Quadrupoles packed xx,xy,xz,yy,yz,zz (origin 0), raw Q and Theta = Q - tr(Q)/3 * 1.
    if (stored(an::kQuadrupole, props.quad)) {
        rows("SSR QUADRUPOLES", reinterpret_cast<const double*>(props.quad.data()), n_rep, 6);
        std::vector<std::array<double, 6>> theta(n_rep);
        std::transform(props.quad.begin(), props.quad.begin() + n_rep, theta.begin(), traceless);
        rows("SSR TRACELESS QUADRUPOLES", reinterpret_cast<const double*>(theta.data()), n_rep, 6);
    }
    if (n_pairs > 0 && stored(an::kTransitionQuadrupole, props.tr_quad))
        pair_array("SSR TRANSITION QUADRUPOLES",
                   reinterpret_cast<const double*>(props.tr_quad.data()), 6);

    // Orders l >= 3: states [state][comp], pairs [pair][comp], comp in ao_multipoles order.
    for (size_t k = 0; k < props.mpole.size() && n_rep > 0; ++k) {
        const int l = static_cast<int>(k) + 3;
        const int nc = (l + 1) * (l + 2) / 2;
        const std::string L = " L=" + std::to_string(l);
        rows("SSR MULTIPOLES" + L, props.mpole[k].data(), n_rep, nc);
        if (n_pairs > 0) pair_array("SSR TRANSITION MULTIPOLES" + L, props.tr_mpole[k].data(), nc);
    }

    // Charges [state or pair][atom]; bond indices [state][A * n_atom + B] of the
    // spin-summed state density.
    if (stored(an::kMullikenCharges, props.charges_M))
        rows("SSR MULLIKEN CHARGES", props.charges_M.data(), n_rep, n_atom);
    if (stored(an::kLowdinCharges, props.charges_L))
        rows("SSR LOWDIN CHARGES", props.charges_L.data(), n_rep, n_atom);
    if (n_pairs > 0 && stored(an::kTransitionCharges, props.tr_charges_M)) {
        pair_array("SSR TRANSITION MULLIKEN CHARGES", props.tr_charges_M.data(), n_atom);
        pair_array("SSR TRANSITION LOWDIN CHARGES", props.tr_charges_L.data(), n_atom);
    }
    if (stored(an::kMayerIndices, props.mayer))
        rows("SSR MAYER INDICES", props.mayer.data(), n_rep, n_atom2);
    if (stored(an::kWibergLowdinIndices, props.wiberg))
        rows("SSR WIBERG LOWDIN INDICES", props.wiberg.data(), n_rep, n_atom2);

    // Cross-state diabatic 1-RDM rho^(KL) = <K|E_pq|L>, ordered (K != L blocks are not
    // symmetrized; (L,K) is the transpose), K/L over config space. Row j is
    // [flat index (K*n + L)*N_act^2 + p*N_act + q, value], exact in double up to 2^53
    // (far above n^2*N_act^2). Exported nonzeros only; the catalog's declared cells can
    // vanish exactly at a given FON snapshot.
    if (export_config_space && reks::studio::has_diabatic_rdm(catalog_)) {
        const size_t N2 = static_cast<size_t>(rho_diab.n_active) * rho_diab.n_active;
        size_t nnz = 0;
        for (double v : rho_diab.val)
            if (v != 0.0) ++nnz;
        if (nnz > 0) {
            auto rho_mat = std::make_shared<Matrix>(
                "SSR 1-RDM DIABATIC SPARSE" + suf, static_cast<int>(nnz), 2);
            double** dst = rho_mat->pointer(0);
            size_t j = 0;
            for (int K = 0; K < rho_diab.n_si; ++K)
                for (size_t z = rho_diab.row_ptr[K]; z < rho_diab.row_ptr[K + 1]; ++z) {
                    if (rho_diab.val[z] == 0.0) continue;
                    const size_t flat =
                        (static_cast<size_t>(K) * rho_diab.n_si + rho_diab.col_L[z]) * N2 +
                        rho_diab.col_pq[z];
                    dst[j][0] = static_cast<double>(flat);
                    dst[j][1] = rho_diab.val[z];
                    ++j;
                }
            record_k_only("SSR 1-RDM DIABATIC SPARSE", rho_mat);
        }
    }

    // Path B MOs (reel_.Ca_fock_transform) + Ncore.
    {
        auto C_path_b = reel_.Ca_fock_transform ? reel_.Ca_fock_transform : Ca_;
        record("REKS C PATH B", C_path_b);
        auto ncore_mat = std::make_shared<Matrix>("REKS NCORE" + suf, 1, 1);
        ncore_mat->set(0, 0, 0, static_cast<double>(Ncore_));
        record("REKS NCORE", ncore_mat);
    }

    // Per generation: a K-suffixed FON array (rows = free occupations n[0..w-2]) and
    // a META array (rows = scheme, then the geminal's orbitals), taken from this run
    // sector's SI-relaxed FON snapshot; geminal templates are variant-global.
    {
        const int ng = sa_cassette_.n_geminals();
        const reks::studio::FONSnapshot& si_fons = reel_.fon_state[s];
        // Rows sized to the widest geminal: free occupations n[0..w-2], meta
        // [scheme, orb_0..orb_{w-1}]; unused cells pad -1.
        int max_free = 1, max_orb = 2;
        for (int g = 0; g < ng; ++g) {
            const int w = sa_cassette_.geminal_width(g);
            max_free = std::max(max_free, w - 1);
            max_orb  = std::max(max_orb, w);
        }
        for (int gen = 0; ng > 0 && gen < sa_cassette_.n_generations(); ++gen) {
            // Sector s populates only its own generations; skip layers it leaves empty.
            if (static_cast<int>(si_fons.layers[gen].size()) < ng) continue;
            const std::string base = reks::studio::fon_array_name(gen);
            auto fon_si = std::make_shared<Matrix>(base + suf, max_free, ng);
            auto fon_si_meta = std::make_shared<Matrix>(base + " META" + suf, 1 + max_orb, ng);
            for (int g = 0; g < ng; ++g) {
                const auto& tpl = sa_cassette_.geminal_templates()[g];
                const auto& fon = si_fons.layers[gen][g];
                const int w = sa_cassette_.geminal_width(g);
                for (int r = 0; r < max_free; ++r)
                    fon_si->set(0, r, g, r < w - 1 ? fon.n[r] : -1.0);
                fon_si_meta->set(0, 0, g, static_cast<double>(tpl.scheme));
                for (int r = 0; r < max_orb; ++r)
                    fon_si_meta->set(0, 1 + r, g, r < w ? static_cast<double>(sa_cassette_.geminal_orbital(g, r)) : -1.0);
            }
            set_array_variable(sector_psivar_name(s, base + suf), fon_si);
            set_array_variable(sector_psivar_name(s, base + " META" + suf), fon_si_meta);
        }
    }
}

reks::StateNaturalOrbitals
REKS::compute_state_natural(const reks::studio::Cassette& cassette,
                            const reks::SIResult& sir,
                            const std::vector<double>& rho_adiab) const {
    timer_on("REKS: compute_state_natural");
    ScopedStage _ss_csn(reports(4) ? &post_scf_times_ : nullptr, "state_natural");
    if (sir.n_states < 1 || !catalog_.data) {
        timer_off("REKS: compute_state_natural");
        return {};
    }
    if (!reks::studio::has_diabatic_rdm(catalog_) || rho_adiab.empty()) {
        timer_off("REKS: compute_state_natural");
        return {};
    }
    auto result = reks::naturals::compute(rho_adiab, cassette, sir);
    timer_off("REKS: compute_state_natural");
    _ss_csn.release();
    if (reports(4)) log_post_scf_summary("state_natural");
    return result;
}

REKS::StateNTO REKS::compute_state_nto(const reks::SIResult& sir,
                                       const std::vector<double>& rho_adiab) const {
    StateNTO out;
    const int n_rep = sir.n_prop;
    const int N = sa_cassette_.n_active_orbitals();
    const size_t N2 = static_cast<size_t>(N) * N;
    if (rho_adiab.empty() || n_rep < 2 || N < 1) return out;
    ScopedStage _ss_nto(reports(4) ? &post_scf_times_ : nullptr, "state_nto");

    out.n_rep = n_rep;
    out.n_trans = n_rep * (n_rep - 1) / 2;
    out.n_active = N;
    out.weights.assign(out.n_trans * static_cast<size_t>(N), 0.0);
    out.norm2.assign(out.n_trans, 0.0);
    out.pr.assign(out.n_trans, 0.0);
    out.holes.assign(out.n_trans * N2, 0.0);
    out.particles.assign(out.n_trans * N2, 0.0);

    auto T = std::make_shared<Matrix>(N, N);
    SharedMatrix U, Vt;
    SharedVector sv;
    std::tie(U, sv, Vt) = T->svd_temps();
    double** u = U->pointer(0);
    double** vt = Vt->pointer(0);
    const double* s = sv->pointer(0);
    // Pairs I < J in row-major order are the rows t = si_pair_index(I, J, n_rep) = 0, 1, ...
    for (int I = 0, t = 0; I < n_rep; ++I) {
        for (int J = I + 1; J < n_rep; ++J, ++t) {
            // T = rho^(IJ) = U diag(s) V^T (Matrix::svd: T = U S Vt):
            // holes U_pk = U(p, k), particles V_qk = Vt(k, q).
            const double* blk = &rho_adiab[static_cast<size_t>(I * n_rep + J) * N2];
            std::copy(blk, blk + N2, T->pointer(0)[0]);
            T->svd(U, sv, Vt);
            double n2 = 0.0, n4 = 0.0;
            for (int k = 0; k < N; ++k) {
                n2 += s[k] * s[k];
                n4 += s[k] * s[k] * s[k] * s[k];
            }
            out.norm2[t] = n2;
            // A structurally zero transition 1-RDM has no weights.
            if (n2 > 0.0) {
                for (int k = 0; k < N; ++k)
                    out.weights[t * static_cast<size_t>(N) + k] = s[k] * s[k] / n2;
                out.pr[t] = n2 * n2 / n4;
            }
            double* h = &out.holes[t * N2];
            double* p = &out.particles[t * N2];
            for (int r = 0; r < N; ++r)
                for (int k = 0; k < N; ++k) {
                    h[static_cast<size_t>(r) * N + k] = u[r][k];
                    p[static_cast<size_t>(r) * N + k] = vt[k][r];
                }
        }
    }
    _ss_nto.release();
    if (reports(4)) log_post_scf_summary("state_nto");
    return out;
}

void REKS::print_state_nto(const StateNTO& nto,
                           const std::vector<reks::pop::ExcitonDescriptors>& exc,
                           const reks::studio::Cassette& cassette, int n_print) const {
    if (nto.n_trans < 1 || exc.empty() || n_print < 2) return;
    mark_printed(kPrintedNto);
    const int N = nto.n_active;
    const int n_show = std::min(N, kNtoPrintWeights);
    const int spin2 = cassette_spin2(cassette);
    const int K = si_cassette_index(cassette);
    const int w = pair_label_width(spin2, n_print, K);
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { reks::report::append_printf(buf, fmt, args...); };
    const std::string rule = reks::report::table_rule(w + 11 * (n_show + 2));
    reks::report::append_subsection(buf, cassette_title(cassette, "Natural transition orbitals (NTO)"));
    put("      %-*s", w, "Transition");
    for (int k = 0; k < n_show; ++k) put("%11s", ("w_" + std::to_string(k + 1)).c_str());
    put("%11s%11s\n", "PR", "Omega");
    buf.append(rule);
    bool dashed = false;
    std::string omega_min;
    reks::report::append_printf(omega_min, "%g", kOrbitalPictureOmegaMin);
    reks::report::append_pair_rows(buf, n_print, [&](int I, int J) {
        const int t = reks::si_pair_index(I, J, nto.n_rep);
        const double omega = exc[t].moments[reks::pop::kExcOmega];
        put("      %-*s", w, reks::report::pair_label(spin2, I, J, K).c_str());
        if (omega < kOrbitalPictureOmegaMin) {
            for (int k = 0; k < n_show; ++k) put("%11s", "-");
            put("%11s", "-");
            dashed = true;
        } else {
            for (int k = 0; k < n_show; ++k) put("%11.6f", nto.weights[static_cast<size_t>(t) * N + k]);
            put("%11.6f", nto.pr[t]);
        }
        put("%11.6f\n", omega);
    });
    buf.append(rule);
    reks::report::append_legend(
        buf, "NTO decomposition of each transition into hole -> electron orbital pairs.\n"
             "w_1..w_" + std::to_string(n_show) + " = weights of the leading NTO pairs; PR = participation ratio;\n"
             "PR ~ 1 = transition dominated by one NTO pair, larger PR = transition distributed over several pairs.\n"
             "Omega = (1/2) sum_pq T_pq^2, T_pq = <I|E_pq|J>, a measure of the magnitude\n"
             "of the one-electron transition density." +
             std::string(dashed ? "\n- = Omega < " + omega_min + ", NTO decomposition not meaningful." : ""));
    print_text(buf);
}

void REKS::register_nto_wfn_variables(int K, int s, const StateNTO& nto, int n_store,
                                      const SharedMatrix& C_act, bool primary_alias) {
    const std::vector<int> pairs = leading_pair_rows(std::min(n_store, nto.n_rep), nto.n_rep);
    if (pairs.empty()) return;
    const int N = nto.n_active;
    const size_t N2 = static_cast<size_t>(N) * N;
    const std::string suf = " K=" + std::to_string(K);
    auto record = [&](const std::string& base, SharedMatrix M) {
        set_array_variable(sector_psivar_name(s, base + suf), M);
        if (primary_alias) set_array_variable(sector_psivar_name(s, base), M);
    };

    record("SSR NTO WEIGHTS", gathered_rows("SSR NTO WEIGHTS" + suf, nto.weights.data(), N, pairs));

    // set_array_variable clones: the bare alias is kept for the pairs 0 -> J only.
    auto to_ao = [&](const std::string& base, const double* X, bool alias) {
        auto M = ao_columns(base + suf, C_act, X, N);
        set_array_variable(sector_psivar_name(s, base + suf), M);
        if (alias) set_array_variable(sector_psivar_name(s, base), M);
    };
    const int m = std::min(n_store, nto.n_rep);
    for (int I = 0; I < m; ++I) {
        for (int J = I + 1; J < m; ++J) {
            const size_t t = static_cast<size_t>(reks::si_pair_index(I, J, nto.n_rep));
            const std::string tr = " AO ROOT " + std::to_string(I) + " -> ROOT " + std::to_string(J);
            const bool alias = primary_alias && I == 0;
            to_ao("SSR NTO HOLES" + tr, &nto.holes[t * N2], alias);
            to_ao("SSR NTO PARTICLES" + tr, &nto.particles[t * N2], alias);
        }
    }
}

void REKS::print_state_natural(
    const reks::StateNaturalOrbitals& nos, int K,
    const reks::studio::Cassette& cassette, const reks::SIResult& sir,
    const reks::rdm::DiabaticRdm& rho_diab, int n_print) const {
    // n_rep (nos.n_states) bounds the state axis; n_cfg (sir.n_states) is the
    // independent config axis.
    const int n_rep = nos.n_states;
    const int n_cfg = sir.n_states;   // config-space dimension; stride of coeffs
    const int N    = nos.n_active;
    if (n_rep < 1 || N < 1) return;
    const int spin2 = cassette_spin2(cassette);

    const std::vector<int>& slice_K = cassette.K_indices;
    auto slice_name = [&](int J) -> std::string {
        const int idx = (static_cast<int>(slice_K.size()) == n_cfg) ? slice_K[J] : J;
        return reks::report::si_config_name(sa_cassette_, idx);
    };

    // Natural orbital a (descending occupation, NO a+1) = column a of the state's block, over
    // the active MOs p = a, b, ... Rows are ordered so the dominant coefficients sit on the
    // diagonal: (MO p, NO a) cells are claimed by decreasing |C_pa| (ties in row-major order),
    // row p shows the NO claimed with MO p; the occ header follows the row order.
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { reks::report::append_printf(buf, fmt, args...); };
    reks::report::append_subsection(buf,
                                    cassette_title(cassette, "Natural orbitals of the active space"));
    const std::string rule = std::string(8, ' ') + std::string(8 + 12 * N, '-') + "\n";
    std::vector<int> cells(static_cast<size_t>(N) * N), order(N);
    std::vector<char> no_taken(N);
    for (int k = 0; k < n_print; ++k) {
        const double* C = &nos.orbitals[static_cast<size_t>(k) * N * N];
        std::iota(cells.begin(), cells.end(), 0);
        std::stable_sort(cells.begin(), cells.end(),
                         [&](int x, int y) { return std::abs(C[x]) > std::abs(C[y]); });
        std::fill(order.begin(), order.end(), -1);
        std::fill(no_taken.begin(), no_taken.end(), 0);
        for (int cell : cells) {
            const int p = cell / N, a = cell % N;
            if (order[p] < 0 && !no_taken[a]) {
                order[p] = a;
                no_taken[a] = 1;
            }
        }
        put("%s      %s\n", k ? "\n" : "", reks::report::state_label(spin2, k, K).c_str());
        put("        %-8s", "occ");
        for (int r = 0; r < N; ++r) put("%12.6f", nos.occupations[static_cast<size_t>(k) * N + order[r]]);
        buf.push_back('\n');
        buf += rule;
        for (int r = 0; r < N; ++r) {
            const int a = order[r];
            put("        %-8s", ("NO " + std::to_string(a + 1)).c_str());
            for (int p = 0; p < N; ++p) put("%10.4f %s", C[p * N + a], reks::report::orbital_label(p).c_str());
            buf.push_back('\n');
        }
    }
    buf.push_back('\n');
    reks::report::append_legend(buf, "occ = natural occupation; NO k = natural orbital k, expansion coefficients over the active MOs.");
    print_text(buf);

    if (reports(5)) {
        outfile->Printf("\n  [DEBUG rho^(k) before diag, K=%d]\n", K);
        for (int k = 0; k < n_rep; ++k) {
            outfile->Printf("    state %2d:\n", k);
            for (int p = 0; p < N; ++p) {
                outfile->Printf("     ");
                for (int q = 0; q < N; ++q) {
                    outfile->Printf(" %+12.8f",
                                    nos.rdm[k * N * N + p * N + q]);
                }
                outfile->Printf("\n");
            }
        }

        // CSR row entries are sorted ascending in (L, pq): each block is the contiguous
        // run of equal L, in J order. Unbuilt for catalogs without a diabatic RDM.
        outfile->Printf("\n  [DEBUG diabatic rho^(IJ), nonzero blocks, K=%d]\n", K);
        const size_t N2 = static_cast<size_t>(N) * N;
        std::vector<double> blk(N2);
        for (int I = 0; I < rho_diab.n_si; ++I) {
            size_t z = rho_diab.row_ptr[I];
            while (z < rho_diab.row_ptr[I + 1]) {
                const int J = rho_diab.col_L[z];
                std::fill(blk.begin(), blk.end(), 0.0);
                double bmax = 0.0;
                for (; z < rho_diab.row_ptr[I + 1] && rho_diab.col_L[z] == J; ++z) {
                    blk[rho_diab.col_pq[z]] = rho_diab.val[z];
                    bmax = std::max(bmax, std::abs(rho_diab.val[z]));
                }
                if (bmax < 1.0e-14) continue;
                outfile->Printf("    rho^[%s,%s]:\n",
                                slice_name(I).c_str(), slice_name(J).c_str());
                for (int p = 0; p < N; ++p) {
                    outfile->Printf("     ");
                    for (int q = 0; q < N; ++q) {
                        outfile->Printf(" %+12.8f", blk[p * N + q]);
                    }
                    outfile->Printf("\n");
                }
            }
        }
    }

    if (!reports(4)) return;
    // Integrity: trace = n_act_e, asym ~ 1e-14, occ in [0,2]. Deviation = codegen bug.
    outfile->Printf("\n    Integrity check (cassette %d)\n", K);
    outfile->Printf("    ---------------\n");
    const double n_act_e = static_cast<double>(sa_cassette_.n_electrons());
    for (int k = 0; k < n_rep; ++k) {
        double trace = 0.0;
        for (int p = 0; p < N; ++p) trace += nos.rdm[k * N * N + p * N + p];

        double max_asym = 0.0;
        for (int p = 0; p < N; ++p) {
            for (int q = p + 1; q < N; ++q) {
                const double a = nos.rdm[k * N * N + p * N + q];
                const double b = nos.rdm[k * N * N + q * N + p];
                max_asym = std::max(max_asym, std::abs(a - b));
            }
        }

        double n_min = +2.0, n_max = -1.0;
        for (int alpha = 0; alpha < N; ++alpha) {
            n_min = std::min(n_min, nos.occupations[k * N + alpha]);
            n_max = std::max(n_max, nos.occupations[k * N + alpha]);
        }

        outfile->Printf("      state %2d: trace=%.10f (expect %.1f)  asym=%.2e  "
                        "n in [%+0.4f, %+0.4f]\n",
                        k, trace, n_act_e, max_asym, n_min, n_max);
    }
    outfile->Printf("    ---------------\n");
}

void REKS::register_natural_wfn_variables(
    int K, int s,
    const reks::StateNaturalOrbitals& nos,
    int n_store, const SharedMatrix& C_act,
    bool primary_alias) {
    const int n_rep = std::min(n_store, nos.n_states);
    const int N     = nos.n_active;
    if (n_rep < 1 || N < 1) return;

    const std::string suf_K = " K=" + std::to_string(K);
    const size_t N2 = static_cast<size_t>(N) * N;

    auto record = [&](const std::string& base_with_state, SharedMatrix M) {
        set_array_variable(sector_psivar_name(s, base_with_state + suf_K), M);
        if (primary_alias) set_array_variable(sector_psivar_name(s, base_with_state), M);
    };

    record("SSR NATURAL OCCUPATIONS",
           flat_matrix("SSR NATURAL OCCUPATIONS" + suf_K, nos.occupations.data(), n_rep, N));

    // Per state: U^(k) (active basis, row-major N x N), C_act U^(k) (AO).
    for (int k = 0; k < n_rep; ++k) {
        const std::string suf_S = " STATE=" + std::to_string(k);
        const double* U_k = &nos.orbitals[k * N2];
        record("SSR NATURAL ORBITALS ACTIVE" + suf_S,
               flat_matrix("SSR NATURAL ORBITALS ACTIVE" + suf_K + suf_S, U_k, N, N));
        record("SSR NATURAL ORBITALS AO" + suf_S,
               ao_columns("SSR NATURAL ORBITALS AO" + suf_K + suf_S, C_act, U_k, N));
    }
}

void REKS::register_density_wfn_variables(int K, int s, const std::vector<double>& rho_adiab,
                                          int n_prop, int n_store, bool primary_alias) {
    const int n_rep = std::min(n_store, n_prop);
    const int N = sa_cassette_.n_active_orbitals();
    if (rho_adiab.empty() || n_rep < 1 || N < 1) return;
    const size_t N2 = static_cast<size_t>(N) * N;
    const std::string suf = " K=" + std::to_string(K);

    // State densities rho^(k) = block (k, k), row-major N x N.
    for (int k = 0; k < n_rep; ++k) {
        const std::string base = "SSR 1-RDM ACTIVE STATE=" + std::to_string(k);
        auto M = flat_matrix("SSR 1-RDM ACTIVE" + suf + " STATE=" + std::to_string(k),
                             &rho_adiab[(static_cast<size_t>(k) * n_prop + k) * N2], N, N);
        set_array_variable(sector_psivar_name(s, base + suf), M);
        if (primary_alias) set_array_variable(sector_psivar_name(s, base), M);
    }

    // Adiabatic 1-RDM rho^(IJ) = <I|E_pq|J> (bra I; the (J,I) block is the transpose,
    // off-diagonal blocks are not symmetrized): rows I*n_rep+J, cols p*N+q, gathered
    // from rdm::adiabatic's blocks I*n_prop+J.
    std::vector<int> blocks;
    blocks.reserve(static_cast<size_t>(n_rep) * n_rep);
    for (int I = 0; I < n_rep; ++I)
        for (int J = 0; J < n_rep; ++J) blocks.push_back(I * n_prop + J);
    const std::string adiab = "SSR 1-RDM ADIABATIC" + suf;
    set_array_variable(sector_psivar_name(s, adiab),
                       gathered_rows(adiab, rho_adiab.data(), static_cast<int>(N2), blocks));
}

void REKS::print_state_radical(const reks::naturals::RadicalIndices& rad,
                               const reks::studio::Cassette& cassette, int n_print) const {
    const int n = std::min(n_print, rad.n_states);
    if (n < 1) return;
    mark_printed(kPrintedRadical);
    const int spin2 = cassette_spin2(cassette);
    const int K = si_cassette_index(cassette);
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { reks::report::append_printf(buf, fmt, args...); };
    const std::string rule = reks::report::table_rule(8 + 12 * reks::naturals::kRadColumns);
    reks::report::append_subsection(buf, cassette_title(cassette, "Radical character"));
    put("      %-8s%12s%12s%12s%12s%12s\n", "State", "y0", "y1", "N_D", "N_U", "N_U,nl");
    buf.append(rule);
    for (int k = 0; k < n; ++k) {
        const double* r = &rad.indices[static_cast<size_t>(k) * reks::naturals::kRadColumns];
        put("      %-8s", reks::report::state_label(spin2, k, K).c_str());
        for (int c = 0; c < reks::naturals::kRadColumns; ++c) {
            if (c < reks::naturals::kRadND && c >= rad.n_y)
                put("%12s", "-");
            else
                put("%12.6f", r[c]);
        }
        buf.push_back('\n');
    }
    buf.append(rule);
    const std::string y_dash = rad.n_y == 1   ? "- in y1 = no LUNO+1 in the active space.\n"
                               : rad.n_y == 0 ? "- in y0, y1 = no LUNO in the active space.\n"
                                              : "";
    reks::report::append_legend(buf, "Radical character of each state. y0, y1 = diradical/tetraradical indices\n"
                                     "from the LUNO/LUNO+1 occupations (0 = closed shell, 1 = pure radical).\n" +
                                         y_dash +
                                         "N_D, N_U, N_U,nl = effective number of unpaired electrons, sums over the\n"
                                         "active natural orbitals: N_D = sum occ(2-occ) (Takatsuka-Fueno-Yamaguchi),\n"
                                         "N_U = sum min(occ, 2-occ) (Head-Gordon, linear), N_U,nl = sum occ^2 (2-occ)^2\n"
                                         "(Head-Gordon, nonlinear).");
    print_text(buf);
}

void REKS::register_radical_wfn_variables(int K, int s, const reks::naturals::RadicalIndices& rad,
                                          int n_store, bool primary_alias) {
    const int m = std::min(n_store, rad.n_states);
    if (m < 1) return;
    const std::string suf = " K=" + std::to_string(K);
    const std::string idx = "SSR RADICAL INDICES";
    auto M = flat_matrix(idx + suf, rad.indices.data(), m, reks::naturals::kRadColumns);
    set_array_variable(sector_psivar_name(s, idx + suf), M);
    if (primary_alias) set_array_variable(sector_psivar_name(s, idx), M);
    const std::string up = "SSR UNPAIRED ATOMIC POPULATIONS";
    set_array_variable(sector_psivar_name(s, up + suf),
                       flat_matrix(up + suf, rad.unpaired.data(), m, rad.n_atom));
}

std::vector<reks::pop::ExcitonDescriptors> REKS::compute_state_exciton(
    const reks::SIResult& sir, const std::vector<double>& rho_adiab,
    const PropertyIntegralCache& ints, const std::vector<int>& atom_fragment) const {
    std::vector<reks::pop::ExcitonDescriptors> out;
    const int n_rep = sir.n_prop;
    const int N = sa_cassette_.n_active_orbitals();
    const size_t N2 = static_cast<size_t>(N) * N;
    if (rho_adiab.empty() || n_rep < 2 || N < 1) return out;
    ScopedStage _ss_exc(reports(4) ? &post_scf_times_ : nullptr, "state_exciton");
    const int n_frag = atom_fragment.empty() ? 1 : molecule_->nfragments();
    std::vector<double> delta(N2);
    // Fragment populations of each state, pops[I * n_frag + F], for dN_F of every pair.
    std::vector<double> pops;
    if (n_frag >= 2) {
        pops.resize(static_cast<size_t>(n_rep) * n_frag);
        for (int I = 0; I < n_rep; ++I) {
            const std::vector<double> p = reks::pop::fragment_populations(
                &rho_adiab[static_cast<size_t>(I * n_rep + I) * N2], N, ints.gL, atom_fragment, n_frag);
            std::copy(p.begin(), p.end(), pops.begin() + static_cast<size_t>(I) * n_frag);
        }
    }
    auto pop_of = [&](int I) { return pops.empty() ? nullptr : &pops[static_cast<size_t>(I) * n_frag]; };
    out.reserve(static_cast<size_t>(n_rep) * (n_rep - 1) / 2);
    // Pairs I < J in row-major order: entry si_pair_index(I, J, n_rep).
    for (int I = 0; I < n_rep; ++I) {
        const double* rhoII = &rho_adiab[static_cast<size_t>(I * n_rep + I) * N2];
        for (int J = I + 1; J < n_rep; ++J) {
            // T = rho^(IJ) (block I * n_rep + J), Delta = rho^(JJ) - rho^(II).
            const double* T = &rho_adiab[static_cast<size_t>(I * n_rep + J) * N2];
            const double* rhoJJ = &rho_adiab[static_cast<size_t>(J * n_rep + J) * N2];
            for (size_t pq = 0; pq < N2; ++pq) delta[pq] = rhoJJ[pq] - rhoII[pq];
            out.push_back(reks::pop::exciton_descriptors(T, delta.data(), N, ints.gL, ints.d_act,
                                                         ints.q_act, atom_fragment, n_frag,
                                                         pop_of(I), pop_of(J)));
        }
    }
    _ss_exc.release();
    if (reports(4)) log_post_scf_summary("state_exciton");
    return out;
}

void REKS::print_state_exciton(const std::vector<reks::pop::ExcitonDescriptors>& exc, int n_rep,
                               const reks::studio::Cassette& cassette, int n_print,
                               const std::vector<int>& atom_fragment,
                               const std::string& fragment_skip) const {
    if (exc.empty() || n_print < 2) return;
    mark_printed(kPrintedExciton);
    const int spin2 = cassette_spin2(cassette);
    const int K = si_cassette_index(cassette);
    const int w = pair_label_width(spin2, n_print, K);
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { reks::report::append_printf(buf, fmt, args...); };

    std::vector<int> entry;
    std::vector<std::string> head;
    reks::report::pair_columns(spin2, n_print, n_rep, entry, head, K);

    std::string rule = reks::report::table_rule(w + 6 * 10);
    reks::report::append_subsection(buf, cassette_title(cassette, "Exciton descriptors"));
    put("      %-*s%10s%10s%10s%10s%10s%10s\n", w, "Transition", "d_h->e", "sigma_h", "sigma_e", "d_exc",
        "R_eh", "p_prom");
    buf.append(rule);
    bool dashed = false;
    std::string omega_min;
    reks::report::append_printf(omega_min, "%g", kOrbitalPictureOmegaMin);
    reks::report::append_pair_rows(buf, n_print, [&](int I, int J) {
        const auto& e = exc[reks::si_pair_index(I, J, n_rep)];
        put("      %-*s", w, reks::report::pair_label(spin2, I, J, K).c_str());
        const bool shown = e.defined && e.moments[reks::pop::kExcOmega] >= kOrbitalPictureOmegaMin;
        dashed = dashed || !shown;
        for (int c = reks::pop::kExcDhe; c < reks::pop::kExcPromotion; ++c) {
            if (shown)
                put("%10.4f", e.moments[c]);
            else
                put("%10s", "-");
        }
        put("%10.4f\n", e.moments[reks::pop::kExcPromotion]);
    });
    buf.append(rule);
    reks::report::append_legend(
        buf, "Exciton descriptors (a0): d_h->e = hole-electron centroid distance\n"
             "(large = stronger charge-transfer character); sigma_h/e = hole/electron sizes;\n"
             "d_exc = rms electron-hole separation; R_eh = hole-electron correlation (-1..1);\n"
             "p_prom = number of electrons promoted I -> J." +
             std::string(dashed ? "\n- = Omega < " + omega_min + ", descriptors not meaningful." : ""));

    // Populations: rows atoms (or fragments), columns pairs.
    auto populations = [&](const char* title, const char* corner,
                           const std::vector<std::string>& rows,
                           const std::vector<double> reks::pop::ExcitonDescriptors::*field) {
        put("      %s\n", title);
        reks::report::append_value_table(buf, corner, rows, head,
                                         [&](int A, int c) { return (exc[entry[c]].*field)[A]; });
    };
    const std::vector<std::string> atom = atom_labels(*molecule_);
    reks::report::append_subsection(buf, cassette_title(cassette, "Hole and electron populations"));
    populations("Hole h_A", "Atom", atom, &reks::pop::ExcitonDescriptors::hole_atoms);
    buf.push_back('\n');
    populations("Electron e_A", "Atom", atom, &reks::pop::ExcitonDescriptors::particle_atoms);
    std::string legend = "Hole (h_A) and electron (e_A) populations of the transition per atom (Lowdin):\n"
                         "origin and destination of the excited electron; each column sums to Omega of the NTO table.";
    if (!fragment_skip.empty())
        legend += "\nCT fragment descriptors not computed: " + fragment_skip +
                  " (atom-resolved Omega_AB stored as variables).";
    reks::report::append_legend(buf, legend);

    if (has_fragments(exc)) {
        mark_printed(kPrintedFragmentCt);
        const int n_frag = molecule_->nfragments();
        // "F1 = atoms 1-6, F2 = atoms 7-12": 1-based atom runs of each fragment.
        std::string where;
        for (int F = 0; F < n_frag; ++F) {
            std::string runs;
            const int n_atom = static_cast<int>(atom_fragment.size());
            for (int A = 0; A < n_atom;) {
                if (atom_fragment[A] != F) {
                    ++A;
                    continue;
                }
                int B = A;
                while (B + 1 < n_atom && atom_fragment[B + 1] == F) ++B;
                runs += (runs.empty() ? "" : ",") + std::to_string(A + 1) +
                        (B > A ? "-" + std::to_string(B + 1) : "");
                A = B + 1;
            }
            where += (F ? ", F" : "F") + std::to_string(F + 1) + " = atoms " + runs;
        }

        // q_moved (14 wide), the CT column (kFragCT, 16 wide under its longer head), then the
        // rest; the Omega-normalized columns are "-" below kOrbitalPictureOmegaMin.
        static_assert(reks::pop::kFragCT == 0, "CT is the first fragment column");
        std::string ct_head, ct_body;
        reks::report::append_printf(ct_head, "      %-*s%14s%16s%10s%10s%10s%10s%10s\n", w,
                                    "Transition", "q_moved [e]", "h/e split", "PR_i", "PR_f", "PR_F",
                                    "DEL", "POS");
        reks::report::append_pair_rows(ct_body, n_print, [&](int I, int J) {
            const auto& e = exc[reks::si_pair_index(I, J, n_rep)];
            reks::report::append_printf(ct_body, "      %-*s", w,
                                        reks::report::pair_label(spin2, I, J, K).c_str());
            // q_moved = sum_F max(0, dN_F), dN_F = pop_F(J) - pop_F(I).
            double moved = 0.0;
            for (double dn : e.charge_fragments) moved += std::max(0.0, dn);
            reks::report::append_printf(ct_body, "%14.6f", moved);
            const bool shown = e.defined && e.moments[reks::pop::kExcOmega] >= kOrbitalPictureOmegaMin;
            if (e.fragment.empty() || !shown) {
                reks::report::append_printf(ct_body, "%16s", "-");
                for (int c = 1; c < reks::pop::kFragColumns; ++c)
                    reks::report::append_printf(ct_body, "%10s", "-");
            } else {
                reks::report::append_printf(ct_body, "%16.6f", e.fragment[0]);
                for (int c = 1; c < reks::pop::kFragColumns; ++c)
                    reks::report::append_printf(ct_body, "%10.6f", e.fragment[c]);
            }
            ct_body.push_back('\n');
        });
        rule = reks::report::fitted_rule(ct_head + ct_body);
        reks::report::append_subsection(
            buf, cassette_title(cassette, "Fragments: charge-transfer descriptors"));
        buf += ct_head + rule + ct_body + rule;
        reks::report::append_legend(
            buf, "q_moved = sum_F max(0, dN_F) (e) = charge transferred between fragments from I to J;\n"
                 "dN_F = Lowdin population of F in (J - I). h/e split = TheoDORE CT number: fraction of\n"
                 "the excitation with hole and electron on different fragments (both directions summed).\n"
                 "PR_i, PR_f, PR_F, DEL = participation ratios for hole, electron, both, and exciton delocalization.\n"
                 "POS = fragment where the excitation is localized (1 = F1, 2 = F2, ...).\n" +
                 where + ".");

        std::vector<std::string> frag(n_frag);
        for (int F = 0; F < n_frag; ++F) frag[F] = "F" + std::to_string(F + 1);
        reks::report::append_subsection(
            buf, cassette_title(cassette, "Fragments: hole and electron populations"));
        populations("Hole h_F", "Fragment", frag, &reks::pop::ExcitonDescriptors::hole_fragments);
        buf.push_back('\n');
        populations("Electron e_F", "Fragment", frag,
                    &reks::pop::ExcitonDescriptors::particle_fragments);
        buf.push_back('\n');
        put("      %s\n", "Net dN_F");
        reks::report::append_value_table(buf, "Fragment", frag, head, [&](int F, int c) {
            return exc[entry[c]].charge_fragments[F];
        });
        reks::report::append_legend(buf, "h_F, e_F = hole and electron populations of the "
                                         "transition density (Lowdin).");
    }
    print_text(buf);
}

void REKS::register_exciton_wfn_variables(int K, int s,
                                          const std::vector<reks::pop::ExcitonDescriptors>& exc,
                                          int n_rep, int n_store, const SharedMatrix& C_act,
                                          bool primary_alias) {
    // exc is packed over the pairs of n_rep states; the stored pairs are those of the
    // leading n_store states.
    const int m = std::min(n_store, n_rep);
    const std::vector<int> pairs = leading_pair_rows(m, n_rep);
    if (exc.empty() || pairs.empty()) return;
    const int n_trans = static_cast<int>(pairs.size());
    const int N = static_cast<int>(exc.front().delta_eigenvalues.size());
    const size_t n_atom2 = exc.front().omega_atoms.size();
    const int n_atom = static_cast<int>(exc.front().hole_atoms.size());
    const int n_frag = static_cast<int>(exc.front().hole_fragments.size());
    const bool fragments = has_fragments(exc);
    const std::string suf = " K=" + std::to_string(K);
    auto record = [&](const std::string& base, SharedMatrix M) {
        set_array_variable(sector_psivar_name(s, base + suf), M);
        if (primary_alias) set_array_variable(sector_psivar_name(s, base), M);
    };

    std::vector<double> mom(static_cast<size_t>(n_trans) * reks::pop::kExcColumns);
    std::vector<double> frag(static_cast<size_t>(n_trans) * reks::pop::kFragColumns, 0.0);
    std::vector<double> om(n_trans * n_atom2);
    std::vector<double> ev(static_cast<size_t>(n_trans) * N);
    for (int t = 0; t < n_trans; ++t) {
        const auto& e = exc[pairs[t]];
        std::copy(e.moments.begin(), e.moments.end(), &mom[static_cast<size_t>(t) * reks::pop::kExcColumns]);
        if (!e.fragment.empty())
            std::copy(e.fragment.begin(), e.fragment.end(), &frag[static_cast<size_t>(t) * reks::pop::kFragColumns]);
        std::copy(e.omega_atoms.begin(), e.omega_atoms.end(), &om[t * n_atom2]);
        std::copy(e.delta_eigenvalues.begin(), e.delta_eigenvalues.end(), &ev[static_cast<size_t>(t) * N]);
    }
    record("SSR EXCITON DESCRIPTORS",
           flat_matrix("SSR EXCITON DESCRIPTORS" + suf, mom.data(), n_trans, reks::pop::kExcColumns));
    record("SSR DIFFERENCE DENSITY EIGENVALUES",
           flat_matrix("SSR DIFFERENCE DENSITY EIGENVALUES" + suf, ev.data(), n_trans, N));
    if (fragments)
        record("SSR CT FRAGMENT DESCRIPTORS",
               flat_matrix("SSR CT FRAGMENT DESCRIPTORS" + suf, frag.data(), n_trans, reks::pop::kFragColumns));
    set_array_variable(sector_psivar_name(s, "SSR CT OMEGA ATOMS" + suf),
                       flat_matrix("SSR CT OMEGA ATOMS" + suf, om.data(), n_trans, static_cast<int>(n_atom2)));

    // Rows = pairs, columns = atoms (or fragments): one field of every entry.
    auto rows_of = [&](const std::string& base,
                       const std::vector<double> reks::pop::ExcitonDescriptors::*field, int ncol) {
        auto M = std::make_shared<Matrix>(base + suf, n_trans, ncol);
        for (int t = 0; t < n_trans; ++t)
            std::copy((exc[pairs[t]].*field).begin(), (exc[pairs[t]].*field).end(),
                      M->pointer(0)[t]);
        set_array_variable(sector_psivar_name(s, base + suf), M);
    };
    rows_of("SSR EXCITON HOLE POPULATIONS", &reks::pop::ExcitonDescriptors::hole_atoms, n_atom);
    rows_of("SSR EXCITON PARTICLE POPULATIONS", &reks::pop::ExcitonDescriptors::particle_atoms, n_atom);
    if (n_frag >= 2) {
        rows_of("SSR CT FRAGMENT HOLE POPULATIONS", &reks::pop::ExcitonDescriptors::hole_fragments,
                n_frag);
        rows_of("SSR CT FRAGMENT PARTICLE POPULATIONS",
                &reks::pop::ExcitonDescriptors::particle_fragments, n_frag);
    }

    // AO natural difference orbitals C_act V of every pair, columns by ascending eigenvalue.
    for (int I = 0, t = 0; I < m; ++I) {
        for (int J = I + 1; J < m; ++J, ++t) {
            const std::string name =
                "SSR NDO AO ROOT " + std::to_string(I) + " -> ROOT " + std::to_string(J) + suf;
            set_array_variable(sector_psivar_name(s, name),
                               ao_columns(name, C_act, exc[pairs[t]].delta_eigenvectors.data(), N));
        }
    }
}

namespace {
// Name of the coupling psivar base of fragments F < G (0-based), printed 1-based.
std::string coupling_name(const char* kind, const reks::pop::FragmentCouplings& c) {
    return std::string("SSR ") + kind + " COUPLINGS " + std::to_string(c.F + 1) + " " +
           std::to_string(c.G + 1);
}
}  // namespace

void REKS::print_fragment_couplings(const std::vector<reks::pop::FragmentCouplings>& cpl,
                                    const reks::studio::Cassette& cassette, int n_print) const {
    if (cpl.empty() || n_print < 2) return;
    const int spin2 = cassette_spin2(cassette);
    const int K = si_cassette_index(cassette);
    // A coupling is symmetric in its two states: nac_label form "S0/S1".
    auto pair = [&](int m, int n) { return reks::report::nac_label(spin2, m, n, K); };
    const int w = std::max(10, static_cast<int>(pair(n_print - 2, n_print - 1).size()) + 2);
    std::string lim;
    reks::report::append_printf(lim, "%g", kFragmentContrastMin);
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { reks::report::append_printf(buf, fmt, args...); };
    // A V_F is printed when it is defined and its contrast |D_mm - D_nn| reaches
    // kFragmentContrastMin; each partition is decided separately.
    auto shown = [](double v, double contrast) {
        return std::isfinite(v) && contrast >= kFragmentContrastMin;
    };
    auto value = [&](double v, double contrast) {
        if (shown(v, contrast)) {
            put("%18.6f%20.3f", v, v * pc_hartree2ev * 1000.0);
        } else {
            put("%18s%20s", "-", "-");
        }
    };
    // Table lines of the pairs in `pairs` (m < n, grouped by m with a blank line between
    // groups): header, rule, rows, rule.
    auto table = [&](const std::string& head, const std::vector<std::pair<int, int>>& pairs,
                     const std::function<void(int, int)>& cells) {
        std::string rows;
        std::swap(buf, rows);
        for (size_t t = 0; t < pairs.size(); ++t) {
            if (t > 0 && pairs[t].first != pairs[t - 1].first) buf.push_back('\n');
            put("      %-*s", w, pair(pairs[t].first, pairs[t].second).c_str());
            cells(pairs[t].first, pairs[t].second);
            buf.push_back('\n');
        }
        std::swap(buf, rows);
        const std::string rule = reks::report::fitted_rule(head + rows);
        buf += head + rule + rows + rule;
    };
    for (const auto& c : cpl) {
        const int n_rep = c.n_rep;
        const int n_exc = n_rep - 1;
        const std::string fg = "q(F" + std::to_string(c.F + 1) + ") - q(F" + std::to_string(c.G + 1) + ")";
        const std::string fx = "x(F" + std::to_string(c.F + 1) + ") - x(F" + std::to_string(c.G + 1) + ")";
        // Ill-conditioned FCD pair: Lowdin and Mulliken V_F both printed, of opposite sign or
        // differing in magnitude by more than a factor kFragmentPartitionRatio.
        auto ill = [&](size_t mn) {
            const double l = c.fcd_lowdin[mn], u = c.fcd_mulliken[mn];
            if (!shown(l, c.fcd_lowdin_contrast[mn]) || !shown(u, c.fcd_mulliken_contrast[mn]))
                return false;
            const double lo = std::min(std::abs(l), std::abs(u));
            const double hi = std::max(std::abs(l), std::abs(u));
            return l * u < 0.0 || hi > kFragmentPartitionRatio * lo;
        };
        reks::report::append_subsection(
            buf, cassette_title(cassette, "Fragment couplings F" + std::to_string(c.F + 1) + " - F" +
                                              std::to_string(c.G + 1)));

        // FCD: pairs with a V_F in at least one partition.
        std::vector<std::pair<int, int>> fcd_pairs;
        bool flagged = false;
        for (int m = 0; m < n_print; ++m)
            for (int n = m + 1; n < n_print; ++n) {
                const size_t mn = static_cast<size_t>(m) * n_rep + n;
                if (shown(c.fcd_lowdin[mn], c.fcd_lowdin_contrast[mn]) ||
                    shown(c.fcd_mulliken[mn], c.fcd_mulliken_contrast[mn])) {
                    fcd_pairs.emplace_back(m, n);
                    flagged = flagged || ill(mn);
                }
            }
        const int n_fcd = n_print * (n_print - 1) / 2;
        // A note line (not a table rule) ends the block: one blank line before the legend.
        bool note_last = true;
        if (fcd_pairs.empty()) {
            reks::report::append_legend(buf, "FCD (fragment charge difference): no pair of states "
                                             "with |D_I - D_J| >= " + lim + " e,\nD = " + fg +
                                             " (none printed)");
        } else {
            mark_printed(kPrintedFcd);
            buf.append("      FCD (fragment charge difference), all pairs of states\n");
            std::string head;
            reks::report::append_printf(head, "      %-*s%18s%20s  %18s%20s\n", w, "Coupling",
                                        "V_F Lowdin [Eh]", "V_F Lowdin [meV]", "V_F Mulliken [Eh]",
                                        "V_F Mulliken [meV]");
            table(head, fcd_pairs, [&](int m, int n) {
                const size_t mn = static_cast<size_t>(m) * n_rep + n;
                value(c.fcd_lowdin[mn], c.fcd_lowdin_contrast[mn]);
                buf.append("  ");
                value(c.fcd_mulliken[mn], c.fcd_mulliken_contrast[mn]);
                if (ill(mn)) buf.append("  *");
            });
            note_last = static_cast<int>(fcd_pairs.size()) < n_fcd;
            if (note_last)
                put("      %d of %d pairs not printed (|D_I - D_J| < %s)\n",
                    n_fcd - static_cast<int>(fcd_pairs.size()), n_fcd, lim.c_str());
        }

        // FED is built from <S0|E_pq|m>: pairs of excited states only.
        if (!c.fed.empty() && n_print > 2) {
            std::vector<std::pair<int, int>> fed_pairs;
            for (int m = 1; m + 1 < n_print; ++m)
                for (int n = m + 1; n < n_print; ++n) {
                    const size_t mn = static_cast<size_t>(m - 1) * n_exc + (n - 1);
                    if (shown(c.fed[mn], c.fed_contrast[mn])) fed_pairs.emplace_back(m, n);
                }
            const int n_fed = (n_print - 1) * (n_print - 2) / 2;
            buf.push_back('\n');
            note_last = true;
            if (fed_pairs.empty()) {
                reks::report::append_legend(buf, "FED (fragment excitation difference): no pair of "
                                                 "excited states with |D_I - D_J| >= " + lim + ",\nD = " +
                                                 fx + " (none printed)");
            } else {
                mark_printed(kPrintedFed);
                buf.append("      FED (fragment excitation difference), pairs of excited states\n");
                std::string head;
                reks::report::append_printf(head, "      %-*s%18s%20s\n", w, "Coupling",
                                            "V_F Lowdin [Eh]", "V_F Lowdin [meV]");
                table(head, fed_pairs, [&](int m, int n) {
                    value(c.fed[static_cast<size_t>(m - 1) * n_exc + (n - 1)],
                          c.fed_contrast[static_cast<size_t>(m - 1) * n_exc + (n - 1)]);
                });
                note_last = static_cast<int>(fed_pairs.size()) < n_fed;
                if (note_last)
                    put("      %d of %d pairs not printed (|D_I - D_J| < %s)\n",
                        n_fed - static_cast<int>(fed_pairs.size()), n_fed, lim.c_str());
            }
        }
        if (note_last) buf.push_back('\n');
        std::string legend =
            "Diabatic coupling V_F between F" + std::to_string(c.F + 1) + " and F" +
            std::to_string(c.G + 1) + ": FCD = charge-transfer coupling, D = " + fg + ";\n"
            "FED = excitation-transfer coupling, D = " + fx + ". Larger |V_F| = stronger\n"
            "inter-fragment coupling. Printed: pairs with |D_I - D_J| >= " + lim + ".";
        if (flagged)
            reks::report::append_printf(legend,
                                        "\n* = Lowdin and Mulliken V_F differ in sign or by more "
                                        "than a factor %g:\nthe pair is ill-conditioned, V_F not usable.",
                                        kFragmentPartitionRatio);
        if (c.fed.empty() || n_print < 3) legend += "\nFED requires >= 3 printed states.";
        reks::report::append_legend(buf, legend);
    }
    print_text(buf);
}

void REKS::register_coupling_wfn_variables(int K, int s,
                                           const std::vector<reks::pop::FragmentCouplings>& cpl,
                                           int n_store) {
    const std::string suf = " K=" + std::to_string(K);
    for (const auto& c : cpl) {
        const int m = std::min(n_store, c.n_rep);
        // Leading k x k block of the n x n matrix v (couplings over all c.n_rep states).
        auto record = [&](const std::string& base, const std::vector<double>& v, int n, int k) {
            if (k < 1) return;
            auto M = std::make_shared<Matrix>(base + suf, k, k);
            for (int r = 0; r < k; ++r)
                std::copy(&v[static_cast<size_t>(r) * n], &v[static_cast<size_t>(r) * n + k],
                          M->pointer(0)[r]);
            set_array_variable(sector_psivar_name(s, base + suf), M);
        };
        record(coupling_name("FCD LOWDIN", c), c.fcd_lowdin, c.n_rep, m);
        record(coupling_name("FCD MULLIKEN", c), c.fcd_mulliken, c.n_rep, m);
        if (!c.fed.empty()) record(coupling_name("FED", c), c.fed, c.n_rep - 1, m - 1);
    }
}

std::vector<double> REKS::state_mo_occupations(int K, int root, int nmo,
                                               reks::rdm::DiabaticRdm& rho_diab) const {
    const reks::studio::Cassette& cassette = si_cassettes_[K];
    const reks::SIResult& sir = si_results_[K];
    const int N = sa_cassette_.n_active_orbitals();
    std::vector<double> diag(N, 0.0);
    const bool stored = K < static_cast<int>(post_si_reuse_.active_occ.size()) &&
                        root < sir.n_prop &&
                        post_si_reuse_.active_occ[K].size() >= static_cast<size_t>(root + 1) * N;
    if (stored) {
        const std::vector<double>& kept = post_si_reuse_.active_occ[K];
        std::copy(kept.begin() + static_cast<size_t>(root) * N,
                  kept.begin() + static_cast<size_t>(root + 1) * N, diag.begin());
    } else if (reks::studio::has_diabatic_rdm(catalog_)) {
        // rho^(rr)_pp = sum_L c_rL t_Lp,  t_Lp = sum_K c_rK rho^(KL)_pp.
        if (rho_diab.empty()) rho_diab = reks::rdm::diabatic(reel_, cassette);
        const int n_si = rho_diab.n_si;
        const double* c = sir.coeffs.data() + static_cast<size_t>(root) * sir.n_states;
        std::vector<double> t(static_cast<size_t>(n_si) * N, 0.0);
        for (int Kc = 0; Kc < n_si; ++Kc)
            for (size_t z = rho_diab.row_ptr[Kc]; z < rho_diab.row_ptr[Kc + 1]; ++z) {
                const int pq = rho_diab.col_pq[z];
                if (pq % (N + 1) == 0)
                    t[static_cast<size_t>(rho_diab.col_L[z]) * N + pq / (N + 1)] +=
                        c[Kc] * rho_diab.val[z];
            }
        for (int L = 0; L < n_si; ++L)
            for (int p = 0; p < N; ++p) diag[p] += c[L] * t[static_cast<size_t>(L) * N + p];
    } else {
        return {};
    }
    std::vector<double> occ(nmo, 0.0);
    for (int p = 0; p < std::min(Ncore_, nmo); ++p) occ[p] = 2.0;
    for (int p = 0; p < N; ++p)
        if (active_mo_indices_[p] < nmo) occ[active_mo_indices_[p]] = diag[p];
    return occ;
}

reks::ekt::EktState REKS::publish_ekt(const SharedMatrix& W_mo, const SharedMatrix& D_mo,
                                      int sector, const std::string& state_label,
                                      const std::function<std::string(const std::string&)>& name_of) {
    ScopedTimer _st_ekt("REKS: ekt");
    // Occupied space = core + active window (contiguous, active_mo_indices_[i] = Ncore_ + i).
    const int n_occ = active_mo_indices_.empty() ? Ncore_ : active_mo_indices_.back() + 1;
    reks::ekt::EktState st;
    st.label = state_label;
    st.res = reks::ekt::solve(W_mo, D_mo, n_occ, options_.get_double("REKS_EKT_OCC_TOL"));
    st.spin_averaged = catalog_.sector_entry(run_to_blob_[sector]).spin2 != 0;
    const reks::ekt::EktResult& res = st.res;

    auto row = [&](const std::string& what, const std::vector<double>& v) {
        const std::string name = name_of(what);
        set_array_variable(name, flat_matrix(name, v.data(), 1, static_cast<int>(v.size())));
    };
    row("EKT IONIZATION ENERGIES", res.ip);
    row("EKT POLE STRENGTHS", res.pole);
    row("EKT NATURAL OCCUPATIONS", res.nat_occ);
    set_array_variable(name_of("DYSON ORBITALS MO"), res.dyson_mo);
    auto dyson_ao = linalg::doublet(reel_.Ca_fock_transform, res.dyson_mo);
    dyson_ao->set_name("EKT Dyson orbitals (AO)");
    set_array_variable(name_of("DYSON ORBITALS AO"), dyson_ao);
    return st;
}

void REKS::publish_ensemble_ekt() {
    if (!catalog_.data || !reel_.Ca_fock_transform)
        throw PSIEXCEPTION("REKS_EKT: no converged REKS ensemble to take the EKT of.");
    const int nmo = reel_.Ca_fock_transform->colspi()[0];

    // W = sym(F_gen): the antisymmetric part is the SA orbital gradient, zero at
    // convergence up to the SCF tolerance. The returned workspace is cloned at once.
    SharedMatrix W = build_generalized_fock()->clone();
    const double asym = reks::ekt::max_asymmetry(*W);
    W->hermitivitize();
    if (asym > 1e-8 && reports(2))
        outfile->Printf("\n  REKS EKT: generalized Fock symmetrized, max |F - F^T| = %.3e "
                        "(SA orbital gradient)\n", asym);

    // D = 2 f^SA, the FON density of the ensemble.
    const std::vector<double> f_sa = reks::response::sa_active_occupations(
        sa_cassette_, reel_.fon_state[sa_sector()], active_mo_indices_, Ncore_, nmo);
    auto D = std::make_shared<Matrix>("REKS FON density", nmo, nmo);
    for (int p = 0; p < nmo; ++p) D->set(0, p, p, 2.0 * f_sa[p]);

    if (reports(2))
        outfile->Printf("\n  ==> Ionization energies (EKT) and Dyson orbitals, SA-REKS ensemble <==\n\n");
    reks::ekt::EktState st = publish_ekt(W, D, sa_sector(), "SA-REKS", [&](const std::string& what) {
        return sector_psivar_name(sa_sector(), "REKS " + what);
    });
    // Unrelaxed MO occupations of the ensemble: the diagonal of D.
    st.mo_occ.resize(nmo);
    for (int p = 0; p < nmo; ++p) st.mo_occ[p] = 2.0 * f_sa[p];
    reks::ekt::print_section({std::move(st)}, mo_labels(), "D", active_mo_indices_, "",
                             functional_->needs_xc());
    if (reports(2)) mark_printed(kPrintedEkt);
}

void REKS::print_mo_consistency() const {
    if (!reel_.Ca_fock_transform) return;

    const int nao = Ca_->nrow();
    const int nmo = Ca_->ncol();
    double** Cp = Ca_->pointer(0);
    double** Cp_fock = reel_.Ca_fock_transform->pointer(0);

    int act_min = active_mo_indices_[0], act_max = active_mo_indices_[0];
    for (int idx : active_mo_indices_) {
        act_min = std::min(act_min, idx);
        act_max = std::max(act_max, idx);
    }
    const int mo_lo = std::max(0, act_min - 4);
    const int mo_hi = std::min(nmo - 1, act_max + 4);
    const int nshow = mo_hi - mo_lo + 1;

    outfile->Printf("\n  [MO-CONSISTENCY] Ca_ (post form_C) vs reel_.Ca_fock_transform (used for F_MO / SI):\n");

    outfile->Printf("%21s", "");
    for (int j = 0; j < nshow; ++j) {
        int mo_j = mo_lo + j;
        const char* tag = (mo_j < act_min) ? "core" : (mo_j > act_max ? "virt" : "act ");
        outfile->Printf("    %s[%4d]      ", tag, mo_j);
    }
    outfile->Printf("\n");

    outfile->Printf("%21s", "");
    for (int j = 0; j < nshow; ++j) outfile->Printf("        Ca     Cfock");
    outfile->Printf("\n");

    for (int mu = 0; mu < nao; ++mu) {
        outfile->Printf("           AO  [%4d]", mu);
        for (int j = 0; j < nshow; ++j) {
            int mo_j = mo_lo + j;
            outfile->Printf("   %+7.4f   %+7.4f", Cp[mu][mo_j], Cp_fock[mu][mo_j]);
        }
        outfile->Printf("\n");
    }
}

void REKS::print_f_reks_mo_debug() const {
    if (!reel_.F_reks_MO) return;

    const int nmo = reel_.F_reks_MO->ncol();
    double** Fp = reel_.F_reks_MO->pointer(0);

    int act_min = active_mo_indices_[0], act_max = active_mo_indices_[0];
    for (int idx : active_mo_indices_) {
        act_min = std::min(act_min, idx);
        act_max = std::max(act_max, idx);
    }
    const int mo_lo = std::max(0, act_min - 4);
    const int mo_hi = std::min(nmo - 1, act_max + 4);
    const int nshow = mo_hi - mo_lo + 1;

    outfile->Printf("\n  [F_REKS_MO] SA coupling Fock in MO basis\n");

    outfile->Printf("%21s", "");
    for (int j = 0; j < nshow; ++j) {
        int mo_j = mo_lo + j;
        const char* tag = (mo_j < act_min) ? "core" : (mo_j > act_max ? "virt" : "act ");
        outfile->Printf("  %s[%4d]", tag, mo_j);
    }
    outfile->Printf("\n");

    for (int i = 0; i < nshow; ++i) {
        int mo_i = mo_lo + i;
        const char* tag = (mo_i < act_min) ? "core" : (mo_i > act_max ? "virt" : "act ");
        outfile->Printf("           %s[%4d]", tag, mo_i);
        for (int j = 0; j < nshow; ++j) {
            int mo_j = mo_lo + j;
            outfile->Printf("   %+9.5f", Fp[mo_i][mo_j]);
        }
        outfile->Printf("\n");
    }
}

void REKS::print_si_hamiltonian_overlap(const reks::studio::Cassette& cassette,
                                        const reks::SIResult& sir) const {
    if (sir.hamiltonian.empty()) return;
    const int nsi = sir.n_states;
    if (nsi <= 0) return;

    const std::vector<int>& K_indices = cassette.K_indices;

    reks::report::print_si_matrix(sa_cassette_, "Pre-diagonalization SI Hamiltonian",
                                    sir.hamiltonian, nsi, K_indices);
    if (!sir.overlap.empty()) {
        reks::report::print_si_matrix(sa_cassette_, "SI Overlap S",
                                        sir.overlap, nsi, K_indices);
    }
}

void REKS::print_fon_table(const reks::studio::Cassette& cassette) const {
    if (!reports(2)) return;
    const int n_active = static_cast<int>(active_mo_indices_.size());
    if (n_active <= 0 || !epsilon_a_) return;

    const int n_gen = cassette.n_generations();
    const auto* tpl_tab = cassette.geminal_templates();

    auto add_unique = [](std::vector<int>& v, int x) {
        if (std::find(v.begin(), v.end(), x) == v.end()) v.push_back(x);
    };

    // Distinct scheme tags active in any generation of the cassette.
    std::vector<int> scheme_tags;
    for (int gen = 0; gen < n_gen; ++gen)
        for (int g : cassette.geminals_active_gen(gen))
            add_unique(scheme_tags, tpl_tab[g].scheme);
    std::sort(scheme_tags.begin(), scheme_tags.end());

    auto gen_has_tag = [&](int gen, int tag) {
        for (int g : cassette.geminals_active_gen(gen))
            if (tpl_tab[g].scheme == tag) return true;
        return false;
    };
    auto orb_letter = [&](int p) { return reks::report::orbital_label(p); };

    // Pair partition is generation-independent; collect the scheme's distinct orbital pairs.
    auto pair_partition_label = [&](int tag) {
        std::string out;
        std::vector<std::pair<int, int>> seen;
        for (int gen = 0; gen < n_gen; ++gen) {
            for (int g : cassette.geminals_active_gen(gen)) {
                const auto& gem = tpl_tab[g];
                if (gem.scheme != tag) continue;
                std::pair<int, int> pr{cassette.geminal_orbital(g, 0), cassette.geminal_orbital(g, 1)};
                if (std::find(seen.begin(), seen.end(), pr) != seen.end()) continue;
                seen.push_back(pr);
                if (!out.empty()) out += " & ";
                out += "(" + orb_letter(pr.first) + "," + orb_letter(pr.second) + ")";
            }
        }
        return out;
    };

    // Per-orbital FON for one (generation, scheme tag); filled[k] flags orbitals used by the scheme.
    auto build_fon = [&](int gen, int tag) {
        std::vector<double> fon(n_active, 0.0);
        std::vector<int> filled(n_active, 0);
        const auto& cass_fons = reel_.fon_state[cassette.sector()];
        for (int g : cassette.geminals_active_gen(gen)) {
            const auto& tmpl = tpl_tab[g];
            if (tmpl.scheme != tag) continue;
            const auto orbs = cassette.geminal_orbital_span(g);
            bool in_range = true;
            for (int k = 0; k < orbs.size(); ++k)
                if (orbs[k] < 0 || orbs[k] >= n_active) { in_range = false; break; }
            if (!in_range) continue;
            const auto& fon_g = cass_fons.layers[gen][g];
            for (int k = 0; k < orbs.size(); ++k) {
                fon[orbs[k]] = fon_g.n[k];
                filled[orbs[k]] = 1;
            }
        }
        return std::make_pair(std::move(fon), std::move(filled));
    };

    const int label_w = 22;
    const int cell_w = 12;
    const int rule_w = label_w + cell_w * n_active + 4;
    const std::string rule(rule_w, '-');

    outfile->Printf("\n    %s Fractional Occupation Numbers (active orbitals)\n",
                    reks::report::next_table_tag().c_str());
    outfile->Printf("    %s\n", rule.c_str());

    for (size_t i = 0; i < scheme_tags.size(); ++i) {
        outfile->Printf("      %-14s Scheme %d: %s\n",
                        i == 0 ? "Geminal Pairs" : "",
                        scheme_tags[i],
                        pair_partition_label(scheme_tags[i]).c_str());
    }
    outfile->Printf("    %s\n", rule.c_str());

    // Energy-rank labels (slot order), matching the orbital-energy block.
    const std::vector<std::string> rk_lab = active_orbital_labels();
    outfile->Printf("      %-14s ", "Orbital");
    for (int k = 0; k < n_active; ++k)
        outfile->Printf(" %10s ", rk_lab[k].c_str());
    outfile->Printf("\n");

    // epsilon_a_ irrep 0: REKS is C1.
    outfile->Printf("      %-14s ", "Energy (Ha)");
    for (int k = 0; k < n_active; ++k) {
        outfile->Printf(" %10.6f ", epsilon_a_->get(0, active_mo_indices_[k]));
    }
    outfile->Printf("\n");

    outfile->Printf("      %-14s ", "REKS label");
    for (int k = 0; k < n_active; ++k) {
        const std::string lab = reks::report::orbital_label(k);
        outfile->Printf(" %10s ", lab.c_str());
    }
    outfile->Printf("\n");

    for (int tag : scheme_tags) {
        for (int gen = 0; gen < n_gen; ++gen) {
            if (!gen_has_tag(gen, tag)) continue;
            auto [fon, filled] = build_fon(gen, tag);
            const std::string chan = reks::studio::fon_channel_name(gen, cassette.sector());
            char header[40];
            std::snprintf(header, sizeof(header), "%s-FON (Scheme%d)", chan.c_str(), tag);
            outfile->Printf("      %-13s", header);
            for (int k = 0; k < n_active; ++k) {
                if (filled[k]) outfile->Printf(" %10.6f ", fon[k]);
                else           outfile->Printf(" %10s ", "--");
            }
            outfile->Printf("\n");
        }
    }

    outfile->Printf("    %s\n", rule.c_str());
}

std::shared_ptr<REKS> REKS::c1_deep_copy(std::shared_ptr<BasisSet> basis) {
    auto wfn = Wavefunction::c1_deep_copy(basis);
    auto reks_wfn = std::make_shared<REKS>(wfn, functional_, wfn->options(), wfn->psio());

    if (Ca_) {
        reks_wfn->Ca_ = Ca_subset("AO", "ALL");
        reks_wfn->Cb_ = reks_wfn->Ca_;
    }
    if (Da_) {
        reks_wfn->Da_ = Da_subset("AO");
        reks_wfn->Db_ = reks_wfn->Da_;
    }
    if (Fa_) {
        reks_wfn->Fa_ = Fa_subset("AO");
        reks_wfn->Fb_ = reks_wfn->Fa_;
    }
    if (epsilon_a_) {
        reks_wfn->epsilon_a_ = epsilon_subset_helper(epsilon_a_, nalphapi_, "AO", "ALL");
        reks_wfn->epsilon_b_ = reks_wfn->epsilon_a_;
    }

    // H_ and X_ come back empty from base construction; restore them.
    auto SO2AO = aotoso()->transpose();
    if (H_) reks_wfn->H_->remove_symmetry(H_, SO2AO);
    if (X_) reks_wfn->X_->remove_symmetry(X_, SO2AO);

    return reks_wfn;
}

// IPR delocalization penalty:
//   E_pen  = lambda * sum_i sum_A p_A(i)^2
//   p_A(i) = sum_{mu in A} Ctil[mu,i]^2,  Ctil = S^{1/2} * Ca[:, active]

void REKS::build_ipr_static_data() {
    if (!S_)
        throw PSIEXCEPTION("[IPR] S_ not allocated");
    if (nirrep_ != 1)
        throw PSIEXCEPTION("[IPR] requires c1 symmetry (nirrep_=1)");

    S_half_ = S_->clone();
    S_half_->set_name("S^{1/2}");
    S_half_->power(0.5, 1.0e-12);

    int nso = basisset_->nbf();
    ao2atom_.resize(nso);
    for (int mu = 0; mu < nso; ++mu)
        ao2atom_[mu] = basisset_->function_to_center(mu);

    n_atoms_ipr_ = molecule_->natom();
    atom_to_ao_.assign(n_atoms_ipr_, std::vector<int>());
    for (int mu = 0; mu < nso; ++mu)
        atom_to_ao_[ao2atom_[mu]].push_back(mu);
}

void REKS::compute_loewdin_populations(
    std::vector<std::vector<double>>& p_A,
    std::vector<std::vector<double>>& a_A) const {
    timer_on("REKS: compute_loewdin_populations");

    int nso    = basisset_->nbf();
    int n_act  = static_cast<int>(active_mo_indices_.size());
    int npairs = n_act * (n_act - 1) / 2;

    auto Ca_act = std::make_shared<Matrix>("Ca_active", nso, n_act);
    double** Cap      = Ca_->pointer(0);
    double** Ca_act_p = Ca_act->pointer(0);
    for (int mu = 0; mu < nso; ++mu)
        for (int i = 0; i < n_act; ++i)
            Ca_act_p[mu][i] = Cap[mu][active_mo_indices_[i]];

    // Reuse the memo when the active columns are bit-identical to the last build.
    if (ipr_pop_Ca_act_ && ipr_pop_Ca_act_->rowdim(0) == nso &&
        ipr_pop_Ca_act_->coldim(0) == n_act) {
        double** Cached = ipr_pop_Ca_act_->pointer(0);
        bool same = true;
        for (int mu = 0; mu < nso && same; ++mu)
            for (int i = 0; i < n_act; ++i)
                if (Ca_act_p[mu][i] != Cached[mu][i]) { same = false; break; }
        if (same) {
            p_A = ipr_pop_p_A_;
            a_A = ipr_pop_a_A_;
            timer_off("REKS: compute_loewdin_populations");
            return;
        }
    }

    // W = S^{1/2}*Ca (LOWDIN -> Ctil) or S*Ca (MULLIKEN).
    auto W = std::make_shared<Matrix>("W (IPR)", nso, n_act);
    double** Wp = W->pointer(0);

    const bool use_lowdin = (ipr_method_ == "LOWDIN");
    if (use_lowdin) {
        double** Sh = S_half_->pointer(0);
        C_DGEMM('N', 'N', nso, n_act, nso,
                1.0, Sh[0], nso,
                     Ca_act_p[0], n_act,
                0.0, Wp[0], n_act);
    } else {
        double** Sp = S_->pointer(0);
        C_DGEMM('N', 'N', nso, n_act, nso,
                1.0, Sp[0], nso,
                     Ca_act_p[0], n_act,
                0.0, Wp[0], n_act);
    }

    p_A.assign(n_act, std::vector<double>(n_atoms_ipr_, 0.0));
    a_A.assign(npairs, std::vector<double>(n_atoms_ipr_, 0.0));

    for (int A = 0; A < n_atoms_ipr_; ++A) {
        for (int mu : atom_to_ao_[A]) {
            if (use_lowdin) {
                for (int i = 0; i < n_act; ++i) {
                    double wi = Wp[mu][i];
                    p_A[i][A] += wi * wi;
                }
                int idx = 0;
                for (int i = 0; i < n_act; ++i) {
                    double wi = Wp[mu][i];
                    for (int j = i + 1; j < n_act; ++j) {
                        a_A[idx][A] += wi * Wp[mu][j];
                        ++idx;
                    }
                }
            } else {
                for (int i = 0; i < n_act; ++i) {
                    p_A[i][A] += Ca_act_p[mu][i] * Wp[mu][i];
                }
                int idx = 0;
                for (int i = 0; i < n_act; ++i) {
                    for (int j = i + 1; j < n_act; ++j) {
                        a_A[idx][A] += 0.5 * (Ca_act_p[mu][i] * Wp[mu][j]
                                            + Ca_act_p[mu][j] * Wp[mu][i]);
                        ++idx;
                    }
                }
            }
        }
    }

    // Closure invariant: sum_A p_A(i) = 1 for every active MO.
    for (int i = 0; i < n_act; ++i) {
        double s = 0.0;
        for (int A = 0; A < n_atoms_ipr_; ++A) s += p_A[i][A];
        if (std::abs(s - 1.0) > 1.0e-6) {
            timer_off("REKS: compute_loewdin_populations");
            throw PSIEXCEPTION(
                "[IPR] population closure failed for active MO; "
                "basis or S_half_ is corrupt");
        }
    }

    ipr_pop_Ca_act_ = Ca_act;
    ipr_pop_p_A_    = p_A;
    ipr_pop_a_A_    = a_A;
    timer_off("REKS: compute_loewdin_populations");
}

// Participation ratio of an active MO over the atomic populations p_A(i):
//   PR_i = 1 / sum_A p_A(i)^2
// Runs from 1 (all population on one centre) to n_atoms (even spread).
double REKS::active_pr_min() const {
    const int n_act = static_cast<int>(active_mo_indices_.size());
    if (n_act == 0 || n_atoms_ipr_ == 0 || !S_half_) return -1.0;

    std::vector<std::vector<double>> p_A, a_A;
    compute_loewdin_populations(p_A, a_A);

    double pr_min = -1.0;
    for (int i = 0; i < n_act; ++i) {
        double s2 = 0.0;
        for (int A = 0; A < n_atoms_ipr_; ++A) s2 += p_A[i][A] * p_A[i][A];
        if (s2 <= 0.0) return -1.0;
        const double pr = 1.0 / s2;
        if (pr_min < 0.0 || pr < pr_min) pr_min = pr;
    }
    return pr_min;
}

double REKS::compute_ipr_penalty_energy() const {
    if (lambda_ipr_ == 0.0) {
        last_ipr_total_ = 0.0;
        last_ipr_epen_  = 0.0;
        return 0.0;
    }
    std::vector<std::vector<double>> p_A, a_A;
    compute_loewdin_populations(p_A, a_A);

    int n_act = static_cast<int>(active_mo_indices_.size());
    double ipr = 0.0;
    for (int i = 0; i < n_act; ++i)
        for (int A = 0; A < n_atoms_ipr_; ++A)
            ipr += p_A[i][A] * p_A[i][A];

    last_ipr_total_ = ipr;
    last_ipr_epen_  = lambda_ipr_ * ipr;
    return last_ipr_epen_;
}

void REKS::add_ipr_contribution_to_F_gen(SharedMatrix F_gen) const {
    if (lambda_ipr_ == 0.0) return;

    std::vector<std::vector<double>> p_A, a_A;
    compute_loewdin_populations(p_A, a_A);

    int n_act = static_cast<int>(active_mo_indices_.size());
    double** Fg = F_gen->pointer(0);

    // Transpose entry [q,p] uses p_A(q), not p_A(p): the fill is asymmetric.
    // Diagonal stays zero (no shift of orbital energies).
    double gmax = 0.0;
    int idx = 0;
    for (int i = 0; i < n_act; ++i) {
        for (int j = i + 1; j < n_act; ++j) {
            int mi = active_mo_indices_[i];
            int mj = active_mo_indices_[j];
            double fij = 0.0, fji = 0.0;
            for (int A = 0; A < n_atoms_ipr_; ++A) {
                double a = a_A[idx][A];
                fij += p_A[i][A] * a;
                fji += p_A[j][A] * a;
            }
            fij *= 2.0 * lambda_ipr_;
            fji *= 2.0 * lambda_ipr_;
            Fg[mi][mj] += fij;
            Fg[mj][mi] += fji;
            double g = -2.0 * (fij - fji);
            gmax = std::max(gmax, std::abs(g));
            ++idx;
        }
    }
    last_ipr_gmax_ = gmax;
}

void REKS::add_ipr_contribution_to_hessian(
    std::vector<double>& hess, int N) const {

    if (lambda_ipr_ == 0.0) return;

    std::vector<std::vector<double>> p_A, a_A;
    compute_loewdin_populations(p_A, a_A);

    int n_act = static_cast<int>(active_mo_indices_.size());
    int n_rot = n_act * (n_act - 1) / 2;
    if (n_rot == 0) return;

    // IPR penalty Hessian in the orbital-rotation basis (rows/cols = active pairs
    // (p<q)):
    //   Hess[(pq),(rs)] = lambda * sum_A (H1 + H2)
    //   H1 = first-order-squared term (8 * a_pq * a_rs * Kronecker pattern)
    //   H2 = exp(K) second-order curvature term (double commutator)
    // M_A(i,j) below unifies the two population kinds: p_A on the diagonal, a_A
    // off-diagonal.

    // Pair index for i<j on a flat upper-triangle row-major layout.
    auto pidx = [n_act](int i, int j) {
        return i * n_act - i * (i + 1) / 2 + (j - i - 1);
    };
    auto Mget = [&](int A, int i, int j) -> double {
        if (i == j) return p_A[i][A];
        return (i < j) ? a_A[pidx(i, j)][A] : a_A[pidx(j, i)][A];
    };

    for (int p = 0; p < n_act; ++p) {
        for (int q = p + 1; q < n_act; ++q) {
            int row = pidx(p, q);
            for (int r = 0; r < n_act; ++r) {
                for (int s = r + 1; s < n_act; ++s) {
                    int col = pidx(r, s);
                    if (col < row) continue;

                    double H1 = 0.0, H2 = 0.0;
                    for (int A = 0; A < n_atoms_ipr_; ++A) {
                        double apq = a_A[pidx(p, q)][A];
                        double ars = a_A[pidx(r, s)][A];

                        // H^{(1)} = 8 * a_pq * a_rs * (d_pr + d_qs - d_ps - d_qr)
                        double sign = static_cast<double>(
                            (p == r) - (p == s) + (q == s) - (q == r));
                        H1 += 8.0 * apq * ars * sign;

                        // H^{(2)}, the exp(K) second-order term
                        // sum_i P^{ii} ([[P,E_pq],E_rs] + [[P,E_rs],E_pq])^{ii}: the
                        // double commutator symmetrized over both orderings of the
                        // rotation pair. G1 is the (r,s) ordering, G2 the (p,q)
                        // ordering; G1 == G2 when (p,q) == (r,s).
                        //   G1 = d_ps M(r,q) - d_pr M(s,q) + d_qs M(p,r) - d_qr M(p,s)
                        //   G2 = d_sq M(r,p) + d_rq M(p,s) - d_sp M(r,q) - d_rp M(q,s)
                        double G1 = 0.0;
                        if (p == s) G1 += Mget(A, r, q);
                        if (p == r) G1 -= Mget(A, s, q);
                        if (q == s) G1 += Mget(A, p, r);
                        if (q == r) G1 -= Mget(A, p, s);

                        double G2 = 0.0;
                        if (s == q) G2 += Mget(A, r, p);
                        if (r == q) G2 += Mget(A, p, s);
                        if (s == p) G2 -= Mget(A, r, q);
                        if (r == p) G2 -= Mget(A, q, s);

                        H2 += 2.0 * G1 * (p_A[q][A] - p_A[p][A])
                            + 2.0 * G2 * (p_A[s][A] - p_A[r][A]);
                    }

                    double Hpq_rs = lambda_ipr_ * (H1 + H2);
                    hess[row * N + col] += Hpq_rs;
                    if (row != col)
                        hess[col * N + row] += Hpq_rs;
                }
            }
        }
    }
}

void REKS::ipr_hessian_diag_aa(std::vector<double>& diag_out) const {
    int n_act = static_cast<int>(active_mo_indices_.size());
    int n_rot = n_act * (n_act - 1) / 2;
    diag_out.assign(n_rot, 0.0);
    if (lambda_ipr_ == 0.0 || n_rot == 0) return;

    // N = n_rot packs the active-active Hessian block densely; [idx][idx] is
    // then the per-pair IPR curvature.
    std::vector<double> H(static_cast<size_t>(n_rot) * n_rot, 0.0);
    add_ipr_contribution_to_hessian(H, n_rot);
    for (int idx = 0; idx < n_rot; ++idx)
        diag_out[idx] = H[static_cast<size_t>(idx) * n_rot + idx];
}

void REKS::print_ipr_iteration_diagnostic(int iter, double g_orb_max) const {
    int n_act = static_cast<int>(active_mo_indices_.size());

    std::vector<std::vector<double>> p_A, a_A;
    compute_loewdin_populations(p_A, a_A);
    double ipr_tot = 0.0;
    for (int i = 0; i < n_act; ++i)
        for (int A = 0; A < n_atoms_ipr_; ++A)
            ipr_tot += p_A[i][A] * p_A[i][A];
    last_ipr_total_ = ipr_tot;

    double ipr_can_ref = (n_atoms_ipr_ > 0)
                         ? static_cast<double>(n_act) / n_atoms_ipr_
                         : 0.0;
    double ipr_loc_ref = 0.5 * static_cast<double>(n_act);
    double threshold   = 0.5 * (ipr_can_ref + ipr_loc_ref);
    const char* basin  = (ipr_tot < threshold) ? "CAN" : "LOC";

    double lam   = lambda_ipr_;
    double E_pen = lam * ipr_tot;
    double gmax  = last_ipr_gmax_;
    double ratio = (g_orb_max > 1e-15) ? (gmax / g_orb_max) : 0.0;

    outfile->Printf(
        "  [IPR] iter=%d lambda=%.3e IPR=%.4f Epen=%.3e "
        "|g|max=%.3e g/gSA=%.2f basin=%s(can=%.3f loc=%.3f)\n",
        iter, lam, ipr_tot, E_pen, gmax, ratio,
        basin, ipr_can_ref, ipr_loc_ref);

    if (catalog_.data) {
        auto n_fon_vec = n_fon_vector();
        auto m_fon_vec = m_fon_vector();
        outfile->Printf("  [IPR] iter=%d n-FON=(", iter);
        for (size_t k = 0; k < n_fon_vec.size(); ++k)
            outfile->Printf("%.6f%s", n_fon_vec[k],
                            k + 1 < n_fon_vec.size() ? ", " : "");
        outfile->Printf(") m-FON=(");
        for (size_t k = 0; k < m_fon_vec.size(); ++k)
            outfile->Printf("%.6f%s", m_fon_vec[k],
                            k + 1 < m_fon_vec.size() ? ", " : "");
        outfile->Printf(")\n");
    }

    if (reports(5) && catalog_.data) {
        std::vector<int> mo_to_unit(n_act, -1);
        for (int u = 0; u < static_cast<int>(sa_cassette_.geminals_active_gen(0).size()); ++u) {
            int g = sa_cassette_.geminals_active_gen(0)[u];
            for (int orb : sa_cassette_.geminal_orbital_span(g)) mo_to_unit[orb] = u;
        }
        int idx = 0;
        for (int i = 0; i < n_act; ++i) {
            for (int j = i + 1; j < n_act; ++j) {
                double g = 0.0;
                for (int A = 0; A < n_atoms_ipr_; ++A)
                    g += (p_A[j][A] - p_A[i][A]) * a_A[idx][A];
                g *= 4.0 * lam;
                bool intra = (mo_to_unit[i] >= 0 &&
                              mo_to_unit[i] == mo_to_unit[j]);
                outfile->Printf(
                    "    [IPR] iter=%d pair(%d,%d) %s g=%.3e\n",
                    iter, active_mo_indices_[i], active_mo_indices_[j],
                    intra ? "intra" : "cross", g);
                ++idx;
            }
        }
    }

    // Warn only if penalty dominates SA pull (ratio>10) AND |g_IPR| is
    // SCF-relevant (>1e-3 Ha) -- the absolute gate suppresses false alarms
    // near convergence where g_SA -> 0.
    if (ratio > 10.0 && gmax > 1.0e-3) {
        outfile->Printf(
            "  [IPR] WARNING iter=%d: g_IPR=%.3e > 10x g_SA -- "
            "penalty may over-bias SCF.\n",
            iter, gmax);
    }
}

// IPR basin guard: IPR rising across three consecutive iterations, with the IPR past drift_lim,
// means the accelerator is crossing the basin divide.
//   can_ref   = n_act / n_atoms   (IPR of fully delocalized active MOs)
//   loc_ref   = n_act / 2         (IPR of active MOs each localized on 2 atoms)
//   drift_lim = can_ref + 0.6*(midpoint - can_ref), midpoint = (can_ref + loc_ref)/2
bool REKS::ipr_basin_guard_prestep() {
    bool ipr_guard_fires = false;
    if (lambda_ipr_ > 0.0 && n_atoms_ipr_ > 0 && ipr_prevprev_ > 0.0 && !ipr_guard_disabled_) {
        int    n_act_g   = static_cast<int>(active_mo_indices_.size());
        double can_ref   = static_cast<double>(n_act_g) / n_atoms_ipr_;
        double loc_ref   = 0.5 * static_cast<double>(n_act_g);
        double midpoint  = 0.5 * (can_ref + loc_ref);
        double drift_lim = can_ref + 0.6 * (midpoint - can_ref);

        bool rising_3 = (ipr_prevprev_ < ipr_prev_) && (ipr_prev_ < last_ipr_total_);
        bool in_zone  = (last_ipr_total_ > drift_lim);
        ipr_guard_fires = rising_3 && in_zone;
    }

    // Streak fail-safe: ipr_guard_streak_limit_ fires with no net IPR drop => basin unreachable,
    // disable.
    if (ipr_guard_fires) {
        if (ipr_guard_streak_ == 0) ipr_guard_streak_start_ipr_ = last_ipr_total_;
        ipr_guard_streak_++;
        if (ipr_guard_streak_ >= ipr_guard_streak_limit_ &&
            last_ipr_total_ >= ipr_guard_streak_start_ipr_) {
            ipr_guard_disabled_ = true;
            ipr_guard_fires     = false;
            if (reports(4))
                outfile->Printf(
                    "  [IPR-GUARD] iter=%d DISABLED: fired %d iters, IPR %.4f -> %.4f no net "
                    "decrease. Target basin unreachable from this trajectory; letting SCF converge "
                    "on its natural basin.\n",
                    iteration_, ipr_guard_streak_, ipr_guard_streak_start_ipr_, last_ipr_total_);
        }
    } else {
        ipr_guard_streak_           = 0;
        ipr_guard_streak_start_ipr_ = -1.0;
    }

    if (ipr_guard_fires && reports(4))
        outfile->Printf(
            "  [IPR-GUARD] iter=%d trigger: IPR rising %.4f -> %.4f -> %.4f, in transition zone; "
            "flushing DIIS history and using the raw base map\n",
            iteration_, ipr_prevprev_, ipr_prev_, last_ipr_total_);

    ipr_prevprev_ = ipr_prev_;
    ipr_prev_     = last_ipr_total_;
    return ipr_guard_fires;
}

void REKS::print_ipr_final_diagnostic() const {
    if (!reports(2)) return;
    if (lambda_ipr_ == 0.0) return;

    int n_act = static_cast<int>(active_mo_indices_.size());
    double ipr_can_ref = (n_atoms_ipr_ > 0)
                         ? static_cast<double>(n_act) / n_atoms_ipr_
                         : 0.0;
    double ipr_loc_ref = 0.5 * static_cast<double>(n_act);

    outfile->Printf("\n  === REKS IPR Penalty Final ===\n");
    outfile->Printf("  [IPR] final: IPR_total=%.4f  (can_ref=%.3f, "
                    "loc_ref=%.3f)\n",
                    last_ipr_total_, ipr_can_ref, ipr_loc_ref);
    outfile->Printf("  [IPR] final: E_pen=%.6e Ha (lambda=%.3e)\n",
                    lambda_ipr_ * last_ipr_total_, lambda_ipr_);
    const char* verdict =
        (last_ipr_total_ < 0.5 * (ipr_loc_ref + ipr_can_ref))
        ? "CANONICAL" : "LOCALIZED (WARNING)";
    outfile->Printf("  [IPR] final: basin verdict = %s\n", verdict);
}

// [TIME] logging helpers. Sub-stages nest inside top-level stages -- the
// breakdown is NOT a disjoint partition.

namespace {

const char* const kScfStageOrder[] = {
    "form_G",       "build_sa_focks",        "build_sa_focks_MO",
    "compute_sa_energies",
    "compute_weighting_factors",
    "form_F",       "build_generalized_fock",
    "form_C",       "combined_step",         "form_C_read_guess_update",
    "form_D",       "build_base_densities",
    "gvb_fon_step",
    "jk_compute_sa", "jk_compute_sad", "jk_compute_active_eri",
    "xc_compute_sa_rv", "xc_compute_sa_uv", "xc_compute_sad", "xc_hessian_aa",
};

const char* const kPostScfStageOrder[] = {
    "compute_si",        "fon_relax",         "compute_SI_energies",
    "si_selector_packs", "si_build_hamiltonian_overlap",
    "si_diagonalize",
    "property_cache",    "state_properties",  "state_nto",         "state_exciton",
    "state_natural",     "build_diabatic_rdm",
    "jk_compute_active_eri", "xc_compute_si",
    "grad_response_data", "grad_fon_system",   "grad_fon_jacobian",
    "grad_assemble_Y",    "grad_assemble_X_deck", "grad_fock_book",
    "grad_xc_patterns",   "grad_engine",        "grad_residual_fon",
    "grad_solve_targets",
    "grad_residual_nac",  "grad_rhs_jk",        "grad_rhs_xc",
    "grad_cg_jk",         "grad_cg_xc",         "grad_cg_algebra",
    "grad_assemble_X",    "grad_model_nac",
    "grad_xc_gradient",   "grad_jk_slots",      "grad_jk_gradient",
    "grad_assemble",      "grad_nac",
};

const char* const kJkSubstages[] = {
    "jk_compute_sa", "jk_compute_sad", "jk_compute_active_eri", "grad_rhs_jk",
    "grad_cg_jk", "grad_jk_gradient",
};
const char* const kXcSubstages[] = {
    "xc_compute_sa_rv", "xc_compute_sa_uv", "xc_compute_sad", "xc_hessian_aa", "xc_compute_si",
    "grad_xc_patterns", "grad_rhs_xc", "grad_cg_xc", "grad_xc_gradient",
};

double sum_keys(const reks::StageBucket& bucket,
                const char* const* keys, std::size_t n) {
    double s = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        auto it = bucket.find(keys[i]);
        if (it != bucket.end()) s += it->second.wall;
    }
    return s;
}

void print_breakdown(const reks::StageBucket& bucket,
                     const char* const* keys, std::size_t n) {
    for (std::size_t i = 0; i < n; ++i) {
        auto it = bucket.find(keys[i]);
        if (it == bucket.end() || it->second.wall <= 0.0) continue;
        outfile->Printf("  %s=%.3fms", keys[i], it->second.wall * 1000.0);
    }
}

double mib(std::uint64_t bytes) { return static_cast<double>(bytes) / (1024.0 * 1024.0); }

// '*' marks a stage that raised the process high-water mark.
void print_memory_breakdown(const reks::StageBucket& bucket,
                            const char* const* keys, std::size_t n) {
    for (std::size_t i = 0; i < n; ++i) {
        auto it = bucket.find(keys[i]);
        if (it == bucket.end() || it->second.calls == 0) continue;
        const reks::StageStat& st = it->second;
        const double d = mib(st.rss_out) - mib(st.rss_in);
        outfile->Printf("[MEM]   %-30s in=%9.1fMiB  out=%9.1fMiB  d=%+8.1fMiB  peak=%9.1fMiB%s"
                        "  use=%9.1f->%9.1fMiB  calls=%d\n",
                        keys[i], mib(st.rss_in), mib(st.rss_out), d, mib(st.rss_peak),
                        st.set_peak ? "*" : " ", mib(st.use_in), mib(st.use_out), st.calls);
    }
}

}  // anonymous namespace

void REKS::log_iter_timings_(int iter, double iter_total_seconds) const {
    outfile->Printf("[TIME] iter=%d  total=%.3fms", iter, iter_total_seconds * 1000.0);
    print_breakdown(scf_iter_times_,
                    kScfStageOrder,
                    sizeof(kScfStageOrder) / sizeof(kScfStageOrder[0]));
    outfile->Printf("\n");
}

void REKS::log_scf_summary_() const {
    double scf_total = std::chrono::duration<double>(
                           std::chrono::steady_clock::now() - scf_start_time_)
                           .count();
    outfile->Printf("[TIME] SCF SUMMARY  iters=%d  total=%.3fs", n_iters_logged_, scf_total);
    for (auto key : kScfStageOrder) {
        auto it = scf_total_times_.find(key);
        if (it == scf_total_times_.end() || it->second.wall <= 0.0) continue;
        outfile->Printf("  %s=%.3fs", key, it->second.wall);
    }
    outfile->Printf("\n");
    log_jk_xc_summary_("SCF SUMMARY", scf_total_times_, scf_total);
    log_mo_sweep_split(uv_potential_.get(), "SCF SUMMARY");
    outfile->Printf("[MEM] SCF SUMMARY  rss=%.1fMiB  peak=%.1fMiB\n",
                    mib(reks::rss_now()), mib(reks::rss_peak()));
}

void REKS::begin_post_scf_() const {
    if (!reports(4) || scf_summary_printed_) return;
    log_scf_summary_();
    scf_summary_printed_ = true;
    post_scf_times_.clear();
    post_scf_start_time_ = std::chrono::steady_clock::now();
}

reks::StageBucket* REKS::stage_bucket() const {
    return reports(4) ? &post_scf_times_ : nullptr;
}

void REKS::log_post_scf_summary(const char* phase_label) const {
    // total = wall span since post-SCF start; stages below are nested and do not sum to it.
    double total = std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - post_scf_start_time_)
                       .count();
    const std::size_t n_keys = sizeof(kPostScfStageOrder) / sizeof(kPostScfStageOrder[0]);
    outfile->Printf("[TIME] POST-SCF (%s done)  total=%.3fms", phase_label, total * 1000.0);
    print_breakdown(post_scf_times_, kPostScfStageOrder, n_keys);
    outfile->Printf("\n");
    log_jk_xc_summary_(phase_label, post_scf_times_, total);
    outfile->Printf("[MEM] POST-SCF (%s done)  rss=%.1fMiB  peak=%.1fMiB  use=%.1fMiB\n", phase_label,
                    mib(reks::rss_now()), mib(reks::rss_peak()), mib(reks::heap_in_use()));
    print_memory_breakdown(post_scf_times_, kPostScfStageOrder, n_keys);
}

void REKS::log_jk_xc_summary_(const char* phase_label,
                              const reks::StageBucket& bucket,
                              double phase_total_seconds) const {
    const std::size_t n_jk = sizeof(kJkSubstages) / sizeof(kJkSubstages[0]);
    const std::size_t n_xc = sizeof(kXcSubstages) / sizeof(kXcSubstages[0]);
    const double t_jk = sum_keys(bucket, kJkSubstages, n_jk);
    const double t_xc = sum_keys(bucket, kXcSubstages, n_xc);
    const double t_total = (phase_total_seconds > 0.0) ? phase_total_seconds : (t_jk + t_xc);
    const double t_other = std::max(0.0, t_total - t_jk - t_xc);
    auto pct = [t_total](double v) -> double {
        return (t_total > 0.0) ? (100.0 * v / t_total) : 0.0;
    };
    outfile->Printf("[TIME] %s f_jk/f_xc  total=%.3fs  jk=%.3fs (%.1f%%)  xc=%.3fs (%.1f%%)  other=%.3fs (%.1f%%)\n",
                    phase_label, t_total, t_jk, pct(t_jk), t_xc, pct(t_xc), t_other, pct(t_other));
    if (t_jk > 0.0) {
        outfile->Printf("[TIME] %s   jk: ", phase_label);
        for (std::size_t i = 0; i < n_jk; ++i) {
            auto it = bucket.find(kJkSubstages[i]);
            if (it == bucket.end() || it->second.wall <= 0.0) continue;
            outfile->Printf(" %s=%.3fs", kJkSubstages[i], it->second.wall);
        }
        outfile->Printf("\n");
    }
    if (t_xc > 0.0) {
        outfile->Printf("[TIME] %s   xc: ", phase_label);
        for (std::size_t i = 0; i < n_xc; ++i) {
            auto it = bucket.find(kXcSubstages[i]);
            if (it == bucket.end() || it->second.wall <= 0.0) continue;
            outfile->Printf(" %s=%.3fs", kXcSubstages[i], it->second.wall);
        }
        outfile->Printf("\n");
    }
}

std::vector<std::string> REKS::get_iter_accel_labels() const {
    std::vector<std::string> labels;
    if (iteration_ <= 0) return labels;

    if (ctrl_state_.is_active()) {
        if (diis_formulation_ != DIISFormulation::ORBITAL) {
            labels.emplace_back("CFM-GVB-DIIS");
        } else if (orbital_runtime_active_) {
            labels.emplace_back("ORB-GVB-DIIS");
        } else {
            labels.emplace_back("CFM-GVB-DIIS");
        }
    } else if (use_trah_) {
        labels.emplace_back("TRAH");
    } else if (use_plain_) {
        labels.emplace_back("PLAIN");
    }
    return labels;
}

}  // namespace scf
}  // namespace psi
