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
#include "psi4/libreks/reks_arch.h"
#include "psi4/libreks/reks_cpreks.h"
#include "psi4/libreks/reks_grad_arch.h"
#include "psi4/libreks/reks_diis_step.h"
#include "psi4/libreks/reks_gvb_driver.h"
#include "psi4/libreks/reks_heff.h"
#include "psi4/libreks/reks_objectives.h"
#include "psi4/libreks/reks_response.h"
#include "psi4/libreks/reks_ekt.h"
#include "psi4/libreks/reks_simplex.h"
#include "psi4/libreks/reks_si.h"
#include "psi4/libreks/reks_rdm.h"
#include "psi4/libreks/reks_naturals.h"
#include "psi4/libreks/reks_report.h"
#include "psi4/libreks/reks_fon_relax.h"
#include "psi4/libreks/reks_fon_step.h"
#include "psi4/libreks/reks_trah.h"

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
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>

namespace psi {
namespace scf {

using reks::report::reports;
using reks::report::sector_psivar_name;
using reks::report::print_text;
using reks::ScopedStage;
using reks::properties::append_dipole_table;
using reks::properties::append_quadrupole_table;
using reks::properties::atom_fragments;
using reks::properties::atom_labels;
using reks::properties::cassette_title;
using reks::properties::flat_matrix;
using reks::properties::gauge_mismatch;
using reks::properties::kGaugeFlagLegend;
using reks::properties::nuclear_charges;

namespace {

// Polarizer response report lines: path, nearest and near partners, capacitance (with kernel: dimension
// n_b + #near), complement solve summary.
std::string polarizer_report(const reks::si::PolarizerResponse& pr, bool kernel) {
    std::string buf;
    if (pr.complement)
        reks::report::append_printf(buf, "      Path                 Davidson: %d computed roots + complement solve\n",
                                    pr.n_rows);
    else
        reks::report::append_printf(buf, "      Path                 direct: %d retained roots (%d ghost)\n",
                                    pr.n_rows + pr.n_ghost, pr.n_ghost);
    if (pr.nearest >= 0)
        reks::report::append_printf(buf, "      Nearest partner      root %d, E_J - E_P = %.6e Eh\n", pr.nearest, pr.gap);
    if (pr.near.empty()) {
        buf += "      Near partners        none\n";
    } else {
        reks::report::append_printf(buf, "      Near partners        %zu:", pr.near.size());
        for (size_t a = 0; a < pr.near.size(); ++a)
            reks::report::append_printf(buf, " %d (%.3e Eh)", pr.near[a], pr.near_gap[a]);
        buf += "\n";
    }
    if (kernel)
        reks::report::append_printf(buf, "      Capacitance          rcond = %.3e (dimension %d)\n", pr.rcond,
                                    pr.n_b + static_cast<int>(pr.near.size()));
    else
        buf += "      Capacitance          none (no environment kernel)\n";
    if (pr.complement) reks::report::append_printf(buf, "      Complement solve     %s\n", pr.pcg.summary().c_str());
    return buf;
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

// SI-state polarizer macro-iteration: a role-block rotation with max|V - I| above kLabelRotationTol
// relabels the SI configurations; the SCF passes after the first run at kInnerFactor x the thresholds, so
// that their orbital error stays below the outer stop max|rho_P - D_pol| < D_CONVERGENCE; after a
// relabelling the polarizer is chosen by density among the kLabelCandidates roots nearest in energy to the
// last E_P.
constexpr double kLabelRotationTol = 1.0e-10;
constexpr double kInnerFactor = 0.1;
// Outer DIIS of the polarizer: rho_P depends on D_pol through the SI vector of P as well, so an
// extrapolation far outside the stored densities (|c|^2 above kPolarizerCoeffNormMax) can change the
// character of P; the oldest pairs leave the window until |c|^2 <= kPolarizerCoeffNormMax.
constexpr double kPolarizerCoeffNormMax = 10.0;
constexpr int kLabelCandidates = 6;
// Following P on the Davidson path (P's degeneracy cluster: REKS_GRAD_DEGEN_TOL): a computed root with
// |c_old^T S c_J| > sqrt(1/2) holds more than half of the S-norm of c_old, so no root outside the computed
// ones can overlap more; below it the computed root count is extended.
constexpr double kFollowOverlapMin = 0.70710678118654752;

// Main configurations of a State summary row: the kSummaryLeadCount of largest |w_j| with
// |w_j| >= kSummaryLeadFloor %, then every further one of |w_j| > kSummaryLeadMin %.
constexpr int kSummaryLeadCount = 3;
constexpr double kSummaryLeadFloor = 1.0;
constexpr double kSummaryLeadMin = 20.0;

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
// |S_ab| / sqrt(S_aa S_bb) >= kTwinOverlapMin, S = the SI overlap matrix of `sir`.
std::vector<std::pair<int, int>> twin_configurations(const reks::studio::Cassette& cassette,
                                                     const reks::SIResult& sir) {
    std::vector<std::pair<int, int>> twins;
    const reks::BlockedMatrix& S = sir.overlap;
    for (int c = 0; c < S.n_blocks(); ++c) {
        const std::vector<int>& idx = S.blocks[c];
        const int b = S.dim(c);
        for (int r = 0; r < b; ++r)
            for (int s = r + 1; s < b; ++s)
                if (std::abs(reks::normalized_overlap(sir, idx[r], idx[s])) >= kTwinOverlapMin)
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
    std::string buf = "\n  ==> State summary [SUMMARY] <==\n\n" +
                      summary_table({"State", "E [Eh]", de_head, dk_head, "lambda [nm]",
                                     "f_len" + f_pad, lead_head},
                                    {true, false, false, false, false, false, true}, cells);
    reks::report::append_legend(
        buf, "Printed states of the first cassette of each spin multiplicity, ordered by energy.\n"
             "lambda, f_len: - for a spin multiplicity other than " + ref_label + "'s (no spin-orbit coupling).\n"
             "Main configurations: the three largest |w_j| >= 1 %, then every further |w_j| > 20 %." +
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

// True when the per-cassette target option holds an entry that orders targets: a non-empty list or a
// string entry (SI_REKS_NAC "ALL").
bool orders_targets(Options& opts, const char* option) {
    Data& lists = opts[option];
    for (size_t e = 0; e < lists.size(); ++e)
        if (!lists[e].is_array() || lists[e].size() > 0) return true;
    return false;
}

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

// Roots named by one inner list of the state-list option `option` (SI_REKS_PROPERTY_FOR,
// SI_REKS_ENV_STATE) for a cassette of spin 2S.
// Entries are root indices or strings of comma-separated items, each a root or an
// inclusive range a..b; a root is a 0-based index or a state label
// (report::state_label: S{k}, or X{k+1} for 2S > 0) whose letter must be the cassette's.
std::vector<int> parse_state_list(Data& list, int spin2, int cassette, const std::string& option) {
    const std::string where = option + " (cassette " + std::to_string(cassette) + ")";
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
        const int first = reks::report::state_first_index(spin2);
        if (k < first)
            reks::report::input_error(where + ": " + reks::report::spin_name(spin2) +
                                      " states count from " + letter + std::to_string(first) + ".");
        return k - first;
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

// Phases of the microstate MO sweeps (MicrostateXC::compute_mo) run since the last
// reset, then the counter starts over for the next phase's sweeps.
void log_mo_sweep_split(reks::xc::MicrostateXC* xc, const char* label) {
    if (!xc) return;
    const reks::xc::MicrostateXC::MoSweepSplit& s = xc->mo_sweep_split();
    if (s.calls == 0) return;
    outfile->Printf("[TIME] %s microstate sweeps (%d calls, thread-summed s): prologue=%.2f xc_x=%.2f "
                    "xc_d1=%.2f tap=%.2f flush=%.2f (scatter %.2f) meta=%.2f e1=%.2f | proj wall=%.2f\n",
                    label, s.calls, s.prologue, s.xc_x, s.xc_d1, s.tap, s.flush, s.scatter, s.meta, s.e1,
                    s.proj);
    xc->reset_mo_sweep_split();
    const reks::xc::MicrostateXC::ResponseSplit& r = xc->response_split();
    if (r.calls == 0) return;
    outfile->Printf("[TIME] %s kernel response sweeps (%d calls, thread-summed s): prologue=%.2f strings=%.2f "
                    "xc_eval=%.2f xc_copy=%.2f pieces=%.2f kernel=%.2f project=%.2f\n",
                    label, r.calls, r.prologue, r.strings, r.xc_eval, r.xc_copy, r.pieces, r.kernel, r.project);
    xc->reset_response_split();
}

// Orbital energies closer than this (Eh) are degenerate.
constexpr double kDegenerateTol = 1e-4;
// Smallest exchange gain (Eh) a Jacobi rotation of align_degenerate_partners applies.
constexpr double kExchangeGainTol = 1e-10;

// X[:, cols] <- X[:, cols] Q over nrow rows; Q is k x k row-major, k = cols.size().
void rotate_column_subset(double** X, int nrow, const std::vector<int>& cols, const double* Q) {
    const int k = static_cast<int>(cols.size());
    std::vector<double> row(k);
    for (int i = 0; i < nrow; ++i) {
        for (int b = 0; b < k; ++b) {
            double s = 0.0;
            for (int a = 0; a < k; ++a) s += X[i][cols[a]] * Q[a * k + b];
            row[b] = s;
        }
        for (int b = 0; b < k; ++b) X[i][cols[b]] = row[b];
    }
}

// Index sets of v linked by sorted consecutive gaps <= tol with span <= tol; size >= 2, ascending indices.
std::vector<std::vector<int>> equal_clusters(const std::vector<double>& v, double tol) {
    std::vector<int> order(v.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) { return v[a] < v[b]; });
    std::vector<std::vector<int>> out;
    size_t i = 0;
    while (i < order.size()) {
        size_t j = i + 1;
        while (j < order.size() && v[order[j]] - v[order[j - 1]] <= tol) ++j;
        if (j - i >= 2 && v[order[j - 1]] - v[order[i]] <= tol) {
            std::vector<int> c(order.begin() + i, order.begin() + j);
            std::sort(c.begin(), c.end());
            out.push_back(std::move(c));
        }
        i = j;
    }
    return out;
}

// Bv[:, J] <- Bv[:, J] Q, Q = VT^T U^T from W = Bv[R, J] = U S VT, so that Bv[R, J] Q = U S U^T;
// R = the k rows of largest norm over the columns J; skipped when sigma_min(W)^2 < 1/2.
void align_eigenspace(double** Bvp, int m, const std::vector<int>& J) {
    const int k = static_cast<int>(J.size());
    std::vector<double> norm(m, 0.0);
    for (int i = 0; i < m; ++i)
        for (int c : J) norm[i] += Bvp[i][c] * Bvp[i][c];
    std::vector<int> R(m);
    std::iota(R.begin(), R.end(), 0);
    std::partial_sort(R.begin(), R.begin() + k, R.end(), [&](int a, int b) { return norm[a] > norm[b]; });
    R.resize(k);
    std::sort(R.begin(), R.end());
    auto W = std::make_shared<Matrix>("eigenspace overlap", k, k);
    double** Wp = W->pointer(0);
    for (int a = 0; a < k; ++a)
        for (int b = 0; b < k; ++b) Wp[a][b] = Bvp[R[a]][J[b]];
    auto [U, S, VT] = W->svd_temps();
    W->svd(U, S, VT);
    const double s_min = S->get(k - 1);
    if (s_min * s_min < 0.5) return;
    auto Q = std::make_shared<Matrix>("eigenspace polar", k, k);
    Q->gemm(true, true, 1.0, VT, U, 0.0);
    rotate_column_subset(Bvp, m, J, Q->pointer(0)[0]);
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
    ms_xc_.reset();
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
        if (functional_->needs_laplacian())
            reks::report::input_error(
                "Laplacian-dependent meta-GGA (" + functional_->name() + ") is not supported by "
                "psi4: the density Laplacian is not computed; choose a functional without it.", false);
        rv_potential_ = std::make_shared<psi::RV>(functional_, basisset_, options_);
        rv_potential_->initialize();
        // The microstate XC sweeps the RV grid with the RV point workers (and their
        // collocation cache) at the spin-polarized functional.
        ms_xc_ = std::make_unique<reks::xc::MicrostateXC>(rv_potential_, options_);

        if (reports(4)) {
            outfile->Printf("\n  REKS: Initialized RV potential for closed-shell XC on Da_\n");
            outfile->Printf("  REKS: Initialized microstate XC for spin-polarized %s on the RV grid\n",
                            functional_->name().c_str());
        }
    }
}

// REKS keeps no previous density: it has no damping step, the only reader of one.
void REKS::save_density_and_energy() {}

double REKS::compute_initial_E() { return nuclearrep_ + Da_->vector_dot(h_eff()); }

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

void REKS::guess() {
    // The environment list is complete here and no frame has been evaluated.
    check_environment();

    std::string guess_type = options_.get_str("GUESS");

    // Degenerate-partner alignment in the first full form_G; a REKS source (READ FON guess) is kept as is.
    if (guess_type != "READ" || !guess_Ca_) {
        partner_align_ = PartnerAlign::Cold;
        HF::guess();
        return;
    }
    partner_align_ = has_read_fon_guess() ? PartnerAlign::Off : PartnerAlign::Read;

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
    // the SCF box [margin, 2 - margin]; a column-count mismatch clears that generation's guess.
    if (catalog_.loaded()) {
        const double fon_bnd_margin = fon_bound_margin_;
        // One report entry "m1: m1_a = 1.970714, m1_b = 1.390406" per restored FON set (generation and
        // pairing scheme): the occupation of each free active orbital, labelled as in the post-iteration
        // FON table (a hole geminal reports occupations 2 - h under its n/m label).
        std::vector<std::string> restored;
        auto restore_fon_layer = [&](int s, int gen, SharedMatrix& src) {
            if (!src) return;
            // Columns in the exported order of the SA FON cells.
            const reks::studio::FonFamilies& fam = sa_cassette_.fon_families(s);
            const std::vector<int> act = fam.column_order(gen, sa_cassette_.geminals_active(s, gen));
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
            std::string entry_label;
            int fv = 0;
            for (int k = 0; k < n; ++k) {
                const int c = act[k];
                const int g = fam.slot(gen, c);
                const int w = sa_cassette_.geminal_width(g);
                const std::string label =
                    reks::studio::fon_channel_name(gen, s, sa_cassette_.geminal_templates()[g].scheme);
                if (narrate && label != entry_label) {
                    restored.push_back(label + ":");
                    entry_label = label;
                    fv = 0;
                }
                double sum = 0.0;
                for (int r = 0; r < w - 1; ++r) {
                    const double f_raw = (r < rows) ? Gp[r][k] : 0.0;
                    double f = f_raw;
                    if (f > 2.0 - fon_bnd_margin) f = 2.0 - fon_bnd_margin;
                    if (f < 0.0 + fon_bnd_margin) f = 0.0 + fon_bnd_margin;
                    // A FON saved at the boundary reloads equal to it; report only real moves.
                    const bool clamped = (f != f_raw);
                    reel_.fon_state[s].layers[gen][c].n[r] = f;
                    sum += f;
                    if (narrate) {
                        reks::report::append_printf(
                            restored.back(), "%s %s_%s = %.6f", fv ? "," : "", label.c_str(),
                            reks::report::orbital_label(sa_cassette_.geminal_orbital(g, r)).c_str(),
                            sa_cassette_.occupation(g, f));
                        if (clamped)
                            reks::report::append_printf(restored.back(), " (clamped from %.6f)",
                                                        sa_cassette_.occupation(g, f_raw));
                    }
                    ++fv;
                }
                reel_.fon_state[s].layers[gen][c].n[w - 1] = 2.0 - sum;

                // The clamps above bound each free occupation but not their sum, so a
                // restored guess can leave the dependent n[w-1] < 0. Project onto the
                // 2-electron simplex {n_i >= margin, sum = 2}. Width 2 is feasible by
                // construction (n[1] = 2 - n[0] with n[0] clamped).
                if (w > 2) {
                    auto& cell = reel_.fon_state[s].layers[gen][c];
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

    if (S_ && reports(2)) {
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
        if (max_diag_err > ORTHO_TOL || max_offdiag > ORTHO_TOL) {
            outfile->Printf("  REKS READ: WARNING -- Ca is NOT orthonormal in the current "
                            "AO metric after re-orthonormalization:\n");
            outfile->Printf("    max|diag(C^T S C) - 1| = %.3e\n", max_diag_err);
            outfile->Printf("    max|offdiag(C^T S C)|  = %.3e\n", max_offdiag);
            outfile->Printf("    complete_orbital_basis failed to repair the guess metric; "
                            "the SCF cannot recover it.\n");
        }
    }

    format_guess();
    form_D();
}

void REKS::form_V() {
    if (!rv_potential_) return;

    rv_potential_->set_D({Da_});
    rv_potential_->compute_V({Va_});  // Vb_ aliases Va_
}

void REKS::finalize() {
    begin_post_scf_();
    if (reports(4)) print_memory_footprint("converged SCF");

    // Base densities on the Fock-snapshot orbitals reel_.Ca_fock_transform, the orbital set
    // of the state of record (E_L, Focks, lagrangians, FONs) read by every post-SCF consumer.
    if (catalog_.loaded() && reel_.Ca_fock_transform &&
        !call_sheet_.sa_referenced_bitmask.empty()) {
        reks::scf::build_base_densities(
            sa_cassette_, call_sheet_.sa_referenced_bitmask, reel_, Ncore_,
            active_mo_indices_, reel_.Ca_fock_transform, h_eff());
    }

    // Print the converged E[SA-REKS] energy decomposition (per-config + extra-microstate terms).
    if (catalog_.loaded() && !sa_cassette_.K_indices.empty()) {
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
            energies_["REKS SA"]);
    }

    const double pr_min = active_pr_min();
    if (pr_min >= 0.0 && reports(4))
        outfile->Printf("  [PR] final: PR_min=%.6f over %d active MOs (Loewdin populations)\n",
                        pr_min, static_cast<int>(active_mo_indices_.size()));

    if (gvb_) report_convergence_quality();

    // Lagrangian of pair (from, to): lambda = sum_L C_L sum_s n^s_L[from] F^s_L[from, to]
    // = F_gen[a_from, a_to] at the state of record.
    reel_.lagrangians.clear();
    if (catalog_.loaded()) {
        SharedMatrix F_gen = build_generalized_fock();
        for (const auto& pr : sa_cassette_.lagrangian_pairs())
            reel_.lagrangians.push_back(
                F_gen->get(active_mo_indices_[pr.orb_from], active_mo_indices_[pr.orb_to]));
    }
    reel_.post_scf_frozen = true;

    // Persists each active FON generation + active-space metadata, and the sector
    // count as "REKS N SECTORS": sector 0 keeps unqualified names (byte-stable
    // single-sector output), s > 0 prefixes "SECTOR s ".
    if (catalog_.loaded()) {
        set_scalar_variable("REKS N SECTORS", static_cast<double>(sa_cassette_.n_sectors()));
        for (int s = 0; s < sa_cassette_.n_sectors(); ++s) {
            const reks::studio::FonFamilies& fam = sa_cassette_.fon_families(s);
            for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen) {
                const std::vector<int> act = fam.column_order(gen, sa_cassette_.geminals_active(s, gen));
                const int n = static_cast<int>(act.size());
                if (n == 0) continue;
                const std::string base =
                    sector_psivar_name(s, reks::studio::fon_array_name(gen));
                const std::string sign_name =
                    sector_psivar_name(s, reks::studio::root_sign_array_name(gen));
                // One column per SA FON cell, ascending slot then family root. Rows sized to
                // the widest geminal: the width-1 free occupations n[0..w-2] per cell
                // (dependent n[w-1] = 2 - sum), meta [scheme, orb_0..orb_{w-1}, family root];
                // unused cells pad -1. Root signs s[0..w-1] per cell; unused cells pad 0.
                int max_free = 1, max_orb = 2;
                for (int k = 0; k < n; ++k) {
                    const int w = fam.width(gen, act[k]);
                    max_free = std::max(max_free, w - 1);
                    max_orb  = std::max(max_orb, w);
                }
                auto fon_mat  = std::make_shared<Matrix>(base, max_free, n);
                auto fon_meta = std::make_shared<Matrix>(base + " META", 2 + max_orb, n);
                auto sign_mat = std::make_shared<Matrix>(sign_name, max_orb, n);
                reks::report::fill_fon_columns(sa_cassette_, fam, reel_.fon_state[s].layers[gen], gen, act, *fon_mat,
                                               *fon_meta, *sign_mat);
                set_array_variable(base, fon_mat);
                set_array_variable(base + " META", fon_meta);
                set_array_variable(sign_name, sign_mat);
            }
        }
        set_scalar_variable("REKS N ACTIVE ELECTRONS",
                            static_cast<double>(sa_cassette_.n_electrons()));
        set_scalar_variable("REKS N ACTIVE ORBITALS",
                            static_cast<double>(sa_cassette_.n_active_orbitals()));
        set_scalar_variable("REKS G",
                            static_cast<double>(sa_cassette_.n_orbitals_per_geminal()));
        // W_PPS: SA weight of the PPS of the SCF scheme; absent when the SA pool holds none.
        const int k_pps = sa_pps_config(sa_cassette_.scf_scheme());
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

    publish_env_state();

    if (!si_cassettes_.empty()) {
        {
            // Entry i = canonical cassette index K (ascending 2S; "SSR ... K=i").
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
        namespace rp = reks::properties;
        const an::Request& tasks = si_analysis_;
        const bool any_props = std::any_of(si_results_.begin(), si_results_.end(),
                                           [](const reks::SIResult& r) { return r.n_prop > 0; });
        const bool have_props =
            reks::studio::has_diabatic_rdm(catalog_) && tasks.any() && any_props;

        const reks::report::ReportFrame frame = report_frame();
        std::vector<int> si_spin2(si_cassettes_.size());
        for (size_t i = 0; i < si_cassettes_.size(); ++i)
            si_spin2[i] = cassette_spin2(si_cassettes_[i]);
        std::function<void(const char*)> stage_log;
        if (reports(4)) stage_log = [this](const char* phase) { log_post_scf_summary(phase); };
        const rp::PropertyContext pctx{
            frame, si_cassettes_, si_spin2, si_analysis_, molecule_, basisset_, ao2atom_,
            atom_to_ao_, options_.get_double("SI_REKS_ANALYSIS_CHANGE_MIN"),
            reports(4) ? &post_scf_times_ : nullptr, stage_log, &printed_analysis_};

        // Cassette-independent property integrals and views of the frozen orbitals the
        // requested blocks read: the active columns C_act for every block, the metric
        // views (S, S^1/2) for population operators and bond indices.
        rp::PropertyIntegralCache prop_ints;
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
            prop_ints = rp::build_property_integral_cache(pctx, bond_views);
            if (tasks.needs(an::kExciton) || tasks.needs(an::kFragmentCouplings))
                atom_fragment = atom_fragments(*molecule_, fragment_skip);
            timer_off("REKS: property_mo_cache");
        }

        bool mo_consistency_printed = false;
        const reks::report::EnergyReference e_ref = si_energy_reference();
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

            // Spin density of a 2S > 0 cassette at M_S = S, Q^(IJ) = S sum_{K,L} c_I^K c_J^L Qt^(KL),
            // in rho_adiab's layout; empty for 2S = 0.
            std::vector<double> q_adiab;
            const int spin2 = cassette_spin2(cassette);
            if (have_props && sir.n_prop > 0 && spin2 > 0 &&
                (tasks.needs(an::kMullikenSpins) || tasks.needs(an::kLowdinSpins) ||
                 tasks.needs_bonds() || tasks.needs(an::kDensities))) {
                ScopedTimer _st_q("REKS: build_spin_density");
                q_adiab = reks::rdm::adiabatic(
                    reks::rdm::diabatic(reel_, cassette, reks::rdm::Channel::Spin), cassette, sir,
                    sir.n_prop);
                C_DSCAL(q_adiab.size(), 0.5 * spin2, q_adiab.data(), 1);
            }

            const auto& sa_micro = sa_cassette_.microstates();
            const bool print_tables =
                !sa_micro.empty() &&
                std::abs(reel_.E_L[sa_micro.front()]) >= reks::constants::ENERGY_THRESHOLD &&
                reports(2);

            const rp::SIProperties props =
                rp::compute_state_properties(pctx, sir, rho_adiab, q_adiab, prop_ints, bond_views);
            si_velocity_moments_[i] = VelocityMoments{sir.n_prop, props.vel_dipole};
            rp::StateNTO nto;
            if (tasks.needs(an::kNto)) nto = rp::compute_state_nto(pctx, sir, rho_adiab);
            // Exciton descriptors: their own block, or the Omega column of a printed NTO table.
            std::vector<reks::pop::ExcitonDescriptors> exc;
            if (tasks.wants(an::kExciton) ||
                (tasks.wants(an::kNto) && print_tables && sir.n_print >= 2))
                exc = rp::compute_state_exciton(pctx, sir, rho_adiab, prop_ints, atom_fragment);
            std::vector<reks::pop::FragmentCouplings> cpl;
            if (tasks.needs(an::kFragmentCouplings))
                cpl = reks::pop::fragment_couplings(
                    props.charges_L, props.charges_M, props.tr_charges_L, props.tr_charges_M,
                    rho_adiab, prop_ints.gL, sir.energies, sir.n_prop,
                    sa_cassette_.n_active_orbitals(), atom_fragment,
                    atom_fragment.empty() ? 1 : molecule_->nfragments(), cassette_spin2(cassette),
                    props.spins_L, props.tr_spins_L);
            reks::StateNaturalOrbitals nos;
            if (tasks.needs(an::kNoOccupations))
                nos = rp::compute_state_natural(pctx, cassette, sir, rho_adiab);
            reks::naturals::RadicalIndices rad;
            if (tasks.needs(an::kRadical))
                rad = reks::naturals::radical_indices(nos, sa_cassette_.n_electrons(), prop_ints.gL);

            if (print_tables) {
                if (reports(5) && !mo_consistency_printed) {
                    reks::report::print_mo_consistency(frame);
                    mo_consistency_printed = true;
                }
                if (reports(5)) reks::report::print_f_reks_mo_debug(frame);

                const int n_print = sir.n_print;
                rp::print_si_block_header(pctx, cassette, si_cassette_pos);
                if (reports(4)) {
                    reks::report::print_microstate_energies(
                        sa_cassette_, cassette.microstates_active, reel_.E_L);
                    reks::report::print_fon_table(frame, cassette);
                    reks::report::print_lagrangian_eri_table(
                        sa_cassette_, reel_.lagrangians, active_eri_pool_);
                    reks::report::print_si_hamiltonian_overlap(frame, cassette, sir);
                }
                reks::report::print_si_hamiltonian(sir, cassette, si_cassette_pos, e_ref.n_cassettes);
                reks::report::print_si_eigenproblem(sir, heff_of(i));
                const std::vector<double> wts = reks::si::state_weights(sir);
                reks::report::print_adiabatic_states(sir, wts, cassette, si_cassette_pos,
                                                     cassette_spin2(cassette), e_ref);
                if (sir.n_vec > 0) mark_printed(rp::kPrintedChirgwinCoulson);
                if (tasks.wants(an::kNoOccupations))
                    rp::print_state_natural(pctx, nos, si_cassette_pos, cassette, sir, rho_diab,
                                            n_print);
                rp::print_state_transitions(pctx, props, cassette, sir, n_print);
                if (tasks.wants(an::kRadical)) rp::print_state_radical(pctx, rad, cassette, n_print);
                rp::print_state_populations(pctx, props, cassette, sir.n_prop, n_print);
                if (tasks.wants(an::kNto)) rp::print_state_nto(pctx, nto, exc, cassette, n_print);
                if (tasks.wants(an::kExciton))
                    rp::print_state_exciton(pctx, exc, sir.n_prop, cassette, n_print, atom_fragment,
                                            fragment_skip);
                if (tasks.wants(an::kFragmentCouplings))
                    rp::print_fragment_couplings(pctx, cpl, cassette, n_print);

                // State-summary rows: the Adiabatic states rows of this cassette.
                const int spin2 = cassette_spin2(cassette);
                const int n_cfg = sir.n_states;
                const bool absorption = tasks.wants(an::kTransitionDipole) && !props.osc_str.empty();
                // f_len carries the "*" of the velocity table when that table is printed.
                const bool gauge = absorption && (tasks.wants(an::kETdmVel) || tasks.wants(an::kMTdm)) &&
                                   !props.vel_dipole.empty() && !props.osc_vel.empty();
                summary_twins[i] = twin_configurations(cassette, sir);
                // First cassette of its spin: the plain root label.
                const bool alt = reks::report::state_label(spin2, 0, si_cassette_pos) !=
                                 reks::report::state_label(spin2, 0);
                const bool from_ref = si_cassette_pos == e_ref.K;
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
                                row.gauge_flag = gauge_mismatch(props.osc_str[idx], props.osc_vel[idx]);
                                row.f_len += row.gauge_flag ? " *" : "  ";
                            }
                        }
                    }
                    const double* wk = wts.data() + static_cast<size_t>(k) * n_cfg;
                    row.weights.reserve(n_cfg);
                    for (int j = 0; j < n_cfg; ++j)
                        row.weights.emplace_back(cassette.K_indices[j], std::max(wk[j], 0.0));
                    for (int j : reks::report::leading_configurations(wk, n_cfg, kSummaryLeadCount,
                                                                      kSummaryLeadFloor / 100.0,
                                                                      kSummaryLeadMin / 100.0)) {
                        const int K_cfg = cassette.K_indices[j];
                        std::string exc = reks::report::config_excitation(cassette, K_cfg, active_mo_indices_);
                        if (exc.empty()) exc = combination_excitation(cassette, K_cfg, spin2, active_mo_indices_);
                        reks::report::append_printf(row.lead, "%s%s(%.1f)", row.lead.empty() ? "" : "; ",
                                                    reks::report::si_config_name(cassette, K_cfg).c_str(),
                                                    100.0 * wk[j]);
                        if (!exc.empty()) row.lead += " " + with_active_letters(exc, active_mo_indices_);
                    }
                    state_summary.push_back(std::move(row));
                }
            }

            const int s = cassette.sector();
            const bool alias = i == 0;
            rp::register_si_wfn_variables(*this, pctx, si_cassette_pos, s, sir, heff_of(i), props, alias,
                                          rho_diab);
            if (tasks.wants(an::kDensities))
                rp::register_density_wfn_variables(*this, si_cassette_pos, s, rho_adiab, q_adiab,
                                                   sir.n_prop, sir.n_store,
                                                   sa_cassette_.n_active_orbitals(), alias);
            if (tasks.wants(an::kNto))
                rp::register_nto_wfn_variables(*this, si_cassette_pos, s, nto, sir.n_store,
                                               bond_views.C_act, alias);
            if (tasks.wants(an::kExciton))
                rp::register_exciton_wfn_variables(*this, si_cassette_pos, s, exc, sir.n_prop,
                                                   sir.n_store, bond_views.C_act, alias);
            if (tasks.wants(an::kFragmentCouplings))
                rp::register_coupling_wfn_variables(*this, si_cassette_pos, s, cpl, sir.n_store);
            if (tasks.wants(an::kNoOccupations))
                rp::register_natural_wfn_variables(*this, si_cassette_pos, s, nos, sir.n_store,
                                                   bond_views.C_act, alias);
            if (tasks.wants(an::kRadical))
                rp::register_radical_wfn_variables(*this, si_cassette_pos, s, rad, sir.n_store,
                                                   alias);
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

        // Per 2S: the cassette with the lowest root E_0, and its
        //   E_config = min_K H_KK / S_KK  over configurations with S_KK > overlap_sigma.
        std::map<int, reks::report::SpinManifoldLow> low_of;
        for (size_t i = 0; i < si_cassettes_.size(); ++i) {
            const reks::SIResult& sir = si_results_[i];
            if (sir.n_physical < 1) continue;
            const int spin2 = cassette_spin2(si_cassettes_[i]);
            const auto it = low_of.find(spin2);
            if (it == low_of.end() || sir.energies[0] < it->second.E) {
                const size_t n = static_cast<size_t>(sir.n_states);
                double e_cfg = std::numeric_limits<double>::infinity();
                for (size_t j = 0; j < n; ++j) {
                    const double s_jj = sir.overlap.at(static_cast<int>(j), static_cast<int>(j));
                    if (s_jj > sir.overlap_sigma)
                        e_cfg = std::min(e_cfg, sir.hamiltonian.diag[j] / s_jj);
                }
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
    if (gvb_) gvb_->release();
    stage_Ca_.reset();
    stage_eps_.reset();
    stage_fons_.clear();
    staged_ = false;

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
    } else {
        // Above kSIMatrixMaxActive active orbitals the SI pair slots are released.
        for (size_t k = 0; k < si_results_.size(); ++k)
            if (si_cassettes_[k].n_active_orbitals() > reks::kSIMatrixMaxActive)
                si_results_[k].hamiltonian.release_pairs();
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
    if (catalog_.loaded() && !sa_cassette_.microstates().empty()) form_sa_densities();

    // SCF workspace and engines are released; state the gradient phase and
    // the driver still need stays untouched.
    reks::studio::release_workspace(reel_);
    active_eri_pool_ = reks::ActiveEriTiles();
    C_occ_cache_.reset();
    F_gen_.reset();
    F_gen_workspace_.reset();
    // If the SI gradient sweep follows, ms_xc_ only drops its sweep scratch: the
    // grid, point workers and f_xc memo stay for the gradient's own XC sweep and
    // release right after it. Otherwise it releases now.
    if (si_gradient_follows && ms_xc_) {
        ms_xc_->release_sweep_scratch();
    } else {
        release_microstate_xc();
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
    for (int L : sa_cassette_.microstates()) sumC += reel_.C_L[L];
    std::vector<double> wJ = reks::scf::active_occupations(sa_cassette_, reel_.C_L);
    for (double& w : wJ) w *= 2.0;
    std::vector<double> wJ2(n_active);
    for (int i = 0; i < n_active; ++i) wJ2[i] = 2.0 * wJ[i];

    // F_acc_AO = Sum_L C_L (Fa_AO_L + Fb_AO_L). Coulomb weight 2*wJ (spin-shared,
    // doubled by the both-spin add), exchange weight wJ; core weights 4*sumC : 2*sumC.
    SharedMatrix F_acc_AO = reel_.F_acc_AO;
    F_acc_AO->copy(h_eff());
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

std::vector<int> REKS::active_role_keys(std::vector<int>* unit) const {
    const int n_act = static_cast<int>(active_mo_indices_.size());
    std::vector<int> key(n_act, -1);
    if (unit) unit->assign(n_act, -1);
    if (!catalog_.loaded()) return key;
    const auto& gems = sa_cassette_.scf_pairs();
    const auto& layer = sa_fons().layers[0];
    // key = (w * kPatternStride + pattern) * kRankStride + rank; pattern < 2^(kMaxGemOrb - 1).
    constexpr int kRankStride = 64;
    constexpr int kPatternStride = 1 << (reks::studio::kMaxGemOrb - 1);
    for (int u = 0; u < static_cast<int>(gems.size()); ++u) {
        const auto span = sa_cassette_.geminal_orbital_span(gems[u]);
        const int w = static_cast<int>(span.size());
        const auto& n = layer[gems[u]].n;
        const auto& s = layer[gems[u]].s;
        // rank[i] = number of orbitals of the geminal with a larger occupation (ties: lower i).
        std::vector<int> rank(w, 0), by_rank(w);
        for (int i = 0; i < w; ++i) {
            for (int j = 0; j < w; ++j)
                if (n[j] > n[i] || (n[j] == n[i] && j < i)) ++rank[i];
            by_rank[rank[i]] = i;
        }
        // Canonical pattern id: the signs in rank order times the sign of the rank-0 slot, bit r - 1
        // set for a - at rank r >= 1.
        int pattern = 0;
        for (int r = 1; r < w; ++r)
            if (s[by_rank[r]] * s[by_rank[0]] < 0.0) pattern |= 1 << (r - 1);
        for (int i = 0; i < w; ++i) {
            key[span[i]] = (w * kPatternStride + pattern) * kRankStride + rank[i];
            if (unit) (*unit)[span[i]] = u;
        }
    }
    return key;
}

std::vector<char> REKS::same_role_aa_frozen() const {
    const int n_act = static_cast<int>(active_mo_indices_.size());
    std::vector<char> frozen(static_cast<size_t>(n_act) * (n_act - 1) / 2, 0);
    if (frozen.empty() || !catalog_.loaded() || sa_cassette_.scf_pairs().size() < 2) return frozen;
    std::vector<int> unit;
    const auto key = active_role_keys(&unit);
    int r = 0;
    for (int i = 0; i < n_act; ++i)
        for (int j = i + 1; j < n_act; ++j, ++r)
            if (key[i] >= 0 && key[i] == key[j] && unit[i] != unit[j]) frozen[r] = 1;
    return frozen;
}

SharedMatrix REKS::build_active_fock(const std::vector<double>& occ) const {
    const int n_act = static_cast<int>(active_mo_indices_.size());
    if (n_act == 0 || static_cast<int>(reel_.J_act.size()) != n_act) return nullptr;

    // Active slot k carries occ[k] electrons, split evenly over the two spins.
    std::vector<double> w_a(n_act);
    for (int k = 0; k < n_act; ++k) w_a[k] = 0.5 * occ[k];
    const auto pol = reks::scf::fock_exchange_policy(reel_, *functional_, *jk_);

    auto F = std::make_shared<Matrix>("F active AO", nsopi_, nsopi_);
    F->copy(h_eff());
    reks::scf::add_coulomb_pattern(F, reel_, Ncore_, n_act, 2.0, occ.data());
    reks::scf::add_exchange_pattern(F, reel_, Ncore_, n_act, pol, 1.0, w_a.data());
    return F;
}

SharedMatrix REKS::same_role_canonicalizer(std::vector<double>* eigs, double* offdiag_norm) const {
    if (eigs) eigs->clear();
    if (offdiag_norm) *offdiag_norm = 0.0;
    const int n_act = static_cast<int>(active_mo_indices_.size());
    if (n_act < 2 || !catalog_.loaded() || sa_cassette_.scf_pairs().size() < 2) return nullptr;
    // Uniform active occupation q = N_act / n_act.
    const double q = static_cast<double>(nelectron_ - 2 * Ncore_) / static_cast<double>(n_act);
    auto F_avg = build_active_fock(std::vector<double>(n_act, q));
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
        // Degenerate eigenspace: basis of maximal overlap with the current orbitals carrying it.
        {
            std::vector<double> ev(m);
            for (int c = 0; c < m; ++c) ev[c] = Be->get(c);
            for (const auto& J : equal_clusters(ev, kDegenerateTol)) align_eigenspace(Bvp, m, J);
        }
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
    // A rotation inside a role block redefines the SI configurations on those orbitals.
    if (dev_max > kLabelRotationTol) env_loop_.labels_changed = true;

    reks::rotate_active_columns(*Ca_, Ncore_, n_act, *V, reel_.trah_Ca_act_rot);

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

void REKS::align_degenerate_partners() {
    const int n_act = static_cast<int>(active_mo_indices_.size());
    if (n_act < 2 || !catalog_.loaded()) return;
    const int nso = Ca_->rowspi()[0];
    const int nmo = Ca_->colspi()[0];
    const int nocc = nelectron_ / 2;
    const int n_vir = nmo - nocc;
    if (n_vir < 2) return;

    // partners[x]: the members y != x on the doubly occupied side (MO < nocc) of the SCF pair
    // (Cassette::scf_pairs) holding active slot x. excluded[j]: MO j is a doublet orbital of a pairing scheme of the
    // SA pool.
    std::vector<std::vector<int>> partners(n_act);
    std::vector<char> excluded(nmo, 0);
    for (int g : sa_cassette_.geminals_active_gen(0))
        for (int o : sa_cassette_.doublet_orbitals(sa_cassette_.geminal_templates()[g].scheme))
            excluded[Ncore_ + o] = 1;
    for (int g : sa_cassette_.scf_pairs()) {
        const auto span = sa_cassette_.geminal_orbital_span(g);
        for (int x : span)
            for (int y : span)
                if (y != x && Ncore_ + y < nocc) partners[x].push_back(y);
    }

    // F_g: KS Fock of the guess determinant, MOs [0, nocc) doubly occupied (alpha density D = C_occ C_occ^T).
    std::vector<double> occ(n_act, 0.0);
    for (int k = 0; k < n_act; ++k)
        if (active_mo_indices_[k] < nocc) occ[k] = 2.0;
    auto F_g = build_active_fock(occ);
    if (!F_g) return;
    double** Cp = Ca_->pointer(0);
    if (functional_->needs_xc() && rv_potential_) {
        auto D = std::make_shared<Matrix>("D guess", nsopi_, nsopi_);
        C_DGEMM('N', 'T', nso, nso, nocc, 1.0, Cp[0], nmo, Cp[0], nmo, 0.0, D->pointer(0)[0], nso);
        auto V = std::make_shared<Matrix>("V_xc guess", nsopi_, nsopi_);
        rv_potential_->set_D({D});
        rv_potential_->compute_V({V});
        F_g->add(V);
    }

    // T = F_g C_vir; F_g[i][j] = C_i^T T_j over the virtual MOs [nocc, nmo).
    auto T = std::make_shared<Matrix>("F_g C_vir", nso, n_vir);
    double** Tp = T->pointer(0);
    C_DGEMM('N', 'N', nso, n_vir, nso, 1.0, F_g->pointer(0)[0], nso, &Cp[0][nocc], nmo, 0.0, Tp[0], n_vir);
    auto f_g = [&](int i, int j) { return C_DDOT(nso, &Cp[0][i], nmo, &Tp[0][j - nocc], n_vir); };
    std::vector<double> d(n_vir);
    for (int j = nocc; j < nmo; ++j) d[j - nocc] = f_g(j, j);

    // Degenerate sets: window of tol around each virtual active slot with partners (equal F_g diagonal, zero
    // F_g coupling, on a cold guess equal eps), windows sharing an MO merged.
    const bool cold = partner_align_ == PartnerAlign::Cold;
    double* eps = epsilon_a_->pointer(0);
    std::vector<std::vector<int>> clusters;
    for (int s = 0; s < n_act; ++s) {
        const int a = active_mo_indices_[s];
        if (a < nocc || partners[s].empty() || excluded[a]) continue;
        std::vector<int> w;
        for (int j = nocc; j < nmo; ++j)
            if (!excluded[j] && std::abs(d[j - nocc] - d[a - nocc]) <= kDegenerateTol &&
                (j == a || std::abs(f_g(a, j)) <= kDegenerateTol) &&
                (!cold || std::abs(eps[j] - eps[a]) <= kDegenerateTol))
                w.push_back(j);
        if (w.size() < 2) continue;
        // Listed clusters are disjoint: a cluster merges when it meets the window as built (w0, sorted).
        const std::vector<int> w0 = w;
        auto shares = [&](const std::vector<int>& cl) {
            return std::any_of(cl.begin(), cl.end(),
                               [&](int j) { return std::binary_search(w0.begin(), w0.end(), j); });
        };
        for (auto it = clusters.begin(); it != clusters.end();) {
            if (shares(*it)) {
                w.insert(w.end(), it->begin(), it->end());
                it = clusters.erase(it);
            } else {
                ++it;
            }
        }
        std::sort(w.begin(), w.end());
        w.erase(std::unique(w.begin(), w.end()), w.end());
        clusters.push_back(std::move(w));
    }
    // A set stays when its F_g diagonal (and on a cold guess eps) spans <= tol and F_g couples no pair beyond tol.
    auto spread = [&](const std::vector<int>& cl, auto value) {
        double lo = value(cl[0]), hi = lo;
        for (int j : cl) {
            lo = std::min(lo, value(j));
            hi = std::max(hi, value(j));
        }
        return hi - lo;
    };
    clusters.erase(std::remove_if(clusters.begin(), clusters.end(),
                                  [&](const std::vector<int>& cl) {
                                      if (spread(cl, [&](int j) { return d[j - nocc]; }) > kDegenerateTol) return true;
                                      if (cold && spread(cl, [&](int j) { return eps[j]; }) > kDegenerateTol)
                                          return true;
                                      for (size_t i = 0; i < cl.size(); ++i)
                                          for (size_t j = i + 1; j < cl.size(); ++j)
                                              if (std::abs(f_g(cl[i], cl[j])) > kDegenerateTol) return true;
                                      return false;
                                  }),
                   clusters.end());
    if (clusters.empty()) return;

    // ERI MO list L: the active MOs (position = active slot), then the outside cluster MOs (each in one cluster);
    // lc[c] = positions of cluster c in L.
    std::vector<int> L(active_mo_indices_);
    std::vector<std::vector<int>> lc(clusters.size());
    for (size_t c = 0; c < clusters.size(); ++c)
        for (int j : clusters[c]) {
            if (j >= Ncore_ && j < Ncore_ + n_act) {
                lc[c].push_back(j - Ncore_);
            } else {
                lc[c].push_back(static_cast<int>(L.size()));
                L.push_back(j);
            }
        }
    static const std::vector<int> kNoPartners;
    auto partners_at = [&](int p) -> const std::vector<int>& { return p < n_act ? partners[p] : kNoPartners; };

    // (y b | y b') tiles for every cluster MO b and partner y of an active cluster member.
    std::set<std::pair<int, int>> key_set;
    for (const auto& pc : lc)
        for (int x : pc)
            for (int y : partners_at(x))
                for (int b : pc) key_set.emplace(std::min(y, b), std::max(y, b));
    const reks::ActiveEriTiles eri =
        compute_active_mo_eri(L, std::vector<std::pair<int, int>>(key_set.begin(), key_set.end()), nullptr);

    bool rotated = false;
    for (size_t c = 0; c < clusters.size(); ++c) {
        const auto& cl = clusters[c];
        const auto& pc = lc[c];
        const int k = static_cast<int>(cl.size());
        // M[x][a][b] = sum_y (y c_a | y c_b) over cluster MOs c_a, c_b and the partners y of x.
        std::vector<std::vector<double>> M(k, std::vector<double>(k * k, 0.0));
        for (int x = 0; x < k; ++x)
            for (int y : partners_at(pc[x]))
                for (int a = 0; a < k; ++a)
                    for (int b = 0; b < k; ++b)
                        M[x][a * k + b] += 0.5 * (eri.at(y, pc[a], y, pc[b]) + eri.at(y, pc[b], y, pc[a]));
        double k_before = 0.0;
        for (int x = 0; x < k; ++x) k_before += M[x][x * k + x];

        // Jacobi on f(U) = sum_x (U^T M_x U)[x][x]: f(theta) = const + A cos 2theta + B sin 2theta.
        std::vector<double> U(k * k, 0.0);
        for (int a = 0; a < k; ++a) U[a * k + a] = 1.0;
        bool any = false;
        for (bool sweep = true; sweep;) {
            sweep = false;
            for (int a = 0; a < k; ++a)
                for (int b = a + 1; b < k; ++b) {
                    const auto& Ma = M[a];
                    const auto& Mb = M[b];
                    const double A = 0.5 * (Ma[a * k + a] - Ma[b * k + b] - Mb[a * k + a] + Mb[b * k + b]);
                    const double B = Ma[a * k + b] - Mb[a * k + b];
                    if (std::hypot(A, B) - A <= kExchangeGainTol) continue;
                    const double theta = 0.5 * std::atan2(B, A);
                    const double cs = std::cos(theta), sn = std::sin(theta);
                    // M_x <- G^T M_x G, U <- U G, G = [[c, -s], [s, c]] on (a, b): columns, then rows.
                    for (auto& Mx : M) {
                        C_DROT(k, &Mx[a], k, &Mx[b], k, cs, sn);
                        C_DROT(k, &Mx[a * k], 1, &Mx[b * k], 1, cs, sn);
                    }
                    C_DROT(k, &U[a], k, &U[b], k, cs, sn);
                    sweep = true;
                    any = true;
                }
        }
        if (!any) continue;
        double k_after = 0.0;
        for (int x = 0; x < k; ++x) k_after += M[x][x * k + x];

        // C[:, cl] <- C[:, cl] U; eps[cl] <- diag(U^T diag(eps[cl]) U).
        rotate_column_subset(Cp, nso, cl, U.data());
        std::vector<double> row(k, 0.0);
        for (int b = 0; b < k; ++b)
            for (int a = 0; a < k; ++a) row[b] += U[a * k + b] * U[a * k + b] * eps[cl[a]];
        for (int b = 0; b < k; ++b) eps[cl[b]] = row[b];
        rotated = true;
        if (print_ && reports(4)) {
            outfile->Printf("  REKS guess: degenerate partners aligned, MOs");
            for (int j : cl) outfile->Printf(" %dA", j + 1);
            outfile->Printf(": sum K %.10f -> %.10f\n", k_before, k_after);
        }
    }
    if (!rotated) return;

    epsilon_b_->copy(*epsilon_a_);
    // A frozen SI-state polarizer is rebuilt from the aligned orbitals.
    if (env_state_mode()) env_state_density_ = reks::EnvPolarizerDensity();
    evaluate_frame();
}

void REKS::print_orbitals() {
    if (!reports(2)) return;
    if (nirrep_ > 1) {
        throw PSIEXCEPTION("REKS::print_orbitals requires c1 symmetry (nirrep_=1)");
    }
    if (!catalog_.loaded() || Ncore_ < 0) {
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

    const std::vector<int> rank = reks::report::mo_energy_rank(epsilon_a_, nmo);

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
        // Entries outside a column's partition read NaN; a doublet orbital o reads its SA
        // occupation 2 f_o (active_occupations; 1 for the SOMO).
        const std::vector<double> f_sa = reks::scf::active_occupations(sa_cassette_, reel_.C_L);
        struct FonColumn {
            int sector;
            int gen;
            int scheme;
            std::vector<double> fon;
        };
        std::vector<FonColumn> cols;
        for (int sec = 0; sec < sa_cassette_.n_sectors(); ++sec) {
            const reks::studio::FonFamilies& fam = sa_cassette_.fon_families(sec);
            for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen) {
                // The SA FON cells in column order; a geminal shows its first cell (lowest family root).
                const std::vector<int> act = fam.column_order(gen, sa_cassette_.geminals_active(sec, gen));
                if (act.empty()) continue;
                std::vector<int> gen_schemes;
                for (int c : act) gen_schemes.push_back(sa_cassette_.geminal_templates()[fam.slot(gen, c)].scheme);
                std::sort(gen_schemes.begin(), gen_schemes.end());
                gen_schemes.erase(std::unique(gen_schemes.begin(), gen_schemes.end()), gen_schemes.end());
                for (int s : gen_schemes)
                    cols.push_back(FonColumn{sec, gen, s,
                                             reks::report::scheme_orbital_fons(sa_cassette_, fam,
                                                                               reel_.fon_state[sec].layers[gen], gen,
                                                                               act, s, f_sa, n_active)});
            }
        }
        // No active geminal in the SA pool: the doublet of the SCF scheme still has its SA occupation.
        const reks::studio::IntSpan scf_dbl = sa_cassette_.doublet_orbitals(sa_cassette_.scf_scheme());
        if (cols.empty() && !scf_dbl.empty()) {
            FonColumn col{0, 0, sa_cassette_.scf_scheme(),
                          std::vector<double>(n_active, std::numeric_limits<double>::quiet_NaN())};
            for (int o : scf_dbl) col.fon[o] = 2.0 * f_sa[o];
            cols.push_back(std::move(col));
        }

        std::vector<int> all_schemes;
        for (const auto& c : cols) all_schemes.push_back(c.scheme);
        std::sort(all_schemes.begin(), all_schemes.end());
        all_schemes.erase(std::unique(all_schemes.begin(), all_schemes.end()), all_schemes.end());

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
            const auto rank_label = [&](int p) {
                return reks::report::mo_rank_label(rank[active_mo_indices_[p]], labels_irrep[h]);
            };
            slots.clear();
            ranks.clear();
            for (size_t i = 0; i < gems.size(); ++i) {
                const reks::studio::IntSpan span{gems[i].data(), static_cast<int>(gems[i].size())};
                slots += (i ? " & (" : "(") + reks::report::orbital_list(span) + ")";
                ranks += (i ? " & (" : "(") + reks::report::orbital_list(span, rank_label) + ")";
            }
            const reks::studio::IntSpan dbl = sa_cassette_.doublet_orbitals(s);
            reks::report::append_doublet_label(slots, dbl);
            reks::report::append_doublet_label(ranks, dbl, rank_label);
            return gems.size();
        };

        // Header: one shared scheme line when a single pairing scheme spans
        // all generations, else a per-scheme legend.
        if (all_schemes.size() == 1) {
            std::string slots, ranks;
            if (partition_strings(all_schemes[0], slots, ranks) > 0)
                outfile->Printf("        Pairing scheme %d: %s = %s\n\n", all_schemes[0],
                                slots.c_str(), ranks.c_str());
        } else if (all_schemes.size() > 1) {
            for (size_t i = 0; i < all_schemes.size(); ++i) {
                std::string slots, ranks;
                partition_strings(all_schemes[i], slots, ranks);
                outfile->Printf("        Pairing scheme %d: %s = %s\n", all_schemes[i],
                                slots.c_str(), ranks.c_str());
            }
            outfile->Printf("\n");
        }

        // Cell body "<label> = <fon>", label = FON set with its pairing scheme index (n0_a, m1_b, ...).
        auto make_body = [&](const FonColumn& c, const std::string& orb, double v) {
            std::string lab = reks::studio::fon_channel_name(c.gen, c.sector, c.scheme);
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
                std::string body = std::isnan(c.fon[apos]) ? std::string() : make_body(c, orb, c.fon[apos]);
                body.resize(body_w, ' ');
                row += body;
            }
            while (!row.empty() && row.back() == ' ') row.pop_back();
            outfile->Printf("%s\n", row.c_str());
        }
        outfile->Printf("\n");
    }

    std::snprintf(hdr, sizeof(hdr), "Virtual (%d):", static_cast<int>(vir.size()));
    print_orbital_list(hdr, vir);
}

// Irrep 0 only: REKS forces C1.
reks::report::ReportFrame REKS::report_frame() const {
    return {catalog_, sa_cassette_, reel_, active_mo_indices_, Ncore_, nmopi_[0], Ca_, epsilon_a_,
            molecule_->irrep_labels()[0]};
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

void REKS::build_fon_blocks() {
    // fon_blocks_ = { (s, gen, 0, count) : count = free FON DOFs of (s, gen) > 0 },
    // ordered lexicographically by (s, gen); offset is assigned later and left 0
    // here.
    fon_blocks_.clear();
    for (int s = 0; s < sa_cassette_.n_sectors(); ++s)
        for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen) {
            const int count = reks::n_free_fon_dofs(s, gen, sa_cassette_);
            if (count == 0) continue;
            fon_blocks_.push_back(reks::studio::FonBlock{s, gen, 0, count});
        }
}

// One-shot setup: reads REKS options, builds the (N,M) catalog/cassette pool and
// run-sector partition, allocates REKS matrices, and configures the FON/DIIS/TRAH solvers.
void REKS::reks_common_init() {
    catalog_io_init_ = reks::studio::catalog_io_totals();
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
    const double fon_bound_margin = options_.get_double("REKS_FON_MICRO_BOUND_MARGIN");
    if (!(fon_bound_margin > 0.0 && fon_bound_margin < 1.0))
        reks::report::input_error("REKS_FON_MICRO_BOUND_MARGIN must lie in (0, 1).", false);
    fon_bound_margin_ = fon_bound_margin;
    si_fon_bound_margin_ = options_.get_double("SI_REKS_FON_BOUND_MARGIN");
    if (!(si_fon_bound_margin_ >= 0.0 && si_fon_bound_margin_ < 1.0))
        reks::report::input_error("SI_REKS_FON_BOUND_MARGIN must lie in [0, 1).", false);
    const double fon_floor_max = 2.0 - fon_bound_margin;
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
    fon_micro_cfg_.max_nr_iter     = options_.get_int   ("REKS_FON_MICRO_NR_MAXITER");
    fon_micro_cfg_.max_ls_iter     = options_.get_int   ("REKS_FON_MICRO_LS_MAXITER");
    fon_micro_cfg_.convergence_tol = options_.get_double("REKS_FON_MICRO_CONVERGENCE");
    fon_micro_cfg_.min_eigenvalue  = options_.get_double("REKS_FON_MICRO_MIN_EIGENVALUE");
    fon_micro_cfg_.lower_bound     = fon_bound_margin;
    fon_micro_cfg_.upper_bound     = 2.0 - fon_micro_cfg_.lower_bound;
    fon_micro_cfg_.collect_history = false;

    if (nirrep_ != 1)
        reks::report::input_error(
            "REKS requires C1 symmetry, but the molecule has " + std::to_string(nirrep_) +
            " irreps. Add 'symmetry c1' to the molecule.", false);

    // Stock SCF features that act on the single-determinant occupation, which the ensemble
    // Fock build never reads: MOM/FRAC reorder or fractionalize the aufbau occupation of Ca_.
    if (options_.get_int("MOM_START") != 0)
        reks::report::input_error(
            "MOM_START is not available with REKS: the ensemble has no single-determinant "
            "occupation to follow.", false);
    if (options_.get_int("FRAC_START") != 0)
        reks::report::input_error(
            "FRAC_START is not available with REKS: fractional occupations are the "
            "ensemble's own FONs.", false);

    // S^{1/2} + AO->atom maps for the population analyses.
    build_population_maps();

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
            "(e.g. the triplet states on the default SA ensemble: si_reks_2spin [2]).");
    }
    if (options_["REKS"].size() != 2) {
        reks::report::input_error(
            "REKS: the 'reks' option must have exactly 2 elements [N, M], got " +
            std::to_string(options_["REKS"].size()) + ".");
    }
    const int reks_N = static_cast<int>(options_["REKS"][0].to_double());
    const int reks_M = static_cast<int>(options_["REKS"][1].to_double());
    const int lowest_2s = reks::studio::lowest_spin2(reks_N);
    const int expected_mult = lowest_2s + 1;
    if (multiplicity_ != expected_mult) {
        reks::report::input_error(
            "REKS requires the canonical symmetric-Ms reference: N=" + std::to_string(reks_N) +
            " implies molecule multiplicity " + std::to_string(expected_mult) +
            " (even N -> 1, odd N -> 2), but the molecule multiplicity is " +
            std::to_string(multiplicity_) + ". Do not set the multiplicity to 2S+1; keep "
            "the canonical value and pick spin manifolds via SA_REKS_2SPIN / SI_REKS_2SPIN.");
    }
    // Optional unit list (unit tokens K, hK, dK, hdK); the units also name the blob file.
    // Empty = all units 2-orbital electron geminals (standard REKS).
    reks_units_.clear();
    if (options_["REKS_GEMINAL_WIDTHS"].has_changed()) {
        Data& src = options_["REKS_GEMINAL_WIDTHS"];
        std::vector<std::string> tokens;
        for (int i = 0; i < static_cast<int>(src.size()); ++i) {
            const std::string t = src[i].type();
            tokens.push_back(t == "string" || t == "istring" ? src[i].to_string()
                                                            : reks::studio::unit_token_of_number(src[i].to_double()));
        }
        reks_units_ = reks::studio::parse_units(tokens, reks_N, reks_M);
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
    // SI_REKS_DH picks the dressed shelf at load (the dressing records enter its run tables).
    si_dress_ = options_.get_bool("SI_REKS_DH");
    if (si_dress_ && extras_only)
        reks::report::input_error("SI_REKS_DH: an extras-only run has no catalog and so no dressing record.");
    if (extras_only) {
        ScopedTimer timer("REKS: make_catalog");
        catalog_ = reks::studio::make_empty_catalog(reks_N, reks_M);
    } else {
        ScopedTimer timer("REKS: make_catalog");
        if (!reks::studio::variant_supported(reks_N, reks_M, reks_units_)) {
            reks::report::input_error(
                "REKS active space [N=" + std::to_string(reks_N) + ", M=" + std::to_string(reks_M) +
                "] is not installed. Installed catalogs: " +
                reks::studio::supported_variants_str() + ".");
        }
        // Merged (N,M[,units]) blob bound to the lowest manifold, 2S = N % 2; the table
        // ascends from it in steps of 2. Binding by 2S label (not sector ordinal) makes a
        // catalog lacking the manifold fail closed, listing the ones it has.
        catalog_ = reks::studio::make_catalog(reks_N, reks_M, lowest_2s, reks_units_, si_dress_);
    }
    if (si_dress_) check_dress_request();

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

    // Catalog view bound to catalog sector b: sector-local config indices and names
    // resolve within that manifold's config block.
    auto blob_view = [this](int b) {
        reks::studio::Catalog c = catalog_;
        c.bind(b);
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
                    "SA_REKS_CONFIGS: duplicate config " + reks::report::si_config_name(cv, K) +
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
                    msg += " To take the default SA pool (2S=" + std::to_string(lowest_2s) +
                           " PPS + OSS), OMIT sa_reks_configs and set sa_reks_2spin [" +
                           std::to_string(lowest_2s) + "] or leave it unset.";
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
                "SA_REKS_CONFIGS is absent (one synthesized default block); only "
                "sa_reks_2spin [0] takes the default SA pool.");
        }
        // The default SA ensemble is the PPS + OSS pool of the lowest manifold; a higher SA
        // block is typed explicitly.
        if (sa_labels[0] != lowest_2s)
            reks::report::input_error(
                "SA_REKS_2SPIN [" + std::to_string(sa_labels[0]) + "] without SA_REKS_CONFIGS: "
                "the default SA ensemble is the 2S=" + std::to_string(lowest_2s) +
                " PPS + OSS pool. For the states of 2S=" +
                std::to_string(sa_labels[0]) + " on that ensemble, drop SA_REKS_2SPIN and set\n"
                "    set si_reks_2spin [" + std::to_string(sa_labels[0]) + "]\n"
                "or type the SA blocks with their manifolds in SA_REKS_CONFIGS.");
        const int b = blob_of_2s("SA_REKS_2SPIN", sa_labels[0]);
        trace_label("SA block", 0, sa_labels[0], false);
        sa_blocks.push_back({b, reks::studio::default_sa_pool(catalog_, b)});
    } else {
        // Default SA ensemble: the lowest-manifold PPS + OSS pool, whatever the SI declares.
        const int b = blob_of_2s("SA_REKS_CONFIGS", lowest_2s);
        sa_blocks.push_back({b, reks::studio::default_sa_pool(catalog_, b)});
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

    // Per-cassette count of stored SI states; entry t governs the t-th typed cassette.
    // Validated and mapped to canonical cassettes once the final cassette list is known.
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

    // Per-cassette H_eff source (SCALAR | SPECTRAL) and Spectral window size k; entry t governs the t-th typed
    // cassette, validated and mapped to canonical cassettes with the store counts.
    const bool have_dh_source = options_["SI_REKS_DH_SOURCE"].has_changed();
    const bool have_dh_roots = options_["SI_REKS_DH_ROOTS"].has_changed();
    std::vector<reks::studio::HeffSource> dh_source;
    std::vector<int> dh_roots;
    if (have_dh_source) {
        Data& src = options_["SI_REKS_DH_SOURCE"];
        for (int i = 0; i < static_cast<int>(src.size()); ++i) {
            std::string v = src[i].type() == "string" ? src[i].to_string() : std::string();
            for (char& ch : v) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
            if (v != "SCALAR" && v != "SPECTRAL")
                reks::report::input_error("SI_REKS_DH_SOURCE: entry " + std::to_string(i) +
                                          " is not SCALAR or SPECTRAL; list one source per SI cassette.");
            dh_source.push_back(v == "SPECTRAL" ? reks::studio::HeffSource::Spectral
                                                : reks::studio::HeffSource::Scalar);
        }
    }
    if (have_dh_roots) {
        Data& src = options_["SI_REKS_DH_ROOTS"];
        for (int i = 0; i < static_cast<int>(src.size()); ++i) dh_roots.push_back(static_cast<int>(src[i].to_double()));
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
    catalog_.bind(run_to_blob_[0]);

    // Deferred SI defaults land on run sector 0 (the run's lowest manifold).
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
    const int n_active_orb = catalog_.n_active_orbitals();
    const int n_active_elec = catalog_.n_electrons();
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
    molden_for_ = reks::analysis::parse_molden_for(options_);
    // MOLDEN_WRITE as given; when absent, REKS_MOLDEN_FOR in the input switches it on.
    molden_write_ = options_["MOLDEN_WRITE"].has_changed() ? options_.get_bool("MOLDEN_WRITE")
                                                           : options_["REKS_MOLDEN_FOR"].has_changed();

    // A per-cassette option list: one value per SI cassette.
    auto check_per_cassette_count = [&](const char* option, size_t n_entries) {
        if (n_entries == 0)
            reks::report::input_error(std::string(option) + ": set but empty; omit it or list one value per SI "
                                      "cassette.");
        if (si_lists.empty())
            reks::report::input_error(std::string(option) + ": set but the run has no SI cassettes.");
        if (n_entries != si_lists.size())
            reks::report::input_error(std::string(option) + ": " + std::to_string(n_entries) + " value(s) for " +
                                      std::to_string(si_lists.size()) +
                                      " SI cassette(s); list exactly one per cassette.");
    };
    // One store count per SI cassette, each within its cassette's dimension.
    if (have_si_store) {
        check_per_cassette_count("SI_REKS_STORE_STATES", si_store.size());
        for (size_t i = 0; i < si_store.size(); ++i) {
            if (si_store[i] < -1) {
                reks::report::input_error(
                    "SI_REKS_STORE_STATES: entry " + std::to_string(i) + " is " +
                    std::to_string(si_store[i]) + "; each value is a state count, 0 = none, "
                    "-1 = all.");
            }
            const int dim = static_cast<int>(si_lists[si_print_order_[i]].size());
            if (si_store[i] > dim) {
                reks::report::input_error(
                    "SI_REKS_STORE_STATES: entry " + std::to_string(i) + " is " +
                    std::to_string(si_store[i]) + " but its SI cassette has dimension " +
                    std::to_string(dim) + ".");
            }
        }
        // Entry t (typed order) -> canonical cassette si_print_order_[t].
        std::vector<int> canonical(si_store.size());
        for (size_t t = 0; t < si_store.size(); ++t) canonical[si_print_order_[t]] = si_store[t];
        si_store = std::move(canonical);
    }

    // H_eff source and window of each SI cassette (typed order): SCALAR with k = 0, SPECTRAL with k >= 1 or -1
    // (every root) up to the cassette's dimension; absent SOURCE = every cassette SCALAR.
    if ((have_dh_source || have_dh_roots) && !si_dress_)
        reks::report::input_error(std::string(have_dh_source ? "SI_REKS_DH_SOURCE" : "SI_REKS_DH_ROOTS") +
                                  ": set while SI_REKS_DH is false; the H_eff source and window apply to the "
                                  "SI_REKS_DH correction.");
    if (have_dh_source) check_per_cassette_count("SI_REKS_DH_SOURCE", dh_source.size());
    if (have_dh_roots) check_per_cassette_count("SI_REKS_DH_ROOTS", dh_roots.size());
    std::vector<reks::studio::HeffSource> si_source(si_lists.size(), reks::studio::HeffSource::Scalar);
    std::vector<int> si_window(si_lists.size(), 0);
    for (size_t t = 0; t < si_lists.size() && (have_dh_source || have_dh_roots); ++t) {
        const int c = si_print_order_[t];
        const bool spectral = have_dh_source && dh_source[t] == reks::studio::HeffSource::Spectral;
        const int k = have_dh_roots ? dh_roots[t] : 0;
        const int dim = static_cast<int>(si_lists[c].size());
        const std::string entry = "entry " + std::to_string(t);
        if (!spectral && k != 0)
            reks::report::input_error("SI_REKS_DH_ROOTS: " + entry + " is " + std::to_string(k) +
                                      " for a SCALAR cassette; the window size applies to SPECTRAL cassettes only "
                                      "(give 0).");
        if (spectral && !have_dh_roots)
            reks::report::input_error("SI_REKS_DH_SOURCE: " + entry + " is SPECTRAL and SI_REKS_DH_ROOTS is absent; "
                                      "give the window size k of every SPECTRAL cassette (k >= 1, or -1 = every "
                                      "root).");
        if (spectral && (k == 0 || k < -1))
            reks::report::input_error("SI_REKS_DH_ROOTS: " + entry + " is " + std::to_string(k) +
                                      " for a SPECTRAL cassette; the window size is k >= 1, or -1 = every root.");
        if (spectral && k > dim)
            reks::report::input_error("SI_REKS_DH_ROOTS: " + entry + " is " + std::to_string(k) +
                                      " but its SI cassette has dimension " + std::to_string(dim) + ".");
        if (spectral && k > 0 && have_si_store && si_store[c] > k)
            reks::report::input_error("SI_REKS_STORE_STATES: " + entry + " is " + std::to_string(si_store[c]) +
                                      " but its SPECTRAL cassette exports the " + std::to_string(k) +
                                      " dressed states of SI_REKS_DH_ROOTS.");
        if (spectral) si_source[c] = reks::studio::HeffSource::Spectral;
        si_window[c] = k;
    }
    if (!(options_.get_double("SI_REKS_OVERLAP_CUTOFF") > 0.0)) {
        reks::report::input_error(
            "SI_REKS_OVERLAP_CUTOFF is " + std::to_string(options_.get_double("SI_REKS_OVERLAP_CUTOFF")) +
            "; it must be positive (relative cutoff on the SI overlap eigenvalues, default 1e-10).", false);
    }
    if (!(options_.get_double("SI_REKS_DAVIDSON_R_CONVERGENCE") > 0.0)) {
        reks::report::input_error(
            "SI_REKS_DAVIDSON_R_CONVERGENCE is " +
            std::to_string(options_.get_double("SI_REKS_DAVIDSON_R_CONVERGENCE")) +
            "; it must be positive (residual norm in Eh, default 1e-12).", false);
    }

    use_trah_ = options_.get_bool("REKS_USE_TRAH");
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
        if (options_.get_int("REKS_GVB_GATE_STREAK") < 1)
            reks::report::input_error("REKS_GVB_GATE_STREAK must be >= 1.", false);
    }
    build_orbital_solvers();

    active_mo_indices_.resize(catalog_.n_active_orbitals());
    for (int i = 0; i < catalog_.n_active_orbitals(); ++i)
        active_mo_indices_[i] = Ncore_ + i;

    reks::studio::allocate_reel(reel_, catalog_, nsopi_, nso_, n_extra_sa);

    si_cassettes_.clear();

    // SA cassette: the SCF ensemble pool with the sector-less extras at the tail.
    // Source vectors are not read again, so move them in.
    sa_cassette_ = reks::studio::make_cassette(
        catalog_, std::move(sa_Ks), std::move(sa_weights),
        reks::studio::CassetteRole::SA,
        std::move(extra_microstates), std::move(extra_weights));
    // Pre-SCF input check: the SA ensemble holds the scheme-0 PPS that sets E0 of the Scalar dressing.
    if (si_dress_ && (si_source.empty() ||
                      std::count(si_source.begin(), si_source.end(), reks::studio::HeffSource::Scalar) > 0))
        static_cast<void>(dress_pps_config());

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

    // One FON snapshot per run sector over the FON cells of its families; each entry's populated
    // layers span its sector's generations. Reset here, including SA-empty sectors, to the
    // equal-occupancy point of each cell's geminal: its two electrons spread over its width
    // orbitals, n[j] = 2/w, root signs = the catalog's default pattern. The SA cassette's
    // active FON entries become the cells of its configs' families.
    reel_.fon_state.assign(n_run_sectors, reks::studio::FONSnapshot{});
    std::vector<std::shared_ptr<const reks::studio::FonFamilies>> sector_families(n_run_sectors);
    for (int s = 0; s < n_run_sectors; ++s) {
        sector_families[s] = reks::studio::make_fon_families(catalog_, run_to_blob_[s]);
        reel_.fon_state[s] = reks::studio::reference_snapshot(
            sector_families[s], catalog_.geminal_templates(), catalog_.sector_entry(run_to_blob_[s]).n_generations);
    }
    sa_cassette_.install_fon_families(std::move(sector_families));

    build_fon_blocks();

    // Per-config geminal weight dependencies (ConfigDep) and the unioned active
    // geminal set per FON generation.
    if (reports(4)) {
        auto print_geminal_set = [&](const std::vector<int>& gset) {
            outfile->Printf("{");
            for (size_t i = 0; i < gset.size(); ++i) {
                const int g = gset[i];
                const std::string letters = reks::report::orbital_list(sa_cassette_.geminal_orbital_span(g));
                outfile->Printf("g%d(%s)%s", g, letters.c_str(), i + 1 < gset.size() ? ", " : "");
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
        timer_on("REKS: make_cassette");
        reks::studio::Cassette c = reks::studio::make_cassette(
            catalog_sector_view(s), std::move(sl_copy), {},
            reks::studio::CassetteRole::SI);
        timer_off("REKS: make_cassette");
        c.run_sector = s;
        if (!si_store.empty()) {
            c.store_states = si_store[i];
        } else if (c.n_active_orbitals() >= reks::kStoreCapMinActive &&
                   static_cast<int>(c.K_indices.size()) > reks::kStoreCapStates) {
            c.store_states = reks::kStoreCapStates;
        }
        c.heff_source = si_source[i];
        c.heff_roots = si_window[i];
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
                      (gvb_->orbital_formulation() ? "ORBITAL" : "CFM") + ")";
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
        if (ms_xc_) {
            std::string xc = ms_xc_->xc_split_description();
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
    parse_env_state();
    print_requests(parse_response_request());

    if (reports(4)) {
        outfile->Printf("    Run diagnostics\n");
        outfile->Printf("    ---------------\n");
        outfile->Printf("      Initial FONs:       ");
        for (int u = 0; u < static_cast<int>(sa_cassette_.geminals_active_gen(0).size()); ++u) {
            int g = sa_cassette_.geminals_active_gen(0)[u];
            const int w = sa_cassette_.geminal_width(g);
            outfile->Printf("  unit %d: n = (", u);
            for (int j = 0; j < w; ++j)
                outfile->Printf("%.6f%s", sa_cassette_.occupation(g, sa_fons().layers[0][g].n[j]),
                                j + 1 < w ? ", " : "");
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
    // Wavefunction matrices, then the HF base's working set: Fock, potential,
    // guess-path G/J/K/wK and the orthogonalizer.
    std::vector<std::pair<const char*, SharedMatrix>> wfn_rows = {
        {"Ca_", Ca_},   {"Cb_", Cb_},   {"Da_", Da_},   {"Db_", Db_},   {"H_", H_},
        {"S_", S_},   {"Fa_", Fa_},   {"Fb_", Fb_},   {"Va_", Va_},   {"Vb_", Vb_},
        {"G_", G_},     {"J_", J_},     {"K_", K_},     {"wK_", wK_},   {"X_", X_},
        {"T_", T_},     {"V_", V_},     {"Lagrangian_", Lagrangian_}, {"S_half_", S_half_}};
    if (H_env_) wfn_rows.emplace_back("H_env_", H_env_);
    reks::report::print_memory_footprint(tag, report_frame(), nsopi_[0], wfn_rows, jk_.get());
}

// Da_ = D_core + C_occ C_occ^T over columns [Ncore_, nalpha) of C_occ_cache_:
// (D^a + D^b) / 2 of the aufbau determinant.
void REKS::form_Da_from_core() {
    const int nso = C_occ_cache_->rowspi()[0];
    const int ldo = C_occ_cache_->colspi()[0];
    const int na  = nalphapi_[0];
    double**  Op  = C_occ_cache_->pointer(0);

    Da_->copy(reel_.D_core);
    if (na > Ncore_)
        C_DGEMM('N', 'T', nso, nso, na - Ncore_, 1.0, &Op[0][Ncore_], ldo, &Op[0][Ncore_], ldo, 1.0,
                Da_->pointer(0)[0], nso);
}

// D <- sum_u w_u c_u c_u^T over the window [core | active] of C, w = window_occupations(1.0):
// half the SA-ensemble density.
void REKS::sa_half_density(const SharedMatrix& C, const SharedMatrix& D) const {
    reks::scf::window_density(reks::scf::scaled_window(C, window_occupations(1.0)), C, D);
}

// Occupations of the window [core | active] times scale: scale for a core orbital,
// scale (1/2) sum_L C_L (n^a_{L,i} + n^b_{L,i}) for active i.
std::vector<double> REKS::window_occupations(double scale) const {
    const std::vector<double> occ = reks::scf::active_occupations(sa_cassette_, reel_.C_L);
    std::vector<double> window(static_cast<size_t>(Ncore_) + occ.size(), scale);
    for (size_t i = 0; i < occ.size(); ++i) window[Ncore_ + i] = scale * occ[i];
    return window;
}

std::vector<double> REKS::sa_polarizer_block() const {
    const std::vector<double> occ = reks::scf::active_occupations(sa_cassette_, reel_.C_L);
    const size_t na = occ.size();
    std::vector<double> G(na * na, 0.0);
    for (size_t i = 0; i < na; ++i) G[i * na + i] = 2.0 * occ[i];
    return G;
}

// Da_ <- half the SA-ensemble density on Ca_; Db_ aliases Da_.
void REKS::form_sa_densities() { sa_half_density(Ca_, Da_); }

// Total SA density on the orbitals C: D = sum_u w_u c_u c_u^T, w = window_occupations(2.0).
SharedMatrix REKS::sa_density(const SharedMatrix& C) const {
    const int nso = C->rowspi()[0];
    auto D = std::make_shared<Matrix>("SA density", nso, nso);
    reks::scf::window_density(reks::scf::scaled_window(C, window_occupations(2.0)), C, D);
    return D;
}

// SA density of the live orbitals and weights, D = sum_L C_L D_L, for sum_L C_L = 1.
SharedMatrix REKS::environment_sa_density() const {
    double sum_C = 0.0;
    for (int L : sa_cassette_.microstates()) sum_C += reel_.C_L[L];
    if (std::fabs(sum_C - 1.0) > 1.0e-10)
        throw PSIEXCEPTION("REKS: the environment terms need a normalized SA ensemble, sum_L C_L = " +
                           std::to_string(sum_C) + ".");
    return sa_density(Ca_);
}

// Environment at the polarizer density D:
//   U = sum_t U_t[D],  V = sum_t V_t[D],  H_env_ = H_ + V,  E_env_const_ = U - tr(D V),
// so that a microstate energy E_L[H_env_] + E_env_const_ = E_L[H_] + <D_L - D, V> + U[D]; for the SA
// polarizer sum_L C_L (E_L[H_env_] + E_env_const_) = sum_L C_L E_L[H_] + U[D].
void REKS::build_environment(const SharedMatrix& D) {
    timer_on("REKS: environment");
    ScopedStage _ss(reports(4) ? &scf_iter_times_ : nullptr, "environment");

    if (!H_env_) H_env_ = std::make_shared<Matrix>("H + V[D]", nsopi_, nsopi_);
    H_env_->copy(H_);
    env_energies_.clear();
    env_tr_DV_ = 0.0;
    double U = 0.0;
    for (const auto& term : environment_) {
        const auto [U_t, V_t] = term.potential(D);
        env_energies_.emplace_back(term.name, U_t);
        U += U_t;
        env_tr_DV_ += D->vector_dot(V_t);
        H_env_->add(V_t);
    }
    E_env_const_ = U - env_tr_DV_;
    timer_off("REKS: environment");
}

double REKS::microstate_energy_constant() { return nuclearrep_ + dispersion_energy() + E_env_const_; }

void REKS::build_base_densities() {
    timer_on("REKS: build_base_densities");
    ScopedStage _ss(reports(4) ? &scf_iter_times_ : nullptr,
                    "build_base_densities");
    reks::scf::build_base_densities(sa_cassette_, call_sheet_.sa_referenced_bitmask,
                                         reel_, Ncore_, active_mo_indices_, Ca_, h_eff());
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

void REKS::assemble_F_reks() {
    assemble_F_reks_MO();

    // Pure-GGA virt-virt: replace F_reks block with the closed-shell RKS Fock to avoid
    // pathological virtual energies from negative microstate weights. Transform only the
    // virtual columns (O(nso^2 n_virt)), not the full MO Fock.
    if (functional_ && functional_->needs_xc() && functional_->is_gga() && functional_->x_alpha() < 0.01) {
        const int nmo_c = Ca_->colspi()[0];
        const int first_virt = active_mo_indices_.back() + 1;
        const int n_virt = nmo_c - first_virt;
        if (n_virt > 0) {
            const int nso = Ca_->rowspi()[0];
            // G_ is the closed-shell Fock contribution (2J - x_alpha K - .. wK + Vxc).
            auto F_rhf_AO = std::make_shared<Matrix>("F_rhf_AO", nsopi_, nsopi_);
            F_rhf_AO->copy(h_eff());
            F_rhf_AO->add(G_);

            // Cv is the trailing column block of Ca_, used in place with lda = nmo; the
            // result (Cv^T F_rhf_AO) Cv is written into F_reks_MO with ldc = nmo.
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
            outfile->Printf("  unit %d: %s = (", u, sa_cassette_.fon_channel(0, g, 0).c_str());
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

    // Active rows of every microstate and the C_L-weighted potential back-projection;
    // the curvature back-projections Vxc_R (GVB-DIIS Newton denominators) only on request.
    {
        ScopedStage _ss_uv(reports(4) ? &scf_iter_times_ : nullptr, "xc_compute_sa_uv");
        reks::scf::build_microstate_xc(
            reel_, sa_cassette_, sa_cassette_.microstates(), Ncore_, *functional_,
            ms_xc_.get(), reel_.Ca_fock_transform, active_mo_indices_, reel_.C_L,
            /*mo_lo=*/0, /*mo_width=*/reel_.Ca_fock_transform->colspi()[0],
            /*want_v_acc=*/true, /*want_R_acc=*/want_curvature_diagonals());
    }

    // Copies the microstate grid-electron count into RV's quadrature_values
    // (closed-shell RHO convention: RHO_A = RHO_B = total), since the RV branch
    // above may have skipped its own compute_V pass.
    if (functional_->needs_xc() && ms_xc_ && rv_potential_) {
        if (const std::optional<double> nq = ms_xc_->grid_electrons()) {
            auto& rvq = rv_potential_->quadrature_values();
            rvq["RHO_A"] = *nq;
            rvq["RHO_B"] = *nq;
        }
    }

    {
        ScopedStage _ss_mo(reports(4) ? &scf_iter_times_ : nullptr, "build_sa_focks_MO");
        // Ca_fock_transform is the copy of Ca_ taken above, and D_core is
        // C_core C_core^T over that same Ca_, so it is the core density of the
        // transform basis.
        reks::scf::build_sa_focks_MO(
            reel_, sa_cassette_, sa_cassette_.microstates(), Ncore_, *functional_, *jk_, h_eff(),
            reel_.D_core, /*want_curvature=*/want_curvature_diagonals(),
            /*mo_lo=*/0, /*mo_width=*/reel_.Ca_fock_transform->colspi()[0]);
    }

    timer_off("REKS: build_sa_focks");
}

bool REKS::si_response_requested() const {
    return options_["SI_REKS_GRAD"].has_changed() || options_["SI_REKS_NAC"].has_changed() ||
           options_["SI_REKS_PROPERTY_FOR"].has_changed() || (env_state_mode() && response_ordered());
}

bool REKS::si_grad_catalog_available() const {
    return reks::studio::grad::grad_catalog_available(catalog_.n_electrons(), catalog_.n_active_orbitals(),
                                                      catalog_.sector_entry(run_to_blob_[sa_sector()]).spin2,
                                                      reks_units_, si_dress_);
}

void REKS::parse_env_state() {
    Data& src = options_["SI_REKS_ENV_STATE"];
    const int n = static_cast<int>(src.size());
    const std::string form = "; SI_REKS_ENV_STATE names one SI state in the list of its cassette, "
                             "[[\"S1\"]] or [[], [\"T1\"]].";
    bool any = false;
    for (int e = 0; e < n; ++e) {
        if (src[e].type() != "array")
            reks::report::input_error("SI_REKS_ENV_STATE: element " + std::to_string(e) + " is not a list" +
                                      form);
        any = any || src[e].size() > 0;
    }
    if (!any) return;
    const size_t n_cass = si_cassettes_.size();
    if (n_cass == 0)
        reks::report::input_error("SI_REKS_ENV_STATE: the run has no SI cassette (SI_REKS_CONFIGS empty); "
                                  "the environment is polarized by an SI state of an SI cassette.");
    if (n > static_cast<int>(n_cass))
        reks::report::input_error("SI_REKS_ENV_STATE: " + std::to_string(n) + " list(s) for " +
                                  std::to_string(n_cass) + " SI cassette(s)" + form);
    std::vector<std::array<int, 2>> named;
    for (int t = 0; t < n; ++t) {
        const int c = si_print_order_[t];
        for (int k : parse_state_list(src[t], cassette_spin2(si_cassettes_[c]), t, "SI_REKS_ENV_STATE"))
            named.push_back({c, k});
    }
    if (named.size() > 1)
        reks::report::input_error("SI_REKS_ENV_STATE: " + std::to_string(named.size()) +
                                  " states named; the environment is polarized by exactly one SI state" + form);
    const auto [c, k] = named.front();
    const int dim = static_cast<int>(si_cassettes_[c].K_indices.size());
    if (k < 0)
        reks::report::input_error("SI_REKS_ENV_STATE: root " + std::to_string(k) +
                                  " is not a state; -1 (all roots) is not a polarizer" + form);
    if (k >= dim)
        reks::report::input_error("SI_REKS_ENV_STATE: root " + std::to_string(k) + " of SI cassette " +
                                  std::to_string(c) + ", which has " + std::to_string(dim) +
                                  " configuration(s), roots 0.." + std::to_string(dim - 1) + ".");
    if (si_dress_)
        reks::report::input_error("SI_REKS_DH with SI_REKS_ENV_STATE: the response of the dressing to the SI-state "
                                  "polarizer is not implemented.");
    env_pol_ = {c, k, k};
}

bool REKS::response_ordered() const {
    return options_.get_str("DERTYPE") == "FIRST";
}

void REKS::check_dress_request() const {
    if (!catalog_.dress())
        reks::report::input_error("SI_REKS_DH: the installed catalog of this REKS variant carries no inter-geminal "
                                  "dressing record (catalogs of two-orbital geminal pairs and even N emit it).");
}

bool REKS::scalar_dress() const {
    return si_dress_ && std::any_of(si_cassettes_.begin(), si_cassettes_.end(), [](const reks::studio::Cassette& c) {
               return c.heff_source == reks::studio::HeffSource::Scalar;
           });
}

int REKS::sa_pps_config(int scheme) const {
    for (int K : sa_cassette_.K_indices) {
        const char* type = catalog_.config_type_name(K);
        if (type != nullptr && std::string(type) == "PPS" && catalog_.config_meta(K).scheme == scheme) return K;
    }
    return -1;
}

int REKS::dress_pps_config() const {
    const int K = sa_pps_config(0);
    if (K < 0)
        reks::report::input_error(
            "SI_REKS_DH: the SA ensemble holds no scheme-0 PPS configuration, whose energy E_PPS is the E0 of the "
            "dressing; its Q space is built on the scheme-0 geminals (add PPS1 to SA_REKS_CONFIGS).");
    return K;
}

void REKS::check_environment() const {
    if (env_state_mode()) {
        if (environment_.empty())
            reks::report::input_error(
                "SI_REKS_ENV_STATE names the SI state polarizing the environment, but the run has no "
                "environment term (environment=, PCM, ddX, PE).", false);
        if (options_.get_bool("REKS_GEMINAL_DELOC"))
            reks::report::input_error(
                "SI_REKS_ENV_STATE is not available with REKS_GEMINAL_DELOC: the delocalization passes "
                "compare SA-REKS energies, which are not defined under a state-polarized environment.", false);
        if (response_ordered() && !si_grad_catalog_available())
            reks::report::input_error(
                "SI_REKS_ENV_STATE: the gradient of a state-polarized run is the gradient of the polarizing "
                "SI state, and no gradient catalog is registered for this REKS variant; the SA-REKS gradient "
                "is not the gradient of any state here. Use finite differences (dertype=0).", false);
    }
    if (environment_.empty()) return;
    std::string no_gradient, no_kernel;
    for (const auto& term : environment_) {
        if (!term.gradient) no_gradient += (no_gradient.empty() ? "" : ", ") + term.name;
        if (!term.kernel) no_kernel += (no_kernel.empty() ? "" : ", ") + term.name;
    }

    // With an SI polarizer TRAH converges in the frozen potential, without an environment Hessian.
    if (!no_kernel.empty() && options_.get_bool("REKS_USE_TRAH") && !env_state_mode())
        reks::report::input_error(
            "REKS_USE_TRAH is not available with the environment term(s) " + no_kernel +
            ": no response kernel of the term for the TRAH Hessian. Converge with GVB-DIIS "
            "(reks_use_trah false).", false);

    if (env_state_mode() && !no_kernel.empty() &&
        (response_ordered() || orders_targets(options_, "SI_REKS_PROPERTY_FOR")))
        reks::report::input_error(
            "SI_REKS_ENV_STATE: gradients, couplings and relaxed properties of a state-polarized run are "
            "not available with the environment term(s) " + no_kernel +
            ": no response kernel of the term for the CP-REKS response. Use finite differences "
            "(dertype=0).", false);
    if (response_ordered()) {
        if (!no_gradient.empty())
            reks::report::input_error(
                "The analytic REKS gradient is not available with the environment term(s) " + no_gradient +
                ": no analytic nuclear derivative of the term. Use finite differences (dertype=0).", false);
        if (!no_kernel.empty() &&
            (orders_targets(options_, "SI_REKS_GRAD") || orders_targets(options_, "SI_REKS_NAC")))
            reks::report::input_error(
                "The analytic SI-REKS gradients and couplings are not available with the environment term(s) " +
                no_kernel + ": no response kernel of the term for the CP-REKS response. "
                "Use finite differences (dertype=0).", false);
    }
    if (!no_kernel.empty() && orders_targets(options_, "SI_REKS_PROPERTY_FOR"))
        reks::report::input_error(
            "SI_REKS_PROPERTY_FOR is not available with the environment term(s) " + no_kernel +
            ": no response kernel of the term for the CP-REKS response.", false);
}

SharedMatrix REKS::environment_density() const {
    return env_state_mode() ? env_state_density_.D : sa_density(reel_.Ca_fock_transform);
}

reks::EnvFrame REKS::environment_frame() const {
    reks::EnvFrame frame;
    frame.terms = environment_;
    frame.C = reel_.Ca_fock_transform;
    frame.Ncore = Ncore_;
    frame.n_active = static_cast<int>(active_mo_indices_.size());
    const int n_p = frame.Ncore + frame.n_active;

    // Window [core | active] = the leading n_p columns of C; SA trial window D_SA = sum_u f_u c_u c_u^T.
    frame.C_occ = reks::pop::column_block(*frame.C, 0, n_p);
    frame.f_occ = window_occupations(2.0);
    frame.C_scaled = reks::scf::scaled_window(frame.C, frame.f_occ);
    if (env_state_mode()) {
        frame.pol = env_state_density_;
        return frame;
    }
    // SA polarizer: D_SA, G = diag(f_i).
    frame.pol.D = std::make_shared<Matrix>("SA density", frame.C->rowspi()[0], frame.C->rowspi()[0]);
    reks::scf::window_density(frame.C_scaled, frame.C, frame.pol.D);
    const int na = frame.n_active;
    frame.pol.G.assign(static_cast<size_t>(na) * na, 0.0);
    for (int i = 0; i < na; ++i) frame.pol.G[static_cast<size_t>(i) * na + i] = frame.f_occ[frame.Ncore + i];
    frame.pol.diagonal = true;
    return frame;
}

std::tuple<SharedMatrix, SharedMatrix, SharedMatrix> REKS::polarizer_walk_density(int cassette, int root) const {
    if (!si_computed_ || cassette < 0 || cassette >= static_cast<int>(si_results_.size()))
        throw PSIEXCEPTION("REKS::polarizer_walk_density: no finished SI cassette " + std::to_string(cassette) + ".");
    if (heff_of(cassette))
        throw PSIEXCEPTION("REKS::polarizer_walk_density: SI cassette " + std::to_string(cassette) +
                           " has the Spectral H_eff source; its states are not eigenstates of the SI operator the "
                           "polarizer walk reads.");
    const reks::SIResult& sir = si_results_[cassette];
    if (root < 0 || root >= sir.n_vec)
        throw PSIEXCEPTION("REKS::polarizer_walk_density: root " + std::to_string(root) + " of cassette " +
                           std::to_string(cassette) + " has no kept eigenvector (" + std::to_string(sir.n_vec) +
                           " kept).");
    if (!sir.hamiltonian.has_pairs())
        throw PSIEXCEPTION("REKS::polarizer_walk_density: the SI pair slots of cassette " + std::to_string(cassette) +
                           " were released.");
    const reks::studio::Cassette& cas = si_cassettes_[cassette];
    const reks::studio::SelectorPacks packs =
        reks::studio::decode_selector_packs(catalog_sector_view(cas.sector()));
    const reks::si::PolarizerTables tab =
        reks::si::polarizer_walk(reel_, cas, packs, sa_cassette_, sir.hamiltonian, functional_->x_alpha(),
                                 sir.coeffs.data() + static_cast<size_t>(root) * sir.n_states);
    const int na = tab.n_active;
    auto to_matrix = [na](const std::vector<double>& G, const char* name) {
        auto M = std::make_shared<Matrix>(name, na, na);
        if (na > 0) C_DCOPY(G.size(), const_cast<double*>(G.data()), 1, M->pointer(0)[0], 1);
        return M;
    };
    const std::vector<double> G = tab.active_block(tab.g);
    return {to_matrix(G, "G"), to_matrix(tab.active_block(tab.g_b50), "G_b50"),
            reks::polarizer_density(reel_.Ca_fock_transform, Ncore_, na, G)};
}

SharedMatrix REKS::relax_fold_density(int cassette, int root) const {
    const auto& rec = relax_y1_;
    const auto it = std::find(rec.targets.begin(), rec.targets.end(), std::array<int, 2>{cassette, root});
    if (it == rec.targets.end())
        throw PSIEXCEPTION("REKS::relax_fold_density: no response target (cassette " + std::to_string(cassette) +
                           ", root " + std::to_string(root) + ").");
    const std::vector<double>& y1 = rec.y1[static_cast<size_t>(it - rec.targets.begin())];
    // W_fold[L] = sum_r y1[r] dC^{K_prim(r)}_L/dn_r (the relax fold of build_fock_patterns); its active block
    // at the SA polarizer diag(f) is env_source_block: G_fold = diag(sum_L W_L n_L) - (sum_L W_L) diag(f).
    std::vector<reks::cpreks::FonVar> vars;
    for (const auto& v : rec.vars) vars.push_back({v[0], v[1], v[2], v[3]});
    std::vector<double> W(static_cast<size_t>(sa_cassette_.n_total_microstates()), 0.0);
    reks::cpreks::add_relax_fold(si_pools_, rec.primary, vars, reel_.fon_state, y1, W);
    reks::EnvFrame frame;
    frame.pol.G = sa_polarizer_block();
    const std::vector<double> block = reks::cpreks::env_source_block(sa_cassette_, W, nullptr, frame);
    const int na = static_cast<int>(active_mo_indices_.size());
    auto G = std::make_shared<Matrix>("G_fold", na, na);
    if (na > 0) C_DCOPY(block.size(), const_cast<double*>(block.data()), 1, G->pointer(0)[0], 1);
    return G;
}

std::map<std::string, SharedMatrix> REKS::polarizer_tables(int cassette, int root, SharedVector c, int var, double h) {
    if (!si_computed_ || cassette < 0 || cassette >= static_cast<int>(si_results_.size()))
        throw PSIEXCEPTION("REKS::polarizer_tables: no finished SI cassette " + std::to_string(cassette) + ".");
    if (heff_of(cassette))
        throw PSIEXCEPTION("REKS::polarizer_tables: SI cassette " + std::to_string(cassette) +
                           " has the Spectral H_eff source; its states are not eigenstates of the SI operator the "
                           "polarizer tables read.");
    const reks::SIResult& sir = si_results_[cassette];
    if (!sir.hamiltonian.has_pairs())
        throw PSIEXCEPTION("REKS::polarizer_tables: the SI pair slots of cassette " + std::to_string(cassette) +
                           " were released.");
    const int n = sir.n_states;
    std::vector<double> cv(static_cast<size_t>(n));
    if (c) {
        if (c->dim() != n)
            throw PSIEXCEPTION("REKS::polarizer_tables: c has " + std::to_string(c->dim()) + " entries, cassette " +
                               std::to_string(cassette) + " has " + std::to_string(n) + " configurations.");
        for (int i = 0; i < n; ++i) cv[i] = c->get(i);
    } else {
        if (root < 0 || root >= sir.n_vec)
            throw PSIEXCEPTION("REKS::polarizer_tables: root " + std::to_string(root) + " of cassette " +
                               std::to_string(cassette) + " has no kept eigenvector.");
        std::copy_n(sir.coeffs.data() + static_cast<size_t>(root) * n, n, cv.begin());
    }
    const reks::studio::Cassette& cas = si_cassettes_[cassette];
    const int na = cas.n_active_orbitals();

    // Every DOF (gen, c, comp) of the FON cells the cassette's configurations read.
    reks::studio::FONSnapshot fons = reel_.fon_state[cas.sector()];
    reks::studio::grad::FonVarIndex index(cas.geminal_widths, fons);
    std::array<std::vector<char>, reks::studio::kMaxGen> read;
    for (int gen = 0; gen < reks::studio::kMaxGen; ++gen) read[gen].assign(index.width[gen].size(), 0);
    for (int K : cas.K_indices) {
        const reks::studio::ConfigDepView dep = cas.config_dep(K);
        for (int gen = 0; gen < reks::studio::kMaxGen; ++gen)
            for (int g : dep.geminal_reads[gen]) read[gen][reks::studio::fon_cell_of(fons, K, gen, g)] = 1;
    }
    for (int gen = 0; gen < reks::studio::kMaxGen; ++gen)
        for (size_t c = 0; c < read[gen].size(); ++c)
            if (read[gen][c])
                for (int comp = 0; comp < index.width[gen][c] - 1; ++comp) index.add(gen, static_cast<int>(c), comp);

    if (var >= 0) {
        if (var >= index.n_var())
            throw PSIEXCEPTION("REKS::polarizer_tables: variable " + std::to_string(var) + " of " +
                               std::to_string(index.n_var()) + ".");
        const auto& x = index.var[var];
        auto& cell = fons.layers[x.gen][x.g];
        cell.n[x.comp] += h;
        cell.n[x.width - 1] -= h;
    }

    // The damped couplings u_ij read the active ERIs; every canonical pair (k <= l).
    reks::ActiveEriTiles eri;
    const bool b50 = reks::si::b50_live(functional_->x_alpha());
    if (b50) {
        if (!jk_)
            throw PSIEXCEPTION("REKS::polarizer_tables: a functional with B50 damping needs the active ERIs of the "
                               "damped couplings; set SAVE_JK true so the JK object outlives the run.");
        std::vector<std::pair<int, int>> pairs;
        for (int k = 0; k < na; ++k)
            for (int l = k; l < na; ++l) pairs.emplace_back(k, l);
        eri = compute_active_mo_eri(active_mo_indices_, pairs, nullptr);
    }
    reks::si::PolarizerFinalInputs fin;
    fin.index = &index;
    fin.fons = &fons;
    fin.active_eri = b50 ? &eri : nullptr;
    const reks::studio::SelectorPacks packs = reks::studio::decode_selector_packs(catalog_sector_view(cas.sector()));
    const reks::si::PolarizerTables tab = reks::si::polarizer_walk(reel_, cas, packs, sa_cassette_, sir.hamiltonian,
                                                                   functional_->x_alpha(), cv.data(), &fin);

    auto to_matrix = [](const std::vector<double>& v, int rows, int cols, const char* name) {
        auto M = std::make_shared<Matrix>(name, rows, cols);
        if (rows > 0 && cols > 0) C_DCOPY(v.size(), const_cast<double*>(v.data()), 1, M->pointer(0)[0], 1);
        return M;
    };
    const int n_b = na * (na + 1) / 2;
    const int n_var = tab.n_var;
    // Per variable: gen, g, comp, n_comp and the dependent occupation n_{width-1} of the walk's snapshot.
    auto vars = std::make_shared<Matrix>("vars", n_var, 5);
    for (int v = 0; v < n_var; ++v) {
        const auto& x = index.var[v];
        const auto& cell = fons.layers[x.gen][x.g];
        vars->set(v, 0, x.gen);
        vars->set(v, 1, x.g);
        vars->set(v, 2, x.comp);
        vars->set(v, 3, cell.n[x.comp]);
        vars->set(v, 4, cell.n[x.width - 1]);
    }
    // Active columns of the walk's orbitals (the E_b of the span).
    const SharedMatrix C_act = reks::pop::column_block(*reel_.Ca_fock_transform, Ncore_, na);
    return {{"Q", to_matrix(tab.Q, n, n_b, "Q")},
            {"dQ", to_matrix(tab.dQ, n_var, n_b, "dQ")},
            {"Rd", to_matrix(tab.Rd, n, na, "Rd")},
            {"X", to_matrix(tab.X, n_b, n_b, "X")},
            {"Dr", to_matrix(tab.Dr, n, na, "Dr")},
            {"g", to_matrix(tab.g, 1, n_b, "g")},
            {"g_b50", to_matrix(tab.g_b50, 1, n_b, "g_b50")},
            {"inv_S", to_matrix(tab.inv_S, 1, n, "inv_S")},
            {"e_cfg", to_matrix(tab.e_cfg, 1, n, "e_cfg")},
            {"vars", vars},
            {"C_act", C_act}};
}

std::map<std::string, SharedMatrix> REKS::polarizer_response(int cassette, int root) {
    const SharedMatrix Qm = polarizer_tables(cassette, root, nullptr, -1, 0.0).at("Q");
    const reks::SIResult& sir = si_results_[cassette];
    const int n = sir.n_states;
    const int n_b = Qm->colspi()[0];
    std::vector<double> Q(static_cast<size_t>(n) * n_b);
    if (!Q.empty()) C_DCOPY(Q.size(), Qm->pointer(0)[0], 1, Q.data(), 1);
    // Span kernel M when every environment term has one.
    std::vector<double> M;
    bool kernel = !environment_.empty();
    for (const auto& term : environment_) kernel = kernel && static_cast<bool>(term.kernel);
    if (kernel) {
        const SharedMatrix Mm = env_span_kernel().at("M");
        M.assign(Mm->pointer(0)[0], Mm->pointer(0)[0] + static_cast<size_t>(n_b) * n_b);
    }
    const reks::si::PolarizerResponse pr =
        reks::si::polarizer_response(reks::si::SIRootView::of(sir), root, 1, Q, n_b, nullptr,
                                     kernel ? M.data() : nullptr, options_.get_double("SI_REKS_DAVIDSON_R_CONVERGENCE"),
                                     options_.get_double("REKS_GRAD_DEGEN_TOL"));

    outfile->Printf("\n  ==> Polarizer response: cassette %d, root %d <==\n\n", cassette, root);
    outfile->Printf(polarizer_report(pr, kernel));
    outfile->Printf("      S-orthogonality      max |c_P^T S Lambda0| before the projection = %.3e\n",
                    pr.max_projected);
    outfile->Printf("\n      Lambda0 = d c_P / d h_b on the S-complement of c_P; near partners (gap within the "
                    "degeneracy tolerance or below the kernel coupling 2 G M G^T) border the capacitance "
                    "I + 2 M G^T D^-1 G of the other roots.\n");

    auto to_matrix = [](const std::vector<double>& v, int rows, int cols, const char* name) {
        auto A = std::make_shared<Matrix>(name, rows, cols);
        if (rows > 0 && cols > 0) C_DCOPY(v.size(), const_cast<double*>(v.data()), 1, A->pointer(0)[0], 1);
        return A;
    };
    auto scalar = [](double x, const char* name) {
        auto A = std::make_shared<Matrix>(name, 1, 1);
        A->set(0, 0, x);
        return A;
    };
    const int nn = static_cast<int>(pr.near.size());
    auto near = std::make_shared<Matrix>("near", nn, 2 + n_b);
    for (int a = 0; a < nn; ++a) {
        near->set(a, 0, pr.near[a]);
        near->set(a, 1, pr.near_gap[a]);
        for (int b = 0; b < n_b; ++b) near->set(a, 2 + b, pr.near_G[static_cast<size_t>(a) * n_b + b]);
    }
    std::vector<double> Ss(static_cast<size_t>(n) * n, 0.0);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) Ss[static_cast<size_t>(i) * n + j] = sir.overlap.empty() ? (i == j) : sir.overlap.at(i, j);
    return {{"Lambda0", to_matrix(pr.full(), n, n_b, "Lambda0")},
            {"Lambda0_far", to_matrix(pr.lambda0, n, n_b, "Lambda0_far")},
            {"near", near},
            {"H", to_matrix(sir.hamiltonian.dense(), n, n, "H")},
            {"S", to_matrix(Ss, n, n, "S")},
            {"nearest", scalar(pr.nearest, "nearest")},
            {"gap", scalar(pr.gap, "gap")},
            {"rcond", scalar(pr.rcond, "rcond")},
            {"n_spectral", scalar(pr.n_spectral, "n_spectral")},
            {"n_ghost", scalar(pr.n_ghost, "n_ghost")},
            {"complement", scalar(pr.complement, "complement")},
            {"pcg_iterations", scalar(pr.pcg.iterations, "pcg_iterations")},
            {"pcg_matvecs", scalar(static_cast<double>(pr.pcg.matvecs), "pcg_matvecs")},
            {"pcg_restarts", scalar(pr.pcg.restarts, "pcg_restarts")},
            {"pcg_residual", scalar(pr.pcg.max_residual, "pcg_residual")},
            {"pcg_floor", scalar(pr.pcg.max_floor, "pcg_floor")},
            {"pcg_unconverged", scalar(pr.pcg.n_unconverged, "pcg_unconverged")},
            {"pcg_breakdown", scalar(pr.pcg.n_breakdown, "pcg_breakdown")},
            {"pcg_deflated", scalar(pr.pcg.n_deflated, "pcg_deflated")},
            {"max_projected", scalar(pr.max_projected, "max_projected")}};
}

std::map<std::string, SharedMatrix> REKS::env_span_kernel() const {
    if (environment_.empty()) throw PSIEXCEPTION("REKS::env_span_kernel: the run has no environment term.");
    const reks::EnvFrame frame = environment_frame();
    const reks::KernelBasis basis = reks::KernelBasis::span(frame.n_active);
    const reks::EnvRows r = reks::kernel_images(frame, basis, true, true);
    const int n_b = basis.n;
    auto M = std::make_shared<Matrix>("M", n_b, n_b);
    auto m = std::make_shared<Matrix>("m", 1, n_b);
    for (int b = 0; b < n_b; ++b) {
        for (int a = 0; a < n_b; ++a) M->set(a, b, r.act[b][a]);
        m->set(0, b, r.pol[b]);
    }
    return {{"M", M}, {"m", m}};
}

std::map<std::string, SharedMatrix> REKS::response_densities() const {
    std::map<std::string, SharedMatrix> out;
    for (const SweepTarget& t : sweep_targets()) {
        const std::string c = std::to_string(t.cassette);
        if (t.kind == SweepKind::State)
            out["STATE " + c + " " + std::to_string(t.root)] = t.P_ao;
        else if (t.kind == SweepKind::NacModel)
            out["NAC MODEL " + c + " " + std::to_string(t.I) + " " + std::to_string(t.J)] = t.P_ao;
        else if (t.kind == SweepKind::NacResidual)
            out["NAC RESIDUAL " + c + " " + std::to_string(t.I) + " " + std::to_string(t.J)] = t.P_ao;
    }
    return out;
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

// SI_REKS_GRAD / SI_REKS_PROPERTY_FOR / SI_REKS_NAC -> per-cassette root, state and pair
// lists; a scalar where a list belongs is an input error. Option element t names the t-th
// cassette as typed (SI_REKS_CONFIGS / SI_REKS_2SPIN group order) and is stored at its
// canonical index si_print_order_[t].
reks::report::EnergyReference REKS::si_energy_reference() const {
    reks::report::EnergyReference ref;
    ref.K = si_print_order_.front();
    ref.spin2 = cassette_spin2(si_cassettes_[ref.K]);
    ref.E = si_results_[ref.K].energies.front();
    ref.n_cassettes = static_cast<int>(si_cassettes_.size());
    return ref;
}

REKS::ResponseRequest REKS::parse_response_request() const {
    ResponseRequest req;
    req.order = si_print_order_;
    const size_t n_cass = si_cassettes_.size();
    {
        Data& src = options_["SI_REKS_GRAD"];
        const int n = static_cast<int>(src.size());
        if (n > static_cast<int>(n_cass))
            reks::report::input_error("SI_REKS_GRAD: " + std::to_string(n) + " order list(s) for " +
                                      std::to_string(n_cass) + " SI cassette(s).");
        if (n > 0) req.grad_orders.resize(n_cass);
        for (int t = 0; t < n; ++t) {
            if (src[t].type() != "array")
                reks::report::input_error("SI_REKS_GRAD: element " + std::to_string(t) +
                                          " is not a list; SI_REKS_GRAD lists the roots of each SI "
                                          "cassette, [[k, ...], ...].");
            std::vector<int>& roots = req.grad_orders[si_print_order_[t]];
            const int n_inner = static_cast<int>(src[t].size());
            roots.reserve(n_inner);
            for (int j = 0; j < n_inner; ++j) roots.push_back(src[t][j].to_integer());
        }
    }
    {
        Data& src = options_["SI_REKS_PROPERTY_FOR"];
        const int n = static_cast<int>(src.size());
        for (int e = 0; e < n; ++e)
            if (src[e].type() != "array")
                reks::report::input_error("SI_REKS_PROPERTY_FOR: element " + std::to_string(e) +
                                          " is not a list; SI_REKS_PROPERTY_FOR lists the states of "
                                          "each SI cassette, [[\"S1\", ...], ...].");
        if (n > static_cast<int>(n_cass))
            reks::report::input_error("SI_REKS_PROPERTY_FOR: " + std::to_string(n) +
                                      " list(s) for " + std::to_string(n_cass) +
                                      " SI cassette(s).");
        if (n > 0) req.prop_orders.resize(n_cass);
        for (int t = 0; t < n; ++t) {
            const int c = si_print_order_[t];
            req.prop_orders[c] =
                parse_state_list(src[t], cassette_spin2(si_cassettes_[c]), t, "SI_REKS_PROPERTY_FOR");
        }
    }
    // SI_REKS_NAC: element t = the coupling pairs of the t-th typed SI cassette, a list of
    // [I, J] root pairs or the string ALL.
    {
        Data& src = options_["SI_REKS_NAC"];
        const int n = static_cast<int>(src.size());
        if (n > static_cast<int>(n_cass))
            reks::report::input_error("SI_REKS_NAC: " + std::to_string(n) + " list(s) for " +
                                      std::to_string(n_cass) + " SI cassette(s).");
        const std::string form = "; SI_REKS_NAC lists the pairs of each SI cassette, "
                                 "[[[I, J], ...], ...], or ALL in place of a cassette's list.";
        if (n > 0) req.nac_orders.resize(n_cass);
        for (int e = 0; e < n; ++e) {
            reks::studio::grad::NacOrder& order = req.nac_orders[si_print_order_[e]];
            const std::string t = src[e].type();
            if (t == "string" || t == "istring") {
                std::string s = src[e].to_string();
                std::transform(s.begin(), s.end(), s.begin(),
                               [](unsigned char c) { return std::toupper(c); });
                if (s != "ALL")
                    reks::report::input_error("SI_REKS_NAC: unknown entry '" + src[e].to_string() +
                                              "' for cassette " + std::to_string(e) + form);
                order.all = true;
            } else if (t == "array") {
                for (int i = 0; i < static_cast<int>(src[e].size()); ++i) {
                    const std::string where =
                        "SI_REKS_NAC: cassette " + std::to_string(e) + " entry " + std::to_string(i);
                    if (src[e][i].type() != "array")
                        reks::report::input_error(where + " is not an [I, J] state pair" + form);
                    if (src[e][i].size() != 2)
                        reks::report::input_error(where + " has " + std::to_string(src[e][i].size()) +
                                                  " element(s); a state pair is [I, J].");
                    order.pairs.push_back({src[e][i][0].to_integer(), src[e][i][1].to_integer()});
                }
            } else {
                reks::report::input_error("SI_REKS_NAC: entry " + std::to_string(e) +
                                          " is neither a list of [I, J] state pairs nor ALL" + form);
            }
        }
    }
    // SI_REKS_GRAD not set: grad_orders[e] = the ascending pair roots of nac_orders[e].
    if (!options_["SI_REKS_GRAD"].has_changed() && req.any_nac()) {
        req.grad_orders.assign(req.nac_orders.size(), {});
        for (size_t e = 0; e < req.nac_orders.size(); ++e) {
            std::vector<int>& roots = req.grad_orders[e];
            for (const auto& p : req.nac_orders[e].pairs) roots.insert(roots.end(), p.begin(), p.end());
            std::sort(roots.begin(), roots.end());
            roots.erase(std::unique(roots.begin(), roots.end()), roots.end());
        }
    }
    // SI polarizer: followed; under DERTYPE FIRST its current root joins the gradient roots of
    // its cassette.
    if (env_state_mode()) {
        req.polarizer = {env_pol_.cassette, env_pol_.root};
        if (response_ordered()) {
            if (req.grad_orders.size() < n_cass) req.grad_orders.resize(n_cass);
            std::vector<int>& roots = req.grad_orders[env_pol_.cassette];
            const bool all = roots.size() == 1 && roots[0] == -1;
            if (!all && std::find(roots.begin(), roots.end(), env_pol_.root) == roots.end())
                roots.push_back(env_pol_.root);
        }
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

    // Option lines: name padded to 24 columns, then what it covers; struck through (each
    // character followed by U+0336, as psi4 prints its addons) when off.
    struct OptionLine {
        std::string name, what;
        bool on;
    };
    auto put_lines = [&](const std::vector<OptionLine>& lines) {
        for (const OptionLine& l : lines) {
            std::string shown = l.name;
            if (!l.on) {
                shown.clear();
                for (char ch : l.name) (shown += ch) += "\xcc\xb6";
            }
            buf += "      " + shown + std::string(l.name.size() < 24 ? 24 - l.name.size() : 1, ' ') +
                   l.what + "\n";
        }
    };

    // State analysis: one line per option name as typed in the input, in alphabetical order,
    // struck through when not run; then the states of SI_REKS_PROPERTY_FOR.
    const bool analysis = !si_cassettes_.empty() && reks::studio::has_diabatic_rdm(catalog_);
    if (analysis || req.any_properties()) {
        reks::report::append_subsection(buf, "State analysis [PROPERTIES]");
        std::vector<OptionLine> lines;
        if (analysis) {
            namespace an = reks::analysis;
            for (const auto& t : an::task_names()) lines.push_back({t.name, t.covers, si_analysis_.wants(t.task)});
            const int n = si_analysis_.multipole_order;
            lines.push_back({an::multipole_name(n), "multipoles of order 3..n of the states and transitions", n > 0});
        }
        const bool props = req.any_properties();
        lines.push_back({"SI_REKS_PROPERTY_FOR",
                         "relaxed dipole, quadrupole and atomic charges (density P^r) of the states below",
                         props});
        lines.push_back({"REKS_EKT",
                         props ? "ionization energies and Dyson orbitals (EKT) of the states below"
                               : "ionization energies and Dyson orbitals (EKT) of the SA-REKS ensemble",
                         options_.get_bool("REKS_EKT")});
        // Alphabetical with '_' as a word separator: E_TDM_VEL < EXCITON.
        auto key = [](std::string s) {
            std::replace(s.begin(), s.end(), '_', ' ');
            return s;
        };
        std::sort(lines.begin(), lines.end(),
                  [&](const OptionLine& a, const OptionLine& b) { return key(a.name) < key(b.name); });
        put_lines(lines);
        if (props) {
            buf.push_back('\n');
            std::vector<std::vector<std::string>> rows;
            for (int e : req.order)
                if (e < static_cast<int>(req.prop_orders.size()) && !req.prop_orders[e].empty())
                    rows.push_back({std::to_string(e), states(e, req.prop_orders[e])});
            request_table({"Cassette", "States"}, rows);
        }
    }

    // Molden files: MOLDEN_WRITE (the SA-REKS file), then the REKS_MOLDEN_FOR families; a
    // family is on when selected, its data are ordered and some cassette stores enough states
    // (one per NO file, two per NTO / NDO pair).
    {
        namespace an = reks::analysis;
        reks::report::append_subsection(buf, "Molden files [MOLDEN_WRITE, REKS_MOLDEN_FOR]");
        const bool write = molden_write_;
        auto stores = [&](int n) {
            return std::any_of(si_cassettes_.begin(), si_cassettes_.end(), [n](const reks::studio::Cassette& c) {
                const int dim = static_cast<int>(c.K_indices.size());
                return (c.store_states < 0 ? dim : std::min(c.store_states, dim)) >= n;
            });
        };
        std::vector<OptionLine> lines{{"MOLDEN_WRITE", "SA-REKS orbitals, <stem>.molden; every file below needs it", write}};
        for (const auto& m : an::molden_names()) {
            if (m.kind != an::kMoldenDyson && !analysis) continue;
            bool data = false;
            switch (m.kind) {
                case an::kMoldenNo: data = si_analysis_.wants(an::kNoOccupations) && stores(1); break;
                case an::kMoldenNto: data = si_analysis_.wants(an::kNto) && stores(2); break;
                case an::kMoldenNdo: data = si_analysis_.wants(an::kExciton) && stores(2); break;
                default: data = options_.get_bool("REKS_EKT"); break;
            }
            lines.push_back({m.name, m.covers, write && molden_for_[m.kind] && data});
        }
        put_lines(lines);
    }

    const bool nac = req.any_nac();
    // The table is printed when the lists order a gradient or a pair; * marks the followed
    // state, the SI polarizer when there is one.
    const bool listed =
        reks::studio::grad::followed_state(req.grad_orders, req.nac_orders, req.order, {-1, -1})[0] >= 0;
    const std::array<int, 2> follow =
        reks::studio::grad::followed_state(req.grad_orders, req.nac_orders, req.order, req.polarizer);
    if (listed) {
        auto roots_of = [&](int e) {
            return e < static_cast<int>(req.grad_orders.size()) ? req.grad_orders[e]
                                                                 : std::vector<int>{};
        };
        // Per cassette: its NAC pairs and the pair roots it does not order (partners).
        const int n_rows = static_cast<int>(
            std::max(req.grad_orders.size(), req.nac_orders.size()));
        std::vector<std::string> pairs(n_rows);
        std::vector<std::array<int, 2>> partners;
        for (int e : req.order) {
            if (e >= static_cast<int>(req.nac_orders.size())) continue;
            const auto& o = req.nac_orders[e];
            if (o.all) pairs[e] = "all pairs of the gradient states";
            const std::vector<int> g = roots_of(e);
            const bool all = g.size() == 1 && g[0] == -1;
            for (const auto& p : o.pairs) {
                pairs[e] += (pairs[e].empty() ? "" : ", ") +
                            reks::report::nac_label(cassette_spin2(si_cassettes_[e]), p[0], p[1], e);
                for (int m : p) {
                    const std::array<int, 2> em{e, m};
                    if (!all && std::find(g.begin(), g.end(), m) == g.end() &&
                        std::find(partners.begin(), partners.end(), em) == partners.end())
                        partners.push_back(em);
                }
            }
        }
        reks::report::append_subsection(buf, "Gradient request");
        auto marked_states = [&](int e, const std::vector<int>& roots) {
            if (e != follow[0]) return states(e, roots);
            if (roots.size() == 1 && roots[0] == -1) return "all (" + label(e, follow[1]) + " *)";
            std::string s;
            for (size_t i = 0; i < roots.size(); ++i)
                s += (i ? ", " : "") + label(e, roots[i]) + (roots[i] == follow[1] ? " *" : "");
            return s;
        };
        std::vector<std::vector<std::string>> rows;
        for (int e : req.order) {
            if (e >= n_rows) continue;
            const std::vector<int> roots = roots_of(e);
            if (roots.empty() && pairs[e].empty()) continue;
            const std::string s = roots.empty() ? "-" : marked_states(e, roots);
            if (nac)
                rows.push_back({std::to_string(e), s, pairs[e]});
            else
                rows.push_back({std::to_string(e), s});
        }
        if (nac)
            request_table({"Cassette", "States", "NAC pairs"}, rows);
        else
            request_table({"Cassette", "States"}, rows);
        reks::report::append_legend(
            buf, "States = SI states whose nuclear gradient is computed. * = followed state, "
                 "returned by gradient().");
        for (const auto& em : partners)
            put("      %s%s (cassette %d) added to the gradient targets (NAC partner).\n",
                label(em[0], em[1]).c_str(), em == follow ? " *" : "", em[0]);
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

    // SI-state polarizer converged at this state of record: P's sector FONs, the active ERIs and P's
    // cassette come from the last env_state_step.
    const bool reuse_P = env_state_mode() && env_loop_.current;
    const int sector_P = reuse_P ? si_cassettes_[env_pol_.cassette].sector() : -1;
    reks::SIResult si_P;
    if (reuse_P) si_P = std::move(env_loop_.si);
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
        if (si_dress_) {
            // Per catalog file: Q determinants q, blocks, determinants d, microstate / tile tails.
            const reks::studio::CatalogShelf& shelf = catalog_.shelf();
            t.clear();
            reks::report::append_printf(t, "run L %lld, run tiles %lld;", static_cast<long long>(shelf.n_microstates),
                                        static_cast<long long>(shelf.n_tile_palette));
            for (const reks::studio::CatalogFile& f : shelf.files) {
                const reks::studio::CatalogData& h = f.hdr;
                reks::report::append_printf(t, " [%s: q %lld in %lld blocks, d %lld, tail L %lld, tail tiles %lld]",
                                            f.path.substr(f.path.find_last_of('/') + 1).c_str(),
                                            static_cast<long long>(h.n_dress_q),
                                            static_cast<long long>(h.n_dress_block),
                                            static_cast<long long>(h.n_dress_d),
                                            static_cast<long long>(h.n_dress_ms),
                                            static_cast<long long>(h.n_dress_tile));
            }
            setup_line("Dressing record", t);
        }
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
                                        h_eff());
    }

    // Per-L Focks for the L outside the SA cassette's set, from the SCF JK cache
    // and the Ca snapshot in Ca_fock_transform.
    {
        ScopedStage _ss_xsi(reports(4) ? &post_scf_times_ : nullptr, "xc_compute_si");
        std::vector<const reks::studio::Cassette*> all_si;
        for (const reks::studio::Cassette& c : si_cassettes_) all_si.push_back(&c);
        reks::scf::fill_missing_si_focks(
            reel_, sa_cassette_, all_si, Ncore_, *functional_,
            ms_xc_.get(), reel_.Ca_fock_transform, active_mo_indices_, *jk_, h_eff());
    }
    if (reports(4)) log_mo_sweep_split(ms_xc_.get(), "compute_si");

    // E_L[L] is FON-independent and L-keyed, so filling it per real cassette
    // is dedup-safe. Driven by the real cassettes only -- the union cassette's
    // cross-cassette pairs reference microstates with no per-L Fock.
    for (const reks::studio::Cassette& cassette : si_cassettes_) {
        reks::scf::build_si_microstate_focks(
            reel_, cassette, sa_cassette_,
            microstate_energy_constant(), needs_xc, reel_.E_L);
    }

    // Per-sector SI FON: one relaxation over the union of the sector's SI cassettes.
    // Sectors decouple at frozen orbitals (exact block decomposition).
    std::string fon_buf;
    {
        timer_on("REKS: fon_relax");
        ScopedStage _ss_fr(reports(4) ? &post_scf_times_ : nullptr, "fon_relax");
        const int n_run_sectors = static_cast<int>(reel_.fon_state.size());
        // Convergence rows of the relaxed FON sets: set, geminals, sweeps, last change,
        // KKT residual; tol = the sweep stopping threshold.
        std::vector<std::array<std::string, 5>> relax_rows;
        double relax_tol = 0.0;
        // relaxed_occ[(g, k)] = (row of relax_rows, "n_p/n_q") of the k-th FON cell (ascending family
        // root) of geminal slot g per relaxed set, the SA cells of that set marked "*".
        std::map<std::pair<int, int>, std::vector<std::pair<size_t, std::string>>> relaxed_occ;
        // "n_p/n_q/..." of FON cell c (slot g) of generation gen in fs.
        auto occ_string = [&](const reks::studio::FONSnapshot& fs, int gen, int g, int c) {
            std::string occ;
            for (int j = 0; j < sa_cassette_.geminal_orbital_span(g).size(); ++j)
                reks::report::append_printf(occ, "%s%.6f", j ? "/" : "",
                                            sa_cassette_.occupation(g, fs.layers[gen][c].n[j]));
            return occ;
        };
        build_si_pools();
        for (int s = 0; s < n_run_sectors; ++s) {
            const reks::studio::Cassette& pool = si_pools_[s];
            if (pool.K_indices.empty()) continue;

            // Seed from the sector's SA-converged FON, relax the sector's SI-only
            // geminals, write back into its snapshot; SA geminals keep their value.
            auto post = s == sector_P ? std::move(env_loop_.relax)
                                      : reks::fon_relax::optimize(pool, sa_cassette_, s, reel_.fon_state[s],
                                                                  reel_.E_L, si_fon_bound_margin_);
            reel_.fon_state[s].layers = std::move(post.layers);
            for (int gen = 0; gen < reks::studio::kMaxGen; ++gen) {
                const auto& cv = post.convergence[gen];
                if (cv.n_groups < 1) continue;
                std::array<std::string, 5> row{reks::studio::fon_channel_name(gen, s),
                                               std::to_string(cv.n_geminals),
                                               std::to_string(cv.sweeps), "", ""};
                reks::report::append_printf(row[3], "%.1e", cv.max_delta);
                reks::report::append_printf(row[4], "%.1e", cv.max_residual);
                // Occupations n_p/n_q/... of each relaxed and each SA FON cell, in window order.
                const reks::studio::FonFamilies& fam = *reel_.fon_state[s].families;
                auto occupations = [&](int c, const char* mark) {
                    const int g = fam.slot(gen, c);
                    int k = 0;
                    for (int c2 = 0; c2 < fam.n_cells(gen); ++c2)
                        if (fam.slot(gen, c2) == g && fam.cell_root(gen, c2) < fam.cell_root(gen, c)) ++k;
                    relaxed_occ[{g, k}].emplace_back(relax_rows.size(), occ_string(reel_.fon_state[s], gen, g, c) + mark);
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
            for (const auto& [gk, cells] : relaxed_occ) {
                const int g = gk.first;
                const std::string pair = "(" + reks::report::orbital_list(sa_cassette_.geminal_orbital_span(g)) + ")";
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

            bool shared = false;
            for (const auto& gk : relaxed_occ) shared = shared || gk.first.second > 0;
            std::string tol;
            reks::report::append_printf(tol, "%.0e", relax_tol);
            reks::report::append_legend(
                buf, "Geminals entering only SI configurations, FONs optimized after the SCF at fixed SA orbitals.\n"
                     "Iterations = passes until no occupation changes by more than " + tol +
                     "; Last change = largest change in the last pass;\nResidual = largest first-order optimality residual.\n"
                     "Second table: n_p/n_q of each geminal (p,q) per FON set; * = SA geminal, optimized in the SCF" +
                     std::string(dashed ? "; - = not in that set." : ".") +
                     std::string(shared ? "\nA geminal read by several families has one row per family, k-th row = "
                                          "k-th family by root in each set (families by name at REKS_REPORT_LEVEL 3)."
                                        : ""));
            fon_buf = std::move(buf);
        }
        // Report level 3: the FON cells of every family of the SI pools and the SA ensemble, per sector, families
        // ascending by root: root configuration, then per cell set(geminal) n_p/n_q (* = SA cell, SCF-optimized).
        if (reports(3)) {
            std::string body;
            for (int s = 0; s < n_run_sectors; ++s) {
                const reks::studio::FONSnapshot& fs = reel_.fon_state[s];
                if (!fs.families) continue;
                const reks::studio::FonFamilies& fam = *fs.families;
                const bool sa_s = s < sa_cassette_.n_sectors();
                // used: families of the SI pool and the SA configs; in_sa: families of the SA configs, whose cells
                // are the SA cells.
                std::vector<char> used(fam.families.size(), 0), in_sa(fam.families.size(), 0);
                for (int K : si_pools_[s].K_indices) used[fam.family(K)] = 1;
                if (sa_s)
                    for (int pos : sa_cassette_.sector_config_pos[s]) {
                        const int f = fam.family(sa_cassette_.K_indices[pos]);
                        used[f] = in_sa[f] = 1;
                    }
                for (size_t f = 0; f < fam.families.size(); ++f) {
                    const reks::studio::FonFamilies::Family& F = fam.families[f];
                    if (!used[f] || F.cell_n == 0) continue;
                    std::string line;
                    reks::report::append_printf(line, "      %-12s", sa_cassette_.config_label(F.root));
                    for (int a = 0; a < F.cell_n; ++a) {
                        const reks::studio::FonCell& cell = fam.cells[static_cast<size_t>(F.cell_off) + a];
                        reks::report::append_printf(
                            line, "  %s(%s) %s%s", reks::studio::fon_channel_name(cell.gen, s).c_str(),
                            reks::report::orbital_list(sa_cassette_.geminal_orbital_span(cell.g)).c_str(),
                            occ_string(fs, cell.gen, cell.g, cell.c).c_str(), in_sa[f] ? "*" : "");
                    }
                    body += line + "\n";
                }
            }
            if (!body.empty()) {
                std::string head;
                reks::report::append_printf(head, "      %-12s  %s\n", "Family", "FON cells: set(geminal) n_p/n_q");
                const std::string rule = reks::report::fitted_rule(head + body);
                std::string buf;
                reks::report::append_subsection(buf, "FONs per family");
                buf += head + rule + body + rule;
                reks::report::append_legend(
                    buf, "Family = its root configuration; the family's members read these FONs, no other family "
                         "does. * = SA cell, optimized in the SCF.");
                fon_buf += buf;
            }
        }
    }

    {
        const size_t n_pairs = reuse_P && !active_eri_pool_.empty()
                                   ? static_cast<size_t>(active_eri_pool_.n_pairs())
                                   : build_active_eri_pool();
        setup_line("Active-MO ERIs (pq|rs)", std::to_string(n_pairs) + " active MO pairs pq");
    }
    // Releases the SCF JK engine (and its DF integrals) unless SAVE_JK is set, an SI response is
    // requested, a first derivative is ordered or an SI state polarizes the environment.
    if (!options_.get_bool("SAVE_JK") && !si_response_requested() && !response_ordered() && !env_state_mode())
        jk_.reset();
    if (reports(2)) {
        reks::report::append_legend(
            setup_buf, "Spin-string densities = densities of the microstate occupation bitmasks.");
        outfile->Printf("\n  ==> State interaction: setup over the union of the SI cassettes <==\n\n");
        outfile->Printf(setup_buf);
        outfile->Printf(fon_buf);
    }

    const ResponseRequest response_req = parse_response_request();

    if (si_dress_) {
        ScopedTimer _st_dp("REKS: dress_phase");
        heff_phase_.build(si_cassettes_, reel_, active_eri_pool_, scalar_dress() ? dress_e0() : 0.0);
    }
    heff_results_.assign(si_cassettes_.size(), reks::heff::HeffResult{});
    for (size_t k = 0; k < si_cassettes_.size(); ++k) {
        si_results_[k] = reuse_P && static_cast<int>(k) == env_pol_.cassette ? std::move(si_P)
                                                                              : solve_si_cassette(k, response_req);
        if (si_dress_ && si_cassettes_[k].heff_source == reks::studio::HeffSource::Spectral) {
            ScopedTimer _st_hs("REKS: heff_spectral");
            // The window channel is kept when the cassette's response runs: a gradient or coupling under an ordered
            // first derivative, or a relaxed property.
            auto ordered = [k](const auto& lists) { return k < lists.size() && !lists[k].empty(); };
            const bool keep = (response_ordered() && (ordered(response_req.grad_orders) ||
                                                      ordered(response_req.nac_orders))) ||
                              ordered(response_req.prop_orders);
            heff_results_[k] = heff_phase_.spectral(k, si_cassettes_[k], si_results_[k],
                                                    options_.get_double("REKS_GRAD_DEGEN_TOL"), keep);
        }
    }
    heff_phase_.clear();
    env_loop_.current = false;

    si_computed_ = true;

    // Gradient deck: built when SI_REKS_GRAD orders targets or SI_REKS_NAC
    // orders coupling pairs, or SI_REKS_PROPERTY_FOR names states.
    if (si_response_requested() && !si_results_.empty()) {
        const ResponseRequest& req = response_req;
        const bool any_nac = req.any_nac();
        const bool any_prop = req.any_properties();
        bool any = req.any();
        // Gradient catalog probed for the spin manifold of the SA cassette's run sector.
        if (any && !si_grad_catalog_available()) {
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
                catalog_, sa_cassette_, si_cassettes_, si_pools_, si_results_, req.grad_orders,
                req.prop_orders, options_.get_double("REKS_GRAD_DEGEN_TOL"), req.nac_orders, req.order,
                req.polarizer);
            grad_deck_built_ = true;
        }
    }

    _ss_csi.release();
    if (reports(4)) log_post_scf_summary("compute_si");
}

// Sector SI pool: a single cassette is its own union; several are merged, since cross-cassette pairs
// reach geminals no member does. K order is unobservable (the primary K of a geminal is the minimum
// reader).
void REKS::build_si_pools() {
    const int n_run_sectors = static_cast<int>(reel_.fon_state.size());
    si_pools_.assign(n_run_sectors, reks::studio::Cassette{});
    for (int s = 0; s < n_run_sectors; ++s) {
        std::vector<const reks::studio::Cassette*> in_sector;
        for (const reks::studio::Cassette& cassette : si_cassettes_)
            if (cassette.sector() == s) in_sector.push_back(&cassette);
        if (in_sector.size() == 1) {
            si_pools_[s] = *in_sector.front();
        } else if (in_sector.size() > 1) {
            std::vector<int> union_K;
            for (const reks::studio::Cassette* c : in_sector)
                union_K.insert(union_K.end(), c->K_indices.begin(), c->K_indices.end());
            std::sort(union_K.begin(), union_K.end());
            union_K.erase(std::unique(union_K.begin(), union_K.end()), union_K.end());
            timer_on("REKS: make_cassette");
            si_pools_[s] = reks::studio::make_cassette(catalog_sector_view(s), std::move(union_K), {},
                                                       reks::studio::CassetteRole::SI);
            timer_off("REKS: make_cassette");
            si_pools_[s].run_sector = s;
        }
    }
}

// Sorted, deduplicated union of call_sheet_.eri_pairs and, when the SA ran and n_act >= 2, every
// canonical (p < q) active-MO pair; std::set enforces the (k <= l) order compute_active_mo_eri requires.
// Empty union -> empty pool, no JK pass.
size_t REKS::build_active_eri_pool() {
    std::set<std::pair<int, int>> pair_set(call_sheet_.eri_pairs.begin(), call_sheet_.eri_pairs.end());
    const auto& sa_micro = sa_cassette_.microstates();
    const bool sa_ran =
        !sa_micro.empty() && std::abs(reel_.E_L[sa_micro.front()]) >= reks::constants::ENERGY_THRESHOLD;
    const int n_act = static_cast<int>(active_mo_indices_.size());
    if (sa_ran && n_act >= 2)
        for (int p = 0; p < n_act; ++p)
            for (int q = p + 1; q < n_act; ++q) pair_set.emplace(p, q);
    active_eri_pool_ = compute_active_mo_eri(
        active_mo_indices_, std::vector<std::pair<int, int>>(pair_set.begin(), pair_set.end()), &post_scf_times_);
    return pair_set.size();
}

// SI H/S built from the catalog's coupling tables via the cassette's pair rows, then the eigensolve.
reks::SIResult REKS::solve_si_cassette(size_t k, const ResponseRequest& req) {
    const reks::studio::Cassette& cassette = si_cassettes_[k];
    ScopedTimer _st_cse("REKS: compute_SI_energies");
    ScopedStage _ss_cse(reports(4) ? &post_scf_times_ : nullptr, "compute_SI_energies");
    reks::SIHamiltonian H_si;
    reks::BlockedMatrix S_si;
    reks::HamiltonianStats h_stats;
    {
        // selector_packs holds the cassette's sector band of the selector columns, decoded here and
        // released with this scope; serial, timed apart from the parallel H/S build pass below.
        ScopedStage _ss_sp(reports(4) ? &post_scf_times_ : nullptr, "si_selector_packs");
        timer_on("REKS: si_selector_packs");
        const reks::studio::SelectorPacks selector_packs =
            reks::studio::decode_selector_packs(catalog_sector_view(cassette.sector()));
        timer_off("REKS: si_selector_packs");
        _ss_sp.release();
        ScopedStage _ss_bh(reports(4) ? &post_scf_times_ : nullptr, "si_build_hamiltonian_overlap");
        timer_on("REKS: si_build_hamiltonian_overlap");
        reks::si::build_hamiltonian_overlap(reel_, cassette, selector_packs, reel_.E_L, functional_->x_alpha(), H_si,
                                            S_si, &active_eri_pool_);
        timer_off("REKS: si_build_hamiltonian_overlap");
        if (reports(3)) h_stats = reks::si::hamiltonian_stats(cassette, selector_packs);
    }
    if (si_dress_ && cassette.heff_source == reks::studio::HeffSource::Scalar) {
        std::shared_ptr<const reks::Dressing> dressing;
        {
            ScopedTimer _st_db("REKS: dress_cassette");
            dressing = heff_phase_.scalar_operator(k, cassette, H_si.blocks);
        }
        if (dressing) reks::attach_dressing(H_si, std::move(dressing));
    }
    reks::SIResult result = diagonalize_si_cassette(k, std::move(H_si), std::move(S_si), req.rows(k));
    result.stats = h_stats;
    // Above kSIMatrixMaxActive active orbitals the pair slots are kept only for cassettes with ordered
    // response roots and for the SI polarizer's cassette, whose pair loop runs the polarizer walk.
    if (cassette.n_active_orbitals() > reks::kSIMatrixMaxActive && static_cast<int>(k) != env_pol_.cassette &&
        (!si_response_requested() || req.rows(k) == 0))
        result.hamiltonian.release_pairs();
    return result;
}

reks::SIResult REKS::diagonalize_si_cassette(size_t k, reks::SIHamiltonian H, reks::BlockedMatrix S, int rows) {
    ScopedStage _ss_dg(reports(4) ? &post_scf_times_ : nullptr, "si_diagonalize");
    reks::si::SolverChoice solver;
    const std::string mode = options_.get_str("SI_REKS_SOLVER");
    solver.mode = mode == "DIRECT"     ? reks::si::SolverChoice::Mode::Direct
                  : mode == "DAVIDSON" ? reks::si::SolverChoice::Mode::Davidson
                                       : reks::si::SolverChoice::Mode::Auto;
    solver.tol = options_.get_double("SI_REKS_DAVIDSON_R_CONVERGENCE");
    solver.degen_tol = options_.get_double("REKS_GRAD_DEGEN_TOL");
    solver.cassette = static_cast<int>(k);
    if (static_cast<int>(k) == env_pol_.cassette) {
        // The SI polarizer's cassette: every root on the direct path, ghost roots kept with their vectors (the
        // spectral sum of the polarizer response); on the Davidson path P, its degeneracy cluster and the root
        // above, every computed vector, warm start.
        if (!solver.iterative(H.n)) {
            rows = -1;
            solver.keep_ghosts = true;
        } else {
            if (rows != -1) rows = std::max(rows, env_loop_.rows);
            solver.all_vectors = true;
            solver.guess = env_loop_.guess;
            solver.tol = std::max(solver.tol, env_loop_.si_tol);
        }
    }
    const reks::studio::Cassette& cassette = si_cassettes_[k];
    int store = cassette.store_states, print = si_print_states_;
    if (si_dress_ && cassette.heff_source == reks::studio::HeffSource::Spectral) {
        // Spectral cassette: every root and the ghost roots on the direct path; on the Davidson path the window,
        // the edge row k and every computed vector. The stored and printed states are the k dressed ones (-1 = k;
        // k = -1 on the direct path is known after the solve).
        const bool iterative = solver.iterative(H.n);
        const int kw = reks::heff::spectral_roots(cassette, iterative, H.n);
        if (!iterative) {
            rows = -1;
            solver.keep_ghosts = true;
        } else {
            rows = std::max(rows, kw + 1);
            solver.all_vectors = true;
        }
        if (iterative || cassette.heff_roots > 0) {
            store = store < 0 ? kw : std::min(store, kw);
            print = print < 0 ? kw : std::min(print, kw);
        }
    }
    const reks::StateRequest states{store, print, rows};
    return reks::si::diagonalize(std::move(H), std::move(S), options_.get_double("SI_REKS_OVERLAP_CUTOFF"), states,
                                 solver);
}

double REKS::inner_e_convergence() const {
    return env_state_mode() && env_loop_.steps > 0 ? env_loop_.e_conv : options_.get_double("E_CONVERGENCE");
}

double REKS::env_state_catalog_id() const {
    const std::string stem =
        reks::studio::catalog_stem(catalog_.n_electrons(), catalog_.n_active_orbitals(), reks_units_);
    std::uint64_t h = 14695981039346656037ull;
    for (const unsigned char ch : stem) {
        h ^= ch;
        h *= 1099511628211ull;
    }
    return static_cast<double>(h & ((std::uint64_t{1} << 52) - 1));
}

void REKS::guess_env_state(SharedMatrix G, SharedMatrix vec, SharedMatrix meta, bool G_first) {
    env_hot_ = EnvHotStart{};
    env_hot_.G_first = G_first;
    if (!meta || meta->rowspi()[0] * meta->colspi()[0] < 6) return;
    const double* m = meta->pointer(0)[0];
    env_hot_.catalog_id = m[0];
    env_hot_.spin2 = static_cast<int>(std::lround(m[1]));
    env_hot_.cassette = static_cast<int>(std::lround(m[2]));
    env_hot_.input_root = static_cast<int>(std::lround(m[4]));
    env_hot_.root = static_cast<int>(std::lround(m[5]));
    if (G && G->rowspi()[0] == G->colspi()[0] && G->rowspi()[0] > 0) {
        const size_t n2 = static_cast<size_t>(G->rowspi()[0]) * G->colspi()[0];
        env_hot_.G.assign(G->pointer(0)[0], G->pointer(0)[0] + n2);
    }
    if (vec && vec->rowspi()[0] == 2 && vec->colspi()[0] > 0) {
        const int n = vec->colspi()[0];
        env_hot_.c.assign(vec->pointer(0)[0], vec->pointer(0)[0] + n);
        env_hot_.K.resize(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) env_hot_.K[i] = static_cast<int>(std::lround(vec->get(0, 1, i)));
    }
}

std::pair<std::vector<double>, bool> REKS::env_state_first_polarizer() {
    const int na = static_cast<int>(active_mo_indices_.size());
    const EnvHotStart hot = std::move(env_hot_);
    env_hot_ = EnvHotStart{};
    const int c = env_pol_.cassette;
    const reks::studio::Cassette& cas = si_cassettes_[c];
    const int spin2 = cassette_spin2(cas);

    // A transported polarizer is used only for the same catalog, SI cassette (2S, configurations) and input
    // root; c_P comes with its configuration ids, G_P alone selects P by density.
    std::string why;
    if (hot.G.empty())
        why = hot.c.empty() ? "" : "no active density";
    else if (hot.catalog_id != env_state_catalog_id())
        why = "another catalog";
    else if (hot.cassette != c || hot.spin2 != spin2)
        why = "another SI cassette";
    else if (!hot.c.empty() && hot.K != cas.K_indices)
        why = "other configurations in the SI cassette";
    else if (hot.input_root != env_pol_.input_root)
        why = "another input root (" + reks::report::state_label(spin2, hot.input_root) + " saved, " +
              reks::report::state_label(spin2, env_pol_.input_root) + " now)";
    else if (hot.G.size() != static_cast<size_t>(na) * na)
        why = "another active space";
    if (hot.G.empty() || !why.empty()) {
        env_loop_.start_rule = "P selected by energy index (cold start: " +
                               (why.empty() ? std::string("no transported polarizer") : why) + ")";
        if (reports(1) && !why.empty())
            outfile->Printf("  REKS environment: transported SI-state polarizer not used (%s); first polarizer "
                            "D_SA, P selected by energy index.\n",
                            why.c_str());
        return {sa_polarizer_block(), true};
    }
    env_loop_.rho_P = reks::factored_polarizer(Ca_, Ncore_, na, hot.G);
    env_pol_.root = hot.root;
    if (!hot.c.empty()) {
        env_loop_.hot = true;
        env_loop_.c_P = hot.c;
        env_loop_.start_rule = "P selected by overlap with the transported SI vector";
    } else {
        env_loop_.hot_density = true;
        env_loop_.start_rule = "P selected by density, min |rho_J - rho_P,old| (SI vector not transported)";
    }
    if (reports(1))
        outfile->Printf("  REKS environment: hot start (saved energy index %s), first polarizer %s; %s.\n",
                        reks::report::state_label(spin2, hot.root).c_str(),
                        hot.G_first ? "2 D_core + C_act G_P C_act^T from the transported G_P" : "D_SA",
                        env_loop_.start_rule.c_str());
    if (!hot.G_first) return {sa_polarizer_block(), true};
    return {hot.G, false};
}

void REKS::publish_env_state() {
    if (!env_state_mode() || env_loop_.steps == 0 || env_loop_.c_P.empty()) return;
    const int c = env_pol_.cassette;
    const reks::studio::Cassette& cas = si_cassettes_[c];
    const int na = static_cast<int>(active_mo_indices_.size());
    const int n = static_cast<int>(env_loop_.c_P.size());

    // G_P on the active orbitals of Ca_: C_act^T S rho_P S C_act, rho_P = C_p W C_p^T of the last step;
    // A = C_p^T S C_act, G = A^T W A.
    const reks::FactoredDensity& rho = env_loop_.rho_P;
    const int np = rho.C_p->colspi()[0];
    auto SC = linalg::doublet(S_, reks::pop::column_block(*Ca_, Ncore_, na), false, false);
    auto A = linalg::doublet(rho.C_p, SC, true, false);
    auto Wm = std::make_shared<Matrix>("W", np, np);
    std::copy(rho.W.begin(), rho.W.end(), Wm->pointer(0)[0]);
    auto G = linalg::triplet(A, Wm, A, true, false, false);
    G->set_name("REKS ENV STATE ACTIVE DENSITY");
    set_array_variable("REKS ENV STATE ACTIVE DENSITY", G);

    auto vec = std::make_shared<Matrix>("REKS ENV STATE VECTOR", 2, n);
    for (int i = 0; i < n; ++i) {
        vec->set(0, 0, i, env_loop_.c_P[i]);
        vec->set(0, 1, i, static_cast<double>(cas.K_indices[i]));
    }
    set_array_variable("REKS ENV STATE VECTOR", vec);

    auto meta = std::make_shared<Matrix>("REKS ENV STATE META", 1, 6);
    const double fields[6] = {env_state_catalog_id(), static_cast<double>(cassette_spin2(cas)),
                              static_cast<double>(c), static_cast<double>(n),
                              static_cast<double>(env_pol_.input_root), static_cast<double>(env_pol_.root)};
    for (int k = 0; k < 6; ++k) meta->set(0, 0, k, fields[k]);
    set_array_variable("REKS ENV STATE META", meta);
    publish_env_state_roots();
}

void REKS::publish_env_state_roots() {
    set_scalar_variable("REKS ENV STATE INPUT ROOT", static_cast<double>(env_pol_.input_root));
    set_scalar_variable("REKS ENV STATE ROOT", static_cast<double>(env_pol_.root));
}

std::tuple<bool, double, double> REKS::env_state_step(bool inner_converged) {
    const double e_full = options_.get_double("E_CONVERGENCE");
    const double d_full = options_.get_double("D_CONVERGENCE");
    if (!env_state_mode()) return {false, e_full, d_full};
    const int c = env_pol_.cassette;
    const reks::studio::Cassette& cas = si_cassettes_[c];
    const int spin2 = cassette_spin2(cas);
    const int pass_iters = iteration_ - env_loop_.iter_mark;
    env_loop_.iter_mark = iteration_;
    auto publish = [&]() {
        set_scalar_variable("REKS ENV STATE MACRO ITERATIONS", static_cast<double>(env_loop_.passes));
        publish_env_state_roots();
    };
    if (reports(1) && env_loop_.steps == 0)
        outfile->Printf("\n  ==> REKS environment polarized by SI state %s (cassette %d) <==\n\n",
                        reks::report::state_label(spin2, env_pol_.input_root).c_str(), c);
    if (!inner_converged) {
        if (reports(1))
            outfile->Printf("  @REKS-ENV pass %2d: %d inner iterations, not converged; the macro-iteration ends "
                            "at the frozen polarizer of that pass.\n\n",
                            env_loop_.passes, pass_iters);
        env_loop_.si_tol = 0.0;
        publish();
        return {false, e_full, d_full};
    }
    ScopedTimer _st("REKS: env_state_step");

    // State of record: the Fock-snapshot orbitals of the last frame, as finalize re-anchors them.
    const SharedMatrix& C_rec = reel_.Ca_fock_transform;
    if (!call_sheet_.sa_referenced_bitmask.empty())
        reks::scf::build_base_densities(sa_cassette_, call_sheet_.sa_referenced_bitmask, reel_, Ncore_,
                                        active_mo_indices_, C_rec, h_eff());

    // P's sector at the record: SI-only microstates, their Focks and energies, the sector's FONs relaxed
    // from the layers of the previous step, the active ERIs, the SI of P's cassette.
    const int s = cas.sector();
    if (si_pools_.empty()) build_si_pools();
    if (!call_sheet_.si_only_bitmask.empty())
        reks::scf::build_base_densities(sa_cassette_, call_sheet_.si_only_bitmask, reel_, Ncore_, active_mo_indices_,
                                        C_rec, h_eff());
    std::vector<const reks::studio::Cassette*> sector_cassettes;
    for (const reks::studio::Cassette& cc : si_cassettes_)
        if (cc.sector() == s) sector_cassettes.push_back(&cc);
    reks::scf::fill_missing_si_focks(reel_, sa_cassette_, sector_cassettes, Ncore_, *functional_, ms_xc_.get(), C_rec,
                                     active_mo_indices_, *jk_, h_eff());
    for (const reks::studio::Cassette* cc : sector_cassettes)
        reks::scf::build_si_microstate_focks(reel_, *cc, sa_cassette_, microstate_energy_constant(),
                                             functional_->needs_xc(), reel_.E_L);
    env_loop_.relax = reks::fon_relax::optimize(si_pools_[s], sa_cassette_, s, reel_.fon_state[s], reel_.E_L,
                                                si_fon_bound_margin_);
    reel_.fon_state[s].layers = env_loop_.relax.layers;
    // The relaxed SI-only geminals survive the swap of the staged FONs at the head of the next pass.
    if (staged_ && s < static_cast<int>(stage_fons_.size()))
        for (int gen = 0; gen < reks::studio::kMaxGen; ++gen)
            for (int g : env_loop_.relax.convergence[gen].geminals)
                stage_fons_[s].layers[gen][g] = reel_.fon_state[s].layers[gen][g];
    build_active_eri_pool();
    const ResponseRequest req = parse_response_request();
    const reks::SIResult& sir = env_loop_.si;
    auto vec = [&](int K) { return sir.coeffs.data() + static_cast<size_t>(K) * sir.n_states; };
    // Candidates of P: the physical roots with a vector.
    auto n_cand = [&]() { return std::min(sir.n_physical, sir.n_vec); };

    // Polarizer walk of root K: G_K (active block of rho_K = dE_K/dh).
    const reks::studio::SelectorPacks packs = reks::studio::decode_selector_packs(catalog_sector_view(s));
    const int na = static_cast<int>(active_mo_indices_.size());
    auto walk = [&](int K) {
        const reks::si::PolarizerTables tab =
            reks::si::polarizer_walk(reel_, cas, packs, sa_cassette_, sir.hamiltonian, functional_->x_alpha(), vec(K));
        return tab.active_block(tab.g);
    };
    // max_K |c_old^T S c_K| over the candidates; K_best = its root.
    auto max_overlap = [&](int& K_best) {
        const int n = sir.n_states;
        std::vector<double> Sc(static_cast<size_t>(n), 0.0);
        sir.overlap.multiply(env_loop_.c_P.data(), Sc.data(), n);
        double best = -1.0;
        for (int K = 0; K < n_cand(); ++K) {
            const double ov = std::fabs(C_DDOT(n, Sc.data(), 1, const_cast<double*>(vec(K)), 1));
            if (ov > best) {
                best = ov;
                K_best = K;
            }
        }
        return best;
    };
    // Eigensolve of P's cassette again from its H and S (Davidson path: env_loop_.rows roots from the
    // current vectors).
    auto resolve = [&]() {
        env_loop_.guess = sir.coeffs;
        const reks::HamiltonianStats stats = sir.stats;
        env_loop_.si = diagonalize_si_cassette(static_cast<size_t>(c), std::move(env_loop_.si.hamiltonian),
                                               std::move(env_loop_.si.overlap), req.rows(static_cast<size_t>(c)));
        env_loop_.si.stats = stats;
    };

    // Root of P: the input root by energy at the cold step; afterwards, and at the first step of a hot start
    // (c_old, rho_P the transported ones), the root of maximum |c_old^T S c_J| over the physical roots
    // (Davidson path: while that maximum is below kFollowOverlapMin and roots above the computed ones exist,
    // the computed root count doubles); after a relabelling of the configurations, and at the first step of a
    // hot start without c_P, the root whose rho_J is nearest to the last (transported) rho_P among the roots
    // nearest in energy to the last E_P (all physical roots at the first step).
    // residual = max|rho_P - D_pol| (AO) of the frozen polarizer of the pass.
    int J = env_pol_.input_root;
    double overlap = -1.0;
    double residual = 0.0;
    std::string event;
    std::vector<double> G_P;
    auto evaluate = [&]() {
        J = env_pol_.input_root;
        overlap = -1.0;
        event.clear();
        G_P.clear();
        if (env_loop_.steps == 0 && !env_loop_.hot && !env_loop_.hot_density) {
            if (J >= n_cand())
                throw PSIEXCEPTION("SI_REKS_ENV_STATE: root " + std::to_string(J) + " of SI cassette " +
                                   std::to_string(c) + " is not a physical state of this run: " +
                                   std::to_string(sir.n_physical) + " physical roots (rank of S " +
                                   std::to_string(sir.s_rank) + ", " + std::to_string(sir.n_ghost) + " ghost roots).");
        } else if (!env_loop_.labels_changed && !env_loop_.hot_density) {
            overlap = max_overlap(J);
            int n_ext = 0;
            while (sir.iterative && overlap < kFollowOverlapMin &&
                   sir.n_physical == static_cast<int>(sir.energies.size()) &&
                   static_cast<int>(sir.energies.size()) < sir.s_rank) {
                env_loop_.rows = std::min(sir.s_rank, 2 * static_cast<int>(sir.energies.size()));
                resolve();
                overlap = max_overlap(J);
                ++n_ext;
            }
            if (n_ext > 0)
                reks::report::append_printf(event, "Davidson roots of P's cassette extended %d time(s) to %d: "
                                            "max overlap %.6f",
                                            n_ext, static_cast<int>(sir.energies.size()), overlap);
        } else {
            std::vector<int> cand(static_cast<size_t>(n_cand()));
            std::iota(cand.begin(), cand.end(), 0);
            if (env_loop_.steps > 0) {
                std::sort(cand.begin(), cand.end(), [&](int x, int y) {
                    return std::fabs(sir.energies[x] - env_loop_.E_P) < std::fabs(sir.energies[y] - env_loop_.E_P);
                });
                cand.resize(std::min<size_t>(cand.size(), kLabelCandidates));
            }
            const double old2 = env_loop_.rho_P.dot(env_loop_.rho_P);
            double best = std::numeric_limits<double>::max();
            for (int K : cand) {
                std::vector<double> G = walk(K);
                const reks::FactoredDensity X = reks::factored_polarizer(C_rec, Ncore_, na, G);
                const double d2 = X.dot(X) - 2.0 * X.dot(env_loop_.rho_P) + old2;
                if (d2 < best) {
                    best = d2;
                    J = K;
                    G_P = std::move(G);
                }
            }
            reks::report::append_printf(event, "%s: root chosen by |rho_J - rho_P| = %.2e",
                                        env_loop_.labels_changed ? "configurations relabelled"
                                                                 : "transported polarizer without SI vector",
                                        std::sqrt(std::max(best, 0.0)));
        }
        if (G_P.empty()) G_P = walk(J);
        const SharedMatrix rho_P = reks::polarizer_density(C_rec, Ncore_, na, G_P);
        rho_P->subtract(env_state_density_.D);
        residual = rho_P->absmax();
    };
    // Davidson path: the cold step asks for the input root and the root above; P's cassette converges to
    // kInnerFactor x the last outer residual (never below SI_REKS_DAVIDSON_R_CONVERGENCE), and a step that
    // meets the outer stop at a looser tolerance is evaluated again at SI_REKS_DAVIDSON_R_CONVERGENCE.
    if (env_loop_.steps == 0) env_loop_.rows = std::max(env_pol_.input_root, env_pol_.root) + 2;
    env_loop_.si_tol = env_loop_.steps > 0 ? kInnerFactor * env_loop_.residual : 0.0;
    env_loop_.si = solve_si_cassette(static_cast<size_t>(c), req);
    evaluate();
    const bool have_dE = env_loop_.steps > 0;
    auto outer_converged = [&]() {
        return have_dE && residual < d_full && std::fabs(sir.energies[J] - env_loop_.E_P) < e_full;
    };
    if (sir.iterative && outer_converged() &&
        env_loop_.si_tol > options_.get_double("SI_REKS_DAVIDSON_R_CONVERGENCE")) {
        env_loop_.si_tol = 0.0;
        resolve();
        evaluate();
    }
    const double E_P = sir.energies[J];
    const double dE = have_dE ? E_P - env_loop_.E_P : 0.0;
    if (env_loop_.steps == 0)
        reks::report::append_printf(event, "%s%s; energy index %d (saved %d), input root %d",
                                    event.empty() ? "" : "; ", env_loop_.start_rule.c_str(), J, env_pol_.root,
                                    env_pol_.input_root);
    else if (J != env_pol_.root && env_loop_.steps > 0)
        reks::report::append_printf(event, "%senergy index of the polarizer %d -> %d", event.empty() ? "" : "; ",
                                    env_pol_.root, J);
    env_pol_.root = J;
    double gap = std::numeric_limits<double>::infinity();
    if (J > 0) gap = std::min(gap, E_P - sir.energies[J - 1]);
    if (J + 1 < n_cand()) gap = std::min(gap, sir.energies[J + 1] - E_P);

    // Davidson rows of the next step: P, the roots above P within REKS_GRAD_DEGEN_TOL of their neighbour
    // (P's cluster) and the root above the cluster.
    if (sir.iterative) {
        const double degen_tol = options_.get_double("REKS_GRAD_DEGEN_TOL");
        int top = J;
        while (top + 1 < n_cand() && sir.energies[top + 1] - sir.energies[top] <= degen_tol) ++top;
        env_loop_.rows = top + 2;
        env_loop_.guess = sir.coeffs;
    }
    ++env_loop_.steps;
    env_loop_.E_P = E_P;
    env_loop_.residual = residual;
    env_loop_.c_P.assign(vec(J), vec(J) + sir.n_states);
    env_loop_.rho_P = reks::factored_polarizer(C_rec, Ncore_, na, G_P);
    env_loop_.labels_changed = false;
    env_loop_.hot = false;
    env_loop_.hot_density = false;
    // Every pass after the first runs at kInnerFactor E_CONVERGENCE and kInnerFactor min(D_CONVERGENCE,
    // E_CONVERGENCE): E_P is not variational in the orbitals, its error is linear in the orbital error.
    const bool stop = have_dE && residual < d_full && std::fabs(dE) < e_full;
    const double e_in = kInnerFactor * e_full;
    const double d_in = kInnerFactor * std::min(d_full, e_full);
    if (reports(1)) {
        std::string row;
        reks::report::append_printf(row, "  @REKS-ENV pass %2d: %4d inner iterations at %.0e/%.0e   E(%s) = %20.12f",
                                    env_loop_.passes, pass_iters, env_loop_.e_conv, env_loop_.d_conv,
                                    reks::report::state_label(spin2, J).c_str(), E_P);
        if (have_dE)
            reks::report::append_printf(row, "   dE = %10.3e", dE);
        else
            row += "   dE = ----------";
        reks::report::append_printf(row, "   max|rho_P - D_pol| = %9.3e", residual);
        if (overlap >= 0.0) reks::report::append_printf(row, "   overlap %.6f", overlap);
        if (std::isfinite(gap)) reks::report::append_printf(row, "   gap %.3e", gap);
        outfile->Printf("%s\n", row.c_str());
        if (!event.empty()) outfile->Printf("      %s\n", event.c_str());
    }

    if (stop) {
        // P's SI result and P's sector FONs are those of the state of record; the frozen D_pol stays
        // the polarizer of H_env_ and the SI energies; G_P is its active block on the record orbitals.
        env_state_density_.G = std::move(G_P);
        env_state_density_.diagonal = false;
        env_loop_.current = true;
        if (reports(1))
            outfile->Printf("\n  REKS environment polarized by %s: converged in %d macro iterations (%d inner "
                            "iterations).\n\n",
                            reks::report::state_label(spin2, J).c_str(), env_loop_.passes, iteration_);
        publish();
        return {false, e_full, d_full};
    }

    // Next polarizer: the outer DIIS of D = rho_P(D), frozen over the next pass.
    env_loop_.si = reks::SIResult{};
    env_state_density_.D = env_loop_.diis->push(env_loop_.rho_P);
    if (reports(2))
        outfile->Printf("      next polarizer: outer DIIS over %d pair(s), |c|^2 = %.3e; next pass at %.0e/%.0e\n",
                        env_loop_.diis->n_pairs(), env_loop_.diis->coeff_norm_sq(), e_in, d_in);
    env_state_density_.G = std::move(G_P);
    env_state_density_.diagonal = false;
    build_environment(env_state_density_.D);
    fock_definition_changed();
    if (trah_) trah_->reset_history();
    root_sign_change_iter_ = -1;
    if (gvb_) gvb_->set_gate_convergence(e_in, d_in);
    env_loop_.e_conv = e_in;
    env_loop_.d_conv = d_in;
    env_loop_.current = false;
    ++env_loop_.passes;
    return {true, e_in, d_in};
}

namespace {

// Two-electron nuclear-sweep entries of one response column (Z, carriers)
// over the rotation space (a state column, a transition column, or a NAC
// residual column), times the column's sign `scale`.
// Channels (D)+(E), factored per (microstate L, spin): with Zt the
// antisymmetric MO matrix of Z and N^s_L the occupation vector of L (core 1,
// active from the microstate, virtual 0), the bilinear density is
//   R^s_L = scale Ca [C^SA_L Zt o (N^s_v - N^s_u) + carrier aggregate] Ca^T
//         = C^SA_L (CZ N^s_L Ca^T + transpose) + Ca_act A^{L,s} Ca_act^T,  CZ = scale Ca Zt,
// carried as one ResponseColumn {w = C^SA, CY_occ = CZ over the occupied
// window, carriers A = scale x aggregate}. Channel (F): the K2c cross-Coulomb
// pair-density bilinears of scale x the ERI weight tensor as one tile over the
// active window.
void pack_two_electron_entries(
    const SharedMatrix& Ca, const std::vector<double>& C_sa,
    const reks::cpreks::RotationSpace& rot, const std::vector<double>& Z,
    const reks::cpreks::CarrierAggregates& carriers, double scale,
    const reks::studio::Cassette& sa_cassette, int Ncore,
    const std::vector<int>& active_mo_indices, const char* rt_name,
    reks::xc::ResponseColumn& resp, SharedMatrix& tile_W) {
    const int nmo = Ca->colspi()[0];
    const int nso = Ca->rowspi()[0];
    const int n_active = static_cast<int>(active_mo_indices.size());
    const int n_p = Ncore + n_active;
    const size_t na2 = static_cast<size_t>(n_active) * n_active;
    for (int i = 0; i < n_active; ++i)
        if (active_mo_indices[i] != Ncore + i)
            throw PSIEXCEPTION("pack_two_electron_entries: active orbitals must be the "
                               "contiguous window [Ncore, Ncore + n_active).");
    if (carriers.n_active != 0 && carriers.n_active != n_active)
        throw PSIEXCEPTION("pack_two_electron_entries: carrier aggregates are not over the "
                           "active window.");

    auto Zt = std::make_shared<Matrix>("Zt", nmo, nmo);
    double** Zp = Zt->pointer(0);
    for (int r = 0; r < rot.n(); ++r) {
        const auto& pq = rot.pairs[r];
        Zp[pq.first][pq.second] = Z[r];
        Zp[pq.second][pq.first] = -Z[r];
    }

    // w[L] = C^SA_L; CY_occ = CZ = scale Ca Zt over the occupied window (dropped if all w = 0);
    // carriers: the aggregates scaled by 0.5 scale.
    resp.w.assign(C_sa.size(), 0.0);
    bool any_w = false;
    for (int L : sa_cassette.microstates()) {
        resp.w[L] = C_sa[L];
        any_w = any_w || C_sa[L] != 0.0;
    }
    if (any_w) {
        resp.CY_occ = std::make_shared<Matrix>(std::string(rt_name) + " CZ_occ", nso, n_p);
        C_DGEMM('N', 'N', nso, n_p, nmo, scale, Ca->pointer(0)[0], nmo, Zp[0], nmo, 0.0,
                resp.CY_occ->pointer(0)[0], n_p);
    } else {
        resp.w.clear();
        resp.CY_occ.reset();
    }
    resp.carriers.clear();
    for (const auto& fc : carriers.fock) {
        reks::xc::ResponseColumn::Carrier car = fc;
        for (size_t k = 0; k < na2; ++k) car.A[k] *= 0.5 * scale;
        resp.carriers.push_back(std::move(car));
    }

    // Channel (F): tile = raw ERI weight tensor, na2 x na2.
    tile_W.reset();
    if (carriers.any_eri()) {
        tile_W = std::make_shared<Matrix>(std::string(rt_name) + " K2c W", static_cast<int>(na2),
                                          static_cast<int>(na2));
        std::copy(carriers.eri_W.begin(), carriers.eri_W.end(), tile_W->pointer(0)[0]);
        tile_W->scale(scale);
    }
}

}  // namespace

std::vector<std::array<std::string, 4>> REKS::molden_kinds() const {
    std::vector<std::array<std::string, 4>> kinds;
    for (const auto& m : reks::analysis::molden_names())
        if (molden_for_[m.kind]) kinds.push_back({m.file, m.name, m.label, m.needs});
    return kinds;
}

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
    if (std::any_of(sa_cassette_.geminal_hole.begin(), sa_cassette_.geminal_hole.end(),
                    [](std::int8_t h) { return h != 0; }))
        refs.emplace_back("Hole geminal (2K-2, K)", "Filatov, M. WIREs Comput. Mol. Sci. 2015, 5, 146.");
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
    namespace rp = reks::properties;
    auto printed = [&](rp::PrintedAnalysis a) { return printed_analysis_[a]; };
    if (printed(rp::kPrintedChirgwinCoulson))
        analysis.emplace_back("Chirgwin-Coulson weights",
                              "Chirgwin, B. H.; Coulson, C. A. Proc. R. Soc. London, Ser. A 1950, "
                              "201, 196.");
    if (printed(rp::kPrintedMayer))
        analysis.emplace_back("Mayer bond index", "Mayer, I. Chem. Phys. Lett. 1983, 97, 270.");
    if (printed(rp::kPrintedWiberg))
        analysis.emplace_back("Wiberg bond index", "Wiberg, K. B. Tetrahedron 1968, 24, 1083.");
    if (printed(rp::kPrintedRadical)) {
        analysis.emplace_back("N_D", "Takatsuka, K.; Fueno, T.; Yamaguchi, K. Theor. Chim. Acta "
                                     "1978, 48, 175.");
        analysis.emplace_back("N_U, N_U,nl", "Head-Gordon, M. Chem. Phys. Lett. 2003, 372, 508.");
    }
    if (printed(rp::kPrintedNto))
        analysis.emplace_back("Natural transition orbitals",
                              "Martin, R. L. J. Chem. Phys. 2003, 118, 4775.");
    if (printed(rp::kPrintedExciton)) {
        analysis.emplace_back("Exciton descriptors",
                              "Plasser, F.; Wormit, M.; Dreuw, A. J. Chem. Phys. 2014, 141, 024106.");
        analysis.emplace_back("", "Bappler, S. A.; Plasser, F.; Wormit, M.; Dreuw, A. Phys. Rev. A "
                                  "2014, 90, 052521.");
    }
    if (printed(rp::kPrintedFragmentCt)) {
        analysis.emplace_back("Fragment CT descriptors",
                              "Plasser, F.; Lischka, H. J. Chem. Theory Comput. 2012, 8, 2777.");
        analysis.emplace_back("", "Plasser, F. J. Chem. Phys. 2020, 152, 084108.");
    }
    if (printed(rp::kPrintedFcd))
        analysis.emplace_back("FCD", "Voityuk, A. A.; Rosch, N. J. Chem. Phys. 2002, 117, 5607.");
    if (printed(rp::kPrintedFed))
        analysis.emplace_back("FED", "Hsu, C.-P.; You, Z.-Q.; Chen, H.-C. J. Phys. Chem. C 2008, "
                                     "112, 1204.");
    if (printed(rp::kPrintedFsd))
        analysis.emplace_back("FSD", "You, Z.-Q.; Hsu, C.-P. J. Chem. Phys. 2010, 133, 074105.");
    if (printed(rp::kPrintedEkt)) {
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

std::string REKS::target_scf_error_report(const reks::studio::grad::GradDeck& deck,
                                          const std::vector<double>& error, double g_rms) const {
    auto err = [](double x_eh) {
        if (std::abs(x_eh) < 5e-16) return std::string("0.00e+00");
        std::string s;
        reks::report::append_printf(s, "%+.2e", x_eh * pc_hartree2ev);
        return s;
    };
    auto error_of = [&](int cassette, int root) {
        for (size_t t = 0; t < deck.targets.size(); ++t)
            if (deck.targets[t].cassette == cassette && deck.targets[t].root == root) return error[t];
        return 0.0;
    };
    // Header, rule, rows, rule; rules as wide as the widest line.
    auto append_table = [](std::string& buf, const std::string& head, const std::string& rows) {
        const std::string rule = reks::report::fitted_rule(head + rows);
        buf += head + rule + rows + rule;
    };
    std::string buf = "\n  ==> CP-REKS: SCF convergence error of the target energies <==\n\n";
    std::string head, rows;
    reks::report::append_printf(head, "      %-10s%8s%16s\n", "State", "Cassette", "E error [eV]");
    for (size_t t = 0; t < deck.targets.size(); ++t) {
        const auto& tg = deck.targets[t];
        reks::report::append_printf(
            rows, "      %-10s%8d%16s\n",
            reks::report::state_label(cassette_spin2(si_cassettes_[tg.cassette]), tg.root, tg.cassette).c_str(),
            tg.cassette, err(error[t]).c_str());
    }
    append_table(buf, head, rows);
    if (!deck.nac_pairs.empty()) {
        std::string pair_head, pair_rows;
        reks::report::append_printf(pair_head, "      %-10s%8s%12s%18s\n", "Pair", "Cassette", "Gap [eV]",
                                    "Gap error [eV]");
        for (const auto& pr : deck.nac_pairs)
            reks::report::append_printf(
                pair_rows, "      %-10s%8d%12.3f%18s\n",
                reks::report::nac_label(cassette_spin2(si_cassettes_[pr.cassette]), pr.I, pr.J, pr.cassette).c_str(),
                pr.cassette, (pr.E_J - pr.E_I) * pc_hartree2ev,
                err(error_of(pr.cassette, pr.J) - error_of(pr.cassette, pr.I)).c_str());
        buf.push_back('\n');
        append_table(buf, pair_head, pair_rows);
    }
    std::string legend;
    reks::report::append_printf(legend,
                                "E error = E - E(stationary SA-REKS orbitals) = -Z.g to first order; Z: CP-REKS "
                                "solution of the state,\ng: SA-REKS orbital gradient at the returned orbitals, "
                                "|g|_F/nmo = %.1e.",
                                g_rms);
    if (!deck.nac_pairs.empty()) legend += "\nGap error of pair I/J = E error(J) - E error(I).";
    reks::report::append_legend(buf, legend);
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

    // (ij|kl) tiles; keys are a superset of call_sheet_.eri_pairs.
    const reks::ActiveEriTiles& eri_pool = active_eri_pool_;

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

    // Environment terms: the kernel of every SA FON variable of the deck, before the FON block
    // (its curvature K_nn enters the classification of the variables and H_nn). SI-state polarizer:
    // the frame alone; the FON curvatures are those at frozen V, the kernel enters through the
    // polarizer fold.
    std::unique_ptr<reks::cpreks::EnvKernel> env_kernel;
    const bool state_pol = env_state_mode();
    if (!environment_.empty()) {
        ScopedStage _ss_gek(stage_bucket(), "grad_env_kernel");
        env_kernel = std::make_unique<reks::cpreks::EnvKernel>();
        if (state_pol)
            env_kernel->frame = environment_frame();
        else
            *env_kernel = reks::cpreks::build_env_kernel(environment_frame(), deck, sa_cassette_, reel_.fon_state);
    }

    ScopedStage _ss_gfs(stage_bucket(), "grad_fon_system");
    ScopedStage _ss_gfj(stage_bucket(), "grad_fon_jacobian");
    const auto fsys = reks::cpreks::build_fon_system(
        deck, sa_cassette_, si_pools_, reel_.fon_state, reel_.E_L, reks_fon_lower_,
        fon_bound_margin_, si_fon_bound_margin_, state_pol ? nullptr : env_kernel.get());
    _ss_gfj.release();
    const auto pol = reks::scf::fock_exchange_policy(reel_, *functional_, *jk_);
    const SharedMatrix& Ca = reel_.Ca_fock_transform;
    const int nmo = Ca->colspi()[0];
    const int n_active = static_cast<int>(active_mo_indices_.size());
    const auto rot =
        reks::cpreks::make_rotation_space(nmo, Ncore_, active_mo_indices_);

    // Residual-NAC sources per coupling pair: the antisymmetric block M of the
    // ordered adiabatic transition RDM (orbital channel) and the FON weight w over
    // every FON variable, SA then relax (FON channel).
    std::vector<std::vector<double>> pair_M_active;
    std::vector<std::vector<double>> pair_w;
    pair_M_active.reserve(deck.nac_pairs.size());
    pair_w.reserve(deck.nac_pairs.size());
    if (!deck.nac_pairs.empty()) {
        ScopedStage _ss_grf(stage_bucket(), "grad_residual_fon");
        std::vector<reks::cpreks::FonVar> fon_vars = fsys.sa;
        fon_vars.insert(fon_vars.end(), fsys.relax.begin(), fsys.relax.end());
        // Adiabatic 1-RDM of each NAC cassette over the states its pairs reach; the stored
        // rho_adiab is reused when its n_prop covers them.
        std::vector<int> need(si_cassettes_.size(), 0);
        for (const auto& pr : deck.nac_pairs)
            need[pr.cassette] = std::max({need[pr.cassette], pr.I + 1, pr.J + 1});
        std::vector<std::vector<double>> adiab(si_cassettes_.size());
        std::vector<int> stride(si_cassettes_.size(), 0);
        std::vector<reks::cpreks::ResidualFonTable> fon_table(si_cassettes_.size());
        for (size_t ce = 0; ce < si_cassettes_.size(); ++ce) {
            if (need[ce] == 0) continue;
            const auto& sir = si_results_[ce];
            fon_table[ce] = reks::cpreks::residual_fon_table(
                si_cassettes_[ce], reel_.fon_state[si_cassettes_[ce].sector()], fon_vars);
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
            pair_w.push_back(reks::cpreks::residual_fon_weight(fon_table[ce], sir, pr.I, pr.J));
        }
    }

    // MO-basis Fock cache; the AO Fock-build workspace is released once it is built.
    ScopedStage _ss_gfc(stage_bucket(), "grad_fock_book");
    reks::cpreks::FockCacheMO cache =
        reks::cpreks::build_fock_cache_mo(reel_, h_eff(), pol, Ncore_);
    reks::studio::release_fock_workspace(reel_);
    _ss_gfc.release();

    // Dressing (SI_REKS_DH): per dressed SI cassette the response folds of its solve-deck targets in deck order,
    // the E0 = E_PPS terms of the Scalar cassettes, and the composite targets of the Spectral ones.
    reks::heff::Adjoint dress_adj(si_cassettes_.size());
    const bool scalar = scalar_dress();
    if (si_dress_) {
        ScopedStage _ss_gdr(stage_bucket(), "grad_dress_response");
        dress_adj = reks::heff::adjoint(solve_deck, si_results_, heff_results_, fsys, sa_cassette_,
                                        scalar ? dress_pps_config() : -1, reel_,
                                        options_.get_double("SI_REKS_DAVIDSON_R_CONVERGENCE"),
                                        options_.get_double("REKS_GRAD_DEGEN_TOL"));
    }
    const std::vector<const reks::DressResponse*>& dress_of = dress_adj.of;
    const reks::cpreks::DressE0* dress_e0_ptr = scalar ? &dress_adj.e0 : nullptr;

    // The FON side of every solve column's RHS: Y, the relax multipliers y1 and the
    // relax forcing of Y's SA block. A residual column's Y is -w.
    ScopedStage _ss_gay(stage_bucket(), "grad_assemble_Y");
    for (auto& w : pair_w)
        for (double& y : w) y = -y;
    const std::vector<double> dG_sa = reks::cpreks::relax_sa_rows(fsys, si_pools_, reel_);
    auto fon_rhs = reks::cpreks::assemble_fon_rhs(
        solve_deck, fsys, si_cassettes_, si_results_, sa_cassette_, dG_sa, reel_,
        eri_pool, functional_->x_alpha(), std::move(pair_w), &dress_of, dress_e0_ptr);
    _ss_gay.release();

    // SI-state polarizer P: the final walk, the span kernel images, Lambda0 and the fold deck.
    reks::cpreks::PolarizerFoldInput fold_in;
    if (state_pol) {
        ScopedStage _ss_gpf(stage_bucket(), "grad_polarizer_setup");
        const int cP = env_pol_.cassette;
        fold_in = reks::cpreks::polarizer_setup(
            solve_deck, cP, env_pol_.root, fsys, rot, si_cassettes_[cP], sa_cassette_, si_pools_, dG_sa, si_results_[cP],
            reel_,
            env_kernel->frame, cache, pol, Ncore_, active_mo_indices_, eri_pool, functional_->x_alpha(),
            options_.get_double("SI_REKS_DAVIDSON_R_CONVERGENCE"), options_.get_double("REKS_GRAD_DEGEN_TOL"));
    }
    reks::studio::release_fock_act(reel_);

    // Every weighted Fock of the response is a class-row pattern over the global
    // L space; the target patterns come from the solve-deck X assemblies (y1
    // relax fold included).
    std::vector<reks::cpreks::XResult> xrs(solve_deck.targets.size() + pair_M_active.size());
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
                si_results_[ce], reel_, cache, pol, Ncore_, active_mo_indices_, functional_->x_alpha(), nullptr,
                dress_of[ce], dress_e0_ptr);
            for (size_t k = 0; k < targets_of[ce].size(); ++k)
                xrs[targets_of[ce][k]] = std::move(xs[k]);
        }
        for (size_t p = 0; p < pair_M_active.size(); ++p)
            xrs[solve_deck.targets.size() + p] = reks::cpreks::residual_source(
                rot, nmo, Ncore_, active_mo_indices_, pair_M_active[p], sa_cassette_.n_total_microstates());
    }
    // The dressing folds and the composite targets' slot rows and rank-deficient factors are read only by the Y and X
    // assemblies.
    std::vector<reks::DressResponse>().swap(dress_adj.resp);
    for (auto& tg : solve_deck.targets) {
        tg.slot_u.reset();
        std::vector<double>().swap(tg.slot_h);
        std::vector<double>().swap(tg.slot_s);
        tg.rd.reset();
        tg.n_slot = 0;
    }
    // Frees the SI pair slots.
    for (size_t k = 0; k < si_results_.size(); ++k)
        if (si_cassettes_[k].n_active_orbitals() > reks::kSIMatrixMaxActive)
            si_results_[k].hamiltonian.release_pairs();
    _ss_gxd.release();
    ScopedStage _ss_gfb(stage_bucket(), "grad_fock_book");
    reks::cpreks::FockPatternBook book = reks::cpreks::build_fock_patterns(
        fsys, sa_cassette_, si_pools_, reel_, xrs, fon_rhs, fold_in.columns, fold_in.y1);
    _ss_gfb.release();

    // XC part: one pattern sweep over every microstate a pattern weights or a target's
    // carriers name gives the (1 + n_active) full AO XC matrices of the SA pattern, the
    // MO class rows of every other pattern (a target's with the XC carrier rows of its
    // X assembly), the f_xc memo of the SA-weighted and carrier microstates (for a
    // following gradient with their first derivatives) and, for a following gradient, the
    // XC energy gradients of the patterns the swept targets combine. The memo fills up to
    // half of the free memory, key batches up to a sixteenth (reks::xc::sweep_budget).
    reks::xc::MicrostateSet set;
    const reks::xc::MicrostateSet chi_key{Ca, Ncore_, n_active, {}, {}};
    if (functional_->needs_xc()) {
        if (!ms_xc_)
            throw PSIEXCEPTION(
                "REKS::build_response_data: XC content needs the microstate XC "
                "of the energy phase for the pattern sweep (none alive).");
        ScopedStage _ss_gxp(stage_bucket(), "grad_xc_patterns");
        // Window MO values on the grid: as many blocks as fit half of the free memory,
        // the rest formed per sweep. Reserved before the kernel memo, which takes the remainder.
        ms_xc_->reserve_chi_cache(chi_key, reks::xc::sweep_budget().memo_doubles);
        const int n_total = sa_cassette_.n_total_microstates();
        set = reks::xc::cassette_microstate_set(sa_cassette_, Ca, Ncore_, n_active);
        std::vector<reks::xc::FockPattern> patterns(book.W.size());
        for (size_t p = 0; p < book.W.size(); ++p) patterns[p].W = book.W[p];
        patterns[book.sa_full].output = reks::xc::FockPattern::Output::Ao;
        for (size_t t = 0; t < book.targets.size(); ++t)
            patterns[book.targets[t]].carriers = &xrs[t].carriers.fock;
        for (size_t l = 0; l < book.fold.size(); ++l)
            patterns[book.fold[l]].carriers = &fold_in.columns[l].carriers.fock;
        // Energy gradients (a following gradient only): every pattern a swept target's
        // coefficient record can name, the target patterns of the swept state targets and of
        // every coupling column, the SA weight derivative and the polarizer fold patterns.
        if (gradient_follows) {
            for (size_t t = 0; t < book.targets.size(); ++t)
                if (t >= n_state_targets || deck.targets[t].swept()) patterns[book.targets[t]].energy_gradient = true;
            for (int p : book.omega) patterns[p].energy_gradient = true;
            for (int p : book.fold) patterns[p].energy_gradient = true;
        }
        // Memo rank: 2 = SA-weighted microstates, 1 = carrier microstates; higher rank is
        // memoized first.
        std::vector<char> memo_key(n_total, 0);
        for (const auto& x : xrs)
            for (const auto& car : x.carriers.fock) memo_key[car.L] = 1;
        for (const auto& col : fold_in.columns)
            for (const auto& car : col.carriers.fock) memo_key[car.L] = 1;
        for (int L : sa_cassette_.microstates())
            if (book.W[book.sa_full][L] != 0.0) memo_key[L] = 2;
        const reks::xc::SweepBudget budget = reks::xc::sweep_budget();
        reks::xc::PatternResult pr =
            ms_xc_->compute_patterns(set, patterns, memo_key, budget.memo_doubles, budget.key_doubles);
        if (reports(4)) {
            const auto& s = pr.split;
            outfile->Printf(
                "  [TIME] pattern sweep (%d key batches, %d keys, thread-summed s): prologue=%.2f strings=%.2f "
                "xc_d2=%.2f xc_d1=%.2f xc_x=%.2f copy=%.2f coef=%.2f cw=%.2f ao=%.2f rows=%.2f proj=%.2f "
                "grad=%.2f\n",
                pr.batches, pr.keys, s.prologue, s.strings, s.xc_d2, s.xc_d1, s.xc_x, s.copy, s.coef, s.cw, s.ao,
                s.rows, s.proj, s.grad);
        }
        book.ao_xc = std::move(pr.ao[book.sa_full]);
        book.rows = std::move(pr.rows);
        book.xc_energy = std::move(pr.energy);
        ms_xc_->set_kernel_memo(pr.memo);
    }

    ScopedStage _ss_gen(stage_bucket(), "grad_engine");
    reks::cpreks::AEffEngine aeff(rot, fsys, sa_cassette_, reel_, pol, Ncore_,
                                  active_mo_indices_, *jk_, ms_xc_.get(), book, cache,
                                  std::move(set), env_kernel.get());
    if (ms_xc_) aeff.set_memo(ms_xc_->kernel_memo());
    aeff.set_stage_bucket(stage_bucket());
    // The engine holds the MO form and the book the class rows of the XC data.
    book.ao_xc.clear();
    reks::studio::release_vxc_rows(reel_);
    _ss_gen.release();
    _ss_gfs.release();

    if (reports(4)) {
        outfile->Printf("       active orbitals: %d   nmo: %d\n", n_active, nmo);
        outfile->Printf("       active-ERI pool pairs: %d\n", eri_pool.n_pairs());
        outfile->Printf("       FON response: n_sa = %d   n_relax = %d\n",
                        fsys.n_sa(), fsys.n_relax());
        for (int s = 0; s < static_cast<int>(si_pools_.size()); ++s) {
            int n_sa_s = 0, n_rx_s = 0;
            for (const auto& v : fsys.sa) n_sa_s += v.s == s;
            for (const auto& v : fsys.relax) n_rx_s += v.s == s;
            outfile->Printf("       sector %d: SI pool configs %zu   n_sa = %d   n_relax = %d\n", s,
                            si_pools_[s].K_indices.size(), n_sa_s, n_rx_s);
        }
        outfile->Printf("       rotation space pairs (Z dim): %d\n", rot.n());
        outfile->Printf("       Fock carriers per solve column:");
        for (const auto& x : xrs) outfile->Printf(" %zu", x.carriers.fock.size());
        outfile->Printf("\n");
    }

    // SI-state polarizer: the rank-n_b correction of the operator and its FON Schur fold, once per run.
    if (state_pol) {
        ScopedStage _ss_gpb(stage_bucket(), "grad_polarizer_fold");
        const reks::si::PolarizerResponse pr = std::move(fold_in.response);
        auto fold = std::make_shared<reks::cpreks::PolarizerFold>(reks::cpreks::build_polarizer_fold(
            std::move(fold_in), aeff, fsys, book, cache, sa_cassette_, pol, Ncore_, active_mo_indices_,
            reks::cpreks::env_source_coords(book, xrs, sa_cassette_, env_kernel->frame), xrs, fon_rhs));
        if (reports(2)) {
            const int spin2 = cassette_spin2(si_cassettes_[env_pol_.cassette]);
            std::string buf;
            reks::report::append_printf(buf, "\n  ==> Polarizer response: %s (cassette %d) <==\n\n",
                                        reks::report::state_label(spin2, env_pol_.root).c_str(), env_pol_.cassette);
            buf += polarizer_report(pr, true);
            reks::report::append_printf(buf, "      1 - Pi M             rcond = %.3e (n_b = %d)\n", fold->rcond,
                                        fold->n_b);
            reks::report::append_printf(buf, "      Fold columns         %d (rank of Lambda0 with the relax correction)\n",
                                        fold->n_l);
            reks::report::append_legend(buf, "The polarizing state's SI vector responds to the environment through "
                                             "Lambda0 = d c_P / d h over the active pair densities; a small rcond "
                                             "marks a near-degenerate polarizer.");
            print_text(buf);
        }
        aeff.set_polarizer_fold(std::move(fold));
    }

    // SA-ensemble weights C_sa[L] over the global L space (extras included).
    const std::vector<double>& C_sa = book.W[book.sa_full];
    // XC energy term of a swept target from the pattern energy gradients over its
    // coefficient record (none without XC).
    auto attach_xc_energy = [&book](SweepTarget& d, const reks::cpreks::PatternCoefs& coef) {
        if (!book.xc_energy.G.empty()) book.xc_energy.combine(coef, d.xc_gradient, d.xc_integrand);
    };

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
    if (ms_xc_) ms_xc_->reset_response_split();
    const auto sols = reks::cpreks::solve_targets(
        rot, fsys, aeff, std::move(xrs), std::move(fon_rhs), book, std::move(cache),
        sa_cassette_, reel_, pol, Ncore_, active_mo_indices_,
        static_cast<int>(deck.nac_pairs.size()), options_.get_double("REKS_CPREKS_CONV"),
        options_.get_int("REKS_CPREKS_MAXITER"), reports(2) ? options_.get_int("PRINT") : 0,
        reports(4) ? 1 : 0, zvector_header, target_labels, env_kernel.get());
    _ss_gst.release();
    zvector_rounds_ = sols.empty() ? 0 : sols.front().solve_rounds;
    if (reports(1)) {
        // E - E(stationary SA-REKS orbitals) = -Z . g to first order per state target,
        // g_pq = -2 (F_gen[p][q] - F_gen[q][p]) over the rotation space of Z.
        auto F_gen = build_generalized_fock();
        double** F = F_gen->pointer(0);
        std::vector<double> g(rot.n());
        for (int k = 0; k < rot.n(); ++k) {
            const auto [p, q] = rot.pairs[k];
            g[k] = -2.0 * (F[p][q] - F[q][p]);
        }
        std::vector<double> error(n_state_targets);
        for (size_t t = 0; t < n_state_targets; ++t)
            error[t] = -std::inner_product(g.begin(), g.end(), sols[t].Z.begin(), 0.0);
        const double g_rms = std::sqrt(std::inner_product(g.begin(), g.end(), g.begin(), 0.0)) / nmopi_[0];
        outfile->Printf("%s", target_scf_error_report(deck, error, g_rms).c_str());
    }
    aeff.release_polarizer_rows();
    if (state_pol && reports(2)) {
        long long applies = 0;
        for (const auto& s : sols) applies += s.solve_applies;
        const auto* fold = aeff.polarizer_fold();
        outfile->Printf("      Environment kernel   setup: %d span densities in one call; solve: %d calls, %lld "
                        "densities for %lld column applies in %d rounds\n",
                        fold->n_b, aeff.env_calls(), aeff.env_densities(), applies, zvector_rounds_);
        outfile->Printf("      Catalog walks        setup: one polarizer walk, one fold assembly of %d column(s); "
                        "none per round\n",
                        fold->n_l);
    }
    relax_y1_ = RelaxMultipliers{};
    for (const auto& v : fsys.relax) relax_y1_.vars.push_back({v.s, v.gen, v.g, v.comp});
    relax_y1_.primary = fsys.relax_primary;
    for (size_t t = 0; t < deck.targets.size(); ++t) {
        relax_y1_.targets.push_back({deck.targets[t].cassette, deck.targets[t].root});
        relax_y1_.y1.push_back(sols[t].y1);
    }
    if (reports(4) && ms_xc_) {
        const auto& s = ms_xc_->response_split();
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

        // Residual column of pair p: sols[n_state_targets + n_pairs + p], solved with
        // the sources (-M, -w); the residual is minus its target densities and minus
        // the two-electron entries of its Z.
        const size_t n_pairs = deck.nac_pairs.size();
        for (size_t pidx = 0; pidx < n_pairs; ++pidx) {
            const auto& pr = deck.nac_pairs[pidx];
            const auto& sol = sols[n_state_targets + n_pairs + pidx];
            const auto rdens = reks::response::build_target_densities(
                rot, book, aeff, sol, sol.B, si_cassettes_[pr.cassette], sa_cassette_, reel_, Ncore_,
                active_mo_indices_);

            SweepTarget rd;
            rd.kind = SweepKind::NacResidual;
            rd.cassette = pr.cassette;
            rd.I = pr.I;
            rd.J = pr.J;
            reks::cpreks::PatternCoefs coef = sol.coef;
            for (auto& term : coef) term.second = -term.second;
            rd.C_eff = rdens.C_eff;
            for (double& c : rd.C_eff) c = -c;
            attach_xc_energy(rd, coef);
            rd.P_ao = linalg::triplet(Ca, rdens.P_relax, Ca, false, false, true);
            rd.P_ao->scale(-1.0);
            rd.P_ao->set_name("SI NAC residual P AO");
            rd.W_ao = linalg::triplet(Ca, rdens.W_ew, Ca, false, false, true);
            rd.W_ao->scale(-1.0);
            rd.W_ao->set_name("SI NAC residual W AO");

            // <p|d q> = theta_pq - S^x_pq / 2 + T_pq, T_pq = C_p^T <mu|nabla_ket nu> C_q;
            // the z_M channel carries theta, this channel the antisymmetric rest:
            //   sum_{p<q} M_pq (T_pq - T_qp) / 2 = sum_{pq} (M/2)_pq T_pq,  M antisymmetric.
            auto M_anti = std::make_shared<Matrix>("M_anti", N_act, N_act);
            std::copy(pair_M_active[pidx].begin(), pair_M_active[pidx].end(), M_anti->pointer()[0]);
            M_anti->scale(0.5);
            rd.W_anti_ao =
                linalg::triplet(C_active, M_anti, C_active, false, false, true);
            rd.W_anti_ao->set_name("SI NAC residual W_anti AO");

            // Two-electron (Coulomb/exchange/XC) response of the column with the
            // residual's sign: -Z and minus its carriers (the merged polarizer
            // transition pattern of an SI-state polarizer; none otherwise).
            pack_two_electron_entries(
                Ca, C_sa, rot, sol.Z, sol.carriers, -1.0, sa_cassette_, Ncore_,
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
            rot, book, aeff, sol, sol.B, si_cassettes_[tg.cassette], sa_cassette_, reel_, Ncore_,
            active_mo_indices_);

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
            // Spin-summed P^r only: no relaxed spin density exists, so a 2S > 0 root's
            // relaxed bond indices carry no B[Q] term.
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
            Ca, C_sa, rot, sol.Z, sol.carriers, 1.0, sa_cassette_,
            Ncore_, active_mo_indices_, "SI", d.resp, d.tile_W);
        attach_xc_energy(d, sol.coef);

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

        put("\n  ==> Relaxed properties [SI_REKS_PROPERTY_FOR], cassette %d <==\n", ce);

        std::vector<std::string> head;
        std::vector<std::array<double, 3>> mu;
        std::vector<std::array<double, 6>> quad;
        for (size_t j = i; j < i_end; ++j) {
            head.push_back(lab(j));
            mu.push_back(props[j].mu);
            quad.push_back(props[j].quad);
        }

        reks::report::append_subsection(
            buf, cassette_title(si_cassettes_, cassette, "Dipole moment (relaxed density matrix P^r)"));
        append_dipole_table(buf, std::max(8, lab_w + 2), "mu", head, mu);
        reks::report::append_legend(buf, "Dipole moment of each state with orbital relaxation, mu = -dE/d(field).");

        reks::report::append_subsection(
            buf, cassette_title(si_cassettes_, cassette, "Quadrupole moment (relaxed density matrix P^r)"));
        append_quadrupole_table(buf, std::max(6, lab_w + 2), head, quad);
        reks::report::append_legend(buf, "Quadrupole moment of each state with orbital relaxation (e a0^2). Q_ij = full Cartesian\n"
                                         "tensor (nuclei + electrons); Q_tl = traceless part, Q_tl_ij = Q_ij - tr(Q)/3 delta_ij.");

        reks::report::append_subsection(
            buf, cassette_title(si_cassettes_, cassette, "Atomic charges (relaxed density matrix P^r)"));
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
        const std::vector<std::string> ekt_mo_labels = reks::report::mo_labels(report_frame());
        // Reference of the cation scale: the lowest state of the first printed cassette.
        const reks::report::EnergyReference ref = si_energy_reference();
        const double E_ref = ref.E;
        const std::string ref_label = reks::report::state_label(ref.spin2, 0, ref.K);
        std::vector<reks::ekt::EktState> section;
        reks::rdm::DiabaticRdm rho_diab;
        for (size_t i = 0; i < props.size(); ++i) {
            const auto& ps = props[i];
            const auto& cassette = si_cassettes_[ps.cassette];
            if (i > 0 && props[i - 1].cassette != ps.cassette) rho_diab = {};
            if ((i == 0 || props[i - 1].cassette != ps.cassette) && reports(2))
                outfile->Printf(
                    "\n  ==> Ionization energies (EKT) and Dyson orbitals [REKS_EKT], cassette %d <==\n\n",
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
                if (reports(2)) mark_printed(reks::properties::kPrintedEkt);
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
            rot, book, aeff, sol, sol.B, si_cassettes_[tg.cassette], sa_cassette_, reel_, Ncore_,
            active_mo_indices_);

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
            Ca, C_sa, rot, sol.Z, sol.carriers, 1.0, sa_cassette_,
            Ncore_, active_mo_indices_, "SI NAC model", m.resp, m.tile_W);
        attach_xc_energy(m, sol.coef);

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
    if (!ms_xc_)
        throw PSIEXCEPTION(
            "compute_active_xc_hessian: the functional carries XC but no microstate XC is alive.");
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
    const reks::xc::MicrostateSet set = reks::xc::cassette_microstate_set(sa_cassette_, Ca, Ncore_, n_act);
    std::vector<double> w(n_total, 0.0);
    for (int L : sa_cassette_.microstates()) w[L] = reel_.C_L[L];

    // One response column per rotation (p,q): CY = Ca K_pq over the occupied window,
    // K_pq[ap][aq] = +1, so column ap = -phi_q and column aq = +phi_p; the sweep forms
    // the (L, s) trial densities C_L (CY N^s_L Ca_occ^T + transpose).
    std::vector<reks::xc::ResponseColumn> cols(n_rot);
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
    ms_xc_->compute_response(set, cols, nullptr, rows, {Ncore_, n_act});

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

double REKS::dispersion_energy() {
    if (has_scalar_variable("-D Energy")) energies_["-D"] = scalar_variable("-D Energy");
    return energies_["-D"];
}

void REKS::compute_sa_energies() {
    timer_on("REKS: compute_sa_energies");
    ScopedStage _ss_csae(reports(4) ? &scf_iter_times_ : nullptr, "compute_sa_energies");
    // E_L = tr(Da H) + tr(Db H) + 1/2 [tr(Da Fa) + tr(Db Fb) - E_1e] + E_const
    //       + (E_xc - 1/2 tr(D V_xc))   (DFT correction),
    // H = h_eff(),  E_const = E_nuc + E_-D + E_env_const_
    const double E_const = microstate_energy_constant();
    bool needs_xc = functional_->needs_xc();
    double alpha = functional_->x_alpha();

    if (reports(5)) {
        outfile->Printf("\n  Microstate energy computation:\n");
        outfile->Printf("  E_const = %.10f, needs_xc = %d, alpha = %.4f\n", E_const, needs_xc, alpha);
    }

    // alpha_idx/beta_idx (from base_idx) key the base-density scalar table;
    // E_Fa_L/E_Fb_L, reel_.E_L and the XC scalars are indexed directly by L.
    const bool apply_xc = needs_xc && ms_xc_;
    for (int L : sa_cassette_.microstates()) {
        const int alpha_idx = base_idx(L, /*alpha=*/true);
        const int beta_idx  = base_idx(L, /*alpha=*/false);
        const auto e = reks::scf::microstate_energy(
            reel_, L, alpha_idx, beta_idx, E_const, apply_xc);
        reel_.E_L[L] = e.total;

        if (apply_xc && reports(5)) {
            const double tr_D_Vxc = reel_.tr_D_Vxc_a_L[L] + reel_.tr_D_Vxc_b_L[L];
            outfile->Printf("  L=%d: E_1e=%.10f, E_2e=%.10f, E_const=%.10f\n", L, e.E_1e, e.E_2e, E_const);
            outfile->Printf("        E_L(before XC)=%.10f\n", e.E_1e + e.E_2e + E_const);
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
        // FON tuple of each active geminal, labelled by generation channel (n, m, u, ...)
        outfile->Printf("  [FON] iter=%d", iteration_);
        for (int gen = 0; gen < sa_cassette_.n_generations(); ++gen) {
            const auto& gem = sa_cassette_.geminals_active_gen(gen);
            for (size_t p = 0; p < gem.size(); ++p) {
                const auto& fon = sa_fons().layers[gen][gem[p]];
                const int w = sa_cassette_.geminal_width(gem[p]);
                outfile->Printf(" %s-FON%zu=(", sa_cassette_.fon_channel(gen, gem[p], sa_sector()).c_str(), p);
                for (int j = 0; j < w; ++j)
                    outfile->Printf("%.8f%s", fon.n[j], j + 1 < w ? ", " : "");
                outfile->Printf(")");
            }
        }
        outfile->Printf("\n");
    }
    timer_off("REKS: compute_sa_energies");
}

void REKS::form_D() {
    timer_on("REKS: form_D");
    if (!staged_) form_frame_densities();
    if (reports(4) && iteration_ == opened_iter_ && iteration_ != last_logged_iter_) {
        double iter_total = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - iter_start_time_).count();
        log_iter_timings_(iteration_, iter_total);
        for (const auto& kv : scf_iter_times_) scf_total_times_[kv.first].add(kv.second);
        ++n_iters_logged_;
        last_logged_iter_ = iteration_;
    }
    timer_off("REKS: form_D");
}

void REKS::form_frame_densities() {
    ScopedStage _ss_form_D(reports(4) ? &scf_iter_times_ : nullptr, "form_D");
    // C_occ C_occ^T = (D^a + D^b) / 2 of the aufbau determinant.
    C_occ_cache_ = Ca_subset("SO", "OCC");
    for (int i = nbetapi_[0]; i < nalphapi_[0]; ++i) C_occ_cache_->scale_column(0, i, std::sqrt(0.5));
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
}

void REKS::evaluate_frame() {
    // C_L of the current FONs.
    {
        timer_on("REKS: compute_weighting_factors");
        ScopedStage _ss_cwf(reports(4) ? &scf_iter_times_ : nullptr, "compute_weighting_factors");
        reks::scf::compute_weights(reel_, sa_cassette_, reel_.C_L);
        timer_off("REKS: compute_weighting_factors");
    }
    // SA polarizer: the environment at D_SA of every frame. SI-state polarizer: the potential is frozen
    // over a pass (env_state_step rebuilds it); the first frame freezes env_state_first_polarizer on the
    // guess orbitals (D_SA, or 2 D_core + C_act G_P C_act^T of a transported polarizer).
    if (!environment_.empty()) {
        if (!env_state_mode()) {
            build_environment(environment_sa_density());
        } else if (!env_state_density_.D) {
            const int na = static_cast<int>(active_mo_indices_.size());
            std::tie(env_state_density_.G, env_state_density_.diagonal) = env_state_first_polarizer();
            env_state_density_.D = env_state_density_.diagonal
                                       ? environment_sa_density()
                                       : reks::polarizer_density(Ca_, Ncore_, na, env_state_density_.G);
            build_environment(env_state_density_.D);
            env_loop_.diis =
                std::make_shared<reks::PolarizerDiis>(options_.get_int("DIIS_MAX_VECS"), kPolarizerCoeffNormMax);
            env_loop_.diis->seed(reks::factored_polarizer(Ca_, Ncore_, na, env_state_density_.G));
            env_loop_.e_conv = options_.get_double("E_CONVERGENCE");
            env_loop_.d_conv = options_.get_double("D_CONVERGENCE");
        } else if (!H_env_) {
            throw PSIEXCEPTION("REKS: the SI-state polarizer is frozen but its potential was never built.");
        }
    }

    form_frame_densities();

    // SA microstate Focks in a single JK batch.
    build_sa_focks();

    compute_sa_energies();
}

void REKS::form_G() {
    timer_on("REKS: form_G");
    // New SCF iteration: reset the per-iteration timers.
    if (reports(4) && iteration_ >= 0 && iteration_ != opened_iter_) {
        if (n_iters_logged_ == 0) {
            scf_start_time_ = std::chrono::steady_clock::now();
        }
        opened_iter_ = iteration_;
        scf_iter_times_.clear();
        iter_start_time_ = std::chrono::steady_clock::now();
    }
    ScopedStage _ss_form_G(reports(4) ? &scf_iter_times_ : nullptr, "form_G");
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

    // Stepped state of the previous form_C becomes the live state.
    if (staged_) {
        Ca_->copy(stage_Ca_);
        epsilon_a_->copy(*stage_eps_);
        std::swap(reel_.fon_state, stage_fons_);
        staged_ = false;
    }

    evaluate_frame();

    if (partner_align_ != PartnerAlign::Off) {
        align_degenerate_partners();
        partner_align_ = PartnerAlign::Off;
    }

    if (reports(4)) {
        reks::report::print_sa_diagnostics(report_frame(), iteration_, trace_);
    }

    // TRAH moves the FONs in its own step (root sign choice and weights only); otherwise one FON
    // Newton step with the root sign choice inside. A changed pattern redefines the objective.
    const bool trah_owns_fon = trah_live();
    bool pattern_changed = false;
    if (trah_owns_fon) {
        fon_step_->mark_seeded();
        reks::FonStepContext ctx{iteration_, active_mo_indices_, sa_cassette_, reel_, reks_fon_lower_, Ca_};
        fon_step_->choose_root_signs(ctx);
        pattern_changed = ctx.pattern_changed;
        if (pattern_changed) trah_->reset_history();
        compute_weighting_factors();
    } else {
        timer_on("REKS: gvb_fon_step");
        ScopedStage _ss_gfs(reports(4) ? &scf_iter_times_ : nullptr, "gvb_fon_step");
        // Read orbitals, iteration >= 1, FON not yet seeded: the gen-0 multi-start seed call is followed by a
        // joint Newton call over every block on the same frame.
        const int n_calls = (guess_Ca_ && iteration_ >= 1 && !fon_step_->seeded()) ? 2 : 1;
        bool relaxed = false;
        bool swapped = false;
        for (int call = 0; call < n_calls; ++call) {
            reks::FonStepContext ctx{iteration_, active_mo_indices_, sa_cassette_, reel_, reks_fon_lower_, Ca_};
            relaxed = fon_step_->relax(ctx) || relaxed;
            pattern_changed = pattern_changed || ctx.pattern_changed;
            // Microstate densities, Focks and energies in the relabelled columns.
            if (ctx.swapped) evaluate_frame();
            swapped = swapped || ctx.swapped;
        }
        if (relaxed) compute_weighting_factors();
        if (swapped && gvb_) gvb_->note_swaps();
        if (swapped) env_loop_.labels_changed = true;
        timer_off("REKS: gvb_fon_step");
    }
    if (pattern_changed) {
        env_loop_.labels_changed = true;
        root_sign_change_iter_ = iteration_;
        fock_definition_changed();
    }

    if (use_gvb_diis_ && reports(4)) {
        const int n_sec = sa_cassette_.n_sectors();
        // Gen-0 (n) free FONs, gradient, and Hessian diagonal per sector; the sector
        // token is empty in a single-sector run.
        for (int sec = 0; sec < n_sec; ++sec) {
            const int np = reks::n_free_fon_dofs(sec, 0, sa_cassette_);
            if (np == 0) continue;
            auto fon_vec = reks::fon_vector(reel_, sa_cassette_, sec, 0);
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

            // Boundary: a free occupation within 0.01 of 0 or 2, or a wide geminal's dependent
            // occupation 2 - sum of its free occupations within 0.01 of 0.
            constexpr double kBoundarySkin = 0.01;
            for (int p = 0; p < np; ++p) {
                if (std::min(fon_vec[p], 2.0 - fon_vec[p]) <= kBoundarySkin) {
                    double newton_step = (std::abs(fon_hess[p * np + p]) > 1e-10)
                        ? -fon_grad[p] / fon_hess[p * np + p] : 0.0;
                    outfile->Printf("  [GVB-FON] iter=%d %sBOUNDARY free FON %d: f=%.8f g=%+.6e h=%+.6e newton_step=%+.6e\n",
                                    iteration_, sec_tok.c_str(), p, fon_vec[p], fon_grad[p], fon_hess[p * np + p], newton_step);
                }
            }
            for (const reks::FonBlockSpec& b : reks::fon_block_specs(sa_cassette_, sec, 0, 0.0, 2.0)) {
                if (b.width < 2) continue;
                double sum = 0.0;
                for (int c = 0; c < b.width; ++c) sum += fon_vec[b.offset + c];
                if (2.0 - sum <= kBoundarySkin)
                    outfile->Printf("  [GVB-FON] iter=%d %sBOUNDARY dependent FON of block at %d: 2 - sum=%.3e\n",
                                    iteration_, sec_tok.c_str(), b.offset, 2.0 - sum);
            }
        }
    }

    if (reports(4)) {
        reks::report::print_iteration_diagnostics(report_frame(), iteration_, trace_);
    }

    timer_off("REKS: form_G");
}

// Convergence quality of the finished GVB-DIIS run: writes wfn variables and one
// trace line.
//
//   crossing  CLEAN   the final iterate cleared both gates with margin
//             GRAZING it landed within a decade of one of them
void REKS::report_convergence_quality() {
    const reks::GvbDiisDriver::Quality q = gvb_->quality(nmopi_[0]);

    set_scalar_variable("REKS QUALITY GORB FRO", q.gorb_fro);
    set_scalar_variable("REKS QUALITY GORB RMS", q.gorb_rms);
    set_scalar_variable("REKS QUALITY LANDINGS", static_cast<double>(q.landings));
    set_scalar_variable("REKS QUALITY BASIN FIRES", static_cast<double>(q.basin_fires));
    set_scalar_variable("REKS QUALITY GRAZING", q.grazing ? 1.0 : 0.0);

    if (reports(4)) {
        outfile->Printf(
            "  [QUALITY] iter=%d gorb_fro=%.3e gorb_rms=%.3e landings=%d basin_fires=%d crossing=%s\n",
            iteration_, q.gorb_fro, q.gorb_rms, q.landings, q.basin_fires, q.grazing ? "GRAZING" : "CLEAN");
    }
}

// SAD iteration: Fa_ = H_ + G_ of the SAD density; any other start takes the REKS Fock.
void REKS::form_initial_F() {
    if (!sad_) {
        form_F();
        return;
    }
    timer_on("REKS: form_F");
    if (reports(4)) outfile->Printf("\n  form_F: SAD iteration\n");
    Fa_->copy(h_eff());
    Fa_->add(G_);
    timer_off("REKS: form_F");
}

// Builds the REKS coupling Fock (reel_.F_reks_MO/F_reks); once GVB-DIIS is active
// also runs the orbital-update step, else leaves Fa_/Fb_ = F_reks.
void REKS::form_F() {
    timer_on("REKS: form_F");
    ScopedStage _ss_form_F(reports(4) ? &scf_iter_times_ : nullptr, "form_F");
    if (reports(4) && iteration_ <= 2) {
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
            const auto& gem = sa_cassette_.geminals_active_gen(gen);
            for (size_t k = 0; k < gem.size(); ++k) {
                const auto& fon = sa_fons().layers[gen][gem[k]];
                const int w = sa_cassette_.geminal_width(gem[k]);
                outfile->Printf(" %s-FON%zu=(", sa_cassette_.fon_channel(gen, gem[k], sa_sector()).c_str(), k);
                for (int j = 0; j < w; ++j)
                    outfile->Printf("%.8f%s", fon.n[j], j + 1 < w ? ", " : "");
                outfile->Printf(")");
            }
        }
        outfile->Printf("\n");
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
    // F_gen_ built here stays valid for the GVB-DIIS gate: assemble_F_reks writes only F_reks_MO.
    bool f_gen_fresh = false;
    if (trah_live() && iteration_ > 0) {
        F_gen_ = build_generalized_fock();
        f_gen_fresh = true;
        trah_gorb_norm_ = compute_full_gradient_norm(F_gen_, same_role_aa_frozen());
        trah_gfon_norm_ =
            reks::kkt_fon_gradient_norm(fon_blocks_, reks_fon_lower_, fon_bound_margin_, sa_cassette_, reel_);
    }

    assemble_F_reks();

    // First frame on read orbitals (READ guess or restart): eps_p = F_MO[p][p] of the live orbitals.
    if (guess_Ca_ && iteration_ <= 1) {
        double** Fmo = reel_.F_reks_MO->pointer(0);
        double* eps_a = epsilon_a_->pointer(0);
        for (int p = 0; p < N; ++p) eps_a[p] = Fmo[p][p];
        epsilon_b_->copy(*epsilon_a_);
        find_occupation();
    }

    // SC = S*Ca, the AO<-MO map: F_AO = SC F_MO SC^T.
    auto SC = linalg::doublet(S_, Ca_, false, false);

    // GVB-DIIS: activation gate and, once active, the orbital-update step on this Fock.
    bool gvb_stepped = false;
    if (gvb_) {
        reks::GvbFockContext ctx{iteration_,
                                 use_trah_,
                                 active_mo_indices_,
                                 Ncore_,
                                 nmopi_[0],
                                 sa_cassette_,
                                 reel_,
                                 fon_blocks_,
                                 Ca_,
                                 Cb_,
                                 epsilon_a_,
                                 Fa_,
                                 Fb_,
                                 SC,
                                 functional_ ? functional_->x_alpha() : 1.0,
                                 [this, &f_gen_fresh]() {
                                     if (!f_gen_fresh) F_gen_ = build_generalized_fock();
                                     f_gen_fresh = true;
                                     return F_gen_;
                                 },
                                 [this]() { return same_role_aa_frozen(); }};
        gvb_stepped = gvb_->on_fock(ctx);
    }

    if (gvb_stepped) {
        // Landing at MAXITER: re-evaluate the landed frame; its gorb becomes the reported gorb.
        if (gvb_->terminal_landing(iteration_)) {
            evaluate_frame();
            build_F_acc_MO();
            assemble_F_reks();
            F_gen_ = build_generalized_fock();
            gvb_->set_terminal_report(compute_full_gradient_norm(F_gen_));
        }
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
        // The strongest pair is slots 0/1, slots w-2/w-1 for a hole geminal.
        int np_local = static_cast<int>(sa_cassette_.geminals_active_gen(0).size());
        outfile->Printf("  [F_REKS] iter=%d", iteration_);
        for (int p = 0; p < np_local; ++p) {
            int g = sa_cassette_.geminals_active_gen(0)[p];
            const auto orbs = sa_cassette_.geminal_orbital_span(g);
            const int k0 = sa_cassette_.strongest_pair_slot(g);
            int pp = orbs[k0];
            int qq = orbs[k0 + 1];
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

// SCF Dnorm = ||g||_F / nmo, g[p,q] = -2 (F_gen[p,q] - F_gen[q,p]) over the ca, cv, av, aa rotations
// (generalized Brillouin condition), the same quantity for every solver:
//   TRAH:              max(sqrt(||g_orb||^2 + ||g_fon||^2), ||V - I||_F), same-role aa pairs excluded,
//                      V the same-role canonicalizer of the current orbitals;
//   GVB-DIIS active:   ||g_orb|| of the current point (the landed frame on a landing at MAXITER);
//   PLAIN and burn-in: ||g_orb|| of the current point.
// The SAD iteration has no REKS Fock and returns 0 (not tested by the SCF loop).
double REKS::compute_orbital_gradient(bool, int) {
    if (iteration_ == 0 && sad_) return 0.0;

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
        if (reports(4))
            outfile->Printf("  [TRAH] iter=%d gate ||g_orb||=%.2e ||g_fon||=%.2e ||V-I||=%.2e\n",
                            iteration_, trah_gorb_norm_, trah_gfon_norm_, canon_residual);
        return gate_rms;
    }

    if (gvb_ && gvb_->active() && gvb_->gorb() > 0.0) {
        const double gate_rms = gorb_rms(gvb_->gorb());
        gvb_->advance_gate(iteration_, gate_rms);
        const double report_rms = gorb_rms(gvb_->report_gorb());
        set_scalar_variable("REKS GORB FRO", gvb_->report_gorb());
        set_scalar_variable("REKS GATE RMS", report_rms);
        return gvb_->terminal_landing(iteration_) ? report_rms : gate_rms;
    }

    const double gorb = compute_full_gradient_norm(build_generalized_fock());
    set_scalar_variable("REKS GORB FRO", gorb);
    set_scalar_variable("REKS GATE RMS", gorb_rms(gorb));
    return gorb_rms(gorb);
}

// iter<=0: a guess without read orbitals (SAD, Huckel, ...) takes Ca_ from Fa_; read orbitals are kept. Afterwards:
// the step goes to the stage buffers, the evaluated state stays live.
void REKS::form_C(double shift) {
    timer_on("REKS: form_C");
    ScopedStage _ss_form_C(reports(4) ? &scf_iter_times_ : nullptr, "form_C");
    if (iteration_ <= 0) {
        if (guess_Ca_) {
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

    // MAXITER landing: null step, Ca_/Cb_/epsilons held.
    if (gvb_ && gvb_->terminal_landing(iteration_)) {
        if (reports(4))
            outfile->Printf("  [GVB-DIIS] iter=%d form_C: null step, orbitals held\n", iteration_);
        timer_off("REKS: form_C");
        return;
    }

    stage_in();
    form_C_step(shift);
    stage_out();
    timer_off("REKS: form_C");
}

// Stage buffers := live Ca_, eps, FONs.
void REKS::stage_in() {
    if (!stage_Ca_) {
        stage_Ca_ = Ca_->clone();
    } else {
        stage_Ca_->copy(Ca_);
    }
    if (!stage_eps_) {
        stage_eps_ = std::make_shared<Vector>(*epsilon_a_);
    } else {
        stage_eps_->copy(*epsilon_a_);
    }
    stage_fons_ = reel_.fon_state;
}

// Swaps live and stage buffers in place: live = state at stage_in, buffers = stepped state.
void REKS::stage_out() {
    const size_t n_C = static_cast<size_t>(Ca_->rowspi()[0]) * Ca_->colspi()[0];
    double* C_live = Ca_->pointer(0)[0];
    std::swap_ranges(C_live, C_live + n_C, stage_Ca_->pointer(0)[0]);
    double* eps_live = epsilon_a_->pointer(0);
    std::swap_ranges(eps_live, eps_live + epsilon_a_->dimpi()[0], stage_eps_->pointer(0));
    std::swap(reel_.fon_state, stage_fons_);
    staged_ = true;
}

// Orbital step on the live state: ORB-DIIS rotation, or TRAH step and F_MO diag with staircase shift, SwapOrbs.
void REKS::form_C_step(double shift) {
    // ORBITAL-DIIS path (Ionova-Carter): cumulative kappa rotates Ca_, bypassing Fock-diag.
    if (gvb_ && gvb_->orbital_runtime_active()) {
        const int N_orb = Ca_->colspi()[0];
        gvb_->apply_orbital_rotation(Ca_, active_mo_indices_, Ncore_, N_orb);

        // eps_i = (Ca_^T Fa_ Ca_)_ii via Y = Fa_ Ca_ and a column dot per i.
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
            for (double v : gvb_->cum_kappa()) max_kappa = std::max(max_kappa, std::abs(v));
            outfile->Printf("  [ORB-DIIS] iter=%d form_C: applied expm(K), max|kappa_cum|=%.4f\n",
                            iteration_, max_kappa);
        }
        return;
    }

    // TRAH joint kappa+FON step before Fock diag, so F_MO sees rotated Ca_.
    if (trah_live() && iteration_ > 0) {
        reks::TrahStepContext ctx{iteration_,
                                  active_mo_indices_,
                                  sa_cassette_,
                                  reel_,
                                  fon_blocks_,
                                  reks_fon_lower_,
                                  fon_bound_margin_,
                                  Ca_,
                                  Ncore_,
                                  functional_->x_alpha(),
                                  guess_Ca_ && has_read_fon_guess(),
                                  static_cast<bool>(guess_Ca_),
                                  gvb_ && gvb_->active(),
                                  n_sa_microstates(),
                                  reports(4) ? &scf_iter_times_ : nullptr};
        ctx.e_convergence = inner_e_convergence();
        ctx.build_F_gen = [this]() { return build_generalized_fock(); };
        ctx.active_eri = [this](const std::vector<std::pair<int, int>>& pairs) {
            return compute_active_mo_eri(active_mo_indices_, pairs, &scf_iter_times_);
        };
        ctx.xc_hessian = [this]() { return compute_active_xc_hessian(&scf_iter_times_); };
        ctx.aa_frozen = [this]() { return same_role_aa_frozen(); };
        // The SI-state polarizer is frozen over the inner iterations: no environment Hessian.
        ctx.env_frame = [this]() {
            return environment_.empty() || env_state_mode() ? reks::EnvFrame() : environment_frame();
        };
        trah_->step(ctx);
    }

    int N = nmopi_[0];

    // F_MO = Ca^T Fa Ca: diagonalized in the current MO basis.
    auto F_MO_diis = linalg::triplet(Ca_, Fa_, Ca_, true, false, false);

    // Freeze active-active off-diag so Fock diag does not undo TRAH rotations.
    if (trah_live() && iteration_ > 0) {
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
    for (int g : sa_cassette_.scf_pairs()) {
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

    if (gvb_ && mixing.n_swaps > 0) {
        gvb_->note_swaps();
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
    if (gvb_ && gvb_->active() && !gvb_->orbital_runtime_active() && reel_.F_reks_MO) {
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
}

// SAD-guess branch returns the RHF-style component energy of Da_; otherwise the SA
// total E_SA = sum_L C_L E_L (E_L carries E_-D).
double REKS::compute_E() {
    if (sad_ && iteration_ <= 0) {
        double one_electron_E = 2.0 * Da_->vector_dot(h_eff());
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

        double dashD_E = dispersion_energy();

        energies_["Nuclear"] = nuclearrep_;
        energies_["Kinetic"] = kinetic_E;
        energies_["One-Electron"] = one_electron_E;
        energies_["Two-Electron"] = coulomb_E + exchange_E;
        energies_["XC"] = XC_E;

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
        if (needs_xc && ms_xc_) {
            tr_D_Vxc = reel_.tr_D_Vxc_a_L[L] + reel_.tr_D_Vxc_b_L[L];
        }
        double E_2e_pure_L = E_2e_L_code - 0.5 * tr_D_Vxc;

        one_electron_E += C_L * E_1e_L;
        two_electron_E += C_L * E_2e_pure_L;
        if (needs_xc) {
            xc_E += C_L * reel_.E_xc_L[L];
        }
    }

    // Environment terms: sum_L C_L E_1e_L = tr(D H_) + tr(D V); the one-electron energy is
    // reported with the bare H_ and each term with its U[D], so the components sum to E_SA.
    if (!env_energies_.empty()) {
        one_electron_E -= env_tr_DV_;
        for (const auto& [name, U_t] : env_energies_) energies_[name + " ENERGY"] = U_t;
    }

    energies_["Nuclear"]      = nuclearrep_;
    energies_["One-Electron"] = one_electron_E;
    energies_["Two-Electron"] = two_electron_E;
    energies_["XC"]           = xc_E;
    energies_["REKS SA"]      = E_SA;
    energies_["Total Energy"] = E_SA;

    if (reports(5)) {
        outfile->Printf("\n  === REKS State-Averaged Energy ===\n");
        outfile->Printf("  E_SA    = %20.12f\n", E_SA);
    }

    const double E_report = gvb_ ? gvb_->report_energy(energies_, iteration_) : energies_["Total Energy"];
    // Term energies of the reported iterate.
    for (const auto& term_energy : env_energies_) {
        const std::string key = term_energy.first + " ENERGY";
        set_scalar_variable(key, energies_[key]);
    }
    return E_report;
}

SharedVector REKS::occupation_a() const {
    SharedVector occ = HF::occupation_a();
    if (reel_.fon_state.empty()) return occ;
    for (int g : sa_cassette_.scf_pairs()) {
        const int w = sa_cassette_.geminal_width(g);
        for (int k = 0; k < w; ++k)
            occ->set(0, active_mo_indices_[sa_cassette_.geminal_orbital(g, k)],
                     0.5 * sa_cassette_.occupation(g, get_fon(g, k, 0, 0)));
    }
    const reks::studio::IntSpan dbl = sa_cassette_.doublet_orbitals(sa_cassette_.scf_scheme());
    if (!dbl.empty()) {
        const std::vector<double> f = reks::scf::active_occupations(sa_cassette_, reel_.C_L);
        for (int o : dbl) occ->set(0, active_mo_indices_[o], f[o]);
    }
    return occ;
}

const reks::SIResult& REKS::primary_si_result() const {
    static const reks::SIResult empty;
    return si_results_.empty() ? empty : si_results_.front();
}

namespace {
// The dense SI matrices are formed up to kSIMatrixMaxActive active orbitals only.
void require_dense_si_matrix(const char* what, int n_active) {
    if (n_active > reks::kSIMatrixMaxActive)
        throw PSIEXCEPTION(std::string(what) + ": the dense SI matrix is not formed above " +
                           std::to_string(reks::kSIMatrixMaxActive) + " active orbitals.");
}
}  // namespace

SharedMatrix REKS::SI_hamiltonian() const {
    const reks::SIResult& sir = primary_si_result();
    if (sir.n_states == 0) return std::make_shared<Matrix>("SI Hamiltonian", 0, 0);
    require_dense_si_matrix("REKS::SI_hamiltonian", si_cassettes_.front().n_active_orbitals());
    return flat_matrix("SI Hamiltonian", reks::heff::exported_hamiltonian(sir, heff_of(0), false).H.data(),
                       sir.n_states, sir.n_states);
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
    if (n > 0) require_dense_si_matrix("REKS::SI_overlap", si_cassettes_.front().n_active_orbitals());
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
    if (!catalog_.loaded() || !reel_.Ca_fock_transform)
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
        sa_cassette_, reel_, active_mo_indices_, Ncore_, nmo);
    auto D = std::make_shared<Matrix>("REKS FON density", nmo, nmo);
    for (int p = 0; p < nmo; ++p) D->set(0, p, p, 2.0 * f_sa[p]);

    if (reports(2))
        outfile->Printf("\n  ==> Ionization energies (EKT) and Dyson orbitals [REKS_EKT], SA-REKS ensemble <==\n\n");
    reks::ekt::EktState st = publish_ekt(W, D, sa_sector(), "SA-REKS", [&](const std::string& what) {
        return sector_psivar_name(sa_sector(), "REKS " + what);
    });
    // Unrelaxed MO occupations of the ensemble: the diagonal of D.
    st.mo_occ.resize(nmo);
    for (int p = 0; p < nmo; ++p) st.mo_occ[p] = 2.0 * f_sa[p];
    reks::ekt::print_section({std::move(st)}, reks::report::mo_labels(report_frame()), "D",
                             active_mo_indices_, "", functional_->needs_xc());
    if (reports(2)) mark_printed(reks::properties::kPrintedEkt);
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

// Loewdin atomic populations of the active MOs and their pair transition populations:
//   Ctil      = S^{1/2} Ca[:, active]
//   p_A(i)    = sum_{mu in A} Ctil[mu,i]^2,             sum_A p_A(i) = 1
//   a_A(i,j)  = sum_{mu in A} Ctil[mu,i] Ctil[mu,j],    i < j, sum_A a_A(i,j) = 0
void REKS::build_population_maps() {
    if (!S_)
        throw PSIEXCEPTION("REKS population maps: S_ not allocated");
    if (nirrep_ != 1)
        throw PSIEXCEPTION("REKS population maps: requires c1 symmetry (nirrep_=1)");

    S_half_ = S_->clone();
    S_half_->set_name("S^{1/2}");
    S_half_->power(0.5, 1.0e-12);

    int nso = basisset_->nbf();
    ao2atom_.resize(nso);
    for (int mu = 0; mu < nso; ++mu)
        ao2atom_[mu] = basisset_->function_to_center(mu);

    n_atoms_ = molecule_->natom();
    atom_to_ao_.assign(n_atoms_, std::vector<int>());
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
    if (loewdin_memo_Ca_act_ && loewdin_memo_Ca_act_->rowdim(0) == nso &&
        loewdin_memo_Ca_act_->coldim(0) == n_act) {
        double** Cached = loewdin_memo_Ca_act_->pointer(0);
        bool same = true;
        for (int mu = 0; mu < nso && same; ++mu)
            for (int i = 0; i < n_act; ++i)
                if (Ca_act_p[mu][i] != Cached[mu][i]) { same = false; break; }
        if (same) {
            p_A = loewdin_memo_p_A_;
            a_A = loewdin_memo_a_A_;
            timer_off("REKS: compute_loewdin_populations");
            return;
        }
    }

    // W = Ctil = S^{1/2} Ca_act.
    auto W = std::make_shared<Matrix>("S^{1/2} C_act", nso, n_act);
    double** Wp = W->pointer(0);
    double** Sh = S_half_->pointer(0);
    C_DGEMM('N', 'N', nso, n_act, nso,
            1.0, Sh[0], nso,
                 Ca_act_p[0], n_act,
            0.0, Wp[0], n_act);

    p_A.assign(n_act, std::vector<double>(n_atoms_, 0.0));
    a_A.assign(npairs, std::vector<double>(n_atoms_, 0.0));

    for (int A = 0; A < n_atoms_; ++A) {
        for (int mu : atom_to_ao_[A]) {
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
        }
    }

    // Closure invariant: sum_A p_A(i) = 1 for every active MO.
    for (int i = 0; i < n_act; ++i) {
        double s = 0.0;
        for (int A = 0; A < n_atoms_; ++A) s += p_A[i][A];
        if (std::abs(s - 1.0) > 1.0e-6) {
            timer_off("REKS: compute_loewdin_populations");
            throw PSIEXCEPTION(
                "Loewdin population closure failed for active MO; "
                "basis or S_half_ is corrupt");
        }
    }

    loewdin_memo_Ca_act_ = Ca_act;
    loewdin_memo_p_A_    = p_A;
    loewdin_memo_a_A_    = a_A;
    timer_off("REKS: compute_loewdin_populations");
}

// Participation ratio of an active MO over the atomic populations p_A(i):
//   PR_i = 1 / sum_A p_A(i)^2
// Runs from 1 (all population on one centre) to n_atoms (even spread).
double REKS::active_pr_min() const {
    const int n_act = static_cast<int>(active_mo_indices_.size());
    if (n_act == 0 || n_atoms_ == 0 || !S_half_) return -1.0;

    std::vector<std::vector<double>> p_A, a_A;
    compute_loewdin_populations(p_A, a_A);

    double pr_min = -1.0;
    for (int i = 0; i < n_act; ++i) {
        double s2 = 0.0;
        for (int A = 0; A < n_atoms_; ++A) s2 += p_A[i][A] * p_A[i][A];
        if (s2 <= 0.0) return -1.0;
        const double pr = 1.0 / s2;
        if (pr_min < 0.0 || pr < pr_min) pr_min = pr;
    }
    return pr_min;
}

// Geminal delocalization. For an orbital pair (a, b) of one SCF pair (Cassette::scf_pairs), rotated as
//   a' = cos(th) a + sin(th) b,   b' = -sin(th) a + cos(th) b,
// the Loewdin IPR of the pair is
//   IPR_ab(th) = IPR_ab(0) + A (1 - cos 4th) + B sin 4th,
//   A = sum_A [ a_A(a,b)^2 - (p_A(a) - p_A(b))^2 / 4 ],   B = sum_A a_A(a,b) (p_A(a) - p_A(b)),
// ranging over [IPR_ab(0) + A - r, IPR_ab(0) + A + r], r = sqrt(A^2 + B^2). The frame position
//   x = (r - A) / (2 r)
// is 0 at the IPR minimum and 1 at the maximum; a pair with x > 1/2 is rotated by th* = -atan2(B, A) / 4
// to the minimum. Below r = 64 eps IPR_ab(0) the pair IPR is rotation-invariant to roundoff and the pair
// is left alone. Jacobi sweeps over the pairs of every SCF-pair geminal repeat until a sweep rotates nothing;
// each rotation lowers the geminal IPR by 2 r x > r.
bool REKS::geminal_deloc_start() {
    const int n_act = static_cast<int>(active_mo_indices_.size());
    geminal_deloc_C0_ = Ca_->clone();
    geminal_deloc_signs0_ = reks::capture_root_signs(reel_, sa_cassette_, fon_blocks_);
    geminal_deloc_E0_ = energies_["REKS SA"];

    auto pidx = [n_act](int i, int j) {
        if (i > j) std::swap(i, j);
        return i * n_act - i * (i + 1) / 2 + (j - i - 1);
    };
    struct Row {
        int g, mo_a, mo_b;
        double x, deg;
    };
    std::vector<Row> rows;
    double** Cp = Ca_->pointer(0);
    const int nso = Ca_->rowdim(0);
    const int nmo = Ca_->coldim(0);
    // Populations of the converged orbitals, carried through the rotations exactly: Ctil = S^{1/2} C
    // transforms column-wise like C, so per atom, with t = a_A(i,j),
    //   p_i' = c^2 p_i + 2 c s t + s^2 p_j,   p_j' = s^2 p_i - 2 c s t + c^2 p_j,
    //   t'   = (c^2 - s^2) t + c s (p_j - p_i),
    //   a_A(i,k)' = c a_A(i,k) + s a_A(j,k),   a_A(j,k)' = -s a_A(i,k) + c a_A(j,k),   k != i, j.
    std::vector<std::vector<double>> p_A, a_A;
    compute_loewdin_populations(p_A, a_A);
    bool rotated = true;
    while (rotated) {
        rotated = false;
        for (int g : sa_cassette_.scf_pairs()) {
            const auto span = sa_cassette_.geminal_orbital_span(g);
            const int w = static_cast<int>(span.size());
            for (int u = 0; u < w; ++u) {
                for (int v = u + 1; v < w; ++v) {
                    const int i = std::min(span[u], span[v]);
                    const int j = std::max(span[u], span[v]);
                    auto& t = a_A[pidx(i, j)];
                    double A = 0.0, B = 0.0, I0 = 0.0;
                    for (int at = 0; at < n_atoms_; ++at) {
                        const double d = p_A[i][at] - p_A[j][at];
                        A += t[at] * t[at] - 0.25 * d * d;
                        B += t[at] * d;
                        I0 += p_A[i][at] * p_A[i][at] + p_A[j][at] * p_A[j][at];
                    }
                    const double r = std::hypot(A, B);
                    if (r <= 64.0 * std::numeric_limits<double>::epsilon() * I0) continue;
                    const double x = (r - A) / (2.0 * r);
                    if (x <= 0.5) continue;
                    const double th = -0.25 * std::atan2(B, A);
                    const double c = std::cos(th), s = std::sin(th);
                    const int ma = active_mo_indices_[i], mb = active_mo_indices_[j];
                    C_DROT(nso, &Cp[0][ma], nmo, &Cp[0][mb], nmo, c, s);
                    for (int at = 0; at < n_atoms_; ++at) {
                        const double pi = p_A[i][at], pj = p_A[j][at], tij = t[at];
                        p_A[i][at] = c * c * pi + 2.0 * c * s * tij + s * s * pj;
                        p_A[j][at] = s * s * pi - 2.0 * c * s * tij + c * c * pj;
                        t[at] = (c * c - s * s) * tij + c * s * (pj - pi);
                    }
                    for (int k = 0; k < n_act; ++k) {
                        if (k == i || k == j) continue;
                        auto& aik = a_A[pidx(i, k)];
                        auto& ajk = a_A[pidx(j, k)];
                        for (int at = 0; at < n_atoms_; ++at) {
                            const double xi = aik[at], xj = ajk[at];
                            aik[at] = c * xi + s * xj;
                            ajk[at] = -s * xi + c * xj;
                        }
                    }
                    rows.push_back({g, ma, mb, x, th * 180.0 / M_PI});
                    rotated = true;
                }
            }
        }
    }

    if (reports(2)) {
        outfile->Printf("\n  ==> REKS Geminal Delocalization <==\n\n");
        if (rows.empty()) {
            outfile->Printf("    No geminal orbital pair with x > 1/2.\n\n");
        } else {
            outfile->Printf("    %7s  %4s  %4s  %9s  %11s\n", "Geminal", "MO a", "MO b", "x", "angle (deg)");
            for (const auto& row : rows)
                outfile->Printf("    %7d  %4d  %4d  %9.6f  %11.4f\n", row.g, row.mo_a + 1, row.mo_b + 1, row.x,
                                row.deg);
            outfile->Printf(
                "\n    x: position of the pair's Loewdin frame between the minimum (0) and the maximum (1) of\n"
                "       IPR_ab = sum_A [p_a(A)^2 + p_b(A)^2] over rotations of the pair; rotated to the minimum\n"
                "       when x > 1/2. The SCF restarts from the rotated orbitals.\n\n");
        }
    }
    if (rows.empty()) return false;
    restart_orbital_solvers(Ca_->clone());
    return true;
}

// Keeps the rotated solution if converged with E_SA < E_SA(before) - E_CONVERGENCE; otherwise restores
// the orbitals saved in geminal_deloc_start. Returns true when the SCF restarts.
bool REKS::geminal_deloc_finish(bool converged) {
    const double E1 = energies_["REKS SA"];
    const bool keep = converged && E1 < geminal_deloc_E0_ - options_.get_double("E_CONVERGENCE");
    if (reports(2)) {
        outfile->Printf("\n  ==> REKS Geminal Delocalization <==\n\n");
        outfile->Printf("    E_SA before rotation   %20.12f\n", geminal_deloc_E0_);
        outfile->Printf("    E_SA after rotation    %20.12f%s\n", E1, converged ? "" : "  (not converged)");
        outfile->Printf("    %s\n\n", keep ? "Rotated solution kept (lower E_SA)."
                                          : "Rotated solution rejected; SCF restarts from the orbitals before "
                                            "the rotation.");
    }
    if (keep) return false;
    restart_orbital_solvers(geminal_deloc_C0_);
    reks::restore_root_signs(reel_, sa_cassette_, fon_blocks_, geminal_deloc_signs0_);
    return true;
}

// [TIME] logging helpers. Sub-stages nest inside top-level stages -- the
// breakdown is NOT a disjoint partition.

namespace {

const char* const kScfStageOrder[] = {
    "form_G",       "environment",           "build_sa_focks",        "build_sa_focks_MO",
    "compute_sa_energies",
    "compute_weighting_factors",
    "form_F",       "build_generalized_fock",
    "form_C",       "combined_step",
    "form_D",       "build_base_densities",
    "gvb_fon_step",
    "jk_compute_sa", "jk_compute_sad", "jk_compute_active_eri",
    "xc_compute_sa_rv", "xc_compute_sa_uv", "xc_compute_sad", "xc_hessian_aa", "env_hessian",
};

const char* const kPostScfStageOrder[] = {
    "compute_si",        "fon_relax",         "compute_SI_energies",
    "si_selector_packs", "si_build_hamiltonian_overlap",
    "si_diagonalize",
    "property_cache",    "state_properties",  "state_nto",         "state_exciton",
    "state_natural",     "build_diabatic_rdm",
    "jk_compute_active_eri", "xc_compute_si",
    "grad_response_data", "grad_env_kernel",   "grad_fon_system",   "grad_fon_jacobian",
    "grad_dress_response", "grad_assemble_Y",   "grad_polarizer_setup", "grad_assemble_X_deck",
    "grad_fock_book",     "grad_xc_patterns",   "grad_engine",        "grad_polarizer_fold",
    "grad_residual_fon",
    "grad_solve_targets",
    "grad_residual_nac",  "grad_rhs_jk",        "grad_rhs_xc",        "grad_rhs_env",
    "grad_cg_jk",         "grad_cg_xc",         "grad_cg_env",        "grad_cg_algebra",
    "grad_assemble_X",    "grad_model_nac",
    "grad_xc_gradient",   "grad_jk_slots",      "grad_jk_gradient",   "grad_overlap",
    "grad_one_electron",  "grad_env_gradient",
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
    log_mo_sweep_split(ms_xc_.get(), "SCF SUMMARY");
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
    // new/again/maps/read: deltas since reks_common_init (again = requested bytes already
    // overlaid); resident: total overlay bytes held.
    const reks::studio::CatalogIoTotals io = reks::studio::catalog_io_totals();
    outfile->Printf("[MEM] catalog overlay new=%.1fMiB again=%.1fMiB resident=%.1fMiB maps=%lld read=%.2fs\n",
                    mib(static_cast<std::uint64_t>(io.bytes_new - catalog_io_init_.bytes_new)),
                    mib(static_cast<std::uint64_t>(io.bytes_again - catalog_io_init_.bytes_again)),
                    mib(static_cast<std::uint64_t>(io.bytes_new)),
                    static_cast<long long>(io.mappings - catalog_io_init_.mappings),
                    io.seconds - catalog_io_init_.seconds);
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

std::vector<std::string> REKS::iteration_labels() const {
    std::vector<std::string> labels;
    if (iteration_ <= 0) return labels;

    if (gvb_ && gvb_->active()) {
        labels.emplace_back(gvb_->orbital_runtime_active() ? "ORB-GVB-DIIS" : "CFM-GVB-DIIS");
    } else if (use_trah_) {
        labels.emplace_back("TRAH");
    } else if (use_plain_) {
        labels.emplace_back("PLAIN");
    }
    return labels;
}

bool REKS::trah_live() const { return use_trah_ && !(gvb_ && gvb_->active()); }

void REKS::build_orbital_solvers() {
    fon_step_ = std::make_unique<reks::FonStep>();
    fon_step_->configure(fon_micro_cfg_, options_.get_double("REKS_FON_MICRO_BOUNDARY_SKIN"));

    trah_.reset();
    if (use_trah_) {
        trah_ = std::make_unique<reks::TrahDriver>();
        trah_->configure();
    }

    gvb_.reset();
    if (!use_gvb_diis_) return;
    reks::DiisConfig dcfg;
    dcfg.max_vectors       = options_.get_int("DIIS_MAX_VECS");
    dcfg.level_shift       = options_.get_double("REKS_GVB_LEVEL_SHIFT");
    dcfg.cond_angle_filter = options_.get_bool("REKS_DIIS_COND_ANGLE_FILTER");
    dcfg.angle_tol         = options_.get_double("REKS_DIIS_COND_ANGLE_CUTOFF");
    dcfg.stale_delta       = options_.get_double("REKS_DIIS_COND_STALE_DELTA");
    dcfg.kappa_bypass      = options_.get_double("REKS_DIIS_COND_KAPPA_BYPASS");
    dcfg.svd_rcond         = options_.get_double("REKS_DIIS_COND_SVD_RCOND");
    dcfg.coeff_norm_max    = options_.get_double("REKS_DIIS_COND_COEFF_NORM_MAX");
    dcfg.cond_tikhonov     = options_.get_bool("REKS_DIIS_COND_TIKHONOV");
    dcfg.tikhonov_scale    = options_.get_double("REKS_DIIS_COND_TIKHONOV_SCALE");
    dcfg.mon_nonmonotone_m = options_.get_int("REKS_DIIS_MON_NONMONOTONE_M");
    dcfg.guard_latch_grace = options_.get_int("REKS_DIIS_GUARD_LATCH_GRACE");
    dcfg.mon_progress_eps  = options_.get_double("REKS_DIIS_MON_PROGRESS_EPS");
    dcfg.fon_branch_tol    = options_.get_double("REKS_DIIS_FON_BRANCH_CUTOFF");
    dcfg.restart_budget    = options_.get_int("REKS_DIIS_RESTART_BUDGET");
    dcfg.mon_cycle         = options_.get_bool("REKS_DIIS_MON_CYCLE");
    dcfg.cycle_window      = options_.get_int("REKS_DIIS_MON_CYCLE_WINDOW");
    dcfg.cycle_cap_streak  = options_.get_int("REKS_DIIS_MON_CYCLE_CAP_STREAK");
    dcfg.orb_base_map_damp = options_.get_double("REKS_DIIS_ORB_BASE_MAP_DAMP");
    reks::GvbDriverConfig gcfg;
    gcfg.diis = dcfg;
    gcfg.start_iteration = options_.get_int("REKS_GVB_DIIS_START");
    gcfg.d_convergence = options_.get_double("D_CONVERGENCE");
    gcfg.e_convergence = options_.get_double("E_CONVERGENCE");
    gcfg.maxiter = options_.get_int("MAXITER");
    gcfg.gate_streak = options_.get_int("REKS_GVB_GATE_STREAK");
    gcfg.orbital_formulation = options_.get_str("REKS_DIIS_FORMULATION") == "ORBITAL";
    gcfg.cfm_activation_gorb = options_.get_double("REKS_DIIS_CFM_ACTIVATION_GORB");
    gcfg.activation_gradient = options_.get_str("REKS_DIIS_ACTIVATION") == "GRADIENT";
    gvb_ = std::make_unique<reks::GvbDiisDriver>();
    gvb_->configure(gcfg);
}

// Fresh solvers and an SCF restart from orbitals C with the guess FONs cleared.
void REKS::restart_orbital_solvers(const SharedMatrix& C) {
    build_orbital_solvers();
    stage_Ca_.reset();
    stage_eps_.reset();
    stage_fons_.clear();
    staged_ = false;
    sad_ = false;
    Ca_->copy(C);
    guess_Ca_ = C;
    guess_fon_.clear();
    guess_fon_upper_.clear();
    format_guess();
    form_D();
    // Iteration 0 evaluates the restart orbitals without a step: converged orbitals are accepted at iteration 1.
    iteration_ = -1;
    root_sign_change_iter_ = -1;
}

// True on an iteration that changed a root sign pattern, while TRAH is on a negative-curvature step,
// or while GVB-DIIS is confirming or has just landed.
bool REKS::convergence_held() const {
    if (root_sign_change_iter_ == iteration_) return true;
    if (trah_live() && trah_->negative_curvature_step()) return true;
    return gvb_ && (gvb_->gate_confirm_pending() || gvb_->terminal_landing(iteration_));
}

void REKS::fock_definition_changed() {
    if (gvb_) gvb_->note_fock_redefined();
}

}  // namespace scf
}  // namespace psi
