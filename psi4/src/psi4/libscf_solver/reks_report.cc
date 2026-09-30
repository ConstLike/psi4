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

#include "reks_report.h"
#include "reks_math.h"
#include "reks_si.h"

#include "psi4/psi4-dec.h"
#include "psi4/physconst.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"

#include <algorithm>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <limits>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

namespace psi {
namespace reks {
namespace report {

std::string input_usage_examples() {
    return
"\n"
"  How to set up a REKS calculation ([N, M] = active electrons,\n"
"  active orbitals):\n"
"\n"
"  Python API:\n"
"      psi4.set_options({\n"
"          'reference':       'reks',\n"
"          'reks':            [4, 4],\n"
"          'sa_reks_configs': ['PPS1', 'OSS1', 'OSS2'],\n"
"          'sa_reks_weights': [0.5, 0.25, 0.25],\n"
"          'si_reks_configs': [['PPS1', 'OSS1'], ['PPS2', 'OSS3']],\n"
"      })\n"
"      psi4.energy('scf')\n"
"\n"
"  PSithon (.dat) input:\n"
"      set {\n"
"          reference        reks\n"
"          reks             [ 4, 4 ]\n"
"          sa_reks_configs  [ PPS1, OSS1, OSS2 ]\n"
"          sa_reks_weights  [ 0.5, 0.25, 0.25 ]\n"
"          si_reks_configs  [ [PPS1, OSS1], [PPS2, OSS3] ]\n"
"      }\n"
"      energy('scf')\n"
"\n"
"  Optional: sa_reks_configs and si_reks_configs default to the variant's\n"
"  built-in pool; sa_reks_weights defaults to a uniform average; sa_reks_extra\n"
"  adds raw determinants [alpha(M)|beta(M)] to the SA ensemble only.\n"
"\n"
"  Bulk tokens (in place of indices/names): 'full' selects the whole manifold\n"
"  config block, a config type ('PPS', 'OSS', ...) selects every config of that\n"
"  type, e.g. si_reks_configs [['full']] or [['PPS', 'OSS']].\n"
"  'single-scheme:N' selects the configs of pairing scheme N and 'mixed-scheme:N'\n"
"  the SSR state set on scheme N (open-shell singlets from every scheme); the\n"
"  spin-projected configs are the base and ride along with either. Both default to 0\n"
"  and take several indices ('single-scheme-1-2-3' unions the three). Quote them, and\n"
"  in a PSithon input write the indices behind '-' or '_', since the PSithon array\n"
"  parser splits an element on ':'.\n"
"  'sps' selects the spin-projected base and a pattern with '*' or '?' the names\n"
"  it matches. In an SI cassette, 'exclude:X' subtracts what X names from the rest\n"
"  of the cassette, e.g. si_reks_configs [[['full', 'exclude:sps']]].\n";
}

void input_error(const std::string& detail, bool show_usage) {
    const std::string usage = show_usage ? input_usage_examples() : std::string();
    outfile->Printf("\n");
    outfile->Printf(
        "  ========================= REKS INPUT ERROR =========================\n");
    outfile->Printf("  %s\n", detail.c_str());
    if (show_usage) outfile->Printf("%s", usage.c_str());
    outfile->Printf(
        "  ====================================================================\n\n");
    throw PSIEXCEPTION("REKS input error: " + detail + usage);
}

namespace {

// Report printing is serial; no synchronization needed.
int g_table_tag = 1;

}  // namespace

std::string next_table_tag() {
    return "[tag" + std::to_string(g_table_tag++) + "]";
}

void reset_table_tags() { g_table_tag = 1; }

void append_printf(std::string& buf, const char* fmt, ...) {
    va_list args;
    va_start(args, fmt);
    va_list sizing;
    va_copy(sizing, args);
    const int n = std::vsnprintf(nullptr, 0, fmt, sizing);
    va_end(sizing);
    if (n < 0) {
        va_end(args);
        throw PSIEXCEPTION("append_printf: invalid format");
    }
    const size_t start = buf.size();
    buf.resize(start + static_cast<size_t>(n));
    std::vsnprintf(&buf[start], static_cast<size_t>(n) + 1, fmt, args);
    va_end(args);
}

std::string orbital_label(int p) {
    if (p < 0) return "?";
    return std::string(1, static_cast<char>('a' + p));
}

std::string microstate_label(const studio::Cassette& sa_cassette, int L) {
    if (L < 0 || L >= sa_cassette.n_total_microstates()) return "";
    const auto& ms = sa_cassette.microstate(L);
    const int N = sa_cassette.n_active_orbitals();
    std::string s = "|";
    bool first = true;
    for (int i = 0; i < N; ++i) {
        if (ms.alpha[i]) {
            if (!first) s += ",";
            s += orbital_label(i);
            first = false;
        }
    }
    for (int i = 0; i < N; ++i) {
        if (ms.beta[i]) {
            if (!first) s += ",";
            s += orbital_label(i);
            s += "_";
            first = false;
        }
    }
    s += "|";
    return s;
}

static std::string label_or_index(const char* name, int K) {
    return name != nullptr ? std::string(name) : "cfg" + std::to_string(K);
}

std::string si_config_name(const studio::Catalog& catalog, int K) {
    return label_or_index(catalog.config_label(K), K);
}

std::string si_config_name(const studio::Cassette& cassette, int K) {
    return label_or_index(cassette.config_label(K), K);
}

std::string method_label(const studio::Cassette& sa_cassette, int n_si) {
    const int n_sa = static_cast<int>(sa_cassette.K_indices.size())
                   + sa_cassette.n_extra_microstates();
    // Assumes REKS(N,N): the (M,M) label uses n_active_orbitals as electron count.
    const int M = sa_cassette.n_active_orbitals();
    std::string s;
    if (n_si > 0 && n_si != n_sa) s = std::to_string(n_si) + "SI-";
    s += std::to_string(n_sa) + "SA-REKS(" + std::to_string(M) + "," +
         std::to_string(M) + ")";
    return s;
}

std::string spin_name(int spin2) {
    static const char* const names[] = {"singlet", "doublet", "triplet", "quartet", "quintet",
                                         "sextet",  "septet",  "octet",   "nonet",   "decet",
                                         "undecet", "duodecet", "tridecet"};
    const int mult = spin2 + 1;
    if (mult >= 1 && mult <= 13) return names[mult - 1];
    return "2S+1=" + std::to_string(mult);
}

std::string state_letter(int spin2) {
    static const char* const letters[] = {"S", "T", "Q", "Sp", "N", "U", "Tr"};
    if (spin2 < 0 || spin2 > 12 || spin2 % 2 != 0)
        throw PSIEXCEPTION("REKS state_letter: no state label for 2S = " + std::to_string(spin2));
    return letters[spin2 / 2];
}

std::string state_label(int spin2, int k) {
    return state_letter(spin2) + std::to_string(spin2 == 0 ? k : k + 1);
}

std::string pair_label(int spin2, int I, int J) {
    return state_label(spin2, I) + " -> " + state_label(spin2, J);
}

std::string nac_label(int spin2, int I, int J) {
    return state_label(spin2, I) + "-" + state_label(spin2, J);
}

void pair_columns(int spin2, int n_print, int n_rep, std::vector<int>& row,
                  std::vector<std::string>& head) {
    row.clear();
    head.clear();
    for (int I = 0; I < n_print; ++I)
        for (int J = I + 1; J < n_print; ++J) {
            row.push_back(reks::si_pair_index(I, J, n_rep));
            head.push_back(state_label(spin2, I) + "->" + state_label(spin2, J));
        }
}

std::string spin_tag(int spin2) {
    std::string name = spin_name(spin2);
    if (!name.empty() && name[0] >= 'a' && name[0] <= 'z')
        name[0] = static_cast<char>(name[0] - 'a' + 'A');
    return "2S=" + std::to_string(spin2) + " (" + name + ")";
}

namespace {

std::string config_def(const studio::Cassette& c, int K) {
    const char* d = c.config_definition(K);
    return (d != nullptr) ? std::string(d) : std::string();
}

// Overlapping configuration pairs: upper-triangle entries |S_ij| >= 1e-12 of the S tiles
// (the S = I test of si::diagonalize).
int overlapping_pairs(const reks::BlockedMatrix& S) {
    int n = 0;
    for (int c = 0; c < S.n_blocks(); ++c) {
        const int b = S.dim(c);
        const double* tile = S.tile(c);
        for (int r = 0; r < b; ++r)
            for (int s = r + 1; s < b; ++s)
                if (std::abs(tile[static_cast<size_t>(r) * b + s]) >= 1e-12) ++n;
    }
    return n;
}

}  // namespace

void print_studio_banner() {
    if (!reports(2)) return;
    outfile->Printf(
        "   =========================================================================\n\n");
    outfile->Printf("                                REKS Studio\n\n");
    outfile->Printf("           Spin-Restricted Ensemble-referenced Kohn-Sham DFT\n");
    outfile->Printf("             State-Averaged (SA) and State-Interaction (SI)\n\n");
    outfile->Printf("            Konstantin Komarov, Michael Filatov, Seung Kyu Min\n\n");
    outfile->Printf(
        "    Ulsan National Institute of Science and Technology (UNIST), South Korea\n");
    outfile->Printf(
        "   =========================================================================\n\n");
}

void print_studio_setup(const studio::Cassette& sa, int spin, int n_core,
                        const std::vector<int>& active_mo_indices,
                        const std::vector<std::pair<std::string, std::string>>& solver) {
    if (!reports(2)) return;
    const int N = sa.n_electrons();
    const int M = sa.n_active_orbitals();
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { append_printf(buf, fmt, args...); };
    buf.append("  ==> REKS Studio Setup <==\n\n");
    put("    %-20sREKS(%d,%d)  spin %d  (%s)\n", "Variant", N, M, spin, spin_name(spin).c_str());
    put("    %-20s%d electrons in %d orbitals,  core %d\n", "Active space", N, M, n_core);
    // 1-based MO index + irrep ("A": REKS forces C1).
    std::string mos;
    for (size_t i = 0; i < active_mo_indices.size(); ++i)
        mos += (i ? " " : "") + std::to_string(active_mo_indices[i] + 1) + "A";
    put("    %-20s%s\n", "Active MO indices", mos.c_str());
    for (const auto& [key, value] : solver) put("    %-20s%s\n", key.c_str(), value.c_str());
    outfile->Printf(buf);
}

void print_sector_map(const std::vector<int>& sector_2S,
                      const std::vector<int>& sa_counts,
                      const std::vector<int>& si_counts,
                      const std::vector<int>& n_generations) {
    if (!reports(2)) return;
    outfile->Printf("\n   => Spin sectors <=\n\n");
    for (size_t s = 0; s < sector_2S.size(); ++s) {
        const std::string sa = sa_counts[s] > 0
            ? "SA configs " + std::to_string(sa_counts[s]) : std::string("SA-empty");
        const std::string si = si_counts[s] > 0 ? std::to_string(si_counts[s])
                                                : std::string("-");
        outfile->Printf("      sector %d : 2S=%d  %-13s SI cassettes %-3s generations %d\n",
                        static_cast<int>(s), sector_2S[s], sa.c_str(), si.c_str(),
                        n_generations[s]);
    }
}

void print_pairing_schemes(const studio::Cassette& sa, bool show_triplet) {
    if (!reports(2)) return;
    outfile->Printf("\n   => Pairing schemes (GVB(2,2) geminal pairs) <=\n\n");

    const studio::GeminalTemplate* tpl = sa.geminal_templates();
    const int ng = sa.n_geminals();
    std::vector<int> scheme_order;
    for (int g = 0; g < ng; ++g) {
        const int s = tpl[g].scheme;
        if (std::find(scheme_order.begin(), scheme_order.end(), s) == scheme_order.end())
            scheme_order.push_back(s);
    }
    for (int s : scheme_order) {
        std::string pairs;
        bool first = true;
        for (int g = 0; g < ng; ++g) {
            if (tpl[g].scheme != s) continue;
            if (!first) pairs += " & ";
            // Width > 2 geminals: orbitals j >= 2 do not appear in the pair label.
            pairs += "(" + orbital_label(sa.geminal_orbital(g, 0)) + "," +
                     orbital_label(sa.geminal_orbital(g, 1)) + ")";
            first = false;
        }
        outfile->Printf("      scheme %d : %s\n", s, pairs.c_str());
    }
    outfile->Printf("\n");

    outfile->Printf("        GVB(2,2) wavefunctions for pair (p,q)\n");
    outfile->Printf("          Singlet closed-shell\n");
    outfile->Printf("            Psi_0(p,q) = +1/sqrt(2.0) * sqrt(n0_p) * |p,p_|\n");
    outfile->Printf("                         -1/sqrt(2.0) * sqrt(n0_q) * |q,q_|\n");
    outfile->Printf("            Psi_2(p,q) = +1/sqrt(2.0) * sqrt(n0_q) * |p,p_|\n");
    outfile->Printf("                         +1/sqrt(2.0) * sqrt(n0_p) * |q,q_|\n");
    outfile->Printf("          Singlet open-shell\n");
    outfile->Printf("            Psi_1(p,q) = +1/sqrt(2.0) * |p,q_|\n");
    outfile->Printf("                         +1/sqrt(2.0) * |q,p_|\n");
    if (show_triplet) {
        outfile->Printf("          Triplet open-shell\n");
        outfile->Printf("            Psi_To(p,q) = +1/sqrt(2.0) * |p,q_|\n");
        outfile->Printf("                          -1/sqrt(2.0) * |q,p_|  [ms=0]\n");
    }
    outfile->Printf("          FON constraint: n_p + n_q = 2.0\n\n");
}

void print_sa_pool(const studio::Cassette& sa_cassette) {
    if (!reports(2)) return;
    outfile->Printf("\n   => SA pool <=\n\n");

    const studio::Cassette& sa = sa_cassette;

    struct Row { std::string k, name, def, ename; double w; };
    std::vector<Row> rows;
    double wsum = 0.0;
    for (int K : sa.K_indices) {
        const double w = sa.w_configs[K];
        wsum += w;
        const std::string name = si_config_name(sa, K);
        rows.push_back({std::to_string(K), name, config_def(sa, K), name, w});
    }
    for (int e = 0; e < sa_cassette.n_extra_microstates(); ++e) {
        const double w = sa_cassette.extra_weights[e];
        wsum += w;
        const std::string label = microstate_label(sa_cassette, sa_cassette.n_catalog_microstates() + e);
        rows.push_back({"", "Extra" + std::to_string(e + 1),
                        "A[(core) " + label + "]", label, w});
    }

    int wname = 6;  // at least as wide as the "config" header
    for (const Row& r : rows) wname = std::max(wname, static_cast<int>(r.name.size()));

    outfile->Printf("      %-4s %-*s %-11s %s\n", "K", wname, "config", "weight", "definition");
    for (const Row& r : rows)
        outfile->Printf("      %-4s %-*s %-11.6f %s\n", r.k.c_str(), wname, r.name.c_str(),
                        r.w, r.def.c_str());
    outfile->Printf("      %-4s %-*s ------------\n", "", wname, "");
    outfile->Printf("      %-4s %-*s sum = %.6f\n\n", "", wname, "", wsum);

    for (size_t i = 0; i < rows.size(); ++i)
        outfile->Printf(i == 0 ? "      E[SA-REKS] = %.6f * E(%s)\n"
                               : "                 + %.6f * E(%s)\n",
                        rows[i].w, rows[i].ename.c_str());
    outfile->Printf("\n");
}

void print_sa_energy_decomposition(const studio::Cassette&    sa_cassette,
                                   const std::vector<double>& e_config,
                                   const std::vector<double>& e_extra,
                                   double e_sa, double e_pen) {
    if (!reports(2)) return;
    const studio::Cassette& sa = sa_cassette;
    struct Row { std::string name; double w, e; };
    std::vector<Row> rows;
    for (size_t i = 0; i < sa.K_indices.size(); ++i) {
        const int K = sa.K_indices[i];
        rows.push_back({si_config_name(sa, K), sa.w_configs[K],
                        i < e_config.size() ? e_config[i] : 0.0});
    }
    for (int e = 0; e < sa_cassette.n_extra_microstates(); ++e) {
        const std::string label = microstate_label(sa_cassette, sa_cassette.n_catalog_microstates() + e);
        rows.push_back({label, sa_cassette.extra_weights[e],
                        e < static_cast<int>(e_extra.size()) ? e_extra[e] : 0.0});
    }
    if (rows.empty()) return;

    int wname = 6;  // at least as wide as the "config" header
    for (const Row& r : rows) wname = std::max(wname, static_cast<int>(r.name.size()));

    // Field widths: name(wname) sp weight(11) sp E(20) sp w*E(20).
    const int prefix_w = wname + 1 + 11 + 1 + 20 + 1;
    const int rule_w   = prefix_w + 20;
    const std::string rule(rule_w, '-');

    outfile->Printf("\n   => SA-REKS Energy Decomposition <=\n\n");
    outfile->Printf("    %-*s %11s %20s %20s\n", wname, "config", "weight",
                    "E(config) [Eh]", "w * E(config)");
    outfile->Printf("    %s\n", rule.c_str());
    for (const Row& r : rows)
        outfile->Printf("    %-*s %11.6f %20.12f %20.12f\n", wname, r.name.c_str(),
                        r.w, r.e, r.w * r.e);
    outfile->Printf("    %s\n", rule.c_str());
    outfile->Printf("    %-*s%20.12f\n", prefix_w, "E[SA-REKS]", e_sa);

    if (e_pen != 0.0) {
        outfile->Printf("    %-*s%20.12f\n", prefix_w, "IPR Penalty Energy", e_pen);
        outfile->Printf("    %s\n", rule.c_str());
        outfile->Printf("    %-*s%20.12f\n", prefix_w, "Total Energy", e_sa + e_pen);
    }
    outfile->Printf("\n");
}

void print_si_pool(const std::vector<studio::Cassette>& si_cassettes,
                   const std::vector<int>& print_order, const studio::Cassette& sa_cassette,
                   const std::vector<int>& sector_2S) {
    if (!reports(2)) return;
    std::vector<int> sa_set(sa_cassette.K_indices);
    std::sort(sa_set.begin(), sa_set.end());
    const bool multi_sector = sa_cassette.n_sectors() > 1;

    std::vector<size_t> show;
    for (int ei : print_order) {
        const size_t e = static_cast<size_t>(ei);
        std::vector<int> ks(si_cassettes[e].K_indices);
        std::sort(ks.begin(), ks.end());
        if (ks != sa_set) show.push_back(e);
    }
    if (show.empty()) return;

    outfile->Printf("\n   => SI pool <=\n\n");
    for (size_t e : show) {
        const studio::Cassette& c = si_cassettes[e];
        const int dim = static_cast<int>(c.K_indices.size());
        std::string label = method_label(sa_cassette, dim);
        if (multi_sector) {
            const int s = c.sector();
            const int spin2 = (s >= 0 && s < static_cast<int>(sector_2S.size()))
                                  ? sector_2S[s] : 0;
            label += "  " + spin_tag(spin2);
        }
        std::string cap_note;
        if (c.store_states == 0)
            cap_note = "  store: no state properties";
        else if (c.store_states > 0)
            cap_note = "  store: first " + std::to_string(c.store_states) + " state(s)";
        outfile->Printf("      cassette  dim  label\n");
        outfile->Printf("      %-8zu  %-4d %s%s\n", e, dim, label.c_str(), cap_note.c_str());

        int wname = 6;  // at least as wide as the "config" header
        for (int K : c.K_indices)
            wname = std::max(wname, static_cast<int>(si_config_name(c, K).size()));
        outfile->Printf("\n      %-4s %-*s %s\n", "K", wname, "config", "definition");
        for (int K : c.K_indices)
            outfile->Printf("      %-4d %-*s %s\n", K, wname, si_config_name(c, K).c_str(),
                            config_def(c, K).c_str());
        outfile->Printf("\n");
    }
}

// Appends text word-wrapped to 94 columns with a 6-space indent, one '\n' per line.
void append_legend(std::string& buf, const std::string& text) {
    constexpr size_t kIndent = 6;
    constexpr size_t kWidth = 94 - kIndent;
    size_t pos = 0;
    size_t n = text.size();
    while (n > 0 && text[n - 1] == ' ') --n;
    while (pos < n) {
        while (pos < n && text[pos] == ' ') ++pos;
        if (pos >= n) break;
        size_t end = std::min(n, pos + kWidth);
        if (end < n) {
            const size_t brk = text.rfind(' ', end);
            if (brk != std::string::npos && brk > pos) end = brk;
        }
        buf.append(kIndent, ' ');
        buf.append(text, pos, end - pos);
        buf.push_back('\n');
        pos = end;
    }
}

void append_subsection(std::string& buf, const std::string& title) {
    buf.append("\n   => ").append(title).append(" <=\n\n");
}

std::string table_rule(int width) { return "      " + std::string(width, '-') + "\n"; }

void append_pair_rows(std::string& buf, int n, const std::function<void(int, int)>& row) {
    for (int I = 0; I + 1 < n; ++I) {
        if (I > 0) buf.push_back('\n');
        for (int J = I + 1; J < n; ++J) row(I, J);
    }
}

void append_value_table(std::string& buf, const std::string& corner,
                        const std::vector<std::string>& rows, const std::vector<std::string>& cols,
                        const std::function<double(int, int)>& value) {
    const int n_row = static_cast<int>(rows.size());
    const int n_col = static_cast<int>(cols.size());
    const std::string rule = table_rule(10 + 12 * n_col);
    append_printf(buf, "      %-10s", corner.c_str());
    for (int c = 0; c < n_col; ++c) append_printf(buf, "%12s", cols[c].c_str());
    buf.push_back('\n');
    buf.append(rule);
    for (int r = 0; r < n_row; ++r) {
        append_printf(buf, "      %-10s", rows[r].c_str());
        for (int c = 0; c < n_col; ++c) append_printf(buf, "%12.6f", value(r, c));
        buf.push_back('\n');
    }
    buf.append(rule);
}

void print_si_hamiltonian(const reks::SIResult& sir, const studio::Cassette& cassette, int spin2,
                          bool damping) {
    if (!reports(2)) return;
    // Catalog counters (sir.stats) are filled and printed from REKS_REPORT_LEVEL 3 up.
    const bool counters = reports(3);
    const reks::HamiltonianStats& st = sir.stats;
    const int n = sir.n_states;
    const int n_pairs = n * (n - 1) / 2;
    const std::vector<double>& H = sir.hamiltonian;
    constexpr double kMilli = 1000.0;
    long long off_terms = 0;
    int reuse = 0;
    for (int c = 0; c < reks::HamiltonianStats::kChannels; ++c) {
        off_terms += st.terms[c];
        reuse += st.distinct[c];
    }
    auto name = [&](int i) { return si_config_name(cassette, cassette.K_indices[i]); };
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { append_printf(buf, fmt, args...); };

    // Counter column as wide as its largest entry, at least 6.
    const long long widest = counters ? st.diag_terms + off_terms : n + n_pairs;
    const int wc = std::max(6, static_cast<int>(std::to_string(widest).size()));
    append_subsection(buf, "Hamiltonian");
    put("      %-20s%*d\n", "Configurations", wc, n);
    put("      %-20s%*d\n", "Microstates", wc,
        static_cast<int>(cassette.microstates_active.size()));
    if (counters) {
        put("      %-20s%*d     diagonal %d, off-diagonal %d (%d coupled, %d zero)\n",
            "Matrix elements", wc, n + n_pairs, n, n_pairs, st.n_coupled, n_pairs - st.n_coupled);
        put("      %-20s%*lld     diagonal %lld, off-diagonal %lld (%lld FON factors)\n", "Terms",
            wc, st.diag_terms + off_terms, st.diag_terms, off_terms, st.fon_factors);
    } else {
        put("      %-20s%*d     diagonal %d, off-diagonal %d\n", "Matrix elements", wc,
            n + n_pairs, n, n_pairs);
    }
    if (n < 2) {
        outfile->Printf(buf);
        return;
    }

    std::string damping_note;
    if (damping && (!counters || st.n_damped > 0)) {
        append_printf(damping_note, " DFT damping %.3f exp(-%.2f dE^4) on the ",
                      reks::si::kDampScale, reks::si::kDampExponent);
        if (counters) append_printf(damping_note, "%d ", st.n_damped);
        damping_note += "pairs coupled through (pq|rs) alone.";
    }
    if (counters) {
        static const char* const channel[reks::HamiltonianStats::kChannels] = {
            "microstate energies E_L", "spin-Fock differences (F^a - F^b)_pq",
            "Lagrangians eps_pq", "active ERI (pq|rs)"};
        const std::string rule = table_rule(71);
        put("\n      %-38s%7s%10s%17s\n", "off-diagonal channel", "pairs", "terms",
            "distinct values");
        buf.append(rule);
        for (int c = 0; c < reks::HamiltonianStats::kChannels; ++c)
            put("      %-38s%7d%10lld%17d\n", channel[c], st.pairs[c], st.terms[c],
                st.distinct[c]);
        buf.append(rule);
        append_legend(buf, "What the off-diagonal elements H_ij are built from. pairs = "
                           "configuration pairs using the channel (a pair may use several), "
                           "terms = summands, distinct values = different numbers read." +
                               damping_note);
    }

    // Reduced coupling V_ij = H_ij - S_ij (H_ii + H_jj) / 2 (= H_ij when S = I).
    std::vector<double> d(n);
    for (int i = 0; i < n; ++i) d[i] = H[static_cast<size_t>(i) * n + i];
    const bool s_is_i = overlapping_pairs(sir.overlap) == 0;
    auto V = [&](int i, int j) {
        return H[static_cast<size_t>(i) * n + j] - sir.overlap.at(i, j) * 0.5 * (d[i] + d[j]);
    };
    constexpr double kZero = 1e-9;
    // Pairs with |dH| <= kDegenerate are degenerate (equal-diagonal configurations up to
    // roundoff) and are left out of the |V/dH| maximum.
    constexpr double kDegenerate = 1e-6;
    int best = 0, worst = 0;
    for (int i = 1; i < n; ++i) {
        if (d[i] < d[best]) best = i;
        if (d[i] > d[worst]) worst = i;
    }
    int ci = 0, cj = 1, mi = -1, mj = -1, oi = -1, oj = -1, n_vanish = 0;
    double vmax = -1.0, rmax = -1.0, smax = 0.0;
    std::vector<int> deg(n, 0);
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            const double v = std::abs(V(i, j));
            if (v > vmax) {
                vmax = v;
                ci = i;
                cj = j;
            }
            if (v <= kZero) {
                ++n_vanish;
            } else {
                ++deg[i];
                ++deg[j];
                const double gap = std::abs(d[i] - d[j]);
                if (gap > kDegenerate && v / gap > rmax) {
                    rmax = v / gap;
                    mi = i;
                    mj = j;
                }
            }
            const double s = std::abs(sir.overlap.at(i, j));
            if (s > smax) {
                smax = s;
                oi = i;
                oj = j;
            }
        }
    // Pairs absent from the catalog are zero anyway; split off when the counters are known.
    const int n_absent = counters ? n_pairs - st.n_coupled : 0;
    n_vanish -= n_absent;
    const std::string lab0 = state_label(spin2, 0);
    const double lower = d[best] - sir.energies[0];
    put("\n      SI lowers %s by %.3f mEh (%.3f eV) below the best configuration, %s.\n",
        lab0.c_str(), lower * kMilli, lower * pc_hartree2ev, name(best).c_str());
    put("      %-22s%-25s %.3f mEh (%.3f eV)\n", "strongest coupling",
        (name(ci) + " - " + name(cj)).c_str(), vmax * kMilli, vmax * pc_hartree2ev);
    if (mi >= 0)
        put("      %-22s%-25s |V/dH| = %.2f (V %.3f mEh, dH %.3f eV)\n", "strongest mixing",
            (name(mi) + " - " + name(mj)).c_str(), rmax, std::abs(V(mi, mj)) * kMilli,
            std::abs(d[mi] - d[mj]) * pc_hartree2ev);
    const auto dmin = std::min_element(deg.begin(), deg.end());
    const auto dmax = std::max_element(deg.begin(), deg.end());
    if (*dmin == n - 1)
        put("      %-22severy configuration couples to all %d others\n", "connectivity", n - 1);
    else
        put("      %-22s%s couples to %d of %d others, %s to %d\n", "connectivity",
            name(static_cast<int>(dmax - deg.begin())).c_str(), *dmax, n - 1,
            name(static_cast<int>(dmin - deg.begin())).c_str(), *dmin);
    if (counters && n_absent + n_vanish > 0)
        put("      %-22s%d of %d: %d absent from the catalog, %d vanish at this geometry\n",
            "zero couplings", n_absent + n_vanish, n_pairs, n_absent, n_vanish);
    else if (n_vanish > 0)
        put("      %-22s%d of %d\n", "zero couplings", n_vanish, n_pairs);
    if (oi >= 0)
        put("      %-22s<%s|%s> = %.6f\n", "largest overlap", name(oi).c_str(), name(oj).c_str(),
            sir.overlap.at(oi, oj));
    const int n_rep = sir.n_vec;
    put("      %-22sconfigurations %.3f eV (%s .. %s), states %.3f eV\n", "span",
        (d[worst] - d[best]) * pc_hartree2ev, name(best).c_str(), name(worst).c_str(),
        (sir.energies[n_rep - 1] - sir.energies[0]) * pc_hartree2ev);
    if (counters)
        put("      %-22s%lld off-diagonal terms read %d distinct numbers\n", "reuse", off_terms,
            reuse);
    append_legend(buf, std::string(s_is_i
                                       ? "V = coupling H_ij of two configurations, dH = H_ii - "
                                         "H_jj; |V/dH| > 1 = strong mixing (pairs with |dH| "
                                         "below 1e-6 Eh, degenerate, left out)."
                                       : "V = coupling of two configurations, H_ij - S_ij (H_ii "
                                         "+ H_jj)/2 (overlap removed), zero below 1e-9 Eh; dH = "
                                         "H_ii - H_jj; |V/dH| > 1 = strong mixing (pairs with "
                                         "|dH| below 1e-6 Eh, degenerate, left out); overlap = "
                                         "<i|j> of two configurations of different pairing "
                                         "schemes.") +
                           (counters ? "" : damping_note));
    outfile->Printf(buf);
}

void print_si_eigenproblem(const reks::SIResult& sir) {
    if (!reports(2)) return;
    const int n = sir.n_states;
    const reks::BlockedMatrix& S = sir.overlap;
    const int n_overlap = overlapping_pairs(S);
    const int n_pairs = n * (n - 1) / 2;
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { append_printf(buf, fmt, args...); };
    buf.push_back('\n');
    if (n_overlap == 0) {
        put("    %-20sS = I (no overlapping pair)\n", "Overlap");
        put("    %-20sH c = E c, dimension %d\n", "Eigenproblem", n);
    } else {
        put("    %-20sS != I: %d of %d pairs overlap", "Overlap", n_overlap, n_pairs);
        if (reports(3)) put(" (%lld terms)", sir.stats.overlap_terms);
        put(", %d blocks\n", S.n_blocks());
        put("    %-20sH c = E S c, dimension %d\n", "Eigenproblem", n);
    }
    const int n_null = sir.n_states - sir.n_physical - sir.n_ghost;
    if (n_null > 0)
        put("    %-20srank-revealing Lowdin, sigma = %.0e: %d null mode%s removed\n", "Regularization",
            reks::constants::SI_OVERLAP_SIGMA, n_null, n_null == 1 ? "" : "s");
    if (sir.n_ghost > 0)
        put("    %-20s%d root%s more than %.0f Eh above the lowest removed (nearly dependent "
            "configurations)\n",
            "Ghost roots", sir.n_ghost, sir.n_ghost == 1 ? "" : "s",
            reks::constants::SI_GHOST_WINDOW);
    put("    %-20s%d\n", "Physical states", sir.n_physical);
    outfile->Printf(buf);
}


std::string print_cap_note(int spin2, int n_print, int n_rep) {
    if (n_print >= n_rep) return "";
    const int more = n_rep - n_print;
    return std::to_string(more) + (more == 1 ? " more state (" : " more states (") +
           state_label(spin2, n_print) +
           (more == 1 ? "" : " .. " + state_label(spin2, n_rep - 1)) +
           "): raise SI_REKS_PRINT_STATES.";
}

void print_adiabatic_states(const reks::SIResult& sir, const studio::Cassette& cassette, int K,
                            int spin2, const EnergyReference& ref) {
    if (!reports(2)) return;
    const int n_rep = sir.n_vec;
    if (n_rep < 1) return;
    const int n = sir.n_states;
    const std::vector<double> w = si::state_weights(sir);

    std::string buf;
    auto put = [&](const char* fmt, auto... args) { append_printf(buf, fmt, args...); };
    const std::string rule = table_rule(92);
    const std::string ref_label = state_label(ref.spin2, 0);
    const bool is_ref = (K == ref.K);

    buf.append("\n   => Adiabatic states <=\n\n");
    buf.append("      State        E [Eh]   dE [eV]   leading configurations (w_j[%])\n");
    buf.append(rule);
    if (!is_ref)
        put("      %-4s%17.12f%9.3f   reference: %s of cassette %d\n", ref_label.c_str(), ref.E,
            0.0, ref_label.c_str(), ref.K);
    std::vector<int> order(n);
    for (int k = 0; k < n_rep; ++k) {
        const double* wk = w.data() + static_cast<size_t>(k) * n;
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(),
                         [&](int a, int b) { return std::abs(wk[a]) > std::abs(wk[b]); });
        std::string comp;
        for (int r = 0; r < n; ++r) {
            const int j = order[r];
            if (r >= 3 && std::abs(wk[j]) <= 0.05) break;
            append_printf(comp, "%s%s(%.1f)", r ? " " : "",
                          si_config_name(cassette, cassette.K_indices[j]).c_str(), 100.0 * wk[j]);
        }
        put("      %-4s%17.12f%9.3f   %s\n", state_label(spin2, k).c_str(), sir.energies[k],
            (sir.energies[k] - ref.E) * pc_hartree2ev, comp.c_str());
    }
    buf.append(rule);

    const std::string wj =
        "w_j = weight of configuration j in the state (c_j (S c)_j, sum 1), the three largest "
        "always, further ones above 5%.";
    std::string legend = "SI eigenstates of this cassette";
    if (is_ref) {
        legend += ". E = energy, dE = E - E(" + ref_label + ")";
        if (ref.n_cassettes > 1)
            legend += ", " + ref_label + " being the energy reference of every further cassette";
    } else {
        if (spin2 != ref.spin2) legend += " (" + spin_name(spin2) + "s)";
        legend += ". E = energy, dE = E - E(" + ref_label + " of cassette " +
                  std::to_string(ref.K) + "), the first row";
        if (spin2 != ref.spin2)
            legend += ", so dE(" + state_label(spin2, 0) + ") is the " + spin_name(ref.spin2) +
                      "-" + spin_name(spin2) + " gap";
    }
    legend += "; " + wj;
    const int n_null = sir.n_states - sir.n_physical - sir.n_ghost;
    if (n_null > 0)
        legend += " " + std::to_string(n_null) + " of " + std::to_string(sir.n_states) +
                  " configurations are linearly dependent (overlap null space): " +
                  std::to_string(sir.n_physical) + " physical states.";
    if (sir.n_ghost > 0) {
        std::string win;
        append_printf(win, "%.0f", reks::constants::SI_GHOST_WINDOW);
        legend += " " + std::to_string(sir.n_ghost) + " root(s) more than " + win +
                  " Eh above the lowest one removed as ghosts of nearly dependent configurations.";
    }
    if (n_rep < sir.n_physical)
        legend += " First " + std::to_string(n_rep) + " of " + std::to_string(sir.n_physical) +
                  " physical states (SI_REKS_STORE_STATES, SI_REKS_PRINT_STATES).";
    append_legend(buf, legend);
    outfile->Printf(buf);
}

std::vector<HeisenbergCoupling> heisenberg(const std::vector<SpinManifoldLow>& lows) {
    std::vector<HeisenbergCoupling> out;
    for (size_t i = 0; i + 1 < lows.size(); ++i) {
        if (lows[i + 1].spin2 != lows[i].spin2 + 2) continue;
        HeisenbergCoupling c;
        c.lo = lows[i];
        c.hi = lows[i + 1];
        // J = (E_lo - E_hi) / (2 S_hi), 2 S_hi = hi.spin2 (H = -2J S_i.S_j).
        c.J = (c.lo.E - c.hi.E) / static_cast<double>(c.hi.spin2);
        out.push_back(c);
    }
    return out;
}

void print_spin_state_energetics(const std::vector<SpinManifoldLow>& lows,
                                 const std::vector<HeisenbergCoupling>& couplings) {
    if (!reports(2) || lows.size() < 2) return;
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { append_printf(buf, fmt, args...); };
    auto state = [](const SpinManifoldLow& m) {
        return state_label(m.spin2, 0) + " (cassette " + std::to_string(m.K) + ")";
    };
    const std::string rule = table_rule(77);

    buf.append("\n  ==> Spin-state energetics <==\n\n");
    put("      %-9s%-20s%-15s%15s%13s\n", "pair", "lower state", "upper state", "J [Eh]",
        "J [cm^-1]");
    buf.append(rule);
    size_t c = 0;
    for (size_t i = 0; i + 1 < lows.size(); ++i) {
        const SpinManifoldLow& lo = lows[i];
        const SpinManifoldLow& hi = lows[i + 1];
        const std::string pair = state_letter(lo.spin2) + " -> " + state_letter(hi.spin2);
        if (hi.spin2 == lo.spin2 + 2) {
            const double J = couplings[c++].J;
            put("      %-9s%-20s%-15s%15.8f%13.2f\n", pair.c_str(), state(lo).c_str(),
                state(hi).c_str(), J, J * pc_hartree2wavenumbers);
            continue;
        }
        std::string missing, needs = std::to_string(lo.spin2);
        for (int s2 = lo.spin2 + 2; s2 < hi.spin2; s2 += 2) {
            missing += (missing.empty() ? "" : ", ") + spin_name(s2);
            needs += ", " + std::to_string(s2);
        }
        needs += ", " + std::to_string(hi.spin2);
        put("      no %s cassette: J(%s) needs 2S = %s\n", missing.c_str(), pair.c_str(),
            needs.c_str());
    }
    buf.append(rule);
    std::string legend =
        "Magnetic exchange coupling J from the gap between the lowest states of neighbouring "
        "spins (Heisenberg H = -2J sum S_i.S_j). J < 0 = antiferromagnetic (low spin below), "
        "J > 0 = ferromagnetic. Lowest state of each spin over all its cassettes:";
    for (size_t i = 0; i < lows.size(); ++i) {
        std::string e;
        append_printf(e, "%.12f", lows[i].E);
        legend += (i ? ", E(" : " E(") + state_label(lows[i].spin2, 0) + ", cassette " +
                  std::to_string(lows[i].K) + ") = " + e + " Eh";
    }
    legend += ".";
    append_legend(buf, legend);
    outfile->Printf(buf);
}

std::vector<double> CITopography::row() const {
    return {norm_g, norm_h, phi, s_x, s_y, pitch, asym, tilt, heading, P, B, dE};
}

CITopography ci_topography(const std::vector<double>& G_A, const std::vector<double>& G_B,
                           const std::vector<double>& d_AB, double E_A, double E_B) {
    const size_t n = G_A.size();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const double eps = std::numeric_limits<double>::epsilon();

    CITopography t;
    t.dE = E_B - E_A;
    std::vector<double> g(n), h(n), s(n);
    for (size_t k = 0; k < n; ++k) {
        g[k] = 0.5 * (G_B[k] - G_A[k]);
        h[k] = t.dE * d_AB[k];
        s[k] = 0.5 * (G_A[k] + G_B[k]);
    }
    const auto dot = [n](const std::vector<double>& a, const std::vector<double>& b) {
        double v = 0.0;
        for (size_t k = 0; k < n; ++k) v += a[k] * b[k];
        return v;
    };
    // 2phi = atan2(2 g.h, g.g - h.h) is the branch with |g~| >= |h~|:
    // |g~|^2 = (gg + hh)/2 + sqrt(((gg - hh)/2)^2 + gh^2).
    const double gg = dot(g, g), hh = dot(h, h), gh = dot(g, h);
    t.phi = 0.5 * std::atan2(2.0 * gh, gg - hh);
    const double c = std::cos(t.phi), sn = std::sin(t.phi);
    t.g_rot.resize(n);
    t.h_rot.resize(n);
    for (size_t k = 0; k < n; ++k) {
        t.g_rot[k] = c * g[k] + sn * h[k];
        t.h_rot[k] = -sn * g[k] + c * h[k];
    }
    t.norm_g = std::sqrt(dot(t.g_rot, t.g_rot));
    t.norm_h = std::sqrt(dot(t.h_rot, t.h_rot));
    t.pitch = std::sqrt(0.5 * (t.norm_g * t.norm_g + t.norm_h * t.norm_h));
    if (t.norm_g == 0.0) {
        t.s_x = t.s_y = t.asym = t.tilt = t.heading = t.P = t.B = nan;
        return t;
    }
    const bool h_null = t.norm_h <= eps * t.norm_g;
    t.s_x = dot(s, t.g_rot) / t.norm_g;
    t.s_y = h_null ? 0.0 : dot(s, t.h_rot) / t.norm_h;
    const double g2 = t.norm_g * t.norm_g, h2 = t.norm_h * t.norm_h;
    t.asym = (g2 - h2) / (g2 + h2);
    t.tilt = std::hypot(t.s_x, t.s_y) / t.pitch;
    t.heading = std::atan2(std::abs(t.s_y), std::abs(t.s_x));
    const double ct = std::cos(t.heading), st = std::sin(t.heading);
    const double D = t.asym;
    t.P = h_null ? inf : t.tilt * t.tilt / (1.0 - D * D) * (1.0 - D * std::cos(2.0 * t.heading));
    t.B = D <= eps ? inf
                   : std::pow(t.tilt / (2.0 * D), 2.0 / 3.0) *
                         (std::cbrt((1.0 + D) * ct * ct) + std::cbrt((1.0 - D) * st * st));
    return t;
}

void print_ci_topography(const CITopography& t, const std::string& label_A,
                         const std::string& label_B, int cassette) {
    if (!reports(2)) return;
    const std::string pair = label_A + "/" + label_B;
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { append_printf(buf, fmt, args...); };
    if (std::abs(t.dE) > kCITopographyGap) {
        std::string line;
        append_printf(line, "CI topography %s: E(%s) - E(%s) = %.3f eV > %g Eh, far from an "
                            "intersection; the cone model does not apply, table not printed.",
                      pair.c_str(), label_B.c_str(), label_A.c_str(), t.dE * pc_hartree2ev,
                      kCITopographyGap);
        buf.push_back('\n');
        append_legend(buf, line);
        outfile->Printf(buf);
        return;
    }
    auto val = [](double v) {
        if (std::isnan(v)) return std::string("-");
        if (std::isinf(v)) return std::string(v > 0 ? "inf" : "-inf");
        std::string s;
        append_printf(s, "%.6e", v);
        return s;
    };
    put("\n  ==> CI Topography %s (cassette %d)  E(%s) - E(%s) = %.3e Eh <==\n\n", pair.c_str(),
        cassette, label_B.c_str(), label_A.c_str(), t.dE);
    const std::string rule = table_rule(54);
    put("      %-33s%14s\n", "quantity", "value");
    buf.append(rule);
    struct Row {
        const char* name;
        const char* unit;
        double v;
        std::string note;
    };
    const Row rows[] = {
        {"|g~|", "Eh/a0", t.norm_g, ""},
        {"|h~|", "Eh/a0", t.norm_h, ""},
        {"phi", "rad", t.phi, ""},
        {"s_x", "Eh/a0", t.s_x, ""},
        {"s_y", "Eh/a0", t.s_y, ""},
        {"pitch delta_gh", "Eh/a0", t.pitch, ""},
        {"asymmetry Delta_gh", "", t.asym, ""},
        {"relative tilt sigma", "", t.tilt, ""},
        {"tilt heading theta_s", "rad", t.heading, ""},
        {"P", "", t.P, std::isfinite(t.P) ? (t.P < 1.0 ? "peaked (P < 1)" : "sloped (P > 1)") : ""},
        {"B", "", t.B,
         std::isfinite(t.B) ? (t.B < 1.0 ? "bifurcating (B < 1)" : "single path (B > 1)") : ""}};
    for (const auto& r : rows)
        put("      %-25s%-8s%14s%s%s\n", r.name, r.unit, val(r.v).c_str(), r.note.empty() ? "" : "    ",
            r.note.c_str());
    buf.append(rule);
    append_legend(buf, "Shape of the " + pair + " cone. g~, h~ = the two directions that lift the "
                       "degeneracy (gradient difference, coupling), made orthogonal by angle phi; "
                       "s_x, s_y = tilt of the cone along them; pitch = steepness, asymmetry = "
                       "ellipticity, sigma, theta_s = tilt size and direction; P: peaked < 1 < "
                       "sloped; B: bifurcating < 1 < single path.");
    outfile->Printf(buf);
}

void print_microstate_energies(const studio::Cassette&      sa_cassette,
                               const std::vector<int>&    studio_L_indices,
                               const std::vector<double>& E_L) {
    if (!reports(2)) return;
    const int n = static_cast<int>(studio_L_indices.size());
    if (n == 0) return;

    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(),
                     [&](int a, int b) { return E_L[studio_L_indices[a]] < E_L[studio_L_indices[b]]; });

    const int n_rows = reports(3) ? n : std::min(n, kMicrostateReportRows);

    std::vector<std::string> labels(n_rows);
    int max_w = 0;
    for (int k = 0; k < n_rows; ++k) {
        labels[k] = microstate_label(sa_cassette, studio_L_indices[order[k]]);
        max_w = std::max(max_w, static_cast<int>(labels[k].size()));
    }

    outfile->Printf("    %s Microstate Energies (sorted by energy)\n", next_table_tag().c_str());
    outfile->Printf("    --------------------------------------\n");
    for (int k = 0; k < n_rows; ++k) {
        outfile->Printf("      E[%-*s] = %20.12f Ha\n",
                        max_w, labels[k].c_str(), E_L[studio_L_indices[order[k]]]);
    }
    if (n_rows < n)
        outfile->Printf("      ... %d more not shown; needs REKS_REPORT_LEVEL 3\n", n - n_rows);
    outfile->Printf("    --------------------------------------\n\n");
}

void print_lagrangian_eri_table(const studio::Cassette&               cassette,
                                const std::vector<double>&          lagrangians,
                                const ActiveEriTiles&               pair_eris) {
    if (!reports(2)) return;
    const int N = cassette.n_active_orbitals();
    if (N < 2) return;

    const std::vector<studio::LagrangianPair> lagrangian_pairs =
        cassette.lagrangian_pairs_view();

    std::vector<std::pair<int,int>> pairs;
    pairs.reserve(static_cast<size_t>(N) * (N - 1) / 2);
    for (int p = 0; p < N; ++p)
        for (int q = p + 1; q < N; ++q) pairs.emplace_back(p, q);
    const int M = static_cast<int>(pairs.size());

    std::vector<std::string> pair_label(M);
    for (int i = 0; i < M; ++i)
        pair_label[i] = orbital_label(pairs[i].first) + orbital_label(pairs[i].second);

    std::vector<double> eps_orb(static_cast<size_t>(N) * N, 0.0);
    if (lagrangian_pairs.size() != lagrangians.size())
        throw PSIEXCEPTION("reks::report: lagrangian_pairs / lagrangians size mismatch");
    for (size_t k = 0; k < lagrangian_pairs.size(); ++k) {
        const int i = lagrangian_pairs[k].orb_from;
        const int j = lagrangian_pairs[k].orb_to;
        if (i < 0 || j < 0 || i >= N || j >= N) continue;
        eps_orb[i * N + j] = lagrangians[k];
        eps_orb[j * N + i] = lagrangians[k];
    }

    const bool have_eris = !pair_eris.empty() && pair_eris.n_active() == N;

    const int eri_cell_w = 11;
    const int header_w = 2 + 4 + 4 + 10 + 3 + eri_cell_w * M + 1;
    const int rule_w = std::max(85, header_w);
    std::string rule(rule_w, '-');

    outfile->Printf("\n    %s Lagrangian eps_pq and ERI (pq|st) for building SSR(%d,%d) Hamiltonian matrix\n",
                    next_table_tag().c_str(), N, N);
    outfile->Printf("    %s\n", rule.c_str());
    outfile->Printf("      pq      eps_pq    st:");
    for (int j = 0; j < M; ++j) outfile->Printf(" %10s", pair_label[j].c_str());
    outfile->Printf("\n");
    outfile->Printf("    %s\n", rule.c_str());
    for (int i = 0; i < M; ++i) {
        const int p = pairs[i].first;
        const int q = pairs[i].second;
        const double eps_pq = eps_orb[p * N + q];
        outfile->Printf("      %-2s  %10.6f      ", pair_label[i].c_str(), eps_pq);
        for (int j = 0; j < M; ++j) {
            if (i == j) {
                outfile->Printf("     --    ");
            } else if (have_eris) {
                const int s = pairs[j].first;
                const int t = pairs[j].second;
                const double v = pair_eris.at(p, q, s, t);
                outfile->Printf(" %10.6f", v);
            } else {
                outfile->Printf("        - ");
            }
        }
        outfile->Printf("\n");
    }
    outfile->Printf("    %s\n", rule.c_str());
    if (!have_eris) {
        outfile->Printf("    (ERI (pq|st) not provided; showing eps_pq column only)\n");
    }
}

namespace {

/// True when the caller may print now; otherwise prints the "needs level N" line and
/// returns false. nsi is the full config-axis dimension.
bool si_matrix_reports(const char* title, int nsi) {
    const int min_level = nsi > kSIMatrixReportDim ? 4 : 2;
    if (reports(min_level)) return true;
    if (reports(2))
        outfile->Printf("\n    %s (%dx%d) not shown; needs REKS_REPORT_LEVEL %d\n", title,
                        nsi, nsi, min_level);
    return false;
}

/// Body of print_si_matrix over any element accessor elem(i, j).
template <class Elem>
void print_si_matrix_body(const studio::Cassette&   cassette,
                          const char*             title,
                          Elem                    elem,
                          int                     nsi,
                          const std::vector<int>& K_indices) {
    const int ncol = std::max(1, kSIBlockColumns);
    const int nblocks = (nsi + ncol - 1) / ncol;
    const bool use_slice = static_cast<int>(K_indices.size()) == nsi;

    std::vector<std::string> labels(nsi);
    for (int i = 0; i < nsi; ++i)
        labels[i] = si_config_name(cassette, use_slice ? K_indices[i] : i);

    // PsiOutStream::Printf flushes the stream on every call; each row is assembled
    // into one string, then Printf'd once.
    std::string line;
    line.reserve(static_cast<size_t>(ncol + 1) * 16 + 8);
    char cell[64];
    auto pad_label = [&](const std::string& lbl) {
        line.append(lbl);
        if (lbl.size() < 12) line.append(12 - lbl.size(), ' ');
    };

    outfile->Printf("\n    %s %s (%dx%d)\n", next_table_tag().c_str(), title, nsi, nsi);
    outfile->Printf("    -----------------------------------------\n");
    for (int b = 0; b < nblocks; ++b) {
        const int j0 = b * ncol;
        const int j1 = std::min(j0 + ncol, nsi);

        line.assign("      ");
        line.append(12, ' ');
        for (int j = j0; j < j1; ++j) {
            snprintf(cell, sizeof(cell), "  %12s", labels[j].c_str());
            line.append(cell);
        }
        line.push_back('\n');
        outfile->Printf(line);

        for (int i = 0; i < nsi; ++i) {
            line.assign("      ");
            pad_label(labels[i]);
            for (int j = j0; j < j1; ++j) {
                snprintf(cell, sizeof(cell), "  %+12.6f", elem(i, j));
                line.append(cell);
            }
            line.push_back('\n');
            outfile->Printf(line);
        }
        if (b + 1 < nblocks) outfile->Printf("\n");
    }
    outfile->Printf("    -----------------------------------------\n");
}

}  // namespace

void print_si_matrix(const studio::Cassette&      cassette,
                     const char*                title,
                     const std::vector<double>& M,
                     int                        nsi,
                     const std::vector<int>&    K_indices) {
    if (nsi <= 0 || M.size() < static_cast<size_t>(nsi) * nsi) return;
    if (!si_matrix_reports(title, nsi)) return;
    print_si_matrix_body(cassette, title, [&](int i, int j) {
        return M[static_cast<size_t>(i) * nsi + j];
    }, nsi, K_indices);
}

void print_si_matrix(const studio::Cassette&   cassette,
                     const char*             title,
                     const BlockedMatrix&    M,
                     int                     nsi,
                     const std::vector<int>& K_indices) {
    if (nsi <= 0 || M.n != nsi) return;
    if (!si_matrix_reports(title, nsi)) return;
    print_si_matrix_body(cassette, title, [&](int i, int j) { return M.at(i, j); },
                         nsi, K_indices);
}

}  // namespace report
}  // namespace reks
}  // namespace psi
