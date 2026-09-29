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
                        const std::vector<int>& active_mo_indices) {
    if (!reports(2)) return;
    const int N = sa.n_electrons();
    const int M = sa.n_active_orbitals();
    outfile->Printf("    REKS Studio Setup\n");
    outfile->Printf("    -----------------\n");
    outfile->Printf("      Variant            REKS(%d,%d)  spin %d  (%s)\n",
                    N, M, spin, spin_name(spin).c_str());
    outfile->Printf("      Active space       %d electrons in %d orbitals,  core %d\n",
                    N, M, n_core);
    // 1-based MO index + irrep ("A": REKS forces C1).
    outfile->Printf("      Active MO indices  ");
    for (int idx : active_mo_indices) outfile->Printf("%dA ", idx + 1);
    outfile->Printf("\n\n");
}

void print_sector_map(const std::vector<int>& sector_2S,
                      const std::vector<int>& sa_counts,
                      const std::vector<int>& si_counts,
                      const std::vector<int>& n_generations) {
    if (!reports(2)) return;
    outfile->Printf("    REKS Sector Map\n");
    outfile->Printf("    ---------------\n");
    for (size_t s = 0; s < sector_2S.size(); ++s) {
        const std::string sa = sa_counts[s] > 0
            ? "SA configs " + std::to_string(sa_counts[s]) : std::string("SA-empty");
        const std::string si = si_counts[s] > 0 ? std::to_string(si_counts[s])
                                                : std::string("-");
        outfile->Printf("      sector %d : 2S=%d  %-13s SI cassettes %-3s generations %d\n",
                        static_cast<int>(s), sector_2S[s], sa.c_str(), si.c_str(),
                        n_generations[s]);
    }
    outfile->Printf("\n");
}

void print_pairing_schemes(const studio::Cassette& sa, bool show_triplet) {
    if (!reports(2)) return;
    outfile->Printf("    Pairing schemes (GVB(2,2) geminal pairs)\n\n");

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
    outfile->Printf("    SA pool\n");
    outfile->Printf("    -------\n\n");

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
                   const studio::Cassette& sa_cassette,
                   const std::vector<int>& sector_2S) {
    if (!reports(2)) return;
    std::vector<int> sa_set(sa_cassette.K_indices);
    std::sort(sa_set.begin(), sa_set.end());
    const bool multi_sector = sa_cassette.n_sectors() > 1;

    std::vector<size_t> show;
    for (size_t e = 0; e < si_cassettes.size(); ++e) {
        std::vector<int> ks(si_cassettes[e].K_indices);
        std::sort(ks.begin(), ks.end());
        if (ks != sa_set) show.push_back(e);
    }
    if (show.empty()) return;

    outfile->Printf("    SI pool\n");
    outfile->Printf("    -------\n\n");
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
        // Display-only report-cap note; dim above remains the true cassette dimension.
        std::string cap_note;
        if (c.report_states > 0)
            cap_note = "  report: first " + std::to_string(c.report_states) + " state(s)";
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

void print_adiabatic_energies(const reks::SIResult& sir) {
    if (!reports(2)) return;
    const int n_print = sir.n_report();
    if (n_print < 1) return;

    outfile->Printf("\n    %s Adiabatic State Energies\n", next_table_tag().c_str());
    outfile->Printf("    ------------------------\n");
    for (int i = 0; i < n_print; ++i) {
        outfile->Printf("      SSR State S%-2d  %20.12f Ha\n", i, sir.energies[i]);
    }
    const int n_null = sir.n_states - sir.n_physical - sir.n_ghost;
    if (n_null > 0) {
        outfile->Printf("\n      Note: %d of %d SI configurations linearly dependent "
                        "(overlap null-space); %d root(s) removed, %d physical state(s).\n",
                        n_null, sir.n_states, n_null, sir.n_physical);
    }
    if (sir.n_ghost > 0) {
        outfile->Printf("\n      Note: %d root(s) more than %.0f Ha above S0 removed as ghosts of "
                        "nearly dependent SI configurations; %d physical state(s).\n",
                        sir.n_ghost, reks::constants::SI_GHOST_WINDOW, sir.n_physical);
    }
    if (n_print < sir.n_physical && sir.report_cap > 0) {
        outfile->Printf("\n      Note: reporting the first %d of %d physical state(s) "
                        "(SI_REKS_REPORT_STATES).\n", n_print, sir.n_physical);
    }
    outfile->Printf("    ------------------------\n");
}

void print_excitation_energies(const reks::SIResult& sir) {
    if (!reports(2)) return;
    const int n_print = sir.n_report();
    if (n_print < 2) return;

    outfile->Printf("\n    %s Excitation Energies (from S0)\n", next_table_tag().c_str());
    outfile->Printf("    -----------------------------\n");
    for (int i = 1; i < n_print; ++i) {
        const double dE = sir.energies[i] - sir.energies[0];
        outfile->Printf("      S0 -> S%-2d: Delta E = %12.6f Ha = %12.6f eV\n",
                        i, dE, dE * 27.21138624598);
    }
    outfile->Printf("    -----------------------------\n");
}

std::vector<HeisenbergCoupling> heisenberg(const std::vector<int>& spin2,
                                           const std::vector<double>& e_min) {
    std::vector<HeisenbergCoupling> out;
    for (size_t i = 0; i + 1 < spin2.size(); ++i) {
        if (spin2[i + 1] != spin2[i] + 2) continue;
        HeisenbergCoupling c;
        c.spin2_lo = spin2[i];
        c.spin2_hi = spin2[i + 1];
        c.e_lo = e_min[i];
        c.e_hi = e_min[i + 1];
        // 2 S_hi = spin2_hi.
        c.J = (c.e_lo - c.e_hi) / static_cast<double>(c.spin2_hi);
        out.push_back(c);
    }
    return out;
}

void print_heisenberg(const std::vector<HeisenbergCoupling>& couplings, const std::string& j_name,
                      const std::string& spins_name) {
    if (!reports(2) || couplings.empty()) return;
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { append_printf(buf, fmt, args...); };
    const char* rule = "    ----------------------------------------------------------------\n";
    put("\n    %s Heisenberg Exchange Coupling (H = -2J sum S_i.S_j, J > 0 ferromagnetic)\n",
        next_table_tag().c_str());
    buf.append(rule);
    buf.append("      J = (E_min(S) - E_min(S+1)) / (2(S+1)); E_min(S) = lowest SI root of 2S over the\n"
               "      configuration spaces used; effective pair J beyond two centres\n");
    put("      %-10s %20s %20s %14s %12s\n", "2S -> 2S'", "E_min(S) (Eh)", "E_min(S') (Eh)", "J (Eh)",
        "J (cm^-1)");
    for (const auto& c : couplings) {
        const std::string pair = std::to_string(c.spin2_lo) + " -> " + std::to_string(c.spin2_hi);
        put("      %-10s %20.12f %20.12f %14.8f %12.2f\n", pair.c_str(), c.e_lo, c.e_hi, c.J,
            c.J * pc_hartree2wavenumbers);
    }
    buf.append(rule);
    put("      python: \"%s\" (1 x pairs), \"%s\" (pairs x [2S, 2S'])\n\n", j_name.c_str(),
        spins_name.c_str());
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

void print_ci_topography(const CITopography& t, const std::string& pair_label, int root_A,
                         int root_B, const std::string& topo_name, const std::string& g_name,
                         const std::string& h_name) {
    constexpr double kGapWarn = 1.0e-3;
    if (!reports(2)) return;
    if (std::abs(t.dE) > kGapWarn)
        outfile->Printf("\n    Warning: CI topography of pair %s at E_B - E_A = %.3e Eh > %.0e Eh;"
                        " the first-order cone model assumes a (near) degeneracy.\n",
                        pair_label.c_str(), t.dE, kGapWarn);
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { append_printf(buf, fmt, args...); };
    auto val = [](double v) {
        if (std::isnan(v)) return std::string("-");
        if (std::isinf(v)) return std::string(v > 0 ? "inf" : "-inf");
        std::string s;
        append_printf(s, "%.10e", v);
        return s;
    };
    const char* rule = "    ----------------------------------------------------------------\n";
    put("\n    %s Conical Intersection Topography, pair %s (A = root %d, B = root %d)\n",
        next_table_tag().c_str(), pair_label.c_str(), root_A, root_B);
    buf.append(rule);
    buf.append("      g = (G_B - G_A)/2, h = (E_B - E_A) d_AB rotated by phi to g~ . h~ = 0, |g~| >= |h~|;\n"
               "      x = g~/|g~|, y = h~/|h~|, s = (G_A + G_B)/2 (Eh/bohr, Cartesian)\n");
    const std::pair<const char*, double> rows[] = {
        {"|g~| (Eh/bohr)", t.norm_g},     {"|h~| (Eh/bohr)", t.norm_h},
        {"phi (rad)", t.phi},             {"s_x (Eh/bohr)", t.s_x},
        {"s_y (Eh/bohr)", t.s_y},         {"pitch delta_gh (Eh/bohr)", t.pitch},
        {"asymmetry Delta_gh", t.asym},   {"relative tilt sigma", t.tilt},
        {"tilt heading theta_s (rad)", t.heading},
        {"P (<1 peaked, >1 sloped)", t.P},
        {"B (<1 bifurcating, >1 single path)", t.B},
        {"E_B - E_A (Eh)", t.dE}};
    for (const auto& r : rows) {
        const std::string v = val(r.second);
        put("      %-36s %20s\n", r.first, v.c_str());
    }
    buf.append(rule);
    put("      python: \"%s\" (1 x 12, rows above in order), \"%s\" / \"%s\" (natom x 3)\n\n",
        topo_name.c_str(), g_name.c_str(), h_name.c_str());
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
/// returns false. nsi is the full config-axis dimension, uncapped by report_cap.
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
