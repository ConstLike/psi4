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
#include "reks_heff.h"
#include "reks_math.h"
#include "reks_si.h"
#include "reks_gradient_engine.h"
#include "reks_scf.h"
#include "reks_stage.h"

#include "psi4/libfock/jk.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/vector.h"
#include "psi4/psi4-dec.h"
#include "psi4/physconst.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <map>
#include <numeric>
#include <set>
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
"  Optional: sa_reks_configs defaults to the variant's built-in SA pool;\n"
"  si_reks_configs defaults to one cassette spanning the full config block of\n"
"  the run's lowest manifold; sa_reks_weights defaults to a uniform average;\n"
"  sa_reks_extra adds raw microstates [alpha(M)|beta(M)] to the SA ensemble only.\n"
"\n"
"  Bulk tokens (in place of indices/names): 'full' selects the whole manifold\n"
"  config block; a config type ('PPS', 'OSS', ...) selects every config of that\n"
"  type, e.g. si_reks_configs [['full']] or [['PPS', 'OSS']].\n"
"  'single-scheme:N' selects the configs of pairing scheme N and 'mixed-scheme:N'\n"
"  the SSR state set on scheme N (open-shell singlets from every scheme); the\n"
"  orthogonalized _SPS configs are the base and are included with either. Both default to 0\n"
"  and take several indices ('single-scheme-1-2-3' unions the three) or scheme\n"
"  classes relative to scheme 0: 'T' (one transposition of antibonding partners),\n"
"  'D<k>' (k disjoint transpositions), 'C<l>' (an l-cycle), e.g.\n"
"  si_reks_configs [[['mixed-scheme', 'single-scheme-0-T-D2']]]. Quote them, and\n"
"  in a PSithon input write the indices behind '-' or '_', since the PSithon array\n"
"  parser splits an element on ':'.\n"
"  'sps' selects the orthogonalized _SPS base and a pattern with '*' or '?' the names\n"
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

std::string orbital_list(studio::IntSpan s, const std::function<std::string(int)>& label) {
    std::string out;
    for (int j = 0; j < s.size(); ++j) out += (j ? "," : "") + label(s[j]);
    return out;
}

void append_doublet_label(std::string& out, studio::IntSpan dbl, const std::function<std::string(int)>& label) {
    if (!dbl.empty()) out += " & (" + orbital_list(dbl, label) + ")";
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
    std::string s;
    if (n_si > 0) s = std::to_string(n_si) + "SI-";
    s += std::to_string(n_sa) + "SA-REKS(" + std::to_string(sa_cassette.n_electrons()) + "," +
         std::to_string(sa_cassette.n_active_orbitals()) + ")";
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
    static const char* const letters[] = {"S", "D", "T", "Qa", "Q", "Sx", "Sp", "Oc", "N", "De", "U", "Du", "Tr"};
    if (spin2 < 0 || spin2 > 12)
        throw PSIEXCEPTION("REKS state_letter: no state label for 2S = " + std::to_string(spin2));
    return letters[spin2];
}

std::string state_label(int spin2, int k) {
    return state_letter(spin2) + std::to_string(k + state_first_index(spin2));
}

std::string pair_label(int spin2, int I, int J) {
    return state_label(spin2, I) + "->" + state_label(spin2, J);
}

std::string nac_label(int spin2, int I, int J) {
    return state_label(spin2, I) + "/" + state_label(spin2, J);
}

namespace {

// Spin 2S of each SI cassette by canonical index (set_cassette_spins).
std::vector<int> g_cassette_spins;

}  // namespace

void set_cassette_spins(const std::vector<int>& spin2_of_cassette) {
    g_cassette_spins = spin2_of_cassette;
}

std::string state_label(int spin2, int k, int cassette) {
    const std::string plain = state_label(spin2, k);
    if (cassette < 0 || cassette >= static_cast<int>(g_cassette_spins.size())) return plain;
    for (int e = 0; e < cassette; ++e)
        if (g_cassette_spins[e] == spin2) return plain + "[" + std::to_string(cassette) + "]";
    return plain;
}

std::string pair_label(int spin2, int I, int J, int cassette) {
    return state_label(spin2, I, cassette) + "->" + state_label(spin2, J, cassette);
}

std::string nac_label(int spin2, int I, int J, int cassette) {
    return state_label(spin2, I, cassette) + "/" + state_label(spin2, J, cassette);
}

void pair_columns(int spin2, int n_print, int n_rep, std::vector<int>& row,
                  std::vector<std::string>& head, int cassette) {
    row.clear();
    head.clear();
    for (int I = 0; I < n_print; ++I)
        for (int J = I + 1; J < n_print; ++J) {
            row.push_back(reks::si_pair_index(I, J, n_rep));
            head.push_back(pair_label(spin2, I, J, cassette));
        }
}

std::string spin_tag(int spin2) {
    return "2S=" + std::to_string(spin2) + " (" + spin_name(spin2) + ")";
}

std::string cassette_suffix(int K, int n_cassettes) {
    return n_cassettes > 1 ? ", cassette " + std::to_string(K) : std::string();
}

// Indices j by descending |w_j|: the `count` largest with |w_j| >= floor, then every further one with
// |w_j| > cut.
std::vector<int> leading_configurations(const double* w, int n, int count, double floor, double cut) {
    std::vector<int> order;
    for (int j = 0; j < n; ++j)
        if (std::abs(w[j]) >= floor) order.push_back(j);
    std::stable_sort(order.begin(), order.end(),
                     [&](int a, int b) { return std::abs(w[a]) > std::abs(w[b]); });
    size_t m = 0;
    while (m < order.size() && (m < static_cast<size_t>(count) || std::abs(w[order[m]]) > cut)) ++m;
    order.resize(m);
    return order;
}

std::string leading_rule_text(int count, double floor_pct, double cut_pct) {
    std::string s;
    append_printf(s, "the %d largest |w_j| >= %g %%, then every further |w_j| > %g %%", count, floor_pct, cut_pct);
    return s;
}

void strip_negative_zeros(std::string& text) {
    const size_t n = text.size();
    auto digit = [&](size_t i) { return i < n && text[i] >= '0' && text[i] <= '9'; };
    for (size_t i = 0; i < n; ++i) {
        if (text[i] != '-' || !digit(i + 1)) continue;
        if (i > 0) {
            const unsigned char p = static_cast<unsigned char>(text[i - 1]);
            if (std::isalnum(p) || p == '_' || p == '.') continue;
        }
        size_t j = i + 1;
        bool zero = true;
        for (; digit(j); ++j) zero = zero && text[j] == '0';
        if (j < n && text[j] == '.')
            for (++j; digit(j); ++j) zero = zero && text[j] == '0';
        if (!zero) {
            i = j - 1;
            continue;
        }
        if (j < n && (text[j] == 'e' || text[j] == 'E')) {
            size_t k = j + 1;
            if (k < n && (text[k] == '+' || text[k] == '-')) ++k;
            if (digit(k)) {
                while (digit(k)) ++k;
                j = k;
            }
        }
        text[i] = ' ';
        i = j - 1;
    }
}

void print_text(std::string& buf) {
    strip_negative_zeros(buf);
    outfile->Printf(buf);
}

namespace {

// Number of doubly occupied core orbitals; -1 until set.
int g_n_core = -1;

// Definition text as printed: "A[(core) X ]" -> "A[(core) X]", and "A[X]" when the run has
// no core orbitals.
std::string display_definition(std::string d) {
    for (size_t p = d.find(" ]"); p != std::string::npos; p = d.find(" ]", p)) d.erase(p, 1);
    // Geminals print as Phi_ (the catalog writes Psi_).
    for (size_t p = d.find("Psi_"); p != std::string::npos; p = d.find("Psi_", p + 4))
        d.replace(p, 4, "Phi_");
    if (g_n_core == 0)
        for (size_t p = d.find("(core) "); p != std::string::npos; p = d.find("(core) ", p))
            d.erase(p, 7);
    return d;
}

std::string config_def(const studio::Cassette& c, int K) {
    const char* d = c.config_definition(K);
    return (d != nullptr) ? display_definition(d) : std::string();
}

// config_def without the catalog tag " <spin-projected>" of an orthogonalized (_SPS) member.
std::string untagged_def(const studio::Cassette& c, int K) {
    std::string def = config_def(c, K);
    const std::string tag = " <spin-projected>";
    if (def.size() >= tag.size() && def.compare(def.size() - tag.size(), tag.size(), tag) == 0)
        def.resize(def.size() - tag.size());
    return def;
}

// Member index k of an orthogonalized set, read off the name suffix "_SPS_<k>"; -1 otherwise.
int sps_member(const std::string& name) {
    const size_t p = name.find("_SPS_");
    if (p == std::string::npos) return -1;
    const std::string k = name.substr(p + 5);
    if (k.empty() || k.size() > 6 || k.find_first_not_of("0123456789") != std::string::npos)
        return -1;
    return std::stoi(k);
}

// Closing words of the definition of an orthogonalized-set member k > 0.
std::string sps_tail(const std::string& name) {
    return sps_member(name) > 0 ? " (orthogonalized to the preceding members)" : std::string();
}

// Unit counts of a configuration type read off its catalog name (generator naming, width-2
// geminals): '_'-separated words, PPS = the remaining pairs perfectly paired (Phi_0);
// <m>OSS = m open-shell singlet pairs (Phi_1) and <m>DES = m doubly excited pairs (Phi_2),
// multiplier m = "", D, T, Q, Qu, S, Sp, O, N for 1..9; a word of k letters T = k triplet
// pairs. The closing index, "_SPS_<k>" of an orthogonalized set and the doublet placement
// "_D<x>" are not part of the type.
struct ConfigType {
    bool ok = false;
    bool sps = false;
    bool pps = false;
    int n_triplet = 0;
    int n_open = 0;
    int n_excited = 0;
};

int family_multiplier(const std::string& prefix) {
    static const char* const prefixes[] = {"", "D", "T", "Q", "Qu", "S", "Sp", "O", "N"};
    for (int m = 0; m < 9; ++m)
        if (prefix == prefixes[m]) return m + 1;
    return 0;
}

ConfigType config_type(const std::string& name) {
    ConfigType t;
    std::string s = name;
    const size_t placement = studio::doublet_placement_pos(s.c_str());
    if (placement != std::string::npos) s.erase(placement, 3);
    const size_t sps = s.find("_SPS_");
    if (sps != std::string::npos) {
        t.sps = true;
        s.resize(sps);
    } else {
        while (!s.empty() && std::isdigit(static_cast<unsigned char>(s.back()))) s.pop_back();
    }
    if (s.empty()) return ConfigType{};
    if (s.back() == 'd') s.pop_back();  // suffix d: units coupled with the SOMO spin
    auto ends_with = [](const std::string& w, const std::string& suffix) {
        return w.size() >= suffix.size() &&
               w.compare(w.size() - suffix.size(), suffix.size(), suffix) == 0;
    };
    size_t start = 0;
    while (start <= s.size()) {
        size_t end = s.find('_', start);
        if (end == std::string::npos) end = s.size();
        const std::string word = s.substr(start, end - start);
        start = end + 1;
        if (word == "PPS") {
            t.pps = true;
            continue;
        }
        if (!word.empty() && word.find_first_not_of('T') == std::string::npos) {
            t.n_triplet += static_cast<int>(word.size());
            continue;
        }
        const bool open = ends_with(word, "OSS");
        if (!open && !ends_with(word, "DES")) return ConfigType{};
        const int m = family_multiplier(word.substr(0, word.size() - 3));
        if (m == 0) return ConfigType{};
        (open ? t.n_open : t.n_excited) += m;
    }
    t.ok = true;
    return t;
}

// "2 triplet pairs and 1 open-shell singlet pair" from the unit counts of t.
std::string unit_counts_text(const ConfigType& t) {
    std::vector<std::string> parts;
    auto add = [&](int n, const char* what) {
        if (n > 0) parts.push_back(std::to_string(n) + " " + what + (n == 1 ? " pair" : " pairs"));
    };
    add(t.n_triplet, "triplet");
    add(t.n_open, "open-shell singlet");
    add(t.n_excited, "doubly excited");
    std::string s;
    for (size_t i = 0; i < parts.size(); ++i)
        s += (i == 0 ? "" : (i + 1 == parts.size() ? " and " : ", ")) + parts[i];
    return s;
}

// Signed coefficient and component name of each "+c*NAME" word of a combination definition;
// false when a word does not read that way.
struct CombinationTerm {
    double c;
    std::string name;
};

bool parse_combination(const std::string& def, std::vector<CombinationTerm>& terms) {
    terms.clear();
    size_t start = 0;
    while (start < def.size()) {
        size_t end = def.find(' ', start);
        if (end == std::string::npos) end = def.size();
        const std::string word = def.substr(start, end - start);
        start = end + 1;
        if (word.empty()) continue;
        if (word[0] != '+' && word[0] != '-') return false;
        char* stop = nullptr;
        const double c = std::strtod(word.c_str(), &stop);
        if (stop == nullptr || *stop != '*' || stop[1] == '\0') return false;
        terms.push_back({c, std::string(stop + 1)});
    }
    return !terms.empty();
}

// Projections (m_1 .. m_n), m_i in {-1, 0, +1}, with sum 0, in ascending lexicographic
// order: the component order of a catalog coupling of n triplet pairs to M_S = 0.
void ms_zero_tuples(int n, std::vector<int>& prefix, int sum,
                    std::vector<std::vector<int>>& out) {
    const int left = n - static_cast<int>(prefix.size());
    if (left == 0) {
        if (sum == 0) out.push_back(prefix);
        return;
    }
    for (int m = -1; m <= 1; ++m) {
        if (std::abs(sum + m) > left - 1) continue;
        prefix.push_back(m);
        ms_zero_tuples(n, prefix, sum + m, out);
        prefix.pop_back();
    }
}

// |c| of the product of triplet pairs with projections m in the stretched state
// |S = n, M_S = 0> of n coupled triplet pairs:
//   |c| = sqrt( prod_i binom(2, 1 + m_i) / binom(2n, n) ).
double stretched_coefficient(const std::vector<int>& m) {
    const int n = static_cast<int>(m.size());
    double num = 1.0, den = 1.0;
    for (int i : m) num *= (i == 0) ? 2.0 : 1.0;
    for (int k = 1; k <= n; ++k) den *= static_cast<double>(n + k) / k;
    return std::sqrt(num / den);
}

// Definition of config K of cassette c (spin 2S), one line per summand. An antisymmetrized
// product prints as the catalog gives it. A combination of pair products, whose components
// the catalog names only by generator-internal configurations, prints one product per line:
// the pairing scheme is the one of the geminals whose FONs the config reads (Phi_0, or
// Phi_2 for a DES type), the other pairs of the scheme are its triplet pairs, and the
// components are the M_S = 0 projections of the stretched coupling 2S = 2 n_T, checked
// against the catalog coefficients. An orthogonalized (_SPS) set of triplet pairs only is
// the unique state of spin n_T over all active orbitals and prints on scheme 0. Anything
// else prints its unit counts. The catalog tag " <spin-projected>" is dropped.
std::vector<std::string> definition_lines(const studio::Cassette& c, int K, int spin2) {
    const std::string def = untagged_def(c, K);
    if (def.empty() || def.compare(0, 2, "A[") == 0) return {def};

    std::vector<CombinationTerm> terms;
    if (!parse_combination(def, terms)) return {def};
    const std::string name = si_config_name(c, K);
    const ConfigType t = config_type(name);
    const studio::GeminalTemplate* tpl = c.geminal_templates();

    auto read_geminals = [&]() {
        const studio::ConfigDepView dep = c.config_dep(K);
        std::vector<int> closed;
        for (int gen = 0; gen < studio::kMaxGen; ++gen)
            for (int g : dep.geminal_reads[gen])
                if (std::find(closed.begin(), closed.end(), g) == closed.end()) closed.push_back(g);
        return closed;
    };

    // One triplet pair coupled with the doublet to 2S = 1 or 3: the two components are the
    // M_S = 1/2 Clebsch-Gordan terms sqrt(2/3), sqrt(1/3) of that product, printed on one line.
    // The SOMO prints Phi_D(s); a doublet of width K > 1 prints Phi_Dx(window), x its placement
    // ("_D<x>" of the name, else aufbau), and needs the scheme fixed by the geminals the config
    // reads or by a single pairing scheme.
    auto rebuild_somo = [&]() -> std::vector<std::string> {
        const int K_dbl = c.doublet_orbitals(0).size();
        if (!t.ok || t.n_open > 0 || t.n_triplet != 1 || (spin2 != 1 && spin2 != 3) || tpl == nullptr ||
            terms.size() != 2 || K_dbl == 0)
            return {};
        for (const CombinationTerm& term : terms)
            if (std::abs(std::abs(term.c) - std::sqrt(2.0 / 3.0)) > 1e-4 &&
                std::abs(std::abs(term.c) - std::sqrt(1.0 / 3.0)) > 1e-4)
                return {};
        const std::vector<int> closed = read_geminals();
        const int scheme = closed.empty() ? 0 : tpl[closed[0]].scheme;
        if (K_dbl > 1 && closed.empty())
            for (int g = 0; g < c.n_geminals(); ++g)
                if (tpl[g].scheme != scheme) return {};
        std::string closed_part, triplet_part;
        for (int g = 0; g < c.n_geminals(); ++g) {
            if (tpl[g].scheme != scheme) continue;
            if (tpl[g].orb_n != 2) return {};
            const std::string pair = "(" + orbital_list(c.geminal_orbital_span(g)) + ")";
            if (std::find(closed.begin(), closed.end(), g) != closed.end()) {
                closed_part += (t.n_excited > 0 ? "Phi_2" : "Phi_0") + pair + " * ";
            } else {
                if (!triplet_part.empty()) return {};
                triplet_part = pair;
            }
        }
        if (triplet_part.empty()) return {};
        const studio::IntSpan dbl = c.doublet_orbitals(scheme);
        std::string doublet = "Phi_D(";
        if (K_dbl > 1) {
            const size_t pos = studio::doublet_placement_pos(name.c_str());
            const char x = pos != std::string::npos ? name[pos + 2] : 'a' + c.doublet_aufbau_slot(scheme);
            doublet = std::string("Phi_D") + x + "(";
        }
        doublet += orbital_list(dbl);
        return {display_definition("A[(core) " + closed_part + "[Phi_T" + triplet_part + " x " + doublet + ")]_" +
                                   state_letter(spin2) + "]")};
    };

    auto rebuild = [&]() -> std::vector<std::string> {
        if (!t.ok || t.n_open > 0 || 2 * t.n_triplet != spin2 || tpl == nullptr) return {};
        const std::vector<int> closed = read_geminals();
        if (closed.empty() && !t.sps) return {};
        const int scheme = closed.empty() ? 0 : tpl[closed[0]].scheme;
        for (int g : closed)
            if (tpl[g].scheme != scheme) return {};
        std::vector<int> units;
        for (int g = 0; g < c.n_geminals(); ++g) {
            if (tpl[g].scheme != scheme) continue;
            if (tpl[g].orb_n != 2) return {};
            units.push_back(g);
        }
        const int n_closed = static_cast<int>(closed.size());
        if (static_cast<int>(units.size()) != n_closed + t.n_triplet) return {};
        if (t.n_excited != 0 && t.n_excited != n_closed) return {};
        std::vector<std::vector<int>> tuples;
        std::vector<int> prefix;
        ms_zero_tuples(t.n_triplet, prefix, 0, tuples);
        if (tuples.size() != terms.size()) return {};
        for (size_t i = 0; i < terms.size(); ++i)
            if (std::abs(std::abs(terms[i].c) - stretched_coefficient(tuples[i])) > 1e-4) return {};

        const char* closed_fn = t.n_excited > 0 ? "Phi_2" : "Phi_0";
        std::vector<std::string> lines;
        for (size_t i = 0; i < terms.size(); ++i) {
            std::string line;
            append_printf(line, "%+.4f A[(core) ", terms[i].c);
            int k = 0;
            for (size_t u = 0; u < units.size(); ++u) {
                const int g = units[u];
                const bool is_closed = std::find(closed.begin(), closed.end(), g) != closed.end();
                std::string fn = closed_fn;
                if (!is_closed) {
                    const int m = tuples[i][k++];
                    fn = m > 0 ? "Phi_Tp" : (m < 0 ? "Phi_Tm" : "Phi_To");
                }
                line += (u ? " * " : "") + fn + "(" + orbital_list(c.geminal_orbital_span(g)) + ")";
            }
            line += "]";
            lines.push_back(display_definition(line));
        }
        return lines;
    };

    std::vector<std::string> lines = rebuild_somo();
    if (lines.empty()) lines = rebuild();
    if (!lines.empty()) return lines;
    std::string text = "combination of " + std::to_string(terms.size()) + " pair products";
    if (t.ok) text += " of " + unit_counts_text(t);
    text += ", coupled to 2S=" + std::to_string(spin2) +
            " (the catalog does not name its pair products)";
    return {text};
}

// Number of upper-triangle entries |S_ij| >= 1e-12 over the S tiles.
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

/// Label of active orbital p: MO active_mo_indices[p] (0-based) printed 1-based with irrep "A"
/// (REKS forces C1), then its active letter: "8A(b)".
std::string active_mo_label(const std::vector<int>& active_mo_indices, int p) {
    return std::to_string(active_mo_indices[p] + 1) + "A(" + orbital_label(p) + ")";
}

/// Orbital transitions of config K of cassette c relative to all pairs Phi_0, read off its
/// displayed catalog definition; active orbital p labelled by active_mo_label. Per non-Phi_0
/// pair (p,q), joined by ", ":
///   Phi_1, Phi_To/Tp/Tm -> "8A(b)->10A(d)",  Phi_2 -> "8A(b),8A(b)->10A(d),10A(d)".
/// "" for an all-Phi_0 config, a combination of pair products, a config without a catalog
/// definition, or a definition not of this form.
std::string config_excitation(const studio::Cassette& c, int K,
                              const std::vector<int>& active_mo_indices) {
    const std::string def = untagged_def(c, K);
    if (def.compare(0, 2, "A[") != 0) return "";
    const int n_act = static_cast<int>(active_mo_indices.size());
    auto mo = [&](char letter) -> std::string {
        const int p = letter - 'a';
        if (p < 0 || p >= n_act) return "";
        return active_mo_label(active_mo_indices, p);
    };
    std::string out;
    const std::string key = "Phi_";
    for (size_t pos = def.find(key); pos != std::string::npos; pos = def.find(key, pos)) {
        pos += key.size();
        if (def.compare(pos, 2, "D(") == 0) continue;  // the SOMO doublet excites nothing
        if (studio::definition_placement_at(def.c_str() + pos)) {
            // Doublet Phi_Dx(window): off its aufbau orbital u (electron: first, hole: last) the
            // electron moves u -> x, the hole x -> u, i.e. the electron x -> u.
            const size_t close = def.find(')', pos);
            if (close == std::string::npos) return "";
            std::vector<char> window;
            for (size_t i = pos + 3; i < close; i += 2) window.push_back(def[i]);
            const int x = def[pos + 1] - 'a';
            if (window.empty() || x >= static_cast<int>(window.size()) || c.doublet(0) == nullptr) return "";
            const bool hole = studio::is_hole_unit(*c.doublet(0));
            const int u = c.doublet_aufbau_slot(0);
            pos = close + 1;
            if (x == u) continue;
            const std::string from = mo(window[hole ? x : u]);
            const std::string to = mo(window[hole ? u : x]);
            if (from.empty() || to.empty()) return "";
            out += (out.empty() ? "" : ", ") + from + "->" + to;
            continue;
        }
        const size_t open = def.find('(', pos);
        if (open == std::string::npos || open + 5 > def.size() || def[open + 2] != ',' ||
            def[open + 4] != ')')
            return "";
        const std::string fn = def.substr(pos, open - pos);
        const std::string p = mo(def[open + 1]);
        const std::string q = mo(def[open + 3]);
        if (p.empty() || q.empty()) return "";
        pos = open + 5;
        std::string unit;
        if (fn == "0") continue;
        if (fn == "1" || fn == "To" || fn == "Tp" || fn == "Tm")
            unit = p + "->" + q;
        else if (fn == "2")
            unit = p + "," + p + "->" + q + "," + q;
        else
            return "";
        out += (out.empty() ? "" : ", ") + unit;
    }
    return out;
}

/// Active-orbital content of configuration K of cassette c when its catalog definition is a
/// combination of pair products (config_excitation covers the single products): the pairs of
/// one pairing scheme, the scheme of the geminals whose FONs K reads (scheme 0 when it reads
/// none). A read geminal (p,q) is closed shell: Phi_0 (nothing printed) or, for a DES type,
/// Phi_2 "p,p->q,q"; every other pair of the scheme is a triplet pair "p->q".
/// Active orbital p labelled by active_mo_label. "" unless every pair has two orbitals, the
/// name has no open-shell singlet pair and 2 x (triplet pairs) = spin2.
std::string combination_excitation(const studio::Cassette& c, int K, int spin2,
                                   const std::vector<int>& active_mo_indices) {
    const char* def = c.config_definition(K);
    if (def == nullptr || std::string(def).compare(0, 2, "A[") == 0) return "";
    const std::string name = si_config_name(c, K);
    if (name.find("OSS") != std::string::npos) return "";
    const studio::GeminalTemplate* tpl = c.geminal_templates();
    if (tpl == nullptr) return "";
    const studio::ConfigDepView dep = c.config_dep(K);
    std::vector<int> closed;
    for (int gen = 0; gen < studio::kMaxGen; ++gen)
        for (int g : dep.geminal_reads[gen])
            if (std::find(closed.begin(), closed.end(), g) == closed.end()) closed.push_back(g);
    const int scheme = closed.empty() ? 0 : tpl[closed[0]].scheme;
    for (int g : closed)
        if (tpl[g].scheme != scheme) return "";
    const int n_act = static_cast<int>(active_mo_indices.size());
    auto mo = [&](int p) { return active_mo_label(active_mo_indices, p); };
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

/// Orbital transitions of config K (spin 2S = spin2): config_excitation, else combination_excitation.
std::string config_transition(const studio::Cassette& c, int K, int spin2,
                              const std::vector<int>& active_mo_indices) {
    const std::string exc = config_excitation(c, K, active_mo_indices);
    return exc.empty() ? combination_excitation(c, K, spin2, active_mo_indices) : exc;
}

}  // namespace

std::string leading_configs_text(const studio::Cassette& c, const std::vector<int>& order, const double* w,
                                 int spin2, const std::vector<int>& active_mo_indices) {
    std::string out;
    for (int j : order) {
        const int K = c.K_indices[j];
        append_printf(out, "%s%s(%.1f)", out.empty() ? "" : "; ", si_config_name(c, K).c_str(), 100.0 * w[j]);
        const std::string transition = config_transition(c, K, spin2, active_mo_indices);
        if (!transition.empty()) out += " " + transition;
    }
    return out;
}

std::string banner_text(const std::vector<std::string>& lines) {
    constexpr int kLeft = 3;
    constexpr int kWidth = 73;
    const std::string rule = std::string(kLeft, ' ') + std::string(kWidth, '=') + "\n";
    std::string buf = "\n" + rule + "\n";
    for (const std::string& s : lines) {
        if (s.empty()) {
            buf += "\n";
            continue;
        }
        const int pad = kLeft + std::max(0, (kWidth - static_cast<int>(s.size())) / 2);
        buf += std::string(pad, ' ') + s + "\n";
    }
    return buf + "\n" + rule;
}

void print_studio_banner() {
    if (!reports(2)) return;
    outfile->Printf(banner_text({"REKS Studio", "",
                                 "Spin-Restricted Ensemble-referenced Kohn-Sham DFT",
                                 "State-Averaged (SA-REKS) and "
                                 "State-Interaction (SI-SA-REKS = SSR)",
                                 "", "Konstantin Komarov, Michael Filatov, Seung Kyu Min", "",
                                 "Ulsan National Institute of Science and Technology (UNIST), "
                                 "South Korea"}));
}

void print_studio_setup(const studio::Cassette& sa, int spin, int n_core,
                        const std::vector<int>& active_mo_indices,
                        const std::vector<std::pair<std::string, std::string>>& solver) {
    g_n_core = n_core;
    if (!reports(2)) return;
    const int N = sa.n_electrons();
    const int M = sa.n_active_orbitals();
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { append_printf(buf, fmt, args...); };
    buf.append("\n  ==> REKS Studio setup <==\n\n");
    put("      %-22sREKS(%d,%d), %s\n", "SA ensemble", N, M, spin_tag(spin).c_str());
    if (!g_cassette_spins.empty()) {
        std::string spins;
        for (size_t e = 0; e < g_cassette_spins.size(); ++e)
            spins += (e ? ", " : "") + std::to_string(g_cassette_spins[e]);
        put("      %-22s2S = %s (SI pools)\n", "SI cassettes", spins.c_str());
    }
    put("      %-22s%d electrons in %d orbitals, %d doubly occupied core orbitals\n",
        "Active space", N, M, n_core);
    std::string mos;
    for (size_t i = 0; i < active_mo_indices.size(); ++i)
        mos += (i ? ", " : "") + active_mo_label(active_mo_indices, static_cast<int>(i));
    put("      %-22s%s\n", "Active MO indices", mos.c_str());
    for (const auto& [key, value] : solver) append_key_value(buf, key, value);
    outfile->Printf(buf);
}

void print_pairing_schemes(const studio::Cassette& sa, bool show_triplet) {
    if (!reports(2)) return;
    outfile->Printf("\n   => Pairing schemes (geminal orbitals) <=\n\n");

    const studio::GeminalTemplate* tpl = sa.geminal_templates();
    const int ng = sa.n_geminals();
    std::vector<int> scheme_order;
    // Geminal legend blocks keyed by (width, hole).
    std::vector<std::pair<int, bool>> blocks;
    for (int g = 0; g < ng; ++g) {
        const int s = tpl[g].scheme;
        if (std::find(scheme_order.begin(), scheme_order.end(), s) == scheme_order.end())
            scheme_order.push_back(s);
        const std::pair<int, bool> key{sa.geminal_width(g), sa.is_hole(g)};
        if (std::find(blocks.begin(), blocks.end(), key) == blocks.end()) blocks.push_back(key);
    }
    std::sort(blocks.begin(), blocks.end());
    const bool any_hole = std::any_of(blocks.begin(), blocks.end(), [](const auto& b) { return b.second; });
    const bool any_electron = std::any_of(blocks.begin(), blocks.end(), [](const auto& b) { return !b.second; });
    // Above kFullListMaxActive: the first kSchemesListed schemes, "...", the last scheme.
    const size_t n_scheme = scheme_order.size();
    const bool cut = sa.n_active_orbitals() > kFullListMaxActive && n_scheme > kSchemesListed + 1;
    for (size_t i = 0; i < n_scheme; ++i) {
        if (cut && i >= kSchemesListed && i + 1 < n_scheme) {
            if (i == kSchemesListed) outfile->Printf("      ...\n");
            continue;
        }
        const int s = scheme_order[i];
        std::string gems;
        bool first = true;
        for (int g = 0; g < ng; ++g) {
            if (tpl[g].scheme != s) continue;
            if (!first) gems += " & ";
            gems += "(" + orbital_list(sa.geminal_orbital_span(g)) + ")";
            first = false;
        }
        append_doublet_label(gems, sa.doublet_orbitals(s));
        outfile->Printf("      Scheme %d: %s\n", s, gems.c_str());
    }

    std::string buf;
    auto put = [&](const char* fmt, auto... args) { append_printf(buf, fmt, args...); };
    const int K_dbl = sa.doublet_orbitals(0).size();
    if (K_dbl == 1)
        buf += "\n      Singly occupied orbital (SOMO) s\n"
               "          Phi_D(s)    = |s| [M_S=+1/2], |s_| [M_S=-1/2]\n"
               "          [Phi_T(p,q) x Phi_D(s)]_D = +sqrt(2/3) * Phi_Tp(p,q) * |s_|\n"
               "                                      -sqrt(1/3) * Phi_To(p,q) * |s|   [M_S=+1/2]\n"
               "          [Phi_T(p,q) x Phi_D(s)]_Qa = +sqrt(1/3) * Phi_Tp(p,q) * |s_|\n"
               "                                       +sqrt(2/3) * Phi_To(p,q) * |s|  [M_S=+1/2]\n";
    if (K_dbl > 1) {
        // Doublet of width K over (p1..pK), placement x = a, b, ... on p1, p2, ...:
        //   electron doublet (1 electron): Phi_Dx = |px|; aufbau x = a;
        //   hole doublet (2K-1 electrons): Phi_Dx = |p1..pK ; (p1..pK \ px)_|; aufbau x = K-th letter.
        const bool hole = studio::is_hole_unit(*sa.doublet(0));
        std::string args;
        for (int p = 1; p <= K_dbl; ++p) args += (p > 1 ? ",p" : "p") + std::to_string(p);
        if (hole) {
            put("\n      Hole doublet (1 hole, %d electrons) of width %d over (%s); x = a, b, ... places the hole "
                "on p1, p2, ...; aufbau x = %c\n", 2 * K_dbl - 1, K_dbl, args.c_str(), 'a' + sa.doublet_aufbau_slot(0));
            put("          Phi_Dx      = |%s,(%s \\ px)_| [M_S=+1/2]\n", args.c_str(), args.c_str());
        } else {
            put("\n      Doublet (1 electron) of width %d over (%s); x = a, b, ... places the electron on p1, p2, "
                "...; aufbau x = a\n", K_dbl, args.c_str());
            buf += "          Phi_Dx      = |px| [M_S=+1/2], |px_| [M_S=-1/2]\n";
        }
        buf += "          [Phi_T(p,q) x Phi_Dx]_D = +sqrt(2/3) * Phi_Tp(p,q) * Phi_Dx[M_S=-1/2]\n"
               "                                    -sqrt(1/3) * Phi_To(p,q) * Phi_Dx[M_S=+1/2]\n"
               "          [Phi_T(p,q) x Phi_Dx]_Qa = +sqrt(1/3) * Phi_Tp(p,q) * Phi_Dx[M_S=-1/2]\n"
               "                                     +sqrt(2/3) * Phi_To(p,q) * Phi_Dx[M_S=+1/2]\n";
    }
    for (const auto& blk : blocks) {
        const int K = blk.first;
        const bool hole = blk.second;
        if (K == 2) {
            buf += "\n      Geminals of the pair (p,q)\n"
                   "        Singlet, paired (two closed-shell microstates)\n"
                   "          Phi_0(p,q)  = +1/sqrt(2.0) * sqrt(n_p) * |p,p_|\n"
                   "                        -1/sqrt(2.0) * sqrt(n_q) * |q,q_|\n"
                   "          Phi_2(p,q)  = +1/sqrt(2.0) * sqrt(n_q) * |p,p_|\n"
                   "                        +1/sqrt(2.0) * sqrt(n_p) * |q,q_|\n"
                   "        Singlet open-shell\n"
                   "          Phi_1(p,q)  = +1/sqrt(2.0) * |p,q_|\n"
                   "                        +1/sqrt(2.0) * |q,p_|\n";
            if (show_triplet)
                buf += "        Triplet open-shell\n"
                       "          Phi_Tp(p,q) = |p,q|                        [M_S=+1]\n"
                       "          Phi_To(p,q) = +1/sqrt(2.0) * |p,q_|\n"
                       "                        -1/sqrt(2.0) * |q,p_|        [M_S=0]\n"
                       "          Phi_Tm(p,q) = |p_,q_|                      [M_S=-1]\n";
            buf += "        FON constraint: n_p + n_q = 2.0\n";
            continue;
        }
        // Width K over orbitals (p1..pK), pairs k = 1..C, C = K(K-1)/2, lexicographic (i,j), i < j;
        // signed FON amplitudes a_p = s_p sqrt(n_p), s_p the root signs of the geminal.
        //   Phi_S0      = sum_p a_p / sqrt(2) |p,p_|
        //   Phi_Sk      = sqrt(n_j / 2) |i,i_| - s_i s_j sqrt(n_i / 2) |j,j_|
        //               = s_j (a_j |i,i_| - a_i |j,j_|) / sqrt(2),  norm (n_i + n_j) / 2
        //   Phi_S(C+k)  = (|i,j_| + |j,i_|) / sqrt(2)
        //   Phi_Tko     = (|i,j_| - |j,i_|) / sqrt(2)   [M_S = 0]
        // Hole geminal (2K-2 electrons): variable h_p, a_p = s_p sqrt(h_p), and every determinant
        // |A;B| of the two-electron form becomes |A u C ; B u C|, C = U \ (A u B), U = {p1..pK}, so
        // |p,p_| -> |(U\p) ; (U\p)|.
        const char v = hole ? 'h' : 'n';
        // Determinant string: alpha orbitals ascending, then beta orbitals ascending (suffix _).
        auto det = [&](int a, int b) {
            std::vector<int> alpha, beta;
            if (hole) {
                for (int o = 1; o <= K; ++o) {
                    const bool core = a == b ? o != a : o != a && o != b;
                    if (core || (a != b && o == a)) alpha.push_back(o);
                    if (core || (a != b && o == b)) beta.push_back(o);
                }
            } else {
                alpha = {a};
                beta = {b};
            }
            std::string s = "|";
            for (size_t x = 0; x < alpha.size(); ++x) s += (x ? ",p" : "p") + std::to_string(alpha[x]);
            for (int o : beta) s += ",p" + std::to_string(o) + "_";
            return s + "|";
        };
        std::string args;
        for (int p = 1; p <= K; ++p) args += (p > 1 ? ",p" : "p") + std::to_string(p);
        std::vector<std::pair<int, int>> pairs;
        for (int i = 1; i <= K; ++i)
            for (int j = i + 1; j <= K; ++j) pairs.emplace_back(i, j);
        const int C = static_cast<int>(pairs.size());
        const std::string kind =
            hole ? "Hole geminal (2 holes, " + std::to_string(2 * K - 2) + " electrons)" : "Geminals";
        put("\n      %s of width %d over (%s); Phi_X(o1,...,o%d) takes p1 = o1, ..., p%d = o%d\n", kind.c_str(), K,
            args.c_str(), K, K, K);
        std::string plist;
        for (int k = 0; k < C; ++k)
            append_printf(plist, "%s%c = (p%d,p%d)", k ? ", " : "", 'a' + k, pairs[k].first, pairs[k].second);
        put("        Orbital pair x of the configs OSSx, DESx, Tx: %s\n", plist.c_str());
        put("        Signed FON amplitude a_p = s_p * sqrt(%c_p), s_p = +1 or -1 the root sign of orbital p\n", v);
        buf += "        Singlet, closed shell\n";
        for (int p = 1; p <= K; ++p)
            put("          %-12s%c +1/sqrt(2.0) * a_p%d * %s\n", p == 1 ? "Phi_S0" : "", p == 1 ? '=' : ' ', p,
                det(p, p).c_str());
        for (int k = 0; k < C; ++k) {
            const auto [i, j] = pairs[k];
            const std::string name = "Phi_S" + std::to_string(k + 1);
            put("          %-12s= s_p%d * ( +1/sqrt(2.0) * a_p%d * %s\n", name.c_str(), j, j, det(i, i).c_str());
            put("          %-12s           -1/sqrt(2.0) * a_p%d * %s )    norm (%c_p%d + %c_p%d)/2\n", "", i,
                det(j, j).c_str(), v, i, v, j);
        }
        buf += "        Singlet open-shell\n";
        for (int k = 0; k < C; ++k) {
            const auto [i, j] = pairs[k];
            const std::string name = "Phi_S" + std::to_string(C + k + 1);
            put("          %-12s= +1/sqrt(2.0) * %s +1/sqrt(2.0) * %s\n", name.c_str(), det(i, j).c_str(),
                det(j, i).c_str());
        }
        if (show_triplet) {
            buf += "        Triplet open-shell [M_S=0]\n";
            for (int k = 0; k < C; ++k) {
                const auto [i, j] = pairs[k];
                const std::string name = "Phi_T" + std::to_string(k + 1) + "o";
                put("          %-12s= +1/sqrt(2.0) * %s -1/sqrt(2.0) * %s\n", name.c_str(), det(i, j).c_str(),
                    det(j, i).c_str());
            }
        }
        std::string sum;
        for (int p = 1; p <= K; ++p) append_printf(sum, "%s%c_p%d", p > 1 ? " + " : "", v, p);
        put("        FON constraint: %s = 2.0\n", sum.c_str());
    }
    buf += "\n";
    if (!any_hole)
        append_legend(buf, "FON = fractional occupation number n_p of an active orbital (0..2); the FONs of a "
                           "geminal sum to 2.");
    else if (!any_electron)
        append_legend(buf, "FON = fractional occupation number of an active orbital; h_p = hole occupation "
                           "2 - n_p (0..2), the variable of the hole geminal; the h_p of the geminal sum to 2.");
    else
        append_legend(buf, "FON = fractional occupation number n_p of an active orbital (0..2), the variable of an "
                           "electron geminal; h_p = hole occupation 2 - n_p, the variable of a hole geminal; the "
                           "variables of a geminal sum to 2.");
    outfile->Printf(buf);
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
        rows.push_back({std::to_string(K), name, untagged_def(sa, K) + sps_tail(name), name, w});
    }
    for (int e = 0; e < sa_cassette.n_extra_microstates(); ++e) {
        const double w = sa_cassette.extra_weights[e];
        wsum += w;
        const std::string label = microstate_label(sa_cassette, sa_cassette.n_catalog_microstates() + e);
        rows.push_back({"", "Extra" + std::to_string(e + 1),
                        display_definition("A[(core) " + label + "]"), label, w});
    }

    int wname = 6;  // at least as wide as the "Config" header
    for (const Row& r : rows) wname = std::max(wname, static_cast<int>(r.name.size()));

    std::string buf;
    auto put = [&](const char* fmt, auto... args) { append_printf(buf, fmt, args...); };
    // Weight column as wide as the "sum = w" line under the bottom rule, values right-aligned
    // to it.
    std::string sum;
    append_printf(sum, "sum = %.6f", wsum);
    const int ww = static_cast<int>(sum.size());
    std::string head, body;
    append_printf(head, "      %4s  %-*s  %*s  %s\n", "Cat", wname, "Config", ww, "SA weight",
                  "Definition");
    for (const Row& r : rows)
        append_printf(body, "      %4s  %-*s  %*.6f  %s\n", r.k.c_str(), wname, r.name.c_str(), ww,
                      r.w, r.def.c_str());
    const std::string rule = fitted_rule(head + body);
    buf += head + rule + body + rule;
    put("      %4s  %-*s  %s\n\n", "", wname, "", sum.c_str());

    for (size_t i = 0; i < rows.size(); ++i)
        put(i == 0 ? "      E[SA-REKS] = %.6f * E(%s)\n" : "                 + %.6f * E(%s)\n",
            rows[i].w, rows[i].ename.c_str());
    buf.push_back('\n');
    append_legend(buf, std::string("Cat = catalog index of the configuration. A[...] = antisymmetrized product\n"
                                   "of the geminals (pairing schemes above)") +
                           (g_n_core > 0 ? " and the doubly occupied core orbitals (core)." : "."));
    outfile->Printf(buf);
}

void print_sa_energy_decomposition(const studio::Cassette&    sa_cassette,
                                   const std::vector<double>& e_config,
                                   const std::vector<double>& e_extra,
                                   double e_sa) {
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

    int wname = 10;  // at least as wide as the "E[SA-REKS]" row label
    for (const Row& r : rows) wname = std::max(wname, static_cast<int>(r.name.size()));

    // Field widths: name(wname) sp weight(11) sp E(20) sp w*E(22); the totals sit under w*E.
    const int prefix_w = wname + 1 + 11 + 1 + 20 + 1;
    std::string head, body;
    append_printf(head, "      %-*s %11s %20s %22s\n", wname, "Config", "SA weight",
                  "E(config) [Eh]", "w_SA * E(config) [Eh]");
    for (const Row& r : rows)
        append_printf(body, "      %-*s %11.6f %20.12f %22.12f\n", wname, r.name.c_str(), r.w,
                      r.e, r.w * r.e);
    const std::string rule = fitted_rule(head + body);

    std::string buf;
    append_subsection(buf, "SA-REKS energy decomposition");
    buf += head + rule + body + rule;
    append_printf(buf, "      %-*s%22.12f\n", prefix_w, "E[SA-REKS]", e_sa);
    strip_negative_zeros(buf);
    outfile->Printf(buf);
}

namespace {

// SI pool tables: every config up to kFullListMaxActive active orbitals, above it the first
// kPoolListPerType configs of each config type.
constexpr int kPoolListPerType = 2;

}  // namespace

void print_si_pool(const std::vector<studio::Cassette>& si_cassettes,
                   const std::vector<int>& print_order, const studio::Cassette& sa_cassette,
                   const std::vector<int>& sector_2S) {
    if (!reports(2) || print_order.empty()) return;
    auto spin_of = [&](const studio::Cassette& c) {
        const int s = c.sector();
        return (s >= 0 && s < static_cast<int>(sector_2S.size())) ? sector_2S[s] : 0;
    };
    auto storage = [](const studio::Cassette& c) -> std::string {
        const int dim = static_cast<int>(c.K_indices.size());
        if (c.store_states < 0 || c.store_states >= dim) return "all states";
        if (c.store_states == 0) return "none";
        return "first " + std::to_string(c.store_states) +
               (c.store_states == 1 ? " state" : " states");
    };

    int w_spin = 4, w_method = 6;
    for (int e : print_order) {
        const studio::Cassette& c = si_cassettes[static_cast<size_t>(e)];
        w_spin = std::max(w_spin, static_cast<int>(spin_tag(spin_of(c)).size()));
        w_method = std::max(w_method, static_cast<int>(method_label(
                                          sa_cassette, static_cast<int>(c.K_indices.size())).size()));
    }
    std::string head, rows;
    append_printf(head, "      %8s  %-*s%7s  %-*s  %s\n", "Cassette", w_spin, "Spin", "Configs",
                  w_method, "Method", "Wfn storage");
    for (int e : print_order) {
        const studio::Cassette& c = si_cassettes[static_cast<size_t>(e)];
        const int dim = static_cast<int>(c.K_indices.size());
        append_printf(rows, "      %8d  %-*s%7d  %-*s  %s\n", e, w_spin,
                      spin_tag(spin_of(c)).c_str(), dim, w_method,
                      method_label(sa_cassette, dim).c_str(), storage(c).c_str());
    }
    const std::string rule = fitted_rule(head + rows);
    std::string buf;
    append_subsection(buf, "SI pools");
    buf += head + rule + rows + rule;
    append_legend(buf, "kSI-lSA-REKS = SSR over k configurations in the orbitals of the "
                       "l-configuration SA ensemble;\n"
                       "Wfn storage = states stored on the wavefunction, written to *.npy by wfn.to_file "
                       "(SI_REKS_STORE_STATES).");

    // FON set and pairing scheme of the geminals the energy of configuration K reads
    // (fon_channel_name: n0 = set n, scheme 0; "-" for none).
    auto fon_sets = [](const studio::Cassette& c, int K) {
        const studio::ConfigDepView d = c.config_dep(K);
        const studio::GeminalTemplate* tpl = c.geminal_templates();
        std::string s;
        for (int gen = 0; gen < studio::kMaxGen; ++gen) {
            std::set<int> schemes;
            for (int g : d.geminal_reads[gen]) schemes.insert(tpl[g].scheme);
            for (int scheme : schemes)
                s += (s.empty() ? "" : ",") + studio::fon_channel_name(gen, c.sector(), scheme);
        }
        return s.empty() ? std::string("-") : s;
    };
    // Configs listed per cassette in ascending K, thinned by type above kFullListMaxActive.
    const bool by_type = sa_cassette.n_active_orbitals() > kFullListMaxActive;
    std::vector<std::vector<int>> listed(print_order.size());
    std::vector<int> n_types(print_order.size(), 0);
    for (size_t o = 0; o < print_order.size(); ++o) {
        const studio::Cassette& c = si_cassettes[static_cast<size_t>(print_order[o])];
        std::vector<int> ks = c.K_indices;
        std::sort(ks.begin(), ks.end());
        if (!by_type) {
            listed[o] = std::move(ks);
            continue;
        }
        std::map<std::string, int> per_type;
        for (int K : ks) {
            const char* type = c.config_type_name(K);
            int& n_of_type = per_type[type ? type : ""];
            if (n_of_type++ < kPoolListPerType) listed[o].push_back(K);
        }
        n_types[o] = static_cast<int>(per_type.size());
    }
    // One name column for every cassette, each table ruled to its own rows; a config defined by an
    // earlier cassette names that cassette.
    int wname = 6;  // at least as wide as the "Config" header
    int wset = 7;   // at least as wide as the "FON set" header
    for (size_t o = 0; o < print_order.size(); ++o) {
        const studio::Cassette& c = si_cassettes[static_cast<size_t>(print_order[o])];
        for (int K : listed[o]) {
            wname = std::max(wname, static_cast<int>(si_config_name(c, K).size()));
            wset = std::max(wset, static_cast<int>(fon_sets(c, K).size()));
        }
    }
    const std::string cont(6 + 4 + 2 + static_cast<size_t>(wname) + 2 + wset + 2, ' ');
    std::map<int, int> defined_in;
    std::vector<std::string> titles, bodies;
    std::string chead;
    append_printf(chead, "      %4s  %-*s  %-*s  %s\n", "Cat", wname, "Config", wset, "FON set",
                  "Definition");
    for (size_t o = 0; o < print_order.size(); ++o) {
        const int e = print_order[o];
        const studio::Cassette& c = si_cassettes[static_cast<size_t>(e)];
        const int spin2 = spin_of(c);
        std::string title, cbody;
        append_printf(title, "\n      Cassette %d, %s", e, spin_tag(spin2).c_str());
        if (by_type)
            append_printf(title, ": the first %d of each of %d config types, %zu of %zu configs", kPoolListPerType,
                          n_types[o], listed[o].size(), c.K_indices.size());
        title += "\n";
        for (int K : listed[o]) {
            const std::string name = si_config_name(c, K);
            append_printf(cbody, "      %4d  %-*s  %-*s  ", K, wname, name.c_str(), wset,
                          fon_sets(c, K).c_str());
            const auto it = defined_in.find(K);
            if (it != defined_in.end()) {
                append_printf(cbody, "(as in cassette %d)\n", it->second);
                continue;
            }
            defined_in.emplace(K, e);
            std::vector<std::string> lines = definition_lines(c, K, spin2);
            lines.back() += sps_tail(name);
            for (size_t l = 0; l < lines.size(); ++l)
                cbody += (l ? cont : std::string()) + lines[l] + "\n";
        }
        titles.push_back(title);
        bodies.push_back(cbody);
    }
    for (size_t i = 0; i < bodies.size(); ++i) {
        const std::string crule = fitted_rule(chead + bodies[i]);
        buf += titles[i] + chead + crule + bodies[i] + crule;
    }
    if (by_type)
        append_legend(buf, "Above " + std::to_string(kFullListMaxActive) +
                               " active orbitals each cassette lists the first " + std::to_string(kPoolListPerType) +
                               " configs of each config type;\nthe leading configs of each state carry their "
                               "orbital transitions in the Adiabatic states and State summary tables.");
    outfile->Printf(buf);
}

namespace {

// Append text split at its '\n': the first line starts with `head`, the others with
// head.size() spaces; trailing blanks of each line dropped.
void append_lines(std::string& buf, const std::string& head, const std::string& text) {
    size_t pos = 0;
    while (pos <= text.size()) {
        size_t end = text.find('\n', pos);
        if (end == std::string::npos) end = text.size();
        size_t last = end;
        while (last > pos && text[last - 1] == ' ') --last;
        if (pos == 0) buf.append(head);
        else buf.append(head.size(), ' ');
        buf.append(text, pos, last - pos);
        buf.push_back('\n');
        pos = end + 1;
    }
}

}  // namespace

void append_legend(std::string& buf, const std::string& text) {
    append_lines(buf, std::string(6, ' '), text);
}

void append_key_value(std::string& buf, const std::string& key, const std::string& value) {
    std::string head;
    append_printf(head, "      %-22s", key.c_str());
    append_lines(buf, head, value);
}

void append_subsection(std::string& buf, const std::string& title) {
    buf.append("\n   => ").append(title).append(" <=\n\n");
}

std::string table_rule(int width) { return "      " + std::string(width, '-') + "\n"; }

std::string fitted_rule(const std::string& lines) {
    constexpr int kIndent = 6;
    size_t widest = 0, start = 0;
    while (start < lines.size()) {
        size_t end = lines.find('\n', start);
        if (end == std::string::npos) end = lines.size();
        size_t last = end;
        while (last > start && lines[last - 1] == ' ') --last;
        widest = std::max(widest, last - start);
        start = end + 1;
    }
    return table_rule(std::max(0, static_cast<int>(widest) - kIndent));
}

void append_pair_rows(std::string& buf, int n, const std::function<void(int, int)>& row) {
    for (int I = 0; I + 1 < n; ++I) {
        if (I > 0) buf.push_back('\n');
        for (int J = I + 1; J < n; ++J) row(I, J);
    }
}

void append_value_table(std::string& buf, const std::string& corner,
                        const std::vector<std::string>& rows, const std::vector<std::string>& cols,
                        const std::function<double(int, int)>& value,
                        const std::vector<int>& group) {
    const int n_row = static_cast<int>(rows.size());
    const int n_col = static_cast<int>(cols.size());
    // Label column >= 10 and value columns >= 12 wide, each at least 2 blanks wider than its
    // widest text.
    int wl = std::max(10, static_cast<int>(corner.size()) + 2);
    for (const std::string& r : rows) wl = std::max(wl, static_cast<int>(r.size()) + 2);
    int wc = 12;
    for (const std::string& c : cols) wc = std::max(wc, static_cast<int>(c.size()) + 2);
    std::string head, body;
    append_printf(head, "      %-*s", wl, corner.c_str());
    for (int c = 0; c < n_col; ++c) append_printf(head, "%*s", wc, cols[c].c_str());
    head.push_back('\n');
    for (int r = 0; r < n_row; ++r) {
        if (r > 0 && !group.empty() && group[r] != group[r - 1]) body.push_back('\n');
        append_printf(body, "      %-*s", wl, rows[r].c_str());
        for (int c = 0; c < n_col; ++c) {
            const double v = value(r, c);
            if (std::isnan(v))
                append_printf(body, "%*s", wc, "-");
            else
                append_printf(body, "%*.6f", wc, v);
        }
        body.push_back('\n');
    }
    strip_negative_zeros(body);
    const std::string rule = fitted_rule(head + body);
    buf += head + rule + body + rule;
}

namespace {
// Nearly dependent configuration pairs: |S_ij| / sqrt(S_ii S_jj) above this bound.
constexpr double kNearDependent = 0.99;

// Largest |V_ij| over the configuration pairs with |S~_ij| > kNearDependent and the pair
// (i, j), in the normalized configurations (~):
//   S~_ij = S_ij / sqrt(S_ii S_jj),  H~_ii = H_ii / S_ii,  H~_ij = H_ij / sqrt(S_ii S_jj),
//   V_ij  = H~_ij - S~_ij (H~_ii + H~_jj)/2;
// i = -1 when no pair is that close.
struct NearDependentCoupling {
    double v = 0.0;
    int i = -1, j = -1;
};

NearDependentCoupling near_dependent_coupling(const reks::SIResult& sir) {
    NearDependentCoupling out;
    const reks::BlockedMatrix& S = sir.overlap;
    const reks::BlockedMatrix& H = sir.hamiltonian.blocks;
    for (int c = 0; c < S.n_blocks(); ++c) {
        const int b = S.dim(c);
        for (int r = 0; r < b; ++r)
            for (int s = r + 1; s < b; ++s) {
                const int i = S.blocks[c][r], j = S.blocks[c][s];
                const double s_ij = reks::normalized_overlap(sir, i, j);
                if (std::abs(s_ij) <= kNearDependent) continue;
                const double s_ii = S.at(i, i), s_jj = S.at(j, j);
                const double v = std::abs(H.at(i, j) / std::sqrt(s_ii * s_jj) -
                                          s_ij * 0.5 * (H.at(i, i) / s_ii + H.at(j, j) / s_jj));
                if (out.i < 0 || v > out.v) out = {v, i, j};
            }
    }
    return out;
}
}  // namespace

void print_si_hamiltonian(const reks::SIResult& sir, const studio::Cassette& cassette, int K,
                          int n_cassettes) {
    if (!reports(2)) return;
    // Catalog counters (sir.stats) are filled and printed from REKS_REPORT_LEVEL 3 up.
    const bool counters = reports(3);
    const reks::HamiltonianStats& st = sir.stats;
    const int n = sir.n_states;
    const long long n_pairs = 1LL * n * (n - 1) / 2;
    long long off_terms = 0;
    int reuse = 0;
    for (int c = 0; c < reks::HamiltonianStats::kChannels; ++c) {
        off_terms += st.terms[c];
        reuse += st.distinct[c];
    }
    auto name = [&](int i) { return si_config_name(cassette, cassette.K_indices[i]); };
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { append_printf(buf, fmt, args...); };

    // Key column 22 at the body indent, value column 7, annotation after a gutter of 2
    // (a longer value keeps the gutter).
    auto grid = [&](const char* key, const std::string& value, const std::string& note) {
        put("      %-22s%-7s  %s\n", key, value.c_str(), note.c_str());
    };
    append_subsection(buf, "SI Hamiltonian: dimension, matrix elements and eigenproblem" +
                               cassette_suffix(K, n_cassettes));
    put("      %-22s%d\n", "Configurations", n);
    grid("Microstates", std::to_string(cassette.microstates_active.size()),
         "entering the matrix elements of this cassette");
    {
        std::string note;
        append_printf(note, "diagonal %d, off-diagonal %lld", n, n_pairs);
        if (counters)
            append_printf(note, " (%lld coupled, %lld zero)", st.n_coupled, n_pairs - st.n_coupled);
        grid("Matrix elements", std::to_string(n + n_pairs), note);
    }
    if (counters) {
        std::string note;
        append_printf(note, "diagonal %lld, off-diagonal %lld (%lld FON factors)", st.diag_terms,
                      off_terms, st.fon_factors);
        grid("Terms", std::to_string(st.diag_terms + off_terms), note);
    }
    if (reports(4)) {
        const NearDependentCoupling nd = near_dependent_coupling(sir);
        if (nd.i >= 0)
            put("      %-22smax |V| = %.4f mEh over pairs with |S_ij|/sqrt(S_ii S_jj) > %.2f (%s / %s)\n",
                "Consistency", nd.v * 1000.0, kNearDependent, name(nd.i).c_str(), name(nd.j).c_str());
    }
    if (counters && n > 1)
        put("      %-22s%lld off-diagonal terms read %d distinct values\n", "Reuse", off_terms,
            reuse);
    strip_negative_zeros(buf);
    outfile->Printf(buf);
}

void print_si_eigenproblem(const reks::SIResult& sir, const heff::HeffResult* heff) {
    if (!reports(2)) return;
    const int n = sir.n_states;
    const reks::BlockedMatrix& S = sir.overlap;
    const int n_overlap = overlapping_pairs(S);
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { append_printf(buf, fmt, args...); };
    const double diag_dev = S.max_diagonal_deviation();
    if (n_overlap == 0 && diag_dev < 1e-12) {
        put("      %-22sS = I (no overlapping pair)\n", "Overlap");
        put("      %-22sH c = E c, dimension %d\n", "Eigenproblem", n);
    } else {
        put("      %-22sS != I", "Overlap");
        if (reports(4)) put(": %d of %lld pairs overlap", n_overlap, 1LL * n * (n - 1) / 2);
        if (reports(3)) put(" (%lld terms)", sir.stats.overlap_terms);
        if (diag_dev >= 1e-12) put(", max |S_ii - 1| = %.2e", diag_dev);
        buf.push_back('\n');
        put("      %-22sH c = E S c, dimension %d\n", "Eigenproblem", n);
    }
    const int n_null = sir.n_states - sir.s_rank;
    if (n_null > 0) {
        std::string value;
        append_printf(value,
                      "rank-revealing Lowdin, sigma = %.2e: the %d configurations\n"
                      "span %d dimensions (%d overlap null mode%s removed)",
                      sir.overlap_sigma, n, n - n_null, n_null,
                      n_null == 1 ? "" : "s");
        append_key_value(buf, "Regularization", value);
    }
    // Counts of the SI solve: the undressed roots of a Spectral cassette live in heff.
    const int n_ghost = heff != nullptr ? heff->n_ghost : sir.n_ghost;
    const int n_physical = heff != nullptr ? heff->n_physical : sir.n_physical;
    if (n_ghost > 0) {
        std::string value;
        append_printf(value,
                      "%d state%s more than %.0f Eh above the lowest state removed (near-linearly dependent\n"
                      "configurations, overlap eigenvalue slightly above sigma = %.2e)",
                      n_ghost, n_ghost == 1 ? "" : "s", reks::constants::SI_GHOST_WINDOW,
                      sir.overlap_sigma);
        append_key_value(buf, "Ghost states", value);
    }
    if (sir.iterative)
        put("      %-22s%d of %d (lowest roots, Davidson)\n", "Computed states", n_physical,
            sir.s_rank);
    else
        put("      %-22s%d\n", "Independent states", n_physical);
    if (heff != nullptr) {
        std::string value;
        append_printf(value, "Spectral: H_eff = diag(E_m) + Delta over the k' = %d lowest SI roots, %d dressed "
                             "state%s",
                      heff->k_win, heff->k, heff->k == 1 ? "" : "s");
        append_key_value(buf, "H_eff window", value);
    }

    // Catalog counters (sir.stats) are filled and printed from REKS_REPORT_LEVEL 3 up.
    if (n > 1 && reports(3)) {
        const reks::HamiltonianStats& st = sir.stats;
        static const char* const channel[reks::HamiltonianStats::kChannels] = {
            "microstate energies E_L", "microstate Fock elements F_L(pq)",
            "active ERI (pq|rs)"};
        std::string head, rows;
        append_printf(head, "      %-38s%7s%10s%17s\n", "Off-diagonal channel", "Pairs", "Terms",
                      "Distinct values");
        for (int c = 0; c < reks::HamiltonianStats::kChannels; ++c)
            append_printf(rows, "      %-38s%7lld%10lld%17d\n", channel[c], st.pairs[c],
                          st.terms[c], st.distinct[c]);
        const std::string rule = fitted_rule(head + rows);
        buf += "\n" + head + rule + rows + rule;
        append_legend(buf, "Channel table = quantities entering the off-diagonal H_ij; Pairs = configuration pairs whose\n"
                           "H_ij uses the channel (one pair may use several), Terms = summands, Distinct values = distinct values read.");
    }
    strip_negative_zeros(buf);
    outfile->Printf(buf);
}

void print_adiabatic_states(const reks::SIResult& sir, const std::vector<double>& w,
                            const studio::Cassette& cassette, int K, int spin2,
                            const EnergyReference& ref, const std::vector<int>& active_mo_indices) {
    if (!reports(2)) return;
    // Leading configurations of a row: the kStateLeadCount largest |w_j| >= kStateLeadFloor %, then every
    // further |w_j| > kStateLeadMin %.
    constexpr int kStateLeadCount = 3;
    constexpr double kStateLeadFloor = 0.1;
    constexpr double kStateLeadMin = 5.0;
    const int n_rep = sir.n_vec;
    if (n_rep < 1) return;
    const int n = sir.n_states;

    const std::string ref_label = state_label(ref.spin2, 0, ref.K);
    const bool is_ref = (K == ref.K);

    // Rows as cells {label, E, dE, leading configurations}; columns sized to header and rows.
    struct Row {
        std::string label, e, de, comp;
    };
    std::vector<Row> rows;
    auto cell = [](const char* fmt, double v) {
        std::string s;
        append_printf(s, fmt, v);
        return s;
    };
    if (!is_ref)
        rows.push_back({"ref", cell("%.12f", ref.E), cell("%.3f", 0.0),
                        ref_label + " of cassette " + std::to_string(ref.K)});
    // Pairs (i, j), i < j, of configurations listed in one row with |S_ij| / sqrt(S_ii S_jj)
    // > kOverlapNote; collected only at REKS_REPORT_LEVEL >= 3.
    constexpr double kOverlapNote = 0.5;
    std::vector<std::pair<int, int>> overlapping;
    for (int k = 0; k < n_rep; ++k) {
        const double* wk = w.data() + static_cast<size_t>(k) * n;
        const std::vector<int> order =
            leading_configurations(wk, n, kStateLeadCount, kStateLeadFloor / 100.0, kStateLeadMin / 100.0);
        const int n_listed = static_cast<int>(order.size());
        const std::string comp = leading_configs_text(cassette, order, wk, spin2, active_mo_indices);
        for (int a = 0; reports(3) && a < n_listed; ++a)
            for (int b = a + 1; b < n_listed; ++b) {
                const std::pair<int, int> p = std::minmax(order[a], order[b]);
                if (std::abs(reks::normalized_overlap(sir, p.first, p.second)) > kOverlapNote &&
                    std::find(overlapping.begin(), overlapping.end(), p) == overlapping.end())
                    overlapping.push_back(p);
            }
        rows.push_back({state_label(spin2, k, K), cell("%.12f", sir.energies[k]),
                        cell("%.3f", (sir.energies[k] - ref.E) * pc_hartree2ev), comp});
    }
    const std::string de_head = "E-E(" + ref_label + ") [eV]";
    // Column widths: at least the header widths "State", "E [Eh]", de_head.
    size_t wl = 5, we = 6, wd = de_head.size();
    for (const Row& r : rows) {
        wl = std::max(wl, r.label.size());
        we = std::max(we, r.e.size());
        wd = std::max(wd, r.de.size());
    }
    std::string head, body;
    auto line = [&](std::string& out, const Row& r) {
        append_printf(out, "      %-*s  %*s  %*s   %s\n", static_cast<int>(wl), r.label.c_str(),
                      static_cast<int>(we), r.e.c_str(), static_cast<int>(wd), r.de.c_str(),
                      r.comp.c_str());
    };
    line(head, {"State", "E [Eh]", de_head, "Leading configurations (w_j in %)"});
    for (const Row& r : rows) line(body, r);
    const std::string rule = fitted_rule(head + body);

    std::string buf;
    append_subsection(buf, "Adiabatic states" + cassette_suffix(K, ref.n_cassettes));
    buf += head + rule + body + rule;
    append_legend(buf, "w_j = c_j (S c)_j = Chirgwin-Coulson weight of configuration j in the state, sum_j w_j = 100 %;\n"
                       "listed: " + leading_rule_text(kStateLeadCount, kStateLeadFloor, kStateLeadMin) + ".");
    // Overlapping pairs, four per row ("PPS1 / PPS3   1.00").
    if (!overlapping.empty()) {
        buf.push_back('\n');
        append_printf(buf, "      Overlap S_ij / sqrt(S_ii S_jj) of configuration pairs listed in the same row "
                           "above %.1f in magnitude:\n", kOverlapNote);
        constexpr size_t kPerRow = 4;
        int wa = 0, wb = 0;
        for (const auto& [i, j] : overlapping) {
            wa = std::max(wa, static_cast<int>(si_config_name(cassette, cassette.K_indices[i]).size()));
            wb = std::max(wb, static_cast<int>(si_config_name(cassette, cassette.K_indices[j]).size()));
        }
        for (size_t p = 0; p < overlapping.size(); ++p) {
            const auto [i, j] = overlapping[p];
            append_printf(buf, p % kPerRow == 0 ? "      " : "    ");
            append_printf(buf, "%-*s / %-*s  %5.2f", wa,
                          si_config_name(cassette, cassette.K_indices[i]).c_str(), wb,
                          si_config_name(cassette, cassette.K_indices[j]).c_str(),
                          reks::normalized_overlap(sir, i, j));
            if (p % kPerRow == kPerRow - 1 || p + 1 == overlapping.size()) buf.push_back('\n');
        }
        buf.push_back('\n');
    }
    strip_negative_zeros(buf);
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
    auto state = [](const SpinManifoldLow& m) {
        return state_label(m.spin2, 0, m.K) + " (cassette " + std::to_string(m.K) + ")";
    };
    int ws = 15;  // "Low-spin state", "High-spin state"
    for (const SpinManifoldLow& m : lows) ws = std::max(ws, static_cast<int>(state(m).size()));

    auto spins = [](int lo2, int hi2) { return state_letter(lo2) + "/" + state_letter(hi2); };
    std::string head, rows;
    append_printf(head, "      %-7s%-*s  %-*s  %18s  %18s  %10s  %12s  %10s  %17s  %17s\n", "Spins", ws,
                  "Low-spin state", ws, "High-spin state", "E(low spin) [Eh]", "E(high spin) [Eh]", "Gap [eV]",
                  "J [Eh]", "J [cm^-1]", "Lowering(lo) [eV]", "Lowering(hi) [eV]");
    size_t c = 0;
    bool quintet_up = false;
    for (size_t i = 0; i + 1 < lows.size(); ++i) {
        const SpinManifoldLow& lo = lows[i];
        const SpinManifoldLow& hi = lows[i + 1];
        quintet_up = quintet_up || lo.spin2 >= 4 || hi.spin2 >= 4;
        const std::string pair = spins(lo.spin2, hi.spin2);
        if (hi.spin2 == lo.spin2 + 2) {
            const double J = couplings[c++].J;
            append_printf(rows,
                          "      %-7s%-*s  %-*s  %18.12f  %18.12f  %10.3f  %12.6f  %10.2f  %17.3f  %17.3f\n",
                          pair.c_str(), ws, state(lo).c_str(), ws, state(hi).c_str(), lo.E, hi.E,
                          (hi.E - lo.E) * pc_hartree2ev, J, J * pc_hartree2wavenumbers,
                          (lo.E_config - lo.E) * pc_hartree2ev, (hi.E_config - hi.E) * pc_hartree2ev);
            continue;
        }
        std::string missing, needs = std::to_string(lo.spin2);
        for (int s2 = lo.spin2 + 2; s2 < hi.spin2; s2 += 2) {
            missing += (missing.empty() ? "" : ", ") + spin_name(s2);
            needs += ", " + std::to_string(s2);
        }
        needs += ", " + std::to_string(hi.spin2);
        append_printf(rows, "      %-7sno %s cassette: J requires 2S = %s\n", pair.c_str(),
                      missing.c_str(), needs.c_str());
    }
    const std::string rule = fitted_rule(head + rows);

    std::string buf = "\n  ==> Spin-state energetics <==\n\n" + head + rule + rows + rule;
    // J of every further spin pair over J of the first.
    if (couplings.size() >= 2 && std::abs(couplings[0].J) > 1e-12) {
        const HeisenbergCoupling& c0 = couplings[0];
        std::string ratios;
        for (size_t k = 1; k < couplings.size(); ++k)
            append_printf(ratios, "%sJ(%s) / J(%s) = %.2f", k > 1 ? ", " : "",
                          spins(couplings[k].lo.spin2, couplings[k].hi.spin2).c_str(),
                          spins(c0.lo.spin2, c0.hi.spin2).c_str(), couplings[k].J / c0.J);
        append_legend(buf, ratios + ": ratio 1 = one J for all spin pairs (Lande interval rule).");
        buf.push_back('\n');
    }
    std::string legend =
        "Spins = the two spin multiplicities compared (S, D, T, Qa, Q, Sx, Sp by 2S = 0..6). Low-/high-spin state = lowest "
        "state of each multiplicity over all cassettes.\n"
        "Gap = E(high spin) - E(low spin). Lowering(lo/hi) = SI lowering of that state, min_i H_ii - E.\n"
        "J = -Gap/(2 S_high), for H = -2J S_A.S_B. J is a spin-coupling constant only if\n"
        "the two states have the same open-shell orbitals and similar SI lowering.";
    append_legend(buf, legend);
    strip_negative_zeros(buf);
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
                         const std::string& label_B, int cassette, double gap) {
    if (!reports(2)) return;
    const std::string pair = label_A + "/" + label_B;
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { append_printf(buf, fmt, args...); };
    if (std::abs(t.dE) > gap) {
        buf.push_back('\n');
        append_printf(buf,
                      "      CI topography %s: not printed, E(%s) - E(%s) = %.3f eV > %.3f eV (%g mEh, "
                      "REKS_CI_TOPOGRAPHY_GAP).\n",
                      pair.c_str(), label_B.c_str(), label_A.c_str(), t.dE * pc_hartree2ev,
                      gap * pc_hartree2ev, gap * 1000.0);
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
    put("\n  ==> Conical-intersection (CI) topography %s (cassette %d), E(%s) - E(%s) = %.3e Eh <==\n\n", pair.c_str(),
        cassette, label_B.c_str(), label_A.c_str(), t.dE);
    std::string head, body;
    append_printf(head, "      %-25s%-8s%14s\n", "Quantity", "Unit", "Value");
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
        append_printf(body, "      %-25s%-8s%14s%s%s\n", r.name, r.unit, val(r.v).c_str(),
                      r.note.empty() ? "" : "    ", r.note.c_str());
    const std::string rule = fitted_rule(head + body);
    buf += head + rule + body + rule;
    append_legend(buf, "g = (G_B - G_A)/2,  h = (E_B - E_A) d_AB,  s = (G_A + G_B)/2;  A = " + label_A +
                       ", B = " + label_B + ", G = state gradient.\n"
                       "g~, h~ = g, h rotated by phi to mutual orthogonality (SSR CI G, SSR CI H);  s_x, s_y = s "
                       "along g~/|g~|, h~/|h~|.\n"
                       "delta_gh = sqrt((|g~|^2 + |h~|^2)/2),  Delta_gh = (|g~|^2 - |h~|^2)/(|g~|^2 + |h~|^2),\n"
                       "sigma = sqrt(s_x^2 + s_y^2)/delta_gh,  theta_s = atan2(|s_y|, |s_x|).\n"
                       "P < 1 peaked, > 1 sloped;  B < 1 bifurcating, > 1 single path.");
    strip_negative_zeros(buf);
    outfile->Printf(buf);
}

void print_microstate_energies(const studio::Cassette&      sa_cassette,
                               const std::vector<int>&    studio_L_indices,
                               const std::vector<double>& E_L) {
    const int n = static_cast<int>(studio_L_indices.size());
    if (n == 0) return;

    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(),
                     [&](int a, int b) { return E_L[studio_L_indices[a]] < E_L[studio_L_indices[b]]; });

    std::vector<std::string> labels(n);
    int max_w = 0;
    for (int k = 0; k < n; ++k) {
        labels[k] = microstate_label(sa_cassette, studio_L_indices[order[k]]);
        max_w = std::max(max_w, static_cast<int>(labels[k].size()));
    }

    std::string body;
    for (int k = 0; k < n; ++k)
        append_printf(body, "      E[%-*s] = %20.12f Eh\n", max_w, labels[k].c_str(),
                      E_L[studio_L_indices[order[k]]]);
    const std::string rule = fitted_rule(body);
    std::string buf;
    append_printf(buf, "\n      %s Microstate energies (sorted by energy)\n",
                  next_table_tag().c_str());
    buf += rule + body + rule;
    strip_negative_zeros(buf);
    outfile->Printf(buf);
}

void print_lagrangian_eri_table(const studio::Cassette&               cassette,
                                const std::vector<double>&          lagrangians,
                                const ActiveEriTiles&               pair_eris) {
    const int N = cassette.n_active_orbitals();
    if (N < 2) return;

    const std::vector<studio::LagrangianPair> lagrangian_pairs = cassette.lagrangian_pairs();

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

    std::string head, body;
    head = "      pq      eps_pq    st:";
    for (int j = 0; j < M; ++j) append_printf(head, " %10s", pair_label[j].c_str());
    head.push_back('\n');
    for (int i = 0; i < M; ++i) {
        const int p = pairs[i].first;
        const int q = pairs[i].second;
        append_printf(body, "      %-2s  %10.6f      ", pair_label[i].c_str(), eps_orb[p * N + q]);
        for (int j = 0; j < M; ++j) {
            if (i == j)
                body += "     --    ";
            else if (have_eris)
                append_printf(body, " %10.6f", pair_eris.at(p, q, pairs[j].first, pairs[j].second));
            else
                body += "          -";
        }
        body.push_back('\n');
    }
    strip_negative_zeros(body);
    const std::string rule = fitted_rule(head + body);
    std::string buf;
    append_printf(buf, "\n    %s Lagrangian eps_pq and ERI (pq|st) for building SSR(%d,%d) Hamiltonian matrix\n",
                  next_table_tag().c_str(), cassette.n_electrons(), N);
    buf += rule + head + rule + body + rule;
    if (!have_eris) buf += "      (ERI (pq|st) not available; eps_pq column only)\n";
    outfile->Printf(buf);
}

namespace {

/// nsi x nsi table labelled by si_config_name(cassette, K_indices[i]) when K_indices.size() == nsi, else
/// by si_config_name(cassette, i); elem(i, j) supplies each entry.
template <class Elem>
void print_si_matrix(const studio::Cassette&   cassette,
                     const char*             title,
                     Elem                    elem,
                     int                     nsi,
                     const std::vector<int>& K_indices) {
    const int ncol = std::max(1, kSIBlockColumns);
    const int nblocks = (nsi + ncol - 1) / ncol;
    const bool use_slice = static_cast<int>(K_indices.size()) == nsi;

    std::vector<std::string> labels(nsi);
    int wl = 12;  // label column and value cells: at least 12, as wide as the widest label
    for (int i = 0; i < nsi; ++i) {
        labels[i] = si_config_name(cassette, use_slice ? K_indices[i] : i);
        wl = std::max(wl, static_cast<int>(labels[i].size()));
    }

    // PsiOutStream::Printf flushes the stream on every call; each row is assembled
    // into one string, then Printf'd once.
    std::string line;
    line.reserve(static_cast<size_t>(ncol + 1) * (wl + 4) + 8);
    auto pad_label = [&](const std::string& lbl) {
        line.append(lbl);
        line.append(static_cast<size_t>(wl) - lbl.size(), ' ');
    };

    // Rule as wide as the widest block: label column wl, then 2 + wl per matrix column.
    const std::string rule = table_rule(wl + (2 + wl) * std::min(ncol, nsi));
    outfile->Printf("\n    %s %s (%dx%d)\n", next_table_tag().c_str(), title, nsi, nsi);
    outfile->Printf(rule);
    for (int b = 0; b < nblocks; ++b) {
        const int j0 = b * ncol;
        const int j1 = std::min(j0 + ncol, nsi);

        line.assign("      ");
        line.append(static_cast<size_t>(wl), ' ');
        for (int j = j0; j < j1; ++j) append_printf(line, "  %*s", wl, labels[j].c_str());
        line.push_back('\n');
        outfile->Printf(line);

        for (int i = 0; i < nsi; ++i) {
            line.assign("      ");
            pad_label(labels[i]);
            for (int j = j0; j < j1; ++j) append_printf(line, "  %+*.6f", wl, elem(i, j));
            line.push_back('\n');
            strip_negative_zeros(line);
            outfile->Printf(line);
        }
        if (b + 1 < nblocks) outfile->Printf("\n");
    }
    outfile->Printf(rule);
}

}  // namespace

std::string sector_psivar_name(int s, const std::string& name) {
    if (s == 0) return name;
    const std::string reks_prefix = "REKS ";
    const std::string tail =
        (name.rfind(reks_prefix, 0) == 0) ? name.substr(reks_prefix.size()) : name;
    return "REKS SECTOR " + std::to_string(s) + " " + tail;
}

std::vector<int> mo_energy_rank(const SharedVector& epsilon, int nmo) {
    const int h = 0;
    std::vector<std::pair<double, int>> orb_e(nmo);
    for (int a = 0; a < nmo; ++a) orb_e[a] = std::make_pair(epsilon->get(h, a), a);
    std::sort(orb_e.begin(), orb_e.end());
    std::vector<int> rank(nmo);
    for (int a = 0; a < nmo; ++a) rank[orb_e[a].second] = a;
    return rank;
}

std::string mo_rank_label(int rank, const std::string& irrep) {
    return std::to_string(rank + 1) + irrep;
}

std::vector<std::string> active_orbital_labels(const ReportFrame& frame) {
    const auto rank = mo_energy_rank(frame.epsilon, frame.nmo);
    std::vector<std::string> out(frame.active.size());
    for (size_t k = 0; k < frame.active.size(); ++k)
        out[k] = mo_rank_label(rank[frame.active[k]], frame.irrep);
    return out;
}

std::vector<std::string> mo_labels(const ReportFrame& frame) {
    const auto rank = mo_energy_rank(frame.epsilon, frame.nmo);
    std::vector<std::string> out(rank.size());
    for (size_t p = 0; p < rank.size(); ++p) out[p] = mo_rank_label(rank[p], frame.irrep);
    for (size_t k = 0; k < frame.active.size(); ++k)
        out[frame.active[k]] += "(" + orbital_label(static_cast<int>(k)) + ")";
    return out;
}

void print_sa_diagnostics(const ReportFrame& frame, int iteration, ConvergenceTrace& trace) {
    const int n_sa = static_cast<int>(frame.sa_cassette.microstates().size());
    if (n_sa < 2) return;
    if (frame.reel.E_L.empty()) return;

    const double E_SA = scf::compute_E_SA(frame.sa_cassette, frame.reel.E_L, frame.reel.C_L);

    // last_computed_dE must be set before prev_E_total is overwritten below.
    trace.last_computed_dE =
        (iteration > 1 && std::abs(trace.prev_E_total) > 1e-10) ? (E_SA - trace.prev_E_total) : 0.0;
    if (iteration > 1 && std::abs(trace.prev_E_total) > 1e-10) {
        if (iteration > 2 && std::abs(trace.prev_dE) > 1e-10 &&
            trace.last_computed_dE * trace.prev_dE < 0) {
            trace.energy_oscillation_count++;
            outfile->Printf("  *** E_SA OSCILLATION (total: %d) ***\n", trace.energy_oscillation_count);
        }
        trace.prev_dE = trace.last_computed_dE;
    }
    trace.prev_E_total = E_SA;
}

void print_iteration_diagnostics(const ReportFrame& frame, int iteration, ConvergenceTrace& trace) {
    const studio::Cassette& sa = frame.sa_cassette;
    const double E_SA = scf::compute_E_SA(sa, frame.reel.E_L, frame.reel.C_L);
    const double dE = trace.last_computed_dE;

    outfile->Printf("  [REKS] iter=%d E_SA=%.14f dE=%+.6e", iteration, E_SA, dE);

    // Per-sector gen-0 free FON and its delta vs previous iteration; trace.prev_fon holds
    // all sectors' gen-0 FONs concatenated in sector order. Sector tag only if n_sec > 1.
    const int n_sec = sa.n_sectors();
    std::vector<double> cur_fon;
    int flat = 0;
    for (int sec = 0; sec < n_sec; ++sec) {
        const auto fv = fon_vector(frame.reel, sa, sec, 0);
        if (fv.empty()) continue;
        const auto dofs = sector_fon_dofs(sec, 0, sa);
        if (n_sec > 1) outfile->Printf(" sector%d", sec);
        for (size_t p = 0; p < fv.size(); ++p) {
            const char var = sa.is_hole(sa.fon_families(sec).slot(0, dofs[p].g)) ? 'h' : 'f';
            const double fp = fv[p];
            const double prev_fp =
                (flat < static_cast<int>(trace.prev_fon.size())) ? trace.prev_fon[flat] : fp;
            outfile->Printf(" %c%zu=%.8f d%c%zu=%+.4e", var, p, fp, var, p, fp - prev_fp);
            cur_fon.push_back(fp);
            ++flat;
        }
    }

    // Fock eigenvalue gap eps[q] - eps[p] over the shared active spectrum; the gen-0
    // pair union is sector-agnostic (one orbital set). (p, q) = slots 0/1, the strongest
    // pair; slots w-2/w-1 for a hole geminal.
    {
        double* eps = frame.epsilon->pointer(0);
        const auto& gen0_pool = sa.geminals_active_gen(0);
        const int npair = static_cast<int>(gen0_pool.size());
        for (int p = 0; p < npair; ++p) {
            const auto orbs = sa.geminal_orbital_span(gen0_pool[p]);
            const int k0 = sa.strongest_pair_slot(gen0_pool[p]);
            const int mo_p = frame.active[orbs[k0]];
            const int mo_q = frame.active[orbs[k0 + 1]];
            outfile->Printf(" fgap%d=%+.6f", p, eps[mo_q] - eps[mo_p]);
        }
    }

    if (trace.energy_oscillation_count > 0) outfile->Printf(" osc=%d", trace.energy_oscillation_count);
    outfile->Printf("\n");

    trace.prev_fon = std::move(cur_fon);
}

void print_fon_table(const ReportFrame& frame, const studio::Cassette& cassette) {
    if (!reports(2)) return;
    const int n_active = static_cast<int>(frame.active.size());
    if (n_active <= 0 || !frame.epsilon) return;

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

    // Geminal partition is generation-independent; collect the scheme's distinct geminals, each
    // with all of its orbitals in window order.
    auto pair_partition_label = [&](int tag) {
        std::string out;
        std::vector<int> seen;
        for (int gen = 0; gen < n_gen; ++gen) {
            for (int g : cassette.geminals_active_gen(gen)) {
                if (tpl_tab[g].scheme != tag) continue;
                if (std::find(seen.begin(), seen.end(), g) != seen.end()) continue;
                seen.push_back(g);
                out += (out.empty() ? "(" : " & (") + orbital_list(cassette.geminal_orbital_span(g)) + ")";
            }
        }
        append_doublet_label(out, cassette.doublet_orbitals(tag));
        return out;
    };

    // Per-orbital FON for one (generation, scheme tag), NaN outside the scheme: a geminal reads its first SA FON cell
    // in column order, a slot no SA family reads its primary cell; a doublet orbital o holds its SA occupation 2 f_o
    // (active_occupations; 1 for the SOMO).
    const std::vector<double> f_sa = scf::active_occupations(frame.sa_cassette, frame.reel.C_L);
    const int sec = cassette.sector();
    const studio::FonFamilies& sa_fam = frame.sa_cassette.fon_families(sec);
    auto build_fon = [&](int gen, int tag) {
        std::vector<int> cells = sa_fam.column_order(gen, frame.sa_cassette.geminals_active(sec, gen));
        const std::vector<int>& slots = cassette.geminals_active_gen(gen);
        cells.insert(cells.end(), slots.begin(), slots.end());
        return scheme_orbital_fons(frame.sa_cassette, sa_fam, frame.reel.fon_state[sec].layers[gen], gen, cells, tag,
                                   f_sa, n_active);
    };

    const int label_w = 22;
    const int cell_w = 12;
    const int rule_w = label_w + cell_w * n_active + 4;
    const std::string rule(rule_w, '-');

    outfile->Printf("\n    %s Fractional Occupation Numbers (active orbitals)\n",
                    next_table_tag().c_str());
    outfile->Printf("    %s\n", rule.c_str());

    for (size_t i = 0; i < scheme_tags.size(); ++i) {
        outfile->Printf("      %-14s Scheme %d: %s\n",
                        i == 0 ? "Geminal Pairs" : "",
                        scheme_tags[i],
                        pair_partition_label(scheme_tags[i]).c_str());
    }
    outfile->Printf("    %s\n", rule.c_str());

    // Energy-rank labels (slot order), matching the orbital-energy block.
    const std::vector<std::string> rk_lab = active_orbital_labels(frame);
    outfile->Printf("      %-14s ", "Orbital");
    for (int k = 0; k < n_active; ++k)
        outfile->Printf(" %10s ", rk_lab[k].c_str());
    outfile->Printf("\n");

    // epsilon irrep 0: REKS is C1.
    outfile->Printf("      %-14s ", "Energy (Ha)");
    for (int k = 0; k < n_active; ++k) {
        outfile->Printf(" %10.6f ", frame.epsilon->get(0, frame.active[k]));
    }
    outfile->Printf("\n");

    outfile->Printf("      %-14s ", "REKS label");
    for (int k = 0; k < n_active; ++k) {
        const std::string lab = orbital_label(k);
        outfile->Printf(" %10s ", lab.c_str());
    }
    outfile->Printf("\n");

    for (int tag : scheme_tags) {
        for (int gen = 0; gen < n_gen; ++gen) {
            if (!gen_has_tag(gen, tag)) continue;
            const std::vector<double> fon = build_fon(gen, tag);
            const std::string chan = studio::fon_channel_name(gen, cassette.sector());
            char header[40];
            std::snprintf(header, sizeof(header), "%s-FON (Scheme%d)", chan.c_str(), tag);
            outfile->Printf("      %-13s", header);
            for (int k = 0; k < n_active; ++k) {
                if (!std::isnan(fon[k])) outfile->Printf(" %10.6f ", fon[k]);
                else                     outfile->Printf(" %10s ", "--");
            }
            outfile->Printf("\n");
        }
    }

    outfile->Printf("    %s\n", rule.c_str());
}

std::vector<double> scheme_orbital_fons(const studio::Cassette& cass, const studio::FonFamilies& fam,
                                        const std::vector<studio::GeminalFON>& layer, int gen,
                                        const std::vector<int>& cells, int scheme, const std::vector<double>& f_sa,
                                        int n_active) {
    std::vector<double> fon(static_cast<size_t>(n_active), std::numeric_limits<double>::quiet_NaN());
    for (int c : cells) {
        const int g = fam.slot(gen, c);
        if (cass.geminal_templates()[g].scheme != scheme) continue;
        const studio::IntSpan orbs = cass.geminal_orbital_span(g);
        if (!std::isnan(fon[orbs[0]])) continue;
        for (int j = 0; j < orbs.size(); ++j) fon[orbs[j]] = cass.occupation(g, layer[c].n[j]);
    }
    for (int o : cass.doublet_orbitals(scheme)) fon[o] = 2.0 * f_sa[o];
    return fon;
}

void fill_fon_columns(const studio::Cassette& cass, const studio::FonFamilies& fam,
                      const std::vector<studio::GeminalFON>& layer, int gen, const std::vector<int>& cells,
                      Matrix& fon, Matrix& meta, Matrix& sign) {
    const int max_free = fon.rowdim(), max_orb = sign.rowdim();
    for (int k = 0; k < static_cast<int>(cells.size()); ++k) {
        const int c = cells[k];
        const int g = fam.slot(gen, c);
        const int w = cass.geminal_width(g);
        const studio::GeminalFON& f = layer[c];
        for (int r = 0; r < max_free; ++r) fon.set(r, k, r < w - 1 ? f.n[r] : -1.0);
        meta.set(0, k, static_cast<double>(cass.geminal_templates()[g].scheme));
        for (int r = 0; r < max_orb; ++r)
            meta.set(1 + r, k, r < w ? static_cast<double>(cass.geminal_orbital(g, r)) : -1.0);
        meta.set(1 + max_orb, k, static_cast<double>(fam.cell_root(gen, c)));
        for (int r = 0; r < max_orb; ++r) sign.set(r, k, r < w ? f.s[r] : 0.0);
    }
}

void print_mo_consistency(const ReportFrame& frame) {
    if (!frame.reel.Ca_fock_transform) return;

    const int nao = frame.Ca->nrow();
    const int nmo = frame.Ca->ncol();
    double** Cp = frame.Ca->pointer(0);
    double** Cp_fock = frame.reel.Ca_fock_transform->pointer(0);

    // MO window = active span [act_min, act_max] widened by 4 on each side, clipped to [0, nmo).
    const auto [mn, mx] = std::minmax_element(frame.active.begin(), frame.active.end());
    const int act_min = *mn, act_max = *mx;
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

void print_si_hamiltonian_overlap(const ReportFrame& frame, const studio::Cassette& cassette,
                                  const reks::SIResult& sir) {
    const int nsi = sir.n_states;
    if (nsi <= 0 || !sir.hamiltonian.has_pairs()) return;
    if (cassette.n_active_orbitals() > kSIMatrixMaxActive) return;

    const std::vector<int>& K_indices = cassette.K_indices;

    // Spectral H_eff source: the solved operator is H_SI; the correction acts on its roots after the solve.
    const bool spectral = cassette.heff_source == studio::HeffSource::Spectral;
    const std::vector<double> H = sir.hamiltonian.dense();
    print_si_matrix(frame.sa_cassette,
                    spectral ? "Pre-diagonalization SI Hamiltonian (H_SI; Spectral H_eff on its roots)"
                             : "Pre-diagonalization SI Hamiltonian",
                    [&](int i, int j) { return H[static_cast<size_t>(i) * nsi + j]; }, nsi, K_indices);
    if (!sir.overlap.empty())
        print_si_matrix(frame.sa_cassette, "SI Overlap S", [&](int i, int j) { return sir.overlap.at(i, j); },
                        nsi, K_indices);
}

void print_memory_footprint(const std::string& tag, const ReportFrame& frame, int nso,
                            const std::vector<std::pair<const char*, SharedMatrix>>& wfn_rows,
                            const JK* jk) {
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

    const studio::Reel& reel = frame.reel;
    const studio::Cassette& sa = frame.sa_cassette;
    const int n_sa = static_cast<int>(sa.microstates().size());
    const int n_micro = sa.n_total_microstates();  // per-L reel arrays are this long
    const int n_active = sa.n_active_orbitals();
    const int n_base = (1 << sa.n_active_orbitals());

    auto diag_elems = [](const std::vector<std::vector<double>>& v) -> std::size_t {
        std::size_t n = 0;
        for (const auto& d : v) n += d.size();
        return n;
    };
    const std::size_t e_F_AO_a = mat_elems(reel.F_alpha_AO_buffer);
    const std::size_t e_F_MO_a = vec_elems(reel.F_MO_arows_a_L)
                               + diag_elems(reel.F_MO_diag_a_L);
    const std::size_t e_F_MO_b = vec_elems(reel.F_MO_arows_b_L)
                               + diag_elems(reel.F_MO_diag_b_L);
    const std::size_t e_F_acc  = mat_elems(reel.F_acc_AO) + mat_elems(reel.F_acc_MO);
    const std::size_t e_Vxc_a  = vec_elems(reel.Vxc_arows_a_L);
    const std::size_t e_Vxc_b  = vec_elems(reel.Vxc_arows_b_L);
    const std::size_t e_Vacc   = mat_elems(reel.V_acc_xc);
    const std::size_t e_Vxc_R  = vec_elems(reel.Vxc_R);
    const std::size_t e_Dcore  = mat_elems(reel.D_core);
    const std::size_t e_J_act  = vec_elems(reel.J_act);
    const std::size_t e_K_act  = vec_elems(reel.K_act);
    const std::size_t e_wK_act = vec_elems(reel.wK_act);
    const std::size_t e_J_core = mat_elems(reel.J_core);
    const std::size_t e_K_core = mat_elems(reel.K_core);
    const std::size_t e_wK_core= mat_elems(reel.wK_core);
    const std::size_t e_Freks  = mat_elems(reel.F_reks) + mat_elems(reel.F_reks_MO);
    const std::size_t e_Twork  = mat_elems(reel.temp_buffer);
    const std::size_t e_curv   = mat_elems(reel.curv_AO_buffer);
    const std::size_t e_Cfock  = mat_elems(reel.Ca_fock_transform);
    std::size_t e_wfn = 0;
    for (const auto& kv : wfn_rows) e_wfn += mat_elems(kv.second);
    // The JK object's own densities and results, one N^2 each per pushed density.
    const std::size_t e_jk = jk ? vec_elems(jk->D()) + vec_elems(jk->J()) + vec_elems(jk->K()) +
                                      vec_elems(jk->wK())
                                : 0;

    const std::size_t e_total =
        e_F_AO_a + e_F_MO_a + e_F_MO_b + e_F_acc +
        e_Vxc_a  + e_Vxc_b  + e_Vacc + e_Vxc_R +
        e_Dcore  +
        e_J_act  + e_K_act  + e_wK_act +
        e_J_core + e_K_core + e_wK_core +
        e_Freks  + e_Twork  + e_curv + e_Cfock +
        e_wfn + e_jk;

    outfile->Printf("\n  ==> REKS Memory Footprint (%s) <==\n\n", tag.c_str());
    outfile->Printf("    Dimensions: nso=%d  Ncore=%d  n_active=%d  n_sa=%d  n_micro=%d  n_base=%d\n",
                    nso, frame.Ncore, n_active, n_sa, n_micro, n_base);
    outfile->Printf("    %-22s  %6s  %20s  %12s\n", "Pool", "Count", "Dim", "[GiB]");
    outfile->Printf("    ---------------------------------------------------------------------\n");

    auto row_vec = [&](const char* name, const std::vector<SharedMatrix>& v, std::size_t e) {
        const int cnt = static_cast<int>(v.size());
        int r = 0, c = 0;
        for (const auto& M : v) { if (M) { r = M->rowspi()[0]; c = M->colspi()[0]; break; } }
        char dim[24];
        std::snprintf(dim, sizeof(dim), "%d x %d", r, c);
        outfile->Printf("    %-22s  %6d  %20s  %12.3f\n", name, cnt, dim, gib(8.0 * e));
    };
    auto row_mat = [&](const char* name, const SharedMatrix& M, std::size_t e) {
        int r = M ? M->rowspi()[0] : 0;
        int c = M ? M->colspi()[0] : 0;
        char dim[24];
        std::snprintf(dim, sizeof(dim), "%d x %d", r, c);
        outfile->Printf("    %-22s  %6d  %20s  %12.3f\n", name, M ? 1 : 0, dim, gib(8.0 * e));
    };

    row_mat("reel_.F_alpha_AO_buffer",  reel.F_alpha_AO_buffer, e_F_AO_a);
    row_vec("F_MO_arows_a (MO)",     reel.F_MO_arows_a_L, e_F_MO_a);
    row_vec("F_MO_arows_b (MO)",     reel.F_MO_arows_b_L, e_F_MO_b);
    row_mat("reel_.F_acc_MO",        reel.F_acc_MO,       e_F_acc);
    row_vec("Vxc_arows_a (MO)",   reel.Vxc_arows_a_L, e_Vxc_a);
    row_vec("Vxc_arows_b (MO)",   reel.Vxc_arows_b_L, e_Vxc_b);
    row_mat("reel_.V_acc_xc",          reel.V_acc_xc, e_Vacc);
    row_vec("reel_.Vxc_R",             reel.Vxc_R,    e_Vxc_R);
    row_mat("reel_.D_core",            reel.D_core, e_Dcore);
    row_vec("reel_.J_act",              reel.J_act,  e_J_act);
    row_vec("reel_.K_act",              reel.K_act,  e_K_act);
    row_vec("reel_.wK_act",             reel.wK_act, e_wK_act);
    row_mat("reel_.J_core",             reel.J_core,  e_J_core);
    row_mat("reel_.K_core",             reel.K_core,  e_K_core);
    row_mat("reel_.wK_core",            reel.wK_core, e_wK_core);
    row_mat("reel_.F_reks (+MO)",       reel.F_reks,  e_Freks);
    row_mat("reel_.temp_buffer",          reel.temp_buffer, e_Twork);
    row_mat("reel_.curv_AO_buffer",     reel.curv_AO_buffer, e_curv);
    row_mat("reel_.Ca_fock_transform",  reel.Ca_fock_transform, e_Cfock);
    for (const auto& kv : wfn_rows) row_mat(kv.first, kv.second, mat_elems(kv.second));
    if (jk) {
        row_vec("jk_->D()",  jk->D(),  vec_elems(jk->D()));
        row_vec("jk_->J()",  jk->J(),  vec_elems(jk->J()));
        row_vec("jk_->K()",  jk->K(),  vec_elems(jk->K()));
        row_vec("jk_->wK()", jk->wK(), vec_elems(jk->wK()));
    }
    outfile->Printf("    ---------------------------------------------------------------------\n");
    outfile->Printf("    %-22s  %6s  %20s  %12.3f\n", "TOTAL", "", "", gib(8.0 * e_total));
    outfile->Printf("    [MEM] rss=%.3fGiB  peak=%.3fGiB\n\n", gib(rss_now()), gib(rss_peak()));
}

void print_microstate_trace(const studio::Cassette& sa_cassette, const studio::Reel& reel,
                            const std::vector<studio::FonBlock>& blocks, int iteration) {
    // "  [<tag>_MICRO] iter=<iteration> <tag>[label]=value[L] ..." over the SA microstates.
    auto micro_line = [&](const char* tag, const std::vector<double>& value) {
        outfile->Printf("  [%s_MICRO] iter=%d", tag, iteration);
        for (int L : sa_cassette.microstates())
            outfile->Printf(" %s[%s]=%.10f", tag, microstate_label(sa_cassette, L).c_str(), value[L]);
        outfile->Printf("\n");
    };
    micro_line("E", reel.E_L);
    micro_line("C", reel.C_L);
    outfile->Printf("  [FON] iter=%d", iteration);
    for (const auto& blk : blocks) {
        const auto& cells = sa_cassette.geminals_active(blk.s, blk.gen);
        const studio::FonFamilies& fam = sa_cassette.fon_families(blk.s);
        for (size_t k = 0; k < cells.size(); ++k) {
            const auto& fon = reel.fon_state[blk.s].layers[blk.gen][cells[k]];
            const int w = fam.width(blk.gen, cells[k]);
            outfile->Printf(" %s-FON%zu=(",
                            sa_cassette.fon_channel(blk.gen, fam.slot(blk.gen, cells[k]), blk.s).c_str(), k);
            for (int j = 0; j < w; ++j) outfile->Printf("%.8f%s", fon.n[j], j + 1 < w ? ", " : "");
            outfile->Printf(")");
        }
    }
    outfile->Printf("\n");
}

OrbitalWindow level_shift_window(int n_core, const std::vector<int>& active, int nmo) {
    OrbitalWindow w;
    w.n_core = n_core;
    w.first_virt = active.empty() ? n_core : active.back() + 1;
    for (int c = std::max(0, n_core - 4); c < n_core; ++c) w.mo.push_back(c);
    w.mo.insert(w.mo.end(), active.begin(), active.end());
    for (int v = w.first_virt; v < nmo && v < w.first_virt + 4; ++v) w.mo.push_back(v);
    return w;
}

namespace {
/// "core", "virt" or the active tag of MO i in the window.
const char* window_tag(const OrbitalWindow& w, int i, const char* act) {
    return i < w.n_core ? "core" : i >= w.first_virt ? "virt" : act;
}
}  // namespace

void print_window_values(const OrbitalWindow& window, int iteration, const char* stage, const double* values,
                         int stride) {
    outfile->Printf("  [LEVEL_SHIFT] iter=%d %s", iteration, stage);
    for (int i : window.mo)
        outfile->Printf(" %s[%d]=%+.6f", window_tag(window, i, "act"), i, values[static_cast<size_t>(i) * stride]);
    outfile->Printf("\n");
}

void print_window_overlap(const OrbitalWindow& window, int iteration, const char* title, double** U) {
    outfile->Printf("  [LEVEL_SHIFT] iter=%d %s\n", iteration, title);
    outfile->Printf("                       ");
    for (int j : window.mo) outfile->Printf(" %9d", j);
    outfile->Printf("\n");
    for (int i : window.mo) {
        outfile->Printf("           %s[%4d]", window_tag(window, i, "act "), i);
        for (int j : window.mo) outfile->Printf(" %+9.4f", U[i][j]);
        outfile->Printf("\n");
    }
}

}  // namespace report
}  // namespace reks
}  // namespace psi
