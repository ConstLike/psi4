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

#include "reks_input.h"

#include "psi4/psi4-dec.h"
#include "psi4/liboptions/liboptions.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libpsi4util/libpsi4util.h"

#include <algorithm>
#include <cctype>
#include <cstring>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace psi {
namespace reks {
namespace report {

namespace {

// REKS input templates for the Python API and the PSithon (.dat) front-ends.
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

}  // namespace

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

}  // namespace report

namespace studio {

std::vector<std::vector<int>> default_si_indices(const Catalog& s) {
    const int start = s.sector_config_start();
    const int count = s.sector_config_count();
    std::vector<int> Ks;
    Ks.reserve(count);
    for (int i = 0; i < count; ++i) Ks.push_back(start + i);
    return { std::move(Ks) };
}

std::vector<double> uniform_weights(int n) {
    if (n <= 0) return {};
    return std::vector<double>(static_cast<size_t>(n), 1.0 / static_cast<double>(n));
}

// Run config range to search for names: the bound sector's block. Returns [begin, end).
static std::pair<int, int> name_scan_range(const Catalog& s) {
    const int start = s.sector_config_start();
    return {start, start + s.sector_config_count()};
}

// Case folding of user tokens and catalog names: catalog names are not uniformly uppercase (a
// geminal wider than 2 orbitals carries lowercase sub-pair letters, OSSa1/OSSb1/...).
static char fold(char c) { return static_cast<char>(std::toupper(static_cast<unsigned char>(c))); }

// upper (already folded) == fold(nm).
static bool fold_equal(const std::string& upper, const char* nm) {
    size_t i = 0;
    for (; nm[i] != '\0'; ++i)
        if (i >= upper.size() || fold(nm[i]) != upper[i]) return false;
    return i == upper.size();
}

// Config index in the bound sector's block whose label equals name (case-insensitive), -1 if none.
int find_config_index(const Catalog& s, const std::string& name) {
    const std::string upper = to_upper_copy(name);
    const auto [begin, end] = name_scan_range(s);
    for (int K = begin; K < end; ++K) {
        const char* nm = s.config_label(K);
        if (nm && fold_equal(upper, nm)) return K;
    }
    return -1;
}

std::string config_names_csv(const Catalog& s) {
    const auto [begin, end] = name_scan_range(s);
    std::string out;
    for (int K = begin; K < end; ++K) {
        if (K > begin) out += ", ";
        const char* nm = s.config_label(K);
        out += nm ? nm : "";
    }
    return out;
}

std::string config_types_csv(const Catalog& s) {
    const auto [begin, end] = name_scan_range(s);
    std::vector<std::string> seen;
    for (int K = begin; K < end; ++K) {
        const char* nm = s.config_type_name(K);
        const std::string t = nm ? nm : "";
        if (std::find(seen.begin(), seen.end(), t) == seen.end()) seen.push_back(t);
    }
    std::string out;
    for (size_t i = 0; i < seen.size(); ++i) {
        if (i) out += ", ";
        out += seen[i];
    }
    return out;
}

// A spin-projected config belongs to no pairing scheme; the catalog marks it with
// scheme -1, and that is what the user token "sps" selects.
static bool is_spin_projected(const ConfigMeta& m) { return m.scheme == -1; }

// Pairing schemes of the catalog, numbered 0 .. n-1 over the geminal slots.
static int catalog_n_schemes(const Catalog& s) {
    const GeminalTemplate* gems = s.geminal_templates();
    if (gems == nullptr) return 0;
    int hi = -1;
    for (int g = 0; g < s.n_geminals(); ++g) hi = std::max(hi, gems[g].scheme);
    return hi + 1;
}

// Name of the scanned block: the bound sector's 2S manifold.
static std::string scan_range_label(const Catalog& s) {
    return "the 2S=" + std::to_string(s.sector_entry(s.active_sector()).spin2) + " manifold";
}

// Which configs of the listed schemes a scheme token keeps. The spin-projected
// family belongs to no single scheme and is the manifold's base: both modes take
// it whole and neither repeats it, which also keeps a one-scheme selection the
// same size whichever scheme it names.
enum class SchemeMode {
    Whole,     ///< single-scheme: the configs of the schemes, plus the base
    Mixed,     ///< mixed-scheme: their single excitations, plus every open-shell singlet of the manifold
    SaDefault  ///< default SA pool: the PPS and the single open-shell singlets of the schemes
};

// The scheme tokens, spelled with '-' between the words.
struct SchemeToken {
    const char* base;
    SchemeMode  mode;
};
static constexpr SchemeToken kSchemeTokens[] = {{"MIXED-SCHEME", SchemeMode::Mixed},
                                                {"SINGLE-SCHEME", SchemeMode::Whole}};

// Unit windows of a scheme as sorted orbital-letter strings ("ac", "b"): its geminal
// templates and its doublet row, sorted.
static std::vector<std::string> scheme_windows(const Catalog& s, int scheme) {
    std::vector<std::string> out;
    auto add = [&](int off, int n) {
        std::string w;
        for (int i = 0; i < n; ++i) w += static_cast<char>('a' + s.geminal_orbitals()[off + i]);
        std::sort(w.begin(), w.end());
        out.push_back(w);
    };
    for (int g = 0; g < s.n_geminals(); ++g) {
        const GeminalTemplate& t = s.geminal_templates()[g];
        if (t.scheme == scheme) add(t.orb_off, t.orb_n);
    }
    for (int d = 0; d < s.n_doublet_templates(); ++d) {
        const DoubletTemplate& t = s.doublet_templates()[d];
        if (t.scheme == scheme) add(t.orb_off, t.orb_n);
    }
    std::sort(out.begin(), out.end());
    return out;
}

// Unit windows of a single-product definition "A[(core) U1(a,c) * U2(b) ...]" as sorted
// orbital-letter strings, sorted; empty for a linear combination (no leading "A[").
static std::vector<std::string> definition_windows(const char* def) {
    std::vector<std::string> out;
    if (def == nullptr || std::strncmp(def, "A[", 2) != 0) return out;
    for (const char* p = def + 2; *p != '\0' && *p != ']'; ++p) {
        if (*p != '(') continue;
        std::string w;
        for (++p; *p != '\0' && *p != ')'; ++p)
            if (std::islower(static_cast<unsigned char>(*p))) w += *p;
        if (*p == '\0') break;
        if (w == "core") continue;
        std::sort(w.begin(), w.end());
        out.push_back(w);
    }
    std::sort(out.begin(), out.end());
    return out;
}

// True when a definition holds the doublet of `scheme` at its aufbau placement: the
// placement letter x of "Phi_D<x>(" is the electron doublet's first window slot or the
// hole doublet's last one; a definition without a placement letter (the SOMO) qualifies.
static bool definition_doublet_aufbau(const Catalog& s, int scheme, const char* def) {
    if (def == nullptr) return false;
    const char* p = std::strstr(def, "Phi_D");
    if (p == nullptr || !definition_placement_at(p + 4)) return true;
    for (int d = 0; d < s.n_doublet_templates(); ++d) {
        const DoubletTemplate& t = s.doublet_templates()[d];
        if (t.scheme == scheme) return p[5] == static_cast<char>('a' + doublet_aufbau_slot(t));
    }
    return false;
}

// Scheme-token selection over the scanned block, taking the union over the
// listed schemes, read off each config's ConfigMeta:
//   single-scheme:N = the configs of scheme N, plus the spin-projected base
//   mixed-scheme:N  = the single-excitation configs of scheme N (one Psi_1 or
//                     Psi_2 unit at most), every open-shell-singlet config
//                     (Psi_1 units only) and the base
//   SA default      = the PPS and open-shell singlets (no Psi_2 unit, at most one Psi_1
//                     unit, type without a triplet word 'T', no "_D<x>" label token) of
//                     either kind:
//                       - configs of scheme N;
//                       - spin-projected configs whose definition is one product of the
//                         unit windows of scheme N, with the doublet at its aufbau
//                         placement.
static std::vector<int> expand_scheme_token(const Catalog& s, SchemeMode mode,
                                            const std::vector<int>& schemes,
                                            const std::string& token) {
    const int n_schemes = catalog_n_schemes(s);
    for (int scheme : schemes)
        if (scheme < 0 || scheme >= n_schemes)
            throw PSIEXCEPTION("REKS config token '" + token + "': scheme " +
                               std::to_string(scheme) + " is outside [0, " +
                               std::to_string(n_schemes) + ") of this catalog.");
    const auto [begin, end] = name_scan_range(s);
    std::vector<std::vector<std::string>> windows;
    if (mode == SchemeMode::SaDefault)
        for (int scheme : schemes) windows.push_back(scheme_windows(s, scheme));
    std::vector<int> out;
    for (int K = begin; K < end; ++K) {
        const ConfigMeta& m = s.config_meta(K);
        const bool sps = is_spin_projected(m);
        const bool in_scheme = std::find(schemes.begin(), schemes.end(), m.scheme) != schemes.end();
        const bool single_ex = m.n_psi1 + m.n_psi2 <= 1;
        const bool open_sing = m.n_psi1 >= 1 && m.n_psi2 == 0;
        bool keep = false;
        switch (mode) {
            case SchemeMode::Whole:
                keep = in_scheme || sps;
                break;
            case SchemeMode::Mixed:
                keep = (in_scheme && single_ex) || open_sing || sps;
                break;
            case SchemeMode::SaDefault: {
                const char* type = s.config_type_name(K);
                bool scheme_product = in_scheme;
                if (sps) {
                    const char* def = s.config_definition(K);
                    const auto w = definition_windows(def);
                    for (size_t i = 0; i < schemes.size() && !scheme_product; ++i)
                        scheme_product = w == windows[i] && definition_doublet_aufbau(s, schemes[i], def);
                }
                keep = scheme_product && m.n_psi2 == 0 && m.n_psi1 <= 1 && type != nullptr &&
                       std::strchr(type, 'T') == nullptr &&
                       doublet_placement_pos(s.config_label(K)) == std::string::npos;
                break;
            }
        }
        if (keep) out.push_back(K);
    }
    if (out.empty())
        throw PSIEXCEPTION("REKS config token '" + token + "' selects no configuration of " +
                           scan_range_label(s) +
                           ". An empty list declares a manifold without configs.");
    return out;
}

std::vector<int> default_sa_pool(const Catalog& s, int b) {
    const Catalog sector(&s.shelf(), b);
    return expand_scheme_token(sector, SchemeMode::SaDefault, {0}, "default SA pool");
}

// Case-insensitive match of a whole name against a pattern whose '*' stands for
// any run of characters and '?' for one.
static bool glob_match(const char* pat, const char* str) {
    const char* star = nullptr;
    const char* mark = nullptr;
    while (*str != '\0') {
        if (*pat == '?' || (*pat != '\0' && fold(*pat) == fold(*str))) {
            ++pat;
            ++str;
        } else if (*pat == '*') {
            star = pat++;
            mark = str;
        } else if (star != nullptr) {
            pat = star + 1;
            str = ++mark;
        } else {
            return false;
        }
    }
    while (*pat == '*') ++pat;
    return *pat == '\0';
}

// Value of a non-negative integer of at most 9 decimal digits, false for any other string.
static bool parse_index(const std::string& digits, int& value) {
    if (digits.empty() || digits.size() > 9 || digits.find_first_not_of("0123456789") != std::string::npos)
        return false;
    value = std::stoi(digits);
    return true;
}

// Cycle type a scheme-class argument names (upper case), false for any other
// argument: T = (2); D<k>, k >= 2, = k disjoint transpositions; C<l>[X<l>...],
// each l >= 2, = cycles of those lengths, ascending.
static bool scheme_class_of(const std::string& arg, std::vector<int>& cycle) {
    auto count = [](const std::string& digits, int& value) { return parse_index(digits, value) && value >= 2; };
    cycle.clear();
    if (arg == "T") {
        cycle = {2};
        return true;
    }
    if (arg.size() < 2) return false;
    const std::string body = arg.substr(1);
    int k = 0;
    if (arg[0] == 'D') {
        if (!count(body, k)) return false;
        cycle.assign(k, 2);
        return true;
    }
    if (arg[0] != 'C') return false;
    for (size_t pos = 0; pos <= body.size();) {
        const size_t stop = std::min(body.find('X', pos), body.size());
        if (!count(body.substr(pos, stop - pos), k)) return false;
        cycle.push_back(k);
        pos = stop + 1;
    }
    std::sort(cycle.begin(), cycle.end());
    return true;
}

// Cycle type of every pairing scheme of the catalog relative to scheme 0, from
// the two-orbital geminal templates. A geminal of scheme s pairs the bonding
// orbital b (its lower index) with the antibonding partner a_s(b);
//   tau_s : a_0(b) -> a_s(b)  over every bonding orbital b,
// and the type is the ascending list of the cycle lengths >= 2 of tau_s.
static std::map<int, std::vector<int>> scheme_cycle_types(const Catalog& s,
                                                          const std::string& token) {
    std::map<int, std::map<int, int>> partners;
    if (const GeminalTemplate* gems = s.geminal_templates()) {
        const int* orbs = s.geminal_orbitals();
        for (int g = 0; g < s.n_geminals(); ++g) {
            if (gems[g].orb_n != 2)
                throw PSIEXCEPTION("REKS config token '" + token + "': scheme classes are defined "
                                   "for two-orbital geminals only.");
            const auto [lo, hi] = std::minmax(orbs[gems[g].orb_off], orbs[gems[g].orb_off + 1]);
            partners[gems[g].scheme][lo] = hi;
        }
    }
    std::map<int, std::vector<int>> types;
    // A catalog without geminals has no scheme classes.
    if (partners.empty()) return types;
    const std::map<int, int>& ref = partners.find(0)->second;
    for (const auto& [scheme, own] : partners) {
        std::map<int, int> tau;
        for (const auto& [b, a0] : ref) tau[a0] = own.find(b)->second;
        std::vector<int> lengths;
        std::set<int> seen;
        for (const auto& [start, unused] : tau) {
            int length = 0;
            for (int a = start; seen.insert(a).second; ++length) a = tau.find(a)->second;
            if (length >= 2) lengths.push_back(length);
        }
        std::sort(lengths.begin(), lengths.end());
        types[scheme] = std::move(lengths);
    }
    return types;
}

std::vector<int> expand_config_token(const Catalog& s, const std::string& token) {
    const std::string up = to_upper_copy(token);

    // The spin-projected base, and name patterns.
    const bool is_pattern =
        up.find('*') != std::string::npos || up.find('?') != std::string::npos;
    if (up == "SPS" || is_pattern) {
        const auto [pbegin, pend] = name_scan_range(s);
        std::vector<int> hits;
        for (int K = pbegin; K < pend; ++K) {
            const char* nm = s.config_label(K);
            if (nm == nullptr) continue;
            if (is_pattern) {
                if (glob_match(up.c_str(), nm)) hits.push_back(K);
                continue;
            }
            if (is_spin_projected(s.config_meta(K))) hits.push_back(K);
        }
        if (hits.empty())
            throw PSIEXCEPTION("REKS config token '" + token + "' matches no configuration of " +
                               scan_range_label(s) + ".");
        return hits;
    }

    // A scheme token is its base followed by scheme indices and scheme classes,
    // each behind ':', '-', '_' or ',' -- all four equivalent. Config type names
    // carry '_', so the separators are folded on a copy. A class adds its member
    // schemes in catalog order. No argument means scheme 0.
    std::string norm = up;
    for (char& c : norm)
        if (c == '_' || c == ':' || c == ',') c = '-';
    for (const SchemeToken& st : kSchemeTokens) {
        const std::string base(st.base);
        if (norm.rfind(base, 0) != 0) continue;
        std::vector<int> schemes;
        std::map<int, std::vector<int>> types;
        for (size_t pos = base.size(); pos < norm.size();) {
            const size_t stop   = norm.find('-', pos + 1);
            const size_t argend = (stop == std::string::npos) ? norm.size() : stop;
            const std::string arg = norm.substr(pos + 1, argend - pos - 1);
            std::vector<int> picked;
            std::vector<int> cycle;
            int index = 0;
            if (norm[pos] == '-' && parse_index(arg, index)) {
                picked.push_back(index);
            } else if (norm[pos] == '-' && scheme_class_of(arg, cycle)) {
                if (types.empty()) types = scheme_cycle_types(s, token);
                for (const auto& [scheme, type] : types)
                    if (type == cycle) picked.push_back(scheme);
                if (picked.empty())
                    throw PSIEXCEPTION("REKS config token '" + token + "': scheme class '" + arg +
                                       "' has no scheme among the " +
                                       std::to_string(types.size()) + " of this catalog.");
            } else {
                throw PSIEXCEPTION("REKS config token '" + token + "': '" + base +
                                   "' takes scheme indices (non-negative integers) and scheme "
                                   "classes (T, D<k>, C<l>[X<l>...]) behind ':', '-', '_' or ',', "
                                   "and nothing else.");
            }
            for (int scheme : picked) {
                if (std::find(schemes.begin(), schemes.end(), scheme) != schemes.end())
                    throw PSIEXCEPTION("REKS config token '" + token + "': scheme " +
                                       std::to_string(scheme) + " is reached twice.");
                schemes.push_back(scheme);
            }
            pos = argend;
        }
        if (schemes.empty()) schemes.push_back(0);
        return expand_scheme_token(s, st.mode, schemes, token);
    }
    const auto [begin, end] = name_scan_range(s);
    std::vector<int> out;
    if (up == "FULL") {
        out.reserve(end - begin);
        for (int K = begin; K < end; ++K) out.push_back(K);
        return out;
    }
    // Config type name (OSSa, Ta), case-insensitive.
    for (int K = begin; K < end; ++K) {
        const char* nm = s.config_type_name(K);
        if (nm != nullptr && fold_equal(up, nm)) out.push_back(K);
    }
    return out;
}

}  // namespace studio

bool alias_changed(Options& opts,
                   const std::string& primary,
                   const std::string& alias) {
    return opts[primary].has_changed() || opts[alias].has_changed();
}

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

namespace {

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

}  // namespace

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

int entry_depth(Data& d) {
    if (!d.is_array()) return 0;
    int mx = 0;
    for (int i = 0; i < static_cast<int>(d.size()); ++i) mx = std::max(mx, entry_depth(d[i]));
    return 1 + mx;
}

}  // namespace reks
}  // namespace psi
