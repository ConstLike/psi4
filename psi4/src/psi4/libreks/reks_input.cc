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
#include "reks_report.h"
#include "reks_report_level.h"

#include "psi4/psi4-dec.h"
#include "psi4/liboptions/liboptions.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libpsi4util/libpsi4util.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstring>
#include <map>
#include <numeric>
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
namespace {

// Run config range to search for names: the bound sector's block. Returns [begin, end).
std::pair<int, int> name_scan_range(const Catalog& s) {
    const int start = s.sector_config_start();
    return {start, start + s.sector_config_count()};
}

// Case folding of user tokens and catalog names: catalog names are not uniformly uppercase (a
// geminal wider than 2 orbitals carries lowercase sub-pair letters, OSSa1/OSSb1/...).
char fold(char c) { return static_cast<char>(std::toupper(static_cast<unsigned char>(c))); }

// upper (already folded) == fold(nm).
bool fold_equal(const std::string& upper, const char* nm) {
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

// config_label of the bound sector joined as "NAME1, NAME2, ..." in catalog order.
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

// Distinct config types of the bound sector's block, joined "TYPE1, TYPE2, ..." in
// first-occurrence catalog order.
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
bool is_spin_projected(const ConfigMeta& m) { return m.scheme == -1; }

// Pairing schemes of the catalog, numbered 0 .. n-1 over the geminal slots.
int catalog_n_schemes(const Catalog& s) {
    const GeminalTemplate* gems = s.geminal_templates();
    if (gems == nullptr) return 0;
    int hi = -1;
    for (int g = 0; g < s.n_geminals(); ++g) hi = std::max(hi, gems[g].scheme);
    return hi + 1;
}

// Name of the scanned block: the bound sector's 2S manifold.
std::string scan_range_label(const Catalog& s) {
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
constexpr SchemeToken kSchemeTokens[] = {{"MIXED-SCHEME", SchemeMode::Mixed},
                                         {"SINGLE-SCHEME", SchemeMode::Whole}};

// Unit windows of a scheme as sorted orbital-letter strings ("ac", "b"): its geminal
// templates and its doublet row, sorted.
std::vector<std::string> scheme_windows(const Catalog& s, int scheme) {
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
std::vector<std::string> definition_windows(const char* def) {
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
bool definition_doublet_aufbau(const Catalog& s, int scheme, const char* def) {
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
std::vector<int> expand_scheme_token(const Catalog& s, SchemeMode mode,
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

// Default SA pool of shelf sector b, run K in config order: PPS + OSS of scheme 0, i.e.
// configs with no doubly excited unit and at most one open-shell singlet unit, of a type
// without a triplet word, the doublet unit at its aufbau placement, that are scheme-0
// configs or spin-projected configs defined as one product of the scheme-0 units.
std::vector<int> default_sa_pool(const Catalog& s, int b) {
    const Catalog sector(&s.shelf(), b);
    return expand_scheme_token(sector, SchemeMode::SaDefault, {0}, "default SA pool");
}

// Case-insensitive match of a whole name against a pattern whose '*' stands for
// any run of characters and '?' for one.
bool glob_match(const char* pat, const char* str) {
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
bool parse_index(const std::string& digits, int& value) {
    if (digits.empty() || digits.size() > 9 || digits.find_first_not_of("0123456789") != std::string::npos)
        return false;
    value = std::stoi(digits);
    return true;
}

// Cycle type a scheme-class argument names (upper case), false for any other
// argument: T = (2); D<k>, k >= 2, = k disjoint transpositions; C<l>[X<l>...],
// each l >= 2, = cycles of those lengths, ascending.
bool scheme_class_of(const std::string& arg, std::vector<int>& cycle) {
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
std::map<int, std::vector<int>> scheme_cycle_types(const Catalog& s,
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

// Bulk config-selection token -> the bound sector's matching run config indices, in
// catalog order. Tokens (case-insensitive): "full" selects the whole sector block; "sps"
// the spin-projected base; a pattern holding '*' or '?' the names it matches; a
// config-type name selects every config of that type; "single-scheme[:N]" selects the
// configs of pairing scheme N; "mixed-scheme[:N]" selects the SSR state set on scheme N
// (its single-excitation configs plus every open-shell-singlet config). The
// spin-projected configs belong to no single scheme and are the manifold's base: every
// scheme token carries them whole and none repeats them. A scheme token takes one index
// or several ("mixed-scheme-1-2-3" = their union), each behind ':', '-', '_' or ',', and
// defaults to scheme 0; it throws when an index is malformed, repeated, out of range, or
// the selection is empty. Empty when the token is neither "full" nor a type present in
// the sector.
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

}  // namespace
}  // namespace studio

namespace {

// True iff the user assigned a value to either form of an alias pair.
bool alias_changed(Options& opts,
                   const std::string& primary,
                   const std::string& alias) {
    return opts[primary].has_changed() || opts[alias].has_changed();
}

// The Data entry of whichever alias the user set; throws if both were set. Without
// either set, primary's (default-valued) Data.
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

// One config-pool array (flat SA list or one SI row) -> global K indices. A string
// element is a config-pool entry, or "exclude:<entry>", which subtracts what that
// entry names from everything the list adds, whatever their order. A numeric
// element is a sector-local index, shifted by the bound sector's config_start.
std::vector<int> parse_config_indices(Data& arr, const reks::studio::Catalog& cat,
                                      bool allow_exclude) {
    const int config_start = cat.sector_config_start();
    std::vector<int> out;
    std::set<int> dropped;
    const int n = static_cast<int>(arr.size());
    out.reserve(n);
    for (int i = 0; i < n; ++i) {
        if (arr[i].type() != "string") {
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

// Nesting depth of one option entry: scalar = 0, list of scalars (or empty list) = 1,
// list of lists = 2, and so on.
int entry_depth(Data& d) {
    if (!d.is_array()) return 0;
    int mx = 0;
    for (int i = 0; i < static_cast<int>(d.size()); ++i) mx = std::max(mx, entry_depth(d[i]));
    return 1 + mx;
}

// Form probe: the first non-empty element fixes the nesting depth; every other
// non-empty element must match it. Returns -1 when all elements are empty lists
// (or the option itself is an empty list).
int probe_form(const char* optname, Data& src, int max_depth) {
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
}

}  // namespace

ActiveSpace parse_active_space(Options& options, int multiplicity) {
    if (!options["REKS"].has_changed()) {
        reks::report::input_error(
            "REKS active space not specified: set the 'reks' option to [N, M].");
    }
    // Active space [N, M]. Spin manifolds are declared through SA_REKS_2SPIN /
    // SI_REKS_2SPIN or the ladder order of nested config blocks; the molecule
    // multiplicity is always canonical (even N -> 1, odd N -> 2).
    if (options["REKS"].size() == 3) {
        reks::report::input_error(
            "REKS: the spin element was removed; 'reks' is [N, M] (2 elements). "
            "Select spin manifolds with SA_REKS_2SPIN / SI_REKS_2SPIN "
            "(e.g. the triplet states on the default SA ensemble: si_reks_2spin [2]).");
    }
    if (options["REKS"].size() != 2) {
        reks::report::input_error(
            "REKS: the 'reks' option must have exactly 2 elements [N, M], got " +
            std::to_string(options["REKS"].size()) + ".");
    }
    ActiveSpace as;
    as.N = static_cast<int>(options["REKS"][0].to_double());
    as.M = static_cast<int>(options["REKS"][1].to_double());
    const int expected_mult = studio::lowest_spin2(as.N) + 1;
    if (multiplicity != expected_mult) {
        reks::report::input_error(
            "REKS requires the canonical symmetric-Ms reference: N=" + std::to_string(as.N) +
            " implies molecule multiplicity " + std::to_string(expected_mult) +
            " (even N -> 1, odd N -> 2), but the molecule multiplicity is " +
            std::to_string(multiplicity) + ". Do not set the multiplicity to 2S+1; keep "
            "the canonical value and pick spin manifolds via SA_REKS_2SPIN / SI_REKS_2SPIN.");
    }
    // Optional unit list (unit tokens K, hK, dK, hdK); the units also name the blob file.
    if (options["REKS_GEMINAL_WIDTHS"].has_changed()) {
        Data& src = options["REKS_GEMINAL_WIDTHS"];
        std::vector<std::string> tokens;
        for (int i = 0; i < static_cast<int>(src.size()); ++i) {
            tokens.push_back(src[i].type() == "string" ? src[i].to_string()
                                                       : studio::unit_token_of_number(src[i].to_double()));
        }
        as.units = studio::parse_units(tokens, as.N, as.M);
    }

    // Extras-only run: SA_REKS_CONFIGS and SI_REKS_CONFIGS set with every entry empty
    // and SA_REKS_EXTRA set. No config is read, so the catalog is the empty one and
    // no installed blob is needed.
    auto set_and_empty = [&](const char* name, const char* alias, int max_depth) {
        return alias_changed(options, name, alias) &&
               probe_form(name, read_alias(options, name, alias), max_depth) < 0;
    };
    as.extras_only = set_and_empty("SA_REKS_CONFIGS", "REKS_SA_CONFIGS", 1) &&
                     set_and_empty("SI_REKS_CONFIGS", "REKS_SI_CONFIGS", 2) &&
                     alias_changed(options, "SA_REKS_EXTRA", "REKS_SA_EXTRA");
    // SI_REKS_DH picks the dressed shelf at load (the dressing records enter its run tables).
    as.dress = options.get_bool("SI_REKS_DH");
    if (as.dress && as.extras_only)
        reks::report::input_error("SI_REKS_DH: an extras-only run has no catalog and so no dressing record.");
    return as;
}

namespace {

// Pool options resolved against cat, the (N, M) shelf, phase by phase into plan; sector-local
// reads go through blob_view. label_trace collects the label / ladder bindings appended to
// resolution-failure error text.
struct InputResolver {
    // Typed SA block bound to a blob sector. A ladder-mode empty block skips its rung;
    // an explicitly labeled block declares its manifold even when empty.
    struct SaBlockBind {
        int blob;
        std::vector<int> Ks;
    };
    // SI group bound to a blob sector: 2-level = one implicit group of cassettes,
    // 3-level = one group per outer entry. An explicitly labeled empty group declares
    // its manifold; ladder mode declares only via content.
    struct SiGroupBind {
        int blob;
        std::vector<std::vector<int>> cassettes;
    };

    Options& options;
    const studio::Catalog& cat;
    const int N;
    const int M;
    const bool dress;
    const int lowest_2s;
    const int n_avail;
    std::string label_trace;

    std::vector<SaBlockBind> sa_blocks;
    bool have_si_2spin = false;
    std::vector<int> si_labels;
    bool have_si_store = false;
    std::vector<int> si_store;  // typed cassette order
    bool have_dh_source = false;
    bool have_dh_roots = false;
    std::vector<studio::HeffSource> dh_source;  // typed cassette order
    std::vector<int> dh_roots;                  // typed cassette order
    std::vector<SiGroupBind> si_groups;
    bool si_default_deferred = false;  // default cassette on run sector 0
    Data* si_implicit_src = nullptr;   // 2-level form; the group's sector is run sector 0
    std::vector<int> weight_perm;      // canonical -> typed SA pool position
    InputPlan plan;

    InputResolver(Options& options, const studio::Catalog& cat, const ActiveSpace& active)
        : options(options),
          cat(cat),
          N(active.N),
          M(active.M),
          dress(active.dress),
          lowest_2s(studio::lowest_spin2(active.N)),
          n_avail(cat.n_sectors_available()) {}

    studio::Catalog blob_view(int b) const;
    std::string avail_2s_csv() const;
    std::string ladder_map_csv(const char* unit) const;
    void trace_label(const char* unit, int i, int spin2, bool ladder);
    std::string with_trace(const std::string& msg) const;
    std::vector<int> parse_2spin(const char* optname, Data& src) const;
    int blob_of_2s(const char* optname, int t) const;
    std::pair<int, int> bind_entry(const char* unit, const char* label_opt, const std::vector<int>& labels,
                                   bool labeled, int i);
    std::vector<int> parse_block_sa(Data& list, int b, const std::string& where) const;
    std::vector<int> parse_cassette_si(Data& list, int b, const std::string& where) const;
    std::vector<std::vector<int>> parse_si_group(Data& grp, int b, int gi, int spin2) const;
    std::vector<std::vector<int>> default_si_cassettes(int b) const;
    void check_per_cassette_count(const char* option, size_t n_entries) const;

    void resolve_sa_blocks();
    void read_si_labels();
    void read_store_counts();
    void read_dh_lists();
    void resolve_si_groups();
    void build_run_set();
    void add_deferred_defaults();
    void build_sa_pool();
    void read_extras();
    void read_weights();
    void drop_zero_weights();
    void build_si_lists();
    void check_store_counts();
    void resolve_dh_windows();
};

// Catalog view bound to catalog sector b: sector-local config indices and names
// resolve within that manifold's config block.
studio::Catalog InputResolver::blob_view(int b) const {
    return studio::Catalog(&cat.shelf(), b);
}

// Available manifolds as "0, 2, 4" for error text.
std::string InputResolver::avail_2s_csv() const {
    std::string avail;
    for (int b = 0; b < n_avail; ++b) {
        if (b) avail += ", ";
        avail += std::to_string(cat.sector_entry(b).spin2);
    }
    return avail;
}

// Ladder assignment as "block 0 -> 2S=0, ..." for error text.
std::string InputResolver::ladder_map_csv(const char* unit) const {
    std::string s;
    for (int b = 0; b < n_avail; ++b) {
        if (b) s += ", ";
        s += std::string(unit) + " " + std::to_string(b) + " -> 2S=" +
             std::to_string(cat.sector_entry(b).spin2);
    }
    return s;
}

void InputResolver::trace_label(const char* unit, int i, int spin2, bool ladder) {
    label_trace += std::string("  ") + unit + " " + std::to_string(i) + " -> 2S=" +
                   std::to_string(spin2) + (ladder ? " (ladder)" : " (explicit)") + "\n";
}

std::string InputResolver::with_trace(const std::string& msg) const {
    return label_trace.empty() ? msg : msg + "\n  Resolved so far:\n" + label_trace;
}

// Flat list of 2S labels: >= 0, pairwise distinct; manifold existence is
// checked at blob resolution.
std::vector<int> InputResolver::parse_2spin(const char* optname, Data& src) const {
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
}

// Blob sector whose manifold is 2S=t, fail-closed with the available listing.
int InputResolver::blob_of_2s(const char* optname, int t) const {
    for (int b = 0; b < n_avail; ++b)
        if (cat.sector_entry(b).spin2 == t) return b;
    reks::report::input_error(with_trace(
        std::string(optname) + ": active space [" + std::to_string(N) + ", " +
        std::to_string(M) + "] has no 2S=" + std::to_string(t) +
        " spin manifold (available 2S: " + avail_2s_csv() + ")."));
}

// (blob sector, 2S) of typed entry i: labels[i] when labeled, ladder rung i otherwise.
std::pair<int, int> InputResolver::bind_entry(const char* unit, const char* label_opt,
                                              const std::vector<int>& labels, bool labeled, int i) {
    const int spin2 = labeled ? labels[i] : cat.sector_entry(i).spin2;
    const int b = labeled ? blob_of_2s(label_opt, spin2) : i;
    trace_label(unit, i, spin2, !labeled);
    return {b, spin2};
}

// Parse+validate one SA block's local-index/name list into global K indices.
std::vector<int> InputResolver::parse_block_sa(Data& list, int b, const std::string& where) const {
    const studio::Catalog cv = blob_view(b);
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
}

// Parse+validate one SI cassette's local-index/name list into global K indices.
// A cassette is the basis of one SI subspace, so it is a SET: an entry repeated
// by overlapping bulk tokens or by hand keeps its first position and drops the
// rest. The SA pool stays a weighted list, where a repeat is an error.
std::vector<int> InputResolver::parse_cassette_si(Data& list, int b, const std::string& where) const {
    const studio::Catalog cv = blob_view(b);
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
}

// One SI group entry (the 2-level list of cassettes or one 3-level group) -> its non-empty cassettes.
std::vector<std::vector<int>> InputResolver::parse_si_group(Data& grp, int b, int gi, int spin2) const {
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
}

// Non-empty default SI cassettes of blob sector b.
std::vector<std::vector<int>> InputResolver::default_si_cassettes(int b) const {
    const studio::Catalog cv = blob_view(b);
    const int count = cv.sector_config_count();
    if (count == 0) return {};
    std::vector<int> Ks(count);
    std::iota(Ks.begin(), Ks.end(), cv.sector_config_start());
    return {std::move(Ks)};
}

// A per-cassette option list: one value per SI cassette.
void InputResolver::check_per_cassette_count(const char* option, size_t n_entries) const {
    if (n_entries == 0)
        reks::report::input_error(std::string(option) + ": set but empty; omit it or list one value per SI "
                                  "cassette.");
    if (plan.si_lists.empty())
        reks::report::input_error(std::string(option) + ": set but the run has no SI cassettes.");
    if (n_entries != plan.si_lists.size())
        reks::report::input_error(std::string(option) + ": " + std::to_string(n_entries) + " value(s) for " +
                                  std::to_string(plan.si_lists.size()) +
                                  " SI cassette(s); list exactly one per cassette.");
}

// SA blocks in typed order: labeled by SA_REKS_2SPIN, laddered, or the default pool.
void InputResolver::resolve_sa_blocks() {
    const bool have_sa       = alias_changed(options, "SA_REKS_CONFIGS", "REKS_SA_CONFIGS");
    const bool have_sa_2spin = alias_changed(options, "SA_REKS_2SPIN", "REKS_SA_2SPIN");
    std::vector<int> sa_labels;
    if (have_sa_2spin)
        sa_labels = parse_2spin("SA_REKS_2SPIN", read_alias(options, "SA_REKS_2SPIN", "REKS_SA_2SPIN"));

    if (have_sa) {
        Data& src = read_alias(options, "SA_REKS_CONFIGS", "REKS_SA_CONFIGS");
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
        } else if (n_blocks > n_avail) {
            reks::report::input_error(
                "SA_REKS_CONFIGS: active space [" + std::to_string(N) + ", " +
                std::to_string(M) + "] has " + std::to_string(n_avail) +
                " spin manifolds, got " + std::to_string(n_blocks) + " SA blocks. "
                "Ladder mode maps block i to the i-th available manifold (" +
                ladder_map_csv("block") + "); use SA_REKS_2SPIN for explicit labels.");
        }
        for (int i = 0; i < n_blocks; ++i) {
            Data& blk = flat ? src : src[i];
            if (!have_sa_2spin && static_cast<int>(blk.size()) == 0) continue;  // ladder []: skip rung
            const auto [b, spin2] = bind_entry("SA block", "SA_REKS_2SPIN", sa_labels, have_sa_2spin, i);
            sa_blocks.push_back({b, parse_block_sa(
                blk, b, "SA block " + std::to_string(i) + " (2S=" + std::to_string(spin2) + ")")});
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
        const int b = bind_entry("SA block", "SA_REKS_2SPIN", sa_labels, true, 0).first;
        sa_blocks.push_back({b, studio::default_sa_pool(cat, b)});
    } else {
        // Default SA ensemble: the lowest-manifold PPS + OSS pool, whatever the SI declares.
        const int b = blob_of_2s("SA_REKS_CONFIGS", lowest_2s);
        sa_blocks.push_back({b, studio::default_sa_pool(cat, b)});
    }
}

void InputResolver::read_si_labels() {
    have_si_2spin = alias_changed(options, "SI_REKS_2SPIN", "REKS_SI_2SPIN");
    if (have_si_2spin)
        si_labels = parse_2spin("SI_REKS_2SPIN", read_alias(options, "SI_REKS_2SPIN", "REKS_SI_2SPIN"));
}

// Per-cassette count of stored SI states; entry t governs the t-th typed cassette.
void InputResolver::read_store_counts() {
    have_si_store = alias_changed(options, "SI_REKS_STORE_STATES", "REKS_SI_STORE_STATES");
    if (!have_si_store) return;
    Data& src = read_alias(options, "SI_REKS_STORE_STATES", "REKS_SI_STORE_STATES");
    const int n_entries = static_cast<int>(src.size());
    si_store.reserve(n_entries);
    for (int i = 0; i < n_entries; ++i) si_store.push_back(static_cast<int>(src[i].to_double()));
}

// Per-cassette H_eff source (SCALAR | SPECTRAL) and Spectral window size k; entry t governs the t-th
// typed cassette.
void InputResolver::read_dh_lists() {
    have_dh_source = options["SI_REKS_DH_SOURCE"].has_changed();
    have_dh_roots = options["SI_REKS_DH_ROOTS"].has_changed();
    if (have_dh_source) {
        Data& src = options["SI_REKS_DH_SOURCE"];
        for (int i = 0; i < static_cast<int>(src.size()); ++i) {
            const std::string v = src[i].type() == "string" ? to_upper_copy(src[i].to_string()) : std::string();
            if (v != "SCALAR" && v != "SPECTRAL")
                reks::report::input_error("SI_REKS_DH_SOURCE: entry " + std::to_string(i) +
                                          " is not SCALAR or SPECTRAL; list one source per SI cassette.");
            dh_source.push_back(v == "SPECTRAL" ? studio::HeffSource::Spectral : studio::HeffSource::Scalar);
        }
    }
    if (have_dh_roots) {
        Data& src = options["SI_REKS_DH_ROOTS"];
        for (int i = 0; i < static_cast<int>(src.size()); ++i) dh_roots.push_back(static_cast<int>(src[i].to_double()));
    }
}

// SI groups in typed order: labeled by SI_REKS_2SPIN, laddered, or deferred to run sector 0.
void InputResolver::resolve_si_groups() {
    if (alias_changed(options, "SI_REKS_CONFIGS", "REKS_SI_CONFIGS")) {
        Data& src = read_alias(options, "SI_REKS_CONFIGS", "REKS_SI_CONFIGS");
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
        if (form == 1) {
            if (have_si_2spin) {
                // 2-level with one label: the implicit group lands on that manifold.
                const int b = bind_entry("SI group", "SI_REKS_2SPIN", si_labels, true, 0).first;
                si_groups.push_back({b, parse_si_group(src, b, 0, si_labels[0])});
            } else {
                si_implicit_src = &src;  // sector known once the run set is built
            }
        } else if (form < 0 && !have_si_2spin) {
            // Present, all-empty and unlabeled: explicitly no SI anywhere; no default.
        } else {
            // 3-level (or labeled all-empty): one group per outer entry, labeled or laddered.
            if (have_si_2spin) {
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
            } else if (n_elems > n_avail) {
                reks::report::input_error(
                    "SI_REKS_CONFIGS: active space [" + std::to_string(N) + ", " +
                    std::to_string(M) + "] has " + std::to_string(n_avail) +
                    " spin manifolds, got " + std::to_string(n_elems) + " SI groups. "
                    "Ladder mode maps group i to the i-th available manifold (" +
                    ladder_map_csv("group") + "); use SI_REKS_2SPIN for explicit labels.");
            }
            for (int i = 0; i < n_elems; ++i) {
                Data& grp = src[i];
                if (!have_si_2spin && static_cast<int>(grp.size()) == 0) continue;  // ladder []: skip rung
                const auto [b, spin2] = bind_entry("SI group", "SI_REKS_2SPIN", si_labels, have_si_2spin, i);
                SiGroupBind g{b, parse_si_group(grp, b, i, spin2)};
                // A labeled empty group declares its manifold; a content-free ladder group declares nothing.
                if (!have_si_2spin && g.cassettes.empty()) continue;
                si_groups.push_back(std::move(g));
            }
        }
    } else if (have_si_2spin) {
        if (si_labels.size() != 1) {
            reks::report::input_error(
                "SI_REKS_2SPIN: " + std::to_string(si_labels.size()) + " labels but "
                "SI_REKS_CONFIGS is absent (one default cassette); a single label [x] "
                "puts the default SI cassette on manifold x.");
        }
        const int b = bind_entry("SI group", "SI_REKS_2SPIN", si_labels, true, 0).first;
        si_groups.push_back({b, default_si_cassettes(b)});
    } else {
        si_default_deferred = true;
    }
}

// Run set: manifolds declared by SA blocks and SI groups; empty -> the lowest
// available manifold. Run ordinals ascend in 2S (std::set iterates ascending,
// and the blob sector table is ascending in 2S).
void InputResolver::build_run_set() {
    std::set<int> run_blobs;
    for (const auto& blk : sa_blocks) run_blobs.insert(blk.blob);
    for (const auto& g : si_groups) run_blobs.insert(g.blob);
    if (run_blobs.empty()) run_blobs.insert(0);

    plan.run_to_blob.assign(run_blobs.begin(), run_blobs.end());
    plan.blob_to_run_sector.assign(n_avail, -1);
    for (int s = 0; s < static_cast<int>(plan.run_to_blob.size()); ++s) {
        const int b = plan.run_to_blob[s];
        plan.blob_to_run_sector[b] = s;
        plan.declared_2S.push_back(cat.sector_entry(b).spin2);
    }
}

// Deferred SI defaults land on run sector 0 (the run's lowest manifold).
void InputResolver::add_deferred_defaults() {
    const int b0 = plan.run_to_blob[0];
    if (si_implicit_src) {
        SiGroupBind g{b0, parse_si_group(*si_implicit_src, b0, 0, plan.declared_2S[0])};
        if (!g.cassettes.empty()) si_groups.push_back(std::move(g));
    }
    if (si_default_deferred) si_groups.push_back({b0, default_si_cassettes(b0)});
}

// Positions of v ordered by ascending .blob, typed order kept among equal blobs.
template <typename B>
std::vector<int> blob_order(const std::vector<B>& v) {
    std::vector<int> order(v.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return v[a].blob < v[b].blob; });
    return order;
}

// SA pool in canonical order: blocks sorted by ascending manifold, config order
// preserved within each block. weight_perm maps each canonical config position
// to its typed position so explicit SA_REKS_WEIGHTS (given as typed) follow.
void InputResolver::build_sa_pool() {
    plan.sa_sector_counts.assign(plan.run_to_blob.size(), 0);
    const int nb = static_cast<int>(sa_blocks.size());
    std::vector<int> typed_off(nb, 0);
    for (int j = 1; j < nb; ++j)
        typed_off[j] = typed_off[j - 1] + static_cast<int>(sa_blocks[j - 1].Ks.size());
    for (int j : blob_order(sa_blocks)) {
        const auto& blk = sa_blocks[j];
        plan.sa_sector_counts[plan.blob_to_run_sector[blk.blob]] = static_cast<int>(blk.Ks.size());
        for (int k = 0; k < static_cast<int>(blk.Ks.size()); ++k) {
            plan.sa_Ks.push_back(blk.Ks[k]);
            weight_perm.push_back(typed_off[j] + k);
        }
    }
}

// SA extra determinants: runtime Slater determinants added to the SA ensemble
// (orbital optimization only; absent from SI). One microstate each, occupation
// vector [alpha(M) | beta(M)].
void InputResolver::read_extras() {
    if (!alias_changed(options, "SA_REKS_EXTRA", "REKS_SA_EXTRA")) return;
    const int n_active_orb = cat.n_active_orbitals();
    const int n_active_elec = cat.n_electrons();
    Data& src = read_alias(options, "SA_REKS_EXTRA", "REKS_SA_EXTRA");
    const int n = static_cast<int>(src.size());
    plan.extra_microstates.reserve(n);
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
        studio::Microstate m{};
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
        plan.extra_microstates.push_back(m);
    }
}

// SA weights over the full pool: config weights first, then extra-determinant
// weights. Length = n_configs_selected + n_extra; non-negative, sum to 1.
void InputResolver::read_weights() {
    const size_t n_configs = plan.sa_Ks.size();
    const int n_extra = static_cast<int>(plan.extra_microstates.size());
    const int n_pool = static_cast<int>(n_configs) + n_extra;
    if (n_pool == 0) {
        reks::report::input_error(
            "The REKS SA ensemble is empty: SA_REKS_CONFIGS selected no configurations "
            "and SA_REKS_EXTRA supplied no microstates. The SA ensemble needs at least one.");
    }
    if (alias_changed(options, "SA_REKS_WEIGHTS", "REKS_SA_WEIGHTS")) {
        Data& src = read_alias(options, "SA_REKS_WEIGHTS", "REKS_SA_WEIGHTS");
        if (static_cast<int>(src.size()) != n_pool) {
            reks::report::input_error(
                "SA_REKS_WEIGHTS: expected " + std::to_string(n_pool) +
                " weights (SA_REKS_CONFIGS=" + std::to_string(n_configs) +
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
        plan.sa_weights.resize(n_configs);
        for (size_t i = 0; i < n_configs; ++i) plan.sa_weights[i] = all[weight_perm[i]];
        plan.extra_weights.assign(all.begin() + n_configs, all.end());
    } else {
        const double w = 1.0 / static_cast<double>(n_pool);
        plan.sa_weights.assign(n_configs, w);
        plan.extra_weights.assign(n_extra, w);
    }
}

// Zero-weight members leave the SA pool: they do not enter the SA-REKS
// ensemble, so their FON is not SA-optimized. A config that is also an SI
// member has its SI-only geminals relaxed post-SCF; an extra determinant
// has no SI role and is dropped.
void InputResolver::drop_zero_weights() {
    // sa_Ks is sector-contiguous: run sector s owns the next sa_sector_counts[s] entries.
    const int n_run_sectors = static_cast<int>(plan.run_to_blob.size());
    std::vector<int> kept_Ks;
    std::vector<double> kept_w;
    std::vector<int> kept_counts(n_run_sectors, 0);
    size_t i = 0;
    for (int s = 0; s < n_run_sectors; ++s) {
        for (int k = 0; k < plan.sa_sector_counts[s]; ++k, ++i) {
            if (plan.sa_weights[i] != 0.0) {
                kept_Ks.push_back(plan.sa_Ks[i]);
                kept_w.push_back(plan.sa_weights[i]);
                ++kept_counts[s];
                continue;
            }
            if (!reks::report::reports(2)) continue;
            const int K = plan.sa_Ks[i];
            outfile->Printf("  REKS: SA config K=%d (%s, 2S=%d) excluded from the SA pool: "
                            "zero weight.\n", K,
                            reks::report::si_config_name(cat, K).c_str(), plan.declared_2S[s]);
        }
    }
    plan.sa_sector_counts = std::move(kept_counts);
    plan.sa_Ks = std::move(kept_Ks);
    plan.sa_weights = std::move(kept_w);

    std::vector<studio::Microstate> kept_m;
    std::vector<double> kept_ew;
    for (size_t e = 0; e < plan.extra_microstates.size(); ++e) {
        if (plan.extra_weights[e] != 0.0) {
            kept_m.push_back(plan.extra_microstates[e]);
            kept_ew.push_back(plan.extra_weights[e]);
            continue;
        }
        if (reks::report::reports(2))
            outfile->Printf("  REKS: SA_REKS_EXTRA[%zu] excluded from the SA pool: zero weight "
                            "(extra microstates are not SI members).\n", e);
    }
    plan.extra_microstates = std::move(kept_m);
    plan.extra_weights = std::move(kept_ew);
}

// SI cassettes in canonical group order (ascending manifold), cassette order
// preserved within each group. si_lists[i] holds cassette i's global-K configs;
// si_sectors[i] its run sector for FON dispatch; si_print_order lists the canonical
// indices in typed group order.
void InputResolver::build_si_lists() {
    const int ng = static_cast<int>(si_groups.size());
    std::vector<int> typed_first(ng, 0);
    for (int j = 1; j < ng; ++j)
        typed_first[j] = typed_first[j - 1] + static_cast<int>(si_groups[j - 1].cassettes.size());
    const std::vector<int> order = blob_order(si_groups);
    for (int j : order) {
        const int s = plan.blob_to_run_sector[si_groups[j].blob];
        for (auto& Ks : si_groups[j].cassettes) {
            plan.si_lists.push_back(std::move(Ks));
            plan.si_sectors.push_back(s);
        }
    }
    plan.si_print_order.assign(plan.si_lists.size(), 0);
    int canonical = 0;
    for (int j : order)
        for (size_t m = 0; m < si_groups[j].cassettes.size(); ++m)
            plan.si_print_order[typed_first[j] + m] = canonical++;
}

// One store count per SI cassette, each within its cassette's dimension; entry t
// (typed order) -> canonical cassette si_print_order[t].
void InputResolver::check_store_counts() {
    if (!have_si_store) return;
    check_per_cassette_count("SI_REKS_STORE_STATES", si_store.size());
    for (size_t i = 0; i < si_store.size(); ++i) {
        if (si_store[i] < -1) {
            reks::report::input_error(
                "SI_REKS_STORE_STATES: entry " + std::to_string(i) + " is " +
                std::to_string(si_store[i]) + "; each value is a state count, 0 = none, "
                "-1 = all.");
        }
        const int dim = static_cast<int>(plan.si_lists[plan.si_print_order[i]].size());
        if (si_store[i] > dim) {
            reks::report::input_error(
                "SI_REKS_STORE_STATES: entry " + std::to_string(i) + " is " +
                std::to_string(si_store[i]) + " but its SI cassette has dimension " +
                std::to_string(dim) + ".");
        }
    }
    plan.si_store.resize(si_store.size());
    for (size_t t = 0; t < si_store.size(); ++t) plan.si_store[plan.si_print_order[t]] = si_store[t];
}

// H_eff source and window of each SI cassette (typed order): SCALAR with k = 0, SPECTRAL with k >= 1 or -1
// (every root) up to the cassette's dimension; absent SOURCE = every cassette SCALAR.
void InputResolver::resolve_dh_windows() {
    if ((have_dh_source || have_dh_roots) && !dress)
        reks::report::input_error(std::string(have_dh_source ? "SI_REKS_DH_SOURCE" : "SI_REKS_DH_ROOTS") +
                                  ": set while SI_REKS_DH is false; the H_eff source and window apply to the "
                                  "SI_REKS_DH correction.");
    if (have_dh_source) check_per_cassette_count("SI_REKS_DH_SOURCE", dh_source.size());
    if (have_dh_roots) check_per_cassette_count("SI_REKS_DH_ROOTS", dh_roots.size());
    plan.si_source.assign(plan.si_lists.size(), studio::HeffSource::Scalar);
    plan.si_window.assign(plan.si_lists.size(), 0);
    for (size_t t = 0; t < plan.si_lists.size() && (have_dh_source || have_dh_roots); ++t) {
        const int c = plan.si_print_order[t];
        const bool spectral = have_dh_source && dh_source[t] == studio::HeffSource::Spectral;
        const int k = have_dh_roots ? dh_roots[t] : 0;
        const int dim = static_cast<int>(plan.si_lists[c].size());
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
        if (spectral && k > 0 && have_si_store && plan.si_store[c] > k)
            reks::report::input_error("SI_REKS_STORE_STATES: " + entry + " is " + std::to_string(plan.si_store[c]) +
                                      " but its SPECTRAL cassette exports the " + std::to_string(k) +
                                      " dressed states of SI_REKS_DH_ROOTS.");
        if (spectral) plan.si_source[c] = studio::HeffSource::Spectral;
        plan.si_window[c] = k;
    }
}

}  // namespace

InputPlan resolve_input(Options& options, const studio::Catalog& cat, const ActiveSpace& active) {
    InputResolver r(options, cat, active);
    r.resolve_sa_blocks();
    r.read_si_labels();
    r.read_store_counts();
    r.read_dh_lists();
    r.resolve_si_groups();
    r.build_run_set();
    r.add_deferred_defaults();
    r.build_sa_pool();
    r.read_extras();
    r.read_weights();
    r.drop_zero_weights();
    r.build_si_lists();
    r.check_store_counts();
    r.resolve_dh_windows();
    return std::move(r.plan);
}

}  // namespace reks
}  // namespace psi
