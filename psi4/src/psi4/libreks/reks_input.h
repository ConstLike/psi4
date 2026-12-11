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

#ifndef REKS_INPUT_H
#define REKS_INPUT_H

// REKS input reading: option alias pairs, nesting depth of list options and the config-pool grammar
// (config names, bulk tokens, scheme tokens, default SA / SI pools, uniform weights) over a catalog.
// report::input_error is declared in reks_report_level.h (the catalog loader raises it without this
// header) and defined in reks_input.cc.
#include "reks_arch.h"
#include "reks_report_level.h"

#include <string>
#include <vector>

namespace psi {

class Data;
class Options;

namespace reks {

/// Returns true iff user assigned a value to either form of an alias pair.
bool alias_changed(Options& opts, const std::string& primary, const std::string& alias);

/// Returns the Data entry for whichever alias the user set; throws if both
/// were set. Precondition: alias_changed() holds, else returns primary's
/// (default-valued) Data.
Data& read_alias(Options& opts, const std::string& primary, const std::string& alias);

/// One config-pool array (flat SA list or one SI row) -> global K indices. A
/// string element is a config-pool entry, or "exclude:<entry>", which subtracts
/// what that entry names from everything the list adds, whatever their order. A
/// numeric element is a sector-LOCAL int index (shifted by the selected sector's
/// config_start). No range/dup validation here.
std::vector<int> parse_config_indices(Data& arr, const studio::Catalog& cat, bool allow_exclude);

/// Nesting depth of one option entry: scalar = 0, list of scalars (or empty
/// list) = 1, list of lists = 2, and so on.
int entry_depth(Data& d);

namespace studio {

/// Default SI si_cassettes: single si_cassette holding the bound sector's config block,
/// [config_start, config_start + config_count) in run config indices.
std::vector<std::vector<int>> default_si_indices(const Catalog& s);

/// config_label display name -> run config index K of the bound sector
/// (case-insensitive), or -1 if the name is not in it.
int find_config_index(const Catalog& s, const std::string& name);

/// Default SA pool of shelf sector b, run K in config order: PPS + OSS of scheme 0, i.e.
/// configs with no doubly excited unit and at most one open-shell singlet unit, of a type
/// without a triplet word, the doublet unit at its aufbau placement, that are scheme-0
/// configs or spin-projected configs defined as one product of the scheme-0 units.
std::vector<int> default_sa_pool(const Catalog& s, int b);

/// config_label of the bound sector joined as "NAME1, NAME2, ..." in catalog order.
std::string config_names_csv(const Catalog& s);

/// Distinct config types of the bound sector's block, joined "TYPE1, TYPE2, ..."
/// in first-occurrence catalog order.
std::string config_types_csv(const Catalog& s);

/// Bulk config-selection token -> the bound sector's matching run config
/// indices, in catalog order. Tokens (case-insensitive): "full" selects the
/// whole sector block; "sps" the spin-projected base; a pattern holding '*' or
/// '?' the names it matches; a config-type name selects every config of that type;
/// "single-scheme[:N]" selects the configs of pairing scheme N; "mixed-scheme[:N]"
/// selects the SSR state set on scheme N (its single-excitation configs plus every
/// open-shell-singlet config). The spin-projected configs belong to no single
/// scheme and are the manifold's base: every scheme token carries them whole and
/// none repeats them. A scheme token takes one index or several
/// ("mixed-scheme-1-2-3" = their union), each behind ':', '-', '_' or ',', and
/// defaults to scheme 0; it throws when an index is malformed, repeated, out of
/// range, or the selection is empty. Empty when the token is neither "full" nor a
/// type present in the sector.
std::vector<int> expand_config_token(const Catalog& s, const std::string& token);

/// Uniform weights vector of length n; each entry = 1.0 / n. Returns empty
/// vector when n <= 0.
std::vector<double> uniform_weights(int n);

}  // namespace studio
}  // namespace reks
}  // namespace psi

#endif  // REKS_INPUT_H
