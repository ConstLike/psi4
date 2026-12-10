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

#include "reks_analysis.h"

#include "reks_report.h"

#include "psi4/liboptions/liboptions.h"

#include <algorithm>
#include <cctype>
#include <regex>

namespace psi {
namespace reks {
namespace analysis {

const std::array<TaskName, kTaskCount>& task_names() {
    static const std::array<TaskName, kTaskCount> table = {{
        {kDipole, "DIPOLE", "permanent and difference dipoles of the states"},
        {kQuadrupole, "QUADRUPOLE", "quadrupoles of the states, full Cartesian and traceless"},
        {kTransitionDipole, "TRANSITION_DIPOLE", "transition dipoles, oscillator strengths f_len"},
        {kTransitionQuadrupole, "TRANSITION_QUADRUPOLE", "transition second moments, trace included"},
        {kETdmVel, "E_TDM_VEL", "velocity transition moments, oscillator strengths f_vel"},
        {kMTdm, "M_TDM", "magnetic transition moments, rotatory strengths"},
        {kMullikenCharges, "MULLIKEN_CHARGES", "Mulliken charges of the states"},
        {kLowdinCharges, "LOWDIN_CHARGES", "Lowdin charges of the states"},
        {kMullikenSpins, "MULLIKEN_SPINS", "Mulliken spin populations of the 2S > 0 states"},
        {kLowdinSpins, "LOWDIN_SPINS", "Lowdin spin populations of the 2S > 0 states"},
        {kTransitionCharges, "TRANSITION_CHARGES", "Mulliken and Lowdin transition charges"},
        {kMayerIndices, "MAYER_INDICES", "Mayer bond indices of the states"},
        {kWibergLowdinIndices, "WIBERG_LOWDIN_INDICES", "Wiberg-Lowdin bond indices of the states"},
        {kNoOccupations, "NO_OCCUPATIONS", "natural occupation numbers and natural orbitals of the states"},
        {kDensities, "DENSITIES", "active 1-RDMs of the states and the adiabatic 1-RDM (stored)"},
        {kRadical, "RADICAL", "radical indices; unpaired atomic populations (stored)"},
        {kNto, "NTO", "NTO weights and participation ratios; natural transition orbitals (stored)"},
        {kExciton, "EXCITON", "exciton and CT descriptors, hole/electron populations; NDOs (stored)"},
        {kFragmentCouplings, "FRAGMENT_COUPLINGS", "FCD and FED (FSD for 2S > 0) fragment couplings"},
    }};
    return table;
}

std::string multipole_name(int order) {
    return "MULTIPOLE(" + (order > 0 ? std::to_string(order) : std::string("n")) + ")";
}

std::vector<std::string> valid_names() {
    std::vector<std::string> out;
    for (const auto& t : task_names()) out.emplace_back(t.name);
    out.emplace_back(multipole_name(0));
    out.emplace_back("ALL");
    return out;
}

bool Request::needs_moments() const {
    return computed[kDipole] || computed[kQuadrupole] || computed[kTransitionDipole] ||
           computed[kTransitionQuadrupole] || computed[kExciton] || multipole_order > 0;
}

bool Request::needs_velocity() const { return computed[kETdmVel] || computed[kMTdm]; }

bool Request::needs_populations() const {
    return computed[kMullikenCharges] || computed[kLowdinCharges] || computed[kMullikenSpins] ||
           computed[kLowdinSpins] || computed[kTransitionCharges] || computed[kRadical] || computed[kExciton] ||
           computed[kFragmentCouplings];
}

bool Request::needs_bonds() const { return computed[kMayerIndices] || computed[kWibergLowdinIndices]; }

bool Request::any() const {
    return multipole_order > 0 ||
           std::any_of(computed.begin(), computed.end(), [](bool b) { return b; });
}

namespace {

// computed = requested closed under the block dependencies.
void close(Request& r) {
    r.computed = r.requested;
    auto& c = r.computed;
    if (c[kRadical]) c[kNoOccupations] = true;
    if (c[kFragmentCouplings])
        c[kMullikenCharges] = c[kLowdinCharges] = c[kTransitionCharges] = c[kLowdinSpins] = true;
    if (c[kNto]) c[kExciton] = true;
    if (c[kETdmVel] || c[kMTdm]) c[kETdmVel] = c[kMTdm] = true;
    if (c[kMTdm]) c[kTransitionDipole] = true;
}

// Option entry i without white space, upper case.
std::string entry_name(Data& list, size_t i) {
    std::string name = list[i].to_string();
    name.erase(std::remove_if(name.begin(), name.end(), [](unsigned char ch) { return std::isspace(ch); }),
               name.end());
    std::transform(name.begin(), name.end(), name.begin(),
                   [](unsigned char ch) { return static_cast<char>(std::toupper(ch)); });
    return name;
}

[[noreturn]] void unknown_name(const std::string& option, const std::string& what, const std::string& name,
                               const std::vector<std::string>& valid) {
    std::string list;
    for (const auto& v : valid) list += (list.empty() ? "" : ", ") + v;
    report::input_error(option + ": unknown " + what + " '" + name + "'. Valid names: " + list + ".", false);
}

}  // namespace

Request default_tasks() {
    Request r;
    r.requested.fill(true);
    for (Task t : {kDipole, kQuadrupole, kTransitionQuadrupole, kMullikenCharges, kLowdinCharges, kMullikenSpins,
                   kLowdinSpins, kTransitionCharges, kMayerIndices, kWibergLowdinIndices, kRadical, kNto, kExciton})
        r.requested[t] = false;
    close(r);
    return r;
}

Request parse(Options& options) {
    if (!options["SI_REKS_ANALYSIS"].has_changed()) return default_tasks();
    Data& list = options["SI_REKS_ANALYSIS"];

    Request r;
    r.requested[kTransitionDipole] = true;
    r.requested[kNoOccupations] = true;

    static const std::regex mpole("^MULTIPOLES?\\s*\\(\\s*(\\d+)\\s*\\)$");
    for (size_t i = 0; i < list.size(); ++i) {
        const std::string name = entry_name(list, i);
        if (name == "ALL") {
            r.requested.fill(true);
            continue;
        }
        std::smatch m;
        if (std::regex_match(name, m, mpole)) {
            const int n = std::stoi(m[1].str());
            if (n < 1)
                report::input_error("SI_REKS_ANALYSIS: " + name + "; the multipole order is >= 1.",
                                    false);
            r.requested[kDipole] = r.requested[kTransitionDipole] = true;
            if (n >= 2) r.requested[kQuadrupole] = r.requested[kTransitionQuadrupole] = true;
            if (n >= 3) r.multipole_order = std::max(r.multipole_order, n);
            continue;
        }
        const auto& table = task_names();
        const auto it = std::find_if(table.begin(), table.end(),
                                     [&](const TaskName& t) { return name == t.name; });
        if (it == table.end()) unknown_name("SI_REKS_ANALYSIS", "task", name, valid_names());
        r.requested[it->task] = true;
    }
    close(r);
    return r;
}

const std::array<MoldenName, kMoldenKindCount>& molden_names() {
    static const std::array<MoldenName, kMoldenKindCount> table = {{
        {kMoldenNo, "NO", "no", "natural orbitals of the stored states, <stem>.no.<state>_cassette<e>.molden",
         "Natural orbitals", "SI_REKS_ANALYSIS NO_OCCUPATIONS and SI_REKS_STORE_STATES > 0"},
        {kMoldenNto, "NTO", "nto",
         "natural transition orbitals of the stored state pairs, <stem>.nto.<I>-<J>_cassette<e>.molden",
         "NTO pairs", "SI_REKS_ANALYSIS NTO and SI_REKS_STORE_STATES >= 2"},
        {kMoldenNdo, "NDO", "ndo",
         "natural difference orbitals of the stored state pairs, <stem>.ndo.<I>-<J>_cassette<e>.molden",
         "NDO pairs", "SI_REKS_ANALYSIS EXCITON and SI_REKS_STORE_STATES >= 2"},
        {kMoldenDyson, "DYSON", "dyson", "Dyson orbitals of the EKT states, <stem>.dyson.<state>.molden",
         "Dyson orbitals", "REKS_EKT"},
    }};
    return table;
}

MoldenRequest parse_molden_for(Options& options) {
    MoldenRequest r{};
    if (!options["REKS_MOLDEN_FOR"].has_changed()) {
        r[kMoldenNo] = true;
        return r;
    }
    Data& list = options["REKS_MOLDEN_FOR"];
    const auto& table = molden_names();
    for (size_t i = 0; i < list.size(); ++i) {
        const std::string name = entry_name(list, i);
        if (name == "ALL") {
            r.fill(true);
            continue;
        }
        const auto it = std::find_if(table.begin(), table.end(),
                                     [&](const MoldenName& m) { return name == m.name; });
        if (it == table.end()) {
            std::vector<std::string> valid;
            for (const auto& m : table) valid.emplace_back(m.name);
            valid.emplace_back("ALL");
            unknown_name("REKS_MOLDEN_FOR", "name", name, valid);
        }
        r[it->kind] = true;
    }
    return r;
}

}  // namespace analysis
}  // namespace reks
}  // namespace psi
