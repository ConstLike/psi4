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

#ifndef REKS_ANALYSIS_H
#define REKS_ANALYSIS_H

#include <array>
#include <string>
#include <vector>

namespace psi {
class Options;
namespace reks {
namespace analysis {

/// SI state-property blocks selected by SI_REKS_ANALYSIS. MULTIPOLE(n) is not a
/// block of its own: it requests the dipole and quadrupole blocks of states and
/// transitions and the moments of order 3..n (Request::multipole_order).
enum Task : int {
    kDipole = 0,             ///< permanent and difference dipoles
    kQuadrupole,             ///< quadrupoles, raw and traceless
    kTransitionDipole,       ///< transition dipoles, length-form oscillator strengths
    kTransitionQuadrupole,   ///< transition quadrupoles
    kETdmVel,                ///< velocity transition moments, velocity-form f
    kMTdm,                   ///< magnetic transition moments, rotatory strengths
    kMullikenCharges,        ///< Mulliken charges of the states
    kLowdinCharges,          ///< Lowdin charges of the states
    kMullikenSpins,          ///< Mulliken spin populations of 2S > 0 states
    kLowdinSpins,            ///< Lowdin spin populations of 2S > 0 states
    kTransitionCharges,      ///< Mulliken and Lowdin transition charges
    kMayerIndices,           ///< Mayer bond indices
    kWibergLowdinIndices,    ///< Wiberg-Lowdin bond indices
    kNoOccupations,          ///< natural occupations and orbitals
    kDensities,              ///< state and adiabatic active 1-RDMs
    kRadical,                ///< radical indices, unpaired atomic populations
    kNto,                    ///< natural transition orbitals
    kExciton,                ///< exciton descriptors, NDOs, CT fragment descriptors
    kFragmentCouplings,      ///< FCD / FED diabatic couplings
    kTaskCount
};

/// One SI_REKS_ANALYSIS name and the data it covers.
struct TaskName {
    Task task;
    const char* name;
    const char* covers;
};

/// The name table in Task order: the single source of the accepted names.
const std::array<TaskName, kTaskCount>& task_names();

/// "MULTIPOLE(<order>)", or "MULTIPOLE(n)" for order <= 0.
std::string multipole_name(int order);

/// Every name SI_REKS_ANALYSIS accepts: the task names, "MULTIPOLE(n)" and "ALL".
std::vector<std::string> valid_names();

/// Resolved SI_REKS_ANALYSIS. requested = printed and stored; computed = requested or
/// feeding a requested block (RADICAL -> NO_OCCUPATIONS; FRAGMENT_COUPLINGS -> state and
/// transition charges; NTO -> EXCITON, the Omega column of the NTO table; M_TDM ->
/// TRANSITION_DIPOLE, R_len = mu . m; E_TDM_VEL <-> M_TDM, one table).
struct Request {
    std::array<bool, kTaskCount> requested{};
    std::array<bool, kTaskCount> computed{};
    /// Highest multipole order of MULTIPOLE(n) above 2 (arrays of l = 3..order); 0 = none.
    int multipole_order = 0;

    bool wants(Task t) const { return requested[t]; }
    bool needs(Task t) const { return computed[t]; }

    /// Dipole / quadrupole / higher active multipole blocks.
    bool needs_moments() const;
    /// Active blocks of nabla and r x nabla.
    bool needs_velocity() const;
    /// Atomic population operators and core populations.
    bool needs_populations() const;
    /// Metric views of the state densities (bond indices).
    bool needs_bonds() const;
    /// Any block at all.
    bool any() const;
};

/// Request of an absent SI_REKS_ANALYSIS: every block except DIPOLE, QUADRUPOLE, TRANSITION_QUADRUPOLE,
/// MULLIKEN_CHARGES, LOWDIN_CHARGES, MULLIKEN_SPINS, LOWDIN_SPINS, TRANSITION_CHARGES, MAYER_INDICES,
/// WIBERG_LOWDIN_INDICES, RADICAL, NTO, EXCITON and moments above order 2.
Request default_tasks();

/// SI_REKS_ANALYSIS of options: absent -> default_tasks(); [] -> {TRANSITION_DIPOLE,
/// NO_OCCUPATIONS}; a list -> that standard set plus the listed names (case-insensitive,
/// ALL = every block, MULTIPOLE(n) with n >= 1). An unknown name is an input error.
Request parse(Options& options);

/// Molden file families of REKS_MOLDEN_FOR (the SA-REKS file is written by MOLDEN_WRITE alone).
enum MoldenKind : int { kMoldenNo = 0, kMoldenNto, kMoldenNdo, kMoldenDyson, kMoldenKindCount };

/// One REKS_MOLDEN_FOR name, the file kind token of its file names, what the files hold
/// (log line, summary label) and the options its data need.
struct MoldenName {
    MoldenKind kind;
    const char* name;
    const char* file;
    const char* covers;
    const char* label;
    const char* needs;
};

/// The name table in MoldenKind order.
const std::array<MoldenName, kMoldenKindCount>& molden_names();

using MoldenRequest = std::array<bool, kMoldenKindCount>;

/// REKS_MOLDEN_FOR of options: absent -> {NO}; a list -> exactly the listed families
/// (case-insensitive, ALL = every family, [] = none). An unknown name is an input error.
MoldenRequest parse_molden_for(Options& options);

}  // namespace analysis
}  // namespace reks
}  // namespace psi

#endif  // REKS_ANALYSIS_H
