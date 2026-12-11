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

#ifndef REKS_RESPONSE_H
#define REKS_RESPONSE_H

#include "reks_cpreks.h"

namespace psi {
namespace reks {
namespace response {

/// One target's response densities: effective microstate weights C~_L and the
/// relaxed MO difference density P^r.
struct TargetDensities {
    std::vector<double> C_eff;   ///< C~_L, global microstate index L
    SharedMatrix P_relax;        ///< nmo x nmo, P^r in the MO basis
    SharedMatrix W_ew;           ///< nmo x nmo, energy-weighted (Pulay) density, MO basis
};

/// SA-ensemble orbital occupations f^SA over the MO space: core 1, active =
/// SA-ensemble occupation / 2, virtual 0; the ensemble weights are
/// scf::compute_weights (each config at its run sector's snapshot).
std::vector<double> sa_active_occupations(const studio::Cassette& sa_cassette,
                                          const studio::Reel& reel,
                                          const std::vector<int>& active_mo_indices,
                                          int Ncore, int nmo);

/// Build C~_L and P^r of one solved target.
/// C~_L = sum_{(p, c) in sol.coef} c book.W[p][L]   (cpreks::pattern_weights)
/// P^r  = diag occupation part (C~-weighted microstate occupations)
///      + orbital part Z_pq-folded occupation differences
///      + active transition-RDM blocks 2 c_K c_K' gamma^(KK') (damped pairs
///        scaled by the same D the energy applied).
/// BZ is B(sol.Z) (cpreks::TargetSolution::B, accumulated by the block solve).
TargetDensities build_target_densities(
    const cpreks::RotationSpace& rot,
    const cpreks::FockPatternBook& book,
    const cpreks::AEffEngine& aeff,
    const cpreks::TargetSolution& sol,
    const SharedMatrix& BZ,
    const studio::Cassette& si_cassette,
    const studio::Cassette& sa_cassette,
    const studio::Reel& reel,
    int Ncore,
    const std::vector<int>& active_mo_indices);
}  // namespace response
}  // namespace reks
}  // namespace psi

#endif  // REKS_RESPONSE_H
