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

#pragma once

#include "reks_cpreks.h"

namespace psi {
namespace reks {
namespace response {

/// One target's response densities: the effective
/// per-microstate weights C~_L (value channel + y/y1 folds) and the relaxed
/// MO difference density P^r (occupation + orbital-response + transition-RDM
/// parts, symmetrized).
struct TargetDensities {
    std::vector<double> C_eff;   ///< global-L effective weights
    SharedMatrix P_relax;        ///< nmo x nmo MO relaxed density
    SharedMatrix W_ew;           ///< nmo x nmo MO energy-weighted (Pulay) density
    SharedMatrix W_part_value;   ///< sym(M_value)
    SharedMatrix W_part_bz;      ///< sym(B_Z + [Zt, B0]) = sym(M^{Zg})/2
    SharedMatrix W_part_y;       ///< W_ew - W_part_value - W_part_bz
};

/// One SI pair's residual-NAC response densities: the FON-response
/// weights C_eff (from the FON adjoint zeta_n), the MO density P_zM = C_eff
/// occupation + the z_M orbital-rotation term, and the energy-weighted (Pulay)
/// density W_resid. Response-only (no value/carrier channel); W_resid is the
/// residual analog of the state W_ew, built from the same Lagrangian-Fock
/// machinery driven by (z_M, zeta_n).
struct ResidualDensities {
    std::vector<double> C_eff;   ///< global-L FON-response weights (from zeta_n)
    SharedMatrix P_zM;           ///< nmo x nmo MO residual density
    SharedMatrix W_resid;        ///< nmo x nmo MO energy-weighted (Pulay) density
};

/// Residual analog of build_target_densities, driven by the pair multiplier
/// z_M and back-substituted FON adjoint zeta_n (cpreks::PairResidual).
/// W_resid = sym(B(z_M) + [z_M,B0]) + sym(occupation Fock rows of C_eff).
/// BZ must equal aeff.lagrangian_fock_B(z_M); caller-supplied so that one
/// lagrangian_fock_B_block serves every target and pair.
ResidualDensities build_residual_densities(
    const cpreks::RotationSpace& rot,
    const cpreks::FonSystem& fsys,
    const cpreks::AEffEngine& aeff,
    const SharedMatrix& BZ,
    const studio::Cassette& sa_cassette,
    const studio::Reel& reel,
    const SharedMatrix& H_core,
    const scf::FockExchangePolicy& pol,
    int Ncore,
    const std::vector<int>& active_mo_indices,
    const std::vector<double>& z_M,
    const std::vector<double>& zeta_n);

/// Build C~_L and P^r of one solved target.
/// C~_L = element_weights + sum_v y_v dC^SA_L/dn_v + sum_r y1_r dC^{Kp(r)}_L/dn_r.
/// P^r  = diag occupation part (C~-weighted microstate occupations)
///      + orbital part Z_pq-folded occupation differences
///      + active transition-RDM blocks 2 c_K c_K' gamma^(KK') (damped pairs
///        scaled by the same D the energy applied).
/// BZ must equal aeff.lagrangian_fock_B(sol.Z); caller-supplied so that one
/// lagrangian_fock_B_block serves every target.
TargetDensities build_target_densities(
    const studio::grad::GradDeck& deck,
    int target_idx,
    const cpreks::RotationSpace& rot,
    const cpreks::FonSystem& fsys,
    const cpreks::AEffEngine& aeff,
    const cpreks::TargetSolution& sol,
    const SharedMatrix& BZ,
    const studio::Cassette& si_cassette,
    const studio::Cassette& sa_cassette,
    const studio::Cassette& union_si_cassette,
    const studio::Reel& reel,
    const SharedMatrix& H_core,
    const scf::FockExchangePolicy& pol,
    int Ncore,
    const std::vector<int>& active_mo_indices,
    const ActiveEriTiles& active_eri,
    double hf_exchange_fraction);
}  // namespace response
}  // namespace reks
}  // namespace psi
