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

#include "psi4/libmints/typedefs.h"

#include <memory>

namespace psi {

class Options;

namespace scf {
class REKS;
}

namespace scfgrad {

/// Analytic REKS nuclear gradient: one derivative sweep over the
/// wavefunction's sweep targets. With an SI gradient deck these are the
/// ordered SI states (channels A-G over the CP-REKS response data) plus the
/// one column per NAC pair; without a deck the single
/// SA-REKS ensemble target (Filatov regime 1, solve-free):
///   grad E^SA = tr(P_SA h^l) - tr(W_SA S^l)
///             + Sum_L C_L (J^l - g_HF K^l + V_xc^l)(D_L) + grad E_nuc.
/// Returns the followed target's gradient and publishes every SI state as
/// "SSR ROOT <root> (IN CASSETTE <c>) TOTAL GRADIENT" with its relaxed density
/// "SSR ROOT <root> (IN CASSETTE <c>) RELAXED DENSITY", each NAC pair as
/// "SSR ROOT <I> (IN CASSETTE <c>) -> ROOT <J> (IN CASSETTE <c>) NONADIABATIC COUPLING"
/// (couplings are not symmetrized); cassette 0 also without the qualifier, the density excepted.
SharedMatrix reks_gradient(std::shared_ptr<scf::REKS> wfn, Options& options);

}  // namespace scfgrad
}  // namespace psi
