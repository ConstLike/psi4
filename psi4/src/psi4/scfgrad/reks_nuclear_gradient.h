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

/// Analytic SA-REKS nuclear gradient (Filatov regime 1, solve-free):
///   grad E^SA = tr(P_SA h^l) - tr(W_SA S^l)
///             + Sum_L C^SA_L (J^l - g_HF K^l + V_xc^l)(D_L) + grad E_nuc,
/// with P_SA = Sum_L C_L (Da_L + Db_L) and W_SA = 0.5 (X + X^T), X = C F_gen C^T.
/// Builds P_SA and W_SA from the SA cassette tracks, then runs the 1e/Pulay
/// sweeps, the per-microstate 2e sweep (density-driven DirectJKGrad), and the
/// per-microstate XC sweep.
SharedMatrix reks_sa_gradient(std::shared_ptr<scf::REKS> wfn, Options& options);

/// Analytic SI-SA-REKS state gradients: one nuclear assembly per ordered
/// deck target (channels A-G over the CP-REKS response data); returns the
/// followed target's gradient and publishes every ordered one as
/// "SSR ROOT m GRADIENT CASSETTE e" plus its relaxed density as
/// "SSR ROOT m RELAXED DENSITY CASSETTE e" (AO basis, symmetric).
SharedMatrix reks_si_gradient(std::shared_ptr<scf::REKS> wfn, Options& options);

}  // namespace scfgrad
}  // namespace psi
