/*
 * @BEGIN LICENSE
 *
 * Psi4: an open-source quantum chemistry software package
 *
 * Copyright (c) 2007-2026 The Psi4 Developers.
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

#ifndef _psi_src_lib_libmints_environment_h_
#define _psi_src_lib_libmints_environment_h_

#include <functional>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "psi4/libmints/typedefs.h"

namespace psi {

/// Environment polarized by the density: U[D], V[D] = dU/dD, V'[X] = (dV/dD) X and the nuclear derivative.
/// D is the total (spin-summed) AO density; V and V' are spin-independent symmetric AO matrices.
/// The energy of the term is published as the variable "<name> ENERGY".
struct EnvironmentTerm {
    std::string name;
    /// U[D] with the nuclear contributions and V[D].
    std::function<std::pair<double, SharedMatrix>(SharedMatrix D)> potential;
    /// (dV/dD) X at the density D for each AO density change X of the batch: the second derivative of U,
    /// electronic response only, same environment parameters as potential. Linear in X; a one-sided X
    /// gives the response to its symmetric part.
    std::function<std::vector<SharedMatrix>(SharedMatrix D, const std::vector<SharedMatrix>& X)> kernel;
    /// Response to a vertical density change (fast degrees of freedom only, optical dielectric constant).
    /// Empty when the term has no separate vertical response (kernel applies).
    std::function<SharedMatrix(SharedMatrix X)> vertical_kernel;
    /// For each target t of the batch: s_t dU[D]/dR + d/dR tr((P_t - s_t D) V[D]) under the key "GRADIENT"
    /// (natom x 3), P_t the AO density of the target, s_t its norm: 1 for an energy gradient (P_t = D gives
    /// dU/dR), 0 for a coupling vector. Further keys are quantities of the term on its own sites
    /// (forces, potentials). Every array of a target, "GRADIENT" included, is linear in (P_t, s_t)
    /// at fixed D; the arrays at the density D itself are those of the target (D, 1).
    /// Empty when the term has no analytic nuclear derivative.
    std::function<std::vector<std::map<std::string, SharedMatrix>>(
        SharedMatrix D, const std::vector<SharedMatrix>& P, const std::vector<double>& s)>
        gradient;
    /// Working memory the term holds per density of a kernel batch beyond X and (dV/dD) X, in bytes; a caller
    /// sizes its batches by it.
    size_t bytes_per_density = 0;
};

}  // namespace psi

#endif
