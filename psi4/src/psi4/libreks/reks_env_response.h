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

#pragma once

#include "psi4/libmints/environment.h"
#include "psi4/libmints/typedefs.h"

#include <functional>
#include <vector>

namespace psi {
namespace reks {

/// What the response of the environment terms reads of an SA-REKS solution: the terms, the total AO
/// density D = 2 sum_core c c^T + sum_i f_i c_i c_i^T of the ensemble, its orbitals and occupations.
struct EnvFrame {
    std::vector<EnvironmentTerm> terms;
    SharedMatrix D;      ///< total AO density of the SA ensemble
    SharedMatrix C;      ///< MO coefficients, nso x nmo
    SharedMatrix C_occ;  ///< the occupied window: the core columns of C, then the active ones
    int Ncore = 0;
    int n_active = 0;
    /// Occupations of the window orbitals: 2 for a core orbital, f_i for active i.
    std::vector<double> f_occ;
    /// df_i/dn_v of the FON variables of the FON channel, row-major n_fon x n_active.
    std::vector<double> df;
    int n_fon = 0;

    /// f_occ[u] C_occ[:, u]: the window orbitals scaled by their occupations, nso x n_p; D = C_scaled C_occ^T.
    SharedMatrix C_scaled;
    /// C_act A C_act^T of an active-block matrix A (row-major n_active x n_active).
    SharedMatrix active_density(const std::vector<double>& A) const;
};

/// Response of the environment to a batch of AO density changes.
struct EnvRows {
    /// Per density X: rows[u][w] = f_u (C_occ^T dV C)[u][col0 + w], dV = sum_terms (dV_t/dD) X,
    /// n_p x ncol: the change of the SA Lagrangian-Fock rows.
    std::vector<SharedMatrix> rows;
    /// Per density X: fon[v] = sum_i (df_i/dn_v) (C^T dV C)[i][i] = tr((dD/dn_v) dV), length n_fon.
    std::vector<std::vector<double>> fon;
};

/// The response of the environment terms to the densities X_c = density(c), c in [0, n), in the MO
/// columns [col0, col0 + ncol). Each term's kernel is called once per batch; a batch holds as many
/// densities as fit the free memory (two nso x nso matrices per density, X and dV), at least one.
EnvRows env_response(const EnvFrame& frame, int n, const std::function<SharedMatrix(int)>& density, int col0,
                     int ncol);

}  // namespace reks
}  // namespace psi
