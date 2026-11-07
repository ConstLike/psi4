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

#include "reks_naturals.h"

#include "reks_math.h"

#include "psi4/libpsi4util/exception.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <cstddef>
#include <string>
#include <vector>

namespace psi {
namespace reks {
namespace naturals {

reks::StateNaturalOrbitals
compute(const std::vector<double>& rho_adiab,
        const studio::Cassette&  si_cassette,
        const reks::SIResult& sir) {
    reks::StateNaturalOrbitals out;
    if (sir.n_states < 1) return out;

    const int n_st = sir.n_prop;   // property states; rho_adiab block-row stride
    const int N    = si_cassette.n_active_orbitals();
    const int N2   = N * N;
    if (n_st < 1 || N2 == 0) return out;

    const size_t need = static_cast<size_t>(n_st) * n_st * N2;
    if (rho_adiab.size() != need) {
        throw PSIEXCEPTION(
            "naturals::compute: rho_adiab must be sized n_prop^2 * n_active^2 (expected " +
            std::to_string(need) + ", got " + std::to_string(rho_adiab.size()) + ")");
    }

    out.n_states = n_st;
    out.n_active = N;
    out.occupations.assign(static_cast<size_t>(n_st) * N,  0.0);
    out.orbitals  .assign(static_cast<size_t>(n_st) * N2, 0.0);
    out.rdm       .assign(static_cast<size_t>(n_st) * N2, 0.0);

    // rho^(k) = rho_adiab[k,k], per the block layout in rdm::adiabatic.
    for (int k = 0; k < n_st; ++k) {
        const double* src = &rho_adiab[(static_cast<size_t>(k) * n_st + k) * N2];
        std::copy(src, src + N2, &out.rdm[static_cast<size_t>(k) * N2]);
    }

    // Natural-orbital eigenproblem rho^(k) v_alpha = n_alpha v_alpha: n_alpha is the
    // natural occupation, v_alpha the natural orbital (active MO basis).
    // lapack_diagonalize returns n_alpha ascending; reversed here for descending occupations.
    std::vector<double> evals;
    std::vector<double> evecs;
    for (int k = 0; k < n_st; ++k) {
        lapack_diagonalize(&out.rdm[static_cast<size_t>(k) * N2], N, evals, evecs);
        canonical_eigenbasis(evals, evecs, N, kDegenerateEigen);
        for (int alpha = 0; alpha < N; ++alpha) {
            const int src = N - 1 - alpha;
            out.occupations[static_cast<size_t>(k) * N + alpha] = evals[src];
            for (int p = 0; p < N; ++p) {
                out.orbitals[static_cast<size_t>(k) * N2 + p * N + alpha]
                    = evecs[p * N + src];
            }
        }
    }

    return out;
}

RadicalIndices radical_indices(const reks::StateNaturalOrbitals& nos, int n_el,
                               const std::vector<double>& gL) {
    RadicalIndices out;
    const int n_st = nos.n_states;
    const int N = nos.n_active;
    if (n_st < 1 || N < 1) return out;
    const int N2 = N * N;
    const int n_atom = static_cast<int>(gL.size() / static_cast<size_t>(N2));
    if (gL.size() != static_cast<size_t>(n_atom) * N2) {
        throw PSIEXCEPTION("naturals::radical_indices: gL must be sized n_atom * n_active^2 (got " +
                           std::to_string(gL.size()) + " for n_active " + std::to_string(N) + ")");
    }

    out.n_states = n_st;
    out.n_atom = n_atom;
    const int lumo = (n_el + 1) / 2;  // first index past the HONO or SOMO
    out.n_y = std::max(0, std::min(2, N - lumo));
    out.indices.assign(static_cast<size_t>(n_st) * kRadColumns, 0.0);

    // U^(k) = V diag(min(n, 2-n)) V^T per state, stacked [k * N^2 + p * N + q].
    std::vector<double> U(static_cast<size_t>(n_st) * N2, 0.0);
    std::vector<double> W(static_cast<size_t>(N2));
    for (int k = 0; k < n_st; ++k) {
        const double* n = &nos.occupations[static_cast<size_t>(k) * N];
        const double* V = &nos.orbitals[static_cast<size_t>(k) * N2];
        double* row = &out.indices[static_cast<size_t>(k) * kRadColumns];
        for (int i = 0; i < out.n_y; ++i) row[kRadY0 + i] = n[lumo + i];
        for (int a = 0; a < N; ++a) {
            const double m = std::min(n[a], 2.0 - n[a]);
            const double d = n[a] * (2.0 - n[a]);
            row[kRadND] += d;
            row[kRadNU] += m;
            row[kRadNUnl] += d * d;
            for (int p = 0; p < N; ++p) W[static_cast<size_t>(p) * N + a] = V[static_cast<size_t>(p) * N + a] * m;
        }
        C_DGEMM('N', 'T', N, N, N, 1.0, W.data(), N, const_cast<double*>(V), N, 0.0,
                &U[static_cast<size_t>(k) * N2], N);
    }

    // u[k][A] = sum_pq U^(k)_pq gL^A_pq.
    out.unpaired.assign(static_cast<size_t>(n_st) * n_atom, 0.0);
    if (n_atom > 0)
        C_DGEMM('N', 'T', n_st, n_atom, N2, 1.0, U.data(), N2, const_cast<double*>(gL.data()), N2,
                0.0, out.unpaired.data(), n_atom);
    return out;
}

}  // namespace naturals
}  // namespace reks
}  // namespace psi
