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

#include "reks_env_response.h"
#include "reks_stage.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <string>

namespace psi {
namespace reks {

SharedMatrix EnvFrame::active_density(const std::vector<double>& A) const {
    const int nso = C_occ->rowspi()[0];
    const int n_p = C_occ->colspi()[0];
    auto X = std::make_shared<Matrix>("X", nso, nso);
    if (n_active == 0) return X;
    // C_act A, then (C_act A) C_act^T.
    std::vector<double> CA(static_cast<size_t>(nso) * n_active);
    const double* C_act = C_occ->pointer(0)[0] + Ncore;
    C_DGEMM('N', 'N', nso, n_active, n_active, 1.0, const_cast<double*>(C_act), n_p, const_cast<double*>(A.data()),
            n_active, 0.0, CA.data(), n_active);
    C_DGEMM('N', 'T', nso, nso, n_active, 1.0, CA.data(), n_active, const_cast<double*>(C_act), n_p, 0.0,
            X->pointer(0)[0], nso);
    return X;
}

EnvRows env_response(const EnvFrame& frame, int n, const std::function<SharedMatrix(int)>& density, int col0,
                     int ncol) {
    EnvRows out;
    out.rows.resize(static_cast<size_t>(n));
    out.fon.resize(static_cast<size_t>(n));
    if (n == 0) return out;

    const int nso = frame.C->rowspi()[0];
    const int nmo = frame.C->colspi()[0];
    const int n_p = frame.Ncore + frame.n_active;

    // Densities per kernel call: X and dV of each, within the memory free now.
    const int per_call = static_cast<int>(
        std::clamp(static_cast<double>(free_doubles()) / (2.0 * nso * nso), 1.0, static_cast<double>(n)));

    auto half = std::make_shared<Matrix>("dV C_occ", nso, n_p);
    for (int c0 = 0; c0 < n; c0 += per_call) {
        const int nc = std::min(per_call, n - c0);
        std::vector<SharedMatrix> X(static_cast<size_t>(nc));
        for (int c = 0; c < nc; ++c) X[c] = density(c0 + c);

        // dV_c = sum_t (dV_t/dD) X_c.
        std::vector<SharedMatrix> dV;
        for (const auto& term : frame.terms) {
            if (!term.kernel)
                throw PSIEXCEPTION("REKS env_response: the environment term " + term.name +
                                   " has no response kernel.");
            std::vector<SharedMatrix> dV_t = term.kernel(frame.D, X);
            if (static_cast<int>(dV_t.size()) != nc)
                throw PSIEXCEPTION("REKS env_response: the kernel of the environment term " + term.name +
                                   " returned " + std::to_string(dV_t.size()) + " matrices for " +
                                   std::to_string(nc) + " densities.");
            if (dV.empty()) {
                dV = std::move(dV_t);
            } else {
                for (int c = 0; c < nc; ++c) dV[c]->add(dV_t[c]);
            }
        }
        X.clear();

        for (int c = 0; c < nc; ++c) {
            // half = dV C_occ (dV symmetric); T[u][w] = (C_occ^T dV C)[u][col0 + w].
            C_DGEMM('N', 'N', nso, n_p, nso, 1.0, dV[c]->pointer(0)[0], nso, frame.C_occ->pointer(0)[0], n_p, 0.0,
                    half->pointer(0)[0], n_p);
            dV[c].reset();
            auto rows = std::make_shared<Matrix>("env rows", n_p, ncol);
            C_DGEMM('T', 'N', n_p, ncol, nso, 1.0, half->pointer(0)[0], n_p, frame.C->pointer(0)[0] + col0, nmo, 0.0,
                    rows->pointer(0)[0], ncol);

            // FON channel: sum_i (df_i/dn_v) c_i^T dV c_i.
            std::vector<double> diag(static_cast<size_t>(frame.n_active));
            for (int i = 0; i < frame.n_active; ++i)
                diag[i] = C_DDOT(nso, frame.C_occ->pointer(0)[0] + frame.Ncore + i, n_p,
                                 half->pointer(0)[0] + frame.Ncore + i, n_p);
            std::vector<double> fon(static_cast<size_t>(frame.n_fon), 0.0);
            for (int v = 0; v < frame.n_fon; ++v)
                fon[v] = C_DDOT(frame.n_active, const_cast<double*>(frame.df.data()) + static_cast<size_t>(v) * frame.n_active,
                                1, diag.data(), 1);

            for (int u = 0; u < n_p; ++u) C_DSCAL(ncol, frame.f_occ[u], rows->pointer(0)[u], 1);
            out.rows[c0 + c] = rows;
            out.fon[c0 + c] = std::move(fon);
        }
    }
    return out;
}

}  // namespace reks
}  // namespace psi
