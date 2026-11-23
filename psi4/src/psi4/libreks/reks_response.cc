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

#include "reks_response.h"
#include "psi4/psi4-dec.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"

#include <cmath>
#include <string>
#include <vector>

namespace psi {
namespace reks {
namespace response {

std::vector<double> sa_active_occupations(const studio::Cassette& sa_cassette,
                                          const studio::Reel& reel,
                                          const std::vector<int>& active_mo_indices,
                                          int Ncore, int nmo) {
    const int n_active = sa_cassette.n_active_orbitals();
    std::vector<double> f_sa(static_cast<size_t>(nmo), 0.0);
    for (int u = 0; u < Ncore; ++u) f_sa[u] = 1.0;
    std::vector<double> C_sa;
    scf::compute_weights(reel, sa_cassette, C_sa);
    const std::vector<double> f = scf::active_occupations(sa_cassette, C_sa);
    for (int i = 0; i < n_active; ++i) f_sa[active_mo_indices[i]] = f[i];
    return f_sa;
}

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
    const std::vector<int>& active_mo_indices) {
    const int nmo = reel.Ca_fock_transform->colspi()[0];
    const int n_active = sa_cassette.n_active_orbitals();
    const int n_micro = si_cassette.n_catalog_microstates();

    TargetDensities out;

    // C_eff[L] = sum_{(p,c)} c W_p[L] over catalog microstates L: target pattern (value
    // channel with relax fold), y[v] dC^SA_L/dn_v, polarizer fold patterns.
    out.C_eff = cpreks::pattern_weights(book, sol.coef, n_micro);

    out.P_relax = std::make_shared<Matrix>("P_relax", nmo, nmo);
    double** P = out.P_relax->pointer(0);

    // (1) Occupation part, diagonal: P[u][u] += 2 sum_L C_eff[L] (core u),
    // P[a_i][a_i] += sum_L C_eff[L] (alpha_i + beta_i)_L. Sums over the full C_eff
    // support, since the y/y1 folds can exceed the cassette's active work list.
    {
        double csum = 0.0;
        for (size_t L = 0; L < out.C_eff.size(); ++L) csum += out.C_eff[L];
        for (int u = 0; u < Ncore; ++u) P[u][u] += 2.0 * csum;
        for (size_t L = 0; L < out.C_eff.size(); ++L) {
            if (out.C_eff[L] == 0.0) continue;
            const auto& m = si_cassette.microstate(static_cast<int>(L));
            for (int i = 0; i < n_active; ++i) {
                const double n_tot = static_cast<double>(m.alpha[i] + m.beta[i]);
                if (n_tot != 0.0)
                    P[active_mo_indices[i]][active_mo_indices[i]] +=
                        out.C_eff[L] * n_tot;
            }
        }
    }

    // (2) Orbital-response part [Zt, 2 f^SA]: 2 Z_pq (f^SA_q - f^SA_p), symmetric,
    // written to both (p,q) and (q,p).
    const std::vector<double> f_sa =
        sa_active_occupations(sa_cassette, reel, active_mo_indices, Ncore, nmo);
    {
        for (int t = 0; t < rot.n(); ++t) {
            const auto& pq = rot.pairs[t];
            const double val =
                2.0 * sol.Z[t] * (f_sa[pq.second] - f_sa[pq.first]);
            P[pq.first][pq.second] += val;
            P[pq.second][pq.first] += val;
        }
    }

    // (3) Transition part: P[r,s] += 0.5 sum_c A_c[r,s] over fock carriers c;
    // A_c holds the coefficient w of h_MO[r,s] at both (r,s) and (s,r).
    {
        const cpreks::CarrierAggregates& kc = sol.carriers;
        const int na = kc.n_active;
        const size_t na2 = static_cast<size_t>(na) * na;
        std::vector<double> S(na2, 0.0);
        for (const auto& car : kc.fock)
            for (size_t k = 0; k < na2; ++k) S[k] += car.A[k];
        for (int r = 0; r < na; ++r)
            for (int s = 0; s < na; ++s)
                P[active_mo_indices[r]][active_mo_indices[s]] += 0.5 * S[static_cast<size_t>(r) * na + s];
    }

    // W_ew = (M + M^T)/2, M = full Lagrangian Fock of the target: value channel
    // (incl. y1 theta rows) + carrier kernel + Z-term B matrix + y_SA fold rows.
    // All parts are crew rows (1/2) M_Delta^T, so W_ew = (M_Delta + M_Delta^T)/4.
    {
        auto M_tot = std::make_shared<Matrix>("M_tot", nmo, nmo);
        cpreks::CrewRows(nmo, Ncore, active_mo_indices).add_to(*sol.M_value, *M_tot);
        if (sol.M_kernel) M_tot->add(sol.M_kernel);
        M_tot->add(BZ);
        M_tot->add(aeff.sa_fold_fock(sol.y));

        // Stationarity check: at the multiplier solution |antisym(M_tot)| over the
        // rotation space = (1/2) solve residual. Taken on the Jacobian-form BZ,
        // before the Pulay correction, which shifts the antisym part by O(|g_SA| |Z|).
        {
            double rn2 = 0.0;
            double** Mp2 = M_tot->pointer(0);
            for (int t = 0; t < rot.n(); ++t) {
                const auto& pq = rot.pairs[t];
                const double a =
                    Mp2[pq.first][pq.second] - Mp2[pq.second][pq.first];
                rn2 += a * a;
            }
            const double resid = std::sqrt(rn2);
            const double thr = 2.5 * sol.solve_resid + 1e-10;
            if (resid > thr) {
                throw PSIEXCEPTION(
                    "REKS response::build_target_densities: |antisym(M_total)| "
                    "= " + std::to_string(resid) + " over the rotation space "
                    "exceeds the solve-residual bound " + std::to_string(thr) +
                    " -- the multiplier solve and the Lagrangian-Fock assembly "
                    "disagree.");
            }
        }

        // Pulay correction: BZ is the Jacobian form (antisym = A Z, wrong symmetric
        // part); adding [Zt, B0] gives the crew (1/2) M^{Zg,T} with the right symmetric part.
        const auto dBZ = aeff.lagrangian_fock_W_delta(sol.Z);
        M_tot->add(dBZ);

        out.W_ew = M_tot;
        out.W_ew->hermitivitize();
        out.W_ew->set_name("W_ew");
    }

    out.P_relax->hermitivitize();
    return out;
}

}  // namespace response
}  // namespace reks
}  // namespace psi
