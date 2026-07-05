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

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace psi {
namespace reks {
namespace response {

namespace {

// SA-ensemble orbital occupations f^SA over the MO space: core 1, active =
// SA-ensemble occupation / 2, virtual 0.
std::vector<double> sa_active_occupations(const studio::Cassette& sa_cassette,
                                          const studio::FONSnapshot& fons,
                                          const std::vector<int>& active_mo_indices,
                                          int Ncore, int nmo) {
    const int n_active = sa_cassette.n_active_orbitals();
    std::vector<double> f_sa(static_cast<size_t>(nmo), 0.0);
    for (int u = 0; u < Ncore; ++u) f_sa[u] = 1.0;
    std::vector<double> C_sa(
        static_cast<size_t>(sa_cassette.n_total_microstates()), 0.0);
    std::vector<double> C_tmp(
        static_cast<size_t>(sa_cassette.n_catalog_microstates()), 0.0);
    // C_sa[L] = sum_k K_weights[k] C_L(K_indices[k])  (catalog L, per written config)
    //         = extra_weights[x]                       (extra L = n_catalog_microstates+x)
    for (size_t k = 0; k < sa_cassette.K_indices.size(); ++k) {
        sa_cassette.compute_C_L(sa_cassette.K_indices[k], fons, C_tmp);
        for (int L : sa_cassette.config_microstate_writes(sa_cassette.K_indices[k]))
            C_sa[L] += sa_cassette.K_weights[k] * C_tmp[L];
    }
    for (int x = 0; x < sa_cassette.n_extra_microstates(); ++x)
        C_sa[sa_cassette.n_catalog_microstates() + x] =
            sa_cassette.extra_weights[x];
    for (int L : sa_cassette.microstates()) {
        if (C_sa[L] == 0.0) continue;
        const auto& m = sa_cassette.microstate(L);
        for (int i = 0; i < n_active; ++i)
            f_sa[active_mo_indices[i]] +=
                0.5 * C_sa[L] * (m.alpha[i] + m.beta[i]);
    }
    return f_sa;
}

}  // namespace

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
    double hf_exchange_fraction) {
    const auto& fons = reel.fon_state;
    const int nmo = reel.Ca_fock_transform->colspi()[0];
    const int n_active = sa_cassette.n_active_orbitals();
    const int n_micro = si_cassette.n_catalog_microstates();

    TargetDensities out;

    // C_eff[L] = element_weights[L] (value channel)
    //   + sum_v y[v] sum_k K_weights[k] dC^SA_L/dn_v (SA fold, var = fsys.sa[v])
    //   + sum_r y1[r] dC^{Kp(r)}_L/dn_r (relax fold, Kp = fsys.relax_primary[r])
    out.C_eff = cpreks::element_weights(
        deck, target_idx, si_cassette, fons, reel.E_L, reel.F_MO_arows_a_L,
        reel.F_MO_arows_b_L, active_mo_indices, active_eri, reel.lagrangians,
        hf_exchange_fraction);
    {
        std::vector<double> dC(static_cast<size_t>(n_micro), 0.0);
        std::vector<double> d2C(static_cast<size_t>(n_micro), 0.0);
        for (int v = 0; v < fsys.n_sa(); ++v) {
            if (sol.y[v] == 0.0) continue;
            const cpreks::FonVar& var = fsys.sa[v];
            for (size_t k = 0; k < sa_cassette.K_indices.size(); ++k) {
                const int K = sa_cassette.K_indices[k];
                sa_cassette.compute_weight_derivs(var.gen, K, var.g, fons, dC, d2C);
                for (int L : sa_cassette.config_microstate_writes(K))
                    out.C_eff[L] += sol.y[v] * sa_cassette.K_weights[k] * dC[L];
            }
        }
        for (int r = 0; r < fsys.n_relax(); ++r) {
            if (sol.y1[r] == 0.0) continue;
            const cpreks::FonVar& var = fsys.relax[r];
            const int Kp = fsys.relax_primary[r];
            union_si_cassette.compute_weight_derivs(var.gen, Kp, var.g, fons,
                                                    dC, d2C);
            for (int L : union_si_cassette.config_microstate_writes(Kp))
                out.C_eff[L] += sol.y1[r] * dC[L];
        }
    }

    out.P_relax = std::make_shared<Matrix>("P_relax", nmo, nmo);
    double** P = out.P_relax->pointer(0);

    // (1) Occupation part: per-microstate MO densities are diagonal.
    // Full C~ support, NOT the cassette's active work list: the y/y1 folds
    // write on SA/union microstate sets that can exceed this pool's coverage;
    // truncating drops the folds' h^l content.
    // microstate(L) is catalog/extra data, valid for every global L.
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

    // (2) Orbital-response part: [Zt, 2 f^SA], entries
    // 2 Z_pq (f^SA_q - f^SA_p) -- symmetric, written to BOTH slots (the
    // final symmetrization leaves it unchanged).
    {
        const std::vector<double> f_sa =
            sa_active_occupations(sa_cassette, fons, active_mo_indices, Ncore, nmo);
        for (int t = 0; t < rot.n(); ++t) {
            const auto& pq = rot.pairs[t];
            const double val =
                2.0 * sol.Z[t] * (f_sa[pq.second] - f_sa[pq.first]);
            P[pq.first][pq.second] += val;
            P[pq.second][pq.first] += val;
        }
    }

    // (3) Transition part: the carrier coefficient w = fc.weight of h_MO[r,s]
    // enters as w/2 at BOTH (r,s) and (s,r) -- the one-slot write below plus
    // the final symmetrization lands exactly that.
    for (const cpreks::FockCarrier& fc : sol.fock_carriers) {
        P[active_mo_indices[fc.r]][active_mo_indices[fc.s]] += fc.weight;
    }

    // W~: the energy-weighted (Pulay) density = symmetric projection of the
    // target's full Lagrangian Fock (value channel incl. y1 theta rows +
    // carrier kernel + the Z term's B matrix + the y_SA fold rows). All
    // parts are crew rows (1/2) M_Delta^T, so the crew formula
    // W = (M + M^T)/2 equals the absolute (M_Delta + M_Delta^T)/4.
    {
        auto M_tot = std::make_shared<Matrix>("M_tot", nmo, nmo);
        M_tot->add(sol.M_value);
        M_tot->add(sol.M_kernel);
        // B(Z) = theta-directional derivative of the crew rows along Z,
        // already crew-normalized.
        M_tot->add(BZ);
        {
            std::vector<double> W_y(
                static_cast<size_t>(sa_cassette.n_total_microstates()), 0.0);
            std::vector<double> dC(
                static_cast<size_t>(sa_cassette.n_catalog_microstates()), 0.0);
            std::vector<double> d2C(dC.size(), 0.0);
            bool any = false;
            for (int v = 0; v < fsys.n_sa(); ++v) {
                if (sol.y[v] == 0.0) continue;
                const cpreks::FonVar& var = fsys.sa[v];
                for (size_t k = 0; k < sa_cassette.K_indices.size(); ++k) {
                    const int K = sa_cassette.K_indices[k];
                    sa_cassette.compute_weight_derivs(var.gen, K, var.g,
                                                      fons, dC, d2C);
                    for (int L : sa_cassette.config_microstate_writes(K)) {
                        W_y[L] += sol.y[v] * sa_cassette.K_weights[k] * dC[L];
                        any = true;
                    }
                }
            }
            if (any) {
                M_tot->add(cpreks::occupation_fock_rows(
                    sa_cassette, reel, H_core, pol, Ncore, active_mo_indices,
                    W_y));
            }
        }

        // Stationarity assert: at the multiplier solution
        // antisym(M_total) over the rotation space = (1/2) x the CG
        // residual; anything larger is an assembly/convention defect.
        // Runs on the Jacobian-form BZ -- the Pulay correction below
        // shifts the antisym part by O(|g_SA| |Z|) (Jacobian vs transposed
        // contraction of dg/dtheta) and must stay out of this check.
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
            const double thr = 2.5 * sol.cg_resid + 1e-10;
            if (resid > thr) {
                throw std::runtime_error(
                    "REKS response::build_target_densities: |antisym(M_total)| "
                    "= " + std::to_string(resid) + " over the rotation space "
                    "exceeds the CG-residual bound " + std::to_string(thr) +
                    " -- the multiplier solve and the Lagrangian-Fock assembly "
                    "disagree.");
            }
        }

        // Pulay correction: BZ above is the Jacobian form (correct
        // antisym = A Z, wrong symmetric part); adding [Zt, B0] turns it into
        // the crew (1/2) M^{Zg,T}, whose symmetric part the W~ weights need.
        const auto dBZ = aeff.lagrangian_fock_W_delta(sol.Z);
        M_tot->add(dBZ);

        // Pulay weights: crew W = 0.5 (M + M^T) == absolute.
        out.W_ew = std::make_shared<Matrix>("W_ew", nmo, nmo);
        double** Wp = out.W_ew->pointer(0);
        double** Mp2 = M_tot->pointer(0);
        for (int u = 0; u < nmo; ++u)
            for (int v = 0; v < nmo; ++v)
                Wp[u][v] = 0.5 * (Mp2[u][v] + Mp2[v][u]);
        auto sym_of = [&](const SharedMatrix& Min) {
            auto S = std::make_shared<Matrix>("Wpart", nmo, nmo);
            double** Sp2 = S->pointer(0);
            double** Mp3 = Min->pointer(0);
            for (int u = 0; u < nmo; ++u)
                for (int v = 0; v < nmo; ++v)
                    Sp2[u][v] = 0.5 * (Mp3[u][v] + Mp3[v][u]);
            return S;
        };
        out.W_part_value = sym_of(sol.M_value);
        {
            auto BZw = BZ->clone();
            BZw->add(dBZ);
            out.W_part_bz = sym_of(BZw);
        }
        out.W_part_y = std::make_shared<Matrix>("Wy", nmo, nmo);
        out.W_part_y->copy(out.W_ew);
        out.W_part_y->subtract(out.W_part_value);
        out.W_part_y->subtract(out.W_part_bz);
    }

    for (int u = 0; u < nmo; ++u) {
        for (int v = u + 1; v < nmo; ++v) {
            const double s = 0.5 * (P[u][v] + P[v][u]);
            P[u][v] = s;
            P[v][u] = s;
        }
    }
    return out;
}

ResidualDensities build_residual_densities(
    const cpreks::RotationSpace& rot,
    const cpreks::FonSystem& fsys,
    const cpreks::AEffEngine& aeff,
    const studio::Cassette& sa_cassette,
    const studio::Reel& reel,
    const SharedMatrix& H_core,
    const scf::FockExchangePolicy& pol,
    int Ncore,
    const std::vector<int>& active_mo_indices,
    const std::vector<double>& z_M,
    const std::vector<double>& zeta_n) {
    const auto& fons = reel.fon_state;
    const int nmo = reel.Ca_fock_transform->colspi()[0];
    const int n_active = sa_cassette.n_active_orbitals();

    ResidualDensities out;
    out.C_eff.assign(
        static_cast<size_t>(sa_cassette.n_total_microstates()), 0.0);

    // FON-response weights C_eff[L] = sum_v zeta_n[v] dC^SA_L/dn_v, with the
    // fully back-substituted FON adjoint zeta_n = H_nn^{-1} w - H_nn^{-1} Omega z_M
    // (the analog of the state y-fold). Feeds both the occupation density
    // (channel A) and the occupation Fock rows of W_resid (channel B).
    {
        std::vector<double> dC(
            static_cast<size_t>(sa_cassette.n_catalog_microstates()), 0.0);
        std::vector<double> d2C(dC.size(), 0.0);
        for (int v = 0; v < fsys.n_sa(); ++v) {
            if (zeta_n[v] == 0.0) continue;
            const cpreks::FonVar& var = fsys.sa[v];
            for (size_t k = 0; k < sa_cassette.K_indices.size(); ++k) {
                const int K = sa_cassette.K_indices[k];
                sa_cassette.compute_weight_derivs(var.gen, K, var.g, fons, dC, d2C);
                for (int L : sa_cassette.config_microstate_writes(K))
                    out.C_eff[L] += zeta_n[v] * sa_cassette.K_weights[k] * dC[L];
            }
        }
    }

    out.P_zM = std::make_shared<Matrix>("P_zM", nmo, nmo);
    double** P = out.P_zM->pointer(0);

    // (1) FON-response occupation density: C_eff-weighted microstate occupations
    // (the 1e / core-Hamiltonian channel of the FON response, mirroring the
    // state relaxed density's occupation part).
    {
        double csum = 0.0;
        for (double c : out.C_eff) csum += c;
        for (int u = 0; u < Ncore; ++u) P[u][u] += 2.0 * csum;
        for (size_t L = 0; L < out.C_eff.size(); ++L) {
            if (out.C_eff[L] == 0.0) continue;
            const auto& m = sa_cassette.microstate(static_cast<int>(L));
            for (int i = 0; i < n_active; ++i) {
                const double n_tot = static_cast<double>(m.alpha[i] + m.beta[i]);
                if (n_tot != 0.0)
                    P[active_mo_indices[i]][active_mo_indices[i]] +=
                        out.C_eff[L] * n_tot;
            }
        }
    }

    // (2) Orbital-response density from z_M: 2 z_M_pq (f^SA_q - f^SA_p),
    // symmetric, both slots.
    {
        const std::vector<double> f_sa =
            sa_active_occupations(sa_cassette, fons, active_mo_indices, Ncore, nmo);
        for (int t = 0; t < rot.n(); ++t) {
            const auto& pq = rot.pairs[t];
            const double val = 2.0 * z_M[t] * (f_sa[pq.second] - f_sa[pq.first]);
            P[pq.first][pq.second] += val;
            P[pq.second][pq.first] += val;
        }
    }

    // Energy-weighted (Pulay) density W_resid = sym(M_resid), the residual analog
    // of the state W_ew (build_target_densities). Response-only: the orbital
    // multiplier z_M gives the Lagrangian-Fock Jacobian B(z_M) plus its Pulay
    // correction [z_M, B0]; the FON adjoint fold C_eff (from zeta_n) gives the
    // occupation Fock rows. NO value/kernel channel -- the residual is a coupling
    // vector, not an energy gradient.
    {
        auto sym_of = [&](const SharedMatrix& Min) {
            auto S = std::make_shared<Matrix>("Wpart", nmo, nmo);
            double** Sp = S->pointer(0);
            double** Mp = Min->pointer(0);
            for (int u = 0; u < nmo; ++u)
                for (int v = 0; v < nmo; ++v)
                    Sp[u][v] = 0.5 * (Mp[u][v] + Mp[v][u]);
            return S;
        };
        auto M_orb = aeff.lagrangian_fock_B_block({z_M})[0];
        M_orb->add(aeff.lagrangian_fock_W_delta(z_M));
        auto M_fon = cpreks::occupation_fock_rows(sa_cassette, reel, H_core, pol,
                                                  Ncore, active_mo_indices,
                                                  out.C_eff);
        out.W_resid = sym_of(M_orb);
        out.W_resid->add(sym_of(M_fon));
        out.W_resid->set_name("W_resid");
    }
    return out;
}


}  // namespace response
}  // namespace reks
}  // namespace psi
