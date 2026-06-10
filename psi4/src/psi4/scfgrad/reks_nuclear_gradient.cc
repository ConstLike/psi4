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

#include "reks_nuclear_gradient.h"
#include "jk_grad.h"

#include <array>
#include <cmath>
#include <map>
#include <string>
#include <vector>

#include "psi4/libmints/matrix.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libmints/mintshelper.h"
#include "psi4/libmints/extern.h"
#include "psi4/libfock/v.h"
#include "psi4/libfunctional/superfunctional.h"
#include "psi4/liboptions/liboptions.h"
#include "psi4/libpsi4util/process.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/psi4-dec.h"

#include "psi4/libscf_solver/reks.h"

namespace psi {
namespace scfgrad {

namespace {
/// One SA cassette track for the gradient sweeps: global microstate index,
/// ensemble weight C_L, and the spin-resolved AO densities.
struct MicroTrack {
    int          L;
    double       weight;
    SharedMatrix Da;
    SharedMatrix Db;
};
}  // namespace

SharedMatrix reks_sa_gradient(std::shared_ptr<scf::REKS> wfn, Options& options) {
    auto molecule = wfn->molecule();
    auto basisset = wfn->basisset();
    auto functional = wfn->functional();
    const int natom = molecule->natom();

    // The IPR penalty enters E_SA through F_gen but has no nuclear derivative here.
    if (wfn->lambda_ipr() != 0.0)
        throw PSIEXCEPTION(
            "reks_sa_gradient: REKS_DELOC_IPR_PENALTY != 0 contributes to the energy "
            "but not to the analytic gradient; use dertype=0.");

    // Track read: SA work list and per-microstate densities off the cassette;
    // P_SA = Sum_L C_L (Da_L + Db_L).
    const auto& cassette = wfn->sa_cassette();
    std::vector<MicroTrack> micro;
    SharedMatrix P_SA;
    for (int L : cassette.microstates()) {
        const double C_L = wfn->microstate_weight(L);
        if (std::abs(C_L) < 1e-14) continue;

        SharedMatrix Da_L = wfn->microstate_density(L, /*alpha=*/true);
        SharedMatrix Db_L = wfn->microstate_density(L, /*alpha=*/false);

        if (!P_SA) {
            P_SA = Da_L->clone();
            P_SA->set_name("REKS P_SA");
            P_SA->zero();
        }
        P_SA->axpy(C_L, Da_L);
        P_SA->axpy(C_L, Db_L);

        micro.push_back({L, C_L, Da_L, Db_L});
    }
    if (!P_SA) throw PSIEXCEPTION("reks_sa_gradient: empty SA microstate set");

    // W_SA: energy-weighted (Pulay) density from the asymmetric generalized Fock.
    //   X = C F_gen C^T (AO, asymmetric);  W_SA = 0.5 (X + X^T).
    // F_gen occupation is row-indexed (Filatov); the asymmetry must survive into
    // the AO transform before the explicit symmetrization.
    SharedMatrix W_SA;
    {
        SharedMatrix F_gen = wfn->build_generalized_fock();
        SharedMatrix C = wfn->sa_orbitals();
        W_SA = linalg::triplet(C, F_gen, C, false, false, true);
        SharedMatrix Wt = W_SA->transpose();
        W_SA->add(Wt);
        W_SA->scale(0.5);
        W_SA->set_name("REKS W_SA");
    }

    // Sanity: tr(P_SA S) must equal the electron count (P_SA is the Eq.6 density).
    {
        const double tr = P_SA->vector_dot(wfn->S());
        const double expected = static_cast<double>(wfn->nalpha() + wfn->nbeta());
        if (std::abs(tr - expected) > 1.0e-6)
            throw PSIEXCEPTION("reks_sa_gradient: tr(P_SA S) = " + std::to_string(tr) +
                               " != N_e = " + std::to_string(expected));
    }

    outfile->Printf("\n");
    outfile->Printf("         ------------------------------------------------------------\n");
    outfile->Printf("                              SA-REKS ANALYTIC GRAD                  \n");
    outfile->Printf("         ------------------------------------------------------------\n\n");

    std::vector<std::string> gradient_terms = {
        "Nuclear",  "Core", "External Potential", "Overlap", "Coulomb",
        "Exchange", "Exchange,LR", "XC", "-D Gradient", "Total"};
    std::map<std::string, SharedMatrix> gradients;

    // Nuclear repulsion under the PERTURB_H dipole field (zero field = plain NRE).
    gradients["Nuclear"] = SharedMatrix(
        molecule->nuclear_repulsion_energy_deriv1(wfn->get_dipole_field_strength()).clone());
    gradients["Nuclear"]->set_name("Nuclear Gradient");

    auto mints = std::make_shared<MintsHelper>(basisset, options);

    // Term A: one-electron Hellmann-Feynman, all 1e in P_SA.
    gradients["Core"] = mints->core_hamiltonian_grad(P_SA);

    // External point-charge potential: nuclear and electronic contributions
    // (computePotentialGradients carries both).
    if (wfn->external_pot()) {
        gradients["External Potential"] =
            wfn->external_pot()->computePotentialGradients(basisset, P_SA);
    }

    // Empirical dispersion: the driver stages the -D gradient on the wavefunction.
    if (wfn->has_array_variable("-D Gradient")) {
        gradients["-D Gradient"] = wfn->array_variable("-D Gradient");
        gradients["-D Gradient"]->set_name("-D Gradient");
    }

    // Term B: Pulay / overlap-derivative.
    gradients["Overlap"] = mints->overlap_grad(W_SA);
    gradients["Overlap"]->scale(-1.0);

    // Term C, J/K channel: per-microstate two-electron sweep with a
    // density-driven DirectJKGrad.
    {
        const bool   is_hybrid = functional->is_x_hybrid();
        const bool   is_lrc    = functional->is_x_lrc();
        const double g_hf      = functional->x_alpha();
        const double g_hf_lr   = functional->x_beta();
        auto J_total  = std::make_shared<Matrix>("Coulomb Gradient", natom, 3);
        auto K_total  = std::make_shared<Matrix>("Exchange Gradient", natom, 3);
        auto wK_total = std::make_shared<Matrix>("Exchange,LR Gradient", natom, 3);

        // DirectJKGrad guards on non-null Ca_/Cb_ but contracts only Da_/Db_/Dt_;
        // any non-null orbital block satisfies the guard.
        SharedMatrix Ca_dummy = wfn->Ca_subset("AO", "OCC");
        const size_t jk_memory =
            static_cast<size_t>(options.get_double("SCF_MEM_SAFETY_FACTOR") *
                                Process::environment.get_memory() / 8L);

        for (const auto& m : micro) {
            auto jk = std::make_shared<DirectJKGrad>(1, basisset);
            jk->set_memory(jk_memory);
            jk->set_Ca(Ca_dummy);
            jk->set_Cb(Ca_dummy);
            jk->set_Da(m.Da);
            jk->set_Db(m.Db);
            auto Dt = m.Da->clone();
            Dt->add(m.Db);
            jk->set_Dt(Dt);
            jk->set_do_J(true);
            jk->set_do_K(is_hybrid);
            jk->set_do_wK(is_lrc);
            if (is_lrc) jk->set_omega(functional->x_omega());
            jk->compute_gradient();

            auto& g = jk->gradients();
            J_total->axpy(m.weight, g.at("Coulomb"));
            if (is_hybrid) K_total->axpy(m.weight, g.at("Exchange"));
            if (is_lrc) wK_total->axpy(m.weight, g.at("Exchange,LR"));
        }

        gradients["Coulomb"] = J_total;
        if (is_hybrid) {
            gradients["Exchange"] = K_total;
            gradients["Exchange"]->scale(-g_hf);
        }
        if (is_lrc) {
            gradients["Exchange,LR"] = wK_total;
            gradients["Exchange,LR"]->scale(-g_hf_lr);
        }
    }

    // Term C, XC channel. XC is non-linear in the density, so the SA XC energy
    // Sum_L C_L E_xc[D_L^a, D_L^b] cannot be folded into one density: sweep the
    // per-microstate XC nuclear gradient on a fresh polarized potential at the
    // current geometry (the SCF potential's grid was released in finalize).
    //
    // compute_gradient carries the basis-function-derivative terms only; the grid
    // response (quadrature points riding on their parent atoms + Becke partition
    // weight derivatives) is restored by compute_gradient_grid_response. The
    // response is negligible for smooth physical densities but reaches ~1e-4 for
    // the structured antibonding-occupied microstates the REKS ensemble uniquely
    // evaluates with a GGA.
    if (functional->needs_xc()) {
        auto pol = wfn->polarized_functional();
        if (!pol) throw PSIEXCEPTION("reks_sa_gradient: polarized functional not built");

        auto uv = std::make_shared<psi::UV>(pol, basisset, options);
        uv->initialize();

        auto xc = std::make_shared<Matrix>("REKS XC Gradient", natom, 3);
        for (const auto& m : micro) {
            uv->set_D({m.Da, m.Db});
            SharedMatrix g_L = uv->compute_gradient();
            g_L->add(uv->compute_gradient_grid_response());
            xc->axpy(m.weight, g_L);
        }
        uv->finalize();
        gradients["XC"] = xc;
    }

    // Total.
    SharedMatrix total = SharedMatrix(gradients["Nuclear"]->clone());
    total->zero();
    for (const std::string& t : gradient_terms)
        if (gradients.count(t)) total->add(gradients[t]);
    total->symmetrize_gradient(molecule);
    total->set_name("Total Gradient");
    gradients["Total"] = total;

    if (options.get_int("PRINT") > 1) {
        for (const std::string& t : gradient_terms)
            if (gradients.count(t)) gradients[t]->print_atom_vector();
    } else {
        total->print_atom_vector();
    }

    return total;
}

}  // namespace scfgrad
}  // namespace psi
