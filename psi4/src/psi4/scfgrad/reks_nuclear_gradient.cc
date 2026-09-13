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
#include <utility>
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
/// L = global microstate index, weight = ensemble weight C_L, Da/Db = the
/// spin-resolved AO densities.
struct MicroTrack {
    int          L;
    double       weight;
    SharedMatrix Da;
    SharedMatrix Db;
};

/// Throw unless D == C C^T to max-norm 1e-10: J (contracted via Dt) and K/wK
/// (contracted via C) must differentiate the same energy.
void check_factorization(const SharedMatrix& D, const SharedMatrix& C, int L, const char* spin) {
    SharedMatrix R;
    if (C->colspi()[0] > 0) {
        R = linalg::doublet(C, C, false, true);
        R->subtract(D);
    } else {
        R = D->clone();
    }
    const double err = R->absmax();
    if (err > 1.0e-10)
        throw PSIEXCEPTION("reks_sa_gradient: microstate " + std::to_string(L) + " " + spin +
                           " density != C_occ C_occ^T (max |dev| = " + std::to_string(err) + ")");
}
}  // namespace

SharedMatrix reks_sa_gradient(std::shared_ptr<scf::REKS> wfn, Options& options) {
    auto molecule = wfn->molecule();
    auto basisset = wfn->basisset();
    auto functional = wfn->functional();
    const int natom = molecule->natom();
    const int dbg = wfn->reks_debug();

    // The IPR penalty enters E_SA through F_gen but has no nuclear derivative here.
    if (wfn->lambda_ipr() != 0.0)
        throw PSIEXCEPTION(
            "reks_sa_gradient: REKS_DELOC_IPR_PENALTY != 0 contributes to the energy "
            "but not to the analytic gradient; use dertype=0.");

    // VV10 nonlocal correlation enters the total energy but has no nuclear
    // derivative here.
    if (functional->needs_vv10())
        throw PSIEXCEPTION(
            "reks_sa_gradient: VV10 contributes to the energy but not to the "
            "analytic gradient; use dertype=0.");

    // P_SA = Sum_L C_L (Da_L + Db_L), summed over cassette microstates with
    // nonzero ensemble weight.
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

    // Sanity: tr(P_SA S) must equal the total electron count N_e.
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
    outfile->Printf("    SA microstates (weighted): %zu   tr(P_SA . S) = %.10f  (N_e = %d)\n",
                    micro.size(), P_SA->vector_dot(wfn->S()),
                    wfn->nalpha() + wfn->nbeta());
    outfile->Printf("    |W_SA| (max) = %.3e\n", W_SA->absmax());
    if (dbg >= 1) {
        outfile->Printf("    per-microstate ensemble weights C_L:\n");
        for (const auto& m : micro)
            outfile->Printf("      microstate %3d : C_L = %15.10f\n", m.L, m.weight);
    }
    if (dbg >= 2) {
        P_SA->print();
        W_SA->print();
    }

    std::vector<std::string> gradient_terms = {
        "Nuclear",  "Core", "External Potential", "Overlap", "Coulomb",
        "Exchange", "Exchange,LR", "XC", "-D Gradient", "Total"};
    std::map<std::string, SharedMatrix> gradients;

    // Nuclear repulsion under the PERTURB_H dipole field (zero field = plain NRE).
    gradients["Nuclear"] = SharedMatrix(
        molecule->nuclear_repulsion_energy_deriv1(wfn->get_dipole_field_strength()).clone());
    gradients["Nuclear"]->set_name("Nuclear Gradient");

    auto mints = wfn->mintshelper();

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

    // Term C, J/K channel: one multi-density two-electron derivative sweep
    // through the SCF_TYPE-matched JKGrad engine; the engine folds the
    // ensemble weights C_L into the contraction tensors.
    {
        const bool   is_hybrid = functional->is_x_hybrid();
        const bool   is_lrc    = functional->is_x_lrc();
        const double g_hf      = functional->x_alpha();
        const double g_hf_lr   = functional->x_beta();

        // Engine whitelist; keep in sync with the REKS gate in driver.py
        // gradient(). build_JKGrad's substring dispatch would mis-route
        // composite SCF_TYPEs (DFDIRJ+*) to DFJKGrad against a non-DF energy.
        const std::string scf_type = options.get_str("SCF_TYPE");
        const bool exact_eri = (scf_type == "PK" || scf_type == "DIRECT" ||
                                scf_type == "OUT_OF_CORE");
        const bool df_eri = (scf_type == "DF" || scf_type == "MEM_DF" ||
                             scf_type == "DISK_DF");
        if (!exact_eri && !df_eri)
            throw PSIEXCEPTION("reks_sa_gradient: no analytic JK-gradient engine for SCF_TYPE " +
                               scf_type + "; use dertype=0.");
        // Staging keys off the global SCF_TYPE; a module-local DF would find the
        // zero placeholder basis and DFJKGrad would contract garbage silently.
        if (df_eri && mints->get_basisset("DF_BASIS_SCF")->nbf() == 0)
            throw PSIEXCEPTION("reks_sa_gradient: DF_BASIS_SCF is staged as the zero basis "
                               "(SCF_TYPE scope mismatch); the fitted gradient is undefined.");

        const size_t jk_memory =
            static_cast<size_t>(options.get_double("SCF_MEM_SAFETY_FACTOR") *
                                Process::environment.get_memory() / 8L);

        const int n_active = cassette.n_active_orbitals();
        reks::ScopedStage _ss_slots(wfn->stage_bucket(), "grad_jk_slots");
        auto jk = JKGrad::build_JKGrad(1, mints);
        jk->set_memory(jk_memory);
        jk->set_do_J(true);
        jk->set_do_K(is_hybrid);
        jk->set_do_wK(is_lrc);
        if (is_lrc) jk->set_omega(functional->x_omega());

        for (const auto& m : micro) {
            // Microstates are determinants over Ca_ columns: the occupied-orbital
            // factorization D = C C^T that K/wK contract is exact by construction.
            SharedMatrix Ca_occ = wfn->microstate_occupied_orbitals(m.L, /*alpha=*/true);
            SharedMatrix Cb_occ;
            {
                const auto& ms = cassette.microstate(m.L);
                bool same_occ = true;
                for (int i = 0; i < n_active; ++i)
                    if (ms.alpha[i] != ms.beta[i]) { same_occ = false; break; }
                // Same object -> pointer-equality restricted stream in JKGrad.
                Cb_occ = same_occ ? Ca_occ
                                  : wfn->microstate_occupied_orbitals(m.L, /*alpha=*/false);
            }

            // JKGrad requires na >= nb per density set; J contracts only Dt and
            // K/wK sum over spins, so the spin swap is exact.
            SharedMatrix Da = m.Da;
            SharedMatrix Db = m.Db;
            if (Cb_occ->colspi()[0] > Ca_occ->colspi()[0]) {
                std::swap(Ca_occ, Cb_occ);
                std::swap(Da, Db);
            }

            check_factorization(Da, Ca_occ, m.L, "alpha");
            check_factorization(Db, Cb_occ, m.L, "beta");

            auto Dt = Da->clone();
            Dt->add(Db);
            jk->add_density(Ca_occ, Cb_occ, Da, Db, Dt, m.weight);
        }

        jk->print_header();
        _ss_slots.release();
        {
            reks::ScopedStage _ss_jkg(wfn->stage_bucket(), "grad_jk_gradient");
            jk->compute_gradient();
        }

        auto& g = jk->gradients();
        gradients["Coulomb"] = g.at("Coulomb");
        if (is_hybrid) {
            gradients["Exchange"] = g.at("Exchange");
            gradients["Exchange"]->scale(-g_hf);
        }
        if (is_lrc) {
            gradients["Exchange,LR"] = g.at("Exchange,LR");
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
        reks::ScopedStage _ss_xcg(wfn->stage_bucket(), "grad_xc_gradient");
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

    SharedMatrix total = SharedMatrix(gradients["Nuclear"]->clone());
    total->zero();
    for (const std::string& t : gradient_terms)
        if (gradients.count(t)) total->add(gradients[t]);
    total->symmetrize_gradient(molecule);
    total->set_name("Total Gradient");
    gradients["Total"] = total;

    outfile->Printf("    %-18s %14s\n", "channel", "max|grad|");
    for (const std::string& t : gradient_terms)
        if (gradients.count(t) && t != "Total")
            outfile->Printf("    %-18s %14.3e\n", t.c_str(),
                            gradients[t]->absmax());

    if (options.get_int("PRINT") > 1 || dbg >= 1) {
        for (const std::string& t : gradient_terms)
            if (gradients.count(t)) gradients[t]->print_atom_vector();
    } else {
        total->print_atom_vector();
    }
    if (wfn->stage_bucket()) wfn->log_post_scf_summary("sa_gradient");

    return total;
}

}  // namespace scfgrad
}  // namespace psi
