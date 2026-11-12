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

#include "psi4/libmints/one_electron_hamiltonian.h"

#include <cmath>
#include <cstdio>

#include "psi4/physconst.h"
#include "psi4/psifiles.h"

#include "psi4/libmints/basisset.h"
#include "psi4/libmints/extern.h"
#include "psi4/libmints/factory.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/mintshelper.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/petitelist.h"
#include "psi4/liboptions/liboptions.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libpsi4util/process.h"
#include "psi4/libqt/qt.h"

namespace psi {

namespace {

// SO-basis matrix of the PERTURB_WITH potential: read from the EMBPOT grid file, read from
// a dx file, or integrated over the SPHERE shell.
SharedMatrix perturbation_potential(const std::shared_ptr<MintsHelper>& mints, const std::string& perturb_with) {
    Options& options = mints->options();
    auto basisset = mints->basisset();
    const int nirrep = mints->factory()->nirrep();
    if (nirrep > 1) throw PSIEXCEPTION("RHF_embed: embedding, dx, and spherical potentials require 'symmetry c1'.");
    int nao = basisset->nao();
    int nbf = basisset->nbf();
    SharedMatrix aotoso = mints->petite_list(false)->aotoso();
    int nso = 0;
    for (int h = 0; h < nirrep; h++) nso += aotoso->coldim(h);

    auto V_eff = std::make_shared<Matrix>(nso, nso);

    if (perturb_with == "EMBPOT") {
        const size_t memory = Process::environment.get_memory();
        FILE* input = fopen("EMBPOT", "r");
        size_t npoints;
        int statusvalue = fscanf(input, "%zu", &npoints);
        if (statusvalue != 1) {
            throw PSIEXCEPTION("HF::form_H error: EOF or wrong number of inputs read from EMBPOT header, return=" +
                               std::to_string(statusvalue) + " (expected 1)");
        }
        if (npoints * 5 * 8 > memory) {
            throw PSIEXCEPTION("HF::form_H error: Size of EMBPOT file exceeds memory allocation, " +
                               std::to_string(npoints * 5 * 8) + " bytes > " + std::to_string(memory) + " bytes");
        }
        outfile->Printf("  npoints = %zu\n", npoints);
        std::vector<double> phi_so(nso, 0);
        double x, y, z, w, v;
        double max = 0;
        for (size_t k = 0; k < npoints; k++) {
            statusvalue = fscanf(input, "%lf %lf %lf %lf %lf", &x, &y, &z, &w, &v);
            if (statusvalue != 5) {
                throw PSIEXCEPTION("HF::form_H error: EOF or wrong number of inputs read from EMBPOT, return=" +
                                   std::to_string(statusvalue) + " (expected 5)");
            }
            if (std::fabs(v) > max) max = std::fabs(v);

            basisset->compute_phi(phi_so.data(), x, y, z);
            // V_eff += w v phi phi^T
            C_DGER(nso, nso, w * v, phi_so.data(), 1, phi_so.data(), 1, V_eff->pointer()[0], nso);
        }
        outfile->Printf("  Max. embpot value = %20.10f\n", max);
        fclose(input);
    } else if (perturb_with == "DX") {
        // u[nao x nso] = sum_h cart_to_ao^T aotoso_h, irrep blocks side by side
        SharedMatrix cart_to_ao = mints->cartao_to_ao_transform();
        Matrix u(nao, nso);
        auto up = u.pointer();
        auto cart_to_aop = cart_to_ao->pointer();

        int offset = 0;
        for (int h = 0; h < nirrep; h++) {
            int nsol = aotoso->coldim(h);
            if (!nsol) continue;
            C_DGEMM('T', 'N', nao, nsol, nbf, 1.0, cart_to_aop[0], nao, aotoso->pointer(h)[0], nsol, 0.0,
                    &(up[0][offset]), nso);
            offset += nsol;
        }

        std::vector<double> phi_ao(nao, 0);
        std::vector<double> phi_so(nso, 0);

        dx_read(V_eff->pointer(), phi_ao.data(), phi_so.data(), nao, nso, u.pointer());
    } else if (perturb_with == "SPHERE") {
        const double radius = options.get_double("RADIUS");        // radius of spherical potential
        const double thickness = options.get_double("THICKNESS");  // thickness of spherical barrier
        const int r_points = options.get_int("R_POINTS");          // number of radial integration points
        const int theta_points = options.get_int("THETA_POINTS");  // number of colatitude integration points
        const int phi_points = options.get_int("PHI_POINTS");      // number of azimuthal integration points
        outfile->Printf("  Hard spherical potential radius         = %3.2f bohr\n", radius);
        outfile->Printf("  Spherical potential thickness           = %3.2f bohr\n", thickness);
        outfile->Printf("  Number of radial integration points     = %d\n", r_points);
        outfile->Printf("  Number of colatitude integration points = %d\n", theta_points);
        outfile->Printf("  Number of azimuthal integration points  = %d\n", phi_points);

        std::vector<double> phi_so(nso, 0);
        double r_step = thickness / r_points;  // bohr
        double theta_step = 2 * pc_pi / theta_points;
        double phi_step = 2 * pc_pi / phi_points;
        double weight = r_step * theta_step * phi_step;
        for (double r = radius; r < radius + thickness; r += r_step) {
            for (double theta = 0.0; theta < pc_pi; theta += theta_step) { /* colatitude */
                for (double phi = 0.0; phi < 2 * pc_pi; phi += phi_step) { /* azimuthal */

                    double x = r * sin(theta) * cos(phi);
                    double y = r * sin(theta) * sin(phi);
                    double z = r * cos(theta);

                    double jacobian = weight * r * r * sin(theta);

                    basisset->compute_phi(phi_so.data(), x, y, z);

                    // V_eff += -1e6 jacobian phi phi^T
                    C_DGER(nso, nso, jacobian * (-1.0e6), phi_so.data(), 1, phi_so.data(), 1, V_eff->pointer()[0],
                           nso);
                }
            }
        }
    }

    // The dipole field strength of these three perturbations is zero.
    outfile->Printf("  Perturbing H by %f %f %f V_eff.\n", 0.0, 0.0, 0.0);
    if (options.get_int("PRINT") > 3) V_eff->print_out();

    return V_eff;
}

}  // namespace

OneElectronHamiltonian::OneElectronHamiltonian(std::shared_ptr<MintsHelper> mints,
                                               std::shared_ptr<ExternalPotential> external_pot)
    : mints_(mints) {
    Options& options = mints->options();
    const bool relativistic = options.get_str("RELATIVISTIC") != "NO";
    const std::string perturb_with = options.get_bool("PERTURB_H") ? options.get_str("PERTURB_WITH") : "";
    const bool grid_potential = perturb_with == "EMBPOT" || perturb_with == "SPHERE" || perturb_with == "DX";

    // Core: T + V of MintsHelper (nuclear attraction, ECP, dipole field, relativistic
    // corrections) + the EMBPOT / SPHERE potential; a DX potential replaces V.
    OneElectronTerm core;
    core.name = "Core";
    core.kinetic = [mints]() -> SharedMatrix { return mints->so_kinetic()->clone(); };
    core.potential = [mints, perturb_with, grid_potential]() -> SharedMatrix {
        if (!grid_potential) return mints->so_potential()->clone();
        SharedMatrix V_eff = perturbation_potential(mints, perturb_with);
        if (perturb_with == "DX") {
            V_eff->set_name(PSIF_SO_V);
            return V_eff;
        }
        SharedMatrix V = mints->so_potential()->clone();
        V->add(V_eff);
        return V;
    };
    // core_hamiltonian_grad differentiates the non-relativistic T + V with the dipole field
    // and EMBPOT only.
    if (!relativistic && perturb_with != "SPHERE" && perturb_with != "DX")
        core.gradient = [mints](const std::vector<SharedMatrix>& P, const std::vector<double>&) {
            std::vector<std::map<std::string, SharedMatrix>> arrays;
            for (const auto& gradient : mints->core_hamiltonian_grad(P)) arrays.push_back({{"GRADIENT", gradient}});
            return arrays;
        };
    terms_.push_back(std::move(core));

    if (external_pot) {
        OneElectronTerm ext;
        ext.name = "External Potential";
        ext.potential = [mints, external_pot]() -> SharedMatrix {
            const bool symmetric = mints->options().get_bool("EXTERNAL_POTENTIAL_SYMMETRY");
            if (symmetric == false && mints->factory()->nirrep() != 1)
                throw PSIEXCEPTION("SCF: External Fields are not consistent with symmetry. Set symmetry c1.");

            auto Vprime = external_pot->computePotentialMatrix(mints->basisset());

            if (symmetric) {
                // Attempt to apply symmetry. No error checking is performed.
                auto Vprimesym = mints->factory()->create_shared_matrix("External Potential");
                Vprimesym->apply_symmetry(Vprime, mints->petite_list()->aotoso());
                Vprime = Vprimesym;
            }
            return Vprime;
        };
        ext.nuclear_energy = [mints, external_pot]() {
            return external_pot->computeNuclearEnergy(mints->basisset()->molecule());
        };
        // Point and diffuse charges; the elements of a user-provided potential matrix are
        // constants and have no nuclear derivative.
        ext.gradient = [mints, external_pot](const std::vector<SharedMatrix>& P, const std::vector<double>& s) {
            return external_pot->computePotentialGradients(mints->basisset(), P, s);
        };
        terms_.push_back(std::move(ext));
    }
}

SharedMatrix OneElectronHamiltonian::sum(std::function<SharedMatrix()> OneElectronTerm::*part) const {
    SharedMatrix total;
    for (const auto& term : terms_) {
        if (!(term.*part)) continue;
        SharedMatrix M = (term.*part)();
        if (total)
            total->add(M);
        else
            total = M;
    }
    if (!total) total = mints_->factory()->create_shared_matrix();
    return total;
}

SharedMatrix OneElectronHamiltonian::kinetic() const { return sum(&OneElectronTerm::kinetic); }

SharedMatrix OneElectronHamiltonian::potential() const { return sum(&OneElectronTerm::potential); }

double OneElectronHamiltonian::nuclear_energy() const {
    double E = 0.0;
    for (const auto& term : terms_)
        if (term.nuclear_energy) E += term.nuclear_energy();
    return E;
}

void OneElectronHamiltonian::require_gradient() const {
    std::string missing;
    for (const auto& term : terms_)
        if (!term.gradient) missing += (missing.empty() ? "" : ", ") + term.name;
    if (!missing.empty())
        throw PSIEXCEPTION("OneElectronHamiltonian: no analytic nuclear gradient for the one-electron term(s): " +
                           missing +
                           " (RELATIVISTIC, or PERTURB_WITH SPHERE or DX). Use finite differences (dertype=0).");
}

}  // namespace psi
