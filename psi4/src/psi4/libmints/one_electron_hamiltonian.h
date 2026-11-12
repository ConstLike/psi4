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

#ifndef _psi_src_lib_libmints_one_electron_hamiltonian_h_
#define _psi_src_lib_libmints_one_electron_hamiltonian_h_

#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "psi4/libmints/typedefs.h"
#include "psi4/pragma.h"

namespace psi {

class MintsHelper;
class ExternalPotential;

/// One additive contribution to the one-electron Hamiltonian together with its nuclear derivative.
/// Every call of kinetic or potential returns a matrix owned by the caller.
struct OneElectronTerm {
    std::string name;
    /// SO-basis matrix added to the kinetic part of H; empty when the term has none.
    std::function<SharedMatrix()> kinetic;
    /// SO-basis matrix added to the potential part of H; empty when the term has none.
    std::function<SharedMatrix()> potential;
    /// Density-independent energy of the term; empty when the term has none.
    std::function<double()> nuclear_energy;
    /// For each target t of the batch: d/dR tr(P_t h) + s_t d(nuclear_energy)/dR under the key "GRADIENT"
    /// (natom x 3), P_t the AO density of the target (one triangle is read), s_t the weight of the
    /// density-independent part: 1 for an energy gradient, 0 for a coupling vector. Further keys are
    /// derivatives of the term with respect to its own sites. One pass over the derivative integrals of the
    /// term for the whole batch. Empty when the term has no analytic nuclear derivative.
    std::function<std::vector<std::map<std::string, SharedMatrix>>(const std::vector<SharedMatrix>& P,
                                                                   const std::vector<double>& s)>
        gradient;
};

/*! \ingroup MINTS
 *  \class OneElectronHamiltonian
 *  The list of terms of the one-electron Hamiltonian: h = sum over terms (kinetic + potential),
 *  E_const = sum over terms nuclear_energy, dE/dR = sum over terms gradient({P}, {1}).
 *  The terms follow the options of the MintsHelper the list is built on.
 */
class PSI_API OneElectronHamiltonian {
   private:
    std::shared_ptr<MintsHelper> mints_;
    std::vector<OneElectronTerm> terms_;

    /// Sum over terms of one matrix part; the first part present carries the name of the sum.
    SharedMatrix sum(std::function<SharedMatrix()> OneElectronTerm::*part) const;

   public:
    /// Builds the list; integrals are computed and files are read when a term is evaluated.
    OneElectronHamiltonian(std::shared_ptr<MintsHelper> mints, std::shared_ptr<ExternalPotential> external_pot);

    const std::vector<OneElectronTerm>& terms() const { return terms_; }
    /// Sum of the kinetic parts, a new matrix.
    SharedMatrix kinetic() const;
    /// Sum of the potential parts, a new matrix.
    SharedMatrix potential() const;
    /// Sum of the density-independent energies.
    double nuclear_energy() const;
    /// Throws naming every term without an analytic nuclear derivative.
    void require_gradient() const;
};

}  // namespace psi

#endif
