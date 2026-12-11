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

#include <string>

#include "psi4/pybind11.h"

#include "psi4/libmints/basisset.h"
#include "psi4/libmints/sobasis.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/vector.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/dimension.h"
#include "psi4/libmints/oeprop.h"
#include "psi4/libmints/orbitalspace.h"
#include "psi4/libmints/extern.h"
#include "psi4/liboptions/liboptions.h"
#include "psi4/libpsi4util/process.h"

#include "psi4/libfock/jk.h"
#include "psi4/libfock/soscf.h"

#include "psi4/cc/ccwave.h"

#include "psi4/detci/ciwave.h"
#include "psi4/detci/civect.h"

#include "psi4/dmrg/dmrg.h"

#include "psi4/libmints/mintshelper.h"
#include "psi4/libmints/molecule.h"

#include "psi4/libscf_solver/hf.h"
#include "psi4/libscf_solver/rhf.h"
#include "psi4/libscf_solver/uhf.h"
#include "psi4/libscf_solver/rohf.h"
#include "psi4/libscf_solver/cuhf.h"
#include "psi4/libscf_solver/reks.h"
#include "psi4/libreks/reks_analysis.h"
#include "psi4/libreks/reks_report.h"
#include "psi4/libfunctional/superfunctional.h"
#include "psi4/libfock/v.h"

#include "psi4/dfep2/dfep2.h"

#include "psi4/fisapt/fisapt.h"

#include "psi4/libpsio/psio.h"
#include "psi4/libpsio/psio.hpp"

#include "psi4/libdiis/diismanager.h"

#ifdef USING_PCMSolver
#include "psi4/libpsipcm/psipcm.h"
#endif

using namespace psi;
namespace py = pybind11;
using namespace pybind11::literals;

#include <pybind11/functional.h>

namespace psi {
std::vector<std::string> reks_unit_tokens(const py::list& units);
}  // namespace psi

void export_wavefunction(py::module& m) {
    typedef void (Wavefunction::*take_sharedwfn)(SharedWavefunction);
    py::class_<Wavefunction, std::shared_ptr<Wavefunction>>(m, "Wavefunction", "docstring", py::dynamic_attr())
        .def(py::init<std::shared_ptr<Molecule>, std::shared_ptr<BasisSet>, Options&>())
        .def(py::init<std::shared_ptr<Molecule>, std::shared_ptr<BasisSet>>())
        .def(py::init<std::shared_ptr<Molecule>, std::shared_ptr<BasisSet>,
                      std::map<std::string, std::shared_ptr<Matrix>>, std::map<std::string, std::shared_ptr<Vector>>,
                      std::map<std::string, Dimension>, std::map<std::string, int>, std::map<std::string, std::string>,
                      std::map<std::string, bool>, std::map<std::string, double>>())
        .def("reference_wavefunction", &Wavefunction::reference_wavefunction, "Returns the reference wavefunction.")
        .def("set_reference_wavefunction", &Wavefunction::set_reference_wavefunction, "docstring")
        .def("shallow_copy", take_sharedwfn(&Wavefunction::shallow_copy), "Copies the pointers to the internal data.")
        .def("deep_copy", take_sharedwfn(&Wavefunction::deep_copy), "Deep copies the internal data.")
        .def("c1_deep_copy", &Wavefunction::c1_deep_copy,
             "Returns a new wavefunction with internal data converted to :math:`C_1` symmetry, using pre-c1-constructed `basis`",
             "basis"_a)
        .def("same_a_b_orbs", &Wavefunction::same_a_b_orbs, "Returns true if the alpha and beta orbitals are the same.")
        .def("same_a_b_dens", &Wavefunction::same_a_b_dens,
             "Returns true if the alpha and beta densities are the same.")
        .def("nfrzc", &Wavefunction::nfrzc, "Number of frozen core electrons.")
        .def("nalpha", &Wavefunction::nalpha, "Number of Alpha electrons.")
        .def("nbeta", &Wavefunction::nbeta, "Number of Beta electrons.")
        .def("nso", &Wavefunction::nso, "Number of symmetry orbitals.")
        .def("nmo", &Wavefunction::nmo, "Number of molecule orbitals.")
        .def("nirrep", &Wavefunction::nirrep, "Number of irreps in the system.")
        .def("efzc", &Wavefunction::efzc, "Returns the frozen-core energy")
        .def("Ca", &Wavefunction::Ca, "Returns the Alpha Orbitals.")
        .def("Cb", &Wavefunction::Cb, "Returns the Beta Orbitals.")
        .def("Ca_subset", &Wavefunction::Ca_subset, py::return_value_policy::take_ownership, R"pbdoc(
              Returns the requested Alpha orbital subset.

              Parameters
              ----------
              basis : str
                  {'SO', AO'}
                  Should the subset be of symmetry orbitals or atomic orbitals?
              subset : str
                  {'ALL', 'ACTIVE', 'FROZEN', 'OCC', 'VIR', 'FROZEN_OCC', 'ACTIVE_OCC', 'ACTIVE_VIR', 'FROZEN_VIR'}
                  Which subspace of orbitals should be returned?

              Returns
              -------
              Matrix
                  A Pitzer-ordered matrix of the orbitals, (# basis functions, # orbitals in the subset).
                  Pitzer-ordering is with respect to c1 symmetry if basis is AO.
         )pbdoc")
        .def("Cb_subset", &Wavefunction::Cb_subset, py::return_value_policy::take_ownership, R"pbdoc(
              Returns the requested Beta orbital subset.

              Parameters
              ----------
              basis : str
                  {'SO', 'AO'}
                  Should the subset be of symmetry orbitals or atomic orbitals?
              subset : str
                  {'ALL', 'ACTIVE', 'FROZEN', 'OCC', 'VIR', 'FROZEN_OCC', 'ACTIVE_OCC', 'ACTIVE_VIR', 'FROZEN_VIR'}
                  Which subspace of orbitals should be returned?

              Returns
              -------
              Matrix
                  A Pitzer-ordered matrix of the orbitals, (# basis functions, # orbitals in the subset).
                  Pitzer-ordering is with respect to c1 symmetry if basis is AO.
         )pbdoc")
        .def("Fa", &Wavefunction::Fa, "Returns the Alpha Fock Matrix.")
        .def("Fa_subset", &Wavefunction::Fa_subset, "Returns the Alpha Fock Matrix in the requested basis (AO,SO).")
        .def("Fb", &Wavefunction::Fb, "Returns the Beta Fock Matrix.")
        .def("Fb_subset", &Wavefunction::Fb_subset, "Returns the Beta Fock Matrix in the requested basis (AO,SO).")
        .def("Da", &Wavefunction::Da, "Returns the Alpha Density Matrix.")
        .def("Db", &Wavefunction::Db, "Returns the Beta Density Matrix.")
        .def("Da_subset", &Wavefunction::Da_subset, py::return_value_policy::take_ownership,
             "Returns the requested Alpha Density subset.")
        .def("Db_subset", &Wavefunction::Db_subset, py::return_value_policy::take_ownership,
             "Returns the requested Beta Density subset.")
        .def("epsilon_a", &Wavefunction::epsilon_a, "Returns the Alpha Eigenvalues.")
        .def("epsilon_b", &Wavefunction::epsilon_b, "Returns the Beta Eigenvalues.")
        .def("epsilon_a_subset", &Wavefunction::epsilon_a_subset, "basis"_a, "subset"_a, R"pbdoc(
              Returns the requested Alpha orbital energies subset.

              Parameters
              ----------
              basis
                  {'AO', 'SO', 'MO'}
                  MO or SO select for Pitzer-ordering the return vector in the full computational point group symmetry.
                  AO selects for Pitzer-ordering the return vector without point group symmetry.
              subset
                  {'ALL', 'ACTIVE', 'FROZEN', 'OCC', 'VIR', 'FROZEN_OCC', 'ACTIVE_OCC', 'ACTIVE_VIR', 'FROZEN_VIR'}
                  Which subspace of orbital energies should be returned?

              Returns
              -------
              Vector
                  A Pitzer-ordered vector of the orbitals.
         )pbdoc")
        .def("epsilon_b_subset", &Wavefunction::epsilon_b_subset, "basis"_a, "subset"_a, R"pbdoc(
              Returns the requested Beta orbital energies subset.

              Parameters
              ----------
              basis
                  {'AO', 'SO', 'MO'}
                  MO or SO select for Pitzer-ordering the return vector in the full computational point group symmetry.
                  AO selects for Pitzer-ordering the return vector without point group symmetry.
              subset
                  {'ALL', 'ACTIVE', 'FROZEN', 'OCC', 'VIR', 'FROZEN_OCC', 'ACTIVE_OCC', 'ACTIVE_VIR', 'FROZEN_VIR'}
                  Which subspace of orbital energies should be returned?

              Returns
              -------
              Vector
                  A Pitzer-ordered vector of the orbitals.
         )pbdoc")
        .def("lagrangian", &Wavefunction::lagrangian, "Returns the Lagrangian Matrix.")
        .def("set_lagrangian", &Wavefunction::set_lagrangian, "Sets the orbital Lagrangian matrix.")
        .def("basis_projection", &Wavefunction::basis_projection,
             "Projects a orbital matrix from one basis to another.")
        .def("H", &Wavefunction::H, "Returns the 'Core' Matrix (Potential + Kinetic) Integrals.")
        .def("S", &Wavefunction::S, "Returns the One-electron Overlap Matrix.")
        .def("mintshelper", &Wavefunction::mintshelper, "Returns the current MintsHelper object.")
        .def("aotoso", &Wavefunction::aotoso, "Returns the Atomic Orbital to Symmetry Orbital transformer.")
        .def("basisset", &Wavefunction::basisset, "Returns the current orbital basis.")
        .def("sobasisset", &Wavefunction::sobasisset, "Returns the symmetry orbitals basis.")
        .def("get_basisset", &Wavefunction::get_basisset, "Returns the requested auxiliary basis.")
        .def("set_basisset", &Wavefunction::set_basisset, "Sets the requested auxiliary basis.")
        .def("energy", &Wavefunction::energy, "Returns the Wavefunction's energy.")
        .def("options", &Wavefunction::options, "Returns the Wavefunction's options object")
        .def("set_energy", &Wavefunction::set_energy,
             "Sets the Wavefunction's energy. Syncs with Wavefunction's QC variable ``CURRENT ENERGY``.")
        .def("gradient", &Wavefunction::gradient, "Returns the Wavefunction's gradient.")
        .def("set_gradient", &Wavefunction::set_gradient,
             "Sets the Wavefunction's gradient. Syncs with Wavefunction's QC variable ``CURRENT GRADIENT``.")
        .def("hessian", &Wavefunction::hessian, "Returns the Wavefunction's Hessian.")
        .def("set_hessian", &Wavefunction::set_hessian,
             "Sets the Wavefunction's Hessian. Syncs with Wavefunction's QC variable ``CURRENT HESSIAN``.")
        .def("esp_at_nuclei", &Wavefunction::get_esp_at_nuclei, "returns electrostatic potentials at nuclei")
        .def("mo_extents", &Wavefunction::get_mo_extents, "returns the wavefunction's electronic orbital extents.")
        .def("no_occupations", &Wavefunction::get_no_occupations,
             "returns the natural orbital occupations on the wavefunction.")
        .def("atomic_point_charges", &Wavefunction::get_atomic_point_charges, "Returns the set atomic point charges.")
        .def("get_dipole_field_strength", &Wavefunction::get_dipole_field_strength,
             "Returns a vector of length 3, containing the x, y, and z dipole field strengths.")
        .def("set_name", &Wavefunction::set_name, "Sets the level of theory this wavefunction corresponds to.")
        .def("name", &Wavefunction::name, py::return_value_policy::copy,
             "The level of theory this wavefunction corresponds to.")
        .def("set_module", &Wavefunction::set_module, "module"_a,
             "Sets name of the last/highest level of theory module (internal or external) touching the wavefunction.")
        .def("module", &Wavefunction::module, py::return_value_policy::copy,
             "Name of the last/highest level of theory module (internal or external) touching the wavefunction.")
        .def("alpha_orbital_space", &Wavefunction::alpha_orbital_space, "id"_a, "basis"_a, "subset"_a, R"pbdoc(
            Creates OrbitalSpace with information about the requested alpha orbital space.

            Parameters
            ----------
            id
                Unique name for the orbital space.
            basis
                {'SO', 'AO'}
                Should the subspace be of symmetry orbitals or atomic orbitals?
            subset
                {ALL, ACTIVE, FROZEN, OCC, VIR, FROZEN_OCC, ACTIVE_OCC, ACTIVE_VIR, FROZEN_VIR}
                Which subspace of orbitals should be returned?

            Returns
            -------
            OrbitalSpace
                Information on *subset* alpha orbitals.
            )pbdoc")
        .def("beta_orbital_space", &Wavefunction::beta_orbital_space, "docstring")
        .def("molecule", &Wavefunction::molecule, "Returns the Wavefunction's molecule.")
        .def("doccpi", &Wavefunction::doccpi, py::return_value_policy::copy, "assume_socc_alpha"_a = true,
             "Returns the number of doubly occupied orbitals per irrep.")
        .def("force_occpi", &Wavefunction::force_occpi,
             "Specialized expert use only. Sets the number of doubly and singly occupied oribtals per irrep. Note that this "
             "results in inconsistent Wavefunction objects for SCF, so caution is advised.")
        .def("soccpi", &Wavefunction::soccpi, py::return_value_policy::copy, "assume_socc_alpha"_a = true,
             "Returns the number of singly occupied orbitals per irrep.")
        .def("nsopi", &Wavefunction::nsopi, py::return_value_policy::copy,
             "Returns the number of symmetry orbitals per irrep.")
        .def("nmopi", &Wavefunction::nmopi, py::return_value_policy::copy,
             "Returns the number of molecular orbitals per irrep.")
        .def("nalphapi", &Wavefunction::nalphapi, py::return_value_policy::copy,
             "Returns the number of alpha orbitals per irrep.")
        .def("nbetapi", &Wavefunction::nbetapi, py::return_value_policy::copy,
             "Returns the number of beta orbitals per irrep.")
        .def("frzcpi", &Wavefunction::frzcpi, py::return_value_policy::copy,
             "Returns the number of frozen core orbitals per irrep.")
        .def("frzvpi", &Wavefunction::frzvpi, py::return_value_policy::copy,
             "Returns the number of frozen virtual orbitals per irrep.")
        .def("set_print", &Wavefunction::set_print, "Sets the print level of the Wavefunction.")
        .def("get_print", &Wavefunction::get_print, "Get the print level of the Wavefunction.")
        .def("compute_energy", &Wavefunction::compute_energy, "Computes the energy of the Wavefunction.")
        .def("compute_gradient", &Wavefunction::compute_gradient, "Computes the gradient of the Wavefunction")
        .def("compute_hessian", &Wavefunction::compute_hessian, "Computes the Hessian of the Wavefunction.")
        .def("set_external_potential", &Wavefunction::set_external_potential, "Sets the requested external potential.")
        .def("external_pot", &Wavefunction::external_pot, "Gets the requested external potential.")
        .def("environment", &Wavefunction::environment, "The environment terms polarized by the density.")
        .def("add_environment", &Wavefunction::add_environment,
             "Appends an environment term polarized by the density; its name must be unique in the list.", "term"_a)
        .def("add_environment",
             [](Wavefunction& wfn, const std::string& name, decltype(EnvironmentTerm::potential) potential,
                decltype(EnvironmentTerm::kernel) kernel, decltype(EnvironmentTerm::vertical_kernel) vertical_kernel,
                decltype(EnvironmentTerm::gradient) gradient) {
                 wfn.add_environment(EnvironmentTerm{name, potential, kernel, vertical_kernel, gradient});
             },
             "Appends an environment term built of callables: potential(D) -> (U, V), kernel(D, [X]) -> [V'], "
             "vertical_kernel(X) -> V', gradient(D, [P], [s]) -> [dict]. D, X, P are total AO densities.",
             "name"_a, "potential"_a, "kernel"_a = nullptr, "vertical_kernel"_a = nullptr, "gradient"_a = nullptr)
        .def("has_scalar_variable", &Wavefunction::has_scalar_variable,
             "Is the double QC variable (case-insensitive) set? Prefer :meth:`~psi4.core.Wavefunction.has_variable`.")
        .def("has_array_variable", &Wavefunction::has_array_variable,
             "Is the Matrix QC variable (case-insensitive) set? Prefer :meth:`~psi4.core.Wavefunction.has_variable`.")
        .def("has_potential_variable", &Wavefunction::has_potential_variable,
             "Is the ExternalPotential QC variable (case-insensitive) set? "
             "(This function is provisional and might be removed in the future.)")
        .def("scalar_variable", &Wavefunction::scalar_variable,
             "Returns the requested (case-insensitive) double QC variable. Prefer :meth:`~psi4.core.Wavefunction.variable`.")
        .def("array_variable", &Wavefunction::array_variable,
             "Returns copy of the requested (case-insensitive) Matrix QC variable. Prefer :meth:`~psi4.core.Wavefunction.variable`.")
        .def("potential_variable", &Wavefunction::potential_variable,
             "key"_a, "Returns copy of the requested (case-insensitive) ExternalPotential QC variable *key*. "
             "(This function is provisional and might be removed in the future.)")
        .def("set_scalar_variable", &Wavefunction::set_scalar_variable,
             "Sets the requested (case-insensitive) double QC variable. Syncs with ``Wavefunction.energy_`` if CURRENT "
             "ENERGY. Prefer :meth:`~psi4.core.Wavefunction.set_variable`.")
        .def("set_array_variable", &Wavefunction::set_array_variable,
             "Sets the requested (case-insensitive) Matrix QC variable. Syncs with ``Wavefunction.gradient_`` or "
             "``hessian_`` if CURRENT GRADIENT or HESSIAN. Prefer :meth:`~psi4.core.Wavefunction.set_variable`.")
        .def("set_potential_variable", &Wavefunction::set_potential_variable,
             "Sets the requested (case-insensitive) ExternalPotential QC variable. "
             "(This function is provisional and might be removed in the future.)")
        .def("del_scalar_variable", &Wavefunction::del_scalar_variable,
             "Removes the requested (case-insensitive) double QC variable. Prefer :meth:`~psi4.core.Wavefunction.del_variable`.")
        .def("del_array_variable", &Wavefunction::del_array_variable,
             "Removes the requested (case-insensitive) Matrix QC variable. Prefer :meth:`~psi4.core.Wavefunction.del_variable`.")
        .def("del_potential_variable", &Wavefunction::del_potential_variable,
             "Removes the requested (case-insensitive) ExternalPotential QC variable. "
             "(This function is provisional and might be removed in the future.)")
        .def("scalar_variables", &Wavefunction::scalar_variables,
             "Returns the dictionary of all double QC variables. Prefer :meth:`~psi4.core.Wavefunction.variables`.")
        .def("array_variables", &Wavefunction::array_variables,
             "Returns the dictionary of all Matrix QC variables. Prefer :meth:`~psi4.core.Wavefunction.variables`.")
        .def("potential_variables", &Wavefunction::potential_variables, "Returns the dictionary of all ExternalPotential QC variables. "
             "(This function is provisional and might be removed in the future.)")

#ifdef USING_PCMSolver
        .def("set_PCM", &Wavefunction::set_PCM, "Set the PCM object")
        .def("get_PCM", &Wavefunction::get_PCM, "Get the PCM object")
#endif
        .def("PCM_enabled", &Wavefunction::PCM_enabled, "Whether running a PCM calculation")
        .def("get_density", [](Wavefunction& wfn, std::string name) {return wfn.density_map_[name] ;}, "Experimental!");

    py::class_<scf::HF, std::shared_ptr<scf::HF>, Wavefunction>(m, "HF", "docstring")
        .def("compute_fvpi", &scf::HF::compute_fvpi, "Update number of frozen virtuals")
        .def("form_C", &scf::HF::form_C, "Forms the Orbital Matrices from the current Fock Matrices.", "shift"_a = 0.0)
        .def("form_initial_C", &scf::HF::form_initial_C,
             "Forms the initial Orbital Matrices from the current Fock Matrices.")
        .def("form_D", &scf::HF::form_D, "Forms the Density Matrices from the current Orbitals Matrices")
        .def("form_V", &scf::HF::form_V, "Form the Kohn-Sham Potential Matrices from the current Density Matrices")
        .def("form_G", &scf::HF::form_G, "Forms the G matrix.")
        .def("form_F", &scf::HF::form_F, "Forms the F matrix.")
        .def("form_initial_F", &scf::HF::form_initial_F, "Forms the initial F matrix.")
        .def("form_H", &scf::HF::form_H, "Forms the core Hamiltonian")
        .def("form_Shalf", &scf::HF::form_Shalf, "Forms the S^1/2 matrix")
        .def("form_FDSmSDF", &scf::HF::form_FDSmSDF, "Forms the residual of SCF theory")
        .def("guess", &scf::HF::guess, "Forms the guess (guarantees C, D, and E)")
        .def("initialize_gtfock_jk", &scf::HF::initialize_gtfock_jk, "Sets up a GTFock JK object")
        .def("onel_Hx", &scf::HF::onel_Hx, "One-electron Hessian-vector products.")
        .def("twoel_Hx", &scf::HF::twoel_Hx, "Two-electron Hessian-vector products")
        .def("cphf_Hx", &scf::HF::cphf_Hx, "CPHF Hessian-vector prodcuts (4 * J - K - K.T).")
        .def("cphf_solve", &scf::HF::cphf_solve, "x_vec"_a, "conv_tol"_a, "max_iter"_a, "print_lvl"_a = 2,
             "Solves the CPHF equations for a given set of x vectors.")
        .def("cphf_converged", &scf::HF::cphf_converged, "Adds occupied guess alpha orbitals.")
        .def("guess_Ca", &scf::HF::guess_Ca, "Sets the guess Alpha Orbital Matrix")
        .def("guess_Cb", &scf::HF::guess_Cb, "Sets the guess Beta Orbital Matrix")
        .def_property("reset_occ_", &scf::HF::reset_occ, &scf::HF::set_reset_occ,
                      "Do reset the occupation after the guess to the inital occupation.")
        .def_property("sad_", &scf::HF::sad, &scf::HF::set_sad,
                      "Do assume a non-idempotent density matrix and no orbitals after the guess.")
        .def("set_sad_basissets", &scf::HF::set_sad_basissets, "Sets the Superposition of Atomic Densities basisset.")
        .def("set_sad_fitting_basissets", &scf::HF::set_sad_fitting_basissets,
             "Sets the Superposition of Atomic Densities density-fitted basisset.")
        .def("Va", &scf::HF::Va, "Returns the Alpha Kohn-Sham Potential Matrix.")
        .def("Vb", &scf::HF::Vb, "Returns the Beta Kohn-Sham Potential Matrix.")
        .def("jk", &scf::HF::jk, "Returns the internal JK object.")
        .def("set_jk", &scf::HF::set_jk, "Sets the internal JK object !expert.")
        .def("functional", &scf::HF::functional, "Returns the internal DFT Superfunctional.")
        .def("V_potential", &scf::HF::V_potential, "Returns the internal DFT V object.")
        .def("finalize", &scf::HF::finalize, "Cleans up the the Wavefunction's temporary data.")
        .def("soscf_update", &scf::HF::soscf_update, "Computes a second-order SCF update.")
        .def("occupation_a", &scf::HF::occupation_a, "Returns the Alpha occupation numbers.")
        .def("occupation_b", &scf::HF::occupation_b, "Returns the Beta occupation numbers.")
        .def("reset_occupation", &scf::HF::reset_occupation, "docstring")
        .def("compute_E", &scf::HF::compute_E, "docstring")
        .def("compute_initial_E", &scf::HF::compute_initial_E, "docstring")
        .def("rotate_orbitals", &scf::HF::rotate_orbitals, "docstring")
        .def("save_density_and_energy", &scf::HF::save_density_and_energy, "docstring")
        .def("compute_orbital_gradient", &scf::HF::compute_orbital_gradient, "docstring")
        .def("find_occupation", &scf::HF::find_occupation, "docstring")
        .def("diis", &scf::HF::diis, "docstring")
        .def_property("diis_manager_", &scf::HF::diis_manager, &scf::HF::set_diis_manager, "The DIIS object.")
        .def_property("initialized_diis_manager_", &scf::HF::initialized_diis_manager,
                      &scf::HF::set_initialized_diis_manager, "Has the DIIS object been initialized?")
        .def("damping_update", &scf::HF::damping_update, "docstring")
        .def("check_phases", &scf::HF::check_phases, "docstring")
        .def("print_orbitals", &scf::HF::print_orbitals, "docstring")
        .def("print_header", &scf::HF::print_header, "docstring")
        .def("get_energies", &scf::HF::get_energies, "docstring")
        .def("set_energies", &scf::HF::set_energies, "docstring")
        .def("scf_type", &scf::HF::scf_type, "Return the value of scf_type used in the SCF computation.")
        .def("clear_external_potentials", &scf::HF::clear_external_potentials, "Clear private external_potentials list")
        .def("push_back_external_potential", &scf::HF::push_back_external_potential,
             "Add an external potential to the private external_potentials list", "V"_a)
        .def("set_external_cpscf_perturbation", &scf::HF::set_external_cpscf_perturbation,
             "Add an external potential/perturbation to the private external_cpscf_perturbations map for CPSCF", "name"_a, "function"_a)
        .def("clear_external_cpscf_perturbations", &scf::HF::clear_external_cpscf_perturbations, "Clear private external_cpscf_perturbations map")
        .def_property("iteration_", &scf::HF::iteration, &scf::HF::set_iteration, "Internal iterator for SCF cycles. After completion, this equals the number of iterations taken to converge the SCF equations.")
        .def_property("diis_enabled_", &scf::HF::diis_enabled, &scf::HF::set_diis_enabled, "docstring")
        .def_property("diis_start_", &scf::HF::diis_start, &scf::HF::set_diis_start, "docstring")
        .def_property("frac_performed_", &scf::HF::frac_performed, &scf::HF::set_frac_performed,
                      "Frac performed current iteration?")
        .def_property("MOM_excited_", &scf::HF::MOM_excited, &scf::HF::set_MOM_excited,
                      "Are we to do excited-state MOM?")
        .def_property("MOM_performed_", &scf::HF::MOM_performed, &scf::HF::set_MOM_performed,
                      "MOM performed current iteration?")
        .def_property("attempt_number_", &scf::HF::attempt_number, &scf::HF::set_attempt_number,
                      "Current macroiteration (1-indexed) for stability analysis")
        .def("stability_analysis", &scf::HF::stability_analysis, "Assess wfn stability and correct if requested")
        .def("frac_renormalize", &scf::HF::frac_renormalize, "docstring")
        .def("compute_spin_contamination", &scf::HF::compute_spin_contamination, "docstring")
        .def("semicanonicalize", &scf::HF::semicanonicalize, "Semicanonicalizes the orbitals for ROHF.")
        .def("print_stability_analysis", &scf::HF::print_stability_analysis, "docstring")
        .def("openorbital_scf", &scf::HF::openorbital_scf, "Runs the SCF with OpenOrbitalOptimizer")
        .def("iteration_labels", &scf::HF::iteration_labels,
             "Labels appended to the status column of the current SCF iteration")
        .def("convergence_held", &scf::HF::convergence_held,
             "True while convergence is held back although the energy and density criteria are met")
        .def("fock_definition_changed", &scf::HF::fock_definition_changed,
             "The Fock build changed definition; history built on the previous one is dropped");

    /// HF Functions
    py::class_<scf::RHF, std::shared_ptr<scf::RHF>, scf::HF>(m, "RHF", "docstring")
        .def(py::init<std::shared_ptr<Wavefunction>, std::shared_ptr<SuperFunctional>>())
        .def("c1_deep_copy", &scf::RHF::c1_deep_copy,
             "Returns a new wavefunction with internal data converted to C_1 symmetry, using pre-c1-constructed "
             "BasisSet *basis*",
             "basis"_a)
        .def("twoel_Hx_full", &scf::RHF::twoel_Hx_full, "Two-electron Hessian-vector products. Triplet supported.")
        .def("mintshelper", &Wavefunction::mintshelper, "The MintsHelper object");

    py::class_<scf::ROHF, std::shared_ptr<scf::ROHF>, scf::HF>(m, "ROHF", "docstring")
        .def(py::init<std::shared_ptr<Wavefunction>, std::shared_ptr<SuperFunctional>>())
        .def("soFeff", &scf::ROHF::soFeff,
             "Returns the effective Fock matrix in the orthogonalized SO basis. See libscf_solver/rohf.cc::form_C"
             "for technical definition.")
        .def("moFeff", &scf::ROHF::moFeff, "docstring")
        .def("moFa", &scf::ROHF::moFa, "docstring")
        .def("moFb", &scf::ROHF::moFb, "docstring")
        .def("Ct", &scf::ROHF::Ct,
             "MO coefficients in the orthogonalized MO basis. Differs from the standard C matrix by an orthogonalizer matrix.")
        .def("c1_deep_copy", &scf::ROHF::c1_deep_copy,
             "Returns a new wavefunction with internal data converted to C_1 symmetry, using pre-c1-constructed "
             "BasisSet *basis*",
             "basis"_a)
        .def("mintshelper", &Wavefunction::mintshelper, "The MintsHelper object");

    py::class_<scf::UHF, std::shared_ptr<scf::UHF>, scf::HF>(m, "UHF", "docstring")
        .def(py::init<std::shared_ptr<Wavefunction>, std::shared_ptr<SuperFunctional>>())
        .def("c1_deep_copy", &scf::UHF::c1_deep_copy,
             "Returns a new wavefunction with internal data converted to C_1 symmetry, using pre-c1-constructed "
             "BasisSet *basis*",
             "basis"_a)
        .def("mintshelper", &Wavefunction::mintshelper, "The MintsHelper object");

    py::class_<scf::CUHF, std::shared_ptr<scf::CUHF>, scf::HF>(m, "CUHF", "docstring")
        .def(py::init<std::shared_ptr<Wavefunction>, std::shared_ptr<SuperFunctional>>())
        .def("c1_deep_copy", &scf::CUHF::c1_deep_copy,
             "Returns a new wavefunction with internal data converted to C_1 symmetry, using pre-c1-constructed "
             "BasisSet *basis*",
             "basis"_a)
        .def("mintshelper", &Wavefunction::mintshelper, "The MintsHelper object");

    py::class_<scf::REKS, std::shared_ptr<scf::REKS>, scf::HF>(m, "REKS",
             "Restricted Ensemble Kohn-Sham wavefunction for multi-configurational DFT")
        .def(py::init<std::shared_ptr<Wavefunction>, std::shared_ptr<SuperFunctional>>())
        .def(
            "guess_fon",
            [](scf::REKS& wfn, SharedMatrix fon, std::optional<int> two_s) {
                const int s = wfn.run_sector_of_2s(two_s);
                if (s >= 0) wfn.guess_fon(fon, s);
                return s >= 0;
            },
            "Seed the generation-0 FONs of the spin sector two_s = 2S of the run (default: its lowest "
            "spin sector) for GUESS READ, laid out as 'SA-REKS FON (IN SPIN SECTOR 2S)': one column per "
            "active generation-0 FON cell, rows = its free occupations. Values are clamped into the SCF "
            "FON box; a column count other than the run's leaves the generation at 1.0. Returns False "
            "and seeds nothing when the run holds no spin sector of that 2S.",
            "fon"_a, "two_s"_a = py::none())
        .def(
            "guess_fon_upper",
            [](scf::REKS& wfn, int gen, SharedMatrix fon, std::optional<int> two_s) {
                const int s = wfn.run_sector_of_2s(two_s);
                if (s >= 0) wfn.guess_fon_upper(gen, fon, s);
                return s >= 0;
            },
            "Seed the FONs of generation gen >= 1 (m, u, v, w, x, y, z) of the spin sector two_s = 2S "
            "of the run (default: its lowest spin sector), laid out as 'SA-REKS <G> FON (IN SPIN "
            "SECTOR 2S)'; as guess_fon.",
            "gen"_a, "fon"_a, "two_s"_a = py::none())
        .def("geminal_deloc_start", &scf::REKS::geminal_deloc_start,
             "REKS_GEMINAL_DELOC on a converged SCF: rotates every geminal orbital pair with Loewdin frame "
             "position x > 1/2 to its IPR minimum and restarts the orbital solvers from the rotated orbitals. "
             "False when no pair rotated.")
        .def("geminal_deloc_finish", &scf::REKS::geminal_deloc_finish,
             "After the SCF from the rotated orbitals: keeps it when converged and lower in E_SA by more than "
             "E_CONVERGENCE (returns false); otherwise restarts the orbital solvers from the orbitals before the "
             "rotation (returns true: one more SCF).",
             "converged"_a)
        .def_static("state_label", static_cast<std::string (*)(int, int)>(&reks::report::state_label),
                    "Label of 0-based root k of a cassette of spin 2S = spin2: S<k> for a singlet, "
                    "T<k+1>, Q<k+1>, Sp, N, U, Tr for 2S = 2 .. 12.",
                    "spin2"_a, "k"_a)
        .def_static("sa_fon_psivar_name",
                    [](int gen, int two_s) { return reks::report::fon_psivar_name("SA-REKS", gen, two_s); },
                    "SA-REKS FON array variable name of FON generation gen in the spin sector 2S = two_s: "
                    "\"SA-REKS FON (IN SPIN SECTOR 2S)\" for gen 0, \"SA-REKS <LETTER> FON (IN SPIN SECTOR 2S)\" "
                    "for gen >= 1.",
                    "gen"_a, "two_s"_a)
        .def_static("cassette_qualifier",
                    [](int k) { return reks::report::psivar_qualifier(reks::report::PsivarBlock::Cassette, k); },
                    "Qualifier \" (IN CASSETTE k)\" of the wavefunction variable names of SI cassette k.", "k"_a)
        .def_static("max_fon_generations", [] { return reks::studio::kMaxGen; },
                    "Number of FON generations (N, M, U, ..., Z).")
        .def_static("valid_analysis", &reks::analysis::valid_names,
                    "Names SI_REKS_ANALYSIS accepts: the SI state-property tasks, "
                    "MULTIPOLE(n) and ALL.")
        .def("has_si_gradient_deck", &scf::REKS::has_si_gradient_deck,
             "True when compute_si built a deck with gradient or NAC targets "
             "(SI_REKS_GRAD / SI_REKS_NAC): reksgrad routes to the per-state analytic SI "
             "gradient.")
        .def("followed_state", &scf::REKS::followed_state,
             "The SI state (cassette, root) that energy / gradient / optimize follow: the SI "
             "state of SI_REKS_ENV_STATE, else the first root of the first nonempty "
             "SI_REKS_GRAD list, else the lowest pair root of the first cassette with "
             "SI_REKS_NAC pairs; (-1, -1) = the SA-REKS ensemble.")
        .def("env_state_mode", &scf::REKS::env_state_mode,
             "True when SI_REKS_ENV_STATE names an SI state: the environment terms are polarized "
             "by that state's density instead of the SA density.")
        .def("env_state_step", &scf::REKS::env_state_step,
             "One macro step of the SI-state polarizer after an SCF pass in the frozen environment "
             "(inner_converged: the pass met its thresholds): SI of the polarizer's cassette, the "
             "polarizer followed by overlap, rho_P = dE_P/dh, outer DIIS, the next frozen environment. "
             "Returns (continue, inner E threshold, inner D threshold) of the next pass.",
             "inner_converged"_a)
        .def("guess_env_state", &scf::REKS::guess_env_state,
             "Seed the SI-state polarizer from a saved wavefunction (READ-guess path): G = the active block of "
             "the saved rho_P on the guess orbitals or None, vec = 'REKS ENV STATE VECTOR' or None, meta = "
             "'REKS ENV STATE META', G_first = G is the first polarizer (else D_SA). A run whose catalog, "
             "cassette, 2S or input root differ from meta starts cold (P by energy index); with vec P is "
             "followed by overlap, without vec by density, min |rho_J - rho_P,old|.",
             "G"_a, "vec"_a, "meta"_a, "G_first"_a = true)
        .def("environment_density", &scf::REKS::environment_density,
             "The AO density the environment terms are evaluated at: the SA density of the record "
             "orbitals (SA polarizer) or the frozen polarizer D_pol of the last environment pass "
             "(SI-state polarizer).")
        .def("polarizer_walk_density", &scf::REKS::polarizer_walk_density,
             "Diagnostic: one polarizer walk for root `root` of SI cassette `cassette` of the finished "
             "SI (pair slots kept). Returns (G, G_b50, rho): the active MO block G of "
             "rho = dE_root/dh = 2 D_core + C_act G C_act^T on the Fock-snapshot orbitals, the part "
             "G_b50 of G carried by the B50 damping law, and rho in the AO basis.",
             "cassette"_a, "root"_a)
        .def("relax_fold_density", &scf::REKS::relax_fold_density,
             "Diagnostic: the active block (n_active x n_active) of the relax fold the CP-REKS response "
             "adds to the pattern of the state target (cassette, root): "
             "diag(sum_L W_L (n^a_{L,i} + n^b_{L,i})) - (sum_L W_L) diag(f), "
             "W_L = sum_r y1[r] dC^{K_prim(r)}_L/dn_r; zero without relax variables.",
             "cassette"_a, "root"_a)
        .def("polarizer_tables", &scf::REKS::polarizer_tables,
             "Diagnostic: the final polarizer walk of SI cassette `cassette` for the vector c (None: the S-normalized "
             "eigenvector of `root`), FON variables = every DOF (gen, g, comp) its configurations read, the FON "
             "snapshot displaced along variable `var` by h (var < 0: none). Dict: Q (n x n_b, Q[:, b] = R_b c), dQ "
             "(n_var x n_b, c^T dR_b/dn_v c), Rd (n x Na), X (n_b x n_b, dg_b/dh_b'), Dr (n x Na, damping rows "
             "dg_b/de_i), g, g_b50 (1 x n_b), inv_S, e_cfg (1 x n), vars (n_var x 5: gen, g, comp, n_comp, "
             "n_dependent), C_act (nso x Na). B50-damped runs need SAVE_JK.",
             "cassette"_a, "root"_a, "c"_a = nullptr, "var"_a = -1, "h"_a = 0.0)
        .def("polarizer_response", &scf::REKS::polarizer_response,
             "Diagnostic: the SI-vector response Lambda0 = d c_P / d h_b (n x n_b, S-orthogonal to c_P) of root "
             "`root` of SI cassette `cassette`: spectral part over the retained roots (ghosts included) or, on the "
             "Davidson path, the computed roots plus the complement solve; near-degenerate partners kept apart "
             "for the capacitance. Dict: Lambda0, Lambda0_far, near, H, S and scalars (see REKS::polarizer_response).",
             "cassette"_a, "root"_a)
        .def("env_span_kernel", &scf::REKS::env_span_kernel,
             "Diagnostic: the span instance of the environment kernel basis at the finished run's frame: dict M "
             "(n_b x n_b, <E_a, K E_b>) and m (1 x n_b, <D_pol, K E_b>).")
        .def("response_densities", &scf::REKS::response_densities,
             "Diagnostic: the relaxed AO densities of the finished response's sweep targets, dict keyed "
             "'STATE <cassette> <root>', 'NAC <cassette> <I> <J>' (numerator h_IJ = (E_J - E_I) d_IJ).")
        .def("get_microstate_energy", &scf::REKS::get_microstate_energy,
             "Returns the microstate energy for index L", "L"_a)
        .def("get_microstate_label", &scf::REKS::get_microstate_label,
             "Returns the occupation label of microstate L, e.g. |a,b,c,a_,b_,d_|", "L"_a)
        .def(
            "get_f_value",
            [](const scf::REKS& wfn, int pair, std::optional<int> two_s) {
                return wfn.get_f_value(pair, wfn.run_sector_of_2s(two_s));
            },
            "Returns the f_interp value of generation-0 geminal `pair` in the spin sector two_s = 2S of "
            "the run (default: its lowest spin sector); 0 out of range",
            "pair"_a = 0, "two_s"_a = py::none())
        // Generation-indexed FON accessors (gen 0=n, 1=m, 2=u, ...; defaults to n, the lowest spin sector).
        .def(
            "get_fon_p",
            [](const scf::REKS& wfn, int pair, int gen, std::optional<int> two_s) {
                return wfn.get_fon_p(pair, gen, wfn.run_sector_of_2s(two_s));
            },
            "Returns the bonding-orbital FON of geminal `pair` in generation gen of the spin sector "
            "two_s = 2S of the run (default: its lowest spin sector); 0 out of range",
            "pair"_a, "gen"_a = 0, "two_s"_a = py::none())
        .def(
            "get_fon_q",
            [](const scf::REKS& wfn, int pair, int gen, std::optional<int> two_s) {
                return wfn.get_fon_q(pair, gen, wfn.run_sector_of_2s(two_s));
            },
            "Returns the antibonding-orbital FON of geminal `pair` in generation gen of the spin sector "
            "two_s = 2S of the run (default: its lowest spin sector); 0 out of range",
            "pair"_a, "gen"_a = 0, "two_s"_a = py::none())
        .def("get_n_scheme", &scf::REKS::get_n_scheme,
             "Returns the pairing scheme of geminal g; the SCF pairs are the gen-0 geminals of the lowest scheme "
             "in the SA pool", "g"_a)
        .def("get_lagrangian", &scf::REKS::get_lagrangian, "Returns Lagrangian element by index", "idx"_a)
        .def(
            "get_config_energy",
            [](const scf::REKS& wfn, int K, std::optional<int> two_s) {
                return wfn.get_config_energy(K, wfn.run_sector_of_2s(two_s));
            },
            "Returns the energy of configuration K evaluated in the spin sector two_s = 2S of the run "
            "(default: its lowest spin sector); 0 out of range",
            "K"_a, "two_s"_a = py::none())
        .def("fon_vector", &scf::REKS::get_fon_vector,
             "Active bonding FONs (p) of run sector s, generation gen, ordered by that "
             "sector's active geminal pool.", "s"_a, "gen"_a)
        .def("set_fon_vector", &scf::REKS::put_fon_vector,
             "Set run sector s generation gen active FONs (p; q = 2 - p) from a list "
             "matching the sector's active geminal pool. Mutates the live snapshot for "
             "frozen-orbital probing; does not re-run SCF.", "s"_a, "gen"_a, "fons"_a)
        .def("n_pairs", &scf::REKS::n_pairs, "Returns number of n-geminals")
        .def("n_configs", &scf::REKS::n_configs, "Returns number of configurations")
        .def("n_microstates", &scf::REKS::n_microstates, "Returns total number of microstates")
        .def("n_sa_microstates", &scf::REKS::n_sa_microstates, "Returns number of SA microstates")
        .def("n_lagrangians", &scf::REKS::n_lagrangians, "Returns number of Lagrangian elements")
        .def("get_Ncore", &scf::REKS::get_Ncore,
             "Returns number of doubly-occupied core orbitals (MOs below the active space)")
        .def("n_active_orbitals", &scf::REKS::n_active_orbitals,
             "Returns number of active orbitals")
        .def("get_active_mo_indices", &scf::REKS::get_active_mo_indices,
             "Returns MO indices of active orbitals (length n_active_orbitals)")
        .def("active_units", &scf::REKS::active_units,
             "Returns the active columns (0-based in the active window) of each unit of the SCF "
             "pairing scheme: its geminals in template order, then its doublet")
        // SI accessors
        .def("SI_hamiltonian", &scf::REKS::SI_hamiltonian, "Returns SI Hamiltonian as Matrix (n x n)")
        .def("SI_energies", &scf::REKS::SI_energies,
             "Returns the physical SI eigenvalues of cassette 0 as Vector (n_physical; "
             "null-space roots excluded)")
        .def("SI_coefficients", &scf::REKS::SI_coefficients,
             "Returns the kept SI eigenvectors of cassette 0 as Matrix (rows = states: the "
             "stored, printed and ordered ones; columns = configs, always n)")
        .def("SI_overlap", &scf::REKS::SI_overlap, "Returns SI overlap matrix as Matrix (n x n)")
        .def("references_block", &scf::REKS::references_block,
             "The '==> References <==' output block (REKS_REPORT_LEVEL 3): the primary reference "
             "of each method this run used, ACS style; nac = nonadiabatic couplings were computed",
             "nac"_a = false)
        .def("molden_kinds", &scf::REKS::molden_kinds,
             "REKS_MOLDEN_FOR: (file kind 'no' / 'nto' / 'ndo' / 'dyson', option name, label, "
             "options its data need) of each Molden family to write")
        .def("molden_write", &scf::REKS::molden_write,
             "Molden files are written: MOLDEN_WRITE when given, else REKS_MOLDEN_FOR given")
        .def("mintshelper", &Wavefunction::mintshelper, "The MintsHelper object");

    m.def(
        "reks_config_catalog",
        [](int N, int M, int spin, const py::list& units) {
            // The shelf of the run's SI_REKS_DH (SCF module), so a dressed run shares the cached shelf.
            Options& opt = Process::environment.options;
            const std::string module = opt.get_current_module();
            opt.set_current_module("SCF");
            const bool dress = opt.get_bool("SI_REKS_DH");
            opt.set_current_module(module);
            const auto cat = reks::studio::make_catalog(
                N, M, spin, reks::studio::parse_units(reks_unit_tokens(units), N, M), dress);
            py::list out;
            for (int i = 0; i < cat.n_configs(); ++i) {
                const char* nm = cat.config_label(i);
                const char* df = cat.config_definition(i);
                out.append(py::make_tuple(i, std::string(nm ? nm : ""), std::string(df ? df : "")));
            }
            return out;
        },
        "REKS catalog as a list of (config_index, name, definition) for variant "
        "(N, M, spin, units), units the REKS_GEMINAL_WIDTHS unit list (empty: every unit a "
        "two-orbital electron geminal). Names match the SI report config labels.",
        "N"_a, "M"_a, "spin"_a = 0, "units"_a = py::list());

    /// EP2 functions
    py::class_<dfep2::DFEP2Wavefunction, std::shared_ptr<dfep2::DFEP2Wavefunction>, Wavefunction>(
        m, "DFEP2Wavefunction", "A density-fitted second-order Electron Propagator Wavefunction.")
        .def(py::init<std::shared_ptr<Wavefunction>>())
        .def("compute", &dfep2::DFEP2Wavefunction::compute,
             "Computes the density-fitted EP2 energy for the input orbitals");

    /// FISAPT functions
    py::class_<fisapt::FISAPT, std::shared_ptr<fisapt::FISAPT>>(m, "FISAPT", "A Fragment-SAPT Wavefunction")
        .def(py::init<std::shared_ptr<Wavefunction>>())
        .def("molecule", &fisapt::FISAPT::molecule, "Returns the FISAPT's molecule.")
        .def("scalars", &fisapt::FISAPT::scalars, "Return the interally computed scalars (not copied).")
        .def("vectors", &fisapt::FISAPT::vectors, "Return the interally computed vectors (not copied).")
        .def("matrices", &fisapt::FISAPT::matrices, "Return the interally computed matrices (not copied).")
        .def("print_header", &fisapt::FISAPT::print_header, "Print header, bases, sizes, etc.")
        .def("localize", &fisapt::FISAPT::localize, "Localize the active occupied orbitals via IBO2.")
        .def("partition", &fisapt::FISAPT::partition, "Partition the nuclei and electrons.")
        .def("overlap", &fisapt::FISAPT::overlap, "Build the overlap integrals S.")
        .def("kinetic", &fisapt::FISAPT::kinetic, "Build the kinetic integrals T.")
        .def("nuclear", &fisapt::FISAPT::nuclear, "Build the nuclear potentials V and interaction energies.")
        .def("coulomb", &fisapt::FISAPT::coulomb, "Build the J/K potentials for C, D, and E.")
        .def("scf", &fisapt::FISAPT::scf, "Solve the relaxed SCF equations for A0 and B0.")
        .def("freeze_core", &fisapt::FISAPT::freeze_core, "Freeze the core orbitals.")
        .def("unify", &fisapt::FISAPT::unify, "Produce unified matrices for A', B', and C'.")
        .def("unify_part2", &fisapt::FISAPT::unify_part2, "Finish producing unified matrices for A', B', and C'.")
        .def("do_cubes", &fisapt::FISAPT::do_cubes, "Prepare cube files for orbital/density pictures.")
        .def("dHF", &fisapt::FISAPT::dHF, "SAPT0 delta HF.")
        .def("elst", &fisapt::FISAPT::elst, "SAPT0 electrostatics.")
        .def("exch", &fisapt::FISAPT::exch, "SAPT0 exchange.")
        .def("ind", &fisapt::FISAPT::ind, "SAPT0 induction.")
        .def("disp", &fisapt::FISAPT::disp, "Computes the MP2-based DispE20 and Exch-DispE20 energy.")
        .def("sinf_disp", &fisapt::FISAPT::sinf_disp,
             "Computes the MP2-based DispE20 and Exch-DispE20 energy without S^2.")
        .def("flocalize", &fisapt::FISAPT::flocalize, "F-SAPT0 localize.")
        .def("felst", &fisapt::FISAPT::felst, "F-SAPT0 electrostatics.")
        .def("fexch", &fisapt::FISAPT::fexch, "F-SAPT0 exchange.")
        .def("find", &fisapt::FISAPT::find, "F-SAPT0 induction.")
        .def("fdisp", &fisapt::FISAPT::fdisp, "F-SAPT0 dispersion.")
        .def("raw_plot", &fisapt::FISAPT::raw_plot, "Plot some analysis files.")
        .def("print_trailer", &fisapt::FISAPT::print_trailer, "Print SAPT results.");

    /// CIWavefunction functions
    void (detci::CIvect::*py_civ_copy)(std::shared_ptr<psi::detci::CIvect>, int, int) = &detci::CIvect::copy;
    void (detci::CIvect::*py_civ_scale)(double, int) = &detci::CIvect::scale;

    py::class_<detci::CIvect, std::shared_ptr<detci::CIvect>>(m, "CIVector", py::buffer_protocol(), "docstring")
        .def("vdot", &detci::CIvect::vdot, "docstring")
        .def("axpy", &detci::CIvect::axpy, "docstring")
        .def("vector_multiply", &detci::CIvect::vector_multiply, "docstring")
        .def("copy", py_civ_copy, "docstring")
        .def("zero", &detci::CIvect::zero, "docstring")
        .def("divide", &detci::CIvect::divide, "docstring")
        .def("scale", py_civ_scale, "docstring")
        .def("norm", &detci::CIvect::norm, "docstring")
        .def("shift", &detci::CIvect::shift, "docstring")
        .def("dcalc", &detci::CIvect::dcalc3, "docstring")
        .def("symnormalize", &detci::CIvect::symnormalize, "docstring")
        .def("read", &detci::CIvect::read, "docstring")
        .def("write", &detci::CIvect::write, "docstring")
        .def("init_io_files", &detci::CIvect::init_io_files, "docstring")
        .def("close_io_files", &detci::CIvect::close_io_files, "docstring")
        .def("set_nvec", &detci::CIvect::set_nvect, "docstring")
        .def_buffer([](detci::CIvect& vec) { return vec.array_interface(); });

    void (detci::CIWavefunction::*py_ci_sigma)(std::shared_ptr<psi::detci::CIvect>, std::shared_ptr<psi::detci::CIvect>,
                                               int, int) = &detci::CIWavefunction::sigma;
    void (detci::CIWavefunction::*py_ci_int_sigma)(std::shared_ptr<psi::detci::CIvect>,
                                                   std::shared_ptr<psi::detci::CIvect>, int, int, SharedVector,
                                                   SharedVector) = &detci::CIWavefunction::sigma;

    typedef std::vector<SharedMatrix> (detci::CIWavefunction::*form_density_sig)(
        std::shared_ptr<psi::detci::CIvect>, std::shared_ptr<psi::detci::CIvect>, int, int);

    py::class_<detci::CIWavefunction, std::shared_ptr<detci::CIWavefunction>, Wavefunction>(m, "CIWavefunction",
                                                                                            "docstring")
        .def(py::init<std::shared_ptr<Wavefunction>>())
        .def("get_dimension", &detci::CIWavefunction::get_dimension, R"pbdoc(
              Returns the dimension of requested orbital subspace.

              Parameters
              ----------
              orbital_name : str
                  {'FZC', 'DRC', 'DOCC', 'ACT', 'RAS1', 'RAS2', 'RAS3', 'RAS4', 'POP', 'VIR', 'FZV', 'DRV', 'ALL'}
                  Which subspace of orbitals should be returned?
         )pbdoc")
        .def("diag_h", &detci::CIWavefunction::diag_h, "docstring")
        .def("ndet", &detci::CIWavefunction::ndet, "docstring")
        .def("transform_ci_integrals", &detci::CIWavefunction::transform_ci_integrals,
            "Transforms the one- and two-electron integrals for a CI computation.")
        .def("transform_mcscf_integrals", &detci::CIWavefunction::transform_mcscf_integrals, "docstring")
        .def("rotate_mcscf_integrals", &detci::CIWavefunction::rotate_mcscf_integrals, "docstring")
        .def("pitzer_to_ci_order_onel", &detci::CIWavefunction::pitzer_to_ci_order_onel, "docstring")
        .def("pitzer_to_ci_order_twoel", &detci::CIWavefunction::pitzer_to_ci_order_twoel, "docstring")
        .def("get_orbitals", &detci::CIWavefunction::get_orbitals, "docstring")
        .def("set_orbitals", &detci::CIWavefunction::set_orbitals, "docstring")
        .def("form_opdm", &detci::CIWavefunction::form_opdm, "docstring")
        .def("form_tpdm", &detci::CIWavefunction::form_tpdm, "docstring")
        .def("get_opdm", &detci::CIWavefunction::get_opdm,
             "Iroot"_a, "Jroot"_a, "spin"_a, "full_space"_a, R"pbdoc(
              Returns the one-particle density or transition matrix.

              Parameters
              ----------
              Iroot : int
                  The index of the root in the bra. If Iroot and Jroot are -1, return the density matrix of root 0.
                  Always use -1 for single-state calculations.
              Jroot : int
                  The index of the root in the ket. Select -1 for the same as Iroot.
                  Always use -1 for single-state calculations.
              spin : str
                  {'A', 'B', 'SUM'}
                  Return the alpha density matrix, the beta density matrix, or their sum?
              full_space : bool
                  Return a density matrix in the space of all orbitals (true) or the active orbitals (false)?

              Returns
              -------
              Matrix
                  The selected one-particle density/transition matrix with Pitzer-ordered orbitals.
                  Irrep h of the matrix corresponds to orbitals of irrep h.
                  Element pq is <ψ|a^p a_q|ψ>.
              )pbdoc")
        .def("get_tpdm", &detci::CIWavefunction::get_tpdm,
             "spin"_a, "symmetrize"_a, R"pbdoc(
              Returns the two-particle density matrix.

              Parameters
              ----------
              spin : str
                  {"AA", "AB", "BB", "SUM"}
                  Which spin-block of the TPDM should be returned? SUM sums over all possible spin cases.
              symmetrize : bool
                  Return a genuine TPDM element (false) or an "average" of TPDM elements that contract with the same integral (true)?
                  Only working for SUM.

              Returns
              -------
              Matrix
                  The two-particle density matrix with Pitzer-ordered orbitals, restricted to the active space.
                  If symmetrize is false, element pqrs is <ψ|a^p a^r a_s a_q|ψ>.
                  If symmetrize is true, element pqrs is obtained by summing over all "flips" of p/s, q/r, and multiplying by 0.5.
         )pbdoc")
        .def("opdm", form_density_sig(&detci::CIWavefunction::opdm), "docstring")
        .def("tpdm", form_density_sig(&detci::CIWavefunction::tpdm), "docstring")
        .def("ci_nat_orbs", &detci::CIWavefunction::ci_nat_orbs, "docstring")
        .def("semicanonical_orbs", &detci::CIWavefunction::semicanonical_orbs, "docstring")
        .def("hamiltonian", &detci::CIWavefunction::hamiltonian, "docstring")
        .def("new_civector", &detci::CIWavefunction::new_civector, "docstring")
        .def("print_vector", &detci::CIWavefunction::print_vector, "docstring")
        .def("Hd_vector", &detci::CIWavefunction::Hd_vector, "docstring")
        .def("D_vector", &detci::CIWavefunction::D_vector, "docstring")
        .def("mcscf_object", &detci::CIWavefunction::mcscf_object, "docstring")
        .def("compute_state_transfer", &detci::CIWavefunction::compute_state_transfer, "docstring")
        .def("sigma", py_ci_sigma, "docstring")
        .def("sigma", py_ci_int_sigma, "docstring")
        .def("reset_ci_H0block", &detci::CIWavefunction::reset_ci_H0block, "docstring")
        .def("cleanup_ci", &detci::CIWavefunction::cleanup_ci, "docstring")
        .def("cleanup_dpd", &detci::CIWavefunction::cleanup_dpd, "docstring")
        .def("set_ci_guess", &detci::CIWavefunction::set_ci_guess, "docstring");

    py::class_<ccenergy::CCEnergyWavefunction, std::shared_ptr<ccenergy::CCEnergyWavefunction>, Wavefunction>(
        m, "CCWavefunction", "Specialized Wavefunction used by the ccenergy, cceom, ccgradient, etc. modules.")
        .def(py::init<std::shared_ptr<Wavefunction>, Options&>())
        .def("total_index", [](ccenergy::CCEnergyWavefunction& wfn, int i, int h) { return wfn.total_indices[{i, h}]; },
                """Map an index (i) within irrep (h) to its energy-sorted index among all roots.", "i"_a, "h"_a)
        .def("get_amplitudes", &ccenergy::CCEnergyWavefunction::get_amplitudes, R"pbdoc(
               Get dict of converged T amplitudes.

               Returns
               -------
               amps : dict (spacestr, SharedMatrix)
                 `spacestr` is a description of the amplitude set using the following conventions.

                 * I,J,K -> alpha occupied
                 * i,j,k -> beta occupied
                 * A,B,C -> alpha virtual
                 * a,b,c -> beta virtual

               The following entries are stored in the `amps`, depending on the reference type

               RHF: tIA, tIjAb
               UHF: tIA, tia, tIjAb, tIJAB, tijab
               ROHF: tIA, tia, tIjAb, tIJAB, tijab

               Examples
               --------
               RHF T1 diagnostic = sqrt(sum_ia (T_ia * T_ia)/nelec)
               >>> mol = """
               ... 0 1
               ... Ne 0.0 0.0 0.0
               ... symmetry c1"""
               >>> e, wfn = psi4.energy("CCSD/cc-pvdz", return_wfn=True)
               >>> t1 = wfn.get_amplitudes()['tia'].to_array()
               >>> t1_diagnostic = np.sqrt(np.dot(t1.ravel(),t1.ravel())/ (2 * wfn.nalpha())
               >>> t1_diagnostic == psi4.variable("CC T1 DIAGNOSTIC")
               True

               .. warning:: Symmetry free calculations only (nirreps > 1 will cause error)
               .. warning:: No checks that the amplitudes will fit in core. Do not use for proteins
        )pbdoc");

#ifdef USING_CheMPS2
        py::class_<dmrg::DMRGSolver, std::shared_ptr<dmrg::DMRGSolver>, Wavefunction>(
          m, "DMRGSolver", "Specialized Wavefunction used by CheMPS2.")
          .def(py::init<std::shared_ptr<Wavefunction>, Options&>())
          .def("occupation_a", &dmrg::DMRGSolver::occupation_a, "Returns the occupation numbers of the current alpha orbitals using the spin-averaged density.")
          .def("occupation_b", &dmrg::DMRGSolver::occupation_b, "Returns the occupation numbers of the current beta orbitals using the spin-averaged density.");
#endif
}
