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

#ifndef _psi_src_lib_libmints_extern_potential_h_
#define _psi_src_lib_libmints_extern_potential_h_

#include <map>
#include <vector>
#include <utility>
#include <string>
#include <tuple>
#include "typedefs.h"

#include "psi4/pragma.h"
#include "psi4/libmints/environment.h"

namespace psi {

class Matrix;
class Molecule;
class BasisSet;

/*! \ingroup MINTS
 *  \class ResponseSites
 *  Sites r_s with a linear charge response to the electrostatic potential of the molecule.
 *  With J_s[p][q] = (p| -1/|r - r_s| |q) and the total AO density D:
 *      phi_s[D] = phi0_s + sum_A Z_A / |r_s - R_A| + tr(D J_s),
 *      q = -R phi,   U = q.phi / 2,   V = dU/dD = sum_s q_s J_s,   (dV/dD) X = sum_s q'_s J_s,  q' = -R tr(X J).
 *  R is symmetric; R and phi0 do not depend on the density or on the nuclei.
 */
class PSI_API ResponseSites {
   private:
    std::string name_;
    /// Site coordinates [a0], N x 3
    SharedMatrix sites_;
    /// Response matrix, N x N, or its diagonal, N x 1
    SharedMatrix response_;
    /// Static potential at the sites; empty when there is none
    SharedVector phi0_;

    /// phi0_s + sum_A Z_A / |r_s - R_A|
    SharedVector fixed_potential(const Molecule& mol) const;
    /// -R phi for every column of phi (N x m)
    SharedMatrix charges(const SharedMatrix& phi) const;

   public:
    ResponseSites(const std::string& name, SharedMatrix sites, SharedMatrix response, SharedVector potential);

    /// The environment term of the sites in the given basis set. Its gradient returns per target, besides
    /// "GRADIENT": "SITE GRADIENT" (N x 3, derivative with respect to the site positions at fixed R and phi0)
    /// and "SITE POTENTIAL" (N x 1, the potential of the target on the sites,
    /// s_t (phi0_s + sum_A Z_A / |r_s - R_A|) + tr(P_t J_s); phi[D] for P_t = D, s_t = 1). Both are linear in
    /// the target (P_t, s_t).
    EnvironmentTerm term(std::shared_ptr<BasisSet> basis) const;
};

/*! \ingroup MINTS
 *  \class ExternalPotential
 *  Stores external potential field, computes external potential matrix
 *  Like standard potential integrals, this is negative definite (electrons are the test charge)
 */
class PSI_API ExternalPotential {
   protected:
    /// Debug flag
    int debug_;
    /// Print flag
    int print_;

    /// Name of potential
    std::string name_;
    /// <Q,x,y,z> array of point charges
    std::vector<std::tuple<double, double, double, double>> charges_;
    /// Auxiliary basis sets representing diffuse charge densities and a vector
    /// of charge coefficients
    std::vector<std::pair<std::shared_ptr<BasisSet>, SharedVector>> gaussians_;
    /// A one-electron potential matrix provided by the user
    SharedMatrix matrix_;
    /// Gradient, if available, of the interaction energy w.r.t. to moving the
    /// point charges as number of charges x 3 SharedMatrix
    SharedMatrix gradient_on_charges_;
    /// Gradient, if available, of the interaction energy w.r.t. to moving the
    /// diffuse Gaussian charges as a vector of the number of bases applied,
    /// each containing a number of diffuses for each basis x 3 SharedMatrix
    std::vector<SharedMatrix> gradients_on_gaussians_;

   public:
    /// Constructur, does nothing
    ExternalPotential();
    /// Destructor, does nothing
    ~ExternalPotential();

    /// Set name
    void setName(const std::string& name) { name_ = name; }

    /// Add a charge Q at (x,y,z)
    /// Apr 2022: now always [a0] rather than units of Molecule
    void addCharge(double Q, double x, double y, double z);

    /// get the vector of charges
    const std::vector<std::tuple<double, double, double, double>> getCharges() const { return charges_; }

    /// get the vector of diffuse charge densities
    const std::vector<std::pair<std::shared_ptr<BasisSet>, SharedVector>> getGaussians() const { return gaussians_; }

    /// get the one-electron potential matrix
    const SharedMatrix getMatrix() const { return matrix_; }

    /// Append some charges
    void appendCharges(std::vector<std::tuple<double, double, double, double>> new_charges) {
        charges_.insert(charges_.end(), new_charges.begin(), new_charges.end());
    }

    /// Add a basis of S Gaussian functions with charge coefficients
    void addGaussian(std::shared_ptr<BasisSet> basis, SharedVector coefs);

    /// Add a one-electron potential matrix
    void setMatrix(SharedMatrix V) { matrix_ = V; }

    /// Reset the field to zero (eliminates all entries)
    void clear();

    /// Compute the external potential matrix in the given basis set
    SharedMatrix computePotentialMatrix(std::shared_ptr<BasisSet> basis);
    /// Compute the gradients due to the external potential. With nuclear = false the
    /// density-independent nuclei - charges and nuclei - diffuse charges parts are left out
    /// of the returned matrix and of the stored site gradients.
    SharedMatrix computePotentialGradients(std::shared_ptr<BasisSet> basis, std::shared_ptr<Matrix> Dt,
                                           bool nuclear = true);
    /// The gradients due to the external potential for a batch of densities in one pass over the derivative
    /// integrals; one triangle of every density is read. Per density D_t with the weight s_t of the
    /// density-independent part (nuclei - charges, nuclei - diffuse charges): "GRADIENT" (natom x 3),
    /// "CHARGE GRADIENT" (ncharge x 3, present with point charges) and "DIFFUSE GRADIENT i" for the i-th set of
    /// diffuse charges. The stored site gradients are those of the last density.
    std::vector<std::map<std::string, SharedMatrix>> computePotentialGradients(std::shared_ptr<BasisSet> basis,
                                                                               const std::vector<SharedMatrix>& D,
                                                                               const std::vector<double>& s);
    /// Compute the contribution to the nuclear repulsion energy for the given molecule
    double computeNuclearEnergy(std::shared_ptr<Molecule> mol);

    // Compute the interaction of this potential with an external potential
    double computeExternExternInteraction(std::shared_ptr<ExternalPotential> other_extern);

    /// Returns the gradient on the external potential point charges from the wfn-extern interaction
    SharedMatrix gradient_on_charges();

    /// Returns the gradient on the external potential diffuse charges from the wfn-extern interaction
    const std::vector<SharedMatrix> gradients_on_gaussians();

    /// Print a trace of the external potential
    void print(const std::string& out_fname = "outfile") const;

    /// Python print helper
    void py_print() const { print("outfile"); }

    /// Print flag
    void set_print(int print) { print_ = print; }
    /// Debug flag
    void set_debug(int debug) { debug_ = debug; }
};

}  // namespace psi

#endif
