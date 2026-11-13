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

#include "psi4/libmints/potentialint.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/sitefield.h"
#include "psi4/libmints/vector.h"
#include "psi4/libpsi4util/exception.h"

namespace psi {

ShellPairRange::ShellPairRange(const BasisSet& basis, int P, int Q)
    : oP(basis.shell(P).function_index()),
      nP(basis.shell(P).nfunction()),
      cP(basis.shell(P).ncenter()),
      oQ(basis.shell(Q).function_index()),
      nQ(basis.shell(Q).nfunction()),
      cQ(basis.shell(Q).ncenter()),
      diagonal(P == Q) {}

size_t ShellPairRange::max_size(const BasisSet& basis) {
    size_t n = 0;
    for (int P = 0; P < basis.nshell(); ++P) n = std::max(n, static_cast<size_t>(basis.shell(P).nfunction()));
    return n * n;
}

void check_site_batch(const BasisSet& basis, const SharedMatrix& sites, const std::vector<SharedMatrix>& X) {
    if (sites->nirrep() != 1 || sites->ncol() != 3) throw PSIEXCEPTION("Site integrals: sites must be an N x 3 matrix.");
    for (const auto& M : X)
        if (M->nirrep() != 1 || M->nrow() < basis.nbf() || M->ncol() < basis.nbf())
            throw PSIEXCEPTION("Site integrals: every density must be a matrix of at least nbf x nbf without symmetry.");
}

void check_charge_sets(const SharedMatrix& sites, const SharedMatrix& Q) {
    if (Q->nirrep() != 1 || Q->nrow() != sites->nrow())
        throw PSIEXCEPTION("Site integrals: the charge sets must be the columns of an N x m matrix.");
}

void check_site_weights(const SharedMatrix& sites, const SharedVector& q, const SharedMatrix& W, size_t ntarget) {
    if (q->dim() != sites->nrow() || W->nirrep() != 1 || W->nrow() != sites->nrow() ||
        static_cast<size_t>(W->ncol()) != ntarget)
        throw PSIEXCEPTION("Site integrals: the site weights must be a vector of N and an N x T matrix.");
}

SharedMatrix site_potentials(std::shared_ptr<BasisSet> basis, const SharedMatrix& sites,
                             const std::vector<SharedMatrix>& X) {
    check_site_batch(*basis, sites, X);
    if (sites->nrow() == 0 || X.empty()) return std::make_shared<Matrix>("Site potentials", sites->nrow(), X.size());
    return SiteField(basis, sites, 0).potentials(X);
}

std::vector<SharedMatrix> site_potential_matrices(std::shared_ptr<BasisSet> basis, const SharedMatrix& sites,
                                                  const SharedMatrix& Q) {
    check_site_batch(*basis, sites, {});
    check_charge_sets(sites, Q);
    const size_t nsite = sites->nrow();
    const size_t m = Q->ncol();
    const int nbf = basis->nbf();
    if (nsite == 0 || m == 0) {
        std::vector<SharedMatrix> V;
        for (size_t k = 0; k < m; ++k) V.push_back(std::make_shared<Matrix>("Site potential matrix", nbf, nbf));
        return V;
    }
    return SiteField(basis, sites, 0).matrices(Q);
}

SitePotentialDerivatives site_potential_derivatives(std::shared_ptr<BasisSet> basis, const SharedMatrix& sites,
                                                    const SharedMatrix& D, const std::vector<SharedMatrix>& P,
                                                    const SharedVector& q, const SharedMatrix& W) {
    check_site_batch(*basis, sites, P);
    check_site_batch(*basis, sites, {D});
    check_site_weights(sites, q, W, P.size());
    if (sites->nrow() == 0 || P.empty()) {
        const int natom = basis->molecule()->natom();
        SitePotentialDerivatives result;
        for (size_t t = 0; t < P.size(); ++t) {
            result.atoms.push_back(std::make_shared<Matrix>("Site potential gradient", natom, 3));
            result.sites.push_back(std::make_shared<Matrix>("Site potential gradient on sites", sites->nrow(), 3));
        }
        return result;
    }
    return SiteField(basis, sites, 1).derivatives(D, P, q, W);
}

}  // namespace psi
