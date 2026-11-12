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
#include "psi4/libmints/electricfield.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libmints/potentialint.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/process.h"
#include "psi4/libqt/qt.h"
#include <algorithm>
#include <vector>
#include "psi4/libciomr/libciomr.h"

#include <libint2/engine.h>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace psi;

ElectricFieldInt::ElectricFieldInt(std::vector<SphericalTransform>& spherical_transforms, std::shared_ptr<BasisSet> bs1,
                                   std::shared_ptr<BasisSet> bs2, int nderiv)
    : OneBodyAOInt(spherical_transforms, bs1, bs2, nderiv) {
    int max_am = std::max(basis1()->max_am(), basis2()->max_am());
    int max_nprim = std::max(basis1()->max_nprimitive(), basis2()->max_nprimitive());

    if (nderiv == 0) {
        engine0_ = std::make_unique<libint2::Engine>(libint2::Operator::nuclear, max_nprim, max_am, 1);
        set_chunks(9);
    } else {
        throw FeatureNotImplemented("LibMints", "ElectricFieldInts called with deriv > 0", __FILE__, __LINE__);
    }

    buffer_ = nullptr;
    buffers_.resize(nchunk_);
}

ElectricFieldInt::~ElectricFieldInt() { }

void ElectricFieldInt::set_origin(const Vector3 &origin) {
    set_chunks(9);
    engine0_->set_params(std::vector<std::pair<double, std::array<double,3>>>{{-1.0, {origin[0], origin[1], origin[2]}}});
}

void ElectricFieldInt::compute(std::vector<SharedMatrix> &result) {
    // Do not worry about zeroing out result
    int ns1 = bs1_->nshell();
    int ns2 = bs2_->nshell();
    const auto bs1_equiv_bs2 = (bs1_ == bs2_);

    if (9 != (size_t)nchunk_) {
        outfile->Printf("there should be 9 chunks in ElectricFieldInt::compute().  You should call set_origin first.");
        throw SanityCheckError("OneBodyInt::compute(result): result incorrect length.", __FILE__, __LINE__);
    }

    // Check the individual matrices, we can only handle nirrep() == 1
    for (int chunk = 0; chunk < result.size(); ++chunk) {
        const auto a = result[chunk];
        if (a->nirrep() != 1) {
            throw SanityCheckError("OneBodyInt::compute(result): one or more of the matrices given has symmetry.",
                                   __FILE__, __LINE__);
        }
    }

    for (const auto &pair : shellpairs_) {
        int p1 = pair.first;
        int p2 = pair.second;

        const auto &s1 = bs1_->l2_shell(p1);
        const auto &s2 = bs2_->l2_shell(p2);
        int ni = bs1_->shell(p1).nfunction();
        int nj = bs2_->shell(p2).nfunction();
        int i_offset = bs1_->shell_to_basis_function(p1);
        int j_offset = bs2_->shell_to_basis_function(p2);

        // Compute the shell
        compute_pair(s1, s2);

        // For each integral that we got put in its contribution
        for (int r = 6; r < nchunk_; ++r) {
            const double *location = buffers_[r];
            for (int p = 0; p < ni; ++p) {
                for (int q = 0; q < nj; ++q) {
                    result[r-6]->add(0, i_offset + p, j_offset + q, *location);
                    if (bs1_equiv_bs2 && p1 != p2) {
                        result[r-6]->add(0, j_offset + q, i_offset + p, *location);
                    }
                    location++;
                }
            }
        }
    }
}

Vector3 ElectricFieldInt::nuclear_contribution(const Vector3& origin, std::shared_ptr<Molecule> mol) {
    int natom = mol->natom();

    double Ex = 0.0;
    double Ey = 0.0;
    double Ez = 0.0;
    for (int i = 0; i < natom; ++i) {
        double x = origin[0] - mol->x(i);
        double y = origin[1] - mol->y(i);
        double z = origin[2] - mol->z(i);
        double r2 = x * x + y * y + z * z;
        double r = sqrt(r2);
        // This allows us to compute the field at the nuclei correctly
        if (r < 1.0E-8) continue;

        Ex += mol->Z(i) * x / (r * r2);
        Ey += mol->Z(i) * y / (r * r2);
        Ez += mol->Z(i) * z / (r * r2);
    }

    Vector3 result(Ex, Ey, Ez);

    return result;
}

namespace {

/// Runs pair(thread, P, Q, buffers) once per shell pair, pairs distributed over threads; each thread has
/// a first-derivative engine holding all sites. Buffers are ordered bra center, ket center, then sites:
/// the buffer of F_sk is buffers[3 * (2 + s) + k].
template <typename Pair>
void field_pass(const std::shared_ptr<BasisSet>& basis, const SharedMatrix& sites, Pair pair) {
    IntegralFactory factory(basis, basis, basis, basis);
    const std::vector<std::pair<int, int>> pairs = factory.electric_field()->shellpairs();
    const int nthreads = Process::environment.get_n_threads();
    std::vector<std::pair<double, std::array<double, 3>>> charges;
    for (int s = 0; s < sites->nrow(); ++s)
        charges.push_back({-1.0, {sites->get(s, 0), sites->get(s, 1), sites->get(s, 2)}});
    libint2::Engine engine(libint2::Operator::nuclear, basis->max_nprimitive(), basis->max_am(), 1);
    engine.set_params(charges);
    std::vector<libint2::Engine> engines(nthreads, engine);

#pragma omp parallel for schedule(dynamic) num_threads(nthreads)
    for (long int pq = 0; pq < static_cast<long int>(pairs.size()); ++pq) {
        int thread = 0;
#ifdef _OPENMP
        thread = omp_get_thread_num();
#endif
        const auto [P, Q] = pairs[pq];
        engines[thread].compute(basis->l2_shell(P), basis->l2_shell(Q));
        pair(thread, P, Q, engines[thread].results());
    }
}

}  // namespace

std::vector<SharedMatrix> psi::site_fields(std::shared_ptr<BasisSet> basis, const SharedMatrix& sites,
                                           const std::vector<SharedMatrix>& X) {
    check_site_batch(*basis, sites, X);
    const size_t nsite = sites->nrow();
    const size_t m = X.size();
    std::vector<SharedMatrix> fields;
    for (size_t k = 0; k < m; ++k) fields.push_back(std::make_shared<Matrix>("Site fields", nsite, 3));
    if (nsite == 0 || m == 0) return fields;
    const int nthreads = Process::environment.get_n_threads();
    const size_t npair = ShellPairRange::max_size(*basis);
    // Per thread: the gathered blocks of the m densities and the fields of the m densities.
    std::vector<std::vector<double>> Xg(nthreads, std::vector<double>(m * npair));
    std::vector<std::vector<double>> acc(nthreads, std::vector<double>(m * nsite * 3, 0.0));

    field_pass(basis, sites, [&](int thread, int P, int Q, const libint2::Engine::target_ptr_vec& buffers) {
        ShellPairRange range(*basis, P, Q);
        const int n = range.size();
        for (size_t k = 0; k < m; ++k) range.gather(X[k]->pointer(), &Xg[thread][k * npair]);
        for (size_t sk = 0; sk < 3 * nsite; ++sk)
            for (size_t k = 0; k < m; ++k)
                acc[thread][sk * m + k] += block_dot(n, &Xg[thread][k * npair], buffers[6 + sk]);
    });

    for (int thread = 0; thread < nthreads; ++thread)
        for (size_t k = 0; k < m; ++k)
            C_DAXPY(3 * nsite, 1.0, &acc[thread][k], m, fields[k]->pointer()[0], 1);
    return fields;
}

std::vector<SharedMatrix> psi::site_field_matrices(std::shared_ptr<BasisSet> basis, const SharedMatrix& sites,
                                                   const std::vector<SharedMatrix>& mu) {
    check_site_batch(*basis, sites, {});
    const size_t nsite = sites->nrow();
    const size_t m = mu.size();
    for (const auto& dipoles : mu)
        if (dipoles->nirrep() != 1 || static_cast<size_t>(dipoles->nrow()) != nsite || dipoles->ncol() != 3)
            throw PSIEXCEPTION("Site integrals: every dipole set must be an N x 3 matrix.");
    const int nbf = basis->nbf();
    std::vector<SharedMatrix> V;
    for (size_t k = 0; k < m; ++k) V.push_back(std::make_shared<Matrix>("Site field matrix", nbf, nbf));
    if (nsite == 0 || m == 0) return V;
    const int nthreads = Process::environment.get_n_threads();
    const size_t npair = ShellPairRange::max_size(*basis);
    // Per thread: the blocks of the m matrices for the current shell pair.
    std::vector<std::vector<double>> Vg(nthreads, std::vector<double>(m * npair));

    field_pass(basis, sites, [&](int thread, int P, int Q, const libint2::Engine::target_ptr_vec& buffers) {
        ShellPairRange range(*basis, P, Q);
        const int n = range.size();
        std::fill(Vg[thread].begin(), Vg[thread].end(), 0.0);
        for (size_t sk = 0; sk < 3 * nsite; ++sk)
            for (size_t k = 0; k < m; ++k)
                block_axpy(n, mu[k]->pointer()[0][sk], buffers[6 + sk], &Vg[thread][k * npair]);
        for (size_t k = 0; k < m; ++k) range.scatter(&Vg[thread][k * npair], V[k]->pointer());
    });
    return V;
}

