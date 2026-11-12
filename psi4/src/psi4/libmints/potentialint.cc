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
#include "psi4/libmints/extern.h"
#include "psi4/libmints/integral.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/potential.h"
#include "psi4/libmints/vector.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libpsi4util/process.h"
#include "libint2/engine.h"

#include <algorithm>

namespace psi {

namespace {

/// Engines of the unit point charge integrals: inside a block of sites a thread holds one single-charge libint
/// engine per site; the buffers come in libint order.
struct NuclearEngines {
    std::shared_ptr<BasisSet> basis;
    libint2::Engine engine;
    size_t block;

    struct State {
        std::vector<libint2::Engine> engines;
        const libint2::Shell* sP;
        const libint2::Shell* sQ;
    };
    State make() const { return {std::vector<libint2::Engine>(block, engine), nullptr, nullptr}; }
    void set_sites(State& state, double** xyz, size_t first, size_t count) const {
        for (size_t b = 0; b < count; ++b) {
            const double* r = xyz[first + b];
            state.engines[b].set_params(
                std::vector<std::pair<double, std::array<double, 3>>>{{1.0, {r[0], r[1], r[2]}}});
        }
    }
    void set_pair(State& state, int P, int Q) const {
        state.sP = &basis->l2_shell(P);
        state.sQ = &basis->l2_shell(Q);
    }
    const libint2::Engine::target_ptr_vec& compute(State& state, size_t b) const {
        return state.engines[b].compute1(*state.sP, *state.sQ);
    }
};

/// site_pass with the unit point charge integrals of derivative order deriv.
template <typename Begin, typename Site, typename End, typename Flush>
void nuclear_site_pass(const std::shared_ptr<BasisSet>& basis, const SharedMatrix& sites, int deriv, Begin begin,
                       Site site, End end, Flush flush) {
    IntegralFactory factory(basis, basis, basis, basis);
    const std::vector<std::pair<int, int>> pairs = factory.ao_potential()->shellpairs();
    const NuclearEngines engines{
        basis, libint2::Engine(libint2::Operator::nuclear, basis->max_nprimitive(), basis->max_am(), deriv),
        std::min(kSiteBlock, static_cast<size_t>(sites->nrow()))};
    site_pass(basis, sites, pairs, engines, begin, site, end, flush);
}

}  // namespace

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

SharedMatrix site_potentials(std::shared_ptr<BasisSet> basis, const SharedMatrix& sites,
                             const std::vector<SharedMatrix>& X) {
    check_site_batch(*basis, sites, X);
    const size_t nsite = sites->nrow();
    const size_t m = X.size();
    auto phi = std::make_shared<Matrix>("Site potentials", nsite, m);
    if (nsite == 0 || m == 0) return phi;
    const int nthreads = Process::environment.get_n_threads();
    const size_t block = std::min(kSiteBlock, nsite);
    const size_t npair = ShellPairRange::max_size(*basis);
    // Per thread: the gathered blocks of the m densities and the potentials of the sites of the block.
    std::vector<std::vector<double>> Xg(nthreads, std::vector<double>(m * npair));
    std::vector<std::vector<double>> acc(nthreads, std::vector<double>(block * m, 0.0));
    double** phip = phi->pointer();

    nuclear_site_pass(
        basis, sites, 0,
        [&](int thread, const ShellPairRange& range) {
            for (size_t k = 0; k < m; ++k) range.gather(X[k]->pointer(), &Xg[thread][k * npair]);
        },
        [&](int thread, const ShellPairRange& range, size_t s, const libint2::Engine::target_ptr_vec& buffers) {
            double* row = &acc[thread][(s % block) * m];
            const double* gathered = Xg[thread].data();
            for (size_t k = 0; k < m; ++k) row[k] += block_dot(range.size(), gathered + k * npair, buffers[0]);
        },
        [](int, const ShellPairRange&) {},
        [&](int thread, size_t first, size_t count) {
            for (size_t b = 0; b < count; ++b)
                for (size_t k = 0; k < m; ++k) phip[first + b][k] += acc[thread][b * m + k];
            std::fill(acc[thread].begin(), acc[thread].end(), 0.0);
        });
    return phi;
}

std::vector<SharedMatrix> site_potential_matrices(std::shared_ptr<BasisSet> basis, const SharedMatrix& sites,
                                                  const SharedMatrix& Q) {
    check_site_batch(*basis, sites, {});
    const size_t nsite = sites->nrow();
    if (Q->nirrep() != 1 || static_cast<size_t>(Q->nrow()) != nsite)
        throw PSIEXCEPTION("Site integrals: the charge sets must be the columns of an N x m matrix.");
    const size_t m = Q->ncol();
    const int nbf = basis->nbf();
    std::vector<SharedMatrix> V;
    for (size_t k = 0; k < m; ++k) V.push_back(std::make_shared<Matrix>("Site potential matrix", nbf, nbf));
    if (nsite == 0 || m == 0) return V;
    double** xyz = sites->pointer();
    if (m == 1) {
        // One charge set: all sites in one engine, the integral is summed over the sites inside it.
        ExternalPotential field;
        for (size_t s = 0; s < nsite; ++s) field.addCharge(Q->get(s, 0), xyz[s][0], xyz[s][1], xyz[s][2]);
        V[0] = field.computePotentialMatrix(basis);
        V[0]->set_name("Site potential matrix");
        return V;
    }
    const int nthreads = Process::environment.get_n_threads();
    const size_t npair = ShellPairRange::max_size(*basis);
    // Per thread: the blocks of the m matrices for the current shell pair.
    std::vector<std::vector<double>> Vg(nthreads, std::vector<double>(m * npair));
    double** Qp = Q->pointer();

    nuclear_site_pass(
        basis, sites, 0,
        [&](int thread, const ShellPairRange&) { std::fill(Vg[thread].begin(), Vg[thread].end(), 0.0); },
        [&](int thread, const ShellPairRange& range, size_t s, const libint2::Engine::target_ptr_vec& buffers) {
            double* blocks = Vg[thread].data();
            for (size_t k = 0; k < m; ++k) block_axpy(range.size(), Qp[s][k], buffers[0], blocks + k * npair);
        },
        [&](int thread, const ShellPairRange& range) {
            for (size_t k = 0; k < m; ++k) range.scatter(&Vg[thread][k * npair], V[k]->pointer());
        },
        [](int, size_t, size_t) {});
    return V;
}

SitePotentialDerivatives site_potential_derivatives(std::shared_ptr<BasisSet> basis, const SharedMatrix& sites,
                                                    const SharedMatrix& D, const std::vector<SharedMatrix>& P,
                                                    const SharedVector& q, const SharedMatrix& W) {
    check_site_batch(*basis, sites, P);
    check_site_batch(*basis, sites, {D});
    const size_t nsite = sites->nrow();
    const size_t ntarget = P.size();
    if (static_cast<size_t>(q->dim()) != nsite || W->nirrep() != 1 || static_cast<size_t>(W->nrow()) != nsite ||
        static_cast<size_t>(W->ncol()) != ntarget)
        throw PSIEXCEPTION("Site integrals: the site weights must be a vector of N and an N x T matrix.");
    const int natom = basis->molecule()->natom();
    SitePotentialDerivatives result;
    for (size_t t = 0; t < ntarget; ++t) {
        result.atoms.push_back(std::make_shared<Matrix>("Site potential gradient", natom, 3));
        result.sites.push_back(std::make_shared<Matrix>("Site potential gradient on sites", nsite, 3));
    }
    if (nsite == 0 || ntarget == 0) return result;
    const int nthreads = Process::environment.get_n_threads();
    const size_t block = std::min(kSiteBlock, nsite);
    const size_t npair = ShellPairRange::max_size(*basis);
    // Per thread: the gathered blocks of D and of the targets, the bra and ket derivative buffers summed
    // over the sites of the block with the weights q, the atom and site accumulators of the targets.
    std::vector<std::vector<double>> Dg(nthreads, std::vector<double>(npair));
    std::vector<std::vector<double>> Pg(nthreads, std::vector<double>(ntarget * npair));
    std::vector<std::vector<double>> Bq(nthreads, std::vector<double>(6 * npair));
    std::vector<std::vector<double>> Ga(nthreads, std::vector<double>(ntarget * natom * 3, 0.0));
    std::vector<std::vector<double>> Gs(nthreads, std::vector<double>(ntarget * block * 3, 0.0));
    double* qp = q->pointer();
    double** Wp = W->pointer();

    nuclear_site_pass(
        basis, sites, 1,
        [&](int thread, const ShellPairRange& range) {
            range.gather(D->pointer(), Dg[thread].data());
            for (size_t t = 0; t < ntarget; ++t) range.gather(P[t]->pointer(), &Pg[thread][t * npair]);
            std::fill(Bq[thread].begin(), Bq[thread].end(), 0.0);
        },
        [&](int thread, const ShellPairRange& range, size_t s, const libint2::Engine::target_ptr_vec& buffers) {
            const int n = range.size();
            double* ga = Ga[thread].data();
            // Bra and ket centers: tr(D dJ_s) goes to the targets with the weights W[s][t];
            // q[s] dJ_s is summed over the sites of the block.
            double d_center[6];
            for (int k = 0; k < 6; ++k) {
                d_center[k] = block_dot(n, Dg[thread].data(), buffers[k]);
                const int atom = k < 3 ? range.cP : range.cQ;
                for (size_t t = 0; t < ntarget; ++t) ga[(t * natom + atom) * 3 + k % 3] += Wp[s][t] * d_center[k];
                block_axpy(n, qp[s], buffers[k], &Bq[thread][k * npair]);
            }
            // Site center: dJ_s/dr_s = -(dJ_s/dA + dJ_s/dB) (translational invariance) for the contraction
            // with D; the targets take the site buffers.
            double* gs = Gs[thread].data();
            for (int k = 0; k < 3; ++k) {
                const double d = -(d_center[k] + d_center[3 + k]);
                for (size_t t = 0; t < ntarget; ++t)
                    gs[(t * block + s % block) * 3 + k] +=
                        Wp[s][t] * d + qp[s] * block_dot(n, &Pg[thread][t * npair], buffers[6 + k]);
            }
        },
        [&](int thread, const ShellPairRange& range) {
            double* ga = Ga[thread].data();
            for (int k = 0; k < 6; ++k) {
                const int atom = k < 3 ? range.cP : range.cQ;
                for (size_t t = 0; t < ntarget; ++t)
                    ga[(t * natom + atom) * 3 + k % 3] +=
                        block_dot(range.size(), &Pg[thread][t * npair], &Bq[thread][k * npair]);
            }
        },
        [&](int thread, size_t first, size_t count) {
            for (size_t t = 0; t < ntarget; ++t) {
                double** sp = result.sites[t]->pointer();
                for (size_t b = 0; b < count; ++b)
                    for (int k = 0; k < 3; ++k) sp[first + b][k] += Gs[thread][(t * block + b) * 3 + k];
            }
            std::fill(Gs[thread].begin(), Gs[thread].end(), 0.0);
        });

    for (int thread = 0; thread < nthreads; ++thread)
        for (size_t t = 0; t < ntarget; ++t) {
            double** ap = result.atoms[t]->pointer();
            for (int A = 0; A < natom; ++A)
                for (int k = 0; k < 3; ++k) ap[A][k] += Ga[thread][(t * natom + A) * 3 + k];
        }
    return result;
}

}  // namespace psi
