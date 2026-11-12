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
#pragma once

#include <algorithm>
#include <cstddef>
#include <memory>
#include <numeric>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "psi4/libmints/basisset.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/typedefs.h"
#include "psi4/libpsi4util/process.h"
#include "psi4/pragma.h"

namespace psi {

/**
 * Integrals of a unit point charge at each site s of a set (N x 3, bohr), resolved by site:
 *     J_s[p][q] = (p| -1/|r - r_s| |q).
 * Every function below is one pass over (shell pair, site) for its whole batch.
 */

/// Function ranges and centers of a shell pair with the transfers between its block and square matrices.
struct ShellPairRange {
    int oP, nP, cP, oQ, nQ, cQ;
    bool diagonal;
    ShellPairRange(const BasisSet& basis, int P, int Q);
    int size() const { return nP * nQ; }
    /// out[pq] = M[p][q] + M[q][p] for an off-diagonal pair, M[p][q] for a diagonal one.
    void gather(double** M, double* out) const {
        for (int p = 0, pq = 0; p < nP; ++p)
            for (int q = 0; q < nQ; ++q, ++pq)
                out[pq] = diagonal ? M[oP + p][oQ + q] : M[oP + p][oQ + q] + M[oQ + q][oP + p];
    }
    /// out[pq] = scale M[p][q].
    void gather_block(double** M, double scale, double* out) const {
        for (int p = 0, pq = 0; p < nP; ++p)
            for (int q = 0; q < nQ; ++q, ++pq) out[pq] = scale * M[oP + p][oQ + q];
    }
    /// out[pq] = M[q][p].
    void gather_transposed(double** M, double* out) const {
        for (int p = 0, pq = 0; p < nP; ++p)
            for (int q = 0; q < nQ; ++q, ++pq) out[pq] = M[oQ + q][oP + p];
    }
    /// M[p][q] += in[pq] and, for an off-diagonal pair, M[q][p] += in[pq].
    void scatter(const double* in, double** M) const {
        for (int p = 0, pq = 0; p < nP; ++p)
            for (int q = 0; q < nQ; ++q, ++pq) {
                M[oP + p][oQ + q] += in[pq];
                if (!diagonal) M[oQ + q][oP + p] += in[pq];
            }
    }
    /// Largest block of any shell pair of the basis.
    static size_t max_size(const BasisSet& basis);
};

/// sum_i a[i] b[i] over a shell-pair block.
inline double block_dot(int n, const double* a, const double* b) {
    double sum = 0.0;
    for (int i = 0; i < n; ++i) sum += a[i] * b[i];
    return sum;
}

/// y[i] += alpha x[i] over a shell-pair block.
inline void block_axpy(int n, double alpha, const double* x, double* y) {
    for (int i = 0; i < n; ++i) y[i] += alpha * x[i];
}

/// Number of sites of one block of the site-resolved passes.
constexpr size_t kSiteBlock = 32;

/// Loop nest of the site-resolved passes over the shell pairs `pairs` of the basis. The sites are taken in
/// blocks; the shell pairs are dealt to the threads once, by decreasing cost (primitives x functions) to the
/// least loaded thread: a pair belongs to the same thread in every block, so a thread moves to the next block
/// when its share is done and the matrix block of a pair is written by one thread only.
/// The integral engine is given by `engines`:
///     state = engines.make()                        the engines of a thread, made inside the parallel region
///     engines.set_sites(state, xyz, first, count)   prepares them for the block of sites [first, first + count)
///     engines.set_pair(state, P, Q)                 once per shell pair and block, before its sites
///     engines.compute(state, b)                     buffers of that shell pair for the site first + b
/// and the contractions by
///     begin(thread, range)              once per shell pair and block
///     site(thread, range, s, buffers)   integrals of the pair for the site s
///     end(thread, range)                after the sites of the block
///     flush(thread, first, count)       one thread at a time, after the share of the thread in the block
///                                       of sites [first, first + count)
template <typename Engines, typename Begin, typename Site, typename End, typename Flush>
void site_pass(const std::shared_ptr<BasisSet>& basis, const SharedMatrix& sites,
               const std::vector<std::pair<int, int>>& pairs, const Engines& engines, Begin begin, Site site, End end,
               Flush flush) {
    const int nthreads = Process::environment.get_n_threads();
    const size_t nsite = sites->nrow();
    const size_t block = std::min(kSiteBlock, nsite);
    double** xyz = sites->pointer();

    auto cost = [&basis](const std::pair<int, int>& pair) {
        const auto& sP = basis->shell(pair.first);
        const auto& sQ = basis->shell(pair.second);
        return static_cast<double>(sP.nprimitive()) * sQ.nprimitive() * sP.nfunction() * sQ.nfunction();
    };
    std::vector<size_t> order(pairs.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(),
                     [&](size_t a, size_t b) { return cost(pairs[a]) > cost(pairs[b]); });
    std::vector<std::vector<std::pair<int, int>>> share(nthreads);
    std::vector<double> load(nthreads, 0.0);
    for (size_t index : order) {
        const size_t thread = std::min_element(load.begin(), load.end()) - load.begin();
        share[thread].push_back(pairs[index]);
        load[thread] += cost(pairs[index]);
    }

#pragma omp parallel num_threads(nthreads)
    {
        int thread = 0;
        int team = 1;
#ifdef _OPENMP
        thread = omp_get_thread_num();
        team = omp_get_num_threads();
#endif
        auto mine = engines.make();
        for (size_t first = 0; first < nsite; first += block) {
            const size_t count = std::min(block, nsite - first);
            engines.set_sites(mine, xyz, first, count);
            // The shares thread, thread + team, ...: all of them when the team is smaller than nthreads.
            for (int mine_share = thread; mine_share < nthreads; mine_share += team) {
                for (const auto& [P, Q] : share[mine_share]) {
                    const ShellPairRange range(*basis, P, Q);
                    engines.set_pair(mine, P, Q);
                    begin(thread, range);
                    for (size_t b = 0; b < count; ++b) site(thread, range, first + b, engines.compute(mine, b));
                    end(thread, range);
                }
            }
#pragma omp critical(site_pass_flush)
            flush(thread, first, count);
        }
    }
}

/// Throws unless sites is N x 3 and every matrix of X is at least nbf x nbf, all without symmetry;
/// the passes read the leading nbf x nbf block of a density.
void check_site_batch(const BasisSet& basis, const SharedMatrix& sites, const std::vector<SharedMatrix>& X);

/// phi[s][m] = tr(X_m J_s), the electronic potential of the densities X_m at the sites (N x m).
PSI_API SharedMatrix site_potentials(std::shared_ptr<BasisSet> basis, const SharedMatrix& sites,
                                     const std::vector<SharedMatrix>& X);

/// V_m = sum_s Q[s][m] J_s for the charge sets given as the columns of Q (N x m). One charge set (m = 1)
/// is summed over the sites inside the integral engine (ExternalPotential::computePotentialMatrix);
/// several sets take the site-resolved pass.
PSI_API std::vector<SharedMatrix> site_potential_matrices(std::shared_ptr<BasisSet> basis, const SharedMatrix& sites,
                                                          const SharedMatrix& Q);

/// Nuclear derivatives of the site integrals contracted for T targets; the columns of W (N x T) are the
/// site weights of D, q (N) the site weights of the target densities P_t:
///     atoms[t][A][x] = sum_s ( W[s][t] tr(D dJ_s/dR_Ax) + q[s] tr(P_t dJ_s/dR_Ax) )      (natom x 3)
///     sites[t][s][x] =         W[s][t] tr(D dJ_s/dr_sx) + q[s] tr(P_t dJ_s/dr_sx)        (N x 3)
struct SitePotentialDerivatives {
    std::vector<SharedMatrix> atoms;
    std::vector<SharedMatrix> sites;
};
PSI_API SitePotentialDerivatives site_potential_derivatives(std::shared_ptr<BasisSet> basis, const SharedMatrix& sites,
                                                            const SharedMatrix& D, const std::vector<SharedMatrix>& P,
                                                            const SharedVector& q, const SharedMatrix& W);

}  // namespace psi
