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

#include "psi4/libmints/multipolepotential.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libmints/integral.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/potentialint.h"
#include "psi4/libmints/vector3.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libpsi4util/process.h"

#include <algorithm>
#include <string>
#include <vector>

#include <libint2/shell.h>
#include <libint2/boys.h>

using namespace psi;
using namespace mdintegrals;

MultipolePotentialInt::MultipolePotentialInt(std::vector<SphericalTransform>& spherical_transforms,
                                             std::shared_ptr<BasisSet> bs1, std::shared_ptr<BasisSet> bs2, int order,
                                             int deriv)
    : OneBodyAOInt(spherical_transforms, bs1, bs2, deriv), MDHelper(bs1->max_am(), bs2->max_am()), order_(order) {
    int maxnao1 = INT_NCART(maxam1_);
    int maxnao2 = INT_NCART(maxam2_);

    if (deriv > 0) {
        throw FeatureNotImplemented("LibMints", "MultipolePotentialInts called with deriv > 0", __FILE__, __LINE__);
    }

    // pre-allocate R matrix
    int am = maxam1_ + maxam2_;
    int rdim1 = am + order_ + 1;
    int rdim2 = rdim1 * rdim1 * rdim1;
    R = std::vector<double>(rdim1 * rdim2);

    // set up Boys function evaluator
    fm_eval_ = libint2::FmEval_Chebyshev7<double>::instance(am + order_);

    comps_der_ = std::vector<std::vector<std::array<int, 3>>>(order_ + 1);
    for (int d = 0; d < order_ + 1; ++d) {
        comps_der_[d] = generate_am_components_cca(d);
    }
    int nchunks = cumulative_cart_dim(order_);
    buffer_ = new double[nchunks * maxnao1 * maxnao2];
    set_chunks(nchunks);
    buffers_.resize(nchunk_);
}

MultipolePotentialInt::~MultipolePotentialInt() { delete[] buffer_; }

void MultipolePotentialInt::compute_pair(const libint2::Shell& s1, const libint2::Shell& s2) {
    double Cx = origin_[0];
    double Cy = origin_[1];
    double Cz = origin_[2];
    Point C{Cx, Cy, Cz};

    int am1 = s1.contr[0].l;
    int am2 = s2.contr[0].l;
    int am = am1 + am2;

    const auto& comps_am1 = am_comps_[am1];
    const auto& comps_am2 = am_comps_[am2];

    auto A = s1.O;
    auto B = s2.O;
    int nprim1 = s1.nprim();
    int nprim2 = s2.nprim();

    // output buffer dimensions
    int dim1 = INT_NCART(am1);
    int dim2 = INT_NCART(am2);
    int size = dim1 * dim2;
    memset(buffer_, 0, nchunk_ * size * sizeof(double));

    // R matrix dimensions
    int r_am = am + order_;
    int rdim1 = r_am + 1;

    // E matrix dimensions
    int edim2 = am2 + 1;
    int edim3 = am1 + am2 + 2;

    int ao12 = 0;
    for (int p1 = 0; p1 < nprim1; ++p1) {
        double a = s1.alpha[p1];
        double ca = s1.contr[0].coeff[p1];
        for (int p2 = 0; p2 < nprim2; ++p2) {
            double b = s2.alpha[p2];
            double cb = s2.contr[0].coeff[p2];

            double p = a + b;
            Point P{(a * A[0] + b * B[0]) / p, (a * A[1] + b * B[1]) / p, (a * A[2] + b * B[2]) / p};
            double prefac = 2.0 * M_PI * ca * cb / p;

            fill_E_matrix(am1, am2, P, A, B, a, b, Ex, Ey, Ez);
            fill_R_matrix(r_am, p, P, C, R, fm_eval_);

            int der_count = 0;
            double sign_prefac = prefac;
            // loop over 1/R derivatives
            for (int der = 0; der < order_ + 1; ++der) {
                const auto& comps = comps_der_[der];
                // loop over Cartesian components of the derivative
                // TODO: use structured bindings again once C++17 issues
                // with l2 are sorted out
                for (const auto& comp_der : comps) {
                    const auto ex = comp_der[0];
                    const auto ey = comp_der[1];
                    const auto ez = comp_der[2];
                    ao12 = 0;
                    for (const auto& comp_am1 : comps_am1) {
                        const auto l1 = comp_am1[0];
                        const auto m1 = comp_am1[1];
                        const auto n1 = comp_am1[2];
                        for (const auto& comp_am2 : comps_am2) {
                            const auto l2 = comp_am2[0];
                            const auto m2 = comp_am2[1];
                            const auto n2 = comp_am2[2];
                            double val = 0.0;
                            int maxt = l1 + l2;
                            int maxu = m1 + m2;
                            int maxv = n1 + n2;
                            // first two indices are already known, so avoid
                            // re-computing the entire address_3d
                            const double* Ex_p = &Ex.data()[edim3 * (l2 + edim2 * l1)];
                            const double* Ey_p = &Ey.data()[edim3 * (m2 + edim2 * m1)];
                            const double* Ez_p = &Ez.data()[edim3 * (n2 + edim2 * n1)];
                            for (int t = 0; t <= maxt; ++t) {
                                for (int u = 0; u <= maxu; ++u) {
                                    for (int v = 0; v <= maxv; ++v) {
                                        // eq 9.9.32 (using eq 9.9.27)
                                        val += Ex_p[t] * Ey_p[u] * Ez_p[v] *
                                               R[address_3d(t + ex, u + ey, v + ez, rdim1, rdim1)];
                                    }
                                }
                            }
                            buffer_[ao12 + size * der_count] += sign_prefac * val;
                            ++ao12;
                        }
                    }
                    der_count++;
                }
                // sign = (-1)^der
                sign_prefac *= -1.0;
            }
        }
    }
    pure_transform(s1, s2, cumulative_cart_dim(order_));
    for (int chunk = 0; chunk < cumulative_cart_dim(order_); ++chunk) {
        buffers_[chunk] = buffer_ + chunk * s1.size() * s2.size();
    }
}

namespace {

/// Engines of the multipole potential integrals of the orders 0 .. order: one integral object per thread
/// with the site as its origin; the buffers are the Cartesian components in cumulative order.
struct MultipoleEngines {
    std::shared_ptr<BasisSet> basis;
    int order;

    // The integral object refers to the spherical transforms of its factory.
    struct State {
        std::shared_ptr<IntegralFactory> factory;
        std::shared_ptr<OneBodyAOInt> ints;
        double** xyz;
        size_t first;
        int P, Q;
    };
    State make() const {
        auto factory = std::make_shared<IntegralFactory>(basis, basis, basis, basis);
        return {factory, factory->ao_multipole_potential(order), nullptr, 0, 0, 0};
    }
    void set_sites(State& state, double** xyz, size_t first, size_t) const {
        state.xyz = xyz;
        state.first = first;
    }
    void set_pair(State& state, int P, int Q) const {
        state.P = P;
        state.Q = Q;
    }
    const std::vector<const double*>& compute(State& state, size_t b) const {
        const double* r = state.xyz[state.first + b];
        state.ints->set_origin(Vector3(r[0], r[1], r[2]));
        state.ints->compute_shell(state.P, state.Q);
        return state.ints->buffers();
    }
};

}  // namespace

SharedMatrix psi::site_multipole_matrix(std::shared_ptr<BasisSet> basis, const SharedMatrix& sites, int order,
                                        const SharedMatrix& W) {
    check_site_batch(*basis, sites, {});
    const int nsite = sites->nrow();
    const int ncomp = cumulative_cart_dim(order);
    if (W->nirrep() != 1 || W->nrow() != nsite || W->ncol() != ncomp)
        throw PSIEXCEPTION("Site integrals: the multipole weights must be an N x " + std::to_string(ncomp) +
                           " matrix for the order " + std::to_string(order) + ".");
    const int nbf = basis->nbf();
    auto V = std::make_shared<Matrix>("Site multipole potential matrix", nbf, nbf);

    // Sites with a nonzero row of W: indices, rows, coordinates.
    std::vector<const double*> weights;
    std::vector<int> active;
    for (int s = 0; s < nsite; ++s) {
        const double* w = W->pointer()[s];
        if (std::any_of(w, w + ncomp, [](double value) { return value != 0.0; })) {
            active.push_back(s);
            weights.push_back(w);
        }
    }
    if (active.empty()) return V;
    auto active_sites = std::make_shared<Matrix>("Sites with a weight", active.size(), 3);
    for (size_t a = 0; a < active.size(); ++a)
        std::copy(sites->pointer()[active[a]], sites->pointer()[active[a]] + 3, active_sites->pointer()[a]);

    const int nthreads = Process::environment.get_n_threads();
    IntegralFactory factory(basis, basis, basis, basis);
    const SiteWorkList work =
        SiteWorkList::whole(factory.ao_multipole_potential(order)->shellpairs(), active_sites->nrow());
    // Vg[thread]: block of V for the current shell pair, V_ab += sum_c w[s][c] * buffer_c[ab].
    std::vector<std::vector<double>> Vg(nthreads, std::vector<double>(ShellPairRange::max_size(*basis)));
    double** Vp = V->pointer();

    site_pass(
        basis, active_sites, work, MultipoleEngines{basis, order},
        [&](int thread, const ShellPairRange& range) {
            std::fill(Vg[thread].begin(), Vg[thread].begin() + range.size(), 0.0);
        },
        [&](int thread, const ShellPairRange& range, size_t s, const std::vector<const double*>& buffers) {
            for (int c = 0; c < ncomp; ++c)
                if (weights[s][c] != 0.0) block_axpy(range.size(), weights[s][c], buffers[c], Vg[thread].data());
        },
        [&](int thread, const ShellPairRange& range) { range.scatter(Vg[thread].data(), Vp); },
        [](int, size_t, size_t) {});
    return V;
}