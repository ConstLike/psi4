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

/// @file reks_miniblob_test.cc
/// @brief Standalone unit-test driver over synthetic v4 catalog mini-blobs. Blobs are
/// authored by reks_miniblob_author.py; each mode points PSIDATADIR at an isolated
/// sandbox so the installed catalog is untouched.
///
///   reks_miniblob_test w2a  <data_root>   width-3 single geminal: weights + derivs
///   reks_miniblob_test w2b  <data_root>   mixed-width (4,5)=2+3: window decode, DOF
///                                         table, per-(g,comp) derivs, mixed derivs
///   reks_miniblob_test w2c  <data_root>   gradient-mirror asserts on blobs (a)+(b)
///   reks_miniblob_test w2d  <data_root>   sa_default_names consumer + legacy fallback
///   reks_miniblob_test caps <data_root>   corrupt-blob probes: each must throw (or load
///                                         cleanly on the LOADS token)
///   reks_miniblob_test relabel <root>     descending-occupation FON-crossing relabel
///                                         (pure helper; root ignored)
///   reks_miniblob_test simplex <root>     simplex_vertices/centroid/project primitives
///                                         (pure helper; root ignored)

#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_studio_eval.h"
#include "reks_grad_arch.h"
#include "reks_math.h"
#include "reks_simplex.h"

#include "psi4/psi4-dec.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libpsi4util/process.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

// Process-global sinks normally defined by the psi4 python module TU (src/core.cc);
// this standalone driver links the static module libraries, so it provides them.
namespace psi {
char* psi_file_prefix = nullptr;
std::string outfile_name;
std::string restart_id;
std::shared_ptr<PsiOutStream> outfile;
}  // namespace psi

namespace {

using namespace psi;
using namespace psi::reks::studio;

// Assertion accumulator: tracks the worst deviation per tolerance class and flips
// the failure flag on the first out-of-tolerance assert.
struct Gate {
    bool ok = true;
    double max_dev_tight = 0.0;  // 1e-12 class (analytic / mirror identities)
    double max_dev_fd = 0.0;     // finite-difference class

    void near(const char* what, double got, double ref, double tol, double* bucket) {
        const double dev = std::fabs(got - ref);
        if (bucket) *bucket = std::max(*bucket, dev);
        if (dev > tol) {
            ok = false;
            std::printf("FAIL  %-46s got=% .17e ref=% .17e dev=%.3e tol=%.0e\n",
                        what, got, ref, dev, tol);
        } else {
            std::printf("ok    %-46s dev=%.3e (tol %.0e)\n", what, dev, tol);
        }
    }
    void tight(const char* what, double got, double ref, double tol = 1e-12) {
        near(what, got, ref, tol, &max_dev_tight);
    }
    void fd(const char* what, double got, double ref, double tol) {
        near(what, got, ref, tol, &max_dev_fd);
    }
    void truth(const char* what, bool cond) {
        if (!cond) {
            ok = false;
            std::printf("FAIL  %s\n", what);
        } else {
            std::printf("ok    %s\n", what);
        }
    }
    int finish(const char* mode) {
        std::printf("%s: %s  max_dev_analytic=%.3e max_dev_fd=%.3e\n", mode,
                    ok ? "PASS" : "FAIL", max_dev_tight, max_dev_fd);
        return ok ? 0 : 1;
    }
};

// FONSnapshot over per-geminal free variables x[g]: widths[g] is geminal g's width and
// x[g] its widths[g]-1 free occupations; the last one closes sum_c n[g][c] = 2.
FONSnapshot make_fons(const std::vector<std::vector<double>>& x,
                      const std::vector<int>& widths) {
    FONSnapshot f;
    f.layers[0].resize(widths.size());
    for (size_t g = 0; g < widths.size(); ++g) {
        double sum = 0.0;
        for (int c = 0; c < widths[g] - 1; ++c) {
            f.layers[0][g].n[c] = x[g][c];
            sum += x[g][c];
        }
        f.layers[0][g].n[widths[g] - 1] = 2.0 - sum;
    }
    return f;
}

double eval_C0(const Cassette& cass, const std::vector<std::vector<double>>& x,
               const std::vector<int>& widths) {
    std::vector<double> C;
    cass.compute_C_L(0, make_fons(x, widths), C);
    return C[0];
}

// Central finite differences of C_0 over the free variable (g, comp).
double fd1(const Cassette& cass, std::vector<std::vector<double>> x,
           const std::vector<int>& widths, int g, int comp, double h) {
    x[g][comp] += h;
    const double cp = eval_C0(cass, x, widths);
    x[g][comp] -= 2.0 * h;
    const double cm = eval_C0(cass, x, widths);
    return (cp - cm) / (2.0 * h);
}
double fd2(const Cassette& cass, std::vector<std::vector<double>> x,
           const std::vector<int>& widths, int g, int comp, double h) {
    const double c0 = eval_C0(cass, x, widths);
    x[g][comp] += h;
    const double cp = eval_C0(cass, x, widths);
    x[g][comp] -= 2.0 * h;
    const double cm = eval_C0(cass, x, widths);
    return (cp - 2.0 * c0 + cm) / (h * h);
}
double fd_mixed(const Cassette& cass, std::vector<std::vector<double>> x,
                const std::vector<int>& widths, int gi, int ci, int gj, int cj, double h) {
    auto at = [&](double di, double dj) {
        auto y = x;
        y[gi][ci] += di;
        y[gj][cj] += dj;
        return eval_C0(cass, y, widths);
    };
    return (at(h, h) - at(h, -h) - at(-h, h) + at(-h, -h)) / (4.0 * h * h);
}

// dC_0/dx_(g,comp) through the grad-side kernels, the mirror of the eval-side jet path.
// A weight row (key K=0, cell p=L) stores C_L = sum_terms coeff * prod_k fac_k, so
//   dC_L/dx = sum_terms coeff * d(prod_k fac_k)/dx      (grad_fon_product_deriv)
// Precondition: these blobs carry the single cell L=0, so the sum over cells is dC_0.
double grad_mirror_dC0(const Catalog& cat, const Cassette& cass, const FONSnapshot& fons,
                       int g, int comp) {
    const BlockRow* row = find_block(cat.weight_elems(cat.base),
                                     cat.data->n_weight_elems, 0, -1);
    if (!row) return 0.0;
    const BlockPools bp = cat.block_pools(cat.base);
    const int width = cass.geminal_width(g);
    double d = 0.0;
    for (int c = 0; c < row->cell_n; ++c) {
        const Cell cell = load_cell(bp, row->cell_off + c);
        for (int t = 0; t < cell.term_n; ++t) {
            const Term tm = load_term(bp, cell.term_off + t);
            d += tm.coeff * grad::grad_fon_product_deriv(
                                bp.fon_pool, bp.fon_slot_pool, bp.fon_idx, bp.fon_slot_idx,
                                tm.fon_off, tm.fon_n, /*gen=*/0, g, comp, width, fons,
                                &::psi::reks::f_interp, &::psi::reks::df_interp);
        }
    }
    return d;
}

// Per-factor identity: grad-side factor value/derivative == eval-side FacJet (v, d1)
// for every factor of the weight row and every DOF. Returns the max |grad - jet|.
double mirror_factor_max_dev(const Catalog& cat, const Cassette& cass,
                             const FONSnapshot& fons) {
    const BlockRow* row = find_block(cat.weight_elems(cat.base),
                                     cat.data->n_weight_elems, 0, -1);
    const BlockPools bp = cat.block_pools(cat.base);
    DerivCtx ctx{&::psi::reks::f_interp, &::psi::reks::df_interp, &::psi::reks::d2f_interp,
                 cass.geminal_widths_ptr()};
    double max_dev = 0.0;
    for (int c = 0; c < row->cell_n; ++c) {
        const Cell cell = load_cell(bp, row->cell_off + c);
        for (int t = 0; t < cell.term_n; ++t) {
            const Term tm = load_term(bp, cell.term_off + t);
            for (int k = 0; k < tm.fon_n; ++k) {
                const FonFactor& f = bp.fon_pool[bp.fon_idx[tm.fon_off + k]];
                const double v_grad = grad::fon_factor_value(f, bp.fon_slot_pool,
                                                             bp.fon_slot_idx, fons,
                                                             &::psi::reks::f_interp);
                for (const FonDof& dof : cass.fon_dofs_gen(0)) {
                    const int width = cass.geminal_width(dof.g);
                    const double d_grad = grad::grad_fon_factor_deriv(
                        f, bp.fon_slot_pool, bp.fon_slot_idx, 0, dof.g, dof.comp, width,
                        fons, &::psi::reks::f_interp, &::psi::reks::df_interp);
                    const FacJet j = fon_factor_jet(f, bp.fon_slot_pool, bp.fon_slot_idx,
                                                    fons, 0, dof.g, dof.comp, ctx);
                    max_dev = std::max(max_dev, std::fabs(v_grad - j.v));
                    max_dev = std::max(max_dev, std::fabs(d_grad - j.d1));
                }
            }
        }
    }
    return max_dev;
}

// w2a: width-3 single geminal (2,3) u3.
// C_0(n) = c1*n2 + c2*f(n0*n1); free vars x0=n0, x1=n1; dependent n2 = 2-x0-x1.
constexpr double kC1 = 0.5, kC2 = 1.0;
constexpr double kN0 = 1.2, kN1 = 0.5;  // n2 = 0.3, n0*n1 = 0.6

int run_w2a(const std::string& root) {
    Gate gate;
    Process::environment.set_datadir(root + "/w2a");
    Catalog cat = make_catalog(2, 3, 0, {3});
    Cassette cass = make_cassette(cat, {0}, {1.0}, CassetteRole::SA);

    // Structure: window decode + DOF table of the width-3 geminal.
    gate.truth("n_geminals == 1", cat.data->n_geminals == 1);
    gate.truth("geminal_width(0) == 3", cass.geminal_width(0) == 3);
    gate.truth("n_orbitals_per_geminal == 3", cass.n_orbitals_per_geminal() == 3);
    const IntSpan span = cass.geminal_orbital_span(0);
    gate.truth("orbital span == [0,1,2]",
               span.size() == 3 && span[0] == 0 && span[1] == 1 && span[2] == 2);
    gate.truth("n_fon_dofs(0) == 2 (width-1)", cass.n_fon_dofs(0) == 2);
    const auto& dofs = cass.fon_dofs_gen(0);
    gate.truth("fon_dofs == {(0,0),(0,1)}",
               dofs.size() == 2 && dofs[0].g == 0 && dofs[0].comp == 0 &&
                   dofs[1].g == 0 && dofs[1].comp == 1);

    ::psi::reks::delta_interp = 0.4;
    const std::vector<int> widths{3};
    const std::vector<std::vector<double>> x{{kN0, kN1}};
    const FONSnapshot fons = make_fons(x, widths);
    const double n2 = 2.0 - kN0 - kN1;
    const double P = kN0 * kN1;

    // (1) VALUE: occ_idx=2 read + Finterp window over the width-3 geminal.
    std::vector<double> C;
    cass.compute_C_L(0, fons, C);
    gate.tight("C_0 == c1*n2 + c2*f(n0*n1)", C[0], kC1 * n2 + kC2 * ::psi::reks::f_interp(P));

    // (2) DERIV: fon_slot_dof_deriv(width=3) + product-rule window, both free vars.
    // Closed forms with dn2/dx_c = -1 and P bilinear (dP/dx_0 = n1, dP/dx_1 = n0,
    // d2P/dx_c^2 = 0):
    //   dC_0/dx_c    = -c1 + c2*f'(P)*dP/dx_c
    //   d2C_0/dx_c^2 = c2*f''(P)*(dP/dx_c)^2
    const double df = ::psi::reks::df_interp(P);
    const double d2f = ::psi::reks::d2f_interp(P);
    const double ref_d[2] = {-kC1 + kC2 * df * kN1, -kC1 + kC2 * df * kN0};
    const double ref_d2[2] = {kC2 * d2f * kN1 * kN1, kC2 * d2f * kN0 * kN0};
    for (int comp = 0; comp < 2; ++comp) {
        std::vector<double> dC, d2C;
        cass.compute_weight_derivs(0, 0, 0, comp, fons, dC, d2C);
        char what[96];
        std::snprintf(what, sizeof(what), "dC/dx%d == analytic", comp);
        gate.tight(what, dC[0], ref_d[comp]);
        std::snprintf(what, sizeof(what), "d2C/dx%d^2 == analytic", comp);
        gate.tight(what, d2C[0], ref_d2[comp]);
        // (3) FD cross-check: dependent-occupation constraint honored end to end.
        std::snprintf(what, sizeof(what), "dC/dx%d == FD(h=1e-6)", comp);
        gate.fd(what, dC[0], fd1(cass, x, widths, 0, comp, 1e-6), 1e-6);
        std::snprintf(what, sizeof(what), "d2C/dx%d^2 == FD2(h=1e-4)", comp);
        gate.fd(what, d2C[0], fd2(cass, x, widths, 0, comp, 1e-4), 1e-5);
    }
    return gate.finish("w2a");
}

// w2b: mixed-width (4,5) = 2+3.
// C_0 = a1*p0*q2 + a2*sqrt(p0*p1) + a3*f(q0*q1*q2); p = geminal 0, q = geminal 1.
constexpr double kA1 = 0.7, kA2 = 1.3, kA3 = 0.9;
constexpr double kP0 = 1.2;              // p1 = 0.8
constexpr double kQ0 = 0.9, kQ1 = 0.7;   // q2 = 0.4

int run_w2b(const std::string& root) {
    Gate gate;
    Process::environment.set_datadir(root + "/w2b");
    Catalog cat = make_catalog(4, 5, 0, {2, 3});
    Cassette cass = make_cassette(cat, {0}, {1.0}, CassetteRole::SA);

    // Structure: per-geminal window decode (orb_off/orb_n) + the per-geminal DOF table
    // (n_fon_dofs = sum(w-1)).
    gate.truth("n_geminals == 2", cat.data->n_geminals == 2);
    gate.truth("geminal_widths == {2,3}",
               cass.geminal_width(0) == 2 && cass.geminal_width(1) == 3);
    gate.truth("n_orbitals_per_geminal == max width == 3", cass.n_orbitals_per_geminal() == 3);
    const GeminalTemplate* tpl = cass.geminal_templates();
    gate.truth("template windows {0,2} and {2,3}",
               tpl[0].orb_off == 0 && tpl[0].orb_n == 2 && tpl[1].orb_off == 2 &&
                   tpl[1].orb_n == 3);
    const IntSpan s0 = cass.geminal_orbital_span(0);
    const IntSpan s1 = cass.geminal_orbital_span(1);
    gate.truth("span(0) == [0,1]", s0.size() == 2 && s0[0] == 0 && s0[1] == 1);
    gate.truth("span(1) == [2,3,4]",
               s1.size() == 3 && s1[0] == 2 && s1[1] == 3 && s1[2] == 4);
    gate.truth("n_active_geminals == 2", cass.n_active_geminals() == 2);
    gate.truth("n_fon_dofs(0) == 3 == sum(w-1)", cass.n_fon_dofs(0) == 3);
    const auto& dofs = cass.fon_dofs_gen(0);
    gate.truth("fon_dofs == {(0,0),(1,0),(1,1)}",
               dofs.size() == 3 && dofs[0].g == 0 && dofs[0].comp == 0 && dofs[1].g == 1 &&
                   dofs[1].comp == 0 && dofs[2].g == 1 && dofs[2].comp == 1);

    ::psi::reks::delta_interp = 0.4;
    const std::vector<int> widths{2, 3};
    const std::vector<std::vector<double>> x{{kP0}, {kQ0, kQ1}};
    const FONSnapshot fons = make_fons(x, widths);
    const double p1 = 2.0 - kP0;
    const double q2 = 2.0 - kQ0 - kQ1;
    const double P = kP0 * p1;
    const double Q = kQ0 * kQ1 * q2;
    const double f = ::psi::reks::f_interp(Q);
    const double df = ::psi::reks::df_interp(Q);
    const double d2f = ::psi::reks::d2f_interp(Q);

    std::vector<double> C;
    cass.compute_C_L(0, fons, C);
    gate.tight("C_0 == analytic", C[0], kA1 * kP0 * q2 + kA2 * std::sqrt(P) + kA3 * f);

    // per-(g,comp) first + second derivatives vs closed forms. The dependent last
    // occupation (dp1/dp0 = dq2/dq_c = -1) puts d2P/dp0^2 = -2, d2Q/dq_c^2 = -2*q_(1-c):
    //   d2(sqrt P) = d2P/(2*sqrt(P)) - dP^2/(4*P^(3/2))
    //   d2 f(Q)    = f''(Q)*(dQ/dq_c)^2 + f'(Q)*d2Q/dq_c^2
    const double dQ0 = kQ1 * q2 - kQ0 * kQ1;
    const double dQ1 = kQ0 * q2 - kQ0 * kQ1;
    const double ref_d[3] = {
        kA1 * q2 + kA2 * 0.5 / std::sqrt(P) * (p1 - kP0),  // (g0, c0)
        -kA1 * kP0 + kA3 * df * dQ0,                       // (g1, c0)
        -kA1 * kP0 + kA3 * df * dQ1,                       // (g1, c1)
    };
    const double dP = p1 - kP0, d2P = -2.0;
    const double ref_d2[3] = {
        kA2 * (0.5 * d2P / std::sqrt(P) - 0.25 * dP * dP / (P * std::sqrt(P))),
        kA3 * (d2f * dQ0 * dQ0 + df * (-2.0 * kQ1)),
        kA3 * (d2f * dQ1 * dQ1 + df * (-2.0 * kQ0)),
    };
    for (int i = 0; i < 3; ++i) {
        const int g = dofs[i].g, comp = dofs[i].comp;
        std::vector<double> dC, d2C;
        cass.compute_weight_derivs(0, 0, g, comp, fons, dC, d2C);
        char what[96];
        std::snprintf(what, sizeof(what), "dC/d(g%d,c%d) == analytic", g, comp);
        gate.tight(what, dC[0], ref_d[i]);
        std::snprintf(what, sizeof(what), "d2C/d(g%d,c%d)^2 == analytic", g, comp);
        gate.tight(what, d2C[0], ref_d2[i]);
        std::snprintf(what, sizeof(what), "dC/d(g%d,c%d) == FD(h=1e-6)", g, comp);
        gate.fd(what, dC[0], fd1(cass, x, widths, g, comp, 1e-6), 1e-6);
        std::snprintf(what, sizeof(what), "d2C/d(g%d,c%d)^2 == FD2(h=1e-4)", g, comp);
        gate.fd(what, d2C[0], fd2(cass, x, widths, g, comp, 1e-4), 1e-5);
    }

    // Mixed second derivatives: cross-geminal (linear term only) and the
    // intra-geminal width-3 block (Finterp bilinear fold).
    std::vector<double> d2m;
    cass.compute_mixed_weight_derivs(0, 0, 0, 0, 1, 0, fons, d2m);
    gate.tight("d2C/(g0,c0)(g1,c0) == -a1", d2m[0], -kA1);
    gate.fd("d2C/(g0,c0)(g1,c0) == FDmix", d2m[0],
            fd_mixed(cass, x, widths, 0, 0, 1, 0, 1e-4), 1e-5);
    const double d2Qij = q2 - kQ1 - kQ0;  // d2Q/dq0 dq1
    cass.compute_mixed_weight_derivs(0, 0, 1, 0, 1, 1, fons, d2m);
    gate.tight("d2C/(g1,c0)(g1,c1) == analytic", d2m[0],
               kA3 * (d2f * dQ0 * dQ1 + df * d2Qij));
    gate.fd("d2C/(g1,c0)(g1,c1) == FDmix", d2m[0],
            fd_mixed(cass, x, widths, 1, 0, 1, 1, 1e-4), 1e-5);
    return gate.finish("w2b");
}

// w2c: gradient-mirror asserts on blobs (a) + (b): grad-side weight derivatives ==
// eval-side jets == FD, plus the per-factor value/deriv mirror identity.
int run_w2c(const std::string& root) {
    Gate gate;
    ::psi::reks::delta_interp = 0.4;

    struct Case {
        const char* label;
        std::string datadir;
        int N, M;
        std::vector<int> units;
        std::vector<int> widths;
        std::vector<std::vector<double>> x;
    };
    const Case cases[] = {
        {"w2a", root + "/w2a", 2, 3, {3}, {3}, {{kN0, kN1}}},
        {"w2b", root + "/w2b", 4, 5, {2, 3}, {2, 3}, {{kP0}, {kQ0, kQ1}}},
    };
    for (const Case& tc : cases) {
        Process::environment.set_datadir(tc.datadir);
        Catalog cat = make_catalog(tc.N, tc.M, 0, tc.units);
        Cassette cass = make_cassette(cat, {0}, {1.0}, CassetteRole::SA);
        const FONSnapshot fons = make_fons(tc.x, tc.widths);
        char what[96];
        for (const FonDof& dof : cass.fon_dofs_gen(0)) {
            std::vector<double> dC, d2C;
            cass.compute_weight_derivs(0, 0, dof.g, dof.comp, fons, dC, d2C);
            const double d_grad = grad_mirror_dC0(cat, cass, fons, dof.g, dof.comp);
            std::snprintf(what, sizeof(what), "%s grad(g%d,c%d) == eval jet", tc.label,
                          dof.g, dof.comp);
            gate.tight(what, d_grad, dC[0]);
            std::snprintf(what, sizeof(what), "%s grad(g%d,c%d) == FD", tc.label, dof.g,
                          dof.comp);
            gate.fd(what, d_grad, fd1(cass, tc.x, tc.widths, dof.g, dof.comp, 1e-6), 1e-6);
        }
        std::snprintf(what, sizeof(what), "%s per-factor mirror == jet (v, d1)", tc.label);
        gate.tight(what, mirror_factor_max_dev(cat, cass, fons), 0.0, 1e-13);
    }
    return gate.finish("w2c");
}

// w2d: sa_default_names consumer (wire section) + legacy fallback.
int run_w2d(const std::string& root) {
    Gate gate;

    // Blob with a non-empty section: names come from the wire, in section order, and
    // resolve by NAME against a deliberately scrambled si_config_names table.
    Process::environment.set_datadir(root + "/w2d");
    Catalog cat = make_catalog(2, 3, 0, {3});
    gate.truth("n_sa_default_names == 4", cat.data->n_sa_default_names == 4);
    const std::vector<std::string> names = default_sa_config_names(cat);
    const std::vector<std::string> want{"PPS1", "OSSA1", "OSSB1", "OSSC1"};
    gate.truth("section names == {PPS1,OSSA1,OSSB1,OSSC1}", names == want);
    const int want_K[4] = {1, 0, 2, 3};  // si_config_names order: OSSA1 PPS1 OSSB1 OSSC1
    for (size_t i = 0; i < names.size() && i < 4; ++i) {
        const int K = config_index_by_name(cat, names[i]);
        char what[96];
        std::snprintf(what, sizeof(what), "resolve '%s' -> K=%d", names[i].c_str(),
                      want_K[i]);
        gate.truth(what, K == want_K[i]);
    }

    // Empty section: the legacy host formula must still run (PPS1 + OSS1..OSS(M/2)).
    Process::environment.set_datadir(root + "/w2a");
    Catalog legacy = make_catalog(2, 3, 0, {3});
    gate.truth("legacy blob has no section", legacy.data->n_sa_default_names == 0);
    const std::vector<std::string> lnames = default_sa_config_names(legacy);
    gate.truth("legacy fallback == {PPS1,OSS1}",
               lnames == std::vector<std::string>{"PPS1", "OSS1"});
    return gate.finish("w2d");
}

// caps: validation-cap probes. Every deliberately corrupted blob must throw at load
// with the expected message (loading one is a failure); the expect token LOADS marks
// a positive control that must load cleanly instead.
int run_caps(const std::string& root) {
    Gate gate;
    std::ifstream manifest(root + "/caps/cases.txt");
    if (!manifest) {
        std::printf("FAIL  cannot open %s/caps/cases.txt\n", root.c_str());
        return 1;
    }
    std::string line;
    int n_cases = 0;
    while (std::getline(manifest, line)) {
        if (line.empty()) continue;
        std::istringstream is(line);
        std::string case_name, units_csv;
        int N, M, spin;
        is >> case_name >> N >> M >> spin >> units_csv;
        std::string expect;
        std::getline(is, expect);
        while (!expect.empty() && expect.front() == ' ') expect.erase(expect.begin());

        std::vector<int> units;
        std::istringstream us(units_csv);
        for (std::string tok; std::getline(us, tok, ',');) units.push_back(std::stoi(tok));

        ++n_cases;
        Process::environment.set_datadir(root + "/caps/" + case_name);
        char what[160];
        const bool expect_load = (expect == "LOADS");
        try {
            make_catalog(N, M, spin, units);
            if (expect_load) {
                std::snprintf(what, sizeof(what), "%s loads (positive control)",
                              case_name.c_str());
                gate.truth(what, true);
            } else {
                std::snprintf(what, sizeof(what), "%s: loaded WITHOUT throwing",
                              case_name.c_str());
                gate.truth(what, false);
            }
        } catch (const PsiException& e) {
            if (expect_load) {
                std::snprintf(what, sizeof(what), "%s: positive control THREW",
                              case_name.c_str());
                gate.truth(what, false);
                std::printf("      actual: %s\n", e.what());
            } else {
                const bool matched = std::string(e.what()).find(expect) != std::string::npos;
                std::snprintf(what, sizeof(what), "%s throws '%s'", case_name.c_str(),
                              expect.c_str());
                gate.truth(what, matched);
                if (!matched) std::printf("      actual: %s\n", e.what());
            }
        }
    }
    char what[64];
    std::snprintf(what, sizeof(what), "manifest had %d cases (>= 17)", n_cases);
    gate.truth(what, n_cases >= 17);
    return gate.finish("caps");
}

// relabel: the descending-occupation FON-crossing relabel. Pure helper test, no blob:
// descending_perm must order occupations non-increasing, reduce to the width-2
// bonding/antibonding reflection, and drive the Ca-column + n[] scatter that
// canonicalizes a wider geminal.
int run_relabel(const std::string&) {
    Gate g;
    using psi::reks::apply_perm;
    using psi::reks::descending_perm;

    // width-2, FON below 1 (bonding less occupied): swap {1,0}; the n[] scatter is
    // exactly the reflection n[0] <-> n[1] = 2 - n[0].
    {
        double n2[2] = {0.4, 1.6};
        auto perm = descending_perm(n2, 2);
        g.truth("w2 crossed perm == {1,0}", perm.size() == 2 && perm[0] == 1 && perm[1] == 0);
        apply_perm(n2, perm, 2);
        g.tight("w2 reflect n[0] == 1.6", n2[0], 1.6);
        g.tight("w2 reflect n[1] == 0.4", n2[1], 0.4);
    }
    // width-2 already ordered (bonding more occupied): identity, no spurious swap.
    {
        double n2[2] = {1.6, 0.4};
        auto perm = descending_perm(n2, 2);
        g.truth("w2 ordered perm == {0,1}", perm[0] == 0 && perm[1] == 1);
    }
    // width-2 symmetric seam n0 == n1 == 1: stable identity (no relabel at the crossing).
    {
        double n2[2] = {1.0, 1.0};
        auto perm = descending_perm(n2, 2);
        g.truth("w2 symmetric perm == {0,1}", perm[0] == 0 && perm[1] == 1);
    }
    // width-3: order occupations non-increasing and scatter Ca columns by the same perm.
    {
        double n3[3] = {0.3, 1.2, 0.5};
        auto perm = descending_perm(n3, 3);
        g.truth("w3 perm == {1,2,0}",
                perm.size() == 3 && perm[0] == 1 && perm[1] == 2 && perm[2] == 0);

        // 4-row column model: column c carries the marker 10*(c+1)+row. The relabel
        // scatters new column k = old column perm[k] (the Ca-column permutation).
        const int nrow = 4, w = 3;
        std::vector<std::vector<double>> col(w, std::vector<double>(nrow));
        for (int c = 0; c < w; ++c)
            for (int r = 0; r < nrow; ++r) col[c][r] = 10.0 * (c + 1) + r;
        std::vector<std::vector<double>> old = col;
        for (int k = 0; k < w; ++k) col[k] = old[perm[k]];
        for (int k = 0; k < w; ++k)
            for (int r = 0; r < nrow; ++r)
                g.tight("w3 col scatter", col[k][r], 10.0 * (perm[k] + 1) + r);

        apply_perm(n3, perm, 3);
        g.tight("w3 sorted n[0]", n3[0], 1.2);
        g.tight("w3 sorted n[1]", n3[1], 0.5);
        g.tight("w3 sorted n[2]", n3[2], 0.3);
        g.truth("w3 n[] non-increasing", n3[0] >= n3[1] && n3[1] >= n3[2]);
    }
    // width-4 with a tie: the stable sort keeps the earlier index first.
    {
        double n4[4] = {0.5, 0.5, 0.7, 0.3};
        auto perm = descending_perm(n4, 4);
        g.truth("w4 tie perm == {2,0,1,3}",
                perm[0] == 2 && perm[1] == 0 && perm[2] == 1 && perm[3] == 3);
    }
    return g.finish("relabel");
}

// simplex: the reks_simplex.h primitives. Pure helper test, no blob.
int run_simplex(const std::string&) {
    Gate g;
    using namespace psi::reks::simplex;

    // simplex_vertices(w, eps): w corners; vertex k has n_k = 2 - (w-1)eps, n_j = eps.
    {
        const double eps = 0.01;
        auto v = simplex_vertices(3, eps);
        g.truth("w3 -> 3 vertices of length 3",
                v.size() == 3 && v[0].size() == 3);
        for (int k = 0; k < 3; ++k) {
            double sum = 0.0;
            for (double x : v[k]) sum += x;
            g.tight("w3 vertex sum == 2", sum, 2.0);
            g.tight("w3 vertex peak", v[k][k], 2.0 - 2.0 * eps);
        }
        auto v2 = simplex_vertices(2, eps);
        g.tight("w2 v0 free var", v2[0][0], 2.0 - eps);
        g.tight("w2 v1 free var", v2[1][0], eps);
    }
    // simplex_centroid(w): n_i = 2/w.
    {
        auto c = simplex_centroid(4);
        g.tight("w4 centroid entry", c[0], 0.5);
    }
    // simplex_project(x, lb, budget) projects onto {x >= lb, sum x <= budget}.
    {
        std::vector<double> x{0.5, 0.5};
        simplex_project(x, {1e-8, 1e-8}, 2.0);
        g.tight("feasible unchanged x[0]", x[0], 0.5);

        std::vector<double> y{1.5, 1.5};
        simplex_project(y, {1e-8, 1e-8}, 2.0);
        g.tight("projected sum == budget", y[0] + y[1], 2.0);
        g.tight("projected symmetric y[0]", y[0], 1.0);

        std::vector<double> z{-0.5, 3.0};
        simplex_project(z, {0.1, 0.1}, 2.0);
        g.truth("z respects lb floor", z[0] >= 0.1 - 1e-12 && z[1] >= 0.1 - 1e-12);
        g.truth("z sum <= budget", z[0] + z[1] <= 2.0 + 1e-9);
        g.tight("z frozen coord at lb", z[0], 0.1);
    }
    return g.finish("simplex");
}

}  // namespace

int main(int argc, char** argv) {
    psi::outfile = std::make_shared<psi::PsiOutStream>();
    if (argc < 3) {
        std::fprintf(stderr,
                     "usage: reks_miniblob_test {w2a|w2b|w2c|w2d|caps|relabel|simplex} <data_root>\n");
        return 2;
    }
    const std::string mode = argv[1];
    try {
        if (mode == "w2a") return run_w2a(argv[2]);
        if (mode == "w2b") return run_w2b(argv[2]);
        if (mode == "w2c") return run_w2c(argv[2]);
        if (mode == "w2d") return run_w2d(argv[2]);
        if (mode == "caps") return run_caps(argv[2]);
        if (mode == "relabel") return run_relabel(argv[2]);
        if (mode == "simplex") return run_simplex(argv[2]);
    } catch (const std::exception& e) {
        std::fprintf(stderr, "reks_miniblob_test %s: unexpected exception: %s\n",
                     mode.c_str(), e.what());
        return 1;
    }
    std::fprintf(stderr, "unknown mode '%s'\n", mode.c_str());
    return 2;
}
