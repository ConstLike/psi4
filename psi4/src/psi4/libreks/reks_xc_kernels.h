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

#ifndef LIBREKS_REKS_XC_KERNELS_H
#define LIBREKS_REKS_XC_KERNELS_H

/// Grid-block helpers shared by the sweeps of reks::xc::MicrostateXC: MO values on the
/// block, per-string channel densities, stacked functional inputs, the batched
/// functional evaluation of string pairs with the per-string exchange table, the
/// pointwise potential and response kernels, and the class-row projection. Every
/// microstate is an occupation string over the occupied MO window [0, n_p) of one MO
/// basis; the helpers work on one block at a time with caller-owned scratch.

#include "psi4/libfunctional/superfunctional.h"
#include "psi4/libmints/vector.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libqt/qt.h"
#include "reks_math.h"
#include "reks_xc.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

/// Forced inlining of the pointwise kernels called from the simd point loops: a kernel
/// left out of line by the size heuristics turns the loop into one call per point.
#if defined(_MSC_VER) && !defined(__clang__)
#define VMICRO_POINT_INLINE __forceinline
#else
#define VMICRO_POINT_INLINE inline __attribute__((always_inline))
#endif

namespace psi {
namespace vmicro {

// The block's local AO rows of columns [p0, p0 + n_p) of C_subset into columns
// [c0, c0 + n_p) of Cloc.
inline void gather_local_rows(int nlocal, int n_p, const std::vector<int>& function_map, double** C_subset_p,
                              double** Cloc, int c0, int p0 = 0) {
    for (int ml = 0; ml < nlocal; ++ml) {
        const double* src = C_subset_p[function_map[ml]] + p0;
        double* dst = Cloc[ml] + c0;
        for (int p = 0; p < n_p; ++p) dst[p] = src[p];
    }
}

// T[P][k] = a0[P] phi[P][k] + ax[P] phix[P][k] + ay[P] phiy[P][k] + az[P] phiz[P][k]
// (gradient terms only for ansatz >= 1).
inline void tap_rows(int npoints, int nlocal, int ansatz, const double* a0, const double* ax, const double* ay,
                     const double* az, double** phi, double** phix, double** phiy, double** phiz, double** T) {
    for (int P = 0; P < npoints; ++P) {
        const double* ph = phi[P];
        double* t = T[P];
        if (ansatz >= 1) {
            const double* px = phix[P];
            const double* py = phiy[P];
            const double* pz = phiz[P];
            for (int k = 0; k < nlocal; ++k) t[k] = a0[P] * ph[k] + ax[P] * px[k] + ay[P] * py[k] + az[P] * pz[k];
        } else {
            for (int k = 0; k < nlocal; ++k) t[k] = a0[P] * ph[k];
        }
    }
}

// Meta-GGA tau term of a local AO potential, upper triangle of Vloc (row stride ldv):
//   Vloc += sum_P a_t(P) sum_d phid[P]^T phid[P],   d = x, y, z,
// as two DSYRKs per direction over the rows sqrt|a_t(P)| phid[P][0..nlocal): the a_t > 0
// rows fill buf from row 0, the a_t < 0 rows from row npoints - 1 down, a_t = 0 is
// skipped. buf holds npoints rows of at least nlocal (row stride ldb); its contents are
// overwritten.
inline void add_tau_ao(int npoints, int nlocal, const double* a_t, double** phix, double** phiy, double** phiz,
                       double** buf, int ldb, double** Vloc, int ldv) {
    double** phid[3] = {phix, phiy, phiz};
    for (int d = 0; d < 3; ++d) {
        int n_pos = 0, n_neg = 0;
        for (int P = 0; P < npoints; ++P) {
            const double a = a_t[P];
            if (a == 0.0) continue;
            const int r = (a > 0.0) ? n_pos++ : npoints - ++n_neg;
            double* row = buf[0] + (size_t)r * ldb;
            const double s = std::sqrt(std::fabs(a));
            const double* src = phid[d][P];
            for (int k = 0; k < nlocal; ++k) row[k] = s * src[k];
        }
        if (n_pos > 0) C_DSYRK('U', 'T', nlocal, n_pos, 1.0, buf[0], ldb, 1.0, Vloc[0], ldv);
        if (n_neg > 0)
            C_DSYRK('U', 'T', nlocal, n_neg, -1.0, buf[0] + (size_t)(npoints - n_neg) * ldb, ldb, 1.0, Vloc[0], ldv);
    }
}

// V[g(m)][g(n)] += Vloc[m][n] over the upper triangle m <= n of the local block, mirrored to n > m.
inline void scatter_upper(int nlocal, double** Vloc, const std::vector<int>& function_map, double** V) {
    for (int ml = 0; ml < nlocal; ++ml) {
        const int mg = function_map[ml];
        V[mg][mg] += Vloc[ml][ml];
        for (int nl = ml + 1; nl < nlocal; ++nl) {
            const double val = Vloc[ml][nl];
            V[mg][function_map[nl]] += val;
            V[function_map[nl]][mg] += val;
        }
    }
}

// Row pointers of one [ng][npoints][width] block at base: rows[g npoints + P] is component
// g at point P, so that rows, rows + npoints, ... are the double** views of the value and
// the x, y, z gradients (null beyond ng).
inline void chi_rows(double* base, int ng, int npoints, int width, double** rows, double*** view) {
    for (int g = 0; g < ng; ++g) {
        double** r = rows + (size_t)g * npoints;
        double* b = base + (size_t)g * npoints * width;
        for (int P = 0; P < npoints; ++P) r[P] = b + (size_t)P * width;
        view[g] = r;
    }
    for (int g = ng; g < 4; ++g) view[g] = nullptr;
}

// chi = phi @ Cloc over width columns (value, and for ansatz>=1 the three gradient tensors).
inline void chi_from_cloc(int npoints, int nlocal, int width, int ansatz, int coll_funcs,
                          double** phi, double** phix, double** phiy, double** phiz,
                          double** Cloc, double** chi, double** chix, double** chiy, double** chiz) {
    C_DGEMM('N', 'N', npoints, width, nlocal, 1.0, phi[0], coll_funcs, Cloc[0], width, 0.0, chi[0], width);
    if (ansatz >= 1) {
        C_DGEMM('N', 'N', npoints, width, nlocal, 1.0, phix[0], coll_funcs, Cloc[0], width, 0.0, chix[0], width);
        C_DGEMM('N', 'N', npoints, width, nlocal, 1.0, phiy[0], coll_funcs, Cloc[0], width, 0.0, chiy[0], width);
        C_DGEMM('N', 'N', npoints, width, nlocal, 1.0, phiz[0], coll_funcs, Cloc[0], width, 0.0, chiz[0], width);
    }
}

// Project C_subset onto the block's local AO rows and form chi = phi @ Cloc (value, and for
// ansatz>=1 the three gradient tensors).
inline void build_microstate_chi(int npoints, int nlocal, int n_p, int ansatz, int coll_funcs,
                                 double** C_subset_p, const std::vector<int>& function_map,
                                 double** phi, double** phix, double** phiy, double** phiz,
                                 double** Cloc, double** chi, double** chix, double** chiy, double** chiz) {
    gather_local_rows(nlocal, n_p, function_map, C_subset_p, Cloc, 0);
    chi_from_cloc(npoints, nlocal, n_p, ansatz, coll_funcs, phi, phix, phiy, phiz, Cloc, chi, chix, chiy, chiz);
}

// One channel's per-point grid sums over the MO columns of a contiguous range: density, its
// gradient, the same-spin gamma_ss = |grad|^2, and the square-gradient sum behind tau. As a
// seed, tau carries that sum raw, before the 0.5 that turns it into tau.
struct MicrostateChannelSums {
    double* rho = nullptr;
    double* gx = nullptr;
    double* gy = nullptr;
    double* gz = nullptr;
    double* gamma = nullptr;
    double* tau = nullptr;
};

// One spin channel's grid density from the chi tensor and occupations over columns [p0, n_p):
// rho, and for higher ansatz the gradient (rho_{x,y,z}), the same-spin gamma_ss = |grad|^2, and
// tau. Every accumulator opens at its seed entry, the partial sum over [0, p0), and runs on from
// there in ascending p; a null seed member opens it at zero. occ_scale multiplies the
// occupations: 1.0 for the per-spin (UKS) convention, 2.0 for the total-density (RKS) convention
// the restricted functional expects (rho_total = 2 rho_alpha, closed shell). tau_factor scales
// the square-gradient sum: 0.5 yields tau, 1.0 leaves the sum raw for use as a seed.
inline void accumulate_microstate_rho_channel(int npoints, int p0, int n_p, int ansatz, double occ_scale,
                                              double tau_factor, const double* occ,
                                              double** chi, double** chix, double** chiy, double** chiz,
                                              const MicrostateChannelSums& seed,
                                              const MicrostateChannelSums& out) {
    for (int P = 0; P < npoints; ++P) {
        double r = seed.rho ? seed.rho[P] : 0.0;
        const double* chi_row = chi[P];
        for (int p = p0; p < n_p; ++p) {
            const double c2 = chi_row[p] * chi_row[p];
            r += occ_scale * occ[p] * c2;
        }
        out.rho[P] = r;
    }
    if (ansatz >= 1) {
        for (int P = 0; P < npoints; ++P) {
            double rx = seed.gx ? seed.gx[P] : 0.0;
            double ry = seed.gy ? seed.gy[P] : 0.0;
            double rz = seed.gz ? seed.gz[P] : 0.0;
            const double* c = chi[P];
            const double* cx = chix[P];
            const double* cy = chiy[P];
            const double* cz = chiz[P];
            for (int p = p0; p < n_p; ++p) {
                const double tw = 2.0 * occ_scale * occ[p] * c[p];
                rx += tw * cx[p];
                ry += tw * cy[p];
                rz += tw * cz[p];
            }
            out.gx[P] = rx;
            out.gy[P] = ry;
            out.gz[P] = rz;
            out.gamma[P] = rx * rx + ry * ry + rz * rz;
        }
    }
    if (ansatz >= 2) {
        for (int P = 0; P < npoints; ++P) {
            double t = seed.tau ? seed.tau[P] : 0.0;
            const double* cx = chix[P];
            const double* cy = chiy[P];
            const double* cz = chiz[P];
            for (int p = p0; p < n_p; ++p)
                t += occ_scale * occ[p] * (cx[p] * cx[p] + cy[p] * cy[p] + cz[p] * cz[p]);
            out.tau[P] = tau_factor * t;
        }
    }
}

// Distinct spin strings of a microstate list: a channel density depends only on its
// occupation vector, so each distinct vector is accumulated once per block and shared by every
// channel carrying it. string_occ holds the distinct vectors in first-seen order; str_a[L] /
// str_b[L] index them.
inline void intern_strings(const std::vector<std::vector<double>>& occ_alpha,
                           const std::vector<std::vector<double>>& occ_beta,
                           std::vector<std::vector<double>>& string_occ,
                           std::vector<int>& str_a, std::vector<int>& str_b) {
    const int n_micro = static_cast<int>(occ_alpha.size());
    string_occ.clear();
    str_a.assign(n_micro, -1);
    str_b.assign(n_micro, -1);
    std::map<std::vector<double>, int> string_id;
    auto intern = [&](const std::vector<double>& o) {
        auto it = string_id.find(o);
        if (it != string_id.end()) return it->second;
        const int id = static_cast<int>(string_occ.size());
        string_id.emplace(o, id);
        string_occ.push_back(o);
        return id;
    };
    for (int L = 0; L < n_micro; ++L) {
        str_a[L] = intern(occ_alpha[L]);
        str_b[L] = intern(occ_beta[L]);
    }
}

// Stacked functional inputs for one (alpha string sa, beta string sb) pair at slot offset off:
// the per-string density tables (row = string) are copied into the batched input vectors and
// gamma_ab is formed from the two string gradients. The functional is pointwise, so stacked
// slices give per-pair values from one compute_functional call.
inline void pack_string_point_values(int npoints, int ansatz, size_t off, int sa, int sb,
                                     double** SDrho, double** SDgx, double** SDgy, double** SDgz,
                                     double** SDgam, double** SDtau,
                                     double* brho_a, double* brho_b, double* bgaa, double* bgab,
                                     double* bgbb, double* btau_a, double* btau_b) {
    const double* ra = SDrho[sa];
    const double* rb = SDrho[sb];
    std::copy(ra, ra + npoints, brho_a + off);
    std::copy(rb, rb + npoints, brho_b + off);
    if (ansatz >= 1) {
        std::copy(SDgam[sa], SDgam[sa] + npoints, bgaa + off);
        std::copy(SDgam[sb], SDgam[sb] + npoints, bgbb + off);
        const double* gax = SDgx[sa]; const double* gay = SDgy[sa]; const double* gaz = SDgz[sa];
        const double* gbx = SDgx[sb]; const double* gby = SDgy[sb]; const double* gbz = SDgz[sb];
        double* gab = bgab + off;
        for (int P = 0; P < npoints; ++P)
            gab[P] = gax[P]*gbx[P] + gay[P]*gby[P] + gaz[P]*gbz[P];
    }
    if (ansatz >= 2) {
        std::copy(SDtau[sa], SDtau[sa] + npoints, btau_a + off);
        std::copy(SDtau[sb], SDtau[sb] + npoints, btau_b + off);
    }
}

/// Exchange outputs of every spin string on one block and the spin-scaling map that adds
/// them into the outputs of a key. Exchange is spin-separable, E_x[rho_a, rho_b] = g[rho_a]
/// + g[rho_b], so at the symmetric point of string s, (rho_s, rho_s, gamma_ss, gamma_ss,
/// gamma_ss[, tau_s, tau_s]), the polarized functional returns V = 2 g[rho_s] and every
/// alpha derivative of g, and the unpolarized worker at the total density (2 rho_s,
/// 4 gamma_ss[, 2 tau_s]) returns the same V and the total-density derivatives of
/// E^u[rho] = 2 g[rho / 2]: d/drho = g', d/dsigma = g_gamma / 2, d2/drho2 = g'' / 2,
/// d2/drho dsigma = g_{rho gamma} / 4, d2/dsigma2 = g_{gamma gamma} / 8, and d/dtau = g_tau
/// (psi4's V_TAU carries the same 1/2 in both polarizations). The strings are evaluated
/// with that worker at half the LibXC cost and the columns carry the inverse factors: for
/// the key (str_a, str_b) the same-spin outputs read the columns off the string of that
/// spin (the beta name reads the column of str_b) with the column weight; a pair gets
/// 0.5 V from each string, so 0.5 V_a + 0.5 V_b = g[rho_a] + g[rho_b], and every
/// alpha/beta cross derivative (V_GAMMA_AB, V_RHO_A_RHO_B, the mixed gamma-gamma and
/// rho-gamma ones) is zero. The tau second derivatives of E^u follow alike:
/// d2/drho dtau = g_{rho tau} / 2, d2/dsigma dtau = g_{gamma tau} / 4, d2/dtau2 =
/// g_{tau tau} / 2. The table holds, per string, the columns the worker
/// provides among the candidates of its derivative level, with their weights:
///   deriv 1: V 0.5, V_RHO_A 1, V_GAMMA_AA 2, V_TAU_A 1;
///   deriv 2: V_RHO_A_RHO_A 2, V_RHO_A_GAMMA_AA 4, V_GAMMA_AA_GAMMA_AA 8,
///            V_RHO_A_TAU_A 2, V_GAMMA_AA_TAU_A 4, V_TAU_A_TAU_A 2;
/// row[s] is string s's region on the current block, [ncol][npoints].
struct ExchangeStrings {
    /// One table column: the worker output stored, the beta-string name it also serves,
    /// and the weight of its add-in.
    struct Column {
        const char* name;
        const char* mirror;
        double weight;
    };
    std::vector<Column> columns;
    std::vector<double> table;
    std::vector<double*> row;

    void build(SuperFunctional& worker, int n_strings, int max_points) {
        if (!worker.is_unpolarized())
            throw PSIEXCEPTION("ExchangeStrings: the exchange worker must be unpolarized.");
        static const Column candidates[] = {
            {"V", "V", 0.5},
            {"V_RHO_A", "V_RHO_B", 1.0},
            {"V_GAMMA_AA", "V_GAMMA_BB", 2.0},
            {"V_TAU_A", "V_TAU_B", 1.0},
            {"V_RHO_A_RHO_A", "V_RHO_B_RHO_B", 2.0},
            {"V_RHO_A_GAMMA_AA", "V_RHO_B_GAMMA_BB", 4.0},
            {"V_GAMMA_AA_GAMMA_AA", "V_GAMMA_BB_GAMMA_BB", 8.0},
            {"V_RHO_A_TAU_A", "V_RHO_B_TAU_B", 2.0},
            {"V_GAMMA_AA_TAU_A", "V_GAMMA_BB_TAU_B", 4.0},
            {"V_TAU_A_TAU_A", "V_TAU_B_TAU_B", 2.0}};
        columns.clear();
        for (const Column& c : candidates)
            if (worker.values().count(c.name)) columns.push_back(c);
        table.assign((size_t)n_strings * columns.size() * max_points, 0.0);
        row.assign(n_strings, nullptr);
    }
    int ncol() const { return static_cast<int>(columns.size()); }
    /// Points the string rows at their regions for a block of npoints points.
    void set_block(int npoints) {
        for (size_t s = 0; s < row.size(); ++s) row[s] = table.data() + s * columns.size() * npoints;
    }

    /// The add-in of one output name: the column read for the alpha string (col_a) and
    /// for the beta string (col_b), -1 when the exchange contributes nothing to that spin,
    /// and the weight of both.
    struct AddIn {
        int col_a = -1;
        int col_b = -1;
        double weight = 0.0;
    };
    AddIn add_in(const char* name) const {
        AddIn a;
        for (int c = 0; c < ncol(); ++c) {
            if (std::strcmp(columns[c].name, name) == 0) {
                a.col_a = c;
                a.weight = columns[c].weight;
            }
            if (std::strcmp(columns[c].mirror, name) == 0) {
                a.col_b = c;
                a.weight = columns[c].weight;
            }
        }
        return a;
    }
};

/// Functional-derivative slices the response kernel reads, in storage order: the three
/// rho-rho second derivatives (all an LDA functional has), then the GGA gamma blocks,
/// then the meta-GGA tau blocks. The tau derivatives follow the SuperFunctional
/// convention: derivatives in t_s = 2 tau_s = sum_i n_i |grad phi_i|^2, whose derivative
/// in the density matrix is grad phi_m . grad phi_n.
enum KernelSlice {
    kV2RhoAA = 0, kV2RhoAB, kV2RhoBB,
    kVGammaAA, kVGammaAB, kVGammaBB,
    kV2GaaGaa, kV2GaaGab, kV2GaaGbb, kV2GabGab, kV2GabGbb, kV2GbbGbb,
    kV2RhoAGaa, kV2RhoAGab, kV2RhoAGbb, kV2RhoBGaa, kV2RhoBGab, kV2RhoBGbb,
    kV2RhoATa, kV2RhoATb, kV2RhoBTa, kV2RhoBTb,
    kV2GaaTa, kV2GaaTb, kV2GabTa, kV2GabTb, kV2GbbTa, kV2GbbTb,
    kV2TaTa, kV2TaTb, kV2TbTb,
    kNumKernelSlices
};
constexpr int kNumLdaKernelSlices = 3;
constexpr int kNumGgaKernelSlices = 18;

/// Kernel slices a functional of the given ansatz provides (LDA 0, GGA 1, meta-GGA 2).
inline int kernel_slice_count(int ansatz) {
    return (ansatz >= 2) ? kNumKernelSlices : (ansatz >= 1) ? kNumGgaKernelSlices : kNumLdaKernelSlices;
}

/// Basis-value channels of the ansatz: phi alone, or phi with its gradient.
inline int basis_channel_count(int ansatz) { return (ansatz >= 1) ? 4 : 1; }

/// Point-coefficient channels of a class or trial density: a0 (LDA), (a0, ax, ay, az)
/// (GGA), and for meta-GGA the fifth channel of the tau term (a_t, or the trial t).
inline int coef_channel_count(int ansatz) { return (ansatz >= 2) ? 5 : basis_channel_count(ansatz); }

/// SuperFunctional output names of the slices, in KernelSlice order.
inline const char* kernel_slice_name(int slice) {
    static const char* const names[kNumKernelSlices] = {
        "V_RHO_A_RHO_A", "V_RHO_A_RHO_B", "V_RHO_B_RHO_B",
        "V_GAMMA_AA", "V_GAMMA_AB", "V_GAMMA_BB",
        "V_GAMMA_AA_GAMMA_AA", "V_GAMMA_AA_GAMMA_AB", "V_GAMMA_AA_GAMMA_BB",
        "V_GAMMA_AB_GAMMA_AB", "V_GAMMA_AB_GAMMA_BB", "V_GAMMA_BB_GAMMA_BB",
        "V_RHO_A_GAMMA_AA", "V_RHO_A_GAMMA_AB", "V_RHO_A_GAMMA_BB",
        "V_RHO_B_GAMMA_AA", "V_RHO_B_GAMMA_AB", "V_RHO_B_GAMMA_BB",
        "V_RHO_A_TAU_A", "V_RHO_A_TAU_B", "V_RHO_B_TAU_A", "V_RHO_B_TAU_B",
        "V_GAMMA_AA_TAU_A", "V_GAMMA_AA_TAU_B", "V_GAMMA_AB_TAU_A", "V_GAMMA_AB_TAU_B",
        "V_GAMMA_BB_TAU_A", "V_GAMMA_BB_TAU_B",
        "V_TAU_A_TAU_A", "V_TAU_A_TAU_B", "V_TAU_B_TAU_B"};
    return names[slice];
}

/// The functional is symmetric under the exchange of the spin labels, so the slices at
/// (rho_b, rho_a, gamma_bb, gamma_ab, gamma_aa, tau_b, tau_a) are those at (rho_a, rho_b,
/// gamma_aa, gamma_ab, gamma_bb, tau_a, tau_b) with alpha and beta swapped: slice j of the
/// mirrored point is slice kernel_slice_mirror(j) of the stored one.
inline int kernel_slice_mirror(int slice) {
    static const int mirror[kNumKernelSlices] = {
        kV2RhoBB, kV2RhoAB, kV2RhoAA,
        kVGammaBB, kVGammaAB, kVGammaAA,
        kV2GbbGbb, kV2GabGbb, kV2GaaGbb, kV2GabGab, kV2GaaGab, kV2GaaGaa,
        kV2RhoBGbb, kV2RhoBGab, kV2RhoBGaa, kV2RhoAGbb, kV2RhoAGab, kV2RhoAGaa,
        kV2RhoBTb, kV2RhoBTa, kV2RhoATb, kV2RhoATa,
        kV2GbbTb, kV2GbbTa, kV2GabTb, kV2GabTa, kV2GaaTb, kV2GaaTa,
        kV2TbTb, kV2TaTb, kV2TaTa};
    return mirror[slice];
}

/// The LDA kernel slices of a block: the second derivatives in the densities.
struct LdaKernelSlices {
    const double* f_aa;
    const double* f_ab;
    const double* f_bb;
};

/// The GGA kernel slices of a block: the gamma first derivatives, the gamma-gamma and
/// the rho-gamma second derivatives.
struct GgaKernelSlices {
    const double* v_gaa;
    const double* v_gab;
    const double* v_gbb;
    const double* f_gaa_gaa;
    const double* f_gaa_gab;
    const double* f_gaa_gbb;
    const double* f_gab_gab;
    const double* f_gab_gbb;
    const double* f_gbb_gbb;
    const double* f_a_gaa;
    const double* f_a_gab;
    const double* f_a_gbb;
    const double* f_b_gaa;
    const double* f_b_gab;
    const double* f_b_gbb;
};

/// k[j] is kernel slice j (KernelSlice order) on the block.
inline LdaKernelSlices unpack_lda_slices(const double* const* k) {
    return {k[kV2RhoAA], k[kV2RhoAB], k[kV2RhoBB]};
}

inline GgaKernelSlices unpack_gga_slices(const double* const* k) {
    return {k[kVGammaAA],  k[kVGammaAB],  k[kVGammaBB],  k[kV2GaaGaa],  k[kV2GaaGab],
            k[kV2GaaGbb],  k[kV2GabGab],  k[kV2GabGbb],  k[kV2GbbGbb],  k[kV2RhoAGaa],
            k[kV2RhoAGab], k[kV2RhoAGbb], k[kV2RhoBGaa], k[kV2RhoBGab], k[kV2RhoBGbb]};
}

/// The meta-GGA kernel slices of a block: the rho-tau, gamma-tau and tau-tau second
/// derivatives (in t = 2 tau, see KernelSlice).
struct MetaKernelSlices {
    const double* f_a_ta;
    const double* f_a_tb;
    const double* f_b_ta;
    const double* f_b_tb;
    const double* f_gaa_ta;
    const double* f_gaa_tb;
    const double* f_gab_ta;
    const double* f_gab_tb;
    const double* f_gbb_ta;
    const double* f_gbb_tb;
    const double* f_ta_ta;
    const double* f_ta_tb;
    const double* f_tb_tb;
};

inline MetaKernelSlices unpack_meta_slices(const double* const* k) {
    return {k[kV2RhoATa], k[kV2RhoATb], k[kV2RhoBTa], k[kV2RhoBTb], k[kV2GaaTa], k[kV2GaaTb], k[kV2GabTa],
            k[kV2GabTb],  k[kV2GbbTa],  k[kV2GbbTb],  k[kV2TaTa],   k[kV2TaTb],  k[kV2TbTb]};
}

/// Point values of one spin channel on a block: the density, for GGA its gradient, and
/// for a meta-GGA trial density its t = 2 tau (the kernel never reads the t of a base
/// density, which stays null).
struct SpinPointValues {
    const double* rho = nullptr;
    const double* gx = nullptr;
    const double* gy = nullptr;
    const double* gz = nullptr;
    const double* t = nullptr;
};

/// Seconds elapsed since a steady-clock mark.
inline double seconds_since(const std::chrono::steady_clock::time_point& mark) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - mark).count();
}

/// Keys per batched functional call: the worker's output vectors scale with
/// chunk x max_points, held to a few MiB per thread.
inline int kernel_chunk(int max_points) {
    const int c = static_cast<int>((2ull << 20) / ((size_t)max_points * 8 * 32));
    return std::max(1, std::min(32, c));
}

/// Keys per functional call for a batch of n keys (0 when the batch is empty).
inline int batch_chunk(int n, int max_points) { return n ? std::min(n, kernel_chunk(max_points)) : 0; }

/// Allocates the input bin on bpts points and the worker of functional at deriv.
inline void KernelWorker::build(SuperFunctional& functional, int ansatz, int deriv, int bpts) {
    const bool polar = !functional.is_unpolarized();
    bin["RHO_A"] = std::make_shared<Vector>("RHO_A", bpts);
    if (polar) bin["RHO_B"] = std::make_shared<Vector>("RHO_B", bpts);
    if (ansatz >= 1) {
        bin["GAMMA_AA"] = std::make_shared<Vector>("GAMMA_AA", bpts);
        if (polar) {
            bin["GAMMA_AB"] = std::make_shared<Vector>("GAMMA_AB", bpts);
            bin["GAMMA_BB"] = std::make_shared<Vector>("GAMMA_BB", bpts);
        }
    }
    if (ansatz >= 2) {
        bin["TAU_A"] = std::make_shared<Vector>("TAU_A", bpts);
        if (polar) bin["TAU_B"] = std::make_shared<Vector>("TAU_B", bpts);
    }
    worker = functional.build_worker();
    worker->set_deriv(deriv);
    worker->set_max_points(bpts);
    worker->allocate();
}

/// Builds the unpolarized worker kw of the exchange functional x at deriv on batches of
/// batch_chunk strings, and the ExchangeStrings table xs it fills.
inline void build_exchange_strings(SuperFunctional& x, int ansatz, int deriv, int n_strings, int max_points,
                                   KernelWorker& kw, std::shared_ptr<ExchangeStrings>& xs) {
    kw.build(x, ansatz, deriv, batch_chunk(n_strings, max_points) * max_points);
    xs = std::make_shared<ExchangeStrings>();
    xs->build(*kw.worker, n_strings, max_points);
}

/// Per-string channel density tables of one thread: row s = string s, row n_strings =
/// the core partial sums every string opens on.
struct StringDensities {
    double** rho = nullptr;
    double** gx = nullptr;
    double** gy = nullptr;
    double** gz = nullptr;
    double** gam = nullptr;
    double** tau = nullptr;
    MicrostateChannelSums row(int s, int ansatz) const {
        MicrostateChannelSums c;
        c.rho = rho[s];
        if (ansatz >= 1) { c.gx = gx[s]; c.gy = gy[s]; c.gz = gz[s]; c.gamma = gam[s]; }
        if (ansatz >= 2) c.tau = tau[s];
        return c;
    }
    SpinPointValues spin(int s, int ansatz) const {
        SpinPointValues v;
        v.rho = rho[s];
        if (ansatz >= 1) { v.gx = gx[s]; v.gy = gy[s]; v.gz = gz[s]; }
        return v;
    }
};

/// One destination of a functional output on a block: output `name` of pair j lands at
/// (*base)[j] + slice * npoints. A name may be routed to several destinations.
struct OutputRoute {
    const char* name;
    int slice;
    const std::vector<double*>* base;
};

/// Functional outputs of the string pairs `pairs` on one block, chunked through the
/// batched worker and copied out along `routes`. With an exchange table (xs, the strings'
/// exchange on this block), the worker holds the correlation part only and the exchange
/// of every routed name is added from the table of the pair's alpha and beta strings by
/// the spin-scaling map of ExchangeStrings; null xs copies the worker's outputs as they
/// are.
inline void evaluate_string_pairs(KernelWorker& kw, int chunk, int npoints, int ansatz,
                                  const std::vector<std::pair<int, int>>& pairs, const StringDensities& sd,
                                  const std::vector<OutputRoute>& routes, const ExchangeStrings* xs) {
    auto& bin = kw.bin;
    double* brho_a = bin.at("RHO_A")->pointer();
    double* brho_b = bin.at("RHO_B")->pointer();
    double* bgaa = (ansatz >= 1) ? bin.at("GAMMA_AA")->pointer() : nullptr;
    double* bgab = (ansatz >= 1) ? bin.at("GAMMA_AB")->pointer() : nullptr;
    double* bgbb = (ansatz >= 1) ? bin.at("GAMMA_BB")->pointer() : nullptr;
    double* btau_a = (ansatz >= 2) ? bin.at("TAU_A")->pointer() : nullptr;
    double* btau_b = (ansatz >= 2) ? bin.at("TAU_B")->pointer() : nullptr;
    std::vector<ExchangeStrings::AddIn> add(routes.size());
    if (xs)
        for (size_t r = 0; r < routes.size(); ++r) add[r] = xs->add_in(routes[r].name);
    const int n = static_cast<int>(pairs.size());
    for (int c0 = 0; c0 < n; c0 += chunk) {
        const int nc = std::min(chunk, n - c0);
        for (int j = 0; j < nc; ++j)
            pack_string_point_values(npoints, ansatz, (size_t)j * npoints, pairs[c0 + j].first,
                                     pairs[c0 + j].second, sd.rho, sd.gx, sd.gy, sd.gz, sd.gam, sd.tau,
                                     brho_a, brho_b, bgaa, bgab, bgbb, btau_a, btau_b);
        auto mark = std::chrono::steady_clock::now();
        auto& vals = kw.worker->compute_functional(bin, nc * npoints);
        kw.t_functional += seconds_since(mark);
        mark = std::chrono::steady_clock::now();
        for (size_t r = 0; r < routes.size(); ++r) {
            const OutputRoute& route = routes[r];
            const ExchangeStrings::AddIn& a = add[r];
            double* src = vals.at(route.name)->pointer();
            for (int j = 0; j < nc; ++j) {
                double* dst = (*route.base)[c0 + j] + (size_t)route.slice * npoints;
                C_DCOPY(npoints, src + (size_t)j * npoints, 1, dst, 1);
                if (a.col_a >= 0)
                    C_DAXPY(npoints, a.weight, xs->row[pairs[c0 + j].first] + (size_t)a.col_a * npoints, 1, dst, 1);
                if (a.col_b >= 0)
                    C_DAXPY(npoints, a.weight, xs->row[pairs[c0 + j].second] + (size_t)a.col_b * npoints, 1, dst, 1);
            }
        }
        kw.t_copy += seconds_since(mark);
    }
}

/// Functional outputs of ids (every row of xs when null) on one block, chunked through the
/// unpolarized worker kw at each string's total densities (2 rho_s, 4 gamma_ss, 2 tau_s),
/// and copied into the table rows of xs (set_block done).
inline void evaluate_strings(KernelWorker& kw, int chunk, int npoints, int ansatz, const StringDensities& sd,
                             ExchangeStrings& xs, const std::vector<int>* ids = nullptr) {
    auto& bin = kw.bin;
    double* brho = bin.at("RHO_A")->pointer();
    double* bgam = (ansatz >= 1) ? bin.at("GAMMA_AA")->pointer() : nullptr;
    double* btau = (ansatz >= 2) ? bin.at("TAU_A")->pointer() : nullptr;
    const int n = ids ? static_cast<int>(ids->size()) : static_cast<int>(xs.row.size());
    const int ncol = xs.ncol();
    for (int c0 = 0; c0 < n; c0 += chunk) {
        const int nc = std::min(chunk, n - c0);
        for (int j = 0; j < nc; ++j) {
            const int s = ids ? (*ids)[c0 + j] : c0 + j;
            const size_t off = (size_t)j * npoints;
            for (int P = 0; P < npoints; ++P) brho[off + P] = 2.0 * sd.rho[s][P];
            if (ansatz >= 1)
                for (int P = 0; P < npoints; ++P) bgam[off + P] = 4.0 * sd.gam[s][P];
            if (ansatz >= 2)
                for (int P = 0; P < npoints; ++P) btau[off + P] = 2.0 * sd.tau[s][P];
        }
        auto mark = std::chrono::steady_clock::now();
        auto& vals = kw.worker->compute_functional(bin, nc * npoints);
        kw.t_functional += seconds_since(mark);
        mark = std::chrono::steady_clock::now();
        for (int c = 0; c < ncol; ++c) {
            double* src = vals.at(xs.columns[c].name)->pointer();
            for (int j = 0; j < nc; ++j) {
                const int s = ids ? (*ids)[c0 + j] : c0 + j;
                C_DCOPY(npoints, src + (size_t)j * npoints, 1, xs.row[s] + (size_t)c * npoints, 1);
            }
        }
        kw.t_copy += seconds_since(mark);
    }
}

/// Pointwise f_xc response kernel of one (alpha, beta) trial density pair at one base
/// density: the V and W terms of Johnson, B. G.; Fisch, M. J. J. Chem. Phys. 1994, 100,
/// 7429 (DOI 10.1063/1.466887), in the symmetrized form of psi4's UV::compute_Vx. With rho_k the
/// trial density of the spin and Gamma_k the trial gamma contractions
///   gamma_aak = 2 grad rho_ak . grad rho_a,  gamma_bbk = 2 grad rho_bk . grad rho_b,
///   gamma_abk = grad rho_ak . grad rho_b + grad rho_bk . grad rho_a,
/// the alpha coefficients are
///   a0 = 0.5 w [f_aa rho_ak + f_ab rho_bk
///             + f_{a,gaa} gamma_aak + f_{a,gab} gamma_abk + f_{a,gbb} gamma_bbk]
///   a  = w [2 f_gaa grad rho_ak + f_gab grad rho_bk + 2 t_aa grad rho_a + t_ab grad rho_b],
///   t_aa = f_{a,gaa} rho_ak + f_{b,gaa} rho_bk + f_{gaa,gaa} gamma_aak + f_{gaa,gab} gamma_abk + f_{gaa,gbb} gamma_bbk,
///   t_ab = f_{a,gab} rho_ak + f_{b,gab} rho_bk + f_{gaa,gab} gamma_aak + f_{gab,gab} gamma_abk + f_{gab,gbb} gamma_bbk,
/// and beta by the spin mirror; VxPoint holds a0/(ax,ay,az) for alpha, b0/(bx,by,bz) for beta.
struct VxPoint {
    double a0, ax, ay, az, at, b0, bx, by, bz, bt;
};

/// The tau-slice increments of the f_xc kernel at one point for a trial pair (rho_ak, rho_bk)
/// with trial gamma contractions (gamma_aak, gamma_abk, gamma_bbk) and t_ak, t_bk:
///   da  = f_{a,ta} t_ak + f_{a,tb} t_bk           (db: f_{b,ta}, f_{b,tb})
///   gaa = f_{gaa,ta} t_ak + f_{gaa,tb} t_bk       (gab, gbb likewise)
///   ta  = f_{a,ta} rho_ak + f_{b,ta} rho_bk + f_{gaa,ta} gamma_aak + f_{gab,ta} gamma_abk
///         + f_{gbb,ta} gamma_bbk + f_{ta,ta} t_ak + f_{ta,tb} t_bk   (tb by the spin mirror).
struct MetaPointIncrements {
    double da, db, gaa, gab, gbb, ta, tb;
};

VMICRO_POINT_INLINE MetaPointIncrements meta_point_increments(int P, const MetaKernelSlices& m, double rak,
                                                              double rbk, double gamma_aak, double gamma_abk,
                                                              double gamma_bbk, double tak, double tbk) {
    MetaPointIncrements r;
    r.da = m.f_a_ta[P] * tak + m.f_a_tb[P] * tbk;
    r.db = m.f_b_ta[P] * tak + m.f_b_tb[P] * tbk;
    r.gaa = m.f_gaa_ta[P] * tak + m.f_gaa_tb[P] * tbk;
    r.gab = m.f_gab_ta[P] * tak + m.f_gab_tb[P] * tbk;
    r.gbb = m.f_gbb_ta[P] * tak + m.f_gbb_tb[P] * tbk;
    r.ta = m.f_a_ta[P] * rak + m.f_b_ta[P] * rbk + m.f_gaa_ta[P] * gamma_aak + m.f_gab_ta[P] * gamma_abk +
           m.f_gbb_ta[P] * gamma_bbk + m.f_ta_ta[P] * tak + m.f_ta_tb[P] * tbk;
    r.tb = m.f_a_tb[P] * rak + m.f_b_tb[P] * rbk + m.f_gaa_tb[P] * gamma_aak + m.f_gab_tb[P] * gamma_abk +
           m.f_gbb_tb[P] * gamma_bbk + m.f_ta_tb[P] * tak + m.f_tb_tb[P] * tbk;
    return r;
}

/// The GGA kernel at one point (VxPoint contract above), wl the effective weight. With
/// Meta the meta-GGA terms are added from the tau slices m and the trial t_ak, t_bk of
/// the pair: the tau chain of the V and W coefficients,
///   a0 += 0.5 w [f_{a,ta} t_ak + f_{a,tb} t_bk],
///   t_aa += f_{gaa,ta} t_ak + f_{gaa,tb} t_bk   (t_ab, t_bb likewise),
/// and the coefficient of the tau term itself, V^a += sum_P a_t grad phi_m . grad phi_n,
///   a_t = w [f_{a,ta} rho_ak + f_{b,ta} rho_bk + f_{gaa,ta} gamma_aak + f_{gab,ta} gamma_abk
///          + f_{gbb,ta} gamma_bbk + f_{ta,ta} t_ak + f_{ta,tb} t_bk],
/// beta by the spin mirror (VxPoint at / bt). The first tau derivative does not appear:
/// the tau term of the potential carries no explicit density.
template <bool Meta>
VMICRO_POINT_INLINE VxPoint vx_gga_point(int P, double wl, const LdaKernelSlices& l, const GgaKernelSlices& s,
                                         const MetaKernelSlices& m, const SpinPointValues& rho_a,
                                         const SpinPointValues& rho_b, const SpinPointValues& rho_ak,
                                         const SpinPointValues& rho_bk) {
    const double rak = rho_ak.rho[P], rbk = rho_bk.rho[P];
    const double gax = rho_a.gx[P], gay = rho_a.gy[P], gaz = rho_a.gz[P];
    const double gbx = rho_b.gx[P], gby = rho_b.gy[P], gbz = rho_b.gz[P];
    const double gakx = rho_ak.gx[P], gaky = rho_ak.gy[P], gakz = rho_ak.gz[P];
    const double gbkx = rho_bk.gx[P], gbky = rho_bk.gy[P], gbkz = rho_bk.gz[P];
    const double gamma_aak = 2.0 * (gakx * gax + gaky * gay + gakz * gaz);
    const double gamma_bbk = 2.0 * (gbkx * gbx + gbky * gby + gbkz * gbz);
    const double gamma_abk = gakx * gbx + gaky * gby + gakz * gbz + gbkx * gax + gbky * gay + gbkz * gaz;

    // V terms and the phi coefficient of the rho-gamma cross derivatives.
    double a0 = l.f_aa[P] * rak + l.f_ab[P] * rbk + s.f_a_gaa[P] * gamma_aak + s.f_a_gab[P] * gamma_abk +
                s.f_a_gbb[P] * gamma_bbk;
    double b0 = l.f_bb[P] * rbk + l.f_ab[P] * rak + s.f_b_gaa[P] * gamma_aak + s.f_b_gab[P] * gamma_abk +
                s.f_b_gbb[P] * gamma_bbk;

    // W terms: the grad phi coefficients.
    double t_aa = s.f_a_gaa[P] * rak + s.f_b_gaa[P] * rbk + s.f_gaa_gaa[P] * gamma_aak +
                  s.f_gaa_gab[P] * gamma_abk + s.f_gaa_gbb[P] * gamma_bbk;
    double t_ab = s.f_a_gab[P] * rak + s.f_b_gab[P] * rbk + s.f_gaa_gab[P] * gamma_aak +
                  s.f_gab_gab[P] * gamma_abk + s.f_gab_gbb[P] * gamma_bbk;
    double t_bb = s.f_a_gbb[P] * rak + s.f_b_gbb[P] * rbk + s.f_gaa_gbb[P] * gamma_aak +
                  s.f_gab_gbb[P] * gamma_abk + s.f_gbb_gbb[P] * gamma_bbk;

    VxPoint t;
    if (Meta) {
        const MetaPointIncrements inc =
            meta_point_increments(P, m, rak, rbk, gamma_aak, gamma_abk, gamma_bbk, rho_ak.t[P], rho_bk.t[P]);
        a0 += inc.da;
        b0 += inc.db;
        t_aa += inc.gaa;
        t_ab += inc.gab;
        t_bb += inc.gbb;
        t.at = wl * inc.ta;
        t.bt = wl * inc.tb;
    } else {
        t.at = 0.0;
        t.bt = 0.0;
    }
    t.a0 = 0.5 * wl * a0;
    t.b0 = 0.5 * wl * b0;
    const double vgaa2 = 2.0 * s.v_gaa[P], vgbb2 = 2.0 * s.v_gbb[P], vgab = s.v_gab[P];
    const double taa2 = 2.0 * t_aa, tbb2 = 2.0 * t_bb;
    t.ax = wl * (vgaa2 * gakx + vgab * gbkx + taa2 * gax + t_ab * gbx);
    t.ay = wl * (vgaa2 * gaky + vgab * gbky + taa2 * gay + t_ab * gby);
    t.az = wl * (vgaa2 * gakz + vgab * gbkz + taa2 * gaz + t_ab * gbz);
    t.bx = wl * (vgbb2 * gbkx + vgab * gakx + tbb2 * gbx + t_ab * gax);
    t.by = wl * (vgbb2 * gbky + vgab * gaky + tbb2 * gby + t_ab * gay);
    t.bz = wl * (vgbb2 * gbkz + vgab * gakz + tbb2 * gbz + t_ab * gaz);
    return t;
}

/// The GGA (and with Meta the meta-GGA) part of vx_point_accumulate: rows of
/// coef_channel_count(ansatz) slices, the tau coefficient in the fifth.
template <bool Meta>
inline void vx_gga_accumulate(int npoints, const double* w_eff, double scale, const LdaKernelSlices& l,
                              const GgaKernelSlices& s, const MetaKernelSlices& m, const SpinPointValues& rho_a,
                              const SpinPointValues& rho_b, const SpinPointValues& rho_ak,
                              const SpinPointValues& rho_bk, int max_points, double* acc_a, double* acc_b) {
    double* ax = acc_a + max_points;
    double* ay = acc_a + 2 * max_points;
    double* az = acc_a + 3 * max_points;
    double* at = acc_a + 4 * max_points;
    if (acc_a == acc_b) {
#pragma omp simd
        for (int P = 0; P < npoints; ++P) {
            const double wl = scale * w_eff[P];
            const VxPoint t = vx_gga_point<Meta>(P, wl, l, s, m, rho_a, rho_b, rho_ak, rho_bk);
            acc_a[P] += t.a0 + t.b0;
            ax[P] += t.ax + t.bx;
            ay[P] += t.ay + t.by;
            az[P] += t.az + t.bz;
            if (Meta) at[P] += t.at + t.bt;
        }
        return;
    }
    double* bx = acc_b + max_points;
    double* by = acc_b + 2 * max_points;
    double* bz = acc_b + 3 * max_points;
    double* bt = acc_b + 4 * max_points;
#pragma omp simd
    for (int P = 0; P < npoints; ++P) {
        const double wl = scale * w_eff[P];
        const VxPoint t = vx_gga_point<Meta>(P, wl, l, s, m, rho_a, rho_b, rho_ak, rho_bk);
        acc_a[P] += t.a0;
        ax[P] += t.ax;
        ay[P] += t.ay;
        az[P] += t.az;
        acc_b[P] += t.b0;
        bx[P] += t.bx;
        by[P] += t.by;
        bz[P] += t.bz;
        if (Meta) {
            at[P] += t.at;
            bt[P] += t.bt;
        }
    }
}

/// Accumulates the f_xc kernel of npoints against one trial density pair (rho_ak, rho_bk)
/// (LDA inline below; GGA and meta-GGA vx_gga_point) onto the string coefficient rows of
/// the two spins: acc_a += scale (a0, a[, a_t])^alpha and acc_b += scale (a0, a[, a_t])^beta,
/// each row [ng][max_points] with ng = coef_channel_count(ansatz); when acc_a and acc_b are
/// the same row (a microstate whose two strings coincide) it receives the sum of both
/// spins. w_eff is the quadrature weight screened for this microstate: zero where
/// rho_a + rho_b is at or below the cutoff, so such points contribute nothing (LibXC
/// zero-fills every derivative at zero density, so no product is undefined). k[j] is
/// slice j (KernelSlice order) on the block.
inline void vx_point_accumulate(int npoints, int ansatz, const double* w_eff, double scale,
                                const SpinPointValues& rho_a, const SpinPointValues& rho_b,
                                const double* const* k,
                                const SpinPointValues& rho_ak, const SpinPointValues& rho_bk,
                                int max_points, double* acc_a, double* acc_b) {
    // Every stream is indexed by P alone (the two output rows either coincide or are
    // disjoint), so the point loops carry no dependence and are declared simd.
    const LdaKernelSlices l = unpack_lda_slices(k);
    if (ansatz < 1) {
        if (acc_a == acc_b) {
#pragma omp simd
            for (int P = 0; P < npoints; ++P) {
                const double wl = 0.5 * scale * w_eff[P];
                const double ta = wl * (l.f_aa[P] * rho_ak.rho[P] + l.f_ab[P] * rho_bk.rho[P]);
                const double tb = wl * (l.f_bb[P] * rho_bk.rho[P] + l.f_ab[P] * rho_ak.rho[P]);
                acc_a[P] += ta + tb;
            }
        } else {
#pragma omp simd
            for (int P = 0; P < npoints; ++P) {
                const double wl = 0.5 * scale * w_eff[P];
                acc_a[P] += wl * (l.f_aa[P] * rho_ak.rho[P] + l.f_ab[P] * rho_bk.rho[P]);
                acc_b[P] += wl * (l.f_bb[P] * rho_bk.rho[P] + l.f_ab[P] * rho_ak.rho[P]);
            }
        }
        return;
    }
    const GgaKernelSlices s = unpack_gga_slices(k);
    if (ansatz >= 2) {
        const MetaKernelSlices m = unpack_meta_slices(k);
        vx_gga_accumulate<true>(npoints, w_eff, scale, l, s, m, rho_a, rho_b, rho_ak, rho_bk, max_points, acc_a, acc_b);
    } else {
        const MetaKernelSlices m = {};
        vx_gga_accumulate<false>(npoints, w_eff, scale, l, s, m, rho_a, rho_b, rho_ak, rho_bk, max_points, acc_a, acc_b);
    }
}

/// Gradient coefficients of the XC potential at one (alpha, beta) density pair,
///   vec^a = 2 v_gaa grad rho_a + v_gab grad rho_b,   vec^b = 2 v_gbb grad rho_b + v_gab grad rho_a,
/// so that with the quadrature weight w the potential of spin s on the block is
/// V^s = phi^T T + T^T phi with T_P = w (0.5 v_rho^s phi_P + vec^s . grad phi_P). GGA only;
/// vec_a[d] / vec_b[d] receive component d, unweighted.
inline void potential_gradient_vectors(int npoints, const double* v_gaa, const double* v_gab, const double* v_gbb,
                                       const SpinPointValues& rho_a, const SpinPointValues& rho_b,
                                       double* const* vec_a, double* const* vec_b) {
    const double* ga[3] = {rho_a.gx, rho_a.gy, rho_a.gz};
    const double* gb[3] = {rho_b.gx, rho_b.gy, rho_b.gz};
    for (int d = 0; d < 3; ++d) {
        double* va = vec_a[d];
        double* vb = vec_b[d];
        for (int P = 0; P < npoints; ++P) {
            va[P] = 2.0 * v_gaa[P] * ga[d][P] + v_gab[P] * gb[d][P];
            vb[P] = 2.0 * v_gbb[P] * gb[d][P] + v_gab[P] * ga[d][P];
        }
    }
}

/// Where a table of point coefficients keeps the (a0, ax, ay, az[, a_t]) of point P of
/// class cls of set p: a0 at p*set_stride + cls*cls_stride + P*pt_stride, component d at
/// comp_stride beyond. The class-row sweeps hold planar tables [set][cls][ng][max_points]
/// (pt_stride 1, comp_stride max_points); the microstate MO sweep holds one class per
/// slice with the four components of a point side by side (pt_stride 4, comp_stride 1).
struct CoefLayout {
    size_t set_stride = 0;
    size_t cls_stride = 0;
    int pt_stride = 1;
    int comp_stride = 0;
};

/// The basis values of a block and, for GGA, their gradient stacked along the points:
/// phi4 row d*npoints + P holds {phi, phi_x, phi_y, phi_z}_d[P][0..nlocal), so that the
/// four contractions of project_class_rows run as one DGEMM over nb*npoints. Built once
/// per block; phi4 has at least nb*npoints rows (nb = basis_channel_count).
inline void stack_basis_values(int npoints, int nlocal, int ansatz, double** phi, double** phix, double** phiy,
                               double** phiz, double** phi4) {
    double** src[4] = {phi, phix, phiy, phiz};
    const int nb = basis_channel_count(ansatz);
    for (int d = 0; d < nb; ++d)
        for (int P = 0; P < npoints; ++P) std::copy(src[d][P], src[d][P] + nlocal, phi4[(size_t)d * npoints + P]);
}

/// Rows over the block's local AO index from point tables Q (q0, q_x, q_y, q_z of every
/// row, columns [0, rows) at stride ldq of Q4 row d*npoints + P):
///   out[r][nu] = sum_d sum_P Q4[d*npoints + P][r] phid[P][nu],   phid = phi, phi_x, phi_y, phi_z,
/// over nb = basis_channel_count(ansatz) components; out rows have stride max_functions.
/// With phi4 (stack_basis_values) the components go as one product over nb npoints,
/// otherwise one per component reading phi, phi_x, phi_y, phi_z (row stride coll_funcs).
inline void project_q_rows(int npoints, int nlocal, int ansatz, int rows, const double* Q, int ldq, int coll_funcs,
                           int max_functions, double** phi, double** phix, double** phiy, double** phiz,
                           double** phi4, double* out) {
    const int nb = basis_channel_count(ansatz);
    double* Qm = const_cast<double*>(Q);
    if (phi4) {
        C_DGEMM('T', 'N', rows, nlocal, nb * npoints, 1.0, Qm, ldq, phi4[0], max_functions, 0.0, out,
                max_functions);
        return;
    }
    double** phi_d[4] = {phi, phix, phiy, phiz};
    for (int d = 0; d < nb; ++d)
        C_DGEMM('T', 'N', rows, nlocal, npoints, 1.0, Qm + (size_t)d * npoints * ldq, ldq, phi_d[d][0], coll_funcs,
                d ? 1.0 : 0.0, out, max_functions);
}

/// MO rows of class potentials on a block over npat coefficient sets. With
/// V_cls = phi^T T + T^T phi and T_P = a0 phi_P + a . grad phi_P, row o of C^T V_cls
/// (built from o's own class coefficients a0_cls, a_cls) is
///   sum_P [q0_o(P) phi[P][nu] + q_o(P) . grad phi[P][nu]],
///   q0_o = 2 a0_cls chi_o + a_cls . grad chi_o,  q_o = chi_o a_cls,
/// and the meta-GGA tau term V_cls += sum_P a_t grad phi . grad phi^T adds a_t grad chi_o
/// to q_o. Products over the points: Q4 row d*npoints + P holds component d of (q0, q_x,
/// q_y, q_z) for every row (ldq >= npat n_p), and wa receives the rows over the block's
/// local AO index, row (p, o) at p*set_rows + row0 + o. With phi4 (the basis values
/// stacked along the points, stack_basis_values) the nb basis components go as one
/// product over nb npoints; without it one product per component reads phi, phi_x, phi_y,
/// phi_z (row stride coll_funcs) directly. The n_p rows of a set are the chi columns
/// [chi0, chi0 + n_p), row o reading class 0 (core) for o < Ncore and class 1 + (o -
/// Ncore) beyond. acc holds the coefficients in the given layout.
inline void project_class_rows(int npoints, int nlocal, int n_p, int Ncore, int ansatz, int npat, const double* acc,
                               const CoefLayout& lay, int chi0, int coll_funcs, int max_functions, double** phi,
                               double** phix, double** phiy, double** phiz, double** phi4, double** chi,
                               double** chix, double** chiy, double** chiz, double** Q4, int ldq, int set_rows,
                               int row0, double** wa) {
    double** Qx = Q4 + npoints;
    double** Qy = Q4 + 2 * npoints;
    double** Qz = Q4 + 3 * npoints;
    for (int P = 0; P < npoints; ++P) {
        const double* ch = chi[P] + chi0;
        const double* cx = (ansatz >= 1) ? chix[P] + chi0 : nullptr;
        const double* cy = (ansatz >= 1) ? chiy[P] + chi0 : nullptr;
        const double* cz = (ansatz >= 1) ? chiz[P] + chi0 : nullptr;
        for (int p = 0; p < npat; ++p) {
            const double* ac = acc + (size_t)p * lay.set_stride + (size_t)P * lay.pt_stride;
            double* q0 = Q4[P] + (size_t)p * n_p;
            for (int o = 0; o < n_p; ++o) {
                const int cls = (o < Ncore) ? 0 : 1 + (o - Ncore);
                const double* a = ac + (size_t)cls * lay.cls_stride;
                if (ansatz >= 2) {
                    const double ax = a[lay.comp_stride], ay = a[2 * lay.comp_stride], az = a[3 * lay.comp_stride];
                    const double at = a[4 * lay.comp_stride];
                    q0[o] = 2.0 * a[0] * ch[o] + ax * cx[o] + ay * cy[o] + az * cz[o];
                    Qx[P][(size_t)p * n_p + o] = ax * ch[o] + at * cx[o];
                    Qy[P][(size_t)p * n_p + o] = ay * ch[o] + at * cy[o];
                    Qz[P][(size_t)p * n_p + o] = az * ch[o] + at * cz[o];
                } else if (ansatz >= 1) {
                    const double ax = a[lay.comp_stride], ay = a[2 * lay.comp_stride], az = a[3 * lay.comp_stride];
                    q0[o] = 2.0 * a[0] * ch[o] + ax * cx[o] + ay * cy[o] + az * cz[o];
                    Qx[P][(size_t)p * n_p + o] = ax * ch[o];
                    Qy[P][(size_t)p * n_p + o] = ay * ch[o];
                    Qz[P][(size_t)p * n_p + o] = az * ch[o];
                } else {
                    q0[o] = 2.0 * a[0] * ch[o];
                }
            }
        }
    }
    // Contiguous output rows (a set's rows are all of its wa rows) take one product over
    // every set; otherwise one per set.
    const int nsets = (set_rows == n_p) ? 1 : npat;
    const int rows = (set_rows == n_p) ? npat * n_p : n_p;
    for (int p = 0; p < nsets; ++p)
        project_q_rows(npoints, nlocal, ansatz, rows, Q4[0] + (size_t)p * n_p, ldq, coll_funcs, max_functions, phi,
                       phix, phiy, phiz, phi4, wa[(size_t)p * set_rows + row0]);
}

/// Point tables of the MO rows of one pattern with carriers on a block: the pattern's
/// coefficient sets sit in acc at set stride lay.set_stride, set 0 the core class and set
/// 1 + pair_index(p, q) the symmetric set B_pq (B_qp = B_pq). Active row Ncore + p sums
/// over every active q:
///   q0_p = sum_q (2 B0_pq chi_q + B_pq . grad chi_q),  q_p = sum_q (B_pq chi_q + Bt_pq grad chi_q),
/// the row of sum_q B_pq (C^T V[B_pq])[Ncore+q] by linearity; core row o < Ncore reads set
/// 0 (q0_o = 2 a0 chi_o + a . grad chi_o, q_o = a chi_o + a_t grad chi_o) and is
/// tabulated only from o_lo = 0 (o_lo = Ncore leaves them out). Q4 column o holds row o
/// (ldq >= n_p); planar acc (pt_stride 1).
inline void pattern_pair_tables(int npoints, int Ncore, int nact, int ansatz, int o_lo, const double* acc,
                                const CoefLayout& lay, double** chi, double** chix, double** chiy, double** chiz,
                                double** Q4) {
    double** Qx = Q4 + npoints;
    double** Qy = Q4 + 2 * npoints;
    double** Qz = Q4 + 3 * npoints;
    const int cs = lay.comp_stride;
    for (int P = 0; P < npoints; ++P) {
        const double* ch = chi[P];
        const double* cx = (ansatz >= 1) ? chix[P] : nullptr;
        const double* cy = (ansatz >= 1) ? chiy[P] : nullptr;
        const double* cz = (ansatz >= 1) ? chiz[P] : nullptr;
        double* q0 = Q4[P];
        // Accumulates the terms of coefficient set a against chi column o into row r.
        auto add = [&](int r, const double* a, int o) {
            if (ansatz >= 1) {
                const double ax = a[cs], ay = a[2 * cs], az = a[3 * cs];
                q0[r] += 2.0 * a[0] * ch[o] + ax * cx[o] + ay * cy[o] + az * cz[o];
                double qx = ax * ch[o], qy = ay * ch[o], qz = az * ch[o];
                if (ansatz >= 2) {
                    const double at = a[4 * cs];
                    qx += at * cx[o];
                    qy += at * cy[o];
                    qz += at * cz[o];
                }
                Qx[P][r] += qx;
                Qy[P][r] += qy;
                Qz[P][r] += qz;
            } else {
                q0[r] += 2.0 * a[0] * ch[o];
            }
        };
        const int n_p = Ncore + nact;
        for (int r = o_lo; r < n_p; ++r) {
            q0[r] = 0.0;
            if (ansatz >= 1) Qx[P][r] = Qy[P][r] = Qz[P][r] = 0.0;
        }
        const double* a_core = acc + (size_t)P * lay.pt_stride;
        for (int o = o_lo; o < Ncore; ++o) add(o, a_core, o);
        for (int p = 0; p < nact; ++p) {
            for (int q = 0; q < nact; ++q) {
                const int k = (p <= q) ? reks::pair_index(p, q, nact) : reks::pair_index(q, p, nact);
                add(Ncore + p, a_core + (size_t)(1 + k) * lay.set_stride, Ncore + q);
            }
        }
    }
}

/// Rows that share one coefficient set go through project_core_rows from this many rows
/// on: below it the per-set U build (7 nlocal per point, vector rate) outweighs the
/// halved products. Meta-GGA rows stay on project_class_rows: their tau term a_t grad
/// chi_o . grad phi would need three more products per set than the stacked
/// four-component one.
constexpr int kSharedCoreRows = 16;
inline bool shared_core_rows(int Ncore, int ansatz) { return ansatz < 2 && Ncore >= kSharedCoreRows; }

/// Work of project_core_rows for up to cap coefficient sets at once on a block of
/// max_points points and max_functions local functions, Ncore rows per set: U
/// [max_points][cap nlocal], Vc [max_points][cap Ncore], W [Ncore][cap nlocal] and Y [cap
/// Ncore][nlocal], packed to the block's nlocal. cap is what the budget holds, at least
/// one set; project_core_rows runs its sets in batches of cap. The budget keeps a
/// batch's operands in the thread's share of the L2 (the products are shallow, k =
/// npoints): a 64 MiB batch ran the flush of a (6,6) SI set 5 % slower than the
/// per-set form, 4 MiB 15 % faster.
struct CoreRowWork {
    static constexpr size_t kBudgetBytes = (size_t)4 << 20;
    int cap = 0;
    std::vector<double> U, Vc, W, Y;
    /// Sets the budget holds for this block shape, at least one.
    static int sets_within(int max_points, int max_functions, int Ncore, size_t budget_bytes = kBudgetBytes) {
        const size_t per_set = (size_t)max_points * (max_functions + Ncore) + (size_t)2 * max_functions * Ncore;
        return std::max<int>(1, static_cast<int>(budget_bytes / (sizeof(double) * per_set)));
    }
    void allocate(int max_points, int max_functions, int Ncore, size_t budget_bytes = kBudgetBytes) {
        cap = sets_within(max_points, max_functions, Ncore, budget_bytes);
        U.assign((size_t)max_points * cap * max_functions, 0.0);
        Vc.assign((size_t)max_points * cap * Ncore, 0.0);
        W.assign((size_t)Ncore * cap * max_functions, 0.0);
        Y.assign((size_t)cap * Ncore * max_functions, 0.0);
    }
    size_t doubles() const { return U.size() + Vc.size() + W.size() + Y.size(); }
};

/// The rows of npat coefficient sets on a block when all of a set's rows read the same
/// class (a0, a): the core rows of the class potentials (the core class), or every row
/// of a microstate potential. With
///   U[P][p nlocal + nu] = 2 a0_p phi_nu + a_p . grad phi_nu,    Vc[P][p Ncore + o] = a_p . grad chi_o,
/// the rows of every set come from two products over the points,
///   W = chi_rows^T U  (Ncore x (npat nlocal)),    Y = Vc^T phi  ((npat Ncore) x nlocal),
///   wa[p set_rows + row0 + o][nu] = W[o][p nlocal + nu] + Y[p Ncore + o][nu],
/// half the flops of the stacked four-component product of project_class_rows, both
/// slices contiguous in nu. The sets are batched so that the long side of each product
/// is npat times a set's (a per-set product runs at about half the rate; with the
/// batch the narrow chi^T operand as m costs nothing). The Ncore rows read the chi
/// columns [chi0, chi0 + Ncore); chi rows have stride ldchi and phi rows coll_funcs.
/// Sets beyond work.cap go in further batches.
inline void project_core_rows(int npoints, int nlocal, int Ncore, int ansatz, int npat, const double* acc,
                              const CoefLayout& lay, int chi0, int coll_funcs, double** phi, double** phix,
                              double** phiy, double** phiz, double** chi, double** chix, double** chiy,
                              double** chiz, int ldchi, CoreRowWork& work, int set_rows, int row0, double** wa) {
    for (int p0 = 0; p0 < npat; p0 += work.cap) {
        const int nb = std::min(work.cap, npat - p0);
        const size_t ldu = (size_t)nb * nlocal;
        const size_t ldv = (size_t)nb * Ncore;
        double* U = work.U.data();
        double* Vc = work.Vc.data();
        double* W = work.W.data();
        double* Y = work.Y.data();
        for (int P = 0; P < npoints; ++P) {
            const double* f = phi[P];
            double* u = U + (size_t)P * ldu;
            for (int p = 0; p < nb; ++p) {
                const double* a = acc + (size_t)(p0 + p) * lay.set_stride + (size_t)P * lay.pt_stride;
                const double a0 = 2.0 * a[0];
                double* up = u + (size_t)p * nlocal;
                if (ansatz >= 1) {
                    const double ax = a[lay.comp_stride], ay = a[2 * lay.comp_stride], az = a[3 * lay.comp_stride];
                    const double* fx = phix[P]; const double* fy = phiy[P]; const double* fz = phiz[P];
                    for (int k = 0; k < nlocal; ++k) up[k] = a0 * f[k] + ax * fx[k] + ay * fy[k] + az * fz[k];
                    const double* cx = chix[P] + chi0; const double* cy = chiy[P] + chi0; const double* cz = chiz[P] + chi0;
                    double* vp = Vc + (size_t)P * ldv + (size_t)p * Ncore;
                    for (int o = 0; o < Ncore; ++o) vp[o] = ax * cx[o] + ay * cy[o] + az * cz[o];
                } else {
                    for (int k = 0; k < nlocal; ++k) up[k] = a0 * f[k];
                }
            }
        }
        C_DGEMM('T', 'N', Ncore, nb * nlocal, npoints, 1.0, chi[0] + chi0, ldchi, U, ldu, 0.0, W, ldu);
        if (ansatz >= 1) C_DGEMM('T', 'N', nb * Ncore, nlocal, npoints, 1.0, Vc, ldv, phi[0], coll_funcs, 0.0, Y, nlocal);
        for (int p = 0; p < nb; ++p) {
            double** out = wa + (size_t)(p0 + p) * set_rows + row0;
            for (int o = 0; o < Ncore; ++o) {
                double* row = out[o];
                const double* w = W + (size_t)o * ldu + (size_t)p * nlocal;
                if (ansatz >= 1) {
                    const double* y = Y + ((size_t)p * Ncore + o) * nlocal;
                    for (int k = 0; k < nlocal; ++k) row[k] = w[k] + y[k];
                } else {
                    std::copy(w, w + nlocal, row);
                }
            }
        }
    }
}

/// Adds nq rows over the block's local AO index (wa, from the row projections) onto the
/// global AO columns of the rows at wrows ([nq][nbf]).
inline void scatter_local_rows(int nq, int nlocal, int nbf, const std::vector<int>& function_map, double** wa,
                               double* wrows) {
    for (int r = 0; r < nq; ++r) {
        double* row = wrows + (size_t)r * nbf;
        for (int k = 0; k < nlocal; ++k) row[function_map[k]] += wa[r][k];
    }
}

/// Rank-structured pieces of one response column on a block: with lam = phi CY_occ the
/// trial density of a microstate is a sum over its occupied orbitals of
///   rho_o = 2 lam_o chi_o,  grad rho_o = 2 (grad lam_o chi_o + lam_o grad chi_o),
///   t_o = 2 grad lam_o . grad chi_o   (meta-GGA, t = 2 tau),
/// summed once over the core class and kept per active orbital. The column's lam covers
/// the occupied window [lo, lo + n) and sits at columns [lam0, lam0 + n) of the lam rows,
/// occupied MO o at lam0 + o - lo; orbitals outside the window contribute nothing. pc
/// holds [1+nact][ng][max_points] with ng = coef_channel_count(ansatz): value, (x, y, z), (t).
inline void response_pieces(int npoints, int Ncore, int nact, int lo, int n, int ansatz, int max_points,
                            double** chi, double** chix, double** chiy, double** chiz,
                            double** lam, double** lamx, double** lamy, double** lamz, int lam0, double* pc) {
    const int ng = coef_channel_count(ansatz);
    const size_t cls_stride = (size_t)ng * max_points;
    std::fill(pc, pc + (size_t)(1 + nact) * cls_stride, 0.0);
    // Window ranges: core orbitals [lo, c1), active orbitals Ncore + i for i in [a0, a1);
    // orbital o reads chi column o and lam column o - lo of the window.
    const int c1 = std::min(Ncore, lo + n);
    const int a0 = std::max(0, lo - Ncore);
    const int a1 = std::max(a0, std::min(nact, lo + n - Ncore));
    for (int P = 0; P < npoints; ++P) {
        const double* ch = chi[P];
        const double* lm = lam[P] + lam0;
        double* core = pc + P;
        for (int o = lo; o < c1; ++o) core[0] += 2.0 * lm[o - lo] * ch[o];
        for (int i = a0; i < a1; ++i) {
            const int o = Ncore + i;
            pc[(size_t)(1 + i) * cls_stride + P] = 2.0 * lm[o - lo] * ch[o];
        }
        if (ansatz >= 1) {
            const double* cx = chix[P]; const double* cy = chiy[P]; const double* cz = chiz[P];
            const double* lx = lamx[P] + lam0; const double* ly = lamy[P] + lam0; const double* lz = lamz[P] + lam0;
            for (int o = lo; o < c1; ++o) {
                const int w = o - lo;
                core[max_points] += 2.0 * (lx[w] * ch[o] + lm[w] * cx[o]);
                core[2 * max_points] += 2.0 * (ly[w] * ch[o] + lm[w] * cy[o]);
                core[3 * max_points] += 2.0 * (lz[w] * ch[o] + lm[w] * cz[o]);
            }
            for (int i = a0; i < a1; ++i) {
                const int o = Ncore + i;
                const int w = o - lo;
                double* pi = pc + (size_t)(1 + i) * cls_stride + P;
                pi[max_points] = 2.0 * (lx[w] * ch[o] + lm[w] * cx[o]);
                pi[2 * max_points] = 2.0 * (ly[w] * ch[o] + lm[w] * cy[o]);
                pi[3 * max_points] = 2.0 * (lz[w] * ch[o] + lm[w] * cz[o]);
            }
        }
        if (ansatz >= 2) {
            const double* cx = chix[P]; const double* cy = chiy[P]; const double* cz = chiz[P];
            const double* lx = lamx[P] + lam0; const double* ly = lamy[P] + lam0; const double* lz = lamz[P] + lam0;
            for (int o = lo; o < c1; ++o) {
                const int w = o - lo;
                core[4 * max_points] += 2.0 * (lx[w] * cx[o] + ly[w] * cy[o] + lz[w] * cz[o]);
            }
            for (int i = a0; i < a1; ++i) {
                const int o = Ncore + i;
                const int w = o - lo;
                pc[(size_t)(1 + i) * cls_stride + 4 * max_points + P] =
                    2.0 * (lx[w] * cx[o] + ly[w] * cy[o] + lz[w] * cz[o]);
            }
        }
    }
}

/// Class-to-string and string-to-class maps of one block through the string incidence
/// matrix Occ [n_strings][1 + nact] (column 0 = 1 for the core class, column 1 + i the
/// occupation of active orbital i in the string). Rows of both layouts are ng slices of
/// max_points; the maps act on the first npoints of every slice.
///   string rows from class rows:  str[s][g] = sum_cls Occ[s][cls] cls_rows[cls][g]
///     (the trial density of a string from a column's pieces: rho_core + sum_i occ_i rho_i)
///   class rows from string rows:  cls[c][g] = sum_s Occ[s][c] str_rows[s][g]
///     (the class fold of string accumulators: the core class collects every string, active
///     class i the strings occupying orbital i)
inline void strings_from_classes(int npoints, int nact, int ng, int max_points, int n_strings, const double* Occ,
                                 const double* cls_rows, double* str_rows) {
    const int stride = ng * max_points;
    for (int g = 0; g < ng; ++g)
        C_DGEMM('N', 'N', n_strings, npoints, 1 + nact, 1.0, const_cast<double*>(Occ), 1 + nact,
                const_cast<double*>(cls_rows) + (size_t)g * max_points, stride, 0.0, str_rows + (size_t)g * max_points,
                stride);
}

inline void classes_from_strings(int npoints, int nact, int ng, int max_points, int n_strings, const double* Occ,
                                 const double* str_rows, double* cls_rows) {
    const int stride = ng * max_points;
    for (int g = 0; g < ng; ++g)
        C_DGEMM('T', 'N', 1 + nact, npoints, n_strings, 1.0, const_cast<double*>(Occ), 1 + nact,
                const_cast<double*>(str_rows) + (size_t)g * max_points, stride, 0.0, cls_rows + (size_t)g * max_points,
                stride);
}

/// Adds weight x the per-spin values of one microstate and, when given, the per-spin
/// increments to the string rows of its two spins, one pass per row:
///   dst_a[g] += weight src_a[g] + add_a[g],   dst_b likewise,
/// for ng slices (dst rows of max_points, src and add slices given per g; dst_a and dst_b
/// may be the same row). With add given, weight == 0 skips the src part.
inline void accumulate_string_pair(int npoints, int ng, int max_points, double weight, const double* const* src_a,
                                   const double* const* src_b, double* dst_a, double* dst_b,
                                   const double* const* add_a = nullptr, const double* const* add_b = nullptr) {
    auto row = [&](double* d, const double* s, const double* a) {
        if (!a) {
            for (int P = 0; P < npoints; ++P) d[P] += weight * s[P];
        } else if (weight == 0.0) {
            for (int P = 0; P < npoints; ++P) d[P] += a[P];
        } else {
            for (int P = 0; P < npoints; ++P) {
                d[P] += weight * s[P];
                d[P] += a[P];
            }
        }
    };
    for (int g = 0; g < ng; ++g) {
        row(dst_a + (size_t)g * max_points, src_a[g], add_a ? add_a[g] : nullptr);
        row(dst_b + (size_t)g * max_points, src_b[g], add_b ? add_b[g] : nullptr);
    }
}

/// Packed products of the active MO values on a block, X [(p, q)][g][npoints], p <= q in
/// reks::pair_index order (row stride ng npoints, ng = coef_channel_count(ansatz)). A
/// symmetric aggregate A (packed as Apack) gives its carrier trial density
/// sum_(pq) Apack[(pq)] X[(pq)][g][P]:
///   rho     = <A, chi chi^T>:                     X = chi_p^2 (p = q),  2 chi_p chi_q (p < q)
///   grad_d  = <A, chi d_d chi^T + d_d chi chi^T>: X = 2 chi_p d_d chi_p,  2 (chi_p d_d chi_q + chi_q d_d chi_p)
///   t       = <A, sum_d d_d chi d_d chi^T>:       X = sum_d (d_d chi_p)^2,  2 sum_d d_d chi_p d_d chi_q
/// chi rows are the block's MO values (active columns from Ncore).
inline void carrier_products(int npoints, int Ncore, int nact, int ansatz, double** chi, double** chix,
                             double** chiy, double** chiz, double* X) {
    const size_t ldx = (size_t)coef_channel_count(ansatz) * npoints;
    const size_t n1 = npoints, n2 = 2 * (size_t)npoints, n3 = 3 * (size_t)npoints, n4 = 4 * (size_t)npoints;
    for (int P = 0; P < npoints; ++P) {
        const double* c = chi[P] + Ncore;
        double* x = X + P;
        if (ansatz < 1) {
            for (int p = 0; p < nact; ++p) {
                x[0] = c[p] * c[p];
                x += ldx;
                for (int q = p + 1; q < nact; ++q, x += ldx) x[0] = 2.0 * c[p] * c[q];
            }
            continue;
        }
        const double* cx = chix[P] + Ncore;
        const double* cy = chiy[P] + Ncore;
        const double* cz = chiz[P] + Ncore;
        for (int p = 0; p < nact; ++p) {
            x[0] = c[p] * c[p];
            x[n1] = 2.0 * c[p] * cx[p];
            x[n2] = 2.0 * c[p] * cy[p];
            x[n3] = 2.0 * c[p] * cz[p];
            if (ansatz >= 2) x[n4] = cx[p] * cx[p] + cy[p] * cy[p] + cz[p] * cz[p];
            x += ldx;
            for (int q = p + 1; q < nact; ++q, x += ldx) {
                x[0] = 2.0 * c[p] * c[q];
                x[n1] = 2.0 * (c[p] * cx[q] + c[q] * cx[p]);
                x[n2] = 2.0 * (c[p] * cy[q] + c[q] * cy[p]);
                x[n3] = 2.0 * (c[p] * cz[q] + c[q] * cz[p]);
                if (ansatz >= 2) x[n4] = 2.0 * (cx[p] * cx[q] + cy[p] * cy[q] + cz[p] * cz[q]);
            }
        }
    }
}

/// Carrier trial densities of n packed aggregates (Apack rows of npk entries) on a block,
/// one DGEMM over the carrier_products table X:
///   TC[k][g][P] = sum_(pq) Apack[k][(pq)] X[(pq)][g][P]   (row stride ng npoints).
inline void carrier_trials(int n, int npk, int ng, int npoints, const double* Apack, const double* X, double* TC) {
    if (n == 0) return;
    const int ld = ng * npoints;
    C_DGEMM('N', 'N', n, ld, npk, 1.0, const_cast<double*>(Apack), npk, const_cast<double*>(X), ld, 0.0, TC, ld);
}

/// Point-major carrier matrices of one target on a block from the coefficient rows F of its
/// n carriers (carrier_trials layout) and their packed aggregates, one DGEMM:
///   M[g][P][(pq)] = sum_k F[k][g][P] Apack[k][(pq)],   i.e. M_g(P) = sum_k f^k_g(P) A^k.
inline void carrier_matrices(int n, int npk, int ng, int npoints, const double* F, const double* Apack, double* M) {
    const int ld = ng * npoints;
    C_DGEMM('T', 'N', ld, npk, n, 1.0, const_cast<double*>(F), ld, const_cast<double*>(Apack), npk, 0.0, M, npk);
}

/// Carrier terms of one target on a block from its carrier_matrices M (symmetric, packed):
///   R_q    += sum_p M_0,qp chi_p + sum_d M_d,qp d_d chi_p
///   R2_d,q += sum_p M_d,qp chi_p (+ sum_p M_t,qp d_d chi_p, meta-GGA)
/// R [npoints][nact]; R2 three such tables at stride stride_R (GGA and above). Channels of
/// M: 0, then x, y, z (GGA), then t (meta-GGA).
inline void carrier_unpack(int npoints, int Ncore, int nact, int ansatz, int npk, const double* __restrict__ M,
                           double** chi, double** chix, double** chiy, double** chiz, double* __restrict__ R,
                           double* __restrict__ R2, size_t stride_R) {
    for (int P = 0; P < npoints; ++P) {
        const double* c = chi[P] + Ncore;
        const double* __restrict__ m0 = M + (size_t)P * npk;
        double* __restrict__ Rq = R + (size_t)P * nact;
        if (ansatz < 1) {
            for (int p = 0, k = 0; p < nact; ++p) {
                Rq[p] += m0[k++] * c[p];
                for (int q = p + 1; q < nact; ++q, ++k) {
                    Rq[q] += m0[k] * c[p];
                    Rq[p] += m0[k] * c[q];
                }
            }
            continue;
        }
        const double* cx = chix[P] + Ncore;
        const double* cy = chiy[P] + Ncore;
        const double* cz = chiz[P] + Ncore;
        const double* __restrict__ mx = M + ((size_t)npoints + P) * npk;
        const double* __restrict__ my = M + (2 * (size_t)npoints + P) * npk;
        const double* __restrict__ mz = M + (3 * (size_t)npoints + P) * npk;
        double* __restrict__ R2x = R2 + (size_t)P * nact;
        double* __restrict__ R2y = R2x + stride_R;
        double* __restrict__ R2z = R2y + stride_R;
        for (int p = 0, k = 0; p < nact; ++p) {
            Rq[p] += m0[k] * c[p] + mx[k] * cx[p] + my[k] * cy[p] + mz[k] * cz[p];
            R2x[p] += mx[k] * c[p];
            R2y[p] += my[k] * c[p];
            R2z[p] += mz[k] * c[p];
            ++k;
            for (int q = p + 1; q < nact; ++q, ++k) {
                Rq[q] += m0[k] * c[p] + mx[k] * cx[p] + my[k] * cy[p] + mz[k] * cz[p];
                R2x[q] += mx[k] * c[p];
                R2y[q] += my[k] * c[p];
                R2z[q] += mz[k] * c[p];
                Rq[p] += m0[k] * c[q] + mx[k] * cx[q] + my[k] * cy[q] + mz[k] * cz[q];
                R2x[p] += mx[k] * c[q];
                R2y[p] += my[k] * c[q];
                R2z[p] += mz[k] * c[q];
            }
        }
        if (ansatz < 2) continue;
        const double* __restrict__ mt = M + (4 * (size_t)npoints + P) * npk;
        for (int p = 0, k = 0; p < nact; ++p) {
            R2x[p] += mt[k] * cx[p];
            R2y[p] += mt[k] * cy[p];
            R2z[p] += mt[k] * cz[p];
            ++k;
            for (int q = p + 1; q < nact; ++q, ++k) {
                R2x[q] += mt[k] * cx[p];
                R2y[q] += mt[k] * cy[p];
                R2z[q] += mt[k] * cz[p];
                R2x[p] += mt[k] * cx[q];
                R2y[p] += mt[k] * cy[q];
                R2z[p] += mt[k] * cz[q];
            }
        }
    }
}

/// Trial density of one (column, microstate, spin) on a block from the column's string
/// trial row ds (strings_from_classes layout, ng slices of max_points) and the carrier's
/// carrier_trials row tc (ng slices of npoints):
///   tr[g] = wl ds[g] + tc[g],
/// the first part only for wl != 0 (ds may be null then), the second only for tc set. tr
/// receives ng slices of max_points (value, x, y, z, t).
inline void assemble_trial_density(int npoints, int ng, int max_points, double wl, const double* ds,
                                   const double* tc, double* tr) {
    for (int g = 0; g < ng; ++g) {
        double* t = tr + (size_t)g * max_points;
        const double* c = tc ? tc + (size_t)g * npoints : nullptr;
        if (wl != 0.0) {
            const double* d = ds + (size_t)g * max_points;
            if (c)
                for (int P = 0; P < npoints; ++P) t[P] = wl * d[P] + c[P];
            else
                for (int P = 0; P < npoints; ++P) t[P] = wl * d[P];
        } else if (c) {
            std::copy(c, c + npoints, t);
        } else {
            std::fill(t, t + npoints, 0.0);
        }
    }
}

/// GGA (Meta: meta-GGA) per-point coefficients of the XC response gradient
/// d/dR tr(P^a V^a[rho] + P^b V^b[rho]) at the base density (rho_a, rho_b) for the response
/// density pair (p_a, p_b): the f''-chain against the moving base density, scalar sD^s and
/// vector vD^s per spin, and the bilinear integrand zkI of the partition-weight term. With
///   G_aa = 2 grad rho_a . grad p_a,  G_bb = 2 grad rho_b . grad p_b,
///   G_ab = grad rho_a . grad p_b + grad rho_b . grad p_a,
///   zkI  = v_a p_a + v_b p_b + v_gaa G_aa + v_gab G_ab + v_gbb G_bb,
///   sD_a = f_aa p_a + f_ab p_b + f_{a,gaa} G_aa + f_{a,gab} G_ab + f_{a,gbb} G_bb,
///   A_gaa = f_{a,gaa} p_a + f_{b,gaa} p_b + f_{gaa,gaa} G_aa + f_{gaa,gab} G_ab + f_{gaa,gbb} G_bb
///   (A_gab, A_gbb likewise),
///   vD_a = 2 A_gaa grad rho_a + A_gab grad rho_b + 2 v_gaa grad p_a + v_gab grad p_b,
/// and beta by the spin mirror. For meta-GGA (t_pa, t_pb the trial t of the pair, v_ta,
/// v_tb the tau first derivatives) the tau slices add the increments of
/// meta_point_increments at (p_a, p_b, G_aa, G_ab, G_bb, t_pa, t_pb): da to sD_a, db to
/// sD_b, gaa / gab / gbb to A_gaa / A_gab / A_gbb, and
///   tD_a = ta,  tD_b = tb,   zkI += v_ta t_pa + v_tb t_pb.
/// The f'' pieces (sD, the A_g terms of vD, tD) are zero where |rho_a| + |rho_b| <=
/// rho_cutoff; zkI and the f' half of vD are not screened. The f'-chain against the
/// moving response density uses the energy-term coefficients (v_rho^s, 2 v_gss grad
/// rho^s + v_gab grad rho^s'[, v_tau^s]) and is not formed here. v_tau_a, v_tau_b, tDa,
/// tDb are used only with Meta.
template <bool Meta>
inline void response_gradient_gga(int npoints, double rho_cutoff, const SpinPointValues& rho_a,
                                  const SpinPointValues& rho_b, const double* v_rho_a, const double* v_rho_b,
                                  const double* v_tau_a, const double* v_tau_b, const LdaKernelSlices& l,
                                  const GgaKernelSlices& s, const MetaKernelSlices& m, const SpinPointValues& p_a,
                                  const SpinPointValues& p_b, double* sDa, double* sDb, double* vDax, double* vDay,
                                  double* vDaz, double* vDbx, double* vDby, double* vDbz, double* tDa, double* tDb,
                                  double* zkI) {
    for (int P = 0; P < npoints; ++P) {
        const double pa = p_a.rho[P], pb = p_b.rho[P];
        const double gax = rho_a.gx[P], gay = rho_a.gy[P], gaz = rho_a.gz[P];
        const double gbx = rho_b.gx[P], gby = rho_b.gy[P], gbz = rho_b.gz[P];
        const double gpax = p_a.gx[P], gpay = p_a.gy[P], gpaz = p_a.gz[P];
        const double gpbx = p_b.gx[P], gpby = p_b.gy[P], gpbz = p_b.gz[P];
        const bool live = (std::fabs(rho_a.rho[P]) + std::fabs(rho_b.rho[P]) > rho_cutoff);
        const double Gaa = 2.0 * (gax * gpax + gay * gpay + gaz * gpaz);
        const double Gbb = 2.0 * (gbx * gpbx + gby * gpby + gbz * gpbz);
        const double Gab = gax * gpbx + gay * gpby + gaz * gpbz + gbx * gpax + gby * gpay + gbz * gpaz;
        zkI[P] = v_rho_a[P] * pa + v_rho_b[P] * pb + s.v_gaa[P] * Gaa + s.v_gab[P] * Gab + s.v_gbb[P] * Gbb;
        double da = l.f_aa[P] * pa + l.f_ab[P] * pb + s.f_a_gaa[P] * Gaa + s.f_a_gab[P] * Gab + s.f_a_gbb[P] * Gbb;
        double db = l.f_ab[P] * pa + l.f_bb[P] * pb + s.f_b_gaa[P] * Gaa + s.f_b_gab[P] * Gab + s.f_b_gbb[P] * Gbb;
        double Aaa = s.f_a_gaa[P] * pa + s.f_b_gaa[P] * pb + s.f_gaa_gaa[P] * Gaa + s.f_gaa_gab[P] * Gab +
                     s.f_gaa_gbb[P] * Gbb;
        double Aab = s.f_a_gab[P] * pa + s.f_b_gab[P] * pb + s.f_gaa_gab[P] * Gaa + s.f_gab_gab[P] * Gab +
                     s.f_gab_gbb[P] * Gbb;
        double Abb = s.f_a_gbb[P] * pa + s.f_b_gbb[P] * pb + s.f_gaa_gbb[P] * Gaa + s.f_gab_gbb[P] * Gab +
                     s.f_gbb_gbb[P] * Gbb;
        if (Meta) {
            const double tpa = p_a.t[P], tpb = p_b.t[P];
            const MetaPointIncrements inc = meta_point_increments(P, m, pa, pb, Gaa, Gab, Gbb, tpa, tpb);
            zkI[P] += v_tau_a[P] * tpa + v_tau_b[P] * tpb;
            da += inc.da;
            db += inc.db;
            Aaa += inc.gaa;
            Aab += inc.gab;
            Abb += inc.gbb;
            tDa[P] = live ? inc.ta : 0.0;
            tDb[P] = live ? inc.tb : 0.0;
        }
        sDa[P] = live ? da : 0.0;
        sDb[P] = live ? db : 0.0;
        const double Agaa = live ? Aaa : 0.0;
        const double Agab = live ? Aab : 0.0;
        const double Agbb = live ? Abb : 0.0;
        vDax[P] = 2.0 * Agaa * gax + Agab * gbx + 2.0 * s.v_gaa[P] * gpax + s.v_gab[P] * gpbx;
        vDay[P] = 2.0 * Agaa * gay + Agab * gby + 2.0 * s.v_gaa[P] * gpay + s.v_gab[P] * gpby;
        vDaz[P] = 2.0 * Agaa * gaz + Agab * gbz + 2.0 * s.v_gaa[P] * gpaz + s.v_gab[P] * gpbz;
        vDbx[P] = 2.0 * Agbb * gbx + Agab * gax + 2.0 * s.v_gbb[P] * gpbx + s.v_gab[P] * gpax;
        vDby[P] = 2.0 * Agbb * gby + Agab * gay + 2.0 * s.v_gbb[P] * gpby + s.v_gab[P] * gpay;
        vDbz[P] = 2.0 * Agbb * gbz + Agab * gaz + 2.0 * s.v_gbb[P] * gpbz + s.v_gab[P] * gpaz;
    }
}

/// Dispatches on ansatz (0 LDA, 1 GGA, >= 2 meta-GGA) to the coefficient set of
/// response_gradient_gga; k[j] is kernel slice j (KernelSlice order) on the block. LDA
/// writes sD and zkI only, GGA adds vD, meta-GGA adds tD (v_tau_a, v_tau_b, tDa, tDb may be
/// null below meta-GGA).
inline void response_gradient_coefficients(int npoints, int ansatz, double rho_cutoff,
                                           const SpinPointValues& rho_a, const SpinPointValues& rho_b,
                                           const double* v_rho_a, const double* v_rho_b, const double* v_tau_a,
                                           const double* v_tau_b, const double* const* k,
                                           const SpinPointValues& p_a, const SpinPointValues& p_b,
                                           double* sDa, double* sDb, double* vDax, double* vDay, double* vDaz,
                                           double* vDbx, double* vDby, double* vDbz, double* tDa, double* tDb,
                                           double* zkI) {
    // The f'' pieces are formed at every point and kept only where the base density is
    // live (a select on finished values, so a screened point never reads a rejected one).
    const LdaKernelSlices l = unpack_lda_slices(k);
    if (ansatz < 1) {
        for (int P = 0; P < npoints; ++P) {
            const double pa = p_a.rho[P], pb = p_b.rho[P];
            const bool live = (std::fabs(rho_a.rho[P]) + std::fabs(rho_b.rho[P]) > rho_cutoff);
            zkI[P] = v_rho_a[P] * pa + v_rho_b[P] * pb;
            const double da = l.f_aa[P] * pa + l.f_ab[P] * pb;
            const double db = l.f_ab[P] * pa + l.f_bb[P] * pb;
            sDa[P] = live ? da : 0.0;
            sDb[P] = live ? db : 0.0;
        }
        return;
    }
    const GgaKernelSlices s = unpack_gga_slices(k);
    if (ansatz >= 2) {
        const MetaKernelSlices m = unpack_meta_slices(k);
        response_gradient_gga<true>(npoints, rho_cutoff, rho_a, rho_b, v_rho_a, v_rho_b, v_tau_a, v_tau_b, l, s, m,
                                    p_a, p_b, sDa, sDb, vDax, vDay, vDaz, vDbx, vDby, vDbz, tDa, tDb, zkI);
    } else {
        const MetaKernelSlices m = {};
        response_gradient_gga<false>(npoints, rho_cutoff, rho_a, rho_b, v_rho_a, v_rho_b, v_tau_a, v_tau_b, l, s, m,
                                     p_a, p_b, sDa, sDb, vDax, vDay, vDaz, vDbx, vDby, vDbz, tDa, tDb, zkI);
    }
}

}  // namespace vmicro
}  // namespace psi
#endif
