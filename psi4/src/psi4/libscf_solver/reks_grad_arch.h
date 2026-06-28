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

#pragma once

#include "reks_arch.h"
#include "reks_studio_eval.h"
#include "reks_si_types.h"
#include "psi4/libmints/typedefs.h"

#include <array>
#include <cmath>
#include <vector>

namespace psi {
namespace reks {

class ActiveEriTiles;

namespace studio {

struct Cassette;

namespace grad {

/// True iff the variant has registered gradient support.
bool grad_catalog_available(Variant v);

/// Int-spec overload; [N, M, spin] as in make_catalog.
bool grad_catalog_available(int N, int M, int spin);

// Geminal free variable: slot.p, slot.q = 2 - slot.p, so d(.q)/d(.p) = -1.
// f_interp is the Filatov interpolating function of p*q. The compact factor model
// (reks_arch.h) keys every factor through the shared FonSlot pool: FonFactor.slot
// (LINEAR/FINTERP) or the radicand window [rad_off, rad_off+rad_n) (SQRT group)
// indexes slot_idx -> slot_pool.

// Scalar value of one compact factor.
template <typename FonsT>
inline double fon_factor_value(const FonFactor& f, const FonSlot* sp,
                               const int* slot_idx, const FonsT& fons,
                               double (*f_interp)(double)) {
    switch (f.kind) {
        case kFonLinear:
            return fon_slot_value(sp[slot_idx[f.slot]], fons);
        case kFonSqrtGroup: {
            double r = 1.0;
            for (int j = 0; j < f.rad_n; ++j)
                r *= fon_slot_value(sp[slot_idx[f.rad_off + j]], fons);
            return std::sqrt(r);
        }
        default: {                                   // kFonFinterp
            const FonSlot& s = sp[slot_idx[f.slot]];
            const auto& c = fons.layers[s.gen][s.g];
            return f_interp(c.p * c.q);
        }
    }
}

// d(one compact factor)/d(n_{gen,g}); zero when no slot of the factor reads (gen,g).
// SQRT group: d/dn sqrt(prod_j v_j) = 0.5/sqrt(prod) * sum_j (dv_j/dn) prod_{k!=j} v_k.
// General over rad_n (the catalog emits rad_n>=2 groups); rad_n==1 reduces to the
// per-factor 0.5/sqrt(p) (or -0.5/sqrt(q)) law.
template <typename FonsT>
inline double grad_fon_factor_deriv(const FonFactor& f, const FonSlot* sp,
                                    const int* slot_idx, int gen, int g,
                                    const FonsT& fons,
                                    double (*f_interp)(double),
                                    double (*df_interp)(double)) {
    switch (f.kind) {
        case kFonLinear: {
            const FonSlot& s = sp[slot_idx[f.slot]];
            if (s.gen != gen || s.g != g) return 0.0;
            return s.use_q ? -1.0 : 1.0;
        }
        case kFonSqrtGroup: {
            double r = 1.0;
            for (int j = 0; j < f.rad_n; ++j)
                r *= fon_slot_value(sp[slot_idx[f.rad_off + j]], fons);
            double dr = 0.0;
            for (int j = 0; j < f.rad_n; ++j) {
                const FonSlot& sj = sp[slot_idx[f.rad_off + j]];
                if (sj.gen != gen || sj.g != g) continue;
                const double dvj = sj.use_q ? -1.0 : 1.0;
                double rest = 1.0;
                for (int k = 0; k < f.rad_n; ++k)
                    if (k != j) rest *= fon_slot_value(sp[slot_idx[f.rad_off + k]], fons);
                dr += dvj * rest;
            }
            return dr == 0.0 ? 0.0 : 0.5 / std::sqrt(r) * dr;
        }
        default: {                                   // kFonFinterp
            const FonSlot& s = sp[slot_idx[f.slot]];
            if (s.gen != gen || s.g != g) return 0.0;
            const double p = fons.layers[s.gen][s.g].p;
            const double q = fons.layers[s.gen][s.g].q;
            return df_interp(p * q) * (q - p);
        }
    }
}

// d(prod)/d(n_{gen,g}): product rule over the n-factor window fon_idx[off..off+n-1].
template <typename FonsT>
inline double grad_fon_product_deriv(const FonFactor* fp, const FonSlot* sp,
                                     const int* fon_idx, const int* slot_idx,
                                     int off, int n, int gen, int g, const FonsT& fons,
                                     double (*f_interp)(double),
                                     double (*df_interp)(double)) {
    double total = 0.0;
    for (int i = 0; i < n; ++i) {
        const FonFactor& fi = fp[fon_idx[off + i]];
        const double d = grad_fon_factor_deriv(fi, sp, slot_idx, gen, g, fons,
                                               f_interp, df_interp);
        if (d == 0.0) continue;
        double rest = 1.0;
        for (int k = 0; k < n; ++k)
            if (k != i) rest *= fon_factor_value(fp[fon_idx[off + k]], sp, slot_idx,
                                                 fons, f_interp);
        total += d * rest;
    }
    return total;
}

/// SA-ensemble lagrangian values from per-L Focks:
///   W[w] = sum_K w_K sum_L C^K_L(fons) (n^a_L F^a_L + n^b_L F^b_L)
std::vector<double> lagrangian_values(const Cassette& sa_cassette,
                                      const FONSnapshot& fons,
                                      const std::vector<SharedMatrix>& F_arows_a_L,
                                      const std::vector<SharedMatrix>& F_arows_b_L,
                                      const std::vector<int>& active_mo_indices);

/// dW[w]/dn_{gen,g} for every lagrangian w. Zero when the SA pool does not read (gen, g).
std::vector<double> lagrangian_dW(const Cassette& sa_cassette,
                                  int gen, int g,
                                  const FONSnapshot& fons,
                                  const std::vector<SharedMatrix>& F_arows_a_L,
                                  const std::vector<SharedMatrix>& F_arows_b_L,
                                  const std::vector<int>& active_mo_indices);

/// d(H_KL)/dn_{gen,g}: product-rule over FON prefactors of every channel plus
/// the LAGR weight-derivative channel phi * dW.
/// FOCK is spin-folded (beta = -coeff, F_a - F_b).
double eval_pair_dH_dn(const coupling::PairCoupling& pair,
                       const FonFactor* fon_pool,
                       const int* fon_idx,
                       const FonSlot* slot_pool,
                       const int* slot_idx,
                       const coupling::ETermVal* e_val_pool,
                       const coupling::FockIdxPart* fock_idxpart,
                       const coupling::FockValPart* fock_valpart,
                       const int* fock_pack,
                       const coupling::EriIdxPart* eri_idxpart,
                       const coupling::EriValPart* eri_valpart,
                       const int* eri_pack,
                       const coupling::LagrTerm* lagr_row_pool,
                       int gen, int g,
                       const FONSnapshot& fons,
                       const std::vector<double>& E_L,
                       const std::vector<SharedMatrix>& F_arows_a_L,
                       const std::vector<SharedMatrix>& F_arows_b_L,
                       const std::vector<int>& active_mo_indices,
                       const ActiveEriTiles& active_eri,
                       const std::vector<double>& lagrangians,
                       const std::vector<double>& dW);

/// d(S_KL)/dn_{gen,g} of one pair entry (pure-FON product rule).
double eval_pair_dS_dn(const coupling::PairCoupling& pair,
                       const FonFactor* fon_pool,
                       const int* fon_idx,
                       const FonSlot* slot_pool,
                       const int* slot_idx,
                       const coupling::STerm* s_row_pool,
                       int gen, int g,
                       const FONSnapshot& fons);

/// FON-derivative parity self-check of one SI cassette:
/// (1) W rebuilt from per-L Focks == frozen lagrangians;
/// (2) central-difference FD of H and S for every pair vs eval_pair_dH_dn /
///     eval_pair_dS_dn, over interior (gen, g) slots (slots within 5e-3 of
///     the FON box boundary are skipped -- third derivatives diverge there);
/// (3) FD of diagonal H_KK vs weight-derivative contraction;
/// (4) under fractional HF exchange: FD of D(n)H(n) vs D dH + H dD,
///     where dD = -4 p2 dE^3 D (dH_ii - dH_jj).
/// Throws on any mismatch; prints one-line PASS otherwise.
void selfcheck_dfon_parity(const Catalog& catalog,
                           const Cassette& si_cassette,
                           const Cassette& sa_cassette,
                           const FONSnapshot& fons,
                           const std::vector<double>& E_L,
                           const std::vector<SharedMatrix>& F_arows_a_L,
                           const std::vector<SharedMatrix>& F_arows_b_L,
                           const std::vector<int>& active_mo_indices,
                           const ActiveEriTiles& active_eri,
                           const std::vector<double>& lagrangians,
                           double hf_exchange_fraction);

/// One response-work unit: a physical root of one SI cassette.
/// c points into the SIResult coeffs row (stride = cassette's n_states).
/// Precondition: the SIResults the deck was built from must remain alive.
struct GradTarget {
    int cassette;
    int root;
    const double* c;
    double E_m;
};

/// One fon_relax-relaxed FON variable: geminal slot g, stationary against the
/// diagonal of its primary config (min-index reader, union-wide).
struct RelaxVar {
    int g;
    int K_primary;
};

/// One off-diagonal SI element of a cassette that carries orders.
/// entry is nullptr when the catalog has no nonzero tables for this pair.
struct PairSlot {
    int cassette;
    int K_i;
    int K_j;
    const coupling::PairCoupling* entry;
    bool damped;
};

/// Gradient pool: ordered targets, stationary FON variable set, and pair
/// slots of every cassette with orders.
struct GradDeck {
    /// SCF energy catalog; .data is static rodata -- outlives the deck.
    const studio::Catalog* catalog;
    std::vector<GradTarget> targets;
    int followed = -1;                 ///< index into targets

    /// v-range, per FON generation: SA-converged variables (SCF stationarity)
    /// and fon_relax-relaxed variables (primary-config stationarity).
    std::array<std::vector<int>, kMaxGen>      sa_vars;
    std::array<std::vector<RelaxVar>, kMaxGen> relax_vars;

    std::vector<PairSlot> pairs;
};

/// Build the gradient deck. orders[e] lists the requested roots of cassette e
/// ({-1} = all physical roots). The followed target is the FIRST-LISTED root
/// of the first nonempty order list ({-1} follows the lowest root); targets
/// are stored sorted. Validates every root against its cassette's n_physical,
/// raises on quasi-degenerate ordered roots (|E_m - E_k| < degen_tol against
/// any other physical root), and derives the v-range via SA geminals_active
/// and fon_relax::relax_groups over the union cassette.
GradDeck make_grad_deck(const Catalog& catalog,
                        const Cassette& sa_cassette,
                        const std::vector<Cassette>& si_cassettes,
                        const std::vector<SIResult>& si_results,
                        const std::vector<std::vector<int>>& orders,
                        double degen_tol);

/// One-block deck summary print: targets (with energies), followed target,
/// v-range per generation, pair-slot count.
void print_deck(const GradDeck& deck);

}  // namespace grad
}  // namespace studio
}  // namespace reks
}  // namespace psi
