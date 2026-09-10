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
#include <cstdint>
#include <vector>

namespace psi {
namespace reks {

class ActiveEriTiles;

namespace studio {

struct Cassette;

namespace grad {

/// True iff a gradient catalog is available for variant (N, M, spin[, units]) --
/// the same tuple make_catalog takes. units carries the per-geminal widths, which
/// name the blob file, so a width variant is probed as itself and not as the
/// all-2-orbital catalog.
bool grad_catalog_available(int N, int M, int spin, const std::vector<int>& units = {});

// Value of one compact factor, dispatched on FonKind.
template <typename FonsT>
inline double fon_factor_value(const FonFactor& f, const FonSlot* sp,
                               const int* slot_idx, const FonsT& fons,
                               double (*f_interp)(double)) {
    if (f.kind == kFonLinear) return fon_slot_value(sp[slot_idx[f.slot]], fons);
    double r = 1.0;
    for (int j = 0; j < factor_arg_n(f); ++j)
        r *= fon_slot_value(factor_arg_slot(f, sp, slot_idx, j), fons);
    return f.kind == kFonSqrtGroup ? std::sqrt(r) : f_interp(r);
}

// d(one compact factor) / d x_{comp} of the FON DOF (gen, g, comp), width =
// geminal_width[g]; zero when no slot of the factor reads (gen, g).
// SQRT group: d/dx sqrt(prod_j v_j) = 0.5/sqrt(prod) * sum_j (dv_j/dx) prod_{k!=j} v_k.
// Finterp: d/dx f(P) = f'(P) dP/dx, P = prod over the named sub-pair.
template <typename FonsT>
inline double grad_fon_factor_deriv(const FonFactor& f, const FonSlot* sp,
                                    const int* slot_idx, int gen, int g, int comp, int width,
                                    const FonsT& fons,
                                    double (*f_interp)(double),
                                    double (*df_interp)(double)) {
    switch (f.kind) {
        case kFonLinear: {
            const FonSlot& s = sp[slot_idx[f.slot]];
            return fon_slot_dof_deriv(s, gen, g, comp, width);
        }
        case kFonSqrtGroup: {
            const int n = factor_arg_n(f);
            double r = 1.0;
            for (int j = 0; j < n; ++j)
                r *= fon_slot_value(factor_arg_slot(f, sp, slot_idx, j), fons);
            double dr = 0.0;
            for (int j = 0; j < n; ++j) {
                const FonSlot sj = factor_arg_slot(f, sp, slot_idx, j);
                const double dvj = fon_slot_dof_deriv(sj, gen, g, comp, width);
                if (dvj == 0.0) continue;
                double rest = 1.0;
                for (int k = 0; k < n; ++k)
                    if (k != j) rest *= fon_slot_value(factor_arg_slot(f, sp, slot_idx, k), fons);
                dr += dvj * rest;
            }
            return dr == 0.0 ? 0.0 : 0.5 / std::sqrt(r) * dr;
        }
        default: {                                   // kFonFinterp
            double P = 1.0, dP = 0.0;                // Horner fold, sub-factors linear
            for (int j = 0; j < factor_arg_n(f); ++j) {
                const FonSlot s = factor_arg_slot(f, sp, slot_idx, j);
                double vs = fon_slot_value(s, fons);
                double ds = fon_slot_dof_deriv(s, gen, g, comp, width);
                dP = dP * vs + P * ds;               // uses old P
                P  = P  * vs;
            }
            return df_interp(P) * dP;
        }
    }
}

// d(prod) / d x_{comp} of the FON DOF (gen, g, comp): product rule over the n-factor
// window fon_idx[off..off+n-1]. width = geminal_width[g].
template <typename FonsT>
inline double grad_fon_product_deriv(const FonFactor* fp, const FonSlot* sp,
                                     const int* fon_idx, const int* slot_idx,
                                     int64_t off, int n, int gen, int g, int comp, int width,
                                     const FonsT& fons,
                                     double (*f_interp)(double),
                                     double (*df_interp)(double)) {
    double total = 0.0;
    for (int i = 0; i < n; ++i) {
        const FonFactor& fi = fp[fon_idx[off + i]];
        const double d = grad_fon_factor_deriv(fi, sp, slot_idx, gen, g, comp, width, fons,
                                               f_interp, df_interp);
        if (d == 0.0) continue;
        double rest = 1.0;
        for (int k = 0; k < n; ++k)
            if (k != i) rest *= grad::fon_factor_value(fp[fon_idx[off + k]], sp, slot_idx,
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

/// dW[w]/dx of the FON DOF (gen, g, comp) for every lagrangian w. Zero when the SA
/// pool does not read (gen, g).
std::vector<double> lagrangian_dW(const Cassette& sa_cassette,
                                  int gen, int g, int comp,
                                  const FONSnapshot& fons,
                                  const std::vector<SharedMatrix>& F_arows_a_L,
                                  const std::vector<SharedMatrix>& F_arows_b_L,
                                  const std::vector<int>& active_mo_indices);

/// A decoded value row and its decoder: the packed word's field layout is declared
/// once, beside the record itself in reks_arch.h, so the gradient side cannot drift
/// against the energy side or against the generator.
using coupling::ValTerm;
using coupling::load_val;

/// d(H_{K_i,K_j})/dx of the FON DOF (gen, g, comp), width = geminal_width[g]: sum
/// over channels (E, FOCK, LAGR, ERI) of the FON product-rule derivative times the
/// channel value; LAGR additionally adds coeff*prod(fons) * dW[w] since the
/// lagrangian W[w] itself depends on n. `win` carries the pair's value channels.
/// The FOCK channel contracts against the active block of the per-microstate Fock
/// spin difference, row fock_aa_row[L] of fock_aa -- the same rows eval_pair_H reads.
double eval_pair_dH_dn(const coupling::PairValues& win,
                       const FonFactor* fon_pool,
                       const int* fon_idx,
                       const FonSlot* slot_pool,
                       const int* slot_idx,
                       const Coeff* coeff_pool,
                       const coupling::ValRow* e_val_pool,
                       const coupling::FockIdxPart* fock_idxpart,
                       const coupling::ValRow* fock_valpart,
                       const int* fock_pack,
                       const coupling::EriIdxPart* eri_idxpart,
                       const coupling::ValRow* eri_valpart,
                       const int* eri_pack,
                       const coupling::LagrTerm* lagr_row_pool,
                       int gen, int g, int comp, int width,
                       const FONSnapshot& fons,
                       const std::vector<double>& E_L,
                       const std::vector<int>& fock_aa_row,
                       const std::vector<double>& fock_aa,
                       int n_active,
                       const ActiveEriTiles& active_eri,
                       const std::vector<double>& lagrangians,
                       const std::vector<double>& dW);

/// d(S_{K_i,K_j})/dx of the FON DOF (gen, g, comp), width = geminal_width[g]: the
/// pair's s channel, pure-FON product rule.
double eval_pair_dS_dn(const IntSpan& s_idx,
                       const FonFactor* fon_pool,
                       const int* fon_idx,
                       const FonSlot* slot_pool,
                       const int* slot_idx,
                       const Coeff* coeff_pool,
                       const coupling::ValRow* s_row_pool,
                       int gen, int g, int comp, int width,
                       const FONSnapshot& fons);
/// One response-work unit: a physical root of one SI cassette, or (when
/// c_bra is set) the directed transition column (I -> J) of a coupling pair.
/// c points into the SIResult coeffs row (stride = cassette's n_states).
/// Precondition: the SIResults the deck was built from must remain alive.
///
/// State target (c_bra == nullptr): the response RHS differentiates the
/// quadratic form c^T (H - E_m S) c.
/// Transition column (c_bra != nullptr): c_bra = a_I, c = a_J, E_m = E_J
/// (the KET energy weights the dS rows), root = J; the RHS differentiates
/// the bilinear form a_I^T (H - E_J S) a_J at frozen coefficients -- the
/// coupling numerator N_IJ = a_I^T (nabla H - E_J nabla S) a_J.
struct GradTarget {
    int cassette;
    int root;
    const double* c;
    double E_m;
    const double* c_bra = nullptr;
};

/// One nonadiabatic-coupling work unit: the directed pair (I -> J) of two
/// distinct physical roots of one SI cassette. c_I/c_J point into the
/// SIResult coeffs rows (stride = the cassette's n_states); same lifetime
/// precondition as GradTarget::c. The reverse coupling J -> I is minus this
/// one and is never stored as its own request.
struct PairRequest {
    int cassette;
    int I;
    int J;
    const double* c_I;
    const double* c_J;
    double E_I;
    double E_J;
};

/// One fon_relax-relaxed FON free variable (g, comp as in FonDof), stationary
/// against the diagonal of its primary config (min-index reader, union-wide).
struct RelaxVar {
    int g;
    int comp = 0;
    int K_primary;
};

/// One off-diagonal SI element of a cassette with ordered targets.
/// pair is the catalog's CSR pair index, -1 when the catalog has no coupling
/// record for (K_i, K_j).
/// damped: true iff (K_i, K_j) takes the Eq. B50 empirical off-diagonal damping.
struct PairSlot {
    int cassette;
    int K_i;
    int K_j;
    long long pair;
    bool damped;
};

/// Gradient pool: ordered targets, stationary FON variable set, and pair
/// slots of every cassette with orders.
struct GradDeck {
    /// SCF energy catalog; .data is static rodata -- outlives the deck.
    const studio::Catalog* catalog;
    std::vector<GradTarget> targets;
    int followed = -1;                 ///< index into targets

    /// v-range, per FON generation: SA-converged FON DOFs (SCF stationarity)
    /// and fon_relax-relaxed variables (primary-config stationarity).
    std::array<std::vector<studio::FonDof>, kMaxGen> sa_vars;
    std::array<std::vector<RelaxVar>, kMaxGen>       relax_vars;

    std::vector<PairSlot> pairs;

    /// Nonadiabatic coupling requests; every referenced root also appears in
    /// targets (synthesized when not explicitly ordered).
    std::vector<PairRequest> nac_pairs;
};

/// Build the gradient deck. orders[e] lists the requested roots of cassette e
/// ({-1} = all physical roots). The followed target is the FIRST-LISTED root
/// of the first nonempty order list ({-1} follows the lowest root); targets
/// are stored sorted. Validates every root against its cassette's n_physical,
/// raises on quasi-degenerate ordered roots (|E_m - E_k| < degen_tol against
/// any other physical root), and derives the v-range via SA geminals_active
/// and fon_relax::relax_groups over the union cassette.
///
/// nac_orders lists directed root pairs (I, J) of the NAC cassette -- the
/// first cassette with a nonempty order list, or cassette 0 when every list
/// is empty (pair-only request; the followed target is then the lowest
/// pair-referenced root). nac_all = every (I < J) pair over the explicitly
/// ordered roots of the NAC cassette. Pair roots must be physical (sentinel
/// and out-of-range roots raise) and distinct; unordered duplicates collapse
/// to the first listing. Pair roots missing from targets are synthesized
/// WITHOUT the degen_tol guard: the pair primitives (numerator, gap) stay
/// well-defined at a degeneracy, unlike an individual state gradient.
GradDeck make_grad_deck(const Catalog& catalog,
                        const Cassette& sa_cassette,
                        const std::vector<Cassette>& si_cassettes,
                        const std::vector<SIResult>& si_results,
                        const std::vector<std::vector<int>>& orders,
                        double degen_tol,
                        const std::vector<std::array<int, 2>>& nac_orders = {},
                        bool nac_all = false);

/// Deck summary print: targets (energies, followed marker), NAC pairs
/// (gap = E_J - E_I), v-range per generation, pair-slot counts (bound/damped).
void print_deck(const GradDeck& deck);

}  // namespace grad
}  // namespace studio
}  // namespace reks
}  // namespace psi
