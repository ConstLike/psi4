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

#include <cmath>
#include <limits>
#include <utility>
#include <vector>

#include "reks_arch.h"
#include "psi4/libmints/typedefs.h"   // SharedMatrix

namespace psi {
namespace reks {

class ActiveEriTiles;

namespace studio {

template <typename FonsT>
inline double fon_slot_value(const FonSlot& s, const FonsT& fons) {
    const auto& cell = fons.layers[s.gen][s.g];
    return cell.n[s.occ_idx];
}

// Value of one FON factor at this snapshot. The sqrt-group accumulates its radicand
// under one sqrt (rad_n==1 gives sqrt(n[occ]) exactly); f_interp takes the product over
// the sub-pair its record names. factor_arg_slot spells both argument shapes.
template <typename FonsT>
inline double fon_factor_value(const FonFactor& f, const FonSlot* sp, const int* slot_idx,
                               const FonsT& fons, double (*f_interp)(double)) {
    if (f.kind == kFonLinear) return fon_slot_value(sp[slot_idx[f.slot]], fons);
    double r = 1.0;
    for (int j = 0; j < factor_arg_n(f); ++j)
        r *= fon_slot_value(factor_arg_slot(f, sp, slot_idx, j), fons);
    return f.kind == kFonSqrtGroup ? std::sqrt(r) : f_interp(r);
}

/// True when a slot addresses a geminal this snapshot carries.
template <typename FonsT>
inline bool fon_slot_in_snapshot(const FonSlot& s, const FonsT& fons) {
    return s.gen >= 0 && s.gen < kMaxGen && s.g >= 0 &&
           s.g < static_cast<int>(fons.layers[s.gen].size());
}

/// Every pool factor's value at this snapshot, indexed by pool id; a factor for another
/// spin sector is NaN. A factor belongs to this snapshot when every occupation of its
/// argument does.
template <typename FonsT>
inline void build_fon_cache(const FonFactor* fp, int n_fon_pool, const FonSlot* sp,
                            const int* slot_idx, const FonsT& fons,
                            double (*f_interp)(double), std::vector<double>& out) {
    out.assign(static_cast<size_t>(n_fon_pool < 0 ? 0 : n_fon_pool),
               std::numeric_limits<double>::quiet_NaN());
    for (int k = 0; k < n_fon_pool; ++k) {
        const FonFactor& f = fp[k];
        bool ok = true;
        if (f.kind == kFonLinear) {
            ok = fon_slot_in_snapshot(sp[slot_idx[f.slot]], fons);
        } else {
            for (int j = 0; j < factor_arg_n(f) && ok; ++j)
                ok = fon_slot_in_snapshot(factor_arg_slot(f, sp, slot_idx, j), fons);
        }
        if (ok) out[k] = fon_factor_value(f, sp, slot_idx, fons, f_interp);
    }
}

// Product of n FON factors indexed by fon_idx[off, off+n).
template <typename FonsT>
inline double fon_product(const FonFactor* fp, const FonSlot* sp,
                          const int* fon_idx, const int* slot_idx,
                          int64_t off, int n,
                          const FonsT& fons, double (*f_interp)(double),
                          const double* fac = nullptr) {
    double v = 1.0;
    if (fac != nullptr) {
        for (int i = 0; i < n; ++i) v *= fac[fon_idx[off + i]];
        return v;
    }
    for (int i = 0; i < n; ++i)
        v *= fon_factor_value(fp[fon_idx[off + i]], sp, slot_idx, fons, f_interp);
    return v;
}

// fac is an optional build_fon_cache result; null evaluates each factor directly.
struct EvalCtx {
    double (*f_interp)(double);
    const double* fac;
};

template <typename FonsT>
inline double eval_term(const Term& tm, const FonFactor* fp, const FonSlot* sp,
                        const int* fon_idx, const int* slot_idx,
                        const FonsT& fons, const EvalCtx& ctx) {
    return tm.coeff * fon_product(fp, sp, fon_idx, slot_idx, tm.fon_off, tm.fon_n, fons,
                                  ctx.f_interp, ctx.fac);
}

// Ordered signed transition-RDM block over one row's cell window:
// out[p*N+q] = gamma^{K_i,K_j}_{p,q}. The stored cells carry BOTH (p,q) directions
// with their own signs, so nothing is mirrored. transpose=true writes out[q*N+p]
// instead, yielding gamma^{K_j,K_i} = (gamma^{K_i,K_j})^T.
template <typename FonsT>
inline void eval_rdm_block_signed(const BlockPools& bp, int cell_off, int cell_n,
                                  const FonsT& fons, const EvalCtx& ctx,
                                  double* out, int N, bool transpose) {
    for (int c = 0; c < cell_n; ++c) {
        const Cell cell = load_cell(bp, cell_off + c);
        double acc = 0.0;
        for (int t = 0; t < cell.term_n; ++t)
            acc += eval_term(load_term(bp, cell.term_off + t), bp.fon_pool, bp.fon_slot_pool,
                             bp.fon_idx, bp.fon_slot_idx, fons, ctx);
        if (transpose)
            out[cell.q * N + cell.p] = acc;
        else
            out[cell.p * N + cell.q] = acc;
    }
}

// Cells of the SYMMETRIC block 0.5*(G + G^T) derived from one row of the ordered
// (signed) table G, in cell-pool order; out must hold 2*cell_n entries. An
// off-diagonal cell puts half its value at p*N+q and half at the mirror q*N+p, so a
// consumer that sums the entries sharing a position recovers 0.5*(G_pq + G_qp); a
// p == q cell is its own mirror and carries the full value once. A pair whose stored
// row is purely antisymmetric therefore cancels to zero, which is the symmetric
// reading of a pair with no coupling record. Returns the count written.
template <typename FonsT>
inline int eval_rdm_cells(const BlockPools& bp, int cell_off, int cell_n,
                          const FonsT& fons, const EvalCtx& ctx, int N, RdmCell* out) {
    int n = 0;
    for (int c = 0; c < cell_n; ++c) {
        const Cell cell = load_cell(bp, cell_off + c);
        double acc = 0.0;
        for (int t = 0; t < cell.term_n; ++t)
            acc += eval_term(load_term(bp, cell.term_off + t), bp.fon_pool, bp.fon_slot_pool,
                             bp.fon_idx, bp.fon_slot_idx, fons, ctx);
        if (cell.p == cell.q) {
            out[n++] = RdmCell{cell.p * N + cell.q, acc};
        } else {
            out[n++] = RdmCell{cell.p * N + cell.q, 0.5 * acc};
            out[n++] = RdmCell{cell.q * N + cell.p, 0.5 * acc};
        }
    }
    return n;
}

// Cell count eval_rdm_cells emits for the same window: 1 per cell, plus a
// mirror when p != q -- decided by (p, q) alone, so no term is evaluated.
inline int count_rdm_cells(const BlockPools& bp, int cell_off, int cell_n) {
    int n = 0;
    for (int c = 0; c < cell_n; ++c) {
        const Cell cell = load_cell(bp, cell_off + c);
        n += (cell.p != cell.q) ? 2 : 1;
    }
    return n;
}

template <typename FonsT>
inline void eval_weight(const BlockPools& bp, int cell_off, int cell_n, const FonsT& fons,
                        const EvalCtx& ctx, std::vector<double>& C_L) {
    for (int c = 0; c < cell_n; ++c) {
        const Cell cell = load_cell(bp, cell_off + c);
        double acc = 0.0;
        for (int t = 0; t < cell.term_n; ++t)
            acc += eval_term(load_term(bp, cell.term_off + t), bp.fon_pool, bp.fon_slot_pool,
                             bp.fon_idx, bp.fon_slot_idx, fons, ctx);
        C_L[cell.p] = acc;               // cell.p == microstate L
    }
}

// Weight-derivative kernels below. The differentiation variable x is one free FON DOF
// (gen, g, comp): occupation comp of geminal slot g, whose last occupation is dependent,
// n_{width-1} = 2 - sum of the free ones. Each derivative is a Leibniz product rule over
// the Term's factors, folded Horner-style because every sub-factor is linear in the
// occupations.
struct DerivCtx {
    double (*f_interp)(double);
    double (*df_interp)(double);
    double (*d2f_interp)(double);
    const int* geminal_width;   ///< geminal_width[g] = orbital count of geminal slot g
};

/// Value + derivatives w.r.t. one FON DOF: v, d1 = dv/dx, d2 = d2v/dx2.
struct FacJet { double v, d1, d2; };

// d n_{s.occ_idx} / d x_comp; x_comp = free occupation comp of geminal (gt, ggt) of the given
// width, whose last occupation is dependent: n_{width-1} = 2 - sum of the free ones. Zero
// unless s reads (gt, ggt):  d n_j / d x_comp = [j == comp] - [j == width-1].
inline double fon_slot_dof_deriv(const FonSlot& s, int gt, int ggt, int comp, int width) {
    if (s.gen != gt || s.g != ggt) return 0.0;
    const int occ = s.occ_idx;
    return (occ == comp ? 1.0 : 0.0) - (occ == width - 1 ? 1.0 : 0.0);
}

// Value and 1st/2nd derivative of one factor w.r.t. the FON DOF (gt, ggt, comp).
template <typename FonsT>
inline FacJet fon_factor_jet(const FonFactor& f, const FonSlot* sp, const int* slot_idx,
                             const FonsT& fons, int gt, int ggt, int comp, const DerivCtx& ctx) {
    const int width = ctx.geminal_width[ggt];
    switch (f.kind) {
        case kFonLinear: {
            const FonSlot& s = sp[slot_idx[f.slot]];
            double v  = fon_slot_value(s, fons);
            double d1 = fon_slot_dof_deriv(s, gt, ggt, comp, width);
            return { v, d1, 0.0 };
        }
        case kFonSqrtGroup: {                       // grouped sqrt: one sqrt of the group; chain rule on R
            double R = 1.0, dR = 0.0, d2R = 0.0;    // R, dR/dx, d2R/dx2 by Horner fold (sub-factors linear)
            for (int j = 0; j < factor_arg_n(f); ++j) {
                const FonSlot s = factor_arg_slot(f, sp, slot_idx, j);
                double vs = fon_slot_value(s, fons);
                double ds = fon_slot_dof_deriv(s, gt, ggt, comp, width);
                d2R = d2R * vs + 2.0 * dR * ds;     // (old dR, old R) before they are updated
                dR  = dR  * vs + R * ds;
                R   = R   * vs;
            }
            if (R <= 0.0) return { 0.0, 0.0, 0.0 };
            double sq = std::sqrt(R);
            double d1 = 0.5 * dR / sq;
            double d2 = 0.5 * d2R / sq - 0.25 * dR * dR / (R * sq);
            return { sq, d1, d2 };
        }
        default: {                                   // kFonFinterp: f_interp(P), P over the sub-pair
            double P = 1.0, dP = 0.0, d2P = 0.0;     // P, dP/dx, d2P/dx2 by Horner fold (sub-factors linear)
            for (int j = 0; j < factor_arg_n(f); ++j) {
                const FonSlot s = factor_arg_slot(f, sp, slot_idx, j);
                double vs = fon_slot_value(s, fons);
                double ds = fon_slot_dof_deriv(s, gt, ggt, comp, width);
                d2P = d2P * vs + 2.0 * dP * ds;      // (old dP, old P) before they are updated
                dP  = dP  * vs + P * ds;
                P   = P   * vs;
            }
            double v  = ctx.f_interp(P);
            double df = ctx.df_interp(P);
            return { v, df * dP, ctx.d2f_interp(P) * dP * dP + df * d2P };
        }
    }
}

struct MixedFacJet { double v, di, dj, dij; };

// Value, both 1st derivatives and the mixed 2nd derivative of one factor w.r.t. the FON
// DOFs (gt, gi, ci) and (gt, gj, cj). One Horner fold over the factor's argument slots
// carries their product R and its three derivatives at once; dij is identically zero for
// a linear factor, and for the other kinds it is nonzero only where the argument reaches
// both DOFs.
template <typename FonsT>
inline MixedFacJet fon_factor_mixed_jet(const FonFactor& f, const FonSlot* sp, const int* slot_idx,
                                        const FonsT& fons, int gt, int gi, int ci,
                                        int gj, int cj, const DerivCtx& ctx) {
    const int wi = ctx.geminal_width[gi];
    const int wj = ctx.geminal_width[gj];
    if (f.kind == kFonLinear) {
        const FonSlot& s = sp[slot_idx[f.slot]];
        return { fon_slot_value(s, fons),
                 fon_slot_dof_deriv(s, gt, gi, ci, wi),
                 fon_slot_dof_deriv(s, gt, gj, cj, wj), 0.0 };
    }
    // R, dR/dx_i, dR/dx_j, d2R/(dx_i dx_j) by Horner fold (sub-factors linear)
    double R = 1.0, dRi = 0.0, dRj = 0.0, d2Rij = 0.0;
    for (int k = 0; k < factor_arg_n(f); ++k) {
        const FonSlot s = factor_arg_slot(f, sp, slot_idx, k);
        double vs = fon_slot_value(s, fons);
        double di = fon_slot_dof_deriv(s, gt, gi, ci, wi);
        double dj = fon_slot_dof_deriv(s, gt, gj, cj, wj);
        d2Rij = d2Rij * vs + dRi * dj + dRj * di;    // old dRi,dRj,R before update
        dRi   = dRi   * vs + R * di;
        dRj   = dRj   * vs + R * dj;
        R     = R     * vs;
    }
    if (f.kind == kFonSqrtGroup) {
        if (R <= 0.0) return { 0.0, 0.0, 0.0, 0.0 };
        const double sq = std::sqrt(R);
        return { sq, 0.5 * dRi / sq, 0.5 * dRj / sq,
                 0.5 * d2Rij / sq - 0.25 * dRi * dRj / (R * sq) };
    }
    // kFonFinterp: f_interp(R) over the same window
    const double df = ctx.df_interp(R);
    return { ctx.f_interp(R), df * dRi, df * dRj,
             ctx.d2f_interp(R) * dRi * dRj + df * d2Rij };
}

// dC_L/dx and d2C_L/dx2 over a weight row's cells; x = FON DOF (gen, g, comp).
template <typename FonsT>
inline void eval_weight_deriv(const BlockPools& bp, int cell_off, int cell_n,
                              const FonsT& fons, const DerivCtx& ctx,
                              int gen, int g, int comp,
                              std::vector<double>& dC, std::vector<double>& d2C) {
    for (int c = 0; c < cell_n; ++c) {
        const Cell cell = load_cell(bp, cell_off + c);
        double dacc = 0.0, d2acc = 0.0;
        for (int t = 0; t < cell.term_n; ++t) {
            const Term tm = load_term(bp, cell.term_off + t);
            double P = 1.0, dP = 0.0, d2P = 0.0;     // product, d/dx, d2/dx2 by Horner fold
            for (int k = 0; k < tm.fon_n; ++k) {
                FacJet j = fon_factor_jet(bp.fon_pool[bp.fon_idx[tm.fon_off + k]], bp.fon_slot_pool, bp.fon_slot_idx, fons, gen, g, comp, ctx);
                d2P = d2P * j.v + 2.0 * dP * j.d1 + P * j.d2;
                dP  = dP  * j.v + P * j.d1;
                P   = P   * j.v;
            }
            dacc  += tm.coeff * dP;
            d2acc += tm.coeff * d2P;
        }
        dC[cell.p]  = dacc;                          // cell.p == microstate L
        d2C[cell.p] = d2acc;
    }
}

// Value and 1st FON derivative of a raw Term-pool window [term_off, term_off+term_n):
//   value = sum_t coeff_t * prod(fon factors)
//   deriv = d value / dx,  x = FON DOF (gen, g, comp)   (Leibniz product rule, Horner fold)
template <typename FonsT>
inline void eval_term_window_jet(const BlockPools& bp, int term_off, int term_n,
                                 const FonsT& fons, const DerivCtx& ctx,
                                 int gen, int g, int comp, double& value, double& deriv) {
    value = 0.0;
    deriv = 0.0;
    for (int t = 0; t < term_n; ++t) {
        const Term tm = load_term(bp, term_off + t);
        double P = 1.0, dP = 0.0;                // product, d/dx by Horner fold
        for (int k = 0; k < tm.fon_n; ++k) {
            FacJet j = fon_factor_jet(bp.fon_pool[bp.fon_idx[tm.fon_off + k]],
                                      bp.fon_slot_pool, bp.fon_slot_idx, fons, gen, g, comp, ctx);
            dP = dP * j.v + P * j.d1;
            P  = P  * j.v;
        }
        value += tm.coeff * P;
        deriv += tm.coeff * dP;
    }
}

// Value and FON derivative of one shared-determinant coefficient c_{K,D}: the terms of
// [term_off, term_off + term_n) in the sdet term pool, each a palette coefficient times a
// monomial over the sdet FON pool, whose factors are stored outright rather than by index.
template <typename FonsT>
inline void eval_sdet_window_jet(const SdetTerm* terms, const FonFactor* sdet_fon,
                                 const Coeff* coeff_pool, const FonSlot* slot_pool,
                                 const int* slot_idx, int term_off, int term_n,
                                 const FonsT& fons, const DerivCtx& ctx,
                                 int gen, int g, int comp, double& value, double& deriv) {
    value = 0.0;
    deriv = 0.0;
    for (int t = 0; t < term_n; ++t) {
        const SdetTerm& tm = terms[term_off + t];
        double P = 1.0, dP = 0.0;               // product, d/dx by Horner fold
        for (int k = 0; k < tm.fon_n; ++k) {
            const FacJet j = fon_factor_jet(sdet_fon[tm.fon_off + k], slot_pool, slot_idx,
                                            fons, gen, g, comp, ctx);
            dP = dP * j.v + P * j.d1;
            P  = P  * j.v;
        }
        const double c = coeff_pool[tm.coeff].coeff;
        value += c * P;
        deriv += c * dP;
    }
}

// d2C_L/(dx_i dx_j) over a weight row's cells; x_i,x_j = FON DOFs (gen,g_i,c_i),(gen,g_j,c_j).
template <typename FonsT>
inline void eval_weight_mixed_deriv(const BlockPools& bp, int cell_off, int cell_n,
                                    const FonsT& fons, const DerivCtx& ctx,
                                    int gen, int g_i, int c_i, int g_j, int c_j,
                                    std::vector<double>& d2C_mixed) {
    for (int c = 0; c < cell_n; ++c) {
        const Cell cell = load_cell(bp, cell_off + c);
        double acc = 0.0;
        for (int t = 0; t < cell.term_n; ++t) {
            const Term tm = load_term(bp, cell.term_off + t);
            double P = 1.0, dPi = 0.0, dPj = 0.0, d2Pij = 0.0;   // product, d/dxi, d/dxj, d2/dxidxj by Horner fold
            for (int k = 0; k < tm.fon_n; ++k) {
                const FonFactor& f = bp.fon_pool[bp.fon_idx[tm.fon_off + k]];
                MixedFacJet j = fon_factor_mixed_jet(f, bp.fon_slot_pool, bp.fon_slot_idx,
                                                     fons, gen, g_i, c_i, g_j, c_j, ctx);
                d2Pij = d2Pij * j.v + dPi * j.dj + dPj * j.di + P * j.dij;   // old dPi,dPj,P before update
                dPi   = dPi   * j.v + P * j.di;
                dPj   = dPj   * j.v + P * j.dj;
                P     = P     * j.v;
            }
            acc += tm.coeff * d2Pij;
        }
        d2C_mixed[cell.p] = acc;
    }
}

// Off-diagonal SI coupling evaluators (H_ij, S_ij).
namespace coupling {

/// H_ij = <K_i|H|K_j> off-diagonal SI-Hamiltonian element. `win` carries the pair's
/// four value channels (e/fock/lagr/eri). A null fon_cache evaluates each FON factor
/// directly. The per-microstate Fock enters only as the active block of its spin
/// difference, row fock_aa_row[L] of fock_aa.
double eval_pair_H(const PairValues& win,
                   const FonFactor* fon_pool,
                   const int* fon_idx,
                   const FonSlot* slot_pool,
                   const int* slot_idx,
                   const Coeff* coeff_pool,
                   const ValRow* e_val_pool,
                   const FockIdxPart* fock_idxpart,
                   const ValRow* fock_valpart,
                   const int* fock_pack,
                   const EriIdxPart* eri_idxpart,
                   const ValRow* eri_valpart,
                   const int* eri_pack,
                   const LagrTerm* lagr_row_pool,
                   const FONSnapshot& fons,
                   const std::vector<double>& E_L,
                   const std::vector<int>& fock_aa_row,
                   const std::vector<double>& fock_aa,
                   int n_active,
                   const reks::ActiveEriTiles& active_eri,
                   const std::vector<double>& lagrangians,
                   const double* fon_cache = nullptr);

/// S_ij = <K_i|K_j> pure-FON SI overlap over the pair's s channel. A null fon_cache
/// evaluates each FON factor directly.
double eval_pair_S(const IntSpan& s_idx, const FonFactor* fon_pool,
                   const int* fon_idx, const FonSlot* slot_pool, const int* slot_idx,
                   const Coeff* coeff_pool, const ValRow* s_row_pool,
                   const FONSnapshot& fons, const double* fon_cache = nullptr);

}  // namespace coupling

}  // namespace studio
}  // namespace reks
}  // namespace psi
