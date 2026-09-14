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
inline double fon_value_at(const FonValue& s, const FonsT& fons) {
    const auto& cell = fons.layers[s.generation][s.geminal];
    return cell.n[s.orbital];
}

// Value of one FON factor at this snapshot: a linear factor reads its one value; the
// radical takes the product over its window under one sqrt (window_n==1 gives
// sqrt(n[orbital]) exactly); f_interp takes the product over its two-orbital window.
template <typename FonsT>
inline double fon_factor_value(const OccupationFactor& f, const FonValue* fv,
                               const int* value_ref, const FonsT& fons,
                               double (*f_interp)(double)) {
    if (f.kind == kFactorLinear) return fon_value_at(fv[value_ref[f.value_ref]], fons);
    double r = 1.0;
    for (int j = 0; j < f.window_n; ++j)
        r *= fon_value_at(fv[value_ref[f.window_off + j]], fons);
    return f.kind == kFactorRadical ? std::sqrt(r) : f_interp(r);
}

/// True when a FON value addresses a geminal this snapshot carries.
template <typename FonsT>
inline bool fon_value_in_snapshot(const FonValue& s, const FonsT& fons) {
    return s.generation >= 0 && s.generation < kMaxGen && s.geminal >= 0 &&
           s.geminal < static_cast<int>(fons.layers[s.generation].size());
}

/// Every pool factor's value at this snapshot, indexed by pool id; a factor for another
/// spin sector is NaN. A factor belongs to this snapshot when every occupation of its
/// argument does.
template <typename FonsT>
inline void build_fon_cache(const OccupationFactor* fp, int n_factor, const FonValue* fv,
                            const int* value_ref, const FonsT& fons,
                            double (*f_interp)(double), std::vector<double>& out) {
    out.assign(static_cast<size_t>(n_factor < 0 ? 0 : n_factor),
               std::numeric_limits<double>::quiet_NaN());
    for (int k = 0; k < n_factor; ++k) {
        const OccupationFactor& f = fp[k];
        bool ok = true;
        if (f.kind == kFactorLinear) {
            ok = fon_value_in_snapshot(fv[value_ref[f.value_ref]], fons);
        } else {
            for (int j = 0; j < f.window_n && ok; ++j)
                ok = fon_value_in_snapshot(fv[value_ref[f.window_off + j]], fons);
        }
        if (ok) out[k] = fon_factor_value(f, fv, value_ref, fons, f_interp);
    }
}

// Product of n FON factors indexed by factor_ref[off, off+n).
template <typename FonsT>
inline double fon_product(const OccupationFactor* fp, const FonValue* fv,
                          const int* factor_ref, const int* value_ref,
                          int64_t off, int n,
                          const FonsT& fons, double (*f_interp)(double),
                          const double* fac = nullptr) {
    double v = 1.0;
    if (fac != nullptr) {
        for (int i = 0; i < n; ++i) v *= fac[factor_ref[off + i]];
        return v;
    }
    for (int i = 0; i < n; ++i)
        v *= fon_factor_value(fp[factor_ref[off + i]], fv, value_ref, fons, f_interp);
    return v;
}

// fac is an optional build_fon_cache result; null evaluates each factor directly.
struct EvalCtx {
    double (*f_interp)(double);
    const double* fac;
};

template <typename FonsT>
inline double eval_term(const Term& tm, const OccupationFactor* fp, const FonValue* fv,
                        const int* factor_ref, const int* value_ref,
                        const FonsT& fons, const EvalCtx& ctx) {
    return tm.coeff * fon_product(fp, fv, factor_ref, value_ref, tm.fon_off, tm.fon_n, fons,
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
            acc += eval_term(load_term(bp, cell.term_off + t), bp.factor, bp.fon_value,
                             bp.diag_factor_ref, bp.fon_value_ref, fons, ctx);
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
            acc += eval_term(load_term(bp, cell.term_off + t), bp.factor, bp.fon_value,
                             bp.diag_factor_ref, bp.fon_value_ref, fons, ctx);
        if (cell.p == cell.q) {
            out[n++] = RdmCell{cell.p * N + cell.q, acc};
        } else {
            out[n++] = RdmCell{cell.p * N + cell.q, 0.5 * acc};
            out[n++] = RdmCell{cell.q * N + cell.p, 0.5 * acc};
        }
    }
    return n;
}

// Number of distinct positions p*N+q that eval_rdm_cells writes for the window,
// without evaluating a term. `seen` is N*N scratch, zero on entry and on return.
inline int count_rdm_cells(const BlockPools& bp, int cell_off, int cell_n, int N,
                           unsigned char* seen) {
    int n = 0;
    for (int c = 0; c < cell_n; ++c) {
        const Cell cell = load_cell(bp, cell_off + c);
        const int pq = cell.p * N + cell.q;
        const int qp = cell.q * N + cell.p;
        if (!seen[pq]) { seen[pq] = 1; ++n; }
        if (!seen[qp]) { seen[qp] = 1; ++n; }
    }
    for (int c = 0; c < cell_n; ++c) {
        const Cell cell = load_cell(bp, cell_off + c);
        seen[cell.p * N + cell.q] = 0;
        seen[cell.q * N + cell.p] = 0;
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
            acc += eval_term(load_term(bp, cell.term_off + t), bp.factor, bp.fon_value,
                             bp.diag_factor_ref, bp.fon_value_ref, fons, ctx);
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

// d n_{s.orbital} / d x_comp; x_comp = free occupation comp of geminal (gt, ggt) of the given
// width, whose last occupation is dependent: n_{width-1} = 2 - sum of the free ones. Zero
// unless s reads (gt, ggt):  d n_j / d x_comp = [j == comp] - [j == width-1].
inline double fon_value_dof_deriv(const FonValue& s, int gt, int ggt, int comp, int width) {
    if (s.generation != gt || s.geminal != ggt) return 0.0;
    const int occ = s.orbital;
    return (occ == comp ? 1.0 : 0.0) - (occ == width - 1 ? 1.0 : 0.0);
}

// Value and 1st/2nd derivative of one factor w.r.t. the FON DOF (gt, ggt, comp).
template <typename FonsT>
inline FacJet fon_factor_jet(const OccupationFactor& f, const FonValue* fv, const int* value_ref,
                             const FonsT& fons, int gt, int ggt, int comp, const DerivCtx& ctx) {
    const int width = ctx.geminal_width[ggt];
    switch (f.kind) {
        case kFactorLinear: {
            const FonValue& s = fv[value_ref[f.value_ref]];
            double v  = fon_value_at(s, fons);
            double d1 = fon_value_dof_deriv(s, gt, ggt, comp, width);
            return { v, d1, 0.0 };
        }
        case kFactorRadical: {                      // one sqrt of the window's product; chain rule on R
            double R = 1.0, dR = 0.0, d2R = 0.0;    // R, dR/dx, d2R/dx2 by Horner fold (sub-factors linear)
            for (int j = 0; j < f.window_n; ++j) {
                const FonValue& s = fv[value_ref[f.window_off + j]];
                double vs = fon_value_at(s, fons);
                double ds = fon_value_dof_deriv(s, gt, ggt, comp, width);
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
        default: {                                   // kFactorInterp: f_interp(P), P over the window
            double P = 1.0, dP = 0.0, d2P = 0.0;     // P, dP/dx, d2P/dx2 by Horner fold (sub-factors linear)
            for (int j = 0; j < f.window_n; ++j) {
                const FonValue& s = fv[value_ref[f.window_off + j]];
                double vs = fon_value_at(s, fons);
                double ds = fon_value_dof_deriv(s, gt, ggt, comp, width);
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
// DOFs (gt, gi, ci) and (gt, gj, cj). One Horner fold over the factor's window carries
// its product R and its three derivatives at once; dij is identically zero for a linear
// factor, and for the other kinds it is nonzero only where the window reaches both DOFs.
template <typename FonsT>
inline MixedFacJet fon_factor_mixed_jet(const OccupationFactor& f, const FonValue* fv,
                                        const int* value_ref,
                                        const FonsT& fons, int gt, int gi, int ci,
                                        int gj, int cj, const DerivCtx& ctx) {
    const int wi = ctx.geminal_width[gi];
    const int wj = ctx.geminal_width[gj];
    if (f.kind == kFactorLinear) {
        const FonValue& s = fv[value_ref[f.value_ref]];
        return { fon_value_at(s, fons),
                 fon_value_dof_deriv(s, gt, gi, ci, wi),
                 fon_value_dof_deriv(s, gt, gj, cj, wj), 0.0 };
    }
    // R, dR/dx_i, dR/dx_j, d2R/(dx_i dx_j) by Horner fold (sub-factors linear)
    double R = 1.0, dRi = 0.0, dRj = 0.0, d2Rij = 0.0;
    for (int k = 0; k < f.window_n; ++k) {
        const FonValue& s = fv[value_ref[f.window_off + k]];
        double vs = fon_value_at(s, fons);
        double di = fon_value_dof_deriv(s, gt, gi, ci, wi);
        double dj = fon_value_dof_deriv(s, gt, gj, cj, wj);
        d2Rij = d2Rij * vs + dRi * dj + dRj * di;    // old dRi,dRj,R before update
        dRi   = dRi   * vs + R * di;
        dRj   = dRj   * vs + R * dj;
        R     = R     * vs;
    }
    if (f.kind == kFactorRadical) {
        if (R <= 0.0) return { 0.0, 0.0, 0.0, 0.0 };
        const double sq = std::sqrt(R);
        return { sq, 0.5 * dRi / sq, 0.5 * dRj / sq,
                 0.5 * d2Rij / sq - 0.25 * dRi * dRj / (R * sq) };
    }
    // kFactorInterp: f_interp(R) over the same window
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
                FacJet j = fon_factor_jet(bp.factor[bp.diag_factor_ref[tm.fon_off + k]],
                                          bp.fon_value, bp.fon_value_ref, fons, gen, g, comp, ctx);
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
            FacJet j = fon_factor_jet(bp.factor[bp.diag_factor_ref[tm.fon_off + k]],
                                      bp.fon_value, bp.fon_value_ref, fons, gen, g, comp, ctx);
            dP = dP * j.v + P * j.d1;
            P  = P  * j.v;
        }
        value += tm.coeff * P;
        deriv += tm.coeff * dP;
    }
}

// Value and FON derivative of one shared-determinant coefficient c_{K,D}: its term, a
// palette coefficient times a monomial over the shared-det factor pool, whose factors
// are stored outright rather than by index.
template <typename FonsT>
inline void eval_shared_det_term_jet(const SharedDetTerm& tm,
                                     const OccupationFactor* shared_det_factor,
                                     const Coeff* coeff_palette, const FonValue* fon_value,
                                     const int* fon_value_ref,
                                     const FonsT& fons, const DerivCtx& ctx,
                                     int gen, int g, int comp, double& value, double& deriv) {
    double P = 1.0, dP = 0.0;               // product, d/dx by Horner fold
    for (int k = 0; k < tm.fon_n; ++k) {
        const FacJet j = fon_factor_jet(shared_det_factor[tm.fon_off + k], fon_value,
                                        fon_value_ref, fons, gen, g, comp, ctx);
        dP = dP * j.v + P * j.d1;
        P  = P  * j.v;
    }
    const double c = coeff_palette[tm.coeff].coeff;
    value = c * P;
    deriv = c * dP;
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
                const OccupationFactor& f = bp.factor[bp.diag_factor_ref[tm.fon_off + k]];
                MixedFacJet j = fon_factor_mixed_jet(f, bp.fon_value, bp.fon_value_ref,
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
/// four value channels (msenergy, threeorb, oneorb, fourorb). A null fon_cache
/// evaluates each FON factor directly. The per-microstate Fock enters only as the
/// active block of its spin difference, row fock_aa_row[L] of fock_aa.
double eval_pair_H(const PairValues& win,
                   const OccupationFactor* factor,
                   const int* factor_ref,
                   const FonValue* fon_value,
                   const int* fon_value_ref,
                   const Coeff* coeff_palette,
                   const ValueRow* msenergy_value,
                   const ThreeOrbIndex* threeorb_index,
                   const ValueRow* threeorb_value,
                   const int* threeorb_selector,
                   const FourOrbIndex* fourorb_index,
                   const ValueRow* fourorb_value,
                   const int* fourorb_selector,
                   const OneOrbRow* oneorb_row,
                   const FONSnapshot& fons,
                   const std::vector<double>& E_L,
                   const std::vector<int>& fock_aa_row,
                   const std::vector<double>& fock_aa,
                   int n_active,
                   const reks::ActiveEriTiles& active_eri,
                   const std::vector<double>& lagrangians,
                   const double* fon_cache = nullptr);

/// S_ij = <K_i|K_j> pure-FON SI overlap over the pair's overlap channel. A null
/// fon_cache evaluates each FON factor directly.
double eval_pair_S(const IntSpan& overlap_ref, const OccupationFactor* factor,
                   const int* factor_ref, const FonValue* fon_value, const int* fon_value_ref,
                   const Coeff* coeff_palette, const ValueRow* overlap_value,
                   const FONSnapshot& fons, const double* fon_cache = nullptr);

}  // namespace coupling

}  // namespace studio
}  // namespace reks
}  // namespace psi
