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

#ifndef REKS_STUDIO_EVAL_H
#define REKS_STUDIO_EVAL_H

#include <cmath>
#include <cstddef>
#include <limits>
#include <type_traits>
#include <utility>
#include <vector>

#include "reks_arch.h"
#include "reks_math.h"
#include "reks_si_types.h"
#include "psi4/libmints/typedefs.h"   // SharedMatrix

namespace psi {
namespace reks {
namespace studio {

// FonsT reads symbol (gen, g) at cell fon_cell_id(fons, gen, g): a FONSnapshot at slot g, a FamilyFons at its
// family's cell.
template <typename FonsT>
inline const GeminalFON& fon_cell(const FonsT& fons, int gen, int g) {
    return fon_at(fons, gen, fon_cell_id(fons, gen, g));
}

template <typename FonsT>
inline double fon_value_at(const FonValue& s, const FonsT& fons) {
    return fon_cell(fons, s.generation, s.geminal).n[s.orbital];
}

// Value of one FON factor at this snapshot: a linear factor reads its one value n; the
// radical is prod(s) sqrt(prod n) over its window (window_n==1 gives s sqrt(n[orbital]));
// the interp is prod(s) f_interp(prod n) over its two-orbital window.
template <typename FonsT>
inline double fon_factor_value(const OccupationFactor& f, const FonValue* fv,
                               const int* value_ref, const FonsT& fons, double delta) {
    if (f.kind == kFactorLinear) return fon_value_at(fv[value_ref[f.value_ref]], fons);
    double r = 1.0, sg = 1.0;
    for (int j = 0; j < f.window_n; ++j) {
        const FonValue& s = fv[value_ref[f.window_off + j]];
        const GeminalFON& cell = fon_cell(fons, s.generation, s.geminal);
        r *= cell.n[s.orbital];
        sg *= cell.s[s.orbital];
    }
    return sg * (f.kind == kFactorRadical ? std::sqrt(r) : f_interp(r, delta));
}

/// True when a FON value addresses a geminal this snapshot carries.
template <typename FonsT>
inline bool fon_value_in_snapshot(const FonValue& s, const FonsT& fons) {
    return s.generation >= 0 && s.generation < kMaxGen && s.geminal >= 0 &&
           s.geminal < static_cast<int>(fons.layers[s.generation].size());
}
inline bool fon_value_in_snapshot(const FonValue& s, const FamilyFons& v) { return fon_value_in_snapshot(s, *v.fons); }

/// True when every occupation a factor reads addresses a geminal this snapshot
/// carries (a factor of another spin sector does not).
template <typename FonsT>
inline bool fon_factor_in_snapshot(const OccupationFactor& f, const FonValue* fv,
                                   const int* value_ref, const FonsT& fons) {
    if (f.kind == kFactorLinear) return fon_value_in_snapshot(fv[value_ref[f.value_ref]], fons);
    for (int j = 0; j < f.window_n; ++j)
        if (!fon_value_in_snapshot(fv[value_ref[f.window_off + j]], fons)) return false;
    return true;
}

/// Every pool factor's value at this snapshot, indexed by pool id; a factor for another
/// spin sector is NaN.
template <typename FonsT>
inline void build_fon_cache(const OccupationFactor* fp, int n_factor, const FonValue* fv,
                            const int* value_ref, const FonsT& fons,
                            double delta, std::vector<double>& out) {
    out.assign(static_cast<size_t>(n_factor < 0 ? 0 : n_factor),
               std::numeric_limits<double>::quiet_NaN());
    for (int k = 0; k < n_factor; ++k) {
        const OccupationFactor& f = fp[k];
        if (fon_factor_in_snapshot(f, fv, value_ref, fons))
            out[k] = fon_factor_value(f, fv, value_ref, fons, delta);
    }
}

// delta = FON interpolant parameter; fac is an optional build_fon_cache result, null evaluates each
// factor directly.
struct EvalCtx {
    double delta;
    const double* fac;
};

// Product of n FON factors indexed by factor_ref[off, off+n).
template <typename FonsT>
inline double fon_product(const OccupationFactor* fp, const FonValue* fv,
                          const ForPool& factor_ref, const int* value_ref,
                          int64_t off, int n,
                          const FonsT& fons, const EvalCtx& ctx) {
    double v = 1.0;
    if (ctx.fac != nullptr) {
        for (int i = 0; i < n; ++i) v *= ctx.fac[factor_ref[off + i]];
        return v;
    }
    for (int i = 0; i < n; ++i)
        v *= fon_factor_value(fp[factor_ref[off + i]], fv, value_ref, fons, ctx.delta);
    return v;
}

template <typename FonsT>
inline double eval_term(const Term& tm, const OccupationFactor* fp, const FonValue* fv,
                        const ForPool& factor_ref, const int* value_ref,
                        const FonsT& fons, const EvalCtx& ctx) {
    return tm.coeff * fon_product(fp, fv, factor_ref, value_ref, tm.fon_off, tm.fon_n, fons, ctx);
}

// Cells of the ORDERED transition-RDM block gamma^{K_i,K_j}_{p,q} = <K_i|E_pq|K_j>
// from one row of the table, in cell-pool order; out must hold cell_n entries. The
// stored cells carry both (p,q) directions with their own signs, so a cell lands at
// exactly one position, p*N+q, and nothing is mirrored; transpose=true writes it at
// q*N+p instead, which yields gamma^{K_j,K_i} = (gamma^{K_i,K_j})^T for the partner
// row. Returns the count written (== cell_n).
template <typename FonsT>
inline int eval_rdm_cells(const BlockPools& bp, int64_t cell_off, int cell_n,
                          const FonsT& fons, const EvalCtx& ctx, int N, bool transpose,
                          RdmCell* out) {
    for (int c = 0; c < cell_n; ++c) {
        const Cell cell = load_cell(bp, cell_off + c);
        double acc = 0.0;
        for (int t = 0; t < cell.term_n; ++t)
            acc += eval_term(load_term(bp, cell.term_off + t), bp.factor, bp.fon_value,
                             bp.diag_factor_ref, bp.fon_value_ref, fons, ctx);
        out[c] = RdmCell{transpose ? cell.q * N + cell.p : cell.p * N + cell.q, acc};
    }
    return cell_n;
}

// Number of distinct positions eval_rdm_cells writes for the window, without
// evaluating a term; the same for both directions, transposition being a bijection
// of positions. `seen` is N*N scratch, zero on entry and on return.
inline int count_rdm_cells(const BlockPools& bp, int64_t cell_off, int cell_n, int N,
                           unsigned char* seen) {
    int n = 0;
    for (int c = 0; c < cell_n; ++c) {
        const CellIndex& cell = bp.cell_index[bp.cell_ref.at(cell_off + c, 1)];
        const int pq = cell.p * N + cell.q;
        if (!seen[pq]) { seen[pq] = 1; ++n; }
    }
    for (int c = 0; c < cell_n; ++c) {
        const CellIndex& cell = bp.cell_index[bp.cell_ref.at(cell_off + c, 1)];
        seen[cell.p * N + cell.q] = 0;
    }
    return n;
}

// C_L[cell.p] = sum_t coeff_t prod_k factor_k over each cell's terms of a weight row.
template <typename FonsT>
inline void eval_weight(const BlockPools& bp, int64_t cell_off, int cell_n, const FonsT& fons,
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

// depth := max(depth, WeightDepth of the terms of a weight row), the factors read as eval_weight reads them.
inline void raise_weight_depth(const BlockPools& bp, int64_t cell_off, int cell_n, WeightDepth& depth) {
    for (int c = 0; c < cell_n; ++c) {
        const Cell cell = load_cell(bp, cell_off + c);
        for (int t = 0; t < cell.term_n; ++t) {
            const Term tm = load_term(bp, cell.term_off + t);
            double fixed = tm.fon_n + 1.0, per_log = 0.0;
            for (int i = 0; i < tm.fon_n; ++i) {
                const OccupationFactor& f = bp.factor[bp.diag_factor_ref[tm.fon_off + i]];
                const double w = f.window_n;
                if (f.kind == kFactorRadical) {
                    fixed += 0.5 * (w - 1.0) + 1.0;
                } else if (f.kind == kFactorInterp) {
                    fixed += w;
                    per_log += 2.0 * w;
                }
            }
            depth.fixed   = std::max(depth.fixed, fixed);
            depth.per_log = std::max(depth.per_log, per_log);
        }
    }
}

// Weight-derivative kernels below. The differentiation variable x is one free FON DOF
// (gen, g, comp): occupation comp of FON cell g (fon_cell_id of the reader), whose last
// occupation is dependent, n_{width-1} = 2 - sum of the free ones. Each derivative is a
// Leibniz product rule over the Term's factors, folded Horner-style because every
// sub-factor is linear in the occupations.
struct DerivCtx {
    double delta;                            ///< FON interpolant parameter
    std::array<const int*, kMaxGen> width;   ///< width[gen][g] = orbital count of cell g of generation gen
};

/// Value + derivatives w.r.t. one FON DOF: v, d1 = dv/dx, d2 = d2v/dx2.
struct FacJet { double v, d1, d2; };

// d n_{s.orbital} / d x_comp for the value s read at cell id of its generation, x_comp the
// free occupation comp of cell (gt, ggt) of the given width. Zero unless s reads cell (gt, ggt):
// d n_j / d x_comp = [j == comp] - [j == width-1].
inline double fon_value_dof_deriv(const FonValue& s, int id, int gt, int ggt, int comp, int width) {
    if (s.generation != gt || id != ggt) return 0.0;
    const int occ = s.orbital;
    return (occ == comp ? 1.0 : 0.0) - (occ == width - 1 ? 1.0 : 0.0);
}

// Value and 1st/2nd derivative of one factor w.r.t. the FON DOF (gt, ggt, comp).
// Radical/interp factor = sg g(P), g = sqrt or f_interp, P = prod n over the window,
// sg = prod of the root signs s over the window (constant in x): every derivative carries sg.
template <typename FonsT>
inline FacJet fon_factor_jet(const OccupationFactor& f, const FonValue* fv, const int* value_ref,
                             const FonsT& fons, int gt, int ggt, int comp, const DerivCtx& ctx) {
    const int width = ctx.width[gt][ggt];
    switch (f.kind) {
        case kFactorLinear: {
            const FonValue& s = fv[value_ref[f.value_ref]];
            const int id = fon_cell_id(fons, s.generation, s.geminal);
            double v  = fon_at(fons, s.generation, id).n[s.orbital];
            double d1 = fon_value_dof_deriv(s, id, gt, ggt, comp, width);
            return { v, d1, 0.0 };
        }
        case kFactorRadical: {                      // one sqrt of the window's product; chain rule on R
            double R = 1.0, dR = 0.0, d2R = 0.0;    // R, dR/dx, d2R/dx2 by Horner fold (sub-factors linear)
            double sg = 1.0;
            for (int j = 0; j < f.window_n; ++j) {
                const FonValue& s = fv[value_ref[f.window_off + j]];
                const int id = fon_cell_id(fons, s.generation, s.geminal);
                const GeminalFON& cell = fon_at(fons, s.generation, id);
                double vs = cell.n[s.orbital];
                double ds = fon_value_dof_deriv(s, id, gt, ggt, comp, width);
                sg *= cell.s[s.orbital];
                d2R = d2R * vs + 2.0 * dR * ds;     // (old dR, old R) before they are updated
                dR  = dR  * vs + R * ds;
                R   = R   * vs;
            }
            if (R <= 0.0) return { 0.0, 0.0, 0.0 };
            double sq = std::sqrt(R);
            double d1 = 0.5 * dR / sq;
            double d2 = 0.5 * d2R / sq - 0.25 * dR * dR / (R * sq);
            return { sg * sq, sg * d1, sg * d2 };
        }
        default: {                                   // kFactorInterp: f_interp(P), P over the window
            double P = 1.0, dP = 0.0, d2P = 0.0;     // P, dP/dx, d2P/dx2 by Horner fold (sub-factors linear)
            double sg = 1.0;
            for (int j = 0; j < f.window_n; ++j) {
                const FonValue& s = fv[value_ref[f.window_off + j]];
                const int id = fon_cell_id(fons, s.generation, s.geminal);
                const GeminalFON& cell = fon_at(fons, s.generation, id);
                double vs = cell.n[s.orbital];
                double ds = fon_value_dof_deriv(s, id, gt, ggt, comp, width);
                sg *= cell.s[s.orbital];
                d2P = d2P * vs + 2.0 * dP * ds;      // (old dP, old P) before they are updated
                dP  = dP  * vs + P * ds;
                P   = P   * vs;
            }
            if (dP == 0.0 && d2P == 0.0) return { sg * f_interp(P, ctx.delta), 0.0, 0.0 };
            const FJet j = f_interp_jet(P, ctx.delta);
            return { sg * j.f, sg * j.d1 * dP, sg * (j.d2 * dP * dP + j.d1 * d2P) };
        }
    }
}

struct MixedFacJet { double v, di, dj, dij; };

// Value, both 1st derivatives and the mixed 2nd derivative of one factor w.r.t. the FON
// DOFs (gen_i, gi, ci) and (gen_j, gj, cj), of the same or of different generations.
// One Horner fold over the factor's window carries its product R and its three
// derivatives at once; dij is identically zero for a linear factor, and for the other
// kinds it is nonzero only where the window reaches both DOFs. Radical/interp values and
// derivatives carry the constant sign sg = prod of the root signs s over the window.
template <typename FonsT>
inline MixedFacJet fon_factor_mixed_jet(const OccupationFactor& f, const FonValue* fv,
                                        const int* value_ref,
                                        const FonsT& fons, int gen_i, int gi, int ci,
                                        int gen_j, int gj, int cj, const DerivCtx& ctx) {
    const int wi = ctx.width[gen_i][gi];
    const int wj = ctx.width[gen_j][gj];
    if (f.kind == kFactorLinear) {
        const FonValue& s = fv[value_ref[f.value_ref]];
        const int id = fon_cell_id(fons, s.generation, s.geminal);
        return { fon_at(fons, s.generation, id).n[s.orbital],
                 fon_value_dof_deriv(s, id, gen_i, gi, ci, wi),
                 fon_value_dof_deriv(s, id, gen_j, gj, cj, wj), 0.0 };
    }
    // R, dR/dx_i, dR/dx_j, d2R/(dx_i dx_j) by Horner fold (sub-factors linear)
    double R = 1.0, dRi = 0.0, dRj = 0.0, d2Rij = 0.0, sg = 1.0;
    for (int k = 0; k < f.window_n; ++k) {
        const FonValue& s = fv[value_ref[f.window_off + k]];
        const int id = fon_cell_id(fons, s.generation, s.geminal);
        const GeminalFON& cell = fon_at(fons, s.generation, id);
        double vs = cell.n[s.orbital];
        double di = fon_value_dof_deriv(s, id, gen_i, gi, ci, wi);
        double dj = fon_value_dof_deriv(s, id, gen_j, gj, cj, wj);
        sg *= cell.s[s.orbital];
        d2Rij = d2Rij * vs + dRi * dj + dRj * di;    // old dRi,dRj,R before update
        dRi   = dRi   * vs + R * di;
        dRj   = dRj   * vs + R * dj;
        R     = R     * vs;
    }
    if (f.kind == kFactorRadical) {
        if (R <= 0.0) return { 0.0, 0.0, 0.0, 0.0 };
        const double sq = std::sqrt(R);
        return { sg * sq, sg * 0.5 * dRi / sq, sg * 0.5 * dRj / sq,
                 sg * (0.5 * d2Rij / sq - 0.25 * dRi * dRj / (R * sq)) };
    }
    // kFactorInterp: prod(s) f_interp(R) over the same window
    if (dRi == 0.0 && dRj == 0.0 && d2Rij == 0.0) return { sg * f_interp(R, ctx.delta), 0.0, 0.0, 0.0 };
    const FJet j = f_interp_jet(R, ctx.delta);
    return { sg * j.f, sg * j.d1 * dRi, sg * j.d1 * dRj, sg * (j.d2 * dRi * dRj + j.d1 * d2Rij) };
}

// dC_L/dx and d2C_L/dx2 over a weight row's cells; x = FON DOF (gen, g, comp).
template <typename FonsT>
inline void eval_weight_deriv(const BlockPools& bp, int64_t cell_off, int cell_n,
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

// Value and FON derivative of one shared-determinant coefficient c_{K,D}: a palette
// coefficient times the FON monomial of factor window tm.window,
//   prod_k factor[factor_ref[k]],  k in [factor_window[w], factor_window[w + 1]).
template <typename FonsT>
inline void eval_shared_det_term_jet(const SharedDetTerm& tm, const OccupationFactor* factor,
                                     const ForPool& factor_ref, const ForPool& factor_window,
                                     const Coeff* coeff_palette, const FonValue* fon_value,
                                     const int* fon_value_ref,
                                     const FonsT& fons, const DerivCtx& ctx,
                                     int gen, int g, int comp, double& value, double& deriv) {
    const int64_t lo = factor_window[tm.window];
    const int64_t hi = factor_window[tm.window + 1];
    double P = 1.0, dP = 0.0;               // product, d/dx by Horner fold
    for (int64_t k = lo; k < hi; ++k) {
        const FacJet j = fon_factor_jet(factor[factor_ref[k]], fon_value,
                                        fon_value_ref, fons, gen, g, comp, ctx);
        dP = dP * j.v + P * j.d1;
        P  = P  * j.v;
    }
    const double c = coeff_palette[tm.coeff].coeff;
    value = c * P;
    deriv = c * dP;
}

// d2C_L/(dx_i dx_j) over a weight row's cells; x_i,x_j = FON DOFs (gen_i,g_i,c_i),(gen_j,g_j,c_j).
template <typename FonsT>
inline void eval_weight_mixed_deriv(const BlockPools& bp, int64_t cell_off, int cell_n,
                                    const FonsT& fons, const DerivCtx& ctx,
                                    int gen_i, int g_i, int c_i, int gen_j, int g_j, int c_j,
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
                                                     fons, gen_i, g_i, c_i, gen_j, g_j, c_j, ctx);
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

/// The Hamiltonian terms of one SI coupling pair in window order, each with its weight
/// w = c_t * prod(FONs_t): on_e(w, L, term) per microstate-energy term (L a file microstate id),
/// on_3(w, term) per three-orbital term (term.index = threeorb_index row), on_4(w, term) per
/// four-orbital term; term carries the coefficient and the FON window. on_4 = nullptr skips the
/// four-orbital channel.
template <class FonsT, class OnE, class On3, class On4>
inline void for_each_pair_H_term(const PairValues& win, const CouplingPools& cp, const SelectorPacks& packs,
                                 const FonsT& fons, const EvalCtx& ctx, OnE&& on_e, On3&& on_3,
                                 On4&& on_4) {
    auto fonp = [&](int64_t off, int n) {
        return fon_product(cp.factor, cp.fon_value, cp.factor_ref, cp.fon_value_ref, off, n, fons, ctx);
    };
    const int n_e = static_cast<int>(win.msenergy_ref.size() / 2);  // (L, value id) per element
    for (int t = 0; t < n_e; ++t) {
        const ValTerm e = cp.val(cp.msenergy_value, win.msenergy_ref[2 * t + 1]);
        on_e(e.coeff * fonp(e.fon_off, e.fon_n), win.msenergy_ref[2 * t], e);
    }
    for (int64_t id : win.threeorb_ref) {
        const ThreeOrbTerm f = gather_threeorb(cp, packs.threeorb, id);
        on_3(f.coeff * fonp(f.fon_off, f.fon_n), f);
    }
    if constexpr (!std::is_same_v<std::decay_t<On4>, std::nullptr_t>) {
        for (int64_t id : win.fourorb_ref) {
            const FourOrbTerm g = gather_fourorb(cp, packs.fourorb, id);
            on_4(g.coeff * fonp(g.fon_off, g.fon_n), g);
        }
    }
}

/// H_ij = <K_i|H|K_j> off-diagonal SI-Hamiltonian element. `win` carries the pair's
/// three Hamiltonian value channels (msenergy, threeorb, fourorb), read through the
/// bound sector's coupling tables `cp` and selector rows `packs`. ctx.fac == nullptr
/// evaluates each FON factor directly. A threeorb term reads x3[index], the value of its
/// index row (threeorb_values). E_L is indexed by the microstate ids of the pools' file.
/// FonsT: FONSnapshot or FamilyFons.
template <typename FonsT>
inline double eval_pair_H(const PairValues& win,
                          const CouplingPools& cp,
                          const SelectorPacks& packs,
                          const FonsT& fons,
                          const double* E_L,
                          const double* x3,
                          const reks::ActiveEriTiles& active_eri,
                          const EvalCtx& ctx) {
    double v = 0.0;
    for_each_pair_H_term(
        win, cp, packs, fons, ctx, [&](double w, int64_t L, const ValTerm&) { v += w * E_L[L]; },
        [&](double w, const ThreeOrbTerm& f) { v += w * x3[f.index]; },
        [&](double w, const FourOrbTerm& g) { v += w * active_eri.at(g.p, g.q, g.r, g.s); });
    return v;
}

/// S_ij = <K_i|K_j> pure-FON SI overlap over the pair's overlap channel. A null
/// ctx.fac == nullptr evaluates each FON factor directly. FonsT: FONSnapshot or FamilyFons.
template <typename FonsT>
inline double eval_pair_S(I64Span overlap_ref, const CouplingPools& cp,
                          const FonsT& fons, const EvalCtx& ctx) {
    double v = 0.0;
    for (int64_t id : overlap_ref) {
        const ValTerm s = cp.val(cp.overlap_value, id);
        v += s.coeff * fon_product(cp.factor, cp.fon_value, cp.factor_ref,
                                   cp.fon_value_ref, s.fon_off, s.fon_n, fons, ctx);
    }
    return v;
}

}  // namespace coupling

}  // namespace studio
}  // namespace reks
}  // namespace psi

#endif  // REKS_STUDIO_EVAL_H
