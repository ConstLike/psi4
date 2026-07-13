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

// Product of n FON factors at [off, off+n); sqrt-group accumulates its radicand
// under one sqrt (rad_n==1 gives sqrt(n[occ]) exactly).
template <typename FonsT>
inline double fon_product(const FonFactor* fp, const FonSlot* sp,
                          const int* fon_idx, const int* slot_idx,
                          int off, int n,
                          const FonsT& fons, double (*f_interp)(double)) {
    double v = 1.0;
    for (int i = 0; i < n; ++i) {
        const FonFactor& f = fp[fon_idx[off + i]];
        switch (f.kind) {
            case kFonLinear:
                v *= fon_slot_value(sp[slot_idx[f.slot]], fons);
                break;
            case kFonSqrtGroup: {
                double r = 1.0;
                for (int j = 0; j < f.rad_n; ++j)
                    r *= fon_slot_value(sp[slot_idx[f.rad_off + j]], fons);
                v *= std::sqrt(r);
                break;
            }
            case kFonFinterp: {
                double prod = 1.0;
                for (int j = 0; j < f.rad_n; ++j)
                    prod *= fon_slot_value(sp[slot_idx[f.rad_off + j]], fons);
                v *= f_interp(prod);
                break;
            }
        }
    }
    return v;
}

struct EvalCtx {
    double (*f_interp)(double);
};

template <typename FonsT>
inline double eval_term(const Term& tm, const FonFactor* fp, const FonSlot* sp,
                        const int* fon_idx, const int* slot_idx,
                        const FonsT& fons, const EvalCtx& ctx) {
    return tm.coeff * fon_product(fp, sp, fon_idx, slot_idx, tm.fon_off, tm.fon_n, fons, ctx.f_interp);
}

// Ordered signed transition-RDM block: out[p*N+q] = gamma^{K_i,K_j}_{p,q}. The
// stored cells carry BOTH (p,q) directions with their signs -- no mirroring.
// transpose=true writes out[q*N+p] instead, yielding gamma^{K_j,K_i} = (gamma^{K_i,K_j})^T.
template <typename FonsT>
inline void eval_rdm_block_signed(const BlockPools& bp, const BlockRow& r, const FonsT& fons,
                                  const EvalCtx& ctx, double* out, int N, bool transpose) {
    for (int c = 0; c < r.cell_n; ++c) {
        const Cell cell = load_cell(bp, r.cell_off + c);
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

template <typename FonsT>
inline void eval_weight(const BlockPools& bp, const BlockRow& w, const FonsT& fons,
                        const EvalCtx& ctx, std::vector<double>& C_L) {
    for (int c = 0; c < w.cell_n; ++c) {
        const Cell cell = load_cell(bp, w.cell_off + c);
        double acc = 0.0;
        for (int t = 0; t < cell.term_n; ++t)
            acc += eval_term(load_term(bp, cell.term_off + t), bp.fon_pool, bp.fon_slot_pool,
                             bp.fon_idx, bp.fon_slot_idx, fons, ctx);
        C_L[cell.p] = acc;               // cell.p == microstate L
    }
}

// Binary search over a sorted-(key_i,key_j) BlockRow index.
inline const BlockRow* find_block(const BlockRow* rows, int n, int ki, int kj) {
    int lo = 0, hi = n;
    while (lo < hi) {
        int mid = (lo + hi) / 2;
        const BlockRow& r = rows[mid];
        if (r.key_i < ki || (r.key_i == ki && r.key_j < kj)) lo = mid + 1;
        else hi = mid;
    }
    if (lo < n && rows[lo].key_i == ki && rows[lo].key_j == kj) return &rows[lo];
    return nullptr;
}

// Binary search over the sorted-(K_i,K_j) off-diagonal coupling PairCoupling index.
inline const coupling::PairCoupling* find_pair(const coupling::PairCoupling* pairs,
                                               int n, int K_i, int K_j) {
    int lo = 0, hi = n;
    while (lo < hi) {
        int mid = (lo + hi) / 2;
        const coupling::PairCoupling& r = pairs[mid];
        if (r.K_i < K_i || (r.K_i == K_i && r.K_j < K_j)) lo = mid + 1;
        else hi = mid;
    }
    if (lo < n && pairs[lo].K_i == K_i && pairs[lo].K_j == K_j) return &pairs[lo];
    return nullptr;
}

// Binary search over the sorted-(key_i<key_j) shared-determinant pair table.
inline const SdetPair* find_sdet_pair(const SdetPair* pairs, int n, int ki, int kj) {
    int lo = 0, hi = n;
    while (lo < hi) {
        int mid = (lo + hi) / 2;
        const SdetPair& r = pairs[mid];
        if (r.key_i < ki || (r.key_i == ki && r.key_j < kj)) lo = mid + 1;
        else hi = mid;
    }
    if (lo < n && pairs[lo].key_i == ki && pairs[lo].key_j == kj) return &pairs[lo];
    return nullptr;
}

// Binary search over a sorted-(ki<=kj) pair set: true iff (ki,kj) is present.
inline bool has_b50(const B50Pair* pairs, int n, int ki, int kj) {
    int a = ki, b = kj;
    if (a > b) { int t = a; a = b; b = t; }
    int lo = 0, hi = n;
    while (lo < hi) {
        int mid = (lo + hi) / 2;
        if (pairs[mid].i < a || (pairs[mid].i == a && pairs[mid].j < b)) lo = mid + 1;
        else hi = mid;
    }
    return lo < n && pairs[lo].i == a && pairs[lo].j == b;
}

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
            for (int j = 0; j < f.rad_n; ++j) {
                const FonSlot& s = sp[slot_idx[f.rad_off + j]];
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
        case kFonFinterp: {                          // f_interp(P), P = prod over slot window
            double P = 1.0, dP = 0.0, d2P = 0.0;     // P, dP/dx, d2P/dx2 by Horner fold (sub-factors linear)
            for (int j = 0; j < f.rad_n; ++j) {
                const FonSlot& s = sp[slot_idx[f.rad_off + j]];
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
    return { 0.0, 0.0, 0.0 };                        // unreachable: kFonDociC rejected at load
}

// Mixed 2nd derivative d2f / (dx_i dx_j) of one FonFactor over the FON DOFs (gt, gi, ci)
// and (gt, gj, cj); R = product over the factor's slot window.
template <typename FonsT>
inline double fon_factor_mixed2(const FonFactor& f, const FonSlot* sp, const int* slot_idx,
                                const FonsT& fons, int gt, int gi, int ci, int gj, int cj,
                                const DerivCtx& ctx) {
    if (f.kind == kFonLinear) return 0.0;            // linear factor: d2/(dx_i dx_j) == 0
    const int wi = ctx.geminal_width[gi];
    const int wj = ctx.geminal_width[gj];
    // R, dR/dx_i, dR/dx_j, d2R/(dx_i dx_j) by Horner fold (sub-factors linear)
    double R = 1.0, dRi = 0.0, dRj = 0.0, d2Rij = 0.0;
    for (int k = 0; k < f.rad_n; ++k) {
        const FonSlot& s = sp[slot_idx[f.rad_off + k]];
        double vs = fon_slot_value(s, fons);
        double di = fon_slot_dof_deriv(s, gt, gi, ci, wi);
        double dj = fon_slot_dof_deriv(s, gt, gj, cj, wj);
        d2Rij = d2Rij * vs + dRi * dj + dRj * di;    // old dRi,dRj,R before update
        dRi   = dRi   * vs + R * di;
        dRj   = dRj   * vs + R * dj;
        R     = R     * vs;
    }
    if (f.kind == kFonSqrtGroup) {
        if (R <= 0.0) return 0.0;
        double sq = std::sqrt(R);
        return 0.5 * d2Rij / sq - 0.25 * dRi * dRj / (R * sq);
    }
    // kFonFinterp (kFonDociC rejected at load)
    return ctx.d2f_interp(R) * dRi * dRj + ctx.df_interp(R) * d2Rij;
}

// dC_L/dx and d2C_L/dx2 over a weight BlockRow; x = FON DOF (gen, g, comp).
template <typename FonsT>
inline void eval_weight_deriv(const BlockPools& bp, const BlockRow& w, const FonsT& fons,
                              const DerivCtx& ctx, int gen, int g, int comp,
                              std::vector<double>& dC, std::vector<double>& d2C) {
    for (int c = 0; c < w.cell_n; ++c) {
        const Cell cell = load_cell(bp, w.cell_off + c);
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

// d2C_L/(dx_i dx_j) over a weight BlockRow; x_i,x_j = FON DOFs (gen,g_i,c_i),(gen,g_j,c_j).
template <typename FonsT>
inline void eval_weight_mixed_deriv(const BlockPools& bp, const BlockRow& w, const FonsT& fons,
                                    const DerivCtx& ctx, int gen, int g_i, int c_i,
                                    int g_j, int c_j, std::vector<double>& d2C_mixed) {
    for (int c = 0; c < w.cell_n; ++c) {
        const Cell cell = load_cell(bp, w.cell_off + c);
        double acc = 0.0;
        for (int t = 0; t < cell.term_n; ++t) {
            const Term tm = load_term(bp, cell.term_off + t);
            double P = 1.0, dPi = 0.0, dPj = 0.0, d2Pij = 0.0;
            for (int k = 0; k < tm.fon_n; ++k) {
                const FonFactor& f = bp.fon_pool[bp.fon_idx[tm.fon_off + k]];
                FacJet ji = fon_factor_jet(f, bp.fon_slot_pool, bp.fon_slot_idx, fons, gen, g_i, c_i, ctx);
                double dj = fon_factor_jet(f, bp.fon_slot_pool, bp.fon_slot_idx, fons, gen, g_j, c_j, ctx).d1;
                double dij = fon_factor_mixed2(f, bp.fon_slot_pool, bp.fon_slot_idx, fons, gen, g_i, c_i, g_j, c_j, ctx);
                d2Pij = d2Pij * ji.v + dPi * dj + dPj * ji.d1 + P * dij;   // old dPi,dPj,P before update
                dPi   = dPi   * ji.v + P * ji.d1;
                dPj   = dPj   * ji.v + P * dj;
                P     = P     * ji.v;
            }
            acc += tm.coeff * d2Pij;
        }
        d2C_mixed[cell.p] = acc;
    }
}

// Off-diagonal SI coupling evaluators (H_ij, S_ij).
namespace coupling {

/// H_ij = <K_i|H|K_j> off-diagonal SI-Hamiltonian element. base resolves the pair's
/// per-channel int windows (e/fock/lagr/eri/s) by KIND-1 byte offset.
double eval_pair_H(const PairCoupling& pair,
                   const uint8_t* base,
                   const FonFactor* fon_pool,
                   const int* fon_idx,
                   const FonSlot* slot_pool,
                   const int* slot_idx,
                   const ETermVal* e_val_pool,
                   const FockIdxPart* fock_idxpart,
                   const FockValPart* fock_valpart,
                   const int* fock_pack,
                   const EriIdxPart* eri_idxpart,
                   const EriValPart* eri_valpart,
                   const int* eri_pack,
                   const LagrTerm* lagr_row_pool,
                   const FONSnapshot& fons,
                   const std::vector<double>& E_L,
                   const std::vector<SharedMatrix>& F_arows_a_L,
                   const std::vector<SharedMatrix>& F_arows_b_L,
                   const std::vector<int>& active_mo_indices,
                   const reks::ActiveEriTiles& active_eri,
                   const std::vector<double>& lagrangians);

/// S_ij = <K_i|K_j> pure-FON SI overlap.
double eval_pair_S(const PairCoupling& pair, const uint8_t* base, const FonFactor* fon_pool,
                   const int* fon_idx, const FonSlot* slot_pool, const int* slot_idx,
                   const STerm* s_row_pool, const FONSnapshot& fons);

}  // namespace coupling

}  // namespace studio
}  // namespace reks
}  // namespace psi
