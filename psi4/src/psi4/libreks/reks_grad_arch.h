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

// d(one factor) / d x_{comp} of the FON DOF (gen, g, comp), width = geminal_width[g];
// zero when no value of the factor reads (gen, g).
// Radical: d/dx sqrt(prod_j v_j) = 0.5/sqrt(prod) * sum_j (dv_j/dx) prod_{k!=j} v_k.
// Interp: d/dx f(P) = f'(P) dP/dx, P = prod over the two-orbital window.
template <typename FonsT>
inline double grad_fon_factor_deriv(const OccupationFactor& f, const FonValue* fv,
                                    const int* value_ref, int gen, int g, int comp, int width,
                                    const FonsT& fons,
                                    double (*f_interp)(double),
                                    double (*df_interp)(double)) {
    switch (f.kind) {
        case kFactorLinear: {
            const FonValue& s = fv[value_ref[f.value_ref]];
            return fon_value_dof_deriv(s, gen, g, comp, width);
        }
        case kFactorRadical: {
            const int n = f.window_n;
            double r = 1.0;
            for (int j = 0; j < n; ++j)
                r *= fon_value_at(fv[value_ref[f.window_off + j]], fons);
            double dr = 0.0;
            for (int j = 0; j < n; ++j) {
                const FonValue& sj = fv[value_ref[f.window_off + j]];
                const double dvj = fon_value_dof_deriv(sj, gen, g, comp, width);
                if (dvj == 0.0) continue;
                double rest = 1.0;
                for (int k = 0; k < n; ++k)
                    if (k != j) rest *= fon_value_at(fv[value_ref[f.window_off + k]], fons);
                dr += dvj * rest;
            }
            return dr == 0.0 ? 0.0 : 0.5 / std::sqrt(r) * dr;
        }
        default: {                                   // kFactorInterp
            double P = 1.0, dP = 0.0;                // Horner fold, sub-factors linear
            for (int j = 0; j < f.window_n; ++j) {
                const FonValue& s = fv[value_ref[f.window_off + j]];
                double vs = fon_value_at(s, fons);
                double ds = fon_value_dof_deriv(s, gen, g, comp, width);
                dP = dP * vs + P * ds;               // uses old P
                P  = P  * vs;
            }
            return df_interp(P) * dP;
        }
    }
}

/// FON DOF (gen, g, comp) -> flat response-variable index v, -1 for a DOF that is
/// no variable (a frozen pinned DOF, a geminal without variables); the
/// reverse map var[v] carries the DOF and its geminal width, which is what the
/// derivative primitive takes.
struct FonVarIndex {
    struct Dof { int gen, g, comp, width; };
    std::vector<Dof> var;
    std::vector<int> width;    ///< [g] -> orbital count of geminal slot g
    std::vector<int> slot;     ///< [(gen * n_gem + g) * kMaxGemOrb + comp] -> v or -1

    explicit FonVarIndex(const std::vector<int>& geminal_widths)
        : width(geminal_widths),
          slot(static_cast<size_t>(kMaxGen) * geminal_widths.size() * kMaxGemOrb, -1) {}

    int n_var() const { return static_cast<int>(var.size()); }
    int at(int gen, int g, int comp) const {
        return slot[(static_cast<size_t>(gen) * width.size() + g) * kMaxGemOrb + comp];
    }
    /// Appends the DOF as the next variable; returns its index.
    int add(int gen, int g, int comp) {
        const int v = add_unslotted(gen, g, comp);
        slot[(static_cast<size_t>(gen) * width.size() + g) * kMaxGemOrb + comp] = v;
        return v;
    }
    /// Appends a variable that no occupation read of this index resolves to (a DOF
    /// of another run sector's FON snapshot); returns its index.
    int add_unslotted(int gen, int g, int comp) {
        const int v = n_var();
        var.push_back(Dof{gen, g, comp, width[g]});
        return v;
    }
    /// fn(v) for every variable the occupation read s depends on: n_j with j free is
    /// the DOF comp = j; the dependent n_{width-1} = 2 - sum of the free comps reads
    /// every DOF of its geminal (the convention fon_value_dof_deriv encodes).
    template <typename Fn>
    void for_each_var(const FonValue& s, Fn&& fn) const {
        const int w = width[s.geminal];
        if (s.orbital < w - 1) {
            const int v = at(s.generation, s.geminal, s.orbital);
            if (v >= 0) fn(v);
            return;
        }
        for (int c = 0; c < w - 1; ++c) {
            const int v = at(s.generation, s.geminal, c);
            if (v >= 0) fn(v);
        }
    }
};

/// Sparse accumulator of a FON derivative over the response variables: out[v]
/// is the running sum for the variables in `touched` and exactly zero elsewhere.
/// The term-level scratch (tot, term_vars, win_id, win_fac) belongs to
/// grad_fon_product_deriv_all; win_fac holds the factor values of its last window.
struct FonDerivAcc {
    std::vector<double>  out;
    std::vector<int>     touched;
    std::vector<char>    is_touched;
    std::vector<double>  tot;
    std::vector<int>     term_vars, term_seen;
    std::vector<int64_t> win_id;
    std::vector<double>  win_fac;
    int term_stamp = 0;

    explicit FonDerivAcc(int n_var)
        : out(static_cast<size_t>(n_var), 0.0), is_touched(static_cast<size_t>(n_var), 0),
          tot(static_cast<size_t>(n_var), 0.0), term_seen(static_cast<size_t>(n_var), 0) {}

    void add(int v, double x) {
        out[v] += x;
        if (!is_touched[v]) {
            is_touched[v] = 1;
            touched.push_back(v);
        }
    }
    /// Back to all-zero: only the touched entries are cleared.
    void clear() {
        for (int v : touched) {
            out[v] = 0.0;
            is_touched[v] = 0;
        }
        touched.clear();
    }
};

/// d f_a/dx_v of every pool factor a over the response variables its occupation
/// reads select (FonVarIndex::for_each_var), CSR by factor: row a is
/// var/d[row_ptr[a], row_ptr[a + 1]), zero derivatives dropped, factors of
/// another spin sector empty. The derivative companion of build_fon_cache: the
/// pool is a few thousand factors, the coupling terms tens of millions of
/// windows over it.
struct FonDerivCache {
    std::vector<int>    row_ptr;
    std::vector<int>    var;
    std::vector<double> d;
};

template <typename FonsT>
inline void build_fon_deriv_cache(const OccupationFactor* fp, int n_factor, const FonValue* fv,
                                  const int* value_ref, const FonVarIndex& index,
                                  const FonsT& fons,
                                  double (*f_interp)(double),
                                  double (*df_interp)(double),
                                  FonDerivCache& out) {
    const int nf = n_factor < 0 ? 0 : n_factor;
    out.row_ptr.assign(static_cast<size_t>(nf) + 1, 0);
    out.var.clear();
    out.d.clear();
    std::vector<int> vars;
    std::vector<int> seen(static_cast<size_t>(index.n_var()), 0);
    int stamp = 0;
    for (int a = 0; a < nf; ++a) {
        const OccupationFactor& f = fp[a];
        if (fon_factor_in_snapshot(f, fv, value_ref, fons)) {
            ++stamp;
            vars.clear();
            auto collect = [&](int v) {
                if (seen[v] == stamp) return;
                seen[v] = stamp;
                vars.push_back(v);
            };
            if (f.kind == kFactorLinear) {
                index.for_each_var(fv[value_ref[f.value_ref]], collect);
            } else {
                for (int j = 0; j < f.window_n; ++j)
                    index.for_each_var(fv[value_ref[f.window_off + j]], collect);
            }
            for (int v : vars) {
                const FonVarIndex::Dof& x = index.var[v];
                const double dv = grad_fon_factor_deriv(f, fv, value_ref, x.gen, x.g, x.comp,
                                                        x.width, fons, f_interp, df_interp);
                if (dv == 0.0) continue;
                out.var.push_back(v);
                out.d.push_back(dv);
            }
        }
        out.row_ptr[static_cast<size_t>(a) + 1] = static_cast<int>(out.var.size());
    }
}

// Product rule of the n-factor window factor_ref[off..off+n-1] over every variable
// it reads: acc.out[v] += coeff * d(prod)/dx_v * payload. Factor i contributes
// d f_i/dx_v * prod_{k != i} f_k for the variables of its FonDerivCache row; per
// variable the factor contributions are summed in window order. fac is the
// build_fon_cache values of the same pool; on return acc.win_fac[0 .. n) holds
// f_k = fac[factor_ref[off + k]].
inline void grad_fon_product_deriv_all(const ForPool& factor_ref, int64_t off, int n,
                                       const double* fac, const FonDerivCache& dfac,
                                       double coeff, double payload, FonDerivAcc& acc) {
    ++acc.term_stamp;
    if (acc.win_id.size() < static_cast<size_t>(n)) {
        acc.win_id.resize(static_cast<size_t>(n));
        acc.win_fac.resize(static_cast<size_t>(n));
    }
    int64_t* ids = acc.win_id.data();
    double*  f   = acc.win_fac.data();
    factor_ref.gather(off, n, 0, ids);
    for (int k = 0; k < n; ++k) f[k] = fac[ids[k]];
    for (int i = 0; i < n; ++i) {
        const int64_t a = ids[i];
        const int k0 = dfac.row_ptr[a];
        const int k1 = dfac.row_ptr[a + 1];
        if (k0 == k1) continue;
        double rest = 1.0;
        for (int k = 0; k < n; ++k)
            if (k != i) rest *= f[k];
        for (int k = k0; k < k1; ++k) {
            const int v = dfac.var[k];
            acc.tot[v] += dfac.d[k] * rest;
            if (acc.term_seen[v] != acc.term_stamp) {
                acc.term_seen[v] = acc.term_stamp;
                acc.term_vars.push_back(v);
            }
        }
    }
    for (int v : acc.term_vars) {
        acc.add(v, coeff * acc.tot[v] * payload);
        acc.tot[v] = 0.0;
    }
    acc.term_vars.clear();
}

/// out[L] += scale * dC^SA_L/dx of the FON DOF (gen, g, comp) of run sector s:
///   dC^SA_L/dx = sum_{K in sector s} w_K dC^K_L/dx  at fon_state[s].
/// A config of another sector reads another snapshot, so its derivative is zero.
/// dC, d2C: catalog-microstate scratch.
void sa_weight_derivs_add(const Cassette& sa_cassette, int s, int gen, int g, int comp,
                          const std::vector<FONSnapshot>& fon_state, double scale,
                          std::vector<double>& out, std::vector<double>& dC,
                          std::vector<double>& d2C);

/// dW[w]/dx of the FON DOF (gen, g, comp) of run sector s for every lagrangian w.
/// Zero when the SA pool of sector s does not read (gen, g).
std::vector<double> lagrangian_dW(const Cassette& sa_cassette,
                                  int s, int gen, int g, int comp,
                                  const std::vector<FONSnapshot>& fon_state,
                                  const std::vector<SharedMatrix>& F_arows_a_L,
                                  const std::vector<SharedMatrix>& F_arows_b_L,
                                  const std::vector<int>& active_mo_indices);

/// The variables whose lagrangian derivative dW/dx_v is not identically zero,
/// with those vectors: entry k is variable var[k] with dW[k] over the lagrangians.
struct LagrangianDerivs {
    std::vector<int>                 var;
    std::vector<std::vector<double>> dW;
};

/// A decoded value row: coefficient and FON window.
using coupling::ValTerm;

/// d(H_{K_i,K_j})/dx_v for every response variable v, accumulated into acc (zero
/// on entry, the touched variables listed on exit): sum over channels (msenergy,
/// threeorb, oneorb, fourorb) of the FON product-rule derivative times the
/// channel value; the one-orbital channel additionally adds coeff*prod(fons) *
/// dW_v[pair] for the variables the lagrangian W[pair] depends on. `win` carries
/// the pair's value channels, read through the coupling tables `cp` and selector
/// rows `packs`. The three-orbital channel contracts against the active block of
/// the per-microstate Fock spin difference, row fock_aa_row[L] of fock_aa; E_L and
/// fock_aa_row are indexed by the microstate ids of the pools' file.
/// fon_cache / fon_deriv are the pool's factor values (build_fon_cache) and
/// derivatives (build_fon_deriv_cache) at the snapshot.
void eval_pair_dH_dn_all(const coupling::PairValues& win,
                         const coupling::CouplingPools& cp,
                         const SelectorPacks& packs,
                         const double* E_L,
                         const int* fock_aa_row,
                         const std::vector<double>& fock_aa,
                         int n_active,
                         const ActiveEriTiles& active_eri,
                         const std::vector<double>& lagrangians,
                         const LagrangianDerivs& dW,
                         const double* fon_cache,
                         const FonDerivCache& fon_deriv,
                         FonDerivAcc& acc);

/// d(S_{K_i,K_j})/dx_v for every response variable v, accumulated into acc: the
/// pair's overlap channel, pure-FON product rule.
void eval_pair_dS_dn_all(const I64Span& overlap_ref,
                         const coupling::CouplingPools& cp,
                         const double* fon_cache,
                         const FonDerivCache& fon_deriv,
                         FonDerivAcc& acc);

/// dH_KK/dx_v of config K's diagonal for every response variable v, written to
/// out[0, n_var): the weight-derivative contraction over K's microstate writes,
/// evaluated once per DOF of the geminals K reads (config_dep), zero elsewhere.
/// dC/d2C are weight-derivative scratch of the cassette's microstate count.
void diag_dH_all(const Cassette& cassette, int K,
                 const FONSnapshot& fons,
                 const std::vector<double>& E_L,
                 const FonVarIndex& index,
                 std::vector<double>& dC, std::vector<double>& d2C,
                 double* out);
/// One response-work unit: a physical root of one SI cassette, or (when
/// c_bra is set) the directed transition column (I -> J) of a coupling pair.
/// c is the root's SIResult coeffs row (length = cassette's n_states),
/// copied at deck build.
///
/// State target (c_bra empty): the response RHS differentiates the
/// quadratic form c^T (H - E_m S) c.
/// Transition column (c_bra set): c_bra = a_I, c = a_J, E_m = E_J
/// (the KET energy weights the dS rows), root = J; the RHS differentiates
/// the bilinear form a_I^T (H - E_J S) a_J at frozen coefficients -- the
/// coupling numerator N_IJ = a_I^T (nabla H - E_J nabla S) a_J.
///
/// A state target carries who requested it: gradient (SI_REKS_GRAD),
/// properties (SI_REKS_PROPERTY_FOR), nac (root of a coupling pair). Only
/// gradient and nac targets enter the nuclear sweep.
struct GradTarget {
    int cassette;
    int root;
    std::vector<double> c;
    double E_m;
    std::vector<double> c_bra;
    bool gradient = false;
    bool properties = false;
    bool nac = false;

    bool swept() const { return gradient || nac; }
};

/// One nonadiabatic-coupling work unit: the directed pair (I -> J) of two
/// distinct physical roots of one SI cassette. c_I/c_J are the roots'
/// SIResult coeffs rows (length = the cassette's n_states). The reverse
/// coupling J -> I is minus this one and is never stored as its own request.
struct PairRequest {
    int cassette;
    int I;
    int J;
    std::vector<double> c_I;
    std::vector<double> c_J;
    double E_I;
    double E_J;
};

/// One SA-converged FON free variable: occupation comp of geminal g in the FON
/// snapshot of run sector s (reel.fon_state[s]).
struct SaVar {
    int s;
    int g;
    int comp = 0;
};

/// One fon_relax-relaxed FON free variable of run sector s, stationary against
/// the diagonal of its primary config (min-index reader of the sector's pool).
struct RelaxVar {
    int s;
    int g;
    int comp = 0;
    int K_primary;
};

/// Gradient pool: ordered targets and the stationary FON variable set.
struct GradDeck {
    /// SCF energy catalog; .data is static rodata -- outlives the deck.
    const studio::Catalog* catalog;
    std::vector<GradTarget> targets;
    int followed = -1;                 ///< index into targets

    /// v-range, per FON generation: SA-converged FON DOFs (SCF stationarity)
    /// and fon_relax-relaxed variables (primary-config stationarity), each in
    /// its run sector's FON snapshot; sector-ascending, then (g, comp).
    std::array<std::vector<SaVar>, kMaxGen>    sa_vars;
    std::array<std::vector<RelaxVar>, kMaxGen> relax_vars;

    /// Nonadiabatic coupling requests; every referenced root also appears in
    /// targets (synthesized when not explicitly ordered).
    std::vector<PairRequest> nac_pairs;

    /// True when a target enters the nuclear sweep.
    bool has_gradient() const {
        for (const GradTarget& t : targets)
            if (t.swept()) return true;
        return false;
    }
    bool has_properties() const {
        for (const GradTarget& t : targets)
            if (t.properties) return true;
        return false;
    }
};

/// Coupling pairs ordered for one SI cassette: directed root pairs (I, J), and
/// all = every (I < J) pair over the cassette's gradient-ordered roots.
struct NacOrder {
    std::vector<std::array<int, 2>> pairs;
    bool all = false;
    bool empty() const { return pairs.empty() && !all; }
};

/// The followed state of a request as (cassette, root), {-1, -1} = the SA
/// ensemble: the FIRST-LISTED root of the first nonempty gradient order list
/// ({-1} = all -> root 0), else the lowest pair root of the first cassette
/// with listed pairs.
std::array<int, 2> followed_state(const std::vector<std::vector<int>>& orders,
                                  const std::vector<NacOrder>& nac_orders);

/// Build the response deck. orders[e] lists the gradient roots of cassette e,
/// prop_orders[e] the property roots ({-1} = all physical roots in either);
/// a root in both is one target with both flags. The followed target is
/// followed_state(orders, nac_orders); a deck without gradient or NAC targets
/// has followed = -1. Targets are stored sorted by (cassette, root).
/// Validates every root against its cassette's n_physical, warns on
/// quasi-degenerate roots (|E_m - E_k| < degen_tol against any other physical
/// root), and derives the v-range per run sector s: SA variables over
/// sa_cassette.geminals_active(s, gen), relax variables via
/// fon_relax::relax_groups over relax_pools[s] with that sector's SA geminals
/// frozen -- the sets the SCF and the post-SCF fon_relax of sector s move.
/// relax_pools[s] is the union of the SI cassettes of run sector s (empty when
/// the sector has none).
///
/// nac_orders[e] lists the coupling pairs of SI cassette e; nac_pairs are
/// stored cassette-ascending, then by (min, max) root. Pair roots must be
/// physical (sentinel and out-of-range roots raise) and distinct; unordered
/// duplicates within a cassette collapse to the first listing. Pair roots
/// missing from targets are synthesized without the degen_tol warning: the
/// pair primitives (numerator, gap) stay well-defined at a degeneracy, unlike
/// an individual state gradient.
GradDeck make_grad_deck(const Catalog& catalog,
                        const Cassette& sa_cassette,
                        const std::vector<Cassette>& si_cassettes,
                        const std::vector<Cassette>& relax_pools,
                        const std::vector<SIResult>& si_results,
                        const std::vector<std::vector<int>>& orders,
                        const std::vector<std::vector<int>>& prop_orders,
                        double degen_tol,
                        const std::vector<NacOrder>& nac_orders = {});

}  // namespace grad
}  // namespace studio
}  // namespace reks
}  // namespace psi
