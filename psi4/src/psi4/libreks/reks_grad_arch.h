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

#ifndef REKS_GRAD_ARCH_H
#define REKS_GRAD_ARCH_H

#include "reks_arch.h"
#include "reks_studio_eval.h"
#include "reks_si_types.h"
#include "psi4/libmints/typedefs.h"

#include <array>
#include <cmath>
#include <cstdint>
#include <memory>
#include <vector>

namespace psi {
namespace reks {

class ActiveEriTiles;

namespace cpreks {
struct RdFactors;
}

namespace studio {

struct Cassette;

namespace grad {

/// True iff a gradient catalog is available for variant (N, M, spin[, units]) --
/// the same tuple make_catalog takes. units carries the unit kinds and widths, which
/// name the blob file, so a unit variant is probed as itself and not as the
/// all-2-orbital catalog. The probe loads the shelf of the run's dress flag (the same cached shelf).
bool grad_catalog_available(int N, int M, int spin, const UnitSpec& units = {}, bool dress = false);


/// FON DOF (gen, c, comp) of FON cell c -> flat response-variable index v, -1 for a DOF
/// that is no variable (a frozen pinned DOF, a cell without variables); the reverse map
/// var[v] carries the DOF (Dof::g = the cell) and its width, which is what the derivative
/// primitive takes. Cells: the FonFamilies cells of a sector, or the geminal slots of a
/// snapshot without families.
struct FonVarIndex {
    struct Dof { int gen, g, comp, width; };
    std::vector<Dof> var;
    std::array<std::vector<int>, kMaxGen> width;   ///< [gen][c] -> orbital count of cell c
    std::array<std::vector<int>, kMaxGen> slot;    ///< [gen][c * kMaxGemOrb + comp] -> v or -1

    FonVarIndex(const std::vector<int>& geminal_widths, const FONSnapshot& fons) {
        for (int gen = 0; gen < kMaxGen; ++gen) {
            width[gen] = fon_cell_widths(fons, geminal_widths, gen);
            slot[gen].assign(width[gen].size() * kMaxGemOrb, -1);
        }
    }

    int n_var() const { return static_cast<int>(var.size()); }
    int at(int gen, int c, int comp) const { return slot[gen][static_cast<size_t>(c) * kMaxGemOrb + comp]; }
    /// Appends the DOF as the next variable; returns its index.
    int add(int gen, int c, int comp) {
        const int v = n_var();
        var.push_back(Dof{gen, c, comp, width[gen][c]});
        slot[gen][static_cast<size_t>(c) * kMaxGemOrb + comp] = v;
        return v;
    }
    /// Appends a variable that no occupation read of this index resolves to (a DOF
    /// of another run sector's FON snapshot, width 0 here); returns its index.
    int add_unslotted(int gen, int c, int comp) {
        const int v = n_var();
        var.push_back(Dof{gen, c, comp, 0});
        return v;
    }
    /// fn(v) for every variable the occupation read s at cell c depends on: n_j with j free is
    /// the DOF comp = j; the dependent n_{width-1} = 2 - sum of the free comps reads
    /// every DOF of its cell (the convention fon_value_dof_deriv encodes).
    template <typename Fn>
    void for_each_var(const FonValue& s, int c, Fn&& fn) const {
        const int w = width[s.generation][c];
        if (s.orbital < w - 1) {
            const int v = at(s.generation, c, s.orbital);
            if (v >= 0) fn(v);
            return;
        }
        for (int k = 0; k < w - 1; ++k) {
            const int v = at(s.generation, c, k);
            if (v >= 0) fn(v);
        }
    }
};

/// Sparse accumulator of a FON derivative over the response variables: out[v]
/// is the running sum for the variables in `touched` and exactly zero elsewhere.
/// The term-level scratch (tot, term_vars, win_id, win_fac) belongs to
/// grad_fon_product_deriv_terms; win_fac holds the factor values of its last window.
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

/// Sparse rows of FON derivatives over the response variables: row i holds
/// d/dx_v = val[e] for v = var[e], e in [off[i], off[i + 1]); a variable without an entry has derivative zero.
struct FonRows {
    std::vector<size_t> off{0};
    std::vector<int>    var;
    std::vector<double> val;

    void push(int v, double x) {
        var.push_back(v);
        val.push_back(x);
    }
    /// Closes the row of the entries pushed since the last call.
    void end_row() { off.push_back(var.size()); }
    /// y[v] += a * (row i)[v].
    void add_to(size_t i, double a, double* y) const {
        for (size_t e = off[i]; e < off[i + 1]; ++e) y[var[e]] += a * val[e];
    }
    /// Entry v of row i.
    double at(size_t i, int v) const {
        for (size_t e = off[i]; e < off[i + 1]; ++e)
            if (var[e] == v) return val[e];
        return 0.0;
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
                                  const FonsT& fons, double delta,
                                  FonDerivCache& out) {
    const int nf = n_factor < 0 ? 0 : n_factor;
    DerivCtx ctx{delta, {}};
    for (int gen = 0; gen < kMaxGen; ++gen) ctx.width[gen] = index.width[gen].data();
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
            auto read = [&](const FonValue& s) {
                index.for_each_var(s, fon_cell_id(fons, s.generation, s.geminal), collect);
            };
            if (f.kind == kFactorLinear) {
                read(fv[value_ref[f.value_ref]]);
            } else {
                for (int j = 0; j < f.window_n; ++j) read(fv[value_ref[f.window_off + j]]);
            }
            for (int v : vars) {
                const FonVarIndex::Dof& x = index.var[v];
                const double dv = fon_factor_jet(f, fv, value_ref, fons, x.gen, x.g, x.comp, ctx).d1;
                if (dv == 0.0) continue;
                out.var.push_back(v);
                out.d.push_back(dv);
            }
        }
        out.row_ptr[static_cast<size_t>(a) + 1] = static_cast<int>(out.var.size());
    }
}

// Product rule of the n-factor window factor_ref[off..off+n-1] over every variable
// it reads: emit(v, d(prod)/dx_v). Factor i contributes d f_i/dx_v * prod_{k != i} f_k
// for the variables of its FonDerivCache row; per variable the factor contributions
// are summed in window order. fac is the build_fon_cache values of the same pool; acc
// supplies the term scratch (acc.out untouched); on return acc.win_fac[0 .. n) holds
// f_k = fac[factor_ref[off + k]].
template <class Emit>
inline void grad_fon_product_deriv_terms(const ForPool& factor_ref, int64_t off, int n, const double* fac,
                                         const FonDerivCache& dfac, FonDerivAcc& acc, Emit&& emit) {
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
        emit(v, acc.tot[v]);
        acc.tot[v] = 0.0;
    }
    acc.term_vars.clear();
}

// acc.out[v] += coeff * d(prod)/dx_v * payload over the window (grad_fon_product_deriv_terms).
inline void grad_fon_product_deriv_all(const ForPool& factor_ref, int64_t off, int n,
                                       const double* fac, const FonDerivCache& dfac,
                                       double coeff, double payload, FonDerivAcc& acc) {
    grad_fon_product_deriv_terms(factor_ref, off, n, fac, dfac, acc,
                                 [&](int v, double d) { acc.add(v, coeff * d * payload); });
}

/// out[L] += scale * dC^SA_L/dx of the FON DOF (gen, g, comp) of run sector s:
///   dC^SA_L/dx = sum_{K in sector s} w_K dC^K_L/dx  at fon_state[s].
/// A config of another sector reads another snapshot, so its derivative is zero.
/// dC, d2C: catalog-microstate scratch.
void sa_weight_derivs_add(const Cassette& sa_cassette, int s, int gen, int g, int comp,
                          const std::vector<FONSnapshot>& fon_state, double scale,
                          std::vector<double>& out, std::vector<double>& dC,
                          std::vector<double>& d2C);

/// A decoded value row: coefficient and FON window.
using coupling::ValTerm;

/// d(H_{K_i,K_j})/dx_v for every response variable v, accumulated into acc (zero
/// on entry, the touched variables listed on exit): sum over channels (msenergy,
/// threeorb, fourorb) of the FON product-rule derivative times the FON-independent
/// channel value. `win` holds the pair's value channels, read through the coupling
/// tables `cp` and selector rows `packs`. The three-orbital channel reads x3[index], the
/// value of its index row (threeorb_values); E_L is indexed by the microstate ids of the
/// pools' file.
/// fon_cache / fon_deriv are the pool's factor values (build_fon_cache) and
/// derivatives (build_fon_deriv_cache) at the snapshot.
void eval_pair_dH_dn_all(const coupling::PairValues& win,
                         const coupling::CouplingPools& cp,
                         const SelectorPacks& packs,
                         const double* E_L,
                         const double* x3,
                         const ActiveEriTiles& active_eri,
                         const double* fon_cache,
                         const FonDerivCache& fon_deriv,
                         FonDerivAcc& acc);

/// d(S_{K_i,K_j})/dx_v for every response variable v, accumulated into acc: the
/// pair's overlap channel, pure-FON product rule.
void eval_pair_dS_dn_all(I64Span overlap_ref,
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

/// diag_dH_all for n_E microstate value vectors at once (one weight derivative per DOF):
/// out[e * n_var + v] = sum_L dC_L(K)/dx_v E[e][L], e in [0, n_E).
void diag_dH_all(const Cassette& cassette, int K,
                 const FONSnapshot& fons,
                 const double* const* E, int n_E,
                 const FonVarIndex& index,
                 std::vector<double>& dC, std::vector<double>& d2C,
                 double* out);

/// diag_dH_all of every config of the cassette, row i = K_indices[i].
FonRows diag_dH_rows(const Cassette& cassette, const FONSnapshot& fons, const std::vector<double>& E_L,
                     const FonVarIndex& index);

/// Factor values (build_fon_cache) and derivatives (build_fon_deriv_cache over an index) of the pool cp
/// for the FON readers of a cassette's configs: the symbol snapshot for every primary family, the
/// FamilyFons view for each non-primary one.
struct ReaderCaches {
    const FonFamilies*               families = nullptr;
    std::vector<int>                 slot;     ///< [family] -> entry of fac / dfac, -1: the symbol caches
    std::vector<int>                 root;     ///< [entry] -> root of its family
    std::vector<double>              fac0;
    FonDerivCache                    dfac0;
    std::vector<std::vector<double>> fac;
    std::vector<FonDerivCache>       dfac;

    int entry(int K) const { return families ? slot[families->family(K)] : -1; }
    /// Caches of entry e, e < 0: the symbol caches.
    const double* fac_at(int e) const { return e < 0 ? fac0.data() : fac[e].data(); }
    const FonDerivCache& dfac_at(int e) const { return e < 0 ? dfac0 : dfac[e]; }
    const double* fac_of(int K) const { return fac_at(entry(K)); }
    const FonDerivCache& dfac_of(int K) const { return dfac_at(entry(K)); }
};

/// ReaderCaches of the configs of cassette at fons; the derivative caches only when index is set.
ReaderCaches make_reader_caches(const Cassette& cassette, const coupling::CouplingPools& cp, int n_factor,
                                const FONSnapshot& fons, const FonVarIndex* index);

/// dS_KK/dx_v of every config of the cassette, row i = K_indices[i], from the config's diagonal overlap
/// rows at its reader's caches; the variables are those of the index rc was built over.
FonRows diag_dS_rows(const Cassette& cassette, const coupling::CouplingPools& cp, const ReaderCaches& rc, int n_var);

/// One response-work unit: a physical root of one SI cassette, or (when
/// c_bra is set) the directed transition column (I -> J) of a coupling pair.
/// c is the root's SIResult coeffs row (length = cassette's n_states).
///
/// State target (c_bra empty): the response RHS differentiates c^T (H - E_m S) c;
/// at rank-deficient S (P = S S^+) it adds 2 r^T T(dS) c, r = (I - P) H c.
/// Transition column (c_bra set): c_bra = a_I, c = a_J, E_m = E_J, root = J; the RHS
/// differentiates a_I^T S da_J (E_J - E_I) = a_I^T (nabla H - E_J nabla S) a_J
/// + r_J^T T(nabla S) a_I + r_I^T T(nabla S) a_J (the coupling numerator N_IJ);
/// the last two terms are present only at rank-deficient S (kernel T, cpreks::RdFactors).
/// rd, if set, holds the rank-deficient factors of the target explicitly and
/// replaces the (c_bra, c) form of that term; c and c_bra may then be empty.
///
/// Composite target (n_slot > 0; Spectral H_eff source, heff::adjoint): the weights on
/// dH and dS are factor matrices over the n_slot slots s, rows u_s = slot_u, h_s = slot_h,
/// v_s = slot_s (n x n_slot, configuration-major),
///   Gamma_H = sum_s u_s h_s^T,  W_S = -E_m Gamma_H + sum_s u_s v_s^T + F_RD (rd),
/// a factor F weighing a pair (K < L) by F_KL + F_LK and a diagonal by F_KK; c and
/// c_bra stay the exported rows (coupling-pair sources, checks) and no implicit slot is formed.
///
/// Origin of a state target: gradient (SI_REKS_GRAD), properties
/// (SI_REKS_PROPERTY_FOR), nac (root of a coupling pair). Only gradient and
/// nac targets enter the nuclear sweep.
struct GradTarget {
    int cassette;
    int root;
    std::vector<double> c;
    double E_m;
    std::vector<double> c_bra;
    bool gradient = false;
    bool properties = false;
    bool nac = false;
    std::shared_ptr<const cpreks::RdFactors> rd;
    int n_slot = 0;
    std::shared_ptr<const std::vector<double>> slot_u;
    std::vector<double> slot_h;
    std::vector<double> slot_s;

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

/// The free FON DOFs the SCF moves, per generation; sector-ascending, then (g, comp).
std::array<std::vector<SaVar>, kMaxGen> sa_fon_vars(const Cassette& sa_cassette);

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
/// with listed pairs; "first" walks the cassettes in `order` (the typed order).
/// A polarizer (cassette, root) with cassette >= 0 (SI_REKS_ENV_STATE) is followed
/// instead of the lists.
std::array<int, 2> followed_state(const std::vector<std::vector<int>>& orders,
                                  const std::vector<NacOrder>& nac_orders,
                                  const std::vector<int>& order,
                                  const std::array<int, 2>& polarizer);

/// Build the response deck. orders[e] lists the gradient roots of cassette e,
/// prop_orders[e] the property roots ({-1} = all physical roots in either);
/// a root in both is one target with both flags. The followed target is
/// followed_state(orders, nac_orders, order, polarizer); a deck without gradient or NAC targets
/// has followed = -1. Targets are stored sorted by (cassette, root).
/// Validates every root against its cassette's n_physical, warns on
/// quasi-degenerate roots (|E_m - E_k| < degen_tol against any other physical
/// root), and derives the v-range per run sector s: SA variables over
/// sa_cassette.geminals_active(s, gen), relax variables via
/// fon_relax::relax_groups over relax_pools[s] with that sector's SA geminals
/// frozen. relax_pools[s] is the union of the SI cassettes of run sector s (empty when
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
                        const std::vector<NacOrder>& nac_orders,
                        const std::vector<int>& order,
                        const std::array<int, 2>& polarizer);

}  // namespace grad
}  // namespace studio
}  // namespace reks
}  // namespace psi

#endif  // REKS_GRAD_ARCH_H
