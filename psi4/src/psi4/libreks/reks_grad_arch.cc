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

#include "reks_grad_arch.h"
#include "reks_studio_eval.h"
#include "reks_cassette.h"
#include "reks_fon_relax.h"
#include "reks_gradient_engine.h"
#include "reks_si_types.h"
#include "reks_math.h"
#include "reks_report.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/psi4-dec.h"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace psi {
namespace reks {
namespace studio {
namespace grad {

bool grad_catalog_available(int N, int M, int spin, const UnitSpec& units, bool dress) {
    // True when the variant's catalog is installed and binds the spin manifold.
    // A missing variant gives false; a corrupt blob or an absent manifold throws
    // from make_catalog (the units pick the blob file, the manifold a sector in it).
    if (!variant_supported(N, M, units)) return false;
    make_catalog(N, M, spin, units, dress);
    return true;
}

void sa_weight_derivs_add(const Cassette& sa_cassette, int s, int gen, int g, int comp,
                          const std::vector<FONSnapshot>& fon_state, double scale,
                          std::vector<double>& out, std::vector<double>& dC,
                          std::vector<double>& d2C) {
    for (int i : sa_cassette.sector_config_positions(s)) {
        const int K = sa_cassette.K_indices[i];
        sa_cassette.compute_weight_derivs(gen, K, g, comp, fon_state[s], dC, d2C);
        const double w = scale * sa_cassette.K_weights[i];
        for (int L : sa_cassette.config_microstate_writes(K)) out[L] += w * dC[L];
    }
}

void eval_pair_dH_dn_all(const coupling::PairValues& win,
                         const coupling::CouplingPools& cp,
                         const SelectorPacks& packs,
                         const double* E_L,
                         const double* x3,
                         const ActiveEriTiles& active_eri,
                         const double* fon_cache,
                         const FonDerivCache& fon_deriv,
                         FonDerivAcc& acc) {
    const int n_e = static_cast<int>(win.msenergy_ref.size() / 2);  // msenergy_ref holds (L, value id) pairs
    for (int t = 0; t < n_e; ++t) {
        const int64_t L = win.msenergy_ref[2 * t];
        const ValTerm e = cp.val(cp.msenergy_value, win.msenergy_ref[2 * t + 1]);
        grad_fon_product_deriv_all(cp.factor_ref, e.fon_off, e.fon_n, fon_cache, fon_deriv,
                                   e.coeff, E_L[L], acc);
    }
    for (int64_t id : win.threeorb_ref) {
        const coupling::ThreeOrbTerm f = coupling::gather_threeorb(cp, packs.threeorb, id);
        grad_fon_product_deriv_all(cp.factor_ref, f.fon_off, f.fon_n, fon_cache, fon_deriv,
                                   f.coeff, x3[f.index], acc);
    }
    for (int64_t id : win.fourorb_ref) {
        const coupling::FourOrbTerm g = coupling::gather_fourorb(cp, packs.fourorb, id);
        grad_fon_product_deriv_all(cp.factor_ref, g.fon_off, g.fon_n, fon_cache, fon_deriv,
                                   g.coeff, active_eri.at(g.p, g.q, g.r, g.s), acc);
    }
}

void eval_pair_dS_dn_all(I64Span overlap_ref,
                         const coupling::CouplingPools& cp,
                         const double* fon_cache,
                         const FonDerivCache& fon_deriv,
                         FonDerivAcc& acc) {
    for (int64_t id : overlap_ref) {
        const ValTerm s = cp.val(cp.overlap_value, id);
        grad_fon_product_deriv_all(cp.factor_ref, s.fon_off, s.fon_n, fon_cache, fon_deriv,
                                   s.coeff, 1.0, acc);
    }
}

namespace {

// fn(e, v, sum_L dC_L(K)/dx_v E[e][L]) for the variables v of the geminals K reads (config_dep), e in [0, n_E).
template <class Fn>
void for_each_diag_dH(const Cassette& cassette, int K, const FONSnapshot& fons, const double* const* E, int n_E,
                      const FonVarIndex& index, std::vector<double>& dC, std::vector<double>& d2C, Fn&& fn) {
    const ConfigDepView dep = cassette.config_dep(K);
    const IntSpan Ls = cassette.config_microstate_writes(K);
    for (int gen = 0; gen < kMaxGen; ++gen) {
        for (int g_sym : dep.geminal_reads[gen]) {
            const int g = fon_cell_of(fons, K, gen, g_sym);
            for (int comp = 0; comp < index.width[gen][g] - 1; ++comp) {
                const int v = index.at(gen, g, comp);
                if (v < 0) continue;
                cassette.compute_weight_derivs(gen, K, g, comp, fons, dC, d2C);
                for (int e = 0; e < n_E; ++e) {
                    double dE = 0.0;
                    for (int L : Ls) dE += dC[L] * E[e][L];
                    fn(e, v, dE);
                }
            }
        }
    }
}

}  // namespace

void diag_dH_all(const Cassette& cassette, int K,
                 const FONSnapshot& fons,
                 const std::vector<double>& E_L,
                 const FonVarIndex& index,
                 std::vector<double>& dC, std::vector<double>& d2C,
                 double* out) {
    const double* E = E_L.data();
    diag_dH_all(cassette, K, fons, &E, 1, index, dC, d2C, out);
}

void diag_dH_all(const Cassette& cassette, int K,
                 const FONSnapshot& fons,
                 const double* const* E, int n_E,
                 const FonVarIndex& index,
                 std::vector<double>& dC, std::vector<double>& d2C,
                 double* out) {
    const int n_var = index.n_var();
    std::fill(out, out + static_cast<size_t>(n_E) * n_var, 0.0);
    for_each_diag_dH(cassette, K, fons, E, n_E, index, dC, d2C,
                     [&](int e, int v, double dE) { out[static_cast<size_t>(e) * n_var + v] = dE; });
}

FonRows diag_dH_rows(const Cassette& cassette, const FONSnapshot& fons, const std::vector<double>& E_L,
                     const FonVarIndex& index) {
    FonRows out;
    const double* E = E_L.data();
    std::vector<double> dC, d2C;
    for (int K : cassette.K_indices) {
        for_each_diag_dH(cassette, K, fons, &E, 1, index, dC, d2C, [&](int, int v, double dE) { out.push(v, dE); });
        out.end_row();
    }
    return out;
}

ReaderCaches make_reader_caches(const Cassette& cassette, const coupling::CouplingPools& cp, int n_factor,
                                const FONSnapshot& fons, const FonVarIndex* index) {
    ReaderCaches rc;
    rc.families = fons.families.get();
    const double delta = cassette.fon_delta();
    build_fon_cache(cp.factor, n_factor, cp.fon_value, cp.fon_value_ref, fons, delta, rc.fac0);
    if (index)
        build_fon_deriv_cache(cp.factor, n_factor, cp.fon_value, cp.fon_value_ref, *index, fons, delta, rc.dfac0);
    if (!rc.families) return rc;
    // One cache per non-primary family present in the cassette, built from the FONs of its root.
    rc.slot.assign(rc.families->families.size(), -1);
    std::vector<int>& roots = rc.root;
    for (int K : cassette.K_indices) {
        const int f = rc.families->family(K);
        if (rc.families->families[f].primary || rc.slot[f] >= 0) continue;
        rc.slot[f] = static_cast<int>(roots.size());
        roots.push_back(rc.families->families[f].root);
    }
    const int ne = static_cast<int>(roots.size());
    rc.fac.resize(static_cast<size_t>(ne));
    rc.dfac.resize(index ? static_cast<size_t>(ne) : 0);
#pragma omp parallel for schedule(dynamic, 1)
    for (int e = 0; e < ne; ++e) {
        const FamilyFons v = family_fons(fons, roots[e]);
        build_fon_cache(cp.factor, n_factor, cp.fon_value, cp.fon_value_ref, v, delta, rc.fac[e]);
        if (index)
            build_fon_deriv_cache(cp.factor, n_factor, cp.fon_value, cp.fon_value_ref, *index, v, delta, rc.dfac[e]);
    }
    return rc;
}

FonRows diag_dS_rows(const Cassette& cassette, const coupling::CouplingPools& cp, const ReaderCaches& rc, int n_var) {
    FonRows out;
    FonDerivAcc acc(n_var);
    for (int K : cassette.K_indices) {
        eval_pair_dS_dn_all(cassette.config_overlap_rows(K), cp, rc.fac_of(K), rc.dfac_of(K), acc);
        for (int v : acc.touched) out.push(v, acc.out[v]);
        out.end_row();
        acc.clear();
    }
    return out;
}

std::array<int, 2> followed_state(const std::vector<std::vector<int>>& orders,
                                  const std::vector<NacOrder>& nac_orders,
                                  const std::vector<int>& order,
                                  const std::array<int, 2>& polarizer) {
    if (polarizer[0] >= 0) return polarizer;
    for (int e : order)
        if (e < static_cast<int>(orders.size()) && !orders[e].empty())
            return {e, orders[e][0] == -1 ? 0 : orders[e][0]};
    for (int e : order) {
        if (e >= static_cast<int>(nac_orders.size()) || nac_orders[e].pairs.empty()) continue;
        int m = nac_orders[e].pairs[0][0];
        for (const std::array<int, 2>& p : nac_orders[e].pairs) m = std::min({m, p[0], p[1]});
        return {e, m};
    }
    return {-1, -1};
}

// Root m's eigenvector: row m of the cassette's coeffs (n_vec rows, stride n_states).
static std::vector<double> coeff_row(const SIResult& res, int m) {
    if (m >= res.n_vec)
        throw PSIEXCEPTION("REKS grad: root " + std::to_string(m) + " has no eigenvector "
                                 "row (" + std::to_string(res.n_vec) + " kept).");
    const auto first = res.coeffs.begin() + static_cast<std::ptrdiff_t>(m) * res.n_states;
    return std::vector<double>(first, first + res.n_states);
}

std::array<std::vector<SaVar>, kMaxGen> sa_fon_vars(const Cassette& sa_cassette) {
    std::array<std::vector<SaVar>, kMaxGen> vars;
    for (int s = 0; s < sa_cassette.n_sectors(); ++s)
        for (int gen = 0; gen < kMaxGen; ++gen)
            for (const FonDof& d : reks::sector_fon_dofs(s, gen, sa_cassette))
                vars[gen].push_back(SaVar{s, d.g, d.comp});
    return vars;
}

// Deck assembly, in order: targets, NAC pairs, followed target, v-range.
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
                        const std::array<int, 2>& polarizer) {
    if (si_cassettes.size() != si_results.size()) {
        throw PSIEXCEPTION(
            "REKS grad::make_grad_deck: " + std::to_string(si_cassettes.size()) +
            " SI cassette(s) but " + std::to_string(si_results.size()) + " SIResult(s).");
    }
    for (size_t n : {orders.size(), prop_orders.size(), nac_orders.size()}) {
        if (n > si_cassettes.size()) {
            throw PSIEXCEPTION(
                "REKS grad::make_grad_deck: " + std::to_string(n) +
                " order list(s) but only " + std::to_string(si_cassettes.size()) +
                " SI cassette(s).");
        }
    }

    // Listed NAC pairs: two distinct physical roots of their cassette.
    for (size_t ce = 0; ce < nac_orders.size(); ++ce) {
        const SIResult& res = si_results[ce];
        for (const std::array<int, 2>& p : nac_orders[ce].pairs) {
            const std::string tag = "REKS grad::make_grad_deck: NAC pair (" +
                std::to_string(p[0]) + ", " + std::to_string(p[1]) + ")";
            if (p[0] == p[1]) {
                throw PSIEXCEPTION(
                    tag + ": identical roots; a nonadiabatic coupling connects "
                    "two distinct roots.");
            }
            for (int m : p) {
                if (m < 0 || m >= res.n_states) {
                    throw PSIEXCEPTION(
                        tag + ": root " + std::to_string(m) + " is not a root "
                        "of SI cassette " + std::to_string(ce) + " (" +
                        std::to_string(res.n_states) + " roots).");
                }
                if (m >= res.n_physical) {
                    throw PSIEXCEPTION(
                        tag + ": root " + std::to_string(m) + " of SI cassette " +
                        std::to_string(ce) + " is a null-space sentinel root "
                        "(physical range [0, " + std::to_string(res.n_physical) +
                        ")); sentinel roots carry no physical coupling.");
                }
            }
        }
    }

    GradDeck deck;
    deck.catalog = &catalog;

    // Roots of list e, sorted and unique; {-1} expands to all_roots of the result.
    auto roots_of = [&](const std::vector<std::vector<int>>& lists, size_t e) {
        std::vector<int> roots;
        if (e >= lists.size() || lists[e].empty()) return roots;
        roots = lists[e];
        if (roots.size() == 1 && roots[0] == -1) {
            const int n_all = all_roots(si_results[e].iterative, si_results[e].n_physical);
            roots.resize(n_all);
            for (int m = 0; m < n_all; ++m) roots[m] = m;
        }
        std::sort(roots.begin(), roots.end());
        roots.erase(std::unique(roots.begin(), roots.end()), roots.end());
        return roots;
    };

    // Targets = union of gradient and property roots, ordered by (cassette, root).
    for (size_t e = 0; e < si_cassettes.size(); ++e) {
        const SIResult& res = si_results[e];
        const std::vector<int> grad_roots = roots_of(orders, e);
        const std::vector<int> prop_roots = roots_of(prop_orders, e);
        std::vector<int> roots;
        std::set_union(grad_roots.begin(), grad_roots.end(), prop_roots.begin(),
                       prop_roots.end(), std::back_inserter(roots));
        if (roots.empty()) continue;
        const int spin2 =
            catalog.sector_entry(catalog.sector_of_config(si_cassettes[e].K_indices.front())).spin2;
        for (int m : roots) {
            if (m < 0 || m >= res.n_physical) {
                throw PSIEXCEPTION(
                    "REKS grad::make_grad_deck: ordered root " + std::to_string(m) +
                    " of SI cassette " + std::to_string(e) + " is outside the physical "
                    "range [0, " + std::to_string(res.n_physical) + ").");
            }
            GradTarget tg{static_cast<int>(e), m, coeff_row(res, m), res.energies[m]};
            tg.gradient = std::binary_search(grad_roots.begin(), grad_roots.end(), m);
            tg.properties = std::binary_search(prop_roots.begin(), prop_roots.end(), m);
            // A quasi-degenerate root's eigenvector is any rotation inside the
            // degenerate subspace, so its gradient and relaxed properties follow
            // that arbitrary choice: warned, computed on the eigenvector as solved.
            for (int k = 0; k < res.n_physical; ++k) {
                if (k == m) continue;
                const double gap = std::abs(res.energies[m] - res.energies[k]);
                if (gap < degen_tol)
                    outfile->Printf(
                        "\n  Warning: %s (cassette %zu) is quasi-degenerate with %s "
                        "(|dE| = %.3e Eh < REKS_GRAD_DEGEN_TOL = %.1e Eh); its gradient and relaxed "
                        "properties depend on the eigenvector chosen inside the degenerate "
                        "subspace.\n",
                        report::state_label(spin2, m, static_cast<int>(e)).c_str(), e,
                        report::state_label(spin2, k, static_cast<int>(e)).c_str(), gap, degen_tol);
            }
            deck.targets.push_back(std::move(tg));
        }
    }
    bool any_nac = false;
    for (const NacOrder& o : nac_orders) any_nac = any_nac || !o.empty();
    if (deck.targets.empty() && !any_nac) {
        throw PSIEXCEPTION(
            "REKS grad::make_grad_deck: no ordered targets (every order list empty).");
    }

    for (size_t ce = 0; ce < nac_orders.size(); ++ce) {
        const NacOrder& order = nac_orders[ce];
        if (order.empty()) continue;
        const int e_nac = static_cast<int>(ce);
        const SIResult& res = si_results[ce];

        std::vector<std::array<int, 2>> pair_list = order.pairs;
        if (order.all) {
            // ALL: every (I < J) pair over the gradient-ordered roots of this cassette.
            std::vector<int> ordered_roots;
            for (const GradTarget& t : deck.targets)
                if (t.cassette == e_nac && t.gradient) ordered_roots.push_back(t.root);
            if (ordered_roots.size() < 2) {
                throw PSIEXCEPTION(
                    "REKS grad::make_grad_deck: SI_REKS_NAC ALL needs at least "
                    "two ordered roots in SI cassette " + std::to_string(e_nac) +
                    "; order the roots to couple via SI_REKS_GRAD.");
            }
            for (size_t i = 0; i < ordered_roots.size(); ++i)
                for (size_t j = i + 1; j < ordered_roots.size(); ++j)
                    pair_list.push_back({ordered_roots[i], ordered_roots[j]});
        }

        // Drop unordered duplicates (first listing keeps its direction), store
        // sorted by (min, max) root.
        std::vector<std::array<int, 2>> accepted;
        for (const std::array<int, 2>& p : pair_list) {
            bool dup = false;
            for (const std::array<int, 2>& q : accepted)
                dup = dup || (q[0] == p[0] && q[1] == p[1]) ||
                      (q[0] == p[1] && q[1] == p[0]);
            if (!dup) accepted.push_back(p);
        }
        std::sort(accepted.begin(), accepted.end(),
                  [](const std::array<int, 2>& a, const std::array<int, 2>& b) {
                      const int alo = std::min(a[0], a[1]);
                      const int blo = std::min(b[0], b[1]);
                      if (alo != blo) return alo < blo;
                      return std::max(a[0], a[1]) < std::max(b[0], b[1]);
                  });

        // Pair roots missing from targets are synthesized, without the
        // degen_tol warning: the pair numerator and gap stay well-defined at a
        // degeneracy, unlike an explicitly ordered individual state gradient.
        for (const std::array<int, 2>& p : accepted) {
            for (int m : p) {
                bool present = false;
                for (GradTarget& t : deck.targets) {
                    if (t.cassette == e_nac && t.root == m) {
                        t.nac = true;
                        present = true;
                    }
                }
                if (!present) {
                    GradTarget tg{e_nac, m, coeff_row(res, m), res.energies[m]};
                    tg.nac = true;
                    deck.targets.push_back(std::move(tg));
                }
            }
            deck.nac_pairs.push_back(PairRequest{
                e_nac, p[0], p[1], coeff_row(res, p[0]), coeff_row(res, p[1]),
                res.energies[p[0]], res.energies[p[1]]});
        }
    }
    std::sort(deck.targets.begin(), deck.targets.end(),
              [](const GradTarget& a, const GradTarget& b) {
                  if (a.cassette != b.cassette) return a.cassette < b.cassette;
                  return a.root < b.root;
              });

    const std::array<int, 2> follow = followed_state(orders, nac_orders, order, polarizer);
    deck.followed = -1;
    for (size_t t = 0; t < deck.targets.size(); ++t)
        if (deck.targets[t].cassette == follow[0] && deck.targets[t].root == follow[1])
            deck.followed = static_cast<int>(t);
    if (deck.followed < 0 && deck.has_gradient()) {
        throw PSIEXCEPTION(
            "REKS grad::make_grad_deck: could not resolve the followed target.");
    }

    // v-range, per run sector s (own FON snapshot fon_state[s]).
    // SA variables: sa_fon_vars.
    // Relax variables: relax_groups over the sector's SI pool (all its SI
    // cassettes) with the sector's SA geminals frozen.
    // The dependent occupation n_{width-1} = 2 - sum of the free comps of a
    // geminal carries no variable. A variable is a FON cell (gen, c) of the sector's families.
    deck.sa_vars = sa_fon_vars(sa_cassette);
    for (int s = 0; s < static_cast<int>(relax_pools.size()); ++s) {
        const Cassette& pool = relax_pools[s];
        if (pool.K_indices.empty()) continue;
        const FonFamilies& fam = sa_cassette.fon_families(s);
        const auto groups = fon_relax::relax_groups(pool, fam, fon_relax::sector_frozen(sa_cassette, s));
        for (int gen = 0; gen < pool.n_generations(); ++gen) {
            std::vector<RelaxVar> vars;
            for (const auto& kv : groups[gen])
                for (int g : kv.second)
                    for (int comp = 0; comp < fam.width(gen, g) - 1; ++comp)
                        vars.push_back(RelaxVar{s, g, comp, kv.first});
            std::sort(vars.begin(), vars.end(), [](const RelaxVar& a, const RelaxVar& b) {
                return a.g != b.g ? a.g < b.g : a.comp < b.comp;
            });
            deck.relax_vars[gen].insert(deck.relax_vars[gen].end(), vars.begin(), vars.end());
        }
    }

    return deck;
}

}  // namespace grad
}  // namespace studio
}  // namespace reks
}  // namespace psi
