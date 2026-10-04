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
#include "reks_si_types.h"
#include "reks_math.h"
#include "reks_report.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/psi4-dec.h"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace psi {
namespace reks {
namespace studio {
namespace grad {

bool grad_catalog_available(int N, int M, int spin, const std::vector<int>& units) {
    // Available = the catalog carries CP-REKS Lagrangian pools; an energy-only
    // catalog has none. The variant_supported guard keeps a missing variant at
    // false; an existing-but-corrupt blob throws from make_catalog. The widths
    // pick the blob file; the spin manifold is a sector inside it, so only
    // make_catalog selects on the latter.
    if (!variant_supported(N, M, units)) return false;
    const Catalog cat = make_catalog(N, M, spin, units);
    return cat.data->n_lagrangian_pairs > 0 && cat.data->n_oneorb_row > 0;
}

std::vector<double> lagrangian_dW(const Cassette& sa_cassette,
                                  int gen, int g, int comp,
                                  const FONSnapshot& fons,
                                  const std::vector<SharedMatrix>& F_arows_a_L,
                                  const std::vector<SharedMatrix>& F_arows_b_L,
                                  const std::vector<int>& active_mo_indices) {
    const int n_pairs = sa_cassette.n_lagrangian_pairs();
    std::vector<double> dW(static_cast<size_t>(n_pairs), 0.0);
    // d C^SA_L / dx = sum_K w_K dC^K_L/dx over the FON DOF (gen, g, comp); extra
    // determinants are constant.
    std::vector<double> dC_L(static_cast<size_t>(sa_cassette.n_catalog_microstates()), 0.0);
    std::vector<double> dC(static_cast<size_t>(sa_cassette.n_catalog_microstates()), 0.0);
    std::vector<double> d2C(static_cast<size_t>(sa_cassette.n_catalog_microstates()), 0.0);
    for (size_t k = 0; k < sa_cassette.K_indices.size(); ++k) {
        const int K = sa_cassette.K_indices[k];
        sa_cassette.compute_weight_derivs(gen, K, g, comp, fons, dC, d2C);
        const double w_K = sa_cassette.K_weights[k];
        for (int L : sa_cassette.config_microstate_writes(K))
            dC_L[L] += w_K * dC[L];
    }
    for (int L : sa_cassette.microstates()) {
        if (L >= sa_cassette.n_catalog_microstates()) continue;
        if (dC_L[L] == 0.0) continue;
        const Microstate& micro = sa_cassette.microstate(L);
        double** Fa = F_arows_a_L[L]->pointer(0);
        double** Fb = F_arows_b_L[L]->pointer(0);
        for (int p = 0; p < n_pairs; ++p) {
            const LagrangianPair& pr = sa_cassette.lagrangian_pair(p);
            const int col = active_mo_indices[pr.orb_to];
            dW[p] += dC_L[L] * (micro.alpha[pr.orb_from] * Fa[pr.orb_from][col]
                              + micro.beta[pr.orb_from]  * Fb[pr.orb_from][col]);
        }
    }
    return dW;
}

void eval_pair_dH_dn_all(const coupling::PairValues& win,
                         const int* factor_ref,
                         const Coeff* coeff_palette,
                         const coupling::ValueRow* msenergy_value,
                         const coupling::ThreeOrbIndex* threeorb_index,
                         const coupling::ValueRow* threeorb_value,
                         const int* threeorb_selector,
                         const coupling::FourOrbIndex* fourorb_index,
                         const coupling::ValueRow* fourorb_value,
                         const int* fourorb_selector,
                         const coupling::OneOrbRow* oneorb_row,
                         const std::vector<double>& E_L,
                         const std::vector<int>& fock_aa_row,
                         const std::vector<double>& fock_aa,
                         int n_active,
                         const ActiveEriTiles& active_eri,
                         const std::vector<double>& lagrangians,
                         const LagrangianDerivs& dW,
                         const double* fon_cache,
                         const FonDerivCache& fon_deriv,
                         FonDerivAcc& acc) {
    const int n_e = win.msenergy_ref.n / 2;        // (L, value id) per element
    for (int t = 0; t < n_e; ++t) {
        const int L = win.msenergy_ref[2 * t];
        const ValTerm e = load_val(coeff_palette, msenergy_value[win.msenergy_ref[2 * t + 1]].word);
        grad_fon_product_deriv_all(factor_ref, e.fon_off, e.fon_n, fon_cache, fon_deriv,
                                   e.coeff, E_L[L], acc);
    }
    for (int t = 0; t < win.threeorb_ref.n; ++t) {
        const int row = win.threeorb_ref[t];
        const coupling::ThreeOrbIndex& ip = threeorb_index[threeorb_selector[2 * row]];
        const ValTerm f = load_val(coeff_palette, threeorb_value[threeorb_selector[2 * row + 1]].word);
        // Active block of F_MO_a - F_MO_b: row = ip.p, column = ip.q, both in active order.
        const double fval = fock_aa[static_cast<size_t>(fock_aa_row[ip.microstate]) * n_active * n_active
                                    + static_cast<size_t>(ip.p) * n_active + ip.q];
        grad_fon_product_deriv_all(factor_ref, f.fon_off, f.fon_n, fon_cache, fon_deriv,
                                   f.coeff, fval, acc);
    }
    for (int t = 0; t < win.oneorb_ref.n; ++t) {
        const coupling::OneOrbRow& row = oneorb_row[win.oneorb_ref[t]];
        const ValTerm w = load_val(coeff_palette, row.word);
        grad_fon_product_deriv_all(factor_ref, w.fon_off, w.fon_n, fon_cache, fon_deriv,
                                   w.coeff, lagrangians[row.pair], acc);
        double P = 1.0;
        for (int i = 0; i < w.fon_n; ++i) P *= fon_cache[factor_ref[w.fon_off + i]];
        for (size_t k = 0; k < dW.var.size(); ++k)
            acc.add(dW.var[k], w.coeff * P * dW.dW[k][row.pair]);
    }
    for (int t = 0; t < win.fourorb_ref.n; ++t) {
        const int row = win.fourorb_ref[t];
        const coupling::FourOrbIndex& ip = fourorb_index[fourorb_selector[2 * row]];
        const ValTerm g_e = load_val(coeff_palette, fourorb_value[fourorb_selector[2 * row + 1]].word);
        grad_fon_product_deriv_all(factor_ref, g_e.fon_off, g_e.fon_n, fon_cache, fon_deriv,
                                   g_e.coeff, active_eri.at(ip.p, ip.q, ip.r, ip.s), acc);
    }
}

void eval_pair_dS_dn_all(const IntSpan& overlap_ref,
                         const int* factor_ref,
                         const Coeff* coeff_palette,
                         const coupling::ValueRow* overlap_value,
                         const double* fon_cache,
                         const FonDerivCache& fon_deriv,
                         FonDerivAcc& acc) {
    for (int t = 0; t < overlap_ref.n; ++t) {
        const ValTerm s = load_val(coeff_palette, overlap_value[overlap_ref[t]].word);
        grad_fon_product_deriv_all(factor_ref, s.fon_off, s.fon_n, fon_cache, fon_deriv,
                                   s.coeff, 1.0, acc);
    }
}

void diag_dH_all(const Cassette& cassette, int K,
                 const FONSnapshot& fons,
                 const std::vector<double>& E_L,
                 const FonVarIndex& index,
                 std::vector<double>& dC, std::vector<double>& d2C,
                 double* out) {
    std::fill(out, out + index.n_var(), 0.0);
    const ConfigDepView dep = cassette.config_dep(K);
    const IntSpan Ls = cassette.config_microstate_writes(K);
    for (int gen = 0; gen < kMaxGen; ++gen) {
        for (int g : dep.geminal_reads[gen]) {
            for (int comp = 0; comp < index.width[g] - 1; ++comp) {
                const int v = index.at(gen, g, comp);
                if (v < 0) continue;
                cassette.compute_weight_derivs(gen, K, g, comp, fons, dC, d2C);
                double dE = 0.0;
                for (int L : Ls) dE += dC[L] * E_L[L];
                out[v] = dE;
            }
        }
    }
}

int nac_cassette(const std::vector<std::vector<int>>& orders) {
    for (size_t e = 0; e < orders.size(); ++e)
        if (!orders[e].empty()) return static_cast<int>(e);
    return 0;
}

// Root m's eigenvector: row m of the cassette's coeffs (n_vec rows, stride n_states).
static std::vector<double> coeff_row(const SIResult& res, int m) {
    if (m >= res.n_vec)
        throw std::runtime_error("REKS grad: root " + std::to_string(m) + " has no eigenvector "
                                 "row (" + std::to_string(res.n_vec) + " kept).");
    const auto first = res.coeffs.begin() + static_cast<std::ptrdiff_t>(m) * res.n_states;
    return std::vector<double>(first, first + res.n_states);
}

// Deck assembly, in order: targets, NAC pairs, followed target, v-range.
GradDeck make_grad_deck(const Catalog& catalog,
                        const Cassette& sa_cassette,
                        const std::vector<Cassette>& si_cassettes,
                        const std::vector<SIResult>& si_results,
                        const std::vector<std::vector<int>>& orders,
                        const std::vector<std::vector<int>>& prop_orders,
                        double degen_tol,
                        const std::vector<std::array<int, 2>>& nac_orders,
                        bool nac_all) {
    if (si_cassettes.size() != si_results.size()) {
        throw std::runtime_error(
            "REKS grad::make_grad_deck: " + std::to_string(si_cassettes.size()) +
            " SI cassette(s) but " + std::to_string(si_results.size()) + " SIResult(s).");
    }
    for (const auto* lists : {&orders, &prop_orders}) {
        if (lists->size() > si_cassettes.size()) {
            throw std::runtime_error(
                "REKS grad::make_grad_deck: " + std::to_string(lists->size()) +
                " order list(s) but only " + std::to_string(si_cassettes.size()) +
                " SI cassette(s).");
        }
    }

    GradDeck deck;
    deck.catalog = &catalog;

    // Roots of list e, sorted and unique; {-1} expands to all physical roots.
    auto roots_of = [&](const std::vector<std::vector<int>>& lists, size_t e) {
        std::vector<int> roots;
        if (e >= lists.size() || lists[e].empty()) return roots;
        roots = lists[e];
        if (roots.size() == 1 && roots[0] == -1) {
            roots.resize(si_results[e].n_physical);
            for (int m = 0; m < si_results[e].n_physical; ++m) roots[m] = m;
        }
        std::sort(roots.begin(), roots.end());
        roots.erase(std::unique(roots.begin(), roots.end()), roots.end());
        return roots;
    };

    // Targets, cassette-ascending / root-ascending (deterministic, order-invariant
    // in the option's listing order): the union of gradient and property roots.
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
                throw std::runtime_error(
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
    const bool any_nac = nac_all || !nac_orders.empty();
    if (deck.targets.empty() && !any_nac) {
        throw std::runtime_error(
            "REKS grad::make_grad_deck: no ordered targets (every order list empty).");
    }

    // NAC pairs live in cassette e_nac: the first cassette with a nonempty
    // order list, else cassette 0 (pair-only request).
    if (any_nac) {
        if (si_results.empty()) {
            throw std::runtime_error(
                "REKS grad::make_grad_deck: NAC pairs ordered but no SIResult.");
        }
        const int e_nac = nac_cassette(orders);
        const SIResult& res = si_results[e_nac];

        std::vector<std::array<int, 2>> pair_list = nac_orders;
        if (nac_all) {
            // ALL = every (I < J) pair over the explicitly ordered roots of
            // the NAC cassette.
            std::vector<int> ordered_roots;
            for (const GradTarget& t : deck.targets)
                if (t.cassette == e_nac && t.gradient) ordered_roots.push_back(t.root);
            if (ordered_roots.size() < 2) {
                throw std::runtime_error(
                    "REKS grad::make_grad_deck: SI_REKS_NAC ALL needs at least "
                    "two ordered roots in SI cassette " + std::to_string(e_nac) +
                    "; order the roots to couple via SI_REKS_GRAD.");
            }
            for (size_t i = 0; i < ordered_roots.size(); ++i)
                for (size_t j = i + 1; j < ordered_roots.size(); ++j)
                    pair_list.push_back({ordered_roots[i], ordered_roots[j]});
        }

        // Validate roots, drop unordered duplicates (first listing keeps its
        // direction), and store sorted by (min, max) root.
        std::vector<std::array<int, 2>> accepted;
        for (const std::array<int, 2>& p : pair_list) {
            const std::string tag = "REKS grad::make_grad_deck: NAC pair (" +
                std::to_string(p[0]) + ", " + std::to_string(p[1]) + ")";
            if (p[0] == p[1]) {
                throw std::runtime_error(
                    tag + ": identical roots; a nonadiabatic coupling connects "
                    "two distinct roots.");
            }
            for (int m : p) {
                if (m < 0 || m >= res.n_states) {
                    throw std::runtime_error(
                        tag + ": root " + std::to_string(m) + " is not a root "
                        "of SI cassette " + std::to_string(e_nac) + " (" +
                        std::to_string(res.n_states) + " roots).");
                }
                if (m >= res.n_physical) {
                    throw std::runtime_error(
                        tag + ": root " + std::to_string(m) + " of SI cassette " +
                        std::to_string(e_nac) + " is a null-space sentinel root "
                        "(physical range [0, " + std::to_string(res.n_physical) +
                        ")); sentinel roots carry no physical coupling.");
                }
            }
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
        std::sort(deck.targets.begin(), deck.targets.end(),
                  [](const GradTarget& a, const GradTarget& b) {
                      if (a.cassette != b.cassette) return a.cassette < b.cassette;
                      return a.root < b.root;
                  });
    }

    // Followed target: the FIRST-LISTED root of the first nonempty order list
    // ({-1} = all -> the lowest root).
    deck.followed = -1;
    for (size_t e = 0; e < orders.size() && deck.followed < 0; ++e) {
        if (orders[e].empty()) continue;
        const int m_follow = (orders[e][0] == -1) ? 0 : orders[e][0];
        for (size_t t = 0; t < deck.targets.size(); ++t) {
            if (deck.targets[t].cassette == static_cast<int>(e) &&
                deck.targets[t].root == m_follow)
                deck.followed = static_cast<int>(t);
        }
    }
    // Pair-only request: follow the lowest pair-referenced root (targets are
    // sorted, so the first pair root of the NAC cassette is that root).
    if (deck.followed < 0 && !deck.nac_pairs.empty()) {
        for (size_t t = 0; t < deck.targets.size() && deck.followed < 0; ++t)
            if (deck.targets[t].nac)
                deck.followed = static_cast<int>(t);
    }
    if (deck.followed < 0 && deck.has_gradient()) {
        throw std::runtime_error(
            "REKS grad::make_grad_deck: could not resolve the followed target.");
    }

    // v-range. SA variables: the SCF pool's free FON DOFs (dE_SA/dx = 0 holds for
    // exactly these). Relax variables: union over ALL SI cassettes, not only
    // ordered ones -- stationarity is global. Per geminal the dependent occupation
    // n_{width-1} = 2 - sum of the free comps carries no variable of its own.
    for (int gen = 0; gen < sa_cassette.n_generations(); ++gen)
        deck.sa_vars[gen] = sa_cassette.fon_dofs_gen(gen);
    {
        std::vector<int> union_K;
        for (const Cassette& cassette : si_cassettes)
            union_K.insert(union_K.end(),
                           cassette.K_indices.begin(), cassette.K_indices.end());
        std::sort(union_K.begin(), union_K.end());
        union_K.erase(std::unique(union_K.begin(), union_K.end()), union_K.end());
        Cassette union_cassette =
            make_cassette(catalog, std::move(union_K), {}, CassetteRole::SI);
        // Frozen set = the whole SCF pool, matching deck.sa_vars above: dE_SA/dx = 0
        // holds for every geminal the SA energy varies, in whichever run sector, so
        // each of those is already an SA variable and must not become a relax
        // variable too. Freezing a single sector's set would do exactly that to a
        // geminal that is SA-active only in another sector.
        fon_relax::FrozenGeminals frozen;
        for (int gen = 0; gen < sa_cassette.n_generations(); ++gen)
            frozen[gen] = sa_cassette.geminals_active_gen(gen);
        const auto groups = fon_relax::relax_groups(union_cassette, frozen);
        for (int gen = 0; gen < union_cassette.n_generations(); ++gen) {
            for (const auto& kv : groups[gen])
                for (int g : kv.second)
                    for (int comp = 0; comp < union_cassette.geminal_width(g) - 1; ++comp)
                        deck.relax_vars[gen].push_back(RelaxVar{g, comp, kv.first});
            std::sort(deck.relax_vars[gen].begin(), deck.relax_vars[gen].end(),
                      [](const RelaxVar& a, const RelaxVar& b) {
                          return a.g != b.g ? a.g < b.g : a.comp < b.comp;
                      });
        }
    }

    return deck;
}

}  // namespace grad
}  // namespace studio
}  // namespace reks
}  // namespace psi
