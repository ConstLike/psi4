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
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/PsiOutStream.h"

#include <algorithm>
#include <cmath>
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
    return cat.data->n_lagrangian_pairs > 0 && cat.data->n_lagr_pool > 0;
}

std::vector<double> lagrangian_values(const Cassette& sa_cassette,
                                      const FONSnapshot& fons,
                                      const std::vector<SharedMatrix>& F_arows_a_L,
                                      const std::vector<SharedMatrix>& F_arows_b_L,
                                      const std::vector<int>& active_mo_indices) {
    const int n_pairs = sa_cassette.n_lagrangian_pairs();
    std::vector<double> W(static_cast<size_t>(n_pairs), 0.0);
    std::vector<double> C_L(static_cast<size_t>(sa_cassette.n_total_microstates()), 0.0);
    std::vector<double> C_K(static_cast<size_t>(sa_cassette.n_catalog_microstates()), 0.0);
    // SA-ensemble weights C^SA_L = sum_K w_K C^K_L; extra determinants carry
    // their constant weights.
    for (size_t k = 0; k < sa_cassette.K_indices.size(); ++k) {
        sa_cassette.compute_C_L(sa_cassette.K_indices[k], fons, C_K);
        const double w_K = sa_cassette.K_weights[k];
        for (int L : sa_cassette.config_microstate_writes(sa_cassette.K_indices[k]))
            C_L[L] += w_K * C_K[L];
    }
    for (int x = 0; x < sa_cassette.n_extra_microstates(); ++x)
        C_L[sa_cassette.n_catalog_microstates() + x] = sa_cassette.extra_weights[x];

    for (int L : sa_cassette.microstates()) {
        if (C_L[L] == 0.0) continue;
        const Microstate& micro = sa_cassette.microstate(L);
        double** Fa = F_arows_a_L[L]->pointer(0);
        double** Fb = F_arows_b_L[L]->pointer(0);
        for (int p = 0; p < n_pairs; ++p) {
            const LagrangianPair& pr = sa_cassette.lagrangian_pair(p);
            // F_arows rows are active-orbital-indexed directly (orb_from);
            // columns are full-MO, so orb_to needs active_mo_indices.
            const int col = active_mo_indices[pr.orb_to];
            W[p] += C_L[L] * (micro.alpha[pr.orb_from] * Fa[pr.orb_from][col]
                            + micro.beta[pr.orb_from]  * Fb[pr.orb_from][col]);
        }
    }
    return W;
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
                       const std::vector<double>& dW) {
    double v = 0.0;
    const int n_e = win.e_pack.n / 2;        // e_pack holds (L, val_id) per element
    for (int t = 0; t < n_e; ++t) {
        const int L = win.e_pack[2 * t];
        const ValTerm e = load_val(coeff_pool, e_val_pool[win.e_pack[2 * t + 1]].word);
        v += e.coeff * grad_fon_product_deriv(fon_pool, slot_pool, fon_idx, slot_idx,
                                              e.fon_off, e.fon_n, gen, g, comp, width, fons,
                                              &f_interp, &df_interp)
               * E_L[L];
    }
    for (int t = 0; t < win.fock_idx.n; ++t) {
        const int row = win.fock_idx[t];
        const coupling::FockIdxPart& ip = fock_idxpart[fock_pack[2 * row]];
        const ValTerm f = load_val(coeff_pool, fock_valpart[fock_pack[2 * row + 1]].word);
        // Active block of F_MO_a - F_MO_b: row = ip.p, column = ip.q, both in active order.
        const double fval = fock_aa[static_cast<size_t>(fock_aa_row[ip.L]) * n_active * n_active
                                    + static_cast<size_t>(ip.p) * n_active + ip.q];
        v += f.coeff * grad_fon_product_deriv(fon_pool, slot_pool, fon_idx, slot_idx,
                                              f.fon_off, f.fon_n, gen, g, comp, width, fons,
                                              &f_interp, &df_interp)
               * fval;
    }
    for (int t = 0; t < win.lagr_idx.n; ++t) {
        const coupling::LagrTerm& row = lagr_row_pool[win.lagr_idx[t]];
        const ValTerm w = load_val(coeff_pool, row.word);
        v += w.coeff * grad_fon_product_deriv(fon_pool, slot_pool, fon_idx, slot_idx,
                                              w.fon_off, w.fon_n, gen, g, comp, width, fons,
                                              &f_interp, &df_interp)
               * lagrangians[row.w];
        v += w.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx,
                                           w.fon_off, w.fon_n, fons, &f_interp)
               * dW[row.w];
    }
    for (int t = 0; t < win.eri_idx.n; ++t) {
        const int row = win.eri_idx[t];
        const coupling::EriIdxPart& ip = eri_idxpart[eri_pack[2 * row]];
        const ValTerm g_e = load_val(coeff_pool, eri_valpart[eri_pack[2 * row + 1]].word);
        v += g_e.coeff * grad_fon_product_deriv(fon_pool, slot_pool, fon_idx, slot_idx,
                                                g_e.fon_off, g_e.fon_n, gen, g, comp, width, fons,
                                                &f_interp, &df_interp)
               * active_eri.at(ip.p, ip.q, ip.r, ip.s);
    }
    return v;
}

double eval_pair_dS_dn(const IntSpan& s_idx,
                       const FonFactor* fon_pool,
                       const int* fon_idx,
                       const FonSlot* slot_pool,
                       const int* slot_idx,
                       const Coeff* coeff_pool,
                       const coupling::ValRow* s_row_pool,
                       int gen, int g, int comp, int width,
                       const FONSnapshot& fons) {
    double v = 0.0;
    for (int t = 0; t < s_idx.n; ++t) {
        const ValTerm s = load_val(coeff_pool, s_row_pool[s_idx[t]].word);
        v += s.coeff * grad_fon_product_deriv(fon_pool, slot_pool, fon_idx, slot_idx,
                                              s.fon_off, s.fon_n, gen, g, comp, width, fons,
                                              &f_interp, &df_interp);
    }
    return v;
}

// Deck assembly, in order: targets, NAC pairs, followed target, v-range,
// pair slots.
GradDeck make_grad_deck(const Catalog& catalog,
                        const Cassette& sa_cassette,
                        const std::vector<Cassette>& si_cassettes,
                        const std::vector<SIResult>& si_results,
                        const std::vector<std::vector<int>>& orders,
                        double degen_tol,
                        const std::vector<std::array<int, 2>>& nac_orders,
                        bool nac_all) {
    if (si_cassettes.size() != si_results.size()) {
        throw std::runtime_error(
            "REKS grad::make_grad_deck: " + std::to_string(si_cassettes.size()) +
            " SI cassette(s) but " + std::to_string(si_results.size()) + " SIResult(s).");
    }
    if (orders.size() > si_cassettes.size()) {
        throw std::runtime_error(
            "REKS grad::make_grad_deck: " + std::to_string(orders.size()) +
            " gradient order list(s) but only " + std::to_string(si_cassettes.size()) +
            " SI cassette(s).");
    }

    GradDeck deck;
    deck.catalog = &catalog;

    // Targets, cassette-ascending / root-ascending (deterministic, order-invariant
    // in the option's listing order). {-1} expands to all physical roots.
    for (size_t e = 0; e < orders.size(); ++e) {
        if (orders[e].empty()) continue;
        const SIResult& res = si_results[e];
        std::vector<int> roots = orders[e];
        if (roots.size() == 1 && roots[0] == -1) {
            roots.resize(res.n_physical);
            for (int m = 0; m < res.n_physical; ++m) roots[m] = m;
        }
        std::sort(roots.begin(), roots.end());
        roots.erase(std::unique(roots.begin(), roots.end()), roots.end());
        for (int m : roots) {
            if (m < 0 || m >= res.n_physical) {
                throw std::runtime_error(
                    "REKS grad::make_grad_deck: ordered root " + std::to_string(m) +
                    " of SI cassette " + std::to_string(e) + " is outside the physical "
                    "range [0, " + std::to_string(res.n_physical) + ").");
            }
            // Quasi-degenerate roots make individual eigenvectors -- and therefore
            // individual gradients -- ill-defined. Refuse rather than return numbers.
            for (int k = 0; k < res.n_physical; ++k) {
                if (k == m) continue;
                if (std::abs(res.energies[m] - res.energies[k]) < degen_tol) {
                    throw std::runtime_error(
                        "REKS grad::make_grad_deck: ordered root " + std::to_string(m) +
                        " of SI cassette " + std::to_string(e) + " is quasi-degenerate "
                        "with root " + std::to_string(k) + " (|dE| = " +
                        std::to_string(std::abs(res.energies[m] - res.energies[k])) +
                        " < " + std::to_string(degen_tol) + " Eh). Individual state "
                        "gradients are ill-defined; the block-trace gradient remains "
                        "valid and can be requested explicitly.");
                }
            }
            deck.targets.push_back(GradTarget{
                static_cast<int>(e), m, &res.coeffs[static_cast<size_t>(m) * res.n_states],
                res.energies[m]});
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
        int e_nac = 0;
        for (size_t e = 0; e < orders.size(); ++e) {
            if (!orders[e].empty()) {
                e_nac = static_cast<int>(e);
                break;
            }
        }
        const SIResult& res = si_results[e_nac];

        std::vector<std::array<int, 2>> pair_list = nac_orders;
        if (nac_all) {
            // ALL = every (I < J) pair over the explicitly ordered roots of
            // the NAC cassette.
            std::vector<int> ordered_roots;
            for (const GradTarget& t : deck.targets)
                if (t.cassette == e_nac) ordered_roots.push_back(t.root);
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
        // degen_tol guard: the pair numerator and gap stay well-defined at a
        // degeneracy, unlike an explicitly ordered individual state gradient.
        for (const std::array<int, 2>& p : accepted) {
            for (int m : p) {
                bool present = false;
                for (const GradTarget& t : deck.targets)
                    present = present || (t.cassette == e_nac && t.root == m);
                if (!present) {
                    deck.targets.push_back(GradTarget{
                        e_nac, m,
                        &res.coeffs[static_cast<size_t>(m) * res.n_states],
                        res.energies[m]});
                }
            }
            deck.nac_pairs.push_back(PairRequest{
                e_nac, p[0], p[1],
                &res.coeffs[static_cast<size_t>(p[0]) * res.n_states],
                &res.coeffs[static_cast<size_t>(p[1]) * res.n_states],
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
    // sorted, so the first target of the NAC cassette is that root).
    if (deck.followed < 0 && !deck.nac_pairs.empty()) {
        for (size_t t = 0; t < deck.targets.size() && deck.followed < 0; ++t)
            if (deck.targets[t].cassette == deck.nac_pairs.front().cassette)
                deck.followed = static_cast<int>(t);
    }
    if (deck.followed < 0) {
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

    // Pair slots: for every cassette with >=1 ordered target, every
    // unordered (K_i, K_j) of its K_indices. pair_of[lo*n_configs+hi] holds the
    // catalog's CSR pair index (lo=min, hi=max K; -1 if the catalog carries no
    // coupling record for the pair); damped is the pair shape's has_scaling
    // column, the Eq. B50 empirical off-diagonal damping flag.
    const CatalogData* cdata = catalog.data;
    const int* row_ptr = catalog.pair_row_ptr();
    const int* key_j   = catalog.pair_key_j();
    const int n_configs = cdata->n_configs;
    std::vector<int> pair_of(static_cast<size_t>(n_configs) * n_configs, -1);
    for (int K = 0; K + 1 < cdata->n_pair_rows; ++K)
        for (int p = row_ptr[K]; p < row_ptr[K + 1]; ++p)
            pair_of[static_cast<size_t>(K) * n_configs + key_j[p]] = p;
    std::vector<char> ordered(si_cassettes.size(), 0);
    for (const GradTarget& t : deck.targets) ordered[t.cassette] = 1;
    for (size_t e = 0; e < si_cassettes.size(); ++e) {
        if (!ordered[e]) continue;
        const Cassette& cassette = si_cassettes[e];
        const int n = static_cast<int>(cassette.K_indices.size());
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                const int K_i = cassette.K_indices[i];
                const int K_j = cassette.K_indices[j];
                const int lo = (K_i < K_j) ? K_i : K_j;
                const int hi = (K_i < K_j) ? K_j : K_i;
                const int p = pair_of[static_cast<size_t>(lo) * n_configs + hi];
                const bool damped =
                    (p >= 0) && catalog.pair_ref(p).sh->has_scaling != 0;
                deck.pairs.push_back(PairSlot{static_cast<int>(e), lo, hi, p, damped});
            }
        }
    }

    return deck;
}

void print_deck(const GradDeck& deck) {
    outfile->Printf("\n  SI gradient deck: %zu target(s), %zu pair slot(s)\n",
                    deck.targets.size(), deck.pairs.size());
    for (size_t t = 0; t < deck.targets.size(); ++t) {
        const GradTarget& tg = deck.targets[t];
        const char* mark = (static_cast<int>(t) == deck.followed) ? "  <- followed" : "";
        outfile->Printf("    [GRAD-DECK] target %zu: cassette %d root %d  E = %20.12f%s\n",
                        t, tg.cassette, tg.root, tg.E_m, mark);
    }
    for (size_t p = 0; p < deck.nac_pairs.size(); ++p) {
        const PairRequest& pr = deck.nac_pairs[p];
        outfile->Printf(
            "    [GRAD-DECK] NAC pair %zu: cassette %d (%d -> %d)  gap = %.6e\n",
            p, pr.cassette, pr.I, pr.J, pr.E_J - pr.E_I);
    }
    for (int gen = 0; gen < kMaxGen; ++gen) {
        if (deck.sa_vars[gen].empty() && deck.relax_vars[gen].empty()) continue;
        std::string sa_str, relax_str;
        for (const studio::FonDof& dof : deck.sa_vars[gen]) {
            if (!sa_str.empty()) sa_str += ",";
            sa_str += std::to_string(dof.g) + ":" + std::to_string(dof.comp);
        }
        for (const RelaxVar& rv : deck.relax_vars[gen]) {
            if (!relax_str.empty()) relax_str += ",";
            relax_str += std::to_string(rv.g) + ":K" + std::to_string(rv.K_primary);
        }
        outfile->Printf("    [GRAD-DECK] v-range gen=%d sa=[%s] relax=[%s]\n",
                        gen, sa_str.c_str(), relax_str.c_str());
    }
    int bound = 0, damped = 0;
    for (const PairSlot& ps : deck.pairs) {
        if (ps.pair >= 0) ++bound;
        if (ps.damped) ++damped;
    }
    outfile->Printf("    [GRAD-DECK] pairs: %zu total, %d with tables, %d damped\n",
                    deck.pairs.size(), bound, damped);
}

}  // namespace grad
}  // namespace studio
}  // namespace reks
}  // namespace psi
