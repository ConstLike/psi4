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
#include <stdexcept>
#include <string>
#include <vector>

namespace psi {
namespace reks {
namespace studio {
namespace grad {

bool grad_catalog_available(Variant v) {
    return v == Variant::Reks22_Spin0 || v == Variant::Reks44_Spin0 ||
           v == Variant::Reks66_Spin0;
}

bool grad_catalog_available(int N, int M, int spin) {
    return (N == 2 && M == 2 && spin == 0) ||
           (N == 4 && M == 4 && spin == 0) ||
           (N == 6 && M == 6 && spin == 0);
}

/// W[p] = sum_L C^SA_L (n_alpha F_a + n_beta F_b)_{p.from, p.to} for each
/// LagrangianPair p; C^SA_L assembled from SA-ensemble K-weights and extra slots.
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
            const int col = active_mo_indices[pr.orb_to];
            W[p] += C_L[L] * (micro.alpha[pr.orb_from] * Fa[pr.orb_from][col]
                            + micro.beta[pr.orb_from]  * Fb[pr.orb_from][col]);
        }
    }
    return W;
}

/// dW[p]/dn[gen][g]: FON derivative of the SA-weighted Lagrangian W[p]
/// w.r.t. geminal g of generation gen; extra microstate weights are constant.
std::vector<double> lagrangian_dW(const Cassette& sa_cassette,
                                  int gen, int g,
                                  const FONSnapshot& fons,
                                  const std::vector<SharedMatrix>& F_arows_a_L,
                                  const std::vector<SharedMatrix>& F_arows_b_L,
                                  const std::vector<int>& active_mo_indices) {
    const int n_pairs = sa_cassette.n_lagrangian_pairs();
    std::vector<double> dW(static_cast<size_t>(n_pairs), 0.0);
    // d C^SA_L / dn = sum_K w_K dC^K_L/dn; extra determinants are constant.
    std::vector<double> dC_L(static_cast<size_t>(sa_cassette.n_catalog_microstates()), 0.0);
    std::vector<double> dC(static_cast<size_t>(sa_cassette.n_catalog_microstates()), 0.0);
    std::vector<double> d2C(static_cast<size_t>(sa_cassette.n_catalog_microstates()), 0.0);
    for (size_t k = 0; k < sa_cassette.K_indices.size(); ++k) {
        const int K = sa_cassette.K_indices[k];
        sa_cassette.compute_weight_derivs(gen, K, g, fons, dC, d2C);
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

/// dH_{Ki Kj}/dn[gen][g] from compact tables: E-term, FOCK (spin-fold
/// F_alpha - F_beta), Lagrangian (W and dW), and ERI FON-product derivatives.
double eval_pair_dH_dn(const coupling::PairCoupling& pair,
                       const FonFactor* fon_pool,
                       const int* fon_idx,
                       const FonSlot* slot_pool,
                       const int* slot_idx,
                       const coupling::ETermVal* e_val_pool,
                       const coupling::FockIdxPart* fock_idxpart,
                       const coupling::FockValPart* fock_valpart,
                       const int* fock_pack,
                       const coupling::EriIdxPart* eri_idxpart,
                       const coupling::EriValPart* eri_valpart,
                       const int* eri_pack,
                       const coupling::LagrTerm* lagr_row_pool,
                       int gen, int g,
                       const FONSnapshot& fons,
                       const std::vector<double>& E_L,
                       const std::vector<SharedMatrix>& F_arows_a_L,
                       const std::vector<SharedMatrix>& F_arows_b_L,
                       const std::vector<int>& active_mo_indices,
                       const ActiveEriTiles& active_eri,
                       const std::vector<double>& lagrangians,
                       const std::vector<double>& dW) {
    double v = 0.0;
    for (int t = 0; t < pair.n_e; ++t) {
        const int L = pair.e_pack[2 * t];
        const coupling::ETermVal& e = e_val_pool[pair.e_pack[2 * t + 1]];
        v += e.coeff * grad_fon_product_deriv(fon_pool, slot_pool, fon_idx, slot_idx,
                                              e.fon_off, e.fon_n, gen, g, fons,
                                              &f_interp, &df_interp)
               * E_L[L];
    }
    for (int t = 0; t < pair.n_fock; ++t) {
        const coupling::FockTerm f = coupling::gather_fock(fock_idxpart, fock_valpart,
                                                           fock_pack, pair.fock_idx[t]);
        // beta = -f.coeff (spin-fold): F contraction is F_alpha - F_beta.
        const double fval = (*F_arows_a_L[f.L])(f.p, active_mo_indices[f.q])
                          - (*F_arows_b_L[f.L])(f.p, active_mo_indices[f.q]);
        v += f.coeff * grad_fon_product_deriv(fon_pool, slot_pool, fon_idx, slot_idx,
                                              f.fon_off, f.fon_n, gen, g, fons,
                                              &f_interp, &df_interp)
               * fval;
    }
    for (int t = 0; t < pair.n_lagr; ++t) {
        const coupling::LagrTerm& w = lagr_row_pool[pair.lagr_idx[t]];
        v += w.coeff * grad_fon_product_deriv(fon_pool, slot_pool, fon_idx, slot_idx,
                                              w.fon_off, w.fon_n, gen, g, fons,
                                              &f_interp, &df_interp)
               * lagrangians[w.w];
        v += w.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx,
                                           w.fon_off, w.fon_n, fons, &f_interp)
               * dW[w.w];
    }
    for (int t = 0; t < pair.n_eri; ++t) {
        const coupling::EriTerm g_e = coupling::gather_eri(eri_idxpart, eri_valpart,
                                                           eri_pack, pair.eri_idx[t]);
        v += g_e.coeff * grad_fon_product_deriv(fon_pool, slot_pool, fon_idx, slot_idx,
                                                g_e.fon_off, g_e.fon_n, gen, g, fons,
                                                &f_interp, &df_interp)
               * active_eri.at(g_e.p, g_e.q, g_e.r, g_e.s);
    }
    return v;
}

/// dS_{Ki Kj}/dn[gen][g] from the s_row_pool FON-product derivatives.
double eval_pair_dS_dn(const coupling::PairCoupling& pair,
                       const FonFactor* fon_pool,
                       const int* fon_idx,
                       const FonSlot* slot_pool,
                       const int* slot_idx,
                       const coupling::STerm* s_row_pool,
                       int gen, int g,
                       const FONSnapshot& fons) {
    double v = 0.0;
    for (int t = 0; t < pair.n_s; ++t) {
        const coupling::STerm& s = s_row_pool[pair.s_idx[t]];
        v += s.coeff * grad_fon_product_deriv(fon_pool, slot_pool, fon_idx, slot_idx,
                                              s.fon_off, s.fon_n, gen, g, fons,
                                              &f_interp, &df_interp);
    }
    return v;
}

/// FD parity check on dH/dn, dS/dn, and d(DH)/dn (h = 1e-6, tol = 1e-7 rel)
/// against the analytic catalog evaluators; throws on any failure.
void selfcheck_dfon_parity(const Catalog& catalog,
                           const Cassette& si_cassette,
                           const Cassette& sa_cassette,
                           const FONSnapshot& fons,
                           const std::vector<double>& E_L,
                           const std::vector<SharedMatrix>& F_arows_a_L,
                           const std::vector<SharedMatrix>& F_arows_b_L,
                           const std::vector<int>& active_mo_indices,
                           const ActiveEriTiles& active_eri,
                           const std::vector<double>& lagrangians,
                           double hf_exchange_fraction) {
    const std::vector<double> W0 =
        lagrangian_values(sa_cassette, fons, F_arows_a_L, F_arows_b_L, active_mo_indices);

    // The frozen lagrangians carry the SCF tail: the last accumulation ran
    // before the final intra-iteration FON micro-update, so rebuilt-vs-frozen
    // differs at the d_convergence level (~1e-6 observed on cross-geminal W).
    // The check targets reconstruction bugs (index/weight errors are O(1e-2)).
    int n_bad = 0;
    double max_W = 0.0;
    for (size_t w = 0; w < W0.size(); ++w) {
        const double d = std::abs(W0[w] - lagrangians[w]);
        if (d > max_W) max_W = d;
        if (d > 1e-5) {
            ++n_bad;
            outfile->Printf(
                "  [GRAD-DFON] W[%zu] rebuilt %20.14f frozen %20.14f d %.3e\n",
                w, W0[w], lagrangians[w], d);
        }
    }

    const CatalogData* cdata = catalog.data;

    // Bind the compact interned coupling pools once; H/S value and FON-derivative
    // evaluators read the SAME tables (one catalog, no grad-private copy).
    auto EH = [&](const coupling::PairCoupling& pr, const FONSnapshot& f,
                  const std::vector<double>& W) {
        return coupling::eval_pair_H(pr, cdata->fon_pool, cdata->fon_idx,
            cdata->fon_slot_pool, cdata->fon_slot_idx, cdata->e_val_pool,
            cdata->fock_idxpart, cdata->fock_valpart, cdata->fock_pack,
            cdata->eri_idxpart, cdata->eri_valpart, cdata->eri_pack,
            cdata->lagr_row_pool, f, E_L, F_arows_a_L, F_arows_b_L,
            active_mo_indices, active_eri, W);
    };
    auto ES = [&](const coupling::PairCoupling& pr, const FONSnapshot& f) {
        return coupling::eval_pair_S(pr, cdata->fon_pool, cdata->fon_idx,
            cdata->fon_slot_pool, cdata->fon_slot_idx, cdata->s_row_pool, f);
    };
    auto dEH = [&](const coupling::PairCoupling& pr, int gen, int g,
                   const std::vector<double>& W, const std::vector<double>& dW) {
        return eval_pair_dH_dn(pr, cdata->fon_pool, cdata->fon_idx, cdata->fon_slot_pool,
            cdata->fon_slot_idx, cdata->e_val_pool, cdata->fock_idxpart, cdata->fock_valpart,
            cdata->fock_pack, cdata->eri_idxpart, cdata->eri_valpart, cdata->eri_pack,
            cdata->lagr_row_pool, gen, g, fons, E_L, F_arows_a_L, F_arows_b_L,
            active_mo_indices, active_eri, W, dW);
    };
    auto dES = [&](const coupling::PairCoupling& pr, int gen, int g) {
        return eval_pair_dS_dn(pr, cdata->fon_pool, cdata->fon_idx, cdata->fon_slot_pool,
            cdata->fon_slot_idx, cdata->s_row_pool, gen, g, fons);
    };

    const int n_configs = cdata->n_configs;
    std::vector<const coupling::PairCoupling*> entries;
    std::vector<std::pair<int, int>> kpairs;
    {
        std::vector<int> pair_of(static_cast<size_t>(n_configs) * n_configs, -1);
        for (int p = 0; p < cdata->n_pairs; ++p)
            pair_of[static_cast<size_t>(cdata->pairs[p].K_i) * n_configs +
                    cdata->pairs[p].K_j] = p;
        const int n = static_cast<int>(si_cassette.K_indices.size());
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                int lo = si_cassette.K_indices[i], hi = si_cassette.K_indices[j];
                if (lo > hi) std::swap(lo, hi);
                const int p = pair_of[static_cast<size_t>(lo) * n_configs + hi];
                if (p < 0) continue;
                entries.push_back(&cdata->pairs[p]);
                kpairs.push_back({lo, hi});
            }
        }
    }

    // Diagonal H_KK(n) of config K, summed over its microstate writes.
    auto diag_H = [&](int K, const FONSnapshot& f) {
        std::vector<double> C_K(static_cast<size_t>(cdata->n_microstates), 0.0);
        si_cassette.compute_C_L(K, f, C_K);
        double E = 0.0;
        for (int L : si_cassette.config_microstate_writes(K)) E += C_K[L] * E_L[L];
        return E;
    };
    // Analytic dH_KK/dn via the weight derivatives.
    std::vector<double> dC(static_cast<size_t>(cdata->n_microstates), 0.0);
    std::vector<double> d2C(static_cast<size_t>(cdata->n_microstates), 0.0);
    auto diag_dH = [&](int K, int gen, int g) {
        si_cassette.compute_weight_derivs(gen, K, g, fons, dC, d2C);
        double dE = 0.0;
        for (int L : si_cassette.config_microstate_writes(K)) dE += dC[L] * E_L[L];
        return dE;
    };

    double max_dH = 0.0, max_dS = 0.0, max_diag = 0.0, max_damp = 0.0;
    int n_vars = 0, n_skip = 0;
    for (int gen = 0; gen < si_cassette.n_generations(); ++gen) {
        for (int g = 0; g < si_cassette.n_geminals(); ++g) {
            const double p = fons.layers[gen][g].p;
            const double q = fons.layers[gen][g].q;
            // Near the FON box boundary the sqrt/f_interp factors have
            // |d3/dn3| ~ min(p,q)^(-5/2), and the step is capped by the box, so
            // the central-difference truncation error does NOT vanish with h
            // (measured ~1e-3 at q ~ 2e-6 against a correct analytic value).
            // Such slots are FD-unverifiable -- skip and count them; their
            // evaluator code paths are identical to the interior slots'.
            if (std::min(p, q) < 5e-3) {
                ++n_skip;
                continue;
            }
            constexpr double h = 1e-6;
            constexpr double tol = 1e-7;
            ++n_vars;
            FONSnapshot fp = fons, fm = fons;
            fp.layers[gen][g] = {p + h, q - h};
            fm.layers[gen][g] = {p - h, q + h};
            const std::vector<double> Wp = lagrangian_values(
                sa_cassette, fp, F_arows_a_L, F_arows_b_L, active_mo_indices);
            const std::vector<double> Wm = lagrangian_values(
                sa_cassette, fm, F_arows_a_L, F_arows_b_L, active_mo_indices);
            const std::vector<double> dW = lagrangian_dW(
                sa_cassette, gen, g, fons, F_arows_a_L, F_arows_b_L, active_mo_indices);

            for (size_t t = 0; t < entries.size(); ++t) {
                const coupling::PairCoupling& pe = *entries[t];
                const double H_p = EH(pe, fp, Wp);
                const double H_m = EH(pe, fm, Wm);
                const double fd = (H_p - H_m) / (2.0 * h);
                const double ana = dEH(pe, gen, g, W0, dW);
                const double d = std::abs(fd - ana) / std::max(1.0, std::abs(ana));
                if (d > max_dH) max_dH = d;
                if (d > tol) {
                    ++n_bad;
                    outfile->Printf(
                        "  [GRAD-DFON] dH(%d,%d)/dn[%d][%d]: fd %20.12e ana %20.12e "
                        "rel %.3e\n",
                        pe.K_i, pe.K_j, gen, g, fd, ana, d);
                }
                const double S_fd = (ES(pe, fp) - ES(pe, fm)) / (2.0 * h);
                const double S_ana = dES(pe, gen, g);
                const double dS = std::abs(S_fd - S_ana) / std::max(1.0, std::abs(S_ana));
                if (dS > max_dS) max_dS = dS;
                if (dS > tol) {
                    ++n_bad;
                    outfile->Printf(
                        "  [GRAD-DFON] dS(%d,%d)/dn[%d][%d]: fd %20.12e ana %20.12e "
                        "rel %.3e\n",
                        pe.K_i, pe.K_j, gen, g, S_fd, S_ana, dS);
                }
            }

            for (int K : si_cassette.K_indices) {
                const double fd = (diag_H(K, fp) - diag_H(K, fm)) / (2.0 * h);
                const double ana = diag_dH(K, gen, g);
                const double d = std::abs(fd - ana) / std::max(1.0, std::abs(ana));
                if (d > max_diag) max_diag = d;
                if (d > tol) {
                    ++n_bad;
                    outfile->Printf(
                        "  [GRAD-DFON] dH(%d,%d)diag/dn[%d][%d]: fd %20.12e ana %20.12e "
                        "rel %.3e\n",
                        K, K, gen, g, fd, ana, d);
                }
            }

            // Damped-element chain D(n) H(n), live only under fractional HF exchange.
            if (hf_exchange_fraction < 1.0 - 1e-10) {
                constexpr double p1 = 0.619;
                constexpr double p2 = 3.27;
                for (size_t t = 0; t < entries.size(); ++t) {
                    const coupling::PairCoupling& pe = *entries[t];
                    if (!si_cassette.has_b50_pair(kpairs[t].first, kpairs[t].second))
                        continue;
                    auto damped = [&](const FONSnapshot& f, const std::vector<double>& Wf) {
                        const double dE = diag_H(kpairs[t].first, f) -
                                          diag_H(kpairs[t].second, f);
                        const double D = p1 * std::exp(-p2 * dE * dE * dE * dE);
                        return D * EH(pe, f, Wf);
                    };
                    const double fd = (damped(fp, Wp) - damped(fm, Wm)) / (2.0 * h);
                    const double dE0 = diag_H(kpairs[t].first, fons) -
                                       diag_H(kpairs[t].second, fons);
                    const double D0 = p1 * std::exp(-p2 * dE0 * dE0 * dE0 * dE0);
                    const double H0 = EH(pe, fons, W0);
                    const double dH0 = dEH(pe, gen, g, W0, dW);
                    const double ddE = diag_dH(kpairs[t].first, gen, g) -
                                       diag_dH(kpairs[t].second, gen, g);
                    const double dD = -4.0 * p2 * dE0 * dE0 * dE0 * D0 * ddE;
                    const double ana = D0 * dH0 + H0 * dD;
                    const double d = std::abs(fd - ana) / std::max(1.0, std::abs(ana));
                    if (d > max_damp) max_damp = d;
                    if (d > tol) {
                        ++n_bad;
                        outfile->Printf(
                            "  [GRAD-DFON] d(DH)(%d,%d)/dn[%d][%d]: fd %20.12e "
                            "ana %20.12e rel %.3e\n",
                            pe.K_i, pe.K_j, gen, g, fd, ana, d);
                    }
                }
            }
        }
    }

    if (n_bad > 0) {
        throw std::runtime_error(
            "REKS grad::selfcheck_dfon_parity: " + std::to_string(n_bad) +
            " FON-derivative entr(ies) differ between finite differences and the "
            "analytic table evaluators (see [GRAD-DFON] lines).");
    }
    outfile->Printf(
        "  Gradient-catalog dFON parity: PASS (%zu pair(s) x %d var(s), %d "
        "boundary slot(s) skipped, max rel: dH %.3e dS %.3e diag %.3e damp %.3e, "
        "W-rebuild %.3e)\n",
        entries.size(), n_vars, n_skip, max_dH, max_dS, max_diag, max_damp, max_W);
}

/// Builds a GradDeck: resolves gradient targets, the followed root, SA/relax
/// v-range variables, and pair slots from the catalog, cassettes, and SI results.
GradDeck make_grad_deck(const Catalog& catalog,
                        const Cassette& sa_cassette,
                        const std::vector<Cassette>& si_cassettes,
                        const std::vector<SIResult>& si_results,
                        const std::vector<std::vector<int>>& orders,
                        double degen_tol) {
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
    if (deck.targets.empty()) {
        throw std::runtime_error(
            "REKS grad::make_grad_deck: no ordered targets (every order list empty).");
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
    if (deck.followed < 0) {
        throw std::runtime_error(
            "REKS grad::make_grad_deck: could not resolve the followed target.");
    }

    // v-range. SA variables: the SCF pool's active slots (dE_SA/dn = 0 holds for
    // exactly these). Relax variables: union over ALL SI cassettes, not only
    // ordered ones -- stationarity is global.
    for (int gen = 0; gen < sa_cassette.n_generations(); ++gen)
        deck.sa_vars[gen] = sa_cassette.geminals_active[gen];
    {
        std::vector<int> union_K;
        for (const Cassette& cassette : si_cassettes)
            union_K.insert(union_K.end(),
                           cassette.K_indices.begin(), cassette.K_indices.end());
        std::sort(union_K.begin(), union_K.end());
        union_K.erase(std::unique(union_K.begin(), union_K.end()), union_K.end());
        Cassette union_cassette =
            make_cassette(catalog, std::move(union_K), {}, CassetteRole::SI);
        const auto groups = fon_relax::relax_groups(union_cassette, sa_cassette);
        for (int gen = 0; gen < union_cassette.n_generations(); ++gen) {
            for (const auto& kv : groups[gen])
                for (int g : kv.second)
                    deck.relax_vars[gen].push_back(RelaxVar{g, kv.first});
            std::sort(deck.relax_vars[gen].begin(), deck.relax_vars[gen].end(),
                      [](const RelaxVar& a, const RelaxVar& b) { return a.g < b.g; });
        }
    }

    const CatalogData* cdata = catalog.data;
    const int n_configs = cdata->n_configs;
    std::vector<int> pair_of(static_cast<size_t>(n_configs) * n_configs, -1);
    for (int p = 0; p < cdata->n_pairs; ++p) {
        const coupling::PairCoupling& pe = cdata->pairs[p];
        pair_of[static_cast<size_t>(pe.K_i) * n_configs + pe.K_j] = p;
    }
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
                const bool damped = cassette.has_b50_pair(K_i, K_j);
                const coupling::PairCoupling* entry = (p >= 0) ? &cdata->pairs[p] : nullptr;
                if (entry && (entry->has_scaling != 0) != damped) {
                    throw std::runtime_error(
                        "REKS grad::make_grad_deck: has_scaling flag of pair (" +
                        std::to_string(lo) + "," + std::to_string(hi) +
                        ") disagrees with the energy catalog's has_b50_pair.");
                }
                deck.pairs.push_back(PairSlot{static_cast<int>(e), lo, hi, entry, damped});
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
    for (int gen = 0; gen < kMaxGen; ++gen) {
        if (deck.sa_vars[gen].empty() && deck.relax_vars[gen].empty()) continue;
        std::string sa_str, relax_str;
        for (int g : deck.sa_vars[gen]) {
            if (!sa_str.empty()) sa_str += ",";
            sa_str += std::to_string(g);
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
        if (ps.entry) ++bound;
        if (ps.damped) ++damped;
    }
    outfile->Printf("    [GRAD-DECK] pairs: %zu total, %d with tables, %d damped\n",
                    deck.pairs.size(), bound, damped);
}

}  // namespace grad
}  // namespace studio
}  // namespace reks
}  // namespace psi
