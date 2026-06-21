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
#include "reks_si_types.h"
#include "reks_studio_grad_types.h"
#include "psi4/libmints/typedefs.h"

#include <array>
#include <vector>

namespace psi {
namespace reks {

class ActiveEriTiles;

namespace studio {

struct Cassette;

namespace grad {

/// Gradient term-table catalog of a registered variant. Same K-order, global
/// L-order, and (gen, g) slot indices as the variant's energy catalog. Throws
/// for variants without emitted gradient tables.
GradCatalog make_grad_catalog(Variant v);

/// True iff make_grad_catalog(v) is registered.
bool grad_catalog_available(Variant v);

/// Int-spec twin of the Variant overload for callers without a catalog
/// (python derivative routing); [N, M, scheme, spin] as in make_catalog.
bool grad_catalog_available(int N, int M, int scheme, int spin);

/// Off-diagonal H_KL of one pair entry from its term tables + live Reel data:
/// E terms read E_L; Fock terms read F_arows (row = active-order index, column
/// = MO index via active_mo_indices; F_MO symmetric); lagrangian terms read
/// the SA-ensemble lagrangians (B1-substituted K1 form); ERI terms read the
/// active-orbital tiles. Throws on an is_k2b ERI term (dead K2b_ERI fallback).
double eval_pair_H(const GradPairEntry& pair,
                   const GradFonFactor* fon_pool,
                   const FONSnapshot& fons,
                   const std::vector<double>& E_L,
                   const std::vector<SharedMatrix>& F_arows_a_L,
                   const std::vector<SharedMatrix>& F_arows_b_L,
                   const std::vector<int>& active_mo_indices,
                   const ActiveEriTiles& active_eri,
                   const std::vector<double>& lagrangians);

/// Off-diagonal S_KL of one pair entry (pure-FON channel).
double eval_pair_S(const GradPairEntry& pair, const GradFonFactor* fon_pool,
                   const FONSnapshot& fons);

/// SA-ensemble lagrangian values rebuilt from the Reel's per-L Focks:
/// W[w] = sum_K w_K sum_L C^K_L(fons) (n^a_L[from] F^a_L[from,to]
///        + n^b_L[from] F^b_L[from,to]).
/// At the converged FON state this equals the Reel's frozen lagrangians
/// (the SCF accumulation reads the same weights); away from it, it is the
/// FON-continued W(n) the gradient differentiates.
std::vector<double> lagrangian_values(const Cassette& sa_cassette,
                                      const FONSnapshot& fons,
                                      const std::vector<SharedMatrix>& F_arows_a_L,
                                      const std::vector<SharedMatrix>& F_arows_b_L,
                                      const std::vector<int>& active_mo_indices);

/// dW[w]/dn_{gen,g} for every lagrangian pair w: the weight-derivative channel
/// of the lagrangian reads. Zero for FON variables
/// the SA pool does not read.
std::vector<double> lagrangian_dW(const Cassette& sa_cassette,
                                  int gen, int g,
                                  const FONSnapshot& fons,
                                  const std::vector<SharedMatrix>& F_arows_a_L,
                                  const std::vector<SharedMatrix>& F_arows_b_L,
                                  const std::vector<int>& active_mo_indices);

/// d(H_KL)/dn_{gen,g} of one pair entry: product-rule over the FON prefactors
/// of every channel, plus the LAGR weight-derivative channel phi * dW (dW =
/// the matching lagrangian_dW slot).
double eval_pair_dH_dn(const GradPairEntry& pair, const GradFonFactor* fon_pool,
                       int gen, int g,
                       const FONSnapshot& fons,
                       const std::vector<double>& E_L,
                       const std::vector<SharedMatrix>& F_arows_a_L,
                       const std::vector<SharedMatrix>& F_arows_b_L,
                       const std::vector<int>& active_mo_indices,
                       const ActiveEriTiles& active_eri,
                       const std::vector<double>& lagrangians,
                       const std::vector<double>& dW);

/// d(S_KL)/dn_{gen,g} of one pair entry (pure-FON product rule).
double eval_pair_dS_dn(const GradPairEntry& pair, const GradFonFactor* fon_pool,
                       int gen, int g,
                       const FONSnapshot& fons);

/// Parity self-check of one SI cassette: rebuild H (diagonal from the energy
/// cassette's compute_C_L x E_L, off-diagonal from the gradient term tables,
/// B50 damping mirrored from si::build_hamiltonian) and the off-diagonal S,
/// then compare element-wise against the runtime matrices. H_runtime /
/// S_runtime are the row-major n x n outputs of si::build_hamiltonian /
/// si::build_overlap over the same cassette and fons. Prints a per-pair
/// breakdown of every mismatch and throws; prints a one-line PASS summary
/// otherwise.
void selfcheck_si_parity(const GradCatalog& gcat,
                         const Cassette& si_cassette,
                         const FONSnapshot& fons,
                         const std::vector<double>& E_L,
                         const std::vector<SharedMatrix>& F_arows_a_L,
                         const std::vector<SharedMatrix>& F_arows_b_L,
                         const std::vector<int>& active_mo_indices,
                         const ActiveEriTiles& active_eri,
                         const std::vector<double>& lagrangians,
                         double hf_exchange_fraction,
                         const std::vector<double>& H_runtime,
                         const std::vector<double>& S_runtime,
                         int n);

/// FON-derivative parity self-check of one SI cassette:
/// (1) W rebuilt from per-L Focks == the Reel's frozen lagrangians;
/// (2) central-difference FD of every pair's H (with W re-evaluated at the
///     displaced FON) and S against eval_pair_dH_dn / eval_pair_dS_dn, over
///     every interior (gen, g) slot; slots within 5e-3 of the FON box boundary
///     are skipped and counted (the factor third derivatives diverge there and
///     the box caps the step, so FD truncation does not vanish with h);
/// (3) FD of every diagonal H_KK against the weight-derivative contraction;
/// (4) under fractional HF exchange, FD of the damped element D(n) H(n)
///     against the chain D dH + H dD, dD = -4 p2 dE^3 D (dH_ii - dH_jj).
/// Prints a per-entry breakdown of every mismatch and throws; prints a
/// one-line PASS summary otherwise.
void selfcheck_dfon_parity(const GradCatalog& gcat,
                           const Cassette& si_cassette,
                           const Cassette& sa_cassette,
                           const FONSnapshot& fons,
                           const std::vector<double>& E_L,
                           const std::vector<SharedMatrix>& F_arows_a_L,
                           const std::vector<SharedMatrix>& F_arows_b_L,
                           const std::vector<int>& active_mo_indices,
                           const ActiveEriTiles& active_eri,
                           const std::vector<double>& lagrangians,
                           double hf_exchange_fraction);

/// One response-work unit: a physical root of one SI cassette. c points into
/// the host's SIResult coeffs row (stride = that cassette's n_states); the
/// deck is valid only while the SIResults it was built from stay alive.
struct GradTarget {
    int cassette;
    int root;
    const double* c;
    double E_m;
};

/// One fon_relax-relaxed FON variable: geminal slot g, stationary against the
/// diagonal of its primary config (min-index reader, union-wide).
struct RelaxVar {
    int g;
    int K_primary;
};

/// One off-diagonal SI element of a cassette that carries orders: the bound
/// term-table entry (nullptr when the catalog has no nonzero tables for the
/// pair) plus the damping flag the runtime applied.
struct PairSlot {
    int cassette;
    int K_i;
    int K_j;
    const GradPairEntry* entry;
    bool damped;
};

/// Layer-1 gradient pool object: the ordered targets, the run's stationary
/// FON variable set (target-independent), and the pair slots of every
/// cassette with orders. Built by make_grad_deck -- the gradient's one
/// catalog touch.
struct GradDeck {
    GradCatalog catalog;
    std::vector<GradTarget> targets;
    int followed = -1;                 ///< index into targets

    /// v-range, per FON generation: SA-converged variables (SCF stationarity)
    /// and fon_relax-relaxed variables (primary-config stationarity).
    std::array<std::vector<int>, kMaxGen>      sa_vars;
    std::array<std::vector<RelaxVar>, kMaxGen> relax_vars;

    std::vector<PairSlot> pairs;
};

/// Build the gradient deck. orders[e] lists the requested roots of cassette e
/// ({-1} = all physical roots). The followed target -- the one gradient the
/// driver returns -- is the FIRST-LISTED root of the first nonempty order list
/// ({-1} follows the lowest root); targets themselves are stored sorted.
/// Validates every root against its cassette's n_physical, raises on
/// quasi-degenerate ordered roots (|E_m - E_k| < degen_tol against any other
/// physical root), and derives the v-range with the same set algebra the
/// energy run used (SA geminals_active; fon_relax::relax_groups over the
/// union cassette).
GradDeck make_grad_deck(const Catalog& catalog,
                        const GradCatalog& gcat,
                        const Cassette& sa_cassette,
                        const std::vector<Cassette>& si_cassettes,
                        const std::vector<SIResult>& si_results,
                        const std::vector<std::vector<int>>& orders,
                        double degen_tol);

/// One-block deck summary print: targets (with energies), followed target,
/// v-range per generation, pair-slot count.
void print_deck(const GradDeck& deck);

}  // namespace grad
}  // namespace studio
}  // namespace reks
}  // namespace psi
