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

#ifndef REKS_GRADIENT_ENGINE_H
#define REKS_GRADIENT_ENGINE_H

/// @file reks_gradient_engine.h
/// @brief FON gradient g_f and Hessian H_ff of the SA energy per FON block
///
/// FON blocks = one per (sector s, generation gen) carrying free FON DOFs, whose number is the
/// sum over the FON cells c of sa_cassette.geminals_active(s, gen) of (width(c) - 1).
///
/// FON DOF i of a block = sector_fon_dofs(s, gen, sa_cassette)[i] = (c, comp): the
/// differentiation variable x_i is occupation comp of FON cell c; the dependent
/// occupation n_{width(c)-1} = 2 - sum of the free comps is not a DOF. The DOFs run
/// cell-major with comp ascending. Cells of different families never couple in H_ff
/// (diagonal via d2C, off-diagonal via mixed derivatives).

#include <array>
#include <cstdint>
#include <vector>

#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_diis_step.h"
#include "reks_reel.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/exception.h"

namespace psi {
namespace reks {

/// Free FON degrees of freedom of FON cells `cells` of generation gen: for each cell c,
/// the occupations comp in [0, width(c) - 1). The last occupation n_{width(c)-1} =
/// 2 - sum of the free ones is not a DOF, so the count is sum_c (width(c) - 1).
/// Cell-major with comp ascending.
inline std::vector<studio::FonDof> fon_dofs(const studio::FonFamilies& fam, int gen,
                                            const std::vector<int>& cells) {
    std::vector<studio::FonDof> dofs;
    for (int c : cells) {
        const int w = fam.width(gen, c);
        for (int comp = 0; comp < w - 1; ++comp) dofs.push_back(studio::FonDof{c, comp});
    }
    return dofs;
}

/// fon_dofs over the active FON cells of run sector s, generation gen (the SA block (s, gen):
/// the cells of the families of sector s's SA configs).
inline std::vector<studio::FonDof> sector_fon_dofs(int s, int gen,
                                                   const studio::Cassette& sa_cassette) {
    return fon_dofs(sa_cassette.fon_families(s), gen, sa_cassette.geminals_active(s, gen));
}

/// Writes x (fon_dofs(fam, gen, cells) order) into the free occupations of layer gen and
/// sets each cell's dependent occupation n[width-1] = 2 - sum of its free ones.
inline void write_free_fons(std::vector<studio::GeminalFON>& layer, const studio::FonFamilies& fam, int gen,
                            const std::vector<int>& cells, const std::vector<double>& x) {
    size_t i = 0;
    for (int c : cells) {
        const int w = fam.width(gen, c);
        double sum = 0.0;
        for (int k = 0; k < w - 1; ++k, ++i) {
            layer[c].n[k] = x[i];
            sum += layer[c].n[k];
        }
        layer[c].n[w - 1] = 2.0 - sum;
    }
}

/// Free occupations of layer gen at cells `cells`, in fon_dofs(fam, gen, cells) order.
inline std::vector<double> read_free_fons(const std::vector<studio::GeminalFON>& layer,
                                          const studio::FonFamilies& fam, int gen, const std::vector<int>& cells) {
    std::vector<double> x;
    for (int c : cells)
        for (int comp = 0; comp < fam.width(gen, c) - 1; ++comp) x.push_back(layer[c].n[comp]);
    return x;
}

/// Number of free FON DOFs of cells `cells` of generation gen = fon_dofs(fam, gen, cells).size().
inline int n_free_fon_dofs(const studio::FonFamilies& fam, int gen, const std::vector<int>& cells) {
    int n = 0;
    for (int c : cells) n += fam.width(gen, c) - 1;
    return n;
}

/// Number of free FON DOFs of block (sector s, generation gen) = sector_fon_dofs(s, gen).size().
inline int n_free_fon_dofs(int s, int gen, const studio::Cassette& sa_cassette) {
    return n_free_fon_dofs(sa_cassette.fon_families(s), gen, sa_cassette.geminals_active(s, gen));
}

/// FON blocks {(s, gen) : n_free_fon_dofs(s, gen) > 0} in lexicographic (s, gen) order.
inline std::vector<studio::FonBlock> fon_blocks_of(const studio::Cassette& sa_cassette) {
    std::vector<studio::FonBlock> blocks;
    for (int s = 0; s < sa_cassette.n_sectors(); ++s)
        for (int gen = 0; gen < sa_cassette.n_generations(); ++gen)
            if (n_free_fon_dofs(s, gen, sa_cassette) > 0) blocks.push_back(studio::FonBlock{s, gen});
    return blocks;
}

/// Free FON occupations of cells `cells` of generation gen of reel.fon_state[s], in fon_dofs order:
/// position i <-> occupation d.comp of cell d.g.
inline std::vector<double> fon_vector(const studio::Reel& reel, const studio::Cassette& sa_cassette, int s, int gen,
                                      const std::vector<int>& cells) {
    return read_free_fons(reel.fon_state[s].layers[gen], sa_cassette.fon_families(s), gen, cells);
}

/// Free FON occupations of block (sector s, generation gen), in sector_fon_dofs order.
inline std::vector<double> fon_vector(const studio::Reel& reel, const studio::Cassette& sa_cassette,
                                      int s, int gen) {
    return fon_vector(reel, sa_cassette, s, gen, sa_cassette.geminals_active(s, gen));
}

/// Root signs indexed by FON block: entry b = the s arrays of the active geminals of
/// (blocks[b].s, blocks[b].gen), in geminals_active order.
inline std::vector<std::vector<std::array<double, studio::kMaxGemOrb>>> capture_root_signs(
    const studio::Reel& reel, const studio::Cassette& sa_cassette, const std::vector<studio::FonBlock>& blocks) {
    std::vector<std::vector<std::array<double, studio::kMaxGemOrb>>> out(blocks.size());
    for (size_t b = 0; b < blocks.size(); ++b) {
        const auto& layer = reel.fon_state[blocks[b].s].layers[blocks[b].gen];
        for (int g : sa_cassette.geminals_active(blocks[b].s, blocks[b].gen)) out[b].push_back(layer[g].s);
    }
    return out;
}

/// Inverse of capture_root_signs over the blocks both carry.
inline void restore_root_signs(studio::Reel& reel, const studio::Cassette& sa_cassette,
                               const std::vector<studio::FonBlock>& blocks,
                               const std::vector<std::vector<std::array<double, studio::kMaxGemOrb>>>& signs) {
    for (size_t b = 0; b < signs.size() && b < blocks.size(); ++b) {
        auto& layer = reel.fon_state[blocks[b].s].layers[blocks[b].gen];
        const auto& gems = sa_cassette.geminals_active(blocks[b].s, blocks[b].gen);
        for (size_t k = 0; k < gems.size() && k < signs[b].size(); ++k) layer[gems[k]].s = signs[b][k];
    }
}

/// Static methods for the active-active orbital gradient and the FON gradient and Hessian of the SA energy.
class REKSGradientEngine {
   public:
    /// Extract active-active orbital gradient from generalized Fock matrix.
    ///
    /// g_orb(i,j) = -2 * (F_gen[ai][aj] - F_gen[aj][ai])
    ///
    /// At convergence F_gen is symmetric (generalized Brillouin condition),
    /// so g_orb -> 0. The negative sign matches dE/d(kappa_{ij}).
    static std::vector<double> extract_orbital_gradient(SharedMatrix F_gen,
                                                        const std::vector<int>& active) {
        int n_act = static_cast<int>(active.size());
        int n_rot = n_act * (n_act - 1) / 2;
        std::vector<double> g_orb(n_rot);
        double** Fg = F_gen->pointer(0);
        for_each_active_pair(active, [&](int idx, int ai, int aj) {
            g_orb[idx] = 2.0 * rotation_force(Block::AA, Fg, ai, aj);
        });
        return g_orb;
    }

    /// View over the thread-local weight-derivative accumulators of one (s, gen)
    /// block. Row fi (stride-major) holds, over all microstates L,
    ///   dC[fi][L]  = sum_K w_K * dC_L^K  / dx_i
    ///   d2C[fi][L] = sum_K w_K * d2C_L^K / dx_i^2
    /// with x_i the block's i-th free FON DOF (sector_fon_dofs order), so n_fon is the
    /// DOF count and not the active-geminal count.
    /// The next accumulate_weight_derivs call on this thread overwrites the storage;
    /// gen_ carries the sweep it was taken from and the row accessors throw if a newer
    /// sweep has run. [KKK]
    struct WeightDerivs {
        const double* dC  = nullptr;
        const double* d2C = nullptr;
        int n_fon  = 0;
        int stride = 0;
        std::uint64_t gen_ = 0;

        const double* dC_row(int fi)  const { check(); return dC  + static_cast<size_t>(fi) * stride; }
        const double* d2C_row(int fi) const { check(); return d2C + static_cast<size_t>(fi) * stride; }

       private:
        void check() const {
            if (gen_ != sweep_generation())
                throw PSIEXCEPTION(
                    "REKSGradientEngine::WeightDerivs: read after a newer weight-derivative "
                    "sweep on the same thread");
        }
    };

    /// Counter bumped by every accumulate_weight_derivs call on this thread.
    static std::uint64_t& sweep_generation() {
        thread_local std::uint64_t g = 0;
        return g;
    }

    /// Weight-derivative sweep over run sector s's configs, one evaluation per free
    /// FON DOF of the FON cells `cells` of generation gen (fon_dofs order);
    /// Cassette::compute_weight_derivs fills dC and d2C together. A config reads only its
    /// family's cells, so the configs of other families are skipped.
    static WeightDerivs accumulate_weight_derivs(int s, int gen, const std::vector<int>& cells,
                                                 const studio::Cassette& sa_cassette,
                                                 const studio::FONSnapshot& fons) {
        const studio::FonFamilies& fam = sa_cassette.fon_families(s);
        const auto dofs       = fon_dofs(fam, gen, cells);
        const auto& positions = sa_cassette.sector_config_positions(s);
        const int n_fon   = static_cast<int>(dofs.size());
        const int stride  = sa_cassette.n_total_microstates();
        const int n_micro = sa_cassette.n_catalog_microstates();

        // dC_K/d2C_K are resized to the catalog count by compute_weight_derivs itself.
        thread_local std::vector<double> dC_all, d2C_all, dC_K, d2C_K;
        const size_t need = static_cast<size_t>(n_fon) * stride;
        if (dC_all.size()  < need) dC_all.resize(need);
        if (d2C_all.size() < need) d2C_all.resize(need);
        if (static_cast<int>(dC_K.size())  < n_micro) dC_K.resize(n_micro);
        if (static_cast<int>(d2C_K.size()) < n_micro) d2C_K.resize(n_micro);

        for (int fi = 0; fi < n_fon; ++fi) {
            double* dC  = dC_all.data()  + static_cast<size_t>(fi) * stride;
            double* d2C = d2C_all.data() + static_cast<size_t>(fi) * stride;
            for (int L : sa_cassette.microstates_active) { dC[L] = 0.0; d2C[L] = 0.0; }
            const int g = dofs[fi].g, comp = dofs[fi].comp;
            const int f_g = fam.cell_family[gen][g];
            for (int pos : positions) {
                const int    K   = sa_cassette.K_indices[pos];
                if (fam.family(K) != f_g) continue;
                const double w_K = sa_cassette.K_weights[pos];
                sa_cassette.compute_weight_derivs(gen, K, g, comp, fons, dC_K, d2C_K);
                for (int L : sa_cassette.config_dep(K).microstate_writes) {
                    dC[L]  += w_K * dC_K[L];
                    d2C[L] += w_K * d2C_K[L];
                }
            }
        }
        return WeightDerivs{dC_all.data(), d2C_all.data(), n_fon, stride, ++sweep_generation()};
    }

    /// g_fon[i] = sum_L wd.dC_row(i)[L] * E_L[L]
    static std::vector<double> fon_gradient_from(const WeightDerivs& wd,
                                                 const studio::Cassette& sa_cassette,
                                                 const std::vector<double>& E_L) {
        std::vector<double> g_fon(wd.n_fon, 0.0);
        for (int fi = 0; fi < wd.n_fon; ++fi) {
            const double* dC_acc = wd.dC_row(fi);
            double acc = 0.0;
            for (int L : sa_cassette.microstates_active)
                acc += dC_acc[L] * E_L[L];
            g_fon[fi] = acc;
        }
        return g_fon;
    }

    static std::vector<double> compute_fon_gradient(int s, int gen,
                                                    const studio::Cassette& sa_cassette,
                                                    const studio::FONSnapshot& fons,
                                                    const std::vector<double>& E_L) {
        return fon_gradient_from(
            accumulate_weight_derivs(s, gen, sa_cassette.geminals_active(s, gen), sa_cassette, fons), sa_cassette,
            E_L);
    }

    /// H_ff over the free FON DOFs of the cells `cells` of generation gen (the sweep wd took
    /// over them), n_fon x n_fon row-major.
    /// H[i,i]        = sum_L wd.d2C_row(i)[L] * E_L[L]
    /// H[i,j] (i!=j) = sum_K w_K * sum_L (d2C^K / dx_i dx_j) * E_L[L]
    ///   via sa_cassette.compute_mixed_weight_derivs(K, gen, ...). K runs over the configs
    ///   of run sector s whose family holds both cells; cells of two families couple through none.
    static std::vector<double> fon_hessian_from(const WeightDerivs& wd, int s, int gen,
                                                const std::vector<int>& cells,
                                                const studio::Cassette& sa_cassette,
                                                const studio::FONSnapshot& fons,
                                                const std::vector<double>& E_L) {
        const studio::FonFamilies& fam = sa_cassette.fon_families(s);
        const auto dofs       = fon_dofs(fam, gen, cells);
        const auto& positions = sa_cassette.sector_config_positions(s);
        const int n_fon   = wd.n_fon;
        const int n_micro = static_cast<int>(E_L.size());

        thread_local std::vector<double> d2C_mix;
        if (static_cast<int>(d2C_mix.size()) < n_micro) d2C_mix.resize(n_micro);

        std::vector<double> H_ff(n_fon * n_fon, 0.0);
        for (int fi = 0; fi < n_fon; ++fi) {
            const double* d2C_acc = wd.d2C_row(fi);
            double acc = 0.0;
            for (int L : sa_cassette.microstates_active)
                acc += d2C_acc[L] * E_L[L];
            H_ff[fi * n_fon + fi] = acc;
        }

        for (int fi = 0; fi < n_fon; ++fi) {
            const int g_i = dofs[fi].g, c_i = dofs[fi].comp;
            const int f_i = fam.cell_family[gen][g_i];
            for (int fj = fi + 1; fj < n_fon; ++fj) {
                const int g_j = dofs[fj].g, c_j = dofs[fj].comp;
                if (fam.cell_family[gen][g_j] != f_i) continue;
                double acc = 0.0;
                for (int pos : positions) {
                    const int    K   = sa_cassette.K_indices[pos];
                    if (fam.family(K) != f_i) continue;
                    const double w_K = sa_cassette.K_weights[pos];
                    sa_cassette.compute_mixed_weight_derivs(K, gen, g_i, c_i, gen, g_j, c_j, fons,
                                                            d2C_mix);
                    for (int L : sa_cassette.config_dep(K).microstate_writes)
                        acc += w_K * d2C_mix[L] * E_L[L];
                }
                H_ff[fi * n_fon + fj] = acc;
                H_ff[fj * n_fon + fi] = acc;
            }
        }
        return H_ff;
    }

    static std::vector<double> compute_fon_hessian(int s, int gen,
                                                   const studio::Cassette& sa_cassette,
                                                   const studio::FONSnapshot& fons,
                                                   const std::vector<double>& E_L) {
        const std::vector<int>& cells = sa_cassette.geminals_active(s, gen);
        return fon_hessian_from(accumulate_weight_derivs(s, gen, cells, sa_cassette, fons), s, gen, cells,
                                sa_cassette, fons, E_L);
    }
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_GRADIENT_ENGINE_H
