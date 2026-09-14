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

#include <cstdint>
#include <vector>

namespace psi {
namespace reks {
namespace studio {

/// SA = SCF ensemble (diagonal H[K,K] only); SI = state-interaction pool (off-diagonal H[K_i,K_j]).
enum class CassetteRole { SA, SI };

struct Cassette {
    /// Run sector ordinal this cassette belongs to: index into the run's
    /// declared sector list.
    int                        run_sector = 0;

    /// Cap on states presented for this pool (print + psivars); 0 = no cap.
    int                        report_states = 0;

    std::vector<int>           K_indices;     ///< Global catalog config indices (K) this pool covers
    std::vector<double>        K_weights;     ///< SCF ensemble weights, parallel to K_indices; empty for an SI pool

    /// Dependency union of microstates over K_indices (global L); extra
    /// determinants, if any, are appended at the tail.
    std::vector<int>           microstates_active;
    /// Active geminal slots per FON generation, unioned over the WHOLE pool:
    /// geminals_active_pool_[gen] are the slots any config varies in generation
    /// gen (gen=0 n, 1 m, 2 u, ...). Only [0, n_generations()) are populated.
    /// The aggregate view; per-sector slots live in sector_gem_active_.
    std::array<std::vector<int>, kMaxGen>  geminals_active_pool_;
    /// Free-variable FON DOFs per generation, over the WHOLE pool so that they
    /// pair with geminals_active_pool_: for each geminal slot g in that list, the
    /// comps [0, width(g)-1) ascending. Length = sum_g (width(g)-1). A geminal of
    /// width w carries w - 1 free occupations, the last fixed by sum_j n[j] = 2.
    std::array<std::vector<FonDof>, kMaxGen>  fon_dofs;
    /// Orbital count (width) of each global geminal slot; generation-independent,
    /// length n_geminals().
    std::vector<int>           geminal_widths;
    /// Tile-palette rows (into tile()) this pool's off-diagonal pairs read;
    /// empty for the SA ensemble.
    std::vector<int>           tiles_active;

    std::vector<std::int8_t>   active_L;               ///< global-L -> is-active in this pool; size n_total_microstates
    std::vector<double>        w_configs;             ///< SCF weight of config K, size n_configs; taken from K_weights for an SA pool, zero for an SI pool

    /// Runtime SA-only extra determinants: occupation records and constant
    /// weights for global L in [n_catalog_microstates, n_total_microstates).
    /// Empty for SI pools and for the default SA pool.
    std::vector<Microstate>    extra_microstates;
    std::vector<double>        extra_weights;

    /// Per-run-sector partition of the pool's configs: sector_config_pos[s] holds
    /// the positions into K_indices/K_weights whose config belongs to run sector s.
    /// Installed via install_sector_partition; a declared sector may hold no positions.
    std::vector<std::vector<int>>  sector_config_pos;

    /// Per-run-sector active geminal slots: sector_gem_active_[s][gen] are the
    /// slots sector s's configs vary in generation gen. Empty for a declared
    /// sector with no SA configs. Installed via install_sector_partition.
    std::vector<std::array<std::vector<int>, kMaxGen>>  sector_gem_active_;

    /// max over declared sectors of n_generations; -1 = read the catalog's
    /// active-sector count instead.
    int  n_generations_agg_ = -1;

    /// Global config id -> position in K_indices, over the span the ids cover:
    /// local_of_[K - K_lo_], -1 for a config outside this cassette. Built in
    /// make_cassette.
    int                K_lo_ = 0;
    std::vector<int>   local_of_;

    /// Position of global config K in K_indices, -1 when K is not in this cassette.
    int local_index(int K) const {
        const int off = K - K_lo_;
        if (off < 0 || off >= static_cast<int>(local_of_.size())) return -1;
        return local_of_[off];
    }

    /// C_L[L] = weight of microstate L in config K, as a function of fons.
    /// Defined on config_microstate_writes(K); entries outside that window keep
    /// whatever the buffer held. The buffer grows to the catalog microstate count
    /// if it is shorter. A null fon_cache evaluates each FON factor directly.
    void compute_C_L(int K, const FONSnapshot& fons,
                     std::vector<double>& C_L,
                     const double* fon_cache = nullptr) const;
    /// dC_L/dx and d2C_L/dx^2 for the FON DOF (gen, g, comp): x = n_comp of geminal
    /// g, taken along the constraint n_{width-1} = 2 - sum_{c < width-1} n_c.
    /// Same output window and sizing rule as compute_C_L.
    void compute_weight_derivs(int gen, int K, int g, int comp, const FONSnapshot& fons,
                               std::vector<double>& dC,
                               std::vector<double>& d2C) const;
    /// d2C_L/(dx_i dx_j) for the two FON DOFs (gen, g_i, c_i), (gen, g_j, c_j);
    /// zero-filled when they are the same DOF (g_i == g_j and c_i == c_j).
    /// Same output window and sizing rule as compute_C_L.
    void compute_mixed_weight_derivs(int gen, int K, int g_i, int c_i, int g_j, int c_j,
                                     const FONSnapshot& fons,
                                     std::vector<double>& d2C_mixed) const;

    /// SI per-pair formulas. Valid for any (K_i, K_j).
    double compute_S_overlap(int K_i, int K_j, const FONSnapshot& fons) const;
    /// Ordered SIGNED transition-RDM block gamma^{K_i,K_j}_{p,q} (no
    /// symmetrization; gamma^{K_j,K_i} is its transpose). Off-diagonal pairs
    /// only: K_i == K_j zero-fills (the diagonal density is the weight path).
    void   compute_RDM_block_signed(int K_i, int K_j, const FONSnapshot& fons,
                                    double* block_out, int N_active) const;

    /// Shared determinants, held by determinant: row d spans
    /// [shared_det_row_ptr()[d], shared_det_row_ptr()[d+1]) of shared_det_holder, and a
    /// holder names the config expanding over d together with the term carrying its
    /// coefficient c_{config,D}. The config pairs of the derivative-coupling channel are
    /// the holder pairs of one row.
    int                    n_shared_det_rows()  const;   ///< determinants, one CSR row each
    const int*             shared_det_row_ptr() const;
    const SharedDetHolder* shared_det_holder()  const;

    /// Value and FON derivative of one holder's coefficient:
    ///   value = c_{config,D}(fons),  deriv = dc_{config,D}/dx,  x the FON DOF
    /// (gen, g, comp), over the shared-det term the holder names.
    void eval_shared_det_coeff_jet(int term, const FONSnapshot& fons,
                                   int gen, int g, int comp, double& value, double& deriv) const;

    /// Diagonal H[K,K] dependencies of config K: the microstate-write indices
    /// (global L) and, via config_dep, also the per-generation geminal-read slots.
    /// Both views point into the mapped blob (process lifetime).
    IntSpan       config_microstate_writes(int K) const;
    ConfigDepView config_dep(int K) const;
    /// Catalog record for L < n_catalog_microstates, runtime extra determinant beyond.
    const Microstate&       microstate(int L) const;
    const LagrangianPair&   lagrangian_pair(int p) const;
    std::vector<LagrangianPair> lagrangian_pairs_view() const;
    /// Geminal templates: one table shared across all FON generations (geometry
    /// is generation-independent). Length n_geminals().
    const GeminalTemplate*  geminal_templates() const;

    /// Catalog dimensions. n_catalog_microstates sizes global-L bookkeeping
    /// buffers; it is a sizing dimension, not a work-loop bound.
    int n_catalog_microstates() const;
    int n_active_orbitals()     const;
    int n_geminals()            const;   ///< total geminal slots in the catalog, generation-independent
    int n_generations()         const;   ///< FON generations = active pairs = M/2
    int n_lagrangian_pairs()    const;
    int n_configs()             const;
    int n_electrons()           const;
    /// Widest geminal of the catalog, from the templates.
    int n_orbitals_per_geminal() const;

    /// Off-diagonal SI-Hamiltonian coupling tables: pair coupling records and the
    /// FON-factor pools they reference. Mapped blob root for offset resolution.
    const uint8_t* base() const { return catalog_.base; }

    /// Partner key of every pair, in CSR order; pair p of row K lies in
    /// [pair_row_ptr()[K], pair_row_ptr()[K+1]), with K_j ascending inside a row.
    const int*                    pair_key_j()   const { return catalog_.pair_key_j(); }
    const int*                    pair_row_ptr() const { return catalog_.pair_row_ptr(); }
    /// Join pair p to its palette row; the counts and the damping flag live there.
    coupling::PairRef pair_ref(long long p) const { return catalog_.pair_ref(p); }
    /// Value channels of pair p, decoded from the blob into `scratch`; the spans stay
    /// valid until the next call on the same scratch.
    coupling::PairValues pair_values(long long p, std::vector<int>& scratch) const {
        return catalog_.pair_values(p, scratch);
    }
    /// factor_ref()[k] and fon_value_ref()[k] are row ids into factor()/fon_value().
    /// factor, fon_value and fon_value_ref number rows over the whole catalog;
    /// factor_ref() alone rebases to the catalog's bound sector.
    const OccupationFactor*       factor() const;
    int                           n_factor() const;
    const int*                    factor_ref() const { return catalog_.factor_ref(catalog_.base); }
    const FonValue* fon_value()     const { return catalog_.fon_value(catalog_.base); }
    const int*      fon_value_ref() const { return catalog_.fon_value_ref(catalog_.base); }

    /// Per-channel DISTINCT-row pools, nullptr when the variant has no terms of that
    /// channel. The three- and four-orbital channels are column-decomposed into index
    /// and value pools joined by a per-row selector.
    const coupling::ThreeOrbIndex* threeorb_index() const { return catalog_.threeorb_index(catalog_.base); }
    const coupling::ValueRow*      threeorb_value() const { return catalog_.threeorb_value(catalog_.base); }
    const coupling::FourOrbIndex*  fourorb_index()  const { return catalog_.fourorb_index(catalog_.base); }
    const coupling::ValueRow*      fourorb_value()  const { return catalog_.fourorb_value(catalog_.base); }
    const coupling::OneOrbRow*     oneorb_row()     const { return catalog_.oneorb_row(catalog_.base); }
    const coupling::ValueRow*      msenergy_value() const { return catalog_.msenergy_value(catalog_.base); }
    const coupling::ValueRow*      overlap_value()  const { return catalog_.overlap_value(catalog_.base); }
    /// Coefficient palette, numbered over the whole catalog (not per-channel).
    const Coeff*                   coeff_palette()  const { return catalog_.coeff_palette(catalog_.base); }

    /// Ordered (signed) transition-RDM block index, CSR over key_i: row K spans
    /// [gamma_row_ptr()[K], gamma_row_ptr()[K+1]) with key_j ascending inside it.
    /// Blocks absent from it are identically zero, in both the ordered and the
    /// symmetric reading.
    const GammaBlock* gamma_block()   const { return catalog_.gamma_block(catalog_.base); }
    const int*        gamma_row_ptr() const { return catalog_.gamma_row_ptr(catalog_.base); }
    /// Evaluate one gamma block's cells into positions p*N_active + q and the
    /// p != q mirrors; `out` must hold 2 * cell_n. Returns how many were written.
    /// A null fon_cache evaluates each FON factor directly.
    int compute_RDM_cells(int cell_off, int cell_n, const FONSnapshot& fons, int N_active,
                          RdmCell* out, const double* fon_cache = nullptr) const;
    /// Number of distinct positions compute_RDM_cells writes for the same window,
    /// without evaluating a term. `seen` is N_active^2 scratch, zero on entry and on return.
    int count_RDM_cells(int cell_off, int cell_n, int N_active, unsigned char* seen) const;

    int sector() const { return run_sector; }

    /// Whole-pool active geminals of generation gen (aggregate over sectors).
    const std::vector<int>& geminals_active_gen(int gen) const {
        return geminals_active_pool_[gen];
    }
    /// Active geminals of run sector s in generation gen (per-sector view).
    const std::vector<int>& geminals_active(int s, int gen) const {
        return sector_gem_active_[s][gen];
    }
    /// n_active_geminals = sum_gen |geminals_active[gen]|: slot count, equal to the
    /// FON DOF count only where every width(g) == 2.
    int n_active_geminals() const {
        int total = 0;
        for (int gen = 0; gen < n_generations(); ++gen)
            total += static_cast<int>(geminals_active_pool_[gen].size());
        return total;
    }
    const std::vector<FonDof>& fon_dofs_gen(int gen) const { return fon_dofs[gen]; }
    int n_fon_dofs(int gen) const { return static_cast<int>(fon_dofs[gen].size()); }
    int geminal_width(int g) const { return geminal_widths[g]; }
    const int* geminal_widths_ptr() const { return geminal_widths.data(); }
    /// Active-orbital indices of geminal slot g: its window in the geminal_orbitals pool.
    IntSpan geminal_orbital_span(int g) const {
        const GeminalTemplate& t = catalog_.geminal_templates(catalog_.base)[g];
        return IntSpan{ catalog_.geminal_orbitals(catalog_.base) + t.orb_off, t.orb_n };
    }
    int geminal_orbital(int g, int j) const { return geminal_orbital_span(g)[j]; }

    /// Install the multi-sector partition: positions[s] = positions into K_indices
    /// belonging to run sector s (empty allowed); n_gen_per_sector[s] = that
    /// sector's generation count. Rebuilds the per-sector active-geminal tables;
    /// the whole-pool aggregate is untouched.
    void install_sector_partition(std::vector<std::vector<int>> positions,
                                  const std::vector<int>&      n_gen_per_sector);

    /// Row i of the active MO-ERI tile palette, the (r, s) a tiles_active entry names.
    const Tile&       tile(int i)          const;

    /// Display label of config K; nullptr if K is out of range.
    const char*       config_label(int K) const;

    /// Wavefunction definition string of config K; nullptr if K is out of range.
    const char*       config_definition(int K) const;

    /// Config index for a display name (case-insensitive); throws if absent.
    int               config_index_by_name(const std::string& name) const;

    /// The active-microstate work list (global L): catalog dependency union then
    /// the extra determinants at the tail.
    const std::vector<int>& microstates()  const { return microstates_active; }
    int                     n_microstates_active() const {
        return static_cast<int>(microstates_active.size());
    }
    bool active(int L) const { return active_L[L] != 0; }

    /// n_total_microstates = n_catalog_microstates() + n_extra_microstates(),
    /// the calculation's global-L extent (catalog + runtime extra).
    int n_extra_microstates() const {
        return static_cast<int>(extra_microstates.size());
    }
    int n_total_microstates() const {
        return n_catalog_microstates() + n_extra_microstates();
    }

    /// Declared run-sector count of this pool (1 at construction;
    /// install_sector_partition may install more).
    int n_sectors() const { return static_cast<int>(sector_config_pos.size()); }
    /// Positions into K_indices/K_weights whose config belongs to run sector s.
    const std::vector<int>& sector_config_positions(int s) const {
        return sector_config_pos[s];
    }

   private:
    Catalog catalog_{};

    friend Cassette make_cassette(Catalog, std::vector<int>, std::vector<double>,
                                  CassetteRole, std::vector<Microstate>,
                                  std::vector<double>);
};

/// Builds a Cassette over K_indices from catalog: derives microstates_active,
/// geminals_active_pool_ and tiles_active as the dependency union of every K in
/// K_indices. SA role unions each config's diagonal H[K,K] dependencies; SI role
/// adds every pairwise off-diagonal H[K_i,K_j] dependency. K_weights is parallel
/// to K_indices and empty for an SI pool; extra_microstates/extra_weights append
/// runtime SA-only determinants beyond the catalog (empty for SI pools).
Cassette make_cassette(Catalog                 catalog,
                       std::vector<int>          K_indices,
                       std::vector<double>       K_weights,
                       CassetteRole              role,
                       std::vector<Microstate>   extra_microstates = {},
                       std::vector<double>       extra_weights     = {});

/// Run-wide active set. Indices are GLOBAL catalog L; no remap.
///
///   sa_active          = sa_cassette.microstates_active
///   si_sa_active       = sort_unique(sa_active U_e si_cassettes[e].microstates_active)
///   referenced_bitmask = sort_unique{ alpha_bitmask(L), beta_bitmask(L)
///                                     : L in si_sa_active }       (<= 2^M)
///
/// si_sa_active is fixed at construction.
struct CallSheet {
    std::vector<int>  sa_active;
    std::vector<int>  si_sa_active;
    std::vector<int>  referenced_bitmask;
    /// sa_referenced_bitmask: bitmask patterns over sa_active;
    /// si_only_bitmask = referenced_bitmask \ sa_referenced_bitmask.
    std::vector<int>  sa_referenced_bitmask;
    std::vector<int>  si_only_bitmask;
    /// Active-orbital ERI pairs: union over SI cassettes, canonical k<=l, sorted-unique.
    std::vector<std::pair<int,int>>  eri_pairs;
};

/// Builds the CallSheet. Pure: depends only on its arguments, does not mutate them.
CallSheet build_call_sheet(const Cassette&              sa_cassette,
                       const std::vector<Cassette>& si_cassettes);

}  // namespace studio
}  // namespace reks
}  // namespace psi
