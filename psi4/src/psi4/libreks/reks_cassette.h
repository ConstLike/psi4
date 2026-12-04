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
#include <memory>
#include <vector>

namespace psi {
namespace reks {
namespace studio {

/// SA = SCF ensemble (diagonal H[K,K] only); SI = state-interaction pool (off-diagonal H[K_i,K_j]).
enum class CassetteRole { SA, SI };

/// Zero-order source of the H_eff correction of an SI cassette (SI_REKS_DH_SOURCE): Scalar, H0_PP = E_PPS P, the
/// correction D is added to H_SI before the SI solve; Spectral, H0_PP = sum_m E_m |m><m| over the SI roots, the
/// correction Delta acts on the window of the lowest heff_roots roots after the SI solve.
enum class HeffSource { Scalar, Spectral };

struct Cassette {
    /// Run sector ordinal this cassette belongs to: index into the run's
    /// declared sector list.
    int                        run_sector = 0;

    /// SI states whose properties are stored on the wavefunction; -1 = all, 0 = none.
    int                        store_states = -1;

    /// H_eff source of the cassette (SI_REKS_DH_SOURCE) and, for Spectral, the window size k (SI_REKS_DH_ROOTS;
    /// -1 = every root: every physical root on the direct path, kDavidsonAllRoots on the Davidson path).
    HeffSource                 heff_source = HeffSource::Scalar;
    int                        heff_roots = 0;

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
    /// Geminals of geminals_active_pool_[0] that belong to the lowest pairing scheme present; ascending.
    std::vector<int>           scf_pairs_;
    /// The lowest pairing scheme of geminals_active_pool_[0] (0 for a pool without a geminal).
    int                        scf_scheme_ = 0;
    /// Orbital count (width) of each global geminal slot; generation-independent,
    /// length n_geminals().
    std::vector<int>           geminal_widths;
    /// Unit kind of each global geminal slot: 1 = hole geminal (2K-2 electrons on K
    /// orbitals, FON variable h = 2 - n), 0 = electron geminal; length n_geminals().
    std::vector<std::int8_t>   geminal_hole;
    /// Tile-palette rows (into tile()) this pool's off-diagonal pairs read;
    /// empty for the SA ensemble.
    std::vector<int>           tiles_active;
    /// SI pool of a dressed shelf: some config holds C entries of its file's dressing record (dH != 0 possible).
    bool                       has_dressing = false;

    std::vector<std::int8_t>   active_L;              ///< global-L -> is-active in this pool; size n_total_microstates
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
    /// local_of_[K - K_lo_], -1 for a config outside this cassette.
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
    /// d2C_L/(dx_i dx_j) for the two FON DOFs (gen_i, g_i, c_i), (gen_j, g_j, c_j),
    /// of the same or of different generations; zero-filled when they are the
    /// same DOF. Same output window and sizing rule as compute_C_L.
    void compute_mixed_weight_derivs(int K, int gen_i, int g_i, int c_i,
                                     int gen_j, int g_j, int c_j,
                                     const FONSnapshot& fons,
                                     std::vector<double>& d2C_mixed) const;
    /// P(margin) = fixed + per_log |ln margin| of the WeightDepth over the weight terms of K_indices:
    /// |fl(C_L(K)) - C_L(K)| <= P u |C_L(K)| for K in K_indices at occupations >= margin.
    double weight_rounding_depth(double margin) const;

    /// Shared determinants of the cassette's sector, held by determinant (see SharedDets):
    /// a holder names the config expanding over d (run K) together with the term carrying
    /// its coefficient c_{config,D}. The config pairs of the derivative-coupling channel
    /// are the holder pairs of one row.
    SharedDets shared_dets() const;

    /// Value and FON derivative of one holder's coefficient:
    ///   value = c_{config,D}(fons),  deriv = dc_{config,D}/dx,  x the FON DOF
    /// (gen, g, comp), over the shared-det term the holder names.
    void eval_shared_det_coeff_jet(int64_t term, const FONSnapshot& fons,
                                   int gen, int g, int comp, double& value, double& deriv) const;

    /// Diagonal H[K,K] dependencies of config K: the microstate-write indices
    /// (run L) and, via config_dep, also the per-generation geminal-read slots.
    /// Both views stay valid for the cassette's lifetime (mapped blob, or the cassette's
    /// run-L copy of the writes of a sector-file config).
    IntSpan       config_microstate_writes(int K) const;
    ConfigDepView config_dep(int K) const;
    /// Overlap_value rows of the diagonal overlap of config K, ids local to K's sector:
    ///   S_KK = coupling::eval_pair_S(config_overlap_rows(K), coupling_pools(), fons).
    /// K must be a config of the cassette; never empty; valid for the cassette's lifetime.
    I64Span       config_overlap_rows(int K) const;
    /// Catalog record for L < n_catalog_microstates, runtime extra determinant beyond.
    const Microstate&       microstate(int L) const;
    /// Lagrangian pairs (orb_from, orb_to) of the units of the SCF scheme (scf_scheme): the
    /// geminal templates, then the doublet as one unit.
    std::vector<LagrangianPair> lagrangian_pairs() const;
    /// Geminal templates: one table shared across all FON generations (geometry
    /// is generation-independent). Length n_geminals().
    const GeminalTemplate*  geminal_templates() const;

    /// Catalog dimensions. n_catalog_microstates sizes global-L bookkeeping
    /// buffers; it is a sizing dimension, not a work-loop bound.
    int n_catalog_microstates() const;
    int n_active_orbitals()     const;
    int n_geminals()            const;   ///< total geminal slots in the catalog, generation-independent
    int n_generations()         const;   ///< FON generations of the catalog sector
    int n_configs()             const;
    int n_electrons()           const;
    /// Widest geminal of the catalog, from the templates.
    int n_orbitals_per_geminal() const;
    /// True when geminal slot g is a hole geminal; its FON variable is h = 2 - n.
    bool   is_hole(int g) const { return geminal_hole[g] != 0; }
    /// Orbital occupation n of FON variable fon of geminal g: fon for an electron
    /// geminal, 2 - fon for a hole geminal.
    double occupation(int g, double fon) const { return is_hole(g) ? 2.0 - fon : fon; }
    /// First slot k0 of the strongest pair (k0, k0+1) of geminal g: w-2 for a hole
    /// geminal, 0 otherwise.
    int strongest_pair_slot(int g) const { return is_hole(g) ? geminal_width(g) - 2 : 0; }
    /// fon_channel_name of the FON variable of geminal g (h for a gen-0 hole geminal).
    std::string fon_channel(int gen, int g, int run_sector, int scheme = -1) const;
    /// Doublet unit of pairing scheme s (the SOMO: width 1), nullptr when the scheme has none.
    const DoubletTemplate* doublet(int scheme) const;
    /// Window slot of the aufbau placement of the doublet of pairing scheme s: orb_n - 1
    /// for a hole doublet (the hole on the last orbital), 0 otherwise.
    int doublet_aufbau_slot(int scheme) const;
    /// Active-orbital indices of the doublet unit of pairing scheme s; empty when none.
    IntSpan doublet_orbitals(int scheme) const;

    /// CatalogFile::prefetch of `need` for the cassette's configs, once per shelf sector
    /// they lie in. Called where no reader of the catalog is active.
    void prefetch(CatalogFile::Need need) const;

    // The accessors below read the pools of the cassette's one sector and throw when its
    // configs span several sectors.

    /// The catalog bound to the cassette's sector.
    const Catalog& sector_catalog() const;

    /// Cursor over the sector's pair rows (see PairRowCursor): row K holds the pairs
    /// (K, K_j), K_j ascending, each decoded with the window groups `what` names.
    PairRowCursor pair_cursor(unsigned what) const;
    /// fon_value_ref()[k] are row ids into fon_value(); factor, fon_value and
    /// fon_value_ref number rows over the sector's whole file.
    const OccupationFactor* factor()        const;
    int                     n_factor()      const;
    const FonValue*         fon_value()     const;
    const int*              fon_value_ref() const;

    /// Coupling tables of the sector: factor selector and windows, per-channel value
    /// and index pools, coefficient palette.
    coupling::CouplingPools coupling_pools() const;

    /// File microstate id -> run L of the sector's file, null when the file numbers its
    /// microstates as the run does; the pair windows' microstate ids are file ids.
    const int* file_l_run() const;
    /// Microstates of the sector's file: the extent of the file ids.
    int        file_n_microstates() const;

    /// Ordered (signed) transition-RDM block index, CSR over key_i (see GammaBlocks).
    /// Blocks absent from it are identically zero, in both the ordered and the
    /// symmetric reading.
    GammaBlocks gamma_blocks() const;
    /// Spin-density block index Qt^{K_i,K_j} (per unit M_S, diagonal blocks included), same
    /// layout and cell pools as gamma_blocks(); empty for a 2S = 0 sector.
    GammaBlocks spin_gamma_blocks() const;
    /// Evaluate one gamma block's cells, gamma^{K_i,K_j}_{p,q} = <K_i|E_pq|K_j>, into
    /// positions p*N_active + q (transpose=false, the row K_i) or q*N_active + p
    /// (transpose=true, the partner row K_j holding the transposed block); `out` must
    /// hold cell_n. Returns how many were written. A null fon_cache evaluates each FON
    /// factor directly.
    int compute_RDM_cells(int64_t cell_off, int cell_n, const FONSnapshot& fons, int N_active,
                          bool transpose, RdmCell* out, const double* fon_cache = nullptr) const;
    /// Number of distinct positions compute_RDM_cells writes for the same window (either
    /// direction), without evaluating a term. `seen` is N_active^2 scratch, zero on entry
    /// and on return.
    int count_RDM_cells(int64_t cell_off, int cell_n, int N_active, unsigned char* seen) const;

    int sector() const { return run_sector; }

    /// Whole-pool active geminals of generation gen (aggregate over sectors).
    const std::vector<int>& geminals_active_gen(int gen) const {
        return geminals_active_pool_[gen];
    }
    /// Whole-pool generation-0 geminals of the lowest pairing scheme present in the pool, ascending.
    const std::vector<int>& scf_pairs() const { return scf_pairs_; }
    /// Pairing scheme of scf_pairs (0 for a pool without a geminal).
    int scf_scheme() const { return scf_scheme_; }
    /// Active geminals of run sector s in generation gen (per-sector view).
    const std::vector<int>& geminals_active(int s, int gen) const {
        return sector_gem_active_[s][gen];
    }
    int geminal_width(int g) const { return geminal_widths[g]; }
    /// Active-orbital indices of geminal slot g: its window in the geminal_orbitals pool.
    IntSpan geminal_orbital_span(int g) const {
        const GeminalTemplate& t = catalog_.geminal_templates()[g];
        return IntSpan{ catalog_.geminal_orbitals() + t.orb_off, t.orb_n };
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

    /// The active-microstate work list (global L): catalog dependency union then
    /// the extra determinants at the tail.
    const std::vector<int>& microstates()  const { return microstates_active; }
    bool active(int L) const { return active_L[L] != 0; }

    /// Global-L extent: n_total_microstates = n_catalog_microstates() + n_extra_microstates().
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
    /// A config of the cassette resolved once: its file (index into the shelf's files and
    /// file_pools_), its weight cell and its dependency closure, microstate writes in run L.
    /// overlap_rows: its diagonal overlap ids, set for the configs of records_.
    struct ConfigRecord {
        int               file   = 0;
        const WeightCell* weight = nullptr;
        ConfigDepView     dep;
        I64Span           overlap_rows;
    };

    /// Record of config K resolved from the catalog.
    static ConfigRecord resolve_record_(const Catalog& cat, int K);
    /// Record of config K: the stored one for a config of the cassette, else
    /// resolve_record_.
    ConfigRecord record_(int K) const;
    /// Throws unless the cassette's configs lie in one sector; `what` names the caller.
    void require_one_sector_(const char* what) const;

    /// Bound to the configs' sector when they lie in one.
    Catalog catalog_{};
    /// Shelf sector of every config, -1 when they span several.
    int sector_span_ = -1;
    /// Parallel to K_indices.
    std::vector<ConfigRecord> records_;
    /// Run-L microstate writes of the records whose file numbers microstates its own way.
    std::shared_ptr<const std::vector<int>> writes_run_;
    /// Diagonal overlap ids of the records, back to back.
    std::shared_ptr<const std::vector<int64_t>> overlap_rows_;
    struct MissCache;
    std::shared_ptr<MissCache> miss_;
    /// Block-evaluator pools of every shelf file.
    std::vector<BlockPools> file_pools_;
    /// WeightDepth over the weight terms of the records.
    WeightDepth weight_depth_;

    friend Cassette make_cassette(Catalog, std::vector<int>, std::vector<double>,
                                  CassetteRole, std::vector<Microstate>,
                                  std::vector<double>);
};

/// Builds a Cassette over K_indices (run K) from catalog: derives microstates_active,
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

/// A run-L array read in the microstate ids of a one-sector cassette's file: the run
/// array itself when the file numbers microstates as the run does, else a copy gathered
/// once, v[l] = run[l_run[l]], l < file_n_microstates().
template <class T>
class FileLView {
  public:
    FileLView(const Cassette& cassette, const std::vector<T>& run) {
        const int* l_run = cassette.file_l_run();
        if (l_run == nullptr) {
            p_ = run.data();
            return;
        }
        own_.resize(static_cast<size_t>(cassette.file_n_microstates()));
        for (size_t l = 0; l < own_.size(); ++l) own_[l] = run[l_run[l]];
        p_ = own_.data();
    }
    FileLView(const FileLView&) = delete;
    FileLView& operator=(const FileLView&) = delete;
    const T* data() const { return p_; }

  private:
    std::vector<T> own_;
    const T*       p_ = nullptr;
};

/// Run-wide active set. Indices are GLOBAL catalog L; no remap.
///
///   sa_active             = sa_cassette.microstates_active
///   sa_referenced_bitmask = sort_unique{ alpha_bitmask(L), beta_bitmask(L)
///                                        : L in sa_active }                 (<= 2^M)
///   si_only_bitmask       = the same set over sa_active U_e si_cassettes[e]
///                           .microstates_active, minus sa_referenced_bitmask
struct CallSheet {
    std::vector<int>  sa_active;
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
