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

#include "reks_layout_hash.h"  // generated: REKS_COEFF_BITS, REKS_FON_N_BITS, REKS_FON_OFF_BITS

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace psi {
namespace reks {
namespace studio {

struct Cassette;

/// Runtime bound on FON generations (openness orders): n, m, u, v, w, x, y, z; covers
/// REKS up to (16,16). Not an ABI constant: the blob sizes its records by its own
/// n_generations, and the loader rejects a catalog that exceeds this bound.
inline constexpr int kMaxGen = 8;

/// Orbitals one geminal's 2 electrons may span; caps every catalog geminal width.
inline constexpr int kMaxGemOrb = 8;

struct GeminalFON {
    /// n[i] = occupation of the geminal's i-th orbital in GeminalTemplate window order
    /// (not the global active index); sum_i n[i] = 2, tail beyond width is 0.
    std::array<double, kMaxGemOrb> n{};
    /// Width-2 geminals only: the tail is left untouched, so sum_i n[i] = 2 breaks for width > 2.
    void set_pair(double x) { n[0] = x; n[1] = 2.0 - x; }
};

/// One FON free variable: occupation comp in [0, width(g)-1) of geminal slot g. The
/// dependent occupation n_{width-1} = 2 - sum of free vars is not a DOF.
struct FonDof { int g; int comp; };

struct FONSnapshot {
    /// Generation-indexed FON storage: layers[gen][g] is the FON of geminal slot
    /// g in generation gen (gen = openness order: 0=n PPS, 1=m OSS, 2=u DOSS, ...).
    std::array<std::vector<GeminalFON>, kMaxGen> layers;
};

/// One contiguous FON block of the joint optimizer vector, ordered lexicographically
/// by (s, gen).
struct FonBlock {
    int s;        ///< run sector ordinal
    int gen;      ///< FON generation
    int offset;   ///< block's start index in the joint vector
    int count;    ///< number of FON DOF in this block (0 if none active)
};

/// A configuration's dependency closure: (byte_offset, count) windows into int32 runs
/// written ahead of the records. The blob carries one geminal slot per generation it
/// declares; the loader widens it to kMaxGen, leaving the unused tail empty. Resolved to
/// a ConfigDepView via the blob base (see below).
struct ConfigDep {
    uint64_t microstate_off, microstate_n;         ///< microstates its weight cells write
    struct { uint64_t off, n; } geminal[kMaxGen];  ///< [gen] -> geminals they read
};

/// Non-owning view of a run of ints.
struct IntSpan {
    const int* data = nullptr;
    int        n    = 0;
    constexpr const int* begin() const noexcept { return data; }
    constexpr const int* end()   const noexcept { return data + n; }
    constexpr bool       empty() const noexcept { return n == 0; }
    constexpr int        size()  const noexcept { return n; }
    constexpr int        operator[](int i) const noexcept { return data[i]; }
};

/// Lengths of a pair's three dependency windows, read from the pair's PairShape row.
/// Widened to kMaxGen like ConfigDep.
struct PairDeps {
    uint32_t microstate_n;        ///< microstate_dep window length
    uint32_t geminal_n[kMaxGen];  ///< [gen] -> geminal_dep window length
    uint32_t tile_n;              ///< tile_dep window length
};

/// Base-resolved view of a ConfigDep record; IntSpans point into the mapped blob.
struct ConfigDepView {
    IntSpan microstate_writes;
    IntSpan geminal_reads[kMaxGen];
};

/// Decoded view of a PairDeps record; IntSpans point into the scratch buffer
/// decode_pair_deps was given, valid until its next call on that buffer.
struct PairDepsView {
    IntSpan microstate_dep;          ///< microstate indices L whose F_MO[L] is read
    IntSpan geminal_dep[kMaxGen];    ///< [gen] -> slots read; index == FON generation
    IntSpan tile_dep;                ///< tile_palette rows its four-orbital couplings read
};

inline ConfigDepView resolve_config_dep(const uint8_t* base, const ConfigDep& d) {
    auto span = [base](uint64_t off, uint64_t n) {
        return IntSpan{ n ? reinterpret_cast<const int*>(base + off) : nullptr,
                        static_cast<int>(n) };
    };
    ConfigDepView v;
    v.microstate_writes = span(d.microstate_off, d.microstate_n);
    for (int g = 0; g < kMaxGen; ++g) v.geminal_reads[g] = span(d.geminal[g].off, d.geminal[g].n);
    return v;
}

/// Runtime bound on active orbitals; covers REKS up to (12,12). Not an ABI constant:
/// the blob stores n_active_orbitals occupations per string, and the loader rejects
/// a catalog that exceeds this bound.
inline constexpr int kMaxActiveOrb = 12;

/// One decoded Slater microstate over the active space: alpha[i]/beta[i] in {0,1}
/// is the occupation of active orbital i (i < n_active); the tail up to
/// kMaxActiveOrb is zero. Human-readable labels are derived from the occupations,
/// not stored.
struct Microstate {
    std::array<int8_t, kMaxActiveOrb> alpha{};
    std::array<int8_t, kMaxActiveOrb> beta{};
};

/// Occupation bitmask of a microstate's alpha (beta=false) or beta string:
/// sum_i occ[i] << i over the n_active active orbitals.
inline int base_density_index(const Microstate& m, int n_active, bool beta) {
    int idx = 0;
    for (int i = 0; i < n_active; ++i)
        idx += static_cast<int>(beta ? m.beta[i] : m.alpha[i]) << i;
    return idx;
}

/// Geminal g spans orb_n (its width, >= 2) active orbitals listed at
/// geminal_orbitals[orb_off .. orb_off+orb_n), orb_off an element index and not a byte
/// offset; scheme groups geminals sharing a coupling pattern (scheme 0 = canonical SCF
/// pairs).
struct GeminalTemplate {
    int scheme  = 0;
    int orb_off = 0;
    int orb_n   = 0;
};

struct LagrangianPair {
    int orb_from = 0;
    int orb_to   = 0;
};

/// One active MO-ERI tile of the run, canonical r <= s: the whole of what a pair's
/// four-orbital couplings ask of the integrals.
struct Tile {
    int r;
    int s;
};

/// A configuration's structure as numbers: type_id indexes config_types; scheme is the
/// pairing scheme its geminal product follows, -1 for the spin-projected configurations
/// (built by Gram-Schmidt from a parent, belonging to no scheme; the user token "sps"
/// selects exactly these); n_psi1 / n_psi2 count its open-shell-singlet and doubly
/// excited units.
struct ConfigMeta {
    int32_t type_id;
    int16_t scheme;
    int8_t  n_psi1;
    int8_t  n_psi2;
};

/// One spin manifold of the merged (N,M) catalog. Configs of sector b occupy the
/// global block [config_start, config_start + config_count). sa_default holds GLOBAL
/// config indices. Sectors are ordered ascending spin2; sector 0 is the lowest 2S.
///
/// Pools that grow with the config pairs are numbered per sector, from zero at
/// each sector's own first row; add the matching base_* for an absolute index.
/// Origins ascend with the sector index, and sector 0 starts every pool at 0.
struct SectorEntry {
    int      spin2;          ///< total spin as 2S for this manifold
    int      config_start;   ///< global config index of the first config in this sector
    int      config_count;   ///< number of configs in this sector
    int      n_generations;  ///< FON generations of this sector's configs
    int      n_sa_default;
    uint64_t off_sa_default;           ///< default SA pool (GLOBAL config indices)
    uint64_t base_msenergy_value;      ///< row origin in msenergy_value
    uint64_t base_threeorb_index;
    uint64_t base_threeorb_value;
    uint64_t base_threeorb_selector;   ///< ROW origin in threeorb_selector (2 ints per row)
    uint64_t base_fourorb_index;
    uint64_t base_fourorb_value;
    uint64_t base_fourorb_selector;    ///< ROW origin in fourorb_selector (2 ints per row)
    uint64_t base_oneorb_row;
    uint64_t base_overlap_value;
    uint64_t base_factor_ref;          ///< origin of the FON windows the value rows carry
};

// Value-formula IR: each element (H off-diagonal, 1-RDM cell, overlap, config weight)
// is a signed sum of terms, each coeff * product(FON factors) * optional payload.

enum FactorKind : int {
    kFactorLinear  = 0,   // * n[orbital]
    kFactorRadical = 1,   // * sqrt( prod over the window of n[orbital] )
    kFactorInterp  = 2    // * f_interp( prod over the two-orbital window of n[orbital] )
};

struct FonValue {         // one geminal read: fons.layers[generation][geminal].n[orbital]
    int generation;       // FON generation (n=0, m=1, u=2, v=3, w=4, x=5, y=6, z=7)
    int geminal;          // global geminal slot
    int orbital;          // position within the geminal, 0 .. width-1
};

/// One multiplicative factor of a FON monomial. kFactorLinear names one row of
/// fon_value_ref in value_ref (window_off = window_n = 0); kFactorRadical and
/// kFactorInterp name a window [window_off, window_off + window_n) of fon_value_ref
/// (value_ref = 0): the radicand's run, or exactly the two orbitals of the sub-pair
/// the interpolating f reads.
struct OccupationFactor {
    int kind;             // FactorKind
    int value_ref;
    int window_off;
    int window_n;
};

struct Term {            // coeff * prod(fon[fon_off .. fon_off+fon_n])
    double coeff;
    int    fon_off;      // window into the factor pool
    int    fon_n;
};

// One entry of the catalog's coefficient palette.
struct Coeff { double coeff; };

// Block / vector output: RDM (cells over (p,q)) AND weights (cells over (config, L)).
struct Cell   { int p, q; int term_off, term_n; };   // RDM: out[p*N+q]; weight: p=L, q=-1

// Interned (p, q) part of a Cell.
struct CellIndex { int p, q; };

// One weight cell per config, in config order (row index == config K).
struct WeightCell { int cell_off, cell_n; };

// A one-particle gamma block keyed (K_i, K_j); K_i is the CSR row (see Catalog::gamma_row_ptr).
struct GammaBlock { int key_j; int cell_off, cell_n; };

// One evaluated RDM cell at flat position pq = p*N + q; operator< sorts a
// block into ascending (p, q) order.
struct RdmCell {
    int    pq;
    double val;
    bool operator<(const RdmCell& o) const { return pq < o.pq; }
};

// One config that expands over shared determinant D, with the term holding its
// coefficient c_{config,D}. The determinants are the CSR rows (see
// Catalog::shared_det_row_ptr), so the config pairs of the derivative-coupling channel
// sum_D c_{K_i,D} nabla c_{K_j,D} are the holder pairs of one row. That pair set is
// neither a subset nor a superset of the 1-RDM's: a pair the Hamiltonian vanishes on
// still shares determinants, and a coupling pair need share none.
struct SharedDetHolder {
    int config;
    int term;             // row of shared_det_term
};

// The term of a shared-determinant coefficient: coeff_palette[coeff] times the FON
// monomial over [fon_off, fon_off + fon_n) of shared_det_factor, which holds
// OccupationFactor rows outright (on the global fon_value pool) rather than indices
// into the factor pool.
struct SharedDetTerm {
    int coeff;
    int fon_off, fon_n;
};

// Pools shared by every block row; diag_factor_ref is the block row selector (distinct
// from the coupling factor_ref). cell_window and term_window are CSR boundary arrays:
// window w spans [win[w], win[w+1]).
struct BlockPools {
    const CellIndex*        cell_index;
    const int*              cell_window;
    const int*              cell_ref;
    const Coeff*            coeff_palette;
    const int*              term_window;
    const int*              term_ref;
    const OccupationFactor* factor;
    const FonValue*         fon_value;
    const int*              diag_factor_ref;
    const int*              fon_value_ref;
};

// Reassemble Cell c: (p, q) from cell_index and the Term window from cell_window,
// selected by the (index id, window id) cell_ref entry.
inline Cell load_cell(const BlockPools& bp, int c) {
    const CellIndex& pq = bp.cell_index[bp.cell_ref[2 * c]];
    const int        w  = bp.cell_ref[2 * c + 1];
    return Cell{pq.p, pq.q, bp.cell_window[w], bp.cell_window[w + 1] - bp.cell_window[w]};
}

// Reassemble Term t: the coefficient from the palette and the FON window from
// term_window, selected by the (coeff id, window id) term_ref entry.
inline Term load_term(const BlockPools& bp, int t) {
    const int w = bp.term_ref[2 * t + 1];
    return Term{bp.coeff_palette[bp.term_ref[2 * t]].coeff,
                bp.term_window[w], bp.term_window[w + 1] - bp.term_window[w]};
}

// Off-diagonal H_ij = <K_i|H|K_j> coupling IR: 5-channel decomposition
// (microstate energy, three-orbital, one-orbital, four-orbital, overlap-FON).
namespace coupling {

// The value part every coupling channel shares: `word` packs the row's coefficient
// index in the palette, the length of its FON window and the window's start.
struct ValueRow { int64_t word; };

// The packed word's field layout, from reks_layout.json's value_meta via the
// generated reks_layout_hash.h: the low REKS_COEFF_BITS are the row's index into
// the coefficient palette, the next REKS_FON_N_BITS the length of its FON window,
// the next REKS_FON_OFF_BITS the window's start in factor_ref, and the sign bit stays
// clear. Every reader of a value row decodes it here; a second copy of these shifts
// anywhere else would drift silently against the generator.
static_assert(REKS_COEFF_BITS + REKS_FON_N_BITS + REKS_FON_OFF_BITS <= 63,
              "a value record's word leaves the sign bit clear");
inline constexpr int64_t kCoeffMask = (int64_t{1} << REKS_COEFF_BITS) - 1;
inline constexpr int64_t kFonNMask  = (int64_t{1} << REKS_FON_N_BITS) - 1;

inline int word_coeff_id(int64_t word) { return static_cast<int>(word & kCoeffMask); }
inline int word_fon_n(int64_t word) {
    return static_cast<int>((word >> REKS_COEFF_BITS) & kFonNMask);
}
inline int64_t word_fon_off(int64_t word) {
    return word >> (REKS_COEFF_BITS + REKS_FON_N_BITS);
}

// One decoded value row: its palette coefficient and its FON window.
struct ValTerm { double coeff; int64_t fon_off; int fon_n; };

inline ValTerm load_val(const Coeff* coeffs, int64_t word) {
    return ValTerm{coeffs[word_coeff_id(word)].coeff, word_fon_off(word), word_fon_n(word)};
}

// coeff * prod(fons) * (F^alpha_L - F^beta_L)[p, q].
// Filatov, M. et al. J. Chem. Phys. 2017, 147, 064104, Appendix B, Eqs. B2, B38-B49.
struct ThreeOrbTerm { int microstate; int p; int q;
                      double coeff; int64_t fon_off; int fon_n; };
// coeff * prod(fons) * W[pair];  pair = lagrangian_pairs index. The pair index puts the
// packed word at offset 4, so the record carries it unaligned in 12 bytes.
#pragma pack(push, 4)
struct OneOrbRow { int pair; int64_t word; };
#pragma pack(pop)
// coeff * prod(fons) * (p,q|r,s)   spatial Mulliken active-orbital ERI.
struct FourOrbTerm { int p; int q; int r; int s;
                     double coeff; int64_t fon_off; int fon_n; };

// Index part of a three-orbital coupling (microstate L, p, q); joined to its ValueRow
// via an (index id, value id) selector row.
struct ThreeOrbIndex { int microstate; int p; int q; };

// Index part of a four-orbital coupling (p, q, r, s); joined to its ValueRow via an
// (index id, value id) selector row.
struct FourOrbIndex { int p; int q; int r; int s; };

/// Count tuple a pair's windows follow, in pair-window order; pairs with identical
/// counts share one row via pair_shape_ref.
struct PairShape {
    int damped;               // pair coupled through the four-orbital channel alone; damped
    PairDeps deps;            // the three dependency windows: microstates, geminals, tiles
    int n_msenergy_ref;       // (L, value id) elements; 2*n_msenergy_ref ints in the window
    int n_threeorb_ref, n_oneorb_ref, n_fourorb_ref, n_overlap_ref;
};

/// A pair joined to its palette row. K_i is not stored: a pair is always reached
/// through pair_row_ptr, whose row names it.
struct PairRef {
    int              K_j;     ///< partner config, energy-catalog K-order, K_i < K_j
    const PairShape* sh;      ///< palette row carrying the counts and the damping flag
};

/// The five value channels of one pair, decoded out of its varint block.
struct PairValues {
    IntSpan msenergy_ref;     ///< 2*n_msenergy_ref ints: (L, value id) pairs into msenergy_value
    IntSpan threeorb_ref;     ///< selector rows of threeorb_selector
    IntSpan oneorb_ref;       ///< rows of oneorb_row
    IntSpan fourorb_ref;      ///< selector rows of fourorb_selector
    IntSpan overlap_ref;      ///< rows of overlap_value
};

}  // namespace coupling

/// Decode one pair's five value channels straight from the blob, `off` starting at its
/// block; the dependency windows are skipped by the block's length prefix. No resident
/// pool carries them. `scratch` is reused across calls; the returned spans point into it
/// and stay valid until the next call on the same scratch.
coupling::PairValues decode_pair_values(const uint8_t* base, uint64_t off,
                                        const coupling::PairShape& sh,
                                        std::vector<int>& scratch);

/// Decode one pair's three dependency windows, `off` starting at its block; the value
/// channels behind them are not read. Same scratch contract as decode_pair_values.
PairDepsView decode_pair_deps(const uint8_t* base, uint64_t off,
                              const coupling::PairShape& sh, std::vector<int>& scratch);

// Offset-ABI catalog header (POD, trivially-copyable): counts are int64, and byte
// offsets are ABSOLUTE from the blob base with an empty pool at offset 0. Resolve
// offsets via the Catalog accessors below. A count is stored only where nothing else
// gives it: a pool's extent is what its references reach (the last selector id, the
// last window end, the last CSR boundary), so no reader here needs the rest.
struct CatalogData {
    int64_t n_microstates;
    int64_t n_configs;
    int64_t n_geminals;              ///< slot g names a (scheme, pair), generation-independent
    int64_t n_generations;           ///< FON generations, max over sectors (per-sector count in SectorEntry)
    int64_t n_lagrangian_pairs;
    int64_t n_active_orbitals;
    int64_t n_electrons;             ///< active electrons; N==M variants have n_electrons == n_active_orbitals

    uint64_t label_table_off;        ///< byte offset of the label table; labels relative to it

    uint64_t off_microstates;        // count n_microstates
    uint64_t off_geminal_templates;  // count n_geminals
    // geminal_orbitals backs the per-geminal orbital window (GeminalTemplate.orb_off/orb_n):
    // active-orbital indices in [0, n_active_orbitals), one contiguous run per geminal;
    // its length is the sum of the template widths.
    uint64_t off_geminal_orbitals;
    uint64_t off_lagrangian_pairs;   // count n_lagrangian_pairs
    uint64_t off_config_dep;         // count n_configs (ConfigDep records)
    uint64_t off_config_label;       // count n_configs (u32[] of relative label offsets)
    uint64_t off_config_definition;  // count n_configs (u32[])
    uint64_t off_config_meta;        // count n_configs (ConfigMeta records)
    int64_t  n_config_types;  uint64_t off_config_types;   // u32[] of relative label offsets
    int64_t  n_tile_palette;  uint64_t off_tile_palette;

    // Pair section: column arrays over the n_pairs emitted config pairs, a palette
    // of their count tuples (PairShape), and one varint block per pair in the pair
    // stream holding all of that pair's windows back to back.
    int64_t n_pairs;
    uint64_t off_pair_row_ptr;       // int32[n_configs + 1], CSR over K_i
    uint64_t off_pair_key_j;         // int32[n_pairs]
    uint64_t off_pair_shape_ref;     // uint32[n_pairs], index into pair_shape
    uint64_t off_pair_stream_off;    // uint64[n_pairs], absolute byte offsets
    int64_t n_pair_shape;    uint64_t off_pair_shape;     // (8 + n_generations) int32 per shape

    int64_t n_factor;        uint64_t off_factor;         // OccupationFactor pool (coupling + block selectors)
    uint64_t off_factor_ref;                              // coupling row selector into factor
    uint64_t off_threeorb_index;
    uint64_t off_threeorb_value;
    // Selector rows (index id, value id), stored as two delta+zigzag varint columns of
    // n_*_selector values spanning *_selector_bytes from off_*_selector.
    int64_t n_threeorb_selector; uint64_t off_threeorb_selector; int64_t threeorb_selector_bytes;
    uint64_t off_fourorb_index;
    uint64_t off_fourorb_value;
    int64_t n_fourorb_selector;  uint64_t off_fourorb_selector;  int64_t fourorb_selector_bytes;
    int64_t n_oneorb_row;    uint64_t off_oneorb_row;
    uint64_t off_msenergy_value;
    uint64_t off_overlap_value;
    uint64_t off_weight_cell;                             // one WeightCell per config, in config order

    // Transition 1-RDM, stored ONLY in its ordered (signed) form: a block carries
    // gamma^{K_i,K_j}_{p,q} for both (p, q) directions with their own signs, and the
    // symmetric block is derived from it as 0.5*(G + G^T). A pair with no coupling row
    // in the pair section has H = S = 0 and a zero symmetric block, yet can still carry
    // antisymmetric content, which is why the ordered form is the one kept.
    int64_t n_gamma_block;
    uint64_t off_gamma_row_ptr;                           // int32[n_configs + 1], CSR over K_i
    uint64_t off_gamma_block;

    // Shared-determinant tables, the derivative-coupling channel sum_D c_iD grad c_jD,
    // held BY DETERMINANT: shared_det_row_ptr[d]..[d+1] are the holders of determinant
    // d, a holder is (config, term), and a term's FON monomial spans shared_det_factor.
    // A config pair of the channel is any two holders of one row. n_shared_det_rows
    // counts DETERMINANTS; the boundary array holds one more entry than that.
    int64_t n_shared_det_rows; uint64_t off_shared_det_row_ptr;
    uint64_t off_shared_det_holder;
    uint64_t off_shared_det_term;
    uint64_t off_shared_det_factor;                       // OccupationFactor rows on the global fon_value pool

    uint64_t off_fon_value;
    uint64_t off_fon_value_ref;

    // Block-evaluator (DIAG) pools. cell_window and term_window are CSR boundary arrays.
    uint64_t off_diag_factor_ref;                         // block row selector into factor
    uint64_t off_cell_index;
    uint64_t off_cell_window;
    uint64_t off_cell_ref;
    uint64_t off_coeff_palette;                           // coefficient palette, whole-catalog
    uint64_t off_term_window;
    uint64_t off_term_ref;

    int64_t n_sectors;       uint64_t off_sectors;        // SectorEntry table; one per spin manifold
};

struct Catalog {
    const uint8_t*     base = nullptr;   ///< mapped blob root
    const CatalogData* data = nullptr;   ///< catalog header; owned copy, not a blob alias
    int                active_sector = -1;  ///< run's selected blob sector; -1 = unbound (whole catalog)

    // The three pools the blob sizes by its own dimensions, widened at load into
    // fixed-layout arrays owned alongside the blob buffer (process lifetime).
    // Everything else stays in the mapping and is read where it is used.
    const Microstate*             microstates_ = nullptr;
    const ConfigDep*              config_dep_  = nullptr;
    const coupling::PairShape*    pair_shape_  = nullptr;

    /// An empty pool is stored at offset 0 and reads as null.
    template <class T>
    const T* pool_(const uint8_t* b, uint64_t off) const {
        return off != 0 ? reinterpret_cast<const T*>(b + off) : nullptr;
    }

    /// Sector table entry of the bound sector; the ten base_* origins live here.
    const SectorEntry& bound_sector(const uint8_t* b) const { return sectors(b)[active_sector]; }

    /// Pool base advanced to the bound sector's first row: a zero-based id from
    /// that sector indexes the result directly. `stride` is the elements one
    /// row occupies (2 for the interleaved selector packs).
    template <class T>
    const T* sector_pool_(const T* pool, uint64_t base_row, int64_t stride = 1) const {
        return pool != nullptr ? pool + base_row * stride : nullptr;
    }

    const Microstate*             microstates() const { return microstates_; }

    /// Partner key of every pair, in CSR order; the row it lies in names K_i.
    const int* pair_key_j() const {
        if (base == nullptr || data == nullptr) return nullptr;
        return pool_<int>(base, data->off_pair_key_j);
    }
    /// Palette id of every pair, in CSR order.
    const uint32_t* pair_shape_ref() const {
        if (base == nullptr || data == nullptr) return nullptr;
        return pool_<uint32_t>(base, data->off_pair_shape_ref);
    }
    /// Absolute byte offset of each pair's varint block in the pair stream.
    const uint64_t* pair_stream_off() const {
        if (base == nullptr || data == nullptr) return nullptr;
        return pool_<uint64_t>(base, data->off_pair_stream_off);
    }

    /// Join pair p to its palette row.
    coupling::PairRef pair_ref(long long p) const {
        return coupling::PairRef{ pair_key_j()[p], pair_shape_ + pair_shape_ref()[p] };
    }

    /// Value channels of pair p, decoded on demand (see decode_pair_values).
    coupling::PairValues pair_values(long long p, std::vector<int>& scratch) const {
        return decode_pair_values(base, pair_stream_off()[p], pair_shape_[pair_shape_ref()[p]],
                                  scratch);
    }

    /// Dependency windows of pair p, decoded on demand (see decode_pair_deps).
    PairDepsView pair_deps(long long p, std::vector<int>& scratch) const {
        return decode_pair_deps(base, pair_stream_off()[p], pair_shape_[pair_shape_ref()[p]],
                                scratch);
    }

    /// CSR row pointer over K_i into the pair columns: pair p of row K lies in
    /// [pair_row_ptr()[K], pair_row_ptr()[K+1]), with K_j ascending inside a row.
    /// Null when the blob carries no row pointer.
    const int* pair_row_ptr() const {
        if (base == nullptr || data == nullptr) return nullptr;
        return pool_<int>(base, data->off_pair_row_ptr);
    }

    const GeminalTemplate* geminal_templates(const uint8_t* b) const { return pool_<GeminalTemplate>(b, data->off_geminal_templates); }
    const int*             geminal_orbitals(const uint8_t* b)  const { return pool_<int>(b, data->off_geminal_orbitals); }
    const LagrangianPair*  lagrangian_pairs(const uint8_t* b)  const { return pool_<LagrangianPair>(b, data->off_lagrangian_pairs); }
    const Tile*            tile_palette(const uint8_t* b)      const { return pool_<Tile>(b, data->off_tile_palette); }
    const ConfigMeta*      config_meta(const uint8_t* b)       const { return pool_<ConfigMeta>(b, data->off_config_meta); }
    /// Relative label offsets of the distinct config types, in first-appearance order.
    const uint32_t*        config_types(const uint8_t* b)      const { return pool_<uint32_t>(b, data->off_config_types); }
    const OccupationFactor* factor(const uint8_t* b)           const { return pool_<OccupationFactor>(b, data->off_factor); }

    // Pools numbered per sector: the pair windows' channel ids, the selector
    // rows' two column ids, and the value rows' FON window offsets all count
    // from zero at the emitting sector; each accessor below rebases to the
    // bound sector's first row.
    const int*             factor_ref(const uint8_t* b)        const { return sector_pool_(pool_<int>(b, data->off_factor_ref), bound_sector(b).base_factor_ref); }
    const coupling::ThreeOrbIndex* threeorb_index(const uint8_t* b) const { return sector_pool_(pool_<coupling::ThreeOrbIndex>(b, data->off_threeorb_index), bound_sector(b).base_threeorb_index); }
    const coupling::ValueRow* threeorb_value(const uint8_t* b)  const { return sector_pool_(pool_<coupling::ValueRow>(b, data->off_threeorb_value), bound_sector(b).base_threeorb_value); }
    const coupling::FourOrbIndex* fourorb_index(const uint8_t* b) const { return sector_pool_(pool_<coupling::FourOrbIndex>(b, data->off_fourorb_index), bound_sector(b).base_fourorb_index); }
    const coupling::ValueRow* fourorb_value(const uint8_t* b)   const { return sector_pool_(pool_<coupling::ValueRow>(b, data->off_fourorb_value), bound_sector(b).base_fourorb_value); }
    const coupling::OneOrbRow* oneorb_row(const uint8_t* b)     const { return sector_pool_(pool_<coupling::OneOrbRow>(b, data->off_oneorb_row), bound_sector(b).base_oneorb_row); }
    const coupling::ValueRow* msenergy_value(const uint8_t* b)  const { return sector_pool_(pool_<coupling::ValueRow>(b, data->off_msenergy_value), bound_sector(b).base_msenergy_value); }
    const coupling::ValueRow* overlap_value(const uint8_t* b)   const { return sector_pool_(pool_<coupling::ValueRow>(b, data->off_overlap_value), bound_sector(b).base_overlap_value); }

    /// Coefficient palette, numbered over the whole catalog (no sector origin).
    const Coeff*           coeff_palette(const uint8_t* b)     const { return pool_<Coeff>(b, data->off_coeff_palette); }

    const WeightCell*      weight_cell(const uint8_t* b)       const { return pool_<WeightCell>(b, data->off_weight_cell); }

    /// Ordered (signed) transition-RDM blocks and their CSR row pointer over K_i:
    /// the blocks of config K are [gamma_row_ptr()[K], gamma_row_ptr()[K+1]),
    /// with K_j ascending inside a row. The symmetric block is derived from these.
    const GammaBlock*      gamma_block(const uint8_t* b)       const { return pool_<GammaBlock>(b, data->off_gamma_block); }
    const int*             gamma_row_ptr(const uint8_t* b)     const { return pool_<int>(b, data->off_gamma_row_ptr); }

    /// Shared determinants, held by determinant: row d of shared_det_row_ptr lists the
    /// holders of determinant d, a holder's term is a row of shared_det_term, whose FON
    /// monomial is a window of shared_det_factor.
    const int*             shared_det_row_ptr(const uint8_t* b) const { return pool_<int>(b, data->off_shared_det_row_ptr); }
    const SharedDetHolder* shared_det_holder(const uint8_t* b)  const { return pool_<SharedDetHolder>(b, data->off_shared_det_holder); }
    const SharedDetTerm*   shared_det_term(const uint8_t* b)    const { return pool_<SharedDetTerm>(b, data->off_shared_det_term); }
    const OccupationFactor* shared_det_factor(const uint8_t* b) const { return pool_<OccupationFactor>(b, data->off_shared_det_factor); }
    const FonValue*        fon_value(const uint8_t* b)         const { return pool_<FonValue>(b, data->off_fon_value); }
    const int*             fon_value_ref(const uint8_t* b)     const { return pool_<int>(b, data->off_fon_value_ref); }
    const int*             diag_factor_ref(const uint8_t* b)   const { return pool_<int>(b, data->off_diag_factor_ref); }
    const CellIndex*       cell_index(const uint8_t* b)        const { return pool_<CellIndex>(b, data->off_cell_index); }
    const int*             cell_window(const uint8_t* b)       const { return pool_<int>(b, data->off_cell_window); }
    const int*             cell_ref(const uint8_t* b)          const { return pool_<int>(b, data->off_cell_ref); }
    const int*             term_window(const uint8_t* b)       const { return pool_<int>(b, data->off_term_window); }
    const int*             term_ref(const uint8_t* b)          const { return pool_<int>(b, data->off_term_ref); }
    const SectorEntry*     sectors(const uint8_t* b)           const { return pool_<SectorEntry>(b, data->off_sectors); }

    int n_sectors_available() const { return static_cast<int>(data->n_sectors); }
    // b is a blob sector index in [0, n_sectors_available()).
    const SectorEntry& sector_entry(int b) const { return sectors(base)[b]; }
    /// GLOBAL config index K -> its blob sector index; -1 if K is out of range.
    int sector_of_config(int K) const {
        const SectorEntry* se = sectors(base);
        for (int b = 0; b < n_sectors_available(); ++b)
            if (K >= se[b].config_start && K < se[b].config_start + se[b].config_count) return b;
        return -1;
    }
    /// Default SA pool of blob sector sec (GLOBAL config indices).
    const int* sector_sa_default(const uint8_t* b, int sec) const {
        const SectorEntry& se = sectors(b)[sec];
        return se.n_sa_default > 0 ? reinterpret_cast<const int*>(b + se.off_sa_default) : nullptr;
    }

    // Bound-sector convenience: read the run's selected sector (active_sector).
    int sector_config_start()  const { return sector_entry(active_sector).config_start; }
    int sector_config_count()  const { return sector_entry(active_sector).config_count; }
    int sector_n_generations() const { return sector_entry(active_sector).n_generations; }
    int sector_n_sa_default()  const { return sector_entry(active_sector).n_sa_default; }

    BlockPools block_pools(const uint8_t* b) const {
        return BlockPools{ cell_index(b), cell_window(b), cell_ref(b), coeff_palette(b),
                           term_window(b), term_ref(b), factor(b), fon_value(b),
                           diag_factor_ref(b), fon_value_ref(b) };
    }
    ConfigDepView config_dep_view(const uint8_t* b, int K) const {
        return resolve_config_dep(b, config_dep_[K]);
    }

    // Label accessors: rel is a byte offset RELATIVE to label_table_off.
    const char* label_at(uint32_t rel) const {
        return reinterpret_cast<const char*>(base + data->label_table_off + rel);
    }
    const char* config_label(int K) const {
        if (!base || K < 0 || K >= data->n_configs) return nullptr;
        const uint32_t* idx = reinterpret_cast<const uint32_t*>(base + data->off_config_label);
        return label_at(idx[K]);
    }
    const char* config_definition(int K) const {
        if (!base || K < 0 || K >= data->n_configs) return nullptr;
        const uint32_t* idx = reinterpret_cast<const uint32_t*>(base + data->off_config_definition);
        return label_at(idx[K]);
    }
    /// Name of config type t (a ConfigMeta::type_id), nullptr when t is out of range.
    const char* config_type_name(int t) const {
        if (!base || t < 0 || t >= data->n_config_types) return nullptr;
        return label_at(config_types(base)[t]);
    }
    /// Display name of the bound sector's i-th default SA config, or nullptr when i is
    /// out of range. The sector's default pool holds GLOBAL config indices, so the name
    /// is that config's own config_label; no separate name section is stored.
    const char* sa_default_name(int i) const {
        if (!base || active_sector < 0) return nullptr;
        const SectorEntry& se = sector_entry(active_sector);
        if (i < 0 || i >= se.n_sa_default) return nullptr;
        return config_label(sector_sa_default(base, active_sector)[i]);
    }
};

/// Decoded selector rows -- (index id, value id) per row -- of the bound sector's
/// band in each column. Row 0 is the bound sector's first row, matching the pair
/// windows' numbering.
struct SelectorPacks {
    std::vector<int> threeorb;   ///< 2 ints per row
    std::vector<int> fourorb;
};

/// Decode the bound sector's band of each selector column: the rows from its origin
/// to the next sector's origin, or to the column's end for the last sector.
SelectorPacks decode_selector_packs(const Catalog& cat);

/// Loads (or returns the cached) merged catalog and binds it to the spin manifold
/// 2S = spin. units = per-geminal orbital widths; empty (default) or all-2 selects
/// reks{N}{M}.bin, else the width variant reks{N}{M}_u{w0}{w1}....bin. Throws if the
/// blob is absent, fails validation, or has no matching sector.
Catalog make_catalog(int N, int M, int spin, const std::vector<int>& units = {});

/// Loads (or returns the cached) merged reks{N}{M}.bin catalog bound to blob
/// sector 0, the lowest available 2S by sector-table order. Throws if the blob
/// is absent or fails validation.
Catalog make_catalog(int N, int M);

/// Display letter for a FON generation index: 0->'n', 1->'m', 2->'u', 3->'v',
/// 4->'w', 5->'x', 6->'y', 7->'z'. Throws if gen is outside [0, kMaxGen).
char generation_letter(int gen);

/// Display name of a FON channel: generation_letter(gen), then the scheme
/// digit if scheme >= 0, then "t<run_sector>" if run_sector > 0.
/// E.g. gen=1 -> "m"; gen=1,run_sector=1 -> "mt1";
/// gen=2,run_sector=2,scheme=1 -> "u1t2".
std::string fon_channel_name(int gen, int run_sector, int scheme = -1);

/// Wavefunction array-variable base name for a FON generation: gen 0 -> "REKS FON",
/// gen >= 1 -> "REKS <LETTER>_FON" (M_FON, U_FON, V_FON, W_FON).
std::string fon_array_name(int gen);

/// True iff the merged catalog for (N, M[, units]) is installed (filename probe;
/// the spin manifold lives inside the blob and is resolved in make_catalog).
bool variant_supported(int N, int M, const std::vector<int>& units = {});

/// Installed active spaces formatted as "[N,M], ...".
std::string supported_variants_str();

/// Default SI si_cassettes: single si_cassette holding the bound sector's config block,
/// [config_start, config_start + config_count) in GLOBAL config indices.
std::vector<std::vector<int>> default_si_indices(const Catalog& s);

/// config_label display name -> global config index K (case-insensitive),
/// or -1 if the name is not in the catalog.
int find_config_index(const Catalog& s, const std::string& name);

/// config_label joined as "NAME1, NAME2, ..." in catalog order.
std::string config_names_csv(const Catalog& s);

/// Distinct config types of the bound sector's block, joined "TYPE1, TYPE2, ..."
/// in first-occurrence catalog order.
std::string config_types_csv(const Catalog& s);

/// Bulk config-selection token -> the bound sector's matching GLOBAL config
/// indices, in catalog order. Tokens (case-insensitive): "full" selects the
/// whole sector block; "sps" the spin-projected base; a pattern holding '*' or
/// '?' the names it matches; a config-type name selects every config of that type;
/// "single-scheme[:N]" selects the configs of pairing scheme N; "mixed-scheme[:N]"
/// selects the SSR state set on scheme N (its single-excitation configs plus every
/// open-shell-singlet config). The spin-projected configs belong to no single
/// scheme and are the manifold's base: every scheme token carries them whole and
/// none repeats them. A scheme token
/// takes one index or several ("mixed-scheme-1-2-3" = their union), each behind
/// ':', '-', '_' or ',', and defaults to scheme 0; it throws when an index is
/// malformed, repeated, out of range, or the selection is empty. Empty when the
/// token is neither "full" nor a type present in the sector.
std::vector<int> expand_config_token(const Catalog& s, const std::string& token);

/// find_config_index, throwing PsiException with the valid-name list on miss.
int config_index_by_name(const Catalog& s, const std::string& name);

/// Default SA-config display names: the names of the bound sector's default SA pool
/// when it carries one, else PPS1 + OSS1..OSS(n_active_orbitals/2).
std::vector<std::string> default_sa_config_names(const Catalog& s);

/// Uniform weights vector of length n; each entry = 1.0 / n. Returns empty
/// vector when n <= 0.
std::vector<double> uniform_weights(int n);

/// True iff the catalog provides a diabatic RDM (n_gamma_block > 0).
bool has_diabatic_rdm(const Catalog& cat);

/// Active-orbital ERI (r,s) tiles the cassette's pairs read, canonical r <= s and
/// sorted lexicographically. Empty when the cassette reads no tile.
std::vector<std::pair<int,int>> collect_eri_pairs(const Cassette&   cassette);

/// Owning-vector copy of the catalog's lagrangian_pairs (length n_lagrangian_pairs).
std::vector<LagrangianPair> lagrangian_pairs_view(const Catalog& cat);

// Compile-time ABI lock: fixed-stride struct geometry + semantic constants must equal the
// reks_layout.json single source (drives the runtime layout fingerprint; a drift breaks the
// build). Microstate, ConfigDep and PairShape are absent: the blob sizes them by its own
// dimensions and the loader decodes them, so their C++ geometry is not ABI.
static_assert(sizeof(OccupationFactor) == 16 && alignof(OccupationFactor) == 4, "OccupationFactor");
static_assert(sizeof(FonValue) == 12 && alignof(FonValue) == 4, "FonValue");
static_assert(sizeof(Coeff) == 8 && alignof(Coeff) == 8, "Coeff");
static_assert(sizeof(CellIndex) == 8 && alignof(CellIndex) == 4, "CellIndex");
static_assert(sizeof(GeminalTemplate) == 12 && alignof(GeminalTemplate) == 4, "GeminalTemplate");
static_assert(sizeof(LagrangianPair) == 8 && alignof(LagrangianPair) == 4, "LagrangianPair");
static_assert(sizeof(coupling::ThreeOrbIndex) == 12 && alignof(coupling::ThreeOrbIndex) == 4, "ThreeOrbIndex");
static_assert(sizeof(coupling::FourOrbIndex) == 16 && alignof(coupling::FourOrbIndex) == 4, "FourOrbIndex");
static_assert(sizeof(coupling::ValueRow) == 8 && alignof(coupling::ValueRow) == 8, "ValueRow");
static_assert(sizeof(coupling::OneOrbRow) == 12 && alignof(coupling::OneOrbRow) == 4, "OneOrbRow");
static_assert(sizeof(WeightCell) == 8 && alignof(WeightCell) == 4, "WeightCell");
static_assert(sizeof(GammaBlock) == 12 && alignof(GammaBlock) == 4, "GammaBlock");
static_assert(sizeof(SharedDetHolder) == 8 && alignof(SharedDetHolder) == 4, "SharedDetHolder");
static_assert(sizeof(SharedDetTerm) == 12 && alignof(SharedDetTerm) == 4, "SharedDetTerm");
static_assert(sizeof(Tile) == 8 && alignof(Tile) == 4, "Tile");
static_assert(sizeof(ConfigMeta) == 8 && alignof(ConfigMeta) == 4, "ConfigMeta");
static_assert(offsetof(ConfigMeta, scheme) == 4 && offsetof(ConfigMeta, n_psi1) == 6 &&
              offsetof(ConfigMeta, n_psi2) == 7, "ConfigMeta field offsets");
static_assert(sizeof(SectorEntry) == 112 && alignof(SectorEntry) == 8, "SectorEntry");
static_assert(offsetof(SectorEntry, off_sa_default) == 24, "SectorEntry.off_sa_default");
// make_catalog memcpy's the header out of the blob by sizeof, so its size/layout is ABI.
static_assert(sizeof(CatalogData) == 512 && alignof(CatalogData) == 8, "CatalogData");
static_assert(std::is_trivially_copyable<CatalogData>::value, "CatalogData trivially copyable");
static_assert(kFactorLinear == 0 && kFactorRadical == 1 && kFactorInterp == 2, "FactorKind values");

}  // namespace studio
}  // namespace reks
}  // namespace psi
