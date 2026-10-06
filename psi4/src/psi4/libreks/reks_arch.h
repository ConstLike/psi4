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

#include "reks_layout_hash.h"  // generated: REKS_FOR_BLOCK

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <initializer_list>
#include <memory>
#include <new>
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

/// Non-owning view of a run of int64 ids.
struct I64Span {
    const int64_t* data = nullptr;
    int            n    = 0;
    constexpr const int64_t* begin() const noexcept { return data; }
    constexpr const int64_t* end()   const noexcept { return data + n; }
    constexpr bool           empty() const noexcept { return n == 0; }
    constexpr int64_t        operator[](int64_t i) const noexcept { return data[i]; }
};

/// Rows per frame-of-reference block, a power of two; f_j(r) reads block r >> kForShift.
inline constexpr int kForShift = [] {
    int s = 0;
    while ((int64_t{1} << s) < REKS_FOR_BLOCK) ++s;
    return s;
}();
static_assert((int64_t{1} << kForShift) == REKS_FOR_BLOCK, "REKS_FOR_BLOCK is a power of two");

/// Upper bound on the fields of one frame-of-reference record.
inline constexpr int kForMaxFields = 3;

/// The base every plain FOR field reads, for every block.
inline constexpr int64_t kForZeroBase = 0;

/// Frame-of-reference pool of k int64 fields, read in place from the blob:
///   f_j(r) = base[j][(r >> kForShift) * bstride[j]] + o_j(r)   (mod 2^64),
/// o_j(r) the little-endian unsigned w_j-byte integer at rec + r * stride + off_j. A based
/// field j of base slot s (its rank among the kb based fields) has base[j] = bases + s and
/// bstride[j] = kb; a plain field has base[j] = &kForZeroBase and bstride[j] = 0.
/// row0 shifts a caller's row onto the pool's own rows (a sector origin).
struct ForPool {
    const uint8_t* rec    = nullptr;
    int64_t        row0   = 0;
    int            stride = 0;
    int            k      = 0;
    std::array<uint8_t, kForMaxFields>        off{};
    std::array<uint8_t, kForMaxFields>        w{};
    std::array<const int64_t*, kForMaxFields> base{};
    std::array<int, kForMaxFields>            bstride{};

    bool empty() const { return rec == nullptr; }

    int64_t at(int64_t r, int j) const {
        r += row0;
        const uint8_t* p = rec + r * stride + off[j];
        uint64_t o;
        switch (w[j]) {
            case 1: o = p[0]; break;
            case 2: { uint16_t v; std::memcpy(&v, p, 2); o = v; break; }
            case 4: { uint32_t v; std::memcpy(&v, p, 4); o = v; break; }
            default: std::memcpy(&o, p, 8); break;
        }
        return static_cast<int64_t>(static_cast<uint64_t>(base[j][(r >> kForShift) * bstride[j]]) + o);
    }
    /// Field j of rows r0 .. r0 + n - 1: out[i] = at(r0 + i, j), i < n.
    void gather(int64_t r0, int n, int j, int64_t* out) const {
        switch (w[j]) {
            case 1: gather_w_<uint8_t>(r0, n, j, out); break;
            case 2: gather_w_<uint16_t>(r0, n, j, out); break;
            case 4: gather_w_<uint32_t>(r0, n, j, out); break;
            default: gather_w_<uint64_t>(r0, n, j, out); break;
        }
    }
    /// Field 0: the value of a one-field (column) pool.
    int64_t operator[](int64_t r) const { return at(r, 0); }
    /// Row-offset view: from(o).at(r, j) = at(r + o, j).
    ForPool from(int64_t origin) const {
        ForPool p = *this;
        p.row0 += origin;
        return p;
    }

   private:
    // gather for offset width sizeof(U): one base per REKS_FOR_BLOCK run of rows.
    template <class U>
    void gather_w_(int64_t r0, int n, int j, int64_t* out) const {
        const int64_t r = r0 + row0;
        const uint8_t* p = rec + r * stride + off[j];
        for (int i = 0; i < n;) {
            const int64_t blk  = (r + i) >> kForShift;
            const uint64_t b   = static_cast<uint64_t>(base[j][blk * bstride[j]]);
            const int64_t left = ((blk + 1) << kForShift) - r;
            const int end = left < n ? static_cast<int>(left) : n;
            for (; i < end; ++i, p += stride) {
                U v;
                std::memcpy(&v, p, sizeof(U));
                out[i] = static_cast<int64_t>(b + static_cast<uint64_t>(v));
            }
        }
    }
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

/// A pair's decoded dependency windows; IntSpans point into the buffers of the
/// PairRowCursor that decoded them.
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
    uint64_t base_factor_ref;          ///< first factor_ref row the sector's windows span
    uint64_t base_factor_window;       ///< origin of the factor_window ids the value rows carry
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
    double  coeff;
    int64_t fon_off;     // window into the factor selector
    int     fon_n;
};

// One entry of the catalog's coefficient palette.
struct Coeff { double coeff; };

// Block / vector output: RDM (cells over (p,q)) AND weights (cells over (config, L)).
struct Cell {            // RDM: out[p*N+q]; weight: p=L, q=-1
    int     p, q;
    int64_t term_off;
    int     term_n;
};

// Interned (p, q) part of a Cell.
struct CellIndex { int p, q; };

// One weight cell per config, in config order (row index == config K); stored <qi.
#pragma pack(push, 4)
struct WeightCell { int64_t cell_off; int cell_n; };
#pragma pack(pop)

// A one-particle gamma block keyed (K_i, K_j); K_i is the CSR row (see Catalog::gamma_row_ptr).
struct GammaBlock { int64_t cell_off; int key_j; int cell_n; };

// The gamma-block FOR pool, fields (cell_off, key_j, cell_n).
struct GammaBlocks {
    ForPool pool;
    bool empty() const { return pool.empty(); }
    GammaBlock operator[](int64_t r) const {
        return GammaBlock{pool.at(r, 0), static_cast<int>(pool.at(r, 1)),
                          static_cast<int>(pool.at(r, 2))};
    }
    /// Field 1 of row r: the block's partner config K_j.
    int key_j(int64_t r) const { return static_cast<int>(pool.at(r, 1)); }
};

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
#pragma pack(push, 4)
struct SharedDetHolder {
    int64_t term;         // row of shared_det_term
    int     config;
};

// The term of a shared-determinant coefficient: coeff_palette[coeff] times the FON
// monomial of window `window` of factor_window, a GLOBAL window id (no sector origin):
// factors factor[factor_ref[k]], k in [factor_window[window], factor_window[window + 1]).
struct SharedDetTerm {
    int64_t window;
    int     coeff;
};
#pragma pack(pop)

// Pools shared by every block row; diag_factor_ref is the block row selector (distinct
// from the coupling factor_ref). cell_window and term_window are CSR boundary arrays:
// window w spans [win[w], win[w+1]). cell_ref rows are (window, cell_index), term_ref
// rows (window, coeff).
struct BlockPools {
    const CellIndex*        cell_index;
    ForPool                 cell_window;
    ForPool                 cell_ref;
    const Coeff*            coeff_palette;
    ForPool                 term_window;
    ForPool                 term_ref;
    const OccupationFactor* factor;
    const FonValue*         fon_value;
    ForPool                 diag_factor_ref;
    const int*              fon_value_ref;
};

// Reassemble Cell c: (p, q) from cell_index and the Term window from cell_window,
// selected by the (window, cell_index) cell_ref row.
inline Cell load_cell(const BlockPools& bp, int64_t c) {
    const int64_t    w  = bp.cell_ref.at(c, 0);
    const CellIndex& pq = bp.cell_index[bp.cell_ref.at(c, 1)];
    const int64_t    lo = bp.cell_window[w];
    return Cell{pq.p, pq.q, lo, static_cast<int>(bp.cell_window[w + 1] - lo)};
}

// Reassemble Term t: the coefficient from the palette and the FON window from
// term_window, selected by the (window, coeff) term_ref row.
inline Term load_term(const BlockPools& bp, int64_t t) {
    const int64_t w  = bp.term_ref.at(t, 0);
    const int64_t lo = bp.term_window[w];
    return Term{bp.coeff_palette[bp.term_ref.at(t, 1)].coeff, lo,
                static_cast<int>(bp.term_window[w + 1] - lo)};
}

// Off-diagonal H_ij = <K_i|H|K_j> coupling IR: 5-channel decomposition
// (microstate energy, three-orbital, one-orbital, four-orbital, overlap-FON).
namespace coupling {

// A value-row FOR pool, fields (window, coeff); the one-orbital pool adds (pair).
// window is a factor_window id counted from the owning sector's base_factor_window,
// coeff a row of coeff_palette, pair a row of lagrangian_pairs.
struct ValueRows {
    ForPool pool;
    bool    empty() const { return pool.empty(); }
    int64_t window(int64_t r) const { return pool.at(r, 0); }
    int     coeff(int64_t r)  const { return static_cast<int>(pool.at(r, 1)); }
    int     pair(int64_t r)   const { return static_cast<int>(pool.at(r, 2)); }
};

// One decoded value row: its palette coefficient and its FON window, the factor
// selector rows factor_ref[fon_off .. fon_off + fon_n).
struct ValTerm { double coeff; int64_t fon_off; int fon_n; };

// coeff * prod(fons) * (F^alpha_L - F^beta_L)[p, q]; index is the threeorb_index row.
// Filatov, M. et al. J. Chem. Phys. 2017, 147, 064104, Appendix B, Eqs. B2, B38-B49.
struct ThreeOrbTerm { int index; int microstate; int p; int q;
                      double coeff; int64_t fon_off; int fon_n; };
// coeff * prod(fons) * (p,q|r,s)   spatial Mulliken active-orbital ERI; index is the
// fourorb_index row.
struct FourOrbTerm { int index; int p; int q; int r; int s;
                     double coeff; int64_t fon_off; int fon_n; };

// Index part of a three-orbital coupling (microstate L, p, q); joined to its value row
// via an (index id, value id) selector row.
struct ThreeOrbIndex { int microstate; int p; int q; };

// Index part of a four-orbital coupling (p, q, r, s); joined to its value row via an
// (index id, value id) selector row.
struct FourOrbIndex { int p; int q; int r; int s; };

/// The coupling tables of one bound sector. factor_ref rows are absolute; factor_window
/// starts at the sector's base_factor_window, so a value row's window id indexes it
/// directly; the value and index pools start at the sector's own first rows.
struct CouplingPools {
    const OccupationFactor* factor        = nullptr;
    ForPool                 factor_ref;
    ForPool                 factor_window;
    const FonValue*         fon_value     = nullptr;
    const int*              fon_value_ref = nullptr;
    const Coeff*            coeff_palette = nullptr;
    ValueRows               msenergy_value;
    const ThreeOrbIndex*    threeorb_index = nullptr;
    ValueRows               threeorb_value;
    const FourOrbIndex*     fourorb_index  = nullptr;
    ValueRows               fourorb_value;
    ValueRows               oneorb_row;
    ValueRows               overlap_value;

    /// Row r of a value pool: coeff_palette[coeff(r)] and the FON window
    /// [factor_window[w], factor_window[w + 1]) of factor_ref, w = window(r).
    ValTerm val(const ValueRows& rows, int64_t r) const {
        const int64_t w  = rows.window(r);
        const int64_t lo = factor_window[w];
        return ValTerm{coeff_palette[rows.coeff(r)].coeff, lo,
                       static_cast<int>(factor_window[w + 1] - lo)};
    }
};

// Reassemble a three-orbital row from its index and value pools, selected by the
// (index id, value id) selector row t.
inline ThreeOrbTerm gather_threeorb(const CouplingPools& cp, const int* selector, int64_t t) {
    const int            id = selector[2 * t];
    const ThreeOrbIndex& ip = cp.threeorb_index[id];
    const ValTerm        v  = cp.val(cp.threeorb_value, selector[2 * t + 1]);
    return ThreeOrbTerm{id, ip.microstate, ip.p, ip.q, v.coeff, v.fon_off, v.fon_n};
}

inline FourOrbTerm gather_fourorb(const CouplingPools& cp, const int* selector, int64_t t) {
    const int           id = selector[2 * t];
    const FourOrbIndex& ip = cp.fourorb_index[id];
    const ValTerm       v  = cp.val(cp.fourorb_value, selector[2 * t + 1]);
    return FourOrbTerm{id, ip.p, ip.q, ip.r, ip.s, v.coeff, v.fon_off, v.fon_n};
}

/// Window modes of the pair stream (reks_layout.json pair_windows.window_modes). A window's
/// references are the last kWindowSlots non-empty windows of its kind earlier in the row,
/// slot 0 the most recent. own is coded in place; copy of slot s (kWindowCopy +
/// kWindowSlotStride * s) repeats that reference; shift of slot s (kWindowShift +
/// kWindowSlotStride * s) adds one constant to it. msenergy_ref takes
/// pair_windows.msenergy_ref_modes instead: own, or ms copy of slot s (kMsCopy + s), the
/// reference's microstates with value ids of its own.
inline constexpr int kWindowOwn        = 0;
inline constexpr int kWindowCopy       = 1;
inline constexpr int kWindowShift      = 2;
inline constexpr int kWindowSlotStride = 2;
inline constexpr int kWindowSlots      = 4;
inline constexpr int kMsOwn            = 0;
inline constexpr int kMsCopy           = 1;

/// Dependency window kinds: [0] microstates, [1 + gen] geminals of generation gen,
/// [1 + kMaxGen] tiles.
inline constexpr int kDepKinds = 2 + kMaxGen;
/// Value window kinds, in stream order: msenergy, threeorb, oneorb, fourorb, overlap.
inline constexpr int kValueKinds = 5;

/// Count and mode tuple a pair's windows follow, in pair-window order; pairs with
/// identical tuples share one row via pair_shape_ref.
struct PairShape {
    int damped;               // pair coupled through the four-orbital channel alone; damped
    PairDeps deps;            // the three dependency windows: microstates, geminals, tiles
    int n_msenergy_ref;       // (L, value id) elements; 2*n_msenergy_ref ints in the window
    int n_threeorb_ref, n_oneorb_ref, n_fourorb_ref, n_overlap_ref;
    std::array<int8_t, kDepKinds>   dep_mode{};     // window mode per dependency kind
    std::array<int8_t, kValueKinds> value_mode{};   // window mode per value kind (msenergy: kMs*)
};

/// The five value channels of one pair, decoded out of its varint block. Ids are
/// sector-local rows of the bound sector's pools.
struct PairValues {
    I64Span msenergy_ref;     ///< 2*n_msenergy_ref ints: (L, value id) pairs into msenergy_value
    I64Span threeorb_ref;     ///< selector rows of threeorb_selector
    I64Span oneorb_ref;       ///< rows of oneorb_row
    I64Span fourorb_ref;      ///< selector rows of fourorb_selector
    I64Span overlap_ref;      ///< rows of overlap_value
};

}  // namespace coupling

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

    // A frame-of-reference (FOR) pool is four header entries: off_<pool> (records),
    // offb_<pool> (int64 bases, kb per REKS_FOR_BLOCK rows; 0 when kb = 0), based_<pool>
    // (bit j set iff field j is based, kb its popcount) and the byte width of each field's
    // offset, w_<pool>_<field> (w_<pool> for a one-field column); see ForPool.

    // Pair section: CSR row pointer and columns over the n_pairs emitted config pairs, a
    // palette of their count/mode tuples (PairShape), and one varint block per pair in the
    // pair stream holding all of that pair's windows back to back. pair_key_j is a byte
    // stream of pair_key_j_bytes from off_pair_key_j: per row, the unsigned LEB128 of its
    // first K_j, then of K_j[t] - K_j[t-1] - 1; row K starts at byte row_off[K] of it,
    // row_off the int64[n_configs + 1] column at off_pair_key_j_row_off.
    int64_t  n_pairs;
    uint64_t off_pair_row_ptr;       // int64[n_configs + 1], CSR over K_i
    uint64_t off_pair_key_j;  uint64_t pair_key_j_bytes;  uint64_t off_pair_key_j_row_off;
    uint64_t off_pair_shape_ref;  uint64_t offb_pair_shape_ref;  int64_t based_pair_shape_ref;
    int64_t  w_pair_shape_ref;
    uint64_t off_pair_stream_off;  uint64_t offb_pair_stream_off;  int64_t based_pair_stream_off;
    int64_t  w_pair_stream_off;
    int64_t  n_pair_shape;    uint64_t off_pair_shape;    // (15 + 2*n_generations) int32 per shape
    uint64_t off_pair_stream;  uint64_t pair_stream_bytes;

    int64_t  n_factor;        uint64_t off_factor;        // OccupationFactor pool (coupling + block selectors)
    uint64_t off_factor_ref;  uint64_t offb_factor_ref;  int64_t based_factor_ref;
    int64_t  w_factor_ref;                                // coupling selector into factor
    int64_t  n_factor_window;                             // windows; the column holds one more boundary
    uint64_t off_factor_window;  uint64_t offb_factor_window;  int64_t based_factor_window;
    int64_t  w_factor_window;
    int64_t  n_threeorb_index;  uint64_t off_threeorb_index;
    int64_t  n_threeorb_value;  uint64_t off_threeorb_value;  uint64_t offb_threeorb_value;
    int64_t  based_threeorb_value;
    int64_t  w_threeorb_value_window;  int64_t w_threeorb_value_coeff;
    // Selector rows (index id, value id), stored as two lz_rows token columns of
    // n_*_selector rows spanning *_selector_bytes from off_*_selector.
    int64_t n_threeorb_selector; uint64_t off_threeorb_selector; int64_t threeorb_selector_bytes;
    int64_t  n_fourorb_index;  uint64_t off_fourorb_index;
    int64_t  n_fourorb_value;  uint64_t off_fourorb_value;  uint64_t offb_fourorb_value;
    int64_t  based_fourorb_value;
    int64_t  w_fourorb_value_window;  int64_t w_fourorb_value_coeff;
    int64_t n_fourorb_selector;  uint64_t off_fourorb_selector;  int64_t fourorb_selector_bytes;
    int64_t  n_oneorb_row;  uint64_t off_oneorb_row;  uint64_t offb_oneorb_row;
    int64_t  based_oneorb_row;
    int64_t  w_oneorb_row_window;  int64_t w_oneorb_row_coeff;  int64_t w_oneorb_row_pair;
    int64_t  n_msenergy_value;  uint64_t off_msenergy_value;  uint64_t offb_msenergy_value;
    int64_t  based_msenergy_value;
    int64_t  w_msenergy_value_window;  int64_t w_msenergy_value_coeff;
    int64_t  n_overlap_value;  uint64_t off_overlap_value;  uint64_t offb_overlap_value;
    int64_t  based_overlap_value;
    int64_t  w_overlap_value_window;  int64_t w_overlap_value_coeff;
    uint64_t off_weight_cell;                             // one WeightCell per config, in config order

    // Transition 1-RDM, stored ONLY in its ordered (signed) form: a block carries
    // gamma^{K_i,K_j}_{p,q} for both (p, q) directions with their own signs, and the
    // symmetric block is derived from it as 0.5*(G + G^T). A pair with no coupling row
    // in the pair section has H = S = 0 and a zero symmetric block, yet can still carry
    // antisymmetric content, which is why the ordered form is the one kept.
    int64_t  n_gamma_block;
    uint64_t off_gamma_row_ptr;                           // int64[n_configs + 1], CSR over K_i
    uint64_t off_gamma_block;  uint64_t offb_gamma_block;  int64_t based_gamma_block;
    int64_t  w_gamma_block_cell_off;  int64_t w_gamma_block_key_j;  int64_t w_gamma_block_cell_n;

    // Shared-determinant tables, the derivative-coupling channel sum_D c_iD grad c_jD,
    // held BY DETERMINANT: shared_det_row_ptr[d]..[d+1] are the holders of determinant
    // d, a holder is (term, config), and a term's FON monomial is a global factor_window
    // window. A config pair of the channel is any two holders of one row.
    // n_shared_det_rows counts DETERMINANTS; the boundary array holds one more entry.
    int64_t  n_shared_det_rows; uint64_t off_shared_det_row_ptr;   // int64 boundaries
    uint64_t off_shared_det_holder;
    int64_t  n_shared_det_term;  uint64_t off_shared_det_term;

    uint64_t off_fon_value;
    uint64_t off_fon_value_ref;

    // Block-evaluator (DIAG) pools. cell_window and term_window are CSR boundary arrays.
    uint64_t off_diag_factor_ref;  uint64_t offb_diag_factor_ref;  int64_t based_diag_factor_ref;
    int64_t  w_diag_factor_ref;
    int64_t  n_cell_index;  uint64_t off_cell_index;
    int64_t  n_cell_window;  uint64_t off_cell_window;  uint64_t offb_cell_window;
    int64_t  based_cell_window;  int64_t w_cell_window;
    int64_t  n_cell_ref;  uint64_t off_cell_ref;  uint64_t offb_cell_ref;  int64_t based_cell_ref;
    int64_t  w_cell_ref_window;  int64_t w_cell_ref_cell_index;
    int64_t  n_coeff_palette;  uint64_t off_coeff_palette;    // coefficient palette, whole-catalog
    int64_t  n_term_window;  uint64_t off_term_window;  uint64_t offb_term_window;
    int64_t  based_term_window;  int64_t w_term_window;
    int64_t  n_term_ref;  uint64_t off_term_ref;  uint64_t offb_term_ref;  int64_t based_term_ref;
    int64_t  w_term_ref_window;  int64_t w_term_ref_coeff;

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

    // Blob offset of the value column of each selector region (past its index column).
    uint64_t threeorb_value_off_ = 0;
    uint64_t fourorb_value_off_  = 0;

    /// An empty pool is stored at offset 0 and reads as null.
    template <class T>
    const T* pool_(const uint8_t* b, uint64_t off) const {
        return off != 0 ? reinterpret_cast<const T*>(b + off) : nullptr;
    }

    /// Sector table entry of the bound sector; the base_* origins live here.
    const SectorEntry& bound_sector(const uint8_t* b) const { return sectors(b)[active_sector]; }

    /// Pool base advanced to the bound sector's first row: a zero-based id from
    /// that sector indexes the result directly. `stride` is the elements one
    /// row occupies (2 for the interleaved selector packs).
    template <class T>
    const T* sector_pool_(const T* pool, uint64_t base_row, int64_t stride = 1) const {
        return pool != nullptr ? pool + base_row * stride : nullptr;
    }

    /// FOR pool whose records start at `off` and bases at `offb`, one field per entry
    /// of `w` (its offset width in bytes), field j based iff bit j of `based` is set; an
    /// empty pool (off 0) reads as empty.
    ForPool for_pool_(const uint8_t* b, uint64_t off, uint64_t offb, int64_t based,
                      std::initializer_list<int64_t> w) const {
        ForPool p;
        if (off == 0) return p;
        p.rec = b + off;
        const int64_t* bases = reinterpret_cast<const int64_t*>(b + offb);
        const int kb = __builtin_popcountll(static_cast<unsigned long long>(based));
        int s = 0;
        for (int64_t wj : w) {
            const bool is_based = (based >> p.k) & 1;
            p.off[p.k]     = static_cast<uint8_t>(p.stride);
            p.w[p.k]       = static_cast<uint8_t>(wj);
            p.base[p.k]    = is_based ? bases + s++ : &kForZeroBase;
            p.bstride[p.k] = is_based ? kb : 0;
            p.stride      += static_cast<int>(wj);
            ++p.k;
        }
        return p;
    }

    const Microstate*             microstates() const { return microstates_; }

    /// Pair key stream: per CSR row, K_j as unsigned LEB128 in-row steps (see
    /// CatalogData); null when the blob carries no pairs.
    const uint8_t* pair_key_j_stream() const { return pool_<uint8_t>(base, data->off_pair_key_j); }
    /// Byte offset of each row's first K_j in pair_key_j_stream(), int64[n_configs + 1].
    const int64_t* pair_key_j_row_off() const { return pool_<int64_t>(base, data->off_pair_key_j_row_off); }
    /// Pair columns, one row per pair in CSR order: the palette id of its PairShape, and
    /// the absolute byte offset of its varint block in the pair stream.
    ForPool pair_shape_ref() const {
        return for_pool_(base, data->off_pair_shape_ref, data->offb_pair_shape_ref,
                         data->based_pair_shape_ref, {data->w_pair_shape_ref});
    }
    ForPool pair_stream_off() const {
        return for_pool_(base, data->off_pair_stream_off, data->offb_pair_stream_off,
                         data->based_pair_stream_off, {data->w_pair_stream_off});
    }
    /// Shape palette, widened at load.
    const coupling::PairShape* pair_shapes() const { return pair_shape_; }

    /// CSR row pointer over K_i into the pair columns: pair p of row K lies in
    /// [pair_row_ptr()[K], pair_row_ptr()[K+1]), with K_j ascending inside a row.
    /// Null when the blob carries no row pointer.
    const int64_t* pair_row_ptr() const {
        if (base == nullptr || data == nullptr) return nullptr;
        return pool_<int64_t>(base, data->off_pair_row_ptr);
    }

    const GeminalTemplate* geminal_templates(const uint8_t* b) const { return pool_<GeminalTemplate>(b, data->off_geminal_templates); }
    const int*             geminal_orbitals(const uint8_t* b)  const { return pool_<int>(b, data->off_geminal_orbitals); }
    const LagrangianPair*  lagrangian_pairs(const uint8_t* b)  const { return pool_<LagrangianPair>(b, data->off_lagrangian_pairs); }
    const Tile*            tile_palette(const uint8_t* b)      const { return pool_<Tile>(b, data->off_tile_palette); }
    const ConfigMeta*      config_meta(const uint8_t* b)       const { return pool_<ConfigMeta>(b, data->off_config_meta); }
    /// Relative label offsets of the distinct config types, in first-appearance order.
    const uint32_t*        config_types(const uint8_t* b)      const { return pool_<uint32_t>(b, data->off_config_types); }
    const OccupationFactor* factor(const uint8_t* b)           const { return pool_<OccupationFactor>(b, data->off_factor); }

    /// Coupling factor selector into factor, numbered over the whole catalog.
    ForPool factor_ref(const uint8_t* b) const {
        return for_pool_(b, data->off_factor_ref, data->offb_factor_ref, data->based_factor_ref,
                         {data->w_factor_ref});
    }
    /// CSR boundaries of the FON windows over factor_ref, GLOBAL window ids.
    ForPool factor_window(const uint8_t* b) const {
        return for_pool_(b, data->off_factor_window, data->offb_factor_window,
                         data->based_factor_window, {data->w_factor_window});
    }

    // Pools numbered per sector: the pair windows' channel ids, the selector
    // rows' two column ids, and the value rows' window ids all count from zero
    // at the emitting sector; each accessor below rebases to the bound sector's
    // first row.
    const coupling::ThreeOrbIndex* threeorb_index(const uint8_t* b) const { return sector_pool_(pool_<coupling::ThreeOrbIndex>(b, data->off_threeorb_index), bound_sector(b).base_threeorb_index); }
    const coupling::FourOrbIndex* fourorb_index(const uint8_t* b) const { return sector_pool_(pool_<coupling::FourOrbIndex>(b, data->off_fourorb_index), bound_sector(b).base_fourorb_index); }
    coupling::ValueRows threeorb_value(const uint8_t* b) const {
        return {for_pool_(b, data->off_threeorb_value, data->offb_threeorb_value,
                          data->based_threeorb_value,
                          {data->w_threeorb_value_window, data->w_threeorb_value_coeff})
                    .from(bound_sector(b).base_threeorb_value)};
    }
    coupling::ValueRows fourorb_value(const uint8_t* b) const {
        return {for_pool_(b, data->off_fourorb_value, data->offb_fourorb_value,
                          data->based_fourorb_value,
                          {data->w_fourorb_value_window, data->w_fourorb_value_coeff})
                    .from(bound_sector(b).base_fourorb_value)};
    }
    coupling::ValueRows oneorb_row(const uint8_t* b) const {
        return {for_pool_(b, data->off_oneorb_row, data->offb_oneorb_row, data->based_oneorb_row,
                          {data->w_oneorb_row_window, data->w_oneorb_row_coeff,
                           data->w_oneorb_row_pair})
                    .from(bound_sector(b).base_oneorb_row)};
    }
    coupling::ValueRows msenergy_value(const uint8_t* b) const {
        return {for_pool_(b, data->off_msenergy_value, data->offb_msenergy_value,
                          data->based_msenergy_value,
                          {data->w_msenergy_value_window, data->w_msenergy_value_coeff})
                    .from(bound_sector(b).base_msenergy_value)};
    }
    coupling::ValueRows overlap_value(const uint8_t* b) const {
        return {for_pool_(b, data->off_overlap_value, data->offb_overlap_value,
                          data->based_overlap_value,
                          {data->w_overlap_value_window, data->w_overlap_value_coeff})
                    .from(bound_sector(b).base_overlap_value)};
    }

    /// Every coupling table of the bound sector (see coupling::CouplingPools).
    coupling::CouplingPools coupling_pools() const {
        coupling::CouplingPools cp;
        cp.factor         = factor(base);
        cp.factor_ref     = factor_ref(base);
        cp.factor_window  = factor_window(base).from(bound_sector(base).base_factor_window);
        cp.fon_value      = fon_value(base);
        cp.fon_value_ref  = fon_value_ref(base);
        cp.coeff_palette  = coeff_palette(base);
        cp.msenergy_value = msenergy_value(base);
        cp.threeorb_index = threeorb_index(base);
        cp.threeorb_value = threeorb_value(base);
        cp.fourorb_index  = fourorb_index(base);
        cp.fourorb_value  = fourorb_value(base);
        cp.oneorb_row     = oneorb_row(base);
        cp.overlap_value  = overlap_value(base);
        return cp;
    }

    /// Coefficient palette, numbered over the whole catalog (no sector origin).
    const Coeff*           coeff_palette(const uint8_t* b)     const { return pool_<Coeff>(b, data->off_coeff_palette); }

    const WeightCell*      weight_cell(const uint8_t* b)       const { return pool_<WeightCell>(b, data->off_weight_cell); }

    /// Ordered (signed) transition-RDM blocks and their CSR row pointer over K_i:
    /// the blocks of config K are [gamma_row_ptr()[K], gamma_row_ptr()[K+1]),
    /// with K_j ascending inside a row. The symmetric block is derived from these.
    GammaBlocks gamma_block(const uint8_t* b) const {
        return {for_pool_(b, data->off_gamma_block, data->offb_gamma_block, data->based_gamma_block,
                          {data->w_gamma_block_cell_off, data->w_gamma_block_key_j,
                           data->w_gamma_block_cell_n})};
    }
    const int64_t*         gamma_row_ptr(const uint8_t* b)     const { return pool_<int64_t>(b, data->off_gamma_row_ptr); }

    /// Shared determinants, held by determinant: row d of shared_det_row_ptr lists the
    /// holders of determinant d, a holder's term is a row of shared_det_term, whose FON
    /// monomial is a global factor_window window.
    const int64_t*         shared_det_row_ptr(const uint8_t* b) const { return pool_<int64_t>(b, data->off_shared_det_row_ptr); }
    const SharedDetHolder* shared_det_holder(const uint8_t* b)  const { return pool_<SharedDetHolder>(b, data->off_shared_det_holder); }
    const SharedDetTerm*   shared_det_term(const uint8_t* b)    const { return pool_<SharedDetTerm>(b, data->off_shared_det_term); }
    const FonValue*        fon_value(const uint8_t* b)         const { return pool_<FonValue>(b, data->off_fon_value); }
    const int*             fon_value_ref(const uint8_t* b)     const { return pool_<int>(b, data->off_fon_value_ref); }
    const CellIndex*       cell_index(const uint8_t* b)        const { return pool_<CellIndex>(b, data->off_cell_index); }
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

    /// Block-evaluator pools, numbered over the whole catalog.
    BlockPools block_pools(const uint8_t* b) const {
        const CatalogData* h = data;
        return BlockPools{
            cell_index(b),
            for_pool_(b, h->off_cell_window, h->offb_cell_window, h->based_cell_window,
                      {h->w_cell_window}),
            for_pool_(b, h->off_cell_ref, h->offb_cell_ref, h->based_cell_ref,
                      {h->w_cell_ref_window, h->w_cell_ref_cell_index}),
            coeff_palette(b),
            for_pool_(b, h->off_term_window, h->offb_term_window, h->based_term_window,
                      {h->w_term_window}),
            for_pool_(b, h->off_term_ref, h->offb_term_ref, h->based_term_ref,
                      {h->w_term_ref_window, h->w_term_ref_coeff}),
            factor(b), fon_value(b),
            for_pool_(b, h->off_diag_factor_ref, h->offb_diag_factor_ref, h->based_diag_factor_ref,
                      {h->w_diag_factor_ref}),
            fon_value_ref(b)};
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
};

/// Allocator whose resize leaves new elements default-initialised (ints unset), for
/// buffers every element of which is written after sizing: the pages are first touched
/// by the threads that write them.
template <class T>
struct DefaultInitAllocator : std::allocator<T> {
    template <class U>
    struct rebind { using other = DefaultInitAllocator<U>; };
    DefaultInitAllocator() = default;
    template <class U>
    DefaultInitAllocator(const DefaultInitAllocator<U>&) noexcept {}
    template <class U>
    void construct(U* p) noexcept { ::new (static_cast<void*>(p)) U; }
    template <class U, class... A>
    void construct(U* p, A&&... a) { ::new (static_cast<void*>(p)) U(std::forward<A>(a)...); }
};

/// Decoded selector rows -- (index id, value id) per row -- of the bound sector's
/// band in each column. Row 0 is the bound sector's first row, matching the pair
/// windows' numbering.
struct SelectorPacks {
    std::vector<int, DefaultInitAllocator<int>> threeorb;   ///< 2 ints per row
    std::vector<int, DefaultInitAllocator<int>> fourorb;
};

/// Decode the bound sector's band of each selector column: the rows from its origin
/// to the next sector's origin, or to the column's end for the last sector.
SelectorPacks decode_selector_packs(const Catalog& cat);

/// The last up to kWindowSlots non-empty windows of one pair-window kind in the current
/// CSR row: slot s is buffer (slots >> 8s) & 0xff, kNoBuffer when the row holds fewer
/// than s + 1 windows. A copy window names its reference's buffer again; any other
/// window is written into a buffer no slot names, of which the kWindowSlots + 1 buffers
/// always leave one.
template <class T>
struct WindowRing {
    static constexpr uint32_t kNoBuffer = 7;
    static constexpr uint32_t kEmpty    = kNoBuffer * 0x01010101u;
    std::array<std::vector<T>, coupling::kWindowSlots + 1> buf;
    uint32_t slots = kEmpty;
};

/// Row state (R, o) of a svb_fresh_lag window kind: R = 1 + the largest id of the kind's
/// windows so far in the row, o the last id that was not fresh; (0, 0) at a row start.
struct FreshLagState {
    int64_t R = 0;
    int64_t o = 0;
};

/// Sequential decoder of the pair section, one CSR row at a time. A pair's window is
/// coded against its references, the last kWindowSlots non-empty windows of the same kind
/// earlier in the same row (see coupling::kWindowOwn), and the threeorb, oneorb and
/// fourorb kinds' own windows against their kind's FreshLagState, which every window of
/// the kind walks; so a row decodes from its first pair on and a skipped pair is still
/// decoded. The cursor keeps one WindowRing per window kind; each non-empty window
/// becomes its slot 0, the oldest dropping out past kWindowSlots. Buffers grow to the
/// longest window seen and are reused across pairs and rows, so a warm cursor allocates
/// nothing per pair. The dependency and value windows reference only their own group,
/// and the block's length prefix skips the dependency windows when only values are
/// wanted. The blob is validated at load; the cursor reads it unchecked. One cursor per
/// thread; values() and deps() stay valid until the next next() or seek_row().
class PairRowCursor {
  public:
    /// Window groups next() decodes; with neither, a pair yields key_j and shape only.
    static constexpr unsigned kDeps   = 1u;
    static constexpr unsigned kValues = 2u;

    PairRowCursor(const Catalog& cat, unsigned what);

    /// Position before the first pair of row K_i, references cleared.
    void seek_row(int K_i);
    /// Advance to the row's next pair and decode it; false past the row's end.
    bool next();
    /// Advance to the pair whose partner is K_j; false when the row holds none.
    bool find(int K_j);

    int64_t                    pair()   const { return p_; }
    int                        key_j()  const { return key_j_; }
    const coupling::PairShape& shape()  const { return *sh_; }
    const coupling::PairValues& values() const { return values_; }
    const PairDepsView&        deps()   const { return deps_; }

  private:
    const uint8_t*             base_;
    const int64_t*             row_ptr_;
    const uint8_t*             key_j_bytes_;
    const int64_t*             key_j_row_off_;
    ForPool                    shape_ref_;
    ForPool                    stream_off_;
    const coupling::PairShape* shapes_;
    unsigned                   what_;
    int                        n_gen_ = 0;   ///< FON generations the blob declares
    int64_t                    p_     = 0;
    int64_t                    end_   = 0;
    int64_t                    row_p0_ = 0;
    uint64_t                   key_j_off_ = 0;
    int                        key_j_ = -1;
    const coupling::PairShape* sh_  = nullptr;
    std::array<WindowRing<int>, coupling::kDepKinds>       dep_ring_;
    std::array<WindowRing<int64_t>, coupling::kValueKinds> val_ring_;
    std::array<FreshLagState, coupling::kValueKinds>       fresh_;
    coupling::PairValues values_;
    PairDepsView         deps_;
};

/// Loads (or returns the cached) merged catalog and binds it to the spin manifold
/// 2S = spin. units = per-geminal orbital widths; empty (default) or all-2 selects
/// reks{N}{M}.bin, else the width variant reks{N}{M}_u{w0}{w1}....bin. Throws if the
/// blob is absent, fails validation, or has no matching sector.
Catalog make_catalog(int N, int M, int spin, const std::vector<int>& units = {});

/// Loads (or returns the cached) merged reks{N}{M}.bin catalog bound to blob
/// sector 0, the lowest available 2S by sector-table order. Throws if the blob
/// is absent or fails validation.
Catalog make_catalog(int N, int M);

/// Catalog of the (N, M) active space with no configs, microstates or geminals: one
/// 2S = 0 sector with zero generations, for a run whose SA ensemble is only
/// SA_REKS_EXTRA determinants. Needs no installed blob.
Catalog make_empty_catalog(int N, int M);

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
/// none repeats them. A scheme token takes one index or several
/// ("mixed-scheme-1-2-3" = their union), each behind ':', '-', '_' or ',', and
/// defaults to scheme 0; it throws when an index is malformed, repeated, out of
/// range, or the selection is empty. Empty when the token is neither "full" nor a
/// type present in the sector.
std::vector<int> expand_config_token(const Catalog& s, const std::string& token);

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
// dimensions and the loader decodes them, so their C++ geometry is not ABI. Neither are
// the FOR pools (value rows, gamma blocks, cell/term refs, windows, factor selectors):
// their record geometry is read from the header and decoded through ForPool.
static_assert(sizeof(OccupationFactor) == 16 && alignof(OccupationFactor) == 4, "OccupationFactor");
static_assert(sizeof(FonValue) == 12 && alignof(FonValue) == 4, "FonValue");
static_assert(sizeof(Coeff) == 8 && alignof(Coeff) == 8, "Coeff");
static_assert(sizeof(CellIndex) == 8 && alignof(CellIndex) == 4, "CellIndex");
static_assert(sizeof(GeminalTemplate) == 12 && alignof(GeminalTemplate) == 4, "GeminalTemplate");
static_assert(sizeof(LagrangianPair) == 8 && alignof(LagrangianPair) == 4, "LagrangianPair");
static_assert(sizeof(coupling::ThreeOrbIndex) == 12 && alignof(coupling::ThreeOrbIndex) == 4, "ThreeOrbIndex");
static_assert(sizeof(coupling::FourOrbIndex) == 16 && alignof(coupling::FourOrbIndex) == 4, "FourOrbIndex");
static_assert(sizeof(WeightCell) == 12 && alignof(WeightCell) == 4, "WeightCell");
static_assert(offsetof(WeightCell, cell_n) == 8, "WeightCell.cell_n");
static_assert(sizeof(SharedDetHolder) == 12 && alignof(SharedDetHolder) == 4, "SharedDetHolder");
static_assert(offsetof(SharedDetHolder, config) == 8, "SharedDetHolder.config");
static_assert(sizeof(SharedDetTerm) == 12 && alignof(SharedDetTerm) == 4, "SharedDetTerm");
static_assert(offsetof(SharedDetTerm, coeff) == 8, "SharedDetTerm.coeff");
static_assert(sizeof(Tile) == 8 && alignof(Tile) == 4, "Tile");
static_assert(sizeof(ConfigMeta) == 8 && alignof(ConfigMeta) == 4, "ConfigMeta");
static_assert(offsetof(ConfigMeta, scheme) == 4 && offsetof(ConfigMeta, n_psi1) == 6 &&
              offsetof(ConfigMeta, n_psi2) == 7, "ConfigMeta field offsets");
static_assert(sizeof(SectorEntry) == 120 && alignof(SectorEntry) == 8, "SectorEntry");
static_assert(offsetof(SectorEntry, off_sa_default) == 24, "SectorEntry.off_sa_default");
// make_catalog memcpy's the header out of the blob by sizeof, so its size/layout is ABI.
static_assert(sizeof(CatalogData) == 1096 && alignof(CatalogData) == 8, "CatalogData");
static_assert(std::is_trivially_copyable<CatalogData>::value, "CatalogData trivially copyable");
static_assert(kFactorLinear == 0 && kFactorRadical == 1 && kFactorInterp == 2, "FactorKind values");

}  // namespace studio
}  // namespace reks
}  // namespace psi
