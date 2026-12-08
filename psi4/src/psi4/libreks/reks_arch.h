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

#include <algorithm>
#include <array>
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <initializer_list>
#include <memory>
#include <new>
#include <span>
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
    /// s[i] = +-1 root sign of the i-th orbital, same order as n: FON atom a_i = s[i] sqrt(n[i]).
    std::array<double, kMaxGemOrb> s{};
    /// Width-2 geminals only: leaves s and the tail of n untouched, so sum_i n[i] = 2 breaks for width > 2.
    void set_pair(double x) { n[0] = x; n[1] = 2.0 - x; }
};

/// One FON free variable: occupation comp in [0, width(g)-1) of FON cell g (a geminal slot
/// in the symbol space). The dependent occupation n_{width-1} = 2 - sum of free vars is not a DOF.
struct FonDof { int g; int comp; };

/// A FON symbol (gen, g) a family reads and the cell c of layers[gen] that holds the family's FON.
struct FonCell {
    int gen;
    int g;
    int c;
};

/// FON families of one run sector, from the catalog's config_family column. A family is a root config
/// and the configs that differ from it only in closed-unit states; its FON cells are the symbols
/// (gen, g) its members read. Families ascend by root. The first family reading (gen, g) holds the
/// primary cell c = g of layers[gen]; every later family reading it holds a cell past n_geminals, so a
/// catalog whose symbols are each read by one family has c = g for every cell.
struct FonFamilies {
    struct Family {
        int  root;         ///< run config id of the root
        int  cell_off;     ///< cells [cell_off, cell_off + cell_n)
        int  cell_n;
        bool primary;      ///< every cell is the primary cell of its symbol
    };
    int K0 = 0;                                         ///< run config id of the sector's first config
    std::vector<int>                       family_of;   ///< [K - K0] -> family
    std::vector<Family>                    families;
    std::vector<FonCell>                   cells;       ///< per family, ascending (gen, g)
    std::array<std::vector<int>, kMaxGen>  cell_slot;    ///< [gen][c] -> geminal slot g
    std::array<std::vector<int>, kMaxGen>  cell_family;  ///< [gen][c] -> family; -1: no config reads the symbol
    std::array<std::vector<int>, kMaxGen>  cell_width;   ///< [gen][c] -> width of slot cell_slot[gen][c]

    int family(int K) const { return family_of[K - K0]; }
    const Family& of(int K) const { return families[family_of[K - K0]]; }
    int n_cells(int gen) const { return static_cast<int>(cell_slot[gen].size()); }
    int slot(int gen, int c) const { return cell_slot[gen][c]; }
    int width(int gen, int c) const { return cell_width[gen][c]; }
    /// Root of the family holding cell c of generation gen; -1 for a symbol no config reads.
    int cell_root(int gen, int c) const {
        const int f = cell_family[gen][c];
        return f < 0 ? -1 : families[f].root;
    }
    /// Cells of generation gen grouped by family, families ascending, cell order kept within a group.
    std::vector<std::vector<int>> by_family(int gen, const std::vector<int>& cells) const {
        std::vector<std::vector<int>> groups;
        std::vector<int> fams;
        for (int c : cells) fams.push_back(cell_family[gen][c]);
        std::sort(fams.begin(), fams.end());
        fams.erase(std::unique(fams.begin(), fams.end()), fams.end());
        groups.resize(fams.size());
        for (int c : cells)
            groups[std::lower_bound(fams.begin(), fams.end(), cell_family[gen][c]) - fams.begin()].push_back(c);
        return groups;
    }
    /// Cells of generation gen in exported-column order: ascending slot, then ascending root.
    std::vector<int> column_order(int gen, std::vector<int> cells) const {
        std::sort(cells.begin(), cells.end(), [&](int a, int b) {
            return slot(gen, a) != slot(gen, b) ? slot(gen, a) < slot(gen, b) : cell_root(gen, a) < cell_root(gen, b);
        });
        return cells;
    }
};

struct FONSnapshot {
    /// Generation-indexed FON storage: layers[gen][c] is the FON of cell c in generation gen
    /// (gen = openness order: 0=n PPS, 1=m OSS, 2=u DOSS, ...). Without families c is the
    /// geminal slot; with families, see FonFamilies.
    std::array<std::vector<GeminalFON>, kMaxGen> layers;
    /// The cells' families; null for a snapshot over the symbol space.
    std::shared_ptr<const FonFamilies>           families;
};

/// The FONs one family reads: symbol (gen, g) -> layers[gen][id(gen, g)] of the snapshot. A symbol
/// outside the family reads its primary cell, c = g.
struct FamilyFons {
    const FONSnapshot* fons;
    const FonCell*     cell;
    int                n;
    int id(int gen, int g) const {
        for (int i = 0; i < n; ++i)
            if (cell[i].g == g && cell[i].gen == gen) return cell[i].c;
        return g;
    }
};

/// FamilyFons of the family of run config K.
inline FamilyFons family_fons(const FONSnapshot& fons, int K) {
    const FonFamilies::Family& f = fons.families->of(K);
    return FamilyFons{ &fons, fons.families->cells.data() + f.cell_off, f.cell_n };
}

/// True when run config K reads cells of its family past the primary ones; false for a snapshot without families
/// or a primary family, which reads every symbol at its own slot.
inline bool reads_family_cells(const FONSnapshot& fons, int K) {
    return fons.families && !fons.families->of(K).primary;
}

/// Calls fn(FamilyFons of K) when K reads family cells (reads_family_cells), fn(fons) otherwise.
template <class Fn>
inline decltype(auto) visit_family_fons(const FONSnapshot& fons, int K, Fn&& fn) {
    if (reads_family_cells(fons, K)) return fn(family_fons(fons, K));
    return fn(fons);
}

/// visit_family_fons with the reader's factor cache: fn(fons, symbol_cache) over the symbol space,
/// fn(FamilyFons of K, nullptr) for a non-primary family, whose cells past n_geminals symbol_cache does not hold.
template <class Fn>
inline decltype(auto) with_reader_cache(const FONSnapshot& fons, int K, const double* symbol_cache, Fn&& fn) {
    if (reads_family_cells(fons, K)) return fn(family_fons(fons, K), nullptr);
    return fn(fons, symbol_cache);
}

/// Cell id of symbol (gen, g) and the FON of cell id of generation gen, for both readers.
inline int fon_cell_id(const FONSnapshot&, int, int g) { return g; }
inline int fon_cell_id(const FamilyFons& v, int gen, int g) { return v.id(gen, g); }
inline const GeminalFON& fon_at(const FONSnapshot& f, int gen, int c) { return f.layers[gen][c]; }
inline const GeminalFON& fon_at(const FamilyFons& v, int gen, int c) { return v.fons->layers[gen][c]; }
/// Cell of symbol (gen, g) read by run config K: its family's cell, g for a snapshot without families.
inline int fon_cell_of(const FONSnapshot& fons, int K, int gen, int g) {
    return fons.families ? family_fons(fons, K).id(gen, g) : g;
}
/// Widths of the cells of generation gen: the family cell widths, geminal_widths for a snapshot without families.
inline const std::vector<int>& fon_cell_widths(const FONSnapshot& fons, const std::vector<int>& geminal_widths,
                                               int gen) {
    return fons.families ? fons.families->cell_width[gen] : geminal_widths;
}
/// Width of cell c of generation gen.
inline int fon_cell_width(const FONSnapshot& fons, const std::vector<int>& geminal_widths, int gen, int c) {
    return fon_cell_widths(fons, geminal_widths, gen)[c];
}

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

/// Packed occupations of a microstate, alpha | beta << n_active (bit i = orbital i occupied).
inline uint64_t microstate_key(const Microstate& m, int n_active) {
    uint64_t key = 0;
    for (int i = 0; i < n_active; ++i)
        key |= (static_cast<uint64_t>(m.alpha[i] != 0) << i) |
               (static_cast<uint64_t>(m.beta[i] != 0) << (n_active + i));
    return key;
}

/// Geminal g spans orb_n (its width, >= 2) active orbitals listed at
/// geminal_orbitals[orb_off .. orb_off+orb_n), orb_off an element index and not a byte
/// offset, and holds n_electrons of them (2: electron geminal; 2*orb_n - 2: hole
/// geminal); scheme groups geminals sharing a coupling pattern (scheme 0 = canonical SCF
/// pairs).
struct GeminalTemplate {
    int scheme      = 0;
    int orb_off     = 0;
    int orb_n       = 0;
    int n_electrons = 0;
};

/// Doublet unit of a scheme (at most one row per scheme): orb_n orbitals at
/// geminal_orbitals[orb_off .. orb_off+orb_n) holding n_electrons (1: electron doublet,
/// the SOMO at orb_n = 1; 2*orb_n - 1: hole doublet). It carries no FON variable.
struct DoubletTemplate {
    int scheme      = 0;
    int orb_off     = 0;
    int orb_n       = 0;
    int n_electrons = 0;
};

/// True for a hole unit: one holding more electrons than orbitals.
template <class Row>
inline bool is_hole_unit(const Row& t) {
    return t.orb_n >= 2 && t.n_electrons > t.orb_n;
}

/// Window slot of a doublet's aufbau placement: electron doublet 0 (first orbital), hole
/// doublet orb_n - 1 (last orbital).
inline int doublet_aufbau_slot(const DoubletTemplate& d) { return is_hole_unit(d) ? d.orb_n - 1 : 0; }

/// Default root signs of a geminal in unit order (catalog layout): electron
/// (+1, -1, ..., -1), hole (-1, ..., -1, +1); the tail beyond the width is +1.
inline std::array<double, kMaxGemOrb> default_root_signs(const GeminalTemplate& t) {
    std::array<double, kMaxGemOrb> s;
    s.fill(1.0);
    const bool hole = is_hole_unit(t);
    for (int i = 0; i < t.orb_n; ++i) s[i] = (hole ? i == t.orb_n - 1 : i == 0) ? 1.0 : -1.0;
    return s;
}

/// Reference FON of a unit: n[j] = 2/w over its width, default root signs.
inline GeminalFON reference_fon(const GeminalTemplate& t) {
    GeminalFON x;
    for (int j = 0; j < t.orb_n; ++j) x.n[j] = 2.0 / t.orb_n;
    x.s = default_root_signs(t);
    return x;
}

/// Closed-state frame of a unit of width w at FON x, column-major w x (1 + w(w-1)/2):
///   column 0      root            a / sqrt2,
///   column k >= 1 partner (i, j)  s0_j (a_j e_i - a_i e_j) / sqrt2,  (i, j) the k-th pair in lex order,
/// a_i = x.s_i sqrt(x.n_i) (hole occupations for a hole unit), s0 = default_root_signs of the unit.
/// M M^T = I at every x with sum_i x.n_i = 2.
std::vector<double> unit_frame(const GeminalFON& x, const std::array<double, kMaxGemOrb>& s0, int w);

/// R(x1 -> x2) = M(x1)^T M(x2), square of order 1 + w(w-1)/2, column-major: M(x2) = M(x1) R.
std::vector<double> unit_rotation(const GeminalFON& x1, const GeminalFON& x2,
                                  const std::array<double, kMaxGemOrb>& s0, int w);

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

/// FON family of a config: root = file config id of the family member with every closed unit at its root;
/// state[u] over the geminal templates of the config's scheme in template order: 0 root, k = partner on the
/// sub-pair (i,j) of lex order k (pair unit: 1 = Psi_2), kOpenUnit not a rotating closed unit or padding.
struct ConfigFamily {
    static constexpr uint8_t kOpenUnit = 255;
    int32_t root;
    uint8_t state[8];
};

/// One spin manifold of the merged (N,M) catalog. Configs of sector b occupy the
/// global block [config_start, config_start + config_count), in SI enumeration order.
/// Sectors are ordered ascending spin2; sector 0 is the lowest 2S.
///
/// Pools that grow with the config pairs are numbered per sector, from zero at
/// each sector's own first row; add the matching base_* for an absolute index.
/// Origins ascend with the sector index, and sector 0 starts every pool at 0.
struct SectorEntry {
    int      spin2;          ///< total spin as 2S for this manifold
    int      config_start;   ///< global config index of the first config in this sector
    int      config_count;   ///< number of configs in this sector
    int      n_generations;  ///< FON generations of this sector's configs
    uint64_t base_msenergy_value;     ///< row origin in msenergy_value
    uint64_t base_threeorb_index;
    uint64_t base_threeorb_value;
    uint64_t base_threeorb_selector;   ///< ROW origin in threeorb_selector (index id, value id per row)
    uint64_t base_fourorb_index;
    uint64_t base_fourorb_value;
    uint64_t base_fourorb_selector;    ///< ROW origin in fourorb_selector (index id, value id per row)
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

// A one-particle gamma block keyed (K_i, K_j); K_i is the CSR row (see GammaBlocks).
struct GammaBlock { int64_t cell_off; int key_j; int cell_n; };

// The gamma-block FOR pool of one catalog file, fields (cell_off, key_j, cell_n), with its
// CSR row pointer over K_i. Config ids in and out are run K = file K + k_shift: the blocks
// of run config K are rows [row_begin(K), row_end(K)), key_j ascending inside a row.
struct GammaBlocks {
    ForPool        pool;
    const int64_t* row_ptr = nullptr;
    int            k_shift = 0;
    bool empty() const { return pool.empty() || row_ptr == nullptr; }
    int64_t row_begin(int K) const { return row_ptr[K - k_shift]; }
    int64_t row_end(int K)   const { return row_ptr[K - k_shift + 1]; }
    GammaBlock operator[](int64_t r) const {
        return GammaBlock{pool.at(r, 0), static_cast<int>(pool.at(r, 1)) + k_shift,
                          static_cast<int>(pool.at(r, 2))};
    }
    int key_j(int64_t r) const { return static_cast<int>(pool.at(r, 1)) + k_shift; }
};

// One evaluated RDM cell at flat position pq = p*N + q; operator< sorts a
// block into ascending (p, q) order.
struct RdmCell {
    int    pq;
    double val;
    bool operator<(const RdmCell& o) const { return pq < o.pq; }
};

// One config that expands over shared determinant D, with the term holding its
// coefficient c_{config,D}. The determinants are the CSR rows (see SharedDets), so the
// config pairs of the derivative-coupling channel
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

// Shared-determinant tables of one catalog file, held by determinant: the holders of
// determinant d are [row_begin(d), row_end(d)); config(h) is holder h's config as run
// K = file K + k_shift, term(h) its row of shared_det_term.
struct SharedDets {
    const int64_t*         row_ptr = nullptr;
    const SharedDetHolder* holder  = nullptr;
    int                    n_rows  = 0;   ///< determinants
    int                    k_shift = 0;
    bool    empty() const { return row_ptr == nullptr || holder == nullptr; }
    int64_t row_begin(int d) const { return row_ptr[d]; }
    int64_t row_end(int d)   const { return row_ptr[d + 1]; }
    int     config(int64_t h) const { return holder[h].config + k_shift; }
    int64_t term(int64_t h)   const { return holder[h].term; }
};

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

/// Rounding depth of one weight C = coeff prod_f phi_f (eval_weight), u the unit roundoff; to first
/// order in u: |fl(C) - C| <= p u |C| with
///   p = fon_n + 1 + sum_radical ((w - 1)/2 + 1) + sum_interp (w + 2 |ln x|),
/// w the factor's window, x = prod of its occupations; for occupations >= margin (margin < 1/2) and
/// x <= 1 (f_interp), |ln x| <= w |ln margin|. Over a set of terms
///   fixed = max (fon_n + 1 + sum_radical ((w - 1)/2 + 1) + sum_interp w),  per_log = max sum_interp 2 w,
/// and P(margin) = fixed + per_log |ln margin| >= p of every term.
/// Not covered: the rounding of a wide geminal's dependent occupation n_{w-1} = 2 - sum of its free
/// ones (write_free_fons), whose effect on E scales with the multiplier of the sum facet.
struct WeightDepth {
    double fixed   = 0.0;
    double per_log = 0.0;
};

/// Allocator whose resize leaves new elements default-initialised (no zero fill), so the pages
/// are first touched by the threads that later write them. Storage is aligned to kCacheLine bytes.
template <class T>
struct DefaultInitAllocator {
    using value_type = T;
    static constexpr std::size_t kCacheLine = 64;
    DefaultInitAllocator() = default;
    template <class U>
    DefaultInitAllocator(const DefaultInitAllocator<U>&) noexcept {}
    T* allocate(std::size_t n) {
        return static_cast<T*>(::operator new(n * sizeof(T), std::align_val_t(kCacheLine)));
    }
    void deallocate(T* p, std::size_t) noexcept { ::operator delete(p, std::align_val_t(kCacheLine)); }
    template <class U>
    void construct(U* p) noexcept { ::new (static_cast<void*>(p)) U; }
    template <class U, class... A>
    void construct(U* p, A&&... a) { ::new (static_cast<void*>(p)) U(std::forward<A>(a)...); }
    template <class U>
    bool operator==(const DefaultInitAllocator<U>&) const noexcept { return true; }
};

/// Vector whose resize leaves the elements uninitialized (DefaultInitAllocator).
template <class T>
using UninitVector = std::vector<T, DefaultInitAllocator<T>>;

/// Decoded rows of one selector column pair: row t joins index id index_at(t) to value
/// id value_at(t). Index ids are held in index16 when the file's index pool count fits
/// uint16 (narrow), else in index32; value ids in value64 when the value pool count
/// exceeds the uint32 range (wide), else in value32.
struct SelectorColumns {
    UninitVector<uint16_t> index16;
    UninitVector<int>      index32;
    UninitVector<uint32_t> value32;
    UninitVector<int64_t>  value64;
    bool narrow = false;
    bool wide = false;
    int index_at(int64_t t) const { return narrow ? index16[t] : index32[t]; }
    int64_t value_at(int64_t t) const { return wide ? value64[t] : value32[t]; }
};

/// Decoded selector rows of the bound sector's band in each column. Row 0 is the
/// bound sector's first row, matching the pair windows' numbering.
struct SelectorPacks {
    SelectorColumns threeorb;
    SelectorColumns fourorb;
    int n_threeorb_index = 0;   ///< 1 + the largest index id the threeorb rows name
    int n_fourorb_index  = 0;   ///< 1 + the largest index id the fourorb rows name
};

// Off-diagonal H_ij = <K_i|H|K_j> coupling IR: 4-channel decomposition
// (microstate energy, three-orbital, four-orbital, overlap-FON).
namespace coupling {

// A value-row FOR pool, fields (window, coeff). window is a factor_window id counted
// from the owning sector's base_factor_window, coeff a row of coeff_palette.
struct ValueRows {
    ForPool pool;
    bool    empty() const { return pool.empty(); }
    int64_t window(int64_t r) const { return pool.at(r, 0); }
    int     coeff(int64_t r)  const { return static_cast<int>(pool.at(r, 1)); }
};

// One decoded value row: its palette coefficient and its FON window, the factor
// selector rows factor_ref[fon_off .. fon_off + fon_n).
struct ValTerm { double coeff; int64_t fon_off; int fon_n; };

// coeff * prod(fons) * X[index], X the value of the threeorb_index row (threeorb_values).
struct ThreeOrbTerm { int index; double coeff; int64_t fon_off; int fon_n; };
// coeff * prod(fons) * (p,q|r,s)   spatial Mulliken active-orbital ERI; index is the
// fourorb_index row.
struct FourOrbTerm { int index; int p; int q; int r; int s;
                     double coeff; int64_t fon_off; int fon_n; };

// Index part of a three-orbital coupling on active p <= q, the sum over its halves (for_each_half)
//   X = sum_h w_h F^{spin_h}_{L_h}(p,q),
//   spin 1 F^alpha, 2 F^beta, 3 F^alpha - F^beta, 4 F^beta - F^alpha,
//   F^sigma_L(p,q) = h_pq + core + sum_{r in L} [(pq|rr) - delta_{sigma_r sigma} (pr|rq)] (+ XC);
// joined to its value row via an (index id, value id) selector row.
// K1 row: the halves (microstate1, spin1), (microstate2, spin2) at w = 1/2, its ket and bra determinants
// (F^alpha of a mirror determinant is F^beta of the stored one). K2b row of common orbital r (opposite-spin
// double replacement on r, p, q): microstate1 = -1 - r, spin1 = microstate2 = spin2 = 0, p < q; its halves are
// k2b_rows[k2b_ptr[r] .. k2b_ptr[r + 1]).
struct ThreeOrbIndex { int microstate1; int p; int q; int spin1; int microstate2; int spin2; };

// One half of the K2b list of a common orbital r: file microstate id L (a head row), spin code 3 or 4 on the
// stored row, weight w;  K2b(r; p, q) = sum_h w_h kSpinSign[spin_h] . (F^alpha, F^beta)_{L_h}(p,q).
struct K2bHalf { int32_t microstate; int32_t spin; double w; };

// Signs of (F^alpha, F^beta) by spin code 1-4: 1 F^alpha, 2 F^beta, 3 F^alpha - F^beta,
// 4 F^beta - F^alpha.
inline constexpr int kSpinSign[5][2] = {{0, 0}, {1, 0}, {0, 1}, {1, -1}, {-1, 1}};

// Active Fock element (p, q) of microstate row `row` of fock_act (per row: F^alpha block,
// then F^beta block, n_active^2 each, row-major) by spin code (kSpinSign).
inline double active_fock(const std::vector<double>& fock_act, int row, int n_active, int spin, int p,
                          int q) {
    const size_t na2 = static_cast<size_t>(n_active) * n_active;
    const double* Fa = fock_act.data() + static_cast<size_t>(row) * 2 * na2;
    const size_t pq = static_cast<size_t>(p) * n_active + q;
    return kSpinSign[spin][0] * Fa[pq] + kSpinSign[spin][1] * Fa[na2 + pq];
}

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
    const int64_t*          k2b_ptr        = nullptr;   ///< n_active_orbitals + 1 bounds of the K2b lists
    const K2bHalf*          k2b_rows       = nullptr;
    ValueRows               threeorb_value;
    const FourOrbIndex*     fourorb_index  = nullptr;
    ValueRows               fourorb_value;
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

// fn(L, spin, w) for every half (L, spin, w) of the three-orbital index row ip of pools cp.
template <class Fn>
inline void for_each_half(const ThreeOrbIndex& ip, const CouplingPools& cp, Fn&& fn) {
    if (ip.microstate1 >= 0) {
        fn(ip.microstate1, ip.spin1, 0.5);
        fn(ip.microstate2, ip.spin2, 0.5);
        return;
    }
    const int r = -1 - ip.microstate1;
    for (int64_t h = cp.k2b_ptr[r]; h < cp.k2b_ptr[r + 1]; ++h) {
        const K2bHalf& k = cp.k2b_rows[h];
        fn(static_cast<int>(k.microstate), static_cast<int>(k.spin), k.w);
    }
}

// Reassemble a three-orbital row from its index and value pools, selected by the
// (index id, value id) selector row t.
inline ThreeOrbTerm gather_threeorb(const CouplingPools& cp, const SelectorColumns& sel,
                                    int64_t t) {
    const int     id = sel.index_at(t);
    const ValTerm v  = cp.val(cp.threeorb_value, sel.value_at(t));
    return ThreeOrbTerm{id, v.coeff, v.fon_off, v.fon_n};
}

// Same for a four-orbital row: (p,q,r,s) comes from the fourorb_index row.
inline FourOrbTerm gather_fourorb(const CouplingPools& cp, const SelectorColumns& sel, int64_t t) {
    const int           id = sel.index_at(t);
    const FourOrbIndex& ip = cp.fourorb_index[id];
    const ValTerm       v  = cp.val(cp.fourorb_value, sel.value_at(t));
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
/// Value window kinds, in stream order: msenergy, threeorb, fourorb, overlap.
inline constexpr int kValueKinds = 4;

/// Count and mode tuple a pair's windows follow, in pair-window order; pairs with
/// identical tuples share one row via pair_shape_ref.
struct PairShape {
    int damped;               // pair coupled through the four-orbital channel alone; damped
    PairDeps deps;            // the three dependency windows: microstates, geminals, tiles
    int n_msenergy_ref;       // (L, value id) elements; 2*n_msenergy_ref ints in the window
    int n_threeorb_ref, n_fourorb_ref, n_overlap_ref;
    std::array<int8_t, kDepKinds>   dep_mode{};     // window mode per dependency kind
    std::array<int8_t, kValueKinds> value_mode{};   // window mode per value kind (msenergy: kMs*)
};

/// The four value channels of one pair, decoded out of its varint block. Ids are
/// sector-local rows of the bound sector's pools.
struct PairValues {
    I64Span msenergy_ref;     ///< 2*n_msenergy_ref ints: (L, value id) pairs into msenergy_value
    I64Span threeorb_ref;     ///< selector rows of threeorb_selector
    I64Span fourorb_ref;      ///< selector rows of fourorb_selector
    I64Span overlap_ref;      ///< rows of overlap_value
};

}  // namespace coupling

// Offset-ABI catalog header (POD, trivially-copyable): counts are int64, and byte
// offsets are ABSOLUTE from the blob base with an empty pool at offset 0. A count is stored only where nothing else
// gives it: a pool's extent is what its references reach (the last selector id, the
// last window end, the last CSR boundary), so no reader here needs the rest.
struct CatalogData {
    int64_t n_microstates;
    int64_t n_configs;
    int64_t n_geminals;              ///< slot g names a (scheme, pair), generation-independent
    int64_t n_generations;           ///< FON generations, max over sectors (per-sector count in SectorEntry)
    int64_t n_active_orbitals;
    int64_t n_electrons;             ///< active electrons; N==M variants have n_electrons == n_active_orbitals

    uint64_t label_table_off;        ///< byte offset of the label table; labels relative to it

    uint64_t off_microstates;        // count n_microstates
    uint64_t off_geminal_templates;  // count n_geminals
    // geminal_orbitals backs the per-unit orbital windows (GeminalTemplate and
    // DoubletTemplate orb_off/orb_n): active-orbital indices in [0, n_active_orbitals),
    // one contiguous run per template row; its length is the sum of all row widths.
    uint64_t off_geminal_orbitals;
    int64_t  n_doublet_templates;    ///< 0 or the number of schemes
    uint64_t off_doublet_templates;
    uint64_t off_config_dep;        // count n_configs (ConfigDep records)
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
    int64_t  n_pair_shape;    uint64_t off_pair_shape;    // (13 + 2*n_generations) int32 per shape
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
    int64_t  n_msenergy_value;  uint64_t off_msenergy_value;  uint64_t offb_msenergy_value;
    int64_t  based_msenergy_value;
    int64_t  w_msenergy_value_window;  int64_t w_msenergy_value_coeff;
    int64_t  n_overlap_value;  uint64_t off_overlap_value;  uint64_t offb_overlap_value;
    int64_t  based_overlap_value;
    int64_t  w_overlap_value_window;  int64_t w_overlap_value_coeff;
    // Diagonal overlap: S_KK = sum over the overlap_value rows diag_overlap_ref[row_ptr[k] ..
    // row_ptr[k+1]) of coeff * prod(window), ids local to config k's sector; no row is empty.
    uint64_t off_diag_overlap_row_ptr;                    // int64[n_configs + 1], CSR over k
    uint64_t off_diag_overlap_ref;  uint64_t offb_diag_overlap_ref;  int64_t based_diag_overlap_ref;
    int64_t  w_diag_overlap_ref;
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

    // Spin density per unit M_S of the 2S > 0 sectors, same block layout as gamma, diagonal
    // blocks included: Qt^{jk}_{pq} = (1/S) <j,S| E^alpha_pq - E^beta_pq |k,S>, Q(M_S) = M_S Qt,
    // Qt^{kj} = (Qt^{jk})^T, sum_p Qt^{jk}_pp = 2 S_jk. Empty (offset 0) for 2S = 0.
    int64_t  n_spin_gamma_block;
    uint64_t off_spin_gamma_row_ptr;                      // int64[n_configs + 1], CSR over K_i
    uint64_t off_spin_gamma_block;  uint64_t offb_spin_gamma_block;  int64_t based_spin_gamma_block;
    int64_t  w_spin_gamma_block_cell_off;  int64_t w_spin_gamma_block_key_j;
    int64_t  w_spin_gamma_block_cell_n;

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

    // Inter-geminal dressing record, dH = C B G B^T C^T, G = blockdiag_b (E0 - H_QQ^b)^-1 (reks_layout.json
    // _dress_doc); every field 0 when dress_present is 0. Microstate rows [dress_ms_begin, + n_dress_ms) and tile
    // rows [dress_tile_begin, + n_dress_tile) extend the Microstate and tile_palette pools past the head counts.
    int64_t  dress_present;
    int64_t  dress_ms_begin;    int64_t n_dress_ms;
    int64_t  dress_tile_begin;  int64_t n_dress_tile;
    int64_t  n_dress_q;  int64_t n_dress_block;  int64_t n_dress_d;
    uint64_t off_dress_q_ms;                              // int32[n_dress_q], file L of canon(q)
    uint64_t off_dress_block;                             // DressBlock[n_dress_block]
    // dress_hq: the pair-section column set over n_dress_d + n_dress_q rows (B rows d, then H_QQ rows q).
    int64_t  n_dress_hq_pairs;
    uint64_t off_dress_hq_row_ptr;
    uint64_t off_dress_hq_key_j;  uint64_t dress_hq_key_j_bytes;  uint64_t off_dress_hq_key_j_row_off;
    uint64_t off_dress_hq_shape_ref;  uint64_t offb_dress_hq_shape_ref;  int64_t based_dress_hq_shape_ref;
    int64_t  w_dress_hq_shape_ref;
    uint64_t off_dress_hq_stream_off;  uint64_t offb_dress_hq_stream_off;  int64_t based_dress_hq_stream_off;
    int64_t  w_dress_hq_stream_off;
    int64_t  n_dress_hq_shape;  uint64_t off_dress_hq_shape;
    uint64_t off_dress_hq_stream;  uint64_t dress_hq_stream_bytes;
    int64_t  n_dress_deps_microstate;  uint64_t off_dress_deps_microstate;   // int32, file L
    int64_t  n_dress_deps_tile;  uint64_t off_dress_deps_tile;               // int32, file tile ids
    uint64_t off_dress_c_row_ptr;                         // int64[n_configs + 1], CSR over file K
    uint64_t off_dress_c_entry;  uint64_t offb_dress_c_entry;  int64_t based_dress_c_entry;
    int64_t  w_dress_c_entry_d;  int64_t w_dress_c_entry_coeff;  int64_t w_dress_c_entry_window;
    int64_t  n_dress_factor;  uint64_t off_dress_factor;
    uint64_t off_dress_factor_ref;  uint64_t offb_dress_factor_ref;  int64_t based_dress_factor_ref;
    int64_t  w_dress_factor_ref;
    int64_t  n_dress_factor_window;
    uint64_t off_dress_factor_window;  uint64_t offb_dress_factor_window;  int64_t based_dress_factor_window;
    int64_t  w_dress_factor_window;
    int64_t  n_dress_threeorb_index;  uint64_t off_dress_threeorb_index;
    int64_t  n_dress_threeorb_value;  uint64_t off_dress_threeorb_value;  uint64_t offb_dress_threeorb_value;
    int64_t  based_dress_threeorb_value;
    int64_t  w_dress_threeorb_value_window;  int64_t w_dress_threeorb_value_coeff;
    int64_t  n_dress_threeorb_selector;  uint64_t off_dress_threeorb_selector;  int64_t dress_threeorb_selector_bytes;
    int64_t  n_dress_fourorb_index;  uint64_t off_dress_fourorb_index;
    int64_t  n_dress_fourorb_value;  uint64_t off_dress_fourorb_value;  uint64_t offb_dress_fourorb_value;
    int64_t  based_dress_fourorb_value;
    int64_t  w_dress_fourorb_value_window;  int64_t w_dress_fourorb_value_coeff;
    int64_t  n_dress_fourorb_selector;  uint64_t off_dress_fourorb_selector;  int64_t dress_fourorb_selector_bytes;
    int64_t  n_dress_msenergy_value;  uint64_t off_dress_msenergy_value;  uint64_t offb_dress_msenergy_value;
    int64_t  based_dress_msenergy_value;
    int64_t  w_dress_msenergy_value_window;  int64_t w_dress_msenergy_value_coeff;
    uint64_t off_dress_fon_value;
    uint64_t off_dress_fon_value_ref;
    int64_t  n_dress_coeff_palette;  uint64_t off_dress_coeff_palette;

    // K2b lists: int64 k2b_half_ptr[n_active_orbitals + 1], then the K2bHalf rows; the halves of common
    // orbital r are rows [ptr[r], ptr[r + 1]).
    uint64_t off_k2b_half;

    uint64_t off_config_family;      // count n_configs (ConfigFamily records)
};

/// Class block of the dressing's Q determinants q in [q_begin, q_end): donor and acceptor geminal
/// of scheme 0; bit g of open_bits set iff spectator geminal g is open.
struct DressBlock { int donor; int acceptor; int open_bits; int q_begin; int q_end; };

/// Read-only bytes of one catalog file, mapped or held on the heap (reks_arch.cc).
class MappedBlob;

/// One installed catalog file: its bytes, a copy of its header, the three pools it sizes by
/// its own dimensions widened at load, and its place in the run numbering: run config
/// K = file config K + k_shift, its spin manifolds the shelf sectors [sector_begin,
/// sector_end). Every id read from its pools and its pair stream is in the file's own
/// numbering. Offsets in the header are absolute from base, an empty pool at offset 0.
struct CatalogFile {
    std::string                       path;
    std::shared_ptr<const MappedBlob> blob;            ///< owner of the bytes at base
    const uint8_t*                    base = nullptr;  ///< blob root
    CatalogData                       hdr{};
    std::vector<Microstate>           microstates;
    std::vector<ConfigDep>            config_dep;
    std::vector<coupling::PairShape>  pair_shape;
    /// Blob offset of the value column of each selector region (past its index column).
    uint64_t threeorb_value_off = 0;
    uint64_t fourorb_value_off  = 0;
    int      k_shift      = 0;
    int      sector_begin = 0;
    int      sector_end   = 0;
    /// Loaded for a dressed SI run and carrying the dressing record (hdr.dress_present): its record and tails are
    /// read.
    bool     dressed       = false;
    /// File microstate and tile extents of the run: the head counts, plus the dressing tails when `dressed`.
    int64_t  n_file_microstates = 0;
    int64_t  n_file_tiles       = 0;
    /// Dressing record of a dressed file: its pair-shape palette widened as pair_shape, and the blob offsets of
    /// the value columns of its two selector regions.
    std::vector<coupling::PairShape> dress_shape;
    uint64_t dress_threeorb_value_off = 0;
    uint64_t dress_fourorb_value_off  = 0;
    /// File microstate id -> run L, and file tile id -> run tile; empty when the file
    /// numbers them as the run does.
    std::vector<int> l_run;
    std::vector<int> t_run;
    /// cell_index with every weight cell (q == -1) naming its run L, p := l_run[p];
    /// empty when l_run is.
    std::vector<CellIndex> cell_index_run;

    /// Catalog sections prefetch reads, by need:
    ///   load         threeorb_index, K2b lists, cell_index, tile_palette, diagonal overlap and
    ///                spin-density row pointers, whole;
    ///   weights      weight cells, config meta and diagonal overlap rows of the configs; when
    ///                they fill their sector, also the block pools, factor, coefficient palette
    ///                and FON value pools, whole;
    ///   pairs        pair rows of the configs: row pointer, key stream and row offsets, shape
    ///                ref, stream offsets, stream;
    ///   couplings    when the configs fill their sector: its band of the value and index
    ///                pools, factor_window and factor_ref;
    ///   gamma        transition-RDM blocks of the configs; spin_gamma the spin-density blocks;
    ///   shared_dets  shared-determinant tables, factor_window and factor_ref, whole;
    ///   dress        the dressing pools whole (the dress_hq stream and the 8 bytes past it) and the microstate
    ///                and tile tails.
    enum class Need { load, weights, pairs, couplings, gamma, spin_gamma, shared_dets, dress };
    /// Reads the sections `need` names into process memory with parallel pread; base and
    /// every offset stay as they are, and a byte no request covers reads from the file
    /// mapping. file_K: ascending configs of file sector file_sector, in file numbering;
    /// load and shared_dets read neither. Called where no reader of the blob is active;
    /// throws inside a parallel region.
    void prefetch(Need need, int file_sector, std::span<const int> file_K = {}) const;
    /// Bytes [lo, hi) of the blob in a heap buffer followed by 8 zero bytes, read with
    /// parallel pread. Called outside a parallel region.
    UninitVector<uint8_t> read_bytes(uint64_t lo, uint64_t hi) const;

    /// An empty pool is stored at offset 0 and reads as null.
    template <class T>
    const T* pool(uint64_t off) const {
        return off != 0 ? reinterpret_cast<const T*>(base + off) : nullptr;
    }

    /// FOR pool whose records start at `off` and bases at `offb`, one field per entry
    /// of `w` (its offset width in bytes), field j based iff bit j of `based` is set; an
    /// empty pool (off 0) reads as empty.
    ForPool for_pool(uint64_t off, uint64_t offb, int64_t based,
                     std::initializer_list<int64_t> w) const {
        ForPool p;
        if (off == 0) return p;
        p.rec = base + off;
        const int64_t* bases = reinterpret_cast<const int64_t*>(base + offb);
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

    /// The file's SectorEntry table; the base_* origins of its pools live here.
    const SectorEntry*      sectors()           const { return pool<SectorEntry>(hdr.off_sectors); }
    /// K2b list bounds, n_active_orbitals + 1 row offsets: the halves of common orbital r are
    /// k2b_half_rows() [ptr[r], ptr[r + 1]).
    const int64_t* k2b_half_ptr() const { return pool<int64_t>(hdr.off_k2b_half); }
    /// K2bHalf rows, stored right past the bounds of k2b_half_ptr().
    const coupling::K2bHalf* k2b_half_rows() const {
        return reinterpret_cast<const coupling::K2bHalf*>(
            base + hdr.off_k2b_half + static_cast<uint64_t>(hdr.n_active_orbitals + 1) * sizeof(int64_t));
    }
    const GeminalTemplate*  geminal_templates() const { return pool<GeminalTemplate>(hdr.off_geminal_templates); }
    const int*              geminal_orbitals()  const { return pool<int>(hdr.off_geminal_orbitals); }
    const DoubletTemplate*  doublet_templates() const { return pool<DoubletTemplate>(hdr.off_doublet_templates); }
    const Tile*             tile_palette()      const { return pool<Tile>(hdr.off_tile_palette); }
    const ConfigMeta*       config_meta()       const { return pool<ConfigMeta>(hdr.off_config_meta); }
    const ConfigFamily*     config_family()     const { return pool<ConfigFamily>(hdr.off_config_family); }
    /// Relative label offsets of the distinct config types, in first-appearance order.
    const uint32_t*         config_types()      const { return pool<uint32_t>(hdr.off_config_types); }
    /// One weight cell per file config, in config order.
    const WeightCell*       weight_cell()       const { return pool<WeightCell>(hdr.off_weight_cell); }
    /// CSR boundaries over file config k of diag_overlap_ref, int64[n_configs + 1].
    const int64_t*          diag_overlap_row_ptr() const { return pool<int64_t>(hdr.off_diag_overlap_row_ptr); }
    /// Overlap_value ids of each config's S_KK, local to the config's sector.
    ForPool diag_overlap_ref() const {
        return for_pool(hdr.off_diag_overlap_ref, hdr.offb_diag_overlap_ref,
                        hdr.based_diag_overlap_ref, {hdr.w_diag_overlap_ref});
    }
    const OccupationFactor* factor()            const { return pool<OccupationFactor>(hdr.off_factor); }
    /// Coefficient palette of the file (no sector origin).
    const Coeff*            coeff_palette()     const { return pool<Coeff>(hdr.off_coeff_palette); }
    /// fon_value_ref()[k] are row ids into fon_value().
    const FonValue*         fon_value()         const { return pool<FonValue>(hdr.off_fon_value); }
    const int*              fon_value_ref()     const { return pool<int>(hdr.off_fon_value_ref); }
    /// Interned (p, q) cells, weight cells in run L.
    const CellIndex*        cell_index()        const {
        return cell_index_run.empty() ? pool<CellIndex>(hdr.off_cell_index) : cell_index_run.data();
    }
    /// l_run as a pointer, null for identity.
    const int*              l_run_map()         const { return l_run.empty() ? nullptr : l_run.data(); }
    const SharedDetTerm*    shared_det_term()   const { return pool<SharedDetTerm>(hdr.off_shared_det_term); }

    /// Coupling factor selector into factor, numbered over the whole file.
    ForPool factor_ref() const {
        return for_pool(hdr.off_factor_ref, hdr.offb_factor_ref, hdr.based_factor_ref,
                        {hdr.w_factor_ref});
    }
    /// CSR boundaries of the FON windows over factor_ref, file-wide window ids.
    ForPool factor_window() const {
        return for_pool(hdr.off_factor_window, hdr.offb_factor_window, hdr.based_factor_window,
                        {hdr.w_factor_window});
    }

    /// Pair key stream: per CSR row, K_j as unsigned LEB128 in-row steps (see
    /// CatalogData); null when the file carries no pairs.
    const uint8_t* pair_key_j_stream()  const { return pool<uint8_t>(hdr.off_pair_key_j); }
    /// Byte offset of each row's first K_j in pair_key_j_stream(), int64[n_configs + 1].
    const int64_t* pair_key_j_row_off() const { return pool<int64_t>(hdr.off_pair_key_j_row_off); }
    /// CSR row pointer over K_i into the pair columns: pair p of row K lies in
    /// [pair_row_ptr()[K], pair_row_ptr()[K+1]), with K_j ascending inside a row.
    /// Null when the file carries no row pointer.
    const int64_t* pair_row_ptr()       const { return pool<int64_t>(hdr.off_pair_row_ptr); }
    /// Pair columns, one row per pair in CSR order: the palette id of its PairShape, and
    /// the absolute byte offset of its varint block in the pair stream.
    ForPool pair_shape_ref() const {
        return for_pool(hdr.off_pair_shape_ref, hdr.offb_pair_shape_ref,
                        hdr.based_pair_shape_ref, {hdr.w_pair_shape_ref});
    }
    ForPool pair_stream_off() const {
        return for_pool(hdr.off_pair_stream_off, hdr.offb_pair_stream_off,
                        hdr.based_pair_stream_off, {hdr.w_pair_stream_off});
    }
    /// Shape palette, widened at load; null when empty.
    const coupling::PairShape* pair_shapes() const {
        return pair_shape.empty() ? nullptr : pair_shape.data();
    }

    /// Ordered (signed) transition-RDM blocks and their CSR row pointer over K_i, read
    /// in run K. The symmetric block is derived from these.
    GammaBlocks gamma_blocks() const {
        return {for_pool(hdr.off_gamma_block, hdr.offb_gamma_block, hdr.based_gamma_block,
                         {hdr.w_gamma_block_cell_off, hdr.w_gamma_block_key_j,
                          hdr.w_gamma_block_cell_n}),
                pool<int64_t>(hdr.off_gamma_row_ptr), k_shift};
    }
    /// Spin-density blocks Qt^{K_i,K_j} (per unit M_S, diagonal included) and their CSR row
    /// pointer over K_i, read in run K; empty for 2S = 0 files.
    GammaBlocks spin_gamma_blocks() const {
        return {for_pool(hdr.off_spin_gamma_block, hdr.offb_spin_gamma_block,
                         hdr.based_spin_gamma_block,
                         {hdr.w_spin_gamma_block_cell_off, hdr.w_spin_gamma_block_key_j,
                          hdr.w_spin_gamma_block_cell_n}),
                pool<int64_t>(hdr.off_spin_gamma_row_ptr), k_shift};
    }
    /// Shared determinants, held by determinant; holder configs read in run K.
    SharedDets shared_dets() const {
        return {pool<int64_t>(hdr.off_shared_det_row_ptr),
                pool<SharedDetHolder>(hdr.off_shared_det_holder),
                static_cast<int>(hdr.n_shared_det_rows), k_shift};
    }

    /// Block-evaluator pools, numbered over the whole file.
    BlockPools block_pools() const {
        const CatalogData& h = hdr;
        return BlockPools{
            cell_index(),
            for_pool(h.off_cell_window, h.offb_cell_window, h.based_cell_window,
                     {h.w_cell_window}),
            for_pool(h.off_cell_ref, h.offb_cell_ref, h.based_cell_ref,
                     {h.w_cell_ref_window, h.w_cell_ref_cell_index}),
            coeff_palette(),
            for_pool(h.off_term_window, h.offb_term_window, h.based_term_window,
                     {h.w_term_window}),
            for_pool(h.off_term_ref, h.offb_term_ref, h.based_term_ref,
                     {h.w_term_ref_window, h.w_term_ref_coeff}),
            factor(), fon_value(),
            for_pool(h.off_diag_factor_ref, h.offb_diag_factor_ref, h.based_diag_factor_ref,
                     {h.w_diag_factor_ref}),
            fon_value_ref()};
    }

    /// Every coupling table of file sector se (see coupling::CouplingPools). The pair
    /// windows' channel ids, the selector rows' two column ids and the value rows'
    /// window ids count from zero at the emitting sector; each pool is rebased to the
    /// sector's first row.
    coupling::CouplingPools coupling_pools(const SectorEntry& se) const {
        const CatalogData& h = hdr;
        auto rows = [&](uint64_t off, uint64_t offb, int64_t based,
                        std::initializer_list<int64_t> w, uint64_t origin) {
            return coupling::ValueRows{for_pool(off, offb, based, w).from(static_cast<int64_t>(origin))};
        };
        auto rebased = [](auto* p, uint64_t origin) { return p != nullptr ? p + origin : nullptr; };
        coupling::CouplingPools cp;
        cp.factor         = factor();
        cp.factor_ref     = factor_ref();
        cp.factor_window  = factor_window().from(static_cast<int64_t>(se.base_factor_window));
        cp.fon_value      = fon_value();
        cp.fon_value_ref  = fon_value_ref();
        cp.coeff_palette  = coeff_palette();
        cp.msenergy_value = rows(h.off_msenergy_value, h.offb_msenergy_value, h.based_msenergy_value,
                                 {h.w_msenergy_value_window, h.w_msenergy_value_coeff},
                                 se.base_msenergy_value);
        cp.threeorb_index = rebased(pool<coupling::ThreeOrbIndex>(h.off_threeorb_index),
                                    se.base_threeorb_index);
        cp.k2b_ptr        = k2b_half_ptr();
        cp.k2b_rows       = k2b_half_rows();
        cp.threeorb_value = rows(h.off_threeorb_value, h.offb_threeorb_value, h.based_threeorb_value,
                                 {h.w_threeorb_value_window, h.w_threeorb_value_coeff},
                                 se.base_threeorb_value);
        cp.fourorb_index  = rebased(pool<coupling::FourOrbIndex>(h.off_fourorb_index),
                                    se.base_fourorb_index);
        cp.fourorb_value  = rows(h.off_fourorb_value, h.offb_fourorb_value, h.based_fourorb_value,
                                 {h.w_fourorb_value_window, h.w_fourorb_value_coeff},
                                 se.base_fourorb_value);
        cp.overlap_value  = rows(h.off_overlap_value, h.offb_overlap_value, h.based_overlap_value,
                                 {h.w_overlap_value_window, h.w_overlap_value_coeff},
                                 se.base_overlap_value);
        return cp;
    }

    // Dressing record: ids in the dress_hq cells and in dress_c index the dress pools from row 0; microstate and
    // tile ids are file ids (head and tail).
    const int*        dress_q_ms()            const { return pool<int>(hdr.off_dress_q_ms); }
    const DressBlock* dress_blocks()          const { return pool<DressBlock>(hdr.off_dress_block); }
    const int*        dress_deps_microstate() const { return pool<int>(hdr.off_dress_deps_microstate); }
    const int*        dress_deps_tile()       const { return pool<int>(hdr.off_dress_deps_tile); }
    /// CSR boundaries over file config k of dress_c_entry, int64[n_configs + 1].
    const int64_t*    dress_c_row_ptr()       const { return pool<int64_t>(hdr.off_dress_c_row_ptr); }
    /// C entries (d, coeff, window): C[k, d] = coeff_palette[coeff] * prod(factor window `window`) of the dress pools.
    ForPool dress_c_entry() const {
        return for_pool(hdr.off_dress_c_entry, hdr.offb_dress_c_entry, hdr.based_dress_c_entry,
                        {hdr.w_dress_c_entry_d, hdr.w_dress_c_entry_coeff, hdr.w_dress_c_entry_window});
    }
    /// The coupling tables of the dress cells and C factors, every pool from row 0; no overlap pool.
    coupling::CouplingPools dress_coupling_pools() const {
        const CatalogData& h = hdr;
        auto rows = [&](uint64_t off, uint64_t offb, int64_t based, std::initializer_list<int64_t> w) {
            return coupling::ValueRows{for_pool(off, offb, based, w)};
        };
        coupling::CouplingPools cp;
        cp.factor         = pool<OccupationFactor>(h.off_dress_factor);
        cp.factor_ref     = for_pool(h.off_dress_factor_ref, h.offb_dress_factor_ref, h.based_dress_factor_ref,
                                     {h.w_dress_factor_ref});
        cp.factor_window  = for_pool(h.off_dress_factor_window, h.offb_dress_factor_window,
                                     h.based_dress_factor_window, {h.w_dress_factor_window});
        cp.fon_value      = pool<FonValue>(h.off_dress_fon_value);
        cp.fon_value_ref  = pool<int>(h.off_dress_fon_value_ref);
        cp.coeff_palette  = pool<Coeff>(h.off_dress_coeff_palette);
        cp.msenergy_value = rows(h.off_dress_msenergy_value, h.offb_dress_msenergy_value,
                                 h.based_dress_msenergy_value,
                                 {h.w_dress_msenergy_value_window, h.w_dress_msenergy_value_coeff});
        cp.threeorb_index = pool<coupling::ThreeOrbIndex>(h.off_dress_threeorb_index);
        cp.k2b_ptr        = k2b_half_ptr();
        cp.k2b_rows       = k2b_half_rows();
        cp.threeorb_value = rows(h.off_dress_threeorb_value, h.offb_dress_threeorb_value,
                                 h.based_dress_threeorb_value,
                                 {h.w_dress_threeorb_value_window, h.w_dress_threeorb_value_coeff});
        cp.fourorb_index  = pool<coupling::FourOrbIndex>(h.off_dress_fourorb_index);
        cp.fourorb_value  = rows(h.off_dress_fourorb_value, h.offb_dress_fourorb_value,
                                 h.based_dress_fourorb_value,
                                 {h.w_dress_fourorb_value_window, h.w_dress_fourorb_value_coeff});
        return cp;
    }

    /// Label at byte offset rel RELATIVE to label_table_off.
    const char* label_at(uint32_t rel) const {
        return reinterpret_cast<const char*>(base + hdr.label_table_off + rel);
    }
    /// Label / definition of file config k.
    const char* config_label(int k) const {
        return label_at(reinterpret_cast<const uint32_t*>(base + hdr.off_config_label)[k]);
    }
    const char* config_definition(int k) const {
        return label_at(reinterpret_cast<const uint32_t*>(base + hdr.off_config_definition)[k]);
    }
};

/// One spin manifold of the run numbering: its run configs are [config_start,
/// config_start + config_count), read from sector file_sector of file `file`.
struct ShelfSector {
    int              spin2         = 0;
    int              config_start  = 0;
    int              config_count  = 0;
    int              n_generations = 0;
    int              file          = 0;   ///< index into CatalogShelf::files
    int              file_sector   = 0;   ///< index into that file's SectorEntry table
};

/// The installed catalog of one (N, M[, widths]) variant: one whole file, or one file per
/// spin manifold, under one run numbering (run K, run L, run tile) equal to the whole
/// blob's. Sectors ascend in 2S. Built once at first load and immutable afterwards.
struct CatalogShelf {
    std::vector<CatalogFile> files;
    std::vector<ShelfSector> sectors;

    // Run tables. Microstates and tiles are first seen over the files in ascending 2S;
    // they point into the first file when no later file adds one, else into the owned
    // copies below. Geminal and doublet templates and their orbitals are identical in
    // every file.
    std::vector<Microstate> run_microstates;
    std::vector<Tile>       run_tiles;
    const Microstate*      microstates       = nullptr;
    const Tile*            tiles             = nullptr;
    const GeminalTemplate* geminal_templates = nullptr;
    const DoubletTemplate* doublet_templates = nullptr;
    const int*             geminal_orbitals  = nullptr;

    // Counts that size run arrays.
    int64_t n_microstates      = 0;
    int64_t n_configs          = 0;
    int64_t n_geminals         = 0;
    int64_t n_doublet_templates = 0;
    int64_t n_generations      = 0;   ///< max over files
    int64_t n_active_orbitals  = 0;
    int64_t n_electrons        = 0;
    int64_t n_tile_palette     = 0;
    bool    has_gamma          = false;   ///< some file carries transition-RDM blocks
    /// Every file is `dressed` (requested by SI_REKS_DH and carrying the record): the dressing records and tails
    /// are in the run tables.
    bool    dress              = false;

    /// Shelf sector holding run config K; -1 if K is out of range.
    int sector_of_config(int K) const {
        for (int b = 0; b < static_cast<int>(sectors.size()); ++b)
            if (K >= sectors[b].config_start && K < sectors[b].config_start + sectors[b].config_count)
                return b;
        return -1;
    }
    /// File holding run config K, 0 <= K < n_configs.
    const CatalogFile& file_of_config(int K) const {
        return files.size() == 1 ? files[0] : files[sectors[sector_of_config(K)].file];
    }
};

/// The view of a shelf a consumer holds, bound to one shelf sector. Run-numbered accessors
/// read the shelf or route a run config K to its file; bound-sector accessors read the bound
/// sector's file in that file's numbering. A default-constructed Catalog is not loaded.
struct Catalog {
    Catalog() = default;
    Catalog(const CatalogShelf* shelf, int b) : shelf_(shelf) { bind(b); }

    /// Bind shelf sector b: its file and its index in that file's sector table follow.
    void bind(int b) {
        const ShelfSector& s = shelf_->sectors[b];
        active_sector_ = b;
        file_          = &shelf_->files[s.file];
        file_sector_   = s.file_sector;
    }
    bool                loaded()        const { return shelf_ != nullptr; }
    const CatalogShelf& shelf()         const { return *shelf_; }
    bool                dress()        const { return shelf_ != nullptr && shelf_->dress; }
    const CatalogFile&  file()          const { return *file_; }
    int                 active_sector() const { return active_sector_; }
    int                 file_sector()   const { return file_sector_; }

    // Run numbering.
    int  n_microstates()      const { return static_cast<int>(shelf_->n_microstates); }
    int  n_configs()          const { return static_cast<int>(shelf_->n_configs); }
    int  n_geminals()         const { return static_cast<int>(shelf_->n_geminals); }
    int  n_doublet_templates() const { return static_cast<int>(shelf_->n_doublet_templates); }
    int  n_generations()      const { return static_cast<int>(shelf_->n_generations); }
    int  n_active_orbitals()  const { return static_cast<int>(shelf_->n_active_orbitals); }
    int  n_electrons()        const { return static_cast<int>(shelf_->n_electrons); }
    int  n_tile_palette()     const { return static_cast<int>(shelf_->n_tile_palette); }
    bool has_gamma()          const { return shelf_->has_gamma; }
    const Microstate*      microstates()       const { return shelf_->microstates; }
    const Tile&            tile(int t)         const { return shelf_->tiles[t]; }
    const GeminalTemplate* geminal_templates() const { return shelf_->geminal_templates; }
    const DoubletTemplate* doublet_templates() const { return shelf_->doublet_templates; }
    const int*             geminal_orbitals()  const { return shelf_->geminal_orbitals; }

    // Shelf sector table; b is a shelf sector in [0, n_sectors_available()).
    int n_sectors_available() const { return static_cast<int>(shelf_->sectors.size()); }
    const ShelfSector& sector_entry(int b) const { return shelf_->sectors[b]; }
    /// Run config K -> its shelf sector; -1 if K is out of range.
    int sector_of_config(int K) const { return shelf_->sector_of_config(K); }
    int sector_config_start()  const { return sector_entry(active_sector_).config_start; }
    int sector_config_count()  const { return sector_entry(active_sector_).config_count; }
    int sector_n_generations() const { return sector_entry(active_sector_).n_generations; }

    // Run config K, routed to its file.
    const CatalogFile& file_of_config(int K) const { return shelf_->file_of_config(K); }
    bool config_in_range(int K) const { return shelf_ != nullptr && K >= 0 && K < shelf_->n_configs; }
    const ConfigMeta& config_meta(int K) const {
        const CatalogFile& f = file_of_config(K);
        return f.config_meta()[K - f.k_shift];
    }
    /// Family record of run config K.
    const ConfigFamily& config_family(int K) const {
        const CatalogFile& f = file_of_config(K);
        return f.config_family()[K - f.k_shift];
    }
    /// Root of the family of run config K, as a run config id.
    int family_root(int K) const {
        const CatalogFile& f = file_of_config(K);
        return f.config_family()[K - f.k_shift].root + f.k_shift;
    }
    /// Display label / wavefunction definition of K; nullptr if K is out of range.
    const char* config_label(int K) const {
        if (!config_in_range(K)) return nullptr;
        const CatalogFile& f = file_of_config(K);
        return f.config_label(K - f.k_shift);
    }
    const char* config_definition(int K) const {
        if (!config_in_range(K)) return nullptr;
        const CatalogFile& f = file_of_config(K);
        return f.config_definition(K - f.k_shift);
    }
    /// Name of K's config type, resolved in K's file; nullptr if K is out of range.
    const char* config_type_name(int K) const {
        if (!config_in_range(K)) return nullptr;
        const CatalogFile& f = file_of_config(K);
        return f.label_at(f.config_types()[f.config_meta()[K - f.k_shift].type_id]);
    }
    // Bound sector, in its file's numbering.
    /// Entry of the bound sector in its file's sector table; the base_* origins live here.
    const SectorEntry&      bound_sector()   const { return file_->sectors()[file_sector_]; }
    int                     k_shift()        const { return file_->k_shift; }
    coupling::CouplingPools coupling_pools() const { return file_->coupling_pools(bound_sector()); }
    GammaBlocks             gamma_blocks()   const { return file_->gamma_blocks(); }
    GammaBlocks             spin_gamma_blocks() const { return file_->spin_gamma_blocks(); }
    SharedDets              shared_dets()    const { return file_->shared_dets(); }
    BlockPools              block_pools()    const { return file_->block_pools(); }
    const OccupationFactor* factor()         const { return file_->factor(); }
    int                     n_factor()       const { return static_cast<int>(file_->hdr.n_factor); }
    const FonValue*         fon_value()      const { return file_->fon_value(); }
    const int*              fon_value_ref()  const { return file_->fon_value_ref(); }

  private:
    const CatalogShelf* shelf_         = nullptr;
    const CatalogFile*  file_          = nullptr;
    int                 active_sector_ = -1;   ///< shelf sector
    int                 file_sector_   = -1;   ///< index into file_'s sector table
};

/// Decode the bound sector's band of each selector column: the rows from its origin
/// to the next sector's origin, or to the column's end for the last sector.
SelectorPacks decode_selector_packs(const Catalog& cat);

/// Value of every three-orbital index row the sector's selector rows name, once per Fock
/// build: X[r] = sum_h w_h F^{spin_h}_{L_h}(p, q) over the halves of the row
/// (coupling::for_each_half), read from their fock_act rows (file microstate ids). A row with
/// a half that has no Fock row is NaN.
std::vector<double> threeorb_values(const coupling::CouplingPools& cp, const SelectorPacks& packs,
                                    const int* fock_act_row, const std::vector<double>& fock_act,
                                    int n_active);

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

/// One pair section of a blob: the SI pair stream of a file, or any stream with the same column set (row_ptr,
/// key_j, shape_ref, stream_off, stream, PairShape palette). row id = cursor row - row_shift; the first key_j of a
/// row + key_shift is its first partner.
struct PairSection {
    const uint8_t*             base          = nullptr;
    const int64_t*             row_ptr       = nullptr;
    const uint8_t*             key_j_bytes   = nullptr;
    const int64_t*             key_j_row_off = nullptr;
    ForPool                    shape_ref;
    ForPool                    stream_off;
    const coupling::PairShape* shapes        = nullptr;
    int                        n_gen         = 0;   ///< FON generations the file declares
    int                        row_shift     = 0;
    int                        key_shift     = 0;
};

/// The dress_hq section of a dressed file: rows d in [0, n_dress_d) (B cells, partner q) and n_dress_d + q
/// (H_QQ cells, partner q'), no shift.
PairSection dress_hq_section(const CatalogFile& f);

/// Every selector row of the dress_hq section's two selector regions, row 0 the region's first.
SelectorPacks decode_dress_selector_packs(const CatalogFile& f);

/// Sequential decoder of a pair section, one CSR row at a time. A pair's window is
/// coded against its references, the last kWindowSlots non-empty windows of the same kind
/// earlier in the same row (see coupling::kWindowOwn), and the threeorb and
/// fourorb kinds' own windows against their kind's FreshLagState, which every window of
/// the kind walks; so a row decodes from its first pair on and a skipped pair is still
/// decoded. The cursor keeps one WindowRing per window kind; each non-empty window
/// becomes its slot 0, the oldest dropping out past kWindowSlots. Buffers grow to the
/// longest window seen and are reused across pairs and rows, so a warm cursor allocates
/// nothing per pair. The dependency and value windows reference only their own group,
/// and the block's length prefix skips the dependency windows when only values are
/// wanted. The cursor reads the catalog unchecked. One cursor per
/// thread; values() and deps() stay valid until the next next() or seek_row(). The cursor
/// reads one file's section: rows and partners are numbered as the section's row and key
/// shifts give them (run K for the SI section, file d / n_d + q rows and q partners for
/// dress_hq); every id inside a pair's windows is in that file's numbering.
class PairRowCursor {
  public:
    /// Window groups next() decodes; with neither, a pair yields key_j and shape only.
    static constexpr unsigned kDeps   = 1u;
    static constexpr unsigned kValues = 2u;

    /// The SI pair section of the catalog's bound file: rows and partners in run K (both shifted by k_shift).
    PairRowCursor(const Catalog& cat, unsigned what);
    PairRowCursor(const PairSection& sec, unsigned what);

    /// Position before the first pair of row `row` (shifted by the section's row shift),
    /// references cleared.
    void seek_row(int row);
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
    int                        n_gen_     = 0;   ///< FON generations the file declares
    int                        row_shift_ = 0;   ///< cursor row = section row + row_shift_
    int                        key_shift_ = 0;   ///< partner = section key + key_shift_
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

/// 2S of the lowest spin manifold of an active space with N electrons: 0 or 1 (one SOMO).
inline int lowest_spin2(int N) { return N % 2; }

/// Kind of an active-space unit; its electrons on K orbitals: electron geminal 2, hole
/// geminal 2K-2, electron doublet 1, hole doublet 2K-1.
enum class UnitKind : int { ElectronGeminal, HoleGeminal, ElectronDoublet, HoleDoublet };

/// One unit of the active space: kind and width (orbital count).
struct UnitToken {
    UnitKind kind  = UnitKind::ElectronGeminal;
    int      width = 2;
};

/// Units of an active space in unit order, as REKS_GEMINAL_WIDTHS lists them; the SOMO
/// (electron doublet of width 1) is implicit and never listed. Empty = every unit an
/// electron geminal of width 2.
using UnitSpec = std::vector<UnitToken>;

/// Stem token of a unit: "K", "hK", "dK" or "hdK".
std::string unit_token(const UnitToken& u);

/// A REKS_GEMINAL_WIDTHS element given as a number -> its token, "3" for 3 or 3.0;
/// an input error unless the number is integral.
std::string unit_token_of_number(double w);

/// Units of REKS_GEMINAL_WIDTHS for the (N, M) active space, one token per unit: "K"
/// electron geminal (2 <= K <= kMaxGemOrb), "hK" hole geminal (K >= 3), "dK" electron
/// doublet (K >= 1; "d1" is the implicit SOMO and is dropped), "hdK" hole doublet
/// (K >= 2); prefixes are case-insensitive. Input errors: a malformed token, a width out
/// of range, two doublets, no geminal, "d1" with even N, unit electrons (plus the
/// implicit SOMO, present when N is odd and no doublet is listed) != N, unit widths
/// (plus the implicit SOMO) != M. Empty tokens give the empty spec.
UnitSpec parse_units(const std::vector<std::string>& tokens, int N, int M);

/// File stem of the catalog of the variant: reks{N}{M}, then "_u" and the unit tokens in unit
/// order when some token is not "2".
std::string catalog_stem(int N, int M, const UnitSpec& units);

/// Loads (or returns the cached) catalog shelf of the variant and binds it to the spin
/// manifold 2S = spin. The stem is reks{N}{M}, followed by "_u" and the unit tokens in
/// unit order when some token is not "2"; it is installed as stem.bin or as per-manifold
/// files stem_2spin{2S}.bin. Throws if no file is installed, the whole and per-manifold
/// forms are installed together or repeat a 2S, a file fails the preamble (magic,
/// version, endian, fingerprint, size) or its (N, M) differs from the request, or no
/// manifold has 2S = spin. dress: the shelf of a dressed SI run (SI_REKS_DH), cached
/// apart from the undressed one.
Catalog make_catalog(int N, int M, int spin, const UnitSpec& units, bool dress);

/// Catalog of the (N, M) active space with no configs, microstates or geminals: one
/// lowest-manifold sector with zero generations, for a run whose SA ensemble is only
/// SA_REKS_EXTRA determinants. Needs no installed blob.
Catalog make_empty_catalog(int N, int M);

/// Process-wide totals of CatalogFile::prefetch: bytes newly read, requested bytes already
/// in memory, anonymous mappings made, wall seconds of the reads.
struct CatalogIoTotals {
    int64_t bytes_new   = 0;
    int64_t bytes_again = 0;
    int64_t mappings    = 0;
    double  seconds     = 0.0;
};
CatalogIoTotals catalog_io_totals();

/// Display letter for a FON generation index: 0->'n', 1->'m', 2->'u', 3->'v',
/// 4->'w', 5->'x', 6->'y', 7->'z'. Throws if gen is outside [0, kMaxGen).
char generation_letter(int gen);

/// Display name of a FON channel: generation_letter(gen), then the scheme
/// digit if scheme >= 0, then "t<run_sector>" if run_sector > 0.
/// E.g. gen=1 -> "m"; gen=1,run_sector=1 -> "mt1";
/// gen=2,run_sector=2,scheme=1 -> "u1t2". With hole, the generation-0 letter is 'h'
/// (the hole occupation variable of a hole geminal).
std::string fon_channel_name(int gen, int run_sector, int scheme = -1, bool hole = false);

/// FON families of shelf sector b of the catalog (see FonFamilies).
std::shared_ptr<const FonFamilies> make_fon_families(const Catalog& cat, int b);

/// The sector's FON snapshot at the reference point: every cell of generations [0, n_gen) at
/// reference_fon of its slot, families attached.
FONSnapshot reference_snapshot(std::shared_ptr<const FonFamilies> families, const GeminalTemplate* templates,
                               int n_gen);

/// Wavefunction array-variable base name for a FON generation: gen 0 -> "REKS FON",
/// gen >= 1 -> "REKS <LETTER>_FON" (M_FON, U_FON, V_FON, W_FON).
std::string fon_array_name(int gen);

/// fon_array_name(gen) with "FON" -> "ROOT SIGNS": "REKS ROOT SIGNS", "REKS M_ROOT SIGNS", ...
std::string root_sign_array_name(int gen);

/// True iff a catalog file for (N, M[, units]) is installed, whole or per manifold
/// (filename probe; the spin manifolds are resolved in make_catalog).
bool variant_supported(int N, int M, const UnitSpec& units = {});

/// Installed catalog stems, "reks22, reks43_uh3, ...", each stem once.
std::string supported_variants_str();

/// Default SI si_cassettes: single si_cassette holding the bound sector's config block,
/// [config_start, config_start + config_count) in run config indices.
std::vector<std::vector<int>> default_si_indices(const Catalog& s);

/// config_label display name -> run config index K of the bound sector
/// (case-insensitive), or -1 if the name is not in it.
int find_config_index(const Catalog& s, const std::string& name);

/// Position of the doublet placement token "_D<x>" (x one lowercase letter: a non-aufbau
/// placement of the doublet unit) in a config label; npos when the label carries none.
size_t doublet_placement_pos(const char* label);

/// True when p points at the doublet placement "D<x>(" of a definition's "Phi_D<x>(..."
/// (x one lowercase letter: the placement slot); false for the SOMO "D(".
inline bool definition_placement_at(const char* p) {
    return p[0] == 'D' && std::islower(static_cast<unsigned char>(p[1])) && p[2] == '(';
}

/// Default SA pool of shelf sector b, run K in config order: PPS + OSS of scheme 0, i.e.
/// configs with no doubly excited unit and at most one open-shell singlet unit, of a type
/// without a triplet word, the doublet unit at its aufbau placement, that are scheme-0
/// configs or spin-projected configs defined as one product of the scheme-0 units.
std::vector<int> default_sa_pool(const Catalog& s, int b);

/// config_label of the bound sector joined as "NAME1, NAME2, ..." in catalog order.
std::string config_names_csv(const Catalog& s);

/// Distinct config types of the bound sector's block, joined "TYPE1, TYPE2, ..."
/// in first-occurrence catalog order.
std::string config_types_csv(const Catalog& s);

/// Bulk config-selection token -> the bound sector's matching run config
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

/// True iff some file of the catalog carries transition-RDM blocks (n_gamma_block > 0).
bool has_diabatic_rdm(const Catalog& cat);

/// Active-orbital ERI (r,s) tiles the cassette's pairs read, canonical r <= s and
/// sorted lexicographically. Empty when the cassette reads no tile.
std::vector<std::pair<int,int>> collect_eri_pairs(const Cassette&   cassette);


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
static_assert(sizeof(GeminalTemplate) == 16 && alignof(GeminalTemplate) == 4, "GeminalTemplate");
static_assert(sizeof(DoubletTemplate) == 16 && alignof(DoubletTemplate) == 4, "DoubletTemplate");
static_assert(sizeof(coupling::ThreeOrbIndex) == 24 && alignof(coupling::ThreeOrbIndex) == 4, "ThreeOrbIndex");
static_assert(sizeof(coupling::K2bHalf) == 16 && alignof(coupling::K2bHalf) == 8, "K2bHalf");
static_assert(offsetof(coupling::K2bHalf, spin) == 4 && offsetof(coupling::K2bHalf, w) == 8, "K2bHalf field offsets");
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
static_assert(sizeof(SectorEntry) == 96 && alignof(SectorEntry) == 8, "SectorEntry");
static_assert(offsetof(SectorEntry, base_msenergy_value) == 16, "SectorEntry.base_msenergy_value");
// make_catalog memcpy's the header out of the blob by sizeof, so its size/layout is ABI.
static_assert(sizeof(DressBlock) == 20 && alignof(DressBlock) == 4, "DressBlock");
static_assert(sizeof(ConfigFamily) == 12 && alignof(ConfigFamily) == 4, "ConfigFamily");
static_assert(sizeof(CatalogData) == 1808 && alignof(CatalogData) == 8, "CatalogData");
static_assert(offsetof(CatalogData, off_k2b_half) == 1792 && offsetof(CatalogData, off_config_family) == 1800,
              "CatalogData.off_k2b_half, off_config_family");
static_assert(offsetof(CatalogData, dress_present) == 1144 && offsetof(CatalogData, n_dress_hq_pairs) == 1224 &&
                  offsetof(CatalogData, off_dress_c_row_ptr) == 1392 &&
                  offsetof(CatalogData, off_dress_fon_value) == 1760 &&
                  offsetof(CatalogData, off_dress_coeff_palette) == 1784,
              "CatalogData dressing fields at reks_layout.json header fields 143-223");
static_assert(offsetof(CatalogData, n_doublet_templates) == 80 &&
                  offsetof(CatalogData, off_doublet_templates) == 88,
              "CatalogData doublet fields at reks_layout.json header fields 10-11");
static_assert(offsetof(CatalogData, off_diag_overlap_row_ptr) == 656 &&
                  offsetof(CatalogData, off_weight_cell) == 696,
              "CatalogData diagonal overlap fields at reks_layout.json header fields 82-87");
static_assert(offsetof(CatalogData, n_spin_gamma_block) == 768 &&
                  offsetof(CatalogData, n_shared_det_rows) == 832,
              "CatalogData spin-density fields at reks_layout.json header fields 96-104");
static_assert(std::is_trivially_copyable<CatalogData>::value, "CatalogData trivially copyable");
static_assert(kFactorLinear == 0 && kFactorRadical == 1 && kFactorInterp == 2, "FactorKind values");

}  // namespace studio
}  // namespace reks
}  // namespace psi
