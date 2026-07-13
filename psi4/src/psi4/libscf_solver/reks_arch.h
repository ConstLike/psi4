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

/// Maximum FON generations (openness orders): n, m, u, v, w; covers REKS up to (10,10).
inline constexpr int kMaxGen = 5;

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

/// Index into the delta_specs pool (DeltaSpec).
using DeltaKey = int;

/// Serialized diagonal-block dependency record: (byte_offset, count) windows into a
/// shared int pool. Resolved to a DiagDepsView via the blob base (see below).
struct DiagDeps {
    uint32_t mw_off, mw_n;                        ///< microstate_writes window
    struct { uint32_t off, n; } gem[kMaxGen];     ///< [gen] -> geminal_reads window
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

/// Serialized off-diagonal dependency record: (byte_offset, count) windows into a
/// shared int pool. Resolved to a PairDepsView via the blob base.
struct PairDeps {
    uint32_t fock_off, fock_n;                    ///< fock_footprint window
    struct { uint32_t off, n; } gem[kMaxGen];     ///< [gen] -> geminal_reads window
    uint32_t delta_off, delta_n;                  ///< delta_reads window
};

/// Base-resolved view of a DiagDeps record; IntSpans point into the mapped blob.
struct DiagDepsView {
    IntSpan microstate_writes;
    IntSpan geminal_reads[kMaxGen];
};

/// Base-resolved view of a PairDeps record; IntSpans point into the mapped blob.
struct PairDepsView {
    IntSpan fock_footprint;            ///< microstate indices L whose F_MO[L] is read
    IntSpan geminal_reads[kMaxGen];    ///< [gen] -> slots read; index == FON generation
    IntSpan delta_reads;
};

inline DiagDepsView resolve_diag_deps(const uint8_t* base, const DiagDeps& d) {
    auto span = [base](uint32_t off, uint32_t n) {
        return IntSpan{ n ? reinterpret_cast<const int*>(base + off) : nullptr,
                        static_cast<int>(n) };
    };
    DiagDepsView v;
    v.microstate_writes = span(d.mw_off, d.mw_n);
    for (int g = 0; g < kMaxGen; ++g) v.geminal_reads[g] = span(d.gem[g].off, d.gem[g].n);
    return v;
}

inline PairDepsView resolve_pair_deps(const uint8_t* base, const PairDeps& d) {
    auto span = [base](uint32_t off, uint32_t n) {
        return IntSpan{ n ? reinterpret_cast<const int*>(base + off) : nullptr,
                        static_cast<int>(n) };
    };
    PairDepsView v;
    v.fock_footprint = span(d.fock_off, d.fock_n);
    for (int g = 0; g < kMaxGen; ++g) v.geminal_reads[g] = span(d.gem[g].off, d.gem[g].n);
    v.delta_reads = span(d.delta_off, d.delta_n);
    return v;
}

inline constexpr int kMaxActiveOrb = 16;  ///< active-orbital capacity of a Microstate (v4 wire)

/// One active-space determinant: alpha[i]/beta[i] in {0,1} is the occupation
/// of active orbital i (i < n_active_orbitals; slots up to kMaxActiveOrb unused).
/// Human-readable labels are derived from the occupations, not stored.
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

/// Canonical (r <= s) active-orbital index pair naming one interned ERI (r,s).
struct DeltaSpec {
    int eri_idx[2];
};

/// Sorted (i <= j) config pair taking the Eq. B50 empirical off-diagonal damping.
/// POD (std::pair is not trivially-copyable, so cannot be serialized verbatim).
struct B50Pair { int i, j; };

// Value-formula IR: each element (H off-diagonal, 1-RDM cell, overlap, config weight)
// is a signed sum of terms, each coeff * product(FON factors) * optional payload.

enum FonKind : int {
    kFonLinear    = 0,   // * n[occ_idx]
    kFonSqrtGroup = 1,   // * sqrt( prod over radicand window of n[occ_idx] )
    kFonFinterp   = 2,   // * f_interp(prod over the slot window of n[occ_idx])
    kFonDociC     = 3    // * DOCI-C eigenvector coefficient (DociCRef pool); reserved, rejected at load
};

struct FonSlot {         // one geminal read: fons.layers[gen][g].n[occ_idx]
    int gen;             // FON generation (n=0, m=1, u=2, v=3, w=4)
    int g;               // global geminal slot
    int occ_idx;         // occupation index within the geminal, 0 .. width-1
};

// DOCI-C coefficient reference: C^{(state)}_{comp} of geminal g's 2e-DOCI eigenvector.
// state >= 1 (excited unit state); comp indexes the geminal's orbital window.
struct DociCRef {
    int g;
    int state;
    int comp;
};

struct FonFactor {       // one multiplicative factor of a term
    int kind;            // FonKind
    int slot;            // kFonLinear: fon_slot_idx entry of the one slot read; unused for windowed kinds
    int rad_off;         // kFonSqrtGroup radicand / kFonFinterp argument product:
    int rad_n;           //   window [rad_off, rad_off+rad_n) into fon_slot_idx; rad_n 0 for kFonLinear
};

struct Term {            // coeff * prod(fon[fon_off .. fon_off+fon_n])
    double coeff;
    int    fon_off;      // window into the FonFactor pool
    int    fon_n;
};

// TERM_POOL column-store: Term splits into coeff (TermCoeff) and window (TermWin),
// each a distinct-value sub-pool; the row is a (coeff_id, win_id) pack entry.
struct TermCoeff { double coeff; };
struct TermWin   { int fon_off, fon_n; };

// Block / vector output: RDM (cells over (p,q)) AND weights (cells over (config, L)).
struct Cell   { int p, q; int term_off, term_n; };   // RDM: out[p*N+q]; weight: p=L, q=-1

// CELL_POOL column-store: a distinct Cell splits into its leading (p, q) index part and
// the (term_off, term_n) window, each interned into its own distinct-value sub-pool;
// the row is a (pq_id, win_id) pack entry.
struct CellPq  { int p, q; };
struct CellWin { int term_off, term_n; };

struct BlockRow {
    int key_i, key_j;     // RDM: (K_i,K_j);  weight: key_i=K, key_j=-1
    int cell_off, cell_n; // window into the Cell pool (KIND-2 element indices)
};

// Shared-determinant pair table: config pairs (K_i < K_j) whose determinant
// expansions overlap, keyed for the derivative-coupling FON channel
// sum_D c_{K_i,D} nabla c_{K_j,D}. Covers pairs with no PairCoupling record
// (same-scheme closed-shell pairs, H = S = 0) and constant-coefficient pairs
// whose FON derivative vanishes.
struct SdetPair {
    int key_i, key_j;     // config pair, K_i < K_j
    int det_off, det_n;   // window into the SdetDet pool
};

// One shared determinant D of a pair: Term-pool windows of the determinant's
// coefficient in each config, c_{K_i,D} (bra) and c_{K_j,D} (ket).
struct SdetDet {
    int bra_off, bra_n;   // Term-pool window of c_{K_i,D}
    int ket_off, ket_n;   // Term-pool window of c_{K_j,D}
};

// Pools shared by every BlockRow; fon_idx is the DIAG_FON_IDX block row selector
// (distinct from the coupling FON_IDX).
struct BlockPools {
    const CellPq*    cell_pq;
    const CellWin*   cell_win;
    const int*       cell_pack;
    const TermCoeff* term_coeff;
    const TermWin*   term_win;
    const int*       term_pack;
    const FonFactor* fon_pool;
    const FonSlot*   fon_slot_pool;
    const int*       fon_idx;
    const int*       fon_slot_idx;
};

// Reassemble Cell c from the CELL_POOL sub-pools: (p, q) from cell_pq, the
// (term_off, term_n) window from cell_win, selected by the (pq_id, win_id) pack entry.
inline Cell load_cell(const BlockPools& bp, int c) {
    const CellPq&  pq = bp.cell_pq[bp.cell_pack[2 * c]];
    const CellWin& wn = bp.cell_win[bp.cell_pack[2 * c + 1]];
    return Cell{pq.p, pq.q, wn.term_off, wn.term_n};
}

// Reassemble Term t from the TERM_POOL sub-pools: coeff from term_coeff, the
// (fon_off, fon_n) window from term_win, selected by the (coeff_id, win_id) pack entry.
inline Term load_term(const BlockPools& bp, int t) {
    const TermCoeff& cf = bp.term_coeff[bp.term_pack[2 * t]];
    const TermWin&   wn = bp.term_win[bp.term_pack[2 * t + 1]];
    return Term{cf.coeff, wn.fon_off, wn.fon_n};
}

// Off-diagonal H_ij = <K_i|H|K_j> coupling IR: 5-channel decomposition
// (energy, Fock, Lagrangian, ERI, overlap-FON).
namespace coupling {

// Value part of an E row; L stays inline in E_PACK_INTS (one (L, val_id) pack
// entry per row, into ETERM_VAL_POOL).
struct ETermVal{ double coeff; int fon_off; int fon_n; };
// coeff * prod(fons) * (F^alpha_L - F^beta_L)[p, q].
// Filatov et al., J. Chem. Phys. 147, 064104 (2017), App. B, Eqs. B2, B38-B49.
struct FockTerm{ int L; int p; int q;
                 double coeff; int fon_off; int fon_n; };
// coeff * prod(fons) * W[w];  w = lagrangian_pairs index.
struct LagrTerm{ int w; double coeff; int fon_off; int fon_n; };
// coeff * prod(fons) * (p,q|r,s)   spatial Mulliken active-orbital ERI.
struct EriTerm { int p; int q; int r; int s;
                 double coeff; int fon_off; int fon_n; };
// coeff * prod(fons)   (pure-FON overlap term)
struct STerm   { double coeff; int fon_off; int fon_n; };

// FockTerm split: (L,p,q) -> FockIdxPart, (coeff,fon_off,fon_n) -> FockValPart; each distinct-value interned; row = (idxpart_id, valpart_id).
struct FockIdxPart { int L; int p; int q; };
struct FockValPart { double coeff; int fon_off; int fon_n; };

inline FockTerm gather_fock(const FockIdxPart* idxpart, const FockValPart* valpart,
                            const int* pack, int t) {
    const FockIdxPart& ip = idxpart[pack[2 * t]];
    const FockValPart& vp = valpart[pack[2 * t + 1]];
    return FockTerm{ip.L, ip.p, ip.q, vp.coeff, vp.fon_off, vp.fon_n};
}

// ERI row column-store: a distinct EriTerm row splits into an index part
// (p, q, r, s) and a value part (coeff, fon_off, fon_n), each interned into its
// own distinct-value sub-pool; the row is a (idxpart_id, valpart_id) pack entry.
struct EriIdxPart { int p; int q; int r; int s; };
struct EriValPart { double coeff; int fon_off; int fon_n; };

inline EriTerm gather_eri(const EriIdxPart* idxpart, const EriValPart* valpart,
                          const int* pack, int t) {
    const EriIdxPart& ip = idxpart[pack[2 * t]];
    const EriValPart& vp = valpart[pack[2 * t + 1]];
    return EriTerm{ip.p, ip.q, ip.r, ip.s, vp.coeff, vp.fon_off, vp.fon_n};
}

// e_pack / fock_idx / lagr_idx / eri_idx / s_idx are int* windows.  e_pack holds
// n_e (L, val_id) pairs into ETERM_VAL_POOL; fock_idx / eri_idx select a row t
// gathered from the FOCK / ERI sub-pools (idxpart/valpart via the pack); lagr_idx /
// s_idx index CatalogData.lagr_row_pool / s_row_pool.
struct PairCoupling {
    int K_i, K_j;             // config pair, energy-catalog K-order, K_i < K_j
    int has_scaling;          // element carries an empirical damping header
    uint32_t e_off;    int n_e;     // n_e (L, val_id) pairs; 2*n_e ints in the window
    uint32_t fock_off; int n_fock;
    uint32_t lagr_off; int n_lagr;
    uint32_t eri_off;  int n_eri;
    uint32_t s_off;    int n_s;
    PairDeps deps;            // SI active-set footprint: fock/geminal/delta reads (serialized)
};

}  // namespace coupling

// Offset-ABI catalog header (POD, trivially-copyable). Pool MEMBERS are u32 ABSOLUTE
// byte offsets from the blob base (KIND-1); resolve via the Catalog accessors below.
// Counts reuse the scalar dimensions where one exists; pools without one carry their
// own n_* field.
struct CatalogData {
    int n_microstates;
    int n_configs;
    int n_geminals;              ///< slot g names a (scheme, pair), generation-independent
    int n_generations;           ///< number of FON generations = active pairs M/2
    int n_lagrangian_pairs;
    int n_active_orbitals;
    int n_electrons;             ///< active electrons; N==M variants have n_electrons == n_active_orbitals
    int scheme;                  ///< variant scheme selector (0 = default; multi-scheme variants use higher values)
    int n_orbitals_per_geminal;

    uint32_t string_table_off;   ///< byte offset of the string table (KIND-1); labels relative to it
    int      has_si_config_defs; ///< 1 if si_config_defs present, else 0

    uint32_t off_microstates;        // count n_microstates
    uint32_t off_geminal_templates;  // count n_geminals
    uint32_t off_lagrangian_pairs;   // count n_lagrangian_pairs
    uint32_t off_diag_deps;          // count n_configs (DiagDeps records)
    uint32_t off_si_config_names;    // count n_configs (u32[] of relative string offsets)
    uint32_t off_si_config_defs;     // count n_configs (u32[]); valid iff has_si_config_defs

    int n_delta_specs;   uint32_t off_delta_specs;
    int n_b50_pairs;     uint32_t off_b50_pairs;
    int n_pairs;         uint32_t off_pairs;
    int n_fon_pool;      uint32_t off_fon_pool;     // FON_VALUE_POOL (coupling + block fon_idx select)
    int n_fon_idx;       uint32_t off_fon_idx;      // FON_IDX coupling row selector
    int n_fock_idxpart;  uint32_t off_fock_idxpart;
    int n_fock_valpart;  uint32_t off_fock_valpart;
    int n_fock_pack;     uint32_t off_fock_pack;
    int n_eri_idxpart;   uint32_t off_eri_idxpart;
    int n_eri_valpart;   uint32_t off_eri_valpart;
    int n_eri_pack;      uint32_t off_eri_pack;
    int n_lagr_pool;     uint32_t off_lagr_row_pool;
    int n_e_val_pool;    uint32_t off_e_val_pool;
    int n_s_row_pool;    uint32_t off_s_row_pool;
    int n_weight_elems;  uint32_t off_weight_elems;
    int n_fon_slot_pool; uint32_t off_fon_slot_pool;
    int n_fon_slot_idx;  uint32_t off_fon_slot_idx;

    // Block-evaluator pools (DIAG path); counts derived by transitive reachability from BlockRows.
    int n_diag_fon_idx;  uint32_t off_diag_fon_idx;  // DIAG_FON_IDX block row selector
    int n_cell_pq;       uint32_t off_cell_pq;
    int n_cell_win;      uint32_t off_cell_win;
    int n_cell_pack;     uint32_t off_cell_pack;
    int n_term_coeff;    uint32_t off_term_coeff;
    int n_term_win;      uint32_t off_term_win;
    int n_term_pack;     uint32_t off_term_pack;

    // Signed transition-RDM rows (ordered gamma^{K_i,K_j}_{p,q}, both (p,q)
    // directions stored, no mirroring) + shared-determinant pair table.
    int n_rdm_signed_elems; uint32_t off_rdm_signed_elems;
    int n_sdet_pairs;    uint32_t off_sdet_pairs;
    int n_sdet_dets;     uint32_t off_sdet_dets;

    // geminal_orbitals backs the per-geminal orbital window (GeminalTemplate.orb_off/orb_n).
    int n_geminal_orbitals; uint32_t off_geminal_orbitals;  // active-orbital indices, [0, n_active_orbitals)
    int n_doci_c_ref;       uint32_t off_doci_c_ref;        // DociCRef pool (reserved)
    int n_sa_default_names;  uint32_t off_sa_default_names;  // u32[] relative string offsets
};

struct Catalog {
    const uint8_t*     base = nullptr;   ///< mapped blob root (KIND-1 offset resolution)
    const CatalogData* data = nullptr;   ///< catalog header; owned copy, not a blob alias

    template <class T>
    const T* pool_(const uint8_t* b, uint32_t off, int count) const {
        return count > 0 ? reinterpret_cast<const T*>(b + off) : nullptr;  // null sentinel
    }

    const Microstate*      microstates(const uint8_t* b)       const { return pool_<Microstate>(b, data->off_microstates, data->n_microstates); }
    const GeminalTemplate* geminal_templates(const uint8_t* b) const { return pool_<GeminalTemplate>(b, data->off_geminal_templates, data->n_geminals); }
    const int*             geminal_orbitals(const uint8_t* b)  const { return pool_<int>(b, data->off_geminal_orbitals, data->n_geminal_orbitals); }
    const DociCRef*        doci_c_ref(const uint8_t* b)        const { return pool_<DociCRef>(b, data->off_doci_c_ref, data->n_doci_c_ref); }
    const LagrangianPair*  lagrangian_pairs(const uint8_t* b)  const { return pool_<LagrangianPair>(b, data->off_lagrangian_pairs, data->n_lagrangian_pairs); }
    const DiagDeps*        diag_deps(const uint8_t* b)         const { return pool_<DiagDeps>(b, data->off_diag_deps, data->n_configs); }
    const DeltaSpec*       delta_specs(const uint8_t* b)       const { return pool_<DeltaSpec>(b, data->off_delta_specs, data->n_delta_specs); }
    const B50Pair*         b50_pairs(const uint8_t* b)         const { return pool_<B50Pair>(b, data->off_b50_pairs, data->n_b50_pairs); }
    const coupling::PairCoupling* pairs(const uint8_t* b)      const { return pool_<coupling::PairCoupling>(b, data->off_pairs, data->n_pairs); }
    const FonFactor*       fon_pool(const uint8_t* b)          const { return pool_<FonFactor>(b, data->off_fon_pool, data->n_fon_pool); }
    const int*             fon_idx(const uint8_t* b)           const { return pool_<int>(b, data->off_fon_idx, data->n_fon_idx); }
    const coupling::FockIdxPart* fock_idxpart(const uint8_t* b) const { return pool_<coupling::FockIdxPart>(b, data->off_fock_idxpart, data->n_fock_idxpart); }
    const coupling::FockValPart* fock_valpart(const uint8_t* b) const { return pool_<coupling::FockValPart>(b, data->off_fock_valpart, data->n_fock_valpart); }
    const int*             fock_pack(const uint8_t* b)         const { return pool_<int>(b, data->off_fock_pack, data->n_fock_pack); }
    const coupling::EriIdxPart* eri_idxpart(const uint8_t* b)  const { return pool_<coupling::EriIdxPart>(b, data->off_eri_idxpart, data->n_eri_idxpart); }
    const coupling::EriValPart* eri_valpart(const uint8_t* b)  const { return pool_<coupling::EriValPart>(b, data->off_eri_valpart, data->n_eri_valpart); }
    const int*             eri_pack(const uint8_t* b)          const { return pool_<int>(b, data->off_eri_pack, data->n_eri_pack); }
    const coupling::LagrTerm* lagr_row_pool(const uint8_t* b)  const { return pool_<coupling::LagrTerm>(b, data->off_lagr_row_pool, data->n_lagr_pool); }
    const coupling::ETermVal* e_val_pool(const uint8_t* b)     const { return pool_<coupling::ETermVal>(b, data->off_e_val_pool, data->n_e_val_pool); }
    const coupling::STerm* s_row_pool(const uint8_t* b)        const { return pool_<coupling::STerm>(b, data->off_s_row_pool, data->n_s_row_pool); }
    const BlockRow*        weight_elems(const uint8_t* b)      const { return pool_<BlockRow>(b, data->off_weight_elems, data->n_weight_elems); }
    const FonSlot*         fon_slot_pool(const uint8_t* b)     const { return pool_<FonSlot>(b, data->off_fon_slot_pool, data->n_fon_slot_pool); }
    const int*             fon_slot_idx(const uint8_t* b)      const { return pool_<int>(b, data->off_fon_slot_idx, data->n_fon_slot_idx); }
    const int*             diag_fon_idx(const uint8_t* b)      const { return pool_<int>(b, data->off_diag_fon_idx, data->n_diag_fon_idx); }
    const CellPq*          cell_pq(const uint8_t* b)           const { return pool_<CellPq>(b, data->off_cell_pq, data->n_cell_pq); }
    const CellWin*         cell_win(const uint8_t* b)          const { return pool_<CellWin>(b, data->off_cell_win, data->n_cell_win); }
    const int*             cell_pack(const uint8_t* b)         const { return pool_<int>(b, data->off_cell_pack, data->n_cell_pack); }
    const TermCoeff*       term_coeff(const uint8_t* b)        const { return pool_<TermCoeff>(b, data->off_term_coeff, data->n_term_coeff); }
    const TermWin*         term_win(const uint8_t* b)          const { return pool_<TermWin>(b, data->off_term_win, data->n_term_win); }
    const int*             term_pack(const uint8_t* b)         const { return pool_<int>(b, data->off_term_pack, data->n_term_pack); }
    const BlockRow*        rdm_signed_elems(const uint8_t* b)  const { return pool_<BlockRow>(b, data->off_rdm_signed_elems, data->n_rdm_signed_elems); }
    const SdetPair*        sdet_pairs(const uint8_t* b)        const { return pool_<SdetPair>(b, data->off_sdet_pairs, data->n_sdet_pairs); }
    const SdetDet*         sdet_dets(const uint8_t* b)         const { return pool_<SdetDet>(b, data->off_sdet_dets, data->n_sdet_dets); }

    BlockPools block_pools(const uint8_t* b) const {
        return BlockPools{ cell_pq(b), cell_win(b), cell_pack(b), term_coeff(b),
                           term_win(b), term_pack(b), fon_pool(b), fon_slot_pool(b),
                           diag_fon_idx(b), fon_slot_idx(b) };
    }
    DiagDepsView diag_deps_view(const uint8_t* b, int K) const {
        return resolve_diag_deps(b, diag_deps(b)[K]);
    }

    // String accessors (RELATIVE scheme): rel is a byte offset RELATIVE to string_table_off.
    const char* string_at(uint32_t rel) const {
        return reinterpret_cast<const char*>(base + data->string_table_off + rel);
    }
    const char* si_config_name(int K) const {
        if (!base || K < 0 || K >= data->n_configs) return nullptr;
        const uint32_t* idx = reinterpret_cast<const uint32_t*>(base + data->off_si_config_names);
        return string_at(idx[K]);
    }
    const char* si_config_def(int K) const {
        if (!base || !data->has_si_config_defs || K < 0 || K >= data->n_configs) return nullptr;
        const uint32_t* idx = reinterpret_cast<const uint32_t*>(base + data->off_si_config_defs);
        return string_at(idx[K]);
    }
    /// Default SA-config display name i, or nullptr if the catalog has no sa_default_names section.
    const char* sa_default_name(int i) const {
        if (!base || i < 0 || i >= data->n_sa_default_names) return nullptr;
        const uint32_t* idx = reinterpret_cast<const uint32_t*>(base + data->off_sa_default_names);
        return string_at(idx[i]);
    }
};

/// Loads and caches the (N,M,spin[,units]) catalog blob for process lifetime; throws
/// PSIEXCEPTION if unsupported, malformed, or mismatched with the requested (N,M).
/// units = per-geminal orbital widths; empty (default) or all-2 selects the all-2-orbital
/// catalog reks{N}{M}_spin{S}.bin, else reks{N}{M}_u{w0}{w1}..._spin{S}.bin.
Catalog make_catalog(int N, int M, int spin, const std::vector<int>& units = {});

/// Display letter for a FON generation index: 0->'n', 1->'m', 2->'u', 3->'v',
/// 4->'w'. Throws if gen is outside [0, kMaxGen).
char generation_letter(int gen);

/// Wavefunction array-variable base name for a FON generation: gen 0 -> "REKS FON",
/// gen >= 1 -> "REKS <LETTER>_FON" (M_FON, U_FON, V_FON, W_FON).
std::string fon_array_name(int gen);

/// True iff make_catalog(N, M, spin[, units]) is a registered variant.
bool variant_supported(int N, int M, int spin, const std::vector<int>& units = {});

/// Registered variants formatted as "[N,M,S], ...".
std::string supported_variants_str();

/// Default SI si_cassettes: single si_cassette containing all K indices in [0, n_configs).
std::vector<std::vector<int>> default_si_indices(const Catalog& s);

/// si_config_names display name -> global config index K (case-insensitive),
/// or -1 if the name is not in the catalog.
int find_config_index(const Catalog& s, const std::string& name);

/// si_config_names joined as "NAME1, NAME2, ..." in catalog order.
std::string config_names_csv(const Catalog& s);

/// find_config_index, throwing PsiException with the valid-name list on miss.
int config_index_by_name(const Catalog& s, const std::string& name);

/// Default SA-config display names: the catalog's sa_default_names section when
/// present, else PPS1 + OSS1..OSS(n_active_orbitals/2).
std::vector<std::string> default_sa_config_names(const Catalog& s);

/// Uniform weights vector of length n; each entry = 1.0 / n. Returns empty
/// vector when n <= 0.
std::vector<double> uniform_weights(int n);

/// True iff the catalog provides a diabatic RDM (n_rdm_signed_elems > 0).
bool has_diabatic_rdm(const Catalog& cat);

/// Active-orbital ERI (r,s) pairs of the cassette's delta specs, canonical r <= s
/// and sorted lexicographically. Empty when the cassette references no delta specs.
std::vector<std::pair<int,int>> collect_eri_pairs(const Cassette&   cassette);

/// Owning-vector copy of the catalog's lagrangian_pairs (length n_lagrangian_pairs).
std::vector<LagrangianPair> lagrangian_pairs_view(const Catalog& cat);

// Compile-time ABI lock: serialized struct geometry + semantic constants must equal the
// reks_layout.json single source (drives the runtime layout_hash; a drift breaks the build).
static_assert(sizeof(FonFactor) == 16 && alignof(FonFactor) == 4, "FonFactor");
static_assert(sizeof(FonSlot) == 12 && alignof(FonSlot) == 4, "FonSlot");
static_assert(sizeof(TermCoeff) == 8 && alignof(TermCoeff) == 8, "TermCoeff");
static_assert(sizeof(TermWin) == 8 && alignof(TermWin) == 4, "TermWin");
static_assert(sizeof(CellPq) == 8 && alignof(CellPq) == 4, "CellPq");
static_assert(sizeof(CellWin) == 8 && alignof(CellWin) == 4, "CellWin");
static_assert(sizeof(GeminalTemplate) == 12 && alignof(GeminalTemplate) == 4, "GeminalTemplate");
static_assert(sizeof(LagrangianPair) == 8 && alignof(LagrangianPair) == 4, "LagrangianPair");
static_assert(sizeof(coupling::FockIdxPart) == 12 && alignof(coupling::FockIdxPart) == 4, "FockIdxPart");
static_assert(sizeof(coupling::FockValPart) == 16 && alignof(coupling::FockValPart) == 8, "FockValPart");
static_assert(sizeof(coupling::EriIdxPart) == 16 && alignof(coupling::EriIdxPart) == 4, "EriIdxPart");
static_assert(sizeof(coupling::EriValPart) == 16 && alignof(coupling::EriValPart) == 8, "EriValPart");
static_assert(sizeof(coupling::ETermVal) == 16 && alignof(coupling::ETermVal) == 8, "ETermVal");
static_assert(sizeof(coupling::STerm) == 16 && alignof(coupling::STerm) == 8, "STerm");
static_assert(sizeof(coupling::LagrTerm) == 24 && alignof(coupling::LagrTerm) == 8, "LagrTerm");
static_assert(sizeof(BlockRow) == 16 && alignof(BlockRow) == 4, "BlockRow");
static_assert(sizeof(SdetPair) == 16 && alignof(SdetPair) == 4, "SdetPair");
static_assert(sizeof(SdetDet) == 16 && alignof(SdetDet) == 4, "SdetDet");
static_assert(sizeof(B50Pair) == 8 && alignof(B50Pair) == 4, "B50Pair");
static_assert(sizeof(Microstate) == 32 && alignof(Microstate) == 1, "Microstate");
static_assert(offsetof(Microstate, beta) == 16, "Microstate offs");
static_assert(sizeof(DeltaSpec) == 8 && alignof(DeltaSpec) == 4, "DeltaSpec");
static_assert(sizeof(DociCRef) == 12 && alignof(DociCRef) == 4, "DociCRef");
// make_catalog memcpy's the header out of the blob by sizeof, so its size/layout is ABI.
static_assert(sizeof(CatalogData) == 308 && alignof(CatalogData) == 4, "CatalogData");
static_assert(std::is_trivially_copyable<CatalogData>::value, "CatalogData trivially copyable");
static_assert(kMaxGen == 5, "kMaxGen");
static_assert(kMaxActiveOrb == 16, "kMaxActiveOrb");
static_assert(kFonLinear == 0 && kFonSqrtGroup == 1 && kFonFinterp == 2 && kFonDociC == 3, "FonKind values");

}  // namespace studio
}  // namespace reks
}  // namespace psi
