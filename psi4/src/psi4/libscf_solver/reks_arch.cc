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

#include "reks_arch.h"
#include "reks_layout_hash.h"  // generated: constexpr uint64_t REKS_LAYOUT_HASH

#include "reks_cassette.h"
#include "reks_studio_eval.h"
#include "reks_si_types.h"
#include "reks_math.h"

#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libpsi4util/process.h"

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <mutex>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace psi {
namespace reks {
namespace studio {

namespace {

std::filesystem::path catalog_dir() {
    return std::filesystem::path(Process::environment.get_datadir()) / "reks_catalog";
}
// Widths are single decimal digits (kMaxGemOrb <= 8), so the _u segment concatenates
// them without a delimiter.
std::string catalog_stem(int N, int M, int spin, const std::vector<int>& units) {
    std::string stem = "reks" + std::to_string(N) + std::to_string(M);
    bool has_wide = false;
    for (int w : units)
        if (w != 2) { has_wide = true; break; }
    if (has_wide) {
        stem += "_u";
        for (int w : units) stem += std::to_string(w);
    }
    stem += "_spin" + std::to_string(spin);
    return stem;
}
std::filesystem::path catalog_blob_path(int N, int M, int spin, const std::vector<int>& units = {}) {
    return catalog_dir() / (catalog_stem(N, M, spin, units) + ".bin");
}

}  // namespace

// Existence check only; does not open or validate the blob, so a present file
// may still fail to load.
bool variant_supported(int N, int M, int spin, const std::vector<int>& units) {
    std::error_code ec;
    return std::filesystem::exists(catalog_blob_path(N, M, spin, units), ec);
}

// List installed variants by scanning reks_catalog/ for reks{N}{M}[_u{widths}]_spin{S}.bin.
// N == M, so the {N}{M} head splits in half.
std::string supported_variants_str() {
    std::error_code ec;
    std::vector<std::string> found;
    for (const auto& entry : std::filesystem::directory_iterator(catalog_dir(), ec)) {
        const std::string name = entry.path().filename().string();
        if (name.rfind("reks", 0) != 0) continue;
        const auto spin_pos = name.find("_spin");
        const auto bin_pos = name.rfind(".bin");
        if (spin_pos == std::string::npos || bin_pos == std::string::npos || bin_pos <= spin_pos)
            continue;
        std::string head = name.substr(4, spin_pos - 4);   // {N}{M} or {N}{M}_u{widths}
        const std::string s = name.substr(spin_pos + 5, bin_pos - (spin_pos + 5));
        std::string units;
        const auto u_pos = head.find("_u");
        if (u_pos != std::string::npos) {
            units = head.substr(u_pos + 2);
            head = head.substr(0, u_pos);
        }
        if (head.size() < 2 || head.size() % 2 != 0) continue;
        std::string label = "[" + head.substr(0, head.size() / 2) + "," +
                            head.substr(head.size() / 2) + "," + s + "]";
        if (!units.empty()) label += "(u=" + units + ")";
        found.push_back(label);
    }
    std::sort(found.begin(), found.end());
    std::string out;
    for (size_t i = 0; i < found.size(); ++i) {
        if (i) out += ", ";
        out += found[i];
    }
    return out.empty() ? "(none found in " + catalog_dir().string() + ")" : out;
}

namespace {

// Blob preamble constants; the loader validates them and fails closed on mismatch.
constexpr uint32_t kBlobMagic     = 0x31534B52u;  // 'RKS1'
constexpr uint32_t kBlobVersionV4 = 4u;
constexpr uint32_t kEndianTag     = 0x04030201u;
// Layout hash of the v4 ABI, build-generated from reks_layout.json into reks_layout_hash.h.
constexpr uint64_t kReksLayoutHash = REKS_LAYOUT_HASH;
// Pins the v4 wire ABI: a reks_layout.json edit trips the build here, not a load-time mismatch.
static_assert(REKS_LAYOUT_HASH == 0x68d2ca65a8d3b712ULL,
              "reks_layout.json drifted from the frozen v4 wire ABI (REKS_LAYOUT_HASH pin)");
constexpr size_t   kPreambleSize   = 24;  // magic+version+endian (u32*3) + hash (u64) + blob_size (u32)

// Validates the blob preamble against the constants above; throws PSIEXCEPTION on the first
// mismatch (fail-closed).
void validate_preamble(const uint8_t* base, size_t size) {
    // The preamble floor must hold before any field read (version @ base+4) can be in bounds.
    if (size < kPreambleSize)
        throw PSIEXCEPTION("REKS catalog blob: file too small (truncated preamble)");
    uint32_t magic, version, endian, blob_size;
    uint64_t hash;
    std::memcpy(&magic,     base + 0,  4);
    std::memcpy(&version,   base + 4,  4);
    std::memcpy(&endian,    base + 8,  4);
    std::memcpy(&hash,      base + 12, 8);
    std::memcpy(&blob_size, base + 20, 4);
    if (magic != kBlobMagic)  throw PSIEXCEPTION("REKS catalog blob: bad magic");
    if (endian != kEndianTag) throw PSIEXCEPTION("REKS catalog blob: endian mismatch");
    if (version != kBlobVersionV4)
        throw PSIEXCEPTION("REKS catalog blob: format version mismatch");
    if (hash != kReksLayoutHash)
        throw PSIEXCEPTION("REKS catalog blob: layout hash mismatch");
    // Version and hash precede this floor: sizeof(CatalogData) is ABI-specific, so a foreign-ABI
    // blob must be reported as a version/hash mismatch rather than as a truncation.
    if (size < kPreambleSize + sizeof(CatalogData))
        throw PSIEXCEPTION("REKS catalog blob: file too small (truncated header)");
    if (blob_size != size) throw PSIEXCEPTION("REKS catalog blob: size mismatch");
}

// Bounds-check every offset reachable from the header (pool spans, nested PairCoupling /
// DiagDeps int windows, and relative string offsets) so a corrupt-but-right-size blob fails
// closed at load instead of dereferencing out of bounds in the hot loops. Runs once.
void validate_blob_offsets(const uint8_t* base, uint32_t blob_size, const CatalogData* h) {
    const uint64_t data_start = kPreambleSize + sizeof(CatalogData);
    auto span = [&](uint32_t off, long long count, size_t elem, const char* what) {
        if (count <= 0) return;  // absent pool: off==0, accessor returns nullptr
        const uint64_t end = static_cast<uint64_t>(off) + static_cast<uint64_t>(count) * elem;
        if (off < data_start || end > blob_size)
            throw PSIEXCEPTION(std::string("REKS catalog blob: pool '") + what + "' out of bounds");
    };
    span(h->off_microstates,       h->n_microstates,      sizeof(Microstate),            "microstates");
    span(h->off_geminal_templates, h->n_geminals,         sizeof(GeminalTemplate),       "geminal_templates");
    span(h->off_lagrangian_pairs,  h->n_lagrangian_pairs, sizeof(LagrangianPair),        "lagrangian_pairs");
    span(h->off_diag_deps,         h->n_configs,          sizeof(DiagDeps),              "diag_deps");
    span(h->off_si_config_names,   h->n_configs,          sizeof(uint32_t),              "si_config_names");
    span(h->off_si_config_defs,    h->has_si_config_defs ? h->n_configs : 0,
                                                          sizeof(uint32_t),              "si_config_defs");
    span(h->off_delta_specs,       h->n_delta_specs,      sizeof(DeltaSpec),             "delta_specs");
    span(h->off_b50_pairs,         h->n_b50_pairs,        sizeof(B50Pair),               "b50_pairs");
    span(h->off_pairs,             h->n_pairs,            sizeof(coupling::PairCoupling), "pairs");
    span(h->off_fon_pool,          h->n_fon_pool,         sizeof(FonFactor),             "fon_pool");
    span(h->off_fon_idx,           h->n_fon_idx,          sizeof(int),                   "fon_idx");
    span(h->off_fock_idxpart,      h->n_fock_idxpart,     sizeof(coupling::FockIdxPart), "fock_idxpart");
    span(h->off_fock_valpart,      h->n_fock_valpart,     sizeof(coupling::FockValPart), "fock_valpart");
    span(h->off_fock_pack,         h->n_fock_pack,        sizeof(int),                   "fock_pack");
    span(h->off_eri_idxpart,       h->n_eri_idxpart,      sizeof(coupling::EriIdxPart),  "eri_idxpart");
    span(h->off_eri_valpart,       h->n_eri_valpart,      sizeof(coupling::EriValPart),  "eri_valpart");
    span(h->off_eri_pack,          h->n_eri_pack,         sizeof(int),                   "eri_pack");
    span(h->off_lagr_row_pool,     h->n_lagr_pool,        sizeof(coupling::LagrTerm),    "lagr_row_pool");
    span(h->off_e_val_pool,        h->n_e_val_pool,       sizeof(coupling::ETermVal),    "e_val_pool");
    span(h->off_s_row_pool,        h->n_s_row_pool,       sizeof(coupling::STerm),       "s_row_pool");
    span(h->off_weight_elems,      h->n_weight_elems,     sizeof(BlockRow),              "weight_elems");
    span(h->off_fon_slot_pool,     h->n_fon_slot_pool,    sizeof(FonSlot),               "fon_slot_pool");
    span(h->off_fon_slot_idx,      h->n_fon_slot_idx,     sizeof(int),                   "fon_slot_idx");
    span(h->off_diag_fon_idx,      h->n_diag_fon_idx,     sizeof(int),                   "diag_fon_idx");
    span(h->off_cell_pq,           h->n_cell_pq,          sizeof(CellPq),                "cell_pq");
    span(h->off_cell_win,          h->n_cell_win,         sizeof(CellWin),               "cell_win");
    span(h->off_cell_pack,         h->n_cell_pack,        sizeof(int),                   "cell_pack");
    span(h->off_term_coeff,        h->n_term_coeff,       sizeof(TermCoeff),             "term_coeff");
    span(h->off_term_win,          h->n_term_win,         sizeof(TermWin),               "term_win");
    span(h->off_term_pack,         h->n_term_pack,        sizeof(int),                   "term_pack");
    span(h->off_rdm_signed_elems,  h->n_rdm_signed_elems, sizeof(BlockRow),              "rdm_signed_elems");
    span(h->off_sdet_pairs,        h->n_sdet_pairs,       sizeof(SdetPair),              "sdet_pairs");
    span(h->off_sdet_dets,         h->n_sdet_dets,        sizeof(SdetDet),               "sdet_dets");
    span(h->off_geminal_orbitals,  h->n_geminal_orbitals, sizeof(int),                   "geminal_orbitals");
    span(h->off_doci_c_ref,        h->n_doci_c_ref,       sizeof(DociCRef),              "doci_c_ref");
    span(h->off_sa_default_names,  h->n_sa_default_names, sizeof(uint32_t),              "sa_default_names");

    // Nested KIND-1 int windows inside the PairCoupling / DiagDeps records (read only after
    // their parent pool spans above are validated, so these dereferences are in-bounds).
    const auto* pairs = reinterpret_cast<const coupling::PairCoupling*>(base + h->off_pairs);
    for (int p = 0; p < h->n_pairs; ++p) {
        const coupling::PairCoupling& pc = pairs[p];
        span(pc.e_off,    2LL * pc.n_e, sizeof(int), "pair.e_pack");
        span(pc.fock_off, pc.n_fock,    sizeof(int), "pair.fock_idx");
        span(pc.lagr_off, pc.n_lagr,    sizeof(int), "pair.lagr_idx");
        span(pc.eri_off,  pc.n_eri,     sizeof(int), "pair.eri_idx");
        span(pc.s_off,    pc.n_s,       sizeof(int), "pair.s_idx");
        span(pc.deps.fock_off,  pc.deps.fock_n,  sizeof(int), "pair.deps.fock");
        for (int g = 0; g < kMaxGen; ++g)
            span(pc.deps.gem[g].off, pc.deps.gem[g].n, sizeof(int), "pair.deps.gem");
        span(pc.deps.delta_off, pc.deps.delta_n, sizeof(int), "pair.deps.delta");
    }
    const auto* dd = reinterpret_cast<const DiagDeps*>(base + h->off_diag_deps);
    for (int K = 0; K < h->n_configs; ++K) {
        span(dd[K].mw_off, dd[K].mw_n, sizeof(int), "diag.mw");
        for (int g = 0; g < kMaxGen; ++g)
            span(dd[K].gem[g].off, dd[K].gem[g].n, sizeof(int), "diag.gem");
    }

    // String table base, then every relative string offset must land inside the table region.
    if (h->string_table_off < data_start || h->string_table_off >= blob_size)
        throw PSIEXCEPTION("REKS catalog blob: string_table out of bounds");
    const uint64_t str_room = static_cast<uint64_t>(blob_size) - h->string_table_off;
    auto str = [&](uint32_t rel, const char* what) {
        if (rel >= str_room)
            throw PSIEXCEPTION(std::string("REKS catalog blob: string offset '") + what + "' out of bounds");
    };
    const auto* names = reinterpret_cast<const uint32_t*>(base + h->off_si_config_names);
    for (int K = 0; K < h->n_configs; ++K) str(names[K], "si_config_name");
    if (h->has_si_config_defs) {
        const auto* defs = reinterpret_cast<const uint32_t*>(base + h->off_si_config_defs);
        for (int K = 0; K < h->n_configs; ++K) str(defs[K], "si_config_def");
    }
}

struct CatalogRegistryEntry {
    std::vector<uint8_t> buf;
    CatalogData          hdr;
};

}  // namespace

// Structural validation of a native v4 catalog against the runtime capacities (kMaxGen,
// kMaxActiveOrb, kMaxGemOrb) and the index invariants of the geminal / FON / DociCRef pools.
// Fails closed on the first violation, so a corrupt blob throws here instead of reading out of
// bounds in the hot loops.
static void validate_v4_catalog(const Catalog& s, int M) {
    const uint8_t* base = s.base;
    const CatalogData* h = s.data;
    if (h->n_generations > kMaxGen)
        throw PSIEXCEPTION("REKS v4 catalog: n_generations exceeds kMaxGen");
    if (h->n_active_orbitals > kMaxActiveOrb)
        throw PSIEXCEPTION("REKS v4 catalog: n_active_orbitals (" +
                           std::to_string(h->n_active_orbitals) + ") exceeds kMaxActiveOrb (" +
                           std::to_string(kMaxActiveOrb) + ")");
    const GeminalTemplate* tpl = s.geminal_templates(base);
    const int* orbs = s.geminal_orbitals(base);
    // The template table spans pairing schemes x pairs (slot g is generation-independent but
    // scheme-specific): each scheme partitions the M active orbitals, so the width invariant holds
    // per scheme -- sum of orb_n over the slots of one scheme == M.
    std::vector<int> scheme_sum;
    int max_w = 0;
    for (int g = 0; g < h->n_geminals; ++g) {
        const int off = tpl[g].orb_off, w = tpl[g].orb_n, sc = tpl[g].scheme;
        // Every scheme needs >= 1 slot, so a valid scheme index never reaches n_geminals; the cap
        // also keeps scheme_sum below from resizing to a corrupt-header-controlled length.
        if (sc < 0 || sc >= h->n_geminals)
            throw PSIEXCEPTION("REKS v4 catalog: geminal scheme index out of range");
        if (w < 2) throw PSIEXCEPTION("REKS v4 catalog: geminal width < 2");
        if (w > kMaxGemOrb)
            throw PSIEXCEPTION("REKS v4 catalog: geminal width (" + std::to_string(w) +
                               ") exceeds kMaxGemOrb (" + std::to_string(kMaxGemOrb) + ")");
        if (off < 0 || off + w > h->n_geminal_orbitals)
            throw PSIEXCEPTION("REKS v4 catalog: geminal orbital window out of bounds");
        for (int j = 0; j < w; ++j)
            if (orbs[off + j] < 0 || orbs[off + j] >= M)
                throw PSIEXCEPTION("REKS v4 catalog: geminal orbital index out of [0,M)");
        if (sc >= static_cast<int>(scheme_sum.size())) scheme_sum.resize(sc + 1, 0);
        scheme_sum[sc] += w;
        if (w > max_w) max_w = w;
    }
    for (size_t sc = 0; sc < scheme_sum.size(); ++sc) {
        if (scheme_sum[sc] == 0)
            throw PSIEXCEPTION("REKS v4 catalog: pairing scheme " + std::to_string(sc) +
                               " has no geminal slots");
        if (scheme_sum[sc] != M)
            throw PSIEXCEPTION("REKS v4 catalog: sum of geminal widths of scheme " +
                               std::to_string(sc) + " (" + std::to_string(scheme_sum[sc]) +
                               ") != M (" + std::to_string(M) + ")");
    }
    if (h->n_orbitals_per_geminal != max_w)
        throw PSIEXCEPTION("REKS v4 catalog: n_orbitals_per_geminal != max geminal width");
    // Slot pools are checked first: the factor checks below dereference sp[si[...]].
    const FonFactor* fp = s.fon_pool(base);
    const FonSlot*   sp = s.fon_slot_pool(base);
    const int*       si = s.fon_slot_idx(base);
    const int n_slot = h->n_fon_slot_pool;
    const int n_sidx = h->n_fon_slot_idx;
    for (int i = 0; i < n_slot; ++i) {
        const FonSlot& sl = sp[i];
        if (sl.gen < 0 || sl.gen >= kMaxGen)
            throw PSIEXCEPTION("REKS v4 catalog: FonSlot generation out of [0,kMaxGen)");
        if (sl.g < 0 || sl.g >= h->n_geminals)
            throw PSIEXCEPTION("REKS v4 catalog: FonSlot geminal index out of range");
        if (sl.occ_idx < 0 || sl.occ_idx >= tpl[sl.g].orb_n)
            throw PSIEXCEPTION("REKS v4 catalog: FonSlot occ_idx out of geminal width");
    }
    for (int i = 0; i < n_sidx; ++i)
        if (si[i] < 0 || si[i] >= n_slot)
            throw PSIEXCEPTION("REKS v4 catalog: fon_slot_idx entry out of slot-pool range");
    auto check_window = [&](const FonFactor& f, const char* kind) {
        if (f.rad_off < 0 ||
            static_cast<int64_t>(f.rad_off) + static_cast<int64_t>(f.rad_n) > n_sidx)
            throw PSIEXCEPTION(std::string("REKS v4 catalog: ") + kind +
                               " slot window out of fon_slot_idx range");
    };
    for (int i = 0; i < h->n_fon_pool; ++i) {
        const FonFactor& f = fp[i];
        if (f.kind == kFonDociC)
            throw PSIEXCEPTION("REKS v4 catalog: kFonDociC factor has no runtime evaluator");
        if (f.kind == kFonLinear) {
            if (f.slot < 0 || f.slot >= n_sidx)
                throw PSIEXCEPTION("REKS v4 catalog: kFonLinear slot out of fon_slot_idx range");
        } else if (f.kind == kFonSqrtGroup) {
            if (f.rad_n < 1) throw PSIEXCEPTION("REKS v4 catalog: kFonSqrtGroup radicand empty");
            check_window(f, "kFonSqrtGroup");
        } else if (f.kind == kFonFinterp) {
            // A window of >= 2 slots sharing one (gen,g) keeps f_interp's argument
            // x = prod_j n[occ_idx_j] inside its [0,1] domain: sum_i n_i = 2 over a single
            // geminal gives x <= (2/rad_n)^rad_n <= 1 for rad_n >= 2.
            if (f.rad_n < 2) throw PSIEXCEPTION("REKS v4 catalog: kFonFinterp window < 2 slots");
            check_window(f, "kFonFinterp");
            const FonSlot& s0 = sp[si[f.rad_off]];
            for (int j = 0; j < f.rad_n; ++j) {
                const FonSlot& sl = sp[si[f.rad_off + j]];
                if (sl.gen != s0.gen || sl.g != s0.g)
                    throw PSIEXCEPTION("REKS v4 catalog: kFonFinterp window spans multiple geminals");
            }
        } else {
            throw PSIEXCEPTION("REKS v4 catalog: unknown FON factor kind " + std::to_string(f.kind));
        }
    }
    // DociCRef fields index geminal g's 2e-DOCI: a w x w problem for w = orb_n(g) (one doubly
    // occupied orbital per determinant), so comp in [0,w) and state in [1,w).
    const DociCRef* dc = s.doci_c_ref(base);
    for (int i = 0; i < h->n_doci_c_ref; ++i) {
        const int w = (dc[i].g >= 0 && dc[i].g < h->n_geminals) ? tpl[dc[i].g].orb_n : -1;
        if (w < 0 || dc[i].state < 1 || dc[i].state >= w || dc[i].comp < 0 || dc[i].comp >= w)
            throw PSIEXCEPTION("REKS v4 catalog: DociCRef field out of bounds");
    }
}

// FON Hessian is block-diagonal across generations iff each C_L^(K) reads geminals
// from a single generation (cross-gen mixed second derivatives vanish term by term).
// A config spanning two generations makes the cross block nonzero; reject at load.
static void assert_fon_layer_separability(const Catalog& s) {
    const uint8_t* base = s.base;
    for (int K = 0; K < s.data->n_configs; ++K) {
        const DiagDepsView dd = s.diag_deps_view(base, K);
        int n_nonempty = 0;
        for (int gen = 0; gen < kMaxGen; ++gen)
            if (!dd.geminal_reads[gen].empty()) ++n_nonempty;
        if (n_nonempty > 1)
            throw PSIEXCEPTION(
                "make_catalog: config K=" + std::to_string(K) +
                " reads geminals from more than one FON generation; the block-diagonal "
                "FON Hessian invariant the gradient engine (reks_gradient_engine) "
                "depends on does not hold for this catalog");
    }
}

char generation_letter(int gen) {
    static const char letters[kMaxGen] = {'n', 'm', 'u', 'v', 'w'};
    if (gen < 0 || gen >= kMaxGen)
        throw PSIEXCEPTION("generation_letter: gen " + std::to_string(gen) +
                           " out of range [0," + std::to_string(kMaxGen) + ")");
    return letters[gen];
}

std::string fon_array_name(int gen) {
    if (gen == 0) return "REKS FON";
    const char up = static_cast<char>(generation_letter(gen) - 'a' + 'A');
    return std::string("REKS ") + up + "_FON";
}

// Only the first request per composed blob path touches the filesystem; later
// requests return the cached entry.
Catalog make_catalog(int N, int M, int spin, const std::vector<int>& units) {
    // std::map nodes are pointer-stable; buf.data()/&hdr stay valid for process
    // lifetime. Buffer is immutable after init; reads are lock-free.
    static std::mutex mtx;
    static std::map<std::string, CatalogRegistryEntry> registry;

    std::lock_guard<std::mutex> lock(mtx);
    const std::filesystem::path path = catalog_blob_path(N, M, spin, units);
    const std::string key = path.string();
    auto it = registry.find(key);
    if (it == registry.end()) {
        std::ifstream f(path, std::ios::binary | std::ios::ate);
        if (!f)
            throw PSIEXCEPTION("REKS catalog blob not found: " + path.string() +
                               " (expected an installed reks_catalog/*.bin in the Psi4 data dir)");
        const std::streamsize size = f.tellg();
        f.seekg(0, std::ios::beg);
        CatalogRegistryEntry entry{};
        // Default allocator alignment (>=8 bytes) is sufficient for all double-bearing pools.
        entry.buf.resize(static_cast<size_t>(size));
        if (!f.read(reinterpret_cast<char*>(entry.buf.data()), size))
            throw PSIEXCEPTION("REKS catalog blob: read failed: " + path.string());

        validate_preamble(entry.buf.data(), entry.buf.size());
        std::memcpy(&entry.hdr, entry.buf.data() + kPreambleSize, sizeof(CatalogData));
        // The filename is the only binding of bytes to variant; cross-check the active
        // space so a mislabeled blob fails closed instead of loading wrong dimensions.
        if (entry.hdr.n_active_orbitals != M)
            throw PSIEXCEPTION("REKS catalog blob: active-space mismatch for " + path.string() +
                               " (header n_active_orbitals=" + std::to_string(entry.hdr.n_active_orbitals) +
                               ", requested M=" + std::to_string(M) + ")");
        const uint8_t* base = entry.buf.data();
        validate_blob_offsets(base, static_cast<uint32_t>(entry.buf.size()), &entry.hdr);

        // Fail-closed: double-bearing pool starts must be 8-byte aligned. (The buffer keeps its
        // heap allocation across the move-insert below, so the addresses checked here are final.)
        auto check8 = [&](uint32_t off, int count) {
            if (count > 0 && (reinterpret_cast<uintptr_t>(base) + off) % 8 != 0)
                throw PSIEXCEPTION("REKS catalog blob: pool misaligned");
        };
        check8(entry.hdr.off_term_coeff,   entry.hdr.n_term_coeff);
        check8(entry.hdr.off_lagr_row_pool, entry.hdr.n_lagr_pool);
        check8(entry.hdr.off_fock_valpart, entry.hdr.n_fock_valpart);
        check8(entry.hdr.off_eri_valpart,  entry.hdr.n_eri_valpart);
        check8(entry.hdr.off_e_val_pool,   entry.hdr.n_e_val_pool);
        check8(entry.hdr.off_s_row_pool,   entry.hdr.n_s_row_pool);

        Catalog v4cat;
        v4cat.base = entry.buf.data();
        v4cat.data = &entry.hdr;
        validate_v4_catalog(v4cat, M);

        // Insert only the fully validated entry: a throw above must not cache a bad catalog.
        it = registry.emplace(key, std::move(entry)).first;
    }

    Catalog cat;
    cat.base = it->second.buf.data();
    cat.data = &it->second.hdr;
    assert_fon_layer_separability(cat);
    return cat;
}

std::vector<std::vector<int>> default_si_indices(const Catalog& s) {
    std::vector<int> all_Ks;
    all_Ks.reserve(s.data->n_configs);
    for (int K = 0; K < s.data->n_configs; ++K) all_Ks.push_back(K);
    return { std::move(all_Ks) };
}

std::vector<double> uniform_weights(int n) {
    if (n <= 0) return {};
    return std::vector<double>(static_cast<size_t>(n), 1.0 / static_cast<double>(n));
}

int find_config_index(const Catalog& s, const std::string& name) {
    // Query and catalog name are both folded: catalog names are not uniformly uppercase (a
    // geminal wider than 2 orbitals carries lowercase sub-pair letters, OSSa1/OSSb1/...).
    auto to_upper = [](std::string t) {
        std::transform(t.begin(), t.end(), t.begin(),
                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
        return t;
    };
    const std::string upper = to_upper(name);
    const int n = s.data->n_configs;
    for (int K = 0; K < n; ++K) {
        const char* nm = s.si_config_name(K);
        if (nm && upper == to_upper(nm)) return K;
    }
    return -1;
}

std::string config_names_csv(const Catalog& s) {
    std::string out;
    for (int K = 0; K < s.data->n_configs; ++K) {
        if (K) out += ", ";
        const char* nm = s.si_config_name(K);
        out += nm ? nm : "";
    }
    return out;
}

int config_index_by_name(const Catalog& s, const std::string& name) {
    const int K = find_config_index(s, name);
    if (K < 0)
        throw PSIEXCEPTION("Unknown REKS config name '" + name +
                           "'. Valid names: " + config_names_csv(s) + ".");
    return K;
}

std::vector<std::string> default_sa_config_names(const Catalog& s) {
    if (s.data->n_sa_default_names > 0) {
        std::vector<std::string> names;
        names.reserve(s.data->n_sa_default_names);
        for (int i = 0; i < s.data->n_sa_default_names; ++i) names.emplace_back(s.sa_default_name(i));
        return names;
    }
    std::vector<std::string> names{"PPS1"};
    const int n_oss = s.data->n_active_orbitals / 2;
    for (int i = 1; i <= n_oss; ++i) names.push_back("OSS" + std::to_string(i));
    return names;
}

bool has_diabatic_rdm(const Catalog& cat) {
    return cat.data && cat.data->n_rdm_signed_elems > 0;
}

std::vector<std::pair<int,int>> collect_eri_pairs(const Cassette&  cassette) {
    std::set<std::pair<int,int>> pairs;
    const int n_specs = cassette.n_delta_specs();
    for (DeltaKey d : cassette.deltas_active) {
        if (d < 0 || d >= n_specs) continue;
        const DeltaSpec& s = cassette.delta_spec(d);
        pairs.emplace(s.eri_idx[0], s.eri_idx[1]);
    }
    return {pairs.begin(), pairs.end()};
}

std::vector<LagrangianPair> lagrangian_pairs_view(const Catalog& cat) {
    const LagrangianPair* lp = cat.lagrangian_pairs(cat.base);
    return std::vector<LagrangianPair>(lp, lp + cat.data->n_lagrangian_pairs);
}

namespace coupling {

// H_{KL} for one SI coupling pair: sum over e/fock/lagr/eri term classes,
//   each term c_t * prod(FONs_t) * X_t, X_t in {E_L, F_pq, lagrangian, (pq|rs)}.
double eval_pair_H(const PairCoupling& pair,
                   const uint8_t* base,
                   const FonFactor* fon_pool,
                   const int* fon_idx,
                   const FonSlot* slot_pool,
                   const int* slot_idx,
                   const ETermVal* e_val_pool,
                   const FockIdxPart* fock_idxpart,
                   const FockValPart* fock_valpart,
                   const int* fock_pack,
                   const EriIdxPart* eri_idxpart,
                   const EriValPart* eri_valpart,
                   const int* eri_pack,
                   const LagrTerm* lagr_row_pool,
                   const FONSnapshot& fons,
                   const std::vector<double>& E_L,
                   const std::vector<SharedMatrix>& F_arows_a_L,
                   const std::vector<SharedMatrix>& F_arows_b_L,
                   const std::vector<int>& active_mo_indices,
                   const reks::ActiveEriTiles& active_eri,
                   const std::vector<double>& lagrangians) {
    // Resolve the pair's per-channel int windows once (KIND-1 absolute byte offsets).
    const int* e_pack   = pair.n_e    ? reinterpret_cast<const int*>(base + pair.e_off)    : nullptr;
    const int* fock_idx = pair.n_fock ? reinterpret_cast<const int*>(base + pair.fock_off) : nullptr;
    const int* lagr_idx = pair.n_lagr ? reinterpret_cast<const int*>(base + pair.lagr_off) : nullptr;
    const int* eri_idx  = pair.n_eri  ? reinterpret_cast<const int*>(base + pair.eri_off)  : nullptr;
    double v = 0.0;
    for (int t = 0; t < pair.n_e; ++t) {
        const int L = e_pack[2 * t];
        const ETermVal& e = e_val_pool[e_pack[2 * t + 1]];
        v += e.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, e.fon_off, e.fon_n, fons, &f_interp)
               * E_L[L];
    }
    for (int t = 0; t < pair.n_fock; ++t) {
        const FockTerm f = gather_fock(fock_idxpart, fock_valpart, fock_pack,
                                       fock_idx[t]);
        // F_arows: row = f.p (active order), col = active_mo_indices[f.q].
        const double fval = (*F_arows_a_L[f.L])(f.p, active_mo_indices[f.q])
                          - (*F_arows_b_L[f.L])(f.p, active_mo_indices[f.q]);
        v += f.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, f.fon_off, f.fon_n, fons, &f_interp) * fval;
    }
    for (int t = 0; t < pair.n_lagr; ++t) {
        const LagrTerm& w = lagr_row_pool[lagr_idx[t]];
        v += w.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, w.fon_off, w.fon_n, fons, &f_interp)
               * lagrangians[w.w];
    }
    for (int t = 0; t < pair.n_eri; ++t) {
        const EriTerm g = gather_eri(eri_idxpart, eri_valpart, eri_pack,
                                     eri_idx[t]);
        v += g.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, g.fon_off, g.fon_n, fons, &f_interp)
               * active_eri.at(g.p, g.q, g.r, g.s);
    }
    return v;
}

// S_{KL} = sum over the s term class: each term c_t * prod(FONs_t).
double eval_pair_S(const PairCoupling& pair, const uint8_t* base, const FonFactor* fon_pool,
                   const int* fon_idx, const FonSlot* slot_pool, const int* slot_idx,
                   const STerm* s_row_pool, const FONSnapshot& fons) {
    const int* s_idx = pair.n_s ? reinterpret_cast<const int*>(base + pair.s_off) : nullptr;
    double v = 0.0;
    for (int t = 0; t < pair.n_s; ++t) {
        const STerm& s = s_row_pool[s_idx[t]];
        v += s.coeff * studio::fon_product(fon_pool, slot_pool, fon_idx, slot_idx, s.fon_off, s.fon_n, fons, &f_interp);
    }
    return v;
}

}  // namespace coupling

}  // namespace studio
}  // namespace reks
}  // namespace psi
