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
#include "reks_layout_hash.h"  // generated: constexpr uint64_t REKS_LAYOUT_FINGERPRINT

#include "reks_cassette.h"
#include "reks_report_level.h"
#include "reks_studio_eval.h"
#include "reks_si_types.h"
#include "reks_math.h"

#include "psi4/psi4-dec.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libpsi4util/process.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>

#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <atomic>
#include <map>
#include <mutex>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace psi {
namespace reks {
namespace studio {

namespace {

std::filesystem::path catalog_dir() {
    return std::filesystem::path(Process::environment.get_datadir()) / "reks_catalog";
}
// One blob per (N, M[, widths]); its spin manifolds live inside as sectors.
// Widths are single decimal digits (kMaxGemOrb <= 8), so the _u segment concatenates
// them without a delimiter.
std::string catalog_stem(int N, int M, const std::vector<int>& units) {
    std::string stem = "reks" + std::to_string(N) + std::to_string(M);
    bool has_wide = false;
    for (int w : units)
        if (w != 2) { has_wide = true; break; }
    if (has_wide) {
        stem += "_u";
        for (int w : units) stem += std::to_string(w);
    }
    return stem;
}
std::filesystem::path catalog_blob_path(int N, int M, const std::vector<int>& units = {}) {
    return catalog_dir() / (catalog_stem(N, M, units) + ".bin");
}

}  // namespace

// Existence check only; must not map or validate the blob, so a present file
// may still fail to load.
bool variant_supported(int N, int M, const std::vector<int>& units) {
    std::error_code ec;
    return std::filesystem::exists(catalog_blob_path(N, M, units), ec);
}

// List installed variants by scanning reks_catalog/ for reks{N}{M}[_u{widths}].bin.
// N == M, so the {N}{M} head splits in half.
std::string supported_variants_str() {
    std::error_code ec;
    std::vector<std::string> found;
    for (const auto& entry : std::filesystem::directory_iterator(catalog_dir(), ec)) {
        const std::string name = entry.path().filename().string();
        if (name.rfind("reks", 0) != 0) continue;
        const auto bin_pos = name.rfind(".bin");
        if (bin_pos == std::string::npos || bin_pos <= 4) continue;
        if (bin_pos + 4 != name.size()) continue;  // a sidecar beside the blob is not a blob
        std::string head = name.substr(4, bin_pos - 4);   // {N}{M} or {N}{M}_u{widths}
        std::string units;
        const auto u_pos = head.find("_u");
        if (u_pos != std::string::npos) {
            units = head.substr(u_pos + 2);
            head  = head.substr(0, u_pos);
        }
        if (head.size() < 2 || head.size() % 2 != 0) continue;
        if (head.find_first_not_of("0123456789") != std::string::npos) continue;
        if (!units.empty() && units.find_first_not_of("0123456789") != std::string::npos) continue;
        std::string label = "[" + head.substr(0, head.size() / 2) + "," +
                            head.substr(head.size() / 2) + "]";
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
constexpr uint32_t kBlobVersion   = 18u;
constexpr uint32_t kEndianTag     = 0x04030201u;
// Layout fingerprint of the wire ABI, build-generated from reks_layout.json into
// reks_layout_hash.h.
constexpr uint64_t kReksLayoutFingerprint = REKS_LAYOUT_FINGERPRINT;
// Pins the wire ABI: a reks_layout.json edit trips the build here, not a load-time mismatch.
static_assert(REKS_LAYOUT_FINGERPRINT == 0x16a8b21e331065e3ULL,
              "reks_layout.json drifted from the frozen wire ABI (REKS_LAYOUT_FINGERPRINT pin)");
// magic+version+endian+reserved (u32*4) + fingerprint (u64) + blob_size (u64). The
// reserved word puts both 8-byte values on their own alignment and leaves the header
// 8-aligned.
constexpr size_t   kPreambleSize   = 32;

// Preamble against the constants above; throws on the first mismatch.
void validate_preamble(const uint8_t* base, size_t size) {
    if (size < kPreambleSize)
        throw PSIEXCEPTION("REKS catalog blob: file too small (truncated preamble)");
    uint32_t magic, version, endian;
    uint64_t fingerprint, blob_size;
    std::memcpy(&magic,       base + 0,  4);
    std::memcpy(&version,     base + 4,  4);
    std::memcpy(&endian,      base + 8,  4);
    std::memcpy(&fingerprint, base + 16, 8);
    std::memcpy(&blob_size,   base + 24, 8);
    if (magic != kBlobMagic)       throw PSIEXCEPTION("REKS catalog blob: bad magic");
    if (endian != kEndianTag)      throw PSIEXCEPTION("REKS catalog blob: endian mismatch");
    if (version != kBlobVersion)   throw PSIEXCEPTION("REKS catalog blob: format version mismatch");
    if (fingerprint != kReksLayoutFingerprint)
        throw PSIEXCEPTION("REKS catalog blob: layout fingerprint mismatch");
    // After version/fingerprint: sizeof(CatalogData) is ABI-specific.
    if (size < kPreambleSize + sizeof(CatalogData))
        throw PSIEXCEPTION("REKS catalog blob: file too small (truncated header)");
    if (blob_size != size)         throw PSIEXCEPTION("REKS catalog blob: size mismatch");
}

// Byte stride of the three record pools, sized from the header's own dimensions:
// one occupation byte per active orbital per spin string, one window slot per FON
// generation, one geminal count and one geminal mode per FON generation. Mirrors
// reks_layout.json Microstate/ConfigDep/PairShape.
size_t microstate_stride(const CatalogData* h) { return 2u * h->n_active_orbitals; }
size_t config_dep_stride(const CatalogData* h) { return 16u + 16u * h->n_generations; }
size_t pair_shape_stride(const CatalogData* h) { return 60u + 8u * h->n_generations; }

// One LEB128 varint: seven value bits per byte, low group first, bit 7 set on every
// byte but the last; `off` advances past the element.
uint64_t varint_read_u(const uint8_t* data, uint64_t& off) {
    uint64_t acc = 0;
    int shift = 0;
    for (;;) {
        const uint8_t byte = data[off++];
        acc |= static_cast<uint64_t>(byte & 0x7Fu) << shift;
        if (byte < 0x80u) break;
        shift += 7;
    }
    return acc;
}

// One zigzag-coded varint, unzigzagged via v = (acc>>1) ^ -(acc&1).
long long varint_read(const uint8_t* data, uint64_t& off) {
    const uint64_t acc = varint_read_u(data, off);
    return static_cast<long long>((acc >> 1) ^ (~(acc & 1ull) + 1ull));
}

// One pair window of n ints at `off`, decoded over its kind's reference `buf` (ref_n
// ints): own codes each int against the one `lag` before it (v_i = d_i + v_{i-lag},
// v_{i<lag} = d_i), copy is the reference, shift is the reference plus one zigzag
// constant. An empty window takes no bytes and keeps the reference. Returns the
// window's data, null when empty.
template <class T>
const T* pair_window(const uint8_t* data, uint64_t& off, int n, int mode, int lag,
                     std::vector<T>& buf, int& ref_n) {
    if (n == 0) return nullptr;
    if (mode == coupling::kWindowOwn) {
        if (static_cast<int>(buf.size()) < n) buf.resize(static_cast<size_t>(n));
        T* v = buf.data();
        for (int i = 0; i < n; ++i) {
            const T d = static_cast<T>(varint_read(data, off));
            v[i] = i >= lag ? d + v[i - lag] : d;
        }
        ref_n = n;
        return v;
    }
    if (ref_n != n)
        throw PSIEXCEPTION("REKS catalog blob: a pair window of " + std::to_string(n) +
                           " ints refers to a reference of " + std::to_string(ref_n) +
                           " in its row");
    if (mode == coupling::kWindowShift) {
        const T c = static_cast<T>(varint_read(data, off));
        T* v = buf.data();
        for (int i = 0; i < n; ++i) v[i] += c;
    }
    return buf.data();
}


// Read-only catalog blob, mmap'd from a file or held as heap bytes; every
// accessor resolves offsets off the base pointer.
class MappedBlob {
    const uint8_t*       p_ = nullptr;
    size_t               n_ = 0;
    std::vector<uint8_t> own_;  ///< heap bytes of an in-memory blob; empty for a mapping

  public:
    MappedBlob() = default;
    MappedBlob(const MappedBlob&) = delete;
    MappedBlob& operator=(const MappedBlob&) = delete;
    MappedBlob(MappedBlob&& o) noexcept : p_(o.p_), n_(o.n_), own_(std::move(o.own_)) {
        o.p_ = nullptr; o.n_ = 0;
    }
    MappedBlob& operator=(MappedBlob&& o) noexcept {
        if (this != &o) {
            reset();
            p_ = o.p_; n_ = o.n_; own_ = std::move(o.own_);
            o.p_ = nullptr; o.n_ = 0;
        }
        return *this;
    }
    ~MappedBlob() { reset(); }

    void reset() {
        // own_ empty means p_ is an external mapping; an owned buffer needs no unmap.
        if (p_ != nullptr && own_.empty()) ::munmap(const_cast<uint8_t*>(p_), n_);
        own_.clear();
        p_ = nullptr;
        n_ = 0;
    }

    void hold(std::vector<uint8_t> bytes) {
        reset();
        own_ = std::move(bytes);
        p_ = own_.data();
        n_ = own_.size();
    }

    void map(const std::string& path) {
        reset();
        const int fd = ::open(path.c_str(), O_RDONLY);
        if (fd < 0)
            throw PSIEXCEPTION("REKS catalog blob not found: " + path +
                               " (expected an installed reks_catalog/*.bin in the Psi4 data dir)");
        struct stat st {};
        if (::fstat(fd, &st) != 0 || st.st_size <= 0) {
            ::close(fd);
            throw PSIEXCEPTION("REKS catalog blob: cannot size " + path);
        }
        void* addr = ::mmap(nullptr, static_cast<size_t>(st.st_size), PROT_READ, MAP_PRIVATE, fd, 0);
        ::close(fd);  // the mapping keeps its own reference
        if (addr == MAP_FAILED)
            throw PSIEXCEPTION("REKS catalog blob: mmap failed: " + path);
        p_ = static_cast<const uint8_t*>(addr);
        n_ = static_cast<size_t>(st.st_size);
    }

    const uint8_t* data() const { return p_; }
    size_t         size() const { return n_; }
};

struct CatalogRegistryEntry {
    MappedBlob           buf;
    CatalogData          hdr;
    // Widened copies of the three pools the blob stores at its own (variable) stride.
    std::vector<Microstate>             microstates;
    std::vector<ConfigDep>              config_dep;
    std::vector<coupling::PairShape>    pair_shape;
};

// One spin string of a microstate record into its fixed-width occupation array; the
// tail up to kMaxActiveOrb stays zero.
void copy_occupations(std::array<int8_t, kMaxActiveOrb>& dst, const uint8_t* src, int n) {
    for (int k = 0; k < n; ++k) dst[k] = static_cast<int8_t>(src[k]);
}

// Widen the three variable-stride pools into the fixed-layout records the runtime
// indexes. The blob carries n_active_orbitals occupations per spin string and one
// window slot per FON generation it declares; the tail up to kMaxActiveOrb / kMaxGen
// stays zero, which reads as an empty window everywhere it is looped over.
void decode_records(CatalogRegistryEntry& e) {
    const uint8_t*     base = e.buf.data();
    const CatalogData* h    = &e.hdr;
    const int n_orb = static_cast<int>(h->n_active_orbitals);
    const int n_gen = static_cast<int>(h->n_generations);
    const size_t ms_stride = microstate_stride(h);
    const size_t dd_stride = config_dep_stride(h);

    e.microstates.assign(h->n_microstates, Microstate{});
    for (long long i = 0; i < h->n_microstates; ++i) {
        const uint8_t* r = base + h->off_microstates + i * ms_stride;
        Microstate& m = e.microstates[i];
        copy_occupations(m.alpha, r, n_orb);
        copy_occupations(m.beta, r + n_orb, n_orb);
    }

    e.config_dep.assign(h->n_configs, ConfigDep{});
    for (long long K = 0; K < h->n_configs; ++K) {
        const uint8_t* r = base + h->off_config_dep + K * dd_stride;
        ConfigDep& d = e.config_dep[K];
        std::memcpy(&d.microstate_off, r, 2 * sizeof(uint64_t));
        for (int g = 0; g < n_gen; ++g)
            std::memcpy(&d.geminal[g], r + 16 + 16 * g, 2 * sizeof(uint64_t));
    }

    // Shape palette, one count per pair window in pair-window order -- damped, the
    // microstate count, one geminal count per generation, the tile count, the five
    // value-channel counts -- then one mode per window in the same order.
    const size_t shape_stride = pair_shape_stride(h);
    const uint8_t* shapes = h->n_pair_shape > 0 ? base + h->off_pair_shape : nullptr;
    e.pair_shape.assign(static_cast<size_t>(h->n_pair_shape), coupling::PairShape{});
    const int n_win = 7 + n_gen;   // windows past damped: microstate, n_gen geminals, tile, five values
    for (long long s = 0; s < h->n_pair_shape; ++s) {
        int row[15 + 2 * kMaxGen];
        std::memcpy(row, shapes + s * shape_stride, shape_stride);
        const int* mode = row + 1 + n_win;
        for (int k = 0; k < n_win; ++k)
            if (mode[k] != coupling::kWindowOwn && mode[k] != coupling::kWindowCopy &&
                mode[k] != coupling::kWindowShift)
                throw PSIEXCEPTION("REKS catalog blob: pair shape " + std::to_string(s) +
                                   " carries window mode " + std::to_string(mode[k]));
        // Widen the blob's n_gen geminal counts and modes to kMaxGen; the tail reads as
        // empty, own windows.
        coupling::PairShape& ps = e.pair_shape[s];
        ps.damped = row[0];
        ps.deps.microstate_n = static_cast<uint32_t>(row[1]);
        ps.dep_mode[0]       = static_cast<int8_t>(mode[0]);
        for (int g = 0; g < n_gen; ++g) {
            ps.deps.geminal_n[g]  = static_cast<uint32_t>(row[2 + g]);
            ps.dep_mode[1 + g]    = static_cast<int8_t>(mode[1 + g]);
        }
        ps.deps.tile_n            = static_cast<uint32_t>(row[2 + n_gen]);
        ps.dep_mode[1 + kMaxGen]  = static_cast<int8_t>(mode[1 + n_gen]);
        ps.n_msenergy_ref = row[3 + n_gen];
        ps.n_threeorb_ref = row[4 + n_gen];
        ps.n_oneorb_ref   = row[5 + n_gen];
        ps.n_fourorb_ref  = row[6 + n_gen];
        ps.n_overlap_ref  = row[7 + n_gen];
        for (int c = 0; c < coupling::kValueKinds; ++c)
            ps.value_mode[c] = static_cast<int8_t>(mode[2 + n_gen + c]);
    }
}

// Offset widths of every non-empty FOR pool must be ones ForPool reads.
void validate_for_widths(const CatalogData* h) {
    struct Pool { const char* name; uint64_t off; int k; int64_t w[kForMaxFields]; };
    const Pool pools[] = {
        {"pair_key_j", h->off_pair_key_j, 1, {h->w_pair_key_j}},
        {"pair_shape_ref", h->off_pair_shape_ref, 1, {h->w_pair_shape_ref}},
        {"pair_stream_off", h->off_pair_stream_off, 1, {h->w_pair_stream_off}},
        {"factor_ref", h->off_factor_ref, 1, {h->w_factor_ref}},
        {"factor_window", h->off_factor_window, 1, {h->w_factor_window}},
        {"threeorb_value", h->off_threeorb_value, 2,
         {h->w_threeorb_value_window, h->w_threeorb_value_coeff}},
        {"fourorb_value", h->off_fourorb_value, 2,
         {h->w_fourorb_value_window, h->w_fourorb_value_coeff}},
        {"oneorb_row", h->off_oneorb_row, 3,
         {h->w_oneorb_row_window, h->w_oneorb_row_coeff, h->w_oneorb_row_pair}},
        {"msenergy_value", h->off_msenergy_value, 2,
         {h->w_msenergy_value_window, h->w_msenergy_value_coeff}},
        {"overlap_value", h->off_overlap_value, 2,
         {h->w_overlap_value_window, h->w_overlap_value_coeff}},
        {"gamma_block", h->off_gamma_block, 3,
         {h->w_gamma_block_cell_off, h->w_gamma_block_key_j, h->w_gamma_block_cell_n}},
        {"diag_factor_ref", h->off_diag_factor_ref, 1, {h->w_diag_factor_ref}},
        {"cell_window", h->off_cell_window, 1, {h->w_cell_window}},
        {"cell_ref", h->off_cell_ref, 2, {h->w_cell_ref_window, h->w_cell_ref_cell_index}},
        {"term_window", h->off_term_window, 1, {h->w_term_window}},
        {"term_ref", h->off_term_ref, 2, {h->w_term_ref_window, h->w_term_ref_coeff}},
    };
    for (const Pool& p : pools) {
        if (p.off == 0) continue;
        for (int j = 0; j < p.k; ++j)
            if (const int64_t w = p.w[j]; w != 1 && w != 2 && w != 4 && w != 8)
                throw PSIEXCEPTION(std::string("REKS catalog blob: FOR pool ") + p.name +
                                   " has a field of offset width " + std::to_string(w));
    }
}

// Unbound Catalog over a registry entry; empty decoded pools null out, the same
// sentinel the blob-resolved pools use.
Catalog bind_catalog(const CatalogRegistryEntry& e) {
    Catalog cat;
    cat.base         = e.buf.data();
    cat.data         = &e.hdr;
    cat.microstates_ = e.microstates.empty() ? nullptr : e.microstates.data();
    cat.config_dep_  = e.config_dep.empty()  ? nullptr : e.config_dep.data();
    cat.pair_shape_  = e.pair_shape.empty()  ? nullptr : e.pair_shape.data();
    return cat;
}


// One byte chunk of a pack region, pulled forward onto the first element starting
// inside it. `count` elements begin in [begin, next chunk's begin) and `first` is where
// they land on the region's element axis. The region's bytes alone fix all three.
struct PackChunk {
    uint64_t  begin = 0;
    long long count = 0;
    long long first = 0;
};

// What one band adds to a chunk: `sum[c]` folds the deltas of the chunk's elements in
// column c, `org[c]` is the column's running value where the chunk opens.
struct PackBandState {
    long long sum[2]  = {0, 0};
    long long org[2]  = {0, 0};
    bool      decoded = false;
};

// A varint closes on a byte with bit 7 clear, so element boundaries are recoverable
// from any byte offset: an element starts at off0 and after every such byte. That makes
// the census possible, and with it the column-1 origin without decoding column 0.
//
// Chunk table of one pack region, built on first use and kept for the process. The
// region's bytes fix the table, so every band decoded from that region reuses it: the
// sweep reads the whole region, which the bands do not.
const std::vector<PackChunk>& pack_census(const uint8_t* base, uint64_t off0,
                                          long long nbytes) {
    // Nodes are pointer-stable and never erased, so a table stays valid once returned.
    static std::mutex mtx;
    static std::map<std::pair<const uint8_t*, uint64_t>, std::vector<PackChunk>> tables;

    std::lock_guard<std::mutex> lock(mtx);
    const auto key = std::make_pair(base, off0);
    const auto known = tables.find(key);
    if (known != tables.end()) return known->second;

    const uint64_t end = off0 + static_cast<uint64_t>(nbytes);
    if (nbytes <= 0) return tables.emplace(key, std::vector<PackChunk>{}).first->second;

    // Chunks sized for load balance across the pool, not for cache: the sweep below reads
    // every byte, the decode after it touches only the chunks the bands reach.
    constexpr long long kChunkBytes = 1 << 18;
    const int n_chunks = static_cast<int>(
        std::min<long long>(std::max<long long>(1, nbytes / kChunkBytes), 8192));
    std::vector<PackChunk> ch(n_chunks);
    ch[0].begin = off0;
    for (int k = 1; k < n_chunks; ++k) {
        const uint64_t at = off0 + static_cast<uint64_t>((nbytes * k) / n_chunks);
        uint64_t j = at - 1;
        while (j < end && base[j] >= 0x80u) ++j;
        ch[k].begin = std::max(ch[k - 1].begin, (j < end) ? j + 1 : end);
    }

    // Terminator bytes count the elements a chunk holds.
#pragma omp parallel for schedule(static)
    for (int k = 0; k < n_chunks; ++k) {
        const uint64_t hi = (k + 1 < n_chunks) ? ch[k + 1].begin : end;
        long long cnt = 0;
        for (uint64_t j = ch[k].begin; j < hi; ++j)
            if (base[j] < 0x80u) ++cnt;
        ch[k].count = cnt;
    }
    long long total = 0;
    for (int k = 0; k < n_chunks; ++k) {
        ch[k].first = total;
        total += ch[k].count;
    }
    return tables.emplace(key, std::move(ch)).first->second;
}

// Rows [lo, lo + n) of one selector column, decoded into `out` as interleaved
// (index id, value id) pairs. The region holds the full index column then the full
// value column, each a delta chain from row 0. Rows [lo, lo+n) are the sector's own, so
// the chain reaching them is self-contained: rows past lo+n carry nothing the sector
// reads.
void decode_pack_rows(const uint8_t* base, long long rows, uint64_t off0, long long nbytes,
                      long long lo, long long n, std::vector<int>& out) {
    out.clear();
    if (rows <= 0) return;

    const std::vector<PackChunk>& ch = pack_census(base, off0, nbytes);
    if (n == 0) return;
    out.assign(2 * static_cast<size_t>(n), 0);

    const int n_chunks = static_cast<int>(ch.size());
    std::vector<PackBandState> st(n_chunks);
    const long long col_lo[2]  = {0, rows};
    const long long want_hi[2] = {lo + n, rows + lo + n};

    // Only the chunks the two bands reach are decoded; values come out relative to the
    // chunk, which the fold below lifts onto the column.
#pragma omp parallel for schedule(dynamic, 1)
    for (int k = 0; k < n_chunks; ++k) {
        const long long g0 = ch[k].first;
        const long long g1 = g0 + ch[k].count;
        if (g1 == g0) continue;
        if (!(g0 < want_hi[0] || (g1 > col_lo[1] && g0 < want_hi[1]))) continue;
        st[k].decoded = true;
        uint64_t off = ch[k].begin;
        long long run[2] = {0, 0};
        for (long long g = g0; g < g1; ++g) {
            const int c = (g < rows) ? 0 : 1;
            const long long t = g - col_lo[c];
            run[c] += varint_read(base, off);
            if (t < lo || t >= lo + n) continue;
            out[2 * (t - lo) + c] = static_cast<int>(run[c]);
        }
        st[k].sum[0] = run[0];
        st[k].sum[1] = run[1];
    }

    // Chunks past a band are never decoded and fold in as zero, and no decoded chunk
    // follows them in that column, so each column's running value stays exact.
    long long acc[2] = {0, 0};
    for (int k = 0; k < n_chunks; ++k) {
        st[k].org[0] = acc[0];
        st[k].org[1] = acc[1];
        acc[0] += st[k].sum[0];
        acc[1] += st[k].sum[1];
    }

    // The chunk-relative value each row carries is lifted onto its column.
#pragma omp parallel for schedule(dynamic, 1)
    for (int k = 0; k < n_chunks; ++k) {
        if (!st[k].decoded) continue;
        const long long g0 = ch[k].first;
        const long long g1 = g0 + ch[k].count;
        for (int c = 0; c < 2; ++c) {
            // t is this chunk's rows in column c, clipped to the decoded band [lo, lo+n).
            const long long t_lo = std::max(std::max(g0 - col_lo[c], 0LL), lo);
            const long long t_hi = std::min(std::min(g1 - col_lo[c], rows), lo + n);
            for (long long t = t_lo; t < t_hi; ++t)
                out[2 * (t - lo) + c] = static_cast<int>(out[2 * (t - lo) + c] + st[k].org[c]);
        }
    }
}

}  // namespace

SelectorPacks decode_selector_packs(const Catalog& cat) {
    const uint8_t*     base = cat.base;
    const CatalogData* h    = cat.data;
    const SectorEntry* se = reinterpret_cast<const SectorEntry*>(base + h->off_sectors);
    const int b = cat.active_sector;
    const bool last = b + 1 >= h->n_sectors;

    // Sectors ascend, so the bound sector's rows run from its origin to the next
    // sector's origin, or to the column's end for the last sector.
    const long long threeorb_lo = static_cast<long long>(se[b].base_threeorb_selector);
    const long long threeorb_hi = last ? h->n_threeorb_selector
                                       : static_cast<long long>(se[b + 1].base_threeorb_selector);
    const long long fourorb_lo  = static_cast<long long>(se[b].base_fourorb_selector);
    const long long fourorb_hi  = last ? h->n_fourorb_selector
                                       : static_cast<long long>(se[b + 1].base_fourorb_selector);

    // The two selectors are independent byte regions, decoded one after the other so
    // each decode_pack_rows call spreads across the whole thread pool.
    SelectorPacks p;
    decode_pack_rows(base, h->n_threeorb_selector, h->off_threeorb_selector,
                     h->threeorb_selector_bytes, threeorb_lo, threeorb_hi - threeorb_lo,
                     p.threeorb);
    decode_pack_rows(base, h->n_fourorb_selector, h->off_fourorb_selector,
                     h->fourorb_selector_bytes, fourorb_lo, fourorb_hi - fourorb_lo,
                     p.fourorb);
    return p;
}

PairRowCursor::PairRowCursor(const Catalog& cat, unsigned what)
    : base_(cat.base),
      row_ptr_(cat.pair_row_ptr()),
      key_j_col_(cat.pair_key_j()),
      shape_ref_(cat.pair_shape_ref()),
      stream_off_(cat.pair_stream_off()),
      shapes_(cat.pair_shapes()),
      what_(what) {}

void PairRowCursor::seek_row(int K_i) {
    // A blob without pairs has no row pointer: every row is empty.
    p_   = row_ptr_ != nullptr ? row_ptr_[K_i] : 0;
    end_ = row_ptr_ != nullptr ? row_ptr_[K_i + 1] : 0;
    --p_;
    dep_ref_n_.fill(0);
    val_ref_n_.fill(0);
}

bool PairRowCursor::next() {
    if (++p_ >= end_) return false;
    key_j_ = static_cast<int>(key_j_col_[p_]);
    sh_    = shapes_ + shape_ref_[p_];
    if ((what_ & (kDeps | kValues)) == 0) return true;

    using namespace coupling;
    const PairShape& sh = *sh_;
    uint64_t off = static_cast<uint64_t>(stream_off_[p_]);
    // The block opens with the byte length of its dependency windows; the value windows
    // follow them. Window order and codecs are reks_layout.json pair_windows': the
    // dependency windows and four value windows delta-coded (lag 1), msenergy_ref
    // lag-2 delta over its interleaved (L, value id) ints.
    const uint64_t dep_bytes = varint_read_u(base_, off);
    const uint64_t dep_end   = off + dep_bytes;
    if (what_ & kDeps) {
        auto dep = [&](int kind, uint32_t n) {
            const int* d = pair_window(base_, off, static_cast<int>(n), sh.dep_mode[kind], 1,
                                       dep_buf_[kind], dep_ref_n_[kind]);
            return IntSpan{d, static_cast<int>(n)};
        };
        deps_.microstate_dep = dep(0, sh.deps.microstate_n);
        for (int g = 0; g < kMaxGen; ++g) deps_.geminal_dep[g] = dep(1 + g, sh.deps.geminal_n[g]);
        deps_.tile_dep = dep(1 + kMaxGen, sh.deps.tile_n);
        if (off != dep_end)
            throw PSIEXCEPTION("REKS catalog blob: pair " + std::to_string(p_) +
                               " dependency windows end off their length prefix");
    }
    if (what_ & kValues) {
        off = dep_end;
        auto val = [&](int kind, int n, int lag) {
            const int64_t* d = pair_window(base_, off, n, sh.value_mode[kind], lag,
                                           val_buf_[kind], val_ref_n_[kind]);
            return I64Span{d, n};
        };
        values_.msenergy_ref = val(0, 2 * sh.n_msenergy_ref, 2);
        values_.threeorb_ref = val(1, sh.n_threeorb_ref, 1);
        values_.oneorb_ref   = val(2, sh.n_oneorb_ref, 1);
        values_.fourorb_ref  = val(3, sh.n_fourorb_ref, 1);
        values_.overlap_ref  = val(4, sh.n_overlap_ref, 1);
    }
    return true;
}

bool PairRowCursor::find(int K_j) {
    // K_j ascends inside a row.
    while (next()) {
        if (key_j_ == K_j) return true;
        if (key_j_ > K_j) return false;
    }
    return false;
}

char generation_letter(int gen) {
    static const char letters[kMaxGen] = {'n', 'm', 'u', 'v', 'w', 'x', 'y', 'z'};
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

std::string fon_channel_name(int gen, int run_sector, int scheme) {
    std::string s(1, generation_letter(gen));
    if (scheme >= 0) s += std::to_string(scheme);
    // run_sector 0 adds no suffix: single-sector display stays byte-stable.
    if (run_sector > 0) s += "t" + std::to_string(run_sector);
    return s;
}

// Blob sector index whose spin2 == spin, or throw with the available manifolds.
static int resolve_sector(const Catalog& cat, const std::filesystem::path& path, int spin) {
    const SectorEntry* se = cat.sectors(cat.base);
    std::string avail;
    for (int b = 0; b < cat.data->n_sectors; ++b) {
        if (se[b].spin2 == spin) return b;
        if (b) avail += ", ";
        avail += std::to_string(se[b].spin2);
    }
    throw PSIEXCEPTION("REKS catalog blob " + path.string() + " has no 2S=" +
                       std::to_string(spin) + " spin manifold (available 2S: " + avail + ").");
}

// Loads (or returns the cached) merged blob of the (N, M[, units]) variant as an unbound
// Catalog (active_sector == -1); a sector must be bound before use. Only the first request
// per blob path touches the filesystem; later requests return the cached entry.
static Catalog load_catalog_blob(int N, int M, const std::vector<int>& units) {
    // std::map nodes are pointer-stable; buf.data()/&hdr stay valid for process
    // lifetime. Buffer is immutable after init; reads are lock-free. One merged blob
    // per (N, M[, units]) carries every spin sector, so the path is the whole key.
    static std::mutex mtx;
    static std::map<std::string, CatalogRegistryEntry> registry;

    std::lock_guard<std::mutex> lock(mtx);
    const std::filesystem::path path = catalog_blob_path(N, M, units);
    const std::string key = path.string();
    auto it = registry.find(key);
    if (it == registry.end()) {
        CatalogRegistryEntry entry;
        entry.buf.map(path.string());

        validate_preamble(entry.buf.data(), entry.buf.size());
        std::memcpy(&entry.hdr, entry.buf.data() + kPreambleSize, sizeof(CatalogData));
        // The filename is the only binding of bytes to (N,M); cross-check the
        // active-space identity against the header.
        if (entry.hdr.n_electrons != N)
            throw PSIEXCEPTION("REKS catalog blob: electron-count mismatch for " + path.string() +
                               " (header n_electrons=" + std::to_string(entry.hdr.n_electrons) +
                               ", requested N=" + std::to_string(N) + ")");
        if (entry.hdr.n_active_orbitals != M)
            throw PSIEXCEPTION("REKS catalog blob: active-space mismatch for " + path.string() +
                               " (header n_active_orbitals=" + std::to_string(entry.hdr.n_active_orbitals) +
                               ", requested M=" + std::to_string(M) + ")");
        // decode_records widens into fixed [kMaxGen] / [kMaxActiveOrb] arrays.
        if (entry.hdr.n_generations > kMaxGen)
            throw PSIEXCEPTION("REKS catalog blob: n_generations exceeds kMaxGen");
        if (entry.hdr.n_active_orbitals > kMaxActiveOrb)
            throw PSIEXCEPTION("REKS catalog blob: n_active_orbitals exceeds kMaxActiveOrb");
        validate_for_widths(&entry.hdr);
        decode_records(entry);

        // A throw above must not cache a bad catalog.
        it = registry.emplace(key, std::move(entry)).first;
    }

    return bind_catalog(it->second);
}

Catalog make_catalog(int N, int M, int spin, const std::vector<int>& units) {
    Catalog cat = load_catalog_blob(N, M, units);
    cat.active_sector = resolve_sector(cat, catalog_blob_path(N, M, units), spin);
    return cat;
}

Catalog make_empty_catalog(int N, int M) {
    if (M > kMaxActiveOrb)
        throw PSIEXCEPTION("REKS empty catalog: M=" + std::to_string(M) + " exceeds kMaxActiveOrb=" +
                           std::to_string(kMaxActiveOrb));
    static std::mutex mtx;
    static std::map<std::pair<int, int>, CatalogRegistryEntry> registry;

    std::lock_guard<std::mutex> lock(mtx);
    auto it = registry.find({N, M});
    if (it == registry.end()) {
        // Blob = [8 zero bytes | one SectorEntry]; offset 0 reads as an empty pool.
        constexpr uint64_t kSectorOff = 8;
        std::vector<uint8_t> bytes(kSectorOff + sizeof(SectorEntry), 0);
        SectorEntry se{};
        se.spin2 = 0;
        std::memcpy(bytes.data() + kSectorOff, &se, sizeof(SectorEntry));

        CatalogRegistryEntry entry;
        entry.buf.hold(std::move(bytes));
        std::memset(&entry.hdr, 0, sizeof(CatalogData));
        entry.hdr.n_active_orbitals = M;
        entry.hdr.n_electrons = N;
        entry.hdr.n_sectors = 1;
        entry.hdr.off_sectors = kSectorOff;
        it = registry.emplace(std::make_pair(N, M), std::move(entry)).first;
    }
    Catalog cat = bind_catalog(it->second);
    cat.active_sector = 0;
    return cat;
}

Catalog make_catalog(int N, int M) {
    Catalog cat = load_catalog_blob(N, M, {});
    cat.active_sector = 0;
    return cat;
}

std::vector<std::vector<int>> default_si_indices(const Catalog& s) {
    const int start = s.sector_config_start();
    const int count = s.sector_config_count();
    std::vector<int> Ks;
    Ks.reserve(count);
    for (int i = 0; i < count; ++i) Ks.push_back(start + i);
    return { std::move(Ks) };
}

std::vector<double> uniform_weights(int n) {
    if (n <= 0) return {};
    return std::vector<double>(static_cast<size_t>(n), 1.0 / static_cast<double>(n));
}

// Global config range to search for names: the bound sector's block, or the whole
// catalog when unbound (active_sector < 0). Returns [begin, end).
static std::pair<int, int> name_scan_range(const Catalog& s) {
    if (s.active_sector < 0) return {0, s.data->n_configs};
    const int start = s.sector_config_start();
    return {start, start + s.sector_config_count()};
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
    const auto [begin, end] = name_scan_range(s);
    for (int K = begin; K < end; ++K) {
        const char* nm = s.config_label(K);
        if (nm && upper == to_upper(nm)) return K;
    }
    return -1;
}

std::string config_names_csv(const Catalog& s) {
    const auto [begin, end] = name_scan_range(s);
    std::string out;
    for (int K = begin; K < end; ++K) {
        if (K > begin) out += ", ";
        const char* nm = s.config_label(K);
        out += nm ? nm : "";
    }
    return out;
}

std::string config_types_csv(const Catalog& s) {
    const auto [begin, end] = name_scan_range(s);
    const ConfigMeta* meta = s.config_meta(s.base);
    std::vector<int> seen;
    for (int K = begin; K < end; ++K) {
        const int t = meta[K].type_id;
        if (std::find(seen.begin(), seen.end(), t) == seen.end()) seen.push_back(t);
    }
    std::string out;
    for (size_t i = 0; i < seen.size(); ++i) {
        if (i) out += ", ";
        out += s.config_type_name(seen[i]);
    }
    return out;
}

// A spin-projected config belongs to no pairing scheme; the catalog marks it with
// scheme -1, and that is what the user token "sps" selects.
static bool is_spin_projected(const ConfigMeta& m) { return m.scheme == -1; }

// Pairing schemes of the catalog, numbered 0 .. n-1 over the geminal slots.
static int catalog_n_schemes(const Catalog& s) {
    const GeminalTemplate* gems = s.geminal_templates(s.base);
    if (gems == nullptr) return 0;
    int hi = -1;
    for (int64_t g = 0; g < s.data->n_geminals; ++g) hi = std::max(hi, gems[g].scheme);
    return hi + 1;
}

// Name of the scanned block: "the catalog" when unbound, else the active
// sector's 2S manifold.
static std::string scan_range_label(const Catalog& s) {
    if (s.active_sector < 0) return "the catalog";
    return "the 2S=" + std::to_string(s.sector_entry(s.active_sector).spin2) + " manifold";
}

// Which configs of the listed schemes a scheme token keeps. The spin-projected
// family belongs to no single scheme and is the manifold's base: both modes take
// it whole and neither repeats it, which also keeps a one-scheme selection the
// same size whichever scheme it names.
enum class SchemeMode {
    Whole,  ///< single-scheme: the configs of the schemes, plus the base
    Mixed   ///< mixed-scheme: their single excitations, plus every open-shell singlet of the manifold
};

// The scheme tokens, spelled with '-' between the words.
struct SchemeToken {
    const char* base;
    SchemeMode  mode;
};
static constexpr SchemeToken kSchemeTokens[] = {{"MIXED-SCHEME", SchemeMode::Mixed},
                                                {"SINGLE-SCHEME", SchemeMode::Whole}};

// Scheme-token selection over the scanned block, taking the union over the
// listed schemes, read off each config's ConfigMeta:
//   single-scheme:N = the configs of scheme N, plus the spin-projected base
//   mixed-scheme:N  = the single-excitation configs of scheme N (one Psi_1 or
//                     Psi_2 unit at most), every open-shell-singlet config
//                     (Psi_1 units only) and the base
static std::vector<int> expand_scheme_token(const Catalog& s, SchemeMode mode,
                                            const std::vector<int>& schemes,
                                            const std::string& token) {
    const int n_schemes = catalog_n_schemes(s);
    for (int scheme : schemes)
        if (scheme < 0 || scheme >= n_schemes)
            throw PSIEXCEPTION("REKS config token '" + token + "': scheme " +
                               std::to_string(scheme) + " is outside [0, " +
                               std::to_string(n_schemes) + ") of this catalog.");
    const auto [begin, end] = name_scan_range(s);
    const ConfigMeta* meta = s.config_meta(s.base);
    std::vector<int> out;
    for (int K = begin; K < end; ++K) {
        const ConfigMeta& m = meta[K];
        const bool sps = is_spin_projected(m);
        const bool in_scheme = std::find(schemes.begin(), schemes.end(), m.scheme) != schemes.end();
        const bool single_ex = m.n_psi1 + m.n_psi2 <= 1;
        const bool open_sing = m.n_psi1 >= 1 && m.n_psi2 == 0;
        const bool keep = (mode == SchemeMode::Mixed)
                              ? ((in_scheme && single_ex) || open_sing || sps)
                              : (in_scheme || sps);
        if (keep) out.push_back(K);
    }
    if (out.empty())
        throw PSIEXCEPTION("REKS config token '" + token + "' selects no configuration of " +
                           scan_range_label(s) +
                           ". An empty list declares a manifold without configs.");
    return out;
}

// Case-insensitive match of a whole name against a pattern whose '*' stands for
// any run of characters and '?' for one.
static bool glob_match(const char* pat, const char* str) {
    const char* star = nullptr;
    const char* mark = nullptr;
    auto upper = [](char c) { return static_cast<char>(std::toupper(static_cast<unsigned char>(c))); };
    while (*str != '\0') {
        if (*pat == '?' || (*pat != '\0' && upper(*pat) == upper(*str))) {
            ++pat;
            ++str;
        } else if (*pat == '*') {
            star = pat++;
            mark = str;
        } else if (star != nullptr) {
            pat = star + 1;
            str = ++mark;
        } else {
            return false;
        }
    }
    while (*pat == '*') ++pat;
    return *pat == '\0';
}

std::vector<int> expand_config_token(const Catalog& s, const std::string& token) {
    std::string up = token;
    std::transform(up.begin(), up.end(), up.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });

    // The spin-projected base, and name patterns.
    const bool is_pattern =
        up.find('*') != std::string::npos || up.find('?') != std::string::npos;
    if (up == "SPS" || is_pattern) {
        const auto [pbegin, pend] = name_scan_range(s);
        const ConfigMeta* meta = s.config_meta(s.base);
        std::vector<int> hits;
        for (int K = pbegin; K < pend; ++K) {
            const char* nm = s.config_label(K);
            if (nm == nullptr) continue;
            if (is_pattern) {
                if (glob_match(up.c_str(), nm)) hits.push_back(K);
                continue;
            }
            if (is_spin_projected(meta[K])) hits.push_back(K);
        }
        if (hits.empty())
            throw PSIEXCEPTION("REKS config token '" + token + "' matches no configuration of " +
                               scan_range_label(s) + ".");
        return hits;
    }

    // A scheme token is its base followed by the scheme indices, each behind
    // ':', '-', '_' or ',' -- all four equivalent. Config type names carry '_',
    // so the separators are folded on a copy. No index means scheme 0.
    std::string norm = up;
    for (char& c : norm)
        if (c == '_' || c == ':' || c == ',') c = '-';
    for (const SchemeToken& st : kSchemeTokens) {
        const std::string base(st.base);
        if (norm.rfind(base, 0) != 0) continue;
        std::vector<int> schemes;
        for (size_t pos = base.size(); pos < norm.size();) {
            const size_t stop   = norm.find('-', pos + 1);
            const size_t argend = (stop == std::string::npos) ? norm.size() : stop;
            const std::string arg = norm.substr(pos + 1, argend - pos - 1);
            if (norm[pos] != '-' || arg.empty() || arg.size() > 9 ||
                arg.find_first_not_of("0123456789") != std::string::npos)
                throw PSIEXCEPTION("REKS config token '" + token + "': '" + base +
                                   "' takes scheme indices (non-negative integers) behind "
                                   "':', '-', '_' or ',', and nothing else.");
            const int scheme = std::stoi(arg);
            if (std::find(schemes.begin(), schemes.end(), scheme) != schemes.end())
                throw PSIEXCEPTION("REKS config token '" + token + "': scheme " +
                                   std::to_string(scheme) + " is listed twice.");
            schemes.push_back(scheme);
            pos = argend;
        }
        if (schemes.empty()) schemes.push_back(0);
        return expand_scheme_token(s, st.mode, schemes, token);
    }
    const auto [begin, end] = name_scan_range(s);
    std::vector<int> out;
    if (up == "FULL") {
        out.reserve(end - begin);
        for (int K = begin; K < end; ++K) out.push_back(K);
        return out;
    }
    // A config type name, matched as spelled by the catalog.
    const ConfigMeta* meta = s.config_meta(s.base);
    for (int K = begin; K < end; ++K)
        if (up == s.config_type_name(meta[K].type_id)) out.push_back(K);
    return out;
}


bool has_diabatic_rdm(const Catalog& cat) {
    return cat.data && cat.data->n_gamma_block > 0;
}

std::vector<std::pair<int,int>> collect_eri_pairs(const Cassette&  cassette) {
    std::set<std::pair<int,int>> pairs;
    for (int t : cassette.tiles_active) {
        const Tile& tile = cassette.tile(t);
        pairs.emplace(std::min(tile.r, tile.s), std::max(tile.r, tile.s));
    }
    return {pairs.begin(), pairs.end()};
}

std::vector<LagrangianPair> lagrangian_pairs_view(const Catalog& cat) {
    const LagrangianPair* lp = cat.lagrangian_pairs(cat.base);
    return std::vector<LagrangianPair>(lp, lp + cat.data->n_lagrangian_pairs);
}

namespace coupling {

// H_{KL} for one SI coupling pair: sum over the msenergy/threeorb/oneorb/fourorb
// channels, each term c_t * prod(FONs_t) * X_t, X_t in {E_L, F_pq, lagrangian, (pq|rs)}.
double eval_pair_H(const PairValues& win,
                   const CouplingPools& cp,
                   const SelectorPacks& packs,
                   const FONSnapshot& fons,
                   const std::vector<double>& E_L,
                   const std::vector<int>& fock_aa_row,
                   const std::vector<double>& fock_aa,
                   int n_active,
                   const reks::ActiveEriTiles& active_eri,
                   const std::vector<double>& lagrangians,
                   const double* fon_cache) {
    auto fonp = [&](int64_t off, int n) {
        return studio::fon_product(cp.factor, cp.fon_value, cp.factor_ref, cp.fon_value_ref,
                                   off, n, fons, &f_interp, fon_cache);
    };
    double v = 0.0;
    const int n_e = win.msenergy_ref.n / 2;   // (L, value id) per element
    for (int t = 0; t < n_e; ++t) {
        const int64_t L = win.msenergy_ref[2 * t];
        const ValTerm e = cp.val(cp.msenergy_value, win.msenergy_ref[2 * t + 1]);
        v += e.coeff * fonp(e.fon_off, e.fon_n) * E_L[L];
    }
    for (int t = 0; t < win.threeorb_ref.n; ++t) {
        const ThreeOrbTerm f = gather_threeorb(cp, packs.threeorb.data(), win.threeorb_ref[t]);
        // Active block of F_MO_a - F_MO_b: row = f.p, column = f.q, both in active order.
        const double fval = fock_aa[static_cast<size_t>(fock_aa_row[f.microstate]) * n_active * n_active
                                    + static_cast<size_t>(f.p) * n_active + f.q];
        v += f.coeff * fonp(f.fon_off, f.fon_n) * fval;
    }
    for (int t = 0; t < win.oneorb_ref.n; ++t) {
        const int64_t r = win.oneorb_ref[t];
        const ValTerm w = cp.val(cp.oneorb_row, r);
        v += w.coeff * fonp(w.fon_off, w.fon_n) * lagrangians[cp.oneorb_row.pair(r)];
    }
    for (int t = 0; t < win.fourorb_ref.n; ++t) {
        const FourOrbTerm g = gather_fourorb(cp, packs.fourorb.data(), win.fourorb_ref[t]);
        v += g.coeff * fonp(g.fon_off, g.fon_n)
               * active_eri.at(g.p, g.q, g.r, g.s);
    }
    return v;
}

// S_{KL} for one SI overlap pair: sum over pure-FON terms, each term c_t * prod(FONs_t).
double eval_pair_S(const I64Span& overlap_ref, const CouplingPools& cp,
                   const FONSnapshot& fons, const double* fon_cache) {
    double v = 0.0;
    for (int t = 0; t < overlap_ref.n; ++t) {
        const ValTerm s = cp.val(cp.overlap_value, overlap_ref[t]);
        v += s.coeff * studio::fon_product(cp.factor, cp.fon_value, cp.factor_ref,
                                           cp.fon_value_ref, s.fon_off, s.fon_n, fons,
                                           &f_interp, fon_cache);
    }
    return v;
}

}  // namespace coupling

}  // namespace studio
}  // namespace reks
}  // namespace psi
