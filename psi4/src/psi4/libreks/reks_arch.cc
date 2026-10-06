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
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>

#ifdef _MSC_VER
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#endif
#include <atomic>
#include <map>
#include <mutex>
#include <set>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace psi {
namespace reks {
namespace studio {

namespace {

// $PSI4_REKS_CATALOG if set and non-empty, else <PSIDATADIR>/reks_catalog.
std::filesystem::path catalog_dir() {
    const char* env = std::getenv("PSI4_REKS_CATALOG");
    if (env != nullptr && *env != '\0') return std::filesystem::path(env);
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
    return (out.empty() ? std::string("none") : out) + " (catalog directory " + catalog_dir().string() +
           "; PSI4_REKS_CATALOG overrides it)";
}

namespace {

// Blob preamble constants; the loader validates them and fails closed on mismatch.
constexpr uint32_t kBlobMagic     = 0x31534B52u;  // 'RKS1'
constexpr uint32_t kBlobVersion   = 24u;
constexpr uint32_t kEndianTag     = 0x04030201u;
// Layout fingerprint of the wire ABI, build-generated from reks_layout.json into
// reks_layout_hash.h.
constexpr uint64_t kReksLayoutFingerprint = REKS_LAYOUT_FINGERPRINT;
// Pins the wire ABI: a reks_layout.json edit trips the build here, not a load-time mismatch.
static_assert(REKS_LAYOUT_FINGERPRINT == 0x81620aedd825300fULL,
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

// Inverse zigzag: (z >> 1) ^ -(z & 1).
inline int64_t unzigzag(uint64_t z) {
    return static_cast<int64_t>((z >> 1) ^ (~(z & 1ull) + 1ull));
}

// One zigzag-coded varint.
long long varint_read(const uint8_t* data, uint64_t& off) {
    return unzigzag(varint_read_u(data, off));
}

// The 8 bytes at p as a little-endian uint64; a token of fewer bytes is this masked to
// its width. The loader guarantees 8 readable bytes past every pair-stream byte.
uint64_t load_le8(const uint8_t* p) {
    uint64_t u;
    std::memcpy(&u, p, 8);
    return u;
}

// Mask of the low `bytes` bytes, 1 <= bytes <= 8.
constexpr uint64_t byte_mask(int bytes) { return bytes == 8 ? ~0ull : (1ull << (8 * bytes)) - 1; }

// Token byte count and mask by 2-bit class, [wide][class].
constexpr uint8_t  kTokenSize[2][4] = {{1, 2, 3, 4}, {1, 2, 4, 8}};
constexpr uint64_t kTokenMask[2][4] = {
    {byte_mask(1), byte_mask(2), byte_mask(3), byte_mask(4)},
    {byte_mask(1), byte_mask(2), byte_mask(4), byte_mask(8)}};

// (R, o) walked through the n ids of a window of a svb_fresh_lag kind:
//   m = R;  per id v:  v == m -> m = m + 1,  else o = v;   R = max(R, 1 + max v).
void fresh_walk(const int64_t* v, int n, FreshLagState& st) {
    int64_t m  = st.R;
    int64_t hi = v[0];
    for (int t = 0; t < n; ++t) {
        if (v[t] == m) ++m;
        else st.o = v[t];
        hi = std::max(hi, v[t]);
    }
    st.R = std::max(st.R, hi + 1);
}

// Own window of n >= 1 ids of a svb_fresh_lag kind at `off`, decoded into v from its
// row state st, which it walks. ceil(n/4) control bytes give token t's 2-bit class c_t
// (bits 2(t mod 4) of byte t/4); the tokens follow, little-endian. Token 0 is
// U_0 = u_0 * 32 + Lcode + 8 * big0 + 16 * wide in c_0 + 1 bytes (c_0 + 5 when big0);
// token t >= 1 takes c_t + 1 bytes, or (1, 2, 4, 8)[c_t] when wide. With m = R at the
// window start and L = (0, 2, 3, .., 8)[Lcode]:
//   u_t = 0  ->  v_t = m, m = m + 1
//   u_t > 0  ->  v_t = r_t + unzigzag(u_t - 1), o = v_t;
//                r_t = o (L = 0), v_{t-L} (t >= L), o at the window start (t < L).
void fresh_lag_window(const uint8_t* data, uint64_t& off, int n, int64_t* v,
                      FreshLagState& st) {
    const uint8_t* ctrl = data + off;
    const uint8_t* d    = ctrl + (n + 3) / 4;
    const unsigned code = d[0] & 31u;
    const int lcode = static_cast<int>(code & 7u);
    const int lag   = lcode == 0 ? 0 : lcode + 1;
    const uint8_t*  size = kTokenSize[(code >> 4) & 1u];
    const uint64_t* mask = kTokenMask[(code >> 4) & 1u];
    const int64_t o0 = st.o;
    int64_t m = st.R;
    int64_t o = st.o;
    // u = 0: the fresh id m; else the reference plus the unzigzagged u - 1, o following.
    // Selected without a branch: fresh and difference tokens interleave unpredictably.
    auto id = [&](uint64_t u, int64_t r) {
        const bool    fresh = u == 0;
        const int64_t x     = fresh ? m : r + unzigzag(u - 1);
        m += fresh;
        o = fresh ? o : x;
        return x;
    };
    const int size0 = (ctrl[0] & 3) + 1 + ((code & 8u) ? 4 : 0);
    v[0] = id((load_le8(d) & byte_mask(size0)) >> 5, o);
    d += size0;
    int64_t hi = v[0];
    auto token = [&](int t) {
        const int c = (ctrl[t >> 2] >> (2 * (t & 3))) & 3;
        const uint64_t u = load_le8(d) & mask[c];
        d += size[c];
        return u;
    };
    if (lag == 0) {
        for (int t = 1; t < n; ++t) {
            v[t] = id(token(t), o);
            hi = std::max(hi, v[t]);
        }
    } else {
        const int head = std::min(lag, n);
        for (int t = 1; t < head; ++t) {
            v[t] = id(token(t), o0);
            hi = std::max(hi, v[t]);
        }
        for (int t = head; t < n; ++t) {
            v[t] = id(token(t), v[t - lag]);
            hi = std::max(hi, v[t]);
        }
    }
    st.R = std::max(st.R, hi + 1);
    st.o = o;
    off = static_cast<uint64_t>(d - data);
}

// How a window kind's own windows are coded (reks_layout.json pair_windows): a delta chain
// at lag 1, msenergy_ref's interleaved (L, value id) ints at lag 2 with its own modes,
// or svb_fresh_lag tokens.
enum class WindowCodec { kDelta, kMsEnergy, kFreshLag };

// One pair window of n ints at `off` with mode `mode`, decoded over its kind's ring r,
// whose slot 0 it becomes:
//   own              coded per `codec`; kDelta / kMsEnergy: v_i = d_i + v_{i-lag},
//                    v_{i<lag} = d_i, lag 1 / 2
//   copy of slot s   that slot's buffer, named again
//   shift of slot s  that slot's window plus one zigzag constant
//   ms copy of s     that slot's microstates (even ints), the value ids (odd ints) a
//                    zigzag delta chain from 0
// A kFreshLag kind's window of any mode walks st. An empty window takes no bytes and
// leaves the ring and st alone. The blob was validated at load; the modes and slots
// are read unchecked. Returns the window's data, null when empty.
template <WindowCodec codec, class T>
const T* ring_window(const uint8_t* data, uint64_t& off, int n, int mode, WindowRing<T>& r,
                     FreshLagState* st) {
    using namespace coupling;
    constexpr bool ms = codec == WindowCodec::kMsEnergy;
    if (n == 0) return nullptr;
    const bool own = mode == (ms ? kMsOwn : kWindowOwn);
    const int  s   = own ? 0 : ms ? mode - kMsCopy : (mode - kWindowCopy) / kWindowSlotStride;
    const uint32_t p    = r.slots;
    const int      src  = static_cast<int>((p >> (8 * s)) & 0xffu);
    const bool     copy = !ms && !own && (mode - kWindowCopy) % kWindowSlotStride == 0;
    int dst = src;
    if (!copy) {
        const uint32_t named = (1u << (p & 0xffu)) | (1u << ((p >> 8) & 0xffu)) |
                               (1u << ((p >> 16) & 0xffu)) | (1u << (p >> 24));
        dst = __builtin_ctz(~named);
        if (static_cast<int>(r.buf[dst].size()) < n) r.buf[dst].resize(static_cast<size_t>(n));
    }
    T* v = r.buf[dst].data();
    if (own) {
        if constexpr (codec == WindowCodec::kFreshLag) {
            fresh_lag_window(data, off, n, v, *st);
        } else {
            constexpr int lag = ms ? 2 : 1;
            const int head = std::min(lag, n);
            for (int i = 0; i < head; ++i) v[i] = static_cast<T>(varint_read(data, off));
            for (int i = head; i < n; ++i) v[i] = static_cast<T>(varint_read(data, off)) + v[i - lag];
        }
    } else if (!copy) {
        const T* ref = r.buf[src].data();
        if constexpr (ms) {
            T id = 0;
            for (int i = 0; i < n; i += 2) {
                v[i]     = ref[i];
                v[i + 1] = id += static_cast<T>(varint_read(data, off));
            }
        } else {
            const T c = static_cast<T>(varint_read(data, off));
            for (int i = 0; i < n; ++i) v[i] = ref[i] + c;
        }
    }
    if constexpr (codec == WindowCodec::kFreshLag)
        if (!own) fresh_walk(v, n, *st);
    r.slots = (p << 8) | static_cast<uint32_t>(dst);
    return v;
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
#ifdef _MSC_VER
        if (p_ != nullptr && own_.empty()) ::UnmapViewOfFile(p_);
#else
        if (p_ != nullptr && own_.empty()) ::munmap(const_cast<uint8_t*>(p_), n_);
#endif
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
#ifdef _MSC_VER
        const HANDLE file = ::CreateFileA(path.c_str(), GENERIC_READ, FILE_SHARE_READ, nullptr,
                                          OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, nullptr);
        if (file == INVALID_HANDLE_VALUE)
            throw PSIEXCEPTION("REKS catalog blob not found: " + path +
                               " (PSI4_REKS_CATALOG overrides the catalog directory)");
        LARGE_INTEGER size {};
        if (!::GetFileSizeEx(file, &size) || size.QuadPart <= 0) {
            ::CloseHandle(file);
            throw PSIEXCEPTION("REKS catalog blob: cannot size " + path);
        }
        const HANDLE mapping = ::CreateFileMappingA(file, nullptr, PAGE_READONLY, 0, 0, nullptr);
        ::CloseHandle(file);  // the mapping keeps its own reference
        if (mapping == nullptr)
            throw PSIEXCEPTION("REKS catalog blob: mmap failed: " + path);
        void* addr = ::MapViewOfFile(mapping, FILE_MAP_READ, 0, 0, 0);
        ::CloseHandle(mapping);  // the view keeps its own reference
        if (addr == nullptr)
            throw PSIEXCEPTION("REKS catalog blob: mmap failed: " + path);
        p_ = static_cast<const uint8_t*>(addr);
        n_ = static_cast<size_t>(size.QuadPart);
#else
        const int fd = ::open(path.c_str(), O_RDONLY);
        if (fd < 0)
            throw PSIEXCEPTION("REKS catalog blob not found: " + path +
                               " (PSI4_REKS_CATALOG overrides the catalog directory)");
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
#endif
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
    // Blob offset of the value column of each selector region.
    uint64_t threeorb_value_off = 0;
    uint64_t fourorb_value_off  = 0;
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
        // Modes: 0 .. kWindowSlotStride * kWindowSlots for every window but msenergy_ref
        // (window 2 + n_gen), whose modes run 0 .. kWindowSlots.
        const int* mode = row + 1 + n_win;
        for (int k = 0; k < n_win; ++k) {
            const int top = k == 2 + n_gen ? coupling::kMsCopy + coupling::kWindowSlots - 1
                                           : coupling::kWindowShift +
                                                 coupling::kWindowSlotStride * (coupling::kWindowSlots - 1);
            if (mode[k] < 0 || mode[k] > top)
                throw PSIEXCEPTION("REKS catalog blob: pair shape " + std::to_string(s) +
                                   " carries window mode " + std::to_string(mode[k]));
        }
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

// Every non-empty FOR pool must have offset widths ForPool reads and a based mask over
// its k fields, with a bases region exactly when the mask is not zero; an empty pool
// has mask 0.
void validate_for_pools(const CatalogData* h) {
    struct Pool {
        const char* name; uint64_t off; uint64_t offb; int64_t based; int k;
        int64_t w[kForMaxFields];
    };
    const Pool pools[] = {
        {"pair_shape_ref", h->off_pair_shape_ref, h->offb_pair_shape_ref,
         h->based_pair_shape_ref, 1, {h->w_pair_shape_ref}},
        {"pair_stream_off", h->off_pair_stream_off, h->offb_pair_stream_off,
         h->based_pair_stream_off, 1, {h->w_pair_stream_off}},
        {"factor_ref", h->off_factor_ref, h->offb_factor_ref, h->based_factor_ref, 1,
         {h->w_factor_ref}},
        {"factor_window", h->off_factor_window, h->offb_factor_window, h->based_factor_window, 1,
         {h->w_factor_window}},
        {"threeorb_value", h->off_threeorb_value, h->offb_threeorb_value,
         h->based_threeorb_value, 2, {h->w_threeorb_value_window, h->w_threeorb_value_coeff}},
        {"fourorb_value", h->off_fourorb_value, h->offb_fourorb_value, h->based_fourorb_value,
         2, {h->w_fourorb_value_window, h->w_fourorb_value_coeff}},
        {"oneorb_row", h->off_oneorb_row, h->offb_oneorb_row, h->based_oneorb_row, 3,
         {h->w_oneorb_row_window, h->w_oneorb_row_coeff, h->w_oneorb_row_pair}},
        {"msenergy_value", h->off_msenergy_value, h->offb_msenergy_value,
         h->based_msenergy_value, 2, {h->w_msenergy_value_window, h->w_msenergy_value_coeff}},
        {"overlap_value", h->off_overlap_value, h->offb_overlap_value, h->based_overlap_value,
         2, {h->w_overlap_value_window, h->w_overlap_value_coeff}},
        {"gamma_block", h->off_gamma_block, h->offb_gamma_block, h->based_gamma_block, 3,
         {h->w_gamma_block_cell_off, h->w_gamma_block_key_j, h->w_gamma_block_cell_n}},
        {"diag_factor_ref", h->off_diag_factor_ref, h->offb_diag_factor_ref,
         h->based_diag_factor_ref, 1, {h->w_diag_factor_ref}},
        {"cell_window", h->off_cell_window, h->offb_cell_window, h->based_cell_window, 1,
         {h->w_cell_window}},
        {"cell_ref", h->off_cell_ref, h->offb_cell_ref, h->based_cell_ref, 2,
         {h->w_cell_ref_window, h->w_cell_ref_cell_index}},
        {"term_window", h->off_term_window, h->offb_term_window, h->based_term_window, 1,
         {h->w_term_window}},
        {"term_ref", h->off_term_ref, h->offb_term_ref, h->based_term_ref, 2,
         {h->w_term_ref_window, h->w_term_ref_coeff}},
    };
    for (const Pool& p : pools) {
        const std::string name = std::string("REKS catalog blob: FOR pool ") + p.name;
        if (p.off == 0) {
            if (p.based != 0) throw PSIEXCEPTION(name + " is empty with a based mask");
            continue;
        }
        if (p.based < 0 || (p.based >> p.k) != 0)
            throw PSIEXCEPTION(name + " has the based mask " + std::to_string(p.based) +
                               " over " + std::to_string(p.k) + " fields");
        if ((p.offb != 0) != (p.based != 0))
            throw PSIEXCEPTION(name + " has a bases offset against its based mask");
        for (int j = 0; j < p.k; ++j)
            if (const int64_t w = p.w[j]; w != 1 && w != 2 && w != 4 && w != 8)
                throw PSIEXCEPTION(name + " has a field of offset width " + std::to_string(w));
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
    cat.threeorb_value_off_ = e.threeorb_value_off;
    cat.fourorb_value_off_  = e.fourorb_value_off;
    return cat;
}


// Shortest match of the lz_rows selector codec (reks_layout.json pack_columns.lz_min_match).
constexpr long long kLzMinMatch = 5;

// Advances `off` past one LEB128 varint.
inline void varint_skip(const uint8_t* data, uint64_t& off) {
    while (data[off++] >= 0x80u) {}
}

// One lz_rows selector column of `rows` rows at `off`, a run of tokens T, each a plain
// LEB128:
//   T even  literal run of T/2 + 1 rows, each the zigzag LEB128 of x_k - x_{k-1}
//           (x_{-1} = 0; the chain runs through matches)
//   T odd   match of L = (T - 1)/2 + kLzMinMatch rows, then the LEB128 of d - 1 and,
//           with `shift`, the zigzag LEB128 c:  x_{k+j} = x_{k+j-d} + c, j = 0 .. L-1,
//           1 <= d <= k, copied row by row over rows it has just written
// Rows [0, hi) land in x[k * stride]. With `to_end` the tokens of rows hi .. rows - 1
// are parsed and dropped, so `off` advances past the column; without, it stops at the
// token holding row hi - 1.
template <ptrdiff_t stride>
void decode_lz_column(const uint8_t* data, uint64_t& off, long long rows, bool shift,
                      long long hi, bool to_end, int* x) {
    long long k = 0;
    long long last = 0;
    while (k < hi) {
        const uint64_t token = varint_read_u(data, off);
        if ((token & 1u) == 0) {
            const long long stop = k + static_cast<long long>(token / 2) + 1;
            const long long kept = std::min(stop, hi);
            for (; k < kept; ++k) {
                // One- and two-byte steps, the common cases, without a branch between
                // them; longer ones through varint_read_u. The loader guarantees a byte
                // past every selector byte.
                const uint64_t b0  = data[off];
                const uint64_t b1  = data[off + 1];
                const uint64_t two = b0 >> 7;
                uint64_t z;
                if ((two & (b1 >> 7)) == 0) {
                    z = (b0 & 0x7Fu) | ((b1 << 7) & (0u - two));
                    off += 1 + two;
                } else {
                    z = varint_read_u(data, off);
                }
                last += unzigzag(z);
                x[k * stride] = static_cast<int>(last);
            }
            for (; k < stop; ++k) varint_skip(data, off);
            continue;
        }
        const long long stop = k + static_cast<long long>((token - 1) / 2) + kLzMinMatch;
        const ptrdiff_t back = (static_cast<ptrdiff_t>(varint_read_u(data, off)) + 1) * stride;
        const int       c    = shift ? static_cast<int>(varint_read(data, off)) : 0;
        const long long kept = std::min(stop, hi);
        for (int* p = x + k * stride; k < kept; ++k, p += stride) *p = p[-back] + c;
        last = x[(kept - 1) * stride];
        k = stop;
    }
    if (!to_end) return;
    while (k < rows) {
        const uint64_t token = varint_read_u(data, off);
        if ((token & 1u) == 0) {
            const long long run = static_cast<long long>(token / 2) + 1;
            for (long long i = 0; i < run; ++i) varint_skip(data, off);
            k += run;
            continue;
        }
        varint_skip(data, off);
        if (shift) varint_skip(data, off);
        k += static_cast<long long>((token - 1) / 2) + kLzMinMatch;
    }
}

// Column c (0 index, 1 value, shift-coded) of a selector region's band [lo, hi), the
// lz_rows column of `rows` rows starting at byte `off`, into out[2 (k - lo) + c]: in
// place for a band from row 0, else through a column of hi rows, since a match may reach
// any earlier row. Returns the byte the parse stopped at.
uint64_t decode_selector_column(const uint8_t* base, uint64_t off, long long rows, int c,
                                long long lo, long long hi,
                                std::vector<int, DefaultInitAllocator<int>>& out) {
    if (lo == 0) {
        decode_lz_column<2>(base, off, rows, c == 1, hi, false, out.data() + c);
        return off;
    }
    std::vector<int, DefaultInitAllocator<int>> col(static_cast<size_t>(hi));
    decode_lz_column<1>(base, off, rows, c == 1, hi, false, col.data());
    for (long long k = lo; k < hi; ++k) out[2 * static_cast<size_t>(k - lo) + c] = col[k];
    return off;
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

    // Each region holds the index column, then the value column at the offset found at
    // load. Four tasks: the index and the value column of each region.
    struct Region {
        long long rows, lo, hi;
        uint64_t  off, voff, stop;
        std::vector<int, DefaultInitAllocator<int>>* out;
        uint64_t  end;
    };
    SelectorPacks p;
    Region reg[2] = {
        {h->n_threeorb_selector, threeorb_lo, threeorb_hi, h->off_threeorb_selector,
         cat.threeorb_value_off_, h->off_threeorb_selector + h->threeorb_selector_bytes,
         &p.threeorb, 0},
        {h->n_fourorb_selector, fourorb_lo, fourorb_hi, h->off_fourorb_selector,
         cat.fourorb_value_off_, h->off_fourorb_selector + h->fourorb_selector_bytes,
         &p.fourorb, 0}};
    auto active = [](const Region& g) { return g.rows > 0 && g.hi > g.lo; };
    for (Region& g : reg)
        if (active(g)) g.out->resize(2 * static_cast<size_t>(g.hi - g.lo));
#pragma omp parallel for schedule(static, 1)
    for (int t = 0; t < 4; ++t) {
        Region& g = reg[t / 2];
        if (!active(g)) continue;
        const uint64_t off = t % 2 == 1 ? g.voff : g.off;
        const uint64_t end = decode_selector_column(base, off, g.rows, t % 2, g.lo, g.hi, *g.out);
        if (t % 2 == 1) g.end = end;
    }
    // A value column decoded to its last row ends where the header says the region does.
    for (const Region& g : reg)
        if (active(g) && g.hi == g.rows && g.end != g.stop)
            throw PSIEXCEPTION("REKS catalog blob: a selector region decodes to a length off "
                               "its header byte count");
    return p;
}

PairRowCursor::PairRowCursor(const Catalog& cat, unsigned what)
    : base_(cat.base),
      row_ptr_(cat.pair_row_ptr()),
      key_j_bytes_(cat.pair_key_j_stream()),
      key_j_row_off_(cat.pair_key_j_row_off()),
      shape_ref_(cat.pair_shape_ref()),
      stream_off_(cat.pair_stream_off()),
      shapes_(cat.pair_shapes()),
      what_(what),
      n_gen_(static_cast<int>(cat.data->n_generations)) {}

void PairRowCursor::seek_row(int K_i) {
    // A blob without pairs has no row pointer: every row is empty.
    p_   = row_ptr_ != nullptr ? row_ptr_[K_i] : 0;
    end_ = row_ptr_ != nullptr ? row_ptr_[K_i + 1] : 0;
    row_p0_    = p_;
    key_j_off_ = key_j_row_off_ != nullptr ? static_cast<uint64_t>(key_j_row_off_[K_i]) : 0;
    --p_;
    for (auto& r : dep_ring_) r.slots = WindowRing<int>::kEmpty;
    for (auto& r : val_ring_) r.slots = WindowRing<int64_t>::kEmpty;
    fresh_.fill(FreshLagState{});
}

bool PairRowCursor::next() {
    if (++p_ >= end_) return false;
    // K_j: the row's first as is, each further one the one before plus its step plus 1.
    const uint64_t step = varint_read_u(key_j_bytes_, key_j_off_);
    key_j_ = static_cast<int>(p_ == row_p0_ ? step : key_j_ + step + 1);
    sh_    = shapes_ + shape_ref_[p_];
    if ((what_ & (kDeps | kValues)) == 0) return true;

    using namespace coupling;
    const PairShape& sh = *sh_;
    uint64_t off = static_cast<uint64_t>(stream_off_[p_]);
    // The block opens with the byte length of its dependency windows; the value windows
    // follow them. Window order and codecs are reks_layout.json pair_windows': the
    // dependency windows and overlap_ref delta-coded (lag 1), msenergy_ref lag-2 delta
    // over its interleaved (L, value id) ints, threeorb/oneorb/fourorb_ref svb_fresh_lag.
    const uint64_t dep_bytes = varint_read_u(base_, off);
    const uint64_t dep_end   = off + dep_bytes;
    if (what_ & kDeps) {
        auto dep = [&](int kind, uint32_t n) {
            const int* d = ring_window<WindowCodec::kDelta>(
                base_, off, static_cast<int>(n), sh.dep_mode[kind], dep_ring_[kind], nullptr);
            return IntSpan{d, static_cast<int>(n)};
        };
        deps_.microstate_dep = dep(0, sh.deps.microstate_n);
        for (int g = 0; g < n_gen_; ++g) deps_.geminal_dep[g] = dep(1 + g, sh.deps.geminal_n[g]);
        deps_.tile_dep = dep(1 + kMaxGen, sh.deps.tile_n);
    }
    if (what_ & kValues) {
        off = dep_end;
        auto val = [&](auto codec, int kind, int n) {
            const int64_t* d = ring_window<decltype(codec)::value>(
                base_, off, n, sh.value_mode[kind], val_ring_[kind], &fresh_[kind]);
            return I64Span{d, n};
        };
        using Delta = std::integral_constant<WindowCodec, WindowCodec::kDelta>;
        using Ms    = std::integral_constant<WindowCodec, WindowCodec::kMsEnergy>;
        using Fresh = std::integral_constant<WindowCodec, WindowCodec::kFreshLag>;
        values_.msenergy_ref = val(Ms{}, 0, 2 * sh.n_msenergy_ref);
        values_.threeorb_ref = val(Fresh{}, 1, sh.n_threeorb_ref);
        values_.oneorb_ref   = val(Fresh{}, 2, sh.n_oneorb_ref);
        values_.fourorb_ref  = val(Fresh{}, 3, sh.n_fourorb_ref);
        values_.overlap_ref  = val(Delta{}, 4, sh.n_overlap_ref);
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
        validate_for_pools(&entry.hdr);
        // Fresh-lag tokens are read as 8-byte words and selector steps two bytes at a
        // time: 8 readable bytes must follow the pair stream and the selector regions.
        // A blob whose region ends closer to its end is held as a heap copy padded with
        // 8 zero bytes.
        {
            const CatalogData& h = entry.hdr;
            const uint64_t end = std::max({
                h.pair_stream_bytes > 0 ? h.off_pair_stream + h.pair_stream_bytes : 0,
                h.threeorb_selector_bytes > 0
                    ? h.off_threeorb_selector + static_cast<uint64_t>(h.threeorb_selector_bytes) : 0,
                h.fourorb_selector_bytes > 0
                    ? h.off_fourorb_selector + static_cast<uint64_t>(h.fourorb_selector_bytes) : 0});
            if (end > entry.buf.size())
                throw PSIEXCEPTION("REKS catalog blob: a varint region runs past the blob end");
            if (end + 8 > entry.buf.size()) {
                std::vector<uint8_t> padded(entry.buf.size() + 8, 0);
                std::memcpy(padded.data(), entry.buf.data(), entry.buf.size());
                entry.buf.hold(std::move(padded));
            }
        }
        // Each selector value column starts past its region's index column.
        {
            const CatalogData& h = entry.hdr;
            uint64_t off = h.off_threeorb_selector;
            if (h.n_threeorb_selector > 0) {
                decode_lz_column<1>(entry.buf.data(), off, h.n_threeorb_selector, false, 0, true, nullptr);
                entry.threeorb_value_off = off;
            }
            off = h.off_fourorb_selector;
            if (h.n_fourorb_selector > 0) {
                decode_lz_column<1>(entry.buf.data(), off, h.n_fourorb_selector, false, 0, true, nullptr);
                entry.fourorb_value_off = off;
            }
        }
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

// Value of a non-negative integer of at most 9 decimal digits, false for any other string.
static bool parse_index(const std::string& digits, int& value) {
    if (digits.empty() || digits.size() > 9 || digits.find_first_not_of("0123456789") != std::string::npos)
        return false;
    value = std::stoi(digits);
    return true;
}

// Cycle type a scheme-class argument names (upper case), false for any other
// argument: T = (2); D<k>, k >= 2, = k disjoint transpositions; C<l>[X<l>...],
// each l >= 2, = cycles of those lengths, ascending.
static bool scheme_class_of(const std::string& arg, std::vector<int>& cycle) {
    auto count = [](const std::string& digits, int& value) { return parse_index(digits, value) && value >= 2; };
    cycle.clear();
    if (arg == "T") {
        cycle = {2};
        return true;
    }
    if (arg.size() < 2) return false;
    const std::string body = arg.substr(1);
    int k = 0;
    if (arg[0] == 'D') {
        if (!count(body, k)) return false;
        cycle.assign(k, 2);
        return true;
    }
    if (arg[0] != 'C') return false;
    for (size_t pos = 0; pos <= body.size();) {
        const size_t stop = std::min(body.find('X', pos), body.size());
        if (!count(body.substr(pos, stop - pos), k)) return false;
        cycle.push_back(k);
        pos = stop + 1;
    }
    std::sort(cycle.begin(), cycle.end());
    return true;
}

// Cycle type of every pairing scheme of the catalog relative to scheme 0, from
// the two-orbital geminal templates. A geminal of scheme s pairs the bonding
// orbital b (its lower index) with the antibonding partner a_s(b);
//   tau_s : a_0(b) -> a_s(b)  over every bonding orbital b,
// and the type is the ascending list of the cycle lengths >= 2 of tau_s.
static std::map<int, std::vector<int>> scheme_cycle_types(const Catalog& s,
                                                          const std::string& token) {
    std::map<int, std::map<int, int>> partners;
    if (const GeminalTemplate* gems = s.geminal_templates(s.base)) {
        const int* orbs = s.geminal_orbitals(s.base);
        for (int64_t g = 0; g < s.data->n_geminals; ++g) {
            if (gems[g].orb_n != 2)
                throw PSIEXCEPTION("REKS config token '" + token + "': scheme classes are defined "
                                   "for two-orbital geminals only.");
            const auto [lo, hi] = std::minmax(orbs[gems[g].orb_off], orbs[gems[g].orb_off + 1]);
            partners[gems[g].scheme][lo] = hi;
        }
    }
    const auto ref = partners.find(0);
    if (ref == partners.end())
        throw PSIEXCEPTION("REKS config token '" + token + "': the catalog carries no geminal "
                           "of scheme 0, the reference of the scheme classes.");
    std::map<int, std::vector<int>> types;
    for (const auto& [scheme, own] : partners) {
        std::map<int, int> tau;
        for (const auto& [b, a0] : ref->second) {
            const auto it = own.find(b);
            if (it == own.end() || own.size() != ref->second.size())
                throw PSIEXCEPTION("REKS config token '" + token + "': scheme " +
                                   std::to_string(scheme) +
                                   " pairs other bonding orbitals than scheme 0.");
            tau[a0] = it->second;
        }
        std::set<int> images;
        for (const auto& [a0, a] : tau) images.insert(a);
        if (images.size() != tau.size())
            throw PSIEXCEPTION("REKS config token '" + token + "': scheme " + std::to_string(scheme) +
                               " pairs two bonding orbitals with one antibonding orbital.");
        std::vector<int> lengths;
        std::set<int> seen;
        for (const auto& [start, unused] : tau) {
            int length = 0;
            for (int a = start; seen.insert(a).second; ++length) {
                const auto next = tau.find(a);
                if (next == tau.end())
                    throw PSIEXCEPTION("REKS config token '" + token + "': scheme " +
                                       std::to_string(scheme) +
                                       " pairs other antibonding orbitals than scheme 0.");
                a = next->second;
            }
            if (length >= 2) lengths.push_back(length);
        }
        std::sort(lengths.begin(), lengths.end());
        types[scheme] = std::move(lengths);
    }
    return types;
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

    // A scheme token is its base followed by scheme indices and scheme classes,
    // each behind ':', '-', '_' or ',' -- all four equivalent. Config type names
    // carry '_', so the separators are folded on a copy. A class adds its member
    // schemes in catalog order. No argument means scheme 0.
    std::string norm = up;
    for (char& c : norm)
        if (c == '_' || c == ':' || c == ',') c = '-';
    for (const SchemeToken& st : kSchemeTokens) {
        const std::string base(st.base);
        if (norm.rfind(base, 0) != 0) continue;
        std::vector<int> schemes;
        std::map<int, std::vector<int>> types;
        for (size_t pos = base.size(); pos < norm.size();) {
            const size_t stop   = norm.find('-', pos + 1);
            const size_t argend = (stop == std::string::npos) ? norm.size() : stop;
            const std::string arg = norm.substr(pos + 1, argend - pos - 1);
            std::vector<int> picked;
            std::vector<int> cycle;
            int index = 0;
            if (norm[pos] == '-' && parse_index(arg, index)) {
                picked.push_back(index);
            } else if (norm[pos] == '-' && scheme_class_of(arg, cycle)) {
                if (types.empty()) types = scheme_cycle_types(s, token);
                for (const auto& [scheme, type] : types)
                    if (type == cycle) picked.push_back(scheme);
                if (picked.empty())
                    throw PSIEXCEPTION("REKS config token '" + token + "': scheme class '" + arg +
                                       "' has no scheme among the " +
                                       std::to_string(types.size()) + " of this catalog.");
            } else {
                throw PSIEXCEPTION("REKS config token '" + token + "': '" + base +
                                   "' takes scheme indices (non-negative integers) and scheme "
                                   "classes (T, D<k>, C<l>[X<l>...]) behind ':', '-', '_' or ',', "
                                   "and nothing else.");
            }
            for (int scheme : picked) {
                if (std::find(schemes.begin(), schemes.end(), scheme) != schemes.end())
                    throw PSIEXCEPTION("REKS config token '" + token + "': scheme " +
                                       std::to_string(scheme) + " is reached twice.");
                schemes.push_back(scheme);
            }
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
