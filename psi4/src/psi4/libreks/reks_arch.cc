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
#include "reks_report.h"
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
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <limits>
#include <span>

#ifdef _OPENMP
#include <omp.h>
#endif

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
#include <sstream>
#include <string>
#include <type_traits>
#include <unordered_map>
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

}  // namespace

// One catalog per (N, M[, units]), named by this stem: reks{N}{M}, then "_u" and the unit
// tokens in unit order when some token is not "2". Widths are single decimal digits
// (kMaxGemOrb <= 8), so the tokens concatenate without a delimiter.
std::string catalog_stem(int N, int M, const UnitSpec& units) {
    std::string stem = "reks" + std::to_string(N) + std::to_string(M);
    std::string tokens;
    bool plain = true;
    for (const UnitToken& u : units) {
        const std::string t = unit_token(u);
        plain = plain && t == "2";
        tokens += t;
    }
    if (!plain) stem += "_u" + tokens;
    return stem;
}

namespace {

// Name segment of a per-manifold file: stem + kSpinTag + decimal 2S + ".bin".
constexpr const char* kSpinTag = "_2spin";

// 2S of a per-manifold file name tail "<digits>", -1 when the tail is not 1 to 3 digits.
int spin_tag_value(const std::string& digits) {
    if (digits.empty() || digits.size() > 3 ||
        digits.find_first_not_of("0123456789") != std::string::npos)
        return -1;
    return std::stoi(digits);
}

// One installed file of a stem: spin2 = -1 for the whole catalog stem.bin, else the 2S
// of stem_2spin{2S}.bin.
struct CatalogFileName {
    std::filesystem::path path;
    int                   spin2;
};

// Every installed file of the stem in the catalog directory, whole file first, then the
// per-manifold files by ascending 2S.
std::vector<CatalogFileName> catalog_files(const std::string& stem) {
    std::vector<CatalogFileName> out;
    std::error_code ec;
    const std::string sector_head = stem + kSpinTag;
    for (const auto& entry : std::filesystem::directory_iterator(catalog_dir(), ec)) {
        const std::string name = entry.path().filename().string();
        if (name == stem + ".bin") {
            out.push_back({entry.path(), -1});
            continue;
        }
        if (name.size() <= sector_head.size() + 4 || name.rfind(sector_head, 0) != 0 ||
            name.compare(name.size() - 4, 4, ".bin") != 0)
            continue;
        const int t = spin_tag_value(name.substr(sector_head.size(),
                                                 name.size() - 4 - sector_head.size()));
        if (t >= 0) out.push_back({entry.path(), t});
    }
    std::sort(out.begin(), out.end(), [](const CatalogFileName& a, const CatalogFileName& b) {
        return a.spin2 != b.spin2 ? a.spin2 < b.spin2 : a.path < b.path;
    });
    return out;
}

}  // namespace

// Existence check only; must not map or validate a file, so a present file may still
// fail to load.
bool variant_supported(int N, int M, const UnitSpec& units) {
    return !catalog_files(catalog_stem(N, M, units)).empty();
}

// List installed stems by scanning reks_catalog/ for reks*.bin, a per-manifold file
// stem_2spin{2S}.bin counted under its stem, each stem once.
std::string supported_variants_str() {
    std::error_code ec;
    std::set<std::string> found;
    for (const auto& entry : std::filesystem::directory_iterator(catalog_dir(), ec)) {
        const std::string name = entry.path().filename().string();
        if (name.rfind("reks", 0) != 0) continue;
        const auto bin_pos = name.rfind(".bin");
        if (bin_pos == std::string::npos || bin_pos <= 4) continue;
        if (bin_pos + 4 != name.size()) continue;  // a sidecar beside the blob is not a blob
        std::string stem = name.substr(0, bin_pos);
        const auto spin_pos = stem.rfind(kSpinTag);
        if (spin_pos != std::string::npos) {
            if (spin_tag_value(stem.substr(spin_pos + std::strlen(kSpinTag))) < 0) continue;
            stem = stem.substr(0, spin_pos);
        }
        found.insert(stem);
    }
    std::string out;
    for (const std::string& label : found) {
        if (!out.empty()) out += ", ";
        out += label;
    }
    return (out.empty() ? std::string("none") : out) + " (catalog directory " + catalog_dir().string() +
           "; PSI4_REKS_CATALOG overrides it)";
}

namespace {

bool is_doublet_kind(UnitKind k) { return k == UnitKind::ElectronDoublet || k == UnitKind::HoleDoublet; }

// Token prefix and smallest width K of each UnitKind, indexed by the enum value.
struct UnitKindSpec {
    const char* prefix;
    int         k_min;
};
constexpr UnitKindSpec kUnitKinds[] = {{"", 2}, {"h", 3}, {"d", 1}, {"hd", 2}};

// Electrons of a unit of width K: 2, 2K-2, 1, 2K-1 by kind.
int unit_electrons(const UnitToken& u) {
    switch (u.kind) {
        case UnitKind::ElectronGeminal: return 2;
        case UnitKind::HoleGeminal:     return 2 * u.width - 2;
        case UnitKind::ElectronDoublet: return 1;
        case UnitKind::HoleDoublet:     return 2 * u.width - 1;
    }
    return 0;
}

std::string unit_list_str(const UnitSpec& units) {
    std::string out;
    for (const UnitToken& u : units) out += (out.empty() ? "" : ", ") + unit_token(u);
    return "[" + out + "]";
}

}  // namespace

std::string unit_token(const UnitToken& u) {
    return kUnitKinds[static_cast<int>(u.kind)].prefix + std::to_string(u.width);
}

// Token of a numeric option element: the integer width; non-integers are an input error.
std::string unit_token_of_number(double w) {
    if (!std::isfinite(w) || w != std::floor(w) || std::fabs(w) > 1.0e6) {
        std::ostringstream os;
        os << w;
        report::input_error("REKS_GEMINAL_WIDTHS: element " + os.str() +
                                " is not an integer width; a unit is a token K, hK, dK or hdK.",
                            false);
    }
    return std::to_string(static_cast<long long>(w));
}

// Parses unit tokens (K, hK, dK, hdK) and checks that electron count and widths match N and M.
// The SOMO (d1, or implicit for odd N) is not stored; empty tokens give an empty spec.
UnitSpec parse_units(const std::vector<std::string>& tokens, int N, int M) {
    const std::string what = "REKS_GEMINAL_WIDTHS: ";
    UnitSpec units;
    if (tokens.empty()) return units;
    int n_doublets = 0, n_geminals = 0, electrons = 0, widths = 0;
    bool somo_listed = false;
    for (const std::string& raw : tokens) {
        size_t i = 0;
        std::string prefix;
        while (i < raw.size() && std::isalpha(static_cast<unsigned char>(raw[i])))
            prefix += static_cast<char>(std::tolower(static_cast<unsigned char>(raw[i++])));
        const std::string digits = raw.substr(i);
        int kind = -1;
        for (int k = 0; k < static_cast<int>(std::size(kUnitKinds)); ++k)
            if (prefix == kUnitKinds[k].prefix) kind = k;
        if (kind < 0 || digits.empty() || digits.size() > 2 ||
            digits.find_first_not_of("0123456789") != std::string::npos)
            report::input_error(what + "unit token '" + raw +
                                    "' is not K, hK, dK or hdK (K an orbital count).",
                                false);
        const int K = std::stoi(digits);
        const UnitKindSpec& gr = kUnitKinds[kind];
        if (K < gr.k_min || K > kMaxGemOrb)
            report::input_error(what + "unit token '" + raw + "': " + gr.prefix + "K needs " +
                                    std::to_string(gr.k_min) + " <= K <= " + std::to_string(kMaxGemOrb) + ".",
                                false);
        const UnitToken u{static_cast<UnitKind>(kind), K};
        electrons += unit_electrons(u);
        widths += K;
        if (is_doublet_kind(u.kind)) {
            ++n_doublets;
        } else {
            ++n_geminals;
        }
        if (u.kind == UnitKind::ElectronDoublet && K == 1) {
            somo_listed = true;
            continue;
        }
        units.push_back(u);
    }
    if (n_doublets > 1)
        report::input_error(what + "at most one doublet unit (dK or hdK, d1 = the SOMO); got " +
                                std::to_string(n_doublets) + ".",
                            false);
    if (n_geminals == 0)
        report::input_error(what + "at least one geminal unit (K or hK) is required; got none.", false);
    if (somo_listed && N % 2 == 0)
        report::input_error(what + "'d1' is the SOMO, which needs odd N; got N=" + std::to_string(N) + ".",
                            false);
    const int n_somo = (n_doublets == 0 && N % 2 == 1) ? 1 : 0;
    const std::string with_somo = n_somo ? " with the implicit SOMO" : "";
    if (electrons + n_somo != N)
        report::input_error(what + "the units hold " + std::to_string(electrons + n_somo) + " electrons" +
                                with_somo + ", N=" + std::to_string(N) +
                                " (K and hK hold 2 and 2K-2, dK and hdK 1 and 2K-1).",
                            false);
    if (widths + n_somo != M)
        report::input_error(what + "the unit widths sum to " + std::to_string(widths + n_somo) + with_somo +
                                ", M=" + std::to_string(M) + ".",
                            false);
    return units;
}

namespace {

// Blob preamble constants; the loader validates them and fails closed on mismatch.
constexpr uint32_t kBlobMagic     = 0x31534B52u;  // 'RKS1'
constexpr uint32_t kBlobVersion   = 31u;
constexpr uint32_t kEndianTag     = 0x04030201u;
// Layout fingerprint of the wire ABI, build-generated from reks_layout.json into
// reks_layout_hash.h.
constexpr uint64_t kReksLayoutFingerprint = REKS_LAYOUT_FINGERPRINT;
// Pins the wire ABI: a reks_layout.json edit trips the build here, not a load-time mismatch.
static_assert(REKS_LAYOUT_FINGERPRINT == 0x759b00dae76139a6ULL,
              "reks_layout.json drifted from the frozen wire ABI (REKS_LAYOUT_FINGERPRINT pin)");
// magic+version+endian+reserved (u32*4) + fingerprint (u64) + blob_size (u64). The
// reserved word puts both 8-byte values on their own alignment and leaves the header
// 8-aligned.
constexpr size_t   kPreambleSize   = 32;

// Preamble of the file at `path` against the constants above; throws on the first mismatch.
void validate_preamble(const uint8_t* base, size_t size, const std::string& path) {
    const std::string what = "REKS catalog blob " + path + ": ";
    if (size < kPreambleSize)
        throw PSIEXCEPTION(what + "file too small (truncated preamble)");
    uint32_t magic, version, endian;
    uint64_t fingerprint, blob_size;
    std::memcpy(&magic,       base + 0,  4);
    std::memcpy(&version,     base + 4,  4);
    std::memcpy(&endian,      base + 8,  4);
    std::memcpy(&fingerprint, base + 16, 8);
    std::memcpy(&blob_size,   base + 24, 8);
    if (magic != kBlobMagic)       throw PSIEXCEPTION(what + "bad magic");
    if (endian != kEndianTag)      throw PSIEXCEPTION(what + "endian mismatch");
    if (version != kBlobVersion)   throw PSIEXCEPTION(what + "format version mismatch");
    if (fingerprint != kReksLayoutFingerprint)
        throw PSIEXCEPTION(what + "layout fingerprint mismatch");
    // After version/fingerprint: sizeof(CatalogData) is ABI-specific.
    if (size < kPreambleSize + sizeof(CatalogData))
        throw PSIEXCEPTION(what + "file too small (truncated header)");
    if (blob_size != size)         throw PSIEXCEPTION(what + "size mismatch");
}

// Byte stride of the three record pools, sized from the header's own dimensions:
// one occupation byte per active orbital per spin string, one window slot per FON
// generation, one geminal count and one geminal mode per FON generation. Mirrors
// reks_layout.json Microstate/ConfigDep/PairShape.
size_t microstate_stride(const CatalogData* h) { return 2u * h->n_active_orbitals; }
size_t config_dep_stride(const CatalogData* h) { return 16u + 16u * h->n_generations; }
size_t pair_shape_stride(const CatalogData* h) { return 52u + 8u * h->n_generations; }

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
    int64_t o  = st.o;
    int64_t hi = v[0];
    for (int t = 0; t < n; ++t) {
        if (v[t] == m) ++m;
        else o = v[t];
        hi = std::max(hi, v[t]);
    }
    st.o = o;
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
// leaves the ring and st alone. The generator validates the catalog; the modes and slots
// are read unchecked. Returns the window's data, null when empty.
template <WindowCodec codec, class T>
const T* ring_window(const uint8_t* data, uint64_t& off_io, int n, int mode, WindowRing<T>& r,
                     FreshLagState* st) {
    using namespace coupling;
    constexpr bool ms = codec == WindowCodec::kMsEnergy;
    if (n == 0) return nullptr;
    // A local offset: off_io may alias the int64 window stores below.
    uint64_t off = off_io;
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
    off_io = off;
    return v;
}

// Totals of every overlay of the process (catalog_io_totals); written only by
// MappedBlob::overlay, which runs serially.
CatalogIoTotals g_catalog_io;

}  // namespace

// Read-only catalog blob, mmap'd from a file or held as heap bytes; every
// accessor resolves offsets off the base pointer. A mapped blob keeps its file open;
// overlay() replaces pages of the mapping in place by anonymous memory read from the file.
class MappedBlob {
    using Range = std::pair<uint64_t, uint64_t>;  ///< byte range [lo, hi) of the blob

    const uint8_t*       p_ = nullptr;
    size_t               n_ = 0;
    std::vector<uint8_t> own_;  ///< heap bytes of an in-memory blob; empty for a mapping
    std::string          path_;
    int                  fd_ = -1;  ///< the mapped file; -1 for a heap blob
    /// Page ranges held in anonymous memory, ascending and disjoint.
    mutable std::vector<Range> overlaid_;

    /// Overlay intervals join across gaps under kChunk; reads are cut at its multiples.
    static constexpr uint64_t kChunk = uint64_t{8} << 20;

  public:
    MappedBlob() = default;
    MappedBlob(const MappedBlob&) = delete;
    MappedBlob& operator=(const MappedBlob&) = delete;
    MappedBlob(MappedBlob&&) = delete;
    MappedBlob& operator=(MappedBlob&&) = delete;
    ~MappedBlob() { reset(); }

    void reset() {
        // own_ empty means p_ is an external mapping; an owned buffer needs no unmap.
        // Unmapping the mapping removes the overlays inside it.
#ifdef _MSC_VER
        if (p_ != nullptr && own_.empty()) ::UnmapViewOfFile(p_);
#else
        if (p_ != nullptr && own_.empty()) ::munmap(const_cast<uint8_t*>(p_), n_);
        if (fd_ >= 0) ::close(fd_);
#endif
        fd_ = -1;
        own_.clear();
        overlaid_.clear();
        path_.clear();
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
        const int fd = ::open(path.c_str(), O_RDONLY | O_CLOEXEC);
        if (fd < 0)
            throw PSIEXCEPTION("REKS catalog blob not found: " + path +
                               " (PSI4_REKS_CATALOG overrides the catalog directory)");
        struct stat st {};
        if (::fstat(fd, &st) != 0 || st.st_size <= 0) {
            ::close(fd);
            throw PSIEXCEPTION("REKS catalog blob: cannot size " + path);
        }
        void* addr = ::mmap(nullptr, static_cast<size_t>(st.st_size), PROT_READ, MAP_PRIVATE, fd, 0);
        if (addr == MAP_FAILED) {
            ::close(fd);
            throw PSIEXCEPTION("REKS catalog blob: mmap failed: " + path);
        }
        p_ = static_cast<const uint8_t*>(addr);
        n_ = static_cast<size_t>(st.st_size);
        fd_ = fd;
        path_ = path;
#endif
    }

    // Puts the bytes of `ranges` in anonymous memory at their own addresses:
    //   ranges -> clipped to [0, n_), widened to whole pages, joined across gaps < kChunk,
    //   minus overlaid_ -> per interval mmap(MAP_ANONYMOUS | MAP_FIXED), parallel pread of
    //   chunks cut at multiples of kChunk, mprotect(PROT_READ).
    // The pages of an interval read as zero until its chunks land, so no reader of the
    // blob may be active. On any failure every interval of the request is mapped back
    // from the file before the throw. No-op for a heap blob.
    void overlay(const std::vector<Range>& ranges) const {
#ifndef _MSC_VER
        if (fd_ < 0) return;
#ifdef _OPENMP
        if (omp_in_parallel())
            throw PSIEXCEPTION("REKS catalog blob " + path_ + ": overlay requested inside a parallel region");
#endif
        const uint64_t pg = static_cast<uint64_t>(::sysconf(_SC_PAGESIZE));
        std::vector<Range> want;
        want.reserve(ranges.size());
        for (const auto& [lo, end] : ranges) {
            const uint64_t hi = std::min<uint64_t>(end, n_);
            if (lo < hi) want.emplace_back(lo / pg * pg, (hi + pg - 1) / pg * pg);
        }
        std::sort(want.begin(), want.end());
        std::vector<Range> joined;
        for (const Range& w : want) {
            if (!joined.empty() && w.first < joined.back().second + kChunk)
                joined.back().second = std::max(joined.back().second, w.second);
            else
                joined.push_back(w);
        }
        std::vector<Range> fresh;
        uint64_t n_asked = 0;
        auto ov = overlaid_.begin();
        for (const auto& [lo, hi] : joined) {
            n_asked += hi - lo;
            while (ov != overlaid_.end() && ov->second <= lo) ++ov;
            uint64_t at = lo;
            for (auto q = ov; q != overlaid_.end() && q->first < hi; ++q) {
                if (q->first > at) fresh.emplace_back(at, q->first);
                at = std::max(at, q->second);
            }
            if (at < hi) fresh.emplace_back(at, hi);
        }
        uint64_t n_fresh = 0;
        for (const auto& [lo, hi] : fresh) n_fresh += hi - lo;
        g_catalog_io.bytes_again += static_cast<int64_t>(n_asked - n_fresh);
        if (fresh.empty()) return;

        const auto t0 = std::chrono::steady_clock::now();
        uint8_t* const p = const_cast<uint8_t*>(p_);
        for (const auto& [lo, hi] : fresh)
            if (::mmap(p + lo, hi - lo, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_FIXED,
                       -1, 0) == MAP_FAILED) {
                const int e = errno;
                restore_and_throw(fresh, "anonymous mmap of " + std::to_string(hi - lo) +
                                             " bytes at offset " + std::to_string(lo) + " failed (" +
                                             std::strerror(e) + ")");
            }
        if (const std::string why = pread_into(fresh, p, 0); !why.empty()) restore_and_throw(fresh, why);
        for (const auto& [lo, hi] : fresh)
            if (::mprotect(p + lo, hi - lo, PROT_READ) != 0) {
                const int e = errno;
                restore_and_throw(fresh, "mprotect at offset " + std::to_string(lo) + " failed (" +
                                             std::strerror(e) + ")");
            }

        overlaid_.insert(overlaid_.end(), fresh.begin(), fresh.end());
        std::sort(overlaid_.begin(), overlaid_.end());
        size_t w = 0;
        for (size_t i = 1; i < overlaid_.size(); ++i) {
            if (overlaid_[i].first <= overlaid_[w].second)
                overlaid_[w].second = std::max(overlaid_[w].second, overlaid_[i].second);
            else
                overlaid_[++w] = overlaid_[i];
        }
        overlaid_.resize(w + 1);
        g_catalog_io.bytes_new += static_cast<int64_t>(n_fresh);
        g_catalog_io.mappings  += static_cast<int64_t>(fresh.size());
        g_catalog_io.seconds +=
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
#endif
    }

    // Bytes [lo, min(hi, n_)) of the blob in a heap buffer followed by 8 zero bytes (the
    // varint decoders read 8 bytes past a region): parallel pread from the file, or a copy
    // of a heap blob. Called outside a parallel region.
    UninitVector<uint8_t> read(uint64_t lo, uint64_t hi) const {
        hi = std::min<uint64_t>(hi, n_);
        if (hi <= lo) hi = lo;
        UninitVector<uint8_t> buf(hi - lo + 8);
        std::fill_n(buf.data() + (hi - lo), 8, uint8_t{0});
        if (hi == lo) return buf;
#ifndef _MSC_VER
        if (fd_ >= 0) {
            if (const std::string why = pread_into({{lo, hi}}, buf.data(), lo); !why.empty())
                throw PSIEXCEPTION("REKS catalog blob " + path_ + ": " + why);
            return buf;
        }
#endif
        std::memcpy(buf.data(), p_ + lo, hi - lo);
        return buf;
    }

    const uint8_t* data() const { return p_; }
    size_t         size() const { return n_; }

  private:
#ifndef _MSC_VER
    // File bytes [a, b) of every range of rs into dst + (a - origin): chunks cut at
    // multiples of kChunk, one parallel pread loop over all of them, each chunk retried on
    // EINTR and continued on short reads. Returns why the first failing chunk failed, or "".
    std::string pread_into(const std::vector<Range>& rs, uint8_t* dst, uint64_t origin) const {
        std::vector<Range> chunks;
        for (const auto& [lo, hi] : rs)
            for (uint64_t a = lo; a < hi;) {
                const uint64_t b = std::min(hi, (a / kChunk + 1) * kChunk);
                chunks.emplace_back(a, b);
                a = b;
            }
        // err[c]: errno of chunk c's failed read, -1 when the file ends inside the chunk;
        // reached[c]: the file offset its reads got to.
        const long long n_chunks = static_cast<long long>(chunks.size());
        std::vector<int>      err(chunks.size(), 0);
        std::vector<uint64_t> reached(chunks.size(), 0);
#pragma omp parallel for schedule(dynamic, 1)
        for (long long c = 0; c < n_chunks; ++c) {
            uint64_t o = chunks[c].first;
            const uint64_t end = std::min<uint64_t>(chunks[c].second, n_);
            while (o < end) {
                const ssize_t r = ::pread(fd_, dst + (o - origin), end - o, static_cast<off_t>(o));
                if (r < 0 && errno == EINTR) continue;
                if (r <= 0) {
                    err[c] = r < 0 ? errno : -1;
                    break;
                }
                o += static_cast<uint64_t>(r);
            }
            reached[c] = o;
        }
        for (size_t c = 0; c < chunks.size(); ++c)
            if (err[c] != 0)
                return err[c] < 0 ? "the file is shorter than its mapping at offset " + std::to_string(reached[c])
                                  : "pread at offset " + std::to_string(reached[c]) + " failed (" +
                                        std::strerror(err[c]) + ")";
        return {};
    }

    // Maps every range of iv back from the file, then throws `why`. A range left unmapped
    // would leave pointers into the blob dangling, so a failed restore aborts.
    [[noreturn]] void restore_and_throw(const std::vector<Range>& iv, const std::string& why) const {
        uint8_t* const p = const_cast<uint8_t*>(p_);
        for (const auto& [lo, hi] : iv)
            if (::mmap(p + lo, hi - lo, PROT_READ, MAP_PRIVATE | MAP_FIXED, fd_, static_cast<off_t>(lo)) ==
                MAP_FAILED) {
                const int e = errno;
                std::fprintf(stderr,
                             "REKS catalog blob %s: %s; mapping offset %llu back from the file failed (%s)\n",
                             path_.c_str(), why.c_str(), static_cast<unsigned long long>(lo),
                             std::strerror(e));
                std::abort();
            }
        throw PSIEXCEPTION("REKS catalog blob " + path_ + ": " + why);
    }
#endif
};

CatalogIoTotals catalog_io_totals() { return g_catalog_io; }

namespace {

// A header field holding a section's absolute byte offset.
using SectionField = uint64_t CatalogData::*;
#define REKS_SECTION(field) &CatalogData::field
// Sections of the head record.
constexpr SectionField kHeadSections[] = {
    REKS_SECTION(label_table_off),        REKS_SECTION(off_microstates),
    REKS_SECTION(off_geminal_templates),  REKS_SECTION(off_geminal_orbitals),
    REKS_SECTION(off_doublet_templates),
    REKS_SECTION(off_config_dep),         REKS_SECTION(off_config_label),
    REKS_SECTION(off_config_definition),  REKS_SECTION(off_config_meta),
    REKS_SECTION(off_config_types),       REKS_SECTION(off_tile_palette),
    REKS_SECTION(off_pair_row_ptr),       REKS_SECTION(off_pair_key_j),
    REKS_SECTION(off_pair_key_j_row_off), REKS_SECTION(off_pair_shape_ref),
    REKS_SECTION(offb_pair_shape_ref),    REKS_SECTION(off_pair_stream_off),
    REKS_SECTION(offb_pair_stream_off),   REKS_SECTION(off_pair_shape),
    REKS_SECTION(off_pair_stream),        REKS_SECTION(off_factor),
    REKS_SECTION(off_factor_ref),         REKS_SECTION(offb_factor_ref),
    REKS_SECTION(off_factor_window),      REKS_SECTION(offb_factor_window),
    REKS_SECTION(off_threeorb_index),     REKS_SECTION(off_threeorb_value),
    REKS_SECTION(offb_threeorb_value),    REKS_SECTION(off_threeorb_selector),
    REKS_SECTION(off_fourorb_index),      REKS_SECTION(off_fourorb_value),
    REKS_SECTION(offb_fourorb_value),     REKS_SECTION(off_fourorb_selector),
    REKS_SECTION(off_msenergy_value),     REKS_SECTION(offb_msenergy_value),
    REKS_SECTION(off_overlap_value),      REKS_SECTION(offb_overlap_value),
    REKS_SECTION(off_diag_overlap_row_ptr), REKS_SECTION(off_diag_overlap_ref),
    REKS_SECTION(offb_diag_overlap_ref),  REKS_SECTION(off_weight_cell),
    REKS_SECTION(off_gamma_row_ptr),      REKS_SECTION(off_gamma_block),
    REKS_SECTION(offb_gamma_block),       REKS_SECTION(off_spin_gamma_row_ptr),
    REKS_SECTION(off_spin_gamma_block),   REKS_SECTION(offb_spin_gamma_block),
    REKS_SECTION(off_shared_det_row_ptr), REKS_SECTION(off_shared_det_holder),
    REKS_SECTION(off_shared_det_term),    REKS_SECTION(off_fon_value),
    REKS_SECTION(off_fon_value_ref),      REKS_SECTION(off_diag_factor_ref),
    REKS_SECTION(offb_diag_factor_ref),   REKS_SECTION(off_cell_index),
    REKS_SECTION(off_cell_window),        REKS_SECTION(offb_cell_window),
    REKS_SECTION(off_cell_ref),           REKS_SECTION(offb_cell_ref),
    REKS_SECTION(off_coeff_palette),      REKS_SECTION(off_term_window),
    REKS_SECTION(offb_term_window),       REKS_SECTION(off_term_ref),
    REKS_SECTION(offb_term_ref),          REKS_SECTION(off_sectors),
};
// Sections of the dressing record (all offsets 0 when it is absent).
constexpr SectionField kDressSections[] = {
    REKS_SECTION(off_dress_q_ms),              REKS_SECTION(off_dress_block),
    REKS_SECTION(off_dress_hq_row_ptr),        REKS_SECTION(off_dress_hq_key_j),
    REKS_SECTION(off_dress_hq_key_j_row_off),  REKS_SECTION(off_dress_hq_shape_ref),
    REKS_SECTION(offb_dress_hq_shape_ref),     REKS_SECTION(off_dress_hq_stream_off),
    REKS_SECTION(offb_dress_hq_stream_off),    REKS_SECTION(off_dress_hq_shape),
    REKS_SECTION(off_dress_hq_stream),         REKS_SECTION(off_dress_deps_microstate),
    REKS_SECTION(off_dress_deps_tile),         REKS_SECTION(off_dress_c_row_ptr),
    REKS_SECTION(off_dress_c_entry),           REKS_SECTION(offb_dress_c_entry),
    REKS_SECTION(off_dress_factor),            REKS_SECTION(off_dress_factor_ref),
    REKS_SECTION(offb_dress_factor_ref),       REKS_SECTION(off_dress_factor_window),
    REKS_SECTION(offb_dress_factor_window),    REKS_SECTION(off_dress_threeorb_index),
    REKS_SECTION(off_dress_threeorb_value),    REKS_SECTION(offb_dress_threeorb_value),
    REKS_SECTION(off_dress_threeorb_selector), REKS_SECTION(off_dress_fourorb_index),
    REKS_SECTION(off_dress_fourorb_value),     REKS_SECTION(offb_dress_fourorb_value),
    REKS_SECTION(off_dress_fourorb_selector),  REKS_SECTION(off_dress_msenergy_value),
    REKS_SECTION(offb_dress_msenergy_value),   REKS_SECTION(off_dress_fon_value),
    REKS_SECTION(off_dress_fon_value_ref),     REKS_SECTION(off_dress_coeff_palette),
};
#undef REKS_SECTION
constexpr std::span<const SectionField> kSectionTables[] = {kHeadSections, kDressSections};

// End of the section at `off`: the next nonzero section offset of the header past it,
// else the file end n.
uint64_t section_end(const CatalogData& h, uint64_t off, uint64_t n) {
    uint64_t end = n;
    for (std::span<const SectionField> table : kSectionTables)
        for (SectionField s : table)
            if (h.*s > off) end = std::min(end, h.*s);
    return end;
}

}  // namespace

void CatalogFile::prefetch(Need need, int file_sector, std::span<const int> file_K) const {
    const CatalogData& h = hdr;
    std::vector<std::pair<uint64_t, uint64_t>> r;
    // Bytes [lo, hi) of the section at off; nothing for an empty pool.
    auto bytes = [&](uint64_t off, uint64_t lo, uint64_t hi) {
        if (off != 0 && hi > lo) r.emplace_back(off + lo, off + hi);
    };
    // The whole section at off.
    auto whole = [&](uint64_t off) {
        if (off != 0) r.emplace_back(off, section_end(h, off, blob->size()));
    };
    // Entries [lo, hi) of a plain array of T.
    auto items = [&](uint64_t off, size_t size_T, int64_t lo, int64_t hi) {
        bytes(off, static_cast<uint64_t>(lo) * size_T, static_cast<uint64_t>(hi) * size_T);
    };
    // FOR rows [lo, hi): records off + r * stride, and the kb int64 bases of every
    // REKS_FOR_BLOCK rows they fall in.
    auto for_rows = [&](const ForPool& p, int64_t lo, int64_t hi) {
        if (p.empty() || hi <= lo) return;
        const uint64_t off = static_cast<uint64_t>(p.rec - base);
        const uint64_t stride = static_cast<uint64_t>(p.stride);
        r.emplace_back(off + static_cast<uint64_t>(lo) * stride, off + static_cast<uint64_t>(hi) * stride);
        // The first based field holds slot 0: base[j] is the start of the bases, bstride[j] = kb.
        for (int j = 0; j < p.k; ++j) {
            if (p.bstride[j] == 0) continue;
            const uint64_t offb = static_cast<uint64_t>(reinterpret_cast<const uint8_t*>(p.base[j]) - base);
            const uint64_t kb = static_cast<uint64_t>(p.bstride[j]);
            r.emplace_back(offb + static_cast<uint64_t>(lo >> kForShift) * kb * 8,
                           offb + static_cast<uint64_t>(((hi - 1) >> kForShift) + 1) * kb * 8);
            return;
        }
    };
    // CSR row pointer entries [k0, k1] of runs [k0, k1).
    auto row_ptr = [&](uint64_t off, int64_t k0, int64_t k1) { items(off, sizeof(int64_t), k0, k1 + 1); };

    // Maximal runs [k0, k1) of consecutive configs, and whether one fills the sector block.
    std::vector<std::pair<int64_t, int64_t>> runs;
    for (int K : file_K) {
        if (!runs.empty() && K <= runs.back().second)
            runs.back().second = std::max<int64_t>(runs.back().second, K + 1);
        else
            runs.emplace_back(K, K + 1);
    }
    const SectorEntry* se = sectors();
    auto fills = [&]() {
        const int64_t cs = se[file_sector].config_start;
        const int64_t ce = cs + se[file_sector].config_count;
        return std::any_of(runs.begin(), runs.end(),
                           [&](const auto& k) { return k.first <= cs && k.second >= ce; });
    };

    switch (need) {
        case Need::load:
            items(h.off_threeorb_index, sizeof(coupling::ThreeOrbIndex), 0, h.n_threeorb_index);
            items(h.off_cell_index, sizeof(CellIndex), 0, h.n_cell_index);
            items(h.off_tile_palette, sizeof(Tile), 0, h.n_tile_palette);
            row_ptr(h.off_diag_overlap_row_ptr, 0, h.n_configs);
            row_ptr(h.off_spin_gamma_row_ptr, 0, h.n_configs);
            break;
        case Need::weights: {
            const int64_t* rp = diag_overlap_row_ptr();
            for (const auto& [k0, k1] : runs) {
                items(h.off_weight_cell, sizeof(WeightCell), k0, k1);
                items(h.off_config_meta, sizeof(ConfigMeta), k0, k1);
                row_ptr(h.off_diag_overlap_row_ptr, k0, k1);
                if (rp != nullptr)
                    for_rows(diag_overlap_ref(), rp[k0], rp[k1]);
            }
            if (fills())
                for (uint64_t off : {h.off_cell_window, h.offb_cell_window, h.off_cell_ref, h.offb_cell_ref,
                                     h.off_term_window, h.offb_term_window, h.off_term_ref, h.offb_term_ref,
                                     h.off_diag_factor_ref, h.offb_diag_factor_ref, h.off_factor,
                                     h.off_coeff_palette, h.off_fon_value, h.off_fon_value_ref})
                    whole(off);
            break;
        }
        case Need::pairs: {
            const int64_t* rp = pair_row_ptr();
            const int64_t* ko = pair_key_j_row_off();
            if (rp == nullptr) break;
            const ForPool so = pair_stream_off();
            const uint64_t s_lo = h.off_pair_stream, s_hi = h.off_pair_stream + h.pair_stream_bytes;
            for (const auto& [k0, k1] : runs) {
                row_ptr(h.off_pair_row_ptr, k0, k1);
                row_ptr(h.off_pair_key_j_row_off, k0, k1);
                if (ko != nullptr)
                    bytes(h.off_pair_key_j, static_cast<uint64_t>(ko[k0]), static_cast<uint64_t>(ko[k1]));
                const int64_t p0 = rp[k0], p1 = rp[k1];
                if (p1 <= p0) continue;
                for_rows(pair_shape_ref(), p0, p1);
                for_rows(so, p0, p1);
                if (so.empty() || h.off_pair_stream == 0) continue;
                // The rows' varint blocks, and the 8 bytes past the last that fresh-lag reads touch.
                uint64_t lo = static_cast<uint64_t>(so[p0]);
                uint64_t hi = p1 == h.n_pairs ? s_hi : static_cast<uint64_t>(so[p1]);
                if (hi < lo || lo < s_lo || hi > s_hi) lo = s_lo, hi = s_hi;
                r.emplace_back(lo, hi + 8);
            }
            break;
        }
        case Need::couplings: {
            if (!fills()) break;
            const bool last = file_sector + 1 >= h.n_sectors;
            const SectorEntry& b = se[file_sector];
            const SectorEntry* nx = last ? nullptr : &se[file_sector + 1];
            auto band = [&](uint64_t SectorEntry::*base_P, int64_t n_P) {
                return std::pair<int64_t, int64_t>{static_cast<int64_t>(b.*base_P),
                                                   last ? n_P : static_cast<int64_t>(nx->*base_P)};
            };
            auto value_rows = [&](uint64_t off, uint64_t offb, int64_t based, int64_t w0, int64_t w1,
                                  uint64_t SectorEntry::*base_P, int64_t n_P) {
                const auto [lo, hi] = band(base_P, n_P);
                for_rows(for_pool(off, offb, based, {w0, w1}), lo, hi);
            };
            value_rows(h.off_msenergy_value, h.offb_msenergy_value, h.based_msenergy_value,
                       h.w_msenergy_value_window, h.w_msenergy_value_coeff, &SectorEntry::base_msenergy_value,
                       h.n_msenergy_value);
            value_rows(h.off_threeorb_value, h.offb_threeorb_value, h.based_threeorb_value,
                       h.w_threeorb_value_window, h.w_threeorb_value_coeff, &SectorEntry::base_threeorb_value,
                       h.n_threeorb_value);
            value_rows(h.off_fourorb_value, h.offb_fourorb_value, h.based_fourorb_value,
                       h.w_fourorb_value_window, h.w_fourorb_value_coeff, &SectorEntry::base_fourorb_value,
                       h.n_fourorb_value);
            value_rows(h.off_overlap_value, h.offb_overlap_value, h.based_overlap_value,
                       h.w_overlap_value_window, h.w_overlap_value_coeff, &SectorEntry::base_overlap_value,
                       h.n_overlap_value);
            {
                const auto [lo, hi] = band(&SectorEntry::base_threeorb_index, h.n_threeorb_index);
                items(h.off_threeorb_index, sizeof(coupling::ThreeOrbIndex), lo, hi);
            }
            {
                const auto [lo, hi] = band(&SectorEntry::base_fourorb_index, h.n_fourorb_index);
                items(h.off_fourorb_index, sizeof(coupling::FourOrbIndex), lo, hi);
            }
            // factor_window boundaries [base, end] of the sector's windows; factor_ref rows from
            // the sector's base to the next one's, the last sector's to the last boundary.
            const ForPool fw = factor_window();
            const auto [w_lo, w_hi] = band(&SectorEntry::base_factor_window, h.n_factor_window);
            for_rows(fw, w_lo, w_hi + 1);
            const int64_t f_hi = !last ? static_cast<int64_t>(nx->base_factor_ref)
                                       : fw.empty() ? 0 : fw[h.n_factor_window];
            for_rows(factor_ref(), static_cast<int64_t>(b.base_factor_ref), f_hi);
            break;
        }
        case Need::gamma:
        case Need::spin_gamma: {
            const bool spin = need == Need::spin_gamma;
            const GammaBlocks g = spin ? spin_gamma_blocks() : gamma_blocks();
            if (g.empty()) break;
            const uint64_t off_rp = spin ? h.off_spin_gamma_row_ptr : h.off_gamma_row_ptr;
            for (const auto& [k0, k1] : runs) {
                row_ptr(off_rp, k0, k1);
                for_rows(g.pool, g.row_ptr[k0], g.row_ptr[k1]);
            }
            break;
        }
        case Need::shared_dets:
            for (uint64_t off : {h.off_shared_det_row_ptr, h.off_shared_det_holder, h.off_shared_det_term,
                                 h.off_factor_window, h.offb_factor_window, h.off_factor_ref,
                                 h.offb_factor_ref})
                whole(off);
            break;
        case Need::dress: {
            // The stream's section runs to the next section or the file end, so it holds the 8 bytes past it.
            for (SectionField s : kDressSections) whole(h.*s);
            const size_t ms_stride = microstate_stride(&h);
            bytes(h.off_microstates, static_cast<uint64_t>(h.n_microstates) * ms_stride,
                  static_cast<uint64_t>(n_file_microstates) * ms_stride);
            items(h.off_tile_palette, sizeof(Tile), h.n_tile_palette, n_file_tiles);
            break;
        }
    }
    blob->overlay(r);
}

UninitVector<uint8_t> CatalogFile::read_bytes(uint64_t lo, uint64_t hi) const {
    return blob->read(lo, hi);
}

namespace {

// One spin string of a microstate record into its fixed-width occupation array; the
// tail up to kMaxActiveOrb stays zero.
void copy_occupations(std::array<int8_t, kMaxActiveOrb>& dst, const uint8_t* src, int n) {
    for (int k = 0; k < n; ++k) dst[k] = static_cast<int8_t>(src[k]);
}

// Widen the n records of a pair-shape palette at `shapes` into fixed-layout PairShapes.
// One count per pair window in pair-window order -- damped, the microstate count, one
// geminal count per generation, the tile count, the four value-channel counts -- then one
// mode per window in the same order.
std::vector<coupling::PairShape> widen_pair_shapes(const CatalogFile& e, const uint8_t* shapes, int64_t n) {
    const CatalogData* h = &e.hdr;
    const int n_gen = static_cast<int>(h->n_generations);
    const size_t shape_stride = pair_shape_stride(h);
    std::vector<coupling::PairShape> out(static_cast<size_t>(n), coupling::PairShape{});
    const int n_win = 6 + n_gen;   // windows past damped: microstate, n_gen geminals, tile, four values
    for (long long s = 0; s < n; ++s) {
        int row[13 + 2 * kMaxGen];
        std::memcpy(row, shapes + s * shape_stride, shape_stride);
        // Modes: 0 .. kWindowSlotStride * kWindowSlots for every window but msenergy_ref
        // (window 2 + n_gen), whose modes run 0 .. kWindowSlots.
        const int* mode = row + 1 + n_win;
        for (int k = 0; k < n_win; ++k) {
            const int top = k == 2 + n_gen ? coupling::kMsCopy + coupling::kWindowSlots - 1
                                           : coupling::kWindowShift +
                                                 coupling::kWindowSlotStride * (coupling::kWindowSlots - 1);
            if (mode[k] < 0 || mode[k] > top)
                throw PSIEXCEPTION("REKS catalog blob " + e.path + ": pair shape " + std::to_string(s) +
                                   " carries window mode " + std::to_string(mode[k]));
        }
        // Widen the blob's n_gen geminal counts and modes to kMaxGen; the tail reads as
        // empty, own windows.
        coupling::PairShape& ps = out[s];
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
        ps.n_fourorb_ref  = row[5 + n_gen];
        ps.n_overlap_ref  = row[6 + n_gen];
        for (int c = 0; c < coupling::kValueKinds; ++c)
            ps.value_mode[c] = static_cast<int8_t>(mode[2 + n_gen + c]);
    }
    return out;
}

// Widen the three variable-stride pools into the fixed-layout records the runtime
// indexes. The blob carries n_active_orbitals occupations per spin string and one
// window slot per FON generation it declares; the tail up to kMaxActiveOrb / kMaxGen
// stays zero, which reads as an empty window everywhere it is looped over. The
// microstates are the file's extent (head, and the dressing tail of a dressed file); a
// dressed file's dress_hq shape palette is widened as the pair shapes.
void decode_records(CatalogFile& e) {
    const uint8_t*     base = e.base;
    const CatalogData* h    = &e.hdr;
    const int n_orb = static_cast<int>(h->n_active_orbitals);
    const int n_gen = static_cast<int>(h->n_generations);
    const size_t ms_stride = microstate_stride(h);
    const size_t dd_stride = config_dep_stride(h);

    e.microstates.assign(e.n_file_microstates, Microstate{});
    for (long long i = 0; i < e.n_file_microstates; ++i) {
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

    e.pair_shape = widen_pair_shapes(e, h->n_pair_shape > 0 ? base + h->off_pair_shape : nullptr, h->n_pair_shape);
    if (e.dressed)
        e.dress_shape = widen_pair_shapes(e, h->n_dress_hq_shape > 0 ? base + h->off_dress_hq_shape : nullptr,
                                          h->n_dress_hq_shape);
}

// Every non-empty FOR pool must have offset widths ForPool reads and a based mask over
// its k fields, with a bases region exactly when the mask is not zero; an empty pool
// has mask 0.
void validate_for_pools(const CatalogData* h, const std::string& path) {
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
        {"msenergy_value", h->off_msenergy_value, h->offb_msenergy_value,
         h->based_msenergy_value, 2, {h->w_msenergy_value_window, h->w_msenergy_value_coeff}},
        {"overlap_value", h->off_overlap_value, h->offb_overlap_value, h->based_overlap_value,
         2, {h->w_overlap_value_window, h->w_overlap_value_coeff}},
        {"diag_overlap_ref", h->off_diag_overlap_ref, h->offb_diag_overlap_ref,
         h->based_diag_overlap_ref, 1, {h->w_diag_overlap_ref}},
        {"gamma_block", h->off_gamma_block, h->offb_gamma_block, h->based_gamma_block, 3,
         {h->w_gamma_block_cell_off, h->w_gamma_block_key_j, h->w_gamma_block_cell_n}},
        {"spin_gamma_block", h->off_spin_gamma_block, h->offb_spin_gamma_block,
         h->based_spin_gamma_block, 3,
         {h->w_spin_gamma_block_cell_off, h->w_spin_gamma_block_key_j,
          h->w_spin_gamma_block_cell_n}},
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
        const std::string name = "REKS catalog blob " + path + ": FOR pool " + p.name;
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
// Rows [0, hi) land in x[k]. With `to_end` the tokens of rows hi .. rows - 1 are parsed
// and dropped, so `off` advances past the column; without, it stops at the token holding
// row hi - 1.
template <class T>
void decode_lz_column(const uint8_t* data, uint64_t& off_io, long long rows, bool shift,
                      long long hi, bool to_end, T* x) {
    // A local offset: off_io may alias the int64 stores into x.
    uint64_t off = off_io;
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
                x[k] = static_cast<T>(last);
            }
            for (; k < stop; ++k) varint_skip(data, off);
            continue;
        }
        const long long stop = k + static_cast<long long>((token - 1) / 2) + kLzMinMatch;
        const ptrdiff_t back = static_cast<ptrdiff_t>(varint_read_u(data, off)) + 1;
        const T         c    = shift ? static_cast<T>(varint_read(data, off)) : T{0};
        const long long kept = std::min(stop, hi);
        for (T* p = x + k; k < kept; ++k, ++p) *p = p[-back] + c;
        last = x[kept - 1];
        k = stop;
    }
    if (!to_end) {
        off_io = off;
        return;
    }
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
    off_io = off;
}

// A selector region's band [lo, hi) of one lz_rows column of `rows` rows starting at
// byte `off` (`shift`: the shift-coded value column) into out[k - lo]: in place for a
// band from row 0, else through a column of hi rows, since a match may reach any
// earlier row. Returns the byte the parse stopped at.
template <class T>
uint64_t decode_selector_column(const uint8_t* base, uint64_t off, long long rows, bool shift,
                                long long lo, long long hi,
                                UninitVector<T>& out) {
    if (lo == 0) {
        out.resize(static_cast<size_t>(hi));
        decode_lz_column(base, off, rows, shift, hi, false, out.data());
        return off;
    }
    UninitVector<T> col(static_cast<size_t>(hi));
    decode_lz_column(base, off, rows, shift, hi, false, col.data());
    out.assign(col.begin() + lo, col.end());
    return off;
}

// One selector region of a blob: `rows` rows of the index column at `off`, the value column at `value_off`,
// `bytes` bytes in all; rows [lo, hi) are decoded. Index ids lie in [0, n_index), value ids in [0, n_value).
struct SelectorRegion {
    long long rows, lo, hi;
    uint64_t  off, value_off;
    int64_t   bytes, n_index, n_value;
};

// Rows [lo, hi) of the threeorb and fourorb selector regions.
SelectorPacks decode_packs(const CatalogFile& f, const SelectorRegion& three, const SelectorRegion& four) {
    // Each region holds the index column, then the value column at the offset found at
    // load; it is decoded from a heap copy (src), offsets relative to the region start.
    struct Region {
        long long rows, lo, hi;       // column length; decoded rows [lo, hi)
        uint64_t  off, voff, stop;    // index / value column offsets; region end per header
        SelectorColumns* out;
        uint64_t  end;                // value column end as decoded
        int       n_index;
        UninitVector<uint8_t> src;
    };
    // An index column is held in uint16 when n_index fits it, a value column in int64 only
    // when n_value exceeds uint32.
    SelectorPacks p;
    constexpr int64_t kNarrowMax = int64_t{std::numeric_limits<uint16_t>::max()} + 1;
    constexpr int64_t kWideMin   = int64_t{std::numeric_limits<uint32_t>::max()} + 1;
    p.threeorb.narrow = three.n_index <= kNarrowMax;
    p.fourorb.narrow  = four.n_index <= kNarrowMax;
    p.threeorb.wide   = three.n_value >= kWideMin;
    p.fourorb.wide    = four.n_value >= kWideMin;
    const uint64_t b3 = static_cast<uint64_t>(std::max<int64_t>(three.bytes, 0));
    const uint64_t b4 = static_cast<uint64_t>(std::max<int64_t>(four.bytes, 0));
    Region reg[2] = {
        {three.rows, three.lo, three.hi, 0, three.value_off - three.off, b3, &p.threeorb, 0, 0, {}},
        {four.rows, four.lo, four.hi, 0, four.value_off - four.off, b4, &p.fourorb, 0, 0, {}}};
    auto active = [](const Region& g) { return g.rows > 0 && g.hi > g.lo; };
    if (active(reg[0])) reg[0].src = f.read_bytes(three.off, three.off + b3);
    if (active(reg[1])) reg[1].src = f.read_bytes(four.off, four.off + b4);
    // Task t: region t/2; even t decodes the index column and sets n_index = 1 + max id,
    // odd t decodes the value column.
#pragma omp parallel for schedule(static, 1)
    for (int t = 0; t < 4; ++t) {
        Region& g = reg[t / 2];
        if (!active(g)) continue;
        if (t % 2 == 0) {
            // Local accumulator: the int member g.n_index may alias the int column and
            // would force a store per row.
            auto index_max = [&](auto& col) {
                decode_selector_column(g.src.data(), g.off, g.rows, false, g.lo, g.hi, col);
                int m = 0;
                for (int id : col) m = std::max(m, id + 1);
                return m;
            };
            g.n_index = g.out->narrow ? index_max(g.out->index16) : index_max(g.out->index32);
        } else {
            g.end = g.out->wide
                        ? decode_selector_column(g.src.data(), g.voff, g.rows, true, g.lo, g.hi, g.out->value64)
                        : decode_selector_column(g.src.data(), g.voff, g.rows, true, g.lo, g.hi, g.out->value32);
        }
    }
    // A value column decoded to its last row ends where the header says the region does.
    for (const Region& g : reg)
        if (active(g) && g.hi == g.rows && g.end != g.stop)
            throw PSIEXCEPTION("REKS catalog blob " + f.path + ": a selector region decodes to a "
                               "length off its header byte count");
    p.n_threeorb_index = reg[0].n_index;
    p.n_fourorb_index  = reg[1].n_index;
    return p;
}

}  // namespace

SelectorPacks decode_selector_packs(const Catalog& cat) {
    const CatalogFile& f    = cat.file();
    const CatalogData* h    = &f.hdr;
    const SectorEntry* se   = f.sectors();
    const int b = cat.file_sector();
    const bool last = b + 1 >= h->n_sectors;

    // Sectors ascend, so the bound sector's rows run from its origin to the next
    // sector's origin, or to the column's end for the last sector.
    const long long threeorb_lo = static_cast<long long>(se[b].base_threeorb_selector);
    const long long threeorb_hi = last ? h->n_threeorb_selector
                                       : static_cast<long long>(se[b + 1].base_threeorb_selector);
    const long long fourorb_lo  = static_cast<long long>(se[b].base_fourorb_selector);
    const long long fourorb_hi  = last ? h->n_fourorb_selector
                                       : static_cast<long long>(se[b + 1].base_fourorb_selector);
    return decode_packs(f,
                        {h->n_threeorb_selector, threeorb_lo, threeorb_hi, h->off_threeorb_selector,
                         f.threeorb_value_off, h->threeorb_selector_bytes, h->n_threeorb_index,
                         h->n_threeorb_value},
                        {h->n_fourorb_selector, fourorb_lo, fourorb_hi, h->off_fourorb_selector,
                         f.fourorb_value_off, h->fourorb_selector_bytes, h->n_fourorb_index, h->n_fourorb_value});
}

SelectorPacks decode_dress_selector_packs(const CatalogFile& f) {
    const CatalogData* h = &f.hdr;
    return decode_packs(f,
                        {h->n_dress_threeorb_selector, 0, h->n_dress_threeorb_selector,
                         h->off_dress_threeorb_selector, f.dress_threeorb_value_off,
                         h->dress_threeorb_selector_bytes, h->n_dress_threeorb_index, h->n_dress_threeorb_value},
                        {h->n_dress_fourorb_selector, 0, h->n_dress_fourorb_selector, h->off_dress_fourorb_selector,
                         f.dress_fourorb_value_off, h->dress_fourorb_selector_bytes, h->n_dress_fourorb_index,
                         h->n_dress_fourorb_value});
}

std::vector<double> threeorb_values(const coupling::CouplingPools& cp, const SelectorPacks& packs,
                                    const int* fock_act_row, const std::vector<double>& fock_act,
                                    int n_active) {
    const int n_rows = packs.n_threeorb_index;
    std::vector<double> x(static_cast<size_t>(n_rows), std::numeric_limits<double>::quiet_NaN());
    for (int r = 0; r < n_rows; ++r) {
        const coupling::ThreeOrbIndex& ip = cp.threeorb_index[r];
        const int row1 = fock_act_row[ip.microstate1];
        const int row2 = fock_act_row[ip.microstate2];
        if (row1 < 0 || row2 < 0) continue;
        x[r] = 0.5 * (coupling::active_fock(fock_act, row1, n_active, ip.spin1, ip.p, ip.q)
                      + coupling::active_fock(fock_act, row2, n_active, ip.spin2, ip.p, ip.q));
    }
    return x;
}

namespace {

// The SI pair section of the catalog's bound file, rows and partners in run K.
PairSection si_pair_section(const Catalog& cat) {
    const CatalogFile& f = cat.file();
    PairSection s;
    s.base          = f.base;
    s.row_ptr       = f.pair_row_ptr();
    s.key_j_bytes   = f.pair_key_j_stream();
    s.key_j_row_off = f.pair_key_j_row_off();
    s.shape_ref     = f.pair_shape_ref();
    s.stream_off    = f.pair_stream_off();
    s.shapes        = f.pair_shapes();
    s.n_gen         = static_cast<int>(f.hdr.n_generations);
    s.row_shift     = cat.k_shift();
    s.key_shift     = cat.k_shift();
    return s;
}

}  // namespace

PairSection dress_hq_section(const CatalogFile& f) {
    const CatalogData& h = f.hdr;
    PairSection s;
    s.base          = f.base;
    s.row_ptr       = f.pool<int64_t>(h.off_dress_hq_row_ptr);
    s.key_j_bytes   = f.pool<uint8_t>(h.off_dress_hq_key_j);
    s.key_j_row_off = f.pool<int64_t>(h.off_dress_hq_key_j_row_off);
    s.shape_ref     = f.for_pool(h.off_dress_hq_shape_ref, h.offb_dress_hq_shape_ref, h.based_dress_hq_shape_ref,
                                 {h.w_dress_hq_shape_ref});
    s.stream_off    = f.for_pool(h.off_dress_hq_stream_off, h.offb_dress_hq_stream_off,
                                 h.based_dress_hq_stream_off, {h.w_dress_hq_stream_off});
    s.shapes        = f.dress_shape.empty() ? nullptr : f.dress_shape.data();
    s.n_gen         = static_cast<int>(h.n_generations);
    return s;
}

PairRowCursor::PairRowCursor(const Catalog& cat, unsigned what) : PairRowCursor(si_pair_section(cat), what) {}

PairRowCursor::PairRowCursor(const PairSection& sec, unsigned what)
    : base_(sec.base),
      row_ptr_(sec.row_ptr),
      key_j_bytes_(sec.key_j_bytes),
      key_j_row_off_(sec.key_j_row_off),
      shape_ref_(sec.shape_ref),
      stream_off_(sec.stream_off),
      shapes_(sec.shapes),
      what_(what),
      n_gen_(sec.n_gen),
      row_shift_(sec.row_shift),
      key_shift_(sec.key_shift) {}

void PairRowCursor::seek_row(int row) {
    // A blob without pairs has no row pointer: every row is empty.
    const int k = row - row_shift_;
    p_   = row_ptr_ != nullptr ? row_ptr_[k] : 0;
    end_ = row_ptr_ != nullptr ? row_ptr_[k + 1] : 0;
    row_p0_    = p_;
    key_j_off_ = key_j_row_off_ != nullptr ? static_cast<uint64_t>(key_j_row_off_[k]) : 0;
    --p_;
    for (auto& r : dep_ring_) r.slots = WindowRing<int>::kEmpty;
    for (auto& r : val_ring_) r.slots = WindowRing<int64_t>::kEmpty;
    fresh_.fill(FreshLagState{});
}

bool PairRowCursor::next() {
    if (++p_ >= end_) return false;
    // K_j: the row's first plus key_shift_, each further one the one before plus its step
    // plus 1, so the chain runs in the cursor's partner numbering.
    const uint64_t step = varint_read_u(key_j_bytes_, key_j_off_);
    key_j_ = static_cast<int>(p_ == row_p0_ ? step + key_shift_ : key_j_ + step + 1);
    sh_    = shapes_ + shape_ref_[p_];
    if ((what_ & (kDeps | kValues)) == 0) return true;

    using namespace coupling;
    const PairShape& sh = *sh_;
    uint64_t off = static_cast<uint64_t>(stream_off_[p_]);
    // The block opens with the byte length of its dependency windows; the value windows
    // follow them. Window order and codecs are reks_layout.json pair_windows': the
    // dependency windows and overlap_ref delta-coded (lag 1), msenergy_ref lag-2 delta
    // over its interleaved (L, value id) ints, threeorb/fourorb_ref svb_fresh_lag.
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
        values_.fourorb_ref  = val(Fresh{}, 2, sh.n_fourorb_ref);
        values_.overlap_ref  = val(Delta{}, 3, sh.n_overlap_ref);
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

// fon_array_name with the trailing "FON" replaced by "ROOT SIGNS".
std::string root_sign_array_name(int gen) {
    std::string name = fon_array_name(gen);
    return name.replace(name.size() - 3, 3, "ROOT SIGNS");
}

std::string fon_channel_name(int gen, int run_sector, int scheme, bool hole) {
    std::string s(1, hole && gen == 0 ? 'h' : generation_letter(gen));
    if (scheme >= 0) s += std::to_string(scheme);
    // run_sector 0 adds no suffix: single-sector display stays byte-stable.
    if (run_sector > 0) s += "t" + std::to_string(run_sector);
    return s;
}

namespace {

// Largest file the loader copies to the heap to pad its varint regions; a larger file
// must leave the 8 bytes itself.
constexpr size_t kPadMaxBytes = size_t{1} << 26;

// Maps, validates and decodes the catalog file at `path` of the (N, M) active space.
// dress: the dressing record and tails are read when the file has them.
CatalogFile load_file(const std::filesystem::path& path, int N, int M, bool dress) {
    CatalogFile f;
    f.path = path.string();
    const std::string what = "REKS catalog blob " + f.path + ": ";
    auto blob = std::make_shared<MappedBlob>();
    blob->map(f.path);

    validate_preamble(blob->data(), blob->size(), f.path);
    std::memcpy(&f.hdr, blob->data() + kPreambleSize, sizeof(CatalogData));
    const CatalogData& h = f.hdr;
    f.dressed           = dress && h.dress_present != 0;
    f.n_file_microstates = h.n_microstates + (f.dressed ? h.n_dress_ms : 0);
    f.n_file_tiles       = h.n_tile_palette + (f.dressed ? h.n_dress_tile : 0);
    // The filename is the only binding of bytes to (N,M); cross-check the active-space
    // identity against the header.
    if (h.n_electrons != N)
        throw PSIEXCEPTION("REKS catalog blob: electron-count mismatch for " + f.path +
                           " (header n_electrons=" + std::to_string(h.n_electrons) +
                           ", requested N=" + std::to_string(N) + ")");
    if (h.n_active_orbitals != M)
        throw PSIEXCEPTION("REKS catalog blob: active-space mismatch for " + f.path +
                           " (header n_active_orbitals=" + std::to_string(h.n_active_orbitals) +
                           ", requested M=" + std::to_string(M) + ")");
    // decode_records widens into fixed [kMaxGen] / [kMaxActiveOrb] arrays.
    if (h.n_generations > kMaxGen) throw PSIEXCEPTION(what + "n_generations exceeds kMaxGen");
    if (h.n_active_orbitals > kMaxActiveOrb)
        throw PSIEXCEPTION(what + "n_active_orbitals exceeds kMaxActiveOrb");
    // Selector index ids are held as uint16 or int and read as int (SelectorColumns::index_at).
    if (std::max(h.n_threeorb_index, h.n_fourorb_index) > std::numeric_limits<int>::max())
        throw PSIEXCEPTION(what + "an index pool exceeds the int range of selector index ids");
    validate_for_pools(&h, f.path);
    // Fresh-lag tokens are read as 8-byte words: 8 readable bytes must follow the pair
    // stream (and the dress_hq stream of a dressed file). A small file whose stream ends closer
    // to its end is held as a heap copy padded with 8 zero bytes. The selector regions are
    // decoded from padded heap copies (read_bytes).
    auto region_end = [](uint64_t off, int64_t bytes) { return bytes > 0 ? off + static_cast<uint64_t>(bytes) : 0; };
    const uint64_t stream_end = std::max(
        region_end(h.off_pair_stream, static_cast<int64_t>(h.pair_stream_bytes)),
        f.dressed ? region_end(h.off_dress_hq_stream, static_cast<int64_t>(h.dress_hq_stream_bytes)) : 0);
    const uint64_t end = std::max({stream_end, region_end(h.off_threeorb_selector, h.threeorb_selector_bytes),
                                   region_end(h.off_fourorb_selector, h.fourorb_selector_bytes)});
    if (end > blob->size()) throw PSIEXCEPTION(what + "a varint region runs past the blob end");
    if (stream_end + 8 > blob->size()) {
        if (blob->size() > kPadMaxBytes)
            throw PSIEXCEPTION(what + "the pair stream ends within 8 bytes of the file end; a file "
                               "of " + std::to_string(blob->size()) + " bytes is not copied to pad it");
        std::vector<uint8_t> padded(blob->size() + 8, 0);
        std::memcpy(padded.data(), blob->data(), blob->size());
        blob->hold(std::move(padded));
    }
    f.base = blob->data();
    f.blob = std::move(blob);
    f.prefetch(CatalogFile::Need::load, 0);
    // Each selector value column starts past its region's index column; the index column
    // is parsed from a heap copy of the region, offsets relative to its start.
    auto value_column_off = [&](uint64_t region, int64_t bytes, long long rows) {
        const auto buf = f.read_bytes(region, region + static_cast<uint64_t>(std::max<int64_t>(bytes, 0)));
        uint64_t off = 0;
        decode_lz_column<int>(buf.data(), off, rows, false, 0, true, nullptr);
        return region + off;
    };
    if (h.n_threeorb_selector > 0)
        f.threeorb_value_off =
            value_column_off(h.off_threeorb_selector, h.threeorb_selector_bytes, h.n_threeorb_selector);
    if (h.n_fourorb_selector > 0)
        f.fourorb_value_off =
            value_column_off(h.off_fourorb_selector, h.fourorb_selector_bytes, h.n_fourorb_selector);
    if (f.dressed) {
        f.prefetch(CatalogFile::Need::dress, 0);
        if (h.n_dress_threeorb_selector > 0)
            f.dress_threeorb_value_off = value_column_off(
                h.off_dress_threeorb_selector, h.dress_threeorb_selector_bytes, h.n_dress_threeorb_selector);
        if (h.n_dress_fourorb_selector > 0)
            f.dress_fourorb_value_off = value_column_off(
                h.off_dress_fourorb_selector, h.dress_fourorb_selector_bytes, h.n_dress_fourorb_selector);
    }
    decode_records(f);

    // Every three-orbital index row: halves on catalog microstates with spin codes in
    // {1, 2, 3, 4}, (microstate1, spin1) < (microstate2, spin2), p and q active orbitals.
    if (h.n_threeorb_index > 0) {
        const coupling::ThreeOrbIndex* ti = f.pool<coupling::ThreeOrbIndex>(h.off_threeorb_index);
        const int64_t n_ms  = h.n_microstates;
        const int64_t n_orb = h.n_active_orbitals;
        for (int64_t i = 0; i < h.n_threeorb_index; ++i) {
            const coupling::ThreeOrbIndex& r = ti[i];
            const bool ok = r.microstate1 >= 0 && r.microstate1 < n_ms && r.microstate2 >= 0 &&
                            r.microstate2 < n_ms && r.spin1 >= 1 && r.spin1 <= 4 && r.spin2 >= 1 &&
                            r.spin2 <= 4 && r.p >= 0 && r.p <= r.q && r.q < n_orb &&
                            std::make_pair(r.microstate1, r.spin1) <= std::make_pair(r.microstate2, r.spin2);
            if (!ok)
                throw PSIEXCEPTION(what + "threeorb_index row " + std::to_string(i) +
                                   " is not two ordered halves (catalog microstate, spin code 1-4) "
                                   "on active orbitals p <= q");
        }
    }

    // The sector blocks tile [0, n_configs) in table order.
    if (h.n_sectors < 1) throw PSIEXCEPTION(what + "carries no spin manifold");
    int64_t next = 0;
    for (int64_t b = 0; b < h.n_sectors; ++b) {
        const SectorEntry& se = f.sectors()[b];
        if (se.config_start != next || se.config_count < 0)
            throw PSIEXCEPTION(what + "the config block of sector " + std::to_string(b) +
                               " does not continue the blocks before it");
        next += se.config_count;
    }
    if (next != h.n_configs)
        throw PSIEXCEPTION(what + "the sector config blocks cover " + std::to_string(next) +
                           " of its " + std::to_string(h.n_configs) + " configs");
    // Every config owns a non-empty run of diagonal overlap rows, the runs tiling from 0.
    if (h.n_configs > 0) {
        const int64_t* rp = f.diag_overlap_row_ptr();
        if (rp == nullptr || f.diag_overlap_ref().empty() || rp[0] != 0)
            throw PSIEXCEPTION(what + "carries no diagonal overlap rows");
        for (int64_t k = 0; k < h.n_configs; ++k)
            if (rp[k + 1] <= rp[k])
                throw PSIEXCEPTION(what + "config " + std::to_string(k) +
                                   " owns no diagonal overlap row");
    }
    // Spin-density rows: a CSR over all configs tiling [0, n_spin_gamma_block); a config of a
    // 2S > 0 sector holds at least its diagonal block (trace 2 S_KK), a 2S = 0 config none.
    const int64_t* spin_rp = f.pool<int64_t>(h.off_spin_gamma_row_ptr);
    if (h.n_spin_gamma_block > 0 &&
        (spin_rp == nullptr || spin_rp[0] != 0 || spin_rp[h.n_configs] != h.n_spin_gamma_block))
        throw PSIEXCEPTION(what + "spin-density row pointer does not tile its blocks");
    for (int64_t b = 0; b < h.n_sectors; ++b) {
        const SectorEntry& se = f.sectors()[b];
        for (int64_t k = se.config_start; k < se.config_start + se.config_count; ++k) {
            const int64_t n_rows =
                h.n_spin_gamma_block > 0 ? spin_rp[k + 1] - spin_rp[k] : 0;
            if (se.spin2 > 0 ? n_rows <= 0 : n_rows != 0)
                throw PSIEXCEPTION(what + "config " + std::to_string(k) + " of 2S = " +
                                   std::to_string(se.spin2) + " holds " +
                                   std::to_string(n_rows) + " spin-density rows");
        }
    }
    // Tiles name active orbitals, are canonical (r <= s) and distinct.
    std::vector<uint8_t> tile_seen(static_cast<size_t>(M) * M, 0);
    for (int64_t t = 0; t < h.n_tile_palette; ++t) {
        const Tile& tl = f.tile_palette()[t];
        if (tl.r < 0 || tl.s >= M || tl.r > tl.s || tile_seen[static_cast<size_t>(tl.r) * M + tl.s]++)
            throw PSIEXCEPTION(what + "tile " + std::to_string(t) +
                               " names an orbital outside the active space, is not canonical or repeats");
    }
    // A weight cell (q == -1) names a microstate of the file.
    for (int64_t c = 0; c < h.n_cell_index; ++c) {
        const CellIndex& ci = f.cell_index()[c];
        if (ci.q == -1 && (ci.p < 0 || ci.p >= h.n_microstates))
            throw PSIEXCEPTION(what + "weight cell index " + std::to_string(c) +
                               " names microstate " + std::to_string(ci.p) + " outside the file's " +
                               std::to_string(h.n_microstates));
    }
    // Every unit row is an allowed (n_electrons, width): geminal n in {2, 2K-2}, K >= 2;
    // doublet n in {1, 2K-1}, K >= 1.
    for (int64_t g = 0; g < h.n_geminals; ++g) {
        const GeminalTemplate& t = f.geminal_templates()[g];
        if (!allowed_unit(t))
            throw PSIEXCEPTION(what + "geminal template " + std::to_string(g) + " holds " +
                               std::to_string(t.n_electrons) + " electrons on " + std::to_string(t.orb_n) +
                               " orbitals; a geminal holds 2 or 2K-2 electrons on K >= 2 orbitals");
    }
    for (int64_t d = 0; d < h.n_doublet_templates; ++d) {
        const DoubletTemplate& t = f.doublet_templates()[d];
        if (!allowed_unit(t))
            throw PSIEXCEPTION(what + "doublet template " + std::to_string(d) + " holds " +
                               std::to_string(t.n_electrons) + " electrons on " + std::to_string(t.orb_n) +
                               " orbitals; a doublet holds 1 or 2K-1 electrons on K >= 1 orbitals");
    }
    return f;
}

// Every microstate a config writes is a microstate of its file.
void check_config_dep_ids(const CatalogFile& f) {
    for (int64_t k = 0; k < f.hdr.n_configs; ++k)
        for (int L : resolve_config_dep(f.base, f.config_dep[k]).microstate_writes)
            if (L < 0 || L >= f.hdr.n_microstates)
                throw PSIEXCEPTION("REKS catalog blob " + f.path + ": config " + std::to_string(k) +
                                   " writes microstate " + std::to_string(L) + " outside the file's " +
                                   std::to_string(f.hdr.n_microstates));
}

// n bytes at a and b are equal (two null pools of length 0 included).
bool same_bytes(const void* a, const void* b, size_t n) {
    return n == 0 || (a != nullptr && b != nullptr && std::memcmp(a, b, n) == 0);
}

// The shelf of the stem's installed files, validated. One whole file stem.bin, or the
// per-manifold files stem_2spin{2S}.bin, each holding the one sector its name gives.
// dress: files are loaded with their dressing tails.
std::unique_ptr<CatalogShelf> build_shelf(const std::string& stem, int N, int M, bool dress) {
    const std::vector<CatalogFileName> names = catalog_files(stem);
    if (names.empty())
        throw PSIEXCEPTION("REKS catalog blob not found: " +
                           (catalog_dir() / (stem + ".bin")).string() +
                           " (PSI4_REKS_CATALOG overrides the catalog directory)");
    auto list = [&]() {
        std::string s;
        for (const CatalogFileName& n : names) s += (s.empty() ? "" : ", ") + n.path.filename().string();
        return s;
    };
    if (names.front().spin2 < 0 && names.size() > 1)
        throw PSIEXCEPTION("REKS catalog " + stem + ": the whole file and per-manifold files are "
                           "installed together in " + catalog_dir().string() + " (" + list() +
                           "); install one form only.");
    for (size_t i = 1; i < names.size(); ++i)
        if (names[i].spin2 == names[i - 1].spin2)
            throw PSIEXCEPTION("REKS catalog " + stem + ": " + names[i - 1].path.filename().string() +
                               " and " + names[i].path.filename().string() +
                               " both name the 2S=" + std::to_string(names[i].spin2) + " manifold.");

    auto shelf = std::make_unique<CatalogShelf>();
    for (const CatalogFileName& n : names) {
        CatalogFile f = load_file(n.path, N, M, dress);
        if (n.spin2 >= 0 && (f.hdr.n_sectors != 1 || f.sectors()[0].spin2 != n.spin2))
            throw PSIEXCEPTION("REKS catalog blob " + f.path + ": a per-manifold file holds exactly "
                               "the one spin manifold its name gives (2S=" + std::to_string(n.spin2) +
                               "); it holds " + std::to_string(f.hdr.n_sectors) + " sector(s), the first 2S=" +
                               std::to_string(f.sectors()[0].spin2) + ".");
        shelf->files.push_back(std::move(f));
    }
    std::vector<CatalogFile>& files = shelf->files;

    // Files of one catalog share the unit layout, and no config label appears in two of them.
    if (files.size() > 1) {
        const CatalogFile& f0 = files[0];
        // Length of a file's geminal_orbitals: the sum of its geminal and doublet widths.
        auto n_unit_orbitals = [](const CatalogFile& f) {
            int64_t n = 0;
            for (int64_t g = 0; g < f.hdr.n_geminals; ++g) n += f.geminal_templates()[g].orb_n;
            for (int64_t d = 0; d < f.hdr.n_doublet_templates; ++d) n += f.doublet_templates()[d].orb_n;
            return n;
        };
        const int64_t n_orb0 = n_unit_orbitals(f0);
        std::set<std::string> labels;
        for (const CatalogFile& f : files) {
            const CatalogData& h = f.hdr;
            const CatalogData& h0 = f0.hdr;
            const int64_t n_orb = n_unit_orbitals(f);
            if (h.n_geminals != h0.n_geminals || h.n_doublet_templates != h0.n_doublet_templates ||
                n_orb != n_orb0 ||
                !same_bytes(f.geminal_templates(), f0.geminal_templates(),
                            sizeof(GeminalTemplate) * static_cast<size_t>(h.n_geminals)) ||
                !same_bytes(f.doublet_templates(), f0.doublet_templates(),
                            sizeof(DoubletTemplate) * static_cast<size_t>(h.n_doublet_templates)) ||
                !same_bytes(f.geminal_orbitals(), f0.geminal_orbitals(),
                            sizeof(int) * static_cast<size_t>(n_orb)))
                throw PSIEXCEPTION("REKS catalog " + stem + ": " + f0.path + " and " + f.path +
                                   " disagree on the unit layout; they are not one catalog.");
            for (int64_t k = 0; k < h.n_configs; ++k)
                if (!labels.insert(f.config_label(static_cast<int>(k))).second)
                    throw PSIEXCEPTION("REKS catalog " + stem + ": config label '" +
                                       std::string(f.config_label(static_cast<int>(k))) +
                                       "' of " + f.path + " appears in another manifold's file.");
            check_config_dep_ids(f);
        }
    }

    // Run numbering: files in ascending 2S, each file's configs after the ones before.
    int k = 0;
    for (int i = 0; i < static_cast<int>(files.size()); ++i) {
        CatalogFile& f = files[i];
        f.k_shift = k;
        f.sector_begin = static_cast<int>(shelf->sectors.size());
        for (int s = 0; s < f.hdr.n_sectors; ++s) {
            const SectorEntry& se = f.sectors()[s];
            ShelfSector ss;
            ss.spin2         = se.spin2;
            ss.config_start  = se.config_start + k;
            ss.config_count  = se.config_count;
            ss.n_generations = se.n_generations;
            ss.file          = i;
            ss.file_sector   = s;
            shelf->sectors.push_back(ss);
        }
        f.sector_end = static_cast<int>(shelf->sectors.size());
        k += static_cast<int>(f.hdr.n_configs);
    }
    // Run microstates and tiles: first seen over the files in ascending 2S, keyed by the
    // packed occupations alpha | beta << M and by (r, s); the heads of all files first, then
    // the dressing tails of all files. Tail microstates merge among tails only (a tail row may
    // repeat a head mask); tiles merge by (r, s) over heads and tails alike. A file whose ids
    // land on themselves keeps empty maps; a one-file shelf is its file's numbering.
    auto ms_key = [M](const Microstate& m) { return microstate_key(m, M); };
    const CatalogFile& f0 = files[0];
    int64_t n_run_ms    = f0.n_file_microstates;
    int64_t n_run_tiles = f0.n_file_tiles;
    std::vector<Microstate> run_ms;   // run microstates in run order
    std::vector<Tile>       run_tiles;
    if (files.size() > 1) {
        std::vector<std::vector<int>> l_run(files.size()), t_run(files.size());
        for (size_t i = 0; i < files.size(); ++i) {
            l_run[i].assign(static_cast<size_t>(files[i].n_file_microstates), -1);
            t_run[i].assign(static_cast<size_t>(files[i].n_file_tiles), -1);
        }
        std::vector<int> run_t(static_cast<size_t>(M) * M, -1);
        // Microstates [l0, l1) and tiles [t0, t1) of file i into the run tables; `run_l` the
        // key space they merge in.
        auto merge = [&](int i, std::unordered_map<uint64_t, int>& run_l, int64_t l0, int64_t l1, int64_t t0,
                         int64_t t1) {
            const CatalogFile& f = files[i];
            // Run ids this file reaches lie below the run count before it plus its own count.
            std::vector<uint8_t> hit(run_ms.size() + static_cast<size_t>(l1 - l0), 0);
            for (int64_t l = l0; l < l1; ++l) {
                auto it = run_l.find(ms_key(f.microstates[l]));
                if (it == run_l.end()) {
                    it = run_l.emplace(ms_key(f.microstates[l]), static_cast<int>(run_ms.size())).first;
                    run_ms.push_back(f.microstates[l]);
                }
                if (hit[it->second]++)
                    throw PSIEXCEPTION("REKS catalog blob " + f.path + ": microstate " + std::to_string(l) +
                                       " repeats an earlier microstate of the file");
                l_run[i][l] = it->second;
            }
            for (int64_t t = t0; t < t1; ++t) {
                const Tile& tl = f.tile_palette()[t];
                int& slot = run_t[static_cast<size_t>(tl.r) * M + tl.s];
                if (slot < 0) {
                    slot = static_cast<int>(run_tiles.size());
                    run_tiles.push_back(tl);
                }
                t_run[i][t] = slot;
            }
        };
        std::unordered_map<uint64_t, int> run_l_head, run_l_tail;
        for (int i = 0; i < static_cast<int>(files.size()); ++i)
            merge(i, run_l_head, 0, files[i].hdr.n_microstates, 0, files[i].hdr.n_tile_palette);
        for (int i = 0; i < static_cast<int>(files.size()); ++i)
            merge(i, run_l_tail, files[i].hdr.n_microstates, files[i].n_file_microstates, files[i].hdr.n_tile_palette,
                  files[i].n_file_tiles);

        auto is_identity = [](const std::vector<int>& v) {
            for (size_t k = 0; k < v.size(); ++k)
                if (v[k] != static_cast<int>(k)) return false;
            return true;
        };
        for (size_t i = 0; i < files.size(); ++i) {
            CatalogFile& f = files[i];
            if (!is_identity(l_run[i])) f.l_run = std::move(l_run[i]);
            if (!is_identity(t_run[i])) f.t_run = std::move(t_run[i]);
            // Weight cells name run microstates.
            if (!f.l_run.empty()) {
                f.cell_index_run.assign(f.cell_index(), f.cell_index() + f.hdr.n_cell_index);
                for (CellIndex& ci : f.cell_index_run)
                    if (ci.q == -1) ci.p = f.l_run[ci.p];
            }
        }
        n_run_ms    = static_cast<int64_t>(run_ms.size());
        n_run_tiles = static_cast<int64_t>(run_tiles.size());
    }

    // The first file's tables serve the run when the run adds nothing past them.
    if (n_run_ms == f0.n_file_microstates && f0.l_run.empty()) {
        shelf->microstates = f0.microstates.empty() ? nullptr : f0.microstates.data();
    } else {
        shelf->run_microstates = std::move(run_ms);
        shelf->microstates = shelf->run_microstates.data();
    }
    if (n_run_tiles == f0.n_file_tiles && f0.t_run.empty()) {
        shelf->tiles = f0.tile_palette();
    } else {
        shelf->run_tiles = std::move(run_tiles);
        shelf->tiles = shelf->run_tiles.data();
    }
    shelf->geminal_templates = f0.geminal_templates();
    shelf->doublet_templates = f0.doublet_templates();
    shelf->geminal_orbitals  = f0.geminal_orbitals();
    shelf->n_microstates      = n_run_ms;
    shelf->n_tile_palette     = n_run_tiles;
    shelf->n_configs          = k;
    shelf->n_geminals         = f0.hdr.n_geminals;
    shelf->n_doublet_templates = f0.hdr.n_doublet_templates;
    shelf->n_active_orbitals  = f0.hdr.n_active_orbitals;
    shelf->n_electrons        = f0.hdr.n_electrons;
    for (const CatalogFile& f : files) {
        shelf->n_generations = std::max(shelf->n_generations, f.hdr.n_generations);
        shelf->has_gamma  = shelf->has_gamma || f.hdr.n_gamma_block > 0;
    }
    shelf->dress = files[0].dressed;
    return shelf;
}

// Every pairing scheme of the shelf carries the scheme-0 unit sequence: the geminals as
// (kind, width) in order and at most one doublet of the same (kind, width). The scheme-0
// units are the units the stem names. No units = N/2 electron geminals of width 2; no
// listed doublet = the SOMO when N is odd, else none.
void check_unit_layout(const CatalogShelf& shelf, const UnitSpec& units, int N, const std::string& stem) {
    UnitSpec want_gem, want_dbl;
    if (units.empty()) want_gem.assign(static_cast<size_t>(N / 2), UnitToken{});
    for (const UnitToken& u : units) (is_doublet_kind(u.kind) ? want_dbl : want_gem).push_back(u);
    if (want_dbl.empty() && N % 2 == 1) want_dbl.push_back({UnitKind::ElectronDoublet, 1});
    std::set<int> schemes;
    auto units_of = [&](int scheme, UnitSpec& gem, UnitSpec& dbl) {
        for (int64_t g = 0; g < shelf.n_geminals; ++g) {
            const GeminalTemplate& t = shelf.geminal_templates[g];
            schemes.insert(t.scheme);
            if (t.scheme == scheme)
                gem.push_back({unit_kind(t), t.orb_n});
        }
        for (int64_t d = 0; d < shelf.n_doublet_templates; ++d) {
            const DoubletTemplate& t = shelf.doublet_templates[d];
            schemes.insert(t.scheme);
            if (t.scheme == scheme)
                dbl.push_back({unit_kind(t), t.orb_n});
        }
    };
    auto same = [](const UnitSpec& a, const UnitSpec& b) {
        return std::equal(a.begin(), a.end(), b.begin(), b.end(), [](const UnitToken& x, const UnitToken& y) {
            return x.kind == y.kind && x.width == y.width;
        });
    };
    UnitSpec have_gem, have_dbl;
    units_of(0, have_gem, have_dbl);
    for (int s : schemes) {
        UnitSpec gem, dbl;
        units_of(s, gem, dbl);
        if (!same(gem, have_gem) || !same(dbl, have_dbl) || dbl.size() > 1) {
            gem.insert(gem.end(), dbl.begin(), dbl.end());
            UnitSpec have = have_gem;
            have.insert(have.end(), have_dbl.begin(), have_dbl.end());
            throw PSIEXCEPTION("REKS catalog " + stem + " in " + catalog_dir().string() + ": pairing scheme " +
                               std::to_string(s) + " has the units " + unit_list_str(gem) + ", scheme 0 " +
                               unit_list_str(have) +
                               "; every scheme holds the same units in the same order and at most one doublet.");
        }
    }
    if (!same(want_gem, have_gem) || !same(want_dbl, have_dbl)) {
        UnitSpec want = want_gem, have = have_gem;
        want.insert(want.end(), want_dbl.begin(), want_dbl.end());
        have.insert(have.end(), have_dbl.begin(), have_dbl.end());
        throw PSIEXCEPTION("REKS catalog " + stem + " in " + catalog_dir().string() + ": its scheme-0 units are " +
                           unit_list_str(have) + ", the stem names " + unit_list_str(want) +
                           " (geminals, then the doublet); the installed file is not this stem's catalog.");
    }
}

// Loads (or returns the cached) shelf of the (N, M[, units]) variant, the dressed and the undressed shelf
// apart. Only the first request per catalog directory, stem and dress flag touches the filesystem.
const CatalogShelf& load_shelf(int N, int M, const UnitSpec& units, bool dress) {
    // Shelves are heap objects owned by the map, immutable after build; reads are
    // lock-free. The blob bytes are immutable; their backing pages change only by
    // CatalogFile::prefetch overlays, which run where no reader is active.
    static std::mutex mtx;
    static std::map<std::string, std::unique_ptr<CatalogShelf>> registry;

    std::lock_guard<std::mutex> lock(mtx);
    const std::string stem = catalog_stem(N, M, units);
    const std::string key = (catalog_dir() / stem).string() + (dress ? "|dress" : "");
    auto it = registry.find(key);
    // A throw in build_shelf or check_unit_layout caches nothing.
    if (it == registry.end()) {
        std::unique_ptr<CatalogShelf> shelf = build_shelf(stem, N, M, dress);
        check_unit_layout(*shelf, units, N, stem);
        it = registry.emplace(key, std::move(shelf)).first;
    }
    return *it->second;
}

}  // namespace

Catalog make_catalog(int N, int M, int spin, const UnitSpec& units, bool dress) {
    const CatalogShelf& shelf = load_shelf(N, M, units, dress);
    std::string avail;
    for (int b = 0; b < static_cast<int>(shelf.sectors.size()); ++b) {
        if (shelf.sectors[b].spin2 == spin) return Catalog(&shelf, b);
        if (b) avail += ", ";
        avail += std::to_string(shelf.sectors[b].spin2);
    }
    const std::string where = shelf.files.size() == 1
                                  ? shelf.files[0].path
                                  : (catalog_dir() / (catalog_stem(N, M, units) + kSpinTag + "*.bin")).string();
    throw PSIEXCEPTION("REKS catalog blob " + where + " has no 2S=" + std::to_string(spin) +
                       " spin manifold (available 2S: " + avail + ").");
}

Catalog make_empty_catalog(int N, int M) {
    if (M > kMaxActiveOrb)
        throw PSIEXCEPTION("REKS empty catalog: M=" + std::to_string(M) + " exceeds kMaxActiveOrb=" +
                           std::to_string(kMaxActiveOrb));
    static std::mutex mtx;
    static std::map<std::pair<int, int>, std::unique_ptr<CatalogShelf>> registry;

    std::lock_guard<std::mutex> lock(mtx);
    auto it = registry.find({N, M});
    if (it == registry.end()) {
        // Blob = [8 zero bytes | one SectorEntry]; offset 0 reads as an empty pool.
        constexpr uint64_t kSectorOff = 8;
        std::vector<uint8_t> bytes(kSectorOff + sizeof(SectorEntry), 0);
        SectorEntry se{};
        se.spin2 = lowest_spin2(N);
        std::memcpy(bytes.data() + kSectorOff, &se, sizeof(SectorEntry));

        CatalogFile f;
        auto blob = std::make_shared<MappedBlob>();
        blob->hold(std::move(bytes));
        f.base = blob->data();
        f.blob = std::move(blob);
        std::memset(&f.hdr, 0, sizeof(CatalogData));
        f.hdr.n_active_orbitals = M;
        f.hdr.n_electrons = N;
        f.hdr.n_sectors = 1;
        f.hdr.off_sectors = kSectorOff;
        f.sector_end = 1;

        auto shelf = std::make_unique<CatalogShelf>();
        shelf->files.push_back(std::move(f));
        shelf->sectors.push_back(ShelfSector{});
        shelf->sectors.back().spin2 = lowest_spin2(N);
        shelf->n_active_orbitals = M;
        shelf->n_electrons = N;
        it = registry.emplace(std::make_pair(N, M), std::move(shelf)).first;
    }
    return Catalog(it->second.get(), 0);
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

// Run config range to search for names: the bound sector's block. Returns [begin, end).
static std::pair<int, int> name_scan_range(const Catalog& s) {
    const int start = s.sector_config_start();
    return {start, start + s.sector_config_count()};
}

// Case folding of user tokens and catalog names: catalog names are not uniformly uppercase (a
// geminal wider than 2 orbitals carries lowercase sub-pair letters, OSSa1/OSSb1/...).
static char fold(char c) { return static_cast<char>(std::toupper(static_cast<unsigned char>(c))); }

static std::string folded(std::string t) {
    std::transform(t.begin(), t.end(), t.begin(), fold);
    return t;
}

// upper (already folded) == fold(nm).
static bool fold_equal(const std::string& upper, const char* nm) {
    size_t i = 0;
    for (; nm[i] != '\0'; ++i)
        if (i >= upper.size() || fold(nm[i]) != upper[i]) return false;
    return i == upper.size();
}

// Config index in the bound sector's block whose label equals name (case-insensitive), -1 if none.
int find_config_index(const Catalog& s, const std::string& name) {
    const std::string upper = folded(name);
    const auto [begin, end] = name_scan_range(s);
    for (int K = begin; K < end; ++K) {
        const char* nm = s.config_label(K);
        if (nm && fold_equal(upper, nm)) return K;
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
    std::vector<std::string> seen;
    for (int K = begin; K < end; ++K) {
        const char* nm = s.config_type_name(K);
        const std::string t = nm ? nm : "";
        if (std::find(seen.begin(), seen.end(), t) == seen.end()) seen.push_back(t);
    }
    std::string out;
    for (size_t i = 0; i < seen.size(); ++i) {
        if (i) out += ", ";
        out += seen[i];
    }
    return out;
}

// A spin-projected config belongs to no pairing scheme; the catalog marks it with
// scheme -1, and that is what the user token "sps" selects.
static bool is_spin_projected(const ConfigMeta& m) { return m.scheme == -1; }

// Pairing schemes of the catalog, numbered 0 .. n-1 over the geminal slots.
static int catalog_n_schemes(const Catalog& s) {
    const GeminalTemplate* gems = s.geminal_templates();
    if (gems == nullptr) return 0;
    int hi = -1;
    for (int g = 0; g < s.n_geminals(); ++g) hi = std::max(hi, gems[g].scheme);
    return hi + 1;
}

// Name of the scanned block: the bound sector's 2S manifold.
static std::string scan_range_label(const Catalog& s) {
    return "the 2S=" + std::to_string(s.sector_entry(s.active_sector()).spin2) + " manifold";
}

// Which configs of the listed schemes a scheme token keeps. The spin-projected
// family belongs to no single scheme and is the manifold's base: both modes take
// it whole and neither repeats it, which also keeps a one-scheme selection the
// same size whichever scheme it names.
enum class SchemeMode {
    Whole,     ///< single-scheme: the configs of the schemes, plus the base
    Mixed,     ///< mixed-scheme: their single excitations, plus every open-shell singlet of the manifold
    SaDefault  ///< default SA pool: the PPS and the single open-shell singlets of the schemes
};

// The scheme tokens, spelled with '-' between the words.
struct SchemeToken {
    const char* base;
    SchemeMode  mode;
};
static constexpr SchemeToken kSchemeTokens[] = {{"MIXED-SCHEME", SchemeMode::Mixed},
                                                {"SINGLE-SCHEME", SchemeMode::Whole}};

// Unit windows of a scheme as sorted orbital-letter strings ("ac", "b"): its geminal
// templates and its doublet row, sorted.
static std::vector<std::string> scheme_windows(const Catalog& s, int scheme) {
    std::vector<std::string> out;
    auto add = [&](int off, int n) {
        std::string w;
        for (int i = 0; i < n; ++i) w += static_cast<char>('a' + s.geminal_orbitals()[off + i]);
        std::sort(w.begin(), w.end());
        out.push_back(w);
    };
    for (int g = 0; g < s.n_geminals(); ++g) {
        const GeminalTemplate& t = s.geminal_templates()[g];
        if (t.scheme == scheme) add(t.orb_off, t.orb_n);
    }
    for (int d = 0; d < s.n_doublet_templates(); ++d) {
        const DoubletTemplate& t = s.doublet_templates()[d];
        if (t.scheme == scheme) add(t.orb_off, t.orb_n);
    }
    std::sort(out.begin(), out.end());
    return out;
}

// Unit windows of a single-product definition "A[(core) U1(a,c) * U2(b) ...]" as sorted
// orbital-letter strings, sorted; empty for a linear combination (no leading "A[").
static std::vector<std::string> definition_windows(const char* def) {
    std::vector<std::string> out;
    if (def == nullptr || std::strncmp(def, "A[", 2) != 0) return out;
    for (const char* p = def + 2; *p != '\0' && *p != ']'; ++p) {
        if (*p != '(') continue;
        std::string w;
        for (++p; *p != '\0' && *p != ')'; ++p)
            if (std::islower(static_cast<unsigned char>(*p))) w += *p;
        if (*p == '\0') break;
        if (w == "core") continue;
        std::sort(w.begin(), w.end());
        out.push_back(w);
    }
    std::sort(out.begin(), out.end());
    return out;
}

// True when a definition holds the doublet of `scheme` at its aufbau placement: the
// placement letter x of "Phi_D<x>(" is the electron doublet's first window slot or the
// hole doublet's last one; a definition without a placement letter (the SOMO) qualifies.
static bool definition_doublet_aufbau(const Catalog& s, int scheme, const char* def) {
    if (def == nullptr) return false;
    const char* p = std::strstr(def, "Phi_D");
    if (p == nullptr || !definition_placement_at(p + 4)) return true;
    for (int d = 0; d < s.n_doublet_templates(); ++d) {
        const DoubletTemplate& t = s.doublet_templates()[d];
        if (t.scheme == scheme) return p[5] == static_cast<char>('a' + doublet_aufbau_slot(t));
    }
    return false;
}

// Scheme-token selection over the scanned block, taking the union over the
// listed schemes, read off each config's ConfigMeta:
//   single-scheme:N = the configs of scheme N, plus the spin-projected base
//   mixed-scheme:N  = the single-excitation configs of scheme N (one Psi_1 or
//                     Psi_2 unit at most), every open-shell-singlet config
//                     (Psi_1 units only) and the base
//   SA default      = the PPS and open-shell singlets (no Psi_2 unit, at most one Psi_1
//                     unit, type without a triplet word 'T', no "_D<x>" label token) of
//                     either kind:
//                       - configs of scheme N;
//                       - spin-projected configs whose definition is one product of the
//                         unit windows of scheme N, with the doublet at its aufbau
//                         placement.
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
    std::vector<std::vector<std::string>> windows;
    if (mode == SchemeMode::SaDefault)
        for (int scheme : schemes) windows.push_back(scheme_windows(s, scheme));
    std::vector<int> out;
    for (int K = begin; K < end; ++K) {
        const ConfigMeta& m = s.config_meta(K);
        const bool sps = is_spin_projected(m);
        const bool in_scheme = std::find(schemes.begin(), schemes.end(), m.scheme) != schemes.end();
        const bool single_ex = m.n_psi1 + m.n_psi2 <= 1;
        const bool open_sing = m.n_psi1 >= 1 && m.n_psi2 == 0;
        bool keep = false;
        switch (mode) {
            case SchemeMode::Whole:
                keep = in_scheme || sps;
                break;
            case SchemeMode::Mixed:
                keep = (in_scheme && single_ex) || open_sing || sps;
                break;
            case SchemeMode::SaDefault: {
                const char* type = s.config_type_name(K);
                bool scheme_product = in_scheme;
                if (sps) {
                    const char* def = s.config_definition(K);
                    const auto w = definition_windows(def);
                    for (size_t i = 0; i < schemes.size() && !scheme_product; ++i)
                        scheme_product = w == windows[i] && definition_doublet_aufbau(s, schemes[i], def);
                }
                keep = scheme_product && m.n_psi2 == 0 && m.n_psi1 <= 1 && type != nullptr &&
                       std::strchr(type, 'T') == nullptr &&
                       doublet_placement_pos(s.config_label(K)) == std::string::npos;
                break;
            }
        }
        if (keep) out.push_back(K);
    }
    if (out.empty())
        throw PSIEXCEPTION("REKS config token '" + token + "' selects no configuration of " +
                           scan_range_label(s) +
                           ". An empty list declares a manifold without configs.");
    return out;
}

size_t doublet_placement_pos(const char* label) {
    if (label == nullptr) return std::string::npos;
    for (size_t i = 0; label[i] != '\0' && label[i + 1] != '\0'; ++i)
        if (label[i] == '_' && label[i + 1] == 'D' && std::islower(static_cast<unsigned char>(label[i + 2])))
            return i;
    return std::string::npos;
}

std::vector<int> default_sa_pool(const Catalog& s, int b) {
    const Catalog sector(&s.shelf(), b);
    return expand_scheme_token(sector, SchemeMode::SaDefault, {0}, "default SA pool");
}

// Case-insensitive match of a whole name against a pattern whose '*' stands for
// any run of characters and '?' for one.
static bool glob_match(const char* pat, const char* str) {
    const char* star = nullptr;
    const char* mark = nullptr;
    while (*str != '\0') {
        if (*pat == '?' || (*pat != '\0' && fold(*pat) == fold(*str))) {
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
    if (const GeminalTemplate* gems = s.geminal_templates()) {
        const int* orbs = s.geminal_orbitals();
        for (int g = 0; g < s.n_geminals(); ++g) {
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
    const std::string up = folded(token);

    // The spin-projected base, and name patterns.
    const bool is_pattern =
        up.find('*') != std::string::npos || up.find('?') != std::string::npos;
    if (up == "SPS" || is_pattern) {
        const auto [pbegin, pend] = name_scan_range(s);
        std::vector<int> hits;
        for (int K = pbegin; K < pend; ++K) {
            const char* nm = s.config_label(K);
            if (nm == nullptr) continue;
            if (is_pattern) {
                if (glob_match(up.c_str(), nm)) hits.push_back(K);
                continue;
            }
            if (is_spin_projected(s.config_meta(K))) hits.push_back(K);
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
    // Config type name (OSSa, Ta), case-insensitive.
    for (int K = begin; K < end; ++K) {
        const char* nm = s.config_type_name(K);
        if (nm != nullptr && fold_equal(up, nm)) out.push_back(K);
    }
    return out;
}

bool has_diabatic_rdm(const Catalog& cat) {
    return cat.loaded() && cat.has_gamma();
}

std::vector<std::pair<int,int>> collect_eri_pairs(const Cassette&  cassette) {
    std::set<std::pair<int,int>> pairs;
    for (int t : cassette.tiles_active) {
        const Tile& tile = cassette.tile(t);
        pairs.emplace(std::min(tile.r, tile.s), std::max(tile.r, tile.s));
    }
    return {pairs.begin(), pairs.end()};
}

namespace coupling {

// H_{KL} for one SI coupling pair: sum over the msenergy/threeorb/fourorb channels, each
// term c_t * prod(FONs_t) * X_t, X_t in {E_L, F^spin_L(p,q), (pq|rs)}.
double eval_pair_H(const PairValues& win,
                   const CouplingPools& cp,
                   const SelectorPacks& packs,
                   const FONSnapshot& fons,
                   const double* E_L,
                   const double* x3,
                   const reks::ActiveEriTiles& active_eri,
                   const double* fon_cache) {
    double v = 0.0;
    for_each_pair_H_term(
        win, cp, packs, fons, fon_cache, [&](double w, int64_t L, const ValTerm&) { v += w * E_L[L]; },
        [&](double w, const ThreeOrbTerm& f) { v += w * x3[f.index]; },
        [&](double w, const FourOrbTerm& g) { v += w * active_eri.at(g.p, g.q, g.r, g.s); });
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
