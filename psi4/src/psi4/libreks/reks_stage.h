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

#ifndef REKS_STAGE_H
#define REKS_STAGE_H

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <map>
#include <string>

namespace psi {
namespace reks {

/// Memory of this process, bytes; 0 when unavailable. Apple: the physical
/// footprint (resident + compressed), which page compression cannot shrink;
/// Linux: the resident set.
std::uint64_t rss_now();
/// bytes / 2^30, the unit of every REKS memory report.
inline double gib(double bytes) { return bytes / 1073741824.0; }
/// base = min(base, rss_now()), heap_base = min(heap_base, heap_in_use()) over all marks;
/// the minima approximate the footprint and heap outside the major data structures
/// (interpreter, libraries, allocator retention).
void mark_process_base();
/// base of mark_process_base(), bytes; UINT64_MAX before the first mark.
std::uint64_t process_base();
/// Free memory in units of sizeof(double); negative when over the limit:
///   free = SCF_MEM_SAFETY_FACTOR * memory - max(rss_now() - base, heap_in_use() - heap_base)
/// The footprint term misses untouched allocated pages and freed pages the allocator reuses;
/// the heap term covers them.
std::int64_t free_doubles();
/// Process high-water mark of the footprint, bytes.
std::uint64_t rss_peak();
/// Bytes the program currently holds from malloc (allocated, not freed); 0 when
/// unavailable. Unlike the footprint it does not depend on when the allocator
/// hands freed pages back to the kernel, so it is the same at a program point
/// from run to run.
std::uint64_t heap_in_use();

/// One named stage over all its visits.
struct StageStat {
    double        wall = 0.0;
    int           calls = 0;
    std::uint64_t rss_in = 0;     ///< resident set at the first entry
    std::uint64_t rss_out = 0;    ///< resident set at the last exit
    std::uint64_t rss_peak = 0;   ///< process high-water mark at the last exit
    std::uint64_t use_in = 0;     ///< heap in use at the first entry
    std::uint64_t use_out = 0;    ///< heap in use at the last exit
    bool          set_peak = false;  ///< a visit raised the high-water mark

    void add(const StageStat& o) {
        if (calls == 0) {
            rss_in = o.rss_in;
            use_in = o.use_in;
        }
        wall += o.wall;
        calls += o.calls;
        rss_out = o.rss_out;
        use_out = o.use_out;
        rss_peak = std::max(rss_peak, o.rss_peak);
        set_peak = set_peak || o.set_peak;
    }
};

using StageBucket = std::map<std::string, StageStat>;

/// RAII stage record into a named bucket entry; a null bucket is a no-op.
class ScopedStage {
   public:
    ScopedStage(StageBucket* bucket, const char* key) : bucket_(bucket), key_(key) {
        if (bucket_) {
            start_ = std::chrono::steady_clock::now();
            rss_in_ = rss_now();
            use_in_ = heap_in_use();
            peak_in_ = rss_peak();
        }
    }
    ~ScopedStage() { release(); }
    void release() {
        if (!bucket_) return;
        StageStat& st = (*bucket_)[key_];
        st.wall += std::chrono::duration<double>(std::chrono::steady_clock::now() - start_)
                       .count();
        if (st.calls == 0) {
            st.rss_in = rss_in_;
            st.use_in = use_in_;
        }
        st.calls += 1;
        st.rss_out = rss_now();
        st.use_out = heap_in_use();
        const std::uint64_t peak = rss_peak();
        st.rss_peak = std::max(st.rss_peak, peak);
        st.set_peak = st.set_peak || peak > peak_in_;
        bucket_ = nullptr;
    }
    ScopedStage(const ScopedStage&) = delete;
    ScopedStage& operator=(const ScopedStage&) = delete;

   private:
    StageBucket*  bucket_;
    const char*   key_;
    std::chrono::steady_clock::time_point start_;
    std::uint64_t rss_in_ = 0;
    std::uint64_t use_in_ = 0;
    std::uint64_t peak_in_ = 0;
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_STAGE_H
