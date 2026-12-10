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

#include "reks_stage.h"

#include "psi4/liboptions/liboptions.h"
#include "psi4/libpsi4util/process.h"

#include <algorithm>
#include <limits>

#if defined(_WIN32)
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#pragma comment(lib, "psapi.lib")
#elif defined(__APPLE__)
#include <sys/resource.h>
#include <mach/mach.h>
#include <malloc/malloc.h>
#else
#include <sys/resource.h>
#include <malloc.h>
#include <unistd.h>
#include <cstdio>
#include <cstdlib>
#include <string>
// mallinfo2() carries size_t fields; before glibc 2.33 only the int-field mallinfo() exists.
#if defined(__GLIBC__) && __GLIBC_PREREQ(2, 33)
#define REKS_HAVE_MALLINFO2 1
#else
#define REKS_HAVE_MALLINFO2 0
#endif
#endif

namespace psi {
namespace reks {

#if defined(_WIN32)
namespace {
bool process_memory(PROCESS_MEMORY_COUNTERS_EX& pmc) {
    return ::GetProcessMemoryInfo(::GetCurrentProcess(), reinterpret_cast<PROCESS_MEMORY_COUNTERS*>(&pmc),
                                  sizeof(pmc)) != 0;
}
}  // namespace
#elif defined(__APPLE__)
namespace {
// Physical footprint (resident + compressed + wired), the figure Activity
// Monitor reports; the plain resident size drops whenever the kernel
// compresses idle pages and is therefore run-dependent at the GiB scale.
bool task_footprint(task_vm_info_data_t& info) {
    mach_msg_type_number_t count = TASK_VM_INFO_COUNT;
    return task_info(mach_task_self(), TASK_VM_INFO, reinterpret_cast<task_info_t>(&info),
                     &count) == KERN_SUCCESS;
}
}  // namespace
#elif !REKS_HAVE_MALLINFO2
namespace {
// The process-wide totals close the malloc_info() document: the arena memory
// obtained from the system, the free chunks in the bins (fast and rest) and the
// mmap'd blocks, all as size_t. The last occurrence of a tag is that summary.
std::uint64_t last_size(const std::string& doc, const char* tag) {
    const std::string::size_type at = doc.rfind(tag);
    if (at == std::string::npos) return 0;
    const std::string::size_type size = doc.find("size=\"", at);
    if (size == std::string::npos) return 0;
    return std::strtoull(doc.c_str() + size + 6, nullptr, 10);
}

// Arena bytes in use, exact on a glibc whose mallinfo() still carries int fields.
// mallinfo() gives uordblks modulo 2^32; malloc_info() gives the 64-bit arena size
// minus the binned free chunks, which exceeds uordblks by the top chunk of each
// arena only. The top chunk is trimmed above M_TRIM_THRESHOLD and so stays far
// below 2^32, which fixes the multiple of 2^32 that mallinfo() lost.
bool arena_in_use(std::uint64_t& arena, std::uint64_t& mmapped) {
    char* buf = nullptr;
    size_t len = 0;
    FILE* f = open_memstream(&buf, &len);
    if (f == nullptr) return false;
    const int rc = malloc_info(0, f);
    std::fclose(f);
    if (rc != 0 || buf == nullptr) {
        std::free(buf);
        return false;
    }
    const std::string doc(buf, len);
    std::free(buf);
    const std::uint64_t upper = last_size(doc, "<system type=\"current\"") -
                                last_size(doc, "<total type=\"fast\"") -
                                last_size(doc, "<total type=\"rest\"");
    const std::uint64_t residue = static_cast<unsigned int>(mallinfo().uordblks);
    arena = upper - ((upper - residue) & 0xFFFFFFFFu);
    mmapped = last_size(doc, "<total type=\"mmap\"");
    return true;
}
}  // namespace
#endif

std::uint64_t rss_now() {
#if defined(_WIN32)
    PROCESS_MEMORY_COUNTERS_EX pmc {};
    if (!process_memory(pmc)) return 0;
    return static_cast<std::uint64_t>(pmc.WorkingSetSize);
#elif defined(__APPLE__)
    task_vm_info_data_t info;
    if (!task_footprint(info)) return 0;
    return static_cast<std::uint64_t>(info.phys_footprint);
#else
    // /proc/self/statm: "size resident shared text lib data dt", in pages.
    FILE* f = std::fopen("/proc/self/statm", "r");
    if (f == nullptr) return 0;
    unsigned long size = 0, resident = 0;
    const int n = std::fscanf(f, "%lu %lu", &size, &resident);
    std::fclose(f);
    if (n != 2) return 0;
    return static_cast<std::uint64_t>(resident) *
           static_cast<std::uint64_t>(sysconf(_SC_PAGESIZE));
#endif
}

namespace {
std::uint64_t base_bytes = std::numeric_limits<std::uint64_t>::max();
std::uint64_t heap_base_bytes = std::numeric_limits<std::uint64_t>::max();
}  // namespace

void mark_process_base() {
    base_bytes = std::min(base_bytes, rss_now());
    heap_base_bytes = std::min(heap_base_bytes, heap_in_use());
}

std::uint64_t process_base() { return base_bytes; }

std::int64_t free_doubles() {
    const double safety = Process::environment.options.get_double("SCF_MEM_SAFETY_FACTOR");
    const auto limit = static_cast<std::int64_t>(safety * static_cast<double>(Process::environment.get_memory()));
    const std::uint64_t rss = rss_now();
    const std::uint64_t heap = heap_in_use();
    const std::uint64_t used = std::max(rss - std::min(rss, base_bytes), heap - std::min(heap, heap_base_bytes));
    return (limit - static_cast<std::int64_t>(used)) / static_cast<std::int64_t>(sizeof(double));
}

std::uint64_t rss_peak() {
#if defined(_WIN32)
    PROCESS_MEMORY_COUNTERS_EX pmc {};
    if (!process_memory(pmc)) return 0;
    return static_cast<std::uint64_t>(pmc.PeakWorkingSetSize);
#elif defined(__APPLE__)
    task_vm_info_data_t info;
    if (!task_footprint(info)) return 0;
    return static_cast<std::uint64_t>(info.ledger_phys_footprint_peak);
#else
    struct rusage ru;
    if (getrusage(RUSAGE_SELF, &ru) != 0) return 0;
    return static_cast<std::uint64_t>(ru.ru_maxrss) * 1024u;  // kilobytes
#endif
}

std::uint64_t heap_in_use() {
#if defined(_WIN32)
    // PrivateUsage: committed private bytes of the process (heap and private mappings).
    PROCESS_MEMORY_COUNTERS_EX pmc {};
    if (!process_memory(pmc)) return 0;
    return static_cast<std::uint64_t>(pmc.PrivateUsage);
#elif defined(__APPLE__)
    malloc_statistics_t st;
    malloc_zone_statistics(nullptr, &st);
    return static_cast<std::uint64_t>(st.size_in_use);
#else
    // uordblks: bytes in the malloc arena; hblkhd: bytes in mmap'd blocks bypassing it.
#if REKS_HAVE_MALLINFO2
    const struct mallinfo2 mi = mallinfo2();
    return static_cast<std::uint64_t>(mi.uordblks) + static_cast<std::uint64_t>(mi.hblkhd);
#else
    std::uint64_t arena = 0, mmapped = 0;
    if (!arena_in_use(arena, mmapped)) return 0;
    return arena + mmapped;
#endif
#endif
}

}  // namespace reks
}  // namespace psi
