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

#include <sys/resource.h>

#if defined(__APPLE__)
#include <mach/mach.h>
#include <malloc/malloc.h>
#else
#include <malloc.h>
#include <unistd.h>
#include <cstdio>
#endif

namespace psi {
namespace reks {

#if defined(__APPLE__)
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
#endif

std::uint64_t rss_now() {
#if defined(__APPLE__)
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

std::uint64_t rss_peak() {
#if defined(__APPLE__)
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
#if defined(__APPLE__)
    malloc_statistics_t st;
    malloc_zone_statistics(nullptr, &st);
    return static_cast<std::uint64_t>(st.size_in_use);
#else
    // uordblks: bytes in the malloc arena; hblkhd: bytes in mmap'd blocks bypassing it.
    const struct mallinfo2 mi = mallinfo2();
    return static_cast<std::uint64_t>(mi.uordblks) + static_cast<std::uint64_t>(mi.hblkhd);
#endif
}

}  // namespace reks
}  // namespace psi
