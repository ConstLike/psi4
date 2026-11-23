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

/// Grid-direct weighted potentials, f_xc response and XC nuclear gradient of
/// microstate ensembles (MicrostateXC::compute_patterns, compute_response,
/// compute_gradient). Every density is rank-structured over the occupied MO window,
/// so a block costs O(npoints x nlocal x n_p) in DGEMMs plus pointwise work per
/// microstate; no AO-dense density is ever formed, and an AO potential only for the
/// patterns that ask for one.

#include "reks_xc.h"
#include "reks_cassette.h"
#include "reks_xc_kernels.h"
#include "reks_report_level.h"
#include "reks_stage.h"

#include "psi4/libfock/cubature.h"
#include "psi4/libfock/points.h"
#include "psi4/libfock/v.h"
#include "psi4/libfunctional/functional.h"
#include "psi4/libfunctional/superfunctional.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/vector.h"
#include "psi4/liboptions/liboptions.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/libpsi4util.h"
#include "psi4/libpsi4util/process.h"
#include "psi4/libqt/qt.h"
#include "psi4/psi4-dec.h"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <mutex>
#include <numeric>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace psi {
namespace reks {
namespace xc {

using namespace vmicro;

namespace {

/// build(t) for t in [0, n), run in an n-thread region by thread t (static schedule,
/// chunk 1), so the pages build(t) first touches sit on the NUMA node of the thread
/// that owns slot t in the sweeps. An exception stays inside the region; the one of
/// the lowest t is rethrown after it.
template <class Build>
void build_on_threads(int n, Build&& build) {
    std::vector<std::exception_ptr> errors(n);
#pragma omp parallel for schedule(static, 1) num_threads(n)
    for (int t = 0; t < n; ++t) {
        try {
            build(t);
        } catch (...) {
            errors[t] = std::current_exception();
        }
    }
    for (const std::exception_ptr& e : errors)
        if (e) std::rethrow_exception(e);
}

/// A microstate set resolved for one sweep: the microstates in use (L_use), their
/// full-length occupation strings (core ones, then the active occupations) interned
/// over both spins, and the distinct (str_a, str_b) keys in first-seen order.
/// str_a / str_b / key_of are -1 for microstates not in use.
struct SetView {
    int n_micro = 0;
    int Ncore = 0;
    int nact = 0;
    int n_p = 0;
    /// The microstates in use, ordered by (str_a, str_b): microstates of one key are
    /// consecutive.
    std::vector<int> L_use;
    std::vector<std::vector<double>> string_occ;
    std::vector<int> str_a, str_b;
    int n_strings = 0;
    /// Nonzero string incidence over the orbital classes: string s holds the terms
    /// [term_off[s], term_off[s + 1]) of terms, the core (class 0, occ 1) first, then every
    /// active orbital i with a nonzero occupation as class 1 + i.
    std::vector<ClassTerm> terms;
    std::vector<int> term_off;
    std::vector<std::pair<int, int>> keys;
    std::vector<int> key_of;
    /// Canonical orientation of key k: the lexicographically smaller string first.
    std::pair<int, int> canonical(int k, bool& swapped) const {
        const auto& key = keys[k];
        swapped = !(string_occ[key.first] <= string_occ[key.second]);
        return swapped ? std::make_pair(key.second, key.first) : key;
    }
    /// Unique code of a string pair: first n_strings + second.
    int64_t pair_code(const std::pair<int, int>& c) const { return (int64_t)c.first * n_strings + c.second; }
    /// The class terms of string s; without core the core term is left out (a sweep whose
    /// core class is empty: its pieces are zero and its class rows are never read).
    ClassTerms class_terms(int s, bool core) const {
        const int b = term_off[s] + (core ? 0 : 1);
        return {terms.data() + b, term_off[s + 1] - b};
    }
};

/// One set of rows as its own single class (class 0, occ 1): with it class_trial_density
/// scales a ready trial row, tr = wl S + tc, and class_fold adds into a run buffer,
/// buf += weight src + add.
const ClassTerm kSelfTerm = {0, 1.0};
const ClassTerms kSelf = {&kSelfTerm, 1};

/// Zeroes the first npoints of n consecutive rows of max_points.
inline void zero_rows(double* rows, size_t n, int max_points, int npoints) {
    for (size_t r = 0; r < n; ++r) std::fill(rows + r * max_points, rows + r * max_points + npoints, 0.0);
}

/// Row sets [n][ng][max_points] summed over a run of microstates with one alpha string,
/// one set per column or target: get(i) zeroes set i on its first write in the run, fold(i)
/// adds it into the classes of the run's string (class_fold at unit weight) and closes it.
struct RunRows {
    double* base = nullptr;
    int ng = 0;
    int max_points = 0;
    std::vector<char> on;

    RunRows(double* b, int n, int g, int mp) : base(b), ng(g), max_points(mp), on(n, 0) {}
    double* row(int i) const { return base + (size_t)i * ng * max_points; }
    double* get(int i, int npoints) {
        if (!on[i]) {
            zero_rows(row(i), ng, max_points, npoints);
            on[i] = 1;
        }
        return row(i);
    }
    void fold(int i, int npoints, const ClassTerms& terms, double* acc, size_t cls_stride) {
        if (on[i]) class_fold(npoints, ng, max_points, terms, row(i), acc, cls_stride);
        on[i] = 0;
    }
};

/// Resolves the set for the microstates flagged in use (every one when use is null).
SetView view_set(const MicrostateSet& set, int nbf, const std::vector<char>* use, const char* who) {
    SetView v;
    v.n_micro = static_cast<int>(set.occ_a.size());
    v.Ncore = set.Ncore;
    v.nact = set.nact;
    v.n_p = set.Ncore + set.nact;
    if (!set.Ca) throw PSIEXCEPTION(std::string(who) + ": the set carries no MO basis.");
    if (set.Ca->rowspi()[0] != nbf) throw PSIEXCEPTION(std::string(who) + ": Ca row count must equal nbf.");
    if (set.Ncore < 0 || set.nact < 0 || v.n_p > set.Ca->colspi()[0])
        throw PSIEXCEPTION(std::string(who) + ": occupied window [0, Ncore+nact) exceeds nmo.");
    if (set.occ_b.size() != set.occ_a.size())
        throw PSIEXCEPTION(std::string(who) + ": occ_a and occ_b must list the same microstates.");
    for (int L = 0; L < v.n_micro; ++L)
        if (!use || (*use)[L]) v.L_use.push_back(L);
    const int n_use = static_cast<int>(v.L_use.size());
    std::vector<std::vector<double>> occ_a(n_use), occ_b(n_use);
    for (int j = 0; j < n_use; ++j) {
        const int L = v.L_use[j];
        if ((int)set.occ_a[L].size() != set.nact || (int)set.occ_b[L].size() != set.nact)
            throw PSIEXCEPTION(std::string(who) + ": every occupation string must have nact entries.");
        occ_a[j].assign(v.n_p, 1.0);
        occ_b[j].assign(v.n_p, 1.0);
        std::copy(set.occ_a[L].begin(), set.occ_a[L].end(), occ_a[j].begin() + set.Ncore);
        std::copy(set.occ_b[L].begin(), set.occ_b[L].end(), occ_b[j].begin() + set.Ncore);
    }
    std::vector<int> sa, sb;
    intern_strings(occ_a, occ_b, v.string_occ, sa, sb);
    v.n_strings = static_cast<int>(v.string_occ.size());
    v.str_a.assign(v.n_micro, -1);
    v.str_b.assign(v.n_micro, -1);
    for (int j = 0; j < n_use; ++j) {
        v.str_a[v.L_use[j]] = sa[j];
        v.str_b[v.L_use[j]] = sb[j];
    }
    std::sort(v.L_use.begin(), v.L_use.end(), [&v](int x, int y) {
        return std::make_pair(v.str_a[x], v.str_b[x]) < std::make_pair(v.str_a[y], v.str_b[y]);
    });
    // Equal keys are consecutive in the sorted order: a key is the last one or new.
    v.key_of.assign(v.n_micro, -1);
    for (int L : v.L_use) {
        const std::pair<int, int> key{v.str_a[L], v.str_b[L]};
        if (v.keys.empty() || v.keys.back() != key) v.keys.push_back(key);
        v.key_of[L] = static_cast<int>(v.keys.size()) - 1;
    }
    v.term_off.assign(1, 0);
    for (int s = 0; s < v.n_strings; ++s) {
        v.terms.push_back({0, 1.0});
        for (int i = 0; i < set.nact; ++i) {
            const double occ = v.string_occ[s][set.Ncore + i];
            if (occ != 0.0) v.terms.push_back({1 + i, occ});
        }
        v.term_off.push_back(static_cast<int>(v.terms.size()));
    }
    return v;
}

/// Preconditions of every microstate sweep: C1 symmetry of the MO basis, no VV10, no GRAC
/// (its shift enters the first derivatives of a deriv-1 call only).
void check_functional(const SuperFunctional& functional, const SharedMatrix& Ca, const char* who) {
    if (Ca && Ca->nirrep() != 1) throw PSIEXCEPTION(std::string(who) + ": symmetry not supported; REKS runs C1.");
    if (functional.needs_vv10()) throw PSIEXCEPTION(std::string(who) + ": VV10 not supported.");
    if (functional.needs_grac()) throw PSIEXCEPTION(std::string(who) + ": GRAC not supported.");
}

/// First derivatives of a functional call per (alpha, beta) pair, in eval slab order.
std::vector<const char*> potential_names(int ansatz) {
    std::vector<const char*> names = {"V", "V_RHO_A", "V_RHO_B"};
    if (ansatz >= 1) names.insert(names.end(), {"V_GAMMA_AA", "V_GAMMA_AB", "V_GAMMA_BB"});
    if (ansatz >= 2) names.insert(names.end(), {"V_TAU_A", "V_TAU_B"});
    return names;
}

/// Values of potential_names: 3 (LDA), 6 (GGA), 8 (meta-GGA).
int potential_value_count(int ansatz) { return (ansatz >= 2) ? 8 : (ansatz >= 1) ? 6 : 3; }

/// A memo handed to a sweep must have been built on this grid and functional: its table
/// laid out over every block at one of the functional's record widths.
void check_memo(const MicrostateKernelMemo* memo, size_t nblocks, int ansatz, const char* who) {
    if (!memo) return;
    if (memo->kernel.block_offset.size() != nblocks)
        throw PSIEXCEPTION(std::string(who) + ": the memo does not match this grid.");
    if (memo->kernel.width != memo_record_width(ansatz, false) && memo->kernel.width != memo_record_width(ansatz, true))
        throw PSIEXCEPTION(std::string(who) + ": the memo does not match this functional.");
}

/// Payload of one response column: whether it carries the rank-structured part (w, CY_occ),
/// the carrier aggregates A^{L,s} by slot 2L + s, and the microstates it touches (a pair
/// with neither contributes nothing); L_on accumulates the touched microstates over columns.
void resolve_response_column(const ResponseColumn& col, int n_micro, int nbf, int n_p, int nact, const char* who,
                             std::vector<const double*>& A_of, std::vector<char>& pair_on, std::vector<char>& L_on,
                             char& has_Z) {
    if (!col.w.empty() && (int)col.w.size() != n_micro)
        throw PSIEXCEPTION(std::string(who) + ": column weights must be empty or one per set microstate.");
    if (col.CY_occ && (col.CY_occ->rowspi()[0] != nbf || col.CY_occ->colspi()[0] < n_p))
        throw PSIEXCEPTION(std::string(who) + ": CY_occ must be nbf x (>= Ncore+nact).");
    has_Z = (!col.w.empty() && col.CY_occ) ? 1 : 0;
    A_of.assign(2 * (size_t)n_micro, nullptr);
    pair_on.assign(n_micro, 0);
    for (const auto& car : col.carriers) {
        if (car.L < 0 || car.L >= n_micro || car.spin < 0 || car.spin > 1 || (int)car.A.size() != nact * nact)
            throw PSIEXCEPTION(std::string(who) + ": carrier must name a set microstate, a spin, "
                               "and a nact x nact block.");
        const size_t slot = 2 * (size_t)car.L + car.spin;
        if (A_of[slot]) throw PSIEXCEPTION(std::string(who) + ": one carrier aggregate per (column, L, spin).");
        for (int p = 0; p < nact; ++p)
            for (int q = p + 1; q < nact; ++q)
                if (car.A[(size_t)p * nact + q] != car.A[(size_t)q * nact + p])
                    throw PSIEXCEPTION(std::string(who) + ": a carrier aggregate must be symmetric.");
        A_of[slot] = car.A.data();
    }
    for (int L = 0; L < n_micro; ++L) {
        const bool z = has_Z && col.w[L] != 0.0;
        pair_on[L] = (z || A_of[2 * L] || A_of[2 * L + 1]) ? 1 : 0;
        if (pair_on[L]) L_on[L] = 1;
    }
}

/// The carriers of one column in sweep order (L_use order, alpha before beta): the
/// aggregate of every carrier, the carrier index of every (L, spin) slot (-1: none) and the
/// prefix count cum[j] of carriers on the first j microstates of L_use.
struct CarrierPlan {
    std::vector<const double*> A;
    std::vector<int> index;
    std::vector<int> cum;
};

CarrierPlan plan_carriers(const SetView& v, const std::vector<const double*>& A_of) {
    CarrierPlan plan;
    plan.index.assign(2 * (size_t)v.n_micro, -1);
    plan.cum.assign(v.L_use.size() + 1, 0);
    for (size_t j = 0; j < v.L_use.size(); ++j) {
        const int L = v.L_use[j];
        for (int s = 0; s < 2; ++s) {
            const double* A = A_of[2 * (size_t)L + s];
            if (!A) continue;
            plan.index[2 * (size_t)L + s] = static_cast<int>(plan.A.size());
            plan.A.push_back(A);
        }
        plan.cum[j + 1] = static_cast<int>(plan.A.size());
    }
    return plan;
}

/// Carrier trial densities are formed per range of consecutive L_use microstates holding at
/// most this many carriers over all columns (one microstate at least), which bounds the
/// per-thread carrier table to kCarrierSlots x ng doubles per point (ng coefficient channels).
constexpr int kCarrierSlots = 512;

/// Splits L_use into ranges [j0, j1) by the carrier prefix counts of every column; every
/// range holds at most max_slots carriers in total unless a single microstate exceeds it.
/// n_slots receives the largest carrier count of a range (the carrier table height).
std::vector<std::pair<int, int>> carrier_ranges(const std::vector<CarrierPlan>& plans, int n_use, int max_slots,
                                                int& n_slots) {
    std::vector<std::pair<int, int>> ranges;
    n_slots = 0;
    auto count = [&](int j0, int j1) {
        int n = 0;
        for (const auto& p : plans) n += p.cum[j1] - p.cum[j0];
        return n;
    };
    int j0 = 0;
    while (j0 < n_use) {
        int j1 = j0 + 1;
        while (j1 < n_use && count(j0, j1 + 1) <= max_slots) ++j1;
        n_slots = std::max(n_slots, count(j0, j1));
        ranges.emplace_back(j0, j1);
        j0 = j1;
    }
    return ranges;
}

/// The carriers of a sweep's columns: the plan of every column, the ranges of L_use
/// (carrier_ranges with kCarrierSlots; n_slots the largest range) and the packed aggregates
/// (reks::block_to_span, npk entries) of every column's carriers in range order: range ri
/// holds the slots [first[ri], first[ri + 1]) of Apack [slot][npk], column c's carriers of
/// the range in sweep order from slot first[ri] + off[ri * ncols + c].
struct CarrierSweep {
    std::vector<CarrierPlan> plans;
    std::vector<std::pair<int, int>> ranges;
    int n_slots = 0;
    int npk = 0;
    std::vector<double> Apack;
    std::vector<int> first, off;

    CarrierSweep(const SetView& v, const std::vector<std::vector<const double*>>& A_of) {
        for (const auto& A : A_of) plans.push_back(plan_carriers(v, A));
        ranges = carrier_ranges(plans, static_cast<int>(v.L_use.size()), kCarrierSlots, n_slots);
        npk = packed_pair_count(v.nact);
        size_t total = 0;
        for (const auto& p : plans) total += p.A.size();
        Apack.resize(total * npk);
        first.push_back(0);
        double* dst = Apack.data();
        for (const auto& rg : ranges) {
            int n = 0;
            for (const auto& p : plans) {
                off.push_back(n);
                for (int k = p.cum[rg.first]; k < p.cum[rg.second]; ++k, ++n, dst += npk)
                    block_to_span(p.A[k], v.nact, dst, 1);
            }
            first.push_back(first.back() + n);
        }
    }
    const double* range(size_t ri) const { return Apack.data() + (size_t)first[ri] * npk; }
    int count(size_t ri) const { return first[ri + 1] - first[ri]; }
    /// Carriers of column c in range ri, and the first of their slots within the range.
    int count(size_t ri, size_t c) const {
        return plans[c].cum[ranges[ri].second] - plans[c].cum[ranges[ri].first];
    }
    int offset(size_t ri, size_t c) const { return off[ri * plans.size() + c]; }
};

/// One thread's carrier table tcar [slot][ng][npoints] on a block: begin_range forms the
/// carrier trial densities of range ri (carrier_trials over the block's carrier_products X);
/// slot(c, L, s) is the row of carrier (c, L, s) in the current range, null when column c
/// has no carrier there; row(o) the row of range slot o.
struct CarrierCursor {
    const CarrierSweep& sw;
    double* tcar;
    std::vector<int> slot_off;
    size_t ldt = 0;

    CarrierCursor(const CarrierSweep& s, double* t) : sw(s), tcar(t), slot_off(s.plans.size(), 0) {}
    void begin_range(size_t ri, int ng, int npoints, const double* X) {
        ldt = (size_t)ng * npoints;
        const int j0 = sw.ranges[ri].first;
        for (size_t c = 0; c < sw.plans.size(); ++c) slot_off[c] = sw.offset(ri, c) - sw.plans[c].cum[j0];
        carrier_trials(sw.count(ri), sw.npk, ng, npoints, sw.range(ri), X, tcar);
    }
    double* slot(int c, int L, int s) const {
        const int k = sw.plans[c].index[2 * (size_t)L + s];
        return (k >= 0) ? tcar + (size_t)(slot_off[c] + k) * ldt : nullptr;
    }
    double* row(int o) const { return tcar + (size_t)o * ldt; }
};

/// The block's string densities: core partial sums once (the square-gradient sum
/// raw), then every distinct string, or only the strings listed in ids (tau = 0.5 x the
/// sum).
void block_string_densities(int npoints, int ansatz, const SetView& v, const std::vector<double>& core_occ,
                            double** chi, double** chix, double** chiy, double** chiz,
                            const StringDensities& sd, const std::vector<int>* ids) {
    const MicrostateChannelSums core = sd.row(v.n_strings, ansatz);
    accumulate_microstate_rho_channel(npoints, 0, v.Ncore, ansatz, 1.0, 1.0, core_occ.data(),
                                      chi, chix, chiy, chiz, MicrostateChannelSums(), core);
    const int n = ids ? static_cast<int>(ids->size()) : v.n_strings;
    for (int j = 0; j < n; ++j) {
        const int s = ids ? (*ids)[j] : j;
        accumulate_microstate_rho_channel(npoints, v.Ncore, v.n_p, ansatz, 1.0, 0.5,
                                          v.string_occ[s].data(), chi, chix, chiy, chiz, core,
                                          sd.row(s, ansatz));
    }
}

/// Routes of the kernel slices (KernelSlice order) into slice s of every pair's region.
std::vector<OutputRoute> kernel_slice_routes(int nslices, const std::vector<double*>& base) {
    std::vector<OutputRoute> routes(nslices);
    for (int s = 0; s < nslices; ++s) routes[s] = {kernel_slice_name(s), s, &base};
    return routes;
}

/// Routes of the outputs names into slices slice0.. of every pair's region.
std::vector<OutputRoute> name_routes(const std::vector<const char*>& names, int slice0,
                                     const std::vector<double*>& base) {
    std::vector<OutputRoute> routes(names.size());
    for (size_t r = 0; r < names.size(); ++r) routes[r] = {names[r], slice0 + static_cast<int>(r), &base};
    return routes;
}

/// The strings of the pairs a and b, sorted and distinct: the rows of the exchange table
/// the pairs read.
std::vector<int> pair_strings(const std::vector<std::pair<int, int>>& a, const std::vector<std::pair<int, int>>& b) {
    std::vector<int> ids;
    for (const auto* pairs : {&a, &b})
        for (const auto& pr : *pairs) {
            ids.push_back(pr.first);
            ids.push_back(pr.second);
        }
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    return ids;
}

/// Kernel source of one key in use: a memo kernel record (possibly through the mirror) or
/// an on-the-fly slot evaluated per block.
struct KeyRef {
    int slab = -1;
    int eval = -1;
    bool swapped = false;
};

/// Resolves every key of the view against the memo (null: nothing memoized); keys without
/// a slab share on-the-fly slots by canonical pair, listed in eval_pairs.
std::vector<KeyRef> resolve_keys(const SetView& v, const MicrostateKernelMemo* memo, const char* who,
                                 std::vector<std::pair<int, int>>& eval_pairs) {
    std::vector<KeyRef> key_ref(v.keys.size());
    eval_pairs.clear();
    // Slot of every canonical pair met so far, by pair_code.
    std::unordered_map<int64_t, int> slot_of;
    for (int k = 0; k < (int)v.keys.size(); ++k) {
        bool swapped = false;
        const auto c = v.canonical(k, swapped);
        key_ref[k].swapped = swapped;
        if (memo) {
            bool mirror = false;
            key_ref[k].slab = memo->kernel.find(v.string_occ[c.first], v.string_occ[c.second], mirror);
            if (key_ref[k].slab >= 0 && mirror)
                throw PSIEXCEPTION(std::string(who) + ": memo key orientation is not canonical.");
        }
        if (key_ref[k].slab < 0) {
            const auto [it, added] = slot_of.try_emplace(v.pair_code(c), static_cast<int>(eval_pairs.size()));
            if (added) eval_pairs.push_back(c);
            key_ref[k].eval = it->second;
        }
    }
    return key_ref;
}

/// Basis values of one block: phi and, as far as the sweep asked, its gradient and hessian;
/// the MO values of the occupied window chi = phi Ca[:, 0:n_p) with their gradient (chix,
/// chiy, chiz null for LDA).
struct BlockBasis {
    int npoints = 0;
    int nlocal = 0;
    int coll_funcs = 0;
    double** phi = nullptr;
    double** phi_d[3] = {nullptr, nullptr, nullptr};
    double** phi_dd[3][3] = {{nullptr, nullptr, nullptr}, {nullptr, nullptr, nullptr}, {nullptr, nullptr, nullptr}};
    double** chi = nullptr;
    double** chix = nullptr;
    double** chiy = nullptr;
    double** chiz = nullptr;
    /// Seconds the string densities took.
    double t_strings = 0.0;
};

/// Where a sweep's chi lands on a block: the thread's own [ng][max_points][n_p] buffer
/// with its row pointers, or, for a block the chi cache covers, the cache slice (read
/// when the cache is filled, formed into it otherwise).
struct ChiSlot {
    double* scratch = nullptr;
    double** rows = nullptr;
    MicrostateChiCache* cache = nullptr;
};

/// Per-block prologue of every microstate sweep: the collocation (from the cache unless
/// forced; phi_deriv 0 = phi, 1 = with its gradient, 2 = with its hessian), chi over the
/// occupied window at the functional's ansatz (slot), and the string densities (of every
/// string, or of the strings in ids).
BlockBasis block_prologue(PointFunctions& pworker, const std::shared_ptr<BlockOPoints>& block, size_t Q, int ansatz,
                          int phi_deriv, bool force_compute, const SetView& v, const std::vector<double>& core_occ,
                          double** Ca_p, double** Cloc, const ChiSlot& slot, const StringDensities& sd,
                          const std::vector<int>* ids = nullptr) {
    BlockBasis b;
    b.npoints = block->npoints();
    const auto& function_map = block->functions_local_to_global();
    b.nlocal = static_cast<int>(function_map.size());
    pworker.prepare_basis_only(block, force_compute);
    auto phi_mat = pworker.basis_value("PHI");
    b.coll_funcs = phi_mat->ncol();
    b.phi = phi_mat->pointer();
    if (phi_deriv >= 1) {
        b.phi_d[0] = pworker.basis_value("PHI_X")->pointer();
        b.phi_d[1] = pworker.basis_value("PHI_Y")->pointer();
        b.phi_d[2] = pworker.basis_value("PHI_Z")->pointer();
    }
    if (phi_deriv >= 2) {
        double** phi_xx = pworker.basis_value("PHI_XX")->pointer();
        double** phi_xy = pworker.basis_value("PHI_XY")->pointer();
        double** phi_xz = pworker.basis_value("PHI_XZ")->pointer();
        double** phi_yy = pworker.basis_value("PHI_YY")->pointer();
        double** phi_yz = pworker.basis_value("PHI_YZ")->pointer();
        double** phi_zz = pworker.basis_value("PHI_ZZ")->pointer();
        b.phi_dd[0][0] = phi_xx; b.phi_dd[0][1] = phi_xy; b.phi_dd[0][2] = phi_xz;
        b.phi_dd[1][0] = phi_xy; b.phi_dd[1][1] = phi_yy; b.phi_dd[1][2] = phi_yz;
        b.phi_dd[2][0] = phi_xz; b.phi_dd[2][1] = phi_yz; b.phi_dd[2][2] = phi_zz;
    }
    const int ng = (ansatz >= 1) ? 4 : 1;
    double* base = slot.scratch;
    bool form = true;
    if (slot.cache && Q < slot.cache->n_blocks) {
        base = slot.cache->values.data() + slot.cache->block_offset[Q];
        form = !slot.cache->filled;
    }
    double** view[4];
    chi_rows(base, ng, b.npoints, v.n_p, slot.rows, view);
    b.chi = view[0];
    b.chix = view[1];
    b.chiy = view[2];
    b.chiz = view[3];
    // Cloc (the window's local AO rows) is read by the sweeps' own contractions too, so
    // it is gathered whether or not the cache spares the products.
    gather_local_rows(b.nlocal, v.n_p, function_map, Ca_p, Cloc, 0);
    if (form)
        chi_from_cloc(b.npoints, b.nlocal, v.n_p, ansatz, b.coll_funcs, b.phi, b.phi_d[0], b.phi_d[1], b.phi_d[2],
                      Cloc, b.chi, b.chix, b.chiy, b.chiz);
    const auto mark = std::chrono::steady_clock::now();
    block_string_densities(b.npoints, ansatz, v, core_occ, b.chi, b.chix, b.chiy, b.chiz, sd, ids);
    b.t_strings = seconds_since(mark);
    return b;
}

/// lam = phi CY_occ of ncols response columns side by side on a block over the occupied
/// window [lo, lo + n): column c's CY_occ columns of the window (null columns are skipped
/// and left as they were, never read) gathered into columns [c n, (c+1) n) of ClocY, one
/// product per basis component into lam4 [ng][npoints][ncols n] (row pointers rows;
/// view = value, x, y, z as in chi_rows).
void build_column_lam(int npoints, int nlocal, int lo, int n, int ansatz, int coll_funcs, int ncols,
                      double** const* CY_p, const std::vector<int>& function_map, double** phi, double** phix,
                      double** phiy, double** phiz, double** ClocY, double* lam4, double** rows, double*** view) {
    const int ng = (ansatz >= 1) ? 4 : 1;
    const int width = ncols * n;
    for (int c = 0; c < ncols; ++c)
        if (CY_p[c]) gather_local_rows(nlocal, n, function_map, CY_p[c], ClocY, c * n, lo);
    chi_rows(lam4, ng, npoints, width, rows, view);
    chi_from_cloc(npoints, nlocal, width, ansatz, coll_funcs, phi, phix, phiy, phiz, ClocY, view[0], view[1], view[2],
                  view[3]);
}

// Nuclear gradient of one class-coefficient set on a block. A set holds per class the point
// coefficients (c0, c, c_t) = (0.5 w v_rho, w vec, w v_tau) summed over its microstates and
// spins with the class occupations (the pattern convention of compute_patterns); with the
// orbital rows
//   T[P][o]    = -4 c0 X_o - 2 c . grad X_o,
//   Q_d[P][o]  = -2 (c_d X_o + c_t d_d X_o),
// orbital o reading class 0 (core) for o < Ncore and class 1 + (o - Ncore) beyond, the AO rows
//   U1 = T Cloc^T (term 1, against grad phi),   T2_d = Q_d Cloc^T (term 2, against the AO hessian)
// bin to the atoms (gradient_bin). The core class is shared by every core orbital, so its
// part of U1 / T2 comes from the block tables K0 = chi_core Cloc_core^T, Kd = (d_d chi_core)
// Cloc_core^T (gradient_core_tables):
//   U1_core = -4 c0 K0 - 2 c . Kd,   T2_d,core = -2 (c_d K0 + c_t Kd).

/// Orbital rows T, Q (above) of the orbitals [o_lo, n_p) from the class set (class stride
/// cls_stride, channel g at g max_points; core the core class, act the first active class)
/// and the orbital values X (columns x0 + o) with their gradient Xd; add false writes, true
/// adds. T has npoints rows, Q 3 npoints (component d at rows d npoints), both of stride >= n_p.
inline void gradient_orbital_rows(int npoints, int o_lo, int Ncore, int n_p, int ansatz, int max_points,
                                  const double* core, const double* act, size_t cls_stride, double** X,
                                  double** const* Xd, int x0, bool add, double** T, double** Q) {
    for (int P = 0; P < npoints; ++P) {
        for (int o = o_lo; o < n_p; ++o) {
            const double* a = ((o < Ncore) ? core : act + (size_t)(o - Ncore) * cls_stride) + P;
            const double x = X[P][x0 + o];
            double t = -4.0 * a[0] * x;
            if (ansatz >= 1) {
                for (int d = 0; d < 3; ++d) {
                    const double ad = a[(size_t)(1 + d) * max_points];
                    const double xd = Xd[d][P][x0 + o];
                    t -= 2.0 * ad * xd;
                    double q = ad * x;
                    if (ansatz >= 2) q += a[(size_t)4 * max_points] * xd;
                    double& qo = Q[(size_t)d * npoints + P][o];
                    qo = add ? qo - 2.0 * q : -2.0 * q;
                }
            }
            T[P][o] = add ? T[P][o] + t : t;
        }
    }
}

/// K0 and Kd of the block (rows d npoints + P of K, d = 0 the value, 1..3 the gradient;
/// stride max_functions): one product over the stacked chi rows (chi_rows layout, stride
/// n_p) and the core columns of Cloc.
inline void gradient_core_tables(int npoints, int nlocal, int Ncore, int n_p, int ansatz, double** chi,
                                 double** Cloc, int max_functions, double** K) {
    C_DGEMM('N', 'T', basis_channel_count(ansatz) * npoints, nlocal, Ncore, 1.0, chi[0], n_p, Cloc[0], n_p, 0.0,
            K[0], max_functions);
}

/// U1 and T2 of one class set: the core class part from K (none when Ncore == 0), then the
/// orbital rows [o0, n_p) of T, Q (stride n_p) against the Cloc columns [o0, n_p) added.
/// U1, T2 and K have stride max_functions.
inline void gradient_ao_rows(int npoints, int nlocal, int Ncore, int n_p, int o0, int ansatz, int max_points,
                             int max_functions, const double* core, double** K, double** T, double** Q, double** Cloc,
                             double** U1, double** T2) {
    if (Ncore > 0) {
        const double* c0 = core;
        for (int P = 0; P < npoints; ++P) {
            const double* k0 = K[P];
            double* u = U1[P];
            const double a0 = -4.0 * c0[P];
            if (ansatz < 1) {
                for (int k = 0; k < nlocal; ++k) u[k] = a0 * k0[k];
                continue;
            }
            const double* kx = K[(size_t)npoints + P];
            const double* ky = K[(size_t)2 * npoints + P];
            const double* kz = K[(size_t)3 * npoints + P];
            const double ax = -2.0 * c0[(size_t)max_points + P];
            const double ay = -2.0 * c0[(size_t)2 * max_points + P];
            const double az = -2.0 * c0[(size_t)3 * max_points + P];
            for (int k = 0; k < nlocal; ++k) u[k] = a0 * k0[k] + ax * kx[k] + ay * ky[k] + az * kz[k];
            const double at = (ansatz >= 2) ? -2.0 * c0[(size_t)4 * max_points + P] : 0.0;
            const double* kd[3] = {kx, ky, kz};
            const double ad[3] = {ax, ay, az};
            for (int d = 0; d < 3; ++d) {
                double* t2 = T2[(size_t)d * npoints + P];
                if (ansatz >= 2) {
                    for (int k = 0; k < nlocal; ++k) t2[k] = ad[d] * k0[k] + at * kd[d][k];
                } else {
                    for (int k = 0; k < nlocal; ++k) t2[k] = ad[d] * k0[k];
                }
            }
        }
    }
    const int nrow = n_p - o0;
    if (nrow <= 0) return;
    const double beta = (Ncore > 0) ? 1.0 : 0.0;
    C_DGEMM('N', 'T', npoints, nlocal, nrow, 1.0, T[0] + o0, n_p, Cloc[0] + o0, n_p, beta, U1[0], max_functions);
    if (ansatz >= 1)
        C_DGEMM('N', 'T', 3 * npoints, nlocal, nrow, 1.0, Q[0] + o0, n_p, Cloc[0] + o0, n_p, beta, T2[0],
                max_functions);
}

/// Bins the elementwise contraction
///   v_d[P][k] = U1[P][k] d_d phi[P][k] + sum_{d1} T2_{d1}[P][k] d_{d1} d_d phi[P][k]
/// (the T2 terms for GGA / meta-GGA; U1, T2 of stride max_functions) into G: column sums to
/// the function centers (basis-derivative part) and minus the row sums to every point's
/// parent atom (rigid translation of the point with its atom). colsum holds 3 nlocal.
inline void gradient_bin(int npoints, int nlocal, int ansatz, int max_functions, double** U1, double** T2,
                         double** const* phi_d, double** const (*phi_dd)[3], int coll_funcs,
                         const std::vector<int>& function_map, const std::vector<int>& center_of, const int* parent,
                         double* colsum, double** G) {
    double* cs[3] = {colsum, colsum + nlocal, colsum + (size_t)2 * nlocal};
    std::fill(colsum, colsum + (size_t)3 * nlocal, 0.0);
    const size_t comp = (size_t)npoints * max_functions;
    for (int P = 0; P < npoints; ++P) {
        const size_t row = (size_t)P * max_functions;
        const size_t brow = (size_t)P * coll_funcs;
        const double* u = U1[0] + row;
        const double* b[3] = {phi_d[0][0] + brow, phi_d[1][0] + brow, phi_d[2][0] + brow};
        double rs[3] = {0.0, 0.0, 0.0};
        if (ansatz < 1) {
            for (int k = 0; k < nlocal; ++k) {
                for (int d = 0; d < 3; ++d) {
                    const double v = u[k] * b[d][k];
                    cs[d][k] += v;
                    rs[d] += v;
                }
            }
        } else {
            const double* t[3] = {T2[0] + row, T2[0] + comp + row, T2[0] + 2 * comp + row};
            const double* h[3][3];
            for (int d1 = 0; d1 < 3; ++d1)
                for (int d = 0; d < 3; ++d) h[d1][d] = phi_dd[d1][d][0] + brow;
            for (int k = 0; k < nlocal; ++k) {
                const double uk = u[k], t0 = t[0][k], t1 = t[1][k], t2 = t[2][k];
                for (int d = 0; d < 3; ++d) {
                    const double v = uk * b[d][k] + t0 * h[0][d][k] + t1 * h[1][d][k] + t2 * h[2][d][k];
                    cs[d][k] += v;
                    rs[d] += v;
                }
            }
        }
        for (int d = 0; d < 3; ++d) G[parent[P]][d] -= rs[d];
    }
    for (int d = 0; d < 3; ++d)
        for (int k = 0; k < nlocal; ++k) G[center_of[function_map[k]]][d] += cs[d][k];
}

/// Partition-weight response of one block: the stored weight is w_P = lambda_P w_nuc(r_P), so
///   G_t += sum_P (w_P / w_nuc) I_t(P) d w_nuc / dR
/// for the n integrands I_t (row t at I + t ldi), the derivative of every point evaluated once.
inline void weight_gradient_block(int npoints, const double* x, const double* y, const double* z, const double* w,
                                  const int* parent, int natom, int n, const double* I, size_t ldi,
                                  const BeckeWeightDerivatives& wengine, double* dw, BeckeWeightScratch& bscratch,
                                  double** const* G) {
    for (int P = 0; P < npoints; ++P) {
        if (w[P] == 0.0) continue;
        bool any = false;
        for (int t = 0; t < n && !any; ++t) any = (I[(size_t)t * ldi + P] != 0.0);
        if (!any) continue;
        const double wnuc = wengine.weight_derivative(x[P], y[P], z[P], parent[P], dw, bscratch);
        if (wnuc == 0.0) continue;
        for (int t = 0; t < n; ++t) {
            const double It = I[(size_t)t * ldi + P];
            if (It == 0.0) continue;
            const double lam_eps = (w[P] / wnuc) * It;
            double** Gp = G[t];
            for (int B = 0; B < natom; ++B) {
                Gp[B][0] += lam_eps * dw[3 * B + 0];
                Gp[B][1] += lam_eps * dw[3 * B + 1];
                Gp[B][2] += lam_eps * dw[3 * B + 2];
            }
        }
    }
}

}  // namespace

MicrostateXC::MicrostateXC(std::shared_ptr<VBase> host, Options& options)
    : host_(host),
      primary_(host->basis()),
      grid_(host->grid()),
      point_workers_(host->properties()),
      functional_(host->functional()->build_polarized()) {
    if (!grid_ || point_workers_.empty())
        throw PSIEXCEPTION("MicrostateXC: the host potential must be initialized.");
    num_threads_ = static_cast<int>(point_workers_.size());
    nbf_ = primary_->nbf();
    v2_rho_cutoff_ = options["DFT_V2_RHO_CUTOFF"].has_changed() ? options.get_double("DFT_V2_RHO_CUTOFF")
                                                                : functional_->density_tolerance();

    std::shared_ptr<SuperFunctional> x, c;
    if (!functional_->split_xc(x, c)) {
        xc_split_description_ =
            "functional evaluated per key (no exchange/correlation split of " + functional_->name() + ")";
        return;
    }
    if (x->x_functionals().empty()) {
        xc_split_description_ = "functional evaluated per key (no exchange component)";
        return;
    }
    // Exchange is evaluated per spin string at its symmetric point, where the polarized
    // functional at (rho_s, rho_s) equals the unpolarized one at 2 rho_s (the spin-scaling
    // identity of exchange) at half the LibXC cost; ExchangeStrings maps the derivatives.
    x_functional_ = x->build_unpolarized();
    c_functional_ = c;

    // "{LDA_X x 0.08 + GGA_X_B88 x 0.72}": the LibXC names upper-cased without psi4's XC_
    // prefix, each with the component's alpha.
    auto list = [](const std::vector<std::shared_ptr<Functional>>& parts) {
        std::string out = "{";
        for (size_t i = 0; i < parts.size(); i++) {
            std::string name = to_upper_copy(parts[i]->name());
            if (name.rfind("XC_", 0) == 0) name.erase(0, 3);
            char buf[32];
            snprintf(buf, sizeof(buf), "%.10g", parts[i]->alpha());
            std::string coef(buf);
            if (coef.find_first_of(".e") == std::string::npos) coef += ".0";
            out += (i ? " + " : "") + name + " x " + coef;
        }
        return out + "}";
    };
    xc_split_description_ = "exchange " + list(x->x_functionals()) + " per string, correlation " +
                            list(c->c_functionals()) + " per key";
}

MicrostateXC::~MicrostateXC() = default;

void MicrostateXC::release_sweep_scratch() {
    ms_scratch_ = MicrostateScratch();
    rx_scratch_ = ResponseScratch();
}

void MicrostateXC::reserve_chi_cache(const MicrostateSet& set, size_t budget_doubles) {
    release_chi_cache();
    if (!set.Ca || !grid_) return;
    MicrostateChiCache& c = chi_cache_;
    c.Ca = set.Ca.get();
    c.n_p = set.Ncore + set.nact;
    c.ansatz = functional_->ansatz();
    const size_t ng = (c.ansatz >= 1) ? 4 : 1;
    const size_t nblocks = grid_->blocks().size();
    size_t doubles = 0;
    c.block_offset.reserve(nblocks);
    for (size_t Q = 0; Q < nblocks; ++Q) {
        const size_t slice = ng * grid_->blocks()[Q]->npoints() * c.n_p;
        if (doubles + slice > budget_doubles) break;
        c.block_offset.push_back(doubles);
        doubles += slice;
    }
    c.n_blocks = c.block_offset.size();
    c.values.assign(doubles, 0.0);
    if (reks::report::reports(4))
        outfile->Printf("       CP-REKS chi cache: %zu of %zu blocks, %.2f GiB (window %d)\n", c.n_blocks,
                        nblocks, 8.0 * doubles / 1073741824.0, c.n_p);
}

MicrostateChiCache* MicrostateXC::chi_cache_for(const MicrostateSet& set, int n_p) {
    MicrostateChiCache& c = chi_cache_;
    if (!c.n_blocks || c.Ca != set.Ca.get() || c.n_p != n_p || c.ansatz != functional_->ansatz()) return nullptr;
    return &c;
}

void MicrostateXC::build_response_scratch(const ResponseScratch::Shape& shape) {
    ResponseScratch& sc = rx_scratch_;
    if (sc.shape == shape) return;
    sc.shape = ResponseScratch::Shape();
    sc.threads.clear();
    sc.threads.resize(shape.num_threads);
    const int ansatz = shape.ansatz;
    const int max_points = shape.max_points;
    const int max_functions = shape.max_functions;
    const int n_p = shape.n_p;
    const int nact = shape.nact;
    const int Ncore = n_p - nact;
    const int ncols = shape.ncols;
    const int nb = basis_channel_count(ansatz);
    const int ng = coef_channel_count(ansatz);
    const int nslices = kernel_slice_count(ansatz);
    const int ne = potential_value_count(ansatz);
    const bool response = (shape.sweep == 0);
    const int nsd = shape.n_strings + 1;
    const int gsd = (ansatz >= 1) ? nsd : 1;
    const int tsd = (ansatz >= 2) ? nsd : 1;
    // Response sweep: the occupied window sizes the lam columns and the projected rows;
    // its core rows decide the shared-core projection. The pattern sweep spans n_p.
    const int win_n = response ? shape.win_n : n_p;
    const int win_core = response ? std::max(0, std::min(Ncore, shape.win_lo + win_n) - shape.win_lo) : Ncore;
    const bool shared_core = shared_core_rows(win_core, ansatz);
    const int nq = ncols * win_n;
    build_on_threads(shape.num_threads, [&](int t) {
        auto& ts = sc.threads[t];
        ts.Cloc = std::make_shared<Matrix>("Cloc", max_functions, n_p);
        ts.chi4.resize((size_t)nb * max_points * n_p);
        ts.chi_rows.assign((size_t)nb * max_points, nullptr);
        ts.SDrho = std::make_shared<Matrix>("SDrho", nsd, max_points);
        ts.SDgx = std::make_shared<Matrix>("SDgx", gsd, max_points);
        ts.SDgy = std::make_shared<Matrix>("SDgy", gsd, max_points);
        ts.SDgz = std::make_shared<Matrix>("SDgz", gsd, max_points);
        ts.SDgam = std::make_shared<Matrix>("SDgam", gsd, max_points);
        ts.SDtau = std::make_shared<Matrix>("SDtau", tsd, max_points);
        ts.acc.resize((size_t)ncols * (response ? 1 + nact : 1) * ng * max_points);
        if (response) {
            if (shared_core) {
                ts.core_work = std::make_shared<CoreRowWork>();
                ts.core_work->allocate(max_points, max_functions, win_core);
            }
            ts.Q4 = std::make_shared<Matrix>("Q4", nb * max_points, shared_core ? ncols * (win_n - win_core) : nq);
            ts.wa = std::make_shared<Matrix>("wa", nq, max_functions);
            ts.ClocY = std::make_shared<Matrix>("ClocY", max_functions, nq);
            ts.lam4.resize((size_t)nb * max_points * nq);
            ts.lam_rows.assign((size_t)nb * max_points, nullptr);
            ts.pieces.resize((size_t)ncols * (1 + nact) * ng * max_points);
            ts.trial.resize((size_t)2 * ng * max_points);
            ts.out.resize((size_t)ng * max_points);
            ts.srun.resize((size_t)ncols * ng * max_points);
            ts.orun.resize((size_t)ncols * ng * max_points);
            ts.w_eff.resize((size_t)max_points);
            ts.xcar.resize(shape.n_slots ? (size_t)packed_pair_count(nact) * ng * max_points : 0);
            ts.tcar.resize((size_t)shape.n_slots * ng * max_points);
            ts.eval_slab.resize((size_t)shape.n_eval * nslices * max_points);
        } else {
            ts.eval_slab.resize((size_t)shape.n_keys * ne * max_points);
            ts.S.resize((size_t)2 * shape.n_keys * ng * max_points);
            if (shape.n_ao) {
                ts.T = std::make_shared<Matrix>("T", max_points, max_functions);
                ts.Vloc = std::make_shared<Matrix>("Vloc", max_functions, max_functions);
            }
            if (shape.n_rows) {
                if (shared_core) {
                    ts.core_work = std::make_shared<CoreRowWork>();
                    ts.core_work->allocate(max_points, max_functions, Ncore);
                }
                ts.Q4 = std::make_shared<Matrix>("Q4", nb * max_points, shape.n_rows);
                ts.phi4 = std::make_shared<Matrix>("phi4", nb * max_points, max_functions);
                ts.wa = std::make_shared<Matrix>("wa", shape.n_rows, max_functions);
            }
            if (shape.n_grad) {
                const int hpts = (ansatz >= 1) ? 3 * max_points : 1;
                ts.TA = std::make_shared<Matrix>("TA", max_points, n_p);
                ts.Q = std::make_shared<Matrix>("Q", hpts, n_p);
                ts.U1 = std::make_shared<Matrix>("U1", max_points, max_functions);
                ts.T2 = std::make_shared<Matrix>("T2", hpts, max_functions);
                if (Ncore > 0) ts.K = std::make_shared<Matrix>("K", nb * max_points, max_functions);
                ts.colsum.resize((size_t)3 * max_functions);
                ts.Ib.resize((size_t)shape.n_grad * max_points);
                ts.G.resize(shape.n_grad);
                for (auto& g : ts.G) g = std::make_shared<Matrix>("G pattern", shape.natom, 3);
            }
        }
    });
    // The functional workers are built by the calling thread.
    for (int t = 0; t < shape.num_threads; ++t) {
        auto& ts = sc.threads[t];
        if (response) {
            if (shape.n_eval) {
                // With the exchange split off, the key worker evaluates the correlation
                // part and the exchange worker the strings of the keys, both at deriv 2.
                const bool split = split_exchange();
                ts.kw.build(split ? *c_functional_ : *functional_, ansatz, 2, shape.chunk * max_points);
                if (split)
                    build_exchange_strings(*x_functional_, ansatz, 2, shape.n_strings, max_points, ts.kw_x,
                                           ts.xstrings);
            }
        } else {
            // With the exchange split off, the key workers evaluate the correlation part
            // and the exchange worker every string at the sweep's highest derivative.
            SuperFunctional& key_functional = split_exchange() ? *c_functional_ : *functional_;
            if (shape.n_eval) ts.kw.build(key_functional, ansatz, 1, shape.chunk * max_points);
            if (shape.n_memo) ts.kw_memo.build(key_functional, ansatz, 2, shape.chunk_memo * max_points);
            if (split_exchange())
                build_exchange_strings(*x_functional_, ansatz, shape.n_memo ? 2 : 1, shape.n_strings, max_points,
                                       ts.kw_x, ts.xstrings);
        }
    }
    sc.shape = shape;

    // Footprint of one thread's scratch, by group: the per-block point tables (chi, class
    // pieces, class coefficients, trials, run buffers, carrier products and trials,
    // projection work) and the functional slabs and workers (inputs, outputs, exchange
    // table). Nothing AO-sized is per thread.
    const auto& t0 = sc.threads[0];
    auto mat = [](const SharedMatrix& m) { return m ? (size_t)m->rowspi()[0] * m->colspi()[0] : (size_t)0; };
    auto vec = [](const Doubles& v) { return v.size(); };
    auto bin = [](const std::map<std::string, SharedVector>& b) {
        size_t n = 0;
        for (const auto& kv : b) n += (size_t)kv.second->dimpi()[0];
        return n;
    };
    auto worker = [&](const std::shared_ptr<SuperFunctional>& w) { return w ? bin(w->values()) : (size_t)0; };
    const size_t points = mat(t0.Cloc) + vec(t0.chi4) + mat(t0.ClocY) + vec(t0.lam4) + mat(t0.SDrho) + mat(t0.SDgx) +
                          mat(t0.SDgy) + mat(t0.SDgz) + mat(t0.SDgam) + mat(t0.SDtau) +
                          (t0.core_work ? t0.core_work->doubles() : (size_t)0) + mat(t0.Q4) + mat(t0.phi4) +
                          mat(t0.wa) +
                          vec(t0.pieces) + vec(t0.acc) + vec(t0.trial) + vec(t0.out) + vec(t0.srun) +
                          vec(t0.orun) +
                          vec(t0.w_eff) + vec(t0.xcar) + vec(t0.tcar) + vec(t0.S) + mat(t0.T) + mat(t0.Vloc) +
                          mat(t0.TA) + mat(t0.Q) + mat(t0.U1) + mat(t0.T2) + mat(t0.K) + vec(t0.colsum) +
                          vec(t0.Ib) +
                          (size_t)shape.n_grad * 3 * std::max(shape.natom, 0);
    auto kernel = [&](const KernelWorker& kw) { return bin(kw.bin) + worker(kw.worker); };
    const size_t xc = vec(t0.eval_slab) + kernel(t0.kw) + kernel(t0.kw_memo) + kernel(t0.kw_x) +
                      (t0.xstrings ? t0.xstrings->table.size() : 0);
    const double mib = 8.0 / 1048576.0;
    if (reks::report::reports(4))
        outfile->Printf("       XC %s scratch: %d threads x %.1f MiB (point tables %.1f, functional %.1f); "
                        "%d kernel slices, %d coefficient channels\n",
                        response ? "response" : "pattern", shape.num_threads, mib * (points + xc),
                        mib * points, mib * xc, nslices, ng);
}

MicrostateSet cassette_microstate_set(const studio::Cassette& cassette, SharedMatrix Ca, int Ncore, int nact) {
    MicrostateSet set;
    set.Ca = std::move(Ca);
    set.Ncore = Ncore;
    set.nact = nact;
    const int n_total = cassette.n_total_microstates();
    set.occ_a.reserve(n_total);
    set.occ_b.reserve(n_total);
    for (int L = 0; L < n_total; ++L) {
        const studio::Microstate& m = cassette.microstate(L);
        set.occ_a.emplace_back(m.alpha.begin(), m.alpha.begin() + nact);
        set.occ_b.emplace_back(m.beta.begin(), m.beta.begin() + nact);
    }
    return set;
}

std::vector<const char*> memo_potential_names(int ansatz) {
    std::vector<const char*> names = {"V_RHO_A", "V_RHO_B"};
    if (ansatz >= 2) names.insert(names.end(), {"V_TAU_A", "V_TAU_B"});
    return names;
}

int memo_record_width(int ansatz, bool potentials) {
    return kernel_slice_count(ansatz) + (potentials ? static_cast<int>(memo_potential_names(ansatz).size()) : 0);
}

void PatternGradient::combine(const std::vector<std::pair<int, double>>& coef, SharedMatrix& G_t,
                              std::vector<double>& I_t) const {
    for (const auto& [p, c] : coef) {
        if (p < 0 || p >= (int)G.size() || !G[p])
            throw PSIEXCEPTION("PatternGradient::combine: a term names a pattern without energy gradient.");
        if (!G_t) {
            G_t = G[p]->clone();
            G_t->zero();
            G_t->set_name("XC energy gradient");
            I_t.assign(total_points, 0.0);
        }
        G_t->axpy(c, G[p]);
        C_DAXPY(total_points, c, const_cast<double*>(integrand.data()) + (size_t)row[p] * total_points, 1, I_t.data(),
                1);
    }
}

SweepBudget sweep_budget() {
    const uint64_t mem_limit = Process::environment.get_memory();
    const uint64_t used = reks::rss_now();
    const uint64_t free_bytes = mem_limit > used ? mem_limit - used : 0;
    SweepBudget b;
    b.memo_doubles = free_bytes / 16;
    b.key_doubles = free_bytes / 128;
    return b;
}

int MemoTable::find(const std::vector<double>& occ_a, const std::vector<double>& occ_b, bool& swapped) const {
    swapped = !(occ_a <= occ_b);
    const auto it = swapped ? key_index.find({occ_b, occ_a}) : key_index.find({occ_a, occ_b});
    return it == key_index.end() ? -1 : it->second;
}

// Weighted potential patterns. On a block the potential of (L, s) is V^s_L = phi^T T + T^T phi
// + sum_P a_t grad phi_P . grad phi_P^T with T_P = a0 phi_P + a . grad phi_P, a0 = 0.5 w v_rho^s,
// a = w vec^s (the energy-term vectors of potential_gradient_vectors) and, for meta-GGA,
// a_t = w v_tau^s, so a pattern's class coefficients are the W-weighted sums of the
// (a0, a[, a_t]) of its microstates:
//   A_W[core](P) = sum_{L,s} W_L a_{L,s}(P),   A_W[i](P) = sum_{L,s} W_L n^s_{L,i} a_{L,s}(P).
// The functional is evaluated once per canonical key (the mirror microstate of a key has
// the same two spin densities exchanged, so its coefficients are the key's with the
// spins exchanged), the (a0, a[, a_t]) of every key and spin go into one table S, and the
// class coefficients of every pattern are the DGEMM acc = CW S with the weight matrix CW
// built before the sweep. An AO pattern's full AO class matrices follow by one DSYR2K per
// class (and the two sign-split DSYRKs per direction of add_tau_ao for meta-GGA); the MO
// rows of every other pattern follow from its coefficient sets through project_class_rows
// (pattern_pair_tables and project_q_rows for a pattern with carriers; a wide LDA/GGA core
// through project_core_rows), scattered over the AO index and projected on Ca after the
// sweep. A pattern with carriers holds its active
// sets as symmetric pairs: with s' the canonical spin of (L, s),
//   CW[(p, pq)][(u, s')] += 0.5 A^{L,s}[p][q]   (p <= q, every carrier),
//   CW[(p, ii)][(u, s')] += W_L n^s_{L,i}        (the pattern's own active classes),
// so that its active row Ncore + p is sum_q (Ca^T V[B_pq] Ca)[Ncore+q] with B_pq = (CW S)_pq.
// The canonical keys run in batches, each a sweep over the grid with the CW columns of its
// keys and the rows of the patterns that weight one of them.
PatternResult MicrostateXC::compute_patterns(const MicrostateSet& set, const std::vector<FockPattern>& patterns,
                                             const std::vector<char>& memo_key_of_L, size_t memo_budget_doubles,
                                             size_t key_budget_doubles) {
    const char* who = "MicrostateXC::compute_patterns";
    check_functional(*functional_, set.Ca, who);
    if (!set.Ca) throw PSIEXCEPTION(std::string(who) + ": the set carries no MO basis.");
    const int npat = static_cast<int>(patterns.size());
    const int nmo = set.Ca->colspi()[0];
    const int Ncore = set.Ncore;
    const int nact = set.nact;
    const int n_p = Ncore + nact;
    const int npair = packed_pair_count(nact);
    const int n_micro = static_cast<int>(set.occ_a.size());
    const int ansatz = functional_->ansatz();
    const bool shared_core = shared_core_rows(Ncore, ansatz);
    const int nslices = kernel_slice_count(ansatz);
    const int ne = potential_value_count(ansatz);
    const int ng = coef_channel_count(ansatz);
    const int max_functions = grid_->max_functions();
    const int max_points = grid_->max_points();
    const size_t nblocks = grid_->blocks().size();
    const int natom = primary_->molecule()->natom();
    if ((int)memo_key_of_L.size() != n_micro)
        throw PSIEXCEPTION(std::string(who) + ": memo_key_of_L must flag every set microstate.");

    // Outputs per pattern; pairs[p]: the active sets are the symmetric pairs (a pattern
    // with carriers), nset[p]: the coefficient sets (core, then active classes or pairs,
    // then for an energy_gradient pattern with carriers its nact own active classes
    // without them); act_set[p]: the first of the own active classes, the sets the energy
    // gradient reads with the core set.
    PatternResult out;
    out.ao.resize(npat);
    out.rows.assign(npat, SharedMatrix{});
    std::vector<char> pairs(npat, 0);
    std::vector<int> nset(npat, 0), act_set(npat, 1);
    std::vector<char> L_on(n_micro, 0);
    bool any_ao = false, any_rows = false;
    size_t n_car_unweighted = 0;  // carriers on a microstate their pattern does not weight
    PatternGradient& energy = out.energy;
    energy.G.assign(npat, SharedMatrix{});
    energy.row.assign(npat, -1);
    int n_grad = 0;
    for (int p = 0; p < npat; ++p) {
        const FockPattern& pat = patterns[p];
        if ((int)pat.W.size() != n_micro)
            throw PSIEXCEPTION(std::string(who) + ": pattern weights must be one per set microstate.");
        const bool has_carriers = pat.carriers && !pat.carriers->empty();
        if (pat.output != FockPattern::Output::Rows && has_carriers)
            throw PSIEXCEPTION(std::string(who) + ": only a Rows pattern carries carriers.");
        if (pat.output == FockPattern::Output::Ao) {
            out.ao[p].resize(1 + nact);
            for (auto& m : out.ao[p]) m = std::make_shared<Matrix>("pattern AO XC", nbf_, nbf_);
            any_ao = true;
        } else if (pat.output == FockPattern::Output::Rows) {
            out.rows[p] = std::make_shared<Matrix>("pattern XC rows", n_p, nmo);
            any_rows = true;
        }
        pairs[p] = has_carriers ? 1 : 0;
        nset[p] = 1 + (has_carriers ? npair : nact);
        if (pat.energy_gradient) {
            energy.row[p] = n_grad++;
            energy.G[p] = std::make_shared<Matrix>("pattern XC energy gradient", natom, 3);
            if (has_carriers) {
                act_set[p] = nset[p];
                nset[p] += nact;
            }
        }
        for (int L = 0; L < n_micro; ++L)
            if (pat.W[L] != 0.0) L_on[L] = 1;
        if (!has_carriers) continue;
        for (const ResponseColumn::Carrier& car : *pat.carriers) {
            if (car.L < 0 || car.L >= n_micro || car.spin < 0 || car.spin > 1 || (int)car.A.size() != nact * nact)
                throw PSIEXCEPTION(std::string(who) + ": carrier must name a set microstate, a spin, "
                                   "and a nact x nact block.");
            L_on[car.L] = 1;
            ++out.carriers;
            if (pat.W[car.L] == 0.0) ++n_car_unweighted;
            for (int a = 0; a < nact; ++a)
                for (int b = a; b < nact; ++b)
                    if (car.A[(size_t)a * nact + b] != 0.0) ++out.carrier_nnz;
        }
    }
    for (int L = 0; L < n_micro; ++L)
        if (memo_key_of_L[L]) L_on[L] = 1;
    // Grid points before every block: the integrand rows of the energy gradients.
    std::vector<size_t> point_off(nblocks);
    for (size_t Q = 0; Q < nblocks; ++Q) {
        point_off[Q] = energy.total_points;
        energy.total_points += static_cast<size_t>(grid_->blocks()[Q]->npoints());
    }
    energy.integrand.assign((size_t)n_grad * energy.total_points, 0.0);
    if (npat == 0 || n_micro == 0) return out;
    const SetView v = view_set(set, nbf_, &L_on, who);
    if (v.L_use.empty()) return out;
    if (n_grad)
        for (size_t Q = 0; Q < nblocks; ++Q)
            if (!grid_->blocks()[Q]->parent())
                throw PSIEXCEPTION(std::string(who) + ": the grid blocks carry no per-point parent atom.");

    // Memo: the canonical keys of the flagged microstates by rank (a key takes the highest
    // memo_key_of_L of its microstates; higher rank first, set order within a rank), as many
    // as fit the budget; the mirror of a stored key reads the same record. With energy
    // gradients the records are extended by the first derivatives (memo_record_width) when
    // every flagged key fits at that width.
    std::vector<std::pair<int, int>> canon;
    {
        std::unordered_map<int64_t, size_t> at;
        std::vector<char> rank;
        for (int L : v.L_use) {
            if (!memo_key_of_L[L]) continue;
            bool swapped = false;
            const auto c = v.canonical(v.key_of[L], swapped);
            const auto [it, fresh] = at.emplace(v.pair_code(c), canon.size());
            if (fresh) {
                canon.push_back(c);
                rank.push_back(memo_key_of_L[L]);
            } else {
                rank[it->second] = std::max(rank[it->second], memo_key_of_L[L]);
            }
        }
        std::vector<size_t> order(canon.size());
        std::iota(order.begin(), order.end(), size_t{0});
        std::stable_sort(order.begin(), order.end(), [&rank](size_t a, size_t b) { return rank[a] > rank[b]; });
        std::vector<std::pair<int, int>> ranked(canon.size());
        for (size_t j = 0; j < order.size(); ++j) ranked[j] = canon[order[j]];
        canon = std::move(ranked);
    }
    const size_t n_flagged = canon.size();
    auto memo = std::make_shared<MicrostateKernelMemo>();
    memo->total_points = energy.total_points;
    MemoTable& tab = memo->kernel;
    const size_t ext_record = (size_t)memo_record_width(ansatz, true) * memo->total_points;
    const bool extended = n_grad > 0 && n_flagged * ext_record <= memo_budget_doubles;
    tab.width = memo_record_width(ansatz, extended);
    tab.block_offset.resize(nblocks);
    for (size_t Q = 0; Q < nblocks; ++Q) tab.block_offset[Q] = (size_t)tab.width * point_off[Q];
    tab.record_doubles = (size_t)tab.width * memo->total_points;
    canon.resize(std::min(n_flagged, tab.record_doubles ? memo_budget_doubles / tab.record_doubles : n_flagged));
    const size_t n_memo = canon.size();
    tab.n = static_cast<int>(n_memo);
    tab.values.resize(n_memo * tab.record_doubles);
    for (size_t m = 0; m < n_memo; ++m)
        tab.key_index[{v.string_occ[canon[m].first], v.string_occ[canon[m].second]}] = static_cast<int>(m);
    if (n_memo) out.memo = memo;

    // Canonical pairs in use: the memo keys (deriv 2), then the on-the-fly ones (deriv 1),
    // first those of a microstate that a pattern without carriers or with energy_gradient
    // weights or the memo flags.
    std::vector<std::pair<int, int>> eval_pairs;
    std::vector<KeyRef> key_ref = resolve_keys(v, out.memo.get(), who, eval_pairs);
    int n_lead = 0;
    {
        std::vector<char> lead(eval_pairs.size(), 0);
        for (int L : v.L_use) {
            const int e = key_ref[v.key_of[L]].eval;
            if (e < 0 || lead[e]) continue;
            bool f = memo_key_of_L[L] != 0;
            for (int p = 0; p < npat && !f; ++p)
                f = (!pairs[p] || patterns[p].energy_gradient) && patterns[p].W[L] != 0.0;
            if (f) lead[e] = 1;
        }
        std::vector<int> order(eval_pairs.size());
        std::iota(order.begin(), order.end(), 0);
        n_lead = static_cast<int>(std::count(lead.begin(), lead.end(), 1));
        std::stable_partition(order.begin(), order.end(), [&lead](int e) { return lead[e] != 0; });
        std::vector<int> new_of(order.size());
        std::vector<std::pair<int, int>> sorted(order.size());
        for (size_t j = 0; j < order.size(); ++j) {
            new_of[order[j]] = static_cast<int>(j);
            sorted[j] = eval_pairs[order[j]];
        }
        eval_pairs = std::move(sorted);
        for (KeyRef& kr : key_ref)
            if (kr.eval >= 0) kr.eval = new_of[kr.eval];
    }
    const int n_eval = static_cast<int>(eval_pairs.size());
    const int n_canon = static_cast<int>(n_memo) + n_eval;
    std::vector<std::pair<int, int>> canon_all = canon;
    canon_all.insert(canon_all.end(), eval_pairs.begin(), eval_pairs.end());
    // Canonical index u of a microstate's key (every microstate of the view has one).
    auto key_u = [&](int L) {
        const KeyRef& kr = key_ref[v.key_of[L]];
        return (kr.slab >= 0) ? kr.slab : static_cast<int>(n_memo) + kr.eval;
    };

    // Pattern p's coefficient sets sit at rows [goff[p], goff[p] + nset[p]) of every
    // thread's acc, goff[p] = sum_{q<p} nset[q].
    size_t nrow_all = 0, nrow_car = 0;
    std::vector<size_t> goff(npat, 0);
    for (int p = 0; p < npat; ++p) {
        goff[p] = nrow_all;
        nrow_all += nset[p];
        if (pairs[p]) nrow_car += nset[p];
    }
    // Key batches [u0, u1) of at most `fit` keys: per key, every thread holds its first
    // derivatives (ne) and its two spins' coefficient sets (2 ng) over max_points. The lead
    // keys [0, n_memo + n_lead) and the rest (only on carriers or weights of carrier patterns
    // without energy_gradient) are batched apart, so a batch of the rest carries only the
    // carrier patterns' rows. The class weights CW of the swept batches are resident
    // together, bounded by
    //   cw_bound = 2 (n_lead_keys nrow_all + n_rest_keys nrow_car)
    // and charged to the budget as cw_budget = min(cw_bound, key_budget / 2):
    //   fit = max(1, (key_budget - cw_budget) / (threads (ne + 2 ng) max_points)).
    const size_t n_lead_keys = n_memo + static_cast<size_t>(n_lead);
    const size_t cw_bound = 2 * (n_lead_keys * nrow_all + (static_cast<size_t>(n_canon) - n_lead_keys) * nrow_car);
    const size_t cw_budget = std::min(cw_bound, key_budget_doubles / 2);
    const size_t per_key = (size_t)num_threads_ * (ne + 2 * ng) * max_points;
    const int fit = static_cast<int>(
        std::min<size_t>(n_canon, std::max<size_t>(1, (key_budget_doubles - cw_budget) / per_key)));
    std::vector<std::pair<int, int>> batch_range;
    auto split = [&](int lo, int hi) {
        if (hi <= lo) return;
        const int nb = (hi - lo + fit - 1) / fit;
        const int step = (hi - lo + nb - 1) / nb;
        for (int u = lo; u < hi; u += step) batch_range.emplace_back(u, std::min(hi, u + step));
    };
    split(0, static_cast<int>(n_memo) + n_lead);
    split(static_cast<int>(n_memo) + n_lead, n_canon);
    const int n_batches = static_cast<int>(batch_range.size());
    int nk_max = 0, n_memo_max = 0, n_eval_max = 0;
    out.batches = n_batches;
    out.keys = n_canon;

    // Plan of every batch from one pass over the microstates and the carriers bucketed by
    // batch: its memo and on-the-fly pairs, the patterns weighting a key of it (ascending,
    // their sets consecutive compact rows of its CW), the energy_gradient patterns among
    // them that weight one (egrad), and its strings. A batch without patterns is swept for
    // the memo records of its keys alone; one without those either is skipped.
    struct BatchRun {
        int row = 0;       // first compact CW row
        int nrow = 0;      // rows of the run's patterns
        size_t grow = 0;   // first global acc row
        double beta = 0.0; // 0: first write of the run's patterns on a block, 1: added
    };
    struct BatchPlan {
        int u0 = 0, u1 = 0, nm = 0, nev = 0;
        int chunk_memo = 0, chunk_eval = 0;
        std::vector<std::pair<int, int>> memo_pairs, eval_pairs;
        std::vector<int> strings;
        std::vector<int> pats;
        std::vector<int> pat_row;
        std::vector<int> egrad;
        int nrow = 0;
        bool skip = false;
        std::vector<double> CW;
        /// Weights of the egrad patterns' integrands per key, CWI[(f, j)] = sum of W_L over
        /// the microstates of batch key j (the alpha column of the core CW row).
        std::vector<double> CWI;
        std::vector<BatchRun> runs;
    };
    std::vector<int> batch_of_u(n_canon);
    for (int bt = 0; bt < n_batches; ++bt)
        std::fill(batch_of_u.begin() + batch_range[bt].first, batch_of_u.begin() + batch_range[bt].second, bt);
    std::vector<std::vector<int>> L_of_b(n_batches);
    for (int L : v.L_use) L_of_b[batch_of_u[key_u(L)]].push_back(L);
    std::vector<std::vector<std::pair<int, const ResponseColumn::Carrier*>>> car_of_b(n_batches);
    for (int p = 0; p < npat; ++p) {
        if (!pairs[p]) continue;
        for (const ResponseColumn::Carrier& car : *patterns[p].carriers)
            car_of_b[batch_of_u[key_u(car.L)]].emplace_back(p, &car);
    }
    std::vector<BatchPlan> plan(n_batches);
    {
        std::vector<char> active(npat), weighted(npat);
        for (int bt = 0; bt < n_batches; ++bt) {
            BatchPlan& bp = plan[bt];
            bp.u0 = batch_range[bt].first;
            bp.u1 = batch_range[bt].second;
            bp.nm = std::max(0, std::min(bp.u1, static_cast<int>(n_memo)) - bp.u0);
            bp.nev = bp.u1 - bp.u0 - bp.nm;
            nk_max = std::max(nk_max, bp.u1 - bp.u0);
            n_memo_max = std::max(n_memo_max, bp.nm);
            n_eval_max = std::max(n_eval_max, bp.nev);
            std::fill(weighted.begin(), weighted.end(), 0);
            for (int L : L_of_b[bt])
                for (int p = 0; p < npat; ++p)
                    if (patterns[p].W[L] != 0.0) weighted[p] = 1;
            active = weighted;
            for (const auto& pc : car_of_b[bt]) active[pc.first] = 1;
            for (int p = 0; p < npat; ++p) {
                if (!active[p]) continue;
                bp.pats.push_back(p);
                bp.pat_row.push_back(bp.nrow);
                bp.nrow += nset[p];
                if (weighted[p] && patterns[p].energy_gradient) bp.egrad.push_back(p);
            }
            bp.skip = bp.pats.empty() && bp.nm == 0;
            if (bp.skip) continue;
            bp.memo_pairs.assign(canon_all.begin() + bp.u0, canon_all.begin() + bp.u0 + bp.nm);
            bp.eval_pairs.assign(canon_all.begin() + bp.u0 + bp.nm, canon_all.begin() + bp.u1);
            bp.strings = pair_strings(bp.memo_pairs, bp.eval_pairs);
            bp.chunk_memo = batch_chunk(bp.nm, max_points);
            bp.chunk_eval = batch_chunk(bp.nev, max_points);
        }
    }
    // Groups [b0, b1) of consecutive batches whose CW fits cw_budget (one batch at least),
    // each one block-outer sweep; one group when every CW fits.
    std::vector<std::pair<int, int>> group_range;
    size_t cw_peak = 0;
    {
        int b0 = 0;
        size_t cw = 0;
        for (int bt = 0; bt < n_batches; ++bt) {
            const size_t c = (size_t)plan[bt].nrow * 2 * (plan[bt].u1 - plan[bt].u0);
            if (bt > b0 && cw + c > cw_budget) {
                group_range.emplace_back(b0, bt);
                cw_peak = std::max(cw_peak, cw);
                b0 = bt;
                cw = 0;
            }
            cw += c;
        }
        if (n_batches > b0) {
            group_range.emplace_back(b0, n_batches);
            cw_peak = std::max(cw_peak, cw);
        }
    }
    if (reks::report::reports(4))
        outfile->Printf("       CP-REKS f_xc memo: %zu of %zu keys, %.2f GiB, %d values per point; "
                        "%d on-the-fly keys, %d patterns (%d with energy gradient) "
                        "(%zu microstates, %d strings); %d key batches of <= %d keys in %zu groups, class weights "
                        "%.3f GiB; %zu carriers (%zu on unweighted microstates), %.1f of %d pair entries nonzero "
                        "per carrier\n",
                        n_memo, n_flagged, 8.0 * tab.values.size() / 1073741824.0, tab.width, n_eval, npat, n_grad,
                        v.L_use.size(), v.n_strings, n_batches, nk_max, group_range.size(),
                        8.0 * cw_peak / 1073741824.0, out.carriers, n_car_unweighted,
                        out.carriers ? (double)out.carrier_nnz / out.carriers : 0.0, npair);
    const int chunk = batch_chunk(n_eval_max, max_points);
    const int chunk_memo = batch_chunk(n_memo_max, max_points);

    ResponseScratch::Shape shape;
    shape.sweep = 1;
    shape.nbf = nbf_;
    shape.nmo = nmo;
    shape.n_p = n_p;
    shape.nact = nact;
    shape.n_micro = n_micro;
    shape.n_strings = v.n_strings;
    shape.ncols = static_cast<int>(nrow_all);
    shape.n_eval = n_eval_max;
    shape.chunk = chunk;
    shape.n_memo = n_memo_max;
    shape.chunk_memo = chunk_memo;
    shape.n_keys = nk_max;
    shape.n_ao = any_ao ? 1 : 0;
    shape.n_slots = 0;
    shape.n_rows = any_rows ? n_p : 0;
    shape.n_grad = n_grad;
    shape.natom = natom;
    shape.max_points = max_points;
    shape.max_functions = max_functions;
    shape.ansatz = ansatz;
    shape.num_threads = num_threads_;
    build_response_scratch(shape);
    ResponseScratch& sc = rx_scratch_;
    for (auto& ts : sc.threads)
        for (auto& g : ts.G) g->zero();

    const std::vector<double> core_occ(Ncore, 1.0);
    double** Ca_p = set.Ca->pointer();
    MicrostateChiCache* chi_cache = chi_cache_for(set, n_p);
    const size_t cls_stride = (size_t)ng * max_points;  // one coefficient set's rows
    // A pattern's coefficient sets, consecutive in acc.
    CoefLayout set_layout;
    set_layout.set_stride = cls_stride;
    set_layout.cls_stride = cls_stride;
    set_layout.pt_stride = 1;
    set_layout.comp_stride = max_points;

    // The AO class matrices and the AO rows of the row patterns are shared by the threads:
    // a block's contribution is scattered straight in under one lock per matrix (per
    // pattern for the rows), so only same-matrix scatters collide.
    std::vector<std::mutex> ao_lock((size_t)npat * (1 + nact));
    std::vector<double**> ao_p(ao_lock.size(), nullptr);
    for (int p = 0; p < npat; ++p)
        if (patterns[p].output == FockPattern::Output::Ao)
            for (int cls = 0; cls <= nact; ++cls) ao_p[(size_t)p * (1 + nact) + cls] = out.ao[p][cls]->pointer();
    std::vector<double> wrows(any_rows ? (size_t)npat * n_p * nbf_ : 0, 0.0);
    std::vector<std::mutex> row_lock(npat);

    // Per-thread output routes: the memo keys write their kernel slices (and, in an extended
    // record, the appended first derivatives) into their record; every key writes its
    // first derivatives into its region of the eval slab. The clocks of the thread workers
    // start from zero for this sweep.
    std::vector<std::vector<double*>> memo_dst_t(num_threads_, std::vector<double*>(n_memo_max)),
        eval_dst_memo_t(num_threads_, std::vector<double*>(n_memo_max)),
        eval_dst_t(num_threads_, std::vector<double*>(n_eval_max));
    std::vector<std::vector<OutputRoute>> memo_routes_t(num_threads_), eval_routes_t(num_threads_);
    for (int t = 0; t < num_threads_; ++t) {
        auto& ts = sc.threads[t];
        ts.kw.reset_clock();
        ts.kw_memo.reset_clock();
        ts.kw_x.reset_clock();
        std::vector<OutputRoute>& mr = memo_routes_t[t];
        mr = kernel_slice_routes(nslices, memo_dst_t[t]);
        if (extended) {
            const std::vector<OutputRoute> rec = name_routes(memo_potential_names(ansatz), nslices, memo_dst_t[t]);
            mr.insert(mr.end(), rec.begin(), rec.end());
        }
        const std::vector<OutputRoute> first = name_routes(potential_names(ansatz), 0, eval_dst_memo_t[t]);
        mr.insert(mr.end(), first.begin(), first.end());
        eval_routes_t[t] = name_routes(potential_names(ansatz), 0, eval_dst_t[t]);
    }

    timer_on("REKS: xc pattern sweep");
    std::vector<PatternResult::Split> split_t(num_threads_);
    std::vector<int> row_off(npat, -1);
    std::vector<char> on(npat), egrad_on(npat);
    std::vector<int> pats, egrad_g;
    std::vector<int> x_ids;
    // With an energy gradient to form, the collocation of the whole sweep is at hessian level
    // (gradient level for LDA): set once per sweep, each thread on its own worker, and restored
    // after it.
    const bool any_egrad = std::any_of(plan.begin(), plan.end(), [](const BatchPlan& bp) {
        return !bp.skip && !bp.egrad.empty();
    });
    const int phi_deriv = any_egrad ? ((ansatz >= 1) ? 2 : 1) : ((ansatz >= 1) ? 1 : 0);
    std::vector<int> old_deriv(num_threads_, 0);
    if (any_egrad)
        build_on_threads(num_threads_, [&](int t) {
            old_deriv[t] = point_workers_[t]->deriv();
            point_workers_[t]->set_deriv(phi_deriv);
        });
    std::vector<int> center_of(any_egrad ? nbf_ : 0);
    for (int m = 0; m < static_cast<int>(center_of.size()); ++m) center_of[m] = primary_->function_to_center(m);
    for (const auto& group : group_range) {
        const int b0 = group.first, b1 = group.second;
        // Per batch of the group: class weights CW[(p, set)][(u - u0, s)] over its canonical
        // pairs u and spins s (a microstate whose key is the mirror of u reads the canonical
        // spins exchanged), and the runs of its consecutive patterns with one beta: 0 in the
        // group's first batch weighting the pattern, 1 after. pats: the patterns of the
        // group; x_ids: the strings of its keys, the only string densities and rows of the
        // exchange table they read.
        std::fill(on.begin(), on.end(), 0);
        x_ids.clear();
        bool sweep = false;
        for (int bt = b0; bt < b1; ++bt) {
            BatchPlan& bp = plan[bt];
            if (bp.skip) continue;
            sweep = true;
            x_ids.insert(x_ids.end(), bp.strings.begin(), bp.strings.end());
            const int u0 = bp.u0;
            const int ncw = 2 * (bp.u1 - u0);
            for (size_t i = 0; i < bp.pats.size(); ++i) row_off[bp.pats[i]] = bp.pat_row[i];
            bp.CW.assign((size_t)bp.nrow * ncw, 0.0);
            for (int L : L_of_b[bt]) {
                const int u = key_u(L);
                const int sa = key_ref[v.key_of[L]].swapped ? 1 : 0;
                const int ca = 2 * (u - u0) + sa;
                const int cb = 2 * (u - u0) + 1 - sa;
                const double* occ_a = v.string_occ[v.str_a[L]].data() + Ncore;
                const double* occ_b = v.string_occ[v.str_b[L]].data() + Ncore;
                for (int p : bp.pats) {
                    const double wL = patterns[p].W[L];
                    if (wL == 0.0) continue;
                    double* cw = bp.CW.data() + (size_t)row_off[p] * ncw;
                    cw[ca] += wL;
                    cw[cb] += wL;
                    for (int i = 0; i < nact; ++i) {
                        const size_t r = 1 + (pairs[p] ? pair_index(i, i, nact) : i);
                        cw[r * ncw + ca] += wL * occ_a[i];
                        cw[r * ncw + cb] += wL * occ_b[i];
                    }
                    if (!pairs[p] || !patterns[p].energy_gradient) continue;
                    for (int i = 0; i < nact; ++i) {
                        const size_t r = act_set[p] + i;
                        cw[r * ncw + ca] += wL * occ_a[i];
                        cw[r * ncw + cb] += wL * occ_b[i];
                    }
                }
            }
            const int nk = bp.u1 - u0;
            bp.CWI.resize(bp.egrad.size() * nk);
            for (size_t f = 0; f < bp.egrad.size(); ++f) {
                const double* cw = bp.CW.data() + (size_t)row_off[bp.egrad[f]] * ncw;
                for (int j = 0; j < nk; ++j) bp.CWI[f * nk + j] = cw[2 * j];
            }
            for (const auto& [p, car] : car_of_b[bt]) {
                double* cw = bp.CW.data() + (size_t)row_off[p] * ncw;
                const int u = key_u(car->L);
                const int col = 2 * (u - u0) + (car->spin ^ (key_ref[v.key_of[car->L]].swapped ? 1 : 0));
                for (int a = 0; a < nact; ++a)
                    for (int b = a; b < nact; ++b) {
                        const double A = car->A[(size_t)a * nact + b];
                        if (A != 0.0) cw[(size_t)(1 + pair_index(a, b, nact)) * ncw + col] += 0.5 * A;
                    }
            }
            bp.runs.clear();
            for (size_t i = 0; i < bp.pats.size(); ++i) {
                const int p = bp.pats[i];
                const double beta = on[p] ? 1.0 : 0.0;
                on[p] = 1;
                if (i > 0 && bp.pats[i - 1] == p - 1 && bp.runs.back().beta == beta) {
                    bp.runs.back().nrow += nset[p];
                    continue;
                }
                bp.runs.push_back({bp.pat_row[i], nset[p], goff[p], beta});
            }
        }
        if (!sweep) continue;
        std::sort(x_ids.begin(), x_ids.end());
        x_ids.erase(std::unique(x_ids.begin(), x_ids.end()), x_ids.end());
        const int chunk_x = batch_chunk(static_cast<int>(x_ids.size()), max_points);
        pats.clear();
        for (int p = 0; p < npat; ++p)
            if (on[p]) pats.push_back(p);
        const bool rows_g = std::any_of(pats.begin(), pats.end(),
                                        [&](int p) { return patterns[p].output == FockPattern::Output::Rows; });
        // The energy_gradient patterns weighting a key of the group, contracted once per block
        // from their class sets after the group's batches.
        std::fill(egrad_on.begin(), egrad_on.end(), 0);
        for (int bt = b0; bt < b1; ++bt)
            if (!plan[bt].skip)
                for (int p : plan[bt].egrad) egrad_on[p] = 1;
        egrad_g.clear();
        for (int p = 0; p < npat; ++p)
            if (egrad_on[p]) egrad_g.push_back(p);

#pragma omp parallel num_threads(num_threads_)
        {
            int rank = 0;
#ifdef _OPENMP
            rank = omp_get_thread_num();
#endif
            auto pworker = point_workers_[rank];
            auto& ts = sc.threads[rank];
            PatternResult::Split& split = split_t[rank];

            double** Cloc = ts.Cloc->pointer();
            ChiSlot chi_slot;
            chi_slot.scratch = ts.chi4.data();
            chi_slot.rows = ts.chi_rows.data();
            chi_slot.cache = chi_cache;
            StringDensities sd;
            sd.rho = ts.SDrho->pointer();
            if (ansatz >= 1) {
                sd.gx = ts.SDgx->pointer(); sd.gy = ts.SDgy->pointer(); sd.gz = ts.SDgz->pointer();
                sd.gam = ts.SDgam->pointer();
            }
            if (ansatz >= 2) sd.tau = ts.SDtau->pointer();
            double* S = ts.S.data();
            double* acc = ts.acc.data();
            KernelWorker& kw_eval = ts.kw;
            KernelWorker& kw_memo = ts.kw_memo;
            KernelWorker& kw_x = ts.kw_x;
            ExchangeStrings* xs = ts.xstrings.get();
            std::vector<double*>& memo_dst = memo_dst_t[rank];
            std::vector<double*>& eval_dst_memo = eval_dst_memo_t[rank];
            std::vector<double*>& eval_dst = eval_dst_t[rank];
            double** TA = ts.TA ? ts.TA->pointer() : nullptr;
            double** Qg = ts.Q ? ts.Q->pointer() : nullptr;
            double** U1 = ts.U1 ? ts.U1->pointer() : nullptr;
            double** T2 = ts.T2 ? ts.T2->pointer() : nullptr;
            double** K = ts.K ? ts.K->pointer() : nullptr;

#pragma omp for schedule(guided)
            for (size_t Q = 0; Q < nblocks; ++Q) {
                auto block = grid_->blocks()[Q];
                const double* w = block->w();
                const auto& function_map = block->functions_local_to_global();
                // A block without basis functions carries no density.
                if (function_map.empty()) continue;
                auto mark = std::chrono::steady_clock::now();
                const BlockBasis b = block_prologue(*pworker, block, Q, ansatz, phi_deriv, any_egrad, v, core_occ,
                                                    Ca_p, Cloc, chi_slot, sd, &x_ids);
                split.prologue += seconds_since(mark) - b.t_strings;
                split.strings += b.t_strings;
                const int npoints = b.npoints;
                const int nlocal = b.nlocal;
                double** phi = b.phi;
                double** phix = b.phi_d[0];
                double** phiy = b.phi_d[1];
                double** phiz = b.phi_d[2];
                double** chi = b.chi;
                double** chix = b.chix;
                double** chiy = b.chiy;
                double** chiz = b.chiz;
                if (xs) {
                    xs->set_block(npoints);
                    evaluate_strings(kw_x, chunk_x, npoints, ansatz, sd, *xs, &x_ids);
                }
                for (int bt = b0; bt < b1; ++bt) {
                    BatchPlan& bp = plan[bt];
                    if (bp.skip) continue;
                    // Keys [u0, u1) of the batch: memo keys first, then on-the-fly keys.
                    const int u0 = bp.u0;
                    const int nk = bp.u1 - u0;
                    const int nm_b = bp.nm;
                    // First derivatives of batch key j: region j of the eval slab.
                    const size_t ldv = (size_t)ne * npoints;
                    double* slab = ts.eval_slab.data();
                    for (int m = 0; m < nm_b; ++m) {
                        memo_dst[m] = memo->kernel.record(u0 + m) + memo->kernel.block_offset[Q];
                        eval_dst_memo[m] = slab + (size_t)m * ldv;
                    }
                    for (int e = 0; e < bp.nev; ++e) eval_dst[e] = slab + (size_t)(nm_b + e) * ldv;
                    if (nm_b)
                        evaluate_string_pairs(kw_memo, bp.chunk_memo, npoints, ansatz, bp.memo_pairs, sd,
                                              memo_routes_t[rank], xs);
                    if (bp.nev)
                        evaluate_string_pairs(kw_eval, bp.chunk_eval, npoints, ansatz, bp.eval_pairs, sd,
                                              eval_routes_t[rank], xs);
                    if (bp.runs.empty()) continue;

                    // Integrands of the batch's energy_gradient patterns, Ib = CWI V (V the
                    // energy density of every key), added into their rows of the table.
                    if (!bp.egrad.empty()) {
                        mark = std::chrono::steady_clock::now();
                        const int n_e = static_cast<int>(bp.egrad.size());
                        double* Ib = ts.Ib.data();
                        C_DGEMM('N', 'N', n_e, npoints, nk, 1.0, bp.CWI.data(), nk, slab, ldv, 0.0, Ib, max_points);
                        for (int f = 0; f < n_e; ++f) {
                            double* dst = energy.integrand.data() +
                                          (size_t)energy.row[bp.egrad[f]] * energy.total_points + point_off[Q];
                            const double* src = Ib + (size_t)f * max_points;
                            for (int P = 0; P < npoints; ++P) dst[P] += src[P];
                        }
                        split.grad += seconds_since(mark);
                    }

                    // Point coefficients of every canonical pair and spin of the batch: a0 =
                    // 0.5 w v_rho^s, a = w vec^s, a_t = w v_tau^s (meta-GGA), rows (u - u0, s) of S.
                    mark = std::chrono::steady_clock::now();
                    for (int j = 0; j < nk; ++j) {
                        // potential_names order: V, V_RHO_A/B at 1 + s, V_GAMMA_AA/AB/BB at 3..5,
                        // V_TAU_A/B at 6 + s.
                        const double* vals = slab + (size_t)j * ldv;
                        for (int s = 0; s < 2; ++s) {
                            double* a0 = S + (size_t)(2 * j + s) * cls_stride;
                            const double* vr = vals + (size_t)(1 + s) * npoints;
                            for (int P = 0; P < npoints; ++P) a0[P] = 0.5 * w[P] * vr[P];
                            if (ansatz < 2) continue;
                            double* at = a0 + 4 * (size_t)max_points;
                            const double* vt = vals + (size_t)(6 + s) * npoints;
                            for (int P = 0; P < npoints; ++P) at[P] = w[P] * vt[P];
                        }
                        if (ansatz < 1) continue;
                        const SpinPointValues rho_a = sd.spin(canon_all[u0 + j].first, ansatz);
                        const SpinPointValues rho_b = sd.spin(canon_all[u0 + j].second, ansatz);
                        double* va[3];
                        double* vb[3];
                        for (int d = 0; d < 3; ++d) {
                            va[d] = S + (size_t)(2 * j) * cls_stride + (size_t)(1 + d) * max_points;
                            vb[d] = S + (size_t)(2 * j + 1) * cls_stride + (size_t)(1 + d) * max_points;
                        }
                        potential_gradient_vectors(npoints, vals + 3 * (size_t)npoints, vals + 4 * (size_t)npoints,
                                                   vals + 5 * (size_t)npoints, rho_a, rho_b, va, vb);
                        for (int d = 0; d < 3; ++d)
                            for (int P = 0; P < npoints; ++P) {
                                va[d][P] *= w[P];
                                vb[d][P] *= w[P];
                            }
                    }
                    split.coef += seconds_since(mark);

                    // Coefficient sets of the batch's patterns per run and coefficient slice:
                    // acc[grow..] = CW[row..] S + beta acc[grow..].
                    mark = std::chrono::steady_clock::now();
                    const int ncw = 2 * nk;
                    for (const BatchRun& run : bp.runs)
                        for (int g = 0; g < ng; ++g)
                            C_DGEMM('N', 'N', run.nrow, npoints, ncw, 1.0, bp.CW.data() + (size_t)run.row * ncw, ncw,
                                    S + (size_t)g * max_points, ng * max_points, run.beta,
                                    acc + run.grow * cls_stride + (size_t)g * max_points, ng * max_points);
                    split.cw += seconds_since(mark);
                }
                if (pats.empty()) continue;

                // Energy gradient of every energy_gradient pattern of the group from its core set
                // and its own active sets (the orbital rows, the AO rows with the core class from
                // the block's K tables, binned).
                if (!egrad_g.empty()) {
                    mark = std::chrono::steady_clock::now();
                    double** chi_d[3] = {chix, chiy, chiz};
                    if (Ncore > 0) gradient_core_tables(npoints, nlocal, Ncore, n_p, ansatz, chi, Cloc, max_functions, K);
                    for (int p : egrad_g) {
                        const double* core = acc + goff[p] * cls_stride;
                        gradient_orbital_rows(npoints, Ncore, Ncore, n_p, ansatz, max_points, nullptr,
                                              core + (size_t)act_set[p] * cls_stride, cls_stride, chi, chi_d, 0, false,
                                              TA, Qg);
                        gradient_ao_rows(npoints, nlocal, Ncore, n_p, Ncore, ansatz, max_points, max_functions, core,
                                         K, TA, Qg, Cloc, U1, T2);
                        gradient_bin(npoints, nlocal, ansatz, max_functions, U1, T2, b.phi_d, b.phi_dd, b.coll_funcs,
                                     function_map, center_of, block->parent(), ts.colsum.data(),
                                     ts.G[energy.row[p]]->pointer());
                    }
                    split.grad += seconds_since(mark);
                }

                // Basis values stacked once per block for the row projections.
                double** phi4 = rows_g ? ts.phi4->pointer() : nullptr;
                if (rows_g) {
                    mark = std::chrono::steady_clock::now();
                    stack_basis_values(npoints, nlocal, ansatz, phi, phix, phiy, phiz, phi4);
                    split.rows += seconds_since(mark);
                }
                for (int p : pats) {
                    const double* ap = acc + goff[p] * cls_stride;
                    if (patterns[p].output == FockPattern::Output::None) continue;
                    if (patterns[p].output == FockPattern::Output::Ao) {
                        // Full AO class matrices: V_cls = phi^T T + T^T phi with T_P = a0 phi_P +
                        // a . grad phi_P, plus sum_P a_t grad phi_P . grad phi_P^T (meta-GGA,
                        // add_tau_ao on T), the upper triangle scattered onto both triangles.
                        mark = std::chrono::steady_clock::now();
                        double** T = ts.T->pointer();
                        double** Vl = ts.Vloc->pointer();
                        for (int cls = 0; cls <= nact; ++cls) {
                            const double* a = ap + (size_t)cls * cls_stride;
                            vmicro::tap_rows(npoints, nlocal, ansatz, a, a + max_points, a + 2 * max_points,
                                             a + 3 * max_points, phi, phix, phiy, phiz, T);
                            C_DSYR2K('U', 'T', nlocal, npoints, 1.0, phi[0], b.coll_funcs, T[0], max_functions, 0.0,
                                     Vl[0], max_functions);
                            if (ansatz >= 2)
                                vmicro::add_tau_ao(npoints, nlocal, a + 4 * max_points, phix, phiy, phiz, T,
                                                   max_functions, Vl, max_functions);
                            const size_t m = (size_t)p * (1 + nact) + cls;
                            std::lock_guard<std::mutex> guard(ao_lock[m]);
                            vmicro::scatter_upper(nlocal, Vl, function_map, ao_p[m]);
                        }
                        split.ao += seconds_since(mark);
                        continue;
                    }
                    // MO rows over the local AO index: a wide core through its shared
                    // coefficient set, the other rows of window [o_lo, n_p) through their
                    // point tables (class rows, or pair rows of a pattern with carriers).
                    const int o_lo = shared_core ? Ncore : 0;
                    double** Q4 = ts.Q4->pointer();
                    double** wa = ts.wa->pointer();
                    if (pairs[p]) {
                        mark = std::chrono::steady_clock::now();
                        pattern_pair_tables(npoints, Ncore, nact, ansatz, o_lo, ap, set_layout, chi, chix, chiy, chiz,
                                            Q4);
                        split.rows += seconds_since(mark);
                    }
                    mark = std::chrono::steady_clock::now();
                    if (shared_core)
                        project_core_rows(npoints, nlocal, Ncore, ansatz, 1, ap, set_layout, 0, b.coll_funcs, phi,
                                          phix, phiy, phiz, chi, chix, chiy, chiz, n_p, *ts.core_work, n_p, 0, wa);
                    if (pairs[p]) {
                        project_q_rows(npoints, nlocal, ansatz, n_p - o_lo, Q4[0] + o_lo, n_p, b.coll_funcs,
                                       max_functions, phi, phix, phiy, phiz, phi4, wa[o_lo]);
                    } else {
                        project_class_rows(npoints, nlocal, n_p - o_lo, Ncore - o_lo, ansatz, 1, ap, set_layout, o_lo,
                                           b.coll_funcs, max_functions, phi, phix, phiy, phiz, phi4, chi, chix, chiy,
                                           chiz, Q4, n_p, n_p, o_lo, wa);
                    }
                    {
                        std::lock_guard<std::mutex> guard(row_lock[p]);
                        scatter_local_rows(n_p, nlocal, nbf_, function_map, wa,
                                           wrows.data() + (size_t)p * n_p * nbf_);
                    }
                    split.proj += seconds_since(mark);
                }
            }
        }
        if (chi_cache) chi_cache->filled = true;
        for (int bt = b0; bt < b1; ++bt) std::vector<double>().swap(plan[bt].CW);
    }
    if (any_egrad) build_on_threads(num_threads_, [&](int t) { point_workers_[t]->set_deriv(old_deriv[t]); });
    for (int p = 0; p < npat; ++p)
        if (energy.row[p] >= 0)
            for (int t = 0; t < num_threads_; ++t) energy.G[p]->add(sc.threads[t].G[energy.row[p]]);
    for (int t = 0; t < num_threads_; ++t) {
        const auto& ts = sc.threads[t];
        split_t[t].xc_d2 = ts.kw_memo.t_functional;
        split_t[t].xc_d1 = ts.kw.t_functional;
        split_t[t].xc_x = ts.kw_x.t_functional;
        split_t[t].copy = ts.kw_memo.t_copy + ts.kw.t_copy + ts.kw_x.t_copy;
    }
    for (const PatternResult::Split& s : split_t) {
        out.split.prologue += s.prologue;
        out.split.strings += s.strings;
        out.split.xc_d2 += s.xc_d2;
        out.split.xc_d1 += s.xc_d1;
        out.split.xc_x += s.xc_x;
        out.split.copy += s.copy;
        out.split.coef += s.coef;
        out.split.cw += s.cw;
        out.split.ao += s.ao;
        out.split.rows += s.rows;
        out.split.proj += s.proj;
        out.split.grad += s.grad;
    }

    // The MO rows of every row pattern, rows[p] = W_p Ca.
    {
        const auto mark = std::chrono::steady_clock::now();
        for (int p = 0; p < npat; ++p)
            if (patterns[p].output == FockPattern::Output::Rows)
                C_DGEMM('N', 'N', n_p, nmo, nbf_, 1.0, wrows.data() + (size_t)p * n_p * nbf_, nbf_, Ca_p[0], nmo, 0.0,
                        out.rows[p]->pointer()[0], nmo);
        out.split.proj += seconds_since(mark);
    }
    rx_scratch_ = ResponseScratch();
    timer_off("REKS: xc pattern sweep");
    return out;
}

void MicrostateXC::compute_response(const MicrostateSet& set, const std::vector<ResponseColumn>& cols,
                                    const MicrostateKernelMemo* memo, std::vector<SharedMatrix>& rows,
                                    OccupiedWindow window) {
    const char* who = "MicrostateXC::compute_response";
    check_functional(*functional_, set.Ca, who);
    const int ncols = static_cast<int>(cols.size());
    if (!set.Ca) throw PSIEXCEPTION(std::string(who) + ": the set carries no MO basis.");
    const int nmo = set.Ca->colspi()[0];
    const int n_p = set.Ncore + set.nact;
    const int nact = set.nact;
    const int Ncore = set.Ncore;
    const int n_micro = static_cast<int>(set.occ_a.size());
    const int ansatz = functional_->ansatz();
    // Occupied window: lam columns read, rows produced, and the core rows among them.
    const int win_lo = window.lo;
    const int win_n = (window.n < 0) ? n_p - win_lo : window.n;
    // The row projection numbers the active classes from the first active row of the
    // window, so a window starts in the core or at the first active MO.
    if (win_lo < 0 || win_n < 0 || win_lo + win_n > n_p || win_lo > Ncore)
        throw PSIEXCEPTION(std::string(who) + ": occupied window [" + std::to_string(win_lo) + ", " +
                           std::to_string(win_lo + win_n) + ") must lie within the n_p = " + std::to_string(n_p) +
                           " occupied MOs and start at or before the first active MO " + std::to_string(Ncore) +
                           ".");
    const int win_core = std::max(0, std::min(Ncore, win_lo + win_n) - win_lo);
    const bool shared_core = shared_core_rows(win_core, ansatz);
    const int nslices = kernel_slice_count(ansatz);
    const int max_functions = grid_->max_functions();
    const int max_points = grid_->max_points();
    const size_t nblocks = grid_->blocks().size();
    const int ng = coef_channel_count(ansatz);  // point coefficients per class: a0 (+ ax, ay, az) (+ a_t)

    rows.assign(ncols, nullptr);
    for (int c = 0; c < ncols; ++c) rows[c] = std::make_shared<Matrix>("Vx rows", win_n, nmo);
    if (ncols == 0 || n_micro == 0) return;
    check_memo(memo, nblocks, ansatz, who);

    // Column payloads; only the microstates some column uses are resolved and visited.
    std::vector<char> has_Z(ncols, 0);
    std::vector<std::vector<const double*>> A_of(ncols);
    std::vector<std::vector<char>> pair_on(ncols);
    std::vector<char> L_on(n_micro, 0);
    for (int c = 0; c < ncols; ++c)
        resolve_response_column(cols[c], n_micro, nbf_, n_p, nact, who, A_of[c], pair_on[c], L_on, has_Z[c]);
    const SetView v = view_set(set, nbf_, &L_on, who);
    if (v.L_use.empty()) return;
    const CarrierSweep carriers(v, A_of);
    const int n_slots = carriers.n_slots;

    std::vector<std::pair<int, int>> eval_pairs;
    const std::vector<KeyRef> key_ref = resolve_keys(v, memo, who, eval_pairs);
    const int n_eval = static_cast<int>(eval_pairs.size());
    const int chunk = batch_chunk(n_eval, max_points);
    // The strings of the on-the-fly keys, the only rows of the exchange table they read.
    const std::vector<int> x_ids = pair_strings(eval_pairs, {});
    const int chunk_x = batch_chunk(static_cast<int>(x_ids.size()), max_points);

    ResponseScratch::Shape shape;
    shape.sweep = 0;
    shape.nbf = nbf_;
    shape.nmo = nmo;
    shape.n_p = n_p;
    shape.nact = nact;
    shape.n_micro = n_micro;
    shape.n_strings = v.n_strings;
    shape.ncols = ncols;
    shape.n_eval = n_eval;
    shape.chunk = chunk;
    shape.n_memo = 0;
    shape.chunk_memo = 0;
    shape.n_keys = 0;
    shape.n_ao = 0;
    shape.n_slots = n_slots;
    shape.win_lo = win_lo;
    shape.win_n = win_n;
    shape.n_grad = 0;
    shape.natom = 0;
    shape.max_points = max_points;
    shape.max_functions = max_functions;
    shape.ansatz = ansatz;
    shape.num_threads = num_threads_;
    build_response_scratch(shape);
    ResponseScratch& sc = rx_scratch_;

    const std::vector<double> core_occ(Ncore, 1.0);
    double** Ca_p = set.Ca->pointer();
    MicrostateChiCache* chi_cache = chi_cache_for(set, n_p);
    // The CY_occ of every column with a rank-structured part, for the joint lam product.
    std::vector<double**> CY_p(ncols, nullptr);
    bool any_Z = false;
    for (int c = 0; c < ncols; ++c) {
        if (!has_Z[c]) continue;
        CY_p[c] = cols[c].CY_occ->pointer();
        any_Z = true;
    }
    const double cutoff = v2_rho_cutoff_;
    const size_t cls_stride = (size_t)ng * max_points;          // one class's coefficient rows
    const size_t col_stride = (size_t)(1 + nact) * cls_stride;   // one column's classes
    // The core class of the window: without core rows its pieces are zero and its class
    // rows are not projected, so the class terms leave it out.
    const bool core_terms = (win_core > 0);
    CoefLayout planar;
    planar.set_stride = col_stride;
    planar.cls_stride = cls_stride;
    planar.pt_stride = 1;
    planar.comp_stride = max_points;

    // Weighted-AO occupied rows of every column over the window, [ncols][win_n][nbf],
    // shared by the threads: a block's rows are scattered in under one lock per column,
    // so only same-column scatters collide (the scatter is win_n nlocal adds against the
    // win_n nlocal npoints of the projection before it).
    std::vector<double> wrows((size_t)ncols * win_n * nbf_, 0.0);
    std::vector<std::mutex> col_lock(ncols);

    std::vector<ResponseSplit> split_t(num_threads_);
    timer_on("REKS: xc response sweep");
#pragma omp parallel num_threads(num_threads_)
    {
        int rank = 0;
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif
        auto pworker = point_workers_[rank];
        auto& ts = sc.threads[rank];
        ResponseSplit& split = split_t[rank];

        double** Cloc = ts.Cloc->pointer();
        ChiSlot chi_slot;
        chi_slot.scratch = ts.chi4.data();
        chi_slot.rows = ts.chi_rows.data();
        chi_slot.cache = chi_cache;
        double** ClocY = ts.ClocY->pointer();
        double** lam_view[4];
        StringDensities sd;
        sd.rho = ts.SDrho->pointer();
        if (ansatz >= 1) {
            sd.gx = ts.SDgx->pointer(); sd.gy = ts.SDgy->pointer(); sd.gz = ts.SDgz->pointer();
            sd.gam = ts.SDgam->pointer();
        }
        if (ansatz >= 2) sd.tau = ts.SDtau->pointer();
        double* pieces = ts.pieces.data();
        double* acc = ts.acc.data();
        // Trial densities of one (L, column) pair, alpha (rho, gx, gy, gz, t) then beta, and
        // the beta kernel output of the pair before its class fold.
        double* trial = ts.trial.data();
        double* out = ts.out.data();
        // The run of microstates with alpha string run_sa (L_use is sorted by it): per column
        // the string's unscaled trial density (built when s_on) and the alpha kernel output
        // summed over the run, folded once into the string's classes when the run ends.
        double* srun = ts.srun.data();
        RunRows orun(ts.orun.data(), ncols, ng, max_points);
        std::vector<char> s_on(ncols, 0);
        int run_sa = -1;
        auto end_run = [&](int npoints) {
            if (run_sa < 0) return;
            const ClassTerms terms = v.class_terms(run_sa, core_terms);
            for (int c = 0; c < ncols; ++c) {
                orun.fold(c, npoints, terms, acc + (size_t)c * col_stride, cls_stride);
                s_on[c] = 0;
            }
            run_sa = -1;
        };
        double* w_eff = ts.w_eff.data();
        // Packed active products of the block [npk][ng][npoints] and the carrier trial
        // densities of the current microstate range [slot][ng][npoints], the columns'
        // carriers at consecutive slots.
        double* xcar = ts.xcar.data();
        CarrierCursor cur(carriers, ts.tcar.data());
        auto spin_values = [&](const double* base) {
            SpinPointValues sv;
            sv.rho = base;
            if (ansatz >= 1) { sv.gx = base + max_points; sv.gy = base + 2 * max_points; sv.gz = base + 3 * max_points; }
            if (ansatz >= 2) sv.t = base + 4 * max_points;
            return sv;
        };
        // The clocks of the thread workers start from zero for this sweep.
        KernelWorker& kw = ts.kw;
        kw.reset_clock();
        // Exchange per string when the split is on (null otherwise): the key worker then
        // holds the correlation part and the string columns are added into its slices.
        KernelWorker& kw_x = ts.kw_x;
        kw_x.reset_clock();
        ExchangeStrings* xs = ts.xstrings.get();
        std::vector<double*> eval_dst(n_eval);
        const std::vector<OutputRoute> eval_routes = kernel_slice_routes(nslices, eval_dst);
        const double* kslice[kNumKernelSlices] = {nullptr};

#pragma omp for schedule(guided)
        for (size_t Q = 0; Q < nblocks; ++Q) {
            auto block = grid_->blocks()[Q];
            const double* w = block->w();
            const auto& function_map = block->functions_local_to_global();
            if (function_map.empty()) continue;
            auto mark = std::chrono::steady_clock::now();
            const BlockBasis b = block_prologue(*pworker, block, Q, ansatz, ansatz >= 1 ? 1 : 0, false, v, core_occ,
                                                Ca_p, Cloc, chi_slot, sd);
            split.prologue += seconds_since(mark) - b.t_strings;
            split.strings += b.t_strings;
            const int npoints = b.npoints;
            const int nlocal = b.nlocal;
            double** phi = b.phi;
            double** phix = b.phi_d[0];
            double** phiy = b.phi_d[1];
            double** phiz = b.phi_d[2];
            double** chi = b.chi;
            double** chix = b.chix;
            double** chiy = b.chiy;
            double** chiz = b.chiz;
            if (n_eval) {
                for (int e = 0; e < n_eval; ++e) eval_dst[e] = ts.eval_slab.data() + (size_t)e * nslices * npoints;
                if (xs) {
                    xs->set_block(npoints);
                    evaluate_strings(kw_x, chunk_x, npoints, ansatz, sd, *xs, &x_ids);
                }
                evaluate_string_pairs(kw, chunk, npoints, ansatz, eval_pairs, sd, eval_routes, xs);
            }

            // Rank-structured part of every column: lam = phi CY_occ over the occupied
            // window (all columns in one product) and the class products of
            // response_pieces; the class accumulators of every column start from zero.
            mark = std::chrono::steady_clock::now();
            if (any_Z)
                build_column_lam(npoints, nlocal, win_lo, win_n, ansatz, b.coll_funcs, ncols, CY_p.data(),
                                 function_map, phi, phix, phiy, phiz, ClocY, ts.lam4.data(), ts.lam_rows.data(),
                                 lam_view);
            for (int c = 0; c < ncols; ++c) {
                if (!has_Z[c]) continue;
                response_pieces(npoints, Ncore, nact, win_lo, win_n, ansatz, max_points, chi, chix, chiy, chiz,
                                lam_view[0], lam_view[1], lam_view[2], lam_view[3], c * win_n,
                                pieces + (size_t)c * col_stride);
            }
            zero_rows(acc, (size_t)ncols * (1 + nact) * ng, max_points, npoints);
            split.pieces += seconds_since(mark);
            mark = std::chrono::steady_clock::now();

            // Microstate-outer over ranges of L_use: the packed active products of the block
            // once, per range the carrier trial densities of every column's carriers in the
            // range (one DGEMM over the range's packed aggregates), then per microstate the
            // kernel slices of L are read once. The trial density of a string comes from the
            // column's class pieces over the string's class terms, S_s = sum_k occ_k pc[cls_k];
            // the alpha one once per run of equal alpha strings. A (L, column) pair without a
            // carrier applies the kernel to (S_a, S_b) with the column weight as its scale; a
            // pair with a carrier to tr_s = w_L S_s + tc_s at scale 1. The alpha output sums
            // over the run and is folded once at its end, the beta output (written by the
            // kernel) per pair, into the run buffer when the two strings coincide:
            //   acc[cls_k] += occ_k out_s   over the class terms k of string s.
            if (n_slots) carrier_products(npoints, Ncore, nact, ansatz, chi, chix, chiy, chiz, xcar);
            for (size_t ri = 0; ri < carriers.ranges.size(); ++ri) {
                cur.begin_range(ri, ng, npoints, xcar);
                for (int j = carriers.ranges[ri].first; j < carriers.ranges[ri].second; ++j) {
                    const int L = v.L_use[j];
                    const KeyRef& kr = key_ref[v.key_of[L]];
                    const double* kbase = (kr.slab >= 0) ? memo->kernel.record(kr.slab) + memo->kernel.block_offset[Q]
                                                         : ts.eval_slab.data() + (size_t)kr.eval * nslices * npoints;
                    for (int s = 0; s < nslices; ++s)
                        kslice[s] = kbase + (size_t)(kr.swapped ? kernel_slice_mirror(s) : s) * npoints;
                    const int sa = v.str_a[L], sb = v.str_b[L];
                    const SpinPointValues rho_a = sd.spin(sa, ansatz);
                    const SpinPointValues rho_b = sd.spin(sb, ansatz);
                    for (int P = 0; P < npoints; ++P)
                        w_eff[P] = (rho_a.rho[P] + rho_b.rho[P] > cutoff) ? w[P] : 0.0;

                    if (sa != run_sa) {
                        end_run(npoints);
                        run_sa = sa;
                    }
                    const ClassTerms terms_a = v.class_terms(sa, core_terms);
                    const ClassTerms terms_b = v.class_terms(sb, core_terms);
                    const bool same = (sa == sb);
                    for (int c = 0; c < ncols; ++c) {
                        if (!pair_on[c][L]) continue;
                        const double wl = has_Z[c] ? cols[c].w[L] : 0.0;
                        const double* pc = pieces + (size_t)c * col_stride;
                        const double* tc_a = cur.slot(c, L, 0);
                        const double* tc_b = cur.slot(c, L, 1);
                        double* S = srun + (size_t)c * cls_stride;
                        if (wl != 0.0 && !s_on[c]) {
                            class_trial_density(npoints, ng, max_points, 1.0, terms_a, pc, cls_stride, nullptr, S);
                            s_on[c] = 1;
                        }
                        double* O = orun.get(c, npoints);
                        const double* tr_a = S;
                        const double* tr_b = S;
                        double scale = wl;
                        if (tc_a || tc_b) {
                            class_trial_density(npoints, ng, max_points, wl, kSelf, S, 0, tc_a, trial);
                            if (same)
                                class_trial_density(npoints, ng, max_points, wl, kSelf, S, 0, tc_b, trial + cls_stride);
                            else
                                class_trial_density(npoints, ng, max_points, wl, terms_b, pc, cls_stride, tc_b,
                                                    trial + cls_stride);
                            tr_a = trial;
                            tr_b = trial + cls_stride;
                            scale = 1.0;
                        } else if (!same) {
                            class_trial_density(npoints, ng, max_points, 1.0, terms_b, pc, cls_stride, nullptr,
                                                trial + cls_stride);
                            tr_b = trial + cls_stride;
                        }
                        vx_point_accumulate(npoints, ansatz, w_eff, scale, rho_a, rho_b, kslice, spin_values(tr_a),
                                            spin_values(tr_b), max_points, O, same ? O : out);
                        if (!same)
                            class_fold(npoints, ng, max_points, terms_b, out, acc + (size_t)c * col_stride, cls_stride);
                    }
                }
            }
            end_run(npoints);

            split.kernel += seconds_since(mark);
            mark = std::chrono::steady_clock::now();

            // The class rows of every column: a wide core projects through its shared
            // coefficients with the active rows apart; a narrow window otherwise projects as
            // one set of rows.
            if (shared_core) {
                const int win_act = win_n - win_core;
                project_core_rows(npoints, nlocal, win_core, ansatz, ncols, acc, planar, win_lo, b.coll_funcs, phi,
                                  phix, phiy, phiz, chi, chix, chiy, chiz, n_p, *ts.core_work, win_n, 0,
                                  ts.wa->pointer());
                project_class_rows(npoints, nlocal, win_act, 0, ansatz, ncols, acc, planar, win_lo + win_core,
                                   b.coll_funcs, max_functions, phi, phix, phiy, phiz, nullptr, chi, chix, chiy, chiz,
                                   ts.Q4->pointer(), ncols * win_act, win_n, win_core, ts.wa->pointer());
            } else {
                project_class_rows(npoints, nlocal, win_n, win_core, ansatz, ncols, acc, planar, win_lo, b.coll_funcs,
                                   max_functions, phi, phix, phiy, phiz, nullptr, chi, chix, chiy, chiz,
                                   ts.Q4->pointer(), ncols * win_n, win_n, 0, ts.wa->pointer());
            }
            for (int c = 0; c < ncols; ++c) {
                std::lock_guard<std::mutex> guard(col_lock[c]);
                scatter_local_rows(win_n, nlocal, nbf_, function_map, ts.wa->pointer() + (size_t)c * win_n,
                                   wrows.data() + (size_t)c * win_n * nbf_);
            }
            split.project += seconds_since(mark);
        }
        split.xc_eval = kw.t_functional + kw_x.t_functional;
        split.xc_copy = kw.t_copy + kw_x.t_copy;
    }
    if (chi_cache) chi_cache->filled = true;
    ++rx_split_.calls;
    for (const ResponseSplit& s : split_t) {
        rx_split_.prologue += s.prologue;
        rx_split_.strings += s.strings;
        rx_split_.xc_eval += s.xc_eval;
        rx_split_.xc_copy += s.xc_copy;
        rx_split_.pieces += s.pieces;
        rx_split_.kernel += s.kernel;
        rx_split_.project += s.project;
    }

    // The MO projection rows[c] = W_c Ca.
    for (int c = 0; c < ncols; ++c)
        C_DGEMM('N', 'N', win_n, nmo, nbf_, 1.0, wrows.data() + (size_t)c * win_n * nbf_, nbf_, Ca_p[0], nmo, 0.0,
                rows[c]->pointer()[0], nmo);
    timer_off("REKS: xc response sweep");
}

// XC response gradient of microstate ensembles. Every term has the shape
//   sum_P w [ s(P) d rho_D/dR + vec(P) . d(grad rho_D)/dR ]
// with per-point coefficients (s, vec) and a rank-structured density D; the code
// forms T_P = -2 w (s phi_P + vec . grad phi_P), U = T D and contracts U with grad phi
// (term 1), and for GGA T2_d = -2 w vec_d (phi D) with the AO hessian (term 2), the
// MGGA tau term (coefficient t) riding on term 2 with (d_d phi) D:
//   T2_d += -2 w t (d_d phi D),   d/dR_A d_d phi_m = -d_k d_d phi_m (m on A).
// With D = sum_o N_o Ca_o Ca_o^T the per-orbital coefficients are accumulated on the grid
// per class (then scaled to the pattern convention, gradient_orbital_rows) before ONE skinny
// DGEMM per block and responding target:
//   f''-chain of the response: (sD^s, vD^s[, tD^s]) of response_gradient_coefficients       weight N^s_{L,o}
//   f'-chain of the response:  the energy-term coefficients on the response density
//                              P^s_L = w[L] sum_o N_o (B_o Ca_o^T + Ca_o B_o^T) + Ca_act A Ca_act^T,
//                              B = CY_occ: weight w[L] N^s_{L,o} on the (lam_o, chi_o) pairs and
//                              the carrier rows R_q = sum_p M_0,qp chi_p + sum_d M_d,qp d_d chi_p,
//                              R2_d,q = sum_p M_d,qp chi_p (+ M_t,qp d_d chi_p) with
//                              M_c = sum_{L,s} f_c^{L,s} A^{L,s}, f = -2 w (v_rho^s, vec1^s[, v_tau^s]);
//                              its tau term -2 w b_t (Ca_o d_d lam_o + B_o d_d chi_o) and the
//                              M_t part ride on term 2.
// The grid response rides in the same pass: the Becke weight derivative of every point
// once, against the per-target integrand (the target's given integrand + zkI), and the
// rigid translation as minus the per-point row sums of the same contractions, binned to
// the point's parent atom.
// The functional values come once per canonical key some target responds on (the mirror
// microstate reads the first derivatives with the spins exchanged and the kernel slices
// through kernel_slice_mirror): the keys without a memo record from a deriv-2 call, the
// other keys' kernel slices from their record and their first derivatives from it too when
// it is extended, else from a deriv-1 call.
std::vector<SharedMatrix> MicrostateXC::compute_gradient(const MicrostateSet& set,
                                                         const std::vector<GradientTarget>& targets,
                                                         const MicrostateKernelMemo* memo) {
    const char* who = "MicrostateXC::compute_gradient";
    check_functional(*functional_, set.Ca, who);
    if (!set.Ca) throw PSIEXCEPTION(std::string(who) + ": the set carries no MO basis.");
    const int ansatz = functional_->ansatz();
    const int ntargets = static_cast<int>(targets.size());
    const int nmo = set.Ca->colspi()[0];
    const int Ncore = set.Ncore;
    const int nact = set.nact;
    const int n_p = Ncore + nact;
    const int n_micro = static_cast<int>(set.occ_a.size());
    auto mol = primary_->molecule();
    const int natom = mol->natom();
    const int max_functions = grid_->max_functions();
    const int max_points = grid_->max_points();
    const size_t nblocks = grid_->blocks().size();

    std::vector<const double*> integrands(ntargets);
    for (int t = 0; t < ntargets; ++t) integrands[t] = targets[t].integrand;
    if (ntargets == 0 || n_micro == 0) return weight_gradient(integrands);
    for (size_t Q = 0; Q < nblocks; ++Q)
        if (!grid_->blocks()[Q]->parent())
            throw PSIEXCEPTION(std::string(who) + ": the grid blocks carry no per-point parent atom.");

    // Target payloads: the rank-structured response part (w, CY_occ) and the carrier
    // aggregates A^{t,L,s}. A microstate is visited when some target responds on it.
    std::vector<char> has_Z(ntargets, 0);
    std::vector<int> resp_index(ntargets, -1);
    std::vector<std::vector<const double*>> A_of(ntargets, std::vector<const double*>(2 * n_micro, nullptr));
    std::vector<std::vector<char>> pair_on(ntargets, std::vector<char>(n_micro, 0));
    std::vector<char> L_on(n_micro, 0);
    int n_resp = 0;
    for (int t = 0; t < ntargets; ++t) {
        const GradientTarget& tg = targets[t];
        if (!tg.resp) continue;
        resolve_response_column(*tg.resp, n_micro, nbf_, n_p, nact, who, A_of[t], pair_on[t], L_on, has_Z[t]);
        if (std::find(pair_on[t].begin(), pair_on[t].end(), 1) != pair_on[t].end()) resp_index[t] = n_resp++;
    }
    const SetView v = view_set(set, nbf_, &L_on, who);
    if (v.L_use.empty()) return weight_gradient(integrands);
    std::vector<SharedMatrix> G(ntargets);
    for (int t = 0; t < ntargets; ++t) G[t] = std::make_shared<Matrix>("XC Gradient", natom, 3);
    // Grid points before every block: where a block's integrand values start.
    std::vector<size_t> point_off(nblocks);
    {
        size_t total = 0;
        for (size_t Q = 0; Q < nblocks; ++Q) {
            point_off[Q] = total;
            total += static_cast<size_t>(grid_->blocks()[Q]->npoints());
        }
    }
    const int n_use = static_cast<int>(v.L_use.size());
    const CarrierSweep carriers(v, A_of);
    const int n_slots = carriers.n_slots;
    const int npk = carriers.npk;
    // (L, spin) slots on which some target has a carrier.
    std::vector<char> car_on(2 * (size_t)n_micro, 0);
    for (int t = 0; t < ntargets; ++t)
        for (size_t k = 0; k < car_on.size(); ++k)
            if (A_of[t][k]) car_on[k] = 1;

    // Functional values per canonical pair on a block in the extended memo record layout
    // (kernel slices, then V_RHO_A, V_RHO_B[, V_TAU_A, V_TAU_B]); vals1 holds the appended
    // first derivatives alone.
    const int nslices = kernel_slice_count(ansatz);
    const int nval = memo_record_width(ansatz, true);
    const int npot = nval - nslices;
    check_memo(memo, nblocks, ansatz, who);
    const bool rec_potentials = memo && memo->kernel.width == nval;

    // Canonical pairs (every one some target responds on): a pair without a memo record is
    // evaluated at deriv 2; a pair with one reads its kernel slices there and its first
    // derivatives too from an extended record, else from a deriv-1 call. Per key: its
    // region in vals1 or vals2, its memo record, and whether it is the mirror of the
    // canonical orientation.
    std::vector<std::pair<int, int>> eval_pairs;
    const std::vector<KeyRef> key_ref = resolve_keys(v, memo, who, eval_pairs);
    const int n_keys = static_cast<int>(v.keys.size());
    struct KeySource {
        int d1 = -1;
        int d2 = -1;
        int slab = -1;
        bool swapped = false;
    };
    // Source of every canonical pair, memo record m at slot m and on-the-fly pair e at
    // n_slab + e, set by the first key that reaches it; every key copies its pair's source.
    const int n_slab = memo ? memo->kernel.n : 0;
    std::vector<KeySource> pair_src(n_slab + eval_pairs.size());
    std::vector<char> placed(pair_src.size(), 0);
    std::vector<KeySource> key_src(n_keys);
    std::vector<std::pair<int, int>> d1_pairs, d2_pairs;
    int n_rec = 0;
    for (int k = 0; k < n_keys; ++k) {
        const KeyRef& kr = key_ref[k];
        const size_t slot = (kr.slab >= 0) ? (size_t)kr.slab : n_slab + (size_t)kr.eval;
        KeySource& ps = pair_src[slot];
        if (!placed[slot]) {
            placed[slot] = 1;
            bool swapped = false;
            const auto c = v.canonical(k, swapped);
            ps.slab = kr.slab;
            if (kr.slab < 0) {
                ps.d2 = static_cast<int>(d2_pairs.size());
                d2_pairs.push_back(c);
            } else if (rec_potentials) {
                ++n_rec;
            } else {
                ps.d1 = static_cast<int>(d1_pairs.size());
                d1_pairs.push_back(c);
            }
        }
        key_src[k] = ps;
        key_src[k].swapped = kr.swapped;
    }
    const int n_d1 = static_cast<int>(d1_pairs.size());
    const int n_d2 = static_cast<int>(d2_pairs.size());
    if (reks::report::reports(4))
        outfile->Printf("       XC gradient sweep: %d microstates, %d strings, %d keys at deriv 1, %d at deriv 2, "
                        "%d from memo records; %d memo records of %d values per point\n",
                        n_use, v.n_strings, n_d1, n_d2, n_rec, memo ? memo->kernel.n : 0,
                        memo ? memo->kernel.width : 0);
    const int chunk_d1 = batch_chunk(n_d1, max_points);
    const int chunk_d2 = batch_chunk(n_d2, max_points);
    // The strings of the evaluated pairs, the only rows of the exchange table they read.
    const std::vector<int> x_ids = pair_strings(d1_pairs, d2_pairs);
    const int chunk_x = batch_chunk(static_cast<int>(x_ids.size()), max_points);
    const int nb = basis_channel_count(ansatz);    // chi, lam: value (+ x, y, z)
    const int ngD = coef_channel_count(ansatz);    // base-density family: S, Vx, Vy, Vz (+ Tau)
    const int ngP = coef_channel_count(ansatz);    // response-density family: S, Vx, Vy, Vz (+ Tau)
    const int ngR = coef_channel_count(ansatz);    // response pieces and trials: rho, x, y, z (+ t)
    const size_t clsD = (size_t)ngD * max_points, tgtD = (size_t)(1 + nact) * clsD;
    const size_t clsP = (size_t)ngP * max_points, tgtP = (size_t)(1 + nact) * clsP;
    const size_t clsR = (size_t)ngR * max_points, tgtR = (size_t)(1 + nact) * clsR;
    const size_t stride_R = (size_t)max_points * nact;
    // Without core orbitals the core class has zero pieces and no contraction rows, so
    // the class terms leave it out.
    const bool core_terms = (Ncore > 0);

    GradientScratch::Shape shape;
    shape.nbf = nbf_;
    shape.nmo = nmo;
    shape.n_p = n_p;
    shape.nact = nact;
    shape.n_micro = n_micro;
    shape.n_strings = v.n_strings;
    shape.n_d1 = n_d1;
    shape.chunk_d1 = chunk_d1;
    shape.n_d2 = n_d2;
    shape.chunk_d2 = chunk_d2;
    shape.ntargets = ntargets;
    shape.n_resp = n_resp;
    shape.n_slots = n_slots;
    shape.max_points = max_points;
    shape.max_functions = max_functions;
    shape.ansatz = ansatz;
    shape.num_threads = num_threads_;
    shape.natom = natom;
    GradientScratch& sc = gx_scratch_;
    if (!(sc.shape == shape)) {
        sc.shape = GradientScratch::Shape();
        sc.threads.clear();
        sc.threads.resize(num_threads_);
        const int nsd = v.n_strings + 1;
        const int gsd = (ansatz >= 1) ? nsd : 1;
        const int tsd = (ansatz >= 2) ? nsd : 1;
        const int hpts = (ansatz >= 1) ? 3 * max_points : 1;
        build_on_threads(num_threads_, [&](int th) {
            auto& ts = sc.threads[th];
            ts.Cloc = std::make_shared<Matrix>("Cloc", max_functions, n_p);
            ts.chi4.resize((size_t)nb * max_points * n_p);
            ts.chi_rows.assign((size_t)nb * max_points, nullptr);
            if (n_resp) {
                ts.ClocY = std::make_shared<Matrix>("ClocY", max_functions, n_resp * n_p);
                ts.lam4.resize((size_t)nb * max_points * n_resp * n_p);
                ts.lam_rows.assign((size_t)nb * max_points, nullptr);
            }
            ts.SDrho = std::make_shared<Matrix>("SDrho", nsd, max_points);
            ts.SDgx = std::make_shared<Matrix>("SDgx", gsd, max_points);
            ts.SDgy = std::make_shared<Matrix>("SDgy", gsd, max_points);
            ts.SDgz = std::make_shared<Matrix>("SDgz", gsd, max_points);
            ts.SDgam = std::make_shared<Matrix>("SDgam", gsd, max_points);
            ts.SDtau = std::make_shared<Matrix>("SDtau", tsd, max_points);
            ts.vals1.resize((size_t)n_d1 * npot * max_points);
            ts.vals2.resize((size_t)n_d2 * nval * max_points);
            ts.vec1.resize((size_t)6 * max_points);
            ts.pieces.resize((size_t)n_resp * tgtR);
            ts.trial.resize((size_t)2 * ngR * max_points);
            ts.rcoef.resize((size_t)((ansatz >= 2) ? 11 : 9) * max_points);
            ts.xcar.resize(n_slots ? (size_t)npk * ngR * max_points : 0);
            ts.tcar.resize((size_t)n_slots * ngR * max_points);
            ts.mcar.resize(n_slots ? (size_t)npk * ngR * max_points : 0);
            ts.fcar.resize(n_slots ? (size_t)2 * ngR * max_points : 0);
            ts.srun.resize((size_t)n_resp * clsR);
            ts.drun.resize((size_t)n_resp * clsD);
            ts.prun.resize((size_t)n_resp * clsP);
            ts.accD.resize((size_t)n_resp * tgtD);
            ts.accP.resize((size_t)n_resp * tgtP);
            ts.R.resize((size_t)n_resp * stride_R);
            ts.R2.resize((size_t)n_resp * 3 * stride_R);
            ts.I.resize((size_t)ntargets * max_points);
            ts.TA = std::make_shared<Matrix>("TA", max_points, n_p);
            ts.tC = std::make_shared<Matrix>("tC", max_points, n_p);
            ts.U1 = std::make_shared<Matrix>("U1", max_points, max_functions);
            ts.Q = std::make_shared<Matrix>("Q", hpts, n_p);
            ts.Q2 = std::make_shared<Matrix>("Q2", hpts, n_p);
            ts.T2 = std::make_shared<Matrix>("T2", hpts, max_functions);
            if (Ncore > 0) ts.K = std::make_shared<Matrix>("K", nb * max_points, max_functions);
            ts.colsum.resize((size_t)3 * max_functions);
            ts.dw.resize((size_t)3 * natom);
            ts.G.resize(ntargets);
            for (int t = 0; t < ntargets; ++t) ts.G[t] = std::make_shared<Matrix>("G Temp", natom, 3);
        });
        // The functional workers are built by the calling thread.
        for (int th = 0; th < num_threads_; ++th) {
            auto& ts = sc.threads[th];
            // With the exchange split off, the pair workers evaluate the correlation part
            // and the exchange worker the strings of the evaluated pairs at the sweep's
            // highest derivative.
            SuperFunctional& pair_functional = split_exchange() ? *c_functional_ : *functional_;
            if (n_d1) ts.kw_d1.build(pair_functional, ansatz, 1, chunk_d1 * max_points);
            if (n_d2) ts.kw_d2.build(pair_functional, ansatz, 2, chunk_d2 * max_points);
            if (split_exchange() && (n_d1 || n_d2))
                build_exchange_strings(*x_functional_, ansatz, n_d2 ? 2 : 1, v.n_strings, max_points, ts.kw_x,
                                       ts.xstrings);
        }
        sc.shape = shape;

        // Footprint of one thread's scratch: the per-block point tables (chi, lam, class
        // pieces, trials, run buffers, class accumulators, carrier tables, contraction work)
        // and the functional values of the keys (vals1, vals2).
        const auto& t0 = sc.threads[0];
        auto mat = [](const SharedMatrix& m) { return m ? (size_t)m->rowspi()[0] * m->colspi()[0] : (size_t)0; };
        const size_t points = mat(t0.Cloc) + t0.chi4.size() + mat(t0.ClocY) + t0.lam4.size() + mat(t0.SDrho) +
                              mat(t0.SDgx) + mat(t0.SDgy) + mat(t0.SDgz) + mat(t0.SDgam) + mat(t0.SDtau) +
                              t0.vec1.size() + t0.pieces.size() + t0.trial.size() + t0.rcoef.size() +
                              t0.srun.size() + t0.drun.size() + t0.prun.size() +
                              t0.xcar.size() + t0.tcar.size() + t0.mcar.size() + t0.fcar.size() + t0.accD.size() +
                              t0.accP.size() + t0.R.size() + t0.R2.size() + t0.I.size() + mat(t0.TA) + mat(t0.tC) +
                              mat(t0.U1) + mat(t0.Q) + mat(t0.Q2) + mat(t0.T2) + mat(t0.K);
        const size_t vals = t0.vals1.size() + t0.vals2.size();
        const double mib = 8.0 / 1048576.0;
        if (reks::report::reports(4))
            outfile->Printf("       XC gradient scratch: %d threads x %.1f MiB (point tables %.1f, functional "
                            "values %.1f)\n",
                            num_threads_, mib * (points + vals), mib * points, mib * vals);
    }

    const std::vector<double> core_occ(Ncore, 1.0);
    double** Ca_p = set.Ca->pointer();
    MicrostateChiCache* chi_cache = chi_cache_for(set, n_p);
    // The CY_occ of every responding target with a rank-structured part, at its lam slot.
    std::vector<double**> CY_p(n_resp, nullptr);
    bool any_Z = false;
    for (int t = 0; t < ntargets; ++t) {
        if (resp_index[t] < 0 || !has_Z[t]) continue;
        CY_p[resp_index[t]] = targets[t].resp->CY_occ->pointer();
        any_Z = true;
    }
    const double cutoff = v2_rho_cutoff_;
    std::vector<int> center_of(nbf_);
    for (int m = 0; m < nbf_; ++m) center_of[m] = primary_->function_to_center(m);
    BeckeWeightDerivatives wengine(mol, grid_->grid_options().nucscheme);
    std::vector<BeckeWeightScratch> becke(num_threads_, BeckeWeightScratch(natom));

    // Term 1 reads grad phi, term 2 (GGA) the AO hessian: every thread sets its own worker's
    // collocation level for the sweep and restores it after.
    const int pderiv = (ansatz >= 1) ? 2 : 1;

    std::vector<GradientSplit> split_t(num_threads_);
    timer_on("REKS: xc gradient sweep");
#pragma omp parallel num_threads(num_threads_)
    {
        int rank = 0;
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif
        auto pworker = point_workers_[rank];
        const int old_deriv = pworker->deriv();
        pworker->set_deriv(pderiv);
        auto& ts = sc.threads[rank];
        GradientSplit& split = split_t[rank];
        for (int t = 0; t < ntargets; ++t) ts.G[t]->zero();

        double** Cloc = ts.Cloc->pointer();
        ChiSlot chi_slot;
        chi_slot.scratch = ts.chi4.data();
        chi_slot.rows = ts.chi_rows.data();
        chi_slot.cache = chi_cache;
        double** ClocY = n_resp ? ts.ClocY->pointer() : nullptr;
        double** lam_view[4] = {nullptr, nullptr, nullptr, nullptr};
        StringDensities sd;
        sd.rho = ts.SDrho->pointer();
        if (ansatz >= 1) {
            sd.gx = ts.SDgx->pointer(); sd.gy = ts.SDgy->pointer(); sd.gz = ts.SDgz->pointer();
            sd.gam = ts.SDgam->pointer();
        }
        if (ansatz >= 2) sd.tau = ts.SDtau->pointer();
        double* vec1 = ts.vec1.data();
        double* pieces = ts.pieces.data();
        double* trial = ts.trial.data();
        // Trial densities of one (target, L) pair: alpha (rho[, x, y, z][, t]), then beta.
        SpinPointValues p_s[2];
        for (int s = 0; s < 2; ++s) {
            double* base = trial + (size_t)s * clsR;
            p_s[s].rho = base;
            if (ansatz >= 1) {
                p_s[s].gx = base + max_points;
                p_s[s].gy = base + 2 * max_points;
                p_s[s].gz = base + 3 * max_points;
            }
            if (ansatz >= 2) p_s[s].t = base + 4 * max_points;
        }
        double* rcoef = ts.rcoef.data();
        double* sDa = rcoef; double* sDb = rcoef + max_points;
        double* vDa[3] = {rcoef + 2 * max_points, rcoef + 3 * max_points, rcoef + 4 * max_points};
        double* vDb[3] = {rcoef + 5 * max_points, rcoef + 6 * max_points, rcoef + 7 * max_points};
        double* zkI = rcoef + 8 * max_points;
        double* tDa = (ansatz >= 2) ? rcoef + 9 * max_points : nullptr;
        double* tDb = (ansatz >= 2) ? rcoef + 10 * max_points : nullptr;
        double* accD = ts.accD.data();
        double* accP = ts.accP.data();
        double* R = ts.R.data();
        double* R2 = ts.R2.data();
        double* I = ts.I.data();
        double** TA = ts.TA->pointer();
        double** tC = ts.tC->pointer();
        double** U1 = ts.U1->pointer();
        double** Q = ts.Q->pointer();
        double** Q2 = ts.Q2->pointer();
        double** T2 = ts.T2->pointer();
        double** K = ts.K ? ts.K->pointer() : nullptr;
        double* colsum = ts.colsum.data();
        double* dw = ts.dw.data();
        std::vector<double**> G_t(ntargets);
        for (int t = 0; t < ntargets; ++t) G_t[t] = ts.G[t]->pointer();
        BeckeWeightScratch& bscratch = becke[rank];
        // The clocks of the thread workers start from zero for this sweep.
        KernelWorker& kw_d1 = ts.kw_d1;
        KernelWorker& kw_d2 = ts.kw_d2;
        KernelWorker& kw_x = ts.kw_x;
        kw_d1.reset_clock();
        kw_d2.reset_clock();
        kw_x.reset_clock();
        ExchangeStrings* xs = ts.xstrings.get();
        std::vector<double*> dst_d1(n_d1), dst_d2(n_d2);
        const std::vector<const char*> pot_names = memo_potential_names(ansatz);
        const std::vector<OutputRoute> routes_d1 = name_routes(pot_names, 0, dst_d1);
        std::vector<OutputRoute> routes_d2 = kernel_slice_routes(nslices, dst_d2);
        const std::vector<OutputRoute> routes_d2p = name_routes(pot_names, nslices, dst_d2);
        routes_d2.insert(routes_d2.end(), routes_d2p.begin(), routes_d2p.end());
        const double* kslice[kNumKernelSlices] = {nullptr};
        // Packed active products of the block [npk][ngR][npoints]; per microstate range the
        // carrier table [slot][ngR][npoints], the targets' carriers at consecutive slots: a
        // slot holds the carrier's trial density until its (target, L) pair has read it, then
        // its coefficient row F; the carrier matrices of one target [ngR][npoints][npk]; the
        // coefficient rows of one microstate per carrier spin [2][ngR][npoints].
        double* xcar = ts.xcar.data();
        CarrierCursor cur(carriers, ts.tcar.data());
        double* mcar = ts.mcar.data();
        double* fcar = ts.fcar.data();
        // The run of microstates with alpha string run_sa (L_use is sorted by it): the
        // unscaled trial density of the string per responding target (built when s_on), and
        // the alpha parts of the base-density family (drun) and of the response-density
        // family (prun) per responding target summed over the run, with the beta parts of the
        // microstates whose two strings coincide, folded once into the string's classes when
        // the run ends.
        double* srun = ts.srun.data();
        RunRows drun(ts.drun.data(), n_resp, ngD, max_points);
        RunRows prun(ts.prun.data(), n_resp, ngP, max_points);
        std::vector<char> s_on(n_resp, 0);
        int run_sa = -1;
        auto end_run = [&](int npoints) {
            if (run_sa < 0) return;
            const ClassTerms terms = v.class_terms(run_sa, core_terms);
            for (int r = 0; r < n_resp; ++r) {
                drun.fold(r, npoints, terms, accD + (size_t)r * tgtD, clsD);
                prun.fold(r, npoints, terms, accP + (size_t)r * tgtP, clsP);
                s_on[r] = 0;
            }
            run_sa = -1;
        };

#pragma omp for schedule(guided)
        for (size_t Q_blk = 0; Q_blk < nblocks; ++Q_blk) {
            auto block = grid_->blocks()[Q_blk];
            const double* x = block->x();
            const double* y = block->y();
            const double* z = block->z();
            const double* w = block->w();
            const int* parent = block->parent();
            const auto& function_map = block->functions_local_to_global();
            if (function_map.empty()) continue;

            // Term 1 reads grad phi, term 2 (GGA) the AO hessian; the collocation at that
            // derivative level is not cached.
            auto mark = std::chrono::steady_clock::now();
            const BlockBasis b = block_prologue(*pworker, block, Q_blk, ansatz, pderiv, true, v, core_occ, Ca_p, Cloc,
                                                chi_slot, sd);
            split.prologue += seconds_since(mark) - b.t_strings;
            split.strings += b.t_strings;
            const int npoints = b.npoints;
            const int nlocal = b.nlocal;
            const int coll_funcs = b.coll_funcs;
            double** phi = b.phi;
            double** const* phi_d = b.phi_d;
            double** const (*phi_dd)[3] = b.phi_dd;
            double** phix = (ansatz >= 1) ? phi_d[0] : nullptr;
            double** phiy = (ansatz >= 1) ? phi_d[1] : nullptr;
            double** phiz = (ansatz >= 1) ? phi_d[2] : nullptr;
            double** chi = b.chi;
            double** chix = b.chix;
            double** chiy = b.chiy;
            double** chiz = b.chiz;
            double** chi_d[3] = {chix, chiy, chiz};

            for (int j = 0; j < n_d1; ++j) dst_d1[j] = ts.vals1.data() + (size_t)j * npot * npoints;
            for (int j = 0; j < n_d2; ++j) dst_d2[j] = ts.vals2.data() + (size_t)j * nval * npoints;
            if (xs) {
                xs->set_block(npoints);
                evaluate_strings(kw_x, chunk_x, npoints, ansatz, sd, *xs, &x_ids);
            }
            if (n_d1) evaluate_string_pairs(kw_d1, chunk_d1, npoints, ansatz, d1_pairs, sd, routes_d1, xs);
            if (n_d2) evaluate_string_pairs(kw_d2, chunk_d2, npoints, ansatz, d2_pairs, sd, routes_d2, xs);

            // Response columns on the block: lam = phi CY_occ (all responding targets in
            // one product) and the class pieces of every responding target with a
            // rank-structured part; the class accumulators start from zero.
            mark = std::chrono::steady_clock::now();
            if (any_Z)
                build_column_lam(npoints, nlocal, 0, n_p, ansatz, coll_funcs, n_resp, CY_p.data(), function_map, phi,
                                 phix, phiy, phiz, ClocY, ts.lam4.data(), ts.lam_rows.data(), lam_view);
            for (int t = 0; t < ntargets; ++t) {
                const int r = resp_index[t];
                if (r < 0 || !has_Z[t]) continue;
                response_pieces(npoints, Ncore, nact, 0, n_p, ansatz, max_points, chi, chix, chiy, chiz, lam_view[0],
                                lam_view[1], lam_view[2], lam_view[3], r * n_p, pieces + (size_t)r * tgtR);
            }
            zero_rows(accD, (size_t)n_resp * (1 + nact) * ngD, max_points, npoints);
            zero_rows(accP, (size_t)n_resp * (1 + nact) * ngP, max_points, npoints);
            std::fill(R, R + (size_t)n_resp * stride_R, 0.0);
            std::fill(R2, R2 + (size_t)n_resp * 3 * stride_R, 0.0);
            // Weight integrands of the block: the targets' given ones, then zkI added.
            for (int t = 0; t < ntargets; ++t) {
                double* I_t = I + (size_t)t * max_points;
                if (integrands[t])
                    std::copy(integrands[t] + point_off[Q_blk], integrands[t] + point_off[Q_blk] + npoints, I_t);
                else
                    std::fill(I_t, I_t + npoints, 0.0);
            }
            split.response += seconds_since(mark);

            // Microstate-outer over ranges of L_use. The packed active products of the block
            // once; at the start of a range the carrier trial densities of every target's
            // carriers in it (one DGEMM over the range's packed aggregates), at its end the
            // carrier matrices and the rows R, R2 of every target with carriers in it. Per
            // microstate the functional values of L's canonical key are read once, the mirror
            // microstate with the spins exchanged. The trial density of a responding (t, L)
            // pair per spin is tr_s = w[L] S_s + tc_s with S_s = sum_k occ_k pc[cls_k] over the
            // class terms of the spin's string (the alpha S once per run of equal alpha
            // strings); the response terms go into the base (f''-chain) and response (f'-chain)
            // families and the carrier slots. The beta parts fold into the classes of L's
            // beta string at once, the alpha parts (and the beta parts of a microstate whose
            // two strings coincide) sum over the run and fold at its end:
            //   acc[cls_k] += occ_k (c src_s + add_s)   over the class terms k of string s.
            const size_t ldt = (size_t)ngR * npoints;
            mark = std::chrono::steady_clock::now();
            if (n_slots) carrier_products(npoints, Ncore, nact, ansatz, chi, chix, chiy, chiz, xcar);
            split.carriers += seconds_since(mark);
            for (size_t ri = 0; ri < carriers.ranges.size(); ++ri) {
                mark = std::chrono::steady_clock::now();
                cur.begin_range(ri, ngR, npoints, xcar);
                split.carriers += seconds_since(mark);
                for (int j = carriers.ranges[ri].first; j < carriers.ranges[ri].second; ++j) {
                    const int L = v.L_use[j];
                    const KeySource& ks = key_src[v.key_of[L]];
                    // The key's values in the record layout: kernel slices at kbase (memo record or
                    // deriv-2 region), V_RHO_A, V_RHO_B[, V_TAU_A, V_TAU_B] at pbase (behind the
                    // slices, or the deriv-1 region). A mirror key reads the slices through
                    // kernel_slice_mirror and each A/B pair exchanged (sw); V_GAMMA_AA/AB/BB are
                    // kernel slices 3-5.
                    const double* kbase = (ks.slab >= 0) ? memo->kernel.record(ks.slab) + memo->kernel.block_offset[Q_blk]
                                                         : ts.vals2.data() + (size_t)ks.d2 * nval * npoints;
                    const double* pbase = (ks.d1 >= 0) ? ts.vals1.data() + (size_t)ks.d1 * npot * npoints
                                                       : kbase + (size_t)nslices * npoints;
                    for (int s = 0; s < nslices; ++s)
                        kslice[s] = kbase + (size_t)(ks.swapped ? kernel_slice_mirror(s) : s) * npoints;
                    const int sw = ks.swapped ? 1 : 0;
                    const double* v_rho[2] = {pbase + (size_t)sw * npoints, pbase + (size_t)(1 - sw) * npoints};
                    const double* v_gam[3] = {nullptr, nullptr, nullptr};
                    const double* v_tau[2] = {nullptr, nullptr};
                    if (ansatz >= 1) {
                        v_gam[0] = kslice[kVGammaAA];
                        v_gam[1] = kslice[kVGammaAB];
                        v_gam[2] = kslice[kVGammaBB];
                    }
                    if (ansatz >= 2) {
                        v_tau[0] = pbase + (size_t)(2 + sw) * npoints;
                        v_tau[1] = pbase + (size_t)(3 - sw) * npoints;
                    }
                    const int sa = v.str_a[L], sb = v.str_b[L];
                    const SpinPointValues rho_s[2] = {sd.spin(sa, ansatz), sd.spin(sb, ansatz)};
                    const ClassTerms terms_a = v.class_terms(sa, core_terms);
                    const ClassTerms terms_b = v.class_terms(sb, core_terms);
                    if (sa != run_sa) {
                        end_run(npoints);
                        run_sa = sa;
                    }
                    // Both spin parts of one family: alpha into the run buffer, beta into it as
                    // well when the strings coincide, else into the classes of the beta string.
                    const bool same = (sa == sb);
                    auto fold_spins = [&](int ng, double weight, const double* const* src_a, const double* const* src_b,
                                          const double* const* add_a, const double* const* add_b, double* run,
                                          double* acc_t, size_t cls) {
                        class_fold(npoints, ng, max_points, weight, kSelf, src_a, run, 0, add_a);
                        if (same)
                            class_fold(npoints, ng, max_points, weight, kSelf, src_b, run, 0, add_b);
                        else
                            class_fold(npoints, ng, max_points, weight, terms_b, src_b, acc_t, cls, add_b);
                    };

                    // Potential coefficients per spin in ngD slices: v_rho, for GGA the vectors
                    // vec1^a = 2 v_gaa grad rho_a + v_gab grad rho_b (beta mirrored), for MGGA v_tau.
                    mark = std::chrono::steady_clock::now();
                    const double* vec1_s[2][3] = {{nullptr, nullptr, nullptr}, {nullptr, nullptr, nullptr}};
                    const double* eterm[2][5] = {{v_rho[0], nullptr, nullptr, nullptr, v_tau[0]},
                                                 {v_rho[1], nullptr, nullptr, nullptr, v_tau[1]}};
                    if (ansatz >= 1) {
                        double* va[3];
                        double* vb[3];
                        for (int d = 0; d < 3; ++d) {
                            va[d] = vec1 + (size_t)d * max_points;
                            vb[d] = vec1 + (size_t)(3 + d) * max_points;
                            vec1_s[0][d] = eterm[0][1 + d] = va[d];
                            vec1_s[1][d] = eterm[1][1 + d] = vb[d];
                        }
                        potential_gradient_vectors(npoints, v_gam[0], v_gam[1], v_gam[2], rho_s[0], rho_s[1], va, vb);
                    }
                    // Carrier coefficient rows of L per carrier spin, shared by the targets:
                    //   F^s = -2 w (v_rho^s[, vec1^s_x, vec1^s_y, vec1^s_z][, v_tau^s]).
                    for (int s = 0; s < 2; ++s) {
                        if (!car_on[2 * (size_t)L + s]) continue;
                        double* f = fcar + (size_t)s * ldt;
                        for (int P = 0; P < npoints; ++P) f[P] = -2.0 * w[P] * v_rho[s][P];
                        if (ansatz >= 1)
                            for (int d = 0; d < 3; ++d)
                                for (int P = 0; P < npoints; ++P)
                                    f[(size_t)(1 + d) * npoints + P] = -2.0 * w[P] * vec1_s[s][d][P];
                        if (ansatz >= 2)
                            for (int P = 0; P < npoints; ++P) f[4 * (size_t)npoints + P] = -2.0 * w[P] * v_tau[s][P];
                    }
                    for (int t = 0; t < ntargets; ++t) {
                        if (!pair_on[t][L]) continue;
                        double* I_t = I + (size_t)t * max_points;
                        const int r = resp_index[t];
                        const double wl = has_Z[t] ? targets[t].resp->w[L] : 0.0;
                        const double* pc = pieces + (size_t)r * tgtR;
                        double* S = srun + (size_t)r * clsR;
                        if (wl != 0.0 && !s_on[r]) {
                            class_trial_density(npoints, ngR, max_points, 1.0, terms_a, pc, clsR, nullptr, S);
                            s_on[r] = 1;
                        }
                        double* tc[2] = {cur.slot(t, L, 0), cur.slot(t, L, 1)};
                        class_trial_density(npoints, ngR, max_points, wl, kSelf, S, 0, tc[0], trial);
                        // Coinciding strings without carriers: the beta trial is the alpha one.
                        const bool one_trial = same && !tc[0] && !tc[1];
                        if (!one_trial)
                            class_trial_density(npoints, ngR, max_points, wl, same ? kSelf : terms_b, same ? S : pc,
                                                same ? 0 : clsR, tc[1], trial + clsR);
                        response_gradient_coefficients(npoints, ansatz, cutoff, rho_s[0], rho_s[1], v_rho[0], v_rho[1],
                                                       v_tau[0], v_tau[1], kslice, p_s[0], p_s[one_trial ? 0 : 1], sDa,
                                                       sDb, vDa[0], vDa[1], vDa[2], vDb[0], vDb[1], vDb[2], tDa, tDb,
                                                       zkI);
                        // f''-chain on the base-density family, ngD slices (sD, vD[, tD]); weight 0
                        // leaves the potential coefficients out of the fold.
                        for (int P = 0; P < npoints; ++P) I_t[P] += zkI[P];
                        const double* fpp[2][5] = {{sDa, vDa[0], vDa[1], vDa[2], tDa}, {sDb, vDb[0], vDb[1], vDb[2], tDb}};
                        fold_spins(ngD, 0.0, eterm[0], eterm[1], fpp[0], fpp[1], drun.get(r, npoints),
                                   accD + (size_t)r * tgtD, clsD);
                        // f'-chain on the response-density family, the target's response weight w[L].
                        if (wl != 0.0)
                            fold_spins(ngP, wl, eterm[0], eterm[1], nullptr, nullptr, prun.get(r, npoints),
                                       accP + (size_t)r * tgtP, clsP);
                        // The carrier slots of (t, L) have been read into trial; they take F^s.
                        for (int s = 0; s < 2; ++s)
                            if (tc[s]) std::copy(fcar + (size_t)s * ldt, fcar + (size_t)(s + 1) * ldt, tc[s]);
                    }
                    split.response += seconds_since(mark);
                }

                // Carrier rows of every target with carriers in the range, from its slots
                // (every one holds F, each carrier's (t, L) pair responds):
                //   M_c = sum_k f_c^k A^k,  R_q += sum_p M_0,qp chi_p + sum_d M_d,qp d_d chi_p,
                //   R2_d,q += sum_p M_d,qp chi_p (+ M_t,qp d_d chi_p).
                mark = std::chrono::steady_clock::now();
                for (int t = 0; t < ntargets; ++t) {
                    const int n_t = carriers.count(ri, t);
                    if (n_t == 0) continue;
                    const int r = resp_index[t];
                    const int o = carriers.offset(ri, t);
                    carrier_matrices(n_t, npk, ngR, npoints, cur.row(o), carriers.range(ri) + (size_t)o * npk, mcar);
                    carrier_unpack(npoints, Ncore, nact, ansatz, npk, mcar, chi, chix, chiy, chiz,
                                   R + (size_t)r * stride_R, R2 + (size_t)r * 3 * stride_R, stride_R);
                }
                split.carriers += seconds_since(mark);
            }
            mark = std::chrono::steady_clock::now();
            end_run(npoints);
            split.response += seconds_since(mark);

            // Per responding target the class sets in the pattern convention (rho channel x
            // 0.5 w, vec and tau channels x w), their orbital rows and AO rows (gradient_ao_rows,
            // the core class from the block's K tables), the response-density family's (lam, chi)
            // rows and the carrier rows added, binned to the function centers and, with the
            // opposite sign, to the parent atoms of the points.
            mark = std::chrono::steady_clock::now();
            auto to_pattern_convention = [&](double* acc_t, size_t cls) {
                for (int c = 0; c <= nact; ++c) {
                    double* a = acc_t + (size_t)c * cls;
                    for (int P = 0; P < npoints; ++P) a[P] *= 0.5 * w[P];
                    for (int g = 1; g < ngD; ++g)
                        for (int P = 0; P < npoints; ++P) a[(size_t)g * max_points + P] *= w[P];
                }
            };
            if (core_terms) gradient_core_tables(npoints, nlocal, Ncore, n_p, ansatz, chi, Cloc, max_functions, K);
            for (int t = 0; t < ntargets; ++t) {
                const int r = resp_index[t];
                if (r < 0) continue;
                double* aD = accD + (size_t)r * tgtD;
                to_pattern_convention(aD, clsD);
                const bool zpart = has_Z[t];
                // The target's lam and ClocY columns sit at [l0, l0 + n_p) of the joint tables.
                const int l0 = zpart ? r * n_p : 0;
                const int ldy = n_resp * n_p;
                if (zpart) {
                    double* aP = accP + (size_t)r * tgtP;
                    to_pattern_convention(aP, clsP);
                    gradient_orbital_rows(npoints, 0, Ncore, n_p, ansatz, max_points, aP, aP + clsP, clsP,
                                          lam_view[0], lam_view + 1, l0, false, TA, Q);
                    gradient_orbital_rows(npoints, Ncore, Ncore, n_p, ansatz, max_points, nullptr, aD + clsD, clsD,
                                          chi, chi_d, 0, true, TA, Q);
                    gradient_orbital_rows(npoints, 0, Ncore, n_p, ansatz, max_points, aP, aP + clsP, clsP, chi,
                                          chi_d, 0, false, tC, Q2);
                } else {
                    gradient_orbital_rows(npoints, Ncore, Ncore, n_p, ansatz, max_points, nullptr, aD + clsD, clsD,
                                          chi, chi_d, 0, false, TA, Q);
                }
                gradient_ao_rows(npoints, nlocal, Ncore, n_p, zpart ? 0 : Ncore, ansatz, max_points, max_functions, aD,
                                 K, TA, Q, Cloc, U1, T2);
                if (zpart) {
                    C_DGEMM('N', 'T', npoints, nlocal, n_p, 1.0, tC[0], n_p, ClocY[0] + l0, ldy, 1.0, U1[0],
                            max_functions);
                    if (ansatz >= 1)
                        C_DGEMM('N', 'T', 3 * npoints, nlocal, n_p, 1.0, Q2[0], n_p, ClocY[0] + l0, ldy, 1.0, T2[0],
                                max_functions);
                }
                C_DGEMM('N', 'T', npoints, nlocal, nact, 1.0, R + (size_t)r * stride_R, nact, &Cloc[0][Ncore], n_p,
                        1.0, U1[0], max_functions);
                if (ansatz >= 1)
                    for (int d1 = 0; d1 < 3; ++d1)
                        C_DGEMM('N', 'T', npoints, nlocal, nact, 1.0, R2 + ((size_t)r * 3 + d1) * stride_R, nact,
                                &Cloc[0][Ncore], n_p, 1.0, T2[(size_t)d1 * npoints], max_functions);
                gradient_bin(npoints, nlocal, ansatz, max_functions, U1, T2, phi_d, phi_dd, coll_funcs, function_map,
                             center_of, parent, colsum, ts.G[t]->pointer());
            }
            split.contract += seconds_since(mark);

            mark = std::chrono::steady_clock::now();
            weight_gradient_block(npoints, x, y, z, w, parent, natom, ntargets, I, max_points, wengine, dw, bscratch,
                                  G_t.data());
            split.weights += seconds_since(mark);
        }
        split.xc_d1 = kw_d1.t_functional + kw_d1.t_copy;
        split.xc_d2 = kw_d2.t_functional + kw_d2.t_copy;
        split.xc_x = kw_x.t_functional + kw_x.t_copy;
        pworker->set_deriv(old_deriv);
    }
    if (chi_cache) chi_cache->filled = true;

    gx_split_ = GradientSplit();
    for (const GradientSplit& s : split_t) {
        gx_split_.prologue += s.prologue;
        gx_split_.strings += s.strings;
        gx_split_.xc_d1 += s.xc_d1;
        gx_split_.xc_d2 += s.xc_d2;
        gx_split_.xc_x += s.xc_x;
        gx_split_.response += s.response;
        gx_split_.carriers += s.carriers;
        gx_split_.contract += s.contract;
        gx_split_.weights += s.weights;
    }
    for (int t = 0; t < ntargets; ++t)
        for (int th = 0; th < num_threads_; ++th) G[t]->add(sc.threads[th].G[t]);
    timer_off("REKS: xc gradient sweep");
    return G;
}

std::vector<SharedMatrix> MicrostateXC::weight_gradient(const std::vector<const double*>& integrands) {
    const int n = static_cast<int>(integrands.size());
    auto mol = primary_->molecule();
    const int natom = mol->natom();
    const size_t nblocks = grid_->blocks().size();
    std::vector<SharedMatrix> G(n);
    for (int t = 0; t < n; ++t) G[t] = std::make_shared<Matrix>("XC Gradient", natom, 3);
    if (std::none_of(integrands.begin(), integrands.end(), [](const double* I) { return I != nullptr; })) return G;
    std::vector<size_t> point_off(nblocks);
    size_t total = 0;
    for (size_t Q = 0; Q < nblocks; ++Q) {
        if (!grid_->blocks()[Q]->parent())
            throw PSIEXCEPTION("MicrostateXC::weight_gradient: the grid blocks carry no per-point parent atom.");
        point_off[Q] = total;
        total += static_cast<size_t>(grid_->blocks()[Q]->npoints());
    }
    const int max_points = grid_->max_points();
    BeckeWeightDerivatives wengine(mol, grid_->grid_options().nucscheme);
    std::vector<std::vector<SharedMatrix>> G_th(num_threads_);
#pragma omp parallel num_threads(num_threads_)
    {
        int rank = 0;
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif
        BeckeWeightScratch bscratch(natom);
        std::vector<double> dw((size_t)3 * natom);
        std::vector<double> I((size_t)n * max_points);
        auto& Gt = G_th[rank];
        Gt.resize(n);
        std::vector<double**> Gp(n);
        for (int t = 0; t < n; ++t) {
            Gt[t] = std::make_shared<Matrix>("G Temp", natom, 3);
            Gp[t] = Gt[t]->pointer();
        }
#pragma omp for schedule(guided)
        for (size_t Q = 0; Q < nblocks; ++Q) {
            auto block = grid_->blocks()[Q];
            const int npoints = block->npoints();
            for (int t = 0; t < n; ++t) {
                double* I_t = I.data() + (size_t)t * max_points;
                if (integrands[t])
                    std::copy(integrands[t] + point_off[Q], integrands[t] + point_off[Q] + npoints, I_t);
                else
                    std::fill(I_t, I_t + npoints, 0.0);
            }
            weight_gradient_block(npoints, block->x(), block->y(), block->z(), block->w(), block->parent(), natom, n,
                                  I.data(), max_points, wengine, dw.data(), bscratch, Gp.data());
        }
    }
    for (int t = 0; t < n; ++t)
        for (const auto& Gt : G_th) G[t]->add(Gt[t]);
    return G;
}

}  // namespace xc
}  // namespace reks
}  // namespace psi
