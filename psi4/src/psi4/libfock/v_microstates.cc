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

/// Grid-direct f_xc response and XC nuclear gradient of microstate ensembles
/// (UV::build_kernel_memo, UV::compute_Vx_microstates_mo,
/// UV::compute_gradient_microstates_mo). Every density is rank-structured over the
/// occupied MO window, so a block costs O(npoints x nlocal x n_p) in DGEMMs plus
/// pointwise work per microstate; no AO-dense density or potential is ever formed.

#include "v.h"
#include "v_microstates.h"
#include "cubature.h"
#include "points.h"

#include "psi4/libfunctional/superfunctional.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/vector.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libqt/qt.h"
#include "psi4/psi4-dec.h"

#include <algorithm>
#include <string>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace psi {

using namespace vmicro;

namespace {

/// A microstate set resolved for one sweep: the microstates in use (L_use, set order),
/// their full-length occupation strings (core ones, then the active occupations)
/// interned per spin, and the distinct (str_a, str_b) keys in first-seen order.
/// str_a / str_b / key_of are -1 for microstates not in use.
struct SetView {
    int n_micro = 0;
    int Ncore = 0;
    int nact = 0;
    int n_p = 0;
    std::vector<int> L_use;
    std::vector<std::vector<double>> string_occ;
    std::vector<int> str_a, str_b;
    int n_strings = 0;
    std::vector<std::pair<int, int>> keys;
    std::vector<int> key_of;
    /// Canonical orientation of key k: the lexicographically smaller string first.
    std::pair<int, int> canonical(int k, bool& swapped) const {
        const auto& key = keys[k];
        swapped = !(string_occ[key.first] <= string_occ[key.second]);
        return swapped ? std::make_pair(key.second, key.first) : key;
    }
};

/// Resolves the set for the microstates flagged in use (every one when use is null).
SetView view_set(const UV::MicrostateSet& set, int nbf, const std::vector<char>* use, const char* who) {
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
    v.key_of.assign(v.n_micro, -1);
    for (int j = 0; j < n_use; ++j) {
        const int L = v.L_use[j];
        v.str_a[L] = sa[j];
        v.str_b[L] = sb[j];
        const std::pair<int, int> key{sa[j], sb[j]};
        auto it = std::find(v.keys.begin(), v.keys.end(), key);
        if (it == v.keys.end()) {
            v.keys.push_back(key);
            it = v.keys.end() - 1;
        }
        v.key_of[L] = static_cast<int>(it - v.keys.begin());
    }
    return v;
}

/// Preconditions of every microstate sweep: C1 symmetry (no AO2USO), no VV10, no MGGA.
void check_functional(const SuperFunctional& functional, const SharedMatrix& AO2USO, const char* who) {
    if (AO2USO) throw PSIEXCEPTION(std::string(who) + ": symmetry (AO2USO_) not supported; REKS runs C1.");
    if (functional.needs_vv10()) throw PSIEXCEPTION(std::string(who) + ": VV10 not supported.");
    if (functional.ansatz() >= 2) throw PSIEXCEPTION(std::string(who) + ": MGGA not supported.");
}

/// Keys per batched functional call: the worker's output vectors scale with
/// chunk x max_points, held to a few MiB per thread.
int kernel_chunk(int max_points) {
    const int c = static_cast<int>((2ull << 20) / ((size_t)max_points * 8 * 32));
    return std::max(1, std::min(32, c));
}

/// Batched functional inputs and the worker of one thread at derivative level deriv.
struct KernelWorker {
    std::map<std::string, SharedVector> bin;
    std::shared_ptr<SuperFunctional> worker;
    void build(SuperFunctional& functional, int ansatz, int deriv, int bpts) {
        bin["RHO_A"] = std::make_shared<Vector>("RHO_A", bpts);
        bin["RHO_B"] = std::make_shared<Vector>("RHO_B", bpts);
        if (ansatz >= 1) {
            bin["GAMMA_AA"] = std::make_shared<Vector>("GAMMA_AA", bpts);
            bin["GAMMA_AB"] = std::make_shared<Vector>("GAMMA_AB", bpts);
            bin["GAMMA_BB"] = std::make_shared<Vector>("GAMMA_BB", bpts);
        }
        if (ansatz >= 2) {
            bin["TAU_A"] = std::make_shared<Vector>("TAU_A", bpts);
            bin["TAU_B"] = std::make_shared<Vector>("TAU_B", bpts);
        }
        worker = functional.build_worker();
        worker->set_deriv(deriv);
        worker->set_max_points(bpts);
        worker->allocate();
    }
};

/// Per-string channel density tables of one thread: row s = string s, row n_strings =
/// the core partial sums every string opens on.
struct StringDensities {
    double** rho = nullptr;
    double** gx = nullptr;
    double** gy = nullptr;
    double** gz = nullptr;
    double** gam = nullptr;
    double** tau = nullptr;
    MicrostateChannelSums row(int s, int ansatz) const {
        MicrostateChannelSums c;
        c.rho = rho[s];
        if (ansatz >= 1) { c.gx = gx[s]; c.gy = gy[s]; c.gz = gz[s]; c.gamma = gam[s]; }
        if (ansatz >= 2) c.tau = tau[s];
        return c;
    }
    SpinPointValues spin(int s, int ansatz) const {
        SpinPointValues v;
        v.rho = rho[s];
        if (ansatz >= 1) { v.gx = gx[s]; v.gy = gy[s]; v.gz = gz[s]; }
        return v;
    }
};

/// The block's string densities: core partial sums once (the square-gradient sum
/// raw), then every distinct string (tau = 0.5 x the sum).
void block_string_densities(int npoints, int ansatz, const SetView& v, const std::vector<double>& core_occ,
                            double** chi, double** chix, double** chiy, double** chiz,
                            const StringDensities& sd) {
    const MicrostateChannelSums core = sd.row(v.n_strings, ansatz);
    accumulate_microstate_rho_channel(npoints, 0, v.Ncore, ansatz, 1.0, 1.0, core_occ.data(),
                                      chi, chix, chiy, chiz, MicrostateChannelSums(), core);
    for (int s = 0; s < v.n_strings; ++s)
        accumulate_microstate_rho_channel(npoints, v.Ncore, v.n_p, ansatz, 1.0, 0.5,
                                          v.string_occ[s].data(), chi, chix, chiy, chiz, core,
                                          sd.row(s, ansatz));
}

/// Functional outputs `names` of the string pairs `pairs` on one block, chunked through
/// the batched worker; output r of pair j lands at dst[j] + r*npoints.
void evaluate_string_pairs(KernelWorker& kw, int chunk, int npoints, int ansatz,
                           const std::vector<std::pair<int, int>>& pairs, const StringDensities& sd,
                           const std::vector<const char*>& names, const std::vector<double*>& dst) {
    auto& bin = kw.bin;
    double* brho_a = bin.at("RHO_A")->pointer();
    double* brho_b = bin.at("RHO_B")->pointer();
    double* bgaa = (ansatz >= 1) ? bin.at("GAMMA_AA")->pointer() : nullptr;
    double* bgab = (ansatz >= 1) ? bin.at("GAMMA_AB")->pointer() : nullptr;
    double* bgbb = (ansatz >= 1) ? bin.at("GAMMA_BB")->pointer() : nullptr;
    double* btau_a = (ansatz >= 2) ? bin.at("TAU_A")->pointer() : nullptr;
    double* btau_b = (ansatz >= 2) ? bin.at("TAU_B")->pointer() : nullptr;
    const int n = static_cast<int>(pairs.size());
    const int nr = static_cast<int>(names.size());
    for (int c0 = 0; c0 < n; c0 += chunk) {
        const int nc = std::min(chunk, n - c0);
        for (int j = 0; j < nc; ++j)
            pack_string_point_values(npoints, ansatz, (size_t)j * npoints, pairs[c0 + j].first,
                                     pairs[c0 + j].second, sd.rho, sd.gx, sd.gy, sd.gz, sd.gam, sd.tau,
                                     brho_a, brho_b, bgaa, bgab, bgbb, btau_a, btau_b);
        auto& vals = kw.worker->compute_functional(bin, nc * npoints);
        for (int r = 0; r < nr; ++r) {
            double* src = vals.at(names[r])->pointer();
            for (int j = 0; j < nc; ++j)
                C_DCOPY(npoints, src + (size_t)j * npoints, 1, dst[c0 + j] + (size_t)r * npoints, 1);
        }
    }
}

/// The kernel slices (KernelSlice order) as functional output names.
std::vector<const char*> kernel_slice_names(int nslices) {
    std::vector<const char*> names(nslices);
    for (int s = 0; s < nslices; ++s) names[s] = kernel_slice_name(s);
    return names;
}

/// Adds w[P] x src(P) to the class rows of a per-orbital accumulator: the core class
/// (weight 1 in both spins) and every active orbital with its spin occupations.
/// acc holds [1+nact][ng][max_points]; src_a / src_b are the spin values of slice g.
inline void accumulate_class(int npoints, int nact, int max_points, int ng, int g, double weight,
                             const double* occ_a, const double* occ_b, const double* src_a,
                             const double* src_b, double* acc) {
    const size_t cls_stride = (size_t)ng * max_points;
    double* core = acc + (size_t)g * max_points;
    for (int P = 0; P < npoints; ++P) core[P] += weight * (src_a[P] + src_b[P]);
    for (int i = 0; i < nact; ++i) {
        double* ai = acc + (size_t)(1 + i) * cls_stride + (size_t)g * max_points;
        const double wa = weight * occ_a[i];
        const double wb = weight * occ_b[i];
        if (wa != 0.0) for (int P = 0; P < npoints; ++P) ai[P] += wa * src_a[P];
        if (wb != 0.0) for (int P = 0; P < npoints; ++P) ai[P] += wb * src_b[P];
    }
}

/// Bins the elementwise contraction of M (npoints x nlocal, row stride ldm) with the basis
/// derivative B (row stride ldb) into component d of G: column sums to the function
/// centers (basis-derivative part) and minus the row sums to every point's parent atom
/// (rigid translation of the point with its atom).
inline void bin_contraction(int npoints, int nlocal, const double* M, int ldm, const double* B, int ldb,
                            const std::vector<int>& function_map, const std::vector<int>& center_of,
                            const int* parent, int d, double* colsum, double** G) {
    std::fill(colsum, colsum + nlocal, 0.0);
    for (int P = 0; P < npoints; ++P) {
        const double* m = M + (size_t)P * ldm;
        const double* b = B + (size_t)P * ldb;
        double rs = 0.0;
        for (int k = 0; k < nlocal; ++k) {
            const double v = m[k] * b[k];
            colsum[k] += v;
            rs += v;
        }
        G[parent[P]][d] -= rs;
    }
    for (int k = 0; k < nlocal; ++k) G[center_of[function_map[k]]][d] += colsum[k];
}

}  // namespace

int UV::MicrostateKernelMemo::find(const std::vector<double>& occ_a, const std::vector<double>& occ_b,
                                   bool& swapped) const {
    swapped = !(occ_a <= occ_b);
    const auto it = swapped ? key_slab.find({occ_b, occ_a}) : key_slab.find({occ_a, occ_b});
    return it == key_slab.end() ? -1 : it->second;
}

std::shared_ptr<UV::MicrostateKernelMemo> UV::build_kernel_memo(const MicrostateSet& set, size_t budget_doubles) {
    const char* who = "UV::build_kernel_memo";
    check_functional(*functional_, AO2USO_, who);
    const SetView v = view_set(set, nbf_, nullptr, who);
    const int ansatz = functional_->ansatz();
    const int nslices = (ansatz >= 1) ? kNumKernelSlices : kNumLdaKernelSlices;
    const int max_functions = grid_->max_functions();
    const int max_points = grid_->max_points();
    const size_t nblocks = grid_->blocks().size();

    auto memo = std::make_shared<MicrostateKernelMemo>();
    memo->nslices = nslices;
    memo->block_offset.resize(nblocks);
    for (size_t Q = 0; Q < nblocks; ++Q) {
        memo->block_offset[Q] = nslices * memo->total_points;
        memo->total_points += static_cast<size_t>(grid_->blocks()[Q]->npoints());
    }
    const size_t slab_doubles = nslices * memo->total_points;

    // Canonical keys in set order; the mirror of a stored key reads the same slab.
    std::vector<std::pair<int, int>> canon;
    for (int k = 0; k < (int)v.keys.size(); ++k) {
        bool swapped = false;
        const auto c = v.canonical(k, swapped);
        if (std::find(canon.begin(), canon.end(), c) == canon.end()) canon.push_back(c);
    }
    const size_t n_canon = canon.size();
    const size_t n_fit = slab_doubles ? budget_doubles / slab_doubles : n_canon;
    const size_t n_memo = std::min(n_canon, n_fit);
    outfile->Printf("       CP-REKS f_xc memo: %zu of %zu keys, %.2f GiB\n", n_memo, n_canon,
                    8.0 * n_memo * slab_doubles / 1073741824.0);
    if (n_memo == 0) return nullptr;
    canon.resize(n_memo);
    memo->slabs.resize(n_memo);
    for (size_t m = 0; m < n_memo; ++m) {
        memo->slabs[m].resize(slab_doubles);
        memo->key_slab[{v.string_occ[canon[m].first], v.string_occ[canon[m].second]}] = static_cast<int>(m);
    }
    memo->doubles = n_memo * slab_doubles;

    const int chunk = std::min(static_cast<int>(n_memo), kernel_chunk(max_points));
    const std::vector<double> core_occ(v.Ncore, 1.0);
    double** Ca_p = set.Ca->pointer();

    timer_on("UV: fxc memo");
#pragma omp parallel num_threads(num_threads_)
    {
        int rank = 0;
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif
        auto pworker = point_workers_[rank];
        Matrix Cloc("Cloc", max_functions, v.n_p);
        Matrix chi("chi", max_points, v.n_p);
        Matrix chix("chix", ansatz >= 1 ? max_points : 1, v.n_p);
        Matrix chiy("chiy", ansatz >= 1 ? max_points : 1, v.n_p);
        Matrix chiz("chiz", ansatz >= 1 ? max_points : 1, v.n_p);
        const int nsd = v.n_strings + 1;
        Matrix SDrho("SDrho", nsd, max_points);
        Matrix SDgx("SDgx", ansatz >= 1 ? nsd : 1, max_points);
        Matrix SDgy("SDgy", ansatz >= 1 ? nsd : 1, max_points);
        Matrix SDgz("SDgz", ansatz >= 1 ? nsd : 1, max_points);
        Matrix SDgam("SDgam", ansatz >= 1 ? nsd : 1, max_points);
        StringDensities sd;
        sd.rho = SDrho.pointer();
        if (ansatz >= 1) { sd.gx = SDgx.pointer(); sd.gy = SDgy.pointer(); sd.gz = SDgz.pointer(); sd.gam = SDgam.pointer(); }
        KernelWorker kw;
        kw.build(*functional_, ansatz, 2, chunk * max_points);
        std::vector<double*> dst(n_memo);
        const std::vector<const char*> names = kernel_slice_names(nslices);

#pragma omp for schedule(guided)
        for (size_t Q = 0; Q < nblocks; ++Q) {
            auto block = grid_->blocks()[Q];
            const int npoints = block->npoints();
            const auto& function_map = block->functions_local_to_global();
            const int nlocal = static_cast<int>(function_map.size());
            // A block without basis functions carries no density; the response sweep
            // skips it too, so its slab region is never read.
            if (nlocal == 0) continue;

            pworker->prepare_basis_only(block, false);
            auto phi_mat = pworker->basis_value("PHI");
            const int coll_funcs = phi_mat->ncol();
            double** phi = phi_mat->pointer();
            double** phix = nullptr; double** phiy = nullptr; double** phiz = nullptr;
            if (ansatz >= 1) {
                phix = pworker->basis_value("PHI_X")->pointer();
                phiy = pworker->basis_value("PHI_Y")->pointer();
                phiz = pworker->basis_value("PHI_Z")->pointer();
            }
            build_microstate_chi(npoints, nlocal, v.n_p, ansatz, coll_funcs, Ca_p, function_map,
                                 phi, phix, phiy, phiz, Cloc.pointer(), chi.pointer(),
                                 chix.pointer(), chiy.pointer(), chiz.pointer());
            block_string_densities(npoints, ansatz, v, core_occ, chi.pointer(), chix.pointer(),
                                   chiy.pointer(), chiz.pointer(), sd);
            for (size_t m = 0; m < n_memo; ++m) dst[m] = memo->slabs[m].data() + memo->block_offset[Q];
            evaluate_string_pairs(kw, chunk, npoints, ansatz, canon, sd, names, dst);
        }
    }
    timer_off("UV: fxc memo");
    return memo;
}

void UV::compute_Vx_microstates_mo(const MicrostateSet& set, const std::vector<ResponseColumn>& cols,
                                   const MicrostateKernelMemo* memo, std::vector<SharedMatrix>& rows) {
    const char* who = "UV::compute_Vx_microstates_mo";
    check_functional(*functional_, AO2USO_, who);
    const int ncols = static_cast<int>(cols.size());
    if (!set.Ca) throw PSIEXCEPTION(std::string(who) + ": the set carries no MO basis.");
    const int nmo = set.Ca->colspi()[0];
    const int n_p = set.Ncore + set.nact;
    const int nact = set.nact;
    const int Ncore = set.Ncore;
    const int n_micro = static_cast<int>(set.occ_a.size());
    const int ansatz = functional_->ansatz();
    const int nslices = (ansatz >= 1) ? kNumKernelSlices : kNumLdaKernelSlices;
    const int max_functions = grid_->max_functions();
    const int max_points = grid_->max_points();
    const size_t nblocks = grid_->blocks().size();
    const int ng = (ansatz >= 1) ? 4 : 1;  // point coefficients per class: a0 (+ ax, ay, az)

    rows.assign(ncols, nullptr);
    for (int c = 0; c < ncols; ++c) rows[c] = std::make_shared<Matrix>("Vx rows", n_p, nmo);
    if (ncols == 0 || n_micro == 0) return;
    if (memo && memo->block_offset.size() != nblocks)
        throw PSIEXCEPTION(std::string(who) + ": the memo does not match this grid.");
    if (memo && memo->nslices != nslices)
        throw PSIEXCEPTION(std::string(who) + ": the memo does not match this functional.");

    // Column payloads: the rank-structured part (w, CY_occ) and the carrier aggregates
    // A^{c,L,s}; a (column, L) pair with neither contributes nothing and is skipped, and
    // only the microstates some column uses are resolved and visited.
    std::vector<char> has_Z(ncols, 0);
    std::vector<std::vector<const double*>> A_of(ncols, std::vector<const double*>(2 * n_micro, nullptr));
    std::vector<std::vector<char>> pair_on(ncols, std::vector<char>(n_micro, 0));
    std::vector<char> L_on(n_micro, 0);
    for (int c = 0; c < ncols; ++c) {
        const ResponseColumn& col = cols[c];
        if (!col.w.empty() && (int)col.w.size() != n_micro)
            throw PSIEXCEPTION(std::string(who) + ": column weights must be empty or one per set microstate.");
        if (col.CY_occ && (col.CY_occ->rowspi()[0] != nbf_ || col.CY_occ->colspi()[0] < n_p))
            throw PSIEXCEPTION(std::string(who) + ": CY_occ must be nbf x (>= Ncore+nact).");
        has_Z[c] = (!col.w.empty() && col.CY_occ) ? 1 : 0;
        for (const auto& car : col.carriers) {
            if (car.L < 0 || car.L >= n_micro || car.spin < 0 || car.spin > 1 ||
                (int)car.A.size() != nact * nact)
                throw PSIEXCEPTION(std::string(who) + ": carrier must name a set microstate, a spin, "
                                   "and a nact x nact block.");
            const size_t slot = 2 * (size_t)car.L + car.spin;
            if (A_of[c][slot])
                throw PSIEXCEPTION(std::string(who) + ": one carrier aggregate per (column, L, spin).");
            A_of[c][slot] = car.A.data();
        }
        for (int L = 0; L < n_micro; ++L) {
            const bool z = has_Z[c] && col.w[L] != 0.0;
            pair_on[c][L] = (z || A_of[c][2 * L] || A_of[c][2 * L + 1]) ? 1 : 0;
            if (pair_on[c][L]) L_on[L] = 1;
        }
    }
    const SetView v = view_set(set, nbf_, &L_on, who);
    if (v.L_use.empty()) return;

    // Kernel source of every key in use: a memo slab (possibly through the mirror) or an
    // on-the-fly slot, evaluated per block; mirrored misses share one slot.
    struct KeyRef { int slab = -1; int eval = -1; bool swapped = false; };
    std::vector<KeyRef> key_ref(v.keys.size());
    std::vector<std::pair<int, int>> eval_pairs;
    for (int k = 0; k < (int)v.keys.size(); ++k) {
        bool swapped = false;
        const auto c = v.canonical(k, swapped);
        key_ref[k].swapped = swapped;
        if (memo) {
            bool mirror = false;
            key_ref[k].slab = memo->find(v.string_occ[c.first], v.string_occ[c.second], mirror);
            if (key_ref[k].slab >= 0 && mirror)
                throw PSIEXCEPTION(std::string(who) + ": memo key orientation is not canonical.");
        }
        if (key_ref[k].slab < 0) {
            auto it = std::find(eval_pairs.begin(), eval_pairs.end(), c);
            if (it == eval_pairs.end()) {
                eval_pairs.push_back(c);
                it = eval_pairs.end() - 1;
            }
            key_ref[k].eval = static_cast<int>(it - eval_pairs.begin());
        }
    }
    const int n_eval = static_cast<int>(eval_pairs.size());
    const int chunk = n_eval ? std::min(n_eval, kernel_chunk(max_points)) : 0;

    ResponseScratch::Shape shape;
    shape.nbf = nbf_;
    shape.nmo = nmo;
    shape.n_p = n_p;
    shape.nact = nact;
    shape.n_micro = n_micro;
    shape.n_strings = v.n_strings;
    shape.ncols = ncols;
    shape.n_eval = n_eval;
    shape.chunk = chunk;
    shape.max_points = max_points;
    shape.max_functions = max_functions;
    shape.ansatz = ansatz;
    shape.num_threads = num_threads_;
    ResponseScratch& sc = rx_scratch_;
    if (!(sc.shape == shape)) {
        sc.threads.clear();
        sc.threads.resize(num_threads_);
        sc.shape = shape;
        const int nsd = v.n_strings + 1;
        const int gpts = (ansatz >= 1) ? max_points : 1;
        const int gsd = (ansatz >= 1) ? nsd : 1;
        for (int t = 0; t < num_threads_; ++t) {
            auto& ts = sc.threads[t];
            ts.Cloc = std::make_shared<Matrix>("Cloc", max_functions, n_p);
            ts.chi = std::make_shared<Matrix>("chi", max_points, n_p);
            ts.chix = std::make_shared<Matrix>("chix", gpts, n_p);
            ts.chiy = std::make_shared<Matrix>("chiy", gpts, n_p);
            ts.chiz = std::make_shared<Matrix>("chiz", gpts, n_p);
            ts.ClocY = std::make_shared<Matrix>("ClocY", max_functions, n_p);
            ts.lam = std::make_shared<Matrix>("lam", max_points, n_p);
            ts.lamx = std::make_shared<Matrix>("lamx", gpts, n_p);
            ts.lamy = std::make_shared<Matrix>("lamy", gpts, n_p);
            ts.lamz = std::make_shared<Matrix>("lamz", gpts, n_p);
            ts.SDrho = std::make_shared<Matrix>("SDrho", nsd, max_points);
            ts.SDgx = std::make_shared<Matrix>("SDgx", gsd, max_points);
            ts.SDgy = std::make_shared<Matrix>("SDgy", gsd, max_points);
            ts.SDgz = std::make_shared<Matrix>("SDgz", gsd, max_points);
            ts.SDgam = std::make_shared<Matrix>("SDgam", gsd, max_points);
            ts.Q0 = std::make_shared<Matrix>("Q0", max_points, n_p);
            ts.Qx = std::make_shared<Matrix>("Qx", gpts, n_p);
            ts.Qy = std::make_shared<Matrix>("Qy", gpts, n_p);
            ts.Qz = std::make_shared<Matrix>("Qz", gpts, n_p);
            ts.wa = std::make_shared<Matrix>("wa", n_p, max_functions);
            ts.pieces.assign((size_t)ncols * (1 + nact) * ng * max_points, 0.0);
            ts.acc.assign((size_t)ncols * (1 + nact) * ng * max_points, 0.0);
            ts.trial.assign((size_t)8 * max_points, 0.0);
            ts.coef.assign((size_t)8 * max_points, 0.0);
            ts.eval_slab.assign((size_t)n_eval * nslices * max_points, 0.0);
            ts.bin.clear();
            ts.bworker.reset();
            if (n_eval) {
                KernelWorker kw;
                kw.build(*functional_, ansatz, 2, chunk * max_points);
                ts.bin = std::move(kw.bin);
                ts.bworker = std::move(kw.worker);
            }
            ts.wrows.assign((size_t)ncols * n_p * nbf_, 0.0);
        }
    }

    const std::vector<double> core_occ(Ncore, 1.0);
    double** Ca_p = set.Ca->pointer();
    const double cutoff = v2_rho_cutoff_;
    const size_t cls_stride = (size_t)ng * max_points;          // one class's coefficient rows
    const size_t col_stride = (size_t)(1 + nact) * cls_stride;   // one column's classes

    timer_on("UV: Form Vx mo");
#pragma omp parallel num_threads(num_threads_)
    {
        int rank = 0;
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif
        auto pworker = point_workers_[rank];
        auto& ts = sc.threads[rank];
        std::fill(ts.wrows.begin(), ts.wrows.end(), 0.0);

        double** Cloc = ts.Cloc->pointer();
        double** chi = ts.chi->pointer();
        double** chix = ts.chix->pointer();
        double** chiy = ts.chiy->pointer();
        double** chiz = ts.chiz->pointer();
        double** ClocY = ts.ClocY->pointer();
        double** lam = ts.lam->pointer();
        double** lamx = ts.lamx->pointer();
        double** lamy = ts.lamy->pointer();
        double** lamz = ts.lamz->pointer();
        StringDensities sd;
        sd.rho = ts.SDrho->pointer();
        if (ansatz >= 1) {
            sd.gx = ts.SDgx->pointer(); sd.gy = ts.SDgy->pointer(); sd.gz = ts.SDgz->pointer();
            sd.gam = ts.SDgam->pointer();
        }
        double** Q0 = ts.Q0->pointer();
        double** Qx = ts.Qx->pointer();
        double** Qy = ts.Qy->pointer();
        double** Qz = ts.Qz->pointer();
        double** wa = ts.wa->pointer();
        double* pieces = ts.pieces.data();
        double* acc = ts.acc.data();
        // Trial densities of one (L, column) pair: alpha (rho, gx, gy, gz), then beta.
        double* trial = ts.trial.data();
        SpinPointValues rho_ak, rho_bk;
        rho_ak.rho = trial; rho_ak.gx = trial + max_points; rho_ak.gy = trial + 2 * max_points; rho_ak.gz = trial + 3 * max_points;
        rho_bk.rho = trial + 4 * max_points; rho_bk.gx = trial + 5 * max_points; rho_bk.gy = trial + 6 * max_points; rho_bk.gz = trial + 7 * max_points;
        double* coef = ts.coef.data();
        PotentialCoefficients Ta, Tb;
        Ta.a0 = coef; Ta.ax = coef + max_points; Ta.ay = coef + 2 * max_points; Ta.az = coef + 3 * max_points;
        Tb.a0 = coef + 4 * max_points; Tb.ax = coef + 5 * max_points; Tb.ay = coef + 6 * max_points; Tb.az = coef + 7 * max_points;
        KernelWorker kw;
        kw.bin = ts.bin;
        kw.worker = ts.bworker;
        std::vector<double*> eval_dst(n_eval);
        const std::vector<const char*> eval_names = kernel_slice_names(nslices);
        const double* kslice[kNumKernelSlices] = {nullptr};
        std::vector<double> act_u(nact, 0.0);  // carrier contraction scratch of assemble_trial_density

#pragma omp for schedule(guided)
        for (size_t Q = 0; Q < nblocks; ++Q) {
            auto block = grid_->blocks()[Q];
            const int npoints = block->npoints();
            const double* w = block->w();
            const auto& function_map = block->functions_local_to_global();
            const int nlocal = static_cast<int>(function_map.size());
            if (nlocal == 0) continue;

            pworker->prepare_basis_only(block, false);
            auto phi_mat = pworker->basis_value("PHI");
            const int coll_funcs = phi_mat->ncol();
            double** phi = phi_mat->pointer();
            double** phix = nullptr; double** phiy = nullptr; double** phiz = nullptr;
            if (ansatz >= 1) {
                phix = pworker->basis_value("PHI_X")->pointer();
                phiy = pworker->basis_value("PHI_Y")->pointer();
                phiz = pworker->basis_value("PHI_Z")->pointer();
            }
            build_microstate_chi(npoints, nlocal, n_p, ansatz, coll_funcs, Ca_p, function_map,
                                 phi, phix, phiy, phiz, Cloc, chi, chix, chiy, chiz);
            block_string_densities(npoints, ansatz, v, core_occ, chi, chix, chiy, chiz, sd);
            if (n_eval) {
                for (int e = 0; e < n_eval; ++e) eval_dst[e] = ts.eval_slab.data() + (size_t)e * nslices * npoints;
                evaluate_string_pairs(kw, chunk, npoints, ansatz, eval_pairs, sd, eval_names, eval_dst);
            }

            // Rank-structured pieces of every column: lam = phi CY_occ over the occupied
            // window, then the class products of response_pieces.
            for (int c = 0; c < ncols; ++c) {
                double* pc = pieces + (size_t)c * col_stride;
                if (!has_Z[c]) {
                    std::fill(pc, pc + col_stride, 0.0);
                    continue;
                }
                build_microstate_chi(npoints, nlocal, n_p, ansatz, coll_funcs, cols[c].CY_occ->pointer(),
                                     function_map, phi, phix, phiy, phiz, ClocY, lam, lamx, lamy, lamz);
                response_pieces(npoints, Ncore, nact, ansatz, max_points, chi, chix, chiy, chiz,
                                lam, lamx, lamy, lamz, pc);
            }
            std::fill(acc, acc + (size_t)ncols * col_stride, 0.0);

            // Microstate-outer: the kernel slices of L are read once per block; every
            // column's trial density is assembled from its pieces and carriers, the
            // pointwise kernel gives (a0, a) per spin, folded onto the orbital classes
            // (core: both spins; active i: spin-resolved occupation).
            for (int L : v.L_use) {
                const KeyRef& kr = key_ref[v.key_of[L]];
                const double* kbase = (kr.slab >= 0) ? memo->slabs[kr.slab].data() + memo->block_offset[Q]
                                                     : ts.eval_slab.data() + (size_t)kr.eval * nslices * npoints;
                for (int s = 0; s < nslices; ++s)
                    kslice[s] = kbase + (size_t)(kr.swapped ? kernel_slice_mirror(s) : s) * npoints;
                const SpinPointValues rho_a = sd.spin(v.str_a[L], ansatz);
                const SpinPointValues rho_b = sd.spin(v.str_b[L], ansatz);
                const double* occ_a = v.string_occ[v.str_a[L]].data() + Ncore;
                const double* occ_b = v.string_occ[v.str_b[L]].data() + Ncore;

                for (int c = 0; c < ncols; ++c) {
                    if (!pair_on[c][L]) continue;
                    const double* pc = pieces + (size_t)c * col_stride;
                    for (int s = 0; s < 2; ++s)
                        assemble_trial_density(npoints, Ncore, nact, ansatz, max_points,
                                               has_Z[c] ? cols[c].w[L] : 0.0, pc, s ? occ_b : occ_a,
                                               A_of[c][2 * L + s], chi, chix, chiy, chiz,
                                               trial + (size_t)4 * s * max_points, act_u.data());
                    vx_point_coefficients(npoints, ansatz, cutoff, w, rho_a, rho_b, kslice, rho_ak, rho_bk, Ta, Tb);
                    double* ac = acc + (size_t)c * col_stride;
                    for (int g = 0; g < ng; ++g)
                        accumulate_class(npoints, nact, max_points, ng, g, 1.0, occ_a, occ_b,
                                         coef + (size_t)g * max_points, coef + (size_t)(4 + g) * max_points, ac);
                }
            }

            // Projection per column. With V_cls = phi^T T + T^T phi and T_P = a0 phi_P + a . grad phi_P,
            //   (Ca^T V_cls(o))[o][nu] = sum_P [q0_o(P) phi[P][nu] + q_o(P) . grad phi[P][nu]],
            //   q0_o = 2 a0_cls chi_o + a_cls . grad chi_o,  q_o = chi_o a_cls,
            // four DGEMMs over the points, scattered onto the global AO columns.
            for (int c = 0; c < ncols; ++c) {
                const double* ac = acc + (size_t)c * col_stride;
                for (int P = 0; P < npoints; ++P) {
                    const double* ch = chi[P];
                    for (int o = 0; o < n_p; ++o) {
                        const int cls = (o < Ncore) ? 0 : 1 + (o - Ncore);
                        const double* a = ac + (size_t)cls * cls_stride;
                        if (ansatz >= 1) {
                            const double ax = a[max_points + P], ay = a[2 * max_points + P], az = a[3 * max_points + P];
                            Q0[P][o] = 2.0 * a[P] * ch[o] + ax * chix[P][o] + ay * chiy[P][o] + az * chiz[P][o];
                            Qx[P][o] = ax * ch[o];
                            Qy[P][o] = ay * ch[o];
                            Qz[P][o] = az * ch[o];
                        } else {
                            Q0[P][o] = 2.0 * a[P] * ch[o];
                        }
                    }
                }
                C_DGEMM('T', 'N', n_p, nlocal, npoints, 1.0, Q0[0], n_p, phi[0], coll_funcs, 0.0, wa[0], max_functions);
                if (ansatz >= 1) {
                    C_DGEMM('T', 'N', n_p, nlocal, npoints, 1.0, Qx[0], n_p, phix[0], coll_funcs, 1.0, wa[0], max_functions);
                    C_DGEMM('T', 'N', n_p, nlocal, npoints, 1.0, Qy[0], n_p, phiy[0], coll_funcs, 1.0, wa[0], max_functions);
                    C_DGEMM('T', 'N', n_p, nlocal, npoints, 1.0, Qz[0], n_p, phiz[0], coll_funcs, 1.0, wa[0], max_functions);
                }
                double* wr = ts.wrows.data() + (size_t)c * n_p * nbf_;
                for (int o = 0; o < n_p; ++o) {
                    double* row = wr + (size_t)o * nbf_;
                    for (int k = 0; k < nlocal; ++k) row[function_map[k]] += wa[o][k];
                }
            }
        }
    }

    // Thread reduction and the MO projection rows[c] = W_c Ca.
    std::vector<double>& W = sc.threads[0].wrows;
    for (int t = 1; t < num_threads_; ++t)
        C_DAXPY(W.size(), 1.0, sc.threads[t].wrows.data(), 1, W.data(), 1);
    for (int c = 0; c < ncols; ++c)
        C_DGEMM('N', 'N', n_p, nmo, nbf_, 1.0, W.data() + (size_t)c * n_p * nbf_, nbf_, Ca_p[0], nmo, 0.0,
                rows[c]->pointer()[0], nmo);
    timer_off("UV: Form Vx mo");
}

// XC nuclear gradient of microstate ensembles. Every term has the shape
//   sum_P w [ s(P) d rho_D/dR + vec(P) . d(grad rho_D)/dR ]
// with per-point coefficients (s, vec) and a rank-structured density D; the code
// forms T_P = -2 w (s phi_P + vec . grad phi_P), U = T D and contracts U with grad phi
// (term 1), and for GGA T2_d = -2 w vec_d (phi D) with the AO hessian (term 2), the
// MGGA tau term riding on term 2 with (d_d phi) D. With D = sum_o N_o Ca_o Ca_o^T the
// per-orbital coefficients are accumulated on the grid per class before ONE skinny
// DGEMM per block and target:
//   energy term of (L, s):     (v_rho^s, 2 v_gss grad rho^s + v_gab grad rho^s')  weight C_eff[L] N^s_{L,o}
//   f''-chain of the response: (sD^s, vD^s) of response_gradient_coefficients        weight N^s_{L,o}
//   f'-chain of the response:  the energy-term coefficients on the response density
//                              P^s_L = C_sa[L] sum_o N_o (B_o Ca_o^T + Ca_o B_o^T) + Ca_act A Ca_act^T,
//                              B = CY_occ: weight C_sa[L] N^s_{L,o} on the (lam_o, chi_o) pairs and
//                              the carrier factors R_q = sum_p A_qp (T c_p).
// The grid response rides in the same pass: the Becke weight derivative of every point
// once, against the per-target integrand sum_L C_eff e_L + zkI, and the rigid
// translation as minus the per-point row sums of the same contractions, binned to
// the point's parent atom.
std::vector<SharedMatrix> UV::compute_gradient_microstates_mo(const MicrostateSet& set,
                                                              const std::vector<GradientTarget>& targets) {
    const char* who = "UV::compute_gradient_microstates_mo";
    if (AO2USO_) throw PSIEXCEPTION(std::string(who) + ": symmetry (AO2USO_) not supported; REKS runs C1.");
    if (functional_->needs_vv10()) throw PSIEXCEPTION(std::string(who) + ": VV10 not supported.");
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

    std::vector<SharedMatrix> G(ntargets);
    for (int t = 0; t < ntargets; ++t) G[t] = std::make_shared<Matrix>("XC Gradient", natom, 3);
    if (ntargets == 0 || n_micro == 0) return G;
    for (size_t Q = 0; Q < nblocks; ++Q)
        if (!grid_->blocks()[Q]->parent())
            throw PSIEXCEPTION(std::string(who) + ": the grid blocks carry no per-point parent atom.");

    // Target payloads: the energy weights, the rank-structured response part (w, CY_occ)
    // and the carrier aggregates A^{t,L,s}. A microstate is visited when some target
    // weights it or responds on it.
    std::vector<char> has_Z(ntargets, 0);
    std::vector<int> resp_index(ntargets, -1);
    std::vector<std::vector<const double*>> A_of(ntargets, std::vector<const double*>(2 * n_micro, nullptr));
    std::vector<std::vector<char>> pair_on(ntargets, std::vector<char>(n_micro, 0));
    std::vector<char> L_on(n_micro, 0);
    int n_resp = 0;
    for (int t = 0; t < ntargets; ++t) {
        const GradientTarget& tg = targets[t];
        if ((int)tg.C_eff.size() > n_micro)
            throw PSIEXCEPTION(std::string(who) + ": C_eff must not exceed the set.");
        for (int L = 0; L < (int)tg.C_eff.size(); ++L)
            if (std::fabs(tg.C_eff[L]) >= 1e-14) L_on[L] = 1;
        const ResponseColumn* col = tg.resp;
        if (!col) continue;
        if (!col->w.empty() && (int)col->w.size() != n_micro)
            throw PSIEXCEPTION(std::string(who) + ": response weights must be empty or one per set microstate.");
        if (col->CY_occ && (col->CY_occ->rowspi()[0] != nbf_ || col->CY_occ->colspi()[0] < n_p))
            throw PSIEXCEPTION(std::string(who) + ": CY_occ must be nbf x (>= Ncore+nact).");
        has_Z[t] = (!col->w.empty() && col->CY_occ) ? 1 : 0;
        for (const auto& car : col->carriers) {
            if (car.L < 0 || car.L >= n_micro || car.spin < 0 || car.spin > 1 || (int)car.A.size() != nact * nact)
                throw PSIEXCEPTION(std::string(who) + ": carrier must name a set microstate, a spin, "
                                   "and a nact x nact block.");
            const size_t slot = 2 * (size_t)car.L + car.spin;
            if (A_of[t][slot]) throw PSIEXCEPTION(std::string(who) + ": one carrier aggregate per (target, L, spin).");
            A_of[t][slot] = car.A.data();
        }
        bool responds = false;
        for (int L = 0; L < n_micro; ++L) {
            const bool z = has_Z[t] && col->w[L] != 0.0;
            pair_on[t][L] = (z || A_of[t][2 * L] || A_of[t][2 * L + 1]) ? 1 : 0;
            if (pair_on[t][L]) {
                L_on[L] = 1;
                responds = true;
            }
        }
        if (responds) resp_index[t] = n_resp++;
    }
    if (n_resp && ansatz >= 2)
        throw PSIEXCEPTION(std::string(who) + ": the XC response gradient does not support MGGA.");
    const int fderiv = n_resp ? 2 : 1;
    const SetView v = view_set(set, nbf_, &L_on, who);
    if (v.L_use.empty()) return G;

    // Functional outputs per key on a block: the first derivatives, then (with a
    // response) the kernel slices in KernelSlice order.
    std::vector<const char*> names = {"V", "V_RHO_A", "V_RHO_B"};
    if (ansatz >= 1) names.insert(names.end(), {"V_GAMMA_AA", "V_GAMMA_AB", "V_GAMMA_BB"});
    if (ansatz >= 2) names.insert(names.end(), {"V_TAU_A", "V_TAU_B"});
    const int ne1 = static_cast<int>(names.size());
    const int nslices = (fderiv >= 2) ? ((ansatz >= 1) ? kNumKernelSlices : kNumLdaKernelSlices) : 0;
    for (int s = 0; s < nslices; ++s) names.push_back(kernel_slice_name(s));
    const int nval = ne1 + nslices;
    const int n_keys = static_cast<int>(v.keys.size());
    const int chunk = std::min(n_keys, kernel_chunk(max_points));
    const int ngD = (ansatz >= 2) ? 5 : ((ansatz >= 1) ? 4 : 1);   // S, Vx, Vy, Vz, Tau
    const int ngP = (ansatz >= 1) ? 4 : 1;
    const int ngR = (ansatz >= 1) ? 4 : 1;                          // response pieces per class
    const size_t clsD = (size_t)ngD * max_points, tgtD = (size_t)(1 + nact) * clsD;
    const size_t clsP = (size_t)ngP * max_points, tgtP = (size_t)(1 + nact) * clsP;
    const size_t tgtR = (size_t)(1 + nact) * ngR * max_points;
    const size_t stride_R = (size_t)max_points * nact;

    GradientScratch::Shape shape;
    shape.nbf = nbf_;
    shape.nmo = nmo;
    shape.n_p = n_p;
    shape.nact = nact;
    shape.n_micro = n_micro;
    shape.n_strings = v.n_strings;
    shape.n_keys = n_keys;
    shape.ntargets = ntargets;
    shape.n_resp = n_resp;
    shape.chunk = chunk;
    shape.max_points = max_points;
    shape.max_functions = max_functions;
    shape.ansatz = ansatz;
    shape.fderiv = fderiv;
    shape.num_threads = num_threads_;
    shape.natom = natom;
    GradientScratch& sc = gx_scratch_;
    if (!(sc.shape == shape)) {
        sc.threads.clear();
        sc.threads.resize(num_threads_);
        sc.shape = shape;
        const int nsd = v.n_strings + 1;
        const int gpts = (ansatz >= 1) ? max_points : 1;
        const int gsd = (ansatz >= 1) ? nsd : 1;
        const int tsd = (ansatz >= 2) ? nsd : 1;
        const int hpts = (ansatz >= 1) ? 3 * max_points : 1;
        for (int th = 0; th < num_threads_; ++th) {
            auto& ts = sc.threads[th];
            ts.Cloc = std::make_shared<Matrix>("Cloc", max_functions, n_p);
            ts.chi = std::make_shared<Matrix>("chi", max_points, n_p);
            ts.chix = std::make_shared<Matrix>("chix", gpts, n_p);
            ts.chiy = std::make_shared<Matrix>("chiy", gpts, n_p);
            ts.chiz = std::make_shared<Matrix>("chiz", gpts, n_p);
            ts.ClocY.resize(n_resp);
            ts.lam.resize(n_resp);
            ts.lamx.resize(n_resp);
            ts.lamy.resize(n_resp);
            ts.lamz.resize(n_resp);
            for (int r = 0; r < n_resp; ++r) {
                ts.ClocY[r] = std::make_shared<Matrix>("ClocY", max_functions, n_p);
                ts.lam[r] = std::make_shared<Matrix>("lam", max_points, n_p);
                ts.lamx[r] = std::make_shared<Matrix>("lamx", gpts, n_p);
                ts.lamy[r] = std::make_shared<Matrix>("lamy", gpts, n_p);
                ts.lamz[r] = std::make_shared<Matrix>("lamz", gpts, n_p);
            }
            ts.SDrho = std::make_shared<Matrix>("SDrho", nsd, max_points);
            ts.SDgx = std::make_shared<Matrix>("SDgx", gsd, max_points);
            ts.SDgy = std::make_shared<Matrix>("SDgy", gsd, max_points);
            ts.SDgz = std::make_shared<Matrix>("SDgz", gsd, max_points);
            ts.SDgam = std::make_shared<Matrix>("SDgam", gsd, max_points);
            ts.SDtau = std::make_shared<Matrix>("SDtau", tsd, max_points);
            ts.vals_slab.assign((size_t)n_keys * nval * max_points, 0.0);
            ts.vec1.assign((size_t)6 * max_points, 0.0);
            ts.pieces.assign((size_t)n_resp * tgtR, 0.0);
            ts.trial.assign((size_t)8 * max_points, 0.0);
            ts.rcoef.assign((size_t)9 * max_points, 0.0);
            ts.accD.assign((size_t)ntargets * tgtD, 0.0);
            ts.accP.assign((size_t)n_resp * tgtP, 0.0);
            ts.R.assign((size_t)n_resp * stride_R, 0.0);
            ts.R2.assign((size_t)n_resp * 3 * stride_R, 0.0);
            ts.I.assign((size_t)ntargets * max_points, 0.0);
            ts.TA = std::make_shared<Matrix>("TA", max_points, n_p);
            ts.tC = std::make_shared<Matrix>("tC", max_points, n_p);
            ts.U1 = std::make_shared<Matrix>("U1", max_points, max_functions);
            ts.Q = std::make_shared<Matrix>("Q", hpts, n_p);
            ts.Q2 = std::make_shared<Matrix>("Q2", hpts, n_p);
            ts.T2 = std::make_shared<Matrix>("T2", hpts, max_functions);
            ts.colsum.assign(max_functions, 0.0);
            ts.dw.assign((size_t)3 * natom, 0.0);
            ts.G.resize(ntargets);
            for (int t = 0; t < ntargets; ++t) ts.G[t] = std::make_shared<Matrix>("G Temp", natom, 3);
            KernelWorker kw;
            kw.build(*functional_, ansatz, fderiv, chunk * max_points);
            ts.bin = std::move(kw.bin);
            ts.bworker = std::move(kw.worker);
        }
    }

    const std::vector<double> core_occ(Ncore, 1.0);
    double** Ca_p = set.Ca->pointer();
    const double cutoff = v2_rho_cutoff_;
    std::vector<int> center_of(nbf_);
    for (int m = 0; m < nbf_; ++m) center_of[m] = primary_->function_to_center(m);
    BeckeWeightDerivatives wengine(mol, grid_->grid_options().nucscheme);
    auto c_eff = [&](int t, int L) {
        return L < (int)targets[t].C_eff.size() ? targets[t].C_eff[L] : 0.0;
    };

    const int pderiv = (ansatz >= 1) ? 2 : 1;
    const int old_deriv = point_workers_[0]->deriv();
    for (int th = 0; th < num_threads_; ++th) point_workers_[th]->set_deriv(pderiv);

    timer_on("UV: XC gradient mo");
#pragma omp parallel num_threads(num_threads_)
    {
        int rank = 0;
#ifdef _OPENMP
        rank = omp_get_thread_num();
#endif
        auto pworker = point_workers_[rank];
        auto& ts = sc.threads[rank];
        for (int t = 0; t < ntargets; ++t) ts.G[t]->zero();

        double** Cloc = ts.Cloc->pointer();
        double** chi = ts.chi->pointer();
        double** chix = ts.chix->pointer();
        double** chiy = ts.chiy->pointer();
        double** chiz = ts.chiz->pointer();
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
        SpinPointValues p_a, p_b;
        p_a.rho = trial; p_a.gx = trial + max_points; p_a.gy = trial + 2 * max_points; p_a.gz = trial + 3 * max_points;
        p_b.rho = trial + 4 * max_points; p_b.gx = trial + 5 * max_points; p_b.gy = trial + 6 * max_points; p_b.gz = trial + 7 * max_points;
        double* rcoef = ts.rcoef.data();
        double* sDa = rcoef; double* sDb = rcoef + max_points;
        double* vDa[3] = {rcoef + 2 * max_points, rcoef + 3 * max_points, rcoef + 4 * max_points};
        double* vDb[3] = {rcoef + 5 * max_points, rcoef + 6 * max_points, rcoef + 7 * max_points};
        double* zkI = rcoef + 8 * max_points;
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
        double* colsum = ts.colsum.data();
        double* dw = ts.dw.data();
        KernelWorker kw;
        kw.bin = ts.bin;
        kw.worker = ts.bworker;
        std::vector<double*> dst(n_keys);
        const double* kslice[kNumKernelSlices] = {nullptr};
        // Per-point active-space scratch: the carrier contraction of
        // assemble_trial_density, then up_p and Au_q of the carrier factors.
        std::vector<double> act_scratch((size_t)3 * nact, 0.0);
        double* act_u = act_scratch.data();
        double* up = act_u + nact;
        double* Au = up + nact;

#pragma omp for schedule(guided)
        for (size_t Q_blk = 0; Q_blk < nblocks; ++Q_blk) {
            auto block = grid_->blocks()[Q_blk];
            const int npoints = block->npoints();
            const double* x = block->x();
            const double* y = block->y();
            const double* z = block->z();
            const double* w = block->w();
            const int* parent = block->parent();
            const auto& function_map = block->functions_local_to_global();
            const int nlocal = static_cast<int>(function_map.size());
            if (nlocal == 0) continue;

            pworker->prepare_basis_only(block, true);
            auto phi_mat = pworker->basis_value("PHI");
            const int coll_funcs = phi_mat->ncol();
            double** phi = phi_mat->pointer();
            double** phi_d[3] = {pworker->basis_value("PHI_X")->pointer(), pworker->basis_value("PHI_Y")->pointer(),
                                 pworker->basis_value("PHI_Z")->pointer()};
            double** phi_dd[3][3] = {{nullptr, nullptr, nullptr}, {nullptr, nullptr, nullptr}, {nullptr, nullptr, nullptr}};
            if (ansatz >= 1) {
                double** phi_xx = pworker->basis_value("PHI_XX")->pointer();
                double** phi_xy = pworker->basis_value("PHI_XY")->pointer();
                double** phi_xz = pworker->basis_value("PHI_XZ")->pointer();
                double** phi_yy = pworker->basis_value("PHI_YY")->pointer();
                double** phi_yz = pworker->basis_value("PHI_YZ")->pointer();
                double** phi_zz = pworker->basis_value("PHI_ZZ")->pointer();
                phi_dd[0][0] = phi_xx; phi_dd[0][1] = phi_xy; phi_dd[0][2] = phi_xz;
                phi_dd[1][0] = phi_xy; phi_dd[1][1] = phi_yy; phi_dd[1][2] = phi_yz;
                phi_dd[2][0] = phi_xz; phi_dd[2][1] = phi_yz; phi_dd[2][2] = phi_zz;
            }
            double** phix = (ansatz >= 1) ? phi_d[0] : nullptr;
            double** phiy = (ansatz >= 1) ? phi_d[1] : nullptr;
            double** phiz = (ansatz >= 1) ? phi_d[2] : nullptr;
            double** chi_d[3] = {chix, chiy, chiz};

            build_microstate_chi(npoints, nlocal, n_p, ansatz, coll_funcs, Ca_p, function_map,
                                 phi, phix, phiy, phiz, Cloc, chi, chix, chiy, chiz);
            block_string_densities(npoints, ansatz, v, core_occ, chi, chix, chiy, chiz, sd);
            for (int k = 0; k < n_keys; ++k) dst[k] = ts.vals_slab.data() + (size_t)k * nval * npoints;
            evaluate_string_pairs(kw, chunk, npoints, ansatz, v.keys, sd, names, dst);

            // Response columns on the block: lam = phi CY_occ and the class pieces of
            // every responding target with a rank-structured part.
            for (int t = 0; t < ntargets; ++t) {
                const int r = resp_index[t];
                if (r < 0) continue;
                double* pc = pieces + (size_t)r * tgtR;
                if (!has_Z[t]) {
                    std::fill(pc, pc + tgtR, 0.0);
                    continue;
                }
                build_microstate_chi(npoints, nlocal, n_p, ansatz, coll_funcs, targets[t].resp->CY_occ->pointer(),
                                     function_map, phi, phix, phiy, phiz, ts.ClocY[r]->pointer(),
                                     ts.lam[r]->pointer(), ts.lamx[r]->pointer(), ts.lamy[r]->pointer(),
                                     ts.lamz[r]->pointer());
                response_pieces(npoints, Ncore, nact, ansatz, max_points, chi, chix, chiy, chiz,
                                ts.lam[r]->pointer(), ts.lamx[r]->pointer(), ts.lamy[r]->pointer(),
                                ts.lamz[r]->pointer(), pc);
            }
            std::fill(accD, accD + (size_t)ntargets * tgtD, 0.0);
            std::fill(accP, accP + (size_t)n_resp * tgtP, 0.0);
            std::fill(R, R + (size_t)n_resp * stride_R, 0.0);
            std::fill(R2, R2 + (size_t)n_resp * 3 * stride_R, 0.0);
            std::fill(I, I + (size_t)ntargets * max_points, 0.0);

            // Microstate-outer: the functional values of L are read once; the energy
            // term folds onto every target's base-density classes with C_eff, the
            // response terms onto the base (f''-chain) and response (f'-chain) classes
            // and the carrier factors.
            for (int L : v.L_use) {
                const double* vals = ts.vals_slab.data() + (size_t)v.key_of[L] * nval * npoints;
                const double* e_L = vals;
                const double* v_rho[2] = {vals + npoints, vals + 2 * (size_t)npoints};
                const double* v_gam[3] = {nullptr, nullptr, nullptr};
                const double* v_tau[2] = {nullptr, nullptr};
                if (ansatz >= 1) {
                    v_gam[0] = vals + 3 * (size_t)npoints;
                    v_gam[1] = vals + 4 * (size_t)npoints;
                    v_gam[2] = vals + 5 * (size_t)npoints;
                }
                if (ansatz >= 2) {
                    v_tau[0] = vals + 6 * (size_t)npoints;
                    v_tau[1] = vals + 7 * (size_t)npoints;
                }
                for (int s = 0; s < nslices; ++s) kslice[s] = vals + (size_t)(ne1 + s) * npoints;
                const SpinPointValues rho_s[2] = {sd.spin(v.str_a[L], ansatz), sd.spin(v.str_b[L], ansatz)};
                const double* occ_a = v.string_occ[v.str_a[L]].data() + Ncore;
                const double* occ_b = v.string_occ[v.str_b[L]].data() + Ncore;

                // Energy-term GGA vectors: vec1^a = 2 v_gaa grad rho_a + v_gab grad rho_b, beta mirrored.
                const double* vec1_s[2][3] = {{nullptr, nullptr, nullptr}, {nullptr, nullptr, nullptr}};
                if (ansatz >= 1) {
                    const double* ga[3] = {rho_s[0].gx, rho_s[0].gy, rho_s[0].gz};
                    const double* gb[3] = {rho_s[1].gx, rho_s[1].gy, rho_s[1].gz};
                    for (int d = 0; d < 3; ++d) {
                        double* va = vec1 + (size_t)d * max_points;
                        double* vb = vec1 + (size_t)(3 + d) * max_points;
                        for (int P = 0; P < npoints; ++P) {
                            va[P] = 2.0 * v_gam[0][P] * ga[d][P] + v_gam[1][P] * gb[d][P];
                            vb[P] = 2.0 * v_gam[2][P] * gb[d][P] + v_gam[1][P] * ga[d][P];
                        }
                        vec1_s[0][d] = va;
                        vec1_s[1][d] = vb;
                    }
                }

                for (int t = 0; t < ntargets; ++t) {
                    const double c = c_eff(t, L);
                    double* aD = accD + (size_t)t * tgtD;
                    double* I_t = I + (size_t)t * max_points;
                    if (c != 0.0) {
                        for (int P = 0; P < npoints; ++P) I_t[P] += c * e_L[P];
                        accumulate_class(npoints, nact, max_points, ngD, 0, c, occ_a, occ_b, v_rho[0], v_rho[1], aD);
                        if (ansatz >= 1)
                            for (int d = 0; d < 3; ++d)
                                accumulate_class(npoints, nact, max_points, ngD, 1 + d, c, occ_a, occ_b,
                                                 vec1_s[0][d], vec1_s[1][d], aD);
                        if (ansatz >= 2)
                            accumulate_class(npoints, nact, max_points, ngD, 4, c, occ_a, occ_b, v_tau[0], v_tau[1], aD);
                    }
                    if (!pair_on[t][L]) continue;
                    const int r = resp_index[t];
                    const double wl = has_Z[t] ? targets[t].resp->w[L] : 0.0;
                    const double* pc = pieces + (size_t)r * tgtR;
                    for (int s = 0; s < 2; ++s)
                        assemble_trial_density(npoints, Ncore, nact, ansatz, max_points, wl, pc,
                                               s ? occ_b : occ_a, A_of[t][2 * L + s], chi, chix, chiy, chiz,
                                               trial + (size_t)4 * s * max_points, act_u);
                    response_gradient_coefficients(npoints, ansatz, cutoff, rho_s[0], rho_s[1], v_rho[0], v_rho[1],
                                                   kslice, p_a, p_b, sDa, sDb, vDa[0], vDa[1], vDa[2],
                                                   vDb[0], vDb[1], vDb[2], zkI);
                    for (int P = 0; P < npoints; ++P) I_t[P] += zkI[P];
                    // f''-chain on the base-density classes.
                    accumulate_class(npoints, nact, max_points, ngD, 0, 1.0, occ_a, occ_b, sDa, sDb, aD);
                    if (ansatz >= 1)
                        for (int d = 0; d < 3; ++d)
                            accumulate_class(npoints, nact, max_points, ngD, 1 + d, 1.0, occ_a, occ_b, vDa[d], vDb[d],
                                             aD);
                    // f'-chain on the response-density classes, weight C_sa[L] N^s_{L,o}.
                    if (wl != 0.0) {
                        double* aP = accP + (size_t)r * tgtP;
                        accumulate_class(npoints, nact, max_points, ngP, 0, wl, occ_a, occ_b, v_rho[0], v_rho[1], aP);
                        if (ansatz >= 1)
                            for (int d = 0; d < 3; ++d)
                                accumulate_class(npoints, nact, max_points, ngP, 1 + d, wl, occ_a, occ_b,
                                                 vec1_s[0][d], vec1_s[1][d], aP);
                    }
                    // Carrier factors: R_q += sum_p A_qp (-2 w)(v_rho chi_p + vec1 . grad chi_p),
                    // R2_{d,q} += sum_p A_qp (-2 w vec1_d) chi_p, per carrier spin.
                    for (int s = 0; s < 2; ++s) {
                        const double* A = A_of[t][2 * L + s];
                        if (!A) continue;
                        double* Rr = R + (size_t)r * stride_R;
                        for (int P = 0; P < npoints; ++P) {
                            const double* ch = chi[P] + Ncore;
                            const double m2w = -2.0 * w[P];
                            double* Rq = Rr + (size_t)P * nact;
                            // Per-point factors: up_p = v_rho chi_p + vec1 . grad chi_p and
                            // Au_q = sum_p A_qp chi_p, each formed once for every q and d.
                            for (int p = 0; p < nact; ++p) {
                                up[p] = v_rho[s][P] * ch[p];
                                if (ansatz >= 1)
                                    up[p] += vec1_s[s][0][P] * chix[P][Ncore + p] + vec1_s[s][1][P] * chiy[P][Ncore + p] +
                                             vec1_s[s][2][P] * chiz[P][Ncore + p];
                            }
                            for (int q = 0; q < nact; ++q) {
                                double u = 0.0;
                                for (int p = 0; p < nact; ++p) u += A[q * nact + p] * up[p];
                                Rq[q] += m2w * u;
                            }
                            if (ansatz >= 1) {
                                for (int q = 0; q < nact; ++q) {
                                    double u = 0.0;
                                    for (int p = 0; p < nact; ++p) u += A[q * nact + p] * ch[p];
                                    Au[q] = u;
                                }
                                for (int d = 0; d < 3; ++d) {
                                    double* R2q = R2 + ((size_t)r * 3 + d) * stride_R + (size_t)P * nact;
                                    const double f = m2w * vec1_s[s][d][P];
                                    for (int q = 0; q < nact; ++q) R2q[q] += f * Au[q];
                                }
                            }
                        }
                    }
                }
            }

            // Per target: the skinny DGEMMs and the AO contractions. Term 1 with grad phi,
            // term 2 (GGA, plus the MGGA tau term) with the AO hessian; every contraction
            // is binned to the function centers and, with the opposite sign, to the
            // parent atoms of the points.
            for (int t = 0; t < ntargets; ++t) {
                const double* aD = accD + (size_t)t * tgtD;
                const int r = resp_index[t];
                const bool zpart = (r >= 0) && has_Z[t];
                const double* aP = zpart ? accP + (size_t)r * tgtP : nullptr;
                double** lam = zpart ? ts.lam[r]->pointer() : nullptr;
                double** lam_d[3] = {zpart ? ts.lamx[r]->pointer() : nullptr, zpart ? ts.lamy[r]->pointer() : nullptr,
                                     zpart ? ts.lamz[r]->pointer() : nullptr};
                for (int P = 0; P < npoints; ++P) {
                    const double m2w = -2.0 * w[P];
                    for (int o = 0; o < n_p; ++o) {
                        const int cls = (o < Ncore) ? 0 : 1 + (o - Ncore);
                        const double* a = aD + (size_t)cls * clsD + P;
                        double ta = a[0] * chi[P][o];
                        if (ansatz >= 1) {
                            for (int d = 0; d < 3; ++d) {
                                ta += a[(size_t)(1 + d) * max_points] * chi_d[d][P][o];
                                double q = a[(size_t)(1 + d) * max_points] * chi[P][o];
                                if (ansatz >= 2) q += a[(size_t)4 * max_points] * chi_d[d][P][o];
                                Q[(size_t)d * npoints + P][o] = m2w * q;
                            }
                        }
                        if (zpart) {
                            const double* b = aP + (size_t)cls * clsP + P;
                            ta += b[0] * lam[P][o];
                            double tc = b[0] * chi[P][o];
                            if (ansatz >= 1) {
                                for (int d = 0; d < 3; ++d) {
                                    const double bd = b[(size_t)(1 + d) * max_points];
                                    ta += bd * lam_d[d][P][o];
                                    tc += bd * chi_d[d][P][o];
                                    Q[(size_t)d * npoints + P][o] += m2w * bd * lam[P][o];
                                    Q2[(size_t)d * npoints + P][o] = m2w * bd * chi[P][o];
                                }
                            }
                            tC[P][o] = m2w * tc;
                        }
                        TA[P][o] = m2w * ta;
                    }
                }
                C_DGEMM('N', 'T', npoints, nlocal, n_p, 1.0, TA[0], n_p, Cloc[0], n_p, 0.0, U1[0], max_functions);
                if (zpart)
                    C_DGEMM('N', 'T', npoints, nlocal, n_p, 1.0, tC[0], n_p, ts.ClocY[r]->pointer()[0], n_p, 1.0,
                            U1[0], max_functions);
                if (r >= 0)
                    C_DGEMM('N', 'T', npoints, nlocal, nact, 1.0, R + (size_t)r * stride_R, nact, &Cloc[0][Ncore], n_p,
                            1.0, U1[0], max_functions);
                double** Gp = ts.G[t]->pointer();
                for (int d = 0; d < 3; ++d)
                    bin_contraction(npoints, nlocal, U1[0], max_functions, phi_d[d][0], coll_funcs, function_map,
                                    center_of, parent, d, colsum, Gp);
                if (ansatz < 1) continue;
                C_DGEMM('N', 'T', 3 * npoints, nlocal, n_p, 1.0, Q[0], n_p, Cloc[0], n_p, 0.0, T2[0], max_functions);
                if (zpart)
                    C_DGEMM('N', 'T', 3 * npoints, nlocal, n_p, 1.0, Q2[0], n_p, ts.ClocY[r]->pointer()[0], n_p, 1.0,
                            T2[0], max_functions);
                if (r >= 0)
                    for (int d1 = 0; d1 < 3; ++d1)
                        C_DGEMM('N', 'T', npoints, nlocal, nact, 1.0, R2 + ((size_t)r * 3 + d1) * stride_R, nact,
                                &Cloc[0][Ncore], n_p, 1.0, T2[(size_t)d1 * npoints], max_functions);
                for (int d1 = 0; d1 < 3; ++d1)
                    for (int d2 = 0; d2 < 3; ++d2)
                        bin_contraction(npoints, nlocal, T2[(size_t)d1 * npoints], max_functions, phi_dd[d1][d2][0],
                                        coll_funcs, function_map, center_of, parent, d2, colsum, Gp);
            }

            // Partition-weight response: the stored weight is w_P = lambda_P w_nuc(r_P), so
            // dE += sum_P (w_P / w_nuc) I(P) d w_nuc / dR, the derivative of every point
            // evaluated once for all targets.
            for (int P = 0; P < npoints; ++P) {
                if (w[P] == 0.0) continue;
                bool any = false;
                for (int t = 0; t < ntargets && !any; ++t) any = (I[(size_t)t * max_points + P] != 0.0);
                if (!any) continue;
                const double wnuc = wengine.weight_derivative(x[P], y[P], z[P], parent[P], dw);
                if (wnuc == 0.0) continue;
                for (int t = 0; t < ntargets; ++t) {
                    const double It = I[(size_t)t * max_points + P];
                    if (It == 0.0) continue;
                    const double lam_eps = (w[P] / wnuc) * It;
                    double** Gp = ts.G[t]->pointer();
                    for (int B = 0; B < natom; ++B) {
                        Gp[B][0] += lam_eps * dw[3 * B + 0];
                        Gp[B][1] += lam_eps * dw[3 * B + 1];
                        Gp[B][2] += lam_eps * dw[3 * B + 2];
                    }
                }
            }
        }
    }

    for (int t = 0; t < ntargets; ++t)
        for (int th = 0; th < num_threads_; ++th) G[t]->add(sc.threads[th].G[t]);
    for (int th = 0; th < num_threads_; ++th) point_workers_[th]->set_deriv(old_deriv);
    timer_off("UV: XC gradient mo");
    return G;
}

}  // namespace psi
