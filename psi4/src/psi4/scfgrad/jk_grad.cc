/*
 * @BEGIN LICENSE
 *
 * Psi4: an open-source quantum chemistry software package
 *
 * Copyright (c) 2007-2026 The Psi4 Developers.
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

#include "jk_grad.h"

#include "psi4/libqt/qt.h"
#include "psi4/lib3index/3index.h"
#include "psi4/libpsio/psio.hpp"
#include "psi4/libpsio/psio.h"
#include "psi4/psifiles.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/wavefunction.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libmints/integral.h"
#include "psi4/libmints/mintshelper.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/vector.h"
#include "psi4/liboptions/liboptions.h"
#include "psi4/libpsi4util/process.h"

#include <algorithm>
#include <cmath>
#include <map>

#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef USING_BrianQC

#include <use_brian_wrapper.h>
#include <brian_macros.h>
#include <brian_common.h>
#include <brian_geom_opt.h>

extern void checkBrian();
extern BrianCookie brianCookie;
extern bool brianEnable;
extern brianInt brianRestrictionType;

#endif

using namespace psi;

namespace psi {
namespace scfgrad {

namespace {
/// One spin's K-side stream of Psi4's RHF/UHF DF gradients on the
/// single-density path (set_Ca/.../set_Dt + gradients(), slot 0): which disk
/// entries it owns, which occupied orbitals transform it, and the factor its
/// quadratic contractions carry (2 for a restricted set whose beta stream is
/// skipped).
struct KStream {
    size_t unit;
    std::string entry;
    std::string entry_w;
    SharedMatrix C;
    int nmo;
    double factor;
};

std::vector<KStream> k_streams(const SharedMatrix& Ca, const SharedMatrix& Cb, size_t unit_a,
                               size_t unit_b) {
    std::vector<KStream> streams;
    const bool restricted = (Ca == Cb);
    if (Ca->colspi()[0] > 0)
        streams.push_back({unit_a, "(A|ij)", "(A|w|ij)", Ca, Ca->colspi()[0], restricted ? 2.0 : 1.0});
    if (!restricted && Cb->colspi()[0] > 0)
        streams.push_back({unit_b, "(A|ij)", "(A|w|ij)", Cb, Cb->colspi()[0], 1.0});
    return streams;
}

/// Symmetric Na^2 x Na^2 carrier weight matrix Ws of a tile: per nonzero entry
/// w = W[(p,q)][(r,s)], 0.25 w at every ((a, b)) with a in {(p,q), (q,p)}, b in
/// {(r,s), (s,r)} and at the transposed positions, so that for symmetric d^A
///   (d Ws)^A_xy    = sum_c w_c [d^A_rs E^{pq}_xy + d^A_pq E^{rs}_xy],
///   (d Ws d^T)_AB  = sum_c w_c [d^A_pq d^B_rs + d^A_rs d^B_pq].
SharedMatrix tile_weight_matrix(int na, const SharedMatrix& W) {
    const size_t na2 = na * (size_t)na;
    auto Ws = std::make_shared<Matrix>("Ws", na2, na2);
    double** Wp = Ws->pointer();
    double** Rp = W->pointer();
    for (size_t pq = 0; pq < na2; pq++) {
        const size_t p = pq / na;
        const size_t q = pq % na;
        const size_t a[2] = {pq, q * na + p};
        for (size_t rs = 0; rs < na2; rs++) {
            if (Rp[pq][rs] == 0.0) continue;
            const size_t r = rs / na;
            const size_t s = rs % na;
            const size_t b[2] = {rs, s * na + r};
            const double w = 0.25 * Rp[pq][rs];
            for (size_t ia : a)
                for (size_t ib : b) {
                    Wp[ia][ib] += w;
                    Wp[ib][ia] += w;
                }
        }
    }
    return Ws;
}

/// AO pair density E_xy = C_act E^{xy} C_act^T of an active tile.
SharedMatrix tile_pair_density(const JKGradActiveTile& tile, int x, int y) {
    const int nso = tile.C_act->rowspi()[0];
    double** Cp = tile.C_act->pointer();
    auto D = std::make_shared<Matrix>("E_xy", nso, nso);
    double** Dp = D->pointer();
    for (int m = 0; m < nso; m++)
        for (int n = 0; n < nso; n++)
            Dp[m][n] = 0.5 * (Cp[m][x] * Cp[n][y] + Cp[m][y] * Cp[n][x]);
    return D;
}

/// In place on the row-major naux x cols block T, per column chunk of at most
/// chunk_cols: T[:, chunk] <- F_k ... F_1 T[:, chunk] for the naux x naux
/// factors F_1..F_k, through naux x chunk work buffers (the first product
/// reads the strided view of T, the last one writes it back directly when the
/// chain has at least two factors and by a row copy otherwise).
void fit_columns_in_place(const std::vector<double**>& factors, int naux, double** T, size_t cols,
                          size_t chunk_cols) {
    const size_t nf = factors.size();
    if (nf == 0 || cols == 0) return;
    const size_t ncols_max = std::max((size_t)1, std::min(chunk_cols, cols));
    auto A = std::make_shared<Matrix>("fit work A", naux, ncols_max);
    const SharedMatrix B = (nf >= 3 ? std::make_shared<Matrix>("fit work B", naux, ncols_max) : nullptr);
    double** work[2] = {A->pointer(), (B ? B->pointer() : nullptr)};
    for (size_t ij = 0; ij < cols; ij += ncols_max) {
        const size_t n = std::min(ncols_max, cols - ij);
        double* view = &T[0][ij];
        int src = -1;
        for (size_t f = 0; f < nf; f++) {
            double* in = (src < 0 ? view : work[src][0]);
            const size_t ldin = (src < 0 ? cols : ncols_max);
            const bool last = (f + 1 == nf);
            double* out = (last && f > 0 ? view : work[(src + 1) % 2][0]);
            const size_t ldout = (last && f > 0 ? cols : ncols_max);
            C_DGEMM('N', 'N', naux, n, naux, 1.0, factors[f][0], naux, in, ldin, 0.0, out, ldout);
            src = (src + 1) % 2;
        }
        if (nf == 1)
            for (int Q = 0; Q < naux; Q++) C_DCOPY(n, work[0][Q], 1, &T[Q][ij], 1);
    }
}

}  // namespace

/// Named naux x cols three-index stripes, each held in core or disk-backed
/// (via psio, row-blocked) as the memory budget allows, decided per entry in
/// declaration order; callers read/write by (unit, name) without knowing
/// which. psio grows only the last entry of a unit, so entries that share a
/// unit are written one after another.
class DFJKGradStripes {
   public:
    DFJKGradStripes(std::shared_ptr<PSIO> psio, int naux) : psio_(psio), naux_(naux) {}

    /// Declares one entry of `cols` columns (naux rows).
    void declare(size_t unit, const std::string& name, size_t cols) {
        index_[key(unit, name)] = entries_.size();
        entries_.push_back({unit, name, cols, nullptr});
    }
    /// Chooses the backend per entry, in declaration order: in core while it
    /// fits what is left of the budget, on disk otherwise.
    void allocate(size_t budget_doubles) {
        in_core_doubles_ = 0;
        for (auto& e : entries_) {
            const size_t n = naux_ * e.cols;
            if (in_core_doubles_ + n > budget_doubles) continue;
            e.core = std::make_shared<Matrix>(e.name, naux_, e.cols);
            in_core_doubles_ += n;
        }
    }
    size_t in_core_doubles() const { return in_core_doubles_; }
    bool in_core(size_t unit, const std::string& name) const { return static_cast<bool>(at(unit, name).core); }
    /// The whole in-core matrix of an entry, null on the disk backend.
    SharedMatrix core(size_t unit, const std::string& name) const { return at(unit, name).core; }

    /// Rows [row0, row0 + nrows) of the entry from src (row-major, cols wide).
    void write_rows(size_t unit, const std::string& name, int row0, int nrows, double* src) {
        Entry& e = at(unit, name);
        const size_t n = nrows * e.cols;
        if (e.core) {
            C_DCOPY(n, src, 1, e.core->pointer()[row0], 1);
        } else {
            psio_address addr = psio_get_address(PSIO_ZERO, sizeof(double) * row0 * e.cols);
            psio_->write(e.unit, e.name.c_str(), (char*)src, sizeof(double) * n, addr, &addr);
        }
    }
    /// Rows [row0, row0 + nrows) of the entry, read-only for the caller: a
    /// pointer into the in-core matrix, or `buf` (at least nrows x cols
    /// doubles) after a read into it.
    double* rows(size_t unit, const std::string& name, int row0, int nrows, double* buf) {
        Entry& e = at(unit, name);
        if (e.core) return e.core->pointer()[row0];
        psio_address addr = psio_get_address(PSIO_ZERO, sizeof(double) * row0 * e.cols);
        psio_->read(e.unit, e.name.c_str(), (char*)buf, sizeof(double) * nrows * e.cols, addr, &addr);
        return buf;
    }
    /// In place: entry <- F_k ... F_1 entry for the naux x naux factors, in
    /// column chunks of at most chunk_cols on both backends (the disk one
    /// reads and writes each chunk once).
    void metric_transform(size_t unit, const std::string& name, const std::vector<double**>& factors,
                          size_t chunk_cols) {
        Entry& e = at(unit, name);
        const size_t cols = e.cols;
        if (e.core) {
            fit_columns_in_place(factors, naux_, e.core->pointer(), cols, chunk_cols);
            return;
        }
        const size_t ncols_max = std::max((size_t)1, std::min(chunk_cols, cols));
        auto Aij = std::make_shared<Matrix>("Aij", naux_, ncols_max);
        auto Bij = std::make_shared<Matrix>("Bij", naux_, ncols_max);
        double** work[2] = {Aij->pointer(), Bij->pointer()};
        auto chunk_io = [&](bool write, double** buf, size_t ij, size_t ncols) {
            if (ncols == cols) {
                psio_address addr = PSIO_ZERO;
                const size_t bytes = sizeof(double) * naux_ * cols;
                if (write)
                    psio_->write(e.unit, e.name.c_str(), (char*)buf[0], bytes, addr, &addr);
                else
                    psio_->read(e.unit, e.name.c_str(), (char*)buf[0], bytes, addr, &addr);
                return;
            }
            for (int Q = 0; Q < naux_; Q++) {
                psio_address addr = psio_get_address(PSIO_ZERO, sizeof(double) * (Q * cols + ij));
                if (write)
                    psio_->write(e.unit, e.name.c_str(), (char*)buf[Q], sizeof(double) * ncols, addr, &addr);
                else
                    psio_->read(e.unit, e.name.c_str(), (char*)buf[Q], sizeof(double) * ncols, addr, &addr);
            }
        };
        for (size_t ij = 0; ij < cols; ij += ncols_max) {
            const size_t ncols = std::min(ncols_max, cols - ij);
            chunk_io(false, work[0], ij, ncols);
            int src = 0;
            for (double** F : factors) {
                C_DGEMM('N', 'N', naux_, ncols, naux_, 1.0, F[0], naux_, work[src][0], ncols_max, 0.0,
                        work[1 - src][0], ncols_max);
                src = 1 - src;
            }
            chunk_io(true, work[src], ij, ncols);
        }
    }

   private:
    struct Entry {
        size_t unit;
        std::string name;
        size_t cols;
        SharedMatrix core;
    };
    static std::string key(size_t unit, const std::string& name) {
        return std::to_string(unit) + ":" + name;
    }
    const Entry& at(size_t unit, const std::string& name) const {
        auto it = index_.find(key(unit, name));
        if (it == index_.end())
            throw PSIEXCEPTION("DFJKGradStripes: undeclared entry " + name);
        return entries_[it->second];
    }
    Entry& at(size_t unit, const std::string& name) {
        return const_cast<Entry&>(static_cast<const DFJKGradStripes&>(*this).at(unit, name));
    }
    std::shared_ptr<PSIO> psio_;
    int naux_;
    std::vector<Entry> entries_;
    std::map<std::string, size_t> index_;
    size_t in_core_doubles_ = 0;
};

JKGrad::JKGrad(int deriv, std::shared_ptr<BasisSet> primary) :
    deriv_(deriv), primary_(primary)
{
    common_init();
}
JKGrad::~JKGrad()
{
}
std::shared_ptr<JKGrad> JKGrad::build_JKGrad(int deriv, std::shared_ptr<MintsHelper> mints)
{
    Options& options = Process::environment.options;

    if (options.get_str("SCF_TYPE").find("DF") != std::string::npos) {
        DFJKGrad* jk = new DFJKGrad(deriv, mints);

        if (options["INTS_TOLERANCE"].has_changed())
            jk->set_cutoff(options.get_double("INTS_TOLERANCE"));
        if (options["PRINT"].has_changed())
            jk->set_print(options.get_int("PRINT"));
        if (options["DEBUG"].has_changed())
            jk->set_debug(options.get_int("DEBUG"));
        if (options["BENCH"].has_changed())
            jk->set_bench(options.get_int("BENCH"));
        jk->set_condition(options.get_double("DF_FITTING_CONDITION"));
        if (options["DF_INTS_NUM_THREADS"].has_changed())
            jk->set_df_ints_num_threads(options.get_int("DF_INTS_NUM_THREADS"));

        return std::shared_ptr<JKGrad>(jk);
    } else if (options.get_str("SCF_TYPE") == "DIRECT" || options.get_str("SCF_TYPE") == "PK" || options.get_str("SCF_TYPE") == "OUT_OF_CORE") {

        DirectJKGrad* jk = new DirectJKGrad(deriv, mints->get_basisset("ORBITAL"));

        if (options["INTS_TOLERANCE"].has_changed())
            jk->set_cutoff(options.get_double("INTS_TOLERANCE"));
        if (options["PRINT"].has_changed())
            jk->set_print(options.get_int("PRINT"));
        if (options["DEBUG"].has_changed())
            jk->set_debug(options.get_int("DEBUG"));
        if (options["BENCH"].has_changed())
            jk->set_bench(options.get_int("BENCH"));
        if (options["DF_INTS_NUM_THREADS"].has_changed())
            jk->set_ints_num_threads(options.get_int("DF_INTS_NUM_THREADS"));

        return std::shared_ptr<JKGrad>(jk);

    } else {
        throw PSIEXCEPTION("JKGrad::build_JKGrad: Unknown SCF Type");
    }
}
void JKGrad::common_init() {
    print_ = 1;
    debug_ = 0;
    bench_ = 0;

    memory_ = 32000000L;
    omp_num_threads_ = 1;
#ifdef _OPENMP
    omp_num_threads_ = Process::environment.get_n_threads();
#endif

    cutoff_ = Process::environment.options.get_double("INTS_TOLERANCE");

    do_J_ = true;
    do_K_ = true;
    do_wK_ = false;
    omega_ = 0.0;
}
void JKGrad::set_window_family(const JKGradWindowFamily& fam) {
    if (!fam.C_win) throw PSIEXCEPTION("JKGrad::set_window_family: C_win required");
    if (fam.Ncore < 0 || fam.nact < 0 || fam.C_win->colspi()[0] != fam.Ncore + fam.nact)
        throw PSIEXCEPTION("JKGrad::set_window_family: C_win is not the window [0, Ncore + nact)");
    const int nso = fam.C_win->rowspi()[0];
    const int n_p = fam.Ncore + fam.nact;
    const size_t nL = fam.occ_a.size();
    if (fam.occ_b.size() != nL) throw PSIEXCEPTION("JKGrad::set_window_family: occ_a/occ_b size");
    for (size_t L = 0; L < nL; L++)
        if (fam.occ_a[L].size() != static_cast<size_t>(fam.nact) ||
            fam.occ_b[L].size() != static_cast<size_t>(fam.nact))
            throw PSIEXCEPTION("JKGrad::set_window_family: occupation width != nact");
    if (fam.slots.empty()) throw PSIEXCEPTION("JKGrad::set_window_family: no slots");
    for (const auto& s : fam.slots) {
        if (s.C_eff.size() != nL) throw PSIEXCEPTION("JKGrad::set_window_family: C_eff size");
        if (static_cast<bool>(s.CY) != !s.w.empty())
            throw PSIEXCEPTION("JKGrad::set_window_family: CY and w come as a pair");
        if (s.CY && (s.CY->rowspi()[0] != nso || s.CY->colspi()[0] != n_p))
            throw PSIEXCEPTION("JKGrad::set_window_family: CY is not nso x n_p");
        if (s.CY && s.w.size() != nL) throw PSIEXCEPTION("JKGrad::set_window_family: w size");
        for (const auto& c : s.carriers)
            if (c.L < 0 || static_cast<size_t>(c.L) >= nL || (c.spin != 0 && c.spin != 1) ||
                c.A.size() != static_cast<size_t>(fam.nact) * fam.nact)
                throw PSIEXCEPTION("JKGrad::set_window_family: carrier out of range");
        if (s.tile && (s.tile->rowspi()[0] != fam.nact * fam.nact || s.tile->colspi()[0] != fam.nact * fam.nact))
            throw PSIEXCEPTION("JKGrad::set_window_family: tile is not nact^2 x nact^2 over the window");
    }
    if (do_K_ && fam.k_scale == 0.0) throw PSIEXCEPTION("JKGrad::set_window_family: k_scale = 0 under do_K");
    if (do_wK_ && fam.wk_scale == 0.0) throw PSIEXCEPTION("JKGrad::set_window_family: wk_scale = 0 under do_wK");
    family_ = std::make_unique<JKGradWindowFamily>(fam);
}

namespace {
/// Expands a window family into the per-microstate density sets, the
/// factored cross sets and the active tiles of the expanded representation:
/// microstate L enters once, in every slot with a nonzero C_eff[L]; a slot's
/// response gives one cross set per (L, spin) it touches, D1 = (U V^T + V U^T)/2
/// with U = [2 w[L] CY[:, occ_s] | C_act A^{L,s}], V = [C_win[:, occ_s] | C_act],
/// paired with the (L, s) density (J with the total density of L); its tile
/// goes over C_act = the active columns of C_win.
void expand_window_family(const JKGradWindowFamily& fam, std::vector<JKGradDensitySet>& dens,
                          std::vector<JKGradCrossSet>& cross,
                          std::vector<JKGradActiveTile>& tiles) {
    const int nso = fam.C_win->rowspi()[0];
    const int Ncore = fam.Ncore;
    const int nact = fam.nact;
    const int nL = static_cast<int>(fam.occ_a.size());
    double** Cp = fam.C_win->pointer();
    const int ld_win = fam.C_win->colspi()[0];

    // Spin density of (L, spin) over its occupied columns: the core block plus
    // the occupied active columns of C_win.
    auto density = [&](int L, int s) {
        const auto& occ = (s == 0 ? fam.occ_a[L] : fam.occ_b[L]);
        std::vector<int> cols(Ncore);
        for (int c = 0; c < Ncore; c++) cols[c] = c;
        for (int i = 0; i < nact; i++)
            if (occ[i] != 0.0) cols.push_back(Ncore + i);
        auto C = std::make_shared<Matrix>("C_occ", nso, static_cast<int>(cols.size()));
        double** Op = C->pointer();
        for (int mu = 0; mu < nso; mu++)
            for (size_t j = 0; j < cols.size(); j++) Op[mu][j] = Cp[mu][cols[j]];
        return linalg::doublet(C, C, false, true);
    };
    // One microstate's spin densities, built once per L; Db aliases Da when
    // both spins occupy the same orbitals.
    struct Micro {
        SharedMatrix Da, Db, Dt;
    };
    std::map<int, Micro> micro_of;
    auto micro_at = [&](int L) -> const Micro& {
        auto it = micro_of.find(L);
        if (it != micro_of.end()) return it->second;
        Micro m;
        m.Da = density(L, 0);
        m.Db = (fam.occ_a[L] == fam.occ_b[L]) ? m.Da : density(L, 1);
        m.Dt = m.Da->clone();
        m.Dt->add(m.Db);
        return micro_of.emplace(L, std::move(m)).first->second;
    };

    // Energy weights: L once, in the slot of every target that weights it.
    for (int L = 0; L < nL; L++) {
        std::vector<JKGradSlotWeight> slots;
        for (size_t t = 0; t < fam.slots.size(); t++) {
            const double w = fam.slots[t].C_eff[L];
            if (std::abs(w) < 1e-14) continue;
            slots.push_back({static_cast<int>(t), w, w});
        }
        if (slots.empty()) continue;
        const Micro& m = micro_at(L);
        dens.push_back({m.Da, m.Db, m.Dt, slots});
    }

    SharedMatrix C_act;
    if (nact > 0) {
        C_act = std::make_shared<Matrix>("C_act", nso, nact);
        double** Ap = C_act->pointer();
        for (int mu = 0; mu < nso; mu++)
            for (int i = 0; i < nact; i++) Ap[mu][i] = Cp[mu][Ncore + i];
    }

    for (size_t t = 0; t < fam.slots.size(); t++) {
        const auto& sl = fam.slots[t];
        const int slot = static_cast<int>(t);
        const bool has_z = static_cast<bool>(sl.CY);
        std::map<std::pair<int, int>, const std::vector<double>*> A_of;
        std::vector<int> Ls;
        for (const auto& car : sl.carriers) {
            A_of[{car.L, car.spin}] = &car.A;
            Ls.push_back(car.L);
        }
        if (has_z)
            for (int L = 0; L < nL; L++)
                if (sl.w[L] != 0.0) Ls.push_back(L);
        std::sort(Ls.begin(), Ls.end());
        Ls.erase(std::unique(Ls.begin(), Ls.end()), Ls.end());
        for (int L : Ls) {
            const double wL = has_z ? sl.w[L] : 0.0;
            for (int s = 0; s < 2; s++) {
                const auto a_it = A_of.find({L, s});
                const std::vector<double>* A = (a_it == A_of.end()) ? nullptr : a_it->second;
                if (wL == 0.0 && !A) continue;
                std::vector<int> occ_cols;
                if (wL != 0.0) {
                    const auto& occ = (s == 0 ? fam.occ_a[L] : fam.occ_b[L]);
                    for (int o = 0; o < Ncore; o++) occ_cols.push_back(o);
                    for (int i = 0; i < nact; i++)
                        if (occ[i] != 0.0) occ_cols.push_back(Ncore + i);
                }
                const int nz = static_cast<int>(occ_cols.size());
                const int ncols = nz + (A ? nact : 0);
                if (ncols == 0) continue;
                auto U = std::make_shared<Matrix>("cross U", nso, ncols);
                auto V = std::make_shared<Matrix>("cross V", nso, ncols);
                double** Up = U->pointer();
                double** Vp = V->pointer();
                if (nz) {
                    double** CYp = sl.CY->pointer();
                    for (int mu = 0; mu < nso; mu++)
                        for (int k = 0; k < nz; k++) {
                            Up[mu][k] = 2.0 * wL * CYp[mu][occ_cols[k]];
                            Vp[mu][k] = Cp[mu][occ_cols[k]];
                        }
                }
                if (A) {
                    C_DGEMM('N', 'N', nso, nact, nact, 1.0, &Cp[0][Ncore], ld_win, const_cast<double*>(A->data()),
                            nact, 0.0, &Up[0][nz], ncols);
                    for (int mu = 0; mu < nso; mu++)
                        for (int q = 0; q < nact; q++) Vp[mu][nz + q] = Cp[mu][Ncore + q];
                }
                const Micro& m = micro_at(L);
                auto D1 = std::make_shared<Matrix>("D1 cross", nso, nso);
                D1->gemm(false, true, 0.5, U, V, 0.0);
                D1->hermitivitize();
                D1->scale(2.0);
                cross.push_back({D1, (s == 0 ? m.Da : m.Db), m.Dt, 1.0, 1.0, slot});
            }
        }
        if (sl.tile) tiles.push_back({C_act, sl.tile, slot});
    }
}
}  // namespace

void JKGrad::stage_densities() {
    dens_.clear();
    cross_.clear();
    tiles_.clear();
    if (family_) {
        expand_window_family(*family_, dens_, cross_, tiles_);
        n_slots_ = static_cast<int>(family_->slots.size());
    } else {
        if (!(Ca_ && Cb_ && Da_ && Db_ && Dt_)) throw PSIEXCEPTION("Occupation/Density not set");
        dens_.push_back({Da_, Db_, Dt_, {{0, 1.0, 1.0}}});
        n_slots_ = 1;
    }
    slot_gradients_.assign(n_slots_, {});
}
DFJKGrad::DFJKGrad(int deriv, std::shared_ptr<MintsHelper> mints) :
    JKGrad(deriv,mints->get_basisset("ORBITAL")), auxiliary_(mints->get_basisset("DF_BASIS_SCF")), mints_(mints)
{
    common_init();
}
DFJKGrad::~DFJKGrad() {}
void DFJKGrad::common_init() {
    df_ints_num_threads_ = 1;
#ifdef _OPENMP
    df_ints_num_threads_ = Process::environment.get_n_threads();
#endif
    condition_ = 1.0E-12;
    unit_a_ = 105;
    unit_b_ = 106;
    psio_ = PSIO::shared_object();
}
void DFJKGrad::print_header() const {
    if (print_) {
        outfile->Printf("  ==> DFJKGrad: Density-Fitted SCF Gradients <==\n\n");

        outfile->Printf("    Gradient:          %11d\n", deriv_);
        outfile->Printf("    J tasked:          %11s\n", (do_J_ ? "Yes" : "No"));
        outfile->Printf("    K tasked:          %11s\n", (do_K_ ? "Yes" : "No"));
        outfile->Printf("    wK tasked:         %11s\n", (do_wK_ ? "Yes" : "No"));
        if (do_wK_) outfile->Printf("    Omega:             %11.3E\n", omega_);
        outfile->Printf("    OpenMP threads:    %11d\n", omp_num_threads_);
        outfile->Printf("    Integrals threads: %11d\n", df_ints_num_threads_);
        outfile->Printf("    Memory [MiB]:      %11ld\n", (memory_ * 8L) / (1024L * 1024L));
        outfile->Printf("    Schwarz Cutoff:    %11.0E\n", cutoff_);
        outfile->Printf("    Fitting Condition: %11.0E\n\n", condition_);

        outfile->Printf("   => Auxiliary Basis Set <=\n\n");
        auxiliary_->print_by_level("outfile", print_);
    }
}
void DFJKGrad::compute_gradient() {
    if (!do_J_ && !do_K_ && !do_wK_) return;

    const bool window = static_cast<bool>(family_);
    if (window) {
        n_slots_ = static_cast<int>(family_->slots.size());
    } else {
        if (!(Ca_ && Cb_ && Da_ && Db_ && Dt_)) throw PSIEXCEPTION("Occupation/Density not set");
        n_slots_ = 1;
    }
    slot_gradients_.assign(n_slots_, {});
    ab_J_.assign(n_slots_, nullptr);
    ab_K_.assign(n_slots_, nullptr);
    ab_wK_.assign(n_slots_, nullptr);
    ab_jk_.assign(n_slots_, nullptr);

    // => Zero output matrices: the scaled sum per window slot (name tag marks
    // slot > 0), J/K/wK apart on the single-density path <= //
    int natom = primary_->molecule()->natom();
    gradients_.clear();
    for (int s = 0; s < n_slots_; s++) {
        const std::string tag = (s == 0 ? "" : " " + std::to_string(s));
        if (window) {
            slot_gradients_[s]["JK"] = std::make_shared<Matrix>("JK Gradient" + tag, natom, 3);
            continue;
        }
        if (do_J_)
            slot_gradients_[s]["Coulomb"] = std::make_shared<Matrix>("Coulomb Gradient" + tag, natom, 3);
        if (do_K_)
            slot_gradients_[s]["Exchange"] = std::make_shared<Matrix>("Exchange Gradient" + tag, natom, 3);
        if (do_wK_)
            slot_gradients_[s]["Exchange,LR"] =
                std::make_shared<Matrix>("Exchange,LR Gradient" + tag, natom, 3);
    }

#ifdef USING_BrianQC
    if (brianEnable) {
        double threshold = cutoff_ * 1e-2;
        brianCOMSetPrecisionThresholds(&brianCookie, &threshold);
        checkBrian();
    }
#endif

    const int naux = auxiliary_->nbf();
    stripes_ = std::make_unique<DFJKGradStripes>(psio_, naux);
    if (!window) {
        // => Open temp files <= //
        psio_->open(unit_a_, PSIO_OPEN_NEW);
        psio_->open(unit_b_, PSIO_OPEN_NEW);

        // => Three-index intermediates: in core while they fit half the budget
        // (debug >= 2: all on disk) <= //
        if (do_K_ || do_wK_) {
            for (const auto& s : k_streams(Ca_, Cb_, unit_a_, unit_b_)) {
                stripes_->declare(s.unit, s.entry, s.nmo * (size_t)s.nmo);
                if (do_wK_) stripes_->declare(s.unit, s.entry_w, s.nmo * (size_t)s.nmo);
            }
        }
        stripes_->allocate(debug_ >= 2 ? 0 : memory_ / 2);
    } else {
        // => Window path: the small columns of the window tensors always; the
        // tensors themselves (W and Ww first, then Y_t / Yw_t per response slot,
        // each on its own unit) only with exchange content, in core by what
        // the budget leaves after the smallest derivative-integral block, the
        // aux-space densities and the small matrices <= //
        const int nso = primary_->nbf();
        const int n_p = family_->Ncore + family_->nact;
        const int nact = family_->nact;
        const size_t np2 = n_p * (size_t)n_p;
        const bool need_K = stage_window_slots();
        win_small_.Wd = std::make_shared<Matrix>("Wd", naux, n_p);
        win_small_.Wact = std::make_shared<Matrix>("Wact", naux, nact * (size_t)nact);
        win_small_.Yd.assign(n_slots_, nullptr);
        for (int t = 0; t < n_slots_; t++)
            if (family_->slots[t].CY) win_small_.Yd[t] = std::make_shared<Matrix>("Yd", naux, n_p);
        window_entries_.clear();
        auto declare = [&](const std::string& name, int slot, bool erf) {
            const size_t unit = unit_a_ + window_entries_.size();
            stripes_->declare(unit, name, np2);
            window_entries_.push_back({name, unit, slot, erf});
        };
        if (need_K) {
            declare("W", -1, false);
            if (do_wK_) declare("Ww", -1, true);
            for (int t = 0; t < n_slots_; t++)
                if (family_->slots[t].CY) declare("Y " + std::to_string(t), t, false);
            if (do_wK_)
                for (int t = 0; t < n_slots_; t++)
                    if (family_->slots[t].CY) declare("Yw " + std::to_string(t), t, true);
        }

        const size_t row_cost = n_slots_ * (size_t)(1 + (do_wK_ ? 1 : 0)) * nso * nso + 2 * nso * (size_t)n_p + 9 * np2;
        const size_t reserve = auxiliary_->max_function_per_shell() * row_cost + window_small_doubles() +
                               (n_slots_ + 1) * naux * (size_t)naux;
        size_t budget = (memory_ > reserve ? memory_ - reserve : 0);
        // W (and Ww) must stay in core; when what is free under the safety factor does
        // not hold even them, the gradient takes them anyway and streams every Y_t, so the
        // calculation runs on the smallest footprint instead of stopping.
        const size_t must_core = (need_K ? (1 + (do_wK_ ? 1 : 0)) * naux * np2 : 0);
        // Debug: the tensors that must stay in core and nothing else, so that
        // every Y_t goes to disk.
        if (debug_ >= 2) budget = must_core;
        if (budget < must_core) {
            outfile->Printf(
                "  DFJKGrad: %.3f MiB free under SCF_MEM_SAFETY_FACTOR against %.3f MiB for the window tensors;"
                " they are held anyway and every Y_t streams.\n",
                budget * 8.0 / (1024.0 * 1024.0), must_core * 8.0 / (1024.0 * 1024.0));
            budget = must_core;
        }
        stripes_->allocate(budget);
        for (const auto& e : window_entries_) {
            const bool core = stripes_->in_core(e.unit, e.name);
            if (e.slot < 0 && !core)
                throw PSIEXCEPTION("DFJKGrad: the fitted window tensor " + e.name + " (naux x n_p^2 = " +
                                   std::to_string(naux) + " x " + std::to_string(np2) +
                                   " doubles) does not fit the memory budget of the DF gradient.");
            if (!core) psio_->open(e.unit, PSIO_OPEN_NEW);
            if (debug_ >= 1)
                outfile->Printf("  [JKGrad] window tensor %-6s %s (%zu x %zu doubles, unit %zu)\n", e.name.c_str(),
                                (core ? "in core" : "on disk"), (size_t)naux, np2, e.unit);
        }
    }

    // => Gradient Construction <= //

    // Using

    // d Minv          d M
    // ------ = -Minv ----- Minv
    //   dx             dx

    // we get

    // d (mn|w|A) Minv[A][B] (B|rs)
    // ---------------------------- =
    //             dx
    //                              x
    //                      (mn|w|A)  Minv[A][B] (B|rs)

    //                                            x
    //                   -  (mn|w|A) Minv[A][B] M[B][C] Minv[C][D] (D|rs)

    //                                                 x
    //                   +  (mn|w|A)  Minv[A][B] (B|rs)

    // c_B = (B|pq) D_pq
    // (B|ij) = (B|pq) C_pi C_qi
    timer_on("JKGrad: Amn");
    build_Amn_terms(false);
    timer_off("JKGrad: Amn");

    // (B|w|ij) = (B|w|pq) C_pi C_qi
    if (do_wK_) {
        timer_on("JKGrad: Awmn");
        build_Amn_terms(true);
        timer_off("JKGrad: Awmn");
    }

    // c_A = (A|B)^-1 c_B
    // (A|ij) = (A|B)^-1 (B|ij)
    // (A|w|ij) = (A|B)^-1 (B|w|ij)
    timer_on("JKGrad: AB");
    build_AB_inv_terms();
    timer_off("JKGrad: AB");

    // W_AB = (A|ij) (B|ij)
    // V_AB = 0.5 * [(A|w|ij) (B|ij) + (A|ij) (B|w|ij)]
    // Window path: the per-slot small factors of the window stripes and the
    // Coulomb part of the per-slot aux-space densities; the exchange part
    // accumulates per aux block in the derivative sweep below.
    timer_on("JKGrad: UV");
    if (window)
        build_window_terms();
    else
        build_UV_terms();
    timer_off("JKGrad: UV");

    //  (A|pq)   = (A|ij) C_ip C_iq
    //  (A|w|pq) = (A|w|ij) C_ip C_iq
    //  J^x = (A|pq)^x d_A Dt_pq
    //  K^x = (A|pq)^x (A|pq)
    // wK^x = 0.5 * (A|pq)^x (A|w|pq)
    // wK^x = 0.5 * (A|w|pq)^x (A|pq)
    // Window path: per active slot the scaled stripe against (A|pq)^x and
    // the exchange stripe against (A|w|pq)^x, formed per aux block from
    // the window tensor rows while updating the slot's aux-space density
    // in place.
    timer_on("JKGrad: Amnx");
    build_Amn_x_terms();
    timer_off("JKGrad: Amnx");

    //  J^x = 0.5 * (A|B)^x c_B c_A
    //  K^x = 0.5 * (A|B)^x W_AB
    // wK^x = 0.5 * (A|B)^x V_AB
    // Window path: V = herm of the accumulated per-slot density.
    if (window)
        for (int s = 0; s < n_slots_; s++)
            if (ab_jk_[s]) ab_jk_[s]->hermitivitize();
    timer_on("JKGrad: ABx");
    build_AB_x_terms();
    timer_off("JKGrad: ABx");

    //  J^x  = 0.5 * (C|D)^x [(C|B)^-1 (B|pq) D_tpq] [(D|A)^-1 (A|rs) Dt_rs]
    //  J^x += (A|pq)^x D_pq  [(A|B)^-1 (B|rs) Dt_rs]

    //  K^x  = 0.5 * (A|B)^x (ij|A)(A|C)^-1(C|B)^-1(B|ij)
    //  K^x += (A|pq)^x (A|pq)

    // wK^x  = 0.5 * (A|B)^x [(ij|A)(A|C)^-1] [(C|B)^-1(B|w|ij)]
    // wK^x += 0.5 * (A|pq)^x (A|w|pq)
    // wK^x += 0.5 * (A|w|pq)^x (A|pq)

    gradients_ = slot_gradients_[0];

    // => Release the intermediates <= //
    ab_J_.clear();
    ab_K_.clear();
    ab_wK_.clear();
    ab_jk_.clear();
    dvec_.reset();
    if (window) {
        for (const auto& e : window_entries_)
            if (!stripes_->in_core(e.unit, e.name)) psio_->close(e.unit, 0);
        window_entries_.clear();
        win_small_ = WindowSmall();
        win_slots_.clear();
    } else {
        psio_->close(unit_a_, 0);
        psio_->close(unit_b_, 0);
    }
    stripes_.reset();
}
bool DFJKGrad::stage_window_slots() {
    // A slot's exchange content (its energy weights, response or carriers)
    // takes the band factors of the window tensors under do_K / do_wK; its
    // Coulomb content (the same or a tile) the small factors under do_J.
    const JKGradWindowFamily& fam = *family_;
    const int nL = static_cast<int>(fam.occ_a.size());
    win_slots_.assign(n_slots_, WindowSlotFactors());
    bool need_K = false;
    for (int t = 0; t < n_slots_; t++) {
        const auto& sl = fam.slots[t];
        auto& f = win_slots_[t];
        bool has_c = false;
        for (int L = 0; L < nL; L++) has_c = has_c || (sl.C_eff[L] != 0.0);
        f.has_z = static_cast<bool>(sl.CY);
        f.has_car = !sl.carriers.empty();
        f.has_tile = static_cast<bool>(sl.tile);
        const bool exchange = has_c || f.has_z || f.has_car;
        f.hasK = (do_K_ || do_wK_) && exchange;
        f.active = f.hasK || (do_J_ && (exchange || f.has_tile));
        need_K = need_K || f.hasK;
    }
    return need_K;
}
SharedMatrix DFJKGrad::window_tensor(const std::string& name) const {
    for (const auto& e : window_entries_)
        if (e.name == name) return stripes_->core(e.unit, e.name);
    return nullptr;
}
size_t DFJKGrad::window_small_doubles() const {
    const size_t naux = auxiliary_->nbf();
    const size_t n_p = family_->Ncore + family_->nact;
    const size_t na2 = family_->nact * (size_t)family_->nact;
    size_t nY = 0;
    for (const auto& sl : family_->slots) nY += (sl.CY ? 1 : 0);
    // naux x [n_p (Wd) + nY*n_p (Yd) + na2 (Wact) + n_slots_*(2*n_p + na2) (MJd/NJd/MJc)]
    return naux * (n_p * (1 + nY) + na2 + n_slots_ * (2 * n_p + na2));
}
size_t DFJKGrad::held_doubles() const {
    size_t held = (stripes_ ? stripes_->in_core_doubles() : 0);
    if (family_) {
        const size_t naux = auxiliary_->nbf();
        held += (n_slots_ + 1) * naux * naux + window_small_doubles();
    }
    return held;
}
size_t DFJKGrad::block_memory() const {
    const size_t held = held_doubles();
    return (memory_ > held ? memory_ - held : 0);
}
void DFJKGrad::build_Amn_terms(bool erf) {
    // => Sizing <= //

    int nso = primary_->nbf();
    int naux = auxiliary_->nbf();
    const bool window = static_cast<bool>(family_);

    // Single-density path: one K stream per spin.
    const std::vector<KStream> streams =
        (window ? std::vector<KStream>() : k_streams(Ca_, Cb_, unit_a_, unit_b_));
    int na_max = 0;
    for (const auto& s : streams) na_max = std::max(na_max, s.nmo);

    // Window path: the raw window tensors of this integral kind, (A|mJ) block-local.
    const int n_p = (window ? family_->Ncore + family_->nact : 0);
    const size_t np2 = n_p * (size_t)n_p;
    double** Cwp = (window ? family_->C_win->pointer() : nullptr);

    // => Integrals <= //

    auto rifactory = std::make_shared<IntegralFactory>(auxiliary_, BasisSet::zero_ao_basis_set(), primary_, primary_);
    std::vector<std::shared_ptr<TwoBodyAOInt>> eri(df_ints_num_threads_);
    eri[0] = std::shared_ptr<TwoBodyAOInt>(erf ? rifactory->erf_eri(omega_) : rifactory->eri());
    if (!eri.front()->sieve_initialized()) eri.front()->initialize_sieve();
    for (int t = 1; t < df_ints_num_threads_; t++) {
        eri[t] = std::shared_ptr<TwoBodyAOInt>(eri.front()->clone());
    }

    const std::vector<std::pair<int, int>>& shell_pairs = eri[0]->shell_pairs();
    int npairs = shell_pairs.size();

    // => Memory Constraints <= //

    int max_rows;
    int maxP = auxiliary_->max_function_per_shell();
    size_t row_cost = 0L;
    row_cost += nso * (size_t)nso;
    if (do_K_ || do_wK_) {
        row_cost += nso * (size_t)na_max;
        row_cost += na_max * (size_t)na_max;
    }
    row_cost += nso * (size_t)n_p;
    const bool window_rows = window && !window_entries_.empty();
    if (window_rows) row_cost += np2;
    size_t rows = block_memory() / row_cost;
    rows = (rows > naux ? naux : rows);
    rows = (rows < maxP ? maxP : rows);
    max_rows = (int)rows;

    // => Block Sizing <= //

    std::vector<int> Pstarts;
    int counter = 0;
    Pstarts.push_back(0);
    for (int P = 0; P < auxiliary_->nshell(); P++) {
        int nP = auxiliary_->shell(P).nfunction();
        if (counter + nP > max_rows) {
            counter = 0;
            Pstarts.push_back(P);
        }
        counter += nP;
    }
    Pstarts.push_back(auxiliary_->nshell());

    // => Temporary Buffers <= //

    if (!erf) {
        dvec_.reset();
        if (do_J_ && !window) dvec_ = std::make_shared<Vector>("c", naux);
    }

    SharedMatrix Amn;
    SharedMatrix Ami;
    SharedMatrix Aij;
    SharedMatrix AmJ;
    SharedMatrix rowbuf;

    double** Amnp;
    double** Amip = nullptr;
    double** Aijp = nullptr;
    double** AmJp = nullptr;
    double** rowbufp = nullptr;

    Amn = std::make_shared<Matrix>("Amn", max_rows, nso * (size_t)nso);
    Amnp = Amn->pointer();
    if ((do_K_ || do_wK_) && na_max > 0) {
        Ami = std::make_shared<Matrix>("Ami", max_rows, nso * (size_t)na_max);
        Aij = std::make_shared<Matrix>("Aij", max_rows, na_max * (size_t)na_max);
        Amip = Ami->pointer();
        Aijp = Aij->pointer();
    }
    // Window half-transform (A|mJ) = (A|mn) C_win and the rows of one window
    // tensor, block-local.
    if (window) {
        AmJ = std::make_shared<Matrix>("AmJ", max_rows, nso * (size_t)n_p);
        AmJp = AmJ->pointer();
    }
    if (window_rows) {
        rowbuf = std::make_shared<Matrix>("window rows", max_rows, np2);
        rowbufp = rowbuf->pointer();
    }

    // => Master Loop <= //

    for (int block = 0; block < Pstarts.size() - 1; block++) {
        // > Sizing < //

        int Pstart = Pstarts[block];
        int Pstop = Pstarts[block + 1];
        int NP = Pstop - Pstart;

        int pstart = auxiliary_->shell(Pstart).function_index();
        int pstop = (Pstop == auxiliary_->nshell() ? naux : auxiliary_->shell(Pstop).function_index());
        int np = pstop - pstart;

        // > Clear Integrals Register < //
        ::memset((void*)Amnp[0], '\0', sizeof(double) * np * nso * nso);

        // > Integrals < //
        int nthread_df = df_ints_num_threads_;
#pragma omp parallel for schedule(dynamic) num_threads(nthread_df)
        for (long int PMN = 0L; PMN < static_cast<long>(NP) * npairs; PMN++) {
            int thread = 0;
#ifdef _OPENMP
            thread = omp_get_thread_num();
#endif

            int P = PMN / npairs + Pstart;
            int MN = PMN % npairs;
            int M = shell_pairs[MN].first;
            int N = shell_pairs[MN].second;

            eri[thread]->compute_shell(P, 0, M, N);

            const double* buffer = eri[thread]->buffer();

            int nP = auxiliary_->shell(P).nfunction();
            int oP = auxiliary_->shell(P).function_index() - pstart;

            int nM = primary_->shell(M).nfunction();
            int oM = primary_->shell(M).function_index();

            int nN = primary_->shell(N).nfunction();
            int oN = primary_->shell(N).function_index();

            for (int p = 0; p < nP; p++) {
                for (int m = 0; m < nM; m++) {
                    for (int n = 0; n < nN; n++) {
                        Amnp[p + oP][(m + oM) * nso + (n + oN)] = Amnp[p + oP][(n + oN) * nso + (m + oM)] = *buffer++;
                    }
                }
            }
        }

        // > Window: (A|mJ) = (A|mn) C_win; from it the small columns of the
        // W tensors, W^A_II = C_win[:, I] . (A|mI), the active block
        // C_act^T (A|m,act) and Y_t^A_II = CY_t[:, I] . (A|mI); then the whole
        // rows (A|IJ) = C_win^T (A|mJ), (A|I~J) = CY_t^T (A|mJ) of each declared
        // tensor onto its stripes entry < //
        if (window) {
            C_DGEMM('N', 'N', np * (size_t)nso, n_p, nso, 1.0, Amnp[0], nso, Cwp[0], n_p, 0.0,
                    AmJp[0], n_p);
            if (!erf) {
                const int Ncore = family_->Ncore;
                const int nact = family_->nact;
                double** Wdp = win_small_.Wd->pointer();
                double** Wap = win_small_.Wact->pointer();
                // Diagonal of L^T (A|mJ) for L = C_win, CY_t: one pass over the
                // row (A|mJ), contiguous in both operands.
                auto diagonal = [&](double** Lp, const double* amj, double* out) {
                    ::memset(out, 0, sizeof(double) * n_p);
                    for (int m = 0; m < nso; m++) {
                        const double* l = Lp[m];
                        const double* a = amj + m * (size_t)n_p;
                        for (int I = 0; I < n_p; I++) out[I] += l[I] * a[I];
                    }
                };
#pragma omp parallel for
                for (int p = 0; p < np; p++) {
                    double* amj = AmJp[p];
                    diagonal(Cwp, amj, Wdp[pstart + p]);
                    C_DGEMM('T', 'N', nact, nact, nso, 1.0, &Cwp[0][Ncore], n_p, amj + Ncore, n_p, 0.0,
                            Wap[pstart + p], nact);
                    for (int t = 0; t < n_slots_; t++) {
                        if (!win_small_.Yd[t]) continue;
                        diagonal(family_->slots[t].CY->pointer(), amj, win_small_.Yd[t]->pointer()[pstart + p]);
                    }
                }
            }
            for (const auto& e : window_entries_) {
                if (e.erf != erf) continue;
                double** Lp = (e.slot < 0 ? Cwp : family_->slots[e.slot].CY->pointer());
#pragma omp parallel for
                for (int p = 0; p < np; p++) {
                    C_DGEMM('T', 'N', n_p, n_p, nso, 1.0, Lp[0], n_p, AmJp[p], n_p, 0.0, rowbufp[p], n_p);
                }
                stripes_->write_rows(e.unit, e.name, pstart, np, rowbufp[0]);
            }
        }

        // > Single-density path: (A|mn) Dt_mn -> c_A < //
        if (do_J_ && !window && !erf) {
            C_DGEMV('N', np, nso * (size_t)nso, 1.0, Amnp[0], nso * (size_t)nso, Dt_->pointer()[0],
                    1, 0.0, &dvec_->pointer()[pstart], 1);
        }

        // > Single-density path: (A|ij) per K stream; the integral block is shared < //
        if (do_K_ || do_wK_) {
            for (const auto& s : streams) {
                const int nmo = s.nmo;
                double** Cp = s.C->pointer();

                // > (A|mn) C_ni -> (A|mi) < //   (na_max row stride, nmo used)
                C_DGEMM('N', 'N', np * (size_t)nso, nmo, nso, 1.0, Amnp[0], nso, Cp[0], nmo, 0.0,
                        Amip[0], na_max);

                // > (A|mi) C_mj -> (A|ij) < //
#pragma omp parallel for
                for (int p = 0; p < np; p++) {
                    C_DGEMM('T', 'N', nmo, nmo, nso, 1.0, Amip[p], na_max, Cp[0], nmo, 0.0,
                            &Aijp[0][p * (size_t)nmo * nmo], nmo);
                }

                // > Stripe < //
                stripes_->write_rows(s.unit, (erf ? s.entry_w : s.entry), pstart, np, Aijp[0]);
            }
        }
    }
}
void DFJKGrad::build_AB_inv_terms() {
    // => Sizing <= //

    int naux = auxiliary_->nbf();

    // => Window: W = (A|B)^-1 (B|IJ), Y_t = (A|B)^-1 (B|I~J) (and the erf pair) <= //
    //
    // Applied as two products with (A|B)^-1/2 (the caller's, e.g. the SCF's fitting factor, or
    // formed here at condition_), never through an explicit (A|B)^-1: its elements are
    // ~1/lambda_min and their rounding, ~naux lambda_min^-1 eps, enters the O(1) fitted
    // quantities as a relative error eps ||J^-1|| ||T|| / ||W|| -- seven digits lost at a
    // condition number of 5e7 -- while the gradient is first order in that error.
    if (family_) {
        timer_on("JKGrad: AB metric inverse");
        SharedMatrix Jh = metric_half_inverse_;
        if (Jh) {
            if (Jh->rowspi()[0] != naux || Jh->colspi()[0] != naux)
                throw PSIEXCEPTION("DFJKGrad: the supplied metric factor does not match the auxiliary basis.");
        } else {
            auto metric = std::make_shared<FittingMetric>(auxiliary_, true);
            metric->form_fitting_metric();
            Jh = metric->get_metric();
            Jh->power(-0.5, condition_);
        }
        double** Jhp = Jh->pointer();
        timer_off("JKGrad: AB metric inverse");

        timer_on("JKGrad: AB window fits");
        // Debug: the fit residual ||(A|B) W - T|| / ||T|| of the window tensor, for this route
        // and for the explicit eigen-inverse, measures the digits each keeps at this metric's
        // condition number (a small-size diagnostic: three more full tensors).
        const SharedMatrix W_in = window_tensor("W");
        SharedMatrix W_raw = (debug_ >= 1 && W_in) ? W_in->clone() : nullptr;
        // Each tensor in place, in column chunks of what the block budget
        // allows; the small columns the same way.
        const std::vector<double**> factors{Jhp, Jhp};
        const size_t chunk_cols = std::max((size_t)1, block_memory() / (2L * naux));
        for (const auto& e : window_entries_) stripes_->metric_transform(e.unit, e.name, factors, chunk_cols);
        auto fit_small = [&](const SharedMatrix& S) {
            if (S) fit_columns_in_place(factors, naux, S->pointer(), S->colspi()[0], chunk_cols);
        };
        fit_small(win_small_.Wd);
        fit_small(win_small_.Wact);
        for (const auto& Yd : win_small_.Yd) fit_small(Yd);
        if (W_raw) {
            const size_t cols = W_raw->colspi()[0];
            auto metric = std::make_shared<FittingMetric>(auxiliary_, true);
            metric->form_fitting_metric();
            SharedMatrix Jraw = metric->get_metric();
            auto Jinv = Jraw->clone();
            Jinv->power(-1.0, condition_);
            auto W_inv = std::make_shared<Matrix>("W_inv", naux, cols);
            C_DGEMM('N', 'N', naux, cols, naux, 1.0, Jinv->pointer()[0], naux, W_raw->pointer()[0], cols, 0.0,
                    W_inv->pointer()[0], cols);
            auto residual = [&](const SharedMatrix& W) {
                auto R = std::make_shared<Matrix>("R", naux, cols);
                C_DGEMM('N', 'N', naux, cols, naux, 1.0, Jraw->pointer()[0], naux, W->pointer()[0], cols, 0.0,
                        R->pointer()[0], cols);
                R->subtract(W_raw);
                return R->rms() / W_raw->rms();
            };
            outfile->Printf("  [JKGrad] window fit residual ||J W - T||/||T||: J^-1/2 twice %.3e, explicit J^-1 %.3e\n",
                            residual(W_in), residual(W_inv));
        }
        timer_off("JKGrad: AB window fits");
        return;
    }

    // => Fitting Metric Full Inverse <= //

    auto metric = std::make_shared<FittingMetric>(auxiliary_, true);
    metric->form_full_eig_inverse(condition_);
    SharedMatrix J = metric->get_metric();
    double** Jp = J->pointer();

    // => Single-density path: d_A = (A|B)^{-1} c_B in place; the Coulomb aux density d d^T <= //
    if (do_J_) {
        auto d = std::make_shared<Vector>("d", naux);
        double* dp = d->pointer();
        C_DGEMV('N', naux, naux, 1.0, Jp[0], naux, dvec_->pointer(), 1, 0.0, dp, 1);
        C_DCOPY(naux, dp, 1, dvec_->pointer(), 1);
        auto D = std::make_shared<Matrix>("D", naux, naux);
        C_DGER(naux, naux, 1.0, dp, 1, dp, 1, D->pointer()[0], naux);
        ab_J_[0] = D;
    }

    if (!(do_K_ || do_wK_)) return;

    // => (A|ij) = (A|B)^-1 (B|ij) for every three-index entry <= //
    // The disk backend works in column chunks of what the budget allows
    // beside the metric.
    const size_t effective_memory = block_memory() - std::min(block_memory(), (size_t)naux * naux);
    const size_t chunk_cols = std::max((size_t)1, effective_memory / (2L * naux));

    const std::vector<double**> factors{Jp};
    for (const auto& s : k_streams(Ca_, Cb_, unit_a_, unit_b_)) {
        stripes_->metric_transform(s.unit, s.entry, factors, chunk_cols);
        if (do_wK_) stripes_->metric_transform(s.unit, s.entry_w, factors, chunk_cols);
    }
}
void DFJKGrad::build_UV_terms() {
    if (!(do_K_ || do_wK_)) return;

    // => Sizing <= //

    int naux = auxiliary_->nbf();
    const auto streams = k_streams(Ca_, Cb_, unit_a_, unit_b_);
    if (streams.empty()) return;
    size_t cols_max = 0;
    for (const auto& s : streams) cols_max = std::max(cols_max, s.nmo * (size_t)s.nmo);

    // Per-stream product, folded with the stream's factor.
    auto T = std::make_shared<Matrix>("T", naux, naux);
    double** Tp = T->pointer();

    // => Memory Constraints <= //

    int max_rows;
    size_t row_cost = 2L * cols_max;
    size_t rows = block_memory() / row_cost;
    rows = (rows > naux ? naux : rows);
    rows = (rows < 1L ? 1L : rows);
    max_rows = (int)rows;

    // => Temporary Buffers <= //

    auto Aij = std::make_shared<Matrix>("Aij", max_rows, cols_max);
    auto Bij = std::make_shared<Matrix>("Bij", max_rows, cols_max);
    double** Aijp = Aij->pointer();
    double** Bijp = Bij->pointer();

    // T_AB = (A|eA)(B|eB), entries of one common width.
    auto form_pair = [&](size_t unit, const std::string& eA, const std::string& eB,
                         size_t ncols) {
        for (int P = 0; P < naux; P += max_rows) {
            int nP = (P + max_rows >= naux ? naux - P : max_rows);
            double* Ap = stripes_->rows(unit, eA, P, nP, Aijp[0]);
            for (int Q = 0; Q < naux; Q += max_rows) {
                int nQ = (Q + max_rows >= naux ? naux - Q : max_rows);
                double* Bp = stripes_->rows(unit, eB, Q, nQ, Bijp[0]);

                C_DGEMM('N', 'T', nP, nQ, ncols, 1.0, Ap, ncols, Bp, ncols, 0.0, &Tp[P][Q], naux);
            }
        }
    };

    const size_t naux2 = naux * (size_t)naux;

    // => V = sum_streams factor (A|ij)(B|ij) <= //

    if (do_K_) {
        auto V = std::make_shared<Matrix>("V", naux, naux);
        for (const auto& s : streams) {
            form_pair(s.unit, s.entry, s.entry, s.nmo * (size_t)s.nmo);
            C_DAXPY(naux2, s.factor, Tp[0], 1, V->pointer()[0], 1);
        }
        ab_K_[0] = V;
    }

    if (!do_wK_) return;

    // => W = sum_streams factor sym[(A|ij)(B|w|ij)] <= //

    auto W = std::make_shared<Matrix>("W", naux, naux);
    for (const auto& s : streams) {
        form_pair(s.unit, s.entry, s.entry_w, s.nmo * (size_t)s.nmo);
        C_DAXPY(naux2, s.factor, Tp[0], 1, W->pointer()[0], 1);
    }
    W->hermitivitize();
    ab_wK_[0] = W;
}

void DFJKGrad::build_window_terms() {
    // Every slot piece is a quadratic (energy weights C_eff), bilinear (the
    // response R^s_L = w_L (CY N^s_L C^T + h.c.) + C_act A^{L,s} C_act^T
    // crossed with the (L, s) density) or tile contraction of the fitted
    // window tensors W (and Y_t). The microstate sums enter only through the
    // occupation-weight tables below (m^s_L = the window mask of (L, s),
    // n_L = m^a_L + m^b_L):
    //   OmJ_IJ = sum_L c_L n_I n_J            OmK_IJ = sum_L c_L (m^a_I m^a_J + m^b_I m^b_J)
    //   OmZ_IJ = sum_L w_L (m^a_I m^a_J + m^b_I m^b_J)      T1_IJ = sum_L w_L n_I n_J
    //   T2_(ij),K = sum_carriers A_ij n_{L,K}     T3_(ik),J = sum_carriers A_ik m^s_{L,J}
    // With W_diag[A][I] = W^A_II, Y_diag likewise, Wact = the active block of
    // W, G = Wact Ws (Ws the tile weight matrix) and the Hadamard product o:
    //   Zt  = 2 Y_diag T1 + Wact T2           MJd = W_diag OmJ + Zt          NJd = W_diag T1
    //   MJ^A = diag(MJd[A]) + active block [W_diag T2^T + G][A],   NJ^A = diag(NJd[A])
    //   V^J  = herm[ MJd W_diag^T + W_diag Zt^T + G Wact^T ]
    //   Yz = OmZ o Y,  MKc^A_(Ncore+i) J = sum_k T3_(ik),J W^A_(Ncore+k) J (zero on core rows)
    //   MK^A = OmK o W^A + Q1^A + Q1^{A T},  Q1 = Yz + MKc;   NK^A = OmZ o W^A
    //   V^K  = herm[ (OmK o W + Q2) W^T + W Q2^T ],  Q2 = 2 Yz + MKc
    // and under do_wK the same factors from (Ww, Yw) for wKmn, with
    //   V^wK = herm[ (OmK o W + Q2) Ww^T + W Q2w^T ].
    // The quad parts are the per-microstate stream products (A|ij)(B|ij) and
    // C (A|ij) C^T summed over the microstates; the cross parts are the
    // polarization of the quadratic path (the factor 2 of the Z block in V^K
    // comes from the two orderings of CY and C_win in R^s_L; the carrier
    // block has one).
    // The slot's kinds share the factor stack [C_win | CY] and the derivative
    // integrals, so they are summed with the family's exchange fractions:
    //   M = MJ + k_scale MK + 0.5 wk_scale MwK      (N likewise; stripe against (A|mn)^x)
    //   Mw = 0.5 wk_scale MK                        (Nw likewise; stripe against (A|w|mn)^x)
    //   V = V^J + k_scale V^K + wk_scale V^wK       (metric-derivative density)
    // Here: the occupation-weight tables, the Coulomb factors MJd / MJc / NJd
    // (all from the small columns Wd, Wact, Yd) and V^J, unsymmetrized; the
    // exchange factors and V^K / V^wK follow per aux block in form_window_rows.
    const JKGradWindowFamily& fam = *family_;
    const int naux = auxiliary_->nbf();
    const int Ncore = fam.Ncore;
    const int nact = fam.nact;
    const int n_p = Ncore + nact;
    const size_t np2 = n_p * (size_t)n_p;
    const size_t na2 = nact * (size_t)nact;
    const int nL = static_cast<int>(fam.occ_a.size());

    // Window masks per microstate.
    std::vector<std::vector<double>> ma(nL, std::vector<double>(n_p, 1.0));
    std::vector<std::vector<double>> mb(nL, std::vector<double>(n_p, 1.0));
    std::vector<std::vector<double>> nn(nL, std::vector<double>(n_p, 2.0));
    for (int L = 0; L < nL; L++)
        for (int i = 0; i < nact; i++) {
            ma[L][Ncore + i] = fam.occ_a[L][i];
            mb[L][Ncore + i] = fam.occ_b[L][i];
            nn[L][Ncore + i] = fam.occ_a[L][i] + fam.occ_b[L][i];
        }

    const SharedMatrix Wd = win_small_.Wd;
    const SharedMatrix Wact = win_small_.Wact;

    for (int t = 0; t < n_slots_; t++) {
        const auto& sl = fam.slots[t];
        auto& f = win_slots_[t];
        if (!f.active) continue;
        const bool has_z = f.has_z;
        const bool has_car = f.has_car;
        const bool has_tile = f.has_tile;

        // => Occupation-weight tables <= //
        std::vector<double> OmJ(np2, 0.0), OmK(np2, 0.0), OmZ(np2, 0.0), T1(np2, 0.0);
        for (int L = 0; L < nL; L++) {
            const double c = sl.C_eff[L];
            const double w = (has_z ? sl.w[L] : 0.0);
            if (c == 0.0 && w == 0.0) continue;
            for (int I = 0; I < n_p; I++)
                for (int J = 0; J < n_p; J++) {
                    const double nnIJ = nn[L][I] * nn[L][J];
                    const double mmIJ = ma[L][I] * ma[L][J] + mb[L][I] * mb[L][J];
                    OmJ[I * n_p + J] += c * nnIJ;
                    OmK[I * n_p + J] += c * mmIJ;
                    OmZ[I * n_p + J] += w * mmIJ;
                    T1[I * n_p + J] += w * nnIJ;
                }
        }
        std::vector<double> T2(na2 * n_p, 0.0), T3(na2 * n_p, 0.0);
        for (const auto& car : sl.carriers) {
            const std::vector<double>& m = (car.spin == 0 ? ma[car.L] : mb[car.L]);
            for (size_t ik = 0; ik < na2; ik++) {
                const double a = car.A[ik];
                if (a == 0.0) continue;
                for (int K = 0; K < n_p; K++) {
                    T2[ik * n_p + K] += a * nn[car.L][K];
                    T3[ik * n_p + K] += a * m[K];
                }
            }
        }

        const SharedMatrix Yd = (has_z ? win_small_.Yd[t] : nullptr);

        auto V = std::make_shared<Matrix>("JK", naux, naux);

        // => Coulomb: the diagonals MJd, NJd and the active block MJc of MJ / NJ, and V^J <= //
        if (do_J_) {
            auto Zt = std::make_shared<Matrix>("Zt", naux, n_p);
            if (has_z)
                C_DGEMM('N', 'N', naux, n_p, n_p, 2.0, Yd->pointer()[0], n_p, T1.data(), n_p, 0.0,
                        Zt->pointer()[0], n_p);
            if (has_car)
                C_DGEMM('N', 'N', naux, n_p, na2, 1.0, Wact->pointer()[0], na2, T2.data(), n_p, 1.0,
                        Zt->pointer()[0], n_p);
            auto MJd = std::make_shared<Matrix>("MJd", naux, n_p);
            C_DGEMM('N', 'N', naux, n_p, n_p, 1.0, Wd->pointer()[0], n_p, OmJ.data(), n_p, 0.0,
                    MJd->pointer()[0], n_p);
            MJd->add(Zt);
            SharedMatrix MJc, G;
            if (has_car || has_tile) {
                MJc = std::make_shared<Matrix>("MJc", naux, na2);
                if (has_car)
                    C_DGEMM('N', 'T', naux, na2, n_p, 1.0, Wd->pointer()[0], n_p, T2.data(), n_p,
                            0.0, MJc->pointer()[0], na2);
                if (has_tile) {
                    auto Ws = tile_weight_matrix(nact, sl.tile);
                    G = std::make_shared<Matrix>("G", naux, na2);
                    C_DGEMM('N', 'N', naux, na2, na2, 1.0, Wact->pointer()[0], na2,
                            Ws->pointer()[0], na2, 0.0, G->pointer()[0], na2);
                    MJc->add(G);
                }
            }
            SharedMatrix NJd;
            if (has_z) {
                NJd = std::make_shared<Matrix>("NJd", naux, n_p);
                C_DGEMM('N', 'N', naux, n_p, n_p, 1.0, Wd->pointer()[0], n_p, T1.data(), n_p, 0.0,
                        NJd->pointer()[0], n_p);
            }
            C_DGEMM('N', 'T', naux, naux, n_p, 1.0, MJd->pointer()[0], n_p, Wd->pointer()[0], n_p,
                    0.0, V->pointer()[0], naux);
            if (has_z || has_car)
                C_DGEMM('N', 'T', naux, naux, n_p, 1.0, Wd->pointer()[0], n_p, Zt->pointer()[0],
                        n_p, 1.0, V->pointer()[0], naux);
            if (has_tile)
                C_DGEMM('N', 'T', naux, naux, na2, 1.0, G->pointer()[0], na2, Wact->pointer()[0],
                        na2, 1.0, V->pointer()[0], naux);
            f.MJd = MJd;
            f.MJc = MJc;
            f.NJd = NJd;
        }
        ab_jk_[t] = V;

        // => Exchange: the tables of the band factors <= //
        if (f.hasK) {
            f.OmK = std::move(OmK);
            f.OmZ = std::move(OmZ);
            f.T3 = std::move(T3);
        }
    }
}
void DFJKGrad::form_window_rows(int t, int p0, int np, const WindowRows& r) {
    // The band [p0, p0 + np) of the slot's factors, as build_window_terms
    // states them, from the rows of W, Y_t (and Ww, Yw_t) and the small
    // factors; the aux-space density takes the products of the band against
    // the whole fitted tensors, V = herm[ ... ] once after the sweep:
    //   plain kind (W, Y):  c = OmK o W + Q2            -> P += wk_scale c Ww^T   (do_wK)
    //                       c = OmK o W + 2 Q2 = L1     -> P += k_scale c W^T     (do_K)
    //   erf kind (Ww, Yw):  c = Q2w                     -> P += wk_scale c W^T
    // The four work buffers a, b, c, e hold OmK o Wk (then Mk), Q1, c and Yz
    // (then Nk) of one kind at a time; every step writes its buffer whole
    // before it is read.
    const JKGradWindowFamily& fam = *family_;
    const WindowSlotFactors& f = win_slots_[t];
    const int naux = auxiliary_->nbf();
    const int Ncore = fam.Ncore;
    const int nact = fam.nact;
    const int n_p = Ncore + nact;
    const size_t np2 = n_p * (size_t)n_p;
    const double k_scale = fam.k_scale;
    const double wk_scale = fam.wk_scale;
    const bool has_q = f.has_z || f.has_car;

    // => Coulomb rows: diag(MJd), the active block of MJc, diag(NJd) <= //
    ::memset(r.M[0], 0, sizeof(double) * np * np2);
    if (f.has_z) ::memset(r.N[0], 0, sizeof(double) * np * np2);
    if (do_J_) {
        double** MJd = f.MJd->pointer();
        double** MJc = (f.MJc ? f.MJc->pointer() : nullptr);
        double** NJd = (f.NJd ? f.NJd->pointer() : nullptr);
#pragma omp parallel for
        for (int p = 0; p < np; p++) {
            for (int I = 0; I < n_p; I++) r.M[p][I * (size_t)n_p + I] = MJd[p0 + p][I];
            if (MJc)
                for (int i = 0; i < nact; i++)
                    for (int j = 0; j < nact; j++)
                        r.M[p][(Ncore + i) * (size_t)n_p + Ncore + j] += MJc[p0 + p][i * (size_t)nact + j];
            if (NJd)
                for (int I = 0; I < n_p; I++) r.N[p][I * (size_t)n_p + I] = NJd[p0 + p][I];
        }
    }
    if (!f.hasK) return;

    // => Exchange band of one integral kind <= //
    const double* OmK = f.OmK.data();
    const double* OmZ = f.OmZ.data();
    const double* T3 = f.T3.data();
    // Opening a kind: a = OmK o Wk, e = Yz = OmZ o Yk, b = Q1 = Yz + MKc(Wk)
    // (MKc on the active rows only, so b starts from Yz or zero).
    auto kind_open = [&](const double* Wk, const double* Yk) {
#pragma omp parallel for
        for (int p = 0; p < np; p++) {
            const double* w = Wk + p * np2;
            for (size_t IJ = 0; IJ < np2; IJ++) r.a[p][IJ] = OmK[IJ] * w[IJ];
            if (f.has_z) {
                const double* y = Yk + p * np2;
                for (size_t IJ = 0; IJ < np2; IJ++) r.e[p][IJ] = OmZ[IJ] * y[IJ];
            }
            if (!has_q) continue;
            if (f.has_z)
                ::memcpy(r.b[p], r.e[p], sizeof(double) * np2);
            else
                ::memset(r.b[p], 0, sizeof(double) * np2);
            if (f.has_car)
                for (int i = 0; i < nact; i++)
                    for (int J = 0; J < n_p; J++) {
                        double s = 0.0;
                        for (int k = 0; k < nact; k++)
                            s += T3[(i * (size_t)nact + k) * n_p + J] * w[(Ncore + k) * (size_t)n_p + J];
                        r.b[p][(Ncore + i) * (size_t)n_p + J] += s;
                    }
        }
    };
    // Closing a kind: a += b + b^T (Mk = OmK o Wk + Q1 + Q1^T); e = Nk = OmZ o Wk.
    auto kind_close = [&](const double* Wk) {
#pragma omp parallel for
        for (int p = 0; p < np; p++) {
            if (has_q) {
                const double* b = r.b[p];
                for (int I = 0; I < n_p; I++)
                    for (int J = 0; J < n_p; J++)
                        r.a[p][I * (size_t)n_p + J] += b[I * (size_t)n_p + J] + b[J * (size_t)n_p + I];
            }
            if (f.has_z) {
                const double* w = Wk + p * np2;
                for (size_t IJ = 0; IJ < np2; IJ++) r.e[p][IJ] = OmZ[IJ] * w[IJ];
            }
        }
    };
    // c = a + b [+ e] (the Q2 combination of the kind).
    auto combine = [&](bool with_a) {
#pragma omp parallel for
        for (int p = 0; p < np; p++)
            for (size_t IJ = 0; IJ < np2; IJ++)
                r.c[p][IJ] = (with_a ? r.a[p][IJ] : 0.0) + r.b[p][IJ] + (f.has_z ? r.e[p][IJ] : 0.0);
    };
    // c += b [+ e]: OmK o W + Q2 -> OmK o W + 2 Q2 = L1.
    auto to_L1 = [&]() {
#pragma omp parallel for
        for (int p = 0; p < np; p++)
            for (size_t IJ = 0; IJ < np2; IJ++) r.c[p][IJ] += r.b[p][IJ] + (f.has_z ? r.e[p][IJ] : 0.0);
    };
    double** Pp = ab_jk_[t]->pointer();
    // P[p0+p][A] += scale * sum_IJ L[p][IJ] Wfull[A][IJ] (dot over the flattened n_p^2 index).
    auto product = [&](double scale, double** L, double* Wfull) {
        C_DGEMM('N', 'T', np, naux, np2, scale, L[0], np2, Wfull, np2, 1.0, Pp[p0], naux);
    };
    auto accumulate = [&](double scale, double** out, double** in, bool assign) {
#pragma omp parallel for
        for (int p = 0; p < np; p++)
            for (size_t IJ = 0; IJ < np2; IJ++)
                out[p][IJ] = (assign ? 0.0 : out[p][IJ]) + scale * in[p][IJ];
    };

    const std::string Yname = "Y " + std::to_string(t);
    const std::string Ywname = "Yw " + std::to_string(t);
    auto unit_of = [&](const std::string& name) {
        for (const auto& e : window_entries_)
            if (e.name == name) return e.unit;
        throw PSIEXCEPTION("DFJKGrad::form_window_rows: undeclared window tensor " + name);
    };
    double* ybuf = (r.ybuf ? r.ybuf[0] : nullptr);
    double* Wfull = window_tensor("W")->pointer()[0];
    const double* Wrows = Wfull + p0 * np2;
    const double* Yrows = (f.has_z ? stripes_->rows(unit_of(Yname), Yname, p0, np, ybuf) : nullptr);

    // => Plain kind: V^K and V^wK's first term; Mk, Nk into M, N and Mw, Nw <= //
    kind_open(Wrows, Yrows);
    if (has_q) combine(true);
    double** L = (has_q ? r.c : r.a);
    if (do_wK_) product(wk_scale, L, window_tensor("Ww")->pointer()[0]);
    if (has_q) to_L1();
    if (do_K_) product(k_scale, L, Wfull);
    kind_close(Wrows);
    if (do_K_) {
        accumulate(k_scale, r.M, r.a, false);
        if (f.has_z) accumulate(k_scale, r.N, r.e, false);
    }
    if (do_wK_) {
        accumulate(0.5 * wk_scale, r.Mw, r.a, true);
        if (f.has_z) accumulate(0.5 * wk_scale, r.Nw, r.e, true);
    }
    if (!do_wK_) return;

    // => Erf kind: V^wK's second term; Mk_w, Nk_w into M, N <= //
    double* Wwfull = window_tensor("Ww")->pointer()[0];
    const double* Wwrows = Wwfull + p0 * np2;
    const double* Ywrows = (f.has_z ? stripes_->rows(unit_of(Ywname), Ywname, p0, np, ybuf) : nullptr);
    kind_open(Wwrows, Ywrows);
    if (has_q) {
        combine(false);
        product(wk_scale, r.c, Wfull);
    }
    kind_close(Wwrows);
    accumulate(0.5 * wk_scale, r.M, r.a, false);
    if (f.has_z) accumulate(0.5 * wk_scale, r.N, r.e, false);
}

void DFJKGrad::build_AB_x_terms()
{
    // One metric-derivative sweep over every slot's aux-space densities,
    // keyed "<kind> <slot>", added onto slot_gradients_[slot][kind]. Slots
    // without content keep their zero matrices.
    using Kind = std::pair<const char*, const std::vector<SharedMatrix>*>;
    const std::vector<Kind> kinds =
        (family_ ? std::vector<Kind>{{"JK", &ab_jk_}}
                 : std::vector<Kind>{{"Coulomb", &ab_J_}, {"Exchange", &ab_K_}, {"Exchange,LR", &ab_wK_}});
    std::map<std::string, SharedMatrix> densities;

    for (int slot = 0; slot < n_slots_; slot++) {
        const std::string tag = " " + std::to_string(slot);
        for (const auto& kind : kinds)
            if ((*kind.second)[slot]) densities[kind.first + tag] = (*kind.second)[slot];
    }

    auto results = mints_->metric_grad(densities, "DF_BASIS_SCF");

    for (int slot = 0; slot < n_slots_; slot++) {
        const std::string tag = " " + std::to_string(slot);
        for (const auto& kind : kinds) {
            auto it = results.find(kind.first + tag);
            if (it == results.end()) continue;
            slot_gradients_[slot].at(kind.first)->add(it->second);
        }
    }
}
void DFJKGrad::build_Amn_x_terms() {
    // => Sizing <= //

    int natom = primary_->molecule()->natom();
    int nso = primary_->nbf();
    int naux = auxiliary_->nbf();
    const bool window = static_cast<bool>(family_);

    // Single-density path: one K stream per spin.
    const std::vector<KStream> streams =
        (window ? std::vector<KStream>() : k_streams(Ca_, Cb_, unit_a_, unit_b_));
    int na_max = 0;
    for (const auto& s : streams) na_max = std::max(na_max, s.nmo);

    // => Stripes and contraction entries <= //
    //
    // A stripe is one block-local (rows x nso^2) tensor formed per aux block;
    // an entry contracts a stripe with the regular or the erf derivative
    // integrals at a scale into one output gradient. Single-density path:
    // Jmn^A, Kmn^A, wKmn^A with J^x = (A|pq)^x Jmn^A, K^x = (A|pq)^x Kmn^A,
    // wK^x = 0.5 (A|pq)^x wKmn^A + 0.5 (A|w|pq)^x Kmn^A into "Coulomb" /
    // "Exchange" / "Exchange,LR". Window path: per active slot the scaled
    // stripe of (M, N) against (A|pq)^x and, with exchange content under
    // do_wK, of (Mw, Nw) against (A|w|pq)^x, both into the slot's "JK"; the
    // factors are formed per block (form_window_rows).
    struct WindowStripe {
        int slot;
        bool erf;
    };
    struct Entry {
        int stripe;
        bool omega;
        double scale;
        int out;
    };
    std::vector<WindowStripe> win_stripes;
    std::vector<Entry> entries;
    std::vector<std::pair<int, std::string>> outputs;
    int j_stripe = -1, k_stripe = -1, w_stripe = -1;
    int n_stripes = 0;
    bool any_z = false, any_K = false, any_disk = false;
    if (window) {
        for (int s = 0; s < n_slots_; s++) {
            const auto& f = win_slots_[s];
            if (!f.active) continue;
            any_z = any_z || f.has_z;
            any_K = any_K || f.hasK;
            const int out = static_cast<int>(outputs.size());
            outputs.emplace_back(s, "JK");
            win_stripes.push_back({s, false});
            entries.push_back({n_stripes++, false, 1.0, out});
            if (!(f.hasK && do_wK_)) continue;
            win_stripes.push_back({s, true});
            entries.push_back({n_stripes++, true, 1.0, out});
        }
        for (const auto& e : window_entries_) any_disk = any_disk || !stripes_->in_core(e.unit, e.name);
    } else {
        const bool k_content = (do_K_ || do_wK_) && !streams.empty();
        if (do_J_) {
            j_stripe = n_stripes++;
            entries.push_back({j_stripe, false, 1.0, static_cast<int>(outputs.size())});
            outputs.emplace_back(0, "Coulomb");
        }
        if (k_content) k_stripe = n_stripes++;
        if (do_K_ && k_content) {
            entries.push_back({k_stripe, false, 1.0, static_cast<int>(outputs.size())});
            outputs.emplace_back(0, "Exchange");
        }
        if (do_wK_ && k_content) {
            w_stripe = n_stripes++;
            const int out = static_cast<int>(outputs.size());
            outputs.emplace_back(0, "Exchange,LR");
            entries.push_back({w_stripe, false, 0.5, out});
            entries.push_back({k_stripe, true, 0.5, out});
        }
    }
    const int n_outputs = static_cast<int>(outputs.size());
    bool any_omega = false;
    for (const auto& e : entries) any_omega = any_omega || e.omega;

    // Window path: the stacked factor F_t = [C_win | CY_t] (nso x 2 n_p) of a
    // slot with a response, C_win alone (width n_p) otherwise.
    const int n_p = (window ? family_->Ncore + family_->nact : 0);
    double** Cwp = nullptr;
    std::vector<SharedMatrix> Fst(n_slots_);
    if (window) {
        Cwp = family_->C_win->pointer();
        for (int s = 0; s < n_slots_; s++) {
            const SharedMatrix CY = family_->slots[s].CY;
            if (!CY) continue;
            Fst[s] = std::make_shared<Matrix>("[C_win | CY]", nso, 2 * n_p);
            double** Fp = Fst[s]->pointer();
            double** CYp = CY->pointer();
            for (int m = 0; m < nso; m++)
                for (int I = 0; I < n_p; I++) {
                    Fp[m][I] = Cwp[m][I];
                    Fp[m][n_p + I] = CYp[m][I];
                }
        }
    }

    // => Integrals <= //

    auto rifactory = std::make_shared<IntegralFactory>(auxiliary_, BasisSet::zero_ao_basis_set(), primary_, primary_);
    std::vector<std::shared_ptr<TwoBodyAOInt>> eri(df_ints_num_threads_);
    std::vector<std::shared_ptr<TwoBodyAOInt>> omega_eri(df_ints_num_threads_);
    eri[0] = std::shared_ptr<TwoBodyAOInt>(rifactory->eri(1));
    if (!eri.front()->sieve_initialized()) eri.front()->initialize_sieve();
    if (any_omega) {
        omega_eri[0] = std::shared_ptr<TwoBodyAOInt>(rifactory->erf_eri(omega_, 1));
    }
    for (int t = 1; t < df_ints_num_threads_; t++) {
        eri[t] = std::shared_ptr<TwoBodyAOInt>(eri.front()->clone());
        if (any_omega) {
            omega_eri[t] = std::shared_ptr<TwoBodyAOInt>(omega_eri.front()->clone());
        }
    }

    const std::vector<std::pair<int, int>>& shell_pairs = eri[0]->shell_pairs();
    int npairs = shell_pairs.size();

    // => Memory Constraints <= //

    int max_rows;
    {
        int maxP = auxiliary_->max_function_per_shell();
        size_t row_cost = 0L;
        row_cost += n_stripes * (nso * (size_t)nso);
        if (k_stripe >= 0) {
            row_cost += nso * (size_t)nso;
            row_cost += nso * (size_t)na_max;
            row_cost += na_max * (size_t)na_max;
        }
        row_cost += nso * (size_t)(2 * n_p);
        // Window path: per-row buffers M, N (if any_z), Mw/Nw (if do_wK_ and
        // any_K), the exchange band a/b/c/e (if any_K), and the disk-row
        // buffer for an off-core Y_t (if any_disk).
        if (window) {
            const size_t np2 = n_p * (size_t)n_p;
            row_cost += np2 * (1 + (any_z ? 1 : 0) + (do_wK_ && any_K ? 2 : 0) + (any_K ? 4 : 0) + (any_disk ? 1 : 0));
        }
        if (row_cost == 0L) row_cost = nso * (size_t)nso;
        size_t rows = block_memory() / row_cost;
        rows = (rows > naux ? naux : rows);
        // Window path: no stripes are re-read per block, so beyond a few hundred aux rows a
        // larger block only grows the (rows x nso^2) stripe buffers; the block DGEMMs are
        // already long at this size.
        if (window) rows = std::min(rows, (size_t)256);
        rows = (rows < maxP ? maxP : rows);
        max_rows = (int)rows;
    }

    // => Block Sizing <= //

    std::vector<int> Pstarts;
    int counter = 0;
    Pstarts.push_back(0);
    for (int P = 0; P < auxiliary_->nshell(); P++) {
        int nP = auxiliary_->shell(P).nfunction();
        if (counter + nP > max_rows) {
            counter = 0;
            Pstarts.push_back(P);
        }
        counter += nP;
    }
    Pstarts.push_back(auxiliary_->nshell());

    // => Temporary Buffers <= //

    std::vector<SharedMatrix> stripe_mats(n_stripes);
    std::vector<double**> stripes(n_stripes);
    for (int s = 0; s < n_stripes; s++) {
        stripe_mats[s] = std::make_shared<Matrix>("stripe", max_rows, nso * (size_t)nso);
        stripes[s] = stripe_mats[s]->pointer();
    }
    SharedMatrix Ami;
    SharedMatrix Aij;
    double** Amip = nullptr;
    double** Aijp = nullptr;
    if (k_stripe >= 0) {
        Ami = std::make_shared<Matrix>("Ami", max_rows, nso * (size_t)na_max);
        Aij = std::make_shared<Matrix>("Aij", max_rows, na_max * (size_t)na_max);
        Amip = Ami->pointer();
        Aijp = Aij->pointer();
    }
    // Window path: the stacked rows T^A = F B^A of a block, (np nso) x width,
    // and the block buffers of one slot's factors and exchange band.
    SharedMatrix Tst;
    double** Tstp = nullptr;
    std::vector<SharedMatrix> win_bufs;
    WindowRows wrows;
    if (window) {
        Tst = std::make_shared<Matrix>("T", max_rows, nso * (size_t)(2 * n_p));
        Tstp = Tst->pointer();
        const size_t np2 = n_p * (size_t)n_p;
        auto buffer = [&](const char* name) {
            win_bufs.push_back(std::make_shared<Matrix>(name, max_rows, np2));
            return win_bufs.back()->pointer();
        };
        wrows.M = buffer("M rows");
        if (any_z) wrows.N = buffer("N rows");
        if (do_wK_ && any_K) {
            wrows.Mw = buffer("Mw rows");
            if (any_z) wrows.Nw = buffer("Nw rows");
        }
        if (any_K) {
            wrows.a = buffer("band a");
            wrows.b = buffer("band b");
            wrows.c = buffer("band c");
            wrows.e = buffer("band e");
        }
        if (any_disk) wrows.ybuf = buffer("Y rows");
    }

    // => Temporary Gradients (per thread, per output) <= //

    std::vector<std::vector<SharedMatrix>> temps(df_ints_num_threads_);
    std::vector<std::vector<double**>> tp(df_ints_num_threads_);
    for (int t = 0; t < df_ints_num_threads_; t++) {
        for (int o = 0; o < n_outputs; o++) {
            temps[t].push_back(std::make_shared<Matrix>("temp", natom, 3));
            tp[t].push_back(temps[t][o]->pointer());
        }
    }

    // => Single-density path: the back-transform tasks <= //

    // One task per (K stream, entry kind): Kmn^A (or wKmn^A) += factor *
    // C tA(entry) C^T with the stream's factor (the restricted doubling).
    struct TransformTask {
        size_t unit;
        std::string entry;
        double** Cp;
        size_t nmo;
        double** out;
        double factor;
    };
    std::vector<TransformTask> transforms;
    if (k_stripe >= 0) {
        for (const auto& s : streams)
            transforms.push_back({s.unit, s.entry, s.C->pointer(), (size_t)s.nmo, stripes[k_stripe], s.factor});
    }
    if (w_stripe >= 0) {
        for (const auto& s : streams)
            transforms.push_back({s.unit, s.entry_w, s.C->pointer(), (size_t)s.nmo, stripes[w_stripe], s.factor});
    }
    SharedMatrix Tmn;
    double** Tmnp = nullptr;
    if (!transforms.empty()) {
        Tmn = std::make_shared<Matrix>("Tmn", max_rows, nso * (size_t)nso);
        Tmnp = Tmn->pointer();
    }

    // Sums the nine derivative components d[c][e] (e over the (p, m, n)
    // elements of one shell triple) against the block rows of a stripe and
    // adds the three centers' components at weight w to the output g.
    auto contract = [nso](const std::vector<const double*>& d, double** rows, int oP, int nP, int oM, int nM,
                          int oN, int nN, double w, double** g, int aP, int aM, int aN) {
        double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0, s4 = 0.0, s5 = 0.0, s6 = 0.0, s7 = 0.0, s8 = 0.0;
        const double *d0 = d[0], *d1 = d[1], *d2 = d[2], *d3 = d[3], *d4 = d[4], *d5 = d[5], *d6 = d[6],
                     *d7 = d[7], *d8 = d[8];
        size_t e = 0;
        for (int p = 0; p < nP; p++) {
            const double* row = rows[oP + p] + oM * (size_t)nso + oN;
            for (int m = 0; m < nM; m++) {
                const double* r = row + m * (size_t)nso;
                for (int n = 0; n < nN; n++, e++) {
                    const double v = r[n];
                    s0 += v * d0[e];
                    s1 += v * d1[e];
                    s2 += v * d2[e];
                    s3 += v * d3[e];
                    s4 += v * d4[e];
                    s5 += v * d5[e];
                    s6 += v * d6[e];
                    s7 += v * d7[e];
                    s8 += v * d8[e];
                }
            }
        }
        g[aP][0] += w * s0;
        g[aP][1] += w * s1;
        g[aP][2] += w * s2;
        g[aM][0] += w * s3;
        g[aM][1] += w * s4;
        g[aM][2] += w * s5;
        g[aN][0] += w * s6;
        g[aN][1] += w * s7;
        g[aN][2] += w * s8;
    };

    // => Master Loop <= //

    for (int block = 0; block < Pstarts.size() - 1; block++) {
        // > Sizing < //

        int Pstart = Pstarts[block];
        int Pstop = Pstarts[block + 1];
        int NP = Pstop - Pstart;

        int pstart = auxiliary_->shell(Pstart).function_index();
        int pstop = (Pstop == auxiliary_->nshell() ? naux : auxiliary_->shell(Pstop).function_index());
        int np = pstop - pstart;

        // => Stripes of the block <= //

        // Window path: per slot the block rows of its factors, then per stripe
        // T^A = [C_win M^A + CY N^A | C_win N^{A T}] per aux row and one
        // block-wide DGEMM against F_t^T = [C_win | CY]^T (C_win M^A and C_win
        // alone without a response).
        if (window) {
            timer_on("JKGrad: Amnx window form");
            for (int s = 0; s < n_stripes; s++) {
                const WindowStripe& ws = win_stripes[s];
                const bool has_z = win_slots_[ws.slot].has_z;
                if (!ws.erf) form_window_rows(ws.slot, pstart, np, wrows);
                double** Mp = (ws.erf ? wrows.Mw : wrows.M);
                double** Np = (has_z ? (ws.erf ? wrows.Nw : wrows.N) : nullptr);
                double** CYp = (has_z ? family_->slots[ws.slot].CY->pointer() : nullptr);
                double** Fp = (has_z ? Fst[ws.slot]->pointer() : Cwp);
                const int width = (has_z ? 2 * n_p : n_p);
#pragma omp parallel for
                for (int p = 0; p < np; p++) {
                    double* Tp = Tstp[0] + p * (size_t)nso * width;
                    C_DGEMM('N', 'N', nso, n_p, n_p, 1.0, Cwp[0], n_p, Mp[p], n_p, 0.0, Tp, width);
                    if (!Np) continue;
                    C_DGEMM('N', 'N', nso, n_p, n_p, 1.0, CYp[0], n_p, Np[p], n_p, 1.0, Tp, width);
                    C_DGEMM('N', 'T', nso, n_p, n_p, 1.0, Cwp[0], n_p, Np[p], n_p, 0.0, Tp + n_p, width);
                }
                C_DGEMM('N', 'T', np * (size_t)nso, nso, width, 1.0, Tstp[0], width, Fp[0], width,
                        0.0, stripes[s][0], nso);
            }
            timer_off("JKGrad: Amnx window form");
        }

        // Single-density path: Jmn^A = d_A Dt_mn; Kmn^A / wKmn^A from the fitted
        // stripes back-transformed with the occupied orbitals.
        if (!window) {
            if (j_stripe >= 0) {
                stripe_mats[j_stripe]->zero();
                C_DGER(np, nso * (size_t)nso, 1.0, &dvec_->pointer()[pstart], 1, Dt_->pointer()[0], 1,
                       stripes[j_stripe][0], nso * (size_t)nso);
            }
            if (k_stripe >= 0) stripe_mats[k_stripe]->zero();
            if (w_stripe >= 0) stripe_mats[w_stripe]->zero();
            for (const auto& trans : transforms) {
                double** Cp = trans.Cp;
                const size_t nmo = trans.nmo;
                const size_t nmo2 = nmo * nmo;

                // > Stripe < //
                double* Ap = stripes_->rows(trans.unit, trans.entry, pstart, np, Aijp[0]);

                // > (A|ij) C_mi -> (A|mj) < //
#pragma omp parallel for
                for (int P = 0; P < np; P++) {
                    C_DGEMM('N', 'N', nso, nmo, nmo, 1.0, Cp[0], nmo, &Ap[P * nmo2], nmo, 0.0, Amip[P], na_max);
                }

                // > (A|mj) C_nj -> (A|mn), then added with the stream's factor < //
                C_DGEMM('N', 'T', np * (size_t)nso, nso, nmo, 1.0, Amip[0], na_max, Cp[0], nmo, 0.0, Tmnp[0], nso);
                C_DAXPY(np * nso * (size_t)nso, trans.factor, Tmnp[0], 1, trans.out[0], 1);
            }
        }
        // > Integrals < //
        timer_on("JKGrad: Amnx integrals");
        int nthread_df = df_ints_num_threads_;
#pragma omp parallel for schedule(dynamic) num_threads(nthread_df)
        for (long int PMN = 0L; PMN < static_cast<long>(NP) * npairs; PMN++) {
            int thread = 0;
#ifdef _OPENMP
            thread = omp_get_thread_num();
#endif

            int P = PMN / npairs + Pstart;
            int MN = PMN % npairs;
            int M = shell_pairs[MN].first;
            int N = shell_pairs[MN].second;

            eri[thread]->compute_shell_deriv1(P, 0, M, N);

            int nP = auxiliary_->shell(P).nfunction();
            int aP = auxiliary_->shell(P).ncenter();
            int oP = auxiliary_->shell(P).function_index() - pstart;

            int nM = primary_->shell(M).nfunction();
            int aM = primary_->shell(M).ncenter();
            int oM = primary_->shell(M).function_index();

            int nN = primary_->shell(N).nfunction();
            int aN = primary_->shell(N).ncenter();
            int oN = primary_->shell(N).function_index();

            const double perm = (M == N ? 1.0 : 2.0);

            // (A|pq)^x against every regular entry, then (A|w|pq)^x against
            // the erf entries.
            const auto& buffers = eri[thread]->buffers();
            for (const auto& en : entries) {
                if (en.omega) continue;
                contract(buffers, stripes[en.stripe], oP, nP, oM, nM, oN, nN, perm * en.scale, tp[thread][en.out],
                         aP, aM, aN);
            }
            if (any_omega) {
                omega_eri[thread]->compute_shell_deriv1(P, 0, M, N);
                const auto& wbuffers = omega_eri[thread]->buffers();
                for (const auto& en : entries) {
                    if (!en.omega) continue;
                    contract(wbuffers, stripes[en.stripe], oP, nP, oM, nM, oN, nN, perm * en.scale,
                             tp[thread][en.out], aP, aM, aN);
                }
            }
        }
        timer_off("JKGrad: Amnx integrals");
    }

    // => Temporary Gradient Reduction <= //

    for (int t = 0; t < df_ints_num_threads_; t++)
        for (int o = 0; o < n_outputs; o++)
            slot_gradients_[outputs[o].first].at(outputs[o].second)->add(temps[t][o]);
}

void DFJKGrad::compute_hessian() {
    // clang-format off
    /*
     * If we define Minv as the inverse metric matrix, and use the identity
     *
     *    d Minv          d M
     *    ------ = -Minv ----- Minv
     *      dx             dx
     *
     * then we get
     *
     *    d (mn|A) Minv[A][B] (B|rs)           x                                          x
     *    -------------------------- = 2 (mn|A)  Minv[A][B] (B|rs)  -  (mn|A) Minv[A][B] M[B][C] Minv[C][D] (D|rs)
     *                dx
     *
     * whose 2 terms we call term1 and term2, respectively.  Indices {m,n,r,s} refer to AOs,
     * while {A,B,C,D...} are aux basis indices.  The superscripts are just a shorthand for derivatives.  Expanding to get second derivatives, we have
     *
     *    d term1           xy                               x             y                                    x                 y
     *    ------- = 2 (mn|A)   Minv[A][B] (B|rs)  -  2 (mn|A)  Minv[A][B] M[B][C] Minv[C][D] (D|rs)  +  2 (mn|A) Minv[A][B] (B|rs)
     *       dy
     *
     *    d term2            y             x                                                 y                  x                                                 xy
     *    ------- = -2 (mn|A)  Minv[A][B] M[B][C] Minv[C][D] (D|rs)  +  2 (mn|A) Minv[A][B] M[B][C] Minv[C][D] M[D][E] Minv[E][F] (F|rs)  -  2 (mn|A) Minv[A][B] M[B][C] Minv[C][D] (D|rs)
     *       dy
     *
     * Note that the second term from term1 and the first from term2 are the same, leaving us with 5 terms to implement below.
     */
     // clang-format on

    if (family_) throw PSIEXCEPTION("DFJKGrad::compute_hessian: the window family is gradient-only");

    // => Set up hessians <= //
    int natom = primary_->molecule()->natom();
    hessians_.clear();
    double** JHessp = nullptr;
    double** KHessp = nullptr;
    if (do_J_) {
        hessians_["Coulomb"] = std::make_shared<Matrix>("Coulomb Hessian", 3 * natom, 3 * natom);
        JHessp = hessians_["Coulomb"]->pointer();
    }
    if (do_K_) {
        hessians_["Exchange"] = std::make_shared<Matrix>("Exchange Hessian", 3 * natom, 3 * natom);
        KHessp = hessians_["Exchange"]->pointer();
    }
    if (do_wK_) {
        hessians_["Exchange,LR"] = std::make_shared<Matrix>("Exchange,LR Hessian", 3 * natom, 3 * natom);
    }

    bool same_ab = (Ca_ == Cb_) ? true : false;

    std::shared_ptr<Molecule> mol = primary_->molecule();

    int np = auxiliary_->nbf();
    int nso = primary_->nbf();
    int nauxshell = auxiliary_->nshell();
    int nshell = primary_->nshell();
    int natoms = mol->natom();

    double** Dtp = Dt_->pointer();
    double** Cap = Ca_->pointer();
    double** Cbp = Cb_->pointer();

    int na = Ca_->colspi()[0];
    int nb = Cb_->colspi()[0];
    auto metric = std::make_shared<FittingMetric>(auxiliary_, true);
    metric->form_full_eig_inverse(condition_);
    SharedMatrix PQ = metric->get_metric();
    double** PQp = PQ->pointer();

    auto c = std::make_shared<Vector>("c[A] = (mn|A) D[m][n]", np);
    double *cp = c->pointer();
    auto dc = std::make_shared<Matrix>("dc[x][A] = (mn|A)^x D[m][n]",  3*natoms, np);
    double **dcp = dc->pointer();

    // Exchange (K) intermediates. These dominate the Hessian's memory
    // (each is 3*natom * naux * nocc^2 doubles) and Matrix zeroes its storage
    // on construction, so allocating them touches the pages. Only build them
    // when exact exchange is actually present (pure functionals leave do_K_
    // false), and only build the beta copies when the orbitals differ --
    // otherwise a pure meta-GGA Hessian pointlessly reserves several GB and
    // can drive the process into swap. Their uses below are already guarded by
    // do_K_ / same_ab, so the pointers stay null when unused.
    SharedMatrix dAa_ij, dAb_ij;
    double **dAa_ijp = nullptr, **dAb_ijp = nullptr;
    if (do_K_) {
        dAa_ij = std::make_shared<Matrix>("dAij[x][A,i,j] = (mn|A)^x C[m][i] C[n][j]",  3*natoms, np*na*na);
        dAa_ijp = dAa_ij->pointer();
        if (!same_ab) {
            dAb_ij = std::make_shared<Matrix>("dAij[x][A,i,j] = (mn|A)^x C[m][i] C[n][j]",  3*natoms, np*nb*nb);
            dAb_ijp = dAb_ij->pointer();
        }
    }

    auto d = std::make_shared<Vector>("d[A] = Minv[A][B] C[B]", np);
    double *dp = d->pointer();
    auto dd = std::make_shared<Matrix>("dd[x][B] = dc[x][A] Minv[A][B]", 3*natoms, np);
    double **ddp = dd->pointer();
    auto de = std::make_shared<Matrix>("de[x][A] = (A|B)^x d[B] ", 3*natoms, np);
    double **dep = de->pointer();
    SharedMatrix dea_ij, deb_ij;
    double **dea_ijp = nullptr, **deb_ijp = nullptr;
    if (do_K_) {
        dea_ij = std::make_shared<Matrix>("deij[x][A,i,j] = (A|B)^x Bij[B,i,j]", 3*natoms, np*na*na);
        dea_ijp = dea_ij->pointer();
        if (!same_ab) {
            deb_ij = std::make_shared<Matrix>("deij[x][A,i,j] = (A|B)^x Bij[B,i,j]", 3*natoms, np*nb*nb);
            deb_ijp = deb_ij->pointer();
        }
    }

    // Build some integral factories
    auto Pmnfactory = std::make_shared<IntegralFactory>(auxiliary_, BasisSet::zero_ao_basis_set(), primary_, primary_);
    auto PQfactory = std::make_shared<IntegralFactory>(auxiliary_, BasisSet::zero_ao_basis_set(), auxiliary_,
                                                       BasisSet::zero_ao_basis_set());
    // Per-thread integral engines (the deriv-2 object also serves the deriv0/1
    // calls). Mirrors DFJKGrad::compute_gradient so the shell loops below can
    // be threaded over the auxiliary index.
    int nthread = df_ints_num_threads_;
    std::vector<std::shared_ptr<TwoBodyAOInt>> Pmnints(nthread), PQints(nthread);
    Pmnints[0] = std::shared_ptr<TwoBodyAOInt>(Pmnfactory->eri(2));
    PQints[0] = std::shared_ptr<TwoBodyAOInt>(PQfactory->eri(2));
    for (int t = 1; t < nthread; t++) {
        Pmnints[t] = std::shared_ptr<TwoBodyAOInt>(Pmnints[0]->clone());
        PQints[t] = std::shared_ptr<TwoBodyAOInt>(PQints[0]->clone());
    }
    auto Amn = std::make_shared<Matrix>("(A|mn)", np, nso*nso);
    auto Aa_mi = std::make_shared<Matrix>("(A|mi)", np, nso*na);
    auto Aa_ij = std::make_shared<Matrix>("(A|ij)", np, na*na);
    auto Ba_ij = std::make_shared<Matrix>("Minv[B][A] (A|ij)", np, na*na);
    auto Ba_im = std::make_shared<Matrix>("Minv[B][A] (A|im)", np, nso*na);
    auto Ba_mn = std::make_shared<Matrix>("Minv[B][A] (A|mn)", np, nso*nso);
    auto Da_PQ = std::make_shared<Matrix>("B(P|ij) B(Q|ij)", np, np);
    double **Amnp = Amn->pointer();
    double **Aa_mip = Aa_mi->pointer();
    double **Aa_ijp = Aa_ij->pointer();
    double **Ba_ijp = Ba_ij->pointer();
    double **Ba_imp = Ba_im->pointer();
    double **Ba_mnp = Ba_mn->pointer();
    double **Da_PQp = Da_PQ->pointer();

    auto Ab_mi = std::make_shared<Matrix>("(A|mi)", np, nso*nb);
    auto Ab_ij = std::make_shared<Matrix>("(A|ij)", np, nb*nb);
    auto Bb_ij = std::make_shared<Matrix>("Minv[B][A] (A|ij)", np, nb*nb);
    auto Bb_im = std::make_shared<Matrix>("Minv[B][A] (A|im)", np, nso*nb);
    auto Bb_mn = std::make_shared<Matrix>("Minv[B][A] (A|mn)", np, nso*nso);
    auto Db_PQ = std::make_shared<Matrix>("B(P|ij) B(Q|ij)", np, np);
    double **Ab_mip = Ab_mi->pointer();
    double **Ab_ijp = Ab_ij->pointer();
    double **Bb_ijp = Bb_ij->pointer();
    double **Bb_imp = Bb_im->pointer();
    double **Bb_mnp = Bb_mn->pointer();
    double **Db_PQp = Db_PQ->pointer();

#pragma omp parallel for schedule(dynamic) num_threads(nthread)
    for (int P = 0; P < nauxshell; ++P) {
        int thread = 0;
#ifdef _OPENMP
        thread = omp_get_thread_num();
#endif
        int nP = auxiliary_->shell(P).nfunction();
        int oP = auxiliary_->shell(P).function_index();
        for (int M = 0; M < nshell; ++M) {
            int nM = primary_->shell(M).nfunction();
            int oM = primary_->shell(M).function_index();
            for (int N = 0; N < nshell; ++N) {
                int nN = primary_->shell(N).nfunction();
                int oN = primary_->shell(N).function_index();

                Pmnints[thread]->compute_shell(P, 0, M, N);
                const double* buffer = Pmnints[thread]->buffer();

                for (int p = oP; p < oP+nP; p++) {
                    for (int m = oM; m < oM+nM; m++) {
                        for (int n = oN; n < oN+nN; n++) {
                            Amnp[p][m*nso+n] = (*buffer++);
                        }
                    }
                }
            }
        }
    }
    // First alpha
    // (A|mj) = (A|mn) C[n][j]
    C_DGEMM('N','N',np*(size_t)nso,na,nso,1.0,Amnp[0],nso,Cap[0],na,0.0,Aa_mip[0],na);
    // (A|ij) = (A|mj) C[m][i]
    #pragma omp parallel for
    for (int p = 0; p < np; p++) {
        C_DGEMM('T','N',na,na,nso,1.0,Aa_mip[p],na,Cap[0],na,0.0,&Aa_ijp[0][p * (size_t) na * na],na);
    }
    // Beta
    if (!same_ab){
        // (A|mj) = (A|mn) C[n][j]
        C_DGEMM('N','N',np*(size_t)nso,nb,nso,1.0,Amnp[0],nso,Cbp[0],nb,0.0,Ab_mip[0],nb);
        // (A|ij) = (A|mj) C[m][i]
        #pragma omp parallel for
        for (int p = 0; p < np; p++) {
            C_DGEMM('T','N',nb,nb,nso,1.0,Ab_mip[p],nb,Cbp[0],nb,0.0,&Ab_ijp[0][p * (size_t) nb * nb],nb);
        }
    }
    // c[A] = (A|mn) D[m][n]
    C_DGEMV('N', np, nso*(size_t)nso, 1.0, Amnp[0], nso*(size_t)nso, Dtp[0], 1, 0.0, cp, 1);
    // (A|mj) = (A|mn) C[n][j]
    C_DGEMM('N','N',np*(size_t)nso,na,nso,1.0,Amnp[0],nso,Cap[0],na,0.0,Aa_mip[0],na);
    // (A|ij) = (A|mj) C[m][i]
    #pragma omp parallel for
    for (int p = 0; p < np; p++) {
        C_DGEMM('T','N',na,na,nso,1.0,Aa_mip[p],na,Cap[0],na,0.0,&Aa_ijp[0][p * (size_t) na * na],na);
    }

    // d[A] = Minv[A][B] c[B]
    C_DGEMV('n', np, np, 1.0, PQp[0], np, cp, 1, 0.0, dp, 1);

    // Alpha
    // B[B][i,j] = Minv[A][B] (A|ij)
    C_DGEMM('n','n', np, na*na, np, 1.0, PQp[0], np, Aa_ijp[0], na*na, 0.0, Ba_ijp[0], na*na);
    // B[B][i,n] = B[B][i,j] C[n][j]
    C_DGEMM('N', 'T', np*(size_t)na, nso, na, 1.0, Ba_ijp[0], na, Cap[0], na, 0.0, Ba_imp[0], nso);
    // B[B][m,n] = C[m][i] B[B][i,n]
    #pragma omp parallel for
    for (int p = 0; p < np; p++) {
        C_DGEMM('n', 'n', nso, nso, na, 1.0, Cap[0], na, Ba_imp[p], nso, 0.0, Ba_mnp[p], nso);
    }
    // D[A][B] = B[A][ij] B[B][ij]
    C_DGEMM('n','t', np, np, na*na, 1.0, Ba_ijp[0], na*na, Ba_ijp[0], na*na, 0.0, Da_PQp[0], np);

    // Beta
    if(!same_ab){
        // B[B][i,j] = Minv[A][B] (A|ij)
        C_DGEMM('n','n', np, nb*nb, np, 1.0, PQp[0], np, Ab_ijp[0], nb*nb, 0.0, Bb_ijp[0], nb*nb);
        // B[B][i,n] = B[B][i,j] C[n][j]
        C_DGEMM('N', 'T', np*(size_t)nb, nso, nb, 1.0, Bb_ijp[0], nb, Cbp[0], nb, 0.0, Bb_imp[0], nso);
        // B[B][m,n] = C[m][i] B[B][i,n]
        #pragma omp parallel for
        for (int p = 0; p < np; p++) {
            C_DGEMM('n', 'n', nso, nso, nb, 1.0, Cbp[0], nb, Bb_imp[p], nso, 0.0, Bb_mnp[p], nso);
        }
        // D[A][B] = B[A][ij] B[B][ij]
        C_DGEMM('n','t', np, np, nb*nb, 1.0, Bb_ijp[0], nb*nb, Bb_ijp[0], nb*nb, 0.0, Db_PQp[0], np);
    }

    int maxp = auxiliary_->max_function_per_shell();
    int maxm = primary_->max_function_per_shell();
    // Per-thread scratch for the K intermediates below.
    std::vector<std::shared_ptr<Matrix>> Ta_vec(nthread), Tb_vec(nthread);
    for (int t = 0; t < nthread; t++) {
        Ta_vec[t] = std::make_shared<Matrix>("Ta", maxp, maxm*na);
        Tb_vec[t] = std::make_shared<Matrix>("Tb", maxp, maxm*nb);
    }

#pragma omp parallel for schedule(dynamic) num_threads(nthread)
    for (int P = 0; P < nauxshell; ++P) {
        int thread = 0;
#ifdef _OPENMP
        thread = omp_get_thread_num();
#endif
        double **Tap = Ta_vec[thread]->pointer();
        double **Tbp = Tb_vec[thread]->pointer();
        int nP = auxiliary_->shell(P).nfunction();
        int oP = auxiliary_->shell(P).function_index();
        int Pcenter = auxiliary_->shell(P).ncenter();
        int Px = 3 * Pcenter + 0;
        int Py = 3 * Pcenter + 1;
        int Pz = 3 * Pcenter + 2;
        for (int M = 0; M < nshell; ++M) {
            int nM = primary_->shell(M).nfunction();
            int oM = primary_->shell(M).function_index();
            int Mcenter = primary_->shell(M).ncenter();
            int mx = 3 * Mcenter + 0;
            int my = 3 * Mcenter + 1;
            int mz = 3 * Mcenter + 2;
            for (int N = 0; N < nshell; ++N) {
                int nN = primary_->shell(N).nfunction();
                int oN = primary_->shell(N).function_index();
                int Ncenter = primary_->shell(N).ncenter();
                int nx = 3 * Ncenter + 0;
                int ny = 3 * Ncenter + 1;
                int nz = 3 * Ncenter + 2;

                Pmnints[thread]->compute_shell_deriv1(P, 0, M, N);
                const auto& buffers = Pmnints[thread]->buffers();
                const double* PxBuf = buffers[0];
                const double* PyBuf = buffers[1];
                const double* PzBuf = buffers[2];
                const double* mxBuf = buffers[3];
                const double* myBuf = buffers[4];
                const double* mzBuf = buffers[5];
                const double* nxBuf = buffers[6];
                const double* nyBuf = buffers[7];
                const double* nzBuf = buffers[8];

                size_t delta = 0L;
                // Terms for J intermediates
                // dc[x][A] = D[m][n] (A|mn)^x
                for (int p = oP; p < oP + nP; p++) {
                    for (int m = oM; m < oM + nM; m++) {
                        for (int n = oN; n < oN + nN; n++) {
                            double Cpmn = Dtp[m][n];
                            dcp[Px][p] += Cpmn * PxBuf[delta];
                            dcp[Py][p] += Cpmn * PyBuf[delta];
                            dcp[Pz][p] += Cpmn * PzBuf[delta];
                            dcp[mx][p] += Cpmn * mxBuf[delta];
                            dcp[my][p] += Cpmn * myBuf[delta];
                            dcp[mz][p] += Cpmn * mzBuf[delta];
                            dcp[nx][p] += Cpmn * nxBuf[delta];
                            dcp[ny][p] += Cpmn * nyBuf[delta];
                            dcp[nz][p] += Cpmn * nzBuf[delta];
                            ++delta;
                        }
                    }
                }
                // Terms for K intermediates
                // dAij[x][p,i,j] <- (p|mn)^x C[m][i] C[n][j]
                //
                // implemented as
                //
                // T[p][m,j] <- (p|mn) C[n][j]
                // dAij[x][p,i,j] <- C[m][i] T[p][m,j]
                if(do_K_) {
                    // Alpha
                    C_DGEMM('n', 'n', nP*nM, na, nN, 1.0, const_cast<double*>(PxBuf), nN, Cap[oN], na, 0.0, Tap[0], na);
#pragma omp parallel for
                    for(int p = 0; p < nP; ++p)
                        C_DGEMM('t', 'n', na, na, nM, 1.0, Cap[oM], na, Tap[0]+p*(nM*na), na, 1.0, &dAa_ijp[Px][(p+oP)*na*na], na);
                    C_DGEMM('n', 'n', nP*nM, na, nN, 1.0, const_cast<double*>(PyBuf), nN, Cap[oN], na, 0.0, Tap[0], na);
#pragma omp parallel for
                    for(int p = 0; p < nP; ++p)
                        C_DGEMM('t', 'n', na, na, nM, 1.0, Cap[oM], na, Tap[0]+p*(nM*na), na, 1.0, &dAa_ijp[Py][(p+oP)*na*na], na);
                    C_DGEMM('n', 'n', nP*nM, na, nN, 1.0, const_cast<double*>(PzBuf), nN, Cap[oN], na, 0.0, Tap[0], na);
#pragma omp parallel for
                    for(int p = 0; p < nP; ++p)
                        C_DGEMM('t', 'n', na, na, nM, 1.0, Cap[oM], na, Tap[0]+p*(nM*na), na, 1.0, &dAa_ijp[Pz][(p+oP)*na*na], na);
                    C_DGEMM('n', 'n', nP*nM, na, nN, 1.0, const_cast<double*>(mxBuf), nN, Cap[oN], na, 0.0, Tap[0], na);
#pragma omp parallel for
                    for(int p = 0; p < nP; ++p)
                        C_DGEMM('t', 'n', na, na, nM, 1.0, Cap[oM], na, Tap[0]+p*(nM*na), na, 1.0, &dAa_ijp[mx][(p+oP)*na*na], na);
                    C_DGEMM('n', 'n', nP*nM, na, nN, 1.0, const_cast<double*>(myBuf), nN, Cap[oN], na, 0.0, Tap[0], na);
#pragma omp parallel for
                    for(int p = 0; p < nP; ++p)
                        C_DGEMM('t', 'n', na, na, nM, 1.0, Cap[oM], na, Tap[0]+p*(nM*na), na, 1.0, &dAa_ijp[my][(p+oP)*na*na], na);
                    C_DGEMM('n', 'n', nP*nM, na, nN, 1.0, const_cast<double*>(mzBuf), nN, Cap[oN], na, 0.0, Tap[0], na);
#pragma omp parallel for
                    for(int p = 0; p < nP; ++p)
                        C_DGEMM('t', 'n', na, na, nM, 1.0, Cap[oM], na, Tap[0]+p*(nM*na), na, 1.0, &dAa_ijp[mz][(p+oP)*na*na], na);
                    C_DGEMM('n', 'n', nP*nM, na, nN, 1.0, const_cast<double*>(nxBuf), nN, Cap[oN], na, 0.0, Tap[0], na);
#pragma omp parallel for
                    for(int p = 0; p < nP; ++p)
                        C_DGEMM('t', 'n', na, na, nM, 1.0, Cap[oM], na, Tap[0]+p*(nM*na), na, 1.0, &dAa_ijp[nx][(p+oP)*na*na], na);
                    C_DGEMM('n', 'n', nP*nM, na, nN, 1.0, const_cast<double*>(nyBuf), nN, Cap[oN], na, 0.0, Tap[0], na);
#pragma omp parallel for
                    for(int p = 0; p < nP; ++p)
                        C_DGEMM('t', 'n', na, na, nM, 1.0, Cap[oM], na, Tap[0]+p*(nM*na), na, 1.0, &dAa_ijp[ny][(p+oP)*na*na], na);
                    C_DGEMM('n', 'n', nP*nM, na, nN, 1.0, const_cast<double*>(nzBuf), nN, Cap[oN], na, 0.0, Tap[0], na);
#pragma omp parallel for
                    for(int p = 0; p < nP; ++p)
                        C_DGEMM('t', 'n', na, na, nM, 1.0, Cap[oM], na, Tap[0]+p*(nM*na), na, 1.0, &dAa_ijp[nz][(p+oP)*na*na], na);

                    // Beta
                    if (!same_ab){
                        C_DGEMM('n', 'n', nP*nM, nb, nN, 1.0, const_cast<double*>(PxBuf), nN, Cbp[oN], nb, 0.0, Tbp[0], nb);
#pragma omp parallel for
                        for(int p = 0; p < nP; ++p)
                            C_DGEMM('t', 'n', nb, nb, nM, 1.0, Cbp[oM], nb, Tbp[0]+p*(nM*nb), nb, 1.0, &dAb_ijp[Px][(p+oP)*nb*nb], nb);
                        C_DGEMM('n', 'n', nP*nM, nb, nN, 1.0, const_cast<double*>(PyBuf), nN, Cbp[oN], nb, 0.0, Tbp[0], nb);
#pragma omp parallel for
                        for(int p = 0; p < nP; ++p)
                            C_DGEMM('t', 'n', nb, nb, nM, 1.0, Cbp[oM], nb, Tbp[0]+p*(nM*nb), nb, 1.0, &dAb_ijp[Py][(p+oP)*nb*nb], nb);
                        C_DGEMM('n', 'n', nP*nM, nb, nN, 1.0, const_cast<double*>(PzBuf), nN, Cbp[oN], nb, 0.0, Tbp[0], nb);
#pragma omp parallel for
                        for(int p = 0; p < nP; ++p)
                            C_DGEMM('t', 'n', nb, nb, nM, 1.0, Cbp[oM], nb, Tbp[0]+p*(nM*nb), nb, 1.0, &dAb_ijp[Pz][(p+oP)*nb*nb], nb);
                        C_DGEMM('n', 'n', nP*nM, nb, nN, 1.0, const_cast<double*>(mxBuf), nN, Cbp[oN], nb, 0.0, Tbp[0], nb);
#pragma omp parallel for
                        for(int p = 0; p < nP; ++p)
                            C_DGEMM('t', 'n', nb, nb, nM, 1.0, Cbp[oM], nb, Tbp[0]+p*(nM*nb), nb, 1.0, &dAb_ijp[mx][(p+oP)*nb*nb], nb);
                        C_DGEMM('n', 'n', nP*nM, nb, nN, 1.0, const_cast<double*>(myBuf), nN, Cbp[oN], nb, 0.0, Tbp[0], nb);
#pragma omp parallel for
                        for(int p = 0; p < nP; ++p)
                            C_DGEMM('t', 'n', nb, nb, nM, 1.0, Cbp[oM], nb, Tbp[0]+p*(nM*nb), nb, 1.0, &dAb_ijp[my][(p+oP)*nb*nb], nb);
                        C_DGEMM('n', 'n', nP*nM, nb, nN, 1.0, const_cast<double*>(mzBuf), nN, Cbp[oN], nb, 0.0, Tbp[0], nb);
#pragma omp parallel for
                        for(int p = 0; p < nP; ++p)
                            C_DGEMM('t', 'n', nb, nb, nM, 1.0, Cbp[oM], nb, Tbp[0]+p*(nM*nb), nb, 1.0, &dAb_ijp[mz][(p+oP)*nb*nb], nb);
                        C_DGEMM('n', 'n', nP*nM, nb, nN, 1.0, const_cast<double*>(nxBuf), nN, Cbp[oN], nb, 0.0, Tbp[0], nb);
#pragma omp parallel for
                        for(int p = 0; p < nP; ++p)
                            C_DGEMM('t', 'n', nb, nb, nM, 1.0, Cbp[oM], nb, Tbp[0]+p*(nM*nb), nb, 1.0, &dAb_ijp[nx][(p+oP)*nb*nb], nb);
                        C_DGEMM('n', 'n', nP*nM, nb, nN, 1.0, const_cast<double*>(nyBuf), nN, Cbp[oN], nb, 0.0, Tbp[0], nb);
#pragma omp parallel for
                        for(int p = 0; p < nP; ++p)
                            C_DGEMM('t', 'n', nb, nb, nM, 1.0, Cbp[oM], nb, Tbp[0]+p*(nM*nb), nb, 1.0, &dAb_ijp[ny][(p+oP)*nb*nb], nb);
                        C_DGEMM('n', 'n', nP*nM, nb, nN, 1.0, const_cast<double*>(nzBuf), nN, Cbp[oN], nb, 0.0, Tbp[0], nb);
#pragma omp parallel for
                        for(int p = 0; p < nP; ++p)
                            C_DGEMM('t', 'n', nb, nb, nM, 1.0, Cbp[oM], nb, Tbp[0]+p*(nM*nb), nb, 1.0, &dAb_ijp[nz][(p+oP)*nb*nb], nb);
                    }
                }
            }
        }
    }

    // dd[x][A] = dc[x][B] Minv[B][A]
    C_DGEMM('N', 'N', 3 * natoms, np, np, 1.0, dcp[0], np, PQp[0], np, 0.0, ddp[0], np);

#pragma omp parallel for schedule(dynamic) num_threads(nthread)
    for (int P = 0; P < nauxshell; ++P) {
        int thread = 0;
#ifdef _OPENMP
        thread = omp_get_thread_num();
#endif
        int nP = auxiliary_->shell(P).nfunction();
        int oP = auxiliary_->shell(P).function_index();
        int Pcenter = auxiliary_->shell(P).ncenter();
        int Px = 3 * Pcenter + 0;
        int Py = 3 * Pcenter + 1;
        int Pz = 3 * Pcenter + 2;
        for (int Q = 0; Q < nauxshell; ++Q) {
            int nQ = auxiliary_->shell(Q).nfunction();
            int oQ = auxiliary_->shell(Q).function_index();
            int Qcenter = auxiliary_->shell(Q).ncenter();
            int Qx = 3 * Qcenter + 0;
            int Qy = 3 * Qcenter + 1;
            int Qz = 3 * Qcenter + 2;

            PQints[thread]->compute_shell_deriv1(P, 0, Q, 0);
            const auto& buffers = PQints[thread]->buffers();
            const double* Pxbuf = buffers[0];
            const double* Pybuf = buffers[1];
            const double* Pzbuf = buffers[2];
            const double* Qxbuf = buffers[3];
            const double* Qybuf = buffers[4];
            const double* Qzbuf = buffers[5];

            size_t delta = 0L;
            // J term intermediates
            // de[x][A] = (A|B)^x d[B]
            for (int p = oP; p < oP + nP; p++) {
                for (int q = oQ; q < oQ + nQ; q++) {
                    double dq = dp[q];
                    dep[Px][p] += dq * Pxbuf[delta];
                    dep[Py][p] += dq * Pybuf[delta];
                    dep[Pz][p] += dq * Pzbuf[delta];
                    dep[Qx][p] += dq * Qxbuf[delta];
                    dep[Qy][p] += dq * Qybuf[delta];
                    dep[Qz][p] += dq * Qzbuf[delta];
                    ++delta;
                }
            }
            // K term intermediates
            // deij[x][A,i,j] <- (A|B)^x Bij[B,i,j]
            if(do_K_){
                C_DGEMM('n', 'n', nP, na*na, nQ, 1.0, const_cast<double*>(Pxbuf), nQ, Ba_ijp[oQ], na*na, 1.0, &dea_ijp[Px][oP*na*na], na*na);
                C_DGEMM('n', 'n', nP, na*na, nQ, 1.0, const_cast<double*>(Pybuf), nQ, Ba_ijp[oQ], na*na, 1.0, &dea_ijp[Py][oP*na*na], na*na);
                C_DGEMM('n', 'n', nP, na*na, nQ, 1.0, const_cast<double*>(Pzbuf), nQ, Ba_ijp[oQ], na*na, 1.0, &dea_ijp[Pz][oP*na*na], na*na);
                C_DGEMM('n', 'n', nP, na*na, nQ, 1.0, const_cast<double*>(Qxbuf), nQ, Ba_ijp[oQ], na*na, 1.0, &dea_ijp[Qx][oP*na*na], na*na);
                C_DGEMM('n', 'n', nP, na*na, nQ, 1.0, const_cast<double*>(Qybuf), nQ, Ba_ijp[oQ], na*na, 1.0, &dea_ijp[Qy][oP*na*na], na*na);
                C_DGEMM('n', 'n', nP, na*na, nQ, 1.0, const_cast<double*>(Qzbuf), nQ, Ba_ijp[oQ], na*na, 1.0, &dea_ijp[Qz][oP*na*na], na*na);

                if (!same_ab){
                    C_DGEMM('n', 'n', nP, nb*nb, nQ, 1.0, const_cast<double*>(Pxbuf), nQ, Bb_ijp[oQ], nb*nb, 1.0, &deb_ijp[Px][oP*nb*nb], nb*nb);
                    C_DGEMM('n', 'n', nP, nb*nb, nQ, 1.0, const_cast<double*>(Pybuf), nQ, Bb_ijp[oQ], nb*nb, 1.0, &deb_ijp[Py][oP*nb*nb], nb*nb);
                    C_DGEMM('n', 'n', nP, nb*nb, nQ, 1.0, const_cast<double*>(Pzbuf), nQ, Bb_ijp[oQ], nb*nb, 1.0, &deb_ijp[Pz][oP*nb*nb], nb*nb);
                    C_DGEMM('n', 'n', nP, nb*nb, nQ, 1.0, const_cast<double*>(Qxbuf), nQ, Bb_ijp[oQ], nb*nb, 1.0, &deb_ijp[Qx][oP*nb*nb], nb*nb);
                    C_DGEMM('n', 'n', nP, nb*nb, nQ, 1.0, const_cast<double*>(Qybuf), nQ, Bb_ijp[oQ], nb*nb, 1.0, &deb_ijp[Qy][oP*nb*nb], nb*nb);
                    C_DGEMM('n', 'n', nP, nb*nb, nQ, 1.0, const_cast<double*>(Qzbuf), nQ, Bb_ijp[oQ], nb*nb, 1.0, &deb_ijp[Qz][oP*nb*nb], nb*nb);
                }
            }
        }
    }

    // Per-thread Hessian accumulators for the two second-derivative integral
    // loops below (loops write to the shared J/K Hessian, indexed by atom
    // coordinate pairs, so they cannot be partitioned by the auxiliary index).
    // Reduced into hessians_ after the second loop, before the serial tail.
    std::vector<std::shared_ptr<Matrix>> JHess_local(nthread), KHess_local(nthread);
    for (int t = 0; t < nthread; t++) {
        JHess_local[t] = std::make_shared<Matrix>("JHess local", 3 * natom, 3 * natom);
        KHess_local[t] = std::make_shared<Matrix>("KHess local", 3 * natom, 3 * natom);
    }

#pragma omp parallel for schedule(dynamic) num_threads(nthread)
    for (int P = 0; P < nauxshell; ++P) {
        int thread = 0;
#ifdef _OPENMP
        thread = omp_get_thread_num();
#endif
        double** JHessp = JHess_local[thread]->pointer();
        double** KHessp = KHess_local[thread]->pointer();
        int nP = auxiliary_->shell(P).nfunction();
        int oP = auxiliary_->shell(P).function_index();
        int Pcenter = auxiliary_->shell(P).ncenter();
        int Px = 3 * Pcenter + 0;
        int Py = 3 * Pcenter + 1;
        int Pz = 3 * Pcenter + 2;
        for (int M = 0; M < nshell; ++M) {
            int nM = primary_->shell(M).nfunction();
            int oM = primary_->shell(M).function_index();
            int Mcenter = primary_->shell(M).ncenter();
            int mx = 3 * Mcenter + 0;
            int my = 3 * Mcenter + 1;
            int mz = 3 * Mcenter + 2;
            for (int N = 0; N < nshell; ++N) {
                int nN = primary_->shell(N).nfunction();
                int oN = primary_->shell(N).function_index();
                int Ncenter = primary_->shell(N).ncenter();
                int nx = 3 * Ncenter + 0;
                int ny = 3 * Ncenter + 1;
                int nz = 3 * Ncenter + 2;

                Pmnints[thread]->compute_shell_deriv2(P, 0, M, N);
                const auto& buffers = Pmnints[thread]->buffers();
                const double* PxPxBuf = buffers[0];
                const double* PxPyBuf = buffers[1];
                const double* PxPzBuf = buffers[2];
                const double* PxmxBuf = buffers[3];
                const double* PxmyBuf = buffers[4];
                const double* PxmzBuf = buffers[5];
                const double* PxnxBuf = buffers[6];
                const double* PxnyBuf = buffers[7];
                const double* PxnzBuf = buffers[8];
                const double* PyPyBuf = buffers[9];
                const double* PyPzBuf = buffers[10];
                const double* PymxBuf = buffers[11];
                const double* PymyBuf = buffers[12];
                const double* PymzBuf = buffers[13];
                const double* PynxBuf = buffers[14];
                const double* PynyBuf = buffers[15];
                const double* PynzBuf = buffers[16];
                const double* PzPzBuf = buffers[17];
                const double* PzmxBuf = buffers[18];
                const double* PzmyBuf = buffers[19];
                const double* PzmzBuf = buffers[20];
                const double* PznxBuf = buffers[21];
                const double* PznyBuf = buffers[22];
                const double* PznzBuf = buffers[23];
                const double* mxmxBuf = buffers[24];
                const double* mxmyBuf = buffers[25];
                const double* mxmzBuf = buffers[26];
                const double* mxnxBuf = buffers[27];
                const double* mxnyBuf = buffers[28];
                const double* mxnzBuf = buffers[29];
                const double* mymyBuf = buffers[30];
                const double* mymzBuf = buffers[31];
                const double* mynxBuf = buffers[32];
                const double* mynyBuf = buffers[33];
                const double* mynzBuf = buffers[34];
                const double* mzmzBuf = buffers[35];
                const double* mznxBuf = buffers[36];
                const double* mznyBuf = buffers[37];
                const double* mznzBuf = buffers[38];
                const double* nxnxBuf = buffers[39];
                const double* nxnyBuf = buffers[40];
                const double* nxnzBuf = buffers[41];
                const double* nynyBuf = buffers[42];
                const double* nynzBuf = buffers[43];
                const double* nznzBuf = buffers[44];

                double Pmscale = Pcenter == Mcenter ? 2.0 : 1.0;
                double Pnscale = Pcenter == Ncenter ? 2.0 : 1.0;
                double mnscale = Mcenter == Ncenter ? 2.0 : 1.0;

                double PxPx = 0.0, PxPy = 0.0, PxPz = 0.0, PyPy = 0.0, PyPz = 0.0, PzPz = 0.0;
                double mxmx = 0.0, mxmy = 0.0, mxmz = 0.0, mymy = 0.0, mymz = 0.0, mzmz = 0.0;
                double nxnx = 0.0, nxny = 0.0, nxnz = 0.0, nyny = 0.0, nynz = 0.0, nznz = 0.0;
                double Pxmx = 0.0, Pxmy = 0.0, Pxmz = 0.0, Pymx = 0.0, Pymy = 0.0, Pymz = 0.0, Pzmx = 0.0, Pzmy = 0.0,
                       Pzmz = 0.0;
                double Pxnx = 0.0, Pxny = 0.0, Pxnz = 0.0, Pynx = 0.0, Pyny = 0.0, Pynz = 0.0, Pznx = 0.0, Pzny = 0.0,
                       Pznz = 0.0;
                double mxnx = 0.0, mxny = 0.0, mxnz = 0.0, mynx = 0.0, myny = 0.0, mynz = 0.0, mznx = 0.0, mzny = 0.0,
                       mznz = 0.0;
                size_t delta = 0L;
                for (int p = oP; p < oP + nP; p++) {
                    for (int m = oM; m < oM + nM; m++) {
                        for (int n = oN; n < oN + nN; n++) {
                            double Cpmn = 2.0 * dp[p] * Dtp[m][n];
                            PxPx += Cpmn * PxPxBuf[delta];
                            PxPy += Cpmn * PxPyBuf[delta];
                            PxPz += Cpmn * PxPzBuf[delta];
                            Pxmx += Cpmn * PxmxBuf[delta];
                            Pxmy += Cpmn * PxmyBuf[delta];
                            Pxmz += Cpmn * PxmzBuf[delta];
                            Pxnx += Cpmn * PxnxBuf[delta];
                            Pxny += Cpmn * PxnyBuf[delta];
                            Pxnz += Cpmn * PxnzBuf[delta];
                            PyPy += Cpmn * PyPyBuf[delta];
                            PyPz += Cpmn * PyPzBuf[delta];
                            Pymx += Cpmn * PymxBuf[delta];
                            Pymy += Cpmn * PymyBuf[delta];
                            Pymz += Cpmn * PymzBuf[delta];
                            Pynx += Cpmn * PynxBuf[delta];
                            Pyny += Cpmn * PynyBuf[delta];
                            Pynz += Cpmn * PynzBuf[delta];
                            PzPz += Cpmn * PzPzBuf[delta];
                            Pzmx += Cpmn * PzmxBuf[delta];
                            Pzmy += Cpmn * PzmyBuf[delta];
                            Pzmz += Cpmn * PzmzBuf[delta];
                            Pznx += Cpmn * PznxBuf[delta];
                            Pzny += Cpmn * PznyBuf[delta];
                            Pznz += Cpmn * PznzBuf[delta];
                            mxmx += Cpmn * mxmxBuf[delta];
                            mxmy += Cpmn * mxmyBuf[delta];
                            mxmz += Cpmn * mxmzBuf[delta];
                            mxnx += Cpmn * mxnxBuf[delta];
                            mxny += Cpmn * mxnyBuf[delta];
                            mxnz += Cpmn * mxnzBuf[delta];
                            mymy += Cpmn * mymyBuf[delta];
                            mymz += Cpmn * mymzBuf[delta];
                            mynx += Cpmn * mynxBuf[delta];
                            myny += Cpmn * mynyBuf[delta];
                            mynz += Cpmn * mynzBuf[delta];
                            mzmz += Cpmn * mzmzBuf[delta];
                            mznx += Cpmn * mznxBuf[delta];
                            mzny += Cpmn * mznyBuf[delta];
                            mznz += Cpmn * mznzBuf[delta];
                            nxnx += Cpmn * nxnxBuf[delta];
                            nxny += Cpmn * nxnyBuf[delta];
                            nxnz += Cpmn * nxnzBuf[delta];
                            nyny += Cpmn * nynyBuf[delta];
                            nynz += Cpmn * nynzBuf[delta];
                            nznz += Cpmn * nznzBuf[delta];
                            ++delta;
                        }
                    }
                }
                JHessp[Px][Px] += PxPx;
                JHessp[Px][Py] += PxPy;
                JHessp[Px][Pz] += PxPz;
                JHessp[Px][mx] += Pmscale * Pxmx;
                JHessp[Px][my] += Pxmy;
                JHessp[Px][mz] += Pxmz;
                JHessp[Px][nx] += Pnscale * Pxnx;
                JHessp[Px][ny] += Pxny;
                JHessp[Px][nz] += Pxnz;
                JHessp[Py][Py] += PyPy;
                JHessp[Py][Pz] += PyPz;
                JHessp[Py][mx] += Pymx;
                JHessp[Py][my] += Pmscale * Pymy;
                JHessp[Py][mz] += Pymz;
                JHessp[Py][nx] += Pynx;
                JHessp[Py][ny] += Pnscale * Pyny;
                JHessp[Py][nz] += Pynz;
                JHessp[Pz][Pz] += PzPz;
                JHessp[Pz][mx] += Pzmx;
                JHessp[Pz][my] += Pzmy;
                JHessp[Pz][mz] += Pmscale * Pzmz;
                JHessp[Pz][nx] += Pznx;
                JHessp[Pz][ny] += Pzny;
                JHessp[Pz][nz] += Pnscale * Pznz;
                JHessp[mx][mx] += mxmx;
                JHessp[mx][my] += mxmy;
                JHessp[mx][mz] += mxmz;
                JHessp[mx][nx] += mnscale * mxnx;
                JHessp[mx][ny] += mxny;
                JHessp[mx][nz] += mxnz;
                JHessp[my][my] += mymy;
                JHessp[my][mz] += mymz;
                JHessp[my][nx] += mynx;
                JHessp[my][ny] += mnscale * myny;
                JHessp[my][nz] += mynz;
                JHessp[mz][mz] += mzmz;
                JHessp[mz][nx] += mznx;
                JHessp[mz][ny] += mzny;
                JHessp[mz][nz] += mnscale * mznz;
                JHessp[nx][nx] += nxnx;
                JHessp[nx][ny] += nxny;
                JHessp[nx][nz] += nxnz;
                JHessp[ny][ny] += nyny;
                JHessp[ny][nz] += nynz;
                JHessp[nz][nz] += nznz;

                if (do_K_) {
                    // K terms
                    // Loop through alpha/beta terms
                    std::vector<double**> Blist = {Ba_mnp};
                    if (!same_ab) Blist.push_back(Bb_mnp);
                    for (auto& B : Blist){
                        PxPx=0.0; PxPy=0.0; PxPz=0.0; PyPy=0.0; PyPz=0.0; PzPz=0.0;
                        mxmx=0.0; mxmy=0.0; mxmz=0.0; mymy=0.0; mymz=0.0; mzmz=0.0;
                        nxnx=0.0; nxny=0.0; nxnz=0.0; nyny=0.0; nynz=0.0; nznz=0.0;
                        Pxmx=0.0; Pxmy=0.0; Pxmz=0.0; Pymx=0.0; Pymy=0.0; Pymz=0.0; Pzmx=0.0; Pzmy=0.0; Pzmz=0.0;
                        Pxnx=0.0; Pxny=0.0; Pxnz=0.0; Pynx=0.0; Pyny=0.0; Pynz=0.0; Pznx=0.0; Pzny=0.0; Pznz=0.0;
                        mxnx=0.0; mxny=0.0; mxnz=0.0; mynx=0.0; myny=0.0; mynz=0.0; mznx=0.0; mzny=0.0; mznz=0.0;
                        delta = 0L;
                        for (int p = oP; p < oP+nP; p++) {
                            for (int m = oM; m < oM+nM; m++) {
                                for (int n = oN; n < oN+nN; n++) {
                                    double Cpmn = 2.0 * B[p][m*nso+n];
                                    PxPx += Cpmn * PxPxBuf[delta];
                                    PxPy += Cpmn * PxPyBuf[delta];
                                    PxPz += Cpmn * PxPzBuf[delta];
                                    Pxmx += Cpmn * PxmxBuf[delta];
                                    Pxmy += Cpmn * PxmyBuf[delta];
                                    Pxmz += Cpmn * PxmzBuf[delta];
                                    Pxnx += Cpmn * PxnxBuf[delta];
                                    Pxny += Cpmn * PxnyBuf[delta];
                                    Pxnz += Cpmn * PxnzBuf[delta];
                                    PyPy += Cpmn * PyPyBuf[delta];
                                    PyPz += Cpmn * PyPzBuf[delta];
                                    Pymx += Cpmn * PymxBuf[delta];
                                    Pymy += Cpmn * PymyBuf[delta];
                                    Pymz += Cpmn * PymzBuf[delta];
                                    Pynx += Cpmn * PynxBuf[delta];
                                    Pyny += Cpmn * PynyBuf[delta];
                                    Pynz += Cpmn * PynzBuf[delta];
                                    PzPz += Cpmn * PzPzBuf[delta];
                                    Pzmx += Cpmn * PzmxBuf[delta];
                                    Pzmy += Cpmn * PzmyBuf[delta];
                                    Pzmz += Cpmn * PzmzBuf[delta];
                                    Pznx += Cpmn * PznxBuf[delta];
                                    Pzny += Cpmn * PznyBuf[delta];
                                    Pznz += Cpmn * PznzBuf[delta];
                                    mxmx += Cpmn * mxmxBuf[delta];
                                    mxmy += Cpmn * mxmyBuf[delta];
                                    mxmz += Cpmn * mxmzBuf[delta];
                                    mxnx += Cpmn * mxnxBuf[delta];
                                    mxny += Cpmn * mxnyBuf[delta];
                                    mxnz += Cpmn * mxnzBuf[delta];
                                    mymy += Cpmn * mymyBuf[delta];
                                    mymz += Cpmn * mymzBuf[delta];
                                    mynx += Cpmn * mynxBuf[delta];
                                    myny += Cpmn * mynyBuf[delta];
                                    mynz += Cpmn * mynzBuf[delta];
                                    mzmz += Cpmn * mzmzBuf[delta];
                                    mznx += Cpmn * mznxBuf[delta];
                                    mzny += Cpmn * mznyBuf[delta];
                                    mznz += Cpmn * mznzBuf[delta];
                                    nxnx += Cpmn * nxnxBuf[delta];
                                    nxny += Cpmn * nxnyBuf[delta];
                                    nxnz += Cpmn * nxnzBuf[delta];
                                    nyny += Cpmn * nynyBuf[delta];
                                    nynz += Cpmn * nynzBuf[delta];
                                    nznz += Cpmn * nznzBuf[delta];
                                    ++delta;
                                }
                            }
                        }
                        KHessp[Px][Px] += PxPx;
                        KHessp[Px][Py] += PxPy;
                        KHessp[Px][Pz] += PxPz;
                        KHessp[Px][mx] += Pmscale*Pxmx;
                        KHessp[Px][my] += Pxmy;
                        KHessp[Px][mz] += Pxmz;
                        KHessp[Px][nx] += Pnscale*Pxnx;
                        KHessp[Px][ny] += Pxny;
                        KHessp[Px][nz] += Pxnz;
                        KHessp[Py][Py] += PyPy;
                        KHessp[Py][Pz] += PyPz;
                        KHessp[Py][mx] += Pymx;
                        KHessp[Py][my] += Pmscale*Pymy;
                        KHessp[Py][mz] += Pymz;
                        KHessp[Py][nx] += Pynx;
                        KHessp[Py][ny] += Pnscale*Pyny;
                        KHessp[Py][nz] += Pynz;
                        KHessp[Pz][Pz] += PzPz;
                        KHessp[Pz][mx] += Pzmx;
                        KHessp[Pz][my] += Pzmy;
                        KHessp[Pz][mz] += Pmscale*Pzmz;
                        KHessp[Pz][nx] += Pznx;
                        KHessp[Pz][ny] += Pzny;
                        KHessp[Pz][nz] += Pnscale*Pznz;
                        KHessp[mx][mx] += mxmx;
                        KHessp[mx][my] += mxmy;
                        KHessp[mx][mz] += mxmz;
                        KHessp[mx][nx] += mnscale*mxnx;
                        KHessp[mx][ny] += mxny;
                        KHessp[mx][nz] += mxnz;
                        KHessp[my][my] += mymy;
                        KHessp[my][mz] += mymz;
                        KHessp[my][nx] += mynx;
                        KHessp[my][ny] += mnscale*myny;
                        KHessp[my][nz] += mynz;
                        KHessp[mz][mz] += mzmz;
                        KHessp[mz][nx] += mznx;
                        KHessp[mz][ny] += mzny;
                        KHessp[mz][nz] += mnscale*mznz;
                        KHessp[nx][nx] += nxnx;
                        KHessp[nx][ny] += nxny;
                        KHessp[nx][nz] += nxnz;
                        KHessp[ny][ny] += nyny;
                        KHessp[ny][nz] += nynz;
                        KHessp[nz][nz] += nznz;
                    }
                }
            }
        }
    }

#pragma omp parallel for schedule(dynamic) num_threads(nthread)
    for (int P = 0; P < nauxshell; ++P) {
        int thread = 0;
#ifdef _OPENMP
        thread = omp_get_thread_num();
#endif
        double** JHessp = JHess_local[thread]->pointer();
        double** KHessp = KHess_local[thread]->pointer();
        int nP = auxiliary_->shell(P).nfunction();
        int oP = auxiliary_->shell(P).function_index();
        int Pcenter = auxiliary_->shell(P).ncenter();
        int Px = 3 * Pcenter + 0;
        int Py = 3 * Pcenter + 1;
        int Pz = 3 * Pcenter + 2;
        for (int Q = 0; Q < nauxshell; ++Q) {
            int nQ = auxiliary_->shell(Q).nfunction();
            int oQ = auxiliary_->shell(Q).function_index();
            int Qcenter = auxiliary_->shell(Q).ncenter();
            int Qx = 3 * Qcenter + 0;
            int Qy = 3 * Qcenter + 1;
            int Qz = 3 * Qcenter + 2;

            PQints[thread]->compute_shell_deriv2(P, 0, Q, 0);
            const auto& buffers = PQints[thread]->buffers();
            const double* PxPxBuf = buffers[0];
            const double* PxPyBuf = buffers[1];
            const double* PxPzBuf = buffers[2];
            const double* PxQxBuf = buffers[3];
            const double* PxQyBuf = buffers[4];
            const double* PxQzBuf = buffers[5];
            const double* PyPyBuf = buffers[6];
            const double* PyPzBuf = buffers[7];
            const double* PyQxBuf = buffers[8];
            const double* PyQyBuf = buffers[9];
            const double* PyQzBuf = buffers[10];
            const double* PzPzBuf = buffers[11];
            const double* PzQxBuf = buffers[12];
            const double* PzQyBuf = buffers[13];
            const double* PzQzBuf = buffers[14];
            const double* QxQxBuf = buffers[15];
            const double* QxQyBuf = buffers[16];
            const double* QxQzBuf = buffers[17];
            const double* QyQyBuf = buffers[18];
            const double* QyQzBuf = buffers[19];
            const double* QzQzBuf = buffers[20];

            double PQscale = Pcenter == Qcenter ? 2.0 : 1.0;

            double PxPx = 0.0, PxPy = 0.0, PxPz = 0.0, PyPy = 0.0, PyPz = 0.0, PzPz = 0.0;
            double QxQx = 0.0, QxQy = 0.0, QxQz = 0.0, QyQy = 0.0, QyQz = 0.0, QzQz = 0.0;
            double PxQx = 0.0, PxQy = 0.0, PxQz = 0.0, PyQx = 0.0, PyQy = 0.0, PyQz = 0.0, PzQx = 0.0, PzQy = 0.0,
                   PzQz = 0.0;
            size_t delta = 0L;
            for (int p = oP; p < oP + nP; p++) {
                for (int q = oQ; q < oQ + nQ; q++) {
                    double dAdB = -dp[p] * dp[q];
                    PxPx += dAdB * PxPxBuf[delta];
                    PxPy += dAdB * PxPyBuf[delta];
                    PxPz += dAdB * PxPzBuf[delta];
                    PxQx += dAdB * PxQxBuf[delta];
                    PxQy += dAdB * PxQyBuf[delta];
                    PxQz += dAdB * PxQzBuf[delta];
                    PyPy += dAdB * PyPyBuf[delta];
                    PyPz += dAdB * PyPzBuf[delta];
                    PyQx += dAdB * PyQxBuf[delta];
                    PyQy += dAdB * PyQyBuf[delta];
                    PyQz += dAdB * PyQzBuf[delta];
                    PzPz += dAdB * PzPzBuf[delta];
                    PzQx += dAdB * PzQxBuf[delta];
                    PzQy += dAdB * PzQyBuf[delta];
                    PzQz += dAdB * PzQzBuf[delta];
                    QxQx += dAdB * QxQxBuf[delta];
                    QxQy += dAdB * QxQyBuf[delta];
                    QxQz += dAdB * QxQzBuf[delta];
                    QyQy += dAdB * QyQyBuf[delta];
                    QyQz += dAdB * QyQzBuf[delta];
                    QzQz += dAdB * QzQzBuf[delta];
                    ++delta;
                }
            }
            JHessp[Px][Px] += PxPx;
            JHessp[Px][Py] += PxPy;
            JHessp[Px][Pz] += PxPz;
            JHessp[Px][Qx] += PQscale * PxQx;
            JHessp[Px][Qy] += PxQy;
            JHessp[Px][Qz] += PxQz;
            JHessp[Py][Py] += PyPy;
            JHessp[Py][Pz] += PyPz;
            JHessp[Py][Qx] += PyQx;
            JHessp[Py][Qy] += PQscale * PyQy;
            JHessp[Py][Qz] += PyQz;
            JHessp[Pz][Pz] += PzPz;
            JHessp[Pz][Qx] += PzQx;
            JHessp[Pz][Qy] += PzQy;
            JHessp[Pz][Qz] += PQscale * PzQz;
            JHessp[Qx][Qx] += QxQx;
            JHessp[Qx][Qy] += QxQy;
            JHessp[Qx][Qz] += QxQz;
            JHessp[Qy][Qy] += QyQy;
            JHessp[Qy][Qz] += QyQz;
            JHessp[Qz][Qz] += QzQz;

            if (do_K_) {
                // K terms
                std::vector<double**> Dlist = {Da_PQp};
                if (!same_ab) Dlist.push_back(Db_PQp);
                for (auto& DPQp : Dlist){
                    PxPx=0.0; PxPy=0.0; PxPz=0.0; PyPy=0.0; PyPz=0.0; PzPz=0.0;
                    QxQx=0.0; QxQy=0.0; QxQz=0.0; QyQy=0.0; QyQz=0.0; QzQz=0.0;
                    PxQx=0.0; PxQy=0.0; PxQz=0.0; PyQx=0.0; PyQy=0.0; PyQz=0.0; PzQx=0.0; PzQy=0.0; PzQz=0.0;
                    delta = 0L;
                    for (int p = oP; p < oP+nP; p++) {
                        for (int q = oQ; q < oQ+nQ; q++) {
                            double dAdB = -DPQp[p][q];
                            PxPx += dAdB * PxPxBuf[delta];
                            PxPy += dAdB * PxPyBuf[delta];
                            PxPz += dAdB * PxPzBuf[delta];
                            PxQx += dAdB * PxQxBuf[delta];
                            PxQy += dAdB * PxQyBuf[delta];
                            PxQz += dAdB * PxQzBuf[delta];
                            PyPy += dAdB * PyPyBuf[delta];
                            PyPz += dAdB * PyPzBuf[delta];
                            PyQx += dAdB * PyQxBuf[delta];
                            PyQy += dAdB * PyQyBuf[delta];
                            PyQz += dAdB * PyQzBuf[delta];
                            PzPz += dAdB * PzPzBuf[delta];
                            PzQx += dAdB * PzQxBuf[delta];
                            PzQy += dAdB * PzQyBuf[delta];
                            PzQz += dAdB * PzQzBuf[delta];
                            QxQx += dAdB * QxQxBuf[delta];
                            QxQy += dAdB * QxQyBuf[delta];
                            QxQz += dAdB * QxQzBuf[delta];
                            QyQy += dAdB * QyQyBuf[delta];
                            QyQz += dAdB * QyQzBuf[delta];
                            QzQz += dAdB * QzQzBuf[delta];
                            ++delta;
                        }

                    }
                    KHessp[Px][Px] += PxPx;
                    KHessp[Px][Py] += PxPy;
                    KHessp[Px][Pz] += PxPz;
                    KHessp[Px][Qx] += PQscale*PxQx;
                    KHessp[Px][Qy] += PxQy;
                    KHessp[Px][Qz] += PxQz;
                    KHessp[Py][Py] += PyPy;
                    KHessp[Py][Pz] += PyPz;
                    KHessp[Py][Qx] += PyQx;
                    KHessp[Py][Qy] += PQscale*PyQy;
                    KHessp[Py][Qz] += PyQz;
                    KHessp[Pz][Pz] += PzPz;
                    KHessp[Pz][Qx] += PzQx;
                    KHessp[Pz][Qy] += PzQy;
                    KHessp[Pz][Qz] += PQscale*PzQz;
                    KHessp[Qx][Qx] += QxQx;
                    KHessp[Qx][Qy] += QxQy;
                    KHessp[Qx][Qz] += QxQz;
                    KHessp[Qy][Qy] += QyQy;
                    KHessp[Qy][Qz] += QyQz;
                    KHessp[Qz][Qz] += QzQz;
                }
            }
        }
    }

    // Reduce the per-thread second-derivative integral Hessians into the
    // totals before the serial tail (symmetrization + intermediate stitching)
    // resumes using the shared JHessp/KHessp pointers.
    for (auto& h : JHess_local) hessians_["Coulomb"]->add(h);
    if (do_K_) {
        for (auto& h : KHess_local) hessians_["Exchange"]->add(h);
    }

    // Add permutational symmetry components missing from the above
    for (int i = 0; i < 3 * natoms; ++i) {
        for (int j = 0; j < i; ++j) {
            JHessp[i][j] = JHessp[j][i] = (JHessp[i][j] + JHessp[j][i]);
            if (do_K_) {
                KHessp[i][j] = KHessp[j][i] = (KHessp[i][j] + KHessp[j][i]);
            }
        }
    }

    // Stitch all the intermediates together to form the actual Hessian contributions

    auto tmp1 = std::make_shared<Matrix>("Tmp1", np, np*np);
    double **ptmp1 = tmp1->pointer();

    auto tmp_a = std::make_shared<Matrix>("Tmp [P][i,j]", np, na*na);
    double **ptmp_a = tmp_a->pointer();
    auto tmp_b = std::make_shared<Matrix>("Tmp [P][i,j]", np, nb*nb);
    double **ptmp_b = tmp_b->pointer();

    for (int x = 0; x < 3 * natoms; ++x) {
        for (int y = 0; y < 3 * natoms; ++y) {
            // J terms
            JHessp[x][y] += 2.0*C_DDOT(np, ddp[x], 1, dcp[y], 1);
            JHessp[x][y] -= 4.0*C_DDOT(np, ddp[x], 1, dep[y], 1);
            C_DGEMV('n', np, np, 1.0, PQp[0], np, dep[y], 1, 0.0, ptmp1[0], 1);
            JHessp[x][y] += 2.0*C_DDOT(np, dep[x], 1, ptmp1[0], 1);

            if (do_K_) {
                // K terms
                C_DGEMM('n', 'n', np, na*na, np,  1.0, PQp[0], np, dAa_ijp[y], na*na, 0.0, ptmp_a[0], na*na);
                KHessp[x][y] += 2.0*C_DDOT(static_cast<size_t> (np)*na*na, dAa_ijp[x], 1, ptmp_a[0], 1);
                C_DGEMM('n', 'n', np, na*na, np,  1.0, PQp[0], np, dea_ijp[y], na*na, 0.0, ptmp_a[0], na*na);
                KHessp[x][y] -= 4.0*C_DDOT(static_cast<size_t> (np)*na*na, dAa_ijp[x], 1, ptmp_a[0], 1);
                KHessp[x][y] += 2.0*C_DDOT(static_cast<size_t> (np)*na*na, dea_ijp[x], 1, ptmp_a[0], 1);
                if (!same_ab){
                    C_DGEMM('n', 'n', np, nb*nb, np,  1.0, PQp[0], np, dAb_ijp[y], nb*nb, 0.0, ptmp_b[0], nb*nb);
                    KHessp[x][y] += 2.0*C_DDOT(static_cast<size_t> (np)*nb*nb, dAb_ijp[x], 1, ptmp_b[0], 1);
                    C_DGEMM('n', 'n', np, nb*nb, np,  1.0, PQp[0], np, deb_ijp[y], nb*nb, 0.0, ptmp_b[0], nb*nb);
                    KHessp[x][y] -= 4.0*C_DDOT(static_cast<size_t> (np)*nb*nb, dAb_ijp[x], 1, ptmp_b[0], 1);
                    KHessp[x][y] += 2.0*C_DDOT(static_cast<size_t> (np)*nb*nb, deb_ijp[x], 1, ptmp_b[0], 1);
                }
            }
        }
    }

    // Make sure the newly added components are symmetric
    for (int i = 0; i < 3 * natoms; ++i) {
        for (int j = 0; j < i; ++j) {
            JHessp[i][j] = JHessp[j][i] = 0.5 * (JHessp[i][j] + JHessp[j][i]);
            if (do_K_) {
                KHessp[i][j] = KHessp[j][i] = 0.5 * (KHessp[i][j] + KHessp[j][i]);
            }
        }
    }

    hessians_["Coulomb"]->scale(0.5);
    if (do_K_ && !same_ab) {
        hessians_["Exchange"]->scale(0.5);
    }
}

DirectJKGrad::DirectJKGrad(int deriv, std::shared_ptr<BasisSet> primary) : JKGrad(deriv, primary) { common_init(); }
DirectJKGrad::~DirectJKGrad() {}
void DirectJKGrad::common_init() {
    ints_num_threads_ = 1;
#ifdef _OPENMP
    ints_num_threads_ = Process::environment.get_n_threads();
#endif
}
void DirectJKGrad::print_header() const {
    if (print_) {
        outfile->Printf("  ==> DirectJKGrad: Integral-Direct SCF Gradients <==\n\n");

        outfile->Printf("    Gradient:          %11d\n", deriv_);
        outfile->Printf("    J tasked:          %11s\n", (do_J_ ? "Yes" : "No"));
        outfile->Printf("    K tasked:          %11s\n", (do_K_ ? "Yes" : "No"));
        outfile->Printf("    wK tasked:         %11s\n", (do_wK_ ? "Yes" : "No"));
        if (do_wK_) outfile->Printf("    Omega:             %11.3E\n", omega_);
        outfile->Printf("    Integrals threads: %11d\n", ints_num_threads_);
        outfile->Printf("    Schwarz Cutoff:    %11.0E\n", cutoff_);
        outfile->Printf("\n");
    }
}
void DirectJKGrad::compute_gradient() {
    if (!do_J_ && !do_K_ && !do_wK_) return;

    stage_densities();

    // Active tiles enter the integral sweep as their J-only pair-density
    // cross sets, one per nonzero entry W[(p,q)][(r,s)]. E_xy is symmetric in
    // (x, y): one matrix per unordered pair of a tile, shared by every entry
    // that reads it.
    for (const auto& tile : tiles_) {
        const int na = tile.C_act->colspi()[0];
        const size_t na2 = na * (size_t)na;
        std::map<std::pair<int, int>, SharedMatrix> pair_density;
        auto density_of = [&](int x, int y) -> SharedMatrix {
            const std::pair<int, int> key{std::min(x, y), std::max(x, y)};
            auto it = pair_density.find(key);
            if (it == pair_density.end())
                it = pair_density.emplace(key, tile_pair_density(tile, key.first, key.second)).first;
            return it->second;
        };
        double** Wp = tile.W->pointer();
        for (size_t pq = 0; pq < na2; pq++)
            for (size_t rs = 0; rs < na2; rs++) {
                const double w = Wp[pq][rs];
                if (w == 0.0) continue;
                cross_.push_back({density_of(static_cast<int>(pq / na), static_cast<int>(pq % na)), nullptr,
                                  density_of(static_cast<int>(rs / na), static_cast<int>(rs % na)), w, 0.0,
                                  tile.slot});
            }
    }

#ifdef USING_BrianQC
    if (brianEnable) {
        if (dens_.size() > 1 || !cross_.empty() || dens_[0].slots.size() != 1 ||
            dens_[0].slots[0].wJ != 1.0 || dens_[0].slots[0].wK != 1.0)
            throw PSIEXCEPTION("DirectJKGrad: BrianQC has no multi-density gradient path");
        brianBool computeCoulomb = (do_J_ ? BRIAN_TRUE : BRIAN_FALSE);
        brianBool computeExchange = ((do_K_ || do_wK_) ? BRIAN_TRUE : BRIAN_FALSE);
        bool betaFlag = (brianRestrictionType != BRIAN_RESTRICTION_TYPE_RHF);

        std::shared_ptr<Matrix> Jgrad, Kgrada, Kgradb;
        if (computeCoulomb) {
            Jgrad = std::make_shared<Matrix>("Coulomb Gradient", primary_->molecule()->natom(), 3);
        }
        if (computeExchange) {
            Kgrada = std::make_shared<Matrix>("Exchange Gradient", primary_->molecule()->natom(), 3);
            if (betaFlag) {
                Kgradb = std::make_shared<Matrix>("Exchange Gradient beta", primary_->molecule()->natom(), 3);
            }
        }

        brianOPTBuildGradientRepulsionDeriv(&brianCookie,
            &computeCoulomb,
            &computeExchange,
            dens_[0].Da->get_pointer(),
            (betaFlag ? dens_[0].Db->get_pointer() : nullptr),
            (computeCoulomb ? Jgrad->get_pointer() : nullptr),
            (computeExchange ? Kgrada->get_pointer() : nullptr),
            ((computeExchange && betaFlag) ? Kgradb->get_pointer() : nullptr)
        );
        
        if (computeExchange) {
            if (betaFlag) {
                Kgrada->add(Kgradb);
            } else {
                Kgrada->scale(2.0);
            }
        }
        
        gradients_.clear();
        
        if (do_J_) {
            gradients_["Coulomb"] = Jgrad;
        }
        
        if (do_K_) {
            gradients_["Exchange"] = Kgrada;
            
            if (do_wK_) {
                gradients_["Exchange,LR"] = std::make_shared<Matrix>("Exchange,LR Gradient", primary_->molecule()->natom(), 3);
            }
        } else if (do_wK_) {
            gradients_["Exchange,LR"] = Kgrada;
        }

        slot_gradients_.assign(1, gradients_);
        return;
    }
#endif

    // => Set up per-slot gradients: the scaled sum "JK" per window slot,
    // J/K/wK apart on the single-density path <= //
    const bool window = static_cast<bool>(family_);
    int natom = primary_->molecule()->natom();
    gradients_.clear();
    for (int s = 0; s < n_slots_; s++) {
        const std::string tag = (s == 0 ? "" : " " + std::to_string(s));
        if (window) {
            slot_gradients_[s]["JK"] = std::make_shared<Matrix>("JK Gradient" + tag, natom, 3);
            continue;
        }
        if (do_J_)
            slot_gradients_[s]["Coulomb"] = std::make_shared<Matrix>("Coulomb Gradient" + tag, natom, 3);
        if (do_K_)
            slot_gradients_[s]["Exchange"] = std::make_shared<Matrix>("Exchange Gradient" + tag, natom, 3);
        if (do_wK_)
            slot_gradients_[s]["Exchange,LR"] =
                std::make_shared<Matrix>("Exchange,LR Gradient" + tag, natom, 3);
    }

    auto factory = std::make_shared<IntegralFactory>(primary_, primary_, primary_, primary_);

    if (do_J_ || do_K_) {
        std::vector<std::shared_ptr<TwoBodyAOInt>> ints;
        for (int thread = 0; thread < ints_num_threads_; thread++) {
            ints.push_back(std::shared_ptr<TwoBodyAOInt>(factory->eri(1)));
        }
        auto vals = compute1(ints);
        for (int s = 0; s < n_slots_; s++) {
            if (window) {
                auto& g = slot_gradients_[s].at("JK");
                if (do_J_) g->add(vals["J"][s]);
                if (do_K_) g->axpy(family_->k_scale, vals["K"][s]);
                continue;
            }
            if (do_J_) slot_gradients_[s].at("Coulomb")->copy(vals["J"][s]);
            if (do_K_) slot_gradients_[s].at("Exchange")->copy(vals["K"][s]);
        }
    }
    if (do_wK_) {
        std::vector<std::shared_ptr<TwoBodyAOInt>> ints;
        for (int thread = 0; thread < ints_num_threads_; thread++) {
            ints.push_back(std::shared_ptr<TwoBodyAOInt>(factory->erf_eri(omega_, 1)));
        }
        auto vals = compute1(ints);
        for (int s = 0; s < n_slots_; s++) {
            if (window)
                slot_gradients_[s].at("JK")->axpy(family_->wk_scale, vals["K"][s]);
            else
                slot_gradients_[s].at("Exchange,LR")->copy(vals["K"][s]);
        }
    }

    gradients_ = slot_gradients_[0];
}
std::map<std::string, std::vector<SharedMatrix>> DirectJKGrad::compute1(
    std::vector<std::shared_ptr<TwoBodyAOInt>>& ints) {
    int nthreads = ints.size();
    for (auto& eri : ints) {
        if (!eri->sieve_initialized()) eri->initialize_sieve();
    }

    int natom = primary_->molecule()->natom();
    const int ns = n_slots_;

    std::vector<std::vector<SharedMatrix>> Jgrad(nthreads);
    std::vector<std::vector<SharedMatrix>> Kgrad(nthreads);
    for (int thread = 0; thread < nthreads; thread++) {
        for (int s = 0; s < ns; s++) {
            Jgrad[thread].push_back(std::make_shared<Matrix>("JGrad", natom, 3));
            Kgrad[thread].push_back(std::make_shared<Matrix>("KGrad", natom, 3));
        }
    }

    // Per-density-set pointers and the flattened (slot, wJ, wK) lists:
    // set d owns entries [sd_begin[d], sd_begin[d + 1]).
    const int nd = static_cast<int>(dens_.size());
    std::vector<double**> Dtp(nd), Dap(nd), Dbp(nd);
    std::vector<int> sd_begin(nd + 1, 0);
    std::vector<int> sd;
    std::vector<double> wJd, wKd;
    for (int d = 0; d < nd; d++) {
        Dtp[d] = dens_[d].Dt->pointer();
        Dap[d] = dens_[d].Da->pointer();
        Dbp[d] = dens_[d].Db->pointer();
        for (const auto& sw : dens_[d].slots) {
            sd.push_back(sw.slot);
            wJd.push_back(sw.wJ);
            wKd.push_back(sw.wK);
        }
        sd_begin[d + 1] = static_cast<int>(sd.size());
    }
    // Per-cross-set pointers and weights; X2sp is null and wKx 0.0 when the
    // set carries no K contribution (J-only, no D2s).
    const int nx = static_cast<int>(cross_.size());
    std::vector<double**> X1p(nx), X2tp(nx), X2sp(nx);
    std::vector<double> wJx(nx), wKx(nx);
    std::vector<int> sx(nx);
    for (int c = 0; c < nx; c++) {
        X1p[c] = cross_[c].D1->pointer();
        X2tp[c] = cross_[c].D2t->pointer();
        X2sp[c] = (cross_[c].D2s ? cross_[c].D2s->pointer() : nullptr);
        wJx[c] = cross_[c].wJ;
        wKx[c] = cross_[c].wK;
        sx[c] = cross_[c].slot;
    }

    // shell pair blocks
    auto blocksPQ = ints[0]->get_blocks12();
    auto blocksRS = ints[0]->get_blocks34();
    bool use_batching = ints[0]->maximum_block_size() > 1;

#pragma omp parallel for schedule(dynamic) num_threads(nthreads)
    // loop over all the blocks of (P>=Q|
    for (size_t blockPQ_idx = 0; blockPQ_idx < blocksPQ.size(); blockPQ_idx++) {
        const auto& blockPQ = blocksPQ[blockPQ_idx];
#ifdef _OPENMP
        const int rank = omp_get_thread_num();
#else
        const int rank = 0;
#endif
        std::vector<double**> Jp(ns), Kp(ns);
        for (int sl = 0; sl < ns; sl++) {
            Jp[sl] = Jgrad[rank][sl]->pointer();
            Kp[sl] = Kgrad[rank][sl]->pointer();
        }
        // Per-slot scratch: 12 derivative accumulators per slot per quartet,
        // one J/K load per slot per integral element.
        std::vector<double> accJ(12 * (size_t)ns), accK(12 * (size_t)ns);
        std::vector<double> jsum(ns), ksum(ns);
        // loop over all the blocks of |R>=S)
        size_t start = ints[rank]->first_RS_shell_block(blockPQ_idx);
        for (int blockRS_idx = start; blockRS_idx < blocksRS.size(); ++blockRS_idx) {
            const auto& blockRS = blocksRS[blockRS_idx];

            if (!ints[rank]->shell_block_significant(blockPQ_idx, blockRS_idx)) continue;

            // compute the integrals and continue if none were computed
            ints[rank]->compute_shell_blocks_deriv1(blockPQ_idx, blockRS_idx);
            const auto& buffers = ints[rank]->buffers();

            const double* pAx = buffers[0];
            const double* pAy = buffers[1];
            const double* pAz = buffers[2];
            const double* pBx = buffers[3];
            const double* pBy = buffers[4];
            const double* pBz = buffers[5];
            const double* pCx = buffers[6];
            const double* pCy = buffers[7];
            const double* pCz = buffers[8];
            const double* pDx = buffers[9];
            const double* pDy = buffers[10];
            const double* pDz = buffers[11];

            // Loop over all of the P,Q,R,S shells within the blocks.  We have P>=Q, R>=S and PQ<=RS.
            for (const auto& pairPQ : blockPQ) {
                const auto& P = pairPQ.first;
                const auto& Q = pairPQ.second;
                const auto& Pshell = primary_->shell(P);
                const auto& Qshell = primary_->shell(Q);
                const auto Pam = Pshell.am();
                const auto Qam = Qshell.am();
                const auto& Psize = Pshell.nfunction();
                const auto& Qsize = Qshell.nfunction();
                const auto& Poff = Pshell.function_index();
                const auto& Qoff = Qshell.function_index();
                const auto& Pcenter = Pshell.ncenter();
                const auto& Qcenter = Qshell.ncenter();

                for (const auto& pairRS : blockRS) {
                    const auto& R = pairRS.first;
                    const auto& S = pairRS.second;
                    const auto& Rshell = primary_->shell(R);
                    const auto& Sshell = primary_->shell(S);
                    const auto Ram = Rshell.am();
                    const auto Sam = Sshell.am();
                    const auto& Rsize = Rshell.nfunction();
                    const auto& Ssize = Sshell.nfunction();
                    const auto& Roff = Rshell.function_index();
                    const auto& Soff = Sshell.function_index();
                    const auto& Rcenter = Rshell.ncenter();
                    const auto& Scenter = Sshell.ncenter();

                    double prefactor = 1.0;
                    if (P != Q) prefactor *= 2.0;
                    if (R != S) prefactor *= 2.0;
                    if (P != R || Q != S) prefactor *= 2.0;

                    size_t block_size = (size_t)Psize * Qsize * Rsize * Ssize;

                    // When there are chunks of shellpairs in RS, we need to make sure
                    // we filter out redundant combinations.
                    if (use_batching && Pam == Ram && Qam == Sam && ((P > R) || (P == R && Q > S))) {
                        pAx += block_size;
                        pAy += block_size;
                        pAz += block_size;
                        pBx += block_size;
                        pBy += block_size;
                        pBz += block_size;
                        pCx += block_size;
                        pCy += block_size;
                        pCz += block_size;
                        pDx += block_size;
                        pDy += block_size;
                        pDz += block_size;
                        continue;
                    }
                    double val;
                    double Dpq, Drs;
                    size_t delta;

                    // => Coulomb Term <= //
                    // jsum[slot] = sum_{d} wJ_{d,slot} Dt_d[pq] Dt_d[rs]
                    //            + sum_{c in slot} wJ_c (D1_c[pq] D2t_c[rs] + D2t_c[pq] D1_c[rs])

                    std::fill(accJ.begin(), accJ.end(), 0.0);
                    delta = 0L;
                    for (int p = 0; p < Psize; p++) {
                        for (int q = 0; q < Qsize; q++) {
                            for (int r = 0; r < Rsize; r++) {
                                for (int s = 0; s < Ssize; s++) {
                                    std::fill(jsum.begin(), jsum.end(), 0.0);
                                    for (int d = 0; d < nd; d++) {
                                        Dpq = Dtp[d][p + Poff][q + Qoff];
                                        Drs = Dtp[d][r + Roff][s + Soff];
                                        for (int k = sd_begin[d]; k < sd_begin[d + 1]; k++)
                                            jsum[sd[k]] += wJd[k] * Dpq * Drs;
                                    }
                                    for (int c = 0; c < nx; c++) {
                                        jsum[sx[c]] +=
                                            wJx[c] * (X1p[c][p + Poff][q + Qoff] *
                                                          X2tp[c][r + Roff][s + Soff] +
                                                      X2tp[c][p + Poff][q + Qoff] *
                                                          X1p[c][r + Roff][s + Soff]);
                                    }
                                    for (int sl = 0; sl < ns; sl++) {
                                        val = prefactor * jsum[sl];
                                        if (val == 0.0) continue;
                                        double* acc = &accJ[12 * (size_t)sl];
                                        acc[0] += val * pAx[delta];
                                        acc[1] += val * pAy[delta];
                                        acc[2] += val * pAz[delta];
                                        acc[3] += val * pBx[delta];
                                        acc[4] += val * pBy[delta];
                                        acc[5] += val * pBz[delta];
                                        acc[6] += val * pCx[delta];
                                        acc[7] += val * pCy[delta];
                                        acc[8] += val * pCz[delta];
                                        acc[9] += val * pDx[delta];
                                        acc[10] += val * pDy[delta];
                                        acc[11] += val * pDz[delta];
                                    }
                                    delta++;
                                }
                            }
                        }
                    }

                    for (int sl = 0; sl < ns; sl++) {
                        const double* acc = &accJ[12 * (size_t)sl];
                        double** Jps = Jp[sl];
                        Jps[Pcenter][0] += acc[0];
                        Jps[Pcenter][1] += acc[1];
                        Jps[Pcenter][2] += acc[2];
                        Jps[Qcenter][0] += acc[3];
                        Jps[Qcenter][1] += acc[4];
                        Jps[Qcenter][2] += acc[5];
                        Jps[Rcenter][0] += acc[6];
                        Jps[Rcenter][1] += acc[7];
                        Jps[Rcenter][2] += acc[8];
                        Jps[Scenter][0] += acc[9];
                        Jps[Scenter][1] += acc[10];
                        Jps[Scenter][2] += acc[11];
                    }

                    // => Exchange Term <= //
                    // ksum[slot] = sum_{d} wK_{d,slot} (Da_d[pr]Da_d[qs] + Da_d[ps]Da_d[qr]
                    //                                 + Db_d[pr]Db_d[qs] + Db_d[ps]Db_d[qr])
                    //            + sum_{c in slot} wK_c (D1_c[pr]D2s_c[qs] + D2s_c[pr]D1_c[qs]
                    //                                  + D1_c[ps]D2s_c[qr] + D2s_c[ps]D1_c[qr]),
                    //   the cross term skipped when D2s_c is absent (J-only cross set)

                    std::fill(accK.begin(), accK.end(), 0.0);
                    delta = 0L;
                    for (int p = 0; p < Psize; p++) {
                        for (int q = 0; q < Qsize; q++) {
                            for (int r = 0; r < Rsize; r++) {
                                for (int s = 0; s < Ssize; s++) {
                                    std::fill(ksum.begin(), ksum.end(), 0.0);
                                    for (int d = 0; d < nd; d++) {
                                        double dval = 0.0;
                                        Dpq = Dap[d][p + Poff][r + Roff];
                                        Drs = Dap[d][q + Qoff][s + Soff];
                                        dval += Dpq * Drs;
                                        Dpq = Dap[d][p + Poff][s + Soff];
                                        Drs = Dap[d][q + Qoff][r + Roff];
                                        dval += Dpq * Drs;
                                        Dpq = Dbp[d][p + Poff][r + Roff];
                                        Drs = Dbp[d][q + Qoff][s + Soff];
                                        dval += Dpq * Drs;
                                        Dpq = Dbp[d][p + Poff][s + Soff];
                                        Drs = Dbp[d][q + Qoff][r + Roff];
                                        dval += Dpq * Drs;
                                        for (int k = sd_begin[d]; k < sd_begin[d + 1]; k++)
                                            ksum[sd[k]] += wKd[k] * dval;
                                    }
                                    for (int c = 0; c < nx; c++) {
                                        if (!X2sp[c] || wKx[c] == 0.0) continue;
                                        double dval = 0.0;
                                        Dpq = X1p[c][p + Poff][r + Roff];
                                        Drs = X2sp[c][q + Qoff][s + Soff];
                                        dval += Dpq * Drs;
                                        Dpq = X2sp[c][p + Poff][r + Roff];
                                        Drs = X1p[c][q + Qoff][s + Soff];
                                        dval += Dpq * Drs;
                                        Dpq = X1p[c][p + Poff][s + Soff];
                                        Drs = X2sp[c][q + Qoff][r + Roff];
                                        dval += Dpq * Drs;
                                        Dpq = X2sp[c][p + Poff][s + Soff];
                                        Drs = X1p[c][q + Qoff][r + Roff];
                                        dval += Dpq * Drs;
                                        ksum[sx[c]] += wKx[c] * dval;
                                    }
                                    for (int sl = 0; sl < ns; sl++) {
                                        val = 0.5 * prefactor * ksum[sl];
                                        if (val == 0.0) continue;
                                        double* acc = &accK[12 * (size_t)sl];
                                        acc[0] += val * pAx[delta];
                                        acc[1] += val * pAy[delta];
                                        acc[2] += val * pAz[delta];
                                        acc[3] += val * pBx[delta];
                                        acc[4] += val * pBy[delta];
                                        acc[5] += val * pBz[delta];
                                        acc[6] += val * pCx[delta];
                                        acc[7] += val * pCy[delta];
                                        acc[8] += val * pCz[delta];
                                        acc[9] += val * pDx[delta];
                                        acc[10] += val * pDy[delta];
                                        acc[11] += val * pDz[delta];
                                    }
                                    delta++;
                                }
                            }
                        }
                    }

                    for (int sl = 0; sl < ns; sl++) {
                        const double* acc = &accK[12 * (size_t)sl];
                        double** Kps = Kp[sl];
                        Kps[Pcenter][0] += acc[0];
                        Kps[Pcenter][1] += acc[1];
                        Kps[Pcenter][2] += acc[2];
                        Kps[Qcenter][0] += acc[3];
                        Kps[Qcenter][1] += acc[4];
                        Kps[Qcenter][2] += acc[5];
                        Kps[Rcenter][0] += acc[6];
                        Kps[Rcenter][1] += acc[7];
                        Kps[Rcenter][2] += acc[8];
                        Kps[Scenter][0] += acc[9];
                        Kps[Scenter][1] += acc[10];
                        Kps[Scenter][2] += acc[11];
                    }

                    pAx += block_size;
                    pAy += block_size;
                    pAz += block_size;
                    pBx += block_size;
                    pBy += block_size;
                    pBz += block_size;
                    pCx += block_size;
                    pCy += block_size;
                    pCz += block_size;
                    pDx += block_size;
                    pDy += block_size;
                    pDz += block_size;
                }  // pairRS
            }      // pairPQ
        }          // blockRS
    }              // blockPQ

    for (int thread = 1; thread < nthreads; thread++) {
        for (int sl = 0; sl < ns; sl++) {
            Jgrad[0][sl]->add(Jgrad[thread][sl]);
            Kgrad[0][sl]->add(Kgrad[thread][sl]);
        }
    }

    for (int sl = 0; sl < ns; sl++) {
        Jgrad[0][sl]->scale(0.5);
        Kgrad[0][sl]->scale(0.5);
    }

    std::map<std::string, std::vector<SharedMatrix>> val;
    val["J"] = Jgrad[0];
    val["K"] = Kgrad[0];
    return val;
}
void DirectJKGrad::compute_hessian() {
    if (!do_J_ && !do_K_ && !do_wK_) return;

    if (family_) throw PSIEXCEPTION("DirectJKGrad::compute_hessian: the window family is gradient-only");
    if (!(Ca_ && Cb_ && Da_ && Db_ && Dt_)) throw PSIEXCEPTION("Occupation/Density not set");

    // => Set up hessians <= //
    int natom = primary_->molecule()->natom();
    hessians_.clear();
    if (do_J_) {
        hessians_["Coulomb"] = std::make_shared<Matrix>("Coulomb Hessian", 3 * natom, 3 * natom);
    }
    if (do_K_) {
        hessians_["Exchange"] = std::make_shared<Matrix>("Exchange Hessian", 3 * natom, 3 * natom);
    }
    if (do_wK_) {
        hessians_["Exchange,LR"] = std::make_shared<Matrix>("Exchange,LR Hessian", 3 * natom, 3 * natom);
    }

    auto factory = std::make_shared<IntegralFactory>(primary_, primary_, primary_, primary_);

    if (do_J_ || do_K_) {
        std::vector<std::shared_ptr<TwoBodyAOInt>> ints;
        for (int thread = 0; thread < ints_num_threads_; thread++) {
            ints.push_back(std::shared_ptr<TwoBodyAOInt>(factory->eri(2)));
        }
        std::map<std::string, std::shared_ptr<Matrix>> vals = compute2(ints);
        if (do_J_) {
            hessians_["Coulomb"]->copy(vals["J"]);
        }
        if (do_K_) {
            hessians_["Exchange"]->copy(vals["K"]);
        }
    }
    if (do_wK_) {
        std::vector<std::shared_ptr<TwoBodyAOInt>> ints;
        for (int thread = 0; thread < ints_num_threads_; thread++) {
            ints.push_back(std::shared_ptr<TwoBodyAOInt>(factory->erf_eri(omega_, 2)));
        }
        std::map<std::string, std::shared_ptr<Matrix>> vals = compute2(ints);
        hessians_["Exchange,LR"]->copy(vals["K"]);
    }
}
std::map<std::string, std::shared_ptr<Matrix>> DirectJKGrad::compute2(
    std::vector<std::shared_ptr<TwoBodyAOInt>>& ints) {
    int nthreads = ints.size();
    for (auto& eri : ints) {
        if (!eri->sieve_initialized()) eri->initialize_sieve();
    }

    int natom = primary_->molecule()->natom();

    std::vector<std::shared_ptr<Matrix>> Jhess;
    std::vector<std::shared_ptr<Matrix>> Khess;
    for (int thread = 0; thread < nthreads; thread++) {
        Jhess.push_back(std::make_shared<Matrix>("JHess", 3 * natom, 3 * natom));
        Khess.push_back(std::make_shared<Matrix>("KHess", 3 * natom, 3 * natom));
    }

    double** Dtp = Dt_->pointer();
    double** Dap = Da_->pointer();
    double** Dbp = Db_->pointer();

    // shell pair blocks
    auto blocksPQ = ints[0]->get_blocks12();
    auto blocksRS = ints[0]->get_blocks34();
    bool use_batching = blocksPQ != blocksRS;

#pragma omp parallel for schedule(dynamic) num_threads(nthreads)
    // loop over all the blocks of (P>=Q|
    for (size_t blockPQ_idx = 0; blockPQ_idx < blocksPQ.size(); blockPQ_idx++) {
        const auto& blockPQ = blocksPQ[blockPQ_idx];
#ifdef _OPENMP
        const int rank = omp_get_thread_num();
#else
        const int rank = 0;
#endif
        double** Jp = Jhess[rank]->pointer();
        double** Kp = Khess[rank]->pointer();
        const auto& buffers = ints[rank]->buffers();
        // loop over all the blocks of |R>=S)
        int loop_start = use_batching ? 0 : blockPQ_idx;
        for (int blockRS_idx = loop_start; blockRS_idx < blocksRS.size(); ++blockRS_idx) {
            const auto& blockRS = blocksRS[blockRS_idx];

            // compute the integrals and continue if none were computed
            ints[rank]->compute_shell_blocks_deriv2(blockPQ_idx, blockRS_idx);

            std::array<const double*, 78> bufptrs;
            for (int buf = 0; buf < 78; ++buf) bufptrs[buf] = buffers[buf];

            // Loop over all of the P,Q,R,S shells within the blocks.  We have P>=Q, R>=S and PQ<=RS.
            for (const auto& pairPQ : blockPQ) {
                const auto& P = pairPQ.first;
                const auto& Q = pairPQ.second;
                const auto& Pshell = primary_->shell(P);
                const auto& Qshell = primary_->shell(Q);
                const auto& Psize = Pshell.nfunction();
                const auto& Qsize = Qshell.nfunction();
                const auto& Poff = Pshell.function_index();
                const auto& Qoff = Qshell.function_index();
                const auto& Pcenter = Pshell.ncenter();
                const auto& Qcenter = Qshell.ncenter();

                for (const auto& pairRS : blockRS) {
                    const auto& R = pairRS.first;
                    const auto& S = pairRS.second;
                    const auto& Rshell = primary_->shell(R);
                    const auto& Sshell = primary_->shell(S);
                    const auto& Rsize = Rshell.nfunction();
                    const auto& Ssize = Sshell.nfunction();
                    const auto& Roff = Rshell.function_index();
                    const auto& Soff = Sshell.function_index();
                    const auto& Rcenter = Rshell.ncenter();
                    const auto& Scenter = Sshell.ncenter();

                    size_t block_size = (size_t)Psize * Qsize * Rsize * Ssize;

                    // When there are chunks of shellpairs in RS, we need to make sure
                    // we filter out redundant combinations.
                    if (use_batching && ((P > R) || (P == R && Q > S))) {
                        for (int buf = 0; buf < 78; ++buf) bufptrs[buf] += block_size;
                        continue;
                    }
                    double PQscale = Pcenter == Qcenter ? 2.0 : 1.0;
                    double PRscale = Pcenter == Rcenter ? 2.0 : 1.0;
                    double PSscale = Pcenter == Scenter ? 2.0 : 1.0;
                    double QRscale = Qcenter == Rcenter ? 2.0 : 1.0;
                    double QSscale = Qcenter == Scenter ? 2.0 : 1.0;
                    double RSscale = Rcenter == Scenter ? 2.0 : 1.0;

                    int Px = 3 * Pcenter + 0;
                    int Py = 3 * Pcenter + 1;
                    int Pz = 3 * Pcenter + 2;

                    int Qx = 3 * Qcenter + 0;
                    int Qy = 3 * Qcenter + 1;
                    int Qz = 3 * Qcenter + 2;

                    int Rx = 3 * Rcenter + 0;
                    int Ry = 3 * Rcenter + 1;
                    int Rz = 3 * Rcenter + 2;

                    int Sx = 3 * Scenter + 0;
                    int Sy = 3 * Scenter + 1;
                    int Sz = 3 * Scenter + 2;

                    double prefactor = 0.5;
                    if (P != Q) prefactor *= 2.0;
                    if (R != S) prefactor *= 2.0;
                    if (P != R || Q != S) prefactor *= 2.0;

                    double val;
                    std::array<double, 78> contributions;
                    double Dpq, Drs;
                    size_t delta;

                    // => Coulomb Term <= //
                    delta = 0L;
                    contributions.fill(0.0);
                    for (int p = 0; p < Psize; p++) {
                        for (int q = 0; q < Qsize; q++) {
                            for (int r = 0; r < Rsize; r++) {
                                for (int s = 0; s < Ssize; s++) {
                                    Dpq = Dtp[p + Poff][q + Qoff];
                                    Drs = Dtp[r + Roff][s + Soff];
                                    val = prefactor * Dpq * Drs;
                                    for (int buf = 0; buf < 78; ++buf) {
                                        contributions[buf] += val * bufptrs[buf][delta];
                                    }
                                    delta++;
                                }
                            }
                        }
                    }

                    Jp[Px][Px] += contributions[0];
                    Jp[Px][Py] += contributions[1];
                    Jp[Px][Pz] += contributions[2];
                    Jp[Px][Qx] += contributions[3] * PQscale;
                    Jp[Px][Qy] += contributions[4];
                    Jp[Px][Qz] += contributions[5];
                    Jp[Px][Rx] += contributions[6] * PRscale;
                    Jp[Px][Ry] += contributions[7];
                    Jp[Px][Rz] += contributions[8];
                    Jp[Px][Sx] += contributions[9] * PSscale;
                    Jp[Px][Sy] += contributions[10];
                    Jp[Px][Sz] += contributions[11];
                    Jp[Py][Py] += contributions[12];
                    Jp[Py][Pz] += contributions[13];
                    Jp[Py][Qx] += contributions[14];
                    Jp[Py][Qy] += contributions[15] * PQscale;
                    Jp[Py][Qz] += contributions[16];
                    Jp[Py][Rx] += contributions[17];
                    Jp[Py][Ry] += contributions[18] * PRscale;
                    Jp[Py][Rz] += contributions[19];
                    Jp[Py][Sx] += contributions[20];
                    Jp[Py][Sy] += contributions[21] * PSscale;
                    Jp[Py][Sz] += contributions[22];
                    Jp[Pz][Pz] += contributions[23];
                    Jp[Pz][Qx] += contributions[24];
                    Jp[Pz][Qy] += contributions[25];
                    Jp[Pz][Qz] += contributions[26] * PQscale;
                    Jp[Pz][Rx] += contributions[27];
                    Jp[Pz][Ry] += contributions[28];
                    Jp[Pz][Rz] += contributions[29] * PRscale;
                    Jp[Pz][Sx] += contributions[30];
                    Jp[Pz][Sy] += contributions[31];
                    Jp[Pz][Sz] += contributions[32] * PSscale;
                    Jp[Qx][Qx] += contributions[33];
                    Jp[Qx][Qy] += contributions[34];
                    Jp[Qx][Qz] += contributions[35];
                    Jp[Qx][Rx] += contributions[36] * QRscale;
                    Jp[Qx][Ry] += contributions[37];
                    Jp[Qx][Rz] += contributions[38];
                    Jp[Qx][Sx] += contributions[39] * QSscale;
                    Jp[Qx][Sy] += contributions[40];
                    Jp[Qx][Sz] += contributions[41];
                    Jp[Qy][Qy] += contributions[42];
                    Jp[Qy][Qz] += contributions[43];
                    Jp[Qy][Rx] += contributions[44];
                    Jp[Qy][Ry] += contributions[45] * QRscale;
                    Jp[Qy][Rz] += contributions[46];
                    Jp[Qy][Sx] += contributions[47];
                    Jp[Qy][Sy] += contributions[48] * QSscale;
                    Jp[Qy][Sz] += contributions[49];
                    Jp[Qz][Qz] += contributions[50];
                    Jp[Qz][Rx] += contributions[51];
                    Jp[Qz][Ry] += contributions[52];
                    Jp[Qz][Rz] += contributions[53] * QRscale;
                    Jp[Qz][Sx] += contributions[54];
                    Jp[Qz][Sy] += contributions[55];
                    Jp[Qz][Sz] += contributions[56] * QSscale;
                    Jp[Rx][Rx] += contributions[57];
                    Jp[Rx][Ry] += contributions[58];
                    Jp[Rx][Rz] += contributions[59];
                    Jp[Rx][Sx] += contributions[60] * RSscale;
                    Jp[Rx][Sy] += contributions[61];
                    Jp[Rx][Sz] += contributions[62];
                    Jp[Ry][Ry] += contributions[63];
                    Jp[Ry][Rz] += contributions[64];
                    Jp[Ry][Sx] += contributions[65];
                    Jp[Ry][Sy] += contributions[66] * RSscale;
                    Jp[Ry][Sz] += contributions[67];
                    Jp[Rz][Rz] += contributions[68];
                    Jp[Rz][Sx] += contributions[69];
                    Jp[Rz][Sy] += contributions[70];
                    Jp[Rz][Sz] += contributions[71] * RSscale;
                    Jp[Sx][Sx] += contributions[72];
                    Jp[Sx][Sy] += contributions[73];
                    Jp[Sx][Sz] += contributions[74];
                    Jp[Sy][Sy] += contributions[75];
                    Jp[Sy][Sz] += contributions[76];
                    Jp[Sz][Sz] += contributions[77];

                    // => Exchange Term <= //
                    delta = 0L;
                    contributions.fill(0);
                    for (int p = 0; p < Psize; p++) {
                        for (int q = 0; q < Qsize; q++) {
                            for (int r = 0; r < Rsize; r++) {
                                for (int s = 0; s < Ssize; s++) {
                                    val = 0.0;
                                    Dpq = Dap[p + Poff][r + Roff];
                                    Drs = Dap[q + Qoff][s + Soff];
                                    val += prefactor * Dpq * Drs;
                                    Dpq = Dap[p + Poff][s + Soff];
                                    Drs = Dap[q + Qoff][r + Roff];
                                    val += prefactor * Dpq * Drs;
                                    Dpq = Dbp[p + Poff][r + Roff];
                                    Drs = Dbp[q + Qoff][s + Soff];
                                    val += prefactor * Dpq * Drs;
                                    Dpq = Dbp[p + Poff][s + Soff];
                                    Drs = Dbp[q + Qoff][r + Roff];
                                    val += prefactor * Dpq * Drs;
                                    val *= 0.5;
                                    for (int buf = 0; buf < 78; ++buf) {
                                        contributions[buf] += val * bufptrs[buf][delta];
                                    }
                                    delta++;
                                }
                            }
                        }
                    }

                    Kp[Px][Px] += contributions[0];
                    Kp[Px][Py] += contributions[1];
                    Kp[Px][Pz] += contributions[2];
                    Kp[Px][Qx] += contributions[3] * PQscale;
                    Kp[Px][Qy] += contributions[4];
                    Kp[Px][Qz] += contributions[5];
                    Kp[Px][Rx] += contributions[6] * PRscale;
                    Kp[Px][Ry] += contributions[7];
                    Kp[Px][Rz] += contributions[8];
                    Kp[Px][Sx] += contributions[9] * PSscale;
                    Kp[Px][Sy] += contributions[10];
                    Kp[Px][Sz] += contributions[11];
                    Kp[Py][Py] += contributions[12];
                    Kp[Py][Pz] += contributions[13];
                    Kp[Py][Qx] += contributions[14];
                    Kp[Py][Qy] += contributions[15] * PQscale;
                    Kp[Py][Qz] += contributions[16];
                    Kp[Py][Rx] += contributions[17];
                    Kp[Py][Ry] += contributions[18] * PRscale;
                    Kp[Py][Rz] += contributions[19];
                    Kp[Py][Sx] += contributions[20];
                    Kp[Py][Sy] += contributions[21] * PSscale;
                    Kp[Py][Sz] += contributions[22];
                    Kp[Pz][Pz] += contributions[23];
                    Kp[Pz][Qx] += contributions[24];
                    Kp[Pz][Qy] += contributions[25];
                    Kp[Pz][Qz] += contributions[26] * PQscale;
                    Kp[Pz][Rx] += contributions[27];
                    Kp[Pz][Ry] += contributions[28];
                    Kp[Pz][Rz] += contributions[29] * PRscale;
                    Kp[Pz][Sx] += contributions[30];
                    Kp[Pz][Sy] += contributions[31];
                    Kp[Pz][Sz] += contributions[32] * PSscale;
                    Kp[Qx][Qx] += contributions[33];
                    Kp[Qx][Qy] += contributions[34];
                    Kp[Qx][Qz] += contributions[35];
                    Kp[Qx][Rx] += contributions[36] * QRscale;
                    Kp[Qx][Ry] += contributions[37];
                    Kp[Qx][Rz] += contributions[38];
                    Kp[Qx][Sx] += contributions[39] * QSscale;
                    Kp[Qx][Sy] += contributions[40];
                    Kp[Qx][Sz] += contributions[41];
                    Kp[Qy][Qy] += contributions[42];
                    Kp[Qy][Qz] += contributions[43];
                    Kp[Qy][Rx] += contributions[44];
                    Kp[Qy][Ry] += contributions[45] * QRscale;
                    Kp[Qy][Rz] += contributions[46];
                    Kp[Qy][Sx] += contributions[47];
                    Kp[Qy][Sy] += contributions[48] * QSscale;
                    Kp[Qy][Sz] += contributions[49];
                    Kp[Qz][Qz] += contributions[50];
                    Kp[Qz][Rx] += contributions[51];
                    Kp[Qz][Ry] += contributions[52];
                    Kp[Qz][Rz] += contributions[53] * QRscale;
                    Kp[Qz][Sx] += contributions[54];
                    Kp[Qz][Sy] += contributions[55];
                    Kp[Qz][Sz] += contributions[56] * QSscale;
                    Kp[Rx][Rx] += contributions[57];
                    Kp[Rx][Ry] += contributions[58];
                    Kp[Rx][Rz] += contributions[59];
                    Kp[Rx][Sx] += contributions[60] * RSscale;
                    Kp[Rx][Sy] += contributions[61];
                    Kp[Rx][Sz] += contributions[62];
                    Kp[Ry][Ry] += contributions[63];
                    Kp[Ry][Rz] += contributions[64];
                    Kp[Ry][Sx] += contributions[65];
                    Kp[Ry][Sy] += contributions[66] * RSscale;
                    Kp[Ry][Sz] += contributions[67];
                    Kp[Rz][Rz] += contributions[68];
                    Kp[Rz][Sx] += contributions[69];
                    Kp[Rz][Sy] += contributions[70];
                    Kp[Rz][Sz] += contributions[71] * RSscale;
                    Kp[Sx][Sx] += contributions[72];
                    Kp[Sx][Sy] += contributions[73];
                    Kp[Sx][Sz] += contributions[74];
                    Kp[Sy][Sy] += contributions[75];
                    Kp[Sy][Sz] += contributions[76];
                    Kp[Sz][Sz] += contributions[77];

                    for (auto& buf : bufptrs) buf += block_size;
                }  // pairRS
            }      // pairPQ
        }          // blockRS
    }              // blockPQ

    for (int thread = 1; thread < nthreads; thread++) {
        Jhess[0]->add(Jhess[thread]);
        Khess[0]->add(Khess[thread]);
    }
    int dim = Jhess[0]->rowdim();
    double** Jp = Jhess[0]->pointer();
    double** Kp = Khess[0]->pointer();
    for (int row = 0; row < dim; ++row) {
        for (int col = 0; col < row; ++col) {
            Jp[row][col] = Jp[col][row] = (Jp[row][col] + Jp[col][row]);
            Kp[row][col] = Kp[col][row] = (Kp[row][col] + Kp[col][row]);
        }
    }
    if (debug_) {
        Jhess[0]->print();
        Khess[0]->print();
    }

    std::map<std::string, std::shared_ptr<Matrix>> val;
    val["J"] = Jhess[0];
    val["K"] = Khess[0];
    return val;
}

}  // namespace scfgrad
}  // namespace psi
