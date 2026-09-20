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
#include "psi4/libmints/matrix.h"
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

}  // namespace

/// Named naux x cols three-index stripes, held in core when the declared
/// total fits the memory budget and disk-backed (via psio, row-blocked)
/// otherwise; callers read/write by (unit, name) without knowing which.
class DFJKGradStripes {
   public:
    DFJKGradStripes(std::shared_ptr<PSIO> psio, int naux) : psio_(psio), naux_(naux) {}

    /// Declares one entry of `cols` columns (naux rows).
    void declare(size_t unit, const std::string& name, size_t cols) {
        entries_[key(unit, name)] = {unit, name, cols, nullptr};
    }
    /// Chooses the backend: in core when the declared total fits the budget.
    void allocate(size_t budget_doubles) {
        size_t total = 0;
        for (const auto& kv : entries_) total += naux_ * kv.second.cols;
        in_core_doubles_ = 0;
        if (total > budget_doubles) return;
        for (auto& kv : entries_) {
            kv.second.core = std::make_shared<Matrix>(kv.second.name, naux_, kv.second.cols);
        }
        in_core_doubles_ = total;
    }
    size_t in_core_doubles() const { return in_core_doubles_; }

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
    /// In place: entry <- J entry, J naux x naux; the disk backend works in
    /// column chunks of at most chunk_cols.
    void metric_transform(size_t unit, const std::string& name, double** Jp, size_t chunk_cols) {
        Entry& e = at(unit, name);
        const size_t cols = e.cols;
        if (e.core) {
            auto out = std::make_shared<Matrix>(e.name, naux_, cols);
            C_DGEMM('N', 'N', naux_, cols, naux_, 1.0, Jp[0], naux_, e.core->pointer()[0], cols, 0.0,
                    out->pointer()[0], cols);
            e.core = out;
            return;
        }
        const size_t ncols_max = std::min(chunk_cols, cols);
        auto Aij = std::make_shared<Matrix>("Aij", naux_, ncols_max);
        auto Bij = std::make_shared<Matrix>("Bij", naux_, ncols_max);
        double** Aijp = Aij->pointer();
        double** Bijp = Bij->pointer();
        for (size_t ij = 0; ij < cols; ij += ncols_max) {
            const size_t ncols = std::min(ncols_max, cols - ij);
            if (ncols == cols) {
                psio_address addr = PSIO_ZERO;
                psio_->read(e.unit, e.name.c_str(), (char*)Aijp[0], sizeof(double) * naux_ * cols, addr,
                            &addr);
            } else {
                for (int Q = 0; Q < naux_; Q++) {
                    psio_address addr = psio_get_address(PSIO_ZERO, sizeof(double) * (Q * cols + ij));
                    psio_->read(e.unit, e.name.c_str(), (char*)Aijp[Q], sizeof(double) * ncols, addr, &addr);
                }
            }
            C_DGEMM('N', 'N', naux_, ncols, naux_, 1.0, Jp[0], naux_, Aijp[0], ncols_max, 0.0, Bijp[0],
                    ncols_max);
            if (ncols == cols) {
                psio_address addr = PSIO_ZERO;
                psio_->write(e.unit, e.name.c_str(), (char*)Bijp[0], sizeof(double) * naux_ * cols, addr,
                             &addr);
            } else {
                for (int Q = 0; Q < naux_; Q++) {
                    psio_address addr = psio_get_address(PSIO_ZERO, sizeof(double) * (Q * cols + ij));
                    psio_->write(e.unit, e.name.c_str(), (char*)Bijp[Q], sizeof(double) * ncols, addr, &addr);
                }
            }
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
    Entry& at(size_t unit, const std::string& name) {
        auto it = entries_.find(key(unit, name));
        if (it == entries_.end())
            throw PSIEXCEPTION("DFJKGradStripes: undeclared entry " + name);
        return it->second;
    }
    std::shared_ptr<PSIO> psio_;
    int naux_;
    std::map<std::string, Entry> entries_;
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
    if (do_wK_ && !cross_.empty())
        throw PSIEXCEPTION("JKGrad: cross sets have no wK (LRC) path");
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

    // => Zero per-slot J/K/wK output matrices (name tag marks slot > 0) <= //
    int natom = primary_->molecule()->natom();
    gradients_.clear();
    for (int s = 0; s < n_slots_; s++) {
        const std::string tag = (s == 0 ? "" : " " + std::to_string(s));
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

    if (!window) {
        // => Open temp files <= //
        psio_->open(unit_a_, PSIO_OPEN_NEW);
        psio_->open(unit_b_, PSIO_OPEN_NEW);

        // => Three-index intermediates: in core when they fit half the budget <= //
        stripes_ = std::make_unique<DFJKGradStripes>(psio_, auxiliary_->nbf());
        if (do_K_ || do_wK_) {
            for (const auto& s : k_streams(Ca_, Cb_, unit_a_, unit_b_)) {
                stripes_->declare(s.unit, s.entry, s.nmo * (size_t)s.nmo);
                if (do_wK_) stripes_->declare(s.unit, s.entry_w, s.nmo * (size_t)s.nmo);
            }
        }
        stripes_->allocate(memory_ / 2);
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
    build_Amn_terms();
    timer_off("JKGrad: Amn");

    // (B|w|ij) = (B|w|pq) C_pi C_qi
    timer_on("JKGrad: Awmn");
    build_Amn_lr_terms();
    timer_off("JKGrad: Awmn");

    // c_A = (A|B)^-1 c_B
    // (A|ij) = (A|B)^-1 (B|ij)
    // (A|w|ij) = (A|B)^-1 (B|w|ij)
    timer_on("JKGrad: AB");
    build_AB_inv_terms();
    timer_off("JKGrad: AB");

    // W_AB = (A|ij) (B|ij)
    // V_AB = 0.5 * [(A|w|ij) (B|ij) + (A|ij) (B|w|ij)]
    // Window path: the per-slot window factors MJ/NJ/MK/NK (/MwK/NwK) and
    // the per-slot aux-space densities from the fitted window tensors.
    timer_on("JKGrad: UV");
    if (window)
        build_window_terms();
    else
        build_UV_terms();
    timer_off("JKGrad: UV");

    //  J^x = 0.5 * (A|B)^x c_B c_A
    //  K^x = 0.5 * (A|B)^x W_AB
    // wK^x = 0.5 * (A|B)^x V_AB
    timer_on("JKGrad: ABx");
    build_AB_x_terms();
    timer_off("JKGrad: ABx");

    //  (A|pq)   = (A|ij) C_ip C_iq
    //  (A|w|pq) = (A|w|ij) C_ip C_iq
    //  J^x = (A|pq)^x d_A Dt_pq
    //  K^x = (A|pq)^x (A|pq)
    // wK^x = 0.5 * (A|pq)^x (A|w|pq)
    // wK^x = 0.5 * (A|w|pq)^x (A|pq)
    timer_on("JKGrad: Amnx");
    build_Amn_x_terms();
    timer_off("JKGrad: Amnx");

    //  J^x  = 0.5 * (C|D)^x [(C|B)^-1 (B|pq) D_tpq] [(D|A)^-1 (A|rs) Dt_rs]
    //  J^x += (A|pq)^x D_pq  [(A|B)^-1 (B|rs) Dt_rs]

    //  K^x  = 0.5 * (A|B)^x (ij|A)(A|C)^-1(C|B)^-1(B|ij)
    //  K^x += (A|pq)^x (A|pq)

    // wK^x  = 0.5 * (A|B)^x [(ij|A)(A|C)^-1] [(C|B)^-1(B|w|ij)]
    // wK^x += 0.5 * (A|pq)^x (A|w|pq)
    // wK^x += 0.5 * (A|w|pq)^x (A|pq)

    gradients_ = slot_gradients_[0];

    // => Release the intermediates <= //
    win_W_.reset();
    win_Ww_.reset();
    win_Y_.clear();
    win_Yw_.clear();
    win_MJ_.clear();
    win_NJ_.clear();
    win_MK_.clear();
    win_NK_.clear();
    win_MwK_.clear();
    win_NwK_.clear();
    ab_J_.clear();
    ab_K_.clear();
    ab_wK_.clear();
    dvec_.reset();
    if (!window) {
        stripes_.reset();
        psio_->close(unit_a_, 0);
        psio_->close(unit_b_, 0);
    }
}
size_t DFJKGrad::block_memory() const {
    const size_t held = (stripes_ ? stripes_->in_core_doubles() : 0);
    return (memory_ > held ? memory_ - held : 0);
}
void DFJKGrad::build_Amn_terms() {
    // => Sizing <= //

    int nso = primary_->nbf();
    int naux = auxiliary_->nbf();
    const bool window = static_cast<bool>(family_);

    // Single-density path: one K stream per spin.
    const std::vector<KStream> streams =
        (window ? std::vector<KStream>() : k_streams(Ca_, Cb_, unit_a_, unit_b_));
    int na_max = 0;
    for (const auto& s : streams) na_max = std::max(na_max, s.nmo);

    // Window path: the raw window tensors, (A|mJ) block-local.
    const int n_p = (window ? family_->Ncore + family_->nact : 0);
    const size_t np2 = n_p * (size_t)n_p;
    double** Cwp = nullptr;
    std::vector<double**> Yp(n_slots_, nullptr);
    if (window) {
        Cwp = family_->C_win->pointer();
        win_W_ = std::make_shared<Matrix>("(A|IJ)", naux, np2);
        win_Y_.assign(n_slots_, nullptr);
        for (int t = 0; t < n_slots_; t++) {
            if (!family_->slots[t].CY) continue;
            win_Y_[t] = std::make_shared<Matrix>("(A|I~J)", naux, np2);
            Yp[t] = win_Y_[t]->pointer();
        }
    }

    // => Integrals <= //

    auto rifactory = std::make_shared<IntegralFactory>(auxiliary_, BasisSet::zero_ao_basis_set(), primary_, primary_);
    std::vector<std::shared_ptr<TwoBodyAOInt>> eri(df_ints_num_threads_);
    eri[0] = std::shared_ptr<TwoBodyAOInt>(rifactory->eri());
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

    dvec_.reset();
    if (do_J_ && !window) dvec_ = std::make_shared<Vector>("c", naux);

    SharedMatrix Amn;
    SharedMatrix Ami;
    SharedMatrix Aij;
    SharedMatrix AmJ;

    double** Amnp;
    double** Amip = nullptr;
    double** Aijp = nullptr;
    double** AmJp = nullptr;

    Amn = std::make_shared<Matrix>("Amn", max_rows, nso * (size_t)nso);
    Amnp = Amn->pointer();
    if ((do_K_ || do_wK_) && na_max > 0) {
        Ami = std::make_shared<Matrix>("Ami", max_rows, nso * (size_t)na_max);
        Aij = std::make_shared<Matrix>("Aij", max_rows, na_max * (size_t)na_max);
        Amip = Ami->pointer();
        Aijp = Aij->pointer();
    }
    // Window half-transform (A|mJ) = (A|mn) C_win, block-local.
    if (window) {
        AmJ = std::make_shared<Matrix>("AmJ", max_rows, nso * (size_t)n_p);
        AmJp = AmJ->pointer();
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

        // > Window: (A|IJ) = C_win^T (A|mJ), (A|I~J) = CY_t^T (A|mJ) per slot < //
        if (window) {
            double** Wp = win_W_->pointer();
            C_DGEMM('N', 'N', np * (size_t)nso, n_p, nso, 1.0, Amnp[0], nso, Cwp[0], n_p, 0.0,
                    AmJp[0], n_p);
#pragma omp parallel for
            for (int p = 0; p < np; p++) {
                C_DGEMM('T', 'N', n_p, n_p, nso, 1.0, Cwp[0], n_p, AmJp[p], n_p, 0.0,
                        Wp[pstart + p], n_p);
                for (int t = 0; t < n_slots_; t++) {
                    if (!Yp[t]) continue;
                    C_DGEMM('T', 'N', n_p, n_p, nso, 1.0, family_->slots[t].CY->pointer()[0], n_p,
                            AmJp[p], n_p, 0.0, Yp[t][pstart + p], n_p);
                }
            }
        }

        // > Single-density path: (A|mn) Dt_mn -> c_A < //
        if (do_J_ && !window) {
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
                stripes_->write_rows(s.unit, s.entry, pstart, np, Aijp[0]);
            }
        }
    }
}
void DFJKGrad::build_Amn_lr_terms() {
    if (!do_wK_) return;

    // => Sizing <= //

    int nso = primary_->nbf();
    int naux = auxiliary_->nbf();
    const bool window = static_cast<bool>(family_);

    // Single-density path: one K stream per spin.
    const std::vector<KStream> streams =
        (window ? std::vector<KStream>() : k_streams(Ca_, Cb_, unit_a_, unit_b_));
    int na_max = 0;
    for (const auto& s : streams) na_max = std::max(na_max, s.nmo);

    // Window path: the raw erf window tensors, (A|w|mJ) block-local.
    const int n_p = (window ? family_->Ncore + family_->nact : 0);
    const size_t np2 = n_p * (size_t)n_p;
    double** Cwp = nullptr;
    std::vector<double**> Yp(n_slots_, nullptr);
    if (window) {
        Cwp = family_->C_win->pointer();
        win_Ww_ = std::make_shared<Matrix>("(A|w|IJ)", naux, np2);
        win_Yw_.assign(n_slots_, nullptr);
        for (int t = 0; t < n_slots_; t++) {
            if (!family_->slots[t].CY) continue;
            win_Yw_[t] = std::make_shared<Matrix>("(A|w|I~J)", naux, np2);
            Yp[t] = win_Yw_[t]->pointer();
        }
    }

    // => Integrals <= //

    auto rifactory = std::make_shared<IntegralFactory>(auxiliary_, BasisSet::zero_ao_basis_set(), primary_, primary_);
    std::vector<std::shared_ptr<TwoBodyAOInt>> eri;
    for (int t = 0; t < df_ints_num_threads_; t++) {
        eri.push_back(std::shared_ptr<TwoBodyAOInt>(rifactory->erf_eri(omega_)));
    }

    const std::vector<std::pair<int, int>>& shell_pairs = eri[0]->shell_pairs();
    int npairs = shell_pairs.size();

    // => Memory Constraints <= //

    int max_rows;
    int maxP = auxiliary_->max_function_per_shell();
    size_t row_cost = 0L;
    row_cost += nso * (size_t)nso;
    row_cost += nso * (size_t)na_max;
    row_cost += na_max * (size_t)na_max;
    row_cost += nso * (size_t)n_p;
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

    SharedMatrix Amn;
    SharedMatrix Ami;
    SharedMatrix Aij;
    SharedMatrix AmJ;

    double** Amnp;
    double** Amip = nullptr;
    double** Aijp = nullptr;
    double** AmJp = nullptr;

    Amn = std::make_shared<Matrix>("Amn", max_rows, nso * (size_t)nso);
    Amnp = Amn->pointer();
    if (na_max > 0) {
        Ami = std::make_shared<Matrix>("Ami", max_rows, nso * (size_t)na_max);
        Aij = std::make_shared<Matrix>("Aij", max_rows, na_max * (size_t)na_max);
        Amip = Ami->pointer();
        Aijp = Aij->pointer();
    }
    if (window) {
        AmJ = std::make_shared<Matrix>("AmJ", max_rows, nso * (size_t)n_p);
        AmJp = AmJ->pointer();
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

        // > Window: (A|w|IJ) = C_win^T (A|w|mJ), (A|w|I~J) = CY_t^T (A|w|mJ) per slot < //
        if (window) {
            double** Wp = win_Ww_->pointer();
            C_DGEMM('N', 'N', np * (size_t)nso, n_p, nso, 1.0, Amnp[0], nso, Cwp[0], n_p, 0.0,
                    AmJp[0], n_p);
#pragma omp parallel for
            for (int p = 0; p < np; p++) {
                C_DGEMM('T', 'N', n_p, n_p, nso, 1.0, Cwp[0], n_p, AmJp[p], n_p, 0.0,
                        Wp[pstart + p], n_p);
                for (int t = 0; t < n_slots_; t++) {
                    if (!Yp[t]) continue;
                    C_DGEMM('T', 'N', n_p, n_p, nso, 1.0, family_->slots[t].CY->pointer()[0], n_p,
                            AmJp[p], n_p, 0.0, Yp[t][pstart + p], n_p);
                }
            }
        }

        // > Single-density path: (A|w|ij) per K stream < //
        for (const auto& s : streams) {
            const int nmo = s.nmo;
            double** Cp = s.C->pointer();

            // > (A|mn) C_ni -> (A|mi) < //
            C_DGEMM('N', 'N', np * (size_t)nso, nmo, nso, 1.0, Amnp[0], nso, Cp[0], nmo, 0.0,
                    Amip[0], na_max);

            // > (A|mi) C_mj -> (A|ij) < //
#pragma omp parallel for
            for (int p = 0; p < np; p++) {
                C_DGEMM('T', 'N', nmo, nmo, nso, 1.0, Amip[p], na_max, Cp[0], nmo, 0.0,
                        &Aijp[0][p * (size_t)nmo * nmo], nmo);
            }

            // > Stripe < //
            stripes_->write_rows(s.unit, s.entry_w, pstart, np, Aijp[0]);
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
        // condition number.
        SharedMatrix W_raw = (debug_ >= 1 && win_W_) ? win_W_->clone() : nullptr;
        auto fit = [&](SharedMatrix& T) {
            if (!T) return;
            const size_t cols = T->colspi()[0];
            auto half = std::make_shared<Matrix>(T->name(), naux, cols);
            auto out = std::make_shared<Matrix>(T->name(), naux, cols);
            C_DGEMM('N', 'N', naux, cols, naux, 1.0, Jhp[0], naux, T->pointer()[0], cols, 0.0,
                    half->pointer()[0], cols);
            C_DGEMM('N', 'N', naux, cols, naux, 1.0, Jhp[0], naux, half->pointer()[0], cols, 0.0,
                    out->pointer()[0], cols);
            T = out;
        };
        fit(win_W_);
        fit(win_Ww_);
        for (auto& Y : win_Y_) fit(Y);
        for (auto& Y : win_Yw_) fit(Y);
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
                            residual(win_W_), residual(W_inv));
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

    for (const auto& s : k_streams(Ca_, Cb_, unit_a_, unit_b_)) {
        stripes_->metric_transform(s.unit, s.entry, Jp, chunk_cols);
        if (do_wK_) stripes_->metric_transform(s.unit, s.entry_w, Jp, chunk_cols);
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
    const JKGradWindowFamily& fam = *family_;
    const int naux = auxiliary_->nbf();
    const int Ncore = fam.Ncore;
    const int nact = fam.nact;
    const int n_p = Ncore + nact;
    const size_t np2 = n_p * (size_t)n_p;
    const size_t na2 = nact * (size_t)nact;
    const int nL = static_cast<int>(fam.occ_a.size());
    const bool need_K = do_K_ || do_wK_;

    win_MJ_.assign(n_slots_, nullptr);
    win_NJ_.assign(n_slots_, nullptr);
    win_MK_.assign(n_slots_, nullptr);
    win_NK_.assign(n_slots_, nullptr);
    win_MwK_.assign(n_slots_, nullptr);
    win_NwK_.assign(n_slots_, nullptr);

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

    // naux x n_p^2 tensor helpers.
    auto diag_of = [&](const SharedMatrix& T) {
        auto out = std::make_shared<Matrix>("diag", naux, n_p);
        double** Tp = T->pointer();
        double** Op = out->pointer();
        for (int A = 0; A < naux; A++)
            for (int I = 0; I < n_p; I++) Op[A][I] = Tp[A][I * (size_t)n_p + I];
        return out;
    };
    auto active_of = [&](const SharedMatrix& T) {
        auto out = std::make_shared<Matrix>("active", naux, na2);
        double** Tp = T->pointer();
        double** Op = out->pointer();
        for (int A = 0; A < naux; A++)
            for (int i = 0; i < nact; i++)
                for (int j = 0; j < nact; j++)
                    Op[A][i * (size_t)nact + j] = Tp[A][(Ncore + i) * (size_t)n_p + Ncore + j];
        return out;
    };
    auto hadamard = [&](const SharedMatrix& T, const std::vector<double>& Om) {
        auto out = std::make_shared<Matrix>("T o Om", naux, np2);
        double** Tp = T->pointer();
        double** Op = out->pointer();
        for (int A = 0; A < naux; A++)
            for (size_t IJ = 0; IJ < np2; IJ++) Op[A][IJ] = Tp[A][IJ] * Om[IJ];
        return out;
    };
    // X^A <- X^A + (X^A)^T per aux row.
    auto add_transposed = [&](const SharedMatrix& X) {
        double** Xp = X->pointer();
        for (int A = 0; A < naux; A++)
            for (int I = 0; I < n_p; I++)
                for (int J = I; J < n_p; J++) {
                    const double s = Xp[A][I * (size_t)n_p + J] + Xp[A][J * (size_t)n_p + I];
                    Xp[A][I * (size_t)n_p + J] = s;
                    Xp[A][J * (size_t)n_p + I] = s;
                }
    };
    const SharedMatrix W = win_W_;
    const SharedMatrix Wd = diag_of(W);
    const SharedMatrix Wact = active_of(W);

    for (int t = 0; t < n_slots_; t++) {
        const auto& sl = fam.slots[t];
        const SharedMatrix Y = win_Y_[t];
        const SharedMatrix Yw = (do_wK_ ? win_Yw_[t] : nullptr);
        const bool has_z = static_cast<bool>(Y);
        const bool has_car = !sl.carriers.empty();
        const bool has_tile = static_cast<bool>(sl.tile);
        bool has_c = false;
        for (int L = 0; L < nL; L++) has_c = has_c || (sl.C_eff[L] != 0.0);
        const bool hasK = has_c || has_z || has_car;
        if (!(hasK || has_tile)) continue;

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

        const SharedMatrix Yd = (has_z ? diag_of(Y) : nullptr);

        // => Coulomb: MJ, NJ and V^J <= //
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
            auto MJ = std::make_shared<Matrix>("MJ", naux, np2);
            {
                double** Mp = MJ->pointer();
                double** dp = MJd->pointer();
                for (int A = 0; A < naux; A++) {
                    for (int I = 0; I < n_p; I++) Mp[A][I * (size_t)n_p + I] = dp[A][I];
                    if (!MJc) continue;
                    double** cp = MJc->pointer();
                    for (int i = 0; i < nact; i++)
                        for (int j = 0; j < nact; j++)
                            Mp[A][(Ncore + i) * (size_t)n_p + Ncore + j] += cp[A][i * (size_t)nact + j];
                }
            }
            win_MJ_[t] = MJ;
            if (has_z) {
                auto NJd = std::make_shared<Matrix>("NJd", naux, n_p);
                C_DGEMM('N', 'N', naux, n_p, n_p, 1.0, Wd->pointer()[0], n_p, T1.data(), n_p, 0.0,
                        NJd->pointer()[0], n_p);
                auto NJ = std::make_shared<Matrix>("NJ", naux, np2);
                double** Np = NJ->pointer();
                double** dp = NJd->pointer();
                for (int A = 0; A < naux; A++)
                    for (int I = 0; I < n_p; I++) Np[A][I * (size_t)n_p + I] = dp[A][I];
                win_NJ_[t] = NJ;
            }
            auto VJ = std::make_shared<Matrix>("Coulomb", naux, naux);
            C_DGEMM('N', 'T', naux, naux, n_p, 1.0, MJd->pointer()[0], n_p, Wd->pointer()[0], n_p,
                    0.0, VJ->pointer()[0], naux);
            if (has_z || has_car)
                C_DGEMM('N', 'T', naux, naux, n_p, 1.0, Wd->pointer()[0], n_p, Zt->pointer()[0],
                        n_p, 1.0, VJ->pointer()[0], naux);
            if (has_tile)
                C_DGEMM('N', 'T', naux, naux, na2, 1.0, G->pointer()[0], na2, Wact->pointer()[0],
                        na2, 1.0, VJ->pointer()[0], naux);
            VJ->hermitivitize();
            ab_J_[t] = VJ;
        }

        if (!(need_K && hasK)) continue;

        // => Exchange factors of one integral kind (plain or erf) <= //
        struct KindFactors {
            SharedMatrix M, N, Q2;
        };
        auto MKc_of = [&](const SharedMatrix& Wk) {
            auto out = std::make_shared<Matrix>("MKc", naux, np2);
            double** Wp = Wk->pointer();
            double** Op = out->pointer();
            for (int A = 0; A < naux; A++)
                for (int i = 0; i < nact; i++)
                    for (int J = 0; J < n_p; J++) {
                        double s = 0.0;
                        for (int k = 0; k < nact; k++)
                            s += T3[(i * (size_t)nact + k) * n_p + J] * Wp[A][(Ncore + k) * (size_t)n_p + J];
                        Op[A][(Ncore + i) * (size_t)n_p + J] = s;
                    }
            return out;
        };
        auto kind = [&](const SharedMatrix& Wk, const SharedMatrix& Yk) {
            KindFactors f;
            f.M = hadamard(Wk, OmK);
            if (has_z || has_car) {
                const SharedMatrix Yz = (has_z ? hadamard(Yk, OmZ) : nullptr);
                auto Q1 = std::make_shared<Matrix>("Q1", naux, np2);
                if (Yz) Q1->add(Yz);
                if (has_car) Q1->add(MKc_of(Wk));
                f.Q2 = Q1->clone();
                if (Yz) f.Q2->add(Yz);
                add_transposed(Q1);
                f.M->add(Q1);
            }
            if (has_z) f.N = hadamard(Wk, OmZ);
            return f;
        };
        KindFactors k = kind(W, Y);
        win_MK_[t] = k.M;
        win_NK_[t] = k.N;
        if (do_K_) {
            // V^K = herm[ (OmK o W + Q2) W^T + W Q2^T ] is the symmetric rank-2k update
            // 0.5 [ (OmK o W + 2 Q2) W^T + W (OmK o W + 2 Q2)^T ].
            auto L1 = hadamard(W, OmK);
            if (k.Q2) L1->axpy(2.0, k.Q2);
            auto V = std::make_shared<Matrix>("Exchange", naux, naux);
            C_DSYR2K('U', 'N', naux, np2, 0.5, L1->pointer()[0], np2, W->pointer()[0], np2, 0.0,
                     V->pointer()[0], naux);
            V->copy_upper_to_lower();
            ab_K_[t] = V;
        }
        if (do_wK_) {
            // V^wK = herm[ (OmK o W + Q2) Ww^T + W Q2w^T ].
            KindFactors kw = kind(win_Ww_, Yw);
            win_MwK_[t] = kw.M;
            win_NwK_[t] = kw.N;
            auto L1 = hadamard(W, OmK);
            if (k.Q2) L1->add(k.Q2);
            auto V = std::make_shared<Matrix>("Exchange,LR", naux, naux);
            C_DGEMM('N', 'T', naux, naux, np2, 1.0, L1->pointer()[0], np2, win_Ww_->pointer()[0], np2,
                    0.0, V->pointer()[0], naux);
            if (kw.Q2)
                C_DGEMM('N', 'T', naux, naux, np2, 1.0, W->pointer()[0], np2, kw.Q2->pointer()[0],
                        np2, 1.0, V->pointer()[0], naux);
            V->hermitivitize();
            ab_wK_[t] = V;
        }
    }
}

void DFJKGrad::build_AB_x_terms()
{
    // One metric-derivative sweep over every slot's aux-space densities,
    // keyed "<kind> <slot>"; replaces slot_gradients_[slot][kind] (keeping
    // its display name). Slots without content keep their zero matrices.
    std::map<std::string, SharedMatrix> densities;

    for (int slot = 0; slot < n_slots_; slot++) {
        const std::string tag = " " + std::to_string(slot);
        if (ab_J_[slot]) densities["Coulomb" + tag] = ab_J_[slot];
        if (ab_K_[slot]) densities["Exchange" + tag] = ab_K_[slot];
        if (ab_wK_[slot]) densities["Exchange,LR" + tag] = ab_wK_[slot];
    }

    auto results = mints_->metric_grad(densities, "DF_BASIS_SCF");

    for (int slot = 0; slot < n_slots_; slot++) {
        const std::string tag = " " + std::to_string(slot);
        for (const char* kind : {"Coulomb", "Exchange", "Exchange,LR"}) {
            auto it = results.find(kind + tag);
            if (it == results.end()) continue;
            it->second->set_name(slot_gradients_[slot].at(kind)->name());
            slot_gradients_[slot][kind] = it->second;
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

    // => Slot content (compact lists; -1 in the index maps marks no content) <= //

    std::vector<int> j_slots, k_slots, w_slots;
    std::vector<int> j_of(n_slots_, -1), k_of(n_slots_, -1), w_of(n_slots_, -1);
    if (window) {
        for (int s = 0; s < n_slots_; s++) {
            if (win_MJ_[s]) { j_of[s] = j_slots.size(); j_slots.push_back(s); }
            if (win_MK_[s]) { k_of[s] = k_slots.size(); k_slots.push_back(s); }
            if (win_MwK_[s]) { w_of[s] = w_slots.size(); w_slots.push_back(s); }
        }
    } else {
        if (do_J_) { j_of[0] = 0; j_slots.push_back(0); }
        if ((do_K_ || do_wK_) && !streams.empty()) { k_of[0] = 0; k_slots.push_back(0); }
        if (do_wK_ && !streams.empty()) { w_of[0] = 0; w_slots.push_back(0); }
    }
    const int nJ = static_cast<int>(j_slots.size());
    const int nK = static_cast<int>(k_slots.size());
    const int nW = static_cast<int>(w_slots.size());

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
    if (do_wK_) {
        omega_eri[0] = std::shared_ptr<TwoBodyAOInt>(rifactory->erf_eri(omega_, 1));
    }
    for (int t = 1; t < df_ints_num_threads_; t++) {
        eri[t] = std::shared_ptr<TwoBodyAOInt>(eri.front()->clone());
        if (do_wK_) {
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
        row_cost += nJ * (nso * (size_t)nso);
        row_cost += (nK + nW) * (nso * (size_t)nso);
        if ((do_K_ || do_wK_) && !streams.empty()) {
            row_cost += nso * (size_t)nso;
            row_cost += nso * (size_t)na_max;
            row_cost += na_max * (size_t)na_max;
        }
        row_cost += nso * (size_t)(2 * n_p);
        if (row_cost == 0L) row_cost = nso * (size_t)nso;
        size_t rows = block_memory() / row_cost;
        rows = (rows > naux ? naux : rows);
        // Window path: no stripes are re-read per block, so beyond a few hundred aux rows a
        // larger block only grows the (rows x nso^2) slot buffers; the block DGEMMs are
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

    // => Temporary Buffers (per slot with content) <= //

    std::vector<SharedMatrix> Jmn(nJ), Kmn(nK), wKmn(nW);
    std::vector<double**> Jmnp(nJ), Kmnp(nK), wKmnp(nW);
    SharedMatrix Ami;
    SharedMatrix Aij;
    double** Amip = nullptr;
    double** Aijp = nullptr;

    for (int a = 0; a < nJ; a++) {
        Jmn[a] = std::make_shared<Matrix>("Jmn", max_rows, nso * (size_t)nso);
        Jmnp[a] = Jmn[a]->pointer();
    }
    for (int a = 0; a < nK; a++) {
        Kmn[a] = std::make_shared<Matrix>("Kmn", max_rows, nso * (size_t)nso);
        Kmnp[a] = Kmn[a]->pointer();
    }
    for (int a = 0; a < nW; a++) {
        wKmn[a] = std::make_shared<Matrix>("wKmn", max_rows, nso * (size_t)nso);
        wKmnp[a] = wKmn[a]->pointer();
    }
    if ((do_K_ || do_wK_) && na_max > 0) {
        Ami = std::make_shared<Matrix>("Ami", max_rows, nso * (size_t)na_max);
        Aij = std::make_shared<Matrix>("Aij", max_rows, na_max * (size_t)na_max);
        Amip = Ami->pointer();
        Aijp = Aij->pointer();
    }
    // Window path: the stacked rows T^A = F B^A of a block, (np nso) x width.
    SharedMatrix Tst;
    double** Tstp = nullptr;
    if (window) {
        Tst = std::make_shared<Matrix>("T", max_rows, nso * (size_t)(2 * n_p));
        Tstp = Tst->pointer();
    }

    // => Temporary Gradients (per thread, per slot with content) <= //

    std::vector<std::vector<SharedMatrix>> Jtemps(df_ints_num_threads_);
    std::vector<std::vector<SharedMatrix>> Ktemps(df_ints_num_threads_);
    std::vector<std::vector<SharedMatrix>> wKtemps(df_ints_num_threads_);
    std::vector<std::vector<double**>> Jtp(df_ints_num_threads_);
    std::vector<std::vector<double**>> Ktp(df_ints_num_threads_);
    std::vector<std::vector<double**>> wKtp(df_ints_num_threads_);
    for (int t = 0; t < df_ints_num_threads_; t++) {
        for (int a = 0; a < nJ; a++) Jtemps[t].push_back(std::make_shared<Matrix>("Jtemp", natom, 3));
        for (int a = 0; a < nK; a++) Ktemps[t].push_back(std::make_shared<Matrix>("Ktemp", natom, 3));
        for (int a = 0; a < nW; a++) wKtemps[t].push_back(std::make_shared<Matrix>("wKtemp", natom, 3));
        for (int a = 0; a < nJ; a++) Jtp[t].push_back(Jtemps[t][a]->pointer());
        for (int a = 0; a < nK; a++) Ktp[t].push_back(Ktemps[t][a]->pointer());
        for (int a = 0; a < nW; a++) wKtp[t].push_back(wKtemps[t][a]->pointer());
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
    if (do_K_ || do_wK_) {
        for (const auto& s : streams)
            transforms.push_back({s.unit, s.entry, s.C->pointer(), (size_t)s.nmo, Kmnp[0], s.factor});
    }
    if (do_wK_) {
        for (const auto& s : streams)
            transforms.push_back({s.unit, s.entry_w, s.C->pointer(), (size_t)s.nmo, wKmnp[0], s.factor});
    }
    SharedMatrix Tmn;
    double** Tmnp = nullptr;
    if (!transforms.empty()) {
        Tmn = std::make_shared<Matrix>("Tmn", max_rows, nso * (size_t)nso);
        Tmnp = Tmn->pointer();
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

        // => J_mn^A / K_mn^A <= //

        // Window path: per slot and kind, T^A = [C_win M^A + CY N^A | C_win N^{A T}]
        // per aux row, then one block-wide DGEMM against F_t^T = [C_win | CY]^T
        // (C_win M^A and C_win alone without a response).
        if (window) {
            timer_on("JKGrad: Amnx window form");
            auto form = [&](const SharedMatrix& M, const SharedMatrix& N, int slot, double** out) {
                double** Mp = M->pointer();
                double** Np = (N ? N->pointer() : nullptr);
                double** CYp = (N ? family_->slots[slot].CY->pointer() : nullptr);
                double** Fp = (N ? Fst[slot]->pointer() : Cwp);
                const int width = (N ? 2 * n_p : n_p);
#pragma omp parallel for
                for (int p = 0; p < np; p++) {
                    double* Tp = Tstp[0] + p * (size_t)nso * width;
                    C_DGEMM('N', 'N', nso, n_p, n_p, 1.0, Cwp[0], n_p, Mp[pstart + p], n_p, 0.0,
                            Tp, width);
                    if (!Np) continue;
                    C_DGEMM('N', 'N', nso, n_p, n_p, 1.0, CYp[0], n_p, Np[pstart + p], n_p, 1.0,
                            Tp, width);
                    C_DGEMM('N', 'T', nso, n_p, n_p, 1.0, Cwp[0], n_p, Np[pstart + p], n_p, 0.0,
                            Tp + n_p, width);
                }
                C_DGEMM('N', 'T', np * (size_t)nso, nso, width, 1.0, Tstp[0], width, Fp[0], width,
                        0.0, out[0], nso);
            };
            for (int a = 0; a < nJ; a++) form(win_MJ_[j_slots[a]], win_NJ_[j_slots[a]], j_slots[a], Jmnp[a]);
            for (int a = 0; a < nK; a++) form(win_MK_[k_slots[a]], win_NK_[k_slots[a]], k_slots[a], Kmnp[a]);
            for (int a = 0; a < nW; a++) form(win_MwK_[w_slots[a]], win_NwK_[w_slots[a]], w_slots[a], wKmnp[a]);
            timer_off("JKGrad: Amnx window form");
        }

        // Single-density path: Jmn^A = d_A Dt_mn; Kmn^A / wKmn^A from the fitted
        // stripes back-transformed with the occupied orbitals.
        if (!window) {
            if (do_J_) {
                Jmn[0]->zero();
                C_DGER(np, nso * (size_t)nso, 1.0, &dvec_->pointer()[pstart], 1, Dt_->pointer()[0], 1,
                       Jmnp[0][0], nso * (size_t)nso);
            }
            for (int a = 0; a < nK; a++) Kmn[a]->zero();
            for (int a = 0; a < nW; a++) wKmn[a]->zero();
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

            const auto& buffers = eri[thread]->buffers();
            const double* Px = buffers[0];
            const double* Py = buffers[1];
            const double* Pz = buffers[2];
            const double* Mx = buffers[3];
            const double* My = buffers[4];
            const double* Mz = buffers[5];
            const double* Nx = buffers[6];
            const double* Ny = buffers[7];
            const double* Nz = buffers[8];

            double perm = (M == N ? 1.0 : 2.0);

            for (int p = 0; p < nP; p++) {
                for (int m = 0; m < nM; m++) {
                    for (int n = 0; n < nN; n++) {
                        const size_t mn = (m + oM) * (size_t)nso + (n + oN);

                        //  J^x = (A|pq)^x J_pq^A, per slot
                        for (int a = 0; a < nJ; a++) {
                            double Ival = 1.0 * perm * Jmnp[a][p + oP][mn];
                            double** g = Jtp[thread][a];
                            g[aP][0] += Ival * (*Px);
                            g[aP][1] += Ival * (*Py);
                            g[aP][2] += Ival * (*Pz);
                            g[aM][0] += Ival * (*Mx);
                            g[aM][1] += Ival * (*My);
                            g[aM][2] += Ival * (*Mz);
                            g[aN][0] += Ival * (*Nx);
                            g[aN][1] += Ival * (*Ny);
                            g[aN][2] += Ival * (*Nz);
                        }

                        //  K^x = (A|pq)^x (A|pq), per slot
                        if (do_K_) {
                            for (int a = 0; a < nK; a++) {
                                double Kval = 1.0 * perm * Kmnp[a][p + oP][mn];
                                double** g = Ktp[thread][a];
                                g[aP][0] += Kval * (*Px);
                                g[aP][1] += Kval * (*Py);
                                g[aP][2] += Kval * (*Pz);
                                g[aM][0] += Kval * (*Mx);
                                g[aM][1] += Kval * (*My);
                                g[aM][2] += Kval * (*Mz);
                                g[aN][0] += Kval * (*Nx);
                                g[aN][1] += Kval * (*Ny);
                                g[aN][2] += Kval * (*Nz);
                            }
                        }

                        // wK^x = 0.5 * (A|pq)^x (A|w|pq), per slot
                        for (int a = 0; a < nW; a++) {
                            double wKval = 0.5 * perm * wKmnp[a][p + oP][mn];
                            double** g = wKtp[thread][a];
                            g[aP][0] += wKval * (*Px);
                            g[aP][1] += wKval * (*Py);
                            g[aP][2] += wKval * (*Pz);
                            g[aM][0] += wKval * (*Mx);
                            g[aM][1] += wKval * (*My);
                            g[aM][2] += wKval * (*Mz);
                            g[aN][0] += wKval * (*Nx);
                            g[aN][1] += wKval * (*Ny);
                            g[aN][2] += wKval * (*Nz);
                        }

                        Px++;
                        Py++;
                        Pz++;
                        Mx++;
                        My++;
                        Mz++;
                        Nx++;
                        Ny++;
                        Nz++;
                    }
                }
            }

            //  wK^x = 0.5 * (A|w|pq)^x (A|pq), per slot (Kmn^A is formed
            //  under do_wK even without do_K)
            if (do_wK_) {
                omega_eri[thread]->compute_shell_deriv1(P, 0, M, N);
                const auto buffers = omega_eri[thread]->buffers();
                const double* Px = buffers[0];
                const double* Py = buffers[1];
                const double* Pz = buffers[2];
                const double* Mx = buffers[3];
                const double* My = buffers[4];
                const double* Mz = buffers[5];
                const double* Nx = buffers[6];
                const double* Ny = buffers[7];
                const double* Nz = buffers[8];

                for (int p = 0; p < nP; p++) {
                    for (int m = 0; m < nM; m++) {
                        for (int n = 0; n < nN; n++) {
                            const size_t mn = (m + oM) * (size_t)nso + (n + oN);
                            for (int a = 0; a < nW; a++) {
                                double wKval = 0.5 * perm * Kmnp[k_of[w_slots[a]]][p + oP][mn];
                                double** g = wKtp[thread][a];
                                g[aP][0] += wKval * (*Px);
                                g[aP][1] += wKval * (*Py);
                                g[aP][2] += wKval * (*Pz);
                                g[aM][0] += wKval * (*Mx);
                                g[aM][1] += wKval * (*My);
                                g[aM][2] += wKval * (*Mz);
                                g[aN][0] += wKval * (*Nx);
                                g[aN][1] += wKval * (*Ny);
                                g[aN][2] += wKval * (*Nz);
                            }
                            Px++;
                            Py++;
                            Pz++;
                            Mx++;
                            My++;
                            Mz++;
                            Nx++;
                            Ny++;
                            Nz++;
                        }
                    }
                }
            }
        }
        timer_off("JKGrad: Amnx integrals");
    }

    // => Temporary Gradient Reduction <= //
    // j_slots[a]/k_slots[a]/w_slots[a] map the compact index a back to its
    // slot; adds per-thread partials onto slot_gradients_, which already
    // holds the metric-derivative term.

    for (int t = 0; t < df_ints_num_threads_; t++) {
        for (int a = 0; a < nJ; a++)
            slot_gradients_[j_slots[a]].at("Coulomb")->add(Jtemps[t][a]);
        if (do_K_)
            for (int a = 0; a < nK; a++)
                slot_gradients_[k_slots[a]].at("Exchange")->add(Ktemps[t][a]);
        for (int a = 0; a < nW; a++)
            slot_gradients_[w_slots[a]].at("Exchange,LR")->add(wKtemps[t][a]);
    }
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

    auto dAa_ij = std::make_shared<Matrix>("dAij[x][A,i,j] = (mn|A)^x C[m][i] C[n][j]",  3*natoms, np*na*na);
    double **dAa_ijp = dAa_ij->pointer();
    auto dAb_ij = std::make_shared<Matrix>("dAij[x][A,i,j] = (mn|A)^x C[m][i] C[n][j]",  3*natoms, np*nb*nb);
    double **dAb_ijp = dAb_ij->pointer();

    auto d = std::make_shared<Vector>("d[A] = Minv[A][B] C[B]", np);
    double *dp = d->pointer();
    auto dd = std::make_shared<Matrix>("dd[x][B] = dc[x][A] Minv[A][B]", 3*natoms, np);
    double **ddp = dd->pointer();
    auto de = std::make_shared<Matrix>("de[x][A] = (A|B)^x d[B] ", 3*natoms, np);
    double **dep = de->pointer();
    auto dea_ij = std::make_shared<Matrix>("deij[x][A,i,j] = (A|B)^x Bij[B,i,j]", 3*natoms, np*na*na);
    double **dea_ijp = dea_ij->pointer();
    auto deb_ij = std::make_shared<Matrix>("deij[x][A,i,j] = (A|B)^x Bij[B,i,j]", 3*natoms, np*nb*nb);
    double **deb_ijp = deb_ij->pointer();

    // Build some integral factories
    auto Pmnfactory = std::make_shared<IntegralFactory>(auxiliary_, BasisSet::zero_ao_basis_set(), primary_, primary_);
    auto PQfactory = std::make_shared<IntegralFactory>(auxiliary_, BasisSet::zero_ao_basis_set(), auxiliary_,
                                                       BasisSet::zero_ao_basis_set());
    std::shared_ptr<TwoBodyAOInt> Pmnint(Pmnfactory->eri(2));
    std::shared_ptr<TwoBodyAOInt> PQint(PQfactory->eri(2));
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

    for (int P = 0; P < nauxshell; ++P) {
        int nP = auxiliary_->shell(P).nfunction();
        int oP = auxiliary_->shell(P).function_index();
        for (int M = 0; M < nshell; ++M) {
            int nM = primary_->shell(M).nfunction();
            int oM = primary_->shell(M).function_index();
            for (int N = 0; N < nshell; ++N) {
                int nN = primary_->shell(N).nfunction();
                int oN = primary_->shell(N).function_index();

                Pmnint->compute_shell(P, 0, M, N);
                const double* buffer = Pmnint->buffer();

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
    auto Ta = std::make_shared<Matrix>("Ta", maxp, maxm*na);
    double **Tap = Ta->pointer();
    auto Tb = std::make_shared<Matrix>("Tb", maxp, maxm*nb);
    double **Tbp = Tb->pointer();

    for (int P = 0; P < nauxshell; ++P) {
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

                Pmnint->compute_shell_deriv1(P, 0, M, N);
                const auto& buffers = Pmnint->buffers();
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

    for (int P = 0; P < nauxshell; ++P) {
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

            PQint->compute_shell_deriv1(P, 0, Q, 0);
            const auto& buffers = PQint->buffers();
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

    for (int P = 0; P < nauxshell; ++P) {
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

                Pmnint->compute_shell_deriv2(P, 0, M, N);
                const auto& buffers = Pmnint->buffers();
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

    for (int P = 0; P < nauxshell; ++P) {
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

            PQint->compute_shell_deriv2(P, 0, Q, 0);
            const auto& buffers = PQint->buffers();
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

    // => Set up per-slot gradients <= //
    int natom = primary_->molecule()->natom();
    gradients_.clear();
    for (int s = 0; s < n_slots_; s++) {
        const std::string tag = (s == 0 ? "" : " " + std::to_string(s));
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
        for (int s = 0; s < n_slots_; s++)
            slot_gradients_[s].at("Exchange,LR")->copy(vals["K"][s]);
    }

    gradients_ = slot_gradients_[0];
}
std::map<std::string, std::vector<SharedMatrix>> DirectJKGrad::compute1(
    std::vector<std::shared_ptr<TwoBodyAOInt>>& ints) {
    int nthreads = ints.size();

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
