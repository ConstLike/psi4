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
/// One (density, spin) K-side stream of the multi-density DF gradient: which
/// disk entries it owns, which orbitals transform it, and per output slot the
/// factor its quadratic contractions carry (the slot's wK, doubled for a
/// restricted set whose beta stream is skipped).
struct KStream {
    int d;
    size_t unit;
    std::string entry;
    std::string entry_w;
    SharedMatrix C;
    int nmo;
    std::vector<std::pair<int, double>> slot_factors;
};

std::vector<KStream> k_streams(const std::vector<JKGradDensitySet>& dens, size_t unit_a,
                               size_t unit_b) {
    std::vector<KStream> streams;
    for (int d = 0; d < static_cast<int>(dens.size()); d++) {
        const auto& ds = dens[d];
        const bool restricted = (ds.Ca == ds.Cb);
        const std::string tag = " " + std::to_string(d);
        auto factors = [&](double scale) {
            std::vector<std::pair<int, double>> f;
            for (const auto& sw : ds.slots) f.emplace_back(sw.slot, scale * sw.wK);
            return f;
        };
        if (ds.Ca->colspi()[0] > 0)
            streams.push_back({d, unit_a, "(A|ij)" + tag, "(A|w|ij)" + tag, ds.Ca,
                               ds.Ca->colspi()[0], factors(restricted ? 2.0 : 1.0)});
        if (!restricted && ds.Cb->colspi()[0] > 0)
            streams.push_back({d, unit_b, "(A|ij)" + tag, "(A|w|ij)" + tag, ds.Cb,
                               ds.Cb->colspi()[0], factors(1.0)});
    }
    return streams;
}

/// True when the stream feeds the slot.
bool stream_has_slot(const KStream& s, int slot) {
    for (const auto& f : s.slot_factors)
        if (f.first == slot) return true;
    return false;
}

/// True when the density set feeds the slot.
bool set_has_slot(const JKGradDensitySet& ds, int slot) {
    for (const auto& sw : ds.slots)
        if (sw.slot == slot) return true;
    return false;
}

/// True when an active tile feeds the slot.
bool tile_in_slot(const std::vector<JKGradActiveTile>& tiles, int slot) {
    for (const auto& t : tiles)
        if (t.slot == slot) return true;
    return false;
}

/// Symmetric Na^2 x Na^2 carrier weight matrix Ws of a tile: per carrier,
/// 0.25 w at every ((a, b)) with a in {(p,q), (q,p)}, b in {(r,s), (s,r)} and
/// at the transposed positions, so that for symmetric d^A
///   (d Ws)^A_xy    = sum_c w_c [d^A_rs E^{pq}_xy + d^A_pq E^{rs}_xy],
///   (d Ws d^T)_AB  = sum_c w_c [d^A_pq d^B_rs + d^A_rs d^B_pq].
SharedMatrix tile_weight_matrix(const JKGradActiveTile& tile) {
    const int na = tile.C_act->colspi()[0];
    const size_t na2 = na * (size_t)na;
    auto Ws = std::make_shared<Matrix>("Ws", na2, na2);
    double** Wp = Ws->pointer();
    for (const auto& c : tile.carriers) {
        const size_t a[2] = {c.p * (size_t)na + c.q, c.q * (size_t)na + c.p};
        const size_t b[2] = {c.r * (size_t)na + c.s, c.s * (size_t)na + c.r};
        const double w = 0.25 * c.weight;
        for (size_t ia : a)
            for (size_t ib : b) {
                Wp[ia][ib] += w;
                Wp[ib][ia] += w;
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

/// One cross-set K-side stream: the two mixed disk entries
/// (A|Uj) and (A|Vj), j over the K-paired source factor C2. wK is carried
/// verbatim (no restricted doubling: the pairing spin is explicit).
struct CrossKStream {
    int c;
    size_t unit;
    std::string entry_u;
    std::string entry_v;
    SharedMatrix U;
    SharedMatrix V;
    SharedMatrix C2;
    int m1;
    int n2;
    double wK;
    int slot;
};

std::vector<CrossKStream> cross_k_streams(const std::vector<JKGradCrossSet>& cross,
                                          size_t unit_a) {
    std::vector<CrossKStream> streams;
    for (int c = 0; c < static_cast<int>(cross.size()); c++) {
        const auto& cs = cross[c];
        if (cs.wK == 0.0) continue;
        const int m1 = cs.U->colspi()[0];
        const int n2 = cs.C2->colspi()[0];
        if (m1 == 0 || n2 == 0) continue;
        const std::string tag = " x" + std::to_string(c);
        streams.push_back({c, unit_a, "(A|Uj)" + tag, "(A|Vj)" + tag, cs.U, cs.V, cs.C2,
                           m1, n2, cs.wK, cs.slot});
    }
    return streams;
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
        // TODO: rename every DF case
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
void JKGrad::add_density(SharedMatrix Ca, SharedMatrix Cb, SharedMatrix Da, SharedMatrix Db,
                         SharedMatrix Dt, double weight) {
    add_density(0, Ca, Cb, Da, Db, Dt, weight, weight);
}
void JKGrad::add_density(int slot, SharedMatrix Ca, SharedMatrix Cb, SharedMatrix Da,
                         SharedMatrix Db, SharedMatrix Dt, double wJ, double wK) {
    add_density(Ca, Cb, Da, Db, Dt, {{slot, wJ, wK}});
}
void JKGrad::add_density(SharedMatrix Ca, SharedMatrix Cb, SharedMatrix Da, SharedMatrix Db,
                         SharedMatrix Dt, const std::vector<JKGradSlotWeight>& slots) {
    if (!(Ca && Cb && Da && Db && Dt))
        throw PSIEXCEPTION("JKGrad::add_density: incomplete density set");
    if (Cb->colspi()[0] > Ca->colspi()[0])
        throw PSIEXCEPTION("JKGrad::add_density: nb > na (swap spins at the call site)");
    if (slots.empty()) throw PSIEXCEPTION("JKGrad::add_density: no output slot");
    for (const auto& sw : slots)
        if (sw.slot < 0) throw PSIEXCEPTION("JKGrad::add_density: negative slot");
    density_sets_.push_back({Ca, Cb, Da, Db, Dt, slots});
}
void JKGrad::add_cross_density(int slot, SharedMatrix U, SharedMatrix V, SharedMatrix D1,
                               SharedMatrix C2, SharedMatrix D2s, SharedMatrix D2t,
                               double wJ, double wK) {
    if (slot < 0) throw PSIEXCEPTION("JKGrad::add_cross_density: negative slot");
    if (!D2t) throw PSIEXCEPTION("JKGrad::add_cross_density: D2t required");
    if (!D1 && !(U && V))
        throw PSIEXCEPTION("JKGrad::add_cross_density: need D1 or both factors U, V");
    if (static_cast<bool>(U) != static_cast<bool>(V))
        throw PSIEXCEPTION("JKGrad::add_cross_density: factors U, V come as a pair");
    if (U && U->colspi()[0] != V->colspi()[0])
        throw PSIEXCEPTION("JKGrad::add_cross_density: U, V column count mismatch");
    if (wK != 0.0 && !(U && V && C2 && D2s))
        throw PSIEXCEPTION("JKGrad::add_cross_density: wK != 0 requires U, V, C2, D2s");
    cross_sets_.push_back({U, V, D1, C2, D2s, D2t, wJ, wK, slot});
}
void JKGrad::add_active_tile(int slot, SharedMatrix C_act,
                             const std::vector<ActiveTileCarrier>& carriers) {
    if (slot < 0) throw PSIEXCEPTION("JKGrad::add_active_tile: negative slot");
    if (!C_act || C_act->colspi()[0] == 0)
        throw PSIEXCEPTION("JKGrad::add_active_tile: C_act required");
    if (carriers.empty()) throw PSIEXCEPTION("JKGrad::add_active_tile: no carriers");
    const int na = C_act->colspi()[0];
    for (const auto& c : carriers)
        if (c.p < 0 || c.q < 0 || c.r < 0 || c.s < 0 || c.p >= na || c.q >= na || c.r >= na ||
            c.s >= na)
            throw PSIEXCEPTION("JKGrad::add_active_tile: carrier index outside the tile");
    active_tiles_.push_back({C_act, carriers, slot});
}
void JKGrad::stage_densities() {
    dens_ = density_sets_;
    cross_ = cross_sets_;
    tiles_ = active_tiles_;
    if (dens_.empty() && cross_.empty() && tiles_.empty()) {
        if (!(Ca_ && Cb_ && Da_ && Db_ && Dt_)) throw PSIEXCEPTION("Occupation/Density not set");
        dens_.push_back({Ca_, Cb_, Da_, Db_, Dt_, {{0, 1.0, 1.0}}});
    }
    if (do_wK_ && !cross_.empty())
        throw PSIEXCEPTION("JKGrad: cross sets have no wK (LRC) path");
    // Dense D1 = (U V^T + V U^T)/2 for factored sets that did not supply it.
    for (auto& cs : cross_) {
        if (cs.D1 || !cs.U) continue;
        const int n = cs.U->rowspi()[0];
        auto D1 = std::make_shared<Matrix>("D1 cross", n, n);
        D1->gemm(false, true, 0.5, cs.U, cs.V, 0.0);
        D1->add(D1->transpose());
        cs.D1 = D1;
    }
    n_slots_ = 1;
    for (const auto& ds : dens_)
        for (const auto& sw : ds.slots) n_slots_ = std::max(n_slots_, sw.slot + 1);
    for (const auto& cs : cross_) n_slots_ = std::max(n_slots_, cs.slot + 1);
    for (const auto& t : tiles_) n_slots_ = std::max(n_slots_, t.slot + 1);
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
    unit_c_ = 107;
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

    stage_densities();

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

    // => Open temp files <= //
    psio_->open(unit_a_, PSIO_OPEN_NEW);
    psio_->open(unit_b_, PSIO_OPEN_NEW);
    psio_->open(unit_c_, PSIO_OPEN_NEW);

    // => Three-index intermediates: in core when they fit half the budget <= //
    stripes_ = std::make_unique<DFJKGradStripes>(psio_, auxiliary_->nbf());
    if (do_K_ || do_wK_) {
        for (const auto& s : k_streams(dens_, unit_a_, unit_b_)) {
            stripes_->declare(s.unit, s.entry, s.nmo * (size_t)s.nmo);
            if (do_wK_) stripes_->declare(s.unit, s.entry_w, s.nmo * (size_t)s.nmo);
        }
        for (const auto& x : cross_k_streams(cross_, unit_a_)) {
            stripes_->declare(x.unit, x.entry_u, x.m1 * (size_t)x.n2);
            stripes_->declare(x.unit, x.entry_v, x.m1 * (size_t)x.n2);
        }
    }
    stripes_->allocate(memory_ / 2);

    // => Gradient Construction: Get in there and kill 'em all! <= //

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
    timer_on("JKGrad: UV");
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

    // => Close temp files <= //
    stripes_.reset();
    psio_->close(unit_a_, 0);
    psio_->close(unit_b_, 0);
    psio_->close(unit_c_, 0);
}
size_t DFJKGrad::block_memory() const {
    const size_t held = (stripes_ ? stripes_->in_core_doubles() : 0);
    return (memory_ > held ? memory_ - held : 0);
}
void DFJKGrad::build_Amn_terms() {
    // => Sizing <= //

    int nso = primary_->nbf();
    int naux = auxiliary_->nbf();
    const int nd = static_cast<int>(dens_.size());
    const int nx = static_cast<int>(cross_.size());
    const auto streams = k_streams(dens_, unit_a_, unit_b_);
    const auto xstreams = cross_k_streams(cross_, unit_a_);
    int na_max = 0;
    for (const auto& s : streams) na_max = std::max(na_max, s.nmo);
    // Half-transform width and disk-entry width, covering the mixed entries.
    int mid_cols = na_max;
    size_t out_cols = na_max * (size_t)na_max;
    for (const auto& x : xstreams) {
        mid_cols = std::max(mid_cols, x.n2);
        out_cols = std::max(out_cols, x.m1 * (size_t)x.n2);
    }
    // Active tiles: half-transform width over the widest tile.
    const int nt = (do_J_ ? static_cast<int>(tiles_.size()) : 0);
    int tile_cols = 0;
    for (int t = 0; t < nt; t++) tile_cols = std::max(tile_cols, tiles_[t].C_act->colspi()[0]);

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
        row_cost += nso * (size_t)mid_cols;
        row_cost += out_cols;
    }
    row_cost += nso * (size_t)tile_cols;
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

    dvec_.clear();
    dvec_x1_.clear();
    dvec_x2_.clear();
    if (do_J_) {
        for (int d = 0; d < nd; d++) dvec_.push_back(std::make_shared<Vector>("c", naux));
        for (int c = 0; c < nx; c++) {
            dvec_x1_.push_back(std::make_shared<Vector>("c1", naux));
            dvec_x2_.push_back(std::make_shared<Vector>("c2", naux));
        }
    }

    SharedMatrix Amn;
    SharedMatrix Ami;
    SharedMatrix Aij;

    double** Amnp;
    double** Amip;
    double** Aijp;

    if (true) {
        Amn = std::make_shared<Matrix>("Amn", max_rows, nso * (size_t)nso);
        Amnp = Amn->pointer();
    }
    if ((do_K_ || do_wK_) && mid_cols > 0) {
        Ami = std::make_shared<Matrix>("Ami", max_rows, nso * (size_t)mid_cols);
        Aij = std::make_shared<Matrix>("Aij", max_rows, out_cols);
        Amip = Ami->pointer();
        Aijp = Aij->pointer();
    }

    // Tile half-transform (A|mx) and the per-tile (A|xy) kept in core.
    SharedMatrix Amx;
    double** Amxp = nullptr;
    tile_d_.clear();
    tile_G_.clear();
    if (nt > 0) {
        Amx = std::make_shared<Matrix>("Amx", max_rows, nso * (size_t)tile_cols);
        Amxp = Amx->pointer();
        for (int t = 0; t < nt; t++) {
            const int na = tiles_[t].C_act->colspi()[0];
            tile_d_.push_back(std::make_shared<Matrix>("(A|xy)", naux, na * (size_t)na));
        }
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

        // > (A|mn) Dt_mn -> c_A, per density; cross sets feed D1 and D2t < //
        if (do_J_) {
            for (int d = 0; d < nd; d++) {
                C_DGEMV('N', np, nso * (size_t)nso, 1.0, Amnp[0], nso * (size_t)nso,
                        dens_[d].Dt->pointer()[0], 1, 0.0, &dvec_[d]->pointer()[pstart], 1);
            }
            for (int c = 0; c < nx; c++) {
                C_DGEMV('N', np, nso * (size_t)nso, 1.0, Amnp[0], nso * (size_t)nso,
                        cross_[c].D1->pointer()[0], 1, 0.0, &dvec_x1_[c]->pointer()[pstart], 1);
                C_DGEMV('N', np, nso * (size_t)nso, 1.0, Amnp[0], nso * (size_t)nso,
                        cross_[c].D2t->pointer()[0], 1, 0.0, &dvec_x2_[c]->pointer()[pstart], 1);
            }
        }

        // > (A|xy) = C_act^T (A|mn) C_act per tile < //
        for (int t = 0; t < nt; t++) {
            const int na = tiles_[t].C_act->colspi()[0];
            double** Cp = tiles_[t].C_act->pointer();
            double** Tp = tile_d_[t]->pointer();
            C_DGEMM('N', 'N', np * (size_t)nso, na, nso, 1.0, Amnp[0], nso, Cp[0], na, 0.0,
                    Amxp[0], tile_cols);
#pragma omp parallel for
            for (int p = 0; p < np; p++) {
                C_DGEMM('T', 'N', na, na, nso, 1.0, Cp[0], na, Amxp[p], tile_cols, 0.0,
                        Tp[pstart + p], na);
            }
        }

        // > (A|ij) per K stream; the integral block is shared < //
        if (do_K_ || do_wK_) {
            for (size_t si = 0; si < streams.size(); si++) {
                const auto& s = streams[si];
                const int nmo = s.nmo;
                double** Cp = s.C->pointer();

                // > (A|mn) C_ni -> (A|mi) < //   (mid_cols row stride, nmo used)
                C_DGEMM('N', 'N', np * (size_t)nso, nmo, nso, 1.0, Amnp[0], nso, Cp[0], nmo, 0.0,
                        Amip[0], mid_cols);

                // > (A|mi) C_mj -> (A|ij) < //
#pragma omp parallel for
                for (int p = 0; p < np; p++) {
                    C_DGEMM('T', 'N', nmo, nmo, nso, 1.0, Amip[p], mid_cols, Cp[0], nmo, 0.0,
                            &Aijp[0][p * (size_t)nmo * nmo], nmo);
                }

                // > Stripe < //
                stripes_->write_rows(s.unit, s.entry, pstart, np, Aijp[0]);
            }

            // > (A|Uj)/(A|Vj) per cross stream; half-transform (A|mj) shared < //
            for (size_t xi = 0; xi < xstreams.size(); xi++) {
                const auto& x = xstreams[xi];
                double** C2p = x.C2->pointer();
                const size_t m1n2 = x.m1 * (size_t)x.n2;

                // > (A|mn) C2_nj -> (A|mj) < //
                C_DGEMM('N', 'N', np * (size_t)nso, x.n2, nso, 1.0, Amnp[0], nso, C2p[0], x.n2,
                        0.0, Amip[0], mid_cols);

                for (int side = 0; side < 2; side++) {
                    double** Fp = (side == 0 ? x.U : x.V)->pointer();

                    // > F_mi (A|mj) -> (A|ij~) < //
#pragma omp parallel for
                    for (int p = 0; p < np; p++) {
                        C_DGEMM('T', 'N', x.m1, x.n2, nso, 1.0, Fp[0], x.m1, Amip[p], mid_cols,
                                0.0, &Aijp[0][p * m1n2], x.n2);
                    }

                    // > Stripe < //
                    stripes_->write_rows(x.unit, (side == 0 ? x.entry_u : x.entry_v), pstart, np,
                                         Aijp[0]);
                }
            }
        }
    }
}
void DFJKGrad::build_Amn_lr_terms() {
    if (!do_wK_) return;

    // => Sizing <= //

    int nso = primary_->nbf();
    int naux = auxiliary_->nbf();
    const auto streams = k_streams(dens_, unit_a_, unit_b_);
    int na_max = 0;
    for (const auto& s : streams) na_max = std::max(na_max, s.nmo);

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

    double** Amnp;
    double** Amip;
    double** Aijp;

    Amn = std::make_shared<Matrix>("Amn", max_rows, nso * (size_t)nso);
    Ami = std::make_shared<Matrix>("Ami", max_rows, nso * (size_t)na_max);
    Aij = std::make_shared<Matrix>("Aij", max_rows, na_max * (size_t)na_max);

    Amnp = Amn->pointer();
    Amip = Ami->pointer();
    Aijp = Aij->pointer();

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

        // > (A|w|ij) per K stream < //
        for (size_t si = 0; si < streams.size(); si++) {
            const auto& s = streams[si];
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
    const int nd = static_cast<int>(dens_.size());
    const int nx = static_cast<int>(cross_.size());
    const auto streams = k_streams(dens_, unit_a_, unit_b_);
    const auto xstreams = cross_k_streams(cross_, unit_a_);

    // => Fitting Metric Full Inverse <= //

    auto metric = std::make_shared<FittingMetric>(auxiliary_, true);
    metric->form_full_eig_inverse(condition_);
    SharedMatrix J = metric->get_metric();
    double** Jp = J->pointer();

    // => d_A = (A|B)^{-1} c_B, per density (dvecs transformed in place) <= //
    if (do_J_) {
        auto d = std::make_shared<Vector>("d", naux);
        double* dp = d->pointer();
        for (int di = 0; di < nd; di++) {
            C_DGEMV('N', naux, naux, 1.0, Jp[0], naux, dvec_[di]->pointer(), 1, 0.0, dp, 1);
            C_DCOPY(naux, dp, 1, dvec_[di]->pointer(), 1);
        }
        for (int c = 0; c < nx; c++) {
            C_DGEMV('N', naux, naux, 1.0, Jp[0], naux, dvec_x1_[c]->pointer(), 1, 0.0, dp, 1);
            C_DCOPY(naux, dp, 1, dvec_x1_[c]->pointer(), 1);
            C_DGEMV('N', naux, naux, 1.0, Jp[0], naux, dvec_x2_[c]->pointer(), 1, 0.0, dp, 1);
            C_DCOPY(naux, dp, 1, dvec_x2_[c]->pointer(), 1);
        }
        // Tiles: d^A_xy = (A|B)^-1 (B|xy) in place, then G = d Ws.
        for (size_t t = 0; t < tile_d_.size(); t++) {
            const size_t na2 = tile_d_[t]->colspi()[0];
            auto dfit = std::make_shared<Matrix>("d_xy", naux, na2);
            C_DGEMM('N', 'N', naux, na2, naux, 1.0, Jp[0], naux, tile_d_[t]->pointer()[0], na2,
                    0.0, dfit->pointer()[0], na2);
            tile_d_[t] = dfit;
            auto Ws = tile_weight_matrix(tiles_[t]);
            auto G = std::make_shared<Matrix>("G", naux, na2);
            C_DGEMM('N', 'N', naux, na2, na2, 1.0, dfit->pointer()[0], na2, Ws->pointer()[0], na2,
                    0.0, G->pointer()[0], na2);
            tile_G_.push_back(G);
        }
    }

    if (!(do_K_ || do_wK_)) return;

    // => (A|ij) = (A|B)^-1 (B|ij) for every three-index entry <= //
    // The disk backend works in column chunks of what the budget allows
    // beside the metric.
    const size_t effective_memory = block_memory() - std::min(block_memory(), (size_t)naux * naux);
    const size_t chunk_cols = std::max((size_t)1, effective_memory / (2L * naux));

    for (const auto& s : streams) {
        stripes_->metric_transform(s.unit, s.entry, Jp, chunk_cols);
        if (do_wK_) stripes_->metric_transform(s.unit, s.entry_w, Jp, chunk_cols);
    }
    for (const auto& x : xstreams) {
        stripes_->metric_transform(x.unit, x.entry_u, Jp, chunk_cols);
        stripes_->metric_transform(x.unit, x.entry_v, Jp, chunk_cols);
    }
}
void DFJKGrad::build_UV_terms() {
    if (!(do_K_ || do_wK_)) return;

    // => Sizing <= //

    int naux = auxiliary_->nbf();
    const auto streams = k_streams(dens_, unit_a_, unit_b_);
    const auto xstreams = cross_k_streams(cross_, unit_a_);
    if (streams.empty() && xstreams.empty()) return;
    size_t cols_max = 0;
    for (const auto& s : streams) cols_max = std::max(cols_max, s.nmo * (size_t)s.nmo);
    for (const auto& x : xstreams) cols_max = std::max(cols_max, x.m1 * (size_t)x.n2);
    if (cols_max == 0) return;

    // Per-stream product, folded into every slot the stream feeds.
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

    // Per-slot accumulators, allocated on first use.
    const size_t naux2 = naux * (size_t)naux;
    std::vector<SharedMatrix> V(n_slots_);
    auto V_at = [&](int slot) -> double* {
        if (!V[slot]) V[slot] = std::make_shared<Matrix>("V", naux, naux);
        return V[slot]->pointer()[0];
    };

    // => Per slot: V = sum_quads kfactor (A|ij)(B|ij)
    //              + sum_cross wK [(A|Uj)(B|Vj) + (A|Vj)(B|Uj)] <= //

    for (const auto& s : streams) {
        form_pair(s.unit, s.entry, s.entry, s.nmo * (size_t)s.nmo);
        for (const auto& f : s.slot_factors) C_DAXPY(naux2, f.second, Tp[0], 1, V_at(f.first), 1);
    }
    for (const auto& x : xstreams) {
        const size_t m1n2 = x.m1 * (size_t)x.n2;
        form_pair(x.unit, x.entry_u, x.entry_v, m1n2);
        C_DAXPY(naux2, x.wK, Tp[0], 1, V_at(x.slot), 1);
        form_pair(x.unit, x.entry_v, x.entry_u, m1n2);
        C_DAXPY(naux2, x.wK, Tp[0], 1, V_at(x.slot), 1);
    }
    for (int slot = 0; slot < n_slots_; slot++) {
        if (!V[slot]) continue;
        const std::string vname = "V " + std::to_string(slot);
        psio_->write_entry(unit_c_, vname.c_str(), (char*)V[slot]->pointer()[0],
                           sizeof(double) * naux2);
    }

    if (!do_wK_) return;

    // => Per slot: W = sum_quads kfactor sym[(A|ij)(B|w|ij)] <= //

    std::vector<SharedMatrix> W(n_slots_);
    auto W_at = [&](int slot) -> double* {
        if (!W[slot]) W[slot] = std::make_shared<Matrix>("W", naux, naux);
        return W[slot]->pointer()[0];
    };
    for (const auto& s : streams) {
        form_pair(s.unit, s.entry, s.entry_w, s.nmo * (size_t)s.nmo);
        for (const auto& f : s.slot_factors) C_DAXPY(naux2, f.second, Tp[0], 1, W_at(f.first), 1);
    }
    for (int slot = 0; slot < n_slots_; slot++) {
        if (!W[slot]) continue;
        W[slot]->hermitivitize();
        const std::string wname = "W " + std::to_string(slot);
        psio_->write_entry(unit_c_, wname.c_str(), (char*)W[slot]->pointer()[0],
                           sizeof(double) * naux2);
    }
}

void DFJKGrad::build_AB_x_terms()
{
    auto naux = auxiliary_->nbf();
    const auto streams = k_streams(dens_, unit_a_, unit_b_);
    const auto xstreams = cross_k_streams(cross_, unit_a_);

    // One metric-derivative sweep over every slot's aux-space densities,
    // keyed "<kind> <slot>"; replaces slot_gradients_[slot][kind] (keeping
    // its display name). Slots without content keep their zero matrices.
    std::map<std::string, SharedMatrix> densities;

    for (int slot = 0; slot < n_slots_; slot++) {
        const std::string tag = " " + std::to_string(slot);
        if (do_J_) {
            bool hasJ = tile_in_slot(tiles_, slot);
            for (const auto& ds : dens_) hasJ = hasJ || set_has_slot(ds, slot);
            for (const auto& cs : cross_) hasJ = hasJ || (cs.slot == slot);
            if (hasJ) {
                auto D = std::make_shared<Matrix>("D", naux, naux);
                auto Dp = D->pointer();
                for (size_t d = 0; d < dens_.size(); d++) {
                    double* dp = dvec_[d]->pointer();
                    for (const auto& sw : dens_[d].slots) {
                        if (sw.slot != slot) continue;
                        C_DGER(naux, naux, sw.wJ, dp, 1, dp, 1, Dp[0], naux);
                    }
                }
                for (size_t c = 0; c < cross_.size(); c++) {
                    if (cross_[c].slot != slot) continue;
                    double* d1p = dvec_x1_[c]->pointer();
                    double* d2p = dvec_x2_[c]->pointer();
                    C_DGER(naux, naux, cross_[c].wJ, d1p, 1, d2p, 1, Dp[0], naux);
                    C_DGER(naux, naux, cross_[c].wJ, d2p, 1, d1p, 1, Dp[0], naux);
                }
                // Tiles: D_AB += (d Ws d^T)_AB = G d^T.
                for (size_t t = 0; t < tiles_.size(); t++) {
                    if (tiles_[t].slot != slot) continue;
                    const size_t na2 = tile_d_[t]->colspi()[0];
                    C_DGEMM('N', 'T', naux, naux, na2, 1.0, tile_G_[t]->pointer()[0], na2,
                            tile_d_[t]->pointer()[0], na2, 1.0, Dp[0], naux);
                }
                densities["Coulomb" + tag] = D;
            }
        }
        if (do_K_) {
            bool hasK = false;
            for (const auto& s : streams) hasK = hasK || stream_has_slot(s, slot);
            for (const auto& x : xstreams) hasK = hasK || (x.slot == slot);
            if (hasK) {
                auto V = std::make_shared<Matrix>("V", naux, naux);
                auto Vp = V->pointer();
                const std::string vname = "V" + tag;
                psio_->read_entry(unit_c_, vname.c_str(), (char*)Vp[0], sizeof(double) * naux * naux);
                densities["Exchange" + tag] = V;
            }
        }
        if (do_wK_) {
            bool hasW = false;
            for (const auto& s : streams) hasW = hasW || stream_has_slot(s, slot);
            if (hasW) {
                auto W = std::make_shared<Matrix>("W", naux, naux);
                auto Wp = W->pointer();
                const std::string wname = "W" + tag;
                psio_->read_entry(unit_c_, wname.c_str(), (char*)Wp[0], sizeof(double) * naux * naux);
                densities["Exchange,LR" + tag] = W;
            }
        }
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
    const int nd = static_cast<int>(dens_.size());
    const int nx = static_cast<int>(cross_.size());
    const auto streams = k_streams(dens_, unit_a_, unit_b_);
    const auto xstreams = cross_k_streams(cross_, unit_a_);
    int na_max = 0;
    for (const auto& s : streams) na_max = std::max(na_max, s.nmo);
    int mid_cols = na_max;
    size_t out_cols = na_max * (size_t)na_max;
    for (const auto& x : xstreams) {
        mid_cols = std::max(mid_cols, x.n2);
        out_cols = std::max(out_cols, x.m1 * (size_t)x.n2);
    }

    // => Slot content (compact lists; -1 in the index maps marks no content) <= //

    std::vector<int> j_slots, k_slots, w_slots;
    std::vector<int> j_of(n_slots_, -1), k_of(n_slots_, -1), w_of(n_slots_, -1);
    if (do_J_) {
        std::vector<bool> has(n_slots_, false);
        for (const auto& ds : dens_)
            for (const auto& sw : ds.slots) has[sw.slot] = true;
        for (const auto& cs : cross_) has[cs.slot] = true;
        for (const auto& t : tiles_) has[t.slot] = true;
        for (int s = 0; s < n_slots_; s++)
            if (has[s]) { j_of[s] = j_slots.size(); j_slots.push_back(s); }
    }
    const int nt = (do_J_ ? static_cast<int>(tiles_.size()) : 0);
    if (do_K_ || do_wK_) {
        std::vector<bool> has(n_slots_, false);
        for (const auto& s : streams)
            for (const auto& f : s.slot_factors) has[f.first] = true;
        for (const auto& x : xstreams) has[x.slot] = true;
        for (int s = 0; s < n_slots_; s++)
            if (has[s]) { k_of[s] = k_slots.size(); k_slots.push_back(s); }
    }
    if (do_wK_) {
        std::vector<bool> has(n_slots_, false);
        for (const auto& s : streams)
            for (const auto& f : s.slot_factors) has[f.first] = true;
        for (int s = 0; s < n_slots_; s++)
            if (has[s]) { w_of[s] = w_slots.size(); w_slots.push_back(s); }
    }
    const int nJ = static_cast<int>(j_slots.size());
    const int nK = static_cast<int>(k_slots.size());
    const int nW = static_cast<int>(w_slots.size());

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
        if (do_K_ || do_wK_) {
            row_cost += nso * (size_t)nso;
            row_cost += nso * (size_t)mid_cols;
            row_cost += out_cols;
        }
        if (row_cost == 0L) row_cost = nso * (size_t)nso;
        size_t rows = block_memory() / row_cost;
        rows = (rows > naux ? naux : rows);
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
    double** Amip;
    double** Aijp;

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
    if ((do_K_ || do_wK_) && mid_cols > 0) {
        Ami = std::make_shared<Matrix>("Ami", max_rows, nso * (size_t)mid_cols);
        Aij = std::make_shared<Matrix>("Aij", max_rows, out_cols);
        Amip = Ami->pointer();
        Aijp = Aij->pointer();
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

    // => Figure out required transforms <= //

    // One back-transform task per (K stream, entry kind), formed once into
    // the Tmn stripe and added to every output slot with that slot's factor
    // (the weight and the restricted doubling).
    struct TransformTask {
        size_t unit;
        std::string entry;
        double** Cp;
        size_t nmo;
        std::vector<std::pair<double**, double>> outs;
    };
    std::vector<TransformTask> transforms;
    if (do_K_ || do_wK_) {
        for (const auto& s : streams) {
            std::vector<std::pair<double**, double>> outs;
            for (const auto& f : s.slot_factors) outs.emplace_back(Kmnp[k_of[f.first]], f.second);
            transforms.push_back({s.unit, s.entry, s.C->pointer(), (size_t)s.nmo, outs});
        }
    }
    if (do_wK_) {
        for (const auto& s : streams) {
            std::vector<std::pair<double**, double>> outs;
            for (const auto& f : s.slot_factors) outs.emplace_back(wKmnp[w_of[f.first]], f.second);
            transforms.push_back({s.unit, s.entry_w, s.C->pointer(), (size_t)s.nmo, outs});
        }
    }
    SharedMatrix Tmn;
    double** Tmnp = nullptr;
    if (!transforms.empty()) {
        Tmn = std::make_shared<Matrix>("Tmn", max_rows, nso * (size_t)nso);
        Tmnp = Tmn->pointer();
    }

    // Cross back-transform tasks: the entry pairs with the OTHER factor,
    //   Kmn^A += wK/2 * [F tA(entry) C2^T + C2 tA(entry)^T F^T]
    // (explicitly symmetrized: the contraction below assumes symmetric Kmn).
    struct CrossTask {
        size_t unit;
        std::string entry;
        double** Fp;
        double** C2p;
        int m1;
        int n2;
        double** retp;
        double factor;
    };
    std::vector<CrossTask> cross_tasks;
    if (do_K_ || do_wK_) {
        for (const auto& x : xstreams) {
            double** retp = Kmnp[k_of[x.slot]];
            cross_tasks.push_back({x.unit, x.entry_v, x.U->pointer(), x.C2->pointer(), x.m1,
                                   x.n2, retp, 0.5 * x.wK});
            cross_tasks.push_back({x.unit, x.entry_u, x.V->pointer(), x.C2->pointer(), x.m1,
                                   x.n2, retp, 0.5 * x.wK});
        }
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

        if (do_J_) {
            for (int a = 0; a < nJ; a++) Jmn[a]->zero();
            for (int d = 0; d < nd; d++) {
                for (const auto& sw : dens_[d].slots) {
                    C_DGER(np, nso * (size_t)nso, sw.wJ, &dvec_[d]->pointer()[pstart], 1,
                           dens_[d].Dt->pointer()[0], 1, Jmnp[j_of[sw.slot]][0],
                           nso * (size_t)nso);
                }
            }
            for (int c = 0; c < nx; c++) {
                double** Jp = Jmnp[j_of[cross_[c].slot]];
                C_DGER(np, nso * (size_t)nso, cross_[c].wJ, &dvec_x1_[c]->pointer()[pstart], 1,
                       cross_[c].D2t->pointer()[0], 1, Jp[0], nso * (size_t)nso);
                C_DGER(np, nso * (size_t)nso, cross_[c].wJ, &dvec_x2_[c]->pointer()[pstart], 1,
                       cross_[c].D1->pointer()[0], 1, Jp[0], nso * (size_t)nso);
            }
            // Tiles: Jmn^A += Gamma^A = C_act G^A C_act^T per aux row.
            for (int t = 0; t < nt; t++) {
                const int na = tiles_[t].C_act->colspi()[0];
                double** Cp = tiles_[t].C_act->pointer();
                double** Gp = tile_G_[t]->pointer();
                double** Jp = Jmnp[j_of[tiles_[t].slot]];
#pragma omp parallel
                {
                    std::vector<double> CG(nso * (size_t)na);
#pragma omp for
                    for (int p = 0; p < np; p++) {
                        C_DGEMM('N', 'N', nso, na, na, 1.0, Cp[0], na, Gp[pstart + p], na, 0.0,
                                CG.data(), na);
                        C_DGEMM('N', 'T', nso, nso, na, 1.0, CG.data(), na, Cp[0], na, 1.0, Jp[p],
                                nso);
                    }
                }
            }
        }
        for (int a = 0; a < nK; a++) Kmn[a]->zero();
        for (int a = 0; a < nW; a++) wKmn[a]->zero();
        for (auto& trans : transforms) {
            double** Cp = trans.Cp;
            size_t nmo = trans.nmo;

            size_t nmo2 = nmo * nmo;

            // > Stripe < //
            double* Ap = stripes_->rows(trans.unit, trans.entry, pstart, np, Aijp[0]);

            // > (A|ij) C_mi -> (A|mj) < //
#pragma omp parallel for
            for (int P = 0; P < np; P++) {
                C_DGEMM('N', 'N', nso, nmo, nmo, 1.0, Cp[0], nmo, &Ap[P * nmo2], nmo, 0.0, Amip[P], mid_cols);
            }

            // > (A|mj) C_nj -> (A|mn), once; then into every slot < //
            C_DGEMM('N', 'T', np * (size_t)nso, nso, nmo, 1.0, Amip[0], mid_cols, Cp[0], nmo, 0.0, Tmnp[0], nso);
            for (const auto& out : trans.outs)
                C_DAXPY(np * nso * (size_t)nso, out.second, Tmnp[0], 1, out.first[0], 1);
        }
        for (auto& task : cross_tasks) {
            const size_t m1n2 = task.m1 * (size_t)task.n2;

            // > Stripe < //
            double* Ap = stripes_->rows(task.unit, task.entry, pstart, np, Aijp[0]);

#pragma omp parallel for
            for (int P = 0; P < np; P++) {
                // > T = F tA(entry), staged in the Ami row < //
                C_DGEMM('N', 'N', nso, task.n2, task.m1, 1.0, task.Fp[0], task.m1,
                        &Ap[P * m1n2], task.n2, 0.0, Amip[P], task.n2);
                // > Kmn^A += factor * (T C2^T + C2 T^T) < //
                C_DGEMM('N', 'T', nso, nso, task.n2, task.factor, Amip[P], task.n2,
                        task.C2p[0], task.n2, 1.0, task.retp[P], nso);
                C_DGEMM('N', 'T', nso, nso, task.n2, task.factor, task.C2p[0], task.n2,
                        Amip[P], task.n2, 1.0, task.retp[P], nso);
            }
        }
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

            eri[thread]->compute_shell_deriv1(P, 0, M, N);

            const double* buffer = eri[thread]->buffer();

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

            //  wK^x = 0.5 * (A|w|pq)^x (A|pq), per slot (quad streams only:
            //  cross sets are barred under do_wK, so Kmn is pure quad here)
            if (do_wK_) {
                omega_eri[thread]->compute_shell_deriv1(P, 0, M, N);
                const double* buffer = omega_eri[thread]->buffer();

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
     * Note that the second term from term1 and the first from term2 are the same, leaving us with 5 terms to implement.  The code below is a first attempt at
     * this, and uses intermediates that were the first thing that came to mind.  The code needs to be adapted to run out of core (c.f. DFJKGrad::build_gradient())
     * and should call routines like build_Amn_terms() to generate intermediates, rather than re-coding that stuff here.  We also need to add UHF capabilities.
     *
     * Andy Simmonett (07/16)
     *
     */
     // clang-format on

    if (!density_sets_.empty())
        throw PSIEXCEPTION("DFJKGrad::compute_hessian: density list is gradient-only");
    if (!cross_sets_.empty())
        throw PSIEXCEPTION("DFJKGrad::compute_hessian: cross list is gradient-only");
    if (!active_tiles_.empty())
        throw PSIEXCEPTION("DFJKGrad::compute_hessian: active tiles are gradient-only");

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
        int Pncart = auxiliary_->shell(P).ncartesian();
        int Px = 3 * Pcenter + 0;
        int Py = 3 * Pcenter + 1;
        int Pz = 3 * Pcenter + 2;
        for (int M = 0; M < nshell; ++M) {
            int nM = primary_->shell(M).nfunction();
            int oM = primary_->shell(M).function_index();
            int Mcenter = primary_->shell(M).ncenter();
            int Mncart = primary_->shell(M).ncartesian();
            int mx = 3 * Mcenter + 0;
            int my = 3 * Mcenter + 1;
            int mz = 3 * Mcenter + 2;
            for (int N = 0; N < nshell; ++N) {
                int nN = primary_->shell(N).nfunction();
                int oN = primary_->shell(N).function_index();
                int Ncenter = primary_->shell(N).ncenter();
                int Nncart = primary_->shell(N).ncartesian();
                int nx = 3 * Ncenter + 0;
                int ny = 3 * Ncenter + 1;
                int nz = 3 * Ncenter + 2;

                Pmnint->compute_shell_deriv1(P, 0, M, N);
                const double* buffer = Pmnint->buffer();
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
        int Pncart = auxiliary_->shell(P).ncartesian();
        int Px = 3 * Pcenter + 0;
        int Py = 3 * Pcenter + 1;
        int Pz = 3 * Pcenter + 2;
        for (int Q = 0; Q < nauxshell; ++Q) {
            int nQ = auxiliary_->shell(Q).nfunction();
            int oQ = auxiliary_->shell(Q).function_index();
            int Qcenter = auxiliary_->shell(Q).ncenter();
            int Qncart = auxiliary_->shell(Q).ncartesian();
            int Qx = 3 * Qcenter + 0;
            int Qy = 3 * Qcenter + 1;
            int Qz = 3 * Qcenter + 2;

            //size_t stride = static_cast<size_t>(Pncart) * Qncart;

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
        int Pncart = auxiliary_->shell(P).ncartesian();
        int Px = 3 * Pcenter + 0;
        int Py = 3 * Pcenter + 1;
        int Pz = 3 * Pcenter + 2;
        for (int M = 0; M < nshell; ++M) {
            int nM = primary_->shell(M).nfunction();
            int oM = primary_->shell(M).function_index();
            int Mcenter = primary_->shell(M).ncenter();
            int Mncart = primary_->shell(M).ncartesian();
            int mx = 3 * Mcenter + 0;
            int my = 3 * Mcenter + 1;
            int mz = 3 * Mcenter + 2;
            for (int N = 0; N < nshell; ++N) {
                int nN = primary_->shell(N).nfunction();
                int oN = primary_->shell(N).function_index();
                int Ncenter = primary_->shell(N).ncenter();
                int Nncart = primary_->shell(N).ncartesian();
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
        int Pncart = auxiliary_->shell(P).ncartesian();
        int Px = 3 * Pcenter + 0;
        int Py = 3 * Pcenter + 1;
        int Pz = 3 * Pcenter + 2;
        for (int Q = 0; Q < nauxshell; ++Q) {
            int nQ = auxiliary_->shell(Q).nfunction();
            int oQ = auxiliary_->shell(Q).function_index();
            int Qcenter = auxiliary_->shell(Q).ncenter();
            int Qncart = auxiliary_->shell(Q).ncartesian();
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
    // cross sets (the working list only; the registered tiles are kept).
    // E_xy is symmetric in (x, y): one matrix per unordered pair of a tile,
    // shared by every carrier that reads it.
    for (const auto& tile : tiles_) {
        std::map<std::pair<int, int>, SharedMatrix> pair_density;
        auto density_of = [&](int x, int y) -> SharedMatrix {
            const std::pair<int, int> key{std::min(x, y), std::max(x, y)};
            auto it = pair_density.find(key);
            if (it == pair_density.end())
                it = pair_density.emplace(key, tile_pair_density(tile, key.first, key.second)).first;
            return it->second;
        };
        for (const auto& c : tile.carriers)
            cross_.push_back({nullptr, nullptr, density_of(c.p, c.q), nullptr, nullptr,
                              density_of(c.r, c.s), c.weight, 0.0, tile.slot});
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

    size_t computed_shells = 0L;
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

    if (!density_sets_.empty() || !cross_sets_.empty() || !active_tiles_.empty())
        throw PSIEXCEPTION("DirectJKGrad::compute_hessian: density/cross/tile lists are gradient-only");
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

    size_t computed_shells = 0L;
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

            // This is where we want to screen with density and schwarz-like screening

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
                    // we filter out redundant combinations.  This should probably be done
                    // by having a block of RS generated for each PQ at list build time.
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
    Jhess[0]->print();
    Khess[0]->print();

    std::map<std::string, std::shared_ptr<Matrix>> val;
    val["J"] = Jhess[0];
    val["K"] = Khess[0];
    return val;
}

}  // namespace scfgrad
}  // namespace psi
