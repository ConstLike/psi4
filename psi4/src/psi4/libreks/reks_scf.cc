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

#include "reks_scf.h"

#include "reks_math.h"
#include "reks_report_level.h"
#include "reks_xc.h"

#include "psi4/lib3index/dfhelper.h"
#include "psi4/libfock/jk.h"
#include "psi4/libfunctional/superfunctional.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libqt/qt.h"
#include "psi4/psi4-dec.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <set>
#include <string>

namespace psi {
namespace reks {
namespace scf {

void compute_weights(const studio::Reel&       reel,
                     const studio::Cassette&   sa_cassette,
                     std::vector<double>&    C_L) {
    const int n_catalog     = sa_cassette.n_catalog_microstates();
    const int n_micro_total = sa_cassette.n_total_microstates();
    C_L.assign(static_cast<size_t>(n_micro_total), 0.0);

    // C_K scratch holds only the catalog-L weights (compute_C_L's write range).
    thread_local std::vector<double> C_K;
    if (static_cast<int>(C_K.size()) < n_catalog) C_K.resize(n_catalog);
    for (int s = 0; s < sa_cassette.n_sectors(); ++s) {
        for (int i : sa_cassette.sector_config_positions(s)) {
            const int    K   = sa_cassette.K_indices[i];
            const double w_K = sa_cassette.K_weights[i];
            sa_cassette.compute_C_L(K, reel.fon_state[s], C_K);
            for (int L : sa_cassette.config_microstate_writes(K))
                C_L[L] += w_K * C_K[L];
        }
    }

    // Extra determinants carry a fixed, FON-independent ensemble weight.
    const int n_extra = sa_cassette.n_extra_microstates();
    for (int e = 0; e < n_extra; ++e)
        C_L[n_catalog + e] = sa_cassette.extra_weights[e];
}

double compute_E_SA(const studio::Cassette&      sa_cassette,
                    const std::vector<double>& E_L,
                    const std::vector<double>& C_L) {
    double E_SA = 0.0;
    for (int L : sa_cassette.microstates()) E_SA += C_L[L] * E_L[L];
    return E_SA;
}

/// Effective FON for every active orbital, exact from the SA ensemble:
///   f_i = (1/2) * [ sum_K w_K * sum_L C_L^(K)(fons) * (alpha[i] + beta[i])
///                 + sum_e w_e^extra * (alpha[i] + beta[i]) ]
static void compute_all_f_eff(const studio::Cassette&                 sa_cassette,
                              const std::vector<studio::FONSnapshot>& fon_state,
                              std::vector<double>&                    f_eff) {
    const int n_micro  = sa_cassette.n_catalog_microstates();
    const int n_active = sa_cassette.n_active_orbitals();

    thread_local std::vector<double> C_K;
    if (static_cast<int>(C_K.size()) < n_micro) C_K.resize(n_micro);

    f_eff.assign(n_active, 0.0);
    for (int s = 0; s < sa_cassette.n_sectors(); ++s) {
        for (int i : sa_cassette.sector_config_positions(s)) {
            const int    K   = sa_cassette.K_indices[i];
            const double w_K = sa_cassette.K_weights[i];
            sa_cassette.compute_C_L(K, fon_state[s], C_K);
            for (int orbital_idx = 0; orbital_idx < n_active; ++orbital_idx) {
                double occ = 0.0;
                for (int L : sa_cassette.config_microstate_writes(K)) {
                    const auto& m = sa_cassette.microstate(L);
                    occ += C_K[L] * static_cast<double>(
                               m.alpha[orbital_idx] + m.beta[orbital_idx]);
                }
                f_eff[orbital_idx] += w_K * occ;
            }
        }
    }

    // Extra determinants enter the ensemble occupation at their fixed weight.
    const int n_extra = sa_cassette.n_extra_microstates();
    for (int e = 0; e < n_extra; ++e) {
        const auto& m = sa_cassette.microstate(n_micro + e);
        for (int orbital_idx = 0; orbital_idx < n_active; ++orbital_idx)
            f_eff[orbital_idx] += sa_cassette.extra_weights[e] * static_cast<double>(
                                      m.alpha[orbital_idx] + m.beta[orbital_idx]);
    }

    for (int orbital_idx = 0; orbital_idx < n_active; ++orbital_idx)
        f_eff[orbital_idx] *= 0.5;
}

MicrostateEnergy microstate_energy(const studio::Reel& reel, int L,
                                   int alpha_idx, int beta_idx, double E_const,
                                   bool apply_xc) {
    MicrostateEnergy e;
    e.E_1e = reel.base_density_e1[alpha_idx] + reel.base_density_e1[beta_idx];
    e.E_2e = 0.5 * (reel.E_Fa_L[L] + reel.E_Fb_L[L] - e.E_1e);
    e.xc_correction = apply_xc
        ? reel.E_xc_L[L] - 0.5 * (reel.tr_D_Vxc_a_L[L] + reel.tr_D_Vxc_b_L[L])
        : 0.0;
    e.total = e.E_1e + e.E_2e + E_const + e.xc_correction;
    return e;
}

void build_base_densities(const studio::Cassette&   cassette,
                          const std::vector<int>& referenced_bitmasks,
                          studio::Reel&             reel,
                          int                     Ncore,
                          const std::vector<int>& active_mo,
                          const SharedMatrix&     Ca,
                          const SharedMatrix&     H) {
    const int nso      = Ca->rowspi()[0];
    const int nmo      = Ca->colspi()[0];
    const int n_active = cassette.n_active_orbitals();
    double**  Cp       = Ca->pointer(0);

    // The GEMM writes every element at beta = 0.0; only the coreless case needs
    // the explicit zero.
    if (Ncore > 0) {
        double** Dp = reel.D_core->pointer(0);
        C_DGEMM('N', 'T', nso, nso, Ncore, 1.0, Cp[0], nmo, Cp[0], nmo, 0.0,
                Dp[0], nso);
    } else {
        reel.D_core->zero();
    }
    const double e1_core = reel.D_core->vector_dot(H);
    reel.base_density_e1[0] = e1_core;

    // Active MO columns gathered as a contiguous nso x n_active block, then
    // T = H C_act, so h[i] = c_i^T H c_i is the dot of matching columns.
    std::vector<double> C_act(static_cast<size_t>(nso) * n_active);
    std::vector<double> T(static_cast<size_t>(nso) * n_active);
    for (int i = 0; i < n_active; ++i)
        C_DCOPY(nso, &Cp[0][active_mo[i]], nmo, C_act.data() + i, n_active);
    C_DGEMM('N', 'N', nso, n_active, nso, 1.0, H->pointer(0)[0], nso,
            C_act.data(), n_active, 0.0, T.data(), n_active);
    std::vector<double> h(n_active);
    for (int i = 0; i < n_active; ++i)
        h[i] = C_DDOT(nso, C_act.data() + i, n_active, T.data() + i, n_active);

    for (int p : referenced_bitmasks) {
        if (p == 0) continue;  // core-only pattern handled above
        double e1 = e1_core;
        for (int i = 0; i < n_active; ++i)
            if (p & (1 << i)) e1 += h[i];
        reel.base_density_e1[p] = e1;
    }
}

// The pass's chunks in the backend's own chunk type (DFHelper or DiskDFJK).
template <class Backend>
static std::vector<typename Backend::HalfChunk> half_pieces(const std::vector<PassChunk>& chunks) {
    using Tensor = typename Backend::HalfTensor;
    std::vector<typename Backend::HalfChunk> pieces;
    pieces.reserve(chunks.size());
    for (const PassChunk& c : chunks) {
        Tensor tensor = Tensor::Plain;
        switch (c.tensor) {
            case PassTensor::Plain:
                tensor = Tensor::Plain;
                break;
            case PassTensor::Right:
                tensor = Tensor::Right;
                break;
        }
        pieces.push_back({tensor, c.space});
    }
    return pieces;
}

std::optional<HalfTransformSource> half_transform_source(psi::JK& jk, bool need_right) {
    if (auto* mem_df = dynamic_cast<MemDFJK*>(&jk)) {
        std::shared_ptr<DFHelper> dfh = mem_df->dfh();
        if (!need_right || dfh->get_do_wK()) {
            HalfTransformSource src;
            src.run = [dfh](const std::vector<PassChunk>& chunks, double* H, size_t H_size,
                            const std::function<void(size_t, size_t, double*)>& sink) {
                dfh->transform_half(half_pieces<DFHelper>(chunks), H, H_size, sink);
            };
            src.need = [dfh](size_t n_o, size_t nQ) { return dfh->transform_half_need(n_o, nQ); };
            src.min_rows = dfh->transform_half_min_rows();
            src.naux = dfh->get_naux();
            src.label = [dfh]() { return std::string(dfh->get_AO_core() ? "MemDFJK core" : "MemDFJK disk"); };
            src.release = [mem_df]() { return mem_df->release_core_tensors(); };
            return src;
        }
    }
    // CDJK derives from DiskDFJK: its Cholesky vectors stand in Qmn_, tensor_rows() counts them.
    if (auto* disk = dynamic_cast<DiskDFJK*>(&jk)) {
        if (!need_right || disk->get_do_wK()) {
            HalfTransformSource src;
            src.run = [disk](const std::vector<PassChunk>& chunks, double* H, size_t H_size,
                             const std::function<void(size_t, size_t, double*)>& sink) {
                disk->transform_half(half_pieces<DiskDFJK>(chunks), H, H_size, sink);
            };
            src.need = [disk](size_t n_o, size_t nQ) { return disk->transform_half_need(n_o, nQ); };
            src.min_rows = disk->transform_half_min_rows();
            src.naux = disk->tensor_rows();
            const bool cd = dynamic_cast<CDJK*>(disk) != nullptr;
            src.label = [disk, cd]() {
                return std::string(cd                       ? "CDJK core"
                                   : disk->tensor_in_core() ? "DiskDFJK core"
                                                            : "DiskDFJK disk");
            };
            src.release = [disk]() { return disk->release_core_tensors(); };
            return src;
        }
    }
    return std::nullopt;
}

// Pair exchange (pk|pk) over the core+active MOs p and the active k from the DF backend's
// plain tensor: B^Q_pk = sum_n H[n][k][Q] C_np with H the streamed half transform over the
// active columns (the fitting metric folded in), then (pk|pk) = sum_Q (B^Q_pk)^2.
// pair_k is n_active x (Ncore + n_active), row k.
static void pair_exchange_df(const HalfTransformSource& src, const SharedMatrix& Ca, int Ncore,
                             int n_active, const std::vector<int>& active_mo,
                             std::vector<double>& pair_k) {
    timer_on("REKS: pair_exchange_df");
    const int nso = Ca->rowspi()[0];
    const int nmo = Ca->colspi()[0];
    const int n_p = Ncore + n_active;
    double** Cp = Ca->pointer(0);
    auto C_active = std::make_shared<Matrix>("C_active", nso, n_active);
    double** Cap = C_active->pointer(0);
    for (int i = 0; i < n_active; ++i) C_DCOPY(nso, &Cp[0][active_mo[i]], nmo, &Cap[0][i], n_active);

    pair_k.assign(static_cast<size_t>(n_active) * n_p, 0.0);
    // H_size = min(need(n_active, naux), max(2^24, need(n_active, min_rows))): the whole
    // nso x n_active x naux tensor when that fits the cap, else the cap itself, but never
    // less than one auxiliary block's worth.
    std::vector<double> H(std::min(src.need(n_active, src.naux),
                                   std::max<size_t>(1ull << 24, src.need(n_active, src.min_rows))));
    std::vector<double> B;
    src.run({{PassTensor::Plain, C_active}}, H.data(), H.size(), [&](size_t Q0, size_t nQ, double* Hb) {
        B.resize(nQ * n_p);
        for (int k = 0; k < n_active; ++k) {
            // The column k of H, (nso x nQ) at row stride n_active nQ; columns [0, n_p) of Ca
            // at row stride nmo.
            C_DGEMM('T', 'N', static_cast<int>(nQ), n_p, nso, 1.0, Hb + static_cast<size_t>(k) * nQ,
                    static_cast<int>(n_active * nQ), Cp[0], nmo, 0.0, B.data(), n_p);
            double* out = pair_k.data() + static_cast<size_t>(k) * n_p;
            for (size_t q = 0; q < nQ; ++q) {
                const double* b = B.data() + q * n_p;
                for (int p = 0; p < n_p; ++p) out[p] += b[p] * b[p];
            }
        }
    });
    timer_off("REKS: pair_exchange_df");
}

void build_jk_cache(
    const studio::Cassette&         cassette,
    studio::Reel&                   reel,
    int                           Ncore,
    const std::vector<int>&       active_mo,
    const SharedMatrix&           Ca,
    const SharedMatrix&           C_occ_cache,
    psi::JK&                      jk,
    psi::SuperFunctional&         functional,
    SharedMatrix&                 J_at_c_occ,
    SharedMatrix&                 K_at_c_occ,
    SharedMatrix&                 wK_at_c_occ,
    SharedMatrix                  G_out,
    bool                          pair_k_demand) {
    timer_on("REKS: build_jk_cache");
    const int nso       = Ca->rowspi()[0];
    const int nmo       = Ca->colspi()[0];
    const int n_active  = cassette.n_active_orbitals();

    double** Cp = Ca->pointer(0);
    // Persistent Reel buffer (run-constant shape), refreshed from Ca on entry.
    SharedMatrix C_core;
    if (Ncore > 0) {
        if (!reel.C_core_buffer)
            reel.C_core_buffer = std::make_shared<Matrix>("C_core", nso, Ncore);
        C_core = reel.C_core_buffer;
        double** Ccp = C_core->pointer(0);
        // Core MOs are Ca columns [0, Ncore).
        for (int mu = 0; mu < nso; ++mu)
            std::memcpy(Ccp[mu], Cp[mu], static_cast<size_t>(Ncore) * sizeof(double));
    }
    if (static_cast<int>(reel.c_act_buffer.size()) != n_active)
        reel.c_act_buffer.resize(n_active);
    std::vector<SharedMatrix>& c_act = reel.c_act_buffer;
    for (int i = 0; i < n_active; ++i) {
        if (!c_act[i])
            c_act[i] = std::make_shared<Matrix>("c_act_" + std::to_string(i), nso, 1);
        // Column active_mo[i] of Ca: row-major stride nmo into a unit-stride column.
        C_DCOPY(nso, &Cp[0][active_mo[i]], nmo, c_act[i]->pointer(0)[0], 1);
    }

    // One closed-shell density carries G whole only where no exact exchange enters it;
    // x_alpha < 0.01 is that test, a numerical zero on the exchange fraction.
    const bool build_c_occ = functional.needs_xc() && functional.is_gga() &&
                             functional.x_alpha() < 0.01;

    const int core_present = (Ncore > 0) ? 1 : 0;
    const int c_occ_slot   = core_present + n_active;
    const int n_pushed     = c_occ_slot + (build_c_occ ? 1 : 0);

    // clone() on first use, copy() thereafter: copy() deep-copies so the next
    // jk.compute() cannot alias the cache.
    auto refresh_one = [](SharedMatrix& dst, const SharedMatrix& src) {
        if (!dst) dst = src->clone();
        else      dst->copy(src);
    };
    auto refresh_vec = [](std::vector<SharedMatrix>& dst,
                          const std::vector<SharedMatrix>& src, int base, int n) {
        if (static_cast<int>(dst.size()) != n) dst.resize(n);
        for (int i = 0; i < n; ++i) {
            if (!dst[i]) dst[i] = src[base + i]->clone();
            else         dst[i]->copy(src[base + i]);
        }
    };

    auto& C_left  = jk.C_left();
    auto& C_right = jk.C_right();

    // reel.K_act carries plain exchange (mu i|nu i), or is empty when wcombine folds
    // K into wK and jk.K() no longer means that.
    const bool wcombine  = functional.is_x_lrc() && jk.get_wcombine();
    const bool have_K    = jk.get_do_K() && !wcombine;
    // (pk|pk) is the MO diagonal of K(c_k c_k^T) = (mu k|nu k). have_K false means the
    // Fock build never computes that K, so it is supplemented: via pair_exchange_df off
    // the DF half transform when available, else a J-off/K-on pass over the n_active
    // rank-1 densities whose K's the Fock reads at weight zero.
    const bool supplement_K = pair_k_demand && !have_K && !wcombine;
    const std::optional<HalfTransformSource> src =
        supplement_K ? half_transform_source(jk, false) : std::nullopt;
    const bool pair_from_df = src.has_value();
    const bool k_pass = supplement_K && !pair_from_df;
    reel.pair_k.clear();
    reel.pair_k_stride = 0;
    if (pair_from_df) {
        pair_exchange_df(*src, Ca, Ncore, n_active, active_mo, reel.pair_k);
        reel.pair_k_stride = Ncore + n_active;
    } else if (k_pass) {
        C_left.clear();
        C_right.clear();
        for (int i = 0; i < n_active; ++i) C_left.push_back(c_act[i]);
        const bool do_wK = jk.get_do_wK();
        jk.set_do_J(false);
        jk.set_do_K(true);
        jk.set_do_wK(false);
        jk.compute();
        // JK::allocate_JK sizes its outputs off J_ alone, so a K task can come back
        // unallocated; reading it would be an out-of-bounds shared_ptr.
        if (static_cast<int>(jk.K().size()) < n_active)
            throw PSIEXCEPTION(
                "scf::build_jk_cache: the pair-ERI pass returned " +
                std::to_string(jk.K().size()) + " exchange matrices for " +
                std::to_string(n_active) + " densities.");
        refresh_vec(reel.K_act, jk.K(), 0, n_active);
        jk.set_do_K(false);
        jk.set_do_J(true);
        jk.set_do_wK(do_wK);
    }

    C_left.clear();
    C_right.clear();
    if (Ncore > 0) C_left.push_back(C_core);
    for (int i = 0; i < n_active; ++i) C_left.push_back(c_act[i]);
    if (build_c_occ) C_left.push_back(C_occ_cache);
    jk.compute();

    // JK::compute allocates K_/wK_ only for tasks requested via set_do_K/set_do_wK;
    // indexing an unset one reads past the end of an empty vector.
    const bool have_wK = jk.get_do_wK();
    if (functional.is_x_hybrid() && !jk.get_do_K())
        throw PSIEXCEPTION(
            "scf::build_jk_cache: the functional carries exact exchange but the JK object "
            "was not asked for K. set_do_K must follow SuperFunctional::is_x_hybrid().");
    if (functional.is_x_lrc() && !have_wK)
        throw PSIEXCEPTION(
            "scf::build_jk_cache: the functional is range-separated but the JK object was "
            "not asked for wK. set_do_wK must follow SuperFunctional::is_x_lrc().");

    // Clone JK output into reel per-orbital cache.
    const auto& J_ref = jk.J();
    if (static_cast<int>(J_ref.size()) != n_pushed) {
        timer_off("REKS: build_jk_cache");
        throw PSIEXCEPTION(
            "scf::build_jk_cache: jk J size " +
            std::to_string(J_ref.size()) + " != pushed density count " +
            std::to_string(n_pushed));
    }
    if (Ncore > 0) refresh_one(reel.J_core, J_ref[0]);
    else           reel.J_core.reset();
    refresh_vec(reel.J_act, J_ref, core_present, n_active);
    if (have_K) {
        const auto& K_ref = jk.K();
        if (Ncore > 0) refresh_one(reel.K_core, K_ref[0]);
        else           reel.K_core.reset();
        refresh_vec(reel.K_act, K_ref, core_present, n_active);
    } else {
        // K_core enters the Fock alone, so the K-only pass leaves it absent.
        reel.K_core.reset();
        if (!k_pass) reel.K_act.clear();
    }
    if (have_wK) {
        const auto& wK_ref = jk.wK();
        if (Ncore > 0) refresh_one(reel.wK_core, wK_ref[0]);
        else           reel.wK_core.reset();
        refresh_vec(reel.wK_act, wK_ref, core_present, n_active);
    } else {
        reel.wK_core.reset();
        reel.wK_act.clear();
    }

    if (build_c_occ) {
        const double alpha = functional.x_alpha();
        J_at_c_occ = J_ref[c_occ_slot];
        if (have_K) K_at_c_occ = jk.K()[c_occ_slot];
        else        K_at_c_occ.reset();
        if (have_wK) wK_at_c_occ = jk.wK()[c_occ_slot];
        else         wK_at_c_occ.reset();

        // G_out = 2 J - alpha K - beta wK, K/wK terms present only where the
        // functional needs them; wcombine folds K into wK at coefficient -1,
        // skipping the separate K term.
        G_out->zero();
        G_out->axpy(2.0, J_at_c_occ);
        if (functional.is_x_hybrid() && !(have_wK && jk.get_wcombine())) {
            G_out->axpy(-alpha, K_at_c_occ);
        }
        if (have_wK) {
            const double beta = functional.x_beta();
            if (jk.get_wcombine()) G_out->axpy(-1.0, wK_at_c_occ);
            else                   G_out->axpy(-beta, wK_at_c_occ);
        }
    }
    timer_off("REKS: build_jk_cache");
}

FockExchangePolicy fock_exchange_policy(const studio::Reel& reel,
                                        psi::SuperFunctional& functional,
                                        psi::JK& jk) {
    const bool is_x_lrc = functional.is_x_lrc();
    const bool wcombine = is_x_lrc && jk.get_wcombine();
    FockExchangePolicy pol;
    pol.apply_K  = functional.is_x_hybrid() && !reel.K_act.empty() && !wcombine;
    pol.k_scale  = functional.x_alpha();
    pol.apply_wK = is_x_lrc && !reel.wK_act.empty();
    pol.wk_scale = wcombine ? 1.0 : (is_x_lrc ? functional.x_beta() : 0.0);
    return pol;
}

void add_coulomb_pattern(SharedMatrix out, const studio::Reel& reel,
                         int Ncore, int n_active, double wJcore, const double* wJ) {
    if (Ncore > 0 && reel.J_core) out->axpy(wJcore, reel.J_core);
    for (int i = 0; i < n_active; ++i)
        if (wJ[i] != 0.0) out->axpy(wJ[i], reel.J_act[i]);
}

void add_exchange_pattern(SharedMatrix out, const studio::Reel& reel,
                          int Ncore, int n_active,
                          const FockExchangePolicy& pol, double wKcore, const double* wK) {
    if (pol.apply_K) {
        if (Ncore > 0 && reel.K_core) out->axpy(-pol.k_scale * wKcore, reel.K_core);
        for (int i = 0; i < n_active; ++i)
            if (wK[i] != 0.0) out->axpy(-pol.k_scale * wK[i], reel.K_act[i]);
    }
    if (pol.apply_wK) {
        if (Ncore > 0 && reel.wK_core) out->axpy(-pol.wk_scale * wKcore, reel.wK_core);
        for (int i = 0; i < n_active; ++i)
            if (wK[i] != 0.0) out->axpy(-pol.wk_scale * wK[i], reel.wK_act[i]);
    }
}

void build_microstate_xc(
    studio::Reel&                   reel,
    const studio::Cassette&         sa_cassette,
    const std::vector<int>&         microstate_Ls,
    int                           Ncore,
    psi::SuperFunctional&         functional,
    xc::MicrostateXC*             xc,
    const SharedMatrix&           Ca_full,
    const std::vector<int>&       active_mo,
    const std::vector<double>&    C_L,
    int                           mo_lo,
    int                           mo_width,
    bool                          want_v_acc,
    bool                          want_R_acc,
    bool                          want_core_rows) {
    timer_on("REKS: build_microstate_xc");
    const int n_active = sa_cassette.n_active_orbitals();
    const int n_L      = static_cast<int>(microstate_Ls.size());
    const bool needs_xc = functional.needs_xc();
    if (!needs_xc || !xc || n_L == 0) {
        timer_off("REKS: build_microstate_xc");
        return;
    }
    // Without core orbitals there are no core rows to hold.
    want_core_rows = want_core_rows && Ncore > 0;

    // Per-L occupations (Ncore doubly + active) and weights, in L-set order.
    const int n_p = Ncore + n_active;
    std::vector<std::vector<double>> occ_a(n_L, std::vector<double>(n_p, 0.0));
    std::vector<std::vector<double>> occ_b(n_L, std::vector<double>(n_p, 0.0));
    std::vector<double> cl(n_L, 0.0);
    std::vector<SharedMatrix> ar_a(n_L), ar_b(n_L);
    std::vector<SharedMatrix> cr_a, cr_b;
    if (want_core_rows) {
        cr_a.resize(n_L);
        cr_b.resize(n_L);
    }
    std::vector<double> tra(n_L, 0.0), trb(n_L, 0.0), exc(n_L, 0.0);
    for (int idx = 0; idx < n_L; ++idx) {
        const int L = microstate_Ls[idx];
        // Lazy per-L size at first touch; the MO extent is set only after form_Shalf.
        if (!reel.Vxc_arows_a_L[L] || reel.Vxc_arows_a_L[L]->coldim(0) != mo_width) {
            reel.Vxc_arows_a_L[L] = std::make_shared<Matrix>(
                "Vxc_arows_a L=" + std::to_string(L), n_active, mo_width);
            reel.Vxc_arows_b_L[L] = std::make_shared<Matrix>(
                "Vxc_arows_b L=" + std::to_string(L), n_active, mo_width);
        }
        if (want_core_rows && (!reel.Vxc_crows_a_L[L] || reel.Vxc_crows_a_L[L]->coldim(0) != mo_width)) {
            reel.Vxc_crows_a_L[L] = std::make_shared<Matrix>(
                "Vxc_crows_a L=" + std::to_string(L), Ncore, mo_width);
            reel.Vxc_crows_b_L[L] = std::make_shared<Matrix>(
                "Vxc_crows_b L=" + std::to_string(L), Ncore, mo_width);
        }
        const auto& m = sa_cassette.microstate(L);
        for (int i = 0; i < Ncore; ++i) { occ_a[idx][i] = 1.0; occ_b[idx][i] = 1.0; }
        for (int i = 0; i < n_active; ++i) {
            occ_a[idx][Ncore + i] = static_cast<double>(m.alpha[i]);
            occ_b[idx][Ncore + i] = static_cast<double>(m.beta[i]);
        }
        cl[idx]   = C_L[L];
        ar_a[idx] = reel.Vxc_arows_a_L[L];
        ar_b[idx] = reel.Vxc_arows_b_L[L];
        if (want_core_rows) {
            cr_a[idx] = reel.Vxc_crows_a_L[L];
            cr_b[idx] = reel.Vxc_crows_b_L[L];
        }
    }

    // AO back-projections: the C_L-weighted spin-summed potential, and per active
    // orbital k the potential of the microstates that occupy it, C_L n_k^s-weighted
    // per spin.
    std::vector<xc::MicrostateAccumulator> acc;
    if (want_v_acc) acc.push_back({cl, cl, reel.V_acc_xc});
    if (want_R_acc) {
        const int nso = Ca_full->rowspi()[0];
        if ((int)reel.Vxc_R.size() != n_active) reel.Vxc_R.assign(n_active, SharedMatrix{});
        for (int k = 0; k < n_active; ++k) {
            if (!reel.Vxc_R[k] || reel.Vxc_R[k]->rowspi()[0] != nso)
                reel.Vxc_R[k] = std::make_shared<Matrix>("Vxc_R k=" + std::to_string(k), nso, nso);
            xc::MicrostateAccumulator a{std::vector<double>(n_L), std::vector<double>(n_L), reel.Vxc_R[k]};
            for (int idx = 0; idx < n_L; ++idx) {
                a.W_a[idx] = cl[idx] * occ_a[idx][Ncore + k];
                a.W_b[idx] = cl[idx] * occ_b[idx][Ncore + k];
            }
            acc.push_back(std::move(a));
        }
    }

    // Closed-shell microstates (alpha==beta) go through the same unrestricted call.
    xc->compute_mo(
        Ca_full, Ncore, n_active, active_mo, occ_a, occ_b, cl,
        ar_a, ar_b, cr_a, cr_b, tra, trb, exc, acc, mo_lo);

    for (int idx = 0; idx < n_L; ++idx) {
        const int L = microstate_Ls[idx];
        reel.E_xc_L[L]       = exc[idx];
        reel.tr_D_Vxc_a_L[L] = tra[idx];
        reel.tr_D_Vxc_b_L[L] = trb[idx];
    }

    timer_off("REKS: build_microstate_xc");
}

void build_sa_focks_MO(
    studio::Reel&                        reel,
    const studio::Cassette&              sa_cassette,
    const std::vector<int>&              microstate_Ls,
    int                                Ncore,
    psi::SuperFunctional&              functional,
    psi::JK&                           jk,
    const SharedMatrix&                H,
    const SharedMatrix&                D_core,
    bool                               want_curvature,
    int                                mo_lo,
    int                                mo_width) {
    timer_on("REKS: SA Fock AO->MO transform");
    const int n_active = sa_cassette.n_active_orbitals();
    // act_col + i: column of active orbital i inside the window [mo_lo, mo_lo + mo_width).
    const int act_col = Ncore - mo_lo;

    // Fixed Fock-basis MOs snapshot for the AO->MO transform, not the live Ca_.
    const SharedMatrix& Ca = reel.Ca_fock_transform;
    const int N            = Ca->rowspi()[0];
    const int Mn           = Ca->colspi()[0];

    double** Cp = Ca->pointer(0);
    double** Tp = reel.temp_buffer->pointer(0);

    const bool needs_xc = functional.needs_xc();
    const FockExchangePolicy pol = fock_exchange_policy(reel, functional, jk);

    // F_L^sigma is an integer-weighted sum of a fixed AO-matrix set (nA = n_active,
    // x = pol.k_scale, b = pol.wk_scale) that does not depend on L or on spin:
    //   slot 0             H + 2 J_core - x K_core - b wK_core   weight 1
    //   slot 1 + i         J_act[i]                              weight na_i + nb_i
    //   slot 1 + nA + i    K_act[i]                              weight -x n_i^sigma
    //   slot 1 + 2nA + i   wK_act[i]                             weight -b n_i^sigma
    // C^T (sum_s w_s M_s) C = sum_s w_s (C^T M_s C): the MO diagonal and active
    // rows of every microstate are the same weighted sum of the slots' transforms.
    // K slots exist when build_jk_cache populated K_act (an exact-exchange Fock, or its
    // K-only supplement pass): their MO diagonal is then the pair-ERI source (pk|pk),
    // read out via slot_diag_K. fill_coef weighs them by pol.apply_K, so a Fock without
    // exact exchange reads them at weight zero. When build_jk_cache instead read the
    // pairs off the DF tensor, K_act stays empty and the pair-ERI source is reel.pair_k
    // (from pair_exchange_df), not a slot.
    const bool have_K_slots = !reel.K_act.empty();
    const int slot_J  = 1;
    const int slot_K  = slot_J + n_active;
    const int slot_wK = slot_K + (have_K_slots ? n_active : 0);
    const int n_slot  = slot_wK + (pol.apply_wK ? n_active : 0);

    // Curvature: the pair-ERI gamma correction reads the J (and K, when present; else
    // reel.pair_k) slot diagonals over the core+active MOs [0, n_p) as slot_diag rows
    // [0, n_active) and [n_active, 2 n_active).
    const int n_p = Ncore + n_active;
    const size_t n_diag = want_curvature ? static_cast<size_t>(have_K_slots ? 2 : 1) * n_active * n_p : 0;
    if (reel.slot_diag.size() < n_diag) reel.slot_diag.resize(n_diag);
    reel.slot_diag_stride = want_curvature ? n_p : 0;
    reel.slot_diag_J      = want_curvature ? 0 : -1;
    reel.slot_diag_K      = (want_curvature && have_K_slots) ? n_active : -1;
    double* const slot_diag = reel.slot_diag.data();

    std::vector<double> slot_arows(static_cast<size_t>(n_slot) * n_active * mo_width);
    std::vector<double> slot_core_trace(static_cast<size_t>(n_slot), 0.0);
    std::vector<double> act_scratch(static_cast<size_t>(n_active) * N);

    // The core block of the MO diagonal enters only as its sum, tr(D_core M), with
    // D_core = C_core C_core^T over the same MOs the transform uses. Ncore == 0 leaves
    // the core trace zero and D_core unread.
    const double* Dcp = (Ncore > 0) ? D_core->pointer(0)[0] : nullptr;

    // MO diagonal of a symmetric AO matrix over the first n_q MO columns,
    // d[q] = sum_mu C[mu,q] (M C)[mu,q]; mu-outer accumulation keeps both operands and
    // the accumulator at unit stride.
    auto mo_diag = [&](const SharedMatrix& M, int n_q, double* d) {
        C_DGEMM('N', 'N', N, n_q, N, 1.0, M->pointer(0)[0], N, Cp[0], Mn, 0.0, Tp[0], n_q);
        std::fill(d, d + n_q, 0.0);
        for (int mu = 0; mu < N; ++mu) {
            const double* cmu = Cp[mu];
            const double* tmu = Tp[0] + static_cast<size_t>(mu) * n_q;
            for (int q = 0; q < n_q; ++q) d[q] += cmu[q] * tmu[q];
        }
    };

    // Active rows = the n_active x nso half-transform C_active^T M projected onto the MO
    // columns [mo_lo, mo_lo + mo_width); the active diagonal entries sit at column
    // act_col + i, and the off-diagonal bulk is never materialized.
    auto transform_slot = [&](int slot, const SharedMatrix& M) {
        double** Mp = M->pointer(0);
        double* arows = slot_arows.data() + static_cast<size_t>(slot) * n_active * mo_width;
        C_DGEMM('T', 'N', n_active, N, N, 1.0, &Cp[0][Ncore], Mn, Mp[0], N, 0.0,
                act_scratch.data(), N);
        C_DGEMM('N', 'N', n_active, mo_width, N, 1.0, act_scratch.data(), N,
                &Cp[0][mo_lo], Mn, 0.0, arows, mo_width);
        // D_core and M are both symmetric AO matrices, so their elementwise dot is
        // tr(D_core M).
        slot_core_trace[slot] =
            Dcp ? C_DDOT(static_cast<size_t>(N) * N, Mp[0], 1, Dcp, 1) : 0.0;
    };

    // Slot 0 is the only one that has to be accumulated in AO; the rest are the
    // cached JK outputs themselves.
    SharedMatrix F_base = reel.F_alpha_AO_buffer;
    F_base->copy(H);
    if (Ncore > 0 && reel.J_core) F_base->axpy(2.0, reel.J_core);
    if (pol.apply_K  && Ncore > 0 && reel.K_core)  F_base->axpy(-pol.k_scale,  reel.K_core);
    if (pol.apply_wK && Ncore > 0 && reel.wK_core) F_base->axpy(-pol.wk_scale, reel.wK_core);
    transform_slot(0, F_base);
    for (int i = 0; i < n_active; ++i) {
        transform_slot(slot_J + i, reel.J_act[i]);
        if (want_curvature) mo_diag(reel.J_act[i], n_p, slot_diag + static_cast<size_t>(i) * n_p);
    }
    if (have_K_slots)
        for (int i = 0; i < n_active; ++i) {
            transform_slot(slot_K + i, reel.K_act[i]);
            if (want_curvature)
                mo_diag(reel.K_act[i], n_p, slot_diag + static_cast<size_t>(n_active + i) * n_p);
        }
    if (pol.apply_wK)
        for (int i = 0; i < n_active; ++i) transform_slot(slot_wK + i, reel.wK_act[i]);

    std::vector<double> w_ab(n_active);

    // Every (L, spin) output is the same weighted sum of the same slot transforms:
    //   Out(2 nc x arow_w) = Coef(2 nc x n_slot) Slot(n_slot x arow_w),
    //   row 2*j = alpha, row 2*j+1 = beta.
    const int    nL     = static_cast<int>(microstate_Ls.size());
    const size_t arow_w = static_cast<size_t>(n_active) * mo_width;
    const int    n_act2 = n_active * n_active;

    // Staging buffers are sized to a chunk of nc microstates, bounded by kStageBytes.
    constexpr size_t kStageBytes = 8u << 20;
    int chunk = static_cast<int>(kStageBytes / (2 * arow_w * sizeof(double)));
    chunk = std::max(1, std::min(chunk, nL));

    std::vector<double> coef_all(static_cast<size_t>(2 * chunk) * n_slot, 0.0);
    std::vector<double> arow_stage(static_cast<size_t>(2 * chunk) * arow_w);
    std::vector<std::vector<double>> w_a_L(chunk, std::vector<double>(n_active));
    std::vector<std::vector<double>> w_b_L(chunk, std::vector<double>(n_active));

    reel.fock_act.reserve(reel.fock_act.size() + static_cast<size_t>(nL) * 2 * n_act2);

    auto fill_coef = [&](double* c, const double* w_s) {
        c[0] = 1.0;
        for (int i = 0; i < n_active; ++i) c[slot_J + i] = w_ab[i];
        if (pol.apply_K)
            for (int i = 0; i < n_active; ++i) c[slot_K + i] = -pol.k_scale * w_s[i];
        if (pol.apply_wK)
            for (int i = 0; i < n_active; ++i) c[slot_wK + i] = -pol.wk_scale * w_s[i];
    };

    // Read the Fock trace off the diagonal: D_L^sigma = D_core + sum_i n_i c_i c_i^T gives
    // tr(D_L^sigma F_L^sigma) = sum_{k<Ncore} diag[k] + sum_i n_i diag[Ncore+i]: the core
    // sum is the slot-weighted core trace, the active diagonal comes off the active rows,
    // and Fdiag stays zero outside the active block.
    auto emit_spin = [&](int row, const double* w_s, double* Fdiag, double* Farows) {
        std::copy(arow_stage.begin() + static_cast<size_t>(row) * arow_w,
                  arow_stage.begin() + static_cast<size_t>(row + 1) * arow_w, Farows);
        double E_core = 0.0;
        std::fill(Fdiag, Fdiag + mo_width, 0.0);
        const double* c = coef_all.data() + static_cast<size_t>(row) * n_slot;
        for (int s = 0; s < n_slot; ++s) E_core += c[s] * slot_core_trace[s];
        for (int i = 0; i < n_active; ++i)
            Fdiag[act_col + i] = Farows[static_cast<size_t>(i) * mo_width + act_col + i];
        double E_F = E_core;
        for (int i = 0; i < n_active; ++i) E_F += w_s[i] * Fdiag[act_col + i];
        return E_F;
    };

    for (int base = 0; base < nL; base += chunk) {
        const int nc = std::min(chunk, nL - base);

        for (int j = 0; j < nc; ++j) {
            const int L = microstate_Ls[base + j];
            // Lazy per-L size at first touch; the MO extent is set only after form_Shalf.
            if (!reel.F_MO_arows_a_L[L] || reel.F_MO_arows_a_L[L]->coldim(0) != mo_width) {
                reel.F_MO_arows_a_L[L] = std::make_shared<Matrix>(
                    "F_MO_arows_a L=" + std::to_string(L), n_active, mo_width);
                reel.F_MO_arows_b_L[L] = std::make_shared<Matrix>(
                    "F_MO_arows_b L=" + std::to_string(L), n_active, mo_width);
                reel.F_MO_diag_a_L[L].assign(mo_width, 0.0);
                reel.F_MO_diag_b_L[L].assign(mo_width, 0.0);
            }
            // Spin weights (0/1): Coulomb is spin-shared (total density), exchange
            // is spin-resolved (alpha reads na, beta reads nb).
            const auto& m = sa_cassette.microstate(L);
            for (int i = 0; i < n_active; ++i) {
                w_a_L[j][i] = static_cast<double>(m.alpha[i]);
                w_b_L[j][i] = static_cast<double>(m.beta[i]);
                w_ab[i] = w_a_L[j][i] + w_b_L[j][i];
            }
            fill_coef(coef_all.data() + static_cast<size_t>(2 * j) * n_slot, w_a_L[j].data());
            fill_coef(coef_all.data() + static_cast<size_t>(2 * j + 1) * n_slot, w_b_L[j].data());
        }

        C_DGEMM('N', 'N', 2 * nc, static_cast<int>(arow_w), n_slot, 1.0, coef_all.data(),
                n_slot, slot_arows.data(), static_cast<int>(arow_w), 0.0, arow_stage.data(),
                static_cast<int>(arow_w));

        for (int j = 0; j < nc; ++j) {
            const int L = microstate_Ls[base + j];

            reel.E_Fa_L[L] = emit_spin(2 * j, w_a_L[j].data(), reel.F_MO_diag_a_L[L].data(),
                                       reel.F_MO_arows_a_L[L]->pointer(0)[0]);
            reel.E_Fb_L[L] = emit_spin(2 * j + 1, w_b_L[j].data(), reel.F_MO_diag_b_L[L].data(),
                                       reel.F_MO_arows_b_L[L]->pointer(0)[0]);
            if (needs_xc) {
                reel.E_Fa_L[L] += reel.tr_D_Vxc_a_L[L];
                reel.E_Fb_L[L] += reel.tr_D_Vxc_b_L[L];

                // Grid-direct XC: add the per-microstate active rows of C^T V_xc^L C into
                // the MO Fock, which already holds the H+J-K-wK part; the active entries
                // of the diagonal are the diagonal of the active rows.
                const double* Vxa = reel.Vxc_arows_a_L[L]->pointer(0)[0];
                const double* Vxb = reel.Vxc_arows_b_L[L]->pointer(0)[0];
                for (int i = 0; i < n_active; ++i) {
                    const size_t d = static_cast<size_t>(i) * mo_width + act_col + i;
                    reel.F_MO_diag_a_L[L][act_col + i] += Vxa[d];
                    reel.F_MO_diag_b_L[L][act_col + i] += Vxb[d];
                }
                C_DAXPY(arow_w, 1.0, Vxa, 1, reel.F_MO_arows_a_L[L]->pointer(0)[0], 1);
                C_DAXPY(arow_w, 1.0, Vxb, 1, reel.F_MO_arows_b_L[L]->pointer(0)[0], 1);
            }

            // Active blocks of both spins, F_a then F_b. Appended on first build,
            // overwritten on every later one.
            int act_row = reel.fock_act_row[L];
            if (act_row < 0) {
                act_row = static_cast<int>(reel.fock_act.size() / (2 * n_act2));
                reel.fock_act_row[L] = act_row;
                reel.fock_act.resize(reel.fock_act.size() + 2 * n_act2);
            }
            double*       aa = reel.fock_act.data() + static_cast<size_t>(act_row) * 2 * n_act2;
            double*       bb = aa + n_act2;
            const double* Fa = reel.F_MO_arows_a_L[L]->pointer(0)[0] + act_col;
            const double* Fb = reel.F_MO_arows_b_L[L]->pointer(0)[0] + act_col;
            for (int p = 0; p < n_active; ++p) {
                const size_t off = static_cast<size_t>(p) * mo_width;
                for (int q = 0; q < n_active; ++q) {
                    aa[p * n_active + q] = Fa[off + q];
                    bb[p * n_active + q] = Fb[off + q];
                }
            }
        }
    }

    // Curvature diagonals: every row is the MO diagonal of a (W_a, W_b)-weighted sum of
    // the microstate Focks, 2 sum_L (W_a[L] F_L^a + W_b[L] F_L^b); T reads W_a = W_b = C_L,
    // R_k reads W_a = C_L na_k(L), W_b = C_L nb_k(L). The row's AO matrix is the same
    // weighted sum of the slot coefficients over the slot matrices plus twice the
    // matching XC back-projection (V_acc_xc for T, Vxc_R[k] for R_k), transformed once.
    if (want_curvature) {
        const int n_curv = 1 + n_active;
        reel.curv_diag.assign(static_cast<size_t>(n_curv) * Mn, 0.0);
        reel.curv_diag_stride = Mn;
        std::vector<double> c_curv(static_cast<size_t>(n_curv) * n_slot, 0.0);
        std::vector<double> ca(n_slot), cb(n_slot), w_a(n_active), w_b(n_active);
        for (int L : microstate_Ls) {
            const double C2 = 2.0 * reel.C_L[L];
            const auto& m = sa_cassette.microstate(L);
            for (int i = 0; i < n_active; ++i) {
                w_a[i] = static_cast<double>(m.alpha[i]);
                w_b[i] = static_cast<double>(m.beta[i]);
                w_ab[i] = w_a[i] + w_b[i];
            }
            fill_coef(ca.data(), w_a.data());
            fill_coef(cb.data(), w_b.data());
            for (int s = 0; s < n_slot; ++s) c_curv[s] += C2 * (ca[s] + cb[s]);
            for (int k = 0; k < n_active; ++k) {
                double* ck = c_curv.data() + static_cast<size_t>(1 + k) * n_slot;
                for (int s = 0; s < n_slot; ++s) ck[s] += C2 * (w_a[k] * ca[s] + w_b[k] * cb[s]);
            }
        }
        // Slot matrices in slot order; slot 0 (F_base) is the only one not held by the
        // JK cache, so the row's AO sum needs its own buffer.
        std::vector<SharedMatrix> slot_M(n_slot);
        slot_M[0] = F_base;
        for (int i = 0; i < n_active; ++i) slot_M[slot_J + i] = reel.J_act[i];
        if (have_K_slots)
            for (int i = 0; i < n_active; ++i) slot_M[slot_K + i] = reel.K_act[i];
        if (pol.apply_wK)
            for (int i = 0; i < n_active; ++i) slot_M[slot_wK + i] = reel.wK_act[i];
        if (!reel.curv_AO_buffer || reel.curv_AO_buffer->rowspi()[0] != N)
            reel.curv_AO_buffer = std::make_shared<Matrix>("curv_AO_buffer", N, N);
        SharedMatrix M_r = reel.curv_AO_buffer;
        for (int r = 0; r < n_curv; ++r) {
            const double* c = c_curv.data() + static_cast<size_t>(r) * n_slot;
            M_r->zero();
            for (int s = 0; s < n_slot; ++s)
                if (c[s] != 0.0) M_r->axpy(c[s], slot_M[s]);
            if (needs_xc) M_r->axpy(2.0, r == 0 ? reel.V_acc_xc : reel.Vxc_R[r - 1]);
            mo_diag(M_r, Mn, reel.curv_diag.data() + static_cast<size_t>(r) * Mn);
        }
    } else {
        reel.curv_diag.clear();
        reel.curv_diag_stride = 0;
    }
    timer_off("REKS: SA Fock AO->MO transform");
}

void fill_missing_si_focks(
    studio::Reel&                          reel,
    const studio::Cassette&                sa_cassette,
    const std::vector<studio::Cassette>&   si_cassettes,
    int                                Ncore,
    psi::SuperFunctional&              functional,
    xc::MicrostateXC*                  xc,
    const SharedMatrix&                Ca_full,
    const std::vector<int>&            active_mo,
    psi::JK&                           jk,
    const SharedMatrix&                H,
    bool                               keep_full_mo_rows) {
    // L_to_build: union of the SI cassettes' missing L; per-L outputs are independent.
    std::set<int> built;
    std::vector<int> L_to_build;
    for (const studio::Cassette& si_cassette : si_cassettes) {
        for (int L : si_cassette.microstates()) {
            if (sa_cassette.active(L)) continue;       // built during SCF
            if (!built.insert(L).second) continue;     // built for an earlier SI cassette
            L_to_build.push_back(L);
        }
    }
    if (L_to_build.empty()) return;

    const int n_active = sa_cassette.n_active_orbitals();
    // The energy tract reads only the active block of these rows; the gradient's
    // rotation channel reads them over the whole MO range, so it asks for the full
    // width and for the rows to survive the release below.
    const int mo_lo    = keep_full_mo_rows ? 0 : Ncore;
    const int mo_width = keep_full_mo_rows ? Ca_full->colspi()[0] : n_active;

    // F_acc is SCF-only, so the AO back-projection is not asked for; the weights
    // passed are the live reel.C_L (irrelevant to the per-L MO outputs). The gradient
    // assembles the XC class rows of its patterns from the stored rows and needs the
    // core rows too.
    build_microstate_xc(reel, sa_cassette, L_to_build, Ncore, functional,
                              xc, Ca_full, active_mo, reel.C_L,
                              mo_lo, mo_width, /*want_v_acc=*/false, /*want_R_acc=*/false,
                              /*want_core_rows=*/keep_full_mo_rows);

    // Local D_core over Ca_full (not reel.D_core, built from the live Ca_).
    // Stored in temp_buffer; the transform below forms no curvature and leaves it
    // unwritten.
    SharedMatrix D_core;
    if (Ncore > 0) {
        const int N  = Ca_full->rowspi()[0];
        const int Mn = Ca_full->colspi()[0];
        double** Cp = Ca_full->pointer(0);
        double** Tp = reel.temp_buffer->pointer(0);
        C_DGEMM('N', 'T', N, N, Ncore, 1.0, Cp[0], Mn, Cp[0], Mn, 0.0, Tp[0], N);
        D_core = reel.temp_buffer;
    }
    build_sa_focks_MO(reel, sa_cassette, L_to_build, Ncore, functional, jk, H,
                      D_core, /*want_curvature=*/false, mo_lo, mo_width);

    // The active blocks live in reel.fock_act, so the energy tract has no further use
    // for these rows and they are released. The gradient's rotation channel does read
    // them, and then they stay.
    if (keep_full_mo_rows) return;
    for (int L : L_to_build) {
        reel.F_MO_arows_a_L[L].reset();
        reel.F_MO_arows_b_L[L].reset();
        reel.Vxc_arows_a_L[L].reset();
        reel.Vxc_arows_b_L[L].reset();
        reel.Vxc_crows_a_L[L].reset();
        reel.Vxc_crows_b_L[L].reset();
        reel.F_MO_diag_a_L[L] = std::vector<double>{};
        reel.F_MO_diag_b_L[L] = std::vector<double>{};
    }
}

void build_si_microstate_focks(const studio::Reel&                  reel,
                               const studio::Cassette&              cassette,
                               const studio::Cassette&              sa_cassette,
                               double                             E_const,
                               bool                               needs_xc,
                               std::vector<double>&               E_L) {
    const int n_active = cassette.n_active_orbitals();

    for (int Ls : cassette.microstates()) {
        if (sa_cassette.active(Ls)) continue;  // already built in the SCF live set

        const auto& m = cassette.microstate(Ls);
        const int alpha_idx = studio::base_density_index(m, n_active, /*beta=*/false);
        const int beta_idx  = studio::base_density_index(m, n_active, /*beta=*/true);

        E_L[Ls] = microstate_energy(reel, Ls, alpha_idx, beta_idx,
                                    E_const, needs_xc).total;
    }
}

void assemble_F_reks_MO(studio::Reel&                        reel,
                        const studio::Cassette&              sa_cassette,
                        const std::vector<double>&         C_L,
                        const std::vector<int>&            active_mo,
                        int                                Ncore,
                        int                                N,
                        SharedMatrix                       F_reks_MO) {
    if (reel.lagrangians_frozen) {
        throw PSIEXCEPTION(
            "scf::assemble_F_reks_MO called after lagrangians frozen "
            "(post-SCF). This invariant guards Stage III / compute_si from "
            "rebuilding the coupling Fock and Lagrangians.");
    }
    F_reks_MO->zero();
    reel.lagrangians.assign(
        static_cast<size_t>(sa_cassette.n_lagrangian_pairs()), 0.0);

    const int n_active       = sa_cassette.n_active_orbitals();
    const int n_pairs        = sa_cassette.n_lagrangian_pairs();
    double**  F              = F_reks_MO->pointer(0);

    // f_eff is independent of L (depends only on reel.fon_state).
    std::vector<double> f_eff;
    compute_all_f_eff(sa_cassette, reel.fon_state, f_eff);
    std::vector<int>    act(n_active);
    int last_active = 0;
    for (int i = 0; i < n_active; ++i) {
        act[i] = active_mo[i];
        if (act[i] > last_active) last_active = act[i];
    }

    std::vector<int>    n_alpha(n_active), n_beta(n_active);
    std::vector<double> W_diag_a(n_active), W_diag_b(n_active);

    // REKS coupling Fock: per microstate L, accumulate block-weighted F_MO_L rows,
    // weights from C_L, occupations n_a/n_b, and effective FON f_eff (omf=1-f_eff):
    //   active diag (i)      : 0.5 C_L n_s[i]/f_eff[i]                 * F_diag_s
    //   core-active (c,i)    : 0.5 C_L (1-n_s[i])/omf[i]              * F_arows_s[i][c]
    //   active-virt (i,v)    : 0.5 C_L n_s[i]/f_eff[i]                * F_arows_s[i][v]
    //   active-active (i<j)  : C_L (n_s[i]-n_s[j]) sign(f_eff[i]-f_eff[j]) * F_arows_s[i][aj]
    // summed over spin s in {a,b}. Singular 1/f_eff and 1/omf gated at FON_THRESHOLD.
    //
    // L ranges over sa_cassette.microstates(); C_L is zero outside that set.
    for (int L : sa_cassette.microstates()) {
        const auto&   micro = sa_cassette.microstate(L);
        const double  Cl    = C_L[L];
        // Per-L store: full diagonal + active rows (row i = MO Ncore+i).
        // F_MO is symmetric, so core-active F_MO(c,ai) = Farows_a[i][c].
        const double* Fdiag_a  = reel.F_MO_diag_a_L[L].data();
        const double* Fdiag_b  = reel.F_MO_diag_b_L[L].data();
        double**      Farows_a = reel.F_MO_arows_a_L[L]->pointer(0);
        double**      Farows_b = reel.F_MO_arows_b_L[L]->pointer(0);

        for (int i = 0; i < n_active; ++i) {
            n_alpha[i] = micro.alpha[i];
            n_beta[i]  = micro.beta[i];
            W_diag_a[i] = (f_eff[i] > constants::FON_THRESHOLD)
                              ? 0.5 * Cl * n_alpha[i] / f_eff[i] : 0.0;
            W_diag_b[i] = (f_eff[i] > constants::FON_THRESHOLD)
                              ? 0.5 * Cl * n_beta[i]  / f_eff[i] : 0.0;
        }
        // Bulk off-diagonal blocks (core-core, virt-virt, core-virt) are read at
        // the uniform weight 0.5*C_L; their L-sum is 0.5 * F_acc_MO (added once
        // after this loop), not accumulated per-L here.

        // Active diagonal
        for (int i = 0; i < n_active; ++i) {
            int ai = act[i];
            F[ai][ai] += W_diag_a[i] * Fdiag_a[ai] + W_diag_b[i] * Fdiag_b[ai];
        }
        // Core-active coupling
        for (int i = 0; i < n_active; ++i) {
            int ai = act[i];
            double omf = 1.0 - f_eff[i];
            double Wca_a = (omf > constants::FON_THRESHOLD)
                              ? 0.5 * Cl * (1 - n_alpha[i]) / omf : 0.0;
            double Wca_b = (omf > constants::FON_THRESHOLD)
                              ? 0.5 * Cl * (1 - n_beta[i])  / omf : 0.0;
            for (int c = 0; c < Ncore; ++c) {
                F[c][ai] += Wca_a * Farows_a[i][c] + Wca_b * Farows_b[i][c];
            }
        }
        // Active-virtual coupling
        for (int i = 0; i < n_active; ++i) {
            int ai = act[i];
            for (int v = last_active + 1; v < N; ++v) {
                F[ai][v] += W_diag_a[i] * Farows_a[i][v] + W_diag_b[i] * Farows_b[i][v];
            }
        }
        // Active-active coupling (all pairs i<j)
        for (int i = 0; i < n_active; ++i) {
            for (int j = i + 1; j < n_active; ++j) {
                int ai = act[i];
                int aj = act[j];
                int sign_ij = (f_eff[i] > f_eff[j]) ? 1
                              : ((f_eff[i] < f_eff[j]) ? -1 : 0);
                double Wij_a = Cl * (n_alpha[i] - n_alpha[j]) * sign_ij;
                double Wij_b = Cl * (n_beta[i]  - n_beta[j])  * sign_ij;
                F[ai][aj] += Wij_a * Farows_a[i][aj] + Wij_b * Farows_b[i][aj];
            }
        }

        // Lagrange multiplier per pair (orb_from -> orb_to):
        //   lambda_p += sum_s C_L n_s[orb_from] * F_arows_s[orb_from][act[orb_to]]
        for (int p = 0; p < n_pairs; ++p) {
            const auto& pr = sa_cassette.lagrangian_pair(p);
            int aj = act[pr.orb_to];
            reel.lagrangians[p] +=
                Cl * (n_alpha[pr.orb_from] * Farows_a[pr.orb_from][aj]
                    + n_beta [pr.orb_from] * Farows_b[pr.orb_from][aj]);
        }
    }

    // Uniform-weight bulk (core-core, virt-virt, core-virt) = 0.5 * F_acc_MO.
    {
        double** Facc = reel.F_acc_MO->pointer(0);
        for (int i = 0; i < Ncore; ++i)
            for (int j = i; j < Ncore; ++j)
                F[i][j] += 0.5 * Facc[i][j];
        for (int i = last_active + 1; i < N; ++i)
            for (int j = i; j < N; ++j)
                F[i][j] += 0.5 * Facc[i][j];
        for (int i = 0; i < Ncore; ++i)
            for (int j = last_active + 1; j < N; ++j)
                F[i][j] += 0.5 * Facc[i][j];
    }

    // Symmetrize F (lower triangle from upper) in kTile x kTile blocks.
    constexpr int kTile = 64;
    for (int i0 = 0; i0 < N; i0 += kTile) {
        const int i1 = std::min(i0 + kTile, N);
        for (int j0 = i0; j0 < N; j0 += kTile) {
            const int j1 = std::min(j0 + kTile, N);
            for (int i = i0; i < i1; ++i)
                for (int j = std::max(j0, i + 1); j < j1; ++j) F[j][i] = F[i][j];
        }
    }
}

void compute_gamma_vectors(int                        Ncore,
                           int                        n_act,
                           const studio::Reel&        reel,
                           const studio::Cassette&    sa_cassette,
                           double                     x_alpha,
                           int                        iteration,
                           std::vector<double>&       gamma_aa,
                           std::vector<double>&       gamma_ca) {
    const int n_p = reel.slot_diag_stride;

    // J(p,k) = (pp|kk), K(p,k) = (pk|pk) over the core+active MOs p and the active k:
    // MO-diagonal slices of the J_act/K_act Fock slots (reks_reel.h), or, for a
    // functional without exact exchange on a DF backend, the pair exchange read off the
    // backend's half transform (reel.pair_k).
    const bool pair_from_slots = reel.slot_diag_K >= 0;
    if (!pair_from_slots && reel.pair_k.empty())
        throw PSIEXCEPTION(
            "compute_gamma_vectors: no plain (pk|pk) available. A wcombine JK folds "
            "exact exchange into wK, leaving no K to read; set WCOMBINE false.");
    if (n_p != Ncore + n_act)
        throw PSIEXCEPTION(
            "compute_gamma_vectors: the SA Fock MO transform formed no curvature this "
            "iteration, so no slot diagonals cover the core+active MOs.");
    auto J_pk = [&](int p, int k) {
        return reel.slot_diag[static_cast<size_t>(reel.slot_diag_J + k) * n_p + p];
    };
    auto K_pk = [&](int p, int k) {
        return pair_from_slots ? reel.slot_diag[static_cast<size_t>(reel.slot_diag_K + k) * n_p + p]
                               : reel.pair_k[static_cast<size_t>(k) * reel.pair_k_stride + p];
    };

    // loc < Ncore -> core (1,1); else active occupations.
    auto get_occ = [&](int L, int loc) -> std::pair<int, int> {
        if (loc < Ncore) return {1, 1};
        int act = loc - Ncore;
        return {sa_cassette.microstate(L).alpha[act], sa_cassette.microstate(L).beta[act]};
    };

    // Diagonal of the 2e orbital Hessian on the pair (i,j), SA-averaged over the
    // microstates with weight C_L. Setting r2 = r1 in A2e (reks_gradient_engine.h)
    // collapses its ERIs onto the pair quantities held here, (ij|ij) = K_ij and
    // (ii|jj) = J_ij, so with dna = na_i - na_j and dnb = nb_i - nb_j:
    //   coul = K_ij,  exch = x_alpha (J_ij + K_ij) / 2
    //   gamma_ij = 2 sum_L C_L [ (dna^2 + dnb^2)(coul - exch) + 2 dna dnb coul ]
    // coul carries full weight for every functional; exact exchange enters the energy
    // at x_alpha and leaves the curvature scaled the same way. Not represented: the
    // erf-attenuated exchange of a range-separated functional (no (pp|kk)_omega slot),
    // and the XC kernel -- the same limits A2e itself carries.
    auto compute_gamma = [&](int i_loc, int j_loc, double J_ij, double K_ij) -> double {
        const double coul = K_ij;
        const double exch = 0.5 * x_alpha * (J_ij + K_ij);
        double h2e = 0.0;

        for (int L : sa_cassette.microstates()) {
            const double CL = reel.C_L[L];
            if (std::abs(CL) < 1e-14) continue;

            auto [na_i, nb_i] = get_occ(L, i_loc);
            auto [na_j, nb_j] = get_occ(L, j_loc);
            const double dna = na_i - na_j;
            const double dnb = nb_i - nb_j;

            h2e += CL * ((dna * dna + dnb * dnb) * (coul - exch) + 2.0 * dna * dnb * coul);
        }

        return 2.0 * h2e;
    };

    int n_rot_aa = n_act * (n_act - 1) / 2;
    gamma_aa.resize(n_rot_aa);
    {
        int idx = 0;
        for (int i = 0; i < n_act; ++i) {
            for (int j = i + 1; j < n_act; ++j) {
                gamma_aa[idx++] = compute_gamma(Ncore + i, Ncore + j,
                                                J_pk(Ncore + i, j), K_pk(Ncore + i, j));
            }
        }
    }

    // Core orbitals carry (na, nb) = (1, 1) in every microstate, so the SA-averaged
    // coefficients of a core-active pair depend on the active index alone: one core row
    // fixes them for all of them, and only the pair ERIs vary with c.
    gamma_ca.resize(Ncore * n_act);
    if (Ncore > 0) {
        for (int k = 0; k < n_act; ++k) {
            const double g_J = compute_gamma(0, Ncore + k, 1.0, 0.0);
            const double g_K = compute_gamma(0, Ncore + k, 0.0, 1.0);
            for (int c = 0; c < Ncore; ++c)
                gamma_ca[c * n_act + k] = g_J * J_pk(c, k) + g_K * K_pk(c, k);
        }
    }

    if (report::reports(5)) {
        outfile->Printf("  [GVB-DIIS] iter=%d gamma_aa (%d pairs):", iteration, n_rot_aa);
        for (int i = 0; i < n_rot_aa; ++i) outfile->Printf(" %.6f", gamma_aa[i]);
        outfile->Printf("\n");
        if (Ncore > 0) {
            outfile->Printf("  [GVB-DIIS] iter=%d gamma_ca (%d pairs): min=%.6f max=%.6f\n", iteration, Ncore * n_act,
                            *std::min_element(gamma_ca.begin(), gamma_ca.end()),
                            *std::max_element(gamma_ca.begin(), gamma_ca.end()));
        }
    }
}

}  // namespace scf
}  // namespace reks
}  // namespace psi
