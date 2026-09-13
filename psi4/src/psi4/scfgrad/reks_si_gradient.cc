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

#include "reks_nuclear_gradient.h"
#include "jk_grad.h"

#include "psi4/libscf_solver/reks.h"
#include "psi4/libfock/v.h"
#include "psi4/libfunctional/superfunctional.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libmints/extern.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/mintshelper.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/vector.h"
#include "psi4/liboptions/liboptions.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/process.h"
#include "psi4/libqt/qt.h"
#include "psi4/psi4-dec.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <map>
#include <string>
#include <vector>

namespace psi {
namespace scfgrad {

namespace {

// True iff A and B hold identical content. Both are column copies of the
// same Ca_, so equal occupations give bitwise-equal matrices without needing
// pointer identity.
bool same_orbitals(const SharedMatrix& A, const SharedMatrix& B) {
    if (A->rowspi()[0] != B->rowspi()[0] || A->colspi()[0] != B->colspi()[0]) return false;
    const size_t n = A->rowspi()[0] * (size_t)A->colspi()[0];
    if (n == 0) return true;
    const double* a = A->pointer(0)[0];
    const double* b = B->pointer(0)[0];
    return std::equal(a, a + n, b);
}

// Engine parity probe (env REKS_JKGRAD_PARITY): pushes the same physical
// content as a native cross set and as its quad-expansion reference,
//   cross(D1, S) == quad(S+P1) - quad(P1) - quad(S+P2) + quad(P2),
// for D1 = P1 - P2 = sym(U V^T) with U = [X1, X2], V = [X1, -X2] (a genuine
// U != V bilinear whose reference needs no PSD split). Probe 2 checks the
// J-only dense-D1 kind against the wK=0 quad expansion with K co-running
// (the load-bearing one-sweep merge scenario). Runs on the active SCF_TYPE
// engine, meant to be exercised under both PK and DF. Reports
// [JKGRAD-PARITY] lines.
void run_jkgrad_parity_probe(std::shared_ptr<scf::REKS> wfn,
                             std::shared_ptr<MintsHelper> mints, size_t jk_memory) {
    const SharedMatrix Ca_full = wfn->Ca();
    const int nso = Ca_full->rowspi()[0];
    const int nmo = Ca_full->colspi()[0];
    double** Cp = Ca_full->pointer(0);

    // Deterministic probe factors from real orbital columns.
    auto X1 = std::make_shared<Matrix>("X1", nso, 1);
    auto X2 = std::make_shared<Matrix>("X2", nso, 1);
    for (int mu = 0; mu < nso; ++mu) {
        X1->pointer(0)[mu][0] = Cp[mu][0] + 0.31 * Cp[mu][nmo - 1];
        X2->pointer(0)[mu][0] = 0.7 * Cp[mu][std::min(1, nmo - 1)] - 0.17 * Cp[mu][0];
    }
    auto outer = [&](const SharedMatrix& X) {
        auto P = std::make_shared<Matrix>("P", nso, nso);
        P->gemm(false, true, 1.0, X, X, 0.0);
        return P;
    };
    auto P1 = outer(X1);
    auto P2 = outer(X2);
    auto U = std::make_shared<Matrix>("U", nso, 2);
    auto V = std::make_shared<Matrix>("V", nso, 2);
    for (int mu = 0; mu < nso; ++mu) {
        U->pointer(0)[mu][0] = X1->pointer(0)[mu][0];
        U->pointer(0)[mu][1] = X2->pointer(0)[mu][0];
        V->pointer(0)[mu][0] = X1->pointer(0)[mu][0];
        V->pointer(0)[mu][1] = -X2->pointer(0)[mu][0];
    }
    auto D1 = P1->clone();
    D1->subtract(P2);

    // Source set: microstate 0.
    SharedMatrix C2a = wfn->microstate_occupied_orbitals(0, true);
    SharedMatrix C2b = wfn->microstate_occupied_orbitals(0, false);
    SharedMatrix D2a = wfn->microstate_density(0, true);
    SharedMatrix D2b = wfn->microstate_density(0, false);
    auto D2t = D2a->clone();
    D2t->add(D2b);

    auto zeroC = std::make_shared<Matrix>("C0", nso, 0);
    auto zeroD = std::make_shared<Matrix>("D0", nso, nso);
    auto concat = [&](const SharedMatrix& A, const SharedMatrix& B) {
        const int ca = A->colspi()[0];
        const int cb = B->colspi()[0];
        auto C = std::make_shared<Matrix>("C_cat", nso, ca + cb);
        for (int mu = 0; mu < nso; ++mu) {
            for (int j = 0; j < ca; ++j) C->pointer(0)[mu][j] = A->pointer(0)[mu][j];
            for (int j = 0; j < cb; ++j) C->pointer(0)[mu][ca + j] = B->pointer(0)[mu][j];
        }
        return C;
    };
    // Quad set with the alpha/beta swap the engine requires (nb <= na).
    auto add_quad = [&](std::shared_ptr<JKGrad>& jk, int slot, SharedMatrix Ca, SharedMatrix Cb,
                        SharedMatrix Da, SharedMatrix Db, double wJ, double wK) {
        if (Cb->colspi()[0] > Ca->colspi()[0]) {
            std::swap(Ca, Cb);
            std::swap(Da, Db);
        }
        auto Dt = Da->clone();
        Dt->add(Db);
        jk->add_density(slot, Ca, Cb, Da, Db, Dt, wJ, wK);
    };
    auto make_engine = [&]() {
        auto jk = JKGrad::build_JKGrad(1, mints);
        jk->set_memory(jk_memory);
        jk->set_print(0);
        jk->set_do_J(true);
        jk->set_do_K(true);
        jk->set_do_wK(false);
        return jk;
    };
    auto diff = [](const SharedMatrix& A, const SharedMatrix& B) {
        auto T = A->clone();
        T->subtract(B);
        return T->absmax();
    };

    double worst = 0.0;
    const double w = 0.7;

    // => Probe 1: factored cross (slot 1) + co-running quad (slot 0) <= //
    {
        auto jkA = make_engine();
        add_quad(jkA, 0, C2a, C2b, D2a, D2b, 0.35, 0.35);
        jkA->add_cross_density(1, U, V, nullptr, C2a, D2a, D2t, w, w);
        jkA->compute_gradient();

        auto jkB = make_engine();
        add_quad(jkB, 0, C2a, C2b, D2a, D2b, 0.35, 0.35);
        {
            auto DaP1 = D2a->clone();
            DaP1->add(P1);
            add_quad(jkB, 1, concat(C2a, X1), C2b, DaP1, D2b, +w, +w);
            add_quad(jkB, 1, X1, zeroC, P1, zeroD, -w, -w);
            auto DaP2 = D2a->clone();
            DaP2->add(P2);
            add_quad(jkB, 1, concat(C2a, X2), C2b, DaP2, D2b, -w, -w);
            add_quad(jkB, 1, X2, zeroC, P2, zeroD, +w, +w);
        }
        jkB->compute_gradient();

        for (int s = 0; s < 2; ++s) {
            const double dJ = diff(jkA->slot_gradients(s).at("Coulomb"),
                                   jkB->slot_gradients(s).at("Coulomb"));
            const double dK = diff(jkA->slot_gradients(s).at("Exchange"),
                                   jkB->slot_gradients(s).at("Exchange"));
            worst = std::max(worst, std::max(dJ, dK));
            outfile->Printf("  [JKGRAD-PARITY] probe1 slot %d: J diff = %.3e, K diff = %.3e\n",
                            s, dJ, dK);
        }
    }

    // => Probe 2: J-only dense-D1 cross, K co-running and untouched <= //
    {
        const double wf = 0.6;
        auto jkA = make_engine();
        add_quad(jkA, 0, C2a, C2b, D2a, D2b, 1.0, 1.0);
        jkA->add_cross_density(0, nullptr, nullptr, D1, nullptr, nullptr, D2t, wf, 0.0);
        jkA->compute_gradient();

        auto jkB = make_engine();
        add_quad(jkB, 0, C2a, C2b, D2a, D2b, 1.0, 1.0);
        auto Dsum = D1->clone();
        Dsum->add(D2t);
        jkB->add_density(0, zeroC, zeroC, Dsum, zeroD, Dsum, +wf, 0.0);
        jkB->add_density(0, zeroC, zeroC, D1, zeroD, D1, -wf, 0.0);
        jkB->add_density(0, zeroC, zeroC, D2t, zeroD, D2t, -wf, 0.0);
        jkB->compute_gradient();

        const double dJ = diff(jkA->gradients().at("Coulomb"), jkB->gradients().at("Coulomb"));
        const double dK = diff(jkA->gradients().at("Exchange"), jkB->gradients().at("Exchange"));
        worst = std::max(worst, std::max(dJ, dK));
        outfile->Printf("  [JKGRAD-PARITY] probe2: J diff = %.3e, K diff = %.3e\n", dJ, dK);
    }

    outfile->Printf("  [JKGRAD-PARITY] RESULT max diff = %.3e -> %s\n", worst,
                    (worst <= 1.0e-12 ? "PASS" : "FAIL"));
}

}  // namespace

SharedMatrix reks_si_gradient(std::shared_ptr<scf::REKS> wfn, Options& options) {
    auto molecule = wfn->molecule();
    auto basisset = wfn->basisset();
    const int natom = molecule->natom();
    auto functional = wfn->functional();
    if (functional->needs_xc()) {
        if (functional->ansatz() >= 2)
            throw PSIEXCEPTION("reks_si_gradient: no analytic SI gradient for "
                               "MGGA functionals; use dertype=0.");
        if (functional->needs_vv10())
            throw PSIEXCEPTION("reks_si_gradient: no analytic SI gradient for "
                               "VV10 functionals; use dertype=0.");
        if (functional->is_x_lrc())
            throw PSIEXCEPTION("reks_si_gradient: no analytic SI gradient for "
                               "LRC functionals; use dertype=0.");
    }

    const auto targets = wfn->build_si_gradient_data();
    if (targets.empty()) throw PSIEXCEPTION("reks_si_gradient: empty target set");
    const auto& residuals = wfn->si_residual_data();
    const auto& models = wfn->si_model_data();

    const std::string scf_type = options.get_str("SCF_TYPE");
    const bool exact_eri =
        (scf_type == "PK" || scf_type == "DIRECT" || scf_type == "OUT_OF_CORE");
    const bool df_eri =
        (scf_type == "DF" || scf_type == "MEM_DF" || scf_type == "DISK_DF");
    if (!exact_eri && !df_eri)
        throw PSIEXCEPTION("reks_si_gradient: no analytic JK-gradient engine for "
                           "SCF_TYPE " + scf_type + "; use dertype=0.");
    auto mints = wfn->mintshelper();
    if (df_eri && mints->get_basisset("DF_BASIS_SCF")->nbf() == 0)
        throw PSIEXCEPTION("reks_si_gradient: DF_BASIS_SCF staged as zero basis.");

    const double g_hf = functional->x_alpha();
    const bool is_hybrid = functional->is_x_hybrid();
    const size_t jk_memory =
        static_cast<size_t>(options.get_double("SCF_MEM_SAFETY_FACTOR") *
                            Process::environment.get_memory() / 8L);

    const int dbg = wfn->reks_debug();

    outfile->Printf("\n");
    outfile->Printf("         ------------------------------------------------------------\n");
    outfile->Printf("                             SI-SA-REKS ANALYTIC GRAD                \n");
    outfile->Printf("         ------------------------------------------------------------\n\n");
    outfile->Printf("    SCF_TYPE = %s   hybrid = %s   x_alpha = %.4f   needs_xc = %s\n",
                    scf_type.c_str(), (is_hybrid ? "yes" : "no"), g_hf,
                    (functional->needs_xc() ? "yes" : "no"));
    outfile->Printf("    state targets = %zu   channel-(C) microstates = (see below)\n\n",
                    targets.size());

    if (std::getenv("REKS_JKGRAD_PARITY")) run_jkgrad_parity_probe(wfn, mints, jk_memory);

    // Channel (G), state-independent.
    SharedMatrix g_nuclear = SharedMatrix(
        molecule->nuclear_repulsion_energy_deriv1(wfn->get_dipole_field_strength())
            .clone());
    SharedMatrix g_disp;
    if (wfn->has_array_variable("-D Gradient"))
        g_disp = wfn->array_variable("-D Gradient");

    // => One derivative sweep for channels (C) + (D) + (E) + (F) <= //
    //
    // Slot layout: one slot per microstate L of the channel-(C) union (unit
    // weight; the per-target C~_{L,m} weights fold into the slot gradients
    // after the sweep) followed by one slot per target carrying its (D)/(E)
    // bilinears (per-(L,spin) factored entries against the source microstate)
    // and (F) J-only cross bilinears.
    // c_Ls = { L : max over all targets/residuals/models of |C_eff[L]| >= 1e-14 }.
    std::vector<int> c_Ls;
    {
        size_t n_micro = 0;
        for (const auto& d : targets) n_micro = std::max(n_micro, d.C_eff.size());
        for (const auto& r : residuals) n_micro = std::max(n_micro, r.C_eff.size());
        for (const auto& m : models) n_micro = std::max(n_micro, m.C_eff.size());
        for (size_t L = 0; L < n_micro; ++L) {
            double wmax = 0.0;
            for (const auto& d : targets)
                if (L < d.C_eff.size()) wmax = std::max(wmax, std::abs(d.C_eff[L]));
            for (const auto& r : residuals)
                if (L < r.C_eff.size()) wmax = std::max(wmax, std::abs(r.C_eff[L]));
            for (const auto& m : models)
                if (L < m.C_eff.size()) wmax = std::max(wmax, std::abs(m.C_eff[L]));
            if (wmax >= 1e-14) c_Ls.push_back(static_cast<int>(L));
        }
    }
    const int nL = static_cast<int>(c_Ls.size());
    if (dbg >= 1)
        outfile->Printf("    [SI-GRAD] channel-(C) union microstates: %d\n", nL);

    reks::StageBucket* const stages = wfn->stage_bucket();
    reks::ScopedStage _ss_slots(stages, "grad_jk_slots");
    auto jk = JKGrad::build_JKGrad(1, mints);
    jk->set_memory(jk_memory);
    jk->set_do_J(true);
    jk->set_do_K(is_hybrid);
    jk->set_do_wK(false);

    bool any_set = false;
    for (int li = 0; li < nL; ++li) {
        const int L = c_Ls[li];
        SharedMatrix Ca = wfn->microstate_occupied_orbitals(L, true);
        SharedMatrix Cb = wfn->microstate_occupied_orbitals(L, false);
        SharedMatrix Da = wfn->microstate_density(L, true);
        SharedMatrix Db = wfn->microstate_density(L, false);
        if (same_orbitals(Ca, Cb)) Cb = Ca;
        if (Cb->colspi()[0] > Ca->colspi()[0]) {  // engine requires nb <= na
            std::swap(Ca, Cb);
            std::swap(Da, Db);
        }
        auto Dt = Da->clone();
        Dt->add(Db);
        jk->add_density(li, Ca, Cb, Da, Db, Dt, 1.0, 1.0);
        any_set = true;
    }

    std::map<int, SharedMatrix> Dt_of;  // microstate L -> total density
    auto Dt_at = [&](int L) {
        auto& Dt = Dt_of[L];
        if (!Dt) {
            Dt = wfn->microstate_density(L, true)->clone();
            Dt->add(wfn->microstate_density(L, false));
        }
        return Dt;
    };
    std::vector<bool> slot_used(targets.size(), false);
    for (size_t t = 0; t < targets.size(); ++t) {
        const auto& d = targets[t];
        const int slot = nL + static_cast<int>(t);
        for (const auto& e : d.rt_entries) {
            SharedMatrix C2 = wfn->microstate_occupied_orbitals(e.L, e.spin == 0);
            SharedMatrix D2s = wfn->microstate_density(e.L, e.spin == 0);
            jk->add_cross_density(slot, e.U_ao, e.V_ao, nullptr, C2, D2s, Dt_at(e.L),
                                  1.0, 1.0);
            slot_used[t] = true;
        }
        for (const auto& f : d.f_entries) {
            jk->add_cross_density(slot, nullptr, nullptr, f.D1_ao, nullptr, nullptr,
                                  f.D2_ao, f.weight, 0.0);
            slot_used[t] = true;
        }
        any_set = any_set || slot_used[t];
    }

    // Residual-NAC 2e response slots: the z_M orbital-rotation density's Coulomb/
    // exchange gradient per pair, cross-contracted against the SA microstate
    // densities -- the channel-(D) construction of the state target slots, with
    // z_M in place of the state Z. Supplies the two-electron cancellation of
    // core_h(P_zM) (channel A of the residual sweep).
    const int resid_slot0 = nL + static_cast<int>(targets.size());
    std::vector<bool> resid_slot_used(residuals.size(), false);
    for (size_t ri = 0; ri < residuals.size(); ++ri) {
        const int slot = resid_slot0 + static_cast<int>(ri);
        for (const auto& e : residuals[ri].rt_entries) {
            SharedMatrix C2 = wfn->microstate_occupied_orbitals(e.L, e.spin == 0);
            SharedMatrix D2s = wfn->microstate_density(e.L, e.spin == 0);
            jk->add_cross_density(slot, e.U_ao, e.V_ao, nullptr, C2, D2s, Dt_at(e.L),
                                  1.0, 1.0);
            resid_slot_used[ri] = true;
        }
        any_set = any_set || resid_slot_used[ri];
    }

    // Model-NAC 2e response slots: the transition column's (D)/(E) bilinears and
    // (F) J-only cross bilinears -- the channel-(D)/(E)/(F) construction of the
    // state target slots on the transition density (bra a_I, ket a_J).
    const int model_slot0 = resid_slot0 + static_cast<int>(residuals.size());
    std::vector<bool> model_slot_used(models.size(), false);
    for (size_t mi = 0; mi < models.size(); ++mi) {
        const int slot = model_slot0 + static_cast<int>(mi);
        for (const auto& e : models[mi].rt_entries) {
            SharedMatrix C2 = wfn->microstate_occupied_orbitals(e.L, e.spin == 0);
            SharedMatrix D2s = wfn->microstate_density(e.L, e.spin == 0);
            jk->add_cross_density(slot, e.U_ao, e.V_ao, nullptr, C2, D2s, Dt_at(e.L),
                                  1.0, 1.0);
            model_slot_used[mi] = true;
        }
        for (const auto& f : models[mi].f_entries) {
            jk->add_cross_density(slot, nullptr, nullptr, f.D1_ao, nullptr, nullptr,
                                  f.D2_ao, f.weight, 0.0);
            model_slot_used[mi] = true;
        }
        any_set = any_set || model_slot_used[mi];
    }

    _ss_slots.release();

    {
        reks::ScopedStage _ss_jkg(stages, "grad_jk_gradient");
        if (any_set) jk->compute_gradient();
    }

    // Channel (C) XC gradient per microstate in the c_Ls union (basis-derivative
    // + grid response), on a fresh polarized potential (the SCF potential's grid
    // was released in finalize).
    const bool needs_xc = functional->needs_xc();
    reks::ScopedStage _ss_xcg(needs_xc ? stages : nullptr, "grad_xc_gradient");
    std::shared_ptr<UV> uv_xc;
    std::vector<SharedMatrix> gxc_L(nL);
    if (needs_xc) {
        auto pol = wfn->polarized_functional();
        if (!pol) throw PSIEXCEPTION("reks_si_gradient: polarized functional not built");
        uv_xc = std::make_shared<UV>(pol, basisset, options);
        uv_xc->initialize();
        // phi cache at the gradient's derivative level (GGA: 2, else 1),
        // capped at a quarter of the memory limit.
        const size_t budget_doubles = Process::environment.get_memory() / 8 / 4;
        uv_xc->build_collocation_cache(budget_doubles,
                                       functional->is_gga() ? 2 : 1);
        for (int li = 0; li < nL; ++li) {
            const int L = c_Ls[li];
            uv_xc->set_D({wfn->microstate_density(L, true),
                          wfn->microstate_density(L, false)});
            gxc_L[li] = uv_xc->compute_gradient();
            gxc_L[li]->add(uv_xc->compute_gradient_grid_response());
        }
    }

    // XC response, precomputed: the kernel at rho_L is entry-independent, so
    // response densities across targets/residuals/models sharing a microstate
    // density pair (Da, Db) run through ONE batched evaluation. Results stay
    // per-(entry, L) in ascending-L order, so each entry's gradient sums
    // bit-for-bit.
    std::vector<std::vector<std::pair<SharedMatrix, SharedMatrix>>>
        xcresp_t(targets.size()), xcresp_r(residuals.size()), xcresp_m(models.size());
    if (needs_xc) {
        struct RespItem {
            std::vector<std::pair<SharedMatrix, SharedMatrix>>* dest;
            size_t pos;
            SharedMatrix Pa, Pb;
        };
        struct RespGroup {
            SharedMatrix Da, Db;
            std::vector<RespItem> items;
        };
        std::map<std::pair<const Matrix*, const Matrix*>, RespGroup> groups;
        const int nbf = basisset->nbf();
        auto collect = [&](const auto& entries, auto& dest_store) {
            for (size_t i = 0; i < entries.size(); ++i) {
                const auto& e = entries[i];
                if (e.rt_entries.empty()) continue;
                std::map<int, std::pair<SharedMatrix, SharedMatrix>> P_of_L;
                for (const auto& re : e.rt_entries) {
                    auto& P = P_of_L[re.L];
                    auto& Ps = (re.spin == 0) ? P.first : P.second;
                    auto contrib = linalg::doublet(re.U_ao, re.V_ao, false, true);
                    if (!Ps) Ps = contrib;
                    else Ps->add(contrib);
                }
                dest_store[i].resize(P_of_L.size());
                size_t pos = 0;
                for (auto& [L, P] : P_of_L) {
                    if (!P.first) P.first = std::make_shared<Matrix>("Pa", nbf, nbf);
                    if (!P.second) P.second = std::make_shared<Matrix>("Pb", nbf, nbf);
                    auto Da = wfn->microstate_density(L, true);
                    auto Db = wfn->microstate_density(L, false);
                    auto& grp = groups[{Da.get(), Db.get()}];
                    grp.Da = Da;
                    grp.Db = Db;
                    grp.items.push_back({&dest_store[i], pos, P.first, P.second});
                    ++pos;
                }
            }
        };
        collect(targets, xcresp_t);
        collect(residuals, xcresp_r);
        collect(models, xcresp_m);
        for (auto& [key, grp] : groups) {
            uv_xc->set_D({grp.Da, grp.Db});
            std::vector<std::pair<SharedMatrix, SharedMatrix>> Ps;
            Ps.reserve(grp.items.size());
            for (const auto& it : grp.items) Ps.emplace_back(it.Pa, it.Pb);
            const auto grs = uv_xc->compute_response_gradient_batch(Ps);
            const auto grrs = uv_xc->compute_response_gradient_grid_response_batch(Ps);
            for (size_t k = 0; k < grp.items.size(); ++k)
                (*grp.items[k].dest)[grp.items[k].pos] = {grs[k], grrs[k]};
        }
    }
    _ss_xcg.release();

    SharedMatrix followed_total;
    reks::ScopedStage _ss_asm(stages, "grad_assemble");
    for (size_t t = 0; t < targets.size(); ++t) {
        const auto& d = targets[t];
        auto total = std::make_shared<Matrix>("Total", natom, 3);
        total->add(g_nuclear);
        if (g_disp) total->add(g_disp);

        // Report-only channel copies (norm/atom-vector breakdown); total is
        // summed independently, so the returned gradient is unaffected by them.
        auto g_coul = std::make_shared<Matrix>("Coulomb", natom, 3);
        auto g_exch = std::make_shared<Matrix>("Exchange", natom, 3);
        auto g_xc_r = std::make_shared<Matrix>("XC", natom, 3);

        // Channel (A) + external potential on the relaxed density.
        auto g_core = mints->core_hamiltonian_grad(d.P_relax_ao);
        total->add(g_core);
        SharedMatrix g_ext;
        if (wfn->external_pot()) {
            g_ext = wfn->external_pot()->computePotentialGradients(
                basisset, d.P_relax_ao);
            total->add(g_ext);
        }

        // Channel (B).
        auto g_ov = mints->overlap_grad(d.W_ew_ao);
        g_ov->scale(-1.0);
        total->add(g_ov);

        // Channel (C): total += sum_L C_eff[L] (J_L - g_hf K_L + Vxc_L), the
        // C~-weighted fold of the shared per-L slot gradients.
        for (int li = 0; li < nL; ++li) {
            const int L = c_Ls[li];
            const double w =
                (static_cast<size_t>(L) < d.C_eff.size() ? d.C_eff[L] : 0.0);
            if (std::abs(w) < 1e-14) continue;
            const auto& cJ = jk->slot_gradients(li).at("Coulomb");
            total->axpy(w, cJ);
            g_coul->axpy(w, cJ);
            if (is_hybrid) {
                const auto& cK = jk->slot_gradients(li).at("Exchange");
                total->axpy(-g_hf * w, cK);
                g_exch->axpy(-g_hf * w, cK);
            }
            if (needs_xc) {
                total->axpy(w, gxc_L[li]);
                g_xc_r->axpy(w, gxc_L[li]);
            }
        }

        // Channels (D)/(E)/(F): this target's slot.
        if (slot_used[t]) {
            auto& gt = jk->slot_gradients(nL + static_cast<int>(t));
            total->add(gt.at("Coulomb"));
            g_coul->add(gt.at("Coulomb"));
            if (is_hybrid) {
                total->axpy(-g_hf, gt.at("Exchange"));
                g_exch->axpy(-g_hf, gt.at("Exchange"));
            }
        }

        // Channels (D)/(E), XC part: tr(R^{(L,s)} d'V_xc^s[rho_L]/dl); R enters
        // through its symmetric part, so accumulating raw U V^T (not symmetrized)
        // is exact. Both spins share one response sweep (the kernel couples
        // alpha-beta).
        if (needs_xc && !d.rt_entries.empty()) {
            for (const auto& gg : xcresp_t[t]) {
                total->add(gg.first);
                g_xc_r->add(gg.first);
                total->add(gg.second);
                g_xc_r->add(gg.second);
            }
        }

        total->symmetrize_gradient(molecule);
        total->set_name("SI Total Gradient");

        // Per-channel report (raw, pre-symmetrization magnitudes).
        std::vector<std::pair<std::string, SharedMatrix>> chans;
        chans.emplace_back("Nuclear", g_nuclear);
        if (g_disp) chans.emplace_back("Dispersion", g_disp);
        chans.emplace_back("Core (1e)", g_core);
        if (g_ext) chans.emplace_back("External", g_ext);
        chans.emplace_back("Overlap (Pulay)", g_ov);
        chans.emplace_back("Coulomb", g_coul);
        if (is_hybrid) chans.emplace_back("Exchange", g_exch);
        if (needs_xc) chans.emplace_back("XC", g_xc_r);

        outfile->Printf("\n  [SI-GRAD] root %d (cassette %d)  E = %20.12f\n",
                        d.root, d.cassette, d.E_m);
        outfile->Printf(
            "    rt_entries = %zu   f_entries = %zu   C_eff nonzero = %d\n",
            d.rt_entries.size(), d.f_entries.size(),
            static_cast<int>(std::count_if(d.C_eff.begin(), d.C_eff.end(),
                                           [](double w) { return std::abs(w) > 1e-14; })));
        outfile->Printf("    %-18s %14s\n", "channel", "max|grad|");
        for (const auto& c : chans)
            outfile->Printf("    %-18s %14.3e\n", c.first.c_str(),
                            c.second->absmax());
        if (dbg >= 1)
            for (const auto& c : chans) {
                outfile->Printf("    -- channel %s --\n", c.first.c_str());
                c.second->print_atom_vector();
            }
        outfile->Printf("  SSR root %d (cassette %d), E = %20.12f:\n", d.root,
                        d.cassette, d.E_m);
        total->print_atom_vector();

        wfn->set_array_variable(
            "SSR ROOT " + std::to_string(d.root) + " GRADIENT CASSETTE " +
                std::to_string(d.cassette),
            total);
        // Relaxed density P^r of the target: AO-basis symmetric 1-particle
        // density matrix; tr(P^r) in MO = N_e sum_L C~_L + diagonal carrier
        // content. Published analytic-path only (FD routing has no P^r).
        wfn->set_array_variable(
            "SSR ROOT " + std::to_string(d.root) + " RELAXED DENSITY CASSETTE " +
                std::to_string(d.cassette),
            d.P_relax_ao);
        if (d.followed) followed_total = total;
    }
    _ss_asm.release();

    reks::ScopedStage _ss_nac(
        residuals.empty() && models.empty() ? nullptr : stages, "grad_nac");
    // Residual-NAC sweep: per pair, channel (A) core-Hamiltonian on P_zM,
    // channel (C) C_eff fold of the shared per-L slot gradients, the
    // antisymmetric half-derivative-overlap channel on W_anti, and (when
    // W_resid_ao is set) the Pulay -overlap_grad(W_resid) channel. No nuclear
    // / dispersion terms (a pure response vector) and NOT symmetrized (a
    // coupling vector need not be totally symmetric).
    for (size_t ri = 0; ri < residuals.size(); ++ri) {
        const auto& r = residuals[ri];
        auto total = std::make_shared<Matrix>("NAC residual", natom, 3);

        auto chA = std::make_shared<Matrix>("NAC chA core_h(P_zM)", natom, 3);
        chA->add(mints->core_hamiltonian_grad(r.P_zM_ao));
        if (wfn->external_pot())
            chA->add(wfn->external_pot()->computePotentialGradients(
                basisset, r.P_zM_ao));
        total->add(chA);

        // Channel (B2): two-electron (Coulomb/exchange/XC) response of P_zM -- the
        // cancellation of core_h(P_zM) (chA). JK Coulomb/exchange from the residual
        // slot plus the on-grid XC response of the rt_entries.
        auto chB2 = std::make_shared<Matrix>("NAC chB2 2e(P_zM)", natom, 3);
        if (resid_slot_used[ri]) {
            const int slot = resid_slot0 + static_cast<int>(ri);
            chB2->add(jk->slot_gradients(slot).at("Coulomb"));
            if (is_hybrid)
                chB2->axpy(-g_hf, jk->slot_gradients(slot).at("Exchange"));
        }
        if (needs_xc && !r.rt_entries.empty()) {
            for (const auto& gg : xcresp_r[ri]) {
                chB2->add(gg.first);
                chB2->add(gg.second);
            }
        }
        total->add(chB2);

        auto chC = std::make_shared<Matrix>("NAC chC C_eff fold", natom, 3);
        for (int li = 0; li < nL; ++li) {
            const int L = c_Ls[li];
            const double w =
                (static_cast<size_t>(L) < r.C_eff.size() ? r.C_eff[L] : 0.0);
            if (std::abs(w) < 1e-14) continue;
            chC->axpy(w, jk->slot_gradients(li).at("Coulomb"));
            if (is_hybrid)
                chC->axpy(-g_hf * w, jk->slot_gradients(li).at("Exchange"));
            if (needs_xc) chC->axpy(w, gxc_L[li]);
        }
        total->add(chC);

        // Antisymmetric half-derivative overlap <mu|nabla_A nu>, ket-side
        // derivative, per center. The per-center sign follows the raw
        // half-derivative; it is fixed by the geometry-FD gate, not tuned.
        auto chD = std::make_shared<Matrix>("NAC chD W_anti.dS", natom, 3);
        double** dp = chD->pointer(0);
        for (int A = 0; A < natom; ++A) {
            const auto dS = mints->ao_overlap_half_deriv1("RIGHT", A);
            for (int k = 0; k < 3; ++k)
                dp[A][k] += r.W_anti_ao->vector_dot(dS[k]);
        }
        total->add(chD);

        // Channel B (Pulay): -overlap_grad(W_resid), the residual analog of the
        // state gradient's Channel (B) energy-weighted-density term. This is
        // the symmetric dS/dR contraction of the direct FON nuclear response,
        // the piece the state gradient never exercises (dE/dn = 0 at the SA min).
        auto chP = std::make_shared<Matrix>("NAC chP -W_resid.dS", natom, 3);
        if (r.W_resid_ao) {
            chP->add(mints->overlap_grad(r.W_resid_ao));
            chP->scale(-1.0);
            total->add(chP);
        }

        total->set_name("SSR NAC residual");
        outfile->Printf("\n  SSR NAC RESIDUAL  I = %d  J = %d  (cassette %d):\n",
                        r.I, r.J, r.cassette);
        total->print_atom_vector();
        wfn->set_array_variable(
            "SSR NAC RESIDUAL " + std::to_string(r.I) + " " +
                std::to_string(r.J) + " CASSETTE " + std::to_string(r.cassette),
            total);
    }

    // Model-NAC sweep: per pair, the Hellmann-Feynman numerator N_IJ =
    // a_I^T (dH - E_J dS) a_J on the transition density, from the electronic
    // channels (A)-(F). model_IJ = N_IJ / (E_J - E_I): a coupling vector, so
    // no nuclear / dispersion term and NOT symmetrized. Full coupling
    // d_IJ = model_IJ + residual_IJ.
    for (size_t mi = 0; mi < models.size(); ++mi) {
        const auto& m = models[mi];
        auto N = std::make_shared<Matrix>("NAC model numerator", natom, 3);

        // Channel (A): core-Hamiltonian on the transition relaxed density.
        N->add(mints->core_hamiltonian_grad(m.P_relax_ao));
        if (wfn->external_pot())
            N->add(wfn->external_pot()->computePotentialGradients(basisset,
                                                                  m.P_relax_ao));

        // Channel (B): Pulay -overlap_grad(W_ew) (E_J baked into W_ew).
        auto g_ov = mints->overlap_grad(m.W_ew_ao);
        g_ov->scale(-1.0);
        N->add(g_ov);

        // Channel (C): N += sum_L C_eff[L] (J_L - g_hf K_L + Vxc_L), the
        // C~-weighted fold of the shared per-L slot gradients.
        for (int li = 0; li < nL; ++li) {
            const int L = c_Ls[li];
            const double w =
                (static_cast<size_t>(L) < m.C_eff.size() ? m.C_eff[L] : 0.0);
            if (std::abs(w) < 1e-14) continue;
            N->axpy(w, jk->slot_gradients(li).at("Coulomb"));
            if (is_hybrid) N->axpy(-g_hf * w, jk->slot_gradients(li).at("Exchange"));
            if (needs_xc) N->axpy(w, gxc_L[li]);
        }

        // Channels (D)/(E)/(F): this model column's slot (2e) plus the on-grid
        // XC response of its rt_entries.
        if (model_slot_used[mi]) {
            auto& gt = jk->slot_gradients(model_slot0 + static_cast<int>(mi));
            N->add(gt.at("Coulomb"));
            if (is_hybrid) N->axpy(-g_hf, gt.at("Exchange"));
        }
        if (needs_xc && !m.rt_entries.empty()) {
            for (const auto& gg : xcresp_m[mi]) {
                N->add(gg.first);
                N->add(gg.second);
            }
        }

        auto model = N->clone();
        model->scale(1.0 / (m.E_J - m.E_I));
        model->set_name("SSR NAC model");

        outfile->Printf("\n  SSR NAC MODEL  I = %d  J = %d  (cassette %d):\n", m.I,
                        m.J, m.cassette);
        model->print_atom_vector();
        wfn->set_array_variable(
            "SSR NAC MODEL " + std::to_string(m.I) + " " + std::to_string(m.J) +
                " CASSETTE " + std::to_string(m.cassette),
            model);

        // d_full = model_IJ + residual_IJ if published for this pair, else
        // model_IJ alone.
        const std::string rkey = "SSR NAC RESIDUAL " + std::to_string(m.I) + " " +
                                 std::to_string(m.J) + " CASSETTE " +
                                 std::to_string(m.cassette);
        auto d_full = model->clone();
        if (wfn->has_array_variable(rkey)) d_full->add(wfn->array_variable(rkey));
        d_full->set_name("SSR NAC");
        wfn->set_array_variable(
            "SSR NAC " + std::to_string(m.I) + " " + std::to_string(m.J) +
                " CASSETTE " + std::to_string(m.cassette),
            d_full);
    }

    _ss_nac.release();

    if (uv_xc) uv_xc->finalize();
    if (!followed_total)
        throw PSIEXCEPTION("reks_si_gradient: no followed target in the deck.");
    if (stages) wfn->log_post_scf_summary("si_gradient");

    return followed_total;
}

}  // namespace scfgrad
}  // namespace psi
