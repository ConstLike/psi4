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

#include "reks_gradient.h"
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
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace psi {
namespace scfgrad {

namespace {

using SweepKind = scf::REKS::SweepKind;
using SweepTarget = scf::REKS::SweepTarget;

const char* kind_name(SweepKind k) {
    switch (k) {
        case SweepKind::State: return "state";
        case SweepKind::NacModel: return "NAC model";
        case SweepKind::NacResidual: return "NAC residual";
        case SweepKind::SA: return "SA";
    }
    return "?";
}

/// One microstate's occupied orbitals and spin densities, built once per L
/// from the Fock-snapshot orbitals (microstate_density is a fresh GEMM on
/// every call). Cb aliases Ca when both spins occupy the same orbitals, which
/// JKGrad reads as a restricted stream.
struct Micro {
    SharedMatrix Ca, Cb, Da, Db, Dt;
};

}  // namespace

SharedMatrix reks_gradient(std::shared_ptr<scf::REKS> wfn, Options& options) {
    auto molecule = wfn->molecule();
    auto basisset = wfn->basisset();
    const int natom = molecule->natom();
    auto functional = wfn->functional();
    const int dbg = wfn->reks_debug();

    // Targets: the SI deck's packed response data, or the SA ensemble.
    std::vector<SweepTarget> sa_target;
    if (!wfn->has_si_gradient_deck()) sa_target.push_back(wfn->build_sa_sweep_target());
    const std::vector<SweepTarget>& targets =
        wfn->has_si_gradient_deck() ? wfn->sweep_targets() : sa_target;
    if (targets.empty()) throw PSIEXCEPTION("reks_gradient: empty target set");
    const bool sa_only = !wfn->has_si_gradient_deck();

    if (functional->needs_vv10())
        throw PSIEXCEPTION("reks_gradient: VV10 contributes to the energy but not to "
                           "the analytic gradient; use dertype=0.");
    if (!sa_only && functional->needs_xc()) {
        if (functional->ansatz() >= 2)
            throw PSIEXCEPTION("reks_gradient: no analytic SI gradient for MGGA "
                               "functionals; use dertype=0.");
        if (functional->is_x_lrc())
            throw PSIEXCEPTION("reks_gradient: no analytic SI gradient for LRC "
                               "functionals; use dertype=0.");
    }

    // Engine whitelist; keep in sync with the REKS gate in driver.py
    // gradient(). build_JKGrad's substring dispatch would mis-route composite
    // SCF_TYPEs (DFDIRJ+*) to DFJKGrad against a non-DF energy, and a
    // module-local DF would find the zero placeholder basis.
    const std::string scf_type = options.get_str("SCF_TYPE");
    const bool exact_eri =
        (scf_type == "PK" || scf_type == "DIRECT" || scf_type == "OUT_OF_CORE");
    const bool df_eri =
        (scf_type == "DF" || scf_type == "MEM_DF" || scf_type == "DISK_DF");
    if (!exact_eri && !df_eri)
        throw PSIEXCEPTION("reks_gradient: no analytic JK-gradient engine for "
                           "SCF_TYPE " + scf_type + "; use dertype=0.");
    auto mints = wfn->mintshelper();
    if (df_eri && mints->get_basisset("DF_BASIS_SCF")->nbf() == 0)
        throw PSIEXCEPTION("reks_gradient: DF_BASIS_SCF staged as zero basis.");

    const double g_hf = functional->x_alpha();
    const double g_hf_lr = functional->x_beta();
    const bool is_hybrid = functional->is_x_hybrid();
    const bool is_lrc = functional->is_x_lrc();
    const bool needs_xc = functional->needs_xc();
    const size_t jk_memory =
        static_cast<size_t>(options.get_double("SCF_MEM_SAFETY_FACTOR") *
                            Process::environment.get_memory() / 8L);

    outfile->Printf("\n");
    outfile->Printf("         ------------------------------------------------------------\n");
    outfile->Printf("                       %s-REKS ANALYTIC GRAD                \n",
                    sa_only ? "SA" : "SI-SA");
    outfile->Printf("         ------------------------------------------------------------\n\n");
    outfile->Printf("    SCF_TYPE = %s   hybrid = %s   x_alpha = %.4f   needs_xc = %s\n",
                    scf_type.c_str(), (is_hybrid ? "yes" : "no"), g_hf,
                    (needs_xc ? "yes" : "no"));
    outfile->Printf("    sweep targets = %zu\n", targets.size());
    if (sa_only) {
        const auto& sa = targets.front();
        outfile->Printf("    tr(P_SA . S) = %.10f  (N_e = %d)   |W_SA| (max) = %.3e\n",
                        sa.P_ao->vector_dot(wfn->S()), wfn->nalpha() + wfn->nbeta(),
                        sa.W_ao->absmax());
        if (dbg >= 2) {
            sa.P_ao->print();
            sa.W_ao->print();
        }
    }

    // Channel (G), target-independent.
    SharedMatrix g_nuclear = SharedMatrix(
        molecule->nuclear_repulsion_energy_deriv1(wfn->get_dipole_field_strength())
            .clone());
    SharedMatrix g_disp;
    if (wfn->has_array_variable("-D Gradient"))
        g_disp = wfn->array_variable("-D Gradient");

    const auto& cassette = wfn->sa_cassette();
    const int n_active = cassette.n_active_orbitals();
    std::map<int, Micro> micro_of;
    auto micro_at = [&](int L) -> const Micro& {
        auto it = micro_of.find(L);
        if (it != micro_of.end()) return it->second;
        Micro m;
        m.Ca = wfn->microstate_occupied_orbitals(L, true);
        const auto& ms = cassette.microstate(L);
        bool same_occ = true;
        for (int i = 0; i < n_active; ++i)
            if (ms.alpha[i] != ms.beta[i]) { same_occ = false; break; }
        m.Cb = same_occ ? m.Ca : wfn->microstate_occupied_orbitals(L, false);
        m.Da = wfn->microstate_density(L, true);
        m.Db = wfn->microstate_density(L, false);
        m.Dt = m.Da->clone();
        m.Dt->add(m.Db);
        return micro_of.emplace(L, std::move(m)).first->second;
    };

    // Channel-(C) union: { L : max over targets of |C_eff[L]| >= 1e-14 }.
    std::vector<int> c_Ls;
    {
        size_t n_micro = 0;
        for (const auto& t : targets) n_micro = std::max(n_micro, t.C_eff.size());
        for (size_t L = 0; L < n_micro; ++L) {
            double wmax = 0.0;
            for (const auto& t : targets)
                if (L < t.C_eff.size()) wmax = std::max(wmax, std::abs(t.C_eff[L]));
            if (wmax >= 1e-14) c_Ls.push_back(static_cast<int>(L));
        }
    }
    const int nL = static_cast<int>(c_Ls.size());
    if (dbg >= 1) {
        outfile->Printf("    [REKS-GRAD] channel-(C) union microstates: %d\n", nL);
        for (const auto& t : targets)
            for (int L : c_Ls)
                if (static_cast<size_t>(L) < t.C_eff.size() && t.C_eff[L] != 0.0)
                    outfile->Printf("      %-12s microstate %3d : C_eff = %15.10f\n",
                                    kind_name(t.kind), L, t.C_eff[L]);
    }
    auto c_weight = [&](const SweepTarget& t, int L) {
        return static_cast<size_t>(L) < t.C_eff.size() ? t.C_eff[L] : 0.0;
    };

    // => One derivative sweep for channels (C) + (D) + (E) + (F) <= //
    //
    // A single target without bilinears (the SA ensemble) folds its C_eff
    // weights into one JKGrad slot: the DF engine's cost is per slot. Otherwise
    // one unit-weight slot per union microstate L (the per-target C_eff fold
    // happens on the slot gradients) followed by one slot per target carrying
    // its (D)/(E) factored bilinears and (F) J-only cross bilinears.
    const bool fold = targets.size() == 1 && targets.front().rt_entries.empty() &&
                      targets.front().f_entries.empty();

    reks::StageBucket* const stages = wfn->stage_bucket();
    reks::ScopedStage _ss_slots(stages, "grad_jk_slots");
    auto jk = JKGrad::build_JKGrad(1, mints);
    jk->set_memory(jk_memory);
    jk->set_do_J(true);
    jk->set_do_K(is_hybrid);
    jk->set_do_wK(is_lrc);
    if (is_lrc) jk->set_omega(functional->x_omega());

    bool any_set = false;
    for (int li = 0; li < nL; ++li) {
        const int L = c_Ls[li];
        const Micro& m = micro_at(L);
        SharedMatrix Ca = m.Ca, Cb = m.Cb, Da = m.Da, Db = m.Db;
        // JKGrad requires na >= nb per density set; J contracts only Dt and
        // K/wK sum over spins, so the spin swap is exact.
        if (Cb->colspi()[0] > Ca->colspi()[0]) {
            std::swap(Ca, Cb);
            std::swap(Da, Db);
        }
        if (fold)
            jk->add_density(Ca, Cb, Da, Db, m.Dt, c_weight(targets.front(), L));
        else
            jk->add_density(li, Ca, Cb, Da, Db, m.Dt, 1.0, 1.0);
        any_set = true;
    }
    std::vector<bool> slot_used(targets.size(), false);
    if (!fold) {
        for (size_t t = 0; t < targets.size(); ++t) {
            const auto& d = targets[t];
            const int slot = nL + static_cast<int>(t);
            for (const auto& e : d.rt_entries) {
                const Micro& m = micro_at(e.L);
                const bool alpha = (e.spin == 0);
                jk->add_cross_density(slot, e.U_ao, e.V_ao, nullptr, alpha ? m.Ca : m.Cb,
                                      alpha ? m.Da : m.Db, m.Dt, 1.0, 1.0);
                slot_used[t] = true;
            }
            for (const auto& f : d.f_entries) {
                jk->add_cross_density(slot, nullptr, nullptr, f.D1_ao, nullptr, nullptr,
                                      f.D2_ao, f.weight, 0.0);
                slot_used[t] = true;
            }
            any_set = any_set || slot_used[t];
        }
    }
    jk->print_header();
    _ss_slots.release();
    {
        reks::ScopedStage _ss_jkg(stages, "grad_jk_gradient");
        if (any_set) jk->compute_gradient();
    }

    // Channel (C) XC gradient per union microstate (basis-function derivative
    // + grid response) on a fresh polarized potential at the gradient's
    // derivative level (the SCF potential was released in finalize). XC is
    // non-linear in the density, so the ensemble cannot be folded here.
    reks::ScopedStage _ss_xcg(needs_xc ? stages : nullptr, "grad_xc_gradient");
    std::shared_ptr<UV> uv_xc;
    std::vector<SharedMatrix> gxc_L(nL);
    if (needs_xc) {
        auto pol = wfn->polarized_functional();
        if (!pol) throw PSIEXCEPTION("reks_gradient: polarized functional not built");
        uv_xc = std::make_shared<UV>(pol, basisset, options);
        uv_xc->initialize();
        const size_t budget_doubles = Process::environment.get_memory() / 8 / 4;
        uv_xc->build_collocation_cache(budget_doubles, functional->is_gga() ? 2 : 1);
        for (int li = 0; li < nL; ++li) {
            const Micro& m = micro_at(c_Ls[li]);
            uv_xc->set_D({m.Da, m.Db});
            gxc_L[li] = uv_xc->compute_gradient();
            gxc_L[li]->add(uv_xc->compute_gradient_grid_response());
        }
    }

    // XC response of the (D)+(E) bilinears: the kernel at rho_L is
    // target-independent, so every target's response density on microstate L
    // runs through ONE batched evaluation per L. Results stay per (target, L)
    // in ascending-L order.
    std::vector<std::vector<std::pair<SharedMatrix, SharedMatrix>>> xcresp(targets.size());
    if (needs_xc) {
        struct RespItem {
            size_t target;
            size_t pos;
            SharedMatrix Pa, Pb;
        };
        std::map<int, std::vector<RespItem>> by_L;
        const int nbf = basisset->nbf();
        for (size_t t = 0; t < targets.size(); ++t) {
            const auto& d = targets[t];
            if (d.rt_entries.empty()) continue;
            std::map<int, std::pair<SharedMatrix, SharedMatrix>> P_of_L;
            for (const auto& re : d.rt_entries) {
                auto& P = P_of_L[re.L];
                auto& Ps = (re.spin == 0) ? P.first : P.second;
                auto contrib = linalg::doublet(re.U_ao, re.V_ao, false, true);
                if (!Ps) Ps = contrib;
                else Ps->add(contrib);
            }
            xcresp[t].resize(P_of_L.size());
            size_t pos = 0;
            for (auto& [L, P] : P_of_L) {
                if (!P.first) P.first = std::make_shared<Matrix>("Pa", nbf, nbf);
                if (!P.second) P.second = std::make_shared<Matrix>("Pb", nbf, nbf);
                by_L[L].push_back({t, pos, P.first, P.second});
                ++pos;
            }
        }
        for (auto& [L, items] : by_L) {
            const Micro& m = micro_at(L);
            uv_xc->set_D({m.Da, m.Db});
            std::vector<std::pair<SharedMatrix, SharedMatrix>> Ps;
            Ps.reserve(items.size());
            for (const auto& it : items) Ps.emplace_back(it.Pa, it.Pb);
            const auto grs = uv_xc->compute_response_gradient_batch(Ps);
            const auto grrs = uv_xc->compute_response_gradient_grid_response_batch(Ps);
            for (size_t k = 0; k < items.size(); ++k)
                xcresp[items[k].target][items[k].pos] = {grs[k], grrs[k]};
        }
    }
    _ss_xcg.release();

    // => Assembly per target <= //
    //
    // Electronic part, identical for every kind:
    //   tr(P h^x) + ext(P) - tr(W S^x)
    //   + sum_L C_eff[L] (J^x - g_hf K^x - g_lr wK^x + V_xc^x)[D_L]
    //   + own slot (D)/(E)/(F) + XC response of (D)/(E) [+ W_anti half-derivative].
    // The kind adds the nuclear/dispersion terms and symmetrizes (State, SA),
    // scales by 1/(E_J - E_I) (NacModel), and names the publication.
    SharedMatrix followed_total;
    reks::ScopedStage _ss_asm(stages, "grad_assemble");
    for (size_t t = 0; t < targets.size(); ++t) {
        const auto& d = targets[t];
        const bool energy_like = (d.kind == SweepKind::State || d.kind == SweepKind::SA);
        auto total = std::make_shared<Matrix>("Total", natom, 3);
        if (energy_like) {
            total->add(g_nuclear);
            if (g_disp) total->add(g_disp);
        }

        // Report-only channel copies (max|grad| table); total sums independently.
        auto g_coul = std::make_shared<Matrix>("Coulomb", natom, 3);
        auto g_exch = std::make_shared<Matrix>("Exchange", natom, 3);
        auto g_lr = std::make_shared<Matrix>("Exchange,LR", natom, 3);
        auto g_xc_r = std::make_shared<Matrix>("XC", natom, 3);

        // Channel (A) + external potential.
        auto g_core = mints->core_hamiltonian_grad(d.P_ao);
        total->add(g_core);
        SharedMatrix g_ext;
        if (wfn->external_pot()) {
            g_ext = wfn->external_pot()->computePotentialGradients(basisset, d.P_ao);
            total->add(g_ext);
        }

        // Channel (B).
        auto g_ov = mints->overlap_grad(d.W_ao);
        g_ov->scale(-1.0);
        total->add(g_ov);

        // Channel (C).
        if (fold) {
            const auto& g = jk->gradients();
            total->add(g.at("Coulomb"));
            g_coul->add(g.at("Coulomb"));
            if (is_hybrid) {
                total->axpy(-g_hf, g.at("Exchange"));
                g_exch->axpy(-g_hf, g.at("Exchange"));
            }
            if (is_lrc) {
                total->axpy(-g_hf_lr, g.at("Exchange,LR"));
                g_lr->axpy(-g_hf_lr, g.at("Exchange,LR"));
            }
        }
        for (int li = 0; li < nL; ++li) {
            const double w = c_weight(d, c_Ls[li]);
            if (std::abs(w) < 1e-14) continue;
            if (!fold) {
                const auto& cJ = jk->slot_gradients(li).at("Coulomb");
                total->axpy(w, cJ);
                g_coul->axpy(w, cJ);
                if (is_hybrid) {
                    const auto& cK = jk->slot_gradients(li).at("Exchange");
                    total->axpy(-g_hf * w, cK);
                    g_exch->axpy(-g_hf * w, cK);
                }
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
        // through its symmetric part, so the raw U V^T accumulation is exact.
        for (const auto& gg : xcresp[t]) {
            total->add(gg.first);
            g_xc_r->add(gg.first);
            total->add(gg.second);
            g_xc_r->add(gg.second);
        }

        // Antisymmetric half-derivative overlap <mu|nabla_A nu>, ket side, per
        // center (NAC residual). The per-center sign follows the raw
        // half-derivative; it is fixed by the geometry-FD gate.
        SharedMatrix g_anti;
        if (d.W_anti_ao) {
            g_anti = std::make_shared<Matrix>("W_anti.dS", natom, 3);
            double** dp = g_anti->pointer(0);
            for (int A = 0; A < natom; ++A) {
                const auto dS = mints->ao_overlap_half_deriv1("RIGHT", A);
                for (int k = 0; k < 3; ++k) dp[A][k] += d.W_anti_ao->vector_dot(dS[k]);
            }
            total->add(g_anti);
        }

        if (d.scale != 1.0) total->scale(d.scale);
        // A coupling vector need not be totally symmetric.
        if (energy_like) total->symmetrize_gradient(molecule);

        // Per-channel report (raw, pre-symmetrization magnitudes).
        std::vector<std::pair<std::string, SharedMatrix>> chans;
        if (energy_like) {
            chans.emplace_back("Nuclear", g_nuclear);
            if (g_disp) chans.emplace_back("Dispersion", g_disp);
        }
        chans.emplace_back("Core (1e)", g_core);
        if (g_ext) chans.emplace_back("External", g_ext);
        chans.emplace_back("Overlap (Pulay)", g_ov);
        chans.emplace_back("Coulomb", g_coul);
        if (is_hybrid) chans.emplace_back("Exchange", g_exch);
        if (is_lrc) chans.emplace_back("Exchange,LR", g_lr);
        if (needs_xc) chans.emplace_back("XC", g_xc_r);
        if (g_anti) chans.emplace_back("W_anti.dS", g_anti);

        std::string label;
        switch (d.kind) {
            case SweepKind::State:
                label = "SSR root " + std::to_string(d.root) + " (cassette " +
                        std::to_string(d.cassette) + ")";
                break;
            case SweepKind::SA:
                label = "SA-REKS ensemble";
                break;
            case SweepKind::NacModel:
            case SweepKind::NacResidual:
                label = std::string("SSR ") + kind_name(d.kind) + "  I = " +
                        std::to_string(d.I) + "  J = " + std::to_string(d.J) +
                        "  (cassette " + std::to_string(d.cassette) + ")";
                break;
        }
        outfile->Printf("\n  [REKS-GRAD] %s", label.c_str());
        if (energy_like) outfile->Printf("  E = %20.12f", d.E);
        outfile->Printf("\n    rt_entries = %zu   f_entries = %zu   C_eff nonzero = %d\n",
                        d.rt_entries.size(), d.f_entries.size(),
                        static_cast<int>(std::count_if(
                            d.C_eff.begin(), d.C_eff.end(),
                            [](double w) { return std::abs(w) > 1e-14; })));
        outfile->Printf("    %-18s %14s\n", "channel", "max|grad|");
        for (const auto& c : chans)
            outfile->Printf("    %-18s %14.3e\n", c.first.c_str(), c.second->absmax());
        if (dbg >= 1)
            for (const auto& c : chans) {
                outfile->Printf("    -- channel %s --\n", c.first.c_str());
                c.second->print_atom_vector();
            }
        outfile->Printf("  %s:\n", label.c_str());
        total->print_atom_vector();

        const std::string pair_tag = std::to_string(d.I) + " " + std::to_string(d.J) +
                                     " CASSETTE " + std::to_string(d.cassette);
        switch (d.kind) {
            case SweepKind::State:
                total->set_name("SI Total Gradient");
                wfn->set_array_variable("SSR ROOT " + std::to_string(d.root) +
                                            " GRADIENT CASSETTE " + std::to_string(d.cassette),
                                        total);
                // Relaxed density P^r of the target (AO, symmetric); published
                // on the analytic path only (FD routing has no P^r).
                wfn->set_array_variable("SSR ROOT " + std::to_string(d.root) +
                                            " RELAXED DENSITY CASSETTE " +
                                            std::to_string(d.cassette),
                                        d.P_ao);
                break;
            case SweepKind::SA:
                total->set_name("Total Gradient");
                break;
            case SweepKind::NacResidual:
                total->set_name("SSR NAC residual");
                wfn->set_array_variable("SSR NAC RESIDUAL " + pair_tag, total);
                break;
            case SweepKind::NacModel: {
                total->set_name("SSR NAC model");
                wfn->set_array_variable("SSR NAC MODEL " + pair_tag, total);
                // d_full = model + residual when the pair's residual is published.
                auto d_full = total->clone();
                if (wfn->has_array_variable("SSR NAC RESIDUAL " + pair_tag))
                    d_full->add(wfn->array_variable("SSR NAC RESIDUAL " + pair_tag));
                d_full->set_name("SSR NAC");
                wfn->set_array_variable("SSR NAC " + pair_tag, d_full);
                break;
            }
        }
        if (d.followed) followed_total = total;
    }
    _ss_asm.release();

    if (uv_xc) uv_xc->finalize();
    if (!followed_total) throw PSIEXCEPTION("reks_gradient: no followed target.");
    if (stages) wfn->log_post_scf_summary("gradient");

    return followed_total;
}

}  // namespace scfgrad
}  // namespace psi
