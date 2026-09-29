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
#include "psi4/libscf_solver/reks_report.h"
#include "psi4/libfock/v.h"
#include "psi4/libfunctional/superfunctional.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libmints/extern.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/mintshelper.h"
#include "psi4/libmints/molecule.h"
#include "psi4/liboptions/liboptions.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/process.h"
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

    if (!sa_only && functional->needs_xc() && functional->ansatz() >= 2)
        throw PSIEXCEPTION("reks_gradient: no analytic SI gradient for MGGA "
                           "functionals; use dertype=0.");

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

    outfile->Printf("\n");
    outfile->Printf("         ------------------------------------------------------------\n");
    outfile->Printf("                       %s-REKS ANALYTIC GRAD                \n",
                    sa_only ? "SA" : "SI-SA");
    outfile->Printf("         ------------------------------------------------------------\n\n");
    outfile->Printf("    SCF_TYPE = %s   hybrid = %s   x_alpha = %.4f   needs_xc = %s\n",
                    scf_type.c_str(), (is_hybrid ? "yes" : "no"), g_hf,
                    (needs_xc ? "yes" : "no"));
    if (is_lrc)
        outfile->Printf("    range-separated: x_beta = %.4f   omega = %.4f\n", g_hf_lr,
                        functional->x_omega());
    outfile->Printf("    sweep targets = %zu\n", targets.size());
    if (!sa_only && reks::report::reports(2)) {
        const auto n_of = [&](SweepKind k) {
            return std::count_if(targets.begin(), targets.end(),
                                 [k](const SweepTarget& s) { return s.kind == k; });
        };
        const auto n_pairs = n_of(SweepKind::NacModel);
        outfile->Printf("    Response: Z-vectors of the energy phase (%td states%s).\n",
                        n_of(SweepKind::State),
                        n_pairs ? (", " + std::to_string(n_pairs) + " NAC pairs").c_str() : "");
    }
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
    const int Ncore = wfn->get_Ncore();
    {
        const auto active_mo = wfn->get_active_mo_indices();
        for (int i = 0; i < n_active; ++i)
            if (active_mo[i] != Ncore + i)
                throw PSIEXCEPTION("reks_gradient: active orbitals must be the contiguous "
                                   "window [Ncore, Ncore + n_active).");
    }

    // Microstate set over the SA cassette's global L space, on the
    // Fock-snapshot orbitals.
    UV::MicrostateSet set;
    set.Ca = wfn->sa_orbitals();
    set.Ncore = Ncore;
    set.nact = n_active;
    const int n_total = cassette.n_total_microstates();
    for (int L = 0; L < n_total; ++L) {
        const auto& ms = cassette.microstate(L);
        std::vector<double> oa(n_active), ob(n_active);
        for (int i = 0; i < n_active; ++i) {
            oa[i] = static_cast<double>(ms.alpha[i]);
            ob[i] = static_cast<double>(ms.beta[i]);
        }
        set.occ_a.push_back(std::move(oa));
        set.occ_b.push_back(std::move(ob));
    }
    const int nso = set.Ca->rowspi()[0];
    const int n_p = Ncore + n_active;
    auto c_weight = [&](const SweepTarget& t, int L) {
        return static_cast<size_t>(L) < t.C_eff.size() ? t.C_eff[L] : 0.0;
    };
    if (dbg >= 1) {
        int nL = 0;
        for (int L = 0; L < n_total; ++L) {
            double wmax = 0.0;
            for (const auto& t : targets) wmax = std::max(wmax, std::abs(c_weight(t, L)));
            if (wmax >= 1e-14) ++nL;
        }
        outfile->Printf("    [REKS-GRAD] channel-(C) union microstates: %d\n", nL);
        for (const auto& t : targets)
            for (int L = 0; L < n_total; ++L)
                if (c_weight(t, L) != 0.0)
                    outfile->Printf("      %-12s microstate %3d : C_eff = %15.10f\n",
                                    kind_name(t.kind), L, t.C_eff[L]);
    }

    // Channel (C) XC gradient of the union microstates and the XC response of
    // the (D)+(E) bilinears, every target in ONE grid sweep (basis-function
    // derivatives + grid response). The SI path reuses the wavefunction's
    // energy-phase potential (its live grid and point workers) and its f_xc
    // memo from the response run; the SA path builds its own polarized
    // potential. The sweep precedes the JK derivative engine and releases
    // the potential and the memo, so the grid never coexists with the
    // engine's working set.
    reks::StageBucket* const stages = wfn->stage_bucket();
    std::vector<SharedMatrix> gxc(targets.size());
    if (needs_xc) {
        reks::ScopedStage _ss_xcg(stages, "grad_xc_gradient");
        std::shared_ptr<UV> uv_xc = wfn->uv_potential();
        const bool own_uv = !uv_xc;
        if (own_uv) {
            auto pol = wfn->polarized_functional();
            if (!pol) throw PSIEXCEPTION("reks_gradient: polarized functional not built");
            uv_xc = std::make_shared<UV>(pol, basisset, options);
            uv_xc->initialize();
        }
        std::vector<UV::GradientTarget> gtargets(targets.size());
        for (size_t t = 0; t < targets.size(); ++t) {
            gtargets[t].C_eff = targets[t].C_eff;
            gtargets[t].resp = targets[t].has_response() ? &targets[t].resp : nullptr;
        }
        gxc = uv_xc->compute_gradient_microstates_mo(set, gtargets, wfn->kernel_memo().get());
        if (reks::report::reports(4)) {
            const auto& s = uv_xc->gradient_split();
            outfile->Printf(
                "  [TIME] XC gradient sweep (thread-summed s): prologue=%.2f strings=%.2f xc_d1=%.2f xc_d2=%.2f "
                "energy=%.2f response=%.2f contract=%.2f weights=%.2f xc_x=%.2f\n",
                s.prologue, s.strings, s.xc_d1, s.xc_d2, s.energy, s.response, s.contract, s.weights, s.xc_x);
        }
        if (own_uv) {
            uv_xc->finalize();
        } else {
            wfn->release_uv_potential();
        }
    }

    // => One derivative sweep for channels (C) + (D) + (E) + (F) <= //
    //
    // One JKGrad slot per target t over the occupied window C_win = Ca[:, 0:n_p]:
    // the microstate weights C_eff[t] (channel C), the response column (CY, w,
    // carriers) of channels (D)/(E) and the (F) active tile. slot_gradients(t)
    // ["JK"] is the target's whole two-electron derivative
    // J^x - x_alpha K^x - x_beta wK^x.
    reks::ScopedStage _ss_slots(stages, "grad_jk_slots");
    auto jk = JKGrad::build_JKGrad(1, mints);
    // The engine blocks its stripes by what is free now (the SCF's DF tensor
    // and the post-SCF caches stay resident), never by the whole limit.
    {
        const double limit = options.get_double("SCF_MEM_SAFETY_FACTOR") *
                             static_cast<double>(Process::environment.get_memory());
        const double used = static_cast<double>(reks::rss_now());
        jk->set_memory(static_cast<size_t>(std::max(0.0, limit - used) / 8.0));
    }
    jk->set_do_J(true);
    jk->set_do_K(is_hybrid);
    jk->set_do_wK(is_lrc);
    if (is_lrc) jk->set_omega(functional->x_omega());

    // (A|B)^-1/2 of the DF gradient's fits: the SCF's, when the energy phase fitted with
    // MemDFJK over this auxiliary basis (REKS::finalize keeps it), else the engine's own.
    if (auto* dfjk = dynamic_cast<DFJKGrad*>(jk.get())) {
        SharedMatrix Jh = wfn->take_df_metric_half_inverse();
        if (Jh && Jh->rowspi()[0] == mints->get_basisset("DF_BASIS_SCF")->nbf()) dfjk->set_metric_half_inverse(Jh);
    }

    JKGradWindowFamily fam;
    fam.C_win = std::make_shared<Matrix>("C_win", nso, n_p);
    {
        double** Cp = set.Ca->pointer(0);
        double** Wp = fam.C_win->pointer(0);
        for (int mu = 0; mu < nso; ++mu)
            for (int I = 0; I < n_p; ++I) Wp[mu][I] = Cp[mu][I];
    }
    fam.Ncore = Ncore;
    fam.nact = n_active;
    fam.occ_a = set.occ_a;
    fam.occ_b = set.occ_b;
    fam.k_scale = (is_hybrid ? -g_hf : 0.0);
    fam.wk_scale = (is_lrc ? -g_hf_lr : 0.0);
    std::vector<bool> slot_used(targets.size(), false);
    for (size_t t = 0; t < targets.size(); ++t) {
        const auto& d = targets[t];
        JKGradWindowFamily::Slot sl;
        sl.C_eff.assign(n_total, 0.0);
        for (int L = 0; L < n_total; ++L) {
            sl.C_eff[L] = c_weight(d, L);
            if (std::abs(sl.C_eff[L]) >= 1e-14) slot_used[t] = true;
        }
        if (d.has_response()) {
            const auto& rc = d.resp;
            if (!rc.w.empty() && rc.CY_occ) {
                if (rc.w.size() > static_cast<size_t>(n_total))
                    throw PSIEXCEPTION("reks_gradient: response weights outside the microstate set");
                sl.CY = rc.CY_occ;
                sl.w.assign(n_total, 0.0);
                std::copy(rc.w.begin(), rc.w.end(), sl.w.begin());
            }
            for (const auto& car : rc.carriers) sl.carriers.push_back({car.L, car.spin, car.A});
            slot_used[t] = true;
        }
        if (d.has_tile()) {
            sl.tile = d.tile_W;
            slot_used[t] = true;
        }
        fam.slots.push_back(std::move(sl));
    }
    jk->set_window_family(fam);
    const bool any_set =
        std::any_of(slot_used.begin(), slot_used.end(), [](bool u) { return u; });
    jk->print_header();
    _ss_slots.release();
    {
        reks::ScopedStage _ss_jkg(stages, "grad_jk_gradient");
        if (any_set) jk->compute_gradient();
    }

    // => Assembly per target <= //
    //
    // Electronic part, identical for every kind:
    //   tr(P h^x) + ext(P) - tr(W S^x)
    //   + sum_L C_eff[L] (J^x - g_hf K^x - g_lr wK^x + V_xc^x)[D_L]
    //   + own slot (D)/(E)/(F) + XC response of (D)/(E) [+ W_anti half-derivative].
    // The kind adds the nuclear/dispersion terms and symmetrizes (State, SA),
    // applies the target's scale (NacModel), and names the publication.
    SharedMatrix followed_total;
    reks::ScopedStage _ss_asm(stages, "grad_assemble");

    // CI topography inputs: (cassette, root) -> (total gradient, E) and the full
    // coupling d_IJ of every pair.
    struct RootGradient {
        SharedMatrix G;
        double E;
    };
    struct PairCoupling {
        int cassette, I, J;
        SharedMatrix d;
    };
    std::map<std::pair<int, int>, RootGradient> root_gradients;
    std::vector<PairCoupling> pair_couplings;

    for (size_t t = 0; t < targets.size(); ++t) {
        const auto& d = targets[t];
        const bool energy_like = (d.kind == SweepKind::State || d.kind == SweepKind::SA);
        auto total = std::make_shared<Matrix>("Total", natom, 3);
        if (energy_like) {
            total->add(g_nuclear);
            if (g_disp) total->add(g_disp);
        }

        // Report-only channel copies (max|grad| table); total sums independently.
        auto g_jk = std::make_shared<Matrix>("JK", natom, 3);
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

        // Channels (C) + (D)/(E)/(F) JK: this target's slot.
        if (slot_used[t]) {
            const auto& g_slot = jk->slot_gradients(static_cast<int>(t)).at("JK");
            total->add(g_slot);
            g_jk->add(g_slot);
        }
        // Channels (C) + (D)/(E) XC: the microstate-weighted energy gradient and
        // the response of the target's trial densities.
        if (needs_xc) {
            total->add(gxc[t]);
            g_xc_r->add(gxc[t]);
        }

        // Antisymmetric half-derivative overlap <mu|nabla_A nu>, ket side, per
        // center (NAC residual). The per-center sign follows the raw
        // half-derivative.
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
        chans.emplace_back(std::string("JK (J") + (is_hybrid ? ",K" : "") + (is_lrc ? ",wK" : "") + ")", g_jk);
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
        outfile->Printf("\n    response = %s (carriers %zu)   tile = %s   C_eff nonzero = %d\n",
                        d.has_response() ? "yes" : "no", d.resp.carriers.size(), d.has_tile() ? "yes" : "no",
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
            case SweepKind::State: {
                auto root_name = [&](const std::string& what) {
                    return "SSR ROOT " + std::to_string(d.root) + " " + what + " CASSETTE " +
                           std::to_string(d.cassette);
                };
                total->set_name("SI Total Gradient");
                wfn->set_array_variable(root_name("GRADIENT"), total);
                root_gradients[{d.cassette, d.root}] = {total, d.E};
                break;
            }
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
                pair_couplings.push_back({d.cassette, d.I, d.J, d_full});
                break;
            }
        }
        if (d.followed) followed_total = total;
    }
    _ss_asm.release();

    // CI topography of every coupled pair whose two root gradients exist. The
    // psivars keep the pair's listed order "I J"; A is the lower root by energy and
    // d_AB = d_IJ when A = I, -d_IJ otherwise (d_JI = -d_IJ).
    const auto flat = [natom](const SharedMatrix& M) {
        const double* p = M->pointer()[0];
        return std::vector<double>(p, p + 3 * natom);
    };
    for (const auto& pc : pair_couplings) {
        const auto gi = root_gradients.find({pc.cassette, pc.I});
        const auto gj = root_gradients.find({pc.cassette, pc.J});
        if (gi == root_gradients.end() || gj == root_gradients.end()) continue;
        const bool i_lower = gi->second.E <= gj->second.E;
        const RootGradient& A = i_lower ? gi->second : gj->second;
        const RootGradient& B = i_lower ? gj->second : gi->second;
        std::vector<double> d_AB = flat(pc.d);
        if (!i_lower)
            for (double& v : d_AB) v = -v;
        const auto topo = reks::report::ci_topography(flat(A.G), flat(B.G), d_AB, A.E, B.E);

        const std::string tag = std::to_string(pc.I) + " " + std::to_string(pc.J) +
                                " CASSETTE " + std::to_string(pc.cassette);
        const std::string topo_name = "SSR CI TOPOGRAPHY " + tag;
        const std::string g_name = "SSR CI G " + tag;
        const std::string h_name = "SSR CI H " + tag;
        const std::vector<double> row = topo.row();
        auto topo_mat = std::make_shared<Matrix>("SSR CI topography", 1, static_cast<int>(row.size()));
        for (size_t k = 0; k < row.size(); ++k) topo_mat->set(0, static_cast<int>(k), row[k]);
        auto g_mat = std::make_shared<Matrix>("SSR CI g~", natom, 3);
        auto h_mat = std::make_shared<Matrix>("SSR CI h~", natom, 3);
        std::copy(topo.g_rot.begin(), topo.g_rot.end(), g_mat->pointer()[0]);
        std::copy(topo.h_rot.begin(), topo.h_rot.end(), h_mat->pointer()[0]);
        wfn->set_array_variable(topo_name, topo_mat);
        wfn->set_array_variable(g_name, g_mat);
        wfn->set_array_variable(h_name, h_mat);

        reks::report::print_ci_topography(topo, std::to_string(pc.I) + "-" + std::to_string(pc.J) +
                                                    " (cassette " + std::to_string(pc.cassette) + ")",
                                          i_lower ? pc.I : pc.J, i_lower ? pc.J : pc.I, topo_name,
                                          g_name, h_name);
    }

    if (!followed_total) throw PSIEXCEPTION("reks_gradient: no followed target.");
    if (stages) wfn->log_post_scf_summary("gradient");

    return followed_total;
}

}  // namespace scfgrad
}  // namespace psi
