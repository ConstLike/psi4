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
#include "psi4/libreks/reks_report.h"
#include "psi4/libfock/v.h"
#include "psi4/libfunctional/superfunctional.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libmints/extern.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/mintshelper.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/one_electron_hamiltonian.h"
#include "psi4/liboptions/liboptions.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/process.h"
#include "psi4/physconst.h"
#include "psi4/psi4-dec.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numeric>
#include <sstream>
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

// Largest norm |sum_A d_A + p| [1/a0] at which a NAC counts as consistent with the velocity
// moment p of its pair.
constexpr double kSumRuleTol = 1e-6;

// Largest component, rms over the 3 natom components, sum over atoms comp[k] = sum_A g_Ak
// and its norm |comp| of a natom x 3 vector field.
struct FieldStats {
    double max = 0.0;
    double rms = 0.0;
    double comp[3] = {0.0, 0.0, 0.0};
    double sum = 0.0;
};

FieldStats field_stats(const Matrix& g) {
    FieldStats s;
    const int natom = g.rowdim(0);
    double ss = 0.0;
    for (int A = 0; A < natom; ++A)
        for (int k = 0; k < 3; ++k) {
            const double v = g.get(0, A, k);
            s.max = std::max(s.max, std::abs(v));
            ss += v * v;
            s.comp[k] += v;
        }
    s.rms = natom > 0 ? std::sqrt(ss / (3.0 * natom)) : 0.0;
    s.sum = std::sqrt(s.comp[0] * s.comp[0] + s.comp[1] * s.comp[1] + s.comp[2] * s.comp[2]);
    return s;
}

// Psi4's standard "-Total Gradient:" block, in the format of Matrix::print_atom_vector
// (1-based atom numbers, per-column rule, blank line after the rows).
void append_psi4_gradient_block(std::string& buf, const Matrix& g) {
    std::string table = "  -Total Gradient:\n";
    table += "     Atom            X                  Y                   Z\n";
    table += "    ------   -----------------  -----------------  -----------------\n";
    for (int A = 0; A < g.rowdim(0); ++A)
        reks::report::append_printf(table, "    %4d     %17.12f  %17.12f  %17.12f\n", A + 1, g.get(0, A, 0),
                                    g.get(0, A, 1), g.get(0, A, 2));
    table += "\n";
    buf += table;
}

// A natom x 3 field as a Studio table: the title line, an Atom / X / Y / Z header, rules
// as wide as the header, one row per atom (label atom[A]) with 12 decimals.
void append_atom_table(std::string& buf, const std::string& title, const std::vector<std::string>& atom,
                       const Matrix& g) {
    int w = 4;
    for (const auto& a : atom) w = std::max(w, static_cast<int>(a.size()));
    std::string head;
    reks::report::append_printf(head, "%-*s", w, "Atom");
    for (const char* c : {"X", "Y", "Z"}) reks::report::append_printf(head, "  %17s", c);
    const std::string rule = reks::report::table_rule(static_cast<int>(head.size()));
    std::string table = "      " + title + "\n      " + head + "\n" + rule;
    for (int A = 0; A < g.rowdim(0); ++A)
        reks::report::append_printf(table, "      %-*s  %17.12f  %17.12f  %17.12f\n", w, atom[A].c_str(),
                                    g.get(0, A, 0), g.get(0, A, 1), g.get(0, A, 2));
    table += rule;
    reks::report::strip_negative_zeros(table);
    buf += table;
}

// Rows under a header at the Studio indent, trailing blanks dropped, framed by rules as
// wide as the widest line.
void append_table(std::string& buf, const std::string& head, std::vector<std::string> rows) {
    size_t width = head.size();
    for (auto& r : rows) {
        r.erase(r.find_last_not_of(' ') + 1);
        width = std::max(width, r.size());
    }
    const std::string rule = reks::report::table_rule(static_cast<int>(width));
    std::string table = "      " + head + "\n" + rule;
    for (const auto& r : rows) table += "      " + r + "\n";
    table += rule;
    reks::report::strip_negative_zeros(table);
    buf += table;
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

    // Unique state label of root k of cassette e ("S0", "S0[1]") and the same with its
    // cassette ("S0[1] (cassette 1)").
    auto state_of = [&](int e, int k) {
        return reks::report::state_label(wfn->si_cassette_spin2(e), k, e);
    };
    auto state_in = [&](int e, int k) { return state_of(e, k) + " (cassette " + std::to_string(e) + ")"; };
    // Label of a target: "gradient S0", "NAC S0/S1", "gradient SA-REKS ensemble".
    auto target_label = [&](const SweepTarget& d) -> std::string {
        if (d.kind == SweepKind::SA) return "gradient SA-REKS ensemble";
        if (d.kind == SweepKind::State) return "gradient " + state_of(d.cassette, d.root);
        return "NAC " + reks::report::nac_label(wfn->si_cassette_spin2(d.cassette), d.I, d.J, d.cassette);
    };
    // Target label in the Targets and Summary tables: the followed target marked " *".
    auto marked_label = [&](const SweepTarget& d) { return target_label(d) + (d.followed ? " *" : ""); };
    const std::string followed_legend =
        sa_only ? "* = target returned by gradient()." : "* = followed state, returned by gradient().";
    // Atom labels of the gradient tables, as in the charge tables: symbol + 1-based index.
    std::vector<std::string> atom_labels(natom);
    for (int A = 0; A < natom; ++A) atom_labels[A] = molecule->label(A) + std::to_string(A + 1);
    const bool report = reks::report::reports(2);
    // The JK-gradient engine prints its header block at its default print level 1, which
    // PRINT overrides (build_JKGrad); its "==>" heading follows the Targets block.
    const bool jk_prints = !options["PRINT"].has_changed() || options.get_int("PRINT") > 0;
    // One blank line before each "==>" heading of this module; the engine's header block
    // ends in one.
    std::string heading_gap = jk_prints ? "" : "\n";
    if (report) {
        std::string buf;
        buf.append(sa_only ? "\n  ==> SA-REKS analytic gradient: targets <==\n\n"
                           : "\n  ==> SI-SA-REKS analytic gradient: targets <==\n\n");
        int tw = 6;
        for (const auto& d : targets)
            if (d.kind != SweepKind::NacResidual) tw = std::max(tw, static_cast<int>(marked_label(d).size()));
        tw += 2;
        std::string head;
        reks::report::append_printf(head, "%-4s%-*s%8s", "#", tw, "Target", "Cassette");
        std::vector<std::string> rows;
        int row = 0;
        for (const auto& d : targets) {
            if (d.kind == SweepKind::NacResidual) continue;
            ++row;
            std::string r;
            if (d.kind == SweepKind::SA)
                reks::report::append_printf(r, "%-4d%-*s%8s", row, tw, marked_label(d).c_str(), "-");
            else
                reks::report::append_printf(r, "%-4d%-*s%8d", row, tw, marked_label(d).c_str(), d.cassette);
            rows.push_back(std::move(r));
        }
        append_table(buf, head, rows);
        reks::report::append_legend(buf, followed_legend);
        if (jk_prints) buf.push_back('\n');
        outfile->Printf(buf);
    }
    if (reks::report::reports(4)) {
        outfile->Printf("    SCF_TYPE = %s   hybrid = %s   x_alpha = %.4f   needs_xc = %s\n",
                        scf_type.c_str(), (is_hybrid ? "yes" : "no"), g_hf,
                        (needs_xc ? "yes" : "no"));
        if (is_lrc)
            outfile->Printf("    range-separated: x_beta = %.4f   omega = %.4f\n", g_hf_lr,
                            functional->x_omega());
        outfile->Printf("    sweep targets = %zu\n", targets.size());
        if (sa_only) {
            const auto& sa = targets.front();
            outfile->Printf("    tr(P_SA . S) = %.10f  (N_e = %d)   |W_SA| (max) = %.3e\n",
                            sa.P_ao->vector_dot(wfn->S()), wfn->nalpha() + wfn->nbeta(),
                            sa.W_ao->absmax());
        }
    }
    if (sa_only && dbg >= 2) {
        targets.front().P_ao->print();
        targets.front().W_ao->print();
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
    reks::xc::MicrostateSet set = reks::xc::cassette_microstate_set(cassette, wfn->sa_orbitals(), Ncore, n_active);
    const int n_total = cassette.n_total_microstates();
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

    // XC gradient per target: channel (C) energy term + XC response of the (D)+(E)
    // bilinears (basis-function derivatives, grid response, partition-weight terms).
    // SI: energy term from the response run (SweepTarget::xc_gradient, xc_integrand);
    //   one grid sweep on the wavefunction's microstate XC and f_xc memo adds the rest.
    // SA: one pattern sweep with weights C_eff gives the energy term; one grid pass
    //   adds the partition-weight term, on a microstate XC of its own.
    // The microstate XC and memo are released before the JK engine is built.
    reks::StageBucket* const stages = wfn->stage_bucket();
    std::vector<SharedMatrix> gxc(targets.size());
    if (needs_xc) {
        reks::ScopedStage _ss_xcg(stages, "grad_xc_gradient");
        reks::xc::MicrostateXC* ms_xc = wfn->microstate_xc();
        std::unique_ptr<reks::xc::MicrostateXC> own_xc;
        if (!ms_xc) {
            auto host = std::make_shared<RV>(wfn->functional(), basisset, options);
            host->initialize();
            own_xc = std::make_unique<reks::xc::MicrostateXC>(host, options);
            ms_xc = own_xc.get();
        }
        if (sa_only) {
            std::vector<reks::xc::FockPattern> pattern(1);
            pattern[0].W.assign(n_total, 0.0);
            const auto& C = targets.front().C_eff;
            std::copy(C.begin(), C.begin() + std::min<size_t>(C.size(), n_total), pattern[0].W.begin());
            pattern[0].output = reks::xc::FockPattern::Output::None;
            pattern[0].energy_gradient = true;
            const std::vector<char> none(n_total, 0);
            const reks::xc::PatternResult pr =
                ms_xc->compute_patterns(set, pattern, none, 0, reks::xc::sweep_budget().key_doubles);
            const auto& e = pr.energy;
            gxc[0] = e.G[0];
            gxc[0]->add(ms_xc->weight_gradient({e.integrand.data() + (size_t)e.row[0] * e.total_points})[0]);
            if (reks::report::reports(4)) {
                const auto& s = pr.split;
                outfile->Printf(
                    "  [TIME] SA pattern sweep (%d key batches, %d keys, thread-summed s): prologue=%.2f "
                    "strings=%.2f xc_d1=%.2f xc_x=%.2f copy=%.2f coef=%.2f cw=%.2f grad=%.2f\n",
                    pr.batches, pr.keys, s.prologue, s.strings, s.xc_d1, s.xc_x, s.copy, s.coef, s.cw, s.grad);
            }
        } else {
            std::vector<reks::xc::GradientTarget> gtargets(targets.size());
            for (size_t t = 0; t < targets.size(); ++t) {
                if (!targets[t].xc_gradient)
                    throw PSIEXCEPTION("reks_gradient: the target " + target_label(targets[t]) +
                                       " carries no XC energy term from the response run.");
                gtargets[t].resp = targets[t].has_response() ? &targets[t].resp : nullptr;
                gtargets[t].integrand = targets[t].xc_integrand.data();
            }
            gxc = ms_xc->compute_gradient(set, gtargets, ms_xc->kernel_memo().get());
            for (size_t t = 0; t < targets.size(); ++t) gxc[t]->add(targets[t].xc_gradient);
            if (reks::report::reports(4)) {
                const auto& s = ms_xc->gradient_split();
                outfile->Printf(
                    "  [TIME] XC gradient sweep (thread-summed s): prologue=%.2f strings=%.2f xc_d1=%.2f xc_d2=%.2f "
                    "response=%.2f carriers=%.2f contract=%.2f weights=%.2f xc_x=%.2f\n",
                    s.prologue, s.strings, s.xc_d1, s.xc_d2, s.response, s.carriers, s.contract, s.weights, s.xc_x);
            }
        }
        if (!own_xc) wfn->release_microstate_xc();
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
    jk->set_memory(static_cast<size_t>(std::max<std::int64_t>(0, reks::free_doubles())));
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
    bool any_nac = false;
    // "S0 (cassette 0)" or "the SA-REKS ensemble".
    std::string followed_state;

    // CI topography of a coupled pair whose two root gradients exist. The psivars keep the
    // pair's listed order "I J"; A is the lower root by energy and d_AB = d_IJ when A = I,
    // -d_IJ otherwise (d_JI = -d_IJ).
    const auto flat = [natom](const SharedMatrix& M) {
        const double* p = M->pointer()[0];
        return std::vector<double>(p, p + 3 * natom);
    };
    auto ci_topography = [&](const PairCoupling& pc) {
        const auto gi = root_gradients.find({pc.cassette, pc.I});
        const auto gj = root_gradients.find({pc.cassette, pc.J});
        if (gi == root_gradients.end() || gj == root_gradients.end()) return;
        const bool i_lower = gi->second.E <= gj->second.E;
        const RootGradient& A = i_lower ? gi->second : gj->second;
        const RootGradient& B = i_lower ? gj->second : gi->second;
        std::vector<double> d_AB = flat(pc.d);
        if (!i_lower)
            for (double& v : d_AB) v = -v;
        const auto topo = reks::report::ci_topography(flat(A.G), flat(B.G), d_AB, A.E, B.E);

        const std::string tag = std::to_string(pc.I) + " " + std::to_string(pc.J) +
                                " CASSETTE " + std::to_string(pc.cassette);
        const std::vector<double> row = topo.row();
        auto topo_mat = std::make_shared<Matrix>("SSR CI topography", 1, static_cast<int>(row.size()));
        for (size_t k = 0; k < row.size(); ++k) topo_mat->set(0, static_cast<int>(k), row[k]);
        auto g_mat = std::make_shared<Matrix>("SSR CI g~", natom, 3);
        auto h_mat = std::make_shared<Matrix>("SSR CI h~", natom, 3);
        std::copy(topo.g_rot.begin(), topo.g_rot.end(), g_mat->pointer()[0]);
        std::copy(topo.h_rot.begin(), topo.h_rot.end(), h_mat->pointer()[0]);
        wfn->set_array_variable("SSR CI TOPOGRAPHY " + tag, topo_mat);
        wfn->set_array_variable("SSR CI G " + tag, g_mat);
        wfn->set_array_variable("SSR CI H " + tag, h_mat);

        reks::report::print_ci_topography(topo, state_of(pc.cassette, i_lower ? pc.I : pc.J),
                                          state_of(pc.cassette, i_lower ? pc.J : pc.I), pc.cassette,
                                          options.get_double("REKS_CI_TOPOGRAPHY_GAP"));
    };

    // NAC block of pair (I, J) of cassette e: d = model + residual (residual null when not
    // stored), |d| and the norms of both parts, h = (E_J - E_I) d and the translational sum
    // rule sum_A d_A = -<I|nabla|J>.
    auto print_nac = [&](int e, int I, int J, const SharedMatrix& d_full, const SharedMatrix& model,
                         const SharedMatrix& residual) {
        const std::string lI = state_of(e, I);
        const std::string lJ = state_of(e, J);
        const std::string pair = reks::report::nac_label(wfn->si_cassette_spin2(e), I, J, e);
        const std::string e_name = wfn->si_array_name(e, "SSR ENERGIES");
        double gap = 0.0;
        if (wfn->has_array_variable(e_name)) {
            const auto E = wfn->array_variable(e_name);
            gap = E->get(0, 0, J) - E->get(0, 0, I);
        }
        const double dn = std::sqrt(d_full->sum_of_squares());
        any_nac = true;
        if (!report) return;
        const std::string ij = std::to_string(I) + std::to_string(J);
        std::string buf;
        auto put = [&](const char* fmt, auto... args) { reks::report::append_printf(buf, fmt, args...); };
        put("%s  ==> NAC %s, cassette %d <==\n\n", heading_gap.c_str(), pair.c_str(), e);
        put("      E(%s) - E(%s) = %.12f Eh = %.3f eV\n\n", lJ.c_str(), lI.c_str(), gap, gap * pc_hartree2ev);
        heading_gap = "\n";
        append_atom_table(buf, "Nonadiabatic coupling d_" + ij + " = <" + lI + "|d/dR " + lJ + "> [1/a0]",
                          atom_labels, *d_full);
        std::string lines;
        reks::report::append_printf(lines, "|d_%s| = %.3e 1/a0   |E(%s) - E(%s)| |d_%s| = %.3e Eh/a0\n",
                                    ij.c_str(), dn, lJ.c_str(), lI.c_str(), ij.c_str(),
                                    std::abs(gap) * dn);
        if (residual)
            reks::report::append_printf(lines, "|d_model| = %.3e, |d_residual| = %.3e (1/a0)\n",
                                        std::sqrt(model->sum_of_squares()),
                                        std::sqrt(residual->sum_of_squares()));
        else
            reks::report::append_printf(lines, "|d_model| = %.3e (1/a0), d_residual not stored\n",
                                        std::sqrt(model->sum_of_squares()));
        // Translational sum rule sum_A d_A = -<I|nabla|J> = -p_IJ, checked against the velocity
        // moments of the energy phase when SI_REKS_ANALYSIS computed them.
        const FieldStats st = field_stats(*d_full);
        const std::string sum_lhs = "sum over atoms of d_" + ij;
        const std::string p_lhs = "-p from the velocity moments";
        std::array<double, 3> p{};
        const bool p_known = wfn->si_velocity_moment(e, I, J, p);
        const int lhs_w = static_cast<int>(std::max(sum_lhs.size(), p_known ? p_lhs.size() : 0));
        reks::report::append_printf(lines, "%-*s = (% .3e, % .3e, % .3e) 1/a0\n", lhs_w, sum_lhs.c_str(),
                                    st.comp[0], st.comp[1], st.comp[2]);
        if (p_known) {
            double dev2 = 0.0;
            for (int k = 0; k < 3; ++k) dev2 += (st.comp[k] + p[k]) * (st.comp[k] + p[k]);
            const double dev = std::sqrt(dev2);
            reks::report::append_printf(lines, "%-*s = (% .3e, % .3e, % .3e) 1/a0   %s %.1e%s\n", lhs_w,
                                        p_lhs.c_str(), -p[0], -p[1], -p[2],
                                        dev <= kSumRuleTol ? "consistent (deviation" : "deviation", dev,
                                        dev <= kSumRuleTol ? ")" : "");
        }
        reks::report::strip_negative_zeros(lines);
        std::istringstream in(lines);
        for (std::string line; std::getline(in, line);) buf += "      " + line + "\n";
        const std::string si = std::to_string(I), sj = std::to_string(J);
        reks::report::append_legend(
            buf, "d_" + ij + " = d_model + d_residual,  d_" + sj + si + " = -d_" + ij + ".\n"
                 "d_model = c_" + si + "^T (dH/dR - E_" + sj + " dS/dR) c_" + sj + " / (E_" + sj +
                 " - E_" + si + "); c = SI vectors, H, S = SI Hamiltonian and overlap.\n"
                 "d_residual = derivative of the configuration functions (orbital and FON response).\n"
                 "sum_A d_" + ij + "(A) = <" + lI + "| sum_A d/dR_A |" + lJ + "> = -<" + lI +
                 "| sum_i nabla_i |" + lJ + "> = -p_" + ij + "; A = atoms, i = electrons" +
                 (p_known ? "." : "; -p_" + ij + " requires SI_REKS_ANALYSIS E_TDM_VEL."));
        outfile->Printf(buf);
    };

    // Channel (B) and the NAC residual, one pass over the overlap derivative integrals for all
    // targets:
    //   g_ov[t]      = -d/dR tr(W_t S), one triangle of W_t read;
    //   g_anti[t]_Ak = sum_{mu nu} W_anti^t[mu][nu] <mu|d nu/dR_Ak>, the ket half-derivative
    //                  overlap of center A, for the targets with W_anti. The per-center sign
    //                  follows the raw half-derivative.
    std::vector<SharedMatrix> g_ov(targets.size()), g_anti(targets.size());
    {
        reks::ScopedStage _ss_ov(stages, "grad_overlap");
        std::vector<SharedMatrix> W, W_anti;
        std::vector<size_t> anti_targets;
        for (size_t t = 0; t < targets.size(); ++t) {
            W.push_back(targets[t].W_ao);
            if (targets[t].W_anti_ao) {
                W_anti.push_back(targets[t].W_anti_ao);
                anti_targets.push_back(t);
            }
        }
        const auto g = mints->overlap_grad(W, W_anti);
        for (size_t t = 0; t < targets.size(); ++t) {
            g_ov[t] = g[t];
            g_ov[t]->scale(-1.0);
        }
        for (size_t u = 0; u < anti_targets.size(); ++u) {
            g_anti[anti_targets[u]] = g[targets.size() + u];
            g_anti[anti_targets[u]]->set_name("W_anti.dS");
        }
    }

    auto root_name = [](const SweepTarget& d, const std::string& what) {
        return "SSR ROOT " + std::to_string(d.root) + " " + what + " CASSETTE " + std::to_string(d.cassette);
    };

    // Arrays of a target on sites outside the molecule (external charges, sites of an environment
    // term), scaled like the target's atomic vector and kept under the target's name:
    //   State  "SSR ROOT n <what> CASSETTE k",   SA  "SSR SA <what>",
    //   coupling  "SSR NAC i j <what> CASSETTE k" = scaled model part + residual part.
    // add_site_array(name, scale, value): array name += scale * value.
    std::map<std::string, SharedMatrix> site_arrays;
    auto add_site_array = [&](const std::string& name, double scale, const SharedMatrix& value) {
        auto it = site_arrays.find(name);
        if (it == site_arrays.end()) {
            it = site_arrays.emplace(name, value->clone()).first;
            it->second->zero();
            it->second->set_name(name);
        }
        it->second->axpy(scale, value);
    };
    auto add_target_array = [&](const SweepTarget& d, const std::string& what, const SharedMatrix& value) {
        std::string name;
        switch (d.kind) {
            case SweepKind::State: name = root_name(d, what); break;
            case SweepKind::SA: name = "SSR SA " + what; break;
            case SweepKind::NacModel:
            case SweepKind::NacResidual:
                name = "SSR NAC " + std::to_string(d.I) + " " + std::to_string(d.J) + " " + what + " CASSETTE " +
                       std::to_string(d.cassette);
                break;
        }
        add_site_array(name, d.scale, value);
    };

    // Channel (A) + external potential: per term of the one-electron Hamiltonian ONE call for
    // all targets, g_1e[t] = d/dR tr(P_t h) + s_t dE_const/dR with the term's density-independent
    // energy E_const, s_t = 1 for State and SA targets, 0 for couplings. The further arrays of a
    // term are derivatives on its own sites, kept as the site arrays of the target. The followed
    // target closes the batch, so the external potential's own stored site gradients are those
    // of the followed target.
    OneElectronHamiltonian h1e(mints, wfn->external_pot());
    h1e.require_gradient();
    {
        std::string missing;
        for (const auto& term : wfn->environment())
            if (!term.gradient) missing += (missing.empty() ? "" : ", ") + term.name;
        if (!missing.empty())
            throw PSIEXCEPTION("reks_gradient: no analytic nuclear gradient for the environment term(s): " +
                               missing + ". Use finite differences (dertype=0).");
    }
    std::vector<std::vector<std::pair<std::string, SharedMatrix>>> g_1e(targets.size());
    {
        reks::ScopedStage _ss_1e(stages, "grad_one_electron");
        std::vector<size_t> order;
        for (size_t t = 0; t < targets.size(); ++t)
            if (!targets[t].followed) order.push_back(t);
        for (size_t t = 0; t < targets.size(); ++t)
            if (targets[t].followed) order.push_back(t);
        std::vector<SharedMatrix> P;
        std::vector<double> s;
        for (const size_t t : order) {
            const auto& d = targets[t];
            P.push_back(d.P_ao);
            s.push_back(d.kind == SweepKind::State || d.kind == SweepKind::SA ? 1.0 : 0.0);
        }
        for (const auto& term : h1e.terms()) {
            const auto arrays = term.gradient(P, s);
            for (size_t b = 0; b < order.size(); ++b) {
                const size_t t = order[b];
                for (const auto& [key, value] : arrays[b]) {
                    if (key == "GRADIENT")
                        g_1e[t].emplace_back(term.name, value);
                    else
                        add_target_array(targets[t], key, value);
                }
            }
        }
    }

    // Environment terms: per term ONE call for all targets,
    //   g[t] = s_t dU[D]/dR + d/dR tr((P_t - s_t D) V[D]),  s_t = sum_L C_eff[t][L]
    // (the norm of the target: tr(P_t S) = s_t N_e), D the polarizer density the potential of the
    // term was built from: the SA density, or rho_P of the SI state polarizing the environment
    // (SI_REKS_ENV_STATE), with P_t = s_t rho_P + kappa_t the relaxed density of the target. The
    // further arrays of a term are quantities on its own sites, linear in the target, kept as the
    // site arrays "<key> <term>" of each target. With the SA polarizer and no SA target the SA
    // density itself, (D, 1), closes the batch and its arrays are kept under the SA names.
    if (!wfn->environment().empty()) {
        reks::ScopedStage _ss_env(stages, "grad_env_gradient");
        const SharedMatrix D = wfn->environment_density();
        std::vector<SharedMatrix> P(targets.size());
        std::vector<double> s(targets.size());
        for (size_t t = 0; t < targets.size(); ++t) {
            P[t] = targets[t].P_ao;
            s[t] = std::accumulate(targets[t].C_eff.begin(), targets[t].C_eff.end(), 0.0);
        }
        if (!sa_only && !wfn->env_state_mode()) {
            P.push_back(D);
            s.push_back(1.0);
        }
        for (const auto& term : wfn->environment()) {
            const auto arrays = term.gradient(D, P, s);
            if (arrays.size() != P.size())
                throw PSIEXCEPTION("reks_gradient: the environment term " + term.name + " returned " +
                                   std::to_string(arrays.size()) + " sets of arrays for " +
                                   std::to_string(P.size()) + " targets.");
            for (size_t t = 0; t < P.size(); ++t) {
                if (!arrays[t].count("GRADIENT"))
                    throw PSIEXCEPTION("reks_gradient: the environment term " + term.name +
                                       " returned no array with the key GRADIENT.");
                for (const auto& [key, value] : arrays[t]) {
                    if (t == targets.size()) {
                        if (key != "GRADIENT") add_site_array("SSR SA " + key + " " + term.name, 1.0, value);
                    } else if (key == "GRADIENT") {
                        g_1e[t].emplace_back(term.name, value);
                    } else {
                        add_target_array(targets[t], key + " " + term.name, value);
                    }
                }
            }
        }
    }
    for (const auto& [name, value] : site_arrays) wfn->set_array_variable(name, value);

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
        for (const auto& c : g_1e[t]) total->add(c.second);

        // Channel (B).
        total->add(g_ov[t]);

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

        if (g_anti[t]) total->add(g_anti[t]);

        if (d.scale != 1.0) total->scale(d.scale);
        // A coupling vector need not be totally symmetric.
        if (energy_like) total->symmetrize_gradient(molecule);

        // Per-channel report (raw, pre-symmetrization magnitudes).
        std::vector<std::pair<std::string, SharedMatrix>> chans;
        if (energy_like) {
            chans.emplace_back("Nuclear", g_nuclear);
            if (g_disp) chans.emplace_back("Dispersion", g_disp);
        }
        chans.insert(chans.end(), g_1e[t].begin(), g_1e[t].end());
        chans.emplace_back("Overlap (Pulay)", g_ov[t]);
        chans.emplace_back(std::string("JK (J") + (is_hybrid ? ",K" : "") + (is_lrc ? ",wK" : "") + ")", g_jk);
        if (needs_xc) chans.emplace_back("XC", g_xc_r);
        if (g_anti[t]) chans.emplace_back("W_anti.dS", g_anti[t]);

        if (reks::report::reports(4)) {
            outfile->Printf("\n  [REKS-GRAD] %s %s", kind_name(d.kind), target_label(d).c_str());
            if (energy_like) outfile->Printf("  E = %20.12f", d.E);
            outfile->Printf("\n    response = %s (carriers %zu)   tile = %s   C_eff nonzero = %d\n",
                            d.has_response() ? "yes" : "no", d.resp.carriers.size(),
                            d.has_tile() ? "yes" : "no",
                            static_cast<int>(std::count_if(
                                d.C_eff.begin(), d.C_eff.end(),
                                [](double w) { return std::abs(w) > 1e-14; })));
            outfile->Printf("    norm: sum_L C_eff = %.12f   tr(P S) / N_e = %.12f\n",
                            std::accumulate(d.C_eff.begin(), d.C_eff.end(), 0.0),
                            d.P_ao->vector_dot(wfn->S()) / (wfn->nalpha() + wfn->nbeta()));
            outfile->Printf("    %-18s %14s\n", "channel", "max|grad|");
            for (const auto& c : chans)
                outfile->Printf("    %-18s %14.3e\n", c.first.c_str(), c.second->absmax());
            if (d.kind != SweepKind::State && d.kind != SweepKind::SA) {
                total->set_name(kind_name(d.kind));
                total->print_atom_vector();
            }
        }
        if (dbg >= 1)
            for (const auto& c : chans) {
                outfile->Printf("    -- channel %s --\n", c.first.c_str());
                c.second->print_atom_vector();
            }
        if (energy_like) {
            const bool sa = d.kind == SweepKind::SA;
            const std::string state = sa ? std::string("the SA-REKS ensemble") : state_in(d.cassette, d.root);
            if (d.followed) followed_state = state;
            if (report) {
                const FieldStats st = field_stats(*total);
                const std::string heading =
                    sa ? state : state_of(d.cassette, d.root) + ", cassette " + std::to_string(d.cassette);
                std::string buf;
                reks::report::append_printf(buf, "%s  ==> Gradient of %s <==\n\n      E = %.12f Eh\n\n",
                                            heading_gap.c_str(), heading.c_str(), d.E);
                heading_gap = "\n";
                append_atom_table(buf, "Gradient dE/dR of " + state + " [Eh/a0]", atom_labels, *total);
                reks::report::append_printf(buf, "      max |g| = %.3e Eh/a0   rms |g| = %.3e Eh/a0   "
                                                 "|sum over atoms| = %.1e Eh/a0\n",
                                            st.max, st.rms, st.sum);
                reks::report::append_legend(buf, "g = dE/dR of " + (sa ? state : "the state") +
                                                     " per atom (Eh/a0); force = -g.");
                outfile->Printf(buf);
            }
        }

        const std::string pair_tag = std::to_string(d.I) + " " + std::to_string(d.J) +
                                     " CASSETTE " + std::to_string(d.cassette);
        switch (d.kind) {
            case SweepKind::State:
                total->set_name("SI Total Gradient");
                wfn->set_array_variable(root_name(d, "GRADIENT"), total);
                root_gradients[{d.cassette, d.root}] = {total, d.E};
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
                const std::string resid_name = "SSR NAC RESIDUAL " + pair_tag;
                const SharedMatrix resid =
                    wfn->has_array_variable(resid_name) ? wfn->array_variable(resid_name) : nullptr;
                auto d_full = total->clone();
                if (resid) d_full->add(resid);
                d_full->set_name("SSR NAC");
                wfn->set_array_variable("SSR NAC " + pair_tag, d_full);
                print_nac(d.cassette, d.I, d.J, d_full, total, resid);
                ci_topography({d.cassette, d.I, d.J, d_full});
                break;
            }
        }
        if (d.followed) followed_total = total;
    }
    _ss_asm.release();

    if (!followed_total) throw PSIEXCEPTION("reks_gradient: no followed target.");

    // Returned gradient block at every report level; References appended when report is set.
    {
        std::string buf;
        reks::report::append_printf(buf, "%s  ==> Returned gradient <==\n\n", heading_gap.c_str());
        append_psi4_gradient_block(buf, *followed_total);
        reks::report::append_legend(buf, "Returned gradient of " + followed_state + ".");
        if (report) buf += wfn->references_block(any_nac);
        outfile->Printf(buf);
    }

    if (stages) wfn->log_post_scf_summary("gradient");

    return followed_total;
}

}  // namespace scfgrad
}  // namespace psi
