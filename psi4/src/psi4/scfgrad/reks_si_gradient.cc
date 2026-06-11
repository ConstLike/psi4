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
#include <vector>

namespace psi {
namespace scfgrad {

namespace {

// PSD split of a symmetric AO matrix: M = P+ - P-, with occupied-style C
// factors (C C^T == P) for each part. Eigenpairs below the cutoff are
// dropped (they carry no density).
void psd_split(const SharedMatrix& M, SharedMatrix& C_pos, SharedMatrix& P_pos,
               SharedMatrix& C_neg, SharedMatrix& P_neg) {
    const int n = M->rowspi()[0];
    auto evecs = std::make_shared<Matrix>("V", n, n);
    auto evals = std::make_shared<Vector>("e", n);
    M->diagonalize(evecs, evals);
    std::vector<int> pos, neg;
    for (int i = 0; i < n; ++i) {
        if (evals->get(i) > 1e-12) pos.push_back(i);
        if (evals->get(i) < -1e-12) neg.push_back(i);
    }
    auto build = [&](const std::vector<int>& idx, bool flip) {
        auto C = std::make_shared<Matrix>("C_psd", n, std::max<int>(1, idx.size()));
        C->zero();
        for (size_t k = 0; k < idx.size(); ++k) {
            const double s = std::sqrt(std::abs(evals->get(idx[k])));
            for (int mu = 0; mu < n; ++mu)
                C->pointer(0)[mu][k] = s * evecs->pointer(0)[mu][idx[k]];
        }
        if (idx.empty()) C = std::make_shared<Matrix>("C_psd", n, 0);
        auto P = std::make_shared<Matrix>("P_psd", n, n);
        if (!idx.empty()) P->gemm(false, true, 1.0, C, C, 0.0);
        (void)flip;
        return std::make_pair(C, P);
    };
    auto pp = build(pos, false);
    C_pos = pp.first;
    P_pos = pp.second;
    auto pn = build(neg, true);
    C_neg = pn.first;
    P_neg = pn.second;
}

// Horizontal concatenation of occupied-orbital factors.
SharedMatrix concat_cols(const SharedMatrix& A, const SharedMatrix& B) {
    const int n = A->rowspi()[0];
    const int ca = A->colspi()[0];
    const int cb = B->colspi()[0];
    auto C = std::make_shared<Matrix>("C_cat", n, ca + cb);
    for (int mu = 0; mu < n; ++mu) {
        for (int j = 0; j < ca; ++j) C->pointer(0)[mu][j] = A->pointer(0)[mu][j];
        for (int j = 0; j < cb; ++j)
            C->pointer(0)[mu][ca + j] = B->pointer(0)[mu][j];
    }
    return C;
}

struct EngineSet {
    SharedMatrix Ca, Cb, Da, Db, Dt;
    double weight;
};

// One density set, spin-canonicalized (JKGrad requires na >= nb; J reads Dt,
// K sums spins, so the swap is exact).
void push_set(std::vector<EngineSet>& sets, SharedMatrix Ca, SharedMatrix Cb,
              SharedMatrix Da, SharedMatrix Db, double weight) {
    if (Cb->colspi()[0] > Ca->colspi()[0]) {
        std::swap(Ca, Cb);
        std::swap(Da, Db);
    }
    auto Dt = Da->clone();
    Dt->add(Db);
    sets.push_back({Ca, Cb, Da, Db, Dt, weight});
}

}  // namespace

SharedMatrix reks_si_gradient(std::shared_ptr<scf::REKS> wfn, Options& options) {
    auto molecule = wfn->molecule();
    auto basisset = wfn->basisset();
    const int natom = molecule->natom();
    auto functional = wfn->functional();
    if (functional->needs_xc())
        throw PSIEXCEPTION("reks_si_gradient: HF-only stage; use dertype=0 for DFT.");

    const auto targets = wfn->build_si_gradient_data();
    if (targets.empty()) throw PSIEXCEPTION("reks_si_gradient: empty target set");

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

    outfile->Printf("\n");
    outfile->Printf("         ------------------------------------------------------------\n");
    outfile->Printf("                             SI-SA-REKS ANALYTIC GRAD                \n");
    outfile->Printf("         ------------------------------------------------------------\n\n");

    // Channel (G), state-independent.
    SharedMatrix g_nuclear = SharedMatrix(
        molecule->nuclear_repulsion_energy_deriv1(wfn->get_dipole_field_strength())
            .clone());
    SharedMatrix g_extern;
    if (wfn->external_pot()) {
        // The electronic part is per-target (P^r); only this nuclear part is
        // shared. computePotentialGradients couples both -- call per target.
    }
    SharedMatrix g_disp;
    if (wfn->has_array_variable("-D Gradient"))
        g_disp = wfn->array_variable("-D Gradient");

    SharedMatrix followed_total;
    for (size_t t = 0; t < targets.size(); ++t) {
        const auto& d = targets[t];
        auto total = std::make_shared<Matrix>("Total", natom, 3);
        total->add(g_nuclear);
        if (g_disp) total->add(g_disp);

        // Channel (A) + external potential on the relaxed density.
        total->add(mints->core_hamiltonian_grad(d.P_relax_ao));
        if (wfn->external_pot())
            total->add(wfn->external_pot()->computePotentialGradients(
                basisset, d.P_relax_ao));

        // Channel (B).
        {
            auto ov = mints->overlap_grad(d.W_ew_ao);
            ov->scale(-1.0);
            total->add(ov);
        }

        // Channels (C) + (D) + (E): one multi-density JKGrad sweep. (C) folds
        // the C~ weights into the microstate sets; (D)/(E) enter as
        // polarization pairs (PSD-split response/carrier densities against
        // the source microstates; the bare source sets cancel pairwise).
        {
            auto jk = JKGrad::build_JKGrad(1, mints);
            jk->set_memory(jk_memory);
            jk->set_do_J(true);
            jk->set_do_K(is_hybrid);
            jk->set_do_wK(false);

            std::vector<EngineSet> sets;
            // (C): C~-weighted microstates.
            for (int L = 0; L < static_cast<int>(d.C_eff.size()); ++L) {
                if (std::abs(d.C_eff[L]) < 1e-14) continue;
                SharedMatrix Ca = wfn->microstate_occupied_orbitals(L, true);
                SharedMatrix Cb = wfn->microstate_occupied_orbitals(L, false);
                push_set(sets, Ca, Cb, wfn->microstate_density(L, true),
                         wfn->microstate_density(L, false), d.C_eff[L]);
            }
            // (D)/(E): per RT entry, PSD pieces of R against the source L.
            for (const auto& e : d.rt_entries) {
                SharedMatrix Cp, Pp, Cm, Pm;
                psd_split(e.R_ao, Cp, Pp, Cm, Pm);
                SharedMatrix Cs_a = wfn->microstate_occupied_orbitals(e.L, true);
                SharedMatrix Cs_b = wfn->microstate_occupied_orbitals(e.L, false);
                SharedMatrix Ds_a = wfn->microstate_density(e.L, true);
                SharedMatrix Ds_b = wfn->microstate_density(e.L, false);
                double d_set_weight = 0.0;
                auto piece = [&](const SharedMatrix& Cx, const SharedMatrix& Px,
                                 double sgn) {
                    if (Cx->colspi()[0] == 0) return;
                    // Each present piece owes -sgn*w of the bare source set;
                    // with both pieces present the source cancels exactly.
                    d_set_weight += -sgn * e.weight;
                    // S1 = D_L with P added on the carrier spin.
                    if (e.spin == 0) {
                        auto Dsum = Ds_a->clone();
                        Dsum->add(Px);
                        push_set(sets, concat_cols(Cs_a, Cx), Cs_b, Dsum, Ds_b,
                                 sgn * e.weight);
                    } else {
                        auto Dsum = Ds_b->clone();
                        Dsum->add(Px);
                        push_set(sets, Cs_a, concat_cols(Cs_b, Cx), Ds_a, Dsum,
                                 sgn * e.weight);
                    }
                    // S2 = the bare piece (other spin empty).
                    auto zeroC = std::make_shared<Matrix>("C0", Px->rowspi()[0], 0);
                    auto zeroD = std::make_shared<Matrix>("D0", Px->rowspi()[0],
                                                          Px->rowspi()[0]);
                    if (e.spin == 0)
                        push_set(sets, Cx, zeroC, Px, zeroD, -sgn * e.weight);
                    else
                        push_set(sets, zeroC, Cx, zeroD, Px, -sgn * e.weight);
                };
                piece(Cp, Pp, +1.0);
                piece(Cm, Pm, -1.0);
                if (std::abs(d_set_weight) > 1e-300)
                    push_set(sets, Cs_a, Cs_b, Ds_a, Ds_b, d_set_weight);
            }
            for (const auto& s : sets)
                jk->add_density(s.Ca, s.Cb, s.Da, s.Db, s.Dt, s.weight);
            jk->compute_gradient();
            auto& g = jk->gradients();
            total->add(g.at("Coulomb"));
            if (is_hybrid) {
                auto ex = g.at("Exchange")->clone();
                ex->scale(-g_hf);
                total->add(ex);
            }
        }

        // Channel (F): J-only cross-Coulomb bilinears of the K2c carriers.
        if (!d.f_entries.empty()) {
            auto jk = JKGrad::build_JKGrad(1, mints);
            jk->set_memory(jk_memory);
            jk->set_do_J(true);
            jk->set_do_K(false);
            jk->set_do_wK(false);
            const int nso = basisset->nbf();
            auto zeroC = std::make_shared<Matrix>("C0", nso, 0);
            auto zeroD = std::make_shared<Matrix>("D0", nso, nso);
            auto add_sym = [&](const SharedMatrix& D, double w) {
                // J reads Dt only; K disabled, zero-column C factors.
                jk->add_density(zeroC, zeroC, D, zeroD, D, w);
            };
            for (const auto& f : d.f_entries) {
                auto Dsum = f.D1_ao->clone();
                Dsum->add(f.D2_ao);
                add_sym(Dsum, +f.weight);
                add_sym(f.D1_ao, -f.weight);
                add_sym(f.D2_ao, -f.weight);
            }
            jk->compute_gradient();
            total->add(jk->gradients().at("Coulomb"));
        }

        total->symmetrize_gradient(molecule);
        total->set_name("SI Total Gradient");
        outfile->Printf(
            "  [SI-GRAD] target root %d: rt_entries=%zu f_entries=%zu "
            "C_eff nonzero=%d\n",
            d.root, d.rt_entries.size(), d.f_entries.size(),
            static_cast<int>(std::count_if(d.C_eff.begin(), d.C_eff.end(),
                                           [](double w) { return std::abs(w) > 1e-14; })));
        outfile->Printf("  SSR root %d (cassette %d), E = %20.12f:\n", d.root,
                        d.cassette, d.E_m);
        total->print_atom_vector();

        wfn->set_array_variable(
            "SSR ROOT " + std::to_string(d.root) + " GRADIENT CASSETTE " +
                std::to_string(d.cassette),
            total);
        if (d.followed) followed_total = total;
    }
    if (!followed_total)
        throw PSIEXCEPTION("reks_si_gradient: no followed target in the deck.");

    return followed_total;
}

}  // namespace scfgrad
}  // namespace psi
