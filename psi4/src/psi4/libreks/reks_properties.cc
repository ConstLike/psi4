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

#include "reks_properties.h"
#include "reks_arch.h"
#include "reks_heff.h"

#include "psi4/libmints/basisset.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/mintshelper.h"
#include "psi4/libmints/molecule.h"
#include "psi4/libmints/multipoles.h"
#include "psi4/libmints/vector.h"
#include "psi4/libmints/vector3.h"
#include "psi4/libmints/wavefunction.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libqt/qt.h"
#include "psi4/physconst.h"
#include "psi4/psi4-dec.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <string>
#include <tuple>
#include <type_traits>
#include <vector>

namespace psi {
namespace reks {
namespace properties {

using report::reports;

namespace {

// Bond-index table rows: atom pairs with a Mayer or Wiberg index at or above this.
constexpr double kBondIndexPrintMin = 0.1;
// Leading NTO weights printed per transition.
constexpr int kNtoPrintWeights = 3;
// NTO weights, PR and exciton shape descriptors print "-" for a transition with Omega below
// this (no orbital picture).
constexpr double kOrbitalPictureOmegaMin = 0.05;
// A fragment coupling prints "-" when the two states differ by less than this in fragment
// charge (FCD, e), excitation (FED) or spin (FSD), |D_II - D_JJ|: the two-state formula
// V = dE D_IJ / sqrt((D_II - D_JJ)^2 + 4 D_IJ^2) then tends to dE/2 or divides noise.
constexpr double kFragmentContrastMin = 0.1;
// An FCD row is marked ill-conditioned when its Lowdin and Mulliken V_F differ in sign or
// in magnitude by more than this factor.
constexpr double kFragmentPartitionRatio = 2.0;

using reks::report::print_text;

// 2S of the spin manifold of SI cassette `cassette`.
int cassette_spin2(const PropertyContext& ctx, const studio::Cassette& cassette) {
    return ctx.si_spin2[si_cassette_index(ctx.si_cassettes, cassette)];
}

void mark_printed(const PropertyContext& ctx, PrintedAnalysis a) { (*ctx.printed)[a] = true; }

// Rows of an array packed over the pairs I < J < n (si_pair_index) that hold the pairs
// I < J < m, in their packed order over m.
std::vector<int> leading_pair_rows(int m, int n) {
    std::vector<int> rows;
    rows.reserve(static_cast<size_t>(std::max(0, m * (m - 1) / 2)));
    for (int I = 0; I < m; ++I)
        for (int J = I + 1; J < m; ++J) rows.push_back(reks::si_pair_index(I, J, n));
    return rows;
}

// rows.size() x ncol matrix of the listed rows of the row-major array v (row stride ncol).
SharedMatrix gathered_rows(const std::string& name, const double* v, int ncol,
                           const std::vector<int>& rows) {
    auto M = std::make_shared<Matrix>(name, static_cast<int>(rows.size()), ncol);
    if (ncol == 0) return M;
    for (size_t r = 0; r < rows.size(); ++r)
        std::copy(v + static_cast<size_t>(rows[r]) * ncol,
                  v + static_cast<size_t>(rows[r] + 1) * ncol, M->pointer(0)[r]);
    return M;
}

// Fragment descriptors exist only for a molecule of >= 2 real fragments (atom_fragments).
bool has_fragments(const std::vector<reks::pop::ExcitonDescriptors>& exc) {
    return std::any_of(exc.begin(), exc.end(),
                       [](const reks::pop::ExcitonDescriptors& e) { return !e.fragment.empty(); });
}

// AO columns C_act X (nso x N) of an active-space matrix X (N x N, row-major).
SharedMatrix ao_columns(const std::string& name, const SharedMatrix& C_act, const double* X, int N) {
    const int nso = C_act->rowdim(0);
    auto M = std::make_shared<Matrix>(name, nso, N);
    C_DGEMM('N', 'N', nso, N, N, 1.0, C_act->pointer(0)[0], N, const_cast<double*>(X), N, 0.0,
            M->pointer(0)[0], N);
    return M;
}

// Name stem of the coupling psivar of fragments F < G (0-based), printed 1-based.
std::string coupling_name(const char* kind, const reks::pop::FragmentCouplings& c) {
    return std::string("SSR ") + kind + " COUPLINGS (FRAGMENTS " + std::to_string(c.F + 1) + " " +
           std::to_string(c.G + 1) + ")";
}

// "SSR ROOT I<x>" with x the cassette qualifier or "".
std::string ssr_root(int I, const std::string& x) { return "SSR ROOT " + std::to_string(I) + x; }

// "SSR ROOT I<x> -> ROOT J<x>".
std::string ssr_pair(int I, int J, const std::string& x) {
    return ssr_root(I, x) + " -> ROOT " + std::to_string(J) + x;
}

// "SSR ROOT k<q> <prop>" (and the unqualified name when alias) = block k, nrow x ncol, of the
// row-major [state][nrow * ncol] array v, k < n_states.
void set_per_root(Wavefunction& wfn, const std::string& q, bool alias, const char* prop, const double* v,
                  int n_states, int nrow, int ncol) {
    const size_t stride = static_cast<size_t>(nrow) * ncol;
    for (int k = 0; k < n_states; ++k) {
        auto name = [&](const std::string& x) { return ssr_root(k, x) + " " + prop; };
        report::set_qualified_array(wfn, name, q, alias, flat_matrix(name(q), v + k * stride, nrow, ncol));
    }
}

// Plural Psi4 name of the order-l (l >= 3) multipole: OCTUPOLES, HEXADECAPOLES, 2^l-POLES.
std::string multipoles_name(int l) {
    if (l == 3) return "OCTUPOLES";
    if (l == 4) return "HEXADECAPOLES";
    return std::to_string(1 << l) + "-POLES";
}

}  // namespace

bool gauge_mismatch(double f_len, double f_vel) {
    constexpr double kGaugeFlagMin = 1.0e-3;
    constexpr double kGaugeFlagRatio = 3.0;
    return (f_len > kGaugeFlagMin || f_vel > kGaugeFlagMin) &&
           (f_vel * kGaugeFlagRatio < f_len || f_vel > kGaugeFlagRatio * f_len);
}

SharedMatrix flat_matrix(const std::string& name, const double* v, int nrow, int ncol) {
    auto M = std::make_shared<Matrix>(name, nrow, ncol);
    const size_t n = static_cast<size_t>(nrow) * ncol;
    if (n > 0) std::copy(v, v + n, M->pointer(0)[0]);
    return M;
}

std::vector<std::string> atom_labels(const Molecule& mol) {
    std::vector<std::string> atom(mol.natom());
    for (int A = 0; A < mol.natom(); ++A) atom[A] = mol.label(A) + std::to_string(A + 1);
    return atom;
}

std::array<double, 6> traceless(const std::array<double, 6>& q) {
    const double t = (q[0] + q[3] + q[5]) / 3.0;
    return {q[0] - t, q[1], q[2], q[3] - t, q[4], q[5] - t};
}

// Row = label (w) + 5 x 13.
void append_dipole_table(std::string& buf, int w, const char* sym, const std::vector<std::string>& labels,
                         const std::vector<std::array<double, 3>>& mu) {
    const std::string s = sym;
    const std::string rule = reks::report::table_rule(w + 5 * 13);
    reks::report::append_printf(buf, "      %-*s%13s%13s%13s%13s%13s\n", w, "State", (s + "_x [e a0]").c_str(),
                                (s + "_y [e a0]").c_str(), (s + "_z [e a0]").c_str(),
                                ("|" + s + "| [e a0]").c_str(), ("|" + s + "| [D]").c_str());
    buf.append(rule);
    for (size_t k = 0; k < labels.size(); ++k) {
        const auto& m = mu[k];
        const double norm = std::sqrt(m[0] * m[0] + m[1] * m[1] + m[2] * m[2]);
        reks::report::append_printf(buf, "      %-*s%13.6f%13.6f%13.6f%13.6f%13.6f\n", w, labels[k].c_str(), m[0],
                                    m[1], m[2], norm, norm * pc_dipmom_au2debye);
    }
    buf.append(rule);
}

// Row = label (w) + tensor label (10) + 6 x 12.
void append_quadrupole_table(std::string& buf, int w, const std::vector<std::string>& labels,
                             const std::vector<std::array<double, 6>>& q) {
    const std::string rule = reks::report::table_rule(w + 10 + 6 * 12);
    reks::report::append_printf(buf, "      %-*s%12s%12s%12s%12s%12s%12s\n", w + 10, "State", "xx", "xy", "xz",
                                "yy", "yz", "zz");
    buf.append(rule);
    for (size_t k = 0; k < labels.size(); ++k) {
        const auto& v = q[k];
        const auto t = traceless(v);
        reks::report::append_printf(buf, "      %-*s%-10s%12.6f%12.6f%12.6f%12.6f%12.6f%12.6f\n", w,
                                    labels[k].c_str(), "Q_ij", v[0], v[1], v[2], v[3], v[4], v[5]);
        reks::report::append_printf(buf, "      %-*s%-10s%12.6f%12.6f%12.6f%12.6f%12.6f%12.6f\n", w, "",
                                    "Q_tl_ij", t[0], t[1], t[2], t[3], t[4], t[5]);
    }
    buf.append(rule);
}

std::vector<int> atom_fragments(const Molecule& mol, std::string& skipped) {
    skipped.clear();
    const auto& ranges = mol.get_fragments();
    if (ranges.size() < 2) return {};
    const auto& types = mol.get_fragment_types();
    std::vector<int> frag;
    frag.reserve(mol.natom());
    for (size_t f = 0; f < ranges.size(); ++f) {
        if (types[f] != Molecule::Real) {
            skipped = "fragment " + std::to_string(f + 1) + " is ghost or absent";
            return {};
        }
        for (int a = ranges[f].first; a < ranges[f].second; ++a)
            if (mol.fsymbol(a) != "X") frag.push_back(static_cast<int>(f));
    }
    for (int A = 0; A < mol.natom(); ++A)
        if (mol.Z(A) == 0.0) {
            skipped = "atom " + std::to_string(A + 1) + " is a ghost";
            return {};
        }
    return frag;
}

std::vector<double> nuclear_charges(const Molecule& mol) {
    std::vector<double> Z(mol.natom());
    for (int A = 0; A < mol.natom(); ++A) Z[A] = mol.Z(A);
    return Z;
}

int pair_label_width(int spin2, int n_print, int K) {
    if (n_print < 2) return 10;
    const int w =
        static_cast<int>(reks::report::pair_label(spin2, n_print - 2, n_print - 1, K).size());
    return std::max(10, w + 2);
}

int si_cassette_index(const std::vector<studio::Cassette>& si_cassettes,
                      const studio::Cassette& cassette) {
    const std::ptrdiff_t K = &cassette - si_cassettes.data();
    if (K < 0 || K >= static_cast<std::ptrdiff_t>(si_cassettes.size()))
        throw PSIEXCEPTION("REKS::si_cassette_index: cassette is not an SI cassette of this run.");
    return static_cast<int>(K);
}

std::string cassette_title(const std::vector<studio::Cassette>& si_cassettes,
                           const studio::Cassette& cassette, const std::string& title,
                           const std::string& tag) {
    const std::string tagged = tag.empty() ? title : title + " [" + tag + "]";
    if (si_cassettes.size() < 2) return tagged;
    return tagged + reks::report::cassette_suffix(si_cassette_index(si_cassettes, cassette),
                                                  static_cast<int>(si_cassettes.size()));
}

std::string analysis_tag(const analysis::Request& request,
                         std::initializer_list<analysis::Task> tasks) {
    const auto& names = analysis::task_names();
    std::string asked, all;
    for (analysis::Task t : tasks) {
        all += (all.empty() ? "" : ", ") + std::string(names[t].name);
        if (request.wants(t)) asked += (asked.empty() ? "" : ", ") + std::string(names[t].name);
    }
    return asked.empty() ? all : asked;
}

void print_si_block_header(const PropertyContext& ctx, const studio::Cassette& cassette, int K) {
    const studio::Cassette& sa_cassette = ctx.frame.sa_cassette;
    std::string ml = reks::report::method_label(sa_cassette,
                                                static_cast<int>(cassette.K_indices.size()));
    // Multi-sector runs tag the title with the cassette's spin manifold.
    if (sa_cassette.n_sectors() > 1)
        ml += ", " + reks::report::spin_tag(cassette_spin2(ctx, cassette));
    outfile->Printf("\n  ==> State interaction: cassette %d, %s <==\n", K, ml.c_str());
    // A later cassette of a spin: its configuration count against the first cassette of it.
    const int spin2 = cassette_spin2(ctx, cassette);
    for (int j = 0; j < K; ++j) {
        if (ctx.si_spin2[j] != spin2) continue;
        const size_t n = cassette.K_indices.size();
        const size_t n0 = ctx.si_cassettes[j].K_indices.size();
        const char* length = n < n0 ? "shorter" : n > n0 ? "longer" : "equal-length";
        std::string note;
        reks::report::append_printf(note,
                                    "Same spin multiplicity as cassette %d: alternative, %s configuration "
                                    "list (%zu vs %zu configurations);\nthe State summary reports cassette %d.",
                                    j, length, n, n0, j);
        std::string buf = "\n";
        reks::report::append_legend(buf, note);
        outfile->Printf(buf);
        break;
    }
}

PropertyIntegralCache build_property_integral_cache(const PropertyContext& ctx,
                                                    const pop::BondViews& bv) {
    PropertyIntegralCache ints;
    const analysis::Request& tasks = ctx.analysis;
    const int Ncore  = ctx.frame.Ncore;
    const int N_act  = ctx.frame.sa_cassette.n_active_orbitals();
    const size_t N2  = static_cast<size_t>(N_act) * N_act;

    auto mints = std::make_shared<MintsHelper>(ctx.basisset);

    // MOs: reel.Ca_fock_transform, the set the active MO indices refer to.
    auto C = studio::fock_frame_C(ctx.frame.reel, ctx.frame.Ca);
    int nso = C->rowspi()[0];
    int nmo = C->colspi()[0];

    // Each AO operator is half-transformed onto the active columns [Ncore, Ncore + N_act)
    // of C and contracted back over them; the full MO matrix is never formed. The core part
    // of a symmetric operator is 2 sum_{p<Ncore} O_pp = 2 tr(O_ao D_core),
    // D_core = C_core C_core^T.
    double** Cp_d = C->pointer(0);
    const size_t nso2 = static_cast<size_t>(nso) * nso;
    std::vector<double> D_core(Ncore > 0 && tasks.needs_moments() ? nso2 : 0);
    if (!D_core.empty())
        C_DGEMM('N', 'T', nso, nso, Ncore, 1.0, Cp_d[0], nmo, Cp_d[0], nmo, 0.0, D_core.data(),
                nso);
    std::vector<double> T(static_cast<size_t>(nso) * N_act);
    // Operators ao[first .. first + act.size()) -> act, core parts added into core.
    auto active_blocks = [&](const std::vector<SharedMatrix>& ao, size_t first, auto& act,
                             double* core) {
        for (size_t axis = 0; axis < act.size(); ++axis) {
            double* O = ao[first + axis]->pointer(0)[0];
            if (core && Ncore > 0) core[axis] += 2.0 * C_DDOT(nso2, O, 1, D_core.data(), 1);
            // act[axis] = C_act^T (O_ao C_act)   (N_act x N_act)
            C_DGEMM('N', 'N', nso, N_act, nso, 1.0, O, nso,
                    &Cp_d[0][Ncore], nmo, 0.0, T.data(), N_act);
            act[axis].resize(N2);
            C_DGEMM('T', 'N', N_act, N_act, nso, 1.0, &Cp_d[0][Ncore], nmo, T.data(), N_act,
                    0.0, act[axis].data(), N_act);
        }
    };

    // Multipoles l = 1..L_max, L_max = max(2, order), components concatenated by l in
    // lexicographic Cartesian order (electron charge included): offset of order l is
    // sum_{k<l} (k+1)(k+2)/2 - 1, so dipole = [0, 3), quadrupole = [3, 9), l >= 3 from 9.
    if (tasks.needs_moments()) {
        const int L_max = std::max(2, tasks.multipole_order);
        const Vector3 origin(0.0, 0.0, 0.0);
        std::vector<SharedMatrix> ao_mp = mints->ao_multipoles(L_max, {0.0, 0.0, 0.0});
        const SharedVector nuc = MultipoleInt::nuclear_contribution(ctx.molecule, L_max, origin);
        for (int axis = 0; axis < 3; ++axis) ints.mu_nuc[axis] = nuc->get(axis);
        for (int c = 0; c < 6; ++c) ints.q_nuc[c] = nuc->get(3 + c);
        ints.ao_dipole.assign(ao_mp.begin(), ao_mp.begin() + 3);
        ints.ao_quadrupole.assign(ao_mp.begin() + 3, ao_mp.begin() + 9);
        active_blocks(ao_mp, 0, ints.d_act, ints.mu_core.data());
        active_blocks(ao_mp, 3, ints.q_act, ints.q_core.data());
        if (tasks.multipole_order >= 3) {
            const size_t n_high = ao_mp.size() - 9;
            ints.multipole_order = tasks.multipole_order;
            ints.mp_act.resize(n_high);
            ints.mp_core.assign(n_high, 0.0);
            ints.mp_nuc.assign(nuc->pointer() + 9, nuc->pointer() + 9 + n_high);
            active_blocks(ao_mp, 9, ints.mp_act, ints.mp_core.data());
        }
    }
    if (tasks.needs_velocity()) {
        active_blocks(mints->ao_angular_momentum(), 0, ints.l_act, nullptr);
        active_blocks(mints->ao_nabla(), 0, ints.n_act, nullptr);
    }

    // Populations: N_A(D_I) = N_A(core) + sum_pq rho^(II)_pq g^A_pq.
    if (tasks.needs_populations()) {
        ints.gM = reks::pop::atom_operators(*bv.C_act, *bv.SC_act, ctx.atom_to_ao);
        ints.gL = reks::pop::atom_operators(*bv.HC_act, *bv.HC_act, ctx.atom_to_ao);
        ints.qM_core = reks::pop::atom_traces(*bv.DcS, ctx.atom_to_ao);
        ints.qL_core = reks::pop::atom_traces(*bv.Lc, ctx.atom_to_ao);
        ints.Z = nuclear_charges(*ctx.molecule);
    }
    return ints;
}

SIProperties compute_state_properties(const PropertyContext& ctx, const SIResult& sir,
                                      const std::vector<double>& rho_adiab,
                                      const std::vector<double>& q_adiab,
                                      const PropertyIntegralCache& ints,
                                      const pop::BondViews& bv) {
    namespace an = reks::analysis;
    timer_on("REKS: compute_state_properties");
    ScopedStage _ss_csp(ctx.stage, "state_properties");
    SIProperties out;
    const an::Request& tasks = ctx.analysis;

    if (rho_adiab.empty() || sir.n_prop < 1) {
        timer_off("REKS: compute_state_properties");
        return out;
    }

    const int n_rep   = sir.n_prop;
    const int N_act   = ctx.frame.sa_cassette.n_active_orbitals();
    const int n_pairs = n_rep * (n_rep - 1) / 2;
    const size_t N2   = static_cast<size_t>(N_act) * N_act;
    const int n_atom  = ctx.molecule->natom();

    // <I|O|J> = sum_pq rho^(IJ)_pq O_pq, elementwise: a symmetric O reads the
    // symmetric part of the block, an antisymmetric one (nabla, r x nabla) its
    // antisymmetric part, so the same ordered block serves every operator.
    auto block = [&](int I, int J) { return &rho_adiab[(static_cast<size_t>(I) * n_rep + J) * N2]; };
    auto contract = [&](int I, int J, const auto& op, double scale) {
        const double* blk = block(I, J);
        std::array<double, std::tuple_size<std::decay_t<decltype(op)>>::value> v{};
        for (size_t axis = 0; axis < v.size(); ++axis)
            v[axis] = scale * C_DDOT(N2, blk, 1, op[axis].data(), 1);
        return v;
    };
    auto dot = [](const std::array<double, 3>& a, const std::array<double, 3>& b) {
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    };

    // Permanent multipoles: M_I = M_nuc + M_core + <I|M_act|I>.
    if (tasks.needs(an::kDipole)) {
        out.perm_dipole.assign(n_rep, {0.0, 0.0, 0.0});
        for (int I = 0; I < n_rep; ++I) {
            const auto mu_act = contract(I, I, ints.d_act, 1.0);
            for (int axis = 0; axis < 3; ++axis)
                out.perm_dipole[I][axis] = ints.mu_nuc[axis] + ints.mu_core[axis] + mu_act[axis];
        }
    }
    if (tasks.needs(an::kQuadrupole)) {
        out.quad.assign(n_rep, {});
        for (int I = 0; I < n_rep; ++I) {
            const auto q_act = contract(I, I, ints.q_act, 1.0);
            for (int c = 0; c < 6; ++c) out.quad[I][c] = ints.q_nuc[c] + ints.q_core[c] + q_act[c];
        }
    }

    // Transition moments of the pair (I, J), I the lower state, as TDSCF defines
    // them (scf_response.py): mu = <I|mu|J>, p = <I|nabla|J>, m = 0.5 <I|-(r x nabla)|J>
    // with 0.5 the Bohr magneton; f_len = 2/3 dE |mu|^2, f_vel = 2/(3 dE) |p|^2,
    // R_len = mu . m, R_vel = -(p . m)/dE. A degenerate pair has no velocity-gauge
    // strengths (dE = 0 gives non-finite values).
    if (tasks.needs(an::kTransitionDipole)) {
        out.trans_dipole.assign(n_pairs, {0.0, 0.0, 0.0});
        out.osc_str.assign(n_pairs, 0.0);
        for (int I = 0; I < n_rep; ++I)
            for (int J = I + 1; J < n_rep; ++J) {
                const int idx = reks::si_pair_index(I, J, n_rep);
                const auto mu = contract(I, J, ints.d_act, 1.0);
                out.trans_dipole[idx] = mu;
                out.osc_str[idx] = (2.0 / 3.0) * (sir.energies[J] - sir.energies[I]) * dot(mu, mu);
            }
    }
    if (tasks.needs(an::kETdmVel)) {
        out.vel_dipole.assign(n_pairs, {0.0, 0.0, 0.0});
        out.mag_dipole.assign(n_pairs, {0.0, 0.0, 0.0});
        out.osc_vel.assign(n_pairs, 0.0);
        out.rot_len.assign(n_pairs, 0.0);
        out.rot_vel.assign(n_pairs, 0.0);
        for (int I = 0; I < n_rep; ++I)
            for (int J = I + 1; J < n_rep; ++J) {
                const int idx = reks::si_pair_index(I, J, n_rep);
                const auto p = contract(I, J, ints.n_act, 1.0);
                const auto m = contract(I, J, ints.l_act, 0.5);
                const double dE = sir.energies[J] - sir.energies[I];
                out.vel_dipole[idx] = p;
                out.mag_dipole[idx] = m;
                out.osc_vel[idx] = 2.0 / (3.0 * dE) * dot(p, p);
                out.rot_len[idx] = dot(out.trans_dipole[idx], m);
                out.rot_vel[idx] = -dot(p, m) / dE;
            }
    }
    // Q_IJ = <I|Q_act|J> (<I|J> = 0).
    if (tasks.needs(an::kTransitionQuadrupole)) {
        out.tr_quad.assign(n_pairs, {});
        for (int I = 0; I < n_rep; ++I)
            for (int J = I + 1; J < n_rep; ++J)
                out.tr_quad[reks::si_pair_index(I, J, n_rep)] = contract(I, J, ints.q_act, 1.0);
    }

    // Orders l = 3..L: states M_I = M_nuc + M_core + <I|M_act|I>, pairs <I|M_act|J>;
    // component c of order l sits at ints.mp_*[off_l + c].
    if (ints.multipole_order >= 3) {
        const int n_order = ints.multipole_order - 2;
        out.mpole.resize(n_order);
        out.tr_mpole.resize(n_order);
        size_t off = 0;
        for (int l = 3; l <= ints.multipole_order; ++l) {
            const int nc = (l + 1) * (l + 2) / 2;
            std::vector<double>& st = out.mpole[l - 3];
            std::vector<double>& tr = out.tr_mpole[l - 3];
            st.assign(static_cast<size_t>(n_rep) * nc, 0.0);
            tr.assign(static_cast<size_t>(n_pairs) * nc, 0.0);
            for (int I = 0; I < n_rep; ++I) {
                for (int c = 0; c < nc; ++c)
                    st[static_cast<size_t>(I) * nc + c] =
                        ints.mp_nuc[off + c] + ints.mp_core[off + c] +
                        C_DDOT(N2, block(I, I), 1, ints.mp_act[off + c].data(), 1);
                for (int J = I + 1; J < n_rep; ++J) {
                    const size_t row = static_cast<size_t>(reks::si_pair_index(I, J, n_rep)) * nc;
                    for (int c = 0; c < nc; ++c)
                        tr[row + c] = C_DDOT(N2, block(I, J), 1, ints.mp_act[off + c].data(), 1);
                }
            }
            off += nc;
        }
    }

    // Charges: pop[b*n_atom + A] = sum_pq rho^(b)_pq g^A_pq over the blocks b, then
    // q_A(I) = Z_A - N_A(core) - pop(I,I) and q_A(I,J) = -pop(I,J). With transition
    // charges every block (I*n_rep+J) enters one DGEMM; without, only the diagonal
    // blocks, rows at stride (n_rep+1) N_act^2.
    // The same contraction over the spin density X = Q (M_S = S, core 0) gives the spin
    // populations s_A(I) = pop(I,I) and s_A(I,J) = pop(I,J).
    const bool pair_charges = tasks.needs(an::kTransitionCharges);
    auto populations_of = [&](const std::vector<double>& X, const std::vector<double>& g,
                              const std::vector<double>* core, bool with_pairs,
                              std::vector<double>& states, std::vector<double>& pairs) {
        const int n_blk = with_pairs ? n_rep * n_rep : n_rep;
        const int lda = static_cast<int>(with_pairs ? N2 : (n_rep + 1) * N2);
        const int diag = with_pairs ? n_rep + 1 : 1;
        const double sign = core ? -1.0 : 1.0;
        std::vector<double> pop(static_cast<size_t>(n_blk) * n_atom);
        C_DGEMM('N', 'T', n_blk, n_atom, static_cast<int>(N2), 1.0,
                const_cast<double*>(X.data()), lda, const_cast<double*>(g.data()),
                static_cast<int>(N2), 0.0, pop.data(), n_atom);
        states.assign(static_cast<size_t>(n_rep) * n_atom, 0.0);
        for (int I = 0; I < n_rep; ++I) {
            const double* pII = &pop[static_cast<size_t>(I) * diag * n_atom];
            for (int A = 0; A < n_atom; ++A)
                states[static_cast<size_t>(I) * n_atom + A] =
                    (core ? ints.Z[A] - (*core)[A] : 0.0) + sign * pII[A];
        }
        if (!with_pairs) return;
        pairs.assign(static_cast<size_t>(n_pairs) * n_atom, 0.0);
        for (int I = 0; I < n_rep; ++I)
            for (int J = I + 1; J < n_rep; ++J) {
                const double* pIJ = &pop[static_cast<size_t>(I * n_rep + J) * n_atom];
                const size_t row = static_cast<size_t>(reks::si_pair_index(I, J, n_rep)) * n_atom;
                for (int A = 0; A < n_atom; ++A) pairs[row + A] = sign * pIJ[A];
            }
    };
    if (tasks.needs(an::kMullikenCharges) || pair_charges)
        populations_of(rho_adiab, ints.gM, &ints.qM_core, pair_charges, out.charges_M,
                       out.tr_charges_M);
    if (tasks.needs(an::kLowdinCharges) || pair_charges)
        populations_of(rho_adiab, ints.gL, &ints.qL_core, pair_charges, out.charges_L,
                       out.tr_charges_L);
    // Spin populations of 2S > 0 states; Lowdin pair-resolved for fragment couplings.
    if (!q_adiab.empty()) {
        std::vector<double> unused;
        if (tasks.needs(an::kMullikenSpins))
            populations_of(q_adiab, ints.gM, nullptr, false, out.spins_M, unused);
        if (tasks.needs(an::kLowdinSpins))
            populations_of(q_adiab, ints.gL, nullptr, tasks.needs(an::kFragmentCouplings),
                           out.spins_L, out.tr_spins_L);
    }

    // Bond indices of the state densities, one state's metric views at a time; a 2S > 0
    // state adds the spin term B[Q].
    if (tasks.needs_bonds()) {
        const size_t n_atom2 = static_cast<size_t>(n_atom) * n_atom;
        out.mayer.assign(static_cast<size_t>(n_rep) * n_atom2, 0.0);
        out.wiberg.assign(static_cast<size_t>(n_rep) * n_atom2, 0.0);
        reks::pop::DensityViews views;
        // B_AB[Q] = tr(Y_A Q Y_B Q), A != B; Y_A = sum_{mu in A} X_mu W_mu^T (Mayer: X = C_act,
        // W = S C_act; Wiberg: X = W = S^1/2 C_act, so Y_A = gL^A).
        std::vector<double> y_mayer, y_wiberg;
        if (!q_adiab.empty()) {
            if (tasks.needs(an::kMayerIndices))
                y_mayer = reks::pop::atom_products(*bv.C_act, *bv.SC_act, ctx.atom_to_ao);
            if (tasks.needs(an::kWibergLowdinIndices))
                y_wiberg = ints.gL.empty() ? reks::pop::atom_products(*bv.HC_act, *bv.HC_act, ctx.atom_to_ao)
                                           : ints.gL;
        }
        auto add_spin = [&](const std::vector<double>& y, const double* q, double* b) {
            if (y.empty()) return;
            const auto bq = reks::pop::active_pair_products(y, q, N_act, n_atom);
            for (size_t ab = 0; ab < n_atom2; ++ab) b[ab] += bq[ab];
        };
        for (int I = 0; I < n_rep; ++I) {
            double* mayer = &out.mayer[I * n_atom2];
            double* wiberg = &out.wiberg[I * n_atom2];
            reks::pop::state_views(bv, block(I, I), views);
            const auto b = reks::pop::bond_indices(views, ctx.ao2atom, n_atom);
            std::copy(b.mayer.begin(), b.mayer.end(), mayer);
            std::copy(b.wiberg.begin(), b.wiberg.end(), wiberg);
            if (q_adiab.empty()) continue;
            const double* q = &q_adiab[(static_cast<size_t>(I) * n_rep + I) * N2];
            add_spin(y_mayer, q, mayer);
            add_spin(y_wiberg, q, wiberg);
        }
    }

    timer_off("REKS: compute_state_properties");
    _ss_csp.release();
    if (ctx.stage_log) ctx.stage_log("state_properties");
    return out;
}

void print_state_transitions(const PropertyContext& ctx, const SIProperties& props,
                             const studio::Cassette& cassette, const SIResult& sir, int n_print) {
    namespace an = reks::analysis;
    const int n_rep = sir.n_prop;
    const bool length = ctx.analysis.wants(an::kTransitionDipole) && !props.trans_dipole.empty();
    const bool velocity = (ctx.analysis.wants(an::kETdmVel) || ctx.analysis.wants(an::kMTdm)) &&
                          !props.vel_dipole.empty();
    if (n_print < 2 || !(length || velocity)) return;
    const int spin2 = cassette_spin2(ctx, cassette);
    const int K = si_cassette_index(ctx.si_cassettes, cassette);
    const int w = pair_label_width(spin2, n_print, K);
    auto norm = [](const std::array<double, 3>& v) {
        return std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    };
    std::string buf;

    // f_len and f_vel carry "*" (gauge_mismatch) when both tables are printed.
    const bool gauge = length && velocity && !props.osc_vel.empty();
    bool flagged = false;
    for (int I = 0; gauge && I < n_print; ++I)
        for (int J = I + 1; J < n_print; ++J) {
            const int idx = reks::si_pair_index(I, J, n_rep);
            flagged = flagged || gauge_mismatch(props.osc_str[idx], props.osc_vel[idx]);
        }

    // Electric transition dipole and length-form oscillator strength.
    if (length) {
        std::string head, body;
        reks::report::append_printf(head, "      %-*s%10s%13s%13s%13s%13s%13s%11s%11s\n", w, "Transition",
                                    "dE [eV]", "lambda [nm]", "mu_x [e a0]", "mu_y [e a0]",
                                    "mu_z [e a0]", "|mu| [e a0]", "|mu| [D]", "f_len");
        reks::report::append_pair_rows(body, n_print, [&](int I, int J) {
            const int idx = reks::si_pair_index(I, J, n_rep);
            const auto& mu = props.trans_dipole[idx];
            const double dE = sir.energies[J] - sir.energies[I];
            reks::report::append_printf(body, "      %-*s%10.3f", w,
                                        reks::report::pair_label(spin2, I, J, K).c_str(),
                                        dE * pc_hartree2ev);
            // lambda = 1e7 / (dE in cm^-1); "-" for a gap that prints as 0.000 eV.
            if (dE * pc_hartree2ev >= 5.0e-4)
                reks::report::append_printf(body, "%13.1f", 1.0e7 / (dE * pc_hartree2wavenumbers));
            else
                reks::report::append_printf(body, "%13s", "-");
            reks::report::append_printf(body, "%13.6f%13.6f%13.6f%13.6f%11.6f%11.5f", mu[0], mu[1],
                                        mu[2], norm(mu), norm(mu) * pc_dipmom_au2debye,
                                        props.osc_str[idx]);
            if (gauge && gauge_mismatch(props.osc_str[idx], props.osc_vel[idx])) body += " *";
            body += '\n';
        });
        const std::string rule = reks::report::fitted_rule(head + body);
        reks::report::append_subsection(
            buf, cassette_title(ctx.si_cassettes, cassette, "Transition dipole moments and oscillator strengths",
                                analysis_tag(ctx.analysis, {an::kTransitionDipole})));
        buf += head + rule + body + rule;
        std::string kind = "Absorption";
        if (spin2 != 0) {
            kind = reks::report::spin_name(spin2);
            kind[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(kind[0])));
            kind += "-" + reks::report::spin_name(spin2) + " absorption";
        }
        reks::report::append_legend(
            buf, kind + " between the printed states. dE = E_J - E_I, lambda = hc/dE; "
                        "mu = <I|mu|J>, mu = -sum_i r_i,\n"
                        "from the unrelaxed transition densities of the model wavefunction "
                        "(adiabatic states); |mu| in e a0 and D;\n"
                        "f_len = 2/3 dE |mu|^2 (dE in Eh) = length-form oscillator strength (bright: f > ~0.01)." +
                     (flagged ? "\n" + std::string(kGaugeFlagLegend) : std::string()));
    }

    // Velocity and magnetic transition moments, velocity-form f and rotatory strength.
    if (velocity) {
        std::string head, body;
        reks::report::append_printf(head, "      %-*s%12s%12s%12s%12s%12s%12s%12s  %12s\n", w,
                                    "Transition", "p_x", "p_y", "p_z", "m_x", "m_y", "m_z", "f_vel",
                                    "R_vel");
        reks::report::append_pair_rows(body, n_print, [&](int I, int J) {
            const int idx = reks::si_pair_index(I, J, n_rep);
            const auto& p = props.vel_dipole[idx];
            const auto& m = props.mag_dipole[idx];
            const double fv = props.osc_vel[idx];
            const bool flag = gauge && gauge_mismatch(props.osc_str[idx], fv);
            reks::report::append_printf(
                body, "      %-*s%12.6f%12.6f%12.6f%12.6f%12.6f%12.6f%12.6f %c%12.6f\n", w,
                reks::report::pair_label(spin2, I, J, K).c_str(), p[0], p[1], p[2], m[0], m[1],
                m[2], fv, flag ? '*' : ' ', props.rot_vel[idx]);
        });
        const std::string rule = reks::report::fitted_rule(head + body);
        reks::report::append_subsection(
            buf, cassette_title(ctx.si_cassettes, cassette,
                                "Velocity-form and magnetic transition moments, rotatory strengths",
                                analysis_tag(ctx.analysis, {an::kETdmVel, an::kMTdm})));
        buf += head + rule + body + rule;
        reks::report::append_legend(
            buf, std::string("p = <I|nabla|J> (momentum operator = -i nabla); m = -(1/2) <I|r x nabla|J> "
                             "= magnetic transition moment (a.u.).\n"
                             "f_vel = 2/(3 dE) |p|^2 = velocity-form oscillator strength; "
                             "f_len is the reported oscillator strength.\n"
                             "R_vel = -(p.m)/dE = rotatory strength (CD, a.u.).") +
                     (flagged ? "\n" + std::string(kGaugeFlagLegend) : std::string()));
    }
    print_text(buf);
}

void print_state_populations(const PropertyContext& ctx, const SIProperties& props,
                             const studio::Cassette& cassette, int n_rep, int n_print) {
    namespace an = reks::analysis;
    const an::Request& tasks = ctx.analysis;
    const bool dipole = tasks.wants(an::kDipole) && !props.perm_dipole.empty();
    const bool quad = tasks.wants(an::kQuadrupole) && !props.quad.empty();
    const bool tr_quad = tasks.wants(an::kTransitionQuadrupole) && !props.tr_quad.empty();
    const bool mulliken = tasks.wants(an::kMullikenCharges) && !props.charges_M.empty();
    const bool lowdin = tasks.wants(an::kLowdinCharges) && !props.charges_L.empty();
    const bool tr_charges = tasks.wants(an::kTransitionCharges) && !props.tr_charges_M.empty();
    const bool mayer = tasks.wants(an::kMayerIndices) && !props.mayer.empty();
    const bool wiberg = tasks.wants(an::kWibergLowdinIndices) && !props.wiberg.empty();
    const bool spins_M = tasks.wants(an::kMullikenSpins) && !props.spins_M.empty();
    const bool spins_L = tasks.wants(an::kLowdinSpins) && !props.spins_L.empty();
    const bool mpole = !props.mpole.empty();
    if (n_print < 1 || !(dipole || quad || tr_quad || mulliken || lowdin || spins_M || spins_L ||
                         tr_charges || mayer || wiberg || mpole))
        return;
    const int n_atom = ctx.molecule->natom();
    const std::vector<std::string> atom = atom_labels(*ctx.molecule);
    const int spin2 = cassette_spin2(ctx, cassette);
    const int K = si_cassette_index(ctx.si_cassettes, cassette);
    const int w = pair_label_width(spin2, n_print, K);
    auto lab = [&](int k) { return reks::report::state_label(spin2, k, K); };
    auto title = [&](const std::string& t, std::initializer_list<an::Task> tag) {
        return cassette_title(ctx.si_cassettes, cassette, t, analysis_tag(tasks, tag));
    };
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { reks::report::append_printf(buf, fmt, args...); };

    std::vector<int> pair_row;
    std::vector<std::string> pair_head;
    reks::report::pair_columns(spin2, n_print, n_rep, pair_row, pair_head, K);

    std::vector<std::string> state_head(n_print);
    for (int k = 0; k < n_print; ++k) state_head[k] = lab(k);

    // Permanent dipoles mu_I and difference dipoles mu_I - mu_0.
    if (dipole) {
        reks::report::append_subsection(buf, title("Dipole moment (unrelaxed state density matrix)", {an::kDipole}));
        append_dipole_table(buf, w, "mu", state_head,
                            {props.perm_dipole.begin(), props.perm_dipole.begin() + n_print});
        if (n_print > 1) {
            std::vector<std::array<double, 3>> d(n_print - 1);
            for (int k = 1; k < n_print; ++k)
                for (int a = 0; a < 3; ++a) d[k - 1][a] = props.perm_dipole[k][a] - props.perm_dipole[0][a];
            buf.push_back('\n');
            append_dipole_table(buf, w, "dmu", {state_head.begin() + 1, state_head.end()}, d);
        }
        reks::report::append_legend(
            buf, "mu = sum_A Z_A R_A - <I|sum_i r_i|I> = permanent dipole of each state (origin 0),\n"
                 "from the unrelaxed state density of the model wavefunction (adiabatic states)" +
                     (n_print > 1 ? ";\ndmu = mu(I) - mu(" + lab(0) + ") = difference dipole." : std::string(".")));
    }

    if (quad) {
        reks::report::append_subsection(buf, title("Quadrupole moment (unrelaxed state density matrix)", {an::kQuadrupole}));
        append_quadrupole_table(buf, w, state_head, {props.quad.begin(), props.quad.begin() + n_print});
        reks::report::append_legend(buf, "Quadrupole moment of each state (e a0^2, origin 0), unrelaxed state density. Q_ij = full\n"
                                         "Cartesian tensor (nuclei + electrons); Q_tl_ij = Q_ij - tr(Q)/3 delta_ij = traceless part.");
    }

    if (tr_quad && n_print > 1) {
        const std::string rule = reks::report::table_rule(w + 6 * 12);
        reks::report::append_subsection(buf, title("Transition second moments", {an::kTransitionQuadrupole}));
        put("      %-*s%12s%12s%12s%12s%12s%12s\n", w, "Transition", "xx", "xy", "xz", "yy", "yz", "zz");
        buf.append(rule);
        reks::report::append_pair_rows(buf, n_print, [&](int I, int J) {
            const auto& q = props.tr_quad[reks::si_pair_index(I, J, n_rep)];
            put("      %-*s%12.6f%12.6f%12.6f%12.6f%12.6f%12.6f\n", w,
                reks::report::pair_label(spin2, I, J, K).c_str(), q[0], q[1], q[2], q[3], q[4],
                q[5]);
        });
        buf.append(rule);
        reks::report::append_legend(buf, "Transition second moment <I|-sum r_i r_j|J> (i, j = x, y, z; e a0^2), trace included.\n"
                                         "Its traceless part governs electric-quadrupole transitions, not contained in f_len.");
    }

    // Multipoles of order l >= 3: states and pairs I < J, components x^a y^b z^c (a + b + c = l)
    // in lexicographic order, the order of props.mpole[l - 3]; pair rows grouped by I.
    std::vector<int> pair_I;
    for (int I = 0; I < n_print; ++I) pair_I.insert(pair_I.end(), n_print - 1 - I, I);
    for (size_t o = 0; o < props.mpole.size(); ++o) {
        const int l = static_cast<int>(o) + 3;
        std::vector<std::string> comp;
        for (int a = l; a >= 0; --a)
            for (int c = 0; c <= l - a; ++c)
                comp.push_back(std::string(a, 'x') + std::string(l - a - c, 'y') + std::string(c, 'z'));
        const int nc = static_cast<int>(comp.size());
        reks::report::append_subsection(
            buf, cassette_title(ctx.si_cassettes, cassette,
                                "State and transition multipole moments of order " + std::to_string(l) +
                                    " (unrelaxed state density matrix)",
                                an::multipole_name(tasks.multipole_order)));
        reks::report::append_value_table(buf, "State", state_head, comp, [&](int k, int c) {
            return props.mpole[o][static_cast<size_t>(k) * nc + c];
        });
        if (n_print > 1) {
            buf.push_back('\n');
            reks::report::append_value_table(
                buf, "Transition", pair_head, comp,
                [&](int p, int c) { return props.tr_mpole[o][static_cast<size_t>(pair_row[p]) * nc + c]; },
                pair_I);
        }
        reks::report::append_legend(
            buf, "Cartesian multipole moment of order " + std::to_string(l) + " (e a0^" + std::to_string(l) +
                     ", origin 0), column x^a y^b z^c (e.g. xxy = x^2 y), trace included:\n"
                     "state M = sum_A Z_A x_A^a y_A^b z_A^c - <I|sum_i x_i^a y_i^b z_i^c|I>" +
                     (n_print > 1 ? "; transition <I|-sum_i x_i^a y_i^b z_i^c|J>." : "."));
    }

    // Changes X(j, r) - X(i, r) between printed states i < j: one table per i, columns
    // Si->Sj; rows with |change| >= change_min (SI_REKS_ANALYSIS_CHANGE_MIN) in some column,
    // smaller changes "-"; a table without such a row is omitted.
    const double change_min = ctx.change_min;
    auto change_table = [&](const char* method, const char* corner,
                            const std::vector<std::string>& labels,
                            const std::function<double(int, int)>& x) {
        if (n_print < 2) return;
        put("\n      %s, change X(Sj) - X(Si); - = |change| < %g; unchanged rows and tables omitted\n",
            method, change_min);
        for (int i = 0; i + 1 < n_print; ++i) {
            std::vector<std::string> head, rows;
            std::vector<int> rows_r;
            for (int j = i + 1; j < n_print; ++j)
                head.push_back(reks::report::pair_label(spin2, i, j, K));
            for (int r = 0; r < static_cast<int>(labels.size()); ++r)
                for (int j = i + 1; j < n_print; ++j)
                    if (std::abs(x(r, j) - x(r, i)) >= change_min) {
                        rows.push_back(labels[r]);
                        rows_r.push_back(r);
                        break;
                    }
            if (rows.empty()) continue;
            reks::report::append_value_table(buf, corner, rows, head, [&](int q, int c) {
                const double d = x(rows_r[q], i + 1 + c) - x(rows_r[q], i);
                return std::abs(d) >= change_min ? d : std::numeric_limits<double>::quiet_NaN();
            });
        }
    };
    auto charges = [&](const char* method, const std::vector<double>& q, bool pairs) {
        put("      %s\n", method);
        reks::report::append_value_table(buf, "Atom", atom, pairs ? pair_head : state_head,
                                         [&](int A, int c) {
                                             const int row = pairs ? pair_row[c] : c;
                                             return q[static_cast<size_t>(row) * n_atom + A];
                                         });
        if (!pairs)
            change_table(method, "Atom", atom,
                         [&](int A, int k) { return q[static_cast<size_t>(k) * n_atom + A]; });
    };
    if (mulliken || lowdin) {
        reks::report::append_subsection(buf, title("Atomic charges (unrelaxed state density matrix)",
                                                   {an::kMullikenCharges, an::kLowdinCharges}));
        if (mulliken) charges("Mulliken", props.charges_M, false);
        if (mulliken && lowdin) buf.push_back('\n');
        if (lowdin) charges("Lowdin", props.charges_L, false);
    }
    if (spins_M || spins_L) {
        reks::report::append_subsection(
            buf, title("Atomic spin populations (unrelaxed state spin density, M_S = S)",
                       {an::kMullikenSpins, an::kLowdinSpins}));
        if (spins_M) charges("Mulliken", props.spins_M, false);
        if (spins_M && spins_L) buf.push_back('\n');
        if (spins_L) charges("Lowdin", props.spins_L, false);
        reks::report::append_legend(
            buf, "Spin population of each atom: s_A = sum_{mu in A} (Q S)_mumu (Mulliken),\n"
                 "(S^1/2 Q S^1/2)_mumu (Lowdin); Q = D^alpha - D^beta of the M_S = S component,\n"
                 "sum_A s_A = 2 M_S; another M_S scales s_A by M_S/S.");
    }
    if (tr_charges && n_print > 1) {
        reks::report::append_subsection(buf, title("Transition charges", {an::kTransitionCharges}));
        charges("Mulliken", props.tr_charges_M, true);
        buf.push_back('\n');
        charges("Lowdin", props.tr_charges_L, true);
        reks::report::append_legend(buf, "Transition charge of each atom for I -> J (e); measures "
                                         "the localization of the transition density.");
    }

    // Bond indices: rows atom pairs with a printed index >= kBondIndexPrintMin in a printed
    // state.
    const size_t n_atom2 = static_cast<size_t>(n_atom) * n_atom;
    std::vector<std::string> bond;
    std::vector<size_t> bond_ab;
    for (int A = 0; A < n_atom && (mayer || wiberg); ++A)
        for (int B = A + 1; B < n_atom; ++B) {
            const size_t ab = static_cast<size_t>(A) * n_atom + B;
            bool shown = false;
            for (int k = 0; k < n_print && !shown; ++k)
                shown = (mayer && props.mayer[k * n_atom2 + ab] >= kBondIndexPrintMin) ||
                        (wiberg && props.wiberg[k * n_atom2 + ab] >= kBondIndexPrintMin);
            if (!shown) continue;
            bond.push_back(atom[A] + "-" + atom[B]);
            bond_ab.push_back(ab);
        }
    if (!bond.empty()) {
        reks::report::append_subsection(buf, title("Bond indices (unrelaxed state density matrix)",
                                                   {an::kMayerIndices, an::kWibergLowdinIndices}));
        // Index table of each printed state, then its state-to-state changes.
        auto bonds = [&](const char* method, const std::vector<double>& x) {
            auto index = [&](int r, int k) { return x[k * n_atom2 + bond_ab[r]]; };
            put("      %s\n", method);
            reks::report::append_value_table(buf, "Bond", bond, state_head, index);
            change_table(method, "Bond", bond, index);
        };
        if (mayer) {
            bonds("Mayer", props.mayer);
            mark_printed(ctx, kPrintedMayer);
        }
        if (mayer && wiberg) buf.push_back('\n');
        if (wiberg) {
            bonds("Wiberg-Lowdin", props.wiberg);
            mark_printed(ctx, kPrintedWiberg);
        }
        std::string min;
        reks::report::append_printf(min, "%.2f", kBondIndexPrintMin);
        const std::string indices = mayer && wiberg ? "Mayer and Wiberg-Lowdin indices"
                                    : mayer         ? "Mayer index"
                                                    : "Wiberg-Lowdin index";
        reks::report::append_legend(
            buf, "Bond order of each atom pair in each state: " + indices + "; pairs with index >= " +
                     min + " in any state.\n" +
                     (cassette_spin2(ctx, cassette) > 0
                          ? "Open shell: B_AB = sum_{mu in A, nu in B} [(D S)_munu (D S)_numu + (Q S)_munu (Q S)_numu] "
                            "(Mayer),\nS^1/2 X S^1/2 in place of X S, X = D, Q (Wiberg-Lowdin); D = D^alpha + D^beta, "
                            "Q = D^alpha - D^beta of the M_S = S component.\n"
                          : "") +
                     "Qualitative for correlated states; compare between states, not with integer bond orders.");
    } else if (mayer || wiberg) {
        reks::report::append_subsection(buf, title("Bond indices (unrelaxed state density matrix)",
                                                   {an::kMayerIndices, an::kWibergLowdinIndices}));
        reks::report::append_printf(buf, "      Bond indices: no pair >= %.2f (none printed)\n",
                                    kBondIndexPrintMin);
    }
    print_text(buf);
}

void register_si_wfn_variables(Wavefunction& wfn, const PropertyContext& ctx, int K,
                               const SIResult& sir, const heff::HeffResult* heff, const SIProperties& props,
                               bool primary_alias, const rdm::DiabaticRdm& rho_diab) {
    const studio::Cassette& sa_cassette = ctx.frame.sa_cassette;
    const int n      = sir.n_states;  // config-space dimension (C/H/S matrices, diabatic RDM)
    const int n_prop = sir.n_prop;    // packing count of the props arrays
    const int n_rep  = sir.n_store;   // stored states: the leading n_rep of props
    if (n < 1) return;

    // q = cassette qualifier; bulk (configuration-space) arrays take it alone, with no unqualified alias.
    const std::string q = report::psivar_qualifier(report::PsivarBlock::Cassette, K);
    auto bulk = [&](SharedMatrix M) { wfn.set_array_variable(M->name(), M); };

    // Arrays carrying the config axis (coefficients, Hamiltonian, overlap, diabatic RDM)
    // scale as O(n^2); exported only with the extended report.
    const bool export_config_space = reports(3);

    // SI eigensystem: every physical root as an array, the stored roots as scalars.
    report::set_qualified_array(wfn, "SSR TOTAL ENERGIES", q, primary_alias,
                                flat_matrix("SSR TOTAL ENERGIES" + q, sir.energies.data(), 1, sir.n_physical));
    for (int I = 0; I < n_rep; ++I) {
        report::set_qualified_scalar(
            wfn, [&](const std::string& x) { return ssr_root(I, x) + " TOTAL ENERGY"; }, q, primary_alias,
            sir.energies[I]);
        if (I > 0)
            report::set_qualified_scalar(
                wfn, [&](const std::string& x) { return ssr_pair(0, I, x) + " EXCITATION ENERGY"; }, q,
                primary_alias, sir.energies[I] - sir.energies[0]);
    }

    if (export_config_space)
        bulk(flat_matrix("SSR CONFIGURATION COEFFICIENTS" + q, sir.coeffs.data(), sir.n_vec, n));
    // The pre-diagonalization H and S: up to kSIMatrixMaxActive active orbitals only.
    if (export_config_space && sa_cassette.n_active_orbitals() <= kSIMatrixMaxActive &&
        sir.hamiltonian.has_pairs()) {
        // SSR CONFIGURATION HAMILTONIAN carries the H_eff correction (SI_REKS_DH); SSR CONFIGURATION DRESSING is
        // the correction alone.
        const heff::ExportedH ex = heff::exported_hamiltonian(sir, heff, true);
        bulk(flat_matrix("SSR CONFIGURATION HAMILTONIAN" + q, ex.H.data(), n, n));
        if (ex.has_D) bulk(flat_matrix("SSR CONFIGURATION DRESSING" + q, ex.D.data(), n, n));

        // S is nonzero only where a catalog pair with a nonempty overlap channel joins two
        // configs; exported as (flat index, value) pairs rather than a dense n x n matrix.
        const reks::BlockedMatrix& S = sir.overlap;
        size_t nnz = 0;
        for (double v : S.data)
            if (v != 0.0) ++nnz;
        auto S_sp = std::make_shared<Matrix>("SSR CONFIGURATION OVERLAP SPARSE" + q,
                                             static_cast<int>(nnz), 2);
        double** dst = S_sp->pointer(0);
        size_t j = 0;
        for (int c = 0; c < S.n_blocks(); ++c) {
            const std::vector<int>& idx = S.blocks[c];
            const int b = static_cast<int>(idx.size());
            const double* const tile = S.tile(c);
            for (int r = 0; r < b; ++r)
                for (int s = 0; s < b; ++s) {
                    const double v = tile[static_cast<size_t>(r) * b + s];
                    if (v == 0.0) continue;
                    // flat index idx[r]*n + idx[s], exact below 2^53
                    dst[j][0] = static_cast<double>(static_cast<size_t>(idx[r]) * n + idx[s]);
                    dst[j][1] = v;
                    ++j;
                }
        }
        bulk(S_sp);
    }

    // State properties (physical states only), atomic units throughout, of the blocks
    // ctx.analysis requests; a block not computed (or a catalog without a diabatic RDM)
    // leaves its members empty.
    namespace an = reks::analysis;
    const an::Request& tasks = ctx.analysis;
    auto stored = [&](an::Task t, const auto& v) { return tasks.wants(t) && !v.empty() && n_rep > 0; };
    // std::array<double, k> rows of a vector are one contiguous run of doubles.
    static_assert(sizeof(std::array<double, 6>) == 6 * sizeof(double) &&
                      sizeof(std::array<double, 3>) == 3 * sizeof(double),
                  "multipole rows must be contiguous");
    auto vec3 = [](const std::vector<std::array<double, 3>>& v) {
        return reinterpret_cast<const double*>(v.data());
    };
    const int n_atom = ctx.molecule->natom();
    auto collection = [&](const std::string& stem, SharedMatrix M) {
        report::set_qualified_array(wfn, stem, q, primary_alias, M);
    };
    auto per_root = [&](const char* prop, const double* v, int nrow, int ncol) {
        set_per_root(wfn, q, primary_alias, prop, v, n_rep, nrow, ncol);
    };

    // Pair arrays are packed upper-triangular over n_prop (si_pair_index); the stored ones
    // hold the pairs of the leading n_rep states, packed over n_rep. The pair (I, J) is read
    // with I the lower state as bra: the electric moment is even under I <-> J, the
    // magnetic/velocity moments and the rotatory strengths odd.
    const std::vector<int> pair_rows = leading_pair_rows(n_rep, n_prop);
    const int n_pairs = static_cast<int>(pair_rows.size());
    // Collection "<stem><q>" (stored pairs x ncol, packed) and "SSR ROOT 0<q> -> ROOT J<q> <prop>" (1 x ncol).
    auto pair_vectors = [&](const std::string& stem, const char* prop, const double* v, int ncol) {
        collection(stem, gathered_rows(stem + q, v, ncol, pair_rows));
        for (int J = 1; J < n_rep; ++J) {
            auto name = [&](const std::string& x) { return ssr_pair(0, J, x) + " " + prop; };
            const size_t row = static_cast<size_t>(reks::si_pair_index(0, J, n_prop));
            report::set_qualified_array(wfn, name, q, primary_alias, flat_matrix(name(q), v + row * ncol, 1, ncol));
        }
    };
    // Collection "<stem><q>" (n_rep x n_rep, M_JI = parity M_IJ, zero diagonal) and the scalars
    // "SSR ROOT 0<q> -> ROOT J<q> <prop>".
    auto pair_scalars = [&](const std::string& stem, const char* prop, const std::vector<double>& v,
                            double parity) {
        auto M = std::make_shared<Matrix>(stem + q, n_rep, n_rep);
        for (int I = 0; I < n_rep; ++I)
            for (int J = I + 1; J < n_rep; ++J) {
                const double x = v[reks::si_pair_index(I, J, n_prop)];
                M->set(0, I, J, x);
                M->set(0, J, I, parity * x);
            }
        collection(stem, M);
        for (int J = 1; J < n_rep; ++J)
            report::set_qualified_scalar(
                wfn, [&](const std::string& x) { return ssr_pair(0, J, x) + " " + prop; }, q, primary_alias,
                v[reks::si_pair_index(0, J, n_prop)]);
    };

    if (stored(an::kDipole, props.perm_dipole)) per_root("DIPOLE", vec3(props.perm_dipole), 1, 3);
    if (n_pairs > 0 && stored(an::kTransitionDipole, props.trans_dipole)) {
        pair_vectors("SSR ELECTRIC TRANSITION DIPOLE MOMENTS (LEN)", "ELECTRIC TRANSITION DIPOLE MOMENT (LEN)",
                     vec3(props.trans_dipole), 3);
        pair_scalars("SSR OSCILLATOR STRENGTHS (LEN)", "OSCILLATOR STRENGTH (LEN)", props.osc_str, 1.0);
    }
    if (n_pairs > 0 && stored(an::kETdmVel, props.vel_dipole)) {
        pair_vectors("SSR ELECTRIC TRANSITION DIPOLE MOMENTS (VEL)", "ELECTRIC TRANSITION DIPOLE MOMENT (VEL)",
                     vec3(props.vel_dipole), 3);
        pair_scalars("SSR OSCILLATOR STRENGTHS (VEL)", "OSCILLATOR STRENGTH (VEL)", props.osc_vel, 1.0);
    }
    if (n_pairs > 0 && stored(an::kMTdm, props.mag_dipole)) {
        pair_vectors("SSR MAGNETIC TRANSITION DIPOLE MOMENTS", "MAGNETIC TRANSITION DIPOLE MOMENT",
                     vec3(props.mag_dipole), 3);
        pair_scalars("SSR ROTATORY STRENGTHS (LEN)", "ROTATORY STRENGTH (LEN)", props.rot_len, -1.0);
        pair_scalars("SSR ROTATORY STRENGTHS (VEL)", "ROTATORY STRENGTH (VEL)", props.rot_vel, -1.0);
    }

    // Quadrupoles packed xx,xy,xz,yy,yz,zz (origin 0), raw Q and Theta = Q - tr(Q)/3 * 1.
    if (stored(an::kQuadrupole, props.quad)) {
        collection("SSR QUADRUPOLES",
                   flat_matrix("SSR QUADRUPOLES" + q, reinterpret_cast<const double*>(props.quad.data()), n_rep, 6));
        std::vector<std::array<double, 6>> theta(n_rep);
        std::transform(props.quad.begin(), props.quad.begin() + n_rep, theta.begin(), traceless);
        collection("SSR TRACELESS QUADRUPOLES",
                   flat_matrix("SSR TRACELESS QUADRUPOLES" + q, reinterpret_cast<const double*>(theta.data()),
                               n_rep, 6));
    }
    if (n_pairs > 0 && stored(an::kTransitionQuadrupole, props.tr_quad))
        collection("SSR TRANSITION QUADRUPOLES",
                   gathered_rows("SSR TRANSITION QUADRUPOLES" + q,
                                 reinterpret_cast<const double*>(props.tr_quad.data()), 6, pair_rows));

    // Orders l >= 3: states [state][comp], pairs [pair][comp], comp in ao_multipoles order.
    for (size_t k = 0; k < props.mpole.size() && n_rep > 0; ++k) {
        const int l = static_cast<int>(k) + 3;
        const int nc = (l + 1) * (l + 2) / 2;
        const std::string states = "SSR " + multipoles_name(l);
        collection(states, flat_matrix(states + q, props.mpole[k].data(), n_rep, nc));
        if (n_pairs > 0) {
            const std::string pairs = "SSR TRANSITION " + multipoles_name(l);
            collection(pairs, gathered_rows(pairs + q, props.tr_mpole[k].data(), nc, pair_rows));
        }
    }

    // Charges [state or pair][atom]; bond indices [state][A * n_atom + B] (B[D] + B[Q] for
    // 2S > 0).
    if (stored(an::kMullikenCharges, props.charges_M))
        per_root("MULLIKEN CHARGES", props.charges_M.data(), 1, n_atom);
    if (stored(an::kLowdinCharges, props.charges_L))
        per_root("LOWDIN CHARGES", props.charges_L.data(), 1, n_atom);
    if (n_pairs > 0 && stored(an::kTransitionCharges, props.tr_charges_M)) {
        pair_vectors("SSR TRANSITION MULLIKEN CHARGES", "TRANSITION MULLIKEN CHARGES", props.tr_charges_M.data(),
                     n_atom);
        pair_vectors("SSR TRANSITION LOWDIN CHARGES", "TRANSITION LOWDIN CHARGES", props.tr_charges_L.data(),
                     n_atom);
    }
    // Spin populations of 2S > 0 states at M_S = S [state][atom].
    if (stored(an::kMullikenSpins, props.spins_M))
        per_root("MULLIKEN SPINS", props.spins_M.data(), 1, n_atom);
    if (stored(an::kLowdinSpins, props.spins_L))
        per_root("LOWDIN SPINS", props.spins_L.data(), 1, n_atom);
    if (stored(an::kMayerIndices, props.mayer))
        per_root("MAYER INDICES", props.mayer.data(), n_atom, n_atom);
    if (stored(an::kWibergLowdinIndices, props.wiberg))
        per_root("WIBERG LOWDIN INDICES", props.wiberg.data(), n_atom, n_atom);

    // Cross-state diabatic 1-RDM rho^(KL) = <K|E_pq|L>, ordered (K != L blocks are not
    // symmetrized; (L,K) is the transpose), K/L over config space. Row j is
    // [flat index (K*n + L)*N_act^2 + p*N_act + q, value], exact in double up to 2^53
    // (far above n^2*N_act^2). Exported nonzeros only; the catalog's declared cells can
    // vanish exactly at a given FON snapshot.
    if (export_config_space && ctx.frame.catalog.has_gamma()) {
        const size_t N2 = static_cast<size_t>(rho_diab.n_active) * rho_diab.n_active;
        size_t nnz = 0;
        for (double v : rho_diab.val)
            if (v != 0.0) ++nnz;
        if (nnz > 0) {
            auto rho_mat = std::make_shared<Matrix>(
                "SSR CONFIGURATION 1-RDMS SPARSE" + q, static_cast<int>(nnz), 2);
            double** dst = rho_mat->pointer(0);
            size_t j = 0;
            for (int k = 0; k < rho_diab.n_si; ++k)
                for (size_t z = rho_diab.row_ptr[k]; z < rho_diab.row_ptr[k + 1]; ++z) {
                    if (rho_diab.val[z] == 0.0) continue;
                    const size_t flat =
                        (static_cast<size_t>(k) * rho_diab.n_si + rho_diab.col_L[z]) * N2 +
                        rho_diab.col_pq[z];
                    dst[j][0] = static_cast<double>(flat);
                    dst[j][1] = rho_diab.val[z];
                    ++j;
                }
            bulk(rho_mat);
        }
    }
}

namespace {

// "<label> <g FON>", "... GEMINALS" and "... ROOT SIGNS" of generation gen over the FON cells `cells` of
// `fons` (fill_fon_columns layout), qualified by the spin sector 2S = spin2, unqualified for run sector 0.
// Rows sized to the widest cell: free occupations n[0..w-2], geminals [scheme, orb_0..orb_{w-1}, family
// root], signs s[0..w-1].
void register_fon_generation(Wavefunction& wfn, const std::string& label, const studio::Cassette& sa_cassette,
                             const studio::FonFamilies& fam, const studio::FONSnapshot& fons, int gen,
                             const std::vector<int>& cells, int s, int spin2) {
    int max_free = 1, max_orb = 2;
    for (int c : cells) {
        const int w = fam.width(gen, c);
        max_free = std::max(max_free, w - 1);
        max_orb  = std::max(max_orb, w);
    }
    const int nc = static_cast<int>(cells.size());
    const std::string stem = label + " " + studio::fon_array_name(gen);
    const std::string q = report::psivar_qualifier(report::PsivarBlock::SpinSector, spin2);
    auto fon  = std::make_shared<Matrix>(stem + q, max_free, nc);
    auto gems = std::make_shared<Matrix>(stem + " GEMINALS" + q, 2 + max_orb, nc);
    auto sign = std::make_shared<Matrix>(stem + " ROOT SIGNS" + q, max_orb, nc);
    report::fill_fon_columns(sa_cassette, fam, fons.layers[gen], gen, cells, *fon, *gems, *sign);
    const bool alias = s == 0;
    report::set_qualified_array(wfn, stem, q, alias, fon);
    report::set_qualified_array(wfn, stem + " GEMINALS", q, alias, gems);
    report::set_qualified_array(wfn, stem + " ROOT SIGNS", q, alias, sign);
}

}  // namespace

void register_sa_fon_wfn_variables(Wavefunction& wfn, const studio::Cassette& sa_cassette,
                                   const studio::FONSnapshot& fons, int s, int spin2) {
    const studio::FonFamilies& fam = sa_cassette.fon_families(s);
    for (int gen = 0; gen < sa_cassette.n_generations(); ++gen) {
        const std::vector<int> cells = fam.column_order(gen, sa_cassette.geminals_active(s, gen));
        if (!cells.empty()) register_fon_generation(wfn, "SA-REKS", sa_cassette, fam, fons, gen, cells, s, spin2);
    }
}

void register_si_fon_wfn_variables(Wavefunction& wfn, const studio::Cassette& sa_cassette,
                                   const studio::FONSnapshot& fons, int s, int spin2) {
    const int ng = sa_cassette.n_geminals();
    const studio::FonFamilies& fam = *fons.families;
    for (int gen = 0; ng > 0 && gen < sa_cassette.n_generations(); ++gen) {
        // Sector s populates only its own generations; skip layers it leaves empty.
        if (static_cast<int>(fons.layers[gen].size()) < ng) continue;
        std::vector<int> cells(fons.layers[gen].size());
        std::iota(cells.begin(), cells.end(), 0);
        register_fon_generation(wfn, "SSR", sa_cassette, fam, fons, gen, fam.column_order(gen, std::move(cells)), s,
                                spin2);
    }
}

StateNaturalOrbitals compute_state_natural(const PropertyContext& ctx,
                                           const studio::Cassette& cassette, const SIResult& sir,
                                           const std::vector<double>& rho_adiab) {
    timer_on("REKS: compute_state_natural");
    ScopedStage _ss_csn(ctx.stage, "state_natural");
    if (sir.n_states < 1 || !ctx.frame.catalog.has_gamma() || rho_adiab.empty()) {
        timer_off("REKS: compute_state_natural");
        return {};
    }
    auto result = reks::naturals::compute(rho_adiab, cassette, sir);
    timer_off("REKS: compute_state_natural");
    _ss_csn.release();
    if (ctx.stage_log) ctx.stage_log("state_natural");
    return result;
}

StateNTO compute_state_nto(const PropertyContext& ctx, const SIResult& sir,
                           const std::vector<double>& rho_adiab) {
    StateNTO out;
    const int n_rep = sir.n_prop;
    const int N = ctx.frame.sa_cassette.n_active_orbitals();
    const size_t N2 = static_cast<size_t>(N) * N;
    if (rho_adiab.empty() || n_rep < 2 || N < 1) return out;
    ScopedStage _ss_nto(ctx.stage, "state_nto");

    out.n_rep = n_rep;
    out.n_trans = n_rep * (n_rep - 1) / 2;
    out.n_active = N;
    out.weights.assign(out.n_trans * static_cast<size_t>(N), 0.0);
    out.norm2.assign(out.n_trans, 0.0);
    out.pr.assign(out.n_trans, 0.0);
    out.holes.assign(out.n_trans * N2, 0.0);
    out.particles.assign(out.n_trans * N2, 0.0);

    auto T = std::make_shared<Matrix>(N, N);
    SharedMatrix U, Vt;
    SharedVector sv;
    std::tie(U, sv, Vt) = T->svd_temps();
    double** u = U->pointer(0);
    double** vt = Vt->pointer(0);
    const double* s = sv->pointer(0);
    // Pairs I < J in row-major order are the rows t = si_pair_index(I, J, n_rep) = 0, 1, ...
    for (int I = 0, t = 0; I < n_rep; ++I) {
        for (int J = I + 1; J < n_rep; ++J, ++t) {
            // T = rho^(IJ) = U diag(s) V^T (Matrix::svd: T = U S Vt):
            // holes U_pk = U(p, k), particles V_qk = Vt(k, q).
            const double* blk = &rho_adiab[static_cast<size_t>(I * n_rep + J) * N2];
            std::copy(blk, blk + N2, T->pointer(0)[0]);
            T->svd(U, sv, Vt);
            double n2 = 0.0, n4 = 0.0;
            for (int k = 0; k < N; ++k) {
                n2 += s[k] * s[k];
                n4 += s[k] * s[k] * s[k] * s[k];
            }
            out.norm2[t] = n2;
            // A structurally zero transition 1-RDM has no weights.
            if (n2 > 0.0) {
                for (int k = 0; k < N; ++k)
                    out.weights[t * static_cast<size_t>(N) + k] = s[k] * s[k] / n2;
                out.pr[t] = n2 * n2 / n4;
            }
            // Canonical pairs: within each group of equal singular values (descending s) the
            // holes go to canonical_span and the particles follow with the same rotation,
            // V <- V (U^T U'); the null space (s below kDegenerateEigen) holds two unrelated
            // bases, each put in canonical_span on its own.
            std::vector<double> hc(N2), pc(N2);
            for (int r = 0; r < N; ++r)
                for (int k = 0; k < N; ++k) {
                    hc[static_cast<size_t>(r) * N + k] = u[r][k];
                    pc[static_cast<size_t>(r) * N + k] = vt[k][r];
                }
            for (int c0 = 0; c0 < N;) {
                int c1 = c0 + 1;
                while (c1 < N && s[c1 - 1] - s[c1] < kDegenerateEigen) ++c1;
                const int m = c1 - c0;
                if (s[c0] < kDegenerateEigen) {
                    canonical_span(hc, N, c0, m);
                    canonical_span(pc, N, c0, m);
                } else {
                    std::vector<double> h_old(hc);
                    canonical_span(hc, N, c0, m);
                    std::vector<double> R(static_cast<size_t>(m) * m, 0.0);
                    for (int a = 0; a < m; ++a)
                        for (int b = 0; b < m; ++b)
                            for (int r = 0; r < N; ++r)
                                R[static_cast<size_t>(a) * m + b] +=
                                    h_old[static_cast<size_t>(r) * N + c0 + a] * hc[static_cast<size_t>(r) * N + c0 + b];
                    for (int r = 0; r < N; ++r) {
                        std::vector<double> row(m, 0.0);
                        for (int b = 0; b < m; ++b)
                            for (int a = 0; a < m; ++a)
                                row[b] += pc[static_cast<size_t>(r) * N + c0 + a] * R[static_cast<size_t>(a) * m + b];
                        for (int b = 0; b < m; ++b) pc[static_cast<size_t>(r) * N + c0 + b] = row[b];
                    }
                }
                c0 = c1;
            }
            std::copy(hc.begin(), hc.end(), &out.holes[t * N2]);
            std::copy(pc.begin(), pc.end(), &out.particles[t * N2]);
        }
    }
    _ss_nto.release();
    if (ctx.stage_log) ctx.stage_log("state_nto");
    return out;
}

void print_state_nto(const PropertyContext& ctx, const StateNTO& nto,
                     const std::vector<pop::ExcitonDescriptors>& exc,
                     const studio::Cassette& cassette, int n_print) {
    if (nto.n_trans < 1 || exc.empty() || n_print < 2) return;
    mark_printed(ctx, kPrintedNto);
    const int N = nto.n_active;
    const int n_show = std::min(N, kNtoPrintWeights);
    const int spin2 = cassette_spin2(ctx, cassette);
    const int K = si_cassette_index(ctx.si_cassettes, cassette);
    const int w = pair_label_width(spin2, n_print, K);
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { reks::report::append_printf(buf, fmt, args...); };
    const std::string rule = reks::report::table_rule(w + 11 * (n_show + 2));
    reks::report::append_subsection(
        buf, cassette_title(ctx.si_cassettes, cassette,
                            "Natural transition orbitals (NTO): weights and participation ratios",
                            analysis_tag(ctx.analysis, {analysis::kNto})));
    put("      %-*s", w, "Transition");
    for (int k = 0; k < n_show; ++k) put("%11s", ("w_" + std::to_string(k + 1)).c_str());
    put("%11s%11s\n", "PR", "Omega");
    buf.append(rule);
    bool dashed = false;
    std::string omega_min;
    reks::report::append_printf(omega_min, "%g", kOrbitalPictureOmegaMin);
    reks::report::append_pair_rows(buf, n_print, [&](int I, int J) {
        const int t = reks::si_pair_index(I, J, nto.n_rep);
        const double omega = exc[t].moments[reks::pop::kExcOmega];
        put("      %-*s", w, reks::report::pair_label(spin2, I, J, K).c_str());
        if (omega < kOrbitalPictureOmegaMin) {
            for (int k = 0; k < n_show; ++k) put("%11s", "-");
            put("%11s", "-");
            dashed = true;
        } else {
            for (int k = 0; k < n_show; ++k) put("%11.6f", nto.weights[static_cast<size_t>(t) * N + k]);
            put("%11.6f", nto.pr[t]);
        }
        put("%11.6f\n", omega);
    });
    buf.append(rule);
    reks::report::append_legend(
        buf, "NTO decomposition of each transition into hole -> electron orbital pairs.\n"
             "w_1..w_" + std::to_string(n_show) + " = weights of the leading NTO pairs; PR = participation ratio;\n"
             "PR ~ 1 = transition dominated by one NTO pair, larger PR = transition distributed over several pairs.\n"
             "Omega = (1/2) sum_pq T_pq^2, T_pq = <I|E_pq|J>, a measure of the magnitude\n"
             "of the one-electron transition density." +
             std::string(dashed ? "\n- = Omega < " + omega_min + ", NTO decomposition not meaningful." : ""));
    print_text(buf);
}

void register_nto_wfn_variables(Wavefunction& wfn, int K, const StateNTO& nto, int n_store,
                                const SharedMatrix& C_act, bool primary_alias) {
    const std::vector<int> pairs = leading_pair_rows(std::min(n_store, nto.n_rep), nto.n_rep);
    if (pairs.empty()) return;
    const int N = nto.n_active;
    const size_t N2 = static_cast<size_t>(N) * N;
    const std::string q = report::psivar_qualifier(report::PsivarBlock::Cassette, K);

    report::set_qualified_array(wfn, "SSR NTO WEIGHTS", q, primary_alias,
                                gathered_rows("SSR NTO WEIGHTS" + q, nto.weights.data(), N, pairs));

    // AO-sized: the cassette-qualified name alone.
    auto to_ao = [&](const std::string& name, const double* X) {
        wfn.set_array_variable(name, ao_columns(name, C_act, X, N));
    };
    const int m = std::min(n_store, nto.n_rep);
    for (int I = 0; I < m; ++I) {
        for (int J = I + 1; J < m; ++J) {
            const size_t t = static_cast<size_t>(reks::si_pair_index(I, J, nto.n_rep));
            to_ao(ssr_pair(I, J, q) + " NTO HOLES", &nto.holes[t * N2]);
            to_ao(ssr_pair(I, J, q) + " NTO PARTICLES", &nto.particles[t * N2]);
        }
    }
}

void print_state_natural(const PropertyContext& ctx, const StateNaturalOrbitals& nos, int K,
                         const studio::Cassette& cassette, int n_print) {
    const int n_rep = nos.n_states;
    const int N    = nos.n_active;
    if (n_rep < 1 || N < 1) return;
    const int spin2 = cassette_spin2(ctx, cassette);

    // Natural orbital a (descending occupation, NO a+1) = column a of the state's block, over
    // the active MOs p = a, b, ... Rows are ordered so the dominant coefficients sit on the
    // diagonal: (MO p, NO a) cells are claimed by decreasing |C_pa| (ties in row-major order),
    // row p shows the NO claimed with MO p; the occ header follows the row order.
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { reks::report::append_printf(buf, fmt, args...); };
    reks::report::append_subsection(
        buf, cassette_title(ctx.si_cassettes, cassette,
                            "Natural occupation numbers and natural orbitals of the active space",
                            analysis_tag(ctx.analysis, {analysis::kNoOccupations})));
    const std::string rule = std::string(8, ' ') + std::string(8 + 12 * N, '-') + "\n";
    std::vector<int> cells(static_cast<size_t>(N) * N), order(N);
    std::vector<char> no_taken(N);
    for (int k = 0; k < n_print; ++k) {
        const double* C = &nos.orbitals[static_cast<size_t>(k) * N * N];
        std::iota(cells.begin(), cells.end(), 0);
        std::stable_sort(cells.begin(), cells.end(),
                         [&](int x, int y) { return std::abs(C[x]) > std::abs(C[y]); });
        std::fill(order.begin(), order.end(), -1);
        std::fill(no_taken.begin(), no_taken.end(), 0);
        for (int cell : cells) {
            const int p = cell / N, a = cell % N;
            if (order[p] < 0 && !no_taken[a]) {
                order[p] = a;
                no_taken[a] = 1;
            }
        }
        put("%s      %s\n", k ? "\n" : "", reks::report::state_label(spin2, k, K).c_str());
        put("        %-8s", "occ");
        for (int r = 0; r < N; ++r) put("%12.6f", nos.occupations[static_cast<size_t>(k) * N + order[r]]);
        buf.push_back('\n');
        buf += rule;
        for (int r = 0; r < N; ++r) {
            const int a = order[r];
            put("        %-8s", ("NO " + std::to_string(a + 1)).c_str());
            for (int p = 0; p < N; ++p) put("%10.4f %s", C[p * N + a], reks::report::orbital_label(p).c_str());
            buf.push_back('\n');
        }
    }
    buf.push_back('\n');
    reks::report::append_legend(buf, "occ = natural occupation; NO k = natural orbital k, expansion coefficients over the active MOs.");
    print_text(buf);

    if (!reports(4)) return;
    // Integrity: trace = n_act_e, asym ~ 1e-14, occ in [0,2].
    outfile->Printf("\n    Integrity check (cassette %d)\n", K);
    outfile->Printf("    ---------------\n");
    const double n_act_e = static_cast<double>(ctx.frame.sa_cassette.n_electrons());
    for (int k = 0; k < n_rep; ++k) {
        double trace = 0.0;
        for (int p = 0; p < N; ++p) trace += nos.rdm[k * N * N + p * N + p];

        double max_asym = 0.0;
        for (int p = 0; p < N; ++p) {
            for (int q = p + 1; q < N; ++q) {
                const double a = nos.rdm[k * N * N + p * N + q];
                const double b = nos.rdm[k * N * N + q * N + p];
                max_asym = std::max(max_asym, std::abs(a - b));
            }
        }

        double n_min = +2.0, n_max = -1.0;
        for (int alpha = 0; alpha < N; ++alpha) {
            n_min = std::min(n_min, nos.occupations[k * N + alpha]);
            n_max = std::max(n_max, nos.occupations[k * N + alpha]);
        }

        outfile->Printf("      state %2d: trace=%.10f (expect %.1f)  asym=%.2e  "
                        "n in [%+0.4f, %+0.4f]\n",
                        k, trace, n_act_e, max_asym, n_min, n_max);
    }
    outfile->Printf("    ---------------\n");
}

void register_natural_wfn_variables(Wavefunction& wfn, int K, const StateNaturalOrbitals& nos, int n_store,
                                    const SharedMatrix& C_act, bool primary_alias) {
    const int n_rep = std::min(n_store, nos.n_states);
    const int N     = nos.n_active;
    if (n_rep < 1 || N < 1) return;

    const std::string q = report::psivar_qualifier(report::PsivarBlock::Cassette, K);
    const size_t N2 = static_cast<size_t>(N) * N;

    set_per_root(wfn, q, primary_alias, "NATURAL OCCUPATIONS", nos.occupations.data(), n_rep, 1, N);
    // Per state, qualified only: U^(k) (active basis, row-major N x N) and C_act U^(k) (AO).
    for (int k = 0; k < n_rep; ++k) {
        const double* U_k = &nos.orbitals[k * N2];
        const std::string active = ssr_root(k, q) + " ACTIVE NATURAL ORBITALS";
        wfn.set_array_variable(active, flat_matrix(active, U_k, N, N));
        const std::string ao = ssr_root(k, q) + " NATURAL ORBITALS";
        wfn.set_array_variable(ao, ao_columns(ao, C_act, U_k, N));
    }
}

void register_density_wfn_variables(Wavefunction& wfn, int K, const std::vector<double>& rho_adiab,
                                    const std::vector<double>& q_adiab, int n_prop,
                                    int n_store, int N_act, bool primary_alias) {
    const int n_rep = std::min(n_store, n_prop);
    const int N = N_act;
    if (rho_adiab.empty() || n_rep < 1 || N < 1) return;
    const size_t N2 = static_cast<size_t>(N) * N;
    const std::string q = report::psivar_qualifier(report::PsivarBlock::Cassette, K);

    // Spin density Q^(k) of a 2S > 0 state at M_S = S = block (k, k), row-major N x N.
    if (!q_adiab.empty())
        for (int k = 0; k < n_rep; ++k) {
            auto name = [&](const std::string& x) { return ssr_root(k, x) + " ACTIVE SPIN 1-RDM"; };
            report::set_qualified_array(wfn, name, q, primary_alias,
                                        flat_matrix(name(q), &q_adiab[(static_cast<size_t>(k) * n_prop + k) * N2],
                                                    N, N));
        }

    // Adiabatic 1-RDM rho^(IJ) = <I|E_pq|J> (bra I; the (J,I) block is the transpose,
    // off-diagonal blocks are not symmetrized): rows I*n_rep+J, cols p*N+q, gathered
    // from rdm::adiabatic's blocks I*n_prop+J; the state density rho^(k) is row k*n_rep+k.
    std::vector<int> blocks;
    blocks.reserve(static_cast<size_t>(n_rep) * n_rep);
    for (int I = 0; I < n_rep; ++I)
        for (int J = 0; J < n_rep; ++J) blocks.push_back(I * n_prop + J);
    const std::string adiab = "SSR ACTIVE 1-RDMS" + q;
    wfn.set_array_variable(adiab, gathered_rows(adiab, rho_adiab.data(), static_cast<int>(N2), blocks));
}

void print_state_radical(const PropertyContext& ctx, const naturals::RadicalIndices& rad,
                         const studio::Cassette& cassette, int n_print) {
    const int n = std::min(n_print, rad.n_states);
    if (n < 1) return;
    mark_printed(ctx, kPrintedRadical);
    const int spin2 = cassette_spin2(ctx, cassette);
    const int K = si_cassette_index(ctx.si_cassettes, cassette);
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { reks::report::append_printf(buf, fmt, args...); };
    const std::string rule = reks::report::table_rule(8 + 12 * reks::naturals::kRadColumns);
    reks::report::append_subsection(buf, cassette_title(ctx.si_cassettes, cassette, "Radical character",
                                                        analysis_tag(ctx.analysis, {analysis::kRadical})));
    put("      %-8s%12s%12s%12s%12s%12s\n", "State", "y0", "y1", "N_D", "N_U", "N_U,nl");
    buf.append(rule);
    for (int k = 0; k < n; ++k) {
        const double* r = &rad.indices[static_cast<size_t>(k) * reks::naturals::kRadColumns];
        put("      %-8s", reks::report::state_label(spin2, k, K).c_str());
        for (int c = 0; c < reks::naturals::kRadColumns; ++c) {
            if (c < reks::naturals::kRadND && c >= rad.n_y)
                put("%12s", "-");
            else
                put("%12.6f", r[c]);
        }
        buf.push_back('\n');
    }
    buf.append(rule);
    const std::string y_dash = rad.n_y == 1   ? "- in y1 = no LUNO+1 in the active space.\n"
                               : rad.n_y == 0 ? "- in y0, y1 = no LUNO in the active space.\n"
                                              : "";
    reks::report::append_legend(buf, "Radical character of each state. y0, y1 = diradical/tetraradical indices\n"
                                     "from the LUNO/LUNO+1 occupations (0 = closed shell, 1 = pure radical).\n" +
                                         y_dash +
                                         "N_D, N_U, N_U,nl = effective number of unpaired electrons, sums over the\n"
                                         "active natural orbitals: N_D = sum occ(2-occ) (Takatsuka-Fueno-Yamaguchi),\n"
                                         "N_U = sum min(occ, 2-occ) (Head-Gordon, linear), N_U,nl = sum occ^2 (2-occ)^2\n"
                                         "(Head-Gordon, nonlinear)." +
                                         (spin2 > 0 ? "\n2S > 0: the spin-unpaired electrons count too (N_D >= N_U >= 2S); "
                                                      "a LUNO opened by the spin gives y ~ 1."
                                                    : ""));
    print_text(buf);
}

void register_radical_wfn_variables(Wavefunction& wfn, int K, const naturals::RadicalIndices& rad, int n_store,
                                    bool primary_alias) {
    const int m = std::min(n_store, rad.n_states);
    const std::string q = report::psivar_qualifier(report::PsivarBlock::Cassette, K);
    set_per_root(wfn, q, primary_alias, "RADICAL INDICES", rad.indices.data(), m, 1, reks::naturals::kRadColumns);
    set_per_root(wfn, q, primary_alias, "UNPAIRED ATOMIC POPULATIONS", rad.unpaired.data(), m, 1, rad.n_atom);
}

std::vector<pop::ExcitonDescriptors> compute_state_exciton(const PropertyContext& ctx,
                                                           const SIResult& sir,
                                                           const std::vector<double>& rho_adiab,
                                                           const PropertyIntegralCache& ints,
                                                           const std::vector<int>& atom_fragment) {
    std::vector<reks::pop::ExcitonDescriptors> out;
    const int n_rep = sir.n_prop;
    const int N = ctx.frame.sa_cassette.n_active_orbitals();
    const size_t N2 = static_cast<size_t>(N) * N;
    if (rho_adiab.empty() || n_rep < 2 || N < 1) return out;
    ScopedStage _ss_exc(ctx.stage, "state_exciton");
    const int n_frag = atom_fragment.empty() ? 1 : ctx.molecule->nfragments();
    std::vector<double> delta(N2);
    // Fragment populations of each state, pops[I * n_frag + F], for dN_F of every pair.
    std::vector<double> pops;
    if (n_frag >= 2) {
        pops.resize(static_cast<size_t>(n_rep) * n_frag);
        for (int I = 0; I < n_rep; ++I) {
            const std::vector<double> p = reks::pop::fragment_populations(
                &rho_adiab[static_cast<size_t>(I * n_rep + I) * N2], N, ints.gL, atom_fragment, n_frag);
            std::copy(p.begin(), p.end(), pops.begin() + static_cast<size_t>(I) * n_frag);
        }
    }
    auto pop_of = [&](int I) { return pops.empty() ? nullptr : &pops[static_cast<size_t>(I) * n_frag]; };
    out.reserve(static_cast<size_t>(n_rep) * (n_rep - 1) / 2);
    // Pairs I < J in row-major order: entry si_pair_index(I, J, n_rep).
    for (int I = 0; I < n_rep; ++I) {
        const double* rhoII = &rho_adiab[static_cast<size_t>(I * n_rep + I) * N2];
        for (int J = I + 1; J < n_rep; ++J) {
            // T = rho^(IJ) (block I * n_rep + J), Delta = rho^(JJ) - rho^(II).
            const double* T = &rho_adiab[static_cast<size_t>(I * n_rep + J) * N2];
            const double* rhoJJ = &rho_adiab[static_cast<size_t>(J * n_rep + J) * N2];
            for (size_t pq = 0; pq < N2; ++pq) delta[pq] = rhoJJ[pq] - rhoII[pq];
            out.push_back(reks::pop::exciton_descriptors(T, delta.data(), N, ints.gL, ints.d_act,
                                                         ints.q_act, atom_fragment, n_frag,
                                                         pop_of(I), pop_of(J)));
        }
    }
    _ss_exc.release();
    if (ctx.stage_log) ctx.stage_log("state_exciton");
    return out;
}

void print_state_exciton(const PropertyContext& ctx,
                         const std::vector<pop::ExcitonDescriptors>& exc, int n_rep,
                         const studio::Cassette& cassette, int n_print,
                         const std::vector<int>& atom_fragment, const std::string& fragment_skip) {
    if (exc.empty() || n_print < 2) return;
    mark_printed(ctx, kPrintedExciton);
    const int spin2 = cassette_spin2(ctx, cassette);
    const int K = si_cassette_index(ctx.si_cassettes, cassette);
    const int w = pair_label_width(spin2, n_print, K);
    const std::string tag = analysis_tag(ctx.analysis, {analysis::kExciton});
    auto title = [&](const std::string& t) { return cassette_title(ctx.si_cassettes, cassette, t, tag); };
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { reks::report::append_printf(buf, fmt, args...); };

    std::vector<int> entry;
    std::vector<std::string> head;
    reks::report::pair_columns(spin2, n_print, n_rep, entry, head, K);

    std::string rule = reks::report::table_rule(w + 6 * 10);
    reks::report::append_subsection(buf, title("Exciton descriptors"));
    put("      %-*s%10s%10s%10s%10s%10s%10s\n", w, "Transition", "d_h->e", "sigma_h", "sigma_e", "d_exc",
        "R_eh", "p_prom");
    buf.append(rule);
    bool dashed = false;
    std::string omega_min;
    reks::report::append_printf(omega_min, "%g", kOrbitalPictureOmegaMin);
    reks::report::append_pair_rows(buf, n_print, [&](int I, int J) {
        const auto& e = exc[reks::si_pair_index(I, J, n_rep)];
        put("      %-*s", w, reks::report::pair_label(spin2, I, J, K).c_str());
        const bool shown = e.defined && e.moments[reks::pop::kExcOmega] >= kOrbitalPictureOmegaMin;
        dashed = dashed || !shown;
        for (int c = reks::pop::kExcDhe; c < reks::pop::kExcPromotion; ++c) {
            if (shown)
                put("%10.4f", e.moments[c]);
            else
                put("%10s", "-");
        }
        put("%10.4f\n", e.moments[reks::pop::kExcPromotion]);
    });
    buf.append(rule);
    reks::report::append_legend(
        buf, "Exciton descriptors (a0): d_h->e = hole-electron centroid distance\n"
             "(large = stronger charge-transfer character); sigma_h/e = hole/electron sizes;\n"
             "d_exc = rms electron-hole separation; R_eh = hole-electron correlation (-1..1);\n"
             "p_prom = number of electrons promoted I -> J." +
             std::string(dashed ? "\n- = Omega < " + omega_min + ", descriptors not meaningful." : ""));

    // Populations: rows atoms (or fragments), columns pairs.
    auto populations = [&](const char* label, const char* corner,
                           const std::vector<std::string>& rows,
                           const std::vector<double> reks::pop::ExcitonDescriptors::*field) {
        put("      %s\n", label);
        reks::report::append_value_table(buf, corner, rows, head,
                                         [&](int A, int c) { return (exc[entry[c]].*field)[A]; });
    };
    const std::vector<std::string> atom = atom_labels(*ctx.molecule);
    reks::report::append_subsection(buf, title("Hole and electron populations"));
    populations("Hole h_A", "Atom", atom, &reks::pop::ExcitonDescriptors::hole_atoms);
    buf.push_back('\n');
    populations("Electron e_A", "Atom", atom, &reks::pop::ExcitonDescriptors::particle_atoms);
    std::string legend = "Hole (h_A) and electron (e_A) populations of the transition per atom (Lowdin):\n"
                         "origin and destination of the excited electron; each column sums to Omega of the NTO table.";
    if (!fragment_skip.empty())
        legend += "\nCT fragment descriptors not computed: " + fragment_skip +
                  " (atom-resolved Omega_AB stored as variables).";
    reks::report::append_legend(buf, legend);

    if (has_fragments(exc)) {
        mark_printed(ctx, kPrintedFragmentCt);
        const int n_frag = ctx.molecule->nfragments();
        // "F1 = atoms 1-6, F2 = atoms 7-12": 1-based atom runs of each fragment.
        std::string where;
        for (int F = 0; F < n_frag; ++F) {
            std::string runs;
            const int n_atom = static_cast<int>(atom_fragment.size());
            for (int A = 0; A < n_atom;) {
                if (atom_fragment[A] != F) {
                    ++A;
                    continue;
                }
                int B = A;
                while (B + 1 < n_atom && atom_fragment[B + 1] == F) ++B;
                runs += (runs.empty() ? "" : ",") + std::to_string(A + 1) +
                        (B > A ? "-" + std::to_string(B + 1) : "");
                A = B + 1;
            }
            where += (F ? ", F" : "F") + std::to_string(F + 1) + " = atoms " + runs;
        }

        // q_moved (14 wide), the CT column (kFragCT, 16 wide under its longer head), then the
        // rest; the Omega-normalized columns are "-" below kOrbitalPictureOmegaMin.
        static_assert(reks::pop::kFragCT == 0, "CT is the first fragment column");
        std::string ct_head, ct_body;
        reks::report::append_printf(ct_head, "      %-*s%14s%16s%10s%10s%10s%10s%10s\n", w,
                                    "Transition", "q_moved [e]", "CT", "PR_h", "PR_e", "PR",
                                    "DEL", "POS");
        reks::report::append_pair_rows(ct_body, n_print, [&](int I, int J) {
            const auto& e = exc[reks::si_pair_index(I, J, n_rep)];
            reks::report::append_printf(ct_body, "      %-*s", w,
                                        reks::report::pair_label(spin2, I, J, K).c_str());
            // q_moved = sum_F max(0, dN_F), dN_F = pop_F(J) - pop_F(I).
            double moved = 0.0;
            for (double dn : e.charge_fragments) moved += std::max(0.0, dn);
            reks::report::append_printf(ct_body, "%14.6f", moved);
            const bool shown = e.defined && e.moments[reks::pop::kExcOmega] >= kOrbitalPictureOmegaMin;
            if (e.fragment.empty() || !shown) {
                reks::report::append_printf(ct_body, "%16s", "-");
                for (int c = 1; c < reks::pop::kFragColumns; ++c)
                    reks::report::append_printf(ct_body, "%10s", "-");
            } else {
                reks::report::append_printf(ct_body, "%16.6f", e.fragment[0]);
                for (int c = 1; c < reks::pop::kFragColumns; ++c)
                    reks::report::append_printf(ct_body, "%10.6f", e.fragment[c]);
            }
            ct_body.push_back('\n');
        });
        rule = reks::report::fitted_rule(ct_head + ct_body);
        reks::report::append_subsection(buf, title("Fragments: charge-transfer descriptors"));
        buf += ct_head + rule + ct_body + rule;
        reks::report::append_legend(
            buf, "q_moved = sum_F max(0, dN_F) (e) = charge transferred between fragments from I to J;\n"
                 "dN_F = Lowdin population of F in (J - I). CT = TheoDORE CT number: fraction of\n"
                 "the excitation with hole and electron on different fragments (both directions summed).\n"
                 "PR_h, PR_e, PR, DEL = participation ratios for hole, electron, both, and exciton delocalization.\n"
                 "POS = fragment where the excitation is localized (1 = F1, 2 = F2, ...).\n" +
                 where + ".");

        std::vector<std::string> frag(n_frag);
        for (int F = 0; F < n_frag; ++F) frag[F] = "F" + std::to_string(F + 1);
        reks::report::append_subsection(buf, title("Fragments: hole and electron populations"));
        populations("Hole h_F", "Fragment", frag, &reks::pop::ExcitonDescriptors::hole_fragments);
        buf.push_back('\n');
        populations("Electron e_F", "Fragment", frag,
                    &reks::pop::ExcitonDescriptors::particle_fragments);
        buf.push_back('\n');
        put("      %s\n", "Net dN_F");
        reks::report::append_value_table(buf, "Fragment", frag, head, [&](int F, int c) {
            return exc[entry[c]].charge_fragments[F];
        });
        reks::report::append_legend(buf, "h_F, e_F = hole and electron populations of the "
                                         "transition density (Lowdin).");
    }
    print_text(buf);
}

void register_exciton_wfn_variables(Wavefunction& wfn, int K,
                                    const std::vector<pop::ExcitonDescriptors>& exc, int n_rep,
                                    int n_store, const SharedMatrix& C_act, bool primary_alias) {
    // exc is packed over the pairs of n_rep states; the stored pairs are those of the
    // leading n_store states.
    const int m = std::min(n_store, n_rep);
    const std::vector<int> pairs = leading_pair_rows(m, n_rep);
    if (exc.empty() || pairs.empty()) return;
    const int n_trans = static_cast<int>(pairs.size());
    const int N = static_cast<int>(exc.front().delta_eigenvalues.size());
    const size_t n_atom2 = exc.front().omega_atoms.size();
    const int n_atom = static_cast<int>(exc.front().hole_atoms.size());
    const int n_frag = static_cast<int>(exc.front().hole_fragments.size());
    const bool fragments = has_fragments(exc);
    const std::string q = report::psivar_qualifier(report::PsivarBlock::Cassette, K);
    auto record = [&](const std::string& stem, const double* v, int ncol) {
        report::set_qualified_array(wfn, stem, q, primary_alias, flat_matrix(stem + q, v, n_trans, ncol));
    };

    std::vector<double> mom(static_cast<size_t>(n_trans) * reks::pop::kExcColumns);
    std::vector<double> frag(static_cast<size_t>(n_trans) * reks::pop::kFragColumns, 0.0);
    std::vector<double> om(n_trans * n_atom2);
    std::vector<double> ev(static_cast<size_t>(n_trans) * N);
    for (int t = 0; t < n_trans; ++t) {
        const auto& e = exc[pairs[t]];
        std::copy(e.moments.begin(), e.moments.end(), &mom[static_cast<size_t>(t) * reks::pop::kExcColumns]);
        if (!e.fragment.empty())
            std::copy(e.fragment.begin(), e.fragment.end(), &frag[static_cast<size_t>(t) * reks::pop::kFragColumns]);
        std::copy(e.omega_atoms.begin(), e.omega_atoms.end(), &om[t * n_atom2]);
        std::copy(e.delta_eigenvalues.begin(), e.delta_eigenvalues.end(), &ev[static_cast<size_t>(t) * N]);
    }
    record("SSR EXCITON DESCRIPTORS", mom.data(), reks::pop::kExcColumns);
    record("SSR DIFFERENCE DENSITY EIGENVALUES", ev.data(), N);
    if (fragments) record("SSR CT FRAGMENT DESCRIPTORS", frag.data(), reks::pop::kFragColumns);
    // Rows = pairs, columns = atom pairs (n_atom^2): bulk, qualified only.
    {
        const std::string name = "SSR CT OMEGA ATOMS" + q;
        wfn.set_array_variable(name, flat_matrix(name, om.data(), n_trans, static_cast<int>(n_atom2)));
    }

    // Rows = pairs, columns = atoms (or fragments): one field of every entry; qualified only.
    auto rows_of = [&](const std::string& stem,
                       const std::vector<double> reks::pop::ExcitonDescriptors::*field, int ncol) {
        auto M = std::make_shared<Matrix>(stem + q, n_trans, ncol);
        for (int t = 0; t < n_trans; ++t)
            std::copy((exc[pairs[t]].*field).begin(), (exc[pairs[t]].*field).end(),
                      M->pointer(0)[t]);
        wfn.set_array_variable(M->name(), M);
    };
    rows_of("SSR EXCITON HOLE POPULATIONS", &reks::pop::ExcitonDescriptors::hole_atoms, n_atom);
    rows_of("SSR EXCITON PARTICLE POPULATIONS", &reks::pop::ExcitonDescriptors::particle_atoms, n_atom);
    if (n_frag >= 2) {
        rows_of("SSR CT FRAGMENT HOLE POPULATIONS", &reks::pop::ExcitonDescriptors::hole_fragments,
                n_frag);
        rows_of("SSR CT FRAGMENT PARTICLE POPULATIONS",
                &reks::pop::ExcitonDescriptors::particle_fragments, n_frag);
    }

    // AO natural difference orbitals C_act V of every pair, columns by ascending eigenvalue.
    for (int I = 0, t = 0; I < m; ++I) {
        for (int J = I + 1; J < m; ++J, ++t) {
            const std::string name = ssr_pair(I, J, q) + " NDO";
            wfn.set_array_variable(name, ao_columns(name, C_act, exc[pairs[t]].delta_eigenvectors.data(), N));
        }
    }
}

void print_fragment_couplings(const PropertyContext& ctx,
                              const std::vector<pop::FragmentCouplings>& cpl,
                              const studio::Cassette& cassette, int n_print) {
    if (cpl.empty() || n_print < 2) return;
    const int spin2 = cassette_spin2(ctx, cassette);
    const int K = si_cassette_index(ctx.si_cassettes, cassette);
    // A coupling is symmetric in its two states: nac_label form "S0/S1".
    auto pair = [&](int m, int n) { return reks::report::nac_label(spin2, m, n, K); };
    const int w = std::max(10, static_cast<int>(pair(n_print - 2, n_print - 1).size()) + 2);
    std::string lim;
    reks::report::append_printf(lim, "%g", kFragmentContrastMin);
    std::string buf;
    auto put = [&](const char* fmt, auto... args) { reks::report::append_printf(buf, fmt, args...); };
    // A V_F is printed when it is defined and its contrast |D_mm - D_nn| reaches
    // kFragmentContrastMin; each partition is decided separately.
    auto shown = [](double v, double contrast) {
        return std::isfinite(v) && contrast >= kFragmentContrastMin;
    };
    auto value = [&](double v, double contrast) {
        if (shown(v, contrast)) {
            put("%18.6f%20.3f", v, v * pc_hartree2ev * 1000.0);
        } else {
            put("%18s%20s", "-", "-");
        }
    };
    // Table lines of the pairs in `pairs` (m < n, grouped by m with a blank line between
    // groups): header, rule, rows, rule.
    auto table = [&](const std::string& head, const std::vector<std::pair<int, int>>& pairs,
                     const std::function<void(int, int)>& cells) {
        std::string rows;
        std::swap(buf, rows);
        for (size_t t = 0; t < pairs.size(); ++t) {
            if (t > 0 && pairs[t].first != pairs[t - 1].first) buf.push_back('\n');
            put("      %-*s", w, pair(pairs[t].first, pairs[t].second).c_str());
            cells(pairs[t].first, pairs[t].second);
            buf.push_back('\n');
        }
        std::swap(buf, rows);
        const std::string rule = reks::report::fitted_rule(head + rows);
        buf += head + rule + rows + rule;
    };
    for (const auto& c : cpl) {
        const int n_rep = c.n_rep;
        const int n_exc = n_rep - 1;
        const std::string fg = "q(F" + std::to_string(c.F + 1) + ") - q(F" + std::to_string(c.G + 1) + ")";
        const std::string fx = "x(F" + std::to_string(c.F + 1) + ") - x(F" + std::to_string(c.G + 1) + ")";
        // Ill-conditioned FCD pair: Lowdin and Mulliken V_F both printed, of opposite sign or
        // differing in magnitude by more than a factor kFragmentPartitionRatio.
        auto ill = [&](size_t mn) {
            const double l = c.fcd_lowdin[mn], u = c.fcd_mulliken[mn];
            if (!shown(l, c.fcd_lowdin_contrast[mn]) || !shown(u, c.fcd_mulliken_contrast[mn]))
                return false;
            const double lo = std::min(std::abs(l), std::abs(u));
            const double hi = std::max(std::abs(l), std::abs(u));
            return l * u < 0.0 || hi > kFragmentPartitionRatio * lo;
        };
        reks::report::append_subsection(
            buf, cassette_title(ctx.si_cassettes, cassette,
                                "Fragment diabatic couplings F" + std::to_string(c.F + 1) + " - F" +
                                    std::to_string(c.G + 1),
                                analysis_tag(ctx.analysis, {analysis::kFragmentCouplings})));

        // FCD: pairs with a V_F in at least one partition.
        std::vector<std::pair<int, int>> fcd_pairs;
        bool flagged = false;
        for (int m = 0; m < n_print; ++m)
            for (int n = m + 1; n < n_print; ++n) {
                const size_t mn = static_cast<size_t>(m) * n_rep + n;
                if (shown(c.fcd_lowdin[mn], c.fcd_lowdin_contrast[mn]) ||
                    shown(c.fcd_mulliken[mn], c.fcd_mulliken_contrast[mn])) {
                    fcd_pairs.emplace_back(m, n);
                    flagged = flagged || ill(mn);
                }
            }
        const int n_fcd = n_print * (n_print - 1) / 2;
        // A note line (not a table rule) ends the block: one blank line before the legend.
        bool note_last = true;
        if (fcd_pairs.empty()) {
            reks::report::append_legend(buf, "FCD (fragment charge difference): no pair of states "
                                             "with |D_I - D_J| >= " + lim + " e,\nD = " + fg +
                                             " (none printed)");
        } else {
            mark_printed(ctx, kPrintedFcd);
            buf.append("      FCD (fragment charge difference), all pairs of states\n");
            std::string head;
            reks::report::append_printf(head, "      %-*s%18s%20s  %18s%20s\n", w, "Coupling",
                                        "V_F Lowdin [Eh]", "V_F Lowdin [meV]", "V_F Mulliken [Eh]",
                                        "V_F Mulliken [meV]");
            table(head, fcd_pairs, [&](int m, int n) {
                const size_t mn = static_cast<size_t>(m) * n_rep + n;
                value(c.fcd_lowdin[mn], c.fcd_lowdin_contrast[mn]);
                buf.append("  ");
                value(c.fcd_mulliken[mn], c.fcd_mulliken_contrast[mn]);
                if (ill(mn)) buf.append("  *");
            });
            note_last = static_cast<int>(fcd_pairs.size()) < n_fcd;
            if (note_last)
                put("      %d of %d pairs not printed (|D_I - D_J| < %s)\n",
                    n_fcd - static_cast<int>(fcd_pairs.size()), n_fcd, lim.c_str());
        }

        // FED is built from <S0|E_pq|m>: pairs of excited states only.
        if (!c.fed.empty() && n_print > 2) {
            std::vector<std::pair<int, int>> fed_pairs;
            for (int m = 1; m + 1 < n_print; ++m)
                for (int n = m + 1; n < n_print; ++n) {
                    const size_t mn = static_cast<size_t>(m - 1) * n_exc + (n - 1);
                    if (shown(c.fed[mn], c.fed_contrast[mn])) fed_pairs.emplace_back(m, n);
                }
            const int n_fed = (n_print - 1) * (n_print - 2) / 2;
            buf.push_back('\n');
            note_last = true;
            if (fed_pairs.empty()) {
                reks::report::append_legend(buf, "FED (fragment excitation difference): no pair of "
                                                 "excited states with |D_I - D_J| >= " + lim + ",\nD = " +
                                                 fx + " (none printed)");
            } else {
                mark_printed(ctx, kPrintedFed);
                buf.append("      FED (fragment excitation difference), pairs of excited states\n");
                std::string head;
                reks::report::append_printf(head, "      %-*s%18s%20s\n", w, "Coupling",
                                            "V_F Lowdin [Eh]", "V_F Lowdin [meV]");
                table(head, fed_pairs, [&](int m, int n) {
                    value(c.fed[static_cast<size_t>(m - 1) * n_exc + (n - 1)],
                          c.fed_contrast[static_cast<size_t>(m - 1) * n_exc + (n - 1)]);
                });
                note_last = static_cast<int>(fed_pairs.size()) < n_fed;
                if (note_last)
                    put("      %d of %d pairs not printed (|D_I - D_J| < %s)\n",
                        n_fed - static_cast<int>(fed_pairs.size()), n_fed, lim.c_str());
            }
        }
        // FSD (2S > 0 sector): every pair of states, D from the Lowdin spin populations.
        const bool fsd = !c.fsd.empty();
        const std::string fs = "s(F" + std::to_string(c.F + 1) + ") - s(F" + std::to_string(c.G + 1) + ")";
        if (fsd) {
            std::vector<std::pair<int, int>> fsd_pairs;
            for (int m = 0; m < n_print; ++m)
                for (int n = m + 1; n < n_print; ++n) {
                    const size_t mn = static_cast<size_t>(m) * n_rep + n;
                    if (shown(c.fsd[mn], c.fsd_contrast[mn])) fsd_pairs.emplace_back(m, n);
                }
            buf.push_back('\n');
            note_last = true;
            if (fsd_pairs.empty()) {
                reks::report::append_legend(buf, "FSD (fragment spin difference): no pair of states "
                                                 "with |D_I - D_J| >= " + lim + ",\nD = " + fs +
                                                 " (none printed)");
            } else {
                mark_printed(ctx, kPrintedFsd);
                buf.append("      FSD (fragment spin difference), all pairs of states\n");
                std::string head;
                reks::report::append_printf(head, "      %-*s%18s%20s\n", w, "Coupling",
                                            "V_F Lowdin [Eh]", "V_F Lowdin [meV]");
                table(head, fsd_pairs, [&](int m, int n) {
                    const size_t mn = static_cast<size_t>(m) * n_rep + n;
                    value(c.fsd[mn], c.fsd_contrast[mn]);
                });
                note_last = static_cast<int>(fsd_pairs.size()) < n_fcd;
                if (note_last)
                    put("      %d of %d pairs not printed (|D_I - D_J| < %s)\n",
                        n_fcd - static_cast<int>(fsd_pairs.size()), n_fcd, lim.c_str());
            }
        }
        if (note_last) buf.push_back('\n');
        std::string legend =
            "Diabatic coupling V_F between F" + std::to_string(c.F + 1) + " and F" +
            std::to_string(c.G + 1) + ": FCD = charge-transfer coupling, D = " + fg + ";\n" +
            (fsd ? "FSD = spin energy-transfer coupling, D = " + fs + ", s = Lowdin spin population.\n" +
                       "Larger |V_F| = stronger inter-fragment coupling. Printed: pairs with |D_I - D_J| >= " +
                       lim + "."
                 : "FED = excitation-transfer coupling, D = " + fx + ". Larger |V_F| = stronger\n" +
                       "inter-fragment coupling. Printed: pairs with |D_I - D_J| >= " + lim + ".");
        if (flagged)
            reks::report::append_printf(legend,
                                        "\n* = Lowdin and Mulliken V_F differ in sign or by more "
                                        "than a factor %g:\nthe pair is ill-conditioned, V_F not usable.",
                                        kFragmentPartitionRatio);
        if (!fsd && (c.fed.empty() || n_print < 3)) legend += "\nFED requires >= 3 printed states.";
        reks::report::append_legend(buf, legend);
    }
    print_text(buf);
}

void register_coupling_wfn_variables(Wavefunction& wfn, int K, const std::vector<pop::FragmentCouplings>& cpl,
                                     int n_store, bool primary_alias) {
    const std::string q = report::psivar_qualifier(report::PsivarBlock::Cassette, K);
    for (const auto& c : cpl) {
        const int m = std::min(n_store, c.n_rep);
        // Leading k x k block of the n x n matrix v (couplings over all c.n_rep states).
        auto record = [&](const std::string& stem, const std::vector<double>& v, int n, int k) {
            if (k < 1) return;
            auto M = std::make_shared<Matrix>(stem + q, k, k);
            for (int r = 0; r < k; ++r)
                std::copy(&v[static_cast<size_t>(r) * n], &v[static_cast<size_t>(r) * n + k],
                          M->pointer(0)[r]);
            report::set_qualified_array(wfn, stem, q, primary_alias, M);
        };
        record(coupling_name("FCD LOWDIN", c), c.fcd_lowdin, c.n_rep, m);
        record(coupling_name("FCD MULLIKEN", c), c.fcd_mulliken, c.n_rep, m);
        if (!c.fed.empty()) record(coupling_name("FED", c), c.fed, c.n_rep - 1, m - 1);
        if (!c.fsd.empty()) record(coupling_name("FSD", c), c.fsd, c.n_rep, m);
    }
}

}  // namespace properties
}  // namespace reks
}  // namespace psi
