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

#include "reks_cpreks.h"
#include "reks_gradient_engine.h"
#include "reks_math.h"
#include "psi4/libfock/jk.h"
#include "psi4/libfock/v.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <cmath>
#include <ctime>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace psi {
namespace reks {
namespace cpreks {

namespace {

// dH_KK/dx of one config's diagonal along the FON DOF x = (gen, g, comp):
// weight-derivative contraction over its microstate writes.
double diag_dH(const studio::Cassette& cassette, int K, int gen, int g, int comp,
               const studio::FONSnapshot& fons, const std::vector<double>& E_L,
               std::vector<double>& dC, std::vector<double>& d2C) {
    cassette.compute_weight_derivs(gen, K, g, comp, fons, dC, d2C);
    double dE = 0.0;
    for (int L : cassette.config_microstate_writes(K)) dE += dC[L] * E_L[L];
    return dE;
}

// H_KK of one config's diagonal.
double diag_H(const studio::Cassette& cassette, int K,
              const studio::FONSnapshot& fons, const std::vector<double>& E_L,
              std::vector<double>& C_K) {
    cassette.compute_C_L(K, fons, C_K);
    double E = 0.0;
    for (int L : cassette.config_microstate_writes(K)) E += C_K[L] * E_L[L];
    return E;
}


// Catalog view bound to the blob sector this cassette's configs live in. The
// coupling value pools and the fock/eri selector columns are numbered from that
// sector's first row, so a pool read through any other view lands on foreign rows.
studio::Catalog cassette_view(const studio::Catalog& cat,
                              const studio::Cassette& cassette) {
    if (cassette.K_indices.empty()) {
        throw std::runtime_error(
            "REKS cpreks::cassette_view: the cassette carries no configs, so no "
            "catalog sector can be resolved for its coupling pools.");
    }
    studio::Catalog view = cat;
    view.active_sector = cat.sector_of_config(cassette.K_indices.front());
    return view;
}

// AO density of one occupation pattern: D = C_occ C_occ^T over the core columns
// plus the active columns the bitmask sets, taken from the Fock-snapshot orbitals
// Ca -- the basis every per-microstate Fock and energy was evaluated in.
SharedMatrix occupation_density(const SharedMatrix& Ca, int nso, int Ncore,
                                const std::vector<int>& active_mo, int bitmask) {
    std::vector<int> cols;
    cols.reserve(static_cast<size_t>(Ncore) + active_mo.size());
    for (int c = 0; c < Ncore; ++c) cols.push_back(c);
    for (size_t i = 0; i < active_mo.size(); ++i)
        if (bitmask & (1 << i)) cols.push_back(active_mo[i]);

    auto D = std::make_shared<Matrix>("D_base", nso, nso);
    if (cols.empty()) return D;
    const int n_occ = static_cast<int>(cols.size());
    Matrix C_occ("C_occ", nso, n_occ);
    double** Cp = Ca->pointer(0);
    double** Op = C_occ.pointer(0);
    for (int mu = 0; mu < nso; ++mu)
        for (int j = 0; j < n_occ; ++j) Op[mu][j] = Cp[mu][cols[j]];
    C_DGEMM('N', 'T', nso, nso, n_occ, 1.0, Op[0], n_occ, Op[0], n_occ, 0.0,
            D->pointer(0)[0], nso);
    return D;
}

// The relax stationarity residual vector G_r = dH_{K_prim(r)}/dn_r at fons.
std::vector<double> relax_residual(const FonSystem& fsys,
                                   const studio::Cassette& union_si_cassette,
                                   const studio::FONSnapshot& fons,
                                   const std::vector<double>& E_L) {
    const int n_micro = union_si_cassette.n_catalog_microstates();
    std::vector<double> dC(static_cast<size_t>(n_micro), 0.0);
    std::vector<double> d2C(static_cast<size_t>(n_micro), 0.0);
    std::vector<double> G(fsys.relax.size(), 0.0);
    for (size_t r = 0; r < fsys.relax.size(); ++r) {
        G[r] = diag_dH(union_si_cassette, fsys.relax_primary[r],
                       fsys.relax[r].gen, fsys.relax[r].g, fsys.relax[r].comp, fons, E_L, dC, d2C);
    }
    return G;
}

}  // namespace

FonSystem build_fon_system(const studio::grad::GradDeck& deck,
                           const studio::Cassette& sa_cassette,
                           const studio::Cassette& union_si_cassette,
                           const studio::FONSnapshot& fons,
                           const std::vector<double>& E_L,
                           double stat_tol) {
    // Variable classification by the stationarity residual:
    //   interior-stationary (|residual| <= stat_tol)  -> free response variable
    //   cap-pinned (at the FON box edge, residual big) -> FROZEN constant: the
    //     box constraint stays active under perturbation, the variable has no
    //     response and no multiplier row
    //   interior with a big residual                   -> unconverged, throw.
    // The cap test mirrors the optimizers' boxes (POSTSCF_UPPER_BOUND
    // = 2 - 1e-8; the SCF m-FON seed REKS_M_FON typically sits there).
    constexpr double kCapEps = 1e-6;
    FonSystem fsys;
    {
        const int n_micro_sa = sa_cassette.n_catalog_microstates();
        std::vector<double> dC(static_cast<size_t>(n_micro_sa), 0.0);
        std::vector<double> d2C(static_cast<size_t>(n_micro_sa), 0.0);
        for (int gen = 0; gen < studio::kMaxGen; ++gen) {
            int n_free = 0;
            for (const studio::FonDof& dof : deck.sa_vars[gen]) {
                const int g = dof.g, comp = dof.comp;
                double g_sa = 0.0;
                for (size_t k = 0; k < sa_cassette.K_indices.size(); ++k) {
                    const int K = sa_cassette.K_indices[k];
                    g_sa += sa_cassette.K_weights[k] *
                            diag_dH(sa_cassette, K, gen, g, comp, fons, E_L, dC, d2C);
                }
                const double p = fons.layers[gen][g].n[comp];
                const bool at_cap = std::min(p, 2.0 - p) <= kCapEps;
                if (std::abs(g_sa) <= stat_tol) {
                    fsys.sa.push_back(FonVar{gen, g, comp});
                    ++n_free;
                } else if (at_cap) {
                    outfile->Printf(
                        "  [GRAD-FON] SA variable (gen %d, g %d) cap-pinned at "
                        "n = %.10f (|dE_SA/dn| = %.3e): frozen, no response row\n",
                        gen, g, p, std::abs(g_sa));
                } else {
                    throw std::runtime_error(
                        "REKS cpreks::build_fon_system: SA FON stationarity "
                        "residual |dE_SA/dn| = " + std::to_string(std::abs(g_sa)) +
                        " > " + std::to_string(stat_tol) + " at the interior point "
                        "n = " + std::to_string(p) + " (gen " + std::to_string(gen) +
                        ", g " + std::to_string(g) + "): unconverged FON, the "
                        "analytic SI gradient is undefined.");
                }
            }
            fsys.n_sa_gen[gen] = n_free;
        }
    }
    {
        FonSystem cand;
        for (int gen = 0; gen < studio::kMaxGen; ++gen) {
            for (const studio::grad::RelaxVar& rv : deck.relax_vars[gen]) {
                cand.relax.push_back(FonVar{gen, rv.g, rv.comp});
                cand.relax_primary.push_back(rv.K_primary);
            }
        }
        const std::vector<double> G =
            relax_residual(cand, union_si_cassette, fons, E_L);
        for (size_t r = 0; r < cand.relax.size(); ++r) {
            const FonVar& v = cand.relax[r];
            const double p = fons.layers[v.gen][v.g].n[v.comp];
            const bool at_cap = std::min(p, 2.0 - p) <= kCapEps;
            if (std::abs(G[r]) <= stat_tol) {
                fsys.relax.push_back(v);
                fsys.relax_primary.push_back(cand.relax_primary[r]);
            } else if (at_cap) {
                outfile->Printf(
                    "  [GRAD-FON] relax variable (gen %d, g %d, primary K %d) "
                    "cap-pinned at n = %.10f (|G| = %.3e): frozen, no response row\n",
                    v.gen, v.g, cand.relax_primary[r], p, std::abs(G[r]));
            } else {
                throw std::runtime_error(
                    "REKS cpreks::build_fon_system: fon_relax stationarity residual "
                    "|G| = " + std::to_string(std::abs(G[r])) + " > " +
                    std::to_string(stat_tol) + " at the interior point n = " +
                    std::to_string(p) + " (gen " + std::to_string(v.gen) + ", g " +
                    std::to_string(v.g) + ", primary K " +
                    std::to_string(cand.relax_primary[r]) + "): unconverged "
                    "fon_relax, the analytic SI gradient is undefined.");
            }
        }
    }

    // H_nn per generation over the FREE SA variables: SA-ensemble second
    // weight derivatives contracted with E_L (cross-generation blocks vanish).
    const int n_micro = sa_cassette.n_catalog_microstates();
    std::vector<double> dC(static_cast<size_t>(n_micro), 0.0);
    std::vector<double> d2C(static_cast<size_t>(n_micro), 0.0);
    std::vector<double> d2C_mixed(static_cast<size_t>(n_micro), 0.0);
    for (int gen = 0; gen < studio::kMaxGen; ++gen) {
        std::vector<FonVar> vars;
        for (const FonVar& v : fsys.sa)
            if (v.gen == gen) vars.push_back(v);
        const int n = static_cast<int>(vars.size());
        if (n == 0) continue;
        fsys.H_nn[gen].assign(static_cast<size_t>(n) * n, 0.0);
        for (int a = 0; a < n; ++a) {
            for (int b = a; b < n; ++b) {
                double H_ab = 0.0;
                for (size_t k = 0; k < sa_cassette.K_indices.size(); ++k) {
                    const int K = sa_cassette.K_indices[k];
                    const double w_K = sa_cassette.K_weights[k];
                    if (a == b) {
                        sa_cassette.compute_weight_derivs(gen, K, vars[a].g, vars[a].comp, fons, dC, d2C);
                        for (int L : sa_cassette.config_microstate_writes(K))
                            H_ab += w_K * d2C[L] * E_L[L];
                    } else {
                        sa_cassette.compute_mixed_weight_derivs(gen, K, vars[a].g, vars[a].comp,
                                                                vars[b].g, vars[b].comp,
                                                                fons, d2C_mixed);
                        for (int L : sa_cassette.config_microstate_writes(K))
                            H_ab += w_K * d2C_mixed[L] * E_L[L];
                    }
                }
                fsys.H_nn[gen][static_cast<size_t>(a) * n + b] = H_ab;
                fsys.H_nn[gen][static_cast<size_t>(b) * n + a] = H_ab;
            }
        }
    }

    // Relax Jacobian J[r,s] = dG_r/dn_s = d2H_{K_prim(r)}/dn_r dn_s.
    // Within-generation entries are analytic (second weight derivatives of the
    // primary config -- exact even where boundary proximity blows the FD
    // truncation up). Cross-generation entries have no analytic API; central
    // FD of the analytic G_r at h = 1e-7 (G is a smooth closed-form weight
    // contraction; roundoff ~1e-9 absolute).
    const int n_rx = fsys.n_relax();
    if (n_rx > 0) {
        fsys.J.assign(static_cast<size_t>(n_rx) * n_rx, 0.0);
        const int n_micro_u = union_si_cassette.n_catalog_microstates();
        std::vector<double> dC_u(static_cast<size_t>(n_micro_u), 0.0);
        std::vector<double> d2C_u(static_cast<size_t>(n_micro_u), 0.0);
        std::vector<double> d2Cm_u(static_cast<size_t>(n_micro_u), 0.0);
        for (int r = 0; r < n_rx; ++r) {
            const FonVar& vr = fsys.relax[r];
            const int Kp = fsys.relax_primary[r];
            for (int s = 0; s < n_rx; ++s) {
                const FonVar& vs = fsys.relax[s];
                double Jrs = 0.0;
                if (vs.gen == vr.gen) {
                    if (vs.g == vr.g && vs.comp == vr.comp) {
                        union_si_cassette.compute_weight_derivs(vr.gen, Kp, vr.g, vr.comp, fons,
                                                                dC_u, d2C_u);
                        for (int L : union_si_cassette.config_microstate_writes(Kp))
                            Jrs += d2C_u[L] * E_L[L];
                    } else {
                        union_si_cassette.compute_mixed_weight_derivs(
                            vr.gen, Kp, vr.g, vr.comp, vs.g, vs.comp, fons, d2Cm_u);
                        for (int L : union_si_cassette.config_microstate_writes(Kp))
                            Jrs += d2Cm_u[L] * E_L[L];
                    }
                } else {
                    // Step along the DOF direction the analytic branch differentiates:
                    // dn_j/dx = [j == comp] - [j == w-1], w = geminal width.
                    constexpr double h = 1e-7;
                    const int w = union_si_cassette.geminal_width(vs.g);
                    const double p = fons.layers[vs.gen][vs.g].n[vs.comp];
                    auto perturb = [&](studio::FONSnapshot& f, double dh) {
                        auto& cell = f.layers[vs.gen][vs.g];
                        cell.n[vs.comp] = p + dh;
                        double s = 0.0;
                        for (int c = 0; c < w - 1; ++c) s += cell.n[c];
                        cell.n[w - 1] = 2.0 - s;
                    };
                    studio::FONSnapshot fp = fons, fm = fons;
                    perturb(fp, +h);
                    perturb(fm, -h);
                    const double Gp = diag_dH(union_si_cassette, Kp, vr.gen, vr.g, vr.comp, fp,
                                              E_L, dC_u, d2C_u);
                    const double Gm = diag_dH(union_si_cassette, Kp, vr.gen, vr.g, vr.comp, fm,
                                              E_L, dC_u, d2C_u);
                    Jrs = (Gp - Gm) / (2.0 * h);
                }
                fsys.J[static_cast<size_t>(r) * n_rx + s] = Jrs;
            }
        }
    }

    return fsys;
}

std::vector<double> assemble_Y(const studio::grad::GradDeck& deck,
                               int target_idx,
                               const FonSystem& fsys,
                               const studio::Cassette& si_cassette,
                               const studio::Cassette& sa_cassette,
                               const studio::FONSnapshot& fons,
                               const std::vector<double>& E_L,
                               const std::vector<SharedMatrix>& F_arows_a_L,
                               const std::vector<SharedMatrix>& F_arows_b_L,
                               const std::vector<int>& active_mo_indices,
                               const std::vector<int>& fock_aa_row,
                               const std::vector<double>& fock_aa,
                               const ActiveEriTiles& active_eri,
                               const std::vector<double>& lagrangians,
                               double hf_exchange_fraction) {
    const studio::grad::GradTarget& tg = deck.targets[target_idx];
    const int n = static_cast<int>(si_cassette.K_indices.size());
    const double* c = tg.c.data();
    // Bra row of the (bra x ket) weights: the ket row itself for a state
    // target (quadratic form), a_I for a transition column (bilinear form).
    const bool is_pair = !tg.c_bra.empty();
    const double* cb = is_pair ? tg.c_bra.data() : c;
    const bool damping_live = hf_exchange_fraction < 1.0 - 1e-10;
    constexpr double p1 = 0.619;
    constexpr double p2 = 3.27;

    // Normalization hypothesis of the Y diagonal: self-normalized
    // configs, S_KK == 1 identically in n, so the -E_m dS_KK/dn term vanishes.
    for (int i = 0; i < n; ++i) {
        const double S_KK = si_cassette.compute_S_overlap(
            si_cassette.K_indices[i], si_cassette.K_indices[i], fons);
        if (std::abs(S_KK - 1.0) > 1e-10) {
            throw std::runtime_error(
                "REKS cpreks::assemble_Y: config K = " +
                std::to_string(si_cassette.K_indices[i]) +
                " is not self-normalized (S_KK = " + std::to_string(S_KK) +
                "); the diagonal -E_m dS_KK/dn term of Y_m is not coded.");
        }
    }

    // Coupled pairs of this cassette: row K_i of the catalog CSR, partner mapped to
    // its local index (absent from the pool -> skipped). A pair is stored once,
    // under the lower key, so every unordered (i, j) is visited exactly once.
    const studio::Catalog cat = cassette_view(*deck.catalog, si_cassette);
    const int* row_ptr = si_cassette.pair_row_ptr();
    const int* key_j   = si_cassette.pair_key_j();

    const int n_micro = si_cassette.n_catalog_microstates();
    std::vector<double> C_K(static_cast<size_t>(n_micro), 0.0);
    std::vector<double> dC(static_cast<size_t>(n_micro), 0.0);
    std::vector<double> d2C(static_cast<size_t>(n_micro), 0.0);

    // Bind the interned coupling pool pointers once; the H/S value and
    // FON-derivative evaluators below read the same tables. The three- and
    // four-orbital selector columns are varint-coded and decoded for the sector.
    const uint8_t* base = cat.base;
    const auto* factor         = cat.factor(base);
    const auto* factor_ref     = cat.factor_ref(base);
    const auto* fon_value      = cat.fon_value(base);
    const auto* fon_value_ref  = cat.fon_value_ref(base);
    const auto* coeff_palette  = cat.coeff_palette(base);
    const auto* msenergy_value = cat.msenergy_value(base);
    const auto* threeorb_index = cat.threeorb_index(base);
    const auto* threeorb_value = cat.threeorb_value(base);
    const auto* fourorb_index  = cat.fourorb_index(base);
    const auto* fourorb_value  = cat.fourorb_value(base);
    const auto* oneorb_row     = cat.oneorb_row(base);
    const auto* overlap_value  = cat.overlap_value(base);
    const studio::SelectorPacks packs = studio::decode_selector_packs(cat);
    const int n_active = si_cassette.n_active_orbitals();
    std::vector<int> win_scratch;
    auto EH = [&](const studio::coupling::PairValues& win, const studio::FONSnapshot& f) {
        return studio::coupling::eval_pair_H(win, factor, factor_ref,
            fon_value, fon_value_ref, coeff_palette, msenergy_value, threeorb_index,
            threeorb_value, packs.threeorb.data(), fourorb_index, fourorb_value,
            packs.fourorb.data(), oneorb_row, f, E_L, fock_aa_row, fock_aa,
            n_active, active_eri, lagrangians);
    };
    auto ES = [&](const studio::coupling::PairValues& win, const studio::FONSnapshot& f) {
        return studio::coupling::eval_pair_S(win.overlap_ref, factor, factor_ref,
            fon_value, fon_value_ref, coeff_palette, overlap_value, f);
    };
    auto dEH = [&](const studio::coupling::PairValues& win, int gen, int g, int comp, int width,
                   const std::vector<double>& dW) {
        return studio::grad::eval_pair_dH_dn(win, factor, factor_ref,
            fon_value, fon_value_ref, coeff_palette, msenergy_value, threeorb_index,
            threeorb_value, packs.threeorb.data(), fourorb_index, fourorb_value,
            packs.fourorb.data(), oneorb_row, gen, g, comp, width, fons, E_L,
            fock_aa_row, fock_aa, n_active, active_eri, lagrangians, dW);
    };
    auto dES = [&](const studio::coupling::PairValues& win, int gen, int g, int comp, int width) {
        return studio::grad::eval_pair_dS_dn(win.overlap_ref, factor, factor_ref,
            fon_value, fon_value_ref, coeff_palette, overlap_value, gen, g, comp, width, fons);
    };

    // Diagonal values once (damping arguments).
    std::vector<double> Hdiag(static_cast<size_t>(n), 0.0);
    for (int i = 0; i < n; ++i)
        Hdiag[i] = diag_H(si_cassette, si_cassette.K_indices[i], fons, E_L, C_K);

    const int n_var = fsys.n_sa() + fsys.n_relax();
    std::vector<double> Y(static_cast<size_t>(n_var), 0.0);
    std::vector<double> dHdiag(static_cast<size_t>(n), 0.0);

    // Rank-deficient-S correction. The standard generalized-Hellmann-Feynman
    // dE_m/dn = c^T(dH/dn - E_m dS/dn)c is exact only for a full-space eigenpair.
    // When the microstate overlap S is rank-deficient (over-complete config
    // basis), dE_m/dn carries an extra term 2 r_null^T (dS/dn) p with
    // r_null = (H - E_m S)c (the S-null leakage of Hc) and p = S^+ c. dS/dn is
    // the only S-derivative channel (S depends on FONs alone), so the whole
    // correction folds into Y. r_null == 0 for non-singular S -> inert for
    // orthonormal bases.
    // State targets only: a transition column differentiates the frozen-
    // coefficient bilinear a_I^T (H - E_J S) a_J, which is not an eigenvalue;
    // the S-metric annihilates the null components without correction.
    std::vector<double> S_mat(static_cast<size_t>(n) * n, 0.0);
    std::vector<double> r_null(static_cast<size_t>(n), 0.0);
    std::vector<double> p_vec(static_cast<size_t>(n), 0.0);
    if (!is_pair) {
        std::vector<double> Hc(static_cast<size_t>(n), 0.0);
        std::vector<double> Sc(static_cast<size_t>(n), 0.0);
        for (int i = 0; i < n; ++i) {
            S_mat[i * n + i] = 1.0;
            Hc[i] += Hdiag[i] * c[i];
            Sc[i] += c[i];
            const int K_i = si_cassette.K_indices[i];
            for (long long p = row_ptr[K_i]; p < row_ptr[K_i + 1]; ++p) {
                const int j = si_cassette.local_index(key_j[p]);
                if (j < 0) continue;
                const studio::coupling::PairValues win =
                    si_cassette.pair_values(p, win_scratch);
                double Hij = EH(win, fons);
                if (damping_live && si_cassette.pair_ref(p).sh->damped) {
                    const double dE = Hdiag[i] - Hdiag[j];
                    Hij *= p1 * std::exp(-p2 * dE * dE * dE * dE);
                }
                const double Sij = ES(win, fons);
                S_mat[i * n + j] = S_mat[j * n + i] = Sij;
                Hc[i] += Hij * c[j];
                Hc[j] += Hij * c[i];
                Sc[i] += Sij * c[j];
                Sc[j] += Sij * c[i];
            }
        }
        for (int i = 0; i < n; ++i) r_null[i] = Hc[i] - tg.E_m * Sc[i];
        // p = S^+ c (pseudoinverse drops the rank-deficient null space).
        std::vector<double> s_evals, s_evecs;  // s_evecs[i*n+k] = comp i of vec k
        lapack_diagonalize(S_mat.data(), n, s_evals, s_evecs);
        constexpr double sigma = 1e-10;
        for (int k = 0; k < n; ++k) {
            if (s_evals[k] <= sigma) continue;
            double uc = 0.0;
            for (int i = 0; i < n; ++i) uc += s_evecs[i * n + k] * c[i];
            const double w = uc / s_evals[k];
            for (int i = 0; i < n; ++i) p_vec[i] += w * s_evecs[i * n + k];
        }
    }

    for (int v = 0; v < n_var; ++v) {
        const FonVar& var = (v < fsys.n_sa()) ? fsys.sa[v]
                                              : fsys.relax[v - fsys.n_sa()];
        const int width = sa_cassette.geminal_width(var.g);
        const std::vector<double> dW = studio::grad::lagrangian_dW(
            sa_cassette, var.gen, var.g, var.comp, fons, F_arows_a_L, F_arows_b_L,
            active_mo_indices);
        for (int i = 0; i < n; ++i)
            dHdiag[i] = diag_dH(si_cassette, si_cassette.K_indices[i], var.gen, var.g, var.comp,
                                fons, E_L, dC, d2C);

        double Yv = 0.0;
        for (int i = 0; i < n; ++i) Yv += cb[i] * c[i] * dHdiag[i];

        for (int i = 0; i < n; ++i) {
            const int K_i = si_cassette.K_indices[i];
            for (long long p = row_ptr[K_i]; p < row_ptr[K_i + 1]; ++p) {
                const int j = si_cassette.local_index(key_j[p]);
                if (j < 0) continue;
                const studio::coupling::PairValues win =
                    si_cassette.pair_values(p, win_scratch);
                double dH = dEH(win, var.gen, var.g, var.comp, width, dW);
                if (damping_live && si_cassette.pair_ref(p).sh->damped) {
                    const double H0 = EH(win, fons);
                    const double dE = Hdiag[i] - Hdiag[j];
                    const double D = p1 * std::exp(-p2 * dE * dE * dE * dE);
                    const double dD = -4.0 * p2 * dE * dE * dE * D *
                                      (dHdiag[i] - dHdiag[j]);
                    dH = D * dH + H0 * dD;
                }
                const double dS = dES(win, var.gen, var.g, var.comp, width);
                Yv += (cb[i] * c[j] + cb[j] * c[i]) * (dH - tg.E_m * dS);
                // Rank-deficient-S correction: 2 r_null^T (dS/dn) p, off-diagonal
                // (dS_KK/dn == 0). Inert when r_null == 0 (non-singular S) and
                // zero-by-construction for transition columns.
                Yv += 2.0 * (r_null[i] * p_vec[j] + r_null[j] * p_vec[i]) * dS;
            }
        }
        Y[v] = Yv;
    }
    return Y;
}

std::vector<double> solve_relax_multipliers(const FonSystem& fsys,
                                            const std::vector<double>& Y) {
    const int n_rx = fsys.n_relax();
    if (n_rx == 0) return {};
    // J^T y1 = -Y[relax]; J row-major, C_DGESV solves column-major == J^T
    // row-major, so pass J unchanged.
    std::vector<double> A = fsys.J;
    std::vector<double> y1(static_cast<size_t>(n_rx), 0.0);
    for (int r = 0; r < n_rx; ++r) y1[r] = -Y[fsys.n_sa() + r];
    std::vector<int> ipiv(static_cast<size_t>(n_rx), 0);
    const int info = C_DGESV(n_rx, 1, A.data(), n_rx, ipiv.data(), y1.data(), n_rx);
    if (info != 0) {
        throw std::runtime_error(
            "REKS cpreks::solve_relax_multipliers: relax Jacobian solve failed "
            "(C_DGESV info = " + std::to_string(info) + ").");
    }
    return y1;
}

std::vector<double> residual_fon_weight(const studio::Cassette& si_cassette,
                                        const reks::SIResult& sir,
                                        const studio::FONSnapshot& fons,
                                        int I, int J,
                                        const std::vector<FonVar>& sa) {
    const int n_si = sir.n_states;                 // coeffs row stride
    std::vector<double> w(sa.size(), 0.0);

    // The shared-determinant rows are keyed by GLOBAL config index; local_index maps
    // one to its SI position (coeffs column), -1 outside this pool, so a pair with
    // either config absent from the pool carries zero amplitude and is skipped.
    const int*                     n_dets  = si_cassette.shared_det_row_ptr();
    const studio::SharedDetHolder* holders = si_cassette.shared_det_holder();
    if (n_dets == nullptr || holders == nullptr) return w;

    // The table is held by determinant: the configs sharing determinant D are the holders
    // of D's row, so the channel's config pairs are that row's holder pairs. A holder
    // whose config is outside the SI pool carries zero amplitude and is skipped.
    std::vector<int> local;   // in-pool holders of the current determinant
    for (int d = 0; d < si_cassette.n_shared_det_rows(); ++d) {
        local.clear();
        for (int hIdx = n_dets[d]; hIdx < n_dets[d + 1]; ++hIdx)
            if (si_cassette.local_index(holders[hIdx].config) >= 0) local.push_back(hIdx);
        if (local.size() < 2) continue;   // one holder shares this determinant with nobody

        for (size_t a = 0; a < local.size(); ++a) {
            for (size_t b = a + 1; b < local.size(); ++b) {
                const studio::SharedDetHolder& ha = holders[local[a]];
                const studio::SharedDetHolder& hb = holders[local[b]];
                const int li = si_cassette.local_index(ha.config);
                const int lj = si_cassette.local_index(hb.config);
                const double aKi_I = sir.coeffs[static_cast<size_t>(I) * n_si + li];
                const double aKj_J = sir.coeffs[static_cast<size_t>(J) * n_si + lj];
                const double aKj_I = sir.coeffs[static_cast<size_t>(I) * n_si + lj];
                const double aKi_J = sir.coeffs[static_cast<size_t>(J) * n_si + li];

                for (size_t k = 0; k < sa.size(); ++k) {
                    const int gen  = sa[k].gen;
                    const int g    = sa[k].g;
                    const int comp = sa[k].comp;
                    double c_bra = 0.0, dc_bra = 0.0;  // c_{K_i,D}, dc_{K_i,D}/dn_k
                    double c_ket = 0.0, dc_ket = 0.0;  // c_{K_j,D}, dc_{K_j,D}/dn_k
                    si_cassette.eval_shared_det_coeff_jet(ha.term, fons,
                                                          gen, g, comp, c_bra, dc_bra);
                    si_cassette.eval_shared_det_coeff_jet(hb.term, fons,
                                                          gen, g, comp, c_ket, dc_ket);
                    // (L=K_i, M=K_j): a_{K_i,I} a_{K_j,J} c_{K_i,D} dc_{K_j,D}/dn_k
                    // (L=K_j, M=K_i): a_{K_j,I} a_{K_i,J} c_{K_j,D} dc_{K_i,D}/dn_k
                    w[k] += aKi_I * aKj_J * c_bra * dc_ket +
                            aKj_I * aKi_J * c_ket * dc_bra;
                }
            }
        }
    }
    return w;
}

RotationSpace make_rotation_space(int nmo, int Ncore,
                                  const std::vector<int>& active_mo_indices) {
    std::vector<int> cls(static_cast<size_t>(nmo), 2);  // 0 core, 1 active, 2 virt
    for (int c = 0; c < Ncore; ++c) cls[c] = 0;
    for (int a : active_mo_indices) cls[a] = 1;
    RotationSpace rs;
    rs.index.assign(static_cast<size_t>(nmo) * nmo, -1);
    for (int p = 0; p < nmo; ++p) {
        for (int q = p + 1; q < nmo; ++q) {
            if (cls[p] == cls[q] && cls[p] != 1) continue;  // core-core / virt-virt
            rs.index[p * nmo + q] = static_cast<int>(rs.pairs.size());
            rs.pairs.push_back({p, q});
        }
    }
    return rs;
}

namespace {

// X accumulation respecting the antisymmetric generator: theta_qp = -theta_pq.
inline void add_rot(std::vector<double>& X, const RotationSpace& rot, int nmo,
                    int p, int q, double val) {
    if (p == q) return;
    if (p < q) {
        const int idx = rot.at(p, q, nmo);
        if (idx >= 0) X[idx] += val;
    } else {
        const int idx = rot.at(q, p, nmo);
        if (idx >= 0) X[idx] -= val;
    }
}

// AO accumulation of a (L, spin)-weighted Fock sum from the Reel JK cache:
//   F = (sum V) H + J_core [2 sum(Va+Vb)] + J_act[i] [sum (Va+Vb)(na+nb)_i]
//     - exchange(core: sum V_s; act i: sum V_s n^s_i), per the policy,
//     + sum_L (V_a[L] V_xc^a_L + V_b[L] V_xc^b_L) when XC content is stored.
// V_a/V_b are per-L weights over the cassette's microstates() work set.
void weighted_fock_AO(const studio::Cassette& cassette,
                      const studio::Reel& reel,
                      const SharedMatrix& H_core,
                      const scf::FockExchangePolicy& pol,
                      int Ncore, int n_active,
                      const std::vector<double>& V_a,
                      const std::vector<double>& V_b,
                      SharedMatrix out) {
    std::vector<double> wJ(static_cast<size_t>(n_active), 0.0);
    std::vector<double> wK_a(static_cast<size_t>(n_active), 0.0);
    std::vector<double> wK_b(static_cast<size_t>(n_active), 0.0);
    double sum_Va = 0.0, sum_Vb = 0.0;
    for (int L : cassette.microstates()) {
        const double va = V_a[L];
        const double vb = V_b[L];
        if (va == 0.0 && vb == 0.0) continue;
        const auto& m = cassette.microstate(L);
        sum_Va += va;
        sum_Vb += vb;
        for (int i = 0; i < n_active; ++i) {
            const double nab = static_cast<double>(m.alpha[i] + m.beta[i]);
            wJ[i] += (va + vb) * nab;
            wK_a[i] += va * m.alpha[i];
            wK_b[i] += vb * m.beta[i];
        }
    }

    out->zero();
    out->axpy(sum_Va + sum_Vb, H_core);
    scf::add_coulomb_pattern(out, reel, Ncore, n_active, 2.0 * (sum_Va + sum_Vb),
                             wJ.data());
    scf::add_exchange_pattern(out, reel, Ncore, n_active, pol, sum_Va, wK_a.data());
    scf::add_exchange_pattern(out, reel, Ncore, n_active, pol, sum_Vb, wK_b.data());

    // XC: per-L full AO operators (no aggregated cache; V_xc is nonlinear in the density).
    for (int L : cassette.microstates()) {
        const double va = V_a[L];
        const double vb = V_b[L];
        if (va == 0.0 && vb == 0.0) continue;
        if (static_cast<size_t>(L) >= reel.Vxc_arows_a_L.size() ||
            !reel.Vxc_arows_a_L[L])
            continue;  // HF content for this L
        if (static_cast<size_t>(L) >= reel.Vxc_AO_a_L.size() ||
            !reel.Vxc_AO_a_L[L])
            throw std::runtime_error(
                "REKS cpreks::weighted_fock_AO: microstate " + std::to_string(L) +
                " has XC content but no full AO V_xc store; call "
                "scf::build_full_vxc_ao before the CP-REKS operators.");
        if (va != 0.0) out->axpy(va, reel.Vxc_AO_a_L[L]);
        if (vb != 0.0) out->axpy(vb, reel.Vxc_AO_b_L[L]);
    }
}

}  // namespace

XResult assemble_X(const studio::grad::GradDeck& deck,
                   int target_idx,
                   const RotationSpace& rot,
                   const studio::Cassette& si_cassette,
                   const studio::Cassette& sa_cassette,
                   const studio::Reel& reel,
                   const SharedMatrix& H_core,
                   const scf::FockExchangePolicy& pol,
                   int Ncore,
                   const std::vector<int>& active_mo_indices,
                   const ActiveEriTiles& active_eri,
                   double hf_exchange_fraction) {
    const studio::grad::GradTarget& tg = deck.targets[target_idx];
    const double* c = tg.c.data();
    // Bra row of the (bra x ket) weights: the ket row itself for a state
    // target (quadratic form), a_I for a transition column (bilinear form).
    const double* cb = tg.c_bra.empty() ? c : tg.c_bra.data();
    const int n = static_cast<int>(si_cassette.K_indices.size());
    const int n_active = si_cassette.n_active_orbitals();
    const int nmo = reel.Ca_fock_transform->colspi()[0];
    const bool damping_live = hf_exchange_fraction < 1.0 - 1e-10;
    constexpr double p1 = 0.619;
    constexpr double p2 = 3.27;

    // FON state is per run sector; the SA side reads its own cassette's sector.
    const auto& fons = reel.fon_state[sa_cassette.sector()];
    const int n_micro = si_cassette.n_catalog_microstates();

    XResult res;
    res.X.assign(static_cast<size_t>(rot.n()), 0.0);
    // Crew-row storage: M_stored = (1/2) M_Delta^T (occupied index on the
    // ROW). X reads -2 x antisym; the Pulay W reads sym at 0.5.
    res.M_value = std::make_shared<Matrix>("M_value", nmo, nmo);
    double** Mp = res.M_value->pointer(0);

    // Bind the interned coupling pool pointers once; the three- and four-orbital
    // selector columns are varint-coded and decoded for the sector.
    const studio::Catalog cat = cassette_view(*deck.catalog, si_cassette);
    const uint8_t* base = cat.base;
    const auto* factor         = cat.factor(base);
    const auto* factor_ref     = cat.factor_ref(base);
    const auto* fon_value      = cat.fon_value(base);
    const auto* fon_value_ref  = cat.fon_value_ref(base);
    const auto* coeff_palette  = cat.coeff_palette(base);
    const auto* msenergy_value = cat.msenergy_value(base);
    const auto* threeorb_index = cat.threeorb_index(base);
    const auto* threeorb_value = cat.threeorb_value(base);
    const auto* fourorb_index  = cat.fourorb_index(base);
    const auto* fourorb_value  = cat.fourorb_value(base);
    const auto* oneorb_row     = cat.oneorb_row(base);
    const studio::SelectorPacks packs = studio::decode_selector_packs(cat);
    std::vector<int> win_scratch;
    auto fonp = [&](int64_t off, int nf, const studio::FONSnapshot& f) {
        return studio::fon_product(factor, fon_value, factor_ref,
                                   fon_value_ref, off, nf, f, &f_interp);
    };
    auto EH = [&](const studio::coupling::PairValues& win, const studio::FONSnapshot& f) {
        return studio::coupling::eval_pair_H(win, factor, factor_ref,
            fon_value, fon_value_ref, coeff_palette, msenergy_value, threeorb_index,
            threeorb_value, packs.threeorb.data(), fourorb_index, fourorb_value,
            packs.fourorb.data(), oneorb_row, f, reel.E_L, reel.fock_aa_row,
            reel.fock_aa, n_active, active_eri, reel.lagrangians);
    };

    // Coupled pairs of this cassette (see assemble_Y): CSR row K_i, partner mapped
    // to its local index, each unordered pair visited once under its lower key.
    const int* row_ptr = si_cassette.pair_row_ptr();
    const int* key_j   = si_cassette.pair_key_j();
    std::vector<double> C_K(static_cast<size_t>(n_micro), 0.0);
    std::vector<double> Hdiag(static_cast<size_t>(n), 0.0);
    for (int i = 0; i < n; ++i) {
        si_cassette.compute_C_L(si_cassette.K_indices[i], fons, C_K);
        double E = 0.0;
        for (int L : si_cassette.config_microstate_writes(si_cassette.K_indices[i]))
            E += C_K[L] * reel.E_L[L];
        Hdiag[i] = E;
    }

    // SA weights C^SA_L for the lagrangian per-L expansion.
    std::vector<double> C_sa(static_cast<size_t>(sa_cassette.n_total_microstates()), 0.0);
    {
        std::vector<double> C_tmp(
            static_cast<size_t>(sa_cassette.n_catalog_microstates()), 0.0);
        for (size_t k = 0; k < sa_cassette.K_indices.size(); ++k) {
            sa_cassette.compute_C_L(sa_cassette.K_indices[k], fons, C_tmp);
            for (int L : sa_cassette.config_microstate_writes(sa_cassette.K_indices[k]))
                C_sa[L] += sa_cassette.K_weights[k] * C_tmp[L];
        }
        for (int x = 0; x < sa_cassette.n_extra_microstates(); ++x)
            C_sa[sa_cassette.n_catalog_microstates() + x] = sa_cassette.extra_weights[x];
    }

    // Per-microstate weights of the occupation-difference channel: diagonal +
    // off-diagonal E terms + the damping chain's diagonal fold. SI-element
    // content only -- the lagrangian expansion feeds the arows entries and the
    // carriers, never this channel.
    std::vector<double> W_L(static_cast<size_t>(n_micro), 0.0);
    for (int i = 0; i < n; ++i) {
        const int K_i = si_cassette.K_indices[i];
        si_cassette.compute_C_L(K_i, fons, C_K);
        for (int L : si_cassette.config_microstate_writes(K_i))
            W_L[L] += cb[i] * c[i] * C_K[L];
    }

    for (int i = 0; i < n; ++i) {
        const int K_i = si_cassette.K_indices[i];
        for (long long p = row_ptr[K_i]; p < row_ptr[K_i + 1]; ++p) {
            const int j = si_cassette.local_index(key_j[p]);
            if (j < 0) continue;
            const studio::coupling::PairValues win =
                si_cassette.pair_values(p, win_scratch);
            const double cc = cb[i] * c[j] + cb[j] * c[i];

            double D = 1.0;
            const bool damped = damping_live && si_cassette.pair_ref(p).sh->damped;
            if (damped) {
                const double dE = Hdiag[i] - Hdiag[j];
                D = p1 * std::exp(-p2 * dE * dE * dE * dE);
                // H_KL dD/dtheta: dD = -4 p2 dE^3 D (dH_ii - dH_jj)/dtheta --
                // diagonal occupation-difference channels of K_i and K_j.
                const double H0 = EH(win, fons);
                const double chain = cc * H0 * (-4.0 * p2 * dE * dE * dE * D);
                si_cassette.compute_C_L(si_cassette.K_indices[i], fons, C_K);
                for (int L : si_cassette.config_microstate_writes(si_cassette.K_indices[i]))
                    W_L[L] += chain * C_K[L];
                si_cassette.compute_C_L(si_cassette.K_indices[j], fons, C_K);
                for (int L : si_cassette.config_microstate_writes(si_cassette.K_indices[j]))
                    W_L[L] -= chain * C_K[L];
            }

            // E terms: occupation-difference channel at the term's microstate.
            const int n_e = win.msenergy_ref.n / 2;   // (L, value id) per element
            for (int t = 0; t < n_e; ++t) {
                const int L = win.msenergy_ref[2 * t];
                const studio::grad::ValTerm e = studio::grad::load_val(
                    coeff_palette, msenergy_value[win.msenergy_ref[2 * t + 1]].word);
                W_L[L] += cc * D * e.coeff * fonp(e.fon_off, e.fon_n, fons);
            }

            // Three-orbital terms (K2b quartets): stored-arows rotation entries + a
            // kernel carrier each. Spin-fold: the energy term is
            // coeff*fon*(F_a - F_b); emit BOTH spin channels with folded sign
            // (alpha = +wt on F_a, beta = -wt on F_b).
            for (int t = 0; t < win.threeorb_ref.n; ++t) {
                const int row = win.threeorb_ref[t];
                const studio::coupling::ThreeOrbIndex& ip =
                    threeorb_index[packs.threeorb[2 * row]];
                const studio::grad::ValTerm f = studio::grad::load_val(
                    coeff_palette, threeorb_value[packs.threeorb[2 * row + 1]].word);
                const double wt = cc * D * f.coeff * fonp(f.fon_off, f.fon_n, fons);
                if (wt == 0.0) continue;
                const int rmo = active_mo_indices[ip.p];
                const int smo = active_mo_indices[ip.q];
                for (int s = 0; s < 2; ++s) {
                    const double wts = (s == 0) ? wt : -wt;
                    const SharedMatrix& Fr = (s == 0) ? reel.F_MO_arows_a_L[ip.microstate]
                                                      : reel.F_MO_arows_b_L[ip.microstate];
                    double** Fp = Fr->pointer(0);
                    // Index channel: M_Delta[p, r] += wts F[p, s],
                    // M_Delta[p, s] += wts F[r, p]. Stored as crew rows
                    // (1/2) M_Delta^T, hence row-side writes at 0.5.
                    for (int v = 0; v < nmo; ++v) {
                        Mp[rmo][v] += 0.5 * wts * Fp[ip.q][v];
                        Mp[smo][v] += 0.5 * wts * Fp[ip.p][v];
                    }
                    res.fock_carriers.push_back(FockCarrier{ip.microstate, s, ip.p, ip.q, wts});
                }
            }

            // One-orbital terms: per-L expansion with weights C^SA_L n^s_from.
            for (int t = 0; t < win.oneorb_ref.n; ++t) {
                const studio::coupling::OneOrbRow& row = oneorb_row[win.oneorb_ref[t]];
                const studio::grad::ValTerm w =
                    studio::grad::load_val(coeff_palette, row.word);
                const double wt = cc * D * w.coeff * fonp(w.fon_off, w.fon_n, fons);
                if (wt == 0.0) continue;
                const studio::LagrangianPair& pr = sa_cassette.lagrangian_pair(row.pair);
                const int rmo = active_mo_indices[pr.orb_from];
                const int smo = active_mo_indices[pr.orb_to];
                for (int L : sa_cassette.microstates()) {
                    if (C_sa[L] == 0.0) continue;
                    const studio::Microstate& m = sa_cassette.microstate(L);
                    for (int s = 0; s < 2; ++s) {
                        const double occ = (s == 0) ? m.alpha[pr.orb_from]
                                                    : m.beta[pr.orb_from];
                        if (occ == 0.0) continue;
                        const double wL = wt * C_sa[L] * occ;
                        const SharedMatrix& Fr = (s == 0) ? reel.F_MO_arows_a_L[L]
                                                          : reel.F_MO_arows_b_L[L];
                        double** Fp = Fr->pointer(0);
                        for (int v = 0; v < nmo; ++v) {
                            Mp[rmo][v] += 0.5 * wL * Fp[pr.orb_to][v];
                            Mp[smo][v] += 0.5 * wL * Fp[pr.orb_from][v];
                        }
                        res.fock_carriers.push_back(
                            FockCarrier{L, s, pr.orb_from, pr.orb_to, wL});
                    }
                }
            }

            // Four-orbital (K2c ERI) terms: Coulomb carriers (rotation entries are
            // MO elements of J(C_x C_y^T)).
            for (int t = 0; t < win.fourorb_ref.n; ++t) {
                const int row = win.fourorb_ref[t];
                const studio::coupling::FourOrbIndex& ip =
                    fourorb_index[packs.fourorb[2 * row]];
                const studio::grad::ValTerm g = studio::grad::load_val(
                    coeff_palette, fourorb_value[packs.fourorb[2 * row + 1]].word);
                const double wt = cc * D * g.coeff * fonp(g.fon_off, g.fon_n, fons);
                if (wt == 0.0) continue;
                res.eri_carriers.push_back(EriCarrier{ip.p, ip.q, ip.r, ip.s, wt});
            }
        }
    }

    // Occupation-difference channel: A^w[u,v] = sum_{L,s} W_L n^s_{u,L}
    // F^s_L[u,v]; X[pq] += A[p,q] - A[q,p]. Rows by orbital class: core u read
    // G_tot = sum_L W_L (F^a_L + F^b_L); active i reads G_i = sum_{L,s} W_L
    // n^s_{i,L} F^s_L; virtual rows vanish. Each weighted Fock is one cache
    // accumulation + one row-block MO transform.
    {
        const SharedMatrix& Ca = reel.Ca_fock_transform;
        const int nso = Ca->rowspi()[0];
        double** Cp = Ca->pointer(0);
        auto F_AO = std::make_shared<Matrix>("F_w", nso, nso);
        auto Gmat = std::make_shared<Matrix>("G", nso, nmo);
        std::vector<double> V_a(static_cast<size_t>(n_micro), 0.0);
        std::vector<double> V_b(static_cast<size_t>(n_micro), 0.0);

        std::vector<int> cls(static_cast<size_t>(nmo), 2);
        for (int u = 0; u < Ncore; ++u) cls[u] = 0;
        std::vector<int> act_order(static_cast<size_t>(nmo), -1);
        for (int i = 0; i < n_active; ++i) {
            cls[active_mo_indices[i]] = 1;
            act_order[active_mo_indices[i]] = i;
        }

        auto core_rows = std::make_shared<Matrix>("A_core", std::max(Ncore, 1), nmo);
        std::vector<std::vector<double>> act_rows(static_cast<size_t>(n_active));

        if (Ncore > 0) {
            for (int L : si_cassette.microstates()) {
                V_a[L] = W_L[L];
                V_b[L] = W_L[L];
            }
            weighted_fock_AO(si_cassette, reel, H_core, pol, Ncore, n_active,
                             V_a, V_b, F_AO);
            Gmat->gemm(false, false, 1.0, F_AO, Ca, 0.0);
            // C_core^T G: first Ncore MO columns of Ca against G.
            C_DGEMM('T', 'N', Ncore, nmo, nso, 1.0, &Cp[0][0], nmo,
                    Gmat->pointer(0)[0], nmo, 0.0, core_rows->pointer(0)[0], nmo);
        }
        for (int i = 0; i < n_active; ++i) {
            std::fill(V_a.begin(), V_a.end(), 0.0);
            std::fill(V_b.begin(), V_b.end(), 0.0);
            bool any = false;
            for (int L : si_cassette.microstates()) {
                const auto& m = si_cassette.microstate(L);
                if (W_L[L] == 0.0) continue;
                V_a[L] = W_L[L] * m.alpha[i];
                V_b[L] = W_L[L] * m.beta[i];
                any = any || V_a[L] != 0.0 || V_b[L] != 0.0;
            }
            act_rows[i].assign(static_cast<size_t>(nmo), 0.0);
            if (!any) continue;
            weighted_fock_AO(si_cassette, reel, H_core, pol, Ncore, n_active,
                             V_a, V_b, F_AO);
            Gmat->gemm(false, false, 1.0, F_AO, Ca, 0.0);
            C_DGEMM('T', 'N', 1, nmo, nso, 1.0, &Cp[0][active_mo_indices[i]], nmo,
                    Gmat->pointer(0)[0], nmo, 0.0, act_rows[i].data(), nmo);
        }

        for (int u = 0; u < nmo; ++u) {
            if (cls[u] == 0) {
                for (int v = 0; v < nmo; ++v) Mp[u][v] += core_rows->pointer(0)[u][v];
            } else if (cls[u] == 1) {
                const auto& row = act_rows[act_order[u]];
                for (int v = 0; v < nmo; ++v) Mp[u][v] += row[v];
            }
        }
    }

    // X_m[pq] = d(c^T H c)/dtheta_pq, absolute. M is stored in crew
    // rows, M_stored = (1/2) M_Delta^T, so the antisym projection carries -2.
    for (int t = 0; t < rot.n(); ++t) {
        const auto& pq = rot.pairs[t];
        res.X[t] = -2.0 * (Mp[pq.first][pq.second] - Mp[pq.second][pq.first]);
    }

    return res;
}



namespace {

// Full MO transform M = C^T A C.
SharedMatrix mo_full(const SharedMatrix& A, const SharedMatrix& C) {
    const int nso = C->rowspi()[0];
    const int nmo = C->colspi()[0];
    auto G = std::make_shared<Matrix>("G", nso, nmo);
    auto M = std::make_shared<Matrix>("M", nmo, nmo);
    G->gemm(false, false, 1.0, A, C, 0.0);
    C_DGEMM('T', 'N', nmo, nmo, nso, 1.0, C->pointer(0)[0], nmo,
            G->pointer(0)[0], nmo, 0.0, M->pointer(0)[0], nmo);
    return M;
}

}  // namespace

AEffEngine::AEffEngine(const RotationSpace& rot,
                       const FonSystem& fsys,
                       const studio::Cassette& sa_cassette,
                       const studio::Reel& reel,
                       const SharedMatrix& H_core,
                       const scf::FockExchangePolicy& pol,
                       int Ncore,
                       const std::vector<int>& active_mo_indices,
                       psi::JK& jk,
                       double x_alpha,
                       std::shared_ptr<psi::UV> uv_potential)
    : rot_(rot), fsys_(fsys), sa_cassette_(sa_cassette), reel_(reel),
      H_core_(H_core), pol_(pol), Ncore_(Ncore), active_mo_(active_mo_indices),
      jk_(jk), x_alpha_(x_alpha), uv_(std::move(uv_potential)) {
    nmo_ = reel.Ca_fock_transform->colspi()[0];
    nso_ = reel.Ca_fock_transform->rowspi()[0];
    n_active_ = sa_cassette.n_active_orbitals();

    // XC content detection (the kernel evaluation points resolve lazily
    // through base_density).
    for (int L : sa_cassette.microstates()) {
        if (static_cast<size_t>(L) < reel.Vxc_arows_a_L.size() &&
            reel.Vxc_arows_a_L[L]) {
            kernel_xc_ = true;
            break;
        }
    }
    if (kernel_xc_ && !uv_)
        throw std::runtime_error(
            "REKS cpreks::AEffEngine: XC content needs a UV potential for "
            "the f_xc kernel (none supplied).");
    cls_.assign(static_cast<size_t>(nmo_), 2);
    act_order_.assign(static_cast<size_t>(nmo_), -1);
    for (int u = 0; u < Ncore_; ++u) cls_[u] = 0;
    for (int i = 0; i < n_active_; ++i) {
        cls_[active_mo_[i]] = 1;
        act_order_[active_mo_[i]] = i;
    }

    // SA-ensemble weights, extras included (A_eff is the SA Hessian).
    const int n_total = sa_cassette.n_total_microstates();
    C_sa_.assign(static_cast<size_t>(n_total), 0.0);
    {
        std::vector<double> C_tmp(
            static_cast<size_t>(sa_cassette.n_catalog_microstates()), 0.0);
        for (size_t k = 0; k < sa_cassette.K_indices.size(); ++k) {
            sa_cassette.compute_C_L(sa_cassette.K_indices[k],
                                    reel.fon_state[sa_cassette.sector()], C_tmp);
            for (int L : sa_cassette.config_microstate_writes(sa_cassette.K_indices[k]))
                C_sa_[L] += sa_cassette.K_weights[k] * C_tmp[L];
        }
        for (int x = 0; x < sa_cassette.n_extra_microstates(); ++x)
            C_sa_[sa_cassette.n_catalog_microstates() + x] =
                sa_cassette.extra_weights[x];
    }

    // G_tot / G_i: full MO weighted SA Focks for the 1e commutator channel.
    auto F_AO = std::make_shared<Matrix>("F_w", nso_, nso_);
    std::vector<double> V_a(static_cast<size_t>(n_total), 0.0);
    std::vector<double> V_b(static_cast<size_t>(n_total), 0.0);
    for (int L : sa_cassette.microstates()) {
        V_a[L] = C_sa_[L];
        V_b[L] = C_sa_[L];
    }
    weighted_fock_AO(sa_cassette, reel, H_core_, pol_, Ncore_, n_active_,
                     V_a, V_b, F_AO);
    G_tot_ = mo_full(F_AO, reel.Ca_fock_transform);
    G_act_.resize(static_cast<size_t>(n_active_));
    for (int i = 0; i < n_active_; ++i) {
        std::fill(V_a.begin(), V_a.end(), 0.0);
        std::fill(V_b.begin(), V_b.end(), 0.0);
        for (int L : sa_cassette.microstates()) {
            const auto& m = sa_cassette.microstate(L);
            V_a[L] = C_sa_[L] * m.alpha[i];
            V_b[L] = C_sa_[L] * m.beta[i];
        }
        weighted_fock_AO(sa_cassette, reel, H_core_, pol_, Ncore_, n_active_,
                         V_a, V_b, F_AO);
        G_act_[i] = mo_full(F_AO, reel.Ca_fock_transform);
    }

    // Omega_v vectors over the rotation space for every free SA variable.
    const int n_micro_cat = sa_cassette.n_catalog_microstates();
    std::vector<double> dC(static_cast<size_t>(n_micro_cat), 0.0);
    std::vector<double> d2C(static_cast<size_t>(n_micro_cat), 0.0);
    std::vector<double> dC_sa(static_cast<size_t>(n_total), 0.0);
    omega_.resize(fsys.sa.size());
    for (size_t v = 0; v < fsys_.sa.size(); ++v) {
        const FonVar& var = fsys_.sa[v];
        std::fill(dC_sa.begin(), dC_sa.end(), 0.0);
        for (size_t k = 0; k < sa_cassette.K_indices.size(); ++k) {
            const int K = sa_cassette.K_indices[k];
            sa_cassette.compute_weight_derivs(var.gen, K, var.g, var.comp,
                                              reel.fon_state[sa_cassette.sector()],
                                              dC, d2C);
            for (int L : sa_cassette.config_microstate_writes(K))
                dC_sa[L] += sa_cassette.K_weights[k] * dC[L];
        }
        // A^w rows with W_L = dC^SA_L/dn_v; Omega_v[pq] = d2E_SA/dn_v dtheta_pq
        // absolute = -2 x the crew-row antisym.
        SharedMatrix Gt;
        std::vector<SharedMatrix> Gi(static_cast<size_t>(n_active_));
        for (int L = 0; L < n_total; ++L) {
            V_a[L] = dC_sa[L];
            V_b[L] = dC_sa[L];
        }
        weighted_fock_AO(sa_cassette, reel, H_core_, pol_, Ncore_, n_active_,
                         V_a, V_b, F_AO);
        Gt = mo_full(F_AO, reel.Ca_fock_transform);
        for (int i = 0; i < n_active_; ++i) {
            std::fill(V_a.begin(), V_a.end(), 0.0);
            std::fill(V_b.begin(), V_b.end(), 0.0);
            for (int L : sa_cassette.microstates()) {
                const auto& m = sa_cassette.microstate(L);
                V_a[L] = dC_sa[L] * m.alpha[i];
                V_b[L] = dC_sa[L] * m.beta[i];
            }
            weighted_fock_AO(sa_cassette, reel, H_core_, pol_, Ncore_, n_active_,
                             V_a, V_b, F_AO);
            Gi[i] = mo_full(F_AO, reel.Ca_fock_transform);
        }
        auto A_at = [&](int u, int w) -> double {
            if (cls_[u] == 0) return Gt->pointer(0)[u][w];
            if (cls_[u] == 1) return Gi[act_order_[u]]->pointer(0)[u][w];
            return 0.0;
        };
        omega_[v].assign(static_cast<size_t>(rot_.n()), 0.0);
        for (int t = 0; t < rot_.n(); ++t) {
            const auto& pq = rot_.pairs[t];
            omega_[v][t] =
                -2.0 * (A_at(pq.first, pq.second) - A_at(pq.second, pq.first));
        }
    }
}

SharedMatrix AEffEngine::base_density(int L, bool beta) const {
    const auto& m = sa_cassette_.microstate(L);
    return occupation_density(reel_.Ca_fock_transform, nso_, Ncore_, active_mo_,
                              studio::base_density_index(m, n_active_, beta));
}

void AEffEngine::build_xc_kernels(size_t budget_doubles) {
    vx_kernels_.clear();
    if (!uv_ || !kernel_xc_) return;

    // Distinct (alpha, beta) occupation-bitmask pairs over the SA cassette;
    // distinct microstates may share one kernel evaluation point.
    std::vector<std::pair<int, int>> pairs;
    for (int L : sa_cassette_.microstates()) {
        const auto& m = sa_cassette_.microstate(L);
        const std::pair<int, int> key{studio::base_density_index(m, n_active_, false),
                                      studio::base_density_index(m, n_active_, true)};
        if (std::find(pairs.begin(), pairs.end(), key) == pairs.end()) pairs.push_back(key);
    }
    if (pairs.empty()) return;

    for (const auto& key : pairs) {
        uv_->set_D({occupation_density(reel_.Ca_fock_transform, nso_, Ncore_,
                                       active_mo_, key.first),
                    occupation_density(reel_.Ca_fock_transform, nso_, Ncore_,
                                       active_mo_, key.second)});
        auto kernel = uv_->evaluate_vx_kernel();
        // Kernel size is uniform (grid + functional only): the first one
        // projects the total. Over budget -> keep none (all-or-nothing).
        if (kernel->doubles * pairs.size() > budget_doubles) {
            vx_kernels_.clear();
            outfile->Printf(
                "       CP-REKS XC kernel cache disabled: %zu kernels need %.2f GiB "
                "(budget %.2f GiB); using per-iteration evaluation.\n",
                pairs.size(), 8.0 * kernel->doubles * pairs.size() / 1073741824.0,
                8.0 * budget_doubles / 1073741824.0);
            return;
        }
        vx_kernels_[key] = kernel;
    }
    size_t total_doubles = 0;
    for (const auto& kv : vx_kernels_) total_doubles += kv.second->doubles;
    outfile->Printf("       CP-REKS XC kernel cache: %zu kernels, %.2f GiB.\n",
                    vx_kernels_.size(), 8.0 * total_doubles / 1073741824.0);
}

std::vector<std::pair<SharedMatrix, SharedMatrix>> AEffEngine::xc_kernel_batch(
    const std::vector<int>& Ls,
    const std::vector<SharedMatrix>& R_a,
    const std::vector<SharedMatrix>& R_b) const {
    const size_t nreq = Ls.size();
    std::vector<std::pair<SharedMatrix, SharedMatrix>> out(nreq);
    if (nreq == 0) return out;
    std::map<int, std::vector<size_t>> by_L;
    for (size_t k = 0; k < nreq; ++k) by_L[Ls[k]].push_back(k);
    auto zero = std::make_shared<Matrix>("R_zero", nso_, nso_);
    for (const auto& kv : by_L) {
        const int L = kv.first;
        const auto& m = sa_cassette_.microstate(L);
        const auto hit = vx_kernels_.find(
            {studio::base_density_index(m, n_active_, false),
             studio::base_density_index(m, n_active_, true)});
        std::vector<SharedMatrix> Dx, Vx;
        for (size_t k : kv.second) {
            Dx.push_back(R_a[k] ? R_a[k] : zero);
            Dx.push_back(R_b[k] ? R_b[k] : zero);
            Vx.push_back(std::make_shared<Matrix>("Vx_a", nso_, nso_));
            Vx.push_back(std::make_shared<Matrix>("Vx_b", nso_, nso_));
        }
        // A cached kernel carries its own density; compute_Vx_cached needs no set_D.
        if (hit != vx_kernels_.end()) {
            uv_->compute_Vx_cached(*hit->second, Dx, Vx);
        } else {
            uv_->set_D({base_density(L, false), base_density(L, true)});
            uv_->compute_Vx(Dx, Vx);
        }
        for (size_t i = 0; i < kv.second.size(); ++i)
            out[kv.second[i]] = {Vx[2 * i], Vx[2 * i + 1]};
    }
    return out;
}

std::vector<double> AEffEngine::omega_dot(const std::vector<double>& Y) const {
    std::vector<double> out(omega_.size(), 0.0);
    for (size_t v = 0; v < omega_.size(); ++v) {
        double s = 0.0;
        for (int t = 0; t < rot_.n(); ++t) s += omega_[v][t] * Y[t];
        out[v] = s;
    }
    return out;
}

std::vector<double> AEffEngine::diagonal() const {
    // Orbital-energy-difference estimate from the diagonal of the SA
    // generalized Fock combinations; floored away from zero.
    std::vector<double> d(static_cast<size_t>(rot_.n()), 1.0);
    auto eps = [&](int u) -> double {
        if (cls_[u] == 0) return G_tot_->pointer(0)[u][u] * 0.5;
        if (cls_[u] == 1) return G_act_[act_order_[u]]->pointer(0)[u][u];
        return G_tot_->pointer(0)[u][u] * 0.5;
    };
    for (int t = 0; t < rot_.n(); ++t) {
        const auto& pq = rot_.pairs[t];
        const double g = 2.0 * std::abs(eps(pq.second) - eps(pq.first));
        d[t] = std::max(g, 0.05);
    }
    return d;
}

std::vector<double> AEffEngine::apply(const std::vector<double>& Y,
                                      bool fon_fold) const {
    return apply_block({Y}, fon_fold)[0];
}

std::vector<std::vector<double>> AEffEngine::apply_block(
    const std::vector<std::vector<double>>& Ys, bool fon_fold) const {
    const auto Bs = lagrangian_fock_B_block(Ys);
    std::vector<std::vector<double>> out(Ys.size());
    for (size_t c = 0; c < Ys.size(); ++c) {
        double** Bp = Bs[c]->pointer(0);
        std::vector<double> AY(static_cast<size_t>(rot_.n()), 0.0);
        // A Y = (dg/dtheta) Y, absolute = -2 x the crew-row antisym.
        for (int t = 0; t < rot_.n(); ++t) {
            const auto& pq = rot_.pairs[t];
            AY[t] = -2.0 * (Bp[pq.first][pq.second] - Bp[pq.second][pq.first]);
        }

        // Schur fold: A_eff Y = A Y - Omega H_nn^{-1} Omega^T Y, per
        // generation (H_nn cross-generation blocks vanish).
        if (fon_fold && !fsys_.sa.empty()) {
            const std::vector<double> oy = omega_dot(Ys[c]);
            int off = 0;
            for (int gen = 0; gen < studio::kMaxGen; ++gen) {
                const int n = fsys_.n_sa_gen[gen];
                if (n == 0) continue;
                std::vector<double> rhs(oy.begin() + off, oy.begin() + off + n);
                std::vector<double> Hcopy = fsys_.H_nn[gen];
                std::vector<int> ipiv(static_cast<size_t>(n), 0);
                const int info = C_DGESV(n, 1, Hcopy.data(), n, ipiv.data(),
                                         rhs.data(), n);
                if (info != 0) {
                    throw std::runtime_error(
                        "REKS cpreks::AEffEngine::apply: H_nn solve failed (gen " +
                        std::to_string(gen) + ", info " + std::to_string(info) + ").");
                }
                for (int v = 0; v < n; ++v)
                    for (int t = 0; t < rot_.n(); ++t)
                        AY[t] -= omega_[off + v][t] * rhs[v];
                off += n;
            }
        }
        out[c] = std::move(AY);
    }
    return out;
}

SharedMatrix AEffEngine::lagrangian_fock_B(const std::vector<double>& Y) const {
    return lagrangian_fock_B_block({Y})[0];
}

std::vector<SharedMatrix> AEffEngine::lagrangian_fock_B_block(
    const std::vector<std::vector<double>>& Ys) const {
    const int nmo = nmo_;
    const int nY = static_cast<int>(Ys.size());
    std::vector<SharedMatrix> Bs(static_cast<size_t>(nY));
    if (nY == 0) return Bs;

    // Antisymmetric Ytilde per column: theta_pq mixes +C_q into p, -C_p into
    // q (matches the X assembly).
    std::vector<SharedMatrix> Yts(static_cast<size_t>(nY));
    for (int c = 0; c < nY; ++c) {
        Yts[c] = std::make_shared<Matrix>("Yt", nmo, nmo);
        double** Yp = Yts[c]->pointer(0);
        for (int t = 0; t < rot_.n(); ++t) {
            const auto& pq = rot_.pairs[t];
            Yp[pq.first][pq.second] = Ys[c][t];
            Yp[pq.second][pq.first] = -Ys[c][t];
        }
        Bs[c] = std::make_shared<Matrix>("B_Z", nmo, nmo);
    }

    // 1e channel: row-class rows of the commutators [G, Yt], per column.
    for (int c = 0; c < nY; ++c) {
        double** Bp = Bs[c]->pointer(0);
        auto comm = [&](const SharedMatrix& G) {
            auto M1 = std::make_shared<Matrix>("GY", nmo, nmo);
            M1->gemm(false, false, 1.0, G, Yts[c], 0.0);
            M1->gemm(false, false, -1.0, Yts[c], G, 1.0);
            return M1;  // [G, Yt]
        };
        const auto Ct = comm(G_tot_);
        std::vector<SharedMatrix> Ci(static_cast<size_t>(n_active_));
        for (int i = 0; i < n_active_; ++i) Ci[i] = comm(G_act_[i]);
        for (int u = 0; u < nmo; ++u) {
            if (cls_[u] == 0) {
                for (int v = 0; v < nmo; ++v) Bp[u][v] += Ct->pointer(0)[u][v];
            } else if (cls_[u] == 1) {
                double** Cip = Ci[act_order_[u]]->pointer(0);
                for (int v = 0; v < nmo; ++v) Bp[u][v] += Cip[u][v];
            }
        }
    }

    // 2e channel. The rotation-induced density of microstate L, spin s is
    // W^{Y,s}_L = Ca Yt N^s_L Ca^T = B_core + sum_i n^s_{L,i} B_i with
    // B_core = (Ca Yt)[:,core] Ca[:,core]^T and B_i = (Ca Yt)[:,a_i] Ca[:,a_i]^T,
    // since every microstate occupation is 0/1 over the same orbital set. J and
    // K are linear, so ONE JK pass over the (1 + Na) factor pairs per column
    // serves every (L, spin); the microstate weights fold the results after:
    //   I_tot    = 8 S0 J[B_core] + 4 sum_i S1_i J[B_i]
    //              - g (2 S0 Ks[B_core] + sum_i S1_i Ks[B_i])
    //   I_act[i] = 4 S1_i J[B_core] + 2 sum_j S2_ij J[B_j]
    //              - g (S1_i Ks[B_core] + sum_j T2_ij Ks[B_j])
    //   S0 = sum_L C_L, S1_i = sum_L C_L (na_i + nb_i),
    //   S2_ij = sum_L C_L (na_i + nb_i)(na_j + nb_j),
    //   T2_ij = sum_L C_L (na_i na_j + nb_i nb_j),
    //   Ks[B] = K[B] + K[B]^T, J of the symmetric part R = B + B^T is 2 J[B].
    // The f_xc kernel differs per L, so its input R^s_L = R_core + sum_i
    // n^s_{L,i} R_i is assembled per (column, L, spin) from the same pieces.
    {
        const SharedMatrix& Ca = reel_.Ca_fock_transform;
        const bool use_k = (x_alpha_ != 0.0);
        const bool has_core = Ncore_ > 0;
        const int p_act0 = has_core ? 1 : 0;    // factor-pair index of active 0
        const int n_pairs = p_act0 + n_active_;  // factor pairs per column

        std::vector<int> Ls;
        for (int L : sa_cassette_.microstates())
            if (C_sa_[L] != 0.0) Ls.push_back(L);
        double S0 = 0.0;
        std::vector<double> S1(static_cast<size_t>(n_active_), 0.0);
        std::vector<double> S2(static_cast<size_t>(n_active_) * n_active_, 0.0);
        std::vector<double> T2(static_cast<size_t>(n_active_) * n_active_, 0.0);
        for (int L : Ls) {
            const auto& m = sa_cassette_.microstate(L);
            const double w = C_sa_[L];
            S0 += w;
            for (int i = 0; i < n_active_; ++i) {
                const double ni = m.alpha[i] + m.beta[i];
                S1[i] += w * ni;
                for (int j = 0; j < n_active_; ++j) {
                    const size_t ij = static_cast<size_t>(i) * n_active_ + j;
                    S2[ij] += w * ni * (m.alpha[j] + m.beta[j]);
                    T2[ij] += w * (m.alpha[i] * m.alpha[j] + m.beta[i] * m.beta[j]);
                }
            }
        }

        // Right factors, shared by every column; left factors carry Yt.
        auto column_block = [&](const SharedMatrix& M, int first, int ncol) {
            auto blk = std::make_shared<Matrix>("cols", nso_, ncol);
            for (int o = 0; o < ncol; ++o)
                C_DCOPY(nso_, &M->pointer(0)[0][first + o], nmo,
                        &blk->pointer(0)[0][o], ncol);
            return blk;
        };
        SharedMatrix cr_core;
        if (has_core) cr_core = column_block(Ca, 0, Ncore_);
        std::vector<SharedMatrix> cr_act(static_cast<size_t>(n_active_));
        for (int i = 0; i < n_active_; ++i) cr_act[i] = column_block(Ca, active_mo_[i], 1);

        auto& C_left = jk_.C_left();
        auto& C_right = jk_.C_right();
        C_left.clear();
        C_right.clear();
        auto CY = std::make_shared<Matrix>("CY", nso_, nmo);
        for (int c = 0; c < nY; ++c) {
            CY->gemm(false, false, 1.0, Ca, Yts[c], 0.0);
            if (has_core) {
                C_left.push_back(column_block(CY, 0, Ncore_));
                C_right.push_back(cr_core);
            }
            for (int i = 0; i < n_active_; ++i) {
                C_left.push_back(column_block(CY, active_mo_[i], 1));
                C_right.push_back(cr_act[i]);
            }
        }
        jk_.compute();
        const auto& Js = jk_.J();
        const auto& Ks = jk_.K();
        auto pair_of = [&](int c, int p) { return static_cast<size_t>(c) * n_pairs + p; };

        // f_xc kernel requests: R^s_L per (column, L); one compute_Vx per
        // microstate across all columns.
        std::vector<std::pair<SharedMatrix, SharedMatrix>> Vx_req;
        if (kernel_xc_) {
            const auto& CLs = jk_.C_left();
            const auto& CRs = jk_.C_right();
            auto sym_density = [&](size_t jd) {
                auto R = std::make_shared<Matrix>("R_piece", nso_, nso_);
                R->gemm(false, true, 1.0, CLs[jd], CRs[jd], 0.0);
                R->add(R->transpose());
                return R;
            };
            std::vector<int> req_L;
            std::vector<SharedMatrix> req_Ra, req_Rb;
            for (int c = 0; c < nY; ++c) {
                SharedMatrix R_core;
                if (has_core) R_core = sym_density(pair_of(c, 0));
                std::vector<SharedMatrix> R_act(static_cast<size_t>(n_active_));
                for (int i = 0; i < n_active_; ++i)
                    R_act[i] = sym_density(pair_of(c, p_act0 + i));
                for (int L : Ls) {
                    const auto& m = sa_cassette_.microstate(L);
                    SharedMatrix Rs[2];
                    for (int s = 0; s < 2; ++s) {
                        auto R = std::make_shared<Matrix>("R_trial", nso_, nso_);
                        if (has_core) R->copy(R_core);
                        for (int i = 0; i < n_active_; ++i) {
                            const double n = (s == 0) ? m.alpha[i] : m.beta[i];
                            if (n != 0.0) R->axpy(n, R_act[i]);
                        }
                        Rs[s] = R;
                    }
                    req_L.push_back(L);
                    req_Ra.push_back(Rs[0]);
                    req_Rb.push_back(Rs[1]);
                }
            }
            Vx_req = xc_kernel_batch(req_L, req_Ra, req_Rb);
        }

        // AO aggregates per column: I rows by class.
        auto I_tot = std::make_shared<Matrix>("I_tot", nso_, nso_);
        std::vector<SharedMatrix> I_act(static_cast<size_t>(n_active_));
        for (int i = 0; i < n_active_; ++i)
            I_act[i] = std::make_shared<Matrix>("I_i", nso_, nso_);
        auto Ksym = std::make_shared<Matrix>("Ksym", nso_, nso_);
        double** Cp = Ca->pointer(0);
        auto Gm = std::make_shared<Matrix>("Gm", nso_, nmo);
        auto core_rows = std::make_shared<Matrix>("cr", std::max(Ncore_, 1), nmo);
        std::vector<std::vector<double>> act_rows(static_cast<size_t>(n_active_));
        for (int c = 0; c < nY; ++c) {
            I_tot->zero();
            for (int i = 0; i < n_active_; ++i) I_act[i]->zero();
            if (has_core) {
                const size_t jd = pair_of(c, 0);
                I_tot->axpy(8.0 * S0, Js[jd]);
                for (int i = 0; i < n_active_; ++i) I_act[i]->axpy(4.0 * S1[i], Js[jd]);
                if (use_k) {
                    Ksym->copy(Ks[jd]);
                    Ksym->add(Ks[jd]->transpose());
                    I_tot->axpy(-2.0 * x_alpha_ * S0, Ksym);
                    for (int i = 0; i < n_active_; ++i)
                        I_act[i]->axpy(-x_alpha_ * S1[i], Ksym);
                }
            }
            for (int j = 0; j < n_active_; ++j) {
                const size_t jd = pair_of(c, p_act0 + j);
                I_tot->axpy(4.0 * S1[j], Js[jd]);
                for (int i = 0; i < n_active_; ++i)
                    I_act[i]->axpy(2.0 * S2[static_cast<size_t>(i) * n_active_ + j], Js[jd]);
                if (use_k) {
                    Ksym->copy(Ks[jd]);
                    Ksym->add(Ks[jd]->transpose());
                    I_tot->axpy(-x_alpha_ * S1[j], Ksym);
                    for (int i = 0; i < n_active_; ++i)
                        I_act[i]->axpy(-x_alpha_ * T2[static_cast<size_t>(i) * n_active_ + j],
                                       Ksym);
                }
            }

            // f_xc kernel rows: dF^s_L picks V^s (alpha-beta coupled inside);
            // core occupation 1 in both spins, active row i spin-resolved.
            if (kernel_xc_) {
                for (size_t u = 0; u < Ls.size(); ++u) {
                    const int L = Ls[u];
                    const auto& vx = Vx_req[static_cast<size_t>(c) * Ls.size() + u];
                    const auto& m = sa_cassette_.microstate(L);
                    I_tot->axpy(C_sa_[L], vx.first);
                    I_tot->axpy(C_sa_[L], vx.second);
                    for (int i = 0; i < n_active_; ++i) {
                        const double na = m.alpha[i];
                        const double nb = m.beta[i];
                        if (na != 0.0) I_act[i]->axpy(C_sa_[L] * na, vx.first);
                        if (nb != 0.0) I_act[i]->axpy(C_sa_[L] * nb, vx.second);
                    }
                }
            }

            double** Bp = Bs[c]->pointer(0);
            if (Ncore_ > 0) {
                Gm->gemm(false, false, 1.0, I_tot, Ca, 0.0);
                C_DGEMM('T', 'N', Ncore_, nmo, nso_, 1.0, &Cp[0][0], nmo,
                        Gm->pointer(0)[0], nmo, 0.0, core_rows->pointer(0)[0], nmo);
            }
            for (int i = 0; i < n_active_; ++i) {
                act_rows[i].assign(static_cast<size_t>(nmo), 0.0);
                Gm->gemm(false, false, 1.0, I_act[i], Ca, 0.0);
                C_DGEMM('T', 'N', 1, nmo, nso_, 1.0, &Cp[0][active_mo_[i]], nmo,
                        Gm->pointer(0)[0], nmo, 0.0, act_rows[i].data(), nmo);
            }
            for (int u = 0; u < nmo; ++u) {
                if (cls_[u] == 0) {
                    for (int v = 0; v < nmo; ++v) Bp[u][v] += core_rows->pointer(0)[u][v];
                } else if (cls_[u] == 1) {
                    const auto& row = act_rows[act_order_[u]];
                    for (int v = 0; v < nmo; ++v) Bp[u][v] += row[v];
                }
            }
        }
        C_left.clear();
        C_right.clear();
    }

    return Bs;
}

SharedMatrix AEffEngine::lagrangian_fock_W_delta(
    const std::vector<double>& Z) const {
    const int nmo = nmo_;
    auto Zt = std::make_shared<Matrix>("Zt", nmo, nmo);
    double** Zp = Zt->pointer(0);
    for (int t = 0; t < rot_.n(); ++t) {
        const auto& pq = rot_.pairs[t];
        Zp[pq.first][pq.second] = Z[t];
        Zp[pq.second][pq.first] = -Z[t];
    }

    // B0: class-row crew Lagrangian Fock at the C^SA weights.
    auto B0 = std::make_shared<Matrix>("B0", nmo, nmo);
    double** B0p = B0->pointer(0);
    for (int u = 0; u < nmo; ++u) {
        if (cls_[u] == 0) {
            double** Gp = G_tot_->pointer(0);
            for (int v = 0; v < nmo; ++v) B0p[u][v] = Gp[u][v];
        } else if (cls_[u] == 1) {
            double** Gp = G_act_[act_order_[u]]->pointer(0);
            for (int v = 0; v < nmo; ++v) B0p[u][v] = Gp[u][v];
        }
    }

    // delta = [Zt, B0]: the Pulay correction minus the Jacobian-form 1e rows.
    auto D = std::make_shared<Matrix>("BZ_W_delta", nmo, nmo);
    D->gemm(false, false, 1.0, Zt, B0, 0.0);
    D->gemm(false, false, -1.0, B0, Zt, 1.0);
    return D;
}

void AEffEngine::add_carrier_kernel(const std::vector<FockCarrier>& fock_carriers,
                                    const std::vector<EriCarrier>& eri_carriers,
                                    std::vector<double>& X,
                                    SharedMatrix M_out) const {
    std::vector<std::vector<FockCarrier>> fls{fock_carriers};
    std::vector<std::vector<EriCarrier>> els{eri_carriers};
    std::vector<std::vector<double>*> Xs{&X};
    add_carrier_kernel_block(fls, els, Xs, {M_out});
}

void AEffEngine::add_carrier_kernel_block(
    const std::vector<std::vector<FockCarrier>>& fock_lists,
    const std::vector<std::vector<EriCarrier>>& eri_lists,
    std::vector<std::vector<double>*>& Xs,
    const std::vector<SharedMatrix>& M_outs) const {
    const size_t nT = fock_lists.size();
    const SharedMatrix& Ca = reel_.Ca_fock_transform;
    double** Cp = Ca->pointer(0);

    // Per-target slot construction; one shared JK density list. The slot
    // structure and FP accumulation order per target match the single call.
    struct SlotInfo { int L; int spin; bool eri; std::pair<int, int> pair; };
    std::vector<std::vector<SlotInfo>> slots(nT);
    std::vector<std::vector<int>> slot_jk(nT);   // JK density index per slot
    std::vector<std::map<std::pair<int, int>, int>> eri_pair_slot(nT);

    auto& C_left = jk_.C_left();
    auto& C_right = jk_.C_right();
    C_left.clear();
    C_right.clear();
    bool any = false;
    for (size_t t = 0; t < nT; ++t) {
        if (fock_lists[t].empty() && eri_lists[t].empty()) continue;
        any = true;
        // Aggregate Fock carriers by (L, spin): D^{(L,s)} = sum w C_s C_r^T.
        // Each aggregate is one rank-(#terms) JK density; the kernel
        // contraction is linear in the density.
        std::map<std::pair<int, int>, std::vector<const FockCarrier*>> by_slot;
        for (const FockCarrier& fc : fock_lists[t])
            by_slot[{fc.L, fc.spin}].push_back(&fc);
        for (const auto& kv : by_slot) {
            const int nterm = static_cast<int>(kv.second.size());
            auto cl = std::make_shared<Matrix>("cl", nso_, nterm);
            auto cr = std::make_shared<Matrix>("cr", nso_, nterm);
            for (int tt = 0; tt < nterm; ++tt) {
                const FockCarrier& fc = *kv.second[tt];
                // D += w C_s C_r^T  (one-sided; w folded into the left factor).
                for (int mu = 0; mu < nso_; ++mu) {
                    cl->pointer(0)[mu][tt] = fc.weight * Cp[mu][active_mo_[fc.s]];
                    cr->pointer(0)[mu][tt] = Cp[mu][active_mo_[fc.r]];
                }
            }
            slot_jk[t].push_back(static_cast<int>(C_left.size()));
            C_left.push_back(cl);
            C_right.push_back(cr);
            slots[t].push_back({kv.first.first, kv.first.second, false, {}});
        }
        // Unique active pairs of the ERI carriers (Coulomb-only densities).
        for (const EriCarrier& ec : eri_lists[t]) {
            eri_pair_slot[t].emplace(std::make_pair(ec.r, ec.s), 0);
            eri_pair_slot[t].emplace(std::make_pair(ec.p, ec.q), 0);
        }
        for (auto& kv : eri_pair_slot[t]) {
            auto cl = std::make_shared<Matrix>("cl", nso_, 1);
            auto cr = std::make_shared<Matrix>("cr", nso_, 1);
            for (int mu = 0; mu < nso_; ++mu) {
                cl->pointer(0)[mu][0] = Cp[mu][active_mo_[kv.first.first]];
                cr->pointer(0)[mu][0] = Cp[mu][active_mo_[kv.first.second]];
            }
            kv.second = static_cast<int>(C_left.size());
            C_left.push_back(cl);
            C_right.push_back(cr);
            slots[t].push_back({-1, -1, true, kv.first});
            slot_jk[t].push_back(kv.second);
        }
    }
    if (!any) return;
    jk_.compute();
    const auto& Js = jk_.J();
    const auto& Ks = jk_.K();

    // f_xc kernel requests: per (target, L) symmetric carrier densities
    // R^s = D + D^T from the slot factors; one compute_Vx per microstate.
    std::vector<std::vector<size_t>> xc_req_of(nT);  // per t: request per uniq L
    std::vector<std::vector<int>> xc_uniq_L(nT);
    std::vector<std::pair<SharedMatrix, SharedMatrix>> Vx_req;
    if (kernel_xc_) {
        const auto& CLs = jk_.C_left();
        const auto& CRs = jk_.C_right();
        std::vector<int> req_L;
        std::vector<SharedMatrix> req_Ra, req_Rb;
        for (size_t t = 0; t < nT; ++t) {
            std::map<int, std::array<int, 2>> by_L;
            for (size_t d = 0; d < slots[t].size(); ++d) {
                if (slots[t][d].eri) continue;
                auto it = by_L.emplace(slots[t][d].L,
                                       std::array<int, 2>{-1, -1}).first;
                it->second[slots[t][d].spin] = static_cast<int>(d);
            }
            for (const auto& kv : by_L) {
                SharedMatrix Ra, Rb;
                for (int s = 0; s < 2; ++s) {
                    const int d = kv.second[s];
                    if (d < 0) continue;
                    const size_t jd = static_cast<size_t>(slot_jk[t][d]);
                    auto R = std::make_shared<Matrix>("R_carr", nso_, nso_);
                    R->gemm(false, true, 1.0, CLs[jd], CRs[jd], 0.0);
                    R->add(R->transpose());
                    (s == 0 ? Ra : Rb) = R;
                }
                xc_uniq_L[t].push_back(kv.first);
                xc_req_of[t].push_back(req_L.size());
                req_L.push_back(kv.first);
                req_Ra.push_back(Ra);
                req_Rb.push_back(Rb);
            }
        }
        Vx_req = xc_kernel_batch(req_L, req_Ra, req_Rb);
    }

    auto Gm = std::make_shared<Matrix>("Gm", nso_, nmo_);
    auto core_rows = std::make_shared<Matrix>("cr2", std::max(Ncore_, 1), nmo_);
    std::vector<std::vector<double>> act_rows(static_cast<size_t>(n_active_));
    auto Ksym = std::make_shared<Matrix>("Ksym", nso_, nso_);
    auto I_tot = std::make_shared<Matrix>("I_tot", nso_, nso_);
    std::vector<SharedMatrix> I_act(static_cast<size_t>(n_active_));
    for (int i = 0; i < n_active_; ++i)
        I_act[i] = std::make_shared<Matrix>("I_i", nso_, nso_);

    for (size_t t = 0; t < nT; ++t) {
        if (fock_lists[t].empty() && eri_lists[t].empty()) continue;
        std::vector<double>& X = *Xs[t];
        const SharedMatrix& M_out = M_outs[t];

        // Fock-carrier channel: per slot (L, s), I^{s'} = J(D + D^T) - g
        // K-part; contribution to X via the occupation-pattern rows of L.
        I_tot->zero();
        for (int i = 0; i < n_active_; ++i) I_act[i]->zero();
        bool any_fock = false;
        for (size_t d = 0; d < slots[t].size(); ++d) {
            if (slots[t][d].eri) continue;
            any_fock = true;
            const int jd = slot_jk[t][d];
            // sa_cassette dispatches the full global-L space (catalog + extras).
            const auto& m = sa_cassette_.microstate(slots[t][d].L);
            const int s = slots[t][d].spin;
            // x_alpha == 0: the JK object carries no K vector; skip K reads.
            const bool use_k = (x_alpha_ != 0.0);
            if (use_k) {
                Ksym->copy(Ks[jd]);
                Ksym->add(Ks[jd]->transpose());
            }
            I_tot->axpy(2.0 * 2.0, Js[jd]);
            if (use_k) I_tot->axpy(-x_alpha_, Ksym);
            for (int i = 0; i < n_active_; ++i) {
                const double na = m.alpha[i];
                const double nb = m.beta[i];
                I_act[i]->axpy((na + nb) * 2.0, Js[jd]);
                const double ns = (s == 0) ? na : nb;
                if (use_k && ns != 0.0) I_act[i]->axpy(-x_alpha_ * ns, Ksym);
            }
        }
        // f_xc kernel of the carrier densities, evaluated at each carrier's
        // own microstate densities; rows via that L's occupation pattern.
        if (kernel_xc_) {
            for (size_t u = 0; u < xc_uniq_L[t].size(); ++u) {
                const int L = xc_uniq_L[t][u];
                const auto& vx = Vx_req[xc_req_of[t][u]];
                const auto& m = sa_cassette_.microstate(L);
                any_fock = true;
                I_tot->axpy(1.0, vx.first);
                I_tot->axpy(1.0, vx.second);
                for (int i = 0; i < n_active_; ++i) {
                    const double na = m.alpha[i];
                    const double nb = m.beta[i];
                    if (na != 0.0) I_act[i]->axpy(na, vx.first);
                    if (nb != 0.0) I_act[i]->axpy(nb, vx.second);
                }
            }
        }
        if (any_fock) {
            if (Ncore_ > 0) {
                Gm->gemm(false, false, 1.0, I_tot, Ca, 0.0);
                C_DGEMM('T', 'N', Ncore_, nmo_, nso_, 1.0, &Cp[0][0], nmo_,
                        Gm->pointer(0)[0], nmo_, 0.0, core_rows->pointer(0)[0], nmo_);
            }
            for (int i = 0; i < n_active_; ++i) {
                act_rows[i].assign(static_cast<size_t>(nmo_), 0.0);
                Gm->gemm(false, false, 1.0, I_act[i], Ca, 0.0);
                C_DGEMM('T', 'N', 1, nmo_, nso_, 1.0, &Cp[0][active_mo_[i]], nmo_,
                        Gm->pointer(0)[0], nmo_, 0.0, act_rows[i].data(), nmo_);
            }
            auto B_at = [&](int u, int v) -> double {
                if (cls_[u] == 0) return core_rows->pointer(0)[u][v];
                if (cls_[u] == 1) return act_rows[act_order_[u]][v];
                return 0.0;
            };
            // Kernel channel: B_at rows = M_Delta^T; crew-row M_out
            // takes 0.5, absolute X takes -2 x 0.5 = -1 x antisym.
            for (int tt = 0; tt < rot_.n(); ++tt) {
                const auto& pq = rot_.pairs[tt];
                X[tt] -= B_at(pq.first, pq.second) - B_at(pq.second, pq.first);
            }
            if (M_out) {
                double** Mo = M_out->pointer(0);
                for (int u = 0; u < nmo_; ++u)
                    for (int v = 0; v < nmo_; ++v) Mo[u][v] += 0.5 * B_at(u, v);
            }
        }

        // ERI-carrier channel: rotation entries of (p,q|r,s) read MO elements
        // of J(C_x C_y^T) -- delta positions p/q via J(D_rs), r/s via J(D_pq).
        if (!eri_lists[t].empty()) {
            std::map<std::pair<int, int>, SharedMatrix> Jmo;
            for (const auto& kv : eri_pair_slot[t])
                Jmo[kv.first] = mo_full(Js[kv.second], Ca);
            for (const EriCarrier& ec : eri_lists[t]) {
                // (v,q|r,s) = [J(C_r C_s^T)]_MO[v,q] exactly: J of the
                // one-sided pair density reproduces the single Mulliken ERI,
                // no doubling. ERI channel: crew-row M_out at
                // 0.5 x weight, absolute X at -2 x 0.5 = -1 x weight.
                double** Jrs = Jmo[{ec.r, ec.s}]->pointer(0);
                double** Jpq = Jmo[{ec.p, ec.q}]->pointer(0);
                const int pmo = active_mo_[ec.p];
                const int qmo = active_mo_[ec.q];
                const int rmo = active_mo_[ec.r];
                const int smo = active_mo_[ec.s];
                const double wh = 0.5 * ec.weight;
                const double wx = -ec.weight;
                for (int v = 0; v < nmo_; ++v) {
                    add_rot(X, rot_, nmo_, pmo, v, wx * Jrs[v][qmo]);
                    add_rot(X, rot_, nmo_, qmo, v, wx * Jrs[pmo][v]);
                    add_rot(X, rot_, nmo_, rmo, v, wx * Jpq[v][smo]);
                    add_rot(X, rot_, nmo_, smo, v, wx * Jpq[rmo][v]);
                }
                if (M_out) {
                    double** Mo = M_out->pointer(0);
                    for (int v = 0; v < nmo_; ++v) {
                        Mo[pmo][v] += wh * Jrs[v][qmo];
                        Mo[qmo][v] += wh * Jrs[pmo][v];
                        Mo[rmo][v] += wh * Jpq[v][smo];
                        Mo[smo][v] += wh * Jpq[rmo][v];
                    }
                }
            }
        }
    }
    C_left.clear();
    C_right.clear();
}

namespace {
/// One target's Krylov state in the lockstep block solve: preconditioned CG
/// until negative curvature, then preconditioned MINRES (Paige & Saunders,
/// SIAM J. Numer. Anal. 12, 617 (1975); Jacobi preconditioner
/// M = diag(max(|A_ii|, floor)) -- SPD as MINRES requires; the Lanczos
/// recursion tracks the M^{-1}-norm residual phibar, acceptance verified in
/// the true 2-norm, tightening the inner estimate until both pass).
/// Per-target recurrences are exactly the sequential solver's; only the
/// A applications are batched across targets.
struct KrylovState {
    enum class Mode { CG, MINRES, DONE };
    Mode mode = Mode::CG;
    std::vector<double> Z;
    double thresh = 0.0;
    int n_applies = 0;     ///< CG steps + MINRES applies (incl. verifies)
    double resid = 0.0;
    int it = 0;            ///< mode-local iteration counter
    int cap = 0;           ///< mode-local iteration cap
    // CG recurrence
    std::vector<double> r, z, p;
    double rz = 0.0, rn = 0.0;
    // MINRES recurrence
    std::vector<double> b, r1, r2, y, v, w, w1, w2;
    double beta1 = 0.0, oldb = 0.0, beta = 0.0, dbar = 0.0, epsln = 0.0,
           phibar = 0.0, cs = -1.0, sn = 0.0, thresh_pre = 0.0;
    bool verify_pending = false;
    bool breakdown = false;
    // Diagnostic-only fields: per-target apply split and a crude spectral
    // estimate from CG Rayleigh quotients; never feeds a convergence decision.
    bool used_minres = false;
    int cg_applies = 0;
    int minres_applies = 0;
    double lam_min = 0.0, lam_max = 0.0;
    bool lam_seen = false;
};
}  // namespace

std::vector<std::vector<double>> solve_cg_block(
    const AEffEngine& A,
    const std::vector<std::vector<double>>& RHSs,
    double tol, int max_iter,
    std::vector<int>& n_iters,
    std::vector<double>& resid_norms,
    int print_lvl,
    int reks_debug) {
    const int nT = static_cast<int>(RHSs.size());
    n_iters.assign(static_cast<size_t>(nT), 0);
    resid_norms.assign(static_cast<size_t>(nT), 0.0);
    std::vector<std::vector<double>> Zs(static_cast<size_t>(nT));
    if (nT == 0) return Zs;
    const int n = static_cast<int>(RHSs[0].size());

    const std::vector<double> diag = A.diagonal();
    std::vector<double> dpre(static_cast<size_t>(n));
    {
        double dmax = 0.0;
        for (int i = 0; i < n; ++i) dmax = std::max(dmax, std::abs(diag[i]));
        if (dmax <= 0.0) dmax = 1.0;
        for (int i = 0; i < n; ++i)
            dpre[i] = std::max(std::abs(diag[i]), 1e-8 * dmax);
    }
    auto dot = [n](const std::vector<double>& u, const std::vector<double>& v) {
        double s = 0.0;
        for (int i = 0; i < n; ++i) s += u[i] * v[i];
        return s;
    };

    std::vector<KrylovState> st(static_cast<size_t>(nT));
    for (int t = 0; t < nT; ++t) {
        KrylovState& s = st[t];
        s.Z.assign(static_cast<size_t>(n), 0.0);
        const double rhs_norm = std::sqrt(dot(RHSs[t], RHSs[t]));
        if (rhs_norm < 1e-14) {  // zero RHS -> zero solution in 0 iters
            s.mode = KrylovState::Mode::DONE;
            continue;
        }
        s.thresh = tol * std::max(1.0, rhs_norm);
        s.cap = max_iter;
        // Solve A Z = -RHS.
        s.r.assign(static_cast<size_t>(n), 0.0);
        for (int i = 0; i < n; ++i) s.r[i] = -RHSs[t][i];
        s.z.assign(static_cast<size_t>(n), 0.0);
        for (int i = 0; i < n; ++i) s.z[i] = s.r[i] / diag[i];
        s.p = s.z;
        s.rz = dot(s.r, s.z);
        s.rn = rhs_norm * rhs_norm;
    }

    // MINRES (re)start of one target after a CG negative-curvature exit.
    auto minres_init = [&](int t) {
        KrylovState& s = st[t];
        if (print_lvl)
            outfile->Printf(
                "      (equation %d: negative A_eff curvature -> MINRES, "
                "saddle-type SA solution)\n", t);
        s.mode = KrylovState::Mode::MINRES;
        s.used_minres = true;
        s.Z.assign(static_cast<size_t>(n), 0.0);
        s.b.assign(static_cast<size_t>(n), 0.0);
        for (int i = 0; i < n; ++i) s.b[i] = -RHSs[t][i];
        s.cap = std::max(4 * n + 100, max_iter);
        s.it = 0;
        s.resid = std::sqrt(dot(s.b, s.b));
        if (s.resid <= s.thresh) {
            s.mode = KrylovState::Mode::DONE;
            return;
        }
        s.r1 = s.b;
        s.y.assign(static_cast<size_t>(n), 0.0);
        for (int i = 0; i < n; ++i) s.y[i] = s.r1[i] / dpre[i];
        s.beta1 = std::sqrt(dot(s.r1, s.y));
        s.r2 = s.r1;
        s.v.assign(static_cast<size_t>(n), 0.0);
        s.w.assign(static_cast<size_t>(n), 0.0);
        s.w1.assign(static_cast<size_t>(n), 0.0);
        s.w2.assign(static_cast<size_t>(n), 0.0);
        s.oldb = 0.0;
        s.beta = s.beta1;
        s.dbar = 0.0;
        s.epsln = 0.0;
        s.phibar = s.beta1;
        s.cs = -1.0;
        s.sn = 0.0;
        // Inner (preconditioned-norm) target; tightened whenever the
        // true-norm verification fails.
        s.thresh_pre = s.thresh * s.beta1 / s.resid;
        s.verify_pending = false;
        s.breakdown = false;
    };

    // Convergence table: one row per lockstep round.
    const std::time_t start = std::time(nullptr);
    if (print_lvl) {
        outfile->Printf("\n");
        outfile->Printf("   ==> Coupled-Perturbed REKS (Z-Vector) Solver <==\n\n");
        outfile->Printf("    Maxiter             = %11d\n", max_iter);
        outfile->Printf("    Convergence         = %11.3E\n", tol);
        outfile->Printf("    Number of equations = %11d\n", nT);
        outfile->Printf("    Vector length       = %11d\n", n);
        outfile->Printf("   -----------------------------------------------------\n");
        outfile->Printf("     %4s %14s %12s  %6s  %6s\n", "Iter", "Mean |R|",
                        "Max |R|", "Remain", "Time [s]");
        outfile->Printf("   -----------------------------------------------------\n");
    }

    // Current residual estimate of one target: true 2-norm in CG / DONE, the
    // preconditioned monitor in MINRES.
    auto cur_res = [](const KrylovState& s) -> double {
        if (s.mode == KrylovState::Mode::DONE) return s.resid;
        if (s.mode == KrylovState::Mode::CG) return std::sqrt(s.rn);
        return s.phibar;
    };

    int round = 0;
    while (true) {
        // One request per unconverged target: CG direction, MINRES Lanczos
        // vector, or MINRES verify point. One A application serves all.
        std::vector<int> req_t;
        std::vector<std::vector<double>> req_v;
        for (int t = 0; t < nT; ++t) {
            KrylovState& s = st[t];
            if (s.mode == KrylovState::Mode::DONE) continue;
            if (s.mode == KrylovState::Mode::CG) {
                req_v.push_back(s.p);
            } else if (s.verify_pending) {
                req_v.push_back(s.Z);
            } else {
                const double sc = 1.0 / s.beta;
                for (int i = 0; i < n; ++i) s.v[i] = sc * s.y[i];
                req_v.push_back(s.v);
            }
            req_t.push_back(t);
        }
        if (req_t.empty()) break;
        const auto AVs = A.apply_block(req_v);

        for (size_t k = 0; k < req_t.size(); ++k) {
            const int t = req_t[k];
            KrylovState& s = st[t];
            const std::vector<double>& Av = AVs[k];
            if (s.mode == KrylovState::Mode::CG) {
                ++s.cg_applies;
                double pAp = 0.0, p2 = 0.0;
                for (int i = 0; i < n; ++i) {
                    pAp += s.p[i] * Av[i];
                    p2 += s.p[i] * s.p[i];
                }
                // Rayleigh-quotient spectral estimate (profiling only).
                if (p2 > 0.0) {
                    const double rq = pAp / p2;
                    if (!s.lam_seen) {
                        s.lam_min = s.lam_max = rq;
                        s.lam_seen = true;
                    } else {
                        s.lam_min = std::min(s.lam_min, rq);
                        s.lam_max = std::max(s.lam_max, rq);
                    }
                }
                // A_eff is PSD at a joint SA minimum; negative curvature
                // = saddle-type SA solution, CG invalid.
                if (pAp < -1e-12 * p2) {
                    minres_init(t);
                    continue;
                }
                if (std::abs(pAp) < 1e-30) {
                    s.mode = KrylovState::Mode::DONE;
                    s.resid = std::sqrt(s.rn);
                    continue;
                }
                const double alpha = s.rz / pAp;
                s.rn = 0.0;
                for (int i = 0; i < n; ++i) {
                    s.Z[i] += alpha * s.p[i];
                    s.r[i] -= alpha * Av[i];
                    s.rn += s.r[i] * s.r[i];
                }
                ++s.n_applies;
                ++s.it;
                if (std::sqrt(s.rn) < s.thresh || s.it >= s.cap) {
                    s.mode = KrylovState::Mode::DONE;
                    s.resid = std::sqrt(s.rn);
                    continue;
                }
                double rz_new = 0.0;
                for (int i = 0; i < n; ++i) {
                    s.z[i] = s.r[i] / diag[i];
                    rz_new += s.r[i] * s.z[i];
                }
                const double beta = rz_new / s.rz;
                s.rz = rz_new;
                for (int i = 0; i < n; ++i) s.p[i] = s.z[i] + beta * s.p[i];
            } else if (s.verify_pending) {
                // True-norm verification at the current MINRES point.
                ++s.minres_applies;
                ++s.n_applies;
                double rn2 = 0.0;
                for (int i = 0; i < n; ++i) {
                    const double ri = s.b[i] - Av[i];
                    rn2 += ri * ri;
                }
                s.resid = std::sqrt(rn2);
                if (s.resid <= s.thresh) {
                    s.mode = KrylovState::Mode::DONE;
                    continue;
                }
                if (s.breakdown) {
                    throw std::runtime_error(
                        "REKS cpreks::solve_minres: Lanczos breakdown at "
                        "residual " + std::to_string(s.resid) +
                        " above threshold (A_eff singular on the Krylov "
                        "space).");
                }
                s.thresh_pre *= 0.1;
                s.verify_pending = false;
                ++s.it;
                if (s.it >= s.cap) {
                    throw std::runtime_error(
                        "REKS cpreks::solve_minres: no convergence in " +
                        std::to_string(s.cap) + " iterations (n = " +
                        std::to_string(n) +
                        "); A_eff may be singular (degenerate SA solution).");
                }
            } else {
                // MINRES Lanczos step along v.
                std::vector<double> ay = Av;
                ++s.minres_applies;
                ++s.n_applies;
                if (s.it >= 1) {
                    const double c = s.beta / s.oldb;
                    for (int i = 0; i < n; ++i) ay[i] -= c * s.r1[i];
                }
                const double alfa = dot(s.v, ay);
                {
                    const double c = alfa / s.beta;
                    for (int i = 0; i < n; ++i) ay[i] -= c * s.r2[i];
                }
                s.r1 = s.r2;
                s.r2 = std::move(ay);
                for (int i = 0; i < n; ++i) s.y[i] = s.r2[i] / dpre[i];
                s.oldb = s.beta;
                s.beta = std::sqrt(dot(s.r2, s.y));

                const double oldeps = s.epsln;
                const double delta = s.cs * s.dbar + s.sn * alfa;
                const double gbar = s.sn * s.dbar - s.cs * alfa;
                s.epsln = s.sn * s.beta;
                s.dbar = -s.cs * s.beta;
                double gamma = std::sqrt(gbar * gbar + s.beta * s.beta);
                gamma = std::max(gamma, 1e-300);
                s.cs = gbar / gamma;
                s.sn = s.beta / gamma;
                const double phi = s.cs * s.phibar;
                s.phibar = s.sn * s.phibar;

                s.w1 = s.w2;
                s.w2 = s.w;
                for (int i = 0; i < n; ++i)
                    s.w[i] = (s.v[i] - oldeps * s.w1[i] - delta * s.w2[i]) / gamma;
                for (int i = 0; i < n; ++i) s.Z[i] += phi * s.w[i];

                // Lanczos breakdown (beta -> 0): the Krylov space is
                // invariant and the current x is its exact least-squares
                // solution -- verify and stop (the next iteration would
                // divide by beta).
                s.breakdown = (s.beta <= 1e-14 * s.beta1);
                if (s.breakdown || s.phibar <= s.thresh_pre) {
                    s.verify_pending = true;
                } else {
                    ++s.it;
                    if (s.it >= s.cap) {
                        throw std::runtime_error(
                            "REKS cpreks::solve_minres: no convergence in " +
                            std::to_string(s.cap) + " iterations (n = " +
                            std::to_string(n) +
                            "); A_eff may be singular (degenerate SA "
                            "solution).");
                    }
                }
            }
        }

        // One table row per completed lockstep round.
        ++round;
        if (print_lvl) {
            double sum_r = 0.0, max_r = 0.0;
            for (int t : req_t) {
                const double r = cur_res(st[t]);
                sum_r += r;
                max_r = std::max(max_r, r);
            }
            int remain = 0;
            for (int t = 0; t < nT; ++t)
                if (st[t].mode != KrylovState::Mode::DONE) ++remain;
            outfile->Printf("    %5d %14.3e %12.3e %7d %9ld\n", round,
                            sum_r / static_cast<double>(req_t.size()), max_r,
                            remain, static_cast<long>(std::time(nullptr) - start));
        }
    }

    if (print_lvl) {
        int nremain = 0;
        for (int t = 0; t < nT; ++t)
            if (st[t].resid > st[t].thresh) ++nremain;
        outfile->Printf("   -----------------------------------------------------\n");
        if (nremain)
            outfile->Printf("\n    Warning! %d Z-vector equation(s) did not "
                            "converge.\n\n", nremain);
        else
            outfile->Printf("\n    Z-vector solver has converged.\n\n");
    }

    // Z-vector profile (reks_debug > 0): per-target CG/MINRES applies, MINRES
    // fire-rate, rounds = JK builds, RHS Gram spectrum, crude conditioning.
    if (reks_debug > 0) {
        long cg_tot = 0, mr_tot = 0;
        int n_minres = 0;
        for (int t = 0; t < nT; ++t) {
            cg_tot += st[t].cg_applies;
            mr_tot += st[t].minres_applies;
            if (st[t].used_minres) ++n_minres;
        }
        // RHS overlap: Gram spectrum of the stacked right-hand sides.
        std::vector<double> gram(static_cast<size_t>(nT) * nT, 0.0);
        for (int i = 0; i < nT; ++i)
            for (int j = i; j < nT; ++j) {
                double s = 0.0;
                for (int k = 0; k < n; ++k) s += RHSs[i][k] * RHSs[j][k];
                gram[i * nT + j] = s;
                gram[j * nT + i] = s;
            }
        std::vector<double> gev, gvec;
        lapack_diagonalize(gram.data(), nT, gev, gvec);
        const double gmax = gev.empty() ? 0.0 : gev[nT - 1];
        int grank = 0;
        for (double e : gev)
            if (e > 1e-10 * std::max(gmax, 1e-300)) ++grank;

        outfile->Printf("\n   ==> CP-REKS Z-Vector Profile <==\n\n");
        outfile->Printf("    [PROF] equations(nT)   = %d\n", nT);
        outfile->Printf("    [PROF] vector length n = %d\n", n);
        outfile->Printf("    [PROF] rounds(JK)      = %d\n", round);
        outfile->Printf("    [PROF] applies total   = %ld (CG %ld, MINRES %ld)\n",
                        cg_tot + mr_tot, cg_tot, mr_tot);
        outfile->Printf("    [PROF] MINRES fired    = %d / %d (%.1f%%)\n",
                        n_minres, nT,
                        nT ? 100.0 * n_minres / nT : 0.0);
        outfile->Printf("    [PROF] RHS Gram rank   = %d / %d  (eval %.3e .. %.3e)\n",
                        grank, nT, gev.empty() ? 0.0 : gev[0], gmax);
        outfile->Printf("    [PROF] %4s %8s %8s %8s %12s %12s %11s\n", "tgt",
                        "branch", "cg_app", "mr_app", "rhs_norm", "resid",
                        "cond_est");
        for (int t = 0; t < nT; ++t) {
            const KrylovState& s = st[t];
            double rn = 0.0;
            for (int k = 0; k < n; ++k) rn += RHSs[t][k] * RHSs[t][k];
            rn = std::sqrt(rn);
            const double cond =
                (s.lam_seen && std::abs(s.lam_min) > 1e-300)
                    ? std::abs(s.lam_max / s.lam_min)
                    : 0.0;
            outfile->Printf("    [PROF] %4d %8s %8d %8d %12.3e %12.3e %11.3e\n",
                            t, s.used_minres ? "MINRES" : "CG",
                            s.cg_applies, s.minres_applies, rn, s.resid,
                            cond);
        }
        outfile->Printf("\n");
    }

    for (int t = 0; t < nT; ++t) {
        Zs[t] = std::move(st[t].Z);
        n_iters[t] = st[t].n_applies;
        resid_norms[t] = st[t].resid;
    }
    return Zs;
}

std::vector<double> solve_cg(const AEffEngine& A,
                             const std::vector<double>& RHS,
                             double tol, int max_iter, int& n_iter,
                             double* resid_norm) {
    std::vector<int> iters;
    std::vector<double> resids;
    auto Zs = solve_cg_block(A, {RHS}, tol, max_iter, iters, resids);
    n_iter = iters[0];
    if (resid_norm) *resid_norm = resids[0];
    return std::move(Zs[0]);
}

SharedMatrix occupation_fock_rows(const studio::Cassette& cassette,
                                  const studio::Reel& reel,
                                  const SharedMatrix& H_core,
                                  const scf::FockExchangePolicy& pol,
                                  int Ncore,
                                  const std::vector<int>& active_mo_indices,
                                  const std::vector<double>& W_L) {
    const SharedMatrix& Ca = reel.Ca_fock_transform;
    const int nso = Ca->rowspi()[0];
    const int nmo = Ca->colspi()[0];
    const int n_active = cassette.n_active_orbitals();
    double** Cp = Ca->pointer(0);
    auto M = std::make_shared<Matrix>("M_rows", nmo, nmo);
    double** Mp = M->pointer(0);
    auto F_AO = std::make_shared<Matrix>("F_w", nso, nso);
    auto Gmat = std::make_shared<Matrix>("G", nso, nmo);
    const size_t n_L = W_L.size();
    std::vector<double> V_a(n_L, 0.0), V_b(n_L, 0.0);
    if (Ncore > 0) {
        for (int L : cassette.microstates()) {
            V_a[L] = W_L[L];
            V_b[L] = W_L[L];
        }
        weighted_fock_AO(cassette, reel, H_core, pol, Ncore, n_active,
                         V_a, V_b, F_AO);
        Gmat->gemm(false, false, 1.0, F_AO, Ca, 0.0);
        C_DGEMM('T', 'N', Ncore, nmo, nso, 1.0, &Cp[0][0], nmo,
                Gmat->pointer(0)[0], nmo, 0.0, Mp[0], nmo);
    }
    for (int i = 0; i < n_active; ++i) {
        std::fill(V_a.begin(), V_a.end(), 0.0);
        std::fill(V_b.begin(), V_b.end(), 0.0);
        bool any = false;
        for (int L : cassette.microstates()) {
            if (W_L[L] == 0.0) continue;
            const auto& m = cassette.microstate(L);
            V_a[L] = W_L[L] * m.alpha[i];
            V_b[L] = W_L[L] * m.beta[i];
            any = any || V_a[L] != 0.0 || V_b[L] != 0.0;
        }
        if (!any) continue;
        weighted_fock_AO(cassette, reel, H_core, pol, Ncore, n_active,
                         V_a, V_b, F_AO);
        Gmat->gemm(false, false, 1.0, F_AO, Ca, 0.0);
        C_DGEMM('T', 'N', 1, nmo, nso, 1.0, &Cp[0][active_mo_indices[i]], nmo,
                Gmat->pointer(0)[0], nmo, 0.0, Mp[active_mo_indices[i]], nmo);
    }
    return M;
}

std::vector<double> element_weights(const studio::grad::GradDeck& deck,
                                    int target_idx,
                                    const studio::Cassette& si_cassette,
                                    const studio::FONSnapshot& fons,
                                    const std::vector<double>& E_L,
                                    const std::vector<int>& fock_aa_row,
                                    const std::vector<double>& fock_aa,
                                    const ActiveEriTiles& active_eri,
                                    const std::vector<double>& lagrangians,
                                    double hf_exchange_fraction) {
    const studio::grad::GradTarget& tg = deck.targets[target_idx];
    const double* c = tg.c.data();
    // Bra coefficients b of the direct (bra x ket) microstate density:
    // b = c_bra = a_I for a transition column, or the ket c itself for a
    // state target (bra == ket, quadratic form).
    const double* cb = tg.c_bra.empty() ? c : tg.c_bra.data();
    const int n = static_cast<int>(si_cassette.K_indices.size());
    const int n_micro = si_cassette.n_catalog_microstates();
    const bool damping_live = hf_exchange_fraction < 1.0 - 1e-10;
    constexpr double p1 = 0.619;
    constexpr double p2 = 3.27;
    const studio::Catalog cat = cassette_view(*deck.catalog, si_cassette);
    const uint8_t* base = cat.base;
    const auto* factor         = cat.factor(base);
    const auto* factor_ref     = cat.factor_ref(base);
    const auto* fon_value      = cat.fon_value(base);
    const auto* fon_value_ref  = cat.fon_value_ref(base);
    const auto* coeff_palette  = cat.coeff_palette(base);
    const auto* msenergy_value = cat.msenergy_value(base);
    const auto* threeorb_index = cat.threeorb_index(base);
    const auto* threeorb_value = cat.threeorb_value(base);
    const auto* fourorb_index  = cat.fourorb_index(base);
    const auto* fourorb_value  = cat.fourorb_value(base);
    const auto* oneorb_row     = cat.oneorb_row(base);
    const studio::SelectorPacks packs = studio::decode_selector_packs(cat);
    const int n_active = si_cassette.n_active_orbitals();
    std::vector<int> win_scratch;

    // Coupled pairs of this cassette (see assemble_Y): CSR row K_i, partner mapped
    // to its local index, each unordered pair visited once under its lower key.
    const int* row_ptr = si_cassette.pair_row_ptr();
    const int* key_j   = si_cassette.pair_key_j();

    std::vector<double> C_K(static_cast<size_t>(n_micro), 0.0);
    std::vector<double> Hdiag(static_cast<size_t>(n), 0.0);
    for (int i = 0; i < n; ++i)
        Hdiag[i] = diag_H(si_cassette, si_cassette.K_indices[i], fons, E_L, C_K);

    std::vector<double> W_L(static_cast<size_t>(n_micro), 0.0);
    for (int i = 0; i < n; ++i) {
        const int K_i = si_cassette.K_indices[i];
        si_cassette.compute_C_L(K_i, fons, C_K);
        // Diagonal direct weight: bilinear bra(x)ket density (cb == c for state
        // targets, reducing to c[i]^2).
        for (int L : si_cassette.config_microstate_writes(K_i))
            W_L[L] += cb[i] * c[i] * C_K[L];
    }
    for (int i = 0; i < n; ++i) {
        const int K_i = si_cassette.K_indices[i];
        for (long long p = row_ptr[K_i]; p < row_ptr[K_i + 1]; ++p) {
            const int j = si_cassette.local_index(key_j[p]);
            if (j < 0) continue;
            const studio::coupling::PairValues win =
                si_cassette.pair_values(p, win_scratch);
            // Off-diagonal direct weight: bilinear bra(x)ket density (cb == c for
            // state targets, reducing to 2 c[i] c[j]).
            const double cc = cb[i] * c[j] + cb[j] * c[i];
            double D = 1.0;
            if (damping_live && si_cassette.pair_ref(p).sh->damped) {
                const double dE = Hdiag[i] - Hdiag[j];
                D = p1 * std::exp(-p2 * dE * dE * dE * dE);
                const double H0 = studio::coupling::eval_pair_H(
                    win, factor, factor_ref, fon_value, fon_value_ref,
                    coeff_palette, msenergy_value, threeorb_index, threeorb_value,
                    packs.threeorb.data(), fourorb_index, fourorb_value, packs.fourorb.data(),
                    oneorb_row, fons, E_L, fock_aa_row, fock_aa, n_active,
                    active_eri, lagrangians);
                // D's own dependence on the K_i/K_j diagonal channels:
                // chain = cc H0 dD/ddE = cc H0 (-4 p2 dE^3 D).
                const double chain = cc * H0 * (-4.0 * p2 * dE * dE * dE * D);
                si_cassette.compute_C_L(si_cassette.K_indices[i], fons, C_K);
                for (int L : si_cassette.config_microstate_writes(si_cassette.K_indices[i]))
                    W_L[L] += chain * C_K[L];
                si_cassette.compute_C_L(si_cassette.K_indices[j], fons, C_K);
                for (int L : si_cassette.config_microstate_writes(si_cassette.K_indices[j]))
                    W_L[L] -= chain * C_K[L];
            }
            const int n_e = win.msenergy_ref.n / 2;   // (L, value id) per element
            for (int t = 0; t < n_e; ++t) {
                const int L = win.msenergy_ref[2 * t];
                const studio::grad::ValTerm e = studio::grad::load_val(
                    coeff_palette, msenergy_value[win.msenergy_ref[2 * t + 1]].word);
                W_L[L] += cc * D * e.coeff *
                          studio::fon_product(factor, fon_value, factor_ref,
                                              fon_value_ref, e.fon_off, e.fon_n, fons,
                                              &f_interp);
            }
        }
    }
    return W_L;
}

namespace {

// Solve H_nn x = b over the per-generation SA slices (H_nn is block-diagonal,
// cross-generation zero). Returns x of length fsys.n_sa(); reads only b's SA
// prefix. Throws if a generation's LAPACK factor-solve fails.
std::vector<double> hnn_block_solve(const FonSystem& fsys,
                                    const std::vector<double>& b) {
    std::vector<double> x(static_cast<size_t>(fsys.n_sa()), 0.0);
    int off = 0;
    for (int gen = 0; gen < studio::kMaxGen; ++gen) {
        const int n = fsys.n_sa_gen[gen];
        if (n == 0) continue;
        std::vector<double> rhs(b.begin() + off, b.begin() + off + n);
        std::vector<double> Hcopy = fsys.H_nn[gen];
        std::vector<int> ipiv(static_cast<size_t>(n), 0);
        const int info = C_DGESV(n, 1, Hcopy.data(), n, ipiv.data(), rhs.data(), n);
        if (info != 0) {
            throw std::runtime_error(
                "REKS cpreks::hnn_block_solve: H_nn solve failed (gen " +
                std::to_string(gen) + ", info " + std::to_string(info) + ").");
        }
        for (int v = 0; v < n; ++v) x[off + v] = rhs[v];
        off += n;
    }
    return x;
}

}  // namespace

std::vector<TargetSolution> solve_targets(
    const studio::grad::GradDeck& deck,
    const RotationSpace& rot,
    const FonSystem& fsys,
    const AEffEngine& A,
    const std::vector<studio::Cassette>& si_cassettes,
    const studio::Cassette& sa_cassette,
    const studio::Cassette& union_si_cassette,
    const studio::Reel& reel,
    const SharedMatrix& H_core,
    const scf::FockExchangePolicy& pol,
    int Ncore,
    const std::vector<int>& active_mo_indices,
    const ActiveEriTiles& active_eri,
    double hf_exchange_fraction,
    const std::vector<std::vector<double>>& pair_M_active,
    const std::vector<std::vector<double>>& pair_w,
    std::vector<PairResidual>* pair_resids,
    double cg_tol,
    int cg_max_iter,
    int print_lvl,
    int reks_debug) {
    // FON state is per run sector; the SA side reads its own cassette's sector.
    const auto& fons = reel.fon_state[sa_cassette.sector()];
    const int n_sa = fsys.n_sa();
    const int n_rx = fsys.n_relax();
    const int nT = static_cast<int>(deck.targets.size());

    std::vector<TargetSolution> sols(static_cast<size_t>(nT));
    std::vector<std::vector<double>> Ys(static_cast<size_t>(nT));
    std::vector<XResult> xrs(static_cast<size_t>(nT));

    // Per target: FON RHS, triangular relax multipliers, and the
    // occupation/rotation channels of X_m (all integral-free).
    for (int t = 0; t < nT; ++t) {
        const studio::Cassette& si_cassette =
            si_cassettes[deck.targets[t].cassette];
        Ys[t] = assemble_Y(deck, t, fsys, si_cassette, sa_cassette, fons,
                           reel.E_L, reel.F_MO_arows_a_L, reel.F_MO_arows_b_L,
                           active_mo_indices, reel.fock_aa_row, reel.fock_aa,
                           active_eri, reel.lagrangians, hf_exchange_fraction);
        sols[t].y1 = solve_relax_multipliers(fsys, Ys[t]);
        xrs[t] = assemble_X(deck, t, rot, si_cassette, sa_cassette, reel,
                            H_core, pol, Ncore, active_mo_indices, active_eri,
                            hf_exchange_fraction);
        sols[t].M_kernel = std::make_shared<Matrix>(
            "M_kernel", reel.Ca_fock_transform->colspi()[0],
            reel.Ca_fock_transform->colspi()[0]);
    }

    // Carrier kernel: ONE JK serves every target's carrier lists.
    {
        std::vector<std::vector<FockCarrier>> fls(static_cast<size_t>(nT));
        std::vector<std::vector<EriCarrier>> els(static_cast<size_t>(nT));
        std::vector<std::vector<double>*> Xps(static_cast<size_t>(nT));
        std::vector<SharedMatrix> Ms(static_cast<size_t>(nT));
        for (int t = 0; t < nT; ++t) {
            fls[t] = xrs[t].fock_carriers;
            els[t] = xrs[t].eri_carriers;
            Xps[t] = &xrs[t].X;
            Ms[t] = sols[t].M_kernel;
        }
        A.add_carrier_kernel_block(fls, els, Xps, Ms);
    }

    std::vector<std::vector<double>> RHSs(static_cast<size_t>(nT));
    for (int ti = 0; ti < nT; ++ti) {
    TargetSolution& sol = sols[ti];
    XResult& xr = xrs[ti];
    std::vector<double>& Y = Ys[ti];

    // Relax forcing: X += y1 . dG/dtheta (occupation-difference channel of the
    // primary configs with weights dC^{K_prim}/dn_r); Y[sa] += y1 . dG/dn_sa
    // (hybrid analytic/FD mixed derivatives, same policy as J).
    if (n_rx > 0) {
        const int nmo = reel.Ca_fock_transform->colspi()[0];
        const int n_active = sa_cassette.n_active_orbitals();
        const int n_micro = union_si_cassette.n_catalog_microstates();
        std::vector<double> dC(static_cast<size_t>(n_micro), 0.0);
        std::vector<double> d2C(static_cast<size_t>(n_micro), 0.0);
        std::vector<double> d2Cm(static_cast<size_t>(n_micro), 0.0);
        auto F_AO = std::make_shared<Matrix>(
            "F_w", reel.Ca_fock_transform->rowspi()[0],
            reel.Ca_fock_transform->rowspi()[0]);
        std::vector<double> V_a(static_cast<size_t>(n_micro), 0.0);
        std::vector<double> V_b(static_cast<size_t>(n_micro), 0.0);
        std::vector<int> cls(static_cast<size_t>(nmo), 2);
        std::vector<int> act_order(static_cast<size_t>(nmo), -1);
        for (int u = 0; u < Ncore; ++u) cls[u] = 0;
        for (int i = 0; i < n_active; ++i) {
            cls[active_mo_indices[i]] = 1;
            act_order[active_mo_indices[i]] = i;
        }
        for (int r = 0; r < n_rx; ++r) {
            if (sol.y1[r] == 0.0) continue;
            const FonVar& vr = fsys.relax[r];
            const int Kp = fsys.relax_primary[r];
            union_si_cassette.compute_weight_derivs(vr.gen, Kp, vr.g, vr.comp, fons, dC, d2C);
            // dG_r/dtheta: A^w rows with W_L = dC^{Kp}_L.
            SharedMatrix Gt;
            std::vector<SharedMatrix> Gi(static_cast<size_t>(n_active));
            std::fill(V_a.begin(), V_a.end(), 0.0);
            std::fill(V_b.begin(), V_b.end(), 0.0);
            for (int L : union_si_cassette.config_microstate_writes(Kp)) {
                V_a[L] = dC[L];
                V_b[L] = dC[L];
            }
            weighted_fock_AO(union_si_cassette, reel, H_core, pol, Ncore,
                             n_active, V_a, V_b, F_AO);
            Gt = mo_full(F_AO, reel.Ca_fock_transform);
            for (int i = 0; i < n_active; ++i) {
                std::fill(V_a.begin(), V_a.end(), 0.0);
                std::fill(V_b.begin(), V_b.end(), 0.0);
                for (int L : union_si_cassette.config_microstate_writes(Kp)) {
                    const auto& m = union_si_cassette.microstate(L);
                    V_a[L] = dC[L] * m.alpha[i];
                    V_b[L] = dC[L] * m.beta[i];
                }
                weighted_fock_AO(union_si_cassette, reel, H_core, pol, Ncore,
                                 n_active, V_a, V_b, F_AO);
                Gi[i] = mo_full(F_AO, reel.Ca_fock_transform);
            }
            auto A_at = [&](int u, int w) -> double {
                if (cls[u] == 0) return Gt->pointer(0)[u][w];
                if (cls[u] == 1) return Gi[act_order[u]]->pointer(0)[u][w];
                return 0.0;
            };
            // The y1.G term's Lagrangian-Fock rows: crew rows into M_value
            // (Pulay weights read the symmetric part); X' takes the absolute
            // dG_r/dtheta = -2 x the crew-row antisym.
            double** Mvp = xr.M_value->pointer(0);
            for (int u = 0; u < nmo; ++u)
                for (int w = 0; w < nmo; ++w)
                    Mvp[u][w] += sol.y1[r] * A_at(u, w);
            for (int t = 0; t < rot.n(); ++t) {
                const auto& pq = rot.pairs[t];
                xr.X[t] += sol.y1[r] * -2.0 *
                           (A_at(pq.first, pq.second) - A_at(pq.second, pq.first));
            }
            // dG_r/dn_sa: analytic within generation, FD cross-generation.
            for (int v = 0; v < n_sa; ++v) {
                const FonVar& vs = fsys.sa[v];
                double dGdn = 0.0;
                if (vs.gen == vr.gen) {
                    if (vs.g == vr.g && vs.comp == vr.comp) {
                        union_si_cassette.compute_weight_derivs(vr.gen, Kp, vr.g, vr.comp,
                                                                fons, dC, d2C);
                        for (int L : union_si_cassette.config_microstate_writes(Kp))
                            dGdn += d2C[L] * reel.E_L[L];
                    } else {
                        union_si_cassette.compute_mixed_weight_derivs(
                            vr.gen, Kp, vr.g, vr.comp, vs.g, vs.comp, fons, d2Cm);
                        for (int L : union_si_cassette.config_microstate_writes(Kp))
                            dGdn += d2Cm[L] * reel.E_L[L];
                    }
                } else {
                    // Step along the DOF direction the analytic branch differentiates:
                    // dn_j/dx = [j == comp] - [j == w-1], w = geminal width.
                    constexpr double h = 1e-7;
                    const int w = union_si_cassette.geminal_width(vs.g);
                    const double p = fons.layers[vs.gen][vs.g].n[vs.comp];
                    auto perturb = [&](studio::FONSnapshot& f, double dh) {
                        auto& cell = f.layers[vs.gen][vs.g];
                        cell.n[vs.comp] = p + dh;
                        double s = 0.0;
                        for (int c = 0; c < w - 1; ++c) s += cell.n[c];
                        cell.n[w - 1] = 2.0 - s;
                    };
                    studio::FONSnapshot fp = fons, fm = fons;
                    perturb(fp, +h);
                    perturb(fm, -h);
                    const double Gp = diag_dH(union_si_cassette, Kp, vr.gen, vr.g, vr.comp,
                                              fp, reel.E_L, dC, d2C);
                    const double Gm = diag_dH(union_si_cassette, Kp, vr.gen, vr.g, vr.comp,
                                              fm, reel.E_L, dC, d2C);
                    dGdn = (Gp - Gm) / (2.0 * h);
                }
                Y[v] += sol.y1[r] * dGdn;
            }
        }
    }

    // Schur fold of the SA FON block: A_eff Z = -X' + Omega
    // H_nn^{-1} Y'[sa]. The block solver negates, so RHS = X' - Omega
    // H_nn^{-1} Y'.
    std::vector<double> RHS = xr.X;
    const std::vector<double> hinv_Y = hnn_block_solve(fsys, Y);
    for (int v = 0; v < n_sa; ++v)
        for (int t = 0; t < rot.n(); ++t)
            RHS[t] -= A.omega_at(v, t) * hinv_Y[v];

    double rn = 0.0;
    for (double x : RHS) rn += x * x;
    sol.rhs_norm = std::sqrt(rn);
    sol.fock_carriers = std::move(xr.fock_carriers);
    sol.eri_carriers = std::move(xr.eri_carriers);
    sol.M_value = xr.M_value;
    RHSs[ti] = std::move(RHS);
    }

    // Residual-NAC columns: one carrier-free RHS per adiabatic pair, appended
    // to the same batch. z_M solves A z_M = vec(M) - Omega H_nn^{-1} w; the
    // block solver negates, so RHS = -vec(M) + Omega H_nn^{-1} w. vec(M) maps the
    // antisymmetric active block into the rotation space over active p < q pairs
    // (add_rot carries the sign).
    const int n_pairs = static_cast<int>(pair_M_active.size());
    if (static_cast<int>(pair_w.size()) != n_pairs) {
        throw std::runtime_error(
            "REKS cpreks::solve_targets: pair_M_active / pair_w size mismatch.");
    }
    std::vector<std::vector<double>> resid_hinv_w(static_cast<size_t>(n_pairs));
    {
        const int nmo = reel.Ca_fock_transform->colspi()[0];
        const int N_act = static_cast<int>(active_mo_indices.size());
        for (int pi = 0; pi < n_pairs; ++pi) {
            std::vector<double> vecM(static_cast<size_t>(rot.n()), 0.0);
            for (int ap = 0; ap < N_act; ++ap)
                for (int aq = ap + 1; aq < N_act; ++aq)
                    add_rot(vecM, rot, nmo, active_mo_indices[ap],
                            active_mo_indices[aq],
                            pair_M_active[pi][static_cast<size_t>(ap) * N_act + aq]);
            resid_hinv_w[pi] = hnn_block_solve(fsys, pair_w[pi]);
            std::vector<double> RHS(static_cast<size_t>(rot.n()), 0.0);
            for (int t = 0; t < rot.n(); ++t) RHS[t] = -vecM[t];
            for (int v = 0; v < n_sa; ++v)
                for (int t = 0; t < rot.n(); ++t)
                    RHS[t] += A.omega_at(v, t) * resid_hinv_w[pi][v];
            RHSs.push_back(std::move(RHS));
        }
    }

    // Block solve: one A_eff application per round serves every target.
    {
        std::vector<int> iters;
        std::vector<double> resids;
        auto Zs = solve_cg_block(A, RHSs, cg_tol, cg_max_iter, iters, resids,
                                 print_lvl, reks_debug);
        for (int ti = 0; ti < nT; ++ti) {
            sols[ti].Z = std::move(Zs[ti]);
            sols[ti].cg_iters = iters[ti];
            sols[ti].cg_resid = resids[ti];
        }
        if (pair_resids && n_pairs > 0) {
            pair_resids->resize(static_cast<size_t>(n_pairs));
            for (int pi = 0; pi < n_pairs; ++pi) {
                (*pair_resids)[pi].z_M = std::move(Zs[nT + pi]);
                // FON adjoint back-substitution, identical operator sequence to
                // the state y below (with Y' -> -w, Z -> z_M):
                //   zeta_n = -H_nn^{-1}(-w + Omega z_M) = H_nn^{-1} w - H_nn^{-1} Omega z_M.
                // omega_dot maps the orbital z_M into FON space (Omega); the
                // -H_nn^{-1} Omega z_M orbital-coupling term is what the state's y
                // carries via Omega^T Z, and it is not optional.
                std::vector<double>& zn = (*pair_resids)[pi].zeta_n;
                zn.assign(static_cast<size_t>(n_sa), 0.0);
                if (n_sa > 0) {
                    const std::vector<double> oz =
                        A.omega_dot((*pair_resids)[pi].z_M);
                    std::vector<double> rhs(static_cast<size_t>(n_sa), 0.0);
                    for (int v = 0; v < n_sa; ++v) rhs[v] = -pair_w[pi][v] + oz[v];
                    const std::vector<double> hz = hnn_block_solve(fsys, rhs);
                    for (int v = 0; v < n_sa; ++v) zn[v] = -hz[v];
                }
                // Leading minus of the adjoint contraction. The NAC residual is
                //   residual = -z_M^T B_theta^x - zeta_n^T B_n^x + chD,
                // both multiplier contractions carrying the minus. The state's
                // Z,y already carry it through their negated RHS (A Z = -X',
                // y = -H_nn^{-1}(Y' + Omega^T Z)); the residual RHS is the bare
                // +M,+w (A z_M = +M - Omega H_nn^{-1} w), so the minus is applied
                // here instead. Negating both adjoint multipliers makes every
                // downstream response density (P_zM, the C_eff FON fold, W_resid,
                // and the two-electron rt rows) evaluate -[zeta]^T B^x. The AO
                // half-derivative channel (chD) contracts the fixed transition
                // block M directly, not z_M/zeta_n, so it stays as assembled.
                for (double& z : (*pair_resids)[pi].z_M) z = -z;
                for (double& z : zn) z = -z;
            }
        }
    }

    // y back-substitution: y = -H_nn^{-1} (Y'[sa] + Omega^T Z).
    for (int ti = 0; ti < nT; ++ti) {
        TargetSolution& sol = sols[ti];
        sol.y.assign(static_cast<size_t>(n_sa), 0.0);
        if (n_sa == 0) continue;
        const std::vector<double> oZ = A.omega_dot(sol.Z);
        std::vector<double> rhs(static_cast<size_t>(n_sa), 0.0);
        for (int v = 0; v < n_sa; ++v) rhs[v] = Ys[ti][v] + oZ[v];
        const std::vector<double> hy = hnn_block_solve(fsys, rhs);
        for (int v = 0; v < n_sa; ++v) sol.y[v] = -hy[v];
    }
    return sols;
}


}  // namespace cpreks
}  // namespace reks
}  // namespace psi
