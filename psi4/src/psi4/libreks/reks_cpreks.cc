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
#include "reks_fon_relax.h"
#include "reks_fon_solver.h"
#include "reks_math.h"
#include "reks_population.h"
#include "reks_report.h"
#include "reks_report_level.h"
#include "reks_si.h"
#include "reks_stage.h"
#include "psi4/libfock/jk.h"
#include "psi4/libmints/matrix.h"
#include "psi4/liboptions/liboptions.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libpsi4util/process.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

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

// d2H_KK/dx2 along the same DOF from the d2C the diag_dH call just filled.
double diag_d2H(const studio::Cassette& cassette, int K, const std::vector<double>& E_L,
                const std::vector<double>& d2C) {
    double d2E = 0.0;
    for (int L : cassette.config_microstate_writes(K)) d2E += d2C[L] * E_L[L];
    return d2E;
}

// W_L += scale * C_L(K_i) over config i's write window (H.cfg_C at the snapshot of H).
inline void add_config_weights(const studio::Cassette& cassette, const SIHamiltonian& H,
                               int i, double scale, std::vector<double>& W_L) {
    const studio::IntSpan Ls = cassette.config_microstate_writes(cassette.K_indices[i]);
    const double* Ci = H.cfg_C.data() + H.cfg_off[i];
    for (int k = 0; k < std::ssize(Ls); ++k) W_L[Ls[k]] += scale * Ci[k];
}

// Slot rows of a composite target (GradTarget n_slot > 0), n x ns configuration-major; ns = 0 otherwise.
// Factor F = sum_s x_s y_s^T: pair weight F_ij + F_ji, diagonal F_ii.
struct SlotRows {
    int ns = 0;
    const double* u = nullptr;
    const double* h = nullptr;
    const double* v = nullptr;

    static SlotRows of(const studio::grad::GradTarget& tg, int n) {
        SlotRows s;
        if (tg.n_slot == 0) return s;
        const size_t sz = static_cast<size_t>(n) * tg.n_slot;
        if (!tg.slot_u || tg.slot_u->size() != sz || tg.slot_h.size() != sz || tg.slot_s.size() != sz)
            throw PSIEXCEPTION("REKS cpreks: composite target slot rows are not n x n_slot.");
        s.ns = tg.n_slot;
        s.u = tg.slot_u->data();
        s.h = tg.slot_h.data();
        s.v = tg.slot_s.data();
        return s;
    }
    /// Every target's pair(u, y_t) (and pair(u, z_t) with z) in one pass over s, u shared by the nt targets:
    /// wy[t] = sum_s (u_i,s y_t,j,s + u_j,s y_t,i,s), wz[t] likewise, one accumulator per target.
    static void pair_all(const double* u, const double* const* y, const double* const* z, int nt, int ns, int i,
                         int j, double* wy, double* wz) {
        const double* ui = u + static_cast<size_t>(i) * ns;
        const double* uj = u + static_cast<size_t>(j) * ns;
        const size_t oi = static_cast<size_t>(i) * ns, oj = static_cast<size_t>(j) * ns;
        for (int t = 0; t < nt; ++t) wy[t] = 0.0;
        if (z != nullptr) {
            for (int t = 0; t < nt; ++t) wz[t] = 0.0;
#pragma omp simd reduction(+ : wy[:nt], wz[:nt])
            for (int s = 0; s < ns; ++s) {
                const double a = ui[s], b = uj[s];
                for (int t = 0; t < nt; ++t) {
                    wy[t] += a * y[t][oj + s] + b * y[t][oi + s];
                    wz[t] += a * z[t][oj + s] + b * z[t][oi + s];
                }
            }
        } else {
#pragma omp simd reduction(+ : wy[:nt])
            for (int s = 0; s < ns; ++s) {
                const double a = ui[s], b = uj[s];
                for (int t = 0; t < nt; ++t) wy[t] += a * y[t][oj + s] + b * y[t][oi + s];
            }
        }
    }
    /// The slot rows of targets rows[0..nt) (contract: one window A_W per cassette): true when every target is
    /// composite over one slot_u (h, v: their rows), false when none is; a mixed or split set is an internal error.
    static bool shared(const std::vector<SlotRows>& rows, int nt, std::vector<const double*>& h,
                       std::vector<const double*>& v) {
        int n_comp = 0;
        for (int t = 0; t < nt; ++t) n_comp += rows[t].ns > 0;
        if (n_comp == 0) return false;
        for (int t = 0; t < nt; ++t)
            if (rows[t].ns != rows[0].ns || rows[t].u != rows[0].u)
                throw PSIEXCEPTION("REKS cpreks: the composite targets of one cassette do not share slot_u.");
        h.resize(nt);
        v.resize(nt);
        for (int t = 0; t < nt; ++t) {
            h[t] = rows[t].h;
            v[t] = rows[t].v;
        }
        return true;
    }
    static double diag(const double* x, const double* y, int ns, int i) {
        const double* xi = x + static_cast<size_t>(i) * ns;
        const double* yi = y + static_cast<size_t>(i) * ns;
        double w = 0.0;
#pragma omp simd reduction(+ : w)
        for (int s = 0; s < ns; ++s) w += xi[s] * yi[s];
        return w;
    }
};

// dst[k] += sum_p parts[p][k] over the non-empty per-thread parts, in part order (one parallel loop over k); the
// parts are released.
void reduce_parts(std::vector<double>& dst, std::vector<std::vector<double>>& parts) {
    const int64_t m = static_cast<int64_t>(dst.size());
#pragma omp parallel for schedule(static)
    for (int64_t k = 0; k < m; ++k) {
        double x = dst[k];
        for (const std::vector<double>& p : parts)
            if (!p.empty()) x += p[k];
        dst[k] = x;
    }
    parts.clear();
}

// Catalog bound to the sector this cassette's configs live in. The coupling value
// pools and the fock/eri selector columns are numbered from that sector's first row,
// so a pool read through any other sector lands on foreign rows.
const studio::Catalog& cassette_view(const studio::Cassette& cassette) {
    if (cassette.K_indices.empty()) {
        throw PSIEXCEPTION(
            "REKS cpreks::cassette_view: the cassette carries no configs, so no "
            "catalog sector can be resolved for its coupling pools.");
    }
    return cassette.sector_catalog();
}

// One row of the relax Jacobian over the variables of `index` (the DOFs of the
// relax variable's own sector; local index v, flat column to_flat[v]):
// out[to_flat[v]] = dG_r/dn_v with G_r = dH_{Kp}/dn_r, written for the DOFs of the
// geminals the primary config reads (config_dep), every other entry left untouched:
// C_L(Kp) is a function of those geminals' occupations alone, so its derivative
// along any other DOF is identically zero. Every entry is the analytic second
// weight derivative (the mixed one across DOFs of any generations), exact at the
// box edges where the weight interpolant's curvature diverges.
void relax_jacobian_row(const studio::Cassette& pool, int Kp, const FonVar& vr,
                        const studio::grad::FonVarIndex& index, const std::vector<int>& to_flat,
                        const studio::FONSnapshot& fons, const std::vector<double>& E_L,
                        std::vector<double>& dC, std::vector<double>& d2C,
                        std::vector<double>& d2Cm, double* out) {
    const studio::ConfigDepView dep = pool.config_dep(Kp);
    const studio::IntSpan Ls = pool.config_microstate_writes(Kp);
    for (int gen = 0; gen < studio::kMaxGen; ++gen) {
        for (int g_sym : dep.geminal_reads[gen]) {
            const int g = studio::fon_cell_of(fons, Kp, gen, g_sym);
            for (int comp = 0; comp < index.width[gen][g] - 1; ++comp) {
                const int v = index.at(gen, g, comp);
                if (v < 0) continue;
                double dG = 0.0;
                if (gen == vr.gen && g == vr.g && comp == vr.comp) {
                    pool.compute_weight_derivs(gen, Kp, g, comp, fons, dC, d2C);
                    for (int L : Ls) dG += d2C[L] * E_L[L];
                } else {
                    pool.compute_mixed_weight_derivs(Kp, vr.gen, vr.g, vr.comp, gen, g, comp,
                                                     fons, d2Cm);
                    for (int L : Ls) dG += d2Cm[L] * E_L[L];
                }
                out[to_flat[v]] = dG;
            }
        }
    }
}

// Index of the variables of run sector s among `vars` (local v -> flat
// offset + position in vars), the columns a sector-s config row can reach.
studio::grad::FonVarIndex sector_index(const std::vector<FonVar>& vars, int s,
                                       const std::vector<int>& widths, const studio::FONSnapshot& fons,
                                       int offset, std::vector<int>& to_flat) {
    studio::grad::FonVarIndex index(widths, fons);
    to_flat.clear();
    for (size_t k = 0; k < vars.size(); ++k) {
        if (vars[k].s != s) continue;
        index.add(vars[k].gen, vars[k].g, vars[k].comp);
        to_flat.push_back(offset + static_cast<int>(k));
    }
    return index;
}

// The relax stationarity residual G_r = dH_{K_prim(r)}/dn_r and the matching
// diagonal curvature H_r = d2H_{K_prim(r)}/dn_r^2, each in its sector's pool at
// its sector's snapshot.
void relax_residual(const FonSystem& fsys, const std::vector<studio::Cassette>& relax_pools,
                    const std::vector<studio::FONSnapshot>& fon_state,
                    const std::vector<double>& E_L, std::vector<double>& G,
                    std::vector<double>& H) {
    G.assign(fsys.relax.size(), 0.0);
    H.assign(fsys.relax.size(), 0.0);
    int n_micro = 0;
    for (const studio::Cassette& pool : relax_pools)
        if (!pool.K_indices.empty()) n_micro = std::max(n_micro, pool.n_catalog_microstates());
    std::vector<double> dC(static_cast<size_t>(n_micro), 0.0);
    std::vector<double> d2C(static_cast<size_t>(n_micro), 0.0);
    for (size_t r = 0; r < fsys.relax.size(); ++r) {
        const FonVar& v = fsys.relax[r];
        const studio::Cassette& pool = relax_pools[v.s];
        const int Kp = fsys.relax_primary[r];
        G[r] = diag_dH(pool, Kp, v.gen, v.g, v.comp, fon_state[v.s], E_L, dC, d2C);
        H[r] = diag_d2H(pool, Kp, E_L, d2C);
    }
}

// Solve H_nn x = b over the free SA variables with the factor fsys.H_nn_lu. Returns x
// of length fsys.n_sa(); reads only b's SA prefix. On the sum facets F of
// fsys.sa_facets the solve is restricted to their tangent: with u = 1_F / sqrt(|F|),
// P = I - u u^T,
//   (P H P + u u^T) x = P b   ->   u^T x = 0.
std::vector<double> hnn_solve(const FonSystem& fsys, const std::vector<double>& b) {
    const int n = fsys.n_sa();
    std::vector<double> x(b.begin(), b.begin() + n);
    if (n == 0) return x;
    for (const std::vector<int>& F : fsys.sa_facets) project_sum_facet_vector(x, F);
    C_DGETRS('N', n, 1, const_cast<double*>(fsys.H_nn_lu.data()), n,
             const_cast<int*>(fsys.H_nn_piv.data()), x.data(), n);
    return x;
}

// Rotation gradient of a crew-row matrix: g[t] = -2 (X(p, q) - X(q, p)) over the pairs t = (p, q) of rot.
template <class Rows>
std::vector<double> rotation_gradient(const RotationSpace& rot, const Rows& X) {
    std::vector<double> g(rot.pairs.size());
    for (size_t t = 0; t < g.size(); ++t) {
        const auto& [p, q] = rot.pairs[t];
        g[t] = -2.0 * (X(p, q) - X(q, p));
    }
    return g;
}

}  // namespace

void relax_weight_derivs_add(const std::vector<studio::Cassette>& relax_pools, int K,
                             const FonVar& v, const std::vector<studio::FONSnapshot>& fon_state,
                             double scale, std::vector<double>& out, std::vector<double>& dC,
                             std::vector<double>& d2C) {
    const studio::Cassette& pool = relax_pools[v.s];
    pool.compute_weight_derivs(v.gen, K, v.g, v.comp, fon_state[v.s], dC, d2C);
    for (int L : pool.config_microstate_writes(K)) out[L] += scale * dC[L];
}

void add_relax_fold(const std::vector<studio::Cassette>& relax_pools, const std::vector<int>& primary,
                    const std::vector<FonVar>& vars, const std::vector<studio::FONSnapshot>& fon_state,
                    const std::vector<double>& y1, std::vector<double>& W) {
    int n_pool = 0;
    for (const studio::Cassette& pool : relax_pools)
        if (!pool.K_indices.empty()) n_pool = std::max(n_pool, pool.n_catalog_microstates());
    std::vector<double> dC(static_cast<size_t>(n_pool), 0.0), d2C(static_cast<size_t>(n_pool), 0.0);
    for (size_t r = 0; r < y1.size(); ++r) {
        if (y1[r] == 0.0) continue;
        relax_weight_derivs_add(relax_pools, primary[r], vars[r], fon_state, y1[r], W, dC, d2C);
    }
}

std::vector<double> sa_occupation_derivs(const studio::Cassette& sa_cassette, const std::vector<FonVar>& vars,
                                         const std::vector<studio::FONSnapshot>& fon_state) {
    const int n_active = sa_cassette.n_active_orbitals();
    const int n_total = sa_cassette.n_total_microstates();
    const int n_cat = sa_cassette.n_catalog_microstates();
    std::vector<double> dC_sa(static_cast<size_t>(n_total));
    std::vector<double> dC(static_cast<size_t>(n_cat), 0.0);
    std::vector<double> d2C(static_cast<size_t>(n_cat), 0.0);
    std::vector<double> df(vars.size() * static_cast<size_t>(n_active), 0.0);
    for (size_t k = 0; k < vars.size(); ++k) {
        const FonVar& v = vars[k];
        std::fill(dC_sa.begin(), dC_sa.end(), 0.0);
        studio::grad::sa_weight_derivs_add(sa_cassette, v.s, v.gen, v.g, v.comp, fon_state, 1.0, dC_sa, dC, d2C);
        const size_t row = k * static_cast<size_t>(n_active);
        for (int L = 0; L < n_total; ++L) {
            if (dC_sa[L] == 0.0) continue;
            const auto& m = sa_cassette.microstate(L);
            for (int i = 0; i < n_active; ++i) df[row + i] += dC_sa[L] * (m.alpha[i] + m.beta[i]);
        }
    }
    return df;
}

EnvKernel build_env_kernel(EnvFrame frame,
                           const studio::grad::GradDeck& deck,
                           const studio::Cassette& sa_cassette,
                           const std::vector<studio::FONSnapshot>& fon_state) {
    EnvKernel env;
    const int n_active = frame.n_active;

    // df_i/dn_v of every SA variable of the deck.
    std::vector<FonVar> vars;
    for (int gen = 0; gen < studio::kMaxGen; ++gen)
        for (const studio::grad::SaVar& v : deck.sa_vars[gen]) vars.push_back({v.s, gen, v.g, v.comp});
    frame.df = sa_occupation_derivs(sa_cassette, vars, fon_state);
    const int n = n_active > 0 ? static_cast<int>(frame.df.size()) / n_active : 0;
    frame.n_fon = n;

    // X_v = dD/dn_v = C_act diag(df_v) C_act^T.
    EnvRows resp = kernel_images(frame, KernelBasis::diagonal(n_active, frame.df), false);

    // K_nn[a, b] = tr((dD/dn_b) K dD/dn_a), symmetrized.
    env.K_nn.assign(static_cast<size_t>(n) * n, 0.0);
    for (int a = 0; a < n; ++a)
        for (int b = 0; b < n; ++b)
            env.K_nn[static_cast<size_t>(a) * n + b] = 0.5 * (resp.fon[a][b] + resp.fon[b][a]);
    env.rows = std::move(resp.rows);
    env.frame = std::move(frame);
    return env;
}

FonSystem build_fon_system(const studio::grad::GradDeck& deck,
                           const studio::Cassette& sa_cassette,
                           const std::vector<studio::Cassette>& relax_pools,
                           const std::vector<studio::FONSnapshot>& fon_state,
                           const std::vector<double>& E_L,
                           const std::array<double, studio::kMaxGen>& sa_fon_floor,
                           double fon_margin,
                           const EnvKernel* env,
                           double stat_tol) {
    const double fon_ceiling = 2.0 - fon_margin;
    // Variable classification: KKT active set of the box [lo, hi] the DOF was
    // optimized in, read within the optimizer's clamp window w (relax DOFs:
    // kFacetWindow; SA DOFs: kScfWindow, around the SCF box edges).
    //   active constraint: p within w of an edge, dE/dn pushing outward
    //     (dE/dn < 0 at hi, > 0 at lo), |dE/dn| > stat_tol, and the free
    //     stationary point of the local quadratic model, p - G/H, beyond the
    //     edge (or none along the outward direction, H <= 0) -> FROZEN
    //     constant, no response and no multiplier row. The projection
    //     separates the wall from an interior minimum inside the window:
    //     the weight interpolant's curvature diverges at n -> 2, so such a
    //     minimum carries |G| ~ 1e-5 with G/H ~ 1e-12 and the sign of G is
    //     not a multiplier.
    //   box of zero width, lo = hi -> frozen whatever G.
    //   otherwise -> free response variable (also an edge DOF with
    //     |G| <= stat_tol: the sign of a round-off residual is not read).
    constexpr double kMicroWindow = kFacetWindow;
    constexpr double kScfWindow = 1e-8;
    enum class Kind { Pinned, Free };
    auto classify = [&](double p, double lo, double hi, double w, double G, double H) {
        if (hi <= lo) return Kind::Pinned;
        const double p_free = (H > 0.0) ? p - G / H : p;
        const bool clamped =
            (p >= hi - w && G < 0.0 && (H <= 0.0 || p_free >= hi)) ||
            (p <= lo + w && G > 0.0 && (H <= 0.0 || p_free <= lo));
        return (clamped && std::abs(G) > stat_tol) ? Kind::Pinned : Kind::Free;
    };
    // Classifies the variables of one slot (positions p, residuals G, diagonal curvatures H,
    // box [lo, hi], window win; hess(a, b) = d2E/dn_a dn_b). Each component is first classified
    // on its own box. A slot of width w >= 3 with all w - 1 components as variables has the
    // dependent occupation n_dep = 2 - sum_k p_k >= lo; with O the components not pinned on
    // their own box (n_O = |O|), it sits on its sum facet when
    //   n_dep <= lo + win,  mu = mean_{k in O} G_k < -stat_tol,
    //   and n_dep + mu / H_t <= lo (or H_t <= 0),  H_t = sum_{a,b in O} hess(a, b) / n_O^2
    // (the model along t = -n_dep, dn_k = t / n_O on O). On the facet the components are
    // classified by G_eff = G - mu, mu re-taken over the components not pinned, iterated to a
    // fixed pinned set; the facet is dropped when mu ends >= -stat_tol, and a single remaining
    // free component is fixed by the facet and pinned too.
    struct SlotKinds {
        std::vector<Kind> kind;
        std::vector<double> G_eff;
        bool facet = false;
        double n_dep = 2.0, mean_G = 0.0;
    };
    auto slot_kinds = [&](const std::vector<double>& p, const std::vector<double>& G,
                          const std::vector<double>& H, int width, double lo, double hi, double win,
                          const auto& hess) {
        const int nk = static_cast<int>(p.size());
        SlotKinds out;
        out.G_eff = G;
        out.kind.resize(nk);
        for (int k = 0; k < nk; ++k) out.kind[k] = classify(p[k], lo, hi, win, G[k], H[k]);
        if (width < 3 || nk != width - 1) return out;
        for (int k = 0; k < nk; ++k) out.n_dep -= p[k];
        if (out.n_dep > lo + win) return out;

        std::vector<int> open;
        for (int k = 0; k < nk; ++k)
            if (out.kind[k] != Kind::Pinned) open.push_back(k);
        if (open.empty()) return out;
        const int n_open = static_cast<int>(open.size());
        double mu = 0.0;
        for (int k : open) mu += G[k];
        mu /= n_open;
        if (mu >= -stat_tol) return out;
        double H_t = 0.0;
        for (int a = 0; a < n_open; ++a) {
            H_t += hess(open[a], open[a]);
            for (int c = a + 1; c < n_open; ++c) H_t += 2.0 * hess(open[a], open[c]);
        }
        H_t /= static_cast<double>(n_open) * n_open;
        if (H_t > 0.0 && out.n_dep + mu / H_t > lo) return out;

        std::vector<Kind> kind = out.kind;
        std::vector<double> G_eff(nk);
        for (int pass = 0; pass <= nk; ++pass) {
            mu = 0.0;
            int n_unpinned = 0;
            for (int k = 0; k < nk; ++k)
                if (kind[k] != Kind::Pinned) {
                    mu += G[k];
                    ++n_unpinned;
                }
            if (n_unpinned > 0) mu /= n_unpinned;
            bool changed = false;
            for (int k = 0; k < nk; ++k) {
                G_eff[k] = G[k] - mu;
                const Kind kk = classify(p[k], lo, hi, win, G_eff[k], H[k]);
                changed = changed || kk != kind[k];
                kind[k] = kk;
            }
            if (!changed) break;
        }
        if (mu >= -stat_tol) return out;
        out.facet = true;
        out.mean_G = mu;
        out.kind = kind;
        out.G_eff = G_eff;
        if (std::count(out.kind.begin(), out.kind.end(), Kind::Free) <= 1)
            std::fill(out.kind.begin(), out.kind.end(), Kind::Pinned);
        return out;
    };
    FonSystem fsys;
    const int n_micro_sa = sa_cassette.n_catalog_microstates();
    std::vector<double> dC_sa(static_cast<size_t>(n_micro_sa), 0.0);
    std::vector<double> d2C_sa(static_cast<size_t>(n_micro_sa), 0.0);
    // Environment part of d2E_SA/dn_a dn_b, a and b positions among the deck's SA variables.
    auto env_hessian = [&](int a, int b) {
        return env ? env->K_nn[static_cast<size_t>(a) * env->n() + b] : 0.0;
    };
    // Mixed d2E_SA/dn_a dn_b (a != b) at deck positions (pa, pb): the weight curvature over the
    // configs of the variables' common sector (zero across sectors) plus the environment part;
    // the diagonal is the slot loop's H.
    auto sa_hessian = [&](const FonVar& va, int pa, const FonVar& vb, int pb) {
        double H_ab = env_hessian(pa, pb);
        if (va.s != vb.s) return H_ab;
        const studio::FONSnapshot& fons = fon_state[va.s];
        for (int i : sa_cassette.sector_config_positions(va.s)) {
            const int K = sa_cassette.K_indices[i];
            sa_cassette.compute_mixed_weight_derivs(K, va.gen, va.g, va.comp, vb.gen, vb.g, vb.comp, fons,
                                                    d2C_sa);
            H_ab += sa_cassette.K_weights[i] * diag_d2H(sa_cassette, K, E_L, d2C_sa);
        }
        return H_ab;
    };
    std::vector<double> sa_diag;  // d2E_SA/dn^2 of each fsys.sa entry
    int deck_pos = 0;             // position of the slot's first variable among the deck's SA variables
    // SA variables slot by slot (deck order: sector, slot, comp ascending within a gen).
    for (int gen = 0; gen < studio::kMaxGen; ++gen) {
        const std::vector<studio::grad::SaVar>& dofs = deck.sa_vars[gen];
        const double lo = fon_lower_bound(sa_fon_floor[gen], fon_margin);
        for (size_t i0 = 0; i0 < dofs.size();) {
            size_t i1 = i0;
            while (i1 < dofs.size() && dofs[i1].s == dofs[i0].s && dofs[i1].g == dofs[i0].g) ++i1;
            const int s = dofs[i0].s, g = dofs[i0].g;
            const int nk = static_cast<int>(i1 - i0);
            const studio::FONSnapshot& fons = fon_state[s];
            std::vector<FonVar> vars;
            std::vector<double> p(nk), G(nk), H(nk);
            for (int k = 0; k < nk; ++k) {
                const int comp = dofs[i0 + k].comp;
                vars.push_back(FonVar{s, gen, g, comp});
                double g_sa = 0.0, h_sa = 0.0;
                for (int i : sa_cassette.sector_config_positions(s)) {
                    const int K = sa_cassette.K_indices[i];
                    const double w_K = sa_cassette.K_weights[i];
                    g_sa += w_K * diag_dH(sa_cassette, K, gen, g, comp, fons, E_L, dC_sa, d2C_sa);
                    h_sa += w_K * diag_d2H(sa_cassette, K, E_L, d2C_sa);
                }
                p[k] = fons.layers[gen][g].n[comp];
                G[k] = g_sa;
                H[k] = h_sa + env_hessian(deck_pos + k, deck_pos + k);
            }

            const SlotKinds sk = slot_kinds(p, G, H, studio::fon_cell_width(fons, sa_cassette.geminal_widths, gen, g),
                                            lo, fon_ceiling,
                                            kScfWindow, [&](int a, int c) {
                                                return a == c ? H[a]
                                                              : sa_hessian(vars[a], deck_pos + a, vars[c],
                                                                           deck_pos + c);
                                            });
            const std::vector<double>& G_eff = sk.G_eff;
            const bool facet = sk.facet;
            if (facet && report::reports(4))
                outfile->Printf(
                    "  [GRAD-FON] SA slot (sector %d, gen %d, g %d) on its sum facet: dependent "
                    "n = %.3e, mean dE_SA/dn = %.3e; components on the facet tangent\n",
                    s, gen, g, sk.n_dep, sk.mean_G);

            std::vector<int> facet_positions;
            for (int k = 0; k < nk; ++k) {
                const int comp = vars[k].comp;
                switch (sk.kind[k]) {
                    case Kind::Pinned:
                        if (report::reports(4))
                            outfile->Printf(
                                "  [GRAD-FON] SA variable (sector %d, gen %d, g %d, comp %d) pinned at "
                                "n = %.10f (dE_SA/dn = %.3e, d2E_SA/dn2 = %.3e): "
                                "frozen, no response row\n",
                                s, gen, g, comp, p[k], G_eff[k], H[k]);
                        break;
                    case Kind::Free:
                        if (report::reports(4))
                            outfile->Printf(
                                "  [GRAD-FON] SA variable (sector %d, gen %d, g %d, comp %d) free at "
                                "n = %.10f (dE_SA/dn = %.3e, d2E_SA/dn2 = %.3e)\n",
                                s, gen, g, comp, p[k], G_eff[k], H[k]);
                        if (facet) facet_positions.push_back(fsys.n_sa());
                        fsys.sa.push_back(vars[k]);
                        fsys.sa_deck.push_back(deck_pos + k);
                        fsys.g_n.push_back(G[k]);
                        sa_diag.push_back(H[k]);
                        break;
                }
            }
            if (facet_positions.size() >= 2) fsys.sa_facets.push_back(std::move(facet_positions));
            deck_pos += nk;
            i0 = i1;
        }
    }
    {
        FonSystem cand;
        for (int gen = 0; gen < studio::kMaxGen; ++gen) {
            for (const studio::grad::RelaxVar& rv : deck.relax_vars[gen]) {
                cand.relax.push_back(FonVar{rv.s, gen, rv.g, rv.comp});
                cand.relax_primary.push_back(rv.K_primary);
            }
        }
        std::vector<double> G_all, H_all;
        relax_residual(cand, relax_pools, fon_state, E_L, G_all, H_all);
        // Mixed d2H_{K_prim}/dn_a dn_b (a != b) of two relax variables of one slot and primary
        // config; the diagonal is relax_residual's H.
        int n_micro_rx = 0;
        for (const studio::Cassette& pool : relax_pools)
            if (!pool.K_indices.empty()) n_micro_rx = std::max(n_micro_rx, pool.n_catalog_microstates());
        std::vector<double> d2C_rx(static_cast<size_t>(n_micro_rx), 0.0);
        auto relax_hessian = [&](const FonVar& va, const FonVar& vb, int Kp) {
            const studio::Cassette& pool = relax_pools[va.s];
            pool.compute_mixed_weight_derivs(Kp, va.gen, va.g, va.comp, vb.gen, vb.g, vb.comp, fon_state[va.s],
                                             d2C_rx);
            return diag_d2H(pool, Kp, E_L, d2C_rx);
        };
        // Relax variables slot by slot: consecutive variables of one sector, gen, slot and
        // primary config, against fon_relax's box [fon_margin, 2 - fon_margin].
        for (size_t r0 = 0; r0 < cand.relax.size();) {
            const FonVar& v0 = cand.relax[r0];
            const int Kp = cand.relax_primary[r0];
            size_t r1 = r0;
            while (r1 < cand.relax.size() && cand.relax[r1].s == v0.s && cand.relax[r1].gen == v0.gen &&
                   cand.relax[r1].g == v0.g && cand.relax_primary[r1] == Kp)
                ++r1;
            const int nk = static_cast<int>(r1 - r0);
            const int width = studio::fon_cell_width(fon_state[v0.s], relax_pools[v0.s].geminal_widths, v0.gen, v0.g);
            std::vector<double> p(nk), G(G_all.begin() + r0, G_all.begin() + r1),
                H(H_all.begin() + r0, H_all.begin() + r1);
            for (int k = 0; k < nk; ++k) {
                const FonVar& v = cand.relax[r0 + k];
                p[k] = fon_state[v.s].layers[v.gen][v.g].n[v.comp];
            }
            const SlotKinds sk = slot_kinds(p, G, H, width, fon_margin, fon_ceiling,
                                            kMicroWindow, [&](int a, int c) {
                                                return a == c ? H[a]
                                                              : relax_hessian(cand.relax[r0 + a],
                                                                              cand.relax[r0 + c], Kp);
                                            });
            if (sk.facet && report::reports(4))
                outfile->Printf(
                    "  [GRAD-FON] relax slot (sector %d, gen %d, g %d, primary K %d) on its sum facet: "
                    "dependent n = %.3e, mean G = %.3e; components on the facet tangent\n",
                    v0.s, v0.gen, v0.g, Kp, sk.n_dep, sk.mean_G);
            std::vector<int> facet_positions;
            for (int k = 0; k < nk; ++k) {
                const FonVar& v = cand.relax[r0 + k];
                switch (sk.kind[k]) {
                    case Kind::Pinned:
                        if (report::reports(4))
                            outfile->Printf(
                                "  [GRAD-FON] relax variable (sector %d, gen %d, g %d, comp %d, primary K %d) "
                                "pinned at n = %.10f (G = %.3e, H = %.3e): frozen, no response row\n",
                                v.s, v.gen, v.g, v.comp, Kp, p[k], sk.G_eff[k], H[k]);
                        break;
                    case Kind::Free:
                        if (report::reports(4))
                            outfile->Printf(
                                "  [GRAD-FON] relax variable (sector %d, gen %d, g %d, comp %d, primary K %d) "
                                "free at n = %.10f (G = %.3e, H = %.3e)\n",
                                v.s, v.gen, v.g, v.comp, Kp, p[k], sk.G_eff[k], H[k]);
                        if (sk.facet) facet_positions.push_back(fsys.n_relax());
                        fsys.relax.push_back(v);
                        fsys.relax_primary.push_back(Kp);
                        break;
                }
            }
            if (facet_positions.size() >= 2) fsys.relax_facets.push_back(std::move(facet_positions));
            r0 = r1;
        }
    }

    // H_nn over the FREE SA variables, and its LU factor on the facet tangents.
    {
        const int n = fsys.n_sa();
        fsys.H_nn.assign(static_cast<size_t>(n) * n, 0.0);
        for (int a = 0; a < n; ++a) {
            fsys.H_nn[static_cast<size_t>(a) * n + a] = sa_diag[a];
            for (int b = a + 1; b < n; ++b) {
                const double H_ab = sa_hessian(fsys.sa[a], fsys.sa_deck[a], fsys.sa[b], fsys.sa_deck[b]);
                fsys.H_nn[static_cast<size_t>(a) * n + b] = H_ab;
                fsys.H_nn[static_cast<size_t>(b) * n + a] = H_ab;
            }
        }
        if (env && report::reports(4)) {
            double k_max = 0.0, k_cross = 0.0;
            for (int a = 0; a < n; ++a)
                for (int b = 0; b < n; ++b) {
                    const double k = std::abs(env_hessian(fsys.sa_deck[a], fsys.sa_deck[b]));
                    k_max = std::max(k_max, k);
                    if (fsys.sa[a].s != fsys.sa[b].s) k_cross = std::max(k_cross, k);
                }
            outfile->Printf("  [GRAD-FON] environment curvature K_nn over %d free SA variables: max |K_nn| = %.3e, "
                            "max between sectors = %.3e\n",
                            n, k_max, k_cross);
        }
        fsys.H_nn_lu = fsys.H_nn;
        fsys.H_nn_piv.assign(static_cast<size_t>(n), 0);
        for (const std::vector<int>& F : fsys.sa_facets) restrict_matrix_to_sum_facet(fsys.H_nn_lu, n, F);
        if (n > 0) {
            const int info = C_DGETRF(n, n, fsys.H_nn_lu.data(), n, fsys.H_nn_piv.data());
            if (info != 0)
                throw PSIEXCEPTION("REKS cpreks::build_fon_system: H_nn factorization failed (info " +
                                   std::to_string(info) + ").");
        }
    }

    // Relax Jacobian J[r,s] = dG_r/dn_s = d2H_{K_prim(r)}/dn_r dn_s, row r over
    // the DOFs of r's sector its primary config reads (the rest of the row is zero).
    const int n_rx = fsys.n_relax();
    if (n_rx > 0) {
        fsys.J.assign(static_cast<size_t>(n_rx) * n_rx, 0.0);
        std::vector<int> to_flat;
        std::vector<double> dC_u, d2C_u, d2Cm_u;
        for (int s = 0; s < static_cast<int>(relax_pools.size()); ++s) {
            const studio::Cassette& pool = relax_pools[s];
            if (pool.K_indices.empty()) continue;
            const studio::grad::FonVarIndex index =
                sector_index(fsys.relax, s, pool.geminal_widths, fon_state[s], 0, to_flat);
            const size_t n_micro_u = static_cast<size_t>(pool.n_catalog_microstates());
            dC_u.assign(n_micro_u, 0.0);
            d2C_u.assign(n_micro_u, 0.0);
            d2Cm_u.assign(n_micro_u, 0.0);
            for (int r = 0; r < n_rx; ++r) {
                if (fsys.relax[r].s != s) continue;
                relax_jacobian_row(pool, fsys.relax_primary[r], fsys.relax[r], index, to_flat,
                                   fon_state[s], E_L, dC_u, d2C_u, d2Cm_u,
                                   fsys.J.data() + static_cast<size_t>(r) * n_rx);
            }
        }
    }

    // Report level 4: every J column against the central difference of G over its
    // occupation, (G(n_c + h) - G(n_c - h)) / 2h, the dependent occupation following.
    if (n_rx > 0 && report::reports(4)) {
        constexpr double h = 1e-7;
        std::vector<studio::FONSnapshot> work = fon_state;
        std::vector<double> Gp, Gm, Hs;
        for (int c = 0; c < n_rx; ++c) {
            const FonVar& vc = fsys.relax[c];
            auto& cell = work[vc.s].layers[vc.gen][vc.g];
            const int w = studio::fon_cell_width(fon_state[vc.s], relax_pools[vc.s].geminal_widths, vc.gen, vc.g);
            cell.n[vc.comp] += h;
            cell.n[w - 1] -= h;
            relax_residual(fsys, relax_pools, work, E_L, Gp, Hs);
            cell.n[vc.comp] -= 2.0 * h;
            cell.n[w - 1] += 2.0 * h;
            relax_residual(fsys, relax_pools, work, E_L, Gm, Hs);
            cell.n[vc.comp] += h;
            cell.n[w - 1] -= h;
            for (int r = 0; r < n_rx; ++r) {
                const double fd = (Gp[r] - Gm[r]) / (2.0 * h);
                const double an = fsys.J[static_cast<size_t>(r) * n_rx + c];
                if (std::abs(fd - an) > 1e-5 * std::max(1.0, std::abs(an)))
                    outfile->Printf(
                        "  [GRAD-FON] J check: row (s %d, gen %d, g %d, K %d) col (s %d, gen %d, "
                        "g %d): analytic %.8e  FD %.8e\n",
                        fsys.relax[r].s, fsys.relax[r].gen, fsys.relax[r].g,
                        fsys.relax_primary[r], vc.s, vc.gen, vc.g, an, fd);
            }
        }
        outfile->Printf("  [GRAD-FON] J check done over %d relax variables\n", n_rx);
    }

    return fsys;
}

std::vector<RdFactors> rd_factors(const reks::SIResult& sir, int mx, const double* X, int mz, const double* Z,
                                  const std::vector<RdBilinear>& bil, const std::vector<int>& ends) {
    const int n_t = static_cast<int>(ends.size());
    std::vector<RdFactors> out(static_cast<size_t>(n_t));
    const int n = sir.n_states;
    if (sir.s_evals.empty() || sir.s_rank == n || bil.empty()) return out;
    const BlockedMatrix& S = sir.overlap;
    const BlockedEigenvectors& U = sir.s_evecs;
    const int nb = S.n_blocks();

    // Per block: eigenvalues by local column (ascending: the d_c dropped modes s <= overlap_sigma are the
    // local columns [0, d_c), the retained ones [d_c, b)).
    std::vector<std::vector<double>> s_loc(static_cast<size_t>(nb));
    for (int c = 0; c < nb; ++c) s_loc[c].resize(S.blocks[c].size());
    for (int k = 0; k < n; ++k) s_loc[U.block_of[k]][U.local_col[k]] = sir.s_evals[k];
    // Truncated blocks, their rows and near-null modes N (local columns): |s_i| > tau_c =
    // max(1e-12 min s_ret, 10 b eps s_max).
    auto lay = std::make_shared<RdLayout>();
    lay->pos.assign(static_cast<size_t>(n), -1);
    lay->mx = mx;
    lay->mz = mz;
    std::vector<int> tblk, row0, n_drop(static_cast<size_t>(nb), 0);
    std::vector<std::vector<int>> near(static_cast<size_t>(nb));
    lay->n1_off.push_back(0);
    for (int c = 0; c < nb; ++c) {
        const std::vector<double>& s = s_loc[c];
        const int b = static_cast<int>(s.size());
        const int dc = static_cast<int>(std::count_if(s.begin(), s.end(), [&](double v) { return v <= sir.overlap_sigma; }));
        if (dc == 0) continue;
        n_drop[c] = dc;
        if (dc < b) {
            const double tau = std::max(1e-12 * s[dc], 10.0 * b * std::numeric_limits<double>::epsilon() * s[b - 1]);
            for (int e = 0; e < dc; ++e) {
                if (std::abs(s[e]) > tau) near[c].push_back(e);
                lay->drop_ratio = std::max(lay->drop_ratio, std::abs(s[e]) / s[dc]);
            }
        }
        const int d = static_cast<int>(near[c].size());
        lay->n_near += d;
        tblk.push_back(c);
        row0.push_back(static_cast<int>(lay->rows.size()));
        const std::vector<int>& idx = S.blocks[c];
        for (int r = 0; r < b; ++r) {
            lay->pos[idx[r]] = static_cast<int>(lay->rows.size());
            lay->rows.push_back(idx[r]);
            lay->n1_off.push_back(lay->n1_off.back() + d);
            for (int e : near[c]) lay->u1.push_back(U.block_row(c, r, b)[e]);
        }
    }
    const size_t n_rows = lay->rows.size();
    lay->g.assign(n_rows * mx, 0.0);
    lay->p.assign(n_rows * mz, 0.0);
    for (int t = 0; t < n_t; ++t) {
        RdFactors& f = out[t];
        f.layout = lay;
        f.bil.assign(bil.begin() + (t > 0 ? ends[t - 1] : 0), bil.begin() + ends[t]);
        f.w1.assign(lay->u1.size(), 0.0);
    }

    // Per truncated block c (rows x, z of the block, b x mx resp. b x mz; U_d, U_r the dropped and retained columns
    // of the block's eigenvector tile Ub, ld b):
    //   F_0: Dx = U_d^T x,  g = (I - P_c) x = U_d Dx;  Rz = U_r^T z,  p = S_c^+ z = U_r diag(1/s_r) Rz;
    //   F_1: Xn = the N rows of Dx; per target M = K1 o sum_k scale_k Xn[:, x_k] Rz[:, z_k]^T,
    //        K1_ij = s_i / (s_j (s_j - s_i)); W = U_r M^T (b x d'), wt_i[row] = W[row, i].
#pragma omp parallel for schedule(dynamic, 1)
    for (int a = 0; a < static_cast<int>(tblk.size()); ++a) {
        const int c = tblk[a];
        const std::vector<int>& idx = S.blocks[c];
        const int b = static_cast<int>(idx.size());
        const int dc = n_drop[c];
        const int pc = b - dc;
        std::vector<double> xb(static_cast<size_t>(b) * mx), zb(static_cast<size_t>(b) * mz);
        for (int r = 0; r < b; ++r) {
            std::copy(X + static_cast<size_t>(idx[r]) * mx, X + static_cast<size_t>(idx[r] + 1) * mx,
                      xb.begin() + static_cast<size_t>(r) * mx);
            std::copy(Z + static_cast<size_t>(idx[r]) * mz, Z + static_cast<size_t>(idx[r] + 1) * mz,
                      zb.begin() + static_cast<size_t>(r) * mz);
        }
        double* const Ub = const_cast<double*>(U.block_row(c, 0, b));
        double* const Ur = Ub + dc;
        const std::vector<double>& s = s_loc[c];
        std::vector<double> Dx(static_cast<size_t>(dc) * mx);
        C_DGEMM('T', 'N', dc, mx, b, 1.0, Ub, b, xb.data(), mx, 0.0, Dx.data(), mx);
        C_DGEMM('N', 'N', b, mx, dc, 1.0, Ub, b, Dx.data(), mx, 0.0, lay->g.data() + static_cast<size_t>(row0[a]) * mx,
                mx);
        if (pc == 0) continue;
        std::vector<double> Rz(static_cast<size_t>(pc) * mz), Rs(Rz.size());
        C_DGEMM('T', 'N', pc, mz, b, 1.0, Ur, b, zb.data(), mz, 0.0, Rz.data(), mz);
        for (int j = 0; j < pc; ++j)
            for (int v = 0; v < mz; ++v) Rs[static_cast<size_t>(j) * mz + v] = Rz[static_cast<size_t>(j) * mz + v] / s[dc + j];
        C_DGEMM('N', 'N', b, mz, pc, 1.0, Ur, b, Rs.data(), mz, 0.0, lay->p.data() + static_cast<size_t>(row0[a]) * mz,
                mz);
        const int d = static_cast<int>(near[c].size());
        if (d == 0) continue;
        std::vector<double> M(static_cast<size_t>(d) * pc);
        for (int t = 0; t < n_t; ++t) {
            RdFactors& f = out[t];
            std::fill(M.begin(), M.end(), 0.0);
            for (const RdBilinear& bk : f.bil)
                for (int e = 0; e < d; ++e) {
                    const double xe = bk.scale * Dx[static_cast<size_t>(near[c][e]) * mx + bk.x];
                    double* Me = M.data() + static_cast<size_t>(e) * pc;
                    for (int j = 0; j < pc; ++j) Me[j] += xe * Rz[static_cast<size_t>(j) * mz + bk.z];
                }
            for (int e = 0; e < d; ++e) {
                const double si = s[near[c][e]];
                for (int j = 0; j < pc; ++j) {
                    const double sj = s[dc + j];
                    M[static_cast<size_t>(e) * pc + j] *= si / (sj * (sj - si));
                }
            }
            // The block's rows hold d entries each, consecutively: W (b x d) is written in place.
            C_DGEMM('N', 'T', b, d, pc, 1.0, Ur, b, M.data(), pc, 0.0, f.w1.data() + lay->n1_off[row0[a]], d);
        }
    }
    return out;
}

std::vector<std::vector<double>> assemble_Y(const studio::grad::GradDeck& deck,
                                            const std::vector<int>& target_idx,
                                            const FonSystem& fsys,
                                            const studio::Cassette& si_cassette,
                                            const studio::Cassette& sa_cassette,
                                            const reks::SIResult& sir,
                                            const std::vector<studio::FONSnapshot>& fon_state,
                                            const std::vector<double>& E_L,
                                            const std::vector<int>& fock_act_row,
                                            const std::vector<double>& fock_act,
                                            const ActiveEriTiles& active_eri,
                                            double hf_exchange_fraction,
                                            int n_y,
                                            std::vector<std::vector<double>>* dS_rows,
                                            const DressResponse* dress) {
    const int nT = static_cast<int>(target_idx.size());
    if (n_y < 0 || n_y > nT) throw PSIEXCEPTION("REKS cpreks::assemble_Y: n_y is outside [0, number of targets].");
    const int n = static_cast<int>(si_cassette.K_indices.size());
    // The cassette's configs read the snapshot of its run sector.
    const int s_c = si_cassette.sector();
    const studio::FONSnapshot& fons = fon_state[s_c];
    // Per target: ket row c, bra row cb (c itself for a state target, quadratic form; a_I for a
    // transition column, bilinear form), energy E_m, and the rank-deficient factors (explicit rd of
    // the target, else built below). Pair quantities are target-independent.
    std::vector<const double*> c(nT), cb(nT);
    std::vector<double> E_m(nT);
    std::vector<const RdFactors*> rd_y(nT, nullptr), rd_s(nT, nullptr);
    std::vector<char> rd_explicit(nT, 0);
    // Composite targets: slot rows u, h (Gamma_H) and v (S factor), n x ns.
    std::vector<SlotRows> slot_rows(nT);
    // Zero bra/ket of the targets that carry an explicit rd alone, allocated once at the first such target.
    std::vector<double> zero_row;
    for (int t = 0; t < nT; ++t) {
        const studio::grad::GradTarget& tg = deck.targets[target_idx[t]];
        slot_rows[t] = SlotRows::of(tg, n);
        rd_explicit[t] = tg.rd != nullptr || slot_rows[t].ns > 0;
        const bool rd_set = tg.rd && tg.rd->layout;
        if (tg.c.empty() && tg.c_bra.empty() && tg.rd) {
            if (zero_row.empty()) zero_row.assign(static_cast<size_t>(n), 0.0);
            c[t] = cb[t] = zero_row.data();
        } else {
            if (static_cast<int>(tg.c.size()) != n || (!tg.c_bra.empty() && static_cast<int>(tg.c_bra.size()) != n))
                throw PSIEXCEPTION("REKS cpreks::assemble_Y: target coefficient row is not "
                                   "the cassette dimension.");
            c[t] = tg.c.data();
            cb[t] = tg.c_bra.empty() ? c[t] : tg.c_bra.data();
        }
        E_m[t] = tg.E_m;
        if (rd_set) {
            rd_s[t] = tg.rd.get();
            if (t < n_y) rd_y[t] = tg.rd.get();
        }
    }
    // Composite targets: every target of the cassette over one slot_u (rows h_t, v_t for the shared-u pair kernel).
    std::vector<const double*> slot_h_all, slot_v_all;
    const bool composite = SlotRows::shared(slot_rows, nT, slot_h_all, slot_v_all);
    std::vector<std::vector<double>> Ys(nT);
    if (nT == 0) return Ys;
    si_cassette.prefetch(studio::CatalogFile::Need::pairs);
    si_cassette.prefetch(studio::CatalogFile::Need::couplings);
    // The cassette's SI Hamiltonian (damped, pair slots) and overlap (blocked), built
    // at the same FON snapshot the targets were solved in; c and E_m are its
    // eigenpairs.
    const SIHamiltonian& H_si = sir.hamiltonian;
    if (sir.n_states != n || H_si.n != n || !H_si.has_pairs() || sir.overlap.n != n)
        throw PSIEXCEPTION("REKS cpreks::assemble_Y: the SI result does not carry the "
                                 "cassette's Hamiltonian and overlap at its dimension.");
    const bool damping_live = si::b50_live(hf_exchange_fraction);

    const studio::Catalog& cat = cassette_view(si_cassette);

    const int n_micro = si_cassette.n_catalog_microstates();
    std::vector<double> dC(static_cast<size_t>(n_micro), 0.0);
    std::vector<double> d2C(static_cast<size_t>(n_micro), 0.0);

    // Coupling tables; the three- and four-orbital selector columns are varint-coded
    // and decoded for the sector.
    const studio::coupling::CouplingPools cp = cat.coupling_pools();
    const studio::SelectorPacks packs = studio::decode_selector_packs(cat);
    const int n_active = si_cassette.n_active_orbitals();

    // Response variables this cassette reaches, local index v -> flat Y position
    // to_flat[v]: the SA variables of the cassette's own sector, then the relax
    // variables of that sector. Every pair's derivative is evaluated for all of
    // them in one pass.
    std::vector<int> to_flat;
    studio::grad::FonVarIndex index =
        sector_index(fsys.sa, s_c, sa_cassette.geminal_widths, fons, 0, to_flat);
    for (int r = 0; r < fsys.n_relax(); ++r) {
        const FonVar& var = fsys.relax[r];
        if (var.s != s_c) continue;
        index.add(var.gen, var.g, var.comp);
        to_flat.push_back(fsys.n_sa() + r);
    }
    const int n_var = index.n_var();
    // Every pool factor's value and derivative over the variables it reads, once per FON reader (the symbol
    // snapshot, each non-primary family); the pair terms are windows over this pool.
    const studio::grad::ReaderCaches rc =
        studio::grad::make_reader_caches(si_cassette, cp, si_cassette.n_factor(), fons, &index);
    // The pair windows name microstates in the file's ids.
    const studio::FileLView<double> E_file(si_cassette, E_L);
    const studio::FileLView<int>    fock_row_file(si_cassette, fock_act_row);
    const std::vector<double> x3 =
        studio::threeorb_values(cp, packs, fock_row_file.data(), fock_act, n_active);
    auto dEH = [&](int K, const studio::coupling::PairValues& win, studio::grad::FonDerivAcc& acc) {
        studio::grad::eval_pair_dH_dn_all(win, cp, packs, E_file.data(), x3.data(), active_eri, rc.fac_of(K),
                                          rc.dfac_of(K), acc);
    };
    auto dES = [&](int K, const studio::coupling::PairValues& win, studio::grad::FonDerivAcc& acc) {
        studio::grad::eval_pair_dS_dn_all(win.overlap_ref, cp, rc.fac_of(K), rc.dfac_of(K), acc);
    };

    // Diagonal derivatives of every variable, config-major: dHdiag[i * n_var + v],
    // dSdiag[i * n_var + v] = dS_KK/dn_v (K = K_i), and the variables each config's
    // diagonal or norm actually responds to.
    const std::vector<double> dSdiag = studio::grad::diag_dS_all(si_cassette, cp, rc, n_var);
    std::vector<double> dHdiag(static_cast<size_t>(n) * n_var, 0.0);
    std::vector<std::vector<int>> diag_vars(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        double* dHd = dHdiag.data() + static_cast<size_t>(i) * n_var;
        const double* dSd = dSdiag.data() + static_cast<size_t>(i) * n_var;
        studio::grad::diag_dH_all(si_cassette, si_cassette.K_indices[i], fons, E_L, index,
                                  dC, d2C, dHd);
        for (int v = 0; v < n_var; ++v)
            if (dHd[v] != 0.0 || dSd[v] != 0.0) diag_vars[i].push_back(v);
    }
    // Damping arguments' derivatives once per config: de_cfg[i * n_var + v] = de_i/dn_v =
    // (dH_ii/dn_v - e_i dS_ii/dn_v) / S_ii.
    const std::vector<double> de_cfg =
        damping_live ? si::damping_arg_derivs(n, n_var, H_si.inv_S.data(), H_si.e_cfg.data(), dHdiag, dSdiag)
                     : std::vector<double>();

    // Report level 4: the differentiated diagonal against the SI Hamiltonian's, and
    // every dH_KK/dn_v, dS_KK/dn_v against (X_KK(n_v + h) - X_KK(n_v - h)) / 2h.
    if (report::reports(4)) {
        const std::vector<double> Hdiag = si::config_weights(si_cassette, fons, E_L, rc.fac0.data()).Hdiag;
        for (int i = 0; i < n; ++i) {
            const double h_si = H_si.diag[i] - (H_si.dressing ? H_si.dressing->d[i] : 0.0);
            if (std::abs(Hdiag[i] - h_si) > 1e-10)
                outfile->Printf("  [GRAD-Y] diag check: K %d H_KK %.12f SI %.12f\n",
                                si_cassette.K_indices[i], Hdiag[i], h_si);
        }
        constexpr double h = 1e-7;
        studio::FONSnapshot work = fons;
        for (int v = 0; v < n_var; ++v) {
            const studio::grad::FonVarIndex::Dof& x = index.var[v];
            auto& cell = work.layers[x.gen][x.g];
            cell.n[x.comp] += h;
            cell.n[x.width - 1] -= h;
            const si::ConfigWeights wp = si::config_weights(si_cassette, work, E_L, nullptr, &cp);
            cell.n[x.comp] -= 2.0 * h;
            cell.n[x.width - 1] += 2.0 * h;
            const si::ConfigWeights wm = si::config_weights(si_cassette, work, E_L, nullptr, &cp);
            cell.n[x.comp] += h;
            cell.n[x.width - 1] -= h;
            for (int i = 0; i < n; ++i) {
                const double fd = (wp.Hdiag[i] - wm.Hdiag[i]) / (2.0 * h);
                const double an = dHdiag[static_cast<size_t>(i) * n_var + v];
                if (std::abs(fd - an) > 1e-5 * std::max(1.0, std::abs(an)))
                    outfile->Printf("  [GRAD-Y] dH_KK/dn check: K %d var (gen %d, g %d) analytic "
                                    "%.8e  FD %.8e\n",
                                    si_cassette.K_indices[i], x.gen, x.g, an, fd);
                const double fd_s = (wp.S[i] - wm.S[i]) / (2.0 * h);
                const double an_s = dSdiag[static_cast<size_t>(i) * n_var + v];
                if (std::abs(fd_s - an_s) > 1e-5 * std::max(1.0, std::abs(an_s)))
                    outfile->Printf("  [GRAD-Y] dS_KK/dn check: K %d var (gen %d, g %d) analytic "
                                    "%.8e  FD %.8e\n",
                                    si_cassette.K_indices[i], x.gen, x.g, an_s, fd_s);
            }
        }
        outfile->Printf("  [GRAD-Y] checks done: cassette sector %d, %d configs, %d variables\n",
                        s_c, n, n_var);
    }

    // Y[t * n_var + v]: the flat Y of targets t < n_y, target-major; YS the dES channel alone of every target
    // (dS_rows).
    std::vector<double> Y(static_cast<size_t>(n_y) * n_var, 0.0);
    std::vector<double> YS(dS_rows ? static_cast<size_t>(nT) * n_var : 0, 0.0);
    const size_t y_stride = static_cast<size_t>(n_var);

    // Rank-deficient S (retained pencil (H, S) on the eigenvectors s_k > overlap_sigma, P = S S^+): the
    // implicit slot (cb, c) of every target t < n_y without an explicit rd adds F_RD . dS/dn over the bilinears
    // (H c, cb), (H cb, c) (RdFactors): for a state target 2 r^T T(dS/dn) c, r = (I - P) H c, the eigenvalue
    // derivative on the retained pencil; for a transition column (a_I, a_J) the term
    // r_J^T T(dS/dn) a_I + r_I^T T(dS/dn) a_J of a_I^T S da_J (E_J - E_I). dS/dn is the only S-derivative
    // channel (S depends on FONs alone). A state target (cb = c) takes the single bilinear (2 H c, c).
    // Nothing to add when S has full rank or no block of size > 1.
    std::vector<RdFactors> rd_own;
    if (sir.s_rank < n && !sir.s_evals.empty()) {
        std::vector<int> imp;
        for (int t = 0; t < n_y; ++t)
            if (!rd_explicit[t]) imp.push_back(t);
        if (!imp.empty()) {
            // H x over the distinct rows among c, cb of the implicit targets (deck targets may hold copies).
            const size_t row_bytes = static_cast<size_t>(n) * sizeof(double);
            std::vector<const double*> uniq;
            auto slot_of = [&](const double* x) {
                for (size_t u = 0; u < uniq.size(); ++u)
                    if (uniq[u] == x || std::memcmp(uniq[u], x, row_bytes) == 0) return static_cast<int>(u);
                uniq.push_back(x);
                return static_cast<int>(uniq.size()) - 1;
            };
            // Bilinears over the columns u of V (x-side H V, z-side V): (2 H c, c) or (H c, cb), (H cb, c).
            std::vector<RdBilinear> bil;
            std::vector<int> ends(imp.size());
            for (size_t a = 0; a < imp.size(); ++a) {
                const int t = imp[a];
                const int uc = slot_of(c[t]), ub = slot_of(cb[t]);
                if (uc == ub) {
                    bil.push_back({uc, 2.0, uc});
                } else {
                    bil.push_back({uc, 1.0, ub});
                    bil.push_back({ub, 1.0, uc});
                }
                ends[a] = static_cast<int>(bil.size());
            }
            const int m = static_cast<int>(uniq.size());
            std::vector<double> V(static_cast<size_t>(n) * m), HV(V.size());
            for (int i = 0; i < n; ++i)
                for (int u = 0; u < m; ++u) V[static_cast<size_t>(i) * m + u] = uniq[u][i];
            SIHamiltonian::ScatterBuffers work;
            H_si.multiply(m, m, V.data(), HV.data(), work);
            rd_own = rd_factors(sir, m, HV.data(), m, V.data(), bil, ends);
            for (size_t a = 0; a < imp.size(); ++a)
                if (rd_own[a].layout) rd_y[imp[a]] = &rd_own[a];
        }
    }

    // The distinct layouts of the targets' rank-deficient factors; in_rd[i]: row i lies in a truncated block of one
    // of them (a row outside every truncated block reads none).
    std::vector<const RdLayout*> rd_layouts;
    for (int t = 0; t < nT; ++t)
        for (const RdFactors* f : {rd_y[t], rd_s[t]})
            if (f && std::find(rd_layouts.begin(), rd_layouts.end(), f->layout.get()) == rd_layouts.end())
                rd_layouts.push_back(f->layout.get());
    std::vector<uint8_t> in_rd(static_cast<size_t>(n), 0);
    for (const RdLayout* lay : rd_layouts)
        for (int i = 0; i < n; ++i) in_rd[i] = in_rd[i] || lay->pos[i] >= 0;
    // Dense targets (a bra/ket row) and rd-only targets (zero bra/ket, explicit rd): the latter add nothing outside
    // the truncated rows. *_y: the targets t < n_y of each kind.
    std::vector<int> t_dense, t_rdonly, t_dense_y, t_rdonly_y;
    for (int t = 0; t < nT; ++t) {
        const bool rdonly = !zero_row.empty() && c[t] == zero_row.data();
        (rdonly ? t_rdonly : t_dense).push_back(t);
        if (t < n_y) (rdonly ? t_rdonly_y : t_dense_y).push_back(t);
    }

    // Rows i split across threads: the diagonal of row i,
    //   Y_v += w_KK (dH_KK/dn_v - E_m dS_KK/dn_v) + F_KK dS_KK/dn_v,  YS_v += (w_KK + F_KK of an explicit rd) dS_KK/dn_v,
    // w_KK = b_K c_K (b = c for a state target), F the target's rank-deficient factor; the intra-family pairs of
    // row i at the caches of its reader: every variable's dH and dS of the pair at once, the damping chain per
    // variable from the diagonal derivatives, every target's weights on the same derivatives; the damping chain
    // of the cross-family slots of row i, H_ij l (de_i - de_j) at the stored H_ij = D_ij B_ij. A pair reaches the
    // variables its H/S terms read and, when damped, those its two diagonals respond to; every other variable's
    // contribution is an exact zero. Each thread sums into its own Y, folded after the region. The FON channel
    // of B_ij itself (Ut) follows the row pass.
    const studio::FamilyBlocks& fb = si_cassette.family_blocks();
    const auto& S_si = sir.overlap;
    // Target weights of the SI-matrix element (i, j): w on dH, rdy on dS (Y), ws on dS (YS); sw: composite scratch.
    // all_targets false: only t_dense, and t_rdonly when has_rd (the targets an intra-family pair adds to).
    auto pair_weights = [&](int i, int j, bool has_ds, bool has_rd, double* w, double* rdy, double* ws, double* sw,
                            bool all_targets) {
        if (composite)
            SlotRows::pair_all(slot_rows[0].u, slot_h_all.data(), has_ds ? slot_v_all.data() : nullptr, nT,
                               slot_rows[0].ns, i, j, w, sw);
        auto target = [&](int t) {
            if (composite) {
                rdy[t] = (has_rd && rd_y[t] ? rd_y[t]->pair(i, j) : 0.0) + (has_ds ? sw[t] : 0.0);
            } else {
                w[t] = cb[t][i] * c[t][j] + cb[t][j] * c[t][i];
                rdy[t] = has_rd && rd_y[t] ? rd_y[t]->pair(i, j) : 0.0;
            }
            if (dS_rows)
                ws[t] = has_rd && rd_s[t] ? w[t] + (rd_s[t] == rd_y[t] ? rdy[t] : rd_s[t]->pair(i, j)) : w[t];
        };
        if (all_targets) {
            for (int t = 0; t < nT; ++t) target(t);
            return;
        }
        for (int t : t_dense) target(t);
        if (has_rd)
            for (int t : t_rdonly) target(t);
    };
#pragma omp parallel
    {
        studio::grad::FonDerivAcc dH(n_var);
        studio::grad::FonDerivAcc dS(n_var);
        studio::PairRowCursor cur(cat, studio::PairRowCursor::kValues);
        std::vector<int> pair_vars;
        std::vector<int> pair_seen(static_cast<size_t>(n_var), 0);
        int pair_stamp = 0;
        // Appends to pair_vars the variables of vars not yet seen at the current pair_stamp.
        auto collect = [&](const std::vector<int>& vars) {
            for (int v : vars) {
                if (pair_seen[v] == pair_stamp) continue;
                pair_seen[v] = pair_stamp;
                pair_vars.push_back(v);
            }
        };
        std::vector<double> Y_t(Y.size(), 0.0);
        std::vector<double> YS_t(YS.size(), 0.0);
        std::vector<double> w_ij(static_cast<size_t>(nT), 0.0);
        std::vector<double> rdy_ij(static_cast<size_t>(nT), 0.0);
        std::vector<double> ws_ij(static_cast<size_t>(nT), 0.0);
        std::vector<double> sw_ij(static_cast<size_t>(nT), 0.0);
#pragma omp for schedule(dynamic, 8) nowait
        for (int i = 0; i < n; ++i) {
            const bool row_rd = in_rd[i];
            {
                const double* dHd = dHdiag.data() + static_cast<size_t>(i) * n_var;
                const double* dSd = dSdiag.data() + static_cast<size_t>(i) * n_var;
                auto diag_of = [&](int t) {
                    const SlotRows& st = slot_rows[t];
                    const double w_ii = st.ns > 0 ? SlotRows::diag(st.u, st.h, st.ns, i) : cb[t][i] * c[t][i];
                    double fy_ii = row_rd && rd_y[t] ? rd_y[t]->diag(i) : 0.0;
                    if (st.ns > 0) fy_ii += SlotRows::diag(st.u, st.v, st.ns, i);
                    if (t < n_y) {
                        const double s_ii = -E_m[t] * w_ii + fy_ii;
                        double* Yt = Y_t.data() + static_cast<size_t>(t) * y_stride;
                        for (int v = 0; v < n_var; ++v) Yt[v] += w_ii * dHd[v] + s_ii * dSd[v];
                    }
                    if (dS_rows) {
                        const double ws_ii =
                            row_rd && rd_s[t] ? w_ii + (rd_s[t] == rd_y[t] ? fy_ii : rd_s[t]->diag(i)) : w_ii;
                        double* YSt = YS_t.data() + static_cast<size_t>(t) * y_stride;
                        for (int v = 0; v < n_var; ++v) YSt[v] += ws_ii * dSd[v];
                    }
                };
                for (int t : t_dense) diag_of(t);
                if (row_rd)
                    for (int t : t_rdonly) diag_of(t);
            }
            const int K_i = si_cassette.K_indices[i];
            size_t k_intra = 0;
            cur.seek_row(K_i);
            while (cur.next()) {
                const int j = si_cassette.local_index(cur.key_j());
                if (j < 0 || fb.fam[j] != fb.fam[i]) continue;
                const size_t slot = fb.row_ptr[i] + k_intra++;
                const studio::coupling::PairValues& win = cur.values();
                dEH(K_i, win, dH);
                dES(K_i, win, dS);
                // Rank-deficient factors F_ij + F_ji, read only on pairs that carry dS (inside one overlap block)
                // of a row in a truncated block; the S factor of a composite target on every pair that carries dS.
                const bool has_ds = !dS.touched.empty();
                const bool has_rd = row_rd && has_ds;
                pair_weights(i, j, has_ds, has_rd, w_ij.data(), rdy_ij.data(), ws_ij.data(), sw_ij.data(), false);
                const bool damped = damping_live && cur.shape().damped;
                ++pair_stamp;
                pair_vars.clear();
                collect(dH.touched);
                collect(dS.touched);
                // Damping chain d(D H)/dn = D dH + H dD with dD = l D dE', l = b50_log_derivative(dE),
                // dE = e_i - e_j, e = H_KK / S_KK, de/dn = (dH_KK - e dS_KK) / S_KK: the
                // damped element D H is the stored H_ij, so H dD = H_ij l dE'.
                double HD = 0.0, dE = 0.0, D = 1.0;
                const double* de_i = damped ? de_cfg.data() + static_cast<size_t>(i) * n_var : nullptr;
                const double* de_j = damped ? de_cfg.data() + static_cast<size_t>(j) * n_var : nullptr;
                if (damped) {
                    collect(diag_vars[i]);
                    collect(diag_vars[j]);
                    HD = H_si.val[slot];
                    dE = H_si.e_cfg[i] - H_si.e_cfg[j];
                    D = si::b50_factor(dE);
                }
                for (int v : pair_vars) {
                    double dH_v = dH.out[v];
                    if (damped)
                        dH_v = D * dH_v + HD * (si::b50_log_derivative(dE) * (de_i[v] - de_j[v]));
                    const double dS_v = dS.out[v];
                    auto add_y = [&](int t) {
                        Y_t[static_cast<size_t>(t) * y_stride + v] +=
                            w_ij[t] * (dH_v - E_m[t] * dS_v) + rdy_ij[t] * dS_v;
                    };
                    for (int t : t_dense_y) add_y(t);
                    if (has_rd)
                        for (int t : t_rdonly_y) add_y(t);
                    if (dS_rows) {
                        for (int t : t_dense) YS_t[static_cast<size_t>(t) * y_stride + v] += ws_ij[t] * dS_v;
                        if (has_rd)
                            for (int t : t_rdonly) YS_t[static_cast<size_t>(t) * y_stride + v] += ws_ij[t] * dS_v;
                    }
                }
                dH.clear();
                dS.clear();
            }
            if (!damping_live) continue;
            fb.for_cross_slots(i, [&](size_t k) { return fb.blk_damped[k] != 0; }, [&](int j, size_t slot, size_t) {
                const double dE = H_si.e_cfg[i] - H_si.e_cfg[j];
                const double chain = H_si.val[slot] * si::b50_log_derivative(dE);
                const bool has_rd = row_rd && S_si.block_of[i] == S_si.block_of[j];
                pair_weights(i, j, false, has_rd, w_ij.data(), rdy_ij.data(), ws_ij.data(), sw_ij.data(), true);
                const double* de_i = de_cfg.data() + static_cast<size_t>(i) * n_var;
                const double* de_j = de_cfg.data() + static_cast<size_t>(j) * n_var;
                ++pair_stamp;
                pair_vars.clear();
                collect(diag_vars[i]);
                collect(diag_vars[j]);
                for (int v : pair_vars) {
                    const double dH_v = chain * (de_i[v] - de_j[v]);
                    for (int t = 0; t < n_y; ++t) Y_t[static_cast<size_t>(t) * y_stride + v] += w_ij[t] * dH_v;
                }
            });
        }
#pragma omp critical
        {
            C_DAXPY(Y.size(), 1.0, Y_t.data(), 1, Y.data(), 1);
            if (dS_rows) C_DAXPY(YS.size(), 1.0, YS_t.data(), 1, YS.data(), 1);
        }
    }

    // FON channel of the cross-family elements: H_ij = D_ij B_ij, B = Ut_p A Ut_q^T, S_ij = (Ut_p A_S Ut_q^T)_ij
    // with A, A_S = H(n_ref), S(n_ref) constant; per family p over its coupled blocks (p, q), channels ch
    // (Y of t < n_y: Mh = w o D, Ms = rdy - E_m w; YS of t: Mh = 0, Ms = ws):
    //   G_p^ch = sum_q Mh Ut_q A_pq^T + Ms Ut_q A_S,pq^T   (p_size(p) x x_size(p)),
    //   Y_v += <dUt_p/dv, G_p^ch>  for v a free occupation of a closed unit of p.
    {
        const int nf = fb.n_family();
        const studio::GeminalTemplate* T = si_cassette.geminal_templates();
        const std::vector<std::vector<double>> Ut = si::family_rotations(fb, fons, T);
        std::vector<std::vector<std::pair<int, size_t>>> adj(static_cast<size_t>(nf));
        for (int p = 0; p < nf; ++p)
            for (size_t k = fb.blk_off[p]; k < fb.blk_off[p + 1]; ++k) {
                adj[p].emplace_back(fb.blk_q[k], k);
                adj[fb.blk_q[k]].emplace_back(p, k);
            }
        const int n_ch = n_y + (dS_rows ? nT : 0);
#pragma omp parallel
        {
            std::vector<double> Y_t(Y.size(), 0.0), YS_t(YS.size(), 0.0);
            std::vector<double> w(static_cast<size_t>(nT)), rdy(w.size()), ws(w.size()), sw(w.size());
            std::vector<double> G, MH, MS, TH, TS;
#pragma omp for schedule(dynamic, 1) nowait
            for (int p = 0; p < nf; ++p) {
                if (fb.unit_off[p] == fb.unit_off[p + 1]) continue;
                const int mpp = fb.p_size(p), mxp = fb.x_size(p);
                const size_t gsz = static_cast<size_t>(mpp) * mxp;
                G.assign(static_cast<size_t>(n_ch) * gsz, 0.0);
                for (const std::pair<int, size_t>& qk : adj[p]) {
                    const int q = qk.first;
                    const size_t k = qk.second;
                    const int mpq = fb.p_size(q), mxq = fb.x_size(q);
                    const bool with_s = fb.blk_overlap[k] != 0;
                    const bool damp = damping_live && fb.blk_damped[k] != 0;
                    // TH = Ut_q A_pq^T (mpq x mxp); A_pq is the stored block (p < q) or its transpose.
                    auto ut_a = [&](const double* A, std::vector<double>& out) {
                        out.resize(static_cast<size_t>(mpq) * mxp);
                        C_DGEMM('N', p < q ? 'T' : 'N', mpq, mxp, mxq, 1.0, const_cast<double*>(Ut[q].data()), mxq,
                                const_cast<double*>(A), p < q ? mxq : mxp, 0.0, out.data(), mxp);
                    };
                    ut_a(H_si.ref_H.data() + fb.blk_ref[k], TH);
                    if (with_s) ut_a(H_si.ref_S.data() + fb.blk_ref[k], TS);
                    const size_t msz = static_cast<size_t>(mpp) * mpq;
                    MH.assign(static_cast<size_t>(n_ch) * msz, 0.0);
                    MS.assign(MH.size(), 0.0);
                    for (int ib = 0; ib < mpp; ++ib) {
                        const int i = fb.p_mem[fb.p_off[p] + ib];
                        const bool row_rd = in_rd[i];
                        for (int jb = 0; jb < mpq; ++jb) {
                            const int j = fb.p_mem[fb.p_off[q] + jb];
                            const bool has_ds = with_s && S_si.block_of[i] == S_si.block_of[j];
                            pair_weights(i, j, has_ds, row_rd && has_ds, w.data(), rdy.data(), ws.data(), sw.data(),
                                         true);
                            const double D = damp ? si::b50_factor(H_si.e_cfg[i] - H_si.e_cfg[j]) : 1.0;
                            const size_t e = static_cast<size_t>(ib) * mpq + jb;
                            for (int t = 0; t < n_y; ++t) {
                                MH[t * msz + e] = w[t] * D;
                                MS[t * msz + e] = rdy[t] - E_m[t] * w[t];
                            }
                            for (int t = 0; t < n_ch - n_y; ++t) MS[(n_y + t) * msz + e] = ws[t];
                        }
                    }
                    for (int ch = 0; ch < n_ch; ++ch) {
                        double* Gc = G.data() + ch * gsz;
                        C_DGEMM('N', 'N', mpp, mxp, mpq, 1.0, MH.data() + ch * msz, mpq, TH.data(), mxp, 1.0, Gc, mxp);
                        if (with_s)
                            C_DGEMM('N', 'N', mpp, mxp, mpq, 1.0, MS.data() + ch * msz, mpq, TS.data(), mxp, 1.0, Gc,
                                    mxp);
                    }
                }
                fb.for_unit_vars(p, fons, index, [&](int ku, int comp, int v) {
                    const std::vector<double> dUt = fb.rotation_t_deriv(p, ku, comp, fons, T);
                    for (int ch = 0; ch < n_ch; ++ch) {
                        const double g = C_DDOT(gsz, dUt.data(), 1, G.data() + ch * gsz, 1);
                        if (ch < n_y)
                            Y_t[static_cast<size_t>(ch) * y_stride + v] += g;
                        else
                            YS_t[static_cast<size_t>(ch - n_y) * y_stride + v] += g;
                    }
                });
            }
#pragma omp critical
            {
                C_DAXPY(Y.size(), 1.0, Y_t.data(), 1, Y.data(), 1);
                if (dS_rows) C_DAXPY(YS.size(), 1.0, YS_t.data(), 1, YS.data(), 1);
            }
        }
    }

    // Dressing, FON channel of its amplitudes C[K, d] = coeff prod(factor window w) at the cassette's snapshot:
    //   Y_v += sum_(w, r) Omega_wr d(prod window w at reader r)/dn_v,
    //   Omega_wr = sum_{entries (K_i, d) of window w, K_i read by r} coeff (cb_i r_d + c_i rb_d)
    // (response columns 2t ket, 2t + 1 bra; reader r = the symbol snapshot or a non-primary family, ReaderCaches);
    // Spectral: coeff sum_n a_n,i rt^t[d, n] (a_n the slot rows u).
    if (dress != nullptr && dress->n_q > 0 && n_y > 0) {
        if (dress->nT != nT)
            throw PSIEXCEPTION("REKS cpreks::assemble_Y: the dressing response covers another target list.");
        const studio::CatalogFile& file = si_cassette.sector_catalog().file();
        const studio::coupling::CouplingPools cpd = file.dress_coupling_pools();
        const studio::ForPool ce = file.dress_c_entry();
        const int64_t* crp = file.dress_c_row_ptr();
        const int64_t n_win = file.hdr.n_dress_factor_window;
        const int n_dfac = static_cast<int>(file.hdr.n_dress_factor);
        const int nv = dress->spectral ? nT * dress->kw : 2 * nT;
        const int kw = dress->kw;
        const int n_rd = static_cast<int>(rc.root.size()) + 1;
        const int64_t n_wr = n_win * n_rd;
        std::vector<double> omega(static_cast<size_t>(n_wr) * n_y, 0.0);
        // Rows split across threads, each summing into its own omega part and window marks; the parts are summed in
        // thread order (reduce_parts), the used windows taken ascending.
        int n_thr = 1;
#ifdef _OPENMP
        n_thr = omp_get_max_threads();
#endif
        std::vector<std::vector<double>> omega_part(n_thr);
        std::vector<std::vector<char>> used_part(n_thr);
#pragma omp parallel num_threads(n_thr)
        {
            int tid = 0;
#ifdef _OPENMP
            tid = omp_get_thread_num();
#endif
            std::vector<double>& omega_t = omega_part[tid];
            std::vector<char>& used_t = used_part[tid];
            omega_t.assign(omega.size(), 0.0);
            used_t.assign(static_cast<size_t>(n_wr), 0);
#pragma omp for schedule(dynamic, 16) nowait
            for (int i = 0; i < n; ++i) {
                const int64_t K = si_cassette.K_indices[i] - file.k_shift;
                const int64_t r = rc.entry(si_cassette.K_indices[i]) + 1;
                for (int64_t e = crp[K]; e < crp[K + 1]; ++e) {
                    const double coeff = cpd.coeff_palette[ce.at(e, 1)].coeff;
                    const int64_t w = ce.at(e, 2) * n_rd + r;
                    double* om = omega_t.data() + static_cast<size_t>(w) * n_y;
                    if (dress->spectral) {
                        const double* rt = dress->rt.data() + static_cast<size_t>(ce.at(e, 0)) * nv;
                        for (int t = 0; t < n_y; ++t) {
                            const double* a = slot_rows[t].u + static_cast<size_t>(i) * kw;
                            const double* r = rt + static_cast<size_t>(t) * kw;
                            double s = 0.0;
#pragma omp simd reduction(+ : s)
                            for (int m = 0; m < kw; ++m) s += a[m] * r[m];
                            om[t] += coeff * s;
                        }
                    } else {
                        const double* rd = dress->r.data() + static_cast<size_t>(ce.at(e, 0)) * nv;
                        for (int t = 0; t < n_y; ++t)
                            om[t] += coeff * (cb[t][i] * rd[2 * t] + c[t][i] * rd[2 * t + 1]);
                    }
                    used_t[w] = 1;
                }
            }
        }
        reduce_parts(omega, omega_part);
        std::vector<int64_t> used;
        for (int64_t wr = 0; wr < n_wr; ++wr)
            for (const std::vector<char>& u : used_part)
                if (!u.empty() && u[wr]) {
                    used.push_back(wr);
                    break;
                }
        std::vector<std::vector<char>>().swap(used_part);
        const studio::grad::ReaderCaches rcd = studio::grad::make_reader_caches(si_cassette, cpd, n_dfac, fons, &index);
#pragma omp parallel
        {
            studio::grad::FonDerivAcc acc(n_var);
            std::vector<double> Y_t(static_cast<size_t>(n_y) * n_var, 0.0);
#pragma omp for schedule(dynamic, 16) nowait
            for (size_t k = 0; k < used.size(); ++k) {
                const int64_t w = used[k] / n_rd;
                const int r = static_cast<int>(used[k] % n_rd);
                const int64_t lo = cpd.factor_window[w];
                const double* om = omega.data() + static_cast<size_t>(used[k]) * n_y;
                studio::grad::grad_fon_product_deriv_terms(
                    cpd.factor_ref, lo, static_cast<int>(cpd.factor_window[w + 1] - lo), rcd.fac_at(r - 1),
                    rcd.dfac_at(r - 1), acc, [&](int v, double dv) {
                        for (int t = 0; t < n_y; ++t) Y_t[static_cast<size_t>(t) * y_stride + v] += om[t] * dv;
                    });
            }
#pragma omp critical
            C_DAXPY(Y_t.size(), 1.0, Y_t.data(), 1, Y.data(), 1);
        }
    }

    const size_t n_flat = static_cast<size_t>(fsys.n_sa() + fsys.n_relax());
    if (dS_rows) dS_rows->assign(static_cast<size_t>(nT), std::vector<double>(n_flat, 0.0));
    for (int t = 0; t < nT; ++t) {
        Ys[t].assign(n_flat, 0.0);
        if (t < n_y)
            for (int v = 0; v < n_var; ++v) Ys[t][to_flat[v]] = Y[static_cast<size_t>(t) * y_stride + v];
        if (dS_rows)
            for (int v = 0; v < n_var; ++v) (*dS_rows)[t][to_flat[v]] = YS[static_cast<size_t>(t) * y_stride + v];
    }
    return Ys;
}

std::vector<double> solve_relax_multipliers(const FonSystem& fsys,
                                            const std::vector<double>& Y) {
    const int n_rx = fsys.n_relax();
    if (n_rx == 0) return {};
    // J^T y1 = -Y[relax]; J row-major, C_DGESV solves column-major == J^T
    // row-major, so pass J unchanged. On the sum facets F of fsys.relax_facets:
    //   (P J^T P + u u^T) y1 = -P Y[relax],  u = 1_F / sqrt(|F|),  P = I - u u^T.
    std::vector<double> A = fsys.J;
    std::vector<double> y1(static_cast<size_t>(n_rx), 0.0);
    for (int r = 0; r < n_rx; ++r) y1[r] = -Y[fsys.n_sa() + r];
    for (const std::vector<int>& F : fsys.relax_facets) restrict_to_sum_facet(y1, A, n_rx, F);
    std::vector<int> ipiv(static_cast<size_t>(n_rx), 0);
    const int info = C_DGESV(n_rx, 1, A.data(), n_rx, ipiv.data(), y1.data(), n_rx);
    if (info != 0) {
        throw PSIEXCEPTION(
            "REKS cpreks::solve_relax_multipliers: relax Jacobian solve failed "
            "(C_DGESV info = " + std::to_string(info) + ").");
    }
    return y1;
}

std::vector<double> relax_sa_rows(const FonSystem& fsys, const std::vector<studio::Cassette>& relax_pools,
                                  const studio::Reel& reel) {
    const int n_sa = fsys.n_sa();
    const int n_rx = fsys.n_relax();
    std::vector<double> dG_sa(static_cast<size_t>(n_rx) * n_sa, 0.0);
    std::vector<int> to_flat;
    std::vector<double> dC_u, d2C_u, d2Cm_u;
    for (int s = 0; s < static_cast<int>(relax_pools.size()); ++s) {
        const studio::Cassette& pool = relax_pools[s];
        if (pool.K_indices.empty()) continue;
        const studio::grad::FonVarIndex sa_index = sector_index(fsys.sa, s, pool.geminal_widths, reel.fon_state[s], 0, to_flat);
        const size_t n_micro_u = static_cast<size_t>(pool.n_catalog_microstates());
        dC_u.assign(n_micro_u, 0.0);
        d2C_u.assign(n_micro_u, 0.0);
        d2Cm_u.assign(n_micro_u, 0.0);
        for (int rr = 0; rr < n_rx; ++rr) {
            if (fsys.relax[rr].s != s) continue;
            relax_jacobian_row(pool, fsys.relax_primary[rr], fsys.relax[rr], sa_index, to_flat, reel.fon_state[s],
                               reel.E_L, dC_u, d2C_u, d2Cm_u, dG_sa.data() + static_cast<size_t>(rr) * n_sa);
        }
    }
    return dG_sa;
}

DressE0 dress_e0_terms(const FonSystem& fsys, const studio::Cassette& sa_cassette, int K_pps,
                       const studio::Reel& reel) {
    DressE0 out;
    const studio::FONSnapshot& fons = reel.fon_state[sa_cassette.sector()];
    const size_t n_cat = static_cast<size_t>(sa_cassette.n_catalog_microstates());
    std::vector<double> C_K(n_cat, 0.0);
    sa_cassette.compute_C_L(K_pps, fons, C_K);
    for (int L : sa_cassette.config_microstate_writes(K_pps)) {
        out.L.push_back(L);
        out.C.push_back(C_K[L]);
    }
    std::vector<int> to_flat;
    const studio::grad::FonVarIndex index =
        sector_index(fsys.sa, sa_cassette.sector(), sa_cassette.geminal_widths, fons, 0, to_flat);
    std::vector<double> dE(static_cast<size_t>(index.n_var()), 0.0), dC(n_cat, 0.0), d2C(n_cat, 0.0);
    studio::grad::diag_dH_all(sa_cassette, K_pps, fons, reel.E_L, index, dC, d2C, dE.data());
    out.dE.assign(static_cast<size_t>(fsys.n_sa() + fsys.n_relax()), 0.0);
    for (size_t v = 0; v < to_flat.size(); ++v) out.dE[to_flat[v]] = dE[v];
    return out;
}

std::vector<FonRhs> assemble_fon_rhs(const studio::grad::GradDeck& deck,
                                     const FonSystem& fsys,
                                     const std::vector<studio::Cassette>& si_cassettes,
                                     const std::vector<reks::SIResult>& si_results,
                                     const studio::Cassette& sa_cassette,
                                     const std::vector<double>& dG_sa,
                                     const studio::Reel& reel,
                                     const ActiveEriTiles& active_eri,
                                     double hf_exchange_fraction,
                                     const std::vector<std::vector<double>>& pair_Y,
                                     const std::vector<const DressResponse*>* dress,
                                     const DressE0* e0) {
    if (si_results.size() != si_cassettes.size())
        throw PSIEXCEPTION("REKS cpreks::assemble_fon_rhs: one SI result per SI cassette.");

    std::vector<FonRhs> rhs(deck.targets.size());
    // The pair derivatives are the cassette's: one assembly per cassette over
    // all of its targets.
    std::vector<std::vector<int>> targets_of(si_cassettes.size());
    for (size_t t = 0; t < deck.targets.size(); ++t)
        targets_of[deck.targets[t].cassette].push_back(static_cast<int>(t));
    for (size_t ce = 0; ce < si_cassettes.size(); ++ce) {
        if (targets_of[ce].empty()) continue;
        const DressResponse* dr = dress != nullptr ? (*dress)[ce] : nullptr;
        std::vector<std::vector<double>> Ys = assemble_Y(
            deck, targets_of[ce], fsys, si_cassettes[ce], sa_cassette, si_results[ce],
            reel.fon_state, reel.E_L, reel.fock_act_row, reel.fock_act, active_eri,
            hf_exchange_fraction, static_cast<int>(targets_of[ce].size()), nullptr, dr);
        for (size_t k = 0; k < targets_of[ce].size(); ++k) {
            rhs[targets_of[ce][k]].Y = std::move(Ys[k]);
            // Dressing, E0 = E_PPS (Scalar source): e_t dE_PPS/dn.
            if (dr != nullptr && e0 != nullptr && dr->n_q > 0 && !dr->spectral)
                C_DAXPY(e0->dE.size(), dr->e[k], e0->dE.data(), 1,
                        rhs[targets_of[ce][k]].Y.data(), 1);
        }
    }
    // NAC pair columns are the last pair_Y.size() targets: Y_pair[p] += pair_Y[p].
    const size_t pair0 = rhs.size() - pair_Y.size();
    for (size_t p = 0; p < pair_Y.size(); ++p)
        C_DAXPY(pair_Y[p].size(), 1.0, pair_Y[p].data(), 1, rhs[pair0 + p].Y.data(), 1);

    const int n_sa = fsys.n_sa();
    const int n_rx = fsys.n_relax();
    // Relax forcing of the SA block: Y[sa] += y1 . dG/dn_sa.
    for (size_t t = 0; t < rhs.size(); ++t) {
        FonRhs& r = rhs[t];
        r.y1 = solve_relax_multipliers(fsys, r.Y);
        if (report::reports(4))
            for (int rr = 0; rr < n_rx; ++rr)
                if (r.Y[n_sa + rr] != 0.0)
                    outfile->Printf("  [GRAD-Y1] column %zu relax (s %d, gen %d, g %d): Y = %.8e  "
                                    "J_rr = %.8e  y1 = %.8e\n",
                                    t, fsys.relax[rr].s, fsys.relax[rr].gen, fsys.relax[rr].g,
                                    r.Y[n_sa + rr],
                                    fsys.J[static_cast<size_t>(rr) * n_rx + rr], r.y1[rr]);
        for (int rr = 0; rr < n_rx; ++rr) {
            if (r.y1[rr] == 0.0) continue;
            const double* row = dG_sa.data() + static_cast<size_t>(rr) * n_sa;
            for (int v = 0; v < n_sa; ++v) r.Y[v] += r.y1[rr] * row[v];
        }
    }
    return rhs;
}

ResidualFonTable residual_fon_table(const studio::Cassette& si_cassette,
                                    const studio::FONSnapshot& fons,
                                    const std::vector<FonVar>& vars) {
    ResidualFonTable table;
    const int n_var = static_cast<int>(vars.size());
    table.n_var = n_var;
    if (n_var == 0) return table;
    si_cassette.prefetch(studio::CatalogFile::Need::weights);
    si_cassette.prefetch(studio::CatalogFile::Need::shared_dets);

    // dS_KK/dn_k of every config over vars; a variable of another run sector is
    // indexed unslotted, so its column stays zero.
    {
        const int s_c = si_cassette.sector();
        studio::grad::FonVarIndex index(si_cassette.geminal_widths, fons);
        for (const FonVar& var : vars) {
            if (var.s == s_c)
                index.add(var.gen, var.g, var.comp);
            else
                index.add_unslotted(var.gen, var.g, var.comp);
        }
        const studio::coupling::CouplingPools cp = si_cassette.coupling_pools();
        const studio::grad::ReaderCaches rc =
            studio::grad::make_reader_caches(si_cassette, cp, si_cassette.n_factor(), fons, &index);
        table.dS_diag = studio::grad::diag_dS_all(si_cassette, cp, rc, n_var);
    }

    const studio::SharedDets dets = si_cassette.shared_dets();
    if (dets.empty()) return table;

    // Holders of determinant D = configs containing D. local_index maps a holder's run
    // config index to its SI position, -1 outside the pool (skipped). Per in-pool
    // holder h: SI position, c_hD, dc_hD/dn_k.
    table.row.push_back(0);
    for (int d = 0; d < dets.n_rows; ++d) {
        const size_t first = table.pos.size();
        for (int64_t hIdx = dets.row_begin(d); hIdx < dets.row_end(d); ++hIdx) {
            const int p = si_cassette.local_index(dets.config(hIdx));
            if (p < 0) continue;
            table.pos.push_back(p);
            table.c.push_back(0.0);
            table.dc.resize(table.dc.size() + n_var);
            double* dc_h = table.dc.data() + table.dc.size() - n_var;
            // A variable of another run sector is no occupation of this cassette's
            // snapshot: dc = 0 (and then w = 0 whatever c is).
            for (int k = 0; k < n_var; ++k) {
                dc_h[k] = 0.0;
                if (vars[k].s != si_cassette.sector()) continue;
                si_cassette.eval_shared_det_coeff_jet(dets.term(hIdx), dets.config(hIdx), fons, vars[k].gen,
                                                      vars[k].g, vars[k].comp, table.c.back(),
                                                      dc_h[k]);
            }
        }
        // Fewer than two in-pool holders: no pair, row dropped.
        if (table.pos.size() - first < 2) {
            table.pos.resize(first);
            table.c.resize(first);
            table.dc.resize(first * n_var);
            continue;
        }
        table.row.push_back(static_cast<int64_t>(table.pos.size()));
    }
    return table;
}

std::vector<double> residual_fon_weight(const ResidualFonTable& table,
                                        const reks::SIResult& sir, int I, int J) {
    const int n_si = sir.n_states;                 // coeffs row stride
    const int n_var = table.n_var;
    std::vector<double> w(static_cast<size_t>(n_var), 0.0);
    std::vector<double> u(static_cast<size_t>(n_var));
    const double* a_I = sir.coeffs.data() + static_cast<size_t>(I) * n_si;
    const double* a_J = sir.coeffs.data() + static_cast<size_t>(J) * n_si;
    for (size_t d = 0; d + 1 < table.row.size(); ++d) {
        double t = 0.0;                            // sum_h a_hI c_hD
        std::fill(u.begin(), u.end(), 0.0);        // sum_h a_hJ dc_hD/dn_k
        for (int64_t h = table.row[d]; h < table.row[d + 1]; ++h) {
            const double aI = a_I[table.pos[h]];
            const double aJ = a_J[table.pos[h]];
            const double* dc_h = table.dc.data() + h * n_var;
            const double aIc = aI * table.c[h];
            const double diag = aIc * aJ;
            t += aIc;
            for (int k = 0; k < n_var; ++k) {
                u[k] += aJ * dc_h[k];
                w[k] -= diag * dc_h[k];
            }
        }
        for (int k = 0; k < n_var; ++k) w[k] += t * u[k];
    }
    // Same-holder terms over every determinant of K: sum_D c_KD dc_KD/dn_k = 1/2 dS_KK/dn_k.
    if (!table.dS_diag.empty()) {
        if (table.dS_diag.size() != static_cast<size_t>(n_si) * n_var)
            throw PSIEXCEPTION("REKS cpreks::residual_fon_weight: the table's dS_KK/dn rows are "
                               "not the SI result's dimension.");
        for (int p = 0; p < n_si; ++p) {
            const double aa = 0.5 * a_I[p] * a_J[p];
            const double* dS_p = table.dS_diag.data() + static_cast<size_t>(p) * n_var;
            for (int k = 0; k < n_var; ++k) w[k] += aa * dS_p[k];
        }
    }
    return w;
}

RotationSpace make_rotation_space(const std::vector<int>& cls) {
    const int nmo = static_cast<int>(cls.size());
    RotationSpace rs;
    rs.index.assign(static_cast<size_t>(nmo) * nmo, -1);
    for (int p = 0; p < nmo; ++p) {
        for (int q = p + 1; q < nmo; ++q) {
            if (cls[p] == cls[q]) continue;
            rs.index[p * nmo + q] = static_cast<int>(rs.pairs.size());
            rs.pairs.push_back({p, q});
        }
    }
    return rs;
}

RotationSpace make_rotation_space(int nmo, int Ncore,
                                  const std::vector<int>& active_mo_indices) {
    std::vector<int> cls(static_cast<size_t>(nmo), 1);  // 0 core, 1 virt, 2 + i active i
    for (int c = 0; c < Ncore; ++c) cls[c] = 0;
    for (size_t i = 0; i < active_mo_indices.size(); ++i) cls[active_mo_indices[i]] = 2 + static_cast<int>(i);
    return make_rotation_space(cls);
}

SharedMatrix rotation_rows(const RotationSpace& rot, const std::vector<double>& v, int n_p, int nmo) {
    auto M = std::make_shared<Matrix>("M", n_p, nmo);
    double** Mp = M->pointer(0);
    for (int t = 0; t < rot.n(); ++t) {
        const auto& [p, q] = rot.pairs[t];
        Mp[p][q] = v[t];
        if (q < n_p) Mp[q][p] = -v[t];
    }
    return M;
}

void add_commutator(const RotationSpace& rot, double scale, const SharedMatrix& Y, const SharedMatrix& Gam,
                    std::vector<double>& out) {
    // Over the window O = [0, n_p) and the virtuals, Y = [[A, B], [-B^T, 0]] and Gam = [[G, H], [-H^T, 0]]:
    //   [Y, Gam]_OO = P^T - P,   P = A G^T + B H^T = Y_O Gam_O^T,
    //   [Y, Gam]_OV = R = A H - G B.
    const int n_p = Y->rowdim();
    const int nmo = Y->coldim();
    const int nv = nmo - n_p;
    double** Yp = Y->pointer(0);
    double** Gp = Gam->pointer(0);
    std::vector<double> P(static_cast<size_t>(n_p) * n_p);
    std::vector<double> R(static_cast<size_t>(n_p) * nv);
    C_DGEMM('N', 'T', n_p, n_p, nmo, 1.0, Yp[0], nmo, Gp[0], nmo, 0.0, P.data(), n_p);
    C_DGEMM('N', 'N', n_p, nv, n_p, 1.0, Yp[0], nmo, Gp[0] + n_p, nmo, 0.0, R.data(), nv);
    C_DGEMM('N', 'N', n_p, nv, n_p, -1.0, Gp[0], nmo, Yp[0] + n_p, nmo, 1.0, R.data(), nv);
    for (int t = 0; t < rot.n(); ++t) {
        const auto& [p, q] = rot.pairs[t];
        out[t] += scale * (q < n_p ? P[static_cast<size_t>(q) * n_p + p] - P[static_cast<size_t>(p) * n_p + q]
                                   : R[static_cast<size_t>(p) * nv + q - n_p]);
    }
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

// Scalar weights of the (L, spin)-weighted Fock sum over the JK cache elements:
//   F = sumV (H + 2 J_core) + sum_i wJ[i] J_act[i]
//     - exchange(core: sumV; active i: wK[i]), per the policy,
// sumV = sum_L (V_a + V_b), wJ[i] = sum_L (V_a + V_b)(n^a_i + n^b_i), wK[i] =
// sum_L (V_a n^a_i + V_b n^b_i). V_a / V_b run over the global L space (catalog +
// extras), read through the SA cassette.
struct PatternWeights {
    double sumV = 0.0;
    std::vector<double> wJ, wK;
};

PatternWeights pattern_weights(const studio::Cassette& sa_cassette, int n_active,
                               const std::vector<double>& V_a, const std::vector<double>& V_b) {
    PatternWeights w;
    w.wJ.assign(static_cast<size_t>(n_active), 0.0);
    w.wK.assign(static_cast<size_t>(n_active), 0.0);
    for (size_t L = 0; L < V_a.size(); ++L) {
        const double va = V_a[L];
        const double vb = V_b[L];
        if (va == 0.0 && vb == 0.0) continue;
        const auto& m = sa_cassette.microstate(static_cast<int>(L));
        w.sumV += va + vb;
        for (int i = 0; i < n_active; ++i) {
            w.wJ[i] += (va + vb) * (m.alpha[i] + m.beta[i]);
            w.wK[i] += va * m.alpha[i] + vb * m.beta[i];
        }
    }
    return w;
}

// Rows [row_lo, row_hi) of the weighted Fock combination of the MO cache elements,
// written to out (row-major, nmo columns, row_lo at out[0]).
void combine(const FockCacheMO& cache, const scf::FockExchangePolicy& pol, int Ncore,
             const PatternWeights& w, int row_lo, int row_hi, double* out) {
    const int nmo = cache.H->colspi()[0];
    const size_t n = static_cast<size_t>(row_hi - row_lo) * nmo;
    const int n_active = static_cast<int>(cache.J_act.size());
    auto row0 = [&](const SharedMatrix& M) { return M->pointer(0)[row_lo]; };
    std::fill(out, out + n, 0.0);
    C_DAXPY(n, w.sumV, row0(cache.H), 1, out, 1);
    if (Ncore > 0 && cache.J_core) C_DAXPY(n, 2.0 * w.sumV, row0(cache.J_core), 1, out, 1);
    for (int i = 0; i < n_active; ++i)
        if (w.wJ[i] != 0.0) C_DAXPY(n, w.wJ[i], row0(cache.J_act[i]), 1, out, 1);
    if (pol.apply_K) {
        if (Ncore > 0 && cache.K_core) C_DAXPY(n, -pol.k_scale * w.sumV, row0(cache.K_core), 1, out, 1);
        for (int i = 0; i < n_active; ++i)
            if (w.wK[i] != 0.0) C_DAXPY(n, -pol.k_scale * w.wK[i], row0(cache.K_act[i]), 1, out, 1);
    }
    if (pol.apply_wK) {
        if (Ncore > 0 && cache.wK_core) C_DAXPY(n, -pol.wk_scale * w.sumV, row0(cache.wK_core), 1, out, 1);
        for (int i = 0; i < n_active; ++i)
            if (w.wK[i] != 0.0) C_DAXPY(n, -pol.wk_scale * w.wK[i], row0(cache.wK_act[i]), 1, out, 1);
    }
}

}  // namespace

// Active-active source m = M_active[ap*N_act + aq] (ap < aq, p, q = active_mo_indices):
// X += m on rotation (p,q); M_value[Ncore+ap][q] -= m/4, M_value[Ncore+aq][p] += m/4.
void add_config_source(XResult& xr, const RotationSpace& rot, int nmo, int Ncore,
                       const std::vector<int>& active_mo_indices, const std::vector<double>& M_active) {
    const int N_act = static_cast<int>(active_mo_indices.size());
    double** Mv = xr.M_value->pointer(0);
    for (int ap = 0; ap < N_act; ++ap) {
        for (int aq = ap + 1; aq < N_act; ++aq) {
            const double m = M_active[static_cast<size_t>(ap) * N_act + aq];
            const int p = active_mo_indices[ap];
            const int q = active_mo_indices[aq];
            add_rot(xr.X, rot, nmo, p, q, m);
            Mv[Ncore + ap][q] -= 0.25 * m;
            Mv[Ncore + aq][p] += 0.25 * m;
        }
    }
}

std::vector<XResult> assemble_X(const studio::grad::GradDeck& deck,
                                const std::vector<int>& target_idx,
                                const RotationSpace& rot,
                                const studio::Cassette& si_cassette,
                                const studio::Cassette& sa_cassette,
                                const reks::SIResult& sir,
                                const studio::Reel& reel,
                                const FockCacheMO& cache,
                                const scf::FockExchangePolicy& pol,
                                int Ncore,
                                const std::vector<int>& active_mo_indices,
                                double hf_exchange_fraction,
                                const DampingChainInput* damping,
                                const DressResponse* dress,
                                const DressE0* e0) {
    const int nD = static_cast<int>(target_idx.size());
    const int n = static_cast<int>(si_cassette.K_indices.size());
    const int n_chain = damping ? si_cassette.n_active_orbitals() : 0;
    const int nT = nD + n_chain;
    const SIHamiltonian& H_si = sir.hamiltonian;
    if (sir.n_states != n || H_si.n != n || !H_si.has_pairs() || H_si.cfg_off.size() != static_cast<size_t>(n) + 1)
        throw PSIEXCEPTION("REKS cpreks::assemble_X: the SI result does not carry the "
                                 "cassette's Hamiltonian at its dimension.");
    // Per target: ket row c and bra row cb (the ket itself for a state target,
    // quadratic form; a_I for a transition column, bilinear form). A pair's
    // term values are the cassette's; the targets differ only in the pair
    // weight cc = cb_i c_j + cb_j c_i, so one pass over the pairs serves all.
    // A composite target weighs a pair by Gamma_H (slot rows u, h) instead.
    std::vector<const double*> c(nD), cb(nD);
    std::vector<SlotRows> slot_rows(nD);
    for (int t = 0; t < nD; ++t) {
        const studio::grad::GradTarget& tg = deck.targets[target_idx[t]];
        if (static_cast<int>(tg.c.size()) != n)
            throw PSIEXCEPTION("REKS cpreks::assemble_X: target coefficient row is not "
                                     "the cassette dimension.");
        c[t] = tg.c.data();
        cb[t] = tg.c_bra.empty() ? c[t] : tg.c_bra.data();
        slot_rows[t] = SlotRows::of(tg, n);
    }
    std::vector<const double*> slot_h_all, slot_v_all;
    const bool composite = SlotRows::shared(slot_rows, nD, slot_h_all, slot_v_all);
    std::vector<XResult> results(nT);
    if (nT == 0) return results;
    si_cassette.prefetch(studio::CatalogFile::Need::pairs);
    si_cassette.prefetch(studio::CatalogFile::Need::couplings);
    const int n_active = si_cassette.n_active_orbitals();
    const int nmo = reel.Ca_fock_transform->colspi()[0];
    const bool damping_live = si::b50_live(hf_exchange_fraction);

    // The cassette's configs read the snapshot of its run sector.
    const auto& fons = reel.fon_state[si_cassette.sector()];
    // The pair windows name microstates in the file's ids: W_L below runs over them, and
    // l_run (null for identity) carries them to run L once per target.
    const int  n_micro = si_cassette.file_n_microstates();
    const int* l_run   = si_cassette.file_l_run();
    auto run_L = [l_run](int l) { return l_run != nullptr ? l_run[l] : l; };

    const CrewRows crew(nmo, Ncore, active_mo_indices);
    for (XResult& res : results) {
        res.X.assign(static_cast<size_t>(rot.n()), 0.0);
        res.M_value = crew.make("M_value");
    }

    // Bind the coupling tables once; the three- and four-orbital selector columns are
    // varint-coded and decoded for the sector.
    const studio::Catalog& cat = cassette_view(si_cassette);
    const studio::coupling::CouplingPools cp = cat.coupling_pools();
    const studio::SelectorPacks packs = studio::decode_selector_packs(cat);
    const double fon_delta = si_cassette.fon_delta();
    // FON factors depend only on the snapshot, not on the config or pair; cache once.
    std::vector<double> fon_cache;
    studio::build_fon_cache(cp.factor, si_cassette.n_factor(), cp.fon_value, cp.fon_value_ref,
                            fons, fon_delta, fon_cache);

    // Dressing: the dress_hq rows [d; q] of the cassette's file are walked like the SI pairs, over the dress pools
    // (cells without FON windows). Cell weight of target t < nD (response columns 2t ket, 2t + 1 bra):
    //   B row d, partner q:       ub_d z_q + u_d zb_q,
    //   H_QQ row n_d + q, q' > q: zb_q z_q' + zb_q' z_q;
    // Spectral (DressResponse::spectral): sum_n Ud[d,n] zt^t[q,n] and sum_m (Z[q,m] Zb^t[q',m] + Z[q',m] Zb^t[q,m]).
    if (dress != nullptr && dress->nT != nD)
        throw PSIEXCEPTION("REKS cpreks::assemble_X: the dressing response covers another target list.");
    const bool dressed = dress != nullptr && dress->n_q > 0 && nD > 0;
    const studio::CatalogFile& file = si_cassette.sector_catalog().file();
    studio::coupling::CouplingPools cp_d;
    studio::SelectorPacks packs_d;
    studio::PairSection sec_d;
    if (dressed) {
        cp_d = file.dress_coupling_pools();
        packs_d = studio::decode_dress_selector_packs(file);
        sec_d = studio::dress_hq_section(file);
    }
    const int nd_dress = dressed ? dress->n_d : 0;
    const int n_dress_rows = dressed ? dress->n_d + dress->n_q : 0;

    // Every accumulator of the pair loop is a small dense table with the target
    // innermost (slot * nT + t): a term's nT weights land in one cache line.
    // Per-microstate weights of the occupation-difference channel: diagonal +
    // off-diagonal E terms + the damping chain's diagonal fold.
    std::vector<double> W_L(static_cast<size_t>(n_micro) * nT, 0.0);
    // Config-diagonal weights, wcfg[i * nT + t]: the diagonal cb_i c_i plus the
    // damping chain of every damped pair the config sits on; each config's
    // C_L(K_i) window is scattered into W_L once with the summed weight.
    std::vector<double> wcfg(static_cast<size_t>(n) * nT, 0.0);
    for (int i = 0; i < n; ++i) {
        for (int t = 0; t < nD; ++t)
            wcfg[static_cast<size_t>(i) * nT + t] =
                slot_rows[t].ns > 0 ? SlotRows::diag(slot_rows[t].u, slot_rows[t].h, slot_rows[t].ns, i)
                                    : cb[t][i] * c[t][i];
        for (int p = 0; p < n_chain; ++p)
            wcfg[static_cast<size_t>(i) * nT + nD + p] = H_si.inv_S[i] * damping->Dr[static_cast<size_t>(i) * n_chain + p];
    }
    // Three- and four-orbital channels: term weights are summed per interned
    // index row, (L, p, q) or (p, q, r, s), and each row's sum reaches the
    // carriers once, after the loop.
    const int n_idx3 = packs.n_threeorb_index;
    const int n_idx4 = packs.n_fourorb_index;
    std::vector<double> w3(static_cast<size_t>(n_idx3) * nT, 0.0);
    std::vector<double> w4(static_cast<size_t>(n_idx4) * nT, 0.0);
    // The same per index row of the dress pools.
    std::vector<double> w3d(static_cast<size_t>(packs_d.n_threeorb_index) * nT, 0.0);
    std::vector<double> w4d(static_cast<size_t>(packs_d.n_fourorb_index) * nT, 0.0);

    // One pass over the catalog pairs of the SI matrix (family basis), family groups split across threads: every channel of a
    // pair is a scalar weight into its accumulator; the pair's term value is formed once and each target's weight
    // scales it. Each thread sums into its own tables, folded after the region.
    const studio::FamilyBlocks& fb = si_cassette.family_blocks();
    const std::vector<std::vector<double>> Ut = si::family_rotations(fb, fons, si_cassette.geminal_templates());
    int n_thr = 1;
#ifdef _OPENMP
    n_thr = omp_get_max_threads();
#endif
    std::vector<std::vector<double>> part_W(n_thr), part_cfg(n_thr), part_3(n_thr), part_4(n_thr), part_3d(n_thr),
        part_4d(n_thr);
#pragma omp parallel num_threads(n_thr)
    {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        studio::PairRowCursor cur(cat, studio::PairRowCursor::kValues);
        std::vector<double> cc(static_cast<size_t>(nT), 0.0);
        std::vector<double>& W_L_t = part_W[tid];
        std::vector<double>& wcfg_t = part_cfg[tid];
        std::vector<double>& w3_t = part_3[tid];
        std::vector<double>& w4_t = part_4[tid];
        W_L_t.assign(W_L.size(), 0.0);
        wcfg_t.assign(wcfg.size(), 0.0);
        w3_t.assign(w3.size(), 0.0);
        w4_t.assign(w4.size(), 0.0);
        // A term of value `val` into row `row` of a target-innermost table, target t scaled by w[t].
        auto scatter = [&](std::vector<double>& tab, int64_t row, const double* w, double val) {
            double* dst = tab.data() + static_cast<size_t>(row) * nT;
            for (int t = 0; t < nT; ++t) dst[t] += w[t] * val;
        };
        // Weights of the SI-matrix element (i, j) into cc: cc_t = cb_i c_j + cb_j c_i (composite: Gamma_H), the polarizer
        // damping chain cc_{nD+p} = 2 c_i c_j l (A_i,p - A_j,p) on a damped element (l = b50_log_derivative(dE),
        // A_i,p = inv_S_i Rd_i,p), 0 otherwise; returns D = b50_factor(e_i - e_j) of a damped element, else 1.
        auto element_weights = [&](int i, int j, bool damped, double* w) {
            if (composite)
                SlotRows::pair_all(slot_rows[0].u, slot_h_all.data(), nullptr, nD, slot_rows[0].ns, i, j, w,
                                   nullptr);
            else
                for (int t = 0; t < nD; ++t) w[t] = cb[t][i] * c[t][j] + cb[t][j] * c[t][i];
            for (int p = 0; p < n_chain; ++p) w[nD + p] = 0.0;
            if (!damped) return 1.0;
            const double dE = H_si.e_cfg[i] - H_si.e_cfg[j];
            if (n_chain > 0) {
                const double cl = 2.0 * damping->c[i] * damping->c[j] * si::b50_log_derivative(dE);
                const double* Ri = damping->Rd + static_cast<size_t>(i) * n_chain;
                const double* Rj = damping->Rd + static_cast<size_t>(j) * n_chain;
                for (int p = 0; p < n_chain; ++p) w[nD + p] = cl * (H_si.inv_S[i] * Ri[p] - H_si.inv_S[j] * Rj[p]);
            }
            return si::b50_factor(dE);
        };
        // H_KL dD/dtheta of the damped element at slot: dD = l D (dH_ii / S_ii - dH_jj / S_jj)/dtheta (S depends on
        // FONs only) -- the diagonal occupation-difference channels of K_i and K_j; D H_KL is the stored H_ij.
        auto damping_chain = [&](int i, int j, size_t slot) {
            const double chain = H_si.val[slot] * si::b50_log_derivative(H_si.e_cfg[i] - H_si.e_cfg[j]);
            const double ci = chain * H_si.inv_S[i];
            const double cj = chain * H_si.inv_S[j];
            double* wi = wcfg_t.data() + static_cast<size_t>(i) * nT;
            double* wj = wcfg_t.data() + static_cast<size_t>(j) * nT;
            for (int t = 0; t < nD; ++t) {
                wi[t] += cc[t] * ci;
                wj[t] -= cc[t] * cj;
            }
        };
        // Cross-family SI-matrix element weights for CrossWeights: D times the element weights.
        auto fill = [&](int i, int j, size_t k, double* x) {
            const bool damped = damping_live && fb.blk_damped[k];
            const double D = element_weights(i, j, damped, x);
            for (int t = 0; t < nT; ++t) x[t] *= D;
        };
        // E terms into the occupation-difference channel at their microstate; three-orbital (microstate Fock) and
        // four-orbital (K2c ERI) terms into the weight of their index row; target t scaled by w[t].
        auto pair_terms = [&](const auto& reader, const double* fac, const double* w) {
            studio::coupling::for_each_pair_H_term(
                cur.values(), cp, packs, reader, studio::EvalCtx{fon_delta, fac},
                [&](double v, int64_t L, const auto&) { scatter(W_L_t, L, w, v); },
                [&](double v, const auto& f) { scatter(w3_t, f.index, w, v); },
                [&](double v, const auto& g) { scatter(w4_t, g.index, w, v); });
        };
        std::vector<double> wD(static_cast<size_t>(nT));
        si::CrossWeights cw(fb, Ut, nT);
        // Intra-family pairs at the FONs of their family, cross-family catalog pairs at n_ref with the rotated
        // weights; then the damping chain of the cross-family elements of each row.
        si::walk_family_pairs(
            cur, fb, cw, fill,
            [&](int i, int j, size_t slot) {
                const bool damped = damping_live && cur.shape().damped;
                const double D = element_weights(i, j, damped, cc.data());
                if (damped) damping_chain(i, j, slot);
                for (int t = 0; t < nT; ++t) wD[t] = D * cc[t];
                const int K_i = si_cassette.K_indices[i];
                studio::with_reader_cache(fons, K_i, fon_cache.data(), [&](const auto& v, const double* fac) {
                    pair_terms(v, fac, wD.data());
                });
            },
            [&](int, int, const double* w) { pair_terms(fb.ref_fons, fb.ref_cache.data(), w); });
        if (damping_live) {
#pragma omp for schedule(dynamic, 8) nowait
            for (int i = 0; i < n; ++i)
                fb.for_cross_slots(i, [&](size_t k) { return fb.blk_damped[k] != 0; },
                                   [&](int j, size_t slot, size_t) {
                                       element_weights(i, j, true, cc.data());
                                       damping_chain(i, j, slot);
                                   });
        }

        // Dressing cells, the same channels over the dress pools; rows without weight in any target skipped.
        if (dressed) {
            std::vector<double>& w3d_t = part_3d[tid];
            std::vector<double>& w4d_t = part_4d[tid];
            w3d_t.assign(w3d.size(), 0.0);
            w4d_t.assign(w4d.size(), 0.0);
            studio::PairRowCursor cur_d(sec_d, studio::PairRowCursor::kValues);
            const int kw = dress->kw;
            const int nv = dress->spectral ? nD * kw : 2 * nD;
            for (int p = nD; p < nT; ++p) cc[p] = 0.0;
            // Spectral cell weights: B row d, partner q: Ud[d, :] . zt^t[q, :]; H_QQ row q, partner q2:
            // Z[q, :] . Zb^t[q2, :] + Z[q2, :] . Zb^t[q, :].
            auto spectral_cell = [&](int r, int q2) {
                if (r < nd_dress) {
                    const double* ud = dress->Ud.data() + static_cast<size_t>(r) * kw;
                    const double* zt = dress->zt.data() + static_cast<size_t>(q2) * nv;
                    for (int t = 0; t < nD; ++t) {
                        double s = 0.0;
#pragma omp simd reduction(+ : s)
                        for (int m = 0; m < kw; ++m) s += ud[m] * zt[static_cast<size_t>(t) * kw + m];
                        cc[t] = s;
                    }
                } else {
                    const int q = r - nd_dress;
                    const double* z1 = dress->Z.data() + static_cast<size_t>(q) * kw;
                    const double* z2 = dress->Z.data() + static_cast<size_t>(q2) * kw;
                    const double* b1 = dress->Zb.data() + static_cast<size_t>(q) * nv;
                    const double* b2 = dress->Zb.data() + static_cast<size_t>(q2) * nv;
                    for (int t = 0; t < nD; ++t) {
                        double s = 0.0;
#pragma omp simd reduction(+ : s)
                        for (int m = 0; m < kw; ++m)
                            s += z1[m] * b2[static_cast<size_t>(t) * kw + m] + z2[m] * b1[static_cast<size_t>(t) * kw + m];
                        cc[t] = s;
                    }
                }
            };
#pragma omp for schedule(dynamic, 8) nowait
            for (int r = 0; r < n_dress_rows; ++r) {
                if (!dress->row_live[r]) continue;
                const double* x = dress->spectral ? nullptr
                                  : r < nd_dress  ? dress->u.data() + static_cast<size_t>(r) * nv
                                                  : dress->z.data() + static_cast<size_t>(r - nd_dress) * nv;
                cur_d.seek_row(r);
                while (cur_d.next()) {
                    if (dress->spectral) {
                        spectral_cell(r, cur_d.key_j());
                    } else {
                        const double* zq = dress->z.data() + static_cast<size_t>(cur_d.key_j()) * nv;
                        for (int t = 0; t < nD; ++t) cc[t] = x[2 * t + 1] * zq[2 * t] + x[2 * t] * zq[2 * t + 1];
                    }
                    studio::coupling::for_each_pair_H_term(
                        cur_d.values(), cp_d, packs_d, fons, studio::EvalCtx{fon_delta, nullptr},
                        [&](double v, int64_t L, const auto&) { scatter(W_L_t, L, cc.data(), v); },
                        [&](double v, const auto& f) { scatter(w3d_t, f.index, cc.data(), v); },
                        [&](double v, const auto& g) { scatter(w4d_t, g.index, cc.data(), v); });
                }
            }
        }
    }
    // Per-thread tables summed in thread order, one parallel loop over the table index each.
    reduce_parts(W_L, part_W);
    reduce_parts(wcfg, part_cfg);
    reduce_parts(w3, part_3);
    reduce_parts(w4, part_4);
    reduce_parts(w3d, part_3d);
    reduce_parts(w4d, part_4d);
    // Dressing, H_QQ diagonal E_q = E_L(dress_q_ms[q]) (file ids): weight zb_q z_q (Spectral: Z[q, :] . Zb^t[q, :]).
    if (dressed) {
        const int* q_ms = file.dress_q_ms();
        const int kw = dress->kw;
        const int nv = dress->spectral ? nD * kw : 2 * nD;
        for (int q = 0; q < dress->n_q; ++q) {
            double* w = W_L.data() + static_cast<size_t>(q_ms[q]) * nT;
            if (dress->spectral) {
                const double* zq = dress->Z.data() + static_cast<size_t>(q) * kw;
                const double* bq = dress->Zb.data() + static_cast<size_t>(q) * nv;
                for (int t = 0; t < nD; ++t) {
                    double s = 0.0;
#pragma omp simd reduction(+ : s)
                    for (int m = 0; m < kw; ++m) s += zq[m] * bq[static_cast<size_t>(t) * kw + m];
                    w[t] += s;
                }
            } else {
                const double* zq = dress->z.data() + static_cast<size_t>(q) * nv;
                for (int t = 0; t < nD; ++t) w[t] += zq[2 * t + 1] * zq[2 * t];
            }
        }
    }
    const int n_total = sa_cassette.n_total_microstates();

    // Carrier-term workspace: the occupation-independent Fock part
    //   F0[act] = (H + 2 J_core - x K_core - b wK_core)[a(:)][:]
    // and the aggregates Agg[k] (n_act x n_act), k = 0: Abar, 1 + i: AJ_i,
    // 1 + n_act + i: AK_i, formed from chunks of stacked carrier blocks.
    const int a0 = active_mo_indices[0];
    const size_t na2 = static_cast<size_t>(n_active) * n_active;
    const int n_k = 1 + 2 * n_active;
    std::vector<double> F0_act(static_cast<size_t>(n_active) * nmo);
    {
        PatternWeights w0;
        w0.sumV = 1.0;
        w0.wJ.assign(static_cast<size_t>(n_active), 0.0);
        w0.wK.assign(static_cast<size_t>(n_active), 0.0);
        combine(cache, pol, Ncore, w0, a0, a0 + n_active, F0_act.data());
    }
    constexpr size_t kStackBytes = 8u << 20;
    const int stack_cap = static_cast<int>(std::max<size_t>(1, kStackBytes / (na2 * sizeof(double))));
    std::vector<double> agg(static_cast<size_t>(n_k) * na2);
    std::vector<double> occ, astack;

    for (int t = 0; t < nT; ++t) {
        XResult& res = results[t];
        double** Mp = res.M_value->pointer(0);

        res.W_L.assign(static_cast<size_t>(n_total), 0.0);
        for (int l = 0; l < n_micro; ++l) res.W_L[run_L(l)] = W_L[static_cast<size_t>(l) * nT + t];
        for (int i = 0; i < n; ++i)
            add_config_weights(si_cassette, H_si, i, wcfg[static_cast<size_t>(i) * nT + t], res.W_L);
        // Dressing, E0 = E_PPS (Scalar source): e_t C_L(K_PPS) (run L).
        if (dressed && e0 != nullptr && t < nD && !dress->spectral)
            for (size_t k = 0; k < e0->L.size(); ++k) res.W_L[e0->L[k]] += dress->e[t] * e0->C[k];

        // Three-orbital rows (p,q) of weight w != 0 on sum_h w_h F^{s_h}_{L_h}(p,q) over
        // coupling::for_each_half: half h adds kSpinSign[s_h][s] * w_h * w to F^s_{L_h}(p,q), s = a,b.
        // Carrier keys: 2 L + s, L = global SA-cassette index.
        auto for_each_threeorb = [&](const studio::coupling::CouplingPools& pools, const std::vector<double>& w3x,
                                     auto&& fn) {
            const int n3 = static_cast<int>(w3x.size() / nT);
            for (int r = 0; r < n3; ++r) {
                const double w = w3x[static_cast<size_t>(r) * nT + t];
                if (w != 0.0) fn(pools, pools.threeorb_index[r], w);
            }
        };
        std::vector<int> fock_keys;
        auto key_half = [&](int L, int spin) {
            const int* sign = studio::coupling::kSpinSign[spin];
            for (int s = 0; s < 2; ++s)
                if (sign[s] != 0) fock_keys.push_back(2 * L + s);
        };
        auto keys_of = [&](const studio::coupling::CouplingPools& pools, const studio::coupling::ThreeOrbIndex& ip,
                           double) {
            studio::coupling::for_each_half(ip, pools, [&](int L, int spin, double) { key_half(run_L(L), spin); });
        };
        for_each_threeorb(cp, w3, keys_of);
        if (dressed) for_each_threeorb(cp_d, w3d, keys_of);
        res.carriers.allocate(n_active, std::move(fock_keys));
        auto add_half = [&](int L, int spin, int p, int q, double w) {
            const int* sign = studio::coupling::kSpinSign[spin];
            if (sign[0] != 0) res.carriers.add_fock(L, 0, p, q, sign[0] * w);
            if (sign[1] != 0) res.carriers.add_fock(L, 1, p, q, sign[1] * w);
        };
        auto add_row = [&](const studio::coupling::CouplingPools& pools, const studio::coupling::ThreeOrbIndex& ip,
                           double w) {
            studio::coupling::for_each_half(ip, pools, [&](int L, int spin, double wh) {
                add_half(run_L(L), spin, ip.p, ip.q, wh * w);
            });
        };
        for_each_threeorb(cp, w3, add_row);
        if (dressed) for_each_threeorb(cp_d, w3d, add_row);
        res.carriers.drop_zero_fock();
        // Four-orbital (K2c ERI) rows: Coulomb weights at the raw index positions
        // (rotation entries are MO elements of J(C_x C_y^T)).
        auto add_eri_rows = [&](const studio::coupling::CouplingPools& pools, const std::vector<double>& w4x) {
            const int n4 = static_cast<int>(w4x.size() / nT);
            for (int r = 0; r < n4; ++r) {
                const double w = w4x[static_cast<size_t>(r) * nT + t];
                if (w == 0.0) continue;
                const studio::coupling::FourOrbIndex& ip = pools.fourorb_index[r];
                res.carriers.add_eri(ip.p, ip.q, ip.r, ip.s, w);
            }
        };
        add_eri_rows(cp, w4);
        if (dressed) add_eri_rows(cp_d, w4d);

        // Fock channels of M from the carrier aggregates. A term of weight w at
        // (L, s, p, q) writes the crew rows M[a(p)][:] += 0.5 w F^s_L[q][:] and
        // M[a(q)][:] += 0.5 w F^s_L[p][:] (M = (1/2) M_Delta^T); the aggregate holds
        // A[p][q] = A[q][p] = w (2w on the diagonal, where the two writes coincide),
        // so M[a(:)][:] += 0.5 A F^s_L[:][:nmo] over the blocks reproduces every
        // term (the active crew rows are contiguous from row Ncore). With
        //   F^s_L[act] = F0[act] + sum_i [(n^a_{L,i} + n^b_{L,i}) J_i - x n^s_{L,i} K_i
        //                - b n^s_{L,i} wK_i][act] + V^s_{xc,L}[act]
        // (x = pol.k_scale under pol.apply_K, b = pol.wk_scale under pol.apply_wK) the
        // sum over the blocks of the JK part is
        //   0.5 [Abar F0 + sum_i AJ_i J_i - x sum_i AK_i K_i - b sum_i AK_i wK_i][act],
        //   Abar = sum A^{L,s}, AJ_i = sum A^{L,s} (n^a_{L,i} + n^b_{L,i}),
        //   AK_i = sum A^{L,s} n^s_{L,i},
        // Agg (n_k x n_act^2) = occ^T (n_k x n_c) Astack (n_c x n_act^2). The XC part
        // 0.5 sum_{L,s} A^{L,s} V^s_{xc,L}[act] is a carrier row of the target's pattern
        // (FockPattern).
        const int n_c = static_cast<int>(res.carriers.fock.size());
        if (n_c > 0) {
            const int chunk = std::min(stack_cap, n_c);
            occ.resize(static_cast<size_t>(chunk) * n_k);
            astack.resize(static_cast<size_t>(chunk) * na2);
            std::fill(agg.begin(), agg.end(), 0.0);
            for (int c0 = 0; c0 < n_c; c0 += chunk) {
                const int nc = std::min(chunk, n_c - c0);
                for (int j = 0; j < nc; ++j) {
                    const xc::ResponseColumn::Carrier& car = res.carriers.fock[c0 + j];
                    const auto& m = sa_cassette.microstate(car.L);
                    double* o = occ.data() + static_cast<size_t>(j) * n_k;
                    o[0] = 1.0;
                    for (int i = 0; i < n_active; ++i) {
                        o[1 + i] = static_cast<double>(m.alpha[i] + m.beta[i]);
                        o[1 + n_active + i] = static_cast<double>(car.spin == 0 ? m.alpha[i] : m.beta[i]);
                    }
                    std::copy(car.A.begin(), car.A.end(), astack.begin() + static_cast<size_t>(j) * na2);
                }
                C_DGEMM('T', 'N', n_k, static_cast<int>(na2), nc, 1.0, occ.data(), n_k, astack.data(),
                        static_cast<int>(na2), 1.0, agg.data(), static_cast<int>(na2));
            }
            double* Ma = Mp[Ncore];
            auto add_rows = [&](int k, double scale, double* rows) {
                C_DGEMM('N', 'N', n_active, nmo, n_active, 0.5 * scale, agg.data() + static_cast<size_t>(k) * na2,
                        n_active, rows, nmo, 1.0, Ma, nmo);
            };
            add_rows(0, 1.0, F0_act.data());
            for (int i = 0; i < n_active; ++i) add_rows(1 + i, 1.0, cache.J_act[i]->pointer(0)[a0]);
            if (pol.apply_K)
                for (int i = 0; i < n_active; ++i)
                    add_rows(1 + n_active + i, -pol.k_scale, cache.K_act[i]->pointer(0)[a0]);
            if (pol.apply_wK)
                for (int i = 0; i < n_active; ++i)
                    add_rows(1 + n_active + i, -pol.wk_scale, cache.wK_act[i]->pointer(0)[a0]);
        }

        // X_m[pq] = d(c^T H c)/dtheta_pq, absolute. M is stored in crew
        // rows, M_stored = (1/2) M_Delta^T, so the antisym projection carries -2.
        for (int r = 0; r < rot.n(); ++r) {
            const auto& pq = rot.pairs[r];
            res.X[r] = -2.0 * (crew.at(*res.M_value, pq.first, pq.second) - crew.at(*res.M_value, pq.second, pq.first));
        }
    }

    return results;
}



namespace {

// Full MO transform M = C^T A C.
SharedMatrix mo_full(const SharedMatrix& A, const SharedMatrix& C) {
    const int nmo = C->colspi()[0];
    auto M = std::make_shared<Matrix>("M", nmo, nmo);
    M->transform(A, C);
    return M;
}

}  // namespace

FockPatternBook build_fock_patterns(const FonSystem& fsys,
                                    const studio::Cassette& sa_cassette,
                                    const std::vector<studio::Cassette>& relax_pools,
                                    const studio::Reel& reel,
                                    const std::vector<XResult>& xrs,
                                    const std::vector<FonRhs>& rhs,
                                    const std::vector<XResult>& fold,
                                    const std::vector<std::vector<double>>& fold_y1) {
    if (rhs.size() != xrs.size())
        throw PSIEXCEPTION("REKS cpreks::build_fock_patterns: one FON RHS per solve-deck target.");
    const int n_total = sa_cassette.n_total_microstates();
    const int n_cat = sa_cassette.n_catalog_microstates();
    FockPatternBook book;
    auto add = [&](std::vector<double> W) {
        if (static_cast<int>(W.size()) != n_total)
            throw PSIEXCEPTION("REKS cpreks::build_fock_patterns: every pattern spans the global L space.");
        book.W.push_back(std::move(W));
        return static_cast<int>(book.W.size()) - 1;
    };

    // SA-ensemble weights, extras included.
    std::vector<double> C_sa;
    scf::compute_weights(reel, sa_cassette, C_sa);
    book.sa_full = add(std::move(C_sa));

    // dC^SA_L/dn_v of every free SA variable.
    std::vector<double> dC(static_cast<size_t>(n_cat), 0.0);
    std::vector<double> d2C(static_cast<size_t>(n_cat), 0.0);
    for (const FonVar& var : fsys.sa) {
        std::vector<double> dC_sa(static_cast<size_t>(n_total), 0.0);
        studio::grad::sa_weight_derivs_add(sa_cassette, var.s, var.gen, var.g, var.comp,
                                           reel.fon_state, 1.0, dC_sa, dC, d2C);
        book.omega.push_back(add(std::move(dC_sa)));
    }

    // The solve-deck targets' occupation-difference weights with the relax fold
    // y1_t[r] dC^{K_prim(r)}_L/dn_r over the SI pool of r's sector.
    auto with_relax = [&](std::vector<double> W, const std::vector<double>& y1) {
        add_relax_fold(relax_pools, fsys.relax_primary, fsys.relax, reel.fon_state, y1, W);
        return W;
    };
    for (size_t t = 0; t < xrs.size(); ++t) book.targets.push_back(add(with_relax(xrs[t].W_L, rhs[t].y1)));
    for (size_t f = 0; f < fold.size(); ++f)
        book.fold.push_back(add(fold_y1.empty() ? fold[f].W_L : with_relax(fold[f].W_L, fold_y1[f])));
    return book;
}

// out[L] = sum_{(p, c) in coef} c book.W[p][L], L < n.
std::vector<double> pattern_weights(const FockPatternBook& book, const PatternCoefs& coef, int n) {
    std::vector<double> out(static_cast<size_t>(n), 0.0);
    for (const auto& [p, c] : coef) {
        if (static_cast<int>(book.W[p].size()) < n)
            throw PSIEXCEPTION("REKS cpreks::pattern_weights: the pattern is shorter than the requested span.");
        C_DAXPY(n, c, book.W[p].data(), 1, out.data(), 1);
    }
    return out;
}

FockCacheMO build_fock_cache_mo(const studio::Reel& reel,
                                const SharedMatrix& H_core,
                                const scf::FockExchangePolicy& pol,
                                int Ncore) {
    const SharedMatrix& Ca = reel.Ca_fock_transform;
    FockCacheMO cache;
    cache.H = mo_full(H_core, Ca);
    if (Ncore > 0 && reel.J_core) cache.J_core = mo_full(reel.J_core, Ca);
    cache.J_act.resize(reel.J_act.size());
    for (size_t i = 0; i < reel.J_act.size(); ++i) cache.J_act[i] = mo_full(reel.J_act[i], Ca);
    if (pol.apply_K) {
        if (Ncore > 0 && reel.K_core) cache.K_core = mo_full(reel.K_core, Ca);
        cache.K_act.resize(reel.K_act.size());
        for (size_t i = 0; i < reel.K_act.size(); ++i) cache.K_act[i] = mo_full(reel.K_act[i], Ca);
    }
    if (pol.apply_wK) {
        if (Ncore > 0 && reel.wK_core) cache.wK_core = mo_full(reel.wK_core, Ca);
        cache.wK_act.resize(reel.wK_act.size());
        for (size_t i = 0; i < reel.wK_act.size(); ++i) cache.wK_act[i] = mo_full(reel.wK_act[i], Ca);
    }
    return cache;
}

SharedMatrix class_rows(const FockCacheMO& cache,
                        const scf::FockExchangePolicy& pol,
                        const studio::Cassette& sa_cassette,
                        int Ncore,
                        const std::vector<double>& W,
                        const SharedMatrix& xc_rows) {
    const int nmo = cache.H->colspi()[0];
    const int n_active = sa_cassette.n_active_orbitals();
    const int n_p = Ncore + n_active;
    auto R = std::make_shared<Matrix>("class rows", n_p, nmo);
    double** Rp = R->pointer(0);
    if (Ncore > 0) combine(cache, pol, Ncore, pattern_weights(sa_cassette, n_active, W, W), 0, Ncore, Rp[0]);
    std::vector<double> V_a(W.size(), 0.0), V_b(W.size(), 0.0);
    for (int i = 0; i < n_active; ++i) {
        for (size_t L = 0; L < W.size(); ++L) {
            if (W[L] == 0.0) {
                V_a[L] = V_b[L] = 0.0;
                continue;
            }
            const auto& m = sa_cassette.microstate(static_cast<int>(L));
            V_a[L] = W[L] * m.alpha[i];
            V_b[L] = W[L] * m.beta[i];
        }
        combine(cache, pol, Ncore, pattern_weights(sa_cassette, n_active, V_a, V_b), Ncore + i, Ncore + i + 1,
                Rp[Ncore + i]);
    }
    if (xc_rows) R->add(xc_rows);
    return R;
}

SharedMatrix full_fock(const FockCacheMO& cache,
                       const scf::FockExchangePolicy& pol,
                       const studio::Cassette& sa_cassette,
                       int Ncore,
                       const std::vector<double>& V_a,
                       const std::vector<double>& V_b,
                       const SharedMatrix& xc_mo) {
    const int nmo = cache.H->colspi()[0];
    auto G = std::make_shared<Matrix>("G", nmo, nmo);
    combine(cache, pol, Ncore, pattern_weights(sa_cassette, sa_cassette.n_active_orbitals(), V_a, V_b), 0, nmo,
            G->pointer(0)[0]);
    if (xc_mo) G->add(xc_mo);
    return G;
}

namespace {

/// RowJK on jk.compute(): a class or pair density B = l r^T goes through the
/// SCF's JK object as the symmetric
///   R = B + B^T = [l r] [r l]^T,
/// and the rows follow as Cocc^T J[R] Ca / 2 and Cocc^T X Ca with
/// X = sym(k_scale K[R] + wk_scale wK[R]), the response of the SCF's own exchange
/// build (the JK object computes wK at the functional's omega). The backends
/// served here read the density and not its factors; seminumerical exchange
/// (COSX) is not symmetric under bra/ket exchange, so sym(K[R]) is not K[B] + K[B]^T there.
class GenericRowJK final : public RowJK {
   public:
    GenericRowJK(psi::JK& jk, const SharedMatrix& Ca, int Ncore,
                 const std::vector<int>& active_mo, const scf::FockExchangePolicy& pol)
        : jk_(jk), Ca_(Ca), Ncore_(Ncore), active_mo_(active_mo),
          k_scale_(pol.apply_K ? pol.k_scale : 0.0), wk_scale_(pol.apply_wK ? pol.wk_scale : 0.0),
          do_K_(pol.apply_K), do_wK_(pol.apply_wK) {
        if (do_K_ && !jk_.get_do_K())
            throw PSIEXCEPTION("REKS cpreks::GenericRowJK: the policy applies K but the JK object has no K.");
        if (do_wK_ && !jk_.get_do_wK())
            throw PSIEXCEPTION("REKS cpreks::GenericRowJK: the policy applies wK but the JK object has no wK.");
        nso_ = Ca->rowspi()[0];
        n_active_ = static_cast<int>(active_mo.size());
        // The column CY blocks are the window [0, Ncore + n_active): active i is column Ncore + i.
        for (int i = 0; i < n_active_; ++i)
            if (active_mo_[i] != Ncore_ + i)
                throw PSIEXCEPTION(
                    "REKS cpreks::GenericRowJK: active orbitals must be the contiguous "
                    "window [Ncore, Ncore + n_active).");
        Cocc_ = pop::column_block(*Ca, 0, Ncore + n_active_);
        // Right factors of the class densities, shared by every column.
        if (Ncore_ > 0) cr_core_ = pop::column_block(*Ca, 0, Ncore_);
        cr_act_.resize(static_cast<size_t>(n_active_));
        for (int i = 0; i < n_active_; ++i) cr_act_[i] = pop::column_block(*Ca, active_mo_[i], 1);
    }

    void column_rows(const std::vector<SharedMatrix>& CYs,
                     std::vector<std::vector<SharedMatrix>>& rows_J,
                     std::vector<std::vector<SharedMatrix>>& rows_X) override {
        const int nY = static_cast<int>(CYs.size());
        const int n_cls = (Ncore_ > 0 ? 1 : 0) + n_active_;
        std::vector<std::pair<SharedMatrix, SharedMatrix>> lr;
        for (int c = 0; c < nY; ++c) {
            if (Ncore_ > 0) lr.emplace_back(pop::column_block(*CYs[c], 0, Ncore_), cr_core_);
            for (int i = 0; i < n_active_; ++i)
                lr.emplace_back(pop::column_block(*CYs[c], Ncore_ + i, 1), cr_act_[i]);
        }
        rows_of(lr, nY, n_cls, rows_J, rows_X);
    }

    void pair_rows(std::vector<SharedMatrix>& Jrows, std::vector<SharedMatrix>& Xrows) override {
        std::vector<std::pair<SharedMatrix, SharedMatrix>> lr;
        for (int p = 0; p < n_active_; ++p)
            for (int q = p; q < n_active_; ++q) lr.emplace_back(cr_act_[p], cr_act_[q]);
        std::vector<std::vector<SharedMatrix>> J1, X1;
        rows_of(lr, 1, static_cast<int>(lr.size()), J1, X1);
        Jrows = std::move(J1[0]);
        Xrows = X1.empty() ? std::vector<SharedMatrix>{} : std::move(X1[0]);
    }

   private:
    // rows[c][k] of the density l r^T, (l, r) = lr[c * n_k + k].
    void rows_of(const std::vector<std::pair<SharedMatrix, SharedMatrix>>& lr, int n_c, int n_k,
                 std::vector<std::vector<SharedMatrix>>& rows_J,
                 std::vector<std::vector<SharedMatrix>>& rows_X) const {
        auto& C_left = jk_.C_left();
        auto& C_right = jk_.C_right();
        C_left.clear();
        C_right.clear();
        for (const auto& [l, r] : lr) {
            C_left.push_back(linalg::horzcat({l, r}));
            C_right.push_back(linalg::horzcat({r, l}));
        }
        jk_.compute();
        C_left.clear();
        C_right.clear();
        const bool use_x = do_K_ || do_wK_;
        const std::vector<SharedMatrix>& Js = jk_.J();
        rows_J.assign(static_cast<size_t>(n_c), std::vector<SharedMatrix>(static_cast<size_t>(n_k)));
        rows_X.assign(static_cast<size_t>(use_x ? n_c : 0),
                      std::vector<SharedMatrix>(static_cast<size_t>(n_k)));
        auto X = std::make_shared<Matrix>("X", nso_, nso_);
        for (int c = 0; c < n_c; ++c) {
            for (int k = 0; k < n_k; ++k) {
                const size_t slot = static_cast<size_t>(c) * n_k + k;
                rows_J[c][k] = linalg::triplet(Cocc_, Js[slot], Ca_, true, false, false);
                rows_J[c][k]->scale(0.5);
                if (!use_x) continue;
                X->zero();
                if (do_K_) X->axpy(k_scale_, jk_.K()[slot]);
                if (do_wK_) X->axpy(wk_scale_, jk_.wK()[slot]);
                X->hermitivitize();
                rows_X[c][k] = linalg::triplet(Cocc_, X, Ca_, true, false, false);
            }
        }
    }

    psi::JK& jk_;
    SharedMatrix Ca_;
    SharedMatrix Cocc_;
    int Ncore_;
    std::vector<int> active_mo_;
    double k_scale_;
    double wk_scale_;
    bool do_K_;
    bool do_wK_;
    int nso_ = 0;
    int n_active_ = 0;
    SharedMatrix cr_core_;
    std::vector<SharedMatrix> cr_act_;
};

using scf::HalfTransformSource;
using scf::PassChunk;
using scf::PassTensor;

/// RowJK on the fitted three-index tensors of the SCF's DF backend (MemDFJK's DFHelper, in
/// core or on its file; DiskDFJK's Qmn_ or its psio file; CDJK's Cholesky vectors), read
/// through the backend's transform_half as H_T[n][o][Q] = sum_m L_mo T^Q_mn of a space L
/// over one of them, streamed in blocks of the auxiliary index. The plain tensor P^Q_mn = sum_R (R|mn)
/// (R|Q)^-1/2 carries the full-range operator; under range-separated exchange the erf one
/// is fitted as (mn|w|m'n') = sum_Q P^Q_mn R^Q_m'n' with the right factor
/// R^Q_mn = sum_R (Q|R)^-1/2 (R|w|mn), not symmetric in bra/ket, so the left factor of a
/// density goes through P and the right one through R. With the window
/// Cocc = Ca[:, 0:n_p): W_T = H_T[Cocc] = (Q|o n)_T and Tw_T[o][Q][o'] =
/// sum_n W_T[n][o][Q] Cocc[n][o'] = (Q|o o')_T; a round's rotated windows
/// CY_c = (Ca Yt_c)[:, 0:n_p) give Hd_P = H_P[CY] = (Q|o~_c n)_P and
/// Xw_P[(c,o)][Q][o'] = sum_n Hd_P[n][(c,o)][Q] Cocc[n][o'] = (Q|o~_c o')_P. The fitted erf
/// kernel is not symmetric under bra/ket exchange, so wK[B^T] != wK[B]^T, while the SCF's
/// Fock carries the symmetrized sym(wK[D]) (the exact derivative of its energy); the
/// response of the exchange to a rotation B + B^T is then
///   a_K (K[B] + K[B]^T) + (a_w / 2) (wK[B] + wK[B]^T + wK[B^T] + wK[B^T]^T)
/// (a_K, a_w the scales of the exact and the range-separated term). With the combined
/// factor V^Q = (a_K / 2) P^Q + (a_w / 2) R^Q the whole kernel is the symmetric sum
/// P (x) V + V (x) P, and its operands H_V = (a_K / 2) H_P + (a_w / 2) H_R give W_V, Hd_V
/// and their folds Tw_V, Xw_V. For the class density B = CY_c[:, cls] Cocc[:, cls]^T, with
/// t_Q = sum_{o in cls} Xw_P[(c,o)][Q][o] ((Q|o~_c o) by the symmetry of P^Q):
///   rows(J[B]) = j_ao Ca,     j_ao[o'][n] = sum_Q t_Q W_P[n][o'][Q]
///   rows(X[B]) = s acc^T Ca,  acc[n][o']  = sum_{o in cls, Q} ( W_V[n][o][Q] Xw_P[(c,o)][Q][o']
///                                                             + Hd_P[n][(c,o)][Q] Tw_V[o][Q][o']
///                                                             + W_P[n][o][Q] Xw_V[(c,o)][Q][o']
///                                                             + Hd_V[n][(c,o)][Q] Tw_P[o][Q][o'] )
/// (the AO index folded with Ca once after the sum over (o, Q)), and for the active pair
/// densities E_pq (a = Ncore + p, b = Ncore + q) from the window alone: t_Q = Tw_P[a][Q][b],
/// acc = prod(a, b) + prod(b, a), prod(a, b)[n][o'] = sum_Q ( W_V[n][b][Q] Tw_P[a][Q][o']
/// + W_P[n][a][Q] Tw_V[b][Q][o'] ), the response to E_pq + E_qp. Without range-separated
/// exchange only the first two terms of acc and prod(a, b) remain, with V = P, and the
/// fold's s is k_scale; under it s is 1 (the scales sit in V). H_V is formed in the
/// block's H of the right factor, over the plain one's H of the same block (same space and
/// width), before anything else reads it; the fold is linear in H, so the folds of H_V are
/// Tw_V, Xw_V. Every sum over Q runs block by block inside one streaming pass that half
/// transforms the pieces of every tensor it needs in lockstep, so no tensor of size
/// n_p x naux x (nso | nmo) exists unconditionally: the constructor's pass over [Cocc]
/// takes the pair rows (with_pairs) and, when the windows it must keep fit half of the
/// available memory, keeps them as the
/// cache (W_ as [o][n][Q], Tw_ as [o][Q][o'] under exchange: the column o of either is one
/// contiguous matrix, and W_x_ = W_V / Tw_x_ = Tw_V with it) the rounds address by
/// pointer. A round then transforms [CY_0 | ... | CY_{nY-1}] on the plain tensor and,
/// under range-separated exchange, on R, with Cocc appended when the window is streamed so
/// that the block's W_P and W_V are the last n_p columns of each piece. Without exchange a
/// round needs t and j_ao only: with W_P cached it reads no tensor (t by one DGEMM per row
/// of W_P against the directions), streamed it passes over [Cocc]. One retained pass
/// buffer holds the source's rows and tiles and the pass's scratch, in segments sized by
/// what is free before the pass under SCF_MEM_SAFETY_FACTOR. DEBUG >= 2 streams the
/// windows and cuts the blocks to the source's smallest.
class DfRowJK final : public RowJK {
   public:
    DfRowJK(HalfTransformSource src, const SharedMatrix& Ca, int Ncore, const std::vector<int>& active_mo,
            const scf::FockExchangePolicy& pol, bool with_pairs, bool release_source)
        : src_(std::move(src)), release_source_(release_source), Ca_(Ca), Ncore_(Ncore), do_K_(pol.apply_K),
          do_wK_(pol.apply_wK),
          any_X_(pol.apply_K || pol.apply_wK), k_scale_(pol.apply_K ? pol.k_scale : 0.0),
          wk_scale_(pol.apply_wK ? pol.wk_scale : 0.0) {
        fold_scale_ = do_wK_ ? 1.0 : k_scale_;
        nso_ = Ca->rowspi()[0];
        nmo_ = Ca->colspi()[0];
        n_active_ = static_cast<int>(active_mo.size());
        n_p_ = Ncore_ + n_active_;
        naux_ = src_.naux;
        for (int i = 0; i < n_active_; ++i) {
            if (active_mo[i] != Ncore_ + i)
                throw PSIEXCEPTION(
                    "REKS cpreks::DfRowJK: the window must be the first Ncore + Na columns "
                    "of Ca (active_mo[i] == Ncore + i).");
        }
        p_act0_ = Ncore_ > 0 ? 1 : 0;
        n_cls_ = p_act0_ + n_active_;
        if (with_pairs)
            for (int p = 0; p < n_active_; ++p)
                for (int q = p; q < n_active_; ++q) pairs_.push_back({p, q});
        P_ = static_cast<int>(pairs_.size());
#ifdef _OPENMP
        nth_ = omp_get_max_threads();
#endif
        Cocc_ = pop::column_block(*Ca, 0, Ncore + n_active_);
        debug_ = Process::environment.options.get_int("DEBUG");
        hold_windows();

        // The pass over [Cocc] on every tensor: the pair rows, the cache's blocks; none when
        // neither is formed. Its pieces follow the budget, which may have moved the source's
        // tensors to disk and taken the cache after all.
        nY_ = 0;
        M_ = 0;
        reserve_pass(0, P_);
        if (P_ == 0 && !hold_W_) return;
        const std::vector<Chunk> chunks = pass_chunks();
        size_t nblocks = 0;
        timer_on("DfRowJK: half transform");
        src_.run(pass_spaces(chunks), buf_.data(), pass_need(chunks, nQ_), [&](size_t Q0, size_t nQ, double* H) {
            ++nblocks;
            const int inQ = static_cast<int>(nQ);
            double* Cocc = Cocc_->pointer(0)[0];
            Operand W_P, Tw_P, W_x, Tw_x;
            size_t h_off = 0, f_off = 0;
            timer_on("DfRowJK: block rows");
            for (const Chunk& c : chunks) {
                double* Hc = H + h_off;
                const Operand W{Hc, 0, nQ, static_cast<int>(c.cols * nQ)};
                // The right factor's H becomes H_V over the plain piece's H before the cache
                // and the fold read it.
                if (c.tensor == PassTensor::Right) combine_window(Hc, W_P.base, c.cols * nQ);
                if (hold_W_) {
                    // The block's columns into the cache, one window row per iteration.
                    Doubles& cache_W = (c.tensor == PassTensor::Right) ? W_x_ : W_;
#pragma omp parallel for
                    for (int o = 0; o < n_p_; ++o)
                        for (int n = 0; n < nso_; ++n)
                            C_DCOPY(nQ, Hc + (static_cast<size_t>(n) * n_p_ + o) * nQ, 1,
                                    cache_W.data() + (static_cast<size_t>(o) * nso_ + n) * naux_ + Q0, 1);
                }
                // Tw of the block: every window row straight into the cache when the cache
                // holds it, else the active rows into this piece's fold segment.
                Operand Tw;
                if (c.fold_rows == 0) {
                    Doubles& cache_Tw = (c.tensor == PassTensor::Right) ? Tw_x_ : Tw_;
                    Tw = Operand{cache_Tw.data() + Q0 * n_p_, 0, static_cast<size_t>(naux_) * n_p_, n_p_};
                    for (int o = 0; o < n_p_; ++o)
                        C_DGEMM('T', 'N', inQ, n_p_, nso_, 1.0, W.row(o), W.ld, Cocc, n_p_, 0.0, Tw.row(o), Tw.ld);
                } else {
                    double* Fc = fold_ + f_off;
                    Tw = Operand{Fc, c.fold_first, nQ * n_p_, n_p_};
                    C_DGEMM('T', 'N', static_cast<int>(c.fold_rows * nQ), n_p_, nso_, 1.0, W.row(c.fold_first), W.ld,
                            Cocc, n_p_, 0.0, Fc, n_p_);
                }
                switch (c.tensor) {
                    case PassTensor::Plain:
                        W_P = W;
                        Tw_P = Tw;
                        break;
                    case PassTensor::Right:
                        W_x = W;
                        Tw_x = Tw;
                        break;
                }
                h_off += c.cols * nQ * static_cast<size_t>(nso_);
                f_off += c.fold_rows * static_cast<size_t>(n_p_) * nQ;
            }
            if (!do_wK_) {
                W_x = W_P;
                Tw_x = Tw_P;
            }
            if (P_ > 0) block_pairs(nQ, W_P, Tw_P, W_x, Tw_x);
            timer_off("DfRowJK: block rows");
        });
        timer_off("DfRowJK: half transform");
        timer_on("DfRowJK: fold");
        pair_J_.resize(static_cast<size_t>(P_));
        pair_K_.resize(static_cast<size_t>(any_X_ ? P_ : 0));
        for (int pq = 0; pq < P_; ++pq) {
            pair_J_[pq] = fold('N', j_ + static_cast<size_t>(pq) * n_p_ * nso_, 1.0);
            if (any_X_) pair_K_[pq] = fold('T', acc_ + static_cast<size_t>(pq) * nso_ * n_p_, fold_scale_);
        }
        timer_off("DfRowJK: fold");
        // Without exchange the rounds on the cache make no pass: the buffer goes.
        if (hold_W_ && !any_X_) Doubles().swap(buf_);
        std::string tensors;
        for (const Chunk& c : chunks) {
            if (!tensors.empty()) tensors += "+";
            tensors += (c.tensor == PassTensor::Plain) ? "plain" : "right";
        }
        if (report::reports(4))
            outfile->Printf("       CP-REKS DF rows: %s, %s, W %s, %zu blocks of <= %zu rows\n",
                            src_.label().c_str(), tensors.c_str(), hold_W_ ? "held" : "streamed",
                            nblocks, nQ_);
    }

    void column_rows(const std::vector<SharedMatrix>& CYs,
                     std::vector<std::vector<SharedMatrix>>& rows_J,
                     std::vector<std::vector<SharedMatrix>>& rows_X) override {
        const int nY = static_cast<int>(CYs.size());
        rows_J.clear();
        rows_X.clear();
        if (nY == 0) return;
        nY_ = nY;
        M_ = nY * n_cls_;
        // A (c, k) = ck = k nY + c owns the accumulator slots [slot0[ck], slot0[ck + 1]): one
        // per thread for the core class (its rows are the work items, each thread adds into
        // its own slot), one for a rank-1 class.
        slot0_.assign(static_cast<size_t>(M_) + 1, 0);
        items_.clear();
        if (any_X_) {
            for (int ck = 0; ck < M_; ++ck) {
                int o0, nk;
                class_of(ck / nY, o0, nk);
                slot0_[ck + 1] = slot0_[ck] + ((nk > 1) ? nth_ : 1);
                for (int o = 0; o < nk; ++o) items_.push_back({ck, o0 + o});
            }
        }
        const std::vector<Chunk> chunks = pass_chunks();
        reserve_pass(stack_cols(chunks), static_cast<size_t>(M_));
        // The stack the exchange's pieces read, allocated after the round's budget is taken.
        for (const Chunk& c : chunks)
            if (c.space == PassSpace::Stack && !stack_) stack_ = directions(CYs, c.cols);
        if (!any_X_) {
            // The directions row-major by the window: Y[n][o nY + c] = CY_c[n][o].
            for (int c = 0; c < nY; ++c)
                for (int o = 0; o < n_p_; ++o)
                    C_DCOPY(nso_, &CYs[c]->pointer(0)[0][o], n_p_, Y_ + static_cast<size_t>(o) * nY + c, n_p_ * nY);
        }
        timer_on("DfRowJK: half transform");
        if (!chunks.empty()) {
            src_.run(pass_spaces(chunks), buf_.data(), pass_need(chunks, nQ_), [&](size_t Q0, size_t nQ, double* H) {
                double* Cocc = Cocc_->pointer(0)[0];
                // The window's operands: the cache when it is held, else the last n_p
                // columns of the stack piece of each tensor.
                Operand W_P, Tw_P, W_x, Tw_x;
                if (hold_W_) {
                    W_P = Operand{W_.data() + Q0, 0, static_cast<size_t>(nso_) * naux_, naux_};
                    if (any_X_) Tw_P = Operand{Tw_.data() + Q0 * n_p_, 0, static_cast<size_t>(naux_) * n_p_, n_p_};
                    if (do_wK_) {
                        W_x = Operand{W_x_.data() + Q0, 0, static_cast<size_t>(nso_) * naux_, naux_};
                        Tw_x = Operand{Tw_x_.data() + Q0 * n_p_, 0, static_cast<size_t>(naux_) * n_p_, n_p_};
                    }
                }
                double* Hd_P = nullptr;
                double* Xw_P = nullptr;
                double* Hd_V = nullptr;
                double* Xw_V = nullptr;
                size_t n_o_P = 0;
                size_t h_off = 0, f_off = 0;
                timer_on("DfRowJK: block rows");
                for (const Chunk& c : chunks) {
                    double* Hc = H + h_off;
                    double* Fc = fold_ + f_off;
                    const int ldH = static_cast<int>(c.cols * nQ);
                    const size_t window = static_cast<size_t>(nY) * n_p_ * nQ;
                    // The right factor's H becomes H_V over the plain piece's H before its
                    // fold reads it.
                    if (c.tensor == PassTensor::Right) combine_window(Hc, Hd_P, c.cols * nQ);
                    // Xw of the piece's directions and, when the window's Tw is read from
                    // the same piece, that Tw right after them: one DGEMM over the block's
                    // columns.
                    if (c.fold_rows)
                        C_DGEMM('T', 'N', static_cast<int>(c.fold_rows * nQ), n_p_, nso_, 1.0,
                                Hc + static_cast<size_t>(c.fold_first) * nQ, ldH, Cocc, n_p_, 0.0, Fc, n_p_);
                    switch (c.tensor) {
                        case PassTensor::Plain:
                            if (any_X_) {
                                Hd_P = Hc;
                                n_o_P = c.cols;
                                Xw_P = Fc;
                                if (!hold_W_) {
                                    W_P = Operand{Hc + window, 0, nQ, ldH};
                                    Tw_P = Operand{Fc + window * n_p_, 0, nQ * n_p_, n_p_};
                                }
                            } else {
                                W_P = Operand{Hc, 0, nQ, ldH};
                            }
                            break;
                        case PassTensor::Right:
                            Hd_V = Hc;
                            Xw_V = Fc;
                            if (!hold_W_) {
                                W_x = Operand{Hc + window, 0, nQ, ldH};
                                Tw_x = Operand{Fc + window * n_p_, 0, nQ * n_p_, n_p_};
                            }
                            break;
                    }
                    h_off += c.cols * nQ * static_cast<size_t>(nso_);
                    f_off += c.fold_rows * static_cast<size_t>(n_p_) * nQ;
                }
                if (!do_wK_) {
                    W_x = W_P;
                    Tw_x = Tw_P;
                }
                block_round(nQ, Hd_P, n_o_P, W_P, Tw_P, W_x, Tw_x, Xw_P, Hd_V, Xw_V);
                timer_off("DfRowJK: block rows");
            });
        } else {
            for (size_t Q0 = 0; Q0 < static_cast<size_t>(naux_); Q0 += nQ_) {
                timer_on("DfRowJK: block rows");
                block_round(std::min(nQ_, naux_ - Q0), nullptr, 0,
                            Operand{W_.data() + Q0, 0, static_cast<size_t>(nso_) * naux_, naux_}, Operand{}, Operand{},
                            Operand{}, nullptr, nullptr, nullptr);
                timer_off("DfRowJK: block rows");
            }
        }
        timer_off("DfRowJK: half transform");

        timer_on("DfRowJK: fold");
        rows_J.assign(static_cast<size_t>(nY), std::vector<SharedMatrix>(static_cast<size_t>(n_cls_)));
        rows_X.assign(static_cast<size_t>(any_X_ ? nY : 0), std::vector<SharedMatrix>(static_cast<size_t>(n_cls_)));
        const size_t n_acc = static_cast<size_t>(nso_) * n_p_;
        for (int ck = 0; ck < M_; ++ck) {
            const int k = ck / nY, c = ck % nY;
            rows_J[c][k] = fold('N', j_ + static_cast<size_t>(ck) * n_p_ * nso_, 1.0);
            if (!any_X_) continue;
            double* acc = acc_ + static_cast<size_t>(slot0_[ck]) * n_acc;
            for (int s = 1; s < slot0_[ck + 1] - slot0_[ck]; ++s) C_DAXPY(n_acc, 1.0, acc + s * n_acc, 1, acc, 1);
            rows_X[c][k] = fold('T', acc, fold_scale_);
        }
        timer_off("DfRowJK: fold");
        stack_.reset();
    }

    void pair_rows(std::vector<SharedMatrix>& Jrows, std::vector<SharedMatrix>& Krows) override {
        Jrows = pair_J_;
        Krows = pair_K_;
    }

   private:
    // Vector of doubles whose resize leaves the elements uninitialized; zeroed() fills them.
    using Doubles = studio::UninitVector<double>;
    // A block operand addressed by the window row o, at base + (o - first) o_stride: W as
    // the (nso x nQ) matrix of the column o, H[n][o][q] of the block (ld n_o nQ, stride nQ)
    // or W_[o][n][Q] of the cache (ld naux, stride nso naux, base at column Q0); Tw as
    // [o][q][o'] (ld n_p, stride nQ n_p for the block's own or naux n_p for the cache's).
    struct Operand {
        double* base = nullptr;
        int first = 0;
        size_t o_stride = 0;
        int ld = 0;
        double* row(int o) const { return base + static_cast<size_t>(o - first) * o_stride; }
    };
    // A work item of the exchange: the row o of the window in the class of ck = k nY + c.
    struct Item {
        int ck, o;
    };
    // The segments of the pass buffer for blocks of nQ rows, in their order: the source's
    // rows and tiles, then one fold segment per piece of the pass, one after another.
    struct Segments {
        size_t H, fold, t, acc, j, Y;
        size_t total() const { return H + fold + t + acc + j + Y; }
    };
    // The matrix a piece contracts: the window Cocc, or the stack a round's exchange reads
    // ([CY_0 | ... ] with the window cached, [CY_0 | ... | Cocc] when it is streamed).
    enum class PassSpace { Window, Stack };
    // One piece of the pass: its tensor and space, how many columns that space has, and how
    // many of the block's window rows it folds with Cocc into its segment of the pass buffer
    // (0 when the fold goes straight into the cache) starting at which row.
    struct Chunk {
        PassTensor tensor;
        PassSpace space;
        size_t cols;
        size_t fold_rows;
        int fold_first;
    };

    void class_of(int k, int& o0, int& nk) const {
        o0 = (k < p_act0_) ? 0 : Ncore_ + (k - p_act0_);
        nk = (k < p_act0_) ? Ncore_ : 1;
    }
    int class_index(int o) const { return o < Ncore_ ? 0 : p_act0_ + (o - Ncore_); }

    // The cache of every window the rounds read (W of the plain tensor, Tw of it under
    // exchange, the combined W_V and Tw_V under range-separated exchange) when it fits half
    // of what is free now; it is resident before the pass's budget is taken.
    void hold_windows() {
        const bool hold_Tw = any_X_;
        const int64_t cache = static_cast<int64_t>(n_p_) * naux_ *
                              (static_cast<int64_t>(nso_) * (do_wK_ ? 2 : 1) +
                               static_cast<int64_t>(n_p_) * ((hold_Tw ? 1 : 0) + (do_wK_ ? 1 : 0)));
        hold_W_ = debug_ < 2 && cache <= free_doubles() / 2;
        if (hold_W_) {
            zeroed(W_, static_cast<size_t>(n_p_) * naux_ * nso_);
            if (hold_Tw) zeroed(Tw_, static_cast<size_t>(n_p_) * naux_ * n_p_);
            if (do_wK_) {
                zeroed(W_x_, static_cast<size_t>(n_p_) * naux_ * nso_);
                zeroed(Tw_x_, static_cast<size_t>(n_p_) * naux_ * n_p_);
            }
        }
    }

    // v <- n zeros written by the threads in static shares of the range: the pages are
    // resident and first touched on the NUMA nodes of the threads that run the passes.
    static void zeroed(Doubles& v, size_t n) {
        Doubles().swap(v);
        v.resize(n);
        double* p = v.data();
        const int64_t m = static_cast<int64_t>(n);
#pragma omp parallel for schedule(static)
        for (int64_t i = 0; i < m; ++i) p[i] = 0.0;
    }

    // The pieces of the pass, in the order they lie in the block's buffer and in the fold
    // segment: the layout every other part of the pass is derived from, the plain tensor
    // before the right factor, whose H becomes H_V over the plain one's. The constructor's
    // pass takes the window through every tensor the rounds and the pairs need; a round
    // takes the stack under exchange through the plain tensor and, under range-separated
    // exchange, through the right factor as well (the directions, with the window after
    // them when the cache does not hold it, all folded), and the window alone through the
    // plain tensor when only J needs it.
    std::vector<Chunk> pass_chunks() const {
        const size_t np = static_cast<size_t>(n_p_);
        const size_t n_act = static_cast<size_t>(n_active_);
        std::vector<Chunk> chunks;
        if (nY_ == 0) {
            chunks.push_back({PassTensor::Plain, PassSpace::Window, np, (hold_W_ && any_X_) ? 0 : n_act, Ncore_});
            if (do_wK_) chunks.push_back({PassTensor::Right, PassSpace::Window, np, hold_W_ ? 0 : n_act, Ncore_});
            return chunks;
        }
        const size_t nY = static_cast<size_t>(nY_);
        if (any_X_) {
            const size_t cols = (nY + (hold_W_ ? 0 : 1)) * np;
            chunks.push_back({PassTensor::Plain, PassSpace::Stack, cols, cols, 0});
            if (do_wK_) chunks.push_back({PassTensor::Right, PassSpace::Stack, cols, cols, 0});
        } else if (!hold_W_) {
            chunks.push_back({PassTensor::Plain, PassSpace::Window, np, 0, 0});
        }
        return chunks;
    }

    SharedMatrix space_of(PassSpace space) const { return space == PassSpace::Stack ? stack_ : Cocc_; }

    // The spaces the pass hands the source, in the pieces' order.
    std::vector<PassChunk> pass_spaces(const std::vector<Chunk>& chunks) const {
        std::vector<PassChunk> spaces;
        spaces.reserve(chunks.size());
        for (const Chunk& c : chunks) spaces.push_back({c.tensor, space_of(c.space)});
        return spaces;
    }

    // Columns of the matrix the round allocates for the pass (Cocc exists already): the
    // stack.
    size_t stack_cols(const std::vector<Chunk>& chunks) const {
        for (const Chunk& c : chunks)
            if (c.space == PassSpace::Stack) return c.cols;
        return 0;
    }

    // Doubles the source needs for a block of nQ rows of this pass: its per-thread tiles by
    // the widest piece, its rows of the tensor and of H by the pieces' total width. The
    // source's need is affine in both arguments, so that is need(max, 0) + need(sum, nQ) -
    // need(sum, 0), and it stays affine in nQ.
    size_t pass_need(const std::vector<Chunk>& chunks, size_t nQ) const {
        size_t sum = 0, max = 0;
        for (const Chunk& c : chunks) {
            sum += c.cols;
            max = std::max(max, c.cols);
        }
        if (sum == 0) return 0;
        return src_.need(max, 0) + src_.need(sum, nQ) - src_.need(sum, 0);
    }

    // [CY_0 | ... | CY_{nY-1}] of cols columns and, when there is room after them, Cocc:
    // the block's window is then the last n_p columns of the piece that reads it.
    SharedMatrix directions(const std::vector<SharedMatrix>& CYs, size_t cols) const {
        const int nY = static_cast<int>(CYs.size());
        auto M = std::make_shared<Matrix>("directions", nso_, static_cast<int>(cols));
        for (int mu = 0; mu < nso_; ++mu) {
            for (int c = 0; c < nY; ++c)
                C_DCOPY(n_p_, CYs[c]->pointer(0)[mu], 1, &M->pointer(0)[mu][c * n_p_], 1);
            if (cols > static_cast<size_t>(nY) * n_p_)
                C_DCOPY(n_p_, Cocc_->pointer(0)[mu], 1, &M->pointer(0)[mu][nY * n_p_], 1);
        }
        return M;
    }

    // The pass buffer's segments for blocks of nQ rows: the source's rows and tiles, the
    // pieces' folds (Xw of a piece that carries directions, Tw of one that carries the
    // window, nothing for a window the cache holds), t (nQ x M or nQ x P), the exchange
    // accumulators, j_ao, and the directions Y of a round without exchange. Affine in nQ.
    Segments segments(size_t nQ) const {
        const std::vector<Chunk> chunks = pass_chunks();
        const bool round = nY_ > 0;
        const size_t np = static_cast<size_t>(n_p_), nso = static_cast<size_t>(nso_);
        Segments s{};
        s.H = pass_need(chunks, nQ);
        size_t rows = 0;
        for (const Chunk& c : chunks) rows += c.fold_rows;
        s.fold = rows * np * nQ;
        s.t = nQ * static_cast<size_t>(round ? M_ : P_);
        s.acc = any_X_ ? static_cast<size_t>(round ? slot0_[M_] : P_) * nso * np : 0;
        s.j = static_cast<size_t>(round ? M_ : P_) * np * nso;
        s.Y = (round && !any_X_) ? nso * np * nY_ : 0;
        return s;
    }

    // The pass buffer by what is free now: with the source's need and the scratch affine
    // in nQ (a + nQ b), the retained buffer offers nQ_keep blocks once the pass's rows and
    // stack still fit beside it, a fresh one nQ_new with that much again in reserve for
    // the solver's drift between reallocations. The buffer stays while nQ_keep is at
    // least one auxiliary shell and half of nQ_new; else it is freed first and allocated
    // anew, zeroed so that its pages are resident and counted. When not even one
    // shell fits, the source moves its in-core tensors to its files and frees them (once:
    // after that it frees nothing; never without release_source_), the constructor's pass
    // decides the cache again and drops it if the pass still does not fit, and the buffer is
    // sized anew by what is free then, the source's rows from the files counted; with nothing
    // left to yield it takes one shell.
    // DEBUG >= 2 cuts the block to one shell. The accumulators are zeroed for the pass.
    void reserve_pass(size_t stack_cols, size_t n_rows_out) {
        const int64_t min_rows = static_cast<int64_t>(src_.min_rows);
        int64_t avail = free_doubles();
        const int64_t outside = 2 * static_cast<int64_t>(n_rows_out) * n_p_ * nmo_ +
                                static_cast<int64_t>(nso_) * static_cast<int64_t>(stack_cols);
        int64_t a = static_cast<int64_t>(segments(0).total());
        int64_t b = static_cast<int64_t>(segments(1).total()) - a;
        const int64_t held = static_cast<int64_t>(buf_.size());
        int64_t nQ_keep = 0;
        if (avail >= outside && held >= a) nQ_keep = std::min<int64_t>(naux_, (held - a) / b);
        auto fresh_rows = [&]() {
            const int64_t rows = std::min<int64_t>(naux_, (avail + held - 2 * outside - a) / b);
            return debug_ >= 2 ? std::min(rows, min_rows) : rows;
        };
        int64_t nQ_new = fresh_rows();
        if (nQ_keep >= std::max(min_rows, nQ_new / 2)) {
            nQ_ = static_cast<size_t>(debug_ >= 2 ? min_rows : nQ_keep);
        } else {
            if (nQ_new < min_rows) {
                const int64_t avail_before = avail;
                const int64_t need_before = 2 * outside + a + min_rows * b - held;
                const std::uint64_t rss_before = rss_now();
                auto size_pass = [&]() {
                    avail = free_doubles();
                    a = static_cast<int64_t>(segments(0).total());
                    b = static_cast<int64_t>(segments(1).total()) - a;
                    nQ_new = fresh_rows();
                };
                const size_t freed = release_source_ ? src_.release() : 0;
                if (freed > 0) {
                    if (nY_ == 0 && !hold_W_) hold_windows();
                    size_pass();
                }
                // The constructor's cache is still empty and yields to the pass: streamed
                // windows cost reads, not memory. A round's cache is filled and stays.
                bool yielded = false;
                if (nY_ == 0 && hold_W_ && nQ_new < min_rows) {
                    hold_W_ = false;
                    Doubles().swap(W_);
                    Doubles().swap(Tw_);
                    Doubles().swap(W_x_);
                    Doubles().swap(Tw_x_);
                    size_pass();
                    yielded = true;
                }
                if (release_source_ && (freed > 0 || yielded)) {
                    const double d = static_cast<double>(sizeof(double));
                    outfile->Printf(
                        "       CP-REKS DF rows: rss %.3f GiB, %.3f GiB free under SCF_MEM_SAFETY_FACTOR against "
                        "%.3f GiB for one shell: %.3f GiB of the DF tensors moved to disk (%s), %.3f GiB free, "
                        "%.3f GiB needed, W %s\n",
                        gib(static_cast<double>(rss_before)), gib(avail_before * d), gib(need_before * d),
                        gib(static_cast<double>(freed)), src_.label().c_str(), gib(avail * d),
                        gib((2 * outside + a + min_rows * b - held) * d), hold_W_ ? "held" : "streamed");
                }
                // Nothing is left to yield: the pass runs on one auxiliary shell, the
                // smallest footprint it has, rather than stopping the calculation.
                if (nQ_new < min_rows) {
                    if (release_source_ && !one_shell_told_) {
                        const double d = static_cast<double>(sizeof(double));
                        outfile->Printf(
                            "       CP-REKS DF rows: %.3f GiB free under SCF_MEM_SAFETY_FACTOR against %.3f GiB for "
                            "one shell; the passes take one shell anyway.\n",
                            gib(avail * d), gib((2 * outside + a + min_rows * b) * d));
                        one_shell_told_ = true;
                    }
                    nQ_new = min_rows;
                }
            }
            zeroed(buf_, segments(static_cast<size_t>(nQ_new)).total());
            nQ_ = static_cast<size_t>(nQ_new);
        }
        const Segments s = segments(nQ_);
        double* p = buf_.data() + s.H;
        fold_ = p;
        t_ = p += s.fold;
        acc_ = p += s.t;
        j_ = p += s.acc;
        Y_ = p += s.j;
        std::fill(acc_, acc_ + s.acc, 0.0);
        std::fill(j_, j_ + s.j, 0.0);
    }

    // acc[n][o'] += sum_w A[n][w] B[w][o'] over the block's width (A nso x width, B width
    // x n_p).
    void accumulate(double* A, int lda, double* B, int ldb, int width, double* acc) const {
        C_DGEMM('N', 'N', nso_, n_p_, width, 1.0, A, lda, B, ldb, 1.0, acc, n_p_);
    }

    // H_R <- (a_w / 2) H_R + (a_K / 2) H_P over one block: H_R the right factor's H, H_P the
    // plain tensor's H of the same block (same space, width and layout), one row n of len =
    // cols nQ contiguous columns (at + n len) at a time. The result is H_V.
    void combine_window(double* H_R, const double* H_P, size_t len) const {
#pragma omp parallel for
        for (int n = 0; n < nso_; ++n) {
            double* h = H_R + static_cast<size_t>(n) * len;
            C_DSCAL(len, 0.5 * wk_scale_, h, 1);
            if (do_K_) C_DAXPY(len, 0.5 * k_scale_, H_P + static_cast<size_t>(n) * len, 1, h, 1);
        }
    }

    // The block kernel of a round over the tensor's rows [Q0, Q0 + nQ): Hd the directions'
    // columns of the plain piece and n_o its width (null and 0 when the round takes no
    // directions through the tensor, i.e. has no exchange), Xw their fold, W_P and Tw_P the
    // plain window's operands (the block's own or the cache's; J reads W_P), W_x and Tw_x
    // the combined window's (W_V, Tw_V; W_P, Tw_P without range-separated exchange), and
    // under range-separated exchange Hd_V, Xw_V the combined directions' columns (same row
    // length as Hd) and their fold.
    void block_round(size_t nQ, double* Hd, size_t n_o, const Operand& W_P, const Operand& Tw_P, const Operand& W_x,
                     const Operand& Tw_x, double* Xw, double* Hd_V, double* Xw_V) {
        const int inQ = static_cast<int>(nQ);
        // The row length of the piece's H: its columns (o, q) of every AO function n.
        const int ldH = static_cast<int>(n_o * nQ);
        // t[q][m]: the diagonal (Q|o~_c o) of Xw over the class when the directions went
        // through the tensor; sum_n W_P[n][o][q] CY_c[n][o] over the class by one DGEMM per
        // row of W_P when they did not.
        std::fill(t_, t_ + nQ * M_, 0.0);
        if (Hd) {
            for (int ck = 0; ck < M_; ++ck) {
                const int k = ck / nY_, c = ck % nY_;
                int o0, nk;
                class_of(k, o0, nk);
                for (int o = o0; o < o0 + nk; ++o)
                    C_DAXPY(nQ, 1.0, Xw + (static_cast<size_t>(c * n_p_ + o) * nQ) * n_p_ + o, n_p_, t_ + ck, M_);
            }
        } else {
            for (int o = 0; o < n_p_; ++o)
                C_DGEMM('T', 'N', inQ, nY_, nso_, 1.0, W_P.row(o), W_P.ld, Y_ + static_cast<size_t>(o) * nY_,
                        n_p_ * nY_, 1.0, t_ + class_index(o) * nY_, M_);
        }
        // j[m][o'][n] += sum_q t[q][m] W_P[n][o'][q]: the rows o' independent.
#pragma omp parallel for
        for (int o = 0; o < n_p_; ++o)
            C_DGEMM('T', 'T', M_, nso_, inQ, 1.0, t_, M_, W_P.row(o), W_P.ld, 1.0, j_ + static_cast<size_t>(o) * nso_,
                    n_p_ * nso_);
        if (!Hd) return;
        // Exchange: per item (c, row o of its class) the two products W_x Xw + Hd Tw_x and,
        // under range-separated exchange, W_P Xw_V + Hd_V Tw_P into the slot of (c, k) and
        // the thread.
        const size_t n_acc = static_cast<size_t>(nso_) * n_p_;
#pragma omp parallel for schedule(dynamic) num_threads(nth_)
        for (size_t i = 0; i < items_.size(); ++i) {
            int rank = 0;
#ifdef _OPENMP
            rank = omp_get_thread_num();
#endif
            const int ck = items_[i].ck, o = items_[i].o;
            const int c = ck % nY_;
            const bool wide = slot0_[ck + 1] - slot0_[ck] > 1;
            double* acc = acc_ + static_cast<size_t>(slot0_[ck] + (wide ? rank : 0)) * n_acc;
            const size_t r0 = static_cast<size_t>(c * n_p_ + o) * nQ;
            accumulate(W_x.row(o), W_x.ld, Xw + r0 * n_p_, n_p_, inQ, acc);
            accumulate(Hd + r0, ldH, Tw_x.row(o), Tw_x.ld, inQ, acc);
            if (do_wK_) {
                accumulate(W_P.row(o), W_P.ld, Xw_V + r0 * n_p_, n_p_, inQ, acc);
                accumulate(Hd_V + r0, ldH, Tw_P.row(o), Tw_P.ld, inQ, acc);
            }
        }
    }

    // The block kernel of the constructor's pass over the tensor's rows [Q0, Q0 + nQ): the
    // plain window's operands W_P, Tw_P and the exchange's W_x, Tw_x (W_V, Tw_V; W_P, Tw_P
    // without range-separated exchange). prod(a, b) = W_x(b) Tw_P(a) + W_P(a) Tw_x(b) goes
    // into the pair's accumulator (p <= q), and prod(b, a) after it under range-separated
    // exchange, whose kernel is symmetric only in the sum of both orders.
    void block_pairs(size_t nQ, const Operand& W_P, const Operand& Tw_P, const Operand& W_x, const Operand& Tw_x) {
        const int inQ = static_cast<int>(nQ);
        // t[q][pq] = Tw[a][q][b] of the pairs.
        std::fill(t_, t_ + nQ * P_, 0.0);
        for (int pq = 0; pq < P_; ++pq)
            C_DCOPY(nQ, Tw_P.row(Ncore_ + pairs_[pq].first) + Ncore_ + pairs_[pq].second, n_p_, t_ + pq, P_);
        // j[pq][o'][n] += sum_q t[q][pq] W[n][o'][q]: the rows o' independent.
#pragma omp parallel for
        for (int o = 0; o < n_p_; ++o)
            C_DGEMM('T', 'T', P_, nso_, inQ, 1.0, t_, P_, W_P.row(o), W_P.ld, 1.0, j_ + static_cast<size_t>(o) * nso_,
                    n_p_ * nso_);
        if (!any_X_) return;
        const size_t n_acc = static_cast<size_t>(nso_) * n_p_;
#pragma omp parallel for schedule(dynamic)
        for (int pq = 0; pq < P_; ++pq) {
            const int a = Ncore_ + pairs_[pq].first, b = Ncore_ + pairs_[pq].second;
            double* acc = acc_ + static_cast<size_t>(pq) * n_acc;
            accumulate(W_x.row(b), W_x.ld, Tw_P.row(a), Tw_P.ld, inQ, acc);
            accumulate(W_P.row(a), W_P.ld, Tw_x.row(b), Tw_x.ld, inQ, acc);
            if (do_wK_) {
                accumulate(W_x.row(a), W_x.ld, Tw_P.row(b), Tw_P.ld, inQ, acc);
                accumulate(W_P.row(b), W_P.ld, Tw_x.row(a), Tw_x.ld, inQ, acc);
            }
        }
    }

    // rows = scale F Ca (n_p x nmo) of an AO-side factor F: j[o'][n] as 'N' (ld nso) or
    // acc[n][o'] as 'T' (ld n_p).
    SharedMatrix fold(char trans, double* F, double scale) const {
        auto rows = std::make_shared<Matrix>("rows", n_p_, nmo_);
        C_DGEMM(trans, 'N', n_p_, nmo_, nso_, scale, F, trans == 'N' ? nso_ : n_p_, Ca_->pointer(0)[0], nmo_, 0.0,
                rows->pointer(0)[0], nmo_);
        return rows;
    }

    HalfTransformSource src_;
    bool release_source_;  ///< src_.release() is allowed, the memory lines are printed
    SharedMatrix Ca_;
    SharedMatrix Cocc_;
    int Ncore_;
    bool do_K_;   ///< the plain exchange products
    bool do_wK_;  ///< the range-separated ones
    bool any_X_;  ///< whether X rows are produced at all
    double k_scale_;
    double wk_scale_;
    double fold_scale_ = 1.0;  ///< what is left of the scales for the fold
    int nso_ = 0;
    int nmo_ = 0;
    int n_active_ = 0;
    int n_p_ = 0;
    int naux_ = 0;
    int p_act0_ = 0;  ///< 1 when the core block is a class
    int n_cls_ = 0;   ///< classes of a column: the core block and each active orbital
    int P_ = 0;       ///< active pairs p <= q, 0 without the pair rows
    int nth_ = 1;
    int debug_ = 0;
    bool one_shell_told_ = false;  ///< the one-shell fallback of reserve_pass was reported
    std::vector<std::pair<int, int>> pairs_;  ///< (p, q) of pair pq
    bool hold_W_ = false;
    Doubles W_;     ///< the cache (Q|o n) as [o][n][Q], n_p x nso x naux
    Doubles Tw_;    ///< the cache (Q|o o') as [o][Q][o'], n_p x naux x n_p (exchange)
    Doubles W_x_;   ///< the cache W_V as [o][n][Q] (range-separated exchange)
    Doubles Tw_x_;  ///< the cache Tw_V as [o][Q][o'] (range-separated exchange)
    std::vector<SharedMatrix> pair_J_;  ///< the pair rows Cocc^T J[E_pq] Ca
    std::vector<SharedMatrix> pair_K_;  ///< the pair rows Cocc^T X[E_pq] Ca (exchange)
    int nY_ = 0;  ///< directions of the pass, 0 in the constructor's pass
    int M_ = 0;   ///< (c, k) slots of a round, nY_ * n_cls_
    SharedMatrix stack_;
    std::vector<int> slot0_;
    std::vector<Item> items_;
    size_t nQ_ = 0;             ///< rows of the auxiliary index per block
    Doubles buf_;               ///< the pass buffer, segments in the order of Segments
    double* fold_ = nullptr;
    double* t_ = nullptr;
    double* acc_ = nullptr;
    double* j_ = nullptr;
    double* Y_ = nullptr;
};

}  // namespace

std::unique_ptr<RowJK> make_row_jk(psi::JK& jk,
                                   const SharedMatrix& Ca,
                                   int Ncore,
                                   const std::vector<int>& active_mo_indices,
                                   const scf::FockExchangePolicy& pol,
                                   bool with_pairs,
                                   bool release_source) {
    // The fitted tensors go through the backend's half transform, the plain one and, under
    // range-separated exchange, the right factor wK is built from beside it, so a DF backend serves
    // only when it carries what the policy asks for. Precondition: the JK object outlives the
    // returned rows.
    if (auto src = scf::half_transform_source(jk, pol.apply_wK))
        return std::make_unique<DfRowJK>(std::move(*src), Ca, Ncore, active_mo_indices, pol, with_pairs,
                                         release_source);
    return std::make_unique<GenericRowJK>(jk, Ca, Ncore, active_mo_indices, pol);
}

AEffEngine::AEffEngine(const RotationSpace& rot,
                       const FonSystem& fsys,
                       const studio::Cassette& sa_cassette,
                       const studio::Reel& reel,
                       const scf::FockExchangePolicy& pol,
                       int Ncore,
                       const std::vector<int>& active_mo_indices,
                       psi::JK& jk,
                       xc::MicrostateXC* xc,
                       const FockPatternBook& book,
                       const FockCacheMO& cache,
                       xc::MicrostateSet set,
                       const EnvKernel* env,
                       bool release_source)
    : rot_(rot), fsys_(fsys), sa_cassette_(sa_cassette), reel_(reel),
      pol_(pol), Ncore_(Ncore), active_mo_(active_mo_indices),
      row_jk_(make_row_jk(jk, reel.Ca_fock_transform, Ncore, active_mo_indices, pol,
                          !book.targets.empty() || !book.fold.empty(), release_source)),
      use_x_(pol.apply_K || pol.apply_wK), xc_(xc),
      kernel_xc_(!book.rows.empty()), env_(env), set_(std::move(set)) {
    if (env_) env_window_ = env_->frame.C_scaled;
    nmo_ = reel.Ca_fock_transform->colspi()[0];
    nso_ = reel.Ca_fock_transform->rowspi()[0];
    n_active_ = sa_cassette.n_active_orbitals();

    if (kernel_xc_ && !xc_)
        throw PSIEXCEPTION(
            "REKS cpreks::AEffEngine: XC content needs a microstate XC for "
            "the f_xc kernel (none supplied).");
    // The grid-direct kernel reads the active MOs as the contiguous block after the core.
    for (int i = 0; i < n_active_; ++i)
        if (kernel_xc_ && active_mo_[i] != Ncore_ + i)
            throw PSIEXCEPTION(
                "REKS cpreks::AEffEngine: the f_xc kernel needs contiguous active MOs "
                "(active_mo[i] == Ncore + i).");
    cls_.assign(static_cast<size_t>(nmo_), 2);
    act_order_.assign(static_cast<size_t>(nmo_), -1);
    for (int u = 0; u < Ncore_; ++u) cls_[u] = 0;
    for (int i = 0; i < n_active_; ++i) {
        cls_[active_mo_[i]] = 1;
        act_order_[active_mo_[i]] = i;
    }

    // SA-ensemble weights, extras included (A_eff is the SA Hessian), and the
    // occupation pattern sums of the weighted microstates.
    C_sa_ = book.W[book.sa_full];
    const int n_total = static_cast<int>(C_sa_.size());
    for (int L : sa_cassette.microstates())
        if (C_sa_[L] != 0.0) Ls_.push_back(L);
    w_sa_.assign(C_sa_.size(), 0.0);
    for (int L : Ls_) w_sa_[L] = C_sa_[L];
    S1_.assign(static_cast<size_t>(n_active_), 0.0);
    S2_.assign(static_cast<size_t>(n_active_) * n_active_, 0.0);
    T2_.assign(static_cast<size_t>(n_active_) * n_active_, 0.0);
    for (int L : Ls_) {
        const auto& m = sa_cassette.microstate(L);
        const double w = C_sa_[L];
        S0_ += w;
        for (int i = 0; i < n_active_; ++i) {
            const double ni = m.alpha[i] + m.beta[i];
            S1_[i] += w * ni;
            for (int j = 0; j < n_active_; ++j) {
                const size_t ij = static_cast<size_t>(i) * n_active_ + j;
                S2_[ij] += w * ni * (m.alpha[j] + m.beta[j]);
                T2_[ij] += w * (m.alpha[i] * m.alpha[j] + m.beta[i] * m.beta[j]);
            }
        }
    }

    // G_tot / G_i: full MO weighted SA Focks, the (1 + Na) weightings of the
    // sa_full pattern with its full AO XC class matrices.
    const SharedMatrix& Ca = reel.Ca_fock_transform;
    auto xc_of = [&](int cls) { return kernel_xc_ ? mo_full(book.ao_xc[cls], Ca) : SharedMatrix{}; };
    std::vector<double> V_a(static_cast<size_t>(n_total), 0.0);
    std::vector<double> V_b(static_cast<size_t>(n_total), 0.0);
    G_tot_ = full_fock(cache, pol_, sa_cassette, Ncore_, C_sa_, C_sa_, xc_of(0));
    G_act_.resize(static_cast<size_t>(n_active_));
    for (int i = 0; i < n_active_; ++i) {
        for (int L = 0; L < n_total; ++L) {
            const auto& m = sa_cassette.microstate(L);
            V_a[L] = C_sa_[L] * m.alpha[i];
            V_b[L] = C_sa_[L] * m.beta[i];
        }
        G_act_[i] = full_fock(cache, pol_, sa_cassette, Ncore_, V_a, V_b, xc_of(1 + i));
    }

    // Omega_v: the class rows of the pattern W = dC^SA_L/dn_v and its rotation-space
    // vector Omega_v[pq] = d2E_SA/dn_v dtheta_pq, absolute = -2 x the crew-row antisym.
    omega_rows_.resize(fsys.sa.size());
    omega_.resize(fsys.sa.size());
    for (size_t v = 0; v < fsys_.sa.size(); ++v) {
        const int p = book.omega[v];
        omega_rows_[v] = class_rows(cache, pol_, sa_cassette, Ncore_, book.W[p],
                                    kernel_xc_ ? book.rows[p] : SharedMatrix{});
        // Environment, SA polarizer: the rows of the SA Fock change K dD/dn_v (an SI-state polarizer
        // carries no FON kernel rows here; its FON coupling is the PolarizerFold).
        if (env_ && !env_->rows.empty()) omega_rows_[v]->add(env_->rows[fsys_.sa_deck[v]]);
        double** R = omega_rows_[v]->pointer(0);
        omega_[v] = rotation_gradient(rot_, [&](int u, int w) -> double {
            if (cls_[u] == 0) return R[u][w];
            if (cls_[u] == 1) return R[Ncore_ + act_order_[u]][w];
            return 0.0;
        });
    }
}

SharedMatrix AEffEngine::sa_fold_fock(const std::vector<double>& y) const {
    auto M = std::make_shared<Matrix>("M_rows", nmo_, nmo_);
    double** Mp = M->pointer(0);
    for (size_t v = 0; v < omega_rows_.size(); ++v) {
        if (y[v] == 0.0) continue;
        double** R = omega_rows_[v]->pointer(0);
        for (int u = 0; u < Ncore_; ++u) C_DAXPY(nmo_, y[v], R[u], 1, Mp[u], 1);
        for (int i = 0; i < n_active_; ++i) C_DAXPY(nmo_, y[v], R[Ncore_ + i], 1, Mp[active_mo_[i]], 1);
    }
    return M;
}

std::vector<double> AEffEngine::omega_dot(const std::vector<double>& Y) const {
    std::vector<double> out(omega_.size());
    for (size_t v = 0; v < omega_.size(); ++v) out[v] = C_DDOT(rot_.n(), omega_[v].data(), 1, Y.data(), 1);
    return out;
}

std::vector<double> AEffEngine::signed_diagonal() const {
    // Exact diagonal of the 1e channel and of the Schur fold, per pair t = (p, q):
    //   A_1e(t)    = 2 [(G_p - G_q)_qq - (G_p - G_q)_pp]
    //   A_schur(t) = -sum_w x_w[t] Omega_w[t],   x_w = sum_v (H_nn^{-1} e_w)_v Omega_v
    // with G_u the row-class matrix of u (G_tot core, G_i active, zero virtual).
    // The 2e (J/K, f_xc) diagonal is not included. d_t = A_1e(t) + A_schur(t).
    std::vector<double> d(static_cast<size_t>(rot_.n()));
    auto class_diag = [&](int u, int w) -> double {
        if (cls_[u] == 0) return G_tot_->pointer(0)[w][w];
        if (cls_[u] == 1) return G_act_[act_order_[u]]->pointer(0)[w][w];
        return 0.0;
    };
    for (int t = 0; t < rot_.n(); ++t) {
        const auto& [p, q] = rot_.pairs[t];
        d[t] = 2.0 * ((class_diag(p, q) - class_diag(q, q)) - (class_diag(p, p) - class_diag(q, p)));
    }
    const int n_sa = static_cast<int>(omega_.size());
    std::vector<double> x(d.size());
    for (int w = 0; w < n_sa; ++w) {
        std::vector<double> e_w(static_cast<size_t>(n_sa), 0.0);
        e_w[w] = 1.0;
        const std::vector<double> h = hnn_solve(fsys_, e_w);
        std::fill(x.begin(), x.end(), 0.0);
        for (int v = 0; v < n_sa; ++v) C_DAXPY(rot_.n(), h[v], omega_[v].data(), 1, x.data(), 1);
        for (int t = 0; t < rot_.n(); ++t) d[t] -= x[t] * omega_[w][t];
    }
    return d;
}

std::vector<double> AEffEngine::diagonal() const {
    std::vector<double> d = signed_diagonal();
    for (double& v : d) v = std::abs(v);
    return d;
}

std::vector<double> AEffEngine::gradient() const {
    return rotation_gradient(rot_, [&](int u, int w) -> double {
        if (cls_[u] == 0) return G_tot_->pointer(0)[u][w];
        if (cls_[u] == 1) return G_act_[act_order_[u]]->pointer(0)[u][w];
        return 0.0;
    });
}

std::vector<std::vector<double>> AEffEngine::apply_block(
    const std::vector<std::vector<double>>& Ys,
    std::vector<SharedMatrix>& Bs) const {
    std::vector<std::vector<double>> span;
    Bs = lagrangian_fock_B_block(Ys, fold_ ? &span : nullptr);
    if (fold_) {
        last_span_.clear();
        for (size_t c = 0; c < Ys.size(); ++c) last_span_.emplace_back(Bs[c].get(), span[c]);
    }
    std::vector<std::vector<double>> out(Ys.size());
    for (size_t c = 0; c < Ys.size(); ++c) {
        double** Bp = Bs[c]->pointer(0);
        // A Y = (dg/dtheta) Y
        std::vector<double> AY = rotation_gradient(rot_, [&](int u, int w) { return Bp[u][w]; });
        // Polarizer fold: + Ueff_th^T w.
        if (fold_ && fold_->n_b > 0)
            C_DGEMV('T', fold_->n_b, rot_.n(), 1.0, const_cast<double*>(fold_->Ueff_th.data()), rot_.n(),
                    span[c].data(), 1, 1.0, AY.data(), 1);

        // Schur fold: A_eff Y = A Y - Omega_L (FON block)^{-1} Omega_R(Y).
        if (!fsys_.sa.empty()) {
            const std::vector<double> hy =
                fon_solve(fold_ ? fon_rows(Ys[c], span[c]) : omega_dot(Ys[c]));
            for (int v = 0; v < fsys_.n_sa(); ++v)
                C_DAXPY(rot_.n(), -hy[v], omega_left(v).data(), 1, AY.data(), 1);
        }
        out[c] = std::move(AY);
    }
    return out;
}

std::vector<double> AEffEngine::span_image(const SharedMatrix& B) const {
    for (const auto& e : last_span_)
        if (e.first == B.get()) return e.second;
    return std::vector<double>(static_cast<size_t>(fold_ ? fold_->n_b : 0), 0.0);
}

void AEffEngine::release_polarizer_rows() {
    if (!fold_) return;
    std::vector<double>().swap(fold_->Ueff_th);
    std::vector<std::vector<double>>().swap(fold_->omega_L);
    std::vector<SharedMatrix>().swap(fold_->span_rows);
    std::vector<XResult>().swap(fold_->columns);
    std::vector<SharedMatrix>().swap(fold_->M_kernel);
    last_span_.clear();
}

std::vector<double> AEffEngine::fon_solve(const std::vector<double>& b) const {
    if (!fold_) return hnn_solve(fsys_, b);
    // B_ss x = b on the facet tangents; the row-major LU is that of B_ss^T, hence 'T'.
    const int n = fsys_.n_sa();
    std::vector<double> x(b.begin(), b.begin() + n);
    if (n == 0) return x;
    for (const std::vector<int>& F : fsys_.sa_facets) project_sum_facet_vector(x, F);
    C_DGETRS('T', n, 1, const_cast<double*>(fold_->Bss_lu.data()), n, const_cast<int*>(fold_->Bss_piv.data()),
             x.data(), n);
    return x;
}

std::vector<double> AEffEngine::fon_rows(const std::vector<double>& Y, const std::vector<double>& span) const {
    std::vector<double> out = omega_dot(Y);
    if (!fold_) return out;
    // + Ueff_n w.
    const int n_b = fold_->n_b;
    if (n_b > 0 && !out.empty())
        C_DGEMV('N', fold_->n_sa, n_b, 1.0, const_cast<double*>(fold_->Ueff_n.data()), n_b,
                const_cast<double*>(span.data()), 1, 1.0, out.data(), 1);
    return out;
}

std::vector<SharedMatrix> AEffEngine::lagrangian_fock_B_block(
    const std::vector<std::vector<double>>& Ys, std::vector<std::vector<double>>* span) const {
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

    // 1e channel: class rows of the commutators [G, Yt] = G Yt - Yt G, per
    // column, formed row-only: the contiguous core block [0, Ncore_) from
    // G_tot_, the single row u = active_mo_[i] from G_act_[i].
    ScopedStage stage_alg(stages_, "grad_cg_algebra");
    for (int c = 0; c < nY; ++c) {
        double** Bp = Bs[c]->pointer(0);
        double** Yp = Yts[c]->pointer(0);
        if (Ncore_ > 0) {
            double** Gt = G_tot_->pointer(0);
            C_DGEMM('N', 'N', Ncore_, nmo, nmo, 1.0, Gt[0], nmo, Yp[0], nmo, 1.0, Bp[0], nmo);
            C_DGEMM('N', 'N', Ncore_, nmo, nmo, -1.0, Yp[0], nmo, Gt[0], nmo, 1.0, Bp[0], nmo);
        }
        for (int i = 0; i < n_active_; ++i) {
            const int u = active_mo_[i];
            double** Gp = G_act_[i]->pointer(0);
            C_DGEMV('T', nmo, nmo, 1.0, Yp[0], nmo, Gp[u], 1, 1.0, Bp[u], 1);
            C_DGEMV('T', nmo, nmo, -1.0, Gp[0], nmo, Yp[u], 1, 1.0, Bp[u], 1);
        }
    }

    // 2e channel. The rotation-induced density of microstate L, spin s is
    // W^{Y,s}_L = Ca Yt N^s_L Ca^T = B_core + sum_i n^s_{L,i} B_i with
    // B_core = (Ca Yt)[:,core] Ca[:,core]^T and B_i = (Ca Yt)[:,a_i] Ca[:,a_i]^T,
    // since every microstate occupation is 0/1 over the same orbital set. J and
    // the exchange are linear, so ONE RowJK round over the (1 + Na) class
    // densities per column serves every (L, spin); the microstate weights fold
    // the occupied rows after:
    //   I_tot    = 8 S0 J[B_core] + 4 sum_i S1_i J[B_i]
    //              - (2 S0 X[B_core] + sum_i S1_i X[B_i])          (core rows)
    //   I_act[i] = 4 S1_i J[B_core] + 2 sum_j S2_ij J[B_j]
    //              - (S1_i X[B_core] + sum_j T2_ij X[B_j])         (row Ncore + i)
    //   S0, S1, S2, T2 the pattern sums of the SA ensemble (members), X[B] the
    //   exchange rows at the policy's fractions (RowJK), J of the symmetric
    //   part R = B + B^T is 2 J[B].
    // The f_xc kernel differs per L; its trial densities C_L (R_core + sum_i
    // n^s_{L,i} R_i) are never formed in the AO basis: one grid sweep over the
    // MO values of (Ca Yt)[:, occ] returns the class-weighted MO rows directly.
    {
        const SharedMatrix& Ca = reel_.Ca_fock_transform;
        const bool use_k = use_x_;
        const bool has_core = Ncore_ > 0;
        const int p_act0 = has_core ? 1 : 0;    // class index of active 0
        const double S0 = S0_;
        const std::vector<double>& S1 = S1_;
        const std::vector<double>& S2 = S2_;
        const std::vector<double>& T2 = T2_;

        // Rotated window orbitals (Ca Yt)[:, 0:n_p) per column: the class densities and
        // the f_xc trial densities read those columns only.
        const int n_p = Ncore_ + n_active_;
        std::vector<SharedMatrix> CYs(static_cast<size_t>(nY));
        for (int c = 0; c < nY; ++c) {
            CYs[c] = std::make_shared<Matrix>("CY", nso_, n_p);
            C_DGEMM('N', 'N', nso_, n_p, nmo, 1.0, Ca->pointer(0)[0], nmo, Yts[c]->pointer(0)[0], nmo, 0.0,
                    CYs[c]->pointer(0)[0], n_p);
        }
        stage_alg.release();
        std::vector<std::vector<SharedMatrix>> rows_J;
        std::vector<std::vector<SharedMatrix>> rows_K;
        {
            ScopedStage stage_jk(stages_, "grad_cg_jk");
            row_jk_->column_rows(CYs, rows_J, rows_K);
        }

        // f_xc kernel rows per column, grid-direct: the trial density of (L, s) is
        // C_L (CY N^s_L Ca_occ^T + transpose); rows_xc[c] holds the occupied MO rows
        // of the class-weighted response (core rows: both spins; active row i:
        // spin-resolved occupation).
        std::vector<SharedMatrix> rows_xc;
        if (kernel_xc_) {
            ScopedStage stage_xc(stages_, "grad_cg_xc");
            std::vector<xc::ResponseColumn> xc_cols(static_cast<size_t>(nY));
            for (int c = 0; c < nY; ++c) {
                xc_cols[c].w = w_sa_;
                xc_cols[c].CY_occ = CYs[c];
            }
            xc_->compute_response(set_, xc_cols, memo_.get(), rows_xc);
        }

        // Environment rows per column: the SA density change of the rotation is
        //   X = CY F C_occ^T + transpose,  F = diag(f_u)  (2 B_core + sum_i f_i B_i, symmetrized),
        // and its rows are f_u (C_occ^T (K X) C)[u, :]; one kernel call per term for all columns.
        // With span, also the span image g(K X) of each column from the same call.
        std::vector<SharedMatrix> rows_env;
        if (env_) {
            ScopedStage stage_env(stages_, "grad_cg_env");
            EnvRows er = env_response(
                env_->frame, nY,
                [&](int c) {
                    auto X = std::make_shared<Matrix>("X", nso_, nso_);
                    double** Xp = X->pointer(0);
                    C_DGEMM('N', 'T', nso_, nso_, n_p, 1.0, CYs[c]->pointer(0)[0], n_p,
                            env_window_->pointer(0)[0], n_p, 0.0, Xp[0], nso_);
                    for (int mu = 0; mu < nso_; ++mu) {
                        Xp[mu][mu] *= 2.0;
                        for (int nu = 0; nu < mu; ++nu) Xp[mu][nu] = Xp[nu][mu] = Xp[mu][nu] + Xp[nu][mu];
                    }
                    return X;
                },
                span != nullptr);
            ++env_calls_;
            env_densities_ += nY;
            rows_env = std::move(er.rows);
            if (span) {
                span->resize(static_cast<size_t>(nY));
                for (int c = 0; c < nY; ++c) (*span)[c] = std::move(er.act[c]);
            }
        }

        // Class fold on the occupied rows per column: rows [0, Ncore) of I_tot,
        // row Ncore + i of I_act[i], as DAXPY sweeps over the stored class rows.
        ScopedStage stage_fold(stages_, "grad_cg_algebra");
        const size_t n_core = static_cast<size_t>(Ncore_) * nmo;
        auto rows = std::make_shared<Matrix>("rows", Ncore_ + n_active_, nmo);
        double** Rp = rows->pointer(0);
        for (int c = 0; c < nY; ++c) {
            rows->zero();
            auto fold = [&](int k, double w_core_J, double w_core_K,
                            const std::vector<double>& w_act_J, const std::vector<double>& w_act_K) {
                double** Jr = rows_J[c][k]->pointer(0);
                if (has_core) C_DAXPY(n_core, w_core_J, Jr[0], 1, Rp[0], 1);
                for (int i = 0; i < n_active_; ++i)
                    C_DAXPY(nmo, w_act_J[i], Jr[Ncore_ + i], 1, Rp[Ncore_ + i], 1);
                if (!use_k) return;
                double** Kr = rows_K[c][k]->pointer(0);
                if (has_core) C_DAXPY(n_core, w_core_K, Kr[0], 1, Rp[0], 1);
                for (int i = 0; i < n_active_; ++i)
                    C_DAXPY(nmo, w_act_K[i], Kr[Ncore_ + i], 1, Rp[Ncore_ + i], 1);
            };
            std::vector<double> wJ(static_cast<size_t>(n_active_));
            std::vector<double> wK(static_cast<size_t>(n_active_));
            if (has_core) {
                for (int i = 0; i < n_active_; ++i) {
                    wJ[i] = 4.0 * S1[i];
                    wK[i] = -S1[i];
                }
                fold(0, 8.0 * S0, -2.0 * S0, wJ, wK);
            }
            for (int j = 0; j < n_active_; ++j) {
                for (int i = 0; i < n_active_; ++i) {
                    const size_t ij = static_cast<size_t>(i) * n_active_ + j;
                    wJ[i] = 2.0 * S2[ij];
                    wK[i] = -T2[ij];
                }
                fold(p_act0 + j, 4.0 * S1[j], -S1[j], wJ, wK);
            }
            // f_xc kernel rows: already class-weighted MO rows (core: both spins;
            // active row i: spin-resolved occupation).
            if (kernel_xc_) rows->add(rows_xc[c]);
            if (env_) rows->add(rows_env[c]);

            double** Bp = Bs[c]->pointer(0);
            for (int u = 0; u < nmo; ++u) {
                if (cls_[u] == 0) {
                    C_DAXPY(nmo, 1.0, Rp[u], 1, Bp[u], 1);
                } else if (cls_[u] == 1) {
                    C_DAXPY(nmo, 1.0, Rp[Ncore_ + act_order_[u]], 1, Bp[u], 1);
                }
            }
        }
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

namespace {

// Orbital classes by the occupations over the microstates L that a pattern of the book weights: p and q are
// in one class when n^s_Lp = n^s_Lq for every such L and both spins s (core n = 1, virtual n = 0).
std::vector<int> occupation_classes(const FockPatternBook& book, const studio::Cassette& sa_cassette, int nmo,
                                    int Ncore, const std::vector<int>& active_mo_indices) {
    const int n_active = static_cast<int>(active_mo_indices.size());
    std::vector<std::vector<int>> occ(static_cast<size_t>(n_active));  // occ[i] = (n^a_Li, n^b_Li) over L
    for (int L = 0; L < sa_cassette.n_total_microstates(); ++L) {
        if (std::all_of(book.W.begin(), book.W.end(), [L](const std::vector<double>& W) { return W[L] == 0.0; }))
            continue;
        const auto& m = sa_cassette.microstate(L);
        for (int i = 0; i < n_active; ++i) {
            occ[i].push_back(m.alpha[i]);
            occ[i].push_back(m.beta[i]);
        }
    }
    std::vector<int> cls(static_cast<size_t>(nmo), 1);  // 0 core, 1 virtual, 2 + i the string of active i
    for (int c = 0; c < Ncore; ++c) cls[c] = 0;
    for (int i = 0; i < n_active; ++i) {
        auto all = [&](int n) { return std::all_of(occ[i].begin(), occ[i].end(), [n](int o) { return o == n; }); };
        const int first = static_cast<int>(std::find(occ.begin(), occ.end(), occ[i]) - occ.begin());
        cls[active_mo_indices[i]] = all(1) ? 0 : all(0) ? 1 : 2 + first;
    }
    return cls;
}

}  // namespace

SaJacobian::SaJacobian(const studio::Cassette& sa_cassette, const studio::Reel& reel, const SharedMatrix& H,
                       const std::vector<double>& E_L, EnvFrame env, const scf::FockExchangePolicy& pol, int Ncore,
                       const std::vector<int>& active_mo_indices,
                       const std::array<double, studio::kMaxGen>& fon_floor, double fon_margin, psi::JK& jk,
                       xc::MicrostateXC* xc)
    : xc_(xc) {
    const SharedMatrix& Ca = reel.Ca_fock_transform;
    const int n_active = sa_cassette.n_active_orbitals();

    studio::grad::GradDeck deck{};
    deck.sa_vars = studio::grad::sa_fon_vars(sa_cassette);
    if (!env.terms.empty())
        env_ = std::make_unique<EnvKernel>(build_env_kernel(std::move(env), deck, sa_cassette, reel.fon_state));
    fsys_ = build_fon_system(deck, sa_cassette, {}, reel.fon_state, E_L, fon_floor, fon_margin, env_.get());
    FockPatternBook book = build_fock_patterns(fsys_, sa_cassette, {}, reel, {}, {});
    rot_ = make_rotation_space(occupation_classes(book, sa_cassette, Ca->colspi()[0], Ncore, active_mo_indices));
    const FockCacheMO cache = build_fock_cache_mo(reel, H, pol, Ncore);

    // XC part: the AO class matrices of the SA pattern, the class rows of the Omega patterns and the f_xc memo
    // of the SA-weighted microstates from one sweep.
    xc::MicrostateSet set;
    std::shared_ptr<xc::MicrostateKernelMemo> memo;
    if (xc_) {
        set = xc::cassette_microstate_set(sa_cassette, Ca, Ncore, n_active);
        xc_->reserve_chi_cache(set, xc::sweep_budget().memo_doubles);
        std::vector<xc::FockPattern> patterns(book.W.size());
        for (size_t p = 0; p < book.W.size(); ++p) patterns[p].W = book.W[p];
        patterns[book.sa_full].output = xc::FockPattern::Output::Ao;
        const std::vector<double>& C_sa = book.W[book.sa_full];
        std::vector<char> memo_key(C_sa.size(), 0);
        for (size_t L = 0; L < C_sa.size(); ++L) memo_key[L] = C_sa[L] != 0.0;
        const xc::SweepBudget budget = xc::sweep_budget();
        xc::PatternResult pr = xc_->compute_patterns(set, patterns, memo_key, budget.memo_doubles, budget.key_doubles);
        book.ao_xc = std::move(pr.ao[book.sa_full]);
        book.rows = std::move(pr.rows);
        memo = std::move(pr.memo);
    }
    engine_ = std::make_unique<AEffEngine>(rot_, fsys_, sa_cassette, reel, pol, Ncore, active_mo_indices, jk, xc_,
                                           book, cache, std::move(set), env_.get(), /*release_source=*/false);
    engine_->set_memo(std::move(memo));

    // gt = g - Om^T H_nn^{-1} g_n.
    gt_ = engine_->gradient();
    Gam_ = rotation_rows(rot_, gt_, Ncore + n_active, Ca->colspi()[0]);
    const std::vector<double> x = engine_->fon_solve(fsys_.g_n);
    for (int v = 0; v < fsys_.n_sa(); ++v) C_DAXPY(rot_.n(), -x[v], engine_->omega_row(v).data(), 1, gt_.data(), 1);
}

SaJacobian::~SaJacobian() {
    if (xc_) xc_->release_chi_cache();
}

std::vector<double> SaJacobian::apply(const std::vector<double>& Y) const {
    std::vector<SharedMatrix> B;
    std::vector<double> out = std::move(engine_->apply_block({Y}, B).front());
    add_commutator(rot_, 0.5, rotation_rows(rot_, Y, Gam_->rowdim(), Gam_->coldim()), Gam_, out);
    return out;
}

void AEffEngine::add_carrier_kernel_block(std::vector<XResult>& xrs,
                                          const std::vector<SharedMatrix>& M_outs) const {
    const size_t nT = xrs.size();
    const size_t na2 = static_cast<size_t>(n_active_) * n_active_;

    // Per target, its f_xc kernel column: the nonzero symmetric (L, spin)
    // aggregates S^{L,s} of its Fock carriers (the densities R^s = D + D^T in
    // the active MO basis).
    std::vector<xc::ResponseColumn> xc_cols(nT);
    std::vector<bool> has_fock(nT, false);
    std::vector<bool> has_eri(nT, false);
    bool any = false;
    for (size_t t = 0; t < nT; ++t) {
        xc_cols[t].carriers = xrs[t].carriers.fock;
        has_fock[t] = !xc_cols[t].carriers.empty();
        has_eri[t] = xrs[t].carriers.any_eri();
        any = any || has_eri[t] || has_fock[t];
    }
    if (!any) return;

    const bool use_k = use_x_;   // no exchange term in the policy: no exchange rows

    // Every carrier density is a combination of the active pair densities
    // E_pq = C_p C_q^T: a Fock slot (L, s) aggregates to D^{(L,s)} =
    // sum_terms w C_s C_r^T = sum_pq A_pq E_pq, and an ERI weight reads
    // J(E_rs). J and the exchange are linear, so ONE RowJK pair round over the
    // P = Na (Na + 1) / 2 canonical pairs (p <= q; J(E_qp) = J(E_pq),
    // K(E_qp) = K(E_pq)^T) serves every target, and the consumers below read
    // only occupied MO rows:
    //   Jrows[k] = Cocc^T J(E_k) Ca,   Krows[k] = Cocc^T X(E_k) Ca,
    // X the symmetrized exchange at the policy's fractions (for a range-separated
    // term the exact response to E_pq + E_qp, whose fitted kernel need not be
    // symmetric under bra/ket exchange).
    const int P = n_active_ * (n_active_ + 1) / 2;
    auto pair_of = [&](int p, int q) { return pair_index(std::min(p, q), std::max(p, q), n_active_); };
    std::vector<SharedMatrix> Jrows;
    std::vector<SharedMatrix> Krows;
    {
        ScopedStage stage_jk(stages_, "grad_rhs_jk");
        row_jk_->pair_rows(Jrows, Krows);
    }

    // f_xc kernel rows of the carrier densities, grid-direct, at each
    // carrier's own microstate density; rows_xc[t] holds the occupied MO rows
    // of the class-weighted response (core rows: both spins; active row i:
    // spin-resolved occupation).
    std::vector<SharedMatrix> rows_xc;
    if (kernel_xc_) {
        ScopedStage stage_xc(stages_, "grad_rhs_xc");
        xc_->compute_response(set_, xc_cols, memo_.get(), rows_xc);
    }

    auto core_rows = std::make_shared<Matrix>("cr2", std::max(Ncore_, 1), nmo_);
    std::vector<std::vector<double>> act_rows(static_cast<size_t>(n_active_));
    std::vector<std::vector<double>> eri_rows(static_cast<size_t>(n_active_));
    for (int i = 0; i < n_active_; ++i) {
        act_rows[i].assign(static_cast<size_t>(nmo_), 0.0);
        eri_rows[i].assign(static_cast<size_t>(nmo_), 0.0);
    }
    std::vector<double> wJ_core(static_cast<size_t>(P));
    std::vector<double> wK_core(static_cast<size_t>(P));
    std::vector<std::vector<double>> wJ_act(static_cast<size_t>(n_active_));
    std::vector<std::vector<double>> wK_act(static_cast<size_t>(n_active_));

    for (size_t t = 0; t < nT; ++t) {
        if (!has_fock[t] && !has_eri[t]) continue;
        std::vector<double>& X = xrs[t].X;
        const SharedMatrix& M_out = M_outs[t];

        // Fock-carrier channel: per slot (L, s), I = 4 J(D) - X(D) on the core
        // rows and 2 (na_i + nb_i) J(D) - n^s_i X(D) on active row i, with
        // J(D) = sum_k w_k J(E_k), X(D) = sum_k w_k X(E_k) (the exchange rows
        // at the policy's fractions), w_k = A_pq (p < q), A_pp / 2. The pair weights
        // are summed over the target's slots first; the rows follow as one
        // DAXPY sweep over the stored pair rows.
        if (has_fock[t]) {
            std::fill(wJ_core.begin(), wJ_core.end(), 0.0);
            std::fill(wK_core.begin(), wK_core.end(), 0.0);
            for (int i = 0; i < n_active_; ++i) {
                wJ_act[i].assign(static_cast<size_t>(P), 0.0);
                wK_act[i].assign(static_cast<size_t>(P), 0.0);
            }
            for (const xc::ResponseColumn::Carrier& car : xc_cols[t].carriers) {
                // sa_cassette dispatches the full global-L space (catalog + extras).
                const auto& m = sa_cassette_.microstate(car.L);
                for (int p = 0; p < n_active_; ++p) {
                    for (int q = p; q < n_active_; ++q) {
                        const double a = car.A[static_cast<size_t>(p) * n_active_ + q];
                        if (a == 0.0) continue;
                        const double w = (p == q) ? 0.5 * a : a;
                        const int k = pair_index(p, q, n_active_);
                        wJ_core[k] += 4.0 * w;
                        wK_core[k] += w;
                        for (int i = 0; i < n_active_; ++i) {
                            const double na = m.alpha[i];
                            const double nb = m.beta[i];
                            wJ_act[i][k] += 2.0 * (na + nb) * w;
                            wK_act[i][k] += ((car.spin == 0) ? na : nb) * w;
                        }
                    }
                }
            }
            core_rows->zero();
            for (int i = 0; i < n_active_; ++i)
                std::fill(act_rows[i].begin(), act_rows[i].end(), 0.0);
            for (int k = 0; k < P; ++k) {
                double** Jr = Jrows[k]->pointer(0);
                double** Kr = use_k ? Krows[k]->pointer(0) : nullptr;
                for (int u = 0; u < Ncore_; ++u) {
                    C_DAXPY(nmo_, wJ_core[k], Jr[u], 1, core_rows->pointer(0)[u], 1);
                    if (use_k) C_DAXPY(nmo_, -wK_core[k], Kr[u], 1, core_rows->pointer(0)[u], 1);
                }
                for (int i = 0; i < n_active_; ++i) {
                    C_DAXPY(nmo_, wJ_act[i][k], Jr[Ncore_ + i], 1, act_rows[i].data(), 1);
                    if (use_k) C_DAXPY(nmo_, -wK_act[i][k], Kr[Ncore_ + i], 1, act_rows[i].data(), 1);
                }
            }
            // f_xc kernel of the carrier densities at each carrier's own
            // microstate density: class-weighted MO rows of that L's
            // occupation pattern, already summed over the target's carriers.
            if (kernel_xc_) {
                double** xr = rows_xc[t]->pointer(0);
                for (int u = 0; u < Ncore_; ++u)
                    C_DAXPY(nmo_, 1.0, xr[u], 1, core_rows->pointer(0)[u], 1);
                for (int i = 0; i < n_active_; ++i)
                    C_DAXPY(nmo_, 1.0, xr[Ncore_ + i], 1, act_rows[i].data(), 1);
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
                for (int u = 0; u < Ncore_; ++u) C_DAXPY(nmo_, 0.5, core_rows->pointer(0)[u], 1, Mo[u], 1);
                for (int i = 0; i < n_active_; ++i)
                    C_DAXPY(nmo_, 0.5, act_rows[i].data(), 1, Mo[active_mo_[i]], 1);
            }
        }

        // ERI-weight channel: rotation entries of (p,q|r,s) read MO elements
        // of J(C_x C_y^T) -- delta positions p/q via J(E_rs), r/s via J(E_pq).
        // (v,q|r,s) = [J(E_rs)]_MO[v,q] exactly: J of the one-sided pair
        // density reproduces the single Mulliken ERI, no doubling; J_MO is
        // symmetric, so column q is the stored active row q. The weighted rows
        // gather on the target's active rows first; crew-row M_out takes 0.5 x,
        // absolute X takes -2 x 0.5 = -1 x antisym.
        if (has_eri[t]) {
            for (int i = 0; i < n_active_; ++i) std::fill(eri_rows[i].begin(), eri_rows[i].end(), 0.0);
            const double* W = xrs[t].carriers.eri_W.data();
            for (size_t pq = 0; pq < na2; ++pq) {
                const int p = static_cast<int>(pq) / n_active_;
                const int q = static_cast<int>(pq) % n_active_;
                double** Jpq = Jrows[pair_of(p, q)]->pointer(0);
                for (size_t rs = 0; rs < na2; ++rs) {
                    const double w = W[pq * na2 + rs];
                    if (w == 0.0) continue;
                    const int r = static_cast<int>(rs) / n_active_;
                    const int s = static_cast<int>(rs) % n_active_;
                    double** Jrs = Jrows[pair_of(r, s)]->pointer(0);
                    C_DAXPY(nmo_, w, Jrs[Ncore_ + q], 1, eri_rows[p].data(), 1);
                    C_DAXPY(nmo_, w, Jrs[Ncore_ + p], 1, eri_rows[q].data(), 1);
                    C_DAXPY(nmo_, w, Jpq[Ncore_ + s], 1, eri_rows[r].data(), 1);
                    C_DAXPY(nmo_, w, Jpq[Ncore_ + r], 1, eri_rows[s].data(), 1);
                }
            }
            auto R_at = [&](int u, int v) -> double {
                return (cls_[u] == 1) ? eri_rows[act_order_[u]][v] : 0.0;
            };
            for (int tt = 0; tt < rot_.n(); ++tt) {
                const auto& pq = rot_.pairs[tt];
                X[tt] -= R_at(pq.first, pq.second) - R_at(pq.second, pq.first);
            }
            if (M_out) {
                double** Mo = M_out->pointer(0);
                for (int i = 0; i < n_active_; ++i)
                    C_DAXPY(nmo_, 0.5, eri_rows[i].data(), 1, Mo[active_mo_[i]], 1);
            }
        }
    }
}

namespace {
/// Diagnostics of one target in the shared-subspace solve: its applies and the
/// Rayleigh-quotient range of its search directions (a negative quotient marks
/// a saddle-type SA solution). Never feeds a convergence decision.
struct TargetTrace {
    int applies = 0;
    double lam_min = 0.0, lam_max = 0.0;
    bool lam_seen = false;
    bool saddle_reported = false;
};

/// The "key = value" lines of `text` as trimmed (key, value) pairs; a line with an empty key
/// continues the value above on a new line; lines without '=' are skipped.
std::vector<std::pair<std::string, std::string>> header_fields(const std::string& text) {
    auto trim = [](const std::string& s) {
        const size_t b = s.find_first_not_of(' ');
        if (b == std::string::npos) return std::string();
        return s.substr(b, s.find_last_not_of(' ') - b + 1);
    };
    std::vector<std::pair<std::string, std::string>> out;
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        const size_t eq = line.find('=');
        if (eq == std::string::npos) continue;
        std::string key = trim(line.substr(0, eq)), value = trim(line.substr(eq + 1));
        if (key.empty() && !out.empty())
            out.back().second += "\n" + value;
        else
            out.emplace_back(std::move(key), std::move(value));
    }
    return out;
}

}  // namespace

std::vector<std::vector<double>> solve_gcr_block(
    const AEffEngine& A,
    const std::vector<std::vector<double>>& RHSs,
    double tol, int max_iter,
    std::vector<int>& n_applies,
    std::vector<double>& resid_norms,
    std::vector<SharedMatrix>& Bs,
    int& n_rounds,
    int print_lvl,
    int reks_debug,
    const std::string& header) {
    const int nT = static_cast<int>(RHSs.size());
    n_rounds = 0;
    n_applies.assign(static_cast<size_t>(nT), 0);
    resid_norms.assign(static_cast<size_t>(nT), 0.0);
    Bs.assign(static_cast<size_t>(nT), SharedMatrix{});
    std::vector<std::vector<double>> Z(static_cast<size_t>(nT));
    if (nT == 0) return Z;
    const int n = static_cast<int>(RHSs[0].size());

    auto norm2 = [n](const std::vector<double>& v) {
        return std::sqrt(C_DDOT(n, v.data(), 1, v.data(), 1));
    };
    const double eps = std::numeric_limits<double>::epsilon();
    // Explicit-residual floor (apply roundoff ~eps |A| |Z_t|): target t closes
    // at max(thresh_t, floor_t), floor_t = c_floor eps anorm |Z_t|,
    // anorm = max(dmax, max |A d| over unit search directions).
    const double c_floor = 10.0;
    // eta_dep = min(1e-2, c_floor eps / tol): dependence threshold of the proposals within a
    // round, and the bound 1 / eta_dep on the amplification spread of the preconditioner.
    const double eta_dep = std::min(1.0e-2, c_floor * eps / tol);
    // Jacobi preconditioner d_i = r_i / max(diag_i, f) on the |diagonal| of the 1e + Schur channels,
    // f = eta_dep dmax, dmax = max diag_i (the initial estimate of |A_eff|): max / min amplification
    // <= 1 / eta_dep.
    std::vector<double> dpre = A.diagonal();
    const double dmax = dpre.empty() ? 1.0 : *std::max_element(dpre.begin(), dpre.end());
    if (dmax == 0.0) throw PSIEXCEPTION("REKS CP-REKS: zero preconditioner diagonal.");
    const double pre_floor = eta_dep * dmax;
    int n_floored = 0;
    for (double& d : dpre) {
        if (d < pre_floor) ++n_floored;
        d = std::max(d, pre_floor);
    }
    double anorm = dmax;

    // Solve A Z = -RHS per target: b_t = -RHS_t, residual r_t = b_t - A Z_t;
    // a zero RHS is solved by Z = 0 without entering the loop.
    std::vector<std::vector<double>> b(static_cast<size_t>(nT)), R(static_cast<size_t>(nT));
    std::vector<double> thresh(static_cast<size_t>(nT), 0.0), rhs_norm(static_cast<size_t>(nT), 0.0);
    std::vector<double> rfloor(static_cast<size_t>(nT), 0.0);
    std::vector<char> live(static_cast<size_t>(nT), 0);
    for (int t = 0; t < nT; ++t) {
        Z[t].assign(static_cast<size_t>(n), 0.0);
        b[t].assign(static_cast<size_t>(n), 0.0);
        for (int i = 0; i < n; ++i) b[t][i] = -RHSs[t][i];
        rhs_norm[t] = norm2(b[t]);
        if (rhs_norm[t] < 1e-14) continue;
        live[t] = 1;
        thresh[t] = tol * std::max(1.0, rhs_norm[t]);
        R[t] = b[t];
    }
    auto active_targets = [&]() {
        std::vector<int> act;
        for (int t = 0; t < nT; ++t)
            if (live[t] && norm2(R[t]) > std::max(thresh[t], rfloor[t])) act.push_back(t);
        return act;
    };

    // Shared search space: rows of P (directions) and Q = A P (orthonormal
    // images), flat [m][n]. From the cycle start (Z0_t, R0_t), every target's
    // Z_t = Z0_t + sum_j (q_j . R0_t) p_j is its least-squares solution over
    // Z0_t + span{p_j}; R_t is the matching residual.
    std::vector<double> P, Q;
    std::vector<double> p_norm;  ///< |p_j| of the stored directions
    int m = 0;
    // chain[t]: source of target t's next proposal, M = diag(dpre):
    // -1 -> M^{-1} R_t, j >= 0 -> M^{-1} q_j, -2 -> none.
    std::vector<int> chain(static_cast<size_t>(nT), -1);
    // Projects q onto the complement of span{Q} (twice: classical
    // reorthogonalization), moving d by the same coefficients on P so that
    // q = A d stays exact. Returns cp = sum_j |c_j| |p_j| over both passes: the
    // moved d = d0 - P^T c is formed from vectors of total norm 1 + cp.
    auto orthogonalize = [&](std::vector<double>& d, std::vector<double>& q) {
        double cp = 0.0;
        if (m == 0) return cp;
        std::vector<double> c(static_cast<size_t>(m));
        for (int pass = 0; pass < 2; ++pass) {
            C_DGEMV('N', m, n, 1.0, Q.data(), n, q.data(), 1, 0.0, c.data(), 1);
            C_DGEMV('T', m, n, -1.0, Q.data(), n, c.data(), 1, 1.0, q.data(), 1);
            C_DGEMV('T', m, n, -1.0, P.data(), n, c.data(), 1, 1.0, d.data(), 1);
            for (int j = 0; j < m; ++j) cp += std::abs(c[j]) * p_norm[j];
        }
        return cp;
    };
    auto clear_space = [&]() {
        P.clear();
        Q.clear();
        p_norm.clear();
        m = 0;
        std::fill(chain.begin(), chain.end(), -1);
    };

    // Settings (header fields and the solver's own, one key column), then the
    // convergence table: one row per round, rule as wide as its header line.
    const auto start = std::chrono::steady_clock::now();
    const std::string table_head = [] {
        std::string h;
        report::append_printf(h, "%4s  %12s  %12s  %7s  %9s", "Iter", "Mean |R|", "Max |R|",
                              "Remain", "Time [s]");
        return h;
    }();
    const std::string rule = report::table_rule(static_cast<int>(table_head.size()));
    if (print_lvl) {
        auto fields = header_fields(header);
        std::string conv;
        report::append_printf(conv, "%.3e", tol);
        fields.emplace_back("Maxiter", std::to_string(max_iter));
        fields.emplace_back("Convergence", conv);
        fields.emplace_back("Orbital rotations", std::to_string(n));
        // Key/value lines on the Setup grid; a long value wraps under the value column.
        std::string buf = "\n  ==> Coupled-perturbed REKS (CP-REKS, Z-vector) solver <==\n\n";
        for (const auto& f : fields) report::append_key_value(buf, f.first, f.second);
        buf += "\n      " + table_head + "\n" + rule;
        outfile->Printf("%s", buf.c_str());
    }

    std::vector<TargetTrace> tr(static_cast<size_t>(nT));
    int round = 0, applies = 0, explicit_applies = 0, dropped = 0;
    bool stalled = false;
    while (true) {
        std::vector<int> act = active_targets();
        if (act.empty() || stalled) {
            // Explicit residuals of every live target from one batched apply
            // of the solutions: B(Z_t), the reported norm and the roundoff
            // floor. If a target's explicit residual is above
            // max(thresh, floor), every live target goes on from its explicit
            // residual in a fresh search space. Also after a round that
            // accepted no direction over a nonempty search space.
            stalled = false;
            std::vector<std::vector<double>> Zl;
            std::vector<int> lt;
            for (int t = 0; t < nT; ++t)
                if (live[t]) {
                    Zl.push_back(Z[t]);
                    lt.push_back(t);
                }
            if (lt.empty()) break;
            std::vector<SharedMatrix> Bl;
            const auto AZ = A.apply_block(Zl, Bl);
            applies += static_cast<int>(lt.size());
            explicit_applies += static_cast<int>(lt.size());
            double max_r = 0.0;
            for (size_t k = 0; k < lt.size(); ++k) {
                const int t = lt[k];
                ++tr[t].applies;
                for (int i = 0; i < n; ++i) R[t][i] = b[t][i] - AZ[k][i];
                resid_norms[t] = norm2(R[t]);
                rfloor[t] = c_floor * eps * anorm * norm2(Z[t]);
                max_r = std::max(max_r, resid_norms[t]);
                Bs[t] = Bl[k];
            }
            act = active_targets();
            if (print_lvl > 1)
                outfile->Printf("      (explicit residuals: max |R| = %.3e, %zu target(s) open)\n",
                                max_r, act.size());
            if (act.empty()) break;
            clear_space();
        }
        if (round >= max_iter) {
            double max_r = 0.0, max_th = 0.0;
            for (int t : act) {
                max_r = std::max(max_r, norm2(R[t]));
                max_th = std::max(max_th, thresh[t]);
            }
            std::ostringstream msg;
            msg << std::scientific;
            msg.precision(3);
            msg << "REKS cpreks::solve_gcr_block: no convergence in " << max_iter
                << " rounds (n = " << n << ", " << act.size() << " target(s) open, max |R| = "
                << max_r << " against threshold " << max_th << ").";
            throw PSIEXCEPTION(msg.str());
        }

        // Per open target one unit-normalized proposal d = M^{-1} v / |M^{-1} v|, v = R_t or q_j
        // per chain[t], orthogonalized against the proposals of this round; a dependent proposal
        // (remainder <= eta_dep) is dropped and its target rides on the others' directions.
        // A target the last round did not move (A_eff indefinite, R_t . A M^{-1} R_t = 0, so
        // M^{-1} R_t lies in span{P}) proposes M^{-1} q_j of its last image (Arnoldi step),
        // or nothing if it has none.
        std::vector<std::vector<double>> D;
        std::vector<int> proposer;
        for (int t : act) {
            if (chain[t] == -2) continue;
            const double* v = chain[t] < 0 ? R[t].data() : &Q[static_cast<size_t>(chain[t]) * n];
            std::vector<double> d(static_cast<size_t>(n));
            for (int i = 0; i < n; ++i) d[i] = v[i] / dpre[i];
            C_DSCAL(n, 1.0 / norm2(d), d.data(), 1);
            for (int pass = 0; pass < 2; ++pass)
                for (const auto& dj : D)
                    C_DAXPY(n, -C_DDOT(n, dj.data(), 1, d.data(), 1), dj.data(), 1, d.data(), 1);
            const double rem = norm2(d);
            if (rem <= eta_dep) {
                ++dropped;
                continue;
            }
            C_DSCAL(n, 1.0 / rem, d.data(), 1);
            D.push_back(std::move(d));
            proposer.push_back(t);
        }
        std::vector<SharedMatrix> Bd;
        std::vector<std::vector<double>> AD = A.apply_block(D, Bd);
        applies += static_cast<int>(D.size());

        int accepted = 0;
        std::fill(chain.begin(), chain.end(), -2);
        std::vector<double> moved2(static_cast<size_t>(nT), 0.0);  // |dR_t|^2 of the round
        for (size_t k = 0; k < D.size(); ++k) {
            const int t = proposer[k];
            TargetTrace& s = tr[t];
            ++s.applies;
            std::vector<double>& d = D[k];
            std::vector<double>& q = AD[k];
            // Rayleigh quotient of the unit direction (debug profile only).
            const double rq = C_DDOT(n, d.data(), 1, q.data(), 1);
            if (!s.lam_seen) {
                s.lam_min = s.lam_max = rq;
                s.lam_seen = true;
            } else {
                s.lam_min = std::min(s.lam_min, rq);
                s.lam_max = std::max(s.lam_max, rq);
            }
            if (rq < 0.0) s.saddle_reported = true;
            // The image of the moved direction d = d0 - P^T c carries the apply roundoff
            // c_floor eps anorm of the vectors it is formed from; a remainder within it is no
            // information (dependent on span{Q}, or a null direction):
            //   drop when |q - Q^T c| <= c_floor eps anorm (1 + sum_j |c_j| |p_j|).
            const double q0 = norm2(q);
            anorm = std::max(anorm, q0);
            const double cp = orthogonalize(d, q);
            const double nq = norm2(q);
            if (nq <= c_floor * eps * anorm * (1.0 + cp)) {
                ++dropped;
                continue;
            }
            C_DSCAL(n, 1.0 / nq, q.data(), 1);
            C_DSCAL(n, 1.0 / nq, d.data(), 1);
            P.insert(P.end(), d.begin(), d.end());
            Q.insert(Q.end(), q.begin(), q.end());
            p_norm.push_back(norm2(d));
            chain[t] = m;
            ++m;
            ++accepted;
            // Least-squares update of every live target along the new direction.
            for (int u = 0; u < nT; ++u) {
                if (!live[u]) continue;
                const double a = C_DDOT(n, R[u].data(), 1, q.data(), 1);
                if (a == 0.0) continue;
                C_DAXPY(n, a, d.data(), 1, Z[u].data(), 1);
                C_DAXPY(n, -a, q.data(), 1, R[u].data(), 1);
                moved2[u] += a * a;
            }
        }
        // Target t proposes from R_t again iff |dR_t| > eta_dep |R_t|.
        for (int t : act)
            if (std::sqrt(moved2[t]) > eta_dep * norm2(R[t])) chain[t] = -1;
        // No direction accepted: over a nonempty search space the round restarts from the
        // explicit residuals; over an empty one there is nothing left to try.
        if (accepted == 0 && m > 0) {
            stalled = true;
            ++round;
            continue;
        }
        if (accepted == 0) {
            double max_r = 0.0;
            for (int t : act) max_r = std::max(max_r, norm2(R[t]));
            std::ostringstream msg;
            msg << std::scientific;
            msg.precision(3);
            msg << "REKS cpreks::solve_gcr_block: no new search direction at round " << round + 1
                << " (every proposed direction is dependent on the search space or null on the scale"
                << " of A_eff; max |R| = "
                << max_r << " over " << act.size() << " open target(s)).";
            throw PSIEXCEPTION(msg.str());
        }
        ++round;

        if (print_lvl) {
            double sum_r = 0.0, max_r = 0.0;
            for (int t : act) {
                const double r = norm2(R[t]);
                sum_r += r;
                max_r = std::max(max_r, r);
            }
            outfile->Printf("      %4d  %12.3e  %12.3e  %7zu  %9.2f\n", round,
                            sum_r / static_cast<double>(act.size()), max_r,
                            active_targets().size(),
                            std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
                                .count());
        }
    }
    n_rounds = round;

    if (print_lvl) {
        int at_floor = 0;
        double max_floor_r = 0.0;
        for (int t = 0; t < nT; ++t)
            if (live[t] && resid_norms[t] > thresh[t]) {
                ++at_floor;
                max_floor_r = std::max(max_floor_r, resid_norms[t]);
            }
        outfile->Printf("%s      Z-vectors converged in %d iterations.\n", rule.c_str(), round);
        if (at_floor)
            outfile->Printf("      %d target(s) closed at the roundoff floor %g eps |A| |Z| (max |R| = %.3e).\n",
                            at_floor, c_floor, max_floor_r);
    }

    // Z-vector profile (reks_debug > 0): applies = columns of A_eff, rounds =
    // batched applies, the search-space dimension, the RHS Gram spectrum and
    // per target its applies, residual and crude curvature range.
    if (reks_debug > 0) {
        std::vector<double> gram(static_cast<size_t>(nT) * nT, 0.0);
        for (int i = 0; i < nT; ++i)
            for (int j = i; j < nT; ++j) {
                const double s = C_DDOT(n, RHSs[i].data(), 1, RHSs[j].data(), 1);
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
        outfile->Printf("    [PROF] applies total   = %d (search %d, explicit %d)\n",
                        applies, applies - explicit_applies, explicit_applies);
        outfile->Printf("    [PROF] search space    = %d directions (%d dropped)\n", m, dropped);
        outfile->Printf("    [PROF] preconditioner  = Jacobi; %d rows floored at %.3g\n", n_floored, pre_floor);
        outfile->Printf("    [PROF] RHS Gram rank   = %d / %d  (eval %.3e .. %.3e)\n",
                        grank, nT, gev.empty() ? 0.0 : gev[0], gmax);
        outfile->Printf("    [PROF] %4s %8s %8s %12s %12s %11s\n", "tgt",
                        "shape", "applies", "rhs_norm", "resid", "cond_est");
        for (int t = 0; t < nT; ++t) {
            const TargetTrace& s = tr[t];
            const double cond =
                (s.lam_seen && std::abs(s.lam_min) > 1e-300)
                    ? std::abs(s.lam_max / s.lam_min)
                    : 0.0;
            outfile->Printf("    [PROF] %4d %8s %8d %12.3e %12.3e %11.3e\n",
                            t, s.saddle_reported ? "saddle" : "min",
                            s.applies, rhs_norm[t], resid_norms[t], cond);
        }
        outfile->Printf("\n");
    }

    for (int t = 0; t < nT; ++t) {
        n_applies[t] = tr[t].applies;
        if (!Bs[t]) Bs[t] = std::make_shared<Matrix>("B_Z", A.nmo(), A.nmo());
    }
    return Z;
}

namespace {

// Class rows R (n_p x nmo, CrewRows layout) folded into a column's crew rows and absolute X:
// M += R, X[pq] += -2 (R[p][q] - R[q][p]) (virtual rows zero).
void fold_crew_rows(XResult& xr, const SharedMatrix& R, const RotationSpace& rot, const CrewRows& crew) {
    xr.M_value->add(R);
    for (int t = 0; t < rot.n(); ++t) {
        const auto& pq = rot.pairs[t];
        xr.X[t] += -2.0 * (crew.at(*R, pq.first, pq.second) - crew.at(*R, pq.second, pq.first));
    }
}

// dst += a src over the union of their (L, spin) Fock blocks and the ERI weights.
void add_carriers(CarrierAggregates& dst, const CarrierAggregates& src, double a) {
    if (src.fock.empty() && !src.any_eri()) return;
    const int na = src.n_active;
    const size_t na2 = static_cast<size_t>(na) * na;
    if (dst.n_active == 0) dst.allocate(na, {});
    for (const auto& car : src.fock) {
        auto it = std::lower_bound(dst.fock.begin(), dst.fock.end(), std::make_pair(car.L, car.spin),
                                   [](const xc::ResponseColumn::Carrier& c, const std::pair<int, int>& k) {
                                       return std::make_pair(c.L, c.spin) < k;
                                   });
        if (it == dst.fock.end() || it->L != car.L || it->spin != car.spin) {
            xc::ResponseColumn::Carrier blk;
            blk.L = car.L;
            blk.spin = car.spin;
            blk.A.assign(na2, 0.0);
            it = dst.fock.insert(it, std::move(blk));
        }
        C_DAXPY(na2, a, car.A.data(), 1, it->A.data(), 1);
    }
    if (src.any_eri()) C_DAXPY(dst.eri_W.size(), a, src.eri_W.data(), 1, dst.eri_W.data(), 1);
}

// Span coordinates of a symmetric active block: v[b(p, q)] = G_pq.
std::vector<double> span_coords(const std::vector<double>& G, int na) {
    std::vector<double> v(static_cast<size_t>(na) * (na + 1) / 2);
    block_to_span(G.data(), na, v.data(), 1);
    return v;
}

}  // namespace

std::vector<double> env_source_block(const studio::Cassette& sa_cassette, const std::vector<double>& W,
                                     const CarrierAggregates* carriers, const EnvFrame& frame) {
    // pattern_weights(W, W): sumV = 2 s, wJ[i] = 2 g_i.
    const int na = sa_cassette.n_active_orbitals();
    const size_t na2 = static_cast<size_t>(na) * na;
    const PatternWeights w = pattern_weights(sa_cassette, na, W, W);
    const double s = 0.5 * w.sumV;
    std::vector<double> G(na2, 0.0);
    for (int i = 0; i < na; ++i) G[static_cast<size_t>(i) * na + i] = 0.5 * w.wJ[i];
    if (frame.pol.diagonal) {
        for (int i = 0; i < na; ++i) G[static_cast<size_t>(i) * na + i] -= s * frame.pol.G[static_cast<size_t>(i) * na + i];
    } else {
        C_DAXPY(na2, -s, frame.pol.G.data(), 1, G.data(), 1);
    }
    if (carriers)
        for (const auto& car : carriers->fock) C_DAXPY(na2, 0.5, car.A.data(), 1, G.data(), 1);
    return G;
}

std::vector<std::vector<double>> env_source_coords(const FockPatternBook& book, const std::vector<XResult>& xrs,
                                                   const studio::Cassette& sa_cassette, const EnvFrame& frame) {
    const int na = sa_cassette.n_active_orbitals();
    std::vector<std::vector<double>> sigma(xrs.size());
    for (size_t t = 0; t < xrs.size(); ++t)
        sigma[t] = span_coords(env_source_block(sa_cassette, book.W[book.targets[t]], &xrs[t].carriers, frame), na);
    return sigma;
}

PolarizerFoldInput polarizer_setup(const studio::grad::GradDeck& deck,
                                   int cassette,
                                   int root,
                                   const FonSystem& fsys,
                                   const RotationSpace& rot,
                                   const studio::Cassette& si_cassette,
                                   const studio::Cassette& sa_cassette,
                                   const std::vector<studio::Cassette>& relax_pools,
                                   const std::vector<double>& dG_sa,
                                   const reks::SIResult& sir,
                                   const studio::Reel& reel,
                                   const EnvFrame& frame,
                                   const FockCacheMO& cache,
                                   const scf::FockExchangePolicy& pol,
                                   int Ncore,
                                   const std::vector<int>& active_mo_indices,
                                   const ActiveEriTiles& active_eri,
                                   double hf_exchange_fraction,
                                   double tol,
                                   double degen_tol) {
    const int n = sir.n_states;
    const int na = si_cassette.n_active_orbitals();
    const int n_b = na * (na + 1) / 2;
    const int n_sa = fsys.n_sa();
    const int s_c = si_cassette.sector();
    if (root < 0 || root >= sir.n_vec)
        throw PSIEXCEPTION("REKS cpreks::polarizer_setup: root " + std::to_string(root) + " of SI cassette " +
                           std::to_string(cassette) + " has no kept eigenvector.");
    const double* c = sir.coeffs.data() + static_cast<size_t>(root) * n;
    const double E_P = sir.energies[root];
    PolarizerFoldInput in;
    in.n_b = n_b;

    // Response variables of the cassette's sector in the flat order of assemble_Y: free SA, then relax.
    std::vector<int> to_flat;
    studio::grad::FonVarIndex index =
        sector_index(fsys.sa, s_c, sa_cassette.geminal_widths, reel.fon_state[s_c], 0, to_flat);
    for (int r = 0; r < fsys.n_relax(); ++r) {
        const FonVar& var = fsys.relax[r];
        if (var.s != s_c) continue;
        index.add(var.gen, var.g, var.comp);
        to_flat.push_back(n_sa + r);
    }

    // The final polarizer walk at c_P: Q, dQ over those variables, X.
    si::PolarizerFinalInputs fin;
    fin.index = &index;
    // The snapshot of sir.hamiltonian: the walk reads its e_cfg, inv_S and damped H_ij.
    fin.fons = &reel.fon_state[s_c];
    fin.active_eri = si::b50_live(hf_exchange_fraction) ? &active_eri : nullptr;
    const studio::SelectorPacks packs = studio::decode_selector_packs(cassette_view(si_cassette));
    si::PolarizerTables tab =
        si::polarizer_walk(reel, si_cassette, packs, sa_cassette, sir.hamiltonian, hf_exchange_fraction, c, &fin);
    in.Q = std::move(tab.Q);
    in.X = std::move(tab.X);
    const int n_rx = fsys.n_relax();
    in.dQ.assign(static_cast<size_t>(n_sa) * n_b, 0.0);
    std::vector<double> dQm(static_cast<size_t>(n_rx) * n_b, 0.0);
    for (int v = 0; v < tab.n_var; ++v) {
        const double* row = tab.dQ.data() + static_cast<size_t>(v) * n_b;
        double* dst = to_flat[v] < n_sa ? in.dQ.data() + static_cast<size_t>(to_flat[v]) * n_b
                                        : dQm.data() + static_cast<size_t>(to_flat[v] - n_sa) * n_b;
        std::copy(row, row + n_b, dst);
    }

    // Kernel images of the span (one env_response): rows, M, m.
    in.span = kernel_images(frame, KernelBasis::span(na), true);
    in.M.resize(static_cast<size_t>(n_b) * n_b);
    for (int b = 0; b < n_b; ++b)
        for (int a = 0; a < n_b; ++a) in.M[static_cast<size_t>(a) * n_b + b] = in.span.act[b][a];

    // Lambda0 = d c_P / d h_b and its range basis V (n x n_l, orthonormal; column-major = the row-major
    // V^T), T = V^T Lambda0.
    in.response =
        si::polarizer_response(si::SIRootView::of(sir), root, 1, in.Q, n_b, nullptr, in.M.data(), tol, degen_tol);
    in.Lambda0 = in.response.full();
    std::vector<double>().swap(in.response.lambda0);
    std::vector<double> L0cm(static_cast<size_t>(n) * n_b);
    for (int i = 0; i < n; ++i)
        for (int b = 0; b < n_b; ++b) L0cm[static_cast<size_t>(b) * n + i] = in.Lambda0[static_cast<size_t>(i) * n_b + b];
    OvRangeBasis V = range_basis(std::move(L0cm), n, n_b, [&](double r00) {
        return static_cast<double>(std::max(n, n_b)) * std::numeric_limits<double>::epsilon() * r00;
    });
    const int n_l = V.m;
    in.T.assign(static_cast<size_t>(n_l) * n_b, 0.0);
    if (n_l > 0)
        C_DGEMM('N', 'N', n_l, n_b, n, 1.0, const_cast<double*>(V.Q.data()), n, in.Lambda0.data(), n_b, 0.0,
                in.T.data(), n_b);

    // Fold deck: the transition columns [V_l, c_P] of the range basis (targets 0 .. n_l - 1, Y formed), then
    // [bra = ket = c_P] for the dES channel (target n_l, dS only).
    studio::grad::GradDeck fold_deck;
    fold_deck.catalog = deck.catalog;
    fold_deck.sa_vars = deck.sa_vars;
    fold_deck.relax_vars = deck.relax_vars;
    studio::grad::GradTarget tg;
    tg.cassette = cassette;
    tg.root = root;
    tg.c.assign(c, c + n);
    tg.E_m = E_P;
    for (int l = 0; l < n_l; ++l) {
        // V is column-major (ld n): its column l is contiguous.
        tg.c_bra.assign(V.Q.begin() + static_cast<size_t>(l) * n, V.Q.begin() + static_cast<size_t>(l + 1) * n);
        fold_deck.targets.push_back(tg);
    }
    std::vector<double>().swap(V.Q);
    tg.c_bra = tg.c;
    fold_deck.targets.push_back(tg);

    // Rank-deficient S: the SI eigenproblem is the retained pencil, P the projector on the retained S
    // eigenvectors; the transition columns [V_l, c_P] carry their rank-deficient term through the implicit slot of
    // assemble_Y, and the FON derivatives of the polarizer table read dP = T(dS) + T(dS)^T:
    //   dQ[v][b] += 2 Q_b^T T(dS_v) c_P,
    // the dES channel (dS_rows) of one fold-deck column per b with zero bra/ket weight and the explicit
    // rank-deficient factors of the bilinear (Q_b, c_P).
    const bool truncated = sir.s_rank < n && !sir.s_evals.empty();
    if (truncated) {
        // x-columns Q_b (n x n_b), the one z-column c_P; column b owns the bilinear (Q_b, c_P).
        std::vector<RdBilinear> bil(static_cast<size_t>(n_b));
        std::vector<int> col_end(static_cast<size_t>(n_b));
        for (int b = 0; b < n_b; ++b) {
            bil[b] = {b, 1.0, 0};
            col_end[b] = b + 1;
        }
        std::vector<RdFactors> rdq = rd_factors(sir, n_b, in.Q.data(), 1, c, bil, col_end);
        tg.c.clear();
        tg.c_bra.clear();
        for (int b = 0; b < n_b; ++b) {
            tg.rd = std::make_shared<const RdFactors>(std::move(rdq[b]));
            fold_deck.targets.push_back(tg);
        }
    }
    std::vector<int> all(fold_deck.targets.size()), cols(static_cast<size_t>(n_l));
    for (size_t k = 0; k < all.size(); ++k) all[k] = static_cast<int>(k);
    for (int l = 0; l < n_l; ++l) cols[l] = l;
    // Y of the transition columns; the dES channel and the dQ columns add dS only.
    std::vector<std::vector<double>> dS;
    std::vector<std::vector<double>> Y =
        assemble_Y(fold_deck, all, fsys, si_cassette, sa_cassette, sir, reel.fon_state, reel.E_L, reel.fock_act_row,
                   reel.fock_act, active_eri, hf_exchange_fraction, n_l, &dS);
    if (truncated) {
        const size_t n_flat = dS[n_l].size();
        for (int b = 0; b < n_b; ++b) {
            const std::vector<double>& d = dS[static_cast<size_t>(1 + n_l + b)];
            for (size_t v = 0; v < n_flat; ++v) {
                double* dst = static_cast<int>(v) < n_sa ? &in.dQ[v * n_b + b] : &dQm[(v - n_sa) * n_b + b];
                *dst += 2.0 * d[v];
            }
        }
        // Report level 4: the truncation and the share of F_1 in the rank-deficient part of dQ (the dQ columns
        // again with F_0 removed).
        if (report::reports(4) && n_b > 0) {
            const RdLayout& lay = *fold_deck.targets[1 + n_l].rd->layout;
            double g_max = 0.0, dq_rd = 0.0, dq_f1 = 0.0;
            studio::grad::GradDeck f1_deck;
            f1_deck.catalog = deck.catalog;
            f1_deck.sa_vars = deck.sa_vars;
            f1_deck.relax_vars = deck.relax_vars;
            for (double x : lay.g) g_max = std::max(g_max, std::abs(x));
            auto lay_f1 = std::make_shared<RdLayout>(lay);
            std::fill(lay_f1->g.begin(), lay_f1->g.end(), 0.0);
            std::vector<int> f1_idx(static_cast<size_t>(n_b));
            for (int b = 0; b < n_b; ++b) {
                RdFactors f1 = *fold_deck.targets[static_cast<size_t>(1 + n_l + b)].rd;
                f1.layout = lay_f1;
                tg.rd = std::make_shared<const RdFactors>(std::move(f1));
                f1_deck.targets.push_back(tg);
                f1_idx[b] = b;
                for (double x : dS[static_cast<size_t>(1 + n_l + b)]) dq_rd = std::max(dq_rd, 2.0 * std::abs(x));
            }
            std::vector<std::vector<double>> dS1;
            assemble_Y(f1_deck, f1_idx, fsys, si_cassette, sa_cassette, sir, reel.fon_state, reel.E_L,
                       reel.fock_act_row, reel.fock_act, active_eri, hf_exchange_fraction, 0, &dS1);
            for (const std::vector<double>& d : dS1)
                for (double x : d) dq_f1 = std::max(dq_f1, 2.0 * std::abs(x));
            outfile->Printf("  [POLARIZER] truncated S: %d dropped modes, |N| %d, max s_drop/s_ret %.3e, "
                            "max |(I - P) Q_b| %.3e; dQ rank-deficient part max %.3e, its F_1 share max %.3e\n",
                            n - sir.s_rank, lay.n_near, lay.drop_ratio, g_max, dq_rd, dq_f1);
        }
    }
    const std::vector<double>& s_all = dS[n_l];
    in.s.assign(s_all.begin(), s_all.begin() + n_sa);
    // Transition columns, then (B50 damping live) the Na orbital rows of the damping chain of rho_P.
    const bool damped = si::b50_live(hf_exchange_fraction) &&
                        std::any_of(tab.Dr.begin(), tab.Dr.end(), [](double x) { return x != 0.0; });
    const int n_d = damped ? na : 0;
    DampingChainInput chain;
    chain.c = c;
    chain.Rd = tab.Rd.data();
    chain.Dr = tab.Dr.data();
    std::vector<XResult> trans;
    if (n_l + n_d > 0)
        trans = assemble_X(fold_deck, cols, rot, si_cassette, sa_cassette, sir, reel, cache, pol, Ncore,
                           active_mo_indices, hf_exchange_fraction, damped ? &chain : nullptr);
    in.gP = span_coords(frame.pol.G, na);

    // Relax rows of the sector's relax variables rx: U^r_m = sum_l 2 T[l] Y_l[m] + dQ_m - s_m G_P,
    // Y_m = -J^-T U^r_m (solve_relax_multipliers per span direction), D_m[:, k] the span coordinates of the relax
    // constraint density of rx[k] (env_source_block of its pattern dC^(K_prim)/dm), Pi_m = D_m Y_m.
    std::vector<int> rx;
    for (int r = 0; r < n_rx; ++r)
        if (fsys.relax[r].s == s_c) rx.push_back(r);
    const int n_m = static_cast<int>(rx.size());
    std::vector<double> Ym(static_cast<size_t>(n_m) * n_b, 0.0);
    in.Pi_m.assign(static_cast<size_t>(n_b) * n_b, 0.0);
    if (n_m > 0) {
        std::vector<double> flat(static_cast<size_t>(n_sa + n_rx), 0.0);
        for (int b = 0; b < n_b; ++b) {
            for (int r : rx) {
                double u = dQm[static_cast<size_t>(r) * n_b + b] - s_all[n_sa + r] * in.gP[b];
                for (int l = 0; l < n_l; ++l) u += 2.0 * in.T[static_cast<size_t>(l) * n_b + b] * Y[l][n_sa + r];
                flat[n_sa + r] = u;
            }
            const std::vector<double> y = solve_relax_multipliers(fsys, flat);
            for (int k = 0; k < n_m; ++k) Ym[static_cast<size_t>(k) * n_b + b] = y[rx[k]];
        }
        const int n_total = sa_cassette.n_total_microstates();
        std::vector<double> W(static_cast<size_t>(n_total)), dCu, d2Cu;
        for (int k = 0; k < n_m; ++k) {
            const int r = rx[k];
            const studio::Cassette& pool = relax_pools[fsys.relax[r].s];
            dCu.assign(static_cast<size_t>(pool.n_catalog_microstates()), 0.0);
            d2Cu.assign(dCu.size(), 0.0);
            std::fill(W.begin(), W.end(), 0.0);
            relax_weight_derivs_add(relax_pools, fsys.relax_primary[r], fsys.relax[r], reel.fon_state, 1.0, W, dCu,
                                    d2Cu);
            const std::vector<double> dm = span_coords(env_source_block(sa_cassette, W, nullptr, frame), na);
            for (int b = 0; b < n_b; ++b)
                for (int c2 = 0; c2 < n_b; ++c2)
                    in.Pi_m[static_cast<size_t>(b) * n_b + c2] += dm[b] * Ym[static_cast<size_t>(k) * n_b + c2];
        }
    }

    // Fold columns over the generators g = (transition column l | relax pattern rx[k] | damping chain row p) with
    // the coefficient matrix G = [2 T; Y_m; e_b(p,p)^T] (n_g x n_b): range basis Wg (n_g x n_f) of G, T_f = Wg^T G,
    // column f = sum_g Wg[g, f] generator g (pattern, theta rows, carriers, crew rows; SA FON rows Y_l[sa] resp.
    // dG_m/dn_sa resp. none -- the FON rows of the damping chain are in dQ; relax weights). The pattern of the
    // damping row p carries the density sum_b X[b][b(p, p)] E_b, the Xi part of the column's relaxed density.
    const int n_g = n_l + n_m + n_d;
    std::vector<double> Gcm(static_cast<size_t>(n_g) * n_b, 0.0);
    for (int b = 0; b < n_b; ++b) {
        for (int l = 0; l < n_l; ++l) Gcm[static_cast<size_t>(b) * n_g + l] = 2.0 * in.T[static_cast<size_t>(l) * n_b + b];
        for (int k = 0; k < n_m; ++k) Gcm[static_cast<size_t>(b) * n_g + n_l + k] = Ym[static_cast<size_t>(k) * n_b + b];
    }
    for (int p = 0; p < n_d; ++p) Gcm[static_cast<size_t>(pair_index(p, p, na)) * n_g + n_l + n_m + p] = 1.0;
    if (n_m + n_d == 0) {
        in.T.assign(Gcm.size(), 0.0);
        for (int l = 0; l < n_l; ++l)
            for (int b = 0; b < n_b; ++b) in.T[static_cast<size_t>(l) * n_b + b] = Gcm[static_cast<size_t>(b) * n_g + l];
        in.columns = std::move(trans);
        for (int l = 0; l < n_l; ++l) in.Y.emplace_back(Y[l].begin(), Y[l].begin() + n_sa);
    } else {
        const OvRangeBasis Wg = range_basis(Gcm, n_g, n_b, [&](double r00) {
            return static_cast<double>(std::max(n_g, n_b)) * std::numeric_limits<double>::epsilon() * r00;
        });
        const int n_f = Wg.m;
        const double* Wq = Wg.Q.data();
        in.T.assign(static_cast<size_t>(n_f) * n_b, 0.0);
        if (n_f > 0)
            C_DGEMM('N', 'T', n_f, n_b, n_g, 1.0, const_cast<double*>(Wq), n_g, Gcm.data(), n_g, 0.0, in.T.data(),
                    n_b);
        const CrewRows crew(reel.Ca_fock_transform->colspi()[0], Ncore, active_mo_indices);
        const int n_total = sa_cassette.n_total_microstates();
        for (int f = 0; f < n_f; ++f) {
            const double* wf = Wq + static_cast<size_t>(f) * n_g;
            XResult col;
            col.X.assign(static_cast<size_t>(rot.n()), 0.0);
            col.W_L.assign(static_cast<size_t>(n_total), 0.0);
            col.M_value = crew.make("M_value");
            std::vector<double> yf(static_cast<size_t>(n_sa), 0.0), y1f(static_cast<size_t>(n_rx), 0.0);
            auto add_x = [&](const XResult& x, double a) {
                C_DAXPY(col.X.size(), a, x.X.data(), 1, col.X.data(), 1);
                C_DAXPY(col.W_L.size(), a, x.W_L.data(), 1, col.W_L.data(), 1);
                col.M_value->axpy(a, x.M_value);
                add_carriers(col.carriers, x.carriers, a);
            };
            for (int l = 0; l < n_l; ++l) {
                add_x(trans[l], wf[l]);
                for (int v = 0; v < n_sa; ++v) yf[v] += wf[l] * Y[l][v];
            }
            for (int p = 0; p < n_d; ++p) add_x(trans[n_l + p], wf[n_l + n_m + p]);
            for (int k = 0; k < n_m; ++k) {
                const double a = wf[n_l + k];
                y1f[rx[k]] = a;
                for (int v = 0; v < n_sa; ++v) yf[v] += a * dG_sa[static_cast<size_t>(rx[k]) * n_sa + v];
            }
            in.columns.push_back(std::move(col));
            in.Y.push_back(std::move(yf));
            in.y1.push_back(std::move(y1f));
        }
    }

    // Dn[b(p, p)][v] = df_p/dn_v of the free SA variables.
    const std::vector<double> df = sa_occupation_derivs(sa_cassette, fsys.sa, reel.fon_state);
    in.Dn.assign(static_cast<size_t>(n_b) * n_sa, 0.0);
    for (int v = 0; v < n_sa; ++v)
        for (int p = 0; p < na; ++p)
            in.Dn[static_cast<size_t>(pair_index(p, p, na)) * n_sa + v] = df[static_cast<size_t>(v) * na + p];
    return in;
}

PolarizerFold build_polarizer_fold(PolarizerFoldInput in,
                                   const AEffEngine& A,
                                   const FonSystem& fsys,
                                   const FockPatternBook& book,
                                   const FockCacheMO& cache,
                                   const studio::Cassette& sa_cassette,
                                   const scf::FockExchangePolicy& pol,
                                   int Ncore,
                                   const std::vector<int>& active_mo_indices,
                                   std::vector<std::vector<double>> sigma,
                                   std::vector<XResult>& xrs,
                                   std::vector<FonRhs>& rhs) {
    const RotationSpace& rot = A.rot();
    const int nmo = A.nmo();
    const int n_b = in.n_b;
    const int n_sa = fsys.n_sa();
    const int n_rot = rot.n();
    const int n_l = static_cast<int>(in.columns.size());
    const int n = n_b > 0 ? static_cast<int>(in.Q.size()) / n_b : 0;
    const int nT = static_cast<int>(xrs.size());
    if (static_cast<int>(book.fold.size()) != n_l || static_cast<int>(in.Y.size()) != n_l ||
        static_cast<int>(in.T.size()) != n_l * n_b)
        throw PSIEXCEPTION("REKS cpreks::build_polarizer_fold: one pattern, one FON row set and one T row per "
                           "fold column.");
    if (static_cast<int>(sigma.size()) != nT || static_cast<int>(rhs.size()) != nT)
        throw PSIEXCEPTION("REKS cpreks::build_polarizer_fold: one source and one FON RHS per solve column.");
    PolarizerFold f;
    f.n_b = n_b;
    f.n_l = n_l;
    f.n_sa = n_sa;
    f.T = std::move(in.T);
    f.Pi = std::move(in.X);
    f.y1 = std::move(in.y1);
    f.Dn = std::move(in.Dn);
    f.span_rows = std::move(in.span.rows);
    f.sigma = std::move(sigma);

    // Fold columns: the class rows of their patterns, then one carrier-kernel JK for all of them.
    const CrewRows crew(nmo, Ncore, active_mo_indices);
    const bool xc_rows = !book.rows.empty();
    f.M_kernel.resize(static_cast<size_t>(n_l));
    for (int l = 0; l < n_l; ++l) {
        const int p = book.fold[l];
        fold_crew_rows(in.columns[l], class_rows(cache, pol, sa_cassette, Ncore, book.W[p],
                                                 xc_rows ? book.rows[p] : SharedMatrix{}),
                       rot, crew);
        if (!in.columns[l].carriers.fock.empty() || in.columns[l].carriers.any_eri())
            f.M_kernel[l] = std::make_shared<Matrix>("M_kernel", nmo, nmo);
    }
    if (n_l > 0) A.add_carrier_kernel_block(in.columns, f.M_kernel);
    f.columns = std::move(in.columns);

    // M[a][b] = <E_a, K E_b>.
    const size_t nb2 = static_cast<size_t>(n_b) * n_b;
    f.M = std::move(in.M);

    // Pi = 2 Q^T Lambda0 + X + Pi_m; B = (1 - Pi M)^-1 (DGETRF of the row-major array = LU of its transpose,
    // so DGETRS 'N' on the identity returns the row-major inverse).
    if (!in.Pi_m.empty()) C_DAXPY(nb2, 1.0, in.Pi_m.data(), 1, f.Pi.data(), 1);
    f.B.assign(nb2, 0.0);
    std::vector<double> MB(nb2, 0.0), BPi(nb2, 0.0), MBPi(nb2, 0.0);
    if (n_b > 0) {
        if (n > 0)
            C_DGEMM('T', 'N', n_b, n_b, n, 2.0, in.Q.data(), n_b, in.Lambda0.data(), n_b, 1.0, f.Pi.data(), n_b);
        std::vector<double> IPM(nb2, 0.0);
        C_DGEMM('N', 'N', n_b, n_b, n_b, -1.0, f.Pi.data(), n_b, f.M.data(), n_b, 0.0, IPM.data(), n_b);
        for (int a = 0; a < n_b; ++a) IPM[static_cast<size_t>(a) * n_b + a] += 1.0;
        std::vector<int> ipiv(static_cast<size_t>(n_b));
        if (lu_rcond(n_b, IPM.data(), ipiv.data(), f.rcond) > 0)
            throw PSIEXCEPTION("REKS cpreks::build_polarizer_fold: 1 - Pi M is singular; the polarizer response "
                               "has no solution.");
        for (int a = 0; a < n_b; ++a) f.B[static_cast<size_t>(a) * n_b + a] = 1.0;
        C_DGETRS('N', n_b, n_b, IPM.data(), n_b, ipiv.data(), f.B.data(), n_b);
        C_DGEMM('N', 'N', n_b, n_b, n_b, 1.0, f.M.data(), n_b, f.B.data(), n_b, 0.0, MB.data(), n_b);
        C_DGEMM('N', 'N', n_b, n_b, n_b, 1.0, f.B.data(), n_b, f.Pi.data(), n_b, 0.0, BPi.data(), n_b);
        C_DGEMM('N', 'N', n_b, n_b, n_b, 1.0, f.M.data(), n_b, BPi.data(), n_b, 0.0, MBPi.data(), n_b);
    }
    // R = 1 + M B Pi acts on w through U^r.
    std::vector<double> R = MBPi;
    for (int a = 0; a < n_b; ++a) R[static_cast<size_t>(a) * n_b + a] += 1.0;

    // SA FON rows: U^r_n = sum_f Y_f T[f] + dQ - s G_P^T;  Ueff_n = U^r_n R,  Usig_n = U^r_n M B.
    std::vector<double> Urn = in.dQ;
    Urn.resize(static_cast<size_t>(n_sa) * n_b, 0.0);
    for (int v = 0; v < n_sa; ++v)
        for (int b = 0; b < n_b; ++b) {
            double x = -in.s[v] * in.gP[b];
            for (int l = 0; l < n_l; ++l) x += in.Y[l][v] * f.T[static_cast<size_t>(l) * n_b + b];
            Urn[static_cast<size_t>(v) * n_b + b] += x;
        }
    f.Ueff_n.assign(static_cast<size_t>(n_sa) * n_b, 0.0);
    std::vector<double> Usig_n(static_cast<size_t>(n_sa) * n_b, 0.0);
    if (n_sa > 0 && n_b > 0) {
        C_DGEMM('N', 'N', n_sa, n_b, n_b, 1.0, Urn.data(), n_b, R.data(), n_b, 0.0, f.Ueff_n.data(), n_b);
        C_DGEMM('N', 'N', n_sa, n_b, n_b, 1.0, Urn.data(), n_b, MB.data(), n_b, 0.0, Usig_n.data(), n_b);
        for (int t = 0; t < nT; ++t)
            C_DGEMV('N', n_sa, n_b, 1.0, Usig_n.data(), n_b, f.sigma[t].data(), 1, 1.0, rhs[t].Y.data(), 1);
    }

    // Theta rows per rotation block [t0, t0 + nt) (row b = column b over the rotations):
    //   U^r_th[b] = sum_f T[f][b] X_f,  U^beta_th[b] = R_theta(K E_b) = -2 antisym of the span rows b;
    //   Ueff_th = R^T U^r_th + (B Pi)^T U^beta_th, kept;
    //   Usig_th = (M B)^T U^r_th + B^T U^beta_th, contracted in the block:
    //   Omega_L[v] = Omega_v + sum_b Dn[b][v] Usig_th[b] (Schur fold of the SA FON block), X_t += Usig_th^T sigma_t.
    f.Ueff_th.assign(static_cast<size_t>(n_b) * n_rot, 0.0);
    f.omega_L.resize(static_cast<size_t>(n_sa));
    for (int v = 0; v < n_sa; ++v) f.omega_L[v] = A.omega_row(v);
    constexpr int kRotBlock = 2048;
    const int blk = std::min(n_rot, kRotBlock);
    std::vector<double> Ur(static_cast<size_t>(n_b) * blk), Ub(Ur.size()), Us(Ur.size());
    std::vector<double> Xb(static_cast<size_t>(n_l) * blk);
    for (int t0 = 0; n_b > 0 && t0 < n_rot; t0 += blk) {
        const int nt = std::min(blk, n_rot - t0);
        // Ur = T^T Xb, Xb[l] = X_l[t0, t0 + nt).
        if (n_l > 0) {
            for (int l = 0; l < n_l; ++l)
                std::copy_n(f.columns[l].X.data() + t0, nt, Xb.data() + static_cast<size_t>(l) * nt);
            C_DGEMM('T', 'N', n_b, nt, n_l, 1.0, f.T.data(), n_b, Xb.data(), nt, 0.0, Ur.data(), nt);
        } else {
            std::fill(Ur.begin(), Ur.end(), 0.0);
        }
        for (int b = 0; b < n_b; ++b) {
            const Matrix& Rb = *f.span_rows[b];
            double* u = Ub.data() + static_cast<size_t>(b) * nt;
            for (int j = 0; j < nt; ++j) {
                const auto& pq = rot.pairs[t0 + j];
                u[j] = -2.0 * (crew.at(Rb, pq.first, pq.second) - crew.at(Rb, pq.second, pq.first));
            }
        }
        double* Ue = f.Ueff_th.data() + t0;
        C_DGEMM('T', 'N', n_b, nt, n_b, 1.0, R.data(), n_b, Ur.data(), nt, 0.0, Ue, n_rot);
        C_DGEMM('T', 'N', n_b, nt, n_b, 1.0, BPi.data(), n_b, Ub.data(), nt, 1.0, Ue, n_rot);
        C_DGEMM('T', 'N', n_b, nt, n_b, 1.0, MB.data(), n_b, Ur.data(), nt, 0.0, Us.data(), nt);
        C_DGEMM('T', 'N', n_b, nt, n_b, 1.0, f.B.data(), n_b, Ub.data(), nt, 1.0, Us.data(), nt);
        for (int v = 0; v < n_sa; ++v)
            for (int b = 0; b < n_b; ++b) {
                const double d = f.Dn[static_cast<size_t>(b) * n_sa + v];
                if (d != 0.0) C_DAXPY(nt, d, Us.data() + static_cast<size_t>(b) * nt, 1, f.omega_L[v].data() + t0, 1);
            }
        for (int t = 0; t < nT; ++t)
            C_DGEMV('T', n_b, nt, 1.0, Us.data(), nt, f.sigma[t].data(), 1, 1.0, xrs[t].X.data() + t0, 1);
    }
    // The fold columns' theta rows live on in Ueff_th.
    for (XResult& col : f.columns) std::vector<double>().swap(col.X);

    // B_ss = H_nn + Usig_n Dn, factored on the facet tangents.
    f.Bss_lu = fsys.H_nn;
    if (n_sa > 0 && n_b > 0)
        C_DGEMM('N', 'N', n_sa, n_sa, n_b, 1.0, Usig_n.data(), n_b, f.Dn.data(), n_sa, 1.0, f.Bss_lu.data(), n_sa);
    f.Bss_piv.assign(static_cast<size_t>(n_sa), 0);
    for (const std::vector<int>& F : fsys.sa_facets) restrict_matrix_to_sum_facet(f.Bss_lu, n_sa, F);
    if (n_sa > 0 && C_DGETRF(n_sa, n_sa, f.Bss_lu.data(), n_sa, f.Bss_piv.data()) != 0)
        throw PSIEXCEPTION("REKS cpreks::build_polarizer_fold: the FON block B_ss of the state-polarized response "
                           "is singular.");
    return f;
}

std::vector<TargetSolution> solve_targets(
    const RotationSpace& rot,
    const FonSystem& fsys,
    const AEffEngine& A,
    std::vector<XResult> xrs,
    std::vector<FonRhs> rhs,
    const FockPatternBook& book,
    FockCacheMO cache,
    const studio::Cassette& sa_cassette,
    const studio::Reel& reel,
    const scf::FockExchangePolicy& pol,
    int Ncore,
    const std::vector<int>& active_mo_indices,
    int n_pairs,
    double solve_tol,
    int solve_max_iter,
    int print_lvl,
    int reks_debug,
    const std::string& header,
    const std::vector<std::string>& target_labels,
    const EnvKernel* env) {
    const int n_sa = fsys.n_sa();
    const int nT = static_cast<int>(xrs.size());
    const int nmo = reel.Ca_fock_transform->colspi()[0];
    const int n_active = sa_cassette.n_active_orbitals();
    if (static_cast<int>(rhs.size()) != nT || static_cast<int>(book.targets.size()) != nT)
        throw PSIEXCEPTION(
            "REKS cpreks::solve_targets: one XResult, one FON RHS and one target pattern "
            "per deck target.");
    const bool xc_rows = !book.rows.empty();

    // The y1 . dG/dtheta relax forcing rides in the target pattern (FockPatternBook), so
    // fold_crew_rows carries the relax theta rows as well.
    const CrewRows crew(nmo, Ncore, active_mo_indices);
    auto fold_rows = [&](XResult& xr, const SharedMatrix& R) { fold_crew_rows(xr, R, rot, crew); };
    const PolarizerFold* fold = A.polarizer_fold();

    std::vector<TargetSolution> sols(static_cast<size_t>(nT));

    // Per target: the occupation channel of X_m (the class rows of the target's
    // pattern) and the relax multipliers of its FON RHS.
    for (int t = 0; t < nT; ++t) {
        sols[t].y1 = std::move(rhs[t].y1);
        const int p = book.targets[t];
        // coef = {(target pattern, 1)}
        sols[t].coef.emplace_back(p, 1.0);
        fold_rows(xrs[t], class_rows(cache, pol, sa_cassette, Ncore, book.W[p],
                                     xc_rows ? book.rows[p] : SharedMatrix{}));
        if (!xrs[t].carriers.fock.empty() || xrs[t].carriers.any_eri())
            sols[t].M_kernel = std::make_shared<Matrix>("M_kernel", nmo, nmo);
    }
    // The MO Fock cache has no reader past the fold; released here.
    cache = FockCacheMO();

    // Carrier kernel: ONE JK serves every target's carrier aggregates.
    {
        std::vector<SharedMatrix> Ms(static_cast<size_t>(nT));
        for (int t = 0; t < nT; ++t) Ms[t] = sols[t].M_kernel;
        A.add_carrier_kernel_block(xrs, Ms);
    }

    // Environment: dQ_t = tr(dGamma_t K dD), dGamma_t = Gamma_t - s_t D, Gamma_t = dQ_t/dH, D the
    // polarizer (core 2, active block G_pol). With
    //   g_i = sum_L W_L (n^a_{L,i} + n^b_{L,i}),  s_t = sum_L W_L  (W the target's pattern),
    // the core parts cancel and dGamma_t = C_act G C_act^T (env_source_block),
    //   G = diag(g_i) - s_t G_pol + (1/2) sum_carriers A.
    // One kernel call per term for all targets. SI-state polarizer: no kernel call; the span
    // coordinates sigma_t of dGamma_t entered X and Y[sa] at the fold build (build_polarizer_fold).
    if (env && !fold) {
        ScopedStage stage_env(A.stage_bucket(), "grad_rhs_env");
        const EnvFrame& frame = env->frame;
        std::vector<int> with_density;
        std::vector<std::vector<double>> Gs;
        for (int t = 0; t < nT; ++t) {
            std::vector<double> G = env_source_block(sa_cassette, book.W[book.targets[t]], &xrs[t].carriers, frame);
            if (std::all_of(G.begin(), G.end(), [](double g) { return g == 0.0; })) continue;
            with_density.push_back(t);
            Gs.push_back(std::move(G));
        }
        const EnvRows resp = env_response(frame, static_cast<int>(with_density.size()),
                                          [&](int k) { return frame.active_density(Gs[k]); });
        for (size_t k = 0; k < with_density.size(); ++k) {
            const int t = with_density[k];
            fold_rows(xrs[t], resp.rows[k]);
            for (int v = 0; v < n_sa; ++v) rhs[t].Y[v] += resp.fon[k][fsys.sa_deck[v]];
        }
    }

    std::vector<std::vector<double>> RHSs(static_cast<size_t>(nT));
    for (int ti = 0; ti < nT; ++ti) {
    TargetSolution& sol = sols[ti];
    XResult& xr = xrs[ti];

    // Schur fold of the SA FON block: A_eff Z = -X' + Omega
    // H_nn^{-1} Y'[sa]. The block solver negates, so RHS = X' - Omega
    // H_nn^{-1} Y'.
    std::vector<double> RHS = xr.X;
    const std::vector<double> hinv_Y = A.fon_solve(rhs[ti].Y);
    for (int v = 0; v < n_sa; ++v)
        C_DAXPY(rot.n(), -hinv_Y[v], A.omega_left(v).data(), 1, RHS.data(), 1);

    double rn = 0.0;
    for (double x : RHS) rn += x * x;
    sol.rhs_norm = std::sqrt(rn);
    sol.carriers = std::move(xr.carriers);
    sol.M_value = xr.M_value;
    RHSs[ti] = std::move(RHS);
    }

    // Equations line: the state targets, then one equation per coupling pair (the last
    // n_pairs entries).
    const int n_state_eqs = nT - n_pairs;
    std::string solve_header = header;
    report::append_printf(solve_header, "Equations = %d: %d state%s", nT, n_state_eqs,
                          n_state_eqs == 1 ? "" : "s");
    if (n_pairs > 0) {
        std::string pairs;
        for (int t = n_state_eqs; t < n_state_eqs + n_pairs; ++t) {
            if (!pairs.empty()) pairs += ", ";
            pairs += static_cast<size_t>(t) < target_labels.size()
                         ? target_labels[t]
                         : "pair " + std::to_string(t - n_state_eqs + 1);
        }
        report::append_printf(solve_header, " + %d for NAC %s", n_pairs, pairs.c_str());
    }
    solve_header += "\n";

    // Block solve: one A_eff application per round serves every target; the
    // solver hands back B(Z) of every column with its Z.
    {
        std::vector<int> applies;
        std::vector<double> resids;
        std::vector<SharedMatrix> BZs;
        int rounds = 0;
        auto Zs = solve_gcr_block(A, RHSs, solve_tol, solve_max_iter, applies, resids, BZs,
                                  rounds, print_lvl, reks_debug, solve_header);
        for (int ti = 0; ti < nT; ++ti) {
            sols[ti].Z = std::move(Zs[ti]);
            sols[ti].B = std::move(BZs[ti]);
            sols[ti].solve_applies = applies[ti];
            sols[ti].solve_resid = resids[ti];
            sols[ti].solve_rounds = rounds;
        }
    }

    // y back-substitution: y = -(FON block)^{-1} (Y'[sa] + Omega_R(Z)), Omega_R(Z) = Omega^T Z (+ Ueff_n w with
    // the span image w of the solution's kernel call).
    for (int ti = 0; ti < nT; ++ti) {
        TargetSolution& sol = sols[ti];
        sol.y.assign(static_cast<size_t>(n_sa), 0.0);
        if (n_sa == 0) continue;
        const std::vector<double> oZ = A.fon_rows(sol.Z, A.span_image(sol.B));
        std::vector<double> b(static_cast<size_t>(n_sa), 0.0);
        for (int v = 0; v < n_sa; ++v) b[v] = rhs[ti].Y[v] + oZ[v];
        const std::vector<double> hy = A.fon_solve(b);
        for (int v = 0; v < n_sa; ++v) sol.y[v] = -hy[v];
        // coef += {(dC^SA/dn_v pattern, y_v)}
        for (int v = 0; v < n_sa; ++v)
            if (sol.y[v] != 0.0) sol.coef.emplace_back(book.omega[v], sol.y[v]);
    }

    // SI-state polarizer, per column: beta' = B (Dn y + sigma + Pi w), r = w + M beta'. The
    // lambda pattern 2 Gamma[Lambda0 r, c_P], the relax correction Y_m r and the damping-chain rows (sum_f (T r)_f
    // fold column f: pattern, carriers, crew rows, relax weights into y1; the damping rows' patterns carry the Xi
    // part E . (X r) of the relaxed density) and the state-P rows sum_b beta'_b (rows of K E_b) join the column.
    if (fold) {
        const int n_b = fold->n_b;
        for (int ti = 0; ti < nT; ++ti) {
            TargetSolution& sol = sols[ti];
            const std::vector<double> w = A.span_image(sol.B);
            std::vector<double> u(fold->sigma[ti]);
            for (int b = 0; b < n_b; ++b)
                for (int v = 0; v < n_sa; ++v) u[b] += fold->Dn[static_cast<size_t>(b) * n_sa + v] * sol.y[v];
            for (int b = 0; b < n_b; ++b)
                for (int c = 0; c < n_b; ++c) u[b] += fold->Pi[static_cast<size_t>(b) * n_b + c] * w[c];
            std::vector<double> env_beta(static_cast<size_t>(n_b), 0.0);
            std::vector<double> env_r = w;
            if (n_b > 0) {
                C_DGEMV('N', n_b, n_b, 1.0, const_cast<double*>(fold->B.data()), n_b, u.data(), 1, 0.0,
                        env_beta.data(), 1);
                C_DGEMV('N', n_b, n_b, 1.0, const_cast<double*>(fold->M.data()), n_b, env_beta.data(), 1, 1.0,
                        env_r.data(), 1);
            }
            for (int l = 0; l < fold->n_l; ++l) {
                double a = 0.0;
                for (int b = 0; b < n_b; ++b) a += fold->T[static_cast<size_t>(l) * n_b + b] * env_r[b];
                if (a == 0.0) continue;
                const XResult& col = fold->columns[l];
                // coef += {(fold column l pattern, a)}
                sol.coef.emplace_back(book.fold[l], a);
                if (!fold->y1.empty())
                    C_DAXPY(sol.y1.size(), a, fold->y1[l].data(), 1, sol.y1.data(), 1);
                add_carriers(sol.carriers, col.carriers, a);
                sol.M_value->axpy(a, col.M_value);
                if (fold->M_kernel[l]) {
                    if (!sol.M_kernel) sol.M_kernel = std::make_shared<Matrix>("M_kernel", nmo, nmo);
                    sol.M_kernel->axpy(a, fold->M_kernel[l]);
                }
            }
            for (int b = 0; b < n_b; ++b) sol.M_value->axpy(env_beta[b], fold->span_rows[b]);
        }
    }
    return sols;
}


}  // namespace cpreks
}  // namespace reks
}  // namespace psi
