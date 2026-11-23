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

#include "reks_heff.h"
#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_grad_arch.h"
#include "reks_math.h"
#include "reks_reel.h"
#include "reks_report.h"
#include "reks_report_level.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libpsi4util/exception.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

namespace psi {
namespace reks {
namespace heff {

int spectral_roots(const studio::Cassette& cassette, bool iterative, int n) {
    return cassette.heff_roots >= 0 ? cassette.heff_roots : all_roots(iterative, n);
}

void Phase::build(const std::vector<studio::Cassette>& si_cassettes, const studio::Reel& reel,
                  const ActiveEriTiles& eri, double E0) {
    files_.clear();
    reel_ = &reel;
    E0_ = E0;
    bool any_scalar = false, any_spectral = false;
    for (const studio::Cassette& cassette : si_cassettes) {
        if (!cassette.has_dressing) continue;
        if (cassette.heff_source == studio::HeffSource::Scalar)
            any_scalar = true;
        else
            any_spectral = true;
    }
    std::shared_ptr<const DressQPart> q;
    for (const studio::Cassette& cassette : si_cassettes) {
        const studio::CatalogFile& f = cassette.sector_catalog().file();
        if (!cassette.has_dressing || files_.count(&f)) continue;
        File& df = files_[&f];
        dress_file_values(cassette, reel, eri, !q || report::reports(5), df.values);
        if (!q) {
            DressQPart Q = DressQPart::decompose(df.values.q_begin, df.values.hqq);
            if (any_scalar) Q.form_tiles(E0, any_spectral);
            q = std::make_shared<const DressQPart>(std::move(Q));
        }
        df.shared = make_dress_shared(df.values, q);
        // H_QQ is released unless printed.
        if (!report::reports(5)) std::vector<double>().swap(df.values.hqq);
    }
    if (q && report::reports(2)) {
        std::string t;
        if (any_scalar)
            report::append_printf(t, "E0 = E_PPS = %.10f, %d Q determinants (y != 0 single transfers) in %d blocks, "
                                     "min |E0 - lambda(H_QQ)| = %.6f\n",
                                  E0, q->n_q, q->n_blocks(), q->min_gap);
        else
            report::append_printf(t, "%d Q determinants (y != 0 single transfers) in %d blocks\n", q->n_q,
                                  q->n_blocks());
        outfile->Printf("  Dressing:  %s", t.c_str());
    }
}

Phase::File& Phase::sector_file(const studio::Cassette& cassette, std::vector<int>& K_file) {
    const studio::CatalogFile& f = cassette.sector_catalog().file();
    File& df = files_.at(&f);
    if (df.c_sector != cassette.sector()) {
        dress_sector_c(cassette, *reel_, df.values);
        df.c_sector = cassette.sector();
    }
    K_file.resize(cassette.K_indices.size());
    for (size_t i = 0; i < K_file.size(); ++i) K_file[i] = cassette.K_indices[i] - f.k_shift;
    return df;
}

std::shared_ptr<const Dressing> Phase::scalar_operator(size_t k, const studio::Cassette& cassette,
                                                       const BlockedMatrix& layout) {
    if (!cassette.has_dressing) return nullptr;
    std::vector<int> K_file;
    File& df = sector_file(cassette, K_file);
    if (report::reports(5)) print_values(k, cassette, df, K_file);
    return cassette_dressing(df.values, df.shared, K_file, layout);
}

HeffResult Phase::spectral(size_t kc, const studio::Cassette& cassette, SIResult& sir, double degen_tol,
                           bool keep_response) {
    HeffResult h;
    h.spectral = true;
    h.has_dressing = cassette.has_dressing;
    const int n = sir.n_states;
    h.n_states = n;
    h.iterative = sir.iterative;
    h.n_physical = sir.n_physical;
    h.n_ghost = sir.n_ghost;
    h.n_rows = std::min(sir.n_vec, sir.n_physical);
    h.E_si.assign(sir.energies.begin(), sir.energies.begin() + h.n_rows);
    h.X_si = std::move(sir.coeffs);
    h.X_si.resize(static_cast<size_t>(h.n_rows) * n);
    // Davidson rows come oriented; the direct path orients here.
    if (!sir.iterative)
        for (int m = 0; m < h.n_rows; ++m) orient_by_largest(h.X_si.data() + static_cast<size_t>(m) * n, n);
    h.ghost_energies = std::move(sir.ghost_energies);
    h.ghost_coeffs = std::move(sir.ghost_coeffs);
    if (!keep_response) std::vector<double>().swap(h.ghost_coeffs);
    sir.coeffs.clear();
    sir.ghost_energies.clear();
    sir.ghost_coeffs.clear();

    // Window: k (SI_REKS_DH_ROOTS; -1 = every computed root on the direct path), grown to k' over the chain of
    // neighbours E_j - E_{j-1} <= degen_tol among the computed rows.
    int k = spectral_roots(cassette, sir.iterative, n);
    if (k > h.n_rows) {
        if (cassette.heff_roots >= 0)
            outfile->Printf("\n  Warning: SI_REKS_DH_ROOTS asks %d roots of SI cassette %zu, which has %d physical "
                            "roots; the H_eff window takes %d.\n",
                            k, kc, h.n_rows, h.n_rows);
        k = h.n_rows;
    }
    const int kw = k > 0 ? si::cluster_cut(h.E_si.data(), h.n_rows, k, h.n_rows, k, degen_tol) : 0;
    h.k = k;
    h.k_win = kw;
    h.has_edge = kw > 0 && kw < h.n_rows;
    if (h.has_edge) h.edge_gap = h.E_si[kw] - h.E_si[kw - 1];
    h.open_cluster = sir.iterative && kw > 0 && kw == h.n_rows && h.n_rows < sir.s_rank;
    h.intruder_gap = std::numeric_limits<double>::infinity();
    h.Delta.assign(static_cast<size_t>(kw) * kw, 0.0);

    if (cassette.has_dressing && kw > 0) {
        std::vector<int> K_file;
        const File& df = sector_file(cassette, K_file);
        const DressQPart& Q = *df.shared->q;
        const int nq = Q.n_q;
        if (keep_response) h.shared = df.shared;
        if (nq > 0) {
            // Columns m < k' (and the edge row k' when computed): Z = B^T C^T A, Zt = U^T Z.
            const int nz = kw + (h.has_edge ? 1 : 0);
            CsrMatrix C = cassette_c(df.values, K_file);
            const CsrMatrix Ct = C.transpose();
            if (keep_response)
                h.C = std::move(C);
            else
                C = CsrMatrix();
            std::vector<double> X(static_cast<size_t>(n) * nz), Ud(static_cast<size_t>(Ct.rows) * nz),
                Z(static_cast<size_t>(nq) * nz), Zt(static_cast<size_t>(nq) * nz);
            for (int i = 0; i < n; ++i)
                for (int m = 0; m < nz; ++m)
                    X[static_cast<size_t>(i) * nz + m] = h.X_si[static_cast<size_t>(m) * n + i];
            csr_gather(Ct, nz, X.data(), nz, Ud.data(), nz, false, false);
            std::vector<double>().swap(X);
            csr_gather(df.shared->Bt, nz, Ud.data(), nz, Z.data(), nz, false, false);
            Q.to_eigenbasis(nz, Z.data(), nz, Zt.data(), nz);

            // R[q, m] = Zt[q, m] / (E_m - lambda_q) over the nz columns (in Z's storage),  M = Zt^T R,
            // Delta = (M + M^T) / 2 on the window; the edge column gives Delta[m, k'] for the boundary print.
            std::vector<double> R = std::move(Z);
            int intruder = 0;
            double z_max = 0.0;
            for (int q = 0; q < nq; ++q)
                for (int m = 0; m < nz; ++m) {
                    const double zt = Zt[static_cast<size_t>(q) * nz + m];
                    const double g = 1.0 / (h.E_si[m] - Q.lambda[q]);
                    R[static_cast<size_t>(q) * nz + m] = zt * g;
                    if (m < kw) {
                        if (!std::isfinite(g)) intruder = 1;
                        z_max = std::max(z_max, std::abs(zt));
                    }
                }
            if (intruder)
                throw PSIEXCEPTION("reks::heff: the resolvent (E_m - H_QQ)^-1 is not finite: an SI root of the H_eff "
                                   "window meets an eigenvalue of a Q block");
            std::vector<double> M(static_cast<size_t>(nz) * nz);
            C_DGEMM('T', 'N', nz, nz, nq, 1.0, Zt.data(), nz, R.data(), nz, 0.0, M.data(), nz);
            for (int m = 0; m < kw; ++m)
                for (int l = 0; l < kw; ++l)
                    h.Delta[static_cast<size_t>(m) * kw + l] =
                        0.5 * (M[static_cast<size_t>(m) * nz + l] + M[static_cast<size_t>(l) * nz + m]);
            if (h.has_edge)
                for (int m = 0; m < kw; ++m)
                    h.edge_coupling = std::max(
                        h.edge_coupling,
                        std::abs(0.5 * (M[static_cast<size_t>(m) * nz + kw] + M[static_cast<size_t>(kw) * nz + m])));
            // Intruders: |E_m - lambda_q| over the q coupled to window root m.
            for (int q = 0; q < nq; ++q)
                for (int m = 0; m < kw; ++m)
                    if (std::abs(Zt[static_cast<size_t>(q) * nz + m]) > 1e-10 * z_max)
                        h.intruder_gap = std::min(h.intruder_gap, std::abs(h.E_si[m] - Q.lambda[q]));
            // Window columns m < k' of Zt and Ud (the edge column dropped).
            if (keep_response && nz == kw) {
                h.Zt = std::move(Zt);
                h.Ud = std::move(Ud);
            } else if (keep_response) {
                auto window = [&](const std::vector<double>& src, int rows) {
                    std::vector<double> W(static_cast<size_t>(rows) * kw);
                    for (int r = 0; r < rows; ++r)
                        std::copy_n(src.data() + static_cast<size_t>(r) * nz, kw, W.data() + static_cast<size_t>(r) * kw);
                    return W;
                };
                h.Zt = window(Zt, nq);
                h.Ud = window(Ud, Ct.rows);
            }
        }
    }
    // H_eff = diag(E_W) + Delta = sum_T E~_T c_T c_T^T; states x_T = sum_m c_T[m] a_m, T < k.
    std::vector<double> A(h.Delta);
    for (int m = 0; m < kw; ++m) A[static_cast<size_t>(m) * kw + m] += h.E_si[m];
    if (kw > 0) lapack_eigenvector_rows(A, kw, h.E);
    h.c = std::move(A);
    std::vector<double> Xd(static_cast<size_t>(k) * n);
    if (k > 0)
        C_DGEMM('N', 'N', k, n, kw, 1.0, h.c.data(), kw, h.X_si.data(), n, 0.0, Xd.data(), n);
    for (int T = 0; T < k; ++T) orient_by_largest(Xd.data() + static_cast<size_t>(T) * n, n);

    sir.coeffs = std::move(Xd);
    for (size_t i = 0; i < sir.energies.size(); ++i)
        sir.energies[i] = static_cast<int>(i) < k ? h.E[i] : constants::SI_SENTINEL_ENERGY;
    sir.n_physical = k;
    sir.n_vec = k;
    sir.n_ghost = 0;
    sir.n_store = std::min(sir.n_store, k);
    sir.n_print = std::min(sir.n_print, k);
    sir.n_prop = std::max(sir.n_store, sir.n_print);

    if (report::reports(2)) {
        std::string t;
        report::append_printf(t, "  H_eff Spectral, SI cassette %zu: %d dressed state%s, window k' = %d", kc, k,
                              k == 1 ? "" : "s", kw);
        if (h.has_edge)
            report::append_printf(t, ", edge E_k' - E_k'-1 = %.3e Eh, max_m |Delta_mk'| = %.3e Eh", h.edge_gap,
                                  h.edge_coupling);
        else
            t += ", no computed root above the window";
        if (std::isfinite(h.intruder_gap))
            report::append_printf(t, ", min |E_m - lambda_q| over coupled q = %.6f Eh", h.intruder_gap);
        t += "\n";
        outfile->Printf(t);
    }
    if (h.has_edge && h.edge_gap < 10.0 * h.edge_coupling)
        outfile->Printf("\n  Warning: H_eff window of SI cassette %zu: the edge gap E_k' - E_k'-1 = %.3e Eh is below "
                        "10 max_m |Delta_mk'| = %.3e Eh; the window truncation error is of order |Delta_mk'|.\n",
                        kc, h.edge_gap, 10.0 * h.edge_coupling);
    if (h.open_cluster)
        outfile->Printf("\n  Warning: H_eff window of SI cassette %zu: the root chain within REKS_GRAD_DEGEN_TOL = "
                        "%.1e reaches the last computed Davidson root %d; the window cluster is not closed.\n",
                        kc, degen_tol, h.n_rows);
    return h;
}

void Phase::clear() {
    files_.clear();
    reel_ = nullptr;
}

void Phase::print_values(size_t k, const studio::Cassette& cassette, const File& df,
                         const std::vector<int>& K_file) const {
    const studio::CatalogFile& f = cassette.sector_catalog().file();
    const DressValues& v = df.values;
    const CsrMatrix& B = df.shared->B;
    const DressQPart& Q = *df.shared->q;
    const int nd = B.rows, nq = B.cols;
    const int n_blocks = Q.n_blocks();
    size_t nnz_c = 0;
    for (int kf : K_file) nnz_c += v.C.row_ptr[kf + 1] - v.C.row_ptr[kf];
    std::string buf;
    report::append_printf(buf, "\n  ==> SI dressing values: cassette %zu, 2S = %d (%s) <==\n\n", k,
                          cassette.sector_catalog().sector_entry(cassette.sector_catalog().active_sector()).spin2,
                          f.path.substr(f.path.find_last_of('/') + 1).c_str());
    report::append_printf(buf, "    E0 = E_PPS = %20.12f\n", E0_);
    report::append_printf(buf,
                          "    n_q %d in %d blocks, n_d %d; B cells %zu, H_QQ cells %lld (q < q'), C entries %zu "
                          "over the cassette's %zu configurations\n",
                          nq, n_blocks, nd, B.nnz(),
                          static_cast<long long>(f.hdr.n_dress_hq_pairs) - static_cast<long long>(B.nnz()), nnz_c,
                          cassette.K_indices.size());
    report::append_printf(buf, "\n    B[d, q] = <d|H|q>\n");
    for (int d = 0; d < nd; ++d)
        for (size_t e = B.row_ptr[d]; e < B.row_ptr[d + 1]; ++e)
            report::append_printf(buf, "    %6d %6d %20.12e\n", d, B.col[e], B.val[e]);
    for (int b = 0; b < n_blocks; ++b) {
        const int q0 = Q.begin[b], m = Q.dim(b);
        report::append_printf(buf, "\n    H_QQ block %d, q in [%d, %d), E_q on the diagonal\n", b, q0, q0 + m);
        for (int r = 0; r < m; ++r) {
            buf += "   ";
            for (int c = 0; c < m; ++c)
                report::append_printf(buf, " %18.12f", v.hqq[Q.g_off[b] + static_cast<size_t>(r) * m + c]);
            buf += "\n";
        }
    }
    report::append_printf(buf, "\n    C[K, d] at the sector FONs (K = run configuration, label)\n");
    for (size_t i = 0; i < K_file.size(); ++i) {
        const int K = cassette.K_indices[i], kf = K_file[i];
        for (size_t e = v.C.row_ptr[kf]; e < v.C.row_ptr[kf + 1]; ++e)
            report::append_printf(buf, "    %6d %-10s %6d %20.12e\n", K, f.config_label(kf), v.C.col[e], v.C.val[e]);
    }
    outfile->Printf(buf);
}

si::SIRootView root_view(const HeffResult& h, const SIResult& sir) {
    si::SIRootView v;
    v.sir = &sir;
    v.n_rows = h.n_rows;
    v.E = h.E_si.data();
    v.rows = h.X_si.data();
    v.n_ghost = static_cast<int>(h.ghost_energies.size());
    v.ghost_E = h.ghost_energies.data();
    v.ghost_rows = h.ghost_coeffs.data();
    v.complete = !h.iterative && h.n_rows == h.n_physical && v.n_ghost == h.n_ghost;
    return v;
}

SpectralWeights spectral_target_weights(const si::SIRootView& v, int kw, const std::vector<SpectralTarget>& targets,
                                        const DressQPart* Q, const CsrMatrix* B, const CsrMatrix* C,
                                        std::vector<double> Zt, std::vector<double> Ud,
                                        const std::function<void(int, const double*, double*)>& apply_H,
                                        double tol, double degen_tol) {
    const SIResult& sir = *v.sir;
    const int n = sir.n_states;
    const int nT = static_cast<int>(targets.size());
    const int nc = nT * kw;
    const size_t kk = static_cast<size_t>(kw) * kw;
    SpectralWeights out;
    if (kw > v.n_rows) throw PSIEXCEPTION("reks::heff::spectral_target_weights: the window exceeds the kept roots.");
    auto A = std::make_shared<std::vector<double>>(static_cast<size_t>(n) * kw);
    for (int m = 0; m < kw; ++m)
        for (int i = 0; i < n; ++i) (*A)[static_cast<size_t>(i) * kw + m] = v.rows[static_cast<size_t>(m) * n + i];
    out.A = A;
    const double* const E = v.E;

    // e[t kw + m] = cI_m cJ_m.
    std::vector<double> e(static_cast<size_t>(nc));
    for (int t = 0; t < nT; ++t)
        for (int m = 0; m < kw; ++m) e[static_cast<size_t>(t) * kw + m] = targets[t].cI[m] * targets[t].cJ[m];

    // Channel (eigenbasis of the Q blocks, g[q, m] = 1/(E_m - lambda_q)); G^t[n, m] = (cI_m cJ_n + cJ_m cI_n) / 2 has
    // rank 2, so with pJ = Zt cJ, pI = Zt cI, qJ = Z cJ, qI = Z cI:
    //   kets Zk = g o Zt, Z = U Zk;  bras Zbk^t = g o (Zt G^t) = 1/2 g o (pJ cI^T + pI cJ^T), Zb^t = U Zbk^t;
    //   Mt = Zbk^T Zk (nc x kw),  Mt[(t, m), m'] = 1/2 sum_q g_qm g_qm' Zt_qm' (cI_m pJ_q + cJ_m pI_q),
    //   e_m -= Mt[(t, m), m] (= zb_m . z_m);
    //   zt^t = Z G^t + Zb^t = Zb^t + 1/2 (qJ cI^T + qI cJ^T),  rt^t = B zt^t,  y^t = C rt^t (Y n x nc).
    const bool chan = Q != nullptr && Q->n_q > 0 && !Zt.empty();
    const int nq = chan ? Q->n_q : 0;
    std::vector<double> Mt, Y;
    DressResponse& resp = out.resp;
    resp.spectral = true;
    resp.kw = kw;
    resp.nT = nT;
    if (chan) {
        Mt.resize(static_cast<size_t>(nc) * kw);
        Y.resize(static_cast<size_t>(n) * nc);
        const int nd = B->rows;
        resp.n_d = nd;
        resp.n_q = nq;
        std::vector<double> Zk(static_cast<size_t>(nq) * kw), Zbk(static_cast<size_t>(nq) * nc);
        std::vector<double> pI(static_cast<size_t>(nq)), pJ(pI.size());
        // p = M c for the n_q x kw matrix M and the window coefficients c of each target (pI = pJ for a state).
        auto project = [&](const double* M, const SpectralTarget& tg) {
            C_DGEMV('N', nq, kw, 1.0, const_cast<double*>(M), kw, const_cast<double*>(tg.cJ.data()), 1, 0.0,
                    pJ.data(), 1);
            if (tg.cI == tg.cJ)
                pI = pJ;
            else
                C_DGEMV('N', nq, kw, 1.0, const_cast<double*>(M), kw, const_cast<double*>(tg.cI.data()), 1, 0.0,
                        pI.data(), 1);
        };
        for (int q = 0; q < nq; ++q)
            for (int m = 0; m < kw; ++m) {
                const size_t qm = static_cast<size_t>(q) * kw + m;
                Zk[qm] = (1.0 / (E[m] - Q->lambda[q])) * Zt[qm];
            }
        for (int t = 0; t < nT; ++t) {
            const double* cI = targets[t].cI.data();
            const double* cJ = targets[t].cJ.data();
            project(Zt.data(), targets[t]);
            for (int q = 0; q < nq; ++q) {
                const double lq = Q->lambda[q];
                double* zb = Zbk.data() + static_cast<size_t>(q) * nc + static_cast<size_t>(t) * kw;
                for (int m = 0; m < kw; ++m) zb[m] = 0.5 * (1.0 / (E[m] - lq)) * (cI[m] * pJ[q] + cJ[m] * pI[q]);
            }
        }
        C_DGEMM('T', 'N', nc, kw, nq, 1.0, Zbk.data(), nc, Zk.data(), kw, 0.0, Mt.data(), kw);
        std::vector<double>().swap(Zt);
        for (int c = 0; c < nc; ++c) e[c] -= Mt[static_cast<size_t>(c) * kw + c % kw];
        resp.Z.resize(static_cast<size_t>(nq) * kw);
        resp.Zb.resize(static_cast<size_t>(nq) * nc);
        Q->from_eigenbasis(kw, Zk.data(), kw, resp.Z.data(), kw);
        Q->from_eigenbasis(nc, Zbk.data(), nc, resp.Zb.data(), nc);
        std::vector<double>().swap(Zk);
        std::vector<double>().swap(Zbk);
        resp.zt = resp.Zb;
        for (int t = 0; t < nT; ++t) {
            project(resp.Z.data(), targets[t]);
            double* zt = resp.zt.data() + static_cast<size_t>(t) * kw;
            C_DGER(nq, kw, 0.5, pJ.data(), 1, const_cast<double*>(targets[t].cI.data()), 1, zt, nc);
            C_DGER(nq, kw, 0.5, pI.data(), 1, const_cast<double*>(targets[t].cJ.data()), 1, zt, nc);
        }
        resp.rt.resize(static_cast<size_t>(nd) * nc);
        csr_gather(*B, nc, resp.zt.data(), nc, resp.rt.data(), nc, false, false);
        csr_gather(*C, nc, resp.rt.data(), nc, Y.data(), nc, false, false);
        resp.Ud = std::move(Ud);
        resp.row_live.assign(static_cast<size_t>(nd) + nq, 0);
        auto any_nonzero = [](const double* row, int len) {
            for (int k = 0; k < len; ++k)
                if (row[k] != 0.0) return true;
            return false;
        };
        for (int d = 0; d < nd; ++d) resp.row_live[d] = any_nonzero(resp.Ud.data() + static_cast<size_t>(d) * kw, kw);
        for (int q = 0; q < nq; ++q)
            resp.row_live[nd + q] = any_nonzero(resp.Z.data() + static_cast<size_t>(q) * kw, kw) ||
                                    any_nonzero(resp.Zb.data() + static_cast<size_t>(q) * nc, nc);
    }

    // lambda (n x nc) and x[m', t kw + m] = a_m'^T y^t_m: the window excluded, column (t, m) at E_m.
    // Without the channel lambda = 0 and x = 0 (y = 0): neither is formed nor read. With it, lambda = 0 when no root
    // lies outside the window (no partner, ghost or complement): lambda is released and not read.
    std::vector<double> lambda, x;
    const bool has_x = chan && nc > 0;
    bool has_lambda = false;
    // Y is read again only by the rank-deficient factors.
    const bool rank_deficient = !sir.s_evals.empty() && sir.s_rank < n;
    if (has_x) {
        std::vector<double> E_col(static_cast<size_t>(nc));
        for (int t = 0; t < nT; ++t) std::copy_n(E, kw, E_col.data() + static_cast<size_t>(t) * kw);
        si::PolarizerResponse pr = si::polarizer_response(v, 0, kw, Y, nc, E_col.data(), nullptr, tol, degen_tol);
        has_lambda = pr.n_spectral > 0 || pr.complement;
        if (has_lambda) lambda = std::move(pr.lambda0);
        x = std::move(pr.excl_G);
        out.min_ghost_gap = pr.min_ghost_gap;
        out.complement = pr.complement;
        out.pcg = std::move(pr.pcg);
        for (double l : lambda) out.max_lambda = std::max(out.max_lambda, std::abs(l));
        if (!rank_deficient) std::vector<double>().swap(Y);
    }

    // Per target: bH = A Rh + lambda,  vS = A Rs + diag(E_t - E_m) lambda (column m), with (m' row, m column)
    //   Rh[m, m] = e_m,  Rh[m', m] = rho_mm' (m' > m);
    //   Rs[m, m] = (E_t - E_m) e_m,  Rs[m', m] = (E_t - (E_m + E_m')/2) rho_mm' (m' > m),
    //   Rs[m', m] -= x_m'm / 2 + [transition] (dE/2) cI_m cJ_m' (every m');
    //   rho_mm' = cI_m cJ_m' + cI_m' cJ_m - Mt[(t, m), m'] - Mt[(t, m'), m]  (kappa_q = -g_qm g_qm').
    out.h.resize(nT);
    out.s.resize(nT);
    std::vector<double> Rh(kk), Rs(kk);
    for (int t = 0; t < nT; ++t) {
        const SpectralTarget& tg = targets[t];
        const double* cI = tg.cI.data();
        const double* cJ = tg.cJ.data();
        const double* et = e.data() + static_cast<size_t>(t) * kw;
        const double* Mtt = chan ? Mt.data() + static_cast<size_t>(t) * kk : nullptr;
        double max_rho = out.max_rho;
        // Row m' of Rh and Rs, column m.
#pragma omp parallel for schedule(static) reduction(max : max_rho)
        for (int mp = 0; mp < kw; ++mp) {
            double* rh = Rh.data() + static_cast<size_t>(mp) * kw;
            double* rs = Rs.data() + static_cast<size_t>(mp) * kw;
            const double* xr = has_x ? x.data() + static_cast<size_t>(mp) * nc + static_cast<size_t>(t) * kw : nullptr;
            for (int m = 0; m < kw; ++m) {
                double h_v = 0.0, s_v = 0.0;
                if (m == mp) {
                    h_v = et[m];
                    s_v = (tg.E_t - E[m]) * et[m];
                } else if (mp > m) {
                    double rho = cI[m] * cJ[mp] + cI[mp] * cJ[m];
                    if (Mtt != nullptr)
                        rho = rho - Mtt[static_cast<size_t>(m) * kw + mp] - Mtt[static_cast<size_t>(mp) * kw + m];
                    max_rho = std::max(max_rho, std::abs(rho));
                    h_v = rho;
                    s_v = (tg.E_t - 0.5 * (E[m] + E[mp])) * rho;
                }
                if (xr != nullptr) s_v -= 0.5 * xr[m];
                if (tg.transition) s_v -= 0.5 * tg.dE * cI[m] * cJ[mp];
                rh[m] = h_v;
                rs[m] = s_v;
            }
        }
        out.max_rho = max_rho;
        std::vector<double>& h = out.h[t];
        std::vector<double>& s = out.s[t];
        // h = A Rh (Rh lower triangular: TRMM on a copy of A) + lambda;  s = A Rs + diag(E_t - E_m) lambda.
        h = *A;
        s.resize(static_cast<size_t>(n) * kw);
        if (has_lambda)
            for (int i = 0; i < n; ++i)
                for (int m = 0; m < kw; ++m) {
                    const double l = lambda[static_cast<size_t>(i) * nc + static_cast<size_t>(t) * kw + m];
                    s[static_cast<size_t>(i) * kw + m] = (tg.E_t - E[m]) * l;
                }
        if (n > 0 && kw > 0) {
            C_DTRMM('R', 'L', 'N', 'N', n, kw, 1.0, Rh.data(), kw, h.data(), kw);
            C_DGEMM('N', 'N', n, kw, kw, 1.0, A->data(), kw, Rs.data(), kw, has_lambda ? 1.0 : 0.0, s.data(), kw);
        }
        if (has_lambda)
            for (int i = 0; i < n; ++i)
                for (int m = 0; m < kw; ++m)
                    h[static_cast<size_t>(i) * kw + m] +=
                        lambda[static_cast<size_t>(i) * nc + static_cast<size_t>(t) * kw + m];
    }
    std::vector<double>().swap(lambda);
    std::vector<double>().swap(x);

    // Rank-deficient S: x-columns [H A_W | H bH^t + y^t], z-columns [A_W | bH^t] (t ascending); target t takes the
    // bilinears (H bH_m + y_m, a_m) and (H a_m, bH_m).
    out.rd.resize(nT);
    if (rank_deficient && nT > 0) {
        const int mz = kw + nc;
        std::vector<double> Zr(static_cast<size_t>(n) * mz), HZ(Zr.size());
        for (int i = 0; i < n; ++i) {
            double* zr = Zr.data() + static_cast<size_t>(i) * mz;
            std::copy_n(A->data() + static_cast<size_t>(i) * kw, kw, zr);
            for (int t = 0; t < nT; ++t)
                std::copy_n(out.h[t].data() + static_cast<size_t>(i) * kw, kw, zr + kw + static_cast<size_t>(t) * kw);
        }
        apply_H(mz, Zr.data(), HZ.data());
        if (chan)
            for (int i = 0; i < n; ++i)
                for (int c = 0; c < nc; ++c)
                    HZ[static_cast<size_t>(i) * mz + kw + c] += Y[static_cast<size_t>(i) * nc + c];
        std::vector<cpreks::RdBilinear> bil;
        std::vector<int> ends(static_cast<size_t>(nT));
        for (int t = 0; t < nT; ++t) {
            for (int m = 0; m < kw; ++m) {
                const int col = kw + t * kw + m;
                bil.push_back({col, 1.0, m});
                bil.push_back({m, 1.0, col});
            }
            ends[t] = static_cast<int>(bil.size());
        }
        out.rd = cpreks::rd_factors(sir, mz, HZ.data(), mz, Zr.data(), bil, ends);
        // max |(I - P) y|: the rows g of the factors of the y-columns alone.
        if (chan && report::reports(4)) {
            const std::vector<cpreks::RdFactors> fy =
                cpreks::rd_factors(sir, nc, Y.data(), nc, Y.data(), {{0, 0.0, 0}}, {1});
            if (!fy.empty() && fy[0].layout)
                for (double gy : fy[0].layout->g) out.max_null_y = std::max(out.max_null_y, std::abs(gy));
        }
    }
    return out;
}

Adjoint adjoint(studio::grad::GradDeck& deck, const std::vector<SIResult>& si_results, std::vector<HeffResult>& heff,
                const cpreks::FonSystem& fsys, const studio::Cassette& sa_cassette, int K_pps,
                const studio::Reel& reel, double tol, double degen_tol) {
    Adjoint out(si_results.size());
    bool any_scalar = false;
    for (size_t ce = 0; ce < si_results.size(); ++ce) {
        std::vector<int> mine;
        for (size_t t = 0; t < deck.targets.size(); ++t)
            if (static_cast<size_t>(deck.targets[t].cassette) == ce) mine.push_back(static_cast<int>(t));
        const SIResult& sir = si_results[ce];
        if (ce < heff.size() && heff[ce].spectral) {
            HeffResult& h = heff[ce];
            if (!mine.empty()) {
                const int n = sir.n_states, kw = h.k_win;
                if (h.has_dressing && kw > 0 && h.shared == nullptr)
                    throw PSIEXCEPTION("reks::heff::adjoint: the Spectral window channel was not kept.");
                // c~ = A_W^T S Psi of each target row; E~_I = c~_I^T (diag(E_W) + Delta) c~_I.
                auto window_coeffs = [&](const std::vector<double>& psi) {
                    std::vector<double> Sp(static_cast<size_t>(n)), cw(static_cast<size_t>(kw));
                    sir.overlap.multiply(psi.data(), Sp.data(), n);
                    C_DGEMV('N', kw, n, 1.0, h.X_si.data(), n, Sp.data(), 1, 0.0, cw.data(), 1);
                    return cw;
                };
                auto heff_energy = [&](const std::vector<double>& cw) {
                    double E = 0.0;
                    for (int m = 0; m < kw; ++m) {
                        E += h.E_si[m] * cw[m] * cw[m];
                        for (int l = 0; l < kw; ++l) E += cw[m] * h.Delta[static_cast<size_t>(m) * kw + l] * cw[l];
                    }
                    return E;
                };
                std::vector<SpectralTarget> st(mine.size());
                for (size_t a = 0; a < mine.size(); ++a) {
                    const studio::grad::GradTarget& tg = deck.targets[mine[a]];
                    st[a].cJ = window_coeffs(tg.c);
                    st[a].E_t = tg.E_m;
                    st[a].transition = !tg.c_bra.empty();
                    if (st[a].transition) {
                        st[a].cI = window_coeffs(tg.c_bra);
                        st[a].dE = tg.E_m - heff_energy(st[a].cI);
                    } else {
                        st[a].cI = st[a].cJ;
                    }
                }
                const bool chan = h.shared != nullptr && !h.Zt.empty();
                SIHamiltonian::ScatterBuffers work;
                auto apply_H = [&](int nv, const double* X, double* HX) {
                    sir.hamiltonian.multiply(nv, nv, X, HX, work);
                };
                SpectralWeights w = spectral_target_weights(
                    root_view(h, sir), kw, st, chan ? h.shared->q.get() : nullptr, chan ? &h.shared->B : nullptr,
                    chan ? &h.C : nullptr, std::move(h.Zt), std::move(h.Ud), apply_H, tol, degen_tol);
                for (size_t a = 0; a < mine.size(); ++a) {
                    studio::grad::GradTarget& tg = deck.targets[mine[a]];
                    tg.n_slot = kw;
                    tg.slot_u = w.A;
                    tg.slot_h = std::move(w.h[a]);
                    tg.slot_s = std::move(w.s[a]);
                    tg.rd = w.rd[a].layout ? std::make_shared<const cpreks::RdFactors>(std::move(w.rd[a])) : nullptr;
                }
                if (report::reports(4))
                    outfile->Printf("       Spectral response, cassette %zu: %zu targets, window k' = %d, %d fold "
                                    "columns (n_d %d, n_q %d), max |lambda| %.3e, max |rho| %.3e, "
                                    "max |(I - P) y| %.3e, min |E_m - E_ghost| %.3e\n",
                                    ce, mine.size(), kw, chan ? kw * (static_cast<int>(mine.size()) + 1) : 0,
                                    w.resp.n_d, w.resp.n_q, w.max_lambda, w.max_rho, w.max_null_y, w.min_ghost_gap);
                if (report::reports(4) && w.complement)
                    outfile->Printf("       Spectral complement solve, cassette %zu: %d Davidson rows (%d deflated), %s\n",
                                    ce, h.n_rows, w.pcg.n_deflated, w.pcg.summary().c_str());
                if (chan) {
                    out.resp[ce] = std::move(w.resp);
                    out.of[ce] = &out.resp[ce];
                }
            }
            std::vector<double>().swap(h.Zt);
            std::vector<double>().swap(h.Ud);
            std::vector<double>().swap(h.ghost_coeffs);
            h.C = CsrMatrix();
            h.shared.reset();
            continue;
        }
        const auto& D = sir.hamiltonian.dressing;
        if (!D || mine.empty()) continue;
        any_scalar = true;
        std::vector<const double*> c, cb;
        for (int t : mine) {
            const auto& tg = deck.targets[t];
            c.push_back(tg.c.data());
            cb.push_back(tg.c_bra.empty() ? tg.c.data() : tg.c_bra.data());
        }
        out.resp[ce] = dress_response(*D, static_cast<int>(c.size()), c.data(), cb.data());
        out.of[ce] = &out.resp[ce];
        if (report::reports(4)) {
            const auto& live = out.resp[ce].row_live;
            outfile->Printf("       dressing response, cassette %zu: %zu columns, n_d %d, n_q %d, nnz(C) %zu, "
                            "nnz(B) %zu, live dress rows %lld of %zu\n",
                            ce, c.size(), out.resp[ce].n_d, out.resp[ce].n_q, D->C.nnz(), D->shared->B.nnz(),
                            static_cast<long long>(std::count(live.begin(), live.end(), 1)), live.size());
        }
    }
    if (any_scalar) out.e0 = cpreks::dress_e0_terms(fsys, sa_cassette, K_pps, reel);
    return out;
}

ExportedH exported_hamiltonian(const SIResult& sir, const HeffResult* heff, bool with_D) {
    ExportedH out;
    if (heff != nullptr && heff->spectral) {
        out.H = sir.hamiltonian.dense();
        if (!heff->has_dressing) return out;
        // D_W = SA^T Delta SA, SA = A_W^T S (k' x n, rows S a_m), symmetrized; H = H_SI + D_W.
        const int n = sir.n_states, kw = heff->k_win;
        std::vector<double> SA(static_cast<size_t>(kw) * n), T(static_cast<size_t>(kw) * n),
            D(static_cast<size_t>(n) * n, 0.0);
        for (int m = 0; m < kw; ++m)
            sir.overlap.multiply(heff->X_si.data() + static_cast<size_t>(m) * n, SA.data() + static_cast<size_t>(m) * n,
                                 n);
        if (kw > 0 && n > 0) {
            C_DGEMM('N', 'N', kw, n, kw, 1.0, const_cast<double*>(heff->Delta.data()), kw, SA.data(), n, 0.0,
                    T.data(), n);
            C_DGEMM('T', 'N', n, n, kw, 1.0, SA.data(), n, T.data(), n, 0.0, D.data(), n);
        }
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j) {
                const double v = 0.5 * (D[static_cast<size_t>(i) * n + j] + D[static_cast<size_t>(j) * n + i]);
                D[static_cast<size_t>(i) * n + j] = v;
                D[static_cast<size_t>(j) * n + i] = v;
            }
        for (size_t x = 0; x < D.size(); ++x) out.H[x] += D[x];
        if (with_D) {
            out.D = std::move(D);
            out.has_D = true;
        }
        return out;
    }
    if (with_D && sir.hamiltonian.dressing) {
        out.D = sir.hamiltonian.dressing->dense();
        out.has_D = true;
    }
    out.H = sir.hamiltonian.dense(out.has_D ? &out.D : nullptr);
    return out;
}

}  // namespace heff
}  // namespace reks
}  // namespace psi
