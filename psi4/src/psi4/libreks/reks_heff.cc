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

HeffResult Phase::spectral(size_t kc, const studio::Cassette& cassette, SIResult& sir, double degen_tol) {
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
    int kw = k;
    while (kw > 0 && kw < h.n_rows && h.E_si[kw] - h.E_si[kw - 1] <= degen_tol) ++kw;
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
        if (nq > 0) {
            // Columns m < k' (and the edge row k' when computed): Z = B^T C^T A, Zt = U^T Z.
            const int nz = kw + (h.has_edge ? 1 : 0);
            const CsrMatrix Ct = cassette_c(df.values, K_file).transpose();
            std::vector<double> X(static_cast<size_t>(n) * nz), Ud(static_cast<size_t>(Ct.rows) * nz),
                Z(static_cast<size_t>(nq) * nz), Zt(static_cast<size_t>(nq) * nz);
            for (int i = 0; i < n; ++i)
                for (int m = 0; m < nz; ++m)
                    X[static_cast<size_t>(i) * nz + m] = h.X_si[static_cast<size_t>(m) * n + i];
            csr_gather(Ct, nz, X.data(), nz, Ud.data(), nz, false, false);
            csr_gather(df.shared->Bt, nz, Ud.data(), nz, Z.data(), nz, false, false);
            Q.to_eigenbasis(nz, Z.data(), nz, Zt.data(), nz);

            // R[q, m] = Zt[q, m] / (E_m - lambda_q) over the nz columns,  M = Zt^T R,  Delta = (M + M^T) / 2 on
            // the window; the edge column gives Delta[m, k'] for the boundary print.
            std::vector<double> R(static_cast<size_t>(nq) * nz);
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

Adjoint adjoint(const studio::grad::GradDeck& deck, const std::vector<SIResult>& si_results,
                const cpreks::FonSystem& fsys, const studio::Cassette& sa_cassette, int K_pps,
                const studio::Reel& reel) {
    Adjoint out(si_results.size());
    for (size_t ce = 0; ce < si_results.size(); ++ce) {
        const auto& D = si_results[ce].hamiltonian.dressing;
        if (!D) continue;
        std::vector<const double*> c, cb;
        for (const auto& tg : deck.targets) {
            if (static_cast<size_t>(tg.cassette) != ce) continue;
            c.push_back(tg.c.data());
            cb.push_back(tg.c_bra.empty() ? tg.c.data() : tg.c_bra.data());
        }
        if (c.empty()) continue;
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
    out.e0 = cpreks::dress_e0_terms(fsys, sa_cassette, K_pps, reel);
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
