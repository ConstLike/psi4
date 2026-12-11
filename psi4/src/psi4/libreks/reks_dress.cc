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

#include "reks_dress.h"
#include "reks_arch.h"
#include "reks_cassette.h"
#include "reks_math.h"
#include "reks_reel.h"
#include "reks_studio_eval.h"
#include "psi4/libpsi4util/exception.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace psi {
namespace reks {

void DressQPart::block_layout(const std::vector<int>& begin, std::vector<int>& block_of_q, std::vector<size_t>& g_off) {
    const int nb = static_cast<int>(begin.size()) - 1;
    g_off.assign(static_cast<size_t>(nb) + 1, 0);
    block_of_q.assign(nb > 0 ? static_cast<size_t>(begin.back()) : 0, 0);
    for (int b = 0; b < nb; ++b) {
        const size_t m = static_cast<size_t>(begin[b + 1] - begin[b]);
        g_off[b + 1] = g_off[b] + m * m;
        std::fill(block_of_q.begin() + begin[b], block_of_q.begin() + begin[b + 1], b);
    }
}

DressQPart DressQPart::decompose(std::vector<int> block_begin, const std::vector<double>& hqq) {
    DressQPart Q;
    Q.begin = std::move(block_begin);
    const int nb = Q.n_blocks();
    Q.n_q = nb > 0 ? Q.begin.back() : 0;
    block_layout(Q.begin, Q.block_of_q, Q.g_off);
    Q.U.assign(Q.g_off.back(), 0.0);
    Q.lambda.assign(static_cast<size_t>(Q.n_q), 0.0);
    // Per block: H_QQ^b = U lambda U^T, U[r*m + k] = component r of vector k. A LAPACK failure is
    // recorded per block and thrown after the parallel region.
    std::vector<EigenStatus> blk_status(nb);
#pragma omp parallel for schedule(dynamic, 1)
    for (int b = 0; b < nb; ++b) {
        const int m = Q.dim(b);
        if (m == 0) continue;
        std::vector<double> lam, U;
        blk_status[b] = lapack_diagonalize_consume_status(
            std::vector<double>(hqq.begin() + Q.g_off[b], hqq.begin() + Q.g_off[b + 1]), m, lam, U);
        if (blk_status[b].info != 0) continue;
        std::copy(U.begin(), U.end(), Q.U.begin() + Q.g_off[b]);
        std::copy(lam.begin(), lam.end(), Q.lambda.begin() + Q.begin[b]);
    }
    for (const EigenStatus& status : blk_status) throw_on_lapack_failure(status);
    return Q;
}

void DressQPart::form_tiles(double E0, bool keep_U) {
    const int nb = n_blocks();
    std::vector<double> gaps(static_cast<size_t>(nb), std::numeric_limits<double>::infinity());
    // Per block: G_b = (U diag(1 / (E0 - lambda))) U^T, written over U_b (into G with keep_U); G_b is finite
    // iff every 1 / (E0 - lambda_k) is.
    if (keep_U) G.resize(U.size());
    double* const out = keep_U ? G.data() : U.data();
    int intruder = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(max : intruder)
    for (int b = 0; b < nb; ++b) {
        const int m = dim(b);
        if (m == 0) continue;
        double* const Ub = U.data() + g_off[b];
        const double* const lam = lambda.data() + begin[b];
        std::vector<double> UG(static_cast<size_t>(m) * m);
        for (int r = 0; r < m; ++r)
            for (int k = 0; k < m; ++k) UG[static_cast<size_t>(r) * m + k] = Ub[static_cast<size_t>(r) * m + k] / (E0 - lam[k]);
        if (keep_U) {
            C_DGEMM('N', 'T', m, m, m, 1.0, UG.data(), m, Ub, m, 0.0, out + g_off[b], m);
        } else {
            // The product reads U_b, so it lands in a buffer before overwriting U_b.
            std::vector<double> Gb(static_cast<size_t>(m) * m);
            C_DGEMM('N', 'T', m, m, m, 1.0, UG.data(), m, Ub, m, 0.0, Gb.data(), m);
            std::copy(Gb.begin(), Gb.end(), Ub);
        }
        double g = std::numeric_limits<double>::infinity();
        for (int k = 0; k < m; ++k) {
            g = std::min(g, std::abs(E0 - lam[k]));
            if (!std::isfinite(1.0 / (E0 - lam[k]))) intruder = 1;
        }
        gaps[b] = g;
    }
    if (intruder)
        throw PSIEXCEPTION("reks::DressQPart: the propagator (E0 - H_QQ)^-1 is not finite: E0 meets an eigenvalue "
                           "of a Q block");
    if (!keep_U) {
        G = std::move(U);
        U = std::vector<double>();
    }
    min_gap = nb > 0 ? *std::min_element(gaps.begin(), gaps.end()) : 0.0;
}

void DressQPart::to_eigenbasis(int nv, const double* Z, int ldz, double* Zt, int ldt) const {
    // Per block: Zt_b = U_b^T Z_b on the nv-column panel.
#pragma omp parallel for schedule(dynamic, 1)
    for (int b = 0; b < n_blocks(); ++b) {
        const int m = dim(b);
        if (m == 0) continue;
        const size_t q0 = static_cast<size_t>(begin[b]);
        C_DGEMM('T', 'N', m, nv, m, 1.0, const_cast<double*>(U.data() + g_off[b]), m,
                const_cast<double*>(Z + q0 * ldz), ldz, 0.0, Zt + q0 * ldt, ldt);
    }
}

void DressQPart::from_eigenbasis(int nv, const double* Xt, int ldt, double* X, int ldx) const {
    // Per block: X_b = U_b Xt_b on the nv-column panel.
#pragma omp parallel for schedule(dynamic, 1)
    for (int b = 0; b < n_blocks(); ++b) {
        const int m = dim(b);
        if (m == 0) continue;
        const size_t q0 = static_cast<size_t>(begin[b]);
        C_DGEMM('N', 'N', m, nv, m, 1.0, const_cast<double*>(U.data() + g_off[b]), m,
                const_cast<double*>(Xt + q0 * ldt), ldt, 0.0, X + q0 * ldx, ldx);
    }
}

void DressQPart::apply(int nv, const double* Z, int ldz, double* Zout, int ldo, bool absolute) const {
    // Per block: Zout_b = G_b Z_b (|G_b| with absolute) on the nv-column panel.
#pragma omp parallel for schedule(dynamic, 1)
    for (int b = 0; b < n_blocks(); ++b) {
        const int m = dim(b);
        if (m == 0) continue;
        std::vector<double> Gabs;
        const double* Gb = G.data() + g_off[b];
        if (absolute) {
            Gabs.assign(Gb, Gb + static_cast<size_t>(m) * m);
            for (double& x : Gabs) x = std::abs(x);
            Gb = Gabs.data();
        }
        const size_t q0 = static_cast<size_t>(begin[b]);
        C_DGEMM('N', 'N', m, nv, m, 1.0, const_cast<double*>(Gb), m, const_cast<double*>(Z + q0 * ldz), ldz, 0.0,
                Zout + q0 * ldo, ldo);
    }
}

namespace {

/// Buffers of dress_tile, reused across the tiles of one thread.
struct TileWork {
    std::vector<double> W, T;
    std::vector<int> col_of_block;  ///< first compact column of block b if hit, else -1
    std::vector<int> hit;           ///< hit blocks, ascending
};

/// tile (m x m, row-major) = W G W^T over the configurations idx[0..m), on the n_hit columns of the Q blocks that
/// C[idx, :] B reaches (the hit blocks h, laid out back to back):
///   W = (C[idx, :] B)[:, hit] (m x n_hit),  T_h = W_h G_h,  tile = T W^T.
void dress_tile(const CsrMatrix& C, const CsrMatrix& B, const DressQPart& Q, const int* idx, int m, double* tile,
                TileWork& ws) {
    if (ws.col_of_block.size() != static_cast<size_t>(Q.n_blocks())) ws.col_of_block.assign(Q.n_blocks(), -1);
    ws.hit.clear();
    for (int r = 0; r < m; ++r) {
        const int K = idx[r];
        for (size_t e = C.row_ptr[K]; e < C.row_ptr[K + 1]; ++e) {
            const int dd = C.col[e];
            for (size_t f = B.row_ptr[dd]; f < B.row_ptr[dd + 1]; ++f) {
                const int b = Q.block_of_q[B.col[f]];
                if (ws.col_of_block[b] < 0) {
                    ws.col_of_block[b] = 0;
                    ws.hit.push_back(b);
                }
            }
        }
    }
    std::sort(ws.hit.begin(), ws.hit.end());
    int nh = 0;
    for (int b : ws.hit) {
        ws.col_of_block[b] = nh;
        nh += Q.dim(b);
    }
    if (nh == 0) {
        std::fill_n(tile, static_cast<size_t>(m) * m, 0.0);
        return;
    }
    ws.W.assign(static_cast<size_t>(m) * nh, 0.0);
    ws.T.resize(static_cast<size_t>(m) * nh);
    for (int r = 0; r < m; ++r) {
        double* const wr = ws.W.data() + static_cast<size_t>(r) * nh;
        const int K = idx[r];
        for (size_t e = C.row_ptr[K]; e < C.row_ptr[K + 1]; ++e) {
            const int dd = C.col[e];
            const double cKd = C.val[e];
            for (size_t f = B.row_ptr[dd]; f < B.row_ptr[dd + 1]; ++f) {
                const int q = B.col[f];
                const int b = Q.block_of_q[q];
                wr[ws.col_of_block[b] + q - Q.begin[b]] += cKd * B.val[f];
            }
        }
    }
    for (int b : ws.hit) {
        const int mb = Q.dim(b);
        const int c0 = ws.col_of_block[b];
        C_DGEMM('N', 'N', m, mb, mb, 1.0, ws.W.data() + c0, nh, const_cast<double*>(Q.G.data() + Q.g_off[b]), mb, 0.0,
                ws.T.data() + c0, nh);
        ws.col_of_block[b] = -1;
    }
    C_DGEMM('N', 'T', m, m, nh, 1.0, ws.T.data(), nh, ws.W.data(), nh, 0.0, tile, m);
}

}  // namespace

Dressing Dressing::build(std::shared_ptr<const DressShared> shared, CsrMatrix C, const BlockedMatrix& layout) {
    Dressing D;
    D.shared = std::move(shared);
    D.C = std::move(C);
    D.Ct = D.C.transpose();
    const int n = D.C.rows;
    const CsrMatrix& B = D.shared->B;
    const DressQPart& Q = *D.shared->q;
    D.d.assign(n, 0.0);
    D.D_blk.reset(n, layout.blocks);
    // Per overlap block c: D_blk_c = W_c G W_c^T (dress_tile), d_i its diagonal.
#pragma omp parallel
    {
        TileWork ws;
#pragma omp for schedule(dynamic, 1)
        for (int c = 0; c < layout.n_blocks(); ++c) {
            const std::vector<int>& idx = layout.blocks[c];
            const int m = static_cast<int>(idx.size());
            if (m == 0 || Q.n_q == 0) continue;
            double* const tile = D.D_blk.tile(c);
            dress_tile(D.C, B, Q, idx.data(), m, tile, ws);
            for (int r = 0; r < m; ++r) D.d[idx[r]] = tile[static_cast<size_t>(r) * m + r];
        }
    }
    return D;
}

std::vector<double> Dressing::dense() const {
    const int n = C.rows;
    std::vector<double> Dd(static_cast<size_t>(n) * n, 0.0);
    if (n == 0 || shared->q->n_q == 0) return Dd;
    std::vector<int> all(n);
    std::iota(all.begin(), all.end(), 0);
    TileWork ws;
    dress_tile(C, shared->B, *shared->q, all.data(), n, Dd.data(), ws);
    return Dd;
}

void Dressing::fold(int nv, int ldx, const double* X, double* U, double* Z, double* GZ, double* R,
                    bool absolute) const {
    // U = C^T X, Z = B^T U, GZ = Q Z (Q = shared->q), R = B GZ; U, Z, GZ, R have stride nv.
    csr_gather(Ct, nv, X, ldx, U, nv, false, absolute);
    csr_gather(shared->Bt, nv, U, nv, Z, nv, false, absolute);
    shared->q->apply(nv, Z, nv, GZ, nv, absolute);
    csr_gather(shared->B, nv, GZ, nv, R, nv, false, absolute);
}

void Dressing::apply(int nv, int ld, const double* X, double* Y, bool absolute) const {
    // fold (R into U), then Y += C U; intermediates n_d x nv and n_q x nv, stride nv.
    const size_t nu = static_cast<size_t>(C.cols) * nv, nz = static_cast<size_t>(shared->B.cols) * nv;
    if (work_u.size() < nu) work_u.resize(nu);
    if (work_z.size() < nz) work_z.resize(nz);
    if (work_gz.size() < nz) work_gz.resize(nz);
    double* U = work_u.data();
    fold(nv, ld, X, U, work_z.data(), work_gz.data(), U, absolute);
    csr_gather(C, nv, U, nv, Y, ld, true, absolute);
}

DressResponse dress_response(const Dressing& D, int nT, const double* const* c, const double* const* cb) {
    DressResponse out;
    const int n = D.C.rows;
    const int nd = D.C.cols, nq = D.shared->B.cols;
    const int nv = 2 * nT;
    out.nT = nT;
    out.n_d = nd;
    out.n_q = nq;
    out.u.assign(static_cast<size_t>(nd) * nv, 0.0);
    out.r.assign(static_cast<size_t>(nd) * nv, 0.0);
    out.z.assign(static_cast<size_t>(nq) * nv, 0.0);
    out.e.assign(static_cast<size_t>(nT), 0.0);
    out.row_live.assign(static_cast<size_t>(nd) + nq, 0);
    if (nT == 0 || nq == 0) return out;
    // X (n x 2 nT): column 2t = c_t, 2t + 1 = cb_t.
    std::vector<double> X(static_cast<size_t>(n) * nv);
    for (int i = 0; i < n; ++i)
        for (int t = 0; t < nT; ++t) {
            X[static_cast<size_t>(i) * nv + 2 * t] = c[t][i];
            X[static_cast<size_t>(i) * nv + 2 * t + 1] = cb[t][i];
        }
    std::vector<double> Zq(static_cast<size_t>(nq) * nv);
    D.fold(nv, nv, X.data(), out.u.data(), Zq.data(), out.z.data(), out.r.data(), false);
    for (int q = 0; q < nq; ++q) {
        const double* zq = out.z.data() + static_cast<size_t>(q) * nv;
        for (int t = 0; t < nT; ++t) out.e[t] -= zq[2 * t + 1] * zq[2 * t];
    }
    auto any_nonzero = [nv](const double* row) {
        for (int k = 0; k < nv; ++k)
            if (row[k] != 0.0) return true;
        return false;
    };
    for (int d = 0; d < nd; ++d) out.row_live[d] = any_nonzero(out.u.data() + static_cast<size_t>(d) * nv);
    for (int q = 0; q < nq; ++q) out.row_live[nd + q] = any_nonzero(out.z.data() + static_cast<size_t>(q) * nv);
    return out;
}

void Dressing::apply_blocks(int nv, int ld, const double* X, double* Y, double sign) const {
    // Per overlap block: Y[idx, :] += sign D_blk_c X[idx, :]; the blocks partition the rows. Xc, Yc: the block's
    // gathered rows, per-thread buffers.
#pragma omp parallel
    {
        studio::UninitVector<double> Xc, Yc;
#pragma omp for schedule(dynamic, 1)
        for (int c = 0; c < D_blk.n_blocks(); ++c) {
            const std::vector<int>& idx = D_blk.blocks[c];
            const int m = static_cast<int>(idx.size());
            if (m == 0) continue;
            const size_t mn = static_cast<size_t>(m) * nv;
            if (Xc.size() < mn) {
                Xc.resize(mn);
                Yc.resize(mn);
            }
            for (int r = 0; r < m; ++r)
                std::copy_n(X + static_cast<size_t>(idx[r]) * ld, nv, Xc.data() + static_cast<size_t>(r) * nv);
            C_DGEMM('N', 'N', m, nv, m, sign, const_cast<double*>(D_blk.tile(c)), m, Xc.data(), nv, 0.0, Yc.data(),
                    nv);
            for (int r = 0; r < m; ++r) {
                double* const yr = Y + static_cast<size_t>(idx[r]) * ld;
                const double* const src = Yc.data() + static_cast<size_t>(r) * nv;
                for (int v = 0; v < nv; ++v) yr[v] += src[v];
            }
        }
    }
}

double Dressing::chain_length() const {
    // A component of each stage of apply (C^T, B^T, G, B, C) is a sum of r products, r its longest row, with at
    // most r roundings (Higham, Accuracy and Stability of Numerical Algorithms, 2nd ed., SIAM, 2002, Sec. 3.1);
    // the stages chain, and Y += D X adds one rounding:
    //   m = r(C^T) + r(B^T) + max_b dim(b) + r(B) + r(C) + 1.
    int mb = 0;
    for (int b = 0; b < shared->q->n_blocks(); ++b) mb = std::max(mb, shared->q->dim(b));
    return static_cast<double>(Ct.max_row() + shared->Bt.max_row() + mb + shared->B.max_row() + C.max_row() + 1);
}

std::shared_ptr<const DressShared> make_dress_shared(DressValues& values, std::shared_ptr<const DressQPart> q) {
    auto shared = std::make_shared<DressShared>();
    shared->B = std::move(values.B);
    values.B = CsrMatrix();
    shared->Bt = shared->B.transpose();
    shared->q = std::move(q);
    return shared;
}

CsrMatrix cassette_c(const DressValues& values, const std::vector<int>& K_file) {
    const CsrMatrix& Cf = values.C;
    CsrMatrix C;
    C.rows = static_cast<int>(K_file.size());
    C.cols = Cf.cols;
    C.row_ptr.assign(K_file.size() + 1, 0);
    for (size_t i = 0; i < K_file.size(); ++i) {
        const int K = K_file[i];
        C.row_ptr[i + 1] = C.row_ptr[i] + (Cf.row_ptr[K + 1] - Cf.row_ptr[K]);
    }
    C.col.resize(C.row_ptr.back());
    C.val.resize(C.row_ptr.back());
    for (size_t i = 0; i < K_file.size(); ++i) {
        const int K = K_file[i];
        std::copy(Cf.col.begin() + Cf.row_ptr[K], Cf.col.begin() + Cf.row_ptr[K + 1], C.col.begin() + C.row_ptr[i]);
        std::copy(Cf.val.begin() + Cf.row_ptr[K], Cf.val.begin() + Cf.row_ptr[K + 1], C.val.begin() + C.row_ptr[i]);
    }
    return C;
}

std::shared_ptr<const Dressing> cassette_dressing(const DressValues& values, std::shared_ptr<const DressShared> shared,
                                                  const std::vector<int>& K_file, const BlockedMatrix& layout) {
    return std::make_shared<const Dressing>(Dressing::build(std::move(shared), cassette_c(values, K_file), layout));
}

void dress_file_values(const studio::Cassette& si_cassette, const studio::Reel& reel, const ActiveEriTiles& eri,
                       bool with_hqq, DressValues& v) {
    const studio::CatalogFile& f = si_cassette.sector_catalog().file();
    const studio::CatalogData& h = f.hdr;
    const int nd = static_cast<int>(h.n_dress_d);
    const int nq = static_cast<int>(h.n_dress_q);
    const studio::coupling::CouplingPools cp = f.dress_coupling_pools();
    const studio::SelectorPacks packs = studio::decode_dress_selector_packs(f);
    // The cells name microstates in the file's ids (head and tail).
    const studio::FileLView<double> E_file(si_cassette, reel.E_L);
    const studio::FileLView<int> fock_row_file(si_cassette, reel.fock_act_row);
    const std::vector<double> x3 = studio::threeorb_values(cp, packs, fock_row_file.data(), reel.fock_act,
                                                           si_cassette.n_active_orbitals());
    const studio::FONSnapshot& fons = reel.fon_state[si_cassette.sector()];

    // Block layout: q in [q_begin[b], q_begin[b+1]), tile b of hqq at g_off[b], row-major.
    v.q_begin.assign(static_cast<size_t>(h.n_dress_block) + 1, nq);
    for (int b = 0; b < static_cast<int>(h.n_dress_block); ++b) v.q_begin[b] = f.dress_blocks()[b].q_begin;
    std::vector<int> block_of;
    std::vector<size_t> g_off;
    DressQPart::block_layout(v.q_begin, block_of, g_off);
    auto hqq_at = [&](int q, int q2) -> double& {
        const int b = block_of[q];
        const size_t m = static_cast<size_t>(v.q_begin[b + 1] - v.q_begin[b]);
        return v.hqq[g_off[b] + static_cast<size_t>(q - v.q_begin[b]) * m + static_cast<size_t>(q2 - v.q_begin[b])];
    };
    if (with_hqq) {
        v.hqq.assign(g_off.back(), 0.0);
        const int* q_ms = f.dress_q_ms();
        for (int q = 0; q < nq; ++q) hqq_at(q, q) = E_file.data()[q_ms[q]];
    } else {
        v.hqq.clear();
    }

    // Rows d: B[d, :]; rows nd + q (with_hqq only): H_QQ[q, q'] for q' > q in q's block, mirrored.
    const int n_rows = with_hqq ? nd + nq : nd;
    const studio::PairSection sec = studio::dress_hq_section(f);
    v.B.rows = nd;
    v.B.cols = nq;
    v.B.row_ptr.assign(static_cast<size_t>(nd) + 1, 0);
    for (int d = 0; d <= nd; ++d) v.B.row_ptr[d] = static_cast<size_t>(sec.row_ptr[d]);
    v.B.col.assign(v.B.row_ptr.back(), 0);
    v.B.val.assign(v.B.row_ptr.back(), 0.0);
#pragma omp parallel
    {
        studio::PairRowCursor cur(sec, studio::PairRowCursor::kValues);
#pragma omp for schedule(dynamic, 8)
        for (int r = 0; r < n_rows; ++r) {
            cur.seek_row(r);
            size_t p = r < nd ? v.B.row_ptr[r] : 0;
            while (cur.next()) {
                const double x = studio::coupling::eval_pair_H(cur.values(), cp, packs, fons, E_file.data(),
                                                               x3.data(), eri,
                                                               studio::EvalCtx{si_cassette.fon_delta(), nullptr});
                if (r < nd) {
                    v.B.col[p] = cur.key_j();
                    v.B.val[p++] = x;
                } else {
                    hqq_at(r - nd, cur.key_j()) = x;
                    hqq_at(cur.key_j(), r - nd) = x;
                }
            }
        }
    }
}

void dress_sector_c(const studio::Cassette& si_cassette, const studio::Reel& reel, DressValues& v) {
    const studio::Catalog& cat = si_cassette.sector_catalog();
    const studio::CatalogFile& f = cat.file();
    const studio::CatalogData& h = f.hdr;
    const studio::SectorEntry& se = f.sectors()[cat.file_sector()];
    const studio::coupling::CouplingPools cp = f.dress_coupling_pools();
    const studio::ForPool ce = f.dress_c_entry();
    const int64_t* crp = f.dress_c_row_ptr();
    const studio::FONSnapshot& fons = reel.fon_state[si_cassette.sector()];
    const int k0 = static_cast<int>(se.config_start);
    const int k1 = k0 + static_cast<int>(se.config_count);

    v.C.rows = static_cast<int>(h.n_configs);
    v.C.cols = static_cast<int>(h.n_dress_d);
    v.C.row_ptr.assign(static_cast<size_t>(h.n_configs) + 1, 0);
    for (int k = 0; k < v.C.rows; ++k) {
        const size_t n_k = k >= k0 && k < k1 ? static_cast<size_t>(crp[k + 1] - crp[k]) : 0;
        v.C.row_ptr[k + 1] = v.C.row_ptr[k] + n_k;
    }
    v.C.col.resize(v.C.row_ptr.back());
    v.C.val.resize(v.C.row_ptr.back());
    // win[w] = prod(factor window w) at the sector FONs, for the windows the sector's rows name.
    const int64_t n_win = h.n_dress_factor_window;
    std::vector<uint8_t> used(static_cast<size_t>(n_win), 0);
    for (int64_t e = crp[k0]; e < crp[k1]; ++e) used[ce.at(e, 2)] = 1;
    const double fon_delta = si_cassette.fon_delta();
    std::vector<double> fac;
    studio::build_fon_cache(cp.factor, static_cast<int>(h.n_dress_factor), cp.fon_value, cp.fon_value_ref, fons,
                            fon_delta, fac);
    studio::UninitVector<double> win(static_cast<size_t>(n_win));
#pragma omp parallel for schedule(dynamic, 64)
    for (int64_t w = 0; w < n_win; ++w) {
        if (!used[w]) continue;
        const int64_t lo = cp.factor_window[w];
        win[w] = studio::fon_product(cp.factor, cp.fon_value, cp.factor_ref, cp.fon_value_ref, lo,
                                     static_cast<int>(cp.factor_window[w + 1] - lo), fons,
                                     studio::EvalCtx{fon_delta, fac.data()});
    }
    // C[k, d] = coeff * win[w] per stored entry of the sector's rows k; a row of a non-primary family reads its
    // window at the family's FONs.
#pragma omp parallel for schedule(dynamic, 16)
    for (int k = k0; k < k1; ++k) {
        const int K = k + f.k_shift;
        const bool own = studio::reads_family_cells(fons, K);
        const studio::FamilyFons view = own ? studio::family_fons(fons, K) : studio::FamilyFons{};
        size_t p = v.C.row_ptr[k];
        for (int64_t e = crp[k]; e < crp[k + 1]; ++e, ++p) {
            v.C.col[p] = static_cast<int>(ce.at(e, 0));
            const int64_t w = ce.at(e, 2);
            const int64_t lo = cp.factor_window[w];
            const double x = own ? studio::fon_product(cp.factor, cp.fon_value, cp.factor_ref, cp.fon_value_ref, lo,
                                                       static_cast<int>(cp.factor_window[w + 1] - lo),
                                                       view, studio::EvalCtx{fon_delta, nullptr})
                                 : win[w];
            v.C.val[p] = cp.coeff_palette[ce.at(e, 1)].coeff * x;
        }
    }
}

void attach_dressing(SIHamiltonian& H, std::shared_ptr<const Dressing> dressing) {
    const Dressing& D = *dressing;
    for (int i = 0; i < H.n; ++i) H.diag[i] += D.d[i];
    for (size_t k = 0; k < H.blocks.data.size(); ++k) H.blocks.data[k] += D.D_blk.data[k];
    H.dressing = std::move(dressing);
}

}  // namespace reks
}  // namespace psi
