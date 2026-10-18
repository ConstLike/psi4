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

#include "reks_rdm.h"

#include "reks_studio_eval.h"
#include "reks_math.h"

#include "psi4/libpsi4util/exception.h"
#include "psi4/libqt/qt.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>

namespace psi {
namespace reks {
namespace rdm {

DiabaticRdm diabatic(const studio::Reel&      reel,
                     const studio::Cassette&  si_cassette,
                     Channel                  channel) {
    DiabaticRdm out;
    out.n_si     = static_cast<int>(si_cassette.K_indices.size());
    out.n_active = si_cassette.n_active_orbitals();
    if (out.n_si < 1) return out;
    si_cassette.prefetch(channel == Channel::Spin ? studio::CatalogFile::Need::spin_gamma
                                                  : studio::CatalogFile::Need::gamma);

    const int n_si  = out.n_si;
    const int N_act = out.n_active;
    const int n_mic = si_cassette.n_catalog_microstates();

    const studio::FONSnapshot& fons = reel.fon_state[si_cassette.sector()];

    // FON factors depend only on the snapshot, not on the block.
    std::vector<double> fon_cache;
    studio::build_fon_cache(si_cassette.factor(), si_cassette.n_factor(),
                            si_cassette.fon_value(), si_cassette.fon_value_ref(),
                            fons, &f_interp, fon_cache);

    // blk_ptr: CSR row pointer of the local-row adjacency. Row i (K_indices[i]) counts
    // the blocks r in [row_begin(K), row_end(K)) whose partner key_j maps to a local
    // index, once per direction (i->j and j->i); a spin block with key_j == K once.
    const bool spin = channel == Channel::Spin;
    const studio::GammaBlocks rdm_rows =
        spin ? si_cassette.spin_gamma_blocks() : si_cassette.gamma_blocks();

    // An entry lands in the row of both its ends, so a thread walking row i writes
    // into row j as well; the counters are per thread and reduced after the region.
    std::vector<size_t> blk_ptr(static_cast<size_t>(n_si) + 1, 0);
    if (!rdm_rows.empty()) {
#pragma omp parallel
        {
            std::vector<size_t> local(static_cast<size_t>(n_si), 0);
#pragma omp for schedule(dynamic, 32) nowait
            for (int i = 0; i < n_si; ++i) {
                const int K = si_cassette.K_indices[i];
                for (int64_t r = rdm_rows.row_begin(K); r < rdm_rows.row_end(K); ++r) {
                    const int key_j = rdm_rows.key_j(r);
                    if (key_j == K) {
                        if (spin) ++local[i];
                        continue;
                    }
                    const int j = si_cassette.local_index(key_j);
                    if (j < 0) continue;
                    ++local[i];
                    ++local[j];
                }
            }
#pragma omp critical
            for (int i = 0; i < n_si; ++i) blk_ptr[i + 1] += local[i];
        }
    }
    for (int i = 0; i < n_si; ++i) blk_ptr[i + 1] += blk_ptr[i];

    // Entry (local partner j, gamma block r); an ascending sort per row slice orders
    // the partners and carries r along. Keys are unique within a row, so the sorted
    // slice does not depend on the fill order.
    std::vector<std::pair<int, int64_t>> blk(blk_ptr[n_si]);
    if (!rdm_rows.empty()) {
        std::vector<size_t> cur(blk_ptr.begin(), blk_ptr.end() - 1);
#pragma omp parallel for schedule(dynamic, 32)
        for (int i = 0; i < n_si; ++i) {
            const int K = si_cassette.K_indices[i];
            for (int64_t r = rdm_rows.row_begin(K); r < rdm_rows.row_end(K); ++r) {
                const int key_j = rdm_rows.key_j(r);
                if (key_j == K) {
                    if (!spin) continue;
                    size_t at_i;
#pragma omp atomic capture
                    at_i = cur[i]++;
                    blk[at_i] = {i, r};
                    continue;
                }
                const int j = si_cassette.local_index(key_j);
                if (j < 0) continue;
                size_t at_i, at_j;
#pragma omp atomic capture
                at_i = cur[i]++;
                blk[at_i] = {j, r};
#pragma omp atomic capture
                at_j = cur[j]++;
                blk[at_j] = {i, r};
            }
        }
    }
#pragma omp parallel for schedule(dynamic, 32)
    for (int i = 0; i < n_si; ++i)
        std::sort(blk.begin() + blk_ptr[i], blk.begin() + blk_ptr[i + 1]);

    // Row sizes: the distinct positions of each block, plus N_act diagonal entries in the
    // charge channel. The prefix sum is the row pointer the fill below writes into.
    const size_t N2 = static_cast<size_t>(N_act) * static_cast<size_t>(N_act);
    const size_t n_diag = spin ? 0 : static_cast<size_t>(N_act);
    out.row_ptr.assign(static_cast<size_t>(n_si) + 1, 0);
#pragma omp parallel
    {
        std::vector<unsigned char> seen(N2, 0);
#pragma omp for schedule(dynamic, 32)
        for (int i = 0; i < n_si; ++i) {
            size_t cnt = n_diag;
            for (size_t z = blk_ptr[i]; z < blk_ptr[i + 1]; ++z) {
                const studio::GammaBlock br = rdm_rows[blk[z].second];
                cnt += static_cast<size_t>(
                    si_cassette.count_RDM_cells(br.cell_off, br.cell_n, N_act, seen.data()));
            }
            out.row_ptr[i + 1] = cnt;
        }
    }
    for (int i = 0; i < n_si; ++i) out.row_ptr[i + 1] += out.row_ptr[i];

    const size_t nnz = out.row_ptr[n_si];
    out.col_L.resize(nnz);
    out.col_pq.resize(nnz);
    out.val.resize(nnz);

    // Rows are independent once their offsets are fixed; the scratch is per thread. The
    // spin channel's diagonal block is a catalog block like any other.
    int mismatch_row = -1;
#pragma omp parallel
    {
        std::vector<double> C_K(static_cast<size_t>(n_mic));
        std::vector<studio::RdmCell> cells;

        // The diagonal block of row i: occupations of the active orbitals in config K,
        // over the microstates config_microstate_writes(K) names.
        auto emit_diagonal = [&](int i, size_t& at) {
            const int K = si_cassette.K_indices[i];
            si_cassette.compute_C_L(K, fons, C_K, fon_cache.data());
            const studio::IntSpan Ms = si_cassette.config_microstate_writes(K);
            for (int p = 0; p < N_act; ++p) {
                double n_p = 0.0;
                for (int M : Ms) {
                    const auto& m = si_cassette.microstate(M);
                    n_p += C_K[M] * static_cast<double>(m.alpha[p] + m.beta[p]);
                }
                out.col_L[at]  = i;
                out.col_pq[at] = p * N_act + p;
                out.val[at]    = n_p;
                ++at;
            }
        };

#pragma omp for schedule(dynamic, 32)
        for (int i = 0; i < n_si; ++i) {
            size_t at = out.row_ptr[i];
            bool diagonal_done = spin;
            for (size_t z = blk_ptr[i]; z < blk_ptr[i + 1]; ++z) {
                const int L = blk[z].first;
                if (!diagonal_done && L > i) {
                    emit_diagonal(i, at);
                    diagonal_done = true;
                }
                const studio::GammaBlock br = rdm_rows[blk[z].second];
                // The catalog stores the block under its lower key with the partner as
                // key_j; a row reached through the partner end holds the transpose.
                const bool transpose = br.key_j != si_cassette.K_indices[L];
                if (cells.size() < static_cast<size_t>(br.cell_n))
                    cells.resize(static_cast<size_t>(br.cell_n));
                const int n_cells = si_cassette.compute_RDM_cells(br.cell_off, br.cell_n, fons,
                                                                 N_act, transpose, cells.data(),
                                                                 fon_cache.data());
                std::sort(cells.begin(), cells.begin() + n_cells);
                // Cells sharing a position are summed into one entry.
                for (int c = 0; c < n_cells; ++c) {
                    if (c > 0 && cells[c].pq == cells[c - 1].pq) {
                        out.val[at - 1] += cells[c].val;
                        continue;
                    }
                    out.col_L[at]  = L;
                    out.col_pq[at] = cells[c].pq;
                    out.val[at]    = cells[c].val;
                    ++at;
                }
            }
            if (!diagonal_done) emit_diagonal(i, at);
            if (at != out.row_ptr[i + 1]) {
#pragma omp critical
                mismatch_row = i;
            }
        }
    }
    if (mismatch_row >= 0)
        throw PSIEXCEPTION("rdm::diabatic: row " + std::to_string(mismatch_row) +
                           " was filled with a different entry count than it was sized for");

    return out;
}

std::vector<double> residual_antisym_block(
    const std::vector<double>& rho_adiab,
    int I, int J, int stride, int N_act) {
    const size_t  N2  = static_cast<size_t>(N_act) * static_cast<size_t>(N_act);
    const double* blk =
        &rho_adiab[(static_cast<size_t>(I) * stride + J) * N2];
    std::vector<double> M(N2, 0.0);
    for (int p = 0; p < N_act; ++p) {
        for (int q = 0; q < N_act; ++q) {
            M[static_cast<size_t>(p) * N_act + q] =
                blk[static_cast<size_t>(p) * N_act + q] -
                blk[static_cast<size_t>(q) * N_act + p];
        }
    }
    return M;
}

std::vector<double> adiabatic(const DiabaticRdm&       rho_diab,
                              const studio::Cassette&  si_cassette,
                              const reks::SIResult& sir, int n) {
    if (sir.n_states < 1 || n < 1) return {};

    const int    n_si  = sir.n_states;
    const int    n_rep = n;
    const int    N_act = si_cassette.n_active_orbitals();
    const size_t N2    = static_cast<size_t>(N_act) * static_cast<size_t>(N_act);

    if (static_cast<int>(si_cassette.K_indices.size()) != n_si) {
        throw PSIEXCEPTION(
            "rdm::adiabatic: si_cassette.K_indices size (" +
            std::to_string(si_cassette.K_indices.size()) +
            ") must match sir.n_states (" + std::to_string(n_si) + ")");
    }

    // Precondition: coeffs holds n_vec rows and n <= n_vec bounds the read below.
    if (n_rep > sir.n_vec ||
        sir.coeffs.size() != static_cast<size_t>(sir.n_vec) * static_cast<size_t>(n_si)) {
        throw PSIEXCEPTION(
            "rdm::adiabatic: expects n <= n_vec and coeffs sized n_vec*n_states (got n=" +
            std::to_string(n_rep) + ", n_vec=" + std::to_string(sir.n_vec) +
            ", n_states=" + std::to_string(n_si) +
            ", coeffs=" + std::to_string(sir.coeffs.size()) + ")");
    }

    const size_t out_row = static_cast<size_t>(n_rep) * N2;
    std::vector<double> rho_adiab(static_cast<size_t>(n_rep) * out_row, 0.0);
    if (n_rep < 1 || N2 == 0) return rho_adiab;

    double* coeffs = const_cast<double*>(sir.coeffs.data());  // C_DGEMM needs non-const; not modified.

    if (rho_diab.n_si != n_si || rho_diab.n_active != N_act) {
        throw PSIEXCEPTION(
            "rdm::adiabatic: rho_diab is (" + std::to_string(rho_diab.n_si) + ", " +
            std::to_string(rho_diab.n_active) + ") but the cassette is (" +
            std::to_string(n_si) + ", " + std::to_string(N_act) + ")");
    }

    // Row K of the CSR holds the ordered rho_diab[K][L] for every partner L, which is
    // what the transform reads directly; no symmetry in (K, L) or in (p, q) is used,
    // so rho_adiab[I][J] = <I|E_pq|J> with I the bra:
    //   T[I][L][pq]         = sum_K c[I][K] rho_diab[K][L][pq]   (CSR walk)
    //   rho_adiab[I][J][pq] = sum_L c[J][L] T[I][L][pq]          (one GEMM per I)
    // Each I owns its T slice, so the walk is race-free.
    const size_t t_row = static_cast<size_t>(n_si) * N2;
    std::vector<double> T(static_cast<size_t>(n_rep) * t_row, 0.0);
#pragma omp parallel for schedule(static)
    for (int I = 0; I < n_rep; ++I) {
        double* const       t  = T.data() + static_cast<size_t>(I) * t_row;
        const double* const cI = coeffs + static_cast<size_t>(I) * n_si;
        for (int K = 0; K < n_si; ++K) {
            const double c = cI[K];
            for (size_t z = rho_diab.row_ptr[K]; z < rho_diab.row_ptr[K + 1]; ++z)
                t[static_cast<size_t>(rho_diab.col_L[z]) * N2 +
                  static_cast<size_t>(rho_diab.col_pq[z])] += c * rho_diab.val[z];
        }
    }

    for (int I = 0; I < n_rep; ++I)
        C_DGEMM('N', 'N', n_rep, static_cast<int>(N2), n_si, 1.0, coeffs, n_si,
                T.data() + static_cast<size_t>(I) * t_row, static_cast<int>(N2),
                0.0, rho_adiab.data() + static_cast<size_t>(I) * out_row,
                static_cast<int>(N2));
    return rho_adiab;
}

}  // namespace rdm
}  // namespace reks
}  // namespace psi
