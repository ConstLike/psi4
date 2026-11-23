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
#include "reks_reel.h"
#include "reks_report.h"
#include "reks_report_level.h"
#include "psi4/libpsi4util/PsiOutStream.h"

#include <algorithm>
#include <string>

namespace psi {
namespace reks {
namespace heff {

void Phase::build_scalar(const std::vector<studio::Cassette>& si_cassettes, const studio::Reel& reel,
                         const ActiveEriTiles& eri, double E0) {
    files_.clear();
    reel_ = &reel;
    E0_ = E0;
    std::shared_ptr<const DressQPart> q;
    for (const studio::Cassette& cassette : si_cassettes) {
        const studio::CatalogFile& f = cassette.sector_catalog().file();
        if (!cassette.has_dressing || files_.count(&f)) continue;
        File& df = files_[&f];
        dress_file_values(cassette, reel, eri, !q || report::reports(5), df.values);
        if (!q) {
            DressQPart Q = DressQPart::decompose(df.values.q_begin, df.values.hqq);
            Q.form_tiles(E0);
            q = std::make_shared<const DressQPart>(std::move(Q));
        }
        df.shared = make_dress_shared(df.values, q);
        // H_QQ is read again only by print_values.
        if (!report::reports(5)) std::vector<double>().swap(df.values.hqq);
    }
    if (q && report::reports(2)) {
        std::string t;
        report::append_printf(t, "E0 = E_PPS = %.10f, %d Q determinants (y != 0 single transfers) in %d blocks, "
                                 "min |E0 - lambda(H_QQ)| = %.6f\n",
                              E0, q->n_q, q->n_blocks(), q->min_gap);
        outfile->Printf("  Dressing:  %s", t.c_str());
    }
}

std::shared_ptr<const Dressing> Phase::scalar_operator(size_t k, const studio::Cassette& cassette,
                                                       const BlockedMatrix& layout) {
    if (!cassette.has_dressing) return nullptr;
    const studio::CatalogFile& f = cassette.sector_catalog().file();
    File& df = files_.at(&f);
    if (df.c_sector != cassette.sector()) {
        dress_sector_c(cassette, *reel_, df.values);
        df.c_sector = cassette.sector();
    }
    std::vector<int> K_file(cassette.K_indices.size());
    for (size_t i = 0; i < K_file.size(); ++i) K_file[i] = cassette.K_indices[i] - f.k_shift;
    if (report::reports(5)) print_values(k, cassette, df, K_file);
    return cassette_dressing(df.values, df.shared, K_file, layout);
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

ExportedH exported_hamiltonian(const SIResult& sir, bool with_D) {
    ExportedH out;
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
