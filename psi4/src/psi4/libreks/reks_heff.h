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

#ifndef PSI4_LIBREKS_REKS_HEFF_H
#define PSI4_LIBREKS_REKS_HEFF_H

// Effective correction to the SI Hamiltonian of each SI cassette, channel ActiveCells (reks_dress.h), second order,
// zero-order source Scalar: H0_PP = E_PPS P, the correction is the operator on P
//   D = C B G(E_PPS) B^T C^T,
// added to H_SI; its response is carried by DressResponse folds of the solve targets and the E0 = E_PPS terms
// (DressE0).

#include "reks_cpreks.h"
#include "reks_dress.h"
#include "reks_si_types.h"

#include <map>
#include <memory>
#include <vector>

namespace psi {
namespace reks {

class ActiveEriTiles;

namespace studio {
class Cassette;
struct CatalogFile;
struct Reel;
namespace grad {
struct GradDeck;
}
}  // namespace studio

namespace heff {

/// The data of one SI phase: per dressed catalog file its values (C rows of the run sector c_sector, refilled per
/// sector; H_QQ kept at REPORT_LEVEL 5 only) and the shared B, B^T and Q part (one Q part for every file).
class Phase {
   public:
    /// B, H_QQ and the shared parts of the file of every dressed SI cassette (Cassette::has_dressing), Q part
    /// decomposed once and formed at E0 = E_PPS; H_QQ is evaluated only for the first file or at REPORT_LEVEL 5.
    void build_scalar(const std::vector<studio::Cassette>& si_cassettes, const studio::Reel& reel,
                      const ActiveEriTiles& eri, double E0);
    /// The correction D of SI cassette k over the overlap blocks `layout`, or null when the cassette is not
    /// dressed; REPORT_LEVEL 5 prints E0, B, the H_QQ blocks and the C rows of its configurations.
    std::shared_ptr<const Dressing> scalar_operator(size_t k, const studio::Cassette& cassette,
                                                    const BlockedMatrix& layout);
    /// Drop the phase (the cassettes' D keep their shared parts).
    void clear();

   private:
    struct File {
        DressValues values;
        std::shared_ptr<const DressShared> shared;
        int c_sector = -1;
    };
    void print_values(size_t k, const studio::Cassette& cassette, const File& df,
                      const std::vector<int>& K_file) const;

    std::map<const studio::CatalogFile*, File> files_;
    const studio::Reel* reel_ = nullptr;
    double E0_ = 0.0;
};

/// Adjoint seeds of the correction for the solve targets: per dressed SI cassette the DressResponse folds of its
/// targets in deck order (of[ce] points into resp, null for a cassette without dressing or targets) and the
/// E0 = E_PPS terms. Not copyable: `of` points into `resp`.
struct Adjoint {
    std::vector<DressResponse> resp;
    std::vector<const DressResponse*> of;
    cpreks::DressE0 e0;

    /// No seeds over n_cassettes cassettes: every of[ce] null.
    explicit Adjoint(size_t n_cassettes) : resp(n_cassettes), of(n_cassettes, nullptr) {}
    Adjoint(const Adjoint&) = delete;
    Adjoint& operator=(const Adjoint&) = delete;
    Adjoint(Adjoint&&) = default;
    Adjoint& operator=(Adjoint&&) = default;
};

/// The seeds of `deck`'s targets over the SI results of every cassette; K_pps is the scheme-0 PPS configuration
/// of the SA cassette (the E0 source). REPORT_LEVEL 4 prints the fold sizes per cassette.
Adjoint adjoint(const studio::grad::GradDeck& deck, const std::vector<SIResult>& si_results,
                const cpreks::FonSystem& fsys, const studio::Cassette& sa_cassette, int K_pps,
                const studio::Reel& reel);

/// SI matrices of a cassette (row-major n x n): H the SI Hamiltonian with its correction, D the correction alone,
/// formed when with_D and present.
struct ExportedH {
    std::vector<double> H;
    std::vector<double> D;
    bool has_D = false;
};
ExportedH exported_hamiltonian(const SIResult& sir, bool with_D);

}  // namespace heff
}  // namespace reks
}  // namespace psi

#endif
