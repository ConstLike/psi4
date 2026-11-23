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

// Effective correction to the SI Hamiltonian of each SI cassette, channel ActiveCells (reks_dress.h), second order
// (canonical van Vleck), per zero-order source of the cassette:
// Scalar: H0_PP = E_PPS P, the correction is the operator on P
//   D = C B G(E_PPS) B^T C^T,
// added to H_SI; its response is carried by DressResponse folds of the solve targets and the E0 = E_PPS terms
// (DressE0).
// Spectral: H0_PP = sum_m E_m |a_m><a_m| over the SI roots (H_SI a_m = E_m S a_m), window W = {m < k'}:
//   Z = B^T C^T A_W,  Zt = U^T Z  (U, lambda: eigenpairs of the H_QQ blocks),
//   Delta[m,n] = 1/2 sum_q Zt_qm Zt_qn (1/(E_m - lambda_q) + 1/(E_n - lambda_q)),
//   H_eff = diag(E_W) + Delta,  H_eff c_T = E~_T c_T,  states x_T = A_W^T c_T  (T < k),
// exported as D_W = S A_W Delta A_W^T S on the configuration space.

#include "reks_cpreks.h"
#include "reks_dress.h"
#include "reks_si_types.h"

#include <functional>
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

/// The Spectral correction of one SI cassette and the undressed SI roots it replaces in the cassette's SIResult.
struct HeffResult {
    bool spectral = false;      ///< the cassette's source is Spectral (every other member empty otherwise)
    bool has_dressing = false;  ///< the cassette holds C rows (Cassette::has_dressing); Delta = 0 without
    int k = 0;                  ///< dressed states exported (the SIResult rows)
    int k_win = 0;              ///< window k' >= k: k grown over the chain |E_j - E_{j-1}| <= REKS_GRAD_DEGEN_TOL
    int n_states = 0;           ///< configuration dimension n

    // The undressed SI solution (H_SI a_m = E_m S a_m).
    bool iterative = false;     ///< roots from the Davidson path
    int n_physical = 0;         ///< physical roots of the SI solve (computed ones on the Davidson path)
    int n_ghost = 0;            ///< ghost roots demoted by the SI solve
    int n_rows = 0;             ///< computed physical rows kept in X_si
    std::vector<double> E_si;   ///< E_m, m < n_rows
    std::vector<double> X_si;   ///< a_m as rows (n_rows x n), each signed by orient_by_largest; A_W = rows m < k_win
    std::vector<double> ghost_energies, ghost_coeffs;  ///< the ghost roots kept by the direct path

    // The window (k_win x k_win, row-major).
    std::vector<double> Delta;  ///< Delta[m, n]
    std::vector<double> c;      ///< eigenvectors of H_eff as rows: c[T * k_win + m] = component m of c_T
    std::vector<double> E;      ///< E~_T, ascending

    // Diagnostics: window edge and intruders.
    bool has_edge = false;      ///< row k_win was computed: edge_gap = E_k' - E_{k'-1}, edge_coupling = max_m |Delta_mk'|
    double edge_gap = 0.0;
    double edge_coupling = 0.0;
    bool open_cluster = false;  ///< Davidson path: the chain reached the last computed row below rank(S)
    double intruder_gap = 0.0;  ///< min |E_m - lambda_q| over m < k' and the q coupled to m (|Zt_qm| > 1e-10 max |Zt|)

    // The channel of the window, kept only when keep_response is set.
    std::vector<double> Zt;                     ///< n_q x k_win: U^T B^T C^T A_W
    std::vector<double> Ud;                     ///< n_d x k_win: C^T A_W
    CsrMatrix C;                                ///< the cassette's C (n x n_d)
    std::shared_ptr<const DressShared> shared;  ///< B, B^T and the Q part (U, lambda)
};

/// The undressed roots of a Spectral cassette as a root view: rows a_m (X_si), energies E_si, the ghost roots,
/// over sir's H_SI, S and its eigendecomposition.
si::SIRootView root_view(const HeffResult& h, const SIResult& sir);

/// One target of the Spectral response: window coefficients c~_I, c~_J (k_win each; c~ = A_W^T S Psi), the target
/// energy E_t (E~_T of a state, E~_J of a transition column) and, for a transition column (I -> J), dE = E~_J - E~_I.
struct SpectralTarget {
    std::vector<double> cI;
    std::vector<double> cJ;
    double E_t = 0.0;
    bool transition = false;
    double dE = 0.0;
};

/// The composite weights of the Spectral targets of one cassette (GradTarget slots, rank-deficient factors and the
/// channel folds); n x k_win factors configuration-major.
struct SpectralWeights {
    std::shared_ptr<const std::vector<double>> A;  ///< A_W: the slot rows u of every target
    std::vector<std::vector<double>> h;            ///< per target: bH_m
    std::vector<std::vector<double>> s;            ///< per target: vS_m
    std::vector<cpreks::RdFactors> rd;             ///< per target (no layout at full-rank S)
    DressResponse resp;                            ///< spectral folds (n_q = 0 without the channel)
    double max_lambda = 0.0;                       ///< max |lambda_m| entry
    double max_rho = 0.0;                          ///< max |rho^nc_mm'|
    double max_null_y = 0.0;                       ///< max |(I - P) y_m| entry (REPORT_LEVEL 4)
    double min_ghost_gap = 0.0;                    ///< min |E_m - E_g| over window roots and ghosts
    bool complement = false;                       ///< the Davidson complement solve ran
    si::ComplementSolution pcg;                    ///< its counters (x released)
};

/// Spectral composite targets over the window W = {m < kw} of the root view v (direct path: every retained root;
/// Davidson path: the computed rows and the complement solve at residual tolerance tol):
/// with G_qm = 1/(E_m - lambda_q), the bra coefficients G^t[n, m] = (cI_m cJ_n + cJ_m cI_n) / 2, the folds of
/// DressResponse (spectral), the seeds
///   e_m = cI_m cJ_m - zb_m . z_m,  y_m = C rt[:, m],
/// the multipliers out of the window (polarizer_response over v with the window excluded, column energy E_m)
///   lambda_m = sum_{j not in W} a_j (a_j^T y_m) / (E_m - E_j),  x_m'm = a_m'^T y_m (m' in W),
/// the in-window rotation weights (no division by E_m - E_m')
///   rho_mm' = cI_m cJ_m' + cI_m' cJ_m + 1/2 sum_q kappa_q [(Zt cJ)_q (cI_m Zt_qm' + cI_m' Zt_qm)
///             + (Zt cI)_q (cJ_m Zt_qm' + cJ_m' Zt_qm)],  kappa_q = -G_qm G_qm',
/// the slots (Gamma_H = sum_m a_m bH_m^T, W_S = -E_t Gamma_H + sum_m a_m vS_m^T + F_RD)
///   bH_m = e_m a_m + lambda_m + sum_{m' > m} rho_mm' a_m',
///   vS_m = (E_t - E_m)(e_m a_m + lambda_m) + sum_{m' > m} (E_t - (E_m + E_m')/2) rho_mm' a_m'
///          - 1/2 sum_{m'} x_m'm a_m' - [transition] (dE/2) cI_m Psi_J,  Psi_J = A_W c~_J,
/// and F_RD of the bilinears (H bH_m + y_m, a_m), (H a_m, bH_m) (cpreks::rd_factors over v.sir).
/// Q, B, C: the channel (null, or Zt empty: Delta = 0); Zt (n_q x kw, released after use), Ud (n_d x kw, moved into
/// resp) of the window; apply_H(nv, X, HX): HX = H_SI X, X and HX n x nv row-major.
SpectralWeights spectral_target_weights(const si::SIRootView& v, int kw, const std::vector<SpectralTarget>& targets,
                                        const DressQPart* Q, const CsrMatrix* B, const CsrMatrix* C,
                                        std::vector<double> Zt, std::vector<double> Ud,
                                        const std::function<void(int, const double*, double*)>& apply_H,
                                        double tol, double degen_tol);

/// Window size k a Spectral cassette asks for over n configurations before the SI solve: SI_REKS_DH_ROOTS, -1 as
/// every root (n on the direct path, all_roots on the Davidson path).
int spectral_roots(const studio::Cassette& cassette, bool iterative, int n);

/// The data of one SI phase: per dressed catalog file its values (C rows of the run sector c_sector, refilled per
/// sector; H_QQ kept at REPORT_LEVEL 5 only) and the shared B, B^T and Q part (one Q part for every file).
class Phase {
   public:
    /// B, H_QQ and the shared parts of the file of every dressed SI cassette (Cassette::has_dressing), Q part
    /// decomposed once; G formed at E0 = E_PPS when some dressed cassette is Scalar (E0 read only then), the
    /// eigenvectors U kept when some is Spectral; H_QQ is evaluated only for the first file or at REPORT_LEVEL 5.
    void build(const std::vector<studio::Cassette>& si_cassettes, const studio::Reel& reel, const ActiveEriTiles& eri,
               double E0);
    /// The correction D of Scalar SI cassette k over the overlap blocks `layout`, or null when the cassette is not
    /// dressed; REPORT_LEVEL 5 prints E0, B, the H_QQ blocks and the C rows of its configurations.
    std::shared_ptr<const Dressing> scalar_operator(size_t k, const studio::Cassette& cassette,
                                                    const BlockedMatrix& layout);
    /// The Spectral correction of SI cassette k on its undressed SI solution `sir`, which it rewrites to the dressed
    /// states: rows T < k = x_T, energies E~_T then SI_SENTINEL_ENERGY, n_physical = n_vec = k, n_ghost = 0, the
    /// store / print / property counts clipped to k; H and S stay H_SI and S. The undressed roots move into the
    /// result. k above the physical roots is lowered to them with a printed warning. REPORT_LEVEL 2 prints the
    /// window line; a window edge with gap < 10 max_m |Delta_mk'| and an open Davidson cluster print a warning.
    /// keep_response: the result keeps Zt, Ud (window columns), the cassette's C and the shared parts.
    HeffResult spectral(size_t k, const studio::Cassette& cassette, SIResult& sir, double degen_tol,
                        bool keep_response);
    /// Drop the phase (the cassettes' D keep their shared parts).
    void clear();

   private:
    struct File {
        DressValues values;
        std::shared_ptr<const DressShared> shared;
        int c_sector = -1;
    };
    /// The file of a dressed cassette with C rows of its sector, and the cassette's configurations in file ids.
    File& sector_file(const studio::Cassette& cassette, std::vector<int>& K_file);
    void print_values(size_t k, const studio::Cassette& cassette, const File& df,
                      const std::vector<int>& K_file) const;

    std::map<const studio::CatalogFile*, File> files_;
    const studio::Reel* reel_ = nullptr;
    double E0_ = 0.0;
};

/// Adjoint seeds of the correction for the solve targets: per dressed SI cassette the DressResponse folds of its
/// targets in deck order (of[ce] points into resp, null for a cassette without dressing or targets) and the
/// E0 = E_PPS terms of the Scalar cassettes. Not copyable: `of` points into `resp`.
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
/// of the SA cassette (the E0 source, read when a Scalar cassette has targets). The targets of a Spectral cassette
/// (heff[ce].spectral) become composite targets (spectral_target_weights; c~ = A_W^T S Psi of the target rows,
/// E~_I = c~_I^T H_eff c~_I): slots, rd, and the spectral folds in resp; the window channel kept in heff[ce] is
/// released; tol is the residual tolerance of the Davidson-path complement solve. REPORT_LEVEL 4 prints the fold
/// sizes per cassette and the Spectral weights' diagnostics (with the complement solve's counters).
Adjoint adjoint(studio::grad::GradDeck& deck, const std::vector<SIResult>& si_results, std::vector<HeffResult>& heff,
                const cpreks::FonSystem& fsys, const studio::Cassette& sa_cassette, int K_pps,
                const studio::Reel& reel, double tol, double degen_tol);

/// SI matrices of a cassette (row-major n x n): H the SI Hamiltonian with its correction, D the correction alone,
/// formed when with_D and the cassette is dressed. Scalar: D attached to sir.hamiltonian; Spectral (heff->spectral):
/// D_W = S A_W Delta A_W^T S, zero and absent for a cassette without C rows.
struct ExportedH {
    std::vector<double> H;
    std::vector<double> D;
    bool has_D = false;
};
ExportedH exported_hamiltonian(const SIResult& sir, const HeffResult* heff, bool with_D);

}  // namespace heff
}  // namespace reks
}  // namespace psi

#endif
