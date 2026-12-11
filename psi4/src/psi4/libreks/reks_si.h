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

#ifndef REKS_SI_H
#define REKS_SI_H

#include "reks_si_types.h"
#include "reks_davidson.h"
#include "reks_arch.h"
#include "reks_grad_arch.h"
#include "reks_cassette.h"
#include "reks_reel.h"
#include "psi4/libmints/typedefs.h"

#include <cmath>
#include <vector>

namespace psi {
namespace reks {

class ActiveEriTiles;

namespace si {

/// B50 damping of a DFT coupling carried by (pq|rs) alone:
///   H_ij *= b50_factor(e_i - e_j) = kDampScale * exp(-kDampExponent * (e_i - e_j)^4),
///   e_i = H_ii / S_ii (SIHamiltonian::e_cfg), the energy of configuration i per unit norm.
inline constexpr double kDampScale = 0.619;
inline constexpr double kDampExponent = 3.27;

inline double b50_factor(double dE) {
    const double dE4 = dE * dE * dE * dE;
    return kDampScale * std::exp(-kDampExponent * dE4);
}

/// d ln(b50_factor)/d(dE) = -4 kDampExponent dE^3.
inline double b50_log_derivative(double dE) { return -4.0 * kDampExponent * dE * dE * dE; }

/// d^2 ln(b50_factor)/d(dE)^2 = -12 kDampExponent dE^2.
inline double b50_log_derivative2(double dE) { return -12.0 * kDampExponent * dE * dE; }

/// B50 damping applies to functionals with less than full exact exchange.
inline bool b50_live(double hf_exchange_fraction) { return hf_exchange_fraction < 1.0 - 1e-10; }

/// Derivatives of the damping arguments e_i = H_ii / S_ii over n_var variables, config-major:
///   de[i n_var + v] = inv_S_i (dH_ii/dn_v - e_i dS_ii/dn_v)   (dH, dS config-major n x n_var).
std::vector<double> damping_arg_derivs(int n, int n_var, const double* inv_S, const double* e_cfg,
                                       const std::vector<double>& dH, const std::vector<double>& dS);

/// Every config's microstate weights C_L(K_i) over its write window at the snapshot fons: config i's entries
/// at C[off[i], off[i+1]) in the order of config_microstate_writes(K_i), Hdiag[i] = sum_L C_L(K_i) E_L[L].
/// With cp also the diagonal overlap S[i] = S_ii (config_overlap_rows), inv_S[i] = 1 / S_ii (0 at S_ii = 0)
/// and e_cfg[i] = Hdiag[i] inv_S[i]. fon_cache: studio::build_fon_cache of fons, or nullptr.
struct ConfigWeights {
    std::vector<size_t> off;
    std::vector<double> C;
    std::vector<double> Hdiag;
    std::vector<double> S;
    std::vector<double> inv_S;
    std::vector<double> e_cfg;
};
ConfigWeights config_weights(const studio::Cassette& cassette, const studio::FONSnapshot& fons,
                             const std::vector<double>& E_L, const double* fon_cache,
                             const studio::coupling::CouplingPools* cp = nullptr);

/// H and S over si_cassette.K_indices in one walk of the pair rows; each pair's
/// coupling window is decoded once and feeds both channels.
///   H[i,i] = sum_L C_L(K_i) * E_L[L]
///   H[i,j] = coupling tables over factor(), reel.fock_act and active_eri; 0 uncoupled
///   S[i,i] = pure-FON diagonal overlap rows of K_i (config_overlap_rows), the FON norm
///            of an unnormalized configuration; 1 for a self-normalized one
///   S[i,j] = pure-FON overlap channel; 0 when the pair carries none
/// At REKS_REPORT_LEVEL 4 prints max_i |sum_L C_L(K_i) - S[i,i]|.
/// B50 scaling fires when hf_exchange_fraction < 1. H holds n = K_indices.size()
/// configurations: diagonal, one pair slot per in-cassette catalog pair (SIHamiltonian), and
/// the overlap-block tiles; S is sized to its overlap blocks.
/// `packs`: the bound sector's three- and four-orbital selector rows, sector numbering.
void build_hamiltonian_overlap(const studio::Reel&             reel,
                            const studio::Cassette&             si_cassette,
                            const studio::SelectorPacks&      packs,
                            const std::vector<double>&        E_L,
                            double                            hf_exchange_fraction,
                            SIHamiltonian&                    H,
                            BlockedMatrix&                    S,
                            const ActiveEriTiles*             active_eri = nullptr);

/// Ut_p = FamilyBlocks::rotation_t of every family of F at fons.
std::vector<std::vector<double>> family_rotations(const studio::FamilyBlocks& F, const studio::FONSnapshot& fons,
                                                  const studio::GeminalTemplate* T);

/// B = Ut_p AU (mpp x mpq, row-major), AU = A Ut_q^T (mxp x mpq), of coupled block (p, q), A its dense ext block
/// (mxp x mxq).
void rotate_block(const studio::FamilyBlocks& F, int p, int q, const std::vector<std::vector<double>>& Ut,
                  const double* A, std::vector<double>& AU, std::vector<double>& B);

/// Weights of the cross-family catalog pairs of an SI cassette's family-basis matrix. A weight X_ij (nT values) on the
/// family-basis element (i, j), i in the pool of p, j in the pool of q != p, reaches the catalog pairs of their ext members as
///   W_pq = Ut_p^T X_pq Ut_q   (x_size(p) x x_size(q) per value; X_pq o D for a damped element in X).
/// Blocks are formed per family group p: begin(p) drops those of the previous group; at(x, y, fill) returns the
/// nT values W_pq[xpos x, xpos y] of the catalog pair (x of p, y of q), forming W_pq on first use from
/// fill(i, j, k, double* x) for every pool pair (i of p, j of q), k = F.block(min(p, q), max(p, q)).
class CrossWeights {
   public:
    CrossWeights(const studio::FamilyBlocks& F, const std::vector<std::vector<double>>& Ut, int nT)
        : F_(F), Ut_(Ut), nT_(nT), at_q_(static_cast<size_t>(F.n_family()), -1) {}

    void begin(int p) {
        for (int q : used_) at_q_[q] = -1;
        used_.clear();
        p_ = p;
    }

    template <class Fill>
    const double* at(int x, int y, Fill&& fill) {
        const int q = F_.fam[y];
        if (at_q_[q] < 0) {
            const int mpp = F_.p_size(p_), mpq = F_.p_size(q);
            const size_t k = F_.block(std::min(p_, q), std::max(p_, q));
            X_.assign(static_cast<size_t>(mpp) * mpq * nT_, 0.0);
            F_.for_pool_pairs(p_, q, [&](int ib, int jb, int i, int j) {
                fill(i, j, k, X_.data() + (static_cast<size_t>(ib) * mpq + jb) * nT_);
            });
            at_q_[q] = static_cast<int>(used_.size());
            used_.push_back(q);
            if (W_.size() < used_.size()) W_.resize(used_.size());
            spread(q, W_[at_q_[q]]);
        }
        return W_[at_q_[q]].data() + (static_cast<size_t>(F_.xpos[x]) * F_.x_size(q) + F_.xpos[y]) * nT_;
    }

   private:
    /// W = Ut_p^T X_ Ut_q per value, value innermost.
    void spread(int q, std::vector<double>& W);

    const studio::FamilyBlocks&             F_;
    const std::vector<std::vector<double>>& Ut_;
    int                                     nT_;
    int                                     p_ = -1;
    std::vector<int>                        at_q_;
    std::vector<int>                        used_;
    std::vector<std::vector<double>>        W_;
    std::vector<double>                     X_, Xt_, T1_, Wt_;
};

/// The catalog pairs of an SI cassette's family-basis matrix, grouped by family p (an orphaned omp for over p, nowait):
///   intra(x, y, slot) for a pair of two pool members of one family at its pair slot;
///   cross(x, y, w) for a pair of ext members of two families, w its nT CrossWeights values;
/// the cursor stands on the pair (values, shape) in both calls.
template <class Fill, class Intra, class Cross>
void walk_family_pairs(studio::PairRowCursor& cur, const studio::FamilyBlocks& F, CrossWeights& cw, Fill&& fill,
                       Intra&& intra, Cross&& cross) {
#pragma omp for schedule(dynamic, 1) nowait
    for (int p = 0; p < F.n_family(); ++p) {
        cw.begin(p);
        for (int a = F.x_off[p]; a < F.x_off[p + 1]; ++a) {
            const int x = F.x_mem[a];
            size_t k_intra = 0;
            cur.seek_row(F.ext_K[x]);
            while (cur.next()) {
                const int y = F.ext_index(cur.key_j());
                if (y < 0) continue;
                if (F.fam[y] == p) {
                    if (x < F.n && y < F.n) intra(x, y, F.row_ptr[x] + k_intra++);
                    continue;
                }
                cross(x, y, cw.at(x, y, fill));
            }
        }
    }
}

/// One-electron response of an SI state in the active span basis
///   E_pp = c_p c_p^T,  E_pq = c_p c_q^T + c_q c_p^T (p < q),  b = p Na - p (p - 1) / 2 + q - p,
/// n_b = Na (Na + 1) / 2, in dual coordinates: for the S-normalized state vector c,
///   rho = dE/dh = 2 D_core + sum_b g[b] E_b,   g[b] = c^T R_b c = <rho, Y_b>,
/// R_b = dH/dh along Y_b, the active MO operator with 1 at (p, p), resp. 1/2 at (p, q) and (q, p).
/// g_b50 is the part of g carried by the B50 damping law (zero without damped pairs).
/// Final form (polarizer_walk with PolarizerFinalInputs), A_i,p = inv_S_i Rd_i,p:
///   Q   n x n_b      Q[:, b] = R_b c
///   dQ  n_var x n_b  dQ[v, b] = c^T (dR_b/dn_v) c over the FON variables of the index, damping chain included
///   Rd  n x Na       Rd[i, p] = R_b,ii at b = (p, p) = sum_L C_L(K_i) n_{L,p}
///   X   n_b x n_b    X[b, b'] = d g_b / d h_b' = sum_damped w_ij (A_i - A_j)_b (A_i - A_j)_b',
///                    w_ij = 2 c_i c_j H_ij (l^2 + l'), l = d ln(b50)/d(e_i - e_j), l' = dl/d(e_i - e_j)
///                    (= A^T L A, L = D_w - W the damped-pair weight graph; nonzero on b, b' = (p, p) only)
///   Dr  n x Na       damping rows Dr[i, p] = d g_b / d e_i at b = (p, p) = (L A)_i,p; X = A^T Dr
///   inv_S, e_cfg     1 / S_ii and e_i = H_ii / S_ii at the walk's snapshot.
struct PolarizerTables {
    int n_active = 0;
    std::vector<double> g;
    std::vector<double> g_b50;
    int n_var = 0;
    std::vector<double> Q;
    std::vector<double> dQ;
    std::vector<double> Rd;
    std::vector<double> X;
    std::vector<double> Dr;
    std::vector<double> inv_S;
    std::vector<double> e_cfg;
    /// The symmetric active block G (row-major Na x Na, G_pq = G_qp = v[b(p, q)]) of span coordinates v.
    [[nodiscard]] std::vector<double> active_block(const std::vector<double>& v) const;
};

/// What the final form of the polarizer walk differentiates by and reads.
///   index      FON variables (DOFs of the cassette's sector, relax FONs included)
///   fons       snapshot of the walk (nullptr: reel.fon_state of the cassette's sector, the snapshot of H)
///   active_eri the couplings u_ij of the damped pairs (four-orbital channel alone, reks_arch.h PairShape::damped);
///              required when a damped pair is visited with B50 live
struct PolarizerFinalInputs {
    const studio::grad::FonVarIndex* index = nullptr;
    const studio::FONSnapshot*       fons = nullptr;
    const ActiveEriTiles*            active_eri = nullptr;
};

/// The polarizer walk: R_b = dH/dh_b of the SI matrix of build_hamiltonian_overlap (family blocks), every
/// Hamiltonian channel evaluated on the unit inputs of the span at once,
///   E_L      -> sum_r n_{L,r} (Y_b)_rr             (n_{L,r} = alpha + beta occupation, occ_cassette.microstate(L))
///   fock_act -> Y_b in both spin blocks             (threeorb_values: x3_b = x3[fock_act = 1] (Y_b)_pq)
///   (pq|rs)  -> 0,
///   R_b,ii = sum_L C_L(K_i) n_{L,p} [b = (p, p)],   R_b,ij = eval_pair_H on those inputs,
/// an intra-family pair at the FONs of its family, a cross-family element (i of p, j of q) through the rotation
///   R_b,ij = (Ut_p R_b(A) Ut_q^T)_ij,   R_b(A) the catalog pairs of the ext members at n_ref,
/// and on a damped element (H_ij = d(e_i - e_j) u_ij, u_ij four-orbital alone, e_i = H_ii / S_ii, S independent of h)
///   R_b,ij = H_ij l(e_i - e_j) (A_i,p - A_j,p) at b = (p, p),  A_i,p = inv_S_i R_b,ii.
///   g[b] = sum_i c_i^2 R_b,ii + 2 sum_{pairs i,j} c_i c_j R_b,ij.
/// Energy form (fin == nullptr): g, g_b50 only; damped H_ij, e_cfg and inv_S read from H (its pair slots).
/// Final form: every table of PolarizerTables at fin's snapshot; at reel.fon_state of the sector (the same
/// object, or fin->fons nullptr) damped H_ij, e_cfg and inv_S are read from H, at any other snapshot they are
/// evaluated as build_hamiltonian_overlap does (reel.E_L, fin->active_eri, H.ref_H), so the tables at a displaced
/// snapshot are exact. Q is built in n_b / kChunk walks: pool rows of H.row_partition and the rotation-partner
/// rows per thread, the partner rows through per-thread (n + n_x) x kChunk scatter buffers reduced in thread
/// order; dQ, X, Dr, g in the first walk.
/// H: the SIHamiltonian of build_hamiltonian_overlap with its pair slots; c: n = H.n coefficients.
PolarizerTables polarizer_walk(const studio::Reel&          reel,
                               const studio::Cassette&       si_cassette,
                               const studio::SelectorPacks&  packs,
                               const studio::Cassette&       occ_cassette,
                               const SIHamiltonian&          H,
                               double                        hf_exchange_fraction,
                               const double*                 c,
                               const PolarizerFinalInputs*   fin = nullptr);

/// Largest dimension the SI_REKS_SOLVER AUTO choice diagonalizes directly (LAPACK); above it
/// the Davidson solver computes the lowest roots.
inline constexpr int kDirectMaxDim = 4000;

/// SI eigensolver choice (SI_REKS_SOLVER) and Davidson tolerances.
struct SolverChoice {
    enum class Mode { Auto, Direct, Davidson };
    Mode   mode = Mode::Auto;
    double tol = 1e-12;       ///< SI_REKS_DAVIDSON_R_CONVERGENCE
    double degen_tol = 1e-6;  ///< REKS_GRAD_DEGEN_TOL: cluster spacing at the edge of the computed roots
    int    cassette = 0;      ///< SI cassette index
    std::vector<double> guess;  ///< Davidson start rows (DavidsonSettings::guess); unused on the direct path
    /// Davidson path: SIResult.coeffs keeps every computed physical root, not only the requested rows.
    bool   all_vectors = false;
    /// Direct path with every root requested: the demoted ghost roots keep their eigenvalues and vectors
    /// (SIResult.ghost_energies / ghost_coeffs).
    bool   keep_ghosts = false;
    /// True when an SI problem of dimension n takes the Davidson path.
    [[nodiscard]] bool iterative(int n) const {
        return mode == Mode::Davidson || (mode == Mode::Auto && n > kDirectMaxDim);
    }
};

/// Solve the n x n SI eigenproblem H c = E S c. S == I (|S_ij|, i != j, and |S_ii - 1| below
/// 1e-12) gives the standard problem, otherwise the generalized one through the
/// rank-revealing Lowdin factor, whose null space is s_k <= sigma = overlap_cutoff * max_k s_k
/// over the eigenvalues s_k of S (SIResult.overlap_sigma). Direct path (n <= kDirectMaxDim
/// under AUTO, or DIRECT): LAPACK over the dense H formed inside this call, every root.
/// Davidson path: the lowest roots only (SIResult.iterative; davidson in reks_davidson.h).
///
/// H and S are consumed and handed to the returned SIResult in .hamiltonian / .overlap,
/// together with the blocked eigendecomposition of S whenever S has a block of size > 1.
/// `states` sets the state-axis counts (n_store, n_print, n_prop, n_vec) and so the
/// eigenvector rows kept; -1 = all_roots (every physical root direct, the lowest
/// kDavidsonAllRoots on the Davidson path).
reks::SIResult diagonalize(SIHamiltonian H, BlockedMatrix S, double overlap_cutoff,
                           const StateRequest& states, const SolverChoice& solver);

/// Counters of the SI Hamiltonian of si_cassette: diagonal and off-diagonal
/// terms per coupling channel, the distinct values each channel reads, FON factors,
/// overlap pairs, coupled pairs whose catalog shape is damped (packs = the selector band
/// of the cassette's sector, as for build_hamiltonian_overlap).
HamiltonianStats hamiltonian_stats(const studio::Cassette& si_cassette,
                                   const studio::SelectorPacks& packs);

/// Roots of the SI pencil H a = E S a of `sir`: the kept physical rows with energies, and the ghost rows.
/// complete: direct path with every retained root among rows and ghosts.
struct SIRootView {
    const reks::SIResult* sir = nullptr;
    int n_rows = 0;
    const double* E = nullptr;            ///< n_rows energies
    const double* rows = nullptr;         ///< n_rows x n
    int n_ghost = 0;
    const double* ghost_E = nullptr;      ///< n_ghost energies
    const double* ghost_rows = nullptr;   ///< n_ghost x n
    bool complete = false;

    /// Rows from sir.coeffs (n_vec rows), sir energies and sir.ghost_*.
    static SIRootView of(const reks::SIResult& sir);
};

/// SI-vector response of one excluded root P to the columns Q, in the span basis:
///   Lambda0 = -(H - E_P S)^+ P_perp Q on the S-complement of c_P,   Lambda0[:, b] = d c_P / d h_b,
///   spectral part  -sum_J c_J Gt_J / (E_J - E_P),  Gt_J = c_J^T Q,  J != P over the computed roots
///                  (direct path: every retained root, ghosts included);
///   Davidson path: + the complement solve (complement_solve) on the roots above the computed ones.
/// Near-degenerate partners N (|E_J - E_P| <= degen_tol, or with the kernel M |E_J - E_P| <= 2 |Gt_J M Gt_J^T|)
/// are kept apart from lambda0 and border the capacitance of the kernel coupling (far roots through lambda0,
/// Gt_f^T D_f^-1 Gt_f = -Q^T lambda0):
///   Cap = [ I - 2 M Q^T lambda0   -2 M Gt_N^T ]
///         [ Gt_N                   D_N        ],   D_N = diag(E_J - E_P);  N empty: I + 2 M Gt^T D^-1 Gt;
/// rcond = 1-norm reciprocal condition number of Cap (DGECON), -1 without a kernel.
/// The full response is lambda0 - sum_N c_J Gt_J / (E_J - E_P) (full()); both are S-orthogonal to c_P.
struct PolarizerResponse {
    int n = 0;
    int n_b = 0;
    std::vector<double> lambda0;   ///< n x n_b row-major, near partners excluded
    std::vector<int> near;         ///< near partner roots
    std::vector<double> near_gap;  ///< E_J - E_P of the near partners
    std::vector<double> near_c;    ///< |N| x n, their vectors
    std::vector<double> near_G;    ///< |N| x n_b, Gt_J = c_J^T Q
    int nearest = -1;              ///< nearest physical computed root J != P
    double gap = 0.0;              ///< E_nearest - E_P
    int n_rows = 0;                ///< kept physical rows of the root view (excluded rows included)
    int n_spectral = 0;            ///< roots in the spectral part of lambda0 (ghosts included)
    int n_ghost = 0;               ///< ghost roots among them
    bool complement = false;       ///< the Davidson complement solve ran
    ComplementSolution pcg;        ///< complement solve counters (x folded into lambda0 and released)
    double rcond = -1.0;
    double max_projected = 0.0;    ///< max_{e,b} |c_e^T S lambda0[:, b]| removed by the S-orthogonalization
    std::vector<double> excl_G;    ///< ne x n_b: a_e^T Q of the excluded rows e
    double min_ghost_gap = 0.0;    ///< min |E_g - E_col| over the ghosts and columns (no ghost: 0)
    [[nodiscard]] std::vector<double> full() const;
};

/// Response of the excluded rows [e0, e0 + ne) of the root view v to the n x n_b columns Q:
///   lambda0[:, b] = -sum_{J not excluded} a_J (a_J^T Q[:, b]) / (E_J - E_b),  S-orthogonalized to the excluded rows.
/// E_col null: one excluded root P = e0, E_b = E_P (Q = PolarizerTables::Q at c_P, M the n_b x n_b span
/// kernel <E_a, Kenv E_b> or nullptr, near partners as above). E_col set: column b at its own energy E_col[b], no
/// near partners and no kernel; every physical J not excluded must lie farther than degen_tol from every E_col[b].
/// Davidson path (both cases): the complement solve at the column energies E_b with residual tolerance tol; the
/// chain E_j - E_{j-1} <= degen_tol from the top excluded root must end below the last kept row (unless every
/// retained root is computed).
PolarizerResponse polarizer_response(const SIRootView& v, int e0, int ne, const std::vector<double>& Q, int n_b,
                                     const double* E_col, const double* M, double tol, double degen_tol);

/// Configuration weights of the reported states, w[i*n + j] = c_ij (S c_i)_j
/// (n = sir.n_states, i < sir.n_vec); each row sums to c_i^T S c_i = 1.
std::vector<double> state_weights(const reks::SIResult& sir);

}  // namespace si
}  // namespace reks
}  // namespace psi

#endif  // REKS_SI_H
