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

#ifndef PSI4_LIBREKS_REKS_DRESS_H
#define PSI4_LIBREKS_REKS_DRESS_H

// Inter-geminal dressing of the SI Hamiltonian:
//   dH = W G W^T,  W = C B,  G = blockdiag_b (E0 - H_QQ^b)^-1,  E0 = E_PPS of the SA ensemble.
// Over the scheme-0 geminals k = (p_k, q_k):
//   y = sum_k ([p_k doubly occupied] - [q_k empty]);
//   q: the M_s = 0 determinants with one electron moved between two geminals (donor 1 e, acceptor 3 e,
//      spectators 2 e) and y != 0 -- the Q determinants, outside every configuration (S[K, q] = 0);
//   d: the M_s = 0 determinants of the file's configurations within two spin-orbital excitations of some q.
//   C[K, d] (n x n_d): the amplitude of determinant d in configuration K,
//   B[d, q] (n_d x n_q): <d|H|q>,
//   H_QQ^b: <q|H|q'> inside block b of q (same donor, acceptor and spectator classes).

#include "reks_si_types.h"

#include <memory>
#include <vector>

namespace psi {
namespace reks {

namespace studio {
class Cassette;
struct Reel;
}  // namespace studio

/// The Q part, per block b over q in [begin[b], begin[b+1]):
///   H_QQ^b = U_b diag(lambda_b) U_b^T  (spectral form, decompose),
///   G_b = U_b diag(1 / (E0 - lambda_b)) U_b^T  (dense tile at one E0, form_tiles; U_b kept only with keep_U).
struct DressQPart {
    int n_q = 0;
    std::vector<int>    begin;   ///< n_blocks + 1 block bounds in q
    std::vector<int>    block_of_q;  ///< block b of q, begin[b] <= q < begin[b+1]
    std::vector<double> lambda;  ///< eigenvalues of H_QQ^b at q in [begin[b], begin[b+1]), ascending per block
    std::vector<double> U;       ///< eigenvector tiles back to back, U_b[r*m + k] = component r of vector k
    std::vector<double> G;       ///< G_b tiles back to back, row-major (after form_tiles)
    std::vector<size_t> g_off;   ///< n_blocks + 1 offsets into U and G
    double min_gap = 0.0;        ///< min_{b,k} |E0 - lambda_bk| (after form_tiles)

    int n_blocks() const { return static_cast<int>(begin.size()) - 1; }
    int dim(int b) const { return begin[b + 1] - begin[b]; }

    /// Layout of the blocks over q in [begin[b], begin[b+1]): block_of_q[q] = b, g_off[b] = sum_{b' < b} dim(b')^2.
    static void block_layout(const std::vector<int>& begin, std::vector<int>& block_of_q, std::vector<size_t>& g_off);

    /// Spectral form (U, lambda) of the dense block Hamiltonians H_QQ^b, the tiles of `hqq` at the offsets g_off
    /// of the same layout.
    static DressQPart decompose(std::vector<int> begin, const std::vector<double>& hqq);

    /// G at E0 from the spectral form, written over U's storage (U is released) or, with keep_U, into its own
    /// storage beside U. Throws when some 1 / (E0 - lambda_bk) is not finite (E0 at an eigenvalue of a block).
    void form_tiles(double E0, bool keep_U = false);

    /// Zt = U^T Z per block (the Q coordinates in the eigenbasis of H_QQ^b); Z, Zt: n_q rows of strides ldz, ldt,
    /// nv columns. Needs U (decompose, form_tiles with keep_U).
    void to_eigenbasis(int nv, const double* Z, int ldz, double* Zt, int ldt) const;
    /// X = U Xt per block (back from the eigenbasis of H_QQ^b); Xt, X: n_q rows of strides ldt, ldx, nv columns.
    /// Needs U.
    void from_eigenbasis(int nv, const double* Xt, int ldt, double* X, int ldx) const;

    /// Zout = G Z (|G| with absolute); Z, Zout: n_q rows of strides ldz, ldo, nv columns.
    void apply(int nv, const double* Z, int ldz, double* Zout, int ldo, bool absolute) const;
};

/// B and its transpose over the d set of one catalog file, and the Q part.
struct DressShared {
    CsrMatrix B;    ///< n_d x n_q
    CsrMatrix Bt;   ///< n_q x n_d
    std::shared_ptr<const DressQPart> q;
};

/// The dressing of one SI cassette, D = C B G B^T C^T over its n configurations.
struct Dressing {
    std::shared_ptr<const DressShared> shared;
    CsrMatrix C;              ///< n x n_d
    CsrMatrix Ct;             ///< n_d x n
    std::vector<double> d;    ///< D_ii
    BlockedMatrix D_blk;      ///< D restricted to the overlap blocks of S (the layout of SIHamiltonian::blocks)
    /// Intermediates of apply (n_d x nv, n_q x nv twice), grown on demand and reused across calls.
    mutable studio::UninitVector<double> work_u, work_z, work_gz;

    /// C, its transpose, d and D_blk over the overlap blocks `layout`; per block c the rows W_c = C_c B are formed
    /// densely over the columns of the Q blocks they reach and D_blk_c = W_c G W_c^T.
    static Dressing build(std::shared_ptr<const DressShared> shared, CsrMatrix C, const BlockedMatrix& layout);

    /// The fold stages of D X (absolute: |C|, |B|, |G| and |X|), X rows of stride ldx, outputs nv columns:
    ///   U = C^T X (n_d x nv),  Z = B^T U,  GZ = G Z (n_q x nv),  R = B GZ (n_d x nv; R may alias U).
    void fold(int nv, int ldx, const double* X, double* U, double* Z, double* GZ, double* R, bool absolute) const;
    /// Y[:, 0:nv] += D X = C R (rows of stride ld; absolute: the elementwise bound |C| |B| |G| |B^T| |C^T| |X|).
    void apply(int nv, int ld, const double* X, double* Y, bool absolute) const;
    /// Y += sign D_blk X (rows of stride ld), the in-block part of D.
    void apply_blocks(int nv, int ld, const double* X, double* Y, double sign) const;
    /// D as a dense row-major n x n matrix: W G W^T over the single block of all n configurations.
    std::vector<double> dense() const;
    /// Longest rounding chain into one component of Y += D X (apply).
    double chain_length() const;
};

/// The folds of the dressing's response for nT targets of one cassette, target t with ket c_t and bra cb_t
/// (cb_t = c_t for a state): columns k = 2 t (ket x = c_t) and 2 t + 1 (bra x = cb_t), innermost,
///   u = C^T x,  z = G B^T u,  r = B z,  e[t] = -(z_{2t+1} . z_{2t}).
/// With them d(cb^T D c) = sum dC[K,d] (cb_K r_d + c_K rb_d) + sum dB[d,q] (ub_d z_q + u_d zb_q)
///   + sum_{q<q'} dH_QQ[q,q'] (zb_q z_q' + zb_q' z_q) + sum_q dE_q zb_q z_q + e dE0   (u, z, r: ket; ub, zb, rb: bra).
/// row_live over the dress_hq rows [d; q]: B row d live when some u[d, :] != 0, H_QQ row n_d + q when some
/// z[q, :] != 0; a dead row carries zero weight in every target.
///
/// Spectral source (spectral = true, window of kw roots a_m at E_m): every column
/// lies in span A_W, kets a_m (energy E_m) shared by the targets, bras w^t_m = A_W g^t_m,
/// g^t_m = (cI_m c~_J + cJ_m c~_I) / 2 (G^t[n, m] = g^t_m[n], symmetric), G(E) = (E - H_QQ)^-1:
///   Ud = C^T A_W,  Z[:, m] = z_m = G(E_m) B^T C^T a_m,  Zb^t[:, m] = zb^t_m = G(E_m) B^T C^T w^t_m,
///   zt^t = Z G^t + Zb^t,  rt^t = B zt^t.
/// With them d(c~_I^T Delta c~_J) at frozen (E_m, a_m) = sum dC[K,d] sum_n a_n,K rt^t[d,n]
///   + sum dB[d,q] sum_n Ud[d,n] zt^t[q,n] + sum_{q<q'} dH_QQ[q,q'] sum_m (Z[q,m] Zb^t[q',m] + Z[q',m] Zb^t[q,m])
///   + sum_q dE_q sum_m Z[q,m] Zb^t[q,m]; no E0 term (e empty).
/// row_live: B row d when some Ud[d, :] != 0, H_QQ row n_d + q when some Z[q, :] or Zb^t[q, :] != 0.
struct DressResponse {
    int nT = 0;
    int n_d = 0;
    int n_q = 0;
    std::vector<double> u;        ///< n_d x 2 nT
    std::vector<double> r;        ///< n_d x 2 nT
    std::vector<double> z;        ///< n_q x 2 nT
    std::vector<double> e;        ///< nT
    std::vector<char> row_live;   ///< n_d + n_q

    bool spectral = false;
    int kw = 0;                   ///< window columns
    std::vector<double> Ud;       ///< n_d x kw
    std::vector<double> Z;        ///< n_q x kw
    std::vector<double> Zb;       ///< n_q x nT kw: row q holds Zb^t[q, m] at t * kw + m
    std::vector<double> zt;       ///< n_q x nT kw, the same layout
    std::vector<double> rt;       ///< n_d x nT kw, the same layout
};

/// The response folds of `D` for the targets (c[t], cb[t]), t < nT, each over the cassette's n configurations.
DressResponse dress_response(const Dressing& D, int nT, const double* const* c, const double* const* cb);

/// Attach a dressing to H: diag += d, blocks += D_blk (diagonal included, so the tiles keep matching diag).
void attach_dressing(SIHamiltonian& H, std::shared_ptr<const Dressing> dressing);

/// Numeric dressing values of one catalog file in its own ids: C over the file's configurations x its d set,
/// B over d x q, and the dense H_QQ block tiles (diagonal E_q included) over q in [q_begin[b], q_begin[b+1]).
struct DressValues {
    CsrMatrix C;
    CsrMatrix B;
    std::vector<int>    q_begin;
    std::vector<double> hqq;
};

/// B, q_begin and hqq of the dressed catalog file of the SI cassette, from its dress_hq cells (eval_pair_H at the
/// reel's E_L and fock_act and the active ERIs `eri`; the cells carry no FON factor, so the sector's FON snapshot
/// eval_pair_H takes does not enter the values):
///   B[d, q] = <d|H|q>,  H_QQ^b[q, q'] = <q|H|q'> (q, q' in block b),  H_QQ^b[q, q] = E_q = E_L(dress_q_ms[q]).
/// with_hqq false: B and q_begin only, hqq left empty.
void dress_file_values(const studio::Cassette& si_cassette, const studio::Reel& reel, const ActiveEriTiles& eri,
                       bool with_hqq, DressValues& v);

/// C of the same file over all its configurations: the rows of the cassette's sector at that sector's FON snapshot,
///   C[k, d] = coeff_palette[coeff] * prod(factor window)  (determinant amplitudes),
/// the rows of every other sector empty.
void dress_sector_c(const studio::Cassette& si_cassette, const studio::Reel& reel, DressValues& v);

/// B (moved out of `values`), B^T and the Q part q (Q, blocks and H_QQ are the same in every file).
std::shared_ptr<const DressShared> make_dress_shared(DressValues& values, std::shared_ptr<const DressQPart> q);

/// C_S of a cassette whose configurations are the file configurations K_file[i] (i in cassette order): rows K_file of
/// values.C.
CsrMatrix cassette_c(const DressValues& values, const std::vector<int>& K_file);

/// The dressing of a cassette whose configurations are the file configurations K_file[i]: Dressing::build of
/// cassette_c over the cassette's overlap blocks `layout`.
std::shared_ptr<const Dressing> cassette_dressing(const DressValues& values, std::shared_ptr<const DressShared> shared,
                                                  const std::vector<int>& K_file, const BlockedMatrix& layout);

}  // namespace reks
}  // namespace psi

#endif
