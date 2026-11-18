/*
 * @BEGIN LICENSE
 *
 * Psi4: an open-source quantum chemistry software package
 *
 * Copyright (c) 2007-2026 The Psi4 Developers.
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
#pragma once

#include <array>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <vector>

#include "psi4/libmints/potentialint.h"
#include "psi4/libmints/typedefs.h"
#include "psi4/pragma.h"

namespace libint2 {
template <typename Real>
class FmEval_Chebyshev7;
}

namespace psi {

class BasisSet;
class IntegralFactory;

/// Sizes and construction time of a SiteField.
struct SiteFieldStats {
    size_t shell_pairs;            ///< shell pairs P >= Q of the basis
    size_t primitive_pairs;        ///< primitive pairs of those shell pairs
    size_t kept_shell_pairs;       ///< shell pairs with at least one kept primitive pair
    size_t pair_classes;           ///< classes of the kept shell pairs ("kept pairs" below)
    size_t kept_primitive_pairs;   ///< kept primitive pairs of the classes
    double dropped_bound;          ///< sum of the bounds w_k of the dropped primitive pairs
    size_t sites;                  ///< number of sites
    size_t blocks;                 ///< blocks of kSiteBlock sites
    size_t bytes_sites;            ///< Morton-sorted sites and their permutation
    size_t bytes_primitives;       ///< kept primitive pairs and their offsets
    size_t bytes_work;             ///< work items: leaf block ranges and far (node, block) items
    size_t bytes_classical;        ///< primitive-pair centres, pair spheres, site blocks, one-centre groups
    size_t bytes_tree;             ///< tree nodes, their A_n and pair order
    size_t nodes;                  ///< tree nodes
    size_t leaves;                 ///< tree leaves
    size_t near_pair_sites;        ///< (kept pair, site) on the near level
    size_t classical_pair_sites;   ///< (two-centre kept pair, site) evaluated as point multipoles
    size_t centre_pair_sites;      ///< (one-centre kept pair, site) inside a one-centre multipole
    size_t centre_group_sites;     ///< (atom, site) one-centre multipoles evaluated
    size_t far_items;              ///< accepted (node, site block) items
    size_t far_node_sites;         ///< (node, site) of the accepted items
    size_t far_pair_sites;         ///< (two-centre kept pair, site) inside accepted nodes
    double far_mean_order;         ///< mean expansion order L of the accepted items
    double classical_work;         ///< sum over classical (pair, site) of kept primitive pairs x count(n) and over
                                   ///< one-centre (atom, site) multipoles of count(order)
    double far_work;               ///< sum over far (node, site) of (L + 1)^2
    size_t near_primitive_sites;   ///< (kept primitive pair, site) inside the near (pair, block) items
    size_t near_boys_sites;        ///< of those, p_k |P_k - r_s|^2 < T0(n_k + delta): Boys functions needed
    double near_boys_orders;       ///< sum over the Boys (primitive pair, site) of n_k + delta + 1
    double near_primitive_work;    ///< sum over the near (kept primitive pair, site) of count(n_k + delta)
    /// Unit work of the cost model by Hermite order n = n_k + delta (index n <= 2 max_am + delta):
    std::vector<double> classical_order_work;  ///< classical (two-centre pair, site): kept primitive pairs x count(n)
    std::vector<double> near_order_work;       ///< near (kept primitive pair, site): count(n)
    std::vector<double> centre_order_work;     ///< one-centre (atom, site) multipoles of order + delta = n: count(n)
    size_t hermite_doubles;        ///< per-pass Hermite densities per density: kept primitive pairs x
                                   ///< components + one-centre prefixes
    size_t moment_doubles;         ///< per-pass stored node moments per density: sum over the nodes with far
                                   ///< items of (L_far + 1)^2
    size_t moment_stack_doubles;   ///< per-density moments held by one root-to-leaf path of the traversals:
                                   ///< largest over the paths of the sum over its nodes of (L_req + 1)^2 of
                                   ///< the node and of its children
    size_t visited_nodes;          ///< (node, site block) pairs examined by the level selection
    double far_gradient_scale;     ///< sum over far items of (sites of the block) A_0(N) / R^(1 + delta)
    double construction_seconds;   ///< wall time of the constructor
};

/// Hermite components (t, u, v) up to order nmax, by increasing order t + u + v and CCA order inside an
/// order; index[(t (nmax + 1) + u) (nmax + 1) + v] is the position of (t, u, v). The recursion of component
/// c > 0 on its first nonzero axis a:
///     R^(j)_c = coef[c] R^(j+1)_{m2[c]} + (P - r)_a R^(j+1)_{m1[c]},
/// with the initialiser of a Gaussian charge distribution of exponent p at P, T = p |P - r|^2,
///     asymptotic (T >= t0):  R^(j)_000 = (-1)^j (2j-1)!! / |P - r|^(2j+1),
///     Boys (T < t0):         R^(j)_000 = 2 (p / pi)^(1/2) (-2p)^j F_j(T),
/// so that T_c(P - r) = R^(0)_c = d^tuv_P (1/|P - r|) (asymptotic, a point multipole) or d^tuv_P of
/// (p/pi)^(3/2) int exp(-p |r' - P|^2) / |r' - r| dr' (Boys); m1[c], m2[c] < c. The ladder of c (order n) expands its
/// derivative of a scaled regular solid harmonic, d^tuv R_lm = sum_{d=-n..n} ladder[c][d + n] R_{l-n, m+d}, from
///     d/dz R_lm = R_{l-1,m},  (d/dx + i d/dy) R_lm = R_{l-1,m+1},  (d/dx - i d/dy) R_lm = -R_{l-1,m-1}.
/// raise[c][a] is the position of c + e_a (-1 above nmax), so that d/dP_a T_c = T_{raise[c][a]}.
struct SiteFieldHermite {
    int nmax = -1;
    std::vector<std::array<int, 3>> tuv;
    std::vector<std::array<int, 3>> raise;
    std::vector<int> index, axis, m1, m2, coef;
    std::vector<std::vector<std::complex<double>>> ladder;
    /// Boys functions F_j, j <= nmax (libint Chebyshev interpolation).
    std::shared_ptr<const libint2::FmEval_Chebyshev7<double>> boys;
    explicit SiteFieldHermite(int nmax);
    /// Number of components of order <= n.
    static constexpr int count(int n) { return (n + 1) * (n + 2) * (n + 3) / 6; }
    /// Doubles of the work array of potentials(n, ., ., ., ., S, ., .).
    static size_t work_size(int n, size_t S) { return (n + 5) * S + n + 1; }
    /// T[c S + s] = T_c(P - r_s), c < count(n), for the S sites r_s = sites[3 s .. 3 s + 2]; precondition: S is a
    /// multiple of the SIMD width of sitefield.cc, else PSIEXCEPTION. The Boys initialiser of exponent p is used at
    /// the sites with p |P - r_s|^2 < t0, the asymptotic one elsewhere (t0 = 0: a point multipole at every site).
    /// The levels run in place in T from j = n down to j = 0: the components of order <= n - j in decreasing c
    /// (m1[c], m2[c] < c still hold level j + 1), then R^(j)_000 from work.
    void potentials(int n, const double* P, double p, double t0, const double* sites, size_t S, double* work,
                    double* T) const;
};

/// Errors of the solid-harmonic unit of SiteField, computed on fixed random samples:
///     addition    max |sum_lm conj(R_lm(a)) I_lm(b) - 1/|b - a|| |b - a| at L = 30, |a| <= |b|/4
///     translation max |<M2M(M), W> - <M, L2L(W)>| / (|M| |W|) at L = 30
///     multipole   max error of a Hermite point multipole (orders 0..4) moved by P2M, M2M and evaluated
///                 through I_lm against the exact T_tuv, relative to n!/|P - r|^(n+1), at L = 30,
///                 |P| <= 0.12 |r|
///     gradient    the same multipoles through the gradient of I_lm,
///                 d_z I_lm = -I_{l+1,m}, (d_x + i d_y) I_lm = I_{l+1,m+1}, (d_x - i d_y) I_lm = -I_{l+1,m-1},
///                 against the exact d/dr_a T_tuv(P - r) = -T_{tuv + e_a}, relative to (n+1)!/|P - r|^(n+2)
///     tail        max over n = 0..10, L in {4, 8, 16}, x in [0.2, 0.7] of |exact - expansion to L| / bound,
///                 bound = n!/R^(n+1) S(L, n, x)
///     t0          T0(n), n = 0..10
struct SiteFieldSelfTest {
    double addition;
    double translation;
    double multipole;
    double gradient;
    double tail;
    std::vector<double> t0;
};
PSI_API SiteFieldSelfTest site_field_selftest();

/**
 * Site-resolved unit point charge integrals J_s[p][q] = (p| -1/|r - r_s| |q) of a basis and a set of sites
 * (N x 3, bohr), with the shell pairs and primitive pairs screened by a rigorous site-independent bound.
 * Immutable after construction; the methods are const and reentrant.
 *
 * Screening. For a primitive pair k = (i in P, j in Q), exponents alpha, beta, contraction coefficients
 * c_i, c_j (normalisation embedded), angular momenta l_P, l_Q and 0 <= theta <= 1/2:
 *     r^l exp(-alpha r^2) <= (l / (2 e theta alpha))^(l/2) exp(-(1 - theta) alpha r^2)
 *     |pure function| <= g_l r^l, g_l = max over the pure functions of sum |Cartesian-to-pure coefficient|
 *     sup_s int exp(-p' |r - P'|^2) / |r - r_s| dr = 2 pi / p'
 * give, for every function pair of P, Q and every site,
 *     |J_s^k| <= b_k = |c_i c_j| g_P g_Q (l_P/(2 e theta_P alpha))^(l_P/2) (l_Q/(2 e theta_Q beta))^(l_Q/2)
 *                      (2 pi / p') exp(-mu' AB^2),
 * alpha' = (1 - theta_P) alpha, beta' = (1 - theta_Q) beta, p' = alpha' + beta', mu' = alpha' beta' / p',
 * minimised over theta in {0.05, 0.10, ..., 0.50} per shell (theta = 0 for l = 0). With max_derivative 1,
 * b_k = max(value bound, Tbra + Tket), Tbra (Tket) the bound with the bra (ket) factor replaced by the bound
 * of its derivative,
 *     |d_x (poly_l exp(-alpha r^2))| <= (l r^(l-1) + 2 alpha r^(l+1)) exp(-alpha r^2)
 *       <= [l ((l-1)/(2 e theta alpha))^((l-1)/2) + 2 alpha ((l+1)/(2 e theta alpha))^((l+1)/2)]
 *          exp(-(1 - theta) alpha r^2),
 * each term minimised over theta on its own. Primitive pairs are dropped in increasing order of
 * w_k = (2 - delta_PQ) n_P n_Q b_k while the sum of the dropped w_k stays <= kScreen, so for every site
 * |delta phi_s| <= kScreen max|X| and |delta V_pq| <= kScreen sum_s |q_s|. Before the primitive bounds a
 * shell-pair prefilter bounds sum_k b_k by the same expression at theta = 1/4 with the smallest exponents of
 * P and Q in 2 pi / p' and mu' (both decrease with the exponents):
 *     B_PQ = (S_P S_Q [+ S'_P S_Q + S_P S'_Q]) (2 pi / p'_min) exp(-mu'_min AB^2),
 *     S_P = g_P sum_i |c_i| (l_P/(2 e alpha_i / 4))^(l_P/2), S'_P the same with the derivative factor;
 * the shortest increasing prefix of W_PQ = (2 - delta_PQ) n_P n_Q B_PQ with sum <= kScreen enters the drop
 * order as one item per shell pair (a prefiltered pair that is not dropped is kept whole). A shell pair with
 * no kept primitive pair is dropped.
 *
 * Pair classes. The kept shell pairs of one atom pair whose shells P and Q have identical exponent lists
 * (general contractions, Pople SP shells) share P_k and p_k of every primitive pair and form one class: the
 * union of the kept primitive pairs of its members (a member's dropped primitive pair inside the union is kept
 * and its w_k leaves the dropped sum), order n_k = max over the members of l_P + l_Q, and per primitive pair
 * one Hermite expansion H^k = sum over the members of their H^{ab,k} (a member of lower order fills the
 * components of its order, which come first). Below a "kept pair" is a class: the levels, the tree, the far
 * field and the unit passes run over classes; densities, matrices and atom derivatives contract per member.
 *
 * Levels of a (kept pair, site). With the Hermite expansion of a primitive pair k (exponent p_k,
 * centre P_k, order n_k = l_P + l_Q), H^{ab,k}_tuv = (pi/p_k)^(3/2) c_i c_j E^{ab}_t E^{ab}_u E^{ab}_v and
 * T^k_tuv(P - r) from the recursion of SiteFieldHermite,
 *     R^(j)_{t,u,v} = (t - 1) R^(j+1)_{t-2,u,v} + (P - r)_x R^(j+1)_{t-1,u,v}   (likewise u, v),
 *     R^(j)_000 = 2 (p_k/pi)^(1/2) (-2 p_k)^j F_j(p_k |P - r|^2),
 * the integral of k is
 *     J_s(ab)|_k = - sum_tuv H^{ab,k}_tuv T^k_tuv(P_k - r_s)
 * (McMurchie-Davidson with the (pi/p_k)^(3/2) of H taken out). When p_k |P_k - r_s|^2 >= T0(n_k + delta),
 * Q(n + 1/2, T0(n)) = erfc(sqrt T0) + exp(-T0) sum_{j<n} T0^(j+1/2) / Gamma(j + 3/2) = 1e-16, delta =
 * max_derivative, every F_j, j <= n_k + delta, equals its asymptotic form (2j-1)!! sqrt(pi) / (2^(j+1) T^(j+1/2))
 * to 1e-16 relative, R^(j)_000 = (-1)^j (2j-1)!! / |P - r|^(2j+1), and T^k_tuv = T_tuv(P - r) = d^tuv_P (1/|P - r|)
 * is a point multipole. Decisions are taken per (shell pair, block of kSiteBlock sorted sites) on bounding
 * spheres (centre c_b, radius rho_b), with r_k = sqrt(T0(n_k + delta) / p_k):
 *   classical  two-centre pair: |C_PQ - c_b| - rho_b >= R_PQ, C_PQ = (A + B)/2,
 *              R_PQ = max_k (|P_k - C_PQ| + r_k): every kept k is a point multipole at P_k;
 *   one-centre the pairs of an atom A (P_k = A) sorted by r_PQ = max_k r_k; the first j(b) of them, those with
 *              r_PQ <= |A - c_b| - rho_b, form one multipole at A (prefix sum of their Hermite densities);
 *   near       every other (pair, block): every kept k with the initialiser chosen per site (asymptotic where
 *              p_k |P_k - r_s|^2 >= T0(n_k + delta), Boys otherwise), the same recursion and contractions.
 * Potentials contract the density once per pass, D^k_tuv = sum_ab X_ab H^{ab,k}_tuv (X_ab gathered from both
 * triangles), for every kept primitive pair; matrices accumulate w^k_tuv = sum_s q_s T^k_tuv(P_k - r_s) and the
 * owner of the shell pair contracts V_ab = - sum_k sum_tuv H^{ab,k}_tuv w^k_tuv.
 *
 * Derivatives of E_t = sum_s (W_st tr(D J_s) + q_s tr(P_t J_s)) on the same levels. The atom derivative
 * distributions of a primitive pair follow from d/dA_x (x_A^i e^{-alpha x_A^2}) = 2 alpha x_A^(i+1) e^{..} -
 * i x_A^(i-1) e^{..} at the same P_k: G^{A,x}_tuv = (pi/p)^(3/2) c_i c_j E'_t E_u E_v,
 *     E'^{ij}_t = 2 alpha E^{i+1,j}_t - i E^{i-1,j}_t   (B: 2 beta E^{i,j+1}_t - j E^{i,j-1}_t),
 * of order up to n_k + 1. Two-centre pairs: dE_t/dA_x = - sum_k sum_ab G^{ab,k,A,x}_tuv (D_ab w^k_tuv(W_t) +
 * P_t,ab w^k_tuv(q)) with w^k the Hermite potentials of order n_k + 1 of the charge sets W_t and q;
 * sites: tr(X dJ_s/dr_s,a) = sum_k sum_tuv D^k_tuv(X) T^k_{tuv + e_a}(P_k - r_s), on every level. One-centre pairs
 * (their multipoles and their near primitive pairs) move with A as a whole: the atom takes minus their site
 * derivatives.
 *
 * Far field. Two-centre kept pairs are binned by extent class e = floor(log2 R_PQ) into octrees of their
 * centres C_PQ (a node is split at the centre of its box while it holds more than kLeafPairs pairs).
 * Node N: C_N the centre of the bounding box of its P_k, rho_N = max |P_k - C_N|,
 * lambda_N = max (|P_k - C_N| + r_k), A_n(N) = sum_k (2 - delta_PQ) sum_ab sum_{t+u+v=n} |H^{ab,k}_tuv|
 * (pure a, b), and for max_derivative 1 A'_n(N) = sum_k max over the six (centre, direction) of
 * (2 - delta_PQ) sum_ab sum_{t+u+v=n} |G^{ab,k}_tuv|. With the scaled complex solid harmonics R_lm, I_lm and
 *     1/|P - r| = sum_lm conj(R_lm(P - C)) I_lm(r - C)                      (|P - C| < |r - C|),
 * the node moments are M_lm = sum_k sum_tuv D^k_tuv d^tuv conj(R_lm)(P_k - C_N) (point multipoles at P_k:
 * the Gaussian width adds nothing outside lambda_N) and phi_s = - sum_{l <= L} sum_m M_lm I_lm(r_s - C_N).
 * A (node, site block) at R = |c_b - C_N| - rho_b is far with order L when R >= lambda_N and
 *     sum_m B_m(N) m! R^(delta - m) S(L, m, rho_N / R) <= kFarEps A_0(N),   B_m = A_{m - delta} + delta A'_m,
 *     S(L, m, x) = sum_{l > L} binom(l, m) x^(l - m)
 * (the tail of an order-m point multipole is <= m!/R^(m+1) S(L, m, x); the gradient in r of the order-L
 * expansion of an order-n multipole is the order-(L+1) expansion of order n + 1, and (n+1)! S(L, n+1, x) >=
 * n! S(L, n, x) termwise), L the smallest such L <= kMaxOrder. Per block the nodes are visited from the roots:
 * a far node is taken when its far cost (cost model) does not exceed the sum over its children of their own
 * cheapest level (far for a far internal child, far or the pairs for a leaf), otherwise its children are
 * visited; a node that is not far passes to its children, a leaf that is not taken gives a (leaf, block) item
 * in which every pair takes its classical or near level. A node needs its moments to order
 * L_req(N) = max(L_far(N), L_req(parent)) (-1 above every far item); the traversals start at the tops, the nodes
 * with L_req >= 0 whose parent has none (a root that is never far is not a top, its far descendants are). Moments
 * go up by M2M in a post-order traversal of every top that keeps only the moments of the nodes with far items
 * (to their highest far order); for matrices W_lm = sum_s q_s I_lm(r_s - C_N) per node goes down by L2L (the
 * transpose of M2M) in a pre-order traversal of every top and to the Hermite potentials w^k_tuv by L2P (the
 * transpose of P2M).
 *
 * Sites are sorted once in Morton order of their position in the bounding box; the inputs indexed by site
 * (Q, q, W) are read and the outputs indexed by site (phi, site gradients) are written through that
 * permutation, so the methods take and return the caller's order.
 *
 * Unit passes. The near, classical and one-centre levels run per unit (a leaf of the tree, the one-centre
 * group of an atom) and block of sites; the units are dealt to the threads by the cost
 *     sum over the blocks b of the unit of (sites of b) x (sum over its classical and near pairs of
 *     kClassicalCost x kept primitive pairs x count(n_k + delta) + [one-centre multipole] kClassicalCost x
 *     count(order + delta) + sum over its near pairs of kBoysCost (n_k + delta + 1) x kept primitive pairs whose
 *     sphere of radius r_k about P_k meets the sphere of b).
 * A pair or one-centre multipole evaluates T^k_c(P_k - r_s) for all sites of the block at once
 * (SiteFieldHermite::potentials with S = sites of the block, padded to kLane) and contracts them over the block.
 */
class PSI_API SiteField {
   public:
    /// Budget of the dropped primitive-pair bounds.
    static constexpr double kScreen = 1.0e-15;

    SiteField(std::shared_ptr<BasisSet> basis, const SharedMatrix& sites, int max_derivative);
    ~SiteField();

    /// Relative accuracy of the asymptotic Boys functions that defines T0.
    static constexpr double kAsymptotic = 1.0e-16;
    /// Relative tail bound of an accepted far (node, block) and the highest expansion order.
    static constexpr double kFarEps = 1.0e-15;
    static constexpr int kMaxOrder = 30;
    /// Largest number of pairs of a leaf.
    static constexpr size_t kLeafPairs = 16;
    /// Cost model of the levels, ns per site and thread on one density: far kFarCost per packed harmonic
    /// component, classical and near kClassicalCost per Hermite component of a kept primitive pair, near in
    /// addition kBoysCost per Boys function order. It selects among exact levels only.
    static constexpr double kFarCost = 1.7;
    static constexpr double kClassicalCost = 1.4;
    static constexpr double kBoysCost = 1.2;

    /// phi[s][m] = tr(X_m J_s) (N x m).
    SharedMatrix potentials(const std::vector<SharedMatrix>& X) const;
    /// V_m = sum_s Q[s][m] J_s for the columns of Q (N x m).
    std::vector<SharedMatrix> matrices(const SharedMatrix& Q) const;
    /// Derivatives of E_t = sum_s (W_st tr(D J_s) + q_s tr(P_t J_s)); needs max_derivative 1.
    SitePotentialDerivatives derivatives(const SharedMatrix& D, const std::vector<SharedMatrix>& P,
                                         const SharedVector& q, const SharedMatrix& W) const;

    /// Sum of the bounds w_k of the dropped primitive pairs.
    double dropped_bound() const { return dropped_; }
    SiteFieldStats stats() const;
    /// Work doubles a pass of potentials or matrices holds per density: the Hermite densities (stats()
    /// hermite_doubles) and the stored node moments (stats() moment_doubles).
    size_t doubles_per_density() const;

   private:
    /// Hermite densities of one density: kept primitive pairs x components, then the one-centre prefixes.
    size_t hermite_doubles() const;

    /// One-centre kept pairs of an atom at A, by increasing classical radius; for site block b the
    /// first prefix[b] of them form the one-centre multipole; order[j] is the highest Hermite order of the
    /// first j pairs (order[0] = 0).
    struct CentreGroup {
        int atom;
        std::array<double, 3> A;
        std::vector<size_t> pairs;
        std::vector<double> radius;
        std::vector<int> order;
        std::vector<std::uint32_t> prefix;
    };

    /// Thread shares of the units for the thread count of one unit pass and the leaf cursors of the pass.
    struct UnitDeal {
        int nthreads;
        std::vector<std::vector<size_t>> share;  ///< empty when share_ holds that thread count
        std::vector<size_t> cursor;
    };

    std::shared_ptr<BasisSet> basis_;
    std::shared_ptr<IntegralFactory> factory_;
    int max_derivative_;
    size_t nsite_;
    /// nmax_ = 2 max_am + max_derivative (highest Hermite order); t0_[n] = T0(n), n = 0 .. nmax_.
    int nmax_;
    std::vector<double> t0_;
    /// far_log_binomial_[m] = ln binom(l0, m), l0 = max(kMaxOrder + 1, m): first far tail term at Lmax = kMaxOrder.
    std::vector<double> far_log_binomial_;
    /// far_factorial_[m] = m!, m = 0 .. nmax_.
    std::vector<double> far_factorial_;
    SiteFieldHermite hermite_;
    /// Cartesian-to-pure coefficients C[a][c] (npure x ncart) per angular momentum.
    std::vector<std::vector<double>> pure_;
    /// Sites in Morton order (N x 3); order_[i] is the caller's index of sorted site i.
    SharedMatrix sorted_sites_;
    std::vector<size_t> order_;
    /// Bounding spheres (centre, radius) of the blocks of kSiteBlock sorted sites.
    std::vector<std::array<double, 4>> blocks_;
    /// Kept pair n (a class): member shell pairs (P >= Q) members_[member_offset_[n] .. member_offset_[n + 1]),
    /// kept primitive pairs (i, j) primitives_[primitive_offset_[n] .. primitive_offset_[n + 1]), centres P_k in
    /// centres_.
    std::vector<std::pair<int, int>> members_;
    std::vector<size_t> member_offset_;
    /// Hermite order n_k of each kept pair.
    std::vector<int> pair_order_;
    std::vector<size_t> primitive_offset_;
    std::vector<std::array<std::uint16_t, 2>> primitives_;
    std::vector<std::array<double, 3>> centres_;
    /// Exponents p_k = alpha + beta of the kept primitive pairs.
    std::vector<double> exponents_;
    /// Radii r_k = sqrt(T0(n_k + delta) / p_k) of the kept primitive pairs.
    std::vector<double> radii_;
    /// Classical sphere of a kept pair: centre C_PQ (A for one-centre pairs) and radius R_PQ.
    std::vector<std::array<double, 4>> spheres_;
    /// Kept index -> first Hermite component (per density) of its primitive pairs; slabs in walk order
    /// (walk_offsets).
    std::vector<size_t> hermite_offset_;
    size_t hermite_size_;
    /// Kept index -> atom of a one-centre pair, -1 for a two-centre pair.
    std::vector<int> centre_atom_;
    std::vector<CentreGroup> groups_;

    /// Tree node: pairs tree_pairs_[first_pair, last_pair), children nodes_[first_child, + nchild).
    struct TreeNode {
        std::array<double, 3> C;
        double rho, lambda;
        size_t first_pair, last_pair;
        int first_child, nchild, parent, level;
        int lfar;  ///< highest order of its far items (-1: none)
        int lreq;  ///< order its moments are needed to (-1: none): max(lfar, lreq of the parent)
    };
    std::vector<TreeNode> nodes_;
    std::vector<double> node_B_;              ///< B_m(N) at node_B_[N (nmax_ + 1) + m]
    std::vector<double> node_A0_;             ///< A_0(N)
    std::vector<size_t> tree_pairs_;          ///< kept indices of the two-centre pairs, node by node
    std::vector<int> leaves_;
    std::vector<int> roots_;
    /// Nodes with lreq >= 0 whose parent is absent or has lreq < 0: every node with lreq >= 0 is in the subtree
    /// of exactly one of them.
    std::vector<int> tops_;
    /// Far items of block b: far_[far_offset_[b] .. far_offset_[b + 1]) = (node, L); the same items by node:
    /// far_by_node_[far_node_offset_[N] ..] = (block, L).
    std::vector<size_t> far_offset_, far_node_offset_;
    std::vector<std::pair<std::uint32_t, std::uint32_t>> far_, far_by_node_;
    /// Active blocks of leaf i (items (leaf, block)): leaf_ranges_[leaf_offset_[i] ..] = [first, last) blocks.
    std::vector<size_t> leaf_offset_;
    std::vector<std::pair<std::uint32_t, std::uint32_t>> leaf_ranges_;
    /// Stored moments (and locals) of a pass: node N at moment_offset_[N] (per density), (lfar + 1)^2 packed
    /// reals for a node with far items, none otherwise.
    std::vector<size_t> moment_offset_;
    /// Deal cost of each unit (leaves, then one-centre groups) and the thread shares for share_threads_ threads.
    std::vector<double> unit_cost_;
    std::vector<std::vector<size_t>> share_;
    int share_threads_;

    size_t nshellpair_;
    size_t nprimpair_;
    double dropped_;
    size_t visited_;
    double construction_seconds_;

    void pure_tables();
    void sort_sites(const SharedMatrix& sites);
    void screen();
    void classify();
    void build_tree();
    void build_items();
    size_t block_sites(size_t b) const;
    /// Smallest far order L of node N for site block b with far cost kFarCost (L + 1)^2 below cost_limit;
    /// -1 when (N, b) is not far or no such order exists.
    int far_order(int N, size_t b, double cost_limit = std::numeric_limits<double>::infinity()) const;
    /// Xc[c1 c2][k] = sum_ab C_P[a][c1] X_k[a][b] C_Q[b][c2] of the gathered blocks of shell pair (P, Q).
    void to_cartesian(int P, int Q, const double* Xg, size_t stride, size_t m, double* tmp, double* Xc) const;
    /// V_k[a][b] = sum_c1c2 C_P[a][c1] Vc[c1 c2][k] C_Q[b][c2] of shell pair (P, Q) into blocks of stride `stride`.
    void to_pure(int P, int Q, const double* Vc, size_t m, double* tmp, double* Vg, size_t stride) const;
    /// Hermite densities of every kept primitive pair and one-centre prefixes (potentials).
    void hermite_densities(const std::vector<SharedMatrix>& X, std::vector<double>& D2,
                           std::vector<std::vector<double>>& DG) const;
    /// Kept pair n is classical for site block b: |C_PQ - c_b| - rho_b >= R_PQ.
    bool classical(size_t n, size_t b) const;
    /// Kept primitive pairs of pair n whose sphere of radius r_k about P_k meets the sphere of site block b.
    size_t boys_primitives(size_t n, size_t b) const;
    /// Thread shares of the units for the current thread count (share_ when it was dealt for it).
    UnitDeal unit_deal() const;
    /// Slab offsets of the kept pairs in walk order: the units of share_ thread by thread, the pairs of a leaf in
    /// tree order, those of a one-centre group by radius; slab of pair n = kept primitives x count(n_k + raise).
    /// two_centre: one-centre pairs get no slab (offset max). Returns the total size.
    size_t walk_offsets(int raise, bool two_centre, std::vector<size_t>& offset) const;
    /// The units of one thread over the site blocks b = start .. nb - 1, then 0 .. start - 1: per unit of its
    /// shares pair(n, 0) for a classical two-centre pair, pair(n, T0(n_k + delta)) for a near pair (two- or
    /// one-centre), centre(g, j) for the one-centre multipole of the first j pairs of group g; begin(b, first, last)
    /// before the first active unit of block b, end(b, first, last) after its last one (neither for an idle block).
    template <typename Begin, typename Pair, typename Centre, typename End>
    void walk_units(UnitDeal& deal, int thread, int team, size_t start, Begin begin, Pair pair, Centre centre,
                    End end) const;
    /// Near and classical levels, block by block over the units (leaves, one-centre groups).
    void unit_potentials(size_t m, const std::vector<double>& D2, const std::vector<std::vector<double>>& DG,
                         double** phi) const;
    void unit_matrices(const SharedMatrix& Q, std::vector<double>& w2, std::vector<std::vector<double>>& G) const;
    /// Near, classical and one-centre levels of the derivatives: atoms into Ga (per thread, T x natom x 3),
    /// sites into the result, the Hermite potentials of order n_k + 1 of the charge sets C into wd at the
    /// offsets `offset`. With dterm X = {D, P_1 .. P_T}, C = [W_1 .. W_T, q], else X = {P_1 .. P_T}, C = [q].
    void unit_derivatives(size_t md, const SharedMatrix& C, bool dterm, const std::vector<double>& D2,
                          const std::vector<std::vector<double>>& DG,
                          const std::vector<size_t>& offset, std::vector<double>& wd,
                          std::vector<std::vector<double>>& Ga, SitePotentialDerivatives& result) const;
    /// Stored moments of the nodes with far items (P2M at the leaves, M2M in post-order), pairing-weighted
    /// (M_l0, 2 Re M_lm, -2 Im M_lm).
    std::vector<double> far_moments(size_t m, const std::vector<double>& D2) const;
    /// Moments of node N to order lreq (its subtree in post-order); stores the far part into M, pairing-weighted.
    std::vector<double> node_moments(int N, size_t m, const std::vector<double>& D2, std::vector<double>& M) const;
    /// The far items block by block (blocks with no far item skipped), a block owned by one thread. Per block:
    /// out (kSiteBlock x width, row s at out[s width]) is zeroed; per far item (N, L) eval(N, L, count, r, work, out)
    /// accumulates into out with r[a kSiteBlock + s] = r_s - C_N the offsets of the block sites (the last site
    /// repeated past count) and work a per-thread array of `scratch` doubles; then scatter(first, count, out) with
    /// first the sorted index of the block's first site and count its number of sites.
    template <typename Eval, typename Scatter>
    void far_blocks(size_t width, size_t scratch, Eval eval, Scatter scatter) const;
    /// Far level of potentials: phi_s -= <M_N, I(r_s - C_N)> over the far items.
    void far_potentials(size_t m, const std::vector<double>& M, double** phi) const;
    /// Far level of site derivatives: grad_s -= <M_N, grad I(r_s - C_N)> of the densities, combined per target
    /// with the charge sets C (layout of unit_derivatives).
    void far_site_derivatives(size_t m, const std::vector<double>& M, const SharedMatrix& C, bool dterm,
                              SitePotentialDerivatives& result) const;
    /// W per node from the far items of the charge sets Q, L2L in pre-order, L2P into w at the offsets
    /// `offset` with Hermite order n_k + raise.
    void far_locals(const SharedMatrix& Q, std::vector<double>& w, const std::vector<size_t>& offset,
                    int raise) const;
    void node_locals(int N, size_t m, std::vector<double>& W, const std::vector<double>& Wfar,
                     std::vector<double>& w, const std::vector<size_t>& offset, int raise) const;
    /// V -= sum_k sum_tuv H w over every kept pair (w2, for one-centre pairs plus the group sums G).
    void contract_matrices(size_t m, const std::vector<double>& w2, const std::vector<std::vector<double>>& G,
                           std::vector<SharedMatrix>& V) const;
    /// Atoms -= sum_k sum_tuv G (X w) over the kept two-centre pairs (layout of unit_derivatives).
    void contract_derivatives(const std::vector<SharedMatrix>& X, bool dterm, const std::vector<double>& wd,
                              const std::vector<size_t>& offset, std::vector<std::vector<double>>& Ga) const;
};

}  // namespace psi
