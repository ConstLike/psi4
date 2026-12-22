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

#ifndef REKS_TRAH_H
#define REKS_TRAH_H

#include "reks_cpreks.h"
#include "reks_reel.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/vector.h"

#include <functional>
#include <memory>
#include <vector>

namespace psi {
namespace reks {

/// One evaluated point (orbitals with relaxed FONs) for TrahSolver::on_point; the references are valid for that
/// call only.
struct TrahPointContext {
    int iteration;
    double E_SA;
    /// C = C_relaxed turn, nmo x nmo: C the orbitals of the point, C_relaxed those left by the FON relaxation.
    /// Orthogonal inside the core and inside the virtual block, where it diagonalizes F_reks; 1 on the active orbitals.
    const SharedMatrix& turn;
    /// source[p]: the column of the stepped orbitals that the FON relaxation left in column p.
    const std::vector<int>& source;
    bool pattern_changed;            ///< a root sign pattern changed in the FON relaxation
    const studio::Reel& reel;        ///< fon_state read
    const SharedMatrix& Ca;
    const SharedVector& eps;
    const SharedMatrix& F_reks;      ///< AO coupling Fock of the point
    const studio::SameRoleFrame& frame;  ///< the same pairs at every point of a run; Phi = 0 at the point
    std::function<std::unique_ptr<cpreks::SaJacobian>()> build_operator;
};

/// Trust-region second-order solver for the stationary points of Et(C) = min_x E_SA(C, x), the SA-REKS energy with
/// relaxed FONs x, over the orbital rotations C exp(K(s)).
///
/// Step at an accepted point, gt and Ht of cpreks::SaJacobian, in an orthonormal space V (k vectors), W = Ht V:
///   V^T W = U diag(w) U^T,   X = V U,   b = X^T gt,
///   held     |b_i| <= tol / sqrt(k):  y_i = 0
///   kept     w_i < 0, b_i (x_i . s) < 0 for the last accepted step s, and
///            { (x_i . s)^2 > |s|^2 / 2,  2 d_i sgn(x_i . s) > |w_i| |x_i . s| }  or  |F^T x_i|^2 > 1/2,
///            d_i = x_i . u - (Ht x_i) . s,   u = gt - gt_old + 1/2 [s, Gam_old],   F the modes kept at the point before
///   uphill   w_i < 0, not kept
///   y_i = -sg_i b_i / (|w_i| + mu),   sg_i = -1 uphill, +1 otherwise,   mu >= 0 the smallest with |y| <= h.
/// The sign of the curvature decides, so at mu = 0 the step is the Newton step whatever the index of the solution.
/// V grows from gt by residuals of the shifted equations, preconditioned with the signed diagonal of Ht, until
/// |res| <= eta |gt|, eta = min(0.5, 0.9 (|gt| / |gt_old|)^2) and not below 0.5 tol / |gt|. V is never reduced: the
/// signs of the w_i need all of it.
///
/// Acceptance of the next point: m_i = b_i y_i + w_i y_i^2 / 2,  q = |dE - sum m_i| / sum |m_i| < 1 with the energy
/// difference dE, or with dE = 1/2 (gt_old + gt_new) . s when the first fails (the Fock matrix of a seminumerical
/// exchange is not the exact derivative of its energy). h follows q.
///
/// With a studio::SameRoleFrame the rotations f follow the others, o, along Phi = 0, and the equations are gt_o = 0:
///   V in o,   t = (1 + Z) V c the rotation of the orbitals,   W = At (1 + Z) V,   At of cpreks::AEffEngine,
///   V^T W = S + N, symmetric and antisymmetric part,   S = U diag(w) U^T,   b = X^T gt_o,   u = gt_o - gt_o,old,
///   [ diag(sg_i (|w_i| + mu)) + U^T N U ] y = -b  over the modes not held,
///   m = gt . t + t . At t / 2,   q = |dE - m| / (sum |m_i| + |m - sum m_i|),
/// the second test with dE = 1/2 (gt_old + gt_new) . t. |gt| stands for |gt_o|, s for the part of t in o.
///
/// Reference: Conn, A. R.; Gould, N. I. M.; Toint, P. L. Trust-Region Methods; SIAM: Philadelphia, 2000.
class TrahSolver {
   public:
    explicit TrahSolver(double d_conv) : d_conv_(d_conv) {}

    /// Density threshold: a point is stationary at |gt|_F <= tol = nmo d_conv.
    void set_threshold(double d_conv) { d_conv_ = d_conv; }
    double tolerance(int nmo) const { return nmo * d_conv_; }
    /// The next point is accepted without a test, with the first radius and no memory of the points before.
    void restart();

    /// Takes the point that followed the last step(); true when it is accepted. An accepted point with a step
    /// between it and the last one holds its operator until step().
    bool on_point(const TrahPointContext& ctx);
    /// Core and active rows of K(s), K(t) with a frame, for the step from the accepted point; null when |gt| <= tol,
    /// where the point is evaluated again. Frees the operator.
    SharedMatrix step(int iteration);
    /// Frees the operator without a step.
    void release_operator() { op_.reset(); }

    /// True when the last point was rejected.
    bool rejected() const { return rejected_; }
    /// True when |gt| <= tol at the accepted point.
    bool stationary() const { return gn_ <= tol_; }
    /// True when a rejection left no radius above sqrt(eps): no further step is possible from the accepted point.
    bool exhausted() const { return exhausted_; }

    /// Accepted point: orbitals, eps, FONs with root signs; its AO coupling Fock; |gt|_F.
    const studio::OrbitalPoint& point() const { return point_; }
    const SharedMatrix& F_reks() const { return F_reks_; }
    double gradient_norm() const { return gn_; }

    int n_points() const { return n_points_; }
    int n_rejected() const { return n_rejected_; }
    int n_products() const { return n_products_; }

   private:
    using Columns = std::vector<std::vector<double>>;

    /// Predicted energy change of the last step (sum m_i or m); denominator of q; |s|; true when mu > 0.
    struct Model {
        double sum = 0.0;
        double size = 0.0;
        double step = 0.0;
        bool bounded = false;
    };
    /// Step equations solved in the space V.
    struct Solution {
        std::vector<double> c;     ///< step in V: s = V c
        std::vector<double> res;   ///< residual of the shifted equations without its held part
        double res_norm = 0.0;
        double mu = 0.0;
        bool all_held = true;
        Columns kept;              ///< kept modes in V
        Model model;
        int n_negative = 0, n_uphill = 0, n_held = 0;
    };

    /// q of the energy change dE; 0 when the predicted change is below the rounding of the energy.
    double model_error(double dE) const;
    /// h from q of an accepted point.
    void update_radius(double q);
    /// Rejects the last point: h = |s| / 4.
    void reject();
    /// Stores the point with its operator and empties V; s, u and the kept modes of the last step are carried to its
    /// rotation space unless its columns or root signs are not those of the step (relabelled).
    void accept(const TrahPointContext& ctx, std::unique_ptr<cpreks::SaJacobian> op, bool relabelled);

    Solution solve() const;
    /// Grows V until the inner residual is met.
    Solution grow();
    /// t = (1 + Z) s.
    std::vector<double> with_frame(std::vector<double> s) const;
    /// Column of W for the column v of V: Ht v, At (1 + Z) v with a frame.
    std::vector<double> product(const std::vector<double>& v) const;
    /// Appends t, orthonormalized to V, with its product; false when nothing of it is left.
    bool add(std::vector<double> t);

    double d_conv_;
    double tol_ = 0.0;
    double h_ = kFirstRadius;
    double eta_ = kLargestEta;
    bool first_ = true;
    bool rejected_ = false;
    bool exhausted_ = false;

    /// Accepted point.
    studio::OrbitalPoint point_;
    SharedMatrix F_reks_;
    double E_ = 0.0;
    double gn_ = 0.0;
    cpreks::RotationSpace space_;
    std::vector<double> gt_;
    SharedMatrix Gam_;               ///< antisymmetric matrix of the orbital gradient at fixed FONs
    std::vector<double> diag_;
    std::vector<int> f_;             ///< positions in space_ of the frame rotations
    Columns Z_;                      ///< Z row of each of f_ over space_, zero at f_
    Columns V_, W_, T_;              ///< T = V^T W, by rows; V zero at f_
    std::vector<double> Vg_;         ///< V^T gt
    std::vector<double> Vs_, Vu_, Ws_;  ///< V^T s, V^T u, W^T s of s_old_, u_old_; empty without them
    Columns VF_;                     ///< V^T f for each f of F_old_
    std::unique_ptr<cpreks::SaJacobian> op_;

    /// Step t from the accepted point and the modes kept in it, over space_.
    std::vector<double> step_;
    Columns kept_;
    Model model_;

    /// Memory of the step that led to the accepted point, over space_: s, u and F; s empty: none.
    std::vector<double> s_old_, u_old_;
    Columns F_old_;

    int n_points_ = 0;
    int n_rejected_ = 0;
    int n_products_ = 0;

    static constexpr double kFirstRadius = 0.4;
    static constexpr double kLargestEta = 0.5;
};

}  // namespace reks
}  // namespace psi

#endif  // REKS_TRAH_H
