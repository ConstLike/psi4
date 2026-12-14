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

#include "reks_trah.h"

#include "reks_math.h"
#include "reks_report_level.h"
#include "reks_stage.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/libqt/qt.h"
#include "psi4/psi4-dec.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <utility>

namespace psi {
namespace reks {

using report::reports;

namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();
const double kSqrtEps = std::sqrt(kEps);

double dot(const std::vector<double>& a, const std::vector<double>& b) {
    return C_DDOT(a.size(), a.data(), 1, b.data(), 1);
}

double norm(const std::vector<double>& a) { return std::sqrt(dot(a, a)); }

void axpy(double c, const std::vector<double>& x, std::vector<double>& y) {
    C_DAXPY(x.size(), c, x.data(), 1, y.data(), 1);
}

// y += sum_j c_j M_j.
void add_combination(const std::vector<std::vector<double>>& M, const std::vector<double>& c, std::vector<double>& y) {
    for (size_t j = 0; j < M.size(); ++j) axpy(c[j], M[j], y);
}

// sum_j c_j M_j.
std::vector<double> combine(const std::vector<std::vector<double>>& M, const std::vector<double>& c) {
    std::vector<double> out(M.front().size(), 0.0);
    add_combination(M, c, out);
    return out;
}

// M_j . x for every column j.
std::vector<double> project(const std::vector<std::vector<double>>& M, const std::vector<double>& x) {
    std::vector<double> out(M.size());
    for (size_t j = 0; j < M.size(); ++j) out[j] = dot(M[j], x);
    return out;
}

// t <- t / |t|, t <- t - V V^T t twice, t <- t / |t|; false for t = 0 or a remainder below sqrt(eps).
bool orthonormalize(const std::vector<std::vector<double>>& V, std::vector<double>& t) {
    const double length = norm(t);
    if (length == 0.0) return false;
    C_DSCAL(t.size(), 1.0 / length, t.data(), 1);
    for (int pass = 0; pass < 2; ++pass)
        for (const std::vector<double>& v : V) axpy(-dot(v, t), v, t);
    const double left = norm(t);
    if (left < kSqrtEps) return false;
    C_DSCAL(t.size(), 1.0 / left, t.data(), 1);
    return true;
}

// Antisymmetric matrix v over the pairs of `from`, read over the pairs of `to`: out_pq = v_(map p)(map q); a pair
// absent in `from` reads 0.
std::vector<double> carry(const cpreks::RotationSpace& from, const std::vector<double>& v,
                          const cpreks::RotationSpace& to, const std::vector<int>& map) {
    const int nmo = static_cast<int>(map.size());
    std::vector<double> out(to.pairs.size(), 0.0);
    for (size_t t = 0; t < out.size(); ++t) {
        const int p = map[to.pairs[t].first];
        const int q = map[to.pairs[t].second];
        const int r = from.at(std::min(p, q), std::max(p, q), nmo);
        if (r >= 0) out[t] = p < q ? v[r] : -v[r];
    }
    return out;
}

std::vector<int> identity(int n) {
    std::vector<int> map(n);
    for (int p = 0; p < n; ++p) map[p] = p;
    return map;
}

// Positions in the space of the rotations fixed by the frame; a pair absent in the space is left out.
std::vector<int> frame_positions(const cpreks::RotationSpace& space, const studio::SameRoleFrame& frame, int nmo) {
    std::vector<int> f;
    for (const auto& [i, j] : frame.pairs)
        if (const int t = space.at(i, j, nmo); t >= 0) f.push_back(t);
    return f;
}

// v with zeros at the positions f.
std::vector<double> without(std::vector<double> v, const std::vector<int>& f) {
    for (int t : f) v[t] = 0.0;
    return v;
}

// Smallest mu >= 0 with |y(mu)| <= h, by bisection on [0, hi], |y(hi)| <= h.
template <class Coefficients>
double level_shift(const Coefficients& y, double h, double hi) {
    auto length = [&](double mu) { return norm(y(mu)); };
    if (length(0.0) <= h) return 0.0;
    double lo = 0.0;
    while (hi - lo > 4.0 * kEps * hi) {
        const double mid = 0.5 * (lo + hi);
        (length(mid) > h ? lo : hi) = mid;
    }
    return hi;
}

}  // namespace

void TrahSolver::restart() {
    first_ = true;
    rejected_ = false;
    exhausted_ = false;
    h_ = kFirstRadius;
    op_.reset();
}

double TrahSolver::model_error(double dE) const {
    if (model_.size <= 100.0 * kEps * std::abs(E_)) return 0.0;
    return std::abs(dE - model_.sum) / model_.size;
}

void TrahSolver::update_radius(double q) {
    if (model_.size <= 100.0 * kEps * std::abs(E_)) return;
    if (q > 0.75)
        h_ = 0.25 * model_.step;
    else if (q < 0.25 && model_.bounded)
        h_ *= 2.0;
}

void TrahSolver::reject() {
    rejected_ = true;
    ++n_rejected_;
    h_ = 0.25 * model_.step;
    exhausted_ = h_ < kSqrtEps;
}

bool TrahSolver::on_point(const TrahPointContext& ctx) {
    ++n_points_;
    tol_ = tolerance(static_cast<int>(ctx.source.size()));
    rejected_ = false;
    const std::vector<int> same = identity(static_cast<int>(ctx.source.size()));
    const bool relabelled = ctx.source != same;
    const double dE = first_ ? 0.0 : ctx.E_SA - E_;
    std::unique_ptr<cpreks::SaJacobian> op;
    double q = 0.0;

    if (!first_) {
        if (ctx.pattern_changed) {
            // Another FON objective: accepted where the model holds or the energy falls; h is kept.
            q = model_error(dE);
            if (!(q < 1.0) && !(dE < 0.0)) reject();
        } else if (model_.step == 0.0 && !relabelled) {
            // The accepted point evaluated again.
            E_ = ctx.E_SA;
            return true;
        } else {
            q = model_error(dE);
            if (!(q < 1.0)) {
                op = ctx.build_operator();
                const std::vector<int> f = frame_positions(op->space(), ctx.frame, static_cast<int>(same.size()));
                if (norm(without(op->gradient(), f)) > tol_) {
                    // gt of the new point in the columns of the step.
                    std::vector<int> column(same.size());
                    for (size_t p = 0; p < same.size(); ++p) column[ctx.source[p]] = static_cast<int>(p);
                    const std::vector<double> g_new = carry(op->space(), op->gradient(), space_, column);
                    q = model_error(0.5 * (dot(gt_, step_) + dot(g_new, step_)));
                    if (!(q < 1.0)) reject();
                }
            }
            if (!rejected_) update_radius(q);
        }
    }
    if (!rejected_) {
        if (!op) op = ctx.build_operator();
        accept(ctx, std::move(op), relabelled || ctx.pattern_changed);
    }
    if (reports(4))
        outfile->Printf("  [TRAH] iter=%d E_SA=%.10f dE=%+.3e |gt|=%.5e q=%.3e h=%.3e %s\n", ctx.iteration, ctx.E_SA,
                        dE, gn_, q, h_, rejected_ ? "rejected" : "accepted");
    if (!f_.empty() && reports(4)) {
        double g2 = 0.0, z2 = 0.0;
        for (int t : f_) g2 += gt_[t] * gt_[t];
        for (const std::vector<double>& z : Z_) z2 += dot(z, z);
        outfile->Printf("  [TRAH] iter=%d same-role rotations of the accepted point: |gt_f|=%.5e |Z|=%.3e\n",
                        ctx.iteration, std::sqrt(g2), std::sqrt(z2));
    }
    return !rejected_;
}

void TrahSolver::accept(const TrahPointContext& ctx, std::unique_ptr<cpreks::SaJacobian> op, bool relabelled) {
    const std::vector<double>& gt = op->gradient();
    const cpreks::RotationSpace& space = op->space();
    const int nmo = static_cast<int>(ctx.source.size());
    f_ = frame_positions(space, ctx.frame, nmo);
    const double gn = norm(without(gt, f_));

    // Columns or root signs other than those of the step: its vectors have no meaning at this point.
    s_old_.clear();
    u_old_.clear();
    F_old_.clear();
    if (!first_ && !relabelled) {
        // u = gt - gt_old + 1/2 [s, Gam_old]; no commutator with a frame, whose W is the Jacobian of gt.
        const std::vector<int> same = identity(nmo);
        u_old_ = gt;
        axpy(-1.0, carry(space_, gt_, space, same), u_old_);
        if (f_.empty())
            cpreks::add_commutator(space, 0.5, cpreks::rotation_rows(space_, step_, Gam_->rowdim(), nmo), Gam_,
                                   u_old_);
        s_old_ = without(carry(space_, step_, space, same), f_);
        for (const std::vector<double>& f : kept_) F_old_.push_back(carry(space_, f, space, same));
    }
    eta_ = first_ ? kLargestEta : std::min(kLargestEta, 0.9 * (gn / gn_) * (gn / gn_));

    point_.capture(*ctx.Ca, *ctx.eps, ctx.reel);
    F_reks_ = ctx.F_reks->clone();
    E_ = ctx.E_SA;
    gn_ = gn;
    space_ = space;
    gt_ = gt;
    Gam_ = op->gradient_matrix();
    diag_ = op->engine().signed_diagonal();
    Z_.clear();
    for (size_t r = 0; r < ctx.frame.pairs.size(); ++r) {
        const auto& [i, j] = ctx.frame.pairs[r];
        if (space.at(i, j, nmo) < 0) continue;
        double** Zp = ctx.frame.Z[r]->pointer(0);
        std::vector<double> z(space.pairs.size());
        for (size_t t = 0; t < z.size(); ++t) z[t] = Zp[space.pairs[t].first][space.pairs[t].second];
        Z_.push_back(without(std::move(z), f_));
    }
    V_.clear();
    W_.clear();
    T_.clear();
    Vg_.clear();
    Vs_.clear();
    Vu_.clear();
    Ws_.clear();
    VF_.assign(F_old_.size(), {});
    op_ = std::move(op);
    first_ = false;
}

SharedMatrix TrahSolver::step(int iteration) {
    if (stationary()) {
        step_.assign(gt_.size(), 0.0);
        kept_.clear();
        model_ = Model();
        op_.reset();
        return nullptr;
    }
    const int products = n_products_;
    const Solution sol = op_ ? grow() : solve();
    op_.reset();

    step_ = with_frame(combine(V_, sol.c));
    kept_.clear();
    for (const std::vector<double>& c : sol.kept) kept_.push_back(combine(V_, c));
    model_ = sol.model;
    if (!f_.empty()) {
        // m = gt . t + t . At t / 2,  At t = W c.
        const double m = dot(gt_, step_) + 0.5 * dot(step_, combine(W_, sol.c));
        model_.size += std::abs(m - model_.sum);
        model_.sum = m;
    }
    if (reports(4))
        outfile->Printf("  [TRAH] iter=%d step: h=%.3e |s|=%.3e mu=%.3e products=%d space=%d |res|/|gt|=%.2e modes: "
                        "negative=%d uphill=%d held=%d kept=%d\n",
                        iteration, h_, model_.step, sol.mu, n_products_ - products, static_cast<int>(V_.size()),
                        sol.res_norm / gn_, sol.n_negative, sol.n_uphill, sol.n_held,
                        static_cast<int>(sol.kept.size()));
    return cpreks::rotation_rows(space_, step_, Gam_->rowdim(), Gam_->coldim());
}

// Trust-radius step in span(V): T = V^T W = U diag(w) U^T (symmetrized), b = U^T (V^T gt), modes with |b_i| below
// tol/sqrt(k) held. Step c = V U y(mu), y(mu) = -[diag(sg_i (|w_i| + mu)) + N]^-1 b, sg_i = -1 for an uphill
// negative mode, +1 otherwise; mu is the smallest shift >= 0 with |y| <= h. Model m = sum_i (b_i y_i + w_i y_i^2 / 2).
TrahSolver::Solution TrahSolver::solve() const {
    const int k = static_cast<int>(V_.size());
    std::vector<double> T(static_cast<size_t>(k) * k);
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < k; ++j) T[static_cast<size_t>(i) * k + j] = 0.5 * (T_[i][j] + T_[j][i]);
    std::vector<double> w, U;
    lapack_diagonalize(T.data(), k, w, U);
    // U^T a for a vector a of components in V.
    auto to_modes = [&](const std::vector<double>& a) {
        std::vector<double> out(k, 0.0);
        C_DGEMV('T', k, k, 1.0, U.data(), k, const_cast<double*>(a.data()), 1, 0.0, out.data(), 1);
        return out;
    };
    auto mode = [&](int i) {
        std::vector<double> c(k);
        C_DCOPY(k, &U[i], k, c.data(), 1);
        return c;
    };

    Solution sol;
    const std::vector<double> b0 = to_modes(Vg_);
    std::vector<double> b = b0;
    const double hold = tol_ / std::sqrt(static_cast<double>(k));
    std::vector<int> held;
    for (int i = 0; i < k; ++i)
        if (std::abs(b[i]) <= hold) {
            held.push_back(i);
            b[i] = 0.0;
        }
    sol.n_held = static_cast<int>(held.size());
    sol.all_held = sol.n_held == k;

    // Kept modes: downhill in the last step through an inflection, or kept at the point before.
    std::vector<char> kept(k, 0);
    if (!s_old_.empty()) {
        const std::vector<double> xs = to_modes(Vs_);
        const std::vector<double> xu = to_modes(Vu_);
        const std::vector<double> xHs = to_modes(Ws_);
        std::vector<double> in_F(k, 0.0);
        for (const std::vector<double>& Vf : VF_) {
            const std::vector<double> xf = to_modes(Vf);
            for (int i = 0; i < k; ++i) in_F[i] += xf[i] * xf[i];
        }
        const double s2 = dot(s_old_, s_old_);
        for (int i = 0; i < k; ++i) {
            if (!(w[i] < 0.0 && b[i] * xs[i] < 0.0)) continue;
            const double d = xs[i] < 0.0 ? xHs[i] - xu[i] : xu[i] - xHs[i];
            const bool crossed = xs[i] * xs[i] > 0.5 * s2 && 2.0 * d > std::abs(w[i] * xs[i]);
            kept[i] = crossed || in_F[i] > 0.5;
        }
    }

    auto shifted = [&](int i, double mu) {
        const double d = std::max(std::abs(w[i]) + mu, kEps);
        return w[i] < 0.0 && !kept[i] ? -d : d;
    };
    // With a frame N = U^T (V^T W - W^T V) U / 2 over the modes not held.
    std::vector<double> N;
    if (!f_.empty()) {
        std::vector<double> A(T.size()), AU(T.size());
        for (int i = 0; i < k; ++i)
            for (int j = 0; j < k; ++j) A[static_cast<size_t>(i) * k + j] = 0.5 * (T_[i][j] - T_[j][i]);
        N.resize(T.size());
        C_DGEMM('N', 'N', k, k, k, 1.0, A.data(), k, U.data(), k, 0.0, AU.data(), k);
        C_DGEMM('T', 'N', k, k, k, 1.0, U.data(), k, AU.data(), k, 0.0, N.data(), k);
        for (int i : held)
            for (int j = 0; j < k; ++j) N[static_cast<size_t>(i) * k + j] = N[static_cast<size_t>(j) * k + i] = 0.0;
    }
    // y(mu) = -[diag(sg (|w| + mu)) + N]^-1 b.
    auto coefficients = [&](double mu) {
        std::vector<double> y(k);
        if (N.empty()) {
            for (int i = 0; i < k; ++i) y[i] = -b[i] / shifted(i, mu);
            return y;
        }
        // Column-major matrix: the transpose of the row-major N is -N.
        std::vector<double> M(N.size());
        for (size_t t = 0; t < N.size(); ++t) M[t] = -N[t];
        for (int i = 0; i < k; ++i) {
            M[static_cast<size_t>(i) * k + i] += shifted(i, mu);
            y[i] = -b[i];
        }
        std::vector<int> ipiv(k);
        const int info = C_DGESV(k, 1, M.data(), k, ipiv.data(), y.data(), k);
        if (info != 0)
            throw PSIEXCEPTION("REKS TRAH: singular step equations (C_DGESV info = " + std::to_string(info) + ").");
        return y;
    };
    // |y| <= |b| / (min_i |shifted_i| - |N|).
    sol.mu = level_shift(coefficients, h_, norm(b) / h_ + norm(N));

    // y and the model over the modes; residual gt + W c + V U e of the shifted equations without the rows of
    // the frame, e_i = (sg_i (|w_i| + mu) - w_i) y_i, for a held mode e_i = -x_i . (gt + W c).
    const std::vector<double> y = coefficients(sol.mu);
    std::vector<double> e(k);
    for (int i = 0; i < k; ++i) {
        e[i] = (shifted(i, sol.mu) - w[i]) * y[i];
        const double m = b[i] * y[i] + 0.5 * w[i] * y[i] * y[i];
        sol.model.sum += m;
        sol.model.size += std::abs(m);
        sol.n_negative += w[i] < 0.0;
        sol.n_uphill += w[i] < 0.0 && !kept[i] && y[i] != 0.0;
        if (kept[i]) sol.kept.push_back(mode(i));
    }
    sol.model.step = norm(y);
    sol.model.bounded = sol.mu > 0.0;

    auto from_modes = [&](const std::vector<double>& a) {
        std::vector<double> out(k, 0.0);
        C_DGEMV('N', k, k, 1.0, U.data(), k, const_cast<double*>(a.data()), 1, 0.0, out.data(), 1);
        return out;
    };
    sol.c = from_modes(y);
    const std::vector<double> h = to_modes(project(T_, sol.c));
    for (int i : held) e[i] = -(b0[i] + h[i]);
    sol.res = gt_;
    add_combination(W_, sol.c, sol.res);
    add_combination(V_, from_modes(e), sol.res);
    sol.res = without(std::move(sol.res), f_);
    sol.res_norm = norm(sol.res);
    return sol;
}

// Davidson-type growth of V by preconditioned residuals, res = gt + W c, until |res| <= eta |gt|.
TrahSolver::Solution TrahSolver::grow() {
    const double eta = std::max(eta_, 0.5 * tol_ / gn_);
    const int n = static_cast<int>(gt_.size());
    Solution sol;
    sol.res = without(gt_, f_);
    sol.res_norm = gn_;
    // At most one product per dimension of the free rotation space.
    const int n_V = n - static_cast<int>(f_.size());
    for (int product = 0; product < n_V && (sol.all_held || sol.res_norm > eta * gn_); ++product) {
        if (2 * static_cast<std::int64_t>(n) > free_doubles()) collapse(sol);
        // t = -res / (d + sgn(d) (mu + |res| / h)): |t_i| <= h for every component.
        const double shift = sol.mu + sol.res_norm / h_;
        std::vector<double> t(n);
        for (int i = 0; i < n; ++i) t[i] = -sol.res[i] / (diag_[i] + (diag_[i] < 0.0 ? -shift : shift));
        const bool grown = add(std::move(t));
        sol = solve();
        if (!grown) break;
    }
    return sol;
}

std::vector<double> TrahSolver::with_frame(std::vector<double> s) const {
    for (size_t r = 0; r < f_.size(); ++r) s[f_[r]] = dot(Z_[r], s);
    return s;
}

std::vector<double> TrahSolver::product(const std::vector<double>& v) const {
    if (f_.empty()) return op_->apply(v);
    std::vector<SharedMatrix> B;
    return std::move(op_->engine().apply_block({with_frame(v)}, B).front());
}

bool TrahSolver::add(std::vector<double> t) {
    if (!orthonormalize(V_, t)) return false;

    std::vector<double> Ht = product(t);
    ++n_products_;
    const size_t k = V_.size();
    std::vector<double> row = project(W_, t);
    const std::vector<double> col = project(V_, Ht);
    for (size_t j = 0; j < k; ++j) T_[j].push_back(col[j]);
    row.push_back(dot(t, Ht));
    T_.push_back(std::move(row));
    Vg_.push_back(dot(t, gt_));
    if (!s_old_.empty()) {
        Vs_.push_back(dot(t, s_old_));
        Vu_.push_back(dot(t, u_old_));
        Ws_.push_back(dot(Ht, s_old_));
    }
    for (size_t m = 0; m < VF_.size(); ++m) VF_[m].push_back(dot(t, F_old_[m]));
    V_.push_back(std::move(t));
    W_.push_back(std::move(Ht));
    return true;
}

void TrahSolver::collapse(const Solution& sol) {
    const size_t k = V_.size();
    if (k <= sol.kept.size() + 2) return;
    Columns span = {sol.c};
    span.emplace_back(k, 0.0);
    span.back().back() = 1.0;
    span.insert(span.end(), sol.kept.begin(), sol.kept.end());
    Columns Q;
    for (std::vector<double>& c : span)
        if (orthonormalize(Q, c)) Q.push_back(c);
    auto rotated = [&](const Columns& M) {
        Columns out;
        for (const std::vector<double>& c : Q) out.push_back(combine(M, c));
        return out;
    };
    // One after the other: the old columns of V are freed before those of W are formed.
    V_ = rotated(V_);
    W_ = rotated(W_);
    Columns TQ, T;
    for (const std::vector<double>& c : Q) TQ.push_back(project(T_, c));
    for (const std::vector<double>& c : Q) T.push_back(project(TQ, c));
    T_ = std::move(T);
    Vg_ = project(Q, Vg_);
    if (!s_old_.empty()) {
        Vs_ = project(Q, Vs_);
        Vu_ = project(Q, Vu_);
        Ws_ = project(Q, Ws_);
    }
    for (std::vector<double>& Vf : VF_) Vf = project(Q, Vf);
}

}  // namespace reks
}  // namespace psi
