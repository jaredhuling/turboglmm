#ifndef TURBOGLMM_COX_H
#define TURBOGLMM_COX_H
// Cox models with normal random effects for one grouping factor and an unspecified baseline hazard.
//
// The baseline hazard has one jump for each event time and stratum, or d jumps for d tied events with Efron's treatment. With the log jumps
// alpha and the random effects b = L u, u ~ N(0, I), the contribution of a row with weight w is
//     w [ delta {alpha(t) + eta} - exp(eta) H ],   H = sum over the jumps k of c_k exp(alpha_k),
// where c_k is 1 if the row is at risk at jump k and has no event at this time, `share` if it has its event at this time, and 0 otherwise.
// The strata do not interact, because the exposure H is a difference of cumulative sums within a stratum.
//
// The parameters are xi = (beta, elements of L) and alpha. The rows are sorted by group.
#include <RcppEigen.h>
#include <cmath>
#include <vector>
#include "parallel.h"

namespace fgmm {

struct CoxData {
    typedef Eigen::Map<Eigen::MatrixXd> MM; typedef Eigen::Map<Eigen::VectorXd> MV; typedef Eigen::Map<Eigen::VectorXi> MI;
    const MM X, Z; const MV offset, wt; const MI event, to, from; // to, from: numbers of event times up to the end and the start of the row
    const MI group;            // first row of each group, and the number of rows
    const MI jump;             // first jump of each event time, and the number of jumps
    const MV share, count;     // exposure of the tied events to a jump, weight of the events that belong to it
    Index n() const { return X.rows(); }
    Index groups() const { return group.size() - 1; }
    Index jumps() const { return share.size(); }
    // Sum over the jumps of c[r, k] x[k] for each row r.
    Eigen::VectorXd exposure(const Eigen::VectorXd& x) const {
        const Index nt = jump.size() - 1; Eigen::VectorXd full(nt + 1), part(nt), out(n()); double c = 0; full[0] = 0;
        for (Index t = 0; t < nt; ++t) { double p = 0; for (int k = jump[t]; k < jump[t + 1]; ++k) { c += x[k]; p += share[k] * x[k]; } full[t + 1] = c; part[t] = p; }
        for (Index r = 0; r < n(); ++r) out[r] = (event[r] ? full[to[r] - 1] + part[to[r] - 1] : full[to[r]]) - full[from[r]];
        return out;
    }
    // Sum over the rows of c[r, k] v[r] for each jump k.
    template <class V> Eigen::VectorXd risk(const V& v) const {
        const Index nt = jump.size() - 1; Eigen::VectorXd full = Eigen::VectorXd::Zero(nt + 1), part = Eigen::VectorXd::Zero(nt), out(jumps());
        for (Index r = 0; r < n(); ++r) { const double a = v[r]; if (event[r]) { full[to[r] - 1] += a; part[to[r] - 1] += a; } else full[to[r]] += a; full[from[r]] -= a; }
        double s = 0; for (Index t = nt - 1; t >= 0; --t) { s += full[t + 1]; for (int k = jump[t]; k < jump[t + 1]; ++k) out[k] = s + share[k] * part[t]; }
        return out;
    }
};

struct CoxDerivatives {
    Eigen::VectorXd g_xi, g_alpha, d_alpha; // scores, and the expected number of events at each jump
    Eigen::MatrixXd I_xi, I_alpha_xi;       // blocks of the information
};

class CoxModel {
public:
    const CoxData d; const Eigen::MatrixXd nodes; const Eigen::VectorXd log_weights; // r x Q nodes of the Gauss-Hermite rule
    const Eigen::MatrixXi el;    // row and column of each free element of L
    const int threads;
    Eigen::MatrixXd modes, L, E, W; std::vector<Eigen::MatrixXd> U; // E: exp(eta) at each node; W: weights of the nodes given the data; U: nodes on the scale of u
    Eigen::VectorXd H, lambda, ll, m;                               // m: conditional means of exp(eta)

    CoxModel(const CoxData& d_, const Eigen::MatrixXd& nodes_, const Eigen::VectorXd& lw, const Eigen::MatrixXi& el_, int threads_)
        : d(d_), nodes(nodes_), log_weights(lw), el(el_), threads(threads_), modes(Eigen::MatrixXd::Zero(d_.Z.cols(), d_.groups())) {}
    Index p() const { return d.X.cols(); }
    Index q() const { return el.rows(); }

    double evaluate(const Eigen::VectorXd& beta, const Eigen::VectorXd& theta, const Eigen::VectorXd& alpha) {
        const Index r = d.Z.cols(), G = d.groups(), Q = log_weights.size();
        L = Eigen::MatrixXd::Zero(r, r); for (Index k = 0; k < q(); ++k) L(el(k, 0), el(k, 1)) = theta[k];
        lambda = alpha.array().exp(); H = d.exposure(lambda);
        Eigen::VectorXd eta = d.offset; if (p()) eta += d.X * beta;
        const Eigen::MatrixXd ZL = d.Z * L; E.resize(d.n(), Q); W.resize(G, Q); ll.resize(G); m.resize(d.n()); U.assign(G, Eigen::MatrixXd());
        parallel_chunks(G, std::max<Index>(1, (G + 63) / 64), threads, [&](Index a, Index b, int) { for (Index i = a; i < b; ++i) group(i, ZL, eta); });
        double value = ll.sum() + d.count.dot(alpha);
        for (Index j = 0; j < d.n(); ++j) if (d.event[j]) value += d.wt[j] * eta[j];
        return value;
    }

    // Scores and information at the last evaluation. The formulas are those of Louis (1982): the conditional expectation of the complete-data
    // information minus the conditional covariance of the complete-data score.
    void derivatives(CoxDerivatives& D) {
        const Index P = p() + q(), n = d.n(), Q = log_weights.size(), G = d.groups(); Eigen::MatrixXd Y = Eigen::MatrixXd::Zero(n, P);
        const Eigen::VectorXd sums = parallel_sum(G, 1, P + P * P, threads, [&](Index lo, Index hi, int, double* acc) {
            Eigen::Map<Eigen::VectorXd> gs(acc, P); Eigen::Map<Eigen::MatrixXd> Is(acc + P, P, P); Eigen::MatrixXd g(P, Q), T;
            for (Index i = lo; i < hi; ++i) {
                const Index a = d.group[i], k = d.group[i + 1] - a; T.resize(k, P); if (p()) T.leftCols(p()) = d.X.middleRows(a, k);
                const auto w = d.wt.segment(a, k).array(); const Eigen::ArrayXd wh = w * H.segment(a, k).array(), de = w * d.event.segment(a, k).cast<double>().array();
                for (Index s = 0; s < Q; ++s) {
                    for (Index c = 0; c < q(); ++c) T.col(p() + c) = d.Z.col(el(c, 0)).segment(a, k) * U[i](el(c, 1), s);
                    const Eigen::VectorXd mu = E.col(s).segment(a, k).array() * wh; g.col(s) = T.transpose() * (de - mu.array()).matrix();
                    Is.noalias() += W(i, s) * (T.transpose() * mu.asDiagonal() * T);
                }
                const Eigen::VectorXd mean = g * W.row(i).transpose(); gs += mean; g.colwise() -= mean; Is.noalias() -= g * W.row(i).asDiagonal() * g.transpose();
                for (Index s = 0; s < Q; ++s) {
                    const Eigen::VectorXd we = W(i, s) * (E.col(s).segment(a, k).array() * w); Y.middleRows(a, k).noalias() += we * g.col(s).transpose();
                    for (Index c = 0; c < q(); ++c) Y.col(p() + c).segment(a, k).array() += we.array() * d.Z.col(el(c, 0)).segment(a, k).array() * U[i](el(c, 1), s);
                }
                const Eigen::ArrayXd wm = w * m.segment(a, k).array(); for (Index c = 0; c < p(); ++c) Y.col(c).segment(a, k).array() += wm * d.X.col(c).segment(a, k).array();
            }
        });
        D.g_xi = sums.head(P); D.I_xi = Eigen::Map<const Eigen::MatrixXd>(sums.data() + P, P, P);
        D.d_alpha = lambda.cwiseProduct(d.risk(d.wt.cwiseProduct(m))); D.g_alpha = d.count - D.d_alpha; D.I_alpha_xi.resize(d.jumps(), P);
        for (Index c = 0; c < P; ++c) D.I_alpha_xi.col(c) = lambda.cwiseProduct(d.risk(Y.col(c)));
    }

    // Product of the information for alpha with a vector.
    Eigen::VectorXd I_alpha(const Eigen::VectorXd& v, const Eigen::VectorXd& d_alpha) const {
        const Eigen::VectorXd x = d.exposure(lambda.cwiseProduct(v)); Eigen::VectorXd y(d.n()); const Index G = d.groups();
        parallel_chunks(G, std::max<Index>(1, (G + 63) / 64), threads, [&](Index lo, Index hi, int) {
            for (Index i = lo; i < hi; ++i) {
                const Index a = d.group[i], k = d.group[i + 1] - a; const auto w = d.wt.segment(a, k).array(); const auto Ei = E.middleRows(a, k);
                Eigen::VectorXd t = Ei.transpose() * (w * x.segment(a, k).array()).matrix(); t.array() -= W.row(i).dot(t);
                y.segment(a, k) = w * (Ei * W.row(i).transpose().cwiseProduct(t)).array();
            }
        });
        return d_alpha.cwiseProduct(v) - lambda.cwiseProduct(d.risk(y));
    }
    // Solves I_alpha x = b by conjugate gradients. The preconditioner is the diagonal matrix of the event counts, from which I_alpha
    // differs at the maximum by a matrix whose rank is at most the number of groups times that of the nodes.
    bool solve(const Eigen::VectorXd& d_alpha, const Eigen::VectorXd& b, Eigen::VectorXd& x, int& products) const {
        x = b.cwiseQuotient(d.count); const double b0 = b.dot(x); if (!(b0 > 0)) { x.setZero(); return b0 == 0; }
        Eigen::VectorXd r = b - I_alpha(x, d_alpha), z = r.cwiseQuotient(d.count), s = z; double rz = r.dot(z); ++products;
        for (int it = 0; it < 2000; ++it) {
            if (rz <= 1e-20 * b0) return true;
            const Eigen::VectorXd As = I_alpha(s, d_alpha); ++products; const double c = s.dot(As); if (!(c > 0)) return false;
            x += rz / c * s; r -= rz / c * As; z = r.cwiseQuotient(d.count); const double next = r.dot(z); s = z + next / rz * s; rz = next;
        }
        return rz <= 1e-12 * b0;
    }

private:
    // Adaptive quadrature for one group: the nodes are placed at the mode of the conditional density of u and scaled by its curvature.
    void group(Index i, const Eigen::MatrixXd& ZL, const Eigen::VectorXd& eta) {
        const Index a = d.group[i], k = d.group[i + 1] - a, r = ZL.cols(), Q = log_weights.size(); const Eigen::MatrixXd A = ZL.middleRows(a, k); Eigen::VectorXd u = modes.col(i);
        const Eigen::ArrayXd w = d.wt.segment(a, k), he = w * eta.segment(a, k).array().exp() * H.segment(a, k).array(); const Eigen::VectorXd de = (w * d.event.segment(a, k).cast<double>().array()).matrix();
        const Eigen::VectorXd Ade = A.transpose() * de; auto f = [&](const Eigen::VectorXd& v) { return Ade.dot(v) - (he * (A * v).array().exp()).sum() - 0.5 * v.squaredNorm(); };
        double fu = f(u); if (!std::isfinite(fu)) { u.setZero(); fu = f(u); }
        Eigen::LLT<Eigen::MatrixXd> ch; auto factor = [&](const Eigen::ArrayXd& mu) { Eigen::MatrixXd M = A.transpose() * mu.matrix().asDiagonal() * A; M.diagonal().array() += 1; ch.compute(M); };
        for (int it = 0; it < 100; ++it) {
            const Eigen::ArrayXd mu = he * (A * u).array().exp(); const Eigen::VectorXd g = Ade - A.transpose() * mu.matrix() - u; factor(mu);
            const Eigen::VectorXd s = ch.solve(g); const double dec = g.dot(s); if (!(dec >= 1e-16)) break;
            double h = 1, fn; for (;;) { fn = f(u + h * s); if (fn >= fu || h < 1e-8) break; h /= 2; }
            u += h * s; const bool done = fn - fu < 1e-14 * (1 + std::fabs(fu)) && dec < 1e-10; fu = fn; if (done) break;
        }
        factor(he * (A * u).array().exp()); modes.col(i) = u;
        Eigen::MatrixXd V = ch.matrixU().solve(nodes); V.colwise() += u; const Eigen::MatrixXd e = A * V; Eigen::VectorXd l(Q); double ld = 0; for (Index c = 0; c < r; ++c) ld += std::log(ch.matrixLLT()(c, c));
        for (Index s = 0; s < Q; ++s) l[s] = de.dot(e.col(s)) - (he * e.col(s).array().exp()).sum() - 0.5 * V.col(s).squaredNorm() + log_weights[s] + 0.5 * nodes.col(s).squaredNorm();
        const double mx = l.maxCoeff(); Eigen::VectorXd v = (l.array() - mx).exp(); const double sum = v.sum(); ll[i] = mx + std::log(sum) - ld; v /= sum; W.row(i) = v.transpose();
        E.middleRows(a, k) = (e.colwise() + eta.segment(a, k)).array().exp().matrix(); m.segment(a, k) = E.middleRows(a, k) * v; U[i] = V;
    }
};

} // namespace fgmm
#endif
