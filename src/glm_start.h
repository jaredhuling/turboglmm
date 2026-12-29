#ifndef TURBOGLMM_GLM_START_H
#define TURBOGLMM_GLM_START_H
// Coefficients of a generalized linear model without random effects by iteratively reweighted least squares, used as starting values. The
// algorithm is that of the fastglm package: the first update is computed from the usual starting means, an update with invalid means is
// halved toward the last valid coefficients, and later updates are also halved if they increase the deviance (Marschner 2011). If the valid
// values of the linear predictor are limited, rows that would leave them are held inside first (boundary_step.h). The means, their
// derivatives, and the deviance agree with the family objects of the stats package, including the limits of probabilities near 0 and 1.
#include "families.h"
#include "boundary_step.h"
#include <Rmath.h>

namespace fgmm {

struct GlmStart {
    typedef Eigen::MatrixXd Mat; typedef Eigen::VectorXd Vec; typedef Eigen::ArrayXd Arr; typedef Eigen::Map<const Mat> MapMat; typedef Eigen::Map<const Arr> MapArr;
    MapMat X; MapArr y, w, offset; int fam, link, threads; double lower, upper; // open interval of the valid linear predictors
    static constexpr double eps = 2.220446049250313e-16;
    static constexpr Index kRows = 512;

    // Mean, its derivative, and whether all means are valid, for linear predictors e.
    bool means(const Arr& e, Arr& m, Arr& g) const {
        if (!e.allFinite() || !(e.minCoeff() > lower) || !(e.maxCoeff() < upper)) return false;
        switch (link) {
        case IDENTITY: m = e; g.setOnes(e.size()); break;
        case LOG:      m = e.exp().max(eps); g = m; break;
        case SQRT:     m = e.square(); g = 2 * e; break;
        case INVERSE:  if ((e == 0).any()) return false; m = e.inverse(); g = -m.square(); break;
        case LOGIT:    { const Arr t = e.max(-30).min(30).exp(); m = t / (1 + t); g = (e.abs() > 30).select(Arr::Constant(e.size(), eps), m / (1 + t));
                         m = (e < -30).select(eps, (e > 30).select(1 - eps, m)); break; }
        case PROBIT:   { const double z = -R::qnorm(eps, 0, 1, 1, 0); m.resize(e.size()); for (Index i = 0; i < e.size(); ++i) m[i] = 0.5 * std::erfc(-std::min(std::max(e[i], -z), z) * M_SQRT1_2); g = ((-0.5 * e.square()).exp() * M_1_SQRT_2PI).max(eps); break; }
        case CLOGLOG:  { const Arr t = e.min(700).exp(); m.resize(e.size()); for (Index i = 0; i < e.size(); ++i) m[i] = std::max(std::min(-std::expm1(-t[i]), 1 - eps), eps); g = (t * (-t).exp()).max(eps); break; }
        case CAUCHIT:  { m.resize(e.size()); for (Index i = 0; i < e.size(); ++i) { const double v = cauchy_cdf(e[i]); m[i] = std::max(std::min(v, 1 - eps), eps); } g = ((1 + e.square()).inverse() * M_1_PI).max(eps); break; }
        default: return false;
        }
        return valid_means(m) && g.allFinite();
    }
    bool valid_means(const Arr& m) const { return m.allFinite() && (fam == GAUSSIAN || m.minCoeff() > 0) && (fam != BINOMIAL || m.maxCoeff() < 1); }
    double deviance(const Arr& yb, const Arr& wb, const Arr& m) const {
        switch (fam) {
        case GAUSSIAN: return (wb * (yb - m).square()).sum();
        case POISSON:  return 2 * (wb * ((yb > 0).select(yb * ((yb > 0).select(yb, 1.0) / m).log(), 0.0) - (yb - m))).sum();
        case GAMMA:    return 2 * (wb * ((yb - m) / m - (yb / m).log())).sum();
        default:       { // binomial, with the logarithm only of what is needed for outcomes of 0 and 1
            const Arr a = (yb > 0).select(yb / m, 1.0), b = (yb < 1).select((1 - yb) / (1 - m), 1.0);
            if (((yb == 0) || (yb == 1)).all()) return 2 * (wb * (a * b).log()).sum();
            return 2 * (wb * (yb * a.log() + (1 - yb) * b.log())).sum(); }
        }
    }

    struct State { Vec b; double d = 0; bool ok = false; Mat A; Vec r; bool weights = false; Vec eta; }; // A = X'WX and r = X'Wz at b, z without the offset

    // Deviance at s.b, or at the starting means given in `first`, and with `weights` also the crossproducts of the next update.
    void evaluate(State& s, bool weights, const Vec* first = nullptr) const {
        // The partial sums do not depend on the number of threads, and need at most about 1 GB.
        const Index n = X.rows(); const int p = int(X.cols()); const Index parts = std::max<Index>(1, std::min<Index>(64, 125000000 / (Index(p) * p))), size = std::max<Index>(4096, (n + parts - 1) / parts), nc = (n + size - 1) / size;
        std::vector<Mat> A(weights ? nc : 0); std::vector<Vec> r(weights ? nc : 0); std::vector<double> dev(nc, 0.0); std::atomic<bool> ok(true);
        parallel_tasks(nc, threads, [&](Index c, int) {
            if (weights) { A[c].setZero(p, p); r[c].setZero(p); }
            Arr e, m, g, W, z; Mat B;
            for (Index i = c * size, end = std::min(n, i + size); i < end && ok; i += kRows) {
                const Index k = std::min(kRows, end - i); const auto Xb = X.middleRows(i, k); const Arr yb = y.segment(i, k), wb = w.segment(i, k), ob = offset.segment(i, k);
                if (first) e = first->segment(i, k).array(); else e = (Xb * s.b).array() + ob;
                if (!means(e, m, g)) { ok = false; return; }
                const double d = deviance(yb, wb, m); if (!std::isfinite(d)) { ok = false; return; }
                dev[c] += d; if (!weights) continue;
                switch (fam) { case GAUSSIAN: W = wb * g.square(); break; case POISSON: W = wb * g.square() / m; break; case GAMMA: W = wb * (g / m).square(); break; default: W = wb * g.square() / (m * (1 - m)); }
                z = e - ob + (yb - m) / g; if (!W.allFinite() || !z.allFinite()) { ok = false; return; }
                B.noalias() = W.sqrt().matrix().asDiagonal() * Xb; A[c].template selfadjointView<Eigen::Lower>().rankUpdate(B.transpose()); r[c].noalias() += Xb.transpose() * (W * z).matrix();
            }
        });
        s.ok = ok; s.d = 0; for (double v : dev) s.d += v; if (!std::isfinite(s.d)) s.ok = false;
        s.weights = weights && s.ok; if (!s.weights) return;
        for (Index t = 1; t < nc; ++t) { A[0] += A[t]; r[0] += r[t]; }
        s.A = std::move(A[0]); s.r = std::move(r[0]);
    }
    // Weighted least squares step from s, or false.
    bool update(const State& s, Vec& b) const {
        const Eigen::LLT<Mat> llt(s.A); if (llt.info() != Eigen::Success) return false;
        b = llt.solve(s.r); return b.allFinite();
    }
    // Update from s that keeps the linear predictors between the limits, if b does not.
    void keep_inside(const State& s, Vec& b) const {
        const Index n = X.rows(); if (!std::isfinite(lower) && !std::isfinite(upper)) return;
        const Vec e = X * b + offset.matrix(); if (e.minCoeff() > lower && e.maxCoeff() < upper) return;
        const RowValidity valid = [&](const Vec& v, const std::vector<int>& rows) { for (int i : rows) if (!std::isfinite(v[i]) || !(v[i] > lower) || !(v[i] < upper)) return false; return true; };
        const BlockSource blocks = [&](const BlockFn& f, bool working) {
            for (Index i = 0; i < n; i += 4096) {
                const Index k = std::min<Index>(4096, n - i); const Vec o = offset.segment(i, k).matrix();
                if (!working) { f(i, X.middleRows(i, k), o, nullptr, nullptr); continue; }
                const Arr eb = (X.middleRows(i, k) * s.b).array() + o.array(); Arr m, g; means(eb, m, g);
                const Arr V = fam == GAUSSIAN ? Arr(Arr::Ones(k)) : fam == POISSON ? m : fam == GAMMA ? Arr(m.square()) : Arr(m * (1 - m));
                const Vec z = (eb - o.array() + (y.segment(i, k) - m) / g).matrix(), sw = (w.segment(i, k) / V).sqrt().matrix().cwiseProduct(g.abs().matrix());
                f(i, X.middleRows(i, k), o, &z, &sw);
            }
        };
        int held = 0; Vec b2 = b; if (boundary_step(blocks, int(X.cols()), s.b, b2, valid, held)) b = b2;
    }
    // eta: linear predictors of the starting means; constant: valid coefficients of a constant mean. An empty vector if no valid update is found.
    Vec fit(const Vec& eta, const Vec& constant, double tol, int maxit) const {
        State now, next; now.b = constant; evaluate(now, true, &eta); if (!now.weights) return Vec();
        bool check = false; Vec b;
        for (int i = 0; i < maxit; ++i) {
            if (!now.weights) evaluate(now, true);
            if (!now.weights || !update(now, b)) return i ? now.b : Vec();
            if (i) keep_inside(now, b);
            // squared length of the change in the linear predictor, with the working weights
            const Vec change = b - now.b; const double size = i ? change.dot(now.A.selfadjointView<Eigen::Lower>() * change) : std::numeric_limits<double>::infinity(); const bool small = size < tol * (0.1 + std::fabs(now.d));
            if (check && small) return now.b;
            const double limit = i ? now.d + 64 * eps * (1 + std::fabs(now.d)) : std::numeric_limits<double>::infinity();
            next.b = b; evaluate(next, !small); // after a small change, the crossproducts are rarely needed again
            for (int h = 0; h < maxit && !(next.ok && next.d <= limit); ++h) { next.b = 0.5 * (next.b + now.b); evaluate(next, false); }
            if (!(next.ok && next.d <= limit)) return i ? now.b : Vec();
            check = std::fabs(next.d - now.d) < tol * (0.1 + std::fabs(next.d)); if (check && small) return next.b; // a further change would be smaller still
            std::swap(now, next);
        }
        return now.b;
    }
};

} // namespace fgmm
#endif
