#ifndef TURBOGLMM_OPTIMIZER_H
#define TURBOGLMM_OPTIMIZER_H
// Quasi-Newton (BFGS) minimization with a weak Wolfe line search. The objective
// may return infinity where it is undefined; the step is then shortened.
#include "apple_products.h"
#include <cmath>
#include <functional>
#include <limits>

namespace fgmm {

inline double kInfOpt() { return std::numeric_limits<double>::infinity(); }

struct BfgsResult {
    Eigen::VectorXd x, g; Eigen::MatrixXd H; // H approximates the inverse Hessian
    double f = 0, decrement = 0; int iter = 0; bool ok = false;
};
typedef std::function<double(const Eigen::VectorXd&, Eigen::VectorXd*)> Objective;

// Stops when g' H g / 2, the predicted remaining decrease, is below tol twice in
// a row or no further decrease is possible. maxstep bounds the change of each
// coordinate in one iteration.
inline BfgsResult bfgs(const Objective& fn, Eigen::VectorXd x, Eigen::MatrixXd H, const Eigen::VectorXd& maxstep,
                       double tol, int maxit, const std::function<void(int, double, const Eigen::VectorXd&)>& report) {
    const Eigen::Index n = x.size();
    BfgsResult R; R.x = x; R.H = H; R.g.setZero(n);
    Eigen::VectorXd g(n), gn(n), xn;
    double f = fn(x, &g);
    R.f = f; R.g = g;
    if (!std::isfinite(f) || !g.allFinite()) return R;
    if (n == 0) { R.ok = true; return R; }
    const Eigen::MatrixXd H0 = H;
    int small = 0; bool fresh = true;
    for (int it = 0; it < maxit; ++it) {
        Eigen::VectorXd d = -(H * g);
        double slope = g.dot(d);
        if (!(slope < 0) || !std::isfinite(slope)) { H = H0; d = -(H * g); slope = g.dot(d); fresh = true; }
        R.decrement = -0.5 * slope;
        if (R.decrement < tol) { if (++small >= 2 || R.decrement < 0.01 * tol) { R.ok = true; break; } } else small = 0;
        double scale = 1;
        for (Eigen::Index i = 0; i < n; ++i) if (std::fabs(d[i]) > maxstep[i]) scale = std::min(scale, maxstep[i] / std::fabs(d[i]));
        d *= scale; slope *= scale;
        double lo = 0, hi = kInfOpt(), t = 1, fn1 = 0; bool found = false;
        double best_t = 0, best_f = f; Eigen::VectorXd best_g = g;
        for (int ls = 0; ls < 30; ++ls) {
            xn = x + t * d;
            fn1 = fn(xn, &gn);
            const bool finite = std::isfinite(fn1) && gn.allFinite();
            if (!finite) { hi = t; t = lo + 0.2 * (hi - lo); continue; }
            if (fn1 < best_f) { best_f = fn1; best_t = t; best_g = gn; }
            if (fn1 > f + 1e-4 * t * slope + 1e-12 * (1 + std::fabs(f))) {
                hi = t;
                // minimizer of the quadratic through f, slope and fn1, kept inside (lo, hi)
                double q = lo == 0 ? -slope * t * t / (2 * (fn1 - f - slope * t)) : 0.5 * (lo + hi);
                if (!(q > lo + 0.1 * (hi - lo))) q = lo + 0.1 * (hi - lo);
                if (q > lo + 0.6 * (hi - lo)) q = lo + 0.6 * (hi - lo);
                t = q;
            } else if (gn.dot(d) < 0.9 * slope) {
                lo = t;
                t = std::isfinite(hi) ? 0.5 * (lo + hi) : (ls < 6 ? 2 * t : t);
                if (!std::isfinite(hi) && ls >= 6) { found = true; break; }
            } else { found = true; break; }
        }
        if (!found) {
            if (best_t == 0) {
                if (fresh) { R.ok = R.decrement < 1e-6; break; }
                H = H0; fresh = true; continue;
            }
            fn1 = best_f; gn = best_g; xn = x + best_t * d;
        }
        const Eigen::VectorXd sv = xn - x, y = gn - g;
        const double sy = sv.dot(y);
        if (sy > 1e-10 * sv.norm() * y.norm()) {
            const Eigen::VectorXd Hy = H * y; const double yHy = y.dot(Hy);
            H += ((sy + yHy) / (sy * sy)) * sv * sv.transpose() - (Hy * sv.transpose() + sv * Hy.transpose()) / sy;
            fresh = false;
        }
        x = xn; f = fn1; g = gn;
        R.x = x; R.f = f; R.g = g; R.H = H; R.iter = it + 1;
        if (report) report(it + 1, f, x);
    }
    R.H = H;
    return R;
}

} // namespace fgmm
#endif
