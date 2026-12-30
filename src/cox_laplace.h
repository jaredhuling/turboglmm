#ifndef TURBOGLMM_COX_LAPLACE_H
#define TURBOGLMM_COX_LAPLACE_H
// Cox models with any number of grouping factors: Laplace approximation of the partial likelihood integrated over the random effects.
//
// For a predictor eta, the likelihood has its maximum over the jumps at lambda_k = d_k / R_k with R_k = sum_r c_rk e_r, e_r = w_r exp(eta_r), which gives
//     l(eta) = sum over the events of w eta - sum_k d_k log R_k .
// The negative Hessian of l in eta is J = diag(mu) - sum_k d_k p_k p_k', p_kr = c_rk e_r / R_k, mu = sum_k d_k p_k. The predictor is offset + A x, where
// x = (beta, u), A = (X, T), T = Z L, and u ~ N(0, I). The information for the log jumps at the maximum is diag(d), so that integrating over them as well adds only a
// constant. With K = A'JA + diag(0, I), the two criteria are
//     restricted: l - |u|^2/2 - log|K|/2       at the maximum over (beta, u),
//     marginal:   l - |u|^2/2 - log|K_uu|/2    at the maximum over u for given beta.
#include "cox.h"

namespace fgmm {

struct CoxTerm { Eigen::MatrixXd Z, L, ZL; Eigen::VectorXi lev; Eigen::MatrixXi el; Eigen::VectorXi par; Index k, m, at, slot; }; // at: first column in x; slot: first position among the nonzero elements of a row of A; par: position in theta of each element of L

class CoxLaplace {
public:
    typedef Eigen::MatrixXd M; typedef Eigen::VectorXd V;
    const CoxData d; std::vector<CoxTerm> terms; Index p, P, S, nt; V wd; M Tslot; // P: columns of A; S: nonzero elements of a row
    V x, eta, e, R, dR, mu, resid; double value = 0; M K, Kinv, Vk; double logdet = 0; bool ok = false; int factorizations = 0;
    const int threads; double ridge = 0; // coefficient of a quadratic penalty for beta, positive only if an estimate would be infinite
    CoxLaplace(const CoxData& d_, std::vector<CoxTerm> t, int threads_) : d(d_), terms(std::move(t)), p(d_.X.cols()), threads(threads_) {
        P = p; S = p; nt = 0; for (CoxTerm& a : terms) { a.at = P; a.slot = S; P += a.k * a.m; S += a.k; for (Index j = 0; j < a.par.size(); ++j) nt = std::max<Index>(nt, a.par[j] + 1); }
        wd = d.wt.cwiseProduct(d.event.cast<double>()); x = V::Zero(P);
    }
    void set(const V& theta) { for (CoxTerm& a : terms) { a.L = M::Zero(a.k, a.k); for (Index j = 0; j < a.el.rows(); ++j) a.L(a.el(j, 0), a.el(j, 1)) = theta[a.par[j]]; a.ZL = a.Z * a.L; } }
    V times(const V& z) const { V out = d.offset; if (p) out += d.X * z.head(p); add(z, out); return out; }
    void add(const V& z, V& out) const { for (const CoxTerm& a : terms) for (Index b = 0; b < a.k; ++b) for (Index r = 0; r < d.n(); ++r) out[r] += a.ZL(r, b) * z[a.at + a.lev[r] * a.k + b]; }
    V linear(const V& z) const { V out = V::Zero(d.n()); if (p) out = d.X * z.head(p); add(z, out); return out; }
    V transposed(const V& v) const { V out = V::Zero(P); if (p) out.head(p) = d.X.transpose() * v; for (const CoxTerm& a : terms) for (Index b = 0; b < a.k; ++b) for (Index r = 0; r < d.n(); ++r) out[a.at + a.lev[r] * a.k + b] += a.ZL(r, b) * v[r]; return out; }
    double at(const V& z, V& eta1, V& e1, V& R1) const { eta1 = times(z); e1 = d.wt.array() * eta1.array().exp(); R1 = d.risk(e1); return wd.dot(eta1) - d.count.dot(R1.array().log().matrix()) - 0.5 * z.tail(P - p).squaredNorm() - 0.5 * ridge * z.head(p).squaredNorm(); }
    void state() { dR = d.count.cwiseQuotient(R); mu = e.cwiseProduct(d.exposure(dR)); resid = wd - mu; }
    V gradient() const { V g = transposed(resid); g.tail(P - p) -= x.tail(P - p); g.head(p) -= ridge * x.head(p); return g; }
    V J(const V& w) const { const V s = d.risk(V(e.cwiseProduct(w))).cwiseQuotient(R); return mu.cwiseProduct(w) - e.cwiseProduct(d.exposure(dR.cwiseProduct(s))); }

    // K at the current x, for the columns from `first` on, and Vk with the columns A'p_k.
    void information(Index first) {
        const Index n = d.n(), nK = d.jumps(), T = d.jump.size() - 1; Vk.resize(P, nK); K = M::Zero(P, P); if (p) { K.topLeftCorner(p, p).noalias() = d.X.transpose() * mu.asDiagonal() * d.X; for (Index j = 0; j < p; ++j) Vk.row(j) = d.risk(V(e.cwiseProduct(d.X.col(j)))).transpose(); }
        for (const CoxTerm& a : terms) {
            const Index c = a.k * a.m; if (p) for (Index b = 0; b < a.k; ++b) for (Index r = 0; r < n; ++r) K.row(a.at + a.lev[r] * a.k + b).head(p) += (mu[r] * a.ZL(r, b)) * d.X.row(r);
            M full = M::Zero(c, T + 1), part = M::Zero(c, T);
            for (Index r = 0; r < n; ++r) { const Index i = a.lev[r] * a.k; const V z = e[r] * a.ZL.row(r).transpose(); if (d.event[r]) { full.col(d.to[r] - 1).segment(i, a.k) += z; part.col(d.to[r] - 1).segment(i, a.k) += z; } else full.col(d.to[r]).segment(i, a.k) += z; full.col(d.from[r]).segment(i, a.k) -= z; }
            V s = V::Zero(c); for (Index t = T - 1; t >= 0; --t) { s += full.col(t + 1); for (int k = d.jump[t]; k < d.jump[t + 1]; ++k) Vk.col(k).segment(a.at, c) = s + d.share[k] * part.col(t); }
            for (const CoxTerm& f : terms) if (f.at <= a.at) {
                if (a.m == 1 && f.m == 1) K.block(a.at, f.at, a.k, f.k).noalias() += a.ZL.transpose() * M(mu.asDiagonal() * f.ZL);
                else for (Index b = 0; b < a.k; ++b) for (Index g = 0; g < f.k; ++g) for (Index r = 0; r < n; ++r) K(a.at + a.lev[r] * a.k + b, f.at + f.lev[r] * f.k + g) += mu[r] * a.ZL(r, b) * f.ZL(r, g);
            }
        }
        Vk = (Vk * R.cwiseInverse().asDiagonal()).eval(); const Index c = P - first, step = 96; const M W = (Vk.bottomRows(c) * d.count.cwiseSqrt().asDiagonal()).transpose();
        if (P > p) K.diagonal().tail(P - p).array() += 1;
        if (p && ridge != 0) K.diagonal().head(p).array() += ridge;
        ++factorizations;
        parallel_chunks((c + step - 1) / step, 1, threads, [&](Index lo, Index hi, int) { for (Index i = lo; i < hi; ++i) { const Index a = i * step, k = std::min(step, c - a); K.block(first + a, first + a, c - a, k).noalias() -= W.rightCols(c - a).transpose() * W.middleCols(a, k); } }); // the lower triangle, by blocks of columns
    }
    // Maximum over the elements of x from `first` on (0: coefficients and random effects, p: random effects). The problem is concave. A factorization is used for several steps while they converge quickly.
    bool mode(Index first, int maxit = 100) {
        ok = false; V eta1, e1, R1; value = at(x, eta, e, R); if (!std::isfinite(value)) { x.tail(P - first).setZero(); value = at(x, eta, e, R); if (!std::isfinite(value)) return false; }
        const Index c = P - first; Eigen::LLT<M> f; double last = INFINITY; bool fresh = false; state();
        // The initial Cox fit omits the random effects and may have no fixed effects either.
        // Its partial likelihood is already evaluated and there is no matrix to factor.
        if (!P) { Kinv.resize(0, 0); Vk.resize(0, d.jumps()); logdet = 0; ok = true; return true; }
        for (int it = 0; it < maxit; ++it) {
            const V g = gradient().tail(c); if (it == 0) { information(first); f.compute(K.bottomRightCorner(c, c)); if (f.info() != Eigen::Success) return false; fresh = true; }
            V s = f.solve(g); double dec = g.dot(s);
            if (!(dec < 1e-20) && !fresh && dec > 0.05 * last) { information(first); f.compute(K.bottomRightCorner(c, c)); if (f.info() != Eigen::Success) return false; fresh = true; s = f.solve(g); dec = g.dot(s); }
            if (dec < 1e-18 || (dec < 1e-13 && dec > 0.2 * last)) { if (!fresh) { information(first); f.compute(K.bottomRightCorner(c, c)); if (f.info() != Eigen::Success) return false; } ok = true; break; }
            double h = 1, v; V z = x; for (;;) { z.tail(c) = x.tail(c) + h * s; v = at(z, eta1, e1, R1); if ((std::isfinite(v) && v >= value - 1e-12 * (1 + std::fabs(value))) || h < 1e-10) break; h /= 2; }
            if (h < 1e-10) { if (dec < 1e-9 && fresh) { ok = true; break; } if (fresh) return false; last = 0; continue; }
            x = z; value = v; eta = eta1; e = e1; R = R1; last = dec; fresh = false; state();
        }
        if (!ok) return false;
        Kinv.resize(c, c);
        parallel_chunks(c, 64, threads, [&](Index a, Index b, int) { M I = M::Zero(c, b - a); for (Index j = a; j < b; ++j) I(j, j - a) = 1; Kinv.middleCols(a, b - a) = f.solve(I); });
        logdet = 2 * f.matrixLLT().diagonal().array().log().sum();
        return std::isfinite(logdet);
    }
    // Derivatives of the criterion at the mode with respect to theta and, for the marginal criterion, beta. `slope` contains the derivatives of the mode.
    void derivatives(Index first, V& g_theta, V& g_beta, M& slope) {
        const Index n = d.n(), c = P - first, T = d.jump.size() - 1; M full(c, T + 1), part(c, T); full.col(0).setZero();
        const M Vc = Vk.bottomRows(c); M Y(c, Vc.cols()); parallel_chunks(Vc.cols(), 128, threads, [&](Index a, Index b, int) { Y.middleCols(a, b - a).noalias() = Kinv * Vc.middleCols(a, b - a); }); V run = V::Zero(c); for (Index t = 0; t < T; ++t) { part.col(t).setZero(); for (int k = d.jump[t]; k < d.jump[t + 1]; ++k) { run += dR[k] * Y.col(k); part.col(t) += (d.share[k] * dR[k]) * Y.col(k); } full.col(t + 1) = run; }
        const V vy = (Vk.bottomRows(c).cwiseProduct(Y)).colwise().sum().transpose(); M AK(n, S), CU(n, S); V h(n), ac(n); AK.setZero(); CU.setZero();
        // For the nonzero elements j of row a_r: (K^-1 a_r)_j, by pairs of terms, and sum_k c_rk d_k / R_k (K^-1 A'p_k)_j.
        struct Part { const M* Z; const Eigen::VectorXi* lev; Index k, at, slot; Index start(Index r) const { return at + (lev ? Index((*lev)[r]) * k : 0); } }; std::vector<Part> parts;
        const M X0 = first ? M() : M(d.X); if (!first && p) parts.push_back({&X0, nullptr, p, 0, 0}); for (const CoxTerm& a : terms) parts.push_back({&a.ZL, a.m == 1 ? nullptr : &a.lev, a.k, a.at - first, a.slot});
        for (const Part& a : parts) for (const Part& f : parts) {
            if (!a.lev && !f.lev) { AK.middleCols(a.slot, a.k).noalias() += *f.Z * Kinv.block(f.at, a.at, f.k, a.k); continue; }
            for (Index r = 0; r < n; ++r) { const Index sa = a.start(r), sf = f.start(r); for (Index i = 0; i < a.k; ++i) { double v = 0; const double* q = &Kinv(sf, sa + i); for (Index j = 0; j < f.k; ++j) v += q[j] * (*f.Z)(r, j); AK(r, a.slot + i) += v; } }
        }
        h.setZero(); ac.setZero();
        for (const Part& a : parts) for (Index i = 0; i < a.k; ++i) for (Index r = 0; r < n; ++r) { const Index c0 = a.start(r) + i, o = d.to[r]; const double u = (d.event[r] ? full(c0, o - 1) + part(c0, o - 1) : full(c0, o)) - full(c0, d.from[r]), v = (*a.Z)(r, i); CU(r, a.slot + i) = u; ac[r] += u * v; h[r] += AK(r, a.slot + i) * v; }
        const V hb = d.risk(V(e.cwiseProduct(h))).cwiseQuotient(R); const V g3 = mu.cwiseProduct(h) - e.cwiseProduct(d.exposure(dR.cwiseProduct(hb)) + 2 * ac - 2 * d.exposure(dR.cwiseProduct(vy))); // derivative of log|K| in eta for fixed A
        const V back = Kinv * transposed(g3).tail(c); g_theta.resize(nt); g_theta.setZero(); slope.setZero(c, nt + (first ? p : 0));
        for (int k = 0; k < nt; ++k) { // several elements of L have the same parameter if the covariance matrix between the levels is known
            V de = V::Zero(n), rhs = V::Zero(P); double tr = 0;
            for (const CoxTerm& a : terms) for (Index j = 0; j < a.el.rows(); ++j) if (a.par[j] == k) {
                const Index i = a.el(j, 0), b = a.el(j, 1);
                for (Index r = 0; r < n; ++r) { const Index l = a.at + a.lev[r] * a.k + b; de[r] += a.Z(r, i) * x[l]; rhs[l] += a.Z(r, i) * resid[r]; tr += a.Z(r, i) * (mu[r] * AK(r, a.slot + b) - e[r] * CU(r, a.slot + b)); }
            }
            rhs -= transposed(J(de)); slope.col(k) = Kinv * rhs.tail(c); g_theta[k] = resid.dot(de) - 0.5 * (2 * tr + g3.dot(de) + back.dot(rhs.tail(c)));
        }
        g_beta.resize(first ? p : 0); if (first) for (Index j = 0; j < p; ++j) { const V xj = d.X.col(j), rhs = -transposed(J(xj)).tail(c); slope.col(nt + j) = Kinv * rhs; g_beta[j] = resid.dot(xj) - ridge * x[j] - 0.5 * (g3.dot(xj) + back.dot(rhs)); }
    }
};

// Derivatives with respect to xi = (beta, theta) after a call of derivatives(p, ...): the information for beta at given theta, and those of log R, which are the negative
// derivatives of the log jumps, when the random effects follow their mode.
inline void profile_blocks(const CoxLaplace& F, const Eigen::MatrixXd& slope, Eigen::MatrixXd& S, Eigen::MatrixXd& B) {
    const Index p = F.p, nt = F.nt, n = F.d.n(); Eigen::MatrixXd D(n, p + nt); Eigen::VectorXd z = Eigen::VectorXd::Zero(F.P);
    for (Index j = 0; j < p; ++j) { z.tail(F.P - p) = slope.col(nt + j); D.col(j) = F.d.X.col(j) + F.linear(z); }
    for (Index j = 0; j < nt; ++j) { z.tail(F.P - p) = slope.col(j); D.col(p + j) = F.linear(z); }
    for (const CoxTerm& a : F.terms) for (Index j = 0; j < a.el.rows(); ++j) for (Index r = 0; r < n; ++r) D(r, p + a.par[j]) += a.Z(r, a.el(j, 0)) * F.x[a.at + a.lev[r] * a.k + a.el(j, 1)];
    B.resize(F.d.jumps(), p + nt); for (Index j = 0; j < p + nt; ++j) B.col(j) = F.d.risk(Eigen::VectorXd(F.e.cwiseProduct(D.col(j)))).cwiseQuotient(F.R);
    S.resize(p, p); for (Index j = 0; j < p; ++j) S.col(j) = F.d.X.transpose() * F.J(D.col(j)); S = (0.5 * (S + S.transpose())).eval(); S.diagonal().array() += F.ridge;
}

// For given log jumps alpha, the Laplace approximation of the integral over u is l(alpha) - log|K0|/2 with K0 = T'diag(mu)T + I. This is the derivative of the second term with respect to alpha
// at the current values, where h = diag(T K0^{-1} T') and the mode changes by -K0^{-1} T'(c_k lambda_k e). One step of Newton's method with it moves the jumps from their values for the mode of u to
// those for the integral over u.
inline Eigen::VectorXd jump_gradient(const CoxLaplace& F) {
    const Index n = F.d.n(), q = F.P - F.p; if (!q) return Eigen::VectorXd::Zero(F.d.jumps()); Eigen::MatrixXd K0 = Eigen::MatrixXd::Identity(q, q); const auto col = [&](const CoxTerm& a, Index r, Index b) { return a.at - F.p + a.lev[r] * a.k + b; };
    for (const CoxTerm& a : F.terms) for (const CoxTerm& f : F.terms) for (Index b = 0; b < a.k; ++b) for (Index g = 0; g < f.k; ++g) for (Index r = 0; r < n; ++r) K0(col(a, r, b), col(f, r, g)) += F.mu[r] * a.ZL(r, b) * f.ZL(r, g);
    const Eigen::MatrixXd I0 = K0.llt().solve(Eigen::MatrixXd::Identity(q, q)); Eigen::VectorXd h = Eigen::VectorXd::Zero(n), z = Eigen::VectorXd::Zero(F.P);
    for (const CoxTerm& a : F.terms) for (const CoxTerm& f : F.terms) for (Index b = 0; b < a.k; ++b) for (Index g = 0; g < f.k; ++g) for (Index r = 0; r < n; ++r) h[r] += a.ZL(r, b) * I0(col(a, r, b), col(f, r, g)) * f.ZL(r, g);
    z.tail(q) = I0 * F.transposed(h.cwiseProduct(F.mu)).tail(q); return -0.5 * F.dR.cwiseProduct(F.d.risk(Eigen::VectorXd(F.e.cwiseProduct(h - F.linear(z)))));
}

} // namespace fgmm
#endif
