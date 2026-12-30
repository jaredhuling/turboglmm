#include "cox.h"
#include "cox_laplace.h"
#include "turboglmm_types.h"
using namespace Rcpp;
using namespace fgmm;

static CoxModel cox_model(const List& d, const List& rule) {
    const CoxData data{d["X"], d["Z"], d["offset"], d["wt"], d["event"], d["to"], d["from"], d["group"], d["jump"], d["share"], d["count"]};
    CoxModel M(data, as<Mat>(rule["nodes"]), as<Vec>(rule["log_weights"]), as<Eigen::MatrixXi>(d["elements"]), effective_threads());
    if (d.containsElementNamed("before") && !Rf_isNull(d["before"])) {
        const List b = d["before"]; const CoxData first{b["X"], b["Z"], b["offset"], b["wt"], b["event"], b["to"], b["from"], b["group"], d["jump"], d["share"], d["count"]};
        M.before = std::make_shared<CoxModel>(first, M.nodes, M.log_weights, M.el, M.threads);
    }
    return M;
}
// The information for xi = (beta, elements of L) after elimination of alpha, I_xi - B' I_alpha_xi with I_alpha B = I_alpha_xi, and the corresponding score.
static bool eliminate(const CoxModel& M, const CoxDerivatives& D, Mat& B, Vec& a0, Mat& S, Vec& g, int& products) {
    const Index P = D.g_xi.size(); B.resize(M.d.jumps(), P); if (!M.solve(D.d_alpha, D.g_alpha, a0, products)) return false;
    Vec x; for (Index c = 0; c < P; ++c) { if (!M.solve(D.d_alpha, D.I_alpha_xi.col(c), x, products)) return false; B.col(c) = x; }
    S = D.I_xi - D.I_alpha_xi.transpose() * B; S = (0.5 * (S + S.transpose())).eval(); g = D.g_xi - D.I_alpha_xi.transpose() * a0; return true;
}

// With late entry and random effects that act from time zero, the information can be indefinite away from the maximum. The first part of the log likelihood is concave in
// (beta, alpha), and the logarithm of the denominator is concave as well, so that it lies below its tangent. The first part minus this tangent is a lower bound of the log likelihood with the same
// score, and Newton's method for the bound increases the likelihood.
static bool eliminate_bound(CoxModel& M, const CoxDerivatives& D, Mat& B, Vec& a0, Mat& S, Vec& g, int& products) {
    if (!M.before) return false;
    CoxDerivatives F;
    const std::shared_ptr<CoxModel> before = M.before;
    M.before.reset();
    M.derivatives_one(F);
    F.g_xi = D.g_xi; F.g_alpha = D.g_alpha;
    const bool ok = eliminate(M, F, B, a0, S, g, products);
    M.before = before;
    return ok;
}

// Newton's method for all parameters. A direction of negative curvature, which can occur away from the maximum, is followed uphill with the absolute value of its curvature.
// [[Rcpp::export]]
List cox_fit_cpp(List data, List rule, Eigen::VectorXd beta, Eigen::VectorXd theta, Eigen::VectorXd alpha, int maxit) {
    CoxModel M = cox_model(data, rule); CoxDerivatives D; const Index p = M.p(), q = M.q(), P = p + q; double ll = M.evaluate(beta, theta, alpha); if (!std::isfinite(ll)) return List::create(_["loglik"] = ll, _["converged"] = false);
    int products = 0, it = 0; bool converged = false, positive = false; double left = R_PosInf; Mat B, S; Vec a0, g, sa, sx;
    for (; it < maxit; ++it) {
        M.derivatives(D); const bool ok = eliminate(M, D, B, a0, S, g, products), step = ok || eliminate_bound(M, D, B, a0, S, g, products); double dec; positive = false;
        if (step) {
            sx = Vec::Zero(P);
            if (P) {
                const Vec s = S.diagonal().cwiseAbs().cwiseMax(1e-300).cwiseSqrt().cwiseInverse(); Eigen::SelfAdjointEigenSolver<Mat> e(s.asDiagonal() * S * s.asDiagonal());
                positive = e.eigenvalues()[0] > 0; const Vec v = e.eigenvalues().cwiseAbs().cwiseMax(1e-10); sx = s.asDiagonal() * (e.eigenvectors() * (e.eigenvectors().transpose() * s.asDiagonal() * g).cwiseQuotient(v));
            } else positive = true;
            sa = a0 - B * sx; dec = D.g_xi.dot(sx) + D.g_alpha.dot(sa);
        } else { sx = Vec::Zero(P); sa = M.d.count.cwiseQuotient(D.d_alpha.cwiseMax(1e-300)).array().log(); dec = D.g_alpha.dot(sa); } // the step of the EM algorithm for the jumps
        left = std::fabs(dec); if (ok && left < (it < 10 ? 1e-14 : it < 30 ? 1e-10 : 1e-7)) { converged = true; break; }
        double h = 1, most = 0; for (Index c = p; c < P; ++c) most = std::max(most, std::fabs(sx[c])); if (most > 1) h = 1 / most; // the elements of L change by at most 1
        const double slack = positive && left < 1e-2 ? 1e-2 : 1e-10 * (1 + std::fabs(ll)); // the gradient is that of the exact likelihood, so that close to the maximum the value can decrease by the error of the quadrature
        double value; for (;;) { value = M.evaluate(beta + h * sx.head(p), theta + h * sx.tail(q), alpha + h * sa); if ((std::isfinite(value) && value >= ll - slack) || h < 1e-10) break; h /= 2; }
        if (h < 1e-10) { M.evaluate(beta, theta, alpha); converged = ok && left < 1e-7; break; }
        beta += h * sx.head(p); theta += h * sx.tail(q); alpha += h * sa; ll = value;
        checkUserInterrupt();
    }
    return List::create(_["loglik"] = ll, _["beta"] = beta, _["theta"] = theta, _["alpha"] = alpha, _["converged"] = converged, _["positive"] = positive, _["decrement"] = left, _["iterations"] = it, _["products"] = products);
}

// The log likelihood and its derivatives at given values. `blocks` returns the parts of the information, for comparisons with finite differences.
// [[Rcpp::export]]
List cox_derivatives_cpp(List data, List rule, Eigen::VectorXd beta, Eigen::VectorXd theta, Eigen::VectorXd alpha, bool blocks) {
    CoxModel M = cox_model(data, rule); CoxDerivatives D; const double ll = M.evaluate(beta, theta, alpha); M.derivatives(D); int products = 0; Mat B, S; Vec a0, g; const bool ok = eliminate(M, D, B, a0, S, g, products);
    List out = List::create(_["loglik"] = ll, _["ok"] = ok, _["information"] = S, _["score"] = g, _["B"] = B, _["score_xi"] = D.g_xi, _["score_alpha"] = D.g_alpha);
    if (blocks) { const Index K = M.d.jumps(); Mat A(K, K); for (Index k = 0; k < K; ++k) A.col(k) = M.I_alpha(Vec::Unit(K, k), D.d_alpha); out["I_alpha"] = A; out["I_alpha_xi"] = D.I_alpha_xi; out["I_xi"] = D.I_xi; }
    return out;
}

// Conditional means and covariance matrices of u, the vector (r x groups) and the array (r x r x groups).
// [[Rcpp::export]]
List cox_moments_cpp(List data, List rule, Eigen::VectorXd beta, Eigen::VectorXd theta, Eigen::VectorXd alpha) {
    CoxModel M = cox_model(data, rule); M.evaluate(beta, theta, alpha); const Index G = M.d.groups(), r = M.d.Z.cols(); Mat mean(r, G), cov(r * r, G);
    for (Index i = 0; i < G; ++i) { const Vec w = M.W.row(i); mean.col(i) = M.U[i] * w; const Mat c = M.U[i].colwise() - Vec(mean.col(i)); const Mat V = c * w.asDiagonal() * c.transpose(); cov.col(i) = Eigen::Map<const Vec>(V.data(), r * r); }
    return List::create(_["mean"] = mean, _["cov"] = cov, _["exposure"] = M.H, _["risk"] = M.m);
}

// The restricted log likelihood at given elements theta of L: the maximum of the log likelihood over beta and alpha minus half of the log determinant of their
// information (relative to the event counts), and its gradient. Along the curve of the maxima, d(beta, alpha)/d theta = -I^{-1} I_{., theta}, so the
// derivative of the determinant is a central difference without further iterations. `variance` is the inverse information of beta for this theta.
// [[Rcpp::export]]
List cox_restricted_cpp(List data, List rule, Eigen::VectorXd beta, Eigen::VectorXd theta, Eigen::VectorXd alpha, int maxit, int limit, bool gradient) {
    CoxModel M = cox_model(data, rule); CoxDerivatives D; const Index p = M.p(), q = M.q(); double ll = M.evaluate(beta, theta, alpha); int products = 0, it = 0; bool converged = false; Mat B, S; Vec a0, g; const double none = R_NegInf;
    const List failed = List::create(_["value"] = none, _["converged"] = false); if (!std::isfinite(ll)) return failed;
    for (; it < maxit; ++it) {
        M.derivatives(D); bool ok = eliminate(M, D, B, a0, S, g, products), bound = false; Vec sx = Vec::Zero(p), sa; double dec;
        auto newton = [&]() { if (p) { Eigen::LDLT<Mat> c(S.topLeftCorner(p, p)); if (c.info() != Eigen::Success) return false; sx = c.solve(g.head(p)); } sa = a0; if (p) sa -= B.leftCols(p) * sx; dec = D.g_alpha.dot(sa) + (p ? D.g_xi.head(p).dot(sx) : 0.0); return true; };
        if (ok && !newton()) return failed;
        if ((!ok || dec < -1e-8) && eliminate_bound(M, D, B, a0, S, g, products)) { ok = false; bound = newton() && dec > 0; }
        if (ok && dec < -1e-8) { ok = false; sx.setZero(); } // with too few nodes, the curvature can be indefinite, and the step would decrease the likelihood
        if (!ok && !bound) { sx.setZero(); sa = M.d.count.cwiseQuotient(D.d_alpha.cwiseMax(1e-300)).array().log(); dec = D.g_alpha.dot(sa); }
        if (ok && std::fabs(dec) < (it < 10 ? 1e-16 : it < 30 ? 1e-12 : 1e-8)) { converged = true; break; }
        const double slack = std::fabs(dec) < 1e-2 ? 1e-2 : 1e-10 * (1 + std::fabs(ll)); // the gradient is that of the exact likelihood, so that close to the maximum the value can decrease by the error of the quadrature
        double h = 1, value; for (;;) { value = M.evaluate(beta + h * sx, theta, alpha + h * sa); if ((std::isfinite(value) && value >= ll - slack) || h < 1e-6) break; h /= 2; }
        if (h < 1e-6) { M.evaluate(beta, theta, alpha); converged = ok && std::fabs(dec) < 1e-8; break; }
        beta += h * sx; alpha += h * sa; ll = value; checkUserInterrupt();
    }
    if (!converged) return failed;
    auto determinant = [&](const CoxDerivatives& D1, const Mat& S1) { double v = M.log_det_alpha(D1.d_alpha, limit); if (p) { Eigen::LLT<Mat> c(S1.topLeftCorner(p, p)); if (c.info() != Eigen::Success) return -std::numeric_limits<double>::infinity(); v += 2 * c.matrixLLT().diagonal().array().log().sum(); } return v; };
    const double ld = determinant(D, S); if (!std::isfinite(ld)) { List out = clone(failed); out["too_large"] = std::isnan(ld); return out; }
    Mat V(p, p), slope(p, q); if (p) { Eigen::LLT<Mat> c(S.topLeftCorner(p, p)); V = c.solve(Mat::Identity(p, p)); slope = -c.solve(S.topRightCorner(p, q)); }
    Mat info = S.bottomRightCorner(q, q); if (p) { info += S.bottomLeftCorner(q, p) * slope; info = (0.5 * (info + info.transpose())).eval(); } // information for theta in the maximized likelihood
    Vec grad = Vec::Zero(q), half = Vec::Zero(q); // `half` is the gradient of half of the log determinant
    if (gradient) {
        const Vec g0 = g.tail(q); const Mat Ba = B; const double h = 1e-4;
        for (Index j = 0; j < q; ++j) {
            Vec db = slope.col(j), da = -Ba.col(p + j); if (p) da -= Ba.leftCols(p) * db; double v[2]; CoxDerivatives D1; Mat B1, S1; Vec a1, g1;
            for (int s = 0; s < 2; ++s) { const double e = s ? h : -h; Vec t = theta; t[j] += e; if (!std::isfinite(M.evaluate(beta + e * db, t, alpha + e * da))) return failed; M.derivatives(D1); if (!eliminate(M, D1, B1, a1, S1, g1, products)) return failed; v[s] = determinant(D1, S1); }
            half[j] = 0.5 * (v[1] - v[0]) / (2 * h); grad[j] = g0[j] - half[j];
        }
    }
    return List::create(_["value"] = ll - 0.5 * ld, _["loglik"] = ll, _["gradient"] = grad, _["half"] = half, _["information"] = info, _["beta"] = beta, _["alpha"] = alpha, _["variance"] = V, _["slope"] = slope, _["converged"] = true, _["iterations"] = it, _["products"] = products);
}

// Log determinant of the information for alpha relative to the event counts, for comparisons with the matrix itself.
// [[Rcpp::export]]
double cox_log_det_cpp(List data, List rule, Eigen::VectorXd beta, Eigen::VectorXd theta, Eigen::VectorXd alpha, int limit) {
    CoxModel M = cox_model(data, rule); CoxDerivatives D; M.evaluate(beta, theta, alpha); M.derivatives(D); return M.log_det_alpha(D.d_alpha, limit);
}

// Solutions of I_alpha x = b for the columns of `rhs`, where I_alpha is the information for the log jumps.
// [[Rcpp::export]]
Eigen::MatrixXd cox_solve_cpp(List data, List rule, Eigen::VectorXd beta, Eigen::VectorXd theta, Eigen::VectorXd alpha, Eigen::MatrixXd rhs) {
    CoxModel M = cox_model(data, rule); CoxDerivatives D; M.evaluate(beta, theta, alpha); M.derivatives(D); int products = 0; Mat out(rhs.rows(), rhs.cols()); Vec x;
    for (Index c = 0; c < rhs.cols(); ++c) { if (M.solve(D.d_alpha, rhs.col(c), x, products)) out.col(c) = x; else out.col(c).setConstant(NA_REAL); checkUserInterrupt(); }
    return out;
}

// For the groups `which` (from 0), the conditional mean and covariance matrix of u and the derivatives of the mean with respect to xi and alpha. These are
// conditional covariances of u with the complete-data scores, -lambda_k sum_r c_rk w_r exp(eta_r) for alpha_k. `solved` is I_alpha^{-1} times the derivatives for alpha.
// [[Rcpp::export]]
List cox_groups_cpp(List data, List rule, Eigen::VectorXd beta, Eigen::VectorXd theta, Eigen::VectorXd alpha, Eigen::VectorXi which) {
    CoxModel M = cox_model(data, rule); CoxDerivatives D; M.evaluate(beta, theta, alpha); M.derivatives(D); const Index r = M.d.Z.cols(), p = M.p(), P = p + M.q(); int products = 0; List out(which.size());
    for (Index j = 0; j < which.size(); ++j) {
        const Index i = which[j], a = M.d.group[i], k = M.d.group[i + 1] - a; const Vec w = M.W.row(i), mean = M.U[i] * w; const Mat c = (M.U[i].colwise() - mean) * w.asDiagonal(), E = M.E.middleRows(a, k);
        const Vec wt = M.d.wt.segment(a, k), H = M.H.segment(a, k), de = M.d.event.segment(a, k).cast<double>(); Mat g(P, w.size());
        for (Index s = 0; s < w.size(); ++s) {
            const Vec e = (wt.array() * (de.array() - E.col(s).array() * H.array())).matrix(); if (p) g.col(s).head(p) = M.d.X.middleRows(a, k).transpose() * e;
            for (Index b = 0; b < M.q(); ++b) g(p + b, s) = M.d.Z.col(M.el(b, 0)).segment(a, k).dot(e) * M.U[i](M.el(b, 1), s);
        }
        const Mat da = -(M.lambda.asDiagonal() * M.group_risk(a, a + k, wt.asDiagonal() * E * c.transpose())); Mat solved(da.rows(), r); Vec x;
        for (Index b = 0; b < r; ++b) { if (M.solve(D.d_alpha, da.col(b), x, products)) solved.col(b) = x; else solved.col(b).setConstant(NA_REAL); }
        out[j] = List::create(_["mean"] = mean, _["cov"] = Mat(c * M.U[i].transpose()), _["d_xi"] = Mat(c * g.transpose()), _["d_alpha"] = da, _["solved"] = solved); checkUserInterrupt();
    }
    return out;
}

// The scores for coefficients that change with time and the blocks of the information for one model; see cox_time_cpp().
static void time_blocks(const CoxModel& M, const Mat& X, const Mat& g, Vec& U, Mat& Igg, Mat& Igx, Mat& Iag) {
    const Index n = M.d.n(), C = X.cols(), F = g.cols(), N = C * F, p = M.p(), P = p + M.q(), Q = M.log_weights.size(), G = M.d.groups(); const Vec wm = M.d.wt.cwiseProduct(M.m);
    Mat Gr(n, F), ev = Mat::Zero(n, F); for (Index b = 0; b < F; ++b) { Gr.col(b) = M.d.exposure(M.lambda.cwiseProduct(g.col(b))); for (Index r = 0; r < n; ++r) if (M.d.event[r]) ev(r, b) = g(M.d.jump[M.d.to[r] - 1], b); }
    U = Vec::Zero(N); Igg = Mat::Zero(N, N); Igx = Mat::Zero(N, P); Mat Y(n, N), sg(N, Q), sx(P, Q);
    for (Index b = 0; b < F; ++b) for (Index e = 0; e <= b; ++e) {
        const Vec v = wm.cwiseProduct(M.d.exposure(M.lambda.cwiseProduct(g.col(b)).cwiseProduct(g.col(e)))); const Mat A = X.transpose() * v.asDiagonal() * X;
        for (Index c = 0; c < C; ++c) for (Index f = 0; f < C; ++f) { Igg(c * F + b, f * F + e) = A(c, f); Igg(f * F + e, c * F + b) = A(c, f); }
    }
    for (Index i = 0; i < G; ++i) {
        const Index a = M.d.group[i], k = M.d.group[i + 1] - a; const Vec w = M.W.row(i), wt = M.d.wt.segment(a, k), H = M.H.segment(a, k), de = M.d.event.segment(a, k).cast<double>(); const auto Ei = M.E.middleRows(a, k); const Mat WE = wt.asDiagonal() * Ei;
        for (Index c = 0; c < C; ++c) for (Index b = 0; b < F; ++b) { const Vec xg = X.col(c).segment(a, k).cwiseProduct(Gr.col(b).segment(a, k)); sg.row(c * F + b) = -(xg.transpose() * WE); sg.row(c * F + b).array() += X.col(c).segment(a, k).cwiseProduct(wt).dot(ev.col(b).segment(a, k)); }
        for (Index s = 0; s < Q; ++s) {
            const Vec e = (wt.array() * (de.array() - Ei.col(s).array() * H.array())).matrix(); if (p) sx.col(s).head(p) = M.d.X.middleRows(a, k).transpose() * e;
            for (Index j = p; j < P; ++j) sx(j, s) = M.d.Z.col(M.el(j - p, 0)).segment(a, k).dot(e) * M.U[i](M.el(j - p, 1), s);
        }
        for (Index j = 0; j < P; ++j) { // conditional means of w exp(eta) times the derivative of eta with respect to the elements of xi
            const Vec v = j < p ? Vec(M.d.X.col(j).segment(a, k).cwiseProduct(wm.segment(a, k))) : Vec(M.d.Z.col(M.el(j - p, 0)).segment(a, k).cwiseProduct(WE * w.cwiseProduct(M.U[i].row(M.el(j - p, 1)).transpose())));
            for (Index c = 0; c < C; ++c) for (Index b = 0; b < F; ++b) Igx(c * F + b, j) += X.col(c).segment(a, k).cwiseProduct(Gr.col(b).segment(a, k)).dot(v);
        }
        const Vec mean = sg * w; U += mean; sg.colwise() -= mean; const Mat sw = sg * w.asDiagonal(); Igg.noalias() -= sw * sg.transpose(); if (P) Igx.noalias() -= sw * sx.transpose();
        Y.middleRows(a, k).noalias() = WE * sw.transpose(); checkUserInterrupt();
    }
    Iag.resize(M.d.jumps(), N);
    for (Index c = 0; c < C; ++c) { const Vec r = M.lambda.cwiseProduct(M.d.risk(Vec(wm.cwiseProduct(X.col(c))))); for (Index b = 0; b < F; ++b) Iag.col(c * F + b) = r.cwiseProduct(g.col(b)) + M.lambda.cwiseProduct(M.d.risk(Vec(Y.col(c * F + b)))); }
}

// Score and information for coefficients that change with time, eta_r(t) = eta_r + sum over c and b of gamma_cb x_rc g_b(t), at gamma = 0. `X` contains the
// covariates (rows in the order of the data) and `g` the functions of time at each jump. The information for gamma and that between gamma and xi are returned after
// elimination of the log jumps, and gamma has the functions within the covariates. As in derivatives(), each block is the conditional expectation of the
// complete-data information minus the conditional covariance of the complete-data scores.
// [[Rcpp::export]]
List cox_time_cpp(List data, List rule, Eigen::VectorXd beta, Eigen::VectorXd theta, Eigen::VectorXd alpha, Eigen::MatrixXd X, Eigen::MatrixXd g) {
    CoxModel M = cox_model(data, rule); CoxDerivatives D; M.evaluate(beta, theta, alpha); M.derivatives(D); Mat B, S; Vec a0, g0; int products = 0; if (!eliminate(M, D, B, a0, S, g0, products)) return List::create(_["ok"] = false);
    const Index C = X.cols(), F = g.cols(), N = C * F, K = M.d.jumps(); Vec U; Mat Igg, Igx, Iag; time_blocks(M, X, g, U, Igg, Igx, Iag);
    if (M.before) { Vec U0; Mat A0, B0, C0; const Mat X0 = as<Mat>(as<List>(data["before"])["covariates"]); time_blocks(*M.before, X0, g, U0, A0, B0, C0); U -= U0; Igg -= A0; Igx -= B0; Iag -= C0; }
    Mat A(K, N); Vec x; for (Index j = 0; j < N; ++j) { if (!M.solve(D.d_alpha, Iag.col(j), x, products)) return List::create(_["ok"] = false); A.col(j) = x; }
    Mat V = Igg - Iag.transpose() * A; V = (0.5 * (V + V.transpose())).eval();
    return List::create(_["ok"] = true, _["score"] = U, _["information"] = V, _["cross"] = Mat(Igx - Iag.transpose() * B));
}

// The Laplace approximation of the integrated partial likelihood for any number of grouping factors; see cox_laplace.h. `blocks` returns the matrices needed for predictions. `coefficients` selects the restricted
// criterion, for which the coefficients are part of x, and otherwise the values in x are held fixed.
// [[Rcpp::export]]
List cox_laplace_cpp(List data, List terms, Eigen::VectorXd theta, Eigen::VectorXd x, bool coefficients, bool gradient, bool blocks) {
    const CoxData d{data["X"], data["Z"], data["offset"], data["wt"], data["event"], data["to"], data["from"], data["group"], data["jump"], data["share"], data["count"]}; std::vector<CoxTerm> T(terms.size());
    for (Index i = 0; i < Index(T.size()); ++i) { const List t = terms[i]; T[i].Z = as<Mat>(t["Z"]); T[i].lev = as<Eigen::VectorXi>(t["lev"]); T[i].el = as<Eigen::MatrixXi>(t["elements"]); T[i].k = T[i].Z.cols(); T[i].m = as<int>(t["m"]); T[i].par = as<Eigen::VectorXi>(t["par"]); }
    CoxLaplace M(d, T, effective_threads()); if (data.containsElementNamed("ridge")) M.ridge = as<double>(data["ridge"]); M.set(theta); M.x = x; const Index first = coefficients ? 0 : M.p; if (!M.mode(first)) return List::create(_["value"] = R_NegInf, _["ok"] = false);
    List out = List::create(_["value"] = M.value - 0.5 * M.logdet, _["ok"] = true, _["x"] = M.x, _["partial"] = M.value, _["log_det"] = M.logdet, _["inverse"] = M.Kinv, _["alpha"] = Vec(M.dR.array().log()), _["factorizations"] = M.factorizations);
    if (gradient) { Vec gt, gb; Mat s; M.derivatives(first, gt, gb, s); out["gradient"] = gt; out["gradient_beta"] = gb; out["slope"] = s; if (!coefficients && blocks) { Mat I, B; profile_blocks(M, s, I, B); out["information_beta"] = I; out["B"] = B; out["jump_gradient"] = jump_gradient(M); } }
    if (blocks) { M.information(0); out["information"] = Mat(M.K.selfadjointView<Eigen::Lower>()); out["V"] = M.Vk; out["e"] = M.e; out["R"] = M.R; }
    return out;
}
