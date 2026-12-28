#include "cox.h"
#include "turboglmm_types.h"
using namespace Rcpp;
using namespace fgmm;

static CoxModel cox_model(const List& d, const List& rule) {
    const CoxData data{d["X"], d["Z"], d["offset"], d["wt"], d["event"], d["to"], d["from"], d["group"], d["jump"], d["share"], d["count"]};
    return CoxModel(data, as<Mat>(rule["nodes"]), as<Vec>(rule["log_weights"]), as<Eigen::MatrixXi>(d["elements"]), effective_threads());
}
// The information for xi = (beta, elements of L) after elimination of alpha, I_xi - B' I_alpha_xi with I_alpha B = I_alpha_xi, and the corresponding score.
static bool eliminate(const CoxModel& M, const CoxDerivatives& D, Mat& B, Vec& a0, Mat& S, Vec& g, int& products) {
    const Index P = D.g_xi.size(); B.resize(M.d.jumps(), P); if (!M.solve(D.d_alpha, D.g_alpha, a0, products)) return false;
    Vec x; for (Index c = 0; c < P; ++c) { if (!M.solve(D.d_alpha, D.I_alpha_xi.col(c), x, products)) return false; B.col(c) = x; }
    S = D.I_xi - D.I_alpha_xi.transpose() * B; S = (0.5 * (S + S.transpose())).eval(); g = D.g_xi - D.I_alpha_xi.transpose() * a0; return true;
}

// Newton's method for all parameters. A direction of negative curvature, which can occur away from the maximum, is followed uphill with the absolute value of its curvature.
// [[Rcpp::export]]
List cox_fit_cpp(List data, List rule, Eigen::VectorXd beta, Eigen::VectorXd theta, Eigen::VectorXd alpha, int maxit) {
    CoxModel M = cox_model(data, rule); CoxDerivatives D; const Index p = M.p(), q = M.q(), P = p + q; double ll = M.evaluate(beta, theta, alpha); if (!std::isfinite(ll)) return List::create(_["loglik"] = ll, _["converged"] = false);
    int products = 0, it = 0; bool converged = false, positive = false; double left = R_PosInf; Mat B, S; Vec a0, g, sa, sx;
    for (; it < maxit; ++it) {
        M.derivatives(D); const bool ok = eliminate(M, D, B, a0, S, g, products); double dec; positive = false;
        if (ok) {
            sx = Vec::Zero(P);
            if (P) {
                const Vec s = S.diagonal().cwiseAbs().cwiseMax(1e-300).cwiseSqrt().cwiseInverse(); Eigen::SelfAdjointEigenSolver<Mat> e(s.asDiagonal() * S * s.asDiagonal());
                positive = e.eigenvalues()[0] > 0; const Vec v = e.eigenvalues().cwiseAbs().cwiseMax(1e-10); sx = s.asDiagonal() * (e.eigenvectors() * (e.eigenvectors().transpose() * s.asDiagonal() * g).cwiseQuotient(v));
            } else positive = true;
            sa = a0 - B * sx; dec = D.g_xi.dot(sx) + D.g_alpha.dot(sa);
        } else { sx = Vec::Zero(P); sa = M.d.count.cwiseQuotient(D.d_alpha.cwiseMax(1e-300)).array().log(); dec = D.g_alpha.dot(sa); } // the step of the EM algorithm for the jumps
        left = std::fabs(dec); if (ok && left < (it < 10 ? 1e-14 : it < 30 ? 1e-10 : 1e-7)) { converged = true; break; }
        double h = 1, most = 0; for (Index c = p; c < P; ++c) most = std::max(most, std::fabs(sx[c])); if (most > 1) h = 1 / most; // the elements of L change by at most 1
        double value; for (;;) { value = M.evaluate(beta + h * sx.head(p), theta + h * sx.tail(q), alpha + h * sa); if ((std::isfinite(value) && (value >= ll - 1e-10 * (1 + std::fabs(ll)))) || h < 1e-10) break; h /= 2; }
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
