// Exact log likelihood of a logistic model with two crossed random intercepts, y = 0/1.
// Given the effects b of the second factor, the levels of the first factor are independent, and each is integrated by
// Gauss-Hermite quadrature (nodes z, log weights lw for a standard normal variable). b is integrated by importance sampling:
// draws B (levels x draws) with log proposal density lq.
#include <Rcpp.h>
using namespace Rcpp;
// [[Rcpp::export]]
NumericVector crossed_terms(IntegerVector start, IntegerVector ib, NumericVector y, NumericVector fx, double sa, double sb, NumericMatrix B, NumericVector lq, NumericVector z, NumericVector lw) {
    int na = start.size() - 1, nb = B.nrow(), S = B.ncol(), K = z.size(), n = y.size(); NumericVector out(S);
    std::vector<double> ea(K), l(K), eb(nb), ef(n); for (int k = 0; k < K; ++k) ea[k] = std::exp(sa * z[k]); for (int i = 0; i < n; ++i) ef[i] = std::exp(fx[i]);
    double c = -nb * (std::log(sb) + 0.5 * std::log(2 * M_PI));
    for (int s = 0; s < S; ++s) {
        double t = c - lq[s]; for (int j = 0; j < nb; ++j) { double v = B(j, s); eb[j] = std::exp(v); t -= 0.5 * v * v / (sb * sb); }
        for (int a = 0; a < na; ++a) {
            int i0 = start[a], i1 = start[a + 1]; if (i0 == i1) continue; double sy = 0, lin = 0;
            for (int i = i0; i < i1; ++i) if (y[i] > 0) { sy += 1; lin += fx[i] + B(ib[i], s); }
            double top = -INFINITY;
            for (int k = 0; k < K; ++k) { double p = 1, lg = 0; for (int i = i0; i < i1; ++i) { p *= 1 + ef[i] * eb[ib[i]] * ea[k]; if (p > 1e200) { lg += std::log(p); p = 1; } }
                l[k] = lw[k] + sy * sa * z[k] - lg - std::log(p); if (l[k] > top) top = l[k]; }
            double sum = 0; for (int k = 0; k < K; ++k) sum += std::exp(l[k] - top); t += lin + top + std::log(sum);
        }
        out[s] = t;
    }
    return out;
}
