#ifndef TURBOGLMM_FAMILIES_H
#define TURBOGLMM_FAMILIES_H
// Log densities as functions of the linear predictor eta and up to three
// auxiliary predictors:
//   slot 0: dispersion on the log scale (or the upper threshold, ordinal)
//   slot 1: family shape parameter      (or the lower threshold, ordinal)
//   slot 2: zero-inflation probability on the logit scale
// Ordered beta uses slots 1 and 2 for its lower and upper cutpoints.
// Terms that depend on the data only are omitted here and returned by
// data_constant(), which is evaluated once per fit.
#include "jet.h"
#include "poly.h"
#include "parallel.h"

namespace fgmm {

enum Fam { GAUSSIAN = 0, BINOMIAL, POISSON, GAMMA, INVGAUSS, NB2, NB1, BETA, BETABINOM,
           STUDENT, TRUNC_POISSON, TRUNC_NB2, TRUNC_NB1, TWEEDIE, ORDINAL, LOGNORMAL, ORDBETA };
enum Link { IDENTITY = 0, LOG, LOGIT, PROBIT, CLOGLOG, CAUCHIT, INVERSE, SQRT, INVSQ };

template <class T> inline T bad(const T& e) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    return chain(e, nan, nan, nan, nan);
}
template <class T> inline T cauchy_cdf(const T& e) {
    const double z = val(e), pi = 3.141592653589793, d = 1 / (1 + z * z);
    const double f0 = z < -1 ? std::atan(-1 / z) / pi : 0.5 + std::atan(z) / pi;
    return chain(e, f0, d / pi, -2 * z * d * d / pi, (6 * z * z - 2) * d * d * d / pi);
}
template <class T> T mean_of(int link, const T& e) {
    switch (link) {
    case IDENTITY: return e;
    case LOG:      return jexp(e);
    case LOGIT:    return jexp(neg(log1pexp(neg(e))));
    case PROBIT:   return jexp(logPhi(e));
    case CLOGLOG:  { const double x = std::exp(val(e)), s = std::exp(-x);
                     return chain(e, -std::expm1(-x), x * s, x * s * (1 - x), x * s * (1 - 3 * x + x * x)); }
    case CAUCHIT:  return cauchy_cdf(e);
    case INVERSE:  return jinv(e);
    case SQRT:     return e * e;
    case INVSQ:    { const double i = 1 / val(e), r = std::sqrt(i);
                     return chain(e, r, -0.5 * r * i, 0.75 * r * i * i, -1.875 * r * i * i * i); }
    }
    return bad(e);
}
template <class T> T log_mean(int link, const T& e) {
    switch (link) {
    case LOG:     return e;
    case LOGIT:   return neg(log1pexp(neg(e)));
    case PROBIT:  return logPhi(e);
    case CLOGLOG: return log1mexp(jexp(e));
    case SQRT:    return val(e) != 0 ? 2.0 * jlog(val(e) > 0 ? e : neg(e)) : bad(e); // the mean is the square, also of a negative predictor
    case INVERSE: return val(e) > 0 ? neg(jlog(e)) : bad(e);
    case INVSQ:   return val(e) > 0 ? -0.5 * jlog(e) : bad(e);
    default: { const T m = mean_of(link, e); return val(m) > 0 ? jlog(m) : bad(e); }
    }
}
template <class T> T log_one_minus_mean(int link, const T& e) {
    switch (link) {
    case LOGIT:   return neg(log1pexp(e));
    case PROBIT:  return logPhi(neg(e));
    case CLOGLOG: return neg(jexp(e));
    case LOG:     return val(e) < 0 ? log1mexp(neg(e)) : bad(e);
    case CAUCHIT: return jlog(cauchy_cdf(neg(e)));
    default: { const T m = mean_of(link, e); return val(m) < 1 ? jlog1p(neg(m)) : bad(e); }
    }
}

// The power p of the Tweedie family is 1 + kPower * inverse logit of its parameter. The number of terms of the
// series below has no bound as p approaches 2, the limit for a response without zeros, so p is at most 1.99.
constexpr double kPower = 0.99;

// log sum_j W_j of the Tweedie series (Dunn and Smyth form) for y > 0, with
// derivatives with respect to log(phi) and the parameter of p.
inline void tweedie_series(double y, double lphi, double p, double& f, double& dphi, double& dlp) {
    const double a = (2 - p) / (1 - p);          // negative
    const double da = 1 / ((1 - p) * (1 - p));   // d a / d p
    const double ly = std::log(y);
    const double lz = -a * ly + a * std::log(p - 1) - (1 - a) * lphi - std::log(2 - p);
    const double dz = -da * ly + da * std::log(p - 1) + a / (p - 1) + da * lphi + 1 / (2 - p);
    const double dpar = (p - 1) * (1 - (p - 1) / kPower);        // d p / d parameter
    const double e = std::exp(lphi - (2 - p) * ly), center = 1 / (e * (2 - p)); // the largest terms are near j = center
    if (e < 1e-3 && center * (p - 1) > 100) { // many terms: the saddlepoint approximation with its first correction, with error below 1e-7
        const double Q = center / (p - 1), c = e * p * (p - 3) / 24;
        f = ly - 0.5 * (1.8378770664093453 + lphi + p * ly) + Q + std::log1p(c);
        dphi = -0.5 - Q + c / (1 + c);
        dlp = dpar * (-0.5 * ly + Q * (-ly - 1 / (p - 1) + 1 / (2 - p)) + (c * ly + e * (2 * p - 3) / 24) / (1 + c));
        return;
    }
    const double jm = std::max(1.0, std::floor(center));
    const auto term = [&](double j, double& dj) {
        double g1[4], g2[4];
        lgamma_derivs(1 + j, g1); lgamma_derivs(-j * a, g2);
        dj = j * dz + j * da * g2[1];
        return j * lz - g1[0] - g2[0];
    };
    double dj; const double top = term(jm, dj);
    double s = 1, sj = jm, sp = dj;
    for (double j = jm + 1; j < jm + 50000; ++j) {
        const double w = std::exp(term(j, dj) - top);
        s += w; sj += w * j; sp += w * dj;
        if (w < 1e-17 * s) break;
    }
    for (double j = jm - 1; j >= 1; --j) {
        const double w = std::exp(term(j, dj) - top);
        s += w; sj += w * j; sp += w * dj;
        if (w < 1e-17 * s) break;
    }
    f = top + std::log(s);
    dphi = -(1 - a) * sj / s;
    dlp = (sp / s) * dpar;
}
template <class T> inline T add_aux(T x, double, double, double) { return x; }
template <int NA> inline Jet<NA> add_aux(Jet<NA> x, double, double d0, double d1) {
    if (NA > 0) x.d[0][0] += d0;
    if (NA > 1) x.d[1 % (NA > 0 ? NA : 1)][0] += d1;
    return x;
}

struct Obs { double y, size, wt; };

// Families whose prior weights multiply the log likelihood (frequency weights).
// In the others the weight divides the dispersion, as in glm().
constexpr bool frequency_weights(int F) {
    return F == POISSON || F == NB2 || F == NB1 || F == BETA || F == TRUNC_POISSON ||
           F == TRUNC_NB2 || F == TRUNC_NB1 || F == BETABINOM || F == BINOMIAL || F == ORDBETA;
}

// log density without data constants. `possible` is set to false when the
// family gives probability zero to the observation (an exact zero in a
// zero-truncated or positive continuous family), which is meaningful only
// together with zero inflation.
template <int F, class T>
inline T log_density(int link, const Obs& o, const T& e, const T& a0, const T& a1, bool& possible) {
    const double y = o.y;
    if constexpr (F == GAUSSIAN) {
        const T r = y + neg(mean_of(link, e));
        return -0.5 * (o.wt * (r * r * jexp(neg(a0))) + a0);
    } else if constexpr (F == STUDENT) {
        const T r = y + neg(mean_of(link, e)), nu = jexp(a1);
        const T q = r * r * jexp(neg(a0 + a1));
        return lgamma_half_rest(a1) + -0.5 * ((1.0 + nu) * jlog1p(o.wt * q) + a0);
    } else if constexpr (F == BINOMIAL) {
        const double n = o.size;
        if (link == LOG && !(val(e) < 0)) return bad(e); // probability above 1
        if (y == 0) return n * log_one_minus_mean(link, e);
        if (y == n) return n * log_mean(link, e);
        return y * log_mean(link, e) + (n - y) * log_one_minus_mean(link, e);
    } else if constexpr (F == POISSON || F == TRUNC_POISSON) {
        T m = mean_of(link, e);
        if (link != LOG && link != SQRT && !(val(e) > 0)) m = bad(e);
        T l = neg(m);
        if (y != 0) l = l + y * log_mean(link, e);
        if constexpr (F == TRUNC_POISSON) {
            if (y == 0) { possible = false; return Make<T>::cst(0); }
            // -log(1 - exp(-m)); for tiny m combine with y * log(m)
            l = l + neg(log1mexp(m));
        }
        return l;
    } else if constexpr (F == NB2 || F == TRUNC_NB2) { // a0 = log(theta), Var = m + m^2 / theta
        if (link != LOG && link != SQRT && !(val(e) > 0)) return bad(e);
        const T th = jexp(a0);
        const T x = log_mean(link, e) + neg(a0);
        // Keep both log probabilities accurate, including their derivatives.
        const T tail = log1pexp(val(x) > 0 ? neg(x) : x);
        const T lr = val(x) > 0 ? x + tail : tail; // log(1 + m / theta)
        T l = neg(th * lr);
        if (y != 0) l = l + y * (val(x) > 0 ? neg(tail) : x + neg(tail)) + lgamma_diff(th, y);
        if constexpr (F == TRUNC_NB2) {
            if (y == 0) { possible = false; return Make<T>::cst(0); }
            l = l + neg(log1mexp(th * lr));
        }
        return l;
    } else if constexpr (F == NB1 || F == TRUNC_NB1) { // a0 = log(phi), Var = m (1 + phi)
        if (link != LOG && link != SQRT && !(val(e) > 0)) return bad(e);
        const T s = jexp(log_mean(link, e) + neg(a0)); // size = m / phi
        const T lp = log1pexp(a0);
        T l = neg(s * lp);
        if (y != 0) l = l + y * (a0 + neg(lp)) + lgamma_diff(s, y);
        if constexpr (F == TRUNC_NB1) {
            if (y == 0) { possible = false; return Make<T>::cst(0); }
            l = l + neg(log1mexp(s * lp));
        }
        return l;
    } else if constexpr (F == GAMMA) { // a0 = log(phi), Var = phi m^2 / wt
        if (!(y > 0)) { possible = false; return Make<T>::cst(0); }
        const T nu = o.wt * jexp(neg(a0));
        const T q = std::log(y) + neg(log_mean(link, e)); // log(y / m)
        return nu * exp_rest(q) + stirling_rest(std::log(o.wt) + neg(a0));
    } else if constexpr (F == INVGAUSS) { // Var = phi m^3 / wt
        if (!(y > 0)) { possible = false; return Make<T>::cst(0); }
        if (link != LOG && link != SQRT && !(val(e) > 0)) return bad(e);
        const T r = -1.0 + y * jexp(neg(log_mean(link, e))); // y / m - 1
        return -0.5 * (a0 + (o.wt / y) * (r * r * jexp(neg(a0))));
    } else if constexpr (F == LOGNORMAL) { // a0 = log(phi), log(y) is N(log(m) - phi / (2 wt), phi / wt)
        if (!(y > 0)) { possible = false; return Make<T>::cst(0); }
        const T ph = jexp(a0), r = std::log(y) + neg(log_mean(link, e)) + (0.5 / o.wt) * ph;
        return -0.5 * (o.wt * (r * r * jexp(neg(a0))) + a0);
    } else if constexpr (F == BETA) { // a0 = log(phi), Var = m (1 - m) / (1 + phi)
        if (!(y > 0 && y < 1)) { possible = false; return Make<T>::cst(0); }
        const T ph = jexp(a0);
        const T lm = log_mean(link, e), ln = log_one_minus_mean(link, e), a = jexp(a0 + lm), b = jexp(a0 + ln);
        if (val(ph) > 1000) { // log(y / m) and log((1 - y) / (1 - m)); a exp(q) + b exp(r) = a + b
            const T q = std::log(y) + neg(lm), r = std::log1p(-y) + neg(ln);
            if (std::fabs(val(q)) < 1 && std::fabs(val(r)) < 1) return a * exp_rest(q) + b * exp_rest(r) + stirling_rest(a0 + lm) + stirling_rest(a0 + ln) + neg(stirling_rest(a0));
        }
        return (jlgamma(ph) + neg(jlgamma(a)) + neg(jlgamma(b)) + std::log(y) * a + std::log1p(-y) * b);
    } else if constexpr (F == BETABINOM) {
        const T ph = jexp(a0);
        const T a = jexp(a0 + log_mean(link, e)), b = jexp(a0 + log_one_minus_mean(link, e));
        return lgamma_diff(a, y) + lgamma_diff(b, o.size - y) + neg(lgamma_diff(ph, o.size));
    } else if constexpr (F == TWEEDIE) { // a0 = log(phi), a1 = logit((p - 1) / 0.99), Var = phi m^p / wt
        const T lm = log_mean(link, e);
        const T p = 1.0 + kPower * jexp(neg(log1pexp(neg(a1))));
        const T u = 2.0 + neg(p), v = -1.0 + p; // 2 - p, p - 1
        const T pr = o.wt * jexp(neg(a0));
        T l = neg(pr * jexp(u * lm) * jinv(u));
        if (y > 0) {
            l = l + neg(y * (pr * jexp(neg(v * lm)) * jinv(v)));
            double f, d0, d1;
            tweedie_series(y, val(a0) - std::log(o.wt), val(p), f, d0, d1);
            l = l + add_aux(Make<T>::cst(f), 0.0, d0, d1);
        }
        return l;
    }
    return bad(e);
}

// Cumulative link model: P(Y <= k) = F(c_k - eta). `lo` and `hi` say whether the
// category has a lower and an upper threshold.
template <class T> inline T ordinal_density(int link, bool lo, bool hi, const T& e, const T& up, const T& dn) {
    const T a = up + neg(e), b = dn + neg(e);
    if (!lo) return log_mean(link, a);
    if (!hi) return log_one_minus_mean(link, b);
    switch (link) {
    case LOGIT: return neg(log1pexp(neg(a))) + neg(log1pexp(b)) + log1mexp(up + neg(dn));
    case CLOGLOG: { const T eb = jexp(b); return neg(eb) + log1mexp(jexp(a) + neg(eb)); }
    case PROBIT: {
        if (val(b) > 0) { const T u = logPhi(neg(b)); return u + log1mexp(u + neg(logPhi(neg(a)))); }
        const T u = logPhi(a); return u + log1mexp(u + neg(logPhi(b)));
    }
    default: return jlog(mean_of(link, a) + neg(mean_of(link, b)));
    }
}

// Ordered beta: P(Y = 0) = F(c1 - eta), P(Y = 1) = 1 - F(c2 - eta), and a beta density with mean
// F(eta) in between. A bound that does not occur in the data has no cutpoint (bit 0 of `bounds`
// for 0, bit 1 for 1), which is the limit of c1 -> -Inf or c2 -> Inf.
template <class T> inline T ordbeta_density(int link, int bounds, const Obs& o, const T& e, const T& a0, const T& c1, const T& c2) {
    if (o.y <= 0) return ordinal_density(link, false, true, e, c1, c1);
    if (o.y >= 1) return ordinal_density(link, true, false, e, c2, c2);
    bool possible = true;
    const T l = log_density<BETA, T>(link, o, e, a0, a0, possible);
    if (!bounds) return l;
    return l + ordinal_density(link, (bounds & 1) != 0, (bounds & 2) != 0, e, c2, c1);
}

inline double data_constant(int fam, const Obs& o, bool pseudo = false) {
    if (pseudo && !frequency_weights(fam)) return o.wt * data_constant(fam, Obs{o.y, o.size, 1});
    double g[4], h[4], k[4];
    const double y = o.y;
    if (o.wt == 0) return 0;
    switch (fam) {
    case GAUSSIAN: return 0.5 * std::log(o.wt) - 0.9189385332046727;
    case STUDENT:  return 0.5 * std::log(o.wt) - 0.5723649429247001;
    case BINOMIAL: case BETABINOM:
        lgamma_derivs(o.size + 1, g); lgamma_derivs(y + 1, h); lgamma_derivs(o.size - y + 1, k);
        return o.wt * (g[0] - h[0] - k[0]);
    case POISSON: case NB2: case NB1: case TRUNC_POISSON: case TRUNC_NB2: case TRUNC_NB1:
        lgamma_derivs(y + 1, g); return -o.wt * g[0];
    case GAMMA:    return y > 0 ? -std::log(y) : 0;
    case INVGAUSS: return y > 0 ? 0.5 * std::log(o.wt) - 0.9189385332046727 - 1.5 * std::log(y) : 0;
    case LOGNORMAL: return y > 0 ? 0.5 * std::log(o.wt) - 0.9189385332046727 - std::log(y) : 0;
    case BETA: case ORDBETA: return y > 0 && y < 1 ? -o.wt * (std::log(y) + std::log1p(-y)) : 0;
    case TWEEDIE:  return y > 0 ? -std::log(y) : 0;
    }
    return 0;
}

struct FamilySpec {
    int fam = 0, link = 0;
    bool disp = false, shape = false, zi = false;
    int ncat = 0;
    int bounds = 0;              // ordered beta: which of 0 (bit 0) and 1 (bit 1) occur
    bool multi = false;          // random effects in more than one linear predictor
    double limit = 0;            // > 0: width of the smooth transition where the mean reaches its limit
    bool pseudo = false;         // weights multiply the log likelihood in all families (survey weights)
    bool constant_weight() const { return fam == GAUSSIAN && link == IDENTITY && !zi && !multi; }
    int naux() const { return zi || fam == ORDBETA ? 3 : (shape || fam == ORDINAL) ? 2 : disp ? 1 : 0; }
};

// Per-observation output arrays for rows [0, k). s = dl/deta, w = -d2l/deta2,
// dw = dw/deta; for auxiliary slot j: la[j] = dl/da, sa[j] = ds/da, wa[j] = dw/da.
struct EvalOut {
    double *s = nullptr, *w = nullptr, *dw = nullptr;
    double *la[3] = {nullptr, nullptr, nullptr}, *sa[3] = {nullptr, nullptr, nullptr}, *wa[3] = {nullptr, nullptr, nullptr};
};
struct EvalIn {
    const double *y, *size, *wt, *eta, *a[3];
};

inline void put(double, const EvalOut&, Index) {}
inline void put(const Jet2& l, const EvalOut& o, Index i) { o.s[i] = l.v[1]; o.w[i] = -l.v[2]; }
template <int NA> inline void put(const Jet<NA>& l, const EvalOut& o, Index i) {
    o.s[i] = l.v[1]; o.w[i] = -l.v[2]; o.dw[i] = -l.v[3];
    for (int k = 0; k < NA; ++k) if (o.la[k]) {
        o.la[k][i] = l.d[k][0]; o.sa[k][i] = l.d[k][1]; o.wa[k][i] = -l.d[k][2];
    }
}

// Log likelihood of one observation, with zero inflation and frequency weights. An observation
// with weight zero contributes nothing, including its share of the normalizing constant.
// With an identity link the mean of a count reaches 0, and with a log link a probability reaches 1, at a finite value
// of the linear predictor, where the density of a zero count (or of a success) does not vanish. The mean then stays
// at its limit: max(eta, 0) or exp(min(eta, 0)), with log(1 + exp(.)) as a smooth version of the maximum.
template <class T> inline T within_limits(int link, double d, const T& e) {
    return link == LOG ? -d * log1pexp((-1 / d) * e) : d * log1pexp((1 / d) * e);
}
template <int F, class T>
inline T row_density(const FamilySpec& fs, const Obs& ob, const T& e0, const T& a0, const T& a1, const T& z) {
    if (ob.wt == 0) return Make<T>::cst(0);
    const Obs o{ob.y, ob.size, fs.pseudo && !frequency_weights(F) ? 1.0 : ob.wt};
    const T e = fs.limit > 0 ? within_limits(fs.link, fs.limit, e0) : e0;
    if constexpr (F == ORDBETA) return o.wt * ordbeta_density(fs.link, fs.bounds, o, e, a0, a1, z);
    bool possible = true;
    T l = log_density<F, T>(fs.link, o, e, a0, a1, possible);
    if (fs.zi) {
        if (!possible) l = z;                            // only the extra zeros
        else if (o.y == 0) l = z + log1pexp(l + neg(z)); // log(exp(z) + density at 0)
        l = l + neg(log1pexp(z));
    } else if (!possible) l = bad(e);
    if (frequency_weights(F) || fs.pseudo) l = ob.wt * l;
    return l;
}

template <int F, class T>
double eval_rows(const FamilySpec& fs, const EvalIn& in, Index k, const EvalOut& out) {
    double total = 0;
    const T zero = Make<T>::cst(0);
    for (Index i = 0; i < k; ++i) {
        const T e = Make<T>::eta(in.eta[i]);
        const T a0 = in.a[0] ? Make<T>::aux(in.a[0][i], 0) : zero;
        const T a1 = in.a[1] ? Make<T>::aux(in.a[1][i], 1) : zero;
        T l;
        if constexpr (F == ORDINAL) {
            const int cat = static_cast<int>(in.y[i]);
            l = in.wt[i] == 0 ? zero : in.wt[i] * ordinal_density(fs.link, cat > 1, cat < fs.ncat, e, a0, a1);
        } else {
            l = row_density<F, T>(fs, Obs{in.y[i], in.size[i], in.wt[i]}, e, a0, a1, fs.zi || F == ORDBETA ? Make<T>::aux(in.a[2][i], 2) : zero);
        }
        total += val(l);
        put(l, out, i);
    }
    return total;
}

template <class T> double eval_family(const FamilySpec& fs, const EvalIn& in, Index k, const EvalOut& out) {
    switch (fs.fam) {
#define FGMM_CASE(F) case F: return eval_rows<F, T>(fs, in, k, out);
    FGMM_CASE(GAUSSIAN) FGMM_CASE(BINOMIAL) FGMM_CASE(POISSON) FGMM_CASE(GAMMA) FGMM_CASE(INVGAUSS)
    FGMM_CASE(NB2) FGMM_CASE(NB1) FGMM_CASE(BETA) FGMM_CASE(BETABINOM) FGMM_CASE(STUDENT)
    FGMM_CASE(TRUNC_POISSON) FGMM_CASE(TRUNC_NB2) FGMM_CASE(TRUNC_NB1) FGMM_CASE(TWEEDIE) FGMM_CASE(ORDINAL)
    FGMM_CASE(LOGNORMAL) FGMM_CASE(ORDBETA)
#undef FGMM_CASE
    }
    return std::numeric_limits<double>::quiet_NaN();
}

// The log likelihood of one observation as a polynomial in the predictors with
// var[k] >= 0, where k = 0 is eta and k = 1, 2, 3 are the auxiliary slots.
template <class T> T eval_poly(const FamilySpec& fs, const Obs& o, const double* x, const int* var) {
    T v[4]; for (int k = 0; k < 4; ++k) v[k] = var[k] >= 0 ? T::variable(x[k], var[k]) : Make<T>::cst(x[k]);
    switch (fs.fam) {
#define FGMM_CASE(F) case F: return row_density<F, T>(fs, o, v[0], v[1], v[2], v[3]);
    FGMM_CASE(GAUSSIAN) FGMM_CASE(BINOMIAL) FGMM_CASE(POISSON) FGMM_CASE(GAMMA) FGMM_CASE(INVGAUSS)
    FGMM_CASE(NB2) FGMM_CASE(NB1) FGMM_CASE(BETA) FGMM_CASE(BETABINOM) FGMM_CASE(STUDENT)
    FGMM_CASE(TRUNC_POISSON) FGMM_CASE(TRUNC_NB2) FGMM_CASE(TRUNC_NB1) FGMM_CASE(LOGNORMAL) FGMM_CASE(ORDBETA)
#undef FGMM_CASE
    }
    return bad(v[0]);
}

// Vectorized versions of the two most common models.
inline double fast_logit(const EvalIn& in, Index k, const EvalOut& o, int order) {
    typedef Eigen::Array<double, Eigen::Dynamic, 1, 0, 256, 1> A;
    Eigen::Map<const Eigen::ArrayXd> eta(in.eta, k), y(in.y, k), n(in.size, k);
    const A e = (-eta.abs()).exp();                      // in (0, 1]
    const A q = e / (1 + e);                             // probability of the less likely outcome
    Eigen::Map<const Eigen::ArrayXd> wt(in.wt, k);
    const double ll = (wt * (y * eta - n * (eta.max(0.0) + e.log1p()))).sum();
    if (order == 0) return ll;
    const A p = (eta > 0).select(1 - q, q);
    Eigen::Map<Eigen::ArrayXd> s(o.s, k), w(o.w, k);
    s = wt * (y - n * p);
    w = wt * n * (q * (1 - q));
    if (order == 3) Eigen::Map<Eigen::ArrayXd>(o.dw, k) = w * (1 - 2 * p);
    return ll;
}
inline double fast_poisson(const EvalIn& in, Index k, const EvalOut& o, int order) {
    typedef Eigen::Array<double, Eigen::Dynamic, 1, 0, 256, 1> A;
    Eigen::Map<const Eigen::ArrayXd> eta(in.eta, k), y(in.y, k), wt(in.wt, k);
    const A m = eta.exp();
    const double ll = (wt * (y * eta - m)).sum();
    if (order == 0) return ll;
    Eigen::Map<Eigen::ArrayXd> s(o.s, k), w(o.w, k);
    s = wt * (y - m);
    w = wt * m;
    if (order == 3) Eigen::Map<Eigen::ArrayXd>(o.dw, k) = w;
    return ll;
}

// The same for other common models with a dispersion parameter. Gamma functions that depend only on the parameters are
// computed again only when these change from one row to the next. The derivatives follow from the densities in log_density().
typedef Eigen::Array<double, Eigen::Dynamic, 1, 0, 256, 1> Block;
typedef Eigen::Map<const Eigen::ArrayXd> InMap;
typedef Eigen::Map<Eigen::ArrayXd> OutMap;

// Gamma with log link: l = nu (1 + q - e) + H(log(nu)), nu = wt / phi, e = y / m, q = log(e).
inline bool can_fast_gamma(const EvalIn& in, Index k) { // for a very small variance the generic code is more accurate
    InMap y(in.y, k), a0(in.a[0], k), wt(in.wt, k);
    return y.minCoeff() > 0 && a0.minCoeff() > -9 && wt.minCoeff() > 0 && wt.maxCoeff() < 1e3;
}
inline double fast_gamma(const EvalIn& in, Index k, const EvalOut& o, int order, bool pseudo) {
    InMap y(in.y, k), a0(in.a[0], k), wt(in.wt, k), eta(in.eta, k);
    Block nu = (-a0).exp(), v(k), h(k), h1(k); if (pseudo) v = wt; else { nu *= wt; v.setOnes(); }
    const Block q = y.log() - eta, e = q.exp(), r = nu * (1 + q - e);
    for (Index i = 0; i < k; ++i) {
        if (i && nu[i] == nu[i - 1]) { h[i] = h[i - 1]; h1[i] = h1[i - 1]; continue; }
        const Jet2 t = stirling_rest(Jet2{{std::log(nu[i]), 1, 0}}); h[i] = t.v[0]; h1[i] = t.v[1];
    }
    const double ll = (v * (r + h)).sum();
    if (order == 0) return ll;
    const Block w = v * nu * e;
    OutMap(o.s, k) = v * nu * (e - 1); OutMap(o.w, k) = w;
    if (order == 3) {
        OutMap(o.dw, k) = -w;
        if (o.la[0]) { OutMap(o.la[0], k) = -v * (r + h1); OutMap(o.sa[0], k) = v * nu * (1 - e); OutMap(o.wa[0], k) = -w; }
    }
    return ll;
}
// Negative binomial with log link and variance m + m^2 / theta: with p = m / (m + theta),
// l = -theta log(1 + m / theta) + y log(p) + lgamma(theta + y) - lgamma(theta).
inline double fast_nb2(const EvalIn& in, Index k, const EvalOut& o, int order) {
    InMap y(in.y, k), a0(in.a[0], k), wt(in.wt, k), eta(in.eta, k);
    const Block x = eta - a0, th = a0.exp(), u = (-x.abs()).exp(), c = u / (1 + u);
    const Block soft = u.log1p(), lr = x.max(0.0) + soft;
    Block g(k), g1(k); double t0[64], t1[64], at = std::numeric_limits<double>::quiet_NaN(); bool have[64];
    for (Index i = 0; i < k; ++i) { // gamma functions, stored for small counts
        if (th[i] != at) { at = th[i]; std::fill(have, have + 64, false); }
        const int j = y[i] < 64 ? static_cast<int>(y[i]) : 64; const bool store = j < 64 && j == y[i];
        if (store && have[j]) { g[i] = t0[j]; g1[i] = t1[j]; continue; }
        const Jet2 t = lgamma_diff(Jet2{{at, 1, 0}}, y[i]); g[i] = t.v[0]; g1[i] = t.v[1];
        if (store) { have[j] = true; t0[j] = g[i]; t1[j] = g1[i]; }
    }
    // When p is near one, compute log(p) and the score from the small tail
    // directly. Subtracting (y + theta) * p from y loses precision for large counts.
    const double ll = (wt * (g - th * lr + y * (x.min(0.0) - soft))).sum();
    if (order == 0) return ll;
    const Block p = (x > 0).select(1 - c, c), pq = c * (1 - c), n = y + th;
    const Block score = (x > 0).select(n * c - th, y - n * c);
    OutMap(o.s, k) = wt * score; OutMap(o.w, k) = wt * n * pq;
    if (order == 3) {
        OutMap(o.dw, k) = wt * n * pq * (1 - 2 * p);
        if (o.la[0]) {
            OutMap(o.la[0], k) = wt * (-score - th * lr + th * g1); OutMap(o.sa[0], k) = wt * (n * pq - th * p);
            OutMap(o.wa[0], k) = wt * pq * (th - n * (1 - 2 * p));
        }
    }
    return ll;
}
// t distribution with identity link: with c = wt / (phi nu) and u = c (y - eta)^2,
// l = -((1 + nu) log(1 + u) + log(phi)) / 2 + a function of nu.
inline double fast_student(const EvalIn& in, Index k, const EvalOut& o, int order, bool pseudo) {
    InMap y(in.y, k), a0(in.a[0], k), a1(in.a[1], k), wt(in.wt, k), eta(in.eta, k);
    Block c = (-a0 - a1).exp(), v(k), h(k), h1(k); if (pseudo) v = wt; else { c *= wt; v = (wt > 0).select(Block::Ones(k), 0.0); }
    const Block nu = a1.exp(), r = y - eta, u = c * r * r, L = u.log1p();
    for (Index i = 0; i < k; ++i) {
        if (i && a1[i] == a1[i - 1]) { h[i] = h[i - 1]; h1[i] = h1[i - 1]; continue; }
        const Jet2 t = lgamma_half_rest(Jet2{{a1[i], 1, 0}}); h[i] = t.v[0]; h1[i] = t.v[1];
    }
    const double ll = (v * (h - 0.5 * ((1 + nu) * L + a0))).sum();
    if (order == 0) return ll;
    const Block d = 1 / (1 + u), b = v * c * d, m = (1 + nu) * b, w = m * (1 - u) * d;
    OutMap(o.s, k) = m * r; OutMap(o.w, k) = w;
    if (order == 3) {
        OutMap(o.dw, k) = 2 * m * c * r * (3 - u) * d * d;
        const Block f = (1 + nu) * u * d, sa = -m * r * d, wa = m * (3 * u - 1) * d * d;
        if (o.la[0]) { OutMap(o.la[0], k) = 0.5 * v * (f - 1); OutMap(o.sa[0], k) = sa; OutMap(o.wa[0], k) = wa; }
        if (o.la[1]) { OutMap(o.la[1], k) = v * (h1 - 0.5 * (nu * L - f)); OutMap(o.sa[1], k) = sa + nu * b * r; OutMap(o.wa[1], k) = wa + nu * b * (1 - u) * d; }
    }
    return ll;
}

// order: 0 value, 2 Newton quantities, 3 everything needed for the gradient.
inline double evaluate(const FamilySpec& fs, EvalIn in, Index k, EvalOut out, int order, bool allow_fast = true) {
    const bool log_link = fs.link == LOG, vectorized = (fs.fam == BINOMIAL && fs.link == LOGIT) || (fs.fam == POISSON && log_link) || (fs.fam == NB2 && log_link) ||
        (fs.fam == GAMMA && log_link && can_fast_gamma(in, k)) || (fs.fam == STUDENT && fs.link == IDENTITY);
    if (allow_fast && !fs.zi && k > 0 && vectorized) {
        double ll = 0;
        for (Index r = 0; r < k; r += 256) {
            const Index m = std::min<Index>(256, k - r);
            EvalIn i2 = in; EvalOut o2 = out; const auto skip = [r](double*& x) { if (x) x += r; };
            i2.y += r; i2.size += r; i2.wt += r; i2.eta += r;
            for (int j = 0; j < 3; ++j) { if (i2.a[j]) i2.a[j] += r; skip(o2.la[j]); skip(o2.sa[j]); skip(o2.wa[j]); }
            skip(o2.s); skip(o2.w); skip(o2.dw);
            switch (fs.fam) {
            case BINOMIAL: ll += fast_logit(i2, m, o2, order); break;
            case POISSON:  ll += fast_poisson(i2, m, o2, order); break;
            case NB2:      ll += fast_nb2(i2, m, o2, order); break;
            case GAMMA:    ll += fast_gamma(i2, m, o2, order, fs.pseudo); break;
            default:       ll += fast_student(i2, m, o2, order, fs.pseudo);
            }
        }
        return ll;
    }
    if (order == 0) return eval_family<double>(fs, in, k, out);
    if (order == 2) return eval_family<Jet2>(fs, in, k, out);
    switch (fs.naux()) {
    case 0: return eval_family<Jet<0>>(fs, in, k, out);
    case 1: return eval_family<Jet<1>>(fs, in, k, out);
    case 2: return eval_family<Jet<2>>(fs, in, k, out);
    default: return eval_family<Jet<3>>(fs, in, k, out);
    }
}

} // namespace fgmm
#endif
