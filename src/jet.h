#ifndef TURBOGLMM_JET_H
#define TURBOGLMM_JET_H
// Forward automatic differentiation of a log density l(eta, a_1, ..., a_NA).
//
// Jet<NA> carries the derivatives of a quantity x that the exact gradient of the
// Laplace approximation needs:
//   v[r]    = d^r x / d eta^r,            r = 0, 1, 2, 3
//   d[k][r] = d^(r+1) x / d a_k d eta^r,  r = 0, 1, 2
// Jet2 carries v[0..2] only, which is what a Newton step for the random effects
// needs. The same templated density is also evaluated with plain doubles.
#include <cmath>
#include <limits>

namespace fgmm {

struct Jet2 { double v[3]; };
template <int NA> struct Jet {
    double v[4];
    double d[NA > 0 ? NA : 1][3];
};

// ---- constants and seeds ----
template <class T> struct Make;
template <> struct Make<double> {
    static double cst(double c) { return c; }
    static double eta(double e) { return e; }
    static double aux(double a, int) { return a; }
};
template <> struct Make<Jet2> {
    static Jet2 cst(double c) { return Jet2{{c, 0, 0}}; }
    static Jet2 eta(double e) { return Jet2{{e, 1, 0}}; }
    static Jet2 aux(double a, int) { return cst(a); }
};
template <int NA> struct Make<Jet<NA>> {
    static Jet<NA> cst(double c) { Jet<NA> j{}; j.v[0] = c; return j; }
    static Jet<NA> eta(double e) { Jet<NA> j{}; j.v[0] = e; j.v[1] = 1; return j; }
    static Jet<NA> aux(double a, int k) {
        Jet<NA> j{}; j.v[0] = a; if (k < NA) j.d[k][0] = 1; return j;
    }
};
inline double val(double x) { return x; }
inline double val(const Jet2& x) { return x.v[0]; }
template <int NA> inline double val(const Jet<NA>& x) { return x.v[0]; }

// ---- composition with a scalar function having derivatives f0, f1, f2, f3 ----
inline double chain(double, double f0, double, double, double) { return f0; }
inline Jet2 chain(const Jet2& x, double f0, double f1, double f2, double) {
    return Jet2{{f0, f1 * x.v[1], f2 * x.v[1] * x.v[1] + f1 * x.v[2]}};
}
template <int NA>
inline Jet<NA> chain(const Jet<NA>& x, double f0, double f1, double f2, double f3) {
    Jet<NA> y;
    const double x1 = x.v[1], x2 = x.v[2];
    y.v[0] = f0;
    y.v[1] = f1 * x1;
    y.v[2] = f2 * x1 * x1 + f1 * x2;
    y.v[3] = f3 * x1 * x1 * x1 + 3 * f2 * x1 * x2 + f1 * x.v[3];
    // d y / d a_k = f'(x) * d x / d a_k, with f'(x) expanded in eta
    const double g0 = f1, g1 = f2 * x1, g2 = f3 * x1 * x1 + f2 * x2;
    for (int k = 0; k < NA; ++k) {
        const double* e = x.d[k];
        y.d[k][0] = g0 * e[0];
        y.d[k][1] = g1 * e[0] + g0 * e[1];
        y.d[k][2] = g2 * e[0] + 2 * g1 * e[1] + g0 * e[2];
    }
    return y;
}

// ---- arithmetic ----
inline Jet2 operator+(const Jet2& a, const Jet2& b) {
    return Jet2{{a.v[0] + b.v[0], a.v[1] + b.v[1], a.v[2] + b.v[2]}};
}
inline Jet2 operator*(const Jet2& a, const Jet2& b) {
    return Jet2{{a.v[0] * b.v[0], a.v[1] * b.v[0] + a.v[0] * b.v[1],
                 a.v[2] * b.v[0] + 2 * a.v[1] * b.v[1] + a.v[0] * b.v[2]}};
}
inline Jet2 operator*(double c, const Jet2& a) { return Jet2{{c * a.v[0], c * a.v[1], c * a.v[2]}}; }
inline Jet2 operator+(double c, Jet2 a) { a.v[0] += c; return a; }

template <int NA> inline Jet<NA> operator+(const Jet<NA>& a, const Jet<NA>& b) {
    Jet<NA> y;
    for (int r = 0; r < 4; ++r) y.v[r] = a.v[r] + b.v[r];
    for (int k = 0; k < NA; ++k) for (int r = 0; r < 3; ++r) y.d[k][r] = a.d[k][r] + b.d[k][r];
    return y;
}
template <int NA> inline Jet<NA> operator*(const Jet<NA>& a, const Jet<NA>& b) {
    Jet<NA> y;
    y.v[0] = a.v[0] * b.v[0];
    y.v[1] = a.v[1] * b.v[0] + a.v[0] * b.v[1];
    y.v[2] = a.v[2] * b.v[0] + 2 * a.v[1] * b.v[1] + a.v[0] * b.v[2];
    y.v[3] = a.v[3] * b.v[0] + 3 * a.v[2] * b.v[1] + 3 * a.v[1] * b.v[2] + a.v[0] * b.v[3];
    for (int k = 0; k < NA; ++k) {
        const double *p = a.d[k], *q = b.d[k];
        y.d[k][0] = p[0] * b.v[0] + a.v[0] * q[0];
        y.d[k][1] = p[1] * b.v[0] + p[0] * b.v[1] + a.v[1] * q[0] + a.v[0] * q[1];
        y.d[k][2] = p[2] * b.v[0] + 2 * p[1] * b.v[1] + p[0] * b.v[2]
                  + a.v[2] * q[0] + 2 * a.v[1] * q[1] + a.v[0] * q[2];
    }
    return y;
}
template <int NA> inline Jet<NA> operator*(double c, Jet<NA> a) {
    for (int r = 0; r < 4; ++r) a.v[r] *= c;
    for (int k = 0; k < NA; ++k) for (int r = 0; r < 3; ++r) a.d[k][r] *= c;
    return a;
}
template <int NA> inline Jet<NA> operator+(double c, Jet<NA> a) { a.v[0] += c; return a; }

template <class T> inline T neg(const T& a) { return -1.0 * a; }
template <class T> inline T sub(const T& a, const T& b) { return a + neg(b); }

// ---- elementary functions ----
template <class T> inline T jexp(const T& x) { const double e = std::exp(val(x)); return chain(x, e, e, e, e); }
template <class T> inline T jinv(const T& x) {
    const double i = 1 / val(x), i2 = i * i;
    return chain(x, i, -i2, 2 * i2 * i, -6 * i2 * i2);
}
template <class T> inline T jlog(const T& x) {
    const double i = 1 / val(x);
    return chain(x, std::log(val(x)), i, -i * i, 2 * i * i * i);
}
template <class T> inline T jlog1p(const T& x) {
    const double i = 1 / (1 + val(x));
    return chain(x, std::log1p(val(x)), i, -i * i, 2 * i * i * i);
}
// log(1 + exp(x))
template <class T> inline T log1pexp(const T& x) {
    const double z = val(x);
    const double e = std::exp(-std::fabs(z));
    const double f0 = (z > 0 ? z : 0) + std::log1p(e);
    const double p = z > 0 ? 1 / (1 + e) : e / (1 + e), q = e / ((1 + e) * (1 + e));
    return chain(x, f0, p, q, q * (1 - 2 * p));
}
// log(1 - exp(-x)), x > 0
template <class T> inline T log1mexp(const T& x) {
    const double z = val(x);
    if (!(z > 0)) {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        return chain(x, z == 0 ? -std::numeric_limits<double>::infinity() : nan, nan, nan, nan);
    }
    const double f0 = z < 0.6931471805599453 ? std::log(-std::expm1(-z)) : std::log1p(-std::exp(-z));
    const double q = z > 700 ? 0 : 1 / std::expm1(z);
    return chain(x, f0, q, -q * (1 + q), q * (1 + q) * (1 + 2 * q));
}
// log of the standard normal distribution function
template <class T> inline T logPhi(const T& x) {
    const double z = val(x);
    double f0, r;
    if (z > -30) {
        const double P = 0.5 * std::erfc(-z * 0.7071067811865476);
        f0 = z > 5 ? std::log1p(-0.5 * std::erfc(z * 0.7071067811865476)) : std::log(P);
        r = 0.3989422804014327 * std::exp(-0.5 * z * z) / P;
        const double f2 = -r * (z + r);
        return chain(x, f0, r, f2, -f2 * (z + r) - r * (1 + f2));
    }
    // Asymptotic series; with t = 1 / z^2, Phi(z) = phi(z) / |z| * (1 - t + 3 t^2 - 15 t^3 + ...)
    const double t = 1 / (z * z);
    const double s = 1 - t * (1 - t * (3 - t * (15 - t * 105)));
    f0 = -0.5 * z * z - std::log(-z) - 0.9189385332046727 + std::log(s);
    r = -z / s;
    // z + r and 1 + f2 expanded to avoid cancellation
    const double zr = -(1 / z) * (1 - t * (2 - t * 10));       // z + r(z)
    const double f2 = -1 + t * (1 - t * (6 - t * 50));
    return chain(x, f0, r, f2, -f2 * zr - r * (1 + f2));
}

// lgamma, digamma, trigamma, tetragamma at x > 0: recurrence to x >= 14, then
// the asymptotic (Stirling) series.
inline void lgamma_derivs(double x, double f[4]) {
    double s0 = 1, l0 = 0, s1 = 0, s2 = 0, s3 = 0;
    while (x < 14) {
        const double i = 1 / x;
        s0 *= x; if (s0 > 1e200) { l0 += std::log(s0); s0 = 1; }
        s1 += i; s2 += i * i; s3 += i * i * i;
        x += 1;
    }
    l0 += std::log(s0);
    const double i = 1 / x, t = i * i, L = std::log(x);
    f[0] = (x - 0.5) * L - x + 0.9189385332046727
         + i * (1.0 / 12 - t * (1.0 / 360 - t * (1.0 / 1260 - t * (1.0 / 1680 - t * (1.0 / 1188 - t * 691.0 / 360360))))) - l0;
    f[1] = L - 0.5 * i - t * (1.0 / 12 - t * (1.0 / 120 - t * (1.0 / 252 - t * (1.0 / 240 - t * (1.0 / 132 - t * 691.0 / 32760))))) - s1;
    f[2] = i + 0.5 * t + i * t * (1.0 / 6 - t * (1.0 / 30 - t * (1.0 / 42 - t * (1.0 / 30 - t * (5.0 / 66 - t * 691.0 / 2730))))) + s2;
    f[3] = -t - i * t - t * t * (0.5 - t * (1.0 / 6 - t * (1.0 / 6 - t * (0.3 - t * (5.0 / 6 - t * 691.0 / 210))))) - 2 * s3;
}
template <class T> inline T jlgamma(const T& x) {
    double f[4]; lgamma_derivs(val(x), f);
    return chain(x, f[0], f[1], f[2], f[3]);
}
template <> inline double jlgamma<double>(const double& x) { double f[4]; lgamma_derivs(x, f); return f[0]; }

// As a dispersion parameter approaches a limit (a negative binomial that approaches the Poisson
// distribution, a t distribution with many degrees of freedom, a small residual variance), densities
// contain differences of gamma functions with large arguments. The difference is of moderate size and
// each term is not, so that subtraction would lose all digits. The functions below contain only
// what remains after the large terms have been removed algebraically.

// x log(x) - x - lgamma(x) as a function of l = log(x). For large x it is log(x / (2 pi)) / 2 minus
// the Stirling series.
template <class T> inline T stirling_rest(const T& l) {
    const double L = val(l), x = std::exp(L);
    if (x < 14) {
        double g[4]; lgamma_derivs(x, g);
        const double h1 = x * (L - g[1]), h2 = h1 + x - x * x * g[2];
        return chain(l, x * L - x - g[0], h1, h2, h2 + x - 2 * x * x * g[2] - x * x * x * g[3]);
    }
    static const double c[6] = {1.0 / 12, -1.0 / 360, 1.0 / 1260, -1.0 / 1680, 1.0 / 1188, -691.0 / 360360};
    double r[4] = {0, 0, 0, 0}, u = 1 / x; const double u2 = u * u;
    for (int k = 0; k < 6; ++k, u *= u2) { double w = c[k] * u; for (int m = 0; m < 4; ++m, w *= -(2 * k + 1)) r[m] += w; }
    return chain(l, 0.5 * L - 0.9189385332046727 - r[0], 0.5 - r[1], -r[2], -r[3]);
}
// lgamma((1 + x) / 2) - lgamma(x / 2) - log(x) / 2 as a function of l = log(x), with the limit -log(2) / 2
template <class T> inline T lgamma_half_rest(const T& l) {
    const double L = val(l), x = std::exp(L);
    if (x < 30) {
        double a[4], b[4]; lgamma_derivs(0.5 * (1 + x), a); lgamma_derivs(0.5 * x, b);
        const double h = 0.5 * x, d1 = h * (a[1] - b[1]), d2 = h * h * (a[2] - b[2]), d3 = h * h * h * (a[3] - b[3]);
        return chain(l, a[0] - b[0] - 0.5 * L, d1 - 0.5, d1 + d2, d1 + 3 * d2 + d3);
    }
    static const double c[5] = {-0.25, 1.0 / 24, -1.0 / 20, 17.0 / 112, -31.0 / 36};
    double r[4] = {-0.34657359027997264, 0, 0, 0}, u = 1 / x; const double u2 = u * u;
    for (int k = 0; k < 5; ++k, u *= u2) { double w = c[k] * u; for (int m = 0; m < 4; ++m, w *= -(2 * k + 1)) r[m] += w; }
    return chain(l, r[0], r[1], r[2], r[3]);
}
// 1 + x - exp(x), which is close to -x^2 / 2 for small x
template <class T> inline T exp_rest(const T& x) { const double m = std::expm1(val(x)); return chain(x, val(x) - m, -m, -1 - m, -1 - m); }

// lgamma(x + y) - lgamma(x) for a fixed y >= 0. For the small whole numbers that
// are typical of counts this is a sum of logarithms without cancellation.
template <class T> inline T lgamma_diff(const T& x, double y) {
    const double z = val(x);
    if (y == 0) return Make<T>::cst(0);
    if (y <= 40 && y == std::floor(y)) {
        double p = 1, f0 = 0, f1 = 0, f2 = 0, f3 = 0;
        for (int k = 0; k < static_cast<int>(y); ++k) {
            const double a = z + k, i = 1 / a;
            p *= a; if (p > 1e200 || p < 1e-200) { f0 += std::log(p); p = 1; }
            f1 += i; f2 -= i * i; f3 += 2 * i * i * i;
        }
        return chain(x, f0 + std::log(p), f1, f2, f3);
    }
    if (z < 15) {
        double a[4], b[4]; lgamma_derivs(z + y, a); lgamma_derivs(z, b);
        return chain(x, a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]);
    }
    // as in fastglm's nb_theta.h, with derivatives in the same form
    const auto r = [](double u) {
        const double u2 = 1 / (u * u);
        return (1.0 / 12 - u2 * (1.0 / 360 - u2 * (1.0 / 1260 - u2 * (1.0 / 1680 - u2 / 1188)))) / u;
    };
    const double f0 = (z - 0.5) * std::log1p(y / z) + y * std::log(z + y) - y + r(z + y) - r(z);
    const double i = 1 / z, j = 1 / (z + y), t = i * i, s = j * j;
    const double di = -y * i * j, dt = di * (i + j); // 1 / (z + y) - 1 / z and the same for the squares
    const auto r1 = [](double t) { return t * (1.0 / 12 - t * (1.0 / 120 - t * (1.0 / 252 - t * (1.0 / 240 - t * (1.0 / 132 - t * 691.0 / 32760))))); };
    const auto r2 = [](double i, double t) { return i * t * (1.0 / 6 - t * (1.0 / 30 - t * (1.0 / 42 - t * (1.0 / 30 - t * (5.0 / 66 - t * 691.0 / 2730))))); };
    const auto r3 = [](double i, double t) { return i * t + t * t * (0.5 - t * (1.0 / 6 - t * (1.0 / 6 - t * (0.3 - t * (5.0 / 6 - t * 691.0 / 210))))); };
    const double f1 = std::log1p(y / z) - 0.5 * di - (r1(s) - r1(t));
    const double f2 = di + 0.5 * dt + (r2(j, s) - r2(i, t));
    const double f3 = -dt - (r3(j, s) - r3(i, t));
    return chain(x, f0, f1, f2, f3);
}

} // namespace fgmm
#endif
