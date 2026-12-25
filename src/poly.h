#ifndef TURBOGLMM_POLY_H
#define TURBOGLMM_POLY_H
// Truncated multivariate Taylor polynomials: the value and all partial derivatives
// up to order DEG (1, 2, or 3) of a quantity in NV variables. Used when random effects enter
// more than one linear predictor. The densities in families.h are templates that
// also accept this type.
//
// Monomials are ordered by degree: 1, x_a, x_a x_b (a <= b), x_a x_b x_c (a <= b <= c).
#include "jet.h"

namespace fgmm {

constexpr int poly_size(int nv, int deg) { // choose(nv + deg, deg)
    int x = 1; for (int i = 1; i <= deg; ++i) x = x * (nv + i) / i; return x;
}
constexpr int index2(int nv, int a, int b) { // a <= b
    int k = 1 + nv; for (int i = 0; i < a; ++i) k += nv - i; return k + b - a;
}
constexpr int index3(int nv, int a, int b, int c) { // a <= b <= c
    int k = poly_size(nv, 2);
    for (int i = 0; i < a; ++i) k += (nv - i) * (nv - i + 1) / 2;
    for (int i = a; i < b; ++i) k += nv - i;
    return k + c - b;
}

// All products (i, j) -> k of nonconstant monomials whose degree is at most DEG.
template <int NV, int DEG> struct PolyTable {
    static constexpr int N = poly_size(NV, DEG);
    int i[N * N] = {}, j[N * N] = {}, k[N * N] = {}, n = 0;
    constexpr void add(int a, int b, int c) { i[n] = a; j[n] = b; k[n] = c; ++n; }
    constexpr PolyTable() {
        if (DEG > 1) for (int a = 0; a < NV; ++a) for (int b = 0; b < NV; ++b)
            add(1 + a, 1 + b, a <= b ? index2(NV, a, b) : index2(NV, b, a));
        if (DEG > 2) for (int a = 0; a < NV; ++a) for (int b = 0; b < NV; ++b) for (int c = b; c < NV; ++c) {
            const int lo = a < b ? a : b, hi = a > c ? a : c, mid = a + b + c - lo - hi;
            add(1 + a, index2(NV, b, c), index3(NV, lo, mid, hi));
            add(index2(NV, b, c), 1 + a, index3(NV, lo, mid, hi));
        }
    }
};

template <int NV, int DEG> struct Poly {
    static constexpr int N = poly_size(NV, DEG);
    static constexpr PolyTable<NV, DEG> tab{};
    double c[N];
    static Poly variable(double x, int v) { Poly p{}; p.c[0] = x; p.c[1 + v] = 1; return p; }
    double d1(int a) const { return c[1 + a]; }
    double d2(int a, int b) const { return a == b ? 2 * c[index2(NV, a, a)] : c[a < b ? index2(NV, a, b) : index2(NV, b, a)]; }
    double d3(int a, int b, int e) const {
        const int lo = std::min(a, std::min(b, e)), hi = std::max(a, std::max(b, e)), mid = a + b + e - lo - hi;
        const double f = lo == hi ? 6 : (lo == mid || mid == hi) ? 2 : 1;
        return f * c[index3(NV, lo, mid, hi)];
    }
};
template <int NV, int DEG> struct Make<Poly<NV, DEG>> {
    static Poly<NV, DEG> cst(double x) { Poly<NV, DEG> p{}; p.c[0] = x; return p; }
};
template <int NV, int DEG> inline double val(const Poly<NV, DEG>& x) { return x.c[0]; }
template <int NV, int DEG> inline Poly<NV, DEG> operator+(Poly<NV, DEG> a, const Poly<NV, DEG>& b) {
    for (int i = 0; i < a.N; ++i) a.c[i] += b.c[i];
    return a;
}
template <int NV, int DEG> inline Poly<NV, DEG> operator*(double x, Poly<NV, DEG> a) {
    for (int i = 0; i < a.N; ++i) a.c[i] *= x;
    return a;
}
template <int NV, int DEG> inline Poly<NV, DEG> operator+(double x, Poly<NV, DEG> a) { a.c[0] += x; return a; }
template <int NV, int DEG> inline Poly<NV, DEG> operator*(const Poly<NV, DEG>& a, const Poly<NV, DEG>& b) {
    typedef Poly<NV, DEG> T; T r;
    r.c[0] = a.c[0] * b.c[0];
    for (int i = 1; i < T::N; ++i) r.c[i] = a.c[0] * b.c[i] + a.c[i] * b.c[0];
    for (int t = 0; t < T::tab.n; ++t) r.c[T::tab.k[t]] += a.c[T::tab.i[t]] * b.c[T::tab.j[t]];
    return r;
}
// f(x) = f0 + d (f1 + d (f2 / 2 + d f3 / 6)), d = x - value(x)
template <int NV, int DEG> inline Poly<NV, DEG> chain(const Poly<NV, DEG>& x, double f0, double f1, double f2, double f3) {
    Poly<NV, DEG> d = x; d.c[0] = 0;
    Poly<NV, DEG> r;
    if (DEG == 1) { r = f1 * d; r.c[0] = f0; return r; }
    if (DEG > 2) { r = (f3 / 6) * d; r.c[0] = 0.5 * f2; r = r * d; } else r = (0.5 * f2) * d;
    r.c[0] = f1;
    r = r * d; r.c[0] = f0;
    return r;
}

} // namespace fgmm
#endif
