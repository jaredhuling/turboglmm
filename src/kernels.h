#ifndef TURBOGLMM_KERNELS_H
#define TURBOGLMM_KERNELS_H
// Correlation as a function of u = distance / range. The derivative is with respect to -log(u), that is,
// with respect to the logarithm of the range.
#include <cmath>
namespace fgmm {
enum Kernel { K_EXP = 0, K_GAU, K_MAT3, K_MAT5 }; // the last two are Matern with smoothness 3/2 and 5/2
inline double kernel(int type, double u) {
    switch (type) {
    case K_EXP: return std::exp(-u);
    case K_GAU: return std::exp(-u * u);
    case K_MAT3: { const double a = std::sqrt(3.0) * u; return (1 + a) * std::exp(-a); }
    default: { const double a = std::sqrt(5.0) * u; return (1 + a + a * a / 3) * std::exp(-a); }
    }
}
inline double kernel_deriv(int type, double u) {
    switch (type) {
    case K_EXP: return u * std::exp(-u);
    case K_GAU: return 2 * u * u * std::exp(-u * u);
    case K_MAT3: { const double a = std::sqrt(3.0) * u; return a * a * std::exp(-a); }
    default: { const double a = std::sqrt(5.0) * u; return a * a * (1 + a) / 3 * std::exp(-a); }
    }
}
}
#endif
