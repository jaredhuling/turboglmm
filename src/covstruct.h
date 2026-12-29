#ifndef TURBOGLMM_COVSTRUCT_H
#define TURBOGLMM_COVSTRUCT_H
// Covariance structures. A random-effects term with k coefficients per level has
// covariance Lambda Lambda', where the lower triangular k x k matrix Lambda is a
// smooth function of unconstrained parameters. For a reduced-rank term (RR), Lambda is k x d with d < k
// and zeros above the diagonal, so the k coefficients of a level depend on d random effects.
//
// Standard deviations of us, diag, homdiag and of the structures with one common
// standard deviation are signed: Lambda and -Lambda give the same model, so a
// variance of zero is an ordinary interior point of a smooth function and
// singular fits need no constraints. Structures with several standard
// deviations and a structured correlation use the log scale.
#include "apple_products.h"
#include <complex>
#include <string>
#include <vector>

namespace fgmm {

enum Cov { US = 0, DIAG, HOMDIAG, CS, HOMCS, AR1, HETAR1, TOEP, HOMTOEP, EXPO, GAUS, FIXED, POSITION, RR };

struct CovTerm {
    int type = US, k = 1;
    int factor = 0, col = 0;  // position inside the factor block
    int zcol = 0;             // first column of the design; differs from col after a reduced-rank term
    int start = 0;            // first parameter in theta
    Eigen::MatrixXd extra;    // distances (EXPO, GAUS), fixed Cholesky factor (FIXED), or the rank (RR)
    int rank() const { return type == RR ? static_cast<int>(extra(0, 0)) : k; } // columns of Lambda

    int npar() const {
        switch (type) {
        case US: return k * (k + 1) / 2;
        case DIAG: return k;
        case HOMDIAG: case FIXED: return 1;
        case CS: case HETAR1: return k + (k > 1);
        case HOMCS: case AR1: return 1 + (k > 1);
        case TOEP: return k + (k - 1);
        case HOMTOEP: return 1 + (k - 1);
        case EXPO: case GAUS: case POSITION: return 2; // for POSITION see position.h
        case RR: { const int d = rank(); return k * d - d * (d - 1) / 2; }
        }
        return 0;
    }
    bool homogeneous() const { return type != CS && type != HETAR1 && type != TOEP; }

    template <class S> bool build(const S* th, Eigen::Matrix<S, Eigen::Dynamic, Eigen::Dynamic>& L) const {
        typedef Eigen::Matrix<S, Eigen::Dynamic, Eigen::Dynamic> Mat;
        const int d = rank(); L = Mat::Zero(k, d);
        if (type == US || type == RR) {
            int m = 0;
            for (int c = 0; c < d; ++c) for (int r = c; r < k; ++r) L(r, c) = th[m++];
            return true;
        }
        if (type == DIAG) { for (int c = 0; c < k; ++c) L(c, c) = th[c]; return true; }
        if (type == HOMDIAG) { for (int c = 0; c < k; ++c) L(c, c) = th[0]; return true; }
        if (type == POSITION) { L.setIdentity(); return true; }
        if (type == FIXED) { L = extra.cast<S>() * th[0]; return true; }
        const bool hom = homogeneous();
        const S* rp = th + (hom ? 1 : k);
        Mat R = Mat::Identity(k, k);
        if (k > 1) {
            if (type == CS || type == HOMCS) {
                // rho in (-1 / (k - 1), 1), with rho = 0 at parameter value 0
                const double lo = -1.0 / (k - 1);
                const S rho = lo + (1 - lo) / (1.0 + double(k - 1) * std::exp(-rp[0]));
                for (int c = 0; c < k; ++c) for (int r = 0; r < k; ++r) if (r != c) R(r, c) = rho;
            } else if (type == AR1 || type == HETAR1) {
                const S rho = std::tanh(rp[0]);
                std::vector<S> pw(k, S(1));
                for (int m = 1; m < k; ++m) pw[m] = pw[m - 1] * rho;
                for (int c = 0; c < k; ++c) for (int r = 0; r < k; ++r) R(r, c) = pw[std::abs(r - c)];
            } else if (type == TOEP || type == HOMTOEP) {
                // Partial autocorrelations in (-1, 1) map to every positive definite
                // Toeplitz correlation matrix (Levinson recursion).
                std::vector<S> ac(k, S(1)), ph(k, S(0)), old(k, S(0));
                S v = 1.0;
                for (int m = 1; m < k; ++m) {
                    const S pc = std::tanh(rp[m - 1]);
                    S a = pc * v;
                    for (int j = 1; j < m; ++j) a += ph[j] * ac[m - j];
                    ac[m] = a;
                    old = ph; ph[m] = pc;
                    for (int j = 1; j < m; ++j) ph[j] = old[j] - pc * old[m - j];
                    v *= (1.0 - pc * pc);
                }
                for (int c = 0; c < k; ++c) for (int r = 0; r < k; ++r) R(r, c) = ac[std::abs(r - c)];
            } else {
                const S rate = std::exp(-rp[0]);
                for (int c = 0; c < k; ++c) for (int r = 0; r < k; ++r) if (r != c) {
                    const S u = extra(r, c) * rate;
                    R(r, c) = std::exp(type == EXPO ? -u : -u * u);
                }
            }
        }
        // Cholesky factor of R, written out so that it also runs on complex steps
        for (int c = 0; c < k; ++c) {
            S d = R(c, c);
            for (int m = 0; m < c; ++m) d -= L(c, m) * L(c, m);
            if (!(std::real(d) > 1e-12)) d += 1e-10;
            if (!(std::real(d) > 0)) return false;
            const S l = std::sqrt(d);
            L(c, c) = l;
            if (c + 1 < k) {
                Eigen::Matrix<S, Eigen::Dynamic, 1> x = R.col(c).tail(k - c - 1);
                if (c > 0) x.noalias() -= L.block(c + 1, 0, k - c - 1, c) * L.row(c).head(c).transpose();
                L.col(c).tail(k - c - 1) = x / l;
            }
        }
        for (int r = 0; r < k; ++r) L.row(r) *= hom ? th[0] : std::exp(th[r]);
        return true;
    }

    // Adds sum_{rc} G(r, c) dLambda(r, c) / d theta_m to grad[m].
    void chain(const double* th, const Eigen::MatrixXd& G, double* grad) const {
        if (type == POSITION) return;
        if (type == US || type == RR) {
            int m = 0;
            for (int c = 0; c < rank(); ++c) for (int r = c; r < k; ++r) grad[m++] += G(r, c);
            return;
        }
        if (type == DIAG) { for (int c = 0; c < k; ++c) grad[c] += G(c, c); return; }
        if (type == HOMDIAG) { grad[0] += G.trace(); return; }
        if (type == FIXED) {
            grad[0] += extra.triangularView<Eigen::Lower>().toDenseMatrix().cwiseProduct(G).sum();
            return;
        }
        // exact derivatives by complex steps
        typedef std::complex<double> C;
        const int np = npar();
        Eigen::Matrix<C, Eigen::Dynamic, Eigen::Dynamic> L;
        std::vector<C> z(np);
        for (int m = 0; m < np; ++m) {
            for (int j = 0; j < np; ++j) z[j] = C(th[j], j == m ? 1e-30 : 0.0);
            if (!build(z.data(), L)) { grad[m] = std::numeric_limits<double>::quiet_NaN(); continue; }
            grad[m] += L.imag().cwiseProduct(G).sum() * 1e30;
        }
    }
};

} // namespace fgmm
#endif
