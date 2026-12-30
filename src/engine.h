#ifndef TURBOGLMM_ENGINE_H
#define TURBOGLMM_ENGINE_H
// Laplace approximation of a generalized linear mixed model, its exact gradient,
// and the matrix computations behind both.
//
// Model: eta = offset + X beta + sum_f Z_f b_f, b_f = Lambda_f u_f, u ~ N(0, I),
// where f runs over distinct grouping factors and Lambda_f is block diagonal
// with the same K_f x K_f lower triangular block for every level.
//
// Write p(u) = -loglik(u) + u'u / 2 and T = Z Lambda (rows t_i). At the
// minimizer of p, with w_i = -d^2 l_i / d eta_i^2 (observed information),
//     -log L  ~=  p(u) + log det(H) / 2,   H = T' W T + I.
// With `border` set, beta is integrated out together with u under a flat prior
// (restricted maximum likelihood; for non-Gaussian models its Laplace version).
//
// Factorization. Factor 0 is the factor eliminated first. Its part of H is block
// diagonal, H = [A B'; B D], so only the Schur complement S = D - B A^{-1} B' for
// the remaining factors needs a general Cholesky factorization, dense or sparse
// depending on its fill. Rows of the data are sorted by the levels of factor 0.
#include "covstruct.h"
#include "fixed_design.h"
#include "families.h"
#include "kernels.h"
#include "parallel.h"
#include <algorithm>
#include <cstdint>

namespace fgmm {

// Operations of one factorization above which the iterative solver is used, and the factor
// by which an operation is cheaper in the dense than in the sparse factorization.
const double kIterative = 1.3e9, kDense = 55; // about one minute for a whole fit on one thread
typedef Eigen::MatrixXd Mat;
typedef Eigen::VectorXd Vec;
typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> RMat;
typedef Eigen::SparseMatrix<double> SpMat;
const double kInf = std::numeric_limits<double>::infinity();

typedef Eigen::SimplicialLLT<SpMat, Eigen::Lower, Eigen::AMDOrdering<int>> SparseLLT;

// Entries of each column of the Cholesky factor of a symmetric matrix, given the pattern of its
// lower triangle, with the ordering that SparseLLT uses. Found from the elimination tree in time proportional
// to the number of entries, without storing them.
inline std::vector<double> factor_columns(const SpMat& lower) {
    const int n = static_cast<int>(lower.cols());
    Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic, int> inverse;
    Eigen::AMDOrdering<int>()(lower.selfadjointView<Eigen::Lower>(), inverse);
    const auto& old = inverse.indices(); std::vector<int> place(n); // position of each row in the new order
    for (int k = 0; k < n; ++k) place[old.size() ? old[k] : k] = k;
    std::vector<int> start(n + 1, 0), left; // for each new row, the new columns to its left
    for (int c = 0; c < n; ++c) for (SpMat::InnerIterator it(lower, c); it; ++it) if (it.row() != c) ++start[std::max(place[c], place[it.row()]) + 1];
    for (int k = 0; k < n; ++k) start[k + 1] += start[k];
    left.resize(start[n]); std::vector<int> at(start.begin(), start.end() - 1);
    for (int c = 0; c < n; ++c) for (SpMat::InnerIterator it(lower, c); it; ++it) if (it.row() != c) { const int a = place[c], b = place[it.row()]; left[at[std::max(a, b)]++] = std::min(a, b); }
    std::vector<int> parent(n, -1), seen(n, -1); std::vector<double> count(n, 1);
    for (int k = 0; k < n; ++k) { // row k has an entry in each column on the paths from its columns up to k
        seen[k] = k;
        for (int p = start[k]; p < start[k + 1]; ++p) for (int c = left[p]; seen[c] != k; c = parent[c]) { if (parent[c] < 0) parent[c] = k; ++count[c]; seen[c] = k; }
    }
    return count;
}
const int kBig = 12; // block size above which matrix products replace scalar loops

struct Factor {
    int m = 0, K = 0, Kc = 0;    // Kc: columns with a covariance matrix common to all levels; see position.h
    int Kz = 0, Kzc = 0;         // columns of Z, and those that belong to the Kc columns; Kz > K with reduced-rank terms
    Index off = 0;               // offset of the coefficients among factors 1, 2, ...
    std::vector<int> lev;        // level of each row
    RMat Z;                      // n x Kz
    std::vector<double> T;       // n x K, row-major, Z Lambda
    std::vector<int> pos;        // position of the level inside R_j (factors 1, ...)
    std::vector<int> optr, obs;  // rows by level (factors 1, ...)
    Mat Lambda;                  // Kz x K, the identity in the columns after Kc
    std::vector<int> lo, hi;     // rows of the nonzero elements of each column of Lambda
    int owner = -1;              // factor that has the coefficients of this one, or -1 if it has its own; see struct Problem
    SpMat Q;                     // inverse covariance matrix of u between the levels, or empty for the identity; K = 1. See below
};

// Random effects in several linear predictors. Let predictor 0 be eta and let parts[d - 1]
// be the auxiliary slot of predictor d = 1, ..., D - 1. If observation i has the matrix M of
// negative second derivatives in its D predictors, whose random parts are g_d'u, then
//   sum_{d,e} M_de g_d g_e' = sum_d (M_dd - sum_{e != d} M_de) g_d g_d'
//                             + sum_{d < e} M_de (g_d + g_e)(g_d + g_e)'.
// Every observation therefore becomes D + D(D - 1)/2 rows with fixed designs g_d and
// g_d + g_e and scalar weights, and all matrix computations are those of the model with one
// predictor. Such weights can be negative although M is positive definite.
//
// Known inverse covariance matrix between the levels of a factor. With b = sigma u and u ~ N(0, Q^{-1}),
//   -log L ~= -loglik(u) + u'Q u / 2 + log det(H) / 2 - log det(Q) / 2,   H = T'WT + Q.
// H has the nonzero pattern of Q and of the rows of the data. Factor 0 has a block diagonal H and cannot have such
// a matrix. The model therefore receives a first factor without coefficients in the model (`hidden`), with one level for each combination
// of the levels of the other factors. Its rows of T are zero, so that u = 0 and its part of H is the identity.
//
// Multiple membership. If a row belongs to the levels l_1, ..., l_r with weights a_1, ..., a_r, its predictor contains
// sum_s a_s z'b_{l_s}. This is the model with r factors that have the levels l_s, the designs a_s z, and the same coefficients.
// The first of these factors has the coefficients, and `owner` of the others, which follow it, is its index. A row with fewer levels repeats
// one of them with weight zero. Levels of such a factor occur together in a row, so that it cannot be factor 0.
struct Problem {
    Index n = 0; int p = 0;      // rows of the designs of eta and the random effects
    Index nobs = 0;              // observations; n = nobs * nrow
    int D = 1, nrow = 1;
    std::vector<int> parts;
    std::vector<std::vector<int>> part; // predictor of each column of each factor
    double max_sd = 8;           // see wall()
    double max_gb = 16;          // memory allowed for the system of the crossed factors
    bool hidden = false;         // is factor 0 the one described above?
    int solver = 0;              // 0: by predicted time and memory, 1: direct, 2: iterative
    Vec y, size, wt, offset;
    RMat X; SparseRows Xs;       // the design of the fixed effects is one of the two; see fixed_design.h
    double logdet_x = 0;         // log |d beta / d beta_internal|, for REML
    FamilySpec fs;
    Mat Ad, Az;                  // designs of the dispersion and zero-inflation models
    Vec ad_known;                // known part of the log dispersion, or empty
    std::vector<Factor> fac;
    std::vector<CovTerm> terms;
    bool positions = false;      // are there terms of type POSITION?
    int ntheta = 0;
    double beta_prec = 0;        // optional normal prior on the coefficients marked in beta_pen
    Vec beta_pen;
    double cov_shape = 0;        // optional boundary-avoiding penalty on Lambda
    double soft = 0;             // factor of the penalty in soft_penalty(), 0 for none
    double constant = 0;
    double extra_rows = 0;       // rows removed by compress_gaussian()
    // Survey weights. With one grouping factor, `cw` holds the weight of each level, which
    // multiplies the log of its integral in agq(); `wt` holds the weights within levels.
    // With nested factors, ordered from the innermost to the outermost, `wt` holds the products
    // of the weights of an observation at all stages, and `omega` the product of the weights of a level and
    // of the levels that contain it, for each random effect. The columns of Z are divided by the square
    // roots of omega. With u = sqrt(omega) v, the sum of the weighted log densities
    //   sum_i wt_i l_i - sum_b omega_b |v_b|^2 / 2
    // then has the form that find_mode() maximizes, and the Laplace approximation of the nested integrals
    // differs only in the log determinant, sum_b omega_b log|D_b| for the pivots D_b of the
    // block Cholesky decomposition of H. Its derivative is tr(M dH) with
    // M = L^{-T} Omega L^{-1}, which replaces H^{-1} = L^{-T} L^{-1} in selected_inverse().
    Vec cw, omega;
    int nthread = 1;
};

// Gaussian model with identity link and one residual variance. Take the c rows
// that share all grouping levels, scaled by the square roots of their weights, and
// the QR decomposition of their [Z X y]. Multiplication by the orthogonal factor
// leaves independent errors with the same variance, and all rows after the first
// k = ncol[Z X y] become zero rows of Z, X, and y. Those contribute
// -(log(2 pi) + log sigma^2) / 2 each and are only counted. The likelihood is
// unchanged for every parameter value. Rows must be sorted by factor 0.
inline void compress_gaussian(Problem& P, int nthread) {
    const int F = static_cast<int>(P.fac.size());
    if (F == 0 || P.positions || P.fs.multi || !P.fs.constant_weight() || P.Ad.cols() != 1 || P.n < 2) return;
    if ((P.Ad.col(0).array() != P.Ad(0, 0)).any() || !(P.wt.minCoeff() > 0)) return;
    int k = P.p + 1; for (const auto& f : P.fac) k += f.Kz;
    std::vector<int> ord(P.n);
    for (Index i = 0; i < P.n; ++i) ord[i] = static_cast<int>(i);
    const auto same = [&](int x, int y) { for (const auto& f : P.fac) if (f.lev[x] != f.lev[y]) return false; return true; };
    if (F > 1) for (Index b = 0; b < P.n;) { // order the rows of a level of factor 0 by the other factors
        Index e = b; while (e < P.n && P.fac[0].lev[e] == P.fac[0].lev[b]) ++e;
        std::sort(ord.begin() + b, ord.begin() + e, [&](int x, int y) {
            for (int f = 1; f < F; ++f) if (P.fac[f].lev[x] != P.fac[f].lev[y]) return P.fac[f].lev[x] < P.fac[f].lev[y];
            return x < y; });
        b = e;
    }
    std::vector<Index> cell(1, 0), out(1, 0);
    for (Index i = 1; i <= P.n; ++i) if (i == P.n || !same(ord[i], ord[i - 1])) {
        const Index c = i - cell.back(); cell.push_back(i); out.push_back(out.back() + std::min<Index>(c, k));
    }
    const Index m = cell.size() - 1, n2 = out.back();
    if (n2 > 0.6 * P.n) return;
    Problem Q = P;
    Q.n = Q.nobs = n2; Q.y.resize(n2); Q.size = Vec::Ones(n2); Q.wt = Vec::Ones(n2); Q.offset = Vec::Zero(n2);
    Q.X.resize(n2, P.p); Q.Ad = Mat::Constant(n2, 1, P.Ad(0, 0));
    for (auto& f : Q.fac) { f.lev.assign(n2, 0); f.Z.resize(n2, f.Kz); }
    parallel_chunks(m, std::max<Index>(1, m / 256), nthread, [&](Index b, Index e, int) {
        std::vector<double> buf;
        for (Index j = b; j < e; ++j) {
            const Index c = cell[j + 1] - cell[j], r = out[j + 1] - out[j];
            buf.resize(c * k);
            for (Index i = 0; i < c; ++i) {
                const int o = ord[cell[j] + i]; const double w = std::sqrt(P.wt[o]); int col = 0;
                for (const auto& f : P.fac) for (int a = 0; a < f.Kz; ++a) buf[i + c * col++] = w * f.Z(o, a);
                for (int a = 0; a < P.p; ++a) buf[i + c * col++] = w * P.X(o, a);
                buf[i + c * col] = w * (P.y[o] - P.offset[o]);
            }
            for (int a = 0; a < k && a < c - 1 && c > k; ++a) { // Householder reflections
                double* x = buf.data() + c * a; double t = 0;
                for (Index i = a + 1; i < c; ++i) t += x[i] * x[i];
                if (t == 0) continue;
                const double nrm = std::sqrt(x[a] * x[a] + t), al = x[a] > 0 ? -nrm : nrm, v0 = x[a] - al, beta = 2 / (v0 * v0 + t);
                for (int g = a + 1; g < k; ++g) {
                    double* z = buf.data() + c * g; double d = v0 * z[a];
                    for (Index i = a + 1; i < c; ++i) d += x[i] * z[i];
                    d *= beta; z[a] -= d * v0;
                    for (Index i = a + 1; i < c; ++i) z[i] -= d * x[i];
                }
                x[a] = al; for (Index i = a + 1; i < c; ++i) x[i] = 0;
            }
            for (Index i = 0; i < r; ++i) {
                const Index t = out[j] + i; int col = 0;
                for (int f = 0; f < F; ++f) { Q.fac[f].lev[t] = P.fac[f].lev[ord[cell[j]]]; for (int a = 0; a < Q.fac[f].Kz; ++a) Q.fac[f].Z(t, a) = buf[i + c * col++]; }
                for (int a = 0; a < P.p; ++a) Q.X(t, a) = buf[i + c * col++];
                Q.y[t] = buf[i + c * col];
            }
        }
    });
    Q.extra_rows = double(P.n - n2);
    Q.constant += 0.5 * P.wt.array().log().sum() - 0.9189385332046727 * Q.extra_rows;
    P = std::move(Q);
}

// Expands the rows as described at struct Problem. part[f][c] is the predictor of
// column c of the design of factor f.
inline void expand_rows(Problem& P, const std::vector<std::vector<int>>& part) {
    P.part = part;
    P.D = 1 + static_cast<int>(P.parts.size()); P.nrow = P.D * (P.D + 1) / 2; P.fs.multi = true;
    std::vector<std::vector<char>> has; // predictors of each kind of row
    for (int d = 0; d < P.D; ++d) { std::vector<char> h(P.D, 0); h[d] = 1; has.push_back(h); }
    for (int d = 0; d < P.D; ++d) for (int e = d + 1; e < P.D; ++e) { std::vector<char> h(P.D, 0); h[d] = h[e] = 1; has.push_back(h); }
    const Index N = P.nobs * P.nrow;
    RMat X = RMat::Zero(N, P.p); Vec off = Vec::Zero(N);
    for (Index i = 0; i < P.nobs; ++i) for (int r = 0; r < P.nrow; ++r) if (has[r][0]) { X.row(i * P.nrow + r) = P.X.row(i); off[i * P.nrow + r] = P.offset[i]; }
    P.X.swap(X); P.offset.swap(off);
    for (size_t f = 0; f < P.fac.size(); ++f) {
        Factor& g = P.fac[f]; RMat Z = RMat::Zero(N, g.Kz); std::vector<int> lev(N);
        for (Index i = 0; i < P.nobs; ++i) for (int r = 0; r < P.nrow; ++r) {
            lev[i * P.nrow + r] = g.lev[i];
            for (int c = 0; c < g.Kz; ++c) if (has[r][part[f][c]]) Z(i * P.nrow + r, c) = g.Z(i, c);
        }
        g.Z.swap(Z); g.lev.swap(lev);
    }
    P.n = N;
}

// Cholesky factorization and inverse of a dense symmetric matrix (lower
// triangle), by blocks, threaded for large dimensions.
inline bool dense_cholesky(Eigen::Ref<Mat> S, int nthread) {
    const Index q = S.rows(), nb = 96;
    for (Index k = 0; k < q; k += nb) {
        const Index b = std::min(nb, q - k), rest = q - k - b;
        Eigen::Ref<Mat> D = S.block(k, k, b, b);
        Eigen::LLT<Eigen::Ref<Mat>, Eigen::Lower> llt(D);
        if (llt.info() != Eigen::Success) return false;
        if (rest == 0) break;
        const int nt = rest > 192 ? nthread : 1;
        parallel_chunks(rest, nb, nt, [&](Index r0, Index r1, int) {
            auto P = S.block(k + b + r0, k, r1 - r0, b);
            S.block(k, k, b, b).triangularView<Eigen::Lower>().transpose().solveInPlace<Eigen::OnTheRight>(P);
        });
        parallel_chunks(rest, nb, nt, [&](Index c0, Index c1, int) {
            const Index c = k + b + c0, w = c1 - c0;
            S.block(c, c, w, w).triangularView<Eigen::Lower>() -= S.block(c, k, w, b) * S.block(c, k, w, b).transpose();
            const Index below = q - c - w;
            if (below > 0) S.block(c + w, c, below, w).noalias() -= S.block(c + w, k, below, b) * S.block(c, k, w, b).transpose();
        });
    }
    return true;
}
// Full symmetric inverse from the Cholesky factor.
inline void dense_inverse(const Eigen::Ref<const Mat>& L, Mat& out, int nthread) {
    const Index q = L.rows(), nb = 96;
    const int nt = q > 192 ? nthread : 1;
    Mat I = Mat::Zero(q, q);
    parallel_chunks(q, nb, nt, [&](Index c0, Index c1, int) {
        const Index m = q - c0;
        I.block(c0, c0, c1 - c0, c1 - c0).setIdentity();
        auto R = I.block(c0, c0, m, c1 - c0);
        L.block(c0, c0, m, m).triangularView<Eigen::Lower>().solveInPlace(R);
    });
    out.resize(q, q);
    parallel_chunks(q, nb, nt, [&](Index c0, Index c1, int) {
        const Index m = q - c0;
        out.block(c0, c0, m, c1 - c0).noalias() = I.block(c0, c0, m, m).transpose().triangularView<Eigen::Upper>() * I.block(c0, c0, m, c1 - c0);
    });
    parallel_chunks(q, nb, nt, [&](Index c0, Index c1, int) {
        for (Index c = c0; c < c1; ++c) for (Index r = 0; r < c; ++r) out(r, c) = out(c, r);
    });
}

class Engine {
public:
    Problem P;
    int F = 0;                       // number of grouping factors
    int m0 = 0, K0 = 0; Index q0 = 0, q2 = 0, q = 0;
    std::vector<int> ptr0;           // rows of level j of factor 0: [ptr0[j], ptr0[j+1])
    std::vector<Index> rptr;         // R_j = rrow[rptr[j] .. rptr[j+1])
    std::vector<int> rrow;
    std::vector<Index> cptr;         // for each coefficient c of factors 1, ...: the (j, position) pairs
    std::vector<int> cj, cpos;
    std::vector<int> cfac;           // factor of coefficient c
    bool sparse = false;
    SpMat Spat;                      // lower triangle pattern of S (sparse case)
    SparseLLT sllt;
    double work = 0;                 // operations of one sparse factorization
    SpMat Sinv_sp;                   // full symmetric selected inverse
    std::vector<int> lp_map;
    Mat S, Sinv;
    Vec pivot0;                      // squared pivots of the factorization of Q and the identity matrices, see init_prior()
    std::vector<double> A, B;        // Cholesky factors of A_j; W_j = B_j L_j^{-T}, column-major r_j x K0
    std::vector<double> H00, H20;    // blocks of H^{-1}
    double logdet_u = 0, logdet_c = 0;
    // state
    Vec u, beta, eta, s, w, dw;
    Vec a[3], la[3], sa[3], wa[3];
    RMat KX;                         // H_uu^{-1} H_{u beta}, q x p
    RMat HubX;
    Mat C; Eigen::LLT<Mat> Cllt;
    bool border = false;
    bool factored_modified = false;
    int nfactor = 0, neval = 0;
    double last_dec = 0;
    Vec last_step_u, last_grad_u, last_step_b, last_grad_b;

    int threads() const { return P.nthread; }
    bool shares(int f) const { return P.fac[f].owner >= 0; } // does the factor use the coefficients of another one?
    int group_end(int f) const { int e = f + 1; while (e < F && P.fac[e].owner == f) ++e; return e; } // after the factors that share the coefficients of f
    std::vector<int> own;            // index of each factor of the R object
#include "iterative.h"
#include "gram.h"
#include "rescor.h"
#include "position.h"
#include "exact_hessian.h"

    void init() {
        F = static_cast<int>(P.fac.size());
        const Index n = P.n;
        if (F > 0) {
            Factor& f0 = P.fac[0];
            m0 = f0.m; K0 = f0.K; q0 = Index(m0) * K0;
            ptr0.assign(m0 + 1, 0);
            for (Index i = 0; i < n; ++i) ptr0[f0.lev[i] + 1]++;
            for (int j = 0; j < m0; ++j) ptr0[j + 1] += ptr0[j];
        }
        q2 = 0;
        for (int f = 1; f < F; ++f) { if (shares(f)) { P.fac[f].off = P.fac[P.fac[f].owner].off; continue; } P.fac[f].off = q2; q2 += Index(P.fac[f].m) * P.fac[f].K; }
        q = q0 + q2;
        for (auto& f : P.fac) { f.T.resize(n * f.K); f.Lambda = Mat::Zero(f.Kz, f.K); f.lo.assign(f.K, 0); f.hi.assign(f.K, 0); }
        for (const auto& t : P.terms) if (t.type != POSITION) for (int c = 0; c < t.rank(); ++c) { Factor& f = P.fac[t.factor]; f.lo[t.col + c] = t.zcol + c; f.hi[t.col + c] = t.zcol + t.k; }
        for (int f = 0; f < F; ++f) if (shares(f)) { P.fac[f].lo = P.fac[P.fac[f].owner].lo; P.fac[f].hi = P.fac[P.fac[f].owner].hi; }
        cfac.resize(q2);
        for (int f = 1; f < F; ++f) {
            Factor& g = P.fac[f];
            if (!shares(f)) for (Index c = 0; c < Index(g.m) * g.K; ++c) cfac[g.off + c] = f;
            g.pos.resize(n);
            g.optr.assign(g.m + 1, 0); g.obs.resize(n);
            for (Index i = 0; i < n; ++i) g.optr[g.lev[i] + 1]++;
            for (int l = 0; l < g.m; ++l) g.optr[l + 1] += g.optr[l];
            std::vector<int> nx(g.optr.begin(), g.optr.end() - 1);
            for (Index i = 0; i < n; ++i) g.obs[nx[g.lev[i]]++] = static_cast<int>(i);
        }
        // R_j: coefficients of the other factors that occur with level j of factor 0
        rptr.assign(m0 + 1, 0);
        if (F > 1) {
            std::vector<int> where;
            for (int j = 0; j < m0; ++j) {
                const Index start = rrow.size();
                for (int f = 1; f < F; ++f) {
                    if (shares(f)) continue;
                    Factor& g = P.fac[f]; const int end = group_end(f);
                    where.clear();
                    for (int h = f; h < end; ++h) for (int i = ptr0[j]; i < ptr0[j + 1]; ++i) where.push_back(P.fac[h].lev[i]);
                    std::sort(where.begin(), where.end());
                    where.erase(std::unique(where.begin(), where.end()), where.end());
                    const Index base = rrow.size() - start;
                    for (int h = f; h < end; ++h) for (int i = ptr0[j]; i < ptr0[j + 1]; ++i)
                        P.fac[h].pos[i] = static_cast<int>(base + g.K * (std::lower_bound(where.begin(), where.end(), P.fac[h].lev[i]) - where.begin()));
                    for (int l : where) for (int a = 0; a < g.K; ++a) rrow.push_back(static_cast<int>(g.off + Index(l) * g.K + a));
                }
                rptr[j + 1] = rrow.size();
            }
            cptr.assign(q2 + 1, 0);
            for (int c : rrow) cptr[c + 1]++;
            for (Index c = 0; c < q2; ++c) cptr[c + 1] += cptr[c];
            cj.resize(rrow.size()); cpos.resize(rrow.size());
            std::vector<Index> nx(cptr.begin(), cptr.end() - 1);
            for (int j = 0; j < m0; ++j) for (Index r = rptr[j]; r < rptr[j + 1]; ++r) {
                const Index k = nx[rrow[r]]++;
                cj[k] = j; cpos[k] = static_cast<int>(r - rptr[j]);
            }
            if (P.solver == 2 && !P.fs.multi) iterative = true;
            else if (P.omega.size() && F > 2) check_dense(); // the pivots must keep the order of the factors
            else if (P.solver == 1 || P.fs.multi) choose_storage();
            else {
                try { choose_storage(); } catch (const std::runtime_error&) { iterative = true; }
                const double flops = sparse ? work : double(q2) * q2 * q2 / kDense;
                if (flops > kIterative) iterative = true;
            }
            if (iterative) { sparse = false; work = 0; Spat.resize(0, 0); }
        }
        A.resize(q0 * K0); B.resize(rrow.size() * K0);
        H00.resize(q0 * K0); H20.resize(rrow.size() * K0); Vwork.resize(B.size());
        u = Vec::Zero(q); beta = Vec::Zero(P.p);
        eta.resize(n); s.resize(n); w.resize(n); dw.resize(n);
        if (P.hidden) init_prior();
        for (Index i = 0; i < P.y.size(); ++i) if (P.fs.fam != ORDINAL)
            P.constant += (P.cw.size() ? P.cw[P.fac[0].lev[i]] : 1) * data_constant(P.fs.fam, Obs{P.y[i], P.size[i], P.wt[i]}, P.fs.pseudo);
    }

    // Factorizes H without data, which gives log det(Q). The pivots of H are at least as large if all weights are positive.
    void init_prior() {
        const bool b = border; border = false; const bool ok = factorize(Vec::Zero(P.n)); border = b;
        if (!ok) throw std::runtime_error("a matrix in 'cov_inverse' is not positive definite");
        P.constant += 0.5 * logdet_u; pivot0 = pivots();
    }
    Vec pivots() const { // squared pivots of factors 1, 2, ..., in the order of the factorization
        if (!sparse) return S.diagonal().array().square();
        const SpMat& L = sllt.matrixL().nestedExpression(); Vec x(q2);
        for (Index c = 0; c < q2; ++c) { const double l = L.valuePtr()[L.outerIndexPtr()[c]]; x[c] = l * l; }
        return x;
    }
    // out = (prior precision) x
    Vec prior_times(const Vec& x) const {
        Vec out = x;
        if (P.hidden) for (int f = 1; f < F; ++f) if (P.fac[f].Q.size()) out.segment(q0 + P.fac[f].off, P.fac[f].m).noalias() = P.fac[f].Q * x.segment(q0 + P.fac[f].off, P.fac[f].m);
        return out;
    }

    // Dense storage of S unless a sparse factor is clearly cheaper.
    void choose_storage() {
        if (q2 <= 400) return;
        const double full = 0.5 * double(q2) * double(q2);
        std::vector<int> mark(q2, -1), rows;
        std::vector<int> outer(q2 + 1, 0), inner;
        const double cap = 0.25 * full;
        double least = 0; const bool may_stop = P.solver == 0 && !P.fs.multi && double(q2) * q2 * q2 / kDense > kIterative;
        for (Index c = 0; c < q2; ++c) {
            rows.clear();
            const int f = cfac[c]; const Factor& g = P.fac[f];
            const Index lev0 = g.off + ((c - g.off) / g.K) * g.K;
            for (Index r = c; r < lev0 + g.K; ++r) { mark[r] = static_cast<int>(c); rows.push_back(static_cast<int>(r)); }
            if (g.Q.size()) for (SpMat::InnerIterator it(g.Q, c - g.off); it; ++it) if (it.row() > c - g.off) { const Index r = g.off + it.row(); mark[r] = static_cast<int>(c); rows.push_back(static_cast<int>(r)); }
            for (Index k = cptr[c]; k < cptr[c + 1]; ++k)
                for (Index r = rptr[cj[k]] + cpos[k]; r < rptr[cj[k] + 1]; ++r)
                    if (mark[rrow[r]] != c) { mark[rrow[r]] = static_cast<int>(c); rows.push_back(rrow[r]); }
            const double now = double(inner.size()) + rows.size();
            if (now > cap) { check_dense(); return; }
            check_sparse(now, now);
            least += double(rows.size()) * rows.size(); // the factor has at least these entries
            if (may_stop && least > kIterative) { iterative = true; return; }
            std::sort(rows.begin(), rows.end());
            inner.insert(inner.end(), rows.begin(), rows.end());
            outer[c + 1] = static_cast<int>(inner.size());
        }
        std::vector<double> vals(inner.size(), 1.0);
        Spat = Eigen::Map<const SpMat>(q2, q2, inner.size(), outer.data(), inner.data(), vals.data());
        const std::vector<double> columns = factor_columns(Spat); double entries = 0, flops = 0;
        for (double k : columns) { entries += k; flops += k * k; }
        const bool possible = 8.0 * 3 * double(q2) * q2 / 1e9 <= P.max_gb;
        if (possible && entries > 0.5 * full) { Spat.resize(0, 0); return; } // nearly dense
        check_sparse(double(inner.size()), entries);
        const double dense_flops = double(q2) * q2 * q2 / 3;
        const bool fits = 8.0 * 3 * double(q2) * q2 < 4e9;
        sparse = !fits || !possible || 15.0 * flops < dense_flops;
        if (sparse) { work = flops; sllt.analyzePattern(Spat); } else { Spat.resize(0, 0); check_dense(); }
    }
    void check_dense() const {
        const double gb = 8.0 * 3 * double(q2) * q2 / 1e9;
        if (gb > P.max_gb) too_large(gb);
    }
    // Entries of the lower triangle of S and of its factor. The selected inverse is stored in full.
    void check_sparse(double nS, double nL) const {
        const double gb = (24 * nS + 40 * nL) / 1e9;
        if (gb > P.max_gb || nL > 1e9) too_large(gb); // the index of the selected inverse has 32 bits
    }
    void too_large(double gb) const {
        char m[400]; snprintf(m, sizeof m, "the crossed random effects need at least %.3g GB of memory, and %.3g GB are allowed (the smaller grouping factors have %lld coefficients). "
            "The limit is 70%% of the installed memory; options(turboglmm.memory_gb = ) changes it", gb, P.max_gb, static_cast<long long>(q2));
        throw std::runtime_error(m);
    }

    // ---- structure helpers ----
    double* Tptr(int f, Index i) { return P.fac[f].T.data() + i * P.fac[f].K; }
    Index coef(int f, Index i) const { // position in u of the first coefficient used by row i
        const Factor& g = P.fac[f];
        return (f == 0 ? 0 : q0 + g.off) + Index(g.lev[i]) * g.K;
    }

    void set_lambda() {
        for (int f = 0; f < F; ++f) {
            Factor& g = P.fac[f];
            const int K = g.K, Kc = g.Kc, Kz = g.Kz;
            if (Kc) parallel_chunks(P.n, 8192, threads(), [&](Index b, Index e, int) {
                if (Kz == 1) { const double l = g.Lambda(0, 0); for (Index i = b; i < e; ++i) g.T[i] = l * g.Z(i, 0); }
                else for (Index i = b; i < e; ++i) {
                    double* t = g.T.data() + i * K; const double* z = g.Z.data() + i * Kz;
                    for (int c = 0; c < Kc; ++c) { double x = 0; for (int r = g.lo[c]; r < g.hi[c]; ++r) x += z[r] * g.Lambda(r, c); t[c] = x; }
                }
            });
        }
        position_rows();
    }
    // out = T du + X db
    void multiply(const Vec& du, const Vec* db, Vec& out) {
        out.resize(P.n);
        parallel_chunks(P.n, 4096, threads(), [&](Index b, Index e, int) {
            if (db && P.p && P.Xs.on) { for (Index i = b; i < e; ++i) out[i] = P.Xs.dot(i, db->data()); }
            else if (db && P.p) out.segment(b, e - b).noalias() = P.X.middleRows(b, e - b) * *db;
            else out.segment(b, e - b).setZero();
            for (int f = 0; f < F; ++f) {
                const int K = P.fac[f].K;
                for (Index i = b; i < e; ++i) {
                    const double *t = Tptr(f, i), *x = du.data() + coef(f, i);
                    double v = 0; for (int a = 0; a < K; ++a) v += t[a] * x[a];
                    out[i] += v;
                }
            }
        });
    }
    // T' r
    void tmultiply(const Vec& r, Vec& out) {
        out.setZero(q);
        if (F == 0) return;
        parallel_chunks(m0, chunk0(), threads(), [&](Index b, Index e, int) {
            for (Index j = b; j < e; ++j) for (int i = ptr0[j]; i < ptr0[j + 1]; ++i) {
                const double* t = Tptr(0, i);
                for (int a = 0; a < K0; ++a) out[j * K0 + a] += t[a] * r[i];
            }
        });
        for (int f = 1; f < F; ++f) {
            const Factor& g = P.fac[f];
            parallel_chunks(g.m, std::max(1, g.m / 64), threads(), [&](Index b, Index e, int) {
                for (Index l = b; l < e; ++l) for (int k = g.optr[l]; k < g.optr[l + 1]; ++k) {
                    const int i = g.obs[k]; const double* t = Tptr(f, i);
                    double* o = out.data() + q0 + g.off + l * g.K;
                    for (int a = 0; a < g.K; ++a) o[a] += t[a] * r[i];
                }
            });
        }
    }
    Vec xt(const Vec& r) {
        return parallel_sum(P.n, 4096, P.p, threads(), [&](Index b, Index e, int, double* acc) {
            if (P.Xs.on) { for (Index i = b; i < e; ++i) P.Xs.add(i, r[i], acc); return; }
            Eigen::Map<Vec>(acc, P.p).noalias() += P.X.middleRows(b, e - b).transpose() * r.segment(b, e - b);
        });
    }
    // out += a (row i of X)
    void add_x(Index i, double a, double* out) const {
        if (P.Xs.on) P.Xs.add(i, a, out); else { const double* x = P.X.data() + i * P.p; for (int c = 0; c < P.p; ++c) out[c] += a * x[c]; }
    }
    void fixed_part(Vec& out) const { // offset + X beta
        out = P.offset; if (!P.p) return;
        if (P.Xs.on) { for (Index i = 0; i < P.n; ++i) out[i] += P.Xs.dot(i, beta.data()); } else out.noalias() += P.X * beta;
    }
    // M = X' diag(v) X, with at most about 1 GB for partial sums
    void x_crossproduct(const Vec& v, Mat& M) const {
        const int p = P.p; M.setZero(p, p); if (!p) return;
        if (P.Xs.on) { P.Xs.crossproduct(v.data(), M, threads()); M.triangularView<Eigen::StrictlyUpper>() = M.transpose(); return; }
        const Index pp = Index(p) * p, parts = std::max<Index>(1, std::min<Index>(64, 125000000 / pp));
        const Vec xx = parallel_sum(P.n, std::max<Index>(1024, (P.n + parts - 1) / parts), pp, threads(), [&](Index b, Index e, int, double* acc) {
            Eigen::Map<Mat> A_(acc, p, p);
            for (Index i = b; i < e; i += 1024) { const Index k = std::min<Index>(1024, e - i); const RMat VX = v.segment(i, k).asDiagonal() * P.X.middleRows(i, k); A_.noalias() += P.X.middleRows(i, k).transpose() * VX; }
        });
        M = Eigen::Map<const Mat>(xx.data(), p, p);
    }
    Index chunk0() const { return std::max<Index>(1, m0 / 128); }

    // ---- factorization of H = T'WT + I (and of the border) ----
    bool factorize(const Vec& wt) {
        ++nfactor;
        logdet_u = 0;
        if (F > 0) {
            std::atomic<bool> ok(true);
            Vec ld = Vec::Zero(m0);
            parallel_chunks(m0, chunk0(), threads(), [&](Index b, Index e, int) {
                for (Index j = b; j < e; ++j) if (!level_block(j, wt, ld[j])) ok = false;
            });
            if (!ok) return false;
            if (P.omega.size()) for (int j = 0; j < m0; ++j) ld[j] *= P.omega[Index(j) * K0];
            logdet_u = ld.sum();
            if (q2 > 0) {
                if (!schur(wt)) return false;
            }
        }
        if (border && P.p) {
            const int p = P.p;
            // H_{u beta} and H_{beta beta}
            HubX.setZero(q, p);
            if (F > 0) parallel_chunks(m0, chunk0(), threads(), [&](Index b, Index e, int) {
                for (Index j = b; j < e; ++j) for (int i = ptr0[j]; i < ptr0[j + 1]; ++i) {
                    const double* t = Tptr(0, i);
                    for (int a = 0; a < K0; ++a) add_x(i, wt[i] * t[a], HubX.data() + (j * K0 + a) * p);
                }
            });
            for (int f = 1; f < F; ++f) {
                const Factor& g = P.fac[f];
                parallel_chunks(g.m, std::max(1, g.m / 64), threads(), [&](Index b, Index e, int) {
                    for (Index l = b; l < e; ++l) for (int k = g.optr[l]; k < g.optr[l + 1]; ++k) {
                        const int i = g.obs[k]; const double* t = Tptr(f, i);
                        for (int a = 0; a < g.K; ++a) add_x(i, wt[i] * t[a], HubX.data() + (q0 + g.off + l * g.K + a) * p);
                    }
                });
            }
            x_crossproduct(wt, C);
            if (P.beta_prec > 0) C.diagonal() += P.beta_prec * P.beta_pen;
            KX = HubX;
            solve_u(KX);
            C.noalias() -= HubX.transpose() * KX;
            C = 0.5 * (C + C.transpose()).eval();
            Cllt.compute(C);
            if (Cllt.info() != Eigen::Success) return false;
            logdet_c = 2 * Mat(Cllt.matrixL()).diagonal().array().log().sum();
            if (!std::isfinite(logdet_c)) return false;
        }
        return true;
    }

    bool level_block(Index j, const Vec& wt, double& ld) {
        double* a = A.data() + j * K0 * K0;
        const Index rj = rptr[j + 1] - rptr[j];
        double* b = B.data() + rptr[j] * K0;
        if (rj) std::fill(b, b + rj * K0, 0.0);
        if (K0 == 1) {
            double d = 1;
            const double* T0 = P.fac[0].T.data();
            for (int i = ptr0[j]; i < ptr0[j + 1]; ++i) d += wt[i] * T0[i] * T0[i];
            if (!(d > 0) || !std::isfinite(d)) return false;
            for (int f = 1; f < F; ++f) {
                const Factor& g = P.fac[f]; const int K = g.K;
                for (int i = ptr0[j]; i < ptr0[j + 1]; ++i) {
                    const double x = wt[i] * T0[i]; const double* t = g.T.data() + Index(i) * K; double* o = b + g.pos[i];
                    for (int c = 0; c < K; ++c) o[c] += x * t[c];
                }
            }
            const double l = std::sqrt(d);
            a[0] = l; ld = std::log(d);
            for (Index r = 0; r < rj; ++r) b[r] /= l;
            return true;
        }
        Eigen::Map<Mat> Aj(a, K0, K0);
        Aj.setIdentity();
        if (K0 > kBig) { // matrix products for large blocks
            const Index r0 = ptr0[j], nj = ptr0[j + 1] - r0;
            Eigen::Map<const RMat> T0(P.fac[0].T.data() + r0 * K0, nj, K0);
            const PosTerm* field = one_field();
            if (field) field_information(*field, wt, Aj);
            if (!field || rj) for (Index r = 0; r < nj; r += 256) {
                const Index k = std::min<Index>(256, nj - r);
                const RMat WT = wt.segment(r0 + r, k).asDiagonal() * T0.middleRows(r, k);
                if (!field) Aj.triangularView<Eigen::Lower>() += T0.middleRows(r, k).transpose() * WT;
                for (Index i = 0; rj && i < k; ++i) for (int f = 1; f < F; ++f) {
                    const Factor& g = P.fac[f]; const double* t = g.T.data() + (r0 + r + i) * g.K; const int ps = g.pos[r0 + r + i];
                    for (int c = 0; c < K0; ++c) for (int m = 0; m < g.K; ++m) b[ps + m + c * rj] += WT(i, c) * t[m];
                }
            }
        } else for (int i = ptr0[j]; i < ptr0[j + 1]; ++i) {
            const double* t0 = Tptr(0, i);
            for (int c = 0; c < K0; ++c) {
                const double x = wt[i] * t0[c];
                if (x == 0) continue;
                for (int r = c; r < K0; ++r) a[r + c * K0] += x * t0[r];
                for (int f = 1; f < F; ++f) {
                    const Factor& g = P.fac[f]; const int K = g.K;
                    const double* t = g.T.data() + Index(i) * K; double* o = b + g.pos[i] + c * rj;
                    for (int m = 0; m < K; ++m) o[m] += x * t[m];
                }
            }
        }
        if (K0 <= 8) { // unblocked Cholesky avoids call overhead for small blocks
            for (int c = 0; c < K0; ++c) {
                double d = a[c + c * K0];
                for (int m = 0; m < c; ++m) d -= a[c + m * K0] * a[c + m * K0];
                if (!(d > 0) || !std::isfinite(d)) return false;
                d = std::sqrt(d); a[c + c * K0] = d;
                for (int r = c + 1; r < K0; ++r) {
                    double x = a[r + c * K0];
                    for (int m = 0; m < c; ++m) x -= a[r + m * K0] * a[c + m * K0];
                    a[r + c * K0] = x / d;
                }
            }
        } else if (wide()) {
            if (!dense_cholesky(Aj, threads())) return false;
        } else {
            Eigen::Ref<Mat> R(Aj);
            Eigen::LLT<Eigen::Ref<Mat>, Eigen::Lower> llt(R);
            if (llt.info() != Eigen::Success) return false;
        }
        ld = 0; for (int c = 0; c < K0; ++c) ld += 2 * std::log(a[c + c * K0]);
        if (!std::isfinite(ld)) return false;
        if (rj) { // W_j = B_j L_j^{-T}
            for (int c = 0; c < K0; ++c) {
                double* bc = b + c * rj;
                for (int m = 0; m < c; ++m) { const double x = a[c + m * K0]; const double* bm = b + m * rj; for (Index r = 0; r < rj; ++r) bc[r] -= x * bm[r]; }
                const double d = 1 / a[c + c * K0]; for (Index r = 0; r < rj; ++r) bc[r] *= d;
            }
        }
        return true;
    }

    // Column c of S (rows >= c) added into the dense vector `col`.
    void schur_column(Index c, const Vec& wt, double* col) {
        const int f = cfac[c]; const Factor& g = P.fac[f];
        const Index rel = c - g.off, l = rel / g.K; const int a = static_cast<int>(rel % g.K);
        if (g.Q.size()) { for (SpMat::InnerIterator it(g.Q, rel); it; ++it) if (it.row() >= rel) col[g.off + it.row()] += it.value(); } else col[c] += 1;
        const int end = group_end(f);
        for (int f1 = f; f1 < end; ++f1) { const Factor& g1 = P.fac[f1]; for (int k = g1.optr[l]; k < g1.optr[l + 1]; ++k) {
            const int i = g1.obs[k];
            const double x = wt[i] * g1.T[Index(i) * g1.K + a];
            if (x == 0) continue;
            for (int f2 = f; f2 < end; ++f2) { // levels of the same factor
                const Factor& h = P.fac[f2]; const Index l2 = h.lev[i]; if (l2 < l) continue;
                const double* t2 = h.T.data() + Index(i) * h.K; double* o = col + h.off + l2 * h.K;
                for (int r = l2 == l ? a : 0; r < h.K; ++r) o[r] += x * t2[r];
            }
            for (int f2 = end; f2 < F; ++f2) {
                const Factor& h = P.fac[f2]; const double* t2 = h.T.data() + Index(i) * h.K;
                double* o2 = col + h.off + Index(h.lev[i]) * h.K;
                for (int r = 0; r < h.K; ++r) o2[r] += x * t2[r];
            }
        } }
        for (Index k = cptr[c]; k < cptr[c + 1]; ++k) {
            const int j = cj[k]; const Index pos = cpos[k], rj = rptr[j + 1] - rptr[j];
            const int* rr = rrow.data() + rptr[j];
            for (int m = 0; m < K0; ++m) {
                const double* wj = B.data() + rptr[j] * K0 + m * rj;
                const double x = wj[pos];
                if (x == 0) continue;
                for (Index r = pos; r < rj; ++r) col[rr[r]] -= x * wj[r];
            }
        }
    }
    Index chunk2() const { return std::max<Index>(1, std::min<Index>(64, q2 / 64)); }

    bool schur(const Vec& wt) {
        if (iterative) { cg_w = wt; cg_failed = false; return diagonal_blocks(wt); }
        if (!sparse) {
            S.setZero(q2, q2);
            parallel_chunks(q2, chunk2(), threads(), [&](Index b, Index e, int) {
                for (Index c = b; c < e; ++c) schur_column(c, wt, S.data() + c * q2);
            });
            if (!dense_cholesky(S, threads())) return false;
            const double ld = 2 * (P.omega.size() ? P.omega.tail(q2).dot(S.diagonal().array().log().matrix()) : S.diagonal().array().log().sum());
            if (!std::isfinite(ld)) return false;
            logdet_u += ld;
            return true;
        }
        std::vector<std::vector<double>> work(threads());
        parallel_chunks(q2, chunk2(), threads(), [&](Index b, Index e, int th) {
            auto& x = work[th]; if (x.empty()) x.assign(q2, 0.0);
            for (Index c = b; c < e; ++c) {
                schur_column(c, wt, x.data());
                for (int k = Spat.outerIndexPtr()[c]; k < Spat.outerIndexPtr()[c + 1]; ++k) {
                    double& v = x[Spat.innerIndexPtr()[k]];
                    Spat.valuePtr()[k] = v; v = 0;
                }
            }
        });
        sllt.factorize(Spat);
        if (sllt.info() != Eigen::Success) return false;
        const SpMat& L = sllt.matrixL().nestedExpression();
        double ld = 0;
        for (Index c = 0; c < q2; ++c) ld += 2 * pivot_weight(c) * std::log(L.valuePtr()[L.outerIndexPtr()[c]]);
        if (!std::isfinite(ld)) return false;
        logdet_u += ld;
        return true;
    }

    // Weight of column c of the sparse factor of S.
    double pivot_weight(Index c) const { return P.omega.size() ? P.omega[q0 + perm_(sllt.permutationPinv().indices(), static_cast<int>(c))] : 1; }

    // R <- H_uu^{-1} R, for a row-major q x p matrix.
    void solve_u(RMat& R) {
        if (F == 0) return;
        const Index p = R.cols();
        parallel_chunks(m0, chunk0(), threads(), [&](Index b, Index e, int) {
            for (Index j = b; j < e; ++j) {
                const double* a = A.data() + j * K0 * K0;
                for (int c = 0; c < K0; ++c) {
                    double* x = R.data() + (j * K0 + c) * p;
                    for (int m = 0; m < c; ++m) { const double l = a[c + m * K0]; const double* y = R.data() + (j * K0 + m) * p; for (Index k = 0; k < p; ++k) x[k] -= l * y[k]; }
                    const double d = 1 / a[c + c * K0]; for (Index k = 0; k < p; ++k) x[k] *= d;
                }
            }
        });
        if (q2 > 0) {
            parallel_chunks(q2, chunk2(), threads(), [&](Index b, Index e, int) {
                for (Index c = b; c < e; ++c) {
                    double* x = R.data() + (q0 + c) * p;
                    for (Index k = cptr[c]; k < cptr[c + 1]; ++k) {
                        const Index j = cj[k], rj = rptr[j + 1] - rptr[j];
                        for (int m = 0; m < K0; ++m) {
                            const double l = B[rptr[j] * K0 + m * rj + cpos[k]]; const double* y = R.data() + (j * K0 + m) * p;
                            for (Index h = 0; h < p; ++h) x[h] -= l * y[h];
                        }
                    }
                }
            });
            auto R2 = R.bottomRows(q2);
            if (iterative) { RMat X; if (conjugate_gradients(RMat(R2), X, 1e-10)) R2 = X; else { cg_failed = true; R2.setConstant(std::numeric_limits<double>::quiet_NaN()); } }
            else if (sparse) { const Mat tmp = sllt.solve(Mat(R2)); R2 = tmp; }
            else if (p == 1) {
                Eigen::Map<Vec> x(R.data() + q0, q2);
                S.triangularView<Eigen::Lower>().solveInPlace(x);
                S.transpose().triangularView<Eigen::Upper>().solveInPlace(x);
            } else {
                S.triangularView<Eigen::Lower>().solveInPlace(R2);
                S.transpose().triangularView<Eigen::Upper>().solveInPlace(R2);
            }
        }
        parallel_chunks(m0, chunk0(), threads(), [&](Index b, Index e, int) {
            for (Index j = b; j < e; ++j) back_block(j, R.data(), p);
        });
    }
    // Back substitution for level j of factor 0, given the other coefficients.
    void back_block(Index j, double* R, Index p) const {
        const Index rj = rptr[j + 1] - rptr[j];
        const int* rr = rrow.data() + rptr[j];
        const double* a = A.data() + j * K0 * K0;
        for (int m = 0; m < K0; ++m) {
            double* x = R + (j * K0 + m) * p; const double* wj = B.data() + rptr[j] * K0 + m * rj;
            for (Index r = 0; r < rj; ++r) { const double l = wj[r]; const double* y = R + (q0 + rr[r]) * p; for (Index k = 0; k < p; ++k) x[k] -= l * y[k]; }
        }
        for (int c = K0 - 1; c >= 0; --c) {
            double* x = R + (j * K0 + c) * p;
            for (int m = c + 1; m < K0; ++m) { const double l = a[m + c * K0]; const double* y = R + (j * K0 + m) * p; for (Index k = 0; k < p; ++k) x[k] -= l * y[k]; }
            const double d = 1 / a[c + c * K0]; for (Index k = 0; k < p; ++k) x[k] *= d;
        }
    }
    // Solves the full system for (gu, gb); without a border gb is ignored.
    void solve_full(const Vec& gu, const Vec& gb, Vec& xu, Vec& xb) {
        RMat R = gu;
        solve_u(R);
        xu = R.col(0);
        if (border && P.p) {
            Vec rb = gb;
            if (q) rb.noalias() -= KX.transpose() * gu;
            xb = Cllt.solve(rb);
            if (q) xu.noalias() -= KX * xb;
        } else xb = Vec::Zero(P.p);
    }

    // ---- likelihood pieces ----
    double evaluate_rows(const Vec& e, int order) {
        if (P.fs.multi) return evaluate_multi(e);
        Vec tot = parallel_sum(P.n, 1024, 1, threads(), [&](Index b, Index en, int, double* acc) {
            EvalIn in{P.y.data() + b, P.size.data() + b, P.wt.data() + b, e.data() + b, {nullptr, nullptr, nullptr}};
            EvalOut out;
            out.s = s.data() + b; out.w = w.data() + b; out.dw = dw.data() + b;
            for (int k = 0; k < 3; ++k) if (a[k].size()) {
                in.a[k] = a[k].data() + b;
                if (order == 3) { out.la[k] = la[k].data() + b; out.sa[k] = sa[k].data() + b; out.wa[k] = wa[k].data() + b; }
            }
            acc[0] += evaluate(P.fs, in, en - b, out, order);
        });
        return tot[0];
    }

    // Several predictors: s and w for the expanded rows.
    void predictors(const Vec& e, Index i, double* x) const {
        x[0] = e[i * P.nrow]; for (int k = 0; k < 3; ++k) x[k + 1] = a[k].size() ? a[k][i] : 0;
        for (int d = 1; d < P.D; ++d) x[P.parts[d - 1] + 1] += e[i * P.nrow + d];
    }
    void variables(int* var, bool all) const { // random predictors first, then the other auxiliary ones
        for (int k = 1; k < 4; ++k) var[k] = -1;
        var[0] = 0; for (int d = 1; d < P.D; ++d) var[P.parts[d - 1] + 1] = d;
        int v = P.D; if (all) for (int k = 1; k < 4; ++k) if (var[k] < 0 && a[k - 1].size()) var[k] = v++;
    }
    int nvariables() const { int v = 1; for (int k = 0; k < 3; ++k) v += a[k].size() > 0; return v; }
    double evaluate_multi(const Vec& e) { return P.D == 2 ? evaluate_multi_<Poly<2, 2>>(e) : evaluate_multi_<Poly<3, 2>>(e); }
    template <class T> double evaluate_multi_(const Vec& e) {
        int var[4]; variables(var, false); const int D = P.D, R = P.nrow;
        const Vec tot = parallel_sum(P.nobs, 512, 1, threads(), [&](Index b, Index en, int, double* acc) {
            double x[4];
            for (Index i = b; i < en; ++i) {
                predictors(e, i, x);
                const T l = eval_poly<T>(P.fs, Obs{P.y[i], P.size[i], P.wt[i]}, x, var);
                acc[0] += val(l);
                double *si = s.data() + i * R, *wi = w.data() + i * R; int r = D;
                for (int d = 0; d < D; ++d) { si[d] = l.d1(d); wi[d] = -l.d2(d, d); }
                for (int d = 0; d < D; ++d) for (int f = d + 1; f < D; ++f) { const double m = -l.d2(d, f); si[r] = 0; wi[r++] = m; wi[d] -= m; wi[f] -= m; }
            }
        });
        return tot[0];
    }
    // Weights with every M replaced by |M| (absolute eigenvalues), which is at least M.
    Vec positive_weights() const {
        if (!P.fs.multi) return w.cwiseAbs().cwiseMax(1e-8);
        Vec out(P.n); const int D = P.D, R = P.nrow; Mat M(D, D);
        for (Index i = 0; i < P.nobs; ++i) {
            const double* wi = w.data() + i * R; double* o = out.data() + i * R; int r = D;
            for (int d = 0; d < D; ++d) M(d, d) = wi[d];
            for (int d = 0; d < D; ++d) for (int f = d + 1; f < D; ++f) { const double m = wi[r++]; M(d, f) = M(f, d) = m; M(d, d) += m; M(f, f) += m; }
            Eigen::SelfAdjointEigenSolver<Mat> es(M);
            M = es.eigenvectors() * es.eigenvalues().cwiseAbs().cwiseMax(1e-8).asDiagonal() * es.eigenvectors().transpose();
            r = D; for (int d = 0; d < D; ++d) o[d] = M(d, d);
            for (int d = 0; d < D; ++d) for (int f = d + 1; f < D; ++f) { o[r++] = M(d, f); o[d] -= M(d, f); o[f] -= M(d, f); }
        }
        return out;
    }
    // Derivatives of sum_r h_r w_r / 2 with respect to the predictors (c, on the expanded
    // rows) and the auxiliary predictors (ax, to which -l_a is added), and the second derivatives
    // -M between random (d) and auxiliary (k) predictors, in hz(i, d + 4 k).
    template <class T> void third_(const Vec& h, Vec& c, Vec* ax, RMat& hz) {
        int var[4]; variables(var, true); const int D = P.D, R = P.nrow;
        c.setZero(P.n); hz.setZero(P.nobs, 12);
        for (int k = 0; k < 3; ++k) if (a[k].size()) ax[k].resize(P.nobs);
        parallel_chunks(P.nobs, 512, threads(), [&](Index b, Index en, int) {
            double x[4];
            for (Index i = b; i < en; ++i) {
                predictors(eta, i, x);
                const T l = eval_poly<T>(P.fs, Obs{P.y[i], P.size[i], P.wt[i]}, x, var);
                const double* hi = h.data() + i * R;
                const auto dir = [&](int v) { // sum_r h_r w_r = -sum_d h_d l_dd - sum_{d<f} (h_df - h_d - h_f) l_df
                    double t = 0; int r = D;
                    for (int d = 0; d < D; ++d) t -= hi[d] * l.d3(d, d, v);
                    for (int d = 0; d < D; ++d) for (int f = d + 1; f < D; ++f) t -= (hi[r++] - hi[d] - hi[f]) * l.d3(d, f, v);
                    return 0.5 * t;
                };
                for (int d = 0; d < D; ++d) c[i * R + d] = dir(d);
                for (int k = 0; k < 3; ++k) if (a[k].size()) {
                    const int v = var[k + 1]; ax[k][i] = -l.d1(v) + dir(v);
                    for (int d = 0; d < D; ++d) hz(i, d + 4 * k) = l.d2(d, v);
                }
            }
        });
    }
    void third(const Vec& h, Vec& c, Vec* ax, RMat& hz) {
        switch (nvariables()) {
        case 2: third_<Poly<2, 3>>(h, c, ax, hz); break;
        case 3: third_<Poly<3, 3>>(h, c, ax, hz); break;
        default: third_<Poly<4, 3>>(h, c, ax, hz);
        }
    }

    // ---- outer parameters: psi = (beta unless border, theta, gamma) ----
    int nbeta_outer() const { return border ? 0 : P.p; }
    int nd() const { return P.fs.disp ? static_cast<int>(P.Ad.cols()) : 0; }
    int ns() const { return P.fs.fam == ORDBETA ? (P.fs.bounds & 1) + (P.fs.bounds >> 1) : P.fs.shape ? 1 : 0; } // shape or cutpoints
    int nz() const { return P.fs.zi ? static_cast<int>(P.Az.cols()) : 0; }
    int nc() const { return P.fs.fam == ORDINAL ? P.fs.ncat - 1 : 0; }
    int npar() const { return nbeta_outer() + P.ntheta + nd() + ns() + nz() + nc(); }

    bool set_parameters(const Vec& psi) {
        int o = 0;
        if (!border) { beta = psi.head(P.p); o = P.p; }
        const double* th = psi.data() + o;
        for (auto& g : P.fac) g.Lambda.setZero();
        for (const auto& t : P.terms) {
            Mat L;
            if (!t.build(th + t.start, L) || !L.allFinite()) return false;
            P.fac[t.factor].Lambda.block(t.zcol, t.col, t.k, t.rank()) = L;
        }
        for (auto& g : P.fac) if (g.owner >= 0) g.Lambda = P.fac[g.owner].Lambda;
        if (pt.size() && !position_parameters(th)) return false;
        o += P.ntheta;
        if (rc.on && !whiten(th + rc.start, nd() ? Vec(P.Ad * psi.segment(o, nd())) : Vec(Vec::Zero(P.n)))) return false;
        set_lambda();
        const auto fill = [&](int slot, const Vec& v) {
            a[slot] = v; if (!P.fs.multi) { la[slot].resize(P.n); sa[slot].resize(P.n); wa[slot].resize(P.n); }
        };
        if (P.fs.fam == ORDINAL) {
            cuts.resize(nc());
            for (int k = 0; k < nc(); ++k) cuts[k] = k == 0 ? psi[o] : cuts[k - 1] + std::exp(psi[o + k]);
            Vec up(P.n), dn(P.n);
            for (Index i = 0; i < P.n; ++i) {
                const int c = static_cast<int>(P.y[i]);
                up[i] = c <= nc() ? cuts[c - 1] : 0; dn[i] = c > 1 ? cuts[c - 2] : 0;
            }
            fill(0, up); fill(1, dn);
            return cuts.allFinite();
        }
        if (P.fs.disp) {
            Vec d = rc.on || nd() == 0 ? Vec(Vec::Zero(P.n)) : Vec(P.Ad * psi.segment(o, nd()));
            if (P.ad_known.size()) d += P.ad_known;
            fill(0, d); o += nd();
        }
        if (P.fs.fam == ORDBETA) { // the upper cutpoint is the lower one plus exp(.) if both exist
            const double c1 = (P.fs.bounds & 1) ? psi[o] : 0, c2 = P.fs.bounds == 3 ? c1 + std::exp(psi[o + 1]) : P.fs.bounds == 2 ? psi[o] : 0;
            fill(1, Vec::Constant(P.nobs, c1)); fill(2, Vec::Constant(P.nobs, c2));
            return std::isfinite(c1) && std::isfinite(c2);
        }
        if (ns()) { fill(1, Vec::Constant(P.nobs, psi[o])); o += 1; }
        if (nz()) { fill(2, P.Az * psi.segment(o, nz())); }
        return true;
    }
    Vec cuts;
    // derivatives for the cutpoints of ordered beta on the internal scale
    void cut_gradient(double g1, double g2, const double* par, double* out) const {
        if (P.fs.bounds == 3) { out[0] = g1 + g2; out[1] = g2 * std::exp(par[1]); }
        else if (P.fs.bounds) out[0] = P.fs.bounds == 1 ? g1 : g2;
    }

    // On the logit scale of zero inflation or the log scale of the dispersion, a random effect
    // with a standard deviation above 8 is nearly a step function: groups have the feature or
    // not. The likelihood can rise forever in that direction, by very little. This penalty,
    // which is zero up to max_sd, gives such a fit a well defined end.
    double wall() const {
        double x = 0;
        if (P.fs.multi) for (int f = 0; f < F; ++f) for (int c = 0; !shares(f) && c < P.fac[f].Kzc; ++c) if (P.part[f][c] > 0) { const double e = P.fac[f].Lambda.row(c).norm() - P.max_sd; if (e > 0) x += e * e; }
        if (P.fs.multi) for (const auto& q : pt) if (P.part[q.factor][q.zcol] > 0) { const double e = std::fabs(q.sd) - P.max_sd; if (e > 0) x += e * e; }
        for (const auto& q : pt) x += range_wall(q);
        return x;
    }

    // Mode of the random effects (and of beta with a border). Newton's method with
    // the observed information and step halving, started from the current u, beta.
    // Returns p at the mode, or infinity.
    bool cross_zero = false; // allow such steps
    Vec last_mode; // the last mode found, for links with a restricted range
    double find_mode(double tol, int maxit = 60) {
        double p = search_mode(tol, maxit);
        if (P.fs.link != SQRT || P.fs.multi || F != 1 || !std::isfinite(p)) return p;
        // With a square-root link and one grouping factor, the function of the random effects of a level can have several maxima,
        // which are separated by the points where the predictor of a positive count is zero. It is concave where all these
        // predictors are positive. If a level is elsewhere, the maximum of that region is compared.
        const auto negative = [&](Index j) { for (Index i = ptr0[j]; i < ptr0[j + 1]; ++i) if (P.y[i] > 0 && eta[i] < 0) return true; return false; };
        std::vector<Index> levels; for (Index j = 0; j < m0; ++j) if (negative(j)) levels.push_back(j);
        if (levels.empty()) return p;
        const int K = K0; const Vec u1 = u, e1 = eta; Vec base; fixed_part(base); std::vector<Index> changed;
        for (const Index j : levels) {
            const Index r0 = ptr0[j], nj = ptr0[j + 1] - r0; Eigen::Map<const RMat> T(P.fac[0].T.data() + r0 * K, nj, K); Vec d = T.colwise().sum(); const double size = d.norm(); if (!(size > 0)) continue; d /= size;
            const Vec t = T * d; double low = 0; bool possible = true;
            for (Index i = 0; i < nj; ++i) if (P.y[r0 + i] > 0) { if (t[i] > 0) low = std::max(low, (0.1 - base[r0 + i]) / t[i]); else if (base[r0 + i] <= 0) possible = false; }
            for (Index i = 0; possible && i < nj; ++i) if (P.y[r0 + i] > 0 && base[r0 + i] + low * t[i] <= 0) possible = false;
            if (possible) { u.segment(j * K, K) = low * d; changed.push_back(j); }
        }
        if (changed.empty()) { u = u1; return p; }
        const Vec b1 = beta;
        if (std::isfinite(search_mode(tol, maxit))) {
            const auto value = [&](Index j, const Vec& e, const Vec& uu) {
                const Index r0 = ptr0[j]; EvalIn in{P.y.data() + r0, P.size.data() + r0, P.wt.data() + r0, e.data() + r0, {nullptr, nullptr, nullptr}}; for (int k = 0; k < 3; ++k) if (a[k].size()) in.a[k] = a[k].data() + r0;
                return evaluate(P.fs, in, ptr0[j + 1] - r0, EvalOut(), 0) - 0.5 * uu.segment(j * K, K).squaredNorm();
            };
            if (border) { double q2_ = 0, q1_ = 0; for (Index j = 0; j < m0; ++j) { q2_ += value(j, eta, u); q1_ += value(j, e1, u1); } if (!(q2_ > q1_)) { u = u1; beta = b1; } } // the fixed effects differ as well
            else for (const Index j : changed) if (!(value(j, eta, u) > value(j, e1, u1))) u.segment(j * K, K) = u1.segment(j * K, K);
        } else { u = u1; beta = b1; }
        return search_mode(tol, maxit);
    }
    double search_mode(double tol, int maxit = 60) {
        Vec du(q), db(P.p), deta, gu(q), gb;
        const Vec* bp = P.p ? &beta : nullptr;
        multiply(u, bp, eta); eta += P.offset;
        double ll = evaluate_rows(eta, 2);
        if (!std::isfinite(ll)) { // restart from zero random effects
            u.setZero(); multiply(u, bp, eta); eta += P.offset;
            ll = evaluate_rows(eta, 2);
            // The mean can be negative without random effects, for example with an identity link: use the last mode.
            if (!std::isfinite(ll) && last_mode.size() == q) { u = last_mode; multiply(u, bp, eta); eta += P.offset; ll = evaluate_rows(eta, 2); }
            if (!std::isfinite(ll)) return kInf;
        }
        const auto pen = [&](const Vec& uu, const Vec& bb) {
            double x = 0.5 * (P.hidden ? uu.dot(prior_times(uu)) : uu.squaredNorm());
            if (border && P.beta_prec > 0) x += 0.5 * P.beta_prec * (P.beta_pen.array() * bb.array().square()).sum();
            return x;
        };
        double p = -ll + pen(u, beta);
        bool have = false; double share = 0.1; int cautious = 0; // steps with negative curvature do not count towards maxit
        for (int it = 0; it < maxit && cautious < 200; factored_modified ? ++cautious : ++it) {
            if (!(have && P.fs.constant_weight())) {
                factored_modified = false;
                if (!factorize(w)) {
                    // Negative curvature away from the mode: the weights are averaged with positive weights. The share of the positive weights is
                    // the smallest of the values tried that yields a positive definite matrix, because large weights imply short steps.
                    factored_modified = true;
                    const Vec wp = positive_weights();
                    for (;; share = std::min(1.0, 2 * share)) { if (share >= 1) { if (!factorize(wp)) return kInf; break; } if (factorize((1 - share) * w + share * wp)) break; }
                    share = std::max(0.01, share / 2);
                }
                have = true;
            }
            tmultiply(s, gu); if (P.hidden) gu -= prior_times(u); else gu -= u;
            if (border && P.p) { gb = xt(s); if (P.beta_prec > 0) gb.array() -= P.beta_prec * P.beta_pen.array() * beta.array(); }
            else gb = Vec::Zero(P.p);
            solve_full(gu, gb, du, db);
            if (iterative && cg_failed && !factored_modified) { // negative curvature, found while solving
                factored_modified = true;
                if (!factorize(positive_weights())) return kInf;
                solve_full(gu, gb, du, db);
            }
            const double dec = gu.dot(du) + (border ? gb.dot(db) : 0);
            last_dec = dec; last_step_u = du; last_grad_u = gu; last_step_b = db; last_grad_b = gb;
            if (!std::isfinite(dec)) return kInf;
            if (dec <= tol && !factored_modified) { if (P.fs.link == IDENTITY || P.fs.link == INVERSE || P.fs.link == INVSQ) last_mode = u; return p; }
            if (q == 0 && !border) return p;
            multiply(du, border ? &db : nullptr, deta);
            double step = 1; bool ok = false;
            // With a square-root link, the likelihood of a positive count is zero where the predictor is zero. A step across
            // this point often leads to a mirrored solution that fits the other rows of the group poorly.
            if (P.fs.link == SQRT && !cross_zero) for (Index i = 0; i < P.n; ++i) if (P.y[i] > 0 && eta[i] * (eta[i] + deta[i]) <= 0 && deta[i] != 0) step = std::min(step, -0.9 * eta[i] / deta[i]);
            const double slack = std::max(1e-13, 1e-15 * std::sqrt(double(P.n))) * (1 + std::fabs(p)); // rounding error of the sum over the rows
            const Vec eta0 = eta;
            for (int h = 0; h < 40; ++h) {
                eta.noalias() = eta0 + step * deta;
                ll = evaluate_rows(eta, 2);
                const Vec un = u + step * du, bn = border ? Vec(beta + step * db) : beta;
                const double pn = -ll + pen(un, bn);
                if (std::isfinite(pn) && pn <= p + slack) { u = un; beta = bn; p = pn; ok = true; break; }
                step *= 0.5;
            }
            if (!ok) { // no further decrease is representable
                eta = eta0; evaluate_rows(eta, 2);
                return dec < 1e-6 && !factored_modified ? p : kInf;
            }
        }
        return kInf;
    }

    // Selected inverse: blocks of H^{-1}, or of M with the weights omega, for coefficients that share a row.
    void selected_inverse() {
        if (F == 0) return;
        if (q2 > 0) {
            if (iterative) estimated_part(); else if (sparse) sparse_inverse(); else if (P.omega.size()) {
                Mat Li = Mat::Identity(q2, q2); S.triangularView<Eigen::Lower>().solveInPlace(Li); Sinv.noalias() = Li.transpose() * P.omega.tail(q2).asDiagonal() * Li;
            } else dense_inverse(S, Sinv, threads());
            // H20_j = -S^{-1}[R_j, R_j] V_j with V_j = W_j L_j^{-1}
            parallel_chunks(m0, chunk0(), threads(), [&](Index b, Index e, int) {
                for (Index j = b; j < e; ++j) {
                    const Index rj = rptr[j + 1] - rptr[j]; const double* a = A.data() + j * K0 * K0;
                    double* v = V_(j); const double* wj = B.data() + rptr[j] * K0;
                    std::copy(wj, wj + rj * K0, v);
                    for (int c = K0 - 1; c >= 0; --c) {
                        double* x = v + c * rj;
                        for (int m = c + 1; m < K0; ++m) { const double l = a[m + c * K0]; const double* y = v + m * rj; for (Index r = 0; r < rj; ++r) x[r] -= l * y[r]; }
                        const double d = 1 / a[c + c * K0]; for (Index r = 0; r < rj; ++r) x[r] *= d;
                    }
                }
            });
            if (iterative) parallel_chunks(m0, chunk0(), threads(), [&](Index b, Index e, int) { // with Ds in place of S^{-1}
                for (Index j = b; j < e; ++j) {
                    const Index rj = rptr[j + 1] - rptr[j]; const int* rr = rrow.data() + rptr[j];
                    for (Index r = 0; r < rj;) {
                        const int f = cfac[rr[r]], K = P.fac[f].K; const double* iv = Ds.data() + dpos[f] + (rr[r] - P.fac[f].off) * K;
                        for (int m = 0; m < K0; ++m) { const double* v = V_(j) + m * rj; for (int a = 0; a < K; ++a) { double y = 0; for (int c = 0; c < K; ++c) y += iv[a + c * K] * v[r + c]; H20[rptr[j] * K0 + m * rj + r + a] = -y; } }
                        r += K;
                    }
                }
            });
            std::vector<std::vector<double>> work(threads());
            if (!iterative) parallel_chunks(q2, chunk2(), threads(), [&](Index b, Index e, int th) {
                auto& x = work[th]; if (sparse && x.empty()) x.assign(q2, 0.0);
                for (Index c = b; c < e; ++c) {
                    const double* col;
                    if (sparse) { for (SpMat::InnerIterator it(Sinv_sp, c); it; ++it) x[it.row()] = it.value(); col = x.data(); }
                    else col = Sinv.data() + c * q2;
                    for (Index k = cptr[c]; k < cptr[c + 1]; ++k) {
                        const Index j = cj[k], rj = rptr[j + 1] - rptr[j]; const int* rr = rrow.data() + rptr[j];
                        for (int m = 0; m < K0; ++m) {
                            const double* v = V_(j) + m * rj; double y = 0;
                            for (Index r = 0; r < rj; ++r) y += col[rr[r]] * v[r];
                            H20[rptr[j] * K0 + m * rj + cpos[k]] = -y;
                        }
                    }
                    if (sparse) for (SpMat::InnerIterator it(Sinv_sp, c); it; ++it) x[it.row()] = 0;
                }
            });
        }
        parallel_chunks(m0, chunk0(), threads(), [&](Index b, Index e, int) {
            Mat Li(K0, K0);
            for (Index j = b; j < e; ++j) {
                Eigen::Map<const Mat> L(A.data() + j * K0 * K0, K0, K0);
                Eigen::Map<Mat> H(H00.data() + j * K0 * K0, K0, K0);
                if (K0 == 1) H(0, 0) = 1 / (L(0, 0) * L(0, 0));
                else if (wide()) { dense_inverse(L, Li, threads()); H = Li; }
                else { Li.setIdentity(); L.triangularView<Eigen::Lower>().solveInPlace(Li); H.noalias() = Li.transpose() * Li; }
                if (P.omega.size()) H *= P.omega[j * K0];
                const Index rj = rptr[j + 1] - rptr[j];
                for (int c = 0; rj && c < K0; ++c) for (int r = 0; r < K0; ++r) {
                    const double *v = V_(j) + r * rj, *h = H20.data() + rptr[j] * K0 + c * rj;
                    double x = 0; for (Index m = 0; m < rj; ++m) x += v[m] * h[m];
                    H(r, c) -= x;
                }
            }
        });
    }
    std::vector<double> Vwork;
    double* V_(Index j) { return Vwork.data() + rptr[j] * K0; }

    // Entries of S^{-1} on the pattern of the sparse Cholesky factor (Takahashi's
    // recursion, columns from last to first), then in the original order.
    void sparse_inverse() {
        const SpMat& L = sllt.matrixL().nestedExpression();
        const int *op = L.outerIndexPtr(), *ip = L.innerIndexPtr(); const double* lx = L.valuePtr();
        std::vector<double> Zx(L.nonZeros()), y(q2, 0.0), lj(q2, 0.0);
        for (Index j = q2 - 1; j >= 0; --j) {
            const double d = lx[op[j]];
            for (int k = op[j] + 1; k < op[j + 1]; ++k) { lj[ip[k]] = lx[k]; y[ip[k]] = 0; }
            for (int k = op[j] + 1; k < op[j + 1]; ++k) { // column c = ip[k] of the inverse
                const int c = ip[k]; const double lc = lx[k];
                y[c] += Zx[op[c]] * lc;
                double add = 0;
                for (int m = op[c] + 1; m < op[c + 1]; ++m) { const int r = ip[m]; const double z = Zx[m]; add += z * lj[r]; y[r] += z * lc; }
                y[c] += add;
            }
            double diag = pivot_weight(j) / d;
            for (int k = op[j] + 1; k < op[j + 1]; ++k) { const double z = -y[ip[k]] / d; Zx[k] = z; diag -= z * lx[k]; }
            Zx[op[j]] = diag / d;
            for (int k = op[j] + 1; k < op[j + 1]; ++k) {
                const int c = ip[k]; lj[c] = 0; y[c] = 0;
                // entries of y outside the pattern of column j
                for (int m = op[c] + 1; m < op[c + 1]; ++m) y[ip[m]] = 0;
            }
        }
        // P S P' = L L'; map back and make symmetric
        const auto& inv = sllt.permutationPinv().indices();
        typedef Eigen::Triplet<double> Tr;
        if (Sinv_sp.nonZeros() == 0) {
            std::vector<Tr> tr; tr.reserve(2 * L.nonZeros());
            for (Index j = 0; j < q2; ++j) for (int k = op[j]; k < op[j + 1]; ++k) {
                const int r = perm_(inv, ip[k]), c = perm_(inv, static_cast<int>(j));
                tr.emplace_back(r, c, 1.0); if (r != c) tr.emplace_back(c, r, 1.0);
            }
            Sinv_sp.resize(q2, q2); Sinv_sp.setFromTriplets(tr.begin(), tr.end()); Sinv_sp.makeCompressed();
            lp_map.resize(2 * L.nonZeros());
            for (Index j = 0; j < q2; ++j) for (int k = op[j]; k < op[j + 1]; ++k) {
                const int r = perm_(inv, ip[k]), c = perm_(inv, static_cast<int>(j));
                lp_map[2 * k] = locate(r, c); lp_map[2 * k + 1] = locate(c, r);
            }
        }
        for (Index k = 0; k < L.nonZeros(); ++k) { Sinv_sp.valuePtr()[lp_map[2 * k]] = Zx[k]; Sinv_sp.valuePtr()[lp_map[2 * k + 1]] = Zx[k]; }
    }
    template <class I> static int perm_(const I& inv, int k) { return inv.size() ? inv[k] : k; }
    int locate(int r, int c) const {
        const int *b = Sinv_sp.innerIndexPtr() + Sinv_sp.outerIndexPtr()[c], *e = Sinv_sp.innerIndexPtr() + Sinv_sp.outerIndexPtr()[c + 1];
        return static_cast<int>(std::lower_bound(b, e, r) - Sinv_sp.innerIndexPtr());
    }
    double sinv(Index r, Index c) const {
        if (iterative) {
            const int f = cfac[r]; if (cfac[c] != f) return 0;
            const Index off = P.fac[f].off, K = P.fac[f].K, l = (r - off) / K;
            return (c - off) / K == l ? Ds[dpos[f] + l * K * K + (r - off) % K + ((c - off) % K) * K] : 0;
        }
        return sparse ? Sinv_sp.valuePtr()[locate(static_cast<int>(r), static_cast<int>(c))] : Sinv(r, c);
    }

    // r = H_uu^{-1} t_i restricted to the coefficients of row i; returns t_i' r.
    // `pre`, if given, already holds H00 t_i for factor 0.
    double row_inverse(Index i, double* r, const double* pre = nullptr) const {
        const Index j = P.fac[0].lev[i]; const double* t0 = P.fac[0].T.data() + i * K0;
        const double* H = H00.data() + j * K0 * K0;
        if (pre) std::copy(pre, pre + K0, r);
        else for (int a = 0; a < K0; ++a) { double x = 0; for (int b = 0; b < K0; ++b) x += H[a + b * K0] * t0[b]; r[a] = x; }
        const Index rj = rptr[j + 1] - rptr[j]; const double* H2 = H20.data() + rptr[j] * K0;
        int o = K0;
        for (int f = 1; f < F; ++f) {
            const Factor& g = P.fac[f]; const double* t = g.T.data() + i * g.K;
            for (int a = 0; a < g.K; ++a) {
                double x = 0;
                for (int m = 0; m < K0; ++m) { const double h = H2[m * rj + g.pos[i] + a]; x += h * t0[m]; r[m] += h * t[a]; }
                for (int f2 = 1; f2 < F; ++f2) {
                    const Factor& g2 = P.fac[f2]; const double* t2 = g2.T.data() + i * g2.K;
                    for (int b = 0; b < g2.K; ++b) x += sinv(g.off + Index(g.lev[i]) * g.K + a, g2.off + Index(g2.lev[i]) * g2.K + b) * t2[b];
                }
                r[o + a] = x;
            }
            o += g.K;
        }
        if (iterative) {
            const Index N = XP.cols(); double tx[1024], ty[1024];
            for (Index k = 0; k < N; ++k) tx[k] = ty[k] = 0;
            for (int f = 0; f < F; ++f) { const Factor& g = P.fac[f]; const double* t = g.T.data() + i * g.K; const Index at = coef(f, i);
                for (int a = 0; a < g.K; ++a) { const double *x = XP.data() + (at + a) * N, *y = YP.data() + (at + a) * N; for (Index k = 0; k < N; ++k) { tx[k] += t[a] * x[k]; ty[k] += t[a] * y[k]; } } }
            o = 0;
            for (int f = 0; f < F; ++f) { const Index at = coef(f, i); for (int a = 0; a < P.fac[f].K; ++a) { const double *x = XP.data() + (at + a) * N, *y = YP.data() + (at + a) * N; double v = 0; for (Index k = 0; k < N; ++k) v += x[k] * ty[k] + y[k] * tx[k]; r[o++] += v; } }
        }
        double h = 0; o = 0;
        for (int f = 0; f < F; ++f) { const double* t = P.fac[f].T.data() + i * P.fac[f].K; for (int a = 0; a < P.fac[f].K; ++a) h += t[a] * r[o++]; }
        return h;
    }

    // Objective -log L plus any penalty and, if grad is given, its gradient.
    double objective(const Vec& psi, Vec* grad, double tol = 1e-10) {
        if (gram) return gprofile ? gram_profile(psi, grad) : gram_value(psi, grad);
        double f = likelihood(psi, grad, tol);
        if (P.soft > 0 && !border && std::isfinite(f)) f += soft_penalty(psi, grad);
        return std::isfinite(f) ? f : kInf;
    }

    // Minus the penalty of Sterzinger and Kosmidis (2023, equations 4 and 5) for binary
    // and binomial responses: P.soft times
    //   log det(X'W X) / 2 + sum_a D(log |l_aa|) + sum_{a > b} D(l_ab),
    // where W holds the expected information weights of the model without random
    // effects, l is the Cholesky factor of a covariance matrix, and
    // D(x) = -x^2 / 2 for |x| <= 1 and -|x| + 1/2 otherwise. With J = X'WX and
    // h_i = x_i' J^{-1} x_i, the derivative of the first part is sum_i h_i W_i' x_i / 2.
    // Structured covariance matrices use the diagonal only, with weight 1/k when all
    // standard deviations are equal by assumption. Requires set_parameters().
    // Working weights of the regression without random effects at the linear predictor e0, and their derivatives.
    void soft_weights(const Vec& e0, Vec& W, Vec& dW) const {
        W.resize(P.n); dW.resize(P.n); FamilySpec b = P.fs; b.fam = BINOMIAL; b.zi = b.disp = b.shape = false;
        const double one = 1, zero = 0;
            parallel_chunks(P.n, std::max<Index>(1, P.n / 1024), threads(), [&](Index lo, Index hi, int) {
                for (Index i = lo; i < hi; ++i) { // expectation over y = 0, 1 of the observed information
                    double l[2], s1[2], w1[2], d1[2];
                    for (int y = 0; y < 2; ++y) {
                        EvalIn in{y ? &one : &zero, &one, &one, &e0[i], {nullptr, nullptr, nullptr}};
                        EvalOut o; o.s = s1 + y; o.w = w1 + y; o.dw = d1 + y; l[y] = std::exp(evaluate(b, in, 1, o, 3, false));
                    }
                    const double m = P.size[i] * P.wt[i];
                    W[i] = m * (l[0] * w1[0] + l[1] * w1[1]);
                    dW[i] = m * (l[0] * (s1[0] * w1[0] + d1[0]) + l[1] * (s1[1] * w1[1] + d1[1]));
                }
            });
    }
    // x_i'J^{-1}x_i for the rows of X, from the Cholesky factor L of J
    void soft_leverage(const Mat& L, Vec& h) const {
        h.resize(P.n);
        if (P.Xs.on) {
            Mat V; dense_inverse(L, V, threads());
            parallel_chunks(P.n, 1024, threads(), [&](Index b, Index e, int) { for (Index i = b; i < e; ++i) { double s = 0; for (Index k = P.Xs.ptr[i]; k < P.Xs.ptr[i + 1]; ++k) { const double* v = V.data() + Index(P.Xs.col[k]) * P.p; double t = 0; for (Index r = P.Xs.ptr[i]; r < P.Xs.ptr[i + 1]; ++r) t += P.Xs.x[r] * v[P.Xs.col[r]]; s += t * P.Xs.x[k]; } h[i] = s; } });
        } else { const Mat Q = L.triangularView<Eigen::Lower>().solve(P.X.transpose()); h = Q.colwise().squaredNorm().transpose(); }
    }
    void xt_add(const Vec& v, double c, Vec& out) const { // the first p elements of out += c X'v
        if (P.Xs.on) { for (Index i = 0; i < P.n; ++i) P.Xs.add(i, c * v[i], out.data()); } else out.head(P.p).noalias() += c * (P.X.transpose() * v);
    }
    double soft_penalty(const Vec& psi, Vec* grad) {
        double pen = 0; const int o0 = nbeta_outer();
        if (P.p) {
            Vec W, dW, e0; fixed_part(e0); soft_weights(e0, W, dW);
            Mat J; x_crossproduct(W, J); if (!dense_cholesky(J, threads())) return kInf;
            pen -= P.soft * J.diagonal().array().log().sum();
            if (grad) { Vec h; soft_leverage(J, h); xt_add(h.cwiseProduct(dW), -0.5 * P.soft, *grad); }
        }
        const auto D = [](double x) { const double a = std::fabs(x); return a <= 1 ? -0.5 * x * x : 0.5 - a; };
        const auto dD = [](double x) { return x > 1 ? -1.0 : x < -1 ? 1.0 : -x; };
        for (const auto& t : P.terms) {
            const double* th = psi.data() + o0 + t.start; double* g = grad ? grad->data() + o0 + t.start : nullptr;
            if (t.type == 11) { // known covariance matrix: one standard deviation
                const double x = std::log(std::fabs(th[0])); pen -= P.soft * D(x); if (g) g[0] -= P.soft * dD(x) / th[0];
                continue;
            }
            const bool hom = t.type == 2 || t.type == 4 || t.type == 5 || t.type == 8 || t.type == 9 || t.type == 10;
            const double c = P.soft / (hom ? t.k : 1); Mat G = Mat::Zero(t.k, t.rank());
            const auto L = P.fac[t.factor].Lambda.block(t.zcol, t.col, t.k, t.rank());
            for (int a = 0; a < t.k; ++a) {
                // For structured matrices the standard deviation is the norm of the row.
                const double sd = t.type == 0 ? std::fabs(L(a, a)) : L.row(a).norm(), x = std::log(sd);
                pen -= c * D(x);
                if (t.type == 0) { G(a, a) = -c * dD(x) / L(a, a); for (int b = 0; b < a; ++b) { pen -= c * D(L(a, b)); G(a, b) = -c * dD(L(a, b)); } }
                else G.row(a) = -c * dD(x) / (sd * sd) * L.row(a);
            }
            if (g) t.chain(th, G, g);
        }
        return pen;
    }

    // With several predictors, and for some families and links (such as the Gamma family with
    // an identity link or the Gaussian family with a log link), the joint density of the random
    // effects need not be log-concave, and H can become singular along the path of the mode, where
    // the Laplace approximation goes to infinity. For log-concave densities all eigenvalues of H,
    // and so all pivots, are at least 1. Points with a pivot below `guard` are rejected.
    double guard = 0;
    double smallest_pivot() const {
        if (P.hidden) return pivots().cwiseQuotient(pivot0).minCoeff();
        double x = kInf;
        for (Index j = 0; j < m0; ++j) for (int c = 0; c < K0; ++c) { const double l = A[j * K0 * K0 + c * (K0 + 1)]; x = std::min(x, l * l); }
        if (q2 > 0 && !sparse) x = std::min(x, S.diagonal().array().square().minCoeff());
        if (q2 > 0 && sparse) { const SpMat& L = sllt.matrixL().nestedExpression(); for (Index c = 0; c < q2; ++c) { const double l = L.valuePtr()[L.outerIndexPtr()[c]]; x = std::min(x, l * l); } }
        return x;
    }

    double likelihood(const Vec& psi, Vec* grad, double tol) {
        if (gh_node.size()) return P.fs.multi ? agq_frozen(psi, grad) : agq(psi, grad);
        ++neval;
        if (!psi.allFinite() || !set_parameters(psi)) return kInf;
        double val = find_mode(tol);
        if (!std::isfinite(val) || (guard > 0 && F > 0 && smallest_pivot() < guard)) return kInf;
        val += 0.5 * logdet_u - P.constant; if (rc.on) val += rc.logdet;
        if (iterative) { if (!run_probes()) return kInf; val += 0.5 * (dir_ld + probe_ld.mean()); }
        if (border) val += 0.5 * logdet_c - P.logdet_x - 0.9189385332046727 * P.p;
        else if (P.beta_prec > 0) val += 0.5 * P.beta_prec * (P.beta_pen.array() * beta.array().square()).sum();
        // remaining quadratic decrease in p
        val -= 0.5 * last_dec;
        const int o0 = nbeta_outer();
        if (P.extra_rows > 0) val += 0.5 * P.extra_rows * a[0][0];
        val += wall();
        if (P.cov_shape > 0) for (int f = 0; f < F; ++f) if (!shares(f)) val -= P.cov_shape * P.fac[f].Lambda.diagonal().array().abs().log().sum();
        if (P.cov_shape > 0) for (const auto& q : pt) val -= P.cov_shape * std::log(std::fabs(q.sd));
        if (grad) { grad->setZero(npar()); val += gradient(psi, *grad, o0); }
        return val;
    }

    // Exact gradient at the mode. With h_i = t_i' H^{-1} t_i, c = h * w' / 2,
    // v = H^{-1} T'c, e = T v and z = c - w * e:
    //   d beta:   X'(z - s)
    //   d Lambda: sum_i [(z_i - s_i) z_i u' + s_i z_i v' + w_i z_i (H^{-1} t_i)']
    //   d aux:    A'(-l_a + h * w_a / 2 + e * s_a)
    // (T includes X when beta is integrated out.) Returns the first-order
    // correction of log det(H) / 2 for the last, not taken, Newton step.
    bool keep_rows = false; Vec vkeep; // for cluster_parts()
    double gradient(const Vec& psi, Vec& grad, int o0) {
        evaluate_rows(eta, 3);
        selected_inverse();
        const int p = P.p; int Kt = 0; Index G2 = 0;
        for (const auto& g : P.fac) { Kt += g.K; G2 += Index(g.Kzc) * g.Kc; } // G2: elements of Lambda, without the columns of position terms
        if (pt.size()) { position_derivatives(); for (auto& q : pt) q.RX.resize(P.n, q.k); }
        const int Kc0 = F > 0 ? P.fac[0].Kc : 0, Kz0 = F > 0 ? P.fac[0].Kzc : 0, Zs0 = F > 0 ? P.fac[0].Kz : 0; const Index G0 = Index(Kc0) * Kz0;
        Vec h(P.n);
        const bool big = F > 0 && K0 > kBig;
        RMat R0;
        if (big) {
            R0.resize(P.n, K0);
            if (const PosTerm* field = one_field()) field_rows(*field, R0); else parallel_chunks(m0, chunk0(), threads(), [&](Index b, Index e, int) {
                for (Index j = b; j < e; ++j) {
                    const Index r0 = ptr0[j], nj = ptr0[j + 1] - r0;
                    R0.middleRows(r0, nj).noalias() = Eigen::Map<const RMat>(P.fac[0].T.data() + r0 * K0, nj, K0) * Eigen::Map<const Mat>(H00.data() + j * K0 * K0, K0, K0);
                }
            });
        }
        Mat Ci; if (border && p) Ci = Cllt.solve(Mat::Identity(p, p));
        Vec Gsum = parallel_sum(P.n, wide() ? 32 : 1024, G2, threads(), [&](Index b, Index e, int, double* acc) {
            std::vector<double> r(Kt + 1); Vec x(p), cx(p);
            for (Index i = b; i < e; ++i) {
                double hi = F ? row_inverse(i, r.data(), big ? R0.data() + i * K0 : nullptr) : 0;
                if (border && p) {
                    x.setZero(); add_x(i, 1, x.data());
                    for (int f = 0; f < F; ++f) for (int a = 0; a < P.fac[f].K; ++a) x.noalias() -= Tptr(f, i)[a] * KX.row(coef(f, i) + a).transpose();
                    cx.noalias() = Ci * x;
                    hi += x.dot(cx);
                    int o = 0;
                    for (int f = 0; f < F; ++f) for (int a = 0; a < P.fac[f].K; ++a) r[o++] -= KX.row(coef(f, i) + a).dot(cx);
                }
                h[i] = hi;
                int o = 0; double* G = acc;
                for (int f = 0; f < F; ++f) {
                    const int K = P.fac[f].K, Kc = P.fac[f].Kc, Kr = P.fac[f].Kzc; const double* z = P.fac[f].Z.data() + i * P.fac[f].Kz;
                    for (auto& q : pt) if (q.factor == f) for (int c = 0; c < q.k; ++c) q.RX(i, c) = w[i] * r[o + q.col + c];
                    if (f == 0 && big) for (int c = 0; c < K; ++c) R0(i, c) = w[i] * r[c];
                    else for (int c = 0; c < Kc; ++c) { const double x = w[i] * r[o + c]; for (int a = 0; a < Kr; ++a) G[a + c * Kr] += x * z[a]; }
                    o += K; G += Kr * Kc;
                }
            }
        });
        if (big && Kc0) Gsum.head(G0) += parallel_sum(P.n, 1024, G0, threads(), [&](Index b, Index e, int, double* acc) {
            Eigen::Map<Mat>(acc, Kz0, Kc0).noalias() += P.fac[0].Z.block(b, 0, e - b, Kz0).transpose() * R0.block(b, 0, e - b, Kc0);
        });
        Vec cvec, gu(q), v, vb, ev, z, ax[3]; RMat hz; const bool multi = P.fs.multi;
        if (multi) third(h, cvec, ax, hz); else cvec = 0.5 * h.cwiseProduct(dw);
        double corr = 0;
        const bool cw = P.fs.constant_weight();
        if (!cw) {
            tmultiply(cvec, gu);
            const Vec gb = border && p ? xt(cvec) : Vec(Vec::Zero(p));
            solve_full(gu, gb, v, vb);
            corr = v.dot(last_grad_u) + (border && p ? vb.dot(last_grad_b) : 0);
            multiply(v, border && p ? &vb : nullptr, ev);
            z = cvec - w.cwiseProduct(ev);
        } else { v = Vec::Zero(q); ev = Vec::Zero(P.n); z = Vec::Zero(P.n); }
        const Vec zs = z - s;
        if (Kc0) Gsum.head(G0) += parallel_sum(m0, 1, G0, threads(), [&](Index b, Index e, int, double* acc) {
            Vec x(Kz0), y(Kz0);
            for (Index j = b; j < e; ++j) {
                x.setZero(); y.setZero();
                for (int i = ptr0[j]; i < ptr0[j + 1]; ++i) { const double* zi = P.fac[0].Z.data() + Index(i) * Zs0; for (int a = 0; a < Kz0; ++a) { x[a] += zs[i] * zi[a]; y[a] += s[i] * zi[a]; } }
                const double *ul = u.data() + j * K0, *vl = v.data() + j * K0;
                for (int c = 0; c < Kc0; ++c) for (int a = 0; a < Kz0; ++a) acc[a + c * Kz0] += x[a] * ul[c] + y[a] * vl[c];
            }
        });
        if (F > 1) Gsum += parallel_sum(P.n, 1024, G2, threads(), [&](Index b, Index e, int, double* acc) {
            acc += G0;
            for (int f = 1; f < F; ++f) {
                const int Kc = P.fac[f].Kc, Kr = P.fac[f].Kzc;
                for (Index i = b; i < e; ++i) {
                    const double *zi = P.fac[f].Z.data() + i * P.fac[f].Kz, *ul = u.data() + coef(f, i), *vl = v.data() + coef(f, i);
                    for (int c = 0; c < Kc; ++c) { const double x = zs[i] * ul[c] + s[i] * vl[c]; for (int a = 0; a < Kr; ++a) acc[a + c * Kr] += x * zi[a]; }
                }
                acc += Kr * Kc;
            }
        });
        if (multi) { for (int k = 0; k < 3; ++k) if (this->a[k].size()) for (Index i = 0; i < P.nobs; ++i) for (int d = 0; d < P.D; ++d) ax[k][i] += ev[i * P.nrow + d] * hz(i, d + 4 * k); }
        else for (int k = 0; k < 3; ++k) if (this->a[k].size()) ax[k] = -la[k] + 0.5 * h.cwiseProduct(wa[k]) + ev.cwiseProduct(sa[k]);
        if (keep_rows) { zrow = zs; vkeep = v; for (int k = 0; k < 3; ++k) arow[k] = ax[k]; }
        assemble(psi, grad, o0, zs, Gsum, ax);
        for (auto& q : pt) { // the elements for these terms are not set by assemble()
            Mat g = position_gradient(q, zs, v);
            if (P.cov_shape > 0) g(0, 0) -= P.cov_shape / q.sd;
            double dw; range_wall(q, &dw); g(1, 0) += dw;
            if (multi && P.part[q.factor][q.zcol] > 0 && std::fabs(q.sd) > P.max_sd) g(0, 0) += 2 * (std::fabs(q.sd) - P.max_sd) * (q.sd > 0 ? 1 : -1);
            grad.segment(o0 + q.start, 2) += g.col(0);
        }
        if (rc.on) { const Mat g = correlation_gradient(); grad.segment(o0 + P.ntheta, nd()) = g.col(0).head(nd()); grad.segment(o0 + rc.start, rc.npar()) = g.col(0).tail(rc.npar()); }
        return corr;
    }

    // The part of the gradient with respect to Lambda that comes from the rows of
    // each of m clusters (columns). zrow and arow hold the other parts by row. When
    // every level of every factor lies in one cluster, the clusters are independent
    // and these are the gradients of their own likelihoods.
    Mat cluster_parts(const Vec& psi, const int* cl, int m) {
        if (iterative) throw std::runtime_error("this calculation is not available with the iterative solver");
        Vec g; border = false; keep_rows = true; const double value = likelihood(psi, &g, 1e-16); keep_rows = false;
        if (!std::isfinite(value)) throw std::runtime_error("the likelihood could not be evaluated at these parameter values"); // the rows are not filled
        int Kt = 0; Index G2 = 0; for (const auto& f : P.fac) { Kt += f.K; G2 += Index(f.Kzc) * f.Kc; }
        Mat out = Mat::Zero(G2, m); std::vector<double> r(Kt + 1);
        if (F > 0) for (Index i = 0; i < P.n; ++i) {
            row_inverse(i, r.data(), nullptr);
            double* G = out.col(cl[i / P.nrow]).data(); int o = 0;
            for (int f = 0; f < F; ++f) {
                const int K = P.fac[f].K, Kc = P.fac[f].Kc, Kr = P.fac[f].Kzc; const double *z = P.fac[f].Z.data() + i * P.fac[f].Kz, *ul = u.data() + coef(f, i), *vl = vkeep.data() + coef(f, i);
                for (int c = 0; c < Kc; ++c) { const double x = w[i] * r[o + c] + zrow[i] * ul[c] + s[i] * vl[c]; for (int a = 0; a < Kr; ++a) G[a + c * Kr] += x * z[a]; }
                o += K; G += Kr * Kc;
            }
        }
        std::vector<Index> at(F + 1, 0); for (int f = 0; f < F; ++f) at[f + 1] = at[f] + Index(P.fac[f].Kzc) * P.fac[f].Kc;
        for (int f = 0; f < F; ++f) if (shares(f)) out.middleRows(at[P.fac[f].owner], at[f + 1] - at[f]) += out.middleRows(at[f], at[f + 1] - at[f]).eval();
        return out;
    }

    // Gradient in psi from the derivatives with respect to the rows of X beta (zs)
    // and of the auxiliary predictors (ax), and to the elements of Lambda (Gsum).
    void assemble(const Vec& psi, Vec& grad, int o0, const Vec& zs, const Vec& Gsum, const Vec* ax) {
        const int p = P.p;
        if (!border && p) {
            grad.head(p) = xt(zs);
            if (P.beta_prec > 0) grad.head(p).array() += P.beta_prec * P.beta_pen.array() * beta.array();
        }
        const double* G = Gsum.data();
        std::vector<Mat> Gf(F);
        for (int f = 0; f < F; ++f) {
            const int Kc = P.fac[f].Kc, Kr = P.fac[f].Kzc; if (!Kc) continue;
            if (shares(f)) Gf[P.fac[f].owner] += Eigen::Map<const Mat>(G, Kr, Kc); else Gf[f] = Eigen::Map<const Mat>(G, Kr, Kc);
            G += Kr * Kc; if (shares(f)) continue;
            if (P.cov_shape > 0) for (int a = 0; a < Kc; ++a) Gf[f](a, a) -= P.cov_shape / P.fac[f].Lambda(a, a);
            if (P.fs.multi) for (int c = 0; c < Kr; ++c) if (P.part[f][c] > 0) { const double r = P.fac[f].Lambda.row(c).norm(); if (r > P.max_sd) Gf[f].row(c) += 2 * (r - P.max_sd) / r * P.fac[f].Lambda.row(c).head(Kc); }
        }
        for (const auto& t : P.terms) if (t.type != POSITION) t.chain(psi.data() + o0 + t.start, Gf[t.factor].block(t.zcol, t.col, t.k, t.rank()), grad.data() + o0 + t.start);
        int o = o0 + P.ntheta;
        if (P.fs.fam == ORDINAL) {
            Vec gc = Vec::Zero(nc());
            for (Index i = 0; i < P.n; ++i) { const int c = static_cast<int>(P.y[i]); if (c <= nc()) gc[c - 1] += ax[0][i]; if (c > 1) gc[c - 2] += ax[1][i]; }
            for (int k = nc() - 1; k > 0; --k) { grad[o + k] = gc[k] * std::exp(psi[o + k]); gc[k - 1] += gc[k]; }
            grad[o] = gc[0];
            return;
        }
        if (nd()) { grad.segment(o, nd()).noalias() = P.Ad.transpose() * ax[0]; if (P.extra_rows > 0) grad[o] += 0.5 * P.extra_rows * P.Ad(0, 0); o += nd(); }
        if (P.fs.fam == ORDBETA) { cut_gradient(ax[1].sum(), ax[2].sum(), psi.data() + o, grad.data() + o); return; }
        if (ns()) { grad[o] = ax[1].sum(); o += 1; }
        if (nz()) grad.segment(o, nz()).noalias() = P.Az.transpose() * ax[2];
    }

    // R <- L^{-T} R where H_uu = L L' is the block factorization (elimination
    // order: factor 0, then the rest), so that columns N(0, I) become N(0, H^{-1}).
    void half_solve(RMat& R) {
        if (F == 0) return;
        if (iterative) throw std::runtime_error("this calculation is not available with the iterative solver");
        const Index p = R.cols();
        if (q2 > 0) {
            if (sparse) {
                Mat R2 = R.bottomRows(q2);
                sllt.matrixU().solveInPlace(R2);
                if (sllt.permutationPinv().size()) R2 = sllt.permutationPinv() * R2;
                R.bottomRows(q2) = R2;
            } else { auto R2 = R.bottomRows(q2); S.transpose().triangularView<Eigen::Upper>().solveInPlace(R2); }
        }
        parallel_chunks(m0, chunk0(), threads(), [&](Index b, Index e, int) { for (Index j = b; j < e; ++j) back_block(j, R.data(), p); });
    }

    // Second-order term of the Laplace expansion of the log likelihood. With k3, k4
    // the third and fourth derivatives of -loglik in eta and S = T H^{-1} T',
    //   e = -sum k4 S_ii^2 / 8 + d' H^{-1} d / 8 + sum_ij k3_i k3_j S_ij^3 / 12,
    // where d = T'(k3 * diag S). The last sum equals the variance of
    // sum_i k3_i (x_i^3 - 3 S_ii x_i) / 6 for x ~ N(0, S) divided by 2; it is
    // computed exactly for one grouping factor and otherwise averaged over the
    // supplied standard normal draws (q x ndraw).
    double laplace_correction(const Vec& psi, const RMat& eps) {
        if (F == 0 || P.fs.constant_weight()) return 0;
        if (P.fs.multi) return std::numeric_limits<double>::quiet_NaN();
        border = false;
        if (!psi.allFinite() || !set_parameters(psi) || !std::isfinite(find_mode(1e-18))) return std::numeric_limits<double>::quiet_NaN();
        const Index n = P.n;
        Vec k4(n); const Vec e0 = eta; const double h = 1e-3;
        eta = e0.array() + h; evaluate_rows(eta, 3); k4 = dw;
        eta = e0.array() - h; evaluate_rows(eta, 3); k4 = (k4 - dw) / (2 * h);
        eta = e0; evaluate_rows(eta, 3);
        const Vec k3 = dw;
        selected_inverse();
        int Kt = 0; for (const auto& g : P.fac) Kt += g.K;
        Vec sd(n);
        parallel_chunks(n, 1024, threads(), [&](Index b, Index e, int) { std::vector<double> r(Kt); for (Index i = b; i < e; ++i) sd[i] = row_inverse(i, r.data()); });
        double out = -0.125 * (k4.array() * sd.array().square()).sum();
        Vec d; tmultiply(k3.cwiseProduct(sd), d);
        RMat v = d; solve_u(v);
        out += 0.125 * d.dot(v.col(0));
        if (F == 1) {
            const Vec t3 = parallel_sum(m0, chunk0(), 1, threads(), [&](Index b, Index e, int, double* acc) {
                for (Index j = b; j < e; ++j) {
                    Eigen::Map<const Mat> H(H00.data() + j * K0 * K0, K0, K0);
                    for (int i = ptr0[j]; i < ptr0[j + 1]; ++i) {
                        const Vec r = H * Eigen::Map<const Vec>(Tptr(0, i), K0);
                        double x = 0;
                        for (int l = ptr0[j]; l < i; ++l) { double c = 0; const double* t = Tptr(0, l); for (int a = 0; a < K0; ++a) c += t[a] * r[a]; x += k3[l] * c * c * c; }
                        acc[0] += k3[i] * (2 * x + k3[i] * sd[i] * sd[i] * sd[i]);
                    }
                }
            });
            return out + t3[0] / 12;
        }
        RMat R = eps; half_solve(R);
        const Index nd = R.cols();
        const Vec g = parallel_sum(n, 1024, nd, threads(), [&](Index b, Index e, int, double* acc) {
            Vec x(nd);
            for (Index i = b; i < e; ++i) {
                x.setZero();
                for (int f = 0; f < F; ++f) for (int a = 0; a < P.fac[f].K; ++a) x.noalias() += Tptr(f, i)[a] * R.row(coef(f, i) + a).transpose();
                Eigen::Map<Eigen::ArrayXd>(acc, nd) += k3[i] * (x.array().cube() - 3 * sd[i] * x.array());
            }
        });
        return out + g.squaredNorm() / nd / 72; // E g^2 = 6 sum_ij k3_i k3_j S_ij^3
    }

    // Quadrature for one grouping factor when random effects enter several predictors.
    // The integral over u of level j is that of the N(0, I) density times the likelihood, and
    // the nodes are u_g = c_j + C_j x_g. The centers c_j and scales C_j are the posterior means and
    // Cholesky factors of the posterior covariance matrices of u at the parameters given to
    // place_nodes(), found by repeated quadrature. They stay fixed while psi changes, so the
    // gradient is the average over the nodes, with their posterior weights, of the
    // derivatives of the log likelihood at fixed u. Nothing here depends on the curvature at a
    // mode, so posterior densities with two modes or without a proper curvature are no problem.
    // Far from the parameters at which they were placed, the nodes can miss a posterior density
    // or see it at one node only, and the sum can then be far too large. Such points,
    // where one node has most of the weight of a level, are rejected.
    bool placed = false; Vec most; Mat center; std::vector<double> root;
    void nodes(Mat& XN, Vec& lw) const {
        const int nq = static_cast<int>(gh_node.size()); Index npt = 1; for (int d = 0; d < K0; ++d) npt *= nq;
        XN.resize(K0, npt); lw.resize(npt); Vec x(K0);
        for (Index g = 0; g < npt; ++g) {
            Index m = g; double l = 0;
            for (int d = 0; d < K0; ++d) { const int id = static_cast<int>(m % nq); m /= nq; x[d] = gh_node[id]; l += gh_lw[id] + 0.5 * gh_node[id] * gh_node[id]; }
            // Leaving out distant nodes is not accurate: the tails can follow the prior, which may be
            // much wider than the posterior.
            XN.col(g) = x; lw[g] = l;
        }
    }
    // Predictors of the observations of level j at u (nj x 4: eta and the three auxiliary slots).
    void level_predictors(Index j, const Vec& base, const Vec& uu, Mat& x) const {
        const Index o0 = ptr0[j] / P.nrow, nj = ptr0[j + 1] / P.nrow - o0; const int R = P.nrow; x.resize(nj, 4);
        for (Index i = 0; i < nj; ++i) {
            x(i, 0) = base[(o0 + i) * R]; for (int k = 0; k < 3; ++k) x(i, k + 1) = a[k].size() ? a[k][o0 + i] : 0;
            for (int d = 0; d < P.D; ++d) {
                const double* t = P.fac[0].T.data() + ((o0 + i) * R + d) * K0; double v = 0; for (int c = 0; c < K0; ++c) v += t[c] * uu[c];
                x(i, d ? P.parts[d - 1] + 1 : 0) += v;
            }
        }
    }
    // Log of the terms of the sum for level j; returns the log of the sum and normalizes.
    double level_terms(Index j, const Vec& base, const Mat& XN, const Vec& lw, Mat& U, Vec& lt, Mat& x) const {
        const Index o0 = ptr0[j] / P.nrow, nj = ptr0[j + 1] / P.nrow - o0, npt = XN.cols();
        Eigen::Map<const Mat> C_(root.data() + j * K0 * K0, K0, K0);
        U.noalias() = C_ * XN; U.colwise() += center.col(j); lt.resize(npt);
        const double ld = C_.diagonal().array().abs().log().sum(); double mx = -kInf; Vec uu(K0);
        for (Index g = 0; g < npt; ++g) {
            uu = U.col(g); level_predictors(j, base, uu, x);
            EvalIn in{P.y.data() + o0, P.size.data() + o0, P.wt.data() + o0, x.data(), {nullptr, nullptr, nullptr}};
            for (int k = 0; k < 3; ++k) if (a[k].size()) in.a[k] = x.data() + (k + 1) * nj;
            const double v = lw[g] + ld + evaluate(P.fs, in, nj, EvalOut(), 0) - 0.5 * uu.squaredNorm();
            lt[g] = std::isfinite(v) ? v : -kInf; if (lt[g] > mx) mx = lt[g];
        }
        if (!(mx > -kInf)) return -kInf;
        double sm = 0; for (Index g = 0; g < npt; ++g) { lt[g] = std::exp(lt[g] - mx); sm += lt[g]; }
        lt /= sm;
        return mx + std::log(sm);
    }
    int node_threads(Index npt) const { return P.nobs * npt > 30000 ? effective_threads() : threads(); } // few rows can still be much work
    bool place_nodes(const Vec& psi) {
        border = false; placed = false;
        if (!psi.allFinite() || !set_parameters(psi)) return false;
        const int K = K0; most = Vec::Zero(m0); center = Mat::Zero(K, m0); root.assign(Index(m0) * K * K, 0.0);
        const bool ok = std::isfinite(find_mode(1e-8)) && factorize(positive_weights());
        if (!ok) u.setZero();
        for (Index j = 0; j < m0; ++j) {
            Eigen::Map<Mat> C_(root.data() + j * K * K, K, K); C_.setIdentity();
            if (ok) { center.col(j) = u.segment(j * K, K); Eigen::Map<const Mat>(A.data() + j * K * K, K, K).transpose().template triangularView<Eigen::Upper>().solveInPlace(C_); }
        }
        Vec base; fixed_part(base);
        Mat XN; Vec lw; nodes(XN, lw);
        parallel_chunks(m0, chunk0(), node_threads(XN.cols()), [&](Index b, Index en, int) {
            Mat U, x, V(K, K); Vec lt, mean(K);
            for (Index j = b; j < en; ++j) for (int it = 0; it < 4; ++it) {
                if (!std::isfinite(level_terms(j, base, XN, lw, U, lt, x))) break;
                mean.noalias() = U * lt; U.colwise() -= mean; V.noalias() = U * lt.asDiagonal() * U.transpose();
                Eigen::LLT<Mat> l(V);
                if (l.info() != Eigen::Success || !(Mat(l.matrixL()).diagonal().minCoeff() > 1e-8)) break;
                most[j] = lt.maxCoeff(); center.col(j) = mean; Eigen::Map<Mat>(root.data() + j * K * K, K, K) = l.matrixL();
            }
        });
        return placed = center.allFinite();
    }
    double agq_frozen(const Vec& psi, Vec* grad, Mat* by_level = nullptr) {
        ++neval;
        if (!placed && !place_nodes(psi)) return kInf;
        if (!psi.allFinite() || !set_parameters(psi)) return kInf;
        const int K = K0, D = P.D, R = P.nrow, Kz = P.fac[0].Kz; const Index G2 = Index(Kz) * K;
        Vec base; fixed_part(base);
        Mat XN; Vec lw; nodes(XN, lw);
        int var[4]; variables(var, true);
        if (grad) { zrow.setZero(P.n); for (int k = 0; k < 3; ++k) if (a[k].size()) arow[k].setZero(P.nobs); }
        if (by_level) by_level->setZero(G2, m0);
        const Vec tot = parallel_sum(m0, chunk0(), 1 + G2, node_threads(XN.cols()), [&](Index b, Index en, int, double* acc) {
            Mat U, x, Q, G(Kz, K); Vec lt; typedef Poly<4, 1> T1;
            for (Index j = b; j < en; ++j) {
                const double cwj = P.cw.size() ? P.cw[j] : 1;
                acc[0] -= cwj * level_terms(j, base, XN, lw, U, lt, x);
                if (!std::isfinite(acc[0])) continue;
                if (lt.maxCoeff() > std::max(0.8, 0.5 * (1 + most[j]))) { acc[0] = kInf; continue; }
                if (!grad) continue;
                const Index o0 = ptr0[j] / R, nj = ptr0[j + 1] / R - o0; Q.setZero(nj * D, K);
                for (Index g = 0; g < lt.size(); ++g) if (lt[g] > 1e-12) {
                    const Vec uu = U.col(g); level_predictors(j, base, uu, x);
                    for (Index i = 0; i < nj; ++i) {
                        const Index o = o0 + i; const double xi[4] = {x(i, 0), x(i, 1), x(i, 2), x(i, 3)};
                        const T1 l = eval_poly<T1>(P.fs, Obs{P.y[o], P.size[o], P.wt[o]}, xi, var);
                        for (int d = 0; d < D; ++d) { const double z = -lt[g] * l.d1(d); zrow[o * R + d] += z; for (int c = 0; c < K; ++c) Q(i * D + d, c) += z * uu[c]; }
                        for (int k = 0; k < 3; ++k) if (a[k].size()) arow[k][o] -= lt[g] * l.d1(var[k + 1]);
                    }
                }
                G.setZero();
                for (Index i = 0; i < nj; ++i) for (int d = 0; d < D; ++d) {
                    const double* z = P.fac[0].Z.data() + ((o0 + i) * R + d) * Kz;
                    for (int c = 0; c < K; ++c) for (int r = 0; r < Kz; ++r) G(r, c) += z[r] * Q(i * D + d, c);
                }
                if (P.cw.size()) { G *= cwj; zrow.segment(o0 * R, nj * D) *= cwj; for (int k = 0; k < 3; ++k) if (a[k].size()) arow[k].segment(o0, nj) *= cwj; }
                Eigen::Map<Mat>(acc + 1, Kz, K) += G;
                if (by_level) by_level->col(j) = Eigen::Map<const Vec>(G.data(), G2);
            }
        });
        double out = tot[0] - P.constant + wall();
        if (P.beta_prec > 0) out += 0.5 * P.beta_prec * (P.beta_pen.array() * beta.array().square()).sum();
        if (P.cov_shape > 0) out -= P.cov_shape * P.fac[0].Lambda.diagonal().array().abs().log().sum();
        if (grad) { grad->setZero(npar()); assemble(psi, *grad, nbeta_outer(), zrow, tot.segment(1, G2), arow); }
        return std::isfinite(out) ? out : kInf;
    }

    // Adaptive Gauss-Hermite quadrature for one grouping factor, with its exact
    // gradient. For a level with mode u, A = T'WT + I = L L', and nodes
    // u_g = u + L^{-T} x_g, the objective is
    //   -log sum_g exp(lw_g + |x_g|^2 / 2 + loglik(u_g) - |u_g|^2 / 2) + log det L.
    // Let pi_g be the normalized terms of the sum, r_g = T's(u_g) - u_g, and
    // N = sum_g pi_g x_g r_g'. Because d(L^{-T}) = -L^{-T} dL' L^{-T}, the moving nodes
    // and log det L contribute
    //   -(sum_g pi_g r_g)' du + tr(dL' (L^{-T} + L^{-T} N L^{-T})).
    // With dL = L Phi(L^{-1} dA L^{-T}), where Phi keeps the lower triangle and halves the
    // diagonal, the second part is tr(Abar dA) with Abar = L^{-T} Psi L^{-1}, where Psi is
    // the symmetric part of Phi(I + N L^{-T}). One node gives N = 0 and Abar = A^{-1} / 2,
    // the Laplace gradient. The mode moves by A du = d(T's) at fixed u.
    // If `by_level` is given it receives the elements of the gradient with respect to
    // Lambda for every level (Kz K0 x m0), and zrow, arow those for every row.
    Vec gh_node, gh_lw, zrow, arow[3];
    Mat* post_mean = nullptr; std::vector<double>* post_cov = nullptr; // if set, agq() stores the conditional means (K x m) and covariances of u
    double agq(const Vec& psi, Vec* grad, Mat* by_level = nullptr) {
        ++neval;
        if (!psi.allFinite() || !set_parameters(psi)) return kInf;
        if (!std::isfinite(find_mode(1e-18))) return kInf;
        if (grad) evaluate_rows(eta, 3);
        const int nq = static_cast<int>(gh_node.size()), K = K0, Kz = P.fac[0].Kz;
        Index npt = 1; for (int d = 0; d < K; ++d) npt *= nq;
        Mat XN(K, npt); Vec lw(npt);
        for (Index g = 0; g < npt; ++g) {
            Index m = g; lw[g] = 0;
            for (int d = 0; d < K; ++d) { const int id = static_cast<int>(m % nq); m /= nq; XN(d, g) = gh_node[id]; lw[g] += gh_lw[id] + 0.5 * gh_node[id] * gh_node[id]; }
        }
        Vec base; fixed_part(base);
        bool aux[3]; int naux = 0; for (int k = 0; k < 3; ++k) { aux[k] = a[k].size() > 0; naux += aux[k]; }
        const int order = !grad ? 0 : naux ? 3 : 2;
        if (grad) { zrow.resize(P.n); for (int k = 0; k < 3; ++k) if (aux[k]) arow[k].resize(P.n); }
        const Index G2 = Index(K) * K, Gz = Index(Kz) * K;
        if (by_level) by_level->resize(Gz, m0);
        const Vec tot = parallel_sum(m0, chunk0(), 1 + Gz, threads(), [&](Index b, Index en, int, double* acc) {
            Vec e, lt(npt), uh(K), qv(K); Mat U(K, npt), Sg, Wg, Dg, La[3], Sa, Wa, R(K, npt), G(Kz, K), M(K, K), Ab(K, K); RMat At;
            for (Index j = b; j < en; ++j) {
                const Index r0 = ptr0[j], nj = ptr0[j + 1] - r0;
                Eigen::Map<const Mat> L(A.data() + j * G2, K, K);
                Eigen::Map<const RMat> T(P.fac[0].T.data() + r0 * K, nj, K);
                uh = u.segment(j * K, K);
                U = XN; L.transpose().template triangularView<Eigen::Upper>().solveInPlace(U); U.colwise() += uh;
                EvalIn in{P.y.data() + r0, P.size.data() + r0, P.wt.data() + r0, nullptr, {nullptr, nullptr, nullptr}};
                for (int k = 0; k < 3; ++k) if (aux[k]) in.a[k] = a[k].data() + r0;
                if (grad) { Sg.resize(nj, npt); Wg.resize(nj, 1); if (order == 3) { Dg.resize(nj, 1); Sa.resize(nj, 1); Wa.resize(nj, 1); for (int k = 0; k < 3; ++k) if (aux[k]) La[k].resize(nj, npt); } }
                for (Index g = 0; g < npt; ++g) {
                    e = base.segment(r0, nj); e.noalias() += T * U.col(g);
                    in.eta = e.data();
                    EvalOut o;
                    if (grad) { o.s = Sg.data() + g * nj; o.w = Wg.data(); if (order == 3) { o.dw = Dg.data(); for (int k = 0; k < 3; ++k) if (aux[k]) { o.la[k] = La[k].data() + g * nj; o.sa[k] = Sa.data(); o.wa[k] = Wa.data(); } } }
                    lt[g] = lw[g] + evaluate(P.fs, in, nj, o, order) - 0.5 * U.col(g).squaredNorm();
                }
                double mx = -kInf; for (Index g = 0; g < npt; ++g) if (lt[g] > mx) mx = lt[g];
                double sm = 0; for (Index g = 0; g < npt; ++g) { lt[g] = lt[g] > -kInf ? std::exp(lt[g] - mx) : 0; sm += lt[g]; }
                const double cwj = P.cw.size() ? P.cw[j] : 1;
                acc[0] += cwj * (-(mx + std::log(sm)) + L.diagonal().array().log().sum());
                if (post_mean) {
                    const Vec w1 = lt / sm; const Vec mu = U * w1; post_mean->col(j) = mu;
                    const Mat dev = U.colwise() - mu; Eigen::Map<Mat>(post_cov->data() + j * G2, K, K).noalias() = dev * w1.asDiagonal() * dev.transpose();
                }
                if (!grad) continue;
                lt /= sm;
                for (Index g = 0; g < npt; ++g) if (lt[g] == 0) { Sg.col(g).setZero(); for (int k = 0; k < 3; ++k) if (aux[k]) La[k].col(g).setZero(); }
                R.noalias() = T.transpose() * Sg; R -= U;
                M.noalias() = XN * lt.asDiagonal() * R.transpose();
                L.transpose().template triangularView<Eigen::Upper>().template solveInPlace<Eigen::OnTheRight>(M); // N L^{-T}
                for (int c = 0; c < K; ++c) { // symmetric part of Phi(I + N L^{-T})
                    Ab(c, c) = 0.5 * (1 + M(c, c));
                    for (int r = c + 1; r < K; ++r) Ab(r, c) = Ab(c, r) = 0.5 * M(r, c);
                }
                L.transpose().template triangularView<Eigen::Upper>().solveInPlace(Ab);
                L.template triangularView<Eigen::Lower>().template solveInPlace<Eigen::OnTheRight>(Ab);
                At.noalias() = T * Ab;
                const auto sm0 = s.segment(r0, nj); const auto wm = w.segment(r0, nj);
                const Vec hj = At.cwiseProduct(T).rowwise().sum(), cj_ = hj.cwiseProduct(dw.segment(r0, nj));
                qv.noalias() = T.transpose() * cj_; qv.noalias() -= R * lt;
                L.template triangularView<Eigen::Lower>().solveInPlace(qv); L.transpose().template triangularView<Eigen::Upper>().solveInPlace(qv);
                const Vec ej = T * qv, dj = cj_ - wm.cwiseProduct(ej);
                zrow.segment(r0, nj) = dj; zrow.segment(r0, nj).noalias() -= Sg * lt;
                for (int k = 0; k < 3; ++k) if (aux[k])
                    { arow[k].segment(r0, nj) = hj.cwiseProduct(wa[k].segment(r0, nj)) + ej.cwiseProduct(sa[k].segment(r0, nj)); arow[k].segment(r0, nj).noalias() -= La[k] * lt; }
                Eigen::Map<const RMat> Z(P.fac[0].Z.data() + r0 * Kz, nj, Kz);
                At = 2 * (wm.asDiagonal() * At);
                At.noalias() += dj * uh.transpose(); At.noalias() += sm0 * qv.transpose();
                At.noalias() -= Sg * (lt.asDiagonal() * U.transpose());
                G.noalias() = Z.transpose() * At;
                if (P.cw.size()) { G *= cwj; zrow.segment(r0, nj) *= cwj; for (int k = 0; k < 3; ++k) if (aux[k]) arow[k].segment(r0, nj) *= cwj; }
                Eigen::Map<Mat>(acc + 1, Kz, K) += G;
                if (by_level) by_level->col(j) = Eigen::Map<const Vec>(G.data(), Gz);
            }
        });
        double out = tot[0] - P.constant;
        if (P.beta_prec > 0) out += 0.5 * P.beta_prec * (P.beta_pen.array() * beta.array().square()).sum();
        if (P.cov_shape > 0) out -= P.cov_shape * P.fac[0].Lambda.diagonal().array().abs().log().sum();
        if (grad) { grad->setZero(npar()); assemble(psi, *grad, nbeta_outer(), zrow, tot.segment(1, Gz), arow); }
        return std::isfinite(out) ? out : kInf;
    }
};

} // namespace fgmm
#endif
