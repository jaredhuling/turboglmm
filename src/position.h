// Random effects at positions in time or space; included inside class Engine.
//
// Level j of the grouping factor has n_j positions, and its random effects are b_j = sd * L_j u_j, where
// L_j L_j' = R_j is the correlation matrix of these positions. Because R_j differs between levels, Lambda
// of such a term is not common to the levels. The term has k = max n_j columns, which are the last ones
// of the factor. A row at position a of level j has t = sd * (row a of L_j) in these columns; the
// columns after n_j are zero, and the corresponding elements of u are zero as well.
//
// Gradient. The derivative of -log L with respect to the elements of the row t_i is
//   x_i = w_i H^{-1} t_i + (z_i - s_i) u + s_i v
// (see gradient()), so the derivative with respect to a parameter is sum_i x_i' dt_i. The derivative of
// the Cholesky factor is dL = L Phi(L^{-1} dR L^{-T}), where Phi keeps the lower triangle and halves the diagonal.
struct PosTerm {
    int kern = 0; bool ar = false;        // correlation: kernel(distance / range), or rho^distance
    int factor = 0, col = 0, zcol = 0, k = 0, start = 0;
    std::vector<Mat> xy;                  // positions, one matrix for each distinct set
    std::vector<int> pat, pos;            // the set of each level, and the position of each row in its set
    double lo = -50, hi = 50;             // limits of the second parameter; see range_wall()
    std::vector<double> mul;              // 0 for rows that do not contain the predictor of the term
    std::vector<Mat> L, D; double sd = 0, par = 0;
    RMat RX;                              // w_i H^{-1} t_i
};
std::vector<PosTerm> pt;

// With a range far below the smallest distance the effects are independent, and with a range far above the
// largest distance they are constant within a level. The likelihood is flat beyond these limits, and this
// penalty, which is zero between them, keeps the parameter from drifting away.
static double range_wall(const PosTerm& q, double* deriv = nullptr) {
    const double e = q.par > q.hi ? q.par - q.hi : q.par < q.lo ? q.par - q.lo : 0;
    if (deriv) *deriv = 2 * e;
    return e * e;
}

// The correlation matrix of a set of positions, or its derivative with respect to the parameter.
Mat position_matrix(const PosTerm& q, const Mat& x, bool deriv, int nt = 1) const {
    const Index n = x.rows(); Mat R(n, n); const double r = q.ar ? std::tanh(q.par) : std::exp(-q.par);
    const RMat y = x; const int dim = static_cast<int>(x.cols());
    parallel_chunks(n, nt > 1 ? 16 : n, nt, [&](Index c0, Index c1, int) { for (Index c = c0; c < c1; ++c) for (Index a = c; a < n; ++a) {
        double v;
        if (a == c) v = deriv ? 0 : 1 + (q.ar || q.kern == K_EXP ? 0 : 1e-8); // smooth kernels give nearly singular matrices
        else {
            double d = 0; for (int k = 0; k < dim; ++k) { const double z = y(a, k) - y(c, k); d += z * z; }
            d = std::sqrt(d);
            if (q.ar) v = deriv ? d * std::pow(r, d - 1) * (1 - r * r) : std::pow(r, d); else v = deriv ? kernel_deriv(q.kern, d * r) : kernel(q.kern, d * r);
        }
        R(a, c) = v;
    } });
    for (Index c = 0; c < n; c += 64) { // copy by blocks
        const Index k = std::min<Index>(64, n - c); for (Index j = c; j < c + k; ++j) for (Index a = j + 1; a < c + k; ++a) R(j, a) = R(a, j);
        if (n > c + k) R.block(c, c + k, k, n - c - k) = R.block(c + k, c, n - c - k, k).transpose();
    }
    return R;
}
// Is there one level of factor 0 with many effects? Then the work is divided between the threads within the level.
bool wide() const { return m0 == 1 && K0 > 192; }
// The term, if the effects of this level are those of one process.
const PosTerm* one_field() const { return wide() && P.fac[0].Kc == 0 && pt.size() && fac0_terms() == 1 ? &*std::find_if(pt.begin(), pt.end(), [](const PosTerm& q) { return q.factor == 0; }) : nullptr; }
int fac0_terms() const { int m = 0; for (const auto& q : pt) m += q.factor == 0; return m; }
// Adds sum_i w_i t_i t_i' = L' D L to the lower triangle of A, with the weights summed over the rows of each position.
void field_information(const PosTerm& q, const Vec& wt, Eigen::Ref<Mat> A) const {
    const Index K = q.k; const Mat& L = q.L[0]; Vec d = Vec::Zero(K);
    for (Index i = 0; i < P.n; ++i) d[q.pos[i]] += wt[i] * q.mul[i] * q.mul[i];
    d *= q.sd * q.sd;
    parallel_chunks(K, 48, threads(), [&](Index b, Index e, int) {
        const Index m = K - b, k = e - b; const Mat W = d.tail(m).asDiagonal() * L.block(b, b, m, k);
        const Mat X = L.block(b, b, m, m).transpose() * W;
        A.block(b, b, k, k).triangularView<Eigen::Lower>() += X.topRows(k);
        if (m > k) A.block(e, b, m - k, k) += X.bottomRows(m - k);
    });
}
// Rows t_i' H^{-1}, computed once for each position.
void field_rows(const PosTerm& q, RMat& out) const {
    const Index K = q.k; const Mat& L = q.L[0]; Eigen::Map<const Mat> H(H00.data(), K, K); RMat U(K, K);
    parallel_chunks(K, 48, threads(), [&](Index b, Index e, int) { U.middleRows(b, e - b).noalias() = L.block(b, 0, e - b, e) * H.topRows(e); });
    parallel_chunks(P.n, 256, threads(), [&](Index b, Index e, int) { for (Index i = b; i < e; ++i) out.row(i) = q.mul[i] * q.sd * U.row(q.pos[i]); });
}
bool position_parameters(const double* th) {
    for (auto& q : pt) {
        q.sd = th[q.start]; q.par = th[q.start + 1]; q.L.resize(q.xy.size()); q.D.clear();
        if (!std::isfinite(q.sd) || !std::isfinite(q.par) || std::fabs(q.par) > 50) return false;
        const bool wide = q.xy.size() == 1 && q.k > 192; std::atomic<bool> ok(true);
        parallel_chunks(q.xy.size(), 1, wide ? 1 : threads(), [&](Index b, Index e, int) {
            for (Index h = b; h < e; ++h) {
                Mat R = position_matrix(q, q.xy[h], false, wide ? threads() : 1);
                if (!dense_cholesky(R, wide ? threads() : 1) || !(R.diagonal().minCoeff() > 1e-7)) { ok = false; return; }
                R.triangularView<Eigen::StrictlyUpper>().setZero(); q.L[h].swap(R);
            }
        });
        if (!ok) return false;
    }
    return true;
}
void position_derivatives() {
    for (auto& q : pt) {
        if (q.D.size()) continue;
        q.D.resize(q.xy.size());
        parallel_chunks(q.xy.size(), 1, threads(), [&](Index b, Index e, int) {
            for (Index h = b; h < e; ++h) {
                const Mat& C = q.L[h]; const Index n = C.rows(); const int nt = q.xy.size() == 1 && n > 192 ? threads() : 1;
                Mat E = position_matrix(q, q.xy[h], true, nt); const auto L = C.triangularView<Eigen::Lower>();
                const auto solve = [&]() { parallel_chunks(n, nt > 1 ? 48 : n, nt, [&](Index c0, Index c1, int) { auto X = E.middleCols(c0, c1 - c0); L.solveInPlace(X); }); };
                solve(); E.transposeInPlace(); solve(); // L^{-1} dR L^{-T}, symmetric
                E.diagonal() *= 0.5; E.triangularView<Eigen::StrictlyUpper>().setZero();
                if (nt == 1) { q.D[h] = L * E; continue; }
                Mat& D = q.D[h]; D = Mat::Zero(n, n);
                parallel_chunks(n, 48, nt, [&](Index c0, Index c1, int) { D.block(c0, c0, n - c0, c1 - c0).noalias() = C.block(c0, c0, n - c0, n - c0) * E.block(c0, c0, n - c0, c1 - c0); });
            }
        });
    }
}
void position_rows() {
    for (const auto& q : pt) {
        Factor& g = P.fac[q.factor]; const int K = g.K;
        parallel_chunks(P.n, 2048, threads(), [&](Index b, Index e, int) {
            for (Index i = b; i < e; ++i) {
                double* t = g.T.data() + i * K + q.col; const Mat& L = q.L[q.pat[g.lev[i]]]; const int a = q.pos[i]; const double m = q.mul[i] * q.sd;
                for (int c = 0; c <= a; ++c) t[c] = m * L(a, c);
                for (int c = a + 1; c < q.k; ++c) t[c] = 0;
            }
        });
    }
}
// Derivatives of -log L with respect to the two parameters of term q, by cluster if cl is given (m columns).
Mat position_gradient(const PosTerm& q, const Vec& zs, const Vec& v, const int* cl = nullptr, int m = 1) const {
    const Factor& g = P.fac[q.factor];
    const auto part = [&](Index b, Index e, double* acc) {
        for (Index i = b; i < e; ++i) if (q.mul[i] != 0) {
            const int h = q.pat[g.lev[i]], a = q.pos[i]; const Index at = coef(q.factor, i) + q.col; double x0 = 0, x1 = 0;
            for (int c = 0; c <= a; ++c) { const double x = q.RX(i, c) + zs[i] * u[at + c] + s[i] * v[at + c]; x0 += x * q.L[h](a, c); x1 += x * q.D[h](a, c); }
            double* o = acc + (cl ? 2 * cl[i / P.nrow] : 0); o[0] += q.mul[i] * x0; o[1] += q.mul[i] * q.sd * x1;
        }
    };
    Vec out = Vec::Zero(2 * m);
    if (cl) part(0, P.n, out.data()); else out = parallel_sum(P.n, 1024, 2, threads(), [&](Index b, Index e, int, double* acc) { part(b, e, acc); });
    return Eigen::Map<Mat>(out.data(), 2, m);
}
