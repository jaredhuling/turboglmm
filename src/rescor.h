// Correlated residuals of Gaussian models; included inside class Engine.
//
// The rows are divided into groups with independent errors. The errors of the n rows of a group
// have covariance D R D, where D is diagonal with elements (phi_i / wt_i)^{1/2} and R is a
// correlation matrix that depends on the parameters. With R = L L', the rows
//   (y*, X*, Z*) = L^{-1} D^{-1} (y - offset, X, Z)
// have independent errors with variance one, and all other parts of the engine use these rows.
// This needs every grouping factor to have one level within a group of rows. The term
//   sum_i log(phi_i / wt_i) / 2 + sum_i log L_ii
// is added to -log L.
//
// Gradient. For two rows a, b of [y* - eta*, T*, X*] let <a, b> = r_a r_b + t_a' H^{-1} t_b, where
// H includes the fixed effects if they are integrated out. A change dM* of the rows of a group
// changes -log L by sum_i <M*_i, dM*_i>, because the random effects are at the mode. With
// Q = [<i, k>] and N = (I - Q) / 2 this gives, for the derivative with respect to R,
//   G = L^{-T} N L^{-1},   d(-log L) = tr(G dR),   d(-log L) / d log phi_i = (G R)_ii.
//
// For AR(1) and for exponential decay in one dimension the process is Markov, and with
// q_i = (1 - rho_i^2)^{1/2}, where rho_i is the correlation with the previous row,
//   m*_i = (m_i - rho_i m_{i-1}) / q_i,   m_i = (row i of [y - offset, X, Z]) / D_ii,
// so that the computation is linear in the number of rows.

enum { RC_AR1 = 0, RC_EXP, RC_GAU, RC_CS, RC_TOEP, RC_US, RC_MAT };
struct ResCor {
    bool on = false; int type = 0, k = 0, start = 0;
    std::vector<int> ptr;                 // rows of group g: [ptr[g], ptr[g + 1])
    Vec gap;                              // Markov structures: distance to the previous row, 0 for the first
    Mat pos;                              // positions of the rows, one column per dimension
    RMat X0; Vec y0, off0, lwt; std::vector<RMat> Z0;
    Vec rho, q, scale; Mat R; Vec ac; double logdet = 0; std::vector<double> par;
    std::vector<Mat> L; std::vector<int> pat; std::vector<int> first; // Cholesky factors by pattern of positions
    int npar() const { return type == RC_TOEP ? k - 1 : type == RC_US ? k * (k - 1) / 2 : 1; }
    bool markov() const { return type == RC_AR1 || (type == RC_EXP && pos.cols() == 1); }
    int nacc() const { return type == RC_TOEP ? k : type == RC_US ? k * k : 1; }
    int kern() const { return type == RC_EXP ? K_EXP : type == RC_GAU ? K_GAU : k == 3 ? K_MAT3 : K_MAT5; } // for RC_MAT, k is twice the smoothness
    int groups() const { return static_cast<int>(ptr.size()) - 1; }

    // Compound symmetry: rho between -1 / (k - 1) and 1, and 0 at parameter value 0.
    template <class S> S cs(const S& p) const { const double lo = k > 1 ? -1.0 / (k - 1) : 0; return lo + (1 - lo) / (1.0 + double(k - 1) * std::exp(-p)); }
    // Autocorrelations from partial autocorrelations tanh(p) (Levinson recursion).
    template <class S> void toep(const S* p, std::vector<S>& a) const {
        a.assign(k, S(1)); std::vector<S> ph(k, S(0)), old; S v = 1.0;
        for (int m = 1; m < k; ++m) {
            const S pc = std::tanh(p[m - 1]); S x = pc * v; for (int j = 1; j < m; ++j) x += ph[j] * a[m - j];
            a[m] = x; old = ph; ph[m] = pc; for (int j = 1; j < m; ++j) ph[j] = old[j] - pc * old[m - j];
            v *= 1.0 - pc * pc;
        }
    }
    // Unstructured: R = C C', where the rows of C are (p, ..., p, 1, 0, ...) divided by their length.
    template <class S> void us(const S* p, Eigen::Matrix<S, Eigen::Dynamic, Eigen::Dynamic>& M) const {
        Eigen::Matrix<S, Eigen::Dynamic, Eigen::Dynamic> C = Eigen::Matrix<S, Eigen::Dynamic, Eigen::Dynamic>::Zero(k, k); int m = 0;
        for (int r = 0; r < k; ++r) { S n = 1.0; for (int c = 0; c < r; ++c) { C(r, c) = p[m++]; n += C(r, c) * C(r, c); } C(r, r) = 1.0; n = std::sqrt(n); for (int c = 0; c <= r; ++c) C(r, c) /= n; }
        M = C * C.transpose();
    }
    double distance(Index a, Index b) const { return (pos.row(a) - pos.row(b)).norm(); }
    double element(Index a, Index b) const {
        if (a == b) return 1;
        switch (type) {
        case RC_CS: return rho[0];
        case RC_TOEP: return ac[static_cast<int>(std::fabs(pos(a, 0) - pos(b, 0)))];
        case RC_US: return R(static_cast<int>(pos(a, 0)), static_cast<int>(pos(b, 0)));
        default: { const double u = distance(a, b) * rho[0]; return kernel(kern(), u); }
        }
    }
    // Adds the part of a group to the accumulator, whose elements chain() turns into derivatives.
    void collect(Index b, const Mat& G, double* acc) const {
        const Index n = G.rows();
        for (Index c = 0; c < n; ++c) for (Index r = 0; r < n; ++r) if (r != c) switch (type) {
        case RC_CS: acc[0] += G(r, c); break;
        case RC_TOEP: acc[static_cast<int>(std::fabs(pos(b + r, 0) - pos(b + c, 0)))] += G(r, c); break;
        case RC_US: acc[static_cast<int>(pos(b + r, 0)) + k * static_cast<int>(pos(b + c, 0))] += G(r, c); break;
        default: { const double u = distance(b + r, b + c) * rho[0]; acc[0] += G(r, c) * kernel_deriv(kern(), u); }
        }
    }
    void chain(const double* acc, double* grad) const {
        typedef std::complex<double> C; const int np = npar();
        if (type == RC_AR1 || type == RC_EXP || type == RC_GAU || type == RC_MAT) { grad[0] = acc[0]; return; }
        if (type == RC_CS) { grad[0] = acc[0] * std::imag(cs(C(par[0], 1e-30))) * 1e30; return; }
        std::vector<C> z(np), a; Eigen::Matrix<C, Eigen::Dynamic, Eigen::Dynamic> M;
        for (int m = 0; m < np; ++m) {
            for (int j = 0; j < np; ++j) z[j] = C(par[j], j == m ? 1e-30 : 0.0);
            double g = 0;
            if (type == RC_TOEP) { toep(z.data(), a); for (int l = 1; l < k; ++l) g += acc[l] * a[l].imag(); }
            else { us(z.data(), M); for (int e = 0; e < k * k; ++e) g += acc[e] * M.data()[e].imag(); }
            grad[m] = g * 1e30;
        }
    }
};
ResCor rc;

// Moves the data to rc. Called before init(), which then sees rows with unit weights and no offset.
void init_correlation(int type, int k, const std::vector<int>& ptr, const Mat& pos, const std::vector<int>& pattern) {
    rc.on = true; rc.type = type; rc.k = k; rc.ptr = ptr; rc.pos = pos; rc.pat = pattern; rc.start = P.ntheta; P.ntheta += rc.npar();
    rc.X0 = P.X; rc.y0 = P.y; rc.off0 = P.offset; rc.lwt = P.wt.array().log(); for (const auto& f : P.fac) rc.Z0.push_back(f.Z);
    P.wt.setOnes(); P.offset.setZero(); rc.rho = Vec::Zero(P.n); rc.q = Vec::Ones(P.n);
    if (rc.markov()) { rc.gap = Vec::Zero(P.n); for (int g = 0; g < rc.groups(); ++g) for (int i = ptr[g] + 1; i < ptr[g + 1]; ++i) rc.gap[i] = std::fabs(pos(i, 0) - pos(i - 1, 0)); }
    else for (int g = 0; g < rc.groups(); ++g) if (pattern[g] == static_cast<int>(rc.first.size())) rc.first.push_back(g); // patterns are numbered in order of appearance
    rc.L.resize(rc.first.size());
}

bool correlation_parameters(const double* p) {
    rc.par.assign(p, p + rc.npar());
    if (rc.markov()) {
        const bool ar = rc.type == RC_AR1; const double r = ar ? std::tanh(p[0]) : std::exp(-p[0]);
        for (Index i = 0; i < P.n; ++i) if (rc.gap[i] > 0) {
            rc.rho[i] = ar ? std::pow(r, rc.gap[i]) : std::exp(-rc.gap[i] * r);
            const double v = ar ? 1 - rc.rho[i] * rc.rho[i] : -std::expm1(-2 * rc.gap[i] * r);
            if (!(v > 1e-14)) return false;
            rc.q[i] = std::sqrt(v);
        }
        return true;
    }
    if (rc.type == RC_CS) rc.rho[0] = rc.cs(p[0]);
    else if (rc.type == RC_TOEP) { std::vector<double> a; rc.toep(p, a); rc.ac = Eigen::Map<Vec>(a.data(), a.size()); }
    else if (rc.type == RC_US) rc.us(p, rc.R);
    else rc.rho[0] = std::exp(-p[0]);
    std::atomic<bool> ok(true);
    parallel_chunks(rc.first.size(), 1, threads(), [&](Index b, Index e, int) {
        for (Index h = b; h < e; ++h) {
            const Index at = rc.ptr[rc.first[h]], n = rc.ptr[rc.first[h] + 1] - at; Mat R(n, n);
            for (Index c = 0; c < n; ++c) for (Index r = c; r < n; ++r) R(r, c) = rc.element(at + r, at + c);
            Eigen::LLT<Mat> llt(R);
            if (llt.info() != Eigen::Success || !(llt.matrixLLT().diagonal().minCoeff() > 1e-7)) { ok = false; return; }
            rc.L[h] = llt.matrixL();
        }
    });
    return ok;
}

// The rows for the current correlation parameters and the dispersions exp(lphi).
bool whiten(const double* p, const Vec& lphi) {
    if (!correlation_parameters(p) || !lphi.allFinite()) return false;
    const Vec sc = (0.5 * (rc.lwt - lphi)).array().exp(); const bool mk = rc.markov(); rc.scale = sc;
    Vec ld = parallel_sum(rc.groups(), std::max(1, rc.groups() / 256), 1, threads(), [&](Index b, Index e, int, double* acc) {
        const auto apply = [&](Index i0, Index n, const RMat& from, RMat& to) {
            if (from.cols() == 0) return;
            if (mk) for (Index i = i0; i < i0 + n; ++i) { if (rc.rho[i] != 0 && i > i0) to.row(i).noalias() = (sc[i] * from.row(i) - rc.rho[i] * sc[i - 1] * from.row(i - 1)) / rc.q[i]; else to.row(i) = sc[i] * from.row(i); }
            else { auto B = to.middleRows(i0, n); B = sc.segment(i0, n).asDiagonal() * from.middleRows(i0, n); }
        };
        for (Index g = b; g < e; ++g) {
            const Index i0 = rc.ptr[g], n = rc.ptr[g + 1] - i0;
            apply(i0, n, rc.X0, P.X); for (int f = 0; f < F; ++f) apply(i0, n, rc.Z0[f], P.fac[f].Z);
            for (Index i = i0; i < i0 + n; ++i) P.y[i] = sc[i] * (rc.y0[i] - rc.off0[i]);
            if (mk) { for (Index i = i0 + n - 1; i > i0; --i) P.y[i] = (P.y[i] - rc.rho[i] * P.y[i - 1]) / rc.q[i]; for (Index i = i0; i < i0 + n; ++i) acc[0] += std::log(rc.q[i]); }
            else {
                const Mat& L = rc.L[rc.pat[g]]; const auto T = L.triangularView<Eigen::Lower>();
                if (P.p) { auto B = P.X.middleRows(i0, n); T.solveInPlace(B); }
                for (int f = 0; f < F; ++f) { auto B = P.fac[f].Z.middleRows(i0, n); T.solveInPlace(B); }
                auto y = P.y.segment(i0, n); T.solveInPlace(y); acc[0] += L.diagonal().array().log().sum();
            }
        }
    });
    rc.logdet = ld[0] + 0.5 * (lphi - rc.lwt).sum();
    return std::isfinite(rc.logdet);
}

// Contribution of group g to the derivatives with respect to log phi_i (dphi, one per row of the
// group) and to the accumulator of the correlation parameters. Needs selected_inverse().
void correlation_group(Index g, const Mat& Ci, double* dphi, double* acc) const {
    const Index i0 = rc.ptr[g], n = rc.ptr[g + 1] - i0; const int p = border ? P.p : 0; int Kt = 0; for (const auto& f : P.fac) Kt += f.K;
    // columns: residual, random effects, fixed effects; a row of B times a row of A is <., .>
    const int w = 1 + Kt + p; RMat A(n, w), B(n, w); std::vector<double> r(Kt + 1);
    for (Index j = 0; j < n; ++j) {
        const Index i = i0 + j; A(j, 0) = B(j, 0) = s[i];
        if (F) row_inverse(i, r.data());
        int o = 0; for (int f = 0; f < F; ++f) for (int a = 0; a < P.fac[f].K; ++a, ++o) A(j, 1 + o) = P.fac[f].T[i * P.fac[f].K + a];
        if (p) {
            Vec x = P.X.row(i).transpose(); A.row(j).tail(p) = x.transpose();
            for (int f = 0; f < F; ++f) for (int a = 0; a < P.fac[f].K; ++a) x.noalias() -= P.fac[f].T[i * P.fac[f].K + a] * KX.row(coef(f, i) + a).transpose();
            const Vec cx = Ci * x; B.row(j).tail(p) = cx.transpose();
            o = 0; for (int f = 0; f < F; ++f) for (int a = 0; a < P.fac[f].K; ++a) r[o++] -= KX.row(coef(f, i) + a).dot(cx);
        }
        for (int a = 0; a < Kt; ++a) B(j, 1 + a) = r[a];
    }
    if (rc.markov()) {
        Eigen::RowVectorXd m = A.row(0); dphi[0] = 0.5 - 0.5 * B.row(0).dot(m); // m: row j before the transformation
        for (Index j = 1; j < n; ++j) {
            const Index i = i0 + j; const double q = rc.q[i], h = rc.rho[i], a = B.row(j).dot(m), b = B.row(j).dot(A.row(j));
            dphi[j - 1] += 0.5 * h / q * a; dphi[j] = 0.5 - 0.5 * (q * b + h * a) / q;
            const double dr = -a / q + h * (b - 1) / (q * q);
            if (rc.type == RC_AR1) { const double t = std::tanh(rc.par[0]); acc[0] += dr * rc.gap[i] * std::pow(t, rc.gap[i] - 1) * (1 - t * t); }
            else acc[0] += dr * h * rc.gap[i] * std::exp(-rc.par[0]);
            m = q * A.row(j) + h * m;
        }
        return;
    }
    const Mat& L = rc.L[rc.pat[g]]; Mat N = B * A.transpose(); N = (-0.25 * (N + N.transpose())).eval(); N.diagonal().array() += 0.5;
    L.triangularView<Eigen::Lower>().transpose().solveInPlace(N);
    for (Index j = 0; j < n; ++j) dphi[j] = N.row(j).head(j + 1).dot(L.row(j).head(j + 1));
    L.triangularView<Eigen::Lower>().solveInPlace<Eigen::OnTheRight>(N);
    rc.collect(i0, N, acc);
}
// Derivatives of -log L: the coefficients of log phi, then the correlation parameters. With `cl`, one
// column for each of the m clusters of rows.
Mat correlation_gradient(const int* cl = nullptr, int m = 1) const {
    const int d = nd(), na = rc.nacc(), D = d + na; Mat Ci; if (border && P.p) Ci = Cllt.solve(Mat::Identity(P.p, P.p));
    const auto part = [&](Index b, Index e, double* acc, bool by) {
        std::vector<double> dphi;
        for (Index g = b; g < e; ++g) {
            const Index i0 = rc.ptr[g], n = rc.ptr[g + 1] - i0; dphi.assign(n, 0); double* o = acc + (by ? Index(cl[i0]) * D : 0);
            correlation_group(g, Ci, dphi.data(), o + d);
            for (Index j = 0; j < n; ++j) for (int c = 0; c < d; ++c) o[c] += dphi[j] * P.Ad(i0 + j, c);
        }
    };
    Vec sum = Vec::Zero(Index(D) * m);
    if (cl) part(0, rc.groups(), sum.data(), true);
    else sum = parallel_sum(rc.groups(), std::max(1, rc.groups() / 256), D, threads(), [&](Index b, Index e, int, double* acc) { part(b, e, acc, false); });
    Mat out(d + rc.npar(), m);
    for (int j = 0; j < m; ++j) { out.col(j).head(d) = sum.segment(Index(j) * D, d); rc.chain(sum.data() + Index(j) * D + d, out.col(j).data() + d); }
    return out;
}
// Linear predictor of the observations.
Vec raw_eta() const {
    Vec e = rc.off0; if (P.p) e.noalias() += rc.X0 * beta;
    for (int f = 0; f < F; ++f) { const Factor& g = P.fac[f]; for (Index i = 0; i < P.n; ++i) { const Vec b = g.Lambda * u.segment(coef(f, i), g.K); e[i] += rc.Z0[f].row(i).dot(b); } }
    return e;
}
// Turns independent standard normal values into values with the correlation of the residuals.
Mat color(Mat z) const {
    for (int g = 0; g < rc.groups(); ++g) {
        const Index i0 = rc.ptr[g], n = rc.ptr[g + 1] - i0;
        if (rc.markov()) { for (Index i = i0 + 1; i < i0 + n; ++i) z.row(i) = (rc.rho[i] * z.row(i - 1) + rc.q[i] * z.row(i)).eval(); }
        else z.middleRows(i0, n) = (rc.L[rc.pat[g]] * z.middleRows(i0, n)).eval();
    }
    return z;
}
