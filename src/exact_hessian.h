// Hessian of the objective with respect to the fixed effects in closed form, for one grouping factor. Included inside class Engine.
//
// Laplace approximation. Let t = X beta + T u at the mode u, w = -l''(t), and w', w'' its derivatives; H = I + T'WT, G = T H^{-1} T',
// h = diag(G), and P = I - G W. Differentiating the mode gives dt = P d(X beta), and with dG = -G dW G the Hessian with respect to
// the elements of X beta is
//   W P + P' [ diag(h w'' - w' (G (h w'))) - D (G o G) D ] P / 2,   D = diag(w'),
// where products of vectors and G o G are elementwise. For the rows of one level let R = T L^{-T} with H = L L', so that G = R R'. With
// d = (h w'' - w' (R R'(h w'))) / 2, C = R'W X, B = R' diag(d) X, and P X = X - R C, the contribution to the Hessian for beta is
//   X'(W + diag(d)) X - C'C - B'C - C'B + C'(R' diag(d) R) C - sum_{a <= b} m_ab q_ab q_ab' / 2,
// where q_ab = sum_i w'_i R_ia R_ib (P X)_i, and m_ab is 1 for a = b and 2 otherwise.
//
// Quadrature. The Hessian of -log of the integral is X'(E(W) - Cov(s))X, with the moments of w and s = l'(t) under the conditional
// distribution of the random effects. The weights of the nodes give these moments.
bool has_beta_hessian() const {
    return F == 1 && !gram && P.p > 0 && !P.fs.multi && !border && !pt.size() && !rc.on && !P.omega.size() && !P.cw.size() && (!(P.soft > 0) || soft_structure()) && !(P.extra_rows > 0) && K0 <= kBig
        && (!gh_node.size() || P.Xs.on || std::pow(double(hessian_order()) / gh_node.size(), K0) <= 1.0 * P.p); // otherwise differences of the gradient need fewer evaluations
}
// Number of nodes for the Hessian in each dimension. The covariance of the scores needs more nodes than the likelihood: with the 4 nodes
// that suffice for the likelihood, the standard errors of Poisson models can be wrong by 10%, and with 11 by less than 0.1%.
Index hessian_order() const { return std::max<Index>(gh_node.size(), K0 <= 2 ? 11 : 9); }
// Nodes and logarithms of the weights of the Gauss-Hermite rule, from the eigendecomposition of its Jacobi matrix, for all K0 dimensions
mutable Vec hess_node, hess_lw;
void hessian_nodes(Mat& XN, Vec& lw) {
    const Index k = hessian_order(); if (k == gh_node.size()) { nodes(XN, lw); return; }
    if (hess_node.size() != k) {
        Mat J = Mat::Zero(k, k); for (Index i = 1; i < k; ++i) J(i, i - 1) = J(i - 1, i) = std::sqrt(double(i));
        const Eigen::SelfAdjointEigenSolver<Mat> es(J); hess_node = es.eigenvalues(); hess_lw = es.eigenvectors().row(0).transpose().array().square().log();
    }
    std::swap(gh_node, hess_node); std::swap(gh_lw, hess_lw); nodes(XN, lw); std::swap(gh_node, hess_node); std::swap(gh_lw, hess_lw);
}
// Random effects U, scores Sg, and weights Wg of the rows of level j at the nodes, with the normalized weights lt of the nodes
bool level_nodes(Index j, const Mat& XN, const Vec& lw, const Vec& base, const Vec* a, Mat& U, Mat& Sg, Mat& Wg, Vec& lt) const {
    const int K = K0; const Index npt = XN.cols();
    const Index r0 = ptr0[j], nj = ptr0[j + 1] - r0; Eigen::Map<const Mat> L(A.data() + j * K * K, K, K); Eigen::Map<const RMat> T(P.fac[0].T.data() + r0 * K, nj, K);
    U = XN; Sg.resize(nj, npt); Wg.resize(nj, npt); lt.resize(npt); Vec e; L.transpose().template triangularView<Eigen::Upper>().solveInPlace(U); U.colwise() += u.segment(j * K, K);
    EvalIn in{P.y.data() + r0, P.size.data() + r0, P.wt.data() + r0, nullptr, {nullptr, nullptr, nullptr}}; for (int k = 0; k < 3; ++k) if (a[k].size()) in.a[k] = a[k].data() + r0;
    for (Index g = 0; g < npt; ++g) { e = base.segment(r0, nj); e.noalias() += T * U.col(g); in.eta = e.data(); EvalOut o; o.s = Sg.data() + g * nj; o.w = Wg.data() + g * nj; lt[g] = lw[g] + evaluate(P.fs, in, nj, o, 2) - 0.5 * U.col(g).squaredNorm(); if (!std::isfinite(lt[g])) lt[g] = -kInf; }
    const double mx = lt.maxCoeff(); if (!(mx > -kInf)) return false;
    double sm = 0; for (Index g = 0; g < npt; ++g) { lt[g] = lt[g] > -kInf ? std::exp(lt[g] - mx) : 0; sm += lt[g]; } lt /= sm;
    for (Index g = 0; g < npt; ++g) if (lt[g] == 0) { Sg.col(g).setZero(); Wg.col(g).setZero(); }
    return true;
}
// Derivatives of the conditional means of the random effects with respect to the fixed effects (rows: random effects), which are the
// conditional covariances of the random effects and the scores. An empty matrix if they are not available in this form.
Mat mean_slopes(const Vec& psi) {
    const int K = K0, p = P.p; if (!(F == 1 && !gram && gh_node.size() && p > 0 && !P.fs.multi && !pt.size() && !rc.on && !P.omega.size() && !P.cw.size() && !(P.extra_rows > 0) && K <= kBig)) return Mat(0, 0);
    border = false; if (!psi.allFinite() || !set_parameters(psi) || !std::isfinite(find_mode(1e-16))) return Mat(0, 0);
    Mat XN; Vec lw, base; hessian_nodes(XN, lw); fixed_part(base); Mat G = Mat::Zero(Index(m0) * K, p); std::atomic<bool> ok(true);
    parallel_chunks(m0, chunk0(), threads(), [&](Index b, Index e, int) {
        LevelRows X(P); Mat U, Sg, Wg, Q; Vec lt;
        for (Index j = b; j < e; ++j) {
            if (!level_nodes(j, XN, lw, base, a, U, Sg, Wg, lt)) { ok = false; continue; }
            const Vec mean = U * lt; U.colwise() -= mean; X.set(ptr0[j], ptr0[j + 1]); X.product(Sg * lt.asDiagonal() * U.transpose(), Q);
            if (P.Xs.on) for (size_t c = 0; c < X.cols.size(); ++c) G.block(j * K, X.cols[c], K, 1) = Q.col(c); else G.middleRows(j * K, K) = Q;
        }
    });
    return ok ? G : Mat(0, 0);
}
bool beta_hessian(const Vec& psi, Mat& Hb) {
    const int p = P.p, K = K0; if (!psi.allFinite() || !set_parameters(psi)) return false;
    if (!std::isfinite(find_mode(1e-16))) return false;
    std::atomic<bool> ok(true);
    if (!gh_node.size()) {
        evaluate_rows(eta, 3); const Vec e0 = eta, w0 = w, w1 = dw; Vec w2(P.n), step(P.n);
        if (P.fs.constant_weight()) w2.setZero(); else {
            for (Index i = 0; i < P.n; ++i) { const double a = std::fabs(w0[i]), r = w1[i] != 0 ? a / std::fabs(w1[i]) : kInf, g = a > 0 ? 1 / std::sqrt(a) : 1; const double x = std::min(r, g); step[i] = 1e-3 * (x > 0 && std::isfinite(x) ? x : 1); }
            eta = e0 + step; evaluate_rows(eta, 3); w2 = dw; const Vec up = eta; eta = e0 - step; evaluate_rows(eta, 3); w2 = (w2 - dw).cwiseQuotient(up - eta); eta = e0; evaluate_rows(eta, 3);
        }
        if (!w2.allFinite()) return false;
        Vec total(P.n);
        low_rank(Hb, K * (K + 1) / 2 + 3 * K, [&](Index j, LevelRows& X, Mat& Fm, Vec& sign) {
            const Index r0 = ptr0[j], nj = ptr0[j + 1] - r0; const auto W = w0.segment(r0, nj), D1 = w1.segment(r0, nj);
            Eigen::Map<const RMat> T(P.fac[0].T.data() + r0 * K, nj, K); Eigen::Map<const Mat> L(A.data() + j * K * K, K, K);
            Mat R = T; L.transpose().template triangularView<Eigen::Upper>().template solveInPlace<Eigen::OnTheRight>(R);
            const Vec h = R.rowwise().squaredNorm(), x = R.transpose() * h.cwiseProduct(D1), d = 0.5 * (h.cwiseProduct(w2.segment(r0, nj)) - D1.cwiseProduct(R * x)); total.segment(r0, nj) = W + d;
            // rows of Fm: C, then the combinations that turn the terms with B into squares, then q_ab
            Mat C, B; X.product(W.asDiagonal() * R, C); X.product(d.asDiagonal() * R, B);
            const Mat RR = R.transpose() * d.asDiagonal() * R - Mat::Identity(K, K); const int nq = K * (K + 1) / 2; Fm.resize(nq + 3 * K, C.cols()); sign.resize(nq + 3 * K);
            // C' RR C - B'C - C'B = C' RR C - (B + C)'(B + C) / 2 + (B - C)'(B - C) / 2, with the eigenvectors of RR for the first term
            Eigen::SelfAdjointEigenSolver<Mat> es(RR); Fm.topRows(K).noalias() = es.eigenvectors().transpose() * C; sign.head(K) = es.eigenvalues();
            Fm.middleRows(K, K) = B + C; sign.segment(K, K).setConstant(-0.5); Fm.middleRows(2 * K, K) = B - C; sign.segment(2 * K, K).setConstant(0.5);
            Mat V(nj, nq); int k = 0; for (int a = 0; a < K; ++a) for (int c = 0; c <= a; ++c, ++k) { V.col(k) = D1.cwiseProduct(R.col(a)).cwiseProduct(R.col(c)); sign[3 * K + k] = a == c ? -0.5 : -1; }
            Mat Q; X.product(V, Q); Q.noalias() -= (V.transpose() * R) * C; Fm.bottomRows(nq) = Q;
        });
        Mat M; x_crossproduct(total, M); Hb += M;
    } else {
        // Centered and scaled as in agq(), but with more nodes: the covariance of the scores is less accurate than the likelihood with the same nodes.
        Mat XN; Vec lw; hessian_nodes(XN, lw); const Index npt = XN.cols();
        Vec base; fixed_part(base); Vec total(P.n);
        low_rank(Hb, npt, [&](Index j, LevelRows& X, Mat& Fm, Vec& sign) {
            const Index r0 = ptr0[j], nj = ptr0[j + 1] - r0; Mat U, Sg, Wg; Vec lt;
            if (!level_nodes(j, XN, lw, base, a, U, Sg, Wg, lt)) { ok = false; Fm.resize(0, X.columns()); sign.resize(0); total.segment(r0, nj).setZero(); return; }
            total.segment(r0, nj) = Wg * lt; const Vec mean = Sg * lt; Sg.colwise() -= mean; for (Index g = 0; g < npt; ++g) Sg.col(g) *= std::sqrt(lt[g]);
            X.product(Sg, Fm); sign.setConstant(npt, -1);
        });
        if (!ok) return false;
        Mat M; x_crossproduct(total, M); Hb += M;
    }
    if (P.beta_prec > 0) Hb.diagonal() += P.beta_prec * P.beta_pen;
    if (P.soft > 0 && !soft_hessian(Hb)) return false;
    return Hb.allFinite();
}
// Hessian of the penalty -c log|J| / 2 of soft_penalty(), with J = X'diag(W)X, a function of e = X beta through the weights W(e). With
// h_i = x_i'J^{-1}x_i and M_j = dJ / d beta_j = X'diag(W' x_j)X, it is
//   -c / 2 { X'diag(h W'')X - S },  S_jk = tr(J^{-1} M_j J^{-1} M_k).
// The matrices M_j are stored by the pairs (a, b), a <= b, of columns that occur together in a row, as the columns of a matrix T. If X is
// sparse because of factors with many levels, each M_j has few elements. Otherwise the exact Hessian is not computed.
mutable int soft_state = 0; mutable std::vector<int> pair_a, pair_b; mutable std::vector<Index> st_ptr; mutable std::vector<int> st_row, st_at; // pairs; pattern of T by columns; position in T of each triple of a row
bool soft_structure() const {
    if (soft_state) return soft_state > 0;
    soft_state = -1; const int p = P.p; if (P.fs.multi) return false;
    if (!P.Xs.on) { if (p <= 24) soft_state = 1; return soft_state > 0; }
    double triples = 0; for (Index i = 0; i < P.n; ++i) { const double k = double(P.Xs.ptr[i + 1] - P.Xs.ptr[i]); triples += 0.5 * k * k * (k + 1); } if (triples > 5e7) return false;
    std::vector<std::vector<int>> by(p); const auto& X = P.Xs; // the partners b >= a of each column a
    for (Index i = 0; i < P.n; ++i) for (Index k = X.ptr[i]; k < X.ptr[i + 1]; ++k) for (Index r = k; r < X.ptr[i + 1]; ++r) by[X.col[k]].push_back(X.col[r]);
    std::vector<Index> start(p + 1, 0); pair_a.clear(); pair_b.clear(); for (int a = 0; a < p; ++a) { auto& v = by[a]; std::sort(v.begin(), v.end()); v.erase(std::unique(v.begin(), v.end()), v.end()); for (int b : v) { pair_a.push_back(a); pair_b.push_back(b); } start[a + 1] = pair_a.size(); }
    const auto pair = [&](int a, int b) { return static_cast<int>(start[a] + (std::lower_bound(by[a].begin(), by[a].end(), b) - by[a].begin())); };
    std::vector<std::vector<int>> T(p); st_at.clear(); st_at.reserve(static_cast<size_t>(triples));
    for (int pass = 0; pass < 2; ++pass) {
        for (Index i = 0; i < P.n; ++i) for (Index k = X.ptr[i]; k < X.ptr[i + 1]; ++k) for (Index r = k; r < X.ptr[i + 1]; ++r) { const int q = pair(X.col[k], X.col[r]);
            for (Index j = X.ptr[i]; j < X.ptr[i + 1]; ++j) { auto& t = T[X.col[j]]; if (!pass) t.push_back(q); else st_at.push_back(static_cast<int>(st_ptr[X.col[j]] + (std::lower_bound(t.begin(), t.end(), q) - t.begin()))); } }
        if (!pass) { st_ptr.assign(1, 0); st_row.clear(); for (auto& t : T) { std::sort(t.begin(), t.end()); t.erase(std::unique(t.begin(), t.end()), t.end()); st_row.insert(st_row.end(), t.begin(), t.end()); st_ptr.push_back(st_row.size()); } if (double(st_row.size()) * double(pair_a.size()) > 2e10) return false; }
    }
    soft_state = 1; return true;
}
bool soft_hessian(Mat& Hb) {
    const int p = P.p; Vec e0, W, dW, up, down, h; Mat J; fixed_part(e0); soft_weights(e0, W, dW); x_crossproduct(W, J); if (!dense_cholesky(J, threads())) return false;
    { const double d = 1e-4; Vec x; soft_weights((e0.array() + d).matrix(), x, up); soft_weights((e0.array() - d).matrix(), x, down); up = (up - down) / (2 * d); }
    soft_leverage(J, h); Mat M, S = Mat::Zero(p, p); x_crossproduct(h.cwiseProduct(up), M);
    if (!P.Xs.on) { // S_jk is the inner product of L^{-1} M_j L^{-T} and L^{-1} M_k L^{-T}
        const Mat Q = J.triangularView<Eigen::Lower>().solve(P.X.transpose()); const Index pairs = Index(p) * (p + 1) / 2; Mat K = Mat::Zero(pairs, p), V; const Index step = 512; V.resize(pairs, step);
        for (Index b = 0; b < P.n; b += step) { const Index k = std::min(step, P.n - b); for (Index i = 0; i < k; ++i) { double* v = V.data() + i * pairs; for (int c = 0; c < p; ++c) for (int r = c; r < p; ++r) *v++ = (r == c ? 1 : M_SQRT2) * dW[b + i] * Q(r, b + i) * Q(c, b + i); } K.noalias() += V.leftCols(k) * P.X.middleRows(b, k); }
        S.noalias() = K.transpose() * K;
    } else {
        std::vector<double> t(st_row.size(), 0.0); size_t at = 0; const auto& X = P.Xs;
        for (Index i = 0; i < P.n; ++i) for (Index k = X.ptr[i]; k < X.ptr[i + 1]; ++k) for (Index r = k; r < X.ptr[i + 1]; ++r) { const double v = dW[i] * X.x[k] * X.x[r]; for (Index j = X.ptr[i]; j < X.ptr[i + 1]; ++j) t[st_at[at++]] += v * X.x[j]; }
        Mat V; dense_inverse(J, V, threads()); const Index np = pair_a.size();
        parallel_tasks(p, threads(), [&](Index j, int) { // N = J^{-1} M_j J^{-1} at the pairs, then its inner products with all M_k
            std::vector<double> N(np, 0.0);
            for (Index q = st_ptr[j]; q < st_ptr[j + 1]; ++q) { const int a = pair_a[st_row[q]], b = pair_b[st_row[q]]; const double m = t[q]; if (m == 0) continue; const double *va = V.data() + Index(a) * p, *vb = V.data() + Index(b) * p;
                if (a == b) for (Index r = 0; r < np; ++r) N[r] += m * va[pair_a[r]] * va[pair_b[r]]; else for (Index r = 0; r < np; ++r) N[r] += m * (va[pair_a[r]] * vb[pair_b[r]] + vb[pair_a[r]] * va[pair_b[r]]); }
            for (int k = 0; k < p; ++k) { double s = 0; for (Index q = st_ptr[k]; q < st_ptr[k + 1]; ++q) { const int r = st_row[q]; s += (pair_a[r] == pair_b[r] ? 1 : 2) * t[q] * N[r]; } S(k, j) = s; }
        });
    }
    Hb -= 0.5 * P.soft * (M - S); return true;
}
// Rows of X of one level, restricted to the columns that occur in it if X is sparse.
struct LevelRows {
    const Problem& P; Index b = 0, e = 0; std::vector<int> pos, cols; explicit LevelRows(const Problem& q) : P(q) { if (P.Xs.on) pos.assign(P.p, -1); }
    void set(Index b_, Index e_) {
        b = b_; e = e_; if (!P.Xs.on) return;
        for (int c : cols) pos[c] = -1;
        cols.clear(); for (Index k = P.Xs.ptr[b]; k < P.Xs.ptr[e]; ++k) if (pos[P.Xs.col[k]] < 0) { pos[P.Xs.col[k]] = 0; cols.push_back(P.Xs.col[k]); }
        std::sort(cols.begin(), cols.end()); for (size_t k = 0; k < cols.size(); ++k) pos[cols[k]] = static_cast<int>(k);
    }
    Index columns() const { return P.Xs.on ? static_cast<Index>(cols.size()) : P.p; }
    void product(const Mat& V, Mat& out) const { // V'X
        if (!P.Xs.on) { out.noalias() = V.transpose() * P.X.middleRows(b, e - b); return; }
        out.setZero(V.cols(), columns()); for (Index i = b; i < e; ++i) for (Index k = P.Xs.ptr[i]; k < P.Xs.ptr[i + 1]; ++k) out.col(pos[P.Xs.col[k]]) += P.Xs.x[k] * V.row(i - b).transpose();
    }
};
// H = sum over the levels of Fm' diag(sign) Fm, where f(j, X, Fm, sign) computes the terms of level j. The products of a batch of levels
// are added to H by ranges of columns, so that the threads need no copies of H.
template <class Fun> void low_rank(Mat& H, Index rank, Fun f) {
    const int p = P.p; H.setZero(p, p); (void) rank;
    if (!P.Xs.on && p <= 64) {
        const Vec h = parallel_sum(m0, chunk0(), Index(p) * p, threads(), [&](Index b, Index e, int, double* acc) {
            LevelRows X(P); Mat Fm, G; Vec sign; for (Index j = b; j < e; ++j) { X.set(ptr0[j], ptr0[j + 1]); f(j, X, Fm, sign); G = sign.asDiagonal() * Fm; Eigen::Map<Mat>(acc, p, p).noalias() += Fm.transpose() * G; } });
        H = Eigen::Map<const Mat>(h.data(), p, p); return;
    }
    const Index batch = 256; std::vector<Mat> Fs(batch); std::vector<Vec> ss(batch); std::vector<std::vector<int>> cs(batch); std::vector<std::unique_ptr<LevelRows>> X(threads());
    for (Index b = 0; b < m0; b += batch) {
        const Index k = std::min(batch, m0 - b);
        parallel_tasks(k, threads(), [&](Index t, int th) { if (!X[th]) X[th].reset(new LevelRows(P)); X[th]->set(ptr0[b + t], ptr0[b + t + 1]); f(b + t, *X[th], Fs[t], ss[t]); cs[t] = X[th]->cols; });
        if (!P.Xs.on) { // one product for all levels of the batch
            Index r = 0; for (Index t = 0; t < k; ++t) r += Fs[t].rows();
            Mat Z(r, p); Vec z(r); r = 0; for (Index t = 0; t < k; ++t) { Z.middleRows(r, Fs[t].rows()) = Fs[t]; z.segment(r, Fs[t].rows()) = ss[t]; r += Fs[t].rows(); }
            const Mat G = z.asDiagonal() * Z; parallel_chunks(p, 64, threads(), [&](Index c0, Index c1, int) { H.block(c0, c0, p - c0, c1 - c0).noalias() += Z.rightCols(p - c0).transpose() * G.middleCols(c0, c1 - c0); });
            continue;
        }
        double work = 0; for (Index t = 0; t < k; ++t) work += double(cs[t].size()) * cs[t].size() * Fs[t].rows();
        const int nt = work < 2e5 ? 1 : threads(); const Index width = std::max<Index>(1, (p + 4 * nt - 1) / (4 * nt));
        parallel_chunks(p, nt == 1 ? p : width, nt, [&](Index lo, Index hi, int) {
            Mat G, V; for (Index t = 0; t < k; ++t) {
                const auto& c = cs[t]; const Index d = c.size(), i0 = std::lower_bound(c.begin(), c.end(), int(lo)) - c.begin(), i1 = std::lower_bound(c.begin(), c.end(), int(hi)) - c.begin(); if (i1 <= i0) continue;
                G.noalias() = ss[t].asDiagonal() * Fs[t].middleCols(i0, i1 - i0); V.noalias() = Fs[t].rightCols(d - i0).transpose() * G;
                for (Index a = i0; a < i1; ++a) { double* h = H.data() + Index(c[a]) * p; const double* v = V.data() + (a - i0) * (d - i0); for (Index r = a; r < d; ++r) h[c[r]] += v[r - i0]; }
            }
        });
    }
    H.triangularView<Eigen::StrictlyUpper>() = H.transpose();
}
