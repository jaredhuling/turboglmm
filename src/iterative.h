// Members of Engine: iterative solution of the system of the crossed factors.
//
// The direct method factorizes the Schur complement S = D - B A^{-1} B' of factor 0.
// With tens of thousands of densely connected levels this is impractical. Here S is
// only multiplied by vectors. Let M = L L' hold the diagonal blocks of S (one block
// per level) and let w_1, ..., w_N be fixed vectors with independent entries -1 or 1.
//
//  * S x = b is solved by conjugate gradients with preconditioner M.
//  * log det S = log det M + tr log(E), with E = L^{-1} S L^{-T}, whose diagonal blocks
//    are identity matrices, so tr(E - I) = 0 and
//        tr log(E) = mean over k of w_k' [log(E) - (E - I)] w_k  in expectation.
//    w' log(E) w follows from the coefficients of the conjugate gradient iterations
//    for S x = L w (Lanczos quadrature).
//  * S^{-1} = M^{-1} + E[(x_k - y_k) y_k'], x_k = S^{-1} L w_k, y_k = L^{-T} w_k, because
//    E[L w w' L^{-1}] = I and E[y y'] = M^{-1}. The first term is exact, so that only the
//    difference between S^{-1} and M^{-1} is estimated. The gradient is linear in H^{-1},
//    hence unbiased given the mode of the random effects.
//
// The value and the gradient have different Monte Carlo errors. The estimates solve
// "gradient = 0", which is a smooth function of the parameters because the w_k are fixed.
bool iterative = false, cg_failed = false;
int nprobe = 32, probe_from = 0, probe_to = 32; // probes used for S^{-1}: [probe_from, probe_to)
double probe_tol = 1e-5;
long cg_iterations = 0;
std::vector<Index> dpos;            // first diagonal block of each factor
std::vector<double> Dm, Dl, Di;     // blocks of D, L, and M^{-1}, column-major
RMat probe_x, XP, YP;               // S^{-1} L w, and the two factors of the estimated part of H^{-1}
Vec probe_ld;                       // w' [log(E) - (E - I)] w for each probe

static double probe_sign(Index c, int k) {
    std::uint64_t z = (std::uint64_t(c) << 20) + std::uint64_t(k / 64) + 0x9E3779B97F4A7C15ULL * 7919;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; z ^= z >> 31;
    return (z >> (k % 64)) & 1 ? 1.0 : -1.0;
}
// f(factor, level, first coefficient, position of its block) over the levels of factors 1, 2, ...
template <class Fn> void each_level(Fn fn) {
    for (int f = 1; f < F; ++f) {
        const Factor& g = P.fac[f]; const Index KK = Index(g.K) * g.K;
        parallel_chunks(g.m, std::max(1, g.m / 128), threads(), [&](Index b, Index e, int) { for (Index l = b; l < e; ++l) fn(f, l, g.off + l * g.K, dpos[f] + l * KK); });
    }
}
bool diagonal_blocks(const Vec& wt) {
    if (dpos.empty()) {
        dpos.assign(F, 0); Index at = 0;
        for (int f = 1; f < F; ++f) { dpos[f] = at; at += Index(P.fac[f].m) * P.fac[f].K * P.fac[f].K; }
        Dm.resize(at); Dl.resize(at); Di.resize(at);
    }
    std::atomic<bool> ok(true); Vec ld = Vec::Zero(q2);
    each_level([&](int f, Index l, Index c, Index at) {
        const Factor& g = P.fac[f]; const int K = g.K;
        Eigen::Map<Mat> D(Dm.data() + at, K, K), L(Dl.data() + at, K, K), Iv(Di.data() + at, K, K);
        D.setIdentity();
        for (int k = g.optr[l]; k < g.optr[l + 1]; ++k) {
            const int i = g.obs[k]; const double* t = g.T.data() + Index(i) * K;
            for (int a = 0; a < K; ++a) for (int b = 0; b < K; ++b) D(b, a) += wt[i] * t[a] * t[b];
        }
        L = D;
        for (Index k = cptr[c]; k < cptr[c + 1]; ++k) { // the K coefficients of a level are adjacent in R_j
            const Index j = cj[k], rj = rptr[j + 1] - rptr[j];
            for (int m = 0; m < K0; ++m) { const double* x = B.data() + rptr[j] * K0 + m * rj + cpos[k]; for (int a = 0; a < K; ++a) for (int b = 0; b < K; ++b) L(b, a) -= x[a] * x[b]; }
        }
        if (K == 1) { if (!(L(0, 0) > 0)) { ok = false; return; } ld[c] = std::log(L(0, 0)); Iv(0, 0) = 1 / L(0, 0); L(0, 0) = std::sqrt(L(0, 0)); return; }
        Eigen::LLT<Mat> llt(L); if (llt.info() != Eigen::Success) { ok = false; return; }
        L = llt.matrixL(); Iv = llt.solve(Mat::Identity(K, K));
        for (int a = 0; a < K; ++a) ld[c] += 2 * std::log(L(a, a));
    });
    if (!ok) return false;
    const double s = ld.sum(); if (!std::isfinite(s)) return false;
    logdet_u += s;
    return true;
}
// Z = M^{-1} R
void precondition(const RMat& R, RMat& Z) {
    each_level([&](int f, Index, Index c, Index at) {
        const int K = P.fac[f].K;
        if (K == 1) Z.row(c).noalias() = Di[at] * R.row(c);
        else Z.middleRows(c, K).noalias() = Eigen::Map<const Mat>(Di.data() + at, K, K) * R.middleRows(c, K);
    });
}
// Out = S V
RMat cg_c, cg_e;
void multiply_s(const RMat& V, RMat& Out) {
    const Index N = V.cols(); cg_c.resize(q0, N);
    parallel_chunks(m0, chunk0(), threads(), [&](Index b, Index e, int) {
        for (Index j = b; j < e; ++j) {
            const Index rj = rptr[j + 1] - rptr[j]; const int* rr = rrow.data() + rptr[j];
            for (int m = 0; m < K0; ++m) {
                const double* x = B.data() + rptr[j] * K0 + m * rj; double* o = cg_c.data() + (j * K0 + m) * N;
                for (Index k = 0; k < N; ++k) o[k] = 0;
                for (Index r = 0; r < rj; ++r) { const double y = x[r]; const double* v = V.data() + rr[r] * N; for (Index k = 0; k < N; ++k) o[k] += y * v[k]; }
            }
        }
    });
    const bool cross = F > 2; // factors 1, 2, ... also share rows with each other
    if (cross) {
        cg_e.resize(P.n, N);
        parallel_chunks(P.n, 1024, threads(), [&](Index b, Index e, int) {
            for (Index i = b; i < e; ++i) {
                double* o = cg_e.data() + i * N; for (Index k = 0; k < N; ++k) o[k] = 0;
                for (int f = 1; f < F; ++f) { const Factor& g = P.fac[f]; const double* t = g.T.data() + i * g.K;
                    for (int a = 0; a < g.K; ++a) { const double x = cg_w[i] * t[a]; const double* v = V.data() + (g.off + Index(g.lev[i]) * g.K + a) * N; for (Index k = 0; k < N; ++k) o[k] += x * v[k]; } }
            }
        });
    }
    each_level([&](int f, Index l, Index c, Index at) {
        const Factor& g = P.fac[f]; const int K = g.K;
        for (int a = 0; a < K; ++a) {
            double* o = Out.data() + (c + a) * N; const double* v = V.data() + (c + a) * N;
            if (cross) {
                for (Index k = 0; k < N; ++k) o[k] = v[k];
                for (int r = g.optr[l]; r < g.optr[l + 1]; ++r) { const Index i = g.obs[r]; const double x = g.T[i * K + a]; const double* y = cg_e.data() + i * N; for (Index k = 0; k < N; ++k) o[k] += x * y[k]; }
            } else {
                for (Index k = 0; k < N; ++k) o[k] = 0;
                for (int b = 0; b < K; ++b) { const double x = Dm[at + a + b * K]; const double* y = V.data() + (c + b) * N; for (Index k = 0; k < N; ++k) o[k] += x * y[k]; }
            }
            for (Index r = cptr[c + a]; r < cptr[c + a + 1]; ++r) {
                const Index j = cj[r], rj = rptr[j + 1] - rptr[j];
                for (int m = 0; m < K0; ++m) { const double x = B[rptr[j] * K0 + m * rj + cpos[r]]; const double* y = cg_c.data() + (j * K0 + m) * N; for (Index k = 0; k < N; ++k) o[k] -= x * y[k]; }
            }
        }
    });
}
Vec cg_w; // weights of the current factorization
// Solves S X = R for each column until the residual, in the norm of M^{-1}, has decreased
// by the factor tol. If ld is given, R must be L w, and ld receives w' [log(E) - (E - I)] w.
bool conjugate_gradients(RMat R, RMat& X, double tol, double* ld = nullptr) {
    const Index N = R.cols(), size = std::max<Index>(256, q2 / 64);
    RMat Z(q2, N), D, Q(q2, N); X.setZero(q2, N);
    precondition(R, Z); D = Z;
    const auto dots = [&](const RMat& a, const RMat& b) { return parallel_sum(q2, size, N, threads(), [&](Index lo, Index hi, int, double* acc) {
        for (Index i = lo; i < hi; ++i) { const double *x = a.data() + i * N, *y = b.data() + i * N; for (Index k = 0; k < N; ++k) acc[k] += x[k] * y[k]; } }); };
    Vec rz = dots(R, Z), alpha(N), beta = Vec::Zero(N); const Vec rz0 = rz;
    if (!rz.allFinite()) return false;
    std::vector<std::vector<double>> da(N), of(N); Vec a_old = Vec::Ones(N), b_old = Vec::Zero(N);
    std::vector<char> active(N); for (Index k = 0; k < N; ++k) active[k] = rz0[k] > 0;
    for (int it = 0; it < 2000; ++it) {
        bool any = false; for (Index k = 0; k < N; ++k) any = any || active[k];
        if (!any) break;
        ++cg_iterations;
        multiply_s(D, Q);
        const Vec dq = dots(D, Q);
        for (Index k = 0; k < N; ++k) {
            if (active[k] && !(dq[k] > 0)) return false; // not positive definite
            alpha[k] = active[k] ? rz[k] / dq[k] : 0;
        }
        parallel_chunks(q2, size, threads(), [&](Index lo, Index hi, int) {
            for (Index i = lo; i < hi; ++i) { double *x = X.data() + i * N, *r = R.data() + i * N; const double *d = D.data() + i * N, *y = Q.data() + i * N; for (Index k = 0; k < N; ++k) { x[k] += alpha[k] * d[k]; r[k] -= alpha[k] * y[k]; } }
        });
        precondition(R, Z);
        const Vec rn = dots(R, Z);
        for (Index k = 0; k < N; ++k) {
            if (!active[k]) { beta[k] = 0; continue; }
            if (!std::isfinite(rn[k])) return false;
            beta[k] = rn[k] / rz[k];
            if (ld) { da[k].push_back(1 / alpha[k] + b_old[k] / a_old[k]); of[k].push_back(std::sqrt(beta[k]) / alpha[k]); a_old[k] = alpha[k]; b_old[k] = beta[k]; }
            rz[k] = rn[k];
            if (rn[k] <= tol * tol * rz0[k]) active[k] = 0;
        }
        parallel_chunks(q2, size, threads(), [&](Index lo, Index hi, int) {
            for (Index i = lo; i < hi; ++i) { double* d = D.data() + i * N; const double* z = Z.data() + i * N; for (Index k = 0; k < N; ++k) d[k] = z[k] + beta[k] * d[k]; }
        });
    }
    for (Index k = 0; k < N; ++k) if (active[k]) return false;
    if (ld) for (Index k = 0; k < N; ++k) {
        const Index m = da[k].size(); Eigen::SelfAdjointEigenSolver<Mat> es;
        const Vec dg = Eigen::Map<const Vec>(da[k].data(), m), sb = Eigen::Map<const Vec>(of[k].data(), m).head(std::max<Index>(m - 1, 0));
        es.computeFromTridiagonal(dg, sb);
        double v = 0; for (Index i = 0; i < m; ++i) { if (!(es.eigenvalues()[i] > 0)) return false; v += es.eigenvectors()(0, i) * es.eigenvectors()(0, i) * std::log(es.eigenvalues()[i]); }
        ld[k] = rz0[k] * (v - (dg[0] - 1));
    }
    return true;
}
bool run_probes() {
    if (probe_x.rows() != q2 || probe_x.cols() != nprobe) probe_x.resize(q2, nprobe);
    probe_ld.resize(nprobe);
    const int block = 16;
    for (int k0 = 0; k0 < nprobe; k0 += block) {
        const int N = std::min(block, nprobe - k0); RMat R(q2, N), X;
        each_level([&](int f, Index, Index c, Index at) {
            const int K = P.fac[f].K;
            for (int a = 0; a < K; ++a) for (int k = 0; k < N; ++k) { double x = 0; for (int b = 0; b <= a; ++b) x += Dl[at + a + b * K] * probe_sign(c + b, k0 + k); R(c + a, k) = x; }
        });
        if (!conjugate_gradients(std::move(R), X, probe_tol, probe_ld.data() + k0)) return false;
        probe_x.middleCols(k0, N) = X;
    }
    return true;
}
// Fills XP and YP so that H^{-1} = (its value with M in place of S) + (XP YP' + YP XP') / (2 N).
void estimated_part() {
    const int N = probe_to - probe_from; XP.resize(q, N); YP.resize(q, N);
    each_level([&](int f, Index, Index c, Index at) {
        const int K = P.fac[f].K;
        for (int k = 0; k < N; ++k) for (int a = K - 1; a >= 0; --a) { // y = L^{-T} w
            double x = probe_sign(c + a, probe_from + k);
            for (int b = a + 1; b < K; ++b) x -= Dl[at + b + a * K] * YP(q0 + c + b, k);
            YP(q0 + c + a, k) = x / Dl[at + a + a * K];
        }
        for (int a = 0; a < K; ++a) for (int k = 0; k < N; ++k) XP(q0 + c + a, k) = probe_x(c + a, probe_from + k) - YP(q0 + c + a, k);
    });
    parallel_chunks(m0, chunk0(), threads(), [&](Index b, Index e, int) { for (Index j = b; j < e; ++j) for (RMat* R : {&XP, &YP}) { R->middleRows(j * K0, K0).setZero(); back_block(j, R->data(), N); } });
}
double estimated(Index a, Index b) const { return (XP.row(a).dot(YP.row(b)) + YP.row(a).dot(XP.row(b))) / (2.0 * XP.cols()); }
// Block of H^{-1} for the coefficients of one level. For one coefficient the estimate cannot
// be less than the exact part, 1 / (diagonal element of S), or more than the prior variance 1.
void level_inverse(int f, Index l, Mat& H) const {
    const Factor& g = P.fac[f]; const int K = g.K; const Index o = (f == 0 ? 0 : q0 + g.off) + l * K;
    H.resize(K, K);
    for (int c = 0; c < K; ++c) for (int r = 0; r < K; ++r) H(r, c) = f == 0 ? H00[(l * K + c) * K + r] : sinv(g.off + l * K + r, g.off + l * K + c);
    if (!iterative) return;
    Mat Q(K, K); for (int c = 0; c < K; ++c) for (int r = 0; r < K; ++r) Q(r, c) = estimated(o + r, o + c);
    Eigen::SelfAdjointEigenSolver<Mat> es(Q); // the difference is positive semidefinite
    H += es.eigenvectors() * es.eigenvalues().cwiseMax(0).asDiagonal() * es.eigenvectors().transpose();
}
