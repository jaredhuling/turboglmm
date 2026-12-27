// Gaussian models with the identity link and one residual variance. Included inside class Engine.
//
// The likelihood depends on the data only through crossproducts, which are computed once; an evaluation
// then does not depend on the number of rows. Let s = 1/sigma^2, let Z0 be the design of factor 0, and let
// V = [Zo X e] hold the designs of the other factors, the fixed effects, and the residuals e of the least squares
// fit without random effects. With L = blockdiag(Lambda, ..., Lambda, I) for V, L0 = Lambda of factor 0,
// and D = diag(1 for the random effects, 0 for X and e), eliminating factor 0 from the joint matrix of
// the penalized least squares problem leaves
//   T = D + L' N L,   N = s V'V - s^2 sum_j B_j H_j B_j',
// where j is a level of factor 0, B_j = V'Z0_j L0, A_j = I + s L0' Z0_j'Z0_j L0, and H_j = A_j^{-1}.
// The last pivot of the Cholesky decomposition of T is the penalized sum of squares over sigma^2, `gpen`, and
//   -2 log L = n log(2 pi sigma^2) + sum_j log|A_j| + log|T_1| + gpen,
// where T_1 is the part of T for the other factors, and for X with REML.
// Gradient: let M be the inverse of T_1 padded with zeros, v = (-solution, 1), and Q = L (M + v v') L'. Then
//   d(-log L) = sum_j tr(H_j dA_j) / 2 + tr(Q dN) / 2 + tr((M + v v') dL' N L).
//
// Profile over sigma^2: with Lambda = sigma R, T, A_j, and the solution depend on R only, if they are computed with s = 1 and
// Lambda = R. With nu = n, or n - p with REML, the minimizing variance is gpen / nu, and the gradient with respect to R is the one
// above with v v' multiplied by omega = nu / gpen. See fit_gram() in fit.cpp for the return to the original parameters.
//
// Two forms: V'Z0 is stored in full (gram_full), or by the nonzero blocks of each level of factor 0 (gram_blocks), with
// a dense or a sparse T.
//
// Subtracting crossproducts loses digits when the residual variance is a tiny part of the variance of e. gram_bad is then set,
// and the model is fitted from its rows.
bool gram = false, gram_bad = false, gblocks = false;
bool gprofile = false, greml = true;       // is objective() the profile, and of which likelihood?
Index gn = 0, gt = 0;                      // observations; rows of V'
double gll = 0;                            // sum of the log weights
Vec gb0;                                   // least squares coefficients
std::vector<double> gzz;                   // Z0_j'Z0_j, K0 x K0 for each level
Mat gVZ, gVV;                              // V'Z0 and V'V; with gblocks, only the rows (and columns) of X and e
std::vector<double> gclass_zz, gclass_n; std::vector<Mat> gclass; // sums over the levels with equal Z0_j'Z0_j, if K0 = 1
std::vector<double> gzo;                   // gblocks: Zo'Z0_j, r_j x K0, in the order of rrow
std::vector<std::vector<double>> gdiag;    // gblocks: Z_f'Z_f for each level of factor f
Mat gVo;                                   // gblocks: [X e]'Zo
struct GramPair { int f, g; std::vector<int> ptr, row; std::vector<double> x; }; // gblocks: Z_g'Z_f by level of f, for f < g
std::vector<GramPair> gpair;
Mat gN, gP, gQ, gW, gV, gLV; Vec gv, gcoef;
double gpen = 0, glu = 0, glc = 0, gld = 0, gds = 0; std::vector<Mat> gG; // results of an evaluation: pieces of the likelihood and derivatives

struct GramFactor { const int* lev; const double* Z; int m, K; };
bool gram_build(Index n, const std::vector<GramFactor>& fac, const Eigen::Ref<const Mat>& X, const Eigen::Ref<const Vec>& y, const Eigen::Ref<const Vec>& wt, const Eigen::Ref<const Vec>& offset) {
    const int nf = static_cast<int>(fac.size()), p = static_cast<int>(X.cols()); if (!nf || n < 2) return false;
    F = nf; m0 = fac[0].m; K0 = fac[0].K; q0 = Index(m0) * K0; q2 = 0; std::vector<Index> at(nf, 0);
    for (int f = 1; f < nf; ++f) { at[f] = P.fac[f].off = q2; q2 += Index(fac[f].m) * fac[f].K; }
    if (K0 > kBig || double(p) * p > 2.0 * double(n) + 1e6) return false;
    double wmin = kInf; bool unit = true; for (Index i = 0; i < n; ++i) { wmin = std::min(wmin, wt[i]); unit = unit && wt[i] == 1; }
    if (!(wmin > 0) || !std::isfinite(wmin)) return false;
    // V'Z0 in full if at least 15% of its blocks occur
    const double full = double(q2) * double(m0); std::vector<int> row, cell; std::vector<Index> first; Index nc = 0; gblocks = false;
    if (q2 > 0 && 4 * full > double(n)) {
        // cells: combinations of levels that occur, sorted by the level of factor 0
        row.resize(n); std::vector<int> start(m0 + 1, 0); for (Index i = 0; i < n; ++i) ++start[fac[0].lev[i] + 1];
        for (int j = 0; j < m0; ++j) start[j + 1] += start[j];
        { std::vector<int> at0(start.begin(), start.end() - 1); for (Index i = 0; i < n; ++i) row[at0[fac[0].lev[i]]++] = static_cast<int>(i); }
        cell.assign(n, 0); for (Index i = 0; i < n; ++i) cell[i] = fac[0].lev[i]; nc = m0;
        for (int f = 1; f < nf; ++f) { // split the cells, whose rows are contiguous in `row`, by the levels of factor f
            std::vector<int> where(fac[f].m, -1), count, next(n), lab; Index b = 0, made = 0;
            while (b < n) {
                Index e = b; const int c = cell[row[b]]; const Index base = made; lab.clear(); count.clear();
                while (e < n && cell[row[e]] == c) { const int l = fac[f].lev[row[e]]; if (where[l] < 0) { where[l] = static_cast<int>(lab.size()); lab.push_back(l); count.push_back(0); } ++count[where[l]]; ++e; }
                made += lab.size(); std::vector<int> pos(lab.size() + 1, 0); for (size_t k = 0; k < lab.size(); ++k) pos[k + 1] = pos[k] + count[k];
                for (Index i = b; i < e; ++i) { const int k = where[fac[f].lev[row[i]]]; next[b + pos[k]++] = row[i]; }
                for (Index i = b, k = 0; i < e; ++i) { while (i - b >= pos[k]) ++k; row[i] = next[i]; cell[row[i]] = static_cast<int>(base + k); }
                for (int l : lab) where[l] = -1;
                b = e;
            }
            nc = made;
        }
        first.assign(nc, -1); for (Index i = 0; i < n; ++i) if (first[cell[row[i]]] < 0) first[cell[row[i]]] = row[i];
        double blocks = 0; // combinations of a level of factor 0 and a level of another factor
        { std::vector<int> seen(q2, -1); for (Index c = 0; c < nc; ++c) for (int f = 1; f < nf; ++f) { const int j = fac[0].lev[first[c]]; int& s = seen[at[f] + fac[f].lev[first[c]] * fac[f].K]; if (s != j) { s = j; blocks += fac[f].K; } } }
        gblocks = blocks < 0.15 * full;
    }
    const Index t = q2 + p + 1, tx = gblocks ? p + 1 : t, o = gblocks ? 0 : q2; gt = t; gn = n; // o: first row of X in gVZ
    if (!gblocks && (double(t) * double(q0) > 8.0 * double(n) + 1e6 || double(t) * double(t) > 2.0 * double(n) + 1e6)) return false;

    // Least squares on the fixed effects, then the crossproducts
    const Index step = 1024; Mat XX = Mat::Zero(p, p), Xb; Vec Xy = Vec::Zero(p), e = y - offset;
    const auto cross = [&](bool second) {
        for (Index b = 0; b < n; b += step) {
            const Index k = std::min(step, n - b); Xb = X.middleRows(b, k); if (!unit) Xb.array().colwise() *= wt.segment(b, k).array();
            if (!second) XX.noalias() += Xb.transpose() * X.middleRows(b, k);
            Xy.noalias() += Xb.transpose() * e.segment(b, k);
        }
    };
    gb0 = Vec::Zero(p);
    if (p) {
        cross(false); Eigen::LLT<Mat> llt(XX); if (llt.info() != Eigen::Success) return false;
        gb0 = llt.solve(Xy); e.noalias() -= X * gb0; Xy.setZero(); cross(true);
    }
    gll = 0; if (!unit) for (Index i = 0; i < n; ++i) gll += std::log(wt[i]);
    if (gblocks) { // the structure for one row per cell
        P.n = nc; for (int f = 0; f < nf; ++f) { P.fac[f].lev.resize(nc); for (Index c = 0; c < nc; ++c) P.fac[f].lev[c] = fac[f].lev[first[c]]; }
        init(); if (iterative) return false;
        gzo.assign(rrow.size() * K0, 0.0); gVo.setZero(p + 1, q2); gdiag.assign(nf, std::vector<double>()); for (int f = 1; f < nf; ++f) gdiag[f].assign(Index(fac[f].m) * fac[f].K * fac[f].K, 0.0);
    }
    gzz.assign(q0 * K0, 0.0); gVZ.setZero(tx, q0); gVV.setZero(tx, tx);
    std::vector<const double*> x(p + 1); for (int a = 0; a < p; ++a) x[a] = X.data() + X.outerStride() * a; x[p] = e.data();
    bool scalar = true; for (const auto& g : fac) scalar = scalar && g.K == 1;
    if (scalar && nf <= 2) {
        const double *Z0 = fac[0].Z, *Z1 = nf > 1 ? fac[1].Z : nullptr; const int *l0 = fac[0].lev, *l1 = nf > 1 ? fac[1].lev : nullptr;
        for (Index i = 0; i < n; ++i) {
            const double w = wt[i], z = w * Z0[i]; const int j = l0[i]; gzz[j] += z * Z0[i]; double* c = gVZ.data() + j * tx + o;
            for (int a = 0; a <= p; ++a) c[a] += z * x[a][i];
            if (!Z1) continue;
            const int l = l1[i]; const double z1 = w * Z1[i]; double* d;
            if (gblocks) { gzo[rptr[j] + P.fac[1].pos[cell[i]]] += z * Z1[i]; gdiag[1][l] += z1 * Z1[i]; d = gVo.data() + l * (p + 1); }
            else { gVZ(l, j) += z * Z1[i]; d = gVV.data() + l * t; d[l] += z1 * Z1[i]; d += q2; }
            for (int a = 0; a <= p; ++a) d[a] += z1 * x[a][i];
        }
    } else {
        int Kt = 0; for (const auto& g : fac) Kt += g.K;
        std::vector<double> z(Kt + p + 1); std::vector<Index> where(Kt + p + 1);
        if (gblocks) for (int f = 1; f < nf; ++f) for (int g = f + 1; g < nf; ++g) { // pairs of levels that occur
            GramPair r; r.f = f; r.g = g; r.ptr.assign(fac[f].m + 1, 0); std::vector<int> l; const Factor& a = P.fac[f];
            for (int k = 0; k < a.m; ++k) { l.clear(); for (int c = a.optr[k]; c < a.optr[k + 1]; ++c) l.push_back(P.fac[g].lev[a.obs[c]]); std::sort(l.begin(), l.end()); l.erase(std::unique(l.begin(), l.end()), l.end()); r.row.insert(r.row.end(), l.begin(), l.end()); r.ptr[k + 1] = static_cast<int>(r.row.size()); }
            r.x.assign(r.row.size() * a.K * fac[g].K, 0.0); gpair.push_back(r);
        }
        std::vector<std::vector<int>> pairpos(gpair.size()); // position of the pair of each cell
        for (size_t k = 0; k < gpair.size(); ++k) { const GramPair& r = gpair[k]; pairpos[k].resize(nc); for (Index c = 0; c < nc; ++c) { const int a = P.fac[r.f].lev[c]; pairpos[k][c] = static_cast<int>(std::lower_bound(r.row.begin() + r.ptr[a], r.row.begin() + r.ptr[a + 1], P.fac[r.g].lev[c]) - r.row.begin()); } }
        for (int a = 0; a <= p; ++a) where[Kt + a] = o + a;
        std::vector<int> K1(nf, K0); for (int f = 1; f < nf; ++f) K1[f] = K1[f - 1] + (f > 1 ? fac[f - 1].K : 0); // first position of factor f in z
        for (Index i = 0; i < n; ++i) {
            int c0 = 0; for (int f = 0; f < nf; ++f) for (int a = 0; a < fac[f].K; ++a) { z[c0] = fac[f].Z[i + n * a]; where[c0++] = at[f] + Index(fac[f].lev[i]) * fac[f].K + a; }
            for (int a = 0; a <= p; ++a) z[Kt + a] = x[a][i];
            const Index j = fac[0].lev[i]; double* zz = gzz.data() + j * K0 * K0; const Index rj = gblocks ? rptr[j + 1] - rptr[j] : 0;
            for (int c = 0; c < K0; ++c) {
                const double wz = wt[i] * z[c]; if (wz == 0) continue;
                for (int r = 0; r < K0; ++r) zz[r + c * K0] += wz * z[r];
                double* col = gVZ.data() + (j * K0 + c) * tx;
                if (!gblocks) { for (int r = K0; r < Kt + p + 1; ++r) col[where[r]] += wz * z[r]; continue; }
                for (int a = 0; a <= p; ++a) col[a] += wz * z[Kt + a];
                double* b = gzo.data() + rptr[j] * K0 + c * rj;
                for (int f = 1; f < nf; ++f) { const int ps = P.fac[f].pos[cell[i]]; for (int a = 0; a < fac[f].K; ++a) b[ps + a] += wz * z[K1[f] + a]; }
            }
            if (!gblocks) { for (int c = K0; c < Kt; ++c) { const double wz = wt[i] * z[c]; double* col = gVV.data() + where[c] * t; for (int r = c; r < Kt + p + 1; ++r) col[where[r]] += wz * z[r]; } continue; }
            for (int f = 1; f < nf; ++f) for (int c = 0; c < fac[f].K; ++c) {
                const double wz = wt[i] * z[K1[f] + c]; double* d = gdiag[f].data() + (Index(fac[f].lev[i]) * fac[f].K + c) * fac[f].K; for (int r = 0; r < fac[f].K; ++r) d[r] += wz * z[K1[f] + r];
                double* col = gVo.data() + where[K1[f] + c] * (p + 1); for (int a = 0; a <= p; ++a) col[a] += wz * z[Kt + a];
            }
            for (size_t k = 0; k < gpair.size(); ++k) { GramPair& r = gpair[k]; const int Kf = fac[r.f].K, Kg = fac[r.g].K; double* b = r.x.data() + Index(pairpos[k][cell[i]]) * Kf * Kg; for (int c = 0; c < Kf; ++c) for (int a = 0; a < Kg; ++a) b[a + c * Kg] += wt[i] * z[K1[r.f] + c] * z[K1[r.g] + a]; }
        }
    }
    gVV.block(o, o, p, p) = XX; gVV.block(o + p, o, 1, p) = Xy.transpose(); gVV(o + p, o + p) = unit ? e.squaredNorm() : (e.array().square() * wt.array()).sum();
    gVV.triangularView<Eigen::StrictlyUpper>() = gVV.transpose();
    if (K0 == 1 && !gblocks) { // levels with the same Z0_j'Z0_j, as with a random intercept and groups of equal size
        std::vector<double> u(gzz); std::sort(u.begin(), u.end()); u.erase(std::unique(u.begin(), u.end()), u.end());
        const double k = double(u.size());
        if (2 * k <= m0 && k * t * t <= 4e6) {
            gclass_zz = u; gclass_n.assign(u.size(), 0.0);
            std::vector<std::vector<int>> of(u.size()); for (int j = 0; j < m0; ++j) of[std::lower_bound(u.begin(), u.end(), gzz[j]) - u.begin()].push_back(j);
            for (size_t k = 0; k < u.size(); ++k) {
                gclass_n[k] = double(of[k].size()); Mat W(t, of[k].size()); for (size_t i = 0; i < of[k].size(); ++i) W.col(i) = gVZ.col(of[k][i]);
                Mat Y = Mat::Zero(t, t); Y.selfadjointView<Eigen::Lower>().rankUpdate(W); Y.triangularView<Eigen::StrictlyUpper>() = Y.transpose(); gclass.push_back(Y);
            }
        }
    }
    if (!gblocks) { q = q0 + q2; u = Vec::Zero(q); beta = Vec::Zero(p); for (auto& f : P.fac) f.Lambda = Mat::Zero(f.Kz, f.K); }
    P.n = 0; P.constant = 0.5 * gll - 0.9189385332046727 * double(gn); gG.resize(F); gram = true;
    return true;
}
// Y <- W W' (full), by blocks of columns that do not depend on the number of threads.
void gram_square(const Mat& W, Mat& Y) const {
    const Index t = W.rows(), k = W.cols();
    if (t <= 8) {
        Vec y = parallel_sum(k, 4096, t * t, threads(), [&](Index b, Index e, int, double* acc) {
            for (Index j = b; j < e; ++j) { const double* w = W.data() + j * t; for (Index c = 0; c < t; ++c) for (Index r = c; r < t; ++r) acc[r + c * t] += w[r] * w[c]; }
        });
        Y = Eigen::Map<Mat>(y.data(), t, t);
    } else {
        Y.setZero(t, t); const Index nb = 128;
        parallel_chunks(t, nb, threads(), [&](Index b, Index e, int) {
            Y.block(b, b, e - b, e - b).selfadjointView<Eigen::Lower>().rankUpdate(W.middleRows(b, e - b));
            if (e < t) Y.block(e, b, t - e, e - b).noalias() += W.bottomRows(t - e) * W.middleRows(b, e - b).transpose();
        });
    }
    Y.triangularView<Eigen::StrictlyUpper>() = Y.transpose();
}
// R <- L R or L' R for the block diagonal matrix L.
template <class M> void gram_left(M& R, bool transpose) const {
    for (int f = 1; f < F; ++f) {
        const Factor& g = P.fac[f]; const int K = g.K;
        if (K == 1) { R.middleRows(g.off, g.m) *= g.Lambda(0, 0); continue; }
        Mat x(K, R.cols()); for (Index l = 0; l < g.m; ++l) { auto b = R.middleRows(g.off + l * K, K); if (transpose) x.noalias() = g.Lambda.transpose() * b; else x.noalias() = g.Lambda * b; b = x; }
    }
}
void gram_both(Mat& R, bool transpose) const { gram_left(R, transpose); R.transposeInPlace(); gram_left(R, transpose); R.transposeInPlace(); }
// Cholesky factor of the K0 x K0 matrix A in place, and its inverse Li; returns log|A|, or NaN.
double gram_small(Mat& A, Mat& Li) const {
    double ld = 0;
    for (int c = 0; c < K0; ++c) {
        double d = A(c, c); for (int m = 0; m < c; ++m) d -= A(c, m) * A(c, m);
        if (!(d > 0) || !std::isfinite(d)) return std::numeric_limits<double>::quiet_NaN();
        ld += std::log(d); d = std::sqrt(d); A(c, c) = d;
        for (int r = c + 1; r < K0; ++r) { double y = A(r, c); for (int m = 0; m < c; ++m) y -= A(r, m) * A(c, m); A(r, c) = y / d; }
    }
    Li.setZero(); for (int c = 0; c < K0; ++c) { Li(c, c) = 1 / A(c, c); for (int r = c + 1; r < K0; ++r) { double y = 0; for (int m = c; m < r; ++m) y -= A(r, m) * Li(m, c); Li(r, c) = y / A(r, r); } }
    return ld;
}
Eigen::Map<const Mat> gram_zz(Index j) const { return Eigen::Map<const Mat>(gzz.data() + j * K0 * K0, K0, K0); }

// One evaluation at the current Lambda. `solve`: minimize over the fixed effects; otherwise their difference from gb0 is minus the
// first p elements of gcoef. `inM`: the fixed effects are integrated out. nu > 0: profile over the variance. what = 0: value,
// 1: also derivatives with respect to Lambda (gG) and s (gds), 2: also what state() needs, 3: derivatives of gpen / 2 alone.
bool gram_full(double s, bool solve, bool inM, double nu, int what) {
    const int p = P.p; const Index t = gt, h = q2 + (solve ? p : 0), hm = q2 + (inM ? p : 0); const bool grad = what > 0;
    const Mat L0 = P.fac[0].Lambda; const double l0 = L0(0, 0), a = s * l0 * l0;
    double ld = 0, trh = 0, zh = 0; Mat Y, Y2; // sum of log|A_j|, tr(H_j), and Z0_j'Z0_j H_j
    if (!gclass.empty()) {
        Y = Mat::Zero(t, t); if (grad) Y2 = Mat::Zero(t, t);
        for (size_t k = 0; k < gclass.size(); ++k) { const double d = 1 + a * gclass_zz[k], w = gclass_n[k]; ld += w * std::log(d); trh += w / d; zh += w * gclass_zz[k] / d; Y += gclass[k] / d; if (grad) Y2 += gclass[k] / (d * d); }
        Y *= l0 * l0;
    } else if (K0 == 1) {
        gW.resize(t, m0);
        const Vec tot = parallel_sum(m0, 1024, 3, threads(), [&](Index b, Index e, int, double* acc) {
            for (Index j = b; j < e; ++j) { const double d = 1 + a * gzz[j]; acc[0] += std::log(d); acc[1] += 1 / d; acc[2] += gzz[j] / d; gW.col(j) = gVZ.col(j) / std::sqrt(d); }
        });
        ld = tot[0]; trh = tot[1]; zh = tot[2]; gram_square(gW, Y); Y *= l0 * l0;
        if (grad) { parallel_chunks(m0, 1024, threads(), [&](Index b, Index e, int) { for (Index j = b; j < e; ++j) gW.col(j) /= std::sqrt(1 + a * gzz[j]); }); gram_square(gW, Y2); }
    } else {
        gW.resize(t, q0); if (grad) gV.resize(t, q0);
        const Vec tot = parallel_sum(m0, 256, 2, threads(), [&](Index b, Index e, int, double* acc) {
            Mat A(K0, K0), Li(K0, K0), x(K0, K0);
            for (Index j = b; j < e; ++j) {
                x.noalias() = gram_zz(j).lazyProduct(L0); A.noalias() = s * L0.transpose().lazyProduct(x); A.diagonal().array() += 1; acc[0] += gram_small(A, Li);
                acc[1] += Li.squaredNorm(); x.noalias() = L0.lazyProduct(Li.transpose());
                gW.middleCols(j * K0, K0).noalias() = gVZ.middleCols(j * K0, K0).lazyProduct(x);
                if (grad) gV.middleCols(j * K0, K0).noalias() = gW.middleCols(j * K0, K0).lazyProduct(Li);
            }
        });
        ld = tot[0]; trh = tot[1]; gram_square(gW, Y);
    }
    if (!std::isfinite(ld)) return false;
    gN = s * gVV - (s * s) * Y; Mat T = gN; gram_both(T, true); T.topLeftCorner(q2, q2).diagonal().array() += 1;
    gv.resize(t); Mat R = T.topLeftCorner(h, h); Vec b; if (solve) b = T.block(0, h, h, 1); else b = T.block(0, q2, q2, p + 1) * gcoef;
    if (h && !dense_cholesky(R, threads())) return false;
    const double top = solve ? T(t - 1, t - 1) : gcoef.dot(T.bottomRightCorner(p + 1, p + 1) * gcoef);
    if (h) R.triangularView<Eigen::Lower>().solveInPlace(b);
    gpen = top - b.squaredNorm(); if (h) R.triangularView<Eigen::Lower>().transpose().solveInPlace(b);
    gv.head(h) = -b; if (solve) gv[t - 1] = 1; else gv.tail(p + 1) = gcoef;
    gld = ld; glu = glc = 0; for (Index k = 0; k < h; ++k) (k < q2 ? glu : glc) += 2 * std::log(R(k, k));
    if (!gram_accurate(s)) return false;
    if (solve) beta = gb0 + b.tail(p);
    if (grad) {
        const double omega = nu > 0 ? nu / gpen : 1; const bool all = what != 3;
        gP = omega * gv * gv.transpose(); if (hm && all) { Mat M; dense_inverse(R.topLeftCorner(hm, hm), M, threads()); gP.topLeftCorner(hm, hm) += M; }
        gQ = gP; gram_both(gQ, false); if (!all) { trh = double(q0); zh = 0; }
        gds = gQ.cwiseProduct(gVV).sum() - s * gQ.cwiseProduct(Y).sum() + (double(q0) - trh) / s;
        if (K0 == 1) { const double y2 = gQ.cwiseProduct(Y2).sum(); gG[0] = Mat::Constant(1, 1, s * l0 * (zh - s * y2)); gds -= a * y2; }
        else {
            gLV.resize(t, q0); parallel_chunks(q0, 128, threads(), [&](Index b, Index e, int) { gLV.middleCols(b, e - b).noalias() = gQ * gV.middleCols(b, e - b); });
            const Vec tot = parallel_sum(m0, 256, K0 * K0 + 1, threads(), [&](Index b, Index e, int, double* acc) {
                Mat A(K0, K0), Li(K0, K0), H(K0, K0), ZL(K0, K0), x(K0, K0); Eigen::Map<Mat> G(acc, K0, K0); H.setZero();
                for (Index j = b; j < e; ++j) {
                    ZL.noalias() = gram_zz(j).lazyProduct(L0);
                    if (all) { A.noalias() = s * L0.transpose().lazyProduct(ZL); A.diagonal().array() += 1; gram_small(A, Li); H.noalias() = Li.transpose().lazyProduct(Li); } else H.setZero();
                    x.noalias() = gV.middleCols(j * K0, K0).transpose().lazyProduct(gLV.middleCols(j * K0, K0)); acc[K0 * K0] += x.trace();
                    H += s * s * x; G.noalias() += s * ZL.lazyProduct(H); G.noalias() -= (s * s) * gVZ.middleCols(j * K0, K0).transpose().lazyProduct(gLV.middleCols(j * K0, K0));
                }
            });
            gG[0] = Eigen::Map<const Mat>(tot.data(), K0, K0); gds -= s * tot[K0 * K0];
        }
        if (F > 1) { Mat NL = gN; gram_left(NL, true); NL.transposeInPlace(); // N L
            for (int f = 1; f < F; ++f) { const Factor& g = P.fac[f]; gG[f] = Mat::Zero(g.K, g.K); for (Index l = 0; l < g.m; ++l) gG[f].noalias() += NL.middleRows(g.off + l * g.K, g.K) * gP.middleCols(g.off + l * g.K, g.K); } }
        if (!solve && p) gcoef.head(p) = -(T.block(q2, 0, p, t) * gv); // derivative with respect to the fixed effects
    }
    if (what == 2) { // random effects, conditional covariances, and the matrices of the fixed effects
        if (K0 == 1) { gV.resize(t, m0); for (Index j = 0; j < m0; ++j) gV.col(j) = gVZ.col(j) * (l0 / (1 + a * gzz[j])); }
        const auto below = [&](const Mat& a) { Mat x = a; gram_left(x, false); return Mat(s * (gV.transpose() * x)); }; // the part for factor 0
        u.head(q0) = below(gv); u.tail(q2) = -gv.head(q2);
        S = R.topLeftCorner(q2, q2); sparse = iterative = false; if (q2) dense_inverse(S, Sinv, threads());
        if (solve && p) {
            Mat E = Mat::Zero(t, p); E.block(q2, 0, p, p).setIdentity();
            if (q2) { Mat x = R.block(q2, 0, p, q2).transpose(); S.triangularView<Eigen::Lower>().transpose().solveInPlace(x); E.topRows(q2) = -x; }
            KX.resize(q, p); KX.topRows(q0) = below(E); KX.bottomRows(q2) = -E.topRows(q2);
            const Mat Lc = R.block(q2, q2, p, p).triangularView<Eigen::Lower>(); C.noalias() = Lc * Lc.transpose(); Cllt.compute(C);
        }
        H00.resize(q0 * K0); Mat LO, SV; if (q2) { LO = Mat::Zero(t, t); LO.topLeftCorner(q2, q2) = Sinv; gram_both(LO, false); SV.noalias() = LO.topLeftCorner(q2, q2) * gV.topRows(q2); }
        Mat A(K0, K0), Li(K0, K0); for (Index j = 0; j < m0; ++j) {
            A.noalias() = s * (L0.transpose() * gram_zz(j) * L0); A.diagonal().array() += 1; gram_small(A, Li); Eigen::Map<Mat> H(H00.data() + j * K0 * K0, K0, K0); H.noalias() = Li.transpose() * Li;
            if (q2) H.noalias() += (s * s) * gV.block(0, j * K0, q2, K0).transpose() * SV.middleCols(j * K0, K0);
        }
    }
    return true;
}
bool gram_accurate(double s) {
    if (!std::isfinite(gpen + glu + glc + gld)) return false;
    if (gpen < 1e-4 * s * gVV(gVV.rows() - 1, gVV.rows() - 1)) { gram_bad = true; return false; }
    return true;
}
#include "gram_blocks.h"
#include "gram_sparse.h"
bool gram_core(double s, bool solve, bool inM, double nu, int what) { ++nfactor; return gsparse ? gram_sparse(s, solve, inM, nu, what) : gblocks ? gram_blocks(s, solve, inM, nu, what) : gram_full(s, solve, inM, nu, what); }
bool gram_lambda(const double* th) {
    for (auto& g : P.fac) g.Lambda.setZero();
    for (const auto& c : P.terms) { Mat L; if (!c.build(th + c.start, L) || !L.allFinite()) return false; P.fac[c.factor].Lambda.block(c.zcol, c.col, c.k, c.rank()) = L; }
    return true;
}
void gram_chain(const double* th, double* g) const { for (const auto& c : P.terms) c.chain(th + c.start, gG[c.factor].block(c.zcol, c.col, c.k, c.rank()), g + c.start); }

// The objective and its gradient in the usual parameters.
double gram_value(const Vec& psi, Vec* grad, bool keep = false) {
    ++neval; const int p = P.p, o0 = nbeta_outer(); if (!psi.allFinite() || !gram_lambda(psi.data() + o0)) return kInf;
    const double ls = nd() ? P.Ad(0, 0) * psi[o0 + P.ntheta] : 0, s = std::exp(-ls); if (!(s > 0) || !std::isfinite(s)) return kInf;
    if (!border) { gcoef.resize(p + 1); gcoef.head(p) = gb0 - psi.head(p); gcoef[p] = 1; beta = psi.head(p); }
    if (!gram_core(s, border, border, 0, keep ? 2 : grad ? 1 : 0)) return kInf;
    logdet_u = gld + glu; logdet_c = glc;
    double val = 0.5 * (double(gn) * ls + logdet_u + gpen) - P.constant; if (border) val += 0.5 * logdet_c - P.logdet_x - 0.9189385332046727 * p;
    if (grad) {
        grad->setZero(npar()); if (!border && p) grad->head(p) = gcoef.head(p);
        gram_chain(psi.data() + o0, grad->data() + o0); if (nd()) (*grad)[o0 + P.ntheta] = P.Ad(0, 0) * 0.5 * (double(gn) - s * gds);
    }
    return val;
}
// The profile over the variance and the fixed effects. x: parameters of Lambda / sigma.
double gram_nu() const { return double(gn) - (greml ? P.p : 0); }
Vec gx, gxg; double gxf = kInf;            // the last evaluation, which polish() often repeats
double gram_profile(const Vec& x, Vec* grad) {
    if (grad && gx.size() == x.size() && gx == x && std::isfinite(gxf)) { *grad = gxg; return gxf; }
    ++neval; if (!x.allFinite() || !gram_lambda(x.data())) return kInf;
    const double nu = gram_nu(); if (!gram_core(1, true, greml, nu, grad ? 1 : 0)) return kInf;
    double val = 0.5 * (nu * (1 + std::log(gpen / nu)) + gld + glu) - P.constant; if (greml) val += 0.5 * glc - P.logdet_x - 0.9189385332046727 * P.p;
    if (grad) { grad->setZero(x.size()); gram_chain(x.data(), grad->data()); gx = x; gxg = *grad; gxf = val; gxpen = gpen; gxbeta = beta; }
    return val;
}
double gxpen = 0; Vec gxbeta; Mat gbeta_x; // penalized sum of squares and coefficients of that evaluation; derivative of the coefficients
