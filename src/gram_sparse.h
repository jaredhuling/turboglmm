// The crossproducts and the evaluation of gram.h for a sparse design of the fixed effects. Included inside class Engine.
//
// With one grouping factor, only the rows of B_j = [X e]'Z0_j are stored for the columns of X that occur in level j. Let H_j = A_j^{-1},
// V_j = B_j L0 H_j, and let Q = M + omega v v' as in gram.h, where M = C^{-1} and C is the block of T for X. Because there are no other factors,
// T = s V'V - s^2 sum_j B_j L0 V_j', so that tr(M dT/ds) and v'(dT/ds)v follow from tr(M C) = p and v'T v = gpen. All other
// derivatives need Q only through the K0 x K0 matrices N_j = B_j'Q B_j:
//   d/dL0: sum_j s Z0_j'Z0_j L0 (H_j + s^2 X_j) - s^2 N_j L0 H_j,   X_j = V_j'Q V_j = H_j L0'N_j L0 H_j.
// With several factors, all crossproducts are stored in full.
bool gsparse = false; std::vector<Index> gsp; std::vector<int> gsc; std::vector<double> gsb, gsw; // columns that occur in each level, and e; B_j and B_j L0 Li_j'
bool gram_build_sparse(Index n, const std::vector<GramFactor>& fac, const SparseRows& X, const Eigen::Ref<const Vec>& y, const Eigen::Ref<const Vec>& wt, const Eigen::Ref<const Vec>& offset) {
    const int nf = static_cast<int>(fac.size()), p = X.p; if (!nf || n < 2) return false;
    F = nf; m0 = fac[0].m; K0 = fac[0].K; q0 = Index(m0) * K0; q2 = 0; std::vector<Index> at(nf, 0);
    for (int f = 1; f < nf; ++f) { at[f] = P.fac[f].off = q2; q2 += Index(fac[f].m) * fac[f].K; }
    const Index t = q2 + p + 1; if (K0 > kBig || (nf > 1 && double(t) * double(std::max(q0, t)) > 2e8)) return false;
    bool unit = true; for (Index i = 0; i < n; ++i) { if (!(wt[i] > 0) || !std::isfinite(wt[i])) return false; unit = unit && wt[i] == 1; }
    gt = t; gn = n; gblocks = false; gsparse = nf == 1; Vec e = y - offset, wv = wt, Xy = Vec::Zero(p); Mat XX = Mat::Zero(p, p);
    X.crossproduct(wv.data(), XX, threads()); for (Index i = 0; i < n; ++i) X.add(i, wt[i] * e[i], Xy.data());
    { Mat R = XX; if (p && !dense_cholesky(R, threads())) return false; gb0 = Xy; if (p) { R.triangularView<Eigen::Lower>().solveInPlace(gb0); R.triangularView<Eigen::Lower>().transpose().solveInPlace(gb0); } }
    Xy.setZero(); for (Index i = 0; i < n; ++i) { e[i] -= X.dot(i, gb0.data()); X.add(i, wt[i] * e[i], Xy.data()); }
    gll = 0; if (!unit) for (Index i = 0; i < n; ++i) gll += std::log(wt[i]);
    gVV.setZero(t, t); gVV.block(q2, q2, p, p) = XX; gVV.block(q2 + p, q2, 1, p) = Xy.transpose(); for (Index i = 0; i < n; ++i) gVV(t - 1, t - 1) += wt[i] * e[i] * e[i];
    gzz.assign(q0 * K0, 0.0);
    for (Index i = 0; i < n; ++i) { double* zz = gzz.data() + Index(fac[0].lev[i]) * K0 * K0; for (int c = 0; c < K0; ++c) for (int r = 0; r < K0; ++r) zz[r + c * K0] += wt[i] * fac[0].Z[i + n * c] * fac[0].Z[i + n * r]; }
    if (gsparse) {
        std::vector<Index> start(m0 + 1, 0); for (Index i = 0; i < n; ++i) ++start[fac[0].lev[i] + 1]; for (int j = 0; j < m0; ++j) start[j + 1] += start[j];
        std::vector<int> row(n), pos(p + 1, -1), cols; { std::vector<Index> next(start.begin(), start.end() - 1); for (Index i = 0; i < n; ++i) row[next[fac[0].lev[i]]++] = static_cast<int>(i); }
        gsp.assign(1, 0); gsc.clear(); gsb.clear();
        for (int j = 0; j < m0; ++j) {
            cols.clear(); for (Index r = start[j]; r < start[j + 1]; ++r) for (Index k = X.ptr[row[r]]; k < X.ptr[row[r] + 1]; ++k) if (pos[X.col[k]] < 0) { pos[X.col[k]] = 0; cols.push_back(X.col[k]); }
            std::sort(cols.begin(), cols.end()); cols.push_back(p); const Index d = cols.size(), base = gsb.size(); for (Index k = 0; k < d; ++k) pos[cols[k]] = static_cast<int>(k);
            gsb.resize(base + d * K0, 0.0); gsc.insert(gsc.end(), cols.begin(), cols.end()); gsp.push_back(gsc.size());
            for (Index r = start[j]; r < start[j + 1]; ++r) { const int i = row[r]; for (int c = 0; c < K0; ++c) { const double z = wt[i] * fac[0].Z[i + n * c]; double* b = gsb.data() + base + c * d; for (Index k = X.ptr[i]; k < X.ptr[i + 1]; ++k) b[pos[X.col[k]]] += z * X.x[k]; b[d - 1] += z * e[i]; } }
            for (int c : cols) pos[c] = -1;
        }
        gsw.resize(gsb.size());
    } else {
        gVZ.setZero(t, q0); const Index o = q2;
        for (Index i = 0; i < n; ++i) for (int f = 0; f < nf; ++f) for (int c = 0; c < fac[f].K; ++c) {
            const double z = wt[i] * fac[f].Z[i + n * c]; if (z == 0) continue;
            double* col = f ? gVV.data() + (at[f] + Index(fac[f].lev[i]) * fac[f].K + c) * t : gVZ.data() + (Index(fac[0].lev[i]) * K0 + c) * t;
            for (int g = std::max(f, 1); g < nf; ++g) for (int r = 0; r < fac[g].K; ++r) col[at[g] + Index(fac[g].lev[i]) * fac[g].K + r] += z * fac[g].Z[i + n * r];
            X.add(i, z, col + o); col[t - 1] += z * e[i];
        }
    }
    gVV.triangularView<Eigen::StrictlyUpper>() = gVV.transpose();
    q = q0 + q2; u = Vec::Zero(q); beta = Vec::Zero(p); for (auto& f : P.fac) f.Lambda = Mat::Zero(f.Kz, f.K);
    P.n = 0; P.constant = 0.5 * gll - 0.9189385332046727 * double(gn); gG.resize(F); gram = true;
    return true;
}
bool gram_sparse(double s, bool solve, bool inM, double nu, int what) {
    const int p = P.p; const bool grad = what > 0, all = what != 3; const Mat L0 = P.fac[0].Lambda; gH.resize(q0 * K0);
    const Vec tot = parallel_sum(m0, 256, 2, threads(), [&](Index b, Index e, int, double* acc) {
        Mat A(K0, K0), Li(K0, K0);
        for (Index j = b; j < e; ++j) {
            A.noalias() = s * L0.transpose() * gram_zz(j) * L0; A.diagonal().array() += 1; acc[0] += gram_small(A, Li); Eigen::Map<Mat> H(gH.data() + j * K0 * K0, K0, K0); H.noalias() = Li.transpose() * Li; acc[1] += H.trace();
            const Index d = gsp[j + 1] - gsp[j]; Eigen::Map<Mat>(gsw.data() + gsp[j] * K0, d, K0).noalias() = Eigen::Map<const Mat>(gsb.data() + gsp[j] * K0, d, K0) * (L0 * Li.transpose());
        }
    });
    if (!std::isfinite(tot[0])) return false;
    gN = s * gVV; double work = 0; for (Index j = 0; j < m0; ++j) work += double(gsp[j + 1] - gsp[j]) * (gsp[j + 1] - gsp[j]) * K0; // the lower triangle of T
    const int nt = work < 2e5 ? 1 : threads();
    parallel_chunks(p + 1, nt == 1 ? p + 1 : std::max<Index>(1, p / (8 * nt)), nt, [&](Index lo, Index hi, int) {
        for (Index j = 0; j < m0; ++j) {
            const int *c = gsc.data() + gsp[j], *end = gsc.data() + gsp[j + 1]; const Index d = end - c;
            for (Index a = std::lower_bound(c, end, int(lo)) - c; a < d && c[a] < hi; ++a) { double* col = gN.data() + Index(c[a]) * (p + 1); for (int k = 0; k < K0; ++k) { const double* w = gsw.data() + gsp[j] * K0 + k * d; const double y = s * s * w[a]; for (Index r = a; r < d; ++r) col[c[r]] -= y * w[r]; } }
        }
    });
    gld = tot[0]; glu = glc = 0; gv.resize(p + 1); Mat R; const auto T = gN.selfadjointView<Eigen::Lower>();
    if (solve) {
        Vec b = gN.block(p, 0, 1, p).transpose(); if (p) { R = gN.topLeftCorner(p, p); if (!dense_cholesky(R, threads())) return false; R.triangularView<Eigen::Lower>().solveInPlace(b); }
        gpen = gN(p, p) - b.squaredNorm(); if (p) R.triangularView<Eigen::Lower>().transpose().solveInPlace(b); gv.head(p) = -b; gv[p] = 1; for (int k = 0; k < p; ++k) glc += 2 * std::log(R(k, k));
        beta = gb0 + b;
    } else { gv = gcoef; gpen = gv.dot(T * gv); }
    if (!gram_accurate(s)) return false;
    if (grad) {
        const double omega = nu > 0 ? nu / gpen : 1; const bool inverse = p && solve && ((inM && all) || what == 2);
        std::vector<double> NM(inverse ? q0 * K0 : 0, 0.0); // B_j'M B_j
        if (inverse) {
            if (q0 < p / 2) { // from Lc^{-1} B
                Mat Bd = Mat::Zero(p, q0); for (Index j = 0; j < m0; ++j) { const Index d = gsp[j + 1] - gsp[j]; for (int k = 0; k < K0; ++k) for (Index r = 0; r + 1 < d; ++r) Bd(gsc[gsp[j] + r], j * K0 + k) = gsb[gsp[j] * K0 + k * d + r]; }
                parallel_chunks(m0, std::max<Index>(1, 64 / K0), threads(), [&](Index b, Index e, int) { auto x = Bd.middleCols(b * K0, (e - b) * K0); R.triangularView<Eigen::Lower>().solveInPlace(x);
                    for (Index j = b; j < e; ++j) Eigen::Map<Mat>(NM.data() + j * K0 * K0, K0, K0).noalias() = Bd.middleCols(j * K0, K0).transpose() * Bd.middleCols(j * K0, K0); });
            } else {
                Mat M; dense_inverse(R, M, threads());
                parallel_chunks(m0, chunk0(), threads(), [&](Index b, Index e, int) { Mat y; for (Index j = b; j < e; ++j) {
                    const Index d = gsp[j + 1] - gsp[j] - 1; const int* c = gsc.data() + gsp[j]; const Eigen::Map<const Mat> Bj(gsb.data() + gsp[j] * K0, d + 1, K0); y.setZero(d, K0);
                    for (Index a = 0; a < d; ++a) { const double* m = M.data() + Index(c[a]) * p; for (int k = 0; k < K0; ++k) { const double x = Bj(a, k); double* o = y.data() + k * d; for (Index r = 0; r < d; ++r) o[r] += x * m[c[r]]; } }
                    Eigen::Map<Mat>(NM.data() + j * K0 * K0, K0, K0).noalias() = Bj.topRows(d).transpose() * y; } });
            }
        }
        if (what == 2) H00.resize(q0 * K0);
        const Vec g1 = parallel_sum(m0, 256, K0 * K0 + 1, threads(), [&](Index b, Index e, int, double* acc) {
            Mat N(K0, K0), LH(K0, K0), x(K0, K0); Vec bv(K0); Eigen::Map<Mat> G(acc, K0, K0);
            for (Index j = b; j < e; ++j) {
                const Index d = gsp[j + 1] - gsp[j]; const int* c = gsc.data() + gsp[j]; const Eigen::Map<const Mat> Bj(gsb.data() + gsp[j] * K0, d, K0), H(gH.data() + j * K0 * K0, K0, K0);
                bv.setZero(); for (int k = 0; k < K0; ++k) for (Index r = 0; r < d; ++r) bv[k] += Bj(r, k) * gv[c[r]];
                N.noalias() = omega * bv * bv.transpose(); if (inverse && inM && all) N += Eigen::Map<const Mat>(NM.data() + j * K0 * K0, K0, K0);
                LH.noalias() = L0 * H; x.noalias() = LH.transpose() * N * LH; acc[K0 * K0] += x.trace(); x *= s * s; if (all) x += H;
                G.noalias() += s * gram_zz(j) * L0 * x; G.noalias() -= s * s * N * LH;
                if (what == 2) { u.segment(j * K0, K0).noalias() = s * LH.transpose() * bv; Eigen::Map<Mat> h(H00.data() + j * K0 * K0, K0, K0); h = H; if (inverse) h.noalias() += s * s * LH.transpose() * Eigen::Map<const Mat>(NM.data() + j * K0 * K0, K0, K0) * LH; }
            }
        });
        gG[0] = Eigen::Map<const Mat>(g1.data(), K0, K0);
        gds = (omega * gpen + (inverse && inM && all ? p : 0)) / s + (all ? (double(q0) - tot[1]) / s : 0) - s * g1[K0 * K0];
        if (!solve && p) gcoef.head(p) = -(T * gv).head(p);
        if (what == 2) { sparse = iterative = false; KX.resize(0, p); if (solve && p) { C = gN.topLeftCorner(p, p); C.triangularView<Eigen::StrictlyUpper>() = C.transpose(); Cllt.compute(C); } } // H00 includes the part for the fixed effects
    }
    return true;
}
