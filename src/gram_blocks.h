// The evaluation of gram.h with V'Z0 stored by blocks. Included inside class Engine.
//
// Row blocks of V: o for the other factors, x for [X e]. For level j of factor 0, R_j are the coefficients of the other factors that
// occur with it, and
//   Zh_j = L_o' Zo'Z0_j (rows R_j),  Bo_j = Zh_j L0,  Bx_j = [X e]'Z0_j L0.
// S is the part of T for the other factors, K = S^{-1} T_ox, and E = T_xx - T_xo K, of size p + 1. The solution for the fixed effects and
// gpen follow from E. The inverse of T_1 is S^{-1}, padded with zeros, plus a matrix of low rank, so
//   M + omega v v' = pad(S^{-1}) + U U',
// where U has at most p + 1 columns. The gradient needs S^{-1} only for pairs of coefficients that occur together, through
// C_j = (M + omega v v')[(R_j, x), (R_j, x)] B_j.
std::vector<double> gZh, gBo, gCo; Mat gBx, gCx; std::vector<double> gH;
bool gram_blocks(double s, bool solve, bool inM, double nu, int what) {
    const int p = P.p, px = p + 1; const bool grad = what > 0, all = what != 3; const Mat L0 = P.fac[0].Lambda; const Index nz = rrow.size();
    gZh.resize(nz * K0); gBo.resize(nz * K0); gBx.resize(px, q0); gH.resize(q0 * K0); gW.resize(px, q0);
    std::vector<int> bf, bp; // factor and first row of each block of R_j are found from cfac
    const Vec tot = parallel_sum(m0, chunk0(), 2 + px * px, threads(), [&](Index b, Index e, int, double* acc) {
        Mat A(K0, K0), Li(K0, K0), x(K0, K0); Eigen::Map<Mat> xx(acc + 2, px, px);
        for (Index j = b; j < e; ++j) {
            const Index rj = rptr[j + 1] - rptr[j]; const int* rr = rrow.data() + rptr[j]; const double* z = gzo.data() + rptr[j] * K0; double* zh = gZh.data() + rptr[j] * K0;
            for (int c = 0; c < K0; ++c) for (Index r = 0; r < rj;) {
                const Factor& g = P.fac[cfac[rr[r]]]; const int K = g.K;
                if (K == 1) { zh[r + c * rj] = g.Lambda(0, 0) * z[r + c * rj]; ++r; continue; }
                for (int m = 0; m < K; ++m) { double y = 0; for (int k = m; k < K; ++k) y += g.Lambda(k, m) * z[r + k + c * rj]; zh[r + m + c * rj] = y; }
                r += K;
            }
            Eigen::Map<Mat> H(gH.data() + j * K0 * K0, K0, K0), bo(gBo.data() + rptr[j] * K0, rj, K0), w(B.data() + rptr[j] * K0, rj, K0);
            if (K0 == 1) {
                const double l = L0(0, 0), d = 1 + s * l * l * gzz[j], i = 1 / d, f = l * std::sqrt(i); acc[0] += std::log(d); acc[1] += i; H(0, 0) = i;
                for (Index r = 0; r < rj; ++r) { bo(r, 0) = l * zh[r]; w(r, 0) = f * zh[r]; }
                gBx.col(j) = l * gVZ.col(j); gW.col(j) = f * gVZ.col(j);
            } else {
                x.noalias() = gram_zz(j).lazyProduct(L0); A.noalias() = s * L0.transpose().lazyProduct(x); A.diagonal().array() += 1; acc[0] += gram_small(A, Li);
                H.noalias() = Li.transpose().lazyProduct(Li); acc[1] += H.trace();
                bo.noalias() = Eigen::Map<const Mat>(zh, rj, K0).lazyProduct(L0); w.noalias() = bo.lazyProduct(Li.transpose());
                gBx.middleCols(j * K0, K0).noalias() = gVZ.middleCols(j * K0, K0).lazyProduct(L0); gW.middleCols(j * K0, K0).noalias() = gBx.middleCols(j * K0, K0).lazyProduct(Li.transpose());
            }
            xx.noalias() += gW.middleCols(j * K0, K0).lazyProduct(gW.middleCols(j * K0, K0).transpose());
        }
    });
    gld = tot[0]; if (!std::isfinite(gld)) return false;
    // S and T_ox
    const double s2 = s * s; RMat Tox(q2, px); std::vector<std::vector<double>> work(threads()); if (!sparse) S.resize(q2, q2);
    std::vector<Mat> LL(F); // L_f'(Z_f'Z_f)_l L_f is computed for each level
    parallel_chunks(q2, chunk2(), threads(), [&](Index b, Index e, int th) {
        auto& wk = work[th]; if (sparse && wk.empty()) wk.assign(q2, 0.0);
        for (Index c = b; c < e; ++c) {
            const int f = cfac[c]; const Factor& g = P.fac[f]; const int K = g.K, a = static_cast<int>((c - g.off) % K); const Index l = (c - g.off) / K, o = g.off + l * K;
            double* col = sparse ? wk.data() : S.data() + c * q2; if (!sparse) std::fill(col + c, col + q2, 0.0);
            const double* d = gdiag[f].data() + l * K * K; double* tx = Tox.data() + c * px; for (int k = 0; k < px; ++k) tx[k] = 0;
            for (int m = a; m < K; ++m) { double y = 0; for (int i = m; i < K; ++i) for (int k = a; k < K; ++k) y += g.Lambda(i, m) * d[i + k * K] * g.Lambda(k, a); col[o + m] += s * y; }
            col[c] += 1;
            for (int m = a; m < K; ++m) { const double y = s * g.Lambda(m, a); const double* v = gVo.data() + (o + m) * px; for (int k = 0; k < px; ++k) tx[k] += y * v[k]; }
            for (const auto& r : gpair) if (r.f == f) { const Factor& h = P.fac[r.g]; for (int k = r.ptr[l]; k < r.ptr[l + 1]; ++k) { const double* v = r.x.data() + Index(k) * K * h.K;
                for (int m = 0; m < h.K; ++m) { double y = 0; for (int i = m; i < h.K; ++i) for (int n = a; n < K; ++n) y += h.Lambda(i, m) * v[i + n * h.K] * g.Lambda(n, a); col[h.off + Index(r.row[k]) * h.K + m] += s * y; } } }
            for (Index k = cptr[c]; k < cptr[c + 1]; ++k) {
                const Index j = cj[k], ps = cpos[k], rj = rptr[j + 1] - rptr[j]; const int* rr = rrow.data() + rptr[j];
                for (int m = 0; m < K0; ++m) {
                    const double *w = B.data() + rptr[j] * K0 + m * rj, *wx = gW.data() + (j * K0 + m) * px; const double y = s2 * w[ps]; if (y == 0) continue;
                    for (Index r = ps; r < rj; ++r) col[rr[r]] -= y * w[r];
                    for (int i = 0; i < px; ++i) tx[i] -= y * wx[i];
                }
            }
            if (sparse) for (int k = Spat.outerIndexPtr()[c]; k < Spat.outerIndexPtr()[c + 1]; ++k) { double& v = wk[Spat.innerIndexPtr()[k]]; Spat.valuePtr()[k] = v; v = 0; }
        }
    });
    glu = 0;
    if (sparse) {
        sllt.factorize(Spat); if (sllt.info() != Eigen::Success) return false;
        const SpMat& L = sllt.matrixL().nestedExpression(); for (Index c = 0; c < q2; ++c) glu += 2 * std::log(L.valuePtr()[L.outerIndexPtr()[c]]);
    } else { if (!dense_cholesky(S, threads())) return false; glu = 2 * S.diagonal().array().log().sum(); }
    Mat Kx; if (sparse) Kx = sllt.solve(Mat(Tox)); else { Kx = Tox; S.triangularView<Eigen::Lower>().solveInPlace(Kx); S.triangularView<Eigen::Lower>().transpose().solveInPlace(Kx); }
    Mat Ex = s * gVV - s2 * Eigen::Map<const Mat>(tot.data() + 2, px, px); Ex.noalias() -= Tox.transpose() * Kx; Ex = 0.5 * (Ex + Ex.transpose()).eval();
    Vec w(px); Eigen::LLT<Mat> cl; glc = 0;
    if (solve && p) {
        C = Ex.topLeftCorner(p, p); cl.compute(C); if (cl.info() != Eigen::Success) return false;
        w.head(p) = -cl.solve(Ex.block(0, p, p, 1)); glc = 2 * Mat(cl.matrixL()).diagonal().array().log().sum();
    } else if (p) w.head(p) = gcoef.head(p);
    w[p] = 1; gpen = solve ? Ex(p, p) + (p ? Ex.block(p, 0, 1, p).row(0).dot(w.head(p)) : 0) : w.dot(Ex * w);
    if (!gram_accurate(s)) return false;
    if (solve) beta = gb0 - w.head(p);
    const Vec vo = -(Kx * w);
    if (grad) {
        const double omega = nu > 0 ? nu / gpen : 1; const int nl = (inM && all ? p : 0) + 1;
        RMat Uo(q2, nl), LUo; Mat Ux(px, nl); // M + omega v v' = pad(S^{-1}) + U U'
        if (nl > 1) { const Mat Li = Mat(cl.matrixL()).triangularView<Eigen::Lower>().solve(Mat::Identity(p, p)); Uo.leftCols(p).noalias() = -Kx.leftCols(p) * Li.transpose(); Ux.topLeftCorner(p, p) = Li.transpose(); Ux.block(p, 0, 1, p).setZero(); }
        Uo.col(nl - 1) = std::sqrt(omega) * vo; Ux.col(nl - 1) = std::sqrt(omega) * w;
        if (all) { if (sparse) sparse_inverse(); else dense_inverse(S, Sinv, threads()); }
        gCo.assign(nz * K0, 0.0);
        if (all) parallel_chunks(q2, chunk2(), threads(), [&](Index b, Index e, int th) {
            auto& wk = work[th]; if (sparse && wk.empty()) wk.assign(q2, 0.0);
            for (Index c = b; c < e; ++c) {
                const double* col; if (sparse) { for (SpMat::InnerIterator it(Sinv_sp, c); it; ++it) wk[it.row()] = it.value(); col = wk.data(); } else col = Sinv.data() + c * q2;
                for (Index k = cptr[c]; k < cptr[c + 1]; ++k) {
                    const Index j = cj[k], rj = rptr[j + 1] - rptr[j]; const int* rr = rrow.data() + rptr[j];
                    for (int m = 0; m < K0; ++m) { const double* v = gBo.data() + rptr[j] * K0 + m * rj; double y = 0; for (Index r = 0; r < rj; ++r) y += col[rr[r]] * v[r]; gCo[rptr[j] * K0 + m * rj + cpos[k]] = y; }
                }
                if (sparse) for (SpMat::InnerIterator it(Sinv_sp, c); it; ++it) wk[it.row()] = 0;
            }
        });
        if (what == 2) { // conditional covariances of factor 0, before the part for the fixed effects is added
            H00.resize(q0 * K0); for (Index j = 0; j < m0; ++j) { const Index rj = rptr[j + 1] - rptr[j]; const Eigen::Map<const Mat> H(gH.data() + j * K0 * K0, K0, K0), bo(gBo.data() + rptr[j] * K0, rj, K0), co(gCo.data() + rptr[j] * K0, rj, K0);
                Mat x = bo.transpose() * co; Eigen::Map<Mat>(H00.data() + j * K0 * K0, K0, K0) = H + s2 * H * x * H; }
        }
        Index G2 = 0; std::vector<Index> gat(F, 0); for (int f = 0; f < F; ++f) { gat[f] = G2; G2 += P.fac[f].K * P.fac[f].K; }
        const Vec g1 = parallel_sum(m0, chunk0(), G2 + 2, threads(), [&](Index b, Index e, int, double* acc) {
            Mat a(nl, K0), H(K0, K0), x(K0, K0), hx(K0, K0), ZL(K0, K0), ch, lh(K0, K0); Eigen::Map<Mat> G(acc, K0, K0);
            for (Index j = b; j < e; ++j) {
                const Index rj = rptr[j + 1] - rptr[j]; const int* rr = rrow.data() + rptr[j]; H = Eigen::Map<const Mat>(gH.data() + j * K0 * K0, K0, K0);
                const Eigen::Map<const Mat> bo(gBo.data() + rptr[j] * K0, rj, K0), zh(gZh.data() + rptr[j] * K0, rj, K0), z(gzo.data() + rptr[j] * K0, rj, K0); Eigen::Map<Mat> co(gCo.data() + rptr[j] * K0, rj, K0);
                const auto bx = gBx.middleCols(j * K0, K0); const auto zx = gVZ.middleCols(j * K0, K0);
                a.noalias() = Ux.transpose().lazyProduct(bx); // U'B_j
                for (int c = 0; c < K0; ++c) for (Index r = 0; r < rj; ++r) { const double* un = Uo.data() + Index(rr[r]) * nl; for (int i = 0; i < nl; ++i) a(i, c) += un[i] * bo(r, c); }
                for (int c = 0; c < K0; ++c) for (Index r = 0; r < rj; ++r) { const double* un = Uo.data() + Index(rr[r]) * nl; double y = 0; for (int i = 0; i < nl; ++i) y += un[i] * a(i, c); co(r, c) += y; }
                const Mat cx = Ux.lazyProduct(a);
                x.noalias() = bo.transpose().lazyProduct(co); x.noalias() += bx.transpose().lazyProduct(cx); // B_j'(M + omega v v')B_j
                ZL.noalias() = gram_zz(j).lazyProduct(L0); hx.noalias() = H.lazyProduct(x); lh.noalias() = hx.lazyProduct(H); // H x H
                acc[G2] += hx.trace(); acc[G2 + 1] += lh.trace();
                lh *= s2; if (all) lh += H; G.noalias() += s * ZL.lazyProduct(lh);
                lh.noalias() = zh.transpose().lazyProduct(co); lh.noalias() += zx.transpose().lazyProduct(cx); G.noalias() -= s2 * lh.lazyProduct(H);
                lh.noalias() = L0.lazyProduct(H); // the part for the other factors: Zo'Z0_j L0 H_j C_j'
                for (Index r = 0; r < rj;) {
                    const int f = cfac[rr[r]], K = P.fac[f].K; double* Gf = acc + gat[f];
                    for (int m = 0; m < K; ++m) for (int i = 0; i < K; ++i) { double y = 0; for (int c = 0; c < K0; ++c) for (int d = 0; d < K0; ++d) y += z(r + i, d) * lh(d, c) * co(r + m, c); Gf[i + m * K] -= s2 * y; }
                    r += K;
                }
            }
        });
        gG[0] = Eigen::Map<const Mat>(g1.data(), K0, K0);
        LUo = Uo; gram_left(LUo, false); const RMat VU = gVo.transpose() * Ux; // rows of the other factors of V'V L U, without their own blocks
        double vv = (Ux.transpose() * gVV * Ux).trace() + 2 * LUo.cwiseProduct(VU).sum(); // tr(Q V'V)
        const auto pstar = [&](Index r, Index c) { double y = all ? sinv(r, c) : 0; for (int i = 0; i < nl; ++i) y += Uo(r, i) * Uo(c, i); return y; };
        for (int f = 1; f < F; ++f) {
            const Factor& g = P.fac[f]; const int K = g.K; Mat D = Mat::Zero(K, K), X2 = Mat::Zero(K, K), Pb(K, K);
            for (Index l = 0; l < g.m; ++l) {
                const Index o = g.off + l * K; for (int c = 0; c < K; ++c) for (int r = 0; r < K; ++r) Pb(r, c) = pstar(o + r, o + c);
                const Eigen::Map<const Mat> d(gdiag[f].data() + l * K * K, K, K); if (K == 1) D(0, 0) += d(0, 0) * g.Lambda(0, 0) * Pb(0, 0); else D.noalias() += d * (g.Lambda * Pb);
                X2.noalias() += VU.middleRows(o, K).transpose().transpose().lazyProduct(Uo.middleRows(o, K).transpose());
            }
            gG[f] = Eigen::Map<const Mat>(g1.data() + gat[f], K, K) + s * (D + X2); vv += (g.Lambda.transpose() * D).trace();
        }
        for (const auto& r : gpair) {
            const Factor &g = P.fac[r.f], &h = P.fac[r.g]; Mat Pb(h.K, g.K), D1 = Mat::Zero(g.K, g.K), D2 = Mat::Zero(h.K, h.K);
            for (Index l = 0; l < g.m; ++l) for (int k = r.ptr[l]; k < r.ptr[l + 1]; ++k) {
                const Index oh = h.off + Index(r.row[k]) * h.K, og = g.off + l * g.K; for (int c = 0; c < g.K; ++c) for (int i = 0; i < h.K; ++i) Pb(i, c) = pstar(oh + i, og + c);
                const Eigen::Map<const Mat> v(r.x.data() + Index(k) * g.K * h.K, h.K, g.K); // Z_h'Z_g
                D1.noalias() += v.transpose() * (h.Lambda * Pb); D2.noalias() += v * (g.Lambda * Pb.transpose());
            }
            gG[r.f] += s * D1; gG[r.g] += s * D2; vv += 2 * (g.Lambda.transpose() * D1).trace();
        }
        gds = vv - s * g1[G2] - s * g1[G2 + 1] + (all ? (double(q0) - tot[1]) / s : 0);
        if (!solve && p) gcoef.head(p) = -(Ex.topRows(p) * w);
    }
    if (what == 2) {
        const auto below = [&](const Mat& o, const Mat& x) { Mat out(q0, o.cols()); // the part for factor 0
            for (Index j = 0; j < m0; ++j) { const Index rj = rptr[j + 1] - rptr[j]; const Eigen::Map<const Mat> bo(gBo.data() + rptr[j] * K0, rj, K0); Mat y = gBx.middleCols(j * K0, K0).transpose() * x;
                for (Index r = 0; r < rj; ++r) y.noalias() += bo.row(r).transpose() * o.row(rrow[rptr[j] + r]);
                out.middleRows(j * K0, K0).noalias() = s * Eigen::Map<const Mat>(gH.data() + j * K0 * K0, K0, K0) * y;
            }
            return out; };
        u.head(q0) = below(vo, w); u.tail(q2) = -vo;
        if (solve && p) { Mat I = Mat::Zero(px, p); I.topRows(p).setIdentity(); KX.resize(q, p); KX.topRows(q0) = below(Mat(-Kx.leftCols(p)), I); KX.bottomRows(q2) = Kx.leftCols(p); Cllt = cl; }
    }
    return true;
}
