// Matrices for the small-sample inference of Kenward and Roger; see R/kenward_roger.R.
//
// The covariance matrix V of the response is block diagonal over the connected components of the
// grouping factors. With U = V^{-1} X and the derivatives V_d along the directions d, this file computes
//   A = X' V^{-1} X,   M_d = U' V_d U,   Q_de = (V_d U)' V^{-1} (V_e U),   T_de = tr(V^{-1} V_d V^{-1} V_e).
//
// V is a sum of components, and a direction is a linear combination of values of one or more components.
//
// If a block has more rows than random effects and fixed effects, and the residuals are independent with
// one variance phi, the rows of (Z, X) are replaced by those of a square root F of the cross product
// (Z, X)'(Z, X). All quantities depend on Z and X only through this matrix, except that the n - nrow(F)
// directions orthogonal to the columns of (Z, X), where V = phi I, add to T.
#include "apple_products.h"
#include <algorithm>
#include <numeric>
#include <unordered_map>
#include "kernels.h"
#include "parallel.h"
double installed_memory(); // memory.cpp
using namespace fgmm;
using Rcpp::List; using Rcpp::Named; using Rcpp::as;
typedef Eigen::MatrixXd Mat; typedef Eigen::VectorXd Vec;

namespace {
enum Kind { DESIGN = 0, PROCESS, KNOWN, RESIDUAL };
enum Cor { NONE = -1, C_AR1 = 0, C_CS, C_TOEP, C_US, C_KERNEL };

struct Component {
    int kind, cor = NONE, kern = 0;
    std::vector<int> lev;  // level of each row; empty for independent residuals; for KNOWN, the row of K
    Mat Z, pos, K; Vec wt;
};
struct Value { // value of a component, multiplied by coef
    int comp; double coef = 1, v = 1; Mat S, par; Vec sd;
};

double correlation(const Component& c, const Mat& par, int a, int b) {
    if (a == b) return 1;
    switch (c.cor) {
    case C_CS: return par(0, 0);
    case C_AR1: return std::pow(par(0, 0), std::round(std::fabs(c.pos(a, 0) - c.pos(b, 0))));
    case C_TOEP: return par(static_cast<int>(std::round(std::fabs(c.pos(a, 0) - c.pos(b, 0)))), 0);
    case C_US: return par(static_cast<int>(c.pos(a, 0)), static_cast<int>(c.pos(b, 0)));
    case C_KERNEL: return kernel(c.kern, (c.pos.row(a) - c.pos.row(b)).norm() / par(0, 0));
    }
    return 0;
}
double residual_sd(const Component& c, const Value& x, int r) { return x.sd.size() ? x.sd[r] : std::sqrt(x.v / c.wt[r]); }

// Adds coef times the value of a component for the given rows.
void add_value(const Component& c, const Value& x, const std::vector<int>& rows, Mat& V) {
    const int n = static_cast<int>(rows.size());
    if (c.kind == RESIDUAL && c.cor == NONE) { for (int a = 0; a < n; ++a) { const double s = residual_sd(c, x, rows[a]); V(a, a) += x.coef * s * s; } return; }
    Mat ZS; Vec sd;
    if (c.kind == DESIGN) { ZS.resize(c.Z.cols(), n); for (int a = 0; a < n; ++a) ZS.col(a).noalias() = x.S * c.Z.row(rows[a]).transpose(); }
    if (c.kind == RESIDUAL) { sd.resize(n); for (int a = 0; a < n; ++a) sd[a] = residual_sd(c, x, rows[a]); }
    for (int b = 0; b < n; ++b) for (int a = b; a < n; ++a) {
        const int i = rows[a], j = rows[b]; double v;
        if (c.kind == KNOWN) v = x.v * c.K(c.lev[i], c.lev[j]);
        else if (c.lev[i] != c.lev[j]) continue;
        else if (c.kind == DESIGN) v = c.Z.row(i).dot(ZS.col(b));
        else if (c.kind == PROCESS) v = x.v * correlation(c, x.par, i, j);
        else v = sd[a] * sd[b] * correlation(c, x.par, i, j);
        V(a, b) += x.coef * v; if (a != b) V(b, a) += x.coef * v;
    }
}

struct Sums { Mat A; std::vector<Mat> M, Q; Mat T; bool ok = true; };

int root(std::vector<int>& p, int i) { while (p[i] != i) { p[i] = p[p[i]]; i = p[i]; } return i; }

Value read_value(const List& l) {
    Value x; x.comp = as<int>(l["comp"]);
    if (l.containsElementNamed("coef")) x.coef = as<double>(l["coef"]);
    if (l.containsElementNamed("v")) x.v = as<double>(l["v"]);
    if (l.containsElementNamed("S")) x.S = as<Mat>(l["S"]);
    if (l.containsElementNamed("par")) x.par = as<Mat>(l["par"]);
    if (l.containsElementNamed("sd")) x.sd = as<Vec>(l["sd"]);
    return x;
}
} // namespace

// [[Rcpp::export]]
List kr_matrices_cpp(List components, List base, List directions, Mat X, int max_size, int nthread, bool reduce = true) {
    const int n = static_cast<int>(X.rows()), p = static_cast<int>(X.cols()), q = directions.size();
    std::vector<Component> C; std::vector<Value> V0; std::vector<std::vector<Value>> D(q);
    for (int k = 0; k < components.size(); ++k) {
        const List l = components[k]; Component c; c.kind = as<int>(l["kind"]);
        if (l.containsElementNamed("cor")) c.cor = as<int>(l["cor"]);
        if (l.containsElementNamed("kern")) c.kern = as<int>(l["kern"]);
        if (l.containsElementNamed("lev")) c.lev = as<std::vector<int>>(l["lev"]);
        if (l.containsElementNamed("Z")) c.Z = as<Mat>(l["Z"]);
        if (l.containsElementNamed("pos")) c.pos = as<Mat>(l["pos"]);
        if (l.containsElementNamed("K")) c.K = as<Mat>(l["K"]);
        if (l.containsElementNamed("wt")) c.wt = as<Vec>(l["wt"]);
        C.push_back(c);
    }
    for (int k = 0; k < base.size(); ++k) V0.push_back(read_value(base[k]));
    for (int d = 0; d < q; ++d) { const List l = directions[d]; for (int k = 0; k < l.size(); ++k) D[d].push_back(read_value(l[k])); }

    // blocks
    std::vector<int> par(n); std::iota(par.begin(), par.end(), 0);
    for (const auto& c : C) {
        if (c.lev.empty()) continue;
        std::vector<int> first(1 + *std::max_element(c.lev.begin(), c.lev.end()), -1); int any = -1;
        for (int i = 0; i < n; ++i) { int& f = c.kind == KNOWN ? any : first[c.lev[i]]; if (f < 0) f = i; else par[root(par, i)] = root(par, f); }
    }
    std::vector<std::vector<int>> blocks; { std::vector<int> id(n, -1); for (int i = 0; i < n; ++i) { const int r = root(par, i); if (id[r] < 0) { id[r] = static_cast<int>(blocks.size()); blocks.emplace_back(); } blocks[id[r]].push_back(i); } }
    for (const auto& c : C) reduce = reduce && (c.kind == DESIGN || (c.kind == RESIDUAL && c.cor == NONE));
    for (const auto& x : V0) reduce = reduce && !x.sd.size();
    for (const auto& d : D) for (const auto& x : d) reduce = reduce && !x.sd.size();
    // columns of the random effects of each block
    const int nb = static_cast<int>(blocks.size()); std::vector<int> cols(nb, 0), size(nb);
    if (reduce) for (const auto& c : C) if (c.kind == DESIGN) {
        std::vector<int> seen(1 + *std::max_element(c.lev.begin(), c.lev.end()), -1);
        for (int b = 0; b < nb; ++b) for (int i : blocks[b]) if (seen[c.lev[i]] != b) { seen[c.lev[i]] = b; cols[b] += static_cast<int>(c.Z.cols()); }
    }
    int largest = 0; double work = 0;
    for (int b = 0; b < nb; ++b) {
        const int m = static_cast<int>(blocks[b].size()); const bool r = reduce && m > 20 && cols[b] + p < 0.8 * m; if (!r) cols[b] = -1;
        size[b] = r ? cols[b] + p : m; largest = std::max(largest, size[b]); work += std::pow(double(size[b]), 3) * (q + 1);
    }
    const double memory = installed_memory(), need = 8.0 * largest * double(largest) * (2 * q + 3);
    if (largest > max_size || (memory > 0 && need > 0.5 * memory)) return List::create(Named("size") = largest);

    auto zero = [&](Sums& s) { s.A = Mat::Zero(p, p); s.M.assign(q, Mat::Zero(p, p)); s.Q.assign(q * (q + 1) / 2, Mat::Zero(p, p)); s.T = Mat::Zero(q, q); };
    auto one_block = [&](int b, Sums& s, int threads) {
        const std::vector<int>& rows = blocks[b]; const int m = size[b]; Mat V = Mat::Zero(m, m), Xb(m, p); std::vector<Mat> Vd(q);
        if (cols[b] < 0) {
            for (int a = 0; a < m; ++a) Xb.row(a) = X.row(rows[a]);
            for (const auto& x : V0) add_value(C[x.comp], x, rows, V);
            parallel_tasks(q, threads, [&](Index d, int) { Vd[d] = Mat::Zero(m, m); for (const auto& x : D[d]) add_value(C[x.comp], x, rows, Vd[d]); });
        } else {
            // cross product of the columns, by the nonzero elements of each row
            const int nc = static_cast<int>(C.size()), zc = cols[b]; std::vector<int> at(nc, 0), levels(nc, 0); std::vector<std::vector<int>> loc(nc); int off = 0; const Component* res = nullptr;
            for (int k = 0; k < nc; ++k) { if (C[k].kind == RESIDUAL) { res = &C[k]; continue; }
                loc[k].resize(rows.size()); std::unordered_map<int, int> id; at[k] = off;
                for (size_t a = 0; a < rows.size(); ++a) loc[k][a] = id.emplace(C[k].lev[rows[a]], static_cast<int>(id.size())).first->second;
                levels[k] = static_cast<int>(id.size()); off += levels[k] * static_cast<int>(C[k].Z.cols()); }
            Mat G = Mat::Zero(m, m); std::vector<int> col; std::vector<double> val;
            for (size_t a = 0; a < rows.size(); ++a) {
                col.clear(); val.clear(); const int i = rows[a]; const double w = res->wt[i];
                for (int k = 0; k < nc; ++k) if (C[k].kind == DESIGN) for (int j = 0; j < C[k].Z.cols(); ++j) { col.push_back(at[k] + loc[k][a] * static_cast<int>(C[k].Z.cols()) + j); val.push_back(C[k].Z(i, j)); }
                for (int j = 0; j < p; ++j) { col.push_back(zc + j); val.push_back(X(i, j)); }
                for (size_t u = 0; u < col.size(); ++u) for (size_t v = 0; v < col.size(); ++v) if (col[v] >= col[u]) G(col[v], col[u]) += w * val[u] * val[v];
            }
            Eigen::LDLT<Mat> f(G); const Vec dd = f.vectorD().cwiseMax(0).cwiseSqrt();
            const Mat Pt = f.transpositionsP() * Mat::Identity(m, m), Lt = f.matrixU(); const Mat F = dd.asDiagonal() * (Lt * Pt); // G = P'L D L'P = F'F
            Xb = F.rightCols(p);
            auto add = [&](const Value& x, Mat& out) {
                const Component& c = C[x.comp]; if (c.kind == RESIDUAL) { out.diagonal().array() += x.coef * x.v; return; }
                const int k = static_cast<int>(c.Z.cols()), a0 = at[x.comp]; Mat FS(m, levels[x.comp] * k);
                for (int l = 0; l < levels[x.comp]; ++l) FS.middleCols(l * k, k).noalias() = F.middleCols(a0 + l * k, k) * x.S;
                out.noalias() += x.coef * FS * F.middleCols(a0, levels[x.comp] * k).transpose();
            };
            for (const auto& x : V0) add(x, V);
            parallel_tasks(q, threads, [&](Index d, int) { Vd[d] = Mat::Zero(m, m); for (const auto& x : D[d]) add(x, Vd[d]); });
            // the directions orthogonal to the columns of the design
            const double rest = double(rows.size()) - m; double phi = 0; Vec g = Vec::Zero(q);
            for (const auto& x : V0) if (C[x.comp].kind == RESIDUAL) phi += x.coef * x.v;
            for (int d = 0; d < q; ++d) for (const auto& x : D[d]) if (C[x.comp].kind == RESIDUAL) g[d] += x.coef * x.v;
            s.T += rest / (phi * phi) * g * g.transpose();
        }
        const Eigen::LLT<Mat> llt(V); if (llt.info() != Eigen::Success) { s.ok = false; return; }
        const Mat U = llt.solve(Xb); s.A.noalias() += Xb.transpose() * U; std::vector<Mat> VU(q), LVU(q), R(q);
        parallel_tasks(q, threads, [&](Index d, int) { VU[d].noalias() = Vd[d] * U; LVU[d] = llt.matrixL().solve(VU[d]); R[d] = llt.solve(Vd[d]); });
        for (int d = 0, k = 0; d < q; ++d) { s.M[d].noalias() += U.transpose() * VU[d]; for (int e = 0; e <= d; ++e, ++k) s.Q[k].noalias() += LVU[d].transpose() * LVU[e]; }
        Mat T = Mat::Zero(q, q); parallel_tasks(q, threads, [&](Index d, int) { const Mat Rt = R[d].transpose(); for (int e = 0; e <= d; ++e) T(d, e) = Rt.cwiseProduct(R[e]).sum(); });
        s.T += T; for (int d = 0; d < q; ++d) for (int e = 0; e < d; ++e) s.T(e, d) += T(d, e);
    };
    // large blocks one after the other, each with all threads; the others in at most 64 groups, whose sums are added in order
    Sums total; zero(total); std::vector<int> small; const int wide = 400;
    for (int b = 0; b < nb; ++b) if (size[b] > wide) { one_block(b, total, nthread); Rcpp::checkUserInterrupt(); } else small.push_back(b);
    const Index ns = small.size(), step = std::max<Index>(1, (ns + 63) / 64), ng = ns ? (ns + step - 1) / step : 0; std::vector<Sums> part(ng);
    parallel_tasks(ng, work < 1e6 ? 1 : nthread, [&](Index g, int) { zero(part[g]); for (Index k = g * step; k < std::min(ns, (g + 1) * step); ++k) one_block(small[k], part[g], 1); });
    for (const auto& s : part) { total.ok = total.ok && s.ok; total.A += s.A; total.T += s.T; for (int d = 0; d < q; ++d) total.M[d] += s.M[d]; for (size_t k = 0; k < total.Q.size(); ++k) total.Q[k] += s.Q[k]; }
    return List::create(Named("size") = largest, Named("ok") = total.ok, Named("A") = total.A, Named("M") = Rcpp::wrap(total.M), Named("Q") = Rcpp::wrap(total.Q), Named("T") = total.T);
}
