#ifndef TURBOGLMM_FIXED_DESIGN_H
#define TURBOGLMM_FIXED_DESIGN_H
// Design of the fixed effects: a dense matrix, or a matrix of which only the nonzero elements are stored, by rows.
#include "apple_products.h"
#include "parallel.h"
#include <Eigen/Sparse>

namespace fgmm {

struct SparseRows {
    typedef Eigen::Index Index;
    Index n = 0; int p = 0; bool on = false;
    std::vector<Index> ptr; std::vector<int> col; std::vector<double> x;
    // from the columns of a compressed sparse matrix (class dgCMatrix)
    void set(Index n_, int p_, const int* cp, const int* ri, const double* v) {
        n = n_; p = p_; on = true; ptr.assign(n + 1, 0); const Index nz = cp[p]; col.resize(nz); x.resize(nz);
        for (Index k = 0; k < nz; ++k) ++ptr[ri[k] + 1];
        for (Index i = 0; i < n; ++i) ptr[i + 1] += ptr[i];
        std::vector<Index> at(ptr.begin(), ptr.end() - 1);
        for (int c = 0; c < p; ++c) for (int k = cp[c]; k < cp[c + 1]; ++k) { const Index q = at[ri[k]]++; col[q] = c; x[q] = v[k]; }
    }
    double dot(Index i, const double* b) const { double s = 0; for (Index k = ptr[i]; k < ptr[i + 1]; ++k) s += x[k] * b[col[k]]; return s; }
    void add(Index i, double a, double* out) const { for (Index k = ptr[i]; k < ptr[i + 1]; ++k) out[col[k]] += a * x[k]; }
    // Lower triangle of M += X' diag(v) X. The threads work on different rows of X and different ranges of columns of M, so that no copies
    // of M are needed and the result does not depend on the number of threads.
    void crossproduct(const double* v, Eigen::MatrixXd& M, int nthread) const {
        std::vector<double> load(p, 0.0); double all = 0; // operations by column
        for (Index i = 0; i < n; ++i) for (Index k = ptr[i]; k < ptr[i + 1]; ++k) { const double w = double(ptr[i + 1] - k); load[col[k]] += w; all += w; }
        const int nt = all < 2e5 ? 1 : nthread; std::vector<int> cut(1, 0); double s = 0;
        for (int c = 0; c < p; ++c) { s += load[c]; if (s >= all / nt * double(cut.size()) || c == p - 1) cut.push_back(c + 1); }
        parallel_tasks(static_cast<Index>(cut.size()) - 1, nt, [&](Index t, int) {
            const int lo = cut[t], hi = cut[t + 1];
            for (Index i = 0; i < n; ++i) for (Index k = std::lower_bound(col.begin() + ptr[i], col.begin() + ptr[i + 1], lo) - col.begin(); k < ptr[i + 1] && col[k] < hi; ++k) {
                const double a = v[i] * x[k]; double* m = M.data() + Index(col[k]) * p; for (Index r = k; r < ptr[i + 1]; ++r) m[col[r]] += a * x[r]; }
        });
    }
};

} // namespace fgmm
#endif
