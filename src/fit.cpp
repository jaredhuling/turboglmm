// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <cstdio>
#include <memory>
#include "engine.h"
#include "optimizer.h"
double installed_memory(); // memory.cpp
using namespace fgmm;
using Rcpp::List; using Rcpp::Named; using Rcpp::as;

// [[Rcpp::export]]
int set_threads_cpp(int n) { // the first call, when the package is loaded, records the process
    const int prev = effective_threads();
#ifdef _OPENMP
    if (thread_setting_process() == current_process()) thread_setting() = n < 1 ? 1 : n;
#else
    (void) n; thread_setting() = 1;
#endif
    return prev;
}
// [[Rcpp::export]]
void one_thread_cpp() { always_one_thread(); }
// [[Rcpp::export]]
Rcpp::IntegerVector openmp_info_cpp() {
#ifdef _OPENMP
    return Rcpp::IntegerVector::create(1, omp_get_num_procs(), omp_get_thread_limit(), effective_threads());
#else
    return Rcpp::IntegerVector::create(0, 1, 1, 1);
#endif
}

// Memory allowed for the largest matrices, in GB: 70% of what is installed, unless set by the user.
static double allowed_memory() {
    const SEXP o = Rf_GetOption1(Rf_install("turboglmm.memory_gb"));
    if (Rf_isNumeric(o) && Rf_length(o) == 1 && Rf_asReal(o) > 0) return Rf_asReal(o);
    const double b = installed_memory();
    return b > 0 ? 0.7 * b / 1e9 : 16;
}

static FamilySpec read_family(const List& f) {
    FamilySpec s;
    s.fam = as<int>(f["code"]); s.link = as<int>(f["link_code"]);
    s.disp = as<bool>(f["disp"]); s.shape = as<bool>(f["shape"]); s.zi = as<bool>(f["zi"]);
    s.ncat = as<int>(f["ncat"]); if (f.containsElementNamed("bounds")) s.bounds = as<int>(f["bounds"]);
    return s;
}

// Builds the model object. Rows must already be sorted by the first factor. With
// `compress`, a Gaussian model is reduced to an equivalent one with fewer rows;
// the state of such an object has no row-level results.
// [[Rcpp::export]]
SEXP engine_new_cpp(List data, bool compress = false) {
    std::unique_ptr<Engine> E(new Engine());
    Problem& P = E->P;
    P.y = as<Vec>(data["y"]); P.size = as<Vec>(data["size"]); P.wt = as<Vec>(data["wt"]); P.offset = as<Vec>(data["offset"]);
    P.X = as<Mat>(data["X"]);
    P.n = P.nobs = P.y.size(); P.p = static_cast<int>(P.X.cols());
    P.logdet_x = as<double>(data["logdet_x"]);
    P.fs = read_family(data["family"]); P.max_gb = allowed_memory();
    if (data.containsElementNamed("solver")) P.solver = as<int>(data["solver"]);
    P.Ad = as<Mat>(data["Xdisp"]); P.Az = as<Mat>(data["Xzi"]);
    P.beta_prec = as<double>(data["beta_prec"]); P.beta_pen = as<Vec>(data["beta_pen"]);
    P.cov_shape = as<double>(data["cov_shape"]);
    if (data.containsElementNamed("soft")) P.soft = as<double>(data["soft"]);
    if (data.containsElementNamed("cw")) { P.cw = as<Vec>(data["cw"]); P.fs.pseudo = true; }
    if (data.containsElementNamed("omega")) { P.omega = as<Vec>(data["omega"]); P.fs.pseudo = true; }
    List fac = data["factors"]; std::vector<std::vector<int>> part;
    if (data.containsElementNamed("parts")) P.parts = as<std::vector<int>>(data["parts"]);
    for (int f = 0; f < fac.size(); ++f) {
        List g = fac[f]; Factor h;
        h.m = as<int>(g["m"]); h.Z = as<Mat>(g["Z"]); h.Kz = h.Kzc = static_cast<int>(h.Z.cols()); h.K = g.containsElementNamed("K") ? as<int>(g["K"]) : h.Kz;
        h.lev = as<std::vector<int>>(g["lev"]);
        if (P.parts.size()) part.push_back(as<std::vector<int>>(g["part"]));
        h.Kc = h.K; P.fac.push_back(std::move(h));
    }
    List terms = data["terms"];
    // the first column of a position term marks the rows that contain its predictor
    for (int t = 0; t < terms.size(); ++t) { List g = terms[t]; if (as<int>(g["type"]) == POSITION) { Factor& h = P.fac[as<int>(g["factor"])]; const int zc = as<int>(g["zcol"]); h.Kc = std::min(h.Kc, as<int>(g["col"])); h.Kzc = std::min(h.Kzc, zc); h.Z.col(zc).setOnes(); } }
    if (P.parts.size()) expand_rows(P, part);
    for (int t = 0; t < terms.size(); ++t) {
        List g = terms[t]; CovTerm c;
        c.type = as<int>(g["type"]); c.k = as<int>(g["k"]); c.factor = as<int>(g["factor"]); c.col = as<int>(g["col"]); c.zcol = as<int>(g["zcol"]);
        c.extra = as<Mat>(g["extra"]); c.start = P.ntheta; P.ntheta += c.npar();
        P.terms.push_back(c);
        if (c.type == POSITION) {
            Engine::PosTerm q; q.kern = as<int>(g["kernel"]); q.ar = q.kern < 0; q.factor = c.factor; q.col = c.col; q.zcol = c.zcol; q.k = c.k; q.start = c.start; P.positions = true;
            const Vec limits = as<Vec>(g["limits"]); q.lo = limits[0]; q.hi = limits[1];
            List sets = g["sets"]; for (int h = 0; h < sets.size(); ++h) q.xy.push_back(as<Mat>(sets[h]));
            q.pat = as<std::vector<int>>(g["pattern"]); const std::vector<int> pos = as<std::vector<int>>(g["pos"]); Factor& h = P.fac[c.factor];
            q.pos.resize(P.n); q.mul.resize(P.n); for (Index i = 0; i < P.n; ++i) { q.pos[i] = pos[i / P.nrow]; q.mul[i] = h.Z(i, c.zcol); h.Z(i, c.zcol) = 0; }
            E->pt.push_back(std::move(q));
        }
    }
    if (P.omega.size()) { // see `omega` in engine.h
        Index at = 0;
        for (Factor& h : P.fac) { for (Index i = 0; i < P.n; ++i) h.Z.row(i) /= std::sqrt(P.omega[at + Index(h.lev[i]) * h.K]); at += Index(h.m) * h.K; }
        if (P.omega.size() != at) Rcpp::stop("wrong number of weights");
    }
    // Threads only pay off when one pass over the data is not trivial.
    double work = 0; for (auto& f : P.fac) work += double(P.n) * f.K * f.K;
    work += double(P.n) * (4 + P.p);
    P.nthread = work < 3e4 ? 1 : effective_threads();
    if (data.containsElementNamed("correlation")) {
        List c = data["correlation"];
        E->init_correlation(as<int>(c["type"]), as<int>(c["k"]), as<std::vector<int>>(c["ptr"]), as<Mat>(c["pos"]), as<std::vector<int>>(c["pattern"]));
    } else if (compress && !P.fs.pseudo) compress_gaussian(P, P.nthread);
    E->init();
    return Rcpp::XPtr<Engine>(E.release(), true);
}

// Memory in GB that one model may use.
// [[Rcpp::export]]
double memory_gb_cpp() { return allowed_memory(); }

// Is the iterative solver used? With probes > 0, sets the number of its random vectors.
// [[Rcpp::export]]
bool engine_iterative_cpp(SEXP ptr, int probes = 0) {
    Engine& E = *Rcpp::XPtr<Engine>(ptr);
    if (E.iterative && probes > 0) { E.nprobe = probes; E.probe_from = 0; E.probe_to = probes; E.probe_tol = 1e-8; }
    return E.iterative;
}
// Operations of one sparse factorization of the crossed factors; 0 if that is dense or absent.
// [[Rcpp::export]]
double engine_work_cpp(SEXP ptr) { return Rcpp::XPtr<Engine>(ptr)->work; }
// [[Rcpp::export]]
double engine_rows_cpp(SEXP ptr) { return double(Rcpp::XPtr<Engine>(ptr)->P.n); }

static Objective make_objective(Engine& E, double tol) {
    return [&E, tol](const Vec& x, Vec* g) { return E.objective(x, g, tol); };
}

// [[Rcpp::export]]
List engine_eval_cpp(SEXP ptr, Vec psi, bool border, bool gradient, double tol) {
    Engine& E = *Rcpp::XPtr<Engine>(ptr);
    E.border = border;
    Vec g;
    const double f = E.objective(psi, gradient ? &g : nullptr, tol);
    return List::create(Named("value") = f, Named("gradient") = g, Named("sparse") = E.sparse, Named("q2") = double(E.q2));
}

// [[Rcpp::export]]
void engine_set_state_cpp(SEXP ptr, Vec u, Vec beta) {
    Engine& E = *Rcpp::XPtr<Engine>(ptr);
    if (u.size() == E.q) E.u = u;
    if (beta.size() == E.P.p) E.beta = beta;
}

// Everything the methods need at the parameter value psi.
static List state(Engine& E, const Vec& psi) {
    Vec g; const double f = E.objective(psi, &g, 1e-20);
    List Lam(E.F), cv(E.F); std::vector<std::vector<double>> pb(E.pt.size()), pv(E.pt.size()); // by level and position
    for (int k = 0; k < E.F; ++k) {
        const Factor& h = E.P.fac[k];
        Lam[k] = Rcpp::wrap(h.Lambda.topLeftCorner(h.Kzc, h.Kc));
        // conditional covariance of b for each level, Kzc x Kzc x m
        const int Kc = h.Kc, Kr = h.Kzc; Rcpp::NumericVector a(Rcpp::Dimension(Kr, Kr, h.m));
        for (Index l = 0; l < h.m; ++l) {
            Mat H; E.level_inverse(k, l, H);
            if (E.border && E.P.p) {
                const Mat Kx = E.KX.middleRows((k == 0 ? 0 : E.q0 + h.off) + l * h.K, h.K);
                H += Kx * E.Cllt.solve(Mat(Kx.transpose()));
            }
            if (Kc) Eigen::Map<Mat>(a.begin() + l * Kr * Kr, Kr, Kr) = h.Lambda.topLeftCorner(Kr, Kc) * H.topLeftCorner(Kc, Kc) * h.Lambda.topLeftCorner(Kr, Kc).transpose();
            for (size_t t = 0; t < E.pt.size(); ++t) if (E.pt[t].factor == k) {
                const auto& q = E.pt[t]; const Mat& L = q.L[q.pat[l]]; const Index n = L.rows(), at = (k == 0 ? 0 : E.q0 + h.off) + l * h.K + q.col;
                const Vec b = q.sd * (L * E.u.segment(at, n)), v = q.sd * q.sd * (L * H.block(q.col, q.col, n, n)).cwiseProduct(L).rowwise().sum();
                pb[t].insert(pb[t].end(), b.data(), b.data() + n); pv[t].insert(pv[t].end(), v.data(), v.data() + n);
            }
        }
        cv[k] = a;
    }
    Vec eta = E.rc.on ? E.raw_eta() : E.eta; Mat aux(E.P.parts.size() ? E.P.nobs : 0, E.P.parts.size()); // random parts of the other predictors
    if (E.P.fs.multi) { eta.resize(E.P.nobs); for (Index i = 0; i < E.P.nobs; ++i) { eta[i] = E.eta[i * E.P.nrow]; for (int d = 1; d < E.P.D; ++d) aux(i, d - 1) = E.eta[i * E.P.nrow + d]; } }
    return List::create(Named("value") = f, Named("gradient") = g, Named("u") = E.u, Named("beta") = E.beta, Named("eta") = eta, Named("eta_random") = aux,
                        Named("Lambda") = Lam, Named("condvar") = cv,
                        Named("cov_beta") = E.border && E.P.p ? Mat(E.Cllt.solve(Mat::Identity(E.P.p, E.P.p))) : Mat(0, 0),
                        Named("cuts") = E.cuts, Named("p_mode") = f, Named("whitened") = E.rc.on ? E.s : Vec(), Named("position_sd") = [&] { Vec o(E.pt.size()); for (size_t t = 0; t < E.pt.size(); ++t) o[t] = E.pt[t].sd; return o; }(), Named("position_b") = Rcpp::wrap(pb), Named("position_v") = Rcpp::wrap(pv));
}
// [[Rcpp::export]]
List engine_state_cpp(SEXP ptr, Vec psi, bool border) {
    Engine& E = *Rcpp::XPtr<Engine>(ptr);
    E.border = border;
    return state(E, psi);
}

// Factorizes the joint information matrix of the random and fixed effects at the
// parameter values psi = (beta, theta, auxiliary), and returns the covariance
// matrix of the fixed effects given the variance parameters.
// [[Rcpp::export]]
Mat engine_joint_cpp(SEXP ptr, Vec psi) {
    Engine& E = *Rcpp::XPtr<Engine>(ptr);
    E.border = false;
    if (!E.set_parameters(psi) || !std::isfinite(E.find_mode(1e-18))) Rcpp::stop("the model could not be evaluated at its estimates");
    if (!E.P.p) return Mat(0, 0);
    E.border = true;
    const bool ok = E.factorize(E.w);
    if (!ok) { E.border = false; Rcpp::stop("the information matrix is singular"); }
    return E.Cllt.solve(Mat::Identity(E.P.p, E.P.p));
}

// Hessian of the objective by central differences of the exact gradient, along
// the columns of `scale`.
static bool fd_hessian(Engine& E, const Vec& x, const Vec& h, Mat& H) {
    const Index n = x.size();
    H.resize(n, n);
    const Vec u0 = E.u, b0 = E.beta;
    for (Index j = 0; j < n; ++j) {
        Vec gp, gm, y = x;
        double st = h[j]; bool ok = false;
        for (int t = 0; t < 4 && !ok; ++t, st *= 0.1) {
            y[j] = x[j] + st; E.u = u0; if (E.border) E.beta = b0;
            const double fp = E.objective(y, &gp, 1e-13);
            y[j] = x[j] - st; E.u = u0; if (E.border) E.beta = b0;
            const double fm = E.objective(y, &gm, 1e-13);
            ok = std::isfinite(fp) && std::isfinite(fm) && gp.allFinite() && gm.allFinite();
            if (ok) H.col(j) = (gp - gm) / (2 * st);
        }
        if (!ok) return false;
        Rcpp::checkUserInterrupt();
    }
    H = 0.5 * (H + H.transpose()).eval();
    E.u = u0; if (E.border) E.beta = b0;
    return true;
}

// Newton's method on a finite-difference Hessian of the exact gradient. Confirms
// that the optimum is a strict local minimum, polishes it, and returns the Hessian.
struct Polish { Vec x, g; Mat H; double f = 0, decrement = kInf, mineig = 0; int flat = 0; bool ok = false; };
static Polish polish(Engine& E, Vec x, const Vec& start_scale, double tol, int maxit) {
    Polish R; R.x = x;
    const Index n = x.size();
    Vec g; double f = E.objective(x, &g, 1e-16);
    R.f = f; R.g = g;
    if (!std::isfinite(f)) return R;
    Vec h = start_scale;
    for (int it = 0; it < maxit; ++it) {
        if (!fd_hessian(E, x, h, R.H)) return R;
        Vec sc(n);
        for (Index i = 0; i < n; ++i) sc[i] = R.H(i, i) > 1e-10 ? 1 / std::sqrt(R.H(i, i)) : 1;
        const Mat Hs = sc.asDiagonal() * R.H * sc.asDiagonal();
        Eigen::SelfAdjointEigenSolver<Mat> es(Hs);
        const Vec ev = es.eigenvalues(); const Mat Q = es.eigenvectors();
        R.mineig = n ? ev[0] : 1;
        const Vec gs = Q.transpose() * sc.cwiseProduct(g);
        // directions with positive curvature get a Newton step; negative curvature is followed downhill
        Vec d(n); R.flat = 0; double dec = 0;
        for (Index i = 0; i < n; ++i) {
            const double e = std::max(std::fabs(ev[i]), 1e-7);
            if (std::fabs(ev[i]) < 1e-7) ++R.flat;
            d[i] = -gs[i] / e; dec += 0.5 * gs[i] * gs[i] / e;
            if (std::fabs(d[i]) > 3) d[i] = d[i] > 0 ? 3 : -3;
        }
        bool saddle = false;
        if (n && ev[0] < -1e-5) { // leave a saddle point even when the gradient vanishes
            saddle = true;
            if (std::fabs(d[0]) < 0.3) d[0] = d[0] < 0 ? -0.3 : 0.3;
        }
        R.decrement = dec;
        if (!saddle && dec < tol) { R.x = x; R.g = g; R.f = f; R.ok = true; return R; }
        const Vec step = sc.cwiseProduct(Q * d);
        double t = 1; bool moved = false;
        for (int k = 0; k < 12; ++k, t *= 0.4) {
            Vec gn; const Vec xn = x + t * step;
            const double fn = E.objective(xn, &gn, 1e-16);
            if (std::isfinite(fn) && gn.allFinite() && fn < f + 1e-10 * (1 + std::fabs(f)) && (saddle ? fn < f : true)) {
                moved = true;
                const Vec gsn = Q.transpose() * sc.cwiseProduct(gn);
                double decn = 0; for (Index i = 0; i < n; ++i) decn += 0.5 * gsn[i] * gsn[i] / std::max(std::fabs(ev[i]), 1e-7);
                const bool close = dec < 1e-2 && !saddle;
                x = xn; f = fn; g = gn; R.x = x; R.f = f; R.g = g; R.decrement = decn;
                if (close && decn < tol) { R.ok = true; return R; } // the Hessian changes negligibly over this step
                break;
            }
        }
        if (!moved) { R.ok = dec < 1e-5 && !saddle; return R; }
        h = (1e-3 * sc).cwiseMin(0.01 * (1 + x.array().abs()).matrix());
    }
    return R;
}

static Vec diff_scale(const Mat& Hinv, const Vec& x) {
    Vec h(x.size());
    for (Index i = 0; i < h.size(); ++i) {
        const double v = Hinv(i, i);
        h[i] = std::min(1e-3 * (v > 0 && std::isfinite(v) ? std::sqrt(v) : 1.0), 0.01 * (1 + std::fabs(x[i])));
        h[i] = std::max(h[i], 1e-6);
    }
    return h;
}

// The same for the iterative solver, whose gradient is an estimate. Finds the root of the
// gradient for the fixed set of random vectors, without using the value. The Hessian is reused while
// the steps converge quickly. The result has a Monte Carlo error, which is measured by splitting
// the vectors into groups; vectors are added until it is below 1% of each standard error.
struct MonteCarlo { double ratio = 0, loglik = 0; int probes = 0; };
static void use_probes(Engine& E, int n) { E.nprobe = n; E.probe_from = 0; E.probe_to = n; }
static Polish polish_estimated(Engine& E, Vec x, Vec h, double tol, int maxit, bool verbose, MonteCarlo& mc) {
    const Index n = x.size(); Polish R; R.x = x; E.probe_tol = 1e-8; tol = std::max(tol, 1e-7);
    const int most = std::min(512, std::max(32, static_cast<int>(0.4 * E.P.max_gb * 1e9 / (8.0 * 3 * std::max<Index>(E.q, 1)) / 32) * 32));
    Vec g, sc(n), ev; Mat Q; double f = E.objective(x, &g, 1e-16); R.f = f; R.g = g;
    if (!std::isfinite(f)) return R;
    const auto whiten = [&](const Vec& y) { Vec o = Q.transpose() * sc.cwiseProduct(y); for (Index i = 0; i < n; ++i) o[i] /= std::sqrt(std::max(std::fabs(ev[i]), 1e-7)); return o; };
    bool fresh = false;
    for (int it = 0; it < maxit; ++it) {
        if (!fresh) {
            if (!fd_hessian(E, x, h, R.H)) return R;
            for (Index i = 0; i < n; ++i) sc[i] = R.H(i, i) > 1e-10 ? 1 / std::sqrt(R.H(i, i)) : 1;
            Eigen::SelfAdjointEigenSolver<Mat> es(Mat(sc.asDiagonal() * R.H * sc.asDiagonal())); ev = es.eigenvalues(); Q = es.eigenvectors(); R.mineig = n ? ev[0] : 1;
            for (Index i = 0; i < n; ++i) h[i] = std::min(0.03 * sc[i], 0.05 * (1 + std::fabs(x[i])));
        }
        Vec wg = whiten(g); double dec = 0.5 * wg.squaredNorm(); bool slow = false;
        while (dec >= tol && !slow) {
            Vec d = wg; for (Index i = 0; i < n; ++i) { d[i] = -d[i] / std::sqrt(std::max(std::fabs(ev[i]), 1e-7)); if (std::fabs(d[i]) > 3) d[i] = d[i] > 0 ? 3 : -3; }
            const Vec step = sc.cwiseProduct(Q * d); double t = 1; bool moved = false;
            for (int k = 0; k < 8 && !moved; ++k, t *= 0.4) {
                Vec gn; const Vec xn = x + t * step; const double fn = E.objective(xn, &gn, 1e-16);
                if (!std::isfinite(fn) || !gn.allFinite()) continue;
                const Vec wn = whiten(gn); const double dn = 0.5 * wn.squaredNorm();
                if (dn < 0.95 * dec) { moved = true; slow = dn > 0.1 * dec && dn >= tol; x = xn; g = gn; f = fn; wg = wn; dec = dn; }
            }
            if (!moved) slow = true;
            if (!moved && fresh) { fresh = false; break; }
            if (!moved) { R.x = x; R.g = g; R.f = f; R.decrement = dec; R.ok = dec < 1e-4; return R; }
        }
        R.x = x; R.g = g; R.f = f; R.decrement = dec;
        if (verbose) Rcpp::Rcout << "check    " << E.nprobe << " random vectors  expected remaining change = " << 2 * dec << "\n";
        if (slow) { fresh = false; continue; }
        // Monte Carlo error: the gradient is the mean of the gradients of 32 groups of vectors. With fewer
        // groups the estimated error is noisy, and stopping when it is small would favor underestimates.
        E.objective(x, &g, 1e-16);
        const int B = 32, m = E.nprobe / B; Mat gb(n, B);
        for (int b = 0; b < B; ++b) { E.probe_from = b * m; E.probe_to = (b + 1) * m; Vec y = Vec::Zero(n); E.gradient(x, y, E.nbeta_outer()); gb.col(b) = whiten(y); }
        use_probes(E, E.nprobe);
        const Mat dev = gb.colwise() - gb.rowwise().mean(); mc.ratio = 0;
        // standard error of each parameter: sd of (H^{-1} g)_i over (H^{-1})_ii^{1/2}
        for (Index i = 0; i < n; ++i) { Vec a(n); for (Index k = 0; k < n; ++k) a[k] = Q(i, k) / std::sqrt(std::max(std::fabs(ev[k]), 1e-7)); mc.ratio = std::max(mc.ratio, std::sqrt((a.transpose() * dev).squaredNorm() / (B * (B - 1.0)) / a.squaredNorm())); }
        mc.probes = E.nprobe;
        if (verbose) Rcpp::Rcout << "Monte Carlo error: at most " << mc.ratio << " standard errors\n";
        if (mc.ratio <= 0.01 || E.nprobe >= most) { R.ok = R.mineig > 0; return R; }
        use_probes(E, std::min(most, 32 * static_cast<int>(std::ceil(E.nprobe * std::min(8.0, 1.2 * mc.ratio * mc.ratio / 1e-4) / 32))));
        f = E.objective(x, &g, 1e-16); if (!std::isfinite(f)) return R; fresh = true;
    }
    return R;
}

// Fits by the Laplace approximation.
// Stage 1: beta is integrated out, which leaves only the few covariance and
//          auxiliary parameters. This is the REML fit, or the start for stage 2.
// Stage 2: all parameters jointly, starting with curvature from stage 1.
// Stage 3: Newton polishing and the convergence check.
// [[Rcpp::export]]
List engine_fit_cpp(SEXP ptr, Vec theta_aux, Vec beta, Vec prec, bool reml, bool hessian, int maxit, double tol, bool verbose, bool skip_stage1, int newton_maxit) {
    Engine& E = *Rcpp::XPtr<Engine>(ptr);
    const int p = E.P.p; const Index m = theta_aux.size();
    E.nfactor = E.neval = 0; E.cg_iterations = 0;
    MonteCarlo mc; if (E.iterative) { use_probes(E, 32); E.probe_tol = 1e-5; }
    E.beta = beta; E.u.setZero();
    struct Guard { Engine& e; Guard(Engine& x) : e(x) { e.guard = e.P.fs.multi ? 0.3 : 0; } ~Guard() { e.guard = 0; } } guard(E);
    const auto report = [&](int it, double f, const Vec&) {
        if (verbose) Rcpp::Rcout << (E.border ? "stage 1" : "stage 2") << "  iteration " << it << "  -2 log L = " << 2 * f << "\n";
        Rcpp::checkUserInterrupt();
    };
    if (m == 0 && (reml || p == 0)) { // nothing to optimize, as with known residual variances and no random effects
        E.border = p > 0; const Vec x(0); const double f = E.objective(x, nullptr, 1e-20);
        return List::create(Named("ok") = std::isfinite(f), Named("reason") = "no finite likelihood", Named("psi") = x, Named("value") = f, Named("gradient") = x, Named("hessian") = Mat(0, 0),
                            Named("decrement") = 0.0, Named("mineig") = 1.0, Named("flat") = false, Named("converged") = true, Named("iterations") = Rcpp::IntegerVector::create(0, 0),
                            Named("evaluations") = E.neval, Named("factorizations") = E.nfactor, Named("sparse") = E.sparse, Named("iterative") = false, Named("probes") = 0, Named("mc_ratio") = 0.0,
                            Named("mc_loglik") = 0.0, Named("cg_iterations") = 0.0);
    }
    int it1 = 0, it2 = 0;
    Mat H1 = Mat::Zero(m, m); H1.diagonal() = prec;
    Vec x1 = theta_aux;
    const auto maxstep = [](const Vec& x, int nb) { Vec s = (1.5 + 0.5 * x.array().abs()).matrix(); s.head(nb).setConstant(5); return s; };
    BfgsResult r;
    bool stage1_ok = false;
    if ((reml || p > 0) && !(skip_stage1 && !reml)) {
        E.border = p > 0;
        r = bfgs(make_objective(E, 1e-9), x1, H1, maxstep(x1, 0), E.iterative ? 0.01 : reml ? 1e-6 : 1e-3, maxit, report);
        it1 = r.iter; stage1_ok = std::isfinite(r.f) && r.g.size() == m;
        if (stage1_ok) { x1 = r.x; H1 = r.H; E.objective(x1, nullptr, 1e-9); }
        else { E.beta = beta; E.u.setZero(); }
    }
    Vec x = x1; Mat H = H1;
    if (!reml) {
        x.resize(p + m); x << E.beta, x1;
        H = Mat::Zero(p + m, p + m);
        if (p > 0) {
            if (E.P.soft > 0) x.head(p) = beta; // the penalty may be what keeps beta finite
            else if (!stage1_ok) { E.border = true; if (!std::isfinite(E.objective(x1, nullptr, 1e-9))) { E.beta = beta; E.u.setZero(); } x.head(p) = E.beta; }
            Mat Ci = E.P.soft > 0 ? Mat(4 * Mat::Identity(p, p) / double(E.P.nobs)) : E.Cllt.rows() == p ? Mat(E.Cllt.solve(Mat::Identity(p, p))) : Mat(Mat::Identity(p, p) / double(E.P.nobs));
            if (!Ci.allFinite()) Ci = Mat::Identity(p, p) / double(E.P.nobs);
            H.topLeftCorner(p, p) = Ci;
        }
        H.bottomRightCorner(m, m) = H1;
        E.border = false; if (E.guard > 0) E.guard = 0.1; // looser than in stage 1, whose result must be a valid start
        r = bfgs(make_objective(E, 1e-9), x, H, maxstep(x, p), E.iterative ? 0.01 : hessian ? 1e-4 : tol, maxit, report);
        it2 = r.iter;
        if (!std::isfinite(r.f)) return List::create(Named("ok") = false, Named("reason") = "no finite starting value");
        x = r.x; H = r.H;
        E.objective(x, nullptr, 1e-9);
    }
    if (!std::isfinite(r.f)) return List::create(Named("ok") = false, Named("reason") = "no finite starting value");
    Polish pl; pl.x = x; pl.f = r.f; pl.g = r.g; pl.decrement = r.decrement; pl.ok = r.ok;
    if (hessian || E.iterative) {
        pl = E.iterative ? polish_estimated(E, x, 30 * diff_scale(H, x), tol, newton_maxit, verbose, mc) : polish(E, x, diff_scale(H, x), tol, newton_maxit);
        if (!std::isfinite(pl.f)) { pl.x = x; pl.f = r.f; pl.g = r.g; pl.decrement = r.decrement; pl.ok = false; }
        if (E.iterative) { // the log likelihood needs more vectors than the estimates, but only once
            const double f = E.objective(pl.x, nullptr, 1e-16);
            if (std::isfinite(f)) { pl.f = f + 0.5 * E.extend_log_det(256); const double n = double(E.probe_ld.size()); mc.loglik = 0.5 * std::sqrt((E.probe_ld.array() - E.probe_ld.mean()).square().sum() / (n * (n - 1))); }
        }
        if (verbose) Rcpp::Rcout << "check    -2 log L = " << 2 * pl.f << "  expected remaining change = " << 2 * pl.decrement << "\n";
    }
    return List::create(Named("ok") = true, Named("psi") = pl.x, Named("value") = pl.f, Named("gradient") = pl.g, Named("hessian") = pl.H,
                        Named("decrement") = pl.decrement, Named("mineig") = pl.mineig, Named("flat") = pl.flat, Named("converged") = pl.ok,
                        Named("iterations") = Rcpp::IntegerVector::create(it1, it2), Named("evaluations") = E.neval, Named("factorizations") = E.nfactor,
                        Named("sparse") = E.sparse, Named("iterative") = E.iterative, Named("probes") = mc.probes, Named("mc_ratio") = mc.ratio, Named("mc_loglik") = mc.loglik, Named("cg_iterations") = double(E.cg_iterations), Named("mc_draws") = E.iterative ? Vec(0.5 * E.probe_ld) : Vec());
}

// Sets the factor of the penalty for separation; returns the previous value.
// [[Rcpp::export]]
double engine_soft_cpp(SEXP ptr, double value) { Engine& E = *Rcpp::XPtr<Engine>(ptr); const double old = E.P.soft; E.P.soft = value; return old; }
// Value of that penalty at psi, as it enters the objective.
// [[Rcpp::export]]
double engine_soft_value_cpp(SEXP ptr, Vec psi) { Engine& E = *Rcpp::XPtr<Engine>(ptr); if (!(E.P.soft > 0)) return 0; E.border = false; E.set_parameters(psi); return E.soft_penalty(psi, nullptr); }

// Uses adaptive quadrature in the objective for the lifetime of this object.
struct UseQuadrature {
    Engine& E;
    UseQuadrature(Engine& e, const Vec& node, const Vec& lweight) : E(e) { E.placed = false; E.border = false; E.gh_node = node; E.gh_lw = lweight; }
    ~UseQuadrature() { E.placed = false; E.gh_node.resize(0); E.gh_lw.resize(0); }
};
// Value of the objective by quadrature, with its gradient as an attribute if asked for.
// [[Rcpp::export]]
Rcpp::NumericVector engine_agq_value_cpp(SEXP ptr, Vec psi, Vec node, Vec lweight, bool gradient = false) {
    Engine& E = *Rcpp::XPtr<Engine>(ptr); const UseQuadrature q(E, node, lweight);
    Vec g; Rcpp::NumericVector out = Rcpp::NumericVector::create(E.objective(psi, gradient ? &g : nullptr));
    if (gradient) out.attr("gradient") = g;
    return out;
}
// Conditional means and covariance matrices of the random effects by quadrature, in the form
// of the result of engine_state_cpp(). The mode u of the engine is not changed.
// [[Rcpp::export]]
List engine_moments_cpp(SEXP ptr, Vec psi, Vec node, Vec lweight) {
    Engine& E = *Rcpp::XPtr<Engine>(ptr); const UseQuadrature q(E, node, lweight);
    const int K = E.K0; Mat mean(K, E.m0); std::vector<double> cov(Index(E.m0) * K * K);
    if (E.P.fs.multi) {
        if (!E.place_nodes(psi)) Rcpp::stop("the conditional distribution of the random effects could not be evaluated");
        mean = E.center;
        for (Index j = 0; j < E.m0; ++j) { Eigen::Map<const Mat> L(E.root.data() + j * K * K, K, K); Eigen::Map<Mat>(cov.data() + j * K * K, K, K) = L * L.transpose(); }
    } else {
        struct Store { Engine& e; Store(Engine& x, Mat* m, std::vector<double>* c) : e(x) { e.post_mean = m; e.post_cov = c; } ~Store() { e.post_mean = nullptr; e.post_cov = nullptr; } } store(E, &mean, &cov);
        if (!std::isfinite(E.agq(psi, nullptr))) Rcpp::stop("the conditional distribution of the random effects could not be evaluated");
    }
    const Mat L = E.P.fac[0].Lambda; const int Kz = static_cast<int>(L.rows()); Rcpp::NumericVector cv(Rcpp::Dimension(Kz, Kz, E.m0));
    for (Index j = 0; j < E.m0; ++j) Eigen::Map<Mat>(cv.begin() + j * Kz * Kz, Kz, Kz) = L * Eigen::Map<const Mat>(cov.data() + j * K * K, K, K) * L.transpose();
    const Vec m = Eigen::Map<const Vec>(mean.data(), mean.size()); Vec e, eta(E.P.nobs); Mat other(E.P.parts.size() ? E.P.nobs : 0, E.P.parts.size());
    E.multiply(m, E.P.p ? &E.beta : nullptr, e); e += E.P.offset;
    const int R = E.P.nrow; for (Index i = 0; i < E.P.nobs; ++i) { eta[i] = e[i * R]; for (Index d = 0; d < other.cols(); ++d) other(i, d) = e[i * R + d + 1]; }
    return List::create(Named("u") = m, Named("condvar") = List::create(cv), Named("eta") = eta, Named("eta_random") = other, Named("Lambda") = List::create(Rcpp::wrap(L)));
}
// Fits by adaptive quadrature from psi. `hess` is a Hessian for the first
// quasi-Newton steps. With `polish`, Newton steps on the Hessian of the quadrature
// objective follow, which also leave saddle points: a covariance matrix of less than
// full rank is stationary by symmetry without always being a minimum.
// [[Rcpp::export]]
List engine_agq_fit_cpp(SEXP ptr, Vec psi, Mat hess, Vec node, Vec lweight, int maxit, double tol, bool verbose, bool newton) {
    Engine& E = *Rcpp::XPtr<Engine>(ptr); const UseQuadrature q(E, node, lweight); E.neval = 0; E.nfactor = 0;
    const Index n = psi.size();
    Vec sc(n); const double top = hess.diagonal().cwiseAbs().maxCoeff();
    for (Index i = 0; i < n; ++i) sc[i] = 1 / std::sqrt(std::max(std::fabs(hess(i, i)), 1e-8 * top));
    Eigen::SelfAdjointEigenSolver<Mat> es(Mat(sc.asDiagonal() * hess * sc.asDiagonal()));
    const Mat W = sc.asDiagonal() * es.eigenvectors() * es.eigenvalues().cwiseAbs().cwiseMax(1e-4).cwiseSqrt().cwiseInverse().asDiagonal();
    const auto report = [&](int it, double f, const Vec&) { if (verbose) Rcpp::Rcout << "quadrature iteration " << it << "  -2 log L = " << 2 * f << "\n"; Rcpp::checkUserInterrupt(); };
    const Vec step = 3 * (W.array().square().rowwise().sum().sqrt()).matrix().cwiseMax(0.05 * (1 + psi.array().abs()).matrix());
    const double btol = newton ? 1e-5 : 1e-4;
    BfgsResult r = bfgs(make_objective(E, 0), psi, W * W.transpose(), step, btol, maxit, report);
    if (!std::isfinite(r.f)) return List::create(Named("ok") = false);
    const bool frozen = E.P.fs.multi; // place the nodes again until the value no longer depends on it
    for (int k = 0; frozen && k < 25 && r.iter < maxit; ++k) {
        E.placed = false; const double f = E.objective(r.x, nullptr);
        if (std::fabs(f - r.f) < 1e-5) break;
        const BfgsResult r2 = bfgs(make_objective(E, 0), r.x, r.H, step, btol, maxit, report);
        if (!std::isfinite(r2.f)) break;
        const int it = r.iter; r = r2; r.iter += it;
    }
    Polish pl; pl.x = r.x; pl.f = r.f; pl.g = r.g; pl.decrement = r.decrement; pl.ok = r.ok; pl.H = hess;
    if (newton) for (int k = 0; k < (frozen ? 4 : 1); ++k) {
        const double f = pl.f; E.placed = E.placed && !frozen;
        const Polish last = pl;
        if (k) { // is the result stationary with the new nodes as well?
            Vec g; const double fk = E.objective(pl.x, &g);
            const double dec = std::isfinite(fk) && g.allFinite() ? 0.5 * g.dot(pl.H.ldlt().solve(g)) : kInf;
            if (dec >= 0 && dec < 1e-6 && std::fabs(fk - f) < 1e-4) { pl.f = fk; pl.g = g; pl.decrement = dec; break; }
        }
        pl = polish(E, pl.x, diff_scale(k ? Mat(pl.H.inverse()) : r.H, pl.x), tol, 15);
        if (!std::isfinite(pl.f) || pl.H.rows() != n || !pl.H.allFinite()) { pl = last; pl.ok = false; break; }
        if (k && pl.ok && std::fabs(pl.f - f) < 1e-6) break;
    }
    return List::create(Named("ok") = true, Named("psi") = pl.x, Named("value") = pl.f, Named("gradient") = pl.g, Named("hessian") = pl.H,
                        Named("decrement") = pl.decrement, Named("mineig") = pl.mineig, Named("flat") = pl.flat, Named("converged") = pl.ok,
                        Named("iterations") = Rcpp::IntegerVector::create(0, r.iter), Named("evaluations") = E.neval, Named("factorizations") = E.nfactor, Named("sparse") = false);
}

// Gradient of the log likelihood in psi for each cluster of rows (rows of the
// result): by quadrature with the given nodes for one grouping factor, or by the
// Laplace approximation when `node` has one element. `cluster` numbers the
// clusters from 0 in the order of the engine's rows; every level of every
// grouping factor must lie in one cluster. The default is the levels of the first
// factor. Penalties are not included.
// [[Rcpp::export]]
Mat engine_scores_cpp(SEXP ptr, Vec psi, Vec node, Vec lweight, Rcpp::IntegerVector cluster = Rcpp::IntegerVector::create(), int m = 0) {
    Engine& E = *Rcpp::XPtr<Engine>(ptr);
    if (E.P.extra_rows > 0) Rcpp::stop("scores need the full data");
    std::vector<int> cl(cluster.begin(), cluster.end());
    if (cl.empty()) { if (!E.F) Rcpp::stop("'cluster' is needed"); cl.resize(E.P.nobs); for (Index i = 0; i < E.P.nobs; ++i) cl[i] = E.P.fac[0].lev[i * E.P.nrow]; m = E.m0; }
    if (Index(cl.size()) != E.P.nobs) Rcpp::stop("'cluster' has the wrong length");
    for (int c : cl) if (c < 0 || c >= m) Rcpp::stop("'cluster' is out of range");
    Mat G;
    if (node.size() > 1 || E.P.cw.size()) {
        if (E.F != 1) Rcpp::stop("quadrature needs one grouping factor");
        const UseQuadrature q(E, node, lweight); Vec g; Mat L; if (E.P.fs.multi) E.agq_frozen(psi, &g, &L); else E.agq(psi, &g, &L);
        G = Mat::Zero(L.rows(), m); for (Index j = 0; j < E.m0; ++j) G.col(cl[E.ptr0[j] / E.P.nrow]) += L.col(j);
    } else G = E.cluster_parts(psi, cl.data(), m);
    const Vec& z = E.zrow; const Vec* a = E.arow; const int p = E.P.p, nd = E.nd(), ns = E.ns(), nz = E.nz(), nc = E.nc(), o = p + E.P.ntheta;
    RMat out = RMat::Zero(m, psi.size()); Mat gc = Mat::Zero(nc, m);
    for (Index i = 0; i < E.P.nobs; ++i) {
        const int j = cl[i];
        if (p) for (Index r = i * E.P.nrow; r < (i + 1) * E.P.nrow; ++r) out.row(j).head(p) += z[r] * E.P.X.row(r);
        if (nc) { const int c = static_cast<int>(E.P.y[i]); if (c <= nc) gc(c - 1, j) += a[0][i]; if (c > 1) gc(c - 2, j) += a[1][i]; continue; }
        if (nd && !E.rc.on) out.row(j).segment(o, nd) += a[0][i] * E.P.Ad.row(i);
        if (E.P.fs.fam == ORDBETA) { double g[2] = {0, 0}; E.cut_gradient(a[1][i], a[2][i], psi.data() + o + nd, g); for (int k = 0; k < ns; ++k) out(j, o + nd + k) += g[k]; continue; }
        if (ns) out(j, o + nd) += a[1][i];
        if (nz) out.row(j).segment(o + nd + ns, nz) += a[2][i] * E.P.Az.row(i);
    }
    std::vector<Index> start; Index at = 0; for (const auto& f : E.P.fac) { start.push_back(at); at += Index(f.Kzc) * f.Kc; }
    for (Index j = 0; j < m; ++j) {
        Vec gt = Vec::Zero(E.P.ntheta);
        for (const auto& t : E.P.terms) { if (t.type == POSITION) continue; const Factor& h = E.P.fac[t.factor]; const Mat Gj = Eigen::Map<const Mat>(G.col(j).data() + start[t.factor], h.Kzc, h.Kc); t.chain(psi.data() + p + t.start, Gj.block(t.zcol, t.col, t.k, t.rank()), gt.data() + t.start); }
        out.row(j).segment(p, E.P.ntheta) = gt.transpose();
        if (nc) { for (int k = nc - 1; k > 0; --k) { out(j, o + k) = gc(k, j) * std::exp(psi[o + k]); gc(k - 1, j) += gc(k, j); } out(j, o) = gc(0, j); }
    }
    for (const auto& q : E.pt) out.middleCols(p + q.start, 2) = E.position_gradient(q, E.zrow, E.vkeep, cl.data(), m).transpose();
    if (E.rc.on) { const Mat g = E.correlation_gradient(cl.data(), m); const int nr = E.rc.npar(); out.middleCols(o, nd) = g.topRows(nd).transpose(); out.middleCols(p + E.rc.start, nr) = g.bottomRows(nr).transpose(); }
    return -out;
}

// Standard normal values z, one row per observation in the engine's order, with the correlation of
// the residuals at the variance parameters psi (used with the fixed effects integrated out).
// [[Rcpp::export]]
Mat engine_color_cpp(SEXP ptr, Vec psi, Mat z) {
    Engine& E = *Rcpp::XPtr<Engine>(ptr);
    E.border = true; if (!E.rc.on || !E.set_parameters(psi)) Rcpp::stop("the correlation could not be evaluated");
    return E.color(z);
}
// Correlations for the parameters of a structure: by lag for "toep", a matrix for "us", one value otherwise.
// [[Rcpp::export]]
Mat rescor_values_cpp(int type, int k, Vec par) {
    Engine::ResCor c; c.type = type; c.k = k;
    if (type == Engine::RC_TOEP) { std::vector<double> a; c.toep(par.data(), a); return Eigen::Map<Mat>(a.data(), k, 1); }
    if (type == Engine::RC_US) { Mat R; c.us(par.data(), R); return R; }
    return Mat::Constant(1, 1, type == Engine::RC_AR1 ? std::tanh(par[0]) : type == Engine::RC_CS ? c.cs(par[0]) : std::exp(par[0]));
}

// Second-order Laplace correction at each column of psi, with the same draws.
// [[Rcpp::export]]
Vec engine_correction_cpp(SEXP ptr, Mat psi, Mat eps) {
    Engine& E = *Rcpp::XPtr<Engine>(ptr);
    const RMat e = eps; Vec out(psi.cols());
    for (Index j = 0; j < psi.cols(); ++j) { out[j] = E.laplace_correction(psi.col(j), e); Rcpp::checkUserInterrupt(); }
    return out;
}

// For new rows with random-effects design Z (one matrix per factor, already on
// the internal scale) and levels lev (0-based, -1 for a new level): returns
// t' H^{-1} t (variance of the known random effects) and K' t (for the
// covariance with beta). Requires a preceding evaluation with border = true.
// [[Rcpp::export]]
List engine_newrow_cpp(SEXP ptr, List Z, List lev) {
    Engine& E = *Rcpp::XPtr<Engine>(ptr);
    if (E.F == 0) Rcpp::stop("no random effects");
    std::vector<Mat> z(E.F); std::vector<Rcpp::IntegerVector> l(E.F);
    for (int f = 0; f < E.F; ++f) { z[f] = as<Mat>(Z[f]) * E.P.fac[f].Lambda; l[f] = as<Rcpp::IntegerVector>(lev[f]); }
    const Index n = z[0].rows(); const int p = E.P.p;
    Vec v(n); Mat D = Mat::Zero(n, p);
    const Index bs = 32;
    for (Index b = 0; b < n; b += bs) {
        const Index k = std::min(bs, n - b);
        RMat R = RMat::Zero(E.q, k);
        for (int f = 0; f < E.F; ++f) for (Index i = 0; i < k; ++i) if (l[f][b + i] >= 0) {
            const Factor& g = E.P.fac[f]; const Index o = (f == 0 ? 0 : E.q0 + g.off) + Index(l[f][b + i]) * g.K;
            for (int a = 0; a < g.K; ++a) R(o + a, i) += z[f](b + i, a);
        }
        RMat Y = R; E.solve_u(Y);
        v.segment(b, k) = R.cwiseProduct(Y).colwise().sum().transpose();
        if (E.border && p) D.middleRows(b, k).noalias() = R.transpose() * E.KX;
        Rcpp::checkUserInterrupt();
    }
    return List::create(Named("var") = v, Named("D") = D);
}

// Densities and derivatives of a family, for tests and for simulation checks.
// [[Rcpp::export]]
List family_eval_cpp(List family, Vec y, Vec size, Vec wt, Vec eta, Vec a0, Vec a1, Vec a2, bool fast) {
    const FamilySpec fs = read_family(family);
    const Index n = y.size();
    Mat D = Mat::Zero(n, 12); Vec l(n), l2(n), s2(n), w2(n);
    for (Index i = 0; i < n; ++i) {
        const int na = fs.naux();
        EvalIn in{&y[i], &size[i], &wt[i], &eta[i], {na > 0 ? &a0[i] : nullptr, na > 1 ? &a1[i] : nullptr, na > 2 ? &a2[i] : nullptr}};
        double x[12] = {0}; EvalOut o; o.s = x; o.w = x + 1; o.dw = x + 2;
        for (int k = 0; k < na; ++k) { o.la[k] = x + 3 + 3 * k; o.sa[k] = x + 4 + 3 * k; o.wa[k] = x + 5 + 3 * k; }
        l[i] = evaluate(fs, in, 1, o, 3, fast) + (fs.fam == ORDINAL ? 0 : data_constant(fs.fam, Obs{y[i], size[i], wt[i]}));
        for (int k = 0; k < 12; ++k) D(i, k) = x[k];
        l2[i] = evaluate(fs, in, 1, EvalOut(), 0, fast);
        EvalOut o2; o2.s = &s2[i]; o2.w = &w2[i]; evaluate(fs, in, 1, o2, 2, fast);
    }
    return List::create(Named("loglik") = l, Named("deriv") = D, Named("value0") = l2, Named("s2") = s2, Named("w2") = w2);
}

// Covariance factor of a structure and, for a weight matrix G, the gradient.
// [[Rcpp::export]]
List cov_build_cpp(int type, int k, Mat extra, Vec theta, Mat G) {
    CovTerm t; t.type = type; t.k = k; t.extra = extra;
    if (theta.size() != t.npar()) Rcpp::stop("wrong number of covariance parameters");
    Mat L; t.build(theta.data(), L);
    Vec g = Vec::Zero(theta.size());
    if (G.size()) t.chain(theta.data(), G, g.data());
    return List::create(Named("Lambda") = L, Named("gradient") = g, Named("npar") = t.npar());
}
// [[Rcpp::export]]
int cov_npar_cpp(int type, int k, Mat extra) { CovTerm t; t.type = type; t.k = k; t.extra = extra; return t.npar(); }

// Correlations for u = distance / range; see kernels.h.
// [[Rcpp::export]]
Rcpp::NumericVector kernel_cpp(int type, Rcpp::NumericVector u) { Rcpp::NumericVector o = Rcpp::clone(u); for (R_xlen_t i = 0; i < u.size(); ++i) o[i] = kernel(type, u[i]); return o; }

// Distance from each row of x to the nearest other row.
// [[Rcpp::export]]
Vec nearest_cpp(Mat x) {
    const RMat y = x; const Index n = y.rows(); Vec out = Vec::Constant(n, R_PosInf);
    for (Index i = 0; i < n; ++i) for (Index j = 0; j < i; ++j) { const double d = (y.row(i) - y.row(j)).squaredNorm(); if (d < out[i]) out[i] = d; if (d < out[j]) out[j] = d; }
    return out.cwiseSqrt();
}

// Runs when the library is loaded. Compiled routines can then be called only by their registered R objects, not by strings.
// [[Rcpp::init]]
void turboglmm_force_symbols(DllInfo* dll) { R_forceSymbols(dll, TRUE); }
