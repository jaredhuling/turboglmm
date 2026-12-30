quiet <- function(e) suppressMessages(suppressWarnings(e))
G <- asNamespace("turboglmm"); is_sparse_fit <- function(f) G$is_sparse(G$engine_of(f)$model$fx$X)
storage <- function(s) c(turboglmm_control(), sparse_x = s) # forces one kind of storage
set.seed(31); n <- 1200
ds <- data.frame(g = factor(rep(1:60, each = 20)), h = factor(sample(20, n, TRUE)), v = factor(sample(60, n, TRUE)), x = rnorm(n), tr = factor(sample(c("a", "b"), n, TRUE)), w = sample(1:3, n, TRUE))
e <- 0.3 + 0.4 * ds$x + rnorm(60, 0, 0.4)[ds$v] + 0.3 * (ds$tr == "b") + rnorm(60, 0, 0.6)[ds$g]
ds$b <- rbinom(n, 1, plogis(e)); ds$y <- e + rnorm(n); ds$k <- rpois(n, exp(e)); ds$p <- rgamma(n, 3, 3 / exp(e)); ds$o <- rnbinom(n, mu = exp(e), size = exp(0.7 + 0.3 * ds$x)) # without overdispersion, the dispersion model has several maxima
both <- function(...) lapply(c(FALSE, TRUE), function(s) quiet(turboglmm(..., control = storage(s))))
expect_same <- function(f, tolerance = 1e-4, ll = 1e-7) { # in standard errors; the convergence criterion allows differences of this size
    expect_identical(vapply(f, is_sparse_fit, TRUE), c(FALSE, TRUE)); a <- f[[1L]]; b <- f[[2L]]; ok <- !is.na(a$coefficients)
    expect_identical(is.na(b$coefficients), !ok); expect_equal(b$loglik, a$loglik, tolerance = ll)
    expect_lt(max(abs(a$coefficients - b$coefficients)[ok] / sqrt(diag(vcov(a)))), tolerance); expect_equal(sqrt(diag(vcov(b))), sqrt(diag(vcov(a))), tolerance = tolerance)
}

test_that("sparse and dense designs yield the same fits", {
    expect_same(both(y ~ x + v + (1 | g), ds)); expect_same(both(y ~ x + v + (1 + x | g) + (1 | h), ds, REML = FALSE)); expect_same(both(b ~ x + v + (1 | g), ds, binomial))
    expect_same(both(b ~ x + v + (1 + x | g), ds, binomial, nAGQ = 1)); expect_same(both(b ~ x + v + (1 | g) + (1 | h), ds, binomial)); expect_same(both(o ~ x + v + (1 | g), ds, nbinom2, dispformula = ~ x))
    expect_same(both(p ~ x + v + (1 | g), ds, Gamma("log"))); expect_same(both(k ~ x + v + (1 | g), ds, poisson, ziformula = ~ 1))
})
test_that("factors with many levels are stored as sparse matrices without a request", {
    d <- data.frame(g = factor(rep(1:100, each = 20)), v = factor(rep_len(1:200, 2000)), x = rnorm(2000)); d$y <- rnorm(2000)
    expect_true(is_sparse_fit(turboglmm(y ~ x + v + (1 | g), d))); expect_false(is_sparse_fit(turboglmm(y ~ x + (1 | g), d)))
})
test_that("dependent columns are omitted as for a dense design", {
    d <- ds; d$v2 <- factor((as.integer(d$v) - 1) %/% 6); expect_same(both(b ~ x + v + v2 + (1 | g), d, binomial)); expect_same(both(y ~ v:tr + (1 | g), d))
})
test_that("the standard errors are those of the likelihood when few nodes suffice for the fit", {
    # the closed form of the Hessian needs more nodes than the likelihood; with 4 nodes the standard errors were wrong by up to 10%
    set.seed(14); d <- data.frame(g = factor(rep(1:100, each = 4)), x = rnorm(400), z = rnorm(100)[rep(1:100, each = 4)]); d$y <- rpois(400, exp(0.4 + 0.7 * d$x - 0.5 * d$z + rnorm(100)[d$g]))
    a <- turboglmm(y ~ x + z + (1 | g), d, poisson, nAGQ = 4); b <- turboglmm(y ~ x + z + (1 | g), d, poisson, nAGQ = 31)
    expect_equal(sqrt(diag(vcov(a))), sqrt(diag(vcov(b))), tolerance = 3e-3)
    for (f in list(b, turboglmm(y ~ x + z + (1 | g), d, poisson, nAGQ = 1))) { # the Hessian at the solution, by differences
        it <- f$internal; e <- G$engine_of(f); gh <- G$gauss_hermite(f$nAGQ); r <- G$engine_beta_hessian_cpp(e$ptr, c(it$beta, it$theta, it$aux), gh$node, log(gh$weight))
        expect_equal(r$exact, r$difference, tolerance = 1e-5); expect_equal(unname(it$hessian[1:3, 1:3]), unname(r$difference), tolerance = 1e-4)
    }
})
test_that("a model with known residual variances and maximum likelihood is fitted", {
    d <- data.frame(id = factor(1:12), y = c(-0.9, -1.6, -1.3, -1.4, -0.2, -0.8, -1.6, 0, -0.5, 0.4, 0, -0.3), v = seq(0.1, 0.4, length.out = 12))
    ll <- function(q) sum(dnorm(d$y, q[1], sqrt(exp(2 * q[2]) + d$v), log = TRUE)); o <- optim(c(-0.7, -0.5), function(q) -ll(q), control = list(reltol = 1e-14, maxit = 2000))
    expect_equal(turboglmm(y ~ 1 + (1 | id), d, dispformula = ~ 0 + offset(log(v)), REML = FALSE)$loglik, -o$value, tolerance = 1e-8)
})
test_that("methods agree for sparse and dense designs", {
    nd <- ds[c(3, 77, 400, 900), ]; nd$g <- factor(c("1", "5", "new", "9"))
    for (f in list(both(y ~ x + tr + v + (1 | g), ds), both(b ~ x + tr + v + (1 | g), ds, binomial))) {
        same <- function(what, tolerance = 1e-5) { r <- lapply(f, function(o) quiet(what(o))); expect_equal(r[[2L]], r[[1L]], tolerance = tolerance) }
        same(function(o) lapply(summary(o)$coefficients, unclass)); same(function(o) as.data.frame(anova(o))); same(function(o) vcov(cluster_robust(o))); same(hatvalues); same(function(o) residuals(o, "pearson"))
        same(function(o) predict(o, nd, se.fit = TRUE, allow.new.levels = TRUE)); same(function(o) predict(o, nd, marginal = TRUE, type = "response", se.fit = TRUE))
        same(function(o) as.data.frame(average_effects(o, "tr"))); same(function(o) as.data.frame(average_predictions(o, "tr"))); same(function(o) { set.seed(5); simulate(o, 2) })
        for (m in c("lr", "score")) same(function(o) as.data.frame(test_effects(o, "x", method = m))); same(function(o) refit_response(o, rev(o$frame[[1L]]))$coefficients)
    }
    f <- turboglmm(y ~ x + v + (1 | g), ds); expect_equal(update(f, . ~ . - x)$loglik, turboglmm(y ~ v + (1 | g), ds)$loglik, tolerance = 1e-9)
})
test_that("the variance of a prediction agrees with numerical derivatives", {
    f <- turboglmm(b ~ x + (1 + x | g), ds, binomial, nAGQ = 5); it <- f$internal; e <- G$engine_of(f); gh <- G$gauss_hermite(5); psi <- c(it$beta, it$theta, it$aux); S <- G$engine_mean_slopes_cpp(e$ptr, psi, gh$node, log(gh$weight))
    fine <- G$gauss_hermite(15); u <- function(q) as.numeric(G$engine_moments_cpp(e$ptr, q, fine$node, log(fine$weight))$u)
    D <- vapply(1:2, function(j) { h <- replace(numeric(length(psi)), j, 1e-4); (u(psi + h) - u(psi - h)) / 2e-4 }, numeric(nrow(S))); expect_equal(S, D, tolerance = 1e-4)
})
test_that("a sparse matrix can be a term of the formula", {
    set.seed(9); d <- ds; W <- Matrix::rsparsematrix(n, 70, 0.05); colnames(W) <- paste0("c", 1:70); d$W <- W; d2 <- cbind(ds, as.matrix(W)); long <- reformulate(c("x", colnames(W), "(1 | g)"), "b")
    a <- turboglmm(b ~ x + W + (1 | g), d, binomial); b <- turboglmm(long, d2, binomial); expect_true(is_sparse_fit(a))
    expect_equal(a$loglik, b$loglik, tolerance = 1e-9); expect_equal(unname(a$coefficients), unname(b$coefficients), tolerance = 1e-5); expect_equal(names(a$coefficients)[3:4], c("Wc1", "Wc2"))
    expect_equal(predict(a, d[5:9, ], se.fit = TRUE), predict(b, d2[5:9, ], se.fit = TRUE), tolerance = 1e-5)
    d$x[1:7] <- NA; d2$x[1:7] <- NA; expect_equal(turboglmm(b ~ x + W + (1 | g), d, binomial, subset = tr == "a")$loglik, turboglmm(long, d2, binomial, subset = tr == "a")$loglik, tolerance = 1e-8)
    expect_equal(turboglmm(b ~ x + W + (1 | g), list2env(as.list(d)), binomial)$loglik, turboglmm(b ~ x + W + (1 | g), d, binomial)$loglik, tolerance = 1e-10) # an environment with missing values
    local({ outside <- W; expect_equal(turboglmm(b ~ x + outside + (1 | g), ds, binomial)$loglik, a$loglik, tolerance = 1e-10) })
})
test_that("separation is handled with a sparse design", {
    set.seed(5); d <- data.frame(g = factor(sample(50, 2000, TRUE)), v = factor(sample(100, 2000, TRUE)), x = rnorm(2000)); d$y <- rbinom(2000, 1, plogis(-2 + 0.5 * d$x + rnorm(50, 0, 0.5)[d$g] + rnorm(100)[d$v]))
    expect_true(any(tapply(d$y, d$v, sum) == 0)); f <- lapply(c(FALSE, TRUE), function(s) quiet(turboglmm(y ~ x + v + (1 | g), d, binomial, control = storage(s)))); expect_same(f, ll = 1e-6) # the log likelihood is not stationary at the maximum of the penalized likelihood
    expect_true(f[[2L]]$spec$prior$soft); expect_lt(max(abs(f[[2L]]$coefficients)), 10); expect_message(turboglmm(y ~ x + v + (1 | g), d, binomial, control = storage(TRUE)), "separation")
})
test_that("standard errors are available after separation with crossed random effects", {
    set.seed(6); d <- data.frame(g = factor(sample(50, 1500, TRUE)), h = factor(sample(20, 1500, TRUE)), v = factor(sample(60, 1500, TRUE)), x = rnorm(1500)); d$y <- rbinom(1500, 1, plogis(0.5 * d$x + rnorm(50, 0, 0.5)[d$g] + rnorm(20, 0, 0.5)[d$h])); d$y[d$v == "7"] <- 1
    f <- lapply(c(FALSE, TRUE), function(s) quiet(turboglmm(y ~ x + v + (1 | g) + (1 | h), d, binomial, control = storage(s)))); expect_true(f[[2L]]$spec$prior$soft); expect_same(f, 1e-3, 1e-6); expect_true(all(is.finite(diag(vcov(f[[2L]])))))
})
test_that("the printed summary shows a limited number of coefficients", {
    f <- turboglmm(y ~ x + v + (1 | g), transform(ds, v = factor(rep_len(1:90, n)))); s <- summary(f); expect_equal(nrow(coef(s)), 91L)
    out <- capture.output(print(s)); expect_true(any(grepl("The first 60 of 91 coefficients are shown", out))); expect_false(any(grepl("^v90 ", out))); expect_true(any(grepl("^v90 ", capture.output(print(s, max.coef = Inf)))))
})
test_that("a Cox model asks for an ordinary matrix, which gives a fit", {
    set.seed(5521); n <- 400; d <- data.frame(g = factor(rep(1:40, 10)), time = rexp(n), status = 1); W <- Matrix::sparseMatrix(1:n, rep(1:4, each = 100), x = 1, dims = c(n, 4))[, -1]
    expect_error(turboglmm(survival::Surv(time, status) ~ W + (1 | g), d), "W <- as.matrix\\(W\\)")
    W <- as.matrix(W); expect_length(fixef(suppressMessages(turboglmm(survival::Surv(time, status) ~ W + (1 | g), d))), 3L)
})
