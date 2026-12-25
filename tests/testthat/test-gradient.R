psi_for <- function(M, border, seed = 7) {
    set.seed(seed)
    s <- turboglmm:::start_values(M$resp, M$offset, M, M$family)
    c(if (!border) s$beta + rnorm(length(s$beta), 0, 0.1), s$theta + rnorm(length(s$theta), 0, 0.15), s$aux + rnorm(length(s$aux), 0, 0.1))
}
check <- function(formula, data, family, ..., tol = 1e-7) {
    M <- make_model(formula, data, family, ...); M$family <- turboglmm:::resolve_family(family, environment())
    for (border in c(FALSE, TRUE)) expect_lt(gradient_error(M, psi_for(M, border), border), tol)
    invisible(M)
}

test_that("gradient is exact for each design and for integrated fixed effects", {
    d <- sim_crossed(); d$y <- rbinom(nrow(d), 1, plogis(d$eta))
    check(y ~ x + z + (1 | a), d, binomial())
    check(y ~ x + (1 + x | a), d, binomial())
    check(y ~ x + (1 + x | a) + (1 | b), d, binomial())
    check(y ~ x + (1 | a) + (1 + x | b) + (1 | t), d, binomial())
    check(y ~ x + (1 | b / t) + (0 + z | b), d, binomial())
    check(y ~ x + (1 + x || a), d, binomial("probit"))
    check(y ~ x + (0 + t | b), d, binomial("cloglog"))
})

test_that("gradient is exact for each covariance structure", {
    d <- sim_crossed(); d$y <- rpois(nrow(d), exp(d$eta))
    for (s in c("us", "diag", "homdiag", "cs", "homcs", "ar1", "hetar1", "toep", "homtoep", "exp", "gau"))
        check(as.formula(sprintf("y ~ x + %s(0 + t | a) + (1 | b)", s)), d, poisson())
    set.seed(5); K <- cov2cor(crossprod(matrix(rnorm(300), 25))); dimnames(K) <- list(levels(d$b), levels(d$b))[c(1, 1)]
    check(y ~ x + (1 | b) + (1 | a), d, poisson(), cov = list(b = K))
})

test_that("gradient is exact for each family", {
    d <- sim_crossed(); n <- nrow(d); mu <- exp(d$eta); set.seed(3)
    f <- y ~ x + (1 | a) + (1 | b)
    d$y <- rnorm(n, d$eta, 0.8); check(f, d, gaussian(), disp = ~ z); check(f, d, t_family())
    d$y <- rgamma(n, 3, scale = mu / 3); check(f, d, Gamma("log")); check(f, d, inverse.gaussian("log"))
    d$y <- rnbinom(n, mu = mu, size = 2); check(f, d, nbinom2(), disp = ~ x); check(f, d, nbinom1())
    d$y <- ifelse(runif(n) < 0.3, 0, d$y)
    check(f, d, nbinom2(), zi = ~ x); check(f, d, poisson(), zi = ~ 1); check(f, d, truncated_nbinom2(), zi = ~ z); check(f, d, truncated_poisson(), zi = ~ 1); check(f, d, truncated_nbinom1(), zi = ~ 1)
    d$y <- ifelse(runif(n) < 0.3, 0, rgamma(n, 2, scale = mu / 2)); check(f, d, tweedie()); check(f, d, Gamma("log"), zi = ~ x)
    d$y <- rbeta(n, 3 * plogis(d$eta), 3 * plogis(-d$eta)); check(f, d, beta_family())
    d$s <- rbinom(n, 6, plogis(d$eta)); d$f <- 6 - d$s; check(cbind(s, f) ~ x + (1 | a) + (1 | b), d, betabinomial())
    d$y <- cut(d$eta + rlogis(n), c(-Inf, -1, 0.5, 2, Inf), labels = 1:4)
    for (l in c("logit", "probit", "cloglog")) check(f, d, cumulative(l))
})

test_that("gradient is exact with penalties", {
    d <- sim_crossed(); d$y <- rbinom(nrow(d), 1, plogis(d$eta))
    check(y ~ x + (1 + x | a) + (1 | b), d, binomial(), prior = turboglmm_prior(beta_sd = 1, avoid_singular = 0.5))
})

test_that("the sparse and dense factorizations agree with a dense reference", {
    set.seed(11); n <- 1200 # nested factors with a large, sparse remainder
    d <- data.frame(x = rnorm(n), s = factor(sample(440, n, TRUE))); d$c <- factor((as.integer(d$s) + 1) %/% 2)
    d$k <- factor(as.integer(d$c) + sample(0:1, n, TRUE)) # each level occurs with few others
    d$y <- rbinom(n, 1, plogis(0.4 * d$x + rnorm(440)[d$s]))
    M <- make_model(y ~ x + (1 | s) + (1 | c) + (1 | k), d, binomial())
    ptr <- turboglmm:::engine_new_cpp(M$data); psi <- c(0.1, 0.3, 0.8, 0.5, 0.6)
    e <- turboglmm:::engine_eval_cpp(ptr, psi, FALSE, TRUE, 1e-18)
    expect_true(e$sparse)
    y <- M$data$y
    ref <- function(border) reference_objective(M, psi[3:5], psi[1:2], function(e) sum(dbinom(y, 1, plogis(e), log = TRUE)), function(e) y - plogis(e), function(e) plogis(e) * plogis(-e), border)
    expect_equal(e$value, ref(FALSE), tolerance = 1e-10)
    expect_lt(gradient_error(M, psi), 1e-6); expect_lt(gradient_error(M, psi[3:5], TRUE), 1e-6)
    skip_on_cran()
    expect_equal(engine_value(ptr, psi[3:5], TRUE), ref(TRUE), tolerance = 1e-10)
})

test_that("results do not depend on the number of threads", {
    d <- sim_crossed(20000, 500, 450, seed = 4); d$y <- rpois(nrow(d), exp(d$eta))
    old <- turboglmm_threads()$threads; on.exit(turboglmm_threads(old))
    M <- make_model(y ~ x + (1 + x | a) + (1 | b), d, poisson()); psi <- c(0.3, 0.4, 0.7, 0.1, 0.3, 0.5)
    r <- lapply(c(1, 2, 4), function(k) { turboglmm_threads(k); turboglmm:::engine_eval_cpp(turboglmm:::engine_new_cpp(M$data), psi, FALSE, TRUE, 1e-12)[1:2] })
    expect_identical(r[[1]], r[[2]]); expect_identical(r[[1]], r[[3]])
})

test_that("the quadrature gradient is exact and sums the scores of the groups", {
    d <- sim_crossed(200, 20, 8); set.seed(2); n <- nrow(d)
    d$b1 <- rbinom(n, 1, plogis(d$eta)); d$nb <- rnbinom(n, mu = exp(d$eta), size = 2); d$o <- cut(d$eta + rlogis(n), c(-Inf, -0.5, 1, Inf), labels = 1:3, ordered_result = TRUE)
    chk <- function(M, psi) for (k in c(1, 4)) {
        p <- turboglmm:::engine_new_cpp(M$data); gh <- turboglmm:::gauss_hermite(k); f <- function(x, g = FALSE) turboglmm:::engine_agq_value_cpp(p, x, gh$node, log(gh$weight), g)
        g <- attr(f(psi, TRUE), "gradient"); h <- 1e-3
        num <- vapply(seq_along(psi), function(j) { e <- replace(0 * psi, j, h); (8 * (f(psi + e) - f(psi - e)) - (f(psi + 2 * e) - f(psi - 2 * e))) / (12 * h) }, 0)
        expect_lt(max(abs(g - num)) / (1 + max(abs(num))), 1e-7)
        expect_equal(-colSums(turboglmm:::engine_scores_cpp(p, psi, gh$node, log(gh$weight))), g, tolerance = 1e-9)
        if (k == 1) { expect_equal(as.numeric(f(psi)), engine_value(p, psi), tolerance = 1e-10); expect_equal(g, engine_grad(p, psi), tolerance = 1e-7) }
    }
    chk(make_model(b1 ~ x + (1 + x | a), d, binomial("probit")), c(0.2, 0.4, 0.8, 0.2, 0.4))
    chk(make_model(nb ~ x + (1 + x | a), d, nbinom2(), zi = ~ x, disp = ~ x), c(0.2, 0.4, 0.8, 0.2, 0.4, 0.5, 0.1, -1, 0.2))
    chk(make_model(o ~ x + (1 | a), d, cumulative()), c(0.4, 0.8, -0.5, 0.3))
})

test_that("reducing the rows of a Gaussian model leaves the likelihood unchanged", {
    set.seed(3); n <- 2000; d <- sim_crossed(n, 20, 4); d$w <- runif(n, 0.5, 2); d$of <- rnorm(n); d$y <- d$eta + d$of + rnorm(n) / sqrt(d$w)
    for (f in list(y ~ x + z + (1 | a), y ~ x + (1 + x | a) + (1 | b))) {
        M <- turboglmm:::engine_of(turboglmm(f, d, weights = w, offset = of))$model
        p1 <- turboglmm:::engine_new_cpp(M$data); p2 <- turboglmm:::engine_new_cpp(M$data, TRUE); expect_lt(turboglmm:::engine_rows_cpp(p2), n / 2)
        th <- c(rep(0.5, sum(M$npar)), 0.1); b <- rep(0.3, ncol(M$data$X))
        for (border in c(FALSE, TRUE)) { x <- if (border) th else c(b, th); expect_equal(engine_value(p1, x, border), engine_value(p2, x, border), tolerance = 1e-12); expect_equal(engine_grad(p1, x, border), engine_grad(p2, x, border), tolerance = 1e-8) }
    }
    # a model for the residual variance cannot be reduced
    M <- turboglmm:::engine_of(turboglmm(y ~ x + (1 | a), d, dispformula = ~ x))$model; expect_equal(turboglmm:::engine_rows_cpp(turboglmm:::engine_new_cpp(M$data, TRUE)), n)
})
