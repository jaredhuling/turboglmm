test_that("units of the covariates do not matter", {
    d <- sim_crossed(600, 40, 15, seed = 5); d$y <- rbinom(600, 1, plogis(d$eta)); d$big <- d$x * 1e6 + 3e8
    a <- turboglmm(y ~ x + (1 + x | a), d, binomial); b <- turboglmm(y ~ big + (1 + big | a), d, binomial)
    expect_equal(a$loglik, b$loglik, tolerance = 1e-9); expect_equal(fixef(b)[["big"]] * 1e6, fixef(a)[["x"]], tolerance = 1e-5)
    expect_equal(fitted(a), fitted(b), tolerance = 1e-6)
})
test_that("linearly dependent columns are dropped", {
    d <- sim_crossed(300); d$y <- rpois(300, exp(d$eta)); d$dup <- 2 * d$x + 1
    expect_message(a <- turboglmm(y ~ x + dup + (1 | a), d, poisson), "dropped"); expect_true(is.na(fixef(a)[["dup"]]))
    expect_equal(a$loglik, turboglmm(y ~ x + (1 | a), d, poisson)$loglik); expect_equal(predict(a, d[1:3, ]), fitted(a)[1:3], ignore_attr = TRUE)
})
test_that("a zero variance is a valid fit", {
    set.seed(1); d <- data.frame(id = factor(rep(1:30, each = 5)), x = rnorm(150)); d$y <- rnorm(150, d$x)
    expect_silent(a <- turboglmm(y ~ x + (1 | id), d)); expect_true(a$singular[[1]]); expect_true(a$REML); expect_equal(a$loglik, as.numeric(logLik(lm(y ~ x, d), REML = TRUE)), tolerance = 1e-8)
    expect_equal(turboglmm(y ~ x + (1 | id), d, REML = FALSE)$loglik, as.numeric(logLik(lm(y ~ x, d))), tolerance = 1e-8)
    expect_match(check_fit(a)$detail[2], "estimated as zero")
    d$y <- rbinom(150, 1, plogis(d$x)); expect_silent(b <- turboglmm(y ~ x + (1 + x | id), d, binomial)); expect_gte(b$loglik, as.numeric(logLik(glm(y ~ x, binomial, d))) - 1e-6)
})
test_that("separation is reported and a penalty gives finite estimates", {
    set.seed(5); d <- data.frame(id = factor(rep(1:50, each = 20)), x = rnorm(1000)); d$y <- rbinom(1000, 1, plogis(d$x + 0.7 * rnorm(50)[d$id])); d$sep <- as.numeric(d$y == 1 & d$x > 0)
    ctl <- turboglmm_control(separation = "warn")
    expect_warning(a <- turboglmm(y ~ sep + (1 | id), d, binomial, control = ctl), "extremely large"); g <- check_fit(a); expect_equal(g$status[g$check == "separation"], "problem")
    expect_lt(sqrt(vcov(a)[1, 1]), 1) # the intercept is unaffected
    b <- turboglmm(y ~ sep + (1 | id), d, binomial, prior = turboglmm_prior(2.5)); expect_lt(abs(fixef(b)[["sep"]]), 15); expect_true(b$fit$converged)
    expect_message(p <- turboglmm(y ~ sep + (1 | id), d, binomial), "separation"); expect_lt(abs(fixef(p)[["sep"]]), 15); expect_true(p$fit$converged); expect_lt(p$loglik, a$loglik)
    # likelihood ratio tests use the unpenalized likelihood
    z <- turboglmm(y ~ 1 + (1 | id), d, binomial); expect_message(t <- anova(z, p), "without the penalty"); expect_equal(t$Chisq[2], 2 * (a$loglik - z$loglik), tolerance = 1e-3)
})
test_that("quadrature is chosen when the Laplace approximation is poor", {
    set.seed(4); d <- data.frame(id = factor(rep(1:300, each = 2)), x = rnorm(600)); d$y <- rbinom(600, 1, plogis(4 * rnorm(300)[d$id] + d$x))
    a <- turboglmm(y ~ x + (1 | id), d, binomial); expect_gt(max(abs(check_laplace(a)$change.in.se)), 0.5)
    b <- turboglmm(y ~ x + (1 | id), d, binomial, nAGQ = "auto"); r <- turboglmm(y ~ x + (1 | id), d, binomial, nAGQ = 31); expect_gt(b$nAGQ, 1)
    expect_lt(max(abs(c(fixef(b), b$varpar) - c(fixef(r), r$varpar)) / c(sqrt(diag(vcov(r))), sqrt(diag(r$vcov_varpar)))), 0.1)
})
test_that("the second-order Laplace term is correct", {
    set.seed(2); d <- data.frame(id = factor(rep(1:100, each = 8)), x = rnorm(800)); d$y <- rbinom(800, 1, plogis(0.6 * rnorm(100)[d$id] + d$x))
    M <- make_model(y ~ x + (1 + x | id), d, binomial()); p <- turboglmm:::engine_new_cpp(M$data); psi <- c(0, 1, 0.5, 0.05, 0.3); gh <- turboglmm:::gauss_hermite(15)
    err <- turboglmm:::engine_agq_value_cpp(p, psi, gh$node, log(gh$weight)) - engine_value(p, psi); cr <- turboglmm:::engine_correction_cpp(p, matrix(psi), matrix(0, 0, 0))
    expect_lt(abs(-err - cr), 0.05 * abs(err))
    # crossed factors: the simulated part against the exact dense expression
    dd <- sim_crossed(250, 15, 10, seed = 3); dd$y <- rbinom(250, 1, plogis(1.3 * dd$eta)); M <- make_model(y ~ x + (1 | a) + (1 | b), dd, binomial()); p <- turboglmm:::engine_new_cpp(M$data); psi <- c(0.2, 0.4, 1.1, 0.9)
    D <- M$data; TT <- matrix(0, 250, 25); TT[cbind(1:250, D$factors[[1]]$lev + 1)] <- D$factors[[1]]$Z[, 1] * psi[3]; TT[cbind(1:250, D$factors[[1]]$m + D$factors[[2]]$lev + 1)] <- D$factors[[2]]$Z[, 1] * psi[4]
    u <- rep(0, 25); for (i in 1:50) { m <- plogis(drop(D$X %*% psi[1:2] + TT %*% u)); H <- crossprod(TT, m * (1 - m) * TT) + diag(25); u <- u + drop(solve(H, crossprod(TT, D$y - m) - u)) }
    w <- m * (1 - m); k3 <- w * (1 - 2 * m); k4 <- w * (1 - 6 * w); S <- TT %*% solve(H, t(TT)); v <- crossprod(TT, k3 * diag(S))
    exact <- -sum(k4 * diag(S)^2) / 8 + sum(v * solve(H, v)) / 8 + sum(outer(k3, k3) * S^3) / 12
    set.seed(1); expect_equal(turboglmm:::engine_correction_cpp(p, matrix(psi), matrix(rnorm(25 * 20000), 25)), exact, tolerance = 0.01)
})
test_that("errors say what to do", {
    d <- sim_crossed(100); d$y <- rpois(100, 2); d$one <- 1; d$o <- factor(1:100)
    expect_error(turboglmm(y ~ x + (1 | nope), d, poisson), "nope"); expect_error(turboglmm(y ~ x + (1 | one), d, poisson), "only one level")
    expect_error(turboglmm(y ~ x + (1 | a), d, Gamma("log")), "positive"); expect_error(turboglmm(eta ~ x + (1 | a), d, poisson), "nonnegative|whole-number")
    expect_error(turboglmm(eta ~ x + (1 | o), d), "level for every observation"); expect_error(turboglmm(y ~ x + (1 | a), d, quasipoisson), "nbinom2")
    expect_error(turboglmm(y ~ x + (1 | a) + (1 | b), d, poisson, nAGQ = 5), "one grouping factor")
})
test_that("fits with a correlation of 1 or -1 converge in rotated coordinates", {
    # the smallest variance is that of the first coefficient, and the correlation is -1
    found <- 0L
    for (seed in 1:12) {
        set.seed(seed); d <- data.frame(id = factor(rep(1:15, each = 20)), x = rnorm(300)); u <- rnorm(15); d$y <- rbinom(300, 1, plogis(-0.5 + 0.5 * d$x + 0.35 * u[d$id] * d$x))
        expect_silent(a <- turboglmm(y ~ x + (1 + x | id), d, binomial)); expect_true(a$fit$converged)
        M <- turboglmm:::engine_of(a)$model; if (is.null(M$rotation)) next
        found <- found + 1L
        f <- tempfile(); saveRDS(a, f); r <- readRDS(f)
        # saved fits rebuild the same coordinates
        expect_equal(predict(r, d[1:5, ], se.fit = TRUE), predict(a, d[1:5, ], se.fit = TRUE), tolerance = 1e-6)
        expect_equal(refit_response(r, d$y)$loglik, a$loglik, tolerance = 1e-7); expect_equal(update(a, start = a)$loglik, a$loglik, tolerance = 1e-7)
        S <- turboglmm:::term_cov(M, a$internal$theta)[[1]]; expect_equal(S, a$Sigma[[1]], ignore_attr = TRUE)
    }
    # rotating at any point leaves the likelihood unchanged, also when repeated
    M <- turboglmm:::engine_of(a)$model; th <- c(0.02, 0.4, 0.1); b <- c(0.1, 0.2); v <- engine_value(turboglmm:::engine_new_cpp(M$data), c(b, th))
    for (k in 1:2) { e <- turboglmm:::eigen_rotation(M, th); M <- turboglmm:::rotate_terms(M, e$rotation); th <- e$theta + c(0, 0.1, 0) * (k == 1)
        if (k == 1) { expect_equal(engine_value(turboglmm:::engine_new_cpp(M$data), c(b, e$theta)), v); v <- engine_value(turboglmm:::engine_new_cpp(M$data), c(b, th)) } else expect_equal(engine_value(turboglmm:::engine_new_cpp(M$data), c(b, th)), v) }
    expect_equal(M$rotation[[1]] %*% t(M$rotation[[1]]), diag(2))
    expect_gt(found, 0) # otherwise the checks above did not run
})
test_that("quadrature leaves the saddle point at a covariance matrix of rank one", {
    # the Laplace estimate has rank one here; the quadrature estimate does not
    set.seed(4); m <- 5000; d <- data.frame(id = factor(rep(1:m, each = 5)), x = rnorm(m * 5)); e <- rnorm(m)[d$id] + d$x * 0.5; d$y <- rbinom(m * 5, 1, plogis(e))
    l <- turboglmm(y ~ x + (1 + x | id), d, binomial, nAGQ = 1); expect_true(l$singular[[1]])
    a <- turboglmm(y ~ x + (1 + x | id), d, binomial); expect_gt(a$nAGQ, 1); expect_true(a$fit$converged); expect_false(a$singular[[1]]); expect_gt(a$fit$min_curvature, 0)
    # value found independently by the Rust engine of P. Lenartowicz with 25 points
    b <- turboglmm(y ~ x + (1 + x | id), d, binomial, nAGQ = 13); expect_equal(b$loglik, -16225.3583, tolerance = 2e-7)
})
test_that("the check of the next quadrature order sees negative curvature", {
    f <- function(s) turboglmm:::approx_shift(function(p) (p[1]^2 + s * p[2]^2) / 2, c(0, 0), diag(2))
    expect_true(f(-1)$saddle); expect_false(f(1)$saddle); expect_equal(f(-1)$shift, c(0, 0)) # the gradient alone shows nothing
})
test_that("starting values from a subset of large data lead to the same fit", {
    skip_on_cran(); set.seed(8); n <- 120000; g <- sample(3000, n, TRUE); d <- data.frame(x = rnorm(n), id = factor(g), h = factor(sample(20, n, TRUE))); e <- 0.3 * d$x + 0.7 * rnorm(3000)[g]
    d$y <- rnorm(n, e); d$b <- rbinom(n, 1, plogis(e)); d$c <- rnbinom(n, mu = exp(e), size = 2)
    for (f in list(list(y ~ x + (1 | id) + (1 | h), gaussian()), list(b ~ x + (1 | id), binomial()), list(c ~ x + (1 | id), nbinom2()))) {
        a <- turboglmm(f[[1]], d, f[[2]], nAGQ = 1); s <- update(a, start = a); expect_true(a$fit$converged); expect_equal(a$loglik, s$loglik, tolerance = 1e-10); expect_lt(a$fit$starts, 2)
    }
})
test_that("the penalty for separation reproduces published estimates", {
    # Culcita data, Tables 1 and 2 of Sterzinger and Kosmidis (2023)
    Y <- list(none = "1111111111111111111", crabs = "00000000111111111111", shrimp = "00000000011111111111", both = "00000000000111111111"); Y$none <- "0111111111111111111"
    d <- do.call(rbind, lapply(names(Y), function(t) { y <- as.numeric(strsplit(Y[[t]], "")[[1]]); data.frame(trt = t, block = rep(1:10, each = 2)[seq_along(y)], y = y) })); d$trt <- factor(d$trt, levels = names(Y))
    a <- turboglmm(y ~ trt + (1 | block), d, binomial, nAGQ = 100, prior = turboglmm_prior(soft = TRUE)); expect_equal(nrow(d), 79)
    expect_lt(max(abs(fixef(a) - c(8.05, -6.90, -7.87, -9.64))), 0.015); expect_lt(max(abs(sqrt(diag(vcov(a))) - c(3.21, 3.00, 3.26, 3.61))), 0.015)
    expect_equal(a$varpar[[1]], 1.72, tolerance = 0.005); expect_equal(sqrt(a$vcov_varpar[1]), 0.44, tolerance = 0.01)
    d$trt <- relevel(d$trt, "both"); b <- update(a); expect_lt(max(abs(fixef(b) - c(-1.59, 9.63, 2.74, 1.77))), 0.015); expect_equal(a$loglik, b$loglik, tolerance = 1e-6)
    expect_error(turboglmm(y ~ trt + (1 | block), d, poisson, prior = turboglmm_prior(soft = TRUE)), "binomial")
})
test_that("infinite estimates are detected from flat directions of the likelihood", {
    # one rare category with no successes: a large raw coefficient but moderate rotated ones
    set.seed(9); d <- data.frame(a = factor(rep(1:10, 8)), x = rnorm(80), z = c(1, rep(0, 79))); d$y <- rbinom(80, 1, plogis(d$x)); d$y[1] <- 0
    expect_message(m <- turboglmm(y ~ x + z + (1 | a), d, binomial), "separation"); expect_lt(abs(fixef(m)[["z"]]), 10)
    d$k <- rpois(80, exp(1 + 0.3 * d$x)); d$z <- as.numeric(seq_len(80) <= 5); d$k[1:5] <- 0
    expect_warning(p <- turboglmm(k ~ x + z + (1 | a), d, poisson), "every count is zero"); expect_equal(check_fit(p)$status[check_fit(p)$check == "separation"], "problem")
    q <- turboglmm(k ~ x + z + (1 | a), d, poisson, prior = turboglmm_prior(beta_sd = 2.5)); expect_lt(sqrt(vcov(q)["z", "z"]), 10)
})
test_that("crossed models that need too much memory stop before allocating it", {
    skip_on_cran()
    set.seed(8); n <- 6000; d <- data.frame(a = factor(sample(1500, n, TRUE)), b = factor(sample(1500, n, TRUE)), x = rnorm(n)); d$y <- rpois(n, 2)
    old <- options(turboglmm.memory_gb = 0.001); on.exit(options(old)); expect_error(turboglmm(y ~ x + (1 | a) + (1 | b), d, poisson, control = turboglmm_control(solver = "direct")), "allowed")
    expect_true(turboglmm(y ~ x + (1 | a) + (1 | b), d, poisson)$fit$iterative) # chosen automatically
    options(old); m <- turboglmm(y ~ x + (1 | a) + (1 | b), d, poisson, nAGQ = 1); expect_true(m$fit$converged)
    options(turboglmm.memory_gb = 0.05); s <- turboglmm(y ~ x + (1 | a) + (1 | b), d, poisson, nAGQ = 1); expect_equal(logLik(s), logLik(m), tolerance = 1e-8) # sparse or dense, the result is the same
})
test_that("starting values work with a very large number of levels", {
    skip_on_cran(); set.seed(9); n <- 150000; d <- data.frame(id = factor(rep_len(1:75000, n)), x = rnorm(n)); d$y <- rpois(n, exp(0.5 + rnorm(75000, sd = 0.4)[d$id]))
    m <- turboglmm(y ~ x + (1 | id), d, poisson, nAGQ = 1); expect_true(m$fit$converged); expect_equal(exp(m$varpar[[1]]), 0.4, tolerance = 0.05)
})
