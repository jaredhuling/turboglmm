# Links for which the mean reaches a limit at a finite value of the linear predictor.
limited_data <- function(type, seed = 9003) {
    set.seed(seed); m <- 50; k <- 20; n <- m * k; d <- data.frame(id = factor(rep(seq_len(m), each = k)))
    if (type == "count") { d$x1 <- runif(n); d$x2 <- runif(n); d$mu <- pmax(1.2 + 2 * d$x1 - 1.6 * d$x2 + rnorm(m, sd = 0.4)[d$id], 0); d$y <- rpois(n, d$mu); d$z <- rnbinom(n, mu = d$mu, size = 2) }
    else if (type == "risk") { d$x1 <- rnorm(n); d$x2 <- rbinom(n, 1, 0.5); d$y <- rbinom(n, 1, pmin(exp(-1.1 + 0.35 * d$x1 + 0.4 * d$x2 + rnorm(m, sd = 0.3)[d$id]), 1)) }
    else { d$x1 <- rnorm(n); d$x2 <- rnorm(n); d$y <- rpois(n, (1.2 + 0.4 * d$x1 - 0.3 * d$x2 + rnorm(m, sd = 0.4)[d$id])^2) }
    d
}
f <- y ~ x1 + x2 + (1 | id)

test_that("counts with an identity link are fitted, and the mean stays positive", {
    d <- limited_data("count")
    expect_silent(a <- turboglmm(f, d, poisson("identity"))); expect_true(a$fit$converged)
    expect_lt(max(abs(fixef(a) - c(1.2, 2, -1.6))), 0.4)
    expect_lt(min(predict(a, type = "link")), 0); expect_gte(min(fitted(a)), 0); expect_true(all(is.finite(residuals(a))))
    expect_equal(as.numeric(predict(a, type = "response")), as.numeric(fitted(a)))
    big <- predict(a, type = "link") > 1; expect_equal(as.numeric(fitted(a))[big], as.numeric(predict(a, type = "link"))[big], tolerance = 1e-4)
    expect_true(all(is.finite(simulate(a, 1, seed = 1)[[1]])))
    # the log likelihood by integration over a grid
    w <- 0.05 * mean(d$y); u <- seq(-8, 8, length.out = 2001); s <- attr(VarCorr(a)$id, "stddev")[[1]]
    e <- outer(drop(model.matrix(~ x1 + x2, d) %*% fixef(a)), s * u, "+"); mu <- w * ifelse(e > 30 * w, e / w, log1p(exp(pmin(e / w, 30))))
    g <- rowsum(dpois(d$y, mu, log = TRUE), d$id); ll <- sum(log(drop(exp(g) %*% (dnorm(u) * (u[2] - u[1])))))
    expect_equal(as.numeric(logLik(a)), ll, tolerance = 1e-4)
    expect_silent(b <- turboglmm(update(f, z ~ .), d, nbinom2("identity"))); expect_lt(max(abs(fixef(b) - c(1.2, 2, -1.6))), 0.5)
    expect_equal(as.numeric(logLik(refit_response(a, d$y))), as.numeric(logLik(a)), tolerance = 1e-7)
    if (requireNamespace("lme4", quietly = TRUE))
        expect_equal(as.numeric(logLik(lme4::refit(a, d$y))), as.numeric(logLik(a)), tolerance = 1e-7)
})

test_that("a binomial model with a log link is fitted, and probabilities stay below 1", {
    d <- limited_data("risk")
    expect_silent(a <- turboglmm(f, d, binomial("log"))); expect_true(a$fit$converged)
    expect_lt(max(abs(fixef(a) - c(-1.1, 0.35, 0.4))), 0.25)
    expect_lte(max(fitted(a)), 1); expect_lt(max(predict(a, data.frame(x1 = 9, x2 = 1, id = "new"), type = "response", allow.new.levels = TRUE)), 1 + 1e-12)
})

test_that("the square-root link allows linear predictors of either sign", {
    d <- limited_data("root")
    expect_silent(a <- turboglmm(f, d, poisson("sqrt"))); expect_true(a$fit$converged); expect_lt(min(a$linear.predictors), 0)
    expect_lt(max(abs(fixef(a) - c(1.2, 0.4, -0.3))), 0.2)
})

test_that("a square-root link does not lead to a mirrored solution", {
    skip_on_cran()
    set.seed(931); d <- data.frame(a = gl(60, 10), b = factor(sample(4, 600, TRUE)), x = rnorm(600))
    d$y <- rnbinom(600, mu = (1.7 + 0.15 * d$x + rnorm(4, sd = 0.35)[d$b])^2, size = 0.6)
    m <- turboglmm(y ~ x + (1 | a) + (1 | b), d, nbinom2("sqrt")); expect_true(m$fit$converged)
    expect_gt(fixef(m)[[1]], 1); expect_gt(mean(m$linear.predictors > 0), 0.95)
    expect_equal(as.numeric(logLik(m)), as.numeric(logLik(turboglmm(y ~ x + (1 | a) + (1 | b), d[600:1, ], nbinom2("sqrt")))), tolerance = 1e-7)
})

test_that("quadrature with a square-root link is centered at the highest mode of each group", {
    skip_on_cran()
    for (i in c(9, 14)) {
        set.seed(1 + 104729L * i + 31L * 3L); d <- data.frame(id = factor(rep(1:50, each = 20)), x1 = rnorm(1000), x2 = rnorm(1000))
        d$y <- rpois(1000, pmax(1.2 + 0.4 * d$x1 - 0.3 * d$x2 + rnorm(50, sd = 0.4)[d$id], 0)^2)
        l <- vapply(list(1, 5, 25, "auto"), function(q) as.numeric(logLik(turboglmm(y ~ x1 + x2 + (1 | id), d, poisson("sqrt"), nAGQ = q))), 0); expect_lt(diff(range(l)), 1)
    }
})
test_that("a parameter about which the data contain no information does not affect the standard errors of the others", {
    # the curvature of the last parameter is zero, but rounding error leaves a value in its row
    H <- diag(c(48.56, 48.56, 10.96, 0)); H[1, 2] <- H[2, 1] <- 1.44; H[3, 4] <- H[4, 3] <- 1.3e-12; f <- turboglmm:::safe_inverse
    V <- f(H); expect_equal(V[1:3, 1:3], solve(H[1:3, 1:3])); expect_true(is.finite(V[4, 4]) && V[4, 4] > 1e8); expect_equal(V[4, 1:3], c(0, 0, 0))
    expect_true(all(is.finite(f(matrix(0, 1, 1))))); H <- crossprod(matrix(c(2, 1, 0, 1, 3, 1, 0, 1, 1e-4), 3)); expect_equal(f(H), solve(H), tolerance = 1e-6)
    # beta-binomial and binomial models are the same with one trial per observation
    set.seed(4); d <- data.frame(g = gl(20, 10), x = rep(0:1, each = 100)); worst <- 0
    for (i in 1:20) {
        d$y <- rbinom(200, 1, plogis(-0.4 + 0.5 * d$x + rnorm(20, 0, 0.3)[d$g])); a <- turboglmm(y ~ x + (1 | g), d, betabinomial()); b <- turboglmm(y ~ x + (1 | g), d, binomial())
        expect_equal(as.numeric(logLik(a)), as.numeric(logLik(b)), tolerance = 1e-3); expect_true(all(is.finite(vcov(a)))); if (b$Sigma[[1L]][1L] > 1e-6) worst <- max(worst, abs(sqrt(diag(vcov(a)) / diag(vcov(b))) - 1))
    }
    expect_lt(worst, 0.1)
})
