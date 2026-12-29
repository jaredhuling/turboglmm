# With a square-root link, the conditional distribution of a random effect can have several modes. A search that may cross
# a predictor of zero left one group at a mode far below the highest one, from which quadrature then started.
test_that("quadrature uses the highest mode of each group with a square-root link", {
    set.seed(32000000L + 104729L * 44L + 93L); id <- factor(rep(1:50, each = 20)); x1 <- rnorm(1000); x2 <- rnorm(1000)
    d <- data.frame(id, x1, x2, y = rpois(1000, pmax(1.2 + 0.4 * x1 - 0.3 * x2 + rnorm(50, sd = 0.4)[id], 0)^2))
    a <- turboglmm(y ~ x1 + x2 + (1 | id), d, poisson("sqrt"), nAGQ = 1); b <- turboglmm(y ~ x1 + x2 + (1 | id), d, poisson("sqrt"), nAGQ = 25)
    u <- seq(-8, 8, length.out = 801); e <- outer(drop(model.matrix(~ x1 + x2, d) %*% fixef(b)), exp(b$varpar[[1]]) * u, "+")
    l <- rowsum(matrix(dpois(d$y, e^2, log = TRUE), nrow(e)), d$id) + rep(dnorm(u, log = TRUE) + log(u[2] - u[1]), each = 50); h <- apply(l, 1, max)
    expect_equal(b$loglik, sum(h + log(rowSums(exp(l - h)))), tolerance = 1e-5); expect_lt(abs(a$loglik - b$loglik), 5)
    expect_gt(min(ranef(a)$id[[1]]), -1.3)
})
