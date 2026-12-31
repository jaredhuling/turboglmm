test_that("the selected Poisson smooth satisfies the random intercept score equations", {
    skip_if_not_installed("mgcv")
    s <- mgcv::s
    # Issue #4. The last start can leave the engine far from the selected mode.
    set.seed(1)
    x <- rnorm(200)
    g <- factor(sample(10, 200, TRUE))
    y <- rpois(200, exp(1 + 0.8 * sin(2 * x) + rnorm(10, sd = 0.7)[g]))
    f <- turboglmm(y ~ s(x) + (1 | g), data.frame(y, x, g), poisson())
    b <- ranef(f)$g[[1L]]
    expect_true(f$fit$converged)
    expect_lt(max(abs(b - f$Sigma$g[1L] * drop(rowsum(y - fitted(f), g)))), 1e-6)
    r <- refit_response(f, y)
    expect_lt(abs(f$loglik - r$loglik), 1e-5)
    expect_lt(max(abs(predict(f, type = "link") - predict(r, type = "link"))), 1e-3)
    expect_equal(f$condvar$g, r$condvar$g, tolerance = 1e-4)
})

test_that("a finite alternative mode cannot replace the selected square-root Poisson mode", {
    set.seed(31)
    x <- rnorm(200)
    g <- factor(sample(10, 200, TRUE))
    y <- rpois(200, (1 + 0.8 * sin(2 * x) + rnorm(10, sd = 0.7)[g])^2)
    f <- turboglmm(y ~ x + (1 | g), data.frame(y, x, g), poisson("sqrt"), nAGQ = 1)
    # Reconstruct the Laplace likelihood from the returned conditional estimates.
    mu <- predict(f, type = "link")^2
    v <- f$Sigma$g[1L]
    h <- 1 + 2 * v * rowsum(1 + ifelse(y > 0, y / mu, 0), g)
    ll <- sum(dpois(y, mu, log = TRUE)) - (sum(f$internal$u^2) + sum(log(h))) / 2
    expect_lt(abs(ll - as.numeric(logLik(f))), 1e-6)
    expect_equal(as.numeric(f$condvar$g), as.numeric(v / h), tolerance = 1e-7)
    expect_gte(refit_response(f, y)$loglik, ll - 1e-5)
})

test_that("a failed final mode search retries from zero or stops before returning results", {
    d <- data.frame(g = gl(6, 8), y = rep(c(1:4, 9, 13), each = 8))
    f <- turboglmm(y ~ 1 + (1 | g), d, poisson(), nAGQ = 1)
    ptr <- engine_of(f)$ptr
    it <- f$internal
    engine_set_state_cpp(ptr, rep(100, 6), it$beta)
    st <- engine_state_cpp(ptr, it$psi, FALSE)
    expect_equal(st$value, -f$loglik, tolerance = 1e-9)
    expect_equal(st$u, it$u, tolerance = 1e-8)
    expect_equal(st$eta, as.numeric(predict(f, type = "link")), tolerance = 1e-8)
    expect_error(engine_state_cpp(ptr, replace(it$psi, 1L, 1000), FALSE), "could not be evaluated")

    # A finite likelihood from a different mode must also fail the final check.
    r <- list(psi = it$psi, mode = it$u, converged = TRUE, value = 1 - f$loglik)
    expect_error(make_fit(engine_of(f)$model, f$spec, f$frame, f$call, f$formula,
                          FALSE, 1L, r, ptr, f$control, 1L), "do not reproduce")
})

test_that("a refit can retain a zero variance or move away from it on new data", {
    skip_if_not_installed("mgcv")
    s <- mgcv::s
    set.seed(80)
    x <- rnorm(200)
    g <- factor(sample(10, 200, TRUE))
    y <- rbinom(200, 1, plogis(1 + 0.8 * sin(2 * x) + rnorm(10, sd = 0.7)[g]))
    f <- turboglmm(y ~ s(x) + (1 | g), data.frame(y, x, g), binomial())
    r <- refit_response(f, y)
    expect_gte(r$loglik, f$loglik - 1e-5)
    z <- rbinom(200, 1, plogis(4 * sin(2 * x) + rnorm(10)[g]))
    changed <- refit_response(f, z)
    expect_gt(cor(predict(changed, type = "link"), sin(2 * x)), 0.7)
})
