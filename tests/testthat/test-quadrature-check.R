test_that("the automatic check retains the quadrature log likelihood at the Laplace estimates", {
    set.seed(391)
    d <- data.frame(g = gl(40, 60), x = rnorm(2400))
    mu <- exp(0.5 + 0.2 * d$x + rnorm(40, sd = 0.5)[d$g])
    for (fam in list(Gamma("log"), nbinom2())) {
        gamma <- fam$family == "Gamma"
        d$y <- if (gamma) rgamma(nrow(d), 3, rate = 3 / mu) else rnbinom(nrow(d), mu = mu, size = 2)
        fit <- turboglmm(y ~ x + (1 | g), d, fam)
        check <- fit$fit$quadrature_check
        expect_equal(fit$nAGQ, 1L)
        expect_equal(check$points, 4L)
        laplace <- turboglmm(y ~ x + (1 | g), d, fam, nAGQ = 1)
        expect_null(laplace$fit$quadrature_check)
        expect_equal(logLik(fit), logLik(laplace))
        change <- attr(check_laplace(laplace, points = 4), "loglik")
        expect_equal(check$loglik - as.numeric(logLik(fit)), change, tolerance = 1e-6)
        # Integrate each group's likelihood independently on the random intercept scale.
        eta <- fixef(fit)[1] + fixef(fit)[2] * d$x
        sd <- sqrt(VarCorr(fit)$g[1])
        a <- if (gamma) 1 / sigma(fit)^2 else sigma(fit)
        group <- function(i) {
            log_density <- function(b) {
                m <- exp(eta[i] + b)
                ll <- if (gamma) dgamma(d$y[i], a, rate = a / m, log = TRUE) else dnbinom(d$y[i], a, mu = m, log = TRUE)
                sum(ll) + dnorm(b, 0, sd, log = TRUE)
            }
            mode <- optimize(log_density, c(-8, 8), maximum = TRUE)
            scaled <- function(z) vapply(z, function(u) exp(log_density(mode$maximum + u) - mode$objective), 0)
            mode$objective + log(integrate(scaled, -6, 6, rel.tol = 1e-9)$value)
        }
        reference <- sum(vapply(split(seq_len(nrow(d)), d$g), group, 0))
        expect_lt(abs(check$loglik - reference), 0.001)
        expect_null(turboglmm(y ~ x + (1 | g), d, fam, nAGQ = 7)$fit$quadrature_check)
    }
})

test_that("Laplace diagnostics include dispersion, zero inflation and thresholds on their fitted scales", {
    set.seed(141)
    g <- gl(250, 3)
    x <- rnorm(length(g))
    eta <- 0.2 * x + rnorm(250, sd = 1.6)[g]
    d <- data.frame(g, x, y = rpois(length(g), exp(eta)) * rbinom(length(g), 1, 0.9))
    f <- turboglmm(y ~ x + (1 | g), d, poisson, ziformula = ~ 1, nAGQ = 1)
    a <- check_laplace(f)
    expect_false(attr(a, "refitted"))
    expect_equal(a["zi~(Intercept)", "estimate"], unname(fixef(f, "zi")))
    expect_true(is.finite(a["zi~(Intercept)", "change.in.se"]))
    expected <- sprintf("%.2f standard errors", max(abs(a$change.in.se)))
    expect_match(paste(capture.output(print(a)), collapse = " "), expected, fixed = TRUE)
    d$y <- rnbinom(length(g), size = exp(0.5 + 0.2 * x), mu = exp(eta))
    b <- turboglmm(y ~ x + (1 | g), d, nbinom2(), dispformula = ~ x, nAGQ = 1)
    check <- check_laplace(b)
    expect_equal(check[c("disp~(Intercept)", "disp~x"), "estimate"], unname(fixef(b, "disp")))
    expect_true(is.finite(check["disp~x", "change.in.se"]))
    d$y <- cut(eta + rlogis(length(g)), c(-Inf, -1, 1, Inf), labels = letters[1:3], ordered_result = TRUE)
    o <- turboglmm(y ~ x + (1 | g), d, cumulative(), nAGQ = 4)
    z <- check_laplace(o)
    expect_true(attr(z, "refitted"))
    expect_output(print(z), "refitted")
    expect_equal(z[c("threshold~a|b", "threshold~b|c"), "estimate"],
                 unname(fixef(update(o, nAGQ = 1), "threshold")), tolerance = 1e-5)
})

test_that("quadrature counts must be finite positive whole numbers", {
    d <- data.frame(y = rep(0:1, 12), g = gl(6, 4))
    fit <- turboglmm(y ~ 1, d, binomial)
    for (k in list(NA_real_, 0, 1.5, 3.8, Inf, 2^31, c(1, 2))) {
        expect_error(turboglmm(y ~ (1 | g), d, binomial, nAGQ = k), "whole number")
        expect_error(check_laplace(fit, points = k), "whole number")
    }
})
