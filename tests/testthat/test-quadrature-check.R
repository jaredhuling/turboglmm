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
