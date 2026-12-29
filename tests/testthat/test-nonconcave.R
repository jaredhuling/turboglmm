# Families and links whose log density is not concave in the linear predictor: the Laplace approximation can go to
# infinity (see smallest_pivot() in engine.h), and starting values need care.
rate_data <- function(seed = 311, m = 12, k = 8) {
    set.seed(seed); d <- data.frame(id = gl(m, k), x = runif(m * k)); u <- rnorm(m, sd = 0.3)
    d$y <- rgamma(m * k, 4, rate = 4 / pmax(2 + d$x + u[d$id], 0.1)); d
}

test_that("a Gamma model with the identity link does not depend on the unit of the response", {
    d <- rate_data(); d$z <- 1e5 * d$y; k <- nrow(d) * log(1e5)
    a <- turboglmm(y ~ x + (1 | id), d, Gamma("identity")); expect_silent(b <- turboglmm(z ~ x + (1 | id), d, Gamma("identity")))
    expect_true(a$fit$converged && b$fit$converged); expect_equal(fixef(b) / 1e5, fixef(a), tolerance = 1e-5); expect_equal(as.numeric(logLik(b)) + k, as.numeric(logLik(a)), tolerance = 1e-6)
})

test_that("a variance is not lost when the response has large units, as with times in milliseconds", {
    skip_on_cran()
    d <- rate_data(312, 20, 10); d$t <- 2 + d$x + rnorm(20, sd = 0.5)[d$id] + 0.5 * rt(200, 5)
    for (family in list(Gamma("identity"), lognormal("identity"), inverse.gaussian("identity"), Gamma("inverse"), t_family())) {
        y <- if (family$family == "t") d$t else d$y; d$small <- y; d$large <- 1e4 * y
        a <- turboglmm(small ~ x + (1 | id), d, family); expect_silent(b <- turboglmm(large ~ x + (1 | id), d, family))
        expect_true(a$fit$converged && b$fit$converged); expect_equal(as.numeric(logLik(b)) + 200 * log(1e4), as.numeric(logLik(a)), tolerance = 1e-7)
        k <- if (family$link == "inverse") 1e-4 else 1e4; expect_equal(1 + unname(exp(b$varpar)) / k, 1 + unname(exp(a$varpar)), tolerance = 1e-3); expect_identical(b$singular, a$singular) # the variance can be zero
    }
})

test_that("a fit is found when the coefficients of the model without random effects give a negative mean", {
    set.seed(315); d <- data.frame(id = gl(8, 6), x = runif(48)^3); d$y <- rgamma(48, 0.7, rate = 0.7 / (0.01 + 3 * d$x))
    a <- turboglmm(y ~ x + (1 | id), d, Gamma("identity"), nAGQ = 1); expect_true(a$fit$converged); expect_gt(min(fitted(a)), 0)
})

test_that("noisy data with a log link give the same fit for every order of the rows", {
    skip_on_cran()
    for (seed in 321:326) {
        set.seed(seed); d <- data.frame(id = gl(40, 4), x = rnorm(160)); u <- rnorm(40, sd = 1.2); d$y <- rnorm(160, exp(-1 + 0.4 * d$x + u[d$id]), 0.7)
        a <- suppressWarnings(turboglmm(y ~ x + (1 | id), d, gaussian("log"))); b <- suppressWarnings(turboglmm(y ~ x + (1 | id), d[sample(160), ], gaussian("log")))
        expect_true(a$fit$converged); expect_equal(as.numeric(logLik(a)), as.numeric(logLik(b)), tolerance = 1e-6)
    }
})

test_that("an exposure that was not transformed to its logarithm gives a warning", {
    set.seed(331); d <- data.frame(id = gl(8, 5), effort = runif(40, 8000, 9900)); d$y <- rpois(40, 3)
    expect_warning(tryCatch(turboglmm(y ~ 1 + (1 | id) + offset(effort), d, poisson()), error = function(e) NULL), "offset(log(x))", fixed = TRUE)
    expect_silent(turboglmm(y ~ 1 + (1 | id) + offset(log(effort)), d, poisson()))
})
