# Data sets with several maxima of the Laplace log likelihood, found with bench/robustness.R (development seeds).
small_data <- function(seed) {
    set.seed(seed)
    n <- sample(c(40, 80, 200, 500), 1); q1 <- sample(c(5, 10, 30), 1); q2 <- sample(c(4, 8, 20), 1); sds <- sample(c(0, 0.2, 0.7, 2), 3, TRUE)
    d <- data.frame(x = rnorm(n) * 10^sample(-2:3, 1), z = rbinom(n, 1, sample(c(0.05, 0.5), 1)), a = factor(sample(q1, n, TRUE)), b = factor(sample(q2, n, TRUE)))
    eta <- sample(c(-3, -1, 0), 1) + scale(d$x)[, 1] * sample(c(0, 0.5, 1.5), 1) + rnorm(q1, 0, sds[1])[d$a] + rnorm(q1, 0, sds[2])[d$a] * scale(d$x)[, 1] + rnorm(q2, 0, sds[3])[d$b]
    fam <- sample(c("binomial", "poisson"), 1); d$y <- if (fam == "binomial") rbinom(n, 1, plogis(eta)) else rpois(n, exp(pmin(eta, 6)))
    list(d = d, fam = fam, f = list(y ~ x + z + (1 | a), y ~ x + z + (1 | a) + (1 | b), y ~ x + z + (1 + x | a) + (1 | b))[[sample(3, 1)]])
}
laplace_fit <- function(o) suppressMessages(suppressWarnings(turboglmm(o$f, o$d, o$fam, nAGQ = 1, control = turboglmm_control(separation = "warn"))))
test_that("small data sets are fitted from several starting values", {
    skip_on_cran() # which maximum is found first can depend on the platform
    best <- c("201491" = -4.611552, "203006" = -11.401634, "202719" = -22.729444, "203043" = -599.556379)
    for (s in names(best)) { a <- laplace_fit(small_data(as.integer(s))); expect_true(a$fit$converged); expect_gt(as.numeric(logLik(a)), best[[s]] - 1e-3) }
})
test_that("an ordinary maximum is preferred to one with an extreme standard deviation", {
    skip_on_cran()
    o <- small_data(200839); a <- laplace_fit(o); expect_true(a$fit$converged); expect_equal(as.numeric(logLik(a)), -16.50963, tolerance = 1e-5)
    expect_lt(max(sqrt(diag(a$Sigma[[1]])) * c(1, sd(o$d$x))[seq_len(nrow(a$Sigma[[1]]))]), 20)
})
