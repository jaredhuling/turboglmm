test_that("check_laplace() predicts the corrected fit and prints standard deviations on their original scale", {
    set.seed(9200007); d <- data.frame(a = factor(sample(50, 200, TRUE)), b = factor(sample(30, 200, TRUE)), x = rnorm(200)); d$y <- rbinom(200, 1, plogis(0.5 * d$x + rnorm(50)[d$a] + rnorm(30)[d$b]))
    f <- turboglmm(y ~ x + (1 | a) + (1 | b), d, binomial); k <- check_laplace(f)
    # maximum of the exact likelihood, computed in bench/study/accuracy_crossed.R
    expect_lt(max(abs(k$corrected - c(-0.571, 0.087, 0.378, 0.257))), 0.05)
    out <- capture.output(print(k)); expect_match(out, "1.2469", all = FALSE); expect_match(out, "correct_laplace\\(\\)", all = FALSE)
})
test_that("check_laplace() gives no prediction for a variance of zero", {
    set.seed(9e6 + 2e5 + 158); d <- data.frame(a = factor(sample(50, 200, TRUE)), b = factor(sample(30, 200, TRUE)), x = rnorm(200)); d$y <- rbinom(200, 1, plogis(0.5 * d$x + rnorm(50)[d$a] + rnorm(30)[d$b]))
    f <- suppressMessages(turboglmm(y ~ x + (1 | a) + (1 | b), d, binomial)); expect_true(any(f$singular)); k <- check_laplace(f)
    expect_equal(is.na(k$corrected), c(FALSE, FALSE, FALSE, TRUE)); expect_output(print(k), "No prediction")
})

test_that("missing standard errors cannot give a favorable assessment of the approximation", {
    d <- data.frame(g = gl(6, 8), y = rep(c(1:4, 9, 13), each = 8))
    f <- turboglmm(y ~ 1 + (1 | g), d, poisson(), nAGQ = 1)
    f$vcov[] <- f$vcov_varpar[] <- NA_real_
    expect_output(print(check_laplace(f)), "could not be assessed")
    z <- check_fit(f)
    expect_equal(z$status[z$check == "Laplace approximation"], "note")
})
