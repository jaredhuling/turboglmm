test_that("Wald intervals are not given for parameters of a singular covariance matrix", {
    set.seed(1); d <- data.frame(id = factor(rep(1:30, each = 5)), b = factor(rep(1:10, 15)), x = rnorm(150)); d$y <- rnorm(150, d$x)
    f <- turboglmm(y ~ x + (1 | id), d); expect_true(f$singular[[1]])
    expect_message(z <- confint(f, component = "varpar"), "profile"); expect_true(all(is.na(z))); expect_equal(dim(z), c(1L, 2L))
    expect_silent(z <- confint(f)); expect_true(all(is.finite(z)))
    expect_message(z <- confint(f, component = "all"), "singular"); expect_true(all(is.finite(z[1:2, ]))); expect_true(all(is.na(z[3, ])))
    expect_silent(z <- confint(f, "x", component = "all")); expect_true(all(is.finite(z)))
    expect_silent(z <- confint(f, component = "varpar", method = "profile")); expect_equal(z[1], 0); expect_gt(z[2], 0)
    # only the singular one of two matrices is affected
    d$y <- d$y + 2 * rnorm(10)[d$b]; g <- turboglmm(y ~ x + (1 | id) + (1 | b), d); skip_if_not(g$singular[[1]] && !g$singular[[2]])
    z <- suppressMessages(confint(g, component = "varpar")); expect_true(all(is.na(z[1, ]))); expect_true(all(is.finite(z[2, ])))
})
test_that("all parameters of a singular matrix of random slopes are marked", {
    set.seed(2); d <- data.frame(id = factor(rep(1:40, each = 6)), x = rnorm(240)); u <- rnorm(40); d$y <- u[d$id] * (1 + 0.8 * d$x) + rnorm(240, 0, 0.5)
    f <- turboglmm(y ~ x + (1 + x | id), d); skip_if_not(f$singular[[1]])
    expect_length(turboglmm:::singular_varpar(f), 3L); expect_true(all(is.na(suppressMessages(confint(f, component = "varpar")))))
})
test_that("the penalty of Chung et al. adds the logarithm of the standard deviation", {
    set.seed(3); d <- data.frame(id = factor(rep(1:10, each = 5))); d$y <- rnorm(50, rnorm(10)[d$id])
    f <- turboglmm(y ~ 1 + (1 | id), d, REML = FALSE, prior = turboglmm_prior(avoid_singular = 1))
    obj <- function(p) { V <- exp(2 * p[2]) * outer(d$id, d$id, "==") + diag(exp(2 * p[3]), 50); r <- d$y - p[1]; 0.5 * (as.numeric(determinant(V)$modulus) + sum(r * solve(V, r))) - p[2] }
    o <- optim(c(mean(d$y), 0, 0), obj, method = "BFGS", control = list(reltol = 1e-14)); expect_equal(f$varpar[[1]], o$par[2], tolerance = 1e-3)
})
