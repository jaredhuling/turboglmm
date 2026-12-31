test_that("a binomial factor keeps its failure level when only successes remain", {
    d <- data.frame(y = factor(rep(c("no", "yes"), each = 60)))
    a <- suppressMessages(turboglmm(y ~ 1, d, binomial, subset = y == "yes"))
    b <- suppressMessages(turboglmm(I(y == "yes") ~ 1, d, binomial, subset = y == "yes"))
    expect_equal(fitted(a), fitted(b))
    expect_gt(mean(fitted(a)), 0.99)
    f <- turboglmm(y ~ 1, d, binomial, subset = seq(1, 120, by = 2))
    expect_equal(fixef(suppressMessages(refit_response(f, d$y[61:120]))), fixef(b), tolerance = 1e-5)
})

test_that("refitting reassesses automatic separation penalties and retains explicit ones", {
    d <- data.frame(y = rep(1, 100), z = rep(c(1, 1, 1, 0), 25))
    a <- suppressMessages(turboglmm(y ~ 1, d, binomial))
    b <- refit_response(a, d$z)
    expect_false(b$spec$prior$soft)
    expect_equal(unname(fixef(b)), qlogis(0.75), tolerance = 1e-5)
    p <- turboglmm(y ~ 1, d, binomial, prior = turboglmm_prior(soft = TRUE))
    expect_true(refit_response(p, d$z)$spec$prior$soft)
})

test_that("ordered beta batches select the cutpoints separately for each response", {
    set.seed(218)
    d <- data.frame(x = rnorm(160), a = rbeta(160, 2, 3))
    d$b <- d$c <- d$a; d$b[1:25] <- 0; d$c[1:25] <- 1
    d$both <- d$b; d$both[26:50] <- 1
    vars <- c("a", "b", "c", "both")
    ref <- lapply(vars, function(v) {
        d$y <- d[[v]]
        suppressMessages(turboglmm(y ~ x, d, ordbeta()))
    })
    for (idx in list(1:4, 4:1)) {
        fit <- suppressMessages(turboglmm_many(~ x, d, vars[idx], ordbeta()))
        expect_equal(fit$fits$logLik, vapply(ref[idx], function(f) f$loglik, 0), tolerance = 1e-6)
        expect_equal(fit$fits$AIC, vapply(ref[idx], AIC, 0), tolerance = 1e-6)
    }
    d$w <- as.numeric(d$b > 0)
    a <- suppressMessages(turboglmm(b ~ x, d, ordbeta(), weights = w))
    b <- suppressMessages(turboglmm(b ~ x, d, ordbeta(), subset = w > 0))
    expect_equal(AIC(a), AIC(b), tolerance = 1e-6)
})

test_that("an identity-link count refit recalculates the smoothing width", {
    set.seed(54)
    x <- runif(300, -1, 1)
    d <- data.frame(x, y = rpois(300, 100 + 20 * x), z = rpois(300, pmax(0.2 + x, 0)))
    a <- refit_response(turboglmm(y ~ x, d, poisson("identity")), d$z)
    b <- turboglmm(z ~ x, d, poisson("identity"))
    expect_equal(a$family$limit, b$family$limit)
    expect_equal(a$loglik, b$loglik, tolerance = 1e-6)
    expect_equal(fixef(a), fixef(b), tolerance = 1e-4)
})

test_that("simulated binomial proportions can be refitted, including rows with zero trials", {
    d <- data.frame(y = factor(rep(0:1, 60)), w = rep(c(0, 10, 5), 40))
    a <- turboglmm(y ~ 1, d, binomial, weights = w)
    y <- simulate(a, seed = 75)[[1]]
    expect_true(all(is.finite(y) & y >= 0 & y <= 1))
    expect_equal(y * d$w, round(y * d$w))
    expect_true(all(residuals(a)[d$w == 0] == 0))
    expect_lt(abs(fixef(refit_response(a, y))[[1]] - qlogis(weighted.mean(y, d$w))), 1e-5)
    expect_true(is.factor(simulate(turboglmm(y ~ 1, d, binomial), seed = 75)[[1]]))
})

test_that("fresh fits and refits check the support of the response", {
    d <- data.frame(y = rep(1:4, 20))
    a <- turboglmm(y ~ 1, d, truncated_poisson())
    expect_error(refit_response(a, d$y - 1), "positive counts")
    expect_error(turboglmm(cbind(y, 3 - y) ~ 1, d, binomial), "nonnegative")
    expect_error(refit_response(turboglmm(y ~ 1, d), rep(1, 80)), "same value")
})

test_that("batch fits keep predictors distinct from named responses", {
    set.seed(213)
    d <- data.frame(.response = rnorm(150), a = rnorm(150), b = rnorm(150))
    ref <- turboglmm(a ~ .response, d)
    m <- turboglmm_many(~ ., d, c("a", "b"))
    expect_equal(m$fits$logLik[1], ref$loglik, tolerance = 1e-6)
    expect_equal(turboglmm_many(~ .response, d, "a")$fits$logLik, ref$loglik, tolerance = 1e-6)
    skip_if_not_installed("MASS")
    d$y <- rpois(150, 5); nb <- MASS::negative.binomial(3)
    expect_equal(turboglmm_many(~ .response, d, "y", nb)$fits$logLik, turboglmm(y ~ .response, d, nb)$loglik, tolerance = 1e-6)
})

test_that("a category with no positive weight cannot identify an ordinal cutpoint", {
    d <- data.frame(y = ordered(rep(1:4, each = 20)), x = rep(1:20, 4))
    expect_error(turboglmm(y ~ x, d, cumulative(), weights = as.numeric(y != "1")), "zero weight")
})
