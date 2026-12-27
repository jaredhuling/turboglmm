# Ways of calling the package that are common in practice.
set.seed(12); im <- data.frame(id = rep(1:20, each = 10), x = rnorm(200), g = rep(c("a", "b"), 100), n = 6); im$eta <- 0.3 * im$x + rnorm(20, sd = 0.7)[im$id]; im$y <- rbinom(200, 1, plogis(im$eta)); im$k <- rbinom(200, 6, plogis(im$eta)); im$z <- im$eta + rnorm(200)
ll <- function(f) as.numeric(logLik(f))

test_that("equivalent forms of the data give the same fit", {
    r <- turboglmm(y ~ x + g + (1 | id), im, binomial); d <- transform(im, l = y == 1, f = factor(ifelse(y == 1, "yes", "no")), id = factor(id))
    expect_equal(ll(turboglmm(l ~ x + g + (1 | id), d, "binomial")), ll(r)); expect_equal(ll(turboglmm(f ~ x + g + (1 | id), d, binomial())), ll(r)); expect_equal(ll(with(im, turboglmm(y ~ x + g + (1 | id), family = binomial))), ll(r))
    expect_equal(ll(turboglmm(k / n ~ x + (1 | id), im, binomial, weights = n)), ll(turboglmm(cbind(k, n - k) ~ x + (1 | id), im, binomial)))
    e <- im; e$x[c(3, 50)] <- NA; expect_equal(nobs(turboglmm(y ~ x + (1 | id), e, binomial)), 198L); expect_length(residuals(turboglmm(y ~ x + (1 | id), e, binomial, na.action = na.exclude)), 200L)
    expect_silent(p <- turboglmm(z ~ . - id + (1 | id), im[c("z", "x", "g", "id")])); expect_equal(ll(p), ll(turboglmm(z ~ x + g + (1 | id), im)))
})
test_that("models fitted inside functions can be updated and tested", {
    fit <- function(response, values) turboglmm(as.formula(paste(response, "~ x + (1 | id)")), data = values, family = binomial)
    m <- fit("y", im); expect_equal(ll(update(m, . ~ . + g)), ll(turboglmm(y ~ x + g + (1 | id), im, binomial))); expect_equal(nobs(update(m, data = im[1:100, ])), 100L); expect_equal(update(m, nAGQ = 1)$nAGQ, 1L)
    expect_s3_class(test_effects(m, "x", method = "lr"), "turboglmm_test"); expect_s3_class(average_effects(m, "x"), "turboglmm_average"); expect_true(is.call(update(m, nAGQ = 1, evaluate = FALSE)))
})
test_that("input that cannot be used is explained", {
    e <- function(..., text) expect_error(turboglmm(...), text)
    e(ifelse(y == 1, "yes", "no") ~ x + (1 | id), im, binomial, text = "character vector"); e(y ~ x + (1 | id), im, "binomal", text = "did you mean 'binomial'"); e(z ~ x + (1 | id), transform(im, z = 1), text = "same value in all rows")
    e(y ~ x + f + (1 | id), transform(im, f = "a"), binomial, text = "covariate 'f' has the same value"); e(z ~ x + (1 | f), transform(im, f = "a"), text = "only one level"); e(y ~ x + (1 | id), transform(im, x = replace(x, 4, Inf)), binomial, text = "non-finite values")
    e(k ~ x + (1 | id), transform(im, k = k + 0.5), poisson, text = "whole-number counts"); e(y ~ x + (1 | id), transform(im, y = y + 1), binomial, text = "must be 0/1"); expect_message(turboglmm(factor(rep(c("a", "b", "c", "d"), 50)) ~ x + (1 | id), im, binomial), "4 levels")
})
test_that("a large but well-determined variance is not treated as separation", {
    set.seed(5); d <- data.frame(id = factor(rep(1:400, each = 4)), x = rnorm(1600)); d$y <- rbinom(1600, 1, plogis(0.5 * d$x + 15 * rnorm(400)[d$id])); expect_silent(f <- turboglmm(y ~ x + (1 | id), d, binomial, nAGQ = 1)); expect_false(isTRUE(f$spec$prior$soft)); expect_gt(exp(f$varpar), 8)
})
test_that("arguments without an effect are reported", {
    f <- turboglmm(z ~ x + (1 | id), im); expect_error(predict(f, interval = "prediction"), "no argument 'interval'"); expect_warning(predict(f, tpye = "link"), "ignored: tpye"); expect_silent(predict(f, type = "link"))
    expect_error(turboglmm(z ~ x + (1 | id), im, dispformula = ~ 0), "always estimated"); expect_silent(turboglmm(z ~ x + (1 | id), im, dispformula = ~ 0 + g))
})
test_that("offsets outside the main formula are an error", { # they were once ignored without a message
    d <- transform(im, v = 0.5 + abs(x), k = rpois(length(x), 1))
    expect_error(turboglmm(z ~ x + (1 | id), d, dispformula = ~ 1 + offset(log(v))), "offset() in 'dispformula'", fixed = TRUE)
    expect_error(turboglmm(z ~ x + (1 | id), d, dispformula = ~ 0 + offset(log(v))), "offset() in 'dispformula'", fixed = TRUE)
    expect_error(turboglmm(k ~ x + (1 | id), d, poisson, ziformula = ~ 1 + offset(v)), "offset() in 'ziformula'", fixed = TRUE)
    expect_error(turboglmm(k ~ x + (1 | id), d, poisson, ziformula = ~ offset(v) + (1 | id)), "offset() in 'ziformula'", fixed = TRUE)
})
test_that("simulate() reports arguments without an effect", {
    f <- turboglmm(z ~ x + (1 | id), im)
    expect_error(simulate(f, 1, newdata = im[1:3, ]), "newdata"); expect_error(simulate(f, 1, re.form = ~ (1 | id)), "re.form")
    expect_warning(simulate(f, 1, nsmi = 2), "ignored: nsmi"); expect_silent(simulate(f, 1, re.form = NULL)); expect_silent(simulate(f, 1, re.form = ~ 0))
})
test_that("starting values for large groups use a bounded number of rows", { # 201 to 500 levels with many rows once led to endless recursion
    skip_on_cran(); set.seed(1)
    for (z in list(c(300, 500), c(201, 700))) { g <- rep(seq_len(z[1]), each = z[2]); x <- rnorm(length(g)); d <- data.frame(g = factor(g), x, y = 0.3 * x + rnorm(z[1], sd = 0.5)[g] + rnorm(length(g)))
        f <- turboglmm(y ~ x + (1 | g), d); expect_true(f$fit$converged); expect_lt(abs(fixef(f)[["x"]] - 0.3), 0.02) }
})
