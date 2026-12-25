d <- sim_crossed(600, 30, 12, seed = 2); set.seed(1); d$g <- factor(sample(c("u", "v", "w"), 600, TRUE)); d$y <- rbinom(600, 1, plogis(d$eta)); d$yn <- rnorm(600, d$eta)
m <- turboglmm(y ~ x + (1 + x | a) + (1 | b), d, binomial)
test_that("extractors are consistent", {
    expect_equal(attr(logLik(m), "df"), 6); expect_equal(nobs(m), 600); expect_equal(dim(vcov(m)), c(2, 2)); expect_output(print(summary(m)), "Fixed effects"); expect_output(print(m), "Laplace")
    expect_equal(coef(m)$a[["x"]], fixef(m)[["x"]] + ranef(m)$a[["x"]]); expect_equal(nrow(as.data.frame(VarCorr(m))), 4)
    # the predicted random effects solve their score equations
    r <- d$y - fitted(m); expect_equal(as.numeric(ranef(m)$b[[1]]), as.numeric(m$Sigma$b[1] * tapply(r, d$b, sum)), tolerance = 1e-6)
})
test_that("prediction handles new data, new levels, transformations, and missing values", {
    expect_equal(unname(predict(m, d)), unname(fitted(m))); expect_error(predict(m, data.frame(x = 1, a = "new", b = "1")), "allow.new.levels")
    p <- predict(m, data.frame(x = 1, a = "new", b = "new"), type = "link", allow.new.levels = TRUE); expect_equal(unname(p), sum(fixef(m)))
    f <- turboglmm(yn ~ poly(z, 2) + log(z + 10) + (1 | a), d); expect_equal(unname(predict(f, d[5:9, ])), unname(fitted(f)[5:9]))
    d2 <- d; d2$x[3] <- NA; e <- turboglmm(y ~ x + (1 | a), d2, binomial, na.action = na.exclude); expect_length(fitted(e), 600); expect_true(is.na(residuals(e)[3])); expect_equal(nobs(e), 599)
    o <- turboglmm(y ~ x + (1 | a), d, cumulative(), subset = x > 100 | TRUE) |> tryCatch(error = conditionMessage); expect_match(o, "at least 3")
})
test_that("a saved fit still works", {
    f <- tempfile(); saveRDS(m, f); r <- readRDS(f); nd <- d[1:4, ]
    expect_equal(predict(r, nd, se.fit = TRUE), predict(m, nd, se.fit = TRUE)); expect_equal(refit_response(r, d$y)$loglik, m$loglik, tolerance = 1e-8)
})
test_that("tests and intervals", {
    m0 <- update(m, . ~ . - x); a <- anova(m0, m); expect_equal(a$Df[2], 1); expect_equal(a$Chisq[2], 2 * (m$loglik - m0$loglik)); expect_equal(drop1(m)$LRT[2], a$Chisq[2], tolerance = 1e-5)
    ci <- confint(m, method = "profile", parm = "x"); f <- function(v) turboglmm(y ~ 1 + offset(v * x) + (1 + x | a) + (1 | b), transform(d, v = v), binomial)$loglik
    expect_equal(2 * (m$loglik - f(ci[1])), qchisq(0.95, 1), tolerance = 1e-3); expect_equal(nrow(confint(m, component = "all")), 6)
    b <- bootstrap(m, nsim = 10, seed = 1); expect_equal(dim(b), c(2, 10))
    l1 <- turboglmm(yn ~ x * g + (1 | a), d, REML = TRUE); l2 <- turboglmm(yn ~ x * g + (1 | a), d, REML = TRUE, contrasts = list(g = "contr.helmert"))
    expect_equal(anova(l1), anova(l2), tolerance = 1e-4, ignore_attr = TRUE) # type III tests do not depend on the coding
})
test_that("starting from another fit and turning off the Hessian give the same optimum", {
    expect_equal(update(m, start = m)$loglik, m$loglik, tolerance = 1e-8); h <- update(m, control = turboglmm_control(hessian = FALSE)); expect_equal(h$loglik, m$loglik, tolerance = 1e-6); expect_equal(sqrt(diag(vcov(h))), sqrt(diag(vcov(m))), tolerance = 0.1)
})
test_that("emmeans and broom generics work", {
    skip_if_not_installed("emmeans"); l <- turboglmm(yn ~ g + x + (1 | a), d, REML = TRUE); e <- as.data.frame(emmeans::emmeans(l, ~ g)); expect_equal(nrow(e), 3); expect_true(all(is.finite(e$df)))
    skip_if_not_installed("generics"); expect_equal(nrow(generics::tidy(m, effects = "fixed")), 2); expect_equal(generics::glance(m)$nobs, 600)
})
test_that("the automatic choice of quadrature works with the other functions", {
    set.seed(4); d <- data.frame(id = factor(rep(1:200, each = 2)), x = rnorm(400), z = rnorm(400), h = factor(rep(1:10, 40))); d$y <- rbinom(400, 1, plogis(4 * rnorm(200)[d$id] + d$x))
    a <- turboglmm(y ~ x + z + (1 | id), d, binomial); a0 <- turboglmm(y ~ 1 + (1 | id), d, binomial); expect_gt(a$nAGQ, 1); expect_output(print(a), "Quadrature")
    g <- check_fit(a); expect_true("quadrature" %in% g$check); expect_lt(a$fit$agq_change, 0.05)
    # nested models fitted with different numbers of points are compared with the same number
    l0 <- update(a0, nAGQ = 1); expect_message(t1 <- anova(l0, a), "refitted"); expect_equal(t1$Chisq[2], 2 * (a$loglik - update(a0, nAGQ = a$nAGQ)$loglik), tolerance = 1e-5)
    # a model with a second factor can only use the Laplace approximation
    b <- turboglmm(y ~ x + z + (1 | id) + (1 | h), d, binomial); expect_equal(b$nAGQ, 1); expect_message(t2 <- anova(a, b), "Laplace"); expect_gte(t2$Chisq[2], -1e-6)
    # a model without random effects is exact and needs no refit
    f0 <- turboglmm(y ~ x + z, d, binomial); expect_silent(t3 <- anova(f0, a)); expect_equal(t3$Chisq[2], 2 * (a$loglik - as.numeric(logLik(glm(y ~ x + z, binomial, d)))), tolerance = 1e-6)
    expect_gt(max(abs(check_laplace(a)$change.in.se)), 0.5); expect_equal(drop1(a)$LRT[2], 2 * (a$loglik - turboglmm(y ~ z + (1 | id), d, binomial, nAGQ = a$nAGQ)$loglik), tolerance = 1e-5)
    expect_true(all(is.finite(confint(a, method = "profile")))); expect_true(all(is.finite(predict(a, d[1:3, ], se.fit = TRUE)$se.fit)))
    expect_equal(turboglmm(y ~ x + (1 | id), d, binomial, control = turboglmm_control(hessian = FALSE))$nAGQ, 1)
    expect_equal(turboglmm(y ~ x + (1 | id), d, binomial, REML = TRUE)$nAGQ, 1)
})
test_that("REML is the default for Gaussian models only, and is handled where it matters", {
    a <- turboglmm(yn ~ x + z + (1 | a), d); b <- turboglmm(yn ~ z + (1 | a), d); expect_true(a$REML); expect_false(m$REML)
    expect_message(t1 <- anova(a, b), "maximum likelihood"); l <- function(f) turboglmm(f, d, REML = FALSE)$loglik
    expect_equal(t1$Chisq[2], 2 * (l(yn ~ x + z + (1 | a)) - l(yn ~ z + (1 | a))), tolerance = 1e-5)
    r <- turboglmm(yn ~ x + z + (1 | a) + (1 | b), d); expect_silent(t2 <- anova(a, r)); expect_equal(t2$Chisq[2], 2 * (r$loglik - a$loglik), tolerance = 1e-8) # same fixed effects: REML is valid
    expect_message(d1 <- drop1(a), "maximum likelihood"); expect_equal(d1$LRT[2], t1$Chisq[2], tolerance = 1e-5); expect_message(confint(a, "x", method = "profile"), "maximum likelihood")
})
test_that("quadrature fits report conditional means and variances of the random effects", {
    set.seed(2); d <- data.frame(id = factor(rep(1:25, each = 4)), x = rnorm(100)); d$y <- rbinom(100, 1, plogis(-0.3 + 0.6 * d$x + rnorm(25, sd = 1.5)[d$id]))
    f <- turboglmm(y ~ x + (1 | id), d, binomial, nAGQ = 25); u <- seq(-9, 9, length.out = 2001)
    exact <- function(p) sapply(1:25, function(j) { # mean and variance by a fine grid
        L <- -u^2 / 2; for (i in which(as.integer(d$id) == j)) L <- L + dbinom(d$y[i], 1, plogis(p[1] + p[2] * d$x[i] + exp(p[3]) * u), log = TRUE)
        q <- exp(L - max(L)); q <- q / sum(q); m <- sum(q * u); c(exp(p[3]) * m, exp(2 * p[3]) * sum(q * (u - m)^2)) })
    p <- c(fixef(f), f$varpar); e <- exact(p); expect_equal(ranef(f)$id[, 1], e[1, ], tolerance = 1e-7); expect_equal(unname(f$condvar$id[1, 1, ]), e[2, ], tolerance = 1e-7)
    expect_equal(predict(f, d, type = "link"), predict(f, type = "link"), ignore_attr = TRUE)
    # delta method with derivatives of the exact conditional mean, given the variance parameter
    J <- sapply(1:2, function(k) { h <- replace(0 * p, k, 1e-4); (exact(p + h)[1, ] - exact(p - h)[1, ]) / 2e-4 }); D <- cbind(1, d$x) + J[as.integer(d$id), ]
    v <- turboglmm:::newrow_variance(f, cbind(1, d$x), list(matrix(1, 100)), list(as.integer(d$id)), theta = FALSE); expect_equal(v, e[2, as.integer(d$id)] + rowSums((D %*% f$vcov[1:2, 1:2]) * D), tolerance = 1e-6)
    l <- turboglmm(y ~ x + (1 | id), d, binomial, nAGQ = 1); expect_gt(max(abs(ranef(l)$id[, 1] - exact(c(fixef(l), l$varpar))[1, ])), 0.05) # modes
})
