# Responses that are not whole numbers, refits with other weights, and known dispersion parameters.
nd <- local({ set.seed(11); d <- data.frame(id = gl(40, 12), x = rnorm(480), a = gl(2, 1, 480), th = exp(runif(480, -0.5, 1.5)), w = runif(480, 0.2, 2)); u <- rnorm(40, 0, 0.6)[d$id]
    d$y <- rnbinom(480, mu = exp(0.8 + 0.4 * d$x + u), size = d$th); d$n <- rep(c(3, 5, 8), 160); d$b <- rbinom(480, d$n, plogis(0.5 * d$x + u)); d$p <- plogis(0.3 * d$x + u + rnorm(480, 0, 0.4))
    d$m <- exp(0.4 + 0.5 * d$x + u + rnorm(480, 0, 0.3)); d$o <- factor(findInterval(d$x + u + rlogis(480), c(-1, 0, 1.5)), ordered = TRUE); d })
all_of <- function(f) c(fixef(f), plogis(f$varpar), logLik(f), sqrt(diag(vcov(f))))
same_fit <- function(f, g, tol = 1e-4) expect_equal(all_of(f), all_of(g), tolerance = tol, ignore_attr = TRUE)
tmb_fit <- function(...) suppressWarnings(glmmTMB::glmmTMB(...))
same_tmb <- function(f, g, loglik = TRUE) { expect_equal(unname(fixef(f)), unname(glmmTMB::fixef(g)$cond), tolerance = 1e-4); expect_equal(unname(sqrt(diag(vcov(f)))), unname(sqrt(diag(vcov(g)$cond))), tolerance = 1e-4)
    if (loglik) { expect_equal(as.numeric(logLik(f)), -g$fit$objective, tolerance = 1e-6); expect_equal(attr(logLik(f), "df"), attr(logLik(g), "df")) } } # logLik(g) is NA if the Hessian of glmmTMB is not positive definite

test_that("binomial and count responses need not be whole numbers", {
    for (k in list(list(p ~ x, binomial, stats::binomial), list(m ~ x, poisson, stats::poisson))) { expect_warning(f <- turboglmm(k[[1]], nd, k[[2]]), "not a whole number"); g <- suppressWarnings(glm(k[[1]], k[[3]], nd))
        expect_equal(fixef(f), coef(g), tolerance = 1e-6); expect_equal(unname(sqrt(diag(vcov(f)))), unname(sqrt(diag(vcov(g)))), tolerance = 1e-4) }
    expect_no_warning(turboglmm(b / n ~ x + (1 | id), nd, binomial, weights = n)) # rounding error only
    f <- suppressWarnings(turboglmm(p ~ x + (1 | id), nd, binomial)); expect_error(residuals(f, "quantile"), "pearson"); expect_true(all(is.finite(residuals(f)))); expect_true(all(simulate(f)[[1]] %in% 0:1))
    pdf(NULL); on.exit(dev.off()); expect_message(plot(f), "whole numbers"); f <- suppressWarnings(turboglmm((y > 1) ~ x + (1 | id), nd, binomial, weights = w)); expect_error(simulate(f), "number of trials")
    skip_on_cran(); skip_if_not_installed("glmmTMB")
    s <- suppressWarnings
    same_tmb(s(turboglmm(p ~ x + (1 | id), nd, binomial, nAGQ = 1)), tmb_fit(p ~ x + (1 | id), nd, binomial), loglik = FALSE) # glmmTMB omits a constant of the data if there is one trial
    same_tmb(s(turboglmm(I(0.9 * b / n) ~ x + (1 | id), nd, binomial, weights = n, nAGQ = 1)), tmb_fit(cbind(0.9 * b, n - 0.9 * b) ~ x + (1 | id), nd, binomial))
    same_tmb(s(turboglmm(m ~ x + (x | id), nd, poisson)), tmb_fit(m ~ x + (x | id), nd, poisson)); same_tmb(s(turboglmm(m ~ x + (1 | id), nd, nbinom2, nAGQ = 1)), tmb_fit(m ~ x + (1 | id), nd, glmmTMB::nbinom2()))
})

test_that("a refit with other weights equals a new fit", {
    set.seed(2); some <- ifelse(runif(480) < 0.1, 0, nd$w); groups <- ifelse(as.integer(nd$id) < 4, 0, nd$w) # zeros for some rows, and for all rows of three groups
    for (k in list(list(y ~ x + (1 | id), poisson), list(y ~ x + (x | id), nbinom2), list(m ~ x + (1 | id), gaussian), list(o ~ x + (1 | id), cumulative))) { f <- turboglmm(k[[1]], nd, k[[2]])
        for (w in list(nd$w, some, groups)) { d <- nd; d$w <- w; same_fit(refit_response(f, newweights = w), turboglmm(k[[1]], d, k[[2]], weights = w, nAGQ = f$nAGQ), 1e-3) } }
    f <- turboglmm(b / n ~ x + (1 | id), nd, binomial, weights = n); d <- transform(nd, n = 2 * n); same_fit(refit_response(f, newweights = d$n), turboglmm(b / nd$n ~ x + (1 | id), d, binomial, weights = n, nAGQ = f$nAGQ))
    f <- turboglmm(y ~ x + (1 | id), nd, nbinom2); new <- simulate(f, seed = 1)[[1]]; r <- refit_response(f, new, nd$w); expect_equal(weights(r), nd$w); same_fit(r, turboglmm(y ~ x + (1 | id), transform(nd, y = new), nbinom2, weights = w))
    same_fit(refit_response(r, nd$y, rep(1, 480)), f); expect_error(refit_response(f, newweights = 1:3), "480 rows"); expect_error(refit_response(f, 1:3), "480 rows"); expect_error(refit_response(f, newweights = -nd$w), "negative")
    skip_if_not_installed("lme4"); same_fit(suppressWarnings(lme4::refit(f, newweights = nd$w)), refit_response(f, newweights = nd$w), 1e-8)
})

test_that("dispersion parameters can be held at known values", {
    f <- turboglmm(y ~ x + (1 | id), nd, nbinom2); h <- function(l) turboglmm(y ~ x + (1 | id), nd, nbinom2, dispformula = ~ 0 + offset(log(exp(l))), nAGQ = f$nAGQ)
    o <- optimize(function(l) as.numeric(logLik(h(l))), c(-2, 3), maximum = TRUE, tol = 1e-6); expect_equal(exp(o$maximum), sigma(f), tolerance = 1e-3); expect_equal(o$objective, as.numeric(logLik(f)), tolerance = 1e-7)
    g <- h(log(2)); expect_equal(sigma(g), 2); expect_output(print(g), "2 (known)", fixed = TRUE); skip_if_not_installed("MASS"); k <- turboglmm(y ~ x + (1 | id), nd, MASS::negative.binomial(2)); same_fit(g, k, 1e-8)
    expect_error(turboglmm(y ~ x + (1 | id), nd, MASS::negative.binomial(2), dispformula = ~ 1), "fixes the dispersion"); expect_error(turboglmm(y ~ x, nd, nbinom2, dispformula = ~ 0 + offset(log(1:3))), "3 values")
    v <- turboglmm(y ~ x + a + (1 | id), nd, nbinom2, dispformula = ~ 0 + offset(log(th))); expect_equal(predict(v, nd[1:9, ], type = "disp"), nd$th[1:9], ignore_attr = TRUE); expect_true(is.na(sigma(v)))
    expect_equal(predict(v, nd[1:9, c("x", "a", "id")], type = "response"), fitted(v)[1:9], ignore_attr = TRUE); expect_error(predict(v, nd[1:9, c("x", "a", "id")], interval = "prediction"), "needs the variable 'th'")
    m <- turboglmm_many(~ x + a + (1 | id), nd, data.frame(a = nd$y), nbinom2, dispformula = ~ 0 + offset(log(th))); expect_equal(m$coefficients$estimate, unname(fixef(v)), tolerance = 1e-5); expect_true(is.finite(average_effects(v, "a")$std.error))
    t0 <- 1.5; k <- turboglmm(y ~ x + (1 | id), nd, nbinom2, dispformula = ~ 0 + offset(log(t0))); p <- tempfile(); saveRDS(k, p); t0 <- 99; k <- readRDS(p); expect_equal(sigma(k), 1.5); expect_equal(row_info(k)$phi, rep(1.5, 480)) # not evaluated again
    u <- turboglmm(y ~ x + (1 | id), nd, nbinom2, dispformula = ~ 1 + offset(log(th))); expect_lt(gradient_error(engine_of(u)$model, u$internal$psi + 0.1), 1e-5)
    skip_on_cran(); skip_if_not_installed("glmmTMB"); fixed <- function(formula, family, value) tmb_fit(formula, nd, family, start = list(betadisp = log(value)), map = list(betadisp = factor(NA)))
    same_tmb(turboglmm(y ~ x + (1 | id), nd, nbinom2, dispformula = ~ 0 + offset(log(1.3)), nAGQ = 1), fixed(y ~ x + (1 | id), glmmTMB::nbinom2(), 1.3)); same_tmb(turboglmm(y ~ x + (1 | id), nd, nbinom1, dispformula = ~ 0 + offset(log(1.3)), nAGQ = 1), fixed(y ~ x + (1 | id), glmmTMB::nbinom1(), 1.3))
    same_tmb(turboglmm(p ~ x + (1 | id), nd, beta_family, dispformula = ~ 0 + offset(log(5)), nAGQ = 1), fixed(p ~ x + (1 | id), glmmTMB::beta_family(), 5)); same_tmb(turboglmm(cbind(b, n - b) ~ x + (1 | id), nd, betabinomial, dispformula = ~ 0 + offset(log(5)), nAGQ = 1), fixed(cbind(b, n - b) ~ x + (1 | id), glmmTMB::betabinomial(), 5))
    same_tmb(turboglmm(m ~ x + (1 | id), nd, dispformula = ~ 0 + offset(log(9)), REML = FALSE), fixed(m ~ x + (1 | id), gaussian(), 3)); same_tmb(turboglmm(y ~ x + (1 | id), nd, nbinom2, dispformula = ~ 1 + offset(log(th)), nAGQ = 1), tmb_fit(y ~ x + (1 | id), nd, glmmTMB::nbinom2(), dispformula = ~ offset(log(th))))
})

test_that("functions named like a covariance structure can be used in the fixed effects", {
    d <- transform(nd, z = exp(x), l = log1p(exp(x))); s <- function(f, g) expect_equal(unname(all_of(turboglmm(f, d))), unname(all_of(turboglmm(g, d))), tolerance = 1e-8)
    s(m ~ a + exp(x) + (1 | id), m ~ a + z + (1 | id)); s(m ~ a + I(exp(x)) + (1 | id), m ~ a + z + (1 | id)); s(m ~ a * log(1 + exp(x)) + (1 | id), m ~ a * l + (1 | id)); s(m ~ a + offset(exp(x)) + (1 | id), m ~ a + offset(z) + (1 | id)); s(m ~ a + (exp(x) | id), m ~ a + (z | id))
    expect_equal(names(fixef(turboglmm(m ~ a + exp(x) + (1 | id), d))), c("(Intercept)", "a2", "exp(x)")); d$t <- rep(1:12, 40); f <- turboglmm(m ~ exp(x) + exp(t | id), d); expect_length(fixef(f), 2L); expect_match(names(f$Sigma), "id")
})
