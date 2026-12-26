# Rows with weight zero must not affect a fit, whatever the family. The last two tests are for the tweedie family.
zero_data <- function() {
    set.seed(2); N <- 20; n <- N * 10; d <- data.frame(g = gl(N, 10), tr = rep(0:1, each = 10, length.out = n), x = rnorm(n))
    eta <- 0.3 + 0.4 * d$x + rnorm(N, 0, 0.7)[d$g]; mu <- exp(eta)
    d$w <- sample(c(1, 1, 2, 3), n, TRUE); d$w[sample(n, 40)] <- 0; d$w[d$g == "3"] <- 0 # a whole group has weight zero
    d$real <- eta + rnorm(n); d$pos <- rgamma(n, 3, 3 / mu); d$count <- rnbinom(n, mu = mu, size = 2); d$prop <- pmin(pmax(rbeta(n, plogis(eta) * 5, plogis(-eta) * 5), 1e-6), 1 - 1e-6)
    d$ord <- cut(eta + rlogis(n), c(-Inf, -0.5, 1, Inf), ordered_result = TRUE); d$s <- rbinom(n, d$w, plogis(eta)); d$f <- d$w - d$s
    d
}
same_fit <- function(a, b, tol = 1e-3) {
    s <- function(f) unlist(c(summary(f)$coefficients, f$varpar, f$aux))
    expect_equal(s(a), s(b), tolerance = tol); expect_equal(c(logLik(a), BIC(a), nobs(a), df.residual(a)), c(logLik(b), BIC(b), nobs(b), df.residual(b)), tolerance = 1e-6)
}

test_that("rows with weight zero change nothing", {
    d <- zero_data(); p <- d[d$w > 0, ]
    models <- list(list(real ~ x + tr + (1 | g), gaussian()), list(pos ~ x + tr + (1 | g), Gamma("log")), list(count ~ x + tr + (1 | g), nbinom2()), list(ord ~ x + (1 | g), cumulative()))
    if (!identical(Sys.getenv("NOT_CRAN"), "true")) models <- models[1:2] else models <- c(models, list(list(real ~ x + tr + (1 | g), t_family()), list(pos ~ x + (1 | g), lognormal()), list(pos ~ x + (1 | g), inverse.gaussian("log")),
        list(ifelse(count == 0, 0, pos) ~ x + (1 | g), tweedie()), list(prop ~ x + (1 | g), beta_family()), list(count ~ x + (1 | g), poisson())))
    for (m in models) same_fit(suppressWarnings(turboglmm(m[[1]], d, m[[2]], weights = w)), suppressWarnings(turboglmm(m[[1]], p, m[[2]], weights = w)))
    same_fit(turboglmm(cbind(s, f) ~ x + tr + (1 | g), d, binomial), turboglmm(cbind(s, f) ~ x + tr + (1 | g), p, binomial)) # no trials
    a <- turboglmm(real ~ x + tr + (1 | g), d, weights = w); b <- turboglmm(real ~ x + tr + (1 | g), p, weights = w)
    expect_equal(nobs(a), nobs(glm(real ~ x, data = d, weights = w)))
    expect_equal(vcov(cluster_robust(a)), vcov(cluster_robust(b)), tolerance = 1e-3); expect_equal(cluster_robust(a)$robust$m, 19L)
    expect_equal(summary(a, ddf = "between-within")$coefficients$cond, summary(b, ddf = "between-within")$coefficients$cond, tolerance = 1e-3)
    expect_length(fitted(a), nrow(d)); expect_true(all(residuals(a, "pearson")[d$w == 0] == 0)); expect_true(all(is.finite(residuals(a, "quantile")))); expect_true(all(is.finite(as.matrix(simulate(a, 2, seed = 1)))))
})

test_that("weights of zero determine which coefficients can be estimated", {
    d <- zero_data(); d$only <- as.numeric(d$g == "3") # differs from zero only in rows with weight zero
    a <- suppressMessages(suppressWarnings(turboglmm(real ~ only + x + (1 | g), d, weights = w))); b <- turboglmm(real ~ x + (1 | g), d[d$w > 0, ], weights = w)
    expect_true(is.na(fixef(a)[["only"]])); expect_equal(fixef(a)[c("(Intercept)", "x")], fixef(b), tolerance = 1e-4)
    d$w <- 0; expect_error(turboglmm(real ~ x + (1 | g), d, weights = w), "every weight is zero")
})

test_that("a tweedie model for a response without zeros ends at the limit of the power", {
    set.seed(1); d <- data.frame(g = gl(20, 10), x = rnorm(200)); d$pos <- rgamma(200, 3, 3 / exp(0.3 * d$x + rnorm(20, 0, 0.5)[d$g]))
    expect_message(f <- turboglmm(pos ~ x + (1 | g), d, tweedie()), "exact zeros"); g <- turboglmm(pos ~ x + (1 | g), d, Gamma("log"))
    expect_true(f$fit$converged); expect_equal(turboglmm:::shape_value(f), 1.99, tolerance = 1e-3); expect_equal(fixef(f), fixef(g), tolerance = 0.01)
})

test_that("the tweedie density is accurate when the series is replaced for a small dispersion", {
    fam <- list(code = 13L, link_code = turboglmm:::link_codes[["log"]], disp = TRUE, shape = TRUE, zi = FALSE, ncat = 0L, bounds = 0L); y <- 2.2; eta <- 0.7
    dens <- function(lphi, a) { r <- turboglmm:::family_eval_cpp(fam, y, 1, 1, eta, lphi, a, 0, FALSE); c(r$loglik, r$deriv[4], r$deriv[7]) }
    sum_form <- function(lphi, a) { # the sum over the number of gamma variables, in plain R
        phi <- exp(lphi); p <- 1 + 0.99 * plogis(a); mu <- exp(eta); lam <- mu^(2 - p) / (phi * (2 - p)); k <- max(1, qpois(1e-20, lam)):qpois(1e-20, lam, lower.tail = FALSE)
        l <- dpois(k, lam, log = TRUE) + dgamma(y, k * (2 - p) / (p - 1), scale = phi * (p - 1) * mu^(p - 1), log = TRUE); max(l) + log(sum(exp(l - max(l))))
    }
    for (x in list(c(-1, 0.3), c(-6.7, 0.3), c(-6.9, -1), c(-7.5, 0.3), c(-9, 2), c(-9, 6))) {
        h <- 1e-4; r <- dens(x[1], x[2]); expect_equal(r[1], sum_form(x[1], x[2]), tolerance = 1e-7)
        expect_equal(r[2], (sum_form(x[1] + h, x[2]) - sum_form(x[1] - h, x[2])) / (2 * h), tolerance = 1e-4); expect_equal(r[3], (sum_form(x[1], x[2] + h) - sum_form(x[1], x[2] - h)) / (2 * h), tolerance = 1e-3)
    }
})
