test_that("log densities match R and derivatives are consistent", {
    fam <- function(name, link, zi = FALSE) { t <- turboglmm:::family_table[[name]]; list(code = t$code, link_code = turboglmm:::link_codes[[link]], disp = isTRUE(t$disp), shape = isTRUE(t$shape), zi = zi, ncat = 0L) }
    ll <- function(f, y, eta, a = c(0.3, 0.4, -0.5), size = 1, wt = 1) turboglmm:::family_eval_cpp(f, y, size, wt, eta, a[1], a[2], a[3], FALSE)$loglik
    expect_equal(ll(fam("nbinom2", "log"), 3, 0.5), dnbinom(3, mu = exp(0.5), size = exp(0.3), log = TRUE))
    expect_equal(ll(fam("nbinom2", "log"), 90, 0.5), dnbinom(90, mu = exp(0.5), size = exp(0.3), log = TRUE))
    expect_equal(ll(fam("nbinom1", "log"), 3, 0.5), dnbinom(3, mu = exp(0.5), size = exp(0.2), log = TRUE))
    expect_equal(ll(fam("nbinom2", "log"), 3, 0.5, c(25, 0, 0)), dpois(3, exp(0.5), log = TRUE))
    expect_equal(ll(fam("Gamma", "log"), 3, 0.5, wt = 2), dgamma(3, shape = 2 * exp(-0.3), scale = exp(0.8) / 2, log = TRUE))
    expect_equal(ll(fam("beta", "logit"), 0.3, 0.5), dbeta(0.3, plogis(0.5) * exp(0.3), plogis(-0.5) * exp(0.3), log = TRUE))
    expect_equal(ll(fam("t", "identity"), 3, 0.5), dt((3 - 0.5) / exp(0.15), exp(0.4), log = TRUE) - 0.15)
    expect_equal(ll(fam("truncated_poisson", "log"), 3, 0.5), dpois(3, exp(0.5), log = TRUE) - log1p(-dpois(0, exp(0.5))))
    expect_equal(ll(fam("poisson", "log", TRUE), 0, 0.5), log(plogis(-0.5) + plogis(0.5) * dpois(0, exp(0.5))))
    expect_equal(ll(fam("binomial", "probit"), 1, -35), pnorm(-35, log.p = TRUE), tolerance = 1e-12)
    expect_equal(ll(fam("binomial", "log"), 1, 0.2), NaN) # a probability above 1
    tw <- function(y) vapply(y, function(v) exp(ll(fam("tweedie", "log"), v, 0.5)), 0)
    expect_equal(tw(0) + integrate(tw, 0, 80, rel.tol = 1e-9)$value, 1, tolerance = 1e-7)
    expect_equal(integrate(function(y) y * tw(y), 0, 80, rel.tol = 1e-9)$value, exp(0.5), tolerance = 1e-6)
})

test_that("vectorized and generic code agree for the common models", {
    set.seed(1); eta <- c(rnorm(600, 0, 4), -40, 40, 0); n <- length(eta); z <- rep(0, n)
    f <- list(code = 1L, link_code = 2L, disp = FALSE, shape = FALSE, zi = FALSE, ncat = 0L); y <- rbinom(n, 5, 0.4)
    a <- turboglmm:::family_eval_cpp(f, y, rep(5, n), rep(1, n), eta, z, z, z, TRUE); b <- turboglmm:::family_eval_cpp(f, y, rep(5, n), rep(1, n), eta, z, z, z, FALSE)
    expect_equal(a, b, tolerance = 1e-12)
    f$code <- 2L; f$link_code <- 1L; eta <- pmin(eta, 20)
    expect_equal(turboglmm:::family_eval_cpp(f, y, z + 1, z + 2, eta, z, z, z, TRUE), turboglmm:::family_eval_cpp(f, y, z + 1, z + 2, eta, z, z, z, FALSE), tolerance = 1e-12)
    # families with a dispersion parameter: values and derivatives, for each row on its own
    eta <- c(rnorm(600, 0, 2), -8, 8, 0); w <- rep(c(0.5, 1, 3), length.out = n)
    for (a0 in c(-8, -1, 0.7, 4, 12, 25)) for (k in 1:3) {
        f$code <- c(5L, 3L, 9L)[k]; f$link_code <- c(1L, 1L, 0L)[k]; f$disp <- TRUE; f$shape <- k == 3L; if (k == 2L && a0 > 4) next
        y <- switch(k, rpois(n, exp(pmin(eta + 1, 6))), exp(eta + rnorm(n) * exp(min(a0, 0) / 2)), eta + rnorm(n) * exp(min(a0, 4) / 2))
        for (a1 in if (k == 3L) c(-1, 1.5, 6, 25) else 0) { r <- lapply(c(TRUE, FALSE), function(fast) turboglmm:::family_eval_cpp(f, y, z + 1, w, eta, z + a0, z + a1, z, fast)); expect_equal(r[[1L]], r[[2L]], tolerance = 1e-10) }
    }
})

test_that("models can be simulated and refitted for every family", {
    d <- sim_crossed(1500, 40, 12, seed = 3); n <- nrow(d); mu <- exp(d$eta); d$w <- 8
    y <- list(gaussian = rnorm(n, d$eta), t = d$eta + rt(n, 5), Gamma = rgamma(n, 3, scale = mu / 3), inverse.gaussian = rgamma(n, 3, scale = mu / 3), poisson = rpois(n, mu),
              nbinom2 = rnbinom(n, mu = mu, size = 2), nbinom1 = rnbinom(n, mu = mu, size = mu), beta = rbeta(n, 3 * plogis(d$eta), 3 * plogis(-d$eta)),
              tweedie = ifelse(runif(n) < 0.2, 0, rgamma(n, 2, scale = mu / 2)), truncated_nbinom2 = 1 + rnbinom(n, mu = mu, size = 2), truncated_poisson = 1 + rpois(n, mu),
              betabinomial = rbinom(n, 8, rbeta(n, 3 * plogis(d$eta), 3 * plogis(-d$eta))) / 8, cumulative = cut(d$eta + rlogis(n), c(-Inf, -1, 0.5, 2, Inf), labels = 1:4))
    for (nm in names(y)) {
        d$y <- y[[nm]]; fam <- switch(nm, Gamma = Gamma("log"), inverse.gaussian = inverse.gaussian("log"), nm)
        f <- if (nm == "betabinomial") turboglmm(y ~ x + (1 | a) + (1 | b), d, fam, weights = w) else turboglmm(y ~ x + (1 | a) + (1 | b), d, fam)
        g <- refit_response(f, simulate(f, 1, seed = 9)[[1]])
        expect_true(f$fit$converged && g$fit$converged, info = nm)
        expect_lt(abs(fixef(f)[["x"]] - fixef(g)[["x"]]) / sqrt(vcov(f)["x", "x"]), 4, label = nm)
        q <- residuals(g, "quantile"); expect_equal(c(mean(q), sd(q)), c(0, 1), tolerance = 0.12, info = nm)
        if (nm != "cumulative") expect_equal(mean(residuals(g)^2), 1, tolerance = 0.25, info = nm)
    }
})

test_that("lognormal and ordered beta densities and derivatives are correct", {
    fam <- function(name, link, bounds = 0L) list(code = turboglmm:::family_table[[name]]$code, link_code = turboglmm:::link_codes[[link]], disp = TRUE, shape = FALSE, zi = FALSE, ncat = 0L, bounds = bounds)
    ev <- function(f, y, eta, a, wt = 1) turboglmm:::family_eval_cpp(f, y, 1, wt, eta, a[1], a[2], a[3], FALSE)
    expect_equal(ev(fam("lognormal", "log"), 2.3, 0.4, c(-0.7, 0, 0), 1.7)$loglik, dlnorm(2.3, 0.4 - exp(-0.7) / 3.4, sqrt(exp(-0.7) / 1.7), log = TRUE))
    ref <- function(y, v) if (y == 0) plogis(v[3] - v[1], log.p = TRUE) else if (y == 1) plogis(v[1] - v[4], log.p = TRUE) else
        log(plogis(v[1] - v[3]) - plogis(v[1] - v[4])) + dbeta(y, plogis(v[1]) * exp(v[2]), plogis(-v[1]) * exp(v[2]), log = TRUE)
    skip_if_not_installed("numDeriv"); v <- c(0.4, 1.1, -1.2, 1.9)
    for (y in c(0, 0.37, 1)) { r <- ev(fam("ordbeta", "logit", 3L), y, v[1], v[-1]); f <- function(v) ref(y, v)
        expect_equal(r$loglik, f(v)); expect_equal(r$deriv[c(1, 4, 7, 10)], numDeriv::grad(f, v), tolerance = 1e-7); expect_equal(r$deriv[c(2, 5, 8, 11)] * c(-1, 1, 1, 1), numDeriv::hessian(f, v)[1, ], tolerance = 1e-7) }
})
test_that("a lognormal model is a Gaussian model for the logarithm", {
    d <- sim_crossed(800, 30, 10, seed = 4); d$y <- rlnorm(800, d$eta, 0.6); d$ly <- log(d$y)
    a <- turboglmm(y ~ x + (1 | a) + (1 | b), d, lognormal); b <- turboglmm(ly ~ x + (1 | a) + (1 | b), d, REML = FALSE)
    expect_equal(a$loglik, b$loglik - sum(d$ly), tolerance = 1e-9); expect_equal(sigma(a), sigma(b), tolerance = 1e-6)
    expect_lt(max(abs(fixef(a) - fixef(b) - c(sigma(b)^2 / 2, 0)) / sqrt(diag(vcov(b)))), 1e-3) # in standard errors
    expect_error(turboglmm(ly ~ x + (1 | a), d, lognormal), "positive response")
})
test_that("ordered beta models handle any combination of bounds", {
    d <- sim_crossed(900, 30, 10, seed = 5); m <- plogis(d$eta); set.seed(6); z <- rbeta(900, 6 * m, 6 * (1 - m)); u <- runif(900)
    d$y <- ifelse(u < plogis(-2 - d$eta), 0, ifelse(u > 1 - plogis(d$eta - 2), 1, z)); f <- turboglmm(y ~ x + (1 | a), d, ordbeta, nAGQ = 1)
    expect_true(f$fit$converged); expect_named(f$aux$cuts, c("lower", "upper")); expect_equal(dim(vcov(f, "all")), c(5L, 5L))
    sim <- turboglmm:::with_seed(7, rowMeans(replicate(4000, turboglmm:::simulate_family("ordbeta", plogis(f$linear.predictors), sigma(f), f$aux$cuts, 1, 1))))
    expect_lt(max(abs(fitted(f) - sim)), 0.03) # the mean of the response includes 0 and 1
    expect_lt(abs(sd(residuals(f, "quantile")) - 1), 0.1); expect_lt(abs(sd(residuals(f)) - 1), 0.1)
    d$one <- ifelse(d$y == 0, 0.01, d$y); d$none <- ifelse(d$one == 1, 0.99, d$one)
    expect_named(turboglmm(one ~ x + (1 | a), d, ordbeta)$aux$cuts, "upper")
    expect_message(g <- turboglmm(none ~ x + (1 | a), d, ordbeta, nAGQ = 1), "same as beta_family")
    expect_equal(g$loglik, turboglmm(none ~ x + (1 | a), d, beta_family, nAGQ = 1)$loglik, tolerance = 1e-9)
    expect_true(is.finite(average_effects(f, "x")$std.error)); expect_equal(refit_response(f, d$none, hessian = FALSE)$loglik, g$loglik, tolerance = 1e-6)
    expect_error(turboglmm(I(2 * y) ~ x + (1 | a), d, ordbeta), "from 0 to 1")
    skip_if_not_installed("glmmTMB"); h <- suppressWarnings(glmmTMB::glmmTMB(y ~ x + (1 | a), d, family = glmmTMB::ordbeta()))
    expect_equal(f$loglik, as.numeric(logLik(h)), tolerance = 1e-6); expect_equal(unname(f$aux$cuts), unname(h$fit$par[names(h$fit$par) == "psi"]) , tolerance = 1e-3)
})

test_that("fits are accurate when a dispersion parameter approaches its limit", {
    # The data have no overdispersion or heavy tails, so that the parameter is large or infinite. Subtraction of gamma functions
    # with large arguments made the likelihood inaccurate, and some fits did not converge.
    sim <- function(seed, draw) { set.seed(seed); d <- data.frame(id = gl(20, 8), x = rnorm(160)); d$y <- draw(d$x + rnorm(20)[d$id]); d }
    fit <- function(f, d, family) expect_no_warning(turboglmm(f, d, family, nAGQ = 1, REML = FALSE))
    count <- function(eta) rpois(160, exp(5 + 0.3 * eta))
    cases <- list(list(y ~ x + (1 | id), function(eta) eta + rnorm(160), t_family(), gaussian()), list(y ~ x + (1 | id), count, nbinom2(), poisson()), list(y ~ x + (1 | id), count, nbinom1(), poisson()),
                  list(cbind(y, 200 - y) ~ x + (1 | id), function(eta) rbinom(160, 200, plogis(0.4 * eta)), betabinomial(), binomial()))
    for (cs in cases) for (seed in 5001:5012) {
        d <- sim(seed, cs[[2]]); a <- fit(cs[[1]], d, cs[[3]]); expect_gt(as.numeric(logLik(a)) - as.numeric(logLik(fit(cs[[1]], d, cs[[4]]))), -1e-6) # the limit is a special case
        if (seed == 5001) for (k in 1:5) { e <- d; e$x <- d$x * (1 + 1e-14 * (-1)^(seq_len(160) %/% k)); expect_equal(as.numeric(logLik(fit(cs[[1]], e, cs[[3]]))), as.numeric(logLik(a)), tolerance = 1e-10) }
    }
    for (k in 1:5) { # little variation around the mean
        d <- sim(5000 + k, function(eta) exp(0.3 * eta + 1e-5 * rnorm(160))); expect_equal(sigma(fit(y ~ x + (1 | id), d, Gamma("log"))), 1e-5, tolerance = 0.2)
        d <- sim(5000 + k, function(eta) plogis(0.3 * eta + 1e-4 * rnorm(160))); expect_gt(fit(y ~ x + (1 | id), d, beta_family())$aux$disp, 15)
    }
})

test_that("negative binomial scores retain precision for large counts", {
    f <- list(code = family_table$nbinom2$code, link_code = link_codes[["log"]],
              disp = TRUE, shape = FALSE, zi = FALSE, ncat = 0L)
    y <- 7914755
    mu <- 1e7
    theta <- 0.3
    score <- theta * (y - mu) / (theta + mu)
    # Zero inflation uses the generic calculation. For y > 0 the score is unchanged.
    for (zi in c(FALSE, TRUE)) {
        f$zi <- zi
        r <- family_eval_cpp(f, y, 1, 1, log(mu), log(theta), 0, -2, TRUE)
        expect_lt(abs(r$s2 - score), 1e-13)
        expect_lt(abs(r$deriv[1, 1] - score), 1e-13)
    }
})
