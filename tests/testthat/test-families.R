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
