# Random effects in the zero-inflation and dispersion models.
set.seed(101); n <- 1200; d <- data.frame(id = factor(rep(1:40, 30)), site = factor(sample(8, n, TRUE)), x = rnorm(n), z = rnorm(n))
e <- 0.6 + 0.4 * d$x + rnorm(40, sd = 0.6)[d$id]; lz <- -0.8 + 0.5 * d$z + rnorm(40, sd = 0.9)[d$id]; ld <- 0.3 + 0.3 * d$z + rnorm(40, sd = 0.5)[d$id]
d$g <- e + rnorm(n) * exp(ld / 2); d$k <- rnbinom(n, mu = exp(e), size = exp(ld)) * rbinom(n, 1, plogis(-lz)); d$p <- rpois(n, exp(e)) * rbinom(n, 1, plogis(-lz))
both <- turboglmm(k ~ x + (1 | id), d, nbinom2(), ziformula = ~ z + (1 | id), dispformula = ~ z + (1 | id), nAGQ = 1)

test_that("the gradient is exact with several predictors", {
    fits <- list(both, turboglmm(g ~ x + (1 | id), d, dispformula = ~ z + (1 + z | id)), turboglmm(p ~ x + (1 | site), d, poisson, ziformula = ~ z + (1 | id), nAGQ = 1),
                 turboglmm(g ~ x + (1 | id), d, t_family(), dispformula = ~ (1 | site), nAGQ = 1))
    for (m in fits) {
        expect_true(m$fit$converged); ptr <- turboglmm:::engine_of(m)$ptr; set.seed(3); psi <- m$internal$psi + rnorm(length(m$internal$psi), sd = 0.1)
        f <- function(v) turboglmm:::engine_eval_cpp(ptr, v, m$REML, FALSE, 1e-18)$value
        g <- turboglmm:::engine_eval_cpp(ptr, psi, m$REML, TRUE, 1e-18)$gradient; h <- 3e-4
        num <- vapply(seq_along(psi), function(j) { e <- replace(0 * psi, j, h); (8 * (f(psi + e) - f(psi - e)) - (f(psi + 2 * e) - f(psi - 2 * e))) / (12 * h) }, 0)
        expect_lt(max(abs(g - num)), 1e-5)
    }
})
test_that("the likelihood is that of a direct Laplace approximation", {
    # one group at a time: minimize over three random effects and use a numerical Hessian
    skip_if_not_installed("numDeriv"); b <- fixef(both); bz <- fixef(both, "zi"); bd <- fixef(both, "disp"); s <- exp(both$varpar)
    ll <- vapply(levels(d$id), function(j) {
        r <- d[d$id == j, ]
        f <- function(u) { mu <- exp(b[1] + b[2] * r$x + s[1] * u[1]); pz <- plogis(bz[1] + bz[2] * r$z + s[2] * u[2]); th <- exp(bd[1] + bd[2] * r$z + s[3] * u[3])
            sum(u^2) / 2 - sum(log((r$k == 0) * pz + (1 - pz) * dnbinom(r$k, mu = mu, size = th))) }
        o <- optim(c(0, 0, 0), f, function(u) numDeriv::grad(f, u), method = "BFGS", control = list(reltol = 1e-16)); -o$value - 0.5 * determinant(numDeriv::hessian(f, o$par))$modulus[1]
    }, 0)
    expect_equal(sum(ll), as.numeric(logLik(both)), tolerance = 1e-5)
})
test_that("fits agree with glmmTMB", {
    skip_on_cran(); skip_if_not_installed("glmmTMB")
    t <- suppressWarnings(glmmTMB::glmmTMB(k ~ x + (1 | id), data = d, family = glmmTMB::nbinom2(), ziformula = ~ z + (1 | id), dispformula = ~ z + (1 | id)))
    skip_if(is.na(logLik(t)), "glmmTMB did not converge"); w <- glmmTMB::fixef(t); expect_equal(as.numeric(logLik(both)), as.numeric(logLik(t)), tolerance = 1e-8); expect_equal(unlist(fixef(both, "all")), unlist(w[c("cond", "disp", "zi")]), tolerance = 1e-3, ignore_attr = TRUE)
    expect_equal(vcov(both, "zi"), vcov(t)$zi, tolerance = 2e-2, ignore_attr = TRUE); r <- glmmTMB::ranef(t); expect_equal(ranef(both)[["zi~id"]][, 1], r$zi$id[, 1], tolerance = 1e-3); expect_equal(ranef(both)[["disp~id"]][, 1], r$disp$id[, 1], tolerance = 1e-3)
    for (v in c("response", "conditional", "zprob", "disp")) expect_equal(unname(predict(both, type = v)), unname(predict(t, type = v)), tolerance = 1e-3)
})
test_that("predictions use the random effects of every part", {
    nd <- d[1:7, ]; b <- fixef(both, "zi"); r <- ranef(both)[["zi~id"]][as.character(nd$id), 1]
    expect_equal(unname(predict(both, nd, type = "zprob")), unname(plogis(b[1] + b[2] * nd$z + r))); expect_equal(unname(predict(both, nd, type = "zprob", re.form = NA)), unname(plogis(b[1] + b[2] * nd$z)))
    expect_equal(predict(both, nd), predict(both)[1:7]); expect_equal(unname(fitted(both)), unname(predict(both))); expect_equal(predict(both, nd, type = "disp"), predict(both, type = "disp")[1:7])
    # averages over independent random effects of the two predictors
    s <- exp(both$varpar); m <- fixef(both); i <- 3L
    mean0 <- exp(m[[1]] + m[[2]] * nd$x[i] + s[[1]]^2 / 2); p <- integrate(function(u) plogis(-(b[[1]] + b[[2]] * nd$z[i]) - s[[2]] * u) * dnorm(u), -Inf, Inf, rel.tol = 1e-10)$value
    expect_equal(unname(predict(both, nd, marginal = TRUE))[i], mean0 * p, tolerance = 1e-8)
    pl <- predict(both, nd, type = "link", se.fit = TRUE); expect_true(all(is.finite(pl$se.fit) & pl$se.fit > 0)); expect_equal(unname(residuals(both, "response")), d$k - unname(fitted(both)))
    new <- transform(nd, id = "new"); expect_equal(unname(predict(both, new, allow.new.levels = TRUE)), unname(predict(both, nd, re.form = NA)))
})
test_that("other methods work with several predictors", {
    expect_named(coef(both), "id"); expect_equal(nrow(as.data.frame(VarCorr(both))), 3L); expect_output(print(summary(both)), "zi~id")
    y <- simulate(both, 300, seed = 4); expect_equal(mean(as.matrix(y)), mean(predict(both, marginal = TRUE)), tolerance = 0.03); expect_equal(mean(as.matrix(y) == 0), mean(d$k == 0), tolerance = 0.05)
    m <- cluster_robust(both); s <- turboglmm:::engine_scores_cpp(turboglmm:::engine_of(both)$ptr, both$internal$psi, 0, 0, integer(), 0L); expect_lt(max(abs(colSums(s))), 1e-3); expect_true(all(is.finite(diag(vcov(m, "all")))))
    a <- update(both, dispformula = ~ z); expect_gt(anova(a, both)[2, "Chisq"], 0); expect_true(all(is.finite(confint(both)))); expect_true(all(is.finite(residuals(both, "quantile"))))
    expect_equal(as.numeric(logLik(refit_response(both, d$k))), as.numeric(logLik(both)), tolerance = 1e-8)
    expect_error(check_laplace(update(both, dispformula = ~ (1 | site))), "one grouping factor"); expect_error(correct_laplace(both), "main formula"); expect_error(update(both, dispformula = ~ (1 | site), nAGQ = 5), "one grouping factor")
    expect_error(turboglmm(p ~ x, d, tweedie(), dispformula = ~ (1 | id)), "tweedie"); r <- residuals(both, "quantile"); expect_lt(abs(sd(r) - 1), 0.1)
})
test_that("a model may have random effects only outside the mean, and dispersion effects make Gaussian models inexact", {
    m <- turboglmm(p ~ x, d, poisson, ziformula = ~ (1 | id)); expect_true(m$fit$converged); expect_length(coef(m), 0L); expect_true(all(is.finite(summary(m, ddf = "between-within")$coefficients$cond[, 2])))
    g <- turboglmm(g ~ x + (1 | id), d, dispformula = ~ (1 | id)); expect_true(g$REML); expect_equal(summary(g)$ddf, "between-within"); expect_true(is.na(sigma(g))); expect_output(print(g), "Laplace")
    expect_equal(exp(g$varpar[["sd((Intercept)|disp~id)"]]), 0.5, tolerance = 0.4)
    K <- 0.5^abs(outer(1:40, 1:40, "-")); dimnames(K) <- list(1:40, 1:40); k <- turboglmm(p ~ x + (1 | id), d, poisson, ziformula = ~ (1 | id), cov = list(id = K)); expect_true(k$fit$converged); expect_equal(unname(predict(k, d[1:5, ])), unname(predict(k)[1:5]))
})
test_that("quadrature with several predictors is accurate and has the right gradient", {
    set.seed(7); r <- data.frame(id = factor(rep(1:30, each = 6)), x = rnorm(180), z = rnorm(180)); r$y <- rpois(180, exp(0.5 + 0.4 * r$x + rnorm(30, sd = 0.6)[r$id])) * rbinom(180, 1, plogis(0.5 - 0.5 * r$z - rnorm(30)[r$id]))
    m <- turboglmm(y ~ x + (1 | id), r, poisson, ziformula = ~ z + (1 | id), nAGQ = 15); expect_true(m$fit$converged); b <- fixef(m); g <- fixef(m, "zi"); s <- exp(m$varpar)
    ll <- vapply(levels(r$id), function(j) { # independent double integral
        d <- r[r$id == j, ]; u <- seq(-7, 7, length.out = 141); L <- outer(dnorm(u, log = TRUE), dnorm(u, log = TRUE), "+") + 2 * log(u[2] - u[1])
        for (i in seq_len(nrow(d))) { q <- plogis(g[1] + g[2] * d$z[i] + s[2] * u); L <- L + log(outer(dpois(d$y[i], exp(b[1] + b[2] * d$x[i] + s[1] * u)), 1 - q) + (d$y[i] == 0) * rep(q, each = 141)) }
        log(sum(exp(L))) }, 0)
    expect_equal(as.numeric(logLik(m)), sum(ll), tolerance = 1e-5)
    # Fisher's identity: the gradient is that of the integral, up to quadrature error
    ptr <- turboglmm:::engine_of(m)$ptr; gh <- turboglmm:::gauss_hermite(25); lw <- log(gh$weight); psi <- m$internal$psi + 0.05; f <- function(v) as.numeric(turboglmm:::engine_agq_value_cpp(ptr, v, gh$node, lw)); h <- 1e-3
    num <- vapply(seq_along(psi), function(j) { e <- replace(0 * psi, j, h); (8 * (f(psi + e) - f(psi - e)) - (f(psi + 2 * e) - f(psi - 2 * e))) / (12 * h) }, 0); an <- attr(turboglmm:::engine_agq_value_cpp(ptr, psi, gh$node, lw, TRUE), "gradient"); expect_lt(max(abs(num - an)), 1e-4)
    # The posterior can have tails as wide as the prior: leaving out distant nodes would leave an error that more points do not remove
    val <- function(k) { q <- turboglmm:::gauss_hermite(k); as.numeric(turboglmm:::engine_agq_value_cpp(ptr, psi, q$node, log(q$weight))) }; expect_lt(abs(val(41) - val(61)), 1e-6)
    sc <- turboglmm:::engine_scores_cpp(ptr, psi, gh$node, lw, integer(), 0L); expect_lt(max(abs(colSums(sc) + an)), 1e-8); expect_true(all(is.finite(vcov(cluster_robust(m)))))
})
test_that("an infinite peak of the Laplace approximation is avoided", {
    set.seed(148); d <- NULL
    for (seed in 1:12) { # small groups with many zeros
        set.seed(seed); d <- data.frame(id = factor(rep(1:20, each = 5)), x = rnorm(100)); d$y <- rpois(100, exp(-0.3 + 0.4 * d$x + rnorm(20, sd = 0.5)[d$id])) * rbinom(100, 1, plogis(0.5 - rnorm(20)[d$id])); if (sum(d$y > 0) < 5) next
        m <- suppressWarnings(turboglmm(y ~ x + (1 | id), d, poisson, ziformula = ~ (1 | id))); expect_true(m$fit$converged); expect_true(all(is.finite(unlist(m$condvar)))); expect_lt(max(m$varpar), log(8.1))
    }
})
test_that("the zero-inflation coefficients are printed", {
    set.seed(3); d <- data.frame(id = factor(rep(1:20, each = 10)), x = rnorm(200)); d$y <- rpois(200, exp(1 + rnorm(20, sd = 0.4)[d$id])) * rbinom(200, 1, 0.7)
    expect_output(print(turboglmm(y ~ x + (1 | id), d, poisson, ziformula = ~ x)), "Zero-inflation model \\(logit scale\\):\n *\\(Intercept\\) +x")
    m <- turboglmm_many(~ x + (1 | id), d, "y", poisson, ddf = "between-within"); s <- summary(turboglmm(y ~ x + (1 | id), d, poisson), ddf = "between-within")$coefficients$cond
    expect_equal(as.data.frame(m)$p.value, unname(s[, ncol(s)]), tolerance = 1e-6)
})
