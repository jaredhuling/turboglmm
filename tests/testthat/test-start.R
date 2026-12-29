# Starting values are the coefficients of the generalized linear model without random effects.
orthogonal <- function(...) { X <- cbind(1, ...); q <- qr.Q(qr(X[, -1, drop = FALSE] - rep(colMeans(X[, -1, drop = FALSE]), each = nrow(X)))); cbind(1, q * sqrt(nrow(X))) }
test_that("the starting values agree with glm()", {
    set.seed(7); n <- 300; X <- orthogonal(rnorm(n), runif(n)); o <- runif(n, -0.5, 0.5); e <- drop(X %*% c(0.5, 0.2, -0.3)); w <- sample(3, n, TRUE); one <- rep(1, n)
    same <- function(y, w, family, tolerance = 1e-4) expect_equal(turboglmm:::glm_start(X, y, w, o, family), unname(coef(glm.fit(X, y, w, offset = o, family = family, control = list(epsilon = 1e-12, maxit = 100)))), tolerance = tolerance)
    same(rpois(n, exp(e + o)), w, poisson()); same(rbinom(n, w, plogis(e + o)) / w, w, quasibinomial()); same(rbinom(n, 1, pnorm(e + o)), one, quasibinomial("probit"))
    same(rgamma(n, 3, 3 / exp(e + o)), w, Gamma("log")); same(exp(e + o) + rnorm(n, 0, 0.01), one, gaussian("log")); same(rpois(n, 4 + e + o), one, poisson("identity"))
})
test_that("starting values are found at the limit of the valid means", {
    # the first group has no events, so that its mean is at the limit zero
    y <- c(0, 0, 0, 3, 5, 4); X <- orthogonal(rep(0:1, each = 3)); m <- drop(X %*% turboglmm:::glm_start(X, y, rep(1, 6), rep(0, 6), poisson("identity"))); expect_lt(max(abs(m - rep(c(0, 4), each = 3))), 1e-3)
    # an update beyond the limit is replaced by the best one inside, which decreases the deviance more than a shorter step
    set.seed(11); x <- cbind(runif(200), runif(200)); y <- rpois(200, pmax(1.2 + 2 * x[, 1] - 3.2 * x[, 2], 0.03)); X <- orthogonal(x); b <- turboglmm:::glm_start(X, y, rep(1, 200), rep(0, 200), poisson("identity")); mu <- drop(X %*% b)
    expect_true(all(mu > 0)); f <- function(b) { m <- drop(X %*% b); if (any(m <= 0)) 1e10 else sum(poisson()$dev.resids(y, m, 1)) }
    best <- min(vapply(1:5, function(i) { s <- c(mean(y), rnorm(2, 0, 0.05)); for (k in 1:6) s <- optim(s, f, control = list(maxit = 5000, reltol = 1e-14))$par; f(s) }, 0)); expect_lt(f(b), best + 0.05)
})
test_that("impossible responses give no starting values, and the model is still fitted", {
    expect_null(turboglmm:::glm_start(cbind(rep(1, 4)), c(-1, 2, 3, 4), rep(1, 4), rep(0, 4), gaussian("log")))
    set.seed(3); d <- data.frame(id = factor(rep(1:20, each = 10)), x = rnorm(200)); d$y <- exp(0.2 * d$x + rnorm(20, 0, 0.2)[d$id]) + rnorm(200); expect_true(any(d$y < 0)); expect_true(is.finite(logLik(suppressWarnings(turboglmm(y ~ x + (1 | id), d, gaussian("log"))))))
})
test_that("the starting values do not depend on the number of threads", {
    old <- turboglmm_threads(1); on.exit(turboglmm_threads(old$threads)); set.seed(2); n <- 20000; X <- orthogonal(rnorm(n), rnorm(n)); y <- rbinom(n, 1, 0.3); f <- function() turboglmm:::glm_start(X, y, rep(1, n), rep(0, n), quasibinomial())
    a <- f(); turboglmm_threads(2); expect_identical(f(), a)
})
