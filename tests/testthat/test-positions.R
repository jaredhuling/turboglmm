# Random effects at positions in time or space, compared with dense calculations in plain R.
set.seed(731); pd <- data.frame(id = factor(rep(1:16, times = rep(c(3, 5, 7, 9), 4)))); pn <- nrow(pd)
pd$t <- round(runif(pn, 0, 10), 2); pd$x <- rnorm(pn); pd$u <- runif(pn); pd$v <- runif(pn); pd$visit <- ave(pd$x, pd$id, FUN = function(z) sort(sample(1:14, length(z)))); pd$g <- factor(sample(1:6, pn, TRUE)); pd <- rbind(pd, pd[c(2, 30, 60), ]); pn <- nrow(pd)
psame <- outer(as.integer(pd$id), as.integer(pd$id), "==") * 1; pb <- as.numeric(t(chol(psame * exp(-as.matrix(dist(pd$t)) / 2) + diag(1e-9, pn))) %*% rnorm(pn))
pd$y <- 1 + 0.5 * pd$x + pb + rnorm(pn, sd = 0.6); pd$c <- rpois(pn, exp(0.5 + 0.3 * pd$x + 0.7 * pb)); pd$b <- rbinom(pn, 1, plogis(0.3 * pd$x + pb))
kern <- list(exp = function(h, r) exp(-h / r), gau = function(h, r) exp(-(h / r)^2) + 1e-8 * (h == 0), mat = function(h, r) { a <- sqrt(3) * h / r; (1 + a) * exp(-a) + 1e-8 * (h == 0) },
             mat25 = function(h, r) { a <- sqrt(5) * h / r; (1 + a + a^2 / 3) * exp(-a) + 1e-8 * (h == 0) }, ar1 = function(h, r) r^h)
dense_laplace <- function(y, eta0, V, fam, sd = 1) {
    n <- length(y); if (fam == "gaussian") { U <- chol(V + diag(sd^2, n)); z <- backsolve(U, y - eta0, transpose = TRUE); return(list(ll = -n / 2 * log(2 * pi) - sum(log(diag(U))) - sum(z^2) / 2, b = as.numeric(V %*% backsolve(U, z)))) }
    b <- numeric(n); step <- function() { m <- if (fam == "poisson") exp(eta0 + b) else plogis(eta0 + b); w <<- if (fam == "poisson") m else m * (1 - m); solve(diag(n) + w * V, w * b + y - m) }; w <- 0
    for (i in 1:100) { bn <- as.numeric(V %*% step()); d <- max(abs(bn - b)); b <- bn; if (d < 1e-12) break }
    a <- step(); l <- if (fam == "poisson") dpois(y, exp(eta0 + b), log = TRUE) else dbinom(y, 1, plogis(eta0 + b), log = TRUE)
    list(ll = sum(l) - sum(a * b) / 2 - as.numeric(determinant(diag(n) + w * V)$modulus) / 2, b = b)
}
pdist <- function(...) as.matrix(dist(cbind(...)))
range_of <- function(f) { z <- f$varpar[grep("^(range|cor)\\(", names(f$varpar))]; if (startsWith(names(z), "cor")) tanh(z[[1]]) else exp(z[[1]]) }

test_that("likelihood, modes, and gradients are exact for processes in time and space", {
    all1 <- psame * 0 + 1
    cases <- list(list(y ~ x + exp(t | id), "gaussian", "exp", pdist(pd$t), psame), list(c ~ x + exp(t | id), "poisson", "exp", pdist(pd$t), psame), list(b ~ x + mat(t | id), "binomial", "mat", pdist(pd$t), psame),
                  list(c ~ x + mat(u + v | id, nu = 2.5), "poisson", "mat25", pdist(pd$u, pd$v), psame), list(c ~ x + exp(u + v | 1), "poisson", "exp", pdist(pd$u, pd$v), all1), list(c ~ x + gau(t | id), "poisson", "gau", pdist(pd$t), psame), list(c ~ x + ar1(visit | id), "poisson", "ar1", pdist(pd$visit), psame))
    for (q in cases) {
        f <- turboglmm(q[[1]], pd, q[[2]], REML = FALSE, nAGQ = 1); eta0 <- as.numeric(cbind(1, pd$x) %*% fixef(f)); V <- exp(2 * f$varpar[[1]]) * q[[5]] * kern[[q[[3]]]](q[[4]], range_of(f))
        ref <- dense_laplace(pd[[as.character(q[[1]][[2]])]], eta0, V, q[[2]], sigma(f)); lab <- deparse1(q[[1]])
        expect_equal(as.numeric(logLik(f)), ref$ll, tolerance = 1e-8, info = lab); expect_equal(unname(predict(f, type = "link")) - eta0, ref$b, tolerance = 1e-6, info = lab)
        expect_lt(gradient_error(model_of(f), c(f$internal$beta, f$internal$theta, f$internal$aux) + 0.1), 1e-6)
    }
})
test_that("gradients and scores are exact with other terms and in other predictors", {
    for (q in list(list(c ~ x + (x | id) + exp(t | id)), list(c ~ x + (1 | id) + exp(t | g)), list(c ~ x + exp(t | id) + mat(u + v | id)), list(c ~ x + (1 | id), ziformula = ~ exp(t | id)))) {
        f <- suppressWarnings(do.call(turboglmm, c(q, list(data = pd, family = poisson(), nAGQ = 1)))); M <- model_of(f); psi <- c(f$internal$beta, pmin(f$internal$theta, 3), f$internal$aux) + 0.1; ptr <- turboglmm:::engine_new_cpp(M$data)
        expect_lt(gradient_error(M, psi), 1e-4); expect_equal(abs(colSums(turboglmm:::engine_scores_cpp(ptr, psi, numeric(), numeric(), rep(0L, pn), 1L))), abs(engine_grad(ptr, psi)), tolerance = 1e-6) # the numerical derivative has this error with zero inflation
    }
    set.seed(2); K <- 230; big <- data.frame(u = runif(K), v = runif(K))[sample(K, 400, TRUE), ]; big$x <- rnorm(400); big$y <- rpois(400, exp(0.3 + sin(5 * big$u) + 0.2 * big$x)) # one large block
    f <- turboglmm(y ~ x + exp(u + v | 1), big, poisson); expect_lt(gradient_error(model_of(f), c(f$internal$beta, f$internal$theta) + 0.1), 1e-6)
})
test_that("predictions at new positions agree with the dense calculation", {
    d <- pd[!duplicated(pd[c("id", "t")]), ]; n <- nrow(d); nd <- data.frame(id = factor(c(1, 1, 2, 16, 99)), t = c(d$t[d$id == 1][1], 3.33, 5, 11.5, 4), x = c(0, 1, -1, 0.5, 0)); same <- outer(as.character(d$id), as.character(d$id), "=="); sn <- outer(as.character(nd$id), as.character(d$id), "==")
    f <- turboglmm(c ~ x + exp(t | id), d, poisson); s2 <- exp(2 * f$varpar[[1]]); r <- range_of(f); V <- s2 * same * exp(-abs(outer(d$t, d$t, "-")) / r); C <- s2 * sn * exp(-abs(outer(nd$t, d$t, "-")) / r)
    X <- cbind(1, d$x); Xn <- cbind(1, nd$x); eta <- predict(f, type = "link"); w <- exp(eta); A <- C %*% solve(V); H <- rbind(cbind(crossprod(X, w * X), t(X * w)), cbind(X * w, diag(w) + solve(V))); J <- cbind(Xn, A)
    p <- predict(f, nd, type = "link", se.fit = TRUE, allow.new.levels = TRUE); expect_equal(unname(p$fit), as.numeric(Xn %*% fixef(f) + A %*% (eta - as.numeric(X %*% fixef(f)))), tolerance = 1e-7)
    known <- sqrt(rowSums((J %*% solve(H)) * J) + s2 - rowSums(A * C)); expect_true(all(p$se.fit > known * (1 - 1e-3))); # se.fit includes the uncertainty of the variance parameters
    where <- turboglmm:::position_lookup(model_of(f)$terms[[1L]], nd, TRUE); v <- turboglmm:::newrow_variance(f, cbind(`(Intercept)` = 1, x = nd$x), list(matrix(1, 5L, 1L)), list(where), known = TRUE); expect_equal(sqrt(v), known, tolerance = 1e-6)
    expect_equal(unname(predict(f, d)), unname(fitted(f))); expect_error(predict(f, nd), "allow.new.levels"); expect_error(predict(f, nd["x"]), "not in 'newdata'")
    expect_error(predict(turboglmm(c ~ x + ar1(visit | id), pd, poisson), data.frame(id = 1, visit = 1.5, x = 0)), "whole-number")
})
test_that("fits agree with glmmTMB", {
    skip_if_not_installed("glmmTMB"); skip_on_cran(); d <- pd; d$pos <- glmmTMB::numFactor(d$t); d$xy <- glmmTMB::numFactor(d$u, d$v); d$one <- factor(1)
    a <- turboglmm(c ~ x + exp(t | id), d, poisson); b <- suppressWarnings(glmmTMB::glmmTMB(c ~ x + ou(0 + pos | id), d, poisson)); expect_gt(as.numeric(logLik(a)), as.numeric(logLik(b)) - 1e-3); if (abs(logLik(a) - logLik(b)) < 1e-3) expect_equal(fixef(a), glmmTMB::fixef(b)$cond, tolerance = 1e-2) # the likelihood can have two maxima
    e <- turboglmm(c ~ x + exp(0 + xy | one), d, poisson); expect_equal(as.numeric(logLik(e)), as.numeric(logLik(turboglmm(c ~ x + exp(u + v | 1), d, poisson))), tolerance = 1e-8) # coordinates from numFactor()
})
test_that("methods work with processes", {
    f <- turboglmm(c ~ x + exp(t | id), pd, poisson); g <- turboglmm(y ~ x + mat(u + v | 1), pd)
    expect_output(print(f), "Range of exp\\(t\\) in id"); expect_output(print(summary(g)), "Range of mat\\(u \\+ v\\)"); expect_equal(nrow(ranef(f)$id), nrow(unique(pd[c("id", "t")]))); expect_equal(ncol(simulate(f, 3)), 3L)
    r <- test_random(f); expect_equal(r$npar, 2); expect_equal(r$statistic, 2 * (as.numeric(logLik(f)) - as.numeric(logLik(turboglmm(c ~ x, pd, poisson)))), tolerance = 1e-6); expect_match(rownames(r), "exp(t | id)", fixed = TRUE)
    if (requireNamespace("generics", quietly = TRUE)) expect_true("range__exp(t)" %in% generics::tidy(f)$term)
    expect_error(cluster_robust(g), "clusters"); expect_true(all(is.finite(diag(vcov(cluster_robust(f)))))); expect_equal(dim(confint(f, component = "varpar")), c(2L, 2L))
    s <- simulate(g, 3000, seed = 5, re.form = NA); V <- cov(t(as.matrix(as.data.frame(s)))); W <- exp(2 * g$varpar[[1]]) * kern$mat(pdist(pd$u, pd$v), range_of(g)) + diag(sigma(g)^2, pn); expect_lt(max(abs(V - W) / sqrt((W^2 + outer(diag(W), diag(W))) / 3000)), 5)
})
test_that("degenerate processes keep valid standard errors and are explained", {
    set.seed(12); d <- data.frame(id = factor(rep(1:12, each = 6)), t = runif(72, 0, 10), x = rnorm(72)); d$y <- rpois(72, 2); f <- turboglmm(y ~ x + exp(t | id), d, poisson); g <- glm(y ~ x, poisson, d)
    expect_true(all(is.finite(diag(vcov(f))))); if (any(f$singular)) expect_equal(unname(sqrt(diag(vcov(f)))), unname(sqrt(diag(vcov(g)))), tolerance = 1e-3)
    set.seed(3); d$y <- rpois(72, exp(1 + rnorm(12)[d$id])); f <- turboglmm(y ~ x + exp(t | id), d, poisson); h <- turboglmm(y ~ x + (1 | id), d, poisson, nAGQ = 1) # a random intercept is a process with an infinite range
    expect_gt(as.numeric(logLik(f)), as.numeric(logLik(h)) - 0.05); if (range_of(f) > 1000) expect_match(paste(check_fit(f)$detail, collapse = " "), "nearly constant within the levels")
    d$y <- rpois(72, exp(1 + rnorm(72))); f <- turboglmm(y ~ x + exp(t | id), d, poisson); expect_true(all(is.finite(diag(vcov(f)))))
})
test_that("unsuitable input gives informative errors", {
    expect_error(turboglmm(c ~ x + (1 | 1), pd, poisson), "constant as their group"); expect_error(turboglmm(c ~ x + mat(0 + factor(visit) | id), pd, poisson), "numeric positions"); expect_error(turboglmm(c ~ x + mat(t | id, nu = 2), pd, poisson), "1.5 or 2.5")
    expect_error(turboglmm(c ~ x + ar1(t | id), pd, poisson), "whole-number"); expect_error(turboglmm(c ~ x + exp(t | id), pd, poisson, nAGQ = 5), "nAGQ > 1 is not available"); expect_error(turboglmm(c ~ x + exp(t | one), transform(pd, one = seq_len(pn)), poisson), "only one position")
    expect_error(turboglmm(y ~ x + exp(t | id), pd, correlation = ~ ar1(visit | id)), "cannot be combined")
})
test_that("residuals can have a Matern correlation", {
    d <- pd[!duplicated(pd[c("id", "t")]), ]; f <- turboglmm(y ~ x, d, correlation = ~ mat(t | id), REML = FALSE); r <- exp(f$varpar[[length(f$varpar)]]); R <- outer(as.integer(d$id), as.integer(d$id), "==") * kern$mat(pdist(d$t), r); diag(R) <- 1
    U <- chol(sigma(f)^2 * R); z <- backsolve(U, d$y - as.numeric(cbind(1, d$x) %*% fixef(f)), transpose = TRUE); expect_equal(as.numeric(logLik(f)), -nrow(d) / 2 * log(2 * pi) - sum(log(diag(U))) - sum(z^2) / 2, tolerance = 1e-7); expect_equal(unname(residual_correlation(f)), r, tolerance = 1e-6, ignore_attr = TRUE)
})
