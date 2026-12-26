# Correlated residuals, checked against a likelihood computed from the full covariance matrix.
make_cor <- function(seed = 11, m = 40) {
    set.seed(seed); d <- do.call(rbind, lapply(seq_len(m), function(i) { n <- sample(3:6, 1); data.frame(id = i, visit = sort(sample(1:6, n)), t = sort(runif(n, 0, 10)), u = runif(n), v = runif(n)) }))
    d$site <- factor((d$id - 1) %/% 5); d$id <- factor(d$id); n <- nrow(d); d$x <- rnorm(n); d$w <- runif(n, 0.5, 2)
    d$y <- 1 + 0.5 * d$x + rnorm(m)[d$id] * 0.6 + unlist(lapply(split(d$t, d$id), function(t) as.numeric(t(chol(exp(-as.matrix(dist(t)) / 3))) %*% rnorm(length(t)))))
    d[sample(n), ]
}
dense_loglik <- function(f, d, R) {
    n <- nrow(d); X <- cbind(1, d$x); s <- sqrt(exp(as.numeric(model.matrix(f$spec$disp_fixed, d) %*% f$aux$disp)) / d$w)
    R <- matrix(R, n) * outer(d$id, d$id, "=="); diag(R) <- 1; V <- R * tcrossprod(s)
    for (k in seq_along(f$Sigma)) { g <- d[[names(f$Sigma)[k]]]; Z <- if (ncol(f$Sigma[[k]]) > 1L) X else X[, 1L, drop = FALSE]; V <- V + (Z %*% f$Sigma[[k]] %*% t(Z)) * outer(g, g, "==") }
    W <- solve(V); A <- crossprod(X, W); b <- solve(A %*% X, A %*% d$y); r <- d$y - X %*% b
    l <- -0.5 * (n * log(2 * pi) + determinant(V)$modulus + sum(r * (W %*% r))); if (f$REML) l <- l - 0.5 * determinant(A %*% X)$modulus + log(2 * pi)
    list(loglik = as.numeric(l), beta = as.numeric(b))
}
structures <- list(ar1 = ~ ar1(visit | id), cs = ~ cs(1 | id), exp = ~ exp(t | id), exp2 = ~ exp(u + v | id), gau = ~ gau(u + v | id), toep = ~ toep(visit | id), us = ~ us(visit | id))

test_that("likelihood, estimates, and gradient are exact for every structure", {
    d <- make_cor(); lag <- abs(outer(d$visit, d$visit, "-")); D <- as.matrix(dist(d$t)); D2 <- as.matrix(dist(d[c("u", "v")]))
    for (s in names(structures)) for (REML in c(TRUE, FALSE)) {
        fo <- if (s %in% c("ar1", "exp", "exp2")) y ~ x + (1 + x | site) else if (s == "us") y ~ x else y ~ x + (1 | site)
        f <- turboglmm(fo, d, weights = w, dispformula = if (s %in% c("cs", "us")) ~ visit else ~ 1, correlation = structures[[s]], REML = REML)
        r <- residual_correlation(f); n <- nrow(d)
        R <- switch(s, ar1 = r^lag, cs = rep(r, n^2), exp = exp(-D / r), exp2 = exp(-D2 / r), gau = exp(-(D2 / r)^2), toep = r[lag + 1L], us = r[cbind(rep(as.character(d$visit), n), rep(as.character(d$visit), each = n))])
        ref <- dense_loglik(f, d, unname(R)); expect_equal(as.numeric(logLik(f)), ref$loglik, tolerance = 1e-9, info = s); expect_equal(unname(fixef(f)), ref$beta, tolerance = 1e-6, info = s)
        ptr <- engine_new_cpp(engine_of(f)$model$data); set.seed(1); p <- f$internal$psi + rnorm(length(f$internal$psi), 0, 0.05)
        g <- engine_eval_cpp(ptr, p, REML, TRUE, 1e-14)$gradient; expect_equal(as.numeric(g), as.numeric(num_jacobian(function(x) engine_eval_cpp(ptr, x, REML, FALSE, 1e-14)$value, p)), tolerance = 1e-5, info = s)
        if (!REML) expect_equal(colSums(engine_scores_cpp(engine_of(f)$ptr, p, 0, 0, as.integer(d$site)[engine_of(f)$model$perm] - 1L, nlevels(d$site))), -as.numeric(g), tolerance = 1e-6, info = s)
    }
})
test_that("results agree with nlme", {
    skip_if_not_installed("nlme"); O <- as.data.frame(nlme::Ovary); O$Mare <- factor(as.character(O$Mare)); O$k <- ave(O$Time, O$Mare, FUN = seq_along)
    f <- turboglmm(follicles ~ sin(2 * pi * Time) + cos(2 * pi * Time) + (1 | Mare), O, correlation = ~ ar1(k | Mare))
    g <- nlme::lme(follicles ~ sin(2 * pi * Time) + cos(2 * pi * Time), O, random = ~ 1 | Mare, correlation = nlme::corAR1(form = ~ k | Mare))
    expect_equal(as.numeric(logLik(f)), as.numeric(logLik(g)), tolerance = 1e-8); expect_equal(unname(fixef(f)), unname(nlme::fixef(g)), tolerance = 1e-5); expect_equal(unname(sqrt(diag(vcov(f)))), unname(sqrt(diag(vcov(g)))), tolerance = 1e-4)
    D <- as.data.frame(nlme::Orthodont); D$Subject <- factor(as.character(D$Subject)); D$v <- factor(D$age)
    f <- turboglmm(distance ~ Sex * v, D, dispformula = ~ v, correlation = ~ us(v | Subject))
    g <- nlme::gls(distance ~ Sex * v, D, correlation = nlme::corSymm(form = ~ as.integer(v) | Subject), weights = nlme::varIdent(form = ~ 1 | v))
    expect_equal(as.numeric(logLik(f)), as.numeric(logLik(g)), tolerance = 1e-8); expect_equal(unname(diag(vcov(f))), unname(diag(vcov(g))), tolerance = 1e-4)
    expect_equal(unname(residuals(f, "normalized")), as.numeric(residuals(g, "normalized")), tolerance = 1e-3)
    s <- summary(f)$coefficients$cond; expect_equal(unname(s["SexFemale", "df"]), 25, tolerance = 0.15)
})
test_that("methods work with correlated residuals", {
    d <- make_cor(3, 60); f <- turboglmm(y ~ x + (1 | site), d, correlation = ~ exp(t | id))
    expect_output(print(summary(f)), "Correlation of the residuals: exp\\(t \\| id\\)"); expect_true("range(residual)" %in% names(f$varpar))
    ci <- confint(f, component = "varpar", method = "profile"); expect_true(all(ci[, 1] <= exp(f$varpar) & ci[, 2] >= exp(f$varpar)))
    expect_equal(unname(fitted(f)), unname(predict(f, d)), tolerance = 1e-10); expect_error(hatvalues(f), "correlated residuals")
    expect_equal(update(f, . ~ .)$loglik, f$loglik, tolerance = 1e-8); r <- cluster_robust(f); expect_identical(r$robust$cluster, "site"); expect_true(all(is.finite(vcov(r))))
    g <- turboglmm(y ~ x, d, correlation = ~ exp(t | id)); expect_identical(cluster_robust(g)$robust$cluster, "id"); expect_error(cluster_robust(g, ~ visit), "more than one cluster")
    y <- as.matrix(simulate(g, 4000, seed = 1)); i <- which(d$id == d$id[1L]); r <- residual_correlation(g); expect_lt(max(abs(cor(t(y[i, ])) - exp(-as.matrix(dist(d$t[i])) / r))), 0.08)
    expect_equal(mean(apply(y, 1, sd)), sigma(g), tolerance = 0.02)
    m <- turboglmm_many(~ x, d, cbind(a = d$y, b = d$y + d$x), correlation = ~ exp(t | id)); expect_equal(m$fits$logLik[1L], g$loglik, tolerance = 1e-7)
})
test_that("problems with the correlation are explained", {
    d <- make_cor()
    expect_error(turboglmm(y ~ x, d, correlation = ~ time | id), "one-sided formula"); expect_error(turboglmm(y ~ x, d, correlation = ~ ar1(t | id)), "irregular times")
    expect_error(turboglmm(y ~ x + (1 | visit), d, correlation = ~ ar1(visit | id)), "must be constant"); expect_error(turboglmm(y ~ x, rbind(d, d[1, ]), correlation = ~ ar1(visit | id)), "same position")
    expect_error(turboglmm(I(y > 0) ~ x, d, binomial, correlation = ~ ar1(visit | id)), "exp(time | id)", fixed = TRUE); expect_error(turboglmm(y ~ x, d, correlation = ~ exp(1 | id)), "needs a position")
    set.seed(2); k <- expand.grid(v = 1:6, id = factor(1:5)); k$y <- rnorm(30); expect_warning(f <- turboglmm(y ~ 1, k, correlation = ~ us(v | id)), "too few groups")
    expect_true("problem" %in% check_fit(f)$status)
})
