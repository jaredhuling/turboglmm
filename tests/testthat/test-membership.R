# Multiple membership: rows that belong to several levels of a grouping factor.

member_data <- function(n = 240, m = 30) {
    d <- data.frame(x = rnorm(n), s1 = sample(m, n, TRUE), pen = factor(sample(9, n, TRUE)), row = factor(seq_len(n))); d$s2 <- ifelse(runif(n) < 0.5, d$s1, sample(m, n, TRUE)); d$s2[1:8] <- NA
    d$w1 <- runif(n, 0.1, 0.9); d$w2 <- 1 - d$w1; d$w1[1:8] <- 1; d$w2[1:8] <- NA
    W <- matrix(0, n, m); W[cbind(1:n, d$s1)] <- d$w1; k <- 9:n; W[cbind(k, d$s2[k])] <- W[cbind(k, d$s2[k])] + d$w2[k]; colnames(W) <- 1:m; W <- W[, colSums(W) > 0]
    eta <- 0.3 + 0.4 * d$x + as.numeric(W %*% rnorm(ncol(W), sd = 0.9)) + d$x * as.numeric(W %*% rnorm(ncol(W), sd = 0.4)) + rnorm(9, sd = 0.4)[d$pen]
    d$y <- eta + rnorm(n); d$count <- rpois(n, exp(eta)); d$bin <- rbinom(n, 1, plogis(eta)); list(d = d, W = W)
}
se <- function(f) sqrt(diag(vcov(f)))

test_that("the likelihood and the predictions of a linear model equal those of the normal density", {
    set.seed(8201); D <- member_data(); d <- D$d; W <- D$W; X <- cbind(1, d$x); n <- nrow(d)
    for (REML in c(FALSE, TRUE)) {
        g <- turboglmm(y ~ x + (1 + x | mm(s1, s2, weights = cbind(w1, w2))) + (1 | pen), d, REML = REML)
        S <- g$Sigma[["mm(s1, s2)"]]; V <- tcrossprod(W) * (X %*% S %*% t(X)) + g$Sigma[["pen"]][1L] * outer(d$pen, d$pen, "==") + diag(sigma(g)^2, n)
        A <- crossprod(X, solve(V, X)); b <- solve(A, crossprod(X, solve(V, d$y))); r <- d$y - X %*% b
        l <- -0.5 * (n * log(2 * pi) + as.numeric(determinant(V)$modulus) + sum(r * solve(V, r))) + if (REML) log(2 * pi) - as.numeric(determinant(A)$modulus) / 2 else 0
        expect_equal(as.numeric(logLik(g)), l, tolerance = 1e-9); expect_lt(max(abs(fixef(g) - b) / se(g)), 1e-5); expect_true(g$fit$converged)
        u <- crossprod(W, X * as.numeric(solve(V, d$y - X %*% fixef(g)))) %*% S; expect_lt(max(abs(as.matrix(ranef(g)[["mm(s1, s2)"]])[colnames(W), ] - u)), 1e-7)
    }
    expect_equal(se(g), sqrt(diag(solve(A))), tolerance = 1e-6, ignore_attr = TRUE); expect_equal(g$groups[["mm(s1, s2)"]], ncol(W))
})

test_that("an intercept term is the same model as rows with the covariance matrix W W'", {
    set.seed(8202); D <- member_data(); d <- D$d; K <- list(row = tcrossprod(D$W) + diag(1e-9, nrow(d))); dimnames(K$row) <- list(d$row, d$row)
    for (r in c("y", "count", "bin")) {
        fam <- switch(r, y = gaussian(), count = poisson(), bin = binomial()); d$.r <- d[[r]]
        f <- turboglmm(.r ~ x + (1 | row) + (1 | pen), d, fam, cov = K); g <- turboglmm(.r ~ x + (1 | mm(s1, s2, weights = cbind(w1, w2))) + (1 | pen), d, fam)
        expect_lt(abs(as.numeric(logLik(f) - logLik(g))), 1e-5); expect_lt(max(abs(fixef(f) - fixef(g)) / se(f)), 1e-3); expect_equal(se(g), se(f), tolerance = 1e-3)
        expect_equal(predict(g, se.fit = TRUE)$se.fit, predict(f, se.fit = TRUE)$se.fit, tolerance = 1e-3)
        expect_equal(predict(g, d, type = "link", se.fit = TRUE), predict(g, type = "link", se.fit = TRUE), tolerance = 1e-10)
        if (r == "y") expect_equal(coef(summary(g, ddf = "kenward-roger")), coef(summary(f, ddf = "kenward-roger")), tolerance = 1e-2)
    }
})

test_that("the gradient agrees with differences for dense and sparse storage", {
    set.seed(8203)
    for (large in c(FALSE, TRUE)) {
        if (large) { n <- 2400; m <- 600; d <- data.frame(x = rnorm(n), s1 = sample(m, n, TRUE)); d$s2 <- pmin(m, d$s1 + sample(0:2, n, TRUE)); d$pen <- factor((d$s1 - 1) %/% 60); d$count <- rpois(n, exp(0.2 * d$x + rnorm(m, sd = 0.5)[d$s1])); d$w1 <- 0.7; d$w2 <- 0.3 } else d <- member_data()$d
        g <- turboglmm(count ~ x + (1 + x | mm(s1, s2, weights = cbind(w1, w2))) + (1 | pen), d, poisson); ptr <- turboglmm:::engine_of(g)$ptr; psi <- c(g$internal$beta, g$internal$theta); psi <- psi + rep(c(0.05, -0.05), length.out = length(psi))
        ev <- function(x, grad = FALSE) turboglmm:::engine_eval_cpp(ptr, x, FALSE, grad, 1e-20); a <- ev(psi, TRUE); expect_equal(a$sparse, large); h <- 1e-3
        num <- vapply(seq_along(psi), function(j) { e <- replace(0 * psi, j, h); (8 * (ev(psi + e)$value - ev(psi - e)$value) - ev(psi + 2 * e)$value + ev(psi - 2 * e)$value) / (12 * h) }, 0)
        expect_lt(max(abs(a$gradient - num)), 1e-5 * (1 + max(abs(num))))
    }
})

test_that("the forms of mm() are equivalent", {
    set.seed(8204); D <- member_data(); d <- D$d; W <- D$W; ll <- function(f, data = d, ...) as.numeric(logLik(turboglmm(f, data, poisson, ...)))
    a <- ll(count ~ x + (1 | mm(s1, s2, weights = cbind(w1, w2)))); expect_equal(ll(count ~ x + (1 | mm(W))), a, tolerance = 1e-9)
    expect_equal(ll(count ~ x + (1 | mm(S)), list2env(c(d, S = Matrix::Matrix(W, sparse = TRUE)))), a, tolerance = 1e-9)
    d$W <- W; expect_equal(as.numeric(logLik(turboglmm(count ~ x + (1 | mm(W)), d, poisson, subset = x > -1))), ll(count ~ x + (1 | mm(W)), d[d$x > -1, ]), tolerance = 1e-9)
    expect_equal(ll(count ~ x + (1 | mm(s1, s1))), ll(count ~ x + (1 | s1), nAGQ = 1), tolerance = 1e-8)
    d$h <- ifelse(is.na(d$s2), 1, 0.5); d$k <- ifelse(is.na(d$s2), 0, 0.5); expect_equal(ll(count ~ x + (1 | mm(s1, s2))), ll(count ~ x + (1 | mm(s1, s2, weights = cbind(h, k)))), tolerance = 1e-9) # equal shares
    d$c1 <- paste0("s", d$s1); d$c2 <- factor(ifelse(is.na(d$s2), NA, paste0("s", d$s2))); expect_equal(ll(count ~ x + (1 | mm(c1, c2, weights = cbind(w1, w2)))), a, tolerance = 1e-9)
    expect_equal(ll(count ~ x + (1 + x || mm(s1, s2))), ll(count ~ x + (1 | mm(s1, s2)) + (0 + x | mm(s1, s2))), tolerance = 1e-7)
})

test_that("rows without a level and weights that do not add up to one are reported", {
    set.seed(8205); D <- member_data(); d <- D$d; W <- D$W; W[1:3, ] <- 0; expect_message(g <- turboglmm(y ~ x + (1 | mm(W)), d), "3 rows of the data belong to no level"); expect_equal(nobs(g), 240L)
    expect_equal(unname(predict(g)[1:3]), unname(fixef(g)[1L] + fixef(g)[2L] * d$x[1:3]), tolerance = 1e-10)
    expect_message(turboglmm(y ~ x + (1 | mm(s1, s2, weights = cbind(w1, w1))), d), "do not add up to one"); expect_silent(turboglmm(y ~ x + (1 | mm(s1, s2)), d))
    d$s1[1:2] <- NA; g <- turboglmm(y ~ x + (1 | mm(s1, s2)), d); expect_equal(nobs(g), 238L); expect_equal(names(fitted(g))[1L], "3") # no known level
    d$x[5] <- NA; expect_equal(nobs(turboglmm(y ~ x + (1 | mm(s1, s2)), d)), 237L); expect_error(turboglmm(y ~ x + (1 | mm(s1, s2)), d, na.action = na.fail), "missing")
})

test_that("averages, new levels, and simulated data use the squared weights", {
    set.seed(8206); D <- member_data(); d <- D$d; W <- D$W; g <- turboglmm(count ~ x + (1 | mm(s1, s2, weights = cbind(w1, w2))) + (1 | pen), d, poisson)
    s <- vapply(g$Sigma, function(S) S[1L], 0); v <- s[["mm(s1, s2)"]] * rowSums(W^2) + s[["pen"]]; eta <- fixef(g)[1L] + fixef(g)[2L] * d$x
    expect_equal(unname(predict(g, marginal = TRUE)), unname(exp(eta + v / 2)), tolerance = 1e-8); expect_equal(unname(predict(g, d, marginal = TRUE)), unname(exp(eta + v / 2)), tolerance = 1e-8)
    nd <- data.frame(x = 0, pen = d$pen[1L], s1 = c(901, d$s1[20]), s2 = c(902, 903), w1 = c(0.3, 0.6), w2 = c(0.7, 0.4)); expect_error(predict(g, nd), "allow.new.levels"); p <- predict(g, nd, type = "link", allow.new.levels = TRUE, se.fit = TRUE)
    b <- ranef(g); expect_equal(unname(p$fit), unname(fixef(g)[1L] + b[["pen"]][as.character(d$pen[1L]), 1L] + c(0, 0.6 * b[["mm(s1, s2)"]][as.character(d$s1[20]), 1L])), tolerance = 1e-8)
    q <- predict(g, transform(nd[1L, ], w1 = 1, w2 = 0), type = "link", allow.new.levels = TRUE, se.fit = TRUE)$se.fit; expect_equal(unname(q^2 - p$se.fit[1L]^2), s[["mm(s1, s2)"]] * (1 - 0.58), tolerance = 1e-6) # 0.3^2 + 0.7^2 = 0.58
    f <- turboglmm(y ~ x + (1 | mm(s1, s2, weights = cbind(w1, w2))), d); Z <- as.matrix(simulate(f, 3000, seed = 5)); V <- f$Sigma[[1L]][1L] * tcrossprod(W) + diag(sigma(f)^2, 240); z <- rowMeans((Z - predict(f, re.form = NA))^2) / diag(V)
    expect_lt(abs(mean(z) - 1), 0.03); expect_gt(cor(as.numeric(cov(t(Z))), as.numeric(V)), 0.95)
    expect_equal(dim(simulate(g, 2, re.form = NULL)), c(240L, 2L)); expect_s3_class(check_fit(g), "turboglmm_diagnosis"); expect_true(is.finite(attr(check_laplace(g), "loglik")))
})

test_that("clusters must contain whole levels", {
    set.seed(8207); m <- 60; n <- 600; d <- data.frame(x = rnorm(n), s1 = sample(m, n, TRUE)); d$area <- (d$s1 - 1) %/% 4; d$s2 <- 4 * d$area + sample(4, n, TRUE); d$y <- 0.3 * d$x + (rnorm(m)[d$s1] + rnorm(m)[d$s2]) / 2 + rnorm(n)
    g <- turboglmm(y ~ x + (1 | mm(s1, s2)), d); expect_error(cluster_robust(g), "several levels"); expect_error(cluster_robust(g, ~ s1), "more than one cluster")
    r <- cluster_robust(g, ~ area) # B M B * k / (k - 1) with the score contributions of the k areas
    W <- matrix(0, n, m); W[cbind(1:n, d$s1)] <- 0.5; W[cbind(1:n, d$s2)] <- W[cbind(1:n, d$s2)] + 0.5; V <- g$Sigma[[1L]][1L] * tcrossprod(W) + diag(sigma(g)^2, n); X <- cbind(1, d$x); u <- rowsum(X * as.numeric(solve(V, d$y - X %*% fixef(g))), d$area)
    B <- solve(crossprod(X, solve(V, X))); k <- nrow(u); expect_equal(unname(vcov(r)), k / (k - 1) * B %*% crossprod(u) %*% B, tolerance = 1e-6, ignore_attr = TRUE)
})

test_that("covariates of the levels have the degrees of freedom of the levels", {
    set.seed(8209); m <- 20; n <- 400; d <- data.frame(s1 = rep(1:m, 20), x = rnorm(n), kid = rep(1:80, each = 5)); d$s2 <- ifelse(runif(n) < 0.7, d$s1, sample(m, n, TRUE)); z <- rnorm(m); d$z <- (z[d$s1] + z[d$s2]) / 2; d$z1 <- z[d$s1]; d$y <- rpois(n, exp(rnorm(m, sd = 0.4)[d$s1]))
    fit <- function(f) { g <- turboglmm(f, d, poisson); turboglmm:::coef_df(g, diag(length(fixef(g)))) }
    expect_equal(fit(y ~ x + z + (1 | mm(s1, s2))), c(18, 379, 18)); expect_equal(fit(y ~ x + z1 + (1 | mm(s1, s2))), c(19, 378, 378)) # z1 is not a weighted sum of values of the schools
    expect_equal(fit(y ~ x + z1 + (1 | mm(s1, s1))), fit(y ~ x + z1 + (1 | s1))); expect_equal(fit(y ~ x * z1 + (1 + x | mm(s1, s1))), fit(y ~ x * z1 + (1 + x | s1)))
})

test_that("unsuitable calls give an explanation", {
    set.seed(8208); D <- member_data(); d <- D$d; W <- D$W; fit <- function(f, ...) turboglmm(f, d, ...)
    expect_error(fit(y ~ x + (1 | mm(s1))), "two or more"); expect_error(fit(y ~ x + (1 | mm(s1, s2, share = w1))), "no argument 'share'"); expect_error(fit(y ~ x + (1 | mm(s1, s2, weights = w1))), "must be a matrix"); expect_error(fit(y ~ x + (1 | mm(s1, s9))), "s9")
    expect_error(fit(y ~ x + (1 | mm(W, weights = w1))), "cannot be combined with a matrix"); expect_error(fit(y ~ x + (1 | mm(W[-1, ]))), "239 rows"); expect_error(fit(count ~ x + (1 | mm(s1, s2)), family = poisson, nAGQ = 5), "several levels")
    expect_error(fit(y ~ x + exp(x | mm(s1, s2))), "cannot be combined with mm"); expect_error(fit(y ~ x + (1 | mm(s1, s2)), control = turboglmm_control(solver = "iterative")), "iterative"); expect_error(fit(y ~ x + (1 | mm(s1, s2)), cov = list("mm(s1, s2)" = diag(30))), "known covariance")
    g <- fit(y ~ x + (1 + x | mm(s1, s2)), REML = TRUE); expect_error(summary(g, ddf = "kenward-roger"), "satterthwaite"); expect_error(predict(g, data.frame(x = 1)), "newdata")
})
