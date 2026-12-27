# Gaussian models are fitted from crossproducts (src/gram.h), which has to give the results of the computations by rows.
ns <- asNamespace("turboglmm")
gram_data <- function(n = 900, sparse = FALSE) {
    set.seed(if (sparse) 731 else 732); a <- sample(if (sparse) 150 else 40, n, TRUE)
    d <- data.frame(x = rnorm(n), z = rnorm(n), a = factor(a), w = runif(n, 0.5, 2), o = rnorm(n), t = factor(sample(3, n, TRUE)))
    d$b <- factor(if (sparse) (a * 7 + sample(0:4, n, TRUE)) %% 100 else sample(15, n, TRUE)); d$c <- factor((a - 1) %/% 10)
    d$y <- 1 + 0.5 * d$x + rnorm(150)[d$a] * 0.8 + rnorm(150)[d$a] * d$x * 0.4 + rnorm(100)[d$b] * 0.5 + rnorm(15)[d$c] * 0.4 + rnorm(n)
    d
}
# -2 log likelihood (or restricted likelihood) computed from the marginal covariance matrix in plain R
direct <- function(m, d, X, Zs, REML) {
    V <- diag(sigma(m)^2, nrow(d)); vc <- VarCorr(m)
    for (g in names(Zs)) { S <- as.matrix(vc[[g]]); L <- model.matrix(~ 0 + d[[g]]); for (i in seq_len(ncol(S))) for (j in seq_len(ncol(S))) V <- V + S[i, j] * tcrossprod(L) * tcrossprod(Zs[[g]][, i], Zs[[g]][, j]) }
    R <- chol(V); Xs <- backsolve(R, X, transpose = TRUE); ys <- backsolve(R, d$y, transpose = TRUE); q <- qr(Xs)
    val <- nrow(d) * log(2 * pi) + 2 * sum(log(diag(R))) + sum(qr.resid(q, ys)^2)
    if (REML) val <- val - ncol(X) * log(2 * pi) + 2 * sum(log(abs(diag(qr.R(q)))))
    list(value = val, beta = qr.coef(q, ys))
}

test_that("the likelihood from crossproducts is that of the marginal normal distribution", {
    for (sparse in c(FALSE, TRUE)) for (REML in c(FALSE, TRUE)) {
        d <- gram_data(300, sparse); m <- turboglmm(y ~ x + (x | a) + (1 | b), d, REML = REML)
        expect_null(m$cache$ptr) # no form with rows was needed
        r <- direct(m, d, model.matrix(~ x, d), list(a = model.matrix(~ x, d), b = matrix(1, 300, 1)), REML)
        expect_equal(-2 * as.numeric(logLik(m)), r$value, tolerance = 1e-9)
        expect_equal(unname(fixef(m)), unname(r$beta), tolerance = 1e-8)
    }
})

test_that("values, gradients, and states agree with the computations by rows", {
    forms <- list(y ~ x + z + (1 | a), y ~ x + (x | a), y ~ x + (x + z || a), y ~ x + (1 | a) + (1 | b), y ~ x + (x | a) + (x | b) + (z | c),
                  y ~ x + (1 | a) + cs(0 + t | b) + (1 | c), y ~ 0 + (1 | a) + (x | b))
    for (sparse in c(FALSE, TRUE)) for (f in forms) for (weighted in c(FALSE, TRUE)) {
        d <- gram_data(sparse = sparse); if (!weighted) d$w <- 1
        M <- ns$sort_model(turboglmm(f, d, weights = w, offset = o, control = c(turboglmm_control(), setup_only = TRUE))$M)
        g <- ns$engine_new_cpp(M$data, TRUE, TRUE); r <- ns$engine_new_cpp(M$data, FALSE, FALSE)
        expect_true(ns$engine_gram_cpp(g)); expect_false(ns$engine_gram_cpp(r))
        nt <- sum(M$npar); set.seed(5); psi <- c(0.3 + 0.2 * runif(nt), 0.1); p <- ncol(M$data$X)
        for (beta in unique(c(TRUE, p == 0))) {
            u <- if (beta) psi else c(rep(0.2, p), psi)
            a <- ns$engine_eval_cpp(g, u, beta, TRUE, 1e-14); b <- ns$engine_eval_cpp(r, u, beta, TRUE, 1e-14)
            expect_equal(a$value, b$value, tolerance = 1e-10); expect_equal(a$gradient, b$gradient, tolerance = 1e-8)
        }
        a <- ns$engine_state_cpp(g, psi, TRUE); b <- ns$engine_state_cpp(r, psi, TRUE)
        for (v in intersect(c("u", "beta", "condvar", "cov_beta"), intersect(names(a), names(b)))) expect_equal(a[[v]], b[[v]], tolerance = 1e-8)
    }
})

test_that("the Hessian from the profile over the variance is that of the likelihood", {
    d <- gram_data(); d$y <- d$y + matrix(rnorm(45, sd = 0.7), 15)[cbind(d$b, d$t)]
    for (REML in c(TRUE, FALSE)) for (f in list(y ~ x + (x | a) + (1 | b), y ~ x + cs(0 + t | b))) {
        m <- turboglmm(f, d, REML = REML); e <- ns$engine_of(m); psi <- m$internal$psi; H <- m$internal$hessian; h <- 2e-3 / sqrt(diag(H))
        g <- function(x) { ns$engine_set_state_cpp(e$ptr, m$internal$u, m$internal$beta); ns$engine_eval_cpp(e$ptr, x, REML, TRUE, 1e-20)$gradient }
        N <- vapply(seq_along(psi), function(j) { s <- replace(0 * psi, j, h[j]); (8 * (g(psi + s) - g(psi - s)) - (g(psi + 2 * s) - g(psi - 2 * s))) / (12 * h[j]) }, psi)
        expect_lt(max(abs(H - N) / sqrt(tcrossprod(diag(N)))), 2e-3); expect_lt(max(abs(g(psi)) / sqrt(diag(N))), 1e-3)
    }
})

test_that("a very small residual variance leads to the computations by rows", {
    set.seed(9); d <- data.frame(g = gl(30, 5), x = rnorm(150)); d$y <- 5 + 100 * rnorm(30)[d$g] + d$x + 1e-3 * rnorm(150)
    m <- turboglmm(y ~ x + (1 | g), d)
    expect_false(m$fit$crossproducts); expect_true(m$fit$converged); expect_equal(sigma(m), 1e-3, tolerance = 0.2)
    e <- d[sample(150), ]; expect_equal(logLik(turboglmm(y ~ x + (1 | g), e)), logLik(m), tolerance = 1e-6)
})

test_that("results do not depend on the order of the rows", {
    d <- gram_data(400); d <- d[order(d$a), ]; set.seed(3); s <- sample(400); e <- d[s, ]
    for (f in list(y ~ x + (x | a), y ~ x + (1 | a) + (1 | b))) {
        m <- turboglmm(f, d); k <- turboglmm(f, e)
        for (F in list(fitted, residuals, hatvalues, function(m) predict(m, marginal = TRUE)))
            expect_equal(unname(F(m))[s], unname(F(k)), tolerance = 1e-6)
        expect_equal(influence(m)$cooks.distance, influence(k)$cooks.distance, tolerance = 1e-6)
        expect_equal(vcov(m, type = "robust"), vcov(k, type = "robust"), tolerance = 1e-6)
        expect_equal(summary(m, ddf = "kenward-roger")$coefficients, summary(k, ddf = "kenward-roger")$coefficients, tolerance = 1e-5)
        expect_equal(ranef(m), ranef(k), tolerance = 1e-6)
    }
})

test_that("shortcuts for factors, designs, and missing values give the usual results", {
    set.seed(4); x <- sample(c(3L, 10L, 7L), 50, TRUE); f <- factor(sample(c("b", "a"), 50, TRUE), levels = c("b", "a", "unused"))
    d <- data.frame(y = rnorm(50), x = rnorm(50), g = x, h = f)
    expect_equal(turboglmm(y ~ x + (1 | g), d)$loglik, turboglmm(y ~ x + (1 | g), transform(d, g = factor(g)))$loglik)
    expect_identical(rownames(ranef(turboglmm(y ~ x + (1 | g), d))$g), c("3", "7", "10"))
    expect_identical(rownames(ranef(turboglmm(y ~ x + (1 | h), d))$h), c("b", "a"))
    d$x[3] <- NA; d$g[7] <- NA; m <- turboglmm(y ~ x + (1 | g), d); expect_equal(nobs(m), 48)
    expect_equal(unname(fixef(m)), unname(fixef(turboglmm(y ~ x + (1 | g), d[-c(3, 7), ]))), tolerance = 1e-8)
    X <- cbind(1, rnorm(50), 1e4 * rnorm(50)); q <- ns$orthogonal_columns_cpp(X)
    expect_true(q$ok); X[, 3] <- X[, 2] + 1e-9 * rnorm(50); expect_false(ns$orthogonal_columns_cpp(X)$ok)
})
