# Random effects with a known inverse covariance matrix: the same model as `cov`.

# Pedigree of `founders` animals and three generations. Each animal minus the mean of its parents is independent.
pedigree <- function(founders, size) {
    s <- d <- rep(NA_integer_, founders); last <- seq_len(founders); half <- founders %/% 2L
    for (g in 1:3) { p <- sample(last); s <- c(s, sample(p[seq_len(half)], size, TRUE)); d <- c(d, sample(p[-seq_len(half)], size, TRUE)); last <- length(s) - size + seq_len(size) }
    K <- length(s); k <- which(!is.na(s)); v <- ifelse(is.na(s), 1, 0.5)
    D <- Matrix::sparseMatrix(c(seq_len(K), k, k), c(seq_len(K), s[k], d[k]), x = rep(c(1, -0.5), c(K, 2 * length(k))))
    lab <- paste0("a", sample(1000:9999, K)); Q <- Matrix::crossprod(D / sqrt(v)); dimnames(Q) <- list(lab, lab)
    A <- as.matrix(Matrix::solve(Q)); dimnames(A) <- list(lab, lab)
    list(Q = Q, A = A, b = as.numeric(Matrix::solve(D, sqrt(v) * rnorm(K))), names = lab)
}
related_data <- function(P, n, use = 0.7) {
    K <- length(P$names); seen <- sample(K, round(use * K)); id <- sample(seen, n, TRUE); id[seq_along(seen)] <- seen
    d <- data.frame(id = P$names[id], x = rnorm(n), pen = factor(sample(8, n, TRUE))); eta <- 0.3 + 0.4 * d$x + 0.8 * P$b[id] + rnorm(8, sd = 0.4)[d$pen]
    d$y <- eta + rnorm(n); d$count <- rpois(n, exp(eta)); d$bin <- rbinom(n, 1, plogis(eta)); d
}
same_fit <- function(f, g, tol = 1e-4) { # tolerances relative to the standard errors
    expect_lt(abs(as.numeric(logLik(f) - logLik(g))), 1e-6); se <- sqrt(diag(vcov(f)))
    expect_lt(max(abs(fixef(f) - fixef(g)) / se), tol); expect_lt(max(abs(sqrt(diag(vcov(g))) / se - 1)), 10 * tol)
    expect_equal(vapply(g$Sigma, function(S) sqrt(S[1L]), 0), vapply(f$Sigma, function(S) sqrt(S[1L]), 0), tolerance = 10 * tol)
    u <- ranef(f)[["id"]]; expect_lt(max(abs(u[, 1L] - ranef(g)[["id"]][rownames(u), 1L])), 10 * tol); expect_true(g$fit$converged)
}

test_that("cov_inverse gives the same fit as cov", {
    set.seed(8101); P <- pedigree(20, 25); d <- related_data(P, 300); A <- list(id = P$A); Q <- list(id = P$Q)
    same_fit(turboglmm(y ~ x + (1 | id), d, cov = A), g <- turboglmm(y ~ x + (1 | id), d, cov_inverse = Q))
    expect_equal(g$groups[["id"]], length(unique(d$id))); expect_equal(nrow(ranef(g)[["id"]]), nrow(P$Q)) # predictions also for animals without data
    same_fit(turboglmm(y ~ x + (1 | pen) + (1 | id), d, cov = A, REML = FALSE), turboglmm(y ~ x + (1 | pen) + (1 | id), d, cov_inverse = Q, REML = FALSE))
    same_fit(turboglmm(count ~ x + (1 | id) + (1 | pen), d, poisson, cov = A), turboglmm(count ~ x + (1 | id) + (1 | pen), d, poisson, cov_inverse = Q))
    same_fit(turboglmm(bin ~ x + (1 | id), d, binomial, cov = A), turboglmm(bin ~ x + (1 | id), d, binomial, cov_inverse = list(id = as.matrix(P$Q)))) # an ordinary matrix
})

test_that("the likelihood of a linear model with cov_inverse equals the normal density", {
    set.seed(8102); P <- pedigree(12, 10); d <- related_data(P, 90); g <- turboglmm(y ~ x + (1 | id), d, cov_inverse = list(id = P$Q), REML = FALSE)
    V <- diag(sigma(g)^2, 90) + g$Sigma[[1]][1] * P$A[d$id, d$id]; r <- d$y - predict(g, re.form = NA)
    expect_equal(as.numeric(logLik(g)), -0.5 * (90 * log(2 * pi) + as.numeric(determinant(V)$modulus) + sum(r * solve(V, r))), tolerance = 1e-9)
    b <- g$Sigma[[1]][1] * P$A[, d$id] %*% solve(V, r); expect_lt(max(abs(ranef(g)[["id"]][P$names, 1L] - b)), 1e-7)
})

test_that("the sparse factorization gives the same likelihood and gradient", {
    set.seed(8103); P <- pedigree(60, 160); d <- related_data(P, 1100); g <- turboglmm(count ~ x + (1 | id) + (1 | pen), d, poisson, cov_inverse = list(id = P$Q))
    ptr <- turboglmm:::engine_of(g)$ptr; psi <- c(g$internal$beta, g$internal$theta) + c(0.1, -0.05, 0.1, 0.1)
    ev <- function(x, grad = FALSE) turboglmm:::engine_eval_cpp(ptr, x, FALSE, grad, 1e-20); a <- ev(psi, TRUE); expect_true(a$sparse)
    h <- 1e-3; num <- vapply(seq_along(psi), function(j) { e <- replace(0 * psi, j, h); (8 * (ev(psi + e)$value - ev(psi - e)$value) - ev(psi + 2 * e)$value + ev(psi - 2 * e)$value) / (12 * h) }, 0)
    expect_lt(max(abs(a$gradient - num)), 1e-5 * (1 + max(abs(num))))
    # -log L = p(u) + log det(H) / 2 - log det(Q) / 2 for given parameters, with H = sigma^2 Z'WZ + Q and the predicted random effects
    s <- sqrt(vapply(g$Sigma, function(S) S[1L], 0)); eta <- g$linear.predictors; mu <- exp(eta); u <- lapply(1:2, function(j) ranef(g)[[j]][, 1L] / s[j]); i <- list(match(d$id, rownames(ranef(g)[["id"]])), as.integer(d$pen)); names(s) <- names(u) <- names(g$Sigma)
    Z <- function(k, m) Matrix::sparseMatrix(seq_len(1100), k, x = 1, dims = c(1100, m)); K <- nrow(P$Q); Q <- P$Q[rownames(ranef(g)[["id"]]), rownames(ranef(g)[["id"]])]
    G <- cbind(s[["id"]] * Z(i[[1L]], K), s[["pen"]] * Z(i[[2L]], 8L)); R <- Matrix::bdiag(Q, Matrix::Diagonal(8)); v <- c(u[["id"]], u[["pen"]])
    ld <- function(M) as.numeric(Matrix::determinant(Matrix::forceSymmetric(M))$modulus)
    expect_equal(as.numeric(logLik(g)), sum(dpois(d$count, mu, log = TRUE)) - sum(v * as.numeric(R %*% v)) / 2 - (ld(Matrix::crossprod(G * sqrt(mu)) + R) - ld(R)) / 2, tolerance = 1e-8)
})

test_that("methods treat the levels as related", {
    set.seed(8104); P <- pedigree(16, 20); d <- related_data(P, 240); A <- list(id = P$A); Q <- list(id = P$Q)
    f <- turboglmm(y ~ x + (1 | id), d, cov = A); g <- turboglmm(y ~ x + (1 | id), d, cov_inverse = Q); nd <- data.frame(id = d$id[1:6], x = 1)
    expect_equal(predict(g, nd, se.fit = TRUE), predict(f, nd, se.fit = TRUE), tolerance = 1e-3)
    expect_equal(coef(summary(g, ddf = "kenward-roger")), coef(summary(f, ddf = "kenward-roger")), tolerance = 1e-2)
    out <- setdiff(P$names, d$id)[1L]; expect_equal(unname(predict(g, data.frame(id = out, x = 0))), unname(fixef(g)[1L] + ranef(g)[["id"]][out, 1L]), tolerance = 1e-8)
    expect_equal(turboglmm:::prior_variance(g, 1L), unname(diag(P$A)), tolerance = 1e-8)
    p <- turboglmm(count ~ x + (1 | id), d, poisson, cov_inverse = Q); expect_equal(p$nAGQ, 1L); expect_s3_class(check_fit(p), "turboglmm_diagnosis"); expect_true(is.finite(attr(check_laplace(p), "loglik")))
    # draws: C'Q C = I for the linear map C from the standard normal values
    n <- nrow(P$Q); C <- vapply(seq_len(n), function(j) { z <- replace(numeric(n), j, 1); L <- Matrix::Cholesky(Matrix::forceSymmetric(P$Q), LDL = FALSE); as.numeric(Matrix::solve(L, Matrix::solve(L, z, system = "Lt"), system = "Pt")) }, numeric(n))
    expect_equal(tcrossprod(C), unname(P$A), tolerance = 1e-8); L <- Matrix::Cholesky(Matrix::forceSymmetric(P$Q), LDL = FALSE)
    set.seed(3); b <- turboglmm:::draw_inverse(P$Q); set.seed(3); expect_equal(b, as.numeric(C %*% rnorm(n)), tolerance = 1e-10)
    expect_equal(dim(simulate(g, 2, seed = 1, re.form = NA)), c(240L, 2L))
    expect_error(cluster_robust(g), "not independent")
})

test_that("unsuitable matrices and models give an explanation", {
    set.seed(8105); P <- pedigree(10, 10); d <- related_data(P, 90); fit <- function(Q, ...) turboglmm(y ~ x + (1 | id), d, cov_inverse = list(id = Q), ...); M <- as.matrix(P$Q)
    expect_error(fit(unname(M)), "row names"); expect_error(fit(M[P$names != d$id[1L], P$names != d$id[1L]]), "no row for 1 level"); expect_error(fit(replace(M, cbind(1, 2), 9)), "not symmetric")
    expect_error(fit(replace(M, rbind(1:2, 2:1), 1e3)), "not positive definite"); expect_error(fit(M[, -1L]), "square"); expect_error(fit(replace(M, 1L, NA)), "missing"); expect_error(fit(M, cov = list(id = P$A)), "both")
    expect_error(turboglmm(y ~ x + (1 | id), d, cov_inverse = M), "list named"); expect_error(turboglmm(y ~ x + (1 + x | id), d, cov_inverse = list(id = M)), "requires the term")
    expect_error(turboglmm(count ~ x + (1 | id), d, poisson, nAGQ = 5, cov_inverse = list(id = M)), "not independent"); expect_error(fit(M, control = turboglmm_control(solver = "iterative")), "iterative")
})
