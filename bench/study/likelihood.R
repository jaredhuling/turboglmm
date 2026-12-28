# The log likelihood of a binary or Poisson model with random effects of the factors a and b, at given
# parameters, in plain R and without any of the compared packages. Used by ../robustness.R and accuracy_*.R.
#   laplace_at()  Laplace approximation. For given parameters the function that is maximized over the random
#                 effects is strictly concave, so that the result does not depend on starting values.
#   exact_at()    exact value by sequential Monte Carlo from the prior to the posterior distribution of the
#                 random effects. It does not use the mode, unlike importance sampling around it.
# beta: coefficients of 1, x, z.  L: list(a =, b =) of factors with L %*% t(L) = covariance matrix.
parts_at <- function(d, beta, L) {
    Z <- do.call(cbind, lapply(names(L), function(g) { G <- model.matrix(~ 0 + factor(d[[g]])); R <- if (nrow(L[[g]]) == 2L) cbind(1, d$x) else matrix(1, nrow(d)); R <- R %*% L[[g]]; do.call(cbind, lapply(seq_len(ncol(R)), function(j) G * R[, j])) }))
    list(e = drop(cbind(1, d$x, d$z) %*% beta), Z = Z)
}
loglik_rows <- function(y, e, fam) if (fam == "binomial") plogis(ifelse(y == 1, 1, -1) * e, log.p = TRUE) else y * e - exp(e) - lgamma(y + 1)
laplace_at <- function(d, fam, beta, L) {
    p <- parts_at(d, beta, L); Z <- p$Z; y <- d$y; bin <- fam == "binomial"; u <- numeric(ncol(Z))
    h <- function(u) sum(loglik_rows(y, p$e + drop(Z %*% u), fam)) - sum(u^2) / 2; f <- h(u)
    for (i in 1:2000) {
        e <- p$e + drop(Z %*% u); m <- if (bin) plogis(e) else exp(e); w <- if (bin) plogis(e) * plogis(-e) else m
        g <- drop(crossprod(Z, y - m)) - u; H <- crossprod(Z * sqrt(w)) + diag(length(u)); s <- solve(H, g); if (sum(g * s) < 1e-20) break
        t <- 1; while (!is.finite(fn <- h(u + t * s)) || fn < f + 1e-4 * t * sum(g * s) - 1e-12) { t <- t / 2; if (t < 1e-12) break }
        if (t < 1e-12) break; u <- u + t * s; f <- fn
    }
    f - as.numeric(determinant(H)$modulus) / 2
}
exact_at <- function(d, fam, beta, L, seed, N = 2000L, moves = 8L) {
    set.seed(seed); p <- parts_at(d, beta, L); Z <- p$Z; k <- ncol(Z); l <- function(U) colSums(loglik_rows(d$y, p$e + Z %*% U, fam))
    U <- matrix(rnorm(N * k), k); f <- l(U); t <- 0; total <- 0; rho <- 0.5
    while (t < 1) { # the next power of the likelihood keeps 90% of the effective number of draws
        ess <- function(s) { w <- exp(s * (f - max(f))); sum(w)^2 / sum(w^2) / N }
        s <- if (ess(1 - t) > 0.9) 1 - t else exp(uniroot(function(x) ess(exp(x)) - 0.9, c(-60, log(1 - t)), tol = 1e-6)$root)
        w <- exp(s * (f - max(f))); total <- total + s * max(f) + log(mean(w)); t <- if (s >= 1 - t) 1 else t + s
        j <- pmin(findInterval((runif(1) + 0:(N - 1)) / N, cumsum(w) / sum(w)) + 1L, N); U <- U[, j, drop = FALSE]; f <- f[j]
        for (r in seq_len(moves)) { P <- sqrt(1 - rho^2) * U + rho * matrix(rnorm(N * k), k); fp <- l(P); a <- log(runif(N)) < t * (fp - f); a[is.na(a)] <- FALSE; U[, a] <- P[, a]; f[a] <- fp[a]; rho <- min(0.99, max(1e-3, rho * exp(0.5 * (mean(a) - 0.25)))) }
    }
    total
}
# Lower triangular factor of a covariance matrix that can be singular.
factor_of <- function(S) { S <- matrix(as.numeric(S), sqrt(length(S))); e <- eigen(S, symmetric = TRUE); e$vectors %*% diag(sqrt(pmax(e$values, 0)), nrow(S)) }
# Parameters of a fit of turboglmm, lme4, or glmmTMB. Coefficients that were left out because of collinearity are zero.
parameters_of <- function(m) {
    b <- if (inherits(m, "glmmTMB")) glmmTMB::fixef(m)$cond else if (inherits(m, "merMod")) lme4::fixef(m) else turboglmm::fixef(m)
    v <- if (inherits(m, "glmmTMB")) glmmTMB::VarCorr(m)$cond else if (inherits(m, "merMod")) lme4::VarCorr(m) else m$Sigma
    beta <- c("(Intercept)" = 0, x = 0, z = 0); b <- b[!is.na(b)]; beta[names(b)] <- b; names(v) <- substr(names(v), 1, 1); list(beta = beta, L = lapply(v[order(names(v))], factor_of))
}
# Largest standard deviation of the random effects, with x in units of its standard deviation.
largest_sd <- function(d, L) max(unlist(lapply(L, function(l) sqrt(rowSums(l^2)) * c(1, sd(d$x))[seq_len(nrow(l))])))
