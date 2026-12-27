# Pure R reference for the Laplace objective: dense matrices, no block structure,
# densities from the stats package. Used to check the compiled engine.
reference_objective <- function(M, theta, beta = NULL, loglik, score, weight, border = FALSE) {
    d <- M$data; n <- length(d$y)
    Zt <- NULL
    for (f in seq_along(d$factors)) {
        fc <- d$factors[[f]]; K <- ncol(fc$Z); Lam <- matrix(0, K, K)
        for (i in seq_along(d$terms)) if (d$terms[[i]]$factor == f - 1L) {
            t <- d$terms[[i]]; idx <- t$col + seq_len(t$k)
            Lam[idx, idx] <- turboglmm:::cov_build_cpp(t$type, t$k, t$extra, theta[M$tstart[i] + seq_len(M$npar[i])], matrix(0, 0, 0))$Lambda
        }
        TT <- fc$Z %*% Lam; Z <- matrix(0, n, fc$m * K)
        for (a in seq_len(K)) Z[cbind(seq_len(n), fc$lev * K + a)] <- TT[, a]
        Zt <- cbind(Zt, Z)
    }
    q <- ncol(Zt); p <- ncol(d$X)
    D <- if (border) cbind(Zt, d$X) else Zt
    P <- diag(c(rep(1, q), rep(0, ncol(D) - q)), ncol(D))
    off <- d$offset + if (border) 0 else as.numeric(d$X %*% beta)
    v <- numeric(ncol(D)); obj <- function(v) -loglik(off + as.numeric(D %*% v)) + sum(v * (P %*% v)) / 2
    for (it in 1:200) {
        eta <- off + as.numeric(D %*% v); H <- crossprod(D, weight(eta) * D) + P
        g <- crossprod(D, score(eta)) - P %*% v; s <- solve(H, g); st <- 1
        while (obj(v + st * s) > obj(v) + 1e-9 && st > 1e-8) st <- st / 2
        v <- v + as.numeric(st * s); if (sum(g * s) < 1e-20) break
    }
    H <- crossprod(D, weight(off + as.numeric(D %*% v)) * D) + P
    obj(v) + as.numeric(determinant(H)$modulus) / 2 - if (border) d$logdet_x + p * log(2 * pi) / 2 else 0
}

model_of <- function(fit) turboglmm:::engine_of(fit)$model
engine_value <- function(ptr, psi, border = FALSE, tol = 1e-18) turboglmm:::engine_eval_cpp(ptr, psi, border, FALSE, tol)$value
engine_grad <- function(ptr, psi, border = FALSE, tol = 1e-18) as.numeric(turboglmm:::engine_eval_cpp(ptr, psi, border, TRUE, tol)$gradient)

# Largest relative difference between the exact gradient and a fourth-order
# numerical derivative of the objective.
gradient_error <- function(M, psi, border = FALSE, h = 1e-3) {
    ptr <- turboglmm:::engine_new_cpp(turboglmm:::sort_model(M)$data)
    g <- engine_grad(ptr, psi, border)
    f <- function(x) engine_value(ptr, x, border)
    num <- vapply(seq_along(psi), function(j) { e <- replace(numeric(length(psi)), j, h); (8 * (f(psi + e) - f(psi - e)) - (f(psi + 2 * e) - f(psi - 2 * e))) / (12 * h) }, 0)
    max(abs(g - num)) / (1 + max(abs(num)))
}

make_model <- function(formula, data, family = gaussian(), zi = NULL, disp = ~ 1, cov = NULL, prior = NULL) {
    family <- turboglmm:::resolve_family(family, environment())
    pf <- turboglmm:::parse_formula(formula)
    fr <- model.frame(turboglmm:::frame_formula(pf$fixed, pf$bars, list(zi, disp), data), data)
    turboglmm:::build_model(list(fixed = pf$fixed, bars = pf$bars, ziformula = zi, dispformula = disp, zi_fixed = zi, disp_fixed = disp, contrasts = NULL, cov = cov,
                                prior = turboglmm:::check_prior(prior), family = family), fr)
}

sim_crossed <- function(n = 300, q1 = 25, q2 = 12, seed = 1) {
    set.seed(seed)
    d <- data.frame(x = rnorm(n), z = rnorm(n, 5, 2), a = factor(sample(q1, n, TRUE)), b = factor(sample(q2, n, TRUE)), t = factor(sample(4, n, TRUE)))
    d$eta <- 0.3 + 0.4 * d$x + rnorm(q1, 0, 0.7)[d$a] + rnorm(q1, 0, 0.3)[d$a] * d$x + rnorm(q2, 0, 0.5)[d$b]
    d
}
