# Small-sample inference for the fixed effects of Gaussian models by the method of Kenward and Roger (1997).
#
# With V the covariance matrix of the response, V_d its derivatives with respect to the variance parameters, U = V^{-1} X,
# Phi = (X'V^{-1}X)^{-1}, and W the inverse of the expected information of the restricted likelihood, the adjusted covariance is
#   Phi + 2 Phi { sum_de W_de (Q_de - M_d Phi M_e) - U'(C - C_t) U / 4 } Phi,   M_d = U'V_d U,  Q_de = U'V_d V^{-1} V_e U,
# where C = sum_de W_de V_de contains the second derivatives of V and C_t = sum_d a_d V_d is its projection on the first
# derivatives in the inner product tr(P . P .) / 2, with P = V^{-1} - U Phi U'. The formula of the article has C in place of
# C - C_t. Then the result depends on the parameters used to describe V, because it neglects the bias of their estimates.
# The projection accounts for this bias. When V is linear in some parameters, as with random effects of type us(), C - C_t = 0,
# and the two agree in these parameters. See the note `kenward_roger` for the derivation.

# Each component of V has parameters `psi` and a function `value(psi)` with the matrices that kr_matrices_cpp() needs. `linear`
# lists parameters in which the value is proportional, `flat` means that the set of possible matrices is a linear space, and
# `unit` is the scale of each parameter. Variances, standard deviations, and correlations are used as such, because the
# derivatives with respect to transformed parameters vanish when a variance is zero or a correlation is one.
kr_components <- function(object, rows) {
    M <- engine_of(object)$model; theta <- object$internal$theta; aux <- object$internal$aux; out <- list()
    cut <- function(f) { f <- as.integer(factor(as.integer(f)[rows])); f - 1L }
    for (i in seq_along(M$terms)) {
        t <- M$terms[[i]]; th <- theta[M$tstart[i] + seq_len(M$npar[i])]
        out[[length(out) + 1L]] <- if (is_position(t)) {
            ar <- t$engine$kernel < 0L
            list(cpp = list(kind = 1L, cor = if (ar) 0L else 4L, kern = max(t$engine$kernel, 0L), lev = cut(t$f), pos = t$coords[t$index[rows], , drop = FALSE]), psi = c(th[1L]^2, if (ar) tanh(th[2L]) else th[2L]),
                 unit = c(1, 1), linear = 1L, flat = FALSE, value = local({ ar <- ar; function(p) list(v = p[1L], par = matrix(if (ar) p[2L] else exp(p[2L]))) }))
        } else if (t$known) list(cpp = list(kind = 2L, lev = as.integer(t$index)[rows] - 1L, K = tcrossprod(t$extra)), psi = th[1L]^2, unit = 1, linear = 1L, flat = TRUE, value = function(p) list(v = p))
        else if (!is.null(t$Q)) { f <- factor(as.integer(t$f)[rows]); o <- as.integer(levels(f)); E <- Matrix::sparseMatrix(i = o, j = seq_along(o), x = 1, dims = c(nrow(t$Q), length(o)))
            list(cpp = list(kind = 2L, lev = as.integer(f) - 1L, K = as.matrix(Matrix::solve(Matrix::forceSymmetric(t$Q), E)[o, , drop = FALSE])), psi = th[1L]^2, unit = 1, linear = 1L, flat = TRUE, value = function(p) list(v = p)) }
        else if (has_members(t)) { # rows with the same product of W and the covariate have the same random effect
            if (t$k > 1L) stop("the Kenward-Roger method is not available with random slopes for the levels in mm(); use ddf = \"satterthwaite\"", call. = FALSE)
            W <- (t$W * t$Z[, 1L])[rows, , drop = FALSE]; s <- membership_slots(W); key <- do.call(paste, as.data.frame(cbind(s$lev, signif(s$member, 14)))); o <- which(!duplicated(key)); W <- W[o, , drop = FALSE]
            list(cpp = list(kind = 2L, lev = match(key, key[o]) - 1L, K = as.matrix(Matrix::tcrossprod(W))), psi = as.numeric(object$Sigma[[i]]), unit = 1, linear = 1L, flat = TRUE, value = function(p) list(v = p)) }
        else c(list(cpp = list(kind = 0L, lev = cut(t$f), Z = unname(t$Z[rows, , drop = FALSE]))), kr_structure(M, i, theta))
    }
    # residuals: one variance or a model for it, and possibly a correlation
    g <- aux[aux_index(M)$disp]; wt <- M$resp$wt[rows]; X <- (M$dp$X[, M$od$keep, drop = FALSE] %*% M$od$B)[rows, , drop = FALSE]
    one <- ncol(X) == 1L && diff(range(X)) < 1e-12 * abs(X[1L]); R <- M$rescor; cpp <- list(kind = 3L, wt = wt); par <- NULL; fill <- identity
    if (!is.null(R)) {
        v <- rescor_values_cpp(R$data$type, R$data$k, theta[sum(M$npar) + seq_len(R$npar)]); o <- order(M$perm)
        par <- switch(R$type, toep = v[-1L], us = v[lower.tri(v)], ar1 = , cs = v[1L], log(v[1L]))
        fill <- switch(R$type, toep = function(p) matrix(c(1, p)), us = function(p) { A <- diag(R$k); A[lower.tri(A)] <- p; A + t(A) - diag(R$k) }, ar1 = , cs = function(p) matrix(p), function(p) matrix(exp(p)))
        cpp <- c(cpp, list(cor = switch(R$type, ar1 = 0L, cs = 1L, toep = 2L, us = 3L, 4L), kern = switch(R$type, exp = 0L, gau = 1L, mat = if (R$k == 3L) 2L else 3L, 0L), lev = cut(R$f), pos = R$data$pos[o, , drop = FALSE][rows, , drop = FALSE]))
    }
    m <- if (one) 1L else ncol(X)
    out[[length(out) + 1L]] <- list(cpp = cpp, psi = c(if (one) exp(g * X[1L]) else g, par), unit = rep(1, m + length(par)), linear = if (one) 1L else integer(), flat = one && (is.null(R) || R$type %in% c("cs", "toep", "us")),
        value = function(p) c(if (one) list(v = p[1L]) else list(sd = as.numeric(exp(X %*% p[seq_len(m)] / 2)) / sqrt(wt)), if (!is.null(R)) list(par = fill(p[-seq_len(m)]))))
    out
}
# Covariance matrix S of a random-effects term: its elements for us() and diag(), and otherwise D C(r) D with one variance or
# with standard deviations D, where r contains correlations or the logarithm of a range.
kr_structure <- function(M, i, theta) {
    t <- M$terms[[i]]; k <- t$k; S <- unname(term_cov(M, theta)[[i]]); type <- if (is_reduced(t) && t$rank >= k) "us" else t$type
    if (type %in% c("us", "diag")) {
        at <- if (type == "us") which(lower.tri(S, TRUE)) else seq_len(k) * (k + 1L) - k
        return(list(psi = S[at], unit = rep(1, length(at)), linear = seq_along(at), flat = TRUE, value = function(p) { B <- matrix(0, k, k); B[at] <- p; list(S = B + t(B) - diag(diag(B), k)) }))
    }
    if (type == "rr") { at <- M$tstart[i] + seq_len(M$npar[i]); return(list(psi = theta[at], unit = rep(max(abs(theta[at]), 1e-8), length(at)), linear = integer(), flat = FALSE, value = function(p) list(S = unname(term_cov(M, replace(theta, at, p))[[i]])))) }
    unit_cov <- function(par) { x <- theta; h <- M$npar[i] - length(par); x[M$tstart[i] + seq_len(M$npar[i])] <- c(if (h == 1L) 1 else rep(0, h), par); unname(term_cov(M, x)[[i]]) } # standard deviations of one
    hom <- type %in% c("homdiag", "homcs", "ar1", "homtoep", "exp", "gau"); th <- theta[M$tstart[i] + seq_len(M$npar[i])]; own <- th[-seq_len(if (hom) 1L else k)]
    E <- unit_cov(own); d <- sqrt(diag(E)); lag <- abs(row(S) - col(S)) # d differs from one only through the scaling of the columns of Z
    family <- if (!length(own)) "none" else switch(type, cs = , homcs = "cs", ar1 = , hetar1 = "ar1", toep = , homtoep = "toep", "range")
    r <- switch(family, none = NULL, cs = , ar1 = E[2L, 1L] / (d[1L] * d[2L]), toep = E[-1L, 1L] / (d[-1L] * d[1L]), range = own)
    C <- function(r) switch(family, none = E, cs = tcrossprod(d) * (r + diag(1 - r, k)), ar1 = tcrossprod(d) * r^lag, toep = tcrossprod(d) * matrix(c(1, r)[lag + 1L], k), range = unit_cov(r))
    if (hom) list(psi = c(th[1L]^2, r), unit = rep(1, 1L + length(r)), linear = 1L, flat = family != "ar1" && family != "range", value = function(p) list(S = p[1L] * C(p[-1L])))
    else { s <- sqrt(diag(S)) / d; list(psi = c(s, r), unit = c(rep(max(s), k), rep(1, length(r))), linear = integer(), flat = FALSE, value = function(p) list(S = tcrossprod(p[seq_len(k)]) * C(p[-seq_len(k)]))) }
}

# Eigenvalues of A relative to the positive definite matrix B, or NA.
relative_eigen <- function(A, B) tryCatch({ L <- t(chol(B)); eigen(forwardsolve(L, t(forwardsolve(L, A))), TRUE, TRUE)$values }, error = function(e) NA_real_)

kr_parts <- function(object) {
    if (!is.null(object$cache$kr)) return(object$cache$kr)
    M <- engine_of(object)$model; rows <- which(M$resp$wt > 0); comp <- kr_components(object, rows); ok <- names(object$coefficients)[!is.na(object$coefficients)]
    X <- unname(dense_x(M$fx$X)[rows, ok, drop = FALSE]); scale <- sqrt(colMeans(X^2)); X <- X / rep(scale, each = nrow(X))
    owner <- rep(seq_along(comp), lengths(lapply(comp, `[[`, "psi"))); inner <- sequence(lengths(lapply(comp, `[[`, "psi"))); unit <- unlist(lapply(comp, `[[`, "unit"))
    piece <- function(k, p, coef) c(list(comp = k - 1L, coef = coef), comp[[k]]$value(p))
    # first derivatives: exact in linear parameters, otherwise fourth-order differences
    first <- lapply(seq_along(owner), function(d) { k <- owner[d]; j <- inner[d]; C <- comp[[k]]; p <- C$psi; at <- function(x) replace(p, j, x)
        if (j %in% C$linear) list(piece(k, if (length(C$linear) == length(p)) replace(0 * p, j, 1) else at(1), 1))
        else { h <- 1e-3 * unit[d]; Map(function(s, w) piece(k, at(p[j] + s * h), w / (12 * h)), c(1, -1, 2, -2), c(8, -8, -1, 1)) } })
    base <- lapply(seq_along(comp), function(k) piece(k, comp[[k]]$psi, 1)); threads <- openmp_info_cpp()[4L]
    run <- function(directions) { r <- kr_matrices_cpp(lapply(comp, `[[`, "cpp"), base, directions, X, 10000L, threads)
        if (is.null(r$ok)) stop(sprintf("the Kenward-Roger method needs a dense covariance matrix with %d rows for this model, which is too large; use ddf = \"satterthwaite\"", r$size), call. = FALSE)
        if (!r$ok) stop("the estimated covariance matrix of the response is singular, so the Kenward-Roger method is not available; use ddf = \"satterthwaite\"", call. = FALSE)
        r }
    r <- run(first); q <- length(owner); p <- ncol(X); Phi <- chol2inv(chol(r$A)); at <- matrix(0L, q, q); at[upper.tri(at, TRUE)] <- seq_along(r$Q); at <- pmax(at, t(at))
    Q <- function(d, e) if (d >= e) r$Q[[at[d, e]]] else t(r$Q[[at[d, e]]])
    info <- function(r, d, e, Qde) (r$T[d, e] - 2 * sum(Phi * Qde) + sum((Phi %*% r$M[[d]]) * t(Phi %*% r$M[[e]]))) / 2
    I <- matrix(0, q, q); for (d in seq_len(q)) for (e in seq_len(d)) I[d, e] <- I[e, d] <- info(r, d, e, Q(d, e))
    # Parameters about which the data have no information are treated as known, such as the range of a process with variance zero,
    # or a variance that cannot be separated from the fixed effects, for which the information is a difference of equal numbers.
    lin <- vapply(seq_len(q), function(d) inner[d] %in% comp[[owner[d]]]$linear, TRUE); keep <- diag(I) * unit^2 > ifelse(lin, 0, 1e-4) & 2 * diag(I) > 1e-8 * diag(r$T)
    W <- matrix(0, q, q); if (any(keep)) { s <- sqrt(diag(I)[keep]); ev <- eigen(I[keep, keep, drop = FALSE] / tcrossprod(s), TRUE); v <- ev$values > 1e-10 * ev$values[1L]
        W[keep, keep] <- ev$vectors[, v, drop = FALSE] %*% (t(ev$vectors[, v, drop = FALSE]) / ev$values[v]) / tcrossprod(s) }
    S <- matrix(0, p, p); for (d in which(keep)) for (e in which(keep)) S <- S + W[d, e] * (Q(d, e) - r$M[[d]] %*% Phi %*% r$M[[e]])
    # the part of the second derivatives that is orthogonal to the first ones
    curved <- which(vapply(seq_along(comp), function(k) !comp[[k]]$flat && any(keep[owner == k]), TRUE))
    if (length(curved)) {
        second <- unlist(lapply(curved, function(k) { d <- which(owner == k); u <- ifelse(lin[d], pmax(abs(comp[[k]]$psi), 1e-300), unit[d]); ev <- eigen(W[d, d, drop = FALSE] / tcrossprod(u), TRUE); use <- which(ev$values > 1e-12 * ev$values[1L])
            unlist(lapply(use, function(l) { x <- ev$vectors[, l] * u; h <- 5e-3 / max(abs(ev$vectors[, l])); lapply(-2:2, function(s) piece(k, comp[[k]]$psi + s * h * x, ev$values[l] * c(-1, 16, -30, 16, -1)[s + 3L] / (12 * h^2))) }), FALSE) }), FALSE)
        r2 <- run(c(first, list(second))); m <- q + 1L; q2 <- function(d) t(r2$Q[[m * (m - 1L) / 2 + d]])
        a <- W %*% vapply(seq_len(q), function(d) info(r2, d, m, q2(d)), 0)
        N <- (r2$M[[m]] - Reduce(`+`, Map(`*`, a, r$M))) / 4; N <- (N + t(N)) / 2
        # This term comes from an expansion that is accurate only if it is small, which fails when a range is hardly determined
        # by the data. It is scaled down so that it changes the variance of no combination of the coefficients by more than 25%.
        size <- max(abs(relative_eigen(2 * Phi %*% N %*% Phi, Phi + Phi %*% (S + t(S)) %*% Phi))); if (is.finite(size)) S <- S - N * min(1, 0.25 / size)
    }
    PhiA <- Phi + Phi %*% (S + t(S)) %*% Phi; low <- min(relative_eigen(PhiA, Phi)) # at least 0.75 apart from rounding errors
    if (!is.finite(low) || low < 0.7) stop("the estimated covariance matrix of the response is nearly singular, so the Kenward-Roger method is not accurate; use ddf = \"satterthwaite\"", call. = FALSE)
    u <- function(A) A / tcrossprod(scale)
    out <- list(Phi = u(Phi), PhiA = u(PhiA), W = W, M = lapply(r$M, function(m) m * tcrossprod(scale)))
    dimnames(out$Phi) <- dimnames(out$PhiA) <- list(ok, ok)
    object$cache$kr <- out
}

# Denominator degrees of freedom and scale of the F statistic for the hypothesis L b = 0, by formulas (7) and (8) of the
# article with the modified moments.
kr_f <- function(object, L) {
    k <- kr_parts(object); l <- nrow(L); Th <- crossprod(L, solve(L %*% k$Phi %*% t(L), L)) %*% k$Phi; G <- lapply(k$M, function(m) Th %*% m %*% k$Phi)
    tr <- vapply(G, function(g) sum(diag(g)), 0); A1 <- sum(k$W * tcrossprod(tr)); A2 <- 0
    for (d in seq_along(G)) for (e in seq_along(G)) if (k$W[d, e] != 0) A2 <- A2 + k$W[d, e] * sum(G[[d]] * t(G[[e]]))
    if (!(A2 > 1e-14)) return(c(df = Inf, scale = 1))
    B <- (A1 + 6 * A2) / (2 * l); g <- ((l + 1) * A1 - (l + 4) * A2) / ((l + 2) * A2); d <- 3 * l + 2 * (1 - g); c1 <- g / d; c2 <- (l - g) / d; c3 <- (l + 2 - g) / d
    z <- function(x) if (abs(x) < 1e-10) 0 else x; e <- z(1 - A2 / l); v <- z(1 - c2 * B); ratio <- if (e == 0 && v == 0) 1 else e / v
    m <- 4 + (l + 2) / (ratio^2 * (1 + c1 * B) / (1 - c3 * B) - 1) # l rho = this ratio
    if (is.finite(m) && m > 2 && e > 0) c(df = m, scale = if (l == 1L) 1 else m * e / (m - 2)) else c(df = if (is.finite(m)) max(m, 1) else 1, scale = 1)
}

check_kr <- function(object) {
    if (!exact_gaussian(object)) stop("the Kenward-Roger method is available only for Gaussian models with the identity link and no random effects in the dispersion model", call. = FALSE)
    if (!object$REML) stop("the Kenward-Roger method needs a fit by restricted maximum likelihood; refit with REML = TRUE", call. = FALSE)
    if (!is.null(object$robust)) stop("the Kenward-Roger method is not available after cluster_robust()", call. = FALSE)
    if (isTRUE(object$spec$prior$beta_prec > 0) || isTRUE(object$spec$prior$cov_shape > 0)) stop("the Kenward-Roger method is not available with a prior", call. = FALSE)
}
# Covariance matrix of the fixed effects that belongs to a choice of degrees of freedom.
vcov_ddf <- function(object, ddf) if (identical(ddf, "kenward-roger")) { check_kr(object); kr_parts(object)$PhiA } else vcov.turboglmm(object)
