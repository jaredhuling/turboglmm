# Cox models with several grouping factors: estimates from the Laplace approximation of the partial likelihood integrated over the random effects; see src/cox_laplace.h.
#
# The elements theta of the Cholesky factors maximize the restricted criterion, in which the coefficients are integrated out as well, or for REML = FALSE the marginal
# criterion after maximization over the coefficients. In both cases the coefficients maximize the marginal criterion at these values of theta.

# One term for each grouping factor: covariates, levels (from 0), positions of the free elements of L, and their positions in theta. The random effects are ordered by level.
# With a known covariance matrix C C' between the levels, the standard deviation s multiplies the rows of C, and the model has one level with as many coefficients as C has columns.
laplace_terms <- function(M) lapply(M$factors, function(f) {
    if (M$terms[[f$terms[1L]]]$known) { t <- M$terms[[f$terms[1L]]]; j <- seq_len(ncol(t$extra)) - 1L; return(list(Z = unname(t$extra[t$index, , drop = FALSE]), lev = rep(0L, length(t$index)), elements = cbind(j, j, deparse.level = 0L), par = rep(M$tstart[f$terms[1L]], length(j)), m = 1L)) }
    Z <- do.call(cbind, lapply(f$terms, function(i) M$terms[[i]]$Z %*% M$terms[[i]]$A)); k0 <- 0L; el <- NULL; par <- NULL
    for (i in f$terms) { k <- M$terms[[i]]$k; e <- if (M$terms[[i]]$type == "diag") cbind(seq_len(k), seq_len(k)) else which(lower.tri(diag(k), TRUE), arr.ind = TRUE); el <- rbind(el, unname(e) + k0 - 1L); par <- c(par, M$tstart[i] + seq_len(nrow(e)) - 1L); k0 <- k0 + k }
    storage.mode(el) <- "integer"; list(Z = unname(Z), lev = as.integer(f$lev) - 1L, elements = el, par = as.integer(par), m = as.integer(f$m))
})
laplace_factors <- function(D, theta) lapply(D$terms, function(t) { L <- matrix(0, ncol(t$Z), ncol(t$Z)); L[t$elements + 1L] <- theta[t$par + 1L]; L })

cox_laplace <- function(D, M, reml, control) {
    d <- D$data; T <- D$terms; p <- ncol(d$X); q <- sum(vapply(T, function(t) t$m * ncol(t$Z), 0)); nt <- length(unique(unlist(lapply(T, `[[`, "par")))); dia <- logical(nt); for (t in T) dia[t$par + 1L] <- t$elements[, 1L] == t$elements[, 2L]
    need <- 8 * (3 * (p + q)^2 + 4 * (p + q) * length(d$share)) / 1e9; if (need > 0.8 * memory_gb_cpp()) stop(sprintf("this Cox model has %s random effects and %s event times and would need about %.0f GB of memory. A model with one grouping factor needs much less", format(q, big.mark = ","), format(length(d$jump) - 1L, big.mark = ","), need), call. = FALSE)
    at <- new.env(); at$x <- numeric(p + q); count <- 0L; run <- function(theta, x, coefficients, gradient = TRUE, blocks = FALSE) { count <<- count + 1L; cox_laplace_cpp(d, T, theta, x, coefficients, gradient, blocks) }
    first <- function() cox_laplace_cpp(d, list(), numeric(), numeric(p), TRUE, FALSE, FALSE); plain <- first()
    # If a coefficient is infinite, the information matrix is singular in the limit, and the restricted criterion has no maximum. A very small quadratic penalty then keeps the coefficient finite, so that the other
    # estimates are computed as usual. As in infinite_hazard(), the limit is a standard error of 10 for a change of one standard deviation.
    if (p) {
        X <- scale(d$X, scale = FALSE); endless <- !isTRUE(plain$ok) || max(Re(eigen(crossprod(X) %*% plain$inverse / nrow(X), only.values = TRUE)$values)) > 100
        if (endless) { d$ridge <- 1e-9 * sum(d$count) * mean(X^2); plain <- first(); if (reml && isTRUE(plain$ok)) return(c(cox_laplace(D, M, FALSE, control), list(ml_reason = "a coefficient seems to be infinite, so that the restricted likelihood has no maximum"))) }
    }
    if (!isTRUE(plain$ok)) stop("the likelihood could not be evaluated at the starting values", call. = FALSE); if (p) at$x[seq_len(p)] <- plain$x
    # The maximum over the coefficients for given theta, from the joint maximum with the random effects. The curvature there is close to that of the marginal criterion.
    coefficients <- function(theta, r) {
        x <- r$x; m <- run(theta, x, FALSE); if (!p) return(m); i <- seq_len(p); V <- r$inverse[i, i, drop = FALSE]; last <- Inf
        for (k in 1:50) { if (!isTRUE(m$ok)) return(m); s <- as.numeric(V %*% m$gradient_beta); dec <- sum(s * m$gradient_beta); if (dec < 1e-14 || (dec < 1e-10 && dec > 0.5 * last)) break; last <- dec; x <- m$x; x[i] <- x[i] + s * min(1, 1 / max(abs(s))); new <- run(theta, x, FALSE); if (!isTRUE(new$ok)) break; m <- new }
        m$left <- dec; m
    }
    evaluate <- function(theta, keep = TRUE) {
        r <- run(theta, at$x, TRUE); if (!isTRUE(r$ok)) { r <- run(theta, c(plain$x, numeric(q)), TRUE); if (!isTRUE(r$ok)) return(list(value = -Inf, gradient = rep(0, nt))) }
        if (keep) at$x <- r$x; if (reml) return(r); m <- coefficients(theta, r); if (!isTRUE(m$ok)) return(list(value = -Inf, gradient = rep(0, nt))); m
    }
    memo <- NULL; get <- function(theta) { if (is.null(memo) || !identical(memo$theta, theta)) memo <<- list(theta = theta, r = evaluate(theta)); memo$r }
    search <- function(start) {
        f <- function(th) { v <- get(th)$value; if (is.finite(v)) -v else 1e10 }; o <- tryCatch(stats::nlminb(start, f, function(th) -as.numeric(get(th)$gradient), control = list(rel.tol = 1e-12, eval.max = 300, iter.max = 200)), error = function(e) NULL)
        if (is.null(o) || o$objective > 1e9) return(NULL); H <- matrix(0, nt, nt); h <- 1e-4; for (j in seq_len(nt)) { e <- replace(numeric(nt), j, h); H[, j] <- -(evaluate(o$par + e, FALSE)$gradient - evaluate(o$par - e, FALSE)$gradient) / (2 * h) }; H <- (H + t(H)) / 2
        g <- as.numeric(get(o$par)$gradient); good <- all(is.finite(H)) && min(eigen(H, TRUE, TRUE)$values) > 0; if (good) { th <- o$par + as.numeric(solve(H, g)); r <- get(th); if (is.finite(r$value) && r$value > -o$objective - 1e-7) { o$par <- th; o$objective <- -r$value; g <- as.numeric(r$gradient) } }
        list(theta = o$par, value = -o$objective, H = H, good = good, left = if (good) sum(g * solve(H, g)) / 2 else sum(g^2))
    }
    # The criterion does not depend on the sign of a column of L, so a standard deviation of zero is a stationary point, and it is a maximum only if the curvature is positive.
    # Several maxima can occur if a standard deviation is small, so other starting values are then used as well.
    best <- NULL; huge <- FALSE
    for (k in c(1, 2.4, 0.3)) { f <- search(ifelse(dia, 0.5 * k, 0)); if (is.null(f)) next; if (max(abs(f$theta)) > 10) { huge <- TRUE; next }; if (is.null(best) || f$value > best$value + 1e-7 || (!best$good && f$good && f$value > best$value - 1e-7)) best <- f; if (best$good && all(abs(best$theta[dia]) > 1e-2)) break }
    if (is.null(best)) {
        if (!reml) stop("the likelihood has no maximum, because there are too few groups or events for the variances of this model", call. = FALSE)
        return(c(cox_laplace(D, M, FALSE, control), list(ml_reason = if (huge) "the restricted likelihood has no maximum, because there are too few groups or events for the variances of this model" else "the restricted likelihood could not be maximized")))
    }
    for (t in T) for (b in unique(t$elements[, 2L])) { j <- t$par[t$elements[, 2L] == b] + 1L; k <- t$par[t$elements[, 1L] == b & t$elements[, 2L] == b] + 1L; if (best$theta[k] < 0) { best$theta[j] <- -best$theta[j]; best$H[j, ] <- -best$H[j, ]; best$H[, j] <- -best$H[, j] } } # positive diagonal elements
    at$x <- c(plain$x, numeric(q)); r <- run(best$theta, at$x, TRUE); m <- coefficients(best$theta, r); m <- run(best$theta, m$x, FALSE, TRUE, TRUE); if (!isTRUE(m$ok)) stop("the likelihood could not be evaluated at the estimates", call. = FALSE)
    i <- seq_len(p); S <- m$information_beta; slope <- r$slope[i, , drop = FALSE]; const <- sum(d$count - d$count * log(d$count)); H <- matrix(0, p + nt, p + nt)
    if (p) { H[i, i] <- S; H[i, p + seq_len(nt)] <- -S %*% slope; H[p + seq_len(nt), i] <- t(H[i, p + seq_len(nt)]) }
    # `loglik` is relative to the likelihood with the jumps as parameters; see `const` in cox_result(). The restricted value does not depend on the coding of the covariates.
    value <- if (reml) best$value + p / 2 * log(2 * pi) + if (p) as.numeric(determinant(as.matrix(D$B[i, , drop = FALSE]))$modulus) else 0 else m$value
    zero <- dia & abs(best$theta) < 1e-3; fine <- best$good || any(zero) && best$left < 1e-6
    G <- as.numeric(m$jump_gradient); V <- m$V[p + seq_len(q), , drop = FALSE]; alpha <- as.numeric(m$alpha) + G / d$count + as.numeric(crossprod(V, m$inverse %*% (V %*% G))) # see jump_gradient()
    list(beta = m$x[i], theta = best$theta, alpha = alpha, x = m$x, H = best$H, variance = if (p) safe_inverse(S) else matrix(0, 0L, 0L), slope = slope, loglik = value - const, start_loglik = plain$partial - const, converged = fine && best$left < 1e-5, positive = best$good,
         decrement = best$left, iterations = count, products = 0L, Q = 1L, laplace = TRUE, REML = reml, derivatives = list(ok = TRUE, information = H, B = m$B), inverse = m$inverse)
}

# The predicted random effects, their covariance matrices given the parameters and including the uncertainty of the baseline hazard, and their sum for each row.
laplace_ranef <- function(M, D, z) {
    p <- length(z$beta); L <- laplace_factors(D, z$theta); u <- z$x[-seq_len(p)]; if (!p) u <- z$x; at <- 0L; eta <- numeric(length(D$data$offset)); cv <- vector("list", length(L))
    for (f in seq_along(L)) { t <- D$terms[[f]]; k <- ncol(t$Z); b <- matrix(u[at + seq_len(k * t$m)], t$m, k, byrow = TRUE) %*% t(L[[f]]); eta <- eta + rowSums(t$Z * b[t$lev + 1L, , drop = FALSE])
        if (M$terms[[M$factors[[f]]$terms[1L]]]$known) L[[f]] <- M$terms[[M$factors[[f]]$terms[1L]]]$extra %*% L[[f]] # raw_ranef() multiplies the independent effects by this matrix
        cv[[f]] <- array(vapply(seq_len(t$m), function(j) { i <- at + (j - 1L) * k + seq_len(k); as.numeric(L[[f]] %*% z$inverse[i, i, drop = FALSE] %*% t(L[[f]])) }, numeric(k * k)), c(k, k, t$m)); at <- at + k * t$m }
    list(u = u, Lambda = L, condvar = cv, eta = eta)
}

# The matrices at the estimates, computed once for each fit. `slope` contains the derivatives of the predicted u with respect to (beta, theta).
laplace_state <- function(object) {
    e <- model_of(object); if (!is.null(e$laplace)) return(e$laplace); s <- cox_state(object); it <- object$internal; p <- length(it$beta); nt <- length(it$theta)
    r <- cox_laplace_cpp(s$D$data, s$D$terms, it$theta, it$x, FALSE, TRUE, TRUE); if (!isTRUE(r$ok)) stop("the likelihood could not be evaluated at the estimates", call. = FALSE)
    e$laplace <- list(inverse = r$inverse, V = r$V[p + seq_along(r$x[seq_len(length(r$x) - p)]), , drop = FALSE], slope = r$slope[, c(nt + seq_len(p), seq_len(nt)), drop = FALSE], u = r$x[p + seq_len(length(r$x) - p)]); e$laplace
}
# I_alpha^{-1} G for the log jumps, where I_alpha is the information after integration over the random effects: diag(d)^{-1} + V_u' K_uu^{-1} V_u.
laplace_solve <- function(object, G) { l <- laplace_state(object); G / cox_state(object)$D$data$count + crossprod(l$V, l$inverse %*% (l$V %*% G)) }

# Variance of l for rows with predicted random effects; see cox_variance(). Given xi, the errors of u and of the log jumps have the covariance matrices K_uu^{-1},
# diag(1/d) + V_u'K_uu^{-1}V_u, and -K_uu^{-1}V_u between them. A level without data adds the variance of its random effect.
laplace_variance <- function(object, Cx, d, good, times, link, base, BG, GG, col, S) {
    s <- cox_state(object); l <- laplace_state(object); it <- object$internal; M <- model_of(object)$model; p <- length(it$beta); L <- laplace_factors(s$D, it$theta); T <- length(times); out <- matrix(NA_real_, nrow(Cx), T); UG <- if (!link) l$inverse %*% (l$V %*% base$G)
    fixed <- vapply(M$factors, function(f) M$terms[[f$terms[1L]]]$known, TRUE)
    Z <- lapply(M$factors, function(f) if (M$terms[[f$terms[1L]]]$known) M$terms[[f$terms[1L]]]$extra[d$lev[[f$terms[1L]]], , drop = FALSE] else do.call(cbind, lapply(f$terms, function(i) d$Z[[i]] %*% M$terms[[i]]$A))); for (z in Z[!fixed]) good <- good & stats::complete.cases(z)
    for (i in split(which(good), ceiling(seq_len(sum(good)) / 500))) {
        n <- length(i); A <- matrix(0, n, length(l$u)); add <- numeric(n); cx <- Cx[i, , drop = FALSE]; at <- 0L
        for (f in seq_along(Z)) { t <- s$D$terms[[f]]; k <- ncol(t$Z); z <- Z[[f]][i, , drop = FALSE]; zl <- z %*% L[[f]]; lev <- d$lev[[M$factors[[f]]$terms[1L]]][i]; old <- !is.na(lev); add <- add + ifelse(old, 0, if (fixed[f]) L[[f]][1L]^2 else rowSums(zl^2)); if (fixed[f]) lev <- ifelse(old, 1L, NA); el <- t$elements + 1L
            if (any(old)) { for (b in seq_len(k)) A[cbind(which(old), at + (lev[old] - 1L) * k + b)] <- zl[old, b]; u <- matrix(l$u[at + seq_len(k * t$m)], t$m, k, byrow = TRUE)[lev[old], , drop = FALSE]; for (j in seq_len(nrow(el))) cx[old, p + t$par[j] + 1L] <- cx[old, p + t$par[j] + 1L] + z[old, el[j, 1L]] * u[, el[j, 2L]] }
            at <- at + k * t$m }
        cx <- cx + A %*% l$slope; own <- add + rowSums((A %*% l$inverse) * A); quad <- function(c) rowSums((c %*% it$V) * c)
        for (j in seq_len(T)) out[i, j] <- if (link) own + quad(cx) else { k <- (j - 1L) * S + col[i]; own - 2 * rowSums(A * t(UG)[k, , drop = FALSE]) + diag(GG)[k] + quad(cx - t(BG)[k, , drop = FALSE]) }
    }
    out
}
