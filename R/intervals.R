# Confidence intervals of means and prediction intervals of new observations, for predict().

# Design of the dispersion model at new data, and its known offset. The variables of the offset are required only if
# `need` is TRUE, because the mean of the response does not depend on them.
new_dispersion <- function(m, newdata, need) {
    n <- nrow(newdata); if (!length(all.vars(m$terms))) return(list(X = matrix(1, n, ncol(m$X), dimnames = list(NULL, colnames(m$X))), offset = 0))
    e <- as.list(attr(m$terms, "variables"))[-1L]; k <- attr(m$terms, "offset"); v <- setdiff(unlist(lapply(e[k], all.vars)), unlist(lapply(e[setdiff(seq_along(e), k)], all.vars)))
    if (length(miss <- setdiff(v, names(newdata)))) { if (need) stop("'newdata' needs the variable '", miss[1L], "', which specifies the known dispersion of the new observations", call. = FALSE); newdata[miss] <- 1 }
    f <- stats::model.frame(m$terms, newdata, xlev = m$xlev, na.action = stats::na.pass); o <- stats::model.offset(f)
    list(X = stats::model.matrix(m$terms, f, contrasts.arg = m$contrasts), offset = if (is.null(o)) 0 else as.numeric(o))
}

check_interval <- function(object, interval, type, level) {
    name <- object$family$family; if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1) stop("'level' must be a number between 0 and 1", call. = FALSE)
    if (name == "cumulative" && (interval == "prediction" || type != "link")) stop("intervals are not available for ordinal responses", call. = FALSE)
    if (interval == "confidence") { if (type %in% c("zprob", "disp")) stop(sprintf("confidence intervals are not available for type = \"%s\"", type), call. = FALSE); return(invisible()) }
    no_survey(object, "interval = \"prediction\"")
    if (type != "response") stop("prediction intervals are available only for type = \"response\"", call. = FALSE)
    if (several_predictors(object)) stop("prediction intervals are not available for models with random effects in 'ziformula' or 'dispformula'; use simulate()", call. = FALSE)
}
interval_output <- function(object, fit, lim, se, rn, in_sample) {
    m <- cbind(fit = as.numeric(fit), lwr = as.numeric(lim[[1L]]), upr = as.numeric(lim[[2L]])); rownames(m) <- rn; if (in_sample) m <- stats::napredict(object$na.action, m)
    if (is.null(se)) m else list(fit = m, se.fit = se)
}
# Limits for a new observation in each row. `lev` contains the levels of the grouping factors, or is NULL for a new group, whose random effects have the
# estimated covariance matrices.
prediction_limits <- function(object, X, off, Z, lev, Xd, Xz, offd, weights, level, in_sample, eta = NULL, se = NULL) {
    M <- engine_of(object)$model; name <- object$family$family; n <- nrow(X); bn <- names(object$coefficients)[!is.na(object$coefficients)]; Xb <- X[, bn, drop = FALSE]; a <- (1 - level) / 2
    if (!is.null(weights)) { if (!is.numeric(weights) || !length(weights) %in% c(1L, n) || anyNA(weights) || any(weights <= 0)) stop("'weights' must be positive, with one value or one for each row", call. = FALSE); weights <- rep_len(as.numeric(weights), n) }
    if (is_binomial(name)) {
        size <- if (!is.null(weights)) weights else if (in_sample) M$resp$size else rep(1, n); wt <- rep(1, n)
        if (all(size <= 1)) stop("a prediction interval is not informative for a single binary outcome. For the proportion in several trials, give their number in 'weights'", call. = FALSE)
        if (any(size != round(size))) stop("'weights' must be the numbers of trials", call. = FALSE)
    } else { size <- rep(1, n); wt <- (if (!is.null(weights)) weights else if (in_sample) { w <- stats::model.weights(object$frame); if (is.null(w)) rep(1, n) else ifelse(w > 0, w, 1) } else rep(1, n)) * exp(-offd) }
    if (!name %in% weighted_families) wt <- rep(1, n) # frequency weights
    if (!is.null(lev)) between <- function(o) numeric(n)
    else { new <- which(!object$smooth); between <- function(o) { v <- numeric(n); for (i in new) v <- v + rowSums((Z[[i]] %*% o$Sigma[[i]]) * Z[[i]]); v }
        eta <- off + as.numeric(Xb %*% object$coefficients[bn]); V <- object$vcov[object$part == "cond", object$part == "cond", drop = FALSE]; se <- sqrt(pmax(rowSums((Xb %*% V) * Xb), 0) + between(object)) }
    residual <- function(o) if (is.null(o$aux$disp)) rep(1, n) else exp(as.numeric(Xd[, names(o$aux$disp), drop = FALSE] %*% o$aux$disp))
    if (exact_gaussian(object)) {
        none <- lapply(Z, function(z) rep(0L, n)); at <- if (is.null(lev)) none else lev
        df <- variance_df(object, function(o) (if (length(M$terms)) newrow_variance(o, Xb, Z, at, theta = FALSE, known = TRUE) else fixed_variance(o, Xb)) + between(o) + residual(o) / wt)
        d <- stats::qt(1 - a, df) * sqrt(se^2 + residual(object) / wt); return(list(eta - d, eta + d))
    }
    pzi <- if (!is.null(object$aux$zi)) stats::plogis(as.numeric(Xz[, names(object$aux$zi), drop = FALSE] %*% object$aux$zi)); phi <- residual(object)
    lim <- lapply(c(a, 1 - a), function(p) response_quantile(object, p, eta, se, phi, wt, size, pzi)); if (is_binomial(name)) lapply(lim, `/`, size) else lim
}
# Variance of the fixed part at the variance parameters in `o`, for models without random effects.
fixed_variance <- function(o, Xb) { it <- o$internal; e <- engine_of(o); V <- engine_joint_cpp(e$ptr, c(it$beta, it$theta, it$aux)); D <- Xb %*% it$B; rowSums((D %*% V) * D) }

# Degrees of freedom of an estimated variance f(object), one for each row, from its first two moments: 2 f^2 / Var(f), with Var(f) by
# the delta method from the covariance matrix of the variance parameters. For a linear model without random effects, f is proportional to the residual
# variance and the result is the number of observations minus the number of coefficients.
variance_df <- function(object, f) {
    it <- object$internal; M <- engine_of(object)$model; p <- length(it$beta); nt <- length(it$theta); psi <- c(it$theta, it$aux); m <- length(psi); v <- f(object); if (!m) return(rep(Inf, length(v)))
    A <- it$V[p + seq_len(m), p + seq_len(m), drop = FALSE]; A[is.na(A)] <- 0; ai <- aux_index(M)
    at <- function(x) { o <- object; o$internal$theta <- x[seq_len(nt)]; o$internal$aux <- x[nt + seq_len(m - nt)]; if (nt) { S <- term_cov(M, o$internal$theta); names(S) <- names(object$Sigma); o$Sigma <- S }
        if (length(ai$disp)) o$aux$disp <- stats::setNames(as.numeric(M$od$B %*% o$internal$aux[ai$disp]), names(object$aux$disp)); f(o) }
    g <- matrix(vapply(seq_len(m), function(j) { h <- 1e-4 * max(1e-2, abs(psi[j])); (at(replace(psi, j, psi[j] + h)) - at(replace(psi, j, psi[j] - h))) / (2 * h) }, numeric(length(v))), length(v))
    s <- rowSums((g %*% A) * g); ifelse(s > 0 & v > 0, pmax(2 * v^2 / s, 1), Inf)
}

# Distribution function of the response with mean parameter mu, dispersion phi, prior weight wt, and number of trials size.
family_cdf <- function(name, q, mu, phi, wt, size, shape) switch(name,
    gaussian = stats::pnorm(q, mu, sqrt(phi / wt)), t = stats::pt((q - mu) / sqrt(phi / wt), shape),
    binomial = stats::pbinom(q, size, mu), Gamma = stats::pgamma(q, shape = wt / phi, scale = mu * phi / wt),
    beta = stats::pbeta(q, mu * phi, (1 - mu) * phi), lognormal = stats::plnorm(q, log(mu) - phi / (2 * wt), sqrt(phi / wt)),
    ordbeta = { p <- bound_probs(mu, shape); ifelse(q >= 1, 1, p$zero + (1 - p$zero - p$one) * stats::pbeta(q, mu * phi, (1 - mu) * phi)) },
    poisson = , truncated_poisson = stats::ppois(q, mu), nbinom2 = , truncated_nbinom2 = stats::pnbinom(q, mu = mu, size = phi),
    nbinom1 = , truncated_nbinom1 = stats::pnbinom(q, mu = mu, size = mu / phi),
    inverse.gaussian = { l <- wt / phi; s <- sqrt(l / q); ifelse(q <= 0, 0, stats::pnorm(s * (q / mu - 1)) + exp(2 * l / mu + stats::pnorm(-s * (q / mu + 1), log.p = TRUE))) },
    betabinomial = vapply(seq_along(q), function(j) if (q[j] < 0) 0 else sum(exp(lchoose(size[j], 0:q[j]) + lbeta(0:q[j] + mu[j] * phi[j], size[j] - 0:q[j] + (1 - mu[j]) * phi[j]) - lbeta(mu[j] * phi[j], (1 - mu[j]) * phi[j]))), 0),
    tweedie = { ph <- phi / wt; p <- shape; lam <- mu^(2 - p) / (ph * (2 - p)); a <- (2 - p) / (p - 1); sc <- ph * (p - 1) * mu^(p - 1)
        vapply(seq_along(q), function(j) { if (q[j] < 0) return(0); k <- max(1, stats::qpois(1e-13, lam[j])):(stats::qpois(1 - 1e-13, lam[j]) + 1); stats::dpois(0, lam[j]) + if (q[j] > 0) sum(stats::dpois(k, lam[j]) * stats::pgamma(q[j], k * a, scale = sc[j])) else 0 }, 0) })

# Quantiles of a new response when its linear predictor is normal with mean eta and standard deviation se: the smallest value q with
# P(Y <= q) >= prob. The distribution function is averaged over the linear predictor by the trapezoidal rule and inverted by bisection.
response_quantile <- function(object, prob, eta, se, phi, wt, size, pzi) {
    name <- object$family$family; n <- length(eta); if (n > 2000L) { k <- split(seq_len(n), ceiling(seq_len(n) / 2000)); return(unlist(lapply(k, function(i) response_quantile(object, prob, eta[i], se[i], phi[i], wt[i], size[i], pzi[i])), use.names = FALSE)) }
    h <- if (name %in% c("betabinomial", "tweedie")) 0.25 else 0.1; x <- seq(-8, 8, by = h); w <- stats::dnorm(x); w <- w / sum(w); if (all(se == 0)) { x <- 0; w <- 1 }
    k <- length(x); mu <- object$family$linkinv(eta + outer(se, x)); r <- function(v) rep(v, k); shape <- shape_value(object); cuts <- is_truncated(name)
    if (object$family$link %in% c("inverse", "1/mu^2") && (any(!is.finite(mu)) || any(mu <= 0))) stop("prediction intervals are not available, because the uncertainty of the linear predictor includes values that this link does not allow", call. = FALSE)
    p0 <- if (cuts) zero_prob(name, as.numeric(mu), r(phi))
    F <- function(q) { f <- family_cdf(name, r(q), as.numeric(mu), r(phi), r(wt), r(size), shape); if (cuts) f <- pmax(0, (f - p0) / (1 - p0)); f[is.nan(f)] <- 0
        f <- as.numeric(matrix(f, n) %*% w); if (is.null(pzi)) f else ifelse(q < 0, 0, pzi + (1 - pzi) * f) }
    if (is_count(name) || is_binomial(name)) {
        hi <- if (is_binomial(name)) size else { u <- pmax(1, ceiling(2 * apply(mu, 1L, stats::median))); for (i in 1:60) { low <- F(u) < prob; if (!any(low)) break; u[low] <- 2 * u[low] }; u }
        lo <- rep(-1, n); while (any(hi - lo > 1)) { m <- floor((lo + hi) / 2); up <- F(m) >= prob; hi[up & hi - lo > 1] <- m[up & hi - lo > 1]; lo[!up & hi - lo > 1] <- m[!up & hi - lo > 1] }
        return(hi)
    }
    bisect <- function(F, lo, hi, steps = 50L) { for (i in seq_len(steps)) { m <- (lo + hi) / 2; up <- F(m) >= prob; hi[up] <- m[up]; lo[!up] <- m[!up] }; hi }
    if (name %in% c("beta", "ordbeta")) return(ifelse(F(numeric(n)) >= prob, 0, bisect(F, numeric(n), rep(1, n))))
    if (name %in% c("gaussian", "t")) { c0 <- object$family$linkinv(eta); d <- sqrt(phi / wt) + abs(object$family$linkinv(eta + se) - c0); lo <- c0 - 4 * d; hi <- c0 + 4 * d
        for (i in 1:60) { a <- F(lo) >= prob; b <- F(hi) < prob; if (!any(a | b)) break; lo[a] <- c0[a] - 2 * (c0 - lo)[a]; hi[b] <- c0[b] + 2 * (hi - c0)[b] }; return(bisect(F, lo, hi)) }
    # positive responses, on the logarithmic scale
    G <- function(l) F(exp(l)); c0 <- log(apply(mu, 1L, stats::median)); lo <- c0 - 1; hi <- c0 + 1; zero <- F(numeric(n)) >= prob
    for (i in 1:12) { a <- G(lo) >= prob & lo > -700; b <- G(hi) < prob; if (!any(a | b)) break; lo[a] <- pmax(c0[a] - 2 * (c0 - lo)[a], -700); hi[b] <- c0[b] + 2 * (hi - c0)[b] }
    ifelse(zero, 0, exp(bisect(G, lo, hi)))
}
