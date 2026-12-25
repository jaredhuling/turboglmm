#' Second-order correction of a Laplace fit
#'
#' Maximizes the Laplace approximation of the log likelihood plus the next term of the
#' expansion of which it is the first term. This is meant for binary data and small
#' counts with crossed random effects, where quadrature is not available and the
#' Laplace approximation tends to underestimate the variances. For one grouping
#' factor, use `nAGQ` in [turboglmm()] instead, which is more accurate.
#'
#' The correction reduces the bias of the standard deviations, but it also makes
#' them more variable, so that their mean squared error changes little. With very few observations per level the expansion itself
#' breaks down. If a corrected standard deviation is more than 1.4 times the original
#' one, or the maximization fails, the original fit is returned with a warning.
#' The limit of 1.4 was chosen in simulations.
#'
#' One part of the second-order term is computed by simulation with a fixed seed, so
#' results are reproducible. Standard errors use the curvature of the Laplace
#' approximation at the corrected estimates.
#' @param object A model fitted by maximum likelihood with `nAGQ = 1`.
#' @param draws Number of random draws, an even number.
#' @param maxit Maximum number of iterations.
#' @return A fitted model. Its component `corrected` is `TRUE`, and [logLik()] includes the correction.
#' @seealso [check_laplace()], which estimates the size of the correction without refitting.
#' @examples
#' set.seed(1)
#' d <- data.frame(a = factor(sample(30, 300, TRUE)), b = factor(sample(30, 300, TRUE)),
#'                 x = rnorm(300))
#' d$y <- rbinom(300, 1, plogis(d$x + rnorm(30)[d$a] + rnorm(30)[d$b]))
#' fit <- turboglmm(y ~ x + (1 | a) + (1 | b), d, binomial)
#' correct_laplace(fit)
#' @export
correct_laplace <- function(object, draws = 200L, maxit = 20L) {
    stopifnot(inherits(object, "turboglmm"))
    if (isTRUE(object$corrected)) return(object)
    if (several_predictors(object)) stop("correct_laplace() is available only for random effects in the main formula", call. = FALSE)
    if (exact_gaussian(object) || !length(object$Sigma)) {
        message("the likelihood of this model is exact, so there is nothing to correct"); return(object)
    }
    if (object$nAGQ > 1L) stop("this fit uses quadrature, which is more accurate than the correction", call. = FALSE)
    if (object$REML) stop("correct_laplace() needs a maximum likelihood fit (REML = FALSE)", call. = FALSE)
    if (is.null(object$internal$hessian) || !object$fit$converged) stop("correct_laplace() needs a converged fit with hessian = TRUE", call. = FALSE)
    e <- engine_of(object); M <- e$model; it <- object$internal; psi <- it$psi; m <- length(psi)
    q <- sum(vapply(M$factors, function(f) f$m * f$K, 1))
    eps <- with_seed(1L, matrix(stats::rnorm(q * ceiling(draws / 2)), q)); eps <- cbind(eps, -eps)
    engine_set_state_cpp(e$ptr, it$u, it$beta)
    laplace <- function(x, g = FALSE) engine_eval_cpp(e$ptr, x, FALSE, g, 1e-14)
    extra <- function(x) engine_correction_cpp(e$ptr, matrix(x), eps)
    total <- function(x) laplace(x)$value - extra(x)
    sds <- function(x) unlist(lapply(engine_state_cpp(e$ptr, x, FALSE)$Lambda, function(L) sqrt(rowSums(L^2))))
    sd0 <- sds(psi)
    # Newton steps in coordinates where the Hessian of the Laplace part is the identity
    ev <- eigen(it$hessian, symmetric = TRUE)
    W <- ev$vectors %*% diag(1 / sqrt(pmax(ev$values, 1e-6 * max(ev$values))), m)
    f <- total(psi); ok <- FALSE; h <- 0.05
    for (i in seq_len(maxit)) {
        if (!is.finite(f)) break
        g <- as.numeric(crossprod(W, laplace(psi, TRUE)$gradient))
        gx <- vapply(seq_len(m), function(j) (extra(psi + h * W[, j]) - extra(psi - h * W[, j])) / (2 * h), 0)
        step <- gx - g; len <- sqrt(sum(step^2))
        if (!is.finite(len)) break
        if (max(abs(step)) < 0.01) { ok <- TRUE; break } # one percent of a standard error
        step <- step * min(1, 2 / len); t <- 1
        repeat {
            new <- psi + t * as.numeric(W %*% step); fn <- total(new)
            if (is.finite(fn) && fn < f || t < 0.005) break
            t <- t / 2
        }
        if (!(is.finite(fn) && fn < f)) { ok <- max(abs(step)) < 0.05; break }
        psi <- new; f <- fn
    }
    ratio <- if (is.finite(f)) max(sds(psi) / pmax(sd0, 0.05)) else Inf
    if (!ok || ratio > 1.4) {
        engine_set_state_cpp(e$ptr, it$u, it$beta); laplace(it$psi)
        warning("the second-order correction is not reliable for these data", if (ok) sprintf(" (it multiplies a standard deviation by %.1f)", ratio),
                ", so the Laplace fit is returned. There is little information per level of the grouping factors.", call. = FALSE)
        return(object)
    }
    H <- likelihood_hessian(e$ptr, psi, 1L); laplace(psi)
    r <- list(psi = psi, value = f, hessian = H, converged = TRUE, decrement = 0.5 * sum(step^2), mineig = min(eigen(H, TRUE, TRUE)$values),
              flat = object$fit$flat, iterations = c(0L, i), evaluations = object$fit$evaluations, factorizations = object$fit$factorizations, sparse = object$fit$sparse)
    out <- make_fit(M, object$spec, object$frame, object$call, object$formula, FALSE, 1L, r, e$ptr, object$control, object$fit$starts)
    out$corrected <- TRUE
    out
}
