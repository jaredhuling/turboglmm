#' Second-order correction of the Laplace approximation
#'
#' For binary data and small counts with few observations per level, the Laplace
#' approximation tends to underestimate the variances of the random effects. With
#' crossed random effects quadrature is not available, so this bias cannot be removed
#' by increasing `nAGQ`. This function reduces the bias by maximizing the Laplace
#' approximation of the log likelihood plus the next term in the expansion of the log integral (Ogden, 2021, equation 5). For models
#' with one grouping factor, quadrature through `nAGQ` in [turboglmm()] is more accurate
#' and is preferable.
#'
#' The correction reduces the bias of the estimated standard deviations but also
#' increases their variability. In our simulations the two effects were of similar size, so that the
#' mean squared error changed little. The correction is therefore most useful when the
#' variances themselves are of interest. The expansion is not reliable with very few
#' observations per level. If a corrected standard deviation is more than 1.4 times the
#' original one, or if the maximization fails, the original fit is returned with a
#' warning.
#'
#' Part of the second-order term is computed by simulation with a fixed seed, so repeated calls
#' yield the same result. Standard errors use the curvature of the Laplace approximation
#' at the corrected estimates.
#' @param object A model fitted by maximum likelihood with `nAGQ = 1`.
#' @param draws Number of random draws for the simulated part, an even number.
#' @param maxit Maximum number of iterations.
#' @return A fitted model. Its component `corrected` is `TRUE`, and [logLik()] includes the correction.
#' @references Ogden, H. (2021). On the error in Laplace approximations of high-dimensional integrals. *Stat*, 10(1), e380. \doi{10.1002/sta4.380}
#' @seealso [check_laplace()] estimates the size of the correction at the Laplace estimates.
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
    if (is_cox(object)) no_cox("correct_laplace()")
    if (isTRUE(object$corrected)) return(object)
    no_iterative(object, "correct_laplace()"); no_survey(object, "correct_laplace()")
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
    sds <- function(x) { s <- engine_state_cpp(e$ptr, x, FALSE); c(unlist(lapply(s$Lambda, function(L) sqrt(rowSums(L^2)))), abs(s$position_sd)) }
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
