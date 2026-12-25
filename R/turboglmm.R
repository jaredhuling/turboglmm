#' Fit a generalized linear mixed model
#'
#' Fits generalized linear mixed models by maximum likelihood (or restricted
#' maximum likelihood) under the Laplace approximation or adaptive Gauss-Hermite
#' quadrature.
#'
#' @section Random effects:
#' Terms are written as in lme4: `(1 | g)`, `(1 + x | g)`, `(1 | a/b)` for nested
#' and `(1 | a) + (1 | b)` for crossed factors. `(1 + x || g)` gives independent
#' coefficients, including the columns of a factor. A covariance structure for
#' the coefficients within a level is chosen by a prefix:
#' \describe{
#'   \item{`us()`}{unstructured (the default)}
#'   \item{`diag()`, `homdiag()`}{independent, with separate or common variances}
#'   \item{`cs()`, `homcs()`}{compound symmetry, with separate or common variances}
#'   \item{`ar1()`, `hetar1()`}{first-order autoregressive, with common or separate variances}
#'   \item{`toep()`, `homtoep()`}{Toeplitz, with separate or common variances}
#'   \item{`exp()`, `gau()`}{exponential or squared-exponential decay with the distance between
#'     positions, for example `exp(0 + factor(time) | id)` with numeric levels}
#' }
#' A known covariance matrix between the levels of a grouping factor, such as a
#' phylogenetic or kinship matrix, is given through `cov`.
#'
#' @section What is done automatically:
#' Covariates are centered, scaled, and orthogonalized internally, so their units
#' do not matter; results are reported on the original scale. Linearly dependent
#' columns are dropped, with a message. Variances may be estimated as exactly
#' zero, and this is reported as a property of the fit, not as a failure.
#' Convergence is judged from the Hessian at the solution: the fit is accepted
#' when the predicted remaining improvement in the log likelihood is below
#' `control$tol`. If a fit does not meet this criterion it is repeated from other
#' starting values before a warning is given. [diagnose()] explains any problem
#' found.
#'
#' This criterion certifies a local maximum. When a random-effect standard
#' deviation on the scale of a nonlinear link exceeds 5, the fit is therefore
#' repeated from two moderate starting values and the higher likelihood is kept.
#' The exception is a solution with a standard deviation above 20, where the Laplace
#' approximation is unreliable: a solution below 20 is preferred to it if its log
#' likelihood is at most 5 lower. A warning is given when the final estimates
#' indicate that the response is (nearly) perfectly predicted.
#'
#' @section Random effects for zero inflation and dispersion:
#' Terms in `ziformula` and `dispformula` are independent of those in the main formula, also when they
#' have the same grouping factor. In the output they are labeled, for example, `zi~id` and `disp~id`. The joint density of
#' several random effects of a group can have more than one mode or be nearly flat at its mode, for example when most
#' counts of the group are zero, and the Laplace approximation of the likelihood can then be far too high. Fits therefore avoid
#' parameter values where this happens. With one grouping factor and at most 3 coefficients per level in total,
#' `nAGQ = "auto"` also compares the fit with quadrature, and uses quadrature when the
#' estimates differ, which can take much longer. With several grouping factors a warning is given if no reliable maximum is found. The
#' predicted random effects are modes of their distribution given the data. Standard deviations in these two parts are limited to about 8.
#'
#' @section Comparison with other packages:
#' The Laplace approximation uses the observed information of the random effects,
#' as glmmTMB does. lme4 uses the expected information. The two are identical for
#' canonical links (logit, log for counts, identity for Gaussian) and differ
#' slightly for others, such as probit or Gamma with a log link.
#'
#' @param formula Model formula with random-effects terms. A formula without
#'   random effects is also accepted.
#' @param data Data frame.
#' @param family Response distribution and link; see [turboglmm_families].
#' @param ziformula One-sided formula for the zero-inflation probability (logit
#'   scale), `~ 1` for a constant probability. The default, `NULL`, is no zero inflation. It may contain random effects, such as
#'   `~ x + (1 | id)`; see Details.
#' @param dispformula One-sided formula for the logarithm of the dispersion parameter.
#'   For the Gaussian family the dispersion parameter is the residual variance. It may contain random effects, except for the
#'   Tweedie family.
#' @param weights Prior weights. As in [stats::glm()], these are numbers of trials
#'   for a binomial proportion and divide the dispersion for the Gaussian, Gamma,
#'   inverse Gaussian, t, and Tweedie families. For the other families they are
#'   frequency weights.
#' @param offset Offset for the linear predictor; `offset()` terms in the formula also work.
#' @param subset,na.action,contrasts As in [stats::glm()].
#' @param REML Use restricted maximum likelihood? The default is `TRUE` for Gaussian
#'   models with the identity link, as in `lme4::lmer()`, and `FALSE` otherwise. For other
#'   families `TRUE` integrates the fixed effects out of the Laplace approximation.
#'   Functions that need a maximum likelihood fit, such as [anova()] for models with
#'   different fixed effects, refit the model and say so.
#' @param nAGQ Number of quadrature points per random effect, or `"auto"`. 1 is the
#'   Laplace approximation, as in lme4 and glmmTMB. Larger values need a single
#'   grouping factor with at most 3 coefficients per level. The default, `"auto"`,
#'   starts with the Laplace approximation and increases the number (4, 7, 10, ...)
#'   until the next step would change no parameter by more than 0.05 standard errors.
#'   It keeps the Laplace approximation for models with several grouping factors or
#'   more than 3 coefficients, for REML, without the Hessian, and when the Laplace fit
#'   did not converge or has a random-effect standard deviation above 20. Models with random effects
#'   in `ziformula` or `dispformula` start at 10 points, also when the Laplace fit failed. The number
#'   used is shown by `summary()`. Models that will be compared by [AIC()] should use
#'   the same number; [anova()] takes care of this itself. See also [check_laplace()].
#' @param cov Named list of known covariance matrices, named by grouping factor.
#' @param prior Optional penalties from [turboglmm_prior()].
#' @param start Optional fitted model whose estimates are used as starting values.
#' @param control Settings from [turboglmm_control()].
#' @return An object of class `turboglmm`.
#' @examples
#' set.seed(1)
#' d <- data.frame(id = factor(rep(1:40, each = 8)), x = rnorm(320))
#' d$y <- rpois(320, exp(0.3 + 0.5 * d$x + rnorm(40, 0, 0.6)[d$id]))
#' fit <- turboglmm(y ~ x + (1 | id), data = d, family = poisson)
#' summary(fit)
#' @export
turboglmm <- function(formula, data = NULL, family = stats::gaussian(), ziformula = NULL, dispformula = ~ 1,
                     weights, offset, subset, na.action, contrasts = NULL, REML = NULL, nAGQ = "auto",
                     cov = NULL, prior = NULL, start = NULL, control = turboglmm_control()) {
    cl <- match.call()
    family <- resolve_family(family, parent.frame())
    if (is.null(data)) data <- environment(formula)
    if (!is.null(ziformula) && identical(deparse1(ziformula[[length(ziformula)]]), "0")) ziformula <- NULL
    zf <- parse_part(ziformula, "zi"); df <- parse_part(dispformula, "disp")
    if (length(df$bars) && family$family == "tweedie") stop("random effects in 'dispformula' are not available for the tweedie family", call. = FALSE)
    if (!is.null(ziformula) && (family$family %in% c("gaussian", "t", "cumulative", "tweedie")))
        stop(sprintf("zero inflation is not available for the %s family", family$family), call. = FALSE)
    if ((length(all.vars(dispformula)) || length(df$bars)) && !isTRUE(family_table[[family$family]]$disp))
        stop(sprintf("the %s family has no dispersion parameter, so 'dispformula' cannot be used", family$family), call. = FALSE)
    sm <- extract_smooths(formula) # first, because splitting off the random effects would drop s()
    pf <- parse_formula(sm$fixed)
    if (!is.null(cov) && (is.null(names(cov)) || !all(names(cov) %in% vapply(c(pf$bars, zf$bars, df$bars), `[[`, "", "name"))))
        stop("'cov' must be a list named by grouping factors of the model", call. = FALSE)

    if (is.data.frame(data)) pf <- expand_dot(pf, data)
    pf$bars <- c(pf$bars, zf$bars, df$bars)
    mfc <- cl[c(1L, match(c("data", "subset", "weights", "offset", "na.action"), names(cl), 0L))]
    mfc[[1L]] <- quote(stats::model.frame)
    mfc$formula <- frame_formula(pf$fixed, pf$bars, c(list(zf$fixed, df$fixed), lapply(sm$smooths, function(e) as.call(list(as.name("~"), e)))), data)
    mfc$drop.unused.levels <- TRUE
    frame <- eval(mfc, parent.frame())
    if (nrow(frame) == 0L) stop("no complete observations", call. = FALSE)

    spec <- list(fixed = pf$fixed, bars = pf$bars, ziformula = ziformula, dispformula = dispformula, zi_fixed = zf$fixed, disp_fixed = df$fixed, contrasts = contrasts, smooths = sm$smooths,
                 cov = cov, prior = check_prior(prior), family = family)
    if (is.null(REML)) REML <- family$family == "gaussian" && family$link == "identity"
    M <- build_model(spec, frame)
    if (isTRUE(control$setup_only)) return(list(M = M, spec = spec, frame = frame, call = cl, formula = formula, REML = REML, nAGQ = nAGQ, control = control)) # for turboglmm_many()
    fit_model(M, spec, frame, cl, formula, REML, nAGQ, start, control)
}

sub_design <- function(f, frame, contrasts = NULL) {
    tt <- stats::delete.response(stats::terms(f))
    if (length(all.vars(tt)) == 0L) {
        k <- attr(tt, "intercept")
        return(list(X = matrix(1, nrow(frame), k, dimnames = list(NULL, rep("(Intercept)", k))), terms = tt))
    }
    mf <- stats::model.frame(tt, frame, na.action = stats::na.pass, drop.unused.levels = TRUE)
    tt <- attr(mf, "terms")
    X <- stats::model.matrix(tt, mf, contrasts.arg = contrasts[names(contrasts) %in% names(mf)])
    if (any(!is.finite(X))) stop("non-finite values in the design matrix, in: ", paste(colnames(X)[colSums(!is.finite(X)) > 0], collapse = ", "), call. = FALSE)
    list(X = X, terms = tt, xlev = stats::.getXlevels(tt, mf), contrasts = attr(X, "contrasts"), offset = stats::model.offset(mf))
}

# Turns the specification and a model frame into designs and engine input.
build_model <- function(spec, frame) {
    fx <- sub_design(spec$fixed, frame, spec$contrasts)
    n <- nrow(frame)
    off <- rep(0, n)
    for (o in list(frame[["(offset)"]], fx$offset)) if (!is.null(o)) off <- off + as.numeric(o)
    resp <- make_response(stats::model.response(frame, "any"), stats::model.weights(frame), spec$family)
    check_support(resp, spec$family$family, !is.null(spec$ziformula))
    zi <- if (is.null(spec$ziformula)) NULL else sub_design(spec$zi_fixed, frame)
    dp <- sub_design(spec$disp_fixed, frame)
    terms <- make_terms(spec$bars, frame, spec$cov); smooths <- NULL
    if (length(spec$smooths)) {
        sm <- build_smooths(spec$smooths, frame, environment(spec$fixed)); smooths <- sm$parts; terms <- c(terms, sm$terms)
        if (!is.null(sm$X)) { a <- attributes(fx$X); fx$X <- cbind(fx$X, sm$X); attr(fx$X, "assign") <- c(a$assign, rep(-1L, ncol(sm$X))); attr(fx$X, "contrasts") <- a$contrasts }
    }
    for (t in terms) if (!t$known && !is_smooth(t)) {
        if (nlevels(t$f) < 2L) stop(sprintf("the grouping factor '%s' has only one level", t$name), call. = FALSE)
        if (term_part(t) == "cond" && nlevels(t$f) * t$k >= n && spec$family$family %in% c("gaussian", "t", "Gamma", "inverse.gaussian") && nlevels(t$f) >= n)
            stop(sprintf("the grouping factor '%s' has a level for every observation, so its variance cannot be separated from the residual variance", t$name), call. = FALSE)
    }
    E <- engine_data(resp, off, fx$X, dp$X, if (is.null(zi)) NULL else zi$X, terms, spec$family, spec$prior)
    c(E, list(resp = resp, offset = off, fx = fx, zi = zi, dp = dp, terms = terms, smooths = smooths))
}

fit_model <- function(M, spec, frame, call, formula, REML, nAGQ, start, control) {
    name <- spec$family$family
    if (REML && name == "cumulative") stop("REML is not available for ordinal models", call. = FALSE)
    auto <- asked_auto <- identical(nAGQ, "auto")
    if (auto) nAGQ <- 1L
    if (!is.numeric(nAGQ) || length(nAGQ) != 1L || is.na(nAGQ) || nAGQ < 1) stop("'nAGQ' must be a positive whole number or \"auto\"", call. = FALSE)
    nAGQ <- nAGQ0 <- as.integer(nAGQ)
    several <- length(M$data$parts) > 0L
    exact <- name == "gaussian" && spec$family$link == "identity" && !several
    if (auto && (REML || exact || !control$hessian || length(M$factors) != 1L || M$factors[[1L]]$K > 3L)) auto <- FALSE
    if (nAGQ > 1L) {
        if (REML) stop("nAGQ > 1 cannot be combined with REML", call. = FALSE)
        if (length(M$factors) != 1L) stop("nAGQ > 1 needs exactly one grouping factor; use the Laplace approximation (nAGQ = 1)", call. = FALSE)
        if (M$factors[[1L]]$K > 3L) stop("nAGQ > 1 supports at most 3 random coefficients per level", call. = FALSE)
        if (exact) nAGQ <- 1L # the Laplace approximation is exact
    }
    prev <- if (is.null(control$threads)) NULL else set_threads_cpp(cap_threads(control$threads))
    if (!is.null(prev)) on.exit(set_threads_cpp(prev), add = TRUE)
    msgs <- character()
    dropped <- setdiff(seq_along(M$xnames), M$ox$keep)
    if (length(dropped)) message("fixed-effect columns dropped because they are linear combinations of others: ", paste(M$xnames[dropped], collapse = ", "))
    if (isTRUE(spec$prior$soft)) {
        if (!is_binomial(name)) stop("the penalty 'soft' is available only for binary and binomial responses", call. = FALSE)
        if (REML) stop("the penalty 'soft' cannot be combined with REML", call. = FALSE)
        if (several) stop("the penalty 'soft' is available only for random effects in the main formula", call. = FALSE)
        M$data$soft <- soft_scale(M)
    }
    ptr <- engine_new_cpp(M$data, exact)
    minutes <- engine_work_cpp(ptr) * 4.5e-8 / 60 # measured for fits of 3 to 130 seconds
    if (minutes > 2) message(sprintf("The crossed random effects have many levels that occur together; this fit may take %s or more.", if (minutes < 90) sprintf("%.0f minutes", minutes) else if (minutes < 2880) sprintf("%.0f hours", minutes / 60) else sprintf("%.0f days", minutes / 1440)))
    s <- start_values(M$resp, M$offset, M, spec$family)
    if (!is.null(start)) s <- warm_start(start, s, M)
    try_fit <- function(theta, aux, beta, skip = FALSE, newton = 15L)
        engine_fit_cpp(ptr, c(theta, aux), beta, s$prec, REML && length(beta) > 0L, control$hessian, control$maxit, control$tol, control$verbose, skip, newton)
    rotatable <- any(vapply(M$data$terms, function(t) t$type == cov_codes[["us"]] && t$k > 1L, TRUE))
    r <- try_fit(s$theta, s$aux, s$beta, newton = if (rotatable) 6L else 15L)
    tries <- 1L
    if (several && !isTRUE(r$ok)) for (a in c(0.1, 0.01)) { # the curvature is safe when the variances are small
        r <- try_fit(moderate_theta(M, a), s$aux, s$beta, skip = a < 0.1); tries <- tries + 1L; if (isTRUE(r$ok)) break }
    # A singular covariance matrix can slow Newton's method; continue from the same
    # point in coordinates that remove the difficulty (see rotate_terms).
    if (rotatable && isTRUE(r$ok) && !isTRUE(r$converged) && all(is.finite(r$psi))) {
        pp <- split_psi(M, r$psi, REML && ncol(M$ox$B) > 0L); e <- eigen_rotation(M, pp$theta)
        old <- list(M = M, ptr = ptr)
        M <- rotate_terms(M, e$rotation); ptr <- engine_new_cpp(M$data, exact)
        r2 <- try_fit(e$theta, pp$aux, if (length(pp$beta)) pp$beta else s$beta, skip = TRUE)
        if (isTRUE(r2$ok) && r2$value <= r$value + 1e-6 * (1 + abs(r$value))) {
            r <- r2
            for (i in seq_along(e$rotation)) if (!is.null(Q <- e$rotation[[i]])) { # the starting values in the new coordinates
                it <- M$tstart[i] + seq_len(M$npar[i]); L <- matrix(0, ncol(Q), ncol(Q)); L[lower.tri(L, TRUE)] <- s$theta[it]
                L <- chol_psd(crossprod(Q, tcrossprod(L)) %*% Q); s$theta[it] <- L[lower.tri(L, TRUE)]
            }
        } else { M <- old$M; ptr <- old$ptr }
    }
    # Other starting values, used only when the first fit does not pass the check.
    alt <- list(c(0.25, 0), c(3, 0), c(1, 1), c(0.1, 1))
    # With random effects in several predictors the Laplace approximation can fail
    # (see smallest_pivot() in engine.h) where quadrature does not.
    rescue <- several && isTRUE(r$ok) && (auto || nAGQ > 1L)
    while (!rescue && (!isTRUE(r$ok) || !isTRUE(r$converged)) && tries <= control$restarts) {
        a <- alt[[(tries - 1L) %% length(alt) + 1L]]
        beta <- if (a[2L] == 1) s$beta * 0.5 else s$beta
        r2 <- try_fit(s$theta * a[1L], s$aux, beta)
        if (isTRUE(r2$ok) && (!isTRUE(r$ok) || (isTRUE(r2$converged) && r2$value < r$value + 1e-4) || r2$value < r$value - 1e-6)) r <- r2
        tries <- tries + 1L
    }
    # Large random-effect standard deviations on the scale of a nonlinear link are
    # often a second, spurious optimum: with little information per level the Laplace
    # approximation can overstate the likelihood there. Look for an optimum from
    # moderate starting values. The higher likelihood wins, except that a solution
    # with a standard deviation above 20 loses to a moderate one whose log likelihood
    # is at most 5 lower, a difference within the error of the approximation there.
    if (!rescue && isTRUE(r$ok) && spec$family$link != "identity" && length(M$factors) && (sd1 <- largest_sd(ptr, r, REML && ncol(M$ox$B) > 0L)) > 5) {
        for (a in c(0.3, 1)) {
            r2 <- try_fit(moderate_theta(M, a), s$aux, s$beta, skip = TRUE); tries <- tries + 1L
            if (!isTRUE(r2$ok) || !isTRUE(r2$converged)) next
            sd2 <- largest_sd(ptr, r2, REML && ncol(M$ox$B) > 0L)
            allowance <- if (sd1 > 20 && sd2 <= 20) 5 else if (sd2 > 20 && sd1 <= 20) -5 else 0
            if (!isTRUE(r$converged) || r2$value < r$value + allowance - 1e-8) { r <- r2; sd1 <- sd2 }
        }
    }
    if (!isTRUE(r$ok)) stop("the likelihood could not be evaluated at any starting value. Check that the link function suits the response ",
                            "(for example, a log link for a binomial response fails when fitted probabilities reach 1).", call. = FALSE)
    agq_fit <- function(r, k, newton = TRUE) {
        gh <- gauss_hermite(k)
        engine_eval_cpp(ptr, r$psi, FALSE, FALSE, 1e-10)
        H <- if (length(r$hessian) && isTRUE(r$converged)) r$hessian else diag(c(rep(length(M$data$y) / 4, length(r$psi) - length(s$prec)), 1 / s$prec), length(r$psi))
        rq <- engine_agq_fit_cpp(ptr, r$psi, H, gh$node, log(gh$weight), control$maxit, control$tol, control$verbose, newton)
        if (!isTRUE(rq$ok)) stop("adaptive quadrature failed", call. = FALSE)
        rq
    }
    agq_change <- NULL # largest change, in standard errors, expected from more points
    if (auto && (rescue || isTRUE(r$converged)) && largest_sd(ptr, r, FALSE) <= 20) {
        last <- c(31L, 31L, 10L)[M$factors[[1L]]$K]; polished <- TRUE; saddle <- FALSE; first <- if (!several) 4L else if (M$factors[[1L]]$K == 3L) 7L else 10L
        if (!isTRUE(r$converged)) { # the Laplace stage failed: start from its result and from moderate values
            try_agq <- function(r, newton) tryCatch(agq_fit(r, first, newton), error = function(e) NULL)
            two <- Filter(Negate(is.null), list(try_agq(r, FALSE), try_agq(list(psi = c(s$beta, moderate_theta(M, 0.5), s$aux), converged = FALSE), FALSE))); tries <- tries + 1L
            r2 <- if (length(two)) try_agq(two[[which.min(vapply(two, `[[`, 0, "value"))]], TRUE); if (!is.null(r2) && all(is.finite(r2$psi))) { r <- r2; nAGQ <- first; first <- first + 1L } }
        settled <- function(k) { check <- agq_shift(ptr, r$psi, r$hessian, k); saddle <<- check$saddle; agq_change <<- max(abs(check$shift)); !is.finite(agq_change) || (agq_change < 0.05 && !check$saddle) }
        ladder <- if (!several) seq(first, last, by = 3L) else if (M$factors[[1L]]$K == 3L) c(7L, 10L, 13L) else c(10L, 15L, 21L, 31L)
        for (k in ladder[ladder >= first]) {
            if (isTRUE(r$converged) && settled(k)) {
                if (polished) break
                r <- agq_fit(r, nAGQ); polished <- TRUE # the Hessian, and a check for saddle points
                if (settled(k)) break
            }
            # only the Newton stage leaves a saddle point, whatever the number of points
            r2 <- tryCatch(agq_fit(r, k, newton = saddle || !isTRUE(r$converged)), error = function(e) NULL)
            if (is.null(r2) || !all(is.finite(r2$psi))) break # keep the last good fit
            nAGQ <- k; r <- r2; polished <- saddle
        }
        if (!polished) { r <- agq_fit(r, nAGQ); settled(nAGQ + if (several) 5L else 3L) }
    } else if (nAGQ > 1L) r <- agq_fit(r, nAGQ)
    if (exact && engine_rows_cpp(ptr) < length(M$data$y)) ptr <- engine_new_cpp(M$data) # for row-level results
    out <- make_fit(M, spec, frame, call, formula, REML, nAGQ, r, ptr, control, tries)
    out$fit$agq_change <- agq_change
    if (several) { # see wall() in engine.h
        L <- engine_state_cpp(ptr, r$psi, out$REML)$Lambda
        big <- vapply(seq_along(M$terms), function(i) term_part(M$terms[[i]]) != "cond" && max(sqrt(rowSums(L[[M$tpos[[i]][1L]]][M$tpos[[i]][2L] + seq_len(M$terms[[i]]$k), , drop = FALSE]^2))) > 7.99, TRUE)
        out$fit$at_limit <- vapply(M$terms[big], `[[`, "", "name")
    }
    sep <- separation(out)
    if (sep && control$separation == "penalize" && !REML && !several && is_binomial(name)) {
        message("separation: some estimates are infinite or nearly so. The model was fitted with a mild penalty that keeps them finite; ",
                "see turboglmm_prior(). Use control = turboglmm_control(separation = \"warn\") to turn this off.")
        spec$prior$soft <- TRUE
        return(fit_model(M, spec, frame, call, formula, REML, if (asked_auto) "auto" else nAGQ0, NULL, control))
    }
    if (length(out$fit$at_limit)) warning("the standard deviation of ", paste(out$fit$at_limit, collapse = " and "), " is at its upper limit: groups seem to have this feature entirely or not at all; see diagnose()", call. = FALSE)
    else if (!out$fit$converged) warning("the fit did not meet the convergence criterion; see diagnose() for the likely cause", call. = FALSE)
    else if (sep) warning("some estimates are extremely large, because ", if (is_count(name)) "every count is zero for some values of the covariates. " else "a covariate or the groups (nearly) perfectly predict the response. ",
                          "Use prior = turboglmm_prior(", if (is_binomial(name) && !REML && !several) "soft = TRUE" else "beta_sd = 2.5", ") for finite estimates; see diagnose()", call. = FALSE)
    out
}

# Factor of the penalty for separation: the square root of the average approximate
# variance of the linear predictor at beta = 0, which is 4 p / (number of trials).
soft_scale <- function(M) 2 * sqrt(ncol(M$ox$B) / sum(M$resp$size * M$resp$wt))

# The same model fitted by maximum likelihood, for comparisons that need it. The
# likelihood has a finite supremum under separation, so likelihood ratio tests use
# fits without the penalty.
refit_ml <- function(object, quiet = FALSE) {
    soft <- isTRUE(object$spec$prior$soft)
    if (!object$REML && !soft) return(object)
    if (!quiet) message("model refitted by maximum likelihood", if (object$REML) " (REML = FALSE)" else " without the penalty")
    spec <- object$spec; spec$prior$soft <- FALSE; M <- engine_of(object)$model; M$data$soft <- 0
    ctl <- object$control; if (soft) ctl$separation <- "warn"
    f <- function() fit_model(M, spec, object$frame, object$call, object$formula, FALSE, object$nAGQ, if (soft) NULL else object, ctl)
    if (soft) suppressWarnings(f()) else f()
}

# The same model with another number of quadrature points.
refit_points <- function(object, k) {
    if (object$nAGQ == k || !length(engine_of(object)$model$factors)) return(object)
    fit_model(engine_of(object)$model, object$spec, object$frame, object$call, object$formula, object$REML, k, object, object$control)
}

# Change in the estimates, in standard errors, that one Newton step towards the
# maximum of the k-point quadrature likelihood would make.
agq_shift <- function(ptr, psi, H, k) {
    gh <- gauss_hermite(k); lw <- log(gh$weight)
    f <- function(x, g = FALSE) engine_agq_value_cpp(ptr, x, gh$node, lw, g)
    f0 <- f(psi, TRUE); V <- safe_inverse(H); se <- sqrt(diag(V)); step <- -as.numeric(V %*% attr(f0, "gradient"))
    # Where a covariance matrix has less than full rank the gradient is zero by
    # symmetry whatever the approximation, and only the curvature shows that the
    # point is not a maximum of the more accurate likelihood.
    saddle <- FALSE
    for (j in which(abs(psi) < 1e-3 * se)) { e <- replace(numeric(length(psi)), j, 0.1 * se[j]); saddle <- saddle || isTRUE(f(psi + e) - 2 * f0 + f(psi - e) < -1e-4) }
    list(saddle = saddle, step = step, shift = step / se)
}
approx_shift <- function(objective, psi, H) {
    V <- safe_inverse(H); se <- sqrt(diag(V)); d <- diag(H); d <- sqrt(pmax(d, 1e-8 * max(d)))
    e <- eigen(H / tcrossprod(d), symmetric = TRUE)
    # derivatives along directions in which the Laplace likelihood has unit curvature
    W <- (e$vectors / d) %*% diag(1 / sqrt(pmax(e$values, 1e-9)), length(psi)); h <- 1e-2
    up <- vapply(seq_along(psi), function(j) objective(psi + h * W[, j]), 0); down <- vapply(seq_along(psi), function(j) objective(psi - h * W[, j]), 0)
    step <- -as.numeric(W %*% ((up - down) / (2 * h)))
    # Where a covariance matrix has less than full rank the gradient is zero by
    # symmetry whatever the approximation, and only the curvature shows that the
    # point is not a maximum of the more accurate likelihood.
    saddle <- isTRUE(any((up - 2 * objective(psi) + down) / h^2 < -0.01))
    list(saddle = saddle, step = step, shift = step / se)
}

# Nodes and weights for a standard normal weight function (Golub and Welsch).
gauss_hermite <- function(n) {
    J <- matrix(0, n, n); i <- seq_len(n - 1L)
    J[cbind(i, i + 1L)] <- J[cbind(i + 1L, i)] <- sqrt(i)
    e <- eigen(J, symmetric = TRUE)
    x <- (e$values - rev(e$values)) / 2; w <- e$vectors[1L, ]^2; w <- (w + rev(w)) / 2
    list(node = x, weight = w / sum(w))
}

# Largest standard deviation that a random-effects term adds to the linear
# predictor. The internal design columns have unit mean square.
largest_sd <- function(ptr, r, REML) {
    L <- engine_state_cpp(ptr, r$psi, REML)$Lambda
    max(0, vapply(L, function(l) max(sqrt(rowSums(l^2))), 0))
}

# Starting values with standard deviation sd0 and no correlation.
moderate_theta <- function(M, sd0) {
    as.numeric(unlist(lapply(seq_along(M$data$terms), function(i) {
        t <- M$data$terms[[i]]; k <- t$k; np <- M$npar[i]
        if (t$type == 0L) { L <- diag(sd0, k); L[lower.tri(L, TRUE)] }
        else if (t$type == 1L) rep(sd0, k)
        else if (t$type %in% c(3L, 6L, 7L)) c(rep(log(sd0), k), rep(0.1, np - k))
        else c(sd0, rep(0.1, np - 1L))
    })))
}

# Estimates that are infinite or nearly so: (nearly) perfect prediction of a
# categorical response by a covariate or by the groups, or a covariate pattern in which
# every count is zero. The internal columns have unit mean square, so a standard error above
# 100 there means that the likelihood is flat in some direction of the predictor.
separation <- function(object) {
    name <- object$family$family; b <- object$internal$beta; eta <- object$linear.predictors
    categorical <- is_binomial(name) || name == "cumulative"
    if (!categorical && !(is_count(name) && object$family$link == "log") || object$spec$prior$beta_prec > 0 || isTRUE(object$spec$prior$soft)) return(FALSE)
    se <- sqrt(abs(diag(object$internal$V)))[seq_along(b)]
    if (any(!is.finite(se)) || any(se > 100)) return(TRUE)
    categorical && isTRUE(any(abs(b) > 8 & se > 4) || mean(abs(eta - mean(eta)) > 15) > 0.05)
}

warm_start <- function(start, s, M) {
    if (!inherits(start, "turboglmm")) stop("'start' must be a fitted turboglmm model", call. = FALSE)
    it <- start$internal
    if (length(it$theta) == length(s$theta) && length(start$Sigma) == length(M$terms)) {
        # the two models may use different internal coordinates, b = A b_int
        for (i in seq_along(M$terms)) if (M$data$terms[[i]]$type == cov_codes[["us"]] && !M$terms[[i]]$known && ncol(start$Sigma[[i]]) == M$data$terms[[i]]$k) {
            R <- tryCatch(solve(M$terms[[i]]$A), error = function(e) NULL)
            if (is.null(R)) next
            L <- chol_psd(R %*% start$Sigma[[i]] %*% t(R)); it$theta[M$tstart[i] + seq_len(M$npar[i])] <- L[lower.tri(L, TRUE)]
        }
    }
    if (length(it$theta) == length(s$theta)) s$theta <- ifelse(abs(it$theta) < 1e-3, sign(it$theta + 1e-300) * 1e-2, it$theta)
    if (length(it$aux) == length(s$aux)) s$aux <- it$aux
    if (length(it$beta) == length(s$beta)) {
        # same column space or not, start from the closest linear predictor
        s$beta <- if (identical(dim(it$B), dim(M$ox$B)) && isTRUE(all.equal(it$B, M$ox$B))) it$beta else s$beta
    }
    s
}

#' Control settings for turboglmm
#'
#' @param tol Convergence tolerance: the predicted remaining improvement in the
#'   log likelihood at which the fit is accepted.
#' @param maxit Maximum number of quasi-Newton iterations per stage.
#' @param restarts Number of other starting values tried when a fit does not converge.
#' @param hessian Compute the exact Hessian? It gives the standard errors of all
#'   parameters and the convergence check. With `FALSE`, for example inside a
#'   bootstrap, standard errors of fixed effects are conditional on the variance parameters.
#' @param separation What to do when estimates of a binary or binomial model are infinite or nearly
#'   so because a covariate or the groups predict the response (almost) perfectly: refit
#'   with the penalty `turboglmm_prior(soft = TRUE)` and say so, or only warn.
#' @param threads Number of threads for this fit; `NULL` uses [turboglmm_threads()].
#' @param verbose Print progress?
#' @return A list of settings.
#' @export
turboglmm_control <- function(tol = 1e-8, maxit = 200L, restarts = 3L, hessian = TRUE, separation = c("penalize", "warn"),
                              threads = NULL, verbose = FALSE) {
    stopifnot(is.numeric(tol), tol > 0, maxit >= 1, restarts >= 0)
    separation <- match.arg(separation)
    list(tol = tol, maxit = as.integer(maxit), restarts = as.integer(restarts), hessian = isTRUE(hessian), separation = separation, threads = threads, verbose = isTRUE(verbose))
}

#' Penalties for difficult data sets
#'
#' Optional penalties on the log likelihood. Only `soft` is ever applied without a
#' request: when [turboglmm()] detects separation in a binary or binomial model, it
#' refits with this penalty and prints a message (see [turboglmm_control()]).
#'
#' The `soft` penalty is that of Sterzinger and Kosmidis (2023). It adds to the log
#' likelihood the logarithm of Jeffreys' prior of the model without random effects, and minus
#' Huber loss functions of the logarithms of the diagonal elements and of the off-diagonal
#' elements of the Cholesky factors of the covariance matrices, all multiplied by
#' \eqn{2\sqrt{p/n}}{2 sqrt(p/n)} for p fixed effects and n trials. This keeps all estimates finite and
#' variances positive, and its effect vanishes in large samples. Fixed-effects estimates do not depend
#' on the contrasts used. Two details differ from the paper, which treats logistic regression: the
#' penalty is also offered for other links, and the part for the covariance matrices is applied after the
#' columns of a random-effects term have been standardized and orthogonalized, so that it does not
#' depend on the units of the covariates (a random intercept is unaffected).
#' Standard errors use the curvature of the log likelihood without the penalty, as in the
#' paper. `logLik()` gives the log likelihood without the penalty at the penalized estimates.
#' [anova()] and [drop1()] refit without the penalty, because likelihood ratio
#' tests remain well defined under separation.
#'
#' @references Sterzinger, P. and Kosmidis, I. (2023). Maximum softly-penalized likelihood for mixed
#'   effects logistic regression. *Statistics and Computing*, 33(2), 53.
#' @param soft Use the penalty described under Details? For binary and binomial responses.
#' @param beta_sd Standard deviation of independent normal priors for the fixed effects
#'   (except the intercept) after the covariates have been standardized to unit
#'   variance and orthogonalized. `Inf` for no penalty.
#' @param avoid_singular Add the logarithm of the determinant of each covariance matrix
#'   factor, times this number, to the log likelihood. 0 for no penalty; 1 is a mild penalty.
#' @return A list for the `prior` argument of [turboglmm()].
#' @export
turboglmm_prior <- function(beta_sd = Inf, avoid_singular = 0, soft = FALSE) {
    stopifnot(is.logical(soft), !is.na(soft), is.numeric(beta_sd), beta_sd > 0, is.numeric(avoid_singular), avoid_singular >= 0)
    structure(list(beta_prec = if (is.finite(beta_sd)) 1 / beta_sd^2 else 0, cov_shape = avoid_singular, soft = soft), class = "turboglmm_prior")
}
check_prior <- function(prior) {
    if (is.null(prior)) return(turboglmm_prior())
    if (!inherits(prior, "turboglmm_prior")) stop("'prior' must come from turboglmm_prior()", call. = FALSE)
    prior
}

# ---- results on the original scale -------------------------------------------

split_psi <- function(M, psi, REML) {
    p <- if (REML) 0L else ncol(M$ox$B); nt <- sum(M$npar)
    list(beta = psi[seq_len(p)], theta = psi[p + seq_len(nt)], aux = psi[-seq_len(p + nt)][seq_len(length(psi) - p - nt)])
}
aux_index <- function(M) {
    f <- M$data$family; i <- 0L; out <- list()
    if (f$disp) { out$disp <- seq_len(ncol(M$od$B)); i <- ncol(M$od$B) }
    if (f$shape) { out$shape <- i + 1L; i <- i + 1L }
    if (f$zi) { out$zi <- i + seq_len(ncol(M$oz$B)) }
    if (f$ncat > 0L) out$cuts <- seq_len(f$ncat - 1L)
    out
}

# Covariance matrix of each term on the raw scale.
term_cov <- function(M, theta) lapply(seq_along(M$terms), function(i) {
    t <- M$terms[[i]]; d <- M$data$terms[[i]]
    L <- cov_build_cpp(d$type, d$k, d$extra, theta[M$tstart[i] + seq_len(M$npar[i])], matrix(0, 0L, 0L))$Lambda
    if (t$known) return(matrix(theta[M$tstart[i] + 1L]^2, 1L, 1L, dimnames = list("(Intercept)", "(Intercept)")))
    S <- tcrossprod(t$A %*% L); dimnames(S) <- list(t$names, t$names); S
})

# Variance parameters on a scale where a normal approximation is reasonable:
# log standard deviations, and inverse hyperbolic tangents of correlations.
natural_theta <- function(M, theta) {
    S <- term_cov(M, theta)
    unlist(lapply(seq_along(S), function(i) {
        sd <- sqrt(diag(S[[i]])); lsd <- log(sd)
        type <- M$terms[[i]]$type
        if (type %in% c("homdiag", "homcs", "ar1", "homtoep", "exp", "gau")) lsd <- lsd[1L]
        k <- length(sd)
        z <- if (k > 1L && !type %in% c("diag", "homdiag")) {
            R <- S[[i]] / tcrossprod(sd)
            cr <- if (type %in% c("cs", "homcs", "ar1", "hetar1", "exp", "gau")) R[2L, 1L] else if (type %in% c("toep", "homtoep")) R[-1L, 1L] else R[lower.tri(R)]
            atanh(pmin(pmax(cr, -1 + 1e-12), 1 - 1e-12))
        }
        c(lsd, z)
    }))
}
natural_names <- function(M) unlist(lapply(M$terms, function(t) {
    if (t$known) return(paste0("sd(", t$name, ")"))
    nm <- t$names; k <- t$k
    hom <- t$type %in% c("homdiag", "homcs", "ar1", "homtoep", "exp", "gau")
    s <- if (hom) paste0("sd(", t$name, ")") else paste0("sd(", nm, "|", t$name, ")")
    r <- if (k > 1L && !t$type %in% c("diag", "homdiag")) {
        if (t$type %in% c("cs", "homcs", "ar1", "hetar1", "exp", "gau")) paste0("cor(", t$name, ")")
        else if (t$type %in% c("toep", "homtoep")) paste0("cor(lag ", seq_len(k - 1L), "|", t$name, ")")
        else { ij <- which(lower.tri(diag(k)), arr.ind = TRUE); paste0("cor(", nm[ij[, 2L]], ",", nm[ij[, 1L]], "|", t$name, ")") }
    }
    c(s, r)
}))

num_jacobian <- function(f, x) {
    f0 <- f(x)
    J <- matrix(0, length(f0), length(x))
    for (j in seq_along(x)) { h <- 1e-5 * max(1, abs(x[j])); a <- b <- x; a[j] <- a[j] + h; b[j] <- b[j] - h; J[, j] <- (f(a) - f(b)) / (2 * h) }
    J
}

# Inverse of the Hessian. A direction without curvature (a parameter running off
# to infinity) gets a very large but finite variance, as in glm(), so that the
# standard errors of unaffected coefficients stay correct.
safe_inverse <- function(H) {
    if (!length(H)) return(H)
    d <- sqrt(pmax(abs(diag(H)), 1e-300)); e <- eigen(H / tcrossprod(d), symmetric = TRUE)
    (e$vectors %*% (t(e$vectors) / pmax(e$values, 1e-9))) / tcrossprod(d)
}

make_fit <- function(M, spec, frame, call, formula, REML, nAGQ, r, ptr, control, tries) {
    REML <- REML && ncol(M$ox$B) > 0L
    pp <- split_psi(M, r$psi, REML)
    st <- engine_state_cpp(ptr, r$psi, REML)
    beta_i <- if (REML) st$beta else pp$beta
    p <- length(beta_i); nt <- length(pp$theta); na <- length(pp$aux)
    # joint covariance of the internal parameters (beta, theta, aux)
    H <- r$hessian; penalized <- isTRUE(M$data$soft > 0)
    soft <- if (penalized) engine_soft_value_cpp(ptr, r$psi) else 0
    if (penalized && length(H) && control$hessian) { # curvature of the likelihood alone
        H0 <- likelihood_hessian(ptr, r$psi, nAGQ); g0 <- attr(H0, "gradient")
        # The gradient is not zero here, so the parameterization matters. The paper uses the
        # logarithms of the standard deviations t; d2/d(log t)2 = t^2 (H + g / t).
        k <- p + sd_index(M); H0[cbind(k, k)] <- H0[cbind(k, k)] + g0[k] / r$psi[k]
        if (all(is.finite(H0)) && all(diag(H0) > 0) && min(eigen(H0 / sqrt(tcrossprod(diag(H0))), TRUE, TRUE)$values) > 1e-8) H <- H0
    }
    Vfull <- matrix(NA_real_, p + nt + na, p + nt + na)
    if (length(H) && control$hessian) {
        if (REML) { iv <- p + seq_len(nt + na); Vfull[iv, iv] <- safe_inverse(H) } else Vfull <- safe_inverse(H)
    }
    if (REML || !control$hessian) {
        Vb <- if (REML) st$cov_beta else if (p) engine_joint_cpp(ptr, r$psi) else matrix(0, 0, 0)
        Vfull[seq_len(p), seq_len(p)] <- Vb
        Vfull[seq_len(p), -seq_len(p)] <- 0; Vfull[-seq_len(p), seq_len(p)] <- 0
    }
    ai <- aux_index(M); f <- M$data$family
    # fixed effects
    B <- M$ox$B; xn <- M$xnames
    beta <- stats::setNames(rep(NA_real_, length(xn)), xn); keep <- M$ox$keep
    beta[keep] <- as.numeric(B %*% beta_i)
    Tm <- matrix(0, 0, p + nt + na); tn <- character()
    add <- function(m, cols, nm) { x <- matrix(0, nrow(m), p + nt + na); x[, cols] <- m; Tm <<- rbind(Tm, x); tn <<- c(tn, nm) }
    if (p) add(B, seq_len(p), xn[keep])
    part <- rep("cond", p)
    aux_out <- list()
    if (f$disp) {
        g <- as.numeric(M$od$B %*% pp$aux[ai$disp]); nm <- colnames(M$dp$X)[M$od$keep]
        aux_out$disp <- stats::setNames(g, nm); add(M$od$B, p + nt + ai$disp, nm); part <- c(part, rep("disp", length(g)))
    }
    if (f$shape) { aux_out$shape <- pp$aux[ai$shape]; add(matrix(1), p + nt + ai$shape, if (spec$family$family == "t") "log(df)" else "logit(power - 1)"); part <- c(part, "shape") }
    if (f$zi) {
        g <- as.numeric(M$oz$B %*% pp$aux[ai$zi]); nm <- colnames(M$zi$X)[M$oz$keep]
        aux_out$zi <- stats::setNames(g, nm); add(M$oz$B, p + nt + ai$zi, nm); part <- c(part, rep("zi", length(g)))
    }
    if (f$ncat > 0L) {
        K <- f$ncat - 1L; g <- pp$aux
        J <- matrix(0, K, K); J[, 1L] <- 1; for (k in seq_len(K)[-1L]) J[k:K, k] <- exp(g[k])
        cuts <- as.numeric(st$cuts); shift <- if (p) sum(M$center[keep] * beta[keep]) else 0
        lv <- M$resp$levels; nm <- paste(lv[-(K + 1L)], lv[-1L], sep = "|")
        aux_out$cuts <- stats::setNames(cuts + shift, nm)
        x <- matrix(0, K, p + nt + na); x[, p + nt + seq_len(K)] <- J
        if (p) x[, seq_len(p)] <- rep(as.numeric(M$center[keep] %*% B), each = K)
        Tm <- rbind(Tm, x); tn <- c(tn, nm); part <- c(part, rep("threshold", K))
    }
    lin_V <- function(Tm, V) { bad <- is.na(diag(V)); V[is.na(V)] <- 0; out <- Tm %*% V %*% t(Tm); b <- rowSums(abs(Tm[, bad, drop = FALSE])) > 0; out[b, ] <- NA; out[, b] <- NA; out }
    V <- lin_V(Tm, Vfull); dimnames(V) <- list(tn, tn)
    # covariance matrices of the random effects
    S <- term_cov(M, pp$theta); names(S) <- vapply(M$terms, `[[`, "", "name")
    singular <- vapply(seq_along(S), function(i) is_singular_term(M, i, pp$theta), TRUE)
    nat <- if (nt) natural_theta(M, pp$theta) else numeric()
    Vnat <- if (nt) { it <- p + seq_len(nt); J <- num_jacobian(function(t) natural_theta(M, t), pp$theta); J[!is.finite(J)] <- 0; lin_V(J, Vfull[it, it, drop = FALSE]) } else matrix(0, 0, 0)
    vn <- if (nt) natural_names(M) else character(); names(nat) <- vn; dimnames(Vnat) <- list(vn, vn)
    # random effects on the raw scale, by term
    re <- raw_ranef(M, st)
    inv <- order(M$perm)
    eta <- as.numeric(st$eta)[inv]
    er <- lapply(seq_along(M$data$parts), function(j) as.numeric(st$eta_random[inv, j])); names(er) <- names(M$data$parts)
    npar <- p + nt + na
    ll <- -r$value + soft
    if (spec$prior$beta_prec > 0) ll <- ll + 0.5 * spec$prior$beta_prec * sum(M$data$beta_pen * beta_i^2)
    if (spec$prior$cov_shape > 0) ll <- ll - spec$prior$cov_shape * sum(vapply(st$Lambda, function(L) sum(log(abs(diag(L)))), 0))
    structure(list(call = call, formula = formula, family = spec$family, spec = spec, frame = frame,
        coefficients = beta, aux = aux_out, vcov = V, part = part, Sigma = S, singular = singular,
        varpar = nat, vcov_varpar = Vnat, ranef = re$b, condvar = re$v, linear.predictors = eta, random_parts = er, component = vapply(M$terms, term_part, ""),
        loglik = ll, npar = npar, nobs = length(eta), REML = REML, nAGQ = nAGQ,
        groups = stats::setNames(vapply(M$terms, function(t) length(t$levels), 1L), names(S))[!vapply(M$terms, is_smooth, TRUE)],
        smooth = vapply(M$terms, is_smooth, TRUE),
        types = vapply(M$terms, `[[`, "", "type"), term_names = lapply(M$terms, function(t) if (t$known) "(Intercept)" else t$names),
        fit = list(converged = isTRUE(r$converged), remaining = r$decrement, min_curvature = r$mineig, flat = r$flat, iterations = r$iterations,
                   evaluations = r$evaluations, factorizations = r$factorizations, starts = tries, sparse = r$sparse),
        internal = list(map = Tm, psi = r$psi, beta = beta_i, theta = pp$theta, aux = pp$aux, u = st$u, V = Vfull, B = B, hessian = if (length(H)) r$hessian, rotation = M$rotation),
        xterms = M$fx$terms, xlevels = M$fx$xlev, contrasts = M$fx$contrasts, control = control,
        dropped = setdiff(xn, xn[keep]), na.action = attr(frame, "na.action"),
        cache = list2env(list(ptr = ptr, model = M), parent = emptyenv())), class = "turboglmm") -> out
    out
}

# Positions in theta of parameters that are standard deviations or diagonal
# elements of a Cholesky factor, on their own scale.
sd_index <- function(M) as.integer(unlist(lapply(seq_along(M$data$terms), function(i) {
    t <- M$data$terms[[i]]
    M$tstart[i] + if (t$type == 0L) cumsum(c(1L, rev(seq_len(t$k))[-t$k])) else if (t$type == 1L) seq_len(t$k) else if (t$type %in% c(3L, 6L, 7L)) integer() else 1L
})))

# Hessian of minus the log likelihood without the penalty for separation, with the
# gradient as an attribute.
likelihood_hessian <- function(ptr, psi, nAGQ) {
    old <- engine_soft_cpp(ptr, 0); on.exit(engine_soft_cpp(ptr, old)); gh <- gauss_hermite(nAGQ)
    g <- function(x) if (nAGQ > 1L) attr(engine_agq_value_cpp(ptr, x, gh$node, log(gh$weight), TRUE), "gradient")
                     else engine_eval_cpp(ptr, x, FALSE, TRUE, 1e-14)$gradient
    H <- num_jacobian(g, psi)
    structure((H + t(H)) / 2, gradient = g(psi))
}

is_singular_term <- function(M, i, theta) {
    d <- M$data$terms[[i]]
    L <- cov_build_cpp(d$type, d$k, d$extra, theta[M$tstart[i] + seq_len(M$npar[i])], matrix(0, 0L, 0L))$Lambda
    if (M$terms[[i]]$known) return(abs(theta[M$tstart[i] + 1L]) < 1e-4)
    # small relative to the spread of the linear predictor, or a correlation of one
    s <- svd(L, 0L, 0L)$d
    unit <- if (M$data$family$code %in% c(0L, 9L) && term_part(M$terms[[i]]) == "cond") stats::sd(M$resp$y) + 1e-300 else 1
    min(s) < 1e-4 * max(unit, max(s))
}

raw_ranef <- function(M, st) {
    b <- v <- vector("list", length(M$terms))
    q0 <- 0L; starts <- integer()
    for (f in M$factors) { starts <- c(starts, q0); q0 <- q0 + f$m * f$K }
    for (i in seq_along(M$terms)) {
        t <- M$terms[[i]]; f <- M$tpos[[i]][1L]; col <- M$tpos[[i]][2L]; fc <- M$factors[[f]]
        U <- matrix(st$u[starts[f] + seq_len(fc$m * fc$K)], fc$m, fc$K, byrow = TRUE)
        bi <- U %*% t(st$Lambda[[f]]); idx <- col + seq_len(t$k)
        cv <- st$condvar[[f]]
        if (t$known) {
            bm <- matrix(bi[1L, idx], ncol = 1L, dimnames = list(t$levels, "(Intercept)"))
            vv <- array(diag(matrix(cv[idx, idx, 1L], t$k)), c(1L, 1L, t$k))
        } else {
            bm <- bi[, idx, drop = FALSE] %*% t(t$A); dimnames(bm) <- list(levels(t$f), t$names)
            m <- fc$m; k <- t$k; sub <- cv[idx, idx, , drop = FALSE]
            if (k == 1L) vv <- sub * t$A[1L]^2
            else { AA <- t$A %x% t$A; vv <- array(AA %*% matrix(sub, k * k, m), c(k, k, m)) }
        }
        dimnames(vv) <- list(colnames(bm), colnames(bm), rownames(bm))
        b[[i]] <- bm; v[[i]] <- vv
    }
    names(b) <- names(v) <- vapply(M$terms, `[[`, "", "name")
    list(b = b, v = v)
}

# The compiled model object, rebuilt when the fit came from a saved file.
engine_of <- function(object) {
    e <- object$cache
    alive <- !is.null(e$ptr) && !identical(e$ptr, methods::new("externalptr"))
    if (is.null(e$model)) { e$model <- build_model(object$spec, object$frame); if (!is.null(object$internal$rotation)) e$model <- rotate_terms(e$model, object$internal$rotation) }
    if (!alive) e$ptr <- engine_new_cpp(e$model$data)
    e
}

# Model object for repeated evaluations that need no row-level results.
small_engine <- function(object) {
    if (!exact_gaussian(object)) return(engine_of(object)$ptr)
    engine_new_cpp(engine_of(object)$model$data, TRUE)
}
