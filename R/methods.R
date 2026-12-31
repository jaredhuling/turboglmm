#' @importFrom nlme fixef ranef VarCorr
#' @export
nlme::fixef
#' @export
nlme::ranef
#' @export
nlme::VarCorr

#' Extract results from a fitted model
#'
#' Methods for objects from [turboglmm()].
#'
#' The argument `component` specifies a part of the model: `"cond"` for the conditional mean,
#' `"disp"` for the dispersion model (log scale), `"zi"` for zero inflation
#' (logit scale), `"threshold"` for the thresholds of an ordinal model, and
#' `"all"` for everything.
#'
#' For fits by quadrature, `ranef()` returns the conditional means of the random effects given the data, and `condVar` their
#' conditional covariance matrices, both computed by quadrature. For fits by the Laplace approximation it returns the conditional modes, with
#' covariance matrices from the curvature at the mode, as lme4 and glmmTMB do. The two agree for Gaussian models. For
#' binary data and small counts the conditional distributions are skewed, and the means and modes then differ.
#' Fitted values and residuals use the same predicted random effects.
#'
#' Random effects in the zero-inflation and dispersion models are labeled with the part of the model and the
#' grouping factor, for example `zi~site` and `disp~site`.
#' @param object,x A fitted model.
#' @param component Part of the model.
#' @param condVar If `TRUE`, the conditional covariance matrices of the random effects are attached. For restricted maximum likelihood they include the
#'   uncertainty of the fixed effects, so they are larger than those of lme4.
#' @param sigma,... Further arguments for the generic functions.
#' @return The extracted quantity.
#' @name turboglmm-methods
NULL

#' @rdname turboglmm-methods
#' @export
fixef.turboglmm <- function(object, component = c("cond", "disp", "zi", "shape", "threshold", "all"), ...) {
    component <- match.arg(component)
    all <- list(cond = object$coefficients, disp = object$aux$disp, zi = object$aux$zi, shape = object$aux$shape, threshold = object$aux$cuts)
    if (component == "all") all[!vapply(all, is.null, TRUE)] else all[[component]]
}
#' @rdname turboglmm-methods
#' @export
coef.turboglmm <- function(object, ...) {
    out <- list()
    for (i in which(!object$smooth & object$component == "cond" & !vapply(model_of(object)$model$terms, is_position, TRUE))) {
        b <- object$ranef[[i]]; g <- names(object$ranef)[i]
        if (is.null(out[[g]])) {
            m <- matrix(object$coefficients, nrow(b), length(object$coefficients), byrow = TRUE, dimnames = list(rownames(b), names(object$coefficients)))
            out[[g]] <- as.data.frame(m, optional = TRUE)
        }
        for (v in colnames(b)) out[[g]][[v]] <- (if (is.null(out[[g]][[v]])) 0 else out[[g]][[v]]) + b[, v]
    }
    out
}
#' @rdname turboglmm-methods
#' @export
ranef.turboglmm <- function(object, condVar = TRUE, ...) {
    out <- lapply(seq_along(object$ranef), function(i) {
        d <- as.data.frame(object$ranef[[i]], optional = TRUE)
        if (condVar) attr(d, "postVar") <- unname(object$condvar[[i]])
        d
    })
    names(out) <- names(object$ranef)
    structure(out[!object$smooth], class = "ranef.turboglmm")
}
#' @export
print.ranef.turboglmm <- function(x, ...) { for (g in seq_along(x)) { cat("$", names(x)[g], "\n", sep = ""); d <- x[[g]]; attr(d, "postVar") <- NULL; print(d, ...) }; invisible(x) }
#' @export
as.data.frame.ranef.turboglmm <- function(x, ...) do.call(rbind, lapply(seq_along(x), function(i) {
    d <- as.matrix(x[[i]]); pv <- attr(x[[i]], "postVar")
    data.frame(grpvar = names(x)[i], term = rep(colnames(d), each = nrow(d)), grp = rep(rownames(d), ncol(d)), condval = as.numeric(d),
               condsd = if (is.null(pv)) NA_real_ else as.numeric(sapply(seq_len(ncol(d)), function(j) sqrt(pv[j, j, ]))))
}))
#' @rdname turboglmm-methods
#' @export
VarCorr.turboglmm <- function(x, sigma = 1, ...) {
    Sigma <- x$Sigma; for (i in which(x$smooth)) Sigma[[i]] <- matrix(Sigma[[i]][1L], 1L, 1L, dimnames = list("(smooth)", "(smooth)"))
    for (i in which(x$curve)) { nm <- sub("\\.1$", "", rownames(Sigma[[i]])[1L]); Sigma[[i]] <- matrix(Sigma[[i]][1L], 1L, 1L, dimnames = list(nm, nm)) } # one variance for all of them
    out <- lapply(Sigma, function(S) { s <- sqrt(diag(S)); structure(S * sigma^2, stddev = s * sigma, correlation = S / tcrossprod(ifelse(s > 0, s, 1))) })
    structure(out, sc = if (x$family$family == "gaussian" && length(x$aux$disp)) sigma(x) else NA, types = x$types, class = "VarCorr.turboglmm")
}
#' @export
as.data.frame.VarCorr.turboglmm <- function(x, row.names = NULL, optional = FALSE, ...) {
    r <- lapply(seq_along(x), function(i) {
        S <- x[[i]]; k <- nrow(S); s <- attr(S, "stddev"); nm <- rownames(S); R <- attr(S, "correlation")
        a <- data.frame(grp = names(x)[i], var1 = nm, var2 = NA_character_, vcov = diag(S), sdcor = s)
        if (k > 1L) { ij <- which(lower.tri(R), arr.ind = TRUE); a <- rbind(a, data.frame(grp = names(x)[i], var1 = nm[ij[, 2L]], var2 = nm[ij[, 1L]], vcov = S[ij], sdcor = R[ij])) }
        a
    })
    sc <- attr(x, "sc")
    if (length(sc) == 1L && !is.na(sc)) r <- c(r, list(data.frame(grp = "Residual", var1 = NA_character_, var2 = NA_character_, vcov = sc^2, sdcor = sc)))
    out <- do.call(rbind, r); rownames(out) <- NULL; out
}
#' @export
print.VarCorr.turboglmm <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
    rows <- lapply(seq_along(x), function(i) {
        s <- attr(x[[i]], "stddev"); R <- attr(x[[i]], "correlation"); k <- length(s); show <- min(k, 8L)
        cr <- matrix("", show, max(1L, show - 1L))
        if (k > 1L && !attr(x, "types")[i] %in% c("diag", "homdiag")) for (r in seq_len(show)[-1L]) for (cc in seq_len(r - 1L)) cr[r, cc] <- formatC(R[r, cc], digits = 2L, format = "f")
        d <- data.frame(Groups = c(names(x)[i], rep("", show - 1L)), Name = names(s)[seq_len(show)], Variance = format(s[seq_len(show)]^2, digits = digits), Std.Dev. = format(s[seq_len(show)], digits = digits), stringsAsFactors = FALSE)
        d$Corr <- apply(cr, 1L, function(z) paste(formatC(z, width = 5L), collapse = " "))
        if (show < k) d <- rbind(d, data.frame(Groups = "", Name = sprintf("(%d more)", k - show), Variance = "", Std.Dev. = "", Corr = ""))
        d
    })
    out <- do.call(rbind, rows)
    sc <- attr(x, "sc")
    if (length(sc) == 1L && !is.na(sc)) out <- rbind(out, data.frame(Groups = "Residual", Name = "", Variance = format(sc^2, digits = digits), Std.Dev. = format(sc, digits = digits), Corr = ""))
    if (!any(nzchar(trimws(out$Corr)))) out$Corr <- NULL
    print(out, row.names = FALSE, right = FALSE)
    invisible(x)
}
#' @rdname turboglmm-methods
#' @export
vcov.turboglmm <- function(object, component = c("cond", "disp", "zi", "threshold", "all"), ...) {
    component <- match.arg(component)
    if (component == "all") {
        V <- object$vcov
        pre <- ifelse(object$part == "cond", "", paste0(object$part, "~"))
        dimnames(V) <- rep(list(paste0(pre, rownames(V))), 2L); return(V)
    }
    i <- object$part == component; object$vcov[i, i, drop = FALSE]
}
#' @rdname turboglmm-methods
#' @export
logLik.turboglmm <- function(object, ...) structure(object$loglik, df = object$npar, nobs = if (is_cox(object)) object$cox$events else object$nused, class = "logLik")
#' @export
nobs.turboglmm <- function(object, ...) object$nused
#' @export
deviance.turboglmm <- function(object, ...) -2 * object$loglik
#' @export
df.residual.turboglmm <- function(object, ...) (if (is_cox(object)) object$cox$events else object$nused) - object$npar
#' @export
family.turboglmm <- function(object, ...) object$family
#' @export
formula.turboglmm <- function(x, fixed.only = FALSE, ...) if (fixed.only) x$spec$fixed else x$formula
#' @export
terms.turboglmm <- function(x, ...) stats::terms(x$spec$fixed)
#' @export
model.frame.turboglmm <- function(formula, ...) formula$frame
#' @export
model.matrix.turboglmm <- function(object, ...) { X <- model_of(object)$model$fx$X; if (is_cox(object)) X[, colnames(X) != "(Intercept)", drop = FALSE] else X }
#' @export
weights.turboglmm <- function(object, ...) { w <- stats::model.weights(object$frame); if (is.null(w)) rep(1, object$nobs) else w }
#' @rdname turboglmm-methods
#' @export
sigma.turboglmm <- function(object, ...) {
    if (is_cox(object)) return(NA_real_)
    k <- known_phi(object); if (length(k)) return(if (length(object$aux$disp) || any(object$component == "disp") || length(k) > 1L) NA_real_ else k)
    if (!length(object$aux$disp)) return(1) # also with known residual variances
    if (length(object$aux$disp) > 1L || any(object$component == "disp")) return(NA_real_)
    phi <- exp(object$aux$disp[[1L]])
    if (object$family$family %in% c("gaussian", "t", "Gamma", "inverse.gaussian", "lognormal")) sqrt(phi) else phi
}

# Different values of the known part of the dispersion, for families whose dispersion is not divided by the weights.
known_phi <- function(object) if ("offset" %in% all.names(object$spec$dispformula) && !object$family$family %in% weighted_families) unique(exp(attr(engine_of(object)$model$dp$X, "known")))

# Row-level quantities at the fitted values.
row_info <- function(object) {
    M <- engine_of(object)$model; n <- object$nobs; r <- M$resp
    ld <- if (is.null(object$aux$disp)) rep(0, n) else log_dispersion(M$dp$X, object$aux$disp)
    lz <- if (is.null(object$aux$zi)) NULL else as.numeric(M$zi$X[, names(object$aux$zi), drop = FALSE] %*% object$aux$zi)
    e <- object$random_parts; phi <- exp(if (is.null(e$disp)) ld else ld + e$disp)
    list(y = r$y, size = r$size, wt = r$wt, phi = phi, pzi = if (!is.null(lz)) stats::plogis(if (is.null(e$zi)) lz else lz + e$zi), shape = shape_value(object), fixed_disp = ld, fixed_zi = lz)
}
shape_value <- function(object) switch(object$family$family, t = exp(object$aux$shape), tweedie = 1 + 0.99 * stats::plogis(object$aux$shape), ordbeta = object$aux$cuts, NA_real_)

category_probs <- function(object, eta) {
    cuts <- object$aux$cuts; F <- object$family$linkinv
    P <- cbind(matrix(F(outer(-eta, cuts, "+")), nrow = length(eta)), 1)
    out <- P - cbind(0, P[, -ncol(P), drop = FALSE])
    colnames(out) <- engine_of(object)$model$resp$levels; out
}

#' @rdname turboglmm-methods
#' @export
fitted.turboglmm <- function(object, ...) {
    out <- if (object$family$family == "cumulative") category_probs(object, object$linear.predictors)
    else {
        i <- row_info(object)
        mu <- response_mean(object$family$family, object$family$linkinv(object$linear.predictors), i$phi, i$shape)
        if (is.null(i$pzi)) mu else mu * (1 - i$pzi)
    }
    if (is.matrix(out)) rownames(out) <- rownames(object$frame) else names(out) <- rownames(object$frame)
    stats::napredict(object$na.action, out)
}

#' Residuals of a mixed model
#'
#' Computes residuals conditional on the predicted random effects. Quantile residuals are often the most
#' useful for assessing the assumed distribution, because they are approximately standard normal for each
#' family when the model is correct. They are computed by evaluating the fitted distribution function at
#' the response and transforming the result to the standard normal scale, with randomization for
#' discrete responses.
#' @param object A fitted model.
#' @param type Type of residual. `"normalized"` residuals are available for models with the argument `correlation`. They are
#'   divided by the standard deviation and transformed so that they are uncorrelated when the model is correct.
#' @param ... Not used.
#' @return A numeric vector.
#' @export
residuals.turboglmm <- function(object, type = c("pearson", "response", "quantile", "normalized"), ...) {
    type <- match.arg(type)
    if (type == "normalized") {
        if (is.null(object$spec$correlation)) stop("type = \"normalized\" is for models with the argument 'correlation'; use \"pearson\"", call. = FALSE)
        e <- engine_of(object); r <- engine_state_cpp(e$ptr, object$internal$psi, object$REML)$whitened[order(e$model$perm)]
        return(stats::naresid(object$na.action, stats::setNames(r, rownames(object$frame))))
    }
    name <- object$family$family
    if (name == "cumulative" && type != "quantile") stop("only type = \"quantile\" is available for ordinal models", call. = FALSE)
    i <- row_info(object)
    if (type == "quantile") r <- quantile_residuals(object, i)
    else {
        mu0 <- object$family$linkinv(object$linear.predictors)
        y <- if (is_binomial(name)) i$y / i$size else i$y
        m <- response_mean(name, mu0, i$phi, i$shape); mean <- if (is.null(i$pzi)) m else m * (1 - i$pzi)
        r <- y - mean
        if (type == "pearson") {
            v <- response_var(name, mu0, i$phi, i$shape, i$wt, i$size)
            if (!is.null(i$pzi)) v <- (1 - i$pzi) * (v + i$pzi * m^2)
            r <- r / sqrt(v)
            if (is_binomial(name)) r[i$size == 0] <- 0
        }
    }
    stats::naresid(object$na.action, stats::setNames(r, rownames(object$frame)))
}

quantile_residuals <- function(object, i) {
    name <- object$family$family; y <- i$y; n <- length(y); phi <- i$phi
    if ((is_count(name) || is_binomial(name)) && !is_whole(i)) stop("quantile residuals are not available, because the response is not a whole number in some rows; use type = \"pearson\"", call. = FALSE)
    i$wt[i$wt == 0] <- 1 # relative to an observation with weight one
    if (name == "cumulative") {
        P <- category_probs(object, object$linear.predictors); C <- t(apply(P, 1L, cumsum))
        hi <- C[cbind(seq_len(n), y)]; lo <- hi - P[cbind(seq_len(n), y)]
    } else {
        mu <- object$family$linkinv(object$linear.predictors)
        cdf <- function(q) family_cdf(name, q, mu, phi, i$wt, i$size, i$shape)
        discrete <- is_count(name) || is_binomial(name)
        hi <- cdf(y); lo <- if (discrete) cdf(y - 1) else if (name == "tweedie") ifelse(y == 0, 0, hi) else if (name == "ordbeta") ifelse(y == 0, 0, ifelse(y == 1, 1 - bound_probs(mu, i$shape)$one, hi)) else hi
        if (is_truncated(name)) { p0 <- zero_prob(name, mu, phi); hi <- pmax(0, (hi - p0) / (1 - p0)); lo <- pmax(0, (lo - p0) / (1 - p0)) }
        if (!is.null(i$pzi)) { lo <- ifelse(y == 0, 0, i$pzi + (1 - i$pzi) * lo); hi <- ifelse(y == 0, i$pzi + (1 - i$pzi) * hi, i$pzi + (1 - i$pzi) * hi) }
    }
    stats::qnorm(pmin(pmax(lo + stats::runif(n) * (hi - lo), 1e-15), 1 - 1e-15))
}

#' Predictions from a mixed model
#'
#' @param object A fitted model.
#' @param newdata Data frame; the default is the data used in the fit.
#' @param type `"response"` for the mean of the response (including zero inflation) or, for
#'   ordinal models, category probabilities; `"link"` for the linear predictor;
#'   `"conditional"` for the mean without zero inflation; `"zprob"` for the
#'   zero-inflation probability; `"disp"` for the dispersion parameter. For Cox models, the types are `"link"` (the default), `"survival"`, and `"events"`; see the section on Cox models.
#' @param re.form `NULL` to include all random effects, `NA` or `~ 0` for none.
#' @param se.fit If `TRUE`, standard errors are also returned, for the types `"link"`, `"response"`, and `"conditional"`. They are computed by
#'   the delta method and account for the uncertainty of the fixed effects and, when random effects are included, of the random
#'   effects and the variance parameters. For REML fits they are conditional on the variance parameters.
#' @param allow.new.levels If `TRUE`, the random effects of levels that were not in the data are set to zero, and
#'   their variance is included in the standard errors. If `FALSE`, new levels result in an error.
#' @param marginal If `TRUE`, the mean of the response is averaged over the distribution of the random
#'   effects, which yields the expected response for a randomly selected new group with the given covariates.
#'   In contrast, `re.form = NA` yields the mean for a group whose random effects are zero. The two are
#'   equal for the identity link and differ for nonlinear links. Standard errors include the uncertainty of the variance parameters.
#' @param interval `"confidence"` for limits of the mean, or `"prediction"` for limits of a new observation, as in [stats::predict.lm()].
#' @param level Level of the intervals.
#' @param weights For prediction intervals, the prior weights of the new observations, as in [turboglmm()]. For a binomial response these are the
#'   numbers of trials. The default is 1 for `newdata` and otherwise the weights used in the fit.
#' @param times For Cox models, the times at which to compute survival probabilities or numbers of events.
#' @param ... Not used.
#' @return A vector or matrix, or a list with components `fit` and `se.fit`. With `interval`, `fit` is a matrix with the columns `fit`, `lwr`, and `upr`. For Cox models and
#'   several `times`, there is one column for each time, and with `interval`, `fit` is a data frame with one row for each row of the data and time.
#' @section Cox models:
#' The type `"link"` is the logarithm of the hazard ratio relative to a person whose covariates and random effects are zero. The covariates are not centered, in contrast to `predict()` for
#' `survival::coxph()` models. The type `"survival"` is the probability that no event occurs up to each of the `times`, for a person whose covariates remain at the values in the row. The type `"events"` is
#' the expected number of recurrent events up to each time, and it requires that some persons in the data have several events.
#'
#' By default, the predictions refer to a person in one of the observed groups. With `marginal = TRUE`, they are averaged over the random effects and refer to a person in a new group. The survival
#' probability of a person whose random effects are zero, `re.form = NA`, is usually not equal to this average.
#'
#' The standard errors include the uncertainty of the baseline hazard, of the coefficients and variances, and of the predicted random effects. Without random effects, they
#' equal those of `survival::survfit()`. Predictions for times after the longest follow-up are missing, because the data contain no information about them.
#' @section Prediction intervals:
#' A prediction interval contains a future observation with probability `level`. By default the observation belongs to a group in the data, whose random effects are predicted.
#' With `marginal = TRUE` it belongs to a new group, and the interval also contains the variation between groups. In a meta-analysis, for example, this is the
#' interval for the estimate of a new study. Levels that were not in the data can also be combined with observed levels of other grouping factors, with `allow.new.levels = TRUE`.
#'
#' For Gaussian models with the identity link, the interval is the prediction plus or minus a quantile of the t distribution times the square root of the sum of the squared standard error, the
#' residual variance, and, for new groups, the variance of the random effects. The degrees of freedom are obtained from the estimated precision of this sum, as in Satterthwaite's method. Without random effects the
#' result is that of [stats::predict.lm()].
#'
#' For other models, the limits are quantiles of the distribution of the response, averaged over the uncertainty of the linear predictor, which is taken as normal. The uncertainty of
#' the dispersion and the variances is not included, so that the coverage can be below the nominal level when there are few groups. For counts and proportions, the limits
#' are possible values of the response, and the coverage is usually above the nominal level because the distribution is discrete.
#'
#' Prediction intervals are not available for ordinal responses, for binary responses with one trial, and for models with random effects in `ziformula` or `dispformula`.
#' @examples
#' set.seed(1)
#' d <- data.frame(school = gl(20, 10), x = rnorm(200))
#' d$score <- 50 + 3 * d$x + rnorm(20, 0, 4)[d$school] + rnorm(200, 0, 6)
#' fit <- turboglmm(score ~ x + (1 | school), data = d)
#' new <- data.frame(school = c("1", "2"), x = 0)
#' predict(fit, new, interval = "confidence")                  # mean of each school
#' predict(fit, new, interval = "prediction")                  # one more student in each school
#' predict(fit, new, interval = "prediction", marginal = TRUE) # a student in a new school
#' @export
predict.turboglmm <- function(object, newdata = NULL, type = c("response", "link", "conditional", "zprob", "disp", "survival", "events"),
                             re.form = NULL, se.fit = FALSE, allow.new.levels = FALSE, marginal = FALSE, interval = c("none", "confidence", "prediction"), level = 0.95, weights = NULL, times = NULL, ...) {
    default <- missing(type); type <- match.arg(type); name <- object$family$family; extra <- setdiff(names(list(...)), "design")
    design <- isTRUE(list(...)$design)
    if (!is_cox(object) && (!is.null(times) || type %in% c("survival", "events"))) stop("'times' and the types \"survival\" and \"events\" are for Cox models", call. = FALSE)
    interval <- match.arg(interval); future <- interval == "prediction"; want_se <- se.fit; if (is_cox(object)) { if (!design && !is.null(weights)) stop("'weights' is not available for predictions from Cox models", call. = FALSE) } else if (interval != "none") { check_interval(object, interval, type, level); se.fit <- TRUE }
    if (!is.null(weights) && !future) stop("'weights' is used only with interval = \"prediction\"", call. = FALSE)
    if (length(extra)) warning("arguments that predict() does not have were ignored: ", paste(extra, collapse = ", "), call. = FALSE)
    if (isTRUE(marginal)) {
        if (!is.null(re.form) && !identical(re.form, NA)) stop("with marginal = TRUE the random effects are averaged over; leave out 're.form'", call. = FALSE)
        if (!type %in% c("response", "conditional") && !is_cox(object)) stop("marginal predictions are available for type \"response\" and \"conditional\"", call. = FALSE)
        re.form <- NA
    }
    use_re <- is.null(re.form)
    if (!use_re && !(length(re.form) == 1L && is.na(re.form)) && !identical(deparse1(re.form), "~0"))
        stop("'re.form' must be NULL (all random effects) or NA (none)", call. = FALSE)
    if (is_cox(object) && !design) return(predict_cox(object, newdata, if (default) "link" else type, times, re.form, se.fit, allow.new.levels, isTRUE(marginal), interval, level))
    e <- if (is_cox(object)) model_of(object) else engine_of(object); M <- e$model; offd <- 0 # known part of the dispersion
    if (future && !use_re && !marginal && any(object$component == "cond" & !object$smooth))
        stop("a prediction interval includes the variation between groups. Use marginal = TRUE for an observation from a new group, or the default 're.form' for the groups in the data", call. = FALSE)
    if (future && !marginal && !is.null(object$spec$correlation)) stop("with correlated residuals, prediction intervals are available only for an observation from a new group, with marginal = TRUE", call. = FALSE)
    if (is.null(newdata)) {
        if (future) warning("the prediction intervals refer to future responses, not to those used in the fit", call. = FALSE)
        if (!is.null(M$dp$offset)) offd <- as.numeric(M$dp$offset)
        X <- M$fx$X; off <- M$offset; Xd <- M$dp$X; Xz <- if (!is.null(M$zi)) M$zi$X
        Z <- lapply(M$terms, function(t) if (t$known) matrix(1, object$nobs, 1L) else if (marginal && has_members(t)) scaled_design(t$Z, t$W) else t$Z)
        lev <- lapply(M$terms, function(t) if (!use_re && !is_smooth(t)) rep(0L, object$nobs) else term_index(t))
    } else {
        newdata <- as.data.frame(newdata)
        # model.frame() also looks in the formula environment. A training vector
        # found there can silently replace a missing predictor, even in a new order.
        fixed <- if (is.null(M$fx$own_terms)) M$fx$terms else M$fx$own_terms
        expr <- c(list(fixed, M$dp$terms, M$zi$terms), object$spec$smooths)
        if (use_re || marginal) expr <- c(expr, lapply(object$spec$bars, `[[`, "lhs"))
        required <- intersect(unlist(lapply(expr, all.vars)), names(object$frame))
        miss <- setdiff(required, names(newdata))
        if (length(miss)) stop("predictor not in 'newdata': ", paste(miss, collapse = ", "), call. = FALSE)
        fx <- new_fixed_design(M$fx, newdata); X <- fx$X
        sm <- lapply(M$smooths, smooth_design, newdata)
        for (i in seq_along(sm)) if (length(k <- M$smooths[[i]]$fixed)) { colnames(sm[[i]]$Xf) <- k; X <- cbind(X, sm[[i]]$Xf) }
        off <- rep(0, nrow(X)); o <- fx$offset; if (!is.null(o)) off <- off + o
        if (!is.null(object$call$offset)) {
            missing_offset <- setdiff(object$spec$offset_vars, names(newdata))
            if (length(missing_offset)) stop("offset variable not in 'newdata': ", paste(missing_offset, collapse = ", "), call. = FALSE)
            o <- eval(object$call$offset, newdata, environment(object$formula))
            if (!length(o) %in% c(1L, nrow(X))) stop("the offset must supply one value per row of 'newdata'", call. = FALSE)
            off <- off + as.numeric(o)
        }
        d2 <- function(m) { f <- stats::model.frame(m$terms, newdata, xlev = m$xlev, na.action = stats::na.pass); if (length(all.vars(m$terms))) stats::model.matrix(m$terms, f, contrasts.arg = m$contrasts) else matrix(1, nrow(newdata), ncol(m$X), dimnames = list(NULL, colnames(m$X))) }
        dn <- if (!is.null(object$aux$disp)) new_dispersion(M$dp, newdata, future || type == "disp" || is_truncated(object$family$family)); Xd <- dn$X; if (!is.null(dn$offset)) offd <- dn$offset; Xz <- if (!is.null(M$zi)) d2(M$zi)
        Z <- lapply(M$terms, function(t) if (is_smooth(t)) sm[[t$smooth[1L]]]$rand[[t$smooth[2L]]] else if (is_position(t)) matrix(1, nrow(newdata), 1L) else if (!use_re && !marginal) matrix(0, nrow(newdata), t$k)
                    else if (t$known) matrix(1, nrow(newdata), 1L) else if (marginal && has_members(t)) scaled_design(term_matrix(t, newdata, t$tt, t$xlev)$Z, new_membership(t, newdata)) else term_matrix(t, newdata, t$tt, t$xlev)$Z)
        {
            lev <- lapply(M$terms, function(t) {
                if (is_smooth(t)) return(rep(1L, nrow(newdata)))
                if (!use_re) return(rep(0L, nrow(newdata))) # 0: leave the term out
                if (is_position(t)) return(position_lookup(t, newdata, allow.new.levels))
                if (has_members(t)) return(match_members(t, newdata, allow.new.levels))
                i <- match(new_groups(t, newdata), t$levels)
                if (anyNA(i) && !allow.new.levels) stop(sprintf("'newdata' has levels of '%s' that were not in the data; use allow.new.levels = TRUE", t$name), call. = FALSE)
                i
            })
        }
    }
    nr <- nrow(X)
    if (design) return(list(X = X, off = off, Z = Z, Xd = Xd, Xz = Xz, lev = lev)) # for average_effects()
    if (marginal) { # smooth terms are part of the mean and are not averaged over
        for (i in which(object$smooth)) off <- off + as.numeric(Z[[i]] %*% object$ranef[[i]][1L, ])
        if (se.fit && any(object$smooth)) stop("standard errors of marginal predictions are not available with smooth terms", call. = FALSE)
        rn <- if (is.null(newdata)) rownames(object$frame) else rownames(newdata)
        out <- marginal_mean(object, X, off, Z, Xd, Xz, type, se.fit, rn, is.null(newdata) && interval == "none"); if (interval == "none") return(out)
        lim <- if (future) prediction_limits(object, X, off, Z, NULL, Xd, Xz, offd, weights, level, is.null(newdata))
               else mean_limits(name, out$fit, out$se.fit, stats::qt((1 + level) / 2, if (exact_gaussian(object)) coef_df(object, X[, names(object$coefficients)[!is.na(object$coefficients)], drop = FALSE]) else effect_df(object, NULL)))
        return(interval_output(object, out$fit, lim, if (want_se) out$se.fit, rn, is.null(newdata)))
    }
    re <- list(cond = numeric(nr), disp = numeric(nr), zi = numeric(nr)) # random part of each predictor
    for (i in seq_along(M$terms)) if (use_re || is_smooth(M$terms[[i]])) {
        k <- term_part(M$terms[[i]]); if (is_members(lev[[i]])) { re[[k]] <- re[[k]] + random_rows(Z[[i]], object$ranef[[i]], lev[[i]]); next }
        b <- object$ranef[[i]][lev[[i]], , drop = FALSE]; b[is.na(b)] <- 0
        if (is_position(M$terms[[i]]) && anyNA(lev[[i]])) b[] <- position_mean(M, i, object$internal$theta, object$internal$u, lev[[i]], attr(lev[[i]], "where"))
        re[[k]] <- re[[k]] + rowSums(Z[[i]] * b)
    }
    phi <- if (is.null(object$aux$disp)) rep(1, nr) else exp(re$disp + log_dispersion(Xd, object$aux$disp))
    if (type == "disp") return(if (is.null(newdata)) stats::napredict(object$na.action, phi * exp(offd)) else phi * exp(offd))
    pz <- if (is.null(object$aux$zi)) rep(0, nr) else stats::plogis(re$zi + as.numeric(Xz[, names(object$aux$zi), drop = FALSE] %*% object$aux$zi))
    if (type == "zprob") return(if (is.null(newdata)) stats::napredict(object$na.action, pz) else pz)
    bn <- names(object$coefficients)[!is.na(object$coefficients)]
    eta <- off + as.numeric(X[, bn, drop = FALSE] %*% object$coefficients[bn]) + re$cond
    linkinv <- object$family$linkinv
    to_mean <- function(eta) switch(type, link = eta, { m <- response_mean(name, linkinv(eta), phi, object$aux$cuts); if (type == "response") m * (1 - pz) else m })
    fit <- if (name == "cumulative" && type != "link") category_probs(object, eta) else to_mean(eta)
    if (is.null(newdata)) { rn <- rownames(object$frame) } else rn <- rownames(newdata)
    if (is.matrix(fit)) rownames(fit) <- rn else names(fit) <- rn
    if (!se.fit) return(if (is.null(newdata)) stats::napredict(object$na.action, fit) else fit)
    if (name == "cumulative" && type != "link") stop("standard errors are not available for category probabilities", call. = FALSE)
    V <- object$vcov[object$part == "cond", object$part == "cond", drop = FALSE]
    Xb <- X[, bn, drop = FALSE]
    if (length(M$terms) && (use_re || any(object$smooth))) {
        for (i in which(object$component != "cond")) lev[[i]] <- rep(0L, nr)
        nv <- newrow_variance(object, Xb, Z, lev)
        v <- nv
    } else v <- row_quad(Xb, V)
    se <- sqrt(pmax(v, 0))
    if (interval != "none") {
        if (future) lim <- prediction_limits(object, X, off, Z, lev, Xd, Xz, offd, weights, level, is.null(newdata), eta, se)
        else { some <- use_re && length(M$terms) || any(object$smooth)
            df <- if (!some) coef_df(object, Xb) else if (exact_gaussian(object) && is.null(object$robust)) variance_df(object, function(o) newrow_variance(o, Xb, Z, lev, theta = FALSE, known = TRUE)) else Inf
            q <- stats::qt((1 + level) / 2, df) * se; a <- to_mean(eta - q); b <- to_mean(eta + q); lim <- list(pmin(a, b), pmax(a, b)) }
    }
    if (type != "link") { h <- 1e-5 * pmax(se, 1e-6); se <- se * abs(to_mean(eta + h) - to_mean(eta - h)) / (2 * h) }
    names(se) <- rn
    if (interval != "none") return(interval_output(object, fit, lim, if (want_se) se, rn, is.null(newdata)))
    prediction_output(object, fit, se, is.null(newdata))
}

prediction_output <- function(object, fit, se, in_sample) {
    if (in_sample) {
        fit <- stats::napredict(object$na.action, fit)
        if (!is.null(se)) se <- stats::napredict(object$na.action, se)
    }
    if (is.null(se)) fit else list(fit = fit, se.fit = se)
}

# Mean of the response averaged over the random effects. The random part of the
# linear predictor of row i is normal with variance z_i' Sigma z_i summed over the terms, so
# this is a one-dimensional integral for each row.
marginal_mean <- function(object, X, off, Z, Xd, Xz, type, se.fit, rn, in_sample) {
    f <- marginal_function(object, X, off, Z, Xd, Xz, type); ordinal <- !is.null(f$categories); fit <- f$mean(f$par)
    if (object$family$link %in% c("inverse", "1/mu^2", "sqrt") && any(!is.finite(fit))) stop("the mean of the response over the random effects does not exist for this link", call. = FALSE)
    if (ordinal) dimnames(fit) <- list(rn, f$categories) else names(fit) <- rn
    if (!se.fit) return(if (in_sample) stats::napredict(object$na.action, fit) else fit)
    if (ordinal) stop("standard errors are not available for category probabilities", call. = FALSE)
    # the derivatives for the fixed effects are those for the linear predictor times the design
    a <- which(f$cond); b <- which(!f$cond); d <- f$slope(f$par); v <- d^2 * row_quad(f$X, f$V[a, a, drop = FALSE])
    if (length(b)) { J <- num_jacobian(function(x) f$mean(replace(f$par, b, x)), f$par[b]); v <- v + 2 * d * rowSums(as.matrix(f$X %*% f$V[a, b, drop = FALSE]) * J) + rowSums((J %*% f$V[b, b, drop = FALSE]) * J) }
    prediction_output(object, fit, stats::setNames(sqrt(pmax(v, 0)), rn), in_sample)
}
# The mean of the response as a function of the reported parameters and theta, their values `par`,
# and their covariance matrix V. With average = FALSE the random effects are set to zero.
marginal_function <- function(object, X, off, Z, Xd, Xz, type, average = TRUE) {
    M <- engine_of(object)$model; name <- object$family$family; it <- object$internal; n <- nrow(X); inv <- object$family$linkinv; ordinal <- name == "cumulative"
    ok <- names(object$coefficients)[!is.na(object$coefficients)]; Xb <- X[, ok, drop = FALSE]
    if (average && any(object$component == "disp") && is_truncated(name)) stop("marginal predictions are not available for this family when the dispersion model has random effects", call. = FALSE)
    gh <- gauss_hermite(61L); use <- gh$weight > 1e-25; x <- gh$node[use]; w <- gh$weight[use]; if (!average) { x <- 0; w <- 1 }
    p <- length(it$beta); nt <- length(it$theta); na <- length(it$aux)
    est <- c(object$coefficients[ok], object$aux$disp, object$aux$shape, object$aux$zi, object$aux$cuts); part <- object$part
    f <- function(est, theta, shift = 0) {
        eta <- off + shift + as.numeric(Xb %*% est[part == "cond"])
        v <- vz <- numeric(n)
        if (average && length(M$terms)) { S <- term_cov(M, theta); for (i in which(!object$smooth)) { a <- rowSums((Z[[i]] %*% S[[i]]) * Z[[i]]); if (object$component[i] == "cond") v <- v + a else if (object$component[i] == "zi") vz <- vz + a } }
        s <- sqrt(pmax(v, 0)); sz <- sqrt(pmax(vz, 0))
        phi <- if (is.null(Xd)) rep(1, n) else exp(log_dispersion(Xd, stats::setNames(est[part == "disp"], names(object$aux$disp))))
        if (ordinal) {
            cuts <- est[part == "threshold"]; F <- vapply(cuts, function(k) { a <- 0; for (g in seq_along(x)) a <- a + w[g] * inv(k - eta - s * x[g]); a }, numeric(n))
            P <- cbind(matrix(F, n), 1); P <- P - cbind(0, P[, -ncol(P), drop = FALSE]); return(P)
        }
        k <- stats::setNames(est[part == "threshold"], names(object$aux$cuts)) # of ordered beta
        m <- 0; for (g in seq_along(x)) m <- m + w[g] * response_mean(name, inv(eta + s * x[g]), phi, k)
        if (type == "response" && any(part == "zi")) { # the random effects of the two predictors are independent
            lz <- as.numeric(Xz[, names(object$aux$zi), drop = FALSE] %*% est[part == "zi"]); a <- 0; for (g in seq_along(x)) a <- a + w[g] * stats::plogis(-lz - sz * x[g]); m <- m * a }
        m
    }
    k <- p + seq_len(nt); T <- rbind(it$map, diag(p + nt + na)[k, , drop = FALSE]); V <- it$V; V[is.na(V)] <- 0
    V <- sandwich(if (is_sparse(it$map)) column_storage(T) else T, V); a <- seq_along(est)
    z <- length(est) + seq_len(nt)
    if (!is.null(object$robust)) { V[a, a] <- object$vcov; if (!is.null(object$robust$theta)) { V[z, z] <- object$robust$theta; V[a, z] <- object$robust$cross; V[z, a] <- t(object$robust$cross) } }
    h <- 1e-4 # `cond`: positions of the fixed effects; `slope`: derivative of the mean in each row with respect to the linear predictor
    list(mean = function(v) f(v[a], v[z]), slope = function(v) (f(v[a], v[z], h) - f(v[a], v[z], -h)) / (2 * h), X = Xb, cond = c(part == "cond", rep(FALSE, nt)), par = c(est, it$theta), V = V, categories = if (ordinal) M$resp$levels)
}

# Variance of x'(beta_hat - beta) + z'(b_hat - b). With t the row of Z Lambda and
# H the information matrix of the random effects, this is t'H^{-1}t + d'V d, where
# V is the covariance matrix of all estimated parameters (beta, theta, auxiliary)
# and d the derivative of the predictor with respect to them, including the change
# of the predicted random effects: x - K't for beta, numerical derivatives for the
# others. The prior variance is added for new levels.
# A level of 0 leaves the term out. With theta = FALSE the variance parameters are taken as known.
# With known = TRUE, the covariance matrix of the fixed effects is also conditional on the variance
# parameters, and the curvature at the mode is used after quadrature.
newrow_variance <- function(object, Xb, Z, lev, theta = TRUE, known = FALSE) {
    if (is_sparse(Xb) && !few_nonzero(object)) { # the derivatives below are dense, so many rows are processed in blocks
        n <- nrow(Xb); step <- max(1L, as.integer(2e7 / ncol(Xb))); i <- seq(1L, n, by = step)
        if (length(i) > 1L) return(unlist(lapply(i, function(a) { k <- a:min(n, a + step - 1L); newrow_variance(object, Xb[k, , drop = FALSE], lapply(Z, function(z) z[k, , drop = FALSE]), lapply(lev, `[`, k), theta, known) })))
        Xb <- as.matrix(Xb)
    }
    e <- engine_of(object); M <- e$model; it <- object$internal; n <- nrow(Xb); p <- length(it$beta)
    engine_set_state_cpp(e$ptr, it$u, it$beta)
    V0 <- engine_joint_cpp(e$ptr, c(it$beta, it$theta, it$aux))
    Zs <- lapply(seq_along(M$factors), function(f) matrix(0, n, ncol(M$data$factors[[f]]$Z))); ls <- rep(list(rep(-1L, n)), length(M$factors)); extra <- numeric(n); slots <- vector("list", length(M$factors))
    for (i in seq_along(M$terms)) {
        if (term_part(M$terms[[i]]) != "cond") next # these do not enter the predictor of the mean
        t <- M$terms[[i]]; f <- M$tpos[[i]][1L]; cols <- M$zpos[i] + seq_len(t$k)
        if (is_members(l <- lev[[i]])) { l <- unclass(l); Zs[[f]][, cols] <- Z[[i]] %*% t$A; slots[[f]] <- membership_slots(l$W); extra <- extra + l$new * rowSums((Z[[i]] %*% object$Sigma[[i]]) * Z[[i]]); next }
        new <- is.na(lev[[i]])
        if (is_position(t)) {
            if (all(lev[[i]] %in% 0L)) next
            r <- position_rows(M, i, it$theta, lev[[i]], attr(lev[[i]], "where")); Zs[[f]][, cols] <- r$t; extra <- extra + r$extra; ls[[f]] <- ifelse(is.na(r$level), -1L, r$level - 1L)
        } else if (t$known) { ok <- which(!new & lev[[i]] > 0L); Zs[[f]][cbind(ok, M$zpos[i] + lev[[i]][ok])] <- 1; ls[[f]] <- rep(0L, n); extra[new] <- extra[new] + object$Sigma[[i]][1L] }
        else {
            Zs[[f]][, cols] <- Z[[i]] %*% t$A
            # terms with the same grouping variable share levels
            ls[[f]] <- ifelse(new, -1L, ifelse(lev[[i]] > 0L, lev[[i]] - 1L, ls[[f]])) # 0 leaves out this term only
            if (any(out0 <- !new & lev[[i]] == 0L)) Zs[[f]][out0, cols] <- 0
            if (any(new)) extra[new] <- extra[new] + rowSums((Z[[i]][new, , drop = FALSE] %*% object$Sigma[[i]]) * Z[[i]][new, , drop = FALSE])
        }
    }
    # a row with several levels of a factor has one element of Zs and ls for each of them
    own <- rep(seq_along(slots), vapply(slots, function(s) if (is.null(s)) 1L else ncol(s$lev), 1L))
    if (any(!vapply(slots, is.null, TRUE))) {
        ls <- do.call(c, lapply(seq_along(slots), function(f) if (is.null(s <- slots[[f]])) ls[f] else lapply(seq_len(ncol(s$lev)), function(k) ifelse(s$member[, k] == 0, -1L, s$lev[, k]))))
        Zs <- do.call(c, lapply(seq_along(slots), function(f) if (is.null(s <- slots[[f]])) Zs[f] else lapply(seq_len(ncol(s$lev)), function(k) Zs[[f]] * s$member[, k])))
    }
    own <- own - 1L
    few <- p > 0L && few_nonzero(object); slopes <- matrix(0, 0L, 0L)
    quad <- object$nAGQ > 1L && !known # conditional covariances and the derivatives of the conditional means by quadrature
    r <- if (quad) {
        cv <- moments(e$ptr, c(it$beta, it$theta, it$aux), M, object$nAGQ)$condvar[[1L]]; z <- Zs[[1L]]; l <- ls[[1L]]; k <- which(l >= 0L); q <- numeric(n)
        for (a in seq_len(ncol(z))) for (b in seq_len(ncol(z))) q[k] <- q[k] + z[k, a] * z[k, b] * cv[a, b, l[k] + 1L]
        if (few) { gh <- gauss_hermite(object$nAGQ); slopes <- engine_mean_slopes_cpp(e$ptr, c(it$beta, it$theta, it$aux), gh$node, log(gh$weight)); few <- length(slopes) > 0L }
        list(var = q, D = if (!few) matrix(0, n, p))
    } else engine_newrow_cpp(e$ptr, Zs, ls, own, !few)
    v <- as.numeric(r$var) + extra
    if (p) {
        # The reported link predictor is X beta + Z b, even when the ordinal
        # likelihood uses centered X and correspondingly shifted thresholds.
        Xi <- Xb %*% M$ox$B
        D <- if (!few) as.matrix(Xi) - r$D
    } else D <- matrix(0, n, 0L)
    V <- it$V; rest <- seq_len(ncol(V) - p) + p; full <- theta && !known && length(rest) && !anyNA(V) && !object$REML
    dT <- matrix(0, n, 0L)
    if (full || quad) {
        move <- c(if (quad && !few) seq_len(p), if (full) rest); dT <- matrix(0, n, length(move))
        predictor <- function(psi) {
            engine_set_state_cpp(e$ptr, it$u, it$beta)
            st <- if (quad) moments(e$ptr, psi, M, object$nAGQ) else engine_state_cpp(e$ptr, psi, FALSE); re <- raw_ranef(M, st)$b; out <- numeric(n)
            for (i in seq_along(M$terms)) { if (term_part(M$terms[[i]]) != "cond") next; l <- lev[[i]]
                if (is_position(M$terms[[i]]) && anyNA(l)) { out <- out + position_mean(M, i, psi[p + seq_along(it$theta)], st$u, l, attr(l, "where")); next }
                out <- out + random_rows(Z[[i]], re[[i]], l) }
            out
        }
        psi <- c(it$beta, it$theta, it$aux)
        for (j in seq_along(move)) { h <- 1e-4 * max(1, abs(psi[move[j]])); a <- b <- psi; a[move[j]] <- a[move[j]] + h; b[move[j]] <- b[move[j]] - h; dT[, j] <- (predictor(a) - predictor(b)) / (2 * h) }
        if (quad && p && !few) { D <- D + dT[, seq_len(p), drop = FALSE]; dT <- dT[, -seq_len(p), drop = FALSE] }
        if (full && !few) D <- cbind(D, dT)
    }
    if (!full) V <- if (known) V0 else V[seq_len(p), seq_len(p), drop = FALSE]
    if (few) return(v + row_variance_cpp(e$ptr, Zs, ls, own, if (is_sparse(Xi)) column_storage(Xi) else as.matrix(Xi), V, dT, slopes))
    v + rowSums((D %*% V) * D)
}
# TRUE if each row of the random-effects design has few nonzero elements, so that row_variance_cpp() is efficient
few_nonzero <- function(object) { M <- engine_of(object)$model; length(M$data$factors) > 0L && sum(vapply(M$data$factors, function(f) ncol(f$Z) * NCOL(f$lev), 1L)) <= 12L && !any(vapply(M$terms, is_position, TRUE)) }

#' @rdname turboglmm-methods
#' @param nsim Number of simulated responses.
#' @param seed Optional random seed.
#' @param re.form `NA` (the default) draws new random effects; `NULL` keeps the predicted ones.
#' @importFrom stats simulate
#' @export
simulate.turboglmm <- function(object, nsim = 1L, seed = NULL, re.form = NA, ...) {
    extra <- names(list(...))
    if ("newdata" %in% extra) stop("simulate() has no argument 'newdata'; it draws new responses for the rows used in the fit", call. = FALSE)
    if (length(extra)) warning("arguments that simulate() does not have were ignored: ", paste(extra, collapse = ", "), call. = FALSE)
    if (!is.null(re.form) && !(length(re.form) == 1L && is.na(re.form)) && !identical(deparse1(re.form), "~0"))
        stop("'re.form' must be NULL (keep the predicted random effects) or NA (draw new ones)", call. = FALSE)
    if (!is.null(seed)) set.seed(seed)
    M <- engine_of(object)$model; i <- row_info(object); n <- object$nobs; name <- object$family$family
    if (is_binomial(name) && any(i$size != round(i$size))) stop("responses cannot be simulated, because the number of trials is not a whole number in some rows", call. = FALSE)
    eta0 <- if (is.null(re.form)) object$linear.predictors else {
        bn <- names(object$coefficients)[!is.na(object$coefficients)]
        M$offset + as.numeric(M$fx$X[, bn, drop = FALSE] %*% object$coefficients[bn]) }
    y0 <- stats::model.response(object$frame, "any")
    out <- lapply(seq_len(nsim), function(s) {
        eta <- eta0; phi <- i$phi; pzi <- i$pzi; new <- list(cond = 0, disp = 0, zi = 0)
        if (!is.null(re.form)) for (j in seq_along(M$terms)) {
            t <- M$terms[[j]]
            if (is_smooth(t)) eta <- eta + as.numeric(t$Z %*% object$ranef[[j]][1L, ]) # part of the mean
            else if (is_position(t)) new[[object$component[j]]] <- new[[object$component[j]]] + draw_position(M, j, object$internal$theta)[t$index]
            else if (t$known) new[[object$component[j]]] <- new[[object$component[j]]] + sqrt(object$Sigma[[j]][1L]) * as.numeric(t$extra %*% stats::rnorm(t$k))[t$index]
            else if (!is.null(t$Q)) new[[object$component[j]]] <- new[[object$component[j]]] + sqrt(object$Sigma[[j]][1L]) * draw_inverse(t$Q)[as.integer(t$f)]
            else {
                e <- eigen(object$Sigma[[j]], symmetric = TRUE)
                b <- matrix(stats::rnorm(nlevels(t$f) * t$k), ncol = t$k) %*% (sqrt(pmax(e$values, 0)) * t(e$vectors))
                new[[object$component[j]]] <- new[[object$component[j]]] + random_rows(t$Z, b, term_index(t))
            }
        }
        if (!is.null(re.form)) { eta <- eta + new$cond; phi <- exp(i$fixed_disp + new$disp); if (!is.null(pzi)) pzi <- stats::plogis(i$fixed_zi + new$zi) }
        if (name == "cumulative") {
            P <- category_probs(object, eta); k <- 1L + rowSums(stats::runif(n) > t(apply(P, 1L, cumsum))[, -ncol(P), drop = FALSE])
            return(factor(M$resp$levels[k], levels = M$resp$levels, ordered = TRUE))
        }
        y <- if (is.null(M$rescor)) simulate_family(name, object$family$linkinv(eta), phi, i$shape, i$wt, i$size, pzi)
             else eta + sqrt(phi / i$wt) * engine_color_cpp(engine_of(object)$ptr, c(object$internal$theta, object$internal$aux), matrix(stats::rnorm(n)))[order(M$perm)]
        if (is_binomial(name)) {
            if (is.matrix(y0)) return(structure(cbind(y, i$size - y), dimnames = list(NULL, colnames(y0))))
            # A factor can represent a single trial, but a grouped draw may be a proportion.
            if (is.factor(y0) && nlevels(y0) == 2L && all(i$size == 1))
                return(factor(levels(y0)[1L + y], levels = levels(y0)))
            y <- y / pmax(1, i$size) # zero trials contribute zero successes
        }
        y
    })
    names(out) <- paste0("sim_", seq_len(nsim))
    if (is.matrix(y0)) return(structure(out, class = "list"))
    as.data.frame(out)
}

#' Refit a model to a new response or with new weights
#'
#' `refit_response()` reuses the design and starts from the estimates in `object`.
#' Refitting is usually faster than a new call to [turboglmm()]. When the
#' likelihood has several local maxima, the two fits can give different estimates.
#' For a fit by `turboglmm()`, `lme4::refit(object, newresp, newweights)` is equivalent.
#'
#' Unless you supply new `data`, [stats::update()] on a refit uses the rows of the refit, with its response
#' and prior weights. A new `subset` then refers to these rows. If you supply new `data`, the original
#' formula, subset and weight expressions are evaluated with those data unless you change them too.
#' @param object A fitted model.
#' @param newresp New response, in the form used in the original fit. The default is the response of `object`.
#' @param newweights New prior weights, with the meaning of the argument `weights` of [turboglmm()]. The default is the weights of
#'   `object`. For a binomial model whose response is a proportion, these are the numbers of trials.
#'   Both `newresp` and `newweights` have one value for each row used in the original fit, that is, for each row of `model.frame(object)`.
#' @param hessian If `TRUE`, the exact Hessian is computed, which standard errors require.
#' @return A fitted model.
#' @examples
#' set.seed(1)
#' d <- data.frame(id = gl(20, 10), x = rnorm(200))
#' d$y <- rpois(200, exp(0.5 * d$x + rnorm(20, 0, 0.5)[d$id]))
#' fit <- turboglmm(y ~ x + (1 | id), d, poisson)
#' refit_response(fit, simulate(fit, seed = 2)[[1]])
#' refit_response(fit, newweights = rep(1:2, 100))
#' @export
refit_response <- function(object, newresp = NULL, newweights = NULL, hessian = object$control$hessian) {
    no_survey(object, "refit_response()")
    frame <- object$frame; M <- engine_of(object)$model
    if (!is.null(newresp)) { if (NROW(newresp) != nrow(frame)) stop("'newresp' has ", NROW(newresp), " values, but the fit used ", nrow(frame), " rows", call. = FALSE); frame[[1L]] <- newresp } else newresp <- frame_response(frame)
    if (!is.null(newweights)) {
        if (!is.numeric(newweights) || length(newweights) != nrow(frame) || any(!is.finite(newweights))) stop("'newweights' must contain one finite number for each of the ", nrow(frame), " rows used in the fit", call. = FALSE)
        frame[["(weights)"]] <- as.numeric(newweights)
    }
    spec <- object$spec; start <- object
    if (isTRUE(spec$auto_soft)) {
        # Decide separation anew. An explicitly requested penalty stays in force.
        spec$auto_soft <- spec$prior$soft <- FALSE; M$data$soft <- 0; start <- NULL
    }
    M <- replace_response(M, spec, frame, newresp)
    ctl <- object$control; ctl$hessian <- hessian
    if (isTRUE(object$corrected)) ctl$hessian <- TRUE
    spec$refitted <- isTRUE(spec$refitted) || !is.null(newresp) || !is.null(newweights)
    out <- fit_model(M, spec, frame, object$call, object$formula, object$REML, object$nAGQ, start, ctl)
    if (isTRUE(object$corrected)) correct_laplace(out) else out
}

#' @export
print.turboglmm <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
    print_header(x)
    print_random(x, digits)
    if (length(x$coefficients)) { cat("\nFixed Effects:\n"); print(x$coefficients, digits = digits) }
    if (length(x$aux$zi)) { cat("\nZero-inflation model (logit scale):\n"); print(x$aux$zi, digits = digits) }
    if (length(x$aux$disp) > 1L) { cat("\nDispersion model (log scale):\n"); print(x$aux$disp, digits = digits) }
    print_aux(x, digits)
    print_notes(x)
    invisible(x)
}
# The layout follows lme4 and glmmTMB.
print_header <- function(x, tests = NULL) {
    if (is_cox(x)) return(print_cox_header(x, tests))
    linear <- exact_gaussian(x); mixed <- length(x$Sigma) > 0L
    meth <- paste0(if (linear) (if (mixed) "Linear mixed model" else "Linear model") else if (mixed) "Generalized linear mixed model" else "Generalized linear model", " fit by ",
                   if (!is.null(x$survey)) "weighted maximum likelihood" else if (x$REML && (mixed || linear)) "REML" else "maximum likelihood",
                   if (mixed && !linear) paste0(" (", if (x$nAGQ > 1L) sprintf("Adaptive Gauss-Hermite Quadrature, nAGQ = %d", x$nAGQ) else if (isTRUE(x$corrected)) "second-order Laplace Approximation" else "Laplace Approximation", ")"),
                   " ['turboglmm']")
    cat(strwrap(meth, exdent = 2L), sep = "\n"); if (!is.null(tests)) cat(tests, "\n", sep = "")
    if (!linear) cat(" Family: ", x$family$family, "  ( ", x$family$link, " )\n", sep = "")
    cat("Formula: ", paste(deparse(x$formula), collapse = "\n"), "\n", sep = "")
    if (!is.null(x$spec$ziformula)) cat("Zero inflation: ", deparse1(x$spec$ziformula), "\n", sep = "")
    if (length(all.vars(x$spec$dispformula)) || "offset" %in% all.names(x$spec$dispformula) || any(x$component == "disp")) cat("Dispersion: ", deparse1(x$spec$dispformula), "\n", sep = "")
    if (!is.null(d <- x$call$data) && is.language(d) && nchar(d <- deparse1(d)) < 60L) cat("   Data: ", d, "\n", sep = "")
    if (isTRUE(x$spec$refitted)) cat("Refit with the response and weights in model.frame()\n")
    else if (!is.null(w <- x$call$weights)) cat("Weights: ", if (is.numeric(w)) "supplied vector" else deparse1(w), "\n", sep = "")
    if (!is.null(x$survey)) return(print_design(x))
    cat("\n")
    if (linear && x$REML) cat("REML criterion at convergence: ", format(round(-2 * x$loglik, 1L), nsmall = 1L), "\n", sep = "")
    else { v <- c(AIC = stats::AIC(x), BIC = stats::BIC(x), logLik = x$loglik, "-2*log(L)" = -2 * x$loglik); print(noquote(c(formatC(v, format = "f", digits = 1L), df.resid = format(x$nused - x$npar))), right = TRUE) }
}
print_random <- function(x, digits) {
    if (length(x$Sigma)) { cat("\nRandom effects:\n"); print(VarCorr(x), digits = digits) }
    for (t in Filter(is_reduced, model_of(x)$model$terms)) cat("Rank of the covariance matrix for ", t$name, ": ", min(t$rank, t$k), " (", t$k, " effects)\n", sep = "")
    for (i in which(vapply(model_of(x)$model$terms, is_position, TRUE))) { t <- model_of(x)$model$terms[[i]]
        z <- x$varpar[[paste0(if (t$type == "ar1") "cor(" else "range(", t$names, "|", t$name, ")")]]; cat(if (t$type == "ar1") "Correlation at distance 1" else "Range", " of ", t$names, " in ", t$name, ": ", format(if (t$type == "ar1") tanh(z) else exp(z), digits = digits), "\n", sep = "") }
    if (!is.null(s <- x$spec$correlation)) {
        cat("\nCorrelation of the residuals: ", s$label, "\n", sep = ""); R <- residual_correlation(x); sd <- sigma.turboglmm(x); show <- 1:min(NROW(R), 8L)
        if (is.matrix(R)) { m <- format(round(R, 2L), nsmall = 2L)[show, show, drop = FALSE]; m[!lower.tri(m)] <- ""; print(m[-1L, -length(show), drop = FALSE], quote = FALSE, right = TRUE) }
        else if (length(R) > 1L) print(R[show], digits = digits) else cat(if (names(R) == "range") "Range: " else "Correlation: ", format(R[[1L]], digits = digits), "\n", sep = "")
        if (length(R) != 1L && NROW(R) > 8L) cat("(the first 8 are shown; see residual_correlation())\n")
    }
    g <- x$groups; g <- g[!duplicated(names(g))]; if (is_cox(x)) return(print_cox_numbers(x, g))
    cat(if (!length(x$Sigma)) "\n", "Number of obs: ", x$nused, if (length(g)) paste0(", groups:  ", paste(names(g), g, sep = ", ", collapse = "; ")), "\n", sep = "")
}
print_aux <- function(x, digits) {
    d <- x$aux$disp; nm <- x$family$family
    if (any(x$component == "disp")) { if (length(d) == 1L) cat("\nIntercept of the dispersion model (log scale): ", format(d[[1L]], digits = digits), "\n", sep = "") }
    else if (length(d) == 1L && nm != "gaussian") cat(if ("offset" %in% all.names(x$spec$dispformula)) "\nEstimated factor of the dispersion: " else "\nDispersion parameter: ", format(exp(d[[1L]]), digits = digits), "\n", sep = "")
    if (length(k <- known_phi(x)) == 1L && !length(d) && !any(x$component == "disp")) cat("\nDispersion parameter: ", format(k, digits = digits), " (known)\n", sep = "")
    if (nm == "t") cat("Degrees of freedom: ", format(shape_value(x), digits = digits), "\n", sep = "")
    if (nm == "tweedie") cat("Power: ", format(shape_value(x), digits = digits), "\n", sep = "")
    if (!length(x$Sigma) && nm == "gaussian" && length(d) == 1L) cat("\nResidual standard deviation: ", format(exp(d[[1L]] / 2), digits = digits), "\n", sep = "")
}
print_notes <- function(x) {
    if (!is.null(x$survey)) print_survey_notes(x) else if (!is.null(x$robust)) cat(sprintf("\nStandard errors are robust, from %d clusters (%s).\n", x$robust$m, x$robust$cluster))
    if (is_iterative(x)) cat(sprintf("\nNote: fitted with the iterative solver and %d random vectors. The Monte Carlo error is at most %.2g standard errors for each estimate and %.2g for the log likelihood.\n", x$fit$probes, x$fit$mc_ratio, x$fit$mc_loglik))
    if (isTRUE(x$spec$prior$soft)) cat("\nNote: fitted with the penalty for separation; see turboglmm_prior().\n")
    if (any(x$singular)) cat("\nNote: a variance is estimated as zero, or a correlation as one, for: ", paste(unique(names(x$Sigma)[x$singular]), collapse = ", "), ". See check_fit().\n", sep = "")
    if (length(z <- tests_note(x))) cat("\n", paste(strwrap(z), collapse = "\n"), "\n", sep = "")
    if (length(position_messages(x))) cat("\nNote: the range of a process is not determined by the data. See check_fit().\n")
    if (!x$fit$converged) cat("\nWarning: the fit did not meet the convergence criterion. See check_fit().\n")
}

#' Summarize a mixed model
#'
#' The reference distribution of a test matters most for covariates that vary only between groups, because the
#' information about their effects depends on the number of groups. The argument `ddf` specifies this distribution.
#' For models that are not Gaussian, lme4 and glmmTMB use the normal distribution. Their p-values are therefore smaller than the default ones here, also if
#' the estimates and standard errors are equal, and they are obtained with `ddf = "asymptotic"`.
#'
#' The default is `"satterthwaite"` for Gaussian models with the identity link, `"between-within"` for other models with
#' random effects, and the number of clusters minus one after [cluster_robust()].
#'
#' Kuznetsova, Brockhoff, and Christensen (2017) describe the Satterthwaite approximation for tests of fixed effects in linear mixed models.
#' Li and Redden (2015) compare the between-within approximation with other choices for binary outcomes in cluster-randomized trials.
#'
#' With `"between-within"`, a coefficient whose covariate is constant within the levels of a grouping factor,
#' or that has a random slope for that factor, receives the number of levels minus the number of such
#' coefficients. In simulations of binary and Poisson models with a treatment assigned to whole groups,
#' normal tests at the 5% level rejected a true null hypothesis in 7 to 15% of samples with 8 groups, and
#' between-within tests in 2 to 9%. With 60 groups the two were similar. In crossed designs with 8 or 12 levels, the
#' corresponding percentages were 10 to 13% and 5 to 7%. For terms with `mm()`, the same rule applies to a covariate that is the weighted sum of
#' values of the levels, such as the mean size of the schools that a student attended.
#'
#' The method of Kenward and Roger (1997) is available for Gaussian models fitted by restricted maximum likelihood. In addition to the degrees of
#' freedom, it increases the standard errors, which otherwise neglect that the variances and correlations are estimated, and it scales F statistics with several numerator
#' degrees of freedom. The two methods give similar results in most models with random intercepts. The difference can be large when many
#' variances and correlations are estimated from few groups, as with the residual correlation `us()`. In simulations with four time points and
#' an unstructured covariance matrix, joint tests of the effect of time at the 5% level rejected a true null hypothesis in 9.2% of samples of 12 subjects with `"satterthwaite"` and in 5.0% with
#' `"kenward-roger"`. With 40 subjects the percentages were 5.9% and 4.9%.
#'
#' The computation needs a dense covariance matrix for each set of rows that are connected through the grouping factors, or, with independent residuals of equal variance, one matrix whose size
#' is the number of random effects, and is limited to matrices with 10,000 rows. For covariance matrices that are not linear in their parameters, such as those of `ar1()` and `exp()`, the
#' correction term with second derivatives of the original article depends on the parameters used to describe the matrix. Here it
#' is replaced by a term that does not, so that the results can differ from those of other software. This term is reduced if it would change a variance by more than 25%, because the approximation behind it is then inaccurate.
#'
#' Coefficients of the zero-inflation and dispersion models have normal tests in all cases.
#' @param object A fitted model.
#' @param ddf Degrees of freedom for tests of the fixed effects: `"auto"` for the default described under Details,
#'   `"satterthwaite"` or `"kenward-roger"` (Gaussian models only), `"between-within"`, or `"asymptotic"` for the normal tests
#'   used by lme4 and glmmTMB for models that are not Gaussian.
#' @param ... Not used.
#' @references Kenward, M. G., and Roger, J. H. (1997). Small sample inference for fixed effects from restricted maximum likelihood.
#'   *Biometrics*, 53(3), 983-997. \doi{10.2307/2533558}
#'
#'   Kuznetsova, A., Brockhoff, P. B., and Christensen, R. H. B. (2017). lmerTest package: tests in linear mixed effects models. *Journal of Statistical Software*, 82(13), 1-26. \doi{10.18637/jss.v082.i13}
#'
#'   Li, P. and Redden, D. T. (2015). Comparing denominator degrees of freedom approximations for the generalized linear mixed model in analyzing binary outcome in small sample cluster-randomized trials. *BMC Medical Research Methodology*, 15, 38. \doi{10.1186/s12874-015-0026-x}
#' @return A list of class `summary.turboglmm`, with coefficient tables in `coefficients` and the Pearson residuals in
#'   `residuals`. Its `print()` method has the arguments `signif.stars`, `correlation`, and `max.coef`, the number of coefficients shown for each part of the model (60 by default); the correlation matrix of the fixed effects is
#'   shown by default for up to 10 coefficients.
#' @export
summary.turboglmm <- function(object, ddf = c("auto", "satterthwaite", "kenward-roger", "between-within", "asymptotic"), ...) {
    ddf <- match.arg(ddf); if (ddf == "kenward-roger") check_kr(object)
    can <- exact_gaussian(object) && (length(object$Sigma) > 0L || !is.null(object$spec$correlation)) && object$control$hessian
    if (ddf == "satterthwaite" && !can) stop("Satterthwaite degrees of freedom are available only for Gaussian models with the identity link and random effects or correlated residuals", call. = FALSE)
    if (ddf == "between-within" && !length(object$Sigma)) stop("between-within degrees of freedom need random effects", call. = FALSE)
    if (ddf == "auto") ddf <- default_ddf(object)
    tab <- function(est, comp, df = NULL) {
        if (!length(est)) return(NULL)
        se <- rep(NA_real_, length(est)); ok <- !is.na(est); se[ok] <- sqrt(diag(if (comp == "cond") vcov_ddf(object, ddf) else vcov.turboglmm(object, comp)))
        z <- est / se; if (is_cox(object)) est <- cbind(Estimate = est, "Hazard Ratio" = exp(est))
        if (!is.matrix(est)) est <- cbind(Estimate = est)
        if (is.null(df)) cbind(est, "Std. Error" = se, "z value" = z, "Pr(>|z|)" = 2 * stats::pnorm(-abs(z)))
        else cbind(est, "Std. Error" = se, df = df, "t value" = z, "Pr(>|t|)" = 2 * stats::pt(-abs(z), df))
    }
    df <- if (ddf != "asymptotic" && length(object$coefficients)) {
        ok <- !is.na(object$coefficients); d <- rep(NA_real_, length(ok)); d[ok] <- coef_df(object, diag(sum(ok)), ddf); d }
    out <- list(cond = tab(object$coefficients, "cond", df), zi = tab(object$aux$zi, "zi"),
                disp = if (length(object$aux$disp) > 1L) tab(object$aux$disp, "disp"), threshold = tab(object$aux$cuts, "threshold"))
    r <- if (!object$family$family %in% c("cumulative", "cox")) tryCatch(as.numeric(residuals.turboglmm(object, "pearson")), error = function(e) NULL)
    structure(list(object = object, coefficients = out[!vapply(out, is.null, TRUE)], ddf = ddf, residuals = r), class = "summary.turboglmm")
}
#' @export
coef.summary.turboglmm <- function(object, ...) if (length(object$coefficients) == 1L) object$coefficients[[1L]] else object$coefficients
#' @export
print.summary.turboglmm <- function(x, digits = max(3L, getOption("digits") - 3L), signif.stars = getOption("show.signif.stars"), correlation = NULL, max.coef = 60L, ...) {
    o <- x$object
    print_header(o, if (length(o$coefficients) && (length(o$Sigma) || !is.null(o$spec$correlation))) switch(x$ddf, satterthwaite = "t-tests use Satterthwaite's method", "kenward-roger" = "t-tests and standard errors use the method of Kenward and Roger", "between-within" = if (all(vapply(x$coefficients, function(k) !"df" %in% colnames(k) || !any(is.finite(k[, "df"])), TRUE))) "z-tests, because the covariates vary within groups" else "t-tests use between-within degrees of freedom (z-tests: ddf = \"asymptotic\")", clusters = if (is.null(o$survey)) "t-tests use cluster-robust standard errors" else "t-tests use design-based standard errors"))
    if (!is.null(x$residuals)) { cat("\nScaled residuals:\n"); print(structure(zapsmall(stats::quantile(x$residuals, na.rm = TRUE), digits + 1L), names = c("Min", "1Q", "Median", "3Q", "Max")), digits = digits) }
    print_random(o, digits)
    ttl <- c(cond = if (is_cox(o)) "Fixed effects (log hazard ratios within groups)" else "Fixed effects", zi = "Zero-inflation model (logit scale)", disp = "Dispersion model (log scale)", threshold = if (o$family$family == "ordbeta") "Cutpoints for 0 (lower) and 1 (upper)" else "Thresholds")
    for (k in names(x$coefficients)) {
        cat("\n", ttl[[k]], ":\n", sep = ""); tab <- x$coefficients[[k]]; shown <- min(nrow(tab), max.coef); left <- nrow(tab) - shown; if (left < 5L) { shown <- shown + left; left <- 0L }
        if (k == "threshold") print(x$coefficients[[k]][, 1:2, drop = FALSE], digits = digits)
        else stats::printCoefmat(tab[seq_len(shown), , drop = FALSE], digits = digits, signif.stars = signif.stars, has.Pvalue = TRUE, P.values = TRUE, cs.ind = if (is_cox(o)) c(1L, 3L) else 1:2, tst.ind = ncol(tab) - 1L)
        if (left > 0L) cat(sprintf("The first %d of %d coefficients are shown; use coef(summary(object)) for all of them, or print(x, max.coef = Inf)\n", shown, nrow(tab)))
    }
    print_aux(o, digits)
    if (!is.null(o$survey)) { print_unweighted(o, digits); if (is.null(correlation)) correlation <- FALSE }
    p <- sum(!is.na(o$coefficients)); if (is.null(correlation)) correlation <- p <= 10L
    if (correlation && p > 1L && !anyNA(V <- vcov_ddf(o, x$ddf))) {
        R <- stats::cov2cor(V); R <- matrix(format(round(R, 3L), nsmall = 3L), p); R[!lower.tri(R)] <- ""
        dimnames(R) <- list(rownames(V), abbreviate(colnames(V), minlength = 6L)); cat("\nCorrelation of Fixed Effects:\n"); print(R[-1L, -p, drop = FALSE], quote = FALSE, right = TRUE)
    } else if (is.null(match.call()$correlation) && p > 10L) cat("\nCorrelation matrix not shown, because there are more than 10 coefficients; use print(x, correlation = TRUE) or vcov(x)\n")
    print_notes(o)
    invisible(x)
}
