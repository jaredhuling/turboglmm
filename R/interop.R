# Methods for other packages. They are registered only when those packages are
# loaded, so none of them is required.

# ---- marginaleffects ----------------------------------------------------------

all_coef <- function(object) {
    b <- object$coefficients; a <- object$aux; b <- b[!is.na(b)]
    pre <- function(x, p) if (length(x)) stats::setNames(x, paste0(p, "~", names(x)))
    c(b, pre(a$disp, "disp"), if (length(a$shape)) stats::setNames(a$shape, paste0("shape~", rownames(object$vcov)[object$part == "shape"])), pre(a$zi, "zi"), pre(a$cuts, "threshold"))
}
#' @exportS3Method marginaleffects::get_coef
get_coef.turboglmm <- function(model, ...) all_coef(model)
#' @exportS3Method marginaleffects::set_coef
set_coef.turboglmm <- function(model, coefs, ...) {
    if (is.null(names(coefs))) names(coefs) <- names(all_coef(model))
    ok <- !is.na(model$coefficients); model$coefficients[ok] <- coefs[names(model$coefficients)[ok]]
    for (p in c("disp", "shape", "zi", "threshold")) { v <- if (p == "threshold") "cuts" else p
        x <- coefs[startsWith(names(coefs), paste0(p, "~"))]; if (length(x)) model$aux[[v]][] <- x }
    model
}
#' @exportS3Method marginaleffects::get_vcov
get_vcov.turboglmm <- function(model, vcov = NULL, ...) {
    if (isFALSE(vcov)) return(NULL)
    if (is.matrix(vcov)) return(vcov)
    if (inherits(vcov, "formula")) model <- cluster_robust(model, vcov)
    else if (is.character(vcov)) stop("for turboglmm models, 'vcov' can be a one-sided formula with the clusters or a matrix", call. = FALSE)
    vcov.turboglmm(model, "all")
}
#' @exportS3Method marginaleffects::get_predict
get_predict.turboglmm <- function(model, newdata = NULL, type = "response", ...) {
    if (is_cox(model) && !identical(type, "link")) stop("for a Cox model, marginaleffects can be used with type = \"link\", the logarithm of the hazard ratio. Its standard errors would omit the uncertainty of the baseline hazard for other types; use average_predictions() or average_effects() with 'times' for survival probabilities", call. = FALSE)
    dots <- list(...); keep <- intersect(names(dots), c("re.form", "allow.new.levels", "marginal"))
    p <- do.call(predict.turboglmm, c(list(model, newdata, type = if (is.null(type)) "response" else type), dots[keep]))
    out <- if (is.matrix(p)) data.frame(group = rep(colnames(p), each = nrow(p)), estimate = as.numeric(p)) else data.frame(estimate = as.numeric(p))
    id <- newdata[["rowid"]]; out$rowid <- if (is.null(id)) rep_len(seq_len(NROW(p)), nrow(out)) else rep_len(id, nrow(out))
    out
}

# ---- insight and performance ----------------------------------------------------

#' @exportS3Method insight::find_formula
find_formula.turboglmm <- function(x, verbose = TRUE, ...) {
    f <- x$formula; env <- environment(f); cond <- x$spec$fixed
    for (e in x$spec$smooths) cond[[3L]] <- call("+", cond[[3L]], e)
    rand <- lapply(Filter(function(b) term_part(b) == "cond", x$spec$bars), function(b) stats::as.formula(call("~", call("|", b$lhs, b$group)), env = env)); if (length(rand) == 1L) rand <- rand[[1L]]
    out <- list(conditional = cond, random = if (length(rand)) rand, zero_inflated = x$spec$zi_fixed, dispersion = if (length(all.vars(x$spec$disp_fixed))) x$spec$disp_fixed)
    structure(out[!vapply(out, is.null, TRUE)], class = c("insight_formula", "list"))
}
#' @exportS3Method insight::get_parameters
get_parameters.turboglmm <- function(x, ...) {
    b <- all_coef(x); part <- sub("~.*", "", names(b)); i <- match(part, c("zi", "disp", "shape", "threshold")); i[seq_len(sum(!is.na(x$coefficients)))] <- NA
    d <- data.frame(Parameter = ifelse(is.na(i), names(b), sub("^[a-z]+~", "", names(b))), Estimate = unname(b), Component = ifelse(is.na(i), "conditional", c("zero_inflated", "dispersion", "shape", "threshold")[i]))
    if (all(is.na(i))) d$Component <- NULL # one component needs no label
    d
}
#' @exportS3Method insight::find_parameters
find_parameters.turboglmm <- function(x, flatten = FALSE, ...) {
    d <- get_parameters.turboglmm(x); if (is.null(d$Component)) d$Component <- "conditional"
    out <- c(split(d$Parameter, factor(d$Component, unique(d$Component))), if (any(use <- !x$smooth & x$component == "cond")) list(random = lapply(x$ranef[use], colnames)))
    if (flatten) unique(unlist(out, use.names = FALSE)) else out
}
#' @exportS3Method insight::get_statistic
get_statistic.turboglmm <- function(x, ...) {
    s <- summary.turboglmm(x)$coefficients; lab <- c(cond = "conditional", zi = "zero_inflated", disp = "dispersion", threshold = "conditional")
    d <- do.call(rbind, lapply(names(s), function(k) data.frame(Parameter = rownames(s[[k]]), Statistic = s[[k]][, ncol(s[[k]]) - 1L], Component = lab[[k]], row.names = NULL)))
    structure(d, statistic = if ("t value" %in% colnames(s[[1L]])) "t-statistic" else "z-statistic")
}
#' @exportS3Method insight::get_df
get_df.turboglmm <- function(x, type = "residual", ...) {
    if (type %in% c("residual", "any")) x$nused - x$npar else if (type == "model") x$npar else if (type %in% c("normal", "asymptotic")) Inf
    else coef_df(x, diag(sum(!is.na(x$coefficients))), if (type %in% c("betwithin", "between-within")) "between-within" else "auto")
}

# Variance components on the scale of the link, with the definitions that insight
# uses for other mixed models: the variance of the fixed part of the predictor, the
# average variance of its random part, and a residual variance that depends on the family and link.
# Two details differ from insight 1.x: the residual variance of nbinom1 uses the variance function of that
# family, mu (1 + phi), and the null model of a random-slope model uses the whole random part.
#' @exportS3Method insight::get_variance
get_variance.turboglmm <- function(x, component = "all", verbose = TRUE, ...) {
    M <- engine_of(x)$model; if (!any(!x$smooth & x$component == "cond")) { if (isTRUE(verbose)) warning("the model has no random effects", call. = FALSE); return(NULL) }
    random <- function(o) { m <- engine_of(o)$model; sum(vapply(which(!o$smooth & o$component == "cond"), function(i) { t <- m$terms[[i]]; S <- o$Sigma[[i]]; if (t$known) S[1L] * mean(rowSums(t$extra^2)[t$index]) else if (!is.null(t$Q)) S[1L] * mean(prior_variance(o, i)[as.integer(t$f)]) else if (has_members(t)) { Z <- scaled_design(t$Z, t$W); mean(rowSums((Z %*% S) * Z)) } else mean(rowSums((t$Z %*% S) * t$Z)) }, 0)) }
    ok <- names(x$coefficients)[!is.na(x$coefficients)]; fixed <- as.numeric(M$fx$X[, ok, drop = FALSE] %*% x$coefficients[ok])
    for (i in which(x$smooth)) fixed <- fixed + as.numeric(M$terms[[i]]$Z %*% x$ranef[[i]][1L, ])
    fam <- x$family$family; link <- x$family$link; phi <- if (length(k <- known_phi(x))) sigma.turboglmm(x) else if (length(x$aux$disp) == 1L && !any(x$component == "disp")) exp(x$aux$disp[[1L]]) else NA
    mean0 <- function() { # mean of the response in the model without covariates
        if (length(x$coefficients) == 1L && !any(x$smooth)) o <- x else {
            sp <- x$spec; sp$fixed <- stats::as.formula(call("~", sp$fixed[[2L]], 1), env = environment(sp$fixed)); sp$smooths <- NULL
            o <- suppressMessages(suppressWarnings(fit_model(build_model(sp, x$frame), sp, x$frame, x$call, sp$fixed, x$REML, 1L, NULL, x$control))) }
        exp(o$coefficients[[1L]] + random(o) / 2)
    }
    residual <- if (fam == "gaussian" && link == "identity") phi
        else if (fam == "binomial") switch(link, logit = pi^2 / 3, probit = 1, cloglog = pi^2 / 6, NA)
        else if (link == "log" && is.null(x$spec$ziformula)) switch(fam, poisson = log1p(1 / mean0()), nbinom2 = log1p(1 / mean0() + 1 / phi), nbinom1 = log1p((1 + phi) / mean0()), Gamma = log1p(phi), lognormal = phi, NA) else NA
    if (is.na(residual) && isTRUE(verbose)) warning(sprintf("no residual variance is defined here for the %s family with the %s link", fam, link), call. = FALSE)
    keep <- which(!x$smooth & x$component == "cond"); int <- vapply(x$Sigma[keep], function(S) if ("(Intercept)" %in% rownames(S)) S["(Intercept)", "(Intercept)"] else NA_real_, 0)
    out <- list(var.fixed = stats::var(fixed), var.random = random(x), var.residual = residual, var.intercept = int[!is.na(int)])
    if (component == "all") out else out[[paste0("var.", component)]]
}
#' @exportS3Method performance::r2
r2.turboglmm <- function(model, ...) performance::r2_nakagawa(model, ...)
#' @exportS3Method performance::check_overdispersion
check_overdispersion.turboglmm <- function(x, ...) performance::check_overdispersion(performance::simulate_residuals(x, ...))

# Generic functions of lme4 that users of that package expect.
#' @exportS3Method lme4::getME
getME.turboglmm <- function(object, name, ...) { # lme4::isSingular() uses "theta" and "lower"
    M <- engine_of(object)$model; s <- if (exact_gaussian(object)) sigma.turboglmm(object) else 1
    one <- function(name) switch(name, X = M$fx$X, y = stats::model.response(object$frame, "any"), n = , n_rtrms = if (name == "n") object$nobs else length(object$Sigma), p = sum(!is.na(object$coefficients)), beta = , fixef = object$coefficients, sigma = sigma.turboglmm(object),
        is_REML = object$REML, flist = lapply(M$terms, `[[`, "f"),
        theta = , lower = unlist(lapply(object$Sigma, function(S) { L <- chol_psd(S) / s; k <- lower.tri(L, TRUE); if (name == "theta") L[k] else ifelse(row(L) == col(L), 0, -Inf)[k] }), use.names = FALSE),
        stop("getME() does not provide '", name, "' for turboglmm models", call. = FALSE))
    if (length(name) == 1L) one(name) else stats::setNames(lapply(name, one), name)
}
#' @exportS3Method lme4::isSingular
isSingular.turboglmm <- function(x, tol = 1e-4, ...) { # a generic function in lme4 2.1; in version 1.1 it calls getME()
    if (is_cox(x)) return(any(x$singular))
    v <- getME.turboglmm(x, c("theta", "lower")); any(v$theta[v$lower == 0] < tol)
}
#' @exportS3Method lme4::ngrps
ngrps.turboglmm <- function(object, ...) object$groups
#' @exportS3Method lme4::refit
refit.turboglmm <- function(object, newresp = NULL, newweights = NULL, ...) refit_response(object, if (is.data.frame(newresp) && ncol(newresp) == 1L) newresp[[1L]] else newresp, newweights)

# Variances of the random effects of term i, whose inverse covariance matrix is known, divided by the estimated variance.
prior_variance <- function(object, i) { e <- engine_of(object); engine_prior_variance_cpp(e$ptr)[[e$model$tpos[[i]][1L]]] }
