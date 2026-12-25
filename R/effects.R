#' Average predictions and effects on the scale of the response
#'
#' The coefficients of a model with a nonlinear link, such as log odds ratios, are difficult to interpret as the size of an effect, and in a mixed
#' model they also refer to a comparison within the same group. These functions estimate what the coefficients imply for the mean of the
#' response in a population. `average_predictions()` sets a variable to a given value for all observations, keeps their other covariates, and
#' averages the predicted means. `average_effects()` compares these averages between values of the variable, as a difference, a ratio, or an odds ratio.
#'
#' By default the predictions are also averaged over the distribution of the random effects, so that they refer to new groups from the same
#' population. With `marginal = FALSE` they refer to a group whose random effects are zero.
#'
#' A variable that is a factor, a character or logical vector, or has only the values 0 and 1 is compared with its first value. For other numeric variables
#' `average_effects()` returns the average slope, that is, the average rate of change of the mean per unit of the variable, unless `values`
#' specifies the values to compare.
#'
#' When the treatment was randomized, or when the model contains all confounders and is correct, a difference has a causal interpretation as an average
#' treatment effect for the distribution of covariates in `newdata`. The standard errors regard this distribution as fixed.
#'
#' Standard errors are computed by the delta method and include the uncertainty of the variance parameters. After [cluster_robust()] they are cluster-robust.
#' Intervals use a t distribution with the degrees of freedom of the coefficients of the variable, on the log scale for ratios.
#' @param object A model fitted by [turboglmm()].
#' @param variable Name of a variable in the formula. For `average_predictions()` the default, `NULL`, averages over the observed values.
#' @param values Values of the variable to use. The first is the reference in `average_effects()`.
#' @param compare Type of comparison. `"oddsratio"` requires a binary or binomial response.
#' @param by Name of a variable that defines subgroups, for which separate averages are computed.
#' @param newdata Data frame over which to average; the default is the data of the fit.
#' @param weights Optional weights for the averages, one for each row of the data over which to average.
#' @param marginal If `TRUE`, the predictions are averaged over the distribution of the random effects.
#' @param level Confidence level.
#' @return A data frame of class `turboglmm_average` with the estimates, standard errors, and confidence limits, and for `average_effects()` also p-values
#'   for the hypothesis of no effect. The standard errors of ratios are those of their logarithms.
#' @seealso [test_effects()] for tests of terms and contrasts, [predict.turboglmm()] for predictions for single observations.
#' @examples
#' set.seed(1)
#' d <- data.frame(clinic = factor(rep(1:40, each = 10)), age = rnorm(400, 50, 10))
#' d$treated <- as.integer(as.integer(d$clinic) <= 20)
#' d$y <- rbinom(400, 1, plogis(-1 + 0.8 * d$treated + 0.03 * (d$age - 50) + rnorm(40)[d$clinic]))
#' fit <- turboglmm(y ~ treated + age + (1 | clinic), d, binomial)
#' average_predictions(fit, "treated")
#' average_effects(fit, "treated")
#' average_effects(fit, "treated", compare = "ratio")
#' average_effects(fit, "age")
#' @export
average_effects <- function(object, variable, values = NULL, compare = c("difference", "ratio", "oddsratio"), by = NULL, newdata = NULL, weights = NULL, marginal = TRUE, level = 0.95) {
    compare <- match.arg(compare); average_table(object, variable, values, compare, by, newdata, weights, marginal, level)
}
#' @rdname average_effects
#' @export
average_predictions <- function(object, variable = NULL, values = NULL, by = NULL, newdata = NULL, weights = NULL, marginal = TRUE, level = 0.95)
    average_table(object, variable, values, "none", by, newdata, weights, marginal, level)

average_table <- function(object, variable, values, compare, by, newdata, weights, marginal, level) {
    stopifnot(inherits(object, "turboglmm"), level > 0, level < 1)
    if (compare == "oddsratio" && !is_binomial(object$family$family)) stop("compare = \"oddsratio\" needs a binary or binomial response", call. = FALSE)
    if (anyNA(object$internal$V)) stop("average effects need a fit with hessian = TRUE", call. = FALSE)
    if (any(object$smooth)) stop("average effects are not available for models with smooth terms; the function avg_comparisons() of marginaleffects can be used", call. = FALSE)
    data <- if (is.null(newdata)) model_data(object) else as.data.frame(newdata); n <- nrow(data)
    w <- if (is.null(weights)) rep(1, n) else as.numeric(weights); if (length(w) != n || anyNA(w) || any(w < 0) || sum(w) <= 0) stop(sprintf("'weights' must be %d nonnegative numbers", n), call. = FALSE)
    g <- if (is.null(by)) factor(rep("all", n)) else { if (!by %in% names(data)) stop("no variable '", by, "' in the data", call. = FALSE); droplevels(as.factor(data[[by]])) }
    if (anyNA(g)) stop("'by' has missing values", call. = FALSE)
    A <- t(vapply(levels(g), function(l) { a <- w * (g == l); a / sum(a) }, numeric(n))); if (nlevels(g) > 0L && !is.matrix(A)) A <- matrix(A, 1L)
    slope <- FALSE; sets <- list(data); lab <- "observed"
    if (!is.null(variable)) {
        if (length(variable) != 1L || !variable %in% names(data)) stop("'variable' must be the name of one variable in the data", call. = FALSE)
        if (!variable %in% unlist(lapply(list(object$spec$fixed, object$spec$ziformula, object$spec$dispformula), all.vars))) stop("'", variable, "' is not in the model", call. = FALSE)
        x <- data[[variable]]; if (is.character(x)) x <- factor(x)
        if (is.null(values)) values <- if (is.factor(x)) levels(droplevels(x)) else if (is.logical(x)) c(FALSE, TRUE) else if (all(x %in% 0:1)) 0:1 else NULL
        if (is.null(values)) {
            if (compare == "none") stop("'values' is needed for the numeric variable '", variable, "'", call. = FALSE)
            if (compare != "difference") stop("for the numeric variable '", variable, "', 'values' is needed to compute ratios", call. = FALSE)
            slope <- TRUE; h <- 1e-4 * max(stats::sd(x), 1e-8); shift <- function(s) { d <- data; d[[variable]] <- x + s * h; d }; sets <- list(shift(-1), shift(1))
        } else {
            if (compare != "none" && length(values) < 2L) stop("at least 2 values are needed for a comparison", call. = FALSE)
            sets <- lapply(values, function(v) { d <- data; d[[variable]] <- if (is.factor(x)) factor(rep(as.character(v), n), levels(x)) else rep(v, n); if (anyNA(d[[variable]])) stop("'", v, "' is not a level of '", variable, "'", call. = FALSE); d }); lab <- format(values, trim = TRUE)
        }
    }
    m <- lapply(sets, function(d) mean_function(object, d, marginal)); cats <- m[[1L]]$categories; nc <- max(1L, length(cats)); nl <- nlevels(g)
    # averages: subgroup by category by set, as one vector
    avg <- function(par) unlist(lapply(m, function(f) as.numeric(A %*% matrix(f$mean(par), n))))
    k <- function(s) (s - 1L) * nl * nc + seq_len(nl * nc)
    link <- switch(compare, ratio = log, oddsratio = stats::qlogis, identity); par <- m[[1L]]$par
    target <- if (compare == "none") avg else if (slope) function(p) { a <- avg(p); (a[k(2L)] - a[k(1L)]) / (2 * h) } else function(p) { a <- link(avg(p)); unlist(lapply(seq_along(sets)[-1L], function(s) a[k(s)] - a[k(1L)])) }
    est <- target(par); J <- num_jacobian(target, par); se <- sqrt(pmax(rowSums((J %*% m[[1L]]$V) * J), 0))
    df <- effect_df(object, variable); q <- stats::qt((1 + level) / 2, df); back <- if (compare %in% c("ratio", "oddsratio")) exp else identity
    ns <- if (compare == "none") length(sets) else if (slope) 1L else length(sets) - 1L
    out <- data.frame(row.names = seq_along(est))
    if (!is.null(variable)) out[[if (compare == "none") variable else "contrast"]] <- rep(if (compare == "none") lab else if (slope) paste("slope of", variable) else paste(lab[-1L], switch(compare, difference = "-", "/"), lab[1L]), each = nl * nc)
    if (!is.null(by)) out[[by]] <- rep(levels(g), nc * ns)
    if (!is.null(cats)) out$category <- rep(rep(cats, each = nl), ns)
    out$estimate <- back(est); out$std.error <- se; out$conf.low <- back(est - q * se); out$conf.high <- back(est + q * se)
    if (compare != "none") { out$statistic <- est / se; out$df <- df; out$p.value <- 2 * stats::pt(-abs(est / se), df) }
    structure(out, compare = compare, marginal = marginal, level = level, slope = slope, variable = variable, class = c("turboglmm_average", "data.frame"))
}
#' @export
print.turboglmm_average <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
    what <- if (attr(x, "slope")) "Average slope of the mean" else switch(attr(x, "compare"), none = "Average predicted mean", difference = "Average difference in the mean", ratio = "Ratio of average means", oddsratio = "Odds ratio of average probabilities")
    cat(what, if (attr(x, "marginal")) ", averaged over the random effects" else ", for random effects of zero", "\n\n", sep = "")
    d <- as.data.frame(x); class(d) <- "data.frame"; num <- setdiff(names(d)[vapply(d, is.numeric, TRUE)], c("p.value", "df", attr(x, "variable")))
    d[num] <- lapply(d[num], function(v) format(signif(v, digits - 1L), digits = digits - 1L)); if (!is.null(d$df)) d$df <- format(d$df, digits = digits); if (!is.null(d$p.value)) d$p.value <- format.pval(d$p.value, digits = 3L)
    print(d, row.names = FALSE); cat(sprintf("\n%g%% confidence intervals%s\n", 100 * attr(x, "level"), if (attr(x, "compare") %in% c("ratio", "oddsratio")) "; standard errors are for the logarithm" else "")); invisible(x)
}

# The variables of the model for the rows used in the fit.
model_data <- function(object) {
    v <- unique(unlist(lapply(list(object$spec$fixed, object$spec$ziformula, object$spec$dispformula), all.vars))); fr <- object$frame
    if (all(v[v %in% unlist(lapply(object$xterms, all.vars))] %in% names(fr)) && all(all.vars(stats::delete.response(object$xterms)) %in% names(fr))) return(as.data.frame(fr))
    d <- tryCatch(as.data.frame(eval(object$call$data, environment(object$formula))), error = function(e) NULL); i <- match(rownames(fr), rownames(d))
    if (is.null(d) || anyNA(i)) stop("the data of the fit could not be found; use 'newdata'", call. = FALSE)
    d[i, , drop = FALSE]
}
# Smallest degrees of freedom among the coefficients that involve the variable.
effect_df <- function(object, variable) {
    b <- object$coefficients; ok <- names(b)[!is.na(b)]; if (!length(ok)) return(Inf); d <- coef_df(object, diag(length(ok)))
    if (is.null(variable)) return(min(d)); M <- engine_of(object)$model; tl <- attr(M$fx$terms, "factors"); asg <- attr(M$fx$X, "assign")[match(ok, colnames(M$fx$X))]
    if (!length(tl)) return(Inf); inv <- vapply(rownames(tl), function(r) variable %in% all.vars(str2lang(r)), TRUE); use <- which(colSums(tl[inv, , drop = FALSE] > 0) > 0); k <- asg %in% use
    if (any(k)) min(d[k]) else Inf
}
# Mean of the response at the rows of `data` as a function of all parameters, with their
# estimates and joint covariance matrix.
mean_function <- function(object, data, marginal) {
    d <- predict.turboglmm(object, data, marginal = TRUE, design = TRUE); marginal_function(object, d$X, d$off, d$Z, d$Xd, d$Xz, "response", marginal)
}
