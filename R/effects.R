#' Average predictions and effects on the scale of the response
#'
#' The coefficients of a model with a nonlinear link, such as log odds ratios, are difficult to interpret as the size of an effect, and in a mixed
#' model they also refer to a comparison within the same group. These functions estimate what the coefficients imply for the mean of the
#' response in a population. `average_predictions()` sets a variable to a given value for all observations, keeps their other covariates, and
#' averages the predicted means. `average_effects()` compares these averages between values of the variable, as a difference, a ratio, or an odds ratio.
#'
#' By default the predictions are also averaged over the distribution of the random effects, so that they refer to new groups from the same
#' population. With `marginal = FALSE` they refer to a group whose random effects are zero.
#' With a nonlinear link, the average over new groups depends on the assumed normal distribution of the random effects.
#' For example, in a logistic model, two distributions with the same mean and variance can give different average probabilities.
#'
#' A variable that is a factor, a character or logical vector, or has only the values 0 and 1 is compared with its first value. For other numeric variables
#' `average_effects()` returns the average slope, that is, the average rate of change of the mean per unit of the variable, unless `values`
#' specifies the values to compare.
#'
#' @section Balancing weights:
#' If a treatment was not randomized, the estimate from the model alone is correct only if the model contains all confounders in the correct form.
#' With `balancing_weights`, the weighted mean residual of each treatment group is added to its average prediction. Predictions are averaged over the random effects.
#' With inverse probability weights, this gives an augmented inverse probability weighted (AIPW) estimator (Glynn and Quinn, 2010).
#' The weights are normalized within each treatment group as in Rostami and Saarela (2022).
#' Under the causal assumptions below and the usual regularity conditions, the AIPW estimator is consistent if either the conditional mean outcome or the treatment probabilities are modeled correctly.
#' AIPW uses the weights only for the residuals. The outcome model is fitted without the weights. Other methods
#' average predictions from a model fitted with the weights. The table also contains the
#' estimate from the model alone (see `cluster_means` for the terms included in the model), and a large difference warrants examining overlap, covariate balance, sampling variability and the outcome model.
#'
#' * *Treatment that varies within clusters.* An unmeasured characteristic of the cluster can affect both treatment and outcome, and the random effects do not
#'   account for this. The function therefore refits the model with the cluster means of the treatment and of the other columns of the fixed-effects design matrix added, and the output states this.
#'   If there are too few clusters for all of these terms, only the means of the treatment are added. Both columns of estimates then refer to the extended model.
#'   The balancing weights are used as supplied. If the model may omit a term that matters, such as the square of a covariate, the bias is smaller when the calculation
#'   of the weights includes the cluster means as well. The means are less effective in clusters with only a few subjects, because they are then imprecise.
#' * *Treatment of whole clusters.* The probability of treatment must be estimated from one row for each cluster. A formula does this automatically and uses the cluster means of covariates that vary
#'   within clusters. Weights from other sources should be computed in the same way. Confounding by unmeasured characteristics of the cluster cannot be addressed.
#' * *Randomized treatment.* Weights are not needed.
#'
#' The weights and the population must agree. Weights for the average effect in all subjects need no `average_weights`. For the effect in the treated, set
#' `average_weights` to 1 for treated and 0 for other subjects. With a `weightit` object this is done according to its estimand, and its sampling weights
#' (`s.weights`), if there are any, multiply both the balancing weights and the weights that define the population.
#'
#' A formula gives weights for the average effect in all subjects, for a treatment with two values. Its variables can be any variables in the data of the fit.
#' For energy balancing and a treatment of whole clusters, the weights balance the cluster means of the covariates, and each cluster is represented according to its number of
#' subjects, or equally with `average_over = "clusters"`.
#'
#' If one cluster has a large part of the total weight, the effective number of clusters in the output is small. The standard error can then be much too small, so other weights or other covariates should be considered.
#'
#' If `balancing_weights` is a formula or a function, the jackknife computes the weights again without each cluster, which accounts for the fact that they were estimated. The method requires that
#' all confounders were measured, that each subject could have received either treatment, and that the treatment of one subject does not affect others.
#'
#' @section Causal interpretation:
#' When the treatment was randomized, or when the model contains all confounders and is correct, a difference has a causal interpretation as an average
#' treatment effect for the distribution of covariates in `newdata`. The standard errors regard this distribution as fixed.
#'
#' @section Cox models:
#' For a Cox model, the averages are survival probabilities at the given `times`, or expected numbers of events for `type = "events"`. A hazard ratio compares two persons of the same group,
#' and the ratio of the hazards in the whole population changes over time even if this hazard ratio is constant. The difference between two average survival probabilities is the change in the proportion of persons
#' without an event up to the given time if the variable were changed for all persons. For recurrent events and a random intercept, the ratio of the expected numbers of events equals the hazard ratio at each time.
#'
#' Each person counts once. If a person has several rows, the covariates in the first row are used and held constant, and a message states which covariates change over time. The standard errors
#' include the uncertainty of the baseline hazard. The survival probabilities refer to a setting without competing events, such as death from another cause, if these are treated as censored.
#'
#' `plot()` shows the averages as curves if there are more than two times.
#'
#' @section Standard errors and intervals:
#' Standard errors are computed by the delta method and include the uncertainty of the variance parameters. After [cluster_robust()] they are cluster-robust.
#' Intervals use a t distribution with the degrees of freedom of the coefficients of the variable. They are computed on the log scale for ratios. For average predictions,
#' they are computed on the logit scale if the mean is a probability or a proportion and on the log scale if it must be positive, so that the limits are possible values of the mean.
#' @param object A model fitted by [turboglmm()].
#' @param variable Name of a variable in the formula. For `average_predictions()` the default, `NULL`, averages over the observed values.
#' @param values Values of the variable to use. The first is the reference in `average_effects()`.
#' @param compare Type of comparison. `"oddsratio"` requires a binary or binomial response.
#' @param by Name of a variable that defines subgroups, for which separate averages are computed.
#' @param newdata Data frame over which to average; the default is the data of the fit.
#' @param balancing_weights Optional weights that balance the covariates between treatment groups, for a treatment that was not randomized. A formula with the
#'   covariates, such as `~ age + severity`, requests weights that are computed by `balancing_method`. Other weights can be supplied as a `weightit` object from the WeightIt package,
#'   as a numeric vector with one value for each row, or as a function that computes either from a data frame.
#'   See the section on balancing weights.
#' @param balancing_method The method for the weights if `balancing_weights` is a formula. `"logistic"` gives inverse probability weights from a logistic regression of the
#'   treatment. `"energy"` gives energy balancing weights (Huling and Mak, 2024), which make the joint distributions of the covariates in the treatment groups as similar as possible to that of the
#'   population and do not need a model for the treatment. Energy balancing requires the osqp package.
#' @param average_weights Optional weights that define the population over which to average, one for each row. For a model from [svyglmm()], the default is the
#'   sampling weights.
#' @param average_over `"observations"` counts each observation equally. `"clusters"` counts each cluster equally, whatever its
#'   size. The two differ if the effect is related to the size of the cluster.
#' @param se With `balancing_weights`, the method for standard errors. `"jackknife"` repeats the calculation without each cluster in turn, and `"robust"` uses
#'   a formula that is valid for many clusters. The default is the jackknife with fewer than 100 clusters.
#' @param cluster The clusters, as in [cluster_robust()], for `balancing_weights` and `average_over`.
#' @param cluster_means With `balancing_weights`, whether to add the cluster means of the treatment and of the covariates to the model if the treatment varies within
#'   clusters. The clusters are those of `cluster`. See the section on balancing weights.
#' @param cores Number of processes for the jackknife (forking; not on Windows).
#' @param times For Cox models, the times at which to compare survival probabilities or numbers of events.
#' @param type For Cox models, `"survival"` for the probability of no event up to each time, or `"events"` for the expected number of recurrent events.
#' @param ... Not used.
#' @param marginal If `TRUE`, the predictions are averaged over the distribution of the random effects.
#' @param level Confidence level.
#' @return A data frame of class `turboglmm_average` with the estimates, standard errors, and confidence limits, and for `average_effects()` also p-values
#'   for the hypothesis of no effect. The standard errors of ratios are those of their logarithms. The `plot()` method returns a ggplot2 object.
#'   `weights()` returns the balancing weights, with one value for each row used in the fit, so that the balance of the covariates can be examined.
#' @references Glynn, A. N. and Quinn, K. M. (2010). An introduction to the augmented inverse propensity weighted estimator. *Political Analysis*, 18(1), 36-56. \doi{10.1093/pan/mpp036}
#'
#'   Huling, J. D. and Mak, S. (2024). Energy balancing of covariate distributions. *Journal of Causal Inference* 12(1), 20220029. \doi{10.1515/jci-2022-0029}
#'
#'   Rostami, M. and Saarela, O. (2022). Normalized augmented inverse probability weighting with neural network predictions. *Entropy*, 24(2), 179. \doi{10.3390/e24020179}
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
#' plot(average_predictions(fit, "age", values = seq(30, 70, 10)))
#'
#' # a treatment that older patients received more often
#' d$drug <- rbinom(400, 1, plogis(0.04 * (d$age - 50)))
#' observed <- turboglmm(y ~ drug + age + (1 | clinic), d, binomial)
#' average_effects(observed, "drug", balancing_weights = ~ age)
#' if (requireNamespace("osqp", quietly = TRUE))
#'   average_effects(observed, "drug", balancing_weights = ~ age, balancing_method = "energy")
#'
#' # recurrent infections: probability of no infection, and ratio of the numbers of infections
#' if (requireNamespace("survival", quietly = TRUE)) {
#'   cgd <- survival::cgd
#'   infection <- turboglmm(survival::Surv(tstart, tstop, status) ~ treat + age + (1 | id),
#'                          data = cgd, id = id)
#'   average_effects(infection, "treat", times = c(100, 300))
#'   average_effects(infection, "treat", times = 300, type = "events", compare = "ratio")
#'   plot(average_predictions(infection, "treat", times = seq(0, 360, 10)))
#' }
#' @export
average_effects <- function(object, variable, values = NULL, compare = c("difference", "ratio", "oddsratio"), by = NULL, newdata = NULL, balancing_weights = NULL, balancing_method = c("logistic", "energy"), average_weights = NULL,
                            average_over = c("observations", "clusters"), marginal = TRUE, level = 0.95, se = c("auto", "jackknife", "robust"), cluster = NULL, cores = 1L, cluster_means = TRUE, times = NULL, type = c("survival", "events"), ...) {
    average_any(object, variable, values, match.arg(compare), by, newdata, balancing_weights, match.arg(balancing_method), average_weights, match.arg(average_over), marginal, level, match.arg(se), cluster, cores, cluster_means, times, if (!missing(type)) match.arg(type), ...)
}
#' @rdname average_effects
#' @export
average_predictions <- function(object, variable = NULL, values = NULL, by = NULL, newdata = NULL, balancing_weights = NULL, balancing_method = c("logistic", "energy"), average_weights = NULL,
                                average_over = c("observations", "clusters"), marginal = TRUE, level = 0.95, se = c("auto", "jackknife", "robust"), cluster = NULL, cores = 1L, cluster_means = TRUE, times = NULL, type = c("survival", "events"), ...)
    average_any(object, variable, values, "none", by, newdata, balancing_weights, match.arg(balancing_method), average_weights, match.arg(average_over), marginal, level, match.arg(se), cluster, cores, cluster_means, times, if (!missing(type)) match.arg(type), ...)

average_any <- function(object, variable, values, compare, by, newdata, w, method, target, over, marginal, level, se, cluster, cores, cluster_means, times, type, ...) {
    dots <- list(...)
    if ("weights" %in% names(dots)) stop("use 'balancing_weights' for weights that balance the treatment groups, such as inverse probability weights, or 'average_weights' for weights that define the population to average over", call. = FALSE)
    if (length(dots)) stop("unused argument: ", paste(names(dots), collapse = ", "), call. = FALSE)
    if (method != "logistic" && !inherits(w, "formula")) stop("'balancing_method' needs a formula with the covariates in 'balancing_weights'", call. = FALSE)
    if (inherits(object, "turboglmm") && is_cox(object)) {
        if (!is.null(w)) no_cox("'balancing_weights'"); if (is.null(type)) type <- "survival"; times <- check_times(object, times, type)
    } else if (!is.null(times) || !is.null(type)) stop("'times' and 'type' are for Cox models", call. = FALSE)
    if (inherits(object, "svyglmm") && is.null(target) && is.null(newdata)) target <- weights(object) # the population that the sample represents
    if (is.null(w)) {
        if (over == "clusters") { if (!is.null(newdata)) stop("average_over = \"clusters\" is not available with 'newdata'", call. = FALSE); f <- cluster_ids(object, cluster)$f; one <- if (is_cox(object)) cox_state(object)$r$first else rep(TRUE, length(f)); target <- (if (is.null(target)) 1 else target) / pmax(tabulate(as.integer(f)[one], nlevels(f)), 1)[as.integer(f)] }
        return(average_table(object, variable, values, compare, by, newdata, target, marginal, level, times, type))
    }
    stopifnot(inherits(object, "turboglmm"), level > 0, level < 1)
    if (is.null(variable)) stop("with 'balancing_weights', 'variable' must be the treatment", call. = FALSE)
    if (!is.null(newdata) || !isTRUE(marginal)) stop("'balancing_weights' are not available with 'newdata' or marginal = FALSE", call. = FALSE)
    if (compare == "oddsratio" && !is_binomial(object$family$family)) stop("compare = \"oddsratio\" needs a binary or binomial response", call. = FALSE)
    weighted_table(object, variable, values, compare, by, w, method, target, over, se, cluster, cores, level, cluster_means)
}

average_table <- function(object, variable, values, compare, by, newdata, weights, marginal, level, times = NULL, type = NULL) {
    stopifnot(inherits(object, "turboglmm"), level > 0, level < 1)
    cox <- is_cox(object); if (compare == "oddsratio" && !is_binomial(object$family$family) && !identical(type, "survival")) stop(if (cox) "compare = \"oddsratio\" needs type = \"survival\"" else "compare = \"oddsratio\" needs a binary or binomial response", call. = FALSE)
    if (anyNA(object$internal$V)) stop("average effects need a fit with hessian = TRUE", call. = FALSE)
    if (any(object$smooth)) stop("average effects are not available for models with smooth terms; the function avg_comparisons() of marginaleffects can be used", call. = FALSE)
    data <- if (is.null(newdata)) model_data(object) else as.data.frame(newdata); n <- nrow(data)
    w <- if (is.null(weights)) rep(1, n) else as.numeric(weights); if (length(w) != n || anyNA(w) || any(w < 0) || sum(w) <= 0) stop(sprintf("'weights' must be %d nonnegative numbers", n), call. = FALSE)
    g <- if (is.null(by)) factor(rep("all", n)) else { v <- if (by %in% names(data)) data[[by]] else if (is.null(newdata)) original_data(object)[[by]]; if (is.null(v)) stop("no variable '", by, "' in the data", call. = FALSE); droplevels(as.factor(v)) }
    if (anyNA(g)) stop("'by' has missing values", call. = FALSE)
    if (cox && is.null(newdata)) { one <- cox_persons(object, data); data <- data[one, , drop = FALSE]; w <- w[one]; g <- droplevels(g[one]); n <- length(one); if (sum(w) <= 0) stop("the weights of the first rows of all persons are zero", call. = FALSE) }
    A <- t(vapply(levels(g), function(l) { a <- w * (g == l); a / sum(a) }, numeric(n))); if (nlevels(g) > 0L && !is.matrix(A)) A <- matrix(A, 1L)
    slope <- FALSE; sets <- list(data); lab <- "observed"
    if (!is.null(variable)) {
        if (length(variable) != 1L || !variable %in% names(data)) stop("'variable' must be the name of one variable in the data", call. = FALSE)
        if (!variable %in% unlist(lapply(c(list(object$spec$fixed, object$spec$ziformula, object$spec$dispformula), object$spec$strata), all.vars))) stop("'", variable, "' is not in the model", call. = FALSE)
        x <- data[[variable]]; if (is.character(x)) x <- factor(x)
        if (is.null(values)) values <- if (is.factor(x)) levels(droplevels(x)) else if (is.logical(x)) c(FALSE, TRUE) else if (all(x %in% 0:1)) 0:1 else NULL
        if (is.null(values)) {
            if (compare == "none") stop("'values' is needed for the numeric variable '", variable, "'", call. = FALSE)
            if (compare != "difference") stop("for the numeric variable '", variable, "', 'values' is needed to compute ratios", call. = FALSE)
            slope <- TRUE; h <- 1e-4 * max(stats::sd(x), 1e-8); shift <- function(s) { d <- data; d[[variable]] <- x + s * h; d }; sets <- list(shift(-1), shift(1))
        } else {
            if (compare != "none" && length(values) < 2L) stop("at least 2 values are needed for a comparison", call. = FALSE)
            sets <- lapply(values, function(v) { d <- data; d[[variable]] <- if (is.factor(x)) factor(rep(as.character(v), n), levels(x)) else rep(v, n); if (anyNA(d[[variable]])) stop("'", v, "' is not a level of '", variable, "'", call. = FALSE); d }); lab <- if (is.numeric(values)) format(values, trim = TRUE) else as.character(values)
        }
    }
    used <- if (cox) sort(unique(unlist(lapply(sets, cox_new_strata, object = object)))) # the same parameters for all sets
    m <- lapply(sets, function(d) if (cox) cox_function(object, d, marginal, times, type, used) else mean_function(object, d, marginal)); cats <- if (cox) times else m[[1L]]$categories; nc <- max(1L, length(cats)); nl <- nlevels(g)
    # averages: subgroup by category by set, as one vector
    avg <- function(par) unlist(lapply(m, function(f) as.numeric(A %*% matrix(f$mean(par), n))))
    k <- function(s) (s - 1L) * nl * nc + seq_len(nl * nc)
    link <- switch(compare, ratio = log, oddsratio = stats::qlogis, identity); par <- m[[1L]]$par
    target <- if (compare == "none") avg else if (slope) function(p) { a <- avg(p); (a[k(2L)] - a[k(1L)]) / (2 * h) } else function(p) { a <- link(avg(p)); unlist(lapply(seq_along(sets)[-1L], function(s) a[k(s)] - a[k(1L)])) }
    est <- target(par); of <- if (compare == "none") identity else if (slope) function(a) (a[k(2L)] - a[k(1L)]) / (2 * h) else function(a) { a <- link(a); unlist(lapply(seq_along(sets)[-1L], function(s) a[k(s)] - a[k(1L)])) }
    # derivatives of the averages: for the fixed effects from those with respect to the linear predictor, for the other parameters by differences
    a1 <- which(m[[1L]]$cond); a2 <- which(!m[[1L]]$cond); Ja <- matrix(0, length(avg(par)), length(par))
    if (length(a1)) Ja[, a1] <- do.call(rbind, lapply(m, function(f) { d <- matrix(f$slope(par), n); do.call(rbind, lapply(seq_len(ncol(d)), function(j) { a <- sweep(A, 2L, d[, j], "*"); if (cox) f$product(a, j) else as.matrix(a %*% f$X) })) }))
    if (length(a2)) Ja[, a2] <- num_jacobian(function(x) avg(replace(par, a2, x)), par[a2])
    J <- num_jacobian(of, avg(par)) %*% Ja; se <- sqrt(pmax(rowSums((J %*% m[[1L]]$V) * J), 0))
    df <- effect_df(object, variable); q <- stats::qt((1 + level) / 2, df); back <- if (compare %in% c("ratio", "oddsratio")) exp else identity
    ns <- if (compare == "none") length(sets) else if (slope) 1L else length(sets) - 1L
    out <- data.frame(row.names = seq_along(est))
    if (!is.null(variable)) out[[if (compare == "none") variable else "contrast"]] <- rep(if (compare == "none") lab else if (slope) paste("slope of", variable) else paste(lab[-1L], switch(compare, difference = "-", "/"), lab[1L]), each = nl * nc)
    if (!is.null(by)) out[[by]] <- rep(levels(g), nc * ns)
    if (!is.null(cats)) out[[if (cox) "time" else "category"]] <- rep(rep(cats, each = nl), ns)
    ci <- if (compare == "none") mean_limits(if (!cox) object$family$family else if (type == "events") "poisson" else "binomial", est, se, q) else list(back(est - q * se), back(est + q * se))
    out$estimate <- back(est); out$std.error <- se; out$conf.low <- ci[[1L]]; out$conf.high <- ci[[2L]]
    if (compare != "none") { z <- ifelse(se > 0, est / se, NA); out$statistic <- z; out$df <- df; out$p.value <- 2 * stats::pt(-abs(z), df) }
    structure(out, compare = compare, marginal = marginal, level = level, slope = slope, variable = variable, numeric = is.numeric(values), type = type, random = length(object$Sigma) > 0L, class = c("turboglmm_average", "data.frame"))
}
# Confidence limits of means: on the logit scale for probabilities and proportions and on the log scale for
# positive means, by the delta method, so that they are possible values. An estimate that is not inside this range
# itself, which can occur after the correction with balancing weights, has symmetric limits.
mean_limits <- function(name, est, se, q) {
    unit <- is_binomial(name) || name %in% c("beta", "ordbeta", "cumulative")
    if (!unit && name %in% c("gaussian", "t")) return(list(est - q * se, est + q * se))
    ok <- is.finite(est) & est > 0 & (!unit | est < 1); e <- ifelse(ok, est, 0.5)
    h <- if (unit) q * se / (e * (1 - e)) else q * se / e
    at <- function(d) ifelse(ok, if (unit) stats::plogis(stats::qlogis(e) + d) else e * exp(d), est + sign(d) * q * se)
    list(at(-h), at(h))
}
# Name of the averaged quantity: a probability for each category of an ordinal response, and a mean otherwise.
average_label <- function(x) {
    if (!is.null(k <- attr(x, "type"))) { v <- if (k == "events") "expected number of events" else "survival probability"; if (attr(x, "slope")) return(paste("Average slope of the", v))
        return(switch(attr(x, "compare"), none = paste("Average", v), difference = paste("Difference in the average", v), ratio = if (k == "events") "Ratio of average expected numbers of events" else "Ratio of average survival probabilities", oddsratio = "Odds ratio of average survival probabilities")) }
    p <- "category" %in% names(x)
    if (attr(x, "slope")) return(if (p) "Average slope of the probability of each category" else "Average slope of the mean")
    switch(attr(x, "compare"), none = if (p) "Average predicted probability" else "Average predicted mean", difference = if (p) "Average difference in probability" else "Average difference in the mean",
           ratio = if (p) "Ratio of average probabilities" else "Ratio of average means", oddsratio = "Odds ratio of average probabilities")
}
#' @export
print.turboglmm_average <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
    what <- average_label(x)
    cat(what, if (isFALSE(attr(x, "random"))) "" else if (attr(x, "marginal")) ", averaged over the random effects" else ", for random effects of zero", "\n\n", sep = "")
    d <- as.data.frame(x); class(d) <- "data.frame"; num <- setdiff(names(d)[vapply(d, is.numeric, TRUE)], c("p.value", "df", if (!is.null(attr(x, "type"))) "time", attr(x, "variable")))
    d[num] <- lapply(d[num], function(v) format(signif(v, digits - 1L), digits = digits - 1L)); if (!is.null(d$df)) d$df <- format(d$df, digits = digits); if (!is.null(d$p.value)) d$p.value <- format.pval(d$p.value, digits = 3L)
    print(d, row.names = FALSE); if (!is.null(z <- attr(x, "weighted"))) {
        e <- z$effective; if (length(z$means)) cat("\n", paste(strwrap(sprintf("The model was refitted with the means of the treatment%s in each cluster added, because clusters can differ in unmeasured ways that affect treatment and outcome (cluster_means = FALSE omits them).%s",
            if (length(z$means) > 1L) " and the covariates" else "", if (z$reduced) " The means of the covariates could not be estimated from these data." else ""), 90L), collapse = "\n"), "\n", sep = "")
        cat("\nCorrected with balancing weights; 'model.only' is the estimate without them.\n", if (!is.null(z$estimand)) paste0("Estimand of the weights: ", z$estimand, "\n"), if (!is.null(z$source)) paste0(paste(strwrap(z$source, 90L), collapse = "\n"), "\n"), if (z$over == "clusters") "Each cluster counts equally.\n",
            sprintf("Standard errors: %s, %d clusters (%s)\n", if (z$se == "robust") "cluster-robust, regarding the weights as known" else if (z$again) "jackknife, with the weights computed again" else "jackknife, regarding the weights as known", z$clusters, z$label),
            sprintf("Effective numbers for %s = %s: %.0f of %d observations, %.1f clusters\n", attr(x, "variable"), e$value, e$effective, as.integer(e$observations), e$effective.clusters), sep = "") }
    cat(sprintf("\n%g%% confidence intervals%s\n", 100 * attr(x, "level"), if (attr(x, "compare") %in% c("ratio", "oddsratio")) "; standard errors are for the logarithm" else "")); invisible(x)
}

# The variables of the model for the rows used in the fit.
model_data <- function(object) {
    v <- unique(unlist(lapply(list(object$spec$fixed, object$spec$ziformula, object$spec$dispformula), all.vars))); fr <- object$frame
    if (all(v[v %in% unlist(lapply(object$xterms, all.vars))] %in% names(fr)) && all(all.vars(stats::delete.response(object$xterms)) %in% names(fr))) return(as.data.frame(fr))
    d <- original_data(object); if (is.null(d)) stop("the data of the fit could not be found; use 'newdata'", call. = FALSE)
    d
}
# All variables of the data given to turboglmm(), for the rows used in the fit; NULL if they cannot be found.
original_data <- function(object) {
    d <- if (inherits(object, "svyglmm")) object$survey$design$variables else tryCatch(as.data.frame(eval(object$call$data, environment(object$formula))), error = function(e) NULL); i <- match(rownames(object$frame), rownames(d))
    if (is.null(d) || !ncol(d) || anyNA(i)) NULL else d[i, , drop = FALSE]
}
# Smallest degrees of freedom among the coefficients that involve the variable.
effect_df <- function(object, variable) {
    b <- object$coefficients; ok <- names(b)[!is.na(b)]; if (!length(ok)) return(Inf); d <- coef_df(object, diag(length(ok)))
    if (is.null(variable)) return(min(d)); M <- model_of(object)$model; tl <- attr(M$fx$terms, "factors"); asg <- attr(M$fx$X, "assign")[match(ok, colnames(M$fx$X))]
    if (!length(tl)) return(Inf); inv <- vapply(rownames(tl), function(r) variable %in% all.vars(str2lang(r)), TRUE); use <- which(colSums(tl[inv, , drop = FALSE] > 0) > 0); k <- asg %in% use
    if (any(k)) min(d[k]) else Inf
}
# Mean of the response at the rows of `data` as a function of all parameters, with their
# estimates and joint covariance matrix.
mean_function <- function(object, data, marginal) {
    d <- predict.turboglmm(object, data, marginal = TRUE, design = TRUE); marginal_function(object, d$X, d$off, d$Z, d$Xd, d$Xz, "response", marginal)
}
