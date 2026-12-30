#' Tests of proportional hazards and proportional odds
#'
#' A Cox model assumes that each hazard ratio is the same at all times, and a cumulative model for an ordinal response with the logit link assumes that each odds ratio is the same at all
#' thresholds between the categories. `test_proportional()` tests these assumptions for each term of the model and for all terms together. `plot()` shows how the estimated coefficients change with time or between the thresholds.
#'
#' @section Cox models:
#' The coefficient of a covariate is allowed to change with a function of time, given by `transform`, and the hypothesis is that it does not change. The score test is used, which needs only the
#' fitted model. Without random effects, the results are those of `survival::cox.zph()`. With random effects, the test also accounts for the estimation of the random effects, their variances, and the baseline hazard.
#' The variances are estimated by maximum likelihood for the test.
#'
#' The curves in the plot are natural cubic splines of the transformed time with up to four parameters, estimated for one coefficient at a time while the others are constant. They are obtained
#' by one step of Newton's method from the fitted model, so they are approximate if a coefficient changes strongly.
#'
#' The assumption refers to hazard ratios between persons of the same group. If the hazards are proportional within the groups, the hazard ratio averaged over the groups moves toward 1 over time, because persons in groups with a high hazard have their events earlier.
#' A test that ignores the random effects therefore rejects a true assumption too often. In simulations with 10 to 150 groups and 200 to 650 events, `test_proportional()` rejected a true assumption in 4 to 6% of samples at the 5% level, and the test without random effects in 7 to 36%.
#' @section Ordinal models:
#' As in the Brant test described by Liu et al. (2023), the test compares coefficients from separate logistic regressions.
#' For each threshold, a binary model with the same covariates and random effects is fitted to the outcome "above this category". If the cumulative model is correct,
#' the coefficients of all of these models are equal. Their joint covariance matrix is estimated from the contributions of the clusters to the score functions,
#' as in [cluster_robust()], because the binary outcomes of one observation are dependent. The test is Hotelling's test for the differences between the
#' thresholds, with an F distribution whose denominator degrees of freedom are the number of clusters minus the number of differences.
#'
#' In simulations with 12 to 200 groups and five categories, the test at the 5% level usually rejected a true assumption in 4 to 7% of samples. The proportion was up to 9% with 12 groups or with categories that contain few observations.
#' @section Interpretation:
#' A test with a large p-value does not show that the assumption is correct, particularly with few events or clusters. In large data sets, differences that do not matter for the application can be significant. The
#' plot should therefore be considered as well.
#' @param object A model fitted by [turboglmm()] with a `Surv()` response or with `family = cumulative()`.
#' @param cluster For ordinal models, the independent clusters, as in [cluster_robust()]. The default is the grouping variable of the random effects with the fewest levels. In a model without random effects, each row is a cluster.
#'   With crossed random effects, each level of each grouping factor must occur in just one cluster. For example, if pupils rate several teachers,
#'   `cluster = ~ school` can be used if each pupil and each teacher belongs to only one school. Without independent clusters the test is unavailable.
#' @param transform For Cox models, the function of time with which the coefficients may change: `"km"` (one minus the Kaplan-Meier estimate for all rows), `"identity"`, `"log"`, or a function of a vector of times.
#' @param level Confidence level of the intervals in the plot.
#' @param x Result of `test_proportional()`.
#' @param ... Not used.
#' @return A data frame of class `turboglmm_proportional` with one row for each term and one for all terms together. The attribute `"estimates"` contains
#'   the coefficients at each event time (at most 200) or threshold, with standard errors and confidence limits, and the attribute `"common"` contains the estimates under the assumption.
#' @references Liu, A., He, H., Tu, X. M., and Tang, W. (2023). On testing proportional odds assumptions for proportional odds models. *General Psychiatry*, 36, e101048. \doi{10.1136/gpsych-2023-101048}
#' @seealso [survival::cox.zph()] for Cox models without random effects, [turboglmm()] for Cox models, [turboglmm_families] for cumulative models, `vignette("ordinal")`, and `vignette("cox-models")`.
#' @examplesIf requireNamespace("survival", quietly = TRUE)
#' library(survival)
#' fit <- turboglmm(Surv(tstart, tstop, status) ~ treat + age + (1 | id), cgd, id = id)
#' (result <- test_proportional(fit))
#' plot(result)
#'
#' set.seed(1)
#' d <- data.frame(id = gl(60, 5), treated = rep(0:1, each = 5))
#' latent <- 0.8 * d$treated + rnorm(60)[d$id] + rlogis(300)
#' d$rating <- cut(latent, c(-Inf, -1, 0.5, 2, Inf), c("poor", "fair", "good", "excellent"),
#'                 ordered_result = TRUE)
#' fit <- turboglmm(rating ~ treated + (1 | id), d, cumulative())
#' test_proportional(fit)
#' @export
test_proportional <- function(object, cluster = NULL, transform = "km", level = 0.95) {
    stopifnot(inherits(object, "turboglmm"), level > 0, level < 1); no_survey(object, "test_proportional()"); if (is_cox(object)) { if (!is.null(cluster)) stop("'cluster' is for ordinal models", call. = FALSE); return(proportional_hazards(object, transform, level)) }
    if (object$family$family != "cumulative") stop("test_proportional() is for Cox models and for ordinal models with family = cumulative()", call. = FALSE)
    no_iterative(object, "test_proportional()"); if (any(object$smooth)) stop("test_proportional() is not available with smooth terms", call. = FALSE); if (!any(!is.na(object$coefficients))) stop("the model has no fixed effects", call. = FALSE)
    t <- threshold_fits(object, cluster); ok <- !vapply(t$fits, is.null, TRUE); lab <- paste("above", t$levels[-length(t$levels)])
    if (sum(ok) < 2L) stop("the coefficients could not be estimated for at least two thresholds, because the categories have too few observations", call. = FALSE)
    if (any(!ok)) message(sprintf("the coefficients could not be estimated for the threshold%s %s and %s omitted; %s has only %s observations on one side", if (sum(!ok) > 1L) "s" else "", paste0("'", lab[!ok], "'", collapse = ", "), if (sum(!ok) > 1L) "are" else "is", if (sum(!ok) > 1L) "each of them" else "it", paste(t$count[!ok], collapse = ", ")))
    fx <- engine_of(object)$model$fx; asg <- attr(fx$X, "assign")[match(t$names, colnames(fx$X))]; tl <- attr(fx$terms, "term.labels"); group <- if (length(asg) == length(t$names) && !anyNA(asg) && all(asg > 0L)) tl[asg] else t$names
    rows <- lapply(unique(group), function(g) which(group == g)); names(rows) <- unique(group); if (length(rows) > 1L) rows[["all terms"]] <- seq_along(t$names)
    a <- do.call(rbind, lapply(rows, function(u) equal_test(t, u))); out <- data.frame("F value" = a[, 1L], df1 = a[, 2L], df2 = a[, 3L], p.value = a[, 4L], row.names = names(rows), check.names = FALSE)
    q <- stats::qnorm((1 + level) / 2); est <- do.call(rbind, lapply(which(ok), function(k) { f <- t$fits[[k]]; data.frame(coefficient = t$names, threshold = lab[k], estimate = unname(f$b), std.error = unname(f$se), conf.low = unname(f$b - q * f$se), conf.high = unname(f$b + q * f$se)) }))
    structure(out, estimates = est, common = object$coefficients[t$names], clusters = t$clusters, link = object$family$link, level = level, class = c("turboglmm_proportional", "data.frame"))
}
#' @rdname test_proportional
#' @export
print.turboglmm_proportional <- function(x, ...) {
    if (identical(attr(x, "type"), "hazards")) return(print_hazards(x))
    logit <- attr(x, "link") == "logit"; cat(if (logit) "Test of proportional odds" else "Test of equal coefficients at all thresholds", "\n\n", sep = ""); d <- as.data.frame(x); class(d) <- "data.frame"; p <- d$p.value; d[["F value"]] <- format(signif(d[["F value"]], 4L), digits = 4L); d$p.value <- format.pval(p, digits = 3L); print(d)
    e <- attr(x, "estimates"); k <- unique(e$threshold); b <- unique(e$coefficient); one <- function(v, h) matrix(e[[v]], length(b), length(k), dimnames = list(b, k))
    cat("\nCoefficients", if (logit) " (log odds ratios)", ", with standard errors in parentheses\n", sep = ""); tab <- cbind(common = format(round(attr(x, "common"), 2L), nsmall = 2L), matrix(sprintf("%.2f (%.2f)", one("estimate"), one("std.error")), length(b), dimnames = list(NULL, k))); rownames(tab) <- b; print(noquote(tab), right = TRUE); invisible(x)
}
#' @rdname test_proportional
#' @export
plot.turboglmm_proportional <- function(x, ...) {
    if (identical(attr(x, "type"), "hazards")) return(plot_hazards(x))
    e <- attr(x, "estimates"); e$threshold <- factor(e$threshold, unique(e$threshold)); e$coefficient <- factor(e$coefficient, unique(e$coefficient)); common <- data.frame(coefficient = factor(names(attr(x, "common")), levels(e$coefficient)), estimate = unname(attr(x, "common")))
    ggplot2::ggplot(e, ggplot2::aes(.data$threshold, .data$estimate)) + ggplot2::geom_hline(ggplot2::aes(yintercept = .data$estimate, linetype = "Common estimate"), data = common, color = plot_colors[2L], linewidth = 0.7) + ggplot2::geom_linerange(ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high), color = plot_colors[1L], linewidth = 0.8) +
        ggplot2::geom_point(color = plot_colors[1L], size = 2.4) + (if (nlevels(e$coefficient) > 1L) ggplot2::facet_wrap(~ coefficient, scales = "free_y")) + ggplot2::scale_linetype_manual(name = NULL, values = "dashed") +
        ggplot2::labs(x = "Response", y = paste0(if (attr(x, "link") == "logit") "Log odds ratio" else "Coefficient", if (nlevels(e$coefficient) == 1L) sprintf(" (%s)", levels(e$coefficient)))) + plot_theme()
}

# Estimates of the coefficients of a cumulative model from the binary outcomes "above category k" with the same random effects, and their joint covariance matrix.
# If the cumulative model is correct, each binary outcome follows a mixed model with the same coefficients and random-effects distribution.
threshold_fits <- function(object, cluster = NULL) {
    M <- engine_of(object)$model; y <- as.integer(M$resp$y); lev <- M$resp$levels; K <- length(lev); w <- used_rows(M$resp); reverse <- object$family$link == "cloglog"
    if (reverse && any(M$offset != 0)) stop("the test is not available for the link \"cloglog\" with an offset", call. = FALSE)
    id <- if (is.null(cluster) && !length(M$terms)) factor(seq_len(object$nobs)) else cluster_ids(object, cluster)$f; m <- nlevels(id); b <- names(object$coefficients)[!is.na(object$coefficients)]
    spec <- object$spec; spec$family <- resolve_family(stats::binomial(object$family$link), baseenv()); if (attr(stats::terms(spec$fixed), "intercept") == 0L) spec$fixed <- stats::update(spec$fixed, ~ . + 1)
    ctl <- object$control; ctl$hessian <- TRUE
    one <- function(k) { # P(Y <= k) = F(c_k - eta), so that the coefficients of "at most k" have the opposite sign; F is symmetric for the other links
        frame <- object$frame; frame[[1L]] <- if (reverse) as.integer(y <= k) else as.integer(y > k)
        f <- tryCatch(suppressMessages(suppressWarnings(fit_model(build_model(spec, frame), spec, frame, object$call, object$formula, FALSE, if (length(M$terms)) object$nAGQ else 1L, NULL, ctl))), error = function(e) NULL)
        if (is.null(f) || !f$fit$converged || anyNA(f$internal$V) || !all(b %in% names(f$coefficients)[!is.na(f$coefficients)])) return(NULL)
        e <- engine_of(f); it <- f$internal; gh <- gauss_hermite(f$nAGQ); engine_set_state_cpp(e$ptr, it$u, it$beta); s <- engine_scores_cpp(e$ptr, c(it$beta, it$theta, it$aux), gh$node, log(gh$weight), as.integer(id)[e$model$perm] - 1L, m)
        i <- match(b, rownames(f$vcov)[f$part == "cond"]); sign <- if (reverse) -1 else 1; inf <- sign * as.matrix(s %*% it$V %*% t(it$map))[, which(f$part == "cond")[i], drop = FALSE]
        X <- M$fx$X[w, b, drop = FALSE]; if (any(sqrt(diag(f$vcov)[f$part == "cond"][i]) * apply(X, 2L, stats::sd) > 10)) return(NULL) # an infinite estimate, because a value of a covariate has no observations on one side
        list(b = sign * f$coefficients[b], se = sqrt(diag(f$vcov)[f$part == "cond"][i]), influence = inf)
    }
    fits <- lapply(seq_len(K - 1L), one); list(fits = fits, names = b, clusters = m, levels = lev, count = vapply(seq_len(K - 1L), function(k) min(sum(y[w] > k), sum(y[w] <= k)), 1L))
}
# Hotelling's test that the coefficients `use` are equal at all thresholds
equal_test <- function(t, use) {
    ok <- which(!vapply(t$fits, is.null, TRUE)); r <- length(ok); if (r < 2L) return(c(NA, NA, NA, NA)); B <- unlist(lapply(t$fits[ok], function(f) f$b[use])); I <- do.call(cbind, lapply(t$fits[ok], function(f) f$influence[, use, drop = FALSE])); p <- length(use)
    C <- kronecker(cbind(-1, diag(r - 1L)), diag(p)); D <- I %*% t(C); m <- t$clusters; q <- ncol(D); if (m <= q + 1L) return(c(NA, q, m - q, NA)); V <- m / (m - 1) * crossprod(sweep(D, 2L, colMeans(D))); d <- as.numeric(C %*% B)
    T2 <- tryCatch(sum(d * solve(V, d)), error = function(e) NA); F <- (m - q) / (q * (m - 1)) * T2; c(F, q, m - q, stats::pf(F, q, m - q, lower.tail = FALSE))
}
