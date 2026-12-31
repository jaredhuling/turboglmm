# Plots. Every function returns ggplot2 objects, so that labels, themes, and layers can be changed afterwards. ggplot2 is loaded only when a plot is requested.

plot_colors <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000")
plot_theme <- function() ggplot2::theme_bw() + ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), strip.background = ggplot2::element_rect(fill = "gray95", color = NA), legend.position = "bottom")
color_scale <- function(name, k) if (k <= length(plot_colors)) ggplot2::scale_color_manual(name = name, values = plot_colors[seq_len(k)]) else ggplot2::scale_color_viridis_d(name = name, end = 0.9)
# Points in the style of the package, with changes given by the user.
plot_points <- function(mapping = NULL, data = NULL, n = 1L, dots = list()) do.call(ggplot2::geom_point, utils::modifyList(list(mapping = mapping, data = data, color = plot_colors[1L], size = 1.4, alpha = if (n > 500L) 0.35 else 0.7), dots))
normal_quantiles <- function(v) stats::qnorm(stats::ppoints(length(v)))[rank(v, ties.method = "first")]

#' Diagnostic plots
#'
#' For a fitted model, the plots show (1) quantile residuals against fitted values with a smooth trend, (2) a normal
#' quantile plot of these residuals, and (3) normal quantile plots of the predicted random effects with 95%
#' intervals. For the result of [influence()], the plot shows Cook's distance for each group.
#'
#' Quantile residuals approximately follow a standard normal distribution for each family if the model is correct,
#' so the first two plots can be read in the same way for binary, count, and continuous responses. The trend in the first plot should be near zero.
#' The residuals are conditional on the predicted random effects, which reduces their variance when groups are small.
#' For ordinal models, the first plot uses the linear predictor. The random part of the residuals for discrete responses is generated with a fixed seed.
#'
#' The plots are ggplot2 objects, and themes, labels, and layers can be added to them. If there are several plots, the result is a list that is
#' printed on one page. Its elements are single plots, for example `plot(fit)$residuals + ggplot2::theme_minimal()`. In a loop or a function, the result
#' needs `print()`, as for other ggplot2 objects.
#' @param x A fitted model or the result of `influence()`.
#' @param which Numbers of the plots.
#' @param n Number of groups to label.
#' @param ... Arguments of [ggplot2::geom_point()], for example `size = 3`.
#' @return A ggplot2 object, or a list of class `turboglmm_plots` if there are several plots.
#' @seealso [plot_groups()] for the fitted curves of single groups.
#' @examples
#' set.seed(3)
#' d <- data.frame(id = factor(rep(1:30, each = 8)), x = rnorm(240))
#' d$y <- rpois(240, exp(0.3 * d$x + 0.5 * rnorm(30)[d$id]))
#' fit <- turboglmm(y ~ x + (1 | id), d, poisson)
#' plot(fit)
#' plot(fit, which = 1) + ggplot2::labs(title = "Number of visits")
#' @export
plot.turboglmm <- function(x, which = 1:3, ...) {
    ordinal <- x$family$family == "cumulative"; dots <- list(...); out <- list()
    if (any(which %in% 1:2) && !ordinal && (is_count(x$family$family) || is_binomial(x$family$family)) && !is_whole(row_info(x))) {
        message("the residuals are not shown, because quantile residuals need whole numbers in the response"); which <- setdiff(which, 1:2) }
    r <- if (any(which %in% 1:2)) with_seed(1L, as.numeric(stats::na.omit(residuals.turboglmm(x, "quantile"))))
    if (1L %in% which) {
        d <- data.frame(fitted = if (ordinal) x$linear.predictors else as.numeric(stats::na.omit(fitted.turboglmm(x))), residual = r)
        out$residuals <- ggplot2::ggplot(d, ggplot2::aes(.data$fitted, .data$residual)) + ggplot2::geom_hline(yintercept = 0, color = "gray60") + plot_points(n = nrow(d), dots = dots) +
            ggplot2::geom_line(data = stats::setNames(as.data.frame(stats::lowess(d$fitted, d$residual)), names(d)), color = "gray20", linewidth = 0.8) +
            ggplot2::labs(title = "Residuals and fitted values", x = if (ordinal) "Linear predictor" else "Fitted value", y = "Quantile residual") + plot_theme()
    }
    if (2L %in% which) {
        d <- data.frame(normal = normal_quantiles(r), residual = r)
        out$quantiles <- ggplot2::ggplot(d, ggplot2::aes(.data$normal, .data$residual)) + ggplot2::geom_abline(slope = 1, intercept = 0, color = "gray60") + plot_points(n = nrow(d), dots = dots) +
            ggplot2::labs(title = "Distribution of the residuals", x = "Normal quantile", y = "Quantile residual") + plot_theme()
    }
    if (3L %in% which) out <- c(out, ranef_plots(x, dots))
    if (!length(out)) stop("there is nothing to plot", call. = FALSE)
    if (length(out) == 1L) out[[1L]] else structure(out, class = "turboglmm_plots")
}
# Normal quantile plots of the predicted random effects, one for each term and coefficient whose variance is not zero.
ranef_plots <- function(x, dots) {
    terms <- do.call(c, lapply(which(!x$smooth), function(i) lapply(seq_len(ncol(x$ranef[[i]])), function(k) c(i, k))))
    zero <- vapply(terms, function(t) { S <- x$Sigma[[t[1L]]]; k <- min(t[2L], nrow(S)); S[k, k] < 1e-8 * max(1, mean(x$linear.predictors^2)) }, TRUE)
    if (any(zero)) { message("not shown, because the estimated variance is zero: ", paste(unique(names(x$ranef)[vapply(terms[zero], `[`, 1L, 1L)]), collapse = ", ")); terms <- terms[!zero] }
    out <- lapply(terms, function(t) {
        b <- x$ranef[[t[1L]]][, t[2L]]; v <- x$condvar[[t[1L]]]
        s <- if (is.null(v)) rep(0, length(b)) else sqrt(pmax(if (length(dim(v)) == 3L) v[t[2L], t[2L], ] else as.numeric(v), 0)); s[!is.finite(s)] <- 0
        d <- data.frame(level = rownames(x$ranef[[t[1L]]]), normal = normal_quantiles(b), estimate = b, lower = b - 1.96 * s, upper = b + 1.96 * s, row.names = NULL)
        ggplot2::ggplot(d, ggplot2::aes(.data$normal, .data$estimate)) + ggplot2::geom_linerange(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), color = "gray60", alpha = 0.6) +
            (if (length(b) > 2L && stats::sd(b) > 0) ggplot2::geom_abline(slope = stats::sd(b), intercept = mean(b), color = "gray60")) + plot_points(n = length(b), dots = dots) +
            ggplot2::labs(title = paste0("Random effects: ", names(x$ranef)[t[1L]], ", ", colnames(x$ranef[[t[1L]]])[t[2L]]), x = "Normal quantile", y = "Predicted value") + plot_theme()
    })
    names(out) <- vapply(terms, function(t) paste0("ranef.", names(x$ranef)[t[1L]], ".", colnames(x$ranef[[t[1L]]])[t[2L]]), ""); out
}
#' @export
print.turboglmm_plots <- function(x, ...) {
    k <- length(x); size <- if (k <= 2L) c(1L, k) else if (k <= 4L) c(2L, 2L) else grDevices::n2mfrow(k)
    grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = grid::grid.layout(size[1L], size[2L]))); on.exit(grid::popViewport())
    for (i in seq_len(k)) print(x[[i]], vp = grid::viewport(layout.pos.row = (i - 1L) %/% size[2L] + 1L, layout.pos.col = (i - 1L) %% size[2L] + 1L))
    invisible(x)
}
#' @rdname plot.turboglmm
#' @export
plot.turboglmm_influence <- function(x, n = 3L, ...) {
    v <- x$cooks.distance; m <- length(v); d <- data.frame(position = seq_len(m), group = names(v), distance = unname(v)); top <- utils::head(order(-v, na.last = NA), n)
    at <- if (m <= 20L) seq_len(m) else unique(round(pretty(seq_len(m)))); at <- at[at >= 1 & at <= m]
    ggplot2::ggplot(d, ggplot2::aes(.data$position, .data$distance)) + ggplot2::geom_linerange(ggplot2::aes(ymin = 0, ymax = .data$distance), color = "gray60", na.rm = TRUE) + plot_points(dots = utils::modifyList(list(size = 2, alpha = 1, na.rm = TRUE), list(...))) +
        (if (m > 20L && length(top)) ggplot2::geom_text(ggplot2::aes(label = .data$group), data = d[top, ], vjust = -0.8, size = 3, color = "gray20")) +
        ggplot2::scale_x_continuous(breaks = at, labels = d$group[at]) + ggplot2::scale_y_continuous(expand = ggplot2::expansion(c(0, 0.1))) +
        ggplot2::labs(title = "Change of the fixed effects without each group", x = x$group, y = "Cook's distance") + plot_theme()
}

#' Plot the fitted curves of single groups
#'
#' Shows how the fitted mean of single groups, such as patients or schools, depends on a covariate, together with the observations of these groups. One panel is drawn for each group.
#'
#' The solid line is the prediction for the group, and the dashed line is the prediction for random effects of zero, as with `re.form = NA` in [predict.turboglmm()]. The difference between
#' the lines is therefore the estimated deviation of the group from the fixed effects. A line covers the values of the covariate that were observed in the group.
#'
#' The remaining covariates have the values of the group. If a covariate varies within the group, its mean is used if it is numeric and its most frequent value otherwise, so
#' the observations can differ from the line for reasons other than random variation. For binomial responses, the points are proportions.
#'
#' The result is a ggplot2 object, and labels, scales, themes, and layers can be added to it.
#' @param object A fitted model with random effects.
#' @param x Name of the numeric covariate on the horizontal axis.
#' @param groups The groups to show, as names of levels in quotation marks, or their number. With a number, the groups are ordered by the average deviation of their
#'   linear predictor from the fixed effects, and evenly spaced positions of this order are selected, from the smallest to the largest.
#' @param factor Name of the grouping factor, for models with more than one.
#' @param interval If `TRUE`, confidence limits for the mean of each group are shown.
#' @param level Level of the confidence limits.
#' @param points If `TRUE`, the observations are shown.
#' @param n Number of values of the covariate at which the lines are computed.
#' @param ... Arguments of [ggplot2::geom_point()] for the observations.
#' @return A ggplot2 object.
#' @seealso [plot.turboglmm()] for diagnostic plots, [smooth_estimates()] for smooth terms.
#' @examples
#' data(Orthodont, package = "nlme")
#' fit <- turboglmm(distance ~ age * Sex + (1 + age | Subject), as.data.frame(Orthodont))
#' plot_groups(fit, "age")
#' plot_groups(fit, "age", groups = c("M10", "F10"), interval = TRUE) +
#'   ggplot2::labs(x = "Age (years)", y = "Distance (mm)") + ggplot2::theme_minimal()
#' @export
plot_groups <- function(object, x, groups = 6L, factor = NULL, interval = FALSE, level = 0.95, points = TRUE, n = 100L, ...) {
    if (!inherits(object, "turboglmm")) stop("'object' must be a model fitted by turboglmm()", call. = FALSE)
    if (object$family$family == "cumulative") stop("plot_groups() is not available for ordinal responses", call. = FALSE)
    bars <- Filter(function(b) term_part(b) == "cond", object$spec$bars); label <- vapply(bars, `[[`, "", "name"); if (!length(bars)) stop("the model has no random effects", call. = FALSE)
    if (is.null(factor)) factor <- label[order(vapply(bars, function(b) is_mm(b$group), TRUE))[1L]]; if (length(factor) != 1L || !factor %in% label) stop("'factor' must be one of the grouping factors: ", paste(unique(label), collapse = ", "), call. = FALSE)
    data <- original_data(object); if (is.null(data)) data <- as.data.frame(object$frame)
    if (missing(x) || !is.character(x) || length(x) != 1L) stop("'x' must be the name of a covariate, for example \"time\"", call. = FALSE)
    used <- unique(c(all.vars(object$spec$fixed), unlist(lapply(bars, function(b) c(all.vars(b$lhs), all.vars(b$group)))), all.vars(object$spec$ziformula), all.vars(object$spec$dispformula), unlist(lapply(object$spec$smooths, all.vars)), all.vars(object$call$offset)))
    used <- intersect(used, names(data)); if (!x %in% used) stop("'", x, "' is not a variable of the model", call. = FALSE); if (!is.numeric(data[[x]])) stop("'", x, "' is not numeric", call. = FALSE)
    if (is_mm(bars[[match(factor, label)]]$group)) stop("plot_groups() is not available for mm(), because a row can belong to several levels", call. = FALSE)
    bar <- bars[[match(factor, label)]]; f <- group_factor(bar$group, data, bar$env); i <- row_info(object)
    if (is.numeric(groups)) {
        if (length(groups) != 1L || is.na(groups) || groups < 1) stop("'groups' must be one positive number, or the names of levels as text, for example c(\"1\", \"24\")", call. = FALSE)
        shift <- tapply(object$linear.predictors - as.numeric(stats::na.omit(predict.turboglmm(object, type = "link", re.form = NA))), f, mean); groups <- names(shift)[order(shift)][unique(round(seq(1, length(shift), length.out = min(groups, length(shift)))))]
    }
    groups <- as.character(groups); if (length(bad <- setdiff(groups, levels(f)))) stop("not a level of '", factor, "': ", paste(bad, collapse = ", "), call. = FALSE)
    common <- function(v) if (is.numeric(v)) mean(v) else { u <- unique(v); u[which.max(tabulate(match(v, u)))] }
    ids <- setdiff(intersect(unlist(lapply(bars, function(b) all.vars(b$group))), used), x) # the other grouping variables have the most frequent combination of values
    lines <- lapply(groups, function(g) {
        d <- data[f == g, used, drop = FALSE]; r <- range(d[[x]]); if (r[1L] == r[2L]) r <- range(data[[x]])
        own <- if (length(ids)) do.call(paste, c(lapply(d[ids], function(v) if (length(dim(v))) apply(as.matrix(v), 1L, paste, collapse = " ") else as.character(v)), sep = "\r")) else character(nrow(d))
        nd <- d[rep(match(names(which.max(table(own))), own), n), , drop = FALSE]; for (v in setdiff(used, ids)) if (length(unique(d[[v]])) > 1L) nd[[v]] <- rep(common(d[[v]]), n); nd[[x]] <- seq(r[1L], r[2L], length.out = n); rownames(nd) <- NULL; nd
    })
    nd <- do.call(rbind, lines); panel <- function(g) base::factor(g, groups, paste0(factor, ": ", groups)); own <- predict.turboglmm(object, nd, interval = if (interval) "confidence" else "none", level = level); kind <- c("Group", "Random effects of zero")
    d <- data.frame(group = panel(rep(groups, each = n)), x = nd[[x]], own = if (interval) own[, "fit"] else as.numeric(own), zero = as.numeric(predict.turboglmm(object, nd, re.form = NA)))
    if (interval) { d$lower <- own[, "lwr"]; d$upper <- own[, "upr"] }
    s <- f %in% groups; obs <- data.frame(group = panel(as.character(f[s])), x = data[[x]][s], y = (if (is_binomial(object$family$family)) i$y / i$size else i$y)[s])
    ggplot2::ggplot(d, ggplot2::aes(.data$x)) + (if (interval) ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), fill = plot_colors[1L], alpha = 0.2)) +
        (if (points) do.call(ggplot2::geom_point, utils::modifyList(list(mapping = ggplot2::aes(y = .data$y), data = obs, size = 1.4, color = "gray35"), list(...)))) +
        ggplot2::geom_line(ggplot2::aes(y = .data$zero, linetype = kind[2L]), color = "gray35") + ggplot2::geom_line(ggplot2::aes(y = .data$own, linetype = kind[1L]), color = plot_colors[1L], linewidth = 0.8) +
        ggplot2::scale_linetype_manual(name = NULL, values = stats::setNames(c("solid", "22"), kind), breaks = kind) + ggplot2::facet_wrap(~ group) +
        ggplot2::guides(linetype = ggplot2::guide_legend(override.aes = list(color = c(plot_colors[1L], "gray35")))) + ggplot2::labs(x = x, y = response_label(object)) + plot_theme()
}
response_label <- function(object) if (is_binomial(object$family$family)) (if (all(row_info(object)$size == 1)) "Probability" else "Proportion") else deparse1(object$formula[[2L]])

#' @rdname smooth_terms
#' @param x Result of `smooth_estimates()`.
#' @param ... Not used.
#' @export
plot.turboglmm_smooth <- function(x, ...) {
    d <- as.data.frame(x); class(d) <- "data.frame"; d$group <- if (is.null(d$group)) NA_character_ else as.character(d$group); d$smooth <- factor(d$smooth, unique(d$smooth)); own <- is.na(d$group); v <- unique(d$variable); m <- length(unique(d$group[!own]))
    ggplot2::ggplot(d, ggplot2::aes(.data$value, .data$estimate)) + (if (any(own) || m == 1L) ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), data = if (m == 1L) d else d[own, ], fill = plot_colors[1L], alpha = 0.2)) +
        (if (!all(own)) ggplot2::geom_line(ggplot2::aes(group = .data$group), data = d[!own, ], color = plot_colors[1L], alpha = if (m > 10L) 0.4 else 0.8)) + (if (any(own)) ggplot2::geom_line(data = d[own, ], color = plot_colors[1L], linewidth = 0.8)) +
        (if (nlevels(d$smooth) > 1L) ggplot2::facet_wrap(~ smooth, scales = if (length(v) > 1L) "free_x" else "fixed")) +
        ggplot2::labs(x = if (length(v) == 1L) v else "Value of the covariate", y = if (nlevels(d$smooth) == 1L) levels(d$smooth) else "Smooth term") + plot_theme()
}

#' @rdname average_effects
#' @param x Result of `average_predictions()` or `average_effects()`.
#' @export
plot.turboglmm_average <- function(x, ...) {
    if (!is.null(attr(x, "type")) && length(unique(x$time)) > 2L) return(plot_over_time(x))
    compare <- attr(x, "compare"); v <- attr(x, "variable"); d <- as.data.frame(x); class(d) <- "data.frame"; means <- compare == "none"
    main <- if (!means) "contrast" else if (!is.null(v)) v else NULL; rest <- setdiff(names(d)[seq_len(match("estimate", names(d)) - 1L)], c(main, "category", "model.only"))
    if (is.null(main) && length(rest)) { main <- rest[1L]; rest <- rest[-1L] } # averages by subgroup only
    # An ordinal response: the categories are on the axis. The values of the variable are colors, and a single contrast is named in the title of the axis.
    one_contrast <- if (!means && !is.null(d$contrast) && length(unique(d$contrast)) == 1L) unique(d$contrast); flip <- !means
    if (!is.null(d$category) && !length(rest)) {
        if (means && !is.null(main) && !(isTRUE(attr(x, "numeric")) && length(unique(d[[main]])) > 2L)) { rest <- main; main <- "category" }
        else if (length(one_contrast)) { main <- "category"; flip <- FALSE } else one_contrast <- NULL
    } else one_contrast <- NULL
    d$main <- if (is.null(main)) factor("All observations") else { a <- as.character(d[[main]]); if (means && isTRUE(attr(x, "numeric")) && length(unique(a)) > 2L) as.numeric(a) else factor(a, if (flip) rev(unique(a)) else unique(a)) } # the axes of effects are exchanged, so that the first contrast is at the top
    curve <- is.numeric(d$main); limits <- ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high); by <- if (length(rest)) rest[1L]; if (!is.null(by)) d$by <- factor(d[[by]], unique(d[[by]])); if (!is.null(d$category)) d$category <- factor(d$category, unique(d$category))
    side <- ggplot2::position_dodge(width = if (is.null(by)) 0 else 0.4); one <- if (is.null(by)) list(color = plot_colors[1L]) else list(); layer <- function(f, ...) do.call(f, c(list(...), one))
    p <- ggplot2::ggplot(d, if (is.null(by)) ggplot2::aes(.data$main, .data$estimate) else ggplot2::aes(.data$main, .data$estimate, color = .data$by, group = .data$by)) +
        (if (!means) ggplot2::geom_hline(yintercept = if (compare == "difference") 0 else 1, color = "gray60")) +
        (if (curve) list(if (is.null(by)) ggplot2::geom_ribbon(limits, fill = plot_colors[1L], alpha = 0.2) else ggplot2::geom_ribbon(limits, alpha = 0.1, linetype = 0), layer(ggplot2::geom_line, linewidth = 0.8))
         else list(layer(ggplot2::geom_linerange, mapping = limits, position = side, linewidth = 0.8), layer(ggplot2::geom_point, position = side, size = 2.4))) + (if (!is.null(by)) color_scale(by, nlevels(d$by))) + (if (!is.null(d$category) && !identical(main, "category")) ggplot2::facet_wrap(~ category)) +
        ggplot2::labs(x = if (!flip) main, y = paste0(average_label(x), if (length(one_contrast)) sprintf(" (%s)", one_contrast))) + plot_theme()
    p + (if (flip) ggplot2::coord_flip()) + (if (!means && compare != "difference") ggplot2::scale_y_log10())
}

# Averages from a Cox model at more than two times: step functions of time with pointwise confidence limits. The estimates are constant between the times
# in the table only if these include the event times, so that a line is drawn through the values otherwise.
plot_over_time <- function(x) {
    compare <- attr(x, "compare"); means <- compare == "none"; v <- if (means) attr(x, "variable") else "contrast"; d <- as.data.frame(x); class(d) <- "data.frame"; rest <- setdiff(names(d)[seq_len(match("estimate", names(d)) - 1L)], c(v, "time"))
    one <- !means && length(unique(d$contrast)) == 1L; by <- if (!is.null(v) && !one) v else if (length(rest)) rest[1L]; panel <- setdiff(rest, by); if (!is.null(by)) d$by <- factor(d[[by]], unique(d[[by]])); if (length(panel)) d$panel <- factor(d[[panel[1L]]], unique(d[[panel[1L]]]))
    limits <- ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high); p <- ggplot2::ggplot(d, if (is.null(by)) ggplot2::aes(.data$time, .data$estimate) else ggplot2::aes(.data$time, .data$estimate, color = .data$by, fill = .data$by)) +
        (if (!means) ggplot2::geom_hline(yintercept = if (compare == "difference") 0 else 1, color = "gray60")) + (if (is.null(by)) ggplot2::geom_ribbon(limits, fill = plot_colors[1L], alpha = 0.2) else ggplot2::geom_ribbon(limits, alpha = 0.12, linetype = 0, show.legend = FALSE)) +
        (if (is.null(by)) ggplot2::geom_line(linewidth = 0.8, color = plot_colors[1L]) else ggplot2::geom_line(linewidth = 0.8)) + (if (!is.null(by)) list(color_scale(by, nlevels(d$by)), ggplot2::scale_fill_manual(values = rep_len(plot_colors, nlevels(d$by)), guide = "none"))) + (if (length(panel)) ggplot2::facet_wrap(~ panel)) +
        ggplot2::labs(x = "Time", y = paste0(average_label(x), if (one) sprintf("\n(%s)", d$contrast[1L]))) + plot_theme()
    p + (if (means && attr(x, "type") == "survival") ggplot2::coord_cartesian(ylim = c(0, 1))) + (if (!means && compare != "difference") ggplot2::scale_y_log10())
}

#' @rdname power
#' @param x Result of `power()` for several designs.
#' @param xlab,ylab,ylim Labels and limits of the axes.
#' @export
plot.turboglmm_power <- function(x, xlab = NULL, ylab = "Power", ylim = c(0, 1), ...) {
    v <- attr(x, "varied"); if (!length(setdiff(v, "ddf"))) stop("a power curve needs power() with several values of 'groups', 'per_group', or 'icc'", call. = FALSE)
    lab <- c(groups = "Number of groups", per_group = "Observations in each group", icc = "Intraclass correlation", ddf = "Degrees of freedom"); by <- setdiff(v, v[1L]); if (length(by) > 1L) stop("plot() is available for at most two varying quantities", call. = FALSE)
    d <- as.data.frame(x); class(d) <- "data.frame"; d$key <- if (length(by)) factor(d[[by]]) else factor("all"); d$x <- d[[v[1L]]]; k <- nlevels(d$key); title <- if (length(by)) lab[[by]]
    kind <- c("With the effect", "Without the effect"); p <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$power, color = .data$key, shape = .data$key)) + ggplot2::geom_hline(yintercept = c(attr(x, "alpha"), 0.8), color = "gray80", linetype = 2) +
        ggplot2::geom_linerange(ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high), show.legend = FALSE)
    p <- if (is.null(d$false.positive)) p + ggplot2::geom_line(linewidth = 0.8) + ggplot2::geom_point(size = 2.2)
         else p + ggplot2::geom_line(ggplot2::aes(linetype = kind[1L]), linewidth = 0.8) + ggplot2::geom_point(size = 2.2) + ggplot2::geom_line(ggplot2::aes(y = .data$false.positive, linetype = kind[2L])) + ggplot2::geom_point(ggplot2::aes(y = .data$false.positive), size = 1.4) +
            ggplot2::scale_linetype_manual(name = "Rejections", values = stats::setNames(c("solid", "13"), kind))
    p + color_scale(title, k) + ggplot2::scale_shape_manual(name = title, values = rep_len(c(16, 17, 15, 18, 8, 4, 1), k)) + (if (!length(by)) ggplot2::guides(color = "none", shape = "none")) +
        ggplot2::coord_cartesian(ylim = ylim) + ggplot2::labs(x = if (is.null(xlab)) lab[[v[1L]]] else xlab, y = ylab) + plot_theme() + ggplot2::theme(legend.box = "vertical", legend.spacing.y = ggplot2::unit(0, "pt"))
}
utils::globalVariables(".data") # the data of a layer in ggplot2::aes()
