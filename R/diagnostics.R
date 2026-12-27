#' Influence of groups and observations
#'
#' `influence()` refits the model without each group and reports how much the estimates change. A single hospital,
#' school, or subject can determine an estimated effect when the number of groups is small, which neither
#' residuals nor standard errors reveal.
#'
#' Each refit starts from the estimates of the original fit and uses the same approximation of the likelihood. With `group = NULL`, groups are
#' the levels of the grouping factor with the fewest levels. Single observations can be left out
#' with `group = seq_len(nobs(model))`, which requires one fit per observation.
#'
#' Cook's distance is \eqn{(\hat\beta - \hat\beta_{(j)})^\top \hat V^{-1} (\hat\beta - \hat\beta_{(j)}) / p}, where
#' \eqn{\hat\beta_{(j)}} contains the \eqn{p} fixed effects estimated without group \eqn{j} and \eqn{\hat V} is the
#' covariance matrix of the original fit. The function of the same name for groups in *lme4* multiplies this value by \eqn{(m - p)/m} for \eqn{m} groups. `dfbeta()` returns the changes \eqn{\hat\beta_{(j)} - \hat\beta}, and `dfbetas()` divides
#' them by the standard errors of the original fit. If a coefficient cannot be estimated without a group,
#' its change and Cook's distance are missing.
#'
#' Without `group`, `cooks.distance()` applied to a fitted model returns a value for each observation, for which no refits are needed. It is
#' computed from the Pearson residual \eqn{r_i} and the leverage \eqn{h_i} as \eqn{r_i^2 h_i / \{p (1 - h_i)^2\}}, as in *lme4*, and
#' regards the variance parameters as known. `hatvalues()` returns the leverages, defined as the variance of the linear predictor,
#' including the random effects, multiplied by the weight of the observation in the last iteration. Their sum is the effective number of parameters.
#' @param model A fitted model, or for `cooks.distance()`, `dfbeta()`, and `dfbetas()` also the result of `influence()`.
#' @param group The groups to leave out, given as a one-sided formula such as `~ school` or as a vector with one element per observation used in the fit.
#' @param cores Number of processes used for the refits. Values above 1 have no effect on Windows.
#' @param ... Passed to `influence()` if `group` is given.
#' @return `influence()` returns an object of class `turboglmm_influence` with components `coefficients` and `varpar`
#'   (estimates without each group, one row per group), `cooks.distance`, `nobs` (number of observations in each group), and `estimate`, `se`, and
#'   `estimate_varpar` from the original fit. It has methods for `print()`, `plot()`, and `as.data.frame()`.
#' @examples
#' set.seed(3)
#' d <- data.frame(school = factor(rep(1:12, each = 10)), x = rnorm(120))
#' d$y <- 0.5 * d$x + rnorm(12)[d$school] + rnorm(120)
#' d$y[d$school == 4] <- d$y[d$school == 4] + 3 * d$x[d$school == 4]
#' fit <- turboglmm(y ~ x + (1 | school), d)
#' inf <- influence(fit)
#' inf
#' plot(inf)
#' @name influence
NULL

#' @rdname influence
#' @importFrom stats influence
#' @export
influence.turboglmm <- function(model, group = NULL, cores = 1L, ...) {
    no_survey(model, "influence()")
    if (isTRUE(model$corrected)) stop("influence() is not available after correct_laplace()", call. = FALSE)
    b <- model$coefficients; b <- b[!is.na(b)]; if (!length(b)) stop("the model has no fixed effects", call. = FALSE)
    g <- cluster_ids(model, group, independent = FALSE); id <- as.integer(g$f); m <- g$m
    ctl <- model$control; ctl$hessian <- FALSE; vp <- model$varpar
    one <- function(j) tryCatch(suppressMessages(suppressWarnings({
        fr <- model$frame[id != j, , drop = FALSE]
        f <- fit_model(build_model(model$spec, fr), model$spec, fr, model$call, model$formula, model$REML, model$nAGQ, model, ctl)
        if (!f$fit$converged) stop("no convergence")
        c(f$coefficients[names(b)], if (length(f$varpar) == length(vp)) f$varpar else rep(NA_real_, length(vp)))
    })), error = function(e) NULL)
    t0 <- proc.time()[[3L]]; r <- list(one(1L)); minutes <- (proc.time()[[3L]] - t0) * (m - 1) / max(1L, cores) / 60
    if (minutes > 0.5) message(sprintf("%d models are fitted, which may take about %s", m, if (minutes < 90) sprintf("%.0f minutes", max(1, minutes)) else sprintf("%.0f hours", minutes / 60)))
    r <- c(r, if (cores > 1L && .Platform$OS.type != "windows") parallel::mclapply(seq_len(m)[-1L], one, mc.cores = cores) else lapply(seq_len(m)[-1L], one))
    bad <- !vapply(r, is.numeric, TRUE); if (any(bad)) warning(sprintf("the model could not be fitted without %d of the %d groups: %s", sum(bad), m, paste(utils::head(levels(g$f)[bad], 5L), collapse = ", ")), call. = FALSE)
    r[bad] <- list(rep(NA_real_, length(b) + length(vp)))
    E <- matrix(unlist(r), m, byrow = TRUE); k <- seq_along(b); V <- vcov.turboglmm(model)
    B <- E[, k, drop = FALSE]; dimnames(B) <- list(levels(g$f), names(b)); W <- E[, -k, drop = FALSE]; dimnames(W) <- list(levels(g$f), names(vp))
    D <- sweep(B, 2L, b); cook <- rep(NA_real_, m); ok <- rowSums(is.na(D)) == 0
    if (any(ok) && !anyNA(V)) cook[ok] <- colSums(t(D[ok, , drop = FALSE]) * solve(V, t(D[ok, , drop = FALSE]))) / length(b)
    structure(list(coefficients = B, varpar = W, cooks.distance = stats::setNames(cook, levels(g$f)), nobs = tabulate(id[used_rows(engine_of(model)$model$resp)], m), estimate = b, se = sqrt(diag(V)), estimate_varpar = vp, group = g$label),
              class = "turboglmm_influence")
}

#' @rdname influence
#' @importFrom stats cooks.distance
#' @export
cooks.distance.turboglmm <- function(model, group = NULL, ...) {
    if (!is.null(group)) return(influence.turboglmm(model, group, ...)$cooks.distance)
    h <- hatvalues.turboglmm(model); r <- residuals.turboglmm(model, "pearson")
    d <- r^2 * h / ((1 - h)^2 * sum(!is.na(model$coefficients))); d[is.infinite(d)] <- NaN; d
}
#' @rdname influence
#' @export
cooks.distance.turboglmm_influence <- function(model, ...) model$cooks.distance
#' @rdname influence
#' @importFrom stats dfbeta
#' @export
dfbeta.turboglmm <- function(model, group = NULL, ...) dfbeta.turboglmm_influence(influence.turboglmm(model, group, ...))
#' @rdname influence
#' @export
dfbeta.turboglmm_influence <- function(model, ...) sweep(model$coefficients, 2L, model$estimate)
#' @rdname influence
#' @importFrom stats dfbetas
#' @export
dfbetas.turboglmm <- function(model, group = NULL, ...) dfbetas.turboglmm_influence(influence.turboglmm(model, group, ...))
#' @rdname influence
#' @export
dfbetas.turboglmm_influence <- function(model, ...) sweep(dfbeta.turboglmm_influence(model), 2L, model$se, "/")

#' @rdname influence
#' @importFrom stats hatvalues
#' @export
hatvalues.turboglmm <- function(model, ...) {
    no_survey(model, "hatvalues()"); no_iterative(model, "hatvalues()"); no_correlation(model, "hatvalues()")
    if (several_predictors(model)) stop("leverages are not available for models with random effects in the zero-inflation or dispersion model", call. = FALSE)
    M <- engine_of(model)$model; n <- model$nobs; i <- row_info(model); bn <- names(model$coefficients)[!is.na(model$coefficients)]
    X <- M$fx$X[, bn, drop = FALSE]
    v <- if (length(M$terms)) {
        Z <- lapply(M$terms, function(t) if (t$known) matrix(1, n, 1L) else t$Z); lev <- lapply(M$terms, term_index)
        newrow_variance(model, X, Z, lev, known = TRUE)
    } else { V <- vcov.turboglmm(model); row_quad(X, V) }
    f <- M$data$family; cuts <- if (model$family$family == "ordbeta") { k <- c(lower = 0, upper = 0); k[names(model$aux$cuts)] <- model$aux$cuts; k } else c(0, 0)
    if (f$ncat > 0L) stop("leverages are not available for ordinal models", call. = FALSE)
    a1 <- if (length(model$aux$shape)) model$aux$shape else cuts[[1L]]
    w <- family_eval_cpp(f, i$y, i$size, i$wt, model$linear.predictors, log(i$phi), rep(a1, n), if (is.null(i$pzi)) rep(cuts[[2L]], n) else stats::qlogis(i$pzi), TRUE)$deriv[, 2L]
    stats::naresid(model$na.action, stats::setNames(pmax(w, 0) * v, rownames(model$frame)))
}

#' @export
as.data.frame.turboglmm_influence <- function(x, ...) data.frame(group = rownames(x$coefficients), nobs = x$nobs, cooks.distance = unname(x$cooks.distance), x$coefficients, x$varpar, check.names = FALSE, row.names = NULL)
#' @export
print.turboglmm_influence <- function(x, n = 5L, digits = 3L, ...) {
    m <- nrow(x$coefficients); o <- utils::head(order(-x$cooks.distance, na.last = TRUE), n); s <- dfbetas.turboglmm_influence(x)[o, , drop = FALSE]
    cat(sprintf("Influence of the %d groups of '%s' on the fixed effects\n\n", m, x$group), if (m > n) sprintf("The %d groups with the largest Cook's distance, and the", length(o)) else "Cook's distance and the",
        " changes of the\nestimates without them, in standard errors:\n\n", sep = "")
    print(data.frame(nobs = x$nobs[o], Cook = signif(x$cooks.distance[o], digits), round(s, 2L), check.names = FALSE)); invisible(x)
}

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
#' @param x A fitted model or the result of `influence()`.
#' @param which Numbers of the plots to draw.
#' @param n Number of groups to label.
#' @param ... Graphical parameters passed to [graphics::points()] for a model, or to [graphics::plot.default()] for the result of `influence()`.
#' @return `x`, invisibly.
#' @examples
#' set.seed(3)
#' d <- data.frame(id = factor(rep(1:30, each = 8)), x = rnorm(240))
#' d$y <- rpois(240, exp(0.3 * d$x + 0.5 * rnorm(30)[d$id]))
#' plot(turboglmm(y ~ x + (1 | id), d, poisson))
#' @export
plot.turboglmm <- function(x, which = 1:3, ...) {
    blue <- "#2a78d6"; gray <- "gray60"; ink <- "gray20"; ordinal <- x$family$family == "cumulative"
    if (any(which %in% 1:2) && !ordinal && (is_count(x$family$family) || is_binomial(x$family$family)) && !is_whole(row_info(x))) {
        message("the residuals are not shown, because quantile residuals need whole numbers in the response"); which <- setdiff(which, 1:2) }
    r <- if (any(which %in% 1:2)) with_seed(1L, as.numeric(stats::na.omit(residuals.turboglmm(x, "quantile"))))
    terms <- if (3L %in% which) do.call(c, lapply(which(!x$smooth), function(i) lapply(seq_len(ncol(x$ranef[[i]])), function(k) c(i, k))))
    zero <- vapply(terms, function(t) x$Sigma[[t[1L]]][min(t[2L], nrow(x$Sigma[[t[1L]]])), min(t[2L], nrow(x$Sigma[[t[1L]]]))] < 1e-8 * max(1, mean(x$linear.predictors^2)), TRUE)
    if (any(zero)) { message("not shown, because the estimated variance is zero: ", paste(unique(names(x$ranef)[vapply(terms[zero], `[`, 1L, 1L)]), collapse = ", ")); terms <- terms[!zero] }
    k <- sum(which %in% 1:2) + length(terms); if (!k) stop("there is nothing to plot", call. = FALSE)
    if (k > 1L && identical(graphics::par("mfrow"), c(1L, 1L))) { op <- graphics::par(mfrow = if (k <= 2L) c(1L, k) else if (k <= 4L) c(2L, 2L) else grDevices::n2mfrow(k), mar = c(4.2, 4.2, 2.6, 1)); on.exit(graphics::par(op)) }
    pts <- function(a, b, ...) do.call(graphics::points, utils::modifyList(list(a, b, pch = 16, cex = 0.7, col = grDevices::adjustcolor(blue, if (length(a) > 500L) 0.35 else 0.7)), list(...)))
    frame <- function(a, b, main, xlab, ylab) graphics::plot(a, b, type = "n", main = main, xlab = xlab, ylab = ylab, bty = "l", las = 1, cex.main = 1, font.main = 1)
    if (1L %in% which) {
        f <- if (ordinal) x$linear.predictors else as.numeric(stats::na.omit(fitted.turboglmm(x)))
        frame(f, r, "Residuals and fitted values", if (ordinal) "Linear predictor" else "Fitted value", "Quantile residual")
        graphics::abline(h = 0, col = gray); pts(f, r, ...); graphics::lines(stats::lowess(f, r), col = ink, lwd = 2)
    }
    if (2L %in% which) {
        q <- stats::qnorm(stats::ppoints(length(r)))[rank(r, ties.method = "first")]
        frame(q, r, "Distribution of the residuals", "Normal quantile", "Quantile residual"); graphics::abline(0, 1, col = gray); pts(q, r, ...)
    }
    for (t in terms) {
        b <- x$ranef[[t[1L]]][, t[2L]]; v <- x$condvar[[t[1L]]]; s <- if (is.null(v)) rep(0, length(b)) else sqrt(pmax(if (length(dim(v)) == 3L) v[t[2L], t[2L], ] else as.numeric(v), 0)); s[!is.finite(s)] <- 0
        q <- stats::qnorm(stats::ppoints(length(b)))[rank(b, ties.method = "first")]; lo <- b - 1.96 * s; hi <- b + 1.96 * s
        frame(c(q, q), c(lo, hi), paste0("Random effects: ", names(x$ranef)[t[1L]], ", ", colnames(x$ranef[[t[1L]]])[t[2L]]), "Normal quantile", "Predicted value")
        graphics::segments(q, lo, q, hi, col = grDevices::adjustcolor(gray, 0.6)); if (length(b) > 2L && stats::sd(b) > 0) graphics::abline(mean(b), stats::sd(b), col = gray); pts(q, b, ...)
    }
    invisible(x)
}
#' @rdname plot.turboglmm
#' @export
plot.turboglmm_influence <- function(x, n = 3L, ...) {
    d <- x$cooks.distance; m <- length(d); top <- utils::head(order(-d, na.last = NA), n)
    a <- utils::modifyList(list(x = seq_len(m), y = d, type = "n", xlab = x$group, ylab = "Cook's distance", main = "Change of the fixed effects without each group", xaxt = "n",
                                ylim = c(0, 1.08 * max(d, na.rm = TRUE)), bty = "l", las = 1, cex.main = 1, font.main = 1), list(...))
    do.call(graphics::plot, a); at <- if (m <= 20L) seq_len(m) else unique(round(pretty(seq_len(m)))); at <- at[at >= 1 & at <= m]
    graphics::axis(1, at, names(d)[at]); graphics::segments(seq_len(m), 0, seq_len(m), d, col = "gray60"); graphics::points(seq_len(m), d, pch = 16, col = "#2a78d6")
    if (m > 20L && length(top)) graphics::text(top, d[top], names(d)[top], pos = 3, cex = 0.8, col = "gray20")
    invisible(x)
}

# ---- car ------------------------------------------------------------------------

# Type II tests adjust each term for all others except those that contain it. With R the
# coefficients of the terms that contain term k, the hypothesis is
# b_k - V_kR V_RR^{-1} b_R = 0, whose left side is the estimate of b_k when b_R = 0.
# Type III tests set the coefficients of a term to zero in the parameterization of the fit.
#' @exportS3Method car::Anova
Anova.turboglmm <- function(mod, type = c("II", "III", 2, 3), test.statistic = c("F", "Chisq"), ddf = "auto", ...) {
    type <- switch(match.arg(as.character(type[1L]), c("II", "III", "2", "3")), "2" = "II", "3" = "III", II = "II", "III"); test.statistic <- match.arg(test.statistic)
    M <- engine_of(mod)$model; tt <- M$fx$terms; b <- mod$coefficients; ok <- !is.na(b); V <- vcov.turboglmm(mod); lab <- attr(tt, "term.labels"); fac <- attr(tt, "factors") > 0
    asg <- attr(M$fx$X, "assign"); if (mod$family$family == "cumulative") asg <- asg[colnames(M$fx$X) != "(Intercept)"]; asg <- asg[ok]; b <- b[ok]; I <- diag(length(b))
    k <- if (type == "III" && any(asg == 0L)) 0L else integer(); k <- c(k, seq_along(lab)); k <- k[k %in% asg]; if (!length(k)) stop("the model has no terms to test", call. = FALSE)
    rows <- lapply(k, function(j) {
        i <- which(asg == j); L <- I[i, , drop = FALSE]
        up <- if (type == "II") which(vapply(asg, function(l) l > 0L && l != j && all(fac[, l] | !fac[, j]), TRUE))
        if (length(up)) L[, up] <- -V[i, up, drop = FALSE] %*% solve(V[up, up, drop = FALSE])
        wald_test(mod, list(L = L, null = rep(0, nrow(L))), if (test.statistic != "F") "asymptotic" else if (ddf == "auto") default_ddf(mod) else match.arg(ddf, ddf_choices), FALSE)
    })
    m <- do.call(rbind, rows); lab <- c("(Intercept)", lab)[k + 1L]; finite <- any(is.finite(m$df2))
    tab <- if (finite) data.frame(F = m$statistic, Df = m$df1, Df.res = m$df2, "Pr(>F)" = m$p.value, check.names = FALSE, row.names = lab)
           else data.frame(Chisq = m$statistic, Df = m$df1, "Pr(>Chisq)" = m$p.value, check.names = FALSE, row.names = lab)
    structure(tab, heading = c(sprintf("Analysis of Deviance Table (Type %s Wald %s tests)\n", type, if (finite) "F" else "chisquare"), paste("Response:", deparse1(mod$formula[[2L]]))), class = c("anova", "data.frame"))
}
