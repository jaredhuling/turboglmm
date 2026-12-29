# Checks of the assumptions on which the tests of coefficients depend. They examine the design and the fit, and not the p-value or the size of a
# coefficient, because a test that is chosen after a look at the p-values has more false positives. The checks do not change any p-value.

# Is a column of the design a linear combination of the random coefficients of a term within each level? It is if it is constant within the levels, or if the
# term has a random slope for it. For an interaction of x with a covariate of the levels, the coefficients of the combination differ between levels.
# `Z` holds the columns of the random coefficients, `id` the level of each row. Rows of levels that have at most as many rows as coefficients are not used,
# since each column is a combination there.
between_levels <- function(X, Z, id) {
    size <- tabulate(id); keep <- size[id] > ncol(Z); if (!any(keep)) return(rep(FALSE, ncol(X))); X <- X[keep, , drop = FALSE]; Z <- Z[keep, , drop = FALSE]; id <- match(id[keep], unique(id[keep]))
    sums <- function(v) rowsum(v, id, reorder = TRUE); total <- colSums(X^2); R <- X
    for (k in seq_len(ncol(Z))) { z <- Z[, k]; s <- sums(z^2)[, 1L]
        for (l in seq_len(k - 1L)) { a <- sums(z * Z[, l])[, 1L] / S[, l]; a[!is.finite(a)] <- 0; z <- z - Z[, l] * a[id] }
        n <- sums(z^2)[, 1L]; z[(n < 1e-10 * s)[id]] <- 0; n[n < 1e-10 * s] <- 0; Z[, k] <- z; S <- if (k == 1L) cbind(n) else cbind(S, n)
        a <- sums(R * z) / n; a[!is.finite(a)] <- 0; R <- R - z * a[id, , drop = FALSE] }
    colSums(R^2) <= 1e-16 * total
}

# Coefficients whose covariate varies within the levels of a grouping factor for which the model has no random slope: a data frame with the
# column of the design, its term, and the grouping factor.
constant_effects <- function(object) {
    M <- model_of(object)$model; b <- object$coefficients; use <- used_rows(M$resp); X <- M$fx$X; if (is_sparse(X) || !length(b)) return(NULL)
    cols <- match(names(b)[!is.na(b)], colnames(X)); cols <- cols[colnames(X)[cols] != "(Intercept)"]; asg <- attr(X, "assign"); lab <- attr(M$fx$terms, "term.labels")
    ok <- vapply(M$terms, function(t) nlevels(t$f) > 1L && !dependent_levels(t) && !is_smooth(t) && !is_position(t) && !is_reduced(t) && term_part(t) == "cond", TRUE); nm <- vapply(M$terms, `[[`, "", "name"); out <- list()
    for (g in unique(nm[ok])) { i <- which(ok & nm == g); id <- as.integer(droplevels(M$terms[[i[1L]]]$f[use])); if (max(id) == sum(use)) next # one row for each level
        Z <- cbind(1, do.call(cbind, lapply(M$terms[i], function(t) t$Z[use, , drop = FALSE]))); if (!length(cols)) next
        for (j in cols[!between_levels(X[use, cols, drop = FALSE], Z, id)]) if (length(asg) >= j && asg[j] > 0L) out[[length(out) + 1L]] <- data.frame(column = j, coefficient = colnames(X)[j], term = lab[asg[j]], group = g, bar = i[1L], levels = max(id)) }
    if (length(out)) do.call(rbind, out)
}

# Does an effect vary between the levels of a grouping factor although the model assumes that it is constant? The model is fitted with an additional random
# slope for the covariate, centered within the levels, which is independent of the other random effects. Twice the gain in the log likelihood is compared with an equal mixture of
# a point mass at zero and a chi-squared distribution with 1 degree of freedom. With more than three coefficients, those with the largest variation of the
# residuals in the direction of the covariate are examined, and the level of each test is divided by the number of all coefficients. In large data, a part of the levels and rows is used, which bounds the
# time and leaves the rate of false alarms unchanged.
varying_effects <- function(object, level = 0.05, rows = 20000L, levels = 400L) {
    e <- object$cache; if (level == 0.05 && !is.null(e$varying)) return(e$varying)
    out <- list(tested = FALSE, found = NULL, effects = NULL); skip <- is_cox(object) || !is.null(object$survey) || !is.null(object$robust) || isTRUE(object$corrected) || is_iterative(object) || several_predictors(object) || !is.null(object$spec$correlation) ||
        isTRUE(object$spec$prior$soft) || !object$fit$converged || !length(object$Sigma) || any(object$smooth) || any(object$types == "rr") || any(vapply(model_of(object)$model$terms, function(t) is_position(t) || dependent_levels(t), TRUE))
    if (!skip && !is.null(v <- constant_effects(object))) { out$effects <- v
        r <- tryCatch(suppressMessages(suppressWarnings(slope_tests(object, v, rows, levels))), error = function(e) NULL)
        if (!is.null(r)) { out$tested <- TRUE; limit <- stats::qchisq(1 - 2 * level / nrow(v), 1); out$statistics <- r; out$limit <- limit; out$found <- r[!is.na(r$statistic) & r$statistic > limit, , drop = FALSE] }
    }
    if (level == 0.05 && is.environment(e)) e$varying <- out
    out
}
slope_tests <- function(object, v, rows, levels) {
    M <- engine_of(object)$model; X <- M$fx$X; frame <- object$frame; n <- nrow(frame)
    centered <- function(j, g) { f <- M$terms[[g]]$f; x <- X[, j]; x <- x - stats::ave(x, f); x / sqrt(mean(x^2)) }
    if (nrow(v) > 3L) { r <- if (object$family$family == "cumulative") residuals.turboglmm(object, "quantile") else residuals.turboglmm(object, "pearson"); r <- as.numeric(if (is.null(object$na.action)) r else r[-object$na.action]); r[is.na(r)] <- 0
        score <- vapply(seq_len(nrow(v)), function(i) { x <- centered(v$column[i], v$bar[i]); f <- as.integer(M$terms[[v$bar[i]]]$f); s <- rowsum(cbind(x * r, x^2), f); sum(s[, 1L]^2) / sum(s[, 2L]) }, 0); v <- v[sort(order(-score)[1:3]), , drop = FALSE] }
    ctl <- object$control; ctl$hessian <- FALSE; ctl$separation <- "warn"; ctl$verbose <- FALSE; base <- list(); v$statistic <- v$sd <- NA_real_
    for (i in seq_len(nrow(v))) {
        f <- M$terms[[v$bar[i]]]$f; use <- seq_len(n)
        if (n > rows) { l <- sort(unique(as.integer(f))); if (length(l) > levels) l <- l[round(seq(1, length(l), length.out = levels))]; use <- which(as.integer(f) %in% l); most <- max(2L, floor(rows / length(l)))
            if (length(use) > rows) { k <- as.integer(f)[use]; size <- tabulate(k); at <- stats::ave(seq_along(k), k, FUN = seq_along); s <- size[k]; use <- use[s <= most | floor(at * most / s) > floor((at - 1) * most / s)] } }
        fr <- frame[use, , drop = FALSE]; fr$.slope <- centered(v$column[i], v$bar[i])[use]; sp <- object$spec; b <- sp$bars[[v$bar[i]]]
        single <- length(unique(vapply(M$terms, `[[`, "", "name"))) == 1L; K <- sum(vapply(M$terms, function(t) as.integer(t$k), 1L)); q <- if (single && K < 3L) object$nAGQ else 1L # both models use the same approximation
        fit <- function(sp, start) fit_model(build_model(sp, fr), sp, fr, object$call, object$formula, object$REML, q, start, ctl)
        key <- paste(length(use), if (length(use) < n) v$group[i], q); if (is.null(base[[key]])) base[[key]] <- if (length(use) == n && q == object$nAGQ) object else fit(sp, object)
        new <- parse_formula(stats::as.formula(call("~", quote(y), call("(", call("|", quote(0 + .slope), b$group))), env = environment(object$formula)))$bars; sp$bars <- c(sp$bars, new)
        full <- fit(sp, base[[key]]); v$statistic[i] <- if (isTRUE(full$fit$converged) || full$loglik > base[[key]]$loglik) max(0, 2 * (full$loglik - base[[key]]$loglik)) else NA
        v$sd[i] <- sqrt(full$Sigma[[length(full$Sigma)]][1L]) / sqrt(mean((X[, v$column[i]] - stats::ave(X[, v$column[i]], f))^2)) # in the units of the covariate
    }
    v
}

# ---- messages -----------------------------------------------------------------------------
listed <- function(v) { v <- unique(v); if (length(v) > 4L) v <- c(v[1:3], sprintf("%d others", length(v) - 3L)); if (length(v) < 2L) v else paste(paste(v[-length(v)], collapse = ", "), "and", v[length(v)]) }
# The coefficient with the largest statistic for each grouping factor. The statistics of the others can be large for the same reason.
strongest <- function(r) do.call(rbind, lapply(split(r, factor(r$group, unique(r$group))), function(z) z[which.max(z$statistic), ]))
overdispersed <- function(object) {
    if (is_cox(object) || !(object$family$family == "poisson" || object$family$family == "binomial" && any(engine_of(object)$model$resp$size > 1))) return(FALSE)
    sum(residuals.turboglmm(object, "pearson")^2, na.rm = TRUE) / object$nused > 1.3
}
# One line below the coefficients in summary().
tests_note <- function(object) {
    if (is_cox(object) || !is.null(object$robust) || !is.null(object$survey) || !object$fit$converged) return(NULL)
    v <- varying_effects(object); if (!is.null(v$effects) && overdispersed(object)) return(sprintf("Note: the p-value%s of %s may be too small, because the responses vary more than the %s distribution implies. See check_fit().", if (length(unique(v$effects$term)) > 1L) "s" else "", listed(v$effects$term), if (object$family$family == "poisson") "Poisson" else "binomial"))
    if (!length(v$found) || !nrow(v$found)) return(NULL)
    s <- strongest(v$found); sprintf("Note: the p-value%s of %s may be too small, because %s to vary between the levels of %s. See check_fit().", if (nrow(s) > 1L) "s" else "", listed(s$term), if (nrow(s) > 1L) "their effects seem" else "its effect seems", listed(s$group))
}
# Rows of check_fit(). If an effect is constant, the variance of its estimates in m groups, divided by the variance that the model implies, is estimated with a standard
# error of about sqrt(2 / (m - 1)). A standard error that should be 30% larger is therefore not excluded by the data at the 5% level, one-sided, if
# 1.645 sqrt(2 / (m - 1)) > 1.3^2 - 1, that is, for m <= 12. A true hypothesis is then rejected in about 13% of samples. This is the limit for the note.
test_rows <- function(object) {
    if (is_cox(object) || !is.null(object$robust) || !is.null(object$survey) || !object$fit$converged) return(NULL)
    v <- varying_effects(object); if (is.null(v$effects)) return(NULL); out <- list(); flip <- length(unique(vapply(model_of(object)$model$terms, `[[`, "", "name"))) == 1L && object$family$family != "cumulative"
    alternative <- if (flip) " The test test_effects(method = \"flip\") does not depend on this assumption." else ""
    both <- overdispersed(object) && length(v$found) && nrow(v$found)
    if (both) { s <- strongest(v$found)[1L, ]; more <- if (object$family$family == "poisson") "nbinom2()" else "betabinomial()"
        out <- list(list("problem", sprintf("The responses vary more than the model implies, and the p-value%s of %s may be too small. There are two possible reasons, which the data may not distinguish. The effect of %s may vary between the levels of %s, which the random effects (%s | %s) allow for, or there may be overdispersion, which %s allows for. AIC() can compare the two models.%s",
            if (length(unique(v$effects$term)) > 1L) "s" else "", listed(v$effects$term), s$term, s$group, s$term, s$group, more, if (flip) " The test test_effects(method = \"flip\") does not need either of them." else "")))
    } else if (overdispersed(object)) out <- c(out, list(list("problem", sprintf("Because of the overdispersion, the p-value%s of %s may be too small.%s", if (length(unique(v$effects$term)) > 1L) "s" else "", listed(v$effects$term), alternative))))
    else if (length(v$found) && nrow(v$found)) { s <- strongest(v$found)
        for (i in seq_len(nrow(s))) out <- c(out, list(list("problem", sprintf("The model assumes that the effect of %s is the same for all levels of %s, but it seems to vary between them, with an estimated standard deviation of %s. The standard error and the p-value of %s are then too small. The random effects (%s | %s) allow for this variation; run check_fit() again after this change.%s",
            s$term[i], s$group[i], format(signif(s$sd[i], 2L)), s$term[i], s$term[i], s$group[i], alternative)))) }
    few <- v$effects[v$effects$levels <= 12L, , drop = FALSE]; if (length(v$found) && nrow(v$found)) few <- few[!few$group %in% v$found$group, , drop = FALSE]
    if (nrow(few) && !length(out)) for (g in unique(few$group)) { k <- few[few$group == g, ]; one <- length(unique(k$term)) == 1L
        out <- c(out, list(list("note", sprintf("The model assumes that the effect%s of %s %s the same for all levels of %s. With %d levels, the data cannot show reliably whether this is correct, and the p-value%s can be too small if it is not. If the effect%s may differ between the levels, include random slopes, as in (%s | %s).",
            if (one) "" else "s", listed(k$term), if (one) "is" else "are", g, k$levels[1L], if (one) "" else "s", if (one) "" else "s", k$term[1L], g)))) }
    if (!length(out) && isTRUE(v$tested)) out <- list(list("ok", sprintf("There is no sign that the effect%s of %s between groups.", if (length(unique(v$statistics$term)) > 1L) "s" else "", paste(listed(v$statistics$term), if (length(unique(v$statistics$term)) > 1L) "vary" else "varies"))))
    out
}

#' Reliability of the tests of coefficients
#'
#' Simulates data from a fitted model in which the coefficients of a term are zero, and reports how often the test in [summary()][summary.turboglmm()] would
#' reject this true hypothesis. The result refers to the design of the data at hand: the number and size of the groups, the covariates, and the
#' variances. The same simulations yield a bootstrap p-value of the likelihood ratio statistic.
#'
#' If the rejection rate is close to `level`, the p-value in `summary()` can be used. If it is higher, the p-value tends to be too small, and
#' if it is lower, the test has less power than it could have. In both cases the bootstrap p-value is preferable.
#'
#' The simulated data follow the fitted model. The function therefore shows errors that are due to a small number of groups or events, and it
#' cannot show errors that are due to a wrong model, such as an effect that varies between groups although the model
#' assumes that it is constant. The function [check_fit()] examines this assumption. The variances of the random effects are replaced by their estimates. With
#' very few groups these estimates are imprecise, and a variance that is estimated as zero is zero in all simulated data
#' sets, so that both the rejection rate and the bootstrap p-value can be too small.
#'
#' The decision between the tests should not be based on their p-values, since the choice of the smaller one increases the rate of false positives.
#' @param object A model fitted by [turboglmm()].
#' @param terms Names of terms of the formula, each of which is examined separately. The default is all terms.
#' @param nsim Number of simulated data sets for each term. Each requires two fits.
#' @param level Significance level.
#' @param cores Number of processes (forking; not on Windows).
#' @param seed Random seed. The state of the random number generator is restored afterward.
#' @return A data frame of class `turboglmm_reliability` with one row for each term: the rejection rate with a 95% confidence interval that
#'   reflects the number of simulations, the p-value of the test in `summary()`, the bootstrap p-value, and the number of simulated data sets that could be fitted.
#' @seealso [test_effects()] for the available tests and [check_fit()] for the assumptions of the model.
#' @examples
#' set.seed(1)
#' d <- data.frame(clinic = factor(rep(1:8, each = 12)), treated = rep(0:1, each = 48))
#' d$cured <- rbinom(96, 1, plogis(-1 + rnorm(8, sd = 0.7)[d$clinic]))
#' fit <- turboglmm(cured ~ treated + (1 | clinic), d, binomial)
#' check_tests(fit, nsim = 50) # more simulations are needed in practice
#' @export
check_tests <- function(object, terms = NULL, nsim = 500L, level = 0.05, cores = 1L, seed = 1L) {
    stopifnot(inherits(object, "turboglmm")); if (is_cox(object)) no_cox("check_tests()"); no_survey(object, "check_tests()"); no_iterative(object, "check_tests()")
    if (isTRUE(object$corrected)) stop("check_tests() is not available after correct_laplace()", call. = FALSE)
    if (!is.numeric(nsim) || length(nsim) != 1L || is.na(nsim) || nsim < 10) stop("'nsim' must be at least 10", call. = FALSE)
    if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1) stop("'level' must be between 0 and 1", call. = FALSE)
    if (!object$control$hessian) stop("the model was fitted without standard errors", call. = FALSE)
    h <- hypotheses_of(object, terms, NULL, 0, FALSE); robust <- object$robust; ml <- object; ml$robust <- NULL; ml <- suppressMessages(refit_ml(ml)); nsim <- as.integer(nsim)
    if (!is.null(robust)) stop("check_tests() is not available after cluster_robust(); apply it to the original fit", call. = FALSE)
    rows <- lapply(h, function(k) with_seed(seed, {
        small <- restricted_fit(ml, k); y <- simulate.turboglmm(small, nsim); quiet <- function(e) suppressMessages(suppressWarnings(e)); x <- max(0, 2 * (ml$loglik - small$loglik))
        one <- function(i) tryCatch({ f <- quiet(refit_response(object, y[[i]], hessian = TRUE)); full <- if (object$REML || isTRUE(f$spec$prior$soft)) quiet(refit_ml(f)) else f
            c(p = wald_test(f, k, "auto", TRUE)$p.value, x = max(0, 2 * (full$loglik - quiet(refit_response(small, y[[i]], hessian = FALSE))$loglik))) }, error = function(e) c(p = NA_real_, x = NA_real_))
        r <- do.call(rbind, if (cores > 1L && .Platform$OS.type != "windows") parallel::mclapply(seq_len(nsim), one, mc.cores = cores) else lapply(seq_len(nsim), one)); ok <- is.finite(r[, 1L]) & is.finite(r[, 2L])
        if (!any(ok)) stop("none of the simulated data sets could be fitted", call. = FALSE); s <- sum(r[ok, 1L] < level); ci <- stats::binom.test(s, sum(ok))$conf.int
        data.frame(rejection.rate = s / sum(ok), lower = ci[1L], upper = ci[2L], p.value = wald_test(object, k, "auto", TRUE)$p.value, bootstrap = (1 + sum(r[ok, 2L] >= x)) / (1 + sum(ok)), fitted = sum(ok)) }))
    structure(do.call(rbind, rows), level = level, nsim = nsim, singular = any(object$singular), few = if (length(object$groups)) min(object$groups) else NA, class = c("turboglmm_reliability", "data.frame"))
}
#' @export
print.turboglmm_reliability <- function(x, digits = 3L, ...) {
    l <- attr(x, "level"); p <- function(v) sprintf("%.1f%%", 100 * v)
    cat(sprintf("Rejection rate of the tests in summary() at the %s level when the effect is zero,\nin %d data sets simulated from the fitted model\n\n", paste0(format(100 * l), "%"), attr(x, "nsim")))
    print(data.frame(rate = p(x$rejection.rate), "95% interval" = sprintf("%s to %s", p(x$lower), p(x$upper)), p.value = format.pval(x$p.value, digits), bootstrap = format.pval(x$bootstrap, digits), check.names = FALSE, row.names = rownames(x)))
    high <- rownames(x)[x$lower > l]; low <- rownames(x)[x$upper < l]; say <- function(...) cat(paste(strwrap(paste0(...)), collapse = "\n"), "\n", sep = ""); cat("\n")
    doubt <- isTRUE(attr(x, "singular")) || isTRUE(attr(x, "few") < 6L); advice <- if (doubt) "" else " The bootstrap p-value is preferable."
    if (length(high)) say("The test rejects too often for ", listed(high), ", so the p-value tends to be too small.", advice)
    if (length(low)) say("The test rejects too rarely for ", listed(low), ", so it has less power than it could have.", advice)
    if (!length(high) && !length(low)) say("The rates do not differ from the level by more than the simulation error.")
    if (isTRUE(attr(x, "singular"))) say("A variance is estimated as zero and is therefore zero in the simulated data. If the groups differ in fact, the rates and the bootstrap p-values are too small.")
    else if (isTRUE(attr(x, "few") < 6L)) say("With fewer than 6 groups, the variance between groups is estimated imprecisely, and the bootstrap p-value can also be too small.")
    if (any(x$fitted < attr(x, "nsim"))) say(sprintf("%d simulated data sets could not be fitted.", sum(attr(x, "nsim") - x$fitted)))
    say("Errors from a wrong model are not included; see check_fit()."); invisible(x)
}
