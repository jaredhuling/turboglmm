# Satterthwaite degrees of freedom for the rows of L (Gaussian models). With
# V(psi) the covariance of the fixed effects at variance parameters psi and A the
# covariance matrix of the estimated psi, df = 2 (l'Vl)^2 / Var(l'Vl), where
# Var(l'Vl) = g'Ag and g is the gradient of l'V(psi)l.
satterthwaite_parts <- function(object) {
    c0 <- object$cache$satterthwaite
    if (!is.null(c0)) return(c0)
    ptr <- small_engine(object); it <- object$internal
    p <- length(it$beta); psi <- c(it$theta, it$aux); m <- length(psi)
    # one boundary parameter with an undefined variance contributes nothing
    A <- it$V[p + seq_len(m), p + seq_len(m), drop = FALSE]; A[is.na(A)] <- 0
    covb <- function(x) { engine_set_state_cpp(ptr, it$u, it$beta); engine_state_cpp(ptr, x, TRUE)$cov_beta }
    V0 <- covb(psi)
    dV <- lapply(seq_len(m), function(j) { h <- 1e-4 * max(1e-2, abs(psi[j])); a <- b <- psi; a[j] <- a[j] + h; b[j] <- b[j] - h; (covb(a) - covb(b)) / (2 * h) })
    object$cache$satterthwaite <- list(V = V0, dV = dV, A = A)
}
satterthwaite_df <- function(object, L) {
    s <- satterthwaite_parts(object); B <- object$internal$B
    L <- compact(L) %*% B; v <- row_quad(L, s$V); g <- matrix(vapply(s$dV, function(D) row_quad(L, D), numeric(nrow(L))), nrow(L))
    d <- 2 * v^2 / rowSums((g %*% s$A) * g); ifelse(is.finite(d), pmax(d, 1), Inf)
}

#' Confidence intervals
#'
#' @param object A fitted model.
#' @param parm Names or numbers of the parameters; the default is all.
#' @param level Confidence level.
#' @param method `"wald"` computes intervals from the standard errors, on the log scale for standard
#'   deviations and on the inverse hyperbolic tangent scale for correlations. `"profile"` inverts the
#'   likelihood ratio test. For standard deviations and correlations these intervals are preferable to Wald intervals when there are few groups or a
#'   variance is near zero, in which case the lower limit can be zero. `"boot"` uses percentiles of a parametric
#'   bootstrap, which requires much more time but does not assume that the estimates are normally distributed.
#'   If a variance is estimated as zero or a correlation as one, standard errors do not describe the uncertainty
#'   of the parameters in that covariance matrix. Their Wald intervals are therefore returned as `NA`, with a message.
#' @param component `"cond"` for fixed effects, `"varpar"` for standard deviations and
#'   correlations of the random effects, `"all"` for both.
#' @param nsim Number of bootstrap samples.
#' @param ddf Degrees of freedom for Wald intervals of fixed effects, as in [summary.turboglmm()].
#' @param ... Not used.
#' @return A matrix with lower and upper limits.
#' @export
confint.turboglmm <- function(object, parm, level = 0.95, method = c("wald", "profile", "boot"), component = c("cond", "varpar", "all"), nsim = 500L, ddf = "auto", ...) {
    method <- match.arg(method); component <- match.arg(component); if (missing(parm)) parm <- NULL
    a <- c((1 - level) / 2, 1 - (1 - level) / 2)
    lab <- paste(format(100 * a, trim = TRUE, digits = 3), "%")
    beta <- object$coefficients[!is.na(object$coefficients)]; vp <- object$varpar
    if (is.character(parm)) {
        known <- switch(component, cond = names(beta), varpar = names(vp), c(names(beta), names(vp)))
        if (length(bad <- setdiff(parm, known))) stop(sprintf("no parameter named %s; the parameters with component = \"%s\" are %s", paste0("'", bad, "'", collapse = ", "), component, paste0("'", known, "'", collapse = ", ")), call. = FALSE)
    }
    is_cor <- startsWith(names(vp), "cor(")
    back <- function(x) if (is.matrix(x)) { x[is_cor, ] <- tanh(x[is_cor, ]); x[!is_cor, ] <- exp(x[!is_cor, ]); x } else ifelse(is_cor, tanh(x), exp(x))
    pick <- function(m) { colnames(m) <- lab; if (is.null(parm)) m else m[parm, , drop = FALSE] }
    if (method == "boot") {
        stat <- function(f) c(f$coefficients[names(beta)], back(f$varpar))
        b <- bootstrap(object, stat, nsim)
        m <- t(apply(b, 1L, stats::quantile, probs = a, na.rm = TRUE)); rownames(m) <- c(names(beta), names(vp))
        return(pick(switch(component, cond = m[seq_along(beta), , drop = FALSE], varpar = m[seq_len(nrow(m)) > length(beta), , drop = FALSE], m)))
    }
    if (method == "profile") {
        if (isTRUE(object$corrected)) stop("profile intervals are not available after correct_laplace()", call. = FALSE)
        no_survey(object, "method = \"profile\""); no_iterative(object, "method = \"profile\"")
        if (component != "cond") {
            if (isTRUE(object$spec$prior$soft)) object <- refit_ml(object)
            k <- if (is.null(parm)) seq_along(object$varpar) else if (is.numeric(parm)) parm else match(parm, names(object$varpar)); if (anyNA(k) || component == "all") k <- seq_along(object$varpar)
            m2 <- if (length(object$varpar)) profile_varpar(object, k, level); if (length(m2)) dimnames(m2) <- list(names(object$varpar)[k], lab)
            if (component == "varpar") return(m2)
            m1 <- if (length(beta)) confint.turboglmm(object, level = level, method = "profile"); m <- rbind(m1, m2); return(if (is.null(parm)) m else m[parm, , drop = FALSE])
        }
        object <- refit_ml(object)
        nm <- names(beta); if (!is.null(parm)) nm <- if (is.numeric(parm)) nm[parm] else parm
        m <- t(vapply(nm, function(v) profile_interval(object, v, level), numeric(2L))); rownames(m) <- nm; colnames(m) <- lab
        return(m)
    }
    q <- stats::qnorm(a[2L])
    m1 <- if (length(beta)) {
        se <- sqrt(diag(vcov_ddf(object, ddf)))
        q1 <- stats::qt(a[2L], coef_df(object, diag(length(beta)), ddf))
        cbind(beta - q1 * se, beta + q1 * se)
    }
    m2 <- if (length(vp) && component != "cond") {
        se <- sqrt(diag(object$vcov_varpar)); se[se == 0] <- NA; b <- singular_varpar(object); se[b] <- NA
        if (any(b & (!is.character(parm) | names(vp) %in% parm))) message("No Wald intervals are given for parameters of covariance matrices that are estimated as singular.",
            if (is.null(object$survey) && !is_iterative(object)) " The method \"profile\" is suitable for them.")
        m <- back(cbind(vp - q * se, vp + q * se)); rownames(m) <- names(vp); m
    }
    pick(switch(component, cond = m1, varpar = m2, rbind(m1, m2)))
}

# TRUE for the elements of object$varpar that belong to a singular covariance matrix.
singular_varpar <- function(object) {
    M <- model_of(object)$model; n <- vapply(M$terms, function(t) length(natural_names(list(terms = list(t)))), 1L)
    c(rep(as.logical(object$singular), n), rep(singular_correlation(object), length(object$varpar) - sum(n)))
}

# Refits with one coefficient held fixed through the offset.
profile_interval <- function(object, v, level) {
    M <- engine_of(object)$model
    x <- as.numeric(M$fx$X[, v]); b <- object$coefficients[[v]]; se <- sqrt(object$vcov[which(object$part == "cond" & rownames(object$vcov) == v), which(object$part == "cond" & rownames(object$vcov) == v)])
    if (!is.finite(se)) return(c(-Inf, Inf))
    keep <- setdiff(names(object$coefficients)[!is.na(object$coefficients)], v)
    cut <- stats::qchisq(level, 1) / 2
    ctl <- object$control; ctl$hessian <- FALSE; ctl$tol <- 1e-9
    last <- NULL
    drop_ll <- function(val) {
        E <- engine_data(M$resp, M$offset + x * val, M$fx$X[, keep, drop = FALSE], M$dp$X, if (is.null(M$zi)) NULL else M$zi$X, M$terms, object$family, object$spec$prior)
        E <- c(E, list(resp = M$resp, offset = M$offset + x * val, fx = list(X = M$fx$X[, keep, drop = FALSE]), zi = M$zi, dp = M$dp, terms = M$terms))
        f <- suppressMessages(suppressWarnings(fit_model(E, object$spec, object$frame, object$call, object$formula, FALSE, object$nAGQ, last, ctl)))
        last <<- f
        object$loglik - f$loglik - cut
    }
    side <- function(s) {
        last <<- object; lo <- 0; hi <- stats::qnorm((1 + level) / 2); f_lo <- -cut; f_hi <- drop_ll(b + s * hi * se); k <- 0L
        while (f_hi < 0 && k < 12L) { lo <- hi; f_lo <- f_hi; hi <- hi * 1.4; f_hi <- drop_ll(b + s * hi * se); k <- k + 1L }
        if (f_hi < 0) return(s * Inf)
        b + s * se * stats::uniroot(function(z) drop_ll(b + s * z * se), c(lo, hi), f.lower = f_lo, f.upper = f_hi, tol = 1e-4)$root
    }
    c(side(-1), side(1))
}

#' Parametric bootstrap
#'
#' Approximates the sampling distribution of a statistic by simulating responses from the fitted
#' model, refitting the model to each, and computing the statistic. This is useful for functions of the parameters, such as
#' an intraclass correlation, that have no standard error in the output of [summary()].
#' @param object A fitted model.
#' @param statistic Function of a fitted model that returns a numeric vector.
#' @param nsim Number of samples.
#' @param cores Number of processes (forking; not on Windows). Each process uses one thread.
#' @param seed Optional random seed.
#' @return A matrix with one column per sample. Columns for refits that failed contain `NA`, and a warning reports their number.
#' @export
bootstrap <- function(object, statistic = function(f) fixef(f), nsim = 500L, cores = 1L, seed = NULL) {
    no_survey(object, "the parametric bootstrap"); if (!is.null(seed)) set.seed(seed)
    s0 <- statistic(object)
    sims <- simulate.turboglmm(object, nsim)
    one <- function(i) tryCatch({ v <- as.numeric(suppressMessages(suppressWarnings(statistic(refit_response(object, sims[[i]], hessian = FALSE))))); if (length(v) == length(s0)) v else rep(NA_real_, length(s0)) }, error = function(e) rep(NA_real_, length(s0)))
    r <- if (cores > 1L && .Platform$OS.type != "windows") parallel::mclapply(seq_len(nsim), one, mc.cores = cores) else lapply(seq_len(nsim), one)
    out <- matrix(unlist(r), length(s0), nsim, dimnames = list(names(s0), NULL))
    bad <- sum(colSums(is.na(out)) == nrow(out))
    if (bad) warning(sprintf("%d of %d bootstrap refits failed", bad, nsim), call. = FALSE)
    out
}

# Compare rows before any ML refits. A count alone misses two predictors with
# missing values in different rows. Use the same representation of binomial
# responses for proportions with trial weights and success/failure matrices.
comparison_sample <- function(m) {
    model <- model_of(m)$model
    r <- model$resp
    rows <- attr(m$frame, "row.names")
    if (isTRUE(model$all_used))
        return(list(rows = rows, response = as.numeric(r$y), trials = as.numeric(r$size)))
    i <- used_rows(r)
    list(rows = rows[i], response = as.numeric(r$y[i]), trials = as.numeric(r$size[i]))
}

# A difference in term names does not prove non-nesting (e.g., relevelled
# factors). Verify column containment for ordinary dense fixed effects.
different_fixed_spaces <- function(small, large) {
    if (is_cox(small) || any(small$smooth) || any(large$smooth)) return(FALSE)
    a <- model_of(small)$model; b <- model_of(large)$model
    x <- a$fx$X; z <- b$fx$X
    if (!ncol(x) || is_sparse(x) || is_sparse(z)) return(FALSE)
    if (!isTRUE(a$all_used)) x <- x[used_rows(a$resp), , drop = FALSE]
    if (!isTRUE(b$all_used)) z <- z[used_rows(b$resp), , drop = FALSE]
    if (!ncol(z)) return(any(x != 0))
    matched <- match(colnames(x), colnames(z))
    if (!anyNA(matched) && all(vapply(seq_along(matched), function(j) all(x[, j] == z[, matched[j]]), TRUE))) return(FALSE)
    qr(cbind(z, x))$rank > qr(z)$rank
}

#' Likelihood ratio tests and term deletion
#'
#' With several models, `anova()` computes likelihood ratio tests between successive models, ordered by
#' their number of parameters. With one model, it computes a Wald test of each fixed-effects term adjusted
#' for all others, in which main effects are averaged over the levels of interacting factors (type III
#' tests). These tests do not depend on the contrasts used in the fit. The function `drop1()` computes a likelihood ratio test
#' for each term that can be removed from the model.
#'
#' Fit nested models to the same observations in the same order. For models other than Cox models,
#' `anova()` compares the row names, responses and trial counts of the observations that contribute
#' to the likelihood. For ordinary dense designs, it also omits the test if the fixed effects of the
#' smaller model are outside the span of those of the larger model. The analyst must still check nesting,
#' including the covariance structures, and the comparability of the weights and likelihoods.
#'
#' A test of whether a variance is zero requires care, because zero is on the boundary of the parameter
#' space and the p-value from the chi-squared distribution is then too large. For a single variance
#' in otherwise independent random effects, half of the p-value is appropriate. A note is
#' printed when this situation occurs.
#'
#' If the larger of two models has a reduced-rank term `rr()` that the smaller model does not have, or has with a different rank, the
#' likelihood ratio statistic does not have a chi-squared distribution. In a simulation with 100 groups, the chi-squared test of rank 0
#' against rank 1 at the 5% level rejected in 6.5% of the samples with 4 coefficients and in 36% with 20. The table therefore contains
#' no p-value for this comparison. The function [test_random()] with `method = "bootstrap"` provides one.
#' @param object,... Fitted models. With one model, `anova()` also accepts `ddf`, the degrees of freedom of the F tests, as in [summary.turboglmm()].
#' @param scope Terms to consider, as in [stats::drop1()].
#' @param test Test to report.
#' @return An `anova` table.
#' @name turboglmm-tests
NULL

#' @rdname turboglmm-tests
#' @importFrom stats anova
#' @export
anova.turboglmm <- function(object, ...) {
    dots <- list(...); mods <- c(list(object), dots[vapply(dots, inherits, TRUE, "turboglmm")])
    if (length(mods) == 1L) return(wald_terms(object, if (is.null(dots$ddf)) "auto" else dots$ddf))
    for (m in mods) no_survey(m, "a likelihood ratio test")
    nms <- vapply(as.list(substitute(list(object, ...)))[-1L][c(TRUE, vapply(dots, inherits, TRUE, "turboglmm"))], deparse1, "")
    if (length(unique(vapply(mods, `[[`, 1, "nused"))) > 1L) stop("the models were fitted to different numbers of observations", call. = FALSE)
    if (!any(vapply(mods, is_cox, TRUE))) {
        sample1 <- comparison_sample(mods[[1L]])
        for (m in mods[-1L]) if (!identical(sample1, comparison_sample(m)))
            stop("the models must use the same rows, responses and trial counts in the same order", call. = FALSE)
    }
    if (any(vapply(mods, function(m) isTRUE(m$corrected), TRUE))) {
        mods <- lapply(mods, function(m) suppressMessages(correct_laplace(refit_points(m, 1L))))
        if (!all(vapply(mods, function(m) isTRUE(m$corrected) || !length(m$Sigma), TRUE))) stop("one of the models could not be corrected, so the likelihoods are not comparable; compare the uncorrected fits", call. = FALSE)
    }
    if (any(soft <- vapply(mods, function(m) isTRUE(m$spec$prior$soft), TRUE))) {
        message("models refitted by maximum likelihood without the penalty for separation"); mods[soft] <- lapply(mods[soft], refit_ml, quiet = TRUE)
    }
    reml <- vapply(mods, `[[`, TRUE, "REML"); fixed <- lapply(mods, function(m) sort(names(m$coefficients)))
    if (any(reml) && (!all(reml) || length(unique(fixed)) > 1L)) {
        message("models refitted by maximum likelihood (REML = FALSE) so that their likelihoods are comparable")
        mods <- lapply(mods, refit_ml, quiet = TRUE)
    }
    if (any(vapply(mods, is_cox, TRUE))) {
        comparable_cox(mods); points <- 1L # the number of nodes of a Cox model has a negligible effect; see cox_estimate()
        random <- vapply(mods, function(m) length(m$Sigma) > 0L, TRUE); laplace <- random & vapply(mods, function(m) m$nAGQ == 1L, TRUE)
        if (any(laplace) && any(random & !laplace)) { message("models refitted with the Laplace approximation so that their likelihoods are comparable"); mods[random & !laplace] <- lapply(mods[random & !laplace], function(m) fit_cox(m$spec, m$frame, m$call, m$formula, 1L, m$control, m$REML)) }
    } else
    points <- as.integer(unlist(lapply(mods, function(m) if (length(engine_of(m)$model$factors)) m$nAGQ))) # exact without random effects
    if (length(unique(points)) > 1L) {
        # compare all models under the same approximation
        can <- vapply(mods, function(m) { M <- engine_of(m)$model; !length(M$factors) || quadrature_possible(M) }, TRUE)
        k <- if (all(can)) max(points) else 1L
        message("models refitted with ", if (k == 1L) "the Laplace approximation" else sprintf("%d quadrature points", k), " so that their likelihoods are comparable")
        mods <- lapply(mods, refit_points, k = k)
    }
    fe <- lapply(mods, function(m) names(m$coefficients))
    o <- order(vapply(mods, `[[`, 1, "npar")); mods <- mods[o]
    np <- vapply(mods, `[[`, 1, "npar"); ll <- vapply(mods, `[[`, 1, "loglik")
    chi <- c(NA, pmax(0, 2 * diff(ll))); df <- c(NA, diff(np))
    nonnested <- rep(FALSE, length(mods))
    for (i in which(df > 0)) nonnested[i] <- different_fixed_spaces(mods[[i - 1L]], mods[[i]])
    if (any(nonnested)) {
        warning("likelihood ratio test omitted for models whose fixed effects are not nested", call. = FALSE)
        chi[nonnested] <- df[nonnested] <- NA
    }
    nt <- vapply(mods, function(m) length(m$varpar), 1L); rk <- lapply(mods, reduced_ranks); irregular <- c(FALSE, vapply(seq_along(mods)[-1L], function(i) length(rk[[i]]) > 0L && !identical(rk[[i]], rk[[i - 1L]]), TRUE))
    tab <- data.frame(npar = np, AIC = vapply(mods, stats::AIC, 0), BIC = vapply(mods, stats::BIC, 0), logLik = ll, Chisq = chi, Df = df,
                      "Pr(>Chisq)" = ifelse(df > 0 & !irregular, stats::pchisq(chi, df, lower.tail = FALSE), NA), check.names = FALSE, row.names = make.unique(nms[o]))
    head <- c("Likelihood ratio tests\n", paste0(rownames(tab), ": ", vapply(mods, function(m) deparse1(m$formula), ""), collapse = "\n"),
              if (any(it <- vapply(mods, is_iterative, TRUE))) sprintf("\nNote: log likelihoods from the iterative solver are estimates; the Monte Carlo standard error of Chisq is at most %.2g", max(chisq_error(mods))),
              if (any(irregular)) "\nNote: the chi-squared distribution does not apply to the rank of a reduced-rank term; see test_random(method = \"bootstrap\")",
              if (any(diff(nt)[!irregular[-1L]] != 0)) "\nNote: a test that sets a variance to zero is conservative (see ?anova.turboglmm)")
    structure(tab, heading = head, class = c("anova", "data.frame"))
}

# Contrast matrix of each term. Terms are tested in the parameterization with
# sum-to-zero contrasts, X = X_sum M, so that main effects are averaged over the
# levels of factors they interact with, whatever contrasts the fit used.
term_contrasts <- function(object) {
    M <- model_of(object)$model; tt <- M$fx$terms; X <- M$fx$X; ok <- !is.na(object$coefficients)
    keep <- if (object$family$family %in% c("cumulative", "cox")) colnames(X) != "(Intercept)" else rep(TRUE, ncol(X))
    lab <- attr(tt, "term.labels"); asg <- attr(X, "assign")
    fac <- names(M$fx$contrasts); if (is_sparse(X) && all(attr(tt, "order") <= 1L)) fac <- NULL # without interactions, the tests do not depend on the contrasts
    if (length(fac) && all(ok)) {
        Xs <- stats::model.matrix(tt, stats::model.frame(tt, object$frame, na.action = stats::na.pass, xlev = M$fx$xlev), contrasts.arg = stats::setNames(rep(list("contr.sum"), length(fac)), fac))
        if (ncol(X) > length(attr(Xs, "assign"))) { a <- attr(Xs, "assign"); extra <- which(asg == -1L); Xs <- cbind(Xs, X[, extra, drop = FALSE]); attr(Xs, "assign") <- c(a, rep(-1L, length(extra))) } # smooth terms
        q <- qr(Xs)
        if (q$rank == ncol(X)) {
            C <- qr.coef(q, X); C[abs(C) < 1e-10] <- 0; as <- attr(Xs, "assign")
            return(lapply(stats::setNames(seq_along(lab), lab), function(k) C[as == k, keep, drop = FALSE]))
        }
    }
    asg <- asg[keep]; I <- diag(sum(ok))
    lapply(stats::setNames(seq_along(lab), lab), function(k) I[asg[ok] == k, , drop = FALSE])
}

# b'V^{-1}b
wald_statistic <- function(V, b) { if (length(b) > 60L && length(W <- whitening_cpp(V))) sum((W %*% b)^2) else sum(b * solve(V, b)) }
wald_terms <- function(object, ddf = "auto") {
    ddf <- match.arg(ddf, ddf_choices); b <- object$coefficients; b <- b[!is.na(b)]; V <- vcov_ddf(object, ddf); Ls <- term_contrasts(object); lab <- names(Ls)
    gauss <- length(b) > 0L && (if (ddf == "auto") default_ddf(object) else ddf) != "asymptotic" # F tests
    rows <- lapply(Ls, function(L) {
        q <- nrow(L); if (!q) return(c(NA, 0, NA, NA))
        L <- compact(L); Vi <- sandwich(L, V); bi <- as.numeric(L %*% b); W <- wald_statistic(Vi, bi)
        if (!gauss) return(c(W, q, NA, stats::pchisq(W, q, lower.tail = FALSE)))
        if (ddf == "kenward-roger") { k <- kr_f(object, L); w <- k[["scale"]] * W / q; return(c(w, q, k[["df"]], stats::pf(w, q, k[["df"]], lower.tail = FALSE))) }
        if (!is.null(object$robust)) return(c(W / q, q, nu <- object$robust$m - 1, stats::pf(W / q, q, nu, lower.tail = FALSE)))
        # denominator degrees of freedom from the Satterthwaite values of the
        # independent contrasts, by matching the mean of the F distribution
        d <- f_df(object, L, Vi, ddf)
        c(W / q, q, d, stats::pf(W / q, q, d, lower.tail = FALSE))
    })
    m <- do.call(rbind, rows); if (is.null(m)) stop("the model has no fixed-effects terms to test", call. = FALSE)
    tab <- if (gauss) data.frame("F value" = m[, 1L], Df = m[, 2L], "Den Df" = m[, 3L], "Pr(>F)" = m[, 4L], check.names = FALSE, row.names = lab)
           else data.frame(Chisq = m[, 1L], Df = m[, 2L], "Pr(>Chisq)" = m[, 4L], check.names = FALSE, row.names = lab)
    structure(tab, heading = "Wald tests of fixed-effects terms, each adjusted for the others\n", class = c("anova", "data.frame"))
}

#' @rdname turboglmm-tests
#' @importFrom stats drop1
#' @export
drop1.turboglmm <- function(object, scope, test = c("Chisq", "none"), ...) {
    test <- match.arg(test)
    if (isTRUE(object$corrected)) stop("drop1() is not available after correct_laplace(); use anova() with two corrected fits", call. = FALSE)
    object <- refit_ml(object)
    if (missing(scope)) scope <- stats::drop.scope(object$spec$fixed) else if (!is.character(scope)) scope <- attr(stats::terms(stats::update.formula(object$spec$fixed, scope)), "term.labels")
    fits <- lapply(scope, function(s) {
        sp <- object$spec; sp$fixed <- stats::update.formula(sp$fixed, stats::as.formula(paste("~ . -", s))); environment(sp$fixed) <- environment(object$spec$fixed)
        if (is_cox(object)) return(fit_cox(sp, object$frame, object$call, sp$fixed, object$nAGQ, object$control, FALSE))
        fit_model(build_model(sp, object$frame), sp, object$frame, object$call, sp$fixed, FALSE, object$nAGQ, object, object$control)
    })
    all <- c(list(object), fits); ll <- vapply(all, `[[`, 0, "loglik"); np <- vapply(all, `[[`, 1, "npar")
    tab <- data.frame(Df = c(NA, np[1L] - np[-1L]), AIC = vapply(all, stats::AIC, 0), row.names = c("<none>", scope))
    if (test == "Chisq") { tab$LRT <- c(NA, pmax(0, 2 * (ll[1L] - ll[-1L]))); tab[["Pr(>Chi)"]] <- stats::pchisq(tab$LRT, tab$Df, lower.tail = FALSE) }
    structure(tab, heading = c("Single term deletions\n", paste("Model:", deparse1(object$formula))), class = c("anova", "data.frame"))
}

#' Accuracy of the Laplace approximation
#'
#' The Laplace approximation can be inaccurate for binary data or small counts when there are few
#' observations per level and the variances of the random effects are large. This function estimates
#' how much the estimates would change with a more accurate approximation. The comparison
#' starts at the Laplace estimates obtained by maximum likelihood. If the supplied fit used
#' quadrature, REML or the soft penalty for separation, the model is first refitted to obtain
#' these estimates. The correction itself uses one Newton step.
#'
#' For a model with one grouping factor and at most 3 coefficients per level, the calculation uses the
#' gradient of the log likelihood computed by quadrature. For other models, including those with crossed
#' random effects, it uses the next term of the expansion on which the Laplace approximation is based. In both cases
#' the table reports the change from a single Newton step. A large change therefore indicates that the
#' approximation is inaccurate, but its size is only a rough estimate of the error. When
#' the change is not small compared with the standard errors, quadrature (`nAGQ` in [turboglmm()]) or
#' [correct_laplace()] is preferable.
#' @param object A fitted model.
#' @param draws Number of random draws for one part of the second-order term with several grouping factors.
#' @param points Positive whole number of quadrature points per random effect for a model with one grouping factor.
#' @return A data frame of class `turboglmm_laplace`: for each parameter the estimate, the approximate
#'   corrected estimate, and the change in standard errors. In the data frame, standard deviations are on
#'   the log scale and correlations on the inverse hyperbolic tangent scale, to which their standard errors refer. The printed table
#'   shows them on their original scale. The corrected values are `NA` for covariance matrices that are estimated as singular. The attribute `loglik` holds
#'   the change in log likelihood relative to the Laplace approximation, evaluated at the
#'   Laplace estimates. The attribute `refitted` indicates whether the baseline required a refit.
#'   Coefficients for dispersion, shape, zero inflation and thresholds are on the scales
#'   returned by `vcov(object, component = "all")` and have the corresponding row names.
#' @examples
#' set.seed(4)
#' d <- data.frame(id = factor(rep(1:200, each = 2)), x = rnorm(400))
#' d$y <- rbinom(400, 1, plogis(d$x + 3 * rnorm(200)[d$id]))
#' fit <- turboglmm(y ~ x + (1 | id), d, binomial)
#' check_laplace(fit)
#' @export
check_laplace <- function(object, draws = 200L, points = 15L) {
    if (!object$control$hessian) stop("check_laplace() needs a fit with hessian = TRUE", call. = FALSE)
    if (isTRUE(object$corrected)) stop("this fit has already been corrected; use check_laplace() on the original fit", call. = FALSE)
    no_iterative(object, "check_laplace()"); no_survey(object, "check_laplace()")
    if (!valid_points(points)) stop("'points' must be a positive whole number", call. = FALSE)
    refitted <- object$REML || isTRUE(object$spec$prior$soft) || object$nAGQ > 1L
    object <- refit_ml(object, quiet = TRUE)
    object <- refit_points(object, 1L) # a fit that used quadrature is compared with its Laplace fit
    e <- engine_of(object); M <- e$model; it <- object$internal; psi <- it$psi
    single <- quadrature_possible(M)
    if (!single && several_predictors(object)) stop("with random effects outside the main formula, check_laplace() needs one grouping factor with at most 3 coefficients per level", call. = FALSE)
    engine_set_state_cpp(e$ptr, it$u, it$beta)
    if (!length(M$factors) || exact_gaussian(object)) { delta <- 0; sh <- list(step = 0 * psi, saddle = FALSE) }
    else if (single) {
        sh <- agq_shift(e$ptr, psi, it$hessian, points)
        delta <- engine_eval_cpp(e$ptr, psi, FALSE, FALSE, 1e-16)$value - sh$value
        engine_set_state_cpp(e$ptr, it$u, it$beta)
    } else {
        q <- sum(vapply(M$factors, function(f) f$m * f$K, 1))
        eps <- with_seed(1L, matrix(stats::rnorm(q * draws), q, draws))
        cr <- function(x) engine_correction_cpp(e$ptr, matrix(x), eps)
        delta <- cr(psi); sh <- approx_shift(function(x) -cr(x), psi, it$hessian)
    }
    p <- length(it$beta); nt <- length(it$theta)
    # Use the same parameter transformations as the covariance matrix, including
    # the dependence of ordinal thresholds on the centered covariates.
    b <- all_coef(object)
    est <- c(b, object$varpar)
    change <- c(as.numeric(it$map %*% sh$step),
        if (nt) as.numeric(num_jacobian(function(t) natural_theta(M, t), it$theta) %*% sh$step[p + seq_len(nt)]))
    cor <- est + change
    se <- sqrt(c(diag(object$vcov), diag(object$vcov_varpar)))
    zero <- c(rep(FALSE, length(b)), singular_varpar(object))
    cor[zero] <- NA
    tab <- data.frame(estimate = est, corrected = cor, change.in.se = (cor - est) / se, row.names = make.unique(names(est)))
    structure(tab, scale = c(rep("identity", length(b)), ifelse(startsWith(names(object$varpar), "cor("), "tanh", "exp")), refitted = refitted, loglik = delta, saddle = sh$saddle, method = if (single) sprintf("quadrature with %d points", points) else "second-order expansion", class = c("turboglmm_laplace", "data.frame"))
}
with_seed <- function(seed, expr) {
    old <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv()))
    set.seed(seed); expr
}
largest_laplace_change <- function(x) {
    z <- x$change.in.se
    if (any(!is.na(z))) max(abs(z), na.rm = TRUE) else NA_real_
}
#' @export
print.turboglmm_laplace <- function(x, digits = 3L, ...) {
    single <- startsWith(attr(x, "method"), "quad"); y <- x; class(y) <- "data.frame"; k <- attr(x, "scale"); m <- largest_laplace_change(x)
    back <- function(v) ifelse(k == "exp", exp(v), ifelse(k == "tanh", tanh(v), v)); y$estimate <- back(y$estimate); y$corrected <- back(y$corrected)
    cat(sprintf("Accuracy of the Laplace approximation (%s)\n", attr(x, "method")))
    if (isTRUE(attr(x, "refitted"))) cat("The model was refitted by maximum likelihood with the Laplace approximation.\n")
    cat(sprintf("Laplace estimates and predicted estimates with %s\n\n", if (single) "quadrature" else "the next term of the expansion"))
    print(format(y, digits = digits), ...)
    cat(sprintf("\nChange in log likelihood at the Laplace estimates: %.3f\n", attr(x, "loglik")))
    if (is.na(m)) cat("The effect of the approximation on the estimates could not be assessed.\n")
    else cat(sprintf("Largest predicted change of an estimate: %.2f standard errors. ", m), if (m < 0.1) "The predicted changes in the estimates are small." else if (m < 0.5) "The approximation has a small effect on the estimates."
        else "The approximation has a material effect on the estimates.", "\n", sep = "")
    if (!is.na(m) && m >= 0.1) cat(if (single) "Quadrature, which nAGQ = \"auto\" selects when needed, is more accurate.\n" else "correct_laplace() fits the model with this term.\n")
    if (anyNA(x$corrected)) cat("No prediction is given for covariance matrices that are estimated as singular, for example a variance of zero.\n")
    if (isTRUE(attr(x, "saddle"))) cat("A covariance matrix estimated with less than full rank has full rank under the more accurate likelihood.\n")
    invisible(x)
}

#' Assessment of a fitted model
#'
#' Examines a fitted model for conditions that affect its interpretation: failure to converge,
#' variances of zero and correlations of one, separation, parameters at the limit of their range,
#' overdispersion, inaccuracy of the Laplace approximation, grouping factors with few levels, and doubtful tests of coefficients. Each condition is described in words,
#' together with a possible remedy.
#'
#' The row on tests of coefficients concerns covariates that vary within groups and have no random slope. If the effect of such a covariate differs between groups, its
#' standard error and its p-value are too small. The function fits the model again with a random slope for the covariate, and it reports a
#' problem if the likelihood improves by more than would be expected by chance in 5% of data sets with a constant effect. With more than three
#' such coefficients, those with the strongest signs of variation are examined, and with more than 20,000 rows, a part of the data is used. The same condition
#' leads to a note below the table of `summary()`. For models with overdispersion, the row refers to the p-values as well. A note with 12 or fewer groups states that the data
#' cannot show reliably whether an effect is constant. This note describes the design and can appear even when the model is correct. The absence of a
#' message does not guarantee that a p-value is accurate, in particular for binary responses with small groups. The
#' checks do not depend on the p-values and do not change them.
#' @param object A fitted model.
#' @return A data frame of class `turboglmm_diagnosis` with columns `check`, `status`
#'   (`"ok"`, `"note"`, or `"problem"`), and `detail`.
#' @export
check_fit <- function(object) {
    if (is_cox(object)) return(check_cox(object))
    out <- list(); add <- function(check, status, detail) out[[length(out) + 1L]] <<- data.frame(check = check, status = status, detail = detail)
    f <- object$fit; name <- object$family$family
    if (f$converged) add("convergence", "ok", sprintf("The predicted remaining improvement in the log likelihood is %.1e.", max(f$remaining, 0)))
    if (length(f$at_limit)) add("variance limit", "problem", sprintf("The standard deviation of the random effects %s reached 8 on the logit or log scale, where the likelihood is nearly flat: groups seem to have extra zeros (or a larger dispersion) entirely or not at all. The data do not determine this part of the model; consider leaving it out or replacing it by group-level covariates.", paste(f$at_limit, collapse = " and ")))
    if (!f$converged) add("convergence", "problem", sprintf("The predicted remaining improvement in the log likelihood is %.1e after %d sets of starting values. %s", f$remaining, f$starts,
        if (several_predictors(object) && object$nAGQ == 1L) "With random effects in several parts of the model, the Laplace approximation breaks down where the data say little about them. Remove some random effects outside the main formula, or, with one grouping factor, use nAGQ = 10 or more." else "Simplify the random effects, or use turboglmm_prior()."))
    if (any(object$singular)) for (i in which(object$singular)) {
        k <- nrow(object$Sigma[[i]])
        if (object$smooth[i]) { add("smooth terms", "note", sprintf("%s has a variance of zero: the estimated curve is the simplest one that the basis allows, usually a straight line.", names(object$Sigma)[i])); next }
        if (isTRUE(object$curve[i])) { add("smooth terms", "note", sprintf("The penalized part of %s has a variance of zero: the curves of the levels of '%s' differ only in the part that is not penalized, usually their level and slope.", engine_of(object)$model$terms[[i]]$curve$label, names(object$Sigma)[i])); next }
        add("variance components", "note", if (k == 1L) sprintf("The variance of (%s) is estimated as zero. The estimates are valid, and the term can be removed without changing the fit.", names(object$Sigma)[i])
            else if (is_reduced(engine_of(object)$model$terms[[i]])) sprintf("The estimated covariance matrix for '%s' has a lower rank than the specified d = %d. The estimates of the fixed effects are valid, and a smaller d gives nearly the same fit.", names(object$Sigma)[i], engine_of(object)$model$terms[[i]]$rank)
            else sprintf("The covariance matrix for '%s' has less than full rank: some combination of its %d coefficients has zero variance. The estimates of the fixed effects are valid. A simpler structure such as (x || %s) or cs() may describe the data as well.", names(object$Sigma)[i], k, names(object$Sigma)[i]))
    } else if (length(object$Sigma)) add("variance components", "ok", if (length(reduced_ranks(object))) "No covariance matrix has a lower rank than specified." else "All covariance matrices have full rank.")
    for (z in position_messages(object)) add("range", "note", z)
    for (z in object$survey$checks$warnings) add("survey weights", "note", paste0(toupper(substr(z, 1L, 1L)), substring(z, 2L), "."))
    if (!is.null(s <- object$spec$correlation)) {
        R <- residual_correlation(object)
        if (singular_correlation(object)) add("residual correlation", "problem", sprintf("The correlation matrix %s is estimated as singular, where the likelihood has no maximum. This occurs when there are few groups with rows at all positions. Use a structure with fewer parameters, such as cs() or ar1().", s$label))
        else if (length(R) == 1L && s$type %in% c("ar1", "cs") && abs(R) > 0.999) add("residual correlation", "note", sprintf("The correlation %s is %.4f, so the residuals of a group are nearly constant or alternate in sign, and their variance is estimated imprecisely.", s$label, R))
        else add("residual correlation", "ok", sprintf("The correlation matrix %s has full rank.", s$label))
    }
    few <- object$groups[object$groups < 5L & !vapply(engine_of(object)$model$terms, function(t) dependent_levels(t) && !has_members(t) || is_position(t), TRUE)[!object$smooth]]
    if (length(few)) add("number of levels", "note", sprintf("%s has only %d levels, so its variance is estimated imprecisely; a fixed effect may be preferable.", names(few), few))
    if (is_binomial(name) || name == "cumulative" || is_count(name)) {
        if (separation(object)) add("separation", "problem", "Some coefficients are very large with very large standard errors, and the maximum likelihood estimate is infinite: a covariate (nearly) perfectly predicts a categorical response, or every count is zero for some values of the covariates. Use prior = turboglmm_prior(soft = TRUE) for binary and binomial responses, or turboglmm_prior(beta_sd = 2.5), for finite estimates, or profile likelihood intervals.")
        else if (isTRUE(object$spec$prior$soft)) add("separation", "note", "The fit uses the penalty for separation, which keeps the estimates finite; see turboglmm_prior().")
        else add("separation", "ok", "No sign of separation.")
    }
    separated <- any(vapply(out, function(o) o$check == "separation" && o$status == "problem", TRUE))
    if (!separated && length(object$Sigma) && object$nAGQ == 1L && !object$REML && object$control$hessian && !any(object$singular) &&
        !exact_gaussian(object) && !several_predictors(object) && !is_iterative(object)) {
        lc <- tryCatch(check_laplace(object), error = function(e) NULL)
        m <- largest_laplace_change(lc)
        if (is.na(m)) add("Laplace approximation", "note", "The effect of the approximation on the estimates could not be assessed.")
        else add("Laplace approximation", if (m < 0.1) "ok" else if (m < 0.5) "note" else "problem",
                 sprintf("The largest predicted change is about %.2f standard errors.%s", m, if (m < 0.1) "" else if (startsWith(attr(lc, "method"), "quad")) " Quadrature (nAGQ > 1) is more accurate." else " See check_laplace() for the affected parameters."))
    }
    if (is_iterative(object)) add("Monte Carlo error", if (object$fit$mc_ratio <= 0.1) "ok" else "note", sprintf("The fit used the iterative solver with %d random vectors. The Monte Carlo error of each estimate is at most %.2g of its standard error, and that of the log likelihood is %.2g. The accuracy of the Laplace approximation was not checked.", object$fit$probes, object$fit$mc_ratio, object$fit$mc_loglik))
    if (object$nAGQ > 1L) { ch <- object$fit$agq_change
        if (is.null(ch) || !is.finite(ch)) add("quadrature", "ok", sprintf("The fit used %d quadrature points, as requested.", object$nAGQ))
        else if (ch < 0.05) add("quadrature", "ok", sprintf("%d quadrature points were chosen; more would change no estimate by more than 0.05 standard errors.", object$nAGQ))
        else add("quadrature", "note", sprintf("The limit of the automatic choice was reached with %d points; the estimates may still change by about %.2f standard errors with more. Set nAGQ to a larger number to check.", object$nAGQ, ch)) }
    if (length(object$aux$disp) == 1L && !length(known_phi(object))) {
        a <- object$aux$disp[[1L]]
        lim <- switch(name, nbinom2 = , truncated_nbinom2 = a > 8, nbinom1 = , truncated_nbinom1 = a < -7, betabinomial = a > 9, FALSE)
        if (isTRUE(lim)) add("dispersion", "note", sprintf("The dispersion parameter is at the limit where the %s family equals the simpler %s family; the simpler one is sufficient.", name, if (name == "betabinomial") "binomial" else sub("nbinom[12]", "poisson", name)))
    }
    if (!is.null(object$aux$zi) && length(object$aux$zi) == 1L && object$aux$zi[[1L]] < -7) add("zero inflation", "note", "The zero-inflation probability is estimated as zero; ziformula can be removed.")
    if (name == "poisson" || (name == "binomial" && any(engine_of(object)$model$resp$size > 1))) {
        r <- residuals.turboglmm(object, "pearson"); q <- sum(r^2, na.rm = TRUE) / object$nused
        if (q > 1.3) add("overdispersion", "problem", sprintf("The mean squared Pearson residual is %.2f, where about 1 (or less) is expected. Standard errors are probably too small; consider %s.", q, if (name == "poisson") "nbinom2()" else "betabinomial()"))
        else add("overdispersion", "ok", sprintf("The mean squared Pearson residual is %.2f.", q))
    }
    for (z in test_rows(object)) add("tests of coefficients", z[[1L]], z[[2L]])
    structure(do.call(rbind, out), class = c("turboglmm_diagnosis", "data.frame"))
}
#' @export
print.turboglmm_diagnosis <- function(x, ...) {
    for (i in seq_len(nrow(x))) cat(sprintf("[%s] %s\n", x$status[i], x$check[i]), paste(strwrap(x$detail[i], width = 78, indent = 2, exdent = 2), collapse = "\n"), "\n", sep = "")
    invisible(x)
}

# ---- other packages -----------------------------------------------------------

#' @exportS3Method emmeans::recover_data
recover_data.turboglmm <- function(object, ...) {
    fcall <- object$call; fcall$formula <- object$spec$fixed
    emmeans::recover_data(fcall, object$xterms, object$na.action, frame = object$frame, ...)
}
#' @exportS3Method emmeans::emm_basis
emm_basis.turboglmm <- function(object, trms, xlev, grid, ddf = "auto", ...) {
    M <- (if (is_cox(object)) model_of(object) else engine_of(object))$model; if (length(M$fx$matrix_terms)) stop("emmeans is not available for models with a sparse matrix in the formula; use predict() or average_predictions()", call. = FALSE)
    if (any(object$smooth)) stop("emmeans is not available for models with smooth terms; use predict() with re.form = NA", call. = FALSE)
    m <- stats::model.frame(trms, grid, na.action = stats::na.pass, xlev = xlev)
    X <- stats::model.matrix(trms, m, contrasts.arg = object$contrasts)
    if (object$family$family %in% c("cumulative", "cox")) { # the thresholds or the baseline hazard take the place of the intercept
        X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
    }
    b <- object$coefficients; ok <- !is.na(b)
    nbasis <- if (all(ok)) estimability::all.estble else { X0 <- M$fx$X; if (is_cox(object)) X0 <- scale(X0[, names(b), drop = FALSE], scale = FALSE); estimability::nonest.basis(qr(X0)) }
    dffun <- function(k, dfargs) dfargs$f(dfargs$object, matrix(k[dfargs$ok], 1L), dfargs$ddf)
    misc <- list()
    if (object$family$link != "identity") misc <- emmeans::.std.link.labels(object$family, misc)
    list(X = X, bhat = as.numeric(b), nbasis = nbasis, V = vcov_ddf(object, ddf), dffun = dffun, dfargs = list(object = object, ok = ok, f = coef_df, ddf = ddf), misc = misc)
}

#' @exportS3Method generics::tidy
tidy.turboglmm <- function(x, effects = c("fixed", "ran_pars"), conf.int = FALSE, conf.level = 0.95, ddf = "auto", ...) {
    out <- list()
    if ("fixed" %in% effects) {
        tb <- summary.turboglmm(x, ddf = ddf)$coefficients
        for (k in names(tb)) { m <- tb[[k]]; nc <- ncol(m)
            d <- data.frame(effect = "fixed", component = k, group = NA_character_, term = rownames(m), estimate = m[, 1L], std.error = m[, "Std. Error"], statistic = m[, nc - 1L], p.value = m[, nc])
            if (conf.int) { q <- stats::qnorm((1 + conf.level) / 2); d$conf.low <- d$estimate - q * d$std.error; d$conf.high <- d$estimate + q * d$std.error
                if (k == "cond") { ci <- confint.turboglmm(x, level = conf.level, ddf = ddf); d[match(rownames(ci), d$term), c("conf.low", "conf.high")] <- ci } }
            out[[length(out) + 1L]] <- d }
    }
    if ("ran_pars" %in% effects && length(x$Sigma)) {
        v <- as.data.frame(VarCorr.turboglmm(x, 1)); s <- is.na(v$var2)
        d <- data.frame(effect = "ran_pars", component = "cond", group = v$grp, term = ifelse(s, paste0("sd__", ifelse(is.na(v$var1), "Observation", v$var1)), paste0("cor__", v$var1, ".", v$var2)), estimate = v$sdcor, std.error = NA_real_, statistic = NA_real_, p.value = NA_real_)
        for (t in Filter(is_position, model_of(x)$model$terms)) { k <- if (t$type == "ar1") "cor" else "range"; z <- x$varpar[[paste0(k, "(", t$names, "|", t$name, ")")]]
            d <- rbind(d, data.frame(effect = "ran_pars", component = "cond", group = t$name, term = paste0(k, "__", t$names), estimate = if (k == "cor") tanh(z) else exp(z), std.error = NA_real_, statistic = NA_real_, p.value = NA_real_)) }
        if (conf.int) d$conf.low <- d$conf.high <- NA_real_
        out[[length(out) + 1L]] <- d
    }
    d <- do.call(rbind, out); rownames(d) <- NULL
    if (requireNamespace("tibble", quietly = TRUE)) tibble::as_tibble(d) else d
}
#' @exportS3Method generics::glance
glance.turboglmm <- function(x, ...) {
    d <- if (inherits(x, "svyglmm")) data.frame(nobs = x$nused, sigma = sigma.turboglmm(x), df = x$robust$m - 1) else data.frame(nobs = x$nused, sigma = sigma.turboglmm(x), logLik = x$loglik, AIC = stats::AIC(x), BIC = stats::BIC(x), deviance = -2 * x$loglik, df.residual = x$nused - x$npar)
    if (requireNamespace("tibble", quietly = TRUE)) tibble::as_tibble(d) else d
}

# Monte Carlo standard error of each likelihood ratio statistic. The same random vectors are
# used in every fit, so the errors of models with the same grouping factors largely cancel.
chisq_error <- function(mods) vapply(seq_along(mods)[-1L], function(k) {
    a <- mods[[k - 1L]]$fit; b <- mods[[k]]$fit; x <- a$mc_draws; y <- b$mc_draws; n <- length(x)
    if (n && n == length(y) && identical(mods[[k - 1L]]$groups, mods[[k]]$groups)) return(2 * stats::sd(x - y) / sqrt(n))
    2 * sqrt(sum(vapply(list(a, b), function(f) if (isTRUE(f$iterative)) f$mc_loglik^2 else 0, 0)))
}, 0)

# Profile likelihood intervals for standard deviations and correlations. For a scalar function g of the
# parameters, the minimizer of -log L + k (g - t)^2 / 2 minimizes -log L among all parameters with the same
# value of g, because the penalty depends on g only. It is therefore a point on the profile of g for every
# target t, and the limits are found by varying t until the profile has decreased by the critical value.
profile_varpar <- function(object, which, level) {
    M <- engine_of(object)$model; it <- object$internal; p <- if (object$REML) 0L else length(it$beta); nt <- length(it$theta); ti <- p + seq_len(nt); gh <- if (object$nAGQ > 1L) gauss_hermite(object$nAGQ)
    ptr <- small_engine(object); est <- object$varpar; cor <- startsWith(names(est), "cor("); psi0 <- c(if (!object$REML) it$beta, it$theta, it$aux)
    nat <- function(theta) { v <- natural_theta(M, theta); ifelse(cor, tanh(v), exp(v)) } # on the original scale
    value <- function(psi) { # -log L with its gradient
        r <- if (is.null(gh)) engine_eval_cpp(ptr, psi, object$REML, TRUE, 1e-12) else { v <- engine_agq_value_cpp(ptr, psi, gh$node, log(gh$weight), TRUE); list(value = as.numeric(v), gradient = attr(v, "gradient")) }
        if (!is.finite(r$value) || !all(is.finite(r$gradient))) list(value = 1e10, gradient = 0 * psi) else r }
    reset <- function() engine_set_state_cpp(ptr, it$u, it$beta)
    reset(); base <- value(psi0)$value; cut <- stats::qchisq(level, 1) / 2; H <- it$hessian; scale <- if (length(H) && all(diag(H) > 0)) sqrt(diag(H)) else rep(1, length(psi0))
    out <- t(vapply(which, function(i) {
        g <- function(psi) nat(psi[ti])[i]; g0 <- g(psi0); se <- sqrt(object$vcov_varpar[i, i]) * (if (cor[i]) 1 - g0^2 else g0)
        # the change of g for a step of one unit of information in theta, for estimates at or near the boundary, where se is useless
        near <- max(vapply(ti, function(k) { p1 <- psi0; p1[k] <- p1[k] + 1 / scale[k]; v <- abs(g(p1) - g0); if (is.finite(v)) v else 0 }, 0))
        if (!is.finite(se) || se <= 0) se <- near; se <- if (cor[i]) min(max(se, 1e-3), 0.5) else min(max(se, 0.1 * near), max(g0, near))
        k <- 4 / se^2; last <- psi0
        at <- function(t) { # one point of the profile: g and the decrease of the log likelihood
            f <- function(x) { psi <- x / scale; g1 <- g(psi); value(psi)$value - base + k * (g1 - t)^2 / 2 }
            d <- function(x) { psi <- x / scale; g1 <- g(psi); G <- value(psi)$gradient; dg <- numeric(length(psi)); dg[ti] <- num_jacobian(function(th) nat(th)[i], psi[ti]); (G + k * (g1 - t) * dg) / scale }
            o <- stats::nlminb(last * scale, f, d, control = list(rel.tol = 1e-12, abs.tol = 0, iter.max = 200, eval.max = 300)); psi <- o$par / scale; if (is.finite(o$objective) && o$objective < 1e9) last <<- psi
            c(g(psi), value(psi)$value - base) }
        side <- function(s) {
            last <<- psi0; reset(); a <- 0; fa <- -cut; ga <- g0; b <- 1.96; edge <- if (cor[i]) s else if (s < 0) 0 else Inf
            for (j in 1:14) { r <- at(g0 + s * b * se); if (r[2L] >= cut) break; a <- b; fa <- r[2L] - cut; ga <- r[1L]; if (abs(ga - edge) < 1e-4 * max(1, g0)) return(edge); b <- b * 1.5 }
            if (r[2L] < cut) return(edge)
            res <- r[1L]; stats::uniroot(function(t) { r <- at(g0 + s * t * se); res <<- r[1L]; r[2L] - cut }, c(a, b), f.lower = fa, f.upper = r[2L] - cut, tol = 1e-3)
            res }
        c(side(-1), side(1)) }, numeric(2L)))
    reset_engine(object); out
}
