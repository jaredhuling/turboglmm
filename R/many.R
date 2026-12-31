#' Fit the same model to many responses
#'
#' Studies of gene expression, brain images, or panels of outcomes often require the same
#' mixed model for a large number of responses. This function fits the model to each response,
#' collects the estimates in data frames, and adjusts the p-values for multiple testing. The
#' responses are fitted separately, so the total time is approximately proportional to their number, and
#' `cores` divides them among several processes.
#' @param formula One-sided formula with the fixed and random effects, for example `~ x + (1 | id)`.
#' @param data Data frame with the covariates and grouping factors.
#' @param responses A matrix or data frame with one column per response and one row per row of `data`, or the names of columns of `data`.
#' @param family,... Passed to [turboglmm()]. `subset` and `na.action` are not available.
#' @param ddf Degrees of freedom for the tests, as in [summary.turboglmm()]; `NULL` uses the default
#'   of that function. Normal tests, `"asymptotic"`, yield too many small p-values when there are few groups,
#'   which matters particularly when many responses are screened. In a simulation of 4,000 negative binomial
#'   responses with no treatment effect and a treatment assigned to 15 of 30 groups, normal tests
#'   rejected 0.30% of the null hypotheses at the 0.1% level, compared with 0.08% for the default.
#' @param cores Number of processes (forking; not on Windows). Each process uses one thread.
#' @return A list of class `turboglmm_many` with three data frames. `coefficients` has one row per
#'   response and coefficient, with p-values adjusted over the responses for each coefficient by the
#'   method of Benjamini and Hochberg (1995), using [stats::p.adjust()] with `method = "BH"`. `varpar` contains the standard deviations and correlations of the
#'   random effects, and `fits` contains the log likelihood, AIC, dispersion, convergence, and any warning or
#'   error. A response with missing values is fitted to its observed rows, and a response that cannot be
#'   fitted has missing results.
#' @references Benjamini, Y. and Hochberg, Y. (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society: Series B*, 57(1), 289-300. \doi{10.1111/j.2517-6161.1995.tb02031.x}
#' @examples
#' set.seed(1)
#' d <- data.frame(id = factor(rep(1:20, each = 5)), x = rnorm(100))
#' Y <- sapply(1:10, function(j) rpois(100, exp(1 + 0.2 * (j > 5) * d$x + 0.4 * rnorm(20)[d$id])))
#' colnames(Y) <- paste0("gene", 1:10)
#' turboglmm_many(~ x + (1 | id), d, Y, poisson)
#' @export
turboglmm_many <- function(formula, data, responses, family = stats::gaussian(), ..., ddf = NULL, cores = 1L) {
    if (!inherits(formula, "formula") || length(formula) != 2L) stop("'formula' must be one-sided, for example ~ x + (1 | id)", call. = FALSE)
    data <- as.data.frame(data); dots <- list(...)
    if (is.null(fixed_theta(family))) family <- resolve_family(family, parent.frame())
    if (any(c("subset", "na.action") %in% names(dots))) stop("'subset' and 'na.action' are not available in turboglmm_many()", call. = FALSE)
    Y <- if (is.character(responses)) data[responses] else as.data.frame(responses, stringsAsFactors = FALSE)
    if (nrow(Y) != nrow(data)) stop(sprintf("'responses' has %d rows but 'data' has %d", nrow(Y), nrow(data)), call. = FALSE)
    if (is.null(names(Y))) names(Y) <- paste0("y", seq_along(Y))
    names(Y) <- make.unique(names(Y)); env <- environment(formula)
    if (is.character(responses) && "." %in% all.vars(formula))
        data <- data[setdiff(names(data), setdiff(responses, all.vars(formula)))]
    key <- ".response"
    while (key %in% c(names(data), all.vars(formula))) key <- paste0(key, "_")
    f <- stats::as.formula(call("~", as.name(key), formula[[2L]]), env = env)
    call_fit <- function(y, ...) { d <- data; d[[key]] <- y; do.call(turboglmm, c(list(f, d, family), dots, list(...))) }
    complete <- !vapply(Y, anyNA, TRUE); shared <- NULL
    if (any(complete) && family$family != "cumulative") {
        ctl <- if (is.null(dots$control)) turboglmm_control() else dots$control; ctl$setup_only <- TRUE
        d2 <- dots; d2$control <- NULL; d <- data
        for (y in Y[complete]) { # a response that the family does not allow is reported in its own row
            d[[key]] <- y; shared <- tryCatch(do.call(turboglmm, c(list(f, d, family), d2, list(control = ctl))), error = function(e) NULL)
            if (!is.null(shared)) break
        }
        if (!is.null(shared)) { rows <- seq_len(nrow(data)); if (!is.null(a <- attr(shared$frame, "na.action"))) rows <- rows[-a]; shared$control$setup_only <- NULL }
    }
    one <- function(j) {
        notes <- character(); note <- function(m) notes <<- c(notes, sub("\n$", "", conditionMessage(m)))
        fit <- withCallingHandlers(tryCatch({
            if (is.null(shared) || !complete[j]) call_fit(Y[[j]])
            else {
                y <- Y[[j]][rows]; M <- shared$M; frame <- shared$frame; frame[[1L]] <- y
                M <- replace_response(M, shared$spec, frame, y)
                fit_model(M, shared$spec, frame, shared$call, shared$formula, shared$REML, shared$nAGQ, NULL, shared$control)
            }
        }, error = function(e) { note(e); NULL }), warning = function(w) { note(w); invokeRestart("muffleWarning") }, message = function(m) { note(m); invokeRestart("muffleMessage") })
        info <- data.frame(response = names(Y)[j], logLik = NA_real_, AIC = NA_real_, dispersion = NA_real_, converged = FALSE, note = paste(notes, collapse = "; "))
        if (is.null(fit)) return(list(info = info))
        info$logLik <- fit$loglik; info$AIC <- stats::AIC(fit); info$converged <- fit$fit$converged
        if (length(fit$aux$disp) == 1L) info$dispersion <- exp(fit$aux$disp[[1L]])
        s <- (if (is.null(ddf)) summary.turboglmm(fit) else summary.turboglmm(fit, ddf = ddf))$coefficients$cond; nc <- ncol(s); v <- fit$varpar
        list(info = info, coef = if (!is.null(s)) data.frame(response = names(Y)[j], term = rownames(s), estimate = s[, 1L], std.error = s[, 2L], statistic = s[, nc - 1L], p.value = s[, nc], row.names = NULL),
             varpar = if (length(v)) data.frame(response = names(Y)[j], parameter = names(v), estimate = ifelse(startsWith(names(v), "cor("), tanh(v), exp(v)), row.names = NULL))
    }
    if (cores > 1L && .Platform$OS.type != "windows") {
        r <- parallel::mclapply(seq_along(Y), function(j) { set_threads_cpp(1L); one(j) }, mc.cores = cores)
        bad <- vapply(r, function(x) !is.list(x), TRUE)
        r[bad] <- lapply(which(bad), function(j) list(info = data.frame(response = names(Y)[j], logLik = NA_real_, AIC = NA_real_, dispersion = NA_real_, converged = FALSE, note = "the process failed")))
    } else r <- lapply(seq_along(Y), one)
    co <- do.call(rbind, lapply(r, `[[`, "coef")); if (!is.null(co)) co$p.adjusted <- stats::ave(co$p.value, co$term, FUN = function(p) stats::p.adjust(p, "BH"))
    structure(list(coefficients = co, varpar = do.call(rbind, lapply(r, `[[`, "varpar")), fits = do.call(rbind, lapply(r, `[[`, "info")), formula = formula, family = family), class = "turboglmm_many")
}
#' @export
print.turboglmm_many <- function(x, n = 10L, ...) {
    k <- nrow(x$fits); bad <- sum(!x$fits$converged)
    cat(sprintf("%d responses, family %s (%s link), model %s\n", k, x$family$family, x$family$link, deparse1(x$formula)))
    if (bad) cat(sprintf("%d did not converge or failed; see the component 'fits'\n", bad))
    co <- x$coefficients
    if (!is.null(co)) { co <- co[co$term != "(Intercept)", ]; co <- co[order(co$p.value), ]; if (nrow(co)) { cat("\nSmallest p-values:\n"); print(utils::head(co, n), row.names = FALSE, digits = 3) } }
    invisible(x)
}
#' @export
as.data.frame.turboglmm_many <- function(x, ...) x$coefficients
