# Smooth terms s() and t2() in the fixed part of the formula. mgcv supplies the
# basis and its representation as a mixed model: the part of a smooth that the
# penalty does not affect becomes fixed effects, and the rest becomes random
# coefficients that are independent with one common variance.

# Removes smooth terms from the right-hand side of a formula.
extract_smooths <- function(fixed) {
    if (!inherits(fixed, "formula") || length(fixed) != 3L) return(list(fixed = fixed, smooths = NULL)) # reported by parse_formula()
    calls <- list()
    head_of <- function(e) if (is.call(e) && is.name(e[[1L]])) as.character(e[[1L]]) else ""
    strip <- function(e) {
        h <- head_of(e)
        if (h == "(") { x <- strip(e[[2L]]); return(if (!is.null(x)) call("(", x)) }
        if (h == "+" && length(e) == 3L) { l <- strip(e[[2L]]); r <- strip(e[[3L]]); return(if (is.null(l)) r else if (is.null(r)) l else call("+", l, r)) }
        if (h == "-" && length(e) == 3L) { l <- strip(e[[2L]]); return(call("-", if (is.null(l)) 1 else l, e[[3L]])) }
        if (h %in% c("s", "t2")) { calls[[length(calls) + 1L]] <<- e; return(NULL) }
        if (h %in% c("te", "ti") && length(all.vars(e)) > 1L) stop(sprintf("%s() is not available because its penalties overlap; use t2() instead", h), call. = FALSE)
        e
    }
    rhs <- strip(fixed[[3L]])
    inside <- function(e) is.call(e) && (head_of(e) %in% c("s", "t2") || any(vapply(as.list(e)[-1L], inside, TRUE)))
    if (!is.null(rhs) && inside(rhs)) stop("smooth terms can only be added to the model, not used in interactions; use the argument 'by' of s()", call. = FALSE)
    if (!length(calls)) return(list(fixed = fixed, smooths = NULL))
    if (!requireNamespace("mgcv", quietly = TRUE)) stop("smooth terms need the package mgcv", call. = FALSE)
    fixed[[3L]] <- if (is.null(rhs)) 1 else rhs
    list(fixed = fixed, smooths = calls)
}

# Bases, transformed designs, and random-effects terms for the smooths.
build_smooths <- function(calls, frame, env) {
    fns <- list2env(list(s = mgcv::s, t2 = mgcv::t2), parent = env); parts <- list()
    for (cl in calls) { spec <- eval(cl, fns); nodes <- spline_nodes(spec, frame)
      for (sm in mgcv::smoothCon(spec, data = if (is.null(nodes)) frame else nodes, absorb.cons = as.character(cl[[1L]]) != "t2")) {
        re <- mgcv::smooth2random(sm, "", type = 2); shift <- NULL
        if (!is.null(nodes)) { # from the nodes to all rows, centered over the rows
            at <- function(X) { X <- as.matrix(X); matrix(vapply(seq_len(ncol(X)), function(j) stats::splinefun(nodes[[1L]], X[, j], method = "natural")(frame[[spec$term]]), numeric(nrow(frame))), nrow(frame)) }
            Xf <- at(re$Xf); rand <- lapply(re$rand, at); shift <- list(fixed = colMeans(Xf), rand = lapply(rand, colMeans))
            re$Xf <- sweep(Xf, 2L, shift$fixed); re$rand <- Map(function(Z, m) sweep(Z, 2L, m), rand, shift$rand)
        }
        if (isTRUE(re$fixed)) re <- list(Xf = sm$X, rand = list(), unpenalized = TRUE)
        # mgcv centers t2() differently for fitting and for prediction. Its constant is
        # in the unpenalized part, so remove it here: center those columns, and drop
        # the one that then depends on the others.
        drop_constant <- NULL
        if (inherits(sm, "t2.smooth") && length(re$Xf)) {
            Xf <- as.matrix(re$Xf); mu <- colMeans(Xf); Xc <- sweep(Xf, 2L, mu)
            varies <- which(colMeans(Xc^2) > 1e-16 * colMeans(Xf^2)) # a constant column leaves only rounding error
            q <- qr(Xc[, varies, drop = FALSE], tol = 1e-8)
            drop_constant <- list(mean = mu, keep = varies[sort(q$pivot[seq_len(q$rank)])]); re$Xf <- Xc[, drop_constant$keep, drop = FALSE]
        }
        parts[[length(parts) + 1L]] <- list(sm = sm, re = re, label = sm$label, drop_constant = drop_constant, shift = shift)
    } }
    lab <- make.unique(vapply(parts, `[[`, "", "label")); terms <- list(); X <- NULL
    for (i in seq_along(parts)) {
        Xf <- unname(as.matrix(parts[[i]]$re$Xf)); nf <- if (length(Xf)) ncol(Xf) else 0L
        parts[[i]]$label <- lab[i]; parts[[i]]$fixed <- if (nf) paste0(lab[i], ".fixed", if (nf > 1L) seq_len(nf)) else character()
        if (nf) { colnames(Xf) <- parts[[i]]$fixed; X <- cbind(X, Xf) }
        nr <- length(parts[[i]]$re$rand)
        for (j in seq_len(nr)) {
            Z <- unname(as.matrix(parts[[i]]$re$rand[[j]])); attributes(Z) <- list(dim = dim(Z)); k <- ncol(Z); nm <- if (nr > 1L) paste0(lab[i], ".", j) else lab[i]
            colnames(Z) <- paste0(nm, ".", seq_len(k)); rms <- sqrt(mean(Z^2))
            terms[[length(terms) + 1L]] <- list(name = nm, label = "smooth", type = "homdiag", k = k, names = colnames(Z), xlev = NULL, known = FALSE, extra = matrix(0, 0L, 0L),
                                                A = diag(1 / rms, k), Z = Z, f = factor(rep("all", nrow(Z))), levels = "all", fname = paste0(nm, " (smooth)"), smooth = c(i, j))
        }
    }
    list(parts = parts, terms = terms, X = X)
}

# For a default thin plate spline s(x) of one variable with many distinct values,
# 1000 of those values at which to build the basis; NULL for other smooths. The basis
# functions are natural cubic splines with knots at the values used to build
# them, so natural spline interpolation gives their exact values at all rows. mgcv
# itself uses at most 2000 of the distinct values as knots.
spline_nodes <- function(spec, frame) {
    if (!inherits(spec, "tp.smooth.spec") || length(spec$term) != 1L || spec$by != "NA" || !all(is.na(spec$p.order)) || length(spec$xt) || isTRUE(spec$fixed) || !is.null(spec$id)) return(NULL)
    x <- frame[[spec$term]]; if (!is.numeric(x) || spec$bs.dim > 200L) return(NULL)
    u <- sort(unique(as.numeric(x))); if (length(u) <= 2000L) return(NULL)
    stats::setNames(data.frame(u[round(seq(1, length(u), length.out = 1000L))]), spec$term)
}

# Designs of the smooths at new data, in the coordinates of the fit.
smooth_design <- function(part, newdata) {
    X <- mgcv::PredictMat(part$sm, newdata); re <- part$re
    if (isTRUE(re$unpenalized)) return(list(Xf = X, rand = list()))
    if (!is.null(re$trans.U)) X <- X %*% re$trans.U
    if (!is.null(re$trans.D)) X <- sweep(X, 2L, re$trans.D, "*")
    fixed <- X[, re$pen.ind == 0, drop = FALSE]
    if (!is.null(k <- part$drop_constant)) fixed <- sweep(fixed, 2L, k$mean)[, k$keep, drop = FALSE]
    index <- re$pen.ind
    X[, re$rind] <- X[, re$pen.ind != 0]; index[re$rind] <- index[index > 0]
    rand <- lapply(seq_along(re$rand), function(j) X[, index == j, drop = FALSE])
    if (!is.null(m <- part$shift)) { fixed <- sweep(fixed, 2L, m$fixed); rand <- Map(function(Z, v) sweep(Z, 2L, v), rand, m$rand) }
    list(Xf = fixed, rand = rand)
}
is_smooth <- function(t) !is.null(t$smooth)

# Joint covariance matrix of the random coefficients of term i, given the variance
# parameters, including the uncertainty of the fixed effects.
smooth_variance <- function(object, i) {
    M <- engine_of(object)$model; t <- M$terms[[i]]
    Z <- lapply(seq_along(M$terms), function(j) if (j == i) diag(t$k) else matrix(0, t$k, M$terms[[j]]$k))
    lev <- lapply(seq_along(M$terms), function(j) rep(if (j == i) 1L else 0L, t$k))
    newrow_variance(object, matrix(0, t$k, ncol(object$internal$B)), Z, lev, theta = FALSE)
}

#' Estimated smooth terms
#'
#' Summarizes the smooth terms `s()` and `t2()` of a model by their effective degrees of freedom and
#' their estimated curves.
#'
#' Smooth terms are specified as in `mgcv`, for example `y ~ s(x) + s(z, k = 20, by = group) + (1 | id)`.
#' The smoothing parameters are estimated together with the other variances, by restricted maximum
#' likelihood when `REML = TRUE`. For a function of two variables, `s(x, z)` is appropriate when the
#' variables have the same units and `t2(x, z)` when they do not.
#'
#' The effective degrees of freedom measure the complexity of a curve; a straight line has one. They are
#' computed as the number of fixed coefficients of the smooth plus, for each of its random coefficients
#' with variance \eqn{\sigma^2}, one minus the ratio of the conditional variance to \eqn{\sigma^2}.
#' @param object A fitted model.
#' @param n Number of points for each curve.
#' @param level Level of the pointwise intervals.
#' @return `smooth_terms()` returns a data frame with one row per smooth, containing the number of coefficients,
#'   the effective degrees of freedom, and the standard deviation of the random coefficients. `smooth_estimates()`
#'   returns a data frame with the curve of each smooth of one numeric variable on an even grid, with pointwise
#'   intervals. The curves are centered and are on the scale of the linear predictor.
#' @examples
#' set.seed(1)
#' d <- data.frame(x = runif(300), id = factor(rep(1:30, 10)))
#' d$y <- sin(2 * pi * d$x) + rnorm(30, sd = 0.5)[d$id] + rnorm(300, sd = 0.4)
#' fit <- turboglmm(y ~ s(x) + (1 | id), d)
#' smooth_terms(fit)
#' e <- smooth_estimates(fit)
#' plot(e$value, e$estimate, type = "l")
#' lines(e$value, e$lower, lty = 2); lines(e$value, e$upper, lty = 2)
#' @export
smooth_terms <- function(object) {
    M <- engine_of(object)$model; parts <- M$smooths; if (is.null(parts)) stop("the model has no smooth terms", call. = FALSE)
    which_part <- vapply(M$terms, function(t) if (is_smooth(t)) t$smooth[1L] else 0, 0)
    do.call(rbind, lapply(seq_along(parts), function(i) {
        idx <- which(which_part == i); nf <- length(parts[[i]]$fixed)
        r <- vapply(idx, function(j) { s2 <- object$Sigma[[j]][1L]; k <- M$terms[[j]]$k; if (s2 <= 0) 0 else max(0, k - sum(smooth_variance(object, j)) / s2) }, 0)
        data.frame(smooth = parts[[i]]$label, coefficients = nf + sum(vapply(M$terms[idx], `[[`, 1L, "k")), edf = nf + sum(r), sd = paste(format(sqrt(vapply(object$Sigma[idx], `[`, 0, 1L)), digits = 3L, trim = TRUE), collapse = ", "))
    }))
}
#' @rdname smooth_terms
#' @export
smooth_estimates <- function(object, n = 100L, level = 0.95) {
    M <- engine_of(object)$model; parts <- M$smooths; if (is.null(parts)) stop("the model has no smooth terms", call. = FALSE)
    bn <- names(object$coefficients)[!is.na(object$coefficients)]; q <- stats::qnorm((1 + level) / 2)
    out <- lapply(seq_along(parts), function(i) {
        sm <- parts[[i]]$sm; v <- sm$term
        if (length(v) != 1L || !is.numeric(x <- object$frame[[v]])) return(NULL)
        nd <- stats::setNames(data.frame(seq(min(x), max(x), length.out = n)), v)
        if (sm$by != "NA") nd[[sm$by]] <- if (is.factor(b <- object$frame[[sm$by]])) factor(rep(sm$by.level, n), levels = levels(b)) else 1
        D <- smooth_design(parts[[i]], nd); X <- matrix(0, n, length(bn), dimnames = list(NULL, bn)); k <- intersect(parts[[i]]$fixed, bn)
        if (length(k)) X[, k] <- D$Xf[, match(k, parts[[i]]$fixed)]
        Z <- lapply(M$terms, function(t) if (is_smooth(t) && t$smooth[1L] == i) D$rand[[t$smooth[2L]]] else matrix(0, n, t$k)); lev <- lapply(M$terms, function(t) rep(if (is_smooth(t) && t$smooth[1L] == i) 1L else 0L, n))
        est <- as.numeric(X %*% object$coefficients[bn]); for (j in seq_along(Z)) if (lev[[j]][1L]) est <- est + as.numeric(Z[[j]] %*% object$ranef[[j]][1L, ])
        se <- sqrt(pmax(if (length(Z)) newrow_variance(object, X, Z, lev) else rowSums((X %*% vcov.turboglmm(object)) * X), 0))
        data.frame(smooth = parts[[i]]$label, variable = v, value = nd[[v]], estimate = est, std.error = se, lower = est - q * se, upper = est + q * se)
    })
    do.call(rbind, out)
}
