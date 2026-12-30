# Smooth terms s() and t2() in the fixed part of the formula. mgcv supplies the
# basis and its representation as a mixed model: the part of a smooth that the
# penalty does not affect becomes fixed effects, and the rest becomes random
# coefficients that are independent with one common variance. Smooths with one curve or
# coefficient for each level of a factor, s(x, id, bs = "fs") and s(id, bs = "re"), become ordinary
# random-effects terms with this factor, so that only the columns of a row's own level are stored.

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

smooth_functions <- function(env) list2env(list(s = mgcv::s, t2 = mgcv::t2), parent = env)

# Separates s(x, id, bs = "fs") and s(id, bs = "re") from the other smooths and returns them as random-effects terms.
# The variables decide which of them is the grouping factor, as in mgcv.
split_group_smooths <- function(calls, data, env) {
    bars <- list(); keep <- rep(TRUE, length(calls)); join <- function(op, e) Reduce(function(a, b) call(op, a, b), e)
    for (i in seq_along(calls)) {
        spec <- eval(calls[[i]], smooth_functions(env)); shown <- deparse1(calls[[i]])
        if (!is.null(spec$sp)) stop(sprintf("the argument 'sp' in %s is not available, because the smoothing parameters are estimated", shown), call. = FALSE)
        if (!is.null(spec$id)) stop(sprintf("the argument 'id' in %s is not available. Curves for the levels of a factor with a common smoothing parameter can be specified as s(x, group, bs = \"fs\")", shown), call. = FALSE)
        if (inherits(spec, "sz.smooth.spec")) stop(sprintf("bs = \"sz\" in %s is not available because its penalties overlap. Use s(x) + s(x, group, bs = \"fs\"), whose curves for the groups are random deviations from the common curve", shown), call. = FALSE)
        type <- if (inherits(spec, "fs.smooth.spec")) "fs" else if (inherits(spec, "re.smooth.spec")) "re" else next
        term <- lapply(spec$term, str2lang)
        value <- lapply(term, function(e) tryCatch(eval(e, if (is.environment(data)) NULL else data, if (is.environment(data)) data else env), error = function(e) NULL))
        group <- vapply(value, function(v) is.factor(v) || is.character(v) || is.logical(v), TRUE); by <- if (spec$by != "NA") str2lang(spec$by)
        split_by <- !is.null(by) && { v <- tryCatch(eval(by, if (is.environment(data)) NULL else data, if (is.environment(data)) data else env), error = function(e) NULL); is.factor(v) || is.character(v) }
        # the levels are determined from the variables of the term, so it has to be a variable or factor(variable)
        plain <- all(vapply(term[group], function(e) is.name(e) || (is.call(e) && as.character(e[[1L]])[1L] %in% c("factor", "as.factor", "interaction") && all(vapply(as.list(e)[-1L], is.name, TRUE))), TRUE))
        if (type == "re") {
            if (!any(group) || !plain || split_by || !is.null(spec$xt)) next
            slope <- c(term[!group], if (!is.null(by)) list(by)); lhs <- if (length(slope)) call("+", 0, if (length(slope) == 1L) slope[[1L]] else call("I", join("*", slope))) else 1
            g <- join(":", term[group]); bars[[length(bars) + 1L]] <- list(lhs = lhs, group = g, type = "us", nu = NULL, rank = NULL, name = deparse1(g), label = deparse1(lhs), env = env)
        } else {
            if (!any(group)) stop(sprintf("%s needs a grouping factor, and none of its variables is a factor. Convert the grouping variable with factor()", shown), call. = FALSE)
            if (sum(group) > 1L || !plain) stop(sprintf("%s needs one grouping factor that is a variable of the data; combine several factors with interaction() in a new variable", shown), call. = FALSE)
            if (all(group)) stop(sprintf("%s has no numeric variable; use (1 | %s) for a random intercept", shown, deparse1(term[[1L]])), call. = FALSE)
            if (isTRUE(spec$fixed)) stop(sprintf("the argument 'fx' in %s is not available, because the curves of the groups are random", shown), call. = FALSE)
            # Before mgcv 1.8-40, ExtractData reads xt$sumConv before the fs constructor
            # has a chance to interpret a basis name such as xt = "cr".
            if (is.character(spec$xt) && length(spec$xt) == 1L) spec$xt <- list(bs = spec$xt)
            g <- term[[which(group)]]; x <- c(term[!group], if (!is.null(by)) list(by))
            bars[[length(bars) + 1L]] <- list(lhs = join("+", x), group = g, type = "curve", nu = NULL, rank = NULL, name = deparse1(g), label = shown, env = env, spec = spec)
        }
        keep[i] <- FALSE
    }
    curve <- vapply(bars, function(b) b$type == "curve", TRUE); list(smooths = calls[keep], bars = c(bars[!curve], bars[curve])) # terms with one bar each come first, see test_random()
}

# The random-effects terms of s(x, id, bs = "fs"). With the basis of mgcv, the curve of each level has independent
# coefficients: those of the penalized functions have one variance, and each function without a penalty has its own.
# The basis does not depend on the levels, so it is built as if there were only one.
curve_terms <- function(b, data) {
    out <- list()
    for (sm in mgcv::smoothCon(b$spec, data = by_factor(b$spec, one_level(b$group, data)), absorb.cons = FALSE, scale.penalty = FALSE)) {
        X <- sm$X; attributes(X) <- list(dim = dim(X)); D <- vapply(sm$S, diag, numeric(ncol(X))); D <- matrix(D, ncol(X))
        for (v in c("X", "Xb", "S", "fac", "margin")) sm[[v]] <- NULL
        nm <- paste0("s(", paste(setdiff(sm$term, sm$fterm), collapse = ","), ")", if (sm$by != "NA") paste0(":", sm$by, if (!is.null(sm$by.level)) sm$by.level))
        for (j in seq_len(ncol(D))) {
            k <- which(D[, j] > 0); if (!length(k)) next
            part <- list(sm = sm, cols = k, scale = 1 / sqrt(D[k, j]), label = b$label, by = if (is.null(sm$by.level)) "" else sm$by.level, names = if (j == 1L) paste0(nm, ".", seq_along(k)) else paste0(nm, if (max(X[, k]) - min(X[, k]) < 1e-8 * max(abs(X[, k]))) ".constant" else paste0(".linear", if (ncol(D) > 2L) j - 1L)))
            t <- b; t$spec <- NULL; t$type <- if (j == 1L) "homdiag" else "us"; t$curve <- part; t$Z <- curve_columns(part, X); out[[length(out) + 1L]] <- t
        }
    }
    out
}
# mgcv requires a factor as the variable 'by' of a smooth with one curve for each group.
by_factor <- function(spec, data) { if (spec$by != "NA" && is.character(data[[spec$by]])) data[[spec$by]] <- factor(data[[spec$by]]); data }
one_level <- function(group, data) { data <- as.data.frame(data); for (v in all.vars(group)) data[[v]] <- factor(rep("all", nrow(data))); data }
curve_columns <- function(part, X) { Z <- sweep(X[, part$cols, drop = FALSE], 2L, part$scale, "*"); colnames(Z) <- part$names; Z }
curve_design <- function(t, newdata) curve_columns(t$curve, mgcv::PredictMat(t$curve$sm, by_factor(t$curve$sm, one_level(t$group, newdata))))
is_curve <- function(t) !is.null(t$curve)
# Starting values in which one of the functions without a penalty has a small variance and the others have a large one. There is one
# maximum if the fixed effects contain these functions, as with the common curve in s(x) + s(x, id, bs = "fs").
curve_starts <- function(M, theta) {
    part <- integer(length(M$terms)); j <- 0L
    for (i in which(vapply(M$terms, is_curve, TRUE))) part[i] <- j <- if (M$terms[[i]]$type == "homdiag") 0L else j + 1L
    if (max(0L, part) < 2L) return(NULL)
    Z <- do.call(cbind, lapply(M$terms[part > 0L], `[[`, "Z")); X <- M$ox$X
    if (is.matrix(X) && ncol(X) && all(abs(stats::lm.fit(X, Z)$residuals) < 1e-6 * max(abs(Z)))) return(NULL)
    grid <- expand.grid(small = seq_len(max(part)), large = c(4, 10))
    lapply(seq_len(nrow(grid)), function(k) { for (i in which(part > 0L)) { at <- M$tstart[i] + seq_len(M$npar[i]); theta[at] <- theta[at] * if (part[i] == grid$small[k]) 0.03 else grid$large[k] }; theta })
}

# Bases, transformed designs, and random-effects terms for the smooths.
build_smooths <- function(calls, frame, env) {
    fns <- smooth_functions(env); parts <- list()
    for (cl in calls) { spec <- eval(cl, fns); check_smooth_size(spec, frame, deparse1(cl)); nodes <- spline_nodes(spec, frame)
      for (sm in mgcv::smoothCon(spec, data = if (is.null(nodes)) by_factor(spec, frame) else nodes, absorb.cons = as.character(cl[[1L]]) != "t2")) {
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

# The other smooths are stored with all of their columns, which is not possible if a factor with many levels is involved.
check_smooth_size <- function(spec, frame, shown) {
    levels_of <- function(v) { x <- tryCatch(eval(str2lang(v), frame, environment(attr(frame, "terms"))), error = function(e) NULL); if (is.factor(x) || is.character(x)) length(unique(x)) else 1 }
    size <- function(m) { l <- prod(vapply(m$term, levels_of, 1)); if (l > 1) l else if (m$bs.dim > 0) m$bs.dim else 10 * 3^(m$dim - 1) }
    k <- (if (is.null(spec$margin)) size(spec) else prod(vapply(spec$margin, size, 1))) * if (spec$by != "NA") levels_of(spec$by) else 1
    need <- 4 * 8 * nrow(frame) * k / 1e9; have <- memory_gb_cpp() # 70% of the installed memory; the basis, its transformation, and the design of the model
    if (is.finite(have) && have > 0 && need > have) stop(sprintf("%s has about %s coefficients and needs about %.0f GB of memory, more than 70%% of the memory of this computer. For curves that differ between the levels of a factor, s(x, group, bs = \"fs\") needs much less memory", shown, format(k, big.mark = ","), need), call. = FALSE)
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
    X <- mgcv::PredictMat(part$sm, by_factor(part$sm, newdata)); re <- part$re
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
#' @section One curve for each group:
#' In a hierarchical model, the relationship between the response and `x` differs between groups. The model
#' `y ~ s(x) + s(x, id, bs = "fs")` has a common curve and, for each level of the factor `id`, a random curve that describes the deviation of the group from the common one (Pedersen et al., 2019). The
#' curves of the groups have the same smoothness, and each is shrunk toward zero to an extent that depends on the information in the group. Their
#' level and slope are included, so the term `(1 | id)` is not needed in addition. The option `m = 1` penalizes the slope as well, which can
#' separate the common curve and the deviations more clearly. With `by = treatment`, the variances of the deviations differ between the treatments.
#'
#' The basis is that of `mgcv`, and the model is the same as in `mgcv::gam(method = "REML")`. The coefficients of a curve are
#' random effects of `id`: the penalized functions have one common variance, and each function that is not penalized, such as a straight
#' line, has its own. Only the columns of the group of a row are stored, so that thousands of groups are possible. As with other random effects,
#' `predict(re.form = NA)` omits the curves of the groups, and new groups require `allow.new.levels = TRUE`.
#'
#' Random effects in the notation of `mgcv` are also recognized: `s(id, bs = "re")` is `(1 | id)`, and `s(id, x, bs = "re")` is `(0 + x | id)`.
#' @param object A fitted model.
#' @param n Number of points for each curve.
#' @param level Level of the pointwise intervals.
#' @references Pedersen, E. J., Miller, D. L., Simpson, G. L., and Ross, N. (2019). Hierarchical generalized additive models in ecology: an introduction with mgcv. *PeerJ*, 7, e6876. \doi{10.7717/peerj.6876}
#' @return `smooth_terms()` returns a data frame with one row per smooth, containing the number of coefficients,
#'   the effective degrees of freedom, and the standard deviation of the random coefficients. For `s(x, id, bs = "fs")` these are the numbers for all groups together, and
#'   the first standard deviation belongs to the penalized functions. `smooth_estimates()`
#'   returns a data frame with the curve of each smooth of one numeric variable on an even grid, with pointwise
#'   intervals. The curves are centered and are on the scale of the linear predictor. If the model has curves for the levels of a factor, the
#'   column `group` contains the level, and the curve is the deviation of this group from the terms that all groups share, which is not centered. Its `plot()` method returns a
#'   ggplot2 object with one panel for each smooth, in which the shaded area shows the limits. For curves of groups, it draws one line for each group.
#' @examples
#' set.seed(1)
#' d <- data.frame(x = runif(300), id = factor(rep(1:30, 10)))
#' d$y <- sin(2 * pi * d$x) + rnorm(30, sd = 0.5)[d$id] + rnorm(300, sd = 0.4)
#' fit <- turboglmm(y ~ s(x) + (1 | id), d)
#' smooth_terms(fit)
#' plot(smooth_estimates(fit))
#'
#' # one curve for each level of id
#' curves <- turboglmm(y ~ s(x) + s(x, id, bs = "fs", k = 5), d)
#' smooth_terms(curves)
#' head(subset(smooth_estimates(curves), group == "3"))
#' @export
smooth_terms <- function(object) {
    M <- engine_of(object)$model; parts <- M$smooths; curves <- curve_groups(M$terms); if (is.null(parts) && !length(curves)) stop("the model has no smooth terms", call. = FALSE)
    which_part <- vapply(M$terms, function(t) if (is_smooth(t)) t$smooth[1L] else 0, 0)
    row <- function(label, idx, nf, variance) {
        r <- vapply(idx, function(j) { s2 <- object$Sigma[[j]][1L]; q <- M$terms[[j]]$k * length(M$terms[[j]]$levels); if (s2 <= 0) 0 else max(0, q - sum(variance(j)) / s2) }, 0)
        data.frame(smooth = label, coefficients = nf + sum(vapply(M$terms[idx], function(t) t$k * length(t$levels), 1)), edf = nf + sum(r), sd = paste(format(sqrt(vapply(object$Sigma[idx], `[`, 0, 1L)), digits = 3L, trim = TRUE), collapse = ", "))
    }
    out <- c(lapply(seq_along(parts), function(i) row(parts[[i]]$label, which(which_part == i), length(parts[[i]]$fixed), function(j) smooth_variance(object, j))),
             lapply(names(curves), function(l) row(l, curves[[l]], 0L, function(j) curve_variance(object, j))))
    do.call(rbind, out)
}
# The terms that belong to each smooth with one curve per level, by the label of the smooth.
curve_groups <- function(terms) {
    i <- which(vapply(terms, is_curve, TRUE)); if (!length(i)) return(list())
    lab <- vapply(terms[i], function(t) paste0(t$curve$label, if (nzchar(t$curve$by)) paste0(":", t$curve$by)), ""); split(i, factor(lab, unique(lab)))
}
# As smooth_variance(), for each coefficient and each level.
curve_variance <- function(object, i) {
    M <- engine_of(object)$model; k <- M$terms[[i]]$k; m <- length(M$terms[[i]]$levels); n <- k * m
    Z <- lapply(seq_along(M$terms), function(j) if (j == i) diag(k)[rep(seq_len(k), m), , drop = FALSE] else matrix(0, n, M$terms[[j]]$k))
    lev <- lapply(seq_along(M$terms), function(j) if (j == i) rep(seq_len(m), each = k) else rep(0L, n))
    newrow_variance(object, matrix(0, n, ncol(object$internal$B)), Z, lev, theta = FALSE)
}
#' @rdname smooth_terms
#' @export
smooth_estimates <- function(object, n = 100L, level = 0.95) {
    M <- engine_of(object)$model; parts <- M$smooths; curves <- curve_groups(M$terms); if (is.null(parts) && !length(curves)) stop("the model has no smooth terms", call. = FALSE)
    bn <- names(object$coefficients)[!is.na(object$coefficients)]; q <- stats::qnorm((1 + level) / 2)
    grid <- function(sm, v) {
        x <- object$frame[[v]]; nd <- stats::setNames(data.frame(seq(min(x), max(x), length.out = n)), v)
        if (sm$by != "NA") nd[[sm$by]] <- if (is.null(sm$by.level)) 1 else factor(rep(sm$by.level, n), levels = levels(factor(object$frame[[sm$by]])))
        nd
    }
    result <- function(label, v, nd, X, Z, lev, est, group = NULL) {
        se <- sqrt(pmax(if (length(Z)) newrow_variance(object, X, Z, lev) else rowSums((X %*% vcov.turboglmm(object)) * X), 0))
        d <- data.frame(smooth = label, variable = v, value = nd[[v]], estimate = est, std.error = se, lower = est - q * se, upper = est + q * se)
        if (length(curves)) d <- data.frame(d[1:2], group = if (is.null(group)) NA_character_ else group, d[-(1:2)])
        d
    }
    out <- lapply(seq_along(parts), function(i) {
        sm <- parts[[i]]$sm; v <- sm$term
        if (length(v) != 1L || !is.numeric(object$frame[[v]])) return(NULL)
        nd <- grid(sm, v)
        D <- smooth_design(parts[[i]], nd); X <- matrix(0, n, length(bn), dimnames = list(NULL, bn)); k <- intersect(parts[[i]]$fixed, bn)
        if (length(k)) X[, k] <- D$Xf[, match(k, parts[[i]]$fixed)]
        Z <- lapply(M$terms, function(t) if (is_smooth(t) && t$smooth[1L] == i) D$rand[[t$smooth[2L]]] else matrix(0, n, t$k)); lev <- lapply(M$terms, function(t) rep(if (is_smooth(t) && t$smooth[1L] == i) 1L else 0L, n))
        est <- as.numeric(X %*% object$coefficients[bn]); for (j in seq_along(Z)) if (lev[[j]][1L]) est <- est + as.numeric(Z[[j]] %*% object$ranef[[j]][1L, ])
        result(parts[[i]]$label, v, nd, X, Z, lev, est)
    })
    for (l in names(curves)) {
        idx <- curves[[l]]; t <- M$terms[[idx[1L]]]; sm <- t$curve$sm; v <- setdiff(sm$term, sm$fterm)
        if (length(v) != 1L || !is.numeric(object$frame[[v]])) next
        nd <- grid(sm, v); m <- length(t$levels); rows <- rep(seq_len(n), m); g <- rep(seq_len(m), each = n)
        Z <- lapply(seq_along(M$terms), function(j) if (j %in% idx) curve_design(M$terms[[j]], nd)[rows, , drop = FALSE] else matrix(0, n * m, M$terms[[j]]$k))
        lev <- lapply(seq_along(M$terms), function(j) if (j %in% idx) g else rep(0L, n * m)); est <- numeric(n * m)
        for (j in idx) est <- est + rowSums(Z[[j]] * object$ranef[[j]][g, , drop = FALSE])
        out[[length(out) + 1L]] <- result(l, v, nd[rows, , drop = FALSE], matrix(0, n * m, length(bn), dimnames = list(NULL, bn)), Z, lev, est, t$levels[g])
    }
    out <- do.call(rbind, out); rownames(out) <- NULL; if (is.null(out)) out else structure(out, class = c("turboglmm_smooth", "data.frame"))
}
