# Correlated residuals: the argument `correlation` of turboglmm(). The computation is in src/rescor.h.

cor_codes <- c(ar1 = 0L, exp = 1L, gau = 2L, cs = 3L, toep = 4L, us = 5L, mat = 6L)

# ~ type(position | group) or ~ type(position), where all rows form one group
parse_correlation <- function(f) {
    if (is.null(f)) return(NULL)
    usage <- "'correlation' must be a one-sided formula such as ~ ar1(time | id); the structures are ar1(), exp(), gau(), cs(), toep(), us(), and mat()"
    if (inherits(f, "corStruct")) stop(usage, ". Structures from nlme are not accepted", call. = FALSE)
    if (!inherits(f, "formula") || length(f) != 2L || !is.call(f[[2L]]) || !(length(f[[2L]]) == 2L || (length(f[[2L]]) == 3L && identical(names(f[[2L]])[3L], "nu") && identical(f[[2L]][[1L]], as.name("mat"))))) stop(usage, call. = FALSE)
    type <- deparse1(f[[2L]][[1L]]); a <- f[[2L]][[2L]]
    if (!type %in% names(cor_codes)) stop(usage, call. = FALSE)
    bar <- is.call(a) && identical(a[[1L]], as.name("|"))
    list(type = type, nu = if (type == "mat") check_nu(if (length(f[[2L]]) == 3L) eval(f[[2L]][[3L]], environment(f))), position = if (bar) a[[2L]] else a, group = if (bar) a[[3L]], label = deparse1(f[[2L]]), env = environment(f))
}
# The variables, for the model frame.
correlation_vars <- function(s) if (!is.null(s)) as.call(list(as.name("~"), if (is.null(s$group)) s$position else call("+", s$position, s$group)))

# Values of the position variable. A factor whose levels are whole numbers stands for these
# numbers; the levels of any other factor are taken as equally spaced.
position_values <- function(expr, frame, env) {
    parts <- if (is.call(expr) && identical(expr[[1L]], as.name("+"))) c(position_parts(expr[[2L]]), position_parts(expr[[3L]])) else list(expr)
    lapply(parts, function(e) { v <- eval(e, frame, env); if (length(v) == 1L) v <- rep(v, nrow(frame)); if (length(v) != nrow(frame)) stop("the position in 'correlation' has the wrong length: ", deparse1(e), call. = FALSE); v })
}
position_parts <- function(e) if (is.call(e) && identical(e[[1L]], as.name("+"))) c(position_parts(e[[2L]]), position_parts(e[[3L]])) else list(e)

make_correlation <- function(s, frame, terms, tab_lev) {
    n <- nrow(frame); type <- s$type
    g <- if (is.null(s$group)) factor(rep(1L, n)) else group_factor(s$group, frame, s$env)
    gname <- if (is.null(s$group)) "all rows" else paste0("'", deparse1(s$group), "'")
    for (t in terms) if (!is.null(t$f) && nlevels(t$f) > 1L && any(t$f != t$f[match(levels(g), g)][as.integer(g)]))
        stop(sprintf("rows of the same group of %s in 'correlation' belong to different levels of '%s'. Each grouping factor of the random effects must be constant within these groups", gname, t$name), call. = FALSE)
    id <- as.integer(g); vals <- position_values(s$position, frame, s$env); one <- identical(s$position, 1) || identical(s$position, 1L)
    if (length(vals) > 1L && !type %in% c("exp", "gau", "mat")) stop(sprintf("%s() needs one position variable", type), call. = FALSE)
    levels_k <- NULL; scale <- 1; k <- 0L
    if (type == "cs") { pos <- matrix(0, n, 1L); k <- max(tabulate(id)) }
    else if (one) { if (type %in% c("exp", "gau", "mat")) stop(sprintf("%s() needs a position, for example ~ %s(time | id)", type, type), call. = FALSE); pos <- matrix(as.numeric(stats::ave(seq_len(n), id, FUN = seq_along))) }
    else if (type == "us") { v <- vals[[1L]]; f <- if (is.factor(v)) droplevels(v) else factor(v); levels_k <- levels(f); pos <- matrix(as.numeric(f)) }
    else pos <- do.call(cbind, lapply(vals, function(v) {
        if (is.character(v)) v <- factor(v)
        if (is.factor(v)) { x <- suppressWarnings(as.numeric(levels(v))); v <- if (anyNA(x)) as.numeric(v) else x[as.integer(v)] }
        if (any(!is.finite(v))) stop("the position in 'correlation' has non-finite values", call. = FALSE)
        as.numeric(v) }))
    if (type %in% c("ar1", "toep") && any(abs(pos - round(pos)) > 1e-8)) stop(sprintf("%s() needs whole-number positions; use exp() for irregular times", type), call. = FALSE)
    if (type %in% c("ar1", "toep")) pos <- round(pos)
    if (type != "cs" && anyDuplicated(cbind(id, pos))) {
        d <- which(duplicated(cbind(id, pos)))[1L]
        stop(sprintf("two rows of the same group in 'correlation' have the same position (for example %s), so their correlation would be 1", if (is.null(s$group)) paste("row", d) else paste("group", levels(g)[id[d]])), call. = FALSE)
    }
    if (max(tabulate(id)) < 2L) stop("each group in 'correlation' has only one row, so the correlation cannot be estimated", call. = FALSE)
    o <- do.call(order, c(list(tab_lev, id), lapply(seq_len(ncol(pos)), function(j) pos[, j])))
    ido <- id[o]; start <- c(1L, which(diff(ido) != 0L) + 1L); size <- diff(c(start, n + 1L)); po <- pos[o, , drop = FALSE]
    dense <- !(type == "ar1" || (type == "exp" && ncol(pos) == 1L))
    if (dense && sum(as.numeric(size)^2) * 8 > 0.25e9 * memory_gb_cpp()) stop(sprintf("%s() needs a matrix of correlations for each group, and the largest group has %d rows, which is too large for the memory of this computer", type, max(size)), call. = FALSE)
    if (type == "toep") { po <- po - min(po); k <- as.integer(max(tapply(po[, 1L], ido, function(v) max(v) - min(v)))) + 1L }
    if (type == "us") {
        k <- length(levels_k); if (k < 2L) stop("us() needs at least 2 positions", call. = FALSE)
        C <- crossprod(table(ido, factor(po[, 1L], seq_len(k))) > 0); po <- po - 1
        if (any(C == 0)) { w <- which(C == 0, arr.ind = TRUE)[1L, ]; stop(sprintf("no group in 'correlation' has both '%s' and '%s', so their correlation cannot be estimated", levels_k[w[1L]], levels_k[w[2L]]), call. = FALSE) }
        if (k * (k - 1) / 2 > 300) stop(sprintf("us() has %d correlations; use a structure with fewer parameters", k * (k - 1) / 2), call. = FALSE)
    }
    if (type == "mat") k <- as.integer(2 * s$nu)
    if (type %in% c("exp", "gau", "mat")) { # distances relative to a typical distance to the nearest row before it
        near <- if (ncol(po) == 1L) diff(po[, 1L])[diff(ido) == 0L] else { use <- which(size > 1L); use <- use[unique(round(seq(1, length(use), length.out = 50)))]
            unlist(lapply(use, function(j) { r <- start[j] + seq_len(min(size[j], 200L)) - 1L; D <- as.matrix(stats::dist(po[r, , drop = FALSE])); diag(D) <- Inf; apply(D, 1L, min) })) }
        scale <- stats::median(abs(near)); po <- po / scale
    }
    key <- if (!dense) rep(0L, length(start)) else if (type == "cs") size else vapply(split(seq_len(n), rep(seq_along(start), size)), function(r) paste(format(po[r, ] - if (type == "us") 0 else rep(po[r[1L], ], each = length(r)), digits = 15), collapse = " "), "")
    list(order = o, type = type, label = s$label, k = k, levels = levels_k, scale = scale, f = g, name = if (is.null(s$group)) "all" else deparse1(s$group),
         npar = switch(type, toep = k - 1L, us = as.integer(k * (k - 1L) / 2L), 1L),
         data = list(type = cor_codes[[type]], k = as.integer(k), ptr = as.integer(c(start - 1L, n)), pos = unname(po), pattern = as.integer(match(key, unique(key)) - 1L)))
}

n_correlation <- function(M) if (is.null(M$rescor)) 0L else M$rescor$npar
# No correlation, or a range equal to the typical distance between neighbors.
start_correlation <- function(M) rep(if (M$rescor$type %in% c("exp", "gau", "mat")) 0 else if (M$rescor$type %in% c("ar1", "cs")) 0.2 else 0, M$rescor$npar)

# Correlation parameters on a scale where a normal approximation is reasonable: inverse
# hyperbolic tangents of correlations and the logarithm of a range.
natural_correlation <- function(R, par) {
    v <- rescor_values_cpp(R$data$type, R$data$k, par); at <- function(x) atanh(pmin(pmax(x, -1 + 1e-12), 1 - 1e-12))
    switch(R$type, ar1 = par, exp = , gau = , mat = par + log(R$scale), cs = at(v[1L]), toep = at(v[-1L]), us = at(v[lower.tri(v)]))
}
correlation_names <- function(R) switch(R$type, ar1 = , cs = "cor(residual)", exp = , gau = , mat = "range(residual)", toep = sprintf("cor(residual|lag %d)", seq_len(R$k - 1L)),
    us = { ij <- which(lower.tri(diag(R$k)), arr.ind = TRUE); sprintf("cor(residual|%s,%s)", R$levels[ij[, 2L]], R$levels[ij[, 1L]]) })

# The likelihood can increase without bound toward a singular matrix when there are few groups.
singular_correlation <- function(object) {
    s <- object$spec$correlation; if (is.null(s) || !s$type %in% c("us", "toep")) return(FALSE)
    R <- residual_correlation(object); if (!all(is.finite(R))) return(TRUE)
    min(eigen(if (is.matrix(R)) R else stats::toeplitz(unname(R)), TRUE, TRUE)$values) < 1e-6
}

#' Correlation of the residuals
#'
#' Returns the estimated correlation of the residuals of a model fitted with the argument `correlation` of [turboglmm()].
#' @param object A fitted model.
#' @return For the structures `ar1()`, `cs()`, `exp()`, and `gau()`, the correlation parameter or the range. For `toep()`, the
#'   correlations by lag. For `us()`, the correlation matrix. `NULL` if the residuals are independent.
#' @examples
#' set.seed(4)
#' d <- data.frame(id = factor(rep(1:40, each = 6)), time = rep(1:6, 40))
#' d$y <- 0.2 * d$time + as.numeric(replicate(40, arima.sim(list(ar = 0.6), 6)))
#' fit <- turboglmm(y ~ time, d, correlation = ~ ar1(time | id))
#' residual_correlation(fit)
#' @export
residual_correlation <- function(object) {
    stopifnot(inherits(object, "turboglmm")); R <- engine_of(object)$model$rescor; if (is.null(R)) return(NULL)
    v <- object$varpar[correlation_names(R)]; x <- ifelse(startsWith(names(v), "cor("), tanh(v), exp(v))
    if (R$type == "us") { M <- diag(R$k); M[lower.tri(M)] <- x; M <- M + t(M) - diag(R$k); dimnames(M) <- list(R$levels, R$levels); return(M) }
    if (R$type == "toep") return(stats::setNames(c(1, x), paste("lag", 0:(R$k - 1L))))
    stats::setNames(x, if (R$type %in% c("exp", "gau", "mat")) "range" else "correlation")
}
no_correlation <- function(object, what) if (!is.null(engine_of(object)$model$rescor)) stop(what, " is not available for models with correlated residuals", call. = FALSE)
