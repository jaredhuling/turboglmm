# Random effects at positions in time or space, such as exp(time | id) and mat(x + y | 1), whose
# correlation matrix differs between the levels of the grouping factor. The computation is in src/position.h.

position_types <- c("exp", "gau", "mat", "ar1")
kernel_code <- function(type, nu = 1.5) if (type == "ar1") -1L else switch(type, exp = 0L, gau = 1L, mat = if (nu == 1.5) 2L else 3L)
check_nu <- function(nu) { if (is.null(nu)) return(1.5); if (!is.numeric(nu) || length(nu) != 1L || !nu %in% c(1.5, 2.5)) stop("the smoothness 'nu' of mat() must be 1.5 or 2.5; exp() corresponds to 0.5 and gau() is the limit for large values", call. = FALSE); nu }
is_position <- function(t) isTRUE(t$position)
position_label <- function(t) sprintf("%s(%s | %s)", t$type, t$label, if (length(all.vars(t$group))) t$name else "1")
# Is the left-hand side a list of coordinates? exp(0 + factor(time) | id) is a design with one column for
# each time, unless the levels of the factor are coordinates such as "(1.5,2)", as created by glmmTMB::numFactor().
coordinates_of <- function(b, data) {
    if (!b$type %in% position_types) return(NULL)
    parts <- position_parts(b$lhs); number <- vapply(parts, is.numeric, TRUE); v <- lapply(parts[!number], function(e) eval(e, data, b$env))
    if (any(number) || b$type == "mat" && !length(v)) {
        if (length(v) == 1L && is.factor(v[[1L]]) && all(grepl("^\\(.*\\)$", levels(v[[1L]])))) {
            P <- do.call(rbind, lapply(strsplit(gsub("[()]", "", levels(v[[1L]])), ","), as.numeric)); return(P[as.integer(v[[1L]]), , drop = FALSE])
        }
        if (b$type == "mat") stop("mat() needs numeric positions, for example mat(x + y | group)", call. = FALSE)
        return(NULL)
    }
    P <- do.call(cbind, lapply(v, function(x) {
        if (is.character(x)) x <- factor(x)
        if (is.factor(x)) { z <- suppressWarnings(as.numeric(levels(x))); x <- if (anyNA(z)) as.numeric(x) else z[as.integer(x)] }
        if (!is.numeric(x) && !inherits(x, c("Date", "POSIXct", "difftime"))) stop(sprintf("the positions in %s(%s | %s) must be numeric", b$type, b$label, b$name), call. = FALSE)
        as.numeric(x) }))
    if (nrow(P) != nrow(data)) stop(sprintf("the positions in %s(%s | %s) have the wrong length", b$type, b$label, b$name), call. = FALSE)
    P
}

make_position_term <- function(b, P, g) {
    lab <- position_label(b); n <- nrow(P); nu <- if (b$type == "mat") check_nu(b$nu)
    if (any(!is.finite(P))) stop("non-finite positions in ", lab, call. = FALSE)
    if (b$type == "ar1") { if (ncol(P) > 1L) stop("ar1() needs one position variable", call. = FALSE); if (any(abs(P - round(P)) > 1e-8)) stop("ar1() needs whole-number positions; use exp() for irregular times", call. = FALSE); P <- round(P) }
    lev <- as.integer(g); o <- do.call(order, c(list(lev), lapply(seq_len(ncol(P)), function(j) P[, j]))); Q <- cbind(lev, P)[o, , drop = FALSE]
    new <- c(TRUE, rowSums(Q[-1L, , drop = FALSE] != Q[-n, , drop = FALSE]) > 0); unit <- integer(n); unit[o] <- cumsum(new) # one unit for each position of each level
    ul <- Q[new, 1L]; U <- Q[new, -1L, drop = FALSE]; size <- tabulate(ul, nlevels(g)); first <- cumsum(c(1L, size))[seq_along(size)]
    if (max(size) < 2L) stop(sprintf("each level of '%s' has only one position in %s, so the correlation cannot be estimated; use (1 | %s)", b$name, lab, b$name), call. = FALSE)
    if (max(size) > 20000L) stop(sprintf("%s has %d positions in one group. The computation needs matrices with this number of rows and columns, and at most 20,000 are supported", lab, max(size)), call. = FALSE)
    need <- 8 * (4 * n * max(size) + 8 * max(size)^2) / 1e9; have <- memory_gb_cpp() # 70% of the installed memory
    if (is.finite(have) && have > 0 && need > 0.5 * have) stop(sprintf("%s has %d positions in one group and needs about %.0f GB of memory, more than a third of the memory of this computer", lab, max(size), need), call. = FALSE)
    scale <- if (b$type == "ar1") 1 else { # half of a typical distance within a level
        big <- which(size > 1L); big <- big[unique(round(seq(1, length(big), length.out = 50)))]
        stats::median(unlist(lapply(big, function(j) { r <- first[j] + unique(round(seq(1, size[j], length.out = 100))) - 1L; as.numeric(stats::dist(U[r, , drop = FALSE])) }))) / 2 }
    U <- U / scale; rows <- split(seq_len(nrow(U)), factor(ul, seq_along(size)))
    key <- vapply(rows, function(r) paste(format(U[r, ] - rep(U[r[1L], ], each = length(r)), digits = 15), collapse = " "), ""); first_of <- match(unique(key), key)
    sets <- lapply(rows[first_of], function(r) unname(U[r, , drop = FALSE])); near <- unlist(lapply(sets, nearest_cpp)); near <- near[is.finite(near)]
    far <- max(vapply(sets, function(s) sqrt(sum((apply(s, 2L, max) - apply(s, 2L, min))^2)), 0)) # diagonal of the smallest box, at least the largest distance
    limits <- if (b$type == "ar1") c(-6, 6) else c(log(min(near) / 8), log(far * if (b$type == "exp") 1000 else 100))
    nm <- paste0(levels(g)[ul], ":", if (ncol(P) == 1L) format(U[, 1L] * scale, trim = TRUE, digits = 6) else paste0("(", apply(U * scale, 1L, function(u) paste(format(u, trim = TRUE, digits = 6), collapse = ",")), ")"))
    c(b[setdiff(names(b), "nu")], list(position = TRUE, nu = nu, k = max(size), names = paste0(b$type, "(", b$label, ")"), known = FALSE, extra = matrix(0, 0L, 0L), xlev = NULL, Z = matrix(1, n, 1L), f = g, levels = levels(g), fname = b$name,
                      index = unit, unit_level = ul, unit_names = make.unique(nm), coords = U, scale = scale, first = first, size = size, near = stats::median(near), close = stats::quantile(near, 0.05, names = FALSE), far = far,
                      engine = list(kernel = kernel_code(b$type, nu), sets = unname(sets), limits = limits, pattern = match(key, unique(key)) - 1L, pos = unit - first[lev])))
}
# Is the estimated process nearly independent between positions, or nearly constant within a level?
position_status <- function(M, i, theta) {
    t <- M$terms[[i]]; r <- function(d) if (t$type == "ar1") tanh(theta[M$tstart[i] + 2L])^round(d) else kernel_cpp(t$engine$kernel, d * exp(-theta[M$tstart[i] + 2L]))
    if (abs(r(t$near)) < 0.01) "independent" else if (r(t$far) > 0.99) "constant" else "ok"
}
position_messages <- function(object) {
    M <- model_of(object)$model; out <- character()
    for (i in which(vapply(M$terms, is_position, TRUE) & !object$singular)) { t <- M$terms[[i]]; s <- position_status(M, i, object$internal$theta); if (s == "ok") next
        lab <- position_label(t); noise <- if (exact_family(M) && term_part(t) == "cond" && !anyDuplicated(t$index)) " Its variance cannot be separated from the residual variance."
        out <- c(out, if (s == "independent") paste0("The random effects ", lab, " are estimated as nearly uncorrelated between positions: the range is short compared with the distances in the data, and is not determined by them.", noise)
                      else sprintf("The random effects %s are estimated as nearly constant within the levels of '%s': the range is long compared with the distances in the data, and is not determined by them. %s", lab, t$name, if (nlevels(t$f) > 1L) sprintf("The simpler term (1 | %s) may describe the data as well.", t$name) else "The term can be removed.")) }
    out
}
# Further starting values. The criterion, with the fixed effects integrated out, is evaluated on a grid of ranges, from
# that of the closest pairs of positions to a typical distance, and of variances. The values are the best local optima
# along the range. An evaluation costs much less than a fit. All processes of a model move along the grid together.
range_starts <- function(M, ptr, s, family) {
    k <- which(vapply(M$terms, is_position, TRUE)); at <- M$tstart[k]; big <- max(vapply(M$terms[k], function(t) as.numeric(t$k), 0)) > 300
    ends <- lapply(M$terms[k], function(t) if (t$type == "ar1") c(-0.3, 0.2, 0.5, 1, 1.7) else c(log(if (big) t$near else t$close) - 0.7, 1.5))
    m <- if (big) 5L else max(6L, min(14L, ceiling(max(vapply(ends, function(g) diff(range(g)), 0)) / 0.6) + 1L))
    grid <- vapply(ends, function(g) stats::approx(seq(1, m, length.out = length(g)), g, seq_len(m))$y, numeric(m)); f <- M$data$family
    split <- f$disp && ncol(M$od$B) == 1L && all(vapply(M$terms[k], term_part, "") == "cond"); normal <- split && exact_family(M); nb <- split && family == "nbinom2" # share the variance with the residuals
    level <- if (big) c(0.25, 0.7) else c(0.1, 0.35, 0.65, 0.9)
    make <- function(j, l) { th <- s$theta; aux <- s$aux; th[at + 2L] <- grid[j, ]
        if (normal) { v <- exp(aux[1L] * M$od$B[1L, 1L]); v0 <- v + sum(s$theta[at + 1L]^2); th[at + 1L] <- sqrt(l * v0 / length(k)); aux[1L] <- log((1 - l) * v0) / M$od$B[1L, 1L] } else th[at + 1L] <- sqrt(l / (1.1 - l) / length(k))
        if (nb) { v0 <- log1p(exp(-aux[1L] * M$od$B[1L, 1L])) + 0.1; th[at + 1L] <- sqrt(l * v0 / length(k)); aux[1L] <- -log(expm1((1 - l) * v0)) / M$od$B[1L, 1L] }
        list(theta = th, aux = aux) }
    value <- function(q) { v <- tryCatch(engine_eval_cpp(ptr, c(q$theta, q$aux), TRUE, FALSE, 1e-6)$value, error = function(e) Inf); if (is.finite(v)) v else Inf }
    V <- vapply(level, function(l) vapply(seq_len(m), function(j) value(make(j, l)), 0), numeric(m)); best <- apply(V, 1L, min)
    if (big) best[best > min(best) + 3] <- Inf # one fit is enough if one value is clearly the best
    top <- which(is.finite(best) & best <= c(Inf, best[-m]) & best <= c(best[-1L], Inf)); top <- utils::head(top[order(best[top])], if (big) 2L else 3L)
    structure(lapply(top, function(j) make(j, level[which.min(V[j, ])])), large = big)
}
# Range parameters in which the likelihood is flat, as when the variance of the process is zero. They are treated as fixed.
flat_ranges <- function(M, H, offset) {
    k <- unlist(lapply(which(vapply(M$terms, is_position, TRUE)), function(i) offset + M$tstart[i] + 2L)); if (length(k)) k[!is.finite(diag(H)[k]) | abs(diag(H)[k]) < 1e-4] else integer()
}
# Rows of the result of ranef() that belong to the observations.
term_index <- function(t) if (t$known || is_position(t)) t$index else if (has_members(t)) members_at(t$W) else as.integer(t$f)

# Correlations between two sets of (scaled) positions.
position_cor <- function(t, A, B, par, jitter = FALSE) {
    D <- sqrt(pmax(outer(rowSums(A^2), rowSums(B^2), "+") - 2 * tcrossprod(A, B), 0)) # refined below where rounding matters
    small <- which(D < 1e-3, arr.ind = TRUE); if (nrow(small)) D[small] <- sqrt(rowSums((A[small[, 1L], , drop = FALSE] - B[small[, 2L], , drop = FALSE])^2))
    R <- if (t$engine$kernel < 0L) tanh(par)^round(D) else matrix(kernel_cpp(t$engine$kernel, D * exp(-par)), nrow(D))
    if (jitter && t$engine$kernel > 0L) R <- R + diag(1e-8, nrow(R)); R
}
# For rows with levels `lev` (NA if new) and positions P: the matrix t with b(P) = t'u + an independent part, for the internal
# random effects u of the level, and the variance of that part.
position_rows <- function(M, i, theta, unit, where) {
    t <- M$terms[[i]]; th <- theta[M$tstart[i] + 1:2]; n <- length(unit); out <- matrix(0, n, t$k); extra <- numeric(n); lev <- ifelse(is.na(unit), where$level, t$unit_level[unit])
    for (j in unique(lev[!is.na(lev)])) {
        own <- t$first[j] + seq_len(t$size[j]) - 1L; r <- which(lev == j); L <- t(chol(position_cor(t, t$coords[own, , drop = FALSE], t$coords[own, , drop = FALSE], th[2L], TRUE)))
        old <- r[!is.na(unit[r])]; if (length(old)) out[old, seq_along(own)] <- th[1L] * L[unit[old] - t$first[j] + 1L, ]
        new <- r[is.na(unit[r])]; if (length(new)) { w <- forwardsolve(L, position_cor(t, t$coords[own, , drop = FALSE], where$coords[new, , drop = FALSE], th[2L])); out[new, seq_along(own)] <- th[1L] * t(w); extra[new] <- th[1L]^2 * pmax(1 - colSums(w^2), 0) }
    }
    extra[is.na(lev)] <- th[1L]^2
    list(t = out, extra = extra, level = lev)
}
# Conditional means at the positions of new rows, for the internal random effects u of all factors.
position_mean <- function(M, i, theta, u, unit, where) {
    f <- M$tpos[[i]][1L]; q0 <- sum(vapply(M$factors[seq_len(f - 1L)], function(g) as.numeric(g$m) * g$K, 0)); K <- M$factors[[f]]$K; r <- position_rows(M, i, theta, unit, where); ok <- which(!is.na(r$level)); out <- numeric(length(unit))
    if (length(ok)) out[ok] <- rowSums(r$t[ok, , drop = FALSE] * matrix(u[outer(q0 + (r$level[ok] - 1) * K + M$tpos[[i]][2L], seq_len(ncol(r$t)), "+")], length(ok))); out
}
# Rows of `newdata`: the unit, or NA for a new position, with the level and the scaled coordinates as an attribute.
position_lookup <- function(t, newdata, allow_new) {
    vars <- all.vars(t$group); need <- c(vars, all.vars(t$lhs)); miss <- setdiff(need, names(newdata))
    if (length(miss)) stop("variable not in 'newdata': ", paste(miss, collapse = ", "), "; use re.form = NA for predictions without random effects", call. = FALSE)
    lev <- if (!length(vars)) rep(1L, nrow(newdata)) else match(if (length(vars) == 1L) as.character(newdata[[vars]]) else do.call(paste, c(lapply(newdata[vars], as.character), sep = ":")), t$levels)
    if (anyNA(lev) && !allow_new) stop(sprintf("'newdata' has levels of '%s' that were not in the data; use allow.new.levels = TRUE", t$name), call. = FALSE)
    P <- coordinates_of(t, newdata) / t$scale; if (t$type == "ar1" && any(abs(P - round(P)) > 1e-8, na.rm = TRUE)) stop("ar1() needs whole-number positions", call. = FALSE)
    if (anyNA(P)) stop("missing positions in 'newdata'", call. = FALSE)
    key <- function(l, X) do.call(paste, c(list(l), lapply(seq_len(ncol(X)), function(j) signif(X[, j], 12)))); unit <- match(key(lev, P), key(t$unit_level, t$coords)); unit[is.na(lev)] <- NA
    structure(unit, where = list(level = lev, coords = P))
}
draw_position <- function(M, i, theta) { # one draw of the random effects of all units
    t <- M$terms[[i]]; th <- theta[M$tstart[i] + 1:2]; z <- stats::rnorm(nrow(t$coords)); L <- lapply(t$engine$sets, function(S) t(chol(position_cor(t, S, S, th[2L], TRUE))))
    for (j in seq_along(t$size)) { r <- t$first[j] + seq_len(t$size[j]) - 1L; z[r] <- L[[t$engine$pattern[j] + 1L]] %*% z[r] }
    th[1L] * z
}
