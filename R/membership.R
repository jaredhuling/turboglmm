# Multiple membership: random effects of rows that belong to several levels of a grouping factor, as in (1 | mm(school1, school2)). The
# weights of the levels in each row are the elements of a sparse matrix W with one column for each level, and row i has the random effect
# z_i' sum_l W_il b_l. The matrix is a column of the model frame, with the text of the call as its name.

is_mm <- function(group) is.call(group) && identical(group[[1L]], quote(mm))
has_members <- function(t) !is.null(t$W)
# The label of a grouping factor. The weights of mm() are left out.
group_label <- function(group) { if (is_mm(group)) group$weights <- NULL; deparse1(group) }

# The matrix W of a call mm(), with the names of the levels as column names, and the rows whose membership is unknown.
membership <- function(group, data, env) {
    label <- deparse1(group); if (is.data.frame(data) && is_sparse(data[[label]])) return(list(W = data[[label]], missing = logical(nrow(data)), given = FALSE)) # the model frame
    args <- as.list(group)[-1L]; nm <- names(args); if (is.null(nm)) nm <- rep("", length(args)); no <- function(...) stop(sprintf(...), call. = FALSE)
    if (length(bad <- setdiff(nm, c("", "weights")))) no("mm() has no argument '%s'; its arguments are the grouping variables, or a matrix, and 'weights'", bad[1L])
    value <- function(e) tryCatch(eval(e, if (is.environment(data)) NULL else data, if (is.environment(data)) data else env), error = function(x) no("%s in %s could not be evaluated: %s", deparse1(e), label, conditionMessage(x)))
    v <- lapply(args[nm == ""], value); w <- if ("weights" %in% nm) value(args$weights); if (!length(v)) no("mm() needs grouping variables")
    if (length(v) == 1L) {
        W <- v[[1L]]; if (is.data.frame(W)) W <- as.matrix(W)
        if (length(dim(W)) != 2L) no("mm() needs two or more grouping variables, or a matrix with one column for each level")
        if (!is.null(w)) no("'weights' cannot be combined with a matrix in mm(), because the elements of the matrix are the weights")
        if (!is_sparse(W)) { if (!is.numeric(W) && !is.logical(W) && !methods::is(W, "Matrix")) no("the matrix in %s must be numeric", label); W <- Matrix::Matrix(W + 0, sparse = TRUE) }
        W <- column_storage(W); if (is.null(colnames(W))) colnames(W) <- seq_len(ncol(W)); if (anyDuplicated(colnames(W))) no("the matrix in %s has several columns with the same name", label)
        unknown <- logical(nrow(W)); unknown[W@i[is.na(W@x)] + 1L] <- TRUE; W@x[is.na(W@x)] <- 0; if (any(is.infinite(W@x))) no("the matrix in %s has infinite values", label)
        rownames(W) <- NULL; return(list(W = Matrix::drop0(W), missing = unknown, given = FALSE))
    }
    if (any(!vapply(v, function(x) is.atomic(x) && is.null(dim(x)), TRUE))) no("the grouping variables in %s must be vectors", label)
    n <- length(v[[1L]]); if (any(lengths(v) != n)) no("the grouping variables in %s have different lengths", label)
    levels <- if (all(vapply(v, is.factor, TRUE))) unique(unlist(lapply(v, levels))) else if (all(vapply(v, function(x) is.numeric(x) && !is.object(x), TRUE))) as.character(sort(unique(unlist(v)))) else sort(unique(unlist(lapply(v, as.character))))
    code <- vapply(v, function(x) match(as.character(x), levels), integer(n)); dim(code) <- c(n, length(v)); there <- !is.na(code)
    if (is.null(w)) W <- there / pmax(rowSums(there), 1) else {
        W <- if (is.data.frame(w)) as.matrix(w) else w; if (!is.numeric(W) || length(dim(W)) != 2L || nrow(W) != n || ncol(W) != length(v)) no("'weights' in %s must be a matrix with one row for each row of the data and %d columns, for example cbind(w1, w2)", label, length(v))
        if (any(is.infinite(W))) no("'weights' in %s has infinite values", label)
    }
    unknown <- !rowSums(there) | rowSums(there & is.na(W)) > 0; k <- which(there & !is.na(W))
    list(W = Matrix::drop0(Matrix::sparseMatrix(i = row(code)[k], j = code[k], x = as.numeric(W[k]), dims = c(n, length(levels)), dimnames = list(NULL, levels))), missing = unknown, given = !is.null(w))
}

# The matrices of all terms with mm() for the rows of the data, or NULL.
membership_columns <- function(bars, data) {
    g <- Filter(is_mm, lapply(bars, `[[`, "group")); if (!length(g)) return(NULL)
    names(g) <- vapply(g, deparse1, ""); g <- g[!duplicated(names(g))]; env <- bars[[1L]]$env; lapply(g, membership, data, env)
}
# Sparse predictors and membership matrices must follow exactly the same row
# selection, including repeated rows and permutations that preserve the row count.
matrix_frame <- function(members, mats, call, env, default_action, response, data) {
    number <- seq_len(response)
    if (length(members)) {
        n <- vapply(members, function(m) nrow(m$W), 1L); if (any(n != n[1L])) stop("the terms with mm() have different numbers of rows", call. = FALSE)
        if (n[1L] != response) stop(sprintf("%s has %d rows, but the data have %d", names(members)[1L], n[1L], response), call. = FALSE)
        number[Reduce(`|`, lapply(members, `[[`, "missing"))] <- NA
    }
    key <- ".row_number"
    while (key %in% c(names(data), all.vars(call$formula))) key <- paste0(key, "_")
    frame <- complete_frame(numbered_call(call, data, number, key), env, default_action); i <- frame[[key]]
    if (anyNA(i)) stop("missing row indices or levels in mm() that 'na.action' does not remove", call. = FALSE)
    old <- attr(frame, "terms"); tt <- stats::terms(call$formula); at <- match(key, names(attr(old, "dataClasses")))
    attr(tt, "predvars") <- attr(old, "predvars")[-(at + 1L)]; attr(tt, "dataClasses") <- attr(old, "dataClasses")[-at]
    frame[[key]] <- NULL; attr(frame, "terms") <- tt
    for (l in names(mats)) frame[[l]] <- column_storage(mats[[l]][i, , drop = FALSE])
    for (l in names(members)) {
        W <- members[[l]]$W[i, , drop = FALSE]; s <- Matrix::rowSums(W); frame[[l]] <- W; one <- function(k) if (k == 1L) "row" else "rows"
        if (members[[l]]$given && (k <- sum(abs(s - 1) > 1e-6))) message(sprintf("the weights in %s do not add up to one in %d %s; they are used as given", l, k, one(k)))
        if (k <- sum(Matrix::rowSums(W != 0) == 0)) message(sprintf("%d %s of the data belong%s to no level of %s and %s a random effect of zero", k, one(k), if (k == 1L) "s" else "", l, if (k == 1L) "has" else "have"))
    }
    frame
}

# The levels of each row and their weights as matrices with one column for each level of the row with the most levels. Rows with
# fewer levels repeat the last one with weight zero. Levels are numbered from 0 and increase within a row.
membership_slots <- function(W) {
    R <- methods::as(Matrix::drop0(W), "RsparseMatrix"); k <- diff(R@p); r <- max(k, 1L); n <- nrow(W); i <- rep(seq_len(n), k); s <- sequence(k)
    lev <- matrix(0L, n, r); a <- matrix(0, n, r); lev[cbind(i, s)] <- R@j; a[cbind(i, s)] <- R@x
    for (c in seq_len(r)[-1L]) { short <- k < c; lev[short, c] <- lev[short, c - 1L] }
    list(lev = lev, member = a)
}

# Levels of new rows: the weights of the levels of the fit, and the sum of the squared weights of other levels.
members_at <- function(W, new = numeric(nrow(W))) structure(list(W = W, new = new), class = "turboglmm_members")
is_members <- function(l) inherits(l, "turboglmm_members")
#' @export
`[.turboglmm_members` <- function(x, i) members_at(unclass(x)$W[i, , drop = FALSE], unclass(x)$new[i])
new_membership <- function(t, newdata) {
    m <- tryCatch(membership(t$group, newdata, t$env), error = function(e) stop("the levels of ", t$name, " could not be found in 'newdata'; use re.form = NA for predictions without random effects. ", conditionMessage(e), call. = FALSE))
    if (nrow(m$W) != nrow(newdata)) stop(sprintf("the variables of %s were not found in 'newdata'", t$name), call. = FALSE)
    if (any(m$missing)) stop(sprintf("the levels of %s are missing in some rows of 'newdata'", t$name), call. = FALSE)
    m$W
}
match_members <- function(t, newdata, allow) {
    W <- new_membership(t, newdata); j <- match(colnames(W), t$levels); used <- Matrix::colSums(W != 0) > 0; new <- is.na(j) & used
    if (any(new) && !allow) stop(sprintf("'newdata' has levels of '%s' that were not in the data; use allow.new.levels = TRUE", t$name), call. = FALSE)
    T <- methods::as(W[, !is.na(j) & used, drop = FALSE], "TsparseMatrix"); to <- j[!is.na(j) & used]
    members_at(Matrix::sparseMatrix(i = T@i + 1L, j = to[T@j + 1L], x = T@x, dims = c(nrow(W), length(t$levels))), if (any(new)) Matrix::rowSums(W[, new, drop = FALSE]^2) else numeric(nrow(W)))
}
# The design Z of rows whose random effects are averaged over: its rows are multiplied by the square root of the sum of the squared weights, because
# the variance of the random part is z'Sz times this sum.
scaled_design <- function(Z, W) Z * sqrt(Matrix::rowSums(W^2))
# The random part sum_l W_il z_i'b_l, or z_i'b_l for rows with one level (0 or NA: no random effect).
random_rows <- function(Z, b, lev) {
    if (is_members(lev)) return(rowSums(Z * as.matrix(unclass(lev)$W %*% b)))
    lev[lev == 0L] <- NA; b <- b[lev, , drop = FALSE]; b[is.na(b)] <- 0; rowSums(Z * b)
}
