# Sparse designs of the fixed effects. A design with many columns that are mostly zero is stored as a sparse matrix of class dgCMatrix. The
# model and its estimates are those of the dense matrix; only the storage and the internal coordinates differ.

is_sparse <- function(X) methods::is(X, "sparseMatrix")
dense_x <- function(X) if (is_sparse(X)) { a <- attr(X, "assign"); X <- as.matrix(X); attr(X, "assign") <- a; X } else X
column_storage <- function(X) if (inherits(X, "dgCMatrix")) X else methods::as(methods::as(methods::as(X, "dMatrix"), "generalMatrix"), "CsparseMatrix")

# A design is stored as a sparse matrix if it has at least `columns` columns and at most a fraction `density` of its elements are not zero.
# With fewer columns or more elements, dense matrices are about as fast.
sparse_rule <- list(columns = 30L, density = 0.1)

# Design matrix of the terms object, sparse if that is likely to be worthwhile. `mf` is the model frame of the terms.
design_matrix <- function(tt, mf, contrasts, sparse = NULL) {
    wide <- if (is.null(sparse)) { k <- vapply(mf, function(v) if (is.factor(v)) nlevels(v) else if (is.character(v)) length(unique(v)) else 0L, 1L); any(k >= sparse_rule$columns) || prod(pmax(sort(k, decreasing = TRUE)[1:2], 1L), na.rm = TRUE) >= sparse_rule$columns && any(attr(tt, "order") > 1L) } else sparse
    if (wide) {
        X <- Matrix::sparse.model.matrix(tt, mf, contrasts.arg = contrasts); a <- attr(X, "assign"); k <- attr(X, "contrasts"); X <- column_storage(X)
        if (isTRUE(sparse) || is_worth_sparse(X)) { attr(X, "assign") <- a; attr(X, "contrasts") <- k; return(X) }
    }
    stats::model.matrix(tt, mf, contrasts.arg = contrasts)
}
is_worth_sparse <- function(X) ncol(X) >= sparse_rule$columns && length(X@x) <= sparse_rule$density * nrow(X) * as.numeric(ncol(X))

# ---- sparse matrices as terms of the formula --------------------------------

# Terms of the fixed effects whose value is a matrix from the Matrix package. Returns their labels and values, for all rows of the data.
matrix_terms <- function(fixed, data) {
    env <- environment(fixed); v <- all.vars(fixed[[3L]]); if (!length(v) || "." %in% v) return(NULL)
    from <- function(e) tryCatch(eval(e, if (is.environment(data)) NULL else data, if (is.environment(data)) data else env), error = function(e) NULL)
    big <- v[vapply(v, function(x) methods::is(from(as.name(x)), "Matrix"), TRUE)]; if (!length(big)) return(NULL)
    tt <- stats::terms(fixed); lab <- attr(tt, "term.labels"); has <- vapply(lab, function(l) any(big %in% all.vars(str2lang(l))), TRUE)
    n <- NROW(eval(fixed[[2L]], if (is.environment(data)) NULL else data, if (is.environment(data)) data else env))
    out <- lapply(lab[has], function(l) {
        X <- if (attr(tt, "order")[match(l, lab)] == 1L) from(str2lang(l))
        if (!methods::is(X, "Matrix")) stop("the matrix '", intersect(big, all.vars(str2lang(l)))[1L], "' can be used only as a term of its own, for example y ~ x + ", intersect(big, all.vars(str2lang(l)))[1L], "; interactions with it have to be computed first", call. = FALSE)
        check_matrix(X, l, n)
    })
    names(out) <- lab[has]; out
}
check_matrix <- function(X, label, n) {
    if (nrow(X) != n) stop(sprintf("the matrix '%s' has %d rows, but the data have %d", label, nrow(X), n), call. = FALSE)
    X <- column_storage(X); if (!all(is.finite(X@x))) stop("the matrix '", label, "' has missing or infinite values", call. = FALSE)
    X
}
# The fixed effects without the matrix terms.
without_terms <- function(fixed, labels) {
    if (!length(labels)) return(fixed)
    tt <- stats::terms(fixed); lab <- attr(tt, "term.labels"); off <- vapply(as.list(attr(tt, "variables"))[-1L][attr(tt, "offset")], deparse1, "")
    rhs <- c(if (attr(tt, "intercept") == 1L) "1" else "0", setdiff(lab, labels), off)
    out <- stats::as.formula(paste(if (attr(tt, "response") == 1L) deparse1(fixed[[2L]]), "~", paste(rhs, collapse = " + "))); environment(out) <- environment(fixed); out
}
matrix_names <- function(X, label) paste0(label, if (!is.null(colnames(X))) colnames(X) else if (ncol(X) > 1L) seq_len(ncol(X)))

# Adds the columns of the matrix terms to the design of the other terms, in the order of the terms in the formula.
add_matrix_terms <- function(fx, fixed, mats, sparse = NULL) {
    tt <- stats::delete.response(stats::terms(fixed)); lab <- attr(tt, "term.labels"); a <- attr(fx$X, "assign"); if (is.null(a)) a <- rep(0L, ncol(fx$X))
    a <- c(0L, match(attr(fx$terms, "term.labels"), lab))[a + 1L]; fx$matrix_terms <- names(mats); fx$own_terms <- fx$terms; fx$terms <- tt
    M <- lapply(names(mats), function(l) { X <- mats[[l]]; dimnames(X) <- list(NULL, matrix_names(X, l)); X }); a <- c(a, rep(match(names(mats), lab), vapply(M, ncol, 1L)))
    k <- attr(fx$X, "contrasts"); X <- bind_design(c(list(fx$X), M)); o <- order(a); X <- if (is.unsorted(a)) X[, o, drop = FALSE] else X
    if (!isTRUE(sparse) && !is_worth_sparse(X)) X <- as.matrix(X)
    attr(X, "assign") <- a[o]; attr(X, "contrasts") <- k; fx$X <- X; fx
}
bind_design <- function(L) column_storage(do.call(cbind, lapply(L, function(X) { rownames(X) <- NULL; column_storage(if (is_sparse(X)) X else Matrix::Matrix(X, sparse = TRUE)) })))

# Design of the fixed effects at new data. `fx` is the design of the fit.
new_fixed_design <- function(fx, newdata) {
    tt <- if (is.null(fx$own_terms)) fx$terms else fx$own_terms; n <- nrow(newdata)
    if (length(all.vars(tt))) { mf <- stats::model.frame(tt, newdata, xlev = fx$xlev, na.action = stats::na.pass); X <- design_matrix(tt, mf, fx$contrasts, if (is_sparse(fx$X)) TRUE else FALSE); off <- stats::model.offset(mf) }
    else { X <- matrix(1, n, attr(tt, "intercept"), dimnames = list(NULL, rep("(Intercept)", attr(tt, "intercept")))); off <- NULL }
    if (length(fx$matrix_terms)) {
        mats <- lapply(fx$matrix_terms, function(l) {
            v <- all.vars(str2lang(l)); if (!all(v %in% names(newdata))) stop("'newdata' needs the matrix '", setdiff(v, names(newdata))[1L], "', which can be added to a data frame with newdata$", setdiff(v, names(newdata))[1L], " <- ...", call. = FALSE)
            check_matrix(methods::as(eval(str2lang(l), newdata, environment(tt)), "CsparseMatrix"), l, n) })
        names(mats) <- fx$matrix_terms; X <- bind_design(c(list(X), lapply(names(mats), function(l) { Y <- mats[[l]]; dimnames(Y) <- list(NULL, matrix_names(Y, l)); Y })))
        if (length(miss <- setdiff(colnames(fx$X), colnames(X)))) stop("the matrix in 'newdata' does not have the column of the coefficient '", miss[1L], "'", call. = FALSE)
        X <- X[, colnames(fx$X), drop = FALSE]; if (!is_sparse(fx$X)) X <- as.matrix(X)
    }
    list(X = X, offset = off)
}

# ---- internal coordinates -----------------------------------------------------

# The columns are scaled to unit mean square and not orthogonalized, because orthogonal columns would not be sparse. Columns that depend
# linearly on earlier ones are found from the pivots of a Cholesky decomposition of the crossproducts.
scale_columns <- function(X, use = NULL) {
    Xu <- if (is.null(use) || all(use)) X else column_storage(X[use, , drop = FALSE])
    sc <- sqrt(Matrix::colMeans(Xu^2)); keep <- which(sc > 0); sc[!(sc > 0)] <- 1
    keep <- keep[independent_columns_cpp(column_storage(Xu[, keep, drop = FALSE]), 1 / sc[keep])]; D <- Matrix::Diagonal(x = 1 / sc[keep])
    list(X = column_storage((if (length(keep) == ncol(X)) X else X[, keep, drop = FALSE]) %*% D), B = column_storage(D), keep = keep, scale = 1 / sc[keep])
}
# X beta, X'v, and the crossproducts of the columns with weights, for either storage
x_times <- function(X, b) as.numeric(X %*% b)
t_times <- function(X, v) if (is_sparse(X)) as.numeric(Matrix::crossprod(X, v)) else as.numeric(crossprod(X, v))
# diag(L V L') and L V L' for a matrix L of either storage. With a sparse L the first is computed for blocks of rows, because L V is dense.
row_quad <- function(L, V) {
    if (!is_sparse(L)) { if (isS4(L)) L <- as.matrix(L); if (length(L) > 1e5 && ncol(L) > 60L) return(row_quad_cpp(L, V)); return(rowSums((L %*% V) * L)) } # a product of a sparse and a dense matrix is an S4 object
    n <- nrow(L); step <- max(1L, as.integer(2e7 / max(ncol(L), 1L))); if (n <= step) return(as.numeric(Matrix::rowSums((L %*% V) * L)))
    unlist(lapply(seq(1L, n, by = step), function(i) { B <- L[i:min(n, i + step - 1L), , drop = FALSE]; as.numeric(Matrix::rowSums((B %*% V) * B)) }))
}
sandwich <- function(L, V) if (isS4(L)) as.matrix(Matrix::tcrossprod(L %*% V, L)) else L %*% V %*% t(L)
# A dense matrix with many zeros, such as contrasts that select coefficients, in sparse storage
compact <- function(L) if (!is_sparse(L) && ncol(L) > 60L && sum(L != 0) < 0.1 * length(L)) column_storage(Matrix::Matrix(L, sparse = TRUE)) else L

# Coefficients of a generalized linear model without random effects as starting values, by a few steps of iteratively reweighted least squares.
sparse_start <- function(X, y, w, offset, family, steps = 4L) {
    n <- length(y); mu <- switch(family$family, poisson = y + 0.1, quasibinomial = (w * y + 0.5) / (w + 1), Gamma = pmax(y, 1e-3 * mean(y)), y)
    eta <- family$linkfun(mu); if (family$family == "gaussian" && family$link != "identity") eta <- family$linkfun(pmax(y, 0.1 * mean(abs(y)))); b <- NULL
    for (i in seq_len(steps)) {
        mu <- family$linkinv(eta); g <- family$mu.eta(eta); ww <- w * g^2 / family$variance(mu); z <- eta - offset + (y - mu) / g
        ok <- is.finite(ww) & is.finite(z); ww[!ok] <- 0; z[!ok] <- 0
        new <- weighted_solve_cpp(X, ww, z); if (!length(new) || any(!is.finite(new))) break
        e <- offset + x_times(X, new); if (any(!is.finite(e))) break
        done <- !is.null(b) && max(abs(e - eta)) < 0.1; b <- new; eta <- e; if (done) break
    }
    b
}

# Design of the fixed effects from a model frame, with the matrix terms.
fixed_design <- function(spec, frame) {
    mats <- Filter(is_sparse, frame); own <- without_terms(spec$fixed, intersect(names(mats), attr(stats::terms(spec$fixed), "term.labels")))
    if (!length(mats) || identical(own, spec$fixed)) return(sub_design(spec$fixed, frame, spec$contrasts, spec$sparse))
    a <- attr(frame, "terms"); f <- frame[!vapply(frame, is_sparse, TRUE)]; attr(f, "terms") <- a
    fx <- sub_design(own, f, spec$contrasts, spec$sparse); add_matrix_terms(fx, spec$fixed, mats[intersect(attr(stats::terms(spec$fixed), "term.labels"), names(mats))], spec$sparse)
}
# Parts of the package that need a dense design.
needs_dense <- function(spec, terms) {
    any(vapply(terms, function(t) term_part(t) != "cond" || is_position(t) || identical(t$type, "rr"), TRUE)) || !is.null(spec$correlation) || !is.null(spec$survey) || isTRUE(spec$prior$beta_prec > 0)
}
# The call of model.frame() with the additional variable .row_number in the formula, which has the given values.
numbered_call <- function(call, env, number) {
    f <- call$formula; data <- eval(call$data, env); own <- is.environment(data); e <- new.env(parent = if (own) data else environment(f)); assign(".row_number", number, e)
    f[[3L]] <- call("+", f[[3L]], quote(.row_number)); if (own) call$data <- e else environment(f) <- e # variables are looked up in `data` only if it is an environment
    call$formula <- f; call
}
# The rows of the matrices that belong to the rows of the model frame, as columns of the model frame.
add_matrices <- function(frame, mats, call, env) {
    n <- nrow(mats[[1L]]); if (nrow(frame) == n) i <- seq_len(n) else { # the same selection of rows, applied to their numbers
        i <- eval(numbered_call(call, env, seq_len(n)), env)[[".row_number"]] }
    for (l in names(mats)) frame[[l]] <- column_storage(mats[[l]][i, , drop = FALSE])
    frame
}
