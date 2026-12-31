cov_codes <- c(us = 0L, diag = 1L, homdiag = 2L, cs = 3L, homcs = 4L, ar1 = 5L, hetar1 = 6L,
               toep = 7L, homtoep = 8L, exp = 9L, gau = 10L, fixed = 11L, position = 12L, rr = 13L)
re_specials <- c("us", "diag", "homdiag", "cs", "homcs", "ar1", "hetar1", "toep", "homtoep", "exp", "gau", "mat", "rr")
# Columns of the design of a term, and internal random effects per level. They differ for reduced-rank terms.
term_rank <- function(t) if (identical(t$type, "rr")) t$rank else t$k

# ---- formula handling -------------------------------------------------------

# Writes the intercept before a term that is subtracted from random effects only, as in (1 | g) - 1. Otherwise splitForm() returns
# the subtracted term as a fixed effect.
explicit_intercept <- function(e) {
    if (!is.call(e) || length(e) != 3L || !identical(e[[1L]], as.name("+")) && !identical(e[[1L]], as.name("-"))) return(e)
    e[[2L]] <- explicit_intercept(e[[2L]])
    if (identical(e[[1L]], as.name("-")) && identical(reformulas::splitForm(stats::as.formula(call("~", e[[2L]])), specials = re_specials)$fixedFormula[[2L]], 1)) e[[2L]] <- call("+", 1, e[[2L]])
    e
}
# Splits the formula into its fixed part and a list of random-effects terms.
parse_formula <- function(formula) {
    if (!inherits(formula, "formula")) stop("'formula' must be a formula", call. = FALSE)
    if (length(formula) != 3L) stop("'formula' needs a response on the left-hand side", call. = FALSE)
    # Only the right-hand side is divided: without fixed effects, splitForm() returns the response in place of a formula.
    sp <- reformulas::splitForm(mark_constant(stats::as.formula(call("~", explicit_intercept(formula[[3L]])))), specials = re_specials)
    fixed <- stats::as.formula(call("~", formula[[2L]], mark_constant(sp$fixedFormula, back = TRUE)[[2L]]))
    environment(fixed) <- environment(formula)
    bars <- lapply(seq_along(sp$reTrmFormulas), function(i) {
        b <- mark_constant(sp$reTrmFormulas[[i]], back = TRUE)
        type <- sp$reTrmClasses[i]
        args <- as.list(sp$reTrmAddArgs[[i]])[-1L]
        if (isTRUE(eval(args$hom)) && type %in% c("cs", "ar1", "toep", "diag")) type <- paste0("hom", type)
        if (identical(eval(args$hom), FALSE) && type == "ar1") type <- "hetar1"
        type <- sub("^homar1$", "ar1", type)
        list(lhs = b[[2L]], group = b[[3L]], type = type, nu = eval(args$nu, environment(formula)), rank = if (type == "rr") rank_argument(args, environment(formula)), name = if (is.numeric(b[[3L]])) "all" else group_label(b[[3L]]), label = deparse1(b[[2L]]), env = environment(formula))
    })
    list(fixed = fixed, bars = bars)
}

# The rank in rr(0 + species | site, d = 2) or rr(0 + species | site, 2).
rank_argument <- function(args, env) {
    d <- if (!is.null(args$d)) args$d else if (length(args) && (is.null(names(args)) || !nzchar(names(args)[1L]))) args[[1L]] else 2
    d <- eval(d, env); if (!is.numeric(d) || length(d) != 1L || is.na(d) || d < 1 || d != round(d)) stop("the rank 'd' of rr() must be a positive whole number", call. = FALSE)
    as.integer(d)
}

# Terms with a constant as the group, such as exp(x + y | 1), are dropped without a message by
# splitForm(). The constant is replaced by a name before the call, and restored afterwards. It also drops
# calls of functions that share their name with a covariance structure, such as the covariates exp(x) and I(exp(x)).
# These calls contain no bar, and their function is renamed in the same way.
mark_constant <- function(e, back = FALSE) {
    if (!is.call(e)) return(e)
    if (is.name(e[[1L]])) {
        h <- as.character(e[[1L]])
        # Stop at the bar so that (x * z | g) and (1 | g * h) remain valid.
        if (!back && h %in% c("*", ":") && any(c("|", "||") %in% all.names(e)))
            stop("random effects must be added to the formula. Use x + (1 | g) for a random intercept or x + (1 + x | g) for a random intercept and slope", call. = FALSE)
        if (back) e[[1L]] <- as.name(sub("^\\.function_", "", h)) else if (h %in% re_specials && !any(c("|", "||") %in% all.names(e))) e[[1L]] <- as.name(paste0(".function_", h))
    }
    if (identical(e[[1L]], as.name("|")) && length(e) == 3L) { if (!back && is.numeric(e[[3L]])) e[[3L]] <- quote(.one_group) else if (back && identical(e[[3L]], quote(.one_group))) e[[3L]] <- 1 }
    for (i in seq_along(e)[-1L]) if (is.call(e[[i]])) e[[i]] <- mark_constant(e[[i]], back)
    e
}

# Splits a formula for zero inflation or dispersion. The random-effects terms carry
# the name of their part, "zi" or "disp".
parse_part <- function(f, part) {
    if (is.null(f)) return(NULL)
    p <- parse_formula(stats::as.formula(call("~", quote(.response), f[[length(f)]]), env = environment(f)))
    list(fixed = stats::as.formula(call("~", p$fixed[[3L]]), env = environment(f)), bars = lapply(p$bars, function(b) { b$part <- part; b }))
}
term_part <- function(t) if (is.null(t$part)) "cond" else t$part
# Do random effects enter a predictor other than that of the mean?
several_predictors <- function(object) any(object$component != "cond")
# Is the Laplace approximation exact?
exact_gaussian <- function(object) object$family$family == "gaussian" && object$family$link == "identity" && !several_predictors(object)

# One model frame holding the response and the raw variables of every part of the
# model, so that terms such as log(x) or poly(x, 2) can be evaluated in each part.
frame_formula <- function(fixed, bars, others, data) {
    env <- environment(fixed); bars <- lapply(bars, function(b) { if (is_mm(b$group)) b$group <- 1; b }) # see matrix_frame()
    vars <- unique(c(all.vars(fixed[[3L]]), unlist(lapply(bars, function(b) c(all.vars(b$lhs), all.vars(b$group)))), unlist(lapply(others, all.vars))))
    n <- NROW(eval(fixed[[2L]], data, env))
    for (g in unique(unlist(lapply(bars, function(b) all.vars(b$group)))))
        if (is.null(find_var(g, data, env))) stop("grouping variable not found: ", g, call. = FALSE)
    # constants and functions used inside terms stay in the formula environment
    ok <- vapply(vars, function(v) { x <- find_var(v, data, env); !is.null(x) && (is.atomic(x) || is.factor(x)) && NROW(x) == n }, TRUE)
    rhs <- 1
    for (v in vars[ok]) rhs <- call("+", rhs, as.name(v))
    stats::as.formula(call("~", fixed[[2L]], rhs), env = env)
}
find_var <- function(v, data, env) tryCatch(eval(as.name(v), if (is.environment(data)) NULL else data, if (is.environment(data)) data else env), error = function(e) NULL)

# Replaces "." on the right-hand side by the other columns of the data.
expand_dot <- function(pf, data) {
    if (!"." %in% all.vars(pf$fixed[[3L]])) return(pf)
    used <- unlist(lapply(pf$bars, function(b) all.vars(b$group)))
    d <- data[setdiff(names(data), used)]
    env <- environment(pf$fixed)
    pf$fixed <- stats::formula(suppressWarnings(stats::terms(pf$fixed, data = d))); # warns about ". - id", where id is already left out
    environment(pf$fixed) <- env
    pf
}

# factor() for numbers, without the conversion of every element to text.
quick_factor <- function(x) {
    if (is.factor(x) || !is.numeric(x) || is.object(x) || !is.null(dim(x)) || anyNA(x)) return(as.factor(x))
    u <- sort(unique(x)); l <- as.character(u); if (anyDuplicated(l)) return(as.factor(x))
    structure(match(x, u), levels = l, class = "factor")
}
# Split a nested group at formula operators only. In particular, the variables
# inside a call such as ceiling(id / 3) are not separate grouping factors.
group_parts <- function(group) {
    if (is.call(group) && (identical(group[[1L]], quote(`:`)) || identical(group[[1L]], quote(`+`))) && length(group) == 3L)
        c(group_parts(group[[2L]]), group_parts(group[[3L]]))
    else list(group)
}
group_factor <- function(group, data, env = parent.frame()) {
    if (!length(all.vars(group))) return(factor(rep("all", nrow(data)))) # as in exp(x + y | 1)
    parts <- group_parts(group)
    f <- lapply(parts, function(e) {
        x <- if (is.symbol(e)) data[[as.character(e)]] else eval(e, data, env)
        if (is.null(x)) stop("grouping variable not found: ", deparse1(e), call. = FALSE)
        if (!is.atomic(x) || !is.null(dim(x)) || length(x) != nrow(data) || anyNA(x))
            stop("'", deparse1(e), "' must give one nonmissing group per row; try creating the grouping column before fitting", call. = FALSE)
        g <- quick_factor(x)
        if (any(tabulate(g, nlevels(g)) == 0L)) g <- droplevels(g)
        if (length(parts) > 1L) {
            # Escape separators within a component so ("a:b", "c") and ("a", "b:c") stay distinct.
            lev <- levels(g)
            if (any(grepl("[:%]", lev))) levels(g) <- gsub(":", "%3A", gsub("%", "%25", lev, fixed = TRUE), fixed = TRUE)
        }
        g
    })
    if (length(f) == 1L) f[[1L]] else interaction(f, sep = ":", drop = TRUE, lex.order = TRUE)
}

new_groups <- function(t, newdata) {
    vars <- if (is.null(t$group_vars)) all.vars(t$group) else t$group_vars
    if (!all(vars %in% names(newdata))) stop("grouping variable not in 'newdata': ", t$name, "; use re.form = NA for predictions without random effects", call. = FALSE)
    if (is.symbol(t$group)) return(as.character(newdata[[as.character(t$group)]]))
    as.character(group_factor(t$group, newdata, t$env))
}

# ---- designs ---------------------------------------------------------------

# Rescales and rotates the columns of a design so that they are orthonormal up
# to a factor sqrt(n), and drops linearly dependent columns. X[, keep] %*% B is
# the design used internally, so beta = B beta_internal. Scaling problems and
# collinearity in the covariates therefore cannot reach the optimizer.
# `use` marks the rows with a positive weight, which determine the columns that can be estimated.
orthogonalize <- function(X, use = NULL) {
    p <- ncol(X); if (p == 0L) return(list(X = X, B = matrix(0, 0L, 0L), keep = integer()))
    if (is_sparse(X)) return(scale_columns(X, use))
    full <- X; if (!is.null(use) && !all(use)) X <- X[use, , drop = FALSE]
    n <- nrow(X)
    if (is.double(X)) { r <- orthogonal_columns_cpp(X); if (r$ok) return(list(X = if (nrow(full) == n) r$X else full %*% r$B, B = r$B, keep = seq_len(p))) } # columns far from linearly dependent
    sc <- sqrt(colMeans(X^2)); sc[!(sc > 0)] <- 1
    qx <- qr(sweep(X, 2L, sc, "/"), tol = 1e-9)
    r <- qx$rank
    piv <- qx$pivot[seq_len(r)]
    o <- order(piv)
    if (r < p || is.unsorted(piv)) { # refactor so that the kept columns stay in order
        piv <- piv[o]
        qx <- qr(sweep(X[, piv, drop = FALSE], 2L, sc[piv], "/"), tol = 0)
    }
    R <- qr.R(qx)
    B <- backsolve(R, diag(sqrt(n), r))
    B <- sweep(B, 2L, ifelse(diag(R) < 0, -1, 1), "*")
    B <- B / sc[piv]
    list(X = full[, piv, drop = FALSE] %*% B, B = B, keep = piv)
}

# model.frame() drops contrasts when it resets factor levels, even when the
# levels are unchanged. Keep matching factors and check all other levels.
prediction_frame <- function(tt, data, xlev) {
    for (v in names(xlev)) if (is.factor(data[[v]]) && identical(levels(data[[v]]), xlev[[v]]))
        xlev[[v]] <- NULL
    stats::model.frame(tt, data, na.action = stats::na.pass, xlev = xlev)
}

term_matrix <- function(bar, data, tt = NULL, xlev = NULL) {
    if (is_curve(bar)) return(list(Z = curve_design(bar, data)))
    if (is.null(tt)) { tt <- stats::terms(stats::as.formula(call("~", bar$lhs))); environment(tt) <- bar$env }
    if (length(attr(tt, "term.labels"))) {
        mf <- prediction_frame(tt, data, xlev)
        tt <- attr(mf, "terms"); Z <- stats::model.matrix(tt, mf, contrasts.arg = bar$contrasts); xlev <- stats::.getXlevels(tt, mf)
    } else Z <- matrix(1, nrow(data), 1L, dimnames = list(NULL, "(Intercept)"))
    list(Z = unname_rows(Z), xlev = xlev, tt = tt, contrasts = attr(Z, "contrasts"))
}
unname_rows <- function(Z) { rownames(Z) <- NULL; attr(Z, "assign") <- attr(Z, "contrasts") <- NULL; Z }

# Builds the random-effects terms: raw designs, the transformation A between the
# raw and the internal scale (b = A b_internal), and grouping factors.
make_terms <- function(bars, data, cov = NULL, cov_inverse = NULL) {
    bars <- unlist(lapply(bars, function(b) if (identical(b$type, "curve")) curve_terms(b, data) else list(b)), recursive = FALSE)
    out <- vector("list", length(bars))
    for (i in seq_along(bars)) {
        b <- bars[[i]]; W <- NULL
        if (is_mm(b$group)) {
            if (!b$type %in% names(cov_codes)[1:9] || is_curve(b)) stop(sprintf("%s() cannot be combined with mm()", b$type), call. = FALSE)
            if (!is.null(cov[[b$name]]) || !is.null(cov_inverse[[b$name]])) stop("known covariance matrices are not available for the levels in mm()", call. = FALSE)
            W <- membership(b$group, data, b$env)$W; W <- W[, Matrix::colSums(W != 0) > 0, drop = FALSE]; if (!ncol(W)) stop(sprintf("no row belongs to a level of %s", b$name), call. = FALSE)
            g <- factor(colnames(W)[membership_slots(W)$lev[, 1L] + 1L], levels = colnames(W)) # one of the levels of each row; W has all of them
        } else {
            if (is.call(b$group)) b$group_vars <- intersect(all.vars(b$group), names(data))
            g <- group_factor(b$group, data, b$env)
        }
        if (!is.null(P <- coordinates_of(b, data))) { out[[i]] <- make_position_term(b, P, g); next }
        if (!length(all.vars(b$group))) stop(sprintf("the random effects in (%s | %s) have a constant as their group; this is available for processes in time or space, for example exp(x + y | 1)", b$label, deparse1(b$group)), call. = FALSE)
        if (is_curve(b)) { m <- list(Z = b$Z); b$Z <- NULL } else m <- term_matrix(b, data)
        Z <- m$Z; k <- ncol(Z); type <- b$type
        if (k == 0L) stop(sprintf("the random-effects term (%s | %s) has no coefficients", b$label, b$name), call. = FALSE)
        extra <- matrix(0, 0L, 0L)
        names_k <- colnames(Z)
        if (type == "rr") {
            if (b$rank > k) stop(sprintf("rr(%s | %s) has %d coefficient%s, so its rank 'd' can be at most %d", b$label, b$name, k, if (k > 1L) "s" else "", k), call. = FALSE)
            if (b$rank >= nlevels(g)) stop(sprintf("the rank of rr(%s | %s) must be smaller than the number of levels of '%s', which is %d", b$label, b$name, b$name, nlevels(g)), call. = FALSE)
            if (any(colSums(Z != 0) == 0)) stop(sprintf("some coefficients of rr(%s | %s) do not occur in the data: %s", b$label, b$name, paste(names_k[colSums(Z != 0) == 0], collapse = ", ")), call. = FALSE)
            if (k > 1L) extra <- matrix(as.numeric(b$rank))
        }
        if (k == 1L) type <- "us"
        if (type %in% c("exp", "gau")) {
            pos <- suppressWarnings(as.numeric(sub("^.*?(-?[0-9.]+([eE][-+]?[0-9]+)?)$", "\\1", names_k)))
            if (anyNA(pos)) stop(sprintf("%s() needs a factor whose levels are numeric positions, for example %s(0 + factor(time) | id)", type, type), call. = FALSE)
            extra <- as.matrix(stats::dist(pos)); extra <- extra / mean(extra[lower.tri(extra)])
        }
        known <- cov[[b$name]]
        levels_g <- levels(g)
        if (!is.null(known)) {
            # Known covariance between levels: one level whose coefficients are the
            # levels of the grouping factor.
            if (k != 1L || names_k != "(Intercept)")
                stop(sprintf("a known covariance matrix for '%s' requires the term (1 | %s)", b$name, b$name), call. = FALSE)
            known <- as.matrix(known)
            if (is.null(rownames(known)) || !all(levels_g %in% rownames(known)))
                stop(sprintf("the covariance matrix for '%s' needs row and column names that include every level", b$name), call. = FALSE)
            known <- known[levels_g, levels_g, drop = FALSE]
            L <- tryCatch(t(chol(known)), error = function(e) stop(sprintf("the covariance matrix for '%s' is not positive definite", b$name), call. = FALSE))
            out[[i]] <- c(b, list(k = length(levels_g), names = levels_g, xlev = NULL, known = TRUE, extra = L,
                                  A = diag(length(levels_g)), f = factor(rep("all", length(g))), index = as.integer(g), levels = levels_g))
            out[[i]]$type <- "fixed"; out[[i]]$fname <- paste0(b$name, " (known covariance)")
            next
        }
        Q <- NULL
        if (!is.null(cov_inverse[[b$name]])) { # the levels are those of the matrix, including levels without data
            if (k != 1L || names_k != "(Intercept)") stop(sprintf("an inverse covariance matrix for '%s' requires the term (1 | %s)", b$name, b$name), call. = FALSE)
            Q <- check_inverse(cov_inverse[[b$name]], levels_g, b$name); g <- factor(levels_g[g], levels = rownames(Q)); levels_g <- levels(g)
        }
        ZZ <- crossprod(Z) / nrow(Z); rms <- sqrt(diag(ZZ)); rms[!(rms > 0)] <- 1
        A <- if (type %in% c("us", "diag") && (k == 1L || type == "diag")) diag(1 / rms, k)
             else if (type == "us") {
                 R <- tryCatch(chol(ZZ / tcrossprod(rms)), error = function(e) NULL)
                 if (is.null(R) || min(diag(R)) < 1e-3) { # nearly dependent columns need the decomposition of Z itself
                 q <- qr(sweep(Z, 2L, rms, "/"), tol = 1e-7)
                 if (q$rank < k)
                     stop(sprintf("the columns of the random-effects term (%s | %s) are linearly dependent, so their covariance cannot be estimated; remove one of: %s",
                                  b$label, b$name, paste(names_k, collapse = ", ")), call. = FALSE)
                 R <- qr.R(q) / sqrt(nrow(Z))
                 }
                 backsolve(R, diag(k)) / rms
             } else if (type == "rr") diag(sqrt(colSums(Z != 0) / pmax(colSums(Z^2), 1e-300)), k) # scale of the nonzero elements
             else diag(1 / sqrt(mean(rms^2)), k)
        b$contrasts <- m$contrasts
        out[[i]] <- c(b, list(k = k, names = names_k, xlev = m$xlev, tt = m$tt, known = FALSE, extra = extra, A = A, Z = Z, f = g, levels = levels_g))
        out[[i]]$type <- type; out[[i]]$fname <- b$name; if (!is.null(Q)) { out[[i]]$Q <- Q; out[[i]]$fname <- paste0(b$name, " (inverse covariance)") }
        if (!is.null(W)) { out[[i]]$W <- W; out[[i]]$fname <- deparse1(b$group) }
    }
    for (i in seq_along(out)) if (term_part(out[[i]]) != "cond") out[[i]]$name <- paste0(out[[i]]$part, "~", out[[i]]$name)
    if (length(out) > 1L) {
        # Two free intercept variances for the same groups enter the covariance only through their sum.
        intercept <- vapply(out, function(t) t$type %in% c("us", "diag") && "(Intercept)" %in% t$names && !is_curve(t), TRUE)
        groups <- vapply(out[intercept], function(t) paste(term_part(t), deparse1(t$group)), "")
        duplicate <- anyDuplicated(groups)
        if (duplicate) {
            g <- out[intercept][[duplicate]]$name
            stop("repeated random intercept for '", g, "'. Include the intercept only once. For a separate slope use (0 + x | ", g, ")", call. = FALSE)
        }
    }
    out
}

# An inverse covariance matrix as a sparse matrix with all elements stored, after checks of its names and symmetry.
check_inverse <- function(Q, used, name) {
    no <- function(...) stop(sprintf("the matrix for '%s' in 'cov_inverse' %s", name, sprintf(...)), call. = FALSE)
    if (is.data.frame(Q) || length(dim(Q)) != 2L || nrow(Q) != ncol(Q)) no("must be a square matrix, such as a sparse matrix of the package Matrix")
    nm <- if (is.null(rownames(Q))) colnames(Q) else rownames(Q)
    if (is.null(nm) || anyDuplicated(nm)) no("needs row names that identify each level once")
    if (!is.null(colnames(Q)) && !identical(as.character(colnames(Q)), as.character(nm))) no("has different row and column names")
    if (length(out <- setdiff(used, nm))) no("has no row for %d level%s in the data, such as '%s'", length(out), if (length(out) > 1L) "s" else "", out[1L])
    Q <- methods::as(methods::as(methods::as(Matrix::Matrix(Q, sparse = TRUE), "dMatrix"), "generalMatrix"), "CsparseMatrix"); dimnames(Q) <- NULL
    if (!all(is.finite(Q@x))) no("has values that are missing or not finite")
    if (max(abs((d <- Q - Matrix::t(Q))@x), 0) > 1e-8 * max(abs(Q@x))) no("is not symmetric")
    if (any(Matrix::diag(Q) <= 0)) no("is not positive definite")
    Q <- methods::as(methods::as(Matrix::drop0((Q + Matrix::t(Q)) / 2), "generalMatrix"), "CsparseMatrix"); dimnames(Q) <- list(nm, nm); Q
}
# Are the levels of the grouping factor of a term dependent?
# Are the random effects of the rows of different levels correlated?
dependent_levels <- function(t) t$known || !is.null(t$Q) || has_members(t)
# Is the likelihood a product of integrals of dimension 3 or less over the levels of one factor?
quadrature_possible <- function(M) length(M$factors) == 1L && M$factors[[1L]]$K <= 3L && all(vapply(M$terms, function(t) is.null(t$Q) && !has_members(t), TRUE))
# Draws from N(0, Q^{-1}), one for each level. With Q = P'LL'P, these are P'L^{-T}z for standard normal z.
draw_inverse <- function(Q) { C <- Matrix::Cholesky(Matrix::forceSymmetric(Q), LDL = FALSE); as.numeric(Matrix::solve(C, Matrix::solve(C, stats::rnorm(nrow(Q)), system = "Lt"), system = "Pt")) }

raw_design <- function(t) {
    if (is_position(t)) return(matrix(0, nrow(t$Z), t$k)) # these columns are computed in the engine
    if (!t$known) return(t$Z)
    Z <- matrix(0, length(t$index), t$k); Z[cbind(seq_along(t$index), t$index)] <- 1; Z
}

# Response, checked against the family, with errors that say what to do.
# Removes rounding error from whole numbers. Other values are kept, with a warning: the log likelihoods of counts are
# defined for them through the gamma function, and their derivatives are linear in the response, as in glm().
near_whole <- function(y, tol, message) {
    r <- round(y); d <- abs(y - r); d[!is.finite(d)] <- 0; whole <- d <= tol
    if (!all(whole)) warning(message, call. = FALSE)
    ifelse(whole, r, y)
}
is_whole <- function(resp) all(resp$y == round(resp$y)) && all(resp$size == round(resp$size))
make_response <- function(y, w, family) {
    name <- family$family; n <- NROW(y)
    ones <- rep(1, n); w <- if (is.null(w)) ones else as.numeric(w)
    if (min(w, 1) < 0) stop("negative weights are not allowed", call. = FALSE)
    size <- ones; ncat <- 0L; lev <- NULL
    if (name == "cumulative") {
        if (!is.factor(y)) y <- factor(y, ordered = TRUE)
        y <- droplevels(y); lev <- levels(y); ncat <- length(lev)
        if (any(w == 0) && any(w > 0) && any(tabulate(y[w > 0], ncat) == 0L))
            stop("an ordinal category occurs only in rows with zero weight; remove those rows before fitting", call. = FALSE)
        if (ncat < 3L) stop("an ordinal response needs at least 3 categories; use family = binomial for 2", call. = FALSE)
        y <- as.numeric(y)
    } else if (is_binomial(name)) {
        if (is.matrix(y)) {
            if (ncol(y) != 2L) stop("a matrix response must have two columns: successes and failures", call. = FALSE)
            if (any(!is.finite(y)) || any(y < 0)) stop("successes and failures must be finite and nonnegative", call. = FALSE)
            size <- y[, 1L] + y[, 2L]; y <- y[, 1L]
        } else {
            if (is.character(y)) stop("a binomial response cannot be a character vector; use a factor, whose first level is the failure, or a comparison such as I(y == \"", y[1L], "\")", call. = FALSE)
            if (is.factor(y)) {
                lev <- levels(y) # the first level is failure even if every observed response is a success
                if (length(lev) > 2L) message("the response has ", length(lev), " levels; '", lev[1L], "' is modeled as failure and all others as success")
                y <- as.numeric(y != lev[1L])
            }
            y <- as.numeric(y)
            if (any(y < 0 | y > 1)) stop("a binomial response must be 0/1, a two-level factor, a proportion with 'weights' giving the number of trials, or cbind(successes, failures)", call. = FALSE)
            size <- w; w <- rep(1, n); y <- y * size
        }
        y <- near_whole(y, 1e-6 * pmax(1, size), "the number of successes is not a whole number in some rows. The binomial log likelihood is evaluated at these values, as in glm(). If the response is a proportion, pass the number of trials as 'weights'")
    } else {
        if (is.factor(y) || is.character(y)) stop(sprintf("the %s family needs a numeric response", name), call. = FALSE)
        if (is.matrix(y) && ncol(y) > 1L) stop("matrix responses are supported only for binomial models", call. = FALSE)
        y <- as.numeric(y)
        if (is_count(name)) {
            if (any(y < 0)) stop(sprintf("the %s family needs a nonnegative response", name), call. = FALSE)
            y <- near_whole(y, 1e-6, sprintf("the response of the %s family is not a whole number in some rows. The log likelihood is evaluated at these values, as in glm(). For a rate, model the count and add offset(log(exposure))", name))
        }
        if (name == "tweedie" && any(y < 0)) stop("the tweedie family needs a nonnegative response", call. = FALSE)
    }
    if (!is.finite(sum(y)) && any(!is.finite(y))) stop("the response has non-finite values", call. = FALSE)
    list(y = as.numeric(y), size = as.numeric(size), wt = w, ncat = ncat, levels = lev)
}
# Known dispersions v from offset(log(v)). For the families below, the dispersion of an observation is phi / wt, so an
# offset is the same as a division of the prior weight by v, also in the constant of the likelihood. For the others,
# such as the negative binomial, the offset is `known`, which is added to the logarithm of the dispersion.
weighted_families <- c("gaussian", "Gamma", "inverse.gaussian", "t", "lognormal", "tweedie")
disp_design <- function(f, frame, family) {
    tt <- stats::terms(f); k <- attr(tt, "offset"); if (!length(k)) return(sub_design(f, frame))
    e <- lapply(as.list(attr(tt, "variables"))[-1L][k], `[[`, 2L); rhs <- if (attr(tt, "intercept") == 1L) 1 else 0
    for (l in attr(tt, "term.labels")) rhs <- call("+", rhs, str2lang(l))
    d <- sub_design(stats::as.formula(call("~", rhs), env = environment(f)), frame); d$known_terms <- e; o <- eval_offsets(d, frame)
    if (any(!is.finite(o))) stop("the offset in 'dispformula' has values that are not finite; with offset(log(v)), the variances v must be positive", call. = FALSE)
    if (family$family %in% weighted_families) d$offset <- o else attr(d$X, "known") <- o
    d
}
# Sum of the offsets of the dispersion model, or 0 without offsets.
eval_offsets <- function(d, data) {
    n <- nrow(data); o <- numeric(n)
    for (e in d$known_terms) { v <- as.numeric(eval(e, data, environment(d$terms))); if (!length(v) %in% c(1L, n)) stop("offset(", deparse1(e), ") in 'dispformula' has ", length(v), " values for ", n, " rows", call. = FALSE); o <- o + v }
    if (length(d$known_terms)) o else 0
}
# Replaces single numbers in the offsets of a formula, such as theta in offset(log(theta)), by their values, so that a fit does
# not change when the variable is changed later.
fix_offsets <- function(f, columns, data) {
    env <- environment(f)
    value <- function(e) {
        if (is.name(e)) { v <- as.character(e); if (nzchar(v) && !v %in% columns && is.numeric(x <- find_var(v, data, env)) && length(x) == 1L) return(as.numeric(x)); return(e) }
        if (is.call(e)) for (i in seq_along(e)[-1L]) e[[i]] <- value(e[[i]])
        e
    }
    walk <- function(e) { if (!is.call(e)) return(e); if (identical(e[[1L]], as.name("offset"))) return(value(e)); for (i in seq_along(e)[-1L]) e[[i]] <- walk(e[[i]]); e }
    f[[length(f)]] <- walk(f[[length(f)]]); f
}
# Logarithm of the dispersion without random effects, for coefficients `a` and a design `X` that may have a known part.
log_dispersion <- function(X, a) {
    r <- if (length(a)) as.numeric(X[, names(a), drop = FALSE] %*% a) else numeric(nrow(X)); k <- attr(X, "known"); if (is.null(k)) r else r + k
}
known_dispersion <- function(resp, dp) {
    if (is.null(dp$offset)) return(resp)
    resp$wt <- resp$wt * exp(-as.numeric(dp$offset)); resp
}
# Rows that contribute to the likelihood. As in glm(), only these count as observations.
used_rows <- function(resp) resp$wt > 0 & resp$size > 0
# Which bounds occur in an ordered beta response: 1 for 0, 2 for 1, 3 for both.
bounds_in <- function(resp, name) {
    if (name != "ordbeta") return(0L)
    y <- resp$y[used_rows(resp)]
    as.integer(any(y == 0) + 2L * any(y == 1))
}
# Reuse the design only when the same rows contribute to the likelihood.
# Both the ordered-beta cutpoints and the engine's response vectors depend on y.
replace_response <- function(M, spec, frame, y) {
    resp <- make_response(y, stats::model.weights(frame), spec$family)
    if (resp$ncat != M$data$family$ncat) stop("the new response has a different number of categories", call. = FALSE)
    if (!identical(used_rows(M$resp), used_rows(resp))) return(build_model(spec, frame))
    check_support(resp, spec$family$family, !is.null(spec$ziformula), M$offset)
    M$resp <- known_dispersion(resp, M$dp)
    M$data$family$bounds <- bounds_in(resp, spec$family$family)
    for (v in c("y", "size", "wt")) M$data[[v]] <- M$resp[[v]][M$perm]
    M
}

check_support <- function(resp, name, zi, off = NULL) {
    y <- resp$y
    if (name %in% c("gaussian", "t") && length(y) > 1L && all(y == y[1L]) && !is.null(off) && all(off == off[1L]))
        stop("the response has the same value in all rows used", call. = FALSE)
    if ((is_count(name) || name == "tweedie") && all(y == 0)) warning("every response is zero, so the estimates are at the limit of their range and have no meaning", call. = FALSE)
    if (name %in% c("Gamma", "inverse.gaussian", "lognormal") && any(if (zi) y < 0 else y <= 0))
        stop(sprintf("the %s family needs a positive response%s", name, if (any(y < 0)) "" else "; for exact zeros add ziformula = ~ 1 or use family = tweedie()"), call. = FALSE)
    if (name == "tweedie" && all(y > 0)) message("no response is zero, whereas the tweedie family is intended for data with exact zeros; Gamma(link = \"log\") and lognormal() are alternatives")
    if (name == "ordbeta") {
        if (any(y < 0 | y > 1)) stop("the ordbeta family needs values from 0 to 1; a response between a and b can be rescaled as (y - a) / (b - a)", call. = FALSE)
        y <- y[used_rows(resp)]
        if (length(y) && all(y == 0 | y == 1)) stop("every response is 0 or 1; use family = binomial", call. = FALSE)
        if (length(y) && all(y > 0 & y < 1)) message("no response equals 0 or 1, so the ordbeta family is the same as beta_family()")
    }
    if (name == "beta" && any(y >= 1 | (if (zi) y < 0 else y <= 0)))
        stop("the beta family needs values strictly between 0 and 1", if (all(y <= 1 & y >= 0)) "; for exact zeros or ones use family = ordbeta()" else "", call. = FALSE)
    if (is_truncated(name) && !zi && any(y == 0))
        stop("truncated count families need positive counts; add ziformula = ~ 1 for a hurdle model", call. = FALSE)
}

# ---- everything the compiled engine needs -----------------------------------

engine_data <- function(resp, offset, X, Xdisp, Xzi, terms, family, prior, correlation = NULL, nested = FALSE) {
    name <- family$family; tab <- family_table[[name]]
    ordinal <- name == "cumulative"
    n <- length(resp$y); all_used <- min(resp$wt) > 0 && min(resp$size) > 0; use <- if (!all_used) used_rows(resp)
    if (!all_used && !any(use)) stop("every weight is zero", call. = FALSE)
    center <- NULL
    if (ordinal) {
        X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
        if (is_sparse(X)) center <- rep(0, ncol(X)) else { center <- colMeans(if (all_used) X else X[use, , drop = FALSE]); X <- sweep(X, 2L, center) }
    }
    ox <- orthogonalize(X, use)
    od <- orthogonalize(Xdisp, use); oz <- if (is.null(Xzi)) NULL else orthogonalize(Xzi, use)
    # predictors other than that of the mean that contain random effects
    parts <- intersect(c("disp", "zi"), vapply(terms, term_part, ""))
    # terms that share a grouping factor form one block
    keys <- vapply(terms, function(t) t$fname, "")
    ukeys <- unique(keys)
    factors <- lapply(ukeys, function(k) {
        idx <- which(keys == k); idx <- idx[order(vapply(terms[idx], is_position, TRUE))] # position terms last
        t <- terms[[idx[1L]]]; s <- if (has_members(t)) membership_slots(t$W)
        c(list(terms = idx, lev = if (is.null(s)) as.integer(t$f) else s$lev + 1L, m = nlevels(t$f), K = sum(vapply(terms[idx], term_rank, 1L))), if (!is.null(s)) list(member = s$member, W = t$W))
    })
    ord <- integer()
    if (length(factors)) {
        # eliminate first the factor that leaves the cheapest remaining problem
        m <- vapply(factors, `[[`, 1L, "m"); K <- vapply(factors, `[[`, 1L, "K")
        cost <- m * K^3 + (sum(m * K) - m * K)^3 + 5 * n * (sum(K) - K)^2
        ord <- if (nested) order(-m) else c(which.min(cost), setdiff(order(-m * K), which.min(cost))) # with survey weights, from the innermost factor to the outermost
        # Rows with several levels of a factor: this factor cannot be eliminated first. The largest other factor is, if it is at least as large. Otherwise
        # the engine adds a first factor without coefficients in the model; see `hidden` in engine.h.
        several <- vapply(factors, function(f) !is.null(f$member), TRUE)
        if (any(several)) { large <- which(!several & m * K >= sum((m * K)[several])); first <- if (length(large)) large[which.max((m * K)[large])] else which(several)[1L]; ord <- c(first, setdiff(order(-m * K), first)) }
        factors <- factors[ord]
        sorted <- !several[ord[1L]] && !is.unsorted(factors[[1L]]$lev)
        # the crossproducts of a Gaussian model do not depend on the order of the rows; see sort_model()
        later <- !sorted && name == "gaussian" && family$link == "identity" && is.null(correlation) && !length(parts) && ncol(od$X) <= 1L && !any(vapply(terms, is_position, TRUE)) && !any(several)
        sorted <- sorted || later; perm <- if (sorted) seq_len(n) else order(factors[[1L]]$lev[seq_len(n)])
        # with an inverse covariance matrix, the rows with the same levels of all factors are adjacent; see `Q` in engine.h
        if (several[ord[1L]] || any(vapply(terms, function(t) !is.null(t$Q), TRUE))) { perm <- do.call(order, unname(as.data.frame(do.call(cbind, lapply(factors, `[[`, "lev"))))); sorted <- !is.unsorted(perm); later <- FALSE }
    } else { perm <- seq_len(n); sorted <- TRUE; later <- FALSE }
    # correlated residuals also need the rows of a group together, in the order of their positions
    rescor <- if (is.null(correlation)) NULL else correlation(if (length(factors)) factors[[1L]]$lev else rep(1L, n))
    if (!is.null(rescor)) { perm <- rescor$order; rescor$order <- NULL; sorted <- FALSE }
    rows <- if (sorted) function(x) x else function(x) if (length(dim(x)) == 2L) x[perm, , drop = FALSE] else x[perm] # the rows in the order of the first factor
    tpos <- vector("list", length(terms)); zpos <- integer(length(terms)) # columns before the term, among the internal random effects and in the design
    fac <- lapply(seq_along(factors), function(f) {
        col <- zcol <- 0L; Zs <- list(); part <- integer()
        for (i in factors[[f]]$terms) {
            t <- terms[[i]]
            Zs[[length(Zs) + 1L]] <- rows(if (t$known || is_position(t)) raw_design(t) else if (t$k == 1L && t$A[1L] == 1) t$Z else t$Z %*% t$A)
            tpos[[i]] <<- c(f, col); zpos[i] <<- zcol; col <- col + term_rank(t); zcol <- zcol + t$k; part <- c(part, rep(match(term_part(t), parts, 0L), t$k))
        }
        c(list(m = factors[[f]]$m, K = as.integer(factors[[f]]$K), Z = unname(do.call(cbind, Zs)), lev = rows(factors[[f]]$lev) - 1L, part = part), if (!is.null(Q <- terms[[factors[[f]]$terms[1L]]]$Q)) list(Q = unname(Q)), if (!is.null(factors[[f]]$member)) list(member = rows(factors[[f]]$member)))
    })
    zi <- !is.null(oz)
    disp <- isTRUE(tab$disp)
    pen <- as.numeric(prior$beta_prec) > 0
    data <- list(y = rows(resp$y), size = rows(resp$size), wt = rows(resp$wt), offset = rows(offset),
                 X = if (is_sparse(ox$X)) column_storage(rows(ox$X)) else unname(rows(ox$X)),
                 logdet_x = if (ncol(ox$B)) sum(log(abs(if (is_sparse(ox$X)) ox$scale else diag(ox$B)))) else 0,
                 family = list(code = tab$code, link_code = link_codes[[family$link]], limit = if (is.null(family$limit)) 0 else family$limit, disp = disp, shape = isTRUE(tab$shape), zi = zi, ncat = resp$ncat, bounds = bounds_in(resp, name)),
                 Xdisp = if (disp) unname(rows(od$X)) else matrix(0, 0L, 0L),
                 Xzi = if (zi) unname(rows(oz$X)) else matrix(0, 0L, 0L),
                 beta_prec = prior$beta_prec, beta_pen = rep(if (pen) 1 else 0, ncol(ox$B)), cov_shape = prior$cov_shape,
                 factors = fac, parts = c(disp = 0L, zi = 2L)[parts],
                 terms = lapply(seq_along(terms), function(i) c(if (is_position(terms[[i]])) { e <- terms[[i]]$engine; e$pos <- as.integer(e$pos[perm]); e$pattern <- as.integer(e$pattern); e }, list(type = cov_codes[[if (is_position(terms[[i]])) "position" else terms[[i]]$type]], k = terms[[i]]$k,
                                factor = tpos[[i]][1L] - 1L, col = as.integer(tpos[[i]][2L]), zcol = zpos[i], extra = unname(terms[[i]]$extra)))))
    if (disp && !is.null(k <- attr(Xdisp, "known"))) data$disp_known <- rows(k)
    # the intercept direction is not penalized
    if (pen && "(Intercept)" %in% colnames(X)[ox$keep]) data$beta_pen[match("(Intercept)", colnames(X)[ox$keep])] <- 0
    npar <- vapply(data$terms, function(t) cov_npar_cpp(t$type, t$k, t$extra), 1L)
    if (!is.null(rescor)) data$correlation <- rescor$data
    if (later) data$unsorted <- TRUE
    list(data = data, perm = perm, sorted = sorted, all_used = all_used, ox = ox, od = od, oz = oz, center = center, tpos = tpos, zpos = zpos, npar = npar,
         tstart = cumsum(c(0L, npar))[seq_along(npar)], factors = factors, xnames = colnames(X), rescor = rescor)
}

# Puts the rows in the order of the first factor, which the computations by rows require. build_model() leaves
# this to the first use of the rows, because reordering takes longer than fitting many Gaussian models.
sort_model <- function(M) {
    if (is.null(M$data$unsorted)) return(M)
    M$data$unsorted <- NULL; M$sorted <- FALSE; M$perm <- perm <- order(M$factors[[1L]]$lev)
    for (v in c("y", "size", "wt", "offset", if (!is.null(M$data$disp_known)) "disp_known")) M$data[[v]] <- M$data[[v]][perm]
    for (v in c("X", "Xdisp", "Xzi")) if (nrow(M$data[[v]]) == length(perm)) M$data[[v]] <- M$data[[v]][perm, , drop = FALSE]
    for (f in seq_along(M$data$factors)) { M$data$factors[[f]]$Z <- M$data$factors[[f]]$Z[perm, , drop = FALSE]; M$data$factors[[f]]$lev <- M$data$factors[[f]]$lev[perm] }
    M
}

# ---- starting values ---------------------------------------------------------

# Changes the internal coordinates of the unstructured terms. With b = A b_int and
# Var(b_int) = S = Q D Q', the coordinates Q'b_int have covariance D, so A becomes
# A Q and the columns of the design are multiplied by Q. `rotation` holds one Q (or
# NULL) per term. The model is unchanged: A S A' = (A Q) D (A Q)'.
#
# This matters when S is singular. If the first diagonal element of the Cholesky
# factor is near zero, the likelihood depends on the second row (l21, l22) almost
# only through l21^2 + l22^2, a circular valley that Newton steps follow slowly.
# In the rotated coordinates the first element is the largest standard deviation.
rotate_terms <- function(M, rotation) {
    if (is.null(M$rotation)) M$rotation <- vector("list", length(M$terms))
    for (i in seq_along(rotation)) if (!is.null(rotation[[i]])) {
        Q <- rotation[[i]]; f <- M$tpos[[i]][1L]; cols <- M$zpos[i] + seq_len(ncol(Q))
        M$terms[[i]]$A <- M$terms[[i]]$A %*% Q
        M$data$factors[[f]]$Z[, cols] <- M$data$factors[[f]]$Z[, cols, drop = FALSE] %*% Q
        # the stored rotation is the total one, relative to a newly built model
        M$rotation[[i]] <- if (is.null(M$rotation[[i]])) Q else M$rotation[[i]] %*% Q
    }
    M
}

# Lower Cholesky factor of a positive semidefinite matrix; a pivot that is zero
# to rounding error gives a zero column.
chol_psd <- function(S) {
    k <- ncol(S); L <- matrix(0, k, k); eps <- 1e-14 * max(diag(S), 0)
    for (j in seq_len(k)) {
        v <- S[j:k, j]
        for (l in seq_len(j - 1L)) v <- v - L[j:k, l] * L[j, l]
        if (v[1L] > eps) L[j:k, j] <- v / sqrt(v[1L])
    }
    L
}

# Rotations to the eigenvectors of the current covariance matrices, largest
# variance first, and the parameters at the same point in the new coordinates.
eigen_rotation <- function(M, theta) {
    rotation <- vector("list", length(M$terms))
    for (i in seq_along(M$terms)) {
        t <- M$data$terms[[i]]
        if (t$type != cov_codes[["us"]] || t$k < 2L || M$terms[[i]]$known) next
        it <- M$tstart[i] + seq_len(M$npar[i])
        L <- matrix(0, t$k, t$k); L[lower.tri(L, TRUE)] <- theta[it]
        e <- eigen(tcrossprod(L), symmetric = TRUE)
        D <- diag(sqrt(pmax(e$values, 0)), t$k)
        rotation[[i]] <- e$vectors; theta[it] <- D[lower.tri(D, TRUE)]
    }
    list(rotation = rotation, theta = theta)
}

# The size of the linear predictor that corresponds to a typical response: 1 for the links whose predictor has no
# units, and otherwise the change of the predictor when the mean response changes by its own size, or by the standard
# deviation of the response if it can be negative. Starting values and limits of the search are multiples of it.
unit_of <- function(family, y) {
    if (is_binomial(family$family) || !family$link %in% c("identity", "inverse", "1/mu^2")) return(1)
    y <- y[is.finite(y)]; m <- if (family$family %in% c("gaussian", "t")) stats::sd(y) else mean(abs(y))
    if (!is.finite(m) || m <= 0) return(1)
    switch(family$link, identity = m, inverse = 1 / m, "1/mu^2" = 2 / m^2)
}
# Coefficients of the linear predictor closest to z.
constant_mean <- function(E, z) { X <- E$ox$X; if (is_sparse(X)) weighted_solve_cpp(X, rep(1, length(z)), z) else as.numeric(crossprod(X, z)) / length(z) }
# Coefficients of the generalized linear model without random effects, from its usual starting means (glm_start.h). NULL if no valid
# coefficients are found.
glm_start <- function(X, y, w, offset, family, tol = 1e-7, maxit = 30L) {
    name <- family$family; link <- family$link
    if (name == "Gamma" && any(y <= 0) || name == "poisson" && any(y < 0) || name == "gaussian" && link != "identity" && any(y <= 0)) return(NULL)
    valid <- function(e, m) all(is.finite(e)) && all(is.finite(m)) && isTRUE(family$valideta(e)) && isTRUE(family$validmu(m))
    eta <- family$linkfun(switch(name, poisson = y + 0.1, quasibinomial = (w * y + 0.5) / (w + 1), y))
    # valid values of the linear predictor, if they are limited
    range <- if (link == "identity" && name == "quasibinomial") c(0, 1) else if (name == "poisson" && link %in% c("identity", "sqrt") || name == "Gamma" && link %in% c("identity", "inverse")) c(0, Inf) else c(-Inf, Inf)
    b <- glm_start_cpp(X, as.double(y), as.double(w), as.double(offset), c(gaussian = 0L, quasibinomial = 1L, poisson = 2L, Gamma = 3L)[[name]], link_codes[[link]], range[1L], range[2L], eta, constant_start(X, y, w, offset, family, valid), tol, maxit)
    if (length(b)) b
}
# Coefficients of a constant mean if the design has a constant column, otherwise zero. With offsets, several constants are tried.
constant_start <- function(X, y, w, offset, family, valid) {
    b <- numeric(ncol(X)); j <- Find(function(j) X[1L, j] != 0 && all(X[, j] == X[1L, j]), which(X[1L, ] == X[nrow(X), ])); if (is.null(j)) return(b)
    a <- family$linkfun(sum(w * y) / sum(w)); r <- range(offset); if (!is.finite(a)) return(b)
    for (z in a - unique(c(0, sum(w * offset) / sum(w), mean(r), r))) { e <- z + r; if (valid(e, family$linkinv(e))) { b[j] <- z / X[1L, j]; break } }
    b
}
start_values <- function(resp, offset, E, family, gram = NULL, zeros = FALSE) {
    n <- length(resp$y); limit <- 50000L; name <- family$family; d <- E$data
    if (!is.null(gram)) { # the same formulas as below, from the crossproducts of gram.h
        s <- gram_start_cpp(gram); u2 <- unit_of(family, resp$y)^2; v <- if (ncol(E$od$X)) 0.6 * min(max(s$variance, 1e-10 * u2), 1e10 * u2) else 1
        return(start_theta(E, s$beta, if (ncol(E$od$X)) log(v) * d$Xdisp[1L] else numeric(), score_sds(s$U, s$I, v), n))
    }
    if (n > 2L * limit && !is_sparse(E$ox$X) && family$family != "cumulative") {
        # Large data: use every row of a subset of the levels of the first factor.
        # Starting values affect the number of iterations, not the solution.
        f <- if (length(E$factors)) E$factors[[1L]] else NULL
        use <- if (!is.null(f) && f$m > 200L && is.null(f$member)) f$lev %% ceiling(f$m / max(100, as.numeric(f$m) * limit / n)) == 0L else rep_len(c(TRUE, rep(FALSE, ceiling(n / limit) - 1L)), n)
        # With large groups, a subset of the levels can still have too many rows. Every k-th of them is kept,
        # so that the subset is never subsampled again.
        kept <- sum(use); if (kept > 2L * limit) use[use] <- rep_len(c(TRUE, rep(FALSE, ceiling(kept / limit) - 1L)), kept)
        Xs <- E$ox$X[use, , drop = FALSE]
        if (qr(Xs)$rank == ncol(Xs) && sum(use) > 10L * ncol(Xs)) {
            r <- resp; for (v in c("y", "size", "wt")) r[[v]] <- resp[[v]][use]
            G <- E; G$ox$X <- Xs; G$od$X <- E$od$X[use, , drop = FALSE]; if (!is.null(E$oz)) G$oz$X <- E$oz$X[use, , drop = FALSE]
            G$factors <- lapply(E$factors, function(g) { if (is.null(g$member)) g$lev <- g$lev[use] else g$W <- g$W[use, , drop = FALSE]; g })
            s <- start_values(r, offset[use], G, family, zeros = zeros)
            na <- length(s$aux); if (na) { i <- length(s$prec) - na + seq_len(na); s$prec[i] <- s$prec[i] * sum(use) / n } # curvature grows with the rows
            return(s)
        }
    }
    y <- resp$y; n <- length(y)
    X <- E$ox$X
    p <- ncol(X)
    lin <- family$linkfun
    base <- switch(name, poisson = , nbinom2 = , nbinom1 = , truncated_poisson = , truncated_nbinom2 = , truncated_nbinom1 = , tweedie = "count",
                   binomial = , betabinomial = , beta = , ordbeta = "prob", Gamma = , inverse.gaussian = , lognormal = "positive", cumulative = "ordinal", "real")
    pos <- if (d$family$zi && base != "real" && !zeros) y > 0 else rep(TRUE, n)
    if (sum(pos) < p + 1L) pos <- rep(TRUE, n)
    fam0 <- switch(base,
        count = stats::poisson(if (family$link %in% c("log", "sqrt", "identity")) family$link else "log"),
        prob = stats::quasibinomial(if (family$link == "log") "logit" else family$link),
        positive = stats::Gamma(if (family$link == "1/mu^2") "log" else family$link),
        real = stats::gaussian(family$link), NULL)
    beta <- numeric(p); eta <- offset; cuts <- NULL
    if (base == "ordinal") {
        cp <- cumsum(tabulate(y, resp$ncat))[-resp$ncat] / n
        cuts <- lin(cp)
        cuts <- c(cuts[1L], log(pmax(diff(cuts), 1e-3)))
    } else if (p > 0L) {
        yy <- if (base == "prob") pmin(pmax(y / pmax(resp$size, 1e-300), 0), 1) else y
        ww <- if (base == "prob") resp$size else resp$wt
        keep <- pos & ww > 0
        # a plain GLM; its failure is not a failure of the mixed model
        b <- tryCatch(if (is_sparse(X)) sparse_start(column_storage(X[keep, , drop = FALSE]), yy[keep], ww[keep], offset[keep], fam0)
                      else glm_start(X[keep, , drop = FALSE], yy[keep], ww[keep], offset[keep], fam0), error = function(e) NULL)
        if (is.null(b)) b <- NA
        if (length(b) != p || any(!is.finite(b)) || max(abs(b)) > 50 * unit_of(family, y)) {
            z <- tryCatch(lin(switch(base, count = y + 0.5, prob = (y + 0.5) / (resp$size + 1), positive = y, real = if (family$link == "identity") y else pmax(y, 0.1 * mean(abs(y))))), error = function(e) y)
            z[!is.finite(z)] <- stats::median(z[is.finite(z)])
            b <- if (is_sparse(X)) weighted_solve_cpp(X, rep(1, n), z - offset) else as.numeric(crossprod(X, z - offset)) / n
        }
        if (family$link == "1/mu^2") b <- if (is_sparse(X)) weighted_solve_cpp(X, rep(1, n), 1 / pmax(y, 1e-8)^2) else as.numeric(crossprod(X, 1 / pmax(y, 1e-8)^2)) / n
        if (name == "binomial" && family$link == "log") { l0 <- rep(log(max(1e-4, min(0.5, sum(y) / sum(resp$size)))), n); b <- if (is_sparse(X)) weighted_solve_cpp(X, rep(1, n), l0) else as.numeric(crossprod(X, l0)) / n }
        beta <- b; eta <- offset + as.numeric(X %*% b)
        if (base == "positive" && family$link != "log" && any(eta <= 0)) { # the mean must be positive in every row: start from a constant mean
            b <- constant_mean(E, rep(lin(mean(y)), n) - offset); e <- offset + as.numeric(X %*% b); if (all(e > 0)) { beta <- b; eta <- e }
        }
    }
    mu <- if (base == "ordinal") NULL else family$linkinv(eta)
    # dispersion by moments, on the log scale
    aux <- numeric(); pscale <- 1
    if (name == "ordbeta") pos <- y > 0 & y < 1
    r2 <- if (is.null(mu)) NULL else (y / (if (base == "prob") pmax(resp$size, 1e-300) else 1) - mu)[pos]^2; m <- mu[pos]
    if (d$family$disp) {
        v <- switch(name, gaussian = mean(r2 * resp$wt[pos]), t = 0.5 * mean(r2 * resp$wt[pos]), Gamma = mean(r2 / m^2), inverse.gaussian = mean(r2 / m^3), lognormal = log1p(mean(r2 / m^2)),
                    beta = , ordbeta = max(1, mean(m * (1 - m)) / mean(r2) - 1), betabinomial = 5, tweedie = mean(r2 / m^1.5),
                    nbinom1 = , truncated_nbinom1 = max(0.2, mean(r2 / m) - 1), max(0.5, min(50, sum(m^2) / max(sum(r2 - m), 1e-3 * sum(m^2)))))
        u2 <- if (name %in% c("gaussian", "t") && family$link == "identity") unit_of(family, y)^2 else 1
        v <- min(max(v, 1e-10 * u2), 1e10 * u2); if (!ncol(E$od$X)) v <- 1 # known dispersions
        kn <- attr(E$dp$X, "known"); if (is.null(kn)) kn <- 0
        if (name %in% c("gaussian", "t", "Gamma", "inverse.gaussian", "lognormal", "tweedie")) v <- 0.6 * v
        pscale <- v
        a <- as.numeric(crossprod(E$od$X, rep(log(v), n) - kn)) / n
        aux <- c(aux, a)
    }
    if (d$family$shape) aux <- c(aux, if (name == "t") log(6) else 0)
    bounds <- d$family$bounds; c12 <- c(0, 0)
    if (bounds > 0L) {
        c12 <- mean(eta) + stats::qlogis(c(max(mean(y == 0), 1e-6), 1 - max(mean(y == 1), 1e-6)))
        aux <- c(aux, switch(bounds, c12[1L], c12[2L], c(c12[1L], log(diff(c12)))))
    }
    if (d$family$zi) {
        p0 <- mean(y == 0)
        if (!is_truncated(name) && is_count(name)) p0 <- max(0.05, p0 - mean(exp(-mu)))
        p0 <- min(max(p0, 0.02), 0.98)
        aux <- c(aux, as.numeric(crossprod(E$oz$X, rep(stats::qlogis(p0), n))) / n)
    }
    if (!is.null(cuts)) aux <- cuts
    # standard deviations of the random effects from the spread of level scores:
    # with score U and information I per level, E(U^2) = I + I^2 sigma^2
    sds <- rep(0.5, length(E$factors))
    if (base != "ordinal") {
        ev <- family_eval_cpp(E$data$family, resp$y, resp$size, resp$wt, eta,
                              if (!d$family$disp) rep(0, n) else if (ncol(E$od$X)) rep(log(pscale), n) else log(pscale) + rep_len(kn, n), rep(if (d$family$shape) aux[ncol(E$od$X) + 1L] else c12[1L], n),
                              rep(if (d$family$zi) stats::qlogis(p0) else c12[2L], n), TRUE)
        s <- ev$deriv[, 1L]; w <- pmax(ev$deriv[, 2L], 0); ok <- is.finite(s) & is.finite(w); s[!ok] <- 0; w[!ok] <- 0
        unit <- 1 / sqrt(max(stats::median(w[w > 0]), 1e-12 / unit_of(family, y)^2))
        for (f in seq_along(E$factors)) {
            if (is.null(W <- E$factors[[f]]$W)) { U <- as.numeric(rowsum(s, E$factors[[f]]$lev)); I <- as.numeric(rowsum(w, E$factors[[f]]$lev)) }
            else { U <- as.numeric(Matrix::crossprod(W, s)); I <- as.numeric(Matrix::crossprod(W^2, w)) }
            v <- sum(U^2 - I) / sum(I^2)
            sds[f] <- if (is.finite(v) && v > 0) min(max(sqrt(v), 0.1 * unit), 3 * unit) else 0.2 * unit
        }
        if (base != "real") { un <- unit_of(family, y); sds <- pmin(pmax(sds, 0.1 * un), 2 * un) }
    } else sds[] <- 0.7
    start_theta(E, beta, aux, sds, n)
}
# Standard deviations from the sums over the levels of e z and z^2, by factor, where e are residuals with variance v.
score_sds <- function(U, I, v) vapply(seq_along(U), function(f) {
    u <- U[[f]] / v; i <- I[[f]] / v; unit <- sqrt(v); x <- sum(u^2 - i) / sum(i^2)
    if (is.finite(x) && x > 0) min(max(sqrt(x), 0.1 * unit), 3 * unit) else 0.2 * unit
}, 0)
# Starting values of the parameters of the covariance matrices, and rough inverse curvatures.
start_theta <- function(E, beta, aux, sds, n) {
    d <- E$data
    tsd <- vapply(seq_along(d$terms), function(i) if (term_part(E$terms[[i]]) == "cond") sds[E$tpos[[i]][1L]] else 0.5, 0) # logit and log scales
    theta <- unlist(lapply(seq_along(d$terms), function(i) {
        t <- d$terms[[i]]; sd0 <- tsd[i]; k <- t$k; np <- E$npar[i]
        if (t$type == 0L) { L <- diag(sd0, k); L[lower.tri(L, TRUE)] }
        else if (t$type == cov_codes[["rr"]]) generic_loadings(k, t$extra[1L], sd0)
        else if (t$type %in% c(1L)) rep(sd0, k)
        else if (t$type %in% c(3L, 6L, 7L)) c(rep(log(sd0), k), rep(if (t$type == 3L) 0.3 else 0.2, np - k))
        else c(sd0, rep(if (t$type == cov_codes[["position"]] && t$kernel >= 0L) 0 else 0.2, np - 1L))
    }))
    # rough inverse curvature for the first quasi-Newton step
    prec <- unlist(lapply(seq_along(d$terms), function(i) {
        t <- d$terms[[i]]; sd0 <- tsd[i]; m <- d$factors[[E$tpos[[i]][1L]]]$m; np <- E$npar[i]
        eff <- if (t$type == cov_codes[["position"]]) max(length(E$terms[[i]]$unit_level) / 4, 2) else max(m, 2) * if (t$k > 1 && t$type >= 2L) t$k else 1
        base <- 1 / eff
        if (t$type == cov_codes[["rr"]]) rep(sd0^2 / max(m, 2), np) else if (t$type <= 1L) rep(sd0^2 * base, np) else if (t$type %in% c(3L, 6L, 7L)) rep(base, np) else c(sd0^2 * base, rep(base, np - 1L))
    }))
    list(beta = beta, theta = as.numeric(theta), aux = aux, prec = c(as.numeric(prec), rep(if (length(aux)) 4 / n else 1, length(aux))))
}
