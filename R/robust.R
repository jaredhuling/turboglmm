#' Cluster-robust standard errors
#'
#' The standard errors of a mixed model rely on the assumed variances, correlations, and
#' distribution of the random effects. Cluster-robust standard errors remain valid in
#' large samples when these assumptions are incorrect, provided that the clusters are
#' independent. The function replaces the covariance matrix of the estimates with the
#' sandwich estimator \eqn{V (\sum_j s_j s_j') V}{V (sum_j s_j s_j') V}, where V is the
#' model-based covariance matrix and \eqn{s_j} is the derivative of the log likelihood of
#' cluster j. See Zeileis, Köll, and Graham (2020, Section 3.2) for the construction of this estimator.
#'
#' Robust standard errors do not change the estimates. For nonlinear links, the coefficients
#' are defined conditionally on the random effects, so an incorrect distribution of the
#' random effects also changes the quantities that the coefficients estimate.
#'
#' The covariance matrix is multiplied by m / (m - 1) for m clusters, and tests and confidence
#' intervals use the t distribution with m - 1 degrees of freedom. The standard errors can be
#' too small with fewer than about 30 clusters. In simulations of Poisson models, tests at the
#' 5% level of a covariate that varied within groups rejected a true null hypothesis in 9 to 10%
#' of samples with 8 groups and in 6 to 8% with 16 groups.
#'
#' For Gaussian models fitted by REML, only the covariance matrix of the fixed effects is
#' replaced.
#' @param object A fitted model.
#' @param cluster The clusters, given as a one-sided formula such as `~ school` or as a vector with one
#'   element per observation used in the fit. All observations from a level of a grouping factor
#'   must belong to the same cluster. The default is the grouping factor with the fewest levels.
#' @references Zeileis, A., Köll, S., and Graham, N. (2020). Various versatile variances: an object-oriented implementation of clustered covariances in R. *Journal of Statistical Software*, 95(1), 1-36. \doi{10.18637/jss.v095.i01}
#' @return The fitted model with the new covariance matrix, which is used by [summary()], [confint()], [vcov()],
#'   [anova()] with one model, and methods from other packages.
#' @examples
#' set.seed(2)
#' d <- data.frame(id = factor(rep(1:80, each = 5)), x = rnorm(400))
#' d$y <- rpois(400, exp(0.3 * d$x + rnorm(80)[d$id] * 0.5))
#' fit <- turboglmm(y ~ x + (1 | id), d, poisson)
#' summary(cluster_robust(fit))
#' @export
cluster_robust <- function(object, cluster = NULL) {
    stopifnot(inherits(object, "turboglmm")); no_survey(object, "cluster_robust()")
    no_iterative(object, "cluster_robust()")
    if (anyNA(object$internal$V)) stop("cluster_robust() needs a fit with hessian = TRUE", call. = FALSE)
    if (isTRUE(object$corrected)) stop("cluster_robust() is not available after correct_laplace()", call. = FALSE)
    if (any(object$smooth)) stop("cluster_robust() is not available with smooth terms, which all clusters share", call. = FALSE)
    e <- engine_of(object); M <- e$model; it <- object$internal; n <- object$nobs
    cl <- cluster_ids(object, cluster); f <- cl$f; label <- cl$label; m <- cl$m
    psi <- c(it$beta, it$theta, it$aux); gh <- gauss_hermite(object$nAGQ)
    engine_set_state_cpp(e$ptr, it$u, it$beta)
    s <- engine_scores_cpp(e$ptr, psi, gh$node, log(gh$weight), as.integer(f)[M$perm] - 1L, m)
    engine_set_state_cpp(e$ptr, it$u, it$beta); if (length(M$terms)) engine_state_cpp(e$ptr, it$psi, object$REML)
    p <- length(it$beta); nt <- length(it$theta); V <- it$V
    if (object$REML) { V[-seq_len(p), ] <- 0; V[, -seq_len(p)] <- 0 }
    m <- length(unique(f[used_rows(M$resp)])); if (m < 2L) stop("at least 2 clusters are needed", call. = FALSE) # without clusters whose weights are all zero
    R <- m / (m - 1) * crossprod(s %*% V)
    if (object$REML) R[-seq_len(p), -seq_len(p)] <- it$V[-seq_len(p), -seq_len(p)]
    replace_vcov(object, R, list(cluster = label, m = m))
}
# Uses R as the covariance matrix of the internal parameters. `robust` describes the clusters; tests use robust$m - 1 degrees of freedom.
replace_vcov <- function(object, R, robust) {
    M <- engine_of(object)$model; it <- object$internal; p <- length(it$beta); nt <- length(it$theta)
    nm <- dimnames(object$vcov); object$vcov <- sandwich(it$map, R); dimnames(object$vcov) <- nm
    if (nt && !object$REML) {
        J <- num_jacobian(function(t) natural_theta(M, t), it$theta); J[!is.finite(J)] <- 0; k <- p + seq_len(nt)
        nm <- dimnames(object$vcov_varpar); object$vcov_varpar <- J %*% R[k, k, drop = FALSE] %*% t(J); dimnames(object$vcov_varpar) <- nm
        robust$theta <- R[k, k, drop = FALSE]; robust$cross <- as.matrix(it$map %*% R[, k, drop = FALSE]) # for predict()
    }
    object$robust <- robust; object
}

# Clusters of a fit: a factor, its label, and the number of levels.
cluster_ids <- function(object, cluster, independent = TRUE) {
    M <- (if (is_cox(object)) model_of(object) else engine_of(object))$model; n <- object$nobs
    if (is.null(cluster)) {
        if (!length(M$terms) && !is.null(M$rescor)) { f <- M$rescor$f; label <- M$rescor$name }
        else if (!length(M$terms)) stop("'cluster' is needed for a model without random effects", call. = FALSE)
        else {
        if (independent && any(vapply(M$terms, `[[`, TRUE, "known"))) stop("with a known covariance matrix between levels, levels are not independent; give 'cluster'", call. = FALSE)
        own <- which(!vapply(M$terms, function(t) is_smooth(t) || has_members(t), TRUE)); if (!length(own) && any(vapply(M$terms, has_members, TRUE))) stop("a row can belong to several levels in mm(), so these are not separate groups; 'cluster' must be a variable that does, for example ~ district", call. = FALSE)
        if (!length(own)) stop("a grouping variable is needed for a model whose only random effects are smooth terms, for example ~ id", call. = FALSE)
        i <- own[which.min(vapply(M$terms[own], function(t) nlevels(t$f), 1L))]; f <- M$terms[[i]]$f; label <- M$terms[[i]]$name }
    } else if (inherits(cluster, "formula")) {
        label <- deparse1(cluster[[length(cluster)]]); env <- environment(object$formula); data <- eval(object$call$data, env)
        v <- all.vars(cluster); fr <- object$frame
        f <- if (all(v %in% names(fr))) group_factor(cluster[[length(cluster)]], fr)
             else { g <- group_factor(cluster[[length(cluster)]], as.data.frame(data)); if (!is.null(object$na.action)) g <- g[-object$na.action]; if (length(g) != n) stop("the variable in 'cluster' does not match the data of the fit; pass it as a vector", call. = FALSE); droplevels(g) }
    } else { f <- droplevels(as.factor(cluster)); label <- if (independent) "cluster" else "group" }
    if (length(f) != n) stop(sprintf("'cluster' has %d elements but the fit used %d observations", length(f), n), call. = FALSE)
    if (anyNA(f)) stop("'cluster' has missing values", call. = FALSE)
    m <- nlevels(f); if (m < 2L) stop("at least 2 clusters are needed", call. = FALSE)
    if (independent) for (t in M$terms) {
        if (has_members(t)) { # each level must occur in one cluster only
            T <- methods::as(t$W, "TsparseMatrix"); u <- T@x != 0; l <- T@j[u]; g <- as.integer(f)[T@i[u] + 1L]
            if (any(g != g[match(l, l)])) stop(sprintf("levels of '%s' are in more than one cluster of '%s', so the clusters are not independent", t$name, label), call. = FALSE)
            next
        }
        if (dependent_levels(t)) stop(sprintf("the random effects of '%s' are correlated between its levels, so the clusters are not independent", t$name), call. = FALSE)
        id <- t$f
        first <- match(levels(id), id)
        if (any(f != f[first][as.integer(id)])) {
            if (is.null(cluster)) stop(sprintf("the random effects of '%s' and '%s' are crossed, so the levels of '%s' are not independent. Use 'cluster' only if each level of every grouping factor belongs to a single independent cluster", t$name, label, label), call. = FALSE)
            stop(sprintf("levels of '%s' are in more than one cluster of '%s', so the clusters are not independent", t$name, label), call. = FALSE)
        }
    }
    if (independent && !is.null(M$rescor)) { id <- M$rescor$f; if (any(f != f[match(levels(id), id)][as.integer(id)])) stop("rows with correlated residuals are in more than one cluster, so the clusters are not independent", call. = FALSE) }
    list(f = f, label = label, m = m)
}

# Denominator degrees of freedom for the rows of L (contrasts of the estimable
# fixed effects). Inf gives normal tests.
default_ddf <- function(object) {
    if (!is.null(object$robust)) return("clusters")
    if (!object$control$hessian || (!length(object$Sigma) && !(object$REML && exact_gaussian(object)) && is.null(object$spec$correlation))) return("asymptotic")
    if (exact_gaussian(object)) return("satterthwaite")
    plain <- vapply(model_of(object)$model$terms, function(t) has_df(t), TRUE)
    if (any(plain)) "between-within" else "asymptotic"
}
ddf_choices <- c("auto", "satterthwaite", "kenward-roger", "between-within", "asymptotic")
coef_df <- function(object, L, ddf = "auto") {
    ddf <- match.arg(ddf, c(ddf_choices, "clusters")); if (ddf == "auto") ddf <- default_ddf(object)
    if (ddf == "kenward-roger") { check_kr(object); return(apply(L, 1L, function(l) kr_f(object, matrix(l, 1L))[["df"]])) }
    switch(ddf, clusters = rep(object$robust$m - 1, nrow(L)), satterthwaite = if (length(object$Sigma) || !is.null(object$spec$correlation)) satterthwaite_df(object, L) else rep(if (length(object$aux$disp)) object$nused - length(object$internal$beta) else Inf, nrow(L)), # exact without random effects
           "between-within" = between_within_df(object, L), asymptotic = rep(Inf, nrow(L)))
}

# Terms whose levels are counted for the degrees of freedom.
has_df <- function(t) nlevels(t$f) > 1L && (has_members(t) || !dependent_levels(t)) && !is_smooth(t) && term_part(t) == "cond"

# A coefficient is estimated between the levels of a grouping factor when its
# column is constant within every level, or when the factor has a random slope for it or, in an interaction, for
# the covariate that varies within the levels. Its
# degrees of freedom are the number of levels minus the number of such
# coefficients, the smallest value over the grouping factors; otherwise they are the
# number of observations minus the numbers of levels and of the remaining coefficients.
# For rows with several levels, a column that is constant within levels corresponds to one that is a weighted sum of values of the levels, x = W c.
between_within_df <- function(object, L) {
    M <- model_of(object)$model; ok <- !is.na(object$coefficients); use <- used_rows(M$resp); X <- M$fx$X[use, names(object$coefficients)[ok], drop = FALSE]
    n <- nrow(X); p <- ncol(X); sparse <- is_sparse(X); if (!sparse) scale <- pmax(apply(abs(X), 2L, max), 1e-300)
    terms <- Filter(has_df, M$terms); if (!length(terms)) return(rep(Inf, nrow(L))); keys <- vapply(terms, function(t) if (has_members(t)) t$fname else t$name, "")
    between <- vapply(unique(keys), function(k) {
        if (has_members(t <- terms[[match(k, keys)]])) return(in_membership(X, t$W[use, , drop = FALSE], do.call(cbind, lapply(terms[keys == k], function(t) t$Z[use, , drop = FALSE]))))
        id <- as.integer(droplevels(terms[[match(k, keys)]]$f[use])); first <- match(seq_len(max(id)), id)
        slopes <- do.call(cbind, lapply(terms[keys == k], function(t) t$Z[use, , drop = FALSE]))
        if (sparse) { # from sums of squares: within the levels, and after regression on the design of the random slopes
            G <- Matrix::sparseMatrix(i = id, j = seq_len(n), x = 1, dims = c(max(id), n)); total <- Matrix::colSums(X^2); q <- qr(slopes); Q <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]
            return(total - Matrix::colSums((G %*% X)^2 / tabulate(id)) < 1e-10 * total | total - colSums(as.matrix(Matrix::crossprod(Q, X))^2) < 1e-10 * total)
        }
        apply(abs(X - X[first, , drop = FALSE][id, , drop = FALSE]), 2L, max) < 1e-10 * scale |
            colSums(abs(X - slopes %*% qr.coef(qr(slopes), X))^2, na.rm = TRUE) < 1e-16 * n * scale^2 |
            between_levels(X, slopes, id) # also interactions of a covariate that has a random slope with a covariate of the levels
    }, logical(p))
    between <- matrix(between, p); m <- vapply(unique(keys), function(k) { t <- terms[[match(k, keys)]]; if (has_members(t)) min(n, sum(Matrix::colSums(t$W[use, , drop = FALSE] != 0) > 0)) else nlevels(droplevels(t$f[use])) }, 1L)
    inner <- rowSums(between) == 0
    # In a Cox model, the baseline hazards of the strata take the place of the intercept if the strata do not vary within the groups. Coefficients that are estimated within the groups have normal tests, because neither the number
    # of rows, which can be divided without a change of the likelihood, nor the number of events is a sample size for them.
    base <- if (!is_cox(object)) 0L else { s <- cox_strata(object$spec$strata, object$frame, environment(object$formula))[use]; g <- droplevels(terms[[1L]]$f[use]); if (all(rowSums(table(g, s) > 0) == 1L)) nlevels(droplevels(s)) else 1L }
    # With one row for each level, as in counts for whole groups or a random intercept for each observation, a factor does not reduce the rows
    # that remain for the coefficients, and all of them are constant within its levels.
    # If few groups have several rows, a covariate that varies within them is also estimated from the differences between groups: its degrees
    # of freedom are at least the number of groups minus the number of coefficients.
    single <- m == n; rest <- n - sum(m[!single]); outer <- rowSums(between[, !single, drop = FALSE]) > 0
    d <- ifelse(outer, Inf, if (base) Inf else max(1, rest - sum(!outer), min(m) - p))
    for (f in which(!single)) d <- ifelse(between[, f], pmin(d, max(1, m[f] - base - sum(between[, f]))), d)
    if (base && any(single)) d <- pmin(d, max(1, n - base - p))
    apply(abs(L) > 1e-12, 1L, function(use) if (any(use)) min(d[use]) else Inf)
}

# Which columns of X are linear combinations of the columns of W and, with random slopes, of their products with the covariates? Uses the residual sums of
# squares x'x - x'S(S'S + d I)^{-1}S'x with a small constant d, because S'S can be singular.
in_membership <- function(X, W, slopes) {
    varying <- which(apply(slopes, 2L, function(z) diff(range(z)) > 0)); S <- do.call(cbind, c(list(W), lapply(varying, function(j) W * slopes[, j])))
    A <- Matrix::forceSymmetric(Matrix::crossprod(S)); C <- Matrix::Cholesky(A, LDL = FALSE, Imult = 1e-9 * mean(Matrix::diag(A))); p <- ncol(X); out <- logical(p)
    for (j in split(seq_len(p), (seq_len(p) - 1L) %/% 50L)) {
        x <- X[, j, drop = FALSE]; b <- as.matrix(Matrix::crossprod(S, x)); total <- Matrix::colSums(x^2)
        out[j] <- total - colSums(b * as.matrix(Matrix::solve(C, b, system = "A"))) < 1e-7 * total
    }
    out
}
