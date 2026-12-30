# Average effects from a mixed model corrected with balancing weights. The derivation, the
# proofs, and simulations are in the note weighted_effects.pdf. With target weights h (average) and
# balancing weights w, the mean under treatment a is the augmented inverse probability weighted estimator
#   sum(h m_a) / sum(h) + sum(1(A = a) w (Y - m_a)) / sum(1(A = a) w),
# where m_a is the mean that the model implies, averaged over the random effects.
weighted_table <- function(object, variable, values, compare, by, weights, method, target, over, se, cluster, cores, level, cluster_means = TRUE) {
    if (isTRUE(object$spec$prior$soft)) stop("balancing weights are not available for a fit with the penalty for separation", call. = FALSE)
    if (object$family$family == "cumulative") stop("balancing weights are not available for ordinal models", call. = FALSE)
    no_survey(object, "'balancing_weights'"); no_iterative(object, "'balancing_weights'"); object <- refit_ml(object); R <- engine_of(object)$model$resp
    if (any(R$size != 1) || any(R$wt != 1)) stop("balancing weights need one row per subject and a model without 'weights'", call. = FALSE)
    data <- model_data(object); full <- original_data(object); if (is.null(full)) full <- data; n <- nrow(data); if (!variable %in% names(data)) stop("'variable' must be the name of one variable in the data", call. = FALSE)
    x <- data[[variable]]; if (is.null(values)) values <- if (is.factor(x)) levels(droplevels(x)) else sort(unique(x))
    if (length(values) < 2L || (is.numeric(x) && length(values) > 10L)) stop("balancing weights need a treatment with a few distinct values; '", variable, "' has ", length(values), call. = FALSE)
    if (any(!as.character(values) %in% as.character(x))) stop("each of 'values' must occur in the data when balancing weights are used", call. = FALSE)
    cl <- cluster_ids(object, cluster); id <- as.integer(cl$f); m <- cl$m; g <- if (is.null(by)) factor(rep("all", n)) else droplevels(as.factor(full[[by]]))
    if (length(g) != n || anyNA(g)) stop("'by' must be the name of a variable in the data without missing values", call. = FALSE)
    if (inherits(weights, "formula")) { full[[".cluster"]] <- id; made <- weights_from_formula(weights, variable, values, target, method, over); weights <- made$rule; described <- made$text(full) } else described <- NULL
    rule <- if (is.function(weights)) weights; w <- read_weights(if (is.null(rule)) weights else rule(full), object, x, values, target)
    if (over == "clusters") { k <- tabulate(id, m)[id]; share <- function(v) v / k } else share <- identity
    if (!isTRUE(cluster_means) && !isFALSE(cluster_means)) stop("'cluster_means' must be TRUE or FALSE", call. = FALSE)
    added <- if (cluster_means) add_cluster_means(object, x, id, m)
    if (!is.null(added$object)) { object <- added$object; data[[".cluster_means"]] <- object$frame[[".cluster_means"]] }
    if (isTRUE(added$failed)) warning("the cluster means of the treatment and the covariates could not be added to the model, so the estimate assumes that clusters do not differ in unmeasured characteristics that affect both treatment and outcome", call. = FALSE)
    link <- switch(compare, ratio = log, oddsratio = stats::qlogis, identity); y <- R$y; G <- nlevels(g); A <- length(values)
    set <- function(d, v) { d[[variable]] <- if (is.factor(x)) factor(rep(as.character(v), nrow(d)), levels(x)) else rep(v, nrow(d)); d }
    # means by subgroup (rows) and value (columns): from the model, and the correction
    means <- function(fit, d, y, w, g, share) {
        mk <- lapply(values, function(v) { f <- mean_function(fit, set(d, v), TRUE); f$mean(f$par) }); a <- as.character(d[[variable]]); o <- share(w$target); r <- share(w$weights)
        one <- function(f) matrix(unlist(lapply(seq_len(A), function(k) vapply(levels(g), function(l) f(k, g == l), 0))), G)
        list(model = one(function(k, s) sum(o[s] * mk[[k]][s]) / sum(o[s])), correction = one(function(k, s) { u <- s & a == as.character(values[k]); sum(r[u] * (y[u] - mk[[k]][u])) / sum(r[u]) }), mk = mk) }
    e <- means(object, data, y, w, g, share); mu <- e$model + e$correction
    if (any(!is.finite(mu))) stop("a subgroup has no observations, or no weight, at one of the values of '", variable, "'", call. = FALSE)
    if (compare %in% c("ratio", "oddsratio") && any(mu <= 0 | (compare == "oddsratio" & mu >= 1))) stop("a corrected mean is outside the range for which this comparison exists; use compare = \"difference\"", call. = FALSE)
    target_of <- function(mu) if (compare == "none") as.numeric(mu) else as.numeric(link(mu[, -1L, drop = FALSE]) - link(mu[, 1L]))
    est <- target_of(mu); if (se == "auto") se <- if (m < 100L) "jackknife" else "robust"
    if (se == "jackknife") {
        ctl <- object$control; ctl$hessian <- FALSE; ctl$separation <- "warn"; ctl$restarts <- 0L
        leave <- function(j) tryCatch(suppressMessages(suppressWarnings({ keep <- id != j; fr <- droplevels(object$frame[keep, , drop = FALSE]); fk <- fit_model(build_model(object$spec, fr), object$spec, fr, object$call, object$formula, FALSE, object$nAGQ, object, ctl); dk <- data[keep, , drop = FALSE]
            wk <- if (is.null(rule)) lapply(w, `[`, keep) else read_weights(rule(full[keep, , drop = FALSE]), NULL, x[keep], values, if (is.null(target)) NULL else target[keep]); sk <- if (over == "clusters") { q <- k[keep]; function(v) v / q } else identity
            q <- means(fk, dk, y[keep], wk, g[keep], sk); target_of(q$model + q$correction) })), error = function(e) rep(NA_real_, length(est)))
        J <- matrix(unlist(if (cores > 1L && .Platform$OS.type != "windows") parallel::mclapply(seq_len(m), leave, mc.cores = cores) else lapply(seq_len(m), leave)), length(est))
        ok <- colSums(!is.finite(J)) == 0L; if (mean(ok) < 0.9) stop("the jackknife failed for ", sum(!ok), " of ", m, " clusters; use se = \"robust\"", call. = FALSE)
        if (any(!ok)) warning("the jackknife failed for ", sum(!ok), " of ", m, " clusters, which were left out of the standard error", call. = FALSE)
        J <- J[, ok, drop = FALSE]; q <- ncol(J); s <- sqrt((q - 1) / q * rowSums((J - rowMeans(J))^2))
    } else {
        phi <- cluster_influence(object, cl); IF <- array(0, c(m, G, A)); o <- share(w$target); r <- share(w$weights); a <- as.character(x)
        for (k in seq_len(A)) { f <- mean_function(object, set(data, values[k]), TRUE); D <- num_jacobian(f$mean, f$par); mk <- e$mk[[k]]
            for (l in seq_len(G)) { h <- o * (g == levels(g)[l]); h <- h / sum(h); u <- r * (g == levels(g)[l] & a == as.character(values[k])); u <- u / sum(u)
                IF[, l, k] <- rowsum(h * (mk - e$model[l, k]) + u * (y - mk - e$correction[l, k]), id)[, 1L] + as.numeric(phi %*% (colSums(h * D) - colSums(u * D))) } }
        dl <- switch(compare, ratio = 1 / mu, oddsratio = 1 / (mu * (1 - mu)), 1 + 0 * mu); IF <- sweep(IF, c(2L, 3L), dl, "*")
        I <- if (compare == "none") matrix(IF, m) else do.call(cbind, lapply(seq_len(A)[-1L], function(k) matrix(IF[, , k] - IF[, , 1L], m))); s <- sqrt(m / (m - 1) * colSums(I^2))
    }
    back <- if (compare %in% c("ratio", "oddsratio")) exp else identity; q <- stats::qt((1 + level) / 2, m - 1); lab <- format(values, trim = TRUE); out <- data.frame(row.names = seq_along(est))
    out[[if (compare == "none") variable else "contrast"]] <- rep(if (compare == "none") lab else paste(lab[-1L], switch(compare, difference = "-", "/"), lab[1L]), each = G)
    if (!is.null(by)) out[[by]] <- rep(levels(g), length(est) / G)
    ci <- if (compare == "none") mean_limits(object$family$family, est, s, q) else list(back(est - q * s), back(est + q * s))
    out$estimate <- back(est); out$std.error <- s; out$conf.low <- ci[[1L]]; out$conf.high <- ci[[2L]]
    if (compare != "none") { out$statistic <- est / s; out$df <- m - 1; out$p.value <- 2 * stats::pt(-abs(est / s), m - 1) }
    out$model.only <- back(target_of(e$model))
    ess <- vapply(values, function(v) { u <- w$weights[as.character(x) == as.character(v)]; sum(u)^2 / sum(u^2) }, 0); obs <- vapply(values, function(v) sum(as.character(x) == as.character(v)), 0)
    ecl <- vapply(values, function(v) { u <- rowsum(share(w$weights) * (as.character(x) == as.character(v)), id)[, 1L]; sum(u)^2 / sum(u^2) }, 0)
    structure(out, compare = compare, marginal = TRUE, level = level, slope = FALSE, variable = variable, weighted = list(se = se, again = !is.null(rule), clusters = m, label = cl$label, over = over, effective = data.frame(value = lab, observations = obs, effective = ess, effective.clusters = ecl), estimand = w$estimand, balancing = w$weights, source = described, means = added$names, reduced = isTRUE(added$reduced)),
              class = c("turboglmm_average", "data.frame"))
}

#' @rdname average_effects
#' @export
weights.turboglmm_average <- function(object, ...) attr(object, "weighted")$balancing

# If treatment varies within clusters, unmeasured characteristics of the clusters can affect both treatment and outcome. The mixed
# model regards the random effects as unrelated to the covariates. Its fixed effects are extended by the cluster means of the
# treatment and of the other columns of the design matrix, which represent that relation (see the note). The first set of means
# that can be estimated is used: all, or those of the treatment. The result is NULL if there is nothing to add.
add_cluster_means <- function(object, x, id, m) {
    M <- engine_of(object)$model; n <- length(id); size <- tabulate(id, m)
    between <- function(X) { X <- as.matrix(X); (rowsum(X, id) / size)[id, , drop = FALSE] }
    treat <- if (is.numeric(x) || is.logical(x)) cbind(as.numeric(x)) else { v <- droplevels(as.factor(x)); outer(as.integer(v), seq_len(nlevels(v))[-1L], `==`) + 0 }
    if (all(abs(treat - between(treat)) < 1e-8)) return(NULL) # whole clusters are treated
    X <- dense_x(M$fx$X)[, M$ox$keep, drop = FALSE]; Z <- cbind(between(treat), between(X)); vars <- c(rep(TRUE, ncol(treat)), rep(FALSE, ncol(X))); unit <- function(A) sweep(A, 2L, pmax(sqrt(colMeans(A^2)), 1e-300), "/")
    base <- cbind(1, X); q <- qr(unit(base)); base <- base[, q$pivot[seq_len(q$rank)], drop = FALSE]
    q <- qr(unit(cbind(base, Z)), tol = 1e-6); new <- sort(q$pivot[seq_len(q$rank)]); new <- new[new > ncol(base)] - ncol(base) # means that the model does not already contain
    if (!length(new)) return(NULL)
    whole <- sum(colSums(abs(base - between(base))) < 1e-8 * colSums(abs(base))) # columns that are constant within clusters
    label <- c(rep("treatment", ncol(treat)), colnames(X)); ctl <- object$control; ctl$separation <- "penalize"
    try_means <- function(k) {
        if (length(k) + whole > m - 2L) return(NULL) # as many coefficients between clusters as there are clusters
        sp <- object$spec; env <- environment(sp$fixed); sp$fixed <- stats::update.formula(sp$fixed, . ~ . + .cluster_means); environment(sp$fixed) <- env
        fr <- object$frame; fr[[".cluster_means"]] <- unname(Z[, k, drop = FALSE])
        f <- tryCatch(suppressMessages(suppressWarnings(fit_model(build_model(sp, fr), sp, fr, object$call, object$formula, FALSE, object$nAGQ, NULL, ctl))), error = function(e) NULL)
        if (is.null(f) || isTRUE(f$spec$prior$soft) && !isTRUE(sp$prior$soft) || !isTRUE(f$fit$converged) || anyNA(f$internal$V)) NULL else f
    }
    f <- try_means(new); if (!is.null(f)) return(list(object = f, names = unique(label[new])))
    k <- new[vars[new]]; f <- if (length(k) < length(new)) try_means(k)
    if (is.null(f)) list(failed = TRUE) else list(object = f, names = "treatment", reduced = TRUE)
}

# Balancing weights and the weights that define the population, from a numeric vector or an object
# of WeightIt, for the rows used in the fit.
read_weights <- function(w, object, x, values, target) {
    n <- length(x); estimand <- NULL
    rows <- function(v, what) { v <- as.numeric(v); drop <- if (!is.null(object)) object$na.action; if (length(v) != n && length(drop) && length(v) == n + length(drop)) v <- v[-drop]
        if (length(v) != n) stop(sprintf("%s has %d values, but the fit used %d rows", what, length(v), n), call. = FALSE); if (anyNA(v) || any(v < 0) || any(is.infinite(v))) stop(what, " must be finite and nonnegative", call. = FALSE); v }
    if (inherits(w, "weightit")) {
        treat <- if (is.null(w$treat)) x else as.vector(w$treat); drop <- if (!is.null(object)) object$na.action; if (length(treat) == n + length(drop) && length(drop)) treat <- treat[-drop]
        if (length(treat) == n) { k <- table(as.character(treat), as.character(x)) > 0; if (any(rowSums(k) != 1L) || any(colSums(k) != 1L)) stop("the treatment in the weightit object differs from 'variable' in the data of the fit", call. = FALSE) }
        s <- if (is.null(w$s.weights)) rep(1, n) else rows(w$s.weights, "the sampling weights of the weightit object") # weightit() does not include them in its weights
        estimand <- w$estimand; a <- as.character(x); focal <- if (is.null(w$focal)) as.character(values[length(values)]) else as.character(w$focal)
        if (is.null(target)) target <- switch(estimand, ATE = rep(1, n), ATT = , ATC = as.numeric(a == focal), ATO = if (!is.null(w$ps)) { p <- rows(w$ps, "the propensity score"); p * (1 - p) }, NULL)
        if (is.null(target)) stop("for the estimand ", estimand, ", 'average_weights' must define the population", call. = FALSE)
        if (estimand == "ATC" && is.null(w$focal)) target <- as.numeric(a == as.character(values[1L]))
        target <- rows(target, "'average_weights'") * s; w <- rows(w$weights, "'balancing_weights'") * s
    }
    if (!is.numeric(w)) stop("'balancing_weights' must be a formula with the covariates, a numeric vector, a function of the data, or a weightit object", call. = FALSE)
    w <- rows(w, "'balancing_weights'"); target <- if (is.null(target)) rep(1, n) else rows(target, "'average_weights'"); if (sum(target) <= 0) stop("'average_weights' are all zero", call. = FALSE)
    list(weights = w, target = target, estimand = estimand)
}

# Inverse probability weights from a formula for the covariates of the treatment. `rule` computes them from the data, whose column .cluster identifies the
# clusters. If whole clusters are treated, the logistic regression has one row for each cluster, with the cluster means of the columns of the design matrix.
# Energy balancing weights balance the covariates of the population over which the effect is averaged: a cluster counts according to its number of
# subjects, or all clusters count equally with over = "clusters".
weights_from_formula <- function(formula, variable, values, target, method = "logistic", over = "observations") {
    if (length(values) != 2L) stop("a formula for 'balancing_weights' needs a treatment with two values; for ", length(values), " values, a weightit object can be used", call. = FALSE)
    if (!is.null(target)) stop("a formula for 'balancing_weights' defines weights for the average effect in all subjects and cannot be combined with 'average_weights'; for another population, a weightit object can be used, for example with estimand = \"ATT\"", call. = FALSE)
    if (length(formula) == 3L) { if (!identical(all.vars(formula[[2L]]), variable)) stop("the left side of the formula for 'balancing_weights' must be the treatment, '", variable, "'", call. = FALSE); formula <- formula[-2L] }
    if (variable %in% all.vars(formula)) stop("the formula for 'balancing_weights' must contain the covariates and not the treatment", call. = FALSE)
    shown <- deparse1(formula[[2L]]); whole <- function(a, id) all(a == a[match(id, id)])
    rule <- function(d) {
        a <- as.numeric(as.character(d[[variable]]) == as.character(values[2L])); id <- match(d$.cluster, unique(d$.cluster)); fr <- stats::model.frame(formula, d, na.action = stats::na.pass)
        all_levels <- if (method == "energy") Filter(function(v) (is.factor(v) || is.character(v)) && length(unique(v)) > 2L, fr) # one column for each level, so that distances do not depend on the reference level
        X <- stats::model.matrix(formula, fr, contrasts.arg = if (length(all_levels)) lapply(all_levels, function(v) stats::contrasts(as.factor(v), contrasts = FALSE)))
        if (anyNA(X)) stop("the covariates in the formula for 'balancing_weights' have missing values in rows that were used in the fit", call. = FALSE)
        all_units <- whole(a, id); y <- a; size <- tabulate(id); if (all_units) { X <- rowsum(X, id) / size; y <- a[match(seq_len(nrow(X)), id)] }
        if (method == "energy") { w <- energy_weights(X, y, if (all_units && over == "observations") size else if (!all_units && over == "clusters") 1 / size[id] else rep(1, length(y))); return(if (all_units) w[id] else w) }
        g <- suppressWarnings(stats::glm.fit(X, y, family = stats::binomial())); p <- g$fitted.values
        if (!g$converged || any(p < 1e-6 | p > 1 - 1e-6)) stop("the covariates in the formula for 'balancing_weights' predict the treatment of some ", if (all_units) "clusters" else "subjects", " almost perfectly, so the treatment groups cannot be compared with inverse probability weights", call. = FALSE)
        w <- ifelse(y == 1, 1 / p, 1 / (1 - p)); if (all_units) w[id] else w
    }
    list(rule = rule, text = function(d) sprintf(if (method == "logistic") "Inverse probability weights: logistic regression of %s on %s%s" else "Energy balancing weights for %s and the covariates %s%s", variable, shown, if (whole(as.character(d[[variable]]), d$.cluster)) ", with one row for each cluster" else ""))
}

# Energy balancing weights for two treatment groups (Huling and Mak, 2024) and a population in which unit i has the share s_i. With a_i = w_i s_i, scaled to a
# sum of one in each group, they minimize the energy distances between each group and the population and between the two groups. These depend on the distances d
# only through the kernel k(x, y) = |x| + |y| - |x - y|, because the terms |x| + |y| cancel for sums of one. The kernel is positive semidefinite, and -d is
# not, so that the quadratic problem is convex and the solver converges. The small multiple of the squared weights makes the solution unique.
energy_weights <- function(X, treated, s, lambda = 1e-4) {
    if (!requireNamespace("osqp", quietly = TRUE)) stop("balancing_method = \"energy\" needs the package osqp", call. = FALSE)
    n <- length(treated); if (n > 5000L) stop("energy balancing needs the distances between all ", n, " units and is limited to 5000; weights from other packages can be supplied instead", call. = FALSE)
    p <- s / sum(s); X <- sweep(X, 2L, colSums(X * p)); v <- sqrt(colSums(X^2 * p)); keep <- v > 1e-10; if (!any(keep)) stop("the formula for 'balancing_weights' contains no covariates that vary", call. = FALSE)
    Z <- unname(sweep(X[, keep, drop = FALSE], 2L, v[keep], "/")); r <- sqrt(rowSums(Z^2)); K <- outer(r, r, "+") - as.matrix(stats::dist(Z)); one <- treated == 1
    share <- s / ifelse(one, sum(s[one]), sum(s[!one])); P <- K * outer(one, one, function(a, b) ifelse(a == b, 2, -1)) * outer(share, share); diag(P) <- diag(P) + lambda * share^2 / 2
    out <- osqp::solve_osqp(2 * P, -2 * drop(K %*% p) * share, rbind(diag(n), share * one, share * !one), c(rep(0, n), 1, 1), c(rep(Inf, n), 1, 1), osqp::osqpSettings(verbose = FALSE, max_iter = 50000L, eps_abs = 1e-8, eps_rel = 1e-8))
    if (!out$info$status_val %in% 1:2) stop("the energy balancing weights could not be computed (", out$info$status, ")", call. = FALSE)
    pmax(out$x, 0)
}

# Influence of each cluster (rows) on the reported parameters and theta, in the order of
# marginal_function()$par.
cluster_influence <- function(object, cl) {
    e <- engine_of(object); it <- object$internal; gh <- gauss_hermite(object$nAGQ); engine_set_state_cpp(e$ptr, it$u, it$beta)
    s <- engine_scores_cpp(e$ptr, c(it$beta, it$theta, it$aux), gh$node, log(gh$weight), as.integer(cl$f)[e$model$perm] - 1L, cl$m); reset_engine(object)
    p <- length(it$beta); nt <- length(it$theta); s %*% it$V %*% t(rbind(as.matrix(it$map), diag(ncol(it$V))[p + seq_len(nt), , drop = FALSE]))
}
