#' Mixed models for survey data
#'
#' Fits a generalized linear mixed model to data from a survey in which clusters, such as schools or
#' households, and units within clusters were sampled with unequal probabilities. The design is described by
#' [survey::svydesign()], as for [survey::svyglm()]. The estimates maximize a weighted log likelihood, and the
#' standard errors account for the strata and primary sampling units of the design.
#'
#' For cluster j with weight \eqn{a_j} and units with weights \eqn{b_{ij}} within the cluster, the weighted log likelihood is
#' \deqn{\sum_j a_j \log \int \exp\Bigl\{\sum_i b^*_{ij} \log f(y_{ij} \mid u_j)\Bigr\} \phi(u_j)\, du_j,}{sum_j a_j log int exp{sum_i b*_ij log f(y_ij | u_j)} phi(u_j) du_j,}
#' where \eqn{b^*_{ij}} are the rescaled weights. The weights of the clusters and those of the units enter in different places, so the design should contain both.
#' Weights of observations in [turboglmm()] have a different meaning and are not a substitute.
#'
#' @section Weights in the design:
#' With one weight for each stage, as in `svydesign(ids = ~ school + student, weights = ~ w1 + w2, data = d)`, `w1` is the inverse of the probability
#' that the school was selected, and `w2` is the inverse of the probability that the student was selected given that the school was. Many
#' public data sets contain the product of these weights instead, which should not be used as `w2`.
#'
#' With a single weight per observation, the ratios of the weights within a cluster are known, whereas the weight of the cluster is not. The mean of the weights
#' in the cluster is then used in its place. This is appropriate if the fraction of units sampled from a cluster is unrelated to its random effects.
#'
#' Each level of every grouping factor in the model must lie in one primary sampling unit. Finite population corrections are not
#' used, because the parameters describe the model from which the population arose. Designs with replicate weights and
#' designs changed by `calibrate()`, `postStratify()`, or `rake()` are not supported.
#'
#' @section Scale of the weights within clusters:
#' Multiplying the weights of a cluster by a constant changes the estimated variances of the random effects and, for nonlinear links, the coefficients.
#' \describe{
#'   \item{`"effective"`}{The weights in each cluster add up to the effective sample size, \eqn{(\sum_i b_{ij})^2 / \sum_i b_{ij}^2}{(sum b)^2 / sum b^2}. For a Gaussian model with a random
#'     intercept and selection within clusters that is unrelated to the response, the estimating equations of the variances are then unbiased for clusters of any size.}
#'   \item{`"size"`}{The weights add up to the number of sampled units. The variance of the random effects is overestimated when clusters are small.}
#'   \item{`"by_slope"`}{The scale `"effective"`, applied separately to the units with the same values of the random-slope variables, which must be categorical. Use this scale
#'     when the sampling probabilities depend on such a variable, for example when a minority group was oversampled and its
#'     effect varies between clusters. When selection is related to the response, the variance of the slope can be overestimated.}
#'   \item{`"none"`}{The weights are used as they are. The variance of the random effects can be strongly overestimated.}
#' }
#' [compare_scaling()] fits the model with each of them. If the results agree, the choice is not important.
#'
#' @section Limitations:
#' When the selection of units within clusters is related to the response, given the covariates, the estimates are consistent only as the clusters become large. A warning is given if the data
#' show such a relationship and the clusters are small. The summary contains the estimates without weights for comparison.
#'
#' If the number of units sampled from a cluster is related to its random slope, no scale of the weights removes the resulting error.
#'
#' With several grouping factors, which must be nested, `svyglmm()` uses the Laplace approximation. The approximation can be inaccurate for binary responses with few observations per group.
#'
#' The weighted likelihood is not the likelihood of the sample. Likelihood ratio tests, AIC, and the parametric bootstrap are therefore not available.
#' The vignette `vignette("survey-weights")` explains the method and its assumptions.
#' @param formula A formula with random effects, as in [turboglmm()].
#' @param design A design from [survey::svydesign()], which also contains the data. Use `subset(design, ...)` for a part of the population.
#' @param family,ziformula,dispformula,contrasts,control As in [turboglmm()]. Random effects are available only in `formula`.
#' @param scaling The scale of the weights within clusters; see below.
#' @param nAGQ Number of quadrature points. `"auto"` increases the number until the estimates no longer change.
#' @return An object of class `svyglmm`, which inherits from `turboglmm`. Its methods for tests, confidence intervals, and predictions use the design-based covariance matrix, with
#'   `survey::degf(design)` degrees of freedom. In [average_effects()], the averages are taken over the population that the sampling weights represent.
#' @references
#' Pfeffermann, D., Skinner, C. J., Holmes, D. J., Goldstein, H., and Rasbash, J. (1998). Weighting for unequal selection probabilities in multilevel models.
#'   *Journal of the Royal Statistical Society: Series B*, 60(1), 23-40. \doi{10.1111/1467-9868.00106}
#'
#' Asparouhov, T. (2006). General multi-level modeling with sampling weights. *Communications in Statistics - Theory and Methods*, 35(3), 439-460. \doi{10.1080/03610920500476598}
#'
#' Rabe-Hesketh, S., and Skrondal, A. (2006). Multilevel modelling of complex survey data. *Journal of the Royal Statistical Society: Series A*, 169(4), 805-827. \doi{10.1111/j.1467-985X.2006.00426.x}
#' @examples
#' if (requireNamespace("survey", quietly = TRUE)) {
#'     # 60 schools in 6 strata; w1 and w2 are the weights of schools and of students
#'     set.seed(5)
#'     d <- data.frame(school = rep(1:60, each = 12), region = rep(1:6, each = 120))
#'     d$w1 <- rep(runif(60, 5, 30), each = 12)
#'     d$w2 <- runif(720, 2, 8)
#'     d$x <- rnorm(720)
#'     d$y <- rbinom(720, 1, plogis(-0.5 + 0.6 * d$x + rnorm(60, 0, 0.7)[d$school]))
#'     design <- survey::svydesign(ids = ~ school + 1, strata = ~ region,
#'                                 weights = ~ w1 + w2, data = d)
#'     fit <- svyglmm(y ~ x + (1 | school), design, binomial)
#'     summary(fit)
#'     average_effects(fit, "x")
#' }
#' @export
svyglmm <- function(formula, design, family = stats::gaussian(), scaling = c("effective", "size", "by_slope", "none"),
                    ziformula = NULL, dispformula = ~ 1, nAGQ = "auto", contrasts = NULL, control = turboglmm_control()) {
    cl <- match.call(); scaling <- match.arg(scaling); family <- resolve_family(family, parent.frame())
    design <- check_design(design); control$separation <- "warn"
    # The model without weights is also the starting point of the weighted fit.
    setup <- control; setup$setup_only <- TRUE
    s <- turboglmm(formula, data = design$variables, family = family, ziformula = ziformula, dispformula = dispformula, contrasts = contrasts, REML = FALSE, control = setup)
    check_survey_model(s$M)
    if (!is.null(gone <- attr(s$frame, "na.action"))) design <- design[-gone, ]
    spec <- s$spec; g <- nested_factors(s$M, design); w <- design_weights(design, g)
    spec$survey <- scale_weights(w, g, scaling, s$M)
    plain <- fit_model(s$M, s$spec, s$frame, s$call, formula, FALSE, "auto", NULL, control)
    M <- build_model(spec, plain$frame)
    if (!is.null(plain$internal$rotation)) M <- rotate_terms(M, plain$internal$rotation)
    out <- fit_survey(M, spec, plain, cl, formula, nAGQ, control)
    out$survey <- list(design = design, scaling = scaling, single = w$single, groups = g$names, weight = 1 / design$prob, within = w$b,
                       plain = list(coefficients = plain$coefficients, aux = plain$aux, Sigma = plain$Sigma, varpar = plain$varpar, sigma = sigma.turboglmm(plain)))
    class(out) <- c("svyglmm", "turboglmm")
    out <- design_vcov(out)
    out$survey$checks <- survey_checks(out, plain, w, g)
    for (m in out$survey$checks$warnings) warning(m, call. = FALSE)
    out
}

check_design <- function(design) {
    if (!requireNamespace("survey", quietly = TRUE)) stop("svyglmm() needs the package survey", call. = FALSE)
    if (inherits(design, "svyrep.design")) stop("designs with replicate weights are not supported; use the design from svydesign() with strata and sampling units", call. = FALSE)
    if (inherits(design, c("twophase", "twophase2"))) stop("two-phase designs are not supported", call. = FALSE)
    if (!inherits(design, "survey.design2")) stop("'design' must be a design from survey::svydesign()", call. = FALSE)
    if (!is.null(design$postStrata)) stop("designs changed by calibrate(), postStratify(), or rake() are not supported, because the changes cannot be divided between the stages of the design. Weights that were already adjusted can be given to svydesign()", call. = FALSE)
    use <- is.finite(design$prob); if (!all(use)) design <- design[which(use), ]
    if (!length(design$prob)) stop("no observation has a positive weight", call. = FALSE)
    design
}

check_survey_model <- function(M) {
    no <- function(...) stop(..., " in svyglmm()", call. = FALSE)
    if (any(vapply(M$terms, is_smooth, TRUE))) no("smooth terms are not available")
    if (!length(M$terms)) stop("the formula has no random effects; use survey::svyglm()", call. = FALSE)
    if (any(vapply(M$terms, term_part, "") != "cond")) no("random effects in 'ziformula' or 'dispformula' are not available")
    if (any(vapply(M$terms, has_members, TRUE))) no("mm() is not available")
    if (any(vapply(M$terms, function(t) dependent_levels(t) || is_position(t) || is_reduced(t), TRUE))) no("rr() and processes in time or space are not available")
}

# The grouping factors from the innermost to the outermost, as integer codes, and the sampling units of the first stage.
nested_factors <- function(M, design) {
    keys <- vapply(M$terms, `[[`, "", "fname"); use <- !duplicated(keys)
    f <- lapply(M$terms[use], `[[`, "f"); nm <- vapply(M$terms[use], `[[`, "", "name")
    o <- order(-vapply(f, nlevels, 1L)); f <- f[o]; nm <- nm[o]; code <- lapply(f, as.integer)
    for (i in seq_along(code)[-1L]) if (!same_within(code[[i]], code[[i - 1L]]))
        stop(sprintf("the grouping factors '%s' and '%s' are not nested; svyglmm() needs nested grouping factors, because the population weight of a combination of crossed levels is not defined by the design", nm[i - 1L], nm[i]), call. = FALSE)
    psu <- as.integer(factor(design$cluster[[1L]]))
    if (!same_within(psu, code[[length(code)]]))
        stop(sprintf("some levels of '%s' contain observations from more than one primary sampling unit ('%s'), so they are not independent under the design. The primary sampling units must be the levels of '%s' or groups of them", nm[length(nm)], names(design$cluster)[1L], nm[length(nm)]), call. = FALSE)
    list(code = code, names = nm, m = vapply(f, nlevels, 1L), psu = psu)
}
# Is x constant within the groups g?
same_within <- function(x, g) { y <- x[match(g, g)]; all(abs(x - y) <= 1e-7 * abs(y)) }

# The weights of the levels of each grouping factor, given the level that contains them, and
# those of the observations given the innermost level.
design_weights <- function(design, g) {
    W <- 1 / unname(as.matrix(design$allprob)); rownames(W) <- NULL; ids <- lapply(design$cluster, function(x) as.integer(factor(x))); S <- ncol(W); F <- length(g$code); n <- nrow(W)
    first <- lapply(g$code, function(x) match(seq_len(max(x)), x))
    if (S == 1L) { # only the ratios within groups are known
        level <- vector("list", F); mean_in <- W[, 1L]
        for (l in seq_len(F)) { # the mean over the units, observations or groups, in each group
            unit <- if (l == 1L) g$code[[1L]] else g$code[[l]][first[[l - 1L]]]
            level[[l]] <- mean_in <- as.numeric(rowsum(mean_in, unit)) / tabulate(unit)
        }
        return(list(b = W[, 1L], level = level, single = TRUE))
    }
    if (S < length(ids) || S > length(ids) + 1L) stop(sprintf("the design has %d sampling stages and %d weights per observation; give one weight for each stage, or one overall weight", length(ids), S), call. = FALSE)
    if (S > length(ids)) ids[[S]] <- seq_len(n)
    # The last stage that selected the levels of each factor. Later stages selected units within them. If only one unit
    # was sampled in each level, the data do not show which of two stages a factor belongs to, and the name decides.
    depth <- vapply(seq_len(F), function(l) {
        at <- which(vapply(ids, same_within, TRUE, g = g$code[[l]])); same <- at[vapply(ids[at], function(x) same_within(g$code[[l]], x), TRUE)]
        if (!is.na(k <- match(g$names[l], names(design$cluster))) && k %in% at) return(k)
        if (length(same) > 1L) stop(sprintf("the levels of '%s' correspond to the sampling units of several stages of the design (%s). Use the same variable in the design and in the formula", g$names[l], paste0("'", names(design$cluster)[same], "'", collapse = ", ")), call. = FALSE)
        if (length(at)) max(at) else 0L
    }, 1L)
    b <- rep(1, n); level <- lapply(g$m, function(m) rep(1, m))
    for (s in seq_len(S)) {
        if (!same_within(W[, s], ids[[s]])) stop(sprintf("the weights of stage %d of the design differ within its sampling units. Weights must be listed from the first stage to the last, and each is the inverse of the probability of selection given the previous stages", s), call. = FALSE)
        l <- which(depth >= s)
        if (length(l)) { l <- max(l); level[[l]] <- level[[l]] * W[first[[l]], s] } else b <- b * W[, s]
    }
    list(b = b, level = level, single = FALSE)
}

scale_weights <- function(w, g, scaling, M) {
    if (scaling == "none" && w$single) stop("scaling = \"none\" needs a weight for each stage of the design, because an overall weight also contains the weight of the cluster", call. = FALSE)
    adjust <- function(x, group) { s <- as.numeric(rowsum(x, group)); x * switch(scaling, none = 1, size = (tabulate(group) / s)[group], (s / as.numeric(rowsum(x^2, group)))[group]) }
    F <- length(g$code); inner <- g$code[[1L]]
    if (scaling == "by_slope") {
        if (F > 1L) stop("scaling = \"by_slope\" is available for models with one grouping factor", call. = FALSE)
        Z <- do.call(cbind, lapply(M$terms, `[[`, "Z")); pattern <- as.integer(factor(do.call(paste, as.data.frame(signif(Z, 10L)))))
        if (max(pattern) < 2L) stop("scaling = \"by_slope\" needs a random slope", call. = FALSE)
        if (max(pattern) > 20L) stop("scaling = \"by_slope\" needs random slopes of categorical variables", call. = FALSE)
        inner <- as.integer(factor(paste(inner, pattern)))
    }
    b <- adjust(w$b, inner); level <- w$level
    for (l in seq_len(F - 1L)) level[[l]] <- adjust(level[[l]], g$code[[l + 1L]][match(seq_len(g$m[l]), g$code[[l]])])
    level[[F]] <- level[[F]] / mean(level[[F]]) # its scale does not change the estimates
    list(b = b, level = level)
}

# Adds the weights to the data of the engine (see `cw` and `omega` in engine.h).
add_survey_weights <- function(E, w) {
    code <- lapply(E$factors, `[[`, "lev"); F <- length(code)
    if (F == 1L) { E$data$wt <- as.numeric(w$b)[E$perm]; E$data$cw <- as.numeric(w$level[[1L]]); return(E) }
    total <- w$level
    for (l in rev(seq_len(F - 1L))) total[[l]] <- total[[l]] * total[[l + 1L]][code[[l + 1L]][match(seq_along(total[[l]]), code[[l]])]]
    E$data$wt <- as.numeric(w$b * total[[1L]][code[[1L]]])[E$perm]
    E$data$omega <- unlist(lapply(seq_len(F), function(l) rep(total[[l]], each = E$factors[[l]]$K)))
    E
}

fit_survey <- function(M, spec, plain, call, formula, nAGQ, control) {
    prev <- if (is.null(control$threads)) NULL else set_threads_cpp(cap_threads(control$threads)); if (!is.null(prev)) on.exit(set_threads_cpp(prev), add = TRUE)
    M <- sort_model(M); M$data$solver <- 1L; ptr <- engine_new_cpp(M$data); it <- plain$internal
    p <- length(it$beta); nt <- length(it$theta); one <- length(M$factors) == 1L; K <- M$factors[[1L]]$K; exact <- exact_gaussian(plain)
    auto <- identical(nAGQ, "auto"); if (!auto && !valid_points(nAGQ)) stop("'nAGQ' must be a positive whole number or \"auto\"", call. = FALSE)
    if (!auto && nAGQ > 1 && (!one || K > 3L)) stop("nAGQ > 1 needs one grouping factor with at most 3 random coefficients per level", call. = FALSE)
    points <- if (!one || K > 3L || exact) 1L else if (auto) 4L else as.integer(nAGQ)
    H0 <- it$hessian; ok <- length(H0) && all(is.finite(H0)) && all(diag(H0) > 0)
    if (!ok) H0 <- diag(c(rep(plain$nobs / 4, p), rep(M$factors[[1L]]$m / 2, nt), rep(plain$nobs / 4, length(it$aux))), length(it$psi))
    fit <- function(psi, H, k) {
        r <- if (one) { gh <- gauss_hermite(k); engine_agq_fit_cpp(ptr, psi, H, gh$node, log(gh$weight), control$maxit, control$tol, control$verbose, TRUE) }
             else engine_fit_cpp(ptr, psi[-seq_len(p)], psi[seq_len(p)], 1 / diag(H)[p + seq_len(length(psi) - p)], FALSE, TRUE, control$maxit, control$tol, control$verbose, TRUE, 15L)
        if (isTRUE(r$ok) && all(is.finite(r$psi))) r else list(ok = FALSE, value = Inf)
    }
    M$unit <- unit_of(plain$spec$family, M$resp$y); moderate <- c(it$beta, moderate_theta(M, 0.5), it$aux) # a variance of zero is a stationary point, so the fit cannot start there
    starts <- if (any(plain$singular) || !ok) list(moderate, it$psi) else list(it$psi, moderate); tries <- 0L; r <- list(ok = FALSE, value = Inf)
    for (x in starts) { tries <- tries + 1L; r2 <- fit(x, H0, points); if (r2$value < r$value) r <- r2; if (isTRUE(r$converged)) break }
    if (!isTRUE(r$ok)) stop("the weighted likelihood could not be maximized", call. = FALSE)
    change <- NULL
    if (auto && points > 1L) for (k in seq(7L, c(31L, 31L, 10L)[K], by = 3L)) {
        s <- agq_shift(ptr, r$psi, r$hessian, k); change <- max(abs(s$shift)); if (is.finite(change) && change < 0.05 && !s$saddle) break
        r2 <- fit(r$psi, r$hessian, k); if (!isTRUE(r2$ok)) break
        r <- r2; points <- k
    }
    out <- make_fit(M, spec, plain$frame, call, formula, FALSE, points, r, ptr, control, tries); out$fit$agq_change <- change
    if (!out$fit$converged) warning("the fit did not meet the convergence criterion; see check_fit() for the likely cause", call. = FALSE)
    out
}

# Sandwich estimator with the scores added up in the primary sampling units.
design_vcov <- function(object) {
    e <- engine_of(object); M <- e$model; it <- object$internal; design <- object$survey$design
    psu <- as.integer(factor(design$cluster[[1L]])); m <- max(psu); first <- match(seq_len(m), psu); gh <- gauss_hermite(object$nAGQ)
    s <- engine_scores_cpp(e$ptr, c(it$beta, it$theta, it$aux), gh$node, log(gh$weight), psu[M$perm] - 1L, m); engine_set_state_cpp(e$ptr, it$u, it$beta)
    V <- it$V; flat <- is.na(diag(V)); V[flat, ] <- 0; V[, flat] <- 0
    B <- survey::svyrecvar(s, design$cluster[first, 1L, drop = FALSE], design$strata[first, 1L, drop = FALSE],
                           list(popsize = NULL, sampsize = as.matrix(design$fpc$sampsize)[first, 1L, drop = FALSE]), one.stage = TRUE)
    df <- survey::degf(design); if (df < 1) stop("the design has no degrees of freedom: it has as many strata as primary sampling units", call. = FALSE)
    replace_vcov(object, V %*% B %*% V, list(cluster = names(design$cluster)[1L], m = df + 1))
}

# Working weight of each observation for its linear predictor, and the derivative of its log density, both without survey weights.
working_residuals <- function(fit) {
    r <- residuals.turboglmm(fit, "response"); q <- residuals.turboglmm(fit, "pearson"); if (length(r) > fit$nobs) { r <- r[-fit$na.action]; q <- q[-fit$na.action] } # with na.exclude
    d <- fit$family$mu.eta(fit$linear.predictors); s <- ifelse(r == 0, 1, q / r) * d # derivative of the mean divided by the standard deviation
    list(info = as.numeric(s^2), score = as.numeric(q * s))
}

# Predicted error of the covariance matrix of the random effects that is caused by the weights within
# clusters. The estimated effects of a cluster have the covariance matrix Sigma + G^{-1} K G^{-1}, and the model assumes Sigma + G^{-1},
# with G = Z'BVZ and K = Z'B^2VZ for weights B and working weights V.
predicted_excess <- function(Z, id, b, a, v, Sigma) {
    q <- ncol(Z); A <- matrix(0, q * q, q * q); r <- numeric(q * q)
    for (j in split(seq_along(id), id)) {
        z <- Z[j, , drop = FALSE]; G <- crossprod(z, b[j] * v[j] * z); if (!all(is.finite(G)) || rcond(G) < 1e-8) next
        Gi <- solve(G); O <- solve(Sigma + Gi); X <- a[id[j[1L]]] * kronecker(O, O); A <- A + X
        r <- r + X %*% as.vector(Gi %*% crossprod(z, b[j]^2 * v[j] * z) %*% Gi - Gi)
    }
    if (rcond(A) < 1e-12) matrix(NA_real_, q, q) else matrix(solve(A, r), q)
}

group_mean <- function(x, g) (as.numeric(rowsum(x, g)) / tabulate(g))[g]
survey_checks <- function(object, plain, w, g) {
    out <- list(warnings = character()); id <- g$code[[1L]]; size <- length(id) / g$m[1L]; name <- g$names[1L]
    if (object$family$family %in% c("cumulative", "ordbeta") || same_within(w$b, id)) return(out)
    say <- function(...) out$warnings <<- c(out$warnings, paste0(...))
    # Are the weights within clusters related to the response? The sum over clusters of the weighted minus the unweighted score of the intercept.
    r <- working_residuals(plain); b <- w$b / group_mean(w$b, id)
    s <- as.numeric(rowsum((b - 1) * r$score, g$psu)); out$z <- sum(s) / sqrt(sum(s^2)); out$size <- size
    if (is.finite(out$z) && abs(out$z) > 3 && size < 50)
        say(sprintf("the weights within '%s' are related to the response (z = %.1f), and its levels have %.0f observations on average. The weighted estimates can then be biased, most of all the intercept and the variances of the random effects. summary() shows the estimates without weights; see 'Limitations' in ?svyglmm", name, out$z, size))
    M <- engine_of(object)$model; i <- which(vapply(M$terms, function(t) identical(as.integer(t$f), id), TRUE)); Z <- do.call(cbind, lapply(M$terms[i], `[[`, "Z")); k <- ncol(Z)
    if (length(g$code) == 1L && is.null(object$aux$zi)) {
        S <- matrix(0, k, k); at <- 0L; for (x in object$Sigma[i]) { j <- at + seq_len(nrow(x)); S[j, j] <- x; at <- at + nrow(x) }
        E <- tryCatch(predicted_excess(Z, id, object$spec$survey$b, object$spec$survey$level[[1L]], working_residuals(object)$info, S), error = function(e) matrix(NA_real_, k, k))
        now <- sqrt(diag(S)); without <- sqrt(pmax(diag(S) - diag(E), 0)); nm <- unlist(lapply(M$terms[i], `[[`, "names"))
        out$sd <- cbind(estimate = now, corrected = without); rownames(out$sd) <- nm
        off <- which(is.finite(without) & abs(now - without) > 0.1 * pmax(now, 1e-8) & abs(diag(E)) > 1e-3 * max(diag(S)))
        # The prediction is imprecise for small clusters. With the scale "effective" the error is systematic only if the weights are related to the slope variables.
        related <- function(x) { x <- x - group_mean(x, id); t <- as.numeric(rowsum((b - 1) * x, g$psu)); isTRUE(abs(sum(t)) > 3 * sqrt(sum(t^2))) }
        slope <- which(!apply(Z, 2L, same_within, g = id)); systematic <- any(vapply(slope, function(j) related(Z[, j]) || related(Z[, j]^2), TRUE))
        if (length(off) && (systematic || object$survey$scaling %in% c("size", "none"))) say(sprintf("with scaling = \"%s\", the weights are predicted to change the estimated standard deviation of %s in '%s' by more than 10%%. ", object$survey$scaling, paste(nm[off], collapse = " and "), name),
                             if (systematic && object$survey$scaling != "by_slope") paste0("This occurs when the sampling probabilities depend on a variable with a random slope. ", if (abs(out$z) > 3) "scaling = \"by_slope\" is not appropriate here, because the weights are also related to the response; see compare_scaling()" else "For a categorical variable, scaling = \"by_slope\" removes most of this error; see compare_scaling()")
                             else "See compare_scaling() for the results with other scales")
    }
    out
}

#' Estimates of a survey model with different scales of the weights
#'
#' Fits a model again with each scale of the weights within clusters that [svyglmm()] offers, and without weights.
#' @param object A model from [svyglmm()].
#' @param scaling The scales to compare. The default is all that are available for the model.
#' @return A data frame with one row for each coefficient, standard deviation, and correlation, and one column for each scale. The attribute `std.error` holds a
#'   data frame of the same form with the standard errors of the coefficients.
#' @export
compare_scaling <- function(object, scaling = NULL) {
    if (!inherits(object, "svyglmm")) stop("compare_scaling() needs a model from svyglmm()", call. = FALSE)
    all <- c("effective", "size", "by_slope", "none"); pick <- if (is.null(scaling)) all else match.arg(scaling, all, several.ok = TRUE)
    design <- object$survey$design; plain <- object$survey$plain
    values <- function(f) c(f$coefficients, natural_scale(f$varpar), if (!is.na(s <- f$sigma)) c(sigma = s))
    env <- new.env(parent = environment(object$formula)); env$design <- design
    est <- list(); se <- list()
    for (k in pick) {
        f <- if (k == object$survey$scaling) object else {
            cl <- object$call; cl[[1L]] <- quote(turboglmm::svyglmm); cl$formula <- object$formula; cl$design <- quote(design); cl$scaling <- k; cl$family <- object$family; cl$control <- object$control
            tryCatch(suppressWarnings(eval(cl, env)), error = function(e) if (is.null(scaling)) NULL else stop(e)) }
        if (is.null(f)) next
        est[[k]] <- values(list(coefficients = f$coefficients, varpar = f$varpar, sigma = if (has_sigma(f)) sigma.turboglmm(f) else NA)); se[[k]] <- sqrt(diag(vcov.turboglmm(f)))
    }
    plain$sigma <- if (has_sigma(object)) plain$sigma else NA; est[["unweighted"]] <- values(plain)
    structure(as.data.frame(est, check.names = FALSE), std.error = as.data.frame(se), used = object$survey$scaling, class = c("turboglmm_scaling", "data.frame"))
}
has_sigma <- function(f) length(f$aux$disp) == 1L && f$family$family %in% c("gaussian", "t", "Gamma", "inverse.gaussian", "lognormal")
natural_scale <- function(x) { r <- startsWith(names(x), "cor("); x[r] <- tanh(x[r]); x[!r] <- exp(x[!r]); x }
#' @export
print.turboglmm_scaling <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
    cat("Estimates by scale of the weights within clusters (the fit used \"", attr(x, "used"), "\")\n\n", sep = "")
    d <- as.data.frame(x); class(d) <- "data.frame"; print(d, digits = digits, ...); invisible(x)
}

# Stops for methods that need a likelihood.
no_survey <- function(object, what) if (inherits(object, "svyglmm")) stop(what, " is not available for svyglmm(), which maximizes a weighted likelihood", call. = FALSE)

print_design <- function(x) {
    s <- x$survey; d <- s$design; n <- length(unique(d$cluster[[1L]])); h <- length(unique(d$strata[[1L]]))
    cat("Design: ", n, " primary sampling units (", names(d$cluster)[1L], ")", if (h > 1L) sprintf(" in %d strata", h), "\n", sep = "")
    cat("Weights within ", s$groups[1L], ": scaled to ", switch(s$scaling, effective = "the effective sample size", size = "the number of observations", by_slope = "the effective sample size for each value of the slope variables", none = "nothing (used as given)"), "\n", sep = "")
}
print_survey_notes <- function(x) {
    s <- x$survey; cat(sprintf("\nStandard errors use the design, with %d degrees of freedom.\n", x$robust$m - 1))
    if (s$single) cat(strwrap(sprintf("The design has one weight per observation. The mean weight in each level of '%s' was used as the weight of that level, which assumes that the fraction sampled from it is unrelated to its random effects.", s$groups[1L]), 90L), sep = "\n")
    if (length(s$checks$warnings)) cat("\n", paste(strwrap(paste0("Note: ", s$checks$warnings, "."), 90L), collapse = "\n"), "\n", sep = "")
}
#' @export
logLik.svyglmm <- function(object, ...) no_survey(object, "logLik()")
#' @export
deviance.svyglmm <- function(object, ...) no_survey(object, "deviance()")
#' @export
weights.svyglmm <- function(object, ...) object$survey$weight
# Estimates with and without weights, side by side.
print_unweighted <- function(x, digits) {
    a <- c(x$coefficients, natural_scale(x$varpar)); p <- x$survey$plain; b <- c(p$coefficients, natural_scale(p$varpar))
    if (has_sigma(x)) { a <- c(a, sigma = sigma.turboglmm(x)); b <- c(b, sigma = p$sigma) }
    cat("\nEstimates with and without the sampling weights:\n"); print(cbind(weighted = a, unweighted = b[names(a)]), digits = digits)
}
