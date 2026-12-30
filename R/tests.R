#' Tests of terms and contrasts
#'
#' Tests a hypothesis about the fixed effects by one of five methods. The hypothesis is either that all coefficients of
#' one or more terms of the formula are zero, or that linear combinations of the coefficients
#' equal given values.
#'
#' The methods differ in what they assume and in the computation they require.
#' \describe{
#'   \item{`"wald"`}{Compares the estimate with its standard error without refitting the model. With `ddf` other than
#'     `"asymptotic"`, the reference distribution is F or t, which accounts for a small number of groups. After
#'     [cluster_robust()], the robust covariance matrix is used.}
#'   \item{`"lr"`}{Compares the likelihood with that of a fit under the hypothesis. Unlike the Wald test, it does not
#'     depend on the scale on which the coefficients are expressed, and it remains well defined under separation. The statistic divided by the number of
#'     coefficients is compared with an F distribution whose denominator degrees of freedom are those of the Wald test, and with a chi-squared
#'     distribution for `ddf = "asymptotic"`.}
#'   \item{`"score"`}{Uses the derivative of the log likelihood at the fit under the hypothesis.}
#'   \item{`"flip"`}{Compares the score with the values obtained by changing the signs of the contributions of whole clusters
#'     at random. The sign-flip test allows misspecified variances and correlations but requires that the clusters are independent and that
#'     the mean is correct. The method is that of Hemerik, Goeman, and Finos (2020)
#'     with the standardization of De Santis et al. (2025), which we apply to the contributions of clusters to the
#'     marginal likelihood of the mixed model.}
#'   \item{`"bootstrap"`}{Compares the likelihood ratio statistic with its values in data simulated from the fit
#'     under the hypothesis. The bootstrap assumes a correctly specified model but does not require many
#'     groups. Each simulated data set requires two fits.}
#' }
#' The choice matters most when there are few groups or when the model may be wrong. We simulated binary and Poisson responses with 8 to 40 groups of 10 observations
#' and tested effects that were zero at the 5% level. When the model was correct, Wald, score, and likelihood ratio tests rejected in at most 8, 7, and 6% of samples. With `ddf = "asymptotic"`,
#' likelihood ratio tests rejected in up to 11%. Rates well below 5% occurred when few groups were treated or had events.
#' Sign-flip tests rejected in 4 to 6%, except when only 2 of 8 groups were treated, in which case they rejected in fewer than 1% and thus had little power. When the
#' Poisson model omitted a random slope and overdispersion, tests of a covariate that varied within groups rejected in 64 to 73% of samples with Wald tests, in 8 to 15% with
#' cluster-robust standard errors, and in 4 to 7% with sign flips. The function [check_fit()] reports signs of such a problem, and [check_tests()] estimates
#' the rejection rate for the design of a given data set.
#'
#' With `m` clusters the smallest possible p-value of the `"flip"` test is \eqn{2^{1-m}}{2^(1-m)}, so at least 6 clusters are needed for a
#' p-value below 0.05.
#' @param object A model fitted by [turboglmm()].
#' @param terms Names of terms of the formula, which are tested jointly. The default is all terms.
#' @param contrast A numeric vector or matrix that specifies linear combinations of the coefficients, with one row per combination.
#'   With names (or column names), coefficients that are not mentioned have weight zero.
#' @param null Hypothesized value of each coefficient or combination.
#' @param method The type of test; see Details.
#' @param joint If `FALSE`, a separate test is computed for each term or for each row of `contrast`.
#' @param ddf Degrees of freedom for the Wald and likelihood ratio tests, as in [summary.turboglmm()].
#' @param cluster For `"flip"`, the clusters, as in [cluster_robust()].
#' @param nsim Number of sign changes or simulated data sets. If there are few clusters, all sign changes are used.
#' @param cores Number of processes for the bootstrap (forking; not on Windows).
#' @param seed Random seed for `"flip"` and `"bootstrap"`. The state of the random number generator is restored afterward.
#' @return A data frame of class `turboglmm_test` with one row per test: the statistic, its degrees of freedom, and the
#'   p-value. For `"wald"` tests of a single combination it also contains the estimate and its standard error.
#' @references De Santis, R., Goeman, J. J., Hemerik, J., Davenport, S., and Finos, L. (2025). Inference in generalized linear models with robustness to
#'   misspecified variances. *Journal of the American Statistical Association*, 120(552), 2762-2771. \doi{10.1080/01621459.2025.2491775}
#'
#'   Hemerik, J., Goeman, J. J., and Finos, L. (2020). Robust testing in generalized linear models by sign flipping score
#'   contributions. *Journal of the Royal Statistical Society: Series B*, 82(3), 841-864. \doi{10.1111/rssb.12369}
#' @seealso [average_effects()] for the size of an effect on the scale of the response, [test_random()] for random effects.
#' @examples
#' set.seed(1)
#' d <- data.frame(id = factor(rep(1:24, each = 6)), x = rnorm(144), g = rep(c("a", "b", "c"), 48))
#' d$y <- rpois(144, exp(0.5 + 0.3 * d$x + rnorm(24, sd = 0.5)[d$id]))
#' fit <- turboglmm(y ~ x + g + (1 | id), d, poisson)
#' test_effects(fit, "g")
#' test_effects(fit, contrast = c(gc = 1, gb = -1), method = "lr")
#' test_effects(fit, joint = FALSE, method = "flip")
#' @export
test_effects <- function(object, terms = NULL, contrast = NULL, null = 0, method = c("wald", "lr", "score", "flip", "bootstrap"), joint = TRUE,
                         ddf = "auto", cluster = NULL, nsim = 999L, cores = 1L, seed = 1L) {
    stopifnot(inherits(object, "turboglmm")); method <- match.arg(method); ddf <- match.arg(ddf, ddf_choices)
    if (isTRUE(object$corrected) && method != "wald") stop("after correct_laplace() only method = \"wald\" is available", call. = FALSE)
    h <- hypotheses_of(object, terms, contrast, null, joint)
    nu <- if (method == "lr") { if (ddf == "kenward-roger") stop("ddf = \"kenward-roger\" is available only for Wald tests", call. = FALSE); vapply(h, function(k) denominator_df(object, k, ddf), 0) }
    if (method != "wald") { no_survey(object, sprintf("method = \"%s\"", method)); object <- refit_ml(object) }
    if (method == "flip") { no_iterative(object, "method = \"flip\""); cl <- cluster_ids(object, cluster) }
    out <- lapply(seq_along(h), function(i) { k <- h[[i]]; switch(method, wald = wald_test(object, k, ddf, all(vapply(h, function(z) nrow(z$L) == 1L, TRUE))), lr = lr_test(object, k, nu[i]), score = score_test(object, k),
        flip = with_seed(seed, flip_test(object, k, cl, nsim)), bootstrap = with_seed(seed, boot_test(object, k, nsim, cores))) })
    tab <- do.call(rbind, out); rownames(tab) <- make.unique(names(h))
    structure(tab, method = switch(method, wald = paste0("Wald test", if (!is.null(object$survey)) " with design-based standard errors" else if (!is.null(object$robust)) " with cluster-robust standard errors"), lr = "Likelihood ratio test", score = "Score test",
                                   flip = sprintf("Sign-flip score test, %d clusters (%s)", cl$m, cl$label), bootstrap = sprintf("Likelihood ratio test with parametric bootstrap, %d samples", nsim)),
              hypotheses = lapply(h, `[[`, "text"), class = c("turboglmm_test", "data.frame"))
}
#' @export
print.turboglmm_test <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
    cat(attr(x, "method"), "\n\n", sep = "")
    d <- as.data.frame(x); class(d) <- "data.frame"; p <- d$p.value; d$p.value <- NULL
    d[] <- lapply(d, function(v) if (is.numeric(v)) format(signif(v, digits), digits = digits) else v); d$p.value <- format.pval(p, digits = 3L, eps = 1e-16)
    print(d, right = TRUE); h <- unlist(attr(x, "hypotheses")); cat("\nHypothes", if (length(h) > 1L) "es" else "is", ":\n", paste0(" ", h, "\n"), sep = ""); invisible(x)
}

# List of hypotheses L b = null, with L over the estimable coefficients.
hypotheses_of <- function(object, terms, contrast, null, joint) {
    b <- object$coefficients; ok <- !is.na(b); nm <- names(b)[ok]; p <- length(nm)
    if (!p) stop("the model has no fixed effects", call. = FALSE)
    row_text <- function(l, v) { k <- which(abs(l) > 1e-12); w <- l[k]; paste0(paste0(ifelse(w < 0, " - ", " + "), ifelse(abs(w) == 1, "", paste0(format(abs(w), trim = TRUE), " * ")), nm[k], collapse = ""), " = ", format(v)) }
    clean <- function(s) sub("^ \\+ ", "", sub("^ - ", "-", s))
    if (!is.null(contrast)) {
        if (!is.null(terms)) stop("give 'terms' or 'contrast', not both", call. = FALSE)
        C <- if (is.matrix(contrast)) contrast else matrix(contrast, 1L, dimnames = list(NULL, names(contrast)))
        if (is.null(colnames(C))) { if (ncol(C) != p) stop(sprintf("'contrast' needs names or one value for each of the %d coefficients", p), call. = FALSE); L <- C }
        else { bad <- setdiff(colnames(C), nm); if (length(bad)) stop("no such coefficient: ", paste(bad, collapse = ", "), "; the names are ", paste(nm, collapse = ", "), call. = FALSE); L <- matrix(0, nrow(C), p); L[, match(colnames(C), nm)] <- C }
        null <- rep_len(null, nrow(L)); lab <- if (is.null(rownames(C))) if (nrow(L) == 1L) "contrast" else paste("contrast", seq_len(nrow(L))) else rownames(C)
        if (qr(L)$rank < nrow(L)) stop("the rows of 'contrast' are linearly dependent", call. = FALSE)
        one <- function(i) list(L = L[i, , drop = FALSE], null = null[i], text = paste(vapply(i, function(k) clean(row_text(L[k, ], null[k])), ""), collapse = ", "))
        return(if (joint || nrow(L) == 1L) stats::setNames(list(one(seq_len(nrow(L)))), if (nrow(L) == 1L) lab else "contrasts") else stats::setNames(lapply(seq_len(nrow(L)), one), lab))
    }
    M <- model_of(object)$model; lab <- attr(M$fx$terms, "term.labels"); asg <- attr(M$fx$X, "assign")[match(nm, colnames(M$fx$X))]
    if (is.null(terms)) terms <- lab[seq_along(lab) %in% asg]
    if (!length(terms)) stop("the model has no terms to test", call. = FALSE)
    k <- match(gsub(" ", "", terms), gsub(" ", "", lab)); if (anyNA(k)) stop("no such term: ", paste(terms[is.na(k)], collapse = ", "), "; the terms are ", paste(lab, collapse = ", "), call. = FALSE)
    of_terms <- function(k) { i <- which(asg %in% k); if (!length(i)) stop("a term has no estimable coefficients", call. = FALSE); list(L = diag(p)[i, , drop = FALSE], null = rep_len(null, length(i)), text = paste0(paste(nm[i], collapse = ", "), " = ", paste(unique(format(null)), collapse = ", "))) }
    if (joint) stats::setNames(list(of_terms(k)), paste(lab[k], collapse = ", ")) else stats::setNames(lapply(k, of_terms), lab[k])
}

wald_test <- function(object, h, ddf, single) { # t statistics if every hypothesis is about one combination
    b <- object$coefficients; b <- b[!is.na(b)]; V <- vcov_ddf(object, ddf); q <- nrow(h$L); d <- as.numeric(h$L %*% b) - h$null; Vh <- sandwich(compact(h$L), V)
    W <- wald_statistic(Vh, d); kr <- if (ddf == "kenward-roger") kr_f(object, h$L); nu <- if (ddf == "asymptotic") Inf else if (is.null(kr)) f_df(object, h$L, Vh, ddf) else { W <- W * kr[["scale"]]; kr[["df"]] }
    p <- if (is.finite(nu)) stats::pf(W / q, q, nu, lower.tail = FALSE) else stats::pchisq(W, q, lower.tail = FALSE)
    if (single) data.frame(estimate = d + h$null, std.error = sqrt(Vh[1L]), statistic = d / sqrt(Vh[1L]), df = nu, p.value = p)
    else data.frame(statistic = if (is.finite(nu)) W / q else W, df1 = q, df2 = nu, p.value = p)
}
# Denominator degrees of freedom of a joint test, from those of independent contrasts, by
# matching the mean of the F distribution.
f_df <- function(object, L, Vh, ddf = "auto") {
    if (!is.null(object$robust) && ddf == "auto") return(object$robust$m - 1)
    if (nrow(L) > 60L) { # the eigendecomposition takes long; the Cholesky decomposition also yields independent contrasts
        d <- if (ddf == "auto") default_ddf(object) else ddf; if (d != "satterthwaite") return(min(coef_df(object, matrix(as.numeric(Matrix::colSums(L != 0) > 0), 1L), ddf)))
        W <- whitening_cpp(as.matrix(Vh)); nu <- coef_df(object, as.matrix((if (length(W)) W else t(eigen(Vh, symmetric = TRUE)$vectors)) %*% L), ddf)
    } else nu <- coef_df(object, t(eigen(Vh, symmetric = TRUE)$vectors) %*% L, ddf)
    q <- length(nu)
    if (all(is.infinite(nu)) || diff(range(nu)) < 1e-8) nu[1L] else if (any(nu <= 2)) 2 else { E <- sum(ifelse(is.finite(nu), nu / (nu - 2), 1)); 2 * E / (E - q) }
}

# Fit under L b = null: b = b0 + N g, so that the design is X N and X b0 is added to the offset.
restricted_fit <- function(object, h, hessian = FALSE) {
    M <- engine_of(object)$model; ok <- !is.na(object$coefficients); X <- M$fx$X[, names(object$coefficients)[ok], drop = FALSE]
    b0 <- as.numeric(t(h$L) %*% solve(tcrossprod(h$L), h$null)); N <- constraint_basis(h$L); XN <- X %*% compact(N); if (is_sparse(X)) XN <- if (is_sparse(XN) && is_worth_sparse(XN)) column_storage(XN) else as.matrix(XN) else if (isS4(XN)) XN <- as.matrix(XN); colnames(XN) <- sprintf("g%d", seq_len(ncol(N)))
    off <- M$offset + as.numeric(X %*% b0); ctl <- object$control; ctl$hessian <- hessian; ctl$separation <- "warn"
    E <- engine_data(M$resp, off, XN, M$dp$X, if (is.null(M$zi)) NULL else M$zi$X, M$terms, object$family, object$spec$prior)
    E <- c(E, list(resp = M$resp, offset = off, fx = list(X = XN), zi = M$zi, dp = M$dp, terms = M$terms, smooths = M$smooths))
    f <- suppressMessages(suppressWarnings(fit_model(E, object$spec, object$frame, object$call, object$formula, FALSE, object$nAGQ, NULL, ctl)))
    f$restricted <- as.numeric(b0 + N %*% f$coefficients); f
}
constraint_basis <- function(L) { # basis of {b: L b = 0}; the other columns when L selects coefficients
    p <- ncol(L); q <- nrow(L); if (all(rowSums(L != 0) == 1L)) return(diag(p)[, colSums(L != 0) == 0, drop = FALSE])
    qr.Q(qr(t(L)), complete = TRUE)[, -seq_len(q), drop = FALSE]
}
# The statistic divided by q is compared with an F distribution whose denominator degrees of freedom are those of the Wald test, since the
# chi-squared distribution yields too many false positives with few groups.
lr_test <- function(object, h, nu) {
    f <- restricted_fit(object, h); x <- max(0, 2 * (object$loglik - f$loglik)); q <- nrow(h$L)
    data.frame(statistic = x, df1 = q, df2 = nu, p.value = if (is.finite(nu)) stats::pf(x / q, q, nu, lower.tail = FALSE) else stats::pchisq(x, q, lower.tail = FALSE))
}
denominator_df <- function(object, h, ddf) { if (ddf == "asymptotic") return(Inf); V <- vcov_ddf(object, ddf); f_df(object, h$L, sandwich(compact(h$L), V), ddf) }
# The restricted fit as a point in the internal parameters of the full model.
restricted_point <- function(object, h) {
    if (object$family$family == "cumulative") stop("this test is not available for ordinal models; use method = \"lr\" or \"wald\"", call. = FALSE)
    if (any(object$smooth)) stop("this test is not available with smooth terms; use method = \"lr\" or \"wald\"", call. = FALSE)
    f <- restricted_fit(object, h); it <- object$internal; e <- engine_of(object)
    if (!identical(f$internal$rotation, object$internal$rotation)) stop("the score could not be computed for this random-effects structure; use method = \"lr\"", call. = FALSE)
    engine_set_state_cpp(e$ptr, it$u, it$beta)
    p <- length(it$beta); nt <- length(it$theta); na <- length(it$aux)
    # `use` leaves out the variance parameters of the random effects. Their expected cross-information with the
    # fixed effects is zero in linear mixed models and small in others, whereas its observed value is
    # noisy and distorts the tests when there are few clusters.
    list(ptr = e$ptr, M = e$model, psi = c(as.numeric(if (is_sparse(it$B)) Matrix::solve(it$B, f$restricted) else solve(it$B, f$restricted)), f$internal$theta, f$internal$aux), use = c(seq_len(p), p + nt + seq_len(na)), C = cbind(as.matrix(h$L %*% it$B), matrix(0, nrow(h$L), na)), fit = f)
}
score_test <- function(object, h) {
    r <- restricted_point(object, h); H <- likelihood_hessian(r$ptr, r$psi, object$nAGQ); g <- attr(H, "gradient")[r$use]; attr(H, "gradient") <- NULL; H <- H[r$use, r$use, drop = FALSE]; q <- nrow(h$L)
    ev <- eigen(H, TRUE, TRUE)$values; if (!all(is.finite(H)) || min(ev) <= 0) stop("the information matrix is not positive definite at the fit under the hypothesis; use method = \"lr\"", call. = FALSE)
    x <- sum(g * solve(H, g)); reset_engine(object); data.frame(statistic = x, df = q, p.value = stats::pchisq(x, q, lower.tail = FALSE))
}
reset_engine <- function(object) { e <- engine_of(object); engine_set_state_cpp(e$ptr, object$internal$u, object$internal$beta) }

# Sign-flip test. Write s_j for the score of cluster j at the restricted fit and I_j for its
# information, split into the tested direction (t) and the nuisance directions (n). The effective
# contributions are g_j = s_tj - I_tn I_nn^{-1} s_nj. For signs v, the statistic is
# G(v) = sum_j v_j g_j. Because s_nj is evaluated at the estimate, to first order
#   G(v) = sum_j v_j G_j - A(v) I_nn^{-1} sum_k s_nk,   A(v) = sum_j v_j (I_tnj - I_tn I_nn^{-1} I_nnj),
# at the true value, with variance I_tt.n - A(v) I_nn^{-1} A(v)' if the model holds. The test compares
# G(v)' Var(v)^{-1} G(v) with its value for v = 1, where A = 0.
flip_test <- function(object, h, cl, nsim) {
    r <- restricted_point(object, h); gh <- gauss_hermite(object$nAGQ); m <- cl$m; id <- as.integer(cl$f)[r$M$perm] - 1L; P <- length(r$use); q <- nrow(h$L)
    score <- function(psi) engine_scores_cpp(r$ptr, psi, gh$node, log(gh$weight), id, m)[, r$use, drop = FALSE]
    s <- score(r$psi); Ij <- array(0, c(m, P, P)); step <- 1e-4 * pmax(1, abs(r$psi)) # derivatives of the scores of each cluster
    for (k in seq_len(P)) { e <- replace(numeric(length(r$psi)), r$use[k], step[r$use[k]]); Ij[, , k] <- -(score(r$psi + e) - score(r$psi - e)) / (2 * step[r$use[k]]) }
    reset_engine(object)
    D <- t(r$C) %*% solve(tcrossprod(r$C)); N <- constraint_basis(r$C); I <- apply(Ij, c(2L, 3L), sum); I <- (I + t(I)) / 2
    Itt <- t(D) %*% I %*% D
    if (ncol(N)) {
        Inn <- t(N) %*% I %*% N; Itn <- t(D) %*% I %*% N; W <- Itn %*% solve(Inn); g <- s %*% (D - N %*% t(W)); Ieff <- Itt - W %*% t(Itn)
        K <- t(vapply(seq_len(m), function(j) { Q <- matrix(Ij[j, , ], P); as.numeric(t(D - N %*% t(W)) %*% ((Q + t(Q)) / 2) %*% N) }, numeric(q * ncol(N)))); if (q * ncol(N) == 1L) K <- t(K); Vn <- solve(Inn)
    } else { g <- s %*% D; Ieff <- Itt; K <- NULL }
    if (min(eigen(Ieff, TRUE, TRUE)$values) <= 0) stop("the information matrix is not positive definite at the fit under the hypothesis; use method = \"lr\"", call. = FALSE)
    all_signs <- m <= 30L && 2^(m - 1) <= nsim + 1
    V <- if (all_signs) cbind(1, matrix(1 - 2 * as.integer(outer(seq_len(2^(m - 1)) - 1L, 2^(seq_len(m - 1L) - 1L), function(a, b) (a %/% b) %% 2)), 2^(m - 1))) else rbind(1, matrix(sample(c(-1, 1), nsim * m, TRUE), nsim))
    G <- V %*% g; A <- if (!is.null(K)) V %*% K
    x <- vapply(seq_len(nrow(V)), function(i) { S <- Ieff; if (!is.null(A)) { a <- matrix(A[i, ], q); S <- S - a %*% Vn %*% t(a) }
        if (q == 1L) return(if (S[1L] > 0) G[i, 1L]^2 / S[1L] else Inf); w <- tryCatch(chol(S), error = function(e) NULL); if (is.null(w)) Inf else sum(backsolve(w, G[i, ], transpose = TRUE)^2) }, 0)
    data.frame(statistic = x[1L], df = q, p.value = mean(x >= x[1L] * (1 - 1e-8)))
}

# Parametric bootstrap of the likelihood ratio statistic.
boot_lr <- function(small, full, nsim, cores) {
    y <- simulate.turboglmm(small, nsim)
    one <- function(i) tryCatch(suppressMessages(suppressWarnings(max(0, 2 * (refit_response(full, y[[i]], hessian = FALSE)$loglik - refit_response(small, y[[i]], hessian = FALSE)$loglik)))), error = function(e) NA_real_)
    x <- as.numeric(unlist(if (cores > 1L && .Platform$OS.type != "windows") parallel::mclapply(seq_len(nsim), one, mc.cores = cores) else lapply(seq_len(nsim), one)))
    if (any(bad <- !is.finite(x))) warning(sprintf("%d of %d bootstrap samples could not be fitted", sum(bad), nsim), call. = FALSE)
    x[!bad]
}
boot_test <- function(object, h, nsim, cores) {
    f <- restricted_fit(object, h); x <- max(0, 2 * (object$loglik - f$loglik)); s <- boot_lr(f, object, nsim, cores)
    data.frame(statistic = x, p.value = (1 + sum(s >= x)) / (1 + length(s)))
}

#' Tests of random effects
#'
#' Tests whether each random effect in the main formula is needed, by comparing the model with one from which it
#' has been removed. A random slope is removed together with its correlations.
#'
#' Under the hypothesis the variance is zero, which is on the boundary of the parameter space, and the usual chi-squared distribution of the
#' likelihood ratio statistic then yields p-values that are too large. With `method = "mixture"`, a random effect that has one
#' coefficient and c covariances with others is compared with an equal mixture of chi-squared distributions with c and c + 1 degrees of freedom, where the
#' distribution with 0 degrees of freedom is a point mass at zero. For example, testing a random slope that is correlated with a random intercept removes both the slope variance
#' and one covariance, so the two degrees of freedom are 1 and 2. Baey, Cournède, and Kuhn (2019) derive the large-sample
#' distributions for diagonal and unstructured covariance matrices. The remaining covariance matrix must be positive definite. For a term that removes several coefficients at once, such as the indicators of a factor, no simple mixture is available, and the
#' conservative chi-squared distribution is used, which the output marks.
#'
#' For a reduced-rank term `rr()` of rank d, the test compares the model with one of rank d - 1, or with a model without the term if d = 1. The likelihood ratio
#' statistic then has no simple reference distribution, so the p-value is available only with `method = "bootstrap"`.
#'
#' With `method = "bootstrap"`, the statistic is compared with its values in data simulated from the smaller model. The bootstrap applies in
#' each of these cases and can be used with few groups, at the cost of additional computing time.
#' @param object A model fitted by [turboglmm()].
#' @param method The reference distribution; see Details.
#' @param nsim,cores,seed As in [test_effects()].
#' @return A data frame of class `turboglmm_test` with one row for each random effect that can be removed: the likelihood ratio statistic, the number of
#'   parameters removed, the reference distribution, and the p-value.
#' @references Baey, C., Cournède, P.-H., and Kuhn, E. (2019). Asymptotic distribution of likelihood ratio test statistics for variance components in nonlinear mixed effects models.
#'   *Computational Statistics & Data Analysis*, 135, 107-122. \doi{10.1016/j.csda.2019.01.014}
#' @seealso [test_effects()] for fixed effects; `confint(method = "profile", component = "varpar")` for intervals for standard deviations.
#' @examples
#' set.seed(1)
#' d <- data.frame(id = factor(rep(1:30, each = 10)), x = rnorm(300))
#' d$y <- d$x + rnorm(30)[d$id] + rnorm(30, sd = 0.3)[d$id] * d$x + rnorm(300)
#' test_random(turboglmm(y ~ x + (1 + x | id), d))
#' @export
test_random <- function(object, method = c("mixture", "bootstrap"), nsim = 999L, cores = 1L, seed = 1L) {
    stopifnot(inherits(object, "turboglmm")); no_survey(object, "test_random()"); method <- match.arg(method); bars <- object$spec$bars
    if (isTRUE(object$corrected)) stop("test_random() is not available after correct_laplace()", call. = FALSE)
    if (isTRUE(object$spec$prior$soft)) object <- refit_ml(object)
    use <- which(vapply(bars, function(b) term_part(b) == "cond", TRUE)); if (!length(use)) stop("the main formula has no random effects", call. = FALSE)
    M <- engine_of(object)$model; ctl <- object$control; ctl$separation <- "warn"; rows <- list()
    for (i in use) {
        b <- bars[[i]]; tt <- stats::terms(stats::as.formula(call("~", b$lhs))); lab <- attr(tt, "term.labels"); int <- attr(tt, "intercept") == 1L
        curve <- FALSE; process <- which(vapply(M$terms, is_position, TRUE) & vapply(M$terms, function(t) identical(t$type, b$type) && identical(t$label, b$label) && identical(t$name, b$name), TRUE))
        if (length(process) || (curve <- identical(b$type, "curve"))) { lab <- character(); int <- FALSE } # the whole process or the curves of all levels are removed
        factors <- if (identical(b$type, "rr")) M$terms[[which(vapply(M$terms, function(t) is_reduced(t) && identical(t$label, b$label) && identical(t$name, b$name) && term_part(t) == "cond", TRUE))[1L]]]
        if (length(factors)) { lab <- character(); int <- FALSE } # the rank is reduced by one
        for (l in if (length(lab)) lab else "") {
            left <- setdiff(lab, l); new <- bars
            if (length(factors) && b$rank > 1L) new[[i]]$rank <- b$rank - 1L
            else if (length(left) || (int && nzchar(l))) { new[[i]]$lhs <- stats::reformulate(if (length(left)) left else "1", intercept = int)[[2L]]; new[[i]]$label <- deparse1(new[[i]]$lhs) } else new[[i]] <- NULL
            sp <- object$spec; sp$bars <- new; k0 <- sum(vapply(M$terms, function(t) if (t$known || is_position(t)) 1 else t$k, 1))
            small <- suppressMessages(suppressWarnings(fit_model(build_model(sp, object$frame), sp, object$frame, object$call, object$formula, object$REML, if (length(new)) object$nAGQ else 1L, NULL, ctl)))
            x <- max(0, 2 * (object$loglik - small$loglik)); np <- object$npar - small$npar; S <- engine_of(small)$model$terms; one <- k0 - sum(vapply(S, function(t) if (t$known || is_position(t)) 1 else t$k, 1)) == 1
            simple <- one && (M$terms[[i]]$known || M$terms[[i]]$type %in% c("us", "diag"))
            p <- if (method == "bootstrap") { s <- with_seed(seed, boot_lr(small, object, nsim, cores)); (1 + sum(s >= x)) / (1 + length(s)) }
                 else if (length(factors)) NA_real_
                 else if (simple) mean(c(if (np == 1L) as.numeric(x <= 0) else stats::pchisq(x, np - 1L, lower.tail = FALSE), stats::pchisq(x, np, lower.tail = FALSE)))
                 else stats::pchisq(x, np, lower.tail = FALSE)
            rows[[if (length(process)) position_label(M$terms[[process[1L]]]) else if (curve) b$label else if (length(factors)) sprintf("rr(%s, d = %d)", sub("^rr\\((.*)\\)$", "\\1", paste(b$label, "|", b$name)), b$rank) else sprintf("%s | %s", if (nzchar(l)) l else "1", b$name)]] <- data.frame(statistic = x, npar = np, reference = if (method == "bootstrap") "bootstrap" else if (length(factors)) "none; use bootstrap" else if (simple) sprintf("mixture %d:%d", np - 1L, np) else sprintf("chi-squared %d (conservative)", np), p.value = p)
        }
    }
    nm <- names(rows); tab <- do.call(rbind, unname(rows)); rownames(tab) <- nm
    if (anyNA(tab$p.value) && method == "mixture") message("the rank of a reduced-rank term has no simple reference distribution; use method = \"bootstrap\" for a p-value")
    structure(tab, method = paste0("Likelihood ratio tests of random effects", if (method == "bootstrap") sprintf(", parametric bootstrap with %d samples", nsim)),
              hypotheses = lapply(nm, function(k) if (startsWith(k, "rr(")) sprintf("the rank of %s is smaller by one", k) else paste0("the variance of ", if (grepl("(", k, fixed = TRUE) && endsWith(k, ")")) k else paste0("(", k, ")"), " is zero")), class = c("turboglmm_test", "data.frame"))
}
