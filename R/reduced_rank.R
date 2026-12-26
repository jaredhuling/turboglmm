# Reduced-rank random effects, rr(0 + species | site, d = 2). The k coefficients of a level are b = Lambda u, where Lambda
# is a k x d matrix of loadings and u has d independent standard normal elements, so Var(b) = Lambda Lambda' has rank d.
# Lambda is determined only up to a rotation of its columns. The zeros above its diagonal remove this freedom.

is_reduced <- function(t) identical(t$type, "rr")
trapezoid <- function(k, d) lower.tri(matrix(0, k, d), TRUE)
generic_loadings <- function(k, d, sd0) { # equal standard deviations sd0, with columns that differ
    L <- matrix(sd0 * cos(outer(seq_len(k) - 1, seq_len(d) - 1) * 2.4), k, d); L[!trapezoid(k, d)] <- 0
    L <- L * sd0 / sqrt(rowSums(L^2)); L[trapezoid(k, d)]
}
# The rotation of a loading matrix that has zeros above the diagonal.
to_trapezoid <- function(L) { d <- ncol(L); q <- qr(t(L[seq_len(d), , drop = FALSE]), tol = 0); L <- L %*% qr.Q(q); L[!trapezoid(nrow(L), d)] <- 0; L }

# Starting values. The coefficients of the design are first put in an order in which the first d rows of the loadings are
# far from linearly dependent, because the zeros above the diagonal are a poor choice of coordinates otherwise.
# Returns a permutation matrix, as used by rotate_terms(), and the parameters in the new order.
pivot_loadings <- function(L) {
    d <- ncol(L); o <- qr(t(L), LAPACK = TRUE)$pivot; o <- c(o[seq_len(d)], sort(o[-seq_len(d)]))
    Q <- diag(nrow(L))[, o, drop = FALSE]; T <- to_trapezoid(L[o, , drop = FALSE]); list(rotation = Q, theta = T[trapezoid(nrow(T), d)])
}
# Starting loadings, a list with one to three choices for each term.
# 1. If each row has one nonzero coefficient, as for species, then the coefficient of each level and column is estimated by
#    its posterior mode with a N(0, 1) prior (N(0, v) for models with an identity link, where v is the residual variance), ignoring the other columns. The loadings are the leading right singular vectors
#    of this matrix. The estimates remain moderate where the likelihood of a single coefficient has no maximum.
#    A second version weights the rows and columns by their information, which is far from equal for large counts.
# 3. Moment estimates. Let S_g be the score of level g for its coefficients at zero random effects, with the information
#    W_g. Then E(S_g S_g') is about W_g + W_g C W_g, where C is the covariance matrix of the coefficients and W_g is
#    nearly diagonal. The loadings are the leading eigenvectors of the estimate of C.
reduced_starts <- function(M, s, family) {
    f <- M$data$family; n <- length(M$resp$y); X <- M$ox$X; eta0 <- M$offset + if (ncol(X)) as.numeric(X %*% s$beta) else 0; a <- matrix(0, n, 3L)
    if (family$family == "cumulative") { cuts <- cumsum(c(s$aux[1L], exp(s$aux[-1L]))); a[, 1L] <- c(cuts, 0)[M$resp$y]; a[, 2L] <- c(0, cuts)[M$resp$y] }
    else { ai <- aux_index(M); if (f$disp) a[, 1L] <- as.numeric(M$od$X %*% s$aux[ai$disp]); if (f$shape) a[, 2L] <- s$aux[ai$shape]; if (isTRUE(f$bounds > 0L)) { b <- s$aux[ai$cuts]; a[, 2:3] <- rep(if (length(b) == 2L) c(b[1L], b[1L] + exp(b[2L])) else rep(b, 2L), each = n) }; if (f$zi) a[, 3L] <- as.numeric(M$oz$X %*% s$aux[ai$zi]) }
    score <- function(eta) { ev <- family_eval_cpp(f, M$resp$y, M$resp$size, M$resp$wt, eta, a[, 1L], a[, 2L], a[, 3L], TRUE); g <- ev$deriv[, 1L]; w <- pmax(ev$deriv[, 2L], 0); bad <- !is.finite(g) | !is.finite(w); g[bad] <- 0; w[bad] <- 0; list(g = g, w = w) }
    at0 <- score(eta0); prior <- if (family$link == "identity") 1 / max(stats::median(at0$w[at0$w > 0]), 1e-300) else 1
    lapply(seq_along(M$terms), function(i) {
        t <- M$terms[[i]]; if (!is_reduced(t) || t$k == 1L || term_part(t) != "cond") return(NULL)
        Z <- t$Z %*% t$A; lev <- as.integer(t$f); d <- t$rank; m <- nlevels(t$f); out <- list()
        if (all(rowSums(Z != 0) <= 1)) {
            j <- max.col(abs(Z), "first"); z <- Z[cbind(seq_len(n), j)]; cell <- lev + m * (j - 1L); b <- numeric(m * t$k); sum_by <- function(v) { r <- rowsum(v, cell); o <- numeric(length(b)); o[as.integer(rownames(r))] <- r; o }
            for (it in 1:15) { q <- score(eta0 + z * b[cell]); step <- -(sum_by(z * q$g) + b / prior) / (sum_by(z^2 * q$w) + 1 / prior); step <- pmax(pmin(step, 2 * sqrt(prior)), -2 * sqrt(prior)); b <- b + step; if (max(abs(step)) < 1e-3 * sqrt(prior)) break }
            e <- svd(matrix(b, m), 0L, d); if (all(is.finite(e$v))) out[[1L]] <- e$v %*% diag(pmax(e$d[seq_len(d)], 0.1 * e$d[1L], 1e-3 * sqrt(prior)) / sqrt(m), d)
            I <- matrix(sum_by(z^2 * q$w), m) + 1 / prior; r <- sqrt(rowMeans(I) / mean(I)); v <- sqrt(colMeans(I) / mean(I)); B <- matrix(b, m); e <- svd(r * sweep(B, 2L, v, "*"), 0L, d)
            if (family$link != "identity" && all(is.finite(e$v)) && max(r, v) > 1.5) { V <- e$v / v; u <- B %*% V %*% solve(crossprod(V)); out[[2L]] <- V %*% to_root(crossprod(u) / m, 1e-3 * sqrt(prior)) }
        }
        U <- rowsum(Z * at0$g, lev); W <- rowsum(Z^2 * at0$w, lev); C <- (crossprod(U) - diag(colSums(W), t$k)) / pmax(crossprod(W), 1e-12 * max(crossprod(W)) + 1e-300)
        C[!is.finite(C)] <- 0; e <- eigen((C + t(C)) / 2, symmetric = TRUE); v <- e$values[seq_len(d)]; top <- max(v[1L], 0.01 * prior); L <- e$vectors[, seq_len(d), drop = FALSE] %*% diag(sqrt(pmax(v, 0.05 * top)), d)
        cap <- if (family$link == "identity") Inf else 2; c(out, list(L * pmin(1, cap / pmax(sqrt(rowSums(L^2)), 1e-300)))) # a moment estimate can be extreme for rare species
    })
}
to_root <- function(S, least) { e <- eigen(S, symmetric = TRUE); e$vectors %*% diag(pmax(sqrt(pmax(e$values, 0)), 0.1 * sqrt(max(e$values[1L], 0)), least), ncol(S)) }
loadings_of <- function(M, i, theta) { t <- M$data$terms[[i]]; L <- matrix(0, t$k, t$extra[1L]); L[trapezoid(nrow(L), ncol(L))] <- theta[M$tstart[i] + seq_len(M$npar[i])]; L }
# Applies pivot_loadings() to the given loadings, or else to those in the starting values.
pivot_terms <- function(M, s, L = NULL) {
    rotation <- vector("list", length(M$terms))
    for (i in which(vapply(M$data$terms, function(t) t$type == cov_codes[["rr"]], TRUE))) {
        q <- pivot_loadings(if (!length(L) || is.null(L[[i]])) loadings_of(M, i, s$theta) else L[[i]]); rotation[[i]] <- q$rotation; s$theta[M$tstart[i] + seq_len(M$npar[i])] <- q$theta
    }
    list(M = rotate_terms(M, rotation), s = s)
}
# The parameters with other loadings, given in the original order of the coefficients, in the current coordinates of the model.
set_loadings <- function(M, s, L) {
    theta <- s$theta
    for (i in seq_along(L)) if (!is.null(L[[i]])) { T <- to_trapezoid(crossprod(M$rotation[[i]], L[[i]])); theta[M$tstart[i] + seq_len(M$npar[i])] <- T[trapezoid(nrow(T), ncol(T))] }
    theta
}

# Ranks of the reduced-rank terms of a model, by term.
reduced_ranks <- function(object) {
    r <- Filter(function(t) is_reduced(t) && t$rank < t$k, engine_of(object)$model$terms)
    if (length(r)) { v <- vapply(r, function(t) as.integer(t$rank), 1L); names(v) <- vapply(r, function(t) paste(term_part(t), t$label, t$name, sep = "|"), ""); v[order(names(v))] } else integer()
}

#' Loadings and scores of reduced-rank random effects
#'
#' A term such as `rr(0 + species | site, d = 2)` describes the random effects of the species at a site by the values of d
#' latent variables of the site, called scores, with one loading for each species and latent variable. This function returns the
#' estimated loadings and the predicted scores, for example for an ordination plot.
#'
#' The likelihood determines the covariance matrix \eqn{\Lambda \Lambda'}{L L'} of the random effects, but it does not determine the loadings
#' \eqn{\Lambda}{L} themselves, since a rotation of the latent variables leaves this matrix unchanged. The loadings are reported for the principal axes, so
#' their columns are orthogonal and are ordered by the variance that they explain. The sign of each column is chosen such that its largest
#' element is positive. Other rotations, for example from [stats::varimax()], fit the data equally well if they are applied to
#' the loadings and to the scores.
#'
#' The scores have a standard normal distribution in the model. The predicted scores are conditional modes, or conditional means if
#' the model was fitted by quadrature, and vary less.
#' @param object A model fitted by [turboglmm()] with at least one term `rr()`.
#' @return A list with one element for each reduced-rank term, named by the grouping factor. Each element is a list with
#'   \item{loadings}{a matrix with one row for each coefficient and one column for each latent variable}
#'   \item{scores}{a matrix with one row for each level of the grouping factor}
#'   \item{explained}{the share of the total variance of the coefficients that is due to each latent variable}
#' @examples
#' set.seed(1)
#' d <- expand.grid(site = factor(1:50), species = factor(letters[1:8]))
#' score <- rnorm(50); loading <- rnorm(8)
#' d$count <- rpois(400, exp(1 + loading[d$species] * score[d$site]))
#' fit <- turboglmm(count ~ species + rr(0 + species | site, d = 1), d, poisson())
#' latent_factors(fit)$site$loadings
#' @export
latent_factors <- function(object) {
    stopifnot(inherits(object, "turboglmm")); M <- engine_of(object)$model; use <- which(vapply(M$terms, is_reduced, TRUE))
    if (!length(use)) stop("the model has no reduced-rank term rr()", call. = FALSE)
    out <- lapply(use, function(i) {
        S <- object$Sigma[[i]]; d <- min(M$terms[[i]]$rank, ncol(S)); e <- eigen(S, symmetric = TRUE); v <- pmax(e$values[seq_len(d)], 0); V <- e$vectors[, seq_len(d), drop = FALSE]
        V <- V * rep(apply(V, 2L, function(x) sign(x[which.max(abs(x))])), each = nrow(V)); axes <- paste0("factor", seq_len(d)); zero <- v <= 1e-12 * max(v, 1e-300)
        L <- V * rep(sqrt(v), each = nrow(V)); dimnames(L) <- list(M$terms[[i]]$names, axes)
        u <- as.matrix(object$ranef[[i]]) %*% V * rep(ifelse(zero, 0, 1 / sqrt(ifelse(zero, 1, v))), each = nrow(object$ranef[[i]])); dimnames(u) <- list(rownames(object$ranef[[i]]), axes)
        list(loadings = L, scores = u, explained = stats::setNames(v / max(sum(diag(S)), 1e-300), axes))
    })
    names(out) <- names(object$Sigma)[use]; out
}
