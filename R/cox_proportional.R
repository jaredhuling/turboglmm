# Test of proportional hazards. The coefficient of a covariate x is allowed to change with time, eta_r(t) = eta_r + gamma x_r g(t), and the score test of
# gamma = 0 accounts for the estimation of the coefficients, the variance parameters, and the baseline hazard. The same score and information with
# several functions g give the estimate after one step of Newton's method from gamma = 0, which is the curve in the plot.

# The function of time: x is a vector of times. "km" is one minus the Kaplan-Meier estimate for all rows just before the time.
time_transform <- function(transform, r) {
    if (is.function(transform)) { f <- function(x) { v <- as.numeric(transform(x)); if (length(v) != length(x) || any(!is.finite(v))) stop("the function 'transform' must return one finite number for each time", call. = FALSE); v }; return(list(f = f, name = "function supplied by the user")) }
    transform <- match.arg(transform, c("km", "identity", "log"))
    if (transform == "identity") return(list(f = identity, name = "time"))
    if (transform == "log") { if (any(r$stop[r$event == 1L] <= 0)) stop("transform = \"log\" needs events at positive times", call. = FALSE); return(list(f = log, name = "log(time)")) }
    tau <- sort(unique(r$stop[r$event == 1L])); d <- tabulate(match(r$stop[r$event == 1L], tau), length(tau)); risk <- length(r$stop) - findInterval(tau, sort(r$stop), left.open = TRUE) - (length(r$start) - findInterval(tau, sort(r$start), left.open = TRUE))
    curve <- c(1, cumprod(1 - d / risk)); list(f = function(x) 1 - curve[findInterval(x, tau, left.open = TRUE) + 1L], name = "1 - Kaplan-Meier estimate")
}

proportional_hazards <- function(object, transform, level) {
    if (anyNA(object$internal$V)) stop("test_proportional() needs a fit with hessian = TRUE", call. = FALSE)
    ok <- names(object$coefficients)[!is.na(object$coefficients)]; if (!length(ok)) stop("the model has no covariates", call. = FALSE)
    f <- refit_ml(object, quiet = TRUE); s <- cox_state(f); it <- f$internal; at <- s$J$at; tau <- sort(unique(at)); if (length(tau) < 3L) stop("the test needs events at three or more different times", call. = FALSE)
    fx <- model_of(f)$model$fx; X <- (as.matrix(fx$X[, ok, drop = FALSE]) - s$means[as.integer(s$strata), ok, drop = FALSE])[s$D$order, , drop = FALSE]; scale <- apply(abs(X), 2L, max); X <- sweep(X, 2L, scale, "/"); p <- length(ok); np <- length(it$beta)
    changing <- function(g) { # score, information, and change of the coefficients for all products of the covariates and the columns of g
        if (s$laplace) return(laplace_changing(f, X, g))
        d <- s$D$data; if (!is.null(d$before)) d$before$covariates <- X[d$before$rows, , drop = FALSE]
        r <- cox_time_cpp(d, s$rule, it$beta, it$theta, s$alpha, X, g); if (!r$ok) stop("the information matrix of the baseline hazard could not be inverted", call. = FALSE)
        r$V <- r$information - r$cross %*% it$V %*% t(r$cross); r$shift <- it$V[seq_len(np), , drop = FALSE] %*% t(r$cross); r }
    solve_for <- function(V, b) { d <- 1 / sqrt(pmax(diag(V), 1e-300)); e <- eigen(d * t(d * t(V)), symmetric = TRUE); if (e$values[length(e$values)] < 1e-8) NULL else d * (e$vectors %*% (crossprod(e$vectors, d * b) / e$values)) }
    transform <- time_transform(transform, s$r); g <- transform$f(at); if (diff(range(g)) <= 0) stop("the function 'transform' is constant at the times of the events", call. = FALSE)
    g <- (g - sum(s$J$count * g) / sum(s$J$count)) / diff(range(g)); r <- changing(cbind(g)); infinite <- ok %in% infinite_hazard(object) # an infinite coefficient is not tested, since the data contain no information about its change
    asg <- attr(fx$X, "assign")[match(ok, colnames(fx$X))]; tl <- attr(fx$terms, "term.labels"); group <- if (length(asg) == p && !anyNA(asg) && all(asg > 0L)) tl[asg] else ok
    rows <- lapply(unique(group), function(k) which(group == k)); names(rows) <- unique(group); if (length(rows) > 1L) rows[["all terms"]] <- seq_len(p)
    a <- t(vapply(rows, function(u) { u <- u[!infinite[u]]; x <- if (length(u)) solve_for(r$V[u, u, drop = FALSE], r$score[u]); if (is.null(x)) c(NA, length(u), NA) else { q <- sum(x * r$score[u]); c(q, length(u), stats::pchisq(q, length(u), lower.tail = FALSE)) } }, numeric(3L)))
    out <- data.frame(Chisq = a[, 1L], df = a[, 2L], p.value = a[, 3L], row.names = names(rows))
    # The curve of each coefficient is a natural cubic spline of the transformed time, while the other coefficients are constant.
    events <- sum(s$J$event); k <- min(4L, max(1L, events %/% 10L), length(tau) - 2L); curves <- NULL; none <- NULL
    if (p * k <= 100L) {
        knots <- if (k > 1L) unique(stats::quantile(g, seq_len(k - 1L) / k, names = FALSE)); ends <- range(g); knots <- knots[knots > ends[1L] & knots < ends[2L]]; 
        # The columns are orthogonal over the events, because those of the plain basis can be nearly collinear if most events have similar values of g.
        B0 <- natural_basis(g, knots, ends); mid <- colMeans(B0); o <- qr(sweep(B0, 2L, mid), tol = 1e-10); k <- o$rank; R <- qr.R(o)[seq_len(k), seq_len(k), drop = FALSE] / sqrt(length(g)); basis <- function(x) sweep(natural_basis(x, knots, ends), 2L, mid)[, o$pivot[seq_len(k)], drop = FALSE] %*% backsolve(R, diag(k))
        x <- if (length(tau) > 200L) tau[unique(round(seq(1, length(tau), length.out = 200)))] else tau; r2 <- changing(basis(g)); gx <- transform$f(x); g0 <- transform$f(at); gx <- (gx - sum(s$J$count * g0) / sum(s$J$count)) / diff(range(g0)); Bx <- basis(gx); q <- stats::qnorm((1 + level) / 2)
        curves <- do.call(rbind, lapply(which(!infinite), function(j) {
            u <- (j - 1L) * k + seq_len(k); V <- r2$V[u, u, drop = FALSE]; W <- solve_for(V, diag(k)); if (is.null(W)) { none <<- c(none, ok[j]); return(NULL) }; step <- as.numeric(W %*% r2$score[u]) # estimate of gamma, whose covariance matrix is W
            A <- it$B[match(ok[j], s$D$xnames[s$D$keep]), , drop = FALSE]; H <- A %*% r2$shift[, u, drop = FALSE] # the estimate of the coefficient changes by -H gamma
            D <- Bx / scale[j] - rep(1, nrow(Bx)) %*% H; v <- as.numeric(A %*% it$V[seq_len(np), seq_len(np)] %*% t(A)) + rowSums((D %*% W) * D); est <- as.numeric(f$coefficients[[ok[j]]] + D %*% step)
            data.frame(coefficient = ok[j], time = x, estimate = est, std.error = sqrt(v), conf.low = est - q * sqrt(v), conf.high = est + q * sqrt(v)) }))
    }
    if (any(infinite)) message(sprintf("not tested, because the estimate is infinite: %s", paste(ok[infinite], collapse = ", ")))
    if (length(none)) message(sprintf("the data contain too little information for a curve of %s", paste0("'", none, "'", collapse = ", ")))
    structure(out, estimates = curves, common = f$coefficients[ok], events = events, transform = transform$name, times = tau, level = level, type = "hazards", class = c("turboglmm_proportional", "data.frame"))
}
# Basis of the natural cubic splines without the constant function: linear beyond the boundary knots.
natural_basis <- function(x, knots, ends) {
    z <- function(v) (v - ends[1L]) / diff(ends); x <- z(x); k <- c(0, z(knots), 1); n <- length(k); if (n == 2L) return(cbind(x))
    d <- function(j) (pmax(x - k[j], 0)^3 - pmax(x - 1, 0)^3) / (1 - k[j]); cbind(x, vapply(seq_len(n - 2L), function(j) d(j) - d(n - 1L), numeric(length(x))))
}

print_hazards <- function(x) {
    cat("Test of proportional hazards\n\n"); d <- as.data.frame(x); class(d) <- "data.frame"; d$Chisq <- format(round(d$Chisq, 3L), nsmall = 3L); d$p.value <- format.pval(d$p.value, digits = 3L); print(d); cat(sprintf("\nFunction of time in the test: %s\n", attr(x, "transform")))
    e <- attr(x, "estimates"); if (is.null(e)) return(invisible(x)); t <- unique(e$time); at <- unique(t[pmax(1L, round(c(0.1, 0.5, 0.9) * length(t)))]); b <- unique(e$coefficient)
    cat("\nCoefficients (log hazard ratios) at early, middle, and late event times,\nwith standard errors in parentheses\n"); v <- function(k) matrix(e[[k]][e$time %in% at], length(b), length(at), byrow = TRUE)
    tab <- cbind(format(round(attr(x, "common")[b], 2L), nsmall = 2L), matrix(sprintf("%.2f (%.2f)", v("estimate"), v("std.error")), length(b))); dimnames(tab) <- list(b, c("constant", paste("time", format(at, digits = 3L, trim = TRUE)))); print(noquote(tab), right = TRUE); invisible(x)
}
plot_hazards <- function(x) {
    e <- attr(x, "estimates"); if (is.null(e)) stop("the curves were not computed, because the model has too many coefficients or too few events", call. = FALSE)
    e$coefficient <- factor(e$coefficient, unique(e$coefficient)); common <- data.frame(coefficient = factor(levels(e$coefficient), levels(e$coefficient)), estimate = unname(attr(x, "common")[levels(e$coefficient)])); one <- nlevels(e$coefficient) == 1L
    ggplot2::ggplot(e, ggplot2::aes(.data$time, .data$estimate)) + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high), fill = plot_colors[1L], alpha = 0.18) + ggplot2::geom_line(color = plot_colors[1L], linewidth = 0.9) +
        ggplot2::geom_hline(ggplot2::aes(yintercept = .data$estimate, linetype = "Constant coefficient"), data = common, color = plot_colors[2L], linewidth = 0.7) + ggplot2::geom_rug(ggplot2::aes(x = .data$time), data = data.frame(time = attr(x, "times")), inherit.aes = FALSE, sides = "b", alpha = 0.35, length = grid::unit(0.02, "npc")) +
        (if (!one) ggplot2::facet_wrap(~ coefficient, scales = "free_y")) + ggplot2::scale_linetype_manual(name = NULL, values = "dashed") + ggplot2::labs(x = "Time", y = paste0("Log hazard ratio", if (one) sprintf(" (%s)", levels(e$coefficient)))) + plot_theme()
}

# The same quantities for the Laplace approximation. The random effects are treated like coefficients with a normal penalty, so that the information is that of the partial
# likelihood in (gamma, beta, u) at its maximum for the estimated variances.
laplace_changing <- function(object, X, g) {
    s <- cox_state(object); it <- object$internal; D <- s$D; d <- D$data; p <- length(it$beta); P <- length(it$x); C <- ncol(X); F <- ncol(g); idx <- cox_index(d); count <- d$count
    r <- cox_laplace_cpp(d, D$terms, it$theta, it$x, TRUE, FALSE, TRUE); if (!isTRUE(r$ok)) return(list(ok = FALSE)); e <- r$e; dR <- count / r$R; L <- laplace_factors(D, it$theta)
    transposed <- function(v) c(if (p) crossprod(d$X, v), unlist(lapply(seq_along(L), function(f) { t <- D$terms[[f]]; as.numeric(t(rowsum(rbind(v * (t$Z %*% L[[f]]), matrix(0, t$m, ncol(t$Z))), c(t$lev, seq_len(t$m) - 1L), reorder = TRUE))) })))
    at <- matrix(0, length(e), F); ev <- which(d$event == 1L); at[ev, ] <- g[d$jump[d$to[ev]] + 1L, ]; Gr <- apply(g, 2L, function(v) cox_exposure(idx, dR * v)); Mc <- vapply(seq_len(C), function(c) cox_risk(idx, e * X[, c]) / r$R, numeric(length(count))); dim(Mc) <- c(length(count), C)
    k <- cbind(rep(seq_len(C), each = F), rep(seq_len(F), C)); U <- apply(k, 1L, function(j) sum(d$wt[ev] * X[ev, j[1L]] * at[ev, j[2L]]) - sum(e * X[, j[1L]] * Gr[, j[2L]])); I <- matrix(0, C * F, C * F); Ix <- matrix(0, C * F, P)
    for (j in seq_len(C * F)) { c <- k[j, 1L]; b <- k[j, 2L]; Ix[j, ] <- transposed(e * X[, c] * Gr[, b]) - r$V %*% (count * g[, b] * Mc[, c]) }
    for (b in seq_len(F)) for (h in seq_len(b)) { w <- e * cox_exposure(idx, dR * g[, b] * g[, h]); A <- crossprod(X, w * X) - crossprod(Mc, count * g[, b] * g[, h] * Mc); i <- which(k[, 2L] == b); j <- which(k[, 2L] == h); I[i, j] <- A; I[j, i] <- t(A) }
    B <- r$inverse %*% t(Ix); V <- I - Ix %*% B; list(ok = TRUE, score = U, V = (V + t(V)) / 2, shift = B[seq_len(p), , drop = FALSE])
}
