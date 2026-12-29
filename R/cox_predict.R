# Predictions from Cox models: the log hazard, survival probabilities, and expected numbers of recurrent events.
#
# For a row with centered covariates c, random-effects covariates z, and stratum s, the logarithm of the cumulative hazard at time t is
#     l = offset + c'beta + z'L u + log Lambda_s(t),   Lambda_s(t) = sum of exp(alpha_k) over the jumps of stratum s up to t,
# in the coordinates of the compiled code. With the information I_alpha for the log jumps alpha, B = I_alpha^{-1} I_{alpha, xi}, and the covariance matrix V
# of xi = (beta, elements of L), a function with the derivatives (c_xi, c_alpha) has the variance
#     c_alpha' I_alpha^{-1} c_alpha + (c_xi - B'c_alpha)' V (c_xi - B'c_alpha).

cox_weights <- function(object) { w <- stats::model.weights(object$frame); if (is.null(w)) rep(1, nrow(object$frame)) else as.numeric(w) }
# The data of the compiled code at the estimates, computed once for each fit.
cox_state <- function(object) {
    e <- model_of(object); if (!is.null(e$cox)) return(e$cox)
    M <- e$model; w <- cox_weights(object); r <- cox_response(object$frame[[1L]], object$frame[["(id)"]], object$spec$entry, length(object$spec$bars) > 0L); strata <- cox_strata(object$spec$strata, object$frame, environment(object$formula))
    J <- cox_jumps(r, strata, object$cox$ties, w); laplace <- length(object$internal$theta) > 0L && object$nAGQ == 1L; D <- cox_design(M, J, strata, w, laplace, if (identical(r$entry, "from_zero")) r$late); X <- M$fx$X[, D$xnames[D$keep], drop = FALSE]; means <- cox_means(X, strata, w); b <- object$internal$B %*% object$internal$beta; K <- ncol(D$data$Z); u <- as.integer(strata); use <- w > 0
    at <- function(x, f, rows) vapply(seq_len(nlevels(strata)), function(k) { v <- x[rows & u == k]; if (length(v)) f(v) else NA_real_ }, 0)
    e$cox <- list(D = D, J = J, r = r, strata = strata, means = means, alpha = object$cox$log.jump + as.numeric(means %*% b)[J$stratum], rule = if (!laplace) cox_rule(object$nAGQ, if (length(object$internal$theta)) K else 1L), K = K, laplace = laplace,
                  last = at(r$stop, max, use), first = at(r$start, min, use), recurrent = r$recurrent)
    e$cox
}
cox_means <- function(X, strata, w) { u <- as.integer(strata); rowsum(w * X, u, reorder = TRUE) / pmax(as.numeric(rowsum(w, u, reorder = TRUE)), 1e-300) }

# The stratum of each row of new data.
cox_new_strata <- function(object, newdata) {
    lev <- levels(object$cox$stratum); vars <- object$spec$strata; if (!length(vars)) return(rep(1L, nrow(newdata)))
    miss <- setdiff(unlist(lapply(vars, all.vars)), names(newdata)); if (length(miss)) stop("the baseline hazard differs between strata, so 'newdata' needs the variable ", paste0("'", miss, "'", collapse = ", "), call. = FALSE)
    f <- lapply(vars, function(e) as.character(eval(e, newdata, environment(object$formula)))); s <- do.call(paste, c(f, sep = ", ")); s[Reduce(`|`, lapply(f, is.na))] <- NA; i <- match(s, lev)
    if (anyNA(i) && any(bad <- is.na(i) & !is.na(s))) stop(sprintf("the data of the fit have no stratum '%s', so its baseline hazard is unknown", s[bad][1L]), call. = FALSE)
    i
}
check_times <- function(object, times, type) {
    s <- cox_state(object); r <- range(object$cox$time)
    if (is.null(times)) stop(sprintf("type = \"%s\" needs 'times', one or more times at which to compute it. The events occurred between %s and %s", type, format(r[1L]), format(r[2L])), call. = FALSE)
    if (!is.numeric(times) || !length(times) || any(!is.finite(times)) || any(times < 0)) stop("'times' must be nonnegative numbers", call. = FALSE)
    if (type == "events" && !s$recurrent) stop("type = \"events\" is the expected number of recurrent events, and no person in these data has more than one event. Persons with several rows are identified by the argument 'id' of turboglmm(). Use type = \"survival\" for a single event", call. = FALSE)
    if (any(late <- s$first > 0, na.rm = TRUE)) message(sprintf("no person was observed before time %s%s, so the hazard before this time is unknown and is taken as zero", format(max(s$first[which(late)])), if (length(s$first) > 1L) " in some strata" else ""))
    sort(unique(times))
}

# log Lambda_s(t) for each pair in `at` (columns stratum and time), its derivatives with respect to alpha, and the joint covariance matrix of xi and these values.
cox_baseline <- function(object, stratum, time, covariance = TRUE) {
    s <- cox_state(object); it <- object$internal; lam <- exp(s$alpha); m <- length(time); P <- length(it$beta) + length(it$theta); value <- rep(-700, m); G <- matrix(0, length(lam), m)
    for (j in seq_len(m)) { k <- s$J$stratum == stratum[j] & s$J$at <= time[j]; if (any(k)) { total <- sum(lam[k]); value[j] <- log(total); G[k, j] <- lam[k] / total } } # before the first event the cumulative hazard is zero
    if (!covariance) return(list(value = value))
    solved <- if (s$laplace) laplace_solve(object, G) else cox_solve_cpp(s$D$data, s$rule, it$beta, it$theta, s$alpha, G); BG <- crossprod(it$jumps, G); C <- -it$V %*% BG
    V <- rbind(cbind(it$V, C), cbind(t(C), crossprod(G, solved) - crossprod(BG, C))); list(value = value, V = (V + t(V)) / 2, G = G, solved = solved)
}

# Survival probabilities (or expected numbers of events) averaged over the random effects as functions of the parameters, in the form that
# average_table() uses. The parameters are xi and the values of log Lambda, one for each time and each of the strata `used`. A category is a time.
cox_function <- function(object, data, marginal, times, type, used = NULL) {
    d <- predict.turboglmm(object, data, marginal = TRUE, design = TRUE); s <- cox_state(object); it <- object$internal; M <- model_of(object)$model; n <- nrow(d$X); p <- length(it$beta); nt <- length(it$theta); T <- length(times)
    u <- cox_new_strata(object, data); if (anyNA(u)) stop("a variable that defines the strata has missing values", call. = FALSE); if (is.null(used)) used <- sort(unique(u)); S <- length(used); col <- match(u, used); end <- min(s$last[used])
    if (any(times > end)) stop(sprintf("the longest follow-up is %s%s, and the data contain no information about later times", format(end), if (S > 1L) " in one of the strata" else ""), call. = FALSE)
    base <- cox_baseline(object, rep(used, T), rep(times, each = S)); C <- (d$X[, s$D$xnames[s$D$keep], drop = FALSE] - s$means[u, , drop = FALSE]) %*% it$B; ib <- seq_len(p); it2 <- p + seq_len(nt); il <- function(j) p + nt + (j - 1L) * S + seq_len(S)
    spread <- function(theta) { v <- numeric(n); if (marginal && nt) { Sg <- term_cov(M, theta); for (i in seq_along(M$terms)) v <- v + rowSums((d$Z[[i]] %*% Sg[[i]]) * d$Z[[i]]) }; pmax(v, 0) }
    # The integral over the normal distribution is a sum over equally spaced points. For this smooth function, its error is below 1e-10 if the step is at most 0.3 on the scale of l.
    h <- 0.3 / min(max(1, sqrt(spread(it$theta))), 10); x <- h * seq(-ceiling(8.5 / h), ceiling(8.5 / h)); w <- stats::dnorm(x) * h
    f <- function(v, order) {
        eta <- d$off + (if (p) as.numeric(C %*% v[ib]) else 0); vz <- spread(v[it2]); sd <- sqrt(vz)
        out <- matrix(0, n, T); for (j in seq_len(T)) { l <- eta + v[il(j)][col]; out[, j] <- if (type == "events") exp(l + vz / 2) else if (!any(sd > 0)) survival_at(l, order) else { a <- 0; for (g in seq_along(x)) a <- a + w[g] * survival_at(l + sd * x[g], order); a } }
        out
    }
    product <- function(A, j) { out <- matrix(0, nrow(A), p + T * S); if (p) out[, ib] <- as.matrix(A %*% C); by <- rowsum(t(A), col, reorder = TRUE); out[, p + (j - 1L) * S + as.integer(rownames(by))] <- t(by); out }
    rows <- function(j) { out <- matrix(0, n, p + T * S); if (p) out[, ib] <- C; out[cbind(seq_len(n), p + (j - 1L) * S + col)] <- 1; out }
    list(mean = function(v) f(v, 0L), slope = function(v) f(v, 1L), product = product, rows = rows, cond = c(rep(TRUE, p), rep(FALSE, nt), rep(TRUE, T * S)), par = c(it$beta, it$theta, base$value), V = base$V, times = times)
}
# exp(-exp(l)) and its derivative with respect to l
survival_at <- function(l, order) if (order) -exp(l - exp(l)) else exp(-exp(l))

# Rows that represent the persons in averages over the data of the fit: the first row of each person.
cox_persons <- function(object, data) {
    r <- cox_state(object)$r; v <- intersect(unique(unlist(lapply(c(list(object$spec$fixed), object$spec$strata, lapply(object$spec$bars, `[[`, "lhs")), all.vars))), names(data))
    if (is.null(object$frame[["(id)"]]) && any(is.finite(r$start) & r$start > 0)) message("each row is counted as one person, because the persons were not identified by the argument 'id' of turboglmm()")
    if (any(!r$first)) { i <- match(r$person, r$person[r$first]); change <- vapply(v, function(k) { x <- data[[k]]; NROW(x) == length(i) && is.null(dim(x)) && any(x != x[r$first][i], na.rm = TRUE) }, TRUE)
        if (any(change)) message(sprintf("%s over time for some persons. The averages use the values in the first row of each person", if (sum(change) > 1L) paste(paste0("'", v[change], "'", collapse = ", "), "change") else paste0("'", v[change], "' changes"))) }
    which(r$first & cox_weights(object) > 0)
}

predict_cox <- function(object, newdata, type, times, re.form, se.fit, allow.new.levels, marginal, interval, level) {
    if (!type %in% c("link", "survival", "events")) stop(sprintf("type = \"%s\" is not available for Cox models. Use \"link\" for the logarithm of the hazard ratio, \"survival\" for the probability of no event up to the times in 'times', or \"events\" for the expected number of recurrent events", type), call. = FALSE)
    if (interval == "prediction") stop("prediction intervals are not available for Cox models", call. = FALSE)
    if (type == "link") { if (!is.null(times)) stop("'times' is used only with type = \"survival\" or \"events\"; the hazard ratio does not depend on time", call. = FALSE); if (isTRUE(marginal)) stop("marginal predictions are available for type \"survival\" and \"events\"", call. = FALSE); times <- 0 } else times <- check_times(object, times, type)
    d <- predict.turboglmm(object, newdata, re.form = re.form, allow.new.levels = allow.new.levels, marginal = marginal, design = TRUE); s <- cox_state(object); it <- object$internal; M <- model_of(object)$model; n <- nrow(d$X); T <- length(times); p <- length(it$beta); nt <- length(it$theta); in_sample <- is.null(newdata)
    rn <- if (in_sample) rownames(object$frame) else rownames(as.data.frame(newdata)); want <- se.fit || interval != "none"; u <- if (type == "link") rep(1L, n) else if (in_sample) as.integer(s$strata) else cox_new_strata(object, as.data.frame(newdata)); q <- if (want) stats::qnorm((1 + level) / 2)
    show <- function(m) { dimnames(m) <- list(rn, if (type != "link") format(times, trim = TRUE)); if (T == 1L) m <- stats::setNames(m[, 1L], rn); if (in_sample) stats::napredict(object$na.action, m) else m }
    finish <- function(fit, se, lwr, upr) {
        gone <- if (type == "link") matrix(FALSE, n, T) else outer(s$last[u], times, `<`); if (any(gone, na.rm = TRUE)) warning(sprintf("the longest follow-up is %s%s, and predictions for later times are missing", format(min(s$last[u], na.rm = TRUE)), if (nlevels(s$strata) > 1L) " in one of the strata" else ""), call. = FALSE)
        fit[gone] <- NA; if (!want) return(show(fit)); se[gone] <- lwr[gone] <- upr[gone] <- NA; if (interval == "none") return(list(fit = show(fit), se.fit = show(se)))
        if (T == 1L) m <- cbind(fit = fit[, 1L], lwr = lwr[, 1L], upr = upr[, 1L]) else m <- data.frame(row = rep(rn, T), time = rep(times, each = n), fit = as.numeric(fit), lwr = as.numeric(lwr), upr = as.numeric(upr)); if (T == 1L) { rownames(m) <- rn; if (in_sample) m <- stats::napredict(object$na.action, m) }
        if (se.fit) list(fit = m, se.fit = show(se)) else m
    }
    ok <- names(object$coefficients)[!is.na(object$coefficients)]; Xb <- d$X[, ok, drop = FALSE]
    if (isTRUE(marginal)) {
        good <- !is.na(u) & stats::complete.cases(Xb); if (!any(good)) stop("no row of 'newdata' is complete", call. = FALSE); within <- times <= min(s$last[u[good]]) # later times are missing for some rows
        data <- if (in_sample) model_data(object) else as.data.frame(newdata); fit <- se <- matrix(NA_real_, n, T)
        for (k in unique(u[good])) { i <- which(good & u == k); j <- which(times <= s$last[k]); if (!length(j)) next; f <- cox_function(object, data[i, , drop = FALSE], TRUE, times[j], type); fit[i, j] <- f$mean(f$par)
            if (want) { a <- which(f$cond); b <- which(!f$cond); sl <- f$slope(f$par); Jt <- if (length(b)) num_jacobian(function(x) as.numeric(f$mean(replace(f$par, b, x))), f$par[b]); for (l in seq_along(j)) { g <- matrix(0, length(i), length(f$par)); g[, a] <- sl[, l] * f$rows(l); if (length(b)) g[, b] <- Jt[(l - 1L) * length(i) + seq_along(i), ]; se[i, j[l]] <- sqrt(pmax(rowSums((g %*% f$V) * g), 0)) } } }
        if (!want) return(finish(fit)); lim <- mean_limits(if (type == "events") "poisson" else "binomial", fit, se, stats::qt((1 + level) / 2, effect_df(object, NULL))); return(finish(fit, se, matrix(lim[[1L]], n), matrix(lim[[2L]], n)))
    }
    re <- numeric(n); random <- nt > 0L && is.null(re.form); if (random) for (i in seq_along(M$terms)) { b <- object$ranef[[i]][d$lev[[i]], , drop = FALSE]; b[is.na(b)] <- 0; re <- re + rowSums(d$Z[[i]] * b) }
    eta <- d$off + (if (length(ok)) as.numeric(Xb %*% object$coefficients[ok]) else 0) + re; to <- function(l) switch(type, link = l, survival = exp(-exp(l)), events = exp(l))
    if (type == "link") l <- matrix(eta, n) else { l <- matrix(NA_real_, n, T); lj <- object$cox$log.jump; js <- as.integer(object$cox$stratum); for (k in unique(u[!is.na(u)])) for (j in seq_len(T)) { i <- which(u == k); a <- js == k & object$cox$time <= times[j]; l[i, j] <- eta[i] + if (any(a)) log(sum(exp(lj[a]))) else -Inf } }
    if (!want) return(finish(to(l)))
    v <- cox_variance(object, Xb, d, u, times, type, random); se <- sqrt(pmax(v, 0)); se[l == -Inf] <- 0
    if (!random) q <- stats::qt((1 + level) / 2, if (length(ok)) coef_df(object, Xb) else Inf); a <- to(l - q * se); b <- to(l + q * se); slope <- switch(type, link = 1 + 0 * l, survival = exp(l - exp(l)), events = exp(l)); slope[l == -Inf] <- 0; finish(to(l), se * slope, pmin(a, b), pmax(a, b))
}

# Variance of l (or of the log hazard without the baseline) for each row and time. With random effects, l also depends on xi and alpha through the predicted
# random effect L E(u | data), and the conditional variance of the random effect is added.
cox_variance <- function(object, Xb, d, u, times, type, random) {
    s <- cox_state(object); it <- object$internal; M <- model_of(object)$model; n <- nrow(Xb); T <- length(times); p <- length(it$beta); nt <- length(it$theta); P <- p + nt; out <- matrix(NA_real_, n, T); link <- type == "link"
    good <- !is.na(u) & stats::complete.cases(Xb); Cx <- matrix(0, n, P); if (p) Cx[, seq_len(p)] <- (if (link) Xb else Xb - s$means[u, , drop = FALSE]) %*% it$B; used <- sort(unique(u[good])); S <- length(used); col <- match(u, used)
    base <- if (!link) cox_baseline(object, rep(used, T), rep(times, each = S)); BG <- if (!link) crossprod(it$jumps, base$G); GG <- if (!link) crossprod(base$G, base$solved)
    quad <- function(c) rowSums((c %*% it$V) * c)
    if (!random) { for (j in seq_len(T)) if (link) out[good, j] <- quad(Cx)[good] else { k <- (j - 1L) * S + col[good]; out[good, j] <- diag(GG)[k] + quad(Cx[good, , drop = FALSE] - t(BG)[k, , drop = FALSE]) }; return(out) }
    if (s$laplace) return(laplace_variance(object, Cx, d, good, times, link, base, BG, GG, col, S))
    f <- M$factors[[1L]]; Z <- do.call(cbind, lapply(f$terms, function(i) d$Z[[i]] %*% M$terms[[i]]$A)); el <- s$D$data$elements + 1L; L <- matrix(0, s$K, s$K); L[el] <- it$theta; lev <- d$lev[[f$terms[1L]]]; good <- good & stats::complete.cases(Z)
    new <- good & is.na(lev); if (any(new)) { add <- rowSums((Z %*% L)^2); a <- cox_variance(object, Xb, d, u, times, type, FALSE); out[new, ] <- a[new, ] + add[new] }
    known <- which(good & !is.na(lev)); groups <- unique(lev[known]); rule <- cox_rule(max(object$nAGQ, c(25L, 15L, 11L)[s$K]), s$K)
    for (part in split(groups, ceiling(seq_along(groups) / 200))) {
        w <- cox_groups_cpp(s$D$data, rule, it$beta, it$theta, s$alpha, part - 1L)
        # The estimates maximize the likelihood of the rule of the fit. With very large variances, the information for the jumps may not be positive definite with a finer rule.
        if (anyNA(unlist(lapply(w, `[[`, "solved")))) w <- cox_groups_cpp(s$D$data, cox_rule(object$nAGQ, s$K), it$beta, it$theta, s$alpha, part - 1L)
        for (h in seq_along(part)) { i <- known[lev[known] == part[h]]; o <- w[[h]]; zl <- Z[i, , drop = FALSE] %*% L; cx <- Cx[i, , drop = FALSE] + zl %*% o$d_xi; cx[, p + seq_len(nt)] <- cx[, p + seq_len(nt)] + Z[i, el[, 1L], drop = FALSE] * rep(o$mean[el[, 2L]], each = length(i))
            BD <- crossprod(it$jumps, o$d_alpha); cx <- cx - zl %*% t(BD); own <- rowSums((zl %*% o$cov) * zl) + rowSums((zl %*% crossprod(o$d_alpha, o$solved)) * zl)
            if (link) out[i, 1L] <- own + quad(cx) else { cross <- crossprod(o$solved, base$G); for (j in seq_len(T)) { k <- (j - 1L) * S + col[i]; out[i, j] <- own + 2 * rowSums(zl * t(cross)[k, , drop = FALSE]) + diag(GG)[k] + quad(cx - t(BG)[k, , drop = FALSE]) } } }
    }
    out
}
