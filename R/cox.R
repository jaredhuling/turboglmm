# Input of Cox models: the response, late entry, tied times, and strata.
# Each row covers the time from `start` to `stop`. A right-censored response starts at -Inf. With this convention,
# several rows for one person, late entry, and stratified baselines need the same two sums over the jumps.

cox_response <- function(y, id = NULL, entry = NULL, random = TRUE) {
    if (!requireNamespace("survival", quietly = TRUE)) stop("Cox models need the survival package", call. = FALSE)
    type <- attr(y, "type")
    if (type %in% c("mright", "mcounting")) stop("the status has more than two states. Fit one model for each type of event, in which the other types are treated as censored, for example Surv(time, status == \"relapse\"). The hazard ratios then refer to the hazard of that event among persons who are still event-free", call. = FALSE)
    if (!type %in% c("right", "counting")) stop(sprintf("%s-censored times are not available; use Surv(time, status) or Surv(start, stop, status)", type), call. = FALSE)
    y <- survival::aeqSurv(y) # times that differ only by rounding error are tied, as in coxph()
    m <- unclass(y); n <- nrow(m); start <- if (type == "counting") m[, "start"] else rep(-Inf, n); stop <- m[, if (type == "counting") "stop" else "time"]; event <- as.integer(m[, "status"])
    if (any(!is.finite(stop))) stop("the times must be finite", call. = FALSE)
    if (!sum(event)) stop("there are no events in the rows used, so hazards cannot be compared", call. = FALSE)
    if (!is.null(entry)) entry <- match.arg(entry, c("from_entry", "from_zero"))
    person <- if (is.null(id)) seq_len(n) else { if (length(id) != n || anyNA(id)) stop("'id' must have one value for each row, without missing values", call. = FALSE); match(id, unique(id)) }
    o <- order(person, start, stop); same <- c(FALSE, diff(person[o]) == 0L)
    if (any(bad <- same & c(FALSE, start[o][-1L] < stop[o][-n]))) stop(sprintf("the rows of person %s overlap in time (id = %s)", person[o][which(bad)[1L]], format(id[o][which(bad)[1L]])), call. = FALSE)
    first <- logical(n); first[o] <- !same; late <- first & is.finite(start) & start > 0
    if (any(late) && !random) entry <- "from_entry" # without random effects, the two likelihoods are equal
    if (any(late) && is.null(entry)) stop(late_entry_text(sum(late), max(person), is.null(id)), call. = FALSE)
    list(start = unname(start), stop = unname(stop), event = event, person = person, first = first, late = late, entry = if (any(late)) entry, persons = max(person), recurrent = any(tabulate(person[event == 1L]) > 1L))
}
late_entry_text <- function(late, persons, no_id) paste0(
    if (no_id) sprintf("%d rows start after time zero. If persons have several rows, identify them with the argument 'id'. Otherwise, these persons entered late, and ", late)
    else sprintf("%d of %d persons are first observed after time zero, and ", late, persons),
    "the correct likelihood depends on what the random effect describes. If it affects the hazard from time zero and only persons without an event could enter, the likelihood must account for this selection (entry = \"from_zero\"). ",
    "Use entry = \"from_entry\" if it acts only after entry, such as the effect of a clinic to which patients are referred, or if persons could enter regardless of earlier events, as in many studies of recurrent events")

# For random effects that act from time zero, the hazard before entry must be estimated from persons who are observed during this time.
check_from_zero <- function(r, strata, w) {
    use <- w > 0
    for (k in levels(strata)) {
        i <- which(strata == k & use); l <- i[r$late[i]]; if (!length(l)) next; at <- stats::median(r$start[l]); start <- min(r$start[i]); place <- if (nlevels(strata) > 1L) sprintf(" in stratum %s", k) else ""
        if (start > 0.05 * at) stop(sprintf("nobody is observed before time %s%s, so the hazard before this time and its effect on the selection of persons cannot be estimated. With entry = \"from_zero\", some persons must be observed from about time zero. If the time scale has another origin, such as the date of birth, consider whether the random effects act only from entry", format(start), place), call. = FALSE)
        d <- sum(r$event[i] == 1L & r$stop[i] <= at); if (d < 10L) warning(sprintf("only %d event%s observed before %s, the median entry time of the persons who entered late%s. The hazard before entry, on which the correction for the selection depends, is therefore estimated imprecisely", d, if (d == 1L) " was" else "s were", format(at), place), call. = FALSE)
    }
}

# Jumps of the baseline hazard: one for each event time and stratum with Breslow's treatment of ties, and d for d tied
# events with Efron's. `time` numbers the event times over all strata. For a row, `to` and `from` are the numbers of event times up to
# its stop and its start, counted from the first stratum. The strata do not interact, because the sums below are differences within a stratum.
cox_jumps <- function(r, strata = NULL, ties = c("efron", "breslow"), weights = rep(1, length(r$stop))) {
    ties <- match.arg(ties); n <- length(r$stop); s <- if (is.null(strata)) rep(1L, n) else as.integer(factor(strata)); if (length(s) != n || anyNA(s)) stop("the strata have missing values", call. = FALSE)
    to <- from <- integer(n); tau <- block <- d <- m <- NULL; before <- 0L
    for (k in seq_len(max(s))) { i <- which(s == k); e <- i[r$event[i] == 1L & weights[i] > 0]; u <- sort(unique(r$stop[e]))
        to[i] <- before + findInterval(r$stop[i], u); from[i] <- before + findInterval(r$start[i], u); before <- before + length(u)
        tau <- c(tau, u); block <- c(block, rep(k, length(u))); j <- factor(match(r$stop[e], u), seq_along(u)); m <- c(m, tabulate(j, length(u))); d <- c(d, as.numeric(rowsum(weights[e], j, reorder = TRUE))) }
    if (ties == "efron") { time <- rep(seq_along(tau), m); share <- 1 - (sequence(m) - 1) / m[time]; count <- (d / m)[time] } # count: weight of the events that belong to a jump
    else { time <- seq_along(tau); share <- rep(1, length(tau)); count <- d }
    list(to = to, from = from, event = r$event == 1L & weights > 0, time = time, share = share, count = count, at = tau[time], stratum = block[time], times = length(tau), ties = ties)
}
# Exposure of each row to the jumps, sum over k of c[r, k] x[k], and the transposed operation, sum over r of c[r, k] v[r].
# c[r, k] is 1 if row r is at risk at jump k, `share` if the row has its event at that time, and 0 otherwise.
cox_exposure <- function(J, x) {
    by <- function(v) as.numeric(rowsum(v, factor(J$time, seq_len(J$times)), reorder = TRUE)); full <- c(0, cumsum(by(x))); part <- by(x * J$share)
    up <- full[J$to + 1L]; e <- J$event; up[e] <- full[J$to[e]] + part[J$to[e]]; up - full[J$from + 1L]
}
cox_risk <- function(J, v) {
    at <- function(i, w) { a <- numeric(J$times + 1L); if (length(i)) { s <- rowsum(w, i); a[as.integer(rownames(s)) + 1L] <- s }; a } # position k + 1 holds rows whose risk ends after event time k
    e <- J$event; full <- at(J$to[!e], v[!e]) + at(J$to[e] - 1L, v[e]) - at(J$from, v); part <- at(J$to[e], v[e])[-1L]
    s <- rev(cumsum(rev(full)))[-1L]; s[J$time] + J$share * part[J$time]
}

# ---- models -----------------------------------------------------------------------------

# Is the response a survival time? The formula can use Surv() without the survival package being attached.
survival_formula <- function(formula, data) {
    if (!inherits(formula, "formula") || length(formula) != 3L) return(NULL)
    lhs <- formula[[2L]]; calls <- "Surv" %in% all.names(lhs); if (!calls && !is.name(lhs)) return(NULL)
    if (calls && !exists("Surv", environment(formula), mode = "function")) {
        if (!requireNamespace("survival", quietly = TRUE)) stop("Cox models need the survival package", call. = FALSE)
        e <- new.env(parent = environment(formula)); e$Surv <- survival::Surv; environment(formula) <- e
    }
    y <- tryCatch(eval(lhs, if (is.environment(data)) NULL else data, if (is.environment(data)) data else environment(formula)), error = function(e) NULL)
    if (inherits(y, "Surv") || calls && !is.name(lhs) && is.null(y)) formula # an error in Surv() is reported by model.frame()
}
no_cox <- function(what) stop(what, " is not available for Cox models", call. = FALSE)

# Takes strata() out of the fixed effects. Its arguments are evaluated in the model frame.
split_strata <- function(fixed) {
    tt <- stats::terms(fixed); lab <- attr(tt, "term.labels"); e <- lapply(lab, str2lang); is <- function(x, f) is.call(x) && (identical(x[[1L]], as.name(f)) || identical(x[[1L]], call("::", quote(survival), as.name(f))))
    has <- function(x, f) is.call(x) && (is(x, f) || any(vapply(as.list(x)[-1L], has, TRUE, f)))
    for (f in c("cluster", "frailty", "tt")) if (any(vapply(e, has, TRUE, f))) stop(switch(f, cluster = "cluster() is not a term of a mixed model; a random effect such as (1 | id) describes the dependence within clusters", frailty = "use a random effect such as (1 | id) instead of frailty()", tt = "tt() is not available; divide the time of each person into rows with Surv(start, stop, status)"), call. = FALSE)
    s <- vapply(e, is, TRUE, "strata"); if (any(vapply(e[!s], has, TRUE, "strata"))) stop("interactions with strata() are not available; add the stratum variable to the interaction as a factor", call. = FALSE)
    vars <- unlist(lapply(e[s], function(x) { a <- as.list(x)[-1L]; if (!is.null(names(a)) && any(nzchar(names(a)))) stop("strata() can have only variables as arguments", call. = FALSE); a }), recursive = FALSE)
    if (attr(tt, "intercept") == 0L) fixed <- stats::update(fixed, ~ . + 1) # the baseline hazard takes the place of the intercept
    list(fixed = without_terms(fixed, lab[s]), strata = vars)
}
cox_strata <- function(vars, frame, env) {
    if (!length(vars)) return(factor(rep("all", nrow(frame))))
    f <- lapply(vars, function(e) as.factor(eval(e, frame, env))); if (length(f) == 1L) droplevels(f[[1L]]) else interaction(f, sep = ", ", drop = TRUE, lex.order = TRUE)
}

# The model with the event indicator as a Poisson response. Given the jumps of the baseline hazard, a Cox model is a Poisson model with one row for each row of
# the data and the logarithm of the cumulative hazard as an offset, so the designs and the random-effects terms have the same structure.
cox_build <- function(spec, frame) {
    f <- frame; f[[1L]] <- as.numeric(unclass(frame[[1L]])[, "status"]); f[["(weights)"]] <- NULL; s <- spec; s$family <- resolve_family(stats::poisson(), baseenv()); M <- build_model(s, f)
    M$fx$X <- dense_x(M$fx$X); if (!is.null(w <- stats::model.weights(frame))) M$resp$wt <- as.numeric(w); M$cox <- TRUE; M
}

turboglmm_cox <- function(cl, formula, data, contrasts, nAGQ, entry, control, env, REML = NULL, cov = NULL) {
    sm <- extract_smooths(formula); if (length(sm$smooths)) no_cox("a smooth term")
    pf <- parse_formula(sm$fixed); if (is.data.frame(data)) pf <- expand_dot(pf, data); st <- split_strata(pf$fixed); pf$fixed <- st$fixed
    if (length(mats <- matrix_terms(pf$fixed, data))) stop("Cox models do not accept a matrix from the Matrix package. Use an ordinary matrix, for example ", names(mats)[1L], " <- as.matrix(", names(mats)[1L], ")", call. = FALSE)
    if (any(vapply(pf$bars, function(b) is_mm(b$group), TRUE))) no_cox("mm()")
    mfc <- cl[c(1L, match(c("data", "subset", "weights", "offset", "na.action", "id"), names(cl), 0L))]; mfc[[1L]] <- quote(stats::model.frame)
    mfc$formula <- frame_formula(pf$fixed, pf$bars, lapply(st$strata, function(e) call("~", e)), data); frame <- complete_frame(mfc, env, is.null(cl$na.action) && is.null(attr(data, "na.action")))
    if (nrow(frame) == 0L) stop("no complete observations", call. = FALSE)
    spec <- list(fixed = pf$fixed, bars = pf$bars, dispformula = ~ 1, zi_fixed = NULL, disp_fixed = ~ 1, contrasts = contrasts, smooths = list(), prior = check_prior(NULL), family = structure(list(family = "cox", link = "log", linkfun = log, linkinv = exp), class = "family"), sparse = control$sparse_x, strata = st$strata, entry = entry, cov = check_cov(cov, pf$bars))
    fit_cox(spec, frame, cl, formula, nAGQ, control, REML)
}

# REML = NULL uses the restricted likelihood unless it needs too much computing time.
fit_cox <- function(spec, frame, cl, formula, nAGQ, control, REML = NULL) {
    if (!is.null(REML) && !(is.logical(REML) && length(REML) == 1L && !is.na(REML))) stop("'REML' must be TRUE or FALSE", call. = FALSE)
    w <- stats::model.weights(frame); if (is.null(w)) w <- rep(1, nrow(frame)); if (!is.numeric(w) || any(w < 0) || !any(w > 0)) stop("'weights' must be nonnegative numbers", call. = FALSE)
    r <- cox_response(frame[[1L]], frame[["(id)"]], spec$entry, length(spec$bars) > 0L); if (identical(r$entry, "from_zero") && !length(spec$bars)) r$entry <- NULL
    strata <- cox_strata(spec$strata, frame, environment(formula)); J <- cox_jumps(r, strata, control$ties, w); if (!J$times) stop("all events have a weight of zero", call. = FALSE)
    M <- cox_build(spec, frame); n <- nrow(frame)
    for (t in M$terms) if (is_position(t) || !t$known && !t$type %in% c("us", "diag")) stop(sprintf("the random-effects term for '%s' has a structure that is not available for Cox models; use (1 | %s), (1 + x | %s), or diag(1 + x | %s)", t$name, t$name, t$name, t$name), call. = FALSE)
    auto <- identical(nAGQ, "auto"); if (!auto && (!is.numeric(nAGQ) || length(nAGQ) != 1L || is.na(nAGQ) || nAGQ < 1 || nAGQ != round(nAGQ) || nAGQ %in% 2:4)) stop("for a Cox model, 'nAGQ' must be \"auto\", 1 for the Laplace approximation, or a whole number of at least 5 for adaptive quadrature", call. = FALSE)
    several <- length(M$factors) > 1L; many <- length(M$factors) == 1L && M$factors[[1L]]$K > 3L
    if (!auto && nAGQ > 1 && (several || many)) stop("quadrature is available for one grouping factor with at most 3 random coefficients; use the Laplace approximation (nAGQ = 1)", call. = FALSE)
    laplace <- length(M$factors) > 0L && (several || many || !auto && nAGQ == 1)
    if (identical(r$entry, "from_zero")) { if (laplace) stop("entry = \"from_zero\" needs adaptive quadrature. It is available for models with one grouping factor and at most 3 random coefficients, without the argument 'cov' and with nAGQ = \"auto\" or at least 5", call. = FALSE); check_from_zero(r, strata, w) }
    for (f in M$factors) {
        g <- M$terms[[f$terms[1L]]]; some <- unique(term_index(g)[r$event == 1L & w > 0])
        if (length(some) < 2L) stop(sprintf("only one level of '%s' has events, so the variation between its levels cannot be estimated", g$name), call. = FALSE)
    }
    D <- cox_design(M, J, strata, w, laplace, if (identical(r$entry, "from_zero")) r$late); old <- if (is.null(control$threads)) NULL else set_threads_cpp(cap_threads(control$threads)); if (!is.null(old)) on.exit(set_threads_cpp(old), add = TRUE)
    z <- if (laplace) cox_laplace(D, M, !isFALSE(REML), control) else cox_estimate(D, if (auto) NULL else as.integer(nAGQ), control)
    if (!laplace && length(z$theta) && !isFALSE(REML) && z$converged) {
        a <- cox_restrict(D, z, if (auto) NULL else z$Q, control)
        why <- if (is.null(a)) "the restricted likelihood could not be maximized" else if (isTRUE(a$too_large)) sprintf("the restricted likelihood is not computed for more than %s events and groups", format(cox_limit, big.mark = ",")) else
            if (isTRUE(a$unbounded)) "the restricted likelihood has no maximum, because there are too few groups or events for the variances of this model"
        if (is.null(why)) z <- a else z$ml_reason <- why
    }
    if (!z$converged) warning("the fit did not converge; see check_fit()", call. = FALSE)
    out <- cox_result(M, spec, frame, cl, formula, control, r, J, strata, w, D, z)
    v <- infinite_hazard(out); if (length(v)) warning(infinite_text(v, out), call. = FALSE) # the restricted likelihood does not exist either
    else if (length(z$ml_reason) && (laplace || isTRUE(REML) || !isTRUE(a$too_large))) message(z$ml_reason, ". The model was fitted by maximum likelihood")
    out
}
# Coefficients whose standard error exceeds 10 for a difference of one standard deviation of the covariate within the strata: the likelihood increases without a limit.
infinite_hazard <- function(object) {
    b <- object$coefficients; ok <- names(b)[!is.na(b)]; if (!length(ok)) return(character()); X <- model_of(object)$model$fx$X[, ok, drop = FALSE]; s <- cox_strata(object$spec$strata, object$frame, environment(object$formula))
    sd <- apply(X, 2L, function(x) sqrt(mean((x - stats::ave(x, s))^2))); ok[which(sqrt(diag(object$vcov)) * sd > 10)]
}
infinite_text <- function(v, object) {
    X <- model_of(object)$model$fx$X; e <- cox_response(object$frame[[1L]], object$frame[["(id)"]], object$spec$entry, length(object$spec$bars) > 0L)$event == 1L
    none <- unlist(lapply(v, function(k) { x <- X[, k]; u <- unique(x); if (length(u) == 2L) { a <- u[!u %in% x[e]]; if (length(a) == 1L) sprintf("no events occurred in the rows with %s = %s", k, format(a)) } }))
    sprintf("the maximum likelihood estimate of %s seems to be infinite%s. The estimate, its standard error, and its test are not meaningful", paste0("'", v, "'", collapse = ", "),
            if (length(none)) paste0(", because ", paste(none, collapse = " and ")) else ", which occurs if there are no events for some values of a covariate")
}

# Data for the compiled code, with the rows sorted by group. The covariates are centered within the strata and orthogonalized. A linear combination that is
# constant within each stratum is part of the baseline hazard, so its coefficient cannot be estimated.
# `late` marks the first rows of persons who entered late, if the random effects act from time zero. These rows are then observed from time zero, and `before` contains their time until entry.
cox_design <- function(M, J, strata, w, laplace = FALSE, late = NULL) {
    X <- M$fx$X; X <- X[, colnames(X) != "(Intercept)", drop = FALSE]; n <- length(w); s <- as.integer(strata); C <- X
    if (ncol(X)) { total <- pmax(as.numeric(rowsum(w, s, reorder = TRUE)), 1e-300); center <- rowsum(w * X, s, reorder = TRUE) / total; C <- X - center[s, , drop = FALSE]; big <- apply(abs(X), 2L, max); C[, apply(abs(C), 2L, max) <= 1e-10 * big] <- 0 }
    ox <- orthogonalize(unname(C), if (any(w == 0)) w > 0); f <- if (length(M$factors) && !laplace) M$factors[[1L]]; g <- if (is.null(f)) rep(1L, n) else f$lev; o <- order(g)
    if (is.null(f)) { Z <- matrix(0, n, 1L); el <- matrix(0L, 0L, 2L); start <- numeric() }
    else {
        Z <- do.call(cbind, lapply(f$terms, function(i) M$terms[[i]]$Z %*% M$terms[[i]]$A)); k0 <- 0L; el <- NULL
        for (i in f$terms) { k <- M$terms[[i]]$k; e <- if (M$terms[[i]]$type == "diag") cbind(seq_len(k), seq_len(k)) else which(lower.tri(diag(k), TRUE), arr.ind = TRUE); el <- rbind(el, unname(e) + k0 - 1L); k0 <- k0 + k }
        start <- ifelse(el[, 1L] == el[, 2L], 0.5, 0)
    }
    storage.mode(el) <- "integer"; times <- as.integer(c(0L, cumsum(tabulate(J$time, J$times))))
    from <- J$from[o]; before <- NULL
    if (any(late)) {
        l <- which(late[o] & w[o] > 0); zero <- as.integer(match(s, J$stratum[match(seq_len(J$times), J$time)]) - 1L); zero[is.na(zero)] <- J$from[is.na(zero)]; zero <- zero[o] # the number of event times in the earlier strata
        before <- list(X = unname(ox$X)[o, , drop = FALSE][l, , drop = FALSE], Z = unname(Z)[o, , drop = FALSE][l, , drop = FALSE], offset = M$offset[o][l], wt = as.numeric(w)[o][l], event = integer(length(l)), to = from[l], from = zero[l], group = as.integer(c(0L, cumsum(tabulate(g[o][l], max(g))))), rows = l); from[l] <- zero[l]
    }
    list(data = list(X = unname(ox$X)[o, , drop = FALSE], Z = unname(Z)[o, , drop = FALSE], offset = M$offset[o], wt = as.numeric(w)[o], event = as.integer(J$event)[o], to = J$to[o], from = from, group = as.integer(c(0L, cumsum(tabulate(g, max(g))))),
                     jump = times, share = as.numeric(J$share), count = as.numeric(J$count), elements = el, before = before), from = J$from[o], terms = if (laplace) laplace_terms(M), B = ox$B, keep = ox$keep, xnames = colnames(X), order = o, start = start)
}
# Gauss-Hermite rule for r random effects.
cox_rule <- function(Q, r) {
    gh <- gauss_hermite(Q); id <- as.matrix(expand.grid(rep(list(seq_len(Q)), r))); lw <- log(gh$weight)
    list(nodes = t(matrix(gh$node[id], ncol = r)), log_weights = rowSums(matrix(lw[id], ncol = r)))
}
# Maximum likelihood. The estimates without random effects are the starting values. The number of nodes is increased until four more nodes would change each estimate by at most
# about 1% of its standard error: the Newton decrement g' I^-1 g / 2 at the estimates is the loss of log likelihood, and a loss of delta moves each estimate by at most sqrt(2 delta) standard errors.
cox_estimate <- function(D, Q, control) {
    d <- D$data; p <- ncol(d$X); one <- list(nodes = matrix(0, 1L, 1L), log_weights = 0); plain <- d; plain$Z <- matrix(0, nrow(d$X), 1L); plain$elements <- matrix(0L, 0L, 2L); plain$group <- c(0L, nrow(d$X)); plain$from <- D$from; plain$before <- NULL # without random effects, the two likelihoods are equal
    a0 <- log(d$count / cox_risk(cox_index(plain), d$wt * exp(d$offset))); s <- cox_fit_cpp(plain, one, numeric(p), numeric(), a0, control$maxit); if (!isTRUE(s$converged) && !is.finite(s$loglik)) stop("the likelihood could not be evaluated at the starting values", call. = FALSE)
    if (!length(D$start)) return(c(s, list(Q = 1L, rule = one, start_loglik = s$loglik)))
    r <- ncol(d$Z); choices <- if (is.null(Q)) list(c(11L, 15L, 21L, 31L, 41L), c(9L, 13L, 17L, 21L), c(7L, 11L, 15L))[[r]] else Q; b <- s; theta <- D$start
    run <- function(rule, b, theta) {
        f <- cox_fit_cpp(d, rule, b$beta, theta, b$alpha, control$maxit)
        # A variance of zero is a stationary point, because the likelihood does not depend on the sign of the standard deviation. Without negative definite curvature it is not a maximum.
        if (!isTRUE(f$converged) || !isTRUE(f$positive)) for (k in c(0.15, 1, 2)) { g <- cox_fit_cpp(d, rule, s$beta, D$start * 2 * k, s$alpha, control$maxit); if (isTRUE(g$converged) && (!isTRUE(f$converged) || g$loglik > f$loglik + 1e-8)) f <- g; if (isTRUE(f$converged) && isTRUE(f$positive)) break }
        f
    }
    for (i in seq_along(choices)) {
        rule <- cox_rule(choices[i], r); f <- run(rule, b, theta); if (!is.finite(f$loglik)) stop("the likelihood could not be evaluated", call. = FALSE)
        if (length(choices) == 1L || i == length(choices)) break
        e <- cox_derivatives_cpp(d, cox_rule(choices[i] + 4L, r), f$beta, f$theta, f$alpha, FALSE); loss <- if (isTRUE(e$ok)) sum(e$score * (safe_inverse(e$information) %*% e$score)) / 2 else Inf
        if (is.finite(loss) && loss < 5e-5) break
        b <- f; theta <- f$theta
    }
    c(f, list(Q = choices[i], rule = rule, start_loglik = s$loglik))
}
# Restricted maximum likelihood: the elements of the Cholesky factor maximize the likelihood after integration over the coefficients and the log jumps, by a
# Laplace approximation. The maximum likelihood estimates bias the standard deviations downward with few groups or events. The determinant that is
# needed has the order of the number of events or that of the number of groups, and it is not computed if both exceed the limit.
cox_limit <- 1000L
cox_restrict <- function(D, z, Q, control) {
    d <- D$data; r <- ncol(d$Z); nt <- length(z$theta); choices <- if (is.null(Q)) { a <- list(c(11L, 15L, 21L, 31L, 41L), c(9L, 13L, 17L, 21L), c(7L, 11L, 15L))[[r]]; a[a >= z$Q] } else Q; dia <- d$elements[, 1L] == d$elements[, 2L]
    at <- z; level <- 1L; rule <- cox_rule(choices[1L], r)
    more_nodes <- function() { if (level == length(choices)) return(FALSE); level <<- level + 1L; rule <<- cox_rule(choices[level], r); TRUE }
    value <- function(theta, gradient = TRUE, rule1 = rule) { v <- cox_restricted_cpp(d, rule1, at$beta, theta, at$alpha, min(control$maxit, 50L), cox_limit, gradient); if (gradient && !all(is.finite(as.numeric(v$gradient)))) v$value <- -Inf; v }
    first <- value(z$theta, FALSE); if (isTRUE(first$too_large)) return(list(too_large = TRUE))
    positive <- function(H) { e <- eigen(H, TRUE); v <- pmax(abs(e$values), 1e-6 * max(abs(e$values)), 1e-10); e$vectors %*% (v * t(e$vectors)) }
    # With few groups or events, the restricted likelihood can increase without a limit as a standard deviation increases. The search ends at a standard
    # deviation of 10 on the log hazard scale (the columns of Z have unit mean square), and another maximum is used if there is one.
    size <- function(theta) sqrt(max(rowsum(theta^2, d$elements[, 1L]))); unbounded <- FALSE
    # Newton's method. The curvature of the likelihood is available in closed form, and that of the determinant, which needs most of the time, is learned from
    # the changes of its gradient by symmetric rank-one updates.
    search <- function(theta) {
        f <- value(theta); while (!is.finite(f$value) && more_nodes()) f <- value(theta); if (!is.finite(f$value)) return(NULL); at <<- f; C <- matrix(0, nt, nt)
        for (i in 1:40) {
            if (size(theta) > max(10, 2 * size(z$theta))) { unbounded <<- TRUE; return(NULL) }
            H <- positive(f$information + C); s <- solve(H, f$gradient); left <- sum(s * f$gradient) / 2; if (left < 1e-9) break
            # The gradient is that of the exact likelihood, so that close to the maximum the value can decrease by the error of the quadrature.
            h <- min(1, 1 / max(abs(s))); slack <- if (left < 1e-2) 1e-2 else 1e-9; g <- value(theta + h * s)
            # for large standard deviations, the inner maximization can fail because of too few nodes
            if (!is.finite(g$value) && more_nodes()) { f <- value(theta); if (!is.finite(f$value)) return(NULL); at <<- f; C[] <- 0; next }
            failures <- 0L
            while (!(is.finite(g$value) && g$value >= f$value - slack) && h > 1e-3) { if (!is.finite(g$value) && (failures <- failures + 1L) > 4L) { h <- 0; break }; h <- h / 2; g <- value(theta + h * s, FALSE) }
            if (h <= 1e-3) break; if (!is.finite(sum(g$half)) || !any(g$half != 0)) g <- value(theta + h * s); if (!is.finite(g$value)) break
            y <- g$half - f$half - as.numeric(C %*% (h * s)); u <- sum(y * h * s); if (abs(u) > 1e-8 * sqrt(sum(y^2) * sum((h * s)^2))) C <- C + tcrossprod(y) / u
            theta <- theta + h * s; f <- g; at <<- f
        }
        # A search that ends away from a maximum has followed an increasing likelihood to standard deviations at which the quadrature fails.
        if (left > 1e-4) { if (size(theta) > 2.5) unbounded <<- TRUE; return(NULL) }
        f$theta <- theta; f$left <- left; f
    }
    # Second differences of half of the log determinant are added to the closed form.
    curvature <- function(f) {
        h <- 5e-3; half <- function(e) { v <- value(f$theta + e, FALSE); if (is.finite(v$value)) v$loglik - v$value else NA_real_ }; v0 <- f$loglik - f$value; e <- diag(h, nt); up <- apply(e, 1L, half); down <- apply(-e, 1L, half); C <- diag(up + down - 2 * v0, nt)
        for (i in seq_len(nt)) for (j in seq_len(i - 1L)) C[i, j] <- C[j, i] <- (half(e[i, ] + e[j, ]) + half(-e[i, ] - e[j, ]) - up[i] - down[i] - up[j] - down[j] + 2 * v0) / 2
        f$information + C / h^2
    }
    # As for maximum likelihood, a variance of zero is a stationary point, which is not a maximum if the curvature is not positive.
    good <- function(f) !is.null(f$H) && all(is.finite(f$H)) && min(eigen(f$H, TRUE, TRUE)$values) > 0
    run <- function(starts) { best <- NULL; endless <- 0L; for (s in starts) { u0 <- unbounded; unbounded <<- FALSE; f <- search(s); if (is.null(f)) { endless <- endless + unbounded; unbounded <<- unbounded || u0; at <<- z; if (endless == 2L && is.null(best)) break; next }; unbounded <<- u0; if (!is.null(best) && abs(f$value - best$value) < 1e-5) break; if (is.null(best) || f$value > best$value + 1e-8) { f$H <- curvature(f); best <- f }; if (good(best) && all(abs(best$theta[dia]) > 1e-3)) break }; best }
    small <- dia & abs(z$theta) < 0.1; f <- run(c(list(ifelse(small, 0.3, z$theta)), lapply(c(0.15, 1, 2), function(k) D$start * 2 * k))); if (is.null(f)) return(if (unbounded) list(unbounded = TRUE))
    while (level < length(choices)) {
        more <- cox_rule(choices[level] + 4L, r); g <- value(f$theta, rule1 = more); loss <- if (is.finite(g$value) && good(f)) sum(g$gradient * solve(f$H, g$gradient)) / 2 else if (is.finite(g$value) && any(abs(f$theta[dia]) < 1e-3)) 0 else Inf; if (loss < 5e-5) break
        more_nodes(); b <- run(list(f$theta)); if (is.null(b)) return(if (unbounded) list(unbounded = TRUE)); f <- b
    }
    left <- if (good(f)) sum(f$gradient * solve(f$H, f$gradient)) / 2 else f$left
    p <- length(f$beta); restricted <- f$value + p / 2 * log(2 * pi) + if (p) as.numeric(determinant(as.matrix(D$B[seq_len(p), , drop = FALSE]))$modulus) else 0
    c(f[c("beta", "alpha", "theta", "H", "variance", "slope", "iterations", "products")], list(loglik = restricted, converged = left < 1e-5, positive = good(f), decrement = left, Q = choices[level], rule = rule, start_loglik = z$start_loglik, REML = TRUE))
}
cox_index <- function(d) list(to = d$to, from = d$from, event = d$event == 1L, time = rep(seq_len(length(d$jump) - 1L), diff(d$jump)), share = d$share, times = length(d$jump) - 1L)

cox_result <- function(M, spec, frame, call, formula, control, r, J, strata, w, D, z) {
    d <- D$data; p <- length(z$beta); nt <- length(z$theta); n <- nrow(frame); xn <- D$xnames; f <- if (nt) M$factors[[1L]]; K <- ncol(d$Z); laplace <- isTRUE(z$laplace)
    e <- if (laplace) z$derivatives else cox_derivatives_cpp(d, z$rule, z$beta, z$theta, z$alpha, FALSE); H <- e$information; S <- if (nt) term_cov(M, z$theta) else list(); names(S) <- vapply(M$terms, `[[`, "", "name")
    singular <- vapply(seq_along(S), function(i) is_singular_term(M, i, z$theta), TRUE)
    # Parameters of a covariance matrix that is singular have no standard errors; the coefficients then have those for this matrix held fixed in the directions without variance.
    V <- if (p + nt && isTRUE(e$ok)) safe_inverse(H) else matrix(NA_real_, p + nt, p + nt); if (any(singular) && nt && p) { flat <- abs(z$theta) < 1e-4; if (any(flat)) { fr <- c(rep(TRUE, p), !flat); V[] <- 0; V[fr, fr] <- safe_inverse(H[fr, fr, drop = FALSE]) } }
    if (isTRUE(z$REML) || laplace) { # given theta, the inverse information of the coefficients; the uncertainty of theta is added
        i <- seq_len(p); j <- p + seq_len(nt); fr <- !(abs(z$theta) < 1e-4 & any(singular)); W <- matrix(0, nt, nt); if (any(fr) && !is.null(z$H)) W[fr, fr] <- safe_inverse(z$H[fr, fr, drop = FALSE])
        V <- matrix(0, p + nt, p + nt); V[j, j] <- W; if (p) { V[i, i] <- z$variance + z$slope %*% W %*% t(z$slope); V[i, j] <- z$slope %*% W; V[j, i] <- t(V[i, j]) }
        H[j, j] <- z$H + if (p) t(z$slope) %*% H[i, i, drop = FALSE] %*% z$slope else 0 }
    beta <- stats::setNames(rep(NA_real_, length(xn)), xn); beta[D$keep] <- as.numeric(D$B %*% z$beta); Tm <- cbind(D$B, matrix(0, nrow(D$B), nt)); Vb <- Tm %*% V %*% t(Tm); dimnames(Vb) <- rep(list(xn[D$keep]), 2L)
    nat <- if (nt) natural_theta(M, z$theta) else numeric(); vn <- if (nt) natural_names(M) else character(); names(nat) <- vn
    Vn <- if (nt) { Jn <- num_jacobian(function(t) natural_theta(M, t), z$theta); Jn[!is.finite(Jn)] <- 0; Jn %*% V[p + seq_len(nt), p + seq_len(nt), drop = FALSE] %*% t(Jn) } else matrix(0, 0L, 0L); dimnames(Vn) <- list(vn, vn)
    inv <- order(D$order); X <- M$fx$X[, xn, drop = FALSE]; eta <- M$offset + (if (length(D$keep)) as.numeric(X[, D$keep, drop = FALSE] %*% beta[D$keep]) else 0); re <- list(b = list(), v = list()); er <- rep(0, n)
    if (laplace) { st <- laplace_ranef(M, D, z); re <- raw_ranef(M, st); er <- st$eta }
    else mo <- cox_moments_cpp(d, if (nt) cox_rule(max(z$Q, c(25L, 15L, 11L)[K]), K) else z$rule, z$beta, z$theta, z$alpha)
    if (nt && !laplace) { L <- matrix(0, K, K); L[d$elements + 1L] <- z$theta; st <- list(u = as.numeric(mo$mean), Lambda = list(L), condvar = list(array(apply(mo$cov, 2L, function(v) L %*% matrix(v, K) %*% t(L)), c(K, K, f$m)))); re <- raw_ranef(M, st); b <- t(L %*% mo$mean); er <- rowSums(d$Z * b[f$lev[D$order], , drop = FALSE])[inv] }
    # The baseline hazard for covariates and random effects of zero. The compiled code uses covariates with means of zero in each stratum.
    center <- if (length(D$keep)) { u <- as.integer(strata); tw <- pmax(as.numeric(rowsum(w, u, reorder = TRUE)), 1e-300); as.numeric((rowsum(w * X[, D$keep, drop = FALSE], u, reorder = TRUE) / tw) %*% beta[D$keep]) } else rep(0, nlevels(strata))
    const <- sum(J$count - J$count * log(J$count)) # makes the maximum over the jumps equal to the partial likelihood if there are no random effects
    out <- list(call = call, formula = formula, family = spec$family, spec = spec, frame = frame, coefficients = beta, aux = list(), vcov = Vb, part = rep("cond", length(D$keep)), Sigma = S, singular = singular, varpar = nat, vcov_varpar = Vn,
        ranef = re$b, condvar = re$v, linear.predictors = eta + er, random_parts = list(), component = rep("cond", length(S)), loglik = z$loglik + const, npar = p + nt, nobs = n, nused = sum(w > 0), REML = isTRUE(z$REML), nAGQ = z$Q,
        groups = stats::setNames(vapply(M$terms, function(t) length(t$levels), 1L), names(S)), smooth = rep(FALSE, length(S)), curve = rep(FALSE, length(S)), types = vapply(M$terms, `[[`, "", "type"), term_names = lapply(M$terms, function(t) t$names),
        fit = list(converged = isTRUE(z$converged) && (isTRUE(z$positive) || any(singular)), remaining = z$decrement, iterations = z$iterations, products = z$products, iterative = FALSE),
        internal = list(psi = c(z$beta, z$theta), beta = z$beta, theta = z$theta, V = V, B = D$B, hessian = H, jumps = e$B, x = z$x), xterms = M$fx$terms, xlevels = M$fx$xlev, contrasts = M$fx$contrasts, control = control, dropped = setdiff(xn, xn[D$keep]), na.action = attr(frame, "na.action"),
        cox = list(time = J$at, stratum = factor(levels(strata)[J$stratum], levels(strata)), log.jump = z$alpha - center[J$stratum], ties = J$ties, persons = r$persons, events = sum(w[r$event == 1L]), entry = r$entry, late = sum(r$late), ml_reason = z$ml_reason),
        cache = list2env(list(ptr = NULL, model = M), parent = emptyenv()))
    structure(out, class = "turboglmm")
}

# ---- printing ---------------------------------------------------------------------------
print_cox_header <- function(x, tests = NULL) {
    mixed <- length(x$Sigma) > 0L
    cat(strwrap(paste0(if (mixed) "Cox mixed model" else "Cox model", if (x$REML) " fit by REML" else " fit by maximum likelihood", if (mixed) if (x$nAGQ == 1L) " (Laplace Approximation)" else sprintf(" (Adaptive Gauss-Hermite Quadrature, nAGQ = %d)", x$nAGQ), " ['turboglmm']"), exdent = 2L), sep = "\n"); if (!is.null(tests)) cat(tests, "\n", sep = "")
    cat("Formula: ", paste(deparse(x$formula), collapse = "\n"), "\n", sep = "")
    if (!is.null(d <- x$call$data) && nchar(d <- deparse1(d)) < 60L) cat("   Data: ", d, "\n", sep = "")
    if (!is.null(w <- x$call$weights)) cat("Weights: ", deparse1(w), "\n", sep = "")
    if (length(x$spec$strata)) cat("Strata: ", nlevels(x$cox$stratum), " with separate baseline hazards\n", sep = "")
    if (!is.null(x$cox$entry) && mixed) cat(sprintf("Late entry: %d of %d persons; the random effects act from %s\n", x$cox$late, x$cox$persons, if (x$cox$entry == "from_zero") "time zero" else "entry"))
    cat("\n"); if (x$REML) return(cat("REML criterion at convergence: ", format(round(-2 * x$loglik, 1L), nsmall = 1L), "\n", sep = "")); v <- c(AIC = stats::AIC(x), BIC = stats::BIC(x), logLik = x$loglik, "-2*log(L)" = -2 * x$loglik); print(noquote(formatC(v, format = "f", digits = 1L)), right = TRUE)
}
print_cox_numbers <- function(x, g) {
    m <- median_hazard_ratio(x); if (length(m)) cat(sprintf("Median hazard ratio between two levels of %s: %s (95%% CI %s)\n", rownames(m), formatC(m[, 1L], digits = 3L, format = "fg", flag = "#"), apply(m[, 2:3, drop = FALSE], 1L, function(v) if (anyNA(v)) "not available" else paste(formatC(v, digits = 3L, format = "fg", flag = "#"), collapse = " to "))), sep = "")
    f <- function(v) format(v, big.mark = ",", trim = TRUE); person <- !is.null(x$call[["id"]])
    cat(if (!length(x$Sigma)) "\n", "Number of events: ", f(x$cox$events), if (person) paste0(", persons: ", f(x$cox$persons)), ", rows: ", f(x$nused), if (length(g)) paste0(", groups:  ", paste(names(g), f(g), sep = ", ", collapse = "; ")), "\n", sep = "")
}

# For two persons with equal covariates in two randomly chosen groups, b1 - b2 ~ N(0, 2 s^2). The ratio of the higher to the lower hazard is exp|b1 - b2|, with
# median exp{2^(1/2) s q}, where q is the 0.75 quantile of the standard normal distribution. The limits are those of log(s), because the median increases with s.
median_hazard_ratio <- function(object, level = 0.95) {
    M <- model_of(object)$model; name <- names(object$Sigma); i <- which(vapply(object$term_names, identical, TRUE, "(Intercept)") & !duplicated(name) & !duplicated(name, fromLast = TRUE)); if (!length(i)) return(NULL)
    q <- stats::qnorm((1 + level) / 2); out <- lapply(i, function(k) {
        s <- log(object$Sigma[[k]][1L]) / 2; se <- if (object$singular[k]) NA else sqrt(object$vcov_varpar[M$tstart[k] + 1L, M$tstart[k] + 1L]) # an intercept has one parameter, and the natural parameters have the order of theta
        exp(sqrt(2) * stats::qnorm(0.75) * exp(s + c(0, -q, q) * se * c(0, 1, 1) + if (is.na(se)) c(0, NA, NA) else 0)) })
    matrix(unlist(out), length(i), byrow = TRUE, dimnames = list(name[i], c("estimate", "conf.low", "conf.high")))
}

# Conditions that affect the interpretation of a Cox model; see check_fit().
check_cox <- function(object) {
    out <- list(); add <- function(check, status, detail) out[[length(out) + 1L]] <<- data.frame(check = check, status = status, detail = detail); f <- object$fit; v <- infinite_hazard(object)
    if (f$converged) add("convergence", "ok", sprintf("The predicted remaining improvement in the log likelihood is %.1e.", f$remaining))
    else add("convergence", "problem", sprintf("The predicted remaining improvement in the log likelihood is %.1e, or the estimates are not a maximum. The model may have too many random effects for these data.", f$remaining))
    if (length(v)) add("coefficients", "problem", paste0(toupper(substr(z <- infinite_text(v, object), 1L, 1L)), substring(z, 2L), "."))
    if (length(object$Sigma)) {
        if (any(object$singular)) add("variance components", "note", if (length(object$varpar) == 1L) sprintf("The variance of the random effects of '%s' is estimated as zero. The estimates are valid, and they equal those of the model without random effects.", names(object$groups)[1L]) else sprintf("The covariance matrix for '%s' has less than full rank. The estimates of the fixed effects are valid.", names(object$groups)[1L]))
        else add("variance components", "ok", "All covariance matrices have full rank.")
        g <- object$groups[1L]; if (g < 5L) add("number of levels", "note", sprintf("%s has only %d levels, so its variance is estimated imprecisely; strata(%s) may be preferable.", names(g), g, names(g)))
        if (length(why <- object$cox$ml_reason)) add("likelihood", "note", paste0("The model was fitted by maximum likelihood: ", why, ".", if (!grepl("more than", why)) " The standard deviations, and the standard errors for covariates of the groups, are too small on average."))
        if (object$nAGQ == 1L) add("approximation", "ok", "The integral over the random effects was computed by the Laplace approximation. With very few events for each level, the standard deviations tend to be too small.")
        else add("quadrature", "ok", sprintf("The likelihood was computed with %d quadrature points for each random effect.", object$nAGQ))
    }
    at <- unique(data.frame(object$cox$time, object$cox$stratum)); times <- length(unique(object$cox$time)); if (times < 10L && object$cox$events > 5 * nrow(at)) add("event times", "note", sprintf("The events occurred at only %d different times. The treatment of ties is then an approximation, and a model for grouped times may be preferable: a binomial model with the link \"cloglog\", with one row for each person and interval.", times))
    structure(do.call(rbind, out), class = c("turboglmm_diagnosis", "data.frame"))
}
# Log likelihoods of Cox models are comparable if the events, their strata, and the treatment of ties are equal.
comparable_cox <- function(mods) {
    if (!all(vapply(mods, is_cox, TRUE))) stop("a Cox model can be compared only with other Cox models", call. = FALSE)
    a <- mods[[1L]]; same <- function(m) isTRUE(all.equal(a$cox[c("time", "ties", "events")], m$cox[c("time", "ties", "events")])) && identical(as.character(a$cox$stratum), as.character(m$cox$stratum)) && isTRUE(all.equal(unclass(a$frame[[1L]]), unclass(m$frame[[1L]]), check.attributes = FALSE))
    if (!all(vapply(mods, same, TRUE))) stop("the log likelihoods of these Cox models are not comparable, because the data, the strata, or the treatment of ties differ", call. = FALSE)
}
