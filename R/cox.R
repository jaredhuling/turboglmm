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
    "the correct likelihood depends on what the random effect describes. If it affects the hazard from time zero and only persons without an event could enter, the likelihood must account for this selection, which is not available yet (entry = \"from_zero\"). ",
    "Use entry = \"from_entry\" if it acts only after entry, such as the effect of a clinic to which patients are referred, or if persons could enter regardless of earlier events, as in many studies of recurrent events")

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

turboglmm_cox <- function(cl, formula, data, contrasts, nAGQ, entry, control, env) {
    sm <- extract_smooths(formula); if (length(sm$smooths)) no_cox("a smooth term")
    pf <- parse_formula(sm$fixed); if (is.data.frame(data)) pf <- expand_dot(pf, data); st <- split_strata(pf$fixed); pf$fixed <- st$fixed
    mfc <- cl[c(1L, match(c("data", "subset", "weights", "offset", "na.action", "id"), names(cl), 0L))]; mfc[[1L]] <- quote(stats::model.frame)
    mfc$formula <- frame_formula(pf$fixed, pf$bars, lapply(st$strata, function(e) call("~", e)), data); frame <- complete_frame(mfc, env, is.null(cl$na.action) && is.null(attr(data, "na.action")))
    if (nrow(frame) == 0L) stop("no complete observations", call. = FALSE)
    spec <- list(fixed = pf$fixed, bars = pf$bars, dispformula = ~ 1, zi_fixed = NULL, disp_fixed = ~ 1, contrasts = contrasts, smooths = list(), prior = check_prior(NULL), family = structure(list(family = "cox", link = "log", linkfun = log, linkinv = exp), class = "family"), sparse = control$sparse_x, strata = st$strata, entry = entry)
    fit_cox(spec, frame, cl, formula, nAGQ, control)
}

fit_cox <- function(spec, frame, cl, formula, nAGQ, control) {
    w <- stats::model.weights(frame); if (is.null(w)) w <- rep(1, nrow(frame)); if (!is.numeric(w) || any(w < 0) || !any(w > 0)) stop("'weights' must be nonnegative numbers", call. = FALSE)
    r <- cox_response(frame[[1L]], frame[["(id)"]], spec$entry, length(spec$bars) > 0L); if (identical(r$entry, "from_zero")) stop("entry = \"from_zero\" is not available yet", call. = FALSE)
    strata <- cox_strata(spec$strata, frame, environment(formula)); J <- cox_jumps(r, strata, control$ties, w); if (!J$times) stop("all events have a weight of zero", call. = FALSE)
    M <- cox_build(spec, frame); n <- nrow(frame)
    for (t in M$terms) if (t$known || is_position(t) || !t$type %in% c("us", "diag")) stop(sprintf("the random-effects term for '%s' has a structure that is not available for Cox models; use (1 | %s), (1 + x | %s), or diag(1 + x | %s)", t$name, t$name, t$name, t$name), call. = FALSE)
    if (length(M$factors) > 1L) stop("Cox models are available for one grouping factor; nested and crossed random effects are not available yet", call. = FALSE)
    if (length(M$factors) && M$factors[[1L]]$K > 3L) stop("Cox models can have at most 3 random coefficients for each group", call. = FALSE)
    auto <- identical(nAGQ, "auto"); if (!auto && (!is.numeric(nAGQ) || length(nAGQ) != 1L || is.na(nAGQ) || nAGQ < 5 || nAGQ != round(nAGQ))) stop("for a Cox model, 'nAGQ' must be \"auto\" or a whole number of at least 5, because the Laplace approximation is not accurate for small groups", call. = FALSE)
    D <- cox_design(M, J, strata, w); old <- if (is.null(control$threads)) NULL else set_threads_cpp(cap_threads(control$threads)); if (!is.null(old)) on.exit(set_threads_cpp(old), add = TRUE)
    z <- cox_estimate(D, if (auto) NULL else as.integer(nAGQ), control)
    if (!z$converged) warning("the fit did not converge; see check_fit()", call. = FALSE)
    out <- cox_result(M, spec, frame, cl, formula, control, r, J, strata, w, D, z)
    if (length(v <- infinite_hazard(out))) warning(infinite_text(v), call. = FALSE)
    out
}
# Coefficients whose standard error exceeds 10 for a difference of one standard deviation of the covariate within the strata: the likelihood increases without a limit.
infinite_hazard <- function(object) {
    b <- object$coefficients; ok <- names(b)[!is.na(b)]; if (!length(ok)) return(character()); X <- model_of(object)$model$fx$X[, ok, drop = FALSE]; s <- cox_strata(object$spec$strata, object$frame, environment(object$formula))
    sd <- apply(X, 2L, function(x) sqrt(mean((x - stats::ave(x, s))^2))); ok[which(sqrt(diag(object$vcov)) * sd > 10)]
}
infinite_text <- function(v) sprintf("the maximum likelihood estimate of %s seems to be infinite, which occurs if there are no events for some values of a covariate. The estimate, its standard error, and its test are not meaningful", paste0("'", v, "'", collapse = ", "))

# Data for the compiled code, with the rows sorted by group. The covariates are centered within the strata and orthogonalized. A linear combination that is
# constant within each stratum is part of the baseline hazard, so its coefficient cannot be estimated.
cox_design <- function(M, J, strata, w) {
    X <- M$fx$X; X <- X[, colnames(X) != "(Intercept)", drop = FALSE]; n <- length(w); s <- as.integer(strata); C <- X
    if (ncol(X)) { total <- pmax(as.numeric(rowsum(w, s, reorder = TRUE)), 1e-300); center <- rowsum(w * X, s, reorder = TRUE) / total; C <- X - center[s, , drop = FALSE]; big <- apply(abs(X), 2L, max); C[, apply(abs(C), 2L, max) <= 1e-10 * big] <- 0 }
    ox <- orthogonalize(unname(C), if (any(w == 0)) w > 0); f <- if (length(M$factors)) M$factors[[1L]]; g <- if (is.null(f)) rep(1L, n) else f$lev; o <- order(g)
    if (is.null(f)) { Z <- matrix(0, n, 1L); el <- matrix(0L, 0L, 2L); start <- numeric() }
    else {
        Z <- do.call(cbind, lapply(f$terms, function(i) M$terms[[i]]$Z %*% M$terms[[i]]$A)); k0 <- 0L; el <- NULL
        for (i in f$terms) { k <- M$terms[[i]]$k; e <- if (M$terms[[i]]$type == "diag") cbind(seq_len(k), seq_len(k)) else which(lower.tri(diag(k), TRUE), arr.ind = TRUE); el <- rbind(el, unname(e) + k0 - 1L); k0 <- k0 + k }
        start <- ifelse(el[, 1L] == el[, 2L], 0.5, 0)
    }
    storage.mode(el) <- "integer"; times <- as.integer(c(0L, cumsum(tabulate(J$time, J$times))))
    list(data = list(X = unname(ox$X)[o, , drop = FALSE], Z = unname(Z)[o, , drop = FALSE], offset = M$offset[o], wt = as.numeric(w)[o], event = as.integer(J$event)[o], to = J$to[o], from = J$from[o], group = as.integer(c(0L, cumsum(tabulate(g, max(g))))),
                     jump = times, share = as.numeric(J$share), count = as.numeric(J$count), elements = el), B = ox$B, keep = ox$keep, xnames = colnames(X), order = o, start = start)
}
# Gauss-Hermite rule for r random effects.
cox_rule <- function(Q, r) {
    gh <- gauss_hermite(Q); id <- as.matrix(expand.grid(rep(list(seq_len(Q)), r))); lw <- log(gh$weight)
    list(nodes = t(matrix(gh$node[id], ncol = r)), log_weights = rowSums(matrix(lw[id], ncol = r)))
}
# Maximum likelihood. The estimates without random effects are the starting values. The number of nodes is increased until four more nodes would change each estimate by at most
# about 1% of its standard error: the Newton decrement g' I^-1 g / 2 at the estimates is the loss of log likelihood, and a loss of delta moves each estimate by at most sqrt(2 delta) standard errors.
cox_estimate <- function(D, Q, control) {
    d <- D$data; p <- ncol(d$X); one <- list(nodes = matrix(0, 1L, 1L), log_weights = 0); plain <- d; plain$Z <- matrix(0, nrow(d$X), 1L); plain$elements <- matrix(0L, 0L, 2L); plain$group <- c(0L, nrow(d$X))
    a0 <- log(d$count / cox_risk(cox_index(d), d$wt * exp(d$offset))); s <- cox_fit_cpp(plain, one, numeric(p), numeric(), a0, control$maxit); if (!isTRUE(s$converged) && !is.finite(s$loglik)) stop("the likelihood could not be evaluated at the starting values", call. = FALSE)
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
cox_index <- function(d) list(to = d$to, from = d$from, event = d$event == 1L, time = rep(seq_len(length(d$jump) - 1L), diff(d$jump)), share = d$share, times = length(d$jump) - 1L)

cox_result <- function(M, spec, frame, call, formula, control, r, J, strata, w, D, z) {
    d <- D$data; p <- length(z$beta); nt <- length(z$theta); n <- nrow(frame); xn <- D$xnames; f <- if (nt) M$factors[[1L]]; K <- ncol(d$Z)
    e <- cox_derivatives_cpp(d, z$rule, z$beta, z$theta, z$alpha, FALSE); H <- e$information; S <- if (nt) term_cov(M, z$theta) else list(); names(S) <- vapply(M$terms, `[[`, "", "name")
    singular <- vapply(seq_along(S), function(i) is_singular_term(M, i, z$theta), TRUE)
    # Parameters of a covariance matrix that is singular have no standard errors; the coefficients then have those for this matrix held fixed in the directions without variance.
    V <- if (p + nt && isTRUE(e$ok)) safe_inverse(H) else matrix(NA_real_, p + nt, p + nt); if (any(singular) && nt && p) { flat <- abs(z$theta) < 1e-4; if (any(flat)) { fr <- c(rep(TRUE, p), !flat); V[] <- 0; V[fr, fr] <- safe_inverse(H[fr, fr, drop = FALSE]) } }
    beta <- stats::setNames(rep(NA_real_, length(xn)), xn); beta[D$keep] <- as.numeric(D$B %*% z$beta); Tm <- cbind(D$B, matrix(0, nrow(D$B), nt)); Vb <- Tm %*% V %*% t(Tm); dimnames(Vb) <- rep(list(xn[D$keep]), 2L)
    nat <- if (nt) natural_theta(M, z$theta) else numeric(); vn <- if (nt) natural_names(M) else character(); names(nat) <- vn
    Vn <- if (nt) { Jn <- num_jacobian(function(t) natural_theta(M, t), z$theta); Jn[!is.finite(Jn)] <- 0; Jn %*% V[p + seq_len(nt), p + seq_len(nt), drop = FALSE] %*% t(Jn) } else matrix(0, 0L, 0L); dimnames(Vn) <- list(vn, vn)
    inv <- order(D$order); X <- M$fx$X[, xn, drop = FALSE]; eta <- M$offset + (if (length(D$keep)) as.numeric(X[, D$keep, drop = FALSE] %*% beta[D$keep]) else 0); re <- list(b = list(), v = list()); er <- rep(0, n)
    mo <- cox_moments_cpp(d, if (nt) cox_rule(max(z$Q, c(25L, 15L, 11L)[K]), K) else z$rule, z$beta, z$theta, z$alpha)
    if (nt) { L <- matrix(0, K, K); L[d$elements + 1L] <- z$theta; st <- list(u = as.numeric(mo$mean), Lambda = list(L), condvar = list(array(apply(mo$cov, 2L, function(v) L %*% matrix(v, K) %*% t(L)), c(K, K, f$m)))); re <- raw_ranef(M, st); b <- t(L %*% mo$mean); er <- rowSums(d$Z * b[f$lev[D$order], , drop = FALSE])[inv] }
    # The baseline hazard for covariates and random effects of zero. The compiled code uses covariates with means of zero in each stratum.
    center <- if (length(D$keep)) { u <- as.integer(strata); tw <- pmax(as.numeric(rowsum(w, u, reorder = TRUE)), 1e-300); as.numeric((rowsum(w * X[, D$keep, drop = FALSE], u, reorder = TRUE) / tw) %*% beta[D$keep]) } else rep(0, nlevels(strata))
    const <- sum(J$count - J$count * log(J$count)) # makes the maximum over the jumps equal to the partial likelihood if there are no random effects
    out <- list(call = call, formula = formula, family = spec$family, spec = spec, frame = frame, coefficients = beta, aux = list(), vcov = Vb, part = rep("cond", length(D$keep)), Sigma = S, singular = singular, varpar = nat, vcov_varpar = Vn,
        ranef = re$b, condvar = re$v, linear.predictors = eta + er, random_parts = list(), component = rep("cond", length(S)), loglik = z$loglik + const, npar = p + nt, nobs = n, nused = sum(w > 0), REML = FALSE, nAGQ = z$Q,
        groups = stats::setNames(vapply(M$terms, function(t) length(t$levels), 1L), names(S)), smooth = rep(FALSE, length(S)), curve = rep(FALSE, length(S)), types = vapply(M$terms, `[[`, "", "type"), term_names = lapply(M$terms, function(t) t$names),
        fit = list(converged = isTRUE(z$converged) && (isTRUE(z$positive) || any(singular)), remaining = z$decrement, iterations = z$iterations, products = z$products, iterative = FALSE),
        internal = list(psi = c(z$beta, z$theta), beta = z$beta, theta = z$theta, V = V, B = D$B, hessian = H, jumps = e$B), xterms = M$fx$terms, xlevels = M$fx$xlev, contrasts = M$fx$contrasts, control = control, dropped = setdiff(xn, xn[D$keep]), na.action = attr(frame, "na.action"),
        cox = list(time = J$at, stratum = factor(levels(strata)[J$stratum], levels(strata)), log.jump = z$alpha - center[J$stratum], ties = J$ties, persons = r$persons, events = sum(w[r$event == 1L]), entry = r$entry, late = sum(r$late)),
        cache = list2env(list(ptr = NULL, model = M), parent = emptyenv()))
    structure(out, class = "turboglmm")
}

# ---- printing ---------------------------------------------------------------------------
print_cox_header <- function(x, tests = NULL) {
    mixed <- length(x$Sigma) > 0L
    cat(strwrap(paste0(if (mixed) "Cox mixed model" else "Cox model", " fit by maximum likelihood", if (mixed) sprintf(" (Adaptive Gauss-Hermite Quadrature, nAGQ = %d)", x$nAGQ), if (!is.null(tests)) paste0(". ", tests), " ['turboglmm']"), exdent = 2L), sep = "\n")
    cat("Formula: ", paste(deparse(x$formula), collapse = "\n"), "\n", sep = "")
    if (!is.null(d <- x$call$data) && nchar(d <- deparse1(d)) < 60L) cat("   Data: ", d, "\n", sep = "")
    if (!is.null(w <- x$call$weights)) cat("Weights: ", deparse1(w), "\n", sep = "")
    if (length(x$spec$strata)) cat("Strata: ", nlevels(x$cox$stratum), " with separate baseline hazards\n", sep = "")
    if (!is.null(x$cox$entry) && mixed) cat(sprintf("Late entry: %d of %d persons; the random effects act from entry\n", x$cox$late, x$cox$persons))
    cat("\n"); v <- c(AIC = stats::AIC(x), BIC = stats::BIC(x), logLik = x$loglik, "-2*log(L)" = -2 * x$loglik); print(noquote(formatC(v, format = "f", digits = 1L)), right = TRUE)
}
print_cox_numbers <- function(x, g) {
    f <- function(v) format(v, big.mark = ",", trim = TRUE); person <- !is.null(x$call[["id"]])
    cat(if (!length(x$Sigma)) "\n", "Number of events: ", f(x$cox$events), if (person) paste0(", persons: ", f(x$cox$persons)), ", rows: ", f(x$nused), if (length(g)) paste0(", groups:  ", paste(names(g), f(g), sep = ", ", collapse = "; ")), "\n", sep = "")
}

# Conditions that affect the interpretation of a Cox model; see check_fit().
check_cox <- function(object) {
    out <- list(); add <- function(check, status, detail) out[[length(out) + 1L]] <<- data.frame(check = check, status = status, detail = detail); f <- object$fit; v <- infinite_hazard(object)
    if (f$converged) add("convergence", "ok", sprintf("The predicted remaining improvement in the log likelihood is %.1e.", f$remaining))
    else add("convergence", "problem", sprintf("The predicted remaining improvement in the log likelihood is %.1e, or the estimates are not a maximum. The model may have too many random effects for these data.", f$remaining))
    if (length(v)) add("coefficients", "problem", paste0(toupper(substr(z <- infinite_text(v), 1L, 1L)), substring(z, 2L), "."))
    if (length(object$Sigma)) {
        if (any(object$singular)) add("variance components", "note", if (length(object$varpar) == 1L) sprintf("The variance of the random effects of '%s' is estimated as zero. The estimates are valid, and they equal those of the model without random effects.", names(object$groups)[1L]) else sprintf("The covariance matrix for '%s' has less than full rank. The estimates of the fixed effects are valid.", names(object$groups)[1L]))
        else add("variance components", "ok", "All covariance matrices have full rank.")
        g <- object$groups[1L]; if (g < 5L) add("number of levels", "note", sprintf("%s has only %d levels, so its variance is estimated imprecisely; strata(%s) may be preferable.", names(g), g, names(g)))
        add("quadrature", "ok", sprintf("The likelihood was computed with %d quadrature points for each random effect.", object$nAGQ))
    }
    structure(do.call(rbind, out), class = c("turboglmm_diagnosis", "data.frame"))
}
# Log likelihoods of Cox models are comparable if the events, their strata, and the treatment of ties are equal.
comparable_cox <- function(mods) {
    if (!all(vapply(mods, is_cox, TRUE))) stop("a Cox model can be compared only with other Cox models", call. = FALSE)
    a <- mods[[1L]]; same <- function(m) isTRUE(all.equal(a$cox[c("time", "ties", "events")], m$cox[c("time", "ties", "events")])) && identical(as.character(a$cox$stratum), as.character(m$cox$stratum)) && isTRUE(all.equal(unclass(a$frame[[1L]]), unclass(m$frame[[1L]]), check.attributes = FALSE))
    if (!all(vapply(mods, same, TRUE))) stop("the log likelihoods of these Cox models are not comparable, because the data, the strata, or the treatment of ties differ", call. = FALSE)
}
