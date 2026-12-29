skip_if_not_installed("survival"); Surv <- survival::Surv; strata <- survival::strata
# Groups of persons with entry times; persons with an event before entry are not observed. The random effect acts from time zero.
entered <- function(seed, G = 60, m = 4, sd = 0.9, digits = 2, all = TRUE) { set.seed(seed); out <- list(); g <- 0L
    while (g < G) { w <- g %% 2; x <- rnorm(m); L <- ifelse(runif(m) < 0.3, 0, runif(m, 0, 0.8)); t <- rexp(m) / exp(0.5 * x + 0.5 * w + rnorm(1, sd = sd)); k <- t > L + 0.01; if (if (all) !all(k) else !any(k)) next
        g <- g + 1L; cc <- L + runif(m, 0.5, 1.5); out[[g]] <- data.frame(g, x, w, start = round(L, digits), stop = round(pmin(t, cc), digits) + 0.01, status = as.integer(t <= cc))[k, ] }
    d <- do.call(rbind, out); d$s <- rep(c("u", "v"), length.out = nrow(d)); d$g <- factor(d$g); d$id <- seq_len(nrow(d)); d }
quiet <- function(...) suppressWarnings(suppressMessages(turboglmm(..., entry = "from_zero")))
# The logarithm of the likelihood from its definition: for each group, the integral of the likelihood of the complete histories from time zero, divided by the probability of no event before entry.
direct <- function(D, beta, L, alpha, slope) {
    d <- D$data; lam <- exp(alpha); idx <- turboglmm:::cox_index(d); H <- turboglmm:::cox_exposure(idx, lam); eta <- d$offset + drop(d$X %*% beta); b <- d$before; e0 <- list(to = b$to, from = b$from, event = logical(length(b$to)), time = idx$time, share = idx$share, times = idx$times); H0 <- turboglmm:::cox_exposure(e0, lam); eta0 <- b$offset + drop(b$X %*% beta)
    x <- seq(-9, 9, by = if (slope) 0.1 else 0.02); u <- if (slope) as.matrix(expand.grid(x, x)) else cbind(x); lse <- function(l) max(l) + log(sum(exp(l - max(l)))); v <- sum(d$count * alpha) + sum(d$wt * d$event * eta)
    for (i in seq_len(length(d$group) - 1L)) { f <- function(Z, eta, H, e, wt) { z <- u %*% t(Z %*% L); drop(z %*% (wt * e)) - drop(exp(z) %*% (wt * exp(eta) * H)) }; r <- (d$group[i] + 1L):d$group[i + 1L]; v <- v + lse(f(d$Z[r, , drop = FALSE], eta[r], H[r], d$event[r], d$wt[r]) - rowSums(u^2) / 2)
        q <- seq_len(b$group[i + 1L] - b$group[i]) + b$group[i]; if (length(q)) v <- v - lse(f(b$Z[q, , drop = FALSE], eta0[q], H0[q], 0, b$wt[q]) - rowSums(u^2) / 2) else v <- v - lse(-rowSums(u^2) / 2) }
    v
}

test_that("the likelihood equals its definition, and the derivatives equal numerical derivatives", {
    for (slope in c(FALSE, TRUE)) { d <- entered(11, G = 14); f <- quiet(if (slope) Surv(start, stop, status) ~ x + w + (1 + x | g) else Surv(start, stop, status) ~ x + w + strata(s) + (1 | g), d, REML = FALSE, nAGQ = 31); s <- turboglmm:::cox_state(f); D <- s$D; it <- f$internal
        rule <- turboglmm:::cox_rule(if (slope) 25L else 41L, ncol(D$data$Z)); th <- if (slope) c(0.7, 0.2, 0.5) else 0.8; be <- c(0.4, 0.3); al <- -3 + 0.5 * sin(seq_along(s$alpha)); L <- if (slope) matrix(c(0.7, 0.2, 0, 0.5), 2) else matrix(0.8)
        val <- function(v, B = TRUE) turboglmm:::cox_derivatives_cpp(D$data, rule, v[1:2], v[2 + seq_along(th)], v[-seq_len(2 + length(th))], B); at <- c(be, th, al); r <- val(at); expect_equal(r$loglik, direct(D, be, L, al, slope), tolerance = 1e-8)
        g <- c(r$score_xi, r$score_alpha); expect_equal(g, as.numeric(turboglmm:::num_jacobian(function(v) val(v)$loglik, at)), tolerance = 1e-5); I <- rbind(cbind(r$I_xi, t(r$I_alpha_xi)), cbind(r$I_alpha_xi, r$I_alpha)); expect_equal(I, -turboglmm:::num_jacobian(function(v) { r <- val(v); c(r$score_xi, r$score_alpha) }, at), tolerance = 1e-4, ignore_attr = TRUE)
        A <- val(c(it$beta, it$theta, s$alpha)); dc <- 1 / sqrt(D$data$count); expect_lt(abs(turboglmm:::cox_log_det_cpp(D$data, rule, it$beta, it$theta, s$alpha, 1000L) - as.numeric(determinant(dc * t(dc * t(A$I_alpha)))$modulus)), 1e-7) }
})

test_that("both ways to compute the determinant agree", {
    d <- entered(12, G = 10, m = 12, digits = 4, sd = 0.4, all = FALSE); f <- quiet(Surv(start, stop, status) ~ x + (1 | g), d, REML = FALSE); s <- turboglmm:::cox_state(f); D <- s$D$data; it <- f$internal; expect_gt(length(D$count), 20)
    A <- turboglmm:::cox_derivatives_cpp(D, s$rule, it$beta, it$theta, s$alpha, TRUE)$I_alpha; dc <- 1 / sqrt(D$count); expect_lt(abs(turboglmm:::cox_log_det_cpp(D, s$rule, it$beta, it$theta, s$alpha, 1000L) - as.numeric(determinant(dc * t(dc * t(A)))$modulus)), 1e-7)
})

test_that("models without late entry, without random effects, and with divided rows have the expected estimates", {
    d <- entered(13); z <- d; z$start <- 0; a <- quiet(Surv(start, stop, status) ~ x + w + (1 | g), z); b <- suppressMessages(turboglmm(Surv(stop, status) ~ x + w + (1 | g), z)); expect_equal(c(fixef(a), a$varpar), c(fixef(b), b$varpar), tolerance = 1e-8)
    p <- quiet(Surv(start, stop, status) ~ x + w, d); expect_equal(unname(fixef(p)), unname(coef(survival::coxph(Surv(start, stop, status) ~ x + w, d))), tolerance = 1e-6)
    f <- quiet(Surv(start, stop, status) ~ x + w + (1 | g), d); e <- survival::survSplit(Surv(start, stop, status) ~ ., d, cut = c(0.305, 0.705), start = "start", end = "stop", event = "status"); h <- suppressWarnings(turboglmm(Surv(start, stop, status) ~ x + w + (1 | g), e, id = id, entry = "from_zero"))
    expect_equal(c(fixef(h), h$varpar, logLik(h), vcov(h)), c(fixef(f), f$varpar, logLik(f), vcov(f)), tolerance = 1e-5)
})

test_that("predictions use the derivatives of the likelihood with late entry", {
    d <- entered(14, G = 16); f <- quiet(Surv(start, stop, status) ~ x + w + (1 | g), d, REML = FALSE, nAGQ = 31); s <- turboglmm:::cox_state(f); D <- s$D$data; it <- f$internal; at <- c(it$beta, it$theta, s$alpha)
    mean1 <- function(v) turboglmm:::cox_moments_cpp(D, s$rule, v[1:2], v[3], v[-(1:3)])$mean[1, 3]; g <- turboglmm:::cox_groups_cpp(D, s$rule, it$beta, it$theta, s$alpha, 2L)[[1]]
    expect_equal(c(g$d_xi, g$d_alpha), as.numeric(turboglmm:::num_jacobian(mean1, at)), tolerance = 1e-5); A <- turboglmm:::cox_derivatives_cpp(D, s$rule, it$beta, it$theta, s$alpha, TRUE)$I_alpha; expect_equal(as.numeric(A %*% g$solved), as.numeric(g$d_alpha), tolerance = 1e-6)
    p <- predict(f, newdata = d[1:3, ], type = "survival", times = 0.5, se.fit = TRUE); expect_true(all(is.finite(p$se.fit)) && all(p$fit > 0 & p$fit < 1))
})

test_that("the test of proportional hazards accounts for the time before entry", {
    d <- entered(15, G = 14); f <- quiet(Surv(start, stop, status) ~ x + w + (1 | g), d, REML = FALSE, nAGQ = 31); s <- turboglmm:::cox_state(f); D <- s$D$data; it <- f$internal; X <- D$X; D$before$covariates <- X[D$before$rows, , drop = FALSE]
    # a constant function of time gives the blocks of the coefficients
    r <- turboglmm:::cox_time_cpp(D, s$rule, it$beta, it$theta, s$alpha, X, matrix(1, length(s$alpha), 1)); e <- turboglmm:::cox_derivatives_cpp(D, s$rule, it$beta, it$theta, s$alpha, FALSE); expect_equal(r$information, e$information[1:2, 1:2], tolerance = 1e-6); expect_equal(r$cross, e$information[1:2, ], tolerance = 1e-6)
    # numerical derivatives of the likelihood in which the first coefficient is beta + gamma g(t)
    h <- s$J$at - mean(s$J$at); value <- function(gamma) { idx <- turboglmm:::cox_index(D); b <- D$before; e0 <- list(to = b$to, from = b$from, event = logical(length(b$to)), time = idx$time, share = idx$share, times = idx$times); u <- seq(-9, 9, by = 0.02); lam <- exp(s$alpha)
        H <- function(ix, x) vapply(seq_along(x), function(i) turboglmm:::cox_exposure(ix, lam * exp(gamma * x[i] * h))[i], 0); eta <- D$offset + drop(X %*% it$beta); h1 <- H(idx, X[, 1]); h0 <- H(e0, X[b$rows, 1]); ev <- D$event == 1; v <- sum(eta[ev]) + gamma * sum(X[ev, 1] * h[D$jump[D$to[ev]] + 1L]); z <- D$Z[, 1] * it$theta
        for (i in seq_len(length(D$group) - 1L)) { k <- (D$group[i] + 1L):D$group[i + 1L]; q <- seq_len(b$group[i + 1L] - b$group[i]) + b$group[i]; q0 <- b$rows[q]
            v <- v + log(sum(exp(-u^2 / 2 + u * sum(z[k] * ev[k]) - drop(exp(outer(u, z[k])) %*% (exp(eta[k]) * h1[k]))))) - log(sum(exp(-u^2 / 2 - if (length(q)) drop(exp(outer(u, z[q0])) %*% (exp(eta[q0]) * h0[q])) else 0))) }
        v }
    r <- turboglmm:::cox_time_cpp(D, s$rule, it$beta, it$theta, s$alpha, X, cbind(h)); expect_equal(r$score[1], as.numeric(turboglmm:::num_jacobian(value, 0)), tolerance = 1e-5)
    p <- test_proportional(f); expect_true(all(p$tests$p.value >= 0 & p$tests$p.value <= 1))
})

test_that("models and data that are not suitable for entry from time zero are explained", {
    d <- entered(16); f <- function(form = Surv(start, stop, status) ~ x + (1 | g), data = d, ...) turboglmm(form, data, entry = "from_zero", ...)
    expect_output(print(suppressWarnings(f())), "the random effects act from time zero"); z <- d; z$start <- z$start + 0.5; z$stop <- z$stop + 0.5; expect_error(f(data = z), "nobody is observed before time"); expect_error(f(nAGQ = 1), "needs adaptive quadrature")
    d$h <- factor(rep(1:20, length.out = nrow(d))); expect_error(f(Surv(start, stop, status) ~ x + (1 | g) + (1 | h)), "one grouping factor"); few <- d[d$status == 0 | d$stop > 0.6 | seq_len(nrow(d)) %in% which(d$status == 1 & d$stop <= 0.6)[1:3], ]; expect_lt(stats::median(few$start[few$start > 0]), 0.6); expect_warning(f(data = few), "estimated imprecisely")
})
