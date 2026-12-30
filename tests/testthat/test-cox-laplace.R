skip_if_not_installed("survival"); Surv <- survival::Surv; strata <- survival::strata; cgd <- survival::cgd
crossed <- function(seed, n = 300, a = 15, b = 12, s = c(0.8, 0.6)) { set.seed(seed); d <- data.frame(a = factor(sample(a, n, TRUE)), b = factor(sample(b, n, TRUE)), x = rnorm(n)); d$w <- rep(0:1, length.out = a)[d$a]
    t <- rexp(n) / exp(0.5 * d$x + 0.5 * d$w + rnorm(a, sd = s[1])[d$a] + rnorm(b, sd = s[2])[d$b]); cc <- runif(n, 0.3, 2); d$time <- ceiling(20 * pmin(t, cc)) / 20; d$status <- as.integer(t <= cc); d$s <- rep(c("u", "v"), length.out = n); d }
grouped <- function(seed) { set.seed(seed); d <- data.frame(g = gl(60, 15), x = rnorm(900)); d$w <- rep(0:1, 30)[d$g]; t <- rexp(900) / exp(0.5 * d$x + 0.5 * d$w + rnorm(60, sd = 0.7)[d$g]); cc <- runif(900, 0.3, 2); d$time <- pmin(t, cc); d$status <- as.integer(t <= cc); d$s <- rep(c("u", "v"), length.out = 900); d }
quiet <- function(...) suppressMessages(turboglmm(...))
# The criteria from their definitions, with matrices of order n and the maximum found by Newton's method.
reference <- function(D, A, off, p) {
    d <- D$data; idx <- turboglmm:::cox_index(d); n <- length(off); K <- length(d$count); E <- vapply(seq_len(K), function(k) turboglmm:::cox_exposure(idx, as.numeric(seq_len(K) == k)), numeric(n)); pen <- c(rep(0, p), rep(1, ncol(A) - p)); x <- numeric(ncol(A)); ev <- d$event
    for (i in 1:60) { e <- exp(off + drop(A %*% x)); R <- colSums(E * e); Pk <- t(t(E * e) / R); mu <- drop(Pk %*% d$count); J <- diag(mu) - Pk %*% (d$count * t(Pk)); H <- t(A) %*% J %*% A + diag(pen, length(pen)); s <- solve(H, drop(t(A) %*% (ev - mu)) - pen * x); x <- x + s * min(1, 1 / max(abs(s))); if (max(abs(s)) < 1e-11) break }
    u <- seq_along(x) > p; l <- sum(ev * (off + drop(A %*% x))) - sum(d$count * log(R)); list(x = x, value = l - sum(pen * x^2) / 2 - as.numeric(determinant(H)$modulus) / 2)
}
pieces <- function(f) { s <- turboglmm:::cox_state(f); D <- s$D; it <- f$internal; L <- turboglmm:::laplace_factors(D, it$theta); list(D = D, it = it, A = do.call(cbind, lapply(seq_along(L), function(i) { t <- D$terms[[i]]; k <- ncol(t$Z); T <- matrix(0, nrow(t$Z), k * t$m); for (b in seq_len(k)) T[cbind(seq_len(nrow(T)), t$lev * k + b)] <- (t$Z %*% L[[i]])[, b]; T }))) }
run <- function(z, theta, x, coefficients, gradient = FALSE, blocks = FALSE) turboglmm:::cox_laplace_cpp(z$D$data, z$D$terms, theta, x, coefficients, gradient, blocks)

test_that("the criteria equal their definitions, and the gradients equal numerical derivatives", {
    for (form in list(Surv(time, status) ~ x + w + (1 | a) + (1 | b), Surv(time, status) ~ x + w + strata(s) + (1 + x | a) + (1 | b))) {
        f <- quiet(form, crossed(21)); z <- pieces(f); X <- z$D$data$X; q <- ncol(z$A); th <- z$it$theta
        r <- run(z, th, numeric(2 + q), TRUE, TRUE); e <- reference(z$D, cbind(X, z$A), numeric(300), 2L); expect_equal(r$value, e$value, tolerance = 1e-9); expect_equal(as.numeric(r$x), e$x, tolerance = 1e-7)
        up <- th * 1.1 + 0.05; r <- run(z, up, r$x, TRUE, TRUE); expect_equal(as.numeric(r$gradient), as.numeric(turboglmm:::num_jacobian(function(t) run(z, t, r$x, TRUE)$value, up)), tolerance = 1e-5)
        b <- c(0.3, 0.1); x0 <- c(b, numeric(q)); r <- run(z, th, x0, FALSE, TRUE); expect_equal(r$value, reference(z$D, z$A, drop(X %*% b), 0L)$value, tolerance = 1e-9); r <- run(z, up, x0, FALSE, TRUE)
        expect_equal(c(r$gradient, r$gradient_beta), as.numeric(turboglmm:::num_jacobian(function(v) run(z, v[-(1:2)], c(v[1:2], r$x[-(1:2)]), FALSE)$value, c(b, up)))[c(2 + seq_along(up), 1:2)], tolerance = 1e-5)
    }
})

test_that("the estimates are maxima, and the derivatives of the log jumps and of the random effects are correct", {
    f <- quiet(Surv(time, status) ~ x + w + (1 | a) + (1 | b), crossed(22)); z <- pieces(f); it <- z$it; i <- 1:2; expect_true(f$fit$converged)
    expect_lt(max(abs(run(z, it$theta, it$x, TRUE, TRUE)$gradient)), 1e-3); expect_lt(max(abs(run(z, it$theta, it$x, FALSE, TRUE)$gradient_beta)), 1e-4)
    at <- function(v) { r <- run(z, v[-i], c(v[i], it$x[-i]), FALSE); c(r$alpha, r$x[-i]) }; J <- turboglmm:::num_jacobian(at, c(it$beta, it$theta)); K <- nrow(it$jumps)
    expect_equal(unname(it$jumps), -J[seq_len(K), ], tolerance = 1e-5); expect_equal(unname(turboglmm:::laplace_state(f)$slope), J[-seq_len(K), ], tolerance = 1e-5)
})

test_that("estimates agree with coxme and with quadrature", {
    # coxme(Surv(tstart, tstop, status) ~ treat + age + (1 | center / id), cgd, sparse = c(1000, 1)) has a standard deviation of 0.7550 for id and of zero for center, and a log likelihood of -324.855.
    f <- turboglmm(Surv(tstart, tstop, status) ~ treat + age + (1 | center / id), cgd, id = id, REML = FALSE); expect_equal(sqrt(VarCorr(f)[["id:center"]][1]), 0.7550, tolerance = 0.02); expect_equal(as.numeric(logLik(f)), -324.855, tolerance = 2e-4)
    b <- lapply(c(1, 31), function(q) fixef(turboglmm(Surv(tstart, tstop, status) ~ treat + age + (1 | id), cgd, id = id, REML = FALSE, nAGQ = q))); expect_equal(b[[1L]], b[[2L]], tolerance = 0.01) # 1.091 and 1.085; at the joint mode, the coefficient is 1.033
    d <- grouped(31); form <- Surv(time, status) ~ x + w + strata(s) + (1 | g); a <- turboglmm(form, d); b <- turboglmm(form, d, nAGQ = 1); expect_equal(b$nAGQ, 1L)
    se <- function(m) sqrt(diag(vcov(m))); expect_lt(max(abs(fixef(a) - fixef(b)) / se(a)), 0.05); expect_equal(se(b), se(a), tolerance = 0.03); expect_equal(b$varpar, a$varpar, tolerance = 0.05, ignore_attr = TRUE)
    nd <- data.frame(x = c(0, 1, 0), w = c(0, 1, 1), s = c("u", "v", "u"), g = factor(c("3", "8", "new"))); P <- function(m, ...) predict(m, nd, allow.new.levels = TRUE, se.fit = TRUE, ...)
    for (g in list(function(m) P(m), function(m) P(m, type = "survival", times = c(0.2, 0.8)), function(m) P(m, type = "survival", times = 0.5, marginal = TRUE), function(m) P(m, re.form = NA, type = "survival", times = 0.5))) { u <- g(a); v <- g(b); expect_lt(max(abs(u$fit - v$fit) / u$se.fit), 0.1); expect_equal(v$se.fit, u$se.fit, tolerance = 0.05) }
    expect_equal(average_effects(b, "w", times = 0.5)$std.error, average_effects(a, "w", times = 0.5)$std.error, tolerance = 0.05)
    u <- test_proportional(a); v <- test_proportional(b); expect_lt(max(abs(sqrt(v$Chisq) - sqrt(u$Chisq))), 0.1); expect_equal(attr(v, "estimates")$std.error, attr(u, "estimates")$std.error, tolerance = 0.05)
})

test_that("standard errors of predictions with crossed random effects follow from the joint covariance matrix", {
    d <- crossed(23); d$x <- d$x - mean(d$x); d$w <- d$w - mean(d$w) # the coordinates of the compiled code
    f <- quiet(Surv(time, status) ~ x + w + (1 | a) + (1 | b), d); z <- pieces(f); it <- z$it; C <- solve(run(z, it$theta, it$x, TRUE, FALSE, TRUE)$information); A <- cbind(z$D$data$X, z$A)[1:6, ]
    # given the variances, the information for coefficients and random effects; the uncertainty of the variances from the change of the predictor at the joint mode
    eta <- function(t) { x <- run(z, t, it$x, TRUE)$x; h <- f; h$internal$theta <- t; (cbind(z$D$data$X, pieces(h)$A)[1:6, ] %*% x)[, 1] }; J <- turboglmm:::num_jacobian(eta, it$theta); v <- rowSums((A %*% C) * A) + rowSums((J %*% it$V[3:4, 3:4]) * J)
    p <- predict(f, d[1:6, ], se.fit = TRUE); expect_equal(unname(p$se.fit), sqrt(v), tolerance = 0.02); expect_equal(unname(p$fit), unname(predict(f)[1:6]), tolerance = 1e-8)
})

test_that("comparisons, output, and messages with several grouping factors", {
    d <- crossed(24); one <- quiet(Surv(time, status) ~ x + w + (1 | a), d); two <- quiet(Surv(time, status) ~ x + w + (1 | a) + (1 | b), d); none <- turboglmm(Surv(time, status) ~ x + w, d)
    expect_message(t <- anova(one, two), "Laplace"); expect_lt(t[2, "Pr(>Chisq)"], 0.05); t <- suppressMessages(anova(none, one, two)); expect_true(all(diff(t$logLik) > 0)); expect_equal(t$logLik[1], as.numeric(logLik(none)))
    expect_output(print(summary(two)), "Laplace Approximation.*levels of a:.*levels of b:"); expect_equal(dim(ranef(two)$b), c(12L, 1L)); expect_equal(nrow(suppressMessages(drop1(two))), 3L); expect_true(all(check_fit(two)$status == "ok"))
    r <- test_proportional(two); expect_equal(row.names(r), c("x", "w", "all terms")); expect_true(all(r$p.value > 0 & r$p.value < 1)); expect_s3_class(plot(r), "ggplot"); a <- average_effects(two, "w", times = 0.5); expect_true(is.finite(a$std.error))
    zero <- quiet(Surv(time, status) ~ 1 + (1 | a) + (1 | b), d); expect_length(fixef(zero), 0L); expect_true(zero$fit$converged)
    # The starting model has neither fixed coefficients nor random effects.
    data0 <- turboglmm:::cox_state(zero)$D$data
    start <- turboglmm:::cox_laplace_cpp(data0, list(), numeric(), numeric(), TRUE, FALSE, FALSE)
    expect_equal(start$value, as.numeric(survival::coxph(Surv(time, status) ~ 1, d)$loglik[1]))
    expect_equal(start$factorizations, 0)
    expect_equal(dim(start$inverse), c(0L, 0L))
    expect_error(turboglmm(Surv(time, status) ~ x + (1 | a) + (1 | b), d, nAGQ = 9), "one grouping factor"); expect_error(turboglmm(Surv(time, status) ~ x + (1 | a), d, nAGQ = 3), "nAGQ")
})

test_that("a coefficient whose estimate is infinite is reported and does not affect the others", {
    d <- crossed(25); d$z <- as.integer(d$a %in% 1:2); d$status[d$z == 1] <- 0L; k <- d[d$z == 0, ]
    expect_warning(f <- turboglmm(Surv(time, status) ~ x + z + (1 | a) + (1 | b), d), "'z' seems to be infinite, because no events occurred in the rows with z = 1"); expect_true(f$fit$converged)
    g <- turboglmm(Surv(time, status) ~ x + (1 | a) + (1 | b), k, REML = FALSE); expect_equal(fixef(f)[["x"]], fixef(g)[["x"]], tolerance = 1e-4); expect_equal(f$varpar, g$varpar, tolerance = 1e-3) # these rows contain no information about the other parameters
    expect_no_error(suppressWarnings(test_proportional(f)))
})

test_that("a known covariance matrix between levels gives the model that it defines", {
    d <- crossed(26); I <- diag(15); dimnames(I) <- list(1:15, 1:15); one <- quiet(Surv(time, status) ~ x + w + (1 | a), d, nAGQ = 1); f <- quiet(Surv(time, status) ~ x + w + (1 | a), d, cov = list(a = I))
    values <- function(m) c(fixef(m), m$varpar, logLik(m), vcov(m), ranef(m)$a[, 1L], attr(ranef(m)$a, "postVar")); expect_equal(values(f), values(one), tolerance = 1e-6, ignore_attr = TRUE)
    nd <- data.frame(x = 0:1, w = 1, a = c("4", "new")); P <- function(m) predict(m, nd, type = "survival", times = 0.5, se.fit = TRUE, allow.new.levels = TRUE); expect_equal(P(f), P(one), tolerance = 1e-6)
    K <- 0.6^abs(outer(1:15, 1:15, "-")); dimnames(K) <- dimnames(I); f <- quiet(Surv(time, status) ~ x + w + (1 | a) + (1 | b), d, cov = list(a = K)); z <- pieces(f); r <- run(z, z$it$theta, numeric(29), TRUE, TRUE)
    s <- sqrt(unlist(VarCorr(f))); C <- cbind(s[["a"]] * t(chol(K))[d$a, ], s[["b"]] * diag(12)[d$b, ]); e <- reference(z$D, cbind(z$D$data$X, C), numeric(300), 2L); expect_equal(r$value, e$value, tolerance = 1e-8)
    up <- z$it$theta * 1.1 + 0.05; r <- run(z, up, r$x, TRUE, TRUE); expect_equal(as.numeric(r$gradient), as.numeric(turboglmm:::num_jacobian(function(t) run(z, t, r$x, TRUE)$value, up)), tolerance = 1e-5)
    p <- c(0.3, 0.1); x0 <- c(p, numeric(27)); r <- run(z, up, x0, FALSE, TRUE); expect_equal(c(r$gradient, r$gradient_beta), as.numeric(turboglmm:::num_jacobian(function(v) run(z, v[-(1:2)], c(v[1:2], r$x[-(1:2)]), FALSE)$value, c(p, up)))[c(3:4, 1:2)], tolerance = 1e-5)
    expect_error(turboglmm(Surv(time, status) ~ x + (1 | a), d, cov = list(q = K)), "grouping factors")
})
