skip_if_not_installed("survival"); Surv <- survival::Surv; strata <- survival::strata; coxph <- survival::coxph
clustered <- function(seed, G = 25, m = 6, sd = 0.8, grid = 40) {
    set.seed(seed); d <- data.frame(g = factor(rep(seq_len(G), each = m)), x = rnorm(G * m), trt = rep(rep(0:1, length.out = G), each = m), clinic = sample(c("a", "b", "c"), G * m, TRUE))
    t <- rexp(G * m, exp(-1 + 0.5 * d$x + 0.4 * d$trt + rnorm(G, sd = sd)[d$g])); u <- runif(G * m, 1, 6); d$time <- ceiling(pmin(t, u) * grid) / grid; d$status <- as.integer(t <= u); d
}
same_coxph <- function(f, h, tol = 1e-6) { b <- coef(h); expect_equal(unname(fixef(f)), unname(b), tolerance = tol); k <- !is.na(b); expect_equal(unname(vcov(f)), unname(vcov(h)[k, k, drop = FALSE]), tolerance = tol); expect_equal(as.numeric(logLik(f)), as.numeric(logLik(h)), tolerance = 1e-9); expect_true(f$fit$converged) }
# Pure R reference for the log likelihood of a random intercept, by adaptive integration for each group, with the exposures from their definition.
reference <- function(d, beta, sd, jumps, X, ties) {
    r <- cox_response(with(d, Surv(start, time, status)), d$id, "from_entry"); J <- cox_jumps(r, d$stratum, ties); s <- as.integer(factor(d$stratum))
    C <- outer(seq_along(r$stop), seq_along(J$at), Vectorize(function(i, k) if (s[i] != J$stratum[k] || !(r$start[i] < J$at[k] && J$at[k] <= r$stop[i])) 0 else if (J$event[i] && r$stop[i] == J$at[k]) J$share[k] else 1)); H <- as.numeric(C %*% jumps); eta <- as.numeric(X %*% beta)
    groups <- vapply(split(seq_len(nrow(d)), d$g), function(i) { f <- function(b) vapply(b, function(v) sum(d$status[i] * (eta[i] + v)) - sum(H[i] * exp(eta[i] + v)) + dnorm(v, 0, sd, TRUE), 0); o <- optimize(f, c(-10, 10), maximum = TRUE, tol = 1e-10); o$objective + log(integrate(function(b) exp(f(b) - o$objective), o$maximum - 12 * sd, o$maximum + 12 * sd, rel.tol = 1e-11, subdivisions = 1000L)$value) }, 0)
    sum(groups) + sum(J$count * log(jumps))
}
cox_response <- turboglmm:::cox_response; cox_jumps <- turboglmm:::cox_jumps

test_that("without random effects the results are those of coxph()", {
    for (ties in c("efron", "breslow")) { ctl <- turboglmm_control(ties = ties); r <- survival::rats; r$time <- ceiling(r$time / 10) # many ties
        same_coxph(turboglmm(Surv(time, status) ~ rx + sex, r, control = ctl), coxph(Surv(time, status) ~ rx + sex, r, ties = ties))
        same_coxph(turboglmm(Surv(time, status) ~ rx + strata(sex), r, control = ctl), coxph(Surv(time, status) ~ rx + strata(sex), r, ties = ties))
        same_coxph(turboglmm(Surv(tstart, tstop, status) ~ treat + age + inherit, survival::cgd, id = id, control = ctl), coxph(Surv(tstart, tstop, status) ~ treat + age + inherit, survival::cgd, ties = ties))
        w <- survival::cgd; w$w <- rep(c(1, 2.5, 0.5), length.out = nrow(w)); same_coxph(turboglmm(Surv(tstart, tstop, status) ~ treat + age + strata(sex, steroids), w, weights = w, id = id, control = ctl), coxph(Surv(tstart, tstop, status) ~ treat + age + strata(sex, steroids), w, weights = w, ties = ties, robust = FALSE)) }
    l <- survival::lung; same_coxph(turboglmm(Surv(time, status) ~ log(age) + factor(ph.ecog) + offset(wt.loss / 50), l), coxph(Surv(time, status) ~ log(age) + factor(ph.ecog) + offset(wt.loss / 50), l)) # missing values
})
test_that("the log likelihood and its derivatives agree with a reference and with finite differences", {
    skip_if_not_installed("numDeriv"); d <- clustered(7101, 7, 4, grid = 3); d$start <- pmax(0, d$time - rep(c(9, 0.5, 9, 1), 7)); d$id <- seq_len(28); d$stratum <- rep(c("u", "v"), 14); X <- cbind(d$x, d$trt)
    for (ties in c("efron", "breslow")) for (slope in c(FALSE, TRUE)) {
        f <- turboglmm(if (slope) Surv(start, time, status) ~ x + trt + strata(stratum) + (1 + x | g) else Surv(start, time, status) ~ x + trt + strata(stratum) + (1 | g), d, id = id, entry = "from_entry", control = turboglmm_control(ties = ties, maxit = 1), nAGQ = 5) |> suppressWarnings()
        M <- turboglmm:::model_of(f)$model; J <- cox_jumps(cox_response(f$frame[[1]], d$id, "from_entry"), d$stratum, ties); D <- turboglmm:::cox_design(M, J, factor(d$stratum), rep(1, 28)); q <- ncol(D$data$Z); rule <- turboglmm:::cox_rule(if (slope) 25L else 61L, q)
        th <- if (slope) c(0.8, 0.3, 0.5) else 0.8; K <- length(J$at); set.seed(7102); v0 <- c(0.4, -0.2, th, log(J$count / 10) + rnorm(K, sd = 0.2)); at <- function(v, b = FALSE) turboglmm:::cox_derivatives_cpp(D$data, rule, v[1:2], v[2 + seq_along(th)], v[-seq_len(2 + length(th))], b); o <- at(v0, TRUE)
        if (!slope) expect_equal(o$loglik, reference(d, as.numeric(D$B %*% v0[1:2]), 0.8, exp(v0[-(1:3)]), sweep(X, 2, 0) - apply(X, 2, function(z) ave(z, d$stratum)), ties), tolerance = 1e-9)
        expect_equal(c(o$score_xi, o$score_alpha), numDeriv::grad(function(v) at(v)$loglik, v0), tolerance = 1e-6); H <- -numDeriv::hessian(function(v) at(v)$loglik, v0); a <- seq_len(2 + length(th))
        expect_equal(o$I_xi, H[a, a], tolerance = 1e-4); expect_equal(o$I_alpha_xi, H[-a, a], tolerance = 1e-4); expect_equal(o$I_alpha, H[-a, -a], tolerance = 1e-4)
        expect_equal(o$information, o$I_xi - t(o$I_alpha_xi) %*% solve(o$I_alpha, o$I_alpha_xi), tolerance = 1e-8)
    }
})
test_that("the fit equals that of the expanded Poisson model with Breslow ties", {
    d <- clustered(7103, 15, 5, grid = 8); d$r <- seq_len(nrow(d)); u <- sort(unique(d$time[d$status == 1])); e <- merge(d, data.frame(at = u)); e <- e[e$at <= e$time, ]; e$y <- as.integer(e$status == 1 & e$at == e$time); e$at <- factor(e$at)
    f <- turboglmm(Surv(time, status) ~ x + trt + (1 | g), d, nAGQ = 15, REML = FALSE, control = turboglmm_control(ties = "breslow")); p <- turboglmm(y ~ 0 + at + x + trt + (1 | g), e, poisson, nAGQ = 15)
    expect_equal(fixef(f), fixef(p)[c("x", "trt")], tolerance = 1e-5); expect_equal(exp(f$varpar), exp(p$varpar), tolerance = 2e-4); expect_equal(vcov(f), vcov(p)[c("x", "trt"), c("x", "trt")], tolerance = 1e-4); expect_equal(unname(sqrt(diag(f$vcov_varpar))), unname(sqrt(diag(p$vcov_varpar))), tolerance = 1e-4)
    expect_equal(f$cox$log.jump, unname(fixef(p)[seq_along(u)]), tolerance = 1e-5); expect_equal(ranef(f)$g[[1]], ranef(p)$g[[1]], tolerance = 1e-4); expect_equal(as.numeric(attr(ranef(f)$g, "postVar")), as.numeric(attr(ranef(p)$g, "postVar")), tolerance = 1e-4)
    f2 <- turboglmm(Surv(time, status) ~ x + (1 | g), d, nAGQ = 15, REML = FALSE, control = turboglmm_control(ties = "breslow")); p2 <- turboglmm(y ~ 0 + at + x + (1 | g), e, poisson, nAGQ = 15); expect_equal(as.numeric(logLik(f) - logLik(f2)), as.numeric(logLik(p) - logLik(p2)), tolerance = 1e-5)
})
test_that("dividing rows, their order, and the units of covariates do not change the fit, and integer weights equal repeated rows", {
    d <- clustered(7104); d$id <- seq_len(nrow(d)); d$start <- 0; f <- turboglmm(Surv(time, status) ~ x + trt + strata(clinic) + (1 + x | g), d, REML = FALSE); set.seed(7105)
    cut <- d$time * runif(nrow(d)); a <- d; a$time <- cut; a$status <- 0L; b <- d; b$start <- cut; s <- rbind(a, b)[sample(2 * nrow(d)), ]
    g <- turboglmm(Surv(start, time, status) ~ x + trt + strata(clinic) + (1 + x | g), s, id = id, REML = FALSE); for (v in c("coefficients", "vcov", "varpar", "vcov_varpar", "loglik")) expect_equal(g[[v]], f[[v]], tolerance = 1e-7); expect_equal(ranef(g)$g, ranef(f)$g, tolerance = 1e-6, ignore_attr = TRUE)
    expect_equal(summary(g)$coefficients, summary(f)$coefficients, tolerance = 1e-6); expect_equal(g$cox$log.jump, f$cox$log.jump, tolerance = 1e-6)
    z <- d; z$x <- 1e4 * z$x + 7e5; h <- turboglmm(Surv(time, status) ~ x + trt + strata(clinic) + (1 | g), z, REML = FALSE); k <- turboglmm(Surv(time, status) ~ x + trt + strata(clinic) + (1 | g), d, REML = FALSE); expect_equal(unname(fixef(h)) * c(1e4, 1), unname(fixef(k)), tolerance = 1e-6); expect_equal(logLik(h), logLik(k), tolerance = 1e-9)
    ctl <- turboglmm_control(ties = "breslow"); d$w <- rep(1:3, length.out = nrow(d)); r <- d[rep(seq_len(nrow(d)), d$w), ]; w <- turboglmm(Surv(time, status) ~ x + trt + (1 | g), d, weights = w, control = ctl); r <- turboglmm(Surv(time, status) ~ x + trt + (1 | g), r, control = ctl)
    for (v in c("coefficients", "vcov", "varpar", "vcov_varpar")) expect_equal(w[[v]], r[[v]], tolerance = 1e-7); expect_equal(as.numeric(logLik(w)), as.numeric(logLik(r)), tolerance = 1e-9)
})
test_that("special cases are fitted", {
    d <- clustered(7106, 12, 4); f <- turboglmm(Surv(time, status) ~ (1 | g), d); expect_length(fixef(f), 0L); expect_output(print(summary(f)), "Cox mixed model"); expect_true(f$fit$converged)
    i <- clustered(7107, 30, 3, sd = 0); f <- turboglmm(Surv(time, status) ~ x + (1 | g), i); if (f$varpar < log(1e-3)) { expect_true(f$singular); expect_equal(unname(fixef(f)), unname(coef(coxph(Surv(time, status) ~ x, i))), tolerance = 1e-5) }
    d$twice <- 2 * d$x; d$h <- ifelse(d$clinic == "a", 1, 0); f <- turboglmm(Surv(time, status) ~ x + twice + h + strata(clinic) + (1 | g), d); expect_equal(unname(is.na(fixef(f))), c(FALSE, TRUE, TRUE)); expect_output(print(summary(f)), "Strata: 3")
    d$status[d$g %in% 1:3 | d$clinic == "c"] <- 0; expect_true(turboglmm(Surv(time, status) ~ x + strata(clinic) + (1 | g), d)$fit$converged) # groups and a stratum without events
    d$time[1] <- NA; f <- turboglmm(Surv(time, status) ~ . - twice - h - clinic - g + (1 | g), d); expect_equal(nobs(f), 47L); expect_named(fixef(f), c("x", "trt"))
    e <- clustered(7108, 60, 5); f <- turboglmm(Surv(time, status) ~ x + (1 + x || g), e); expect_length(f$varpar, 2L); s <- summary(f)$coefficients$cond; expect_equal(unname(s[, "Hazard Ratio"]), unname(exp(fixef(f)))); expect_equal(unname(s[, "df"]), 58)
    s <- summary(turboglmm(Surv(time, status) ~ x + trt + (1 | g), e))$coefficients$cond; expect_equal(unname(s[, "df"]), c(Inf, 58)); expect_equal(attr(logLik(f), "nobs"), sum(e$status)); e$region <- factor(as.integer(e$g) %% 4); s <- summary(turboglmm(Surv(time, status) ~ x + trt + strata(region) + (1 | g), transform(e, trt = as.integer(g) > 30)))$coefficients$cond; expect_equal(unname(s[, "df"]), c(Inf, 55))
    u <- turboglmm(survival::Surv(time, status) ~ x + (1 | g), e); k <- tempfile(); saveRDS(u, k); expect_output(print(readRDS(k)), "Number of events"); expect_equal(fixef(update(u, . ~ . + trt)), fixef(turboglmm(Surv(time, status) ~ x + trt + (1 | g), e)))
    old <- turboglmm_threads()$threads; turboglmm_threads(1); a <- turboglmm(Surv(time, status) ~ x + (1 | g), e); turboglmm_threads(4); b <- turboglmm(Surv(time, status) ~ x + (1 | g), e); turboglmm_threads(old); expect_identical(fixef(a), fixef(b))
})
test_that("models and data that are not supported are explained", {
    d <- clustered(7109, 10, 4); d$h <- factor(rep(1:5, 8)); d$start <- d$time / 2; f <- function(form, ...) turboglmm(form, d, ...)
    expect_error(f(Surv(time, status) ~ x + (1 | g), family = poisson), "'family' is not available for Cox"); expect_error(f(Surv(time, status) ~ x + (1 | g), REML = 2), "REML"); expect_error(f(Surv(time, status) ~ x + (1 | g) + (1 | h)), "nested and crossed")
    expect_error(f(Surv(time, status) ~ x + (1 | g), nAGQ = 1), "at least 5"); expect_error(f(Surv(time, status) ~ x + cluster(g)), "random effect such as"); expect_error(f(Surv(time, status) ~ x + frailty(g)), "instead of frailty"); expect_error(f(Surv(time, status) ~ x * strata(h)), "interactions with strata")
    expect_error(f(Surv(start, time, status) ~ x + (1 | g)), "with the argument 'id'"); expect_s3_class(f(Surv(start, time, status) ~ x), "turboglmm"); expect_error(f(Surv(start, time, status) ~ x + (1 | g), entry = "from_zero"), "not available yet"); expect_output(print(f(Surv(start, time, status) ~ x + (1 | g), entry = "from_entry")), "40 of 40 persons")
    expect_error(f(Surv(time, status) ~ x + cs(1 + x | g)), "structure"); expect_error(f(x ~ trt + (1 | g), id = g), "arguments for Cox"); d$status <- 0; expect_error(f(Surv(time, status) ~ x + (1 | g)), "no events"); if (requireNamespace("mgcv", quietly = TRUE)) { d$status <- 1; expect_error(f(Surv(time, status) ~ s(x) + (1 | g)), "smooth") }
})
test_that("functions without a method for Cox models stop with a message", {
    d <- clustered(7110, 12, 5); f <- turboglmm(Surv(time, status) ~ x + trt + (1 | g), d); expect_type(coef(f), "list"); expect_s3_class(VarCorr(f), "VarCorr.turboglmm"); expect_equal(dim(confint(f)), c(2L, 2L)); expect_equal(ncol(model.matrix(f)), 2L)
    calls <- expression(predict(f, type = "response"), residuals(f), residuals(f, "quantile"), fitted(f), simulate(f), plot(f), plot_groups(f, "x"), average_effects(f, "trt", times = 1, balancing_weights = rep(1, 60)), check_laplace(f), correct_laplace(f), influence(f), hatvalues(f), cluster_robust(f), bootstrap(f, nsim = 2), confint(f, method = "profile"), confint(f, method = "boot", nsim = 2),
        test_effects(f, "x", method = "lr"), test_effects(f, "x", method = "score"), test_effects(f, "x", method = "flip"), test_effects(f, "x", method = "bootstrap", nsim = 2), test_random(f), refit_response(f, d$time), smooth_terms(f), latent_factors(f), residual_correlation(f), power(f, nsim = 2))
    for (e in as.list(calls)) { m <- tryCatch({ eval(e); "no error" }, error = conditionMessage); expect_match(m, "Cox models", info = deparse1(e)) }
})

# Restricted likelihood: the log determinant is computed without the matrix for the jumps, and the gradient with a numerical derivative of that determinant.
test_that("the restricted likelihood and its gradient agree with dense calculations", {
    skip_if_not_installed("numDeriv")
    for (ties in c("efron", "breslow")) for (slope in c(FALSE, TRUE)) for (size in list(c(5, 12), c(25, 2))) { # fewer groups than event times, and more
        d <- clustered(7120, size[1], size[2], grid = 12); f <- turboglmm(if (slope) Surv(time, status) ~ x + trt + strata(clinic) + (1 + x | g) else Surv(time, status) ~ x + trt + strata(clinic) + (1 | g), d, REML = FALSE, control = turboglmm_control(ties = ties)) |> suppressWarnings()
        M <- turboglmm:::model_of(f)$model; J <- cox_jumps(cox_response(f$frame[[1]], NULL, NULL), factor(d$clinic), ties); D <- turboglmm:::cox_design(M, J, factor(d$clinic), rep(1, nrow(d)))$data; rule <- turboglmm:::cox_rule(if (slope) 15L else 41L, ncol(D$Z))
        th <- if (slope) c(0.8, 0.3, 0.5) else 0.8; K <- length(J$at); a <- log(J$count / 10) + sin(seq_len(K)) / 5; o <- turboglmm:::cox_derivatives_cpp(D, rule, c(0.4, -0.2), th, a, TRUE)
        exact <- as.numeric(determinant(o$I_alpha / sqrt(tcrossprod(J$count)))$modulus); expect_equal(turboglmm:::cox_log_det_cpp(D, rule, c(0.4, -0.2), th, a, 1000L), exact, tolerance = 1e-10)
        if (!slope && K > size[1]) expect_equal(turboglmm:::cox_log_det_cpp(D, rule, c(0.4, -0.2), th, a, K - 1L), exact, tolerance = 1e-10) # the matrix with the order of the number of groups
        r <- function(v, g = FALSE) turboglmm:::cox_restricted_cpp(D, rule, c(0.4, -0.2), v, a, 100L, 1000L, g); z <- r(th, TRUE); expect_true(z$converged); o <- turboglmm:::cox_derivatives_cpp(D, rule, z$beta, th, z$alpha, TRUE); expect_lt(max(abs(o$score_alpha)), 1e-6); b <- 1:2
        full <- rbind(cbind(o$I_xi[b, b], t(o$I_alpha_xi[, b])), cbind(o$I_alpha_xi[, b], o$I_alpha)); expect_equal(z$value, o$loglik - as.numeric(determinant(full)$modulus) / 2 + sum(log(J$count)) / 2, tolerance = 1e-9)
        expect_equal(as.numeric(z$gradient), numDeriv::grad(function(v) r(v)$value, th), tolerance = 2e-3); expect_equal(z$variance, solve(full)[b, b], tolerance = 1e-8) # quadrature error
    }
})
test_that("restricted maximum likelihood is the default and increases the standard deviation with few groups", {
    d <- clustered(7121, 10, 20); f <- turboglmm(Surv(time, status) ~ x + trt + (1 | g), d); m <- update(f, REML = FALSE); expect_true(f$REML); expect_false(m$REML); expect_true(f$fit$converged); expect_gt(f$Sigma[[1]][1], m$Sigma[[1]][1]); expect_gt(vcov(f)["trt", "trt"], vcov(m)["trt", "trt"])
    expect_output(print(f), "fit by REML"); expect_output(print(m), "fit by maximum likelihood"); expect_false(turboglmm(Surv(time, status) ~ x, d)$REML)
    # the maximum over the standard deviation, and the variance of the coefficients, which includes the uncertainty of the standard deviation
    J <- cox_jumps(cox_response(f$frame[[1]], NULL, NULL), factor(rep(1, 200)), "efron"); D <- turboglmm:::cox_design(turboglmm:::model_of(f)$model, J, factor(rep(1, 200)), rep(1, 200)); r <- function(s) turboglmm:::cox_restricted_cpp(D$data, turboglmm:::cox_rule(21L, 1L), c(0, 0), s, log(J$count / 100), 100L, 1000L, FALSE)
    o <- optimize(function(s) r(s)$value, c(0.1, 4), maximum = TRUE, tol = 1e-8); expect_equal(exp(f$varpar[[1]]), o$maximum, tolerance = 1e-4); s <- o$maximum; h <- 1e-2; v <- -h^2 / (r(s + h)$value + r(s - h)$value - 2 * r(s)$value); slope <- (r(s + h)$beta - r(s - h)$beta) / (2 * h)
    B <- as.matrix(D$B)[1:2, ]; expect_equal(unname(vcov(f)), unname(B %*% (r(s)$variance + v * tcrossprod(slope)) %*% t(B)), tolerance = 1e-3); expect_equal(sqrt(f$vcov_varpar[[1]]), sqrt(v) / s, tolerance = 1e-3)
    expect_message(a <- anova(f, turboglmm(Surv(time, status) ~ x + (1 | g), d)), "maximum likelihood"); expect_equal(a$Chisq[2], 2 * as.numeric(logLik(m) - logLik(turboglmm(Surv(time, status) ~ x + (1 | g), d, REML = FALSE))), tolerance = 1e-6)
})
test_that("the median hazard ratio is that of two randomly chosen groups", {
    d <- clustered(7122, 30, 8); f <- turboglmm(Surv(time, status) ~ x + (1 | g), d); h <- turboglmm:::median_hazard_ratio(f); s <- sqrt(f$Sigma[[1]][1]); set.seed(1); u <- matrix(rnorm(4e5, sd = s), 2)
    expect_equal(h[1, "estimate"], median(exp(abs(u[1, ] - u[2, ]))), tolerance = 0.01, ignore_attr = TRUE); expect_equal(unname(h[1, 2:3]), unname(exp(sqrt(2) * qnorm(0.75) * confint(f, component = "varpar")[1, ])), tolerance = 1e-6)
    expect_output(print(summary(f)), "Median hazard ratio"); expect_null(turboglmm:::median_hazard_ratio(turboglmm(Surv(time, status) ~ x + (1 + x || g), d)))
})
test_that("data with few events or few event times are explained", {
    d <- clustered(7123, 12, 10); d$status[d$trt == 1] <- 0; expect_warning(turboglmm(Surv(time, status) ~ x + trt + (1 | g), d), "no events occurred in the rows with trt = 1")
    d$status[d$g != "1"] <- 0; expect_error(turboglmm(Surv(time, status) ~ x + (1 | g), d), "only one level of 'g' has events")
    e <- clustered(7124, 20, 10, grid = 0.5); expect_match(paste(check_fit(turboglmm(Surv(time, status) ~ x + (1 | g), e))$detail, collapse = " "), "cloglog")
})
