skip_if_not_installed("survival"); Surv <- survival::Surv; strata <- survival::strata; coxph <- survival::coxph; survfit <- survival::survfit
cgd <- survival::cgd; female <- subset(survival::rats, sex == "f"); state <- turboglmm:::cox_state
small <- function(seed) { # 12 groups of 5, two strata, many ties
    set.seed(seed); d <- data.frame(g = gl(12, 5), x = rnorm(60), trt = rep(rep(0:1, 6), each = 5), s = rep(c("u", "v"), length.out = 60)); b <- cbind(rnorm(12, sd = 0.8), rnorm(12, sd = 0.5))
    t <- rexp(60, exp(-1 + 0.5 * d$x + 0.4 * d$trt + b[d$g, 1] + b[d$g, 2] * d$x)); d$time <- ceiling(pmin(t, 3) * 6) / 6; d$status <- as.integer(t <= 3); d
}
# The covariance matrix of all parameters (beta, elements of L, log jumps) from the complete information matrix.
complete <- function(f, rule) {
    s <- state(f); it <- f$internal; o <- turboglmm:::cox_derivatives_cpp(s$D$data, rule, it$beta, it$theta, s$alpha, TRUE)
    if (!f$REML) return(solve(rbind(cbind(o$I_xi, t(o$I_alpha_xi)), cbind(o$I_alpha_xi, o$I_alpha))))
    B <- solve(o$I_alpha, o$I_alpha_xi); rbind(cbind(it$V, -it$V %*% t(B)), cbind(-B %*% it$V, solve(o$I_alpha) + B %*% it$V %*% t(B)))
}

test_that("without random effects, survival probabilities and standard errors are those of survfit()", {
    l <- na.omit(survival::lung[, c("time", "status", "age", "sex", "ph.ecog")]); l$time <- ceiling(l$time / 10); new <- data.frame(age = c(50, 70), sex = 1:2, ph.ecog = 0:1); at <- c(0.5, 10, 30, 60)
    for (ties in c("breslow", "efron")) {
        f <- turboglmm(Surv(time, status) ~ age + strata(sex), l, control = turboglmm_control(ties = ties)); h <- survfit(coxph(Surv(time, status) ~ age + strata(sex), l, ties = ties), new); p <- predict(f, new, type = "survival", times = at, se.fit = TRUE)
        for (i in 1:2) { a <- summary(h[i], times = at, extend = TRUE); expect_equal(unname(p$fit[i, ]), a$surv, tolerance = 1e-6); expect_equal(unname(p$se.fit[i, ]), a$std.err, tolerance = 1e-6) }
        a <- average_predictions(f, "sex", values = 1:2, times = 30, newdata = new[1, ]); b <- summary(survfit(coxph(Surv(time, status) ~ age + strata(sex), l, ties = ties), data.frame(age = 50, sex = 1:2)), times = 30); expect_equal(a$estimate, b$surv, tolerance = 1e-6); expect_equal(a$std.error, b$std.err, tolerance = 1e-6)
    }
    f <- turboglmm(Surv(time, status) ~ splines::ns(age, 3) + sex, l); h <- coxph(Surv(time, status) ~ splines::ns(age, 3) + sex, l); a <- average_predictions(f, times = c(10, 30)); expect_equal(a$estimate, unname(rowMeans(summary(survfit(h, l), times = c(10, 30))$surv)), tolerance = 1e-6)
    p <- predict(f, l[5:9, ], se.fit = TRUE); expect_equal(unname(p$fit), unname(predict(f)[5:9]), tolerance = 1e-10); q <- predict(h, l[5:9, ], type = "lp", reference = "zero", se.fit = TRUE); expect_equal(unname(p$fit), unname(q$fit), tolerance = 1e-5); expect_equal(unname(p$se.fit), unname(q$se.fit), tolerance = 1e-5)
})
test_that("predictions with random effects agree with the complete information matrix", {
    skip_if_not_installed("numDeriv"); d <- small(9101); new <- data.frame(g = factor(c(1, 5, 9, 9), levels = 1:12), x = c(-1, 0, 0.7, 1.5), trt = c(0, 1, 0, 1), s = c("u", "v", "v", "u")); at <- c(0.5, 1.7)
    for (slope in c(FALSE, TRUE)) for (reml in c(FALSE, TRUE)) {
        f <- turboglmm(if (slope) Surv(time, status) ~ x + trt + strata(s) + (1 + x | g) else Surv(time, status) ~ x + trt + strata(s) + (1 | g), d, REML = reml); s <- state(f); it <- f$internal; nt <- length(it$theta); K <- s$K; el <- s$D$data$elements + 1L
        rule <- turboglmm:::cox_rule(if (K == 1L) 41L else 25L, K); V <- complete(f, rule); v0 <- c(it$beta, it$theta, s$alpha); A <- turboglmm:::model_of(f)$model$terms[[1L]]$A; low <- function(v) { L <- matrix(0, K, K); L[el] <- v[2 + seq_len(nt)]; L }
        cumulative <- function(v, k, t) { a <- v[-seq_len(2 + nt)]; vapply(k, function(j) sum(exp(a[as.integer(s$J$stratum) == j & s$J$at <= t])), 0) }; X <- as.matrix(new[c("x", "trt")]); u <- match(new$s, levels(s$strata)); Z <- (if (slope) cbind(1, new$x) else matrix(1, 4)) %*% A
        predictor <- function(v, link) { b <- t(low(v) %*% turboglmm:::cox_moments_cpp(s$D$data, rule, v[1:2], v[2 + seq_len(nt)], v[-seq_len(2 + nt)])$mean)[as.integer(new$g), , drop = FALSE]; e <- as.numeric((if (link) X else X - s$means[u, ]) %*% it$B %*% v[1:2]) + rowSums(Z * b); if (link) e else as.numeric(sapply(at, function(t) e + log(cumulative(v, u, t)))) }
        C <- turboglmm:::cox_moments_cpp(s$D$data, rule, it$beta, it$theta, s$alpha)$cov; own <- vapply(1:4, function(i) { z <- Z[i, ] %*% low(v0); as.numeric(z %*% matrix(C[, as.integer(new$g)[i]], K) %*% t(z)) }, 0)
        for (link in c(TRUE, FALSE)) { J <- numDeriv::jacobian(predictor, v0, link = link, method.args = list(eps = 1e-4)); l <- predictor(v0, link); se <- sqrt(rowSums((J %*% V) * J) + own); p <- predict(f, new, type = if (link) "link" else "survival", times = if (!link) at, se.fit = TRUE)
            if (!link) { se <- se * exp(l - exp(l)); l <- exp(-exp(l)) }; expect_equal(as.numeric(p$fit), l, tolerance = 1e-4); expect_equal(as.numeric(p$se.fit), se, tolerance = 5e-3) }
        k <- match(d$s, levels(s$strata)); Zd <- (if (slope) cbind(1, d$x) else matrix(1, 60)) %*% A; average <- function(v, a) { e <- as.numeric((cbind(d$x, a) - s$means[k, ]) %*% it$B %*% v[1:2]); sd <- sqrt(rowSums((Zd %*% low(v))^2)); H <- cumulative(v, k, 1.7); mean(vapply(1:60, function(i) integrate(function(z) exp(-H[i] * exp(e[i] + sd[i] * z)) * dnorm(z), -9, 9, rel.tol = 1e-9)$value, 0)) }
        g <- numDeriv::grad(function(v) average(v, 1) - average(v, 0), v0, method.args = list(eps = 1e-4)); q <- average_effects(f, "trt", times = 1.7); expect_equal(q$estimate, average(v0, 1) - average(v0, 0), tolerance = 1e-6); expect_equal(q$std.error, sqrt(sum(g * (V %*% g))), tolerance = 5e-3)
    }
})
test_that("averages for strata, subgroups, and persons are those of the single predictions", {
    f <- turboglmm(Surv(time, status) ~ rx + strata(sex) + (1 | litter), survival::rats); a <- average_predictions(f, "sex", times = c(50, 100)); for (k in c("f", "m")) { p <- predict(f, data.frame(rx = survival::rats$rx, sex = k), type = "survival", times = c(50, 100), marginal = TRUE); expect_equal(a$estimate[a$sex == k], unname(colMeans(p)), tolerance = 1e-10) }
    e <- average_effects(f, "rx", by = "sex", times = 100); rows <- survival::rats$sex == "f"; p <- function(x) mean(predict(f, data.frame(rx = x, sex = rep("f", sum(rows))), type = "survival", times = 100, marginal = TRUE)); expect_equal(e$estimate[e$sex == "f"], p(1) - p(0), tolerance = 1e-10)
    g <- turboglmm(Surv(tstart, tstop, status) ~ treat + age + enum + (1 | id), cgd, id = id); expect_message(a <- average_predictions(g, times = 200), "'enum' changes over time"); first <- cgd[!duplicated(cgd$id), ]; expect_equal(a$estimate, mean(predict(g, first, type = "survival", times = 200, marginal = TRUE)), tolerance = 1e-10)
    m <- predict(f, data.frame(rx = 0:1, sex = c("f", "m")), type = "survival", times = 100, marginal = TRUE, se.fit = TRUE); for (i in 1:2) { a <- average_predictions(f, times = 100, newdata = data.frame(rx = i - 1, sex = c("f", "m")[i])); expect_equal(unname(m$se.fit[i]), a$std.error, tolerance = 1e-6) }
})
test_that("the ratio of expected numbers of recurrent events is the hazard ratio", {
    f <- turboglmm(Surv(tstart, tstop, status) ~ treat + age + (1 | id), cgd, id = id); a <- average_effects(f, "treat", times = c(100, 300), type = "events", compare = "ratio"); expect_equal(a$estimate, rep(unname(exp(fixef(f)[1])), 2), tolerance = 1e-8); expect_equal(a$std.error, rep(sqrt(vcov(f)[1, 1]), 2), tolerance = 1e-5)
    p <- predict(f, cgd[1:3, ], type = "events", times = 300); s <- predict(f, cgd[1:3, ], type = "survival", times = 300); expect_equal(exp(-p), s, tolerance = 1e-10)
    r <- turboglmm(Surv(time, status) ~ rx + (1 | litter), female); expect_error(average_effects(r, "rx", times = 100, type = "events"), "no person in these data has more than one event")
})
test_that("times, strata, and levels outside the data are explained", {
    f <- turboglmm(Surv(time, status) ~ rx + strata(sex) + (1 | litter), survival::rats); new <- data.frame(rx = 1, sex = "f", litter = 1); expect_error(average_effects(f, "rx"), "needs 'times'.*between 34 and 104"); expect_error(average_effects(f, "rx", times = 500), "longest follow-up is 104"); expect_error(predict(f, new, type = "survival", times = -1), "nonnegative")
    expect_warning(p <- predict(f, new, type = "survival", times = c(100, 500), interval = "confidence"), "later times are missing"); expect_true(is.na(p$fit[2]) && is.finite(p$fit[1])); z <- predict(f, new, type = "survival", times = 0, se.fit = TRUE); expect_equal(unname(c(z$fit, z$se.fit)), c(1, 0))
    expect_error(predict(f, data.frame(rx = 1, litter = 1), type = "survival", times = 50), "needs the variable 'sex'"); expect_error(predict(f, data.frame(rx = 1, sex = "x", litter = 1), type = "survival", times = 50), "no stratum 'x'")
    expect_error(predict(f, transform(new, litter = 999), type = "survival", times = 50), "allow.new.levels"); a <- predict(f, transform(new, litter = 999), se.fit = TRUE, allow.new.levels = TRUE); b <- predict(f, new, se.fit = TRUE, re.form = NA); expect_equal(unname(a$se.fit^2 - b$se.fit^2), f$Sigma[[1]][1], tolerance = 1e-8)
    expect_error(predict(f, type = "response"), "not available for Cox models"); expect_error(predict(f, interval = "prediction"), "not available"); expect_error(predict(f, times = 3), "does not depend on time"); expect_error(average_effects(f, "rx", times = 50, balancing_weights = rep(1, 300)), "not available for Cox")
    expect_equal(unname(predict(f)), unname(f$linear.predictors), tolerance = 1e-10); l <- turboglmm(dist ~ speed, cars); expect_error(predict(l, times = 3), "for Cox models"); expect_error(average_effects(l, "speed", times = 3), "for Cox models")
})
test_that("results are printed and plotted, and other packages use the hazard ratio", {
    f <- turboglmm(Surv(time, status) ~ rx + (1 | litter), female); expect_output(print(average_effects(f, "rx", times = 100)), "Difference in the average survival probability, averaged over the random effects"); expect_output(print(summary(f)), "z-tests, because the covariates vary within groups")
    expect_s3_class(plot(average_predictions(f, "rx", times = seq(0, 100, 10))), "ggplot"); p <- ggplot2::ggplot_build(plot(average_effects(f, "rx", times = seq(0, 100, 10)))); expect_equal(nrow(p$data[[3]]), 11L)
    skip_if_not_installed("emmeans"); e <- as.data.frame(pairs(emmeans::emmeans(f, ~ rx, at = list(rx = 0:1)))); expect_equal(e$estimate, -unname(fixef(f)), tolerance = 1e-8); expect_equal(e$SE, sqrt(vcov(f)[1, 1]), tolerance = 1e-8)
    skip_if_not_installed("marginaleffects"); m <- suppressWarnings(marginaleffects::avg_comparisons(f, variables = "rx", type = "link")); expect_equal(m$estimate, unname(fixef(f)), tolerance = 1e-6); expect_error(suppressWarnings(marginaleffects::avg_comparisons(f, variables = "rx")), "average_predictions")
})

test_that("standard errors are finite with a very large variance and few events", {
    d <- data.frame(g = gl(10, 2), x = c(-1.19, -1, -0.66, 0.91, 0.71, 1.03, -0.3, -1.06, 0.59, -2.16, -0.03, 2.26, -1.42, 0.29, -1.02, -0.51, -0.23, 1.62, -0.66, -0.77),
                    trt = c(0, 1, 0, 0, 1, 0, 0, 1, 1, 0, 1, 0, 1, 1, 1, 0, 0, 1, 0, 1), s = rep(c("a", "b"), 10), time = 100, status = 0)
    i <- c(5, 9, 12, 14, 15); d$time[i] <- c(37.1, 21, 73.9, 3.1, 54.25); d$status[i] <- 1; d$s <- c("a", "b", "a", "b", "b", "a", "a", "b", "a", "a", "b", "a", "b", "a", "a", "b", "b", "a", "b", "b")
    f <- suppressMessages(suppressWarnings(turboglmm(Surv(time, status) ~ x + trt + strata(s) + (1 | g), d))); expect_gt(sqrt(f$Sigma$g[1]), 5)
    expect_true(all(is.finite(predict(f, se.fit = TRUE)$se.fit)))
})
