# Power of planned studies. exact_t() is the power of the two-sample t test for group means, which is the exact test in a balanced
# Gaussian design with whole groups assigned.
exact_t <- function(G, m, icc, delta) { n <- delta / sqrt((icc + (1 - icc) / m) * 4 / G); q <- qt(0.975, G - 2); pt(-q, G - 2, n) + pt(q, G - 2, n, lower.tail = FALSE) }
trial <- function(..., groups = 20, per_group = 10) plan_study(y ~ trt + (1 | g), ..., groups = groups, per_group = per_group, treatment = "trt", assigned = "g")

test_that("the power in balanced Gaussian designs agrees with the exact power", {
    p <- trial(means = c(0, 0.5), icc = 0.05, total_sd = 1); r <- power(p, groups = c(20, 40), nsim = 1500, seed = 11)
    e <- exact_t(c(20, 40), 10, 0.05, 0.5); expect_lt(max(abs(r$power - e) / sqrt(e * (1 - e) / 1500)), 3.5)
    expect_true(all(r$conf.low < r$power & r$power < r$conf.high)); expect_true(all(r$false.positive > 0.025 & r$false.positive < 0.075)); expect_equal(r$failed, c(0, 0))
    b <- binom.test(round(r$power[1] * 1500), 1500)$conf.int; expect_equal(c(r$conf.low[1], r$conf.high[1]), as.numeric(b))
    # median width of the interval: 2 q sqrt(4 / G) times the median of the estimated standard deviation of a group mean
    w <- 2 * qt(0.975, 38) * sqrt((0.05 + 0.95 / 10) * 4 / 40 * qchisq(0.5, 38) / 38); expect_equal(r$width[2], w, tolerance = 0.02)
})

test_that("solutions agree with those from the exact power", {
    skip_on_cran()
    p <- trial(means = c(0, 0.5), icc = 0.05, total_sd = 1)
    d <- uniroot(function(d) exact_t(20, 10, 0.05, d) - 0.8, c(0.1, 2))$root; a <- power(p, find = "effect", nsim = 1500, seed = 12, null = FALSE); s <- attr(a, "solutions")[[1]]
    expect_equal(s$value, d, tolerance = 0.05); expect_true(s$limits[1] < s$value && s$value < s$limits[2]); expect_equal(a$mean.1, s$value); expect_equal(a$power, 0.8, tolerance = 0.06)
    G <- min(which(exact_t(1:200 + 2, 10, 0.05, 0.5) >= 0.9)) + 2; s <- attr(power(p, find = "groups", target = 0.9, nsim = 1500, seed = 13, null = FALSE), "solutions")[[1]]; expect_lt(abs(s$value - G), 3.5)
    m <- min(which(exact_t(20, 1:200, 0.05, 0.6) >= 0.9)); p6 <- trial(means = c(0, 0.6), icc = 0.05, total_sd = 1)
    s <- attr(power(p6, find = "per_group", target = 0.9, nsim = 1500, seed = 14, null = FALSE), "solutions")[[1]]; expect_lt(abs(s$value - m), 4)
    i <- uniroot(function(i) exact_t(20, 10, i, 0.6) - 0.8, c(0.001, 0.9))$root; s <- attr(power(p6, find = "icc", nsim = 1500, seed = 15, null = FALSE), "solutions")[[1]]; expect_lt(abs(s$value - i), 0.025)
    both <- power(p, find = "effect", direction = "both", nsim = 400, seed = 16, null = FALSE); expect_lt(both$mean.1[1], 0); expect_gt(both$mean.1[2], 0); expect_output(print(both), "Smallest detectable effect")
    w <- power(p, find = "groups", width = 0.5, nsim = 400, seed = 17, null = FALSE); expect_lt(abs(w$width - 0.5), 0.04)
})

test_that("targets that cannot be reached are reported with the limit of the power", {
    p <- trial(means = c(0, 0.3), icc = 0.1, total_sd = 1); r <- power(p, find = "per_group", target = 0.9, nsim = 100, seed = 3); s <- attr(r, "solutions")[[1]]
    expect_false(s$reached); expect_equal(s$limit, exact_t(20, 1e9, 0.1, 0.3), tolerance = 1e-6); expect_output(print(r), "cannot reach 0.9 with 20 groups"); expect_equal(nrow(r), 0L)
    r <- power(p, find = "per_group", width = 0.2, nsim = 100, seed = 3); expect_output(print(r), "cannot be reduced to 0.2")
    expect_output(print(power(p, find = "icc", target = 0.99, nsim = 100, seed = 3)), "not reached for any intraclass correlation")
    skip_on_cran() # the limits under maximum likelihood, and with a random slope of the treatment, against very large groups
    q <- trial(family = poisson, means = c(20, 30), sd = 0.4, groups = 12); l <- turboglmm:::size_limit(q, q$study, 0.05); r <- power(q, per_group = 400, nsim = 1500, seed = 4, null = FALSE)
    expect_lt(abs(r$power - l$power), 0.045); expect_equal(r$width, l$width, tolerance = 0.05)
    u <- plan_study(y ~ trt + (1 + trt | g), family = poisson, groups = 12, per_group = 10, treatment = "trt", assigned = "observation", means = c(20, 26), sd = list(g = c(0.4, 0.25)))
    l <- turboglmm:::size_limit(u, u$study, 0.05); r <- power(u, per_group = 500, nsim = 1000, seed = 5, null = FALSE); expect_lt(abs(r$power - l$power), 0.05)
})

test_that("the requested means, risks, and correlations are those of the simulated data", {
    # moments of simulated responses: means by arm and the product moment of two members of a group
    check <- function(fam, means, icc, disp = NULL) {
        p <- trial(family = fam, means = means, icc = icc, dispersion = disp, groups = 4000, per_group = 8); s <- p$study; set.seed(7); y <- turboglmm:::simulate.turboglmm(s$object)[[1]]; d <- s$setup$data
        for (a in 0:1) { Y <- matrix(y[d$trt == a], 8); m <- mean(Y); se <- sd(colMeans(Y)) / sqrt(ncol(Y)); expect_lt(abs(m - means[a + 1]), 5 * se)
            pair <- (colSums(Y - m)^2 - colSums((Y - m)^2)) / 56; z <- pair - s$icc[a + 1] * colMeans((Y - m)^2); expect_lt(abs(mean(z)) / (sd(z) / sqrt(length(z))), 5) } # many comparisons of skewed quantities
        expect_equal(s$icc[1], icc, tolerance = 1e-6); expect_equal(s$means, means, tolerance = 1e-8)
    }
    check(binomial(), c(0.3, 0.2), 0.05); check(binomial("probit"), c(0.05, 0.1), 0.1); check(poisson(), c(2, 3), 0.2); check(nbinom2(), c(2, 1.5), 0.1, 2); check(nbinom1(), c(2, 3), 0.1, 1)
    check(Gamma("log"), c(1, 2), 0.1, 0.5); check(beta_family(), c(0.3, 0.5), 0.1, 5)
    # logit-normal mean by numerical integration
    s <- trial(family = binomial, means = c(0.3, 0.2), sd = 0.8)$study; b <- s$object$coefficients; f <- function(e) integrate(function(u) plogis(e + 0.8 * u) * dnorm(u), -10, 10, rel.tol = 1e-10)$value
    expect_equal(c(f(b[[1]]), f(b[[1]] + b[[2]])), c(0.3, 0.2), tolerance = 1e-7)
    # log link: E exp(b) = exp(s^2 / 2), and Var = m^2 (exp(s^2) - 1)
    s <- trial(family = poisson, means = c(2, 3), sd = 0.5)$study; expect_equal(unname(s$object$coefficients), c(log(2) - 0.125, log(1.5)), tolerance = 1e-8); V <- 4 * (exp(0.25) - 1); expect_equal(s$icc[1], V / (V + 2), tolerance = 1e-8)
    expect_error(trial(family = nbinom2, means = c(2, 3), icc = 0.4, dispersion = 0.5), "below 0.333")
    # other covariates, a random slope, and zero inflation are part of the mean
    d <- expand.grid(i = 1:10, g = 1:3000); d$trt <- d$g %% 2; d$x <- rep(c(-1, 1), length.out = nrow(d)); set.seed(8)
    p <- plan_study(y ~ trt * x + (1 + x | g), data = d, family = poisson, ziformula = ~ 1, treatment = "trt", means = c(2, 3), coefficients = c(x = 0.3, "trt:x" = 0.1), sd = list(g = matrix(c(0.2, 0.05, 0.05, 0.1), 2)), extra = list(zi = -1))
    y <- turboglmm:::simulate.turboglmm(p$study$object)[[1]]; m <- tapply(y, list(d$g, d$trt), mean); se <- apply(m, 2, sd, na.rm = TRUE) / sqrt(1500); expect_true(all(abs(colMeans(m, na.rm = TRUE) - c(2, 3)) < 4 * se))
})

test_that("the results are the same for a seed, whatever the number of processes, and the random numbers of the session are left alone", {
    skip_on_os("windows"); p <- trial(family = binomial, means = c(0.3, 0.15), icc = 0.05)
    a <- power(p, nsim = 40, seed = 5); expect_equal(power(p, nsim = 40, seed = 5, cores = 2), a); if (!nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_"))) expect_equal(power(p, nsim = 40, seed = 5, cores = 3), a); expect_false(identical(power(p, nsim = 40, seed = 6)$width, a$width))
    f <- function(k) as.data.frame(power(p, find = "groups", nsim = 40, seed = 5, cores = k)); expect_equal(f(1), f(2))
    set.seed(1); x <- runif(1); set.seed(1); power(p, nsim = 20, seed = 5); expect_equal(runif(1), x)
    set.seed(9); a <- power(p, nsim = 20); set.seed(9); expect_equal(power(p, nsim = 20), a)
})

test_that("failed fits count as studies without a rejection and are reported", {
    # in small samples, one of the outer categories often does not occur, and the ordinal model cannot be fitted
    p <- trial(family = cumulative, coefficients = c(trt = 0), sd = 0.3, extra = list(thresholds = c(-3, 3)), groups = 4, per_group = 3); r <- power(p, nsim = 60, seed = 2, null = FALSE); expect_gt(r$failed, 0); expect_lte(r$power, 1 - r$failed / 60); expect_output(print(r), "Failed fits")
    r <- cbind(c(p = 0.01, estimate = 1, width = 1), c(NA, NA, NA), c(0.5, 1, 3)); s <- turboglmm:::summarize_studies(r, 0.05); expect_equal(c(s$power, s$failed, s$width), c(1 / 3, 1, 2))
})

test_that("plans accept data frames, fitted models, unequal sizes, and all families that can be simulated", {
    d <- expand.grid(month = 0:4, patient = 1:30); d$trt <- as.integer(d$patient > 15); d$site <- d$patient %% 6
    p <- plan_study(score ~ month * trt + (1 + month | patient) + (1 | site), data = d, treatment = "trt", coefficients = c("(Intercept)" = 50, month = 0, trt = 0, "month:trt" = 2), sd = list(patient = c(8, 1), site = 2), residual_sd = 5, test = "month:trt")
    r <- power(p, nsim = 40, seed = 1); expect_equal(r$coefficient, 2); expect_gt(r$power, 0.4); expect_output(print(p), "patient 30, site 6"); expect_equal(p$assigned, "patient")
    v <- trial(means = c(0, 1), sd = 0.5, residual_sd = 1, groups = 8, per_group = c(5, 10, 15)); expect_equal(as.integer(table(v$study$setup$data$g)), c(5, 10, 15, 5, 10, 15, 5, 10)); r <- power(v, per_group = 20, nsim = 20, seed = 1); expect_equal(r$per_group, 18.75)
    expect_equal(mean(trial(means = c(0, 1), sd = 0.5, residual_sd = 1, groups = 12, allocation = 0.25, per_group = 4)$study$setup$data$trt), 0.25)
    set.seed(5); e <- data.frame(id = gl(30, 6), a = rep(c("n", "y"), 90)); e$y <- rnbinom(180, mu = exp(1 + 0.2 * (e$a == "y") + rnorm(30, 0, 0.4)[e$id]), size = 3); f <- turboglmm(y ~ a + (1 | id), e, nbinom2())
    u <- plan_study(f, treatment = "a", means = c(3, 4)); expect_equal(u$study$n, 180L); expect_equal(u$study$object$aux$disp, f$aux$disp); expect_equal(u$study$object$Sigma, f$Sigma); expect_s3_class(power(u, nsim = 20, seed = 1), "turboglmm_power")
    u <- plan_study(f, treatment = "a", means = c(3, 4), groups = 50, per_group = 4, assigned = "observation"); expect_equal(u$study$n, 200L)
    expect_error(plan_study(f), "restates its p-value"); expect_error(power(f), "restates its p-value")
    skip_on_cran()
    all <- list(list(nbinom1(), 1), list(Gamma("log"), 0.5), list(beta_family(), 5), list(tweedie(), 1, list(shape = 1.5)), list(betabinomial(), 5), list(truncated_poisson()), list(t_family(), 1, list(shape = 5)), list(lognormal(), 0.5),
                list(inverse.gaussian("log"), 0.3), list(ordbeta(), 5, list(thresholds = c(lower = -2, upper = 2))))
    for (z in all) { m <- if (z[[1]]$family %in% c("beta", "betabinomial", "ordbeta")) c(0.4, 0.55) else c(2, 3); q <- trial(family = z[[1]], means = m, sd = 0.3, dispersion = if (length(z) > 1) z[[2]], extra = if (length(z) > 2) z[[3]])
        r <- power(q, nsim = 40, seed = 3); expect_gt(r$power, r$false.positive); expect_equal(r$failed, 0); expect_equal(c(r$mean.0, r$mean.1), m, tolerance = 1e-6) }
    o <- trial(family = cumulative, coefficients = c(trt = 1.5), sd = 0.5, extra = list(thresholds = c(-1, 0, 1))); expect_gt(power(o, nsim = 40, seed = 3)$power, 0.5)
    for (t in c("difference", "ratio", "oddsratio")) { q <- trial(family = binomial, means = c(0.3, 0.15), sd = 0.3, test = t); expect_s3_class(power(q, nsim = 20, seed = 3), "turboglmm_power") }
    v <- d; v$v <- 2; k <- plan_study(score ~ trt + (1 | patient), data = v, treatment = "trt", means = c(0, 1), sd = 1, dispformula = ~ 0 + offset(log(v))); expect_gt(power(k, nsim = 40, seed = 3)$power, 0.2) # known residual variances
    x <- power(trial(means = c(0, 0.5), icc = 0.05, total_sd = 1), groups = c(10, 20), per_group = c(5, 10), nsim = 20, seed = 1); expect_equal(nrow(x), 4L); expect_output(print(x[, c("groups", "power")]), "groups power"); pdf(NULL); expect_silent(print(plot(x))); dev.off(); expect_error(plot(power(u, nsim = 20, seed = 1)), "several values")
})

test_that("mistakes in a plan are reported", {
    ok <- function(...) do.call(plan_study, utils::modifyList(list(formula = y ~ trt + (1 | g), groups = 10, per_group = 5, treatment = "trt", assigned = "g", means = c(0, 1), sd = 1, residual_sd = 1), list(...))); expect_s3_class(ok(), "turboglmm_plan")
    expect_error(ok(formula = log(y) ~ trt + (1 | g)), "name of the planned response"); expect_error(ok(formula = y ~ trt), "random effect"); expect_error(ok(formula = y ~ trt + x + (1 | g)), "one row for each planned observation")
    expect_error(ok(treatment = "z"), "fixed part"); expect_error(ok(assigned = NULL), "state in 'assigned'"); expect_error(ok(assigned = "h"), "must be \"g\""); expect_error(ok(groups = 1), "at least 2"); expect_error(ok(per_group = 2.5), "whole numbers")
    expect_error(ok(means = 1:3), "two values"); expect_error(ok(sd = NULL), "variation between groups"); expect_error(ok(icc = 0.1), "either 'sd' or 'icc'"); expect_error(ok(residual_sd = NULL), "'residual_sd' or 'total_sd'"); expect_error(ok(residual_sd = NULL, total_sd = 0.5), "larger than 'sd'")
    expect_error(ok(coefficients = c(trt = 1)), "leave it out"); expect_error(ok(coefficients = c(z = 1)), "no coefficient named"); expect_error(ok(means = NULL), "needs values for"); expect_error(ok(family = binomial(), residual_sd = NULL), "between 0 and 1")
    expect_error(ok(family = nbinom2(), means = c(1, 2)), "value for 'dispersion'"); expect_error(ok(weights = 1), "'weights' is not available"); expect_error(ok(test = "z"), "'test' must be"); expect_error(ok(sd = list(h = 1)), "names of 'sd'"); expect_error(ok(sd = c(1, 2)), "needs 1 nonnegative")
    expect_error(ok(family = cumulative(), residual_sd = NULL), "thresholds"); expect_error(plan_study(y ~ trt + (1 | g), poisson()), "must be a data frame")
    p <- ok(); expect_error(power(p, nsim = 5), "at least 20"); expect_error(power(p, target = 0.01, find = "groups"), "larger than 'alpha'"); expect_error(power(p, find = "groups", groups = 10), "leave out its value"); expect_error(power(p, find = "effect", per_group = 1:3), "single values")
    expect_error(power(ok(means = 0)), "mean with treatment"); expect_error(power(ok(means = c(0, 0)), find = "groups"), "has no effect"); expect_error(power(p, find = "effect", width = 1), "does not determine"); expect_error(power(p, grops = 3), "unused argument")
    expect_error(power(ok(assigned = "observation"), find = "icc"), "whole groups are assigned")
})

test_that("stats::power() still creates link functions", {
    expect_equal(power(0.5)$name, stats::power(0.5)$name); expect_equal(power()$name, "identity"); expect_error(power(iris), "plan_study"); expect_equal(power(lambda = 1 / 3)$linkfun(8), 2)
})

test_that("tests with different degrees of freedom are compared on the same studies", {
    p <- trial(means = c(0, 0.5), icc = 0.05, total_sd = 1, groups = 6); r <- power(p, ddf = c("auto", "asymptotic"), nsim = 60, seed = 5)
    expect_identical(r$ddf, c("auto", "asymptotic")); expect_true(r$power[2] >= r$power[1]); expect_equal(r$power[2], power(p, ddf = "asymptotic", nsim = 60, seed = 5)$power); expect_output(print(r), "asymptotic"); expect_error(plot(r), "several values")
    expect_s3_class(plot(power(p, groups = c(6, 8), ddf = c("auto", "asymptotic"), nsim = 20, seed = 5)), "ggplot")
    expect_error(power(p, ddf = c("auto", "asymptotic"), find = "groups", nsim = 60), "single values")
})
