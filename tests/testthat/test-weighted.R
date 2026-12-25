set.seed(31); wd <- data.frame(id = factor(rep(1:24, times = rep(c(6, 10, 14), 8)))); wn <- nrow(wd); wd$x <- rnorm(wn); wd$z <- rnorm(wn); wd$other <- rnorm(wn)
wd$trt <- rbinom(wn, 1, plogis(0.6 * wd$x)); wd$y <- rbinom(wn, 1, plogis(-0.4 + 0.6 * wd$trt + 0.5 * wd$x + rnorm(24, sd = 0.7)[wd$id])); wd$c <- rpois(wn, exp(0.2 + 0.3 * wd$trt + 0.3 * wd$x + rnorm(24, sd = 0.4)[wd$id]))
ipw <- function(d) { e <- fitted(glm(trt ~ x, binomial, d)); ifelse(d$trt == 1, 1 / e, 1 / (1 - e)) }

test_that("the weighted effect is the average prediction plus the weighted mean residual", {
    f <- turboglmm(y ~ trt + x + (1 | id), wd, binomial); w <- ipw(wd); m <- function(k) predict(f, transform(wd, trt = k), marginal = TRUE)
    mu <- sapply(0:1, function(k) mean(m(k)) + weighted.mean((wd$y - m(k))[wd$trt == k], w[wd$trt == k])); a <- average_effects(f, "trt", balancing_weights = w, se = "robust")
    expect_equal(a$estimate, mu[2] - mu[1], tolerance = 1e-8); expect_equal(a$model.only, average_effects(f, "trt")$estimate, tolerance = 1e-8); expect_equal(average_predictions(f, "trt", balancing_weights = w, se = "robust")$estimate, mu, tolerance = 1e-8)
    expect_equal(average_effects(f, "trt", balancing_weights = w, compare = "oddsratio", se = "robust")$estimate, exp(diff(qlogis(mu))), tolerance = 1e-8); expect_equal(average_effects(f, "trt", balancing_weights = 7 * w, se = "robust")$estimate, a$estimate) # scale does not matter
    n <- ave(wd$x, wd$id, FUN = length); mc <- sapply(0:1, function(k) weighted.mean(m(k), 1 / n) + weighted.mean((wd$y - m(k))[wd$trt == k], (w / n)[wd$trt == k])); expect_equal(average_effects(f, "trt", balancing_weights = w, average_over = "clusters", se = "robust")$estimate, diff(mc), tolerance = 1e-8)
    expect_equal(average_effects(f, "trt", average_over = "clusters")$estimate, weighted.mean(m(1) - m(0), 1 / n), tolerance = 1e-6)
})
test_that("its standard errors match a direct jackknife and least squares", {
    f <- turboglmm(c ~ trt + x + (1 | id), wd, poisson, nAGQ = 5); w <- ipw(wd); est <- function(d, w) { g <- turboglmm(c ~ trt + x + (1 | id), droplevels(d), poisson, nAGQ = 5); average_effects(g, "trt", balancing_weights = w, se = "robust")$estimate }
    k <- sapply(levels(wd$id), function(l) { s <- wd$id != l; c(est(wd[s, ], w[s]), est(wd[s, ], ipw(wd[s, ]))) }); se <- function(v) sqrt(23 / 24 * sum((v - mean(v))^2))
    expect_equal(average_effects(f, "trt", balancing_weights = w)$std.error, se(k[1, ]), tolerance = 1e-4); expect_equal(average_effects(f, "trt", balancing_weights = ipw)$std.error, se(k[2, ]), tolerance = 1e-4)
    # constant weights, no covariates, no random effects: a difference in means with cluster-robust standard errors
    l <- turboglmm(c ~ trt, wd, REML = FALSE); a <- average_effects(l, "trt", balancing_weights = rep(1, wn), se = "robust", cluster = ~ id); r <- lm(c ~ trt, wd); u <- residuals(r) * ifelse(wd$trt == 1, 1 / sum(wd$trt), -1 / sum(1 - wd$trt))
    expect_equal(a$estimate, unname(coef(r)[2]), tolerance = 1e-8); expect_equal(a$std.error, sqrt(24 / 23 * sum(rowsum(u, wd$id)^2)), tolerance = 1e-6)
})
test_that("weights can use variables that are not in the model, missing rows, and subgroups", {
    f <- turboglmm(y ~ trt + x + (1 | id), wd, binomial); rule <- function(d) { stopifnot("other" %in% names(d)); ipw(d) }; expect_equal(average_effects(f, "trt", balancing_weights = rule, se = "robust")$estimate, average_effects(f, "trt", balancing_weights = ipw(wd), se = "robust")$estimate)
    d <- wd; d$x[c(4, 9)] <- NA; g <- turboglmm(y ~ trt + x + (1 | id), d, binomial); w <- rep(1, wn); w[-c(4, 9)] <- ipw(d[-c(4, 9), ]); expect_equal(average_effects(g, "trt", balancing_weights = w, se = "robust")$estimate, average_effects(g, "trt", balancing_weights = w[-c(4, 9)], se = "robust")$estimate)
    wd$s <- wd$other > 0; f <- turboglmm(y ~ trt + x + (1 | id), wd, binomial); expect_equal(nrow(average_effects(f, "trt", balancing_weights = ipw(wd), by = "s", se = "robust")), 2L); expect_output(print(average_effects(f, "trt", balancing_weights = ipw(wd), se = "robust")), "Effective numbers")
})
test_that("weightit objects set the population, and wrong use is explained", {
    f <- turboglmm(y ~ trt + x + (1 | id), wd, binomial); w <- ipw(wd); e <- function(..., text) expect_error(average_effects(f, ...), text)
    e("trt", weights = w, text = "balancing_weights.*average_weights"); e("x", balancing_weights = w, text = "few distinct values"); e("trt", balancing_weights = w[-1], text = "values, but the fit used"); e("trt", balancing_weights = -w, text = "nonnegative"); e("trt", balancing_weights = w, marginal = FALSE, text = "not available"); e("trt", balancing_weights = w, wieghts = 1, text = "unused argument")
    skip_if_not_installed("WeightIt"); W <- WeightIt::weightit(trt ~ x, wd, method = "glm", estimand = "ATT"); expect_equal(average_effects(f, "trt", balancing_weights = W, se = "robust")$estimate, average_effects(f, "trt", balancing_weights = W$weights, average_weights = wd$trt, se = "robust")$estimate)
})
