set.seed(41); td <- data.frame(id = factor(rep(1:20, each = 8)), x = rnorm(160), g = factor(rep(c("a", "b", "c", "a"), 40)), trt = rep(0:1, each = 80))
td$b <- rbinom(160, 1, plogis(-0.3 + 0.5 * td$x + 0.6 * (td$g == "b") + rnorm(20, sd = 0.9)[td$id])); td$c <- rpois(160, exp(0.4 + 0.2 * td$x + rnorm(20, sd = 0.5)[td$id])); td$y <- 1 + td$x + rnorm(20)[td$id] + rnorm(20, sd = 0.5)[td$id] * td$x + rnorm(160)

test_that("likelihood ratio and Wald tests agree with other calculations", {
    f <- turboglmm(b ~ x + g + trt + (1 | id), td, binomial); s <- turboglmm(b ~ x + trt + (1 | id), td, binomial, nAGQ = f$nAGQ)
    expect_equal(test_effects(f, "g", method = "lr")$statistic, 2 * (f$loglik - s$loglik), tolerance = 1e-5); a <- anova(f)
    expect_equal(test_effects(f, "g")$statistic, a["g", "F value"], tolerance = 1e-8); expect_equal(test_effects(f, "g")$p.value, a["g", "Pr(>F)"], tolerance = 1e-8)
    # a contrast is a test of a coefficient after recoding, and a null value is an offset
    d2 <- transform(td, g = relevel(g, "b")); r <- turboglmm(b ~ x + g + trt + (1 | id), d2, binomial, nAGQ = f$nAGQ); k <- test_effects(f, contrast = c(gc = 1, gb = -1))
    expect_equal(k$estimate, unname(fixef(r)["gc"]), tolerance = 1e-5); expect_equal(k$std.error, sqrt(vcov(r)["gc", "gc"]), tolerance = 1e-4)
    o <- turboglmm(b ~ g + trt + offset(0.4 * x) + (1 | id), td, binomial, nAGQ = f$nAGQ); expect_equal(test_effects(f, "x", null = 0.4, method = "lr")$statistic, 2 * (f$loglik - o$loglik), tolerance = 1e-4)
    expect_equal(nrow(test_effects(f, joint = FALSE)), 3L); expect_error(test_effects(f, "z"), "no such term"); expect_error(test_effects(f, contrast = c(q = 1)), "no such coefficient"); expect_output(print(test_effects(f, "g")), "Wald test")
})
test_that("the score test agrees with glm and is close to the likelihood ratio test", {
    f <- turboglmm(c ~ x + g, td, poisson); g <- glm(c ~ x + g, poisson, td, epsilon = 1e-14); expect_equal(test_effects(f, "g", method = "score")$statistic, anova(update(g, . ~ . - g), g, test = "Rao")$Rao[2], tolerance = 1e-5)
    m <- turboglmm(c ~ x + g + (1 | id), td, poisson); expect_equal(test_effects(m, "x", method = "score")$statistic, test_effects(m, "x", method = "lr")$statistic, tolerance = 0.1)
})
test_that("the sign-flip test enumerates the sign changes of few clusters and is reproducible", {
    d <- droplevels(td[as.integer(td$id) <= 8, ]); m <- turboglmm(c ~ x + (1 | id), d, poisson); p <- test_effects(m, "x", method = "flip"); expect_equal(p$p.value * 128, round(p$p.value * 128), tolerance = 1e-10)
    m <- turboglmm(c ~ x + g + (1 | id), td, poisson); set.seed(5); a <- runif(1); set.seed(5); p <- test_effects(m, "g", method = "flip"); expect_equal(runif(1), a); expect_equal(p, test_effects(m, "g", method = "flip"))
    expect_equal(p$statistic, test_effects(m, "g", method = "score")$statistic, tolerance = 1e-3); b <- test_effects(m, "x", method = "bootstrap", nsim = 39); expect_true(b$p.value >= 1 / 40 && b$p.value <= 1)
})
test_that("tests of random effects use the boundary distribution", {
    f <- turboglmm(y ~ x + (1 + x | id), td); s <- turboglmm(y ~ x + (1 | id), td); r <- test_random(f); x <- 2 * (f$loglik - s$loglik); expect_equal(r$statistic, x, tolerance = 1e-6)
    expect_equal(r$p.value, mean(pchisq(x, 1:2, lower.tail = FALSE)), tolerance = 1e-8); b <- turboglmm(b ~ x + (1 | id), td, binomial); expect_gt(b$nAGQ, 1L); r <- test_random(b); g <- glm(b ~ x, binomial, td)
    expect_equal(r$statistic, 2 * (b$loglik - as.numeric(logLik(g))), tolerance = 1e-5); expect_equal(r$p.value, pchisq(r$statistic, 1, lower.tail = FALSE) / 2)
    expect_match(test_random(turboglmm(y ~ x + (1 + x | id) + (0 + g | trt), td))$reference[2], "chi-squared|conservative")
})
test_that("average predictions and effects match direct calculations", {
    f <- turboglmm(b ~ x * trt + g + (1 | id), td, binomial); s <- exp(f$varpar[[1]]); u <- seq(-8, 8, length.out = 2001); w <- dnorm(u) / sum(dnorm(u))
    avg <- function(t, sd = s) { e <- as.numeric(model.matrix(~ x * trt + g, transform(td, trt = t)) %*% fixef(f)); mean(plogis(outer(e, sd * u, "+")) %*% w) }
    a <- average_predictions(f, "trt"); expect_equal(a$estimate, c(avg(0), avg(1)), tolerance = 1e-7); e <- average_effects(f, "trt"); expect_equal(e$estimate, avg(1) - avg(0), tolerance = 1e-6)
    expect_equal(average_effects(f, "trt", compare = "oddsratio")$estimate, exp(qlogis(avg(1)) - qlogis(avg(0))), tolerance = 1e-6); expect_equal(average_effects(f, "trt", marginal = FALSE)$estimate, avg(1, 0) - avg(0, 0), tolerance = 1e-6)
    p <- predict(f, transform(td, trt = 1), marginal = TRUE, se.fit = TRUE); expect_equal(average_predictions(f, "trt", 1, newdata = td[3, ])$std.error, unname(p$se.fit[3]), tolerance = 1e-5)
    # identity link: the slope is the coefficient, with its standard error and degrees of freedom
    l <- turboglmm(y ~ x + g + (1 | id), td); e <- average_effects(l, "x"); expect_equal(e$estimate, unname(fixef(l)["x"]), tolerance = 1e-6); expect_equal(e$std.error, sqrt(vcov(l)["x", "x"]), tolerance = 1e-6); expect_equal(e$conf.low, confint(l)["x", 1], tolerance = 1e-5)
    expect_equal(nrow(average_effects(f, "g", by = "trt")), 4L); expect_error(average_effects(f, "id"), "not in the model|must be"); expect_error(average_predictions(f, "x"), "'values' is needed"); expect_output(print(e), "Average slope")
    z <- turboglmm(c ~ log(x + 10) + trt + (1 | id), td, poisson); expect_true(is.finite(average_effects(z, "x")$estimate)) # a transformed variable
})
test_that("the limits of average predictions are possible values of the mean", {
    set.seed(6120); d <- data.frame(id = factor(rep(1:25, each = 8)), x = rnorm(200)); d$y <- rbinom(200, 1, plogis(-4)); d$y[1:2] <- 1; d$k <- rpois(200, 0.03); d$k[3] <- 1
    f <- turboglmm(y ~ x + (1 | id), d, binomial); a <- average_predictions(f, level = 0.999); q <- qt(0.9995, turboglmm:::effect_df(f, NULL))
    expect_lt(a$estimate - q * a$std.error, 0); expect_gt(a$conf.low, 0); expect_lt(a$conf.high, 1)
    expect_equal(qlogis(a$conf.high) - qlogis(a$estimate), q * a$std.error / (a$estimate * (1 - a$estimate)), tolerance = 1e-8)
    p <- average_predictions(turboglmm(k ~ x + (1 | id), d, poisson), level = 0.999); expect_gt(p$conf.low, 0); expect_equal(p$conf.low * p$conf.high, p$estimate^2, tolerance = 1e-8)
    g <- average_predictions(turboglmm(y ~ x + (1 | id), td)); expect_equal(g$conf.low + g$conf.high, 2 * g$estimate, tolerance = 1e-10)
    m <- turboglmm:::mean_limits("binomial", c(-0.01, 0.2), c(0.02, 0.05), 2); expect_equal(m[[1]][1], -0.05); expect_equal(m[[2]][1], 0.03); expect_gt(m[[1]][2], 0.1)
})
test_that("profile intervals for standard deviations are at the critical value of the profile", {
    f <- turboglmm(y ~ x + (1 | id), td, REML = FALSE); ci <- confint(f, method = "profile", component = "varpar"); cut <- qchisq(0.95, 1) / 2
    prof <- function(s) { V <- function(l) { S <- diag(l, 160) + s^2 * outer(td$id, td$id, "=="); X <- cbind(1, td$x); Si <- solve(S); b <- solve(t(X) %*% Si %*% X, t(X) %*% Si %*% td$y); r <- td$y - X %*% b; 0.5 * (determinant(S)$modulus + sum(r * (Si %*% r)) + 160 * log(2 * pi)) }; optimize(V, c(0.3, 6), tol = 1e-8)$objective }
    expect_equal(prof(ci[1]) + f$loglik, cut, tolerance = 2e-3, ignore_attr = TRUE); expect_equal(prof(ci[2]) + f$loglik, cut, tolerance = 2e-3, ignore_attr = TRUE)
    set.seed(3); d <- data.frame(id = factor(rep(1:10, each = 5)), y = rnorm(50)); z <- confint(turboglmm(y ~ 1 + (1 | id), d), method = "profile", component = "varpar"); expect_equal(z[1], 0)
    # an estimate of zero has a finite upper limit, which is again at the critical value
    for (s in c(5, 8, 23)) { set.seed(s); d <- data.frame(id = factor(rep(1:12, each = 6)), y = rnorm(72)); f <- turboglmm(y ~ 1 + (1 | id), d, REML = FALSE); u <- confint(f, method = "profile", component = "varpar")[2]
        p <- function(v) optimize(function(l) { S <- diag(l, 72) + v^2 * outer(d$id, d$id, "=="); Si <- solve(S); b <- sum(Si %*% d$y) / sum(Si); 0.5 * (determinant(S)$modulus + sum((d$y - b) * (Si %*% (d$y - b))) + 72 * log(2 * pi)) }, c(0.2, 4), tol = 1e-9)$objective; expect_equal(p(u) + f$loglik, cut, tolerance = 3e-3, ignore_attr = TRUE) }
})
test_that("the summary has the familiar layout", {
    f <- turboglmm(b ~ x + g + (1 | id), td, binomial); o <- capture.output(print(summary(f))); for (k in c("Generalized linear mixed model fit by", " Family: binomial", "Scaled residuals", "Random effects:", "Number of obs: 160, groups:  id, 20", "Fixed effects:", "Pr\\(>\\|t\\|\\)", "Correlation of Fixed Effects")) expect_true(any(grepl(k, o)), info = k)
    expect_output(print(summary(turboglmm(y ~ x + (1 | id), td))), "REML criterion at convergence"); expect_false(any(grepl("Correlation of", capture.output(print(summary(f), correlation = FALSE)))))
})
