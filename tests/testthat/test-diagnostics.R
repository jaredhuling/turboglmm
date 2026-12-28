dg <- local({ set.seed(3); n <- 300; d <- data.frame(id = factor(rep(1:15, each = 20)), b = factor(sample(8, n, TRUE)), x = rnorm(n), a = factor(sample(c("u", "v", "w"), n, TRUE)))
    d$g <- factor(as.integer(d$id) %% 2); d$y <- 0.5 * d$x + rnorm(15)[d$id] + 0.5 * rnorm(8)[d$b] + rnorm(n); d$z <- rbinom(n, 1, plogis(d$y)); d })

test_that("leverages and Cook's distances agree with lme4 and a dense calculation", {
    f <- turboglmm(z ~ x + (1 | id) + (1 | b), dg, binomial("probit")); s <- exp(f$varpar); e <- f$linear.predictors
    T <- cbind(s[1] * model.matrix(~ 0 + id, dg), s[2] * model.matrix(~ 0 + b, dg), 1, dg$x); l <- function(e) pnorm((2 * dg$z - 1) * e, log.p = TRUE)
    w <- -(l(e + 1e-4) - 2 * l(e) + l(e - 1e-4)) / 1e-8; H <- crossprod(T, w * T) + diag(rep(c(1, 0), c(23, 2)))
    expect_equal(unname(hatvalues(f)), unname(w * rowSums((T %*% solve(H)) * T)), tolerance = 1e-5)
    skip_if_not_installed("lme4"); m <- lme4::lmer(y ~ x * a + (x | id) + (1 | b), dg); f <- turboglmm(y ~ x * a + (x | id) + (1 | b), dg)
    expect_equal(hatvalues(f), hatvalues(m), tolerance = 1e-3); expect_equal(cooks.distance(f), cooks.distance(m), tolerance = 1e-3)
})
test_that("influence() equals separate fits", {
    d1 <- dg; contrasts(d1$a) <- contr.sum(3); f <- turboglmm(y ~ a + g + (1 | id), d1, REML = FALSE); i <- influence(f)
    r <- turboglmm(y ~ a + g + (1 | id), d1[d1$id != "4", ], REML = FALSE)
    expect_equal(i$coefficients["4", ], fixef(r), tolerance = 1e-5); expect_equal(i$varpar["4", ], r$varpar, tolerance = 1e-4, ignore_attr = TRUE)
    b <- fixef(r) - fixef(f); expect_equal(cooks.distance(i)[["4"]], sum(b * solve(vcov(f), b)) / 4, tolerance = 1e-4)
    expect_equal(dfbetas(i)["4", ], b / sqrt(diag(vcov(f))), tolerance = 1e-4); expect_equal(cooks.distance(f, ~ id), cooks.distance(i)); expect_output(print(i), "Influence of the 15 groups")
    j <- influence(turboglmm(z ~ x + (1 | id) + (1 | b), dg, binomial), ~ b); expect_equal(nrow(j$coefficients), 8L); expect_equal(sum(j$nobs), 300L)
})
test_that("Anova() agrees with car", {
    skip_if_not_installed("car"); skip_if_not_installed("lme4"); m <- lme4::lmer(y ~ x * a + g + (1 | id), dg); f <- turboglmm(y ~ x * a + g + (1 | id), dg)
    for (t in c("II", "III")) { A <- car::Anova(m, type = t); B <- car::Anova(f, type = t, test.statistic = "Chisq"); expect_equal(A$Chisq, B$Chisq, tolerance = 1e-4); expect_equal(rownames(A), rownames(B)) }
    F <- car::Anova(f); expect_equal(F$F * F$Df, car::Anova(f, test.statistic = "Chisq")$Chisq); expect_named(F, c("F", "Df", "Df.res", "Pr(>F)"))
})
test_that("a linear model without random effects agrees with lm()", {
    f <- turboglmm(y ~ x + a, dg); m <- lm(y ~ x + a, dg) # the default is REML
    expect_equal(sigma(f), sigma(m), tolerance = 1e-5); expect_equal(as.numeric(logLik(f)), as.numeric(logLik(m, REML = TRUE)), tolerance = 1e-8)
    expect_equal(coef(summary(f))[, c(1, 2, 4, 5)], coef(summary(m)), tolerance = 1e-4, ignore_attr = TRUE); expect_equal(unname(coef(summary(f))[, "df"]), rep(296, 4))
    expect_equal(confint(f), confint(m), tolerance = 1e-4); expect_equal(hatvalues(f), hatvalues(m), tolerance = 1e-8); expect_equal(cooks.distance(f), cooks.distance(m), tolerance = 1e-4)
    expect_output(print(f), "Linear model fit by REML")
})
test_that("models without fixed effects keep their variance parameters", {
    f <- turboglmm(z ~ 0 + (1 | id), dg, binomial); expect_equal(unname(predict(f, marginal = TRUE)[1]), 0.5)
    expect_equal(nrow(confint(turboglmm(y ~ 0 + (1 | id), dg), component = "varpar", method = "boot", nsim = 5)), 1L)
})
test_that("the plots can be drawn", {
    grDevices::pdf(NULL); on.exit(grDevices::dev.off())
    expect_silent(print(plot(turboglmm(z ~ x + (1 | id), dg, binomial)))); expect_silent(print(plot(influence(turboglmm(y ~ x + (1 | id), dg)))))
    o <- dg; o$k <- cut(o$y, c(-Inf, -1, 1, Inf)); expect_silent(print(plot(turboglmm(k ~ x + (1 | id), o, cumulative))))
})
