rows <- function(f) { d <- check_fit(f); d[d$check == "tests of coefficients", ] }
ve <- turboglmm:::varying_effects
varying <- function(seed, m = 30, k = 12, slope = 0.5) { set.seed(seed); d <- data.frame(id = factor(rep(seq_len(m), each = k)), x = rnorm(m * k), z = rnorm(m * k), t = rep(rep(0:1, length.out = m), each = k)); d$y <- rpois(m * k, exp(0.5 + 0.2 * d$x + rnorm(m, sd = 0.5)[d$id] + slope * rnorm(m)[d$id] * d$x)); d }

test_that("an effect that varies between groups is reported, and a constant effect is not", {
    d <- varying(8201); f <- turboglmm(y ~ x + z + t + (1 | id), d, poisson); r <- rows(f); expect_equal(r$status, "problem"); expect_match(r$detail, "(x | id)", fixed = TRUE); expect_output(print(summary(f)), "p-value")
    g <- turboglmm(y ~ x + z + t + (1 + x | id), d, poisson); expect_equal(rows(g)$status, "ok"); expect_false(any(grepl("p-value", capture.output(print(summary(g)))))); expect_equal(ve(g)$effects$term, "z") # t is constant within the groups
    n <- varying(8202, slope = 0); f0 <- turboglmm(y ~ x + z + t + (1 | id), n, poisson); expect_equal(rows(f0)$status, "ok"); expect_no_match(paste(capture.output(print(summary(f0))), collapse = " "), "p-value of")
    b <- turboglmm(y ~ t + (1 | id), d, poisson); expect_equal(nrow(rows(b)), 0L) # only a covariate of the groups
    few <- turboglmm(y ~ x + (1 | id), varying(8203, 8, 10, slope = 0), poisson); expect_equal(rows(few)$status, "note"); expect_match(rows(few)$detail, "With 8 levels"); expect_false(any(grepl("p-value of", capture.output(print(summary(few))))))
    d$w <- 2 + 0.5 * d$x + rnorm(30)[d$id] + rnorm(30)[d$id] * d$x + rnorm(360); expect_equal(rows(turboglmm(w ~ x + (1 | id), d))$status, "problem")
    set.seed(8204); d$c <- rnbinom(360, mu = exp(1 + rnorm(30, sd = 0.4)[d$id]), size = 1); o <- turboglmm(c ~ x + (1 | id), d, poisson); expect_match(rows(o)$detail, "overdispersion"); expect_output(print(summary(o)), "Poisson")
})
test_that("the statistic is the likelihood ratio of the model with an additional random slope", {
    d <- varying(8205); f <- turboglmm(y ~ x + (1 | id), d, poisson); d$s <- d$x - ave(d$x, d$id); full <- turboglmm(y ~ x + (1 | id) + (0 + s | id), d, poisson, nAGQ = f$nAGQ)
    expect_equal(ve(f)$statistics$statistic, as.numeric(2 * (logLik(full) - logLik(f))), tolerance = 1e-5); expect_equal(ve(f)$statistics$sd, sqrt(full$Sigma[[2]][1]), tolerance = 1e-3)
    d$h <- factor(rep(1:6, 60)); two <- turboglmm(y ~ x + (1 | id) + (1 | h), d, poisson); expect_setequal(ve(two)$effects$group, c("id", "h")); expect_true("id" %in% ve(two)$found$group)
})
test_that("the messages do not depend on units, order, names, coding, or the effect itself", {
    d <- varying(8206); d$a <- factor(rep(c("u", "v", "w"), 120)); s <- function(f) max(ve(f)$statistics$statistic); f <- turboglmm(y ~ x + a + (1 | id), d, poisson); s0 <- s(f)
    u <- d; u$x <- 1e3 * u$x + 5e4; expect_equal(s(turboglmm(y ~ x + a + (1 | id), u, poisson)), s0, tolerance = 1e-4); set.seed(8207); o <- d[sample(360), ]; expect_equal(s(turboglmm(y ~ x + a + (1 | id), o, poisson)), s0, tolerance = 1e-5)
    r <- d; names(r)[2] <- "height"; levels(r$id) <- paste0("z", 30:1); expect_equal(s(turboglmm(y ~ height + a + (1 | id), r, poisson)), s0, tolerance = 1e-5)
    c2 <- d; contrasts(c2$a) <- contr.sum(3); expect_equal(s(turboglmm(y ~ x + a + (1 | id), c2, poisson)), s0, tolerance = 1e-5); k <- d; k$y <- NULL; g <- varying(8206); g$y2 <- g$y; expect_equal(s(turboglmm(y2 ~ x + d$a + (1 | id), g, poisson)), s0, tolerance = 1e-5)
    l <- turboglmm(w ~ x + (1 | id), transform(d, w = y + rnorm(360))); m <- turboglmm(w2 ~ x + (1 | id), transform(l$frame, w2 = w + 100 * x)); expect_equal(s(l), s(m), tolerance = 1e-5) # another effect with the same residuals
})
test_that("the random generator, the fit, and other results are unchanged, and unsupported fits give no message", {
    d <- varying(8208); f <- turboglmm(y ~ x + t + (1 | id), d, poisson); before <- coef(summary(f)); r0 <- ranef(f); set.seed(1); s <- .Random.seed; capture.output(print(summary(f)), print(check_fit(f))); expect_identical(.Random.seed, s); expect_identical(coef(summary(f)), before); expect_equal(ranef(f), r0)
    expect_equal(nrow(rows(cluster_robust(f))), 0L); expect_false(any(grepl("p-value of", capture.output(print(summary(cluster_robust(f)))))))
    o <- turboglmm(factor(pmin(y, 3), ordered = TRUE) ~ x + (1 | id), d, cumulative()); expect_no_match(paste(rows(o)$detail, collapse = ""), "flip"); expect_true(nrow(rows(o)) == 1L)
    expect_equal(nrow(rows(turboglmm(y ~ x + exp(z | id), d, poisson))), 0L); expect_equal(nrow(rows(suppressWarnings(glm_like <- turboglmm(y ~ x, d, poisson)))), 0L)
})
test_that("large data are examined with a part of the rows", {
    skip_on_cran(); set.seed(8209); n <- 60000; d <- data.frame(id = factor(rep(1:20, length.out = n)), x = rnorm(n)); e <- rnorm(20)[d$id]; b <- rnorm(20, sd = 0.3)[d$id]; d$y <- rbinom(n, 1, plogis(e + b * d$x)); d$v <- rbinom(n, 1, plogis(e))
    expect_equal(rows(turboglmm(y ~ x + (1 | id), d, binomial))$status, "problem"); expect_equal(rows(turboglmm(v ~ x + (1 | id), d, binomial))$status, "ok")
})
test_that("interactions of a random slope with a covariate of the groups have the degrees of freedom of the groups", {
    d <- varying(8210, 8, 15); f <- turboglmm(y ~ x * t + z + (1 + x | id), d, poisson); s <- coef(summary(f)); expect_equal(unname(s[, "df"]), c(4, 4, 4, 111, 4)[match(rownames(s), c("(Intercept)", "x", "t", "z", "x:t"))])
    g <- turboglmm(y ~ x * t + (1 + x | id), d, poisson, control = turboglmm_control()); expect_equal(unname(coef(summary(turboglmm(y ~ x * t + (1 | id), d, poisson)))[c("x", "x:t"), "df"]), c(110, 110)); expect_equal(unname(coef(summary(g))["x:t", "df"]), 4)
    X <- cbind(d$x, d$x * d$t, d$z, d$t, 1); expect_equal(turboglmm:::between_levels(X, cbind(1, d$x), as.integer(d$id)), c(TRUE, TRUE, FALSE, TRUE, TRUE)); expect_equal(turboglmm:::between_levels(X[1:4, ], cbind(1, d$x)[1:4, ], c(1L, 1L, 2L, 2L)), rep(FALSE, 5))
})
test_that("likelihood ratio tests use the degrees of freedom of the Wald test", {
    d <- varying(8211, 10); f <- turboglmm(y ~ x + t + (1 | id), d, poisson); r <- test_effects(f, "t", method = "lr"); expect_equal(r$df2, 8); expect_equal(r$p.value, pf(r$statistic, 1, 8, lower.tail = FALSE)); a <- test_effects(f, "t", method = "lr", ddf = "asymptotic"); expect_equal(a$p.value, pchisq(a$statistic, 1, lower.tail = FALSE)); expect_equal(a$statistic, r$statistic)
    j <- test_effects(f, c("x", "t"), method = "lr"); expect_equal(j$df1, 2); expect_equal(j$p.value, pf(j$statistic / 2, 2, j$df2, lower.tail = FALSE)); expect_error(test_effects(f, "t", method = "lr", ddf = "kenward-roger"), "only for Wald")
})
test_that("check_tests() reports the rejection rate and the bootstrap", {
    d <- varying(8212, 8, 8, slope = 0); f <- turboglmm(y ~ x + t + (1 | id), d, poisson); set.seed(2); s <- .Random.seed; r <- check_tests(f, nsim = 30); expect_identical(.Random.seed, s); expect_equal(rownames(r), c("x", "t")); expect_equal(r$fitted, c(30, 30)); expect_true(all(r$lower <= r$rejection.rate & r$rejection.rate <= r$upper))
    expect_equal(r$p.value, unname(coef(summary(f))[c("x", "t"), 5])); expect_equal(check_tests(f, "t", nsim = 30)$bootstrap, r$bootstrap[2]); expect_equal(r$bootstrap[2], test_effects(f, "t", method = "bootstrap", nsim = 30)$p.value); expect_output(print(r), "wrong model")
    expect_error(check_tests(f, nsim = 2), "at least 10"); expect_error(check_tests(cluster_robust(f)), "original fit"); expect_error(check_tests(f, "q"), "no such term"); d$w <- d$y + rnorm(64); expect_equal(nrow(check_tests(turboglmm(w ~ x + (1 | id), d), nsim = 20)), 1L)
})
