# Confidence and prediction intervals of predict()
set.seed(6); d <- data.frame(g = gl(20, 8), x = rnorm(160), w = runif(160, 0.5, 2)); d$y <- 2 + d$x + rnorm(20)[d$g] + rnorm(160); d$k <- rpois(160, exp(0.5 + 0.4 * d$x + 0.5 * rnorm(20)[d$g])); d$p <- rbinom(160, 15, plogis(d$x)) / 15; d$n <- 15
new <- data.frame(x = c(-1, 0, 2), g = c("1", "2", "3"))

test_that("without random effects the intervals are those of predict.lm()", {
    l <- lm(y ~ x, d, weights = w); f <- turboglmm(y ~ x, d, weights = w)
    expect_equal(predict(f, new, interval = "confidence", level = 0.9), predict(l, new, interval = "confidence", level = 0.9), tolerance = 1e-5)
    expect_equal(predict(f, new, interval = "prediction", weights = 1:3), predict(l, new, interval = "prediction", weights = 1:3), tolerance = 1e-5)
    expect_warning(a <- predict(f, interval = "prediction"), "future responses"); expect_equal(a, suppressWarnings(predict(l, interval = "prediction")), tolerance = 1e-5)
})

test_that("in a balanced design the intervals have their exact form", {
    b <- data.frame(g = gl(12, 5)); set.seed(9); b$y <- rnorm(12)[b$g] + rnorm(60); f <- turboglmm(y ~ 1 + (1 | g), b); A <- summary(aov(y ~ g, b))[[1]]$`Mean Sq`; m <- mean(b$y)
    # the mean over groups: a t interval of the group means with 11 degrees of freedom
    expect_equal(as.numeric(predict(f, b[1, ], re.form = NA, interval = "confidence")), m + c(0, -1, 1) * qt(0.975, 11) * sqrt(A[1] / 60), tolerance = 1e-4)
    # an observation from a new group has variance Var(mean) + s_b^2 + s^2 = MSA / 60 + (MSA - MSE) / 5 + MSE, with Satterthwaite's degrees of freedom
    a1 <- A[1] * (1 / 60 + 1 / 5); a2 <- A[2] * 4 / 5; df <- (a1 + a2)^2 / (a1^2 / 11 + a2^2 / 48)
    expect_equal(as.numeric(predict(f, b[1, ], interval = "prediction", marginal = TRUE)), m + c(0, -1, 1) * qt(0.975, df) * sqrt(a1 + a2), tolerance = 1e-4)
    expect_equal(predict(f, data.frame(g = "new"), interval = "prediction", allow.new.levels = TRUE), predict(f, b[1, , drop = FALSE], interval = "prediction", marginal = TRUE), tolerance = 1e-6, ignore_attr = TRUE)
    # an observation from a group in the data adds the residual variance to the squared standard error
    p <- predict(f, b[1, ], interval = "prediction", se.fit = TRUE); expect_named(p, c("fit", "se.fit")); q <- (p$fit[, "upr"] - p$fit[, "fit"]) / sqrt(p$se.fit^2 + sigma(f)^2); expect_true(q > qnorm(0.975) && q < qt(0.975, 40))
})

test_that("limits for other families are quantiles of the averaged distribution", {
    f <- turboglmm(k ~ x + (1 | g), d, poisson); p <- predict(f, new, interval = "prediction"); l <- predict(f, new, type = "link", se.fit = TRUE)
    P <- function(q, i) integrate(function(z) ppois(q, exp(l$fit[i] + l$se.fit[i] * z)) * dnorm(z), -9, 9, rel.tol = 1e-10)$value
    for (i in 1:3) { expect_gte(P(p[i, "lwr"], i), 0.025); if (p[i, "lwr"] > 0) expect_lt(P(p[i, "lwr"] - 1, i), 0.025); expect_gte(P(p[i, "upr"], i), 0.975); expect_lt(P(p[i, "upr"] - 1, i), 0.975) }
    m <- predict(f, new, interval = "prediction", marginal = TRUE); expect_equal(m[, "fit"], predict(f, new, marginal = TRUE)); expect_true(all(m[, "upr"] >= m[, "fit"]))
    set.seed(2); d$z <- rgamma(160, 2, 2 / exp(0.3 * d$x + rnorm(20, 0, 0.4)[d$g])); f <- turboglmm(z ~ x + (1 | g), d, Gamma("log")); p <- predict(f, new, interval = "prediction"); l <- predict(f, new, type = "link", se.fit = TRUE); phi <- exp(f$aux$disp[[1]])
    P <- function(q, i) integrate(function(z) pgamma(q, 1 / phi, scale = phi * exp(l$fit[i] + l$se.fit[i] * z)) * dnorm(z), -9, 9, rel.tol = 1e-10)$value
    expect_equal(sapply(1:3, function(i) c(P(p[i, "lwr"], i), P(p[i, "upr"], i))), matrix(c(0.025, 0.975), 2, 3), tolerance = 1e-6)
    f <- turboglmm(p ~ x + (1 | g), d, binomial, weights = n); p <- predict(f, new, interval = "prediction", weights = 15); expect_equal(p[, 2:3] * 15, round(p[, 2:3] * 15)); expect_error(predict(f, new, interval = "prediction"), "number in 'weights'")
    z <- turboglmm(k ~ x + (1 | g), d, poisson, ziformula = ~ 1); expect_true(all(predict(z, new, interval = "prediction")[, "lwr"] >= 0))
    i <- predict(f, new, interval = "confidence"); e <- predict(f, new, type = "link", se.fit = TRUE); expect_equal(unname(i[, "upr"]), unname(plogis(e$fit + qnorm(0.975) * e$se.fit)), tolerance = 1e-8)
})

test_that("the coverage of prediction intervals is close to the nominal level", {
    skip_on_cran(); set.seed(31); n <- 1200; out <- matrix(NA, n, 2)
    for (r in seq_len(n)) { b <- rnorm(11); s <- data.frame(g = gl(10, 5)); s$y <- b[s$g] + rnorm(50); f <- suppressMessages(suppressWarnings(turboglmm(y ~ 1 + (1 | g), s))); a <- predict(f, data.frame(g = 1), interval = "prediction"); m <- predict(f, data.frame(g = 1), interval = "prediction", marginal = TRUE)
        y1 <- b[1] + rnorm(1); y2 <- b[11] + rnorm(1); out[r, ] <- c(y1 > a[2] & y1 < a[3], y2 > m[2] & y2 < m[3]) }
    expect_true(all(abs(colMeans(out) - 0.95) < 3.5 * sqrt(0.95 * 0.05 / n)))
})

test_that("requests without an answer are errors", {
    f <- turboglmm(y ~ x + (1 | g), d); expect_error(predict(f, new, interval = "prediction", re.form = NA), "marginal = TRUE"); expect_error(predict(f, new, interval = "prediction", type = "link"), "type = \"response\""); expect_error(predict(f, new, weights = 2), "only with interval")
    expect_error(predict(f, new, interval = "confidence", level = 95), "between 0 and 1"); expect_error(predict(f, new, interval = "confidence", type = "disp"), "not available"); expect_error(predict(f, new, interval = "prediction", weights = 1:2), "one for each row")
    d$t <- ave(d$x, d$g, FUN = seq_along); r <- turboglmm(y ~ x, d, correlation = ~ ar1(t | g)); expect_error(predict(r, transform(new, t = 1), interval = "prediction"), "correlated residuals")
    o <- turboglmm(cut(y, c(-Inf, 1, 3, Inf)) ~ x + (1 | g), d, cumulative()); expect_error(predict(o, new, interval = "prediction"), "ordinal"); h <- turboglmm(y ~ x, d, dispformula = ~ (1 | g)); expect_error(predict(h, new, interval = "prediction"), "simulate")
})
