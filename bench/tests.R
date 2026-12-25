# Simulations behind the recommendations in ?test_effects, ?test_random and ?average_effects.
#   Rscript bench/tests.R <data sets per design> <processes>
suppressWarnings(suppressMessages(library(turboglmm))); a <- commandArgs(TRUE); B <- as.integer(a[1]); cores <- as.integer(a[2]); turboglmm_threads(1)
run <- function(f) simplify2array(Filter(Negate(is.null), parallel::mclapply(seq_len(B), function(i) tryCatch(suppressMessages(suppressWarnings(f(i))), error = function(e) NULL), mc.cores = cores)))
rate <- function(x) paste(sprintf("%9.3f", x), collapse = " ")

cat("1. Rejection rates of tests at the 5% level when the effect is zero, for a treatment of whole groups (between) and a covariate within groups\n")
methods <- c("wald", "lr", "score", "flip", "robust"); cat(sprintf("%-8s %-12s %7s %8s %-8s %s\n", "family", "model", "groups", "treated", "effect", paste(sprintf("%9s", methods), collapse = " ")))
D <- expand.grid(m = c("8 2", "8 4", "20 5", "40 20"), family = c("binomial", "poisson"), model = c("correct", "wrong"), stringsAsFactors = FALSE)
for (j in seq_len(nrow(D))) { z <- as.integer(strsplit(D$m[j], " ")[[1]]); m <- z[1]; k <- 10
    r <- run(function(i) { set.seed(1e5 * j + i); n <- m * k; d <- data.frame(id = factor(rep(1:m, each = k)), trt = rep(sample(rep(1:0, c(z[2], m - z[2]))), each = k), x = rnorm(n)); e <- 0.7 * rnorm(m)[d$id]
        if (D$model[j] == "wrong") e <- e + 0.6 * rnorm(m)[d$id] * d$x # a random slope and overdispersion that the model omits
        d$y <- if (D$family[j] == "binomial") rbinom(n, 1, plogis(e)) else if (D$model[j] == "correct") rpois(n, exp(0.5 + e)) else rnbinom(n, mu = exp(0.5 + e), size = 1.5)
        f <- turboglmm(y ~ trt + x + (1 | id), d, D$family[j]); g <- cluster_robust(f)
        sapply(methods, function(s) sapply(c("trt", "x"), function(v) if (s == "robust") test_effects(g, v)$p.value else test_effects(f, v, method = s, nsim = 499)$p.value)) })
    for (v in 1:2) cat(sprintf("%-8s %-12s %7d %8d %-8s %s   (%d fits)\n", D$family[j], D$model[j], m, z[2], c("between", "within")[v], rate(rowMeans(r[v, , ] < 0.05)), dim(r)[3])) }

cat("\n2. Rejection rates at the 5% level of tests of a random intercept and of a random slope with variance zero: ordinary chi-squared, mixture\n")
for (fam in c("gaussian", "binomial")) for (m in c(15, 50)) {
    r <- run(function(i) { set.seed(3e6 + i); k <- 10; n <- m * k; d <- data.frame(id = factor(rep(1:m, each = k)), x = rnorm(n)); u <- rnorm(m)[d$id]
        y <- function(e) if (fam == "gaussian") rnorm(n, e) else rbinom(n, 1, plogis(e)); d$y0 <- y(0.3 * d$x); d$y1 <- y(0.3 * d$x + u)
        p <- function(f) { t <- test_random(f); c(pchisq(t$statistic, t$npar, lower.tail = FALSE), t$p.value) }; c(p(turboglmm(y0 ~ x + (1 | id), d, fam)), p(turboglmm(y1 ~ x + (1 + x | id), d, fam))) })
    cat(sprintf("%-9s %3d groups  intercept: %s   slope: %s   (%d fits)\n", fam, m, rate(rowMeans(r < 0.05)[1:2]), rate(rowMeans(r < 0.05)[3:4]), dim(r)[2])) }

cat("\n3. Coverage of 95% intervals for the average difference and ratio of probabilities\n")
for (m in c(12, 40)) { truth <- { g <- qnorm(ppoints(2000)); q <- function(b) mean(outer(b + 0.4 * g, g, function(a, u) plogis(a + u))); c(q(0) - q(-0.8), q(0) / q(-0.8)) }
    r <- run(function(i) { set.seed(4e6 + i); k <- 15; n <- m * k; d <- data.frame(id = factor(rep(1:m, each = k)), trt = rep(sample(rep(0:1, m / 2)), each = k), x = rnorm(n)); d$y <- rbinom(n, 1, plogis(-0.8 + 0.8 * d$trt + 0.4 * d$x + rnorm(m)[d$id])); f <- turboglmm(y ~ trt + x + (1 | id), d, binomial)
        a <- average_effects(f, "trt"); b <- average_effects(f, "trt", compare = "ratio"); c(a$conf.low < truth[1] && truth[1] < a$conf.high, b$conf.low < truth[2] && truth[2] < b$conf.high, a$estimate - truth[1]) })
    cat(sprintf("%d groups: difference %.3f, ratio %.3f; mean error of the difference %.4f (%d fits)\n", m, mean(r[1, ]), mean(r[2, ]), mean(r[3, ]), dim(r)[2])) }
