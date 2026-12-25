# Simulations behind the recommendations on small-sample inference.
# Usage: Rscript bench/inference.R <library with turboglmm> <data sets per design> <first seed> <processes>
a <- commandArgs(TRUE); suppressWarnings(suppressMessages(library(turboglmm, lib.loc = a[1]))); turboglmm_threads(1)
B <- as.integer(a[2]); s0 <- as.integer(a[3]); cores <- as.integer(a[4]); quiet <- function(x) suppressMessages(suppressWarnings(x))
seed <- function(design, i) s0 + 100000L * design + i
cat("1. Rejection rate at the 5% level of tests of a treatment with no effect, assigned to whole groups (trt) or within groups (x)\n")
D <- expand.grid(m = c(8, 16, 30, 60), k = c(5, 20), family = c("binomial", "poisson"), stringsAsFactors = FALSE)
for (j in seq_len(nrow(D))) { m <- D$m[j]; k <- D$k[j]
    r <- do.call(rbind, parallel::mclapply(seq_len(B), function(i) { set.seed(seed(j, i)); n <- m * k; d <- data.frame(id = factor(rep(1:m, each = k)), trt = rep(sample(rep(0:1, length.out = m)), each = k), x = rnorm(n)); e <- rnorm(m)[d$id] * 0.8
        d$y <- if (D$family[j] == "binomial") rbinom(n, 1, plogis(e)) else rpois(n, exp(0.5 + e))
        tryCatch({ f <- quiet(turboglmm(y ~ trt + x + (1 | id), d, D$family[j])); p <- function(o, ddf) summary(o, ddf = ddf)$coefficients$cond[c("trt", "x"), 4 + (ddf != "asymptotic")]
            c(p(f, "asymptotic"), p(f, "between-within"), p(cluster_robust(f), "auto"), quiet(drop1(f))[["Pr(>Chi)"]][2:3]) }, error = function(e) rep(NA, 8)) }, mc.cores = cores))
    q <- colMeans(r < 0.05, na.rm = TRUE); if (j == 1) cat(sprintf("%-9s %7s %5s | %-29s | %-29s | %s\n", "family", "groups", "size", "trt: z  betw-within robust LR", "x: z  betw-within robust LR", "failed"))
    cat(sprintf("%-9s %7d %5d | %6.3f %8.3f %7.3f %6.3f | %6.3f %8.3f %7.3f %5.3f | %d\n", D$family[j], m, k, q[1], q[3], q[5], q[7], q[2], q[4], q[6], q[8], sum(is.na(r[, 1])))) }
cat("\n2. Crossed binary models: Laplace fit against correct_laplace(). True coefficient of x: 1\n")
D <- list(c(40, 40, 800, 0.7, 0.7), c(60, 60, 360, 1, 1), c(200, 50, 500, 1.5, 0.7), c(300, 300, 1800, 1.5, 1.5), c(100, 10, 300, 2, 1), c(100, 100, 3000, 1, 0.5))
for (j in seq_along(D)) { z <- D[[j]]
    r <- do.call(rbind, parallel::mclapply(seq_len(B), function(i) { set.seed(seed(50L + j, i)); d <- data.frame(a = factor(sample(z[1], z[3], TRUE)), b = factor(sample(z[2], z[3], TRUE)), x = rnorm(z[3])); d$y <- rbinom(z[3], 1, plogis(-0.5 + d$x + z[4] * rnorm(z[1])[d$a] + z[5] * rnorm(z[2])[d$b]))
        tryCatch({ f <- quiet(turboglmm(y ~ x + (1 | a) + (1 | b), d, binomial)); g <- quiet(correct_laplace(f)); o <- function(f) c(f$coefficients[["x"]], abs(f$coefficients[["x"]] - 1) < 1.96 * sqrt(vcov(f)[2, 2]), exp(f$varpar)); c(o(f), o(g), !isTRUE(g$corrected)) }, error = function(e) rep(NA, 9)) }, mc.cores = cores))
    tr <- rep(c(z[4:5]), each = nrow(r)); s <- function(c) sprintf("x: bias %6.3f rmse %.3f coverage %.3f   sd: bias %6.3f rmse %.3f", mean(r[, c] - 1, na.rm = TRUE), sqrt(mean((r[, c] - 1)^2, na.rm = TRUE)), mean(r[, c + 1], na.rm = TRUE), mean(r[, c + 2:3] - tr, na.rm = TRUE), sqrt(mean((r[, c + 2:3] - tr)^2, na.rm = TRUE)))
    cat(sprintf("levels %d and %d, rows %d, sd %.1f and %.1f (not corrected: %.0f%%)\n   Laplace   %s\n   corrected %s\n", z[1], z[2], z[3], z[4], z[5], 100 * mean(r[, 9], na.rm = TRUE), s(1), s(5))) }
