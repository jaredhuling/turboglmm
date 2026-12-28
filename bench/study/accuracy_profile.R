# Two examples with pairs of binary observations, y ~ 1 + (1 | pair). In the first, the observations are 0 in 11 pairs, 1 in
# 11 pairs, and different in 8 pairs, and each version of the likelihood has one maximum. In the second, these numbers are 14,
# 14, and 2, and the Laplace approximation has two maxima. For each value of the standard deviation of the random intercept,
# the script computes the highest log likelihood over the intercept, for the Laplace approximation and for the exact
# likelihood (trapezoidal rule with 6,001 points), and it fits the model with each package.
#   Rscript bench/study/accuracy_profile.R <output file>
n <- 2; s <- 0:n; pairs <- NULL; z <- seq(-9, 9, length.out = 6001L); lw <- dnorm(z, log = TRUE) + log(z[2] - z[1])
laplace <- function(b, sd) { # the mode u solves u = sd (s - n p(u)). The difference of the sides is monotone, so bisection finds it
    lo <- rep(-sd * n, n + 1); hi <- -lo
    for (i in 1:60) { u <- (lo + hi) / 2; up <- sd * (s - n * plogis(b + sd * u)) > u; lo[up] <- u[up]; hi[!up] <- u[!up] }
    e <- b + sd * u; p <- plogis(e); sum(pairs * (s * plogis(e, log.p = TRUE) + (n - s) * plogis(-e, log.p = TRUE) - u^2 / 2 - log(1 + sd^2 * n * p * (1 - p)) / 2))
}
exact <- function(b, sd) {
    a <- plogis(b + sd * z, log.p = TRUE); c <- plogis(-b - sd * z, log.p = TRUE)
    sum(vapply(s, function(j) { l <- lw + j * a + (n - j) * c; m <- max(l); pairs[j + 1] * (m + log(sum(exp(l - m)))) }, 0))
}
profile <- function(f, sds) vapply(sds, function(v) { # a grid of values of the intercept, and a search near the best of them
    g <- seq(-6, 6, length.out = 49) * sqrt(1 + v^2); h <- vapply(g, f, 0, sd = v); j <- which.max(h)
    max(h, optimize(f, g[pmin(pmax(j + c(-1, 1), 1), 49)], sd = v, maximum = TRUE, tol = 1e-7)$objective)
}, 0)
suppressWarnings(suppressMessages({library(lme4); library(glmmTMB); library(turboglmm)}))
sd1 <- function(m) as.numeric(if (inherits(m, "glmmTMB")) attr(VarCorr(m)$cond$pair, "stddev") else as.data.frame(VarCorr(m))$sdcor[1])
example <- function(numbers, range) {
    pairs <<- numbers; sds <- exp(seq(log(range[1]), log(range[2]), length.out = 160)); profiles <- data.frame(sd = sds, laplace = profile(laplace, sds), exact = profile(exact, sds))
    top <- function(f) optimize(function(v) profile(f, v), range, maximum = TRUE, tol = 1e-6)$maximum # used for the first example only
    d <- data.frame(pair = factor(rep(seq_len(sum(pairs)), each = 2)), y = unlist(Map(function(k, m) rep(rep(1:0, c(k, n - k)), m), s, pairs)))
    f <- list("turboglmm, nAGQ = 1" = turboglmm(y ~ 1 + (1 | pair), d, binomial, nAGQ = 1), "turboglmm, default" = turboglmm(y ~ 1 + (1 | pair), d, binomial),
              "glmmTMB" = glmmTMB(y ~ 1 + (1 | pair), d, binomial), "lme4, default" = glmer(y ~ 1 + (1 | pair), d, binomial), "lme4, nAGQ = 25" = glmer(y ~ 1 + (1 | pair), d, binomial, nAGQ = 25))
    fits <- data.frame(package = names(f), sd = vapply(f, sd1, 0), row.names = NULL); fits$laplace <- profile(laplace, fits$sd); fits$exact <- profile(exact, fits$sd)
    best <- data.frame(sd = c(top(laplace), top(exact)), row.names = c("laplace", "exact")); best$laplace <- profile(laplace, best$sd); best$exact <- profile(exact, best$sd)
    print(fits, digits = 6); print(best, digits = 6); print(profiles[which(diff(sign(diff(profiles$laplace))) != 0) + 1L, ], digits = 6)
    list(pairs = pairs, profiles = profiles, fits = fits, best = best)
}
saveRDS(list(one = example(c(11, 8, 11), c(0.3, 8)), two = example(c(14, 2, 14), c(0.5, 100))), commandArgs(TRUE)[1])
