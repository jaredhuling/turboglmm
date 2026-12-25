# Time and accuracy for two crossed random intercepts with many levels.
#   Rscript bench/large_crossed.R <rows> <levels of a> <levels of b> <family> <threads>
suppressWarnings(suppressMessages(library(turboglmm)))
a <- commandArgs(TRUE); n <- as.numeric(a[1]); q1 <- as.numeric(a[2]); q2 <- as.numeric(a[3]); fam <- a[4]; turboglmm_threads(as.integer(a[5]))
set.seed(5); ia <- sample(q1, n, TRUE); ib <- sample(q2, n, TRUE); d <- data.frame(a = factor(ia), b = factor(ib), x = rnorm(n))
e <- 0.5 + 0.3 * d$x + rnorm(q1, sd = 0.5)[ia] + rnorm(q2, sd = 0.4)[ib]
d$y <- switch(fam, poisson = rpois(n, exp(e)), binomial = rbinom(n, 1, plogis(e)), gaussian = rnorm(n, e))
t <- system.time(m <- turboglmm(y ~ x + (1 | a) + (1 | b), d, fam))
cat(sprintf("%s, %g rows, %g x %g levels, %s threads: %.1f s elapsed, %.1f s CPU, converged %s, iterative %s\n", fam, n, q1, q2, a[5], t[[3]], sum(t[1:2]), m$fit$converged, m$fit$iterative))
print(m)
