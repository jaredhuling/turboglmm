# Gaussian models with many rows that share their groups: y ~ x + (1 | a) + (1 | b), 500 by 100 levels (50,000 combinations).
# In the second study each row has its own combination of levels, so that no rows can be combined.
source("study/common.R"); make <- function(qa, qb) function(n) { a <- sample(qa, n, TRUE); b <- sample(qb, n, TRUE); d <- data.frame(a = factor(a), b = factor(b), x = rnorm(n)); d$y <- 1 + 0.3 * d$x + rnorm(qa, sd = 0.5)[a] + rnorm(qb, sd = 0.4)[b] + rnorm(n); d }
f <- y ~ x + (1 | a) + (1 | b); r <- run_grid(c(1e4, 1e5, 1e6, 3e6), make(500, 100), f, "gaussian", "shared")
# Peak memory: 3e6 rows of 4 columns are 0.1 GB, and lme4 and turboglmm keep a few copies (below 3 GB)
large <- NULL; for (z in list(c(1e6, 1e5, 4e4), c(3e6, 2e5, 8e4))) { set.seed(z[1] / 1e4 + 7); d <- make(z[2], z[3])(z[1]); v <- cpu(function() turboglmm(f, d)); large <- rbind(large, data.frame(rows = z[1], a = z[2], b = z[3], time = v$time, iterative = isTRUE(v$fit$fit$iterative), converged = v$fit$fit$converged)); print(large); rm(d, v); gc() }
saveRDS(list(shared = r, large = large), "results/speed_gaussian.rds")
