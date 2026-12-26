source("study/common.R")
rb <- function(eta, family) { n <- length(eta); m <- exp(0.5 + 0.7 * eta); switch(family, binomial = rbinom(n, 1, plogis(eta)), poisson = rpois(n, m), gaussian = rnorm(n, eta), nbinom2 = rnbinom(n, mu = m, size = 2), Gamma = rgamma(n, 3, 3 / m), beta = pmin(pmax(rbeta(n, 4 * plogis(eta), 4 * plogis(-eta)), 1e-6), 1 - 1e-6), zip = rpois(n, m) * rbinom(n, 1, 0.75)) }
data1 <- function(n, m, family) { g <- sample(rep_len(seq_len(m), n)); d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), g = factor(g)); d$y <- rb(0.4 * d$x1 - 0.2 * d$x2 + rnorm(m, sd = 0.7)[g], family); d }
f1 <- y ~ x1 + x2 + (1 | g); invisible(lapply(packages, function(p) fit_with(p, f1, data1(200, 10, "binomial"), "binomial"))) # load everything once
res <- rbind(
    run_grid(c(1e3, 1e4, 1e5, 1e6), function(n) data1(n, n / 50, "binomial"), f1, "binomial", "rows"), run_grid(c(1e3, 1e4, 1e5, 1e6), function(n) data1(n, n / 50, "gaussian"), f1, "gaussian", "rows"),
    run_grid(c(100, 1000, 10000, 30000), function(m) data1(1e5, m, "binomial"), f1, "binomial", "groups", 0.3),
    run_grid(1:6, function(k) { n <- 20000; g <- rep(1:500, each = 40); X <- matrix(rnorm(n * 5), n, dimnames = list(NULL, paste0("z", 1:5))); d <- data.frame(X, g = factor(g)); b <- matrix(rnorm(500 * k, sd = 0.5), 500); e <- 0.3 * d$z1 + b[g, 1]; if (k > 1) for (j in 2:k) e <- e + b[g, j] * X[, j - 1]; d$y <- rbinom(n, 1, plogis(e)); d },
             function(k) as.formula(paste("y ~ z1 + z2 + z3 + z4 + z5 + (1", if (k > 1) paste("+", paste0("z", 1:(k - 1), collapse = " + ")), "| g)")), "binomial", "coefficients", 3))
for (fam in c("gaussian", "binomial", "poisson", "nbinom2", "Gamma", "beta", "zip")) res <- rbind(res, run_grid(20000, function(n) data1(n, 500, fam), f1, fam, "family"))
saveRDS(res, "results/speed_size.rds")
