# Fits random small data sets, many with too little information for the model, and
# compares the attained log likelihood and warnings of turboglmm, lme4, and glmmTMB.
# turboglmm runs without its automatic penalty, so that all maximize the same function.
#   Rscript bench/robustness.R [number of data sets] [first seed]
suppressWarnings(suppressMessages({library(lme4); library(glmmTMB); library(turboglmm)}))
arg <- commandArgs(TRUE); nrep <- if (length(arg)) as.integer(arg[1]) else 300L; first <- if (length(arg) > 1) as.integer(arg[2]) else 1L
one <- function(seed) {
    set.seed(seed)
    n <- sample(c(40, 80, 200, 500), 1); q1 <- sample(c(5, 10, 30), 1); q2 <- sample(c(4, 8, 20), 1); sds <- sample(c(0, 0.2, 0.7, 2), 3, TRUE)
    d <- data.frame(x = rnorm(n) * 10^sample(-2:3, 1), z = rbinom(n, 1, sample(c(0.05, 0.5), 1)), a = factor(sample(q1, n, TRUE)), b = factor(sample(q2, n, TRUE)))
    eta <- sample(c(-3, -1, 0), 1) + scale(d$x)[, 1] * sample(c(0, 0.5, 1.5), 1) + rnorm(q1, 0, sds[1])[d$a] + rnorm(q1, 0, sds[2])[d$a] * scale(d$x)[, 1] + rnorm(q2, 0, sds[3])[d$b]
    fam <- sample(c("binomial", "poisson"), 1)
    d$y <- if (fam == "binomial") rbinom(n, 1, plogis(eta)) else rpois(n, exp(pmin(eta, 6)))
    if (length(unique(d$y)) < 2) return(NULL)
    f <- list(y ~ x + z + (1 | a), y ~ x + z + (1 | a) + (1 | b), y ~ x + z + (1 + x | a) + (1 | b))[[sample(3, 1)]]
    fit <- function(e) { w <- 0; m <- tryCatch(withCallingHandlers(e, warning = function(x) { w <<- w + 1; invokeRestart("muffleWarning") }, message = function(x) invokeRestart("muffleMessage")), error = function(x) NULL)
        c(ll = if (is.null(m)) NA else as.numeric(logLik(m)), warn = w > 0, error = is.null(m)) }
    r <- rbind(turboglmm = fit(turboglmm::turboglmm(f, d, fam, nAGQ = 1, control = turboglmm_control(separation = "warn"))), lme4 = fit(lme4::glmer(f, d, fam)), glmmTMB = fit(glmmTMB::glmmTMB(f, d, fam)))
    data.frame(seed = seed, package = rownames(r), r, best = max(r[, "ll"], na.rm = TRUE), row.names = NULL)
}
res <- do.call(rbind, lapply(first + seq_len(nrep) - 1L, one)); res$gap <- res$best - res$ll
print(do.call(rbind, lapply(split(res, res$package), function(x) data.frame(fits = nrow(x), errors = sum(x$error), warnings = sum(x$warn), "missing or non-finite" = sum(!is.finite(x$ll)), "below best by > 1e-3" = sum(x$gap > 1e-3, na.rm = TRUE), "worst gap" = max(x$gap, na.rm = TRUE), check.names = FALSE))))
bad <- res[res$package == "turboglmm" & (res$error | res$warn | !is.finite(res$ll) | res$gap > 1e-3), ]; if (nrow(bad)) print(bad)
