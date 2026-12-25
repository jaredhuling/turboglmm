# Compares turboglmm with mgcv on models with smooth terms and random intercepts.
# CPU seconds (user + system) with one thread; the smaller of two runs for fits under 5 seconds.
#   Rscript bench/mgcv.R [library with turboglmm]
a <- commandArgs(TRUE); suppressWarnings(suppressMessages({library(turboglmm, lib.loc = if (length(a)) a[1]); library(mgcv)})); turboglmm_threads(1)
cat("mgcv", as.character(packageVersion("mgcv")), " BLAS", basename(extSoftVersion()[["BLAS"]]), "\n")
make <- function(n, m) { d <- data.frame(x = runif(n), z = runif(n), w = rnorm(n), id = factor(sample(rep_len(seq_len(m), n)))); e <- sin(2 * pi * d$x) + d$z^2 + 0.3 * d$w + rnorm(m, sd = 0.5)[d$id]; d$y <- e + rnorm(n, sd = 0.7); d$b <- rbinom(n, 1, plogis(e)); d }
cpu <- function(f) { r <- NULL; t <- Inf; for (i in 1:2) { gc(FALSE); s <- sum(system.time(r <- suppressWarnings(suppressMessages(f())))[1:2]); t <- min(t, s); if (s > 5) break }; list(t = t, r = r) }
set.seed(1); d <- make(500, 10); invisible({turboglmm(y ~ s(x) + (1 | id), d); gam(y ~ s(x) + s(id, bs = "re"), data = d, method = "REML"); bam(y ~ s(x) + s(id, bs = "re"), data = d, discrete = TRUE)}) # load everything first
cat(sprintf("%-9s %7s %6s | %9s %9s %9s | %s\n", "family", "rows", "groups", "turboglmm", "gam", "bam", "largest difference of fitted predictor from gam, or from bam if gam was skipped"))
for (fam in c("gaussian", "binomial")) for (z in list(c(600, 30), c(1e4, 100), c(1e4, 1000), c(1e5, 100), c(1e5, 2000))) {
    n <- z[1]; m <- z[2]; set.seed(n + m); d <- make(n, m); r <- if (fam == "gaussian") "y" else "b"
    f <- as.formula(paste(r, "~ w + s(x) + s(z) + (1 | id)")); g <- as.formula(paste(r, "~ w + s(x) + s(z) + s(id, bs = 're')")); F <- get(fam)()
    A <- cpu(function() turboglmm(f, d, F, REML = TRUE)); B <- if (n * m <= 1e6) cpu(function() gam(g, data = d, family = F, method = "REML")) else NULL
    C <- cpu(function() bam(g, data = d, family = F, discrete = TRUE, nthreads = 1)); o <- if (is.null(B)) C$r else B$r
    cat(sprintf("%-9s %7d %6d | %9.2f %9s %9.2f | %.1e%s\n", fam, as.integer(n), as.integer(m), A$t, if (is.null(B)) "skipped" else sprintf("%.2f", B$t), C$t, max(abs(A$r$linear.predictors - as.numeric(o$linear.predictors))), if (is.null(B)) " (bam)" else "")); flush(stdout()) }
