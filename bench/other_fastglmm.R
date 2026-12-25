# Times turboglmm against the two R packages called fastglmm. Because those two
# share a name, each package runs in its own R process with its own library.
#   Rscript bench/other_fastglmm.R <library> <label> <data folder> [model]
arg <- commandArgs(TRUE); .libPaths(c(arg[1], .libPaths())); lab <- arg[2]; dir <- arg[3]
suppressWarnings(suppressMessages(library(if (lab == "ours") "turboglmm" else "fastglmm", lib.loc = arg[1], character.only = TRUE)))
if (lab == "ours") turboglmm_threads(1)
d <- read.csv(file.path(dir, "bench_crossed.csv")); d$g1 <- factor(d$g1); d$g2 <- factor(d$g2)
I <- read.csv(file.path(dir, "bench_insteval.csv")); for (v in c("s", "d", "dept", "service")) I[[v]] <- factor(I[[v]])
set.seed(77); d$yp <- rpois(nrow(d), exp(0.2 + 0.2 * d$X1 + rnorm(2000, 0, 0.6)[as.integer(d$g1)])); d$yg <- rnorm(nrow(d), 0.2 * d$X1 + rnorm(2000, 0, 0.6)[as.integer(d$g1)])
mod <- list(
    "binary (1|g1)" = list(y ~ X1 + X2 + X3 + X4 + X5 + (1 | g1), "d", binomial()),
    "Poisson (1|g1)" = list(yp ~ X1 + X2 + X3 + X4 + X5 + (1 | g1), "d", poisson()),
    "Gaussian (1|g1), ML" = list(yg ~ X1 + X2 + X3 + X4 + X5 + (1 | g1), "d", gaussian()),
    "binary (1+X1|g1)" = list(y ~ X1 + X2 + X3 + X4 + X5 + (1 + X1 | g1), "d", binomial()),
    "binary (1|g1)+(1|g2)" = list(y ~ X1 + X2 + X3 + X4 + X5 + (1 | g1) + (1 | g2), "d", binomial()),
    "binary (1+X1|g1)+(1|g2)" = list(y ~ X1 + X2 + X3 + X4 + X5 + (1 + X1 | g1) + (1 | g2), "d", binomial()),
    "InstEval (1|s)+(1|d)+(1|dept)" = list(high ~ service + (1 | s) + (1 | d) + (1 | dept), "I", binomial()))
if (length(arg) > 3) mod <- mod[as.integer(arg[4])]
for (nm in names(mod)) {
    m <- mod[[nm]]; dat <- get(m[[2]]); gauss <- m[[3]]$family == "gaussian"
    fit <- function() switch(lab,
        ours = turboglmm(m[[1]], dat, m[[3]], nAGQ = 1, REML = FALSE),
        hoffman = if (gauss) fastlmm(m[[1]], dat, REML = FALSE) else fastglmm(m[[1]], dat, m[[3]], nthreads = 1, REML = FALSE),
        lenartowicz = if (gauss) fastglmm(m[[1]], dat, REML = FALSE) else fastglmm(m[[1]], dat, family = m[[3]], nAGQ = 1))
    r <- tryCatch({ f <- fit(); t <- sapply(1:3, function(i) { gc(FALSE); x <- system.time(f <<- fit()); c(sum(x[1:2]), x[[3]]) })
        sprintf("cpu %7.2f  elapsed %7.2f  logLik %s  X1/service %s", median(t[1, ]), median(t[2, ]), tryCatch(sprintf("%.3f", as.numeric(logLik(f))), error = function(e) "NA"),
                tryCatch(sprintf("%.5f", (if (is.numeric(coef(f))) coef(f) else nlme::fixef(f))[2]), error = function(e) "NA")) },
        error = function(e) paste("not fitted:", substr(gsub("\n", " ", conditionMessage(e)), 1, 90)))
    cat(sprintf("%-12s %-30s %s\n", lab, nm, r)); flush(stdout())
}
