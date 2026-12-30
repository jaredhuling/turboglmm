# Run after compare.R with the same output directory. Compare matrix products on Apple silicon.
suppressPackageStartupMessages(library(turboglmm))
turboglmm_threads(1)
dir <- commandArgs(TRUE)[1]
d <- read.csv(file.path(dir, "bench_crossed.csv"))
d$g1 <- factor(d$g1)
d$g2 <- factor(d$g2)
data(InstEval, package = "lme4")
InstEval$high <- as.integer(InstEval$y >= 4)
base <- y ~ X1 + X2 + X3 + X4 + X5
forms <- list(update(base, . ~ . + (1 | g1)),
              update(base, . ~ . + (1 | g1) + (1 | g2)),
              update(base, . ~ . + (1 + X1 | g1) + (1 | g2)),
              high ~ service + (1 | s) + (1 | d) + (1 | dept))
paired <- function(i) {
    before <- turboglmm:::apple_products_cpp(NA)
    stopifnot(!is.na(before))
    on.exit(turboglmm:::apple_products_cpp(before))
    dat <- if (i == 4) InstEval else d
    fit <- function() turboglmm(forms[[i]], dat, binomial(), nAGQ = 1)
    reference <- fit()
    # Alternate the order of the two settings in successive pairs.
    runs <- lapply(c(FALSE, TRUE, TRUE, FALSE, FALSE, TRUE), function(on) {
        turboglmm:::apple_products_cpp(on)
        stopifnot(identical(turboglmm:::apple_products_cpp(NA), on))
        t <- system.time(m <- fit())
        stopifnot(m$fit$converged, abs(as.numeric(logLik(m) - logLik(reference))) < 1e-4,
                  max(abs(fixef(m) - fixef(reference)) / sqrt(diag(vcov(reference)))) < 0.001)
        data.frame(model = i, accelerate = on, cpu = sum(t[1:2]), loglik = as.numeric(logLik(m)))
    })
    do.call(rbind, runs)
}
times <- do.call(rbind, lapply(seq_along(forms), paired))
print(times)
saveRDS(times, file.path(dir, "speed_accelerate.rds"))
