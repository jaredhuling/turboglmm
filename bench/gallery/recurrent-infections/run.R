# Simulated trials for the study "Recurrent infections in a clinical trial": earlier infections have no effect on the hazard.
# Estimates of the coefficient of the number of previous infections, with and without a random effect for the patients.
# Run from bench/gallery/recurrent-infections: Rscript run.R
library(turboglmm); library(survival); turboglmm_threads(1)
d <- survival::cgd; first <- d[!duplicated(d$id), ]; end <- tapply(d$tstop, d$id, max)[as.character(first$id)]; n <- nrow(first)
hazard <- 0.9 / 365; effect <- -1.07; sd <- 0.87; trials <- 500 # close to the estimates for the trial
one <- function(i) {
    set.seed(7000 + i); b <- rnorm(n, sd = sd)
    data <- do.call(rbind, lapply(seq_len(n), function(j) {
        t <- 0; while (tail(t, 1) < end[j]) t <- c(t, tail(t, 1) + rexp(1, hazard * exp(b[j] + effect * (first$treat[j] != "placebo"))))
        k <- length(t) - 1; data.frame(id = j, treat = first$treat[j], tstart = t[1:k], tstop = pmin(t[-1], end[j]), status = as.integer(t[-1] < end[j]), previous = 0:(k - 1))
    }))
    without <- turboglmm(Surv(tstart, tstop, status) ~ treat + previous, data, id = id); with <- turboglmm(Surv(tstart, tstop, status) ~ treat + previous + (1 | id), data, id = id)
    data.frame(trial = i, without = fixef(without)[["previous"]], with = fixef(with)[["previous"]], converged = with$fit$converged)
}
results <- do.call(rbind, lapply(seq_len(trials), one)); saveRDS(results, "previous.rds")
print(colMeans(results)); print(apply(results[2:3], 2, stats::sd))
