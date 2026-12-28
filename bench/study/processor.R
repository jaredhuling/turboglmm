# Course evaluations (lme4::InstEval) with turboglmm, one thread, shortest of five runs.
#   Rscript bench/study/processor.R <label> [folder for the data]
# The workflow processor.yaml runs it for two builds of the package and compares MixedModels.jl on the same computer.
arg <- commandArgs(TRUE); library(turboglmm); turboglmm_threads(1); data(InstEval, package = "lme4"); InstEval$high <- as.integer(InstEval$y >= 4)
if (length(arg) > 1L) write.csv(InstEval, file.path(arg[2L], "insteval.csv"), row.names = FALSE)
models <- list(intercepts = list(y ~ service + (1 | s) + (1 | d) + (1 | dept), gaussian()), interaction = list(y ~ service * dept + (1 | s) + (1 | d), gaussian()), binary = list(high ~ service + (1 | s) + (1 | d) + (1 | dept), binomial()))
for (m in names(models)) {
    best <- Inf; for (i in 1:5) { gc(); t <- system.time(f <- turboglmm(models[[m]][[1L]], InstEval, models[[m]][[2L]], REML = FALSE))[["elapsed"]]; best <- min(best, t) }
    cat(sprintf("%-24s %-12s %8.3f s  %.4f\n", arg[1L], m, best, as.numeric(logLik(f))))
}
