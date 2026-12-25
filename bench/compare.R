# Compares turboglmm with lme4 and glmmTMB on the same simulated and real data.
# Reports CPU time (user + system) with one thread, which is less sensitive than
# elapsed time to other work on the machine.
#   Rscript bench/compare.R [output folder]
suppressWarnings(suppressMessages({library(lme4); library(glmmTMB); library(turboglmm)}))
out <- commandArgs(TRUE); out <- if (length(out)) out[1] else tempdir()
turboglmm_threads(1)
Sys.setenv(OMP_NUM_THREADS = 1)
simulate_crossed <- function(n, q1, q2, family) {
    X <- matrix(rnorm(n * 5), n, dimnames = list(NULL, paste0("X", 1:5))); g1 <- sample(q1, n, TRUE); g2 <- sample(q2, n, TRUE)
    eta <- -0.5 + drop(X %*% rep(0.2, 5)) + rnorm(q1, 0, 0.7)[g1] + rnorm(q1, 0, 0.3)[g1] * X[, 1] + rnorm(q2, 0, 0.5)[g2]
    data.frame(y = if (family == "binomial") rbinom(n, 1, plogis(eta)) else rpois(n, exp(eta)), X, g1 = factor(g1), g2 = factor(g2))
}
run <- function(label, f, d, fam, pk = c("turboglmm", "lme4", "glmmTMB")) {
    r <- lapply(pk, function(p) {
        t <- system.time(m <- suppressWarnings(switch(p, turboglmm = turboglmm::turboglmm(f, d, fam, nAGQ = 1), lme4 = lme4::glmer(f, d, fam), glmmTMB = glmmTMB::glmmTMB(f, d, fam))))
        data.frame(model = label, package = p, cpu = sum(t[1:2]), elapsed = t[[3]], loglik = as.numeric(logLik(m)))
    })
    r <- do.call(rbind, r); r$ratio <- r$cpu / r$cpu[1]; print(r, digits = 8, row.names = FALSE); flush(stdout()); r
}
set.seed(2024); d <- simulate_crossed(1e5, 2000, 200, "binomial"); write.csv(d, file.path(out, "bench_crossed.csv"), row.names = FALSE)
base <- y ~ X1 + X2 + X3 + X4 + X5
res <- list(run("binary, 1e5 rows, (1|g1)", update(base, . ~ . + (1 | g1)), d, binomial()),
            run("binary, 1e5 rows, (1|g1)+(1|g2)", update(base, . ~ . + (1 | g1) + (1 | g2)), d, binomial()),
            run("binary, 1e5 rows, (1+X1|g1)+(1|g2)", update(base, . ~ . + (1 + X1 | g1) + (1 | g2)), d, binomial()))
data(InstEval, package = "lme4"); InstEval$high <- as.integer(InstEval$y >= 4); write.csv(InstEval, file.path(out, "bench_insteval.csv"), row.names = FALSE)
res[[4]] <- run("InstEval, (1|s)+(1|d)+(1|dept)", high ~ service + (1 | s) + (1 | d) + (1 | dept), InstEval, binomial())
saveRDS(do.call(rbind, res), file.path(out, "bench_results.rds"))
