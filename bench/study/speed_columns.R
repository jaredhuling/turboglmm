# Run in bench/ after setting TURBOGLMM_ACCELERATE=0. Supply the Julia project as the argument.
source("study/common.R")
path <- tempfile()
dir.create(path)
results <- list()
for (p in c(10, 100, 1000, 5000)) {
    set.seed(432 + p)
    d <- data.frame(g = factor(sample(rep(1:2000, each = 50))), x = factor(sample(rep(1:p, length.out = 100000))))
    d$y <- rnorm(p)[d$x] + rnorm(2000)[d$g] + rnorm(nrow(d))
    form <- y ~ 0 + x + (1 | g)
    if (p <= 1000) write.csv(d, file.path(path, paste0(p, ".csv")), row.names = FALSE)
    fits <- list(turboglmm = function() turboglmm(form, d),
                 glmmTMB = function() glmmTMB(form, data = d, REML = TRUE, sparseX = c(cond = TRUE)),
                 lme4 = function() lmer(form, d))
    for (name in names(fits)) {
        if (p > 1000 && name != "turboglmm") next
        r <- cpu(fits[[name]])
        b <- fixef(r$fit)
        if (name == "glmmTMB") b <- b$cond
        stopifnot(length(b) == p, is.finite(r$ll))
        results[[length(results) + 1L]] <- data.frame(columns = p, package = name, time = r$time, loglik = r$ll)
        print(tail(results, 1))
    }
}
project <- commandArgs(TRUE)[1]
stopifnot(system2("julia", c(paste0("--project=", shQuote(project)), "--threads=1", "study/speed_columns.jl", shQuote(path))) == 0)
z <- rbind(do.call(rbind, results), read.csv(file.path(path, "times.csv")))
stopifnot(all(tapply(z$loglik, z$columns, function(ll) diff(range(ll))) < 0.01))
saveRDS(z, "results/speed_columns.rds")
