# Fits random small data sets, many with too little information for the model, and compares the log
# likelihood that each package attains. Every package maximizes the same function: turboglmm runs with the
# Laplace approximation and without its automatic penalty.
#   Rscript bench/robustness.R [number of data sets] [first seed] [processes] [output folder]
# Settings that are needed for a fair comparison, of which the first two were pointed out by Ben Bolker:
#  * glmmTMB reports no log likelihood if its Hessian is not positive definite, although its estimates can
#    be the best ones. The value of its objective function is used here.
#  * lme4 stops if a term has as many random effects as there are observations. This check gives a warning here.
#  * The fits are compared by the log likelihood at their estimates, computed by one function (study/likelihood.R),
#    because the value that a package reports can differ from it.
#  * The covariate x has very different scales. autoscale = TRUE is recommended in a warning of lme4 for such data.
#    It is not used if z is constant, because lme4 then stops with an error.
# With an output folder, the data are also written for robustness.jl, which fits them with MixedModels.jl.
suppressWarnings(suppressMessages({library(lme4); library(glmmTMB); library(turboglmm)})); turboglmm_threads(1)
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])); source(file.path(here, "study/likelihood.R"))
arg <- commandArgs(TRUE); nrep <- if (length(arg)) as.integer(arg[1]) else 300L; first <- if (length(arg) > 1) as.integer(arg[2]) else 1L; cores <- if (length(arg) > 2) as.integer(arg[3]) else 1L; out <- if (length(arg) > 3) arg[4]
make <- function(seed) {
    set.seed(seed)
    n <- sample(c(40, 80, 200, 500), 1); q1 <- sample(c(5, 10, 30), 1); q2 <- sample(c(4, 8, 20), 1); sds <- sample(c(0, 0.2, 0.7, 2), 3, TRUE)
    d <- data.frame(x = rnorm(n) * 10^sample(-2:3, 1), z = rbinom(n, 1, sample(c(0.05, 0.5), 1)), a = factor(sample(q1, n, TRUE)), b = factor(sample(q2, n, TRUE)))
    eta <- sample(c(-3, -1, 0), 1) + scale(d$x)[, 1] * sample(c(0, 0.5, 1.5), 1) + rnorm(q1, 0, sds[1])[d$a] + rnorm(q1, 0, sds[2])[d$a] * scale(d$x)[, 1] + rnorm(q2, 0, sds[3])[d$b]
    fam <- sample(c("binomial", "poisson"), 1)
    d$y <- if (fam == "binomial") rbinom(n, 1, plogis(eta)) else rpois(n, exp(pmin(eta, 6)))
    if (length(unique(d$y)) < 2) return(NULL)
    list(d = d, fam = fam, f = list(y ~ x + z + (1 | a), y ~ x + z + (1 | a) + (1 | b), y ~ x + z + (1 + x | a) + (1 | b))[[sample(3, 1)]])
}
control <- function(...) lme4::glmerControl(..., check.nobs.vs.nRE = "warning", check.nobs.vs.nlev = "warning")
fits <- list(turboglmm = function(f, d, fam) turboglmm::turboglmm(f, d, fam, nAGQ = 1, control = turboglmm_control(separation = "warn")),
             glmmTMB = function(f, d, fam) glmmTMB::glmmTMB(f, d, fam),
             "lme4, default" = function(f, d, fam) lme4::glmer(f, d, fam, control = control()),
             "lme4, bobyqa" = function(f, d, fam) lme4::glmer(f, d, fam, control = control(optimizer = "bobyqa")),
             "lme4, nloptwrap" = function(f, d, fam) lme4::glmer(f, d, fam, control = control(optimizer = "nloptwrap")),
             "lme4, bobyqa, autoscale" = function(f, d, fam) lme4::glmer(f, d, fam, control = control(optimizer = "bobyqa", autoscale = length(unique(d$z)) > 1)))
one <- function(seed) {
    o <- make(seed); if (is.null(o)) return(NULL); if (!is.null(out)) write.csv(o$d, file.path(out, paste0(seed, ".csv")), row.names = FALSE)
    lapply(names(fits), function(p) {
        w <- s <- 0; m <- tryCatch(withCallingHandlers(fits[[p]](o$f, o$d, o$fam), warning = function(x) { w <<- w + 1; invokeRestart("muffleWarning") }, message = function(x) { s <<- s + 1; invokeRestart("muffleMessage") }), error = function(x) NULL)
        r <- data.frame(seed = seed, model = deparse1(o$f), family = o$fam, rows = nrow(o$d), package = p, error = is.null(m), warn = w > 0, note = s > 0, reported = NA_real_, ll = NA_real_, sd = NA_real_)
        if (is.null(m)) return(list(row = r)); q <- parameters_of(m); r$reported <- if (p == "glmmTMB") -m$fit$objective else as.numeric(logLik(m)); if (p == "glmmTMB" && m$fit$convergence != 0) r$warn <- TRUE
        r$ll <- laplace_at(o$d, o$fam, q$beta, q$L); r$sd <- largest_sd(o$d, q$L); list(row = r, par = q) })
}
summarize <- function(res) { res$best <- ave(res$ll, res$seed, FUN = function(v) max(v, na.rm = TRUE)); res$gap <- res$best - res$ll
    print(do.call(rbind, lapply(split(res, factor(res$package, unique(res$package))), function(x) data.frame(fits = nrow(x), errors = sum(x$error), warnings = sum(x$warn), "below best by > 1e-3" = sum(x$gap > 1e-3, na.rm = TRUE), "without warning" = sum(x$gap > 1e-3 & !x$warn, na.rm = TRUE), "by > 0.1" = sum(x$gap > 0.1, na.rm = TRUE), "worst gap" = max(x$gap, na.rm = TRUE), check.names = FALSE)))); invisible(res) }
if (is.null(getOption("robustness.define"))) {
    all <- unlist(parallel::mclapply(first + seq_len(nrep) - 1L, one, mc.cores = cores, mc.preschedule = FALSE), recursive = FALSE); res <- do.call(rbind, lapply(all, `[[`, "row")); res <- summarize(res)
    bad <- res[res$package == "turboglmm" & (res$error | !is.finite(res$ll) | res$gap > 1e-3), ]; if (nrow(bad)) print(bad, row.names = FALSE)
    if (!is.null(out)) { saveRDS(list(res = res, par = lapply(all, `[[`, "par")), file.path(out, "fits.rds")); write.csv(unique(res[c("seed", "model", "family")]), file.path(out, "index.csv"), row.names = FALSE) }
}
