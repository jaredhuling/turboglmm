# Shared by the timing scripts. One thread, CPU seconds (user + system), and default settings except nAGQ = 1.
suppressWarnings(suppressMessages({library(turboglmm); library(glmmTMB); library(lme4)})); turboglmm_threads(1); Sys.setenv(OMP_NUM_THREADS = 1)
packages <- c("turboglmm", "glmmTMB", "lme4"); limit <- 100 # a package is not tried on larger problems once a fit is predicted to exceed this many seconds
cpu <- function(f) { best <- Inf; v <- NULL; for (i in 1:3) { gc(FALSE); t <- sum(system.time(v <- suppressMessages(suppressWarnings(f())))[1:2]); best <- min(best, t); if (t > 1.5) break }; list(time = best, ll = tryCatch(as.numeric(logLik(v)), error = function(e) NA), fit = v) }
fit_with <- function(package, f, d, family, zi = NULL, ...) switch(package,
    turboglmm = turboglmm(f, d, switch(family, nbinom2 = turboglmm::nbinom2(), beta = turboglmm::beta_family(), Gamma = Gamma("log"), zip = poisson(), get(family)()), ziformula = if (family == "zip") ~ 1, nAGQ = 1, ...),
    glmmTMB = glmmTMB(f, data = d, family = switch(family, nbinom2 = glmmTMB::nbinom2(), beta = glmmTMB::beta_family(), Gamma = Gamma("log"), zip = poisson(), get(family)()), ziformula = if (family == "zip") ~ 1 else ~ 0, REML = family == "gaussian", control = glmmTMBControl(parallel = 1)),
    lme4 = switch(family, gaussian = lmer(f, d), nbinom2 = glmer.nb(f, d), Gamma = glmer(f, d, Gamma("log")), glmer(f, d, get(family)())))
can <- function(package, family) !(package == "lme4" && family %in% c("beta", "zip"))
# growth: how the time is expected to grow with `size`, for deciding what to skip
run_grid <- function(sizes, make, formula, family, label, growth = 1.1) { out <- NULL; last <- stats::setNames(rep(NA, 3), packages); prev <- last
    for (s in sizes) { set.seed(1000 + round(log(s) * 100)); d <- make(s); for (p in packages) { if (!can(p, family)) next; g <- if (is.na(last[p])) 0 else last[p] * (s / prev[p])^growth; if (g > limit) next
        r <- tryCatch(cpu(function() fit_with(p, if (is.function(formula)) formula(s) else formula, d, family)), error = function(e) { cat(p, s, conditionMessage(e), "\n"); NULL }); if (is.null(r)) next
        last[p] <- r$time; prev[p] <- s; out <- rbind(out, data.frame(study = label, family = family, size = s, rows = nrow(d), package = p, time = r$time, loglik = r$ll)); cat(sprintf("%-10s %-9s %8g %-10s %8.3f  %.4f\n", label, family, s, p, r$time, r$ll)); flush(stdout()) } }
    out }
