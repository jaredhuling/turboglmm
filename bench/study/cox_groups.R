# Cox models with one random intercept: estimates of turboglmm and coxme in simulated data, for the vignette on times to an event.
#   Rscript study/cox_groups.R <data sets> <processes> <file for the results>
# Baseline hazard 1, log hazard ratio 0.5 for the treatment, normal random intercepts, censoring uniform on (0.2, 2).
suppressMessages({library(turboglmm); library(survival); library(parallel)}); turboglmm_threads(1); a <- commandArgs(TRUE); reps <- as.integer(a[1])
designs <- data.frame(design = c("pairs", "clinics", "few"), groups = c(200, 50, 10), size = c(2, 8, 40), sd = c(1, 0.5, 0.5), within = c(TRUE, FALSE, FALSE))
one <- function(j, i) { D <- designs[j, ]; set.seed(7300000L + 10000L * j + i); n <- D$groups * D$size; g <- rep(seq_len(D$groups), each = D$size)
    treated <- if (D$within) rep(0:1, D$groups) else rep(sample(rep(0:1, length.out = D$groups)), each = D$size); t <- rexp(n) / exp(0.5 * treated + rnorm(D$groups, sd = D$sd)[g]); censored <- runif(n, 0.2, 2)
    d <- data.frame(g = factor(g), treated, time = pmin(t, censored), status = as.integer(t <= censored)); row <- function(package, b, se, ci, sd) data.frame(design = D$design, i, package, b, se, low = ci[1], high = ci[2], sd, events = sum(d$status))
    f <- suppressMessages(turboglmm(Surv(time, status) ~ treated + (1 | g), d)); m <- coxme::coxme(Surv(time, status) ~ treated + (1 | g), d); s <- sqrt(as.numeric(vcov(m)))
    rbind(row("turboglmm", fixef(f)[[1]], sqrt(vcov(f)[1]), as.numeric(confint(f, "treated")), sqrt(VarCorr(f)$g[1])), row("coxme", m$coefficients[[1]], s, m$coefficients[[1]] + c(-1, 1) * qnorm(0.975) * s, sqrt(as.numeric(m$vcoef$g)))) }
J <- expand.grid(i = seq_len(reps), j = seq_len(nrow(designs))); r <- mclapply(seq_len(nrow(J)), function(k) try(one(J$j[k], J$i[k]), silent = TRUE), mc.cores = as.integer(a[2])); bad <- vapply(r, inherits, TRUE, "try-error"); cat("errors", sum(bad), "\n"); if (any(bad)) print(r[bad][[1]])
r <- do.call(rbind, r[!bad]); r$design <- factor(r$design, designs$design); saveRDS(r, a[3])
s <- do.call(rbind, lapply(split(r, list(r$package, r$design)), function(z) data.frame(design = z$design[1], package = z$package[1], n = nrow(z), events = mean(z$events), b = mean(z$b), mcse = sd(z$b) / sqrt(nrow(z)), sd = mean(z$sd), mcse_sd = sd(z$sd) / sqrt(nrow(z)), coverage = mean(z$low < 0.5 & z$high > 0.5), se = mean(z$se), emp = sd(z$b)))); print(s, row.names = FALSE, digits = 3)
