# The question about recaptured animals (CV 88960), fitted with the sampling effort as the offset, as it was posted, with its
# logarithm, and with the centered logarithm. The last two are the same model apart from the value of the intercept.
#   Rscript bench/study/forum/offset.R <folder of the data> <output file>
suppressWarnings(suppressMessages({library(lme4); library(glmmTMB); library(turboglmm)})); a <- commandArgs(TRUE); d <- readRDS(file.path(a[1], "q/CV88960_1.rds")); d$log.effort <- log(d$sampl_effort); d$centered <- d$log.effort - mean(d$log.effort)
fits <- list(turboglmm = function(f) turboglmm(f, d, binomial), glmmTMB = function(f) glmmTMB(f, d, binomial), "lme4, default" = function(f) glmer(f, d, binomial), "lme4, adjusted" = function(f) glmer(f, d, binomial, control = glmerControl("bobyqa", autoscale = TRUE)))
r <- do.call(rbind, lapply(c("sampl_effort", "log.effort", "centered"), function(o) do.call(rbind, lapply(names(fits), function(p) {
    f <- as.formula(paste0("cbind(marked, unmarked) ~ area + (1 | site) + offset(", o, ")")); m <- tryCatch(suppressWarnings(suppressMessages(fits[[p]](f))), error = function(e) NULL)
    b <- if (is.null(m)) NA else (if (p == "glmmTMB") fixef(m)$cond else fixef(m))[["areaII"]]; se <- if (is.null(m)) NA else { V <- vcov(m); sqrt(as.matrix(if (p == "glmmTMB") V$cond else V)["areaII", "areaII"]) }
    data.frame(offset = o, package = p, ll = if (is.null(m)) NA else if (p == "glmmTMB") -m$fit$objective else as.numeric(logLik(m)), estimate = b, std.error = se) }))))
print(r, digits = 5); saveRDS(list(fits = r, effort = range(d$sampl_effort)), a[2])
