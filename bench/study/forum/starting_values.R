# The three questions with links that restrict the linear predictor, fitted from other starting values: "constant" is the
# same mean for all rows, and "estimates" are the estimates of turboglmm.
#   Rscript bench/study/forum/starting_values.R <folder of the data>
suppressWarnings(suppressMessages({library(lme4); library(glmmTMB); library(turboglmm)})); dir <- commandArgs(TRUE)[1]; q <- function(i, k = 1) readRDS(sprintf("%s/q/%s_%d.rds", dir, i, k))
a <- droplevels(q("CV159451")); b <- q("SO38357083", 2); c1 <- q("SO40965685"); c1$response <- c1$Ndifference + 74337
M <- list(CV159451 = list(Outcome ~ Exposure + (1 | Study), a, binomial("log"), c(-0.2, 0)), SO38357083 = list(y ~ x + (1 | tag), b, gaussian("log"), c(log(mean(b$y)), 0)),
          SO40965685 = list(response ~ netm1011 + d1011 + b0001 + (1 | region), c1, Gamma("identity"), c(mean(c1$response), 0, 0, 0)))
value <- function(e) tryCatch({ m <- suppressMessages(suppressWarnings(e())); if (inherits(m, "glmmTMB")) -m$fit$objective else as.numeric(logLik(m)) }, error = function(x) NA)
for (k in names(M)) { m <- M[[k]]; own <- turboglmm(m[[1]], m[[2]], m[[3]], nAGQ = 1); s <- list(constant = m[[4]], estimates = unname(fixef(own))); cat(k, "turboglmm", format(as.numeric(logLik(own)), nsmall = 3), "\n")
    for (i in names(s)) cat("  ", i, "| glmmTMB", format(value(function() glmmTMB(m[[1]], m[[2]], m[[3]], start = list(beta = s[[i]], theta = -1))), nsmall = 3),
                            "| lme4", format(value(function() glmer(m[[1]], m[[2]], m[[3]], start = list(fixef = s[[i]], theta = 0.3), control = glmerControl("bobyqa"))), nsmall = 3), "\n") }
