# Evaluation of the messages about p-values from the results of reliability_run.R. The script was written before the assessment designs were run.
#   Rscript bench/study/reliability_evaluate.R <directory with the results> <development or assessment> <output file>
# Requirements that were fixed before the assessment, where the actual rate is the share of data sets of a design in which the test of a
# coefficient that is zero rejects at the 5% level:
#   1. In at least 80% of the designs with a warning in more than half of the data sets, the actual rate is outside 3 to 7%.
#   2. The warning appears in at most 5% of all data sets from correct models with an actual rate of 4 to 6%.
#   3. If the actual rate is above 10%, the warning appears in at least 90% of data sets for counts and Gamma responses with more than 12 groups.
#      Other designs are reported separately, because the development designs showed that their data do not contain enough information.
#   4. If the actual rate is above 10%, the recommended model has a rate of 3 to 7% in at least 80% of designs.
a <- commandArgs(TRUE); D <- read.csv(sprintf("bench/study/reliability_%s.csv", a[2])); f <- function(j) sprintf("%s/%s_%03d.rds", a[1], a[2], j); D <- D[file.exists(f(D$design)), ]
rate <- function(p) if (all(is.na(p))) NA else mean(p < 0.05, na.rm = TRUE)
R <- do.call(rbind, lapply(D$design, function(j) { r <- readRDS(f(j)); data.frame(fits = nrow(r), failed = attr(r, "failed"), wald = rate(r$wald), lr = rate(r$lr), lr_chisq = rate(r$lr_chisq), score = rate(r$score), flip = rate(r$flip), robust = rate(r$robust), better = rate(r$better), better_missing = mean(is.na(r$better)), message = mean(r$message), note = mean(r$row == "note"), errors = mean(nzchar(r$errors))) })); D <- cbind(D, R)
D$over <- is.finite(D$size) & D$family == "poisson"; D$varies <- D$slope > 0 & !D$fitted_slope; D$wrong <- D$over | D$varies
cat(nrow(D), "designs,", sum(D$fits), "fits,", sum(D$failed), "failed\n")
show <- function(x) { v <- c("design", "family", "level", "m", "k", "effect", "sd", "slope", "fitted_slope", "size", "crossed", "wald", "better", "message", "note"); if (nrow(x)) print(format(x[v], digits = 2), row.names = FALSE) }
x <- D[D$message > 0.5, ]; ok <- x$wald < 0.03 | x$wald > 0.07; cat("\n1. Warned in more than half of the data sets:", nrow(x), "designs; actual rate outside 3 to 7%:", sum(ok), sprintf("(%.0f%%, required 80%%)\n", 100 * mean(ok))); show(x[!ok, ])
x <- D[!D$wrong & D$wald >= 0.04 & D$wald <= 0.06, ]; w <- sum(x$message * x$fits) / sum(x$fits); cat("\n2. Correct model, actual rate 4 to 6%:", nrow(x), "designs; warned in", sprintf("%.1f%% of all data sets (required at most 5%%), at most %.1f%% in one design\n", 100 * w, 100 * max(x$message)))
x <- D[!D$wrong, ]; cat("   All correct models:", nrow(x), "designs;", sprintf("%.1f%% on average, at most %.1f%%; above 5%% in %d designs\n", 100 * mean(x$message), 100 * max(x$message), sum(x$message > 0.05))); show(x[x$message > 0.06, ])
x <- D[D$wald > 0.10, ]; g <- ifelse(x$m <= 12, "12 or fewer groups", ifelse(x$family == "binomial", "binary, more than 12 groups", "counts and Gamma, more than 12 groups")); cat("\n3. Actual rate above 10%:", nrow(x), "designs (required: 90% of data sets warned for counts and Gamma with more than 12 groups)\n")
for (k in unique(g)) { y <- x[g == k, ]; cat("   ", k, ":", nrow(y), "designs, warned in", sprintf("%.0f%% of data sets on average (%.0f to %.0f%%); at least 90%% in %d designs\n", 100 * mean(y$message), 100 * min(y$message), 100 * max(y$message), sum(y$message >= 0.9))) }; show(x[order(x$message), ])
x <- x[!is.na(x$better), ]; ok <- x$better >= 0.03 & x$better <= 0.07; cat("\n4. Recommended model where the actual rate is above 10%:", nrow(x), "designs; rate 3 to 7%:", sum(ok), sprintf("(%.0f%%, required 80%%)\n", 100 * mean(ok))); show(x[!ok, ])
x <- D[!D$wrong, ]; cat("\nCorrect models, range of the rejection rates\n"); print(round(sapply(x[c("wald", "lr", "lr_chisq", "score", "flip", "robust")], quantile, c(0, 0.05, 0.5, 0.95, 1), na.rm = TRUE), 3)); cat("\nCorrect models with a Wald rate above 7%\n"); show(x[x$wald > 0.07, ])
saveRDS(D, a[3])
