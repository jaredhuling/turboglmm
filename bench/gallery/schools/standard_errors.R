# Standard errors with balancing weights in 1,000 data sets with the schools and students of the article "Catholic and public schools". The scores are
# simulated from the model of the article. Run from bench/gallery/schools: Rscript standard_errors.R
library(turboglmm); turboglmm_threads(1)
d <- merge(as.data.frame(nlme::MathAchieve)[c("School", "MathAch", "SES", "Minority", "Sex")], as.data.frame(nlme::MathAchSchool), by = "School"); d$School <- factor(as.character(d$School))
estimate <- function(d) turboglmm(MathAch ~ Sector * SES + MEANSES + Minority + Sex + Size + (1 + Minority | School), d)
covariates <- ~ SES + Minority + Sex + Size; fit <- estimate(d); truth <- average_effects(fit, "Sector")$estimate; scores <- simulate(fit, 1000, seed = 3107)
energy <- weights(suppressMessages(average_effects(fit, "Sector", balancing_weights = covariates, balancing_method = "energy"))) # they do not depend on the scores
one <- function(y) { d$MathAch <- y; f <- estimate(d); a <- suppressMessages(list(average_effects(f, "Sector"), average_effects(f, "Sector", balancing_weights = covariates), average_effects(f, "Sector", balancing_weights = energy)))
    if (!f$fit$converged) stop("a fit did not converge"); unlist(lapply(a, function(z) c(z$estimate, z$std.error, z$conf.low <= truth & truth <= z$conf.high))) }
x <- array(vapply(scores, one, numeric(9)), c(3, 3, length(scores)))
results <- data.frame(method = c("model", "logistic", "energy"), truth, mean = rowMeans(x[1, , ]), deviation = apply(x[1, , ], 1, sd), standard_error = rowMeans(x[2, , ]), coverage = rowMeans(x[3, , ])); print(results, digits = 3)
write.csv(results, "standard_errors.csv", row.names = FALSE)
