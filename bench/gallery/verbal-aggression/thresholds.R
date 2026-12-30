# Differences between the coefficients of two logistic models, for the answers "yes" and "perhaps or yes", in the data of the article "Verbal aggression" and
# in 200 data sets that are simulated from its cumulative model, in which the coefficients are equal. Run from bench/gallery/verbal-aggression: Rscript thresholds.R
library(turboglmm); turboglmm_threads(1)
d <- lme4::VerbAgg; d$anger <- as.numeric(scale(d$Anger))
model <- turboglmm(resp ~ mode * Gender + situ + btype + anger + (1 + mode + situ + btype | id) + (1 | item), d, family = cumulative())
binary <- function(y) { d$y <- y; f <- turboglmm(y ~ mode * Gender + situ + btype + anger + (1 + mode + situ + btype | id) + (1 | item), d, family = binomial); stopifnot(f$fit$converged); fixef(f)[-1] }
both <- function(resp) c(binary(resp != "no"), binary(resp == "yes"))
observed <- both(d$resp); p <- length(observed) / 2; answers <- simulate(correct_laplace(model), 200, seed = 5309)
x <- vapply(answers, function(y) both(as.character(factor(y, levels(d$resp)))), numeric(2 * p)); difference <- function(v) v[p + 1:p] - v[1:p]
s <- apply(x, 2, difference); o <- difference(observed); z <- (o - rowMeans(s)) / apply(s, 1, sd)
results <- data.frame(coefficient = names(observed)[1:p], perhaps = observed[1:p], yes = observed[p + 1:p], difference = o, mean = rowMeans(s), deviation = apply(s, 1, sd), z, p.value = (1 + rowSums(abs(s - rowMeans(s)) >= abs(o - rowMeans(s)))) / (ncol(s) + 1))
print(results, digits = 3, row.names = FALSE); write.csv(results, "thresholds.csv", row.names = FALSE)
