# Accuracy of the Laplace approximation and of correct_laplace() in 200 data sets with the persons and items of the article "Verbal aggression".
# The answers are simulated from the corrected model of the article. Run from bench/gallery/verbal-aggression: Rscript correction.R
library(turboglmm); turboglmm_threads(1)
d <- lme4::VerbAgg; d$anger <- as.numeric(scale(d$Anger))
estimate <- function(d) turboglmm(resp ~ mode * Gender + situ + btype + anger + (1 + mode + situ + btype | id) + (1 | item), d, family = cumulative())
values <- function(f) c(fixef(f), sd_id = sqrt(diag(f$Sigma$id)), sd_item = sqrt(f$Sigma$item[1]))
errors <- function(f) sqrt(diag(as.matrix(vcov(f))))[names(fixef(f))]
start <- correct_laplace(estimate(d)); truth <- values(start); answers <- simulate(start, 200, seed = 4201)
one <- function(y) { d$resp <- factor(y, levels(d$resp), ordered = TRUE); a <- estimate(d); b <- correct_laplace(a); stopifnot(a$fit$converged); c(values(a), values(b), errors(a), errors(b)) }
x <- vapply(answers, one, numeric(2 * length(truth) + 2 * length(fixef(start)))); k <- length(truth); p <- length(fixef(start))
part <- function(rows) data.frame(mean = rowMeans(x[rows, ]), deviation = apply(x[rows, ], 1, sd)); se <- function(rows) c(rowMeans(x[rows, ]), rep(NA, k - p))
results <- rbind(data.frame(method = "Laplace", parameter = names(truth), truth, part(1:k), standard_error = se(2 * k + 1:p)), data.frame(method = "corrected", parameter = names(truth), truth, part(k + 1:k), standard_error = se(2 * k + p + 1:p)))
print(results, digits = 3, row.names = FALSE); write.csv(results, "correction.csv", row.names = FALSE)
