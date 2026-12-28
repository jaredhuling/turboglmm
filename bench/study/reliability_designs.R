# Designs for the study of the p-values of coefficients and of the messages about them. Writes two files, which are not changed after the first run:
#   reliability_development.csv   designs for the development of the rules
#   reliability_assessment.csv    designs for their assessment, drawn at random
#   Rscript bench/study/reliability_designs.R
# The tested coefficient is zero in each design. Columns:
#   family, level    response and its level (probability, or mean of a count, for a random effect of zero)
#   m, k, cv         number of groups, average size, coefficient of variation of the sizes
#   effect, treated  "between" (whole groups are treated, `treated` of them) or "within" (a covariate that varies within groups)
#   sd, slope        standard deviations of the random intercept and of the random slope of the tested covariate
#   fitted_slope     whether the fitted model contains the random slope
#   size             parameter of the negative binomial distribution of the counts (Inf: none), which a Poisson model omits
#   crossed          number of levels of a second, crossed factor (0: none)
#   shape            distribution of the random effects: "normal" or "skewed" (a shifted exponential distribution)
if (file.exists("bench/study/reliability_assessment.csv")) stop("the designs exist already and must not be changed")
base <- data.frame(family = "binomial", level = 0.3, m = 12, k = 10, cv = 0, effect = "between", treated = 6, sd = 0.7, slope = 0, fitted_slope = FALSE, size = Inf, crossed = 0, shape = "normal")
vary <- function(..., from = base) { g <- expand.grid(..., stringsAsFactors = FALSE); d <- from[rep(1, nrow(g)), ]; d[names(g)] <- g; d }
responses <- data.frame(family = c("binomial", "binomial", "binomial", "poisson", "poisson", "nbinom2", "Gamma"), level = c(0.05, 0.2, 0.5, 0.5, 5, 2, 2), size = c(Inf, Inf, Inf, Inf, Inf, 1.5, Inf))
core <- do.call(rbind, lapply(seq_len(nrow(responses)), function(i) { r <- responses[i, ]; d <- vary(m = c(4, 6, 8, 12, 20, 40, 100), effect = c("half", "few", "within")); d[names(r)] <- r; d }))
core$treated <- ifelse(core$effect == "half", core$m / 2, ifelse(core$effect == "few", ifelse(core$m < 20, 2, 3), 0)); core <- core[!(core$effect == "few" & core$m == 4), ]; core$effect <- ifelse(core$effect == "within", "within", "between")
one <- rbind(vary(sd = c(0, 0.3, 1.5, 2), m = c(6, 12, 40)), vary(k = c(3, 30, 100), m = c(6, 12, 40)), vary(cv = 1, m = c(6, 12, 40)), vary(shape = "skewed", m = c(6, 12, 40)), vary(crossed = c(6, 20), m = c(12, 40)))
one$treated <- one$m / 2
slopes <- vary(slope = c(0.2, 0.6), fitted_slope = c(FALSE, TRUE), m = c(8, 20, 60), k = c(10, 40), family = c("binomial", "poisson"), effect = "within", treated = 0)
over <- vary(size = c(1.5, 5), m = c(8, 20, 60), family = "poisson", level = 3, effect = c("within", "between")); over$treated <- ifelse(over$effect == "between", over$m / 2, 0)
slopes$level <- ifelse(slopes$family == "poisson", 3, 0.3)
development <- unique(rbind(core, one, slopes, over))

set.seed(20261227); n <- 300; pick <- function(x, p = NULL) sample(x, n, TRUE, p)
a <- data.frame(family = pick(c("binomial", "poisson", "nbinom2", "Gamma"), c(0.5, 0.3, 0.1, 0.1)), m = round(exp(runif(n, log(4), log(150)))), k = round(exp(runif(n, log(3), log(60)))), cv = round(runif(n, 0, 1.2), 2),
                effect = pick(c("between", "within")), sd = round(ifelse(runif(n) < 0.15, 0, runif(n, 0.1, 2)), 2), slope = round(ifelse(runif(n) < 0.5, 0, runif(n, 0.05, 0.8)), 2), fitted_slope = runif(n) < 0.4, size = round(ifelse(runif(n) < 0.6, Inf, exp(runif(n, 0, 3))), 2),
                crossed = ifelse(runif(n) < 0.8, 0, round(exp(runif(n, log(5), log(40))))), shape = pick(c("normal", "skewed"), c(0.8, 0.2)))
a$level <- ifelse(a$family == "binomial", signif(plogis(runif(n, qlogis(0.03), qlogis(0.6))), 2), signif(exp(runif(n, log(0.3), log(10))), 2))
a$treated <- ifelse(a$effect == "between", pmax(2, round(a$m * runif(n, 0.1, 0.5))), 0)
a$slope[a$effect == "between"] <- 0; a$fitted_slope[a$effect == "between"] <- FALSE; a$size[!a$family %in% c("poisson", "nbinom2")] <- Inf; a$size[a$family == "nbinom2" & is.infinite(a$size)] <- 2
a$crossed[a$m * a$k < 8 * a$crossed] <- 0 # too few rows for the second factor
stopifnot(all(names(a) %in% names(base)), all(a$treated < a$m))
out <- function(d, f) { rownames(d) <- NULL; write.csv(cbind(design = seq_len(nrow(d)), d[names(base)]), f, row.names = FALSE); cat(f, nrow(d), "designs\n") }
out(development, "bench/study/reliability_development.csv"); out(a, "bench/study/reliability_assessment.csv")
