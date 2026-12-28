# The simulated herd sizes (CV 521174), fitted with glmmTMB from 24 sets of random starting values, to examine whether a
# higher log likelihood than that of turboglmm exists.
#   Rscript bench/study/forum/random_starts.R <folder of the data> <processes> <output file>
suppressWarnings(suppressMessages({library(glmmTMB); library(turboglmm)})); a <- commandArgs(TRUE); d <- read.csv(file.path(a[1], "csv/CV521174.csv"), stringsAsFactors = TRUE); d$food.quantity <- as.numeric(scale(d$food.quantity)); d$day <- numFactor(d$survey_day_n)
own <- turboglmm(Herd_size_n ~ food.quantity + (1 + food.quantity | Locality) + (1 + food.quantity | Year_Month) + exp(survey_day_n | Locality), d, poisson, nAGQ = 1)
f <- Herd_size_n ~ food.quantity + (1 + food.quantity | Locality) + (1 + food.quantity | Year_Month) + ou(day + 0 | Locality)
r <- parallel::mclapply(1:24, function(i) { set.seed(100 + i); s <- list(beta = c(rnorm(1, 1.7, 0.5), rnorm(1, 0.25, 0.3)), theta = c(rnorm(2, -1, 1), rnorm(1, 0, 2), rnorm(2, -2, 1.5), rnorm(1, 0, 2), rnorm(1, 0, 1), rnorm(1, 0, 2)))
    tryCatch(-suppressWarnings(glmmTMB(f, d, poisson, start = s, control = glmmTMBControl(optCtrl = list(iter.max = 2000, eval.max = 3000))))$fit$objective, error = function(e) NA) }, mc.cores = as.integer(a[2]))
r <- list(turboglmm = as.numeric(logLik(own)), glmmTMB = sort(unlist(r), decreasing = TRUE)); print(r, digits = 8); saveRDS(r, a[3])
