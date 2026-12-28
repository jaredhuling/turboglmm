# P-values of the available tests of a coefficient that is zero, and the properties of each fit from which messages can be derived.
#   Rscript bench/study/reliability_run.R <development or assessment> <data sets per design> <processes> [bootstrap samples] [designs, e.g. 1:20]
# One file for each design in results/reliability/, so that an interrupted run can be continued. The rules are applied afterward to the stored
# properties, so that no fit has to be repeated. Data set i of design j has its own seed.
suppressWarnings(suppressMessages(library(turboglmm))); turboglmm_threads(1); a <- commandArgs(TRUE)
set <- match.arg(a[1], c("development", "assessment")); B <- as.integer(a[2]); cores <- as.integer(a[3]); boot <- if (length(a) > 3) as.integer(a[4]) else 0L
D <- read.csv(sprintf("bench/study/reliability_%s.csv", set)); which <- if (length(a) > 4) eval(parse(text = a[5])) else D$design
dir <- "bench/results/reliability"; dir.create(dir, showWarnings = FALSE, recursive = TRUE)

simulate_data <- function(z) {
    size <- if (z$cv > 0) pmax(1, round(rgamma(z$m, 1 / z$cv^2, 1 / (z$cv^2 * z$k)))) else rep(z$k, z$m)
    effect <- function(n) if (z$shape == "skewed") rexp(n) - 1 else rnorm(n)
    d <- data.frame(id = factor(rep(seq_len(z$m), size))); n <- nrow(d); g <- as.integer(d$id)
    d$x <- if (z$effect == "between") sample(rep(1:0, c(z$treated, z$m - z$treated)))[g] else rnorm(n)
    e <- (if (z$family == "binomial") qlogis(z$level) else log(z$level)) + z$sd * effect(z$m)[g] + z$slope * effect(z$m)[g] * d$x
    if (z$crossed > 0) { d$b <- factor(sample(z$crossed, n, TRUE)); e <- e + 0.5 * rnorm(z$crossed)[as.integer(d$b)] }
    d$y <- switch(z$family, binomial = rbinom(n, 1, plogis(e)), Gamma = rgamma(n, 2, 2 / exp(e)), if (is.finite(z$size)) rnbinom(n, mu = exp(e), size = z$size) else rpois(n, exp(e)))
    d
}
one <- function(j, i) {
    z <- D[D$design == j, ]; set.seed((if (set == "assessment") 5e8 else 1e8) + 1e5 * j + i); d <- simulate_data(z)
    f <- y ~ x + (1 | id); if (z$fitted_slope) f <- y ~ x + (1 + x | id); if (z$crossed > 0) f <- update(f, . ~ . + (1 | b))
    fam <- switch(z$family, binomial = binomial(), poisson = poisson(), nbinom2 = "nbinom2", Gamma = Gamma("log"))
    errors <- character(); quiet <- function(e, otherwise, label) tryCatch(suppressMessages(suppressWarnings(e)), error = function(c) { errors <<- c(errors, paste0(label, ": ", conditionMessage(c))); otherwise })
    value <- function(e, label) as.numeric(quiet(e, NA_real_, label)) # an error is recorded with the results
    m <- tryCatch(suppressMessages(suppressWarnings(turboglmm(f, d, fam))), error = function(e) NULL); if (is.null(m)) return(NULL)
    s <- coef(summary(m)); robust <- quiet(cluster_robust(m, d$id), NULL, "robust")
    lr <- quiet(test_effects(m, "x", method = "lr"), NULL, "lr")
    # the improvement of the likelihood by a random slope that the model does not contain
    v <- quiet(turboglmm:::varying_effects(m), NULL, "slope"); slope <- if (is.null(v) || !v$tested) NA else max(v$statistics$statistic, na.rm = TRUE)
    message <- length(quiet(turboglmm:::tests_note(m), NULL, "message")) > 0L; row <- quiet(turboglmm:::test_rows(m), NULL, "rows"); row <- if (length(row)) row[[1L]][[1L]] else "none"
    # the test in the model that the messages recommend: a random slope if the effect varies, the negative binomial distribution for overdispersed counts
    over <- is.finite(z$size) && z$family == "poisson"; varies <- z$effect == "within" && z$slope > 0 && !z$fitted_slope
    better <- if (z$effect == "within" && (over || varies)) value(coef(summary(turboglmm(if (varies) update(f, . ~ . - (1 | id) + (1 + x | id)) else f, d, if (over) "nbinom2" else fam)))["x", 5], "better") else NA
    group <- tapply(d$y, d$id, sum); arm <- if (z$effect == "between") tapply(d$y, d$x, sum) else sum(d$y)
    w <- if (z$effect == "between") tapply(d$x, d$id, length) else tapply(d$x, d$id, function(x) sum((x - mean(x))^2)) # information about the coefficient from each group, without regard to the random effects
    with_events <- if (z$effect == "between") min(tapply(group > 0, tapply(d$x, d$id, `[`, 1L), sum)) else sum(group > 0)
    if (z$effect == "between") { arm_of <- tapply(d$x, d$id, `[`, 1L); w <- w / tapply(w, arm_of, sum)[as.character(arm_of)] } else w <- w / sum(w) # share within the arm
    approx <- if (m$nAGQ == 1L) value(max(abs(check_laplace(m)$change.in.se), na.rm = TRUE), "laplace") else NA
    data.frame(design = j, set = i, estimate = s["x", 1], se = s["x", 2], df = s["x", 3], wald = s["x", 5], lr_statistic = if (is.null(lr)) NA else lr$statistic, lr = if (is.null(lr)) NA else lr$p.value, lr_chisq = if (is.null(lr)) NA else pchisq(lr$statistic, lr$df1, lower.tail = FALSE),
        score = value(test_effects(m, "x", method = "score")$p.value, "score"), flip = value(test_effects(m, "x", method = "flip", cluster = d$id, nsim = 999)$p.value, "flip"), robust = if (is.null(robust)) NA else value(test_effects(robust, "x")$p.value, "robust"),
        bootstrap = if (boot > 0) value(test_effects(m, "x", method = "bootstrap", nsim = boot, seed = i)$p.value, "bootstrap") else NA,
        message = message, row = row, better = better, robust_se = if (is.null(robust)) NA else sqrt(vcov(robust)["x", "x"]), slope_statistic = slope, pearson = value(mean(residuals(m, "pearson")^2), "pearson"), sd_id = sqrt(m$Sigma[["id"]][1]), singular = any(m$singular), nAGQ = m$nAGQ,
        converged = isTRUE(m$fit$converged), penalized = isTRUE(m$spec$prior$soft), rows = nrow(d), groups = nlevels(d$id), events = min(arm), empty_groups = mean(group == 0), groups_with_events = with_events, largest_share = max(w), laplace = approx, errors = paste(errors, collapse = " | "))
}
for (j in which) {
    file <- sprintf("%s/%s_%03d%s.rds", dir, set, j, if (boot > 0) "_bootstrap" else ""); if (file.exists(file)) next
    r <- parallel::mclapply(seq_len(B), function(i) one(j, i), mc.cores = cores); bad <- vapply(r, inherits, TRUE, "try-error"); failed <- sum(bad | vapply(r, is.null, TRUE)); r <- do.call(rbind, r[!bad])
    attr(r, "failed") <- failed; attr(r, "version") <- as.character(packageVersion("turboglmm")); saveRDS(r, file)
    reject <- function(v) if (all(is.na(v))) "    NA" else sprintf("%6.3f", mean(v < 0.05, na.rm = TRUE))
    messages <- sort(table(unlist(strsplit(r$errors[nzchar(r$errors)], " | ", fixed = TRUE))), decreasing = TRUE)
    cat(sprintf("%s %3d  wald %s  lr %s  score %s  flip %s  robust %s  bootstrap %s  (%d fits, %d failed)\n", set, j, reject(r$wald), reject(r$lr), reject(r$score), reject(r$flip), reject(r$robust), reject(r$bootstrap), nrow(r), failed)); if (length(messages)) cat(sprintf("      %d times %s\n", messages, names(messages)), sep = "")
}
