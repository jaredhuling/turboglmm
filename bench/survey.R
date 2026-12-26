# Bias and coverage of svyglmm() under different kinds of selection.
#   Rscript bench/survey.R <data sets> <processes>
# Each data set has 100 primary sampling units from 10 strata of a population with 1,500, and a binary response.
library(turboglmm); suppressPackageStartupMessages(library(survey)); turboglmm_threads(1)
args <- commandArgs(TRUE); sims <- if (length(args)) as.integer(args[1]) else 500L; cores <- if (length(args) > 1) as.integer(args[2]) else 4L

truth <- c("(Intercept)" = -0.5, x = 0.7, z = 0.5, sd1 = 0.8, sd2 = 0.6)

# One stage of clusters. Clusters with a large random effect are selected more often in all designs. Within clusters the selection is
#   unrelated: random rates;  response: a rate three times as high if the response is 1;
#   slope: a rate three times as high if z = 1, and z has a random slope;  size: a fixed number of units,
#   from clusters selected in proportion to their size, which is related to the random effect.
draw <- function(design, n) {
    M <- 1500L; stratum <- rep(1:10, each = 150L); u <- rnorm(M, 0, truth[["sd1"]]); v <- if (design == "slope") rnorm(M, 0, truth[["sd2"]]) else numeric(M)
    N <- if (design == "size") pmax(20, round(100 * exp(0.6 * u))) else sample(60:140, M, TRUE)
    s <- if (design == "size") N else exp(0.5 * u / truth[["sd1"]]); p1 <- pmin(1, 10 * s / ave(s, stratum, FUN = sum))
    j <- which(runif(M) < p1); d <- do.call(rbind, lapply(j, function(k) {
        z <- rbinom(N[k], 1L, 0.5); x <- rnorm(N[k]); y <- rbinom(N[k], 1L, plogis(truth[[1L]] + truth[["x"]] * x + truth[["z"]] * z + u[k] + v[k] * z))
        if (design == "size") { i <- sample.int(N[k], min(n, N[k])); p2 <- rep(length(i) / N[k], N[k]) }
        else { r <- switch(design, unrelated = exp(rnorm(N[k], sd = 0.6) - 0.18), response = ifelse(y == 1, 3, 1) / 2, slope = ifelse(z == 1, 3, 1) / 2); p2 <- pmin(0.95, n * r / 100); i <- which(runif(N[k]) < p2) }
        if (!length(i)) return(NULL); data.frame(school = k, stratum = stratum[k], x = x[i], z = z[i], y = y[i], w1 = 1 / p1[k], w2 = 1 / p2[i]) }))
    d$w <- d$w1 * d$w2; d
}
row <- function(f, method, df = NULL) {
    vp <- exp(f$varpar[startsWith(names(f$varpar), "sd(")]); est <- c(fixef(f), sd1 = vp[[1L]], if (length(vp) > 1L) c(sd2 = vp[[2L]])); se <- sqrt(diag(vcov(f))); q <- if (is.null(f$robust)) 1.96 else qt(0.975, f$robust$m - 1)
    data.frame(method, term = names(est), error = est - truth[names(est)], cover = c(abs(fixef(f) - truth[names(fixef(f))]) < q * se, rep(NA, length(vp))))
}
one <- function(i, design, n) {
    set.seed(7.3e6 + i); d <- draw(design, n); fo <- if (design == "slope") y ~ x + z + (1 + z | school) else y ~ x + z + (1 | school)
    two <- svydesign(ids = ~ school + 1, strata = ~ stratum, weights = ~ w1 + w2, data = d); single <- svydesign(ids = ~ school, strata = ~ stratum, weights = ~ w, data = d)
    how <- c("effective", "size", "none", if (design == "slope") "by_slope"); quiet <- function(e) suppressMessages(suppressWarnings(e))
    out <- c(list(row(quiet(turboglmm(fo, d, binomial)), "unweighted")), lapply(how, function(k) row(quiet(svyglmm(fo, two, binomial, scaling = k)), k)), list(row(quiet(svyglmm(fo, single, binomial)), "one weight")))
    cbind(design, n, sim = i, do.call(rbind, out))
}
# Three levels: 60 districts from 6 strata, about 6 schools in each, and about 12 students in each school, whose selection is unrelated to the response.
nested <- function(i, family, related) { # related: does the selection of schools depend on their random effects?
    set.seed(8.7e6 + i); K <- 600L; st <- rep(1:6, each = 100L); a <- rnorm(K, 0, 0.6); s <- exp(0.5 * a / 0.6); p1 <- pmin(1, 10 * s / ave(s, st, FUN = sum))
    d <- do.call(rbind, lapply(which(runif(K) < p1), function(k) { b <- rnorm(20L, 0, 0.7); r <- exp(0.4 * if (related) b / 0.7 else rnorm(20L)); p2 <- pmin(1, 6 * r / sum(r))
        do.call(rbind, lapply(which(runif(20L) < p2), function(j) { p3 <- pmin(1, 12 / 60 * exp(rnorm(60L, sd = 0.4) - 0.08)); i <- which(runif(60L) < p3); if (!length(i)) return(NULL); x <- rnorm(length(i)); eta <- -0.5 + 0.7 * x + a[k] + b[j]
            data.frame(district = k, school = paste(k, j), stratum = st[k], x, y = if (family == "gaussian") eta + rnorm(length(i)) else rbinom(length(i), 1L, plogis(eta)), w1 = 1 / p1[k], w2 = 1 / p2[j], w3 = 1 / p3[i]) })) }))
    D <- svydesign(ids = ~ district + school + 1, strata = ~ stratum, weights = ~ w1 + w2 + w3, data = d); fo <- y ~ x + (1 | district) + (1 | school); quiet <- function(e) suppressMessages(suppressWarnings(e))
    do.call(rbind, lapply(c("unweighted", "effective", "size"), function(k) { f <- quiet(if (k == "unweighted") turboglmm(fo, d, family, REML = FALSE) else svyglmm(fo, D, family, scaling = k)); vp <- exp(f$varpar); e <- fixef(f) - c(-0.5, 0.7)
        data.frame(design = "nested", family, related, sim = i, method = k, term = c("(Intercept)", "x", "sd(district)", "sd(school)"), error = c(e, vp[["sd((Intercept)|district)"]] - 0.6, vp[["sd((Intercept)|school)"]] - 0.7), cover = c(abs(e) < (if (is.null(f$robust)) 1.96 else qt(0.975, f$robust$m - 1)) * sqrt(diag(vcov(f))), NA, NA)) }))
}
run <- function(f) { r <- parallel::mclapply(seq_len(sims), function(i) tryCatch(f(i), error = function(e) conditionMessage(e)), mc.cores = cores); bad <- vapply(r, is.character, TRUE); if (any(bad)) cat(sum(bad), "failed:", unique(unlist(r[bad])), "\n"); do.call(rbind, r[!bad]) }
show <- function(R) { k <- list(factor(R$method, unique(R$method)), factor(R$term, unique(R$term))); cat("bias\n"); print(round(tapply(R$error, k, mean), 3)); cat("coverage\n"); print(round(tapply(R$cover, k, mean), 3)) }
G <- expand.grid(n = c(5, 10, 20, 50), design = c("unrelated", "response", "slope", "size"), stringsAsFactors = FALSE)
out <- lapply(seq_len(nrow(G)), function(g) { R <- run(function(i) one(i, G$design[g], G$n[g])); cat("\n", G$design[g], G$n[g], "\n"); show(R); R })
three <- lapply(1:4, function(k) { fam <- c("gaussian", "binomial")[(k + 1) %/% 2]; rel <- k %% 2 == 0; R <- run(function(i) nested(i, fam, rel)); cat("\nnested", fam, if (rel) "schools related" else "schools unrelated", "\n"); show(R); R })
saveRDS(list(one = do.call(rbind, out), nested = do.call(rbind, three), sims = sims, version = as.character(packageVersion("turboglmm"))), "bench/results/survey.rds")
