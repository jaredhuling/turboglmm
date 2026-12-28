# Data sets with sufficient information and one clear maximum, in which only the numerical search is difficult.
# Every fit is judged by the Laplace log likelihood at its estimates, computed by one function from the model matrices.
#   Rscript bench/study/accuracy_search.R <data sets per design> <processes> <output file> [first seed]
suppressWarnings(suppressMessages({library(lme4); library(glmmTMB); library(turboglmm); library(Matrix)})); turboglmm_threads(1)
a <- commandArgs(TRUE); B <- as.integer(a[1]); np <- as.integer(a[2]); out <- a[3]; first <- if (length(a) > 3) as.integer(a[4]) else 1L
slopes <- function(m, sd, rho = 0.3) { k <- length(sd); R <- matrix(rho, k, k); diag(R) <- 1; matrix(rnorm(m * k), m) %*% chol(R) %*% diag(sd, k) }
respond <- function(e, fam) if (fam == "binomial") rbinom(length(e), 1, plogis(e)) else rpois(length(e), exp(e))
frame <- function(n, m, p) { d <- data.frame(id = factor(rep_len(seq_len(m), n))); X <- matrix(rnorm(n * p), n, dimnames = list(NULL, paste0("x", seq_len(p)))); cbind(d, X) }
plus <- function(p) paste0("x", seq_len(p), collapse = " + ")
designs <- list(
    "Reference: 3 covariates, random intercept" = function(fam) { d <- frame(2000, 100, 3); d$y <- respond(-0.5 + 0.4 * d$x1 + rnorm(100, sd = 0.8)[d$id], fam); list(d = d, f = y ~ x1 + x2 + x3 + (1 | id)) },
    "25 covariates" = function(fam) { d <- frame(2000, 100, 25); d$y <- respond(-0.5 + drop(as.matrix(d[paste0("x", 1:25)]) %*% rep(c(0.3, 0, -0.2, 0.1, 0), 5)) + rnorm(100, sd = 0.8)[d$id], fam); list(d = d, f = as.formula(paste("y ~", plus(25), "+ (1 | id)"))) },
    "Covariates in original units" = function(fam) { d <- frame(2000, 100, 5); e <- -0.5 + 0.4 * d$x1 - 0.3 * d$x2 + 0.2 * d$x4 + rnorm(100, sd = 0.8)[d$id]; d$x1 <- 52000 + 18000 * d$x1; d$x2 <- 2010 + 6 * d$x2; d$x3 <- 0.004 + 0.001 * d$x3; d$x4 <- 45 + 15 * d$x4; d$x5 <- 250000 + 80000 * d$x5; d$y <- respond(e, fam); list(d = d, f = y ~ x1 + x2 + x3 + x4 + x5 + (1 | id)) },
    "Polynomial in age, not centered" = function(fam) { d <- frame(2000, 100, 1); d$age <- runif(2000, 20, 80); s <- (d$age - 50) / 17; d$y <- respond(-0.5 + 0.5 * s - 0.4 * s^2 + 0.2 * s^3 + rnorm(100, sd = 0.8)[d$id], fam); list(d = d, f = y ~ x1 + age + I(age^2) + I(age^3) + (1 | id)) },
    "4 random slopes" = function(fam) { d <- frame(4000, 100, 4); b <- slopes(100, c(0.8, 0.5, 0.4, 0.5, 0.3)); d$y <- respond(-0.5 + 0.3 * d$x1 + rowSums(b[d$id, ] * cbind(1, as.matrix(d[paste0("x", 1:4)]))), fam); list(d = d, f = y ~ x1 + x2 + x3 + x4 + (1 + x1 + x2 + x3 + x4 | id)) },
    "4 random slopes, 3 without variation" = function(fam) { d <- frame(4000, 100, 4); b <- slopes(100, c(0.8, 0.5)); d$y <- respond(-0.5 + 0.3 * d$x1 + b[d$id, 1] + b[d$id, 2] * d$x1, fam); list(d = d, f = y ~ x1 + x2 + x3 + x4 + (1 + x1 + x2 + x3 + x4 | id)) },
    "Large differences between groups" = function(fam) { d <- frame(4000, 100, 3); d$y <- respond((if (fam == "binomial") 0 else -1) + 0.5 * d$x1 + rnorm(100, sd = if (fam == "binomial") 4 else 2)[d$id], fam); list(d = d, f = y ~ x1 + x2 + x3 + (1 | id)) },
    "Subjects and items, 2 slopes each" = function(fam) { d <- expand.grid(id = factor(1:60), item = factor(1:40)); d$x1 <- rep_len(c(-0.5, 0.5), 2400) * (1 - 2 * (as.integer(d$item) %% 2)); d$x2 <- rnorm(2400); b <- slopes(60, c(0.8, 0.4, 0.3)); g <- slopes(40, c(0.5, 0.3, 0.1)); W <- cbind(1, d$x1, d$x2); d$y <- respond(-0.3 + 0.4 * d$x1 + rowSums(b[d$id, ] * W) + rowSums(g[d$item, ] * W), fam); list(d = d, f = y ~ x1 * x2 + (1 + x1 + x2 | id) + (1 + x1 + x2 | item)) },
    "Large counts, random effect for each row" = function(fam) { if (fam == "binomial") return(NULL); d <- frame(1000, 50, 3); d$row <- factor(1:1000); d$y <- rpois(1000, exp(5 + 0.3 * d$x1 + rnorm(50, sd = 0.7)[d$id] + rnorm(1000, sd = 0.4))); list(d = d, f = y ~ x1 + x2 + x3 + (1 | id) + (1 | row)) })
at <- function(o, fam, m) { # log likelihood at the estimates of m; the model matrices come from lme4::glFormula()
    g <- suppressWarnings(suppressMessages(lme4::glFormula(o$f, o$d, fam, control = glmerControl(check.nobs.vs.nRE = "ignore", check.scaleX = "ignore")))); X <- g$X; y <- o$d$y
    b <- if (inherits(m, "glmmTMB")) glmmTMB::fixef(m)$cond else if (inherits(m, "merMod")) lme4::fixef(m) else turboglmm::fixef(m); v <- if (inherits(m, "glmmTMB")) glmmTMB::VarCorr(m)$cond else if (inherits(m, "merMod")) lme4::VarCorr(m) else m$Sigma
    pick <- function(k) { i <- which(sub("^.*\\| *", "", names(v)) == k | names(v) == k); stopifnot(length(i) == 1L); S <- matrix(as.numeric(v[[i]]), nrow(as.matrix(v[[i]]))); e <- eigen(S, symmetric = TRUE); e$vectors %*% diag(sqrt(pmax(e$values, 0)), nrow(S)) }
    nm <- names(g$reTrms$cnms); Zt <- g$reTrms$Ztlist; Lt <- do.call(rbind, lapply(seq_along(nm), function(i) { L <- pick(nm[i]); kronecker(Diagonal(nrow(Zt[[i]]) / nrow(L)), t(L)) %*% Zt[[i]] }))
    e0 <- drop(X %*% b[colnames(X)]); bin <- fam$family == "binomial"; u <- numeric(nrow(Lt)); ll <- function(e) if (bin) sum(plogis(ifelse(y == 1, 1, -1) * e, log.p = TRUE)) else sum(dpois(y, exp(e), log = TRUE)); h <- function(u) ll(e0 + as.numeric(crossprod(Lt, u))) - sum(u^2) / 2; f <- h(u)
    for (i in 1:300) { e <- e0 + as.numeric(crossprod(Lt, u)); w <- if (bin) plogis(e) * plogis(-e) else exp(e); mu <- if (bin) plogis(e) else exp(e); gr <- as.numeric(Lt %*% (y - mu)) - u; C <- Cholesky(forceSymmetric(tcrossprod(Lt %*% Diagonal(x = sqrt(w)))), Imult = 1, LDL = FALSE); s <- as.numeric(solve(C, gr)); if (sum(gr * s) < 1e-18) break
        t <- 1; while (!is.finite(fn <- h(u + t * s)) || fn < f - 1e-10 * abs(f)) { t <- t / 2; if (t < 1e-10) break }; if (t < 1e-10) break; u <- u + t * s; f <- fn }
    f - as.numeric(determinant(C, sqrt = TRUE)$modulus)
}
ct <- function(...) lme4::glmerControl(..., check.nobs.vs.nRE = "warning")
fits <- list(turboglmm = function(f, d, fam) turboglmm(f, d, fam, nAGQ = 1, control = turboglmm_control(separation = "warn")), glmmTMB = function(f, d, fam) glmmTMB(f, d, fam), "lme4, default" = function(f, d, fam) glmer(f, d, fam, control = ct()),
    "lme4, bobyqa" = function(f, d, fam) glmer(f, d, fam, control = ct(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))), "lme4, nloptwrap" = function(f, d, fam) glmer(f, d, fam, control = ct(optimizer = "nloptwrap")),
    "lme4, bobyqa, autoscale" = function(f, d, fam) glmer(f, d, fam, control = ct(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5), autoscale = TRUE))) # recommended in the warning of lme4 about the scales of covariates
one <- function(design, fam, i) {
    set.seed(first + 7919L * i + 101L * match(design, names(designs)) + (fam == "poisson")); o <- designs[[design]](fam); if (is.null(o)) return(NULL); F <- get(fam)()
    do.call(rbind, lapply(names(fits), function(p) { w <- 0; t <- system.time(m <- tryCatch(withCallingHandlers(fits[[p]](o$f, o$d, F), warning = function(x) { w <<- w + 1; invokeRestart("muffleWarning") }, message = function(x) invokeRestart("muffleMessage")), error = function(e) NULL))
        v <- if (is.null(m)) NA else tryCatch(at(o, F, m), error = function(e) { cat(design, p, conditionMessage(e), "\n"); NA }); data.frame(design = design, family = fam, set = i, package = p, error = is.null(m), warn = w > 0, reported = if (is.null(m)) NA else if (p == "glmmTMB") -m$fit$objective else as.numeric(logLik(m)), ll = v, cpu = sum(t[1:2])) }))
}
g <- expand.grid(i = seq_len(B), fam = c("binomial", "poisson"), design = names(designs), stringsAsFactors = FALSE)
r <- parallel::mclapply(seq_len(nrow(g)), function(k) one(g$design[k], g$fam[k], g$i[k]), mc.cores = np, mc.preschedule = FALSE); if (any(e <- vapply(r, inherits, TRUE, "try-error"))) print(r[e][[1]])
r <- do.call(rbind, r[!e]); r$gap <- ave(r$ll, r$design, r$family, r$set, FUN = function(v) max(v, na.rm = TRUE)) - r$ll; saveRDS(r, out)
for (q in c(1e-3, 0.1)) { cat("\nPercent of fits more than", q, "below the best\n"); print(round(100 * tapply(r$error | is.na(r$gap) | r$gap > q, list(factor(r$design, names(designs)), factor(r$package, names(fits))), mean))) }
cat("\nPercent with an error\n"); print(round(100 * tapply(r$error, list(factor(r$design, names(designs)), factor(r$package, names(fits))), mean))); cat("\nPercent with a warning\n"); print(round(100 * tapply(r$warn, list(factor(r$design, names(designs)), factor(r$package, names(fits))), mean))); cat("\nWorst gap\n"); print(signif(tapply(r$gap, list(factor(r$design, names(designs)), factor(r$package, names(fits))), max, na.rm = TRUE), 2)); cat("\nreported minus recomputed: ", quantile(r$reported - r$ll, c(0, .01, .99, 1), na.rm = TRUE), "\n")
