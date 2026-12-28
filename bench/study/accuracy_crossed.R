# Crossed random intercepts and binary responses: the Laplace approximation in three packages, check_laplace(), correct_laplace(),
# TMB::checkConsistency(), and the maximum of the exact likelihood (computed by crossed.cpp). Run from bench/:
#   Rscript study/accuracy_crossed.R <data sets per number of rows> <processes>
suppressWarnings(suppressMessages({ library(turboglmm); library(lme4); library(glmmTMB) })); turboglmm_threads(1); Rcpp::sourceCpp("study/crossed.cpp")
gh <- function(n) { i <- seq_len(n - 1); J <- matrix(0, n, n); J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- sqrt(i); e <- eigen(J, TRUE); list(z = e$values, lw = log(e$vectors[1, ]^2)) } # probabilists' Hermite
simulate_crossed <- function(n, i) { set.seed(9e6 + 1e3 * n + i); d <- data.frame(a = factor(sample(50, n, TRUE)), b = factor(sample(30, n, TRUE)), x = rnorm(n)); d$y <- rbinom(n, 1, plogis(0.5 * d$x + rnorm(50)[d$a] + rnorm(30)[d$b])); d }
# maximum of the exact likelihood; f a Laplace fit used for the proposal and the start
exact_ml <- function(d, f, draws = 2000, nodes = 40, seed = 1, center = c(fixef(f), f$varpar)) { # center: parameters at which the draws are placed
    o <- order(d$a); d <- d[o, ]; a <- as.integer(droplevels(d$a)); b <- droplevels(d$b); ib <- as.integer(b) - 1L; nb <- nlevels(b); st <- c(0L, cumsum(tabulate(a))); q <- gh(nodes); X <- cbind(1, d$x)
    lap <- c(fixef(f), f$varpar); be <- center[1:2]; s <- pmax(exp(unname(center[3:4])), 0.3); Za <- model.matrix(~ 0 + factor(a)); Zb <- model.matrix(~ 0 + b); Z <- cbind(Za * s[1], Zb * s[2]); u <- numeric(ncol(Z))
    # mode and covariance of the random effects given the parameters, for the proposal
    for (it in 1:50) { p <- plogis(drop(X %*% be + Z %*% u)); H <- crossprod(Z, Z * (p * (1 - p))) + diag(ncol(Z)); g <- crossprod(Z, d$y - p) - u; du <- solve(H, g); u <- u + drop(du); if (max(abs(du)) < 1e-8) break }
    k <- ncol(Za) + seq_len(nb); V <- solve(H)[k, k] * s[2]^2 * 1.3; m <- u[k] * s[2]; R <- chol(V); nu <- 10
    set.seed(seed); E <- matrix(rnorm(nb * draws / 2), nb); E <- cbind(E, -E); w <- rep(rchisq(draws / 2, nu) / nu, 2); E <- sweep(E, 2, sqrt(w), "/"); B <- m + crossprod(R, E)
    lq <- lgamma((nu + nb) / 2) - lgamma(nu / 2) - nb / 2 * log(nu * pi) - sum(log(diag(R))) - (nu + nb) / 2 * log1p(colSums(E^2) / nu)
    tm <- function(v) crossed_terms(st, ib, d$y, drop(X %*% v[1:2]), exp(v[3]), exp(v[4]), B, lq, q$z, q$lw); ll <- function(v) { t <- tm(v); M <- max(t); M + log(mean(exp(t - M))) }
    r <- nlminb(c(be, log(s)), function(v) -ll(v), lower = c(-Inf, -Inf, log(0.01), log(0.01)), upper = c(Inf, Inf, log(20), log(20))); t <- tm(r$par); w <- exp(t - max(t)); la <- tm(lap); wl <- exp(la - max(la))
    list(par = r$par, ll = -r$objective, ess = sum(w)^2 / sum(w^2), mcse = sd(w) / mean(w) / sqrt(draws), at_laplace = max(la) + log(mean(wl)), conv = r$convergence, f = ll)
}

# If the effective number of draws is small, the draws are placed at the estimates just found and their number is increased.
exact_precise <- function(d, f) { x <- exact_ml(d, f, draws = 4000); for (k in c(2e4, 1e5, 4e5)) { if (x$ess >= 300) break; x <- exact_ml(d, f, draws = k, seed = k, center = x$par) }; x }
one <- function(n, i) {
    d <- simulate_crossed(n, i); quiet <- function(e) suppressMessages(suppressWarnings(e)); F <- y ~ x + (1 | a) + (1 | b); ctl <- turboglmm_control(separation = "warn")
    notes <- function(e) { k <- character(); v <- withCallingHandlers(e, warning = function(w) { k <<- c(k, conditionMessage(w)); invokeRestart("muffleWarning") }, message = function(m) { k <<- c(k, conditionMessage(m)); invokeRestart("muffleMessage") }); list(v = v, k = paste(k, collapse = " | ")) }
    f <- quiet(turboglmm(F, d, binomial, control = ctl)); t0 <- proc.time()[[3]]; k <- quiet(check_laplace(f)); t1 <- proc.time()[[3]]; g <- quiet(correct_laplace(f)); t2 <- proc.time()[[3]]
    m <- notes(glmer(F, d, binomial)); h <- notes(glmmTMB(F, d, binomial)); t3 <- proc.time()[[3]]; set.seed(i); cc <- tryCatch(quiet(summary(TMB::checkConsistency(h$v$obj, par = h$v$fit$par, n = 100))), error = function(e) NULL); t4 <- proc.time()[[3]]
    s <- quiet(check_fit(f)); x <- exact_precise(d, f); P <- c("intercept", "x", "sd.a", "sd.b")
    data.frame(n = n, set = i, par = P, se = c(sqrt(diag(vcov(f))), sqrt(diag(f$vcov_varpar))), laplace = c(fixef(f), f$varpar), check = k$corrected, corrected = c(fixef(g), g$varpar), applied = isTRUE(g$corrected), exact = x$par,
        lme4 = c(lme4::fixef(m$v), log(m$v@theta)), glmmTMB = c(glmmTMB::fixef(h$v)$cond, h$v$fit$par[3:4]), consistency = if (is.null(cc)) NA else cc$marginal$bias, status = c(s$status[s$check == "Laplace approximation"], "none")[1],
        note.lme4 = m$k, note.glmmTMB = h$k, singular = any(f$singular), ll = f$loglik, ll.check = attr(k, "loglik"), ll.exact = x$at_laplace, ess = x$ess, conv = x$conv, t.check = t1 - t0, t.correct = t2 - t1, t.consistency = t4 - t3, row.names = NULL)
}
a <- commandArgs(TRUE); D <- expand.grid(i = seq_len(as.integer(a[1])), n = c(200, 400, 800, 1600))
r <- parallel::mclapply(seq_len(nrow(D)), function(j) tryCatch(one(D$n[j], D$i[j]), error = function(e) { cat("n", D$n[j], "set", D$i[j], conditionMessage(e), "\n"); NULL }), mc.cores = as.integer(a[2]), mc.preschedule = FALSE)
saveRDS(do.call(rbind, r), if (length(a) > 2) a[3] else "results/accuracy_crossed.rds")
