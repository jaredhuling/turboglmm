# Hard data sets for models with random effects in the zero-inflation or dispersion
# model: few groups, small variances, few zeros. The Laplace approximations of the likelihood
# can be far too high in such data, so both packages are judged by the exact log likelihood
# at their estimates, computed here by brute-force integration over a fine grid. This includes fits for which glmmTMB
# reports no log likelihood because its Hessian is not positive definite. turboglmm is used with its default settings,
# which include quadrature, and with the Laplace approximation, which glmmTMB uses.
#   Rscript bench/parts.R [data sets] [first seed] [processes]
a <- commandArgs(TRUE); nrep <- if (length(a)) as.integer(a[1]) else 200L; first <- if (length(a) > 1) as.integer(a[2]) else 1L; cores <- if (length(a) > 2) as.integer(a[3]) else 1L
suppressWarnings(suppressMessages({library(turboglmm); library(glmmTMB)})); turboglmm_threads(1)
grid <- seq(-6, 6, length.out = 101)
exact <- function(d, fam, b, zi, disp, s) { # y ~ x + (1 | id) and one of the parts zi, disp ~ z + (1 | id)
    s <- pmin(s, 1e3); id <- as.integer(d$id); lp <- function(b, v) b[1] + if (length(b) > 1) b[2] * v else 0; e <- lp(b, d$x); W <- outer(dnorm(grid, log = TRUE), dnorm(grid, log = TRUE), "+") + 2 * log(grid[2] - grid[1])
    second <- if (length(zi)) lp(zi, d$z) else lp(disp, d$z); L <- array(0, c(max(id), 101, 101))
    if (length(zi)) { v <- outer(second, s[2] * grid, "+"); lq <- plogis(v, log.p = TRUE); l1 <- plogis(-v, log.p = TRUE) } else v <- exp(outer(second, s[2] * grid, "+"))
    for (i in 1:101) {
        m <- e + s[1] * grid[i]
        ll <- if (length(zi)) { f <- if (fam == "poisson") dpois(d$y, exp(m), log = TRUE) else dnbinom(d$y, mu = exp(m), size = exp(disp[1]), log = TRUE); a <- l1 + f; k <- d$y == 0; h <- pmax(a[k, ], lq[k, ]); a[k, ] <- h + log(exp(a[k, ] - h) + exp(lq[k, ] - h)); a }
              else if (fam == "gaussian") matrix(dnorm(d$y, m, sqrt(v), log = TRUE), nrow(d)) else matrix(dnbinom(d$y, mu = exp(m), size = v, log = TRUE), nrow(d))
        L[, i, ] <- rowsum(ll, id)
    }
    sum(apply(L, 1L, function(l) { l <- l + W; m <- max(l); m + log(sum(exp(l - m))) }))
}
one <- function(seed) {
    set.seed(seed); m <- sample(c(6, 15, 50), 1); k <- sample(c(5, 15, 40), 1); n <- m * k; s <- sample(c(0, 0.3, 1), 3, TRUE)
    d <- data.frame(id = factor(rep(1:m, each = k)), x = rnorm(n), z = rnorm(n)); id <- d$id
    mu <- exp(sample(c(-0.5, 1), 1) + 0.4 * d$x + rnorm(m, sd = s[1])[id]); lz <- sample(c(-2.5, -0.5), 1) + 0.5 * d$z + rnorm(m, sd = s[2])[id]; ph <- exp(0.3 + 0.3 * d$z + rnorm(m, sd = s[3])[id])
    kind <- sample(c("poisson zi", "nbinom2 zi", "nbinom2 disp", "gaussian disp"), 1)
    d$y <- if (kind == "gaussian disp") log(mu) + rnorm(n) * sqrt(ph) else { y <- if (kind == "poisson zi") rpois(n, mu) else rnbinom(n, mu = mu, size = ph); if (kind != "nbinom2 disp") y * rbinom(n, 1, plogis(-lz)) else y }
    if (sum(d$y != 0) < 5) return(NULL)
    zi <- if (grepl("zi", kind)) ~ z + (1 | id) else ~ 0; dp <- if (grepl("disp", kind)) ~ z + (1 | id) else ~ 1; f <- y ~ x + (1 | id); fam <- sub(" .*", "", kind)
    run <- function(e) { w <- 0; t <- system.time(m <- tryCatch(withCallingHandlers(e(), warning = function(x) { w <<- w + 1; invokeRestart("muffleWarning") }, message = function(x) invokeRestart("muffleMessage")), error = function(x) NULL))
        list(m = m, r = data.frame(ll = if (is.null(m)) NA else as.numeric(logLik(m)), withheld = !is.null(m) && is.na(logLik(m)), warn = w > 0, error = is.null(m), cpu = sum(t[1:2]))) }
    A <- run(function() turboglmm(f, d, switch(fam, poisson = poisson(), nbinom2 = turboglmm::nbinom2(), gaussian()), ziformula = if (length(all.vars(zi))) zi, dispformula = dp, REML = FALSE))
    C <- run(function() turboglmm(f, d, switch(fam, poisson = poisson(), nbinom2 = turboglmm::nbinom2(), gaussian()), ziformula = if (length(all.vars(zi))) zi, dispformula = dp, REML = FALSE, nAGQ = 1))
    B <- run(function() glmmTMB(f, data = d, family = switch(fam, poisson = poisson(), nbinom2 = glmmTMB::nbinom2(), gaussian()), ziformula = zi, dispformula = dp))
    has <- function(f) length(all.vars(f)) > 0
    ours <- function(A) if (is.null(A$m)) NA else exact(d, fam, fixef(A$m), if (has(zi)) fixef(A$m, "zi"), fixef(A$m, "disp"), exp(A$m$varpar)); xa <- ours(A); xc <- ours(C)
    xb <- if (is.null(B$m)) NA else { p <- B$m$fit$parfull; w <- glmmTMB::fixef(B$m); sc <- if (fam == "gaussian") 2 else 1 # glmmTMB models the log of the standard deviation
        exact(d, fam, w$cond, if (has(zi)) w$zi, sc * w$disp, exp(c(p[names(p) == "theta"], p[names(p) == "thetazi"], p[names(p) == "thetadisp"])) * c(1, if (has(dp)) sc else 1)) }
    r <- rbind(cbind(package = "turboglmm", A$r), cbind(package = "turboglmm, nAGQ = 1", C$r), cbind(package = "glmmTMB", B$r)); cbind(seed = seed, kind = kind, m = m, k = k, r, converged = c(!is.null(A$m) && A$m$fit$converged, !is.null(C$m) && C$m$fit$converged, !is.null(B$m) && isTRUE(B$m$fit$convergence == 0 && B$m$sdr$pdHess)), exact = c(xa, xc, xb), best = suppressWarnings(max(xa, xc, xb, na.rm = TRUE)))
}
res <- do.call(rbind, parallel::mclapply(first + seq_len(nrep) - 1L, one, mc.cores = cores)); res$gap <- res$best - res$exact
print(do.call(rbind, lapply(split(res, list(res$package, res$kind)), function(x) data.frame(fits = nrow(x), errors = sum(x$error), warnings = sum(x$warn), "not converged" = sum(!x$converged), "log likelihood not reported" = sum(x$withheld), "below best by > 0.05" = sum(x$gap > 0.05, na.rm = TRUE), "by > 0.5" = sum(x$gap > 0.5, na.rm = TRUE), "worst gap" = signif(suppressWarnings(max(x$gap, na.rm = TRUE)), 3), "median cpu" = median(x$cpu), "95% cpu" = quantile(x$cpu, 0.95), check.names = FALSE))))
bad <- res[res$package == "turboglmm" & (res$error | !res$converged | is.na(res$ll) | res$gap > 0.5), ]; if (nrow(bad)) print(bad)
