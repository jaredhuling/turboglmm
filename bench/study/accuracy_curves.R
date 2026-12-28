# Models with one curve for each group, as in y ~ s(x, id, bs = "fs"), whose restricted likelihood can have two maxima.
#   Rscript study/accuracy_curves.R <data sets per design> <processes> <output file> [first seed]
# turboglmm is compared with gam() of mgcv, and with itself without the additional starting values for these models. The reference is the
# highest value that any of them or gam() from ten random starting values attained.
suppressWarnings(suppressMessages({library(turboglmm); library(mgcv)})); turboglmm_threads(1)
a <- commandArgs(TRUE); B <- as.integer(a[1]); cores <- as.integer(a[2]); out <- a[3]; first <- if (length(a) > 3) as.integer(a[4]) else 35000000L
usual <- getFromNamespace("curve_starts", "turboglmm")
with_starts <- function(on, f, d, family) { assignInNamespace("curve_starts", if (on) usual else function(M, theta) NULL, "turboglmm"); turboglmm(f, d, family, REML = TRUE) }
quiet <- function(e, keep = NULL) withCallingHandlers(e, warning = function(w) { if (!is.null(keep) && !grepl("repeated 1-d smooths", conditionMessage(w))) assign("warned", TRUE, keep); invokeRestart("muffleWarning") })
compare <- function(f, d, family = gaussian(), truth = NULL, unit = NULL) {
    e <- new.env(); one <- function(ll, fit, warn, package) list(ll = ll, fit = fit, warn = warn, package = package)
    own <- function(on, package) { e$warned <- FALSE; m <- quiet(with_starts(on, f, d, family), e); one(m$loglik, as.numeric(predict(m, type = "link")), e$warned, package) }
    gam_fit <- function(package, ...) { e$warned <- FALSE; g <- quiet(gam(f, data = d, family = family, method = "REML", ...), e); c(one(-as.numeric(g$gcv.ubre), as.numeric(g$linear.predictors), e$warned || !identical(g$outer.info$conv, "full convergence"), package), list(g = g)) }
    r <- list(own(TRUE, "turboglmm"), own(FALSE, "turboglmm, one start"), gam_fit("mgcv")); g <- r[[3]]$g
    others <- lapply(1:10, function(s) { set.seed(s); tryCatch(gam_fit("random", in.out = list(sp = exp(rnorm(length(g$sp), -2, 2.5)), scale = g$sig2)), error = function(e) NULL) })
    all <- c(r, Filter(Negate(is.null), others)); ll <- vapply(all, `[[`, 0, "ll"); best <- all[[which.max(ll)]]; if (is.null(unit)) unit <- sqrt(g$sig2)
    do.call(rbind, lapply(r, function(z) data.frame(package = z$package, gap = max(ll) - z$ll, warn = z$warn, change = max(abs(z$fit - best$fit)) / unit, error = if (is.null(truth)) NA else sqrt(mean((z$fit - truth)^2)), best.error = if (is.null(truth)) NA else sqrt(mean((best$fit - truth)^2)))))
}
# Simulated data: a common curve, a random intercept, and a random deviation in shape
curves <- function(seed, G, n, sd) {
    set.seed(seed); d <- data.frame(id = factor(rep(seq_len(G), each = n)), x = runif(G * n)); a <- rnorm(G); b <- rnorm(G)
    d$mu <- sin(2 * pi * d$x) + 0.5 * a[d$id] * cos(2 * pi * d$x) + 0.5 * b[d$id]; d$y <- d$mu + rnorm(G * n, sd = sd); d$count <- rpois(G * n, exp(d$mu)); d
}
designs <- data.frame(basis = c("cr", "tp", "ps", "cr", "cr", "cr", "cr"), G = c(12, 12, 12, 8, 30, 12, 12), n = c(40, 40, 40, 12, 20, 40, 40), sd = c(0.4, 0.4, 0.4, 1, 0.4, NA, 0.4), response = c("y", "y", "y", "y", "y", "count", "y"), common = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE))
model <- function(response, common, x, id, basis, k, extra = "") as.formula(sprintf('%s ~ %s%ss(%s, %s, bs = "fs", k = %d, xt = "%s")', response, extra, if (common) sprintf("s(%s, k = %d) + ", x, k) else "", x, id, k, basis))
simulated <- do.call(rbind, lapply(seq_len(nrow(designs)), function(j) { z <- designs[j, ]; f <- model(z$response, z$common, "x", "id", z$basis, if (z$basis == "ps") 6L else 5L)
    do.call(rbind, parallel::mclapply(seq_len(B), function(i) { seed <- first + 10000L * j + i; d <- curves(seed, z$G, z$n, if (is.na(z$sd)) 0.4 else z$sd)
        cbind(design = j, seed = seed, compare(f, d, if (z$response == "count") poisson() else gaussian(), d$mu)) }, mc.cores = cores)) }))
# Data sets of R with repeated measurements
data(sleepstudy, package = "lme4"); plain <- function(d) { d <- as.data.frame(d); for (v in names(d)) if (is.factor(d[[v]])) d[[v]] <- factor(d[[v]], ordered = FALSE); d }
sets <- list(sleepstudy = list(sleepstudy, "Reaction", "Days", "Subject"), ChickWeight = list(ChickWeight, "log(weight)", "Time", "Chick", "Diet + "), Orange = list(Orange, "circumference", "age", "Tree"), Loblolly = list(Loblolly, "height", "age", "Seed"),
    Theoph = list(Theoph, "conc", "Time", "Subject"), CO2 = list(CO2, "uptake", "conc", "Plant"), Oxboys = list(nlme::Oxboys, "height", "age", "Subject"), Indometh = list(Indometh, "log(conc)", "time", "Subject"))
grid <- expand.grid(basis = c("tp", "cr", "ps"), common = c(FALSE, TRUE), data = names(sets), stringsAsFactors = FALSE)
real <- do.call(rbind, parallel::mclapply(seq_len(nrow(grid)), function(i) { s <- sets[[grid$data[i]]]; d <- plain(s[[1]]); k <- if (grid$basis[i] == "ps") 6L else 5L
    r <- tryCatch(compare(model(s[[2]], grid$common[i], s[[3]], s[[4]], grid$basis[i], if (grid$data[i] == "Orange" && grid$common[i]) 5L else k, if (length(s) > 4) s[[5]] else ""), d), error = function(e) { message(grid$data[i], ": ", conditionMessage(e)); NULL })
    if (!is.null(r)) cbind(grid[i, ], rows = nrow(d), groups = nlevels(d[[s[[4]]]]), r) }, mc.cores = cores))
# Example: the highest restricted log likelihood for given values of the standard deviation of one unpenalized function, relative to the
# residual standard deviation. The other parameters are estimated, starting from their values at the neighboring points in both directions.
d <- plain(Loblolly); f <- model("height", FALSE, "age", "Seed", "cr", 5L); sds <- exp(seq(log(0.3), log(3000), length.out = 81))
at <- function(s, start) tryCatch(quiet(gam(f, data = d, method = "REML", sp = c(-1, 1 / s^2, -1), in.out = list(sp = start$sp, scale = start$scale))), error = function(e) NULL)
sweep_from <- function(order, start) { ll <- numeric(length(sds)); for (i in order) { g <- at(sds[i], start); ll[i] <- if (is.null(g)) NA else -as.numeric(g$gcv.ubre); if (!is.null(g)) start <- list(sp = as.numeric(g$sp)[c(1, length(g$sp))], scale = g$sig2) }; ll }
begin <- expand.grid(a = c(1e-3, 1), b = c(1e-5, 1e-2, 1)); n <- length(sds)
sweeps <- parallel::mclapply(seq_len(nrow(begin)), function(k) { start <- list(sp = c(begin$a[k], begin$b[k]), scale = 0.5); cbind(sweep_from(seq_len(n), start), sweep_from(rev(seq_len(n)), start)) }, mc.cores = cores)
profile <- data.frame(sd = sds, ll = apply(do.call(cbind, sweeps), 1, max, na.rm = TRUE))
saveRDS(list(designs = designs, simulated = simulated, real = real, profile = profile), out)
