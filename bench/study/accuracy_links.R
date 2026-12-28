# Links and dispersions that are difficult for generalized linear models, each with a random intercept. The designs
# follow the study of convergence in the fastglm package. For these links and families lme4 approximates the likelihood
# with the expected information and turboglmm and glmmTMB with the observed one, so that they do not maximize the same
# function. The fits are therefore compared by the exact log likelihood at their estimates (integration over a grid).
#   Rscript bench/study/accuracy_links.R <data sets per design> <processes> <output file> [first seed] [numbers of the designs]
suppressWarnings(suppressMessages({library(lme4); library(glmmTMB); library(turboglmm)})); turboglmm_threads(1)
a <- commandArgs(TRUE); B <- as.integer(a[1]); np <- as.integer(a[2]); out <- a[3]; first <- if (length(a) > 3) as.integer(a[4]) else 1L; m <- 50; k <- 20; n <- m * k
base <- function(p = 2) { X <- matrix(rnorm(n * p), n, dimnames = list(NULL, paste0("x", seq_len(p)))); data.frame(id = factor(rep(seq_len(m), each = k)), X) }
rhs <- function(p) as.formula(paste("y ~", paste0("x", seq_len(p), collapse = " + "), "+ (1 | id)"))
nb <- function(p, theta, coef_sd, intercept, sd = 0.5, outliers = 0) { d <- base(p); mu <- exp(pmin(intercept + drop(as.matrix(d[-1]) %*% rnorm(p, sd = coef_sd)) + rnorm(m, sd = sd)[d$id], 12)); d$y <- rnbinom(n, mu = mu, size = theta); if (outliers) { i <- sample(n, outliers); d$y[i] <- d$y[i] + rnbinom(outliers, mu = max(mu) * 50, size = theta) }; list(d = d, f = rhs(p)) }
designs <- list(
    "Binomial, log link (risk ratios)" = list("binomial", "log", function() { d <- base(); d$x2 <- rbinom(n, 1, 0.5); d$y <- rbinom(n, 1, pmin(exp(-1.1 + 0.35 * d$x1 + 0.4 * d$x2 + rnorm(m, sd = 0.3)[d$id]), 0.97)); list(d = d, f = rhs(2)) }),
    "Poisson, identity link" = list("poisson", "identity", function() { d <- base(); d$x1 <- runif(n); d$x2 <- runif(n); d$y <- rpois(n, pmax(1.2 + 2 * d$x1 - 1.6 * d$x2 + rnorm(m, sd = 0.4)[d$id], 0.03)); list(d = d, f = rhs(2)) }),
    "Poisson, square-root link" = list("poisson", "sqrt", function() { d <- base(); d$y <- rpois(n, pmax(1.2 + 0.4 * d$x1 - 0.3 * d$x2 + rnorm(m, sd = 0.4)[d$id], 0)^2); list(d = d, f = rhs(2)) }),
    "Negative binomial, theta = 0.05" = list("nbinom2", "log", function() nb(2, 0.05, 0.6, 1)),
    "Negative binomial, almost Poisson" = list("nbinom2", "log", function() nb(2, 5000, 0.5, 1)),
    "Negative binomial, wide range of means" = list("nbinom2", "log", function() nb(8, 1, 1.4, 4)),
    "Negative binomial, outliers" = list("nbinom2", "log", function() nb(3, 1, 0.5, 1, outliers = 5)),
    "Negative binomial, identity link" = list("nbinom2", "identity", function() { d <- base(); d$x1 <- runif(n); d$x2 <- runif(n); d$y <- rnbinom(n, mu = pmax(2 + 2 * d$x1 - 1.6 * d$x2 + rnorm(m, sd = 0.4)[d$id], 0.05), size = 2); list(d = d, f = rhs(2)) }),
    # the limit of the mean is practically never reached, so that all packages specify the same model
    "Binomial, log link, limit not reached" = list("binomial", "log", function() { d <- base(); d$x2 <- rbinom(n, 1, 0.5); d$y <- rbinom(n, 1, pmin(exp(-2.5 + 0.25 * d$x1 + 0.3 * d$x2 + rnorm(m, sd = 0.3)[d$id]), 1)); list(d = d, f = rhs(2)) }),
    "Poisson, identity link, limit not reached" = list("poisson", "identity", function() { d <- base(); d$x1 <- runif(n); d$x2 <- runif(n); d$y <- rpois(n, pmax(4 + 2 * d$x1 - 1.6 * d$x2 + rnorm(m, sd = 0.4)[d$id], 0)); list(d = d, f = rhs(2)) }))
u <- seq(-8, 8, length.out = 801)
# Log likelihood of a random intercept with standard deviation s. Beyond its limit, 0 or a probability of 1, the mean stays at the limit.
# With limit = FALSE such values of the random intercept have likelihood zero for every outcome. The probabilities of the outcomes then do
# not add up to one, but this is what a package does that rejects these values.
exact <- function(d, fam, link, b, s, theta, limit = TRUE) {
    e <- drop(as.matrix(cbind(1, d[names(b)[-1]])) %*% b); E <- outer(e, s * u, "+"); mu <- switch(link, log = exp(E), identity = E, sqrt = E^2); no <- mu < 0 | (fam == "binomial" & mu > 1); mu <- pmax(mu, 0); if (fam == "binomial") mu <- pmin(mu, 1)
    l <- suppressWarnings(switch(fam, binomial = dbinom(d$y, 1, mu, log = TRUE), poisson = dpois(d$y, mu, log = TRUE), nbinom2 = if (theta > 1e7) dpois(d$y, mu, log = TRUE) else dnbinom(d$y, mu = mu, size = theta, log = TRUE))); if (!limit) l[no] <- -Inf; dim(l) <- dim(E)
    g <- rowsum(l, d$id) + rep(dnorm(u, log = TRUE) + log(u[2] - u[1]), each = m); g[is.nan(g)] <- -Inf; h <- apply(g, 1, max); sum(h + log(rowSums(exp(g - h))))
}
# If a fit stops with an error, it is repeated from starting values that are valid for every observation: the link of
# the mean response for the intercept, and zero for the slopes.
fam_of <- function(fam, link, nb) switch(fam, binomial = binomial(link), poisson = poisson(link), nbinom2 = nb(link))
start_of <- function(f, d, link) c(switch(link, log = log, sqrt = sqrt, identity = identity)(mean(d$y)), numeric(length(all.vars(f)) - 2))
fits <- list(
    turboglmm = function(f, d, fam, link, again) turboglmm(f, d, fam_of(fam, link, turboglmm::nbinom2), nAGQ = 1),
    "turboglmm, default" = function(f, d, fam, link, again) turboglmm(f, d, fam_of(fam, link, turboglmm::nbinom2)),
    glmmTMB = function(f, d, fam, link, again) glmmTMB(f, d, fam_of(fam, link, glmmTMB::nbinom2), start = if (again) list(beta = start_of(f, d, link))),
    # without the initial stage, which would replace the starting values of the fixed effects
    "lme4, default" = function(f, d, fam, link, again) if (fam == "nbinom2") glmer.nb(f, d) else
        glmer(f, d, fam_of(fam, link), start = if (again) list(fixef = start_of(f, d, link), theta = 0.3), control = glmerControl(nAGQ0initStep = !again)),
    "lme4, bobyqa" = function(f, d, fam, link, again) { ct <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5), nAGQ0initStep = !again)
        if (fam == "nbinom2") glmer.nb(f, d, control = ct) else glmer(f, d, fam_of(fam, link), control = ct, start = if (again) list(fixef = start_of(f, d, link), theta = 0.3)) })
par <- function(v) if (inherits(v, "glmmTMB")) list(glmmTMB::fixef(v)$cond, sqrt(glmmTMB::VarCorr(v)$cond$id[1, 1]), sigma(v)) else
    if (inherits(v, "merMod")) list(lme4::fixef(v), attr(lme4::VarCorr(v)$id, "stddev")[[1]], if (grepl("^Negative", family(v)$family)) getME(v, "glmer.nb.theta") else 1) else
    list(turboglmm::fixef(v), attr(turboglmm::VarCorr(v)$id, "stddev")[[1]], sigma(v))
truth <- list("Binomial, log link (risk ratios)" = c(-1.1, 0.35, 0.4, 0.3), "Poisson, identity link" = c(1.2, 2, -1.6, 0.4), "Negative binomial, identity link" = c(2, 2, -1.6, 0.4),
    "Binomial, log link, limit not reached" = c(-2.5, 0.25, 0.3, 0.3), "Poisson, identity link, limit not reached" = c(4, 2, -1.6, 0.4))
one <- function(j, i) {
    D <- designs[[j]]; set.seed(first + 104729L * i + 31L * j); o <- D[[3]](); fam <- D[[1]]; link <- D[[2]]
    do.call(rbind, lapply(names(fits), function(p) {
        w <- 0; msg <- ""
        try_it <- function(again) { w <<- 0; tryCatch(withCallingHandlers(fits[[p]](o$f, o$d, fam, link, again), warning = function(x) { w <<- w + 1; invokeRestart("muffleWarning") }, message = function(x) invokeRestart("muffleMessage")), error = function(e) { msg <<- conditionMessage(e); NULL }) }
        absent <- startsWith(p, "lme4") && fam == "nbinom2" && link != "log" # glmer.nb() has only the log link
        v <- if (!absent) try_it(FALSE); first_error <- is.null(v); if (is.null(v) && !absent && !startsWith(p, "turboglmm")) v <- try_it(TRUE)
        q <- if (!is.null(v)) par(v); est <- rep(NA_real_, 4); if (!is.null(v) && !is.null(truth[[names(designs)[j]]])) est <- c(q[[1]], q[[2]]) - truth[[names(designs)[j]]]
        data.frame(design = names(designs)[j], set = i, package = p, absent, first_error, error = is.null(v), warn = w > 0, sd = if (is.null(v)) NA else q[[2]], theta = if (is.null(v)) NA else q[[3]],
                   exact = if (is.null(v)) NA else exact(o$d, fam, link, q[[1]], q[[2]], q[[3]]), reject = if (is.null(v)) NA else exact(o$d, fam, link, q[[1]], q[[2]], q[[3]], FALSE), e0 = est[1], e1 = est[2], e2 = est[3], e.sd = est[4], message = substr(msg, 1, 80)) }))
}
only <- if (length(a) > 4) as.integer(strsplit(a[5], ",")[[1]]) else seq_along(designs); g <- expand.grid(i = seq_len(B), j = only); r <- parallel::mclapply(seq_len(nrow(g)), function(z) one(g$j[z], g$i[z]), mc.cores = np, mc.preschedule = FALSE)
if (any(e <- vapply(r, inherits, TRUE, "try-error"))) print(r[e][[1]])
r <- do.call(rbind, r[!e]); r$gap <- ave(r$exact, r$design, r$set, FUN = function(v) if (all(is.na(v))) NA else max(v, na.rm = TRUE)) - r$exact; saveRDS(r, out)
options(width = 160); r <- r[!r$absent, ]
T <- function(v, f = mean, ...) tapply(v, list(factor(r$design, names(designs)), factor(r$package, names(fits))), f, ...); most <- function(v) if (all(is.na(v))) NA else max(v, na.rm = TRUE)
cat("Data sets per design:", B, "\nErrors at the first attempt\n"); print(T(r$first_error, sum)); cat("\nErrors also from valid starting values\n"); print(T(r$error, sum)); cat("\nWarnings\n"); print(T(r$warn, sum))
for (q in c(0.1, 1)) { cat("\nExact log likelihood more than", q, "below the best\n"); print(T(!is.na(r$gap) & r$gap > q, sum)) }; cat("\nLargest difference\n"); print(signif(T(r$gap, most), 2))
rms <- function(v) if (all(is.na(v))) NA else sqrt(mean(v^2, na.rm = TRUE)); cat("\nRoot mean squared error of the slopes and of the standard deviation\n"); print(round(T(rowMeans(cbind(r$e1^2, r$e2^2))^0.5, rms), 3)); print(round(T(r$e.sd, rms), 3))
cat("\nMean error of the standard deviation\n"); print(round(T(r$e.sd, function(v) mean(v, na.rm = TRUE)), 3)); print(table(r$message[r$error], r$package[r$error]))
