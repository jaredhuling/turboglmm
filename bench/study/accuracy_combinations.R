# Random combinations of family, link, random-effect structure, and size. Two checks do not require a reference:
# the maximized log likelihood must not change if the rows are reordered, or if the covariates are rescaled and
# shifted. In addition, the fit is compared with glmmTMB, which maximizes the same function (nAGQ = 1).
#   Rscript bench/study/accuracy_combinations.R <data sets> <first seed> <processes> <output file>
suppressWarnings(suppressMessages({library(glmmTMB); library(turboglmm)})); turboglmm_threads(1)
a <- commandArgs(TRUE); B <- as.integer(a[1]); first <- as.integer(a[2]); np <- as.integer(a[3]); out <- a[4]
families <- list(c("gaussian", "identity"), c("gaussian", "log"), c("binomial", "logit"), c("binomial", "probit"), c("binomial", "cloglog"), c("binomial", "log"), c("poisson", "log"), c("poisson", "sqrt"), c("poisson", "identity"),
    c("nbinom2", "log"), c("nbinom2", "sqrt"), c("nbinom2", "identity"), c("nbinom1", "log"), c("Gamma", "log"), c("Gamma", "inverse"), c("Gamma", "identity"), c("inverse.gaussian", "log"), c("beta", "logit"), c("betabinomial", "logit"), c("t", "identity"),
    c("tweedie", "log"), c("truncated_poisson", "log"), c("truncated_nbinom2", "log"), c("lognormal", "log"))
structures <- c("(1 | a)", "(1 + x | a)", "(1 | a) + (1 | b)", "(1 + x | a) + (1 | b)", "(1 | a / b)", "(0 + g | a)", "(1 + x + z | a)")
our_family <- function(f) switch(f[1], gaussian = gaussian(f[2]), binomial = binomial(f[2]), poisson = poisson(f[2]), Gamma = Gamma(f[2]), inverse.gaussian = inverse.gaussian(f[2]), beta = beta_family(f[2]), t = turboglmm::t_family(f[2]), getExportedValue("turboglmm", f[1])(f[2]))
tmb_family <- function(f) switch(f[1], gaussian = gaussian(f[2]), binomial = binomial(f[2]), poisson = poisson(f[2]), Gamma = Gamma(f[2]), beta = glmmTMB::beta_family(f[2]), t = glmmTMB::t_family(f[2]), inverse.gaussian = NULL, lognormal = NULL, getExportedValue("glmmTMB", f[1])(f[2]))
make <- function(seed) {
    set.seed(seed); f <- families[[sample(length(families), 1)]]; s <- sample(structures, 1); m <- sample(c(8, 20, 60), 1); k <- sample(c(4, 10, 30), 1); n <- m * k
    d <- data.frame(a = factor(rep(seq_len(m), each = k)), b = factor(sample(sample(c(4, 12), 1), n, TRUE)), x = rnorm(n), z = rbinom(n, 1, 0.4), g = factor(rep_len(c("u", "v"), n)))
    sds <- sample(c(0, 0.15, 0.5, 1), 4, TRUE); scale <- if (f[2] %in% c("logit", "probit", "cloglog", "log", "identity")) 1 else 0.3; ra <- matrix(rnorm(3 * m), m) %*% diag(sds[1:3])
    e <- sample(c(-1, 0, 1), 1) + 0.4 * d$x - 0.3 * d$z + ra[d$a, 1] + (if (grepl("x", s)) ra[d$a, 2] * d$x else 0) + (if (grepl("z", s)) ra[d$a, 3] * d$z else 0) + (if (grepl("b", s)) rnorm(nlevels(d$b), sd = sds[4])[d$b] else 0) + (if (grepl("g", s)) ra[d$a, 2] * (d$g == "v") else 0)
    ph <- sample(c(0.05, 0.5, 2), 1)
    mu <- switch(f[2], identity = if (f[1] %in% c("gaussian", "t")) e else pmax(3 + 0.7 * e, 0.02), sqrt = (1.5 + 0.4 * e)^2, inverse = 1 / pmax(2 + 0.4 * e, 0.1), log = if (f[1] == "binomial") pmin(exp(-1.5 + 0.4 * e), 1) else exp(pmin(e, 6)), logit = plogis(e), probit = pnorm(e), cloglog = 1 - exp(-exp(e)))
    d$size <- if (f[1] == "betabinomial" || (f[1] == "binomial" && runif(1) < 0.3)) sample(2:12, n, TRUE) else 1L
    pos <- function(r) { y <- r(); for (i in 1:200) { j <- y == 0; if (!any(j)) break; y[j] <- r()[j] }; pmax(y, 1) }
    d$y <- switch(f[1], gaussian = rnorm(n, mu, sqrt(ph)), t = mu + sqrt(ph) * rt(n, 4), binomial = rbinom(n, d$size, mu), poisson = rpois(n, mu), nbinom2 = rnbinom(n, mu = mu, size = 1 / ph), nbinom1 = rnbinom(n, mu = mu, size = mu / ph), Gamma = pmax(rgamma(n, 1 / ph, scale = mu * ph), 1e-8),
        inverse.gaussian = { v <- rnorm(n)^2; l <- 1 / ph; q <- mu + mu^2 * v / (2 * l) - mu / (2 * l) * sqrt(4 * mu * l * v + mu^2 * v^2); pmax(ifelse(runif(n) <= mu / (mu + q), q, mu^2 / q), 1e-8) }, beta = pmin(pmax(rbeta(n, mu * 2 / ph, (1 - mu) * 2 / ph), 1e-6), 1 - 1e-6),
        betabinomial = { s0 <- 2 / ph; rbinom(n, d$size, rbeta(n, pmax(mu * s0, 1e-8), pmax((1 - mu) * s0, 1e-8))) }, tweedie = { N <- rpois(n, mu^0.5 / (0.5 * ph)); ifelse(N > 0, rgamma(n, pmax(N, 1), scale = 0.5 * ph * sqrt(mu)), 0) },
        truncated_poisson = pos(function() rpois(n, mu)), truncated_nbinom2 = pos(function() rnbinom(n, mu = mu, size = 1 / ph)), lognormal = exp(log(mu) - ph / 2 + sqrt(ph) * rnorm(n)))
    y <- if (any(d$size > 1)) "cbind(y, size - y)" else "y"; list(d = d, f = as.formula(paste(y, "~ x + z +", s)), family = f, structure = s, m = m, k = k)
}
run <- function(e) { w <- character(); t <- system.time(v <- tryCatch(withCallingHandlers(e(), warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") }, message = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleMessage") }), error = function(x) { w <<- paste("ERROR", conditionMessage(x)); NULL })); list(v = v, w = substr(paste(unique(w), collapse = " | "), 1, 160), cpu = sum(t[1:2])) }
one <- function(seed) {
    o <- make(seed); d <- o$d; ml <- function(d) run(function() turboglmm(o$f, d, our_family(o$family), nAGQ = 1, REML = FALSE, control = turboglmm_control(separation = "warn")))
    A <- ml(d); set.seed(1); P <- ml(d[sample(nrow(d)), ]); r <- d; r$x <- 25 * r$x + 40; R <- ml(r); tf <- tryCatch(tmb_family(o$family), error = function(e) NULL); G <- if (!is.null(tf)) run(function() glmmTMB(o$f, d, tf))
    ll <- function(q) if (is.null(q$v)) NA else as.numeric(logLik(q$v)); g <- if (is.null(G$v)) NA else -G$v$fit$objective
    data.frame(seed, family = o$family[1], link = o$family[2], structure = o$structure, groups = o$m, per = o$k, ll = ll(A), permuted = ll(P) - ll(A), rescaled = ll(R) - ll(A), tmb = g - ll(A), converged = !is.null(A$v) && A$v$fit$converged, other.converged = !is.null(P$v) && !is.null(R$v) && P$v$fit$converged && R$v$fit$converged, cpu = A$cpu, cpu.tmb = if (is.null(G)) NA else G$cpu, evals = if (is.null(A$v)) NA else sum(unlist(A$v$fit$iterations)), note = A$w, note.tmb = if (is.null(G)) "" else G$w)
}
r <- parallel::mclapply(first + seq_len(B) - 1L, function(s) tryCatch(one(s), error = function(e) paste(s, conditionMessage(e))), mc.cores = np, mc.preschedule = FALSE); bad <- !vapply(r, is.data.frame, TRUE); if (any(bad)) print(head(r[bad], 5)); r <- do.call(rbind, r[!bad]); saveRDS(r, out)
options(width = 200); r$problem <- is.na(r$ll) | !r$converged | abs(r$permuted) > 1e-3 | abs(r$rescaled) > 1e-3 | (!is.na(r$tmb) & r$tmb > 1e-3); r$problem[is.na(r$problem)] <- TRUE
cat("data sets", nrow(r), " errors", sum(is.na(r$ll)), " not converged", sum(!r$converged), " changed by the order of rows", sum(abs(r$permuted) > 1e-3, na.rm = TRUE), " by the scale of x", sum(abs(r$rescaled) > 1e-3, na.rm = TRUE), " glmmTMB higher", sum(r$tmb > 1e-3, na.rm = TRUE), " glmmTMB lower", sum(r$tmb < -1e-3, na.rm = TRUE), " glmmTMB missing", sum(is.na(r$tmb)), "\n")
print(table(paste(r$family, r$link), ifelse(r$problem, "problem", "fine"))); print(r[r$problem, c("seed", "family", "link", "structure", "groups", "per", "ll", "permuted", "rescaled", "tmb", "converged", "note")], row.names = FALSE); cat("CPU seconds\n"); print(quantile(r$cpu, c(0.5, 0.9, 0.99, 1))); print(quantile(r$cpu.tmb, c(0.5, 0.9, 0.99, 1), na.rm = TRUE)); print(r[order(-r$cpu)[1:10], c("seed", "family", "link", "structure", "groups", "per", "cpu", "cpu.tmb")], row.names = FALSE)
