skip_if_not_installed("survey")
# Whole-number weights are equivalent to repeated data. Every copy of a unit, with all units that it contains, gets its own label.
repeat_units <- function(d, ids, w) {
    rec <- function(z, l) {
        if (l > length(ids)) return(z)
        do.call(rbind, lapply(split(z, z[[ids[l]]], drop = TRUE), function(q) { r <- rec(q, l + 1L); do.call(rbind, lapply(seq_len(q[[w[l]]][1L]), function(k) { for (i in ids[l:length(ids)]) r[[i]] <- paste(r[[i]], l, k); r })) }))
    }
    rec(d, 1L)
}
set.seed(8); K <- 20; J <- 3; n <- 7; N <- K * J * n
sd0 <- data.frame(dist = rep(1:K, each = J * n), school = rep(1:(K * J), each = n), student = 1:N, x = rnorm(N), region = rep(1:4, each = N / 4)); sd0$origin <- sd0$dist
sd0$w1 <- rep(sample(1:3, K, TRUE), each = J * n); sd0$w2 <- rep(sample(1:2, K * J, TRUE), each = n); sd0$w3 <- sample(1:2, N, TRUE)
eta <- 0.3 + 0.5 * sd0$x + rnorm(K, 0, 0.6)[sd0$dist] + rnorm(K * J, 0, 0.7)[sd0$school] + 0.5 * rnorm(K * J)[sd0$school] * sd0$x
sd0$g <- eta + rnorm(N, 0, 0.8); sd0$b <- rbinom(N, 1, plogis(eta)); sd0$p <- rpois(N, exp(eta)); sd0$gam <- rgamma(N, 3, 3 / exp(eta))
D3 <- survey::svydesign(ids = ~ dist + school + student, weights = ~ w1 + w2 + w3, data = sd0); long <- repeat_units(sd0, c("dist", "school", "student"), c("w1", "w2", "w3"))
quiet <- function(e) suppressMessages(suppressWarnings(e))
same_fit <- function(a, b, tolerance = 2e-4) {
    expect_equal(fixef(a), fixef(b), tolerance = tolerance); expect_equal(lapply(a$Sigma, as.numeric)[names(b$Sigma)], lapply(b$Sigma, as.numeric), tolerance = 20 * tolerance)
    expect_equal(sigma(a), sigma(b), tolerance = tolerance); expect_equal(vcov(a), vcov(cluster_robust(b, long$origin)), tolerance = 0.01)
}

test_that("weights at nested levels are equivalent to repeated units", {
    for (r in list(list(g ~ x + (1 | dist) + (1 + x | school), gaussian()), list(b ~ x + (1 | dist) + (1 | school), binomial()), list(p ~ x + (1 + x | dist) + (1 | school), poisson()), list(gam ~ x + (1 | dist) + (1 | school), Gamma("log")))) {
        a <- quiet(svyglmm(r[[1L]], D3, r[[2L]], scaling = "none")); b <- quiet(turboglmm(r[[1L]], long, r[[2L]], REML = FALSE, nAGQ = 1)); same_fit(a, b)
        i <- match(paste(rownames(ranef(a)$school), "2 1 1 1"), rownames(ranef(b)$school))
        expect_equal(unname(as.matrix(ranef(a)$school)), unname(as.matrix(ranef(b)$school)[i, , drop = FALSE]), tolerance = 1e-3); expect_equal(unname(a$condvar$school), unname(b$condvar$school[, , i, drop = FALSE]), tolerance = 1e-3)
    }
})
test_that("weights with one grouping factor are equivalent to repeated units, with quadrature", {
    d2 <- sd0; D2 <- survey::svydesign(ids = ~ school + student, weights = ~ w2 + w3, data = d2); l2 <- repeat_units(d2, c("school", "student"), c("w2", "w3")); l2$origin <- as.integer(sub(" .*", "", l2$school))
    for (f in list(list(b ~ x + (1 | school), binomial(), 7), list(b ~ x + (1 + x | school), binomial(), 5), list(g ~ x + (1 + x | school), gaussian(), 1), list(p ~ x + (1 | school), nbinom2(), 5))) {
        a <- quiet(svyglmm(f[[1L]], D2, f[[2L]], scaling = "none", nAGQ = f[[3L]])); b <- quiet(turboglmm(f[[1L]], l2, f[[2L]], REML = FALSE, nAGQ = f[[3L]]))
        expect_equal(fixef(a), fixef(b), tolerance = 1e-3); expect_equal(as.numeric(a$Sigma$school), as.numeric(b$Sigma$school), tolerance = 5e-3); expect_equal(vcov(a), vcov(cluster_robust(b, l2$origin)), tolerance = 0.01)
    }
})
test_that("the innermost of three factors and a sparse system are handled", {
    a <- quiet(svyglmm(g ~ x + (1 | region:dist) + (1 | dist:school) + (1 | region), survey::svydesign(ids = ~ region + dist + school + student, weights = ~ w0 + w1 + w2 + w3, data = transform(sd0, w0 = 1, w1 = 1)), scaling = "none"))
    l <- repeat_units(transform(sd0, w1 = 1), c("dist", "school", "student"), c("w1", "w2", "w3")); b <- quiet(turboglmm(g ~ x + (1 | region:dist) + (1 | dist:school) + (1 | region), l, REML = FALSE))
    expect_equal(fixef(a), fixef(b), tolerance = 1e-4); expect_equal(unlist(lapply(a$Sigma, as.numeric)), unlist(lapply(b$Sigma, as.numeric)), tolerance = 5e-3)
    set.seed(2); m <- 450; d <- data.frame(a = rep(1:m, each = 6), b = rep(1:(2 * m), each = 3), id = seq_len(6 * m)); d$x <- rnorm(6 * m); d$y <- rpois(6 * m, exp(0.2 + 0.3 * d$x + rnorm(m, 0, 0.4)[d$a] + rnorm(2 * m, 0, 0.5)[d$b]))
    d$w1 <- rep(sample(1:2, m, TRUE), each = 6); d$w2 <- rep(sample(1:2, 2 * m, TRUE), each = 3); d$w3 <- 1; l <- repeat_units(d, c("a", "b", "id"), c("w1", "w2", "w3"))
    a <- quiet(svyglmm(y ~ x + (1 | a) + (1 | b), survey::svydesign(ids = ~ a + b + id, weights = ~ w1 + w2 + w3, data = d), poisson, scaling = "none")); b <- turboglmm(y ~ x + (1 | a) + (1 | b), l, poisson, nAGQ = 1)
    expect_true(a$fit$sparse); expect_equal(fixef(a), fixef(b), tolerance = 1e-5); expect_equal(a$varpar, b$varpar, tolerance = 1e-3)
})
test_that("equal weights give the unweighted estimates and cluster-robust standard errors", {
    D <- survey::svydesign(ids = ~ school + 1, weights = ~ w1 + w2, data = transform(sd0, w1 = 4, w2 = 9)); a <- quiet(svyglmm(b ~ x + (1 | school), D, binomial, nAGQ = 5)); b <- turboglmm(b ~ x + (1 | school), sd0, binomial, nAGQ = 5)
    expect_equal(fixef(a), fixef(b), tolerance = 1e-5); expect_equal(vcov(a), vcov(cluster_robust(b)), tolerance = 1e-3)
    s <- quiet(svyglmm(b ~ x + (1 | school), survey::svydesign(ids = ~ dist, strata = ~ region, weights = ~ w1, data = transform(sd0, w1 = 4)), binomial, nAGQ = 5)) # strata, and sampling units that contain several groups
    e <- turboglmm:::engine_of(b); gh <- turboglmm:::gauss_hermite(5); it <- b$internal; u <- turboglmm:::engine_scores_cpp(e$ptr, c(it$beta, it$theta), gh$node, log(gh$weight), sd0$dist[e$model$perm] - 1L, K)
    B <- Reduce(`+`, lapply(split(1:K, rep(1:4, each = 5)), function(i) 5 / 4 * crossprod(scale(u[i, ], scale = FALSE)))); V <- it$map %*% it$V %*% B %*% it$V %*% t(it$map)
    expect_equal(unname(vcov(s)), V[1:2, 1:2], tolerance = 1e-3); expect_equal(s$robust$m - 1, 16); expect_equal(summary(s)$coefficients$cond[, "df"], c("(Intercept)" = 16, x = 16))
})
test_that("the scales of the weights satisfy their definitions", {
    D <- survey::svydesign(ids = ~ school + 1, weights = ~ w1 + w2, data = transform(sd0, w1 = rep(runif(K * J, 1, 9), each = n), w2 = runif(N, 1, 9), z = rep(0:1, length.out = N))); fit <- function(s, f = g ~ x + (1 | school)) quiet(svyglmm(f, D, scaling = s)); w <- function(f) f$spec$survey$b; id <- sd0$school
    b <- w(fit("effective")); expect_equal(as.numeric(rowsum(b, id)), as.numeric(rowsum(b^2, id))); expect_equal(as.numeric(rowsum(w(fit("size")), id)), rep(n, K * J)); expect_equal(w(fit("none")), D$variables$w2)
    s <- w(fit("by_slope", g ~ x + (1 + z | school))); h <- paste(id, D$variables$z); expect_equal(as.numeric(rowsum(s, h)), as.numeric(rowsum(s^2, h)))
    # one overall weight: the same weights within groups, and the mean weight of each group
    one <- quiet(svyglmm(g ~ x + (1 | school), survey::svydesign(ids = ~ school, weights = ~ I(w1 * w2), data = D$variables))); expect_equal(w(one), b); m <- with(D$variables, tapply(w1 * w2, school, mean)); expect_equal(one$spec$survey$level[[1L]], as.numeric(m / mean(m))); expect_output(print(one), "one weight per observation")
    tab <- compare_scaling(fit("effective")); expect_named(tab, c("effective", "size", "none", "unweighted")); expect_equal(tab["x", "size"], fixef(fit("size"))[["x"]]); expect_output(print(tab), "used \"effective\"")
})
test_that("the stage of a grouping factor is found by name if only one unit was sampled at a stage", {
    d <- transform(sd0[sd0$school %% J == 1, ], hh = school); f <- function(fo) quiet(svyglmm(fo, survey::svydesign(ids = ~ dist + school + 1, weights = ~ w1 + w2 + w3, data = d), scaling = "none"))
    a <- f(g ~ x + (1 | dist)); b <- f(g ~ x + (1 | school)); expect_equal(a$spec$survey$b, d$w2 * d$w3); expect_equal(b$spec$survey$b, d$w3); first <- !duplicated(d$dist); r <- (d$w1 * d$w2)[first]; expect_equal(b$spec$survey$level[[1L]], r / mean(r))
    expect_error(f(g ~ x + (1 | hh)), "several stages")
})
test_that("warnings are given when the weights within groups cause errors", {
    set.seed(14); m <- 100; d <- data.frame(id = rep(1:m, each = 60), z = rbinom(60 * m, 1, 0.5)); d$y <- rbinom(60 * m, 1, plogis(-0.5 + rnorm(m, 0, 0.8)[d$id] + (0.4 + rnorm(m, 0, 0.6)[d$id]) * d$z)); d$w1 <- 5
    take <- function(p) { s <- d[runif(nrow(d)) < p, ]; s$w2 <- 1 / p[as.integer(rownames(s))]; survey::svydesign(ids = ~ id + 1, weights = ~ w1 + w2, data = s) }
    expect_warning(svyglmm(y ~ z + (1 | id), take(ifelse(d$y == 1, 0.3, 0.1)), binomial), "related to the response"); expect_warning(svyglmm(y ~ z + (1 + z | id), take(ifelse(d$z == 1, 0.3, 0.1)), binomial), "by_slope")
    expect_no_warning(f <- svyglmm(y ~ z + (1 | id), take(runif(nrow(d), 0.1, 0.3)), binomial)); expect_null(turboglmm:::no_survey(turboglmm(y ~ z + (1 | id), d, binomial), "x"))
    pr <- predict(f, transform(f$survey$design$variables, z = 1), marginal = TRUE) - predict(f, transform(f$survey$design$variables, z = 0), marginal = TRUE); expect_equal(average_effects(f, "z")$estimate, weighted.mean(pr, weights(f)), tolerance = 1e-6)
})
test_that("missing values, subsets, saved fits, and methods work", {
    d <- sd0; d$x[c(2, 90)] <- NA; D <- survey::svydesign(ids = ~ school + 1, strata = ~ region, weights = ~ w1 + w3, data = transform(d, w1 = rep(1:(K * J), each = n))); f <- quiet(svyglmm(b ~ x + (1 | school), subset(D, student %% 5 != 0), binomial))
    expect_equal(nobs(f), sum(d$student %% 5 != 0 & !is.na(d$x))); expect_length(weights(f), nobs(f)); p <- tempfile(); saveRDS(f, p); h <- readRDS(p); expect_equal(vcov(h), vcov(f)); expect_equal(predict(h), predict(f)); expect_equal(average_effects(h, "x"), average_effects(f, "x"))
    expect_output(print(summary(f)), "Estimates with and without the sampling weights"); expect_output(print(f), "60 primary sampling units \\(school\\) in 4 strata"); expect_equal(unname(diff(confint(f)["x", ])), 2 * qt(0.975, 56) * sqrt(vcov(f)[2, 2])); expect_equal(fixef(update(f, . ~ . - x))[[1L]], fixef(quiet(svyglmm(b ~ 1 + (1 | school), subset(D, student %% 5 != 0 ), binomial)))[[1L]], tolerance = 0.05)
    expect_error(logLik(f), "weighted likelihood"); expect_error(test_effects(f, method = "lr"), "not available"); expect_error(bootstrap(f), "not available"); expect_error(cluster_robust(f), "not available"); expect_error(test_random(f), "not available")
})
test_that("unsuitable designs and models are refused", {
    e <- function(fo, D = D3, ...) quiet(svyglmm(fo, D, ...)); expect_error(e(g ~ x + (1 | dist) + (1 | region)), "primary sampling unit"); expect_error(e(g ~ x + (1 | dist) + (1 | cr), survey::svydesign(ids = ~ dist, weights = ~ w1, data = transform(sd0, cr = rep(1:7, length.out = N)))), "not nested")
    expect_error(e(g ~ x), "no random effects"); expect_error(e(g ~ x + (1 | dist), sd0), "svydesign"); expect_error(e(g ~ x + (1 | dist), survey::as.svrepdesign(D3)), "replicate"); expect_error(e(g ~ x + (1 | dist), survey::svydesign(ids = ~ dist + 1, weights = ~ w3 + w1, data = sd0)), "stage 1")
    expect_error(e(g ~ x + (1 | dist), scaling = "by_slope"), "random slope"); expect_error(e(g ~ x + (1 + x | dist), scaling = "by_slope"), "categorical"); expect_error(e(g ~ x + (1 | dist), survey::svydesign(ids = ~ dist, weights = ~ w3, data = sd0), scaling = "none"), "each stage")
    expect_error(e(g ~ x + (1 | dist), survey::postStratify(D3, ~ region, data.frame(region = 1:4, Freq = 100))), "calibrate"); expect_error(e(g ~ x + (1 | dist), survey::svydesign(ids = ~ dist + school + student, weights = ~ w1 + w2, data = sd0)), "2 weights")
})
