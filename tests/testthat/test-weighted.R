set.seed(31); wd <- data.frame(id = factor(rep(1:24, times = rep(c(6, 10, 14), 8)))); wn <- nrow(wd); wd$x <- rnorm(wn); wd$z <- rnorm(wn); wd$other <- rnorm(wn)
wd$trt <- rbinom(wn, 1, plogis(0.6 * wd$x)); wd$y <- rbinom(wn, 1, plogis(-0.4 + 0.6 * wd$trt + 0.5 * wd$x + rnorm(24, sd = 0.7)[wd$id])); wd$c <- rpois(wn, exp(0.2 + 0.3 * wd$trt + 0.3 * wd$x + rnorm(24, sd = 0.4)[wd$id]))
ipw <- function(d) { e <- fitted(glm(trt ~ x, binomial, d)); ifelse(d$trt == 1, 1 / e, 1 / (1 - e)) }

test_that("the weighted effect is the average prediction plus the weighted mean residual", {
    f <- turboglmm(y ~ trt + x + (1 | id), wd, binomial); w <- ipw(wd); m <- function(k) predict(f, transform(wd, trt = k), marginal = TRUE)
    mu <- sapply(0:1, function(k) mean(m(k)) + weighted.mean((wd$y - m(k))[wd$trt == k], w[wd$trt == k])); a <- average_effects(f, "trt", balancing_weights = w, cluster_means = FALSE, se = "robust")
    expect_equal(a$estimate, mu[2] - mu[1], tolerance = 1e-8); expect_equal(a$model.only, average_effects(f, "trt")$estimate, tolerance = 1e-8); expect_equal(average_predictions(f, "trt", balancing_weights = w, cluster_means = FALSE, se = "robust")$estimate, mu, tolerance = 1e-8)
    expect_equal(average_effects(f, "trt", balancing_weights = w, cluster_means = FALSE, compare = "oddsratio", se = "robust")$estimate, exp(diff(qlogis(mu))), tolerance = 1e-8); expect_equal(average_effects(f, "trt", balancing_weights = 7 * w, cluster_means = FALSE, se = "robust")$estimate, a$estimate) # scale does not matter
    n <- ave(wd$x, wd$id, FUN = length); mc <- sapply(0:1, function(k) weighted.mean(m(k), 1 / n) + weighted.mean((wd$y - m(k))[wd$trt == k], (w / n)[wd$trt == k])); expect_equal(average_effects(f, "trt", balancing_weights = w, cluster_means = FALSE, average_over = "clusters", se = "robust")$estimate, diff(mc), tolerance = 1e-8)
    expect_equal(average_effects(f, "trt", average_over = "clusters")$estimate, weighted.mean(m(1) - m(0), 1 / n), tolerance = 1e-6)
})
test_that("weighted effects allow for random slopes, also of the treatment", {
    f <- turboglmm(y ~ trt + x + (1 + trt + x | id), wd, binomial, nAGQ = 1); w <- ipw(wd); S <- f$Sigma$id; b <- fixef(f)
    m <- function(k) { Z <- cbind(1, k, wd$x); e <- drop(Z %*% b); s <- sqrt(rowSums((Z %*% S) * Z)); mapply(function(e, s) integrate(function(u) plogis(e + s * u) * dnorm(u), -9, 9, rel.tol = 1e-10)$value, e, s) } # the variance of the random part depends on the treatment and x
    mu <- sapply(0:1, function(k) mean(m(k)) + weighted.mean((wd$y - m(k))[wd$trt == k], w[wd$trt == k])); a <- average_effects(f, "trt", balancing_weights = w, cluster_means = FALSE, se = "robust")
    expect_equal(a$estimate, diff(mu), tolerance = 1e-5); expect_equal(a$model.only, mean(m(1) - m(0)), tolerance = 1e-5)
    g <- turboglmm(c ~ trt + x + (1 + trt | id), wd, poisson, nAGQ = 1); est <- sapply(levels(wd$id), function(l) { s <- wd$id != l; h <- turboglmm(c ~ trt + x + (1 + trt | id), droplevels(wd[s, ]), poisson, nAGQ = 1); average_effects(h, "trt", balancing_weights = w[s], cluster_means = FALSE, se = "robust")$estimate })
    expect_equal(average_effects(g, "trt", balancing_weights = w, cluster_means = FALSE)$std.error, sqrt(23 / 24 * sum((est - mean(est))^2)), tolerance = 1e-3)
    h <- turboglmm(c ~ trt + x + m_trt + m_x + (1 + trt | id), transform(wd, m_trt = ave(trt, id), m_x = ave(x, id)), poisson, nAGQ = 1); expect_equal(average_effects(g, "trt", balancing_weights = w, se = "robust")$estimate, average_effects(h, "trt", balancing_weights = w, cluster_means = FALSE, se = "robust")$estimate, tolerance = 1e-3)
})
test_that("its standard errors match a direct jackknife and least squares", {
    f <- turboglmm(c ~ trt + x + (1 | id), wd, poisson, nAGQ = 5); w <- ipw(wd); est <- function(d, w) { g <- turboglmm(c ~ trt + x + (1 | id), droplevels(d), poisson, nAGQ = 5); average_effects(g, "trt", balancing_weights = w, cluster_means = FALSE, se = "robust")$estimate }
    k <- sapply(levels(wd$id), function(l) { s <- wd$id != l; c(est(wd[s, ], w[s]), est(wd[s, ], ipw(wd[s, ]))) }); se <- function(v) sqrt(23 / 24 * sum((v - mean(v))^2))
    expect_equal(average_effects(f, "trt", balancing_weights = w, cluster_means = FALSE)$std.error, se(k[1, ]), tolerance = 1e-4); expect_equal(average_effects(f, "trt", balancing_weights = ipw, cluster_means = FALSE)$std.error, se(k[2, ]), tolerance = 1e-4)
    # constant weights, no covariates, no random effects: a difference in means with cluster-robust standard errors
    l <- turboglmm(c ~ trt, wd, REML = FALSE); a <- average_effects(l, "trt", balancing_weights = rep(1, wn), cluster_means = FALSE, se = "robust", cluster = ~ id); r <- lm(c ~ trt, wd); u <- residuals(r) * ifelse(wd$trt == 1, 1 / sum(wd$trt), -1 / sum(1 - wd$trt))
    expect_equal(a$estimate, unname(coef(r)[2]), tolerance = 1e-8); expect_equal(a$std.error, sqrt(24 / 23 * sum(rowsum(u, wd$id)^2)), tolerance = 1e-6)
})
test_that("weights can use variables that are not in the model, missing rows, and subgroups", {
    f <- turboglmm(y ~ trt + x + (1 | id), wd, binomial); rule <- function(d) { stopifnot("other" %in% names(d)); ipw(d) }; expect_equal(average_effects(f, "trt", balancing_weights = rule, cluster_means = FALSE, se = "robust")$estimate, average_effects(f, "trt", balancing_weights = ipw(wd), cluster_means = FALSE, se = "robust")$estimate)
    d <- wd; d$x[c(4, 9)] <- NA; g <- turboglmm(y ~ trt + x + (1 | id), d, binomial); w <- rep(1, wn); w[-c(4, 9)] <- ipw(d[-c(4, 9), ]); expect_equal(average_effects(g, "trt", balancing_weights = w, cluster_means = FALSE, se = "robust")$estimate, average_effects(g, "trt", balancing_weights = w[-c(4, 9)], cluster_means = FALSE, se = "robust")$estimate)
    wd$s <- wd$other > 0; f <- turboglmm(y ~ trt + x + (1 | id), wd, binomial); expect_equal(nrow(average_effects(f, "trt", balancing_weights = ipw(wd), cluster_means = FALSE, by = "s", se = "robust")), 2L); expect_output(print(average_effects(f, "trt", balancing_weights = ipw(wd), cluster_means = FALSE, se = "robust")), "Effective numbers")
})
test_that("weightit objects set the population, and wrong use is explained", {
    f <- turboglmm(y ~ trt + x + (1 | id), wd, binomial); w <- ipw(wd); e <- function(..., text) expect_error(average_effects(f, ...), text)
    e("trt", weights = w, text = "balancing_weights.*average_weights"); e("x", balancing_weights = w, text = "few distinct values"); e("trt", balancing_weights = w[-1], text = "values, but the fit used"); e("trt", balancing_weights = -w, text = "nonnegative"); e("trt", balancing_weights = w, marginal = FALSE, text = "not available"); e("trt", balancing_weights = w, wieghts = 1, text = "unused argument")
    skip_if_not_installed("WeightIt"); W <- WeightIt::weightit(trt ~ x, wd, method = "glm", estimand = "ATT"); expect_equal(average_effects(f, "trt", balancing_weights = W, cluster_means = FALSE, se = "robust")$estimate, average_effects(f, "trt", balancing_weights = W$weights, cluster_means = FALSE, average_weights = wd$trt, se = "robust")$estimate)
    e("other2", balancing_weights = W, text = "variable"); d <- transform(wd, s = rep(c(0.5, 1, 3), length.out = wn), t2 = rev(trt)); d$x[7] <- NA; g <- turboglmm(y ~ trt + t2 + z + (1 | id), d, binomial); expect_error(average_effects(g, "t2", balancing_weights = W, se = "robust"), "differs from 'variable'")
    W <- WeightIt::weightit(trt ~ z, d, method = "glm", estimand = "ATE", s.weights = "s"); expect_equal(average_effects(g, "trt", balancing_weights = W, se = "robust")$estimate, average_effects(g, "trt", balancing_weights = W$weights * d$s, average_weights = d$s, se = "robust")$estimate)
    h <- turboglmm(y ~ trt + x + z + (1 | id), d, binomial); expect_equal(average_effects(h, "trt", balancing_weights = W, se = "robust")$estimate, average_effects(h, "trt", balancing_weights = (W$weights * d$s)[-7], average_weights = d$s[-7], se = "robust")$estimate) # a row with a missing value
    d$f <- factor(ifelse(d$trt == 1, "new", "old"), c("old", "new")); k <- turboglmm(y ~ f + z + (1 | id), d, binomial); k0 <- turboglmm(y ~ trt + z + (1 | id), d, binomial); expect_equal(average_effects(k, "f", balancing_weights = W, se = "robust")$estimate, average_effects(k0, "trt", balancing_weights = W, se = "robust")$estimate, tolerance = 1e-5) # other labels
})
test_that("cluster means of the treatment and the covariates are added to the model", {
    e <- transform(wd, g = factor(ifelse(trt == 1, "new", "old"), c("old", "new")), m_trt = ave(trt, id), m_x = ave(x, id)); f <- turboglmm(y ~ trt + x + (1 | id), e, binomial); h <- turboglmm(y ~ trt + x + m_trt + m_x + (1 | id), e, binomial)
    num <- function(a) as.matrix(as.data.frame(a)[c("estimate", "std.error", "model.only")]); a <- average_effects(f, "trt", balancing_weights = ipw); b <- average_effects(h, "trt", balancing_weights = ipw)
    expect_equal(num(a), num(b), tolerance = 1e-3); expect_equal(num(b), num(average_effects(h, "trt", balancing_weights = ipw, cluster_means = FALSE)), tolerance = 1e-8) # nothing to add to a model that contains the means
    expect_output(print(a), "means of the treatment and the covariates in each cluster"); expect_false(any(grepl("in each cluster", capture.output(print(b)))))
    k <- turboglmm(y ~ g + x + (1 | id), e, binomial); expect_equal(average_effects(k, "g", balancing_weights = ipw(e), se = "robust")$estimate, average_effects(h, "trt", balancing_weights = ipw(e), se = "robust")$estimate, tolerance = 1e-3) # a factor
    w <- transform(e, trt = as.integer(as.integer(id) %% 2 == 0)); f <- turboglmm(y ~ trt + x + (1 | id), w, binomial); u <- rep(1, wn) # whole clusters are treated
    expect_equal(num(average_effects(f, "trt", balancing_weights = u, se = "robust")), num(average_effects(f, "trt", balancing_weights = u, se = "robust", cluster_means = FALSE)))
    expect_error(average_effects(f, "trt", balancing_weights = u, cluster_means = NA), "TRUE or FALSE")
})
test_that("with few clusters only the means of the treatment are added, or none with a warning", {
    s <- droplevels(wd[as.integer(wd$id) <= 5, ]); f <- turboglmm(c ~ trt + x + z + other + (1 | id), s, poisson); a <- average_effects(f, "trt", balancing_weights = rep(1, nrow(s)), se = "robust")
    expect_output(print(a), "could not be estimated"); h <- turboglmm(c ~ trt + x + z + other + m + (1 | id), transform(s, m = ave(trt, id)), poisson); expect_equal(a$estimate, average_effects(h, "trt", balancing_weights = rep(1, nrow(s)), se = "robust", cluster_means = FALSE)$estimate, tolerance = 1e-4)
    s <- droplevels(wd[as.integer(wd$id) <= 2, ]); f <- turboglmm(c ~ trt + x + (1 | id), s, poisson); expect_warning(average_effects(f, "trt", balancing_weights = rep(1, nrow(s)), se = "robust"), "could not be added")
})

test_that("a formula gives the inverse probability weights of a logistic regression", {
    f <- turboglmm(y ~ trt + x + (1 | id), wd, binomial); a <- average_effects(f, "trt", balancing_weights = ~ x); b <- average_effects(f, "trt", balancing_weights = ipw)
    expect_equal(a$estimate, b$estimate, tolerance = 1e-6); expect_equal(a$std.error, b$std.error, tolerance = 1e-5); expect_equal(average_effects(f, "trt", balancing_weights = trt ~ x)$estimate, a$estimate)
    expect_output(print(a), "logistic regression of trt on x"); expect_output(print(a), "computed again")
    # whole clusters: one row for each cluster, and cluster means of covariates that vary within clusters
    d <- wd; d$arm <- factor(c("old", "new")[1 + as.integer(d$id) %% 2], c("old", "new")); d$size <- ave(d$x, d$id, FUN = length); h <- turboglmm(y ~ arm + (1 | id), d, binomial)
    by_cluster <- function(d) { c1 <- d[!duplicated(d$id), ]; c1$m <- tapply(d$x, droplevels(d$id), mean); p <- fitted(glm(arm == "new" ~ size + m, binomial, c1)); w <- ifelse(c1$arm == "new", 1 / p, 1 / (1 - p)); w[match(d$id, c1$id)] }
    a <- average_effects(h, "arm", balancing_weights = ~ size + x); b <- average_effects(h, "arm", balancing_weights = by_cluster); expect_equal(a$estimate, b$estimate, tolerance = 1e-6); expect_equal(a$std.error, b$std.error, tolerance = 1e-5)
    expect_output(print(a), "one row for\\s+each cluster")
    expect_error(average_effects(f, "trt", balancing_weights = ~ x, average_weights = wd$trt), "all subjects"); expect_error(average_effects(f, "trt", balancing_weights = ~ trt + x), "not the treatment"); expect_error(average_effects(f, "trt", balancing_weights = z ~ x), "left side")
    d$three <- rep(1:3, length.out = wn); expect_error(average_effects(turboglmm(y ~ factor(three) + three + (1 | id), d, binomial), "three", balancing_weights = ~ x), "two values")
    d$copy <- d$trt + rnorm(wn, sd = 1e-3); expect_error(average_effects(turboglmm(y ~ trt + (1 | id), d, binomial), "trt", balancing_weights = ~ copy), "almost perfectly")
})

test_that("energy balancing weights agree with WeightIt and balance the population of the average", {
    skip_if_not_installed("osqp"); d <- transform(wd, q = factor(rep(c("a", "b", "c", "b"), length.out = wn))); f <- turboglmm(c ~ trt + x + (1 | id), d, poisson)
    arm <- function(w, v, t) sum(w * v * t) / sum(w * t); w <- turboglmm:::energy_weights(cbind(d$x, d$z), d$trt, rep(1, wn)); expect_true(all(w >= 0)); for (v in c("x", "z")) for (t in 0:1) expect_lt(abs(arm(w, d[[v]], d$trt == t) - mean(d[[v]])), 0.05)
    a <- average_effects(f, "trt", balancing_weights = ~ x + z, balancing_method = "energy", cluster_means = FALSE, se = "robust"); expect_equal(a$estimate, average_effects(f, "trt", balancing_weights = w, cluster_means = FALSE, se = "robust")$estimate, tolerance = 1e-6)
    expect_equal(weights(a), w, tolerance = 1e-6); expect_null(weights(average_effects(f, "trt")))
    expect_output(print(a), "Energy balancing weights for trt and the covariates x \\+ z"); expect_error(average_effects(f, "trt", balancing_weights = w, balancing_method = "energy"), "needs a formula")
    # whole clusters are treated: the solution for clusters with sizes s is that for rows with the means of their cluster
    e <- transform(d, trt = as.integer(as.integer(id) %% 2 == 0), mx = ave(x, id), mz = ave(z, id)); g <- turboglmm(c ~ trt + x + (1 | id), e, poisson); est <- function(...) average_effects(g, "trt", ..., se = "robust")$estimate
    r <- turboglmm:::energy_weights(cbind(e$mx, e$mz), e$trt, rep(1, wn)); expect_equal(est(balancing_weights = ~ x + z, balancing_method = "energy"), est(balancing_weights = r), tolerance = 0.01)
    u <- aggregate(cbind(x, z, trt) ~ id, e, mean); k <- turboglmm:::energy_weights(cbind(u$x, u$z), u$trt, rep(1, 24)); expect_equal(est(balancing_weights = ~ x + z, balancing_method = "energy", average_over = "clusters"), est(balancing_weights = k[match(e$id, u$id)], average_over = "clusters"), tolerance = 1e-6)
    skip_if_not_installed("WeightIt"); W <- WeightIt::weightit(trt ~ x + z + q, d, method = "energy", estimand = "ATE"); expect_equal(average_effects(f, "trt", balancing_weights = ~ x + z + q, balancing_method = "energy", cluster_means = FALSE, se = "robust")$estimate, average_effects(f, "trt", balancing_weights = W, cluster_means = FALSE, se = "robust")$estimate, tolerance = 0.01)
})
