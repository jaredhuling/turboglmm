set.seed(11); m <- 40; k <- 6; n <- m * k
d <- data.frame(id = factor(rep(1:m, each = k)), x = rnorm(n), trt = rep(rbinom(m, 1, 0.5), each = k)); d$sch <- factor(as.integer(d$id) %% 8); re <- rnorm(m)[d$id]
d$y <- 1 + 0.5 * d$x + re + rnorm(n) * (1 + abs(d$x)); d$b <- rbinom(n, 1, plogis(0.3 + 0.7 * d$x + 1.2 * re)); d$c <- rnbinom(n, mu = exp(0.2 + 0.3 * d$x + 0.6 * re), size = 2)

test_that("cluster-robust covariance matrices agree with direct calculations", {
    f <- turboglmm(y ~ x + trt + (1 + x | id), d); r <- cluster_robust(f)
    X <- model.matrix(~ x + trt, d); Z <- X[, 1:2]; B <- S <- matrix(0, 3, 3)
    for (j in levels(d$id)) { i <- d$id == j; W <- solve(Z[i, ] %*% f$Sigma[[1]] %*% t(Z[i, ]) + sigma(f)^2 * diag(sum(i))); B <- B + t(X[i, ]) %*% W %*% X[i, ]; u <- t(X[i, ]) %*% W %*% (d$y[i] - X[i, ] %*% fixef(f)); S <- S + tcrossprod(u) }
    expect_equal(unname(vcov(r)), unname(m / (m - 1) * solve(B) %*% S %*% solve(B)), tolerance = 1e-8)
    expect_equal(unname(summary(r)$coefficients$cond[, "df"]), rep(m - 1, 3)); expect_equal(anova(r)[["Den Df"]], rep(m - 1, 2))
    # clusters above two nested factors, scores against separate likelihoods of the clusters
    M <- make_model(b ~ x + (1 + x | id) + (1 | sch), d, binomial()); p <- turboglmm:::engine_new_cpp(M$data); psi <- c(0.2, 0.4, 0.8, 0.2, 0.4, 0.3); cl <- as.integer(d$sch)[M$perm] - 1L
    s <- turboglmm:::engine_scores_cpp(p, psi, 0, 0, cl, 8L)
    one <- t(sapply(0:7, function(j) { D <- M$data; r <- which(cl == j); for (v in c("y", "size", "wt", "offset")) D[[v]] <- D[[v]][r]; D$X <- D$X[r, , drop = FALSE]
        D$factors <- lapply(D$factors, function(f) { l <- factor(f$lev[r]); list(m = nlevels(l), Z = f$Z[r, , drop = FALSE], lev = as.integer(l) - 1L) }); -engine_grad(turboglmm:::engine_new_cpp(D), psi) }))
    expect_equal(s, one, tolerance = 1e-8)
    expect_error(cluster_robust(turboglmm(y ~ x + (1 | id), d), rep(1:6, m)), "more than one cluster")
    skip_if_not_installed("sandwich"); g <- glm(b ~ x + trt, binomial, d, epsilon = 1e-14)
    expect_equal(sandwich::vcovCL(g, d$id, type = "HC0"), vcov(cluster_robust(turboglmm(b ~ x + trt, d, binomial), d$id)), tolerance = 1e-6)
})
test_that("between-within degrees of freedom count levels and coefficients", {
    f <- turboglmm(b ~ x + trt + (1 | id), d, binomial); s <- summary(f, ddf = "between-within")$coefficients$cond
    expect_equal(unname(s[, "df"]), c(m - 2, n - m - 1, m - 2)); g <- turboglmm(c ~ x + trt + (1 + x | id), d, poisson); expect_equal(unname(summary(g, ddf = "between-within")$coefficients$cond[, "df"]), rep(m - 3, 3))
})
test_that("marginal predictions integrate over the random effects", {
    nd <- data.frame(x = c(-2, 0, 1.5)); f <- turboglmm(b ~ x + (1 + x | id), d, binomial); p <- predict(f, nd, marginal = TRUE, se.fit = TRUE)
    s <- sapply(nd$x, function(x) sqrt(sum(c(1, x) * (f$Sigma[[1]] %*% c(1, x))))); e <- predict(f, nd, type = "link", re.form = NA)
    expect_equal(unname(p$fit), sapply(1:3, function(i) integrate(function(t) plogis(e[i] + s[i] * t) * dnorm(t), -12, 12, rel.tol = 1e-11)$value), tolerance = 1e-5)
    h <- turboglmm(c ~ x + (1 | id), d, nbinom2()); expect_equal(predict(h, nd, marginal = TRUE), exp(predict(h, nd, type = "link", re.form = NA) + h$Sigma[[1]][1] / 2), tolerance = 1e-10)
    # delta method written out for the log link
    V <- rbind(c(1, 0, 1), c(1, -2, 1)); v <- h$varpar; it <- h$internal; X <- cbind(1, nd$x); mu <- predict(h, nd, marginal = TRUE); J <- mu * cbind(X %*% it$map[1:2, 1:2], it$theta); expect_equal(unname(predict(h, nd, marginal = TRUE, se.fit = TRUE)$se.fit), sqrt(rowSums((J %*% it$V[1:3, 1:3]) * J)), tolerance = 1e-5)
    o <- turboglmm(cut(y, c(-Inf, 0, 2, Inf), labels = 1:3, ordered_result = TRUE) ~ x + (1 | id), d, cumulative()); expect_equal(unname(rowSums(predict(o, nd, marginal = TRUE))), rep(1, 3))
    expect_equal(length(predict(f, marginal = TRUE)), n); expect_error(predict(f, type = "link", marginal = TRUE), "marginal")
})
test_that("the second-order correction moves crossed models toward the exact fit and refuses unreliable cases", {
    set.seed(1); D <- data.frame(a = factor(sample(30, 300, TRUE)), b = factor(sample(30, 300, TRUE)), x = rnorm(300)); D$y <- rbinom(300, 1, plogis(D$x + rnorm(30)[D$a] + rnorm(30)[D$b]))
    f <- turboglmm(y ~ x + (1 | a) + (1 | b), D, binomial); g <- correct_laplace(f); expect_true(g$corrected); expect_gt(sum(g$varpar), sum(f$varpar)); expect_identical(correct_laplace(g), g)
    k <- check_laplace(f); expect_lt(max(abs(k$corrected - c(fixef(g), g$varpar))), 0.1); g0 <- turboglmm(y ~ 1 + (1 | a) + (1 | b), D, binomial); expect_equal(anova(g0, g)$Chisq[2], 2 * (g$loglik - correct_laplace(g0)$loglik), tolerance = 1e-6)
    # one factor: close to the fit by quadrature
    set.seed(3); D <- data.frame(id = factor(rep(1:200, each = 4)), x = rnorm(800)); D$y <- rbinom(800, 1, plogis(D$x + rnorm(200)[D$id])); l <- turboglmm(y ~ x + (1 | id), D, binomial, nAGQ = 1); q <- turboglmm(y ~ x + (1 | id), D, binomial, nAGQ = 31)
    c1 <- correct_laplace(l); expect_lt(abs(c1$varpar - q$varpar), 0.4 * abs(l$varpar - q$varpar)); expect_lt(abs(c1$loglik - q$loglik), 0.4 * abs(l$loglik - q$loglik))
    expect_message(correct_laplace(turboglmm(y ~ x + (1 | id), D)), "exact")
})
test_that("many responses give the same results as separate fits", {
    set.seed(5); Y <- sapply(1:6, function(j) rnbinom(n, mu = exp(1 + 0.4 * rnorm(m)[d$id]), size = 3)); colnames(Y) <- paste0("g", 1:6); Y[3, 2] <- NA; Y[, 5] <- 0; Y[1, 6] <- -1; Y <- as.data.frame(Y)
    a <- turboglmm_many(~ x + trt + (1 | id), d, Y, nbinom2())
    for (j in 1:2) { s <- summary(turboglmm(Y[[j]] ~ x + trt + (1 | id), d, nbinom2()))$coefficients$cond; r <- subset(a$coefficients, response == names(Y)[j]); expect_equal(r$estimate, unname(s[, 1]), tolerance = 1e-6); expect_equal(r$std.error, unname(s[, 2]), tolerance = 1e-5) }
    expect_match(a$fits$note[5], "zero"); expect_match(a$fits$note[6], "nonnegative"); expect_false(a$fits$converged[6]); expect_output(print(a), "6 responses")
    skip_on_cran(); skip_on_os("windows"); expect_equal(turboglmm_many(~ x + trt + (1 | id), d, Y, nbinom2(), cores = 2)$coefficients, a$coefficients)
})
test_that("the default degrees of freedom depend on the model", {
    df <- function(...) summary(...)$ddf; f <- turboglmm(b ~ x + trt + (1 | id), d, binomial)
    expect_equal(df(f), "between-within"); expect_equal(df(turboglmm(y ~ x + (1 | id), d)), "satterthwaite"); expect_equal(df(turboglmm(b ~ x, d, binomial)), "asymptotic"); expect_equal(df(cluster_robust(f)), "clusters")
    expect_equal(summary(f, ddf = "asymptotic")$coefficients$cond[, 4], 2 * pnorm(-abs(fixef(f) / sqrt(diag(vcov(f))))))
    expect_error(confint(f, "tr"), "no parameter named 'tr'"); expect_error(confint(f, "tr", method = "profile"), "no parameter named")
    ci <- confint(f); expect_equal(unname(ci["trt", 2]), unname(fixef(f)["trt"] + qt(0.975, m - 2) * sqrt(vcov(f)["trt", "trt"])))
    # F test with a common number of degrees of freedom, also when that is very small
    e <- droplevels(d[as.integer(d$id) <= 5, ]); e$g3 <- factor(c(1, 2, 3, 1, 2)[as.integer(e$id)]); h <- suppressWarnings(turboglmm(c ~ g3 + (1 | id), e, poisson))
    a <- turboglmm:::wald_terms(h); expect_equal(a[["Den Df"]], 2)
})
test_that("a forked process uses one thread", {
    skip_on_cran(); skip_on_os("windows"); skip_if_not(turboglmm_threads()$openmp); old <- turboglmm_threads(); on.exit(turboglmm_threads(old$threads)); turboglmm_threads(2)
    invisible(turboglmm(c ~ x + (1 | id), d, poisson)) # starts the threads of this process
    r <- parallel::mclapply(1:2, function(i) { turboglmm_threads(2); c(turboglmm_threads()$threads, fixef(turboglmm(c ~ x + (1 | id), d, poisson, control = turboglmm_control(threads = 2)))) }, mc.cores = 2)
    expect_equal(r[[1]][[1]], 1); expect_equal(r[[1]][-1], fixef(turboglmm(c ~ x + (1 | id), d, poisson)))
})
test_that("between-within degrees of freedom allow for groups with one row", {
    set.seed(3); d <- data.frame(id = factor(1:30), trt = rep(0:1, 15), n = 10); d$y <- rbinom(30, 10, plogis(rnorm(30)))
    f <- turboglmm(cbind(y, n - y) ~ trt + (1 | id), d, binomial); expect_equal(unname(coef(summary(f))[, "df"]), c(28, 28))
    quiet <- function(e) suppressMessages(suppressWarnings(e))
    # a random intercept for each observation does not change the degrees of freedom of the other coefficients
    e <- expand.grid(time = 1:4, id = factor(1:12)); e$obs <- factor(1:48); e$trt <- as.numeric(as.integer(e$id) > 6); e$x <- rnorm(48); e$y <- rpois(48, exp(1 + rnorm(12, 0, 0.5)[e$id] + rnorm(48, 0, 0.5)))
    df <- function(f) unname(coef(summary(f))[, "df"]); a <- quiet(turboglmm(y ~ trt + x + (1 | id), e, poisson)); b <- quiet(turboglmm(y ~ trt + x + (1 | id) + (1 | obs), e, poisson))
    expect_equal(df(a), c(10, 10, 35)); expect_equal(df(b), df(a))
    # few groups with several rows
    s <- data.frame(id = factor(c(1:28, 1, 2)), x = rnorm(30)); s$y <- rpois(30, exp(1 + rnorm(28, 0, 0.5)[s$id])); expect_equal(df(quiet(turboglmm(y ~ x + (1 | id), s, poisson)))[2], 26)
})

test_that("the summary states the reference distribution of the tests", {
    d <- data.frame(id = gl(12, 6), x = rep(0:1, 36)); set.seed(8301); d$y <- rpois(72, exp(0.5 + rnorm(12, sd = 0.5)[d$id])); f <- turboglmm(y ~ x + (1 | id), d, poisson)
    expect_output(print(summary(f)), 't-tests use between-within degrees of freedom (z-tests: ddf = "asymptotic")', fixed = TRUE); out <- capture.output(print(summary(f, ddf = "asymptotic"))); expect_false(any(grepl("t-tests", out))); expect_true(any(grepl("z value", out)))
})
