# Dense plain-R version of the adjusted covariance matrix for any function V(psi), with derivatives by differences.
kr_reference <- function(V, psi, X, h = 1e-3 * pmax(1e-3, abs(psi))) {
    q <- length(psi); at <- function(d) V(psi + d * h); e <- function(i, s = 1) replace(numeric(q), i, s)
    D <- lapply(seq_len(q), function(i) (8 * (at(e(i)) - at(-e(i))) - at(2 * e(i)) + at(-2 * e(i))) / (12 * h[i]))
    Vi <- solve(V(psi)); U <- Vi %*% X; Phi <- solve(crossprod(X, U)); P <- Vi - U %*% Phi %*% t(U); PD <- lapply(D, function(d) P %*% d)
    I <- outer(seq_len(q), seq_len(q), Vectorize(function(i, j) sum(PD[[i]] * t(PD[[j]])) / 2)); W <- solve(I)
    s <- 5; C <- 0; S <- 0; pair <- function(i, j) (at(s * (e(i) + e(j))) - at(s * (e(i) - e(j))) - at(s * (e(j) - e(i))) + at(-s * (e(i) + e(j)))) / (4 * s^2 * h[i] * h[j])
    for (i in seq_len(q)) for (j in seq_len(q)) { C <- C + W[i, j] * pair(i, j); S <- S + W[i, j] * crossprod(D[[i]] %*% U, P %*% D[[j]] %*% U) }
    a <- W %*% vapply(PD, function(d) sum((P %*% C) * t(d)) / 2, 0); for (i in seq_len(q)) C <- C - a[i] * D[[i]]
    Phi + 2 * Phi %*% (S - crossprod(U, C %*% U) / 4) %*% Phi
}
kr_data <- function(N = 14, m = 5, seed = 8) {
    set.seed(seed); d <- data.frame(id = factor(rep(1:N, each = m)), t = rep(1:m, N)); d$g <- factor(rep(0:1, each = m, length.out = nrow(d))); d$x <- rnorm(nrow(d))
    d$y <- as.numeric(replicate(N, arima.sim(list(ar = 0.6), m))) + rnorm(N, 0, 0.8)[d$id]; d[-c(3, 21, 50), ]
}

test_that("the results equal those of lmerTest, which uses pbkrtest", {
    skip_on_cran(); skip_if_not_installed("lmerTest"); skip_if_not_installed("pbkrtest")
    set.seed(4); d <- expand.grid(a = factor(1:12), b = factor(1:8), r = 1:2); d <- d[-sample(nrow(d), 50), ]; d$x <- rnorm(nrow(d)); d$g <- factor(as.integer(d$a) %% 3)
    d$y <- rnorm(12)[d$a] + rnorm(8, 0, 0.7)[d$b] + d$x * rnorm(12, 0, 0.5)[d$a] + rnorm(nrow(d))
    for (f in list(y ~ x + g + (1 | a) + (1 | b), y ~ x + g + (x | a))) {
        fit <- turboglmm(f, d); l <- suppressMessages(lmerTest::lmer(f, d, control = lme4::lmerControl(optCtrl = list(ftol_abs = 1e-12, xtol_abs = 1e-12))))
        s <- summary(fit, ddf = "kenward-roger")$coefficients$cond; o <- coef(summary(l, ddf = "Kenward-Roger"))
        expect_equal(unname(s[, 2:3]), unname(o[, 2:3]), tolerance = 1e-3)
        a <- anova(fit, ddf = "kenward-roger")["g", ]; k <- anova(l, ddf = "Kenward-Roger")["g", ] # g is the last term, so its test does not depend on the type
        expect_equal(c(a[["F value"]], a[["Den Df"]], a[["Pr(>F)"]]), c(k[["F value"]], k[["DenDF"]], k[["Pr(>F)"]]), tolerance = 1e-3)
    }
})

test_that("the reduction to the cross product of the design changes nothing", {
    d <- kr_data(); d$w <- runif(nrow(d), 0.5, 2); fit <- turboglmm(y ~ x + g + (1 | id) + (0 + x | id), d, weights = w)
    M <- turboglmm:::engine_of(fit)$model; co <- turboglmm:::kr_components(fit, seq_len(nrow(d))); value <- function(k, p) c(list(comp = k - 1L, coef = 1), co[[k]]$value(p))
    run <- function(r) turboglmm:::kr_matrices_cpp(lapply(co, `[[`, "cpp"), lapply(1:3, function(k) value(k, co[[k]]$psi)), lapply(1:3, function(k) list(value(k, 1))), M$fx$X, 1000L, 1L, r)
    big <- d; big$id <- factor(as.integer(big$id) %% 2) # few large groups, so that the reduction applies
    fit <- turboglmm(y ~ x + (1 | id) + (0 + x | id), big, weights = w); M <- turboglmm:::engine_of(fit)$model; co <- turboglmm:::kr_components(fit, seq_len(nrow(d))); co[[1]]$psi <- co[[2]]$psi <- 0.4
    a <- run(TRUE); b <- run(FALSE); expect_lt(a$size, b$size); for (n in c("A", "M", "Q", "T")) expect_equal(a[[n]], b[[n]], tolerance = 1e-10)
})

test_that("nonlinear covariance structures agree with a dense calculation in any parameters", {
    d <- kr_data(); X <- model.matrix(~ g + t, d); same <- outer(d$id, d$id, "=="); lag <- abs(outer(d$t, d$t, "-"))
    fit <- turboglmm(y ~ g + t, d, correlation = ~ ar1(t | id)); s2 <- sigma(fit)^2; r <- residual_correlation(fit)[[1]]; k <- turboglmm:::kr_parts(fit)
    expect_equal(unname(k$PhiA), unname(kr_reference(function(p) p[1] * same * p[2]^lag, c(s2, r), X)), tolerance = 1e-5)
    expect_equal(unname(k$PhiA), unname(kr_reference(function(p) exp(2 * p[1]) * same * (p[2] / sqrt(1 + p[2]^2))^lag, c(log(s2) / 2, r / sqrt(1 - r^2)), X)), tolerance = 1e-5)
    fit <- turboglmm(y ~ g + t + (1 | id), d, dispformula = ~ g); v <- c(fit$Sigma[[1]], fit$aux$disp)
    expect_equal(unname(turboglmm:::kr_parts(fit)$PhiA), unname(kr_reference(function(p) p[1] * same + diag(exp(p[2] + p[3] * (d$g == "1"))), v, X)), tolerance = 1e-5)
    d$u <- d$t + 0.3 * sin(seq_len(nrow(d))); fit <- turboglmm(y ~ g + t, d, correlation = ~ mat(u | id)); D <- abs(outer(d$u, d$u, "-")); K <- function(a) (1 + a) * exp(-a)
    expect_equal(unname(turboglmm:::kr_parts(fit)$PhiA), unname(kr_reference(function(p) p[1] * same * K(sqrt(3) * D / p[2]), c(sigma(fit)^2, residual_correlation(fit)[[1]]), X)), tolerance = 1e-5)
})

test_that("known cases have their exact degrees of freedom", {
    d <- kr_data(); s <- summary(turboglmm(y ~ x + g, d), ddf = "kenward-roger")$coefficients[[1]]; l <- coef(summary(lm(y ~ x + g, d)))
    expect_equal(unname(s[, 3]), rep(nrow(d) - 3, 3)); expect_equal(unname(s[, 2]), unname(l[, 2]), tolerance = 1e-4)
    # Hotelling's T^2: complete data, unstructured covariance matrix, F with 3 and 13 - 3 degrees of freedom
    set.seed(2); h <- data.frame(id = factor(rep(1:13, each = 4)), v = factor(rep(1:4, 13))); h$y <- rnorm(13)[h$id] + rnorm(52) * as.integer(h$v)
    f <- turboglmm(y ~ v, h, correlation = ~ us(v | id), dispformula = ~ v); a <- anova(f, ddf = "kenward-roger"); Y <- t(matrix(h$y, 4)); Z <- Y[, 2:4] - Y[, 1]; T2 <- 13 * sum(colMeans(Z) * solve(cov(Z), colMeans(Z)))
    expect_equal(a[["Den Df"]], 10, tolerance = 1e-5); expect_equal(a[["F value"]], T2 * 10 / (3 * 12), tolerance = 1e-5)
})

test_that("degenerate and unsupported models are handled", {
    d <- kr_data(); d$z <- rnorm(nrow(d)); k <- function(f, ...) suppressMessages(suppressWarnings(summary(turboglmm(f, d, ...), ddf = "kenward-roger")$coefficients[[1]]))
    expect_true(all(is.finite(k(z ~ g + t + (t | id))))); expect_true(all(is.finite(k(z ~ g + t + exp(t | id))))); d$two <- factor(d$t > 2)
    expect_true(all(is.finite(k(y ~ two + (1 | id) + (1 | two))))) # a variance that is confounded with a fixed effect
    fit <- turboglmm(y ~ g + (1 | id), d); expect_error(summary(update(fit, REML = FALSE), ddf = "kenward-roger"), "REML"); expect_error(summary(cluster_robust(fit), ddf = "kenward-roger"), "cluster_robust")
    expect_error(summary(turboglmm(as.integer(y > 0) ~ g + (1 | id), d, binomial), ddf = "kenward-roger"), "Gaussian"); expect_error(confint(fit, ddf = "other"), "should be one of")
    p <- summary(fit, ddf = "kenward-roger")$coefficients$cond; ci <- confint(fit, ddf = "kenward-roger"); expect_equal(unname(ci[, 2] - ci[, 1]), unname(2 * qt(0.975, p[, 3]) * p[, 2]))
    expect_equal(test_effects(fit, "g", ddf = "kenward-roger")$p.value, p["g1", 5]); expect_equal(tidy.turboglmm(fit, "fixed", ddf = "kenward-roger")$std.error, unname(p[, 2]))
    skip_if_not_installed("emmeans"); expect_equal(summary(pairs(emmeans::emmeans(fit, ~ g, ddf = "kenward-roger")))$SE, p["g1", 2])
})
