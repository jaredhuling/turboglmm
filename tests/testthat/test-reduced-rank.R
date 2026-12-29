# Reduced-rank random effects, compared with dense calculations in plain R.
set.seed(507); rm0 <- 50; rk0 <- 6; rd <- expand.grid(site = factor(1:rm0), species = factor(paste0("s", 1:rk0))); rn <- nrow(rd); rd$x <- rnorm(rn); rd$block <- factor(sample(1:9, rn, TRUE))
rl <- matrix(rnorm(2 * rk0, 0, 0.8), rk0, 2); ru <- matrix(rnorm(2 * rm0), rm0, 2); reta <- 0.6 + 0.2 * rd$x + rowSums(rl[rd$species, ] * ru[rd$site, ])
rd$y <- reta + rnorm(rn); rd$c <- rpois(rn, exp(reta)); rd$b <- rbinom(rn, 1, plogis(reta))
rr_cov <- function(f) { Z <- model.matrix(~ 0 + species, rd); (Z %*% f$Sigma[["site"]] %*% t(Z)) * outer(as.integer(rd$site), as.integer(rd$site), "==") }

test_that("the likelihood is exact for Gaussian data and equals a dense Laplace approximation otherwise", {
    X <- model.matrix(~ species + x, rd)
    f <- turboglmm(y ~ species + x + rr(0 + species | site, d = 2), rd, REML = FALSE); U <- chol(rr_cov(f) + diag(sigma(f)^2, rn)); z <- backsolve(U, rd$y - X %*% fixef(f), transpose = TRUE)
    expect_equal(as.numeric(logLik(f)), -rn / 2 * log(2 * pi) - sum(log(diag(U))) - sum(z^2) / 2, tolerance = 1e-9); expect_equal(qr(f$Sigma$site, tol = 1e-8)$rank, 2L)
    f <- turboglmm(c ~ species + x + rr(0 + species | site, d = 2), rd, poisson(), nAGQ = 1); V <- rr_cov(f); eta0 <- as.numeric(X %*% fixef(f)); b <- numeric(rn)
    b <- log(rd$c + 0.5) - eta0; for (i in 1:100) { m <- exp(eta0 + b); a <- solve(diag(rn) + m * V, m * b + rd$c - m); b <- as.numeric(V %*% a) }
    m <- exp(eta0 + b); expect_equal(as.numeric(logLik(f)), sum(dpois(rd$c, m, log = TRUE)) - sum(a * b) / 2 - as.numeric(determinant(diag(rn) + m * V)$modulus) / 2, tolerance = 1e-8)
    expect_equal(unname(predict(f, type = "link")), eta0 + b, tolerance = 1e-6)
})
test_that("gradients are exact, also with other terms, quadrature, and zero inflation", {
    for (q in list(list(c ~ x + rr(0 + species | site, d = 2)), list(c ~ x + rr(0 + species | site, d = 3) + (1 | block)), list(c ~ x + (1 | site) + rr(0 + species | site, d = 1)), list(c ~ x + rr(0 + species | site, d = 2), ziformula = ~ (1 | block)))) {
        f <- suppressWarnings(do.call(turboglmm, c(q, list(data = rd, family = poisson(), nAGQ = 1)))); expect_true(is.finite(f$loglik), info = deparse1(q[[1]]))
        expect_lt(gradient_error(model_of(f), c(f$internal$beta, pmin(f$internal$theta, 3), f$internal$aux) + 0.1), 1e-5)
    }
})
test_that("full rank and rank one agree with the equivalent models", {
    d <- droplevels(rd[rd$species %in% c("s1", "s2", "s3"), ]); d <- rbind(d, d); set.seed(4); d$y <- d$y + rnorm(nrow(d))
    a <- turboglmm(y ~ species + x + rr(0 + species | site, d = 3), d); b <- turboglmm(y ~ species + x + (0 + species | site), d)
    expect_equal(as.numeric(logLik(a)), as.numeric(logLik(b)), tolerance = 1e-7); expect_equal(a$Sigma, b$Sigma, tolerance = 1e-3); expect_equal(vcov(a), vcov(b), tolerance = 1e-3)
    expect_equal(summary(a, ddf = "kenward-roger")$coefficients$cond, summary(b, ddf = "kenward-roger")$coefficients$cond, tolerance = 1e-2)
    one <- turboglmm(c ~ x + rr(1 | site, d = 1), rd, poisson(), nAGQ = 1); expect_equal(as.numeric(logLik(one)), as.numeric(logLik(turboglmm(c ~ x + (1 | site), rd, poisson(), nAGQ = 1))), tolerance = 1e-8)
    q <- turboglmm(c ~ species + rr(0 + species | site, d = 1), rd, poisson(), nAGQ = 15); expect_equal(q$nAGQ, 15); expect_true(is.finite(q$loglik)) # quadrature depends on the rank
})
test_that("loadings and scores reproduce the covariance matrix and the random effects", {
    f <- turboglmm(c ~ species + x + rr(0 + species | site, d = 2), rd, poisson()); l <- latent_factors(f)$site
    expect_equal(dim(l$loadings), c(rk0, 2L)); expect_equal(dim(l$scores), c(rm0, 2L)); expect_equal(tcrossprod(l$loadings), f$Sigma$site, tolerance = 1e-8, ignore_attr = TRUE)
    expect_equal(l$scores %*% t(l$loadings), as.matrix(ranef(f)$site), tolerance = 1e-8, ignore_attr = TRUE); expect_equal(sum(l$explained), 1, tolerance = 1e-8)
    expect_lt(abs(crossprod(l$loadings)[1, 2]), 1e-8); expect_output(print(f), "Rank of the covariance matrix for site: 2 \\(6 effects\\)")
    expect_error(latent_factors(turboglmm(c ~ x + (1 | site), rd, poisson())), "no reduced-rank")
    f <- turboglmm(c ~ species + x + rr(0 + species | site, d = 2), rd, poisson(), nAGQ = 1); expect_equal(as.numeric(logLik(update(f, start = f))), as.numeric(logLik(f)), tolerance = 1e-7) # with quadrature, the likelihood depends slightly on the rotation of the loadings
})
test_that("the rank is not tested with a chi-squared distribution", {
    f1 <- turboglmm(y ~ species + rr(0 + species | site, d = 1), rd, REML = FALSE); f2 <- turboglmm(y ~ species + rr(0 + species | site, d = 2), rd, REML = FALSE); full <- turboglmm(y ~ species + x + rr(0 + species | site, d = 2), rd, REML = FALSE)
    a <- anova(f1, f2); expect_true(is.na(a[["Pr(>Chisq)"]][2])); expect_match(attr(a, "heading"), "test_random", all = FALSE)
    expect_false(is.na(anova(f2, full)[["Pr(>Chisq)"]][2])) # same rank
    expect_message(m <- test_random(f2), "bootstrap"); expect_true(is.na(m$p.value)); expect_equal(m$statistic, a$Chisq[2], tolerance = 1e-5)
    p <- test_random(f2, "bootstrap", nsim = 39); expect_equal(p$statistic, m$statistic); expect_true(p$p.value > 0 && p$p.value <= 1)
})
test_that("specifications without a valid rank are rejected", {
    expect_error(turboglmm(c ~ x + rr(0 + species | site, d = 7), rd, poisson())); expect_error(turboglmm(c ~ x + rr(0 + species | site, d = 1.5), rd, poisson()), "whole number")
    expect_error(turboglmm(c ~ x + rr(0 + species | site, d = 0), rd, poisson()), "whole number")
})
