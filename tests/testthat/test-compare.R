# Agreement with other implementations and with direct numerical integration.
test_that("Gaussian models agree with lme4 and lmerTest", {
    skip_if_not_installed("lme4")
    data(sleepstudy, package = "lme4")
    for (reml in c(FALSE, TRUE)) {
        a <- turboglmm(Reaction ~ Days + (Days | Subject), sleepstudy, REML = reml); b <- lme4::lmer(Reaction ~ Days + (Days | Subject), sleepstudy, REML = reml)
        expect_equal(a$loglik, as.numeric(logLik(b)), tolerance = 1e-9)
        expect_equal(a$Sigma$Subject, unclass(lme4::VarCorr(b)$Subject)[1:2, 1:2], tolerance = 1e-3, ignore_attr = TRUE)
    }
    skip_if_not_installed("lmerTest")
    s <- coef(summary(lmerTest::lmer(Reaction ~ Days + (Days | Subject), sleepstudy)))
    expect_equal(coef(summary(a))[, "df"], s[, "df"], tolerance = 1e-2)
    expect_equal(coef(summary(a))[, "Std. Error"], s[, "Std. Error"], tolerance = 1e-3)
})

test_that("binomial models agree with lme4, with and without quadrature", {
    skip_if_not_installed("lme4")
    data(cbpp, package = "lme4"); f <- cbind(incidence, size - incidence) ~ period + (1 | herd)
    for (q in c(1, 5, 12)) {
        a <- turboglmm(f, cbpp, binomial, nAGQ = q); b <- lme4::glmer(f, cbpp, binomial, nAGQ = q, control = lme4::glmerControl(tolPwrss = 1e-10)) # the default of lme4 1.1 is too loose for this comparison
        expect_equal(fixef(a), lme4::fixef(b), tolerance = 1e-3)
        expect_equal(sqrt(diag(vcov(a))), sqrt(diag(as.matrix(vcov(b)))), tolerance = 1e-3)
        if (q == 1) expect_equal(a$loglik, as.numeric(logLik(b)), tolerance = 1e-8)
    }
})

test_that("models agree with glmmTMB", {
    skip_on_cran(); skip_if_not_installed("glmmTMB")
    d <- sim_crossed(800, 40, 15, seed = 2); n <- nrow(d); set.seed(3); f <- y ~ x + (1 | a) + (1 | b)
    cmp <- function(a, b) { expect_equal(a$loglik, as.numeric(logLik(b)), tolerance = 1e-7); expect_equal(sqrt(diag(vcov(a))), sqrt(diag(vcov(b)$cond)), tolerance = 1e-3) }
    tmb <- function(...) suppressWarnings(glmmTMB::glmmTMB(...))
    d$y <- rnbinom(n, mu = exp(d$eta), size = 2); d$y[runif(n) < 0.3] <- 0
    cmp(turboglmm(f, d, nbinom2(), ziformula = ~ x), tmb(f, d, glmmTMB::nbinom2(), ziformula = ~ x))
    cmp(turboglmm(f, d, truncated_nbinom2(), ziformula = ~ x), tmb(f, d, glmmTMB::truncated_nbinom2(), ziformula = ~ x))
    cmp(turboglmm(f, d, nbinom1(), dispformula = ~ x), tmb(f, d, glmmTMB::nbinom1(), dispformula = ~ x))
    a <- turboglmm(f, d, nbinom2()); b <- tmb(f, d, glmmTMB::nbinom2())
    nd <- data.frame(x = c(-1, 1), a = factor(c("1", "new")), b = factor(c("2", "3")))
    for (type in c("link", "response")) expect_equal(unname(predict(a, nd, type = type, se.fit = TRUE, allow.new.levels = TRUE)$se.fit),
        as.numeric(predict(b, nd, type = type, se.fit = TRUE, allow.new.levels = TRUE)$se.fit), tolerance = 1e-3)
})

test_that("models with random slopes agree with lme4 and glmmTMB when the response is not normal", {
    skip_on_cran(); skip_if_not_installed("glmmTMB"); skip_if_not_installed("lme4"); set.seed(71); m <- 200; d <- data.frame(id = factor(rep(1:m, each = 15)), x = rnorm(15 * m), z = rnorm(15 * m)); n <- nrow(d)
    U <- matrix(rnorm(3 * m), m) %*% chol(matrix(c(0.6, 0.2, 0, 0.2, 0.4, 0.1, 0, 0.1, 0.3), 3)); eta <- 0.2 + 0.5 * d$x - 0.3 * d$z + U[d$id, 1] + U[d$id, 2] * d$x + U[d$id, 3] * d$z
    d$b <- rbinom(n, 1, plogis(eta)); d$p <- rpois(n, exp(eta - 0.5)); d$nb <- rnbinom(n, mu = exp(eta - 0.5), size = 2)
    cmp <- function(f, family, other = family) {
        a <- turboglmm(f, d, family, nAGQ = 1); b <- suppressWarnings(glmmTMB::glmmTMB(f, d, other)); expect_false(any(unlist(a$singular))); expect_true(b$sdr$pdHess); k <- seq_len(nrow(a$Sigma$id)); expect_equal(a$loglik, as.numeric(logLik(b)), tolerance = 1e-7); expect_equal(fixef(a), glmmTMB::fixef(b)$cond, tolerance = 1e-3)
        expect_equal(sqrt(diag(vcov(a))), sqrt(diag(vcov(b)$cond)), tolerance = 1e-3); expect_equal(a$Sigma$id, matrix(glmmTMB::VarCorr(b)$cond$id[k, k], length(k)), tolerance = 1e-3, ignore_attr = TRUE); a
    }
    a <- cmp(b ~ x + z + (1 + x + z | id), binomial()); cmp(b ~ x + z + (1 + x || id), binomial()); cmp(p ~ x + z + (1 + x + z | id), poisson()); cmp(nb ~ x + z + (1 + x | id), nbinom2(), glmmTMB::nbinom2())
    l <- suppressWarnings(lme4::glmer(b ~ x + z + (1 + x + z | id), d, binomial, control = lme4::glmerControl(tolPwrss = 1e-10, optimizer = "bobyqa", optCtrl = list(maxfun = 1e5)))); expect_equal(a$loglik, as.numeric(logLik(l)), tolerance = 1e-7)
})

test_that("an ordinal model matches direct integration", {
    set.seed(6); d <- data.frame(id = factor(rep(1:12, each = 6)), x = rnorm(72)); e <- 0.8 * d$x + rnorm(12)[d$id]
    d$y <- cut(e + rlogis(72), c(-Inf, -0.5, 1, Inf), labels = c("lo", "mid", "hi"), ordered_result = TRUE)
    for (l in c("logit", "probit", "cloglog")) {
        a <- turboglmm(y ~ x + (1 | id), d, cumulative(l), nAGQ = 21); F <- cumulative(l)$linkinv
        cc <- c(-Inf, a$aux$cuts, Inf); eta <- d$x * fixef(a)[["x"]]; s <- sqrt(a$Sigma$id[1]); y <- as.integer(d$y)
        P <- function(k) ifelse(k == Inf, 1, ifelse(k == -Inf, 0, F(k)))
        ll <- sum(vapply(split(1:72, d$id), function(i) log(integrate(Vectorize(function(u) dnorm(u) * prod(P(cc[y[i] + 1] - eta[i] - s * u) - P(cc[y[i]] - eta[i] - s * u))), -9, 9, rel.tol = 1e-10)$value), 0))
        expect_equal(a$loglik, ll, tolerance = 1e-7)
    }
})
