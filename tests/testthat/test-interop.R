set.seed(1); n <- 400; d <- data.frame(id = factor(rep(1:40, 10)), x = rnorm(n), g = gl(3, 1, n, labels = c("a", "b", "c"))); e <- 0.3 + 0.4 * d$x + 0.3 * (d$g == "b") + rnorm(40, sd = 0.6)[d$id]
d$y <- rpois(n, exp(e)); d$b <- rbinom(n, 1, plogis(e)); d$nb <- rnbinom(n, mu = exp(e), size = 1.5) * rbinom(n, 1, 0.7)
test_that("marginaleffects works", {
    skip_if_not_installed("marginaleffects"); m <- turboglmm(b ~ x + g + (1 | id), d, binomial, nAGQ = 1); library(marginaleffects)
    avg_slopes <- function(...) suppressWarnings(marginaleffects::avg_slopes(...)); avg_predictions <- function(...) suppressWarnings(marginaleffects::avg_predictions(...)) # it warns that it does not know re.form
    s <- avg_slopes(m, variables = "x", re.form = NA); eta <- predict(m, type = "link", re.form = NA); h <- 1e-5
    expect_equal(s$estimate, mean(plogis(eta) * plogis(-eta)) * fixef(m)[["x"]], tolerance = 1e-4)
    X <- model.matrix(m); J <- colMeans(X * plogis(eta) * plogis(-eta) * (1 - 2 * plogis(eta))) * fixef(m)[["x"]]; J["x"] <- J["x"] + mean(plogis(eta) * plogis(-eta)); expect_equal(s$std.error, sqrt(c(J %*% vcov(m) %*% J)), tolerance = 1e-3)
    r <- avg_slopes(m, variables = "x", re.form = NA, vcov = ~ id); expect_equal(r$std.error, sqrt(c(J %*% vcov(cluster_robust(m)) %*% J)), tolerance = 1e-3)
    p <- avg_predictions(m, by = "g", marginal = TRUE); expect_equal(p$estimate, as.numeric(tapply(predict(m, marginal = TRUE), d$g, mean)), tolerance = 1e-6)
    expect_equal(as.numeric(hypotheses(m, "gb = gc")$estimate), fixef(m)[["gb"]] - fixef(m)[["gc"]]); z <- turboglmm(nb ~ x + (1 | id), d, nbinom2(), ziformula = ~ 1); expect_true(is.finite(avg_slopes(z)$std.error))
})
test_that("variance components agree with insight for glmmTMB", {
    skip_if_not_installed("insight"); skip_if_not_installed("performance"); skip_if_not_installed("glmmTMB"); w <- c("var.fixed", "var.random", "var.residual")
    for (k in list(list(b ~ x + g + (1 | id), binomial()), list(y ~ x + g + (1 | id), poisson()))) {
        a <- turboglmm(k[[1]], d, k[[2]], nAGQ = 1); t <- suppressWarnings(glmmTMB::glmmTMB(k[[1]], data = d, family = k[[2]]))
        expect_equal(unlist(insight::get_variance(a)[w]), unlist(insight::get_variance(t)[w]), tolerance = 1e-3, ignore_attr = TRUE); expect_equal(unlist(performance::r2(a)), unlist(performance::r2(t)), tolerance = 1e-3, ignore_attr = TRUE)
        expect_equal(insight::find_random(a), insight::find_random(t)); expect_equal(insight::get_parameters(a)$Estimate, unname(fixef(a)))
    }
})
test_that("DHARMa simulates from the model", {
    skip_if_not_installed("DHARMa"); m <- turboglmm(y ~ x + g + (1 | id), d, poisson); r <- suppressMessages(suppressWarnings(DHARMa::simulateResiduals(m, n = 250))); expect_length(r$scaledResiduals, n)
    expect_gt(DHARMa::testDispersion(r, plot = FALSE)$p.value, 0.001)
})
test_that("functions of lme4 accept these models", {
    skip_if_not_installed("lme4"); data(sleepstudy, package = "lme4"); m <- turboglmm(Reaction ~ Days + (Days | Subject), sleepstudy); expect_false(lme4::isSingular(m)); expect_equal(unname(lme4::ngrps(m)), 18L)
    y <- simulate(m, 1, seed = 1); r <- lme4::refit(m, y); expect_equal(fixef(r), fixef(turboglmm(y ~ Days + (Days | Subject), transform(sleepstudy, y = y[[1]]))), tolerance = 1e-5); expect_equal(lme4::fixef(m), fixef(m))
})
