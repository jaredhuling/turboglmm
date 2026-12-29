test_that("smooth terms agree with mgcv", {
    skip_if_not_installed("mgcv"); s <- mgcv::s; t2 <- mgcv::t2
    set.seed(1); n <- 400; d <- data.frame(x = runif(n), z = runif(n), id = factor(rep(1:20, 20)), f = gl(2, n / 2), w = rnorm(n)); e <- sin(2 * pi * d$x) + d$z^2 + 0.5 * d$w + rnorm(20, sd = 0.5)[d$id]
    d$y <- e + rnorm(n, sd = 0.4); d$c <- rpois(n, exp(e)); nd <- d[1:40, ]; nd$x <- pmin(0.95, nd$x + 0.02)
    same <- function(a, g, tol = 1e-4) {
        expect_equal(a$loglik, -as.numeric(g$gcv.ubre), tolerance = 1e-6); p <- predict(a, nd, type = "link", se.fit = TRUE); q <- predict(g, nd, se.fit = TRUE)
        expect_lt(max(abs(p$fit - q$fit)), tol); expect_equal(unname(p$se.fit), as.numeric(q$se.fit), tolerance = 1e-3); e <- smooth_terms(a)$edf; expect_equal(e, unname(summary(g)$s.table[seq_along(e), 1]), tolerance = 1e-3)
        # population-level predictions keep the smooths
        expect_lt(max(abs(predict(a, nd, type = "link", re.form = NA) - predict(g, nd, exclude = "s(id)"))), tol)
    }
    a <- turboglmm(y ~ w + s(x) + s(z) + (1 | id), d); same(a, mgcv::gam(y ~ w + s(x) + s(z) + s(id, bs = "re"), data = d, method = "REML"))
    same(turboglmm(y ~ f + s(x, by = f) + (1 | id), d), mgcv::gam(y ~ f + s(x, by = f) + s(id, bs = "re"), data = d, method = "REML"))
    b <- turboglmm(y ~ t2(x, z) + (1 | id), d); g <- mgcv::gam(y ~ t2(x, z) + s(id, bs = "re"), data = d, method = "REML")
    expect_lt(max(abs(predict(b, nd) - predict(g, nd))), 1e-3); expect_equal(smooth_terms(b)$edf, unname(summary(g)$s.table[1, 1]), tolerance = 5e-3)
    same(turboglmm(c ~ w + s(x) + (1 | id), d, poisson, REML = TRUE), mgcv::gam(c ~ w + s(x) + s(id, bs = "re"), data = d, family = poisson, method = "REML"), 1e-3)
    expect_named(ranef(a), "id"); expect_named(coef(a), "id"); expect_equal(predict(a, d, marginal = TRUE), predict(a, d, re.form = NA), tolerance = 1e-10)
    k <- smooth_estimates(a, n = 20); expect_equal(nrow(k), 40); expect_true(all(k$lower < k$estimate & k$estimate < k$upper)); expect_equal(rownames(anova(a)), "w"); expect_output(print(summary(a)), "smooth")
    v <- simulate(a, 1, seed = 1)[[1]]; expect_gt(cor(v, predict(a, d, re.form = NA)), 0.5); f <- tempfile(); saveRDS(a, f); expect_equal(predict(readRDS(f), nd), predict(a, nd))
})
test_that("unsupported uses of smooths are explained", {
    set.seed(1); d <- data.frame(x = runif(50), w = rnorm(50), y = rnorm(50))
    expect_error(turboglmm(y ~ w * s(x), d), "interactions"); expect_error(turboglmm(y ~ te(x, w), d), "t2"); expect_error(smooth_terms(turboglmm(y ~ x, d)), "no smooth")
})
test_that("the interpolated basis for many distinct values is exact", {
    skip_if_not_installed("mgcv"); set.seed(2); n <- 3000; d <- data.frame(x = exp(rnorm(n)), id = factor(rep(1:30, 100))); d$y <- sin(d$x) + rnorm(30, sd = 0.5)[d$id] + rnorm(n, sd = 0.5)
    a <- turboglmm(y ~ s(x) + (1 | id), d); M <- turboglmm:::engine_of(a)$model; expect_false(is.null(M$smooths[[1]]$shift))
    D <- turboglmm:::smooth_design(M$smooths[[1]], d); expect_equal(unname(D$Xf), unname(M$fx$X[, "s(x).fixed", drop = FALSE]), tolerance = 1e-8, ignore_attr = TRUE); i <- which(a$smooth); expect_equal(D$rand[[1]], M$terms[[i]]$Z, tolerance = 1e-8, ignore_attr = TRUE)
    expect_equal(unname(predict(a, d)), unname(predict(a)), tolerance = 1e-8)
    g <- mgcv::gam(y ~ s(x) + s(id, bs = "re"), data = d, method = "REML"); expect_lt(sqrt(mean((predict(a) - predict(g))^2)), 0.1); # mgcv uses a random sample of 2,000 values for the basis
     expect_equal(smooth_terms(a)$edf, unname(summary(g)$s.table[1, 1]), tolerance = 0.05)
})
