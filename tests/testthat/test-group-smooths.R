curves_data <- function() {
    set.seed(11); G <- 12L; n <- G * 40L; d <- data.frame(id = factor(rep(seq_len(G), each = 40L)), x = runif(n), w = rnorm(n)); a <- rnorm(G); b <- rnorm(G)
    d$g <- factor(ifelse(as.integer(d$id) <= 6L, "a", "b")); e <- sin(2 * pi * d$x) + 0.5 * a[d$id] * cos(2 * pi * d$x) + 0.5 * b[d$id]; d$y <- e + rnorm(n, sd = 0.4); d$c <- rpois(n, exp(e)); d
}
test_that("one curve for each group gives the same model as in mgcv", {
    skip_if_not_installed("mgcv"); s <- mgcv::s; d <- curves_data(); nd <- d[c(5, 100, 300, 470), ]; nd$x <- c(0.1, 0.35, 0.6, 0.9)
    strict <- mgcv::gam.control(epsilon = 1e-10, newton = list(conv.tol = 1e-9, maxNstep = 5, maxSstep = 2, maxHalf = 30, use.svd = FALSE)) # with the default, the smoothing parameters can differ in the third digit
    gam <- function(...) suppressWarnings(mgcv::gam(..., method = "REML", control = strict)) # reports that there are two smooths of x
    same <- function(formula, family = gaussian(), tol = 1e-4, starts = 0L) {
        a <- turboglmm(formula, d, family, REML = TRUE); g <- gam(formula, data = d, family = family)
        for (k in seq_len(starts)) { set.seed(k); other <- gam(formula, data = d, family = family, in.out = list(sp = exp(rnorm(3, -2, 2.5)), scale = 0.16)); if (other$gcv.ubre < g$gcv.ubre) g <- other }
        expect_equal(a$loglik, -as.numeric(g$gcv.ubre), tolerance = 1e-6); p <- predict(a, nd, type = "link", se.fit = TRUE); q <- predict(g, nd, se.fit = TRUE)
        expect_lt(max(abs(p$fit - q$fit)), tol); expect_equal(unname(p$se.fit), as.numeric(q$se.fit), tolerance = 1e-3)
        expect_equal(smooth_terms(a)$edf, unname(summary(g)$s.table[, 1L]), tolerance = 2e-3); invisible(list(a, g))
    }
    m <- same(y ~ w + s(x) + s(x, id, bs = "fs", k = 5)); a <- m[[1L]]; expect_false(any(a$smooth[1:3])); expect_equal(unname(a$groups), rep(12L, 3L))
    e <- smooth_estimates(a, n = 7); z <- e[e$group %in% "3", ]; q <- predict(m[[2L]], data.frame(w = 0, x = z$value, id = "3"), type = "terms", se.fit = TRUE)
    expect_equal(nrow(e), 7L * 13L); expect_equal(z$estimate, unname(q$fit[, 3L]), tolerance = 1e-4); expect_equal(z$std.error, unname(q$se.fit[, 3L]), tolerance = 1e-3)
    same(y ~ s(x) + s(x, id, bs = "fs", k = 5, m = 1))
    # The likelihood has two maxima, and mgcv finds the lower one by default.
    cr <- same(y ~ s(x, id, bs = "fs", k = 5, xt = list(bs = "cr")), starts = 4L)[[1L]]
    short <- turboglmm(y ~ s(x, id, bs = "fs", k = 5, xt = "cr"), d)
    expect_equal(short$loglik, cr$loglik)
    expect_equal(predict(short, nd, se.fit = TRUE), predict(cr, nd, se.fit = TRUE))
    same(y ~ g + s(x, by = g) + s(x, id, bs = "fs", by = g, k = 5, m = 1)) # the variances differ between the two values of g
    same(c ~ s(x) + s(x, id, bs = "fs", k = 5), poisson(), 1e-3)
})
test_that("random effects in the notation of mgcv are the usual random effects", {
    skip_if_not_installed("mgcv"); s <- mgcv::s; d <- curves_data()
    expect_equal(turboglmm(y ~ w + s(id, bs = "re") + s(id, w, bs = "re"), d)$loglik, turboglmm(y ~ w + (1 | id) + (0 + w | id), d)$loglik, tolerance = 1e-9)
    a <- turboglmm(y ~ s(x) + s(id, by = w, bs = "re"), d); expect_named(ranef(a), "id"); expect_equal(a$loglik, turboglmm(y ~ s(x) + (0 + w | id), d)$loglik, tolerance = 1e-9)
})
test_that("other functions accept models with one curve for each group", {
    skip_if_not_installed("mgcv"); s <- mgcv::s; d <- curves_data(); a <- turboglmm(y ~ w + s(x) + s(x, id, bs = "fs", k = 5), d)
    new <- data.frame(w = 0, x = c(0.2, 0.4), id = c("3", "new")); expect_error(predict(a, new), "allow.new.levels")
    p <- predict(a, new, allow.new.levels = TRUE, se.fit = TRUE); q <- predict(a, new, re.form = NA, se.fit = TRUE); expect_equal(p$fit[[2L]], q$fit[[2L]]); expect_gt(p$se.fit[[2L]], q$se.fit[[2L]])
    expect_equal(unname(predict(a, d)), unname(predict(a)), tolerance = 1e-8); f <- tempfile(); saveRDS(a, f); expect_equal(predict(readRDS(f), new[1L, ]), predict(a, new[1L, ]))
    v <- as.data.frame(VarCorr(a)); expect_equal(v$var1[1:3], c("s(x)", "s(x).linear1", "s(x).linear2")); expect_equal(dim(simulate(a, 2, seed = 1)), c(480L, 2L))
    r <- test_random(a); expect_equal(rownames(r), "s(x, id, bs = \"fs\", k = 5)"); expect_equal(r$statistic, 2 * (a$loglik - turboglmm(y ~ w + s(x), d)$loglik), tolerance = 1e-6); expect_equal(r$npar, 3)
    d$k <- as.character(d$id); d$h <- as.character(d$g); b <- turboglmm(y ~ g + s(x, by = h) + s(x, k, bs = "fs", k = 5, by = h), d) # text instead of factors
    expect_equal(b$loglik, turboglmm(y ~ g + s(x, by = g) + s(x, id, bs = "fs", k = 5, by = g), d)$loglik, tolerance = 1e-8); expect_equal(unname(predict(b, d[c(3, 300), ])), unname(predict(b)[c(3, 300)]), tolerance = 1e-8)
    i <- influence(turboglmm(y ~ w + s(x) + (1 | id), d)); expect_equal(i$group, "id"); expect_length(i$cooks.distance, 12L) # the group is not that of the smooth
})
test_that("smooths that are not available are explained", {
    skip_if_not_installed("mgcv"); d <- curves_data(); d$num <- as.integer(d$id)
    expect_error(turboglmm(y ~ s(x, num, bs = "fs"), d), "factor\\(\\)"); expect_error(turboglmm(y ~ s(id, bs = "fs"), d), "1 \\| id"); expect_error(turboglmm(y ~ s(x, id, bs = "sz"), d), "overlap")
    expect_error(turboglmm(y ~ id + s(x, by = id, id = 1), d), "'id'"); expect_error(turboglmm(y ~ s(x, sp = 1), d), "'sp'"); expect_error(turboglmm(y ~ s(x, id, g, bs = "fs"), d), "one grouping factor")
    big <- d[1L, ][rep(1L, 1000L), ]; big$id <- factor(seq_len(1000L)); fr <- model.frame(y ~ x + id, big); expect_error(turboglmm:::check_smooth_size(mgcv::s(x, by = id, k = 1e6), fr, "s(x, by = id)"), "GB of memory")
})
test_that("the conditional covariances of many coefficients do not need a Kronecker product", {
    skip_if_not_installed("mgcv"); set.seed(3); d <- data.frame(id = factor(rep(1:60, 10)), x = runif(600), g = factor(rep(1:30, each = 20))); d$y <- sin(6 * d$x) + rnorm(60)[d$id] * d$x + rnorm(600)
    a <- turboglmm(y ~ s(x) + t2(x, id, bs = c("tp", "re"), k = c(5, 60)), d); expect_equal(dim(a$condvar[[2L]])[1:2], rep(ncol(a$ranef[[2L]]), 2L)); expect_true(all(is.finite(a$condvar[[2L]])))
    d$v <- factor(rep(1:15, 40)); k <- turboglmm(y ~ diag(0 + v | g), d, REML = FALSE); m <- table(d$g, d$v)[, 3L] # the exact conditional variance of one coefficient
    expect_equal(unname(k$condvar[[1L]][3L, 3L, ]), unname(1 / (1 / k$Sigma[[1L]][3L, 3L] + as.numeric(m) / sigma(k)^2)), tolerance = 1e-6)
})
test_that("the higher of two maxima is found for curves without a common curve", {
    skip_if_not_installed("mgcv"); s <- mgcv::s; curves <- function(k) { set.seed(k); d <- data.frame(id = factor(rep(1:12, each = 40)), x = runif(480)); a <- rnorm(12); b <- rnorm(12); d$y <- sin(2 * pi * d$x) + 0.5 * a[d$id] * cos(2 * pi * d$x) + 0.5 * b[d$id] + rnorm(480, sd = 0.4); d }
    f <- y ~ s(x, id, bs = "fs", k = 5, xt = "cr"); d <- curves(810001); m <- turboglmm(f, d)
    reference <- y ~ s(x, id, bs = "fs", k = 5, xt = list(bs = "cr"))
    other <- vapply(1:8, function(k) { set.seed(k); -suppressWarnings(mgcv::gam(reference, data = d, method = "REML", in.out = list(sp = exp(rnorm(3, -2, 2.5)), scale = 0.16)))$gcv.ubre[[1L]] }, 0)
    expect_gt(m$loglik, max(other) - 1e-3); expect_equal(m$fit$starts, 5L)
    expect_lt(turboglmm(y ~ s(x) + s(x, id, bs = "fs", k = 5, xt = "cr"), d)$fit$starts, 5L) # the common curve contains the straight lines
})
