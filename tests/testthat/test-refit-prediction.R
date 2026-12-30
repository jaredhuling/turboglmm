test_that("updating a refit uses the replacement response and weights on the fitted rows", {
    set.seed(42)
    d <- data.frame(g = gl(20, 12), x = rnorm(240), z = rnorm(240), w = sample(1:3, 240, TRUE))
    d$y <- d$x + rnorm(20)[d$g] + rnorm(240)
    d$z[4] <- NA
    m <- turboglmm(y ~ x + z + (1 | g), d, weights = w, subset = x < 2)
    e <- d[rownames(model.frame(m)), ]
    y <- e$y + 2 * e$x
    v <- rep_len(1:4, nrow(e))
    r <- refit_response(refit_response(m, newresp = y), newweights = v)
    direct <- turboglmm(y ~ x + (1 | g), transform(e, y = y + 2 * x, w = v), weights = w)
    expect_equal(fixef(update(r)), fixef(r), tolerance = 1e-5)
    u <- update(r, . ~ . - z)
    expect_equal(fixef(u), fixef(direct), tolerance = 1e-6)
    expect_equal(as.numeric(logLik(u)), as.numeric(logLik(direct)), tolerance = 1e-6)
    expect_equal(fixef(eval(update(r, . ~ . - z, evaluate = FALSE))), fixef(u))
    expect_equal(fixef(update(r, data = d)), fixef(m))
    expect_equal(fixef(update(r, weights = NULL)), fixef(turboglmm(y ~ x + z + (1 | g), transform(e, y = y + 2 * x))))
    expect_equal(fixef(update(m)), fixef(m))
    boot <- bootstrap(m, function(f) c(fixef(f)[2], fixef(update(f))[2]), nsim = 4, seed = 12)
    expect_gt(sd(boot[1, ]), 0)
    expect_equal(boot[1, ], boot[2, ], tolerance = 1e-5)
})

test_that("a replacement response is already transformed and can be a matrix", {
    set.seed(11)
    d <- data.frame(g = gl(25, 12), x = rnorm(300))
    d$y <- exp(d$x + rnorm(25)[d$g] + rnorm(300))
    f <- turboglmm(log(y) ~ x + (1 | g), d)
    r <- refit_response(f, log(d$y) + d$x)
    expect_equal(fixef(update(r)), fixef(r), tolerance = 1e-5)
    d$a <- rbinom(300, 10, plogis(log(d$y)))
    b <- turboglmm(cbind(a, 10 - a) ~ x + (1 | g), d, binomial, nAGQ = 1)
    r <- refit_response(b, cbind(10 - d$a, d$a))
    expect_equal(fixef(update(r)), fixef(r), tolerance = 1e-5)
})

test_that("predictions keep the fitted contrasts of random slopes", {
    set.seed(33)
    d <- data.frame(g = gl(30, 18), f = factor(rep(c("a", "b", "c"), 180)), x = rnorm(540))
    d$y <- d$x + rnorm(30)[d$g] + rnorm(30)[d$g] * (d$f == "b") + rnorm(540)
    old <- options(contrasts = c("contr.treatment", "contr.poly"))
    on.exit(options(old))
    m <- turboglmm(y ~ x + f + (1 + f || g), d)
    p <- predict(m, se.fit = TRUE)
    options(contrasts = c("contr.sum", "contr.poly"))
    expect_equal(predict(m, d, se.fit = TRUE), p, ignore_attr = TRUE)
    nd <- d[1:9, ]
    nd$f <- factor(nd$f, levels = rev(levels(d$f)))
    expect_equal(unname(predict(m, nd)), unname(p$fit[1:9]))
    contrasts(d$f) <- contr.helmert(3)
    h <- turboglmm(y ~ x + f + (1 + f || g), d)
    expect_silent(pred <- predict(h, d))
    expect_equal(pred, predict(h), ignore_attr = TRUE)
    clean <- d
    contrasts(clean$f) <- NULL
    expect_equal(predict(unserialize(serialize(h, NULL)), clean), predict(h), ignore_attr = TRUE)
})
