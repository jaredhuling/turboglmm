alignment_data <- function() {
    set.seed(187)
    d <- data.frame(id = rep(1:60, each = 4), x = rnorm(240), g = gl(20, 12))
    d$y <- 1 + 2 * d$x + rnorm(20, sd = 2)[d$g] + rnorm(240, sd = 0.5)
    d
}

test_that("grouping expressions agree with a precomputed column in fits and predictions", {
    d <- alignment_data(); width <- 3
    a <- turboglmm(y ~ x + (1 | ceiling(id / width)), d)
    b <- turboglmm(y ~ x + (1 | g), d)
    expect_equal(unname(a$groups), 20)
    expect_equal(a$loglik, b$loglik, tolerance = 1e-7)
    nd <- d[c(1, 168, 34), ]
    expect_equal(predict(a, nd), predict(b, nd), tolerance = 1e-7)
    expect_error(predict(a, nd["x"]), "grouping variable")
    expect_error(turboglmm(y ~ x + (1 | cut(id, c(0, 5, 10))), d), "nonmissing group")
})

test_that("colons inside group labels do not collapse distinct pairs", {
    d <- alignment_data()
    d$a <- rep(c("a:b", "a", "a"), 80); d$b <- rep(c("c", "b:c", "c"), 80)
    d$pair <- factor(rep(1:3, 80)); d$y <- d$y + 5 * as.numeric(d$pair)
    f <- turboglmm(y ~ x + (1 | a:b), d)
    expect_equal(unname(f$groups), 3)
    expect_equal(predict(f, d[1:3, ]), fitted(turboglmm(y ~ x + (1 | pair), d))[1:3], tolerance = 1e-6)
})

test_that("external sparse predictors use the actual subset in model frame order", {
    d <- alignment_data(); d$.row_number <- rev(seq_len(nrow(d)))
    X <- Matrix::Matrix(matrix(d$x, ncol = 1), sparse = TRUE)
    for (ii in list(sample(240), rep(1:120, 2), sample(240, 150))) {
        a <- turboglmm(y ~ X + (1 | g), d, subset = ii)
        b <- turboglmm(y ~ x + (1 | g), d, subset = ii)
        expect_equal(unname(fixef(a)), unname(fixef(b)), tolerance = 1e-6)
        expect_equal(a$loglik, b$loglik, tolerance = 1e-7)
    }
    d$y[3] <- NA
    a <- turboglmm(y ~ X + (1 | g), d, subset = sample(240))
    expect_equal(as.numeric(model.frame(a)$X), d$x[as.integer(rownames(model.frame(a)))])
})

test_that("na.exclude restores the same rows for fits, intervals and standard errors", {
    d <- alignment_data(); d$x[c(2, 5)] <- NA
    f <- turboglmm(y ~ x + (1 | g), d, na.action = na.exclude)
    for (m in c(FALSE, TRUE)) {
        a <- predict(f, marginal = m, se.fit = TRUE)
        b <- predict(f, marginal = m, interval = "confidence", se.fit = TRUE)
        expect_equal(a$fit, predict(f, marginal = m))
        expect_equal(a$fit, b$fit[, "fit"])
        expect_equal(a$se.fit, b$se.fit)
        expect_identical(unname(is.na(a$se.fit)), is.na(d$x))
    }
    for (what in c("disp", "zprob")) expect_identical(unname(is.na(predict(f, type = what))), is.na(d$x))
    expect_length(predict(f, d[6:8, ], se.fit = TRUE)$se.fit, 3)
})

test_that("prediction cannot recycle an offset from the training data", {
    d <- alignment_data(); off <- d$off <- d$x / 2
    f <- turboglmm(y ~ x, d, offset = off)
    expect_error(predict(f, d[1:3, "x", drop = FALSE]), "offset")
    expect_equal(predict(f, d[1:3, ]), fitted(f)[1:3])
})

test_that("an ordinal prediction for one row retains all categories", {
    d <- alignment_data()
    d$z <- ordered(rep(letters[1:4], 60))
    f <- turboglmm(z ~ x, d, cumulative())
    expect_equal(predict(f, d[2, ]), predict(f, d[1:3, ])[2, , drop = FALSE])
    expect_equal(sum(predict(f, d[2, ])), 1)
})

test_that("a predictor absent from newdata cannot come from the formula environment", {
    d <- alignment_data(); x <- d$x; z <- d$z <- rnorm(nrow(d))
    f <- turboglmm(y ~ x, d)
    expect_error(predict(f, d[1:3, "z", drop = FALSE]), "predictor not in 'newdata'")
    d$y <- d$y + z * rnorm(20)[d$g]
    a <- turboglmm(y ~ x + (z | g), d)
    nd <- d[240:1, c("x", "g")]
    expect_error(predict(a, nd), "predictor not in 'newdata'")
    expect_equal(predict(a, nd, re.form = NA), predict(a, d[240:1, ], re.form = NA))
})

test_that("clusters outside the formula follow the order of the fitted rows", {
    d <- alignment_data()
    for (ii in list(sample(240), sample(240, 190))) {
        a <- turboglmm(y ~ x, d, subset = ii)
        expect_equal(vcov(cluster_robust(a, ~ g)), vcov(cluster_robust(a, d$g[ii])))
    }
})

test_that("ordinal thresholds and predictors use the same origin", {
    set.seed(407)
    d <- data.frame(g = gl(30, 10), x = 12 + rnorm(300))
    d$y <- cut(0.8 * (d$x - 12) + rnorm(30)[d$g] + rlogis(300),
               c(-Inf, -1, 0, 1, Inf), ordered_result = TRUE)
    for (k in c(1, 5)) {
        f <- turboglmm(y ~ x + (1 | g), d, cumulative(), nAGQ = k)
        eta <- d$x * fixef(f)[["x"]] + f$ranef[[1]][d$g, 1]
        expect_equal(unname(f$linear.predictors), unname(eta), tolerance = 1e-6)
        expect_equal(fitted(f), predict(f, d), tolerance = 1e-6)
        expect_equal(unname(fitted(f)[, 1]), unname(plogis(f$aux$cuts[1] - eta)), tolerance = 1e-6)
        nd <- data.frame(g = "new", x = c(0, 12))
        s <- predict(f, nd, type = "link", se.fit = TRUE, allow.new.levels = TRUE)
        expect_equal(unname(s$se.fit^2), f$Sigma[[1]][1] + nd$x^2 * f$vcov["x", "x"], tolerance = 1e-5)
    }
})

test_that("a wrapper can forward an offset, weights and subset through dots", {
    d <- alignment_data()
    d$exposure <- 1 + d$id / 60
    d$w <- rep(1:2, length.out = nrow(d))
    d$count <- rpois(nrow(d), d$exposure * exp(0.2 * d$x))
    d$x[25] <- NA
    wrap <- function(f, ...) turboglmm(f, data = d, ...)
    forward <- function(f, ...) wrap(f, ...)
    a <- forward(count ~ x, family = poisson, offset = log(exposure),
                 weights = w, subset = id > 2, na.action = na.exclude)
    b <- turboglmm(count ~ x, d, poisson, offset = log(exposure),
                   weights = w, subset = id > 2, na.action = na.exclude)
    expect_identical(a$call$offset, quote(log(exposure)))
    expect_identical(a$call$weights, quote(w))
    expect_identical(a$call$subset, quote(id > 2))
    expect_equal(fitted(a), fitted(b))
    expect_equal(fixef(update(a)), fixef(b))
    nd <- d[c(70, 40, 13), ]
    nd$exposure <- nd$exposure * 2
    expect_equal(predict(a, nd), predict(b, nd))
    expect_error(predict(a, nd["x"]), "offset variable")
})

test_that("a forwarded subset and weights are evaluated in data without an offset", {
    d <- alignment_data()
    d$w <- rep(1:3, length.out = nrow(d))
    wrap <- function(f, ...) turboglmm(f, data = d, ...)
    a <- wrap(y ~ x + (1 | g), weights = w, subset = order(-id))
    b <- turboglmm(y ~ x + (1 | g), d, weights = w, subset = order(-id))
    expect_identical(rownames(model.frame(a)), rownames(model.frame(b)))
    expect_equal(weights(a), weights(b))
    expect_equal(fixef(a), fixef(b))
})

test_that("a forwarded data argument is looked up in the caller of the wrapper", {
    wrap <- function(f, ...) turboglmm(f, ...)
    fit <- function() {
        local_data <- alignment_data()
        local_data$o <- local_data$x / 2
        wrap(y ~ x, data = local_data, offset = o)
    }
    a <- fit()
    expect_identical(a$call$data, quote(local_data))
    expect_equal(fixef(update(a)), fixef(a))
    d <- alignment_data()
    expect_equal(fixef(a), fixef(turboglmm(y ~ x, d, offset = x / 2)))
})

test_that("a Cox model uses the same rows and offsets through a wrapper", {
    skip_if_not_installed("survival")
    Surv <- survival::Surv
    wrap <- function(f, ...) turboglmm(f, ...)
    fit <- function() {
        rats <- survival::rats
        wrap(Surv(time, status) ~ rx, data = rats, subset = sex == "f", offset = rx / 5)
    }
    a <- fit()
    b <- turboglmm(Surv(time, status) ~ rx, survival::rats, subset = sex == "f", offset = rx / 5)
    expect_equal(nobs(a), nobs(b))
    expect_equal(fixef(a), fixef(b))
    expect_equal(a$loglik, b$loglik)
})

test_that("saved ordinal fits reproduce category probabilities after recentering", {
    set.seed(1407)
    d <- data.frame(x = rnorm(150))
    d$y <- ordered(cut(0.5 * d$x + rlogis(150), c(-Inf, -0.7, 0.7, Inf)))
    d$shifted <- d$x + 8
    for (link in c("logit", "probit", "cloglog", "cauchit")) {
        a <- turboglmm(y ~ x, d, cumulative(link))
        b <- unserialize(serialize(turboglmm(y ~ shifted, d, cumulative(link)), NULL))
        expect_equal(fitted(b), fitted(a), tolerance = 1e-6)
        expect_equal(predict(b, d[3, ]), fitted(a)[3, , drop = FALSE], tolerance = 1e-6)
        observed <- fitted(b)[cbind(seq_len(nrow(d)), as.integer(d$y))]
        expect_equal(sum(log(observed)), as.numeric(logLik(b)), tolerance = 1e-7)
        expect_equal(simulate(b, seed = 42, re.form = NULL), simulate(a, seed = 42, re.form = NULL))
    }
})
