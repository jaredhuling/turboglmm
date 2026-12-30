# Test of equal coefficients at all thresholds of an ordinal model.
set.seed(7); pd <- data.frame(id = gl(40, 8), x = rnorm(320), g = factor(rep(c("a", "b", "c"), length.out = 320)))
pd$y <- cut(0.6 * pd$x + 0.5 * (pd$g == "b") + rnorm(40, sd = 0.8)[pd$id] + rlogis(320), c(-Inf, -1, 0.3, 1.6, Inf), c("no", "little", "some", "much"), ordered_result = TRUE)

test_that("the estimates are those of the binary models, and the test agrees with a direct calculation", {
    f <- turboglmm(y ~ x + g + (1 | id), pd, cumulative()); r <- test_proportional(f); e <- attr(r, "estimates")
    fits <- lapply(1:3, function(k) turboglmm(as.integer(y) > k ~ x + g + (1 | id), pd, binomial, nAGQ = f$nAGQ))
    expect_equal(e$estimate, unlist(lapply(fits, function(h) unname(fixef(h)[-1]))), tolerance = 1e-5)
    expect_equal(e$std.error, unlist(lapply(fits, function(h) unname(sqrt(diag(vcov(h)))[-1]))), tolerance = 1e-5)
    expect_identical(rownames(r), c("x", "g", "all terms")); expect_equal(r$df1, c(2, 4, 6)); expect_equal(r$df2, 40 - r$df1)
    expect_equal(attr(r, "common"), fixef(f)[c("x", "gb", "gc")])
})

test_that("without random effects, the test agrees with independent rows and stacked sandwich estimates", {
    f <- turboglmm(y ~ x, pd, cumulative()); r <- test_proportional(f); n <- nrow(pd)
    inf <- lapply(1:3, function(k) { h <- glm(as.integer(y) > k ~ x, binomial, pd, control = list(epsilon = 1e-12)); list(b = coef(h)[2], i = ((as.numeric(pd$y) > k) - fitted(h)) * model.matrix(h) %*% vcov(h)[, 2]) })
    D <- cbind(inf[[2]]$i - inf[[1]]$i, inf[[3]]$i - inf[[1]]$i); d <- c(inf[[2]]$b, inf[[3]]$b) - inf[[1]]$b
    expect_equal(r["x", "F value"], (n - 2) / (2 * (n - 1)) * sum(d * solve(n * cov(D), d)), tolerance = 1e-4); expect_equal(r$df2, n - 2)
})

test_that("a strong violation is found for each link, and the order of the thresholds is kept", {
    set.seed(8); d <- data.frame(id = gl(50, 12), t = rep(0:1, 300)); u <- rnorm(50, sd = 0.5)[d$id]; cuts <- c(-1, 0, 1)
    for (l in c("logit", "probit", "cloglog")) {
        F <- cumulative(l)$linkinv; P <- sapply(1:3, function(k) F(cuts[k] - u - 0.8 * (k - 2) * d$t)); d$y <- factor(1 + rowSums(runif(600) > P), 1:4, ordered = TRUE)
        r <- test_proportional(turboglmm(y ~ t + (1 | id), d, cumulative(l))); expect_lt(r$p.value, 0.01); expect_true(all(diff(attr(r, "estimates")$estimate) > 0))
    }
})

test_that("crossed random effects require independent clusters for the ordinal test", {
    f <- turboglmm(y ~ x + (1 | id) + (1 | g), pd, cumulative())
    expect_error(test_proportional(f), "crossed.*not independent.*'cluster'")
    expect_error(test_proportional(f, cluster = ~ id), "more than one cluster")
})

test_that("output, plots, and messages", {
    f <- turboglmm(y ~ x + g + (1 | id), pd, cumulative()); r <- test_proportional(f)
    expect_output(print(r), "proportional odds.*all terms.*common.*above some"); expect_s3_class(plot(r), "ggplot"); expect_silent(ggplot2::ggplot_build(plot(r)))
    d <- pd; d$rare <- 0; d$rare[which(d$y == "much")[1:6]] <- 1; h <- suppressMessages(suppressWarnings(turboglmm(y ~ x + rare + (1 | id), d, cumulative())))
    expect_error(suppressMessages(test_proportional(h)), NA)
    expect_error(test_proportional(turboglmm(x ~ g + (1 | id), pd)), "ordinal"); expect_error(test_proportional(turboglmm(y ~ 1 + (1 | id), pd, cumulative())), "no fixed effects")
})
