test_that("an offset in the thousands on the logit scale gives warnings and a fit that has not converged", {
    # structure of the data in https://stats.stackexchange.com/q/88960, with sampling effort used without its logarithm
    set.seed(1); d <- data.frame(site = factor(rep(1:8, each = 3)), area = factor(rep(1:3, 8)), effort = round(runif(24, 8600, 13950)))
    d$marked <- rpois(24, 4); d$unmarked <- rpois(24, 60)
    w <- testthat::capture_warnings(suppressMessages(fit <- turboglmm(cbind(marked, unmarked) ~ area + (1 | site) + offset(effort), d, binomial)))
    expect_true(any(grepl("offset(log(x))", w, fixed = TRUE)))
    expect_true(any(grepl("did not meet the convergence criterion", w)))
    expect_s3_class(fit, "turboglmm"); expect_false(fit$fit$converged)
    expect_no_warning(good <- turboglmm(cbind(marked, unmarked) ~ area + (1 | site) + offset(log(effort)), d, binomial)); expect_true(good$fit$converged)
})
