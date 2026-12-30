test_that("an extreme logit offset is diagnosed and cannot pass as a converged fit", {
    # structure of the data in https://stats.stackexchange.com/q/88960, with sampling effort used without its logarithm
    set.seed(1); d <- data.frame(site = factor(rep(1:8, each = 3)), area = factor(rep(1:3, 8)), effort = round(runif(24, 8600, 13950)))
    d$marked <- rpois(24, 4); d$unmarked <- rpois(24, 60)
    # Depending on rounding, the optimizer can fail at the start or return a nonconverged fit.
    w <- testthat::capture_warnings(suppressMessages(fit <- tryCatch(
        turboglmm(cbind(marked, unmarked) ~ area + (1 | site) + offset(effort), d, binomial),
        error = identity)))
    expect_true(any(grepl("offset(log(x))", w, fixed = TRUE)))
    if (inherits(fit, "error")) {
        expect_match(conditionMessage(fit), "the likelihood could not be evaluated at any starting value", fixed = TRUE)
        expect_match(conditionMessage(fit), "offset(log(x))", fixed = TRUE)
    } else {
        expect_true(any(grepl("did not meet the convergence criterion", w)))
        expect_s3_class(fit, "turboglmm")
        expect_false(fit$fit$converged)
    }
    expect_no_warning(good <- turboglmm(cbind(marked, unmarked) ~ area + (1 | site) + offset(log(effort)), d, binomial)); expect_true(good$fit$converged)
})
