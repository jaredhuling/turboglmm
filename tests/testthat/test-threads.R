test_that("fork detection works even when starting new workers is disabled", {
    skip_on_os("windows")
    skip_on_cran()
    old <- options(parallelly.fork.enable = FALSE)
    on.exit(options(old))
    expect_false(in_forked_worker())
    expect_false(getOption("parallelly.fork.enable"))
    job <- parallel::mcparallel(c(in_forked_worker(), getOption("parallelly.fork.enable")))
    expect_identical(parallel::mccollect(job)[[1L]], c(TRUE, FALSE))
})

test_that("forked workers use one thread and finish", {
    skip_on_os("windows")
    skip_on_cran()
    skip_if_not(turboglmm_threads()$openmp)
    old <- turboglmm_threads()$threads
    on.exit(turboglmm_threads(old))
    before <- turboglmm_threads(2)$threads
    set.seed(5)
    d <- data.frame(g = gl(400, 20), x = rnorm(8000))
    d$y <- rbinom(8000, 1, plogis(0.3 * d$x + rnorm(400)[d$g]))
    fit <- function() turboglmm(y ~ x + (1 | g), d, binomial)
    here <- fit() # the parent uses its threads before the fork
    # A worker can also inherit a compiled model with the parent's thread count.
    inherited <- turboglmm(y ~ x + (1 | g), d, binomial, nAGQ = 1)
    check <- function() attr(check_laplace(inherited), "loglik")
    # A worker that has not finished after 60 seconds is stopped, so that a deadlock fails the test.
    in_fork <- function(f) {
        job <- parallel::mcparallel(f())
        r <- parallel::mccollect(job, wait = FALSE, timeout = 60)
        if (is.null(r)) tools::pskill(job$pid, tools::SIGKILL)
        suppressWarnings(parallel::mccollect(job, wait = TRUE))
        if (is.null(r)) "timeout" else r[[1L]]
    }
    worker <- function() { turboglmm_threads(2); c(turboglmm_threads()$threads, fixef(fit())) }
    # A worker that is the first to load the package runs .onLoad after the fork.
    late <- function() { .onLoad(NULL, "turboglmm"); worker() }
    for (f in list(worker, late)) {
        r <- in_fork(f)
        expect_type(r, "double")
        expect_equal(unname(r), unname(c(1, fixef(here))), tolerance = 1e-10)
    }
    reference <- check()
    expect_equal(in_fork(check), reference, tolerance = 1e-10)
    expect_equal(turboglmm_threads()$threads, before) # the parent is unchanged
})
