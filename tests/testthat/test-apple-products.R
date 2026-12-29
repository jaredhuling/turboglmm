# Large products of matrices use the Accelerate library on Macs with Apple silicon (src/apple_products.h); apple_products_cpp() is NA elsewhere.
with_apple <- function(on, code) { before <- turboglmm:::apple_products_cpp(on); on.exit(turboglmm:::apple_products_cpp(before)); force(code) }

test_that("estimates agree with and without the Accelerate library", {
    skip_if(is.na(turboglmm:::apple_products_cpp(NA)), "the library is not available"); set.seed(20270101)
    n <- 4000; d <- data.frame(a = factor(sample(150, n, TRUE)), b = factor(sample(100, n, TRUE))); d$X <- matrix(rnorm(n * 80), n); d$eta <- drop(d$X[, 1:4] %*% rep(0.3, 4)) + rnorm(150, sd = 0.7)[d$a] + rnorm(100, sd = 0.5)[d$b]
    d$y <- d$eta + rnorm(n); d$z <- rbinom(n, 1, plogis(d$eta)); t <- rexp(n) / exp(d$eta); d$time <- pmin(t, 1); d$status <- as.integer(t <= 1); Surv <- function(...) survival::Surv(...)
    fits <- list(function() turboglmm(y ~ X + (1 | a) + (1 | b), d), function() turboglmm(z ~ X + (1 | a) + (1 | b), d, binomial))
    if (requireNamespace("survival", quietly = TRUE)) fits <- c(fits, function() turboglmm(Surv(time, status) ~ X[, 1:4] + (1 | a) + (1 | b), d))
    for (f in fits) { u <- with_apple(TRUE, f()); v <- with_apple(FALSE, f()); se <- sqrt(diag(vcov(v)))
        expect_lt(max(abs(fixef(u) - fixef(v)) / se), 1e-3); expect_equal(sqrt(diag(vcov(u))), se, tolerance = 1e-4); expect_equal(u$varpar, v$varpar, tolerance = 1e-3); expect_equal(as.numeric(logLik(u)), as.numeric(logLik(v)), tolerance = 1e-8) }
})

test_that("forked processes and profiling work after a fit that used the Accelerate library", {
    skip_on_cran(); skip_on_os("windows"); set.seed(20270102)
    d <- data.frame(g = gl(100, 40)); d$X <- matrix(rnorm(4000 * 120), 4000); d$y <- drop(d$X[, 1:5] %*% rep(0.2, 5)) + rnorm(100)[d$g] + rnorm(4000)
    f <- function(i) as.numeric(logLik(turboglmm(y ~ X + (1 | g), d))); here <- f(1); job <- parallel::mcparallel(f(1)); r <- parallel::mccollect(job, wait = FALSE, timeout = 60); if (is.null(r)) tools::pskill(job$pid, tools::SIGKILL)
    suppressWarnings(parallel::mccollect(job, wait = TRUE)); expect_equal(r[[1L]], here, tolerance = 1e-10)
    out <- tempfile(); Rprof(out, interval = 0.002); p <- tryCatch(vapply(1:5, f, 0), finally = Rprof(NULL)); expect_equal(p, rep(here, 5), tolerance = 1e-10)
})
