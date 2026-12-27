# The iterative solver for crossed designs, compared with the direct one.
direct <- turboglmm_control(solver = "direct"); iterative <- turboglmm_control(solver = "iterative")
crossed <- function(n = 2500, q1 = 500, q2 = 300, seed = 21) {
    set.seed(seed); d <- data.frame(a = factor(sample(q1, n, TRUE)), b = factor(sample(q2, n, TRUE)), c = factor(sample(40, n, TRUE)), x = rnorm(n), z = rnorm(n))
    d$eta <- 0.3 * d$x + rnorm(q1, sd = 0.6)[d$a] + rnorm(q2, sd = 0.5)[d$b]; d
}
close_to <- function(a, b, tol = 0.15) { # differences in standard errors
    expect_true(b$fit$converged); expect_true(b$fit$iterative); expect_false(a$fit$iterative)
    se <- c(sqrt(diag(vcov(a))), sqrt(diag(a$vcov_varpar))); expect_lt(max(abs(c(fixef(a) - fixef(b), a$varpar - b$varpar)) / se), tol)
    expect_equal(sqrt(diag(vcov(b))), sqrt(diag(vcov(a))), tolerance = 0.01); expect_lt(abs(a$loglik - b$loglik), 5 * b$fit$mc_loglik + 1e-3)
}

test_that("the iterative solver agrees with the direct one", {
    d <- crossed(); d$p <- rpois(2500, exp(d$eta)); d$g <- rnorm(2500, d$eta + rnorm(300, sd = 0.4)[d$b] * d$x + rnorm(40, sd = 0.3)[d$c])
    f <- p ~ x + (1 | a) + (1 | b); a <- turboglmm(f, d, poisson, control = direct); b <- turboglmm(f, d, poisson, control = iterative); close_to(a, b)
    expect_equal(ranef(b)$a[, 1], ranef(a)$a[, 1], tolerance = 0.01); expect_equal(sqrt(b$condvar$b[1, 1, ]), sqrt(a$condvar$b[1, 1, ]), tolerance = 0.05)
    nd <- d[1:20, ]; expect_equal(predict(b, nd, se.fit = TRUE), predict(a, nd, se.fit = TRUE), tolerance = 0.02)
    f <- g ~ x + z + (1 | a) + (1 + x | b) + (1 | c); close_to(turboglmm(f, d, control = direct), turboglmm(f, d, control = iterative)) # REML, slopes, three factors
})
test_that("its gradient is an unbiased estimate of the exact one", {
    d <- crossed(900, 200, 120); d$y <- rpois(900, exp(d$eta)); M <- make_model(y ~ x + (1 | a) + (1 + x | b), d, poisson()); psi <- c(0.1, 0.3, 0.6, 0.5, 0.1, 0.3)
    ptr <- turboglmm:::engine_new_cpp(M$data); g <- engine_grad(ptr, psi); v <- engine_value(ptr, psi)
    M$data$solver <- 2L; p2 <- turboglmm:::engine_new_cpp(M$data); expect_true(turboglmm:::engine_iterative_cpp(p2, 512L))
    e <- turboglmm:::engine_eval_cpp(p2, psi, FALSE, TRUE, 1e-16); expect_lt(max(abs(e$gradient - g)), 0.002 * max(abs(g))); expect_lt(abs(e$value - v), 0.1)
})
test_that("its results do not depend on threads and survive saving", {
    d <- crossed(); d$y <- rpois(2500, exp(d$eta)); f <- y ~ x + (1 | a) + (1 | b); old <- turboglmm_threads(); on.exit(turboglmm_threads(old$threads))
    turboglmm_threads(1); a <- turboglmm(f, d, poisson, control = iterative); turboglmm_threads(2); b <- turboglmm(f, d, poisson, control = iterative); expect_identical(a$internal$psi, b$internal$psi); expect_identical(a$loglik, b$loglik)
    file <- tempfile(); saveRDS(a, file); r <- readRDS(file); unlink(file); expect_equal(predict(r, d[1:5, ], se.fit = TRUE), predict(a, d[1:5, ], se.fit = TRUE), tolerance = 1e-6)
})
test_that("tests report the Monte Carlo error, and unavailable calculations say so", {
    d <- crossed(); d$y <- rpois(2500, exp(d$eta)); fit <- function(f, k) turboglmm(f, d, poisson, control = k)
    full <- y ~ x + z + (1 | a) + (1 | b); small <- y ~ x + (1 | a) + (1 | b); a <- fit(full, iterative); t1 <- anova(fit(small, iterative), a); t0 <- anova(fit(small, direct), fit(full, direct))
    expect_match(paste(attr(t1, "heading"), collapse = " "), "Monte Carlo standard error of Chisq"); expect_equal(t1$Chisq[2], t0$Chisq[2], tolerance = 0.05)
    expect_output(print(a), "iterative solver"); expect_true("Monte Carlo error" %in% check_fit(a)$check)
    for (g in list(check_laplace, correct_laplace, cluster_robust)) expect_error(g(a), "iterative solver")
})
test_that("the reported Monte Carlo error is of the right size", {
    skip_on_cran(); set.seed(3); n <- 2400; a <- sample(1000, n, TRUE); b <- sample(750, n, TRUE); x <- rnorm(n); y <- 0.3 * x + rnorm(1000)[a] + rnorm(750)[b] + rnorm(n, sd = 0.2); f <- y ~ x + (1 | a) + (1 | b)
    e <- turboglmm(f, data.frame(a = factor(a), b = factor(b), x, y), control = direct); se <- sqrt(diag(e$vcov_varpar))
    r <- vapply(1:20, function(i) { set.seed(i); m <- turboglmm(f, data.frame(a = factor(sample(1000)[a]), b = factor(sample(750)[b]), x, y), control = iterative); c(max(abs(m$varpar - e$varpar) / se), m$fit$mc_ratio) }, numeric(2)) # new labels give new random vectors
    expect_lt(sqrt(mean(r[1, ]^2) / mean(r[2, ]^2)), 1.8); expect_lt(max(r[2, ]), 0.0101)
})
