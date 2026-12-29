# Known residual variances. The data are the 13 trials of the BCG vaccine distributed with the R package metafor (dat.bcg): log relative
# risks, their sampling variances, and the latitude. The reference values are from metafor 5.0-1 with a convergence tolerance of 1e-12.
bcg <- local({ a <- c(4, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27); b <- c(119, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470, 1699, 50448, 2493, 16886); c <- c(11, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29); d <- c(128, 274, 209, 12619, 5761, 1079, 619, 87892, 7232, 1600, 27197, 2338, 17825)
    data.frame(y = log(a / (a + b)) - log(c / (c + d)), v = 1 / a - 1 / (a + b) + 1 / c - 1 / (c + d), latitude = c(44, 55, 42, 52, 13, 44, 19, 13, 27, 42, 18, 33, 33), trial = factor(1:13)) })

test_that("the random-effects model for a meta-analysis agrees with metafor", {
    f <- turboglmm(y ~ 1 + (1 | trial), bcg, dispformula = ~ 0 + offset(log(v))); expect_equal(c(fixef(f)[[1]], sqrt(vcov(f)[1]), f$Sigma[[1]][1]), c(-0.714532342, 0.179781516, 0.313243258), tolerance = 1e-4)
    f <- turboglmm(y ~ 1 + (1 | trial), bcg, dispformula = ~ 0 + offset(log(v)), REML = FALSE); expect_equal(c(fixef(f)[[1]], f$Sigma[[1]][1], as.numeric(logLik(f))), c(-0.711199135, 0.280028137, -12.6650763), tolerance = 1e-4)
    f <- turboglmm(y ~ latitude + (1 | trial), bcg, dispformula = ~ 0 + offset(log(v))); expect_equal(unname(c(fixef(f), sqrt(diag(vcov(f))), f$Sigma[[1]][1])), c(0.251468210, -0.029101725, 0.249095397, 0.007195327, 0.076347964), tolerance = 1e-4)
    expect_equal(sigma(f), 1); expect_false(any(as.data.frame(VarCorr(f))$grp == "Residual")); expect_output(print(summary(f)), "Dispersion: ~0 + offset(log(v))", fixed = TRUE)
})

test_that("the likelihood is that of the marginal normal distribution, and a model without variance parameters has the closed-form solution", {
    X <- cbind(1, bcg$latitude); nll <- function(t2, REML) { w <- 1 / (bcg$v + t2); A <- crossprod(X, w * X); r <- bcg$y - X %*% solve(A, crossprod(X, w * bcg$y)); 0.5 * (sum(log(2 * pi / w)) + sum(w * r^2) + if (REML) determinant(A)$modulus - 2 * log(2 * pi) else 0) }
    for (R in c(TRUE, FALSE)) { f <- turboglmm(y ~ latitude + (1 | trial), bcg, dispformula = ~ 0 + offset(log(v)), REML = R); o <- optimize(nll, c(0, 2), REML = R, tol = 1e-10); expect_equal(as.numeric(logLik(f)), -as.numeric(o$objective), tolerance = 1e-7); expect_equal(f$Sigma[[1]][1], o$minimum, tolerance = 1e-3)
        g <- turboglmm(y ~ latitude, bcg, dispformula = ~ 0 + offset(log(v)), REML = R); V <- solve(crossprod(X, X / bcg$v)); expect_equal(as.numeric(logLik(g)), -as.numeric(nll(0, R)), tolerance = 1e-8); expect_equal(vcov(g), V, ignore_attr = TRUE, tolerance = 1e-7)
        expect_equal(unname(fixef(g)), as.numeric(V %*% crossprod(X, bcg$y / bcg$v)), tolerance = 1e-7) }
    s <- summary(turboglmm(y ~ 1, bcg, dispformula = ~ 0 + offset(log(v))))$coefficients$cond; expect_equal(unname(s[1, "Pr(>|t|)"]), 2 * pnorm(-abs(s[1, 1] / s[1, 2]))) # nothing is estimated
    b <- transform(bcg, v = 0.2); s <- summary(turboglmm(y ~ 1 + (1 | trial), b, dispformula = ~ 0 + offset(log(v))))$coefficients$cond; expect_equal(s[1, "df"], 12, tolerance = 1e-3) # equal variances: a t test
    expect_equal(s[1, "Std. Error"], sd(b$y) / sqrt(13), tolerance = 1e-4)
})

test_that("an estimated factor times known variances is the same as weights", {
    set.seed(4); d <- data.frame(id = gl(15, 6), x = rnorm(90), v = runif(90, 0.2, 3)); d$y <- 1 + d$x + rnorm(15)[d$id] + rnorm(90, 0, sqrt(d$v)); d$z <- exp(d$y / 3)
    for (k in 1:3) { a <- list(list(y ~ x + (1 | id), d, gaussian()), list(z ~ x + (1 | id), d, Gamma("log")), list(y ~ x + (1 | id), d, t_family()))[[k]]
        f <- do.call(turboglmm, c(a, list(dispformula = ~ 1 + offset(log(v))))); g <- do.call(turboglmm, c(a, list(weights = 1 / d$v))); expect_equal(logLik(f), logLik(g), ignore_attr = TRUE, tolerance = 1e-6); expect_equal(fixef(f), fixef(g), tolerance = 1e-4) }
    f <- turboglmm(y ~ x + (1 | id), d, dispformula = ~ x + offset(log(v))); expect_length(f$aux$disp, 2L); expect_equal(predict(f, d[1:3, ], type = "disp"), predict(f, type = "disp")[1:3], tolerance = 1e-10)
    expect_lt(gradient_error(turboglmm:::engine_of(f)$model, f$internal$psi + 0.1, border = TRUE), 1e-5)
    set.seed(1); y2 <- simulate(f)[[1]]; expect_equal(logLik(refit_response(f, y2)), logLik(update(f, data = transform(d, y = y2))), ignore_attr = TRUE, tolerance = 1e-7)
    m <- turboglmm_many(~ x + (1 | id), d, data.frame(a = d$y, b = y2), dispformula = ~ 0 + offset(log(v))); expect_equal(m$coefficients$estimate[1:2], unname(fixef(turboglmm(y ~ x + (1 | id), d, dispformula = ~ 0 + offset(log(v))))), tolerance = 1e-5)
    expect_equal(predict(f, data.frame(id = 1, x = 0)), predict(f, data.frame(id = 1, x = 0, v = 1))); expect_error(predict(f, data.frame(id = 1, x = 0), interval = "prediction"), "needs the variable 'v'")
    expect_error(turboglmm(y ~ x + (1 | id), transform(d, v = -v), dispformula = ~ 0 + offset(log(abs(v) - 1))), "not finite|must be positive|No complete|NaN", ignore.case = TRUE) |> suppressWarnings()
    expect_error(turboglmm(y ~ x + (1 | id), transform(d, v = 0), dispformula = ~ 0 + offset(log(v))), "variances v must be positive"); expect_equal(logLik(turboglmm(y ~ x + (1 | id), d, dispformula = ~ 0 + offset(log(2)))), logLik(turboglmm(y ~ x + (1 | id), transform(d, v = 2), dispformula = ~ 0 + offset(log(v)))))
})
