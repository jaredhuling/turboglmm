skip_if_not_installed("survival"); Surv <- survival::Surv; strata <- survival::strata; coxph <- survival::coxph; cox.zph <- survival::cox.zph
lung <- na.omit(survival::lung[c("time", "status", "age", "sex", "ph.ecog")]); lung$status <- lung$status - 1; lung$ph <- factor(pmin(lung$ph.ecog, 2))
grouped <- function(seed) { # 10 groups of 6 with late entry and ties
    set.seed(seed); d <- data.frame(g = gl(10, 6), x = round(rnorm(60), 2), z = rbinom(60, 1, 0.5)); t <- rexp(60, exp(0.5 * d$x + rnorm(10, sd = 0.8)[d$g] + rnorm(10, sd = 0.4)[d$g] * d$z))
    d$stop <- ceiling((t + 1e-9) * 6) / 6; d$start <- pmin(ifelse(runif(60) < 0.3, t * runif(60) * 0.5, 0), d$stop - 0.01); d$e <- rbinom(60, 1, 0.8); d$e[1:4] <- 1; d
}

test_that("without random effects the test is that of cox.zph()", {
    for (ties in c("efron", "breslow")) for (tr in c("km", "identity", "log")) {
        z <- cox.zph(coxph(Surv(time, status) ~ age + sex + ph, lung, ties = ties), transform = tr)$table; r <- test_proportional(turboglmm(Surv(time, status) ~ age + sex + ph, lung, control = turboglmm_control(ties = ties)), transform = tr)
        expect_equal(unname(as.matrix(as.data.frame(unclass(r)[1:3]))), unname(z), tolerance = 1e-7, ignore_attr = TRUE)
    }
    h <- survival::heart; w <- rep(1:2, length.out = nrow(h)); h$w <- w; z <- cox.zph(coxph(Surv(start, stop, event) ~ age + transplant + strata(surgery), h))$table
    r <- test_proportional(turboglmm(Surv(start, stop, event) ~ age + transplant + strata(surgery), h, id = id)); expect_equal(r$Chisq, unname(z[, 1]), tolerance = 1e-7); expect_equal(row.names(r), c("age", "transplant", "all terms"))
})

test_that("the score and the information equal derivatives of the likelihood", {
    skip_if_not_installed("numDeriv")
    d <- grouped(31); for (form in list(Surv(start, stop, e) ~ x + z + (1 | g), Surv(start, stop, e) ~ x + z + (1 + z | g))) {
        f <- suppressMessages(turboglmm(form, d, REML = FALSE, nAGQ = 15, entry = "from_entry")); s <- turboglmm:::cox_state(f); it <- f$internal; D <- s$D$data; J <- s$J; K <- length(J$share); n <- 60L; r0 <- ncol(D$Z); ev <- D$event; nb <- length(it$beta); nt <- length(it$theta)
        C <- outer(seq_len(n), seq_len(K), function(r, k) (J$time[k] > D$from[r] & J$time[k] <= D$to[r]) * ifelse(ev[r] == 1 & J$time[k] == D$to[r], J$share[k], 1)); grp <- rep(seq_along(D$group[-1L]), diff(D$group))
        X <- as.matrix(d[s$D$order, c("x", "z")]); X <- sweep(X, 2L, colMeans(X)); g <- cbind(log(J$at), J$at); at <- g[match(D$to, J$time), ]; at[ev == 0, ] <- 0
        u <- as.matrix(expand.grid(rep(list(seq(-7, 7, length.out = if (r0 == 1L) 141 else 45)), r0))); lw <- rowSums(stats::dnorm(u, log = TRUE))
        ll <- function(v) { G <- matrix(v[1:4], 2L, byrow = TRUE); L <- matrix(0, r0, r0); L[D$elements %*% c(1, r0) + 1] <- v[4 + nb + seq_len(nt)]; al <- v[-seq_len(4 + nb + nt)]
            H <- drop((C * exp(X %*% G %*% t(g))) %*% exp(al)); eta <- drop(D$X %*% v[4 + seq_len(nb)]); U <- D$Z %*% L %*% t(u)
            l <- sweep(rowsum(ev * (eta + rowSums((X %*% G) * at) + U) - exp(eta + U) * H, grp), 2L, lw, "+"); m <- apply(l, 1L, max); sum(J$count * al) + sum(m + log(rowSums(exp(l - m)))) }
        v <- c(rep(0, 4), it$beta, it$theta, s$alpha); r <- turboglmm:::cox_time_cpp(D, s$rule, it$beta, it$theta, s$alpha, X, g); a <- turboglmm:::num_jacobian(ll, v); expect_equal(r$score, a[1:4], tolerance = 1e-4)
        H <- -numDeriv::hessian(ll, v); V <- solve(solve(H)[1:4, 1:4]); W <- r$information - r$cross %*% it$V %*% t(r$cross); q <- sqrt(outer(diag(V), diag(V))); expect_equal(W / q, V / q, tolerance = 1e-3)
    }
})

test_that("the test does not depend on the units of the covariates and of the function of time", {
    d <- grouped(5); d$x2 <- 1000 * d$x - 3; f <- function(form, ...) test_proportional(suppressMessages(turboglmm(form, d, entry = "from_entry")), ...)
    a <- f(Surv(start, stop, e) ~ x + z + (1 | g), transform = function(t) t^2); b <- f(Surv(start, stop, e) ~ x2 + z + (1 | g), transform = function(t) 5 - 3 * t^2); expect_equal(a$Chisq, b$Chisq, tolerance = 1e-4)
    u <- attr(a, "estimates"); v <- attr(b, "estimates"); expect_equal(u$estimate[u$coefficient == "x"], 1000 * v$estimate[v$coefficient == "x2"], tolerance = 1e-3); expect_equal(u$std.error[u$coefficient == "x"], 1000 * v$std.error[v$coefficient == "x2"], tolerance = 1e-3)
})

test_that("a coefficient that changes with time is found, and its curve is close to the truth", {
    set.seed(12); n <- 3000; g <- gl(200, 15); x <- rbinom(n, 1, 0.5); E <- rexp(n) / exp(rnorm(200, sd = 0.6)[g]); a <- exp(-1); b <- exp(0.5); h1 <- ifelse(x == 1, a, 1); h2 <- ifelse(x == 1, b, 1)
    t <- ifelse(E < 0.5 * h1, E / h1, 0.5 + (E - 0.5 * h1) / h2); d <- data.frame(t = pmin(t, 2), e = as.integer(t <= 2), x, k = rnorm(n), g)
    r <- test_proportional(turboglmm(Surv(t, e) ~ x + k + (1 | g), d)); expect_lt(r["x", "p.value"], 1e-6); u <- subset(attr(r, "estimates"), coefficient == "x")
    expect_equal(mean(u$estimate[u$time < 0.3]), -1, tolerance = 0.3); expect_equal(mean(u$estimate[u$time > 0.8]), 0.5, tolerance = 0.6)
})

test_that("output, plots, and messages for Cox models", {
    d <- grouped(9); f <- suppressMessages(turboglmm(Surv(start, stop, e) ~ x + z + (1 | g), d, entry = "from_entry")); r <- test_proportional(f)
    expect_output(print(r), "proportional hazards.*all terms.*Kaplan-Meier.*log hazard ratios"); expect_s3_class(plot(r), "ggplot"); expect_silent(ggplot2::ggplot_build(plot(r)))
    expect_error(test_proportional(f, transform = function(t) 1), "one finite number"); expect_error(test_proportional(f, transform = function(t) 0 * t), "constant"); expect_error(test_proportional(f, cluster = ~ g), "ordinal")
    expect_error(test_proportional(suppressMessages(turboglmm(Surv(start, stop, e) ~ 1 + (1 | g), d, entry = "from_entry"))), "no covariates")
    d$arm <- 0; d$arm[which(d$e == 0)[1:5]] <- 1; h <- suppressMessages(suppressWarnings(turboglmm(Surv(start, stop, e) ~ x + arm + (1 | g), d, entry = "from_entry")))
    expect_message(r <- suppressWarnings(test_proportional(h)), "infinite: arm"); expect_true(is.na(r["arm", "p.value"])); expect_true(is.finite(r["x", "p.value"]))
})
