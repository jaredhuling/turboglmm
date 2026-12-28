skip_if_not_installed("survival"); Surv <- survival::Surv; cox_response <- turboglmm:::cox_response; cox_jumps <- turboglmm:::cox_jumps; cox_exposure <- turboglmm:::cox_exposure; cox_risk <- turboglmm:::cox_risk
dense <- function(r, J, s) { m <- table(factor(J$time, seq_len(J$times))) # the exposures from their definition
    outer(seq_along(r$stop), seq_along(J$at), Vectorize(function(i, k) if (s[i] != J$stratum[k] || !(r$start[i] < J$at[k] && J$at[k] <= r$stop[i])) 0 else if (J$event[i] && r$stop[i] == J$at[k]) J$share[k] else 1)) }
make <- function(n = 60, late = FALSE) { start <- sample(0:3, n, TRUE); if (!late) start[] <- 0; data.frame(start, stop = start + sample(1:5, n, TRUE), event = rbinom(n, 1, 0.5), s = sample(1:3, n, TRUE)) }

test_that("the exposures and their transpose follow the definition", {
    set.seed(3); for (late in c(FALSE, TRUE)) for (ties in c("efron", "breslow")) { d <- make(late = late); r <- cox_response(with(d, Surv(start, stop, event)), entry = "from_entry"); J <- cox_jumps(r, d$s, ties); C <- dense(r, J, d$s)
        x <- rexp(length(J$at)); v <- rnorm(60); expect_equal(cox_exposure(J, x), as.numeric(C %*% x)); expect_equal(cox_risk(J, v), as.numeric(crossprod(C, v))) }
    r <- cox_response(with(d, Surv(stop, event))); J <- cox_jumps(r, d$s); expect_equal(cox_risk(J, v), as.numeric(crossprod(dense(r, J, d$s), v)))
})
test_that("without covariates the jumps are the increments of survfit() and basehaz()", {
    set.seed(4); d <- make(late = TRUE); y <- with(d, Surv(start, stop, event)); r <- cox_response(y, entry = "from_entry"); J <- cox_jumps(r, ties = "breslow")
    f <- summary(survival::survfit(y ~ 1)); expect_equal(J$at, f$time); expect_equal(J$count / cox_risk(J, rep(1, 60)), f$n.event / f$n.risk)
})
test_that("the rows of one person can be split", {
    d <- data.frame(id = c("a", "a", "b", "b", "c"), start = c(0, 4, 0, 2, 0), stop = c(4, 9, 2, 6, 5), event = c(0, 1, 1, 0, 1)); whole <- cox_response(Surv(c(9, 6, 5), c(1, 0, 1)))
    r <- cox_response(with(d, Surv(start, stop, event)), d$id); expect_equal(r$persons, 3); expect_false(any(r$late)); expect_false(r$recurrent); expect_null(r$entry)
    d$event[3] <- 0; J <- cox_jumps(cox_response(with(d, Surv(start, stop, event)), d$id)); W <- cox_jumps(whole); x <- c(0.3, 0.9)
    expect_equal(as.numeric(rowsum(cox_exposure(J, x), d$id)), cox_exposure(W, x))
})
test_that("late entry and invalid rows are explained", {
    y <- Surv(c(0, 2, 1), c(2, 5, 4), c(1, 1, 0)); expect_error(cox_response(y), "identify them with the argument 'id'"); expect_error(cox_response(y, c(1, 1, 2)), "1 of 2 persons")
    expect_equal(cox_response(y, c(1, 1, 2), "from_zero")$late, c(FALSE, FALSE, TRUE)); expect_error(cox_response(y, c(1, 1, 2), "zero")); expect_true(cox_response(y, c(1, 1, 2), "from_entry")$recurrent)
    expect_error(cox_response(Surv(c(0, 1), c(2, 5), c(1, 1)), c("p7", "p7")), "overlap in time \\(id = p7\\)")
    expect_error(cox_response(Surv(1:3, factor(c("no", "relapse", "death"), c("no", "relapse", "death")))), "more than two states")
    expect_error(cox_response(Surv(1:3, c(0, 0, 0))), "no events"); expect_error(cox_response(Surv(1:3, c(1, 1, 0), type = "left")), "left-censored")
})
test_that("times that differ by rounding error are tied, and a stratum without events adds no jumps", {
    r <- cox_response(Surv(c(0.3, 0.1 + 0.2, 1), c(1, 1, 1))); expect_equal(cox_jumps(r)$times, 2)
    J <- cox_jumps(cox_response(Surv(c(1, 2, 3, 4), c(1, 0, 0, 1))), c("a", "a", "b", "c")); expect_equal(J$at, c(1, 4)); expect_equal(cox_exposure(J, c(1, 1)), c(1, 1, 0, 1))
})
test_that("weights count events, and rows with weight zero have none", {
    r <- cox_response(Surv(c(1, 1, 2, 3), c(1, 1, 1, 0))); expect_equal(cox_jumps(r, ties = "breslow", weights = c(2, 1, 1, 1))$count, c(3, 1)); expect_equal(cox_jumps(r, weights = c(1, 1, 0, 1))$times, 1)
})
