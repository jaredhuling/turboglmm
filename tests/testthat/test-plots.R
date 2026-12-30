set.seed(1961)
pd <- data.frame(id = factor(rep(1:15, each = 8)), time = rep(0:7, 15), age = rep(round(rnorm(15, 50, 8)), each = 8), arm = factor(rep(c("a", "b", "c"), each = 40)), n = 10)
pd$dose <- exp(rnorm(120)); eta <- -1 + 0.15 * pd$time + rnorm(15, sd = 0.7)[pd$id] + rnorm(15, sd = 0.1)[pd$id] * pd$time
pd$y <- eta + rnorm(120, sd = 0.4); pd$k <- rbinom(120, 10, plogis(eta)); pd$count <- rpois(120, exp(eta + 1))
drawn <- function(p) { grDevices::pdf(NULL); on.exit(grDevices::dev.off()); expect_silent(print(p)); invisible(p) }
layer <- function(p, geom) { i <- which(vapply(p$layers, function(l) inherits(l$geom, geom), TRUE)); lapply(i, function(j) ggplot2::layer_data(p, j)) }

test_that("the curves of groups equal the predictions, and the points equal the data", {
    f <- turboglmm(y ~ time * arm + age + (1 + time | id), pd); p <- drawn(plot_groups(f, "time", groups = c("3", "11"), n = 5)); expect_s3_class(p, "ggplot")
    nd <- pd[rep(c(17, 81), each = 5), ]; nd$time <- rep(seq(0, 7, length.out = 5), 2); l <- layer(p, "GeomLine")
    expect_equal(l[[2]]$y, unname(predict(f, nd)), tolerance = 1e-10); expect_equal(l[[1]]$y, unname(predict(f, nd, re.form = NA)), tolerance = 1e-10)
    expect_equal(layer(p, "GeomPoint")[[1]]$y, pd$y[pd$id %in% c(3, 11)])
    q <- drawn(plot_groups(f, "time", groups = "3", n = 5, interval = TRUE, level = 0.9)); expect_equal(layer(q, "GeomRibbon")[[1]]$ymin, unname(predict(f, nd[1:5, ], interval = "confidence", level = 0.9)[, "lwr"]), tolerance = 1e-10)
    expect_length(unique(layer(plot_groups(f, "time"), "GeomLine")[[1]]$PANEL), 6L); expect_length(unique(layer(plot_groups(f, "time", groups = 100), "GeomLine")[[1]]$PANEL), 15L)
    expect_length(layer(plot_groups(f, "time", points = FALSE), "GeomPoint"), 0L); drawn(p + ggplot2::labs(x = "Week") + ggplot2::theme_minimal()); drawn(plot_groups(f, "age", groups = 2))
})
test_that("curves of groups allow transformed covariates, missing values, offsets, trials, and several grouping factors", {
    m <- pd; m$y[c(2, 30)] <- NA; f <- turboglmm(log(y + 9) ~ log(dose) + poly(time, 2) + (1 | id), m); p <- drawn(plot_groups(f, "dose", groups = "1")); expect_equal(layer(p, "GeomPoint")[[1]]$y, log(m$y[c(1, 3:8)] + 9)); expect_equal(p$labels$y, "log(y + 9)")
    b <- turboglmm(cbind(k, n - k) ~ time + (1 | id), pd, binomial); p <- drawn(plot_groups(b, "time", groups = "2")); expect_equal(layer(p, "GeomPoint")[[1]]$y, pd$k[9:16] / 10); expect_equal(p$labels$y, "Proportion")
    o <- turboglmm(count ~ time + offset(log(dose)) + (1 | id), pd, poisson); p <- plot_groups(o, "time", groups = "4", n = 2); nd <- pd[c(25, 25), ]; nd$time <- c(0, 7); nd$dose <- mean(pd$dose[25:32]); expect_equal(layer(drawn(p), "GeomLine")[[2]]$y, unname(predict(o, nd)))
    z <- turboglmm(y ~ time + (1 | arm / id), pd); drawn(plot_groups(z, "time", factor = "arm")); drawn(plot_groups(z, "time", factor = "id:arm", groups = 3)); expect_error(plot_groups(z, "time", factor = "clinic"), "arm")
    v <- with(pd, turboglmm(y ~ time + (1 | id))); drawn(plot_groups(v, "time", groups = 2)) # no argument 'data'
    pd$site <- rep(c(101, 205, 205, 330), 30); s <- turboglmm(y ~ time + (1 | id) + (1 | site), pd); p <- drawn(plot_groups(s, "time", factor = "id", groups = "1", n = 3)) # the most frequent site of the group, not a mean of the numbers
    expect_equal(layer(p, "GeomLine")[[2]]$y, unname(predict(s, data.frame(time = c(0, 3.5, 7), id = "1", site = 205))), tolerance = 1e-10)
    pd$other <- rep(c(101, 330, 205, 205), 30); w <- turboglmm(y ~ time + (1 | mm(site, other)) + (1 | id), pd); expect_equal(ggplot2::ggplot_build(drawn(plot_groups(w, "time", groups = "2")))$layout$layout$PANEL, factor(1)); expect_error(plot_groups(w, "time", factor = "mm(site, other)"), "several levels")
})
test_that("requests that cannot be plotted are explained", {
    f <- turboglmm(y ~ time + arm + (1 | id), pd); expect_error(plot_groups(f), "name of a covariate"); expect_error(plot_groups(f, "dose"), "not a variable"); expect_error(plot_groups(f, "arm"), "not numeric")
    expect_error(plot_groups(f, "time", groups = c("1", "99")), "99"); expect_error(plot_groups(f, "time", groups = c(1, 2)), "as text"); expect_error(plot_groups(turboglmm(y ~ time, pd), "time"), "no random effects")
    pd$g <- cut(pd$y, c(-Inf, -1, 0, Inf)); expect_error(plot_groups(turboglmm(g ~ time + (1 | id), pd, cumulative), "time"), "ordinal")
})
test_that("diagnostic plots are ggplot2 objects that can be changed", {
    f <- turboglmm(y ~ time + (1 + time | id), pd); p <- plot(f); expect_s3_class(p, "turboglmm_plots"); expect_length(p, 4L); expect_named(p, c("residuals", "quantiles", "ranef.id.(Intercept)", "ranef.id.time")); drawn(p)
    p$residuals <- p$residuals + ggplot2::theme_minimal(); drawn(p); expect_s3_class(plot(f, which = 1), "ggplot"); expect_equal(layer(plot(f, which = 2, size = 5), "GeomPoint")[[1]]$size[1], 5); expect_error(plot(f, which = 7), "nothing to plot")
})
test_that("averages and smooth terms are plotted with their limits", {
    f <- turboglmm(cbind(k, n - k) ~ time * arm + (1 | id), pd, binomial); a <- average_predictions(f, "arm"); p <- drawn(plot(a)); expect_equal(layer(p, "GeomLinerange")[[1]]$ymin, a$conf.low); expect_equal(layer(p, "GeomPoint")[[1]]$y, a$estimate)
    a <- average_predictions(f, "time", values = 0:7, by = "arm"); p <- drawn(plot(a)); l <- layer(p, "GeomLine")[[1]]; expect_equal(l$y[order(l$x, l$group)], a$estimate); expect_length(unique(l$colour), 3L)
    e <- average_effects(f, "arm", compare = "ratio"); p <- drawn(plot(e)); expect_equal(sort(10^layer(p, "GeomPoint")[[1]]$y), sort(e$estimate)); drawn(plot(average_effects(f, "arm", by = "arm"))); drawn(plot(average_effects(f, "time"))); drawn(plot(average_predictions(f))); drawn(plot(average_predictions(f, by = "arm")))
    pd$g <- cut(pd$y, c(-Inf, -1, 0, Inf)); f <- turboglmm(g ~ arm + (1 | id), pd, cumulative); a <- average_predictions(f, "arm"); p <- drawn(plot(a)); l <- layer(p, "GeomPoint")[[1]]; expect_equal(sort(l$y), sort(a$estimate)); expect_length(unique(l$colour), 3L); expect_length(unique(round(l$x)), 3L) # the categories are on the axis
    expect_output(print(a), "Average predicted probability"); e <- average_effects(f, "arm"); drawn(plot(e)); expect_output(print(e), "Average difference in probability")
    e <- average_effects(turboglmm(g ~ time + (1 | id), pd, cumulative), "time"); drawn(plot(e)); expect_output(print(e), "slope of the probability")
    skip_if_not_installed("mgcv"); s <- turboglmm(y ~ s(time, k = 4) + s(time, id, bs = "fs", k = 3), pd); e <- smooth_estimates(s); expect_s3_class(e, "data.frame"); drawn(plot(e)); drawn(plot(subset(e, group == "3"))); p <- drawn(plot(subset(e, is.na(group)))); expect_equal(layer(p, "GeomRibbon")[[1]]$ymax, e$upper[is.na(e$group)])
})
