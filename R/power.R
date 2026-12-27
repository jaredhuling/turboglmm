# ---- description of a planned study -------------------------------------------

#' Describe a planned study
#'
#' Describes the design of a study and the outcomes that are expected, as input for [power()][power.turboglmm_plan()]. The model is the
#' one planned for the analysis. Effects are stated as means of the response, such as risks or numbers of events, and the
#' coefficients of the model that produce these means are computed.
#'
#' @section Design:
#' For a study with one grouping factor and no covariates, `groups` and `per_group` describe the design. Other designs, such as those with repeated
#' measurements over time, crossed factors, or covariates, require `data`, a data frame with one row for each planned observation.
#'
#' With `assigned` equal to the name of the grouping factor, whole groups receive the treatment, as in a cluster-randomized trial. With
#' `assigned = "observation"`, the treatment is assigned within each group. In both cases the treated units are spread evenly over the order of the groups, so
#' that groups of different size are divided evenly between the two arms.
#'
#' @section Expected outcomes:
#' The two values of `means` are the means without and with treatment in the whole population, averaged over the groups. They differ from the means of a typical
#' group when the link is nonlinear. With a random intercept, for example, the inverse logit of the intercept is not the average risk. The intercept and the coefficient
#' of the treatment are therefore found numerically, given the variation between groups.
#'
#' If the model contains other covariates, their coefficients are given in `coefficients`, and the means are averaged over the planned observations.
#' Without `means`, all coefficients are given in `coefficients`, on the scale of the link.
#'
#' @section Variation between groups:
#' The variation is given either by `sd`, the standard deviation of the random intercepts on the scale of the link, or by `icc`, the intraclass correlation.
#' The intraclass correlation is the correlation between the outcomes of two members of the same group, as in published reports of
#' trials. For a binary outcome it refers to the outcome itself and differs from a correlation that is computed on the logit scale. When the link is nonlinear, the correlation depends on the mean,
#' and `icc` refers to the groups without treatment. The printed plan contains the correlations in both arms and the range of the means of 95% of the groups,
#' which is often the easiest quantity to judge.
#'
#' With several random effects, `sd` is a list with one element for each random-effects term, named by grouping factor. An element is a vector of standard
#' deviations, for independent coefficients, or a covariance matrix.
#'
#' @section Fitted models:
#' A model fitted by [turboglmm()] to data from an earlier study can take the place of `formula`. It supplies the variances of the random effects, the dispersion, and the
#' coefficients. The effect of interest must still be given in `means` or `coefficients`, because the power for the estimated effect
#' only restates the p-value of the earlier study.
#' @param formula Formula of the planned analysis, as in [turboglmm()], or a fitted model. The left-hand side is the name of the response, which need not exist.
#' @param data Data frame with one row for each planned observation. Leave out `groups` and `per_group` if it is given.
#' @param family Distribution of the response; see [turboglmm_families].
#' @param groups Number of groups.
#' @param per_group Number of observations in each group. For groups of unequal size, a vector of sizes, which is repeated as often as needed.
#' @param treatment Name of the treatment variable. In `data` it has two values, and the first (0, `FALSE`, or the first level) is the reference.
#' @param assigned Name of the grouping factor if whole groups receive the treatment, or `"observation"`.
#' @param allocation Proportion that receives the treatment.
#' @param means Means of the response without and with treatment. A single value, the mean without treatment, is sufficient to search for the smallest detectable effect.
#' @param coefficients Named vector of coefficients on the scale of the link. The names are those of the coefficients of the fitted model.
#' @param sd Standard deviation of the random intercepts, or a list; see the section on variation between groups.
#' @param icc Intraclass correlation, for models whose only random effect is a random intercept.
#' @param residual_sd,total_sd For a Gaussian response, the standard deviation of the residuals, or that of the response within an arm, which includes the variation between groups.
#' @param dispersion Dispersion parameter for the other families that have one, as defined in [turboglmm_families].
#' @param extra Named list of parameters that few families have: `thresholds` for ordinal models (increasing values on the scale of the link) and for `ordbeta()` (a vector with the names `lower` and `upper`),
#'   `shape` for the degrees of freedom of `t_family()` or the power of `tweedie()`, and `zi` for the coefficients of the zero-inflation model on the logit scale.
#' @param test The planned test. `"coefficient"` tests the coefficient of the treatment, `"difference"`, `"ratio"`, and `"oddsratio"` test the comparison of the average
#'   means by [average_effects()], and the name of another coefficient tests that coefficient.
#' @param ddf Degrees of freedom of the test, as in [summary.turboglmm()].
#' @param ... Further arguments for [turboglmm()], such as `ziformula`, `REML`, or `nAGQ`.
#' @return An object of class `turboglmm_plan`.
#' @seealso [power()][power.turboglmm_plan()] for the power of the study, the smallest detectable effect, and the sample size. The vignette `vignette("planning-a-study")` contains worked examples.
#' @examples
#' # 30 clinics with 25 patients each; half of the clinics receive the treatment
#' plan <- plan_study(infection ~ treated + (1 | clinic), family = binomial,
#'                    groups = 30, per_group = 25, treatment = "treated", assigned = "clinic",
#'                    means = c(0.30, 0.18), icc = 0.03)
#' plan
#' power(plan, nsim = 100, seed = 1)
#'
#' # repeated measurements, with a data frame of the planned observations
#' d <- expand.grid(month = 0:4, patient = 1:40)
#' d$treated <- as.integer(d$patient > 20)
#' plan_study(score ~ month * treated + (1 + month | patient), data = d, treatment = "treated",
#'            coefficients = c("(Intercept)" = 50, month = 0, treated = 0, "month:treated" = 0.8),
#'            sd = list(patient = c(8, 1)), residual_sd = 5, test = "month:treated")
#' @export
plan_study <- function(formula, data = NULL, family = stats::gaussian(), groups = NULL, per_group = NULL, treatment = NULL, assigned = NULL, allocation = 0.5,
                       means = NULL, coefficients = NULL, sd = NULL, icc = NULL, residual_sd = NULL, total_sd = NULL, dispersion = NULL, extra = NULL,
                       test = "coefficient", ddf = "auto", ...) {
    dots <- list(...); fit <- NULL; if (!is.null(data) && !is.data.frame(data)) stop("'data' must be a data frame; the arguments after it, such as 'family', need their names", call. = FALSE)
    if (any(bad <- c("weights", "offset", "subset", "na.action", "correlation", "start") %in% names(dots))) stop("'", c("weights", "offset", "subset", "na.action", "correlation", "start")[bad][1L], "' is not available in plan_study()", call. = FALSE)
    if (inherits(formula, "turboglmm")) {
        fit <- formula; if (!missing(family)) stop("the family is that of the fitted model; leave out 'family'", call. = FALSE)
        if (inherits(fit, "svyglmm")) stop("plan_study() is not available for models from svyglmm()", call. = FALSE)
        formula <- fit$formula; family <- fit$family
        for (a in c("ziformula", "dispformula")) if (is.null(dots[[a]]) && !is.null(fit$spec[[a]])) dots[[a]] <- fit$spec[[a]]
        for (a in c("REML", "control", "contrasts", "cov")) if (is.null(dots[[a]])) dots[[a]] <- if (a %in% c("REML", "control")) fit[[a]] else fit$spec[[a]]
        if (is.null(data) && is.null(groups) && is.null(per_group)) { data <- original_data(fit); if (is.null(data)) stop("the data of the fitted model could not be found; use 'data', or 'groups' and 'per_group'", call. = FALSE) }
        if (is.null(means) && is.null(coefficients)) stop("state the effect of interest in 'means' or 'coefficients'. The power for the effect that was estimated from completed data only restates its p-value", call. = FALSE)
    }
    if (!inherits(formula, "formula") || length(formula) != 3L || !is.name(formula[[2L]])) stop("'formula' needs the name of the planned response on the left-hand side, for example infection ~ treatment + (1 | clinic)", call. = FALSE)
    family <- resolve_family(family, parent.frame()); ddf <- match.arg(ddf, ddf_choices)
    one <- function(x, what, lo, hi, open = TRUE) if (!is.null(x) && (!is.numeric(x) || length(x) != 1L || is.na(x) || (if (open) x <= lo || x >= hi else x < lo || x > hi))) stop(what, call. = FALSE)
    one(allocation, "'allocation' must be a number between 0 and 1", 0, 1); one(icc, "'icc' must be at least 0 and less than 1", -1e-300, 1)
    one(residual_sd, "'residual_sd' must be a positive number", 0, Inf); one(total_sd, "'total_sd' must be a positive number", 0, Inf); one(dispersion, "'dispersion' must be a positive number", 0, Inf)
    if (length(extra) && (!is.list(extra) || !all(names(extra) %in% c("thresholds", "shape", "zi")) || is.null(names(extra)))) stop("'extra' must be a list whose elements are named 'thresholds', 'shape', or 'zi'", call. = FALSE)
    if (!is.null(sd) && !is.null(icc)) stop("use either 'sd' or 'icc'", call. = FALSE)
    if (!is.null(means) && (!is.numeric(means) || !length(means) %in% 1:2 || anyNA(means))) stop("'means' must have two values, the means without and with treatment", call. = FALSE)
    if (!is.null(means) && is.null(treatment)) stop("'means' needs the name of the treatment variable in 'treatment'", call. = FALSE)
    if (!is.null(coefficients) && (!is.numeric(coefficients) || is.null(names(coefficients)) || anyNA(coefficients))) stop("'coefficients' must be a named numeric vector", call. = FALSE)

    vars <- all.vars(formula[[3L]]); pf <- parse_formula(formula)
    bars <- c(pf$bars, if (!is.null(dots$ziformula)) parse_part(dots$ziformula, "zi")$bars, if (!is.null(dots$dispformula)) parse_part(dots$dispformula, "disp")$bars)
    gv <- unique(unlist(lapply(bars, function(b) all.vars(b$group)))); if (!length(gv)) stop("the model needs at least one random effect, such as (1 | clinic)", call. = FALSE)
    if (!is.null(treatment) && (!is.character(treatment) || length(treatment) != 1L || !treatment %in% all.vars(pf$fixed[[3L]]))) stop("'treatment' must be the name of a variable in the fixed part of the formula", call. = FALSE)
    if (!is.character(test) || length(test) != 1L) stop("'test' must be a single name", call. = FALSE)
    values <- c(0L, 1L)
    if (is.null(data)) {
        if (length(gv) != 1L || !all(setdiff(vars, gv) %in% treatment)) stop("'groups' and 'per_group' describe designs with one grouping factor and no covariates other than the treatment; for this model use 'data', with one row for each planned observation", call. = FALSE)
        if (is.null(groups) && is.null(per_group)) stop("describe the design by 'groups' and 'per_group' or by 'data'", call. = FALSE)
        if (!is.null(treatment)) {
            if (is.null(assigned)) stop(sprintf("state in 'assigned' whether whole groups (\"%s\") or single observations (\"observation\") receive the treatment", gv), call. = FALSE)
            if (!identical(assigned, gv) && !identical(assigned, "observation")) stop(sprintf("'assigned' must be \"%s\" or \"observation\"", gv), call. = FALSE)
            if (!is.null(fit)) { x <- original_data(fit)[[treatment]]; if (!is.null(x)) values <- treatment_values(x, treatment) }
        }
    } else {
        if (!is.null(groups) || !is.null(per_group)) stop("use either 'data' or 'groups' and 'per_group'", call. = FALSE)
        data <- as.data.frame(data); miss <- setdiff(c(gv, treatment), names(data)); if (length(miss)) stop("no variable '", miss[1L], "' in 'data'", call. = FALSE)
        if (!is.null(treatment)) values <- treatment_values(data[[treatment]], treatment)
        assigned <- if (is.null(treatment)) NULL else { by_group <- vapply(gv, function(g) all(tapply(as.character(data[[treatment]]), data[[g]], function(v) length(unique(v))) == 1L), TRUE); if (any(by_group)) gv[by_group][1L] else "observation" }
    }
    plan <- list(formula = formula, family = family, data = data, groups = groups, per_group = per_group, group = gv, treatment = treatment, values = values, assigned = assigned, allocation = allocation,
                 means = means, coefficients = coefficients, sd = sd, icc = icc, residual_sd = residual_sd, total_sd = total_sd, dispersion = dispersion, extra = extra, test = test, ddf = ddf, dots = dots,
                 fit = if (!is.null(fit)) list(coefficients = fit$coefficients, aux = fit$aux, Sigma = fit$Sigma), fitted = !is.null(fit))
    if (!is.null(groups)) check_size(groups, 2, "'groups' must be a whole number of at least 2", TRUE)
    if (!is.null(per_group)) check_size(per_group, 1, "'per_group' must contain whole numbers of at least 1", FALSE)
    plan <- structure(plan, class = "turboglmm_plan")
    plan$study <- realize(plan, groups = if (is.null(groups)) 20 else groups, per_group = if (is.null(per_group)) 20 else per_group) # reports errors in the description now
    plan
}
check_size <- function(x, lo, msg, single) if (!is.numeric(x) || anyNA(x) || any(x < lo) || any(x != round(x)) || (single && length(x) != 1L)) stop(msg, call. = FALSE)
treatment_values <- function(x, name) {
    v <- if (is.factor(x)) factor(levels(droplevels(x)), levels(x)) else sort(unique(x)); if (is.character(x)) v <- factor(sort(unique(x)))
    if (length(v) != 2L) stop(sprintf("the treatment '%s' must have two values", name), call. = FALSE)
    if (is.numeric(v) && !all(v == 0:1)) stop(sprintf("the treatment '%s' must be 0 or 1, logical, or a factor with two levels", name), call. = FALSE)
    v
}

# Data frame for a design with one grouping factor. A unit j of the units that are assigned receives the treatment if
# floor(j a) > floor((j - 1) a) for the allocation a, which spreads the treated units evenly.
make_design <- function(plan, groups, per_group) {
    size <- rep_len(per_group, groups); g <- rep.int(seq_len(groups), size); d <- data.frame(factor(g)); names(d) <- plan$group
    if (!is.null(plan$treatment)) { a <- plan$allocation; on <- function(j) floor(j * a + 1e-9) > floor((j - 1) * a + 1e-9)
        d[[plan$treatment]] <- plan$values[1L + (if (plan$assigned == "observation") on(seq_along(g)) else on(g))] }
    d
}
# A response that the family accepts. Its values do not matter.
placeholder_response <- function(family, n, extra) {
    if (family$family == "cumulative") { k <- length(extra) + 1L; return(factor(rep_len(seq_len(k), n), levels = seq_len(k), ordered = TRUE)) }
    v <- switch(family$family, beta = c(0.3, 0.6), ordbeta = c(0.5, if ("lower" %in% names(extra)) 0, if ("upper" %in% names(extra)) 1), Gamma = , inverse.gaussian = , lognormal = , truncated_poisson = , truncated_nbinom1 = , truncated_nbinom2 = 1:2, 0:1)
    rep_len(v, n)
}

# ---- parameters of the planned study ------------------------------------------

# The study for one design and one set of parameters: the prepared model and an object with the true parameters, from which
# simulate() draws responses. `beta` replaces the coefficient that is tested, and `null` removes the effect.
realize <- function(plan, groups = plan$groups, per_group = plan$per_group, icc = plan$icc, beta = NULL, null = FALSE, setup = NULL) {
    fam <- plan$family; name <- fam$family; tab <- family_table[[name]]; extra <- plan$extra; fitted <- plan$fit
    cuts <- if (!is.null(extra$thresholds)) extra$thresholds else fitted$aux$cuts
    if (name == "cumulative" && (length(cuts) < 2L || is.unsorted(cuts, strictly = TRUE))) stop("an ordinal model needs at least two increasing 'thresholds' in 'extra'", call. = FALSE)
    if (name == "ordbeta" && (!length(cuts) || is.null(names(cuts)) || !all(names(cuts) %in% c("lower", "upper")))) stop("the ordbeta family needs 'thresholds' with the names 'lower' and 'upper' in 'extra'", call. = FALSE)
    if (is.null(setup)) {
        if (is.null(plan$data) && (is.null(groups) || is.null(per_group))) stop("the plan needs both 'groups' and 'per_group'", call. = FALSE)
        d <- if (is.null(plan$data)) make_design(plan, groups, per_group) else plan$data
        d[[as.character(plan$formula[[2L]])]] <- placeholder_response(fam, nrow(d), cuts)
        ctl <- if (is.null(plan$dots$control)) turboglmm_control() else plan$dots$control; ctl$setup_only <- TRUE
        setup <- suppressMessages(do.call(turboglmm, c(list(plan$formula, d, fam), plan$dots[setdiff(names(plan$dots), "control")], list(control = ctl)))); setup$control$setup_only <- NULL
        setup$call <- quote(turboglmm()); setup$data <- d
    }
    M <- setup$M; terms <- M$terms
    if (any(vapply(terms, is_smooth, TRUE))) stop("plan_study() is not available for models with smooth terms", call. = FALSE)
    if (any(vapply(terms, is_position, TRUE))) stop("plan_study() is not available for random effects at positions, such as exp(time | id)", call. = FALSE)
    if (length(drop <- setdiff(seq_along(M$xnames), M$ox$keep))) stop("the planned data cannot identify these coefficients: ", paste(M$xnames[drop], collapse = ", "), call. = FALSE)
    part <- vapply(terms, term_part, ""); simple <- length(terms) == 1L && terms[[1L]]$k == 1L && !terms[[1L]]$known && terms[[1L]]$names == "(Intercept)" && part[1L] == "cond"
    gaussian <- name == "gaussian" && fam$link == "identity"
    # dispersion and other parameters
    aux <- list(); known <- ncol(M$dp$X) == 0L
    if (isTRUE(tab$disp) && !known) {
        if (name == "gaussian") { if (!is.null(plan$dispersion)) stop("for a Gaussian response use 'residual_sd' or 'total_sd'", call. = FALSE); if (!is.null(plan$residual_sd) && !is.null(plan$total_sd)) stop("use either 'residual_sd' or 'total_sd'", call. = FALSE) }
        given <- if (name == "gaussian") plan$residual_sd^2 else plan$dispersion
        if (length(given) && ncol(M$dp$X) == 1L) aux$disp <- stats::setNames(log(given), colnames(M$dp$X)) else if (length(fitted$aux$disp)) aux$disp <- fitted$aux$disp
        else if (ncol(M$dp$X) > 1L) stop("a model for the dispersion with covariates requires a fitted model", call. = FALSE)
        else if (is.null(plan$total_sd)) stop(if (name == "gaussian") "a Gaussian response needs 'residual_sd' or 'total_sd'" else sprintf("the %s family needs a value for 'dispersion'; see ?turboglmm_families", name), call. = FALSE)
    }
    if (isTRUE(tab$shape)) { s <- extra$shape; aux$shape <- if (is.null(s)) fitted$aux$shape else if (name == "t") log(s) else stats::qlogis((s - 1) / 0.99); if (!length(aux$shape) || !is.finite(aux$shape)) stop(sprintf("the %s family needs a value for 'shape' in 'extra'", name), call. = FALSE) }
    if (length(cuts)) aux$cuts <- cuts
    if (!is.null(M$zi)) { z <- if (is.null(extra$zi)) fitted$aux$zi else extra$zi; nz <- colnames(M$zi$X); if (length(z) == 1L && length(nz) == 1L) names(z) <- nz; if (length(z) != length(nz) || !setequal(names(z), nz)) stop("the zero-inflation model needs its coefficients in 'zi' of 'extra': ", paste(nz, collapse = ", "), call. = FALSE); aux$zi <- z[nz] }
    # covariance matrices of the random effects
    if (!is.null(icc) && !simple) stop("'icc' is available for models whose only random effect is a random intercept; use 'sd'", call. = FALSE)
    Sigma <- if (!is.null(plan$sd)) given_covariances(plan$sd, terms) else if (is.null(icc)) fitted$Sigma else list(matrix(0, 1L, 1L, dimnames = rep(list("(Intercept)"), 2L)))
    if (is.null(Sigma)) stop("the variation between groups is needed: use 'sd' or 'icc'", call. = FALSE)
    if (length(Sigma) != length(terms)) stop("the fitted model has other random effects than the formula", call. = FALSE)
    names(Sigma) <- vapply(terms, `[[`, "", "name")
    if (name == "gaussian" && !known && !is.null(plan$total_sd)) {
        if (!simple || !gaussian) stop("'total_sd' is available for models whose only random effect is a random intercept; use 'residual_sd'", call. = FALSE)
        if (!is.null(icc)) Sigma[[1L]][] <- icc * plan$total_sd^2
        if (Sigma[[1L]][1L] >= plan$total_sd^2) stop("'total_sd' includes the variation between groups and must be larger than 'sd'", call. = FALSE)
        aux$disp <- stats::setNames(log(plan$total_sd^2 - Sigma[[1L]][1L]), colnames(M$dp$X))
    } else if (gaussian && !is.null(icc)) { if (known) stop("'icc' is not available with known residual variances; use 'sd'", call. = FALSE); Sigma[[1L]][] <- exp(aux$disp[[1L]]) * icc / (1 - icc) }

    obj <- structure(list(family = fam, frame = setup$frame, nobs = nrow(setup$frame), aux = aux, Sigma = Sigma, component = part, smooth = rep(FALSE, length(terms)), spec = setup$spec,
                          cache = list2env(list(ptr = "design", model = M), parent = emptyenv())), class = "turboglmm")
    # coefficients
    X <- M$fx$X; if (name == "cumulative") X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
    b <- stats::setNames(rep(NA_real_, ncol(X)), colnames(X)); k <- intersect(names(fitted$coefficients), names(b)); b[k] <- fitted$coefficients[k]
    if (length(bad <- setdiff(names(plan$coefficients), names(b)))) stop("no coefficient named '", bad[1L], "'; the names are ", paste(names(b), collapse = ", "), call. = FALSE)
    b[names(plan$coefficients)] <- plan$coefficients; b0 <- b
    tcol <- if (!is.null(plan$treatment)) treatment_column(M, plan)
    target <- if (plan$test %in% c("coefficient", "difference", "ratio", "oddsratio")) { if (is.null(tcol)) stop("without a 'treatment', 'test' must be the name of a coefficient: ", paste(setdiff(names(b), "(Intercept)"), collapse = ", "), call. = FALSE); tcol }
              else if (plan$test %in% names(b)) plan$test else stop("'test' must be \"coefficient\", \"difference\", \"ratio\", \"oddsratio\", or one of the coefficients ", paste(names(b), collapse = ", "), call. = FALSE)
    if (plan$test == "oddsratio" && !is_binomial(name)) stop("test = \"oddsratio\" needs a binary response", call. = FALSE)
    by_means <- !is.null(plan$means)
    if (by_means) {
        if (name == "cumulative") stop("for an ordinal response, state the effect in 'coefficients' and the 'thresholds' in 'extra'", call. = FALSE)
        if (!"(Intercept)" %in% names(b)) stop("'means' needs a model with an intercept", call. = FALSE)
        if (any(clash <- c("(Intercept)", tcol) %in% names(plan$coefficients))) stop("'means' determines the coefficient ", c("(Intercept)", tcol)[clash][1L], "; leave it out of 'coefficients'", call. = FALSE)
        if (target != tcol) stop("with 'means', the test must concern the treatment; use 'coefficients' to test '", target, "'", call. = FALSE)
        unit <- is_binomial(name) || name %in% c("beta", "ordbeta"); if (any(plan$means <= if (unit || !name %in% c("gaussian", "t")) 0 else -Inf) || unit && any(plan$means >= 1)) stop(if (unit) "'means' must lie strictly between 0 and 1" else "'means' must be positive", call. = FALSE)
        b[c("(Intercept)", tcol)] <- 0; single <- length(plan$means) == 1L
    } else single <- FALSE
    if (anyNA(b)) stop("'coefficients' needs values for: ", paste(names(b)[is.na(b)], collapse = ", "), call. = FALSE)
    arms <- if (!is.null(tcol) && name != "cumulative") lapply(1:2, function(a) arm_rows(plan, setup, M, a))
    if (!is.null(icc) && !gaussian) {
        if (is.null(arms) || length(arms[[1L]]$w) != 1L) stop("'icc' needs a design in which the treatment is the only covariate; use 'sd'", call. = FALSE)
        m0 <- if (by_means) plan$means[1L] else stop("with this link, 'icc' needs the 'means'; otherwise use 'sd'", call. = FALSE)
        Sigma[[1L]][] <- sd_from_icc(icc, m0, obj)^2; obj$Sigma <- Sigma
    }
    mean_of <- function(b, a) arm_mean(obj, arms[[a]], b)
    if (by_means) {
        b["(Intercept)"] <- solve_mean(function(v) mean_of(replace(b, "(Intercept)", v), 1L), plan$means[1L], fam)
        same <- solve_mean(function(v) mean_of(replace(b, tcol, v), 2L), plan$means[1L], fam)
        b[tcol] <- if (!is.null(beta)) beta else if (single) NA_real_ else solve_mean(function(v) mean_of(replace(b, tcol, v), 2L), plan$means[2L], fam)
        # With a random slope of the treatment, equal means and a coefficient of zero are different hypotheses.
        if (null) b[tcol] <- if (plan$test == "coefficient") 0 else same
    } else {
        if (!is.null(beta)) b[target] <- beta
        if (null) b[target] <- if (plan$test %in% c("difference", "ratio", "oddsratio") && !is.null(arms)) solve_mean(function(v) mean_of(replace(b, target, v), 2L), mean_of(b, 1L), fam) else 0
    }
    obj$coefficients <- b
    f <- M$factors; first <- which(vapply(f, function(z) any(vapply(terms[z$terms], function(t) t$name == plan$group[1L], TRUE)), TRUE))
    list(object = obj, setup = setup, target = target, tcol = tcol, arms = arms, simple = simple, beta = b[[target]], means = if (!is.null(arms) && !anyNA(b)) c(mean_of(b, 1L), mean_of(b, 2L)) else if (by_means) c(plan$means[1L], NA),
         icc = if (simple && !known) c(icc_of(obj, arms, 1L, b), icc_of(obj, arms, 2L, b)), groups = if (length(first)) f[[first[1L]]]$m else NA, n = obj$nobs, mean_of = mean_of)
}

given_covariances <- function(sd, terms) {
    nm <- vapply(terms, `[[`, "", "name")
    if (is.numeric(sd) && !is.matrix(sd) && length(terms) > 1L && !is.null(names(sd))) sd <- as.list(sd)
    if (!is.list(sd)) { if (length(terms) > 1L) stop("'sd' must be a list with one element for each random-effects term: ", paste(nm, collapse = ", "), call. = FALSE); sd <- list(sd) }
    if (length(sd) != length(terms)) stop(sprintf("'sd' has %d elements but the model has %d random-effects terms: %s", length(sd), length(terms), paste(nm, collapse = ", ")), call. = FALSE)
    if (!is.null(names(sd))) { if (!setequal(names(sd), nm)) stop("the names of 'sd' must be the grouping factors ", paste(nm, collapse = ", "), call. = FALSE); if (!anyDuplicated(nm)) sd <- sd[nm] }
    lapply(seq_along(terms), function(i) {
        s <- sd[[i]]; k <- if (terms[[i]]$known) 1L else terms[[i]]$k; lab <- if (terms[[i]]$known) "(Intercept)" else terms[[i]]$names
        if (!is.numeric(s) || anyNA(s)) stop("the elements of 'sd' must be numeric", call. = FALSE)
        if (is.matrix(s)) { if (!identical(dim(s), c(k, k)) || !isSymmetric(unname(s)) || min(eigen(s, TRUE, TRUE)$values) < -1e-10 * max(diag(s))) stop(sprintf("the covariance matrix for '%s' must be symmetric and positive semidefinite, with %d rows (%s)", nm[i], k, paste(lab, collapse = ", ")), call. = FALSE) }
        else { if (length(s) != k || any(s < 0)) stop(sprintf("'sd' needs %d nonnegative value%s for '%s' (%s)", k, if (k > 1L) "s" else "", nm[i], paste(lab, collapse = ", ")), call. = FALSE); s <- diag(s^2, k) }
        dimnames(s) <- list(lab, lab); s
    })
}

# The column of the design that carries the main effect of the treatment.
treatment_column <- function(M, plan) {
    lab <- attr(M$fx$terms, "term.labels"); k <- which(attr(M$fx$X, "assign") == match(plan$treatment, lab)); if (length(k) != 1L) stop("the formula needs the main effect of '", plan$treatment, "'", call. = FALSE)
    colnames(M$fx$X)[k]
}
# Distinct rows of the planned data when everybody is in one arm, with their frequencies `w`.
arm_rows <- function(plan, setup, M, a) {
    d <- setup$frame; d[[plan$treatment]] <- if (is.factor(d[[plan$treatment]])) factor(rep(as.character(plan$values[a]), nrow(d)), levels(d[[plan$treatment]])) else rep(if (is.factor(plan$values)) as.character(plan$values[a]) else plan$values[a], nrow(d))
    mm <- function(m) { f <- stats::model.frame(m$terms, d, xlev = m$xlev, na.action = stats::na.pass); X <- if (length(all.vars(m$terms))) stats::model.matrix(m$terms, f, contrasts.arg = m$contrasts) else m$X; o <- stats::model.offset(f); list(X = X, off = if (is.null(o)) rep(0, nrow(d)) else o) }
    fx <- mm(M$fx); dp <- mm(M$dp); dp$off <- rep_len(eval_offsets(M$dp, d), nrow(d)); zi <- if (!is.null(M$zi)) mm(M$zi)
    Z <- lapply(M$terms, function(t) if (t$known) matrix(1, nrow(d), 1L) else term_matrix(t, d, t$tt, t$xlev)$Z)
    all <- do.call(cbind, c(list(fx$X, fx$off, dp$X, dp$off, zi$X), Z)); key <- do.call(paste, c(as.data.frame(unname(all)), sep = "\r")); i <- which(!duplicated(key)); w <- tabulate(match(key, key[i]), length(i))
    sub <- function(m) m[i, , drop = FALSE]
    list(X = sub(fx$X), off = fx$off[i], Xd = sub(dp$X), offd = dp$off[i], Xz = if (!is.null(zi)) sub(zi$X), Z = lapply(Z, sub), w = w / sum(w))
}
# Mean of the response over the rows of one arm and over the random effects.
arm_mean <- function(obj, arm, b) {
    v <- function(p) { s <- numeric(length(arm$off)); for (i in which(obj$component == p)) s <- s + rowSums((arm$Z[[i]] %*% obj$Sigma[[i]]) * arm$Z[[i]]); sqrt(s) }
    eta <- arm$off + as.numeric(arm$X[, names(b), drop = FALSE] %*% b); s <- v("cond"); name <- obj$family$family
    if (obj$family$link == "identity" && name %in% c("gaussian", "t")) return(sum(arm$w * eta))
    phi <- exp(arm$offd + log_dispersion(arm$Xd, obj$aux$disp))
    gh <- normal_grid(); m <- 0; for (g in seq_along(gh$x)) m <- m + gh$w[g] * response_mean(name, obj$family$linkinv(eta + s * gh$x[g]), phi, obj$aux$cuts)
    if (!is.null(arm$Xz)) { lz <- as.numeric(arm$Xz[, names(obj$aux$zi), drop = FALSE] %*% obj$aux$zi); sz <- v("zi"); p <- 0; for (g in seq_along(gh$x)) p <- p + gh$w[g] * stats::plogis(-lz - sz * gh$x[g]); m <- m * p }
    sum(arm$w * m)
}
normal_grid <- function() { g <- gauss_hermite(61L); k <- g$weight > 1e-25; list(x = g$node[k], w = g$weight[k]) }
# The value v with f(v) = target, for an f that is monotone in v.
solve_mean <- function(f, target, family) {
    if (family$link == "identity") { a <- f(0); return((target - a) / (f(1) - a)) }
    g <- function(v) { x <- suppressWarnings(f(v) - target); if (is.finite(x)) x else 1e10 }
    s <- sign(g(1) - g(0)); if (s == 0) s <- sign(g(5) - g(-5)); lo <- hi <- family$linkfun(target); if (!is.finite(lo)) lo <- hi <- 0; h <- 1
    if (family$link %in% c("inverse", "1/mu^2")) { at <- lo; lo <- at / 2; hi <- at * 2; for (j in 1:60) if (s * g(lo) > 0) lo <- lo / 2 else break; for (j in 1:60) if (s * g(hi) < 0) hi <- hi * 2 else break }
    else { for (j in 1:60) if (s * g(lo) > 0) { lo <- lo - h; h <- h * 1.5 } else break; h <- 1; for (j in 1:60) if (s * g(hi) < 0) { hi <- hi + h; h <- h * 1.5 } else break }
    if (s * g(lo) > 0 || s * g(hi) < 0) stop("no value of the coefficients gives the requested means", call. = FALSE)
    if (lo == hi) lo else stats::uniroot(g, c(lo, hi), tol = 1e-12, maxiter = 1000L)$root
}

# Correlation between the responses of two members of a group: the variance of the conditional mean divided by the total
# variance. The conditional variance is a + b mu + c mu^2 for the families allowed here.
icc_families <- c("binomial", "poisson", "nbinom1", "nbinom2", "Gamma", "beta", "betabinomial")
icc_value <- function(eta, s, obj) {
    name <- obj$family$family; gh <- normal_grid(); mu <- obj$family$linkinv(eta + s * gh$x); phi <- if (is.null(obj$aux$disp)) 1 else exp(obj$aux$disp[[1L]])
    m <- sum(gh$w * mu); v <- sum(gh$w * (mu - m)^2); v / (v + sum(gh$w * response_var(name, mu, phi, NULL, 1, 1)))
}
icc_available <- function(obj) obj$family$family %in% icc_families && !"offset" %in% all.names(obj$spec$dispformula) && is.null(obj$aux$zi) && length(obj$aux$disp) < 2L
icc_of <- function(obj, arms, a, b) {
    if (obj$family$family == "gaussian" && obj$family$link == "identity") { v <- obj$Sigma[[1L]][1L]; return(if (length(obj$aux$disp) == 1L) v / (v + exp(obj$aux$disp[[1L]])) else NA) }
    if (!icc_available(obj) || is.null(arms) || length(arms[[a]]$w) != 1L || anyNA(b)) return(NA)
    icc_value(arms[[a]]$off + sum(arms[[a]]$X[, names(b)] * b), sqrt(obj$Sigma[[1L]][1L]), obj)
}
# The standard deviation of the random intercepts for a given correlation, with the mean held at m.
sd_from_icc <- function(icc, m, obj) {
    if (!icc_available(obj)) stop(sprintf("'icc' is not available for this model with the %s family; use 'sd'", obj$family$family), call. = FALSE)
    if (icc == 0) return(0)
    # The conditional variance contains the term c mu^2, which grows with the variance V of the conditional means, so the correlation stays below 1 / (1 + c).
    phi <- if (is.null(obj$aux$disp)) 1 else exp(obj$aux$disp[[1L]]); bound <- switch(obj$family$family, nbinom2 = phi / (1 + phi), Gamma = 1 / (1 + phi), 1)
    if (icc >= bound) stop(sprintf("an intraclass correlation of %g is not possible: with this dispersion the correlation is below %.3g for any variation between groups", icc, bound), call. = FALSE)
    gh <- normal_grid(); at <- function(s) icc_value(solve_mean(function(v) sum(gh$w * obj$family$linkinv(v + s * gh$x)), m, obj$family), s, obj)
    hi <- 0.5; top <- if (is_binomial(obj$family$family) || obj$family$family == "beta") 8 else 3 # the grid is accurate in this range
    while ((r <- at(hi)) < icc && hi < top) hi <- min(hi * 1.5, top)
    if (r < icc) stop(sprintf("an intraclass correlation of %g is not available: with this mean, a standard deviation of %.0f between groups on the scale of the link corresponds to a correlation of %.3g", icc, hi, r), call. = FALSE)
    stats::uniroot(function(s) at(s) - icc, c(0, hi), f.lower = -icc, f.upper = r - icc, tol = 1e-10)$root
}

# ---- simulation ----------------------------------------------------------------

# One simulated study: p-value, estimate, and width of the confidence interval. NA stands for a failed fit.
simulate_study <- function(study, plan, seed, level) {
    set.seed(seed); bad <- c(p = NA_real_, estimate = NA_real_, width = NA_real_)
    tryCatch(suppressMessages(suppressWarnings({
        o <- study$object; S <- study$setup; y <- simulate.turboglmm(o, 1L)[[1L]]; frame <- S$frame; frame[[1L]] <- y; M <- S$M
        if (o$family$family == "cumulative") M <- build_model(S$spec, frame)
        else {
            M$resp <- known_dispersion(make_response(y, NULL, o$family), M$dp); check_support(M$resp, o$family$family, !is.null(S$spec$ziformula)); M$data$family$bounds <- bounds_in(M$resp$y, o$family$family)
            for (v in c("y", "size", "wt")) M$data[[v]] <- M$resp[[v]][M$perm]
        }
        fit <- fit_model(M, S$spec, frame, S$call, S$formula, S$REML, S$nAGQ, NULL, S$control)
        if (!fit$fit$converged) bad
        else if (plan$test %in% c("difference", "ratio", "oddsratio")) {
            e <- average_effects(fit, plan$treatment, compare = plan$test, level = level); out <- c(e$p.value[1L], e$estimate[1L], e$conf.high[1L] - e$conf.low[1L]); names(out) <- names(bad); if (all(is.finite(out))) out else bad
        } else {
            b <- fit$coefficients; b <- b[!is.na(b)]; l <- matrix(as.numeric(names(b) == study$target), 1L); if (!any(l == 1)) stop("not estimated")
            se <- sqrt(as.numeric(l %*% vcov_ddf(fit, plan$ddf) %*% t(l))); df <- coef_df(fit, l, plan$ddf); est <- b[[study$target]]
            out <- c(p = 2 * stats::pt(-abs(est / se), df), estimate = est, width = 2 * stats::qt((1 + level) / 2, df) * se); if (all(is.finite(out))) out else bad
        }
    })), error = function(e) bad)
}
# Results of nsim studies, one column each. Every study has its own seed, so the results do not depend on the number of processes.
simulate_studies <- function(study, plan, nsim, seed, cores, level) {
    seeds <- with_seed(seed, sample.int(.Machine$integer.max, nsim))
    f <- function(i) vapply(i, function(j) simulate_study(study, plan, seeds[j], level), numeric(3L))
    prev <- set_threads_cpp(1L); on.exit(set_threads_cpp(prev))
    with_seed(1L, if (cores > 1L && .Platform$OS.type != "windows") {
        parts <- parallel::splitIndices(nsim, min(cores, nsim)); r <- parallel::mclapply(parts, f, mc.cores = cores)
        if (any(bad <- vapply(r, function(x) !is.matrix(x), TRUE))) { r[bad] <- lapply(parts[bad], f) }
        do.call(cbind, r)
    } else f(seq_len(nsim)))
}
exact_limits <- function(k, n) c(if (k == 0) 0 else stats::qbeta(0.025, k, n - k + 1), if (k == n) 1 else stats::qbeta(0.975, k + 1, n - k))
summarize_studies <- function(r, alpha) {
    n <- ncol(r); k <- sum(r["p", ] < alpha, na.rm = TRUE); w <- r["width", ][is.finite(r["width", ])]
    list(k = k, n = n, power = k / n, limits = exact_limits(k, n), failed = sum(is.na(r["p", ])), width = if (length(w)) stats::median(w) else NA_real_,
         # standard error of the logarithm of the median, from the order statistics
         width_se = if (length(w) > 20L) { q <- stats::quantile(w, 0.5 + c(-1, 1) * 0.5 / sqrt(length(w)), names = FALSE); log(q[2L] / q[1L]) / 2 } else NA_real_)
}

#' Power and sample size of a planned study
#'
#' Simulates studies from a plan, fits the planned model to each, and reports the proportion in which the null hypothesis of no effect is rejected. With `find`, the
#' function searches for the smallest detectable effect, the number of groups, the number of observations in each group, or the largest intraclass correlation at which the study reaches the target.
#'
#' The same design is also simulated without an effect. The proportion of rejections is then the false positive rate of the planned test,
#' which should be close to `alpha`. If it is larger, as can happen with few groups, the power is not meaningful.
#'
#' Fits that fail or do not converge count as studies without a rejection, and their number is reported. The median width of the confidence interval describes the expected precision.
#'
#' @section Searching for a design:
#' The search starts from the value in the plan and moves towards the target with small numbers of simulated studies. Then `nsim` studies are simulated at each of three values near the solution, and a probit curve
#' for the power is fitted to these results. The solution and its interval come from this curve. Finally, `nsim` new studies are simulated at the solution, and the
#' power in the output is the result of these. Numbers of groups and observations are rounded up, and the other quantities remain as they are in the plan.
#'
#' * `find = "effect"` returns the smallest detectable effect. If the plan contains `means`, it is reported as the mean with treatment, for the given mean without treatment. The argument `direction` specifies
#'   whether the mean increases or decreases. The two directions can differ, because risks of 0.1 below and above the reference are not equally easy to detect.
#' * `find = "groups"` and `find = "per_group"` return sample sizes. If whole groups are assigned, the power has a limit below 1 as the size of the groups increases, because the variation
#'   between groups remains. If the target exceeds this limit, the output says so and contains the limit. For tests of average effects the limit is that of the test of the coefficient, which is similar.
#' * `find = "icc"` returns the largest intraclass correlation for which the target is reached, when whole groups are assigned. For a Gaussian response the total variance is held constant.
#'
#' With `width`, the target is the median width of the confidence interval instead of the power. The width refers to the quantity in the argument `test` of [plan_study()].
#'
#' @section Null hypothesis:
#' If the treatment has a random slope and the link is nonlinear, a coefficient of zero and equal means are different hypotheses. The studies without an effect are
#' simulated under the hypothesis of the planned test.
#' @param object A plan from [plan_study()].
#' @param groups,per_group,icc Values that replace those of the plan. With several values, the power is computed for each combination, and `plot()` draws the power curves. These arguments are not available for plans with `data`, apart from `icc`.
#'   For groups of unequal size, `per_group` in this function multiplies the sizes in the plan so that they have this mean.
#' @param find Quantity to search for: `"effect"`, `"groups"`, `"per_group"`, or `"icc"`.
#' @param target Power to reach.
#' @param width Instead of `target`, the median width of the confidence interval to reach.
#' @param direction For `find = "effect"`: `"stated"` for the direction of the effect in the plan, `"decrease"`, `"increase"`, or `"both"`.
#' @param alpha Significance level of the two-sided test. The confidence level is `1 - alpha`.
#' @param nsim Number of simulated studies for each result. With 1,000 studies, the standard error of an estimated power of 0.8 is 0.013.
#' @param null If `TRUE`, the design is also simulated without an effect.
#' @param cores Number of processes (forking; not on Windows). The results do not depend on it.
#' @param seed Random seed. The default draws one from the current state of the random number generator.
#' @param ... Not used. For other objects, the arguments of [stats::power()], which has the same name and creates a link function.
#' @return A data frame of class `turboglmm_power` with the design, the power and its 95% confidence limits, the false positive rate, the median width of the confidence interval, and the number of failed fits. With `find`, the columns `mean.1` or `coefficient`, `groups`, `per_group`, and `icc` contain the solution. There are no rows if the target cannot be reached.
#' @seealso [plan_study()], and `vignette("planning-a-study")` for worked examples.
#' @examples
#' plan <- plan_study(infection ~ treated + (1 | clinic), family = binomial,
#'                    groups = 30, per_group = 25, treatment = "treated", assigned = "clinic",
#'                    means = c(0.30, 0.18), icc = 0.03)
#' power(plan, groups = c(20, 40), nsim = 100, seed = 1)
#' \donttest{
#' power(plan, find = "groups", target = 0.9, nsim = 200, seed = 1)
#' power(plan, find = "effect", target = 0.8, nsim = 200, seed = 1)
#' }
#' @name power
#' @aliases power.turboglmm_plan
#' @export
power <- function(object, ...) { if (missing(object)) return(stats::power(...)); UseMethod("power") }
#' @export
power.default <- function(object, ...) if (is.numeric(object)) stats::power(object, ...) else stop("power() needs a plan from plan_study()", call. = FALSE)
#' @export
power.turboglmm <- function(object, ...) stop("power() needs a plan. Use plan_study() with this model and with the effect of interest in 'means' or 'coefficients'; the power for the estimated effect only restates its p-value", call. = FALSE)

#' @rdname power
#' @export
power.turboglmm_plan <- function(object, groups = NULL, per_group = NULL, icc = NULL, find = NULL, target = 0.8, width = NULL, direction = c("stated", "decrease", "increase", "both"),
                                 alpha = 0.05, nsim = 1000L, null = TRUE, cores = 1L, seed = NULL, ...) {
    if (length(list(...))) stop("unused argument: ", paste(names(list(...)), collapse = ", "), call. = FALSE)
    plan <- object; direction <- match.arg(direction); inside <- function(x) is.numeric(x) && length(x) == 1L && isTRUE(x > 0 && x < 1)
    if (!inside(alpha) || !inside(target)) stop("'alpha' and 'target' must be numbers between 0 and 1", call. = FALSE)
    if (target <= alpha) stop("'target' must be larger than 'alpha'", call. = FALSE)
    if (!is.numeric(nsim) || length(nsim) != 1L || is.na(nsim) || nsim < 20) stop("'nsim' must be at least 20", call. = FALSE)
    if (!is.null(width) && (!is.numeric(width) || length(width) != 1L || is.na(width) || width <= 0)) stop("'width' must be a positive number", call. = FALSE)
    nsim <- as.integer(nsim); if (is.null(seed)) seed <- sample.int(1e9L, 1L)
    if (!is.null(plan$data) && (!is.null(groups) || !is.null(per_group))) stop("the design of this plan is given by 'data'; change the data to study other sample sizes", call. = FALSE)
    if (!is.null(groups)) check_size(groups, 2, "'groups' must contain whole numbers of at least 2", FALSE)
    if (!is.null(per_group)) check_size(per_group, 1, "'per_group' must contain whole numbers of at least 1", FALSE)
    if (!is.null(icc) && (!is.numeric(icc) || anyNA(icc) || any(icc < 0 | icc >= 1))) stop("'icc' must contain numbers from 0 to 1", call. = FALSE)
    if (!is.null(find)) {
        find <- match.arg(find, c("effect", "groups", "per_group", "icc"))
        if (max(length(groups), length(per_group), length(icc)) > 1L) stop("with 'find', the other quantities must have single values", call. = FALSE)
        if (!is.null(get(if (find == "effect") "find" else find)) && find != "effect") stop(sprintf("'%s' is the quantity to find; leave out its value", find), call. = FALSE)
        plan <- set_design(plan, groups, per_group, icc)
        dirs <- if (find != "effect" || direction == "stated") "stated" else if (direction == "both") c("decrease", "increase") else direction
        r <- lapply(seq_along(dirs), function(i) find_design(plan, find, target, width, dirs[i], alpha, nsim, null, cores, seed + 1000L * (i - 1L)))
        out <- do.call(rbind, lapply(r, `[[`, "table")); if (is.null(out)) out <- data.frame()
        return(structure(out, plan = plan, alpha = alpha, nsim = nsim, seed = seed, null = null, find = find, target = target, width = width, solutions = lapply(r, `[[`, "solution"), class = c("turboglmm_power", "data.frame")))
    }
    grid <- expand.grid(per_group = if (is.null(per_group)) NA else per_group, icc = if (is.null(icc)) NA else icc, groups = if (is.null(groups)) NA else groups, KEEP.OUT.ATTRS = FALSE)
    if (length(plan$means) == 1L) stop("the plan needs the mean with treatment; with one mean, only find = \"effect\" is available", call. = FALSE)
    rows <- lapply(seq_len(nrow(grid)), function(i) { v <- function(k) if (is.na(grid[[k]][i])) NULL else grid[[k]][i]
        p <- set_design(plan, v("groups"), v("per_group"), v("icc")); design_row(p, realize(p), alpha, nsim, null, cores, seed + 10L * i) })
    structure(do.call(rbind, rows), plan = plan, alpha = alpha, nsim = nsim, seed = seed, null = null, varied = c("groups", "per_group", "icc")[c(length(groups), length(per_group), length(icc)) > 1L], class = c("turboglmm_power", "data.frame"))
}

set_design <- function(plan, groups = NULL, per_group = NULL, icc = NULL) {
    if (!is.null(groups)) plan$groups <- groups
    if (!is.null(per_group)) plan$per_group <- if (length(plan$per_group) > 1L) pmax(1, round(plan$per_group * per_group / mean(plan$per_group))) else per_group
    if (!is.null(icc)) { # the total variance of a Gaussian response stays the same
        if (plan$family$family == "gaussian" && is.null(plan$total_sd)) { s <- plan$study$object; if (length(s$aux$disp) == 1L && length(s$Sigma) == 1L) plan$total_sd <- sqrt(s$Sigma[[1L]][1L] + exp(s$aux$disp[[1L]])); plan$residual_sd <- NULL }
        plan$icc <- icc; plan$sd <- NULL }
    plan
}
# One row of the table: the design, its power, and its false positive rate.
design_row <- function(plan, study, alpha, nsim, null, cores, seed) {
    r <- summarize_studies(simulate_studies(study, plan, nsim, seed, cores, 1 - alpha), alpha)
    out <- data.frame(groups = study$groups, per_group = if (is.null(plan$data)) mean(rep_len(plan$per_group, plan$groups)) else study$n / study$groups)
    if (!is.null(study$icc) && !is.na(study$icc[1L])) out$icc <- study$icc[1L]
    if (!is.null(study$means)) { out$mean.0 <- study$means[1L]; out$mean.1 <- study$means[2L] }
    out$coefficient <- study$beta; out$power <- r$power; out$conf.low <- r$limits[1L]; out$conf.high <- r$limits[2L]
    if (null) {
        s0 <- realize_null(plan, study)
        r0 <- summarize_studies(simulate_studies(s0, plan, nsim, seed + 5L, cores, 1 - alpha), alpha); out$false.positive <- r0$power; out$fp.low <- r0$limits[1L]; out$fp.high <- r0$limits[2L]
    }
    out$width <- r$width; out$failed <- r$failed + if (null) r0$failed else 0L; out
}
realize_null <- function(plan, study) realize(plan, null = TRUE, setup = study$setup)

# ---- search -------------------------------------------------------------------

# Power in the limit of very large groups. The linear predictors of the groups are then known without error, and the planned
# test becomes a t test for G normal values. Maximum likelihood divides the sum of squares by G instead of the degrees of
# freedom, which enlarges the test statistic. Returns NULL if the power tends to 1.
size_limit <- function(plan, study, alpha) {
    o <- study$object; t <- study$setup$M$terms; if (length(t) != 1L || is.null(study$tcol)) return(NULL)
    G <- plan$groups; by_group <- plan$assigned != "observation"; S <- o$Sigma[[1L]]
    if (by_group) { g1 <- sum(tapply(study$setup$M$fx$X[, study$tcol], as.integer(t[[1L]]$f), `[`, 1L) == 1); s <- sqrt(S["(Intercept)", "(Intercept)"]); se <- s * sqrt(1 / g1 + 1 / (G - g1)); nu <- G - 2 }
    else { if (!study$tcol %in% rownames(S)) return(NULL); s <- sqrt(S[study$tcol, study$tcol]); se <- s / sqrt(G); nu <- G - 1 }
    if (!(se > 0)) return(NULL)
    ml <- if (study$setup$REML) 1 else sqrt(nu / G)  # estimated standard error relative to the usual one
    ddf <- plan$ddf; if (ddf == "auto") ddf <- if (o$family$family == "gaussian" && o$family$link == "identity") "satterthwaite" else "between-within"
    q <- stats::qt(1 - alpha / 2, switch(ddf, asymptotic = Inf, "between-within" = G - 2, nu)); ncp <- abs(study$beta) / se; cut <- q * ml
    list(power = stats::pt(cut, nu, ncp, lower.tail = FALSE) + stats::pt(-cut, nu, ncp), width = 2 * q * ml * se * sqrt(stats::qchisq(0.5, nu) / nu))
}

# The scale on which the search moves. The estimate divided by its standard error is nearly proportional to it: with the
# usual design effect 1 + (m - 1) r for groups of size m that are assigned as a whole, and without it otherwise.
search_scale <- function(find, r, by_group, m) {
    if (find == "effect") return(list(to = abs, from = identity))
    if (find == "groups") return(list(to = sqrt, from = function(t) t^2))
    if (find == "per_group") return(if (by_group && r > 0) list(to = function(x) 1 / sqrt(r + (1 - r) / x), from = function(t) ifelse(t^2 * r >= 1, Inf, (1 - r) / (1 / t^2 - r))) else list(to = sqrt, from = function(t) t^2))
    list(to = function(x) 1 / sqrt(1 + (m - 1) * x), from = function(t) (1 / t^2 - 1) / (m - 1))
}

find_design <- function(plan, find, target, width, direction, alpha, nsim, null, cores, seed) {
    by_width <- !is.null(width); integer <- find %in% c("groups", "per_group"); means <- !is.null(plan$means)
    if (by_width && find == "effect") stop("the width of the confidence interval does not determine an effect; use 'target'", call. = FALSE)
    if (find %in% c("groups", "per_group") && !is.null(plan$data)) stop("the design of this plan is given by 'data'. A search over sample sizes needs 'groups' and 'per_group'; with 'data', compute the power for each candidate design", call. = FALSE)
    if (find == "icc" && !identical(plan$assigned %in% plan$group, TRUE)) stop("find = \"icc\" is available when whole groups are assigned; otherwise a larger correlation does not reduce the power for the effect of the treatment", call. = FALSE)
    if (find != "effect" && length(plan$means) == 1L) stop("the plan needs the mean with treatment", call. = FALSE)
    if (find == "groups" && is.null(plan$groups)) plan$groups <- 20
    if (find == "per_group" && is.null(plan$per_group)) plan$per_group <- 20
    if (is.null(plan$data) && (is.null(plan$groups) || is.null(plan$per_group))) stop("the plan needs a value of '", if (is.null(plan$groups)) "groups" else "per_group", "'", call. = FALSE)
    base <- realize(plan, groups = plan$groups, per_group = plan$per_group); z <- stats::qnorm(1 - alpha / 2); goal <- stats::qnorm(target) + z; count <- 0L
    if (find == "icc" && (!base$simple || is.na(base$icc[1L]))) stop("find = \"icc\" is available for models whose only random effect is a random intercept", call. = FALSE)
    if (find != "effect" && !by_width && isTRUE(abs(base$beta) < 1e-10)) stop("the plan has no effect, so the power does not depend on the design; give two different 'means'", call. = FALSE)
    by_group <- identical(plan$assigned %in% plan$group, TRUE); m <- if (is.null(plan$data)) mean(rep_len(plan$per_group, plan$groups)) else base$n / base$groups
    r <- if (!is.null(base$icc) && !is.na(base$icc[1L])) base$icc[1L] else 0.05; scale <- search_scale(find, r, by_group, m)
    # the study at a value x, and the range of x
    if (find == "effect") {
        sgn <- switch(direction, decrease = -1, increase = 1, { if (is.na(base$beta) || abs(base$beta) < 1e-10) stop("the plan has no effect whose direction could be used; set direction to \"decrease\", \"increase\", or \"both\"", call. = FALSE); sign(base$beta) })
        if (means && plan$family$link %in% c("inverse", "1/mu^2") && direction != "stated") sgn <- -sgn # a larger coefficient decreases the mean
        at <- function(x) realize(plan, beta = sgn * x, setup = base$setup)
        top <- Inf
        if (means && !plan$family$link %in% c("identity", "inverse", "1/mu^2")) { unit <- is_binomial(plan$family$family) || plan$family$family %in% c("beta", "ordbeta"); m0 <- plan$means[1L]
            end <- if (sgn < 0) 1e-3 * m0 else if (unit) 1 - 1e-3 * (1 - m0) else 100 * m0; b <- base$object$coefficients; top <- abs(solve_mean(function(v) base$mean_of(replace(b, base$tcol, v), 2L), end, plan$family)) }
        s0 <- summarize_studies(simulate_studies(realize(plan, null = TRUE, setup = base$setup), set_test(plan), 100L, seed + 1L, cores, 1 - alpha), alpha); if (is.na(s0$width)) stop("the planned model could not be fitted to the simulated data", call. = FALSE)
        x <- min(goal * s0$width / (2 * z), top / 1.5); lo <- 0
    } else if (find == "icc") { at <- function(x) realize(set_design(plan, icc = x), setup = base$setup); x <- max(r, 0.001); lo <- 0; top <- 0.95 }
    else {
        at <- function(x) if (find == "groups") realize(set_design(plan, groups = x)) else realize(set_design(plan, per_group = x))
        x <- if (find == "groups") plan$groups else m; lo <- if (find == "groups") 4 else 2; top <- max(lo, floor(2e5 / if (find == "groups") m else plan$groups))
        if (find == "groups") { a <- min(plan$allocation, 1 - plan$allocation); if (by_group) lo <- max(lo, ceiling(2 / a)) }
        x <- max(x, lo)
    }
    top_t <- if (find == "icc") scale$to(0) else scale$to(top); low_t <- if (find == "icc") scale$to(top) else scale$to(lo)
    limit <- if (find == "per_group") size_limit(plan, base, alpha)
    test <- if (plan$test %in% c("difference", "ratio", "oddsratio")) "approximately " else ""
    none <- function(text, value, p = NULL) list(solution = list(reached = FALSE, text = text, limit = value), table = p)
    if (!is.null(limit) && !by_width && limit$power < target) return(none(sprintf("The power cannot reach %g with %d groups, whatever the number of observations in each group. Its limit is %s%.3f.", target, as.integer(plan$groups), test, limit$power), limit$power))
    if (!is.null(limit) && by_width && !nzchar(test) && limit$width > width) return(none(sprintf("The width of the confidence interval cannot be reduced to %g with %d groups, whatever the number of observations in each group. Its limit is %.4g.", width, as.integer(plan$groups), limit$width), limit$width))
    run <- function(x, n) { count <<- count + 1L; summarize_studies(simulate_studies(at(x), plan, n, seed + 20L + count, cores, 1 - alpha), alpha) }
    fix <- function(x) { x <- min(max(x, if (find == "icc") 0 else lo), top); if (integer) max(round(x), lo) else x }
    n1 <- as.integer(max(100, min(200, nsim)))
    # approach the target with small numbers of studies
    x <- fix(x); seen <- numeric(); edge <- 0L
    for (step in 1:12) {
        r1 <- run(x, n1); seen <- c(seen, x); t <- scale$to(x)
        ratio <- if (by_width) r1$width / width else goal / max(stats::qnorm((r1$k + 0.5) / (r1$n + 1)) + z, 0.25)
        if (!is.finite(ratio)) ratio <- 2
        done <- if (by_width) abs(log(ratio)) < 0.05 else abs(r1$power - target) < 0.08
        if (done) break
        tn <- t * min(max(ratio, 0.4), 2.5); if (tn >= top_t && t >= top_t * (1 - 1e-9)) { edge <- 1L; break }; if (tn <= low_t && t <= low_t * (1 + 1e-9)) { edge <- -1L; break }
        xn <- fix(scale$from(min(max(tn, low_t), top_t))); if (integer && xn == x) xn <- fix(x + sign(ratio - 1)); if (integer && xn %in% seen) { x <- xn; break }
        x <- xn
    }
    what <- c(effect = "effect", groups = "number of groups", per_group = "number of observations in each group", icc = "intraclass correlation")[[find]]
    reached <- function(r) if (by_width) isTRUE(r$width <= width) else r$power >= target
    if (edge != 0L) {
        full <- design_row(set_value(plan, find, x), at(x), alpha, nsim, null, cores, seed + 500L); ok <- if (by_width) full$width <= width else full$power >= target
        if (edge > 0L && !ok) return(none(switch(find, effect = sprintf("The power does not reach %g for any effect in this direction. It is %.3f for a mean of %.3g with treatment.", target, full$power, full$mean.1),
            icc = sprintf("The %s is not reached for any intraclass correlation. %s without correlation within groups.", if (by_width) "target width" else "target power", if (by_width) sprintf("The width is %.4g", full$width) else sprintf("The power is %.3f", full$power)),
            sprintf("The target is not reached with a %s of up to %s, the largest value in the search. %s there.", what, format(top, big.mark = ","), if (by_width) sprintf("The width is %.4g", full$width) else sprintf("The power is %.3f", full$power))), if (by_width) full$width else full$power, full))
        if (edge < 0L && ok) return(list(solution = list(reached = TRUE, value = x, limits = c(NA, NA), text = sprintf("The target is reached at the %s value in the search.", if (find == "icc") "largest" else "smallest")), table = full))
    }
    # three values near the solution, and a curve through the results
    t0 <- scale$to(x); if (!by_width) t0 <- t0 * min(max(goal / max(stats::qnorm((r1$k + 0.5) / (r1$n + 1)) + z, 0.25), 0.8), 1.25)
    xs <- vapply(c(0.88, 1, 1.12), function(a) fix(scale$from(min(max(t0 * a, low_t), top_t))), 0); if (integer) { xs[2L] <- max(xs[2L], xs[1L] + 1); xs[3L] <- max(xs[3L], xs[2L] + 1) }
    xs <- unique(pmin(xs, top)); rs <- lapply(xs, run, n = nsim); ts <- scale$to(xs)
    if (by_width) { y <- 1 / vapply(rs, `[[`, 0, "width"); se <- y * vapply(rs, `[[`, 0, "width_se"); f <- line_fit(ts, y, 1 / se^2); aim <- 1 / width }
    else { k <- vapply(rs, `[[`, 0L, "k"); f <- if (length(xs) > 1L) suppressWarnings(stats::glm(cbind(k, nsim - k) ~ ts, family = stats::binomial("probit"))); f <- if (!is.null(f)) list(b = stats::coef(f), V = summary(f)$cov.unscaled); aim <- stats::qnorm(target) }
    if (is.null(f) || !isTRUE(f$b[2L] > 0)) stop("the search did not find a relation between the power and the ", what, "; use a larger 'nsim'", call. = FALSE)
    ts <- unname((aim - f$b[1L]) / f$b[2L]); g <- c(1, ts); se <- sqrt(sum(g * (f$V %*% g))) / f$b[[2L]]
    back <- function(t) scale$from(min(max(t, low_t), top_t)); sol <- back(ts); ends <- sort(c(back(ts - 1.96 * se), back(ts + 1.96 * se)))
    value <- if (integer) fix(ceiling(sol - 1e-6)) else fix(sol)
    st <- at(value); full <- design_row(set_value(plan, find, value), st, alpha, nsim, null, cores, seed + 500L)
    if (find == "effect") { full$coefficient <- st$beta; value <- sgn * value; ends <- sort(sgn * ends); if (means) { mb <- function(v) base$mean_of(replace(st$object$coefficients, st$tcol, v), 2L); value <- mb(value); ends <- sort(vapply(ends, mb, 0)) } }
    list(solution = list(reached = TRUE, value = value, limits = ends, text = NULL), table = full)
}
set_value <- function(plan, find, x) switch(find, groups = set_design(plan, groups = x), per_group = set_design(plan, per_group = x), icc = set_design(plan, icc = x), plan)
# The first guess for the effect uses the standard error of the coefficient, whatever the planned test.
set_test <- function(plan) { if (plan$test %in% c("difference", "ratio", "oddsratio")) plan$test <- "coefficient"; plan }
# Weighted least squares line with known variances 1 / w.
line_fit <- function(x, y, w) { if (length(x) < 2L || any(!is.finite(c(y, w)))) return(NULL); X <- cbind(1, x); V <- solve(crossprod(X, w * X)); list(b = as.numeric(V %*% crossprod(X, w * y)), V = V) }

# ---- output -------------------------------------------------------------------

#' @export
print.turboglmm_plan <- function(x, digits = 3L, ...) {
    s <- x$study; o <- s$object; f <- function(v) format(signif(v, digits), trim = TRUE); name <- o$family$family; g <- x$group[1L]; cat("Planned study\n\nModel:  ", deparse1(x$formula), "\nFamily: ", name, " (", o$family$link, " link)\n", sep = "")
    if (is.null(x$data)) {
        m <- x$per_group; cat("Design: ", if (is.null(x$groups)) "number of groups not given" else sprintf("%d levels of '%s'", as.integer(x$groups), g), if (is.null(m)) ", number of observations per level not given" else if (length(m) == 1L) sprintf(", %d observation%s each", as.integer(m), if (m > 1) "s" else "") else sprintf(", %d to %d observations each", as.integer(min(m)), as.integer(max(m))),
            if (!is.null(m) && !is.null(x$groups)) sprintf(" (%s in total)", format(s$n, big.mark = ",")), "\n", sep = "")
    } else { n <- vapply(x$group, function(v) length(unique(x$data[[v]])), 1L); cat("Design: ", format(s$n, big.mark = ","), " observations; levels: ", paste(names(n), n, collapse = ", "), "\n", sep = "") }
    if (!is.null(x$treatment)) cat("        '", x$treatment, "' is assigned to ", if (x$assigned == "observation") "single observations" else sprintf("whole levels of '%s'", x$assigned), if (is.null(x$data)) sprintf(", %g%% treated", 100 * x$allocation), "\n", sep = "")
    known <- !is.null(x$groups) && !is.null(x$per_group) || !is.null(x$data)
    if (!is.null(s$means)) { cat("\nMean of the response: ", f(s$means[1L]), " without treatment", sep = ""); if (!is.na(s$means[2L])) cat(", ", f(s$means[2L]), " with treatment", sep = ""); cat("\n") } else cat("\n")
    if (!is.na(s$beta)) cat("Coefficient of ", s$target, ": ", f(s$beta), if (o$family$link != "identity") sprintf(" (%s scale)", o$family$link), "\n", sep = "")
    for (i in seq_along(o$Sigma)) { sd <- sqrt(diag(o$Sigma[[i]])); cat("Standard deviation between levels of '", names(o$Sigma)[i], "': ", paste(if (length(sd) > 1L) paste0(names(sd), " "), f(sd), sep = "", collapse = ", "), "\n", sep = "") }
    if (!is.null(s$icc) && !is.na(s$icc[1L])) cat("Intraclass correlation of the response: ", f(s$icc[1L]), if (o$family$link != "identity" && isTRUE(abs(s$icc[2L] - s$icc[1L]) > 1e-8)) sprintf(" without and %s with treatment", f(s$icc[2L])), "\n", sep = "")
    if (s$simple && !is.null(s$arms) && !anyNA(s$object$coefficients) && all(vapply(s$arms, function(a) length(a$w) == 1L, TRUE)) && is.null(o$aux$zi)) {
        r <- vapply(s$arms, function(a) sort(o$family$linkinv(a$off + sum(a$X[, names(o$coefficients)] * o$coefficients) + c(-1, 1) * stats::qnorm(0.975) * sqrt(o$Sigma[[1L]][1L]))), numeric(2L))
        cat("Range of the means of 95% of the levels: ", f(r[1L, 1L]), " to ", f(r[2L, 1L]), " without and ", f(r[1L, 2L]), " to ", f(r[2L, 2L]), " with treatment\n", sep = "") }
    if (length(o$aux$disp) == 1L) cat(if (name == "gaussian") "Residual standard deviation: " else "Dispersion parameter: ", f(if (name == "gaussian") exp(o$aux$disp[[1L]] / 2) else exp(o$aux$disp[[1L]])), "\n", sep = "")
    cat("Test:   ", switch(x$test, difference = "difference of the average means", ratio = "ratio of the average means", oddsratio = "odds ratio of the average probabilities", paste("coefficient of", s$target)), "\n", sep = "")
    if (!known) cat("\nThe standard design used for these values has 20 groups or 20 observations per group where the number is not given.\n")
    invisible(x)
}

#' @export
print.turboglmm_power <- function(x, digits = 3L, ...) {
    if (nrow(as.data.frame(x)) && !all(c("groups", "per_group", "power", "conf.low", "conf.high", "width", "failed") %in% names(x))) { # some of the columns were selected
        d <- as.data.frame(x); class(d) <- "data.frame"; print(d, digits = digits, ...); return(invisible(x)) }
    plan <- attr(x, "plan"); alpha <- attr(x, "alpha"); find <- attr(x, "find"); f <- function(v) format(signif(v, digits), trim = TRUE)
    say <- function(...) cat(strwrap(paste0(...), 80L), sep = "\n")
    cat("Power of a planned study\n", deparse1(plan$formula), ", ", plan$family$family, "\n", sep = ""); level <- sprintf("%g%%", 100 * (1 - alpha))
    if (!is.null(find)) {
        w <- attr(x, "width"); cat("\nTarget: ", if (is.null(w)) sprintf("power %g", attr(x, "target")) else sprintf("median width %g of the %s confidence interval", w, level), "\n", sep = "")
        lab <- switch(find, effect = if (!is.null(plan$means)) "Smallest detectable effect: a mean with treatment of" else paste("Smallest detectable coefficient of", plan$study$target), groups = "Number of groups", per_group = "Observations in each group", icc = "Largest intraclass correlation")
        for (s in attr(x, "solutions")) {
            if (!s$reached) say(s$text)
            else { v <- if (find %in% c("groups", "per_group")) format(ceiling(s$value), big.mark = ",") else f(s$value)
                say(lab, if (find == "effect" && !is.null(plan$means)) " " else ": ", v, if (find == "effect" && !is.null(plan$means)) sprintf(", compared with %s without treatment", f(plan$means[1L])), if (!anyNA(s$limits)) sprintf(" (simulation interval %s to %s)", f(s$limits[1L]), f(s$limits[2L]))); if (!is.null(s$text)) say(s$text) }
        }
        if (!is.null(x) && nrow(as.data.frame(x))) cat("\nNew simulations at ", if (nrow(x) > 1L) "these values" else "this value", ":\n", sep = "") else { return(invisible(x)) }
    } else cat("\n")
    d <- as.data.frame(x); class(d) <- "data.frame"; ci <- function(a, b) sprintf("%.2f to %.2f", a, b); out <- data.frame(groups = d$groups, per_group = f(d$per_group), check.names = FALSE)
    if (identical(find, "icc") || "icc" %in% attr(x, "varied")) out$icc <- f(d$icc)
    if (identical(find, "effect") && !is.null(d$mean.1)) out$treated <- f(d$mean.1)
    out$power <- sprintf("%.3f", d$power); out[["95% interval"]] <- ci(d$conf.low, d$conf.high)
    if (!is.null(d$false.positive)) { out$false_positive <- sprintf("%.3f", d$false.positive); out[["95% interval "]] <- ci(d$fp.low, d$fp.high) }
    out$CI_width <- f(d$width); print(out, row.names = FALSE, right = TRUE)
    cat("\n"); say(format(attr(x, "nsim"), big.mark = ","), " simulated studies with the effect", if (attr(x, "null")) " and without it (false_positive)", "; two-sided test at the ", 100 * alpha, "% level")
    say("CI_width: median width of the ", level, " confidence interval for the ", switch(plan$test, difference = "difference of the average means", ratio = "ratio of the average means", oddsratio = "odds ratio", "coefficient"))
    n <- attr(x, "nsim") * if (attr(x, "null")) 2 else 1; if (any(d$failed > 0)) cat("Failed fits, counted as no rejection: ", paste(d$failed, collapse = ", "), " of ", format(n, big.mark = ","), "\n", sep = "")
    if (!is.null(d$false.positive) && any(bad <- d$fp.low > alpha)) say(sprintf("Note: the planned test rejects a true null hypothesis more often than %g%% of the time in %s, so the power is overstated.", 100 * alpha, if (nrow(d) > 1L) "some of these designs" else "this design"))
    invisible(x)
}

#' @rdname power
#' @param x Result of `power()` for several designs.
#' @param xlab,ylab,ylim Labels and limits of the axes.
#' @export
plot.turboglmm_power <- function(x, xlab = NULL, ylab = "Power", ylim = c(0, 1), ...) {
    v <- attr(x, "varied"); if (!length(v)) stop("a power curve needs power() with several values of 'groups', 'per_group', or 'icc'", call. = FALSE)
    d <- as.data.frame(x); class(d) <- "data.frame"; lab <- c(groups = "Number of groups", per_group = "Observations in each group", icc = "Intraclass correlation"); by <- setdiff(v, v[1L])
    if (length(by) > 1L) stop("plot() is available for at most two varying quantities", call. = FALSE)
    key <- if (length(by)) factor(d[[by]]) else factor(rep("all", nrow(d))); col <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000"); col <- rep_len(col, nlevels(key)); pch <- rep_len(c(16, 17, 15, 18, 8, 4, 1), nlevels(key))
    graphics::plot(range(d[[v[1L]]]), ylim, type = "n", xlab = if (is.null(xlab)) lab[[v[1L]]] else xlab, ylab = ylab, las = 1, bty = "l", ...); graphics::abline(h = c(attr(x, "alpha"), 0.8), col = "grey80", lty = 2)
    for (i in seq_len(nlevels(key))) { e <- d[key == levels(key)[i], ]; e <- e[order(e[[v[1L]]]), ]; a <- e[[v[1L]]]; graphics::segments(a, e$conf.low, a, e$conf.high, col = col[i]); graphics::lines(a, e$power, type = "b", pch = pch[i], col = col[i], lwd = 2)
        if (!is.null(e$false.positive)) graphics::lines(a, e$false.positive, type = "b", pch = pch[i], col = col[i], lty = 3, cex = 0.7) }
    if (length(by)) graphics::legend("bottom", inset = c(0, 1.01), xpd = TRUE, horiz = TRUE, legend = levels(key), col = col, pch = pch, lwd = 2, bty = "n", title = lab[[by]], cex = 0.9)
    invisible(x)
}
