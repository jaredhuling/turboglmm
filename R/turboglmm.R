#' Fit a generalized linear mixed model
#'
#' Fits generalized linear mixed models by maximum likelihood or restricted
#' maximum likelihood. The integral over the random effects is approximated by
#' the Laplace approximation or by adaptive Gauss-Hermite quadrature.
#' @section Random effects:
#' Random effects are specified as in lme4: `(1 | g)` for a random intercept,
#' `(1 + x | g)` for a correlated random intercept and slope, `(1 | a/b)` for
#' nested factors, and `(1 | a) + (1 | b)` for crossed factors. The form
#' `(1 + x || g)` specifies independent coefficients, including those for the
#' columns of a factor. A prefix specifies the covariance structure of the
#' coefficients within a level:
#' \describe{
#'   \item{`us()`}{unstructured (the default)}
#'   \item{`diag()`, `homdiag()`}{independent, with separate or common variances}
#'   \item{`cs()`, `homcs()`}{compound symmetry, with separate or common variances}
#'   \item{`ar1()`, `hetar1()`}{first-order autoregressive, with common or separate variances}
#'   \item{`toep()`, `homtoep()`}{Toeplitz, with separate or common variances}
#'   \item{`exp()`, `gau()`}{exponential or squared-exponential decay with the distance between
#'     positions, for example `exp(0 + factor(time) | id)` with numeric levels}
#'   \item{`rr()`}{a covariance matrix of reduced rank d, for example `rr(0 + species | site, d = 2)`; see the section on
#'     reduced-rank random effects}
#' }
#' If the left-hand side of `exp()`, `gau()`, `mat()`, or `ar1()` contains numeric variables, as in `exp(time | id)`, these are
#' positions in time or space; see the section on processes below.
#'
#' Smooth terms of the package mgcv can also be included. The term `s(x)` is a common curve, and `s(x, id, bs = "fs")` is a random curve
#' for each level of `id`; see [smooth_terms()].
#'
#' The arguments `cov` and `cov_inverse` specify a known covariance matrix between the levels of
#' a grouping factor, such as a phylogenetic or kinship matrix, or its inverse; see the section on related levels.
#'
#' @section Related levels:
#' The random effects of relatives or of related species are correlated. If `A` is the matrix of relationships between the levels of `animal`, the term `(1 | animal)` with
#' `cov = list(animal = A)` specifies random effects with the covariance matrix \eqn{\sigma^2 A}{sigma^2 A}, and the output contains the estimate of \eqn{\sigma^2}{sigma^2}. The row and column names of
#' the matrix identify the levels.
#'
#' The computation with `cov` uses all elements of the matrix, so that its time increases with the cube of the number of levels. With 2,000 levels the computation takes more than a minute.
#' The inverse of a relationship matrix often has few nonzero elements, because it contains one only for each pair of parent and offspring and each pair of parents. The argument
#' `cov_inverse` accepts this inverse, for example as a sparse matrix of the package Matrix, and specifies the same model as `cov`. Models for 10,000 related animals are
#' then usually fitted in seconds. The inverse is sparse only if it includes the ancestors, or the inner nodes of a phylogenetic tree. These levels
#' do not need to occur in the data, and [ranef()] returns predictions for them as well. An inverse of the matrix for the observed
#' levels alone gives the same likelihood but usually has no zeros.
#'
#' Every level in the data must be a row name of the matrix. Only random intercepts can have a known covariance matrix. Quadrature, the iterative solver, `correlation`,
#' and Cox models are not available with `cov_inverse`.
#'
#' @section Rows with several levels:
#' A row can belong to several levels of a grouping factor, such as a student who attended two schools or a patient who was treated by several nurses.
#' These models are known as multiple membership models (Browne, Goldstein, and Rasbash, 2001). The term `(1 | mm(school1, school2))` adds the weighted sum \eqn{w_1 b_{school1} + w_2 b_{school2}}{w1 b[school1] + w2 b[school2]}
#' to the linear predictor. Both variables refer to the same schools, so that each school has one random effect, and one variance is estimated. Random slopes are
#' specified as in `(1 + x | mm(school1, school2))`.
#'
#' The levels of a row have equal weights that add up to one by default. The argument `weights` accepts other values, for example the time spent in each
#' school, as in `mm(school1, school2, weights = cbind(time1, time2))`. They are used without a change, and a message is given if they do not add up to one. Missing values of a grouping
#' variable mean that the row has fewer levels, as for a student who stayed in one school. Rows without any known level are treated as rows with missing values.
#'
#' If the number of levels differs much between rows, the weights can be given as a matrix with one row for each observation and one column for each level, as in `(1 | mm(W))`. The matrix can be a sparse
#' matrix of the package Matrix, and its column names are the names of the levels. The weights can be negative, for example 1 for the home team and -1 for the visiting team in a model for the difference
#' of their scores. A row of zeros has a random effect of zero.
#'
#' For independent random intercepts with variance \eqn{\sigma^2}{sigma^2}, the weighted sum has the variance \eqn{\sigma^2 (w_1^2 + w_2^2)}{sigma^2 (w1^2 + w2^2)}. With equal weights, this is half of
#' the variance for a student with one school. The reported variance is that of a single level.
#'
#' The likelihood is the Laplace approximation, or exact for Gaussian models, since the random effects of the levels are not independent given the data. The iterative solver, known covariance
#' matrices, `rr()`, processes in time and space, `correlation`, Cox models, and [svyglmm()] are not available with `mm()`. The function [cluster_robust()] needs clusters that contain all rows
#' of each level, such as districts if students change schools only within a district.
#'
#' @section Adaptive quadrature:
#' The quadrature points depend on the model parameters. For models with one grouping factor,
#' Stringer (2025) describes how to account for the change in these points when computing the gradient of the approximate log likelihood.
#' @section Standardization and convergence:
#' Covariates are centered, scaled, and orthogonalized before fitting, so that
#' the units of the covariates do not affect the computation. All results are
#' reported on the original scale. Linearly dependent columns are removed, and a
#' message lists them. A variance can be estimated as exactly zero, which is a
#' valid maximum of the likelihood and is reported as a property of the fit.
#'
#' When a generalized linear model supplies the starting values, the fitting algorithm for that model uses step halving
#' to prevent increases in the deviance after the first update (Marschner, 2011).
#'
#' Convergence of the mixed model is assessed with the Hessian at the solution. A fit is accepted
#' when the predicted remaining improvement in the log likelihood is below
#' `control$tol`. A fit that does not meet this criterion is repeated from other
#' starting values, and a warning is given if none of them converges. The
#' function [check_fit()] describes the problem in this case.
#'
#' This criterion establishes a local maximum, and the likelihood can have
#' several, in particular when there is little information. For a nonlinear link,
#' data sets with at most 1,000 rows are therefore also fitted from two other
#' starting values, with standard deviations of 1 and 3. Larger data sets are
#' fitted again if a random-effect standard deviation exceeds 5. In general the
#' solution with the highest likelihood is retained.
#'
#' There is one exception. For logit, probit, complementary log-log, cauchit, and
#' log links, the Laplace approximation can have a maximum at a standard deviation
#' of 50 or 500 that the likelihood itself does not have, because the approximation
#' is inaccurate there. If a maximum with standard deviations of at most 20 is
#' found, it is therefore preferred, even if the approximate log likelihood is
#' lower. Other software can then report a higher log likelihood for the same
#' data. The vignette on accuracy compares the two kinds of solutions by the exact
#' likelihood. A warning is given when the final estimates indicate that the
#' response is predicted perfectly or almost perfectly.
#' @section Random effects for zero inflation and dispersion:
#' Random effects in `ziformula` and `dispformula` are independent of those in
#' the main formula, even when they have the same grouping factor. The output
#' labels them with the part of the model and the grouping factor, for example
#' `zi~id` and `disp~id`.
#'
#' The Laplace approximation can be inaccurate for these models. When most counts
#' of a group are zero, for example, the joint density of its random effects can
#' have more than one mode or be nearly flat at its mode, and the approximation
#' can then be much larger than the likelihood. Parameter values where this occurs
#' are excluded from the search. For one grouping factor with at most 3
#' coefficients per level in total, `nAGQ = "auto"` also compares the fit with
#' quadrature and uses quadrature when the estimates differ, which can require
#' much more time. With several grouping factors, a warning is given if no
#' reliable maximum is found.
#'
#' A standard deviation above 8 on the logit or log scale corresponds to groups
#' that have additional zeros (or a larger dispersion) either almost always or
#' almost never. The likelihood is nearly flat in this region, so a penalty limits
#' the standard deviations in these two parts of the model to about 8.
#' @section Processes in time and space:
#' In terms such as `exp(time | id)` and `mat(x + y | site)`, each level of the grouping variable has a random effect at each of its
#' positions. The positions can be irregular and can differ between levels. The random effects of a level have a common variance, and their
#' correlation depends on the distance d between the positions and on a parameter that is estimated:
#' \describe{
#'   \item{`exp(time | id)`}{exponential, \eqn{\exp(-d / r)}{exp(-d / r)} with range r. In one dimension, this is the
#'     Ornstein-Uhlenbeck process}
#'   \item{`mat(x + y | id)`}{Matern with smoothness 1.5, or 2.5 for `mat(x + y | id, nu = 2.5)`. With
#'     \eqn{a = \sqrt{2\nu} d / r}{a = sqrt(2 nu) d / r}, the correlation is \eqn{(1 + a) e^{-a}}{(1 + a) exp(-a)} or
#'     \eqn{(1 + a + a^2 / 3) e^{-a}}{(1 + a + a^2 / 3) exp(-a)}}
#'   \item{`gau(time | id)`}{squared-exponential, \eqn{\exp(-(d / r)^2)}{exp(-(d / r)^2)}}
#'   \item{`ar1(time | id)`}{autoregressive, \eqn{\rho^d}{rho^d} at whole-number positions, with gaps allowed}
#' }
#' These terms are available for each family, also in `ziformula` and `dispformula`, and can be combined with other random effects. The group
#' `1`, as in `mat(x + y | 1)`, denotes one process for all rows. Realizations of the process are rough for `exp()`, and increasingly smooth for
#' `mat()` and `gau()`. Rows of one level at the same position share a random effect.
#'
#' [predict()] is available at new positions, where the predicted random effect is the conditional mean given the estimated effects at the
#' observed positions of the same level, and the standard error includes the additional uncertainty. In a simulation of Poisson data with 25 groups
#' of 4 to 9 observations, 95% intervals for the linear predictor at new times contained the true value in 93% of the cases.
#'
#' The likelihood can have several maxima, one for a short and one for a long range, so the model is fitted from several starting values.
#' If the range is much shorter or longer than the distances in the data, its value is not determined by the data, and [check_fit()]
#' reports this. Tests of a covariate that varies smoothly over the same region as the process can be somewhat liberal when there is one process with few
#' locations. The likelihood is the Laplace approximation, since quadrature is not available for these terms.
#'
#' The computing time increases with the cube of the number of positions in a level, so many levels with a few positions each are
#' fast, and one process with more than a few thousand positions is slow.
#' @section Reduced-rank random effects:
#' An unstructured covariance matrix of k coefficients has k(k + 1)/2 parameters, which is too many when k is large, as for the
#' abundances of 30 species at each site. The term `rr(0 + species | site, d = 2)` describes the k coefficients of a site by d
#' independent latent variables, \eqn{b = \Lambda u}{b = L u} with \eqn{u \sim N(0, I)}{u ~ N(0, I)} and a k by d matrix of loadings. The
#' covariance matrix \eqn{\Lambda \Lambda'}{L L'} has rank d and kd - d(d - 1)/2 parameters. The default is d = 2. These models are also
#' known as factor-analytic models, generalized linear latent variable models, or model-based ordination, and [latent_factors()]
#' returns the loadings and the scores of the levels.
#'
#' The coefficients of a level have no variation in addition to the latent variables. If such variation is plausible, a second term can be added, for example
#' `rr(0 + species | site, d = 2) + diag(0 + species | site)` for data with several rows for each species and site.
#'
#' The limits for `nAGQ` apply to d and not to k, so quadrature is available for up to 3 latent variables. The rank can be chosen by [AIC()] or
#' by [test_random()] with `method = "bootstrap"`. The p-value from the chi-squared distribution is too small in this case, and [anova()] therefore does not report it.
#'
#' The likelihood can have several maxima, in particular when d is smaller than the number of latent variables that
#' generated the data. The model is therefore fitted from up to three starting values that are computed from the data.
#' For binary responses, the Laplace approximation can be inaccurate or have a maximum at very large loadings, so quadrature is preferable. By default,
#' `turboglmm()` uses quadrature when available and when the accuracy check predicts a change in the estimates.
#' @section Correlated residuals:
#' For Gaussian models with the identity link, the argument `correlation` specifies the correlation of the residuals
#' within groups of rows. Rows in different groups have independent residuals. The formula has the form
#' `~ structure(position | group)`, where the position is usually a time. Without `| group`, all rows form one group.
#' \describe{
#'   \item{`ar1(time | id)`}{first-order autoregressive, with correlation \eqn{\rho^d}{rho^d} at distance d. The positions
#'     are whole numbers, and gaps are allowed}
#'   \item{`exp(time | id)`, `exp(x + y)`}{exponential decay, with correlation \eqn{\exp(-d / r)}{exp(-d / r)} at distance d
#'     and range r. The positions can be irregular and have several coordinates}
#'   \item{`gau(time | id)`}{squared-exponential decay, with correlation \eqn{\exp(-(d / r)^2)}{exp(-(d / r)^2)}}
#'   \item{`mat(x + y)`}{the Matern correlation with smoothness 1.5, or 2.5 with the argument `nu = 2.5`}
#'   \item{`cs(1 | id)`}{the same correlation, which can be negative, between each pair of rows}
#'   \item{`toep(time | id)`}{one correlation for each distance between whole-number positions}
#'   \item{`us(visit | id)`}{one correlation for each pair of positions}
#' }
#' Random effects are optional. If the model has random effects, each of their grouping factors must be constant within the
#' groups of `correlation`. The residual variance is specified by `dispformula`, so that
#' `dispformula = ~ visit` with `correlation = ~ us(visit | id)` corresponds to an unstructured covariance matrix, as in a mixed
#' model for repeated measures.
#'
#' The computing time for `ar1()` and for `exp()` with one coordinate is proportional to the number of rows. The other
#' structures factorize a matrix for each group, so the time increases with the cube of the size of the largest groups.
#'
#' For other families, a random effect such as `exp(time | id)` in the main formula describes
#' correlation over time. In a Gaussian model, such a term adds to the independent residuals, whereas `correlation` replaces them.
#' @section Known residual variances and dispersion parameters:
#' In a meta-analysis, each observation is an estimate from one study, and its sampling variance is known. With the
#' variances in a variable `v`, the argument `dispformula = ~ 0 + offset(log(v))` fixes the residual variances at these values. In
#' glmmTMB, the dispersion formula of a Gaussian model describes the logarithm of the standard deviation (as of version 1.1.15), so that the same model has
#' the offset `log(v) / 2` there. In such a model, a grouping factor can have a level for each observation, so that `y ~ 1 + (1 | study)`
#' is the random-effects model for one estimate per study. With `~ 1 + offset(log(v))`, the residual variances are proportional
#' to `v`, and the factor is estimated. This is the same model as with `weights = 1 / v`.
#'
#' An offset is available for each family with a dispersion parameter, and it can be a single number. For example,
#' `family = nbinom2, dispformula = ~ 0 + offset(log(2))` fits a negative binomial model whose parameter theta equals 2. The family
#' `MASS::negative.binomial(2)` specifies the same model. A known parameter is not counted by `logLik()` and `AIC()`.
#' @section Responses that are not whole numbers:
#' The log likelihoods of the binomial and count families are also defined for responses that are not whole numbers, for example
#' when the response is the mean of several simulated data sets or the fitted value of another model. As in [stats::glm()], these
#' responses are used without rounding, and a warning is given because they often indicate a proportion without its number
#' of trials or a rate. The estimates of the mean do not depend on the constant of the log likelihood, which is computed with gamma functions. The
#' standard errors assume the variance of the family, which such responses generally do not have. Quantile
#' residuals are not available for them.
#' @section Many covariates and sparse matrices:
#' The design matrix of a factor with many levels consists mostly of zeros. If a factor or an interaction of factors has at least 30 levels and
#' at most 10% of the elements of the design matrix are not zero, only these elements are stored, and the computation uses only the columns that occur in each group. The estimates
#' and standard errors are the same as with an ordinary matrix up to the convergence criterion.
#'
#' A sparse matrix from the Matrix package can be a term of the formula. With such a matrix `W`, in the environment of the
#' formula or in a data frame after `d$W <- W`, the model `y ~ x + W + (1 | id)` has one coefficient for each column of `W`, with the names that an ordinary matrix would
#' yield. For predictions, `newdata` must contain a matrix `W` with the same columns. Such a matrix cannot be part of an interaction.
#'
#' All coefficients are estimated by maximum likelihood or restricted maximum likelihood without selection or shrinkage, so the model needs more
#' observations than columns. Columns that are linear combinations of preceding columns are omitted, and their coefficients are `NA`. The time
#' and memory for the covariance matrix of the coefficients increase with the third and second power of their number.
#'
#' Ordinary matrices are used for Cox models, [svyglmm()], models with smooth terms such as `s(x)`, models with `correlation`, `rr()`, or terms for positions such as `exp()`, models with random effects in
#' `ziformula` or `dispformula`, and the argument `beta_sd` of [turboglmm_prior()]. The results are the same, but more time and memory are needed. A
#' sparse matrix in the formula is converted for these models, except for Cox models, which require `as.matrix(W)`.
#' @section Cox models:
#' A response `Surv(time, status)` or `Surv(start, stop, status)` from the survival package specifies a Cox proportional hazards model with
#' random effects, as in `Surv(time, status) ~ treatment + (1 | clinic)`. The baseline hazard is not specified, and `strata()` terms
#' give each stratum its own baseline hazard. A coefficient is the logarithm of a hazard ratio between two persons of the same group, because the random
#' effects are part of the hazard. The random effects are normally distributed and can be nested, as in `(1 | center / patient)`, or crossed, as in
#' `(1 | patient) + (1 | surgeon)`. With `cov`, the covariance matrix between the levels is known, as for the members of a family.
#'
#' For independent groups, this model is a special case of the models of Zeng, Lin, and Lin (2008).
#' The cumulative baseline hazard is estimated as a step function with a jump at each distinct event time. The jumps, the coefficients, and the variances are estimated together. For one grouping factor with at most three random
#' coefficients, the integral over the random effects of each group is computed by adaptive quadrature with at least five points.
#' For these quadrature fits, the observed information is computed with the identity of Louis (1982).
#' Other models, and all models with `nAGQ = 1`, use the Laplace approximation, as
#' does the package coxme. This approximation is less accurate for groups with few events, such as litters or pairs of eyes, and the variances of such groups are then
#' too small on average. In simulated data with two persons in each household and households in villages, the mean estimate of the standard deviation between households was 0.89 for a true value of 1.
#' The coefficient estimates can differ from those of coxme. For given variance components, `turboglmm()` integrates out the random effects before estimating the coefficients.
#' The coxme package maximizes the penalized partial likelihood jointly over the coefficients and random effects and uses the integrated partial likelihood to estimate the variance components. Without random effects, the estimates, the
#' standard errors, and the log likelihood are those of `survival::coxph()`.
#'
#' Maximum likelihood estimates of the variances are too small on average if there are few groups, because the coefficients and the baseline hazard are
#' estimated from the same data. By default, the variances are therefore estimated by restricted maximum likelihood, in which half of the log determinant of
#' the information matrix of these parameters is subtracted from the log likelihood. `REML = FALSE` requests maximum likelihood, which is also used in three
#' situations: likelihood ratio tests refit the models by maximum likelihood; the correction is omitted if the data have more than 1,000 events and more
#' than 1,000 groups, where it is negligible; and with very few events, the restricted likelihood may have no maximum. In the last case, a message states this.
#'
#' For each random intercept, `summary()` prints the median hazard ratio. If two persons with the same covariates are chosen from two random groups, the hazard
#' ratio between the person with the higher hazard and the other person has this median (Austin, Wagner, and Merlo 2017). The median hazard ratio expresses the variation between groups on the hazard ratio scale.
#'
#' Several rows for one person, for example with covariates that change over time, need the argument `id`. Dividing the time of a person into
#' rows does not change the fit. In `summary()`, tests of covariates that vary within groups use the normal
#' distribution, and tests of covariates that are constant within groups use a t distribution based on the number of groups. BIC uses the
#' number of events.
#'
#' If persons are first observed after time zero, the argument `entry` must state when the random effects start to act, because the data do not contain this information. With
#' `entry = "from_entry"`, they act only after entry, and a person is included in the risk sets from the time of entry. This assumes that the random effects of the persons who
#' enter are independent of their covariates and entry times. With `entry = "from_zero"`, the random effects affect the hazard before entry as well. Groups with a high hazard
#' are then less likely to be observed, and the likelihood of each group is divided by the probability that its persons had no event before entry. In simulated data with a
#' standard deviation of 1 and a treatment given to whole groups, the bias of a coefficient of 0.5 was between -0.10 and -0.23 without this correction and between 0.02 and 0.04 with it.
#'
#' The correction assumes that a group is observed only if none of its members had an event before entry. If other members had an event before entry and are
#' missing, it is approximate. The mean estimate of the standard deviation was then 1.12 to 1.22 in the same simulations, and the bias of the coefficient was 0.04 to 0.09. The covariates before entry are
#' assumed to equal those at entry. Some persons must be observed from about time zero, because the hazard before entry could not be estimated otherwise. The fit stops with an error if there are none, and
#' a warning is given if few events were observed early. This option is available for one grouping factor with at most three random coefficients.
#'
#' `predict()` returns the logarithm of the hazard ratio relative to a person whose covariates and random effects are zero, without centering of the covariates, and with
#' `type = "survival"` the probability of no event up to the given `times`. [average_predictions()] and [average_effects()] average these probabilities over the persons in the data and over the
#' random effects. [test_proportional()] tests the assumption of proportional hazards and shows how the coefficients change over time.
#'
#' Residuals, cluster-robust standard errors, and functions based on simulation are not available for Cox models yet and stop with a message. `vignette("cox-models")` contains worked examples.
#' @section Relation to other packages:
#' The Laplace approximation can use either the observed or the expected
#' information of the random effects. This package and glmmTMB use the observed
#' information, whereas lme4 uses the expected information. The two are identical
#' for canonical links (logit for binomial, log for Poisson, and identity for Gaussian
#' responses). They can differ for other links, including the log link for
#' Gamma and negative binomial responses.
#' @param formula Model formula with random-effects terms. A formula without
#'   random effects is also accepted.
#' @param data Data frame.
#' @param family Response distribution and link; see [turboglmm_families].
#' @param ziformula One-sided formula for the probability of an additional zero, on
#'   the logit scale. The formula `~ 1` specifies a constant probability, and
#'   `~ x + (1 | id)` includes a random intercept. The default, `NULL`, specifies no zero
#'   inflation. Offsets are not available in this formula.
#' @param dispformula One-sided formula for the logarithm of the dispersion parameter,
#'   which is the residual variance for the Gaussian family. Random effects are
#'   available for all families with a dispersion parameter except the Tweedie family.
#'   An offset specifies known values, as in `~ 0 + offset(log(v))`; see the section on known residual variances and dispersion parameters.
#' @param weights Prior weights. As in [stats::glm()], these are numbers of trials
#'   for a binomial proportion and divide the dispersion for the Gaussian, Gamma,
#'   inverse Gaussian, t, lognormal, and Tweedie families. For the other families they are
#'   frequency weights. Rows with a weight of zero do not affect the estimates and are not counted by `nobs()`,
#'   but they have fitted values.
#'   Sampling weights of a survey require [svyglmm()].
#' @param offset Offset for the linear predictor. Terms of the form `offset()` in the
#'   formula are also available.
#' @param subset,na.action As in [stats::glm()].
#' @param contrasts Contrasts for the fixed effects of the mean model, as in [stats::glm()].
#'   To use a particular coding for both fixed and random slopes, set `contrasts()` on the factor
#'   before fitting. Predictions use the coding of the fitted model.
#' @param REML If `TRUE`, restricted maximum likelihood is used. The default is `TRUE` for
#'   Gaussian models with the identity link, as in `lme4::lmer()`, and for Cox models, and `FALSE` otherwise.
#'   For other families, `TRUE` integrates the fixed effects out of the Laplace
#'   approximation. Functions that require a maximum likelihood fit, such as [anova()]
#'   for models with different fixed effects, refit the model and report this in a message.
#' @param nAGQ Number of quadrature points per random effect, or `"auto"`. The value 1 is
#'   the Laplace approximation, as in lme4 and glmmTMB. Cox models use the value 1 or at least 5. Larger values require a single
#'   grouping factor with at most 3 coefficients per level, or 3 latent variables of `rr()`. The default, `"auto"`, starts
#'   with the Laplace approximation and increases the number of points (4, 7, 10, ...)
#'   until a further increase would change no parameter by more than 0.05 standard errors.
#'   The Laplace approximation is retained for models with several grouping factors or
#'   more than 3 coefficients, for REML, when the Hessian is not computed, and when the
#'   Laplace fit did not converge or has a random-effect standard deviation above 20.
#'   Models with random effects in `ziformula` or `dispformula` start at 10 points (7 with
#'   3 coefficients per level), and quadrature is used for them even when the Laplace fit failed.
#'   The output of `summary()` includes the number of points. Models compared by [AIC()] should
#'   use the same number, and [anova()] refits the models when the numbers differ. See also
#'   [check_laplace()]. When the automatic quadrature check confirms the Laplace fit,
#'   `fit$fit$quadrature_check` gives the number of points (`points`) and the quadrature
#'   log likelihood (`loglik`) at the Laplace estimates. This value requires no refit.
#'   `logLik(fit)` still returns the maximized Laplace approximation.
#' @param cov Named list of known covariance matrices, named by grouping factor.
#' @param cov_inverse Named list of the inverses of known covariance matrices, named by grouping factor. See the section on related levels.
#' @param correlation One-sided formula for the correlation of the residuals of a Gaussian model with the identity link, for
#'   example `~ ar1(time | id)`. See the section on correlated residuals. The default, `NULL`, specifies independent residuals.
#' @param prior Optional penalties from [turboglmm_prior()].
#' @param start Optional fitted model whose estimates are used as starting values.
#' @param id Variable in `data` that identifies the persons of a Cox model with several rows for each person. See the section on Cox models.
#' @param entry For Cox models with random effects in which persons are first observed after time zero. The value `"from_entry"` specifies that the random effects
#'   act only after entry, such as those of a clinic to which patients are referred, and `"from_zero"` that they affect the hazard from time zero and
#'   that persons had to be free of the event until entry. See the section on Cox models.
#' @param control Settings from [turboglmm_control()].
#' @references Austin, P. C., Wagner, P., and Merlo, J. (2017). The median hazard ratio: a useful measure of variance and
#'   general contextual effects in multilevel survival analysis. *Statistics in Medicine*, 36(6), 928-938. \doi{10.1002/sim.7188}
#'
#'   Browne, W. J., Goldstein, H., and Rasbash, J. (2001). Multiple membership multiple classification (MMMC) models. *Statistical Modelling*, 1(2), 103-124. \doi{10.1177/1471082X0100100202}
#'
#'   Louis, T. A. (1982). Finding the observed information matrix when using the EM algorithm. *Journal of the Royal Statistical Society: Series B*, 44(2), 226-233. \doi{10.1111/j.2517-6161.1982.tb01203.x}
#'
#'   Marschner, I. (2011). glm2: Fitting generalized linear models with convergence problems. *The R Journal*, 3(2), 12-15. \doi{10.32614/RJ-2011-012}
#'
#'   Stringer, A. (2025). Exact gradient evaluation for adaptive quadrature approximate marginal likelihood in mixed models for grouped data. *Statistics and Computing*, 35, 4. \doi{10.1007/s11222-024-10536-z}
#'
#'   Zeng, D., Lin, D. Y., and Lin, X. (2008). \href{https://pmc.ncbi.nlm.nih.gov/articles/PMC2756664/}{Semiparametric transformation models with random effects for clustered failure time data}. *Statistica Sinica*, 18(1), 355-377.
#' @return An object of class `turboglmm`.
#' @examples
#' set.seed(1)
#' d <- data.frame(id = factor(rep(1:40, each = 8)), x = rnorm(320))
#' d$y <- rpois(320, exp(0.3 + 0.5 * d$x + rnorm(40, 0, 0.6)[d$id]))
#' fit <- turboglmm(y ~ x + (1 | id), data = d, family = poisson)
#' summary(fit)
#'
#' # counts at irregular times, with a correlation that decreases with the time between them
#' d$time <- round(runif(320, 0, 10), 1)
#' fit <- turboglmm(y ~ x + exp(time | id), data = d, family = poisson)
#' predict(fit, data.frame(id = 1, time = c(2.5, 12), x = 0), se.fit = TRUE)
#'
#' # weights of the offspring of two sires and three dams, with the inverse of the relationship matrix:
#' # each animal minus the mean of its parents is independent, with variance 1/2 for known parents
#' sire <- c(NA, NA, NA, NA, NA, rep(1:2, each = 15)); dam <- c(NA, NA, NA, NA, NA, rep(3:5, 10))
#' k <- which(!is.na(sire)); K <- length(sire)
#' D <- Matrix::sparseMatrix(c(1:K, k, k), c(1:K, sire[k], dam[k]),
#'                           x = rep(c(1, -0.5), c(K, 2 * length(k))))
#' Q <- Matrix::crossprod(D / sqrt(ifelse(is.na(sire), 1, 0.5))); dimnames(Q) <- list(1:K, 1:K)
#' set.seed(5)
#' animals <- data.frame(animal = rep(k, 3), age = rep(1:3, each = length(k)))
#' genetic <- as.numeric(Matrix::solve(D, rnorm(K) * sqrt(ifelse(is.na(sire), 1, 0.5))))
#' animals$weight <- 10 + 2 * animals$age + genetic[animals$animal] + rnorm(nrow(animals))
#' turboglmm(weight ~ age + (1 | animal), data = animals, cov_inverse = list(animal = Q))
#'
#' # students who attended one or two of 25 schools, with the share of time in each
#' set.seed(4)
#' effect <- rnorm(25)
#' students <- data.frame(first = rep(1:25, 12), second = NA, share = 1, hours = rexp(300))
#' moved <- 1:90
#' students$second[moved] <- sample(25, 90, replace = TRUE)
#' students$share[moved] <- runif(90)
#' mean_effect <- students$share * effect[students$first]
#' added <- (1 - students$share[moved]) * effect[students$second[moved]]
#' mean_effect[moved] <- mean_effect[moved] + added
#' students$score <- 2 + 0.3 * students$hours + mean_effect + rnorm(300)
#' students$rest <- 1 - students$share
#' turboglmm(score ~ hours + (1 | mm(first, second, weights = cbind(share, rest))),
#'           data = students)
#'
#' # a Cox model for the time to a tumor in rats, with a random effect for each litter
#' if (requireNamespace("survival", quietly = TRUE)) {
#'   female <- subset(survival::rats, sex == "f")
#'   tumor <- turboglmm(survival::Surv(time, status) ~ rx + (1 | litter), data = female)
#'   summary(tumor)
#'   average_effects(tumor, "rx", times = c(60, 100)) # difference in the probability of no tumor
#' }
#' @export
turboglmm <- function(formula, data = NULL, family = stats::gaussian(), ziformula = NULL, dispformula = ~ 1,
                     weights, offset, subset, na.action, contrasts = NULL, REML = NULL, nAGQ = "auto",
                     cov = NULL, cov_inverse = NULL, correlation = NULL, prior = NULL, start = NULL, id = NULL, entry = NULL, control = turboglmm_control()) {
    cl <- match.call()
    data_arg <- cl$data
    # match.call() can leave ..1, ..2, etc. when a wrapper forwards arguments
    # through dots. Recover the expressions before model.frame() evaluates
    # them in the data and before saving the call for prediction and update().
    for (arg in names(cl)[-1L]) {
        value <- cl[[arg]]
        if (is.symbol(value) && startsWith(as.character(value), ".."))
            cl[arg] <- list(eval(call("substitute", as.name(arg))))
    }
    # Evaluate data in the wrapper, where the original promise is available.
    # Keep the expanded expression in cl for subsequent calls to update().
    mfc <- cl[c(1L, match(c("data", "subset", "weights", "offset", "na.action", "id"), names(cl), 0L))]
    mfc[[1L]] <- quote(stats::model.frame)
    mfc$data <- data_arg
    if (!is.null(surv <- survival_formula(formula, data))) { # Surv() specifies a Cox model
        for (a in setdiff(names(cl)[-1L], c("formula", "data", "weights", "offset", "subset", "na.action", "contrasts", "REML", "nAGQ", "id", "entry", "cov", "control", ""))) no_cox(sprintf("the argument '%s'", a))
        if (is.null(data)) data <- environment(surv); return(turboglmm_cox(cl, mfc, surv, data, contrasts, nAGQ, entry, control, parent.frame(), REML, cov))
    }
    if (!is.null(cl[["id"]]) || !is.null(entry)) stop("'id' and 'entry' are arguments for Cox models, whose response is Surv(time, status) or Surv(start, stop, status)", call. = FALSE)
    if (!is.null(theta <- fixed_theta(family))) { # MASS::negative.binomial(theta)
        if (!missing(dispformula)) stop("the family fixes the dispersion parameter, so 'dispformula' cannot be used; use family = nbinom2()", call. = FALSE)
        dispformula <- stats::as.formula(call("~", call("+", 0, call("offset", call("log", theta)))), env = baseenv())
        family <- nbinom2(family$link)
    }
    family <- resolve_family(family, parent.frame())
    if (is.null(data)) data <- environment(formula)
    if (!is.null(ziformula) && identical(deparse1(ziformula[[length(ziformula)]]), "0")) ziformula <- NULL
    zf <- parse_part(ziformula, "zi"); df <- parse_part(dispformula, "disp")
    if ("offset" %in% all.names(ziformula)) stop("offset() in 'ziformula' is not available; offsets can be used only in the main formula and in 'dispformula'", call. = FALSE)
    if (known <- "offset" %in% all.names(dispformula)) {
        if (!isTRUE(family_table[[family$family]]$disp)) stop(sprintf("the %s family has no dispersion parameter, so 'dispformula' cannot be used", family$family), call. = FALSE)
    }
    if (length(df$bars) && family$family == "tweedie") stop("random effects in 'dispformula' are not available for the tweedie family", call. = FALSE)
    if (!is.null(ziformula) && (family$family %in% c("gaussian", "t", "cumulative", "tweedie")))
        stop(sprintf("zero inflation is not available for the %s family", family$family), call. = FALSE)
    if ((length(all.vars(dispformula)) || length(df$bars)) && !isTRUE(family_table[[family$family]]$disp))
        stop(sprintf("the %s family has no dispersion parameter, so 'dispformula' cannot be used", family$family), call. = FALSE)
    if (isTRUE(family_table[[family$family]]$disp) && !known && !length(df$bars) && !length(all.vars(dispformula)) && attr(stats::terms(dispformula), "intercept") == 0L)
        stop("'dispformula = ~ 0' needs known values of the dispersion, for example ~ 0 + offset(log(v)) with the variances v of the observations, or ~ 0 + offset(log(2)) for a dispersion parameter of 2. For a Gaussian model whose residuals follow ar1() or another structure, use the argument 'correlation'", call. = FALSE)
    rescor <- parse_correlation(correlation)
    if (!is.null(rescor) && (family$family != "gaussian" || family$link != "identity")) stop("'correlation' is available only for Gaussian models with the identity link; for other models use a random effect in the main formula such as exp(time | id)", call. = FALSE)
    if (!is.null(rescor) && length(df$bars)) stop("'correlation' cannot be combined with random effects in 'dispformula'", call. = FALSE)
    sm <- extract_smooths(formula) # first, because splitting off the random effects would drop s()
    pf <- parse_formula(sm$fixed)
    if (length(sm$smooths)) { gs <- split_group_smooths(sm$smooths, data, environment(formula)); sm$smooths <- if (length(gs$smooths)) gs$smooths; pf$bars <- c(pf$bars, gs$bars) }
    check_cov(cov, c(pf$bars, zf$bars, df$bars)); check_cov(cov_inverse, c(pf$bars, zf$bars, df$bars), "cov_inverse")
    if (length(both <- intersect(names(cov), names(cov_inverse)))) stop(sprintf("'%s' is in both 'cov' and 'cov_inverse'", both[1L]), call. = FALSE)
    if (length(cov_inverse) && !is.null(rescor)) stop("'cov_inverse' cannot be combined with 'correlation'", call. = FALSE)
    if (length(cov_inverse) && identical(control$solver, "iterative")) stop("the iterative solver is not available with 'cov_inverse'", call. = FALSE)

    if (is.data.frame(data)) pf <- expand_dot(pf, data)
    pf$bars <- c(pf$bars, zf$bars, df$bars)
    mats <- matrix_terms(pf$fixed, data); own <- without_terms(pf$fixed, names(mats)) # sparse matrices in the formula are not part of model.frame()
    mfc$id <- NULL
    mfc$formula <- frame_formula(own, pf$bars, c(list(zf$fixed, df$fixed, correlation_vars(rescor)), lapply(sm$smooths, function(e) as.call(list(as.name("~"), e)))), data)
    members <- membership_columns(pf$bars, data); whole <- is.null(cl$na.action) && is.null(attr(data, "na.action"))
    if (length(members) && !is.null(rescor)) stop("'correlation' cannot be combined with mm()", call. = FALSE)
    if (length(members) && identical(control$solver, "iterative")) stop("the iterative solver is not available with mm()", call. = FALSE)
    frame <- if (length(members) || length(mats)) {
        n <- if (length(mats)) nrow(mats[[1L]]) else NROW(eval(pf$fixed[[2L]], data, environment(formula)))
        matrix_frame(members, mats, mfc, parent.frame(), whole, n, data)
    } else complete_frame(mfc, parent.frame(), whole)
    if (nrow(frame) == 0L) stop("no complete observations", call. = FALSE)
    if (known) { df$fixed <- fix_offsets(df$fixed, names(frame), data); dispformula <- fix_offsets(dispformula, names(frame), data) }

    spec <- list(fixed = pf$fixed, bars = pf$bars, ziformula = ziformula, dispformula = dispformula, zi_fixed = zf$fixed, disp_fixed = df$fixed, contrasts = contrasts, smooths = sm$smooths,
                 cov = cov, cov_inverse = cov_inverse, correlation = rescor, prior = check_prior(prior), family = family, sparse = control$sparse_x)
    if (!is.null(cl$offset)) spec$offset_vars <- intersect(all.vars(cl$offset), names(data))
    if (is.null(REML)) REML <- family$family == "gaussian" && family$link == "identity"
    M <- build_model(spec, frame)
    if (isTRUE(control$setup_only)) return(list(M = M, spec = spec, frame = frame, call = cl, formula = formula, REML = REML, nAGQ = nAGQ, control = control)) # for turboglmm_many()
    fit_model(M, spec, frame, cl, formula, REML, nAGQ, start, control)
}

# Construct the data only when update() is requested. Most refits are bootstrap
# replicates that never need a second call or a copy of the original data.
refit_call <- function(object, call) {
    d <- original_data(object)
    if (is.null(d)) {
        d <- object$frame
        attr(d, "terms") <- attr(d, "na.action") <- NULL
    }
    # A replacement response is already on the scale of the left hand side,
    # including for log(y) and cbind(successes, failures).
    if (identical(call$formula[[2L]], object$formula[[2L]])) {
        lhs <- call$formula[[2L]]
        if (!is.name(lhs)) {
            name <- make.unique(c(names(d), ".refit_response"))[ncol(d) + 1L]
            call$formula[[2L]] <- lhs <- as.name(name)
        }
        d[[as.character(lhs)]] <- frame_response(object$frame)
    }
    call$data <- d
    call$subset <- NULL
    call$weights <- stats::model.weights(object$frame)
    call
}

#' @importFrom stats update
#' @export
update.turboglmm <- function(object, formula., ..., evaluate = TRUE) {
    call <- object$call; call$formula <- if (missing(formula.)) object$formula else stats::update.formula(object$formula, formula.)
    new <- match.call(expand.dots = FALSE)$...
    if (isTRUE(object$spec$refitted) && !"data" %in% names(new)) call <- refit_call(object, call)
    for (k in names(new)) call[[k]] <- new[[k]]
    if (!evaluate) return(call)
    # Arguments of the original call are looked up first where the formula was created, so that
    # update() also works for a model that was fitted inside a function.
    env <- new.env(parent = parent.frame()); from <- environment(object$formula)
    if (is.environment(from)) for (k in setdiff(names(object$call)[-1L], c("formula", names(new)))) for (v in all.vars(object$call[[k]])) {
        x <- get0(v, from, inherits = TRUE); if (!is.null(x) && !is.function(x)) assign(v, x, env) }
    eval(call, env)
}

# The model frame. If the data are complete, the copies made by na.omit() are avoided.
complete_frame <- function(call, env, default_action) {
    fast <- default_action && is.null(call$subset) && identical(getOption("na.action"), "na.omit")
    if (fast) { call$na.action <- quote(stats::na.pass); frame <- eval(call, env); fast <- !any(vapply(frame, anyNA, TRUE, recursive = TRUE)); call$na.action <- NULL }
    if (!fast) frame <- eval(call, env)
    # A factor response retains its reference level after subsetting or omitting missing values.
    for (v in names(frame)[-1L]) if (is.factor(x <- frame[[v]]) && any(tabulate(x, nlevels(x)) == 0L)) { a <- attr(x, "contrasts"); x <- x[, drop = TRUE]; attr(x, "contrasts") <- a; frame[[v]] <- x }
    frame
}

# The response without the names that model.response() adds.
frame_response <- function(frame) {
    y <- if (attr(attr(frame, "terms"), "response") > 0L) frame[[1L]]
    if (is.numeric(y) && is.null(dim(y)) && !is.object(y)) y else stats::model.response(frame, "any")
}

sub_design <- function(f, frame, contrasts = NULL, sparse = FALSE) {
    tt <- stats::delete.response(stats::terms(f))
    if (length(all.vars(tt)) == 0L) {
        k <- attr(tt, "intercept")
        return(list(X = matrix(1, nrow(frame), k, dimnames = list(NULL, rep("(Intercept)", k))), terms = tt))
    }
    mf <- stats::model.frame(tt, frame, na.action = stats::na.pass, drop.unused.levels = TRUE)
    tt <- attr(mf, "terms")
    one <- vapply(mf, function(v) (is.factor(v) || is.character(v)) && length(unique(v)) < 2L, TRUE)
    if (any(one)) stop("the covariate '", names(mf)[one][1L], "' has the same value in all rows used", call. = FALSE)
    X <- design_matrix(tt, mf, contrasts[names(contrasts) %in% names(mf)], sparse)
    if (is_sparse(X)) { if (!all(is.finite(X@x))) stop("non-finite values in the design matrix", call. = FALSE) }
    else if (any(!is.finite(X))) stop("non-finite values in the design matrix, in: ", paste(colnames(X)[colSums(!is.finite(X)) > 0], collapse = ", "), call. = FALSE)
    list(X = X, terms = tt, xlev = stats::.getXlevels(tt, mf), contrasts = attr(X, "contrasts"), offset = stats::model.offset(mf))
}

# Turns the specification and a model frame into designs and engine input.
build_model <- function(spec, frame) {
    fx <- fixed_design(spec, frame)
    n <- nrow(frame)
    off <- rep(0, n)
    for (o in list(frame[["(offset)"]], fx$offset)) if (!is.null(o)) off <- off + as.numeric(o)
    resp <- make_response(frame_response(frame), stats::model.weights(frame), spec$family)
    spec$family <- limited_family(spec$family, resp)
    check_support(resp, spec$family$family, !is.null(spec$ziformula), off)
    zi <- if (is.null(spec$ziformula)) NULL else sub_design(spec$zi_fixed, frame)
    dp <- disp_design(spec$disp_fixed, frame, spec$family); resp <- known_dispersion(resp, dp)
    terms <- make_terms(spec$bars, frame, spec$cov, spec$cov_inverse); smooths <- NULL
    if (length(spec$smooths)) {
        sm <- build_smooths(spec$smooths, frame, environment(spec$fixed)); smooths <- sm$parts; terms <- c(terms, sm$terms)
        if (!is.null(sm$X)) { fx$X <- dense_x(fx$X); a <- attributes(fx$X); fx$X <- cbind(fx$X, sm$X); attr(fx$X, "assign") <- c(a$assign, rep(-1L, ncol(sm$X))); attr(fx$X, "contrasts") <- a$contrasts }
    }
    if (!is.null(spec$correlation) && any(vapply(terms, is_position, TRUE))) stop("random effects at positions, such as exp(time | id), cannot be combined with 'correlation'", call. = FALSE)
    for (t in terms) if (!t$known && !is_smooth(t) && !is_position(t)) {
        if (nlevels(t$f) < 2L) stop(sprintf("the grouping factor '%s' has only one level", t$name), call. = FALSE)
        if (term_part(t) == "cond" && is.null(t$Q) && !has_members(t) && ncol(dp$X) && nlevels(t$f) * t$k >= n && spec$family$family %in% c("gaussian", "t", "Gamma", "inverse.gaussian", "lognormal") && nlevels(t$f) >= n)
            stop(sprintf("the grouping factor '%s' has a level for every observation, so its variance cannot be separated from the residual variance", t$name), call. = FALSE)
    }
    if (is_sparse(fx$X) && needs_dense(spec, terms)) fx$X <- dense_x(fx$X)
    E <- engine_data(resp, off, fx$X, dp$X, if (is.null(zi)) NULL else zi$X, terms, spec$family, spec$prior,
                     if (!is.null(spec$correlation)) function(lev) make_correlation(spec$correlation, frame, terms, lev), nested = !is.null(spec$survey))
    if (!is.null(spec$survey)) E <- add_survey_weights(E, spec$survey)
    if (!is.null(spec$correlation) && any(resp$wt == 0)) stop("weights of zero cannot be used with 'correlation'; leave out these rows", call. = FALSE)
    note <- offset_diagnostic(off, spec$family$link)
    if (!is.null(note)) warning(note, call. = FALSE)
    c(E, list(resp = resp, offset = off, fx = fx, zi = zi, dp = dp, terms = terms, smooths = smooths))
}

check_cov <- function(cov, bars, arg = "cov") { if (!is.null(cov) && (!is.list(cov) || is.null(names(cov)) || !all(names(cov) %in% vapply(bars, `[[`, "", "name")))) stop(sprintf("'%s' must be a list named by grouping factors of the model", arg), call. = FALSE); cov }

valid_points <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 1 && x <= .Machine$integer.max && x == floor(x)
}

fit_model <- function(M, spec, frame, call, formula, REML, nAGQ, start, control) {
    spec$family <- limited_family(spec$family, M$resp); M$data$family$limit <- if (is.null(spec$family$limit)) 0 else spec$family$limit
    name <- spec$family$family
    if (REML && name == "cumulative") stop("REML is not available for ordinal models", call. = FALSE)
    auto <- asked_auto <- identical(nAGQ, "auto")
    if (auto) nAGQ <- 1L
    if (!valid_points(nAGQ)) stop("'nAGQ' must be a positive whole number or \"auto\"", call. = FALSE)
    nAGQ <- nAGQ0 <- as.integer(nAGQ)
    several <- length(M$data$parts) > 0L; M$unit <- unit_of(spec$family, M$resp$y)
    exact <- name == "gaussian" && spec$family$link == "identity" && !several
    if (positions <- any(vapply(M$terms, is_position, TRUE))) auto <- FALSE
    if (inverse <- any(vapply(M$terms, function(t) !is.null(t$Q), TRUE))) auto <- FALSE # the levels are not independent
    if (several_levels <- any(vapply(M$terms, has_members, TRUE))) auto <- FALSE
    if (auto && (REML || exact || !control$hessian || length(M$factors) != 1L || M$factors[[1L]]$K > 3L)) auto <- FALSE
    if (nAGQ > 1L) {
        if (positions) stop("nAGQ > 1 is not available with random effects at positions, such as exp(time | id)", call. = FALSE)
        if (several_levels) stop("nAGQ > 1 is not available with mm(), because a row can belong to several levels", call. = FALSE)
        if (inverse) stop("nAGQ > 1 is not available with 'cov_inverse', because the levels are not independent", call. = FALSE)
        if (REML) stop("nAGQ > 1 cannot be combined with REML", call. = FALSE)
        if (length(M$factors) != 1L) stop("nAGQ > 1 needs exactly one grouping factor; use the Laplace approximation (nAGQ = 1)", call. = FALSE)
        if (M$factors[[1L]]$K > 3L) stop("nAGQ > 1 supports at most 3 random coefficients per level", call. = FALSE)
        if (exact) nAGQ <- 1L # the Laplace approximation is exact
    }
    prev <- if (is.null(control$threads)) NULL else set_threads_cpp(cap_threads(control$threads))
    if (!is.null(prev)) on.exit(set_threads_cpp(prev), add = TRUE)
    msgs <- character()
    dropped <- setdiff(seq_along(M$xnames), M$ox$keep)
    if (length(dropped)) message("fixed-effect columns dropped because they are linear combinations of others: ", paste(M$xnames[dropped], collapse = ", "))
    if (control$separation == "penalize" && is_binomial(name) && !REML && !several && !isTRUE(spec$prior$soft) && !isTRUE(spec$prior$beta_prec > 0) && is.null(spec$survey) && known_separation(M, spec$family$link)) {
        message(separation_note); spec$auto_soft <- spec$prior$soft <- TRUE; start <- NULL # a fit without the penalty would be discarded
    }
    if (isTRUE(spec$prior$soft)) {
        if (!is_binomial(name)) stop("the penalty 'soft' is available only for binary and binomial responses", call. = FALSE)
        if (REML) stop("the penalty 'soft' cannot be combined with REML", call. = FALSE)
        if (several) stop("the penalty 'soft' is available only for random effects in the main formula", call. = FALSE)
        M$data$soft <- soft_scale(M)
    }
    M$data$solver <- solver_code(control)
    crossproducts <- TRUE; new_engine <- function() { e <- engine_new_cpp(M$data, exact, crossproducts); if (!is.null(e)) return(e); M <<- sort_model(M); engine_new_cpp(M$data, exact, crossproducts) }
    ptr <- new_engine()
    minutes <- engine_work_cpp(ptr) * 4.5e-8 / 60 # measured for fits of 3 to 130 seconds
    if (minutes > 2) message(sprintf("%s have many levels that %s; this fit may take %s or more.", if (inverse || several_levels) "The random effects" else "The crossed random effects", if (inverse) "are related or occur together" else "occur together", if (minutes < 90) sprintf("%.0f minutes", minutes) else if (minutes < 2880) sprintf("%.0f hours", minutes / 60) else sprintf("%.0f days", minutes / 1440)))
    s <- start_values(M$resp, M$offset, M, spec$family, if (engine_gram_cpp(ptr)) ptr)
    # With zero inflation, the starting coefficients come from the positive counts. If most zeros are ordinary ones, those from all
    # rows are better, which matters for models with many coefficients.
    if (isTRUE(M$data$family$zi) && is_count(name) && !is_truncated(name) && ncol(M$ox$X) > 60L) {
        s2 <- start_values(M$resp, M$offset, M, spec$family, zeros = TRUE); at <- function(s) { v <- engine_eval_cpp(ptr, c(s$beta, s$theta, s$aux), FALSE, FALSE, 1e-9)$value; if (is.finite(v)) v else Inf }
        if (at(s2) < at(s)) s <- s2
    }
    if (!is.null(M$rescor)) { k <- M$rescor$npar; nt <- length(s$theta); s$theta <- c(s$theta, start_correlation(M)); s$prec <- append(s$prec, rep(1 / max(length(M$data$correlation$ptr) - 1, 10), k), nt) }
    # A square-root link can give distinct modes on either side of zero.
    # Keep the ordinary starts as well as the supplied one for these small fits.
    extra <- NULL
    if (!is.null(start)) {
        warm <- warm_start(start, s, M)
        if (spec$family$link == "sqrt" && length(M$data$y) <= 1000L && !any(vapply(M$terms, is_reduced, TRUE)))
            extra <- warm
        else s <- warm
    }
    compare_modes <- spec$family$link == "sqrt" && (auto || nAGQ > 1L)
    modes <- list()
    try_fit <- function(theta, aux, beta, skip = FALSE, newton = 15L) {
        r <- engine_fit_cpp(ptr, c(theta, aux), beta, s$prec, REML && length(beta) > 0L, control$hessian, control$maxit, control$tol, control$verbose, skip, newton)
        if (compare_modes && isTRUE(r$ok)) modes[[length(modes) + 1L]] <<- r$mode
        if (!engine_gram_cpp(ptr, TRUE)) return(r)
        crossproducts <<- FALSE; ptr <<- new_engine() # the crossproducts are not accurate enough; see gram.h
        try_fit(theta, aux, beta, skip, newton)
    }
    if (reduced <- any(vapply(M$data$terms, function(t) t$type == cov_codes[["rr"]], TRUE))) {
        if (spec$prior$cov_shape > 0) stop("the prior 'cov_shape' is not available with rr()", call. = FALSE)
        L <- if (!isTRUE(s$warm)) reduced_starts(M, s, spec$family)
        q <- pivot_terms(M, s, lapply(L, function(x) if (length(x)) x[[1L]])); M <- q$M; ptr <- new_engine()
        others <- lapply(seq_len(max(1L, lengths(L)))[-1L], function(j) set_loadings(M, s, lapply(L, function(x) if (length(x)) x[[min(j, length(x))]]))); s <- q$s
    }
    rotatable <- any(vapply(M$data$terms, function(t) t$type == cov_codes[["us"]] && t$k > 1L, TRUE))
    ranges <- if (positions) range_starts(M, ptr, s, name)
    r <- if (length(ranges) && attr(ranges, "large")) list(ok = FALSE) else try_fit(s$theta, s$aux, s$beta, newton = if (rotatable) 6L else 15L) # a fit with a large process is expensive
    tries <- 1L
    # The likelihood of a reduced-rank model can have several maxima. With a nonlinear link, those of the Laplace approximation
    # at very large loadings are spurious and do not compete with moderate ones.
    if (reduced) for (theta in others) {
        r2 <- try_fit(theta, s$aux, s$beta); tries <- tries + 1L; large <- function(z) spec$family$link != "identity" && largest_sd(ptr, z, REML && ncol(M$ox$B) > 0L, M$unit) > 10
        if (isTRUE(r2$ok) && (!isTRUE(r$ok) || large(r) && !large(r2) || large(r2) <= large(r) && r2$value < r$value - 1e-6 && (isTRUE(r2$converged) || !isTRUE(r$converged)))) r <- r2
    }
    # With random effects, strong correlation over a long range and a random intercept describe
    # similar data, and the likelihood can have a maximum for each description.
    if (!is.null(M$rescor) && M$rescor$type %in% c("ar1", "exp", "gau", "mat") && length(M$terms)) {
        th <- s$theta; th[length(th)] <- if (M$rescor$type == "ar1") 1.5 else 2.5
        r2 <- try_fit(th, s$aux, s$beta); tries <- 2L
        if (isTRUE(r2$ok) && (!isTRUE(r$ok) || (r2$value < r$value - 1e-6 && (isTRUE(r2$converged) || !isTRUE(r$converged))))) r <- r2
    }
    # The likelihood often has one maximum for a short range and another for a long one. With a nonlinear link, the Laplace
    # approximation also has spurious maxima at very large standard deviations, which do not compete with moderate ones.
    for (q in ranges) {
        r2 <- try_fit(q$theta, q$aux, s$beta); tries <- tries + 1L; if (!isTRUE(r2$ok) || !is.finite(r2$value)) next
        large <- function(z) spec$family$link != "identity" && largest_sd(ptr, z, REML && ncol(M$ox$B) > 0L, M$unit) > 10
        if (!isTRUE(r$ok) || large(r) && !large(r2) || large(r2) <= large(r) && r2$value < r$value - 1e-6 && (isTRUE(r2$converged) || !isTRUE(r$converged) || r2$value < r$value - 0.01)) r <- r2
    }
    # Curves for the groups without a common curve: the average of the curves is then described by the variances of the functions
    # without a penalty, usually by one of them, and the likelihood can have a maximum for each choice (bench/study/accuracy_curves.R).
    for (theta in if (!isTRUE(s$warm)) curve_starts(M, s$theta)) {
        r2 <- try_fit(theta, s$aux, s$beta); tries <- tries + 1L
        if (isTRUE(r2$ok) && (!isTRUE(r$ok) || r2$value < r$value - 1e-6 && (isTRUE(r2$converged) || !isTRUE(r$converged)))) r <- r2
    }
    # With a square-root link, the predictor of a group can be negative. The search does not cross zero in rows with positive
    # counts, which is best for most data, and a second search allows it. The higher likelihood wins.
    if (spec$family$link == "sqrt") {
        engine_cross_zero_cpp(ptr, TRUE)
        crossed <- FALSE
        for (a in c(list(s), if (!is.null(extra)) list(extra))) {
            r2 <- try_fit(a$theta, a$aux, a$beta); tries <- tries + 1L
            if (isTRUE(r2$ok) && (!isTRUE(r$ok) || r2$value < r$value - 1e-6 && (isTRUE(r2$converged) || !isTRUE(r$converged)))) {
                r <- r2; crossed <- TRUE
            }
        }
        if (!crossed) engine_cross_zero_cpp(ptr, FALSE)
    }
    if (several && !isTRUE(r$ok)) for (a in c(0.1, 0.01)) { # the curvature is safe when the variances are small
        r <- try_fit(moderate_theta(M, a), s$aux, s$beta, skip = a < 0.1); tries <- tries + 1L; if (isTRUE(r$ok)) break }
    if (!several && !isTRUE(r$ok) && length(M$factors) && ncol(M$ox$X) && !is.null(spec$family$linkfun)) { # the same mean for every row, and small variances
        z <- with(M$resp, tryCatch(spec$family$linkfun(if (is_binomial(name)) (sum(y) + 0.5) / (sum(size) + 1) else mean(y)), error = function(e) NA))
        if (length(z) == 1L && is.finite(z)) for (a in c(0.3, 0.1, 0.01)) { r <- try_fit(moderate_theta(M, a), s$aux, constant_mean(M, rep(z, length(M$resp$y)) - M$offset), skip = TRUE); tries <- tries + 1L; if (isTRUE(r$ok)) break }
    }
    # A singular covariance matrix can slow Newton's method; continue from the same
    # point in coordinates that remove the difficulty (see rotate_terms).
    if (rotatable && isTRUE(r$ok) && !isTRUE(r$converged) && all(is.finite(r$psi))) {
        pp <- split_psi(M, r$psi, REML && ncol(M$ox$B) > 0L); e <- eigen_rotation(M, pp$theta)
        old <- list(M = M, ptr = ptr, modes = modes)
        modes <- list() # the rotated coordinates require their own starting values
        M <- rotate_terms(M, e$rotation); ptr <- new_engine()
        r2 <- try_fit(e$theta, pp$aux, if (length(pp$beta)) pp$beta else s$beta, skip = TRUE)
        if (isTRUE(r2$ok) && r2$value <= r$value + 1e-6 * (1 + abs(r$value))) {
            r <- r2
            for (i in seq_along(e$rotation)) if (!is.null(Q <- e$rotation[[i]])) { # the starting values in the new coordinates
                it <- M$tstart[i] + seq_len(M$npar[i]); L <- matrix(0, ncol(Q), ncol(Q)); L[lower.tri(L, TRUE)] <- s$theta[it]
                L <- chol_psd(crossprod(Q, tcrossprod(L)) %*% Q); s$theta[it] <- L[lower.tri(L, TRUE)]
            }
        } else { M <- old$M; ptr <- old$ptr; modes <- old$modes }
    }
    # Other starting values, used only when the first fit does not pass the check.
    alt <- list(c(0.25, 0), c(3, 0), c(1, 1), c(0.1, 1))
    # With random effects in several predictors the Laplace approximation can fail
    # (see smallest_pivot() in engine.h) where quadrature does not.
    rescue <- several && isTRUE(r$ok) && (auto || nAGQ > 1L)
    # The same holds for some families and links with one predictor, but there other starting values are tried first.
    # With three correlated random effects the many points would take too long.
    quadrature <- !several && auto && !reduced && M$factors[[1L]]$K < 3L
    if (reduced && auto && isTRUE(r$ok) && (!isTRUE(r$converged) || largest_sd(ptr, r, FALSE, M$unit) > 5)) {
        rescue <- TRUE; r$converged <- FALSE
        r$psi <- c(s$beta, s$theta, s$aux); r$mode <- NULL
    }
    while (!rescue && (!isTRUE(r$ok) || !isTRUE(r$converged)) && tries <= control$restarts) {
        a <- alt[[(tries - 1L) %% length(alt) + 1L]]
        beta <- if (a[2L] == 1) s$beta * 0.5 else s$beta
        r2 <- try_fit(s$theta * a[1L], s$aux, beta)
        if (isTRUE(r2$ok) && (!isTRUE(r$ok) || (isTRUE(r2$converged) && r2$value < r$value + 1e-4) || r2$value < r$value - 1e-6)) r <- r2
        tries <- tries + 1L
    }
    # The Laplace approximation can have several maxima. Those with random-effect standard deviations above 20 on the scale
    # of a logit or log link are nearly always spurious: with little information in each group the approximation overstates
    # the likelihood there. An ordinary maximum is therefore preferred if one is found (bench/study/accuracy_maxima.R compares
    # the exact likelihoods), and otherwise the higher likelihood wins. Small data sets can also have several ordinary maxima,
    # so that two more starting values are always used there.
    if (!rescue && isTRUE(r$ok) && spec$family$link != "identity" && length(M$factors)) {
        sd1 <- largest_sd(ptr, r, REML && ncol(M$ox$B) > 0L, M$unit); small <- length(M$data$y) <= 1000L && !reduced && !length(ranges) && !isTRUE(s$warm)
        unitless <- spec$family$link %in% c("logit", "probit", "cloglog", "cauchit", "log")
        for (a in c(if (sd1 > 5) c(0.3, 1) else if (small) 1, if (small) 3)) {
            r2 <- try_fit(moderate_theta(M, a), s$aux, s$beta, skip = TRUE); tries <- tries + 1L
            if (!isTRUE(r2$ok) || !isTRUE(r2$converged)) next
            sd2 <- largest_sd(ptr, r2, REML && ncol(M$ox$B) > 0L, M$unit); extreme <- unitless & c(sd1, sd2) > 20
            if (!isTRUE(r$converged) || extreme[1L] && !extreme[2L] || extreme[1L] == extreme[2L] && r2$value < r$value - 1e-8) { r <- r2; sd1 <- sd2 }
        }
    }
    if (!isTRUE(r$ok)) {
        note <- offset_diagnostic(M$offset, spec$family$link)
        if (!is.null(note)) stop("the likelihood could not be evaluated at any starting value. ", note, call. = FALSE)
        stop("the likelihood could not be evaluated at any starting value. Check that the link function suits the response ",
             "(for example, a log link for a binomial response fails when fitted probabilities reach 1).", call. = FALSE)
    }
    agq_fit <- function(r, k, newton = TRUE) {
        gh <- gauss_hermite(k)
        # For a square-root link different modes can put the quadrature nodes
        # on opposite sides of zero. Compare them at the same outer parameters.
        if (length(modes) && !is.null(r$mode)) {
            starts <- c(list(r$mode), modes)
            values <- vapply(starts, function(u) {
                engine_set_state_cpp(ptr, u, numeric())
                as.numeric(engine_agq_value_cpp(ptr, r$psi, gh$node, log(gh$weight), FALSE))
            }, 0)
            if (min(values) < values[1L] - 1e-6) r$mode <- starts[[which.min(values)]]
        }
        restore_mode(ptr, r)
        engine_eval_cpp(ptr, r$psi, FALSE, FALSE, 1e-10)
        H <- if (length(r$hessian) && isTRUE(r$converged)) r$hessian else diag(c(rep(length(M$data$y) / (4 * M$unit^2), length(r$psi) - length(s$prec)), 1 / s$prec), length(r$psi))
        rq <- engine_agq_fit_cpp(ptr, r$psi, H, gh$node, log(gh$weight), control$maxit, control$tol, control$verbose, newton)
        if (!isTRUE(rq$ok)) stop("adaptive quadrature failed", call. = FALSE)
        rq
    }
    agq_change <- NULL # largest change, in standard errors, expected from more points
    agq_delta <- NULL
    if (auto && (rescue || quadrature || isTRUE(r$converged)) && largest_sd(ptr, r, FALSE, M$unit) <= 20) {
        last <- c(31L, 31L, 10L)[M$factors[[1L]]$K]; polished <- TRUE; saddle <- FALSE; first <- if (!several && isTRUE(r$converged)) 4L else if (M$factors[[1L]]$K == 3L) 7L else 10L
        if (!isTRUE(r$converged)) { # the Laplace stage failed: start from its result and from moderate values
            try_agq <- function(r, newton) tryCatch(agq_fit(r, first, newton), error = function(e) NULL)
            two <- Filter(Negate(is.null), list(try_agq(r, FALSE), try_agq(list(psi = c(s$beta, if (reduced) others[[length(others)]] else moderate_theta(M, 0.5), s$aux), converged = FALSE), FALSE))); tries <- tries + 1L
            r2 <- if (length(two)) try_agq(two[[which.min(vapply(two, `[[`, 0, "value"))]], TRUE); if (!is.null(r2) && all(is.finite(r2$psi))) { r <- r2; nAGQ <- first; first <- first + 1L } }
        settled <- function(k) {
            restore_mode(ptr, r)
            check <- agq_shift(ptr, r$psi, r$hessian, k, ncol(M$ox$B))
            saddle <<- check$saddle
            agq_change <<- max(abs(check$shift))
            if (!is.finite(agq_change)) return(TRUE)
            if (agq_change >= 0.05 || saddle) return(FALSE)
            # Both objectives include the same penalties at these estimates.
            if (nAGQ == 1L && is.finite(check$value))
                agq_delta <<- list(points = k, change = r$value - check$value)
            TRUE
        }
        ladder <- if (!several) seq(first, last, by = 3L) else if (M$factors[[1L]]$K == 3L) c(7L, 10L, 13L) else c(10L, 15L, 21L, 31L)
        for (k in ladder[ladder >= first]) {
            if (isTRUE(r$converged) && settled(k)) {
                if (polished) break
                r2 <- tryCatch(agq_fit(r, nAGQ), error = function(e) NULL); if (is.null(r2)) break
                r <- r2; polished <- TRUE # the Hessian, and a check for saddle points
                if (settled(k)) break
            }
            # only the Newton stage leaves a saddle point, whatever the number of points
            r2 <- tryCatch(agq_fit(r, k, newton = saddle || !isTRUE(r$converged)), error = function(e) NULL)
            if (is.null(r2) || !all(is.finite(r2$psi))) break # keep the last good fit
            nAGQ <- k; r <- r2; polished <- saddle
        }
        if (!polished) { r2 <- tryCatch(agq_fit(r, nAGQ), error = function(e) NULL); if (!is.null(r2)) { r <- r2; settled(nAGQ + if (several) 5L else 3L) } else r$converged <- FALSE }
    } else if (nAGQ > 1L) r <- agq_fit(r, nAGQ)
    if (exact && !engine_gram_cpp(ptr) && engine_rows_cpp(ptr) < length(M$data$y)) ptr <- engine_new_cpp(M$data) # for row-level results
    out <- make_fit(M, spec, frame, call, formula, REML, nAGQ, r, ptr, control, tries)
    out$fit$agq_change <- agq_change; out$fit$crossproducts <- crossproducts
    if (!is.null(agq_delta) && nAGQ == 1L)
        out$fit$quadrature_check <- list(points = agq_delta$points, loglik = out$loglik + agq_delta$change)
    if (several) { # see wall() in engine.h
        S <- term_cov(M, out$internal$theta)
        big <- vapply(seq_along(M$terms), function(i) term_part(M$terms[[i]]) != "cond" && sqrt(max(diag(S[[i]]))) > 7.99, TRUE)
        out$fit$at_limit <- vapply(M$terms[big], `[[`, "", "name")
    }
    sep <- separation(out)
    if (sep && control$separation == "penalize" && !REML && !several && is_binomial(name)) {
        message(separation_note)
        spec$auto_soft <- spec$prior$soft <- TRUE
        return(fit_model(M, spec, frame, call, formula, REML, if (asked_auto) "auto" else nAGQ0, NULL, control))
    }
    if (length(out$fit$at_limit)) warning("the standard deviation of ", paste(out$fit$at_limit, collapse = " and "), " is at its upper limit: groups seem to have this feature entirely or not at all; see check_fit()", call. = FALSE)
    else if (singular_correlation(out)) warning("the correlation matrix of the residuals is estimated as singular, so the estimates are not reliable; the data have too few groups for ", M$rescor$label, ". Use a structure with fewer parameters; see check_fit()", call. = FALSE)
    else if (!out$fit$converged) warning("the fit did not meet the convergence criterion; see check_fit() for the likely cause", call. = FALSE)
    else if (sep) warning("some estimates are extremely large, because ", if (is_count(name)) "every count is zero for some values of the covariates. " else "a covariate or the groups (nearly) perfectly predict the response. ",
                          "Use prior = turboglmm_prior(", if (is_binomial(name) && !REML && !several) "soft = TRUE" else "beta_sd = 2.5", ") for finite estimates; see check_fit()", call. = FALSE)
    out
}

# An offset is part of the linear predictor. On a log or logit scale, values that differ by more than 50 mean a ratio
# of more than 1e21 between two rows, which almost always is an exposure that was not transformed to its logarithm.
offset_diagnostic <- function(offset, link) {
    if (!length(offset) || !link %in% c("log", "logit", "probit", "cloglog", "cauchit")) return(NULL)
    r <- range(offset, na.rm = TRUE)
    if (!all(is.finite(r)) || diff(r) <= 50) return(NULL)
    paste0("The offset ranges from ", format(r[1L], digits = 3), " to ", format(r[2L], digits = 3),
           " on the scale of the linear predictor (", link, " link). An exposure, such as time or sampling effort, is usually included as its logarithm, offset(log(x))")
}

# Factor of the penalty for separation: the square root of the average approximate
# variance of the linear predictor at beta = 0, which is 4 p / (number of trials).
soft_scale <- function(M) 2 * sqrt(ncol(M$ox$B) / sum(M$resp$size * M$resp$wt))

# The same model fitted by maximum likelihood, for comparisons that need it. The
# likelihood has a finite supremum under separation, so likelihood ratio tests use
# fits without the penalty.
refit_ml <- function(object, quiet = FALSE) {
    if (is_cox(object)) {
        if (!object$REML) return(object); if (!quiet) message("model refitted by maximum likelihood (REML = FALSE)")
        return(fit_cox(object$spec, object$frame, object$call, object$formula, object$nAGQ, object$control, FALSE))
    }
    soft <- isTRUE(object$spec$prior$soft)
    if (!object$REML && !soft) return(object)
    if (!quiet) message("model refitted by maximum likelihood", if (object$REML) " (REML = FALSE)" else " without the penalty")
    spec <- object$spec; spec$auto_soft <- spec$prior$soft <- FALSE; M <- engine_of(object)$model; M$data$soft <- 0
    ctl <- object$control; if (soft) ctl$separation <- "warn"
    f <- function() fit_model(M, spec, object$frame, object$call, object$formula, FALSE, object$nAGQ, if (soft) NULL else object, ctl)
    if (soft) suppressWarnings(f()) else f()
}

# The same model with another number of quadrature points.
refit_points <- function(object, k) {
    if (object$nAGQ == k || !length(engine_of(object)$model$factors)) return(object)
    fit_model(engine_of(object)$model, object$spec, object$frame, object$call, object$formula, object$REML, k, object, object$control)
}

# Change in the estimates, in standard errors, that one Newton step towards the
# maximum of the k-point quadrature likelihood would make.
agq_shift <- function(ptr, psi, H, k, p = 0L) { # p: number of fixed effects
    gh <- gauss_hermite(k); lw <- log(gh$weight)
    f <- function(x, g = FALSE) engine_agq_value_cpp(ptr, x, gh$node, lw, g)
    f0 <- f(psi, TRUE); V <- safe_inverse(H); se <- sqrt(diag(V)); step <- -as.numeric(V %*% attr(f0, "gradient"))
    # Where a covariance matrix has less than full rank the gradient is zero by
    # symmetry whatever the approximation, and only the curvature shows that the
    # point is not a maximum of the more accurate likelihood.
    saddle <- FALSE
    for (j in setdiff(which(abs(psi) < 1e-3 * se), seq_len(p))) { e <- replace(numeric(length(psi)), j, 0.1 * se[j]); saddle <- saddle || isTRUE(f(psi + e) - 2 * f0 + f(psi - e) < -1e-4) }
    list(saddle = saddle, step = step, shift = step / se, value = as.numeric(f0))
}
approx_shift <- function(objective, psi, H) {
    V <- safe_inverse(H); se <- sqrt(diag(V)); d <- diag(H); d <- sqrt(pmax(d, 1e-8 * max(d)))
    e <- eigen(H / tcrossprod(d), symmetric = TRUE)
    # derivatives along directions in which the Laplace likelihood has unit curvature
    W <- (e$vectors / d) %*% diag(1 / sqrt(pmax(e$values, 1e-9)), length(psi)); h <- 1e-2
    up <- vapply(seq_along(psi), function(j) objective(psi + h * W[, j]), 0); down <- vapply(seq_along(psi), function(j) objective(psi - h * W[, j]), 0)
    step <- -as.numeric(W %*% ((up - down) / (2 * h)))
    # Where a covariance matrix has less than full rank the gradient is zero by
    # symmetry whatever the approximation, and only the curvature shows that the
    # point is not a maximum of the more accurate likelihood.
    saddle <- isTRUE(any((up - 2 * objective(psi) + down) / h^2 < -0.01))
    list(saddle = saddle, step = step, shift = step / se)
}

# Nodes and weights for a standard normal weight function (Golub and Welsch).
gauss_hermite <- function(n) {
    J <- matrix(0, n, n); i <- seq_len(n - 1L)
    J[cbind(i, i + 1L)] <- J[cbind(i + 1L, i)] <- sqrt(i)
    e <- eigen(J, symmetric = TRUE)
    x <- (e$values - rev(e$values)) / 2; w <- e$vectors[1L, ]^2; w <- (w + rev(w)) / 2
    list(node = x, weight = w / sum(w))
}

# The engine is shared by all starts. Restore the selected start before
# evaluating its parameters, including beta when it was integrated out.
restore_mode <- function(ptr, r) {
    if (!is.null(r$mode)) engine_set_state_cpp(ptr, r$mode, if (is.null(r$mode_beta)) numeric() else r$mode_beta)
}

# Largest standard deviation that a random-effects term adds to the linear
# predictor, in the units of unit_of(). The internal design columns have unit mean square.
largest_sd <- function(ptr, r, REML, unit) {
    restore_mode(ptr, r)
    s <- engine_state_cpp(ptr, r$psi, REML); L <- s$Lambda[vapply(s$Lambda, ncol, 1L) > 0L]
    max(0, abs(s$position_sd), vapply(L, function(l) max(sqrt(rowSums(l^2))), 0)) / unit
}

# Starting values with standard deviation sd0, in units of the linear predictor (see unit_of), and no correlation.
moderate_theta <- function(M, sd0) {
    c(as.numeric(unlist(lapply(seq_along(M$data$terms), function(i) {
        t <- M$data$terms[[i]]; k <- t$k; np <- M$npar[i]; if (term_part(M$terms[[i]]) == "cond") sd0 <- sd0 * M$unit
        if (t$type == 0L) { L <- diag(sd0, k); L[lower.tri(L, TRUE)] }
        else if (t$type == cov_codes[["rr"]]) generic_loadings(k, t$extra[1L], sd0)
        else if (t$type == 1L) rep(sd0, k)
        else if (t$type %in% c(3L, 6L, 7L)) c(rep(log(sd0), k), rep(0.1, np - k))
        else c(sd0, rep(if (t$type == cov_codes[["position"]] && t$kernel >= 0L) 0 else 0.1, np - 1L))
    }))), if (!is.null(M$rescor)) start_correlation(M))
}

# Estimates that are infinite or nearly so: (nearly) perfect prediction of a
# categorical response by a covariate or by the groups, or a covariate pattern in which
# every count is zero. The internal columns have unit mean square, so a standard error above
# 100 there means that the likelihood is flat in some direction of the predictor.
separation_note <- "Possible separation. Fitting the model with a mild penalty to keep estimates finite. See turboglmm_prior(). Use control = turboglmm_control(separation = \"warn\") to turn this off."
# TRUE if a column of the design without negative values is positive only in rows whose responses are all 0 or all 1. The likelihood
# then increases without limit in the coefficient of this column. An example is a level of a factor without events.
known_separation <- function(M, link) {
    if (!link %in% c("logit", "probit", "cloglog", "cauchit")) return(FALSE)
    X <- M$fx$X; keep <- match(M$xnames[M$ox$keep], colnames(X)); keep <- keep[!is.na(keep) & colnames(X)[keep] != "(Intercept)"]; if (!length(keep)) return(FALSE)
    use <- M$resp$wt > 0 & M$resp$size > 0; y <- ifelse(use, M$resp$y, 0); z <- ifelse(use, M$resp$size - M$resp$y, 0)
    if (!any(y > 0) || !any(z > 0)) return(FALSE)
    s <- function(v) t_times(X, v)[keep]; low <- if (is_sparse(X)) { r <- rep(0, ncol(X)); neg <- X@x < 0; if (any(neg)) r[unique(rep.int(seq_len(ncol(X)), diff(X@p))[neg])] <- -1; r[keep] } else apply(X[, keep, drop = FALSE], 2L, min)
    ok <- low >= 0 & s(as.numeric(use)) > 0; any(ok & (s(y) == 0 | s(z) == 0))
}
separation <- function(object) {
    name <- object$family$family; b <- object$internal$beta; eta <- object$linear.predictors
    categorical <- is_binomial(name) || name == "cumulative"
    if (!categorical && !(is_count(name) && object$family$link == "log") || object$spec$prior$beta_prec > 0 || isTRUE(object$spec$prior$soft)) return(FALSE)
    se <- sqrt(abs(diag(object$internal$V)))[seq_along(b)]
    if (any(!is.finite(se)) || any(se > 100)) return(TRUE)
    if (!categorical) return(FALSE)
    if (any(abs(b) > 8 & se > 4)) return(TRUE)
    # Extreme predictions alone can come from a large but well-determined variance (guPrenat in bench/published.R).
    sv <- if (length(object$varpar)) sqrt(abs(diag(object$vcov_varpar)))[!startsWith(names(object$varpar), "cor(") & exp(object$varpar) > 0.5]
    isTRUE(mean(abs(eta - mean(eta)) > 15) > 0.05) && (any(se > 2.5) || any(!is.finite(sv)) || any(sv > 0.7))
}

warm_start <- function(start, s, M) {
    if (!inherits(start, "turboglmm")) stop("'start' must be a fitted turboglmm model", call. = FALSE)
    it <- start$internal; r0 <- start$spec$correlation; r1 <- M$rescor
    if (!identical(r0$type, r1$type) || (!is.null(r1) && r1$npar != length(it$theta) - length(s$theta) + r1$npar)) it$theta <- NULL # other parameters
    if (length(it$theta) == length(s$theta) && length(start$Sigma) == length(M$terms)) {
        # the two models may use different internal coordinates, b = A b_int
        for (i in seq_along(M$terms)) if (M$data$terms[[i]]$type == cov_codes[["us"]] && !M$terms[[i]]$known && ncol(start$Sigma[[i]]) == M$data$terms[[i]]$k) {
            R <- tryCatch(solve(M$terms[[i]]$A), error = function(e) NULL)
            if (is.null(R)) next
            L <- chol_psd(R %*% start$Sigma[[i]] %*% t(R)); it$theta[M$tstart[i] + seq_len(M$npar[i])] <- L[lower.tri(L, TRUE)]
        }
        for (i in which(vapply(M$terms, is_reduced, TRUE))) if (M$terms[[i]]$k > 1L && ncol(start$Sigma[[i]]) == M$terms[[i]]$k) {
            R <- solve(M$terms[[i]]$A); e <- eigen(R %*% start$Sigma[[i]] %*% t(R), symmetric = TRUE); d <- M$terms[[i]]$rank
            L <- to_trapezoid(e$vectors[, seq_len(d), drop = FALSE] %*% diag(sqrt(pmax(e$values[seq_len(d)], 0)), d)); it$theta[M$tstart[i] + seq_len(M$npar[i])] <- L[trapezoid(nrow(L), d)]
        }
        s$warm <- TRUE
    }
    if (length(it$theta) == length(s$theta)) {
        # Move away from a zero variance to let it grow on new data. On the
        # original data that perturbation can lose a maximum at zero.
        s$theta <- it$theta
        near <- abs(s$theta) < 1e-3
        if (any(near) && !identical(M, start$cache$model))
            s$theta[near] <- sign(s$theta[near] + 1e-300) * 1e-2
    }
    if (length(it$aux) == length(s$aux) && identical(names(start$aux$cuts), if (isTRUE(M$data$family$bounds > 0L)) c("lower", "upper")[bitwAnd(M$data$family$bounds, 1:2) > 0L] else names(start$aux$cuts))) s$aux <- it$aux
    if (length(it$beta) == length(s$beta)) {
        # same column space or not, start from the closest linear predictor
        s$beta <- if (identical(dim(it$B), dim(M$ox$B)) && identical(is_sparse(it$B), is_sparse(M$ox$B)) && isTRUE(all.equal(it$B, M$ox$B))) it$beta else s$beta
    }
    s
}

#' Control settings for turboglmm
#'
#' Settings for the optimization, the treatment of separation, and the computation for large crossed designs.
#'
#' With the direct solver, the time for crossed random effects increases with up to the cube of the number of levels
#' of the smaller grouping factors. This becomes impractical for data such as ratings of tens of thousands of products by
#' as many customers. The iterative solver requires only products of the matrix with vectors. The solver uses the
#' preconditioned conjugate gradient method for linear systems and stochastic Lanczos quadrature (Ubaru,
#' Chen, and Saad, 2017) for the log determinant in the Laplace approximation. Kündig and Sigrist (2026) study this
#' combination of methods for crossed random effects.
#'
#' The log determinant and its derivatives are estimated with random vectors. The same vectors are used
#' at each step and in each fit, so repeated fits yield the same result. To reduce the Monte Carlo error, the
#' contribution of the overall level of each grouping factor is computed exactly, and terms whose expectation is known to
#' be zero are subtracted. The number of vectors is increased from 32, up to
#' 512, until the estimated Monte Carlo error of each estimate is at most 1% of its standard error, an amount that has little effect on
#' inference. The log likelihood of the final model is computed with at least 256 vectors, because its error can matter when models
#' are compared. The output of `summary()` includes the size of both errors. Differences between log likelihoods
#' that are small relative to their error should not be interpreted, and [anova()] reports the corresponding error of its test statistics.
#'
#' The iterative solver is available for random effects in the main formula. The functions [check_laplace()], [correct_laplace()], and
#' [cluster_robust()] cannot be used with it.
#' @references Kündig, P. and Sigrist, F. (2026). Scalable Krylov subspace methods for generalized
#'   mixed-effects models with crossed random effects. *Journal of Computational and Graphical Statistics*. \doi{10.1080/10618600.2026.2759707}
#'
#'   Ubaru, S., Chen, J., and Saad, Y. (2017). Fast estimation of tr(f(A)) via stochastic Lanczos
#'   quadrature. *SIAM Journal on Matrix Analysis and Applications*, 38(4), 1075-1099. \doi{10.1137/16M1104974}
#' @param tol Convergence tolerance. A fit is accepted when the predicted remaining
#'   improvement in the log likelihood is below this value, or below 1e-12 of the
#'   log likelihood (at most 1e-6) if this is larger.
#' @param maxit Maximum number of quasi-Newton iterations per stage.
#' @param restarts Number of additional sets of starting values used when a fit does not converge.
#' @param hessian If `TRUE`, the exact Hessian is computed. The standard errors of all
#'   parameters and the assessment of convergence require it. With `FALSE`, which can be
#'   useful within a bootstrap, the standard errors of the fixed effects are conditional on
#'   the variance parameters.
#' @param separation Treatment of binary and binomial models whose estimates are infinite or
#'   nearly so because a covariate or the groups predict the response perfectly or almost
#'   perfectly. The first option refits the model with the penalty `turboglmm_prior(soft = TRUE)`
#'   and reports this in a message. The second gives a warning only.
#' @param solver Computation for models with crossed random effects. `"direct"` factorizes the matrix that
#'   connects the levels of the smaller grouping factors, and the approximate likelihood is then evaluated
#'   exactly. `"iterative"` avoids this factorization and introduces a small Monte Carlo error; see Details. The default,
#'   `"auto"`, uses the direct solver unless it is predicted to require more than about one minute of
#'   computing time on one thread or more than 70% of the installed memory.
#' @param ties Treatment of tied event times in Cox models, by the method of Efron (the default, as in `survival::coxph()`) or Breslow.
#' @param threads Number of threads for this fit. With `NULL`, the setting of
#'   [turboglmm_threads()] is used.
#' @param verbose If `TRUE`, the progress of the optimization is printed.
#' @return A list of settings.
#' @export
turboglmm_control <- function(tol = 1e-8, maxit = 200L, restarts = 3L, hessian = TRUE, separation = c("penalize", "warn"),
                              solver = c("auto", "direct", "iterative"), ties = c("efron", "breslow"), threads = NULL, verbose = FALSE) {
    stopifnot(is.numeric(tol), tol > 0, maxit >= 1, restarts >= 0)
    separation <- match.arg(separation); solver <- match.arg(solver); ties <- match.arg(ties)
    list(tol = tol, maxit = as.integer(maxit), restarts = as.integer(restarts), hessian = isTRUE(hessian), separation = separation, solver = solver, ties = ties, threads = threads, verbose = isTRUE(verbose))
}

#' Penalties for difficult data sets
#'
#' Specifies penalties that are added to the log likelihood. A penalty can keep
#' estimates finite, or keep covariance matrices away from singularity, when the
#' data contain little information about them. The `soft` penalty is also applied by
#' default when [turboglmm()] detects separation in a binary or binomial model, in
#' which case a message is printed (see [turboglmm_control()]). The other penalties
#' are used only on request.
#'
#' The `soft` penalty of Sterzinger and Kosmidis (2023) has two parts. The
#' first is the logarithm of Jeffreys' prior for the model without random effects.
#' The second is minus the sum of Huber loss functions of the logarithms of the
#' diagonal elements, and of the off-diagonal elements, of the Cholesky factors of the
#' covariance matrices. Both are multiplied by \eqn{2\sqrt{p/n}}{2 sqrt(p/n)} for p
#' fixed effects and n trials. The penalized estimates are finite and the estimated
#' variances are positive, and the effect of the penalty vanishes as the sample size
#' increases. The estimates of the fixed effects do not depend on the choice of contrasts.
#'
#' Our implementation differs from the article, which considers logistic regression, in
#' two respects. The penalty is also available for other links. In addition, the part
#' for the covariance matrices is applied after the columns of a random-effects term
#' have been standardized and orthogonalized, so that it does not depend on the units of
#' the covariates. A random intercept is not affected by this change.
#'
#' Standard errors use the curvature of the log likelihood without the penalty, as in the
#' article, and `logLik()` returns the log likelihood without the penalty at the penalized
#' estimates. The functions [anova()] and [drop1()] refit the models without the penalty,
#' because likelihood ratio tests remain well defined under separation.
#'
#' With `avoid_singular = 1`, the penalty for a random intercept is the logarithm of its standard
#' deviation. This is the default recommended by Chung et al. (2013) for linear models with a random
#' intercept, and corresponds to a gamma prior for the standard deviation with shape 2 and a rate that
#' approaches zero. In their notation, `avoid_singular` equals the shape minus one. If the unpenalized
#' estimate is zero, the penalized estimate is approximately one standard error above zero.
#' @references Chung, Y., Rabe-Hesketh, S., Dorie, V., Gelman, A., and Liu, J. (2013). A nondegenerate
#'   penalized likelihood estimator for variance parameters in multilevel models. *Psychometrika*,
#'   78(4), 685-709. \doi{10.1007/s11336-013-9328-2}
#'
#'   Sterzinger, P. and Kosmidis, I. (2023). Maximum softly-penalized likelihood for mixed
#'   effects logistic regression. *Statistics and Computing*, 33(2), 53. \doi{10.1007/s11222-023-10217-3}
#' @param soft If `TRUE`, use the penalty described under Details. The penalty is available for
#'   binary and binomial responses.
#' @param beta_sd Standard deviation of independent normal priors for the fixed effects
#'   other than the intercept, after the covariates have been standardized to unit
#'   variance and orthogonalized. `Inf` specifies no penalty.
#' @param avoid_singular Multiplier of the logarithm of the determinant of the Cholesky factor of
#'   each covariance matrix, which is added to the log likelihood. The value 0 specifies no
#'   penalty, and 1 is a mild penalty.
#' @return A list for the `prior` argument of [turboglmm()].
#' @export
turboglmm_prior <- function(beta_sd = Inf, avoid_singular = 0, soft = FALSE) {
    stopifnot(is.logical(soft), !is.na(soft), is.numeric(beta_sd), beta_sd > 0, is.numeric(avoid_singular), avoid_singular >= 0)
    structure(list(beta_prec = if (is.finite(beta_sd)) 1 / beta_sd^2 else 0, cov_shape = avoid_singular, soft = soft), class = "turboglmm_prior")
}
check_prior <- function(prior) {
    if (is.null(prior)) return(turboglmm_prior())
    if (!inherits(prior, "turboglmm_prior")) stop("'prior' must come from turboglmm_prior()", call. = FALSE)
    prior
}

# ---- results on the original scale -------------------------------------------

split_psi <- function(M, psi, REML) {
    p <- if (REML) 0L else ncol(M$ox$B); nt <- sum(M$npar) + n_correlation(M)
    list(beta = psi[seq_len(p)], theta = psi[p + seq_len(nt)], aux = psi[p + nt + seq_len(length(psi) - p - nt)]) # not psi[-seq_len(.)], which is empty for 0
}
aux_index <- function(M) {
    f <- M$data$family; i <- 0L; out <- list()
    if (f$disp) { out$disp <- seq_len(ncol(M$od$B)); i <- ncol(M$od$B) }
    if (f$shape) { out$shape <- i + 1L; i <- i + 1L }
    if (f$zi) { out$zi <- i + seq_len(ncol(M$oz$B)) }
    if (f$ncat > 0L) out$cuts <- seq_len(f$ncat - 1L)
    if (isTRUE(f$bounds > 0L)) out$cuts <- i + seq_len(if (f$bounds == 3L) 2L else 1L)
    out
}

# Covariance matrix of each term on the raw scale.
term_cov <- function(M, theta) lapply(seq_along(M$terms), function(i) {
    t <- M$terms[[i]]; d <- M$data$terms[[i]]
    if (is_position(t)) return(matrix(theta[M$tstart[i] + 1L]^2, 1L, 1L, dimnames = list(t$names, t$names)))
    L <- cov_build_cpp(d$type, d$k, d$extra, theta[M$tstart[i] + seq_len(M$npar[i])], matrix(0, 0L, 0L))$Lambda
    if (t$known) return(matrix(theta[M$tstart[i] + 1L]^2, 1L, 1L, dimnames = list("(Intercept)", "(Intercept)")))
    S <- tcrossprod(t$A %*% L); dimnames(S) <- list(t$names, t$names); S
})

# Variance parameters on a scale where a normal approximation is reasonable:
# log standard deviations, and inverse hyperbolic tangents of correlations.
natural_theta <- function(M, theta) {
    S <- term_cov(M, theta)
    c(unlist(lapply(seq_along(S), function(i) {
        sd <- sqrt(diag(S[[i]])); lsd <- log(sd)
        if (is_position(M$terms[[i]])) return(c(lsd, theta[M$tstart[i] + 2L] + log(M$terms[[i]]$scale)))
        type <- M$terms[[i]]$type
        if (type %in% c("homdiag", "homcs", "ar1", "homtoep", "exp", "gau")) lsd <- lsd[1L]
        k <- length(sd)
        z <- if (k > 1L && !type %in% c("diag", "homdiag", "rr")) {
            R <- S[[i]] / tcrossprod(sd)
            cr <- if (type %in% c("cs", "homcs", "ar1", "hetar1", "exp", "gau")) R[2L, 1L] else if (type %in% c("toep", "homtoep")) R[-1L, 1L] else R[lower.tri(R)]
            atanh(pmin(pmax(cr, -1 + 1e-12), 1 - 1e-12))
        }
        c(lsd, z)
    })), if (!is.null(M$rescor)) natural_correlation(M$rescor, theta[sum(M$npar) + seq_len(M$rescor$npar)]))
}
natural_names <- function(M) c(unlist(lapply(M$terms, function(t) {
    if (t$known) return(paste0("sd(", t$name, ")"))
    nm <- t$names; k <- t$k
    if (is_position(t)) return(paste0(c("sd(", if (t$type == "ar1") "cor(" else "range("), nm, "|", t$name, ")"))
    hom <- t$type %in% c("homdiag", "homcs", "ar1", "homtoep", "exp", "gau")
    s <- if (hom) paste0("sd(", t$name, ")") else paste0("sd(", nm, "|", t$name, ")")
    r <- if (k > 1L && !t$type %in% c("diag", "homdiag", "rr")) {
        if (t$type %in% c("cs", "homcs", "ar1", "hetar1", "exp", "gau")) paste0("cor(", t$name, ")")
        else if (t$type %in% c("toep", "homtoep")) paste0("cor(lag ", seq_len(k - 1L), "|", t$name, ")")
        else { ij <- which(lower.tri(diag(k)), arr.ind = TRUE); paste0("cor(", nm[ij[, 2L]], ",", nm[ij[, 1L]], "|", t$name, ")") }
    }
    c(s, r)
})), if (!is.null(M$rescor)) correlation_names(M$rescor))

num_jacobian <- function(f, x) {
    f0 <- f(x)
    J <- matrix(0, length(f0), length(x))
    for (j in seq_along(x)) { h <- 1e-5 * max(1, abs(x[j])); a <- b <- x; a[j] <- a[j] + h; b[j] <- b[j] - h; J[, j] <- (f(a) - f(b)) / (2 * h) }
    J
}

# Inverse of the Hessian. A direction without curvature (a parameter running off
# to infinity) gets a very large but finite variance, as in glm(), so that the
# standard errors of unaffected coefficients stay correct.
safe_inverse <- function(H) {
    if (!length(H)) return(H)
    # At a minimum, |H_ij| <= sqrt(H_ii H_jj). Where this fails clearly, the smaller of the two curvatures is zero up to rounding
    # error, as for the dispersion of a beta-binomial model with one trial per observation, and so is the rest of its row.
    h <- abs(diag(H)); over <- which(abs(H) > 2 * sqrt(tcrossprod(h)), arr.ind = TRUE); over <- over[over[, 1L] != over[, 2L], , drop = FALSE]
    none <- unique(c(which(h == 0), ifelse(h[over[, 1L]] <= h[over[, 2L]], over[, 1L], over[, 2L])))
    if (length(none)) {
        V <- matrix(0, nrow(H), ncol(H)); V[-none, -none] <- safe_inverse(H[-none, -none, drop = FALSE])
        V[cbind(none, none)] <- 1e9 / pmax(h[none], 1e-12); return(V)
    }
    d <- sqrt(pmax(h, 1e-300)); R <- H / tcrossprod(d)
    if (any(!is.finite(R))) return(matrix(NA_real_, nrow(H), ncol(H))) # only for fits that failed
    if (nrow(H) > 60L) { # much faster than the decomposition below; the limit for small eigenvalues is 1e-9 there
        V <- positive_inverse_cpp(R, 1e-9); if (!length(V)) V <- positive_inverse_cpp(R + diag(1e-9, nrow(R)), 5e-10)
        if (length(V)) return(V / tcrossprod(d))
    }
    e <- eigen(R, symmetric = TRUE)
    (e$vectors %*% (t(e$vectors) / pmax(e$values, 1e-9))) / tcrossprod(d)
}

make_fit <- function(M, spec, frame, call, formula, REML, nAGQ, r, ptr, control, tries) {
    REML <- REML && ncol(M$ox$B) > 0L
    pp <- split_psi(M, r$psi, REML)
    restore_mode(ptr, r)
    st <- engine_state_cpp(ptr, r$psi, REML)
    # Only a direct Laplace fit uses the same objective for both evaluations.
    # Quadrature, a second-order correction and extra Monte Carlo draws change it.
    # Survey cluster weights multiply the integrated likelihood contributions
    # but do not enter the conditional mode calculation, even with one node.
    if (nAGQ == 1L && !length(M$data$cw) && !is.null(r$mode) && !isTRUE(r$iterative)) {
        if (isTRUE(r$converged) && abs(st$value - r$value) > 1e-6 + 1e-9 * abs(r$value))
            stop("the final random effects do not reproduce the optimized Laplace likelihood", call. = FALSE)
        r$value <- st$value
    }
    if (gram <- engine_gram_cpp(ptr)) st$eta <- gaussian_eta_cpp(M$data, st$beta, st$u, st$Lambda)
    beta_i <- if (REML) st$beta else pp$beta
    p <- length(beta_i); nt <- length(pp$theta); na <- length(pp$aux)
    # joint covariance of the internal parameters (beta, theta, aux)
    H <- r$hessian; penalized <- isTRUE(M$data$soft > 0)
    soft <- if (penalized) engine_soft_value_cpp(ptr, r$psi) else 0
    if (penalized && length(H) && control$hessian) { # curvature of the likelihood alone
        H0 <- likelihood_hessian(ptr, r$psi, nAGQ); g0 <- attr(H0, "gradient")
        # The gradient is not zero here, so the parameterization matters. The paper uses the
        # logarithms of the standard deviations t; d2/d(log t)2 = t^2 (H + g / t).
        k <- p + sd_index(M); H0[cbind(k, k)] <- H0[cbind(k, k)] + g0[k] / r$psi[k]
        if (all(is.finite(H0)) && all(diag(H0) > 0) && (if (nrow(H0) > 60L) length(positive_inverse_cpp(H0 / sqrt(tcrossprod(diag(H0))), 1e-8)) > 0L else min(eigen(H0 / sqrt(tcrossprod(diag(H0))), TRUE, TRUE)$values) > 1e-8)) H <- H0
    }
    Vfull <- matrix(NA_real_, p + nt + na, p + nt + na); flat <- integer()
    if (length(H) && control$hessian) {
        flat <- flat_ranges(M, H, if (REML) 0L else p); free <- setdiff(seq_len(nrow(H)), flat); Vh <- matrix(0, nrow(H), nrow(H)); Vh[free, free] <- safe_inverse(H[free, free, drop = FALSE])
        if (REML) { iv <- p + seq_len(nt + na); Vfull[iv, iv] <- Vh } else Vfull <- Vh
    }
    if (REML || !control$hessian) {
        Vb <- if (REML) st$cov_beta else if (p) engine_joint_cpp(ptr, r$psi) else matrix(0, 0, 0)
        Vfull[seq_len(p), seq_len(p)] <- Vb
        Vfull[seq_len(p), -seq_len(p)] <- 0; Vfull[-seq_len(p), seq_len(p)] <- 0
    }
    ai <- aux_index(M); f <- M$data$family
    # fixed effects
    B <- M$ox$B; xn <- M$xnames
    beta <- stats::setNames(rep(NA_real_, length(xn)), xn); keep <- M$ox$keep
    beta[keep] <- as.numeric(B %*% beta_i)
    Tm <- matrix(0, 0, p + nt + na); tn <- character()
    add <- function(m, cols, nm) { x <- matrix(0, nrow(m), p + nt + na); x[, cols] <- m; Tm <<- rbind(Tm, x); tn <<- c(tn, nm) }
    wide <- is_sparse(B); if (wide) { Tm <- column_storage(cbind(B, Matrix::Matrix(0, p, nt + na, sparse = TRUE))); tn <- xn[keep] } else if (p) add(B, seq_len(p), xn[keep])
    part <- rep("cond", p)
    aux_out <- list()
    if (f$disp) {
        g <- as.numeric(M$od$B %*% pp$aux[ai$disp]); nm <- colnames(M$dp$X)[M$od$keep]
        aux_out$disp <- stats::setNames(g, nm); add(M$od$B, p + nt + ai$disp, nm); part <- c(part, rep("disp", length(g)))
    }
    if (f$shape) { aux_out$shape <- pp$aux[ai$shape]; add(matrix(1), p + nt + ai$shape, if (spec$family$family == "t") "log(df)" else "logit((power - 1) / 0.99)"); part <- c(part, "shape") }
    if (f$zi) {
        g <- as.numeric(M$oz$B %*% pp$aux[ai$zi]); nm <- colnames(M$zi$X)[M$oz$keep]
        aux_out$zi <- stats::setNames(g, nm); add(M$oz$B, p + nt + ai$zi, nm); part <- c(part, rep("zi", length(g)))
    }
    if (f$ncat > 0L) {
        K <- f$ncat - 1L; g <- pp$aux
        J <- matrix(0, K, K); J[, 1L] <- 1; for (k in seq_len(K)[-1L]) J[k:K, k] <- exp(g[k])
        cuts <- as.numeric(st$cuts); shift <- if (p) sum(M$center[keep] * beta[keep]) else 0
        lv <- M$resp$levels; nm <- paste(lv[-(K + 1L)], lv[-1L], sep = "|")
        aux_out$cuts <- stats::setNames(cuts + shift, nm)
        x <- matrix(0, K, p + nt + na); x[, p + nt + seq_len(K)] <- J
        if (p && !wide) x[, seq_len(p)] <- rep(as.numeric(M$center[keep] %*% B), each = K)
        Tm <- rbind(Tm, x); tn <- c(tn, nm); part <- c(part, rep("threshold", K))
    }
    if (isTRUE(f$bounds > 0L)) { # cutpoints of ordered beta: c1 and c1 + exp(.)
        g <- pp$aux[ai$cuts]; J <- if (length(g) == 2L) rbind(c(1, 0), c(1, exp(g[2L]))) else matrix(1)
        nm <- c("lower", "upper")[bitwAnd(f$bounds, 1:2) > 0L]; aux_out$cuts <- stats::setNames(if (length(g) == 2L) c(g[1L], g[1L] + exp(g[2L])) else g, nm)
        add(J, p + nt + ai$cuts, nm); part <- c(part, rep("threshold", length(g)))
    }
    lin_V <- function(Tm, V) { # elements that depend on a variance without a value are missing
        if (!is_sparse(Tm)) Tm <- as.matrix(Tm); bad <- is.na(diag(V)); V[is.na(V)] <- 0; out <- sandwich(Tm, V)
        if (any(bad)) { b <- Matrix::rowSums(abs(Tm[, bad, drop = FALSE])) > 0; out[b, ] <- NA; out[, b] <- NA }
        out
    }
    V <- lin_V(Tm, Vfull); dimnames(V) <- list(tn, tn)
    # covariance matrices of the random effects
    S <- term_cov(M, pp$theta); names(S) <- vapply(M$terms, `[[`, "", "name")
    singular <- vapply(seq_along(S), function(i) is_singular_term(M, i, pp$theta), TRUE)
    nat <- if (nt) natural_theta(M, pp$theta) else numeric()
    Vnat <- if (nt) { it <- p + seq_len(nt); J <- num_jacobian(function(t) natural_theta(M, t), pp$theta); J[!is.finite(J)] <- 0; lin_V(J, Vfull[it, it, drop = FALSE]) } else matrix(0, 0, 0)
    vn <- if (nt) natural_names(M) else character(); names(nat) <- vn; dimnames(Vnat) <- list(vn, vn)
    if (length(flat)) { k <- which(rowSums(J[, flat - if (REML) 0L else p, drop = FALSE] != 0) > 0); Vnat[k, ] <- NA; Vnat[, k] <- NA } # the natural parameters that depend on them
    # random effects on the raw scale, by term: modes, or conditional means if quadrature was used
    if (nAGQ > 1L) { mo <- moments(ptr, r$psi, M, nAGQ); st$condvar <- mo$condvar; st$eta <- mo$eta; st$eta_random <- mo$eta_random }
    re <- raw_ranef(M, if (nAGQ > 1L) mo else st)
    inv <- if (isTRUE(M$sorted)) NULL else order(M$perm)
    eta <- if (is.null(inv)) as.numeric(st$eta) else as.numeric(st$eta)[inv]
    # The ordinal engine centers X. Report eta on the same scale as the
    # thresholds above, so that cuts - eta is unchanged by centering.
    if (f$ncat > 0L) eta <- eta + shift
    er <- lapply(seq_along(M$data$parts), function(j) if (is.null(inv)) as.numeric(st$eta_random[, j]) else as.numeric(st$eta_random[inv, j])); names(er) <- names(M$data$parts)
    npar <- p + nt + na
    ll <- -r$value + soft
    if (spec$prior$beta_prec > 0) ll <- ll + 0.5 * spec$prior$beta_prec * sum(M$data$beta_pen * beta_i^2)
    if (spec$prior$cov_shape > 0) ll <- ll - spec$prior$cov_shape * (sum(vapply(st$Lambda, function(L) sum(log(abs(diag(L)))), 0)) + sum(log(abs(st$position_sd))))
    structure(list(call = call, formula = formula, family = spec$family, spec = spec, frame = frame,
        coefficients = beta, aux = aux_out, vcov = V, part = part, Sigma = S, singular = singular,
        varpar = nat, vcov_varpar = Vnat, ranef = re$b, condvar = re$v, linear.predictors = eta, random_parts = er, component = vapply(M$terms, term_part, ""),
        loglik = ll, npar = npar, nobs = length(eta), nused = if (isTRUE(M$all_used)) length(eta) else sum(used_rows(M$resp)), REML = REML, nAGQ = nAGQ,
        groups = stats::setNames(vapply(M$terms, function(t) if (is.null(t$Q)) length(t$levels) else length(unique(t$f)), 1L), names(S))[!vapply(M$terms, is_smooth, TRUE)],
        smooth = vapply(M$terms, is_smooth, TRUE),
        curve = vapply(M$terms, function(t) is_curve(t) && t$type == "homdiag", TRUE),
        types = vapply(M$terms, `[[`, "", "type"), term_names = lapply(M$terms, function(t) if (t$known) "(Intercept)" else t$names),
        fit = list(converged = isTRUE(r$converged), remaining = r$decrement, min_curvature = r$mineig, flat = r$flat, iterations = r$iterations,
                   evaluations = r$evaluations, factorizations = r$factorizations, starts = tries, sparse = r$sparse, iterative = isTRUE(r$iterative), probes = r$probes, mc_ratio = r$mc_ratio, mc_loglik = r$mc_loglik, mc_draws = r$mc_draws),
        internal = list(map = Tm, psi = r$psi, beta = beta_i, theta = pp$theta, aux = pp$aux, u = st$u, V = Vfull, B = B, hessian = if (length(H)) r$hessian, rotation = M$rotation),
        xterms = if (is.null(M$fx$own_terms)) M$fx$terms else M$fx$own_terms, xlevels = M$fx$xlev, contrasts = M$fx$contrasts, control = control,
        dropped = setdiff(xn, xn[keep]), na.action = attr(frame, "na.action"),
        cache = list2env(list(ptr = if (!gram) ptr, model = M), parent = emptyenv())), class = "turboglmm") -> out # engine_of() creates the form with rows when a method needs it
    out
}

# Positions in theta of parameters that are standard deviations or diagonal
# elements of a Cholesky factor, on their own scale.
sd_index <- function(M) as.integer(unlist(lapply(seq_along(M$data$terms), function(i) {
    t <- M$data$terms[[i]]
    M$tstart[i] + if (t$type == 0L) cumsum(c(1L, rev(seq_len(t$k))[-t$k])) else if (t$type == 1L) seq_len(t$k) else if (t$type %in% c(3L, 6L, 7L, cov_codes[["rr"]])) integer() else 1L
})))

# Hessian of minus the log likelihood without the penalty for separation, with the
# gradient as an attribute.
likelihood_hessian <- function(ptr, psi, nAGQ) {
    old <- engine_soft_cpp(ptr, 0); on.exit(engine_soft_cpp(ptr, old)); gh <- gauss_hermite(nAGQ)
    if (length(e <- engine_hessian_cpp(ptr, psi, gh$node, log(gh$weight), 1e-4 * pmax(1e-2, abs(psi))))) return(structure(e$hessian, gradient = as.numeric(e$gradient)))
    g <- function(x) if (nAGQ > 1L) attr(engine_agq_value_cpp(ptr, x, gh$node, log(gh$weight), TRUE), "gradient")
                     else engine_eval_cpp(ptr, x, FALSE, TRUE, 1e-14)$gradient
    # The likelihood cannot be evaluated at some estimates, for example with an offset in the thousands on the logit
    # scale. The gradient is then missing, and the fit is reported as not converged.
    at <- function(x) if (length(v <- g(x)) == length(psi)) v else rep(NA_real_, length(psi))
    H <- num_jacobian(at, psi)
    structure((H + t(H)) / 2, gradient = at(psi))
}

is_singular_term <- function(M, i, theta) {
    d <- M$data$terms[[i]]
    if (is_position(M$terms[[i]])) return(abs(theta[M$tstart[i] + 1L]) < 1e-4 * if (exact_family(M)) stats::sd(M$resp$y) else 1)
    L <- cov_build_cpp(d$type, d$k, d$extra, theta[M$tstart[i] + seq_len(M$npar[i])], matrix(0, 0L, 0L))$Lambda
    if (M$terms[[i]]$known) return(abs(theta[M$tstart[i] + 1L]) < 1e-4)
    # small relative to the spread of the linear predictor, or a correlation of one
    s <- svd(L, 0L, 0L)$d
    unit <- if (term_part(M$terms[[i]]) == "cond" && !is.null(M$unit)) M$unit else 1 # see unit_of()
    min(s) < 1e-4 * max(unit, max(s))
}

raw_ranef <- function(M, st) {
    b <- v <- vector("list", length(M$terms)); np <- 0L
    q0 <- 0L; starts <- integer()
    for (f in M$factors) { starts <- c(starts, q0); q0 <- q0 + f$m * f$K }
    for (i in seq_along(M$terms)) {
        t <- M$terms[[i]]; f <- M$tpos[[i]][1L]; col <- M$zpos[i]; fc <- M$factors[[f]]
        if (is_position(t)) { np <- np + 1L; b[[i]] <- matrix(st$position_b[[np]], ncol = 1L, dimnames = list(t$unit_names, t$names)); v[[i]] <- array(st$position_v[[np]], c(1L, 1L, length(t$unit_names)), list(t$names, t$names, t$unit_names)); next }
        U <- matrix(st$u[starts[f] + seq_len(fc$m * fc$K)], fc$m, fc$K, byrow = TRUE)
        cv <- st$condvar[[f]]
        if (!is.null(M$data$omega)) { o <- M$data$omega[starts[f] + (seq_len(fc$m) - 1L) * fc$K + 1L]; U <- U / sqrt(o); cv <- cv / rep(o, each = prod(dim(cv)[1:2])) } # see `omega` in engine.h
        bi <- U[, seq_len(ncol(st$Lambda[[f]])), drop = FALSE] %*% t(st$Lambda[[f]]); idx <- col + seq_len(t$k)
        if (t$known) {
            bm <- matrix(bi[1L, idx], ncol = 1L, dimnames = list(t$levels, "(Intercept)"))
            vv <- array(diag(matrix(cv[idx, idx, 1L], t$k)), c(1L, 1L, t$k))
        } else {
            bm <- bi[, idx, drop = FALSE] %*% t(t$A); dimnames(bm) <- list(levels(t$f), t$names)
            m <- fc$m; k <- t$k; sub <- cv[idx, idx, , drop = FALSE]
            if (k == 1L) vv <- sub * t$A[1L]^2
            else if (all(t$A[row(t$A) != col(t$A)] == 0)) vv <- sub * rep(as.numeric(tcrossprod(diag(t$A))), m)
            else if (k > 12L) { vv <- array(0, c(k, k, m)); for (g in seq_len(m)) vv[, , g] <- t$A %*% sub[, , g] %*% t(t$A) } # the Kronecker product has k^4 elements
            else { AA <- t$A %x% t$A; vv <- array(AA %*% matrix(sub, k * k, m), c(k, k, m)) }
        }
        dimnames(vv) <- list(colnames(bm), colnames(bm), rownames(bm))
        b[[i]] <- bm; v[[i]] <- vv
    }
    names(b) <- names(v) <- vapply(M$terms, `[[`, "", "name")
    list(b = b, v = v)
}

exact_family <- function(M) M$data$family$code %in% c(0L, 9L)
solver_code <- function(control) { i <- match(control$solver, c("auto", "direct", "iterative")); if (length(i) == 1L && !is.na(i)) i - 1L else 0L }
is_iterative <- function(object) isTRUE(object$fit$iterative)
no_iterative <- function(object, what) if (is_iterative(object)) stop(what, " is not available for fits by the iterative solver", call. = FALSE)

# Conditional means and variances of the random effects by quadrature. These need more points
# than the likelihood.
moments <- function(ptr, psi, M, nAGQ) { gh <- gauss_hermite(max(nAGQ, c(25L, 15L, 11L)[M$factors[[1L]]$K])); engine_moments_cpp(ptr, psi, gh$node, log(gh$weight)) }

is_cox <- function(object) object$family$family == "cox"
# The compiled model object, rebuilt when the fit came from a saved file.
engine_of <- function(object) {
    if (is_cox(object)) stop("this function is not available for Cox models", call. = FALSE)
    e <- model_of(object)
    alive <- !is.null(e$ptr) && !identical(e$ptr, methods::new("externalptr"))
    if (!alive) { e$model <- sort_model(e$model); e$model$data$solver <- solver_code(object$control); e$ptr <- engine_new_cpp(e$model$data); if (is_iterative(object)) engine_iterative_cpp(e$ptr, object$fit$probes) }
    e
}
model_of <- function(object) {
    e <- object$cache
    if (is.null(e$model)) { e$model <- if (is_cox(object)) cox_build(object$spec, object$frame) else build_model(object$spec, object$frame); if (!is.null(object$internal$rotation)) e$model <- rotate_terms(e$model, object$internal$rotation) }
    e
}

# Model object for repeated evaluations that need no row-level results.
small_engine <- function(object) {
    if (!exact_gaussian(object)) return(engine_of(object)$ptr)
    build <- function(M) engine_new_cpp(M$data, TRUE, !isFALSE(object$fit$crossproducts)); M <- model_of(object)$model
    if (is.null(p <- build(M))) build(sort_model(M)) else p
}
