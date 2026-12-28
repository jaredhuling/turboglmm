# turboglmm 0.0.1

This is the first development version. The README lists the available models and the defaults that differ from those of lme4 and glmmTMB.

* Functions with the name of a covariance structure can be used in the fixed effects, as in `y ~ exp(x) + (1 | id)`. Previously, terms that contain `exp()`, `diag()`, or another of these names, such as `I(exp(x))`, were omitted from the model without a message.
* Binomial and count responses that are not whole numbers give a warning instead of an error, as in `glm()`.
* `refit_response()` has the argument `newweights`, so that a model can be fitted again with other weights. The method for `lme4::refit()` has the same argument.
* A dispersion parameter can be held at a known value for each family that has one. For example, `dispformula = ~ 0 + offset(log(2))` specifies a negative binomial model whose parameter theta equals 2, and `family = MASS::negative.binomial(2)` is equivalent.
* Factors with many levels in the fixed effects are stored as sparse matrices, and a sparse matrix from the Matrix package can be a term of the formula, as in `y ~ x + W + (1 | id)`. See the section on many covariates in `?turboglmm`.
* For models with one grouping factor, the second derivatives of the log likelihood with respect to the fixed effects are computed in closed form instead of by differences of the gradient. Fits with many covariates require fewer evaluations of the likelihood.
* `summary()` prints at most 60 coefficients for each part of the model. The argument `max.coef` of its `print()` method changes this number, and `coef(summary(fit))` contains all of them.
* Standard errors of predictions and of average effects are computed with fewer evaluations of the model.
* `plan_study()` describes a planned study by its design, the expected means with and without treatment, and the variation between groups. `power()` simulates such studies and reports the power, the false positive rate of the planned test, and the expected width of the confidence interval. It also finds the smallest detectable effect, the number of groups, the number of observations in each group, or the largest intraclass correlation for a given power. Because `power()` has the same name as a function in the stats package, a message about this appears when turboglmm is attached. `stats::power()` is called when the argument is a number, so that it can still be used for link functions.
* `confint()` returns `NA` for Wald intervals of standard deviations and correlations that belong to a singular covariance matrix, since standard errors are not meaningful there. Profile intervals remain available.
* `predict()` has the argument `interval` for confidence and prediction intervals. With `marginal = TRUE`, a prediction interval refers to an observation from a new group.
* `dispformula` accepts an offset, so that known residual variances can be specified, as in a meta-analysis with `dispformula = ~ 0 + offset(log(v))`.
* Models without random effects and without estimated variances can be fitted by restricted maximum likelihood. Tests in these models use the normal distribution.
* Models for a normally distributed response with the identity link are fitted from sums of squares and products of the data, which are computed once. The time of an iteration then does not depend on the number of observations, and fits to large data sets are 2 to 20 times faster than before.
* The likelihoods of the negative binomial, beta-binomial, beta, Gamma, and t families are accurate when the dispersion parameter approaches its limit, for example when counts have no overdispersion. Previously, some of these fits stopped with a warning about convergence although the data were unproblematic.
