# turboglmm 0.0.1

This is the first development version. The README lists the available models and the defaults that differ from those of lme4 and glmmTMB.

* `plan_study()` describes a planned study by its design, the expected means with and without treatment, and the variation between groups. `power()` simulates such studies and reports the power, the false positive rate of the planned test, and the expected width of the confidence interval. It also finds the smallest detectable effect, the number of groups, the number of observations in each group, or the largest intraclass correlation for a given power. Because `power()` has the same name as a function in the stats package, a message about this appears when turboglmm is attached. `stats::power()` is called when the argument is a number, so that it can still be used for link functions.
* `predict()` has the argument `interval` for confidence and prediction intervals. With `marginal = TRUE`, a prediction interval refers to an observation from a new group.
* `dispformula` accepts an offset, so that known residual variances can be specified, as in a meta-analysis with `dispformula = ~ 0 + offset(log(v))`.
* Models without random effects and without estimated variances can be fitted by restricted maximum likelihood. Tests in these models use the normal distribution.
* Models for a normally distributed response with the identity link are fitted from sums of squares and products of the data, which are computed once. The time of an iteration then does not depend on the number of observations, and fits to large data sets are 2 to 20 times faster than before.
* The likelihoods of the negative binomial, beta-binomial, beta, Gamma, and t families are accurate when the dispersion parameter approaches its limit, for example when counts have no overdispersion. Previously, some of these fits stopped with a warning about convergence although the data were unproblematic.
