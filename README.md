<!-- README.md is generated from README.Rmd: knitr::knit("README.Rmd") -->





# turboglmm <img src="man/figures/logo.png" align="right" height="160" alt="The turboglmm logo: a snail whose shell is a turbocharger wheel around the curves of a mixed logistic model" />

*turboglmm* is an R package for fitting linear and generalized linear mixed models and Cox models with random effects. The model formulas follow the syntax of *lme4*. As in *glmmTMB*, you can specify separate formulas for zero inflation and dispersion, each with its own random effects.

* **Computing time.** In our [comparisons of mixed logistic models](#computing-time) using the Laplace approximation, *turboglmm* generally takes less than a tenth of the CPU time that *lme4* and *glmmTMB* require. The savings are particularly large for models with several random slopes or crossed random effects.
* **Accuracy and convergence.** In [simulations of models that are difficult to fit](https://jaredhuling.org/turboglmm/articles/accuracy.html#search), we compare the log likelihoods obtained with the same approximation. *turboglmm* matches the best value more often than *lme4* or *glmmTMB*. For many models with one grouping factor, *turboglmm* also automatically checks the accuracy of the approximation itself and [refits the model with adaptive quadrature](#random-effects-for-zero-inflation-and-dispersion) when needed.
* **Inference and prediction.** With the same fitted model you can [estimate effects and make predictions](#tests-effects-and-predictions) for individual groups or average them over a population of groups. The package provides confidence intervals for these estimates, prediction intervals for new observations and tests that account for small numbers of groups.

## Computing time for mixed logistic models

The figure compares fitting times for *turboglmm*, *MixedModels.jl*, *glmmTMB* and *lme4*. In the first three panels, we fit increasingly complex models to the same 100,000 binary observations. We start with one random intercept, add a second crossed random intercept and then add a random slope.

<img src="man/figures/README-speed-1.png" alt="CPU seconds on one thread for four mixed logistic models. In each panel turboglmm takes the least time, followed by MixedModels.jl, glmmTMB and lme4. Adding a random slope increases the time most for lme4."  />

The fourth panel compares fits to 73,421 course evaluations. The times are for one thread and the Laplace approximation in all four packages. The Julia times exclude compilation. The [full comparison](#computing-time) also includes linear mixed models, for which *MixedModels.jl* is often faster on small data sets.

## Installation

To install the development version from GitHub, including the vignettes, use

```r
remotes::install_github("jaredhuling/turboglmm", build_vignettes = TRUE)
```

Once the first release is available on CRAN, use `install.packages("turboglmm")`.

**Contents:** [Fitting a model and estimating risk ratios](#fitting-a-model-and-estimating-risk-ratios) · [Models](#models) · [Tests, effects, and predictions](#tests-effects-and-predictions) · [Vignettes](#vignettes) · [Defaults that differ from *lme4* and *glmmTMB*](#defaults-that-differ-from-lme4-and-glmmtmb) · [Computing time](#computing-time) · [Zero inflation and dispersion](#random-effects-for-zero-inflation-and-dispersion) · [Limitations](#limitations) · [References](#references)

## Fitting a model and estimating risk ratios

We use the first example from the help page for `lme4::glmer()` to illustrate how to check a mixed logistic model and estimate risk ratios with confidence intervals. To fit this model, we replace `glmer()` with `turboglmm()` and keep all the arguments.

The `cbpp` data give the number of new cases and the number of cattle at risk in each of 15 herds over four periods. The term `(1 | herd)` allows the baseline risk to vary among herds.


``` r
library(turboglmm)
data(cbpp, package = "lme4")
fit <- turboglmm(cbind(incidence, size - incidence) ~ period + (1 | herd),
                 data = cbpp, family = binomial)
print(coef(summary(fit)), digits = 3)
#>             Estimate Std. Error df t value Pr(>|t|)
#> (Intercept)   -1.399      0.232 14   -6.02 3.17e-05
#> period2       -0.992      0.307 38   -3.24 2.51e-03
#> period3       -1.129      0.327 38   -3.46 1.37e-03
#> period4       -1.580      0.427 38   -3.70 6.86e-04
```

The three period coefficients estimate log odds ratios comparing each later period with the first within the same herd. All three are negative. To assess whether incidence differed among periods, we use `test_effects()` to test the three coefficients jointly.


``` r
test_effects(fit, "period")
#> Wald test
#> 
#>        statistic df1 df2  p.value
#> period     8.316   3  38 0.000224
#> 
#> Hypothesis:
#>  period2, period3, period4 = 0
```

### Checking the fit

With at most four observations per herd, how much does the approximation to the likelihood affect the estimates? The function `check_fit()` assesses the accuracy of the approximation separately from convergence and also checks for separation and overdispersion.


``` r
check_fit(fit)
#> [ok] convergence
#>   The predicted remaining improvement in the log likelihood is 2.9e-15.
#> [ok] variance components
#>   All covariance matrices have full rank.
#> [ok] separation
#>   No sign of separation.
#> [ok] Laplace approximation
#>   The largest predicted change is about 0.03 standard errors.
#> [ok] overdispersion
#>   The mean squared Pearson residual is 1.13.
#> [ok] tests of coefficients
#>   There is no sign that the effect of period varies between groups.
```

The fit converged. The largest predicted change in any estimate with quadrature was 0.03 standard errors, so `turboglmm()` retained the Laplace estimates.

### Estimating risks and risk ratios

Exponentiating a period coefficient gives an odds ratio for cattle in the same herd. To compare risks across a population of herds, `average_predictions()` estimates the probability of disease in each period, averaging over the distribution of herd effects. With `compare = "ratio"`, `average_effects()` divides each of the later risks by the risk in the first period and gives a confidence interval for each ratio.


``` r
risk <- average_predictions(fit, "period")
average_effects(fit, "period", compare = "ratio")
#> Ratio of average means, averaged over the random effects
#> 
#>  contrast estimate std.error conf.low conf.high statistic df p.value
#>     2 / 1    0.449     0.261    0.265     0.762     -3.06 38 0.00401
#>     3 / 1    0.399     0.283    0.225     0.707     -3.25 38 0.00243
#>     4 / 1    0.265     0.390    0.120     0.584     -3.41 38 0.00157
#> 
#> 95% confidence intervals; standard errors are for the logarithm
```


``` r
plot(risk) + ggplot2::labs(x = "Period", y = "Probability of disease")
```

<img src="man/figures/README-figure-1.png" alt="Estimated risk of disease in each period with 95% confidence intervals. The largest decline was between the first and second periods."  />

The estimated risk averaged over herds fell from 21.6% in the first period to 5.7% in the fourth. The risk in the fourth period was 0.27 times that in the first (95% confidence interval 0.12 to 0.58).

## Models

Choose the response distribution with `family`. Random effects enter the formula as in *lme4*. As in *glmmTMB*, separate formulas can describe the probability of an extra zero and the dispersion.

### Outcomes

| Outcome | Specification |
|:--|:--|
| Continuous | `gaussian()`, or `t_family()` if there are outliers |
| Positive | `Gamma()`, `lognormal()`, `inverse.gaussian()` |
| Nonnegative, including exact zeros | `tweedie()` |
| Binary, or number of successes | `binomial()`, or `betabinomial()` with overdispersion |
| Ordered categories | `cumulative()` with a logit, probit, complementary log-log, or Cauchy link |
| Counts | `poisson()`, or `nbinom2()` and `nbinom1()` with overdispersion |
| Counts without zeros | `truncated_poisson()`, `truncated_nbinom2()`, `truncated_nbinom1()` |
| Proportions | `beta_family()`, or `ordbeta()` if 0 and 1 can occur |
| Time to an event | Cox model, with the response `Surv(time, status)` or `Surv(start, stop, status)` |

### Random effects and correlation

| Structure | Example |
|:--|:--|
| Random intercepts and slopes | <code>(1 + time &#124; patient)</code> |
| Nested groups | <code>(1 &#124; school/class)</code> |
| Crossed groups | <code>(1 &#124; student) + (1 &#124; item)</code> |
| Observations that belong to several groups, such as students who changed schools | <code>(1 &#124; mm(school1, school2))</code> |
| Several coefficients with a structured covariance matrix | `diag()`, `cs()`, `ar1()`, `toep()`, as in <code>cs(0 + treatment &#124; clinic)</code> |
| Process at irregular times | <code>exp(time &#124; patient)</code> |
| Spatial process | <code>mat(x + y &#124; 1)</code> |
| Many species, items, or outcomes, with a reduced-rank covariance matrix | <code>rr(0 + species &#124; site, d = 2)</code> |
| Related levels, such as members of a family | <code>(1 &#124; person)</code> with `cov = list(person = K)` for a known matrix `K`, or `cov_inverse` for its sparse inverse |
| Correlated residuals in Gaussian models | <code>correlation = ~ ar1(time &#124; patient)</code> |

### Other parts of a model

| Part | Example |
|:--|:--|
| Nonlinear effects of covariates | `s(x)` and `t2(x, z)`, as in *mgcv* |
| One curve for each group | `s(x) + s(x, group, bs = "fs")` |
| Excess zeros | <code>ziformula = ~ x + (1 &#124; group)</code> |
| Dispersion or residual variance that depends on covariates | <code>dispformula = ~ x + (1 &#124; group)</code> |
| Different baseline hazards in a Cox model | `strata(hospital)` |
| Sampling weights of a survey | `svyglmm()` with a design from `survey::svydesign()` |
| Factors with many levels | <code>y ~ x + lecturer + (1 &#124; student)</code>, stored as a sparse matrix automatically |
| Many indicator variables, or another sparse matrix `W` from the *Matrix* package | <code>y ~ x + W + (1 &#124; group)</code> |

Most of these parts can be combined, but some outcomes have fewer options:

* Cox models have random intercepts and slopes for nested and crossed groups, and `cov`. Smooth terms, structured or reduced-rank covariance matrices, `cov_inverse`, and `mm()` are not available for them.
* Ordinal models can include smooth terms and all types of random effects, but not zero inflation or a dispersion model.
* Zero inflation is available for counts, binary outcomes, and proportions, and for Gamma and lognormal models. A dispersion model requires a distribution with a dispersion parameter.

Combinations that are not available stop with a message.

The parameters are estimated by maximum likelihood or REML, and REML is the default for Gaussian and Cox models. The likelihood is computed by adaptive Gauss-Hermite quadrature or by the Laplace approximation. The function `turboglmm_many()` fits the same model to each column of a matrix of responses.

### Sparse matrices

A design matrix consists mostly of zeros if a factor has many levels or if there are many indicator variables. With sparse storage only the other elements are kept, which can reduce computing time and memory considerably. The model and its estimates are the same as with an ordinary matrix.

* *turboglmm* automatically uses sparse storage for factors and interactions with at least 30 levels when at most 10% of the entries in the design matrix are nonzero.
* A sparse matrix `W` from the *Matrix* package can be a term of the formula and has one coefficient for each column. An interaction with `W` has to be computed before the model is fitted.
* The coefficients are estimated without selection or shrinkage, so the model needs more observations than columns.
* Some models convert sparse matrices to ordinary ones, which gives the same results but requires more memory. Examples are models with smooth terms, correlated residuals, or survey weights. Cox models require `as.matrix(W)`.

The section on many covariates in `?turboglmm` lists all of these models. Known covariance matrices (`cov_inverse`) and the weights in `mm()` can also be sparse.

## Tests, effects, and predictions

| Purpose | Function |
|:--|:--|
| Effects on the scale of the outcome, such as risk differences and risk ratios | `average_effects()`, `average_predictions()` |
| Effects of treatments that were not randomized | `average_effects()` with `balancing_weights` |
| Tests of coefficients, terms, and contrasts | `summary()`, `test_effects()`, `anova()` |
| Tests of random effects | `test_random()` |
| Confidence intervals | `confint()`, `bootstrap()` |
| Cluster-robust standard errors | `cluster_robust()` |
| Predictions and estimates for single groups | `predict()`, `ranef()`, `plot_groups()` |
| Assessment of a model | `check_fit()`, `check_tests()`, `test_proportional()`, `influence()`, `plot()` |
| Power and sample size | `plan_study()`, `power()` |

Tests use small-sample degrees of freedom by default. The available methods include Satterthwaite and Kenward-Roger degrees of freedom for Gaussian models, likelihood ratio tests, and the parametric bootstrap. Fitted models can also be used with *car*, *emmeans*, *marginaleffects*, *performance*, *DHARMa*, and *broom*.

## Vignettes

| Vignette | Content |
|:--|:--|
| `vignette("turboglmm")` | Introduction: tests with few groups, effects on the probability scale, crossed random effects, smooth terms and curves for each group |
| `vignette("coming-from-lme4")` | Corresponding calls in *lme4* and *glmmTMB*, and the reasons that results can differ |
| `vignette("treatment-effects")` | Treatment effects, with balancing weights for treatments that were not randomized |
| `vignette("ordinal")` | Ratings and other ordered categories: cumulative models, probabilities of the categories, and assessment of proportional odds |
| `vignette("cox-models")` | Times to an event: hazard ratios within groups, survival probabilities, proportional hazards, random effects compared with strata and clustered standard errors, recurrent events |
| `vignette("survey-weights")` | Mixed models for survey data: assumptions of the weighted likelihood and sources of bias |
| `vignette("planning-a-study")` | Power, smallest detectable effect, and sample size for studies with grouped data or repeated measurements |
| `vignette("troubleshooting")` | Messages about a fit, their causes, and remedies |
| `vignette("speed")` | Computing time in comparison with *glmmTMB*, *lme4*, and *MixedModels.jl*, memory use, and settings for large data |
| `vignette("accuracy")` | How often the maximum is found, the accuracy of the approximations, and error rates of tests |

## Defaults that differ from *lme4* and *glmmTMB*

In the herd example, the estimated period coefficients and their standard errors agree with those from `lme4::glmer()` to three decimal places. The p-values differ because the default test in *turboglmm* uses a t distribution. In other models, the approximation to the likelihood can affect the estimates as well.

| Default | Reason | To obtain the other behavior |
|:--|:--|:--|
| Eligible models with one grouping factor and up to three random coefficients per level use quadrature if predicted changes reach 0.05 standard errors | The Laplace approximation can be inaccurate for binary data and small counts with few observations per group | `nAGQ = 1` |
| Tests of fixed effects use a t distribution, with between-within degrees of freedom for models that are not Gaussian | Normal tests reject too often when a covariate varies between a small number of groups | `summary(fit, ddf = "asymptotic")` |
| Fits by quadrature report the conditional means of the random effects, with conditional variances computed by quadrature | The modes that are usually reported can differ from the means when groups are small, and variances based on the curvature at the mode tend to be too small | `nAGQ = 1` |
| Gaussian models use REML, as in `lme4::lmer()` but not in *glmmTMB* | Maximum likelihood underestimates the variances when there are few groups | `REML = FALSE` |
| Binary and binomial models with separation are refitted with the mild penalty of Sterzinger and Kosmidis (2023), and a message reports this | The maximum likelihood estimates are infinite | `control = turboglmm_control(separation = "warn")` |

Automatic quadrature for generalized linear mixed models requires maximum likelihood and the Hessian. The help page `?turboglmm` describes the remaining restrictions. The [migration guide](https://jaredhuling.org/turboglmm/articles/coming-from-lme4.html) illustrates how to compare fits under the same settings.

## Computing time

For each model we divide the CPU time of each package by the time for *turboglmm*. The table gives the range of these ratios. A value of 10 means the other package takes ten times as long. A value below 1 favors the other package.



|Model                               |       Observations| MixedModels.jl|   glmmTMB|      lme4|
|:-----------------------------------|------------------:|--------------:|---------:|---------:|
|Logistic, one random intercept      | 1,000 to 1 million|     1.1 to 3.5| 7.2 to 22|  10 to 38|
|Logistic, one to five random slopes |             20,000|      9.4 to 18|   9 to 21| 91 to 231|
|Logistic, crossed random effects    |  73,421 to 100,000|     5.6 to 7.3|  11 to 23| 38 to 167|
|Linear, one random intercept        | 1,000 to 1 million|   0.059 to 1.4| 20 to 581|   3 to 35|



Large ratios can correspond to small differences in seconds. With one random intercept and up to 10,000 observations, all four packages fit each model in less than 0.4 seconds.

We used one thread, REML for linear models and the Laplace approximation for logistic models. The [speed vignette](https://jaredhuling.org/turboglmm/articles/speed.html) gives the individual times and the cost of the default accuracy check in *turboglmm*. [Ben Bolker](https://math.mcmaster.ca/~bolker/misc/turboglmm_notes.md) shows how much faster *lme4* can be with a different optimizer and convergence checks turned off.

## Random effects for zero inflation and dispersion

When most observations in a group are zero, we have little information about how many zeros the count distribution alone can explain. Estimates of how much the probability of an additional zero varies between groups are then particularly sensitive to the approximation used for the likelihood.

We simulated 400 data sets with random effects for zero inflation or dispersion. Of these, 398 had enough nonzero responses for the comparison. We evaluated the log likelihood by numerical integration at each set of estimates. With the Laplace approximation in *turboglmm*, the result was more than 0.1 below the highest value found in 57 data sets. With the default settings this occurred once.



|                                 | More than 0.1 below the best| Of these, without a warning|
|:--------------------------------|----------------------------:|---------------------------:|
|turboglmm, default               |                            1|                           1|
|turboglmm, Laplace approximation |                           57|                          22|
|glmmTMB (Laplace approximation)  |                           65|                          22|



With the Laplace approximation the two packages are similar, and most of the improvement is due to the quadrature that *turboglmm* uses by default for these models. The settings were chosen to be difficult, and we expect smaller differences for data that are more informative. Quadrature requires more time, so that *turboglmm* can be slower than *glmmTMB*. About 95% of the fits required less than 2 seconds, and the longest one 13 seconds. The vignette on [robustness, convergence, and accuracy](https://jaredhuling.org/turboglmm/articles/accuracy.html) reports how often each package attained the maximum for other types of models and describes the data sets in which *turboglmm* missed the maximum.

## Limitations

* With several grouping factors, inference relies on the Laplace approximation, which can underestimate the variances for binary data with few observations per level. The function `check_laplace()` estimates the size of this effect for a given model, and `correct_laplace()` reduces the bias.
* If a model has several grouping factors and also random effects for zero inflation, the fit can be slow or end with a warning that the search did not converge. Its estimates should then not be used. A model with a constant or a covariate in `ziformula` in place of the random effect is easier to estimate.
* In small data sets, for example with 40 binary observations, the likelihood can have several local maxima. *turboglmm* fell short of the highest log likelihood found in 4 of 996 simulated data sets with 40 to 500 binary or count observations, which are described in the vignette on accuracy.
* The computing time of a process in time or space increases with the cube of the number of positions in a group. Repeated measures with many groups are fast, while a single spatial field with a few thousand locations takes minutes.
* For very large crossed designs, *turboglmm* uses an iterative method to reduce memory use (Ubaru, Chen, and Saad, 2017, and Kündig and Sigrist, 2026). The resulting Monte Carlo error is usually below 1% of the standard error of each estimate. `summary()` reports its size.

## References

Kündig, P. and Sigrist, F. (2026). Scalable Krylov subspace methods for generalized mixed-effects models with crossed random effects. *Journal of Computational and Graphical Statistics*. [doi:10.1080/10618600.2026.2759707](https://doi.org/10.1080/10618600.2026.2759707)

Sterzinger, P. and Kosmidis, I. (2023). Maximum softly-penalized likelihood for mixed effects logistic regression. *Statistics and Computing*, 33(2), 53. [doi:10.1007/s11222-023-10217-3](https://doi.org/10.1007/s11222-023-10217-3)

Ubaru, S., Chen, J., and Saad, Y. (2017). Fast estimation of tr(f(A)) via stochastic Lanczos quadrature. *SIAM Journal on Matrix Analysis and Applications*, 38(4), 1075-1099. [doi:10.1137/16M1104974](https://doi.org/10.1137/16M1104974)

## Development

Developed by Jared Huling with assistance from Claude (primarily Opus 5.6) and Codex.
