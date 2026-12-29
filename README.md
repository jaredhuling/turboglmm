<!-- README.md is generated from README.Rmd: knitr::knit("README.Rmd") -->



# turboglmm <img src="man/figures/logo.png" align="right" height="160" alt="The turboglmm logo: a snail whose shell is a turbocharger wheel around the curves of a mixed logistic model" />

*turboglmm* fits generalized linear mixed models in R by maximum likelihood or restricted maximum likelihood (REML). Its formula syntax is that of *lme4*, and it covers the response distributions, zero-inflation models, and dispersion models that are often fitted with *glmmTMB*. It is intended for two situations in which these models can be difficult to use: data sets for which a fit takes minutes or longer, and data sets that lead to convergence warnings or implausible estimates. On crossed designs with 73,000 to 100,000 binary observations, *turboglmm* required 10 to 21 times less computing time than *glmmTMB* and 36 to 150 times less than *lme4*, at the same maximized likelihood.

The package is under development, and its interface may change.

## Installation

```r
remotes::install_github("jaredhuling/turboglmm", build_vignettes = TRUE)
```

**Contents:** [Example](#example) · [Models and inference](#models-and-inference) · [Defaults that differ from *lme4* and *glmmTMB*](#defaults-that-differ-from-lme4-and-glmmtmb) · [Computing time](#computing-time) · [Zero inflation and dispersion](#random-effects-for-zero-inflation-and-dispersion) · [Limitations](#limitations) · [References](#references)

## Example

The `cbpp` data from *lme4* record how many cattle in each of 15 herds contracted a contagious lung disease in four successive periods. We model the number of cases as binomial, with a random intercept for each herd because herds differ in their risk.


``` r
library(turboglmm)
data(cbpp, package = "lme4")
fit <- turboglmm(cbind(incidence, size - incidence) ~ period + (1 | herd), data = cbpp, family = binomial)
summary(fit)
#> Generalized linear mixed model fit by maximum likelihood (Laplace Approximation)
#>   ['turboglmm']
#> t-tests use between-within degrees of freedom (z-tests: ddf = "asymptotic")
#>  Family: binomial  ( logit )
#> Formula: cbind(incidence, size - incidence) ~ period + (1 | herd)
#>    Data: cbpp
#> 
#>       AIC       BIC    logLik -2*log(L)  df.resid 
#>     194.1     204.2     -92.0     184.1        51 
#> 
#> Scaled residuals:
#>     Min      1Q  Median      3Q     Max 
#> -2.3818 -0.7888 -0.2024  0.5146  2.8796 
#> 
#> Random effects:
#>  Groups Name        Variance Std.Dev.
#>  herd   (Intercept) 0.4125   0.6423  
#> Number of obs: 56, groups:  herd, 15
#> 
#> Fixed effects:
#>             Estimate Std. Error df t value Pr(>|t|)    
#> (Intercept)  -1.3985     0.2325 14  -6.016 3.17e-05 ***
#> period2      -0.9923     0.3066 38  -3.236 0.002513 ** 
#> period3      -1.1287     0.3266 38  -3.455 0.001367 ** 
#> period4      -1.5803     0.4274 38  -3.697 0.000686 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Correlation of Fixed Effects:
#>         (Intr) perid2 perid3
#> period2 -0.364              
#> period3 -0.340  0.278       
#> period4 -0.261  0.212  0.196
```

The layout, the estimates, and the standard errors are those of `lme4::glmer()`. The p-values are larger, because *turboglmm* uses a t distribution with between-within degrees of freedom and *lme4* uses a normal distribution, which corresponds to infinite degrees of freedom. The p-values of *lme4* are obtained with `summary(fit, ddf = "asymptotic")`.

The coefficients are log odds ratios relative to the first period, and they indicate that the disease became less frequent. A joint test addresses whether incidence differed between periods at all.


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

The model also provides the probability that an animal contracts the disease. The function `average_predictions()` estimates this probability for each period, averaged over the differences in risk between herds, and `average_effects()` compares it with the probability in the first period.


``` r
risk <- average_predictions(fit, "period")
risk
#> Average predicted mean, averaged over the random effects
#> 
#>  period estimate std.error conf.low conf.high
#>       1   0.2160    0.0364   0.1510     0.299
#>       2   0.0970    0.0269   0.0545     0.167
#>       3   0.0861    0.0258   0.0463     0.155
#>       4   0.0573    0.0232   0.0249     0.126
#> 
#> 95% confidence intervals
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

<img src="man/figures/README-figure-1.png" alt="Estimated probability of disease in each of the four periods, with 95% confidence intervals. The probability is highest in the first period and decreases over time."  />

The estimated probability of disease decreases from 22% in the first period to 6% in the fourth. The ratio of these probabilities is 0.27, with a 95% confidence interval from 0.12 to 0.58. The vertical lines in the figure are 95% confidence intervals. Plots are *ggplot2* objects, and labels, themes, and layers can be added to them.

The function `check_fit()` states in words whether the search for the estimates converged. It also reports conditions that affect the interpretation, such as a variance that is estimated as zero, a category in which every animal or none has the outcome, or a p-value that may be too small.


``` r
check_fit(fit)
#> [ok] convergence
#>   The predicted remaining improvement in the log likelihood is 2.9e-15.
#> [ok] variance components
#>   All covariance matrices have full rank.
#> [ok] separation
#>   No sign of separation.
#> [ok] Laplace approximation
#>   The approximation changes the estimates by up to about 0.03 standard
#>   errors.
#> [ok] overdispersion
#>   The mean squared Pearson residual is 1.13.
#> [ok] tests of coefficients
#>   There is no sign that the effect of period varies between groups.
```

The following vignettes provide further guidance.

| Vignette | Content |
|:--|:--|
| `vignette("turboglmm")` | Introduction: tests with few groups, effects on the probability scale, crossed random effects, smooth terms and curves for each group |
| `vignette("coming-from-lme4")` | Corresponding calls in *lme4* and *glmmTMB*, and the reasons that results can differ |
| `vignette("treatment-effects")` | Treatment effects, with balancing weights for treatments that were not randomized |
| `vignette("ordinal")` | Ratings and other ordered categories: cumulative models, probabilities of the categories, and assessment of proportional odds |
| `vignette("cox-models")` | Times to an event: hazard ratios within groups, survival probabilities, proportional hazards, random effects compared with strata and clustered standard errors, recurrent events |
| `vignette("survey-weights")` | Mixed models for survey data: the weighted likelihood, its assumptions, and when it is not accurate |
| `vignette("planning-a-study")` | Power, smallest detectable effect, and sample size for studies with grouped data or repeated measurements |
| `vignette("troubleshooting")` | Messages about a fit, their causes, and remedies |
| `vignette("speed")` | Computing time and memory in comparison with *glmmTMB* and *lme4*, and settings for large data |
| `vignette("accuracy")` | How often the maximum is found, the accuracy of the approximations, and error rates of tests |

## Models and inference

| Modeling need | Scope |
|:--|:--|
| Response distributions | Gaussian, t, binomial, beta-binomial, beta, ordered beta for proportions that include 0 and 1, Poisson, negative binomial (two forms), zero-truncated counts, Gamma, lognormal, inverse Gaussian, and Tweedie |
| Ordinal outcomes | Cumulative logit, probit, complementary log-log, and Cauchy models for ordered categories (`family = cumulative()`), with any of the random effects below, the probability of each category, and treatment effects on these probabilities |
| Random effects | Nested, crossed, and multivariate, with unstructured, diagonal, compound symmetric, autoregressive, and Toeplitz covariance matrices, or a known covariance between levels (`cov`) |
| Processes in time and space | For all response distributions, random effects at irregular times or spatial coordinates with exponential, squared-exponential, or Matérn correlation, such as `exp(time \| id)` and `mat(x + y \| 1)`, with predictions at new times and locations |
| Many correlated coefficients | Reduced-rank covariance matrices such as `rr(0 + species \| site, d = 2)`, for the joint analysis of many species, items, or outcomes, with loadings and scores from `latent_factors()` |
| Correlated residuals | For Gaussian models, `correlation` with autoregressive, exponential, squared-exponential, Matérn, compound symmetric, Toeplitz, and unstructured correlation, for repeated measures, irregular times, and spatial coordinates |
| Excess zeros and unequal dispersion | Separate models for the zero-inflation probability (`ziformula`) and the dispersion (`dispformula`), each with fixed and random effects |
| Times to an event | Cox models for `Surv(time, status)` and `Surv(start, stop, status)` with nested and crossed random effects, `strata()`, late entry, tied times, and weights, estimated by adaptive quadrature for one grouping factor and by the Laplace approximation for several. Survival probabilities, expected numbers of recurrent events, and their averages over a population. A test and plot of proportional hazards. |
| Nonlinear covariate effects | The smooth terms `s()` and `t2()` of *mgcv*, including one random curve for each group, as in `s(x) + s(x, id, bs = "fs")`, with thousands of groups |
| Estimation | Maximum likelihood or REML, which is the default for Gaussian models, with the Laplace approximation, adaptive Gauss-Hermite quadrature for one grouping factor, or a second-order correction for crossed factors (`correct_laplace()`) |
| Tests of terms and contrasts | `test_effects()`: Wald tests with small-sample degrees of freedom (Satterthwaite or Kenward-Roger for Gaussian models, between-within for others), likelihood ratio, score, and parametric bootstrap tests, and a sign-flip score test that does not require the variances and correlations to be correct. `check_fit()` and `check_tests()` examine whether the p-values are reliable |
| Effect sizes | `average_effects()`: risk differences, risk ratios, odds ratios, and slopes for a population, with standard errors |
| Treatments that were not randomized | `average_effects()` with `balancing_weights`, an augmented inverse probability weighted (AIPW) estimator, which requires that either the model or the weights are correct and adjusts for unmeasured differences between clusters when treatment varies within them |
| Survey data | `svyglmm()`: sampling weights at each stage of a design from `survey::svydesign()`, for nested random intercepts and slopes, with standard errors that use the strata and the primary sampling units |
| Tests of random effects | `test_random()`, with a reference distribution that accounts for the boundary at zero |
| Intervals and standard errors | Wald, profile likelihood (including standard deviations and correlations), and bootstrap intervals; cluster-robust standard errors |
| Predictions and assessment | Conditional and marginal predictions with standard errors, simulation, quantile residuals, and diagnostic plots |
| Influence of single groups | `influence()`: changes of the estimates and Cook's distance when each group is left out |
| Many responses | `turboglmm_many()` fits one model to each column of a matrix |
| Other packages | Methods for *car*, *emmeans*, *marginaleffects*, *performance*, *DHARMa*, and *broom*-style summaries |

## Defaults that differ from *lme4* and *glmmTMB*

Estimates and p-values can differ from those of *lme4* and *glmmTMB* for the same model, because some defaults are different.

| Default | Reason | To obtain the other behavior |
|:--|:--|:--|
| Models with one grouping factor use adaptive quadrature when it changes the estimates | The Laplace approximation can be inaccurate for binary data and small counts with few observations per group | `nAGQ = 1` |
| Tests of fixed effects use a t distribution, with between-within degrees of freedom for models that are not Gaussian | Normal tests reject too often when a covariate varies between a small number of groups | `summary(fit, ddf = "asymptotic")` |
| Fits by quadrature report the conditional means of the random effects, with their exact conditional variances | The modes that are usually reported can differ from the means when groups are small, and variances based on the curvature at the mode tend to be too small | `nAGQ = 1` |
| Gaussian models use REML, as in `lme4::lmer()` but not in *glmmTMB* | Maximum likelihood underestimates the variances when there are few groups | `REML = FALSE` |
| Binary and binomial models with separation are refitted with the mild penalty of Sterzinger and Kosmidis (2023), and a message reports this | The maximum likelihood estimates are infinite | `control = turboglmm_control(separation = "warn")` |

## Computing time

The table reports CPU seconds with one thread for models that use the Laplace approximation (`nAGQ = 1`) in all four packages. The first three rows use simulated binary data with 100,000 rows, 5 covariates, and grouping factors with 2,000 and 200 levels. The last row uses the `InstEval` data from *lme4*, which contain 73,421 ratings of lecturers by students, with a dichotomized rating as the response.

| Random effects | *turboglmm* | MixedModels.jl 5.15 | glmmTMB | lme4 2.1-0 |
|---|---|---|---|---|
| `(1 \| g1)` | 0.49 | 1.0 | 5.4 | 16 |
| `(1 \| g1) + (1 \| g2)` | 0.76 | 3.4 | 16 | 103 |
| `(1 + X1 \| g1) + (1 \| g2)` | 1.2 | 6.6 | 21 | 176 |
| `(1 \| s) + (1 \| d) + (1 \| dept)` | 2.2 | 15 | 22 | 80 |

The maximized log likelihoods of the four packages agree to within 0.015. The times for *turboglmm* include the standard errors of all parameters, and those for *MixedModels.jl*, a Julia package, exclude compilation. All packages were used with their default settings. For *lme4* these include checks of convergence that require many further evaluations of the likelihood. Ben Bolker [repeated the comparison](https://math.mcmaster.ca/~bolker/misc/turboglmm_notes.md) on another computer and found that *lme4* requires 1.6 to 8 times less time for these models with the optimizer `bobyqa` and without these checks, in which case it does not compute the Hessian. By default, models with one grouping factor are also compared with quadrature, which increased the time by a factor of 1.5 for the model in the first row and by a factor of 2.8 when a random slope was added.

Crossed designs in which both grouping factors have tens of thousands of levels, such as ratings of products by customers, are often impractical to fit, because the factorization on which most software relies requires time and memory that increase rapidly with the number of levels. When this factorization is predicted to take more than about one minute, *turboglmm* uses an iterative method that avoids it. The following times are for simulated data with two crossed random intercepts and four threads.

| Response | Rows | Levels | Seconds |
|:--|--:|--:|--:|
| Poisson | 200,000 | 60,000 and 50,000 | 6 |
| Poisson | 1,000,000 | 100,000 and 50,000 | 15 |
| Gaussian | 3,000,000 | 200,000 and 80,000 | 26 |

The factorization was predicted to take about 47 hours for the first of these data sets. The iterative method combines the conjugate gradient method with stochastic Lanczos quadrature (Ubaru, Chen, and Saad, 2017), as studied for crossed random effects by Kündig and Sigrist (2026). It introduces a Monte Carlo error, which was at most 0.2% of the standard error of each estimate in these three fits. This error is reported with the results; the help page `?turboglmm_control` provides details.

Models with smooth terms can also be fitted with *mgcv*. The following times are for a linear term, two smooths, and a random intercept.

| Response | Rows | Groups | *turboglmm* | `gam()` | `bam(discrete = TRUE)` |
|---|---|---|---|---|---|
| Gaussian | 10,000 | 100 | 0.07 | 10 | **0.05** |
| Gaussian | 10,000 | 1,000 | **0.17** | not run | 4.7 |
| Gaussian | 100,000 | 100 | 0.29 | not run | **0.12** |
| Gaussian | 100,000 | 2,000 | **0.82** | not run | 28 |
| binary | 10,000 | 100 | 0.20 | 5.3 | **0.07** |
| binary | 10,000 | 1,000 | **0.27** | not run | 7.3 |
| binary | 100,000 | 100 | 2.3 | not run | **0.25** |
| binary | 100,000 | 2,000 | **2.3** | not run | 47 |

The function `bam()` is preferable when there are few groups, and *turboglmm* requires less time when there are many. The documentation of *mgcv* notes that `gam()` does not exploit the sparsity of random effects, which is a likely reason for this pattern. In addition, *mgcv* provides many types of smooths that are not available here.

## Random effects for zero inflation and dispersion

A random effect in the zero-inflation model describes how the probability of an additional zero varies between groups. It is difficult to estimate, particularly when groups are small or contain mostly zeros, because each group then provides almost no information about its own probability. The same applies to random effects in the model for the dispersion. In these cases the Laplace approximation can be inaccurate, and software may report no likelihood or an estimate far from the maximum. We simulated 400 data sets of this type, of which 398 had enough nonzero responses to be used, and evaluated the exact log likelihood at the estimates of *turboglmm* and *glmmTMB*. The table shows for how many of the 398 data sets it was more than 0.1 below the highest value that was found. With a difference of 0.1, an estimate can deviate by up to about half a standard error.



|                                 | More than 0.1 below the best| Of these, without a warning|
|:--------------------------------|----------------------------:|---------------------------:|
|turboglmm, default               |                            1|                           1|
|turboglmm, Laplace approximation |                           58|                          22|
|glmmTMB (Laplace approximation)  |                           65|                          22|



With the Laplace approximation the two packages are similar, and most of the improvement is due to the quadrature that *turboglmm* uses by default for these models. The settings were chosen to be difficult, and we expect smaller differences for data that are more informative. Quadrature requires more time, so that *turboglmm* can be slower than *glmmTMB*. About 95% of the fits required less than 3 seconds, and the longest one 16 seconds. The vignette on [robustness, convergence, and accuracy](https://jaredhuling.org/turboglmm/articles/accuracy.html) reports how often each package attained the maximum for other types of models, and it includes the data sets in which *turboglmm* did not attain it.

## Limitations

* With several grouping factors, inference relies on the Laplace approximation, which can underestimate the variances for binary data with few observations per level. The function `check_laplace()` estimates the size of this effect for a given model, and `correct_laplace()` reduces the bias.
* If a model has several grouping factors and also random effects for zero inflation, the fit can be slow or end with a warning that the search did not converge. Its estimates should then not be used. A model with a constant or a covariate in `ziformula` in place of the random effect is easier to estimate.
* In small data sets, for example with 40 binary observations, the likelihood can have several maxima, and the highest one is not always found. It was missed in 4 of 996 simulated data sets with 40 to 500 binary or count observations, which are described in the vignette on accuracy.
* The computing time of a process in time or space increases with the cube of the number of positions in a group. Repeated measures with many groups are fast, while a single spatial field with a few thousand locations takes minutes.
* For very large crossed designs, estimates have a small Monte Carlo error. It is usually below 1% of the standard error of each estimate, and `summary()` reports it.

## References

Kündig, P. and Sigrist, F. (2026). Scalable Krylov subspace methods for generalized mixed-effects models with crossed random effects. *arXiv preprint* arXiv:2505.09552.

Sterzinger, P. and Kosmidis, I. (2023). Maximum softly-penalized likelihood for mixed effects logistic regression. *Statistics and Computing*, 33(2), 53.

Ubaru, S., Chen, J., and Saad, Y. (2017). Fast estimation of tr(f(A)) via stochastic Lanczos quadrature. *SIAM Journal on Matrix Analysis and Applications*, 38(4), 1075-1099.

## Development

Developed by Jared Huling. Development was assisted by Claude, primarily Opus 5.6.
