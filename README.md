# turboglmm

*turboglmm* fits generalized linear mixed models in R by maximum likelihood or restricted maximum likelihood (REML). Its formula syntax is that of *lme4*, and it covers the response distributions, zero-inflation models, and dispersion models that are often fitted with *glmmTMB*. It is intended for two situations in which these models can be difficult to use: data sets for which a fit takes minutes or longer, and data sets that lead to convergence warnings or implausible estimates. On crossed designs with 73,000 to 100,000 binary observations, *turboglmm* required 10 to 21 times less computing time than *glmmTMB* and 36 to 150 times less than *lme4*, at the same maximized likelihood.

The package is under development, and its interface may change.

## Installation

```r
remotes::install_github("jaredhuling/turboglmm", build_vignettes = TRUE)
```

## Example

The `cbpp` data from *lme4* record the incidence of a disease in 15 herds of cattle over four periods. We model the number of cases as binomial, with a random intercept for each herd.

```r
library(turboglmm)
data(cbpp, package = "lme4")
fit <- turboglmm(cbind(incidence, size - incidence) ~ period + (1 | herd), data = cbpp, family = binomial)
summary(fit)
diagnose(fit)
```

The function `diagnose()` reports in words whether the fit converged and whether features of the data, such as separation, a variance estimated as zero, or overdispersion, affect its interpretation. The vignette, `vignette("turboglmm")`, demonstrates tests, predictions, crossed random effects, and smooth terms.

## Models and inference

| Modeling need | Scope |
|:--|:--|
| Response distributions | Gaussian, t, binomial, beta-binomial, beta, Poisson, negative binomial (two forms), zero-truncated counts, Gamma, inverse Gaussian, Tweedie, and ordinal |
| Random effects | Nested, crossed, and multivariate, with unstructured, diagonal, compound symmetric, autoregressive, Toeplitz, and distance-based covariance matrices, or a known covariance between levels (`cov`) |
| Excess zeros and unequal dispersion | Separate models for the zero-inflation probability (`ziformula`) and the dispersion (`dispformula`), each with fixed and random effects |
| Nonlinear covariate effects | The smooth terms `s()` and `t2()` of *mgcv* |
| Estimation | Maximum likelihood or REML, which is the default for Gaussian models, with the Laplace approximation, adaptive Gauss-Hermite quadrature for one grouping factor, or a second-order correction for crossed factors (`correct_laplace()`) |
| Tests and intervals | Satterthwaite degrees of freedom for Gaussian models and between-within degrees of freedom for other mixed models; Wald, profile, and bootstrap intervals; type III and likelihood ratio tests; cluster-robust standard errors |
| Predictions and assessment | Conditional and marginal predictions with standard errors, simulation, and quantile residuals |
| Many responses | `turboglmm_many()` fits one model to each column of a matrix |
| Other packages | Methods for *emmeans*, *marginaleffects*, *performance*, *DHARMa*, and *broom*-style summaries |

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

The maximized log likelihoods of the four packages agree to within 0.015. The times for *turboglmm* include the standard errors of all parameters, and those for *MixedModels.jl*, a Julia package, exclude compilation. By default, models with one grouping factor are also compared with quadrature, which increased the time by a factor of 1.5 for the model in the first row and by a factor of 2.8 when a random slope was added.

Crossed designs in which both grouping factors have tens of thousands of levels, such as ratings of products by customers, are often impractical to fit, because the factorization on which most software relies requires time and memory that increase rapidly with the number of levels. When this factorization is predicted to take more than about 10 seconds, *turboglmm* uses an iterative method that avoids it. The following times are for simulated data with two crossed random intercepts and four threads.

| Response | Rows | Levels | Seconds |
|:--|--:|--:|--:|
| Poisson | 200,000 | 60,000 and 50,000 | 5 |
| Poisson | 1,000,000 | 100,000 and 50,000 | 16 |
| Gaussian | 3,000,000 | 200,000 and 80,000 | 22 |

The factorization was predicted to take about 47 hours for the first of these data sets. The iterative method combines the conjugate gradient method with stochastic Lanczos quadrature (Ubaru, Chen, and Saad, 2017), as studied for crossed random effects by Kündig and Sigrist (2026). It introduces a Monte Carlo error, which is measured and reported with the results; the help page `?turboglmm_control` provides details.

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

## Models with little information about the random effects

Random effects in a zero-inflation or dispersion model can be difficult to estimate, particularly when groups are small or contain mostly zeros. In these cases the Laplace approximation can be inaccurate, and software may report no likelihood or an estimate far from the maximum. We simulated 399 data sets of this type and evaluated the exact log likelihood at the estimates of *turboglmm* and *glmmTMB*.

| | Exact log likelihood more than 0.05 below that of the other package | No log likelihood reported |
|:--|:--|:--|
| *turboglmm* | 2 | 0 |
| *glmmTMB* | 78 | 60 |

The settings were chosen to be difficult, and we expect smaller differences for data that are more informative. *turboglmm* uses quadrature for these models, so it can be slower than *glmmTMB*; about 95% of the fits required less than 3 seconds, but the most difficult ones we have encountered required about a minute.

## Limitations

* With several grouping factors, inference relies on the Laplace approximation, which can underestimate the variances for binary data with few observations per level. The function `check_laplace()` estimates the size of this effect for a given model, and `correct_laplace()` reduces the bias.
* Some models with several grouping factors and random effects for zero inflation cannot be fitted reliably. A warning is given in this case.
* With a few dozen binary observations, the likelihood can have several maxima, and the highest one is not always found.
* For very large crossed designs, estimates have a small Monte Carlo error. It is at most 5% of the standard error of each estimate in most cases, and `summary()` reports it.

## References

Kündig, P. and Sigrist, F. (2026). Scalable Krylov subspace methods for generalized mixed-effects models with crossed random effects. *arXiv preprint* arXiv:2505.09552.

Sterzinger, P. and Kosmidis, I. (2023). Maximum softly-penalized likelihood for mixed effects logistic regression. *Statistics and Computing*, 33(2), 53.

Ubaru, S., Chen, J., and Saad, Y. (2017). Fast estimation of tr(f(A)) via stochastic Lanczos quadrature. *SIAM Journal on Matrix Analysis and Applications*, 38(4), 1075-1099.
