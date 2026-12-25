# turboglmm

Fast and robust generalized linear mixed models for R. This is a development version, and its interface may change.

```r
library(turboglmm)
data(cbpp, package = "lme4")
fit <- turboglmm(cbind(incidence, size - incidence) ~ period + (1 | herd), data = cbpp, family = binomial)
summary(fit)
diagnose(fit)       # convergence, separation, overdispersion, accuracy of the Laplace approximation
```

## What it fits

* **Responses:** Gaussian, t, binomial, beta-binomial, beta, Poisson, negative binomial (two forms), zero-truncated counts, Gamma, inverse Gaussian, Tweedie, and ordinal. Zero inflation (`ziformula`) and dispersion models (`dispformula`) may contain fixed and random effects.
* **Random effects:** nested, crossed, and multivariate, with unstructured, diagonal, compound symmetric, autoregressive, Toeplitz, and distance-based covariance matrices, or a known covariance between levels (`cov`).
* **Smooth terms:** `s()` and `t2()` from mgcv.
* **Estimation:** maximum likelihood or REML (the default for Gaussian models), with the Laplace approximation, adaptive Gauss-Hermite quadrature for one grouping factor, or a second-order correction for crossed factors (`correct_laplace()`). When a covariate predicts a binary response perfectly, a mild penalty keeps the estimates finite.
* **Inference:** Wald, profile, and bootstrap intervals, Satterthwaite and between-within degrees of freedom (the defaults for Gaussian and other mixed models), type III tests, likelihood ratio tests, cluster-robust standard errors, conditional and marginal predictions with standard errors, simulation, quantile residuals, and support for emmeans, marginaleffects, performance, DHARMa, and broom.
* **Many responses:** `turboglmm_many()` fits one model to each column of a matrix.

## How it works

The Laplace approximation is maximized with its exact analytic gradient. One grouping factor is eliminated block by block, and the remaining system is factorized with a dense or sparse Cholesky decomposition, whichever is cheaper. Loops over observations and groups run in parallel through OpenMP, and results do not depend on the number of threads. Starting values come from fastglm.

## Speed

CPU seconds with one thread on an Apple computer. All packages maximize the same Laplace approximation. The first three rows are simulated binary data with 100,000 rows, 5 covariates, and 2,000 and 200 groups. The last is `InstEval` from lme4 (73,421 rows) with the response dichotomized.

| Random effects | turboglmm | MixedModels.jl 5.15 | glmmTMB | lme4 2.1-0 |
|---|---|---|---|---|
| `(1 \| g1)` | 0.49 | 1.0 | 5.4 | 16 |
| `(1 \| g1) + (1 \| g2)` | 0.76 | 3.4 | 16 | 103 |
| `(1 + X1 \| g1) + (1 \| g2)` | 1.2 | 6.6 | 21 | 176 |
| `(1 \| s) + (1 \| d) + (1 \| dept)` | 2.2 | 15 | 22 | 80 |

The log likelihoods agree to the digits printed by the scripts, except that lme4 stops 0.015 lower in the third row. turboglmm also computes the Hessian of all parameters within the time shown; MixedModels.jl does not, and its times exclude compilation. These fits use `nAGQ = 1`. The machine was busy with other work, so CPU time is reported in place of elapsed time. The scripts are in `bench/`.

Two other R packages are called fastglmm. In a separate run on one thread, with 100,000 rows except for `InstEval`:

| Model | this package | [Lenartowicz](https://github.com/pawlenartowicz/glmm) 0.10.0 (Rust, Laplace) | [Hoffman](https://github.com/GabrielHoffman/fastglmm) 0.4.27 (PQL) |
|---|---|---|---|
| Gaussian, `(1 \| g1)` | 0.11 | **0.01** | 0.08 |
| binary, `(1 \| g1)` | 0.28 | 0.18 | **0.17** |
| Poisson, `(1 \| g1)` | **0.19** | 0.30 | 0.25 |
| binary, `(1 + X1 \| g1)` | 0.36 | **0.32** | not supported |
| binary, `(1 \| g1) + (1 \| g2)` | **0.64** | 0.74 | not supported |
| binary, `(1 + X1 \| g1) + (1 \| g2)` | **1.1** | 1.5 | not supported |
| binary, `InstEval`, three factors | **2.2** | 18 | not supported |

The log likelihoods of this package and of Lenartowicz's agree. PQL is a different approximation, so its times for the binary and Poisson models are not for the same task. For Gaussian models, about a fifth of the time here is the optimization; the rest is setup, starting values, and row-level results.

The default, `nAGQ = "auto"`, takes longer than `nAGQ = 1` for models with one grouping factor: 0.42 against 0.27 seconds for the binary `(1 | g1)` model above, and 0.97 against 0.34 seconds for `(1 + X1 | g1)`.

Smooth terms, compared with mgcv 1.9-3, for two smooths and a random intercept (`~ w + s(x) + s(z)`):

| Response | Rows | Groups | turboglmm | `gam()` | `bam(discrete = TRUE)` |
|---|---|---|---|---|---|
| Gaussian | 10,000 | 100 | 0.07 | 10 | **0.05** |
| Gaussian | 10,000 | 1,000 | **0.17** | not run | 4.7 |
| Gaussian | 100,000 | 100 | 0.29 | not run | **0.12** |
| Gaussian | 100,000 | 2,000 | **0.82** | not run | 28 |
| binary | 10,000 | 100 | 0.20 | 5.3 | **0.07** |
| binary | 10,000 | 1,000 | **0.27** | not run | 7.3 |
| binary | 100,000 | 100 | 2.3 | not run | **0.25** |
| binary | 100,000 | 2,000 | **2.3** | not run | 47 |

`bam()` is faster with few groups, and turboglmm with many. mgcv has many kinds of smooths that turboglmm does not. The fitted values are nearly, but not exactly, the same, because `bam()` rounds the covariates.

## Robustness

`bench/parts.R` fits random effects in the zero-inflation or dispersion model to data with little information about them. Judged by the exact likelihood at the estimates, in 399 data sets that were not used in development, glmmTMB was more than 0.05 below the better of the two fits in 78 and gave no log likelihood in 60. turboglmm was below in 2 and always gave one. In the worse of these (3.5 lower), the higher likelihood belongs to infinite zero-inflation coefficients. In the hardest cases the quadrature makes turboglmm slower than glmmTMB.

## Limitations

* Random effects in `ziformula` and `dispformula` need more information than those in the main formula. With few zeros or small groups, a fit can take from a few seconds to about a minute. With several grouping factors, quadrature is not available and some of these fits fail, with a warning.
* Quadrature is available only for one grouping factor with at most three coefficients per level. The default, `nAGQ = "auto"`, uses it when it changes the estimates. Models with several factors use the Laplace approximation; `check_laplace()` shows whether that matters.
* With a few dozen binary observations, the likelihood can have several maxima, and turboglmm does not always find the highest one.
* When the smaller crossed factors have more than about 10,000 levels and these are heavily connected, memory grows with the square of their number and time with its cube. turboglmm stops before allocating more than 70% of the installed memory (`options(turboglmm.memory_gb = )` changes this) and says when a fit is expected to take more than two minutes.
