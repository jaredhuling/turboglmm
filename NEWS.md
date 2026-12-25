# turboglmm 0.0.1

First development version.

* Fits generalized linear mixed models by maximum likelihood or REML. REML is the default for Gaussian models with the identity link.
* Quadrature is chosen automatically for models with one grouping factor when the Laplace approximation is not accurate enough, and uses its exact gradient.
* Rows of Gaussian models that share all grouping levels are reduced to an equivalent smaller problem.
* `turboglmm()` refits binary and binomial models with a mild penalty when it detects separation, and warns about infinite estimates in count models.
* `correct_laplace()` adds the second-order term to the Laplace approximation, for models with crossed random effects.
* `cluster_robust()` gives cluster-robust standard errors; between-within degrees of freedom are the default for tests in mixed models that are not Gaussian, so p-values are larger than those of lme4 and glmmTMB when there are few groups (`ddf = "asymptotic"` gives normal tests); `predict(marginal = TRUE)` averages over the random effects.
* Random effects are allowed in `ziformula` and `dispformula`. With one grouping factor, quadrature replaces the Laplace approximation where the latter breaks down.
* `turboglmm_many()` fits one model to many responses.
* Smooth terms `s()` and `t2()` from mgcv.
* Methods for emmeans, marginaleffects, insight, performance, and generics (`tidy()`, `glance()`).
* Crossed models that need more memory than is available stop with an explanation, and very long fits are announced.
