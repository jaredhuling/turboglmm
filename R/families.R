link_codes <- c(identity = 0L, log = 1L, logit = 2L, probit = 3L, cloglog = 4L, cauchit = 5L,
                inverse = 6L, sqrt = 7L, "1/mu^2" = 8L)

# One row per response distribution: the code used by the compiled library, the
# links it allows (default first), and what its auxiliary parameters are.
family_table <- list(
    gaussian            = list(code = 0L, links = c("identity", "log", "inverse"), disp = TRUE),
    binomial            = list(code = 1L, links = c("logit", "probit", "cloglog", "cauchit", "log")),
    poisson             = list(code = 2L, links = c("log", "sqrt", "identity")),
    Gamma               = list(code = 3L, links = c("log", "inverse", "identity"), disp = TRUE),
    inverse.gaussian    = list(code = 4L, links = c("log", "1/mu^2", "inverse", "identity"), disp = TRUE),
    nbinom2             = list(code = 5L, links = c("log", "sqrt", "identity"), disp = TRUE),
    nbinom1             = list(code = 6L, links = c("log", "sqrt", "identity"), disp = TRUE),
    beta                = list(code = 7L, links = c("logit", "probit", "cloglog", "cauchit"), disp = TRUE),
    betabinomial        = list(code = 8L, links = c("logit", "probit", "cloglog", "cauchit"), disp = TRUE),
    t                   = list(code = 9L, links = c("identity", "log", "inverse"), disp = TRUE, shape = TRUE),
    truncated_poisson   = list(code = 10L, links = "log"),
    truncated_nbinom2   = list(code = 11L, links = "log", disp = TRUE),
    truncated_nbinom1   = list(code = 12L, links = "log", disp = TRUE),
    tweedie             = list(code = 13L, links = c("log", "identity", "sqrt"), disp = TRUE, shape = TRUE),
    cumulative          = list(code = 14L, links = c("logit", "probit", "cloglog", "cauchit")),
    lognormal           = list(code = 15L, links = c("log", "identity"), disp = TRUE),
    ordbeta             = list(code = 16L, links = "logit", disp = TRUE)
)

make_family <- function(name, link) {
    if (!is.character(link)) link <- deparse(link)
    ok <- family_table[[name]]$links
    if (!link %in% ok)
        stop(sprintf("link '%s' is not available for the %s family; use one of: %s", link, name,
                     paste(ok, collapse = ", ")), call. = FALSE)
    ln <- stats::make.link(link)
    structure(list(family = name, link = link, linkfun = ln$linkfun, linkinv = ln$linkinv, mu.eta = ln$mu.eta),
              class = c("turboglmm_family", "family"))
}

#' Response distributions
#'
#' These families supplement those of base R. [stats::binomial()], [stats::poisson()],
#' [stats::gaussian()], [stats::Gamma()], and [stats::inverse.gaussian()] can be used in
#' [turboglmm()] directly.
#' With mean \eqn{\mu} and dispersion parameter \eqn{\phi}, the variance is
#' \describe{
#'   \item{`nbinom2`}{\eqn{\mu + \mu^2/\phi} (\eqn{\phi} is often called theta or size)}
#'   \item{`nbinom1`}{\eqn{\mu(1 + \phi)}}
#'   \item{`beta_family`}{\eqn{\mu(1-\mu)/(1+\phi)}, for a response strictly between 0 and 1}
#'   \item{`betabinomial`}{\eqn{n\mu(1-\mu)(\phi + n)/(\phi + 1)} for the number of successes in \eqn{n} trials}
#'   \item{`t_family`}{\eqn{\phi\nu/(\nu-2)}, with estimated degrees of freedom \eqn{\nu}; an
#'     alternative to the Gaussian family that is less sensitive to outliers}
#'   \item{`lognormal`}{\eqn{\mu^2(e^\phi - 1)}, where \eqn{\phi} is the variance of the logarithm of the response, for a positive response}
#'   \item{`tweedie`}{\eqn{\phi\mu^p} with a power between 1 and 1.99 that is estimated, for a nonnegative response with exact zeros}
#' }
#' The truncated count families are for positive counts, and they specify a hurdle model
#' when combined with `ziformula`. For these families \eqn{\mu} is the mean before truncation.
#' The family `cumulative` is for an ordered factor and assumes
#' \eqn{P(Y \le k) = F(c_k - \eta)}, where \eqn{F} is the inverse link.
#' With the complementary log-log link, \eqn{F(x) = 1 - \exp(-\exp(x))}, as in `MASS::polr()` and `ordinal::clm()`. The function
#' `ordinal::clmm()` (version 2023.12-4.1) uses this function for `link = "loglog"` instead.
#'
#' The family `ordbeta` is for proportions that can equal 0 and 1 (Kubinec 2023). With \eqn{F} the inverse logit,
#' \eqn{P(Y = 0) = F(c_1 - \eta)}, \eqn{P(Y = 1) = F(\eta - c_2)}, and values in between follow the beta
#' distribution with mean \eqn{\mu = F(\eta)}. The same covariate effects thus describe all three parts, and the
#' model adds only the cutpoints \eqn{c_1 < c_2}. A cutpoint is omitted if its bound does not occur in
#' the data. Predictions of type `"response"` are for the mean of the response, which includes the values 0 and 1.
#'
#' With the log link, a `lognormal` model has the same likelihood as a Gaussian model for the logarithm of the response,
#' but its fixed effects describe the logarithm of the mean of the response. The intercept therefore differs by \eqn{\phi/2}. In
#' *glmmTMB*, the family of the same name assumes instead that the standard deviation of the response is constant.
#'
#' With the identity link for counts, and with the log link for a binary or binomial response, the mean reaches its limit
#' (zero, or a probability of 1) at a finite value of the linear predictor. Normally distributed random effects exceed this value
#' with positive probability, so that the model must specify what happens there. In this package the mean stays at the
#' limit: it is \eqn{\max(\eta, 0)} or \eqn{\exp(\min(\eta, 0))}. The maximum is replaced by the smooth function
#' \eqn{d\log(1 + e^{\eta/d})}, where \eqn{d} is 5% of the mean response for counts and 0.05 for the log link. The coefficients
#' therefore have their usual interpretation, as differences in means or logarithms of risk ratios, except for observations close to the limit.
#' For the family `tweedie` the identity link is treated in the same way. With the square-root link the mean is
#' \eqn{\eta^2}, also if \eqn{\eta} is negative.
#'
#' @references Kubinec, R. (2023). Ordered beta regression: a parsimonious, well-fitting model for continuous data
#'   with lower and upper bounds. *Political Analysis* 31(4), 519-536. \doi{10.1017/pan.2022.20}
#'
#' @param link Name of the link function.
#' @return A family object.
#' @name turboglmm_families
#' @examples
#' nbinom2()
#' cumulative("probit")
NULL
#' @rdname turboglmm_families
#' @export
nbinom2 <- function(link = "log") make_family("nbinom2", link)
#' @rdname turboglmm_families
#' @export
nbinom1 <- function(link = "log") make_family("nbinom1", link)
#' @rdname turboglmm_families
#' @export
beta_family <- function(link = "logit") make_family("beta", link)
#' @rdname turboglmm_families
#' @export
betabinomial <- function(link = "logit") make_family("betabinomial", link)
#' @rdname turboglmm_families
#' @export
t_family <- function(link = "identity") make_family("t", link)
#' @rdname turboglmm_families
#' @export
tweedie <- function(link = "log") make_family("tweedie", link)
#' @rdname turboglmm_families
#' @export
truncated_poisson <- function(link = "log") make_family("truncated_poisson", link)
#' @rdname turboglmm_families
#' @export
truncated_nbinom2 <- function(link = "log") make_family("truncated_nbinom2", link)
#' @rdname turboglmm_families
#' @export
truncated_nbinom1 <- function(link = "log") make_family("truncated_nbinom1", link)
#' @rdname turboglmm_families
#' @export
cumulative <- function(link = "logit") make_family("cumulative", link)
#' @rdname turboglmm_families
#' @export
lognormal <- function(link = "log") make_family("lognormal", link)
#' @rdname turboglmm_families
#' @export
ordbeta <- function(link = "logit") make_family("ordbeta", link)

#' @export
print.turboglmm_family <- function(x, ...) {
    cat("\nFamily:", x$family, "\nLink function:", x$link, "\n\n")
    invisible(x)
}

# With an identity link the mean of a count reaches 0 at a finite value of the linear predictor, and with a log link a
# probability reaches 1. The normal distribution of the random effects gives such values a positive probability, so the
# mean stays at its limit there. The maximum is smoothed over a width that depends on the data only (see
# within_limits() in src/families.h), and the inverse link used for fitted values contains the same transition.
limited_family <- function(family, resp) {
    count <- family$family %in% c("poisson", "nbinom2", "nbinom1", "tweedie") && family$link == "identity"
    if (!count && !(family$family == "binomial" && family$link == "log")) return(family)
    # A refit may have a different mean or a different set of positive weights.
    d <- if (count) limit_width * mean(resp$y[resp$wt > 0]) else limit_width
    if (!is.finite(d) || d <= 0) {
        link <- stats::make.link(family$link)
        family$limit <- NULL; family$linkinv <- link$linkinv; family$mu.eta <- link$mu.eta
        return(family)
    }
    soft <- function(x) d * ifelse(x > 30 * d, x / d, log1p(exp(pmin(x / d, 30))))
    family$limit <- d
    family$linkinv <- if (count) function(eta) soft(eta) else function(eta) exp(-soft(-eta))
    family$mu.eta <- if (count) function(eta) stats::plogis(eta / d) else function(eta) exp(-soft(-eta)) * stats::plogis(-eta / d)
    family
}
limit_width <- 0.05

# The parameter theta of a family made by MASS::negative.binomial(), or NULL for all other families.
fixed_theta <- function(family) {
    if (!inherits(family, "family") || is.null(family$family) || !startsWith(family$family, "Negative Binomial(")) return(NULL)
    theta <- get0(".Theta", environment(family$variance), inherits = FALSE)
    if (is.numeric(theta) && length(theta) == 1L && is.finite(theta) && theta > 0) as.numeric(theta)
}
resolve_family <- function(family, env) {
    if (is.character(family)) {
        alias <- c(beta = "beta_family", t = "t_family", ordinal = "cumulative")
        if (family %in% names(alias)) family <- alias[[family]]
        if (is.null(found <- get0(family, envir = env, mode = "function", ifnotfound = get0(family, envir = topenv(), mode = "function")))) {
            near <- names(family_table)[which.min(utils::adist(family, names(family_table)))]
            stop(sprintf("unknown family '%s'; did you mean '%s'? See ?turboglmm_families", family, near), call. = FALSE)
        }
        family <- found
    }
    if (is.function(family)) family <- family()
    if (!is.list(family) || is.null(family$family) || is.null(family$link))
        stop("'family' must be a family object, function, or name", call. = FALSE)
    name <- family$family
    if (startsWith(name, "Negative Binomial"))
        stop("use family = nbinom2(), which estimates theta; a known value of theta can be specified with dispformula = ~ 0 + offset(log(theta))", call. = FALSE)
    if (startsWith(name, "quasi"))
        stop("quasi-likelihood families have no likelihood to maximize. For overdispersion use nbinom2(), nbinom1(), ",
             "betabinomial(), or an observation-level random effect", call. = FALSE)
    if (!name %in% names(family_table))
        stop(sprintf("family '%s' is not supported; see ?turboglmm_families", name), call. = FALSE)
    make_family(name, family$link)
}

is_count <- function(name) name %in% c("poisson", "nbinom2", "nbinom1", "truncated_poisson", "truncated_nbinom2", "truncated_nbinom1")
is_truncated <- function(name) startsWith(name, "truncated")
is_binomial <- function(name) name %in% c("binomial", "betabinomial")

# Probability of a zero under the count part, and the mean of the response
# conditional on not being an extra zero.
zero_prob <- function(name, mu, phi) switch(name,
    truncated_poisson = , poisson = exp(-mu),
    truncated_nbinom2 = , nbinom2 = exp(-phi * log1p(mu / phi)),
    truncated_nbinom1 = , nbinom1 = exp(-mu / phi * log1p(phi)))
response_mean <- function(name, mu, phi, shape = NULL) {
    if (is_truncated(name)) return(mu / (1 - zero_prob(name, mu, phi)))
    if (name == "ordbeta") { p <- bound_probs(mu, shape); return(p$one + (1 - p$zero - p$one) * mu) }
    mu
}
# Probabilities of 0 and 1 in ordered beta models; `cuts` has the names "lower" and "upper", or one of them.
bound_probs <- function(mu, cuts) {
    eta <- stats::qlogis(mu); has <- function(k) k %in% names(cuts)
    list(zero = if (has("lower")) stats::plogis(cuts[["lower"]] - eta) else 0 * mu, one = if (has("upper")) stats::plogis(eta - cuts[["upper"]]) else 0 * mu)
}

# Variance of the response given the random effects (per trial for binomial
# proportions), for the part of the model without extra zeros.
response_var <- function(name, mu, phi, shape, wt, size) {
    switch(name,
        gaussian = phi / wt, t = ifelse(shape > 2, phi * shape / (shape - 2), Inf) / wt,
        binomial = mu * (1 - mu) / size, poisson = mu, Gamma = phi * mu^2 / wt, inverse.gaussian = phi * mu^3 / wt,
        nbinom2 = mu + mu^2 / phi, nbinom1 = mu * (1 + phi), beta = mu * (1 - mu) / (1 + phi),
        betabinomial = mu * (1 - mu) * (phi + size) / (phi + 1) / size, tweedie = phi * mu^shape / wt,
        lognormal = mu^2 * expm1(phi / wt),
        ordbeta = { p <- bound_probs(mu, shape); p$one + (1 - p$zero - p$one) * (mu * (1 - mu) / (1 + phi) + mu^2) - response_mean(name, mu, phi, shape)^2 },
        truncated_poisson = , truncated_nbinom2 = , truncated_nbinom1 = {
            p0 <- zero_prob(name, mu, phi); base <- sub("truncated_", "", name)
            m2 <- (response_var(base, mu, phi, shape, wt, size) + mu^2) / (1 - p0)
            m2 - (mu / (1 - p0))^2
        })
}

# Draws from the response distribution given the mean.
simulate_family <- function(name, mu, phi, shape, wt, size, pzi = NULL) {
    n <- length(mu); wt[wt == 0] <- 1 # such rows do not affect a fit, but their values must be finite
    y <- switch(name,
        gaussian = stats::rnorm(n, mu, sqrt(phi / wt)),
        t = mu + sqrt(phi / wt) * stats::rt(n, shape),
        binomial = stats::rbinom(n, size, mu),
        poisson = stats::rpois(n, mu),
        Gamma = stats::rgamma(n, shape = wt / phi, scale = mu * phi / wt),
        inverse.gaussian = {
            lam <- wt / phi; z <- stats::rnorm(n)^2
            x <- mu + mu^2 * z / (2 * lam) - mu / (2 * lam) * sqrt(4 * mu * lam * z + mu^2 * z^2)
            ifelse(stats::runif(n) <= mu / (mu + x), x, mu^2 / x)
        },
        nbinom2 = stats::rnbinom(n, mu = mu, size = phi),
        nbinom1 = stats::rnbinom(n, mu = mu, size = mu / phi),
        beta = pmin(pmax(stats::rbeta(n, mu * phi, (1 - mu) * phi), .Machine$double.eps), 1 - .Machine$double.eps),
        lognormal = stats::rlnorm(n, log(mu) - phi / (2 * wt), sqrt(phi / wt)),
        ordbeta = { p <- bound_probs(mu, shape); u <- stats::runif(n); z <- simulate_family("beta", mu, phi, NULL, wt, size); ifelse(u < p$zero, 0, ifelse(u > 1 - p$one, 1, z)) },
        betabinomial = stats::rbinom(n, size, stats::rbeta(n, mu * phi, (1 - mu) * phi)),
        truncated_poisson = stats::qpois(tr_unif(zero_prob(name, mu, phi)), mu),
        truncated_nbinom2 = stats::qnbinom(tr_unif(zero_prob(name, mu, phi)), mu = mu, size = phi),
        truncated_nbinom1 = stats::qnbinom(tr_unif(zero_prob(name, mu, phi)), mu = mu, size = mu / phi),
        tweedie = {
            ph <- phi / wt; lam <- mu^(2 - shape) / (ph * (2 - shape)); a <- (2 - shape) / (shape - 1)
            k <- stats::rpois(n, lam)
            ifelse(k == 0, 0, stats::rgamma(n, shape = pmax(k, 1) * a, scale = ph * (shape - 1) * mu^(shape - 1)))
        })
    if (!is.null(pzi)) y[stats::runif(n) < pzi] <- 0
    y
}
tr_unif <- function(p0) pmin(p0 + stats::runif(length(p0)) * (1 - p0), 1 - 1e-16)
