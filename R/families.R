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
    cumulative          = list(code = 14L, links = c("logit", "probit", "cloglog", "cauchit"))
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
#'   \item{`tweedie`}{\eqn{\phi\mu^p} with estimated power \eqn{1<p<2}, for a nonnegative response with exact zeros}
#' }
#' The truncated count families are for positive counts, and they specify a hurdle model
#' when combined with `ziformula`. For these families \eqn{\mu} is the mean before truncation.
#' The family `cumulative` is for an ordered factor and assumes
#' \eqn{P(Y \le k) = F(c_k - \eta)}, where \eqn{F} is the inverse link.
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

#' @export
print.turboglmm_family <- function(x, ...) {
    cat("\nFamily:", x$family, "\nLink function:", x$link, "\n\n")
    invisible(x)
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
        stop("use family = nbinom2(), which estimates theta", call. = FALSE)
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
response_mean <- function(name, mu, phi) if (is_truncated(name)) mu / (1 - zero_prob(name, mu, phi)) else mu

# Variance of the response given the random effects (per trial for binomial
# proportions), for the part of the model without extra zeros.
response_var <- function(name, mu, phi, shape, wt, size) {
    switch(name,
        gaussian = phi / wt, t = ifelse(shape > 2, phi * shape / (shape - 2), Inf) / wt,
        binomial = mu * (1 - mu) / size, poisson = mu, Gamma = phi * mu^2 / wt, inverse.gaussian = phi * mu^3 / wt,
        nbinom2 = mu + mu^2 / phi, nbinom1 = mu * (1 + phi), beta = mu * (1 - mu) / (1 + phi),
        betabinomial = mu * (1 - mu) * (phi + size) / (phi + 1) / size, tweedie = phi * mu^shape / wt,
        truncated_poisson = , truncated_nbinom2 = , truncated_nbinom1 = {
            p0 <- zero_prob(name, mu, phi); base <- sub("truncated_", "", name)
            m2 <- (response_var(base, mu, phi, shape, wt, size) + mu^2) / (1 - p0)
            m2 - (mu / (1 - p0))^2
        })
}

# Draws from the response distribution given the mean.
simulate_family <- function(name, mu, phi, shape, wt, size, pzi = NULL) {
    n <- length(mu)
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
