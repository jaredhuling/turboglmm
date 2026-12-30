# Evaluate all three fits with the same integral over the random intercept.
# Run from bench/ after speed_size.R.
source("study/common.R")
# Use the generators from speed_size.R without running its timings again.
generators <- parse("study/speed_size.R")
eval(generators[[2L]])
eval(generators[[3L]])
score <- function(m, p, fam, d) {
    gamma <- fam == "Gamma"
    if (p == "glmmTMB") {
        b <- fixef(m)$cond; sd <- sqrt(VarCorr(m)$cond$g[1])
    } else {
        b <- fixef(m); sd <- sqrt(VarCorr(m)$g[1])
    }
    a <- if (gamma) 1/sigma(m)^2 else if (p=="lme4") getME(m,"glmer.nb.theta") else sigma(m)
    eta <- b[1]+d$x1*b[2]+d$x2*b[3]
    grp <- split(seq_len(nrow(d)),d$g)
    ll <- vapply(grp, function(i) {
        y <- d$y[i]; x <- eta[i]
        score <- function(u) {
            mu <- exp(x+u)
            sum(if(gamma) a*(y/mu-1) else a*(y-mu)/(a+mu)) - u/sd^2
        }
        u <- uniroot(score,c(-20,20),tol=1e-12)$root
        mu <- exp(x+u)
        H <- sum(if(gamma) a*y/mu else a*mu*(a+y)/(a+mu)^2) + 1/sd^2
        E <- sum(if(gamma) rep(a,length(i)) else a*mu/(a+mu)) + 1/sd^2
        density <- function(u) {
            mu <- exp(x+u)
            sum(if (gamma) dgamma(y,shape=a,rate=a/mu,log=TRUE) else dnbinom(y,size=a,mu=mu,log=TRUE)) + dnorm(u,0,sd,log=TRUE)
        }
        top <- density(u)
        g <- function(z) vapply(z, function(k) exp(density(u+k/sqrt(H))-top), 0)
        exact <- integrate(g, -Inf, Inf, rel.tol=1e-10)$value
        c(observed=top+0.5*log(2*pi/H), expected=top+0.5*log(2*pi/E), integrated=top+log(exact)-log(H)/2)
    },numeric(3))
    c(reported=as.numeric(logLik(m)),rowSums(ll),sd=sd,shape=a,b)
}

compare <- function(fam) {
    set.seed(1000 + round(log(20000) * 100))
    d <- data1(20000, 500, fam)
    f <- y ~ x1 + x2 + (1 | g)
    z <- lapply(packages, function(p) {
        m <- fit_with(p, f, d, fam)
        l <- score(m, p, fam, d)
        data.frame(family = if (fam == "Gamma") "Gamma" else "Negative binomial",
                   package = p, reported = l[["reported"]], integrated = l[["integrated"]])
    })
    F <- if (fam == "Gamma") Gamma("log") else turboglmm::nbinom2()
    auto <- turboglmm(f, d, F)
    refit <- turboglmm(f, d, F, nAGQ = 31)
    print(auto$fit$quadrature_check)
    print(score(refit, "turboglmm", fam, d), digits = 12)
    do.call(rbind, z)
}
write.csv(rbind(compare("Gamma"), compare("nbinom2")), "results/speed_likelihood.csv", row.names = FALSE)
