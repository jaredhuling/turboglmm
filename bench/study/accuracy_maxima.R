# Data sets in which the Laplace approximation has a maximum with a standard deviation above 20 and an ordinary
# one: which of the two has the higher exact log likelihood? Candidates are the solutions of all fits in the
# output folder of robustness.R. A candidate counts as a maximum if a search that starts there, with the plain R
# function laplace_at(), does not raise the log likelihood by more than 0.001.
#   Rscript bench/study/accuracy_maxima.R <output folder of robustness.R> <processes> <output file>
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])); source(file.path(here, "likelihood.R")); a <- commandArgs(TRUE); dir <- a[1]
x <- readRDS(file.path(dir, "fits.rds")); res <- x$res; res$i <- seq_len(nrow(res)); res <- res[res$family == "binomial" & is.finite(res$ll), ]
is_maximum <- function(d, fam, q) {
    s <- sd(d$x); k <- ncol(q$L$a); A <- t(qr.R(qr(t(q$L$a), tol = 0))); if (k == 2L) A[2, ] <- A[2, ] * s; p <- c(q$beta * c(1, s, 1), A[lower.tri(A, TRUE)], if (!is.null(q$L$b)) q$L$b[1, 1])
    f <- function(p) { M <- matrix(0, k, k); M[lower.tri(M, TRUE)] <- p[3 + seq_len(k * (k + 1) / 2)]; if (k == 2L) M[2, ] <- M[2, ] / s; v <- tryCatch(laplace_at(d, fam, p[1:3] / c(1, s, 1), c(list(a = M), if (!is.null(q$L$b)) list(b = matrix(p[length(p)])))), error = function(e) NA); if (is.finite(v)) -v else 1e10 }
    v0 <- v <- f(p); stopifnot(abs(v0) < 1e9); for (r in 1:4) { z <- nlminb(p, f, control = list(eval.max = 2000, iter.max = 500, rel.tol = 1e-12, x.tol = 1e-9)); gain <- v - z$objective; if (gain > 0) { p <- z$par; v <- z$objective }; if (gain < 1e-6) break }
    v0 - v < 1e-3
}
r <- parallel::mclapply(split(res, res$seed), function(z) {
    if (!any(z$sd > 20) || !any(z$sd <= 20)) return(NULL); d <- read.csv(file.path(dir, paste0(z$seed[1], ".csv")))
    top <- function(z) { z <- z[order(-z$ll), ]; for (j in seq_len(nrow(z))) if (is_maximum(d, "binomial", x$par[[z$i[j]]])) return(z[j, ]); NULL }
    e <- top(z[z$sd > 20, ]); o <- top(z[z$sd <= 20, ]); if (is.null(e) || is.null(o)) return(NULL); ex <- function(i) mean(vapply(1:4, function(k) exact_at(d, "binomial", x$par[[i]]$beta, x$par[[i]]$L, 9000L + k), 0))
    data.frame(seed = z$seed[1], rows = z$rows[1], sd.extreme = e$sd, sd.ordinary = o$sd, laplace.advantage = e$ll - o$ll, exact.advantage = ex(e$i) - ex(o$i)) }, mc.cores = as.integer(a[2]), mc.preschedule = FALSE)
if (any(e <- vapply(r, inherits, TRUE, "try-error"))) print(r[e]); r <- do.call(rbind, r[!e]); saveRDS(r, a[3]); print(r, digits = 3, row.names = FALSE)
for (k in c(-Inf, 0, 1, 3, 5)) cat("Laplace advantage of the extreme maximum above", k, ": ordinary one better by the exact likelihood in", sum(r$exact.advantage < 0 & r$laplace.advantage > k), "of", sum(r$laplace.advantage > k), "\n")
