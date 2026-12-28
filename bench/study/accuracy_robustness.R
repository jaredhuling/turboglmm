# Combines the results of robustness.R and robustness.jl and adds, for each data set in which the fits do not
# all attain the same log likelihood, the exact log likelihood at each solution (exact_at() in likelihood.R).
#   Rscript bench/study/accuracy_robustness.R <output folder of robustness.R> <processes>
options(robustness.define = TRUE); here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
a <- commandArgs(TRUE); dir <- a[1]; np <- as.integer(a[2]); source(file.path(here, "likelihood.R"))
x <- readRDS(file.path(dir, "fits.rds")); res <- x$res[setdiff(names(x$res), c("best", "gap"))]; par <- x$par; j <- read.csv(file.path(dir, "julia.csv"), colClasses = "character")
index <- unique(res[c("seed", "model", "family", "rows")]); num <- function(s) as.numeric(strsplit(s, " ")[[1]]); data <- function(s) read.csv(file.path(dir, paste0(s, ".csv")))
for (i in seq_len(nrow(j))) {
    k <- match(as.integer(j$seed[i]), index$seed); bad <- j$error[i] == "true"
    r <- data.frame(index[k, c("seed", "model", "family", "rows")], package = "MixedModels.jl", error = bad, warn = bad || !j$code[i] %in% c("FTOL_REACHED", "XTOL_REACHED", "STOPVAL_REACHED", "SUCCESS"), note = FALSE, reported = NA_real_, ll = NA_real_, sd = NA_real_); q <- NULL
    if (!bad) { d <- data(j$seed[i]); b <- num(j$beta[i]); b[is.na(b)] <- 0; L <- lapply(strsplit(j$lambda[i], ";")[[1]], function(s) { v <- num(s); matrix(v, sqrt(length(v))) }); names(L) <- strsplit(j$factors[i], " ")[[1]]
        q <- list(beta = b, L = L[order(names(L))]); r$reported <- as.numeric(j$reported[i]); r$ll <- tryCatch(laplace_at(d, r$family, q$beta, q$L), error = function(e) NA_real_); r$sd <- largest_sd(d, q$L) }
    res <- rbind(res, r); par <- c(par, list(q))
}
res$gap <- ave(res$ll, res$seed, FUN = function(v) max(v, na.rm = TRUE)) - res$ll; res$exact <- NA_real_; res$range <- NA_real_
todo <- unique(res$seed[!is.na(res$gap) & res$gap > 1e-3])
# With a random-effect standard deviation in the hundreds, the mean of a count is too large for a computer number. The exact
# likelihood of such a solution is set to zero if its Laplace approximation is also more than 10 below the best one.
ex <- parallel::mclapply(todo, function(s) { i <- which(res$seed == s & is.finite(res$ll)); d <- data(s); key <- match(round(res$ll[i], 5), round(res$ll[i], 5)) # equal solutions are evaluated once, and those far below the best with one run
    v <- lapply(unique(key), function(k) vapply(seq_len(if (res$gap[i[k]] > 10) 1L else 4L), function(r) tryCatch(exact_at(d, res$family[i[k]], par[[i[k]]]$beta, par[[i[k]]]$L, 7000L + r), error = function(e) if (res$gap[i[k]] > 10) -Inf else stop(e)), 0)); names(v) <- unique(key)
    data.frame(i = i, exact = vapply(as.character(key), function(k) mean(v[[k]]), 0), range = vapply(as.character(key), function(k) if (all(is.finite(v[[k]]))) diff(range(v[[k]])) else 0, 0)) }, mc.cores = np, mc.preschedule = FALSE)
if (any(f <- vapply(ex, inherits, TRUE, "try-error"))) print(ex[f]); ex <- do.call(rbind, ex[!f]); res$exact[ex$i] <- ex$exact; res$range[ex$i] <- ex$range
res$exact.gap <- ave(res$exact, res$seed, FUN = function(v) if (all(is.na(v))) NA else max(v, na.rm = TRUE)) - res$exact
res$noise <- ave(res$range, res$seed, FUN = function(v) if (all(is.na(v))) NA else max(v, na.rm = TRUE)) # a difference below this is not distinguishable
saveRDS(res, file.path(dir, "accuracy_robustness.rds"))
print(do.call(rbind, lapply(split(res, factor(res$package, unique(res$package))), function(x) data.frame(errors = sum(x$error), missing = sum(!x$error & is.na(x$ll)), "Laplace gap > 1e-3" = sum(x$gap > 1e-3, na.rm = TRUE), silent = sum(x$gap > 1e-3 & !x$warn, na.rm = TRUE), "exact gap > 1" = sum(x$exact.gap > 1 & x$exact.gap > x$noise, na.rm = TRUE), "silent " = sum(x$exact.gap > 1 & !x$warn, na.rm = TRUE), "exact gap > 2" = sum(x$exact.gap > 2, na.rm = TRUE), sd20 = sum(x$sd > 20, na.rm = TRUE), warnings = sum(x$warn), check.names = FALSE))))
cat("data sets with different solutions:", length(todo), " median and 95% quantile of the range of four runs:", quantile(res$range, c(0.5, 0.95), na.rm = TRUE), "\n"); print(res[res$package == "turboglmm" & (res$gap > 1e-3 | res$exact.gap > 1) & !is.na(res$gap), c("seed", "family", "rows", "warn", "gap", "exact.gap", "range", "sd")], row.names = FALSE)
