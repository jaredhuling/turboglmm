# Compares the results of a new run of the accuracy studies with the stored ones. For each file and each column, the script prints
# the number of entries that differ (by more than 0.001 for numbers) and the largest difference. Run times are left out.
#   Rscript study/compare.R <folder of the new results> [folder of the stored results]
a <- commandArgs(TRUE); new <- a[1]; old <- if (length(a) > 1) a[2] else "results"; time <- "^(t|cpu|time|seconds|t[.].*)$"
flat <- function(x, name = "") if (is.data.frame(x) || (is.list(x) && !is.null(names(x)))) unlist(lapply(names(x), function(k) flat(x[[k]], c(name, k))), FALSE) else if (is.list(x)) flat(stats::setNames(x, seq_along(x)), name) else list(list(name = name[-1], x = x))
for (f in list.files(new, "^accuracy_.*[.]rds$")) {
    if (!file.exists(file.path(old, f))) { cat(f, ": no stored file\n"); next }
    A <- flat(readRDS(file.path(new, f))); B <- flat(readRDS(file.path(old, f))); key <- function(L) vapply(L, function(z) paste(z$name, collapse = "/"), ""); k <- key(A); m <- match(k, key(B)); cat("\n", f, if (anyNA(m) || length(A) != length(B)) " (different structure)", "\n", sep = "")
    r <- do.call(rbind, lapply(which(!is.na(m)), function(i) { x <- A[[i]]$x; y <- B[[m[i]]]$x; col <- utils::tail(A[[i]]$name, 1); if (grepl(time, col)) return(NULL)
        if (length(x) != length(y)) return(data.frame(column = col, entries = length(x), differ = NA, largest = NA)); if (is.numeric(x) && is.numeric(y)) { d <- abs(x - y); d[x == y] <- 0; bad <- xor(is.na(x), is.na(y)) | (!is.na(d) & d > 1e-3) } else { d <- NA; x <- as.character(x); y <- as.character(y); bad <- xor(is.na(x), is.na(y)) | (!is.na(x) & !is.na(y) & x != y) }
        data.frame(column = col, entries = length(x), differ = sum(bad), largest = if (all(is.na(d))) NA else max(d, na.rm = TRUE)) }))
    s <- do.call(rbind, lapply(split(r, factor(r$column, unique(r$column))), function(z) data.frame(column = z$column[1], entries = sum(z$entries), differ = sum(z$differ), largest = if (all(is.na(z$largest))) NA else max(z$largest, na.rm = TRUE)))); s <- s[is.na(s$differ) | s$differ > 0, ]
    if (nrow(s)) print(s, digits = 3, row.names = FALSE) else cat("no differences\n")
}
