# Runs published.R or parts.R and saves their results in place of printing them. Run from bench/:
#   Rscript study/accuracy_bench.R published <output file>
#   Rscript study/accuracy_bench.R parts <output file> <data sets> <first seed> <processes>
arg <- commandArgs(TRUE); what <- arg[1]; out <- arg[2]; x <- readLines(paste0(what, ".R"))
if (what == "published") {
    i <- grep("^if \\(!interactive", x); eval(parse(text = x[seq_len(i - 1)]))
    r <- lapply(names(models), function(k) tryCatch(fit_one(k), error = function(e) list(row = NULL, notes = conditionMessage(e)))); names(r) <- names(models); saveRDS(r, out)
}
if (what == "parts") {
    N <- as.integer(arg[3]); first0 <- as.integer(arg[4]); np <- as.integer(arg[5]); i <- grep("^a <- commandArgs", x); j <- grep("^res <- ", x); eval(parse(text = x[setdiff(seq_len(j - 1), i)]))
    res <- do.call(rbind, parallel::mclapply(first0 + seq_len(N) - 1L, one, mc.cores = np)); res$gap <- res$best - res$exact; saveRDS(res, out)
}
