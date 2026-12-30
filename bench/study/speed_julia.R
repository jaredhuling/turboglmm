# MixedModels.jl on the same data as speed_size.R, speed_crossed.R, and speed_gaussian.R. Run after these scripts:
#   Rscript study/speed_julia.R <Julia project with MixedModels, CSV, and DataFrames>
# The data sets are generated again from the code and the seeds of the scripts, written to a temporary folder, and fitted by speed_julia.jl.
project <- commandArgs(TRUE)[1L]; out <- file.path(tempdir(), "julia"); dir.create(out); library(data.table); setDTthreads(1)
packages <- character(); turboglmm_threads <- function(...) NULL
run_grid <- function(sizes, make, formula, family, label, growth = 1.1) { if (family %in% c("gaussian", "binomial", "poisson")) for (s in sizes) { set.seed(1000 + round(log(s) * 100)); fwrite(make(s), sprintf("%s/%s_%s_%d.csv", out, label, family, as.integer(s))) }; NULL }
code <- function(file, last) { s <- paste(readLines(file.path("study", file)), collapse = "\n"); s <- sub("source(\"study/common.R\")", "invisible(NULL)", s, fixed = TRUE); eval(parse(text = substr(s, 1L, regexpr(last, s, fixed = TRUE) - 1L)), globalenv()) }
code("speed_size.R", "saveRDS"); code("speed_crossed.R", "; out <- NULL"); code("speed_gaussian.R", "\n# Peak memory")
stopifnot(length(list.files(out, pattern = "[.]csv$")) == 29L)
result <- file.path(out, "result.csv"); stopifnot(system2("julia", c(paste0("--project=", project), "--threads=1", "study/speed_julia.jl", out, result)) == 0L)
r <- as.data.frame(fread(result)); stopifnot(nrow(r) == 29L, all(is.finite(r$loglik)), all(r$time > 0)); saveRDS(r, "results/speed_julia.rds"); print(r)
