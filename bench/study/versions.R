# The versions of R and of the packages that are used by the studies of the accuracy vignette.
#   Rscript study/versions.R <output file>
l <- readLines("published.R"); i <- grep("if (!interactive", l, fixed = TRUE); e <- new.env(); eval(parse(text = l[seq_len(i - 1)]), e)
main <- c("turboglmm", "lme4", "glmmTMB", "mgcv", "TMB", "Matrix", "Rcpp"); p <- c(main, setdiff(sort(unique(vapply(e$models, `[[`, "", 1L))), c(main, "datasets")))
v <- vapply(p, function(k) tryCatch(as.character(utils::packageVersion(k)), error = function(e) "not installed"), ""); j <- tryCatch(system2("julia", "--version", stdout = TRUE, stderr = FALSE), error = function(e) "julia not installed", warning = function(w) "julia not installed")
m <- readLines("julia/Manifest.toml"); m <- m[grep("deps.MixedModels]]", m, fixed = TRUE):length(m)]; m <- gsub("[^0-9.]", "", m[grep("^version", m)[1]])
d <- data.frame(name = c("R", "Julia", "MixedModels.jl", p), version = c(paste(R.version$major, R.version$minor, sep = "."), sub("julia version ", "", j), m, v), row.names = NULL)
write.csv(d, commandArgs(TRUE)[1], row.names = FALSE); print(d); if (any(v == "not installed")) cat("\nTo install:", paste(names(v)[v == "not installed"], collapse = " "), "\n")
