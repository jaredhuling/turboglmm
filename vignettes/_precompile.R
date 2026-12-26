# Compiles the vignettes whose results take long to compute. Run from the package folder:
#   Rscript vignettes/_precompile.R [name ...]
# The studies are in bench/study and are run from bench/, for example Rscript study/speed_size.R.
args <- commandArgs(trailingOnly = TRUE); inputs <- list.files("vignettes", pattern = "\\.Rmd\\.orig$"); if (length(args)) inputs <- inputs[sub("\\.Rmd\\.orig$", "", inputs) %in% args]
old <- setwd("vignettes"); for (f in inputs) knitr::knit(f, sub("\\.orig$", "", f), envir = new.env(parent = globalenv()), quiet = TRUE); setwd(old)
