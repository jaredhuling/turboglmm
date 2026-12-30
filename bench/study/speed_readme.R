# Rscript study/speed_readme.R <directory with bench_results.rds and compare_julia.log>
path <- commandArgs(TRUE)[1]
x <- readRDS(file.path(path, "bench_results.rds"))
x$model <- match(x$model, unique(x$model))
lines <- grep("  cpu ", readLines(file.path(path, "compare_julia.log")), value = TRUE)
value <- function(key) as.numeric(sub(paste0(".*  ", key, " ([^ ]+).*"), "\\1", lines))
stopifnot(length(lines) == 4, identical(sub("  cpu .*", "", lines),
          c("(1|g1)", "(1|g1)+(1|g2)", "(1+X1|g1)+(1|g2)", "InstEval")))
y <- data.frame(model = 1:4, package = "MixedModels.jl", cpu = value("cpu"), loglik = value("loglik"))
d <- rbind(x[names(y)], y)
stopifnot(all(table(d$model, d$package) == 1), nrow(d) == 16, all(d$cpu > 0), all(is.finite(d$loglik)))
print(tapply(d$loglik, d$model, function(v) diff(range(v))))
write.csv(d, "results/speed_readme.csv", row.names = FALSE)
