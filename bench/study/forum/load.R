# Reads the data that extract.py has found. Only calls that build a data frame are evaluated, since the text comes from public posts.
ok <- c("structure","list","c","-","(",":","NULL","NA","factor","{")
safe <- function(e) if (is.call(e)) { f <- e[[1]]; is.name(f) && as.character(f) %in% ok && all(vapply(as.list(e)[-1], safe, TRUE)) } else is.atomic(e) || is.null(e) || (is.name(e) && as.character(e) %in% c("NA","T","F",""))
for (f in Sys.glob("q/*.txt")) { x <- paste(readLines(f, warn=FALSE), collapse="\n"); x <- gsub(",? *\\.internal\\.selfref *= *<pointer[^>]*>", "", x); x <- gsub("\n\\+ ", "\n", x)
  e <- tryCatch(parse(text=x, keep.source=FALSE), error=function(e) NULL); if (is.null(e) || length(e)!=1) { cat(f,"not parsed\n"); next }; if (!safe(e[[1]])) { cat(f,"other functions\n"); next }
  d <- tryCatch(as.data.frame(eval(e[[1]], baseenv())), error=function(e) NULL); if (is.null(d)) { cat(f,"not a data frame\n"); next }; saveRDS(d, sub("txt$","rds",f)); cat(f, nrow(d), "x", ncol(d), ":", substr(paste(names(d),collapse=" "),1,110), "\n") }
k <- read.csv(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "checksums.csv")); same <- unname(tools::md5sum(k$file)) == k$md5
if (all(same %in% TRUE)) cat("All", nrow(k), "data sets are the same as in the vignette.\n") else cat("Changed or not available:", k$file[!same %in% TRUE], "\n")
