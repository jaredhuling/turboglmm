#' @importFrom stats anova coef confint deviance df.residual drop1 family fitted formula logLik model.frame model.matrix nobs predict residuals sigma simulate terms vcov weights
NULL

#' @keywords internal
#' @useDynLib turboglmm, .registration = TRUE
#' @importFrom Rcpp evalCpp
"_PACKAGE"

.onLoad <- function(libname, pkgname) {
    options(marginaleffects_model_classes = unique(c(getOption("marginaleffects_model_classes"), "turboglmm"))) # the documented way to add a class
    # A forked worker that is the first to load the package: its parent may have used threads through another package.
    if (in_forked_worker()) one_thread_cpp()
    set_threads_cpp(tryCatch(default_threads(), error = function(e) 1L))
}
