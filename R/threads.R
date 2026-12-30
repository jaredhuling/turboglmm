#' Number of threads used by turboglmm
#'
#' Reports or sets the number of OpenMP threads used for fitting in the current session. The number of
#' threads affects the computing time but not the results. The default is half of the physical cores, up to 8,
#' subject to the environment variables `OMP_THREAD_LIMIT` and `OMP_NUM_THREADS`. A process
#' created by forking, for example by [parallel::mclapply()], always uses 1 thread, so that several processes do not
#' compete for the same cores and because starting threads in such a process is not safe on all systems. At most 2 threads are used during `R CMD check`.
#'
#' On Macs with Apple silicon and macOS 15 or later, products of large matrices are computed by the Accelerate library of the operating system, which is
#' faster for models with many covariates or with crossed random effects. The estimates with and without this library agree up to rounding error. To disable Accelerate, set the environment variable `TURBOGLMM_ACCELERATE` to
#' `0` before fitting the first model of the session, for example when comparing computing times across systems.
#' @param n `NULL` to report the current setting, or a positive whole number.
#' @return A list with the number of `threads` and whether `openmp` is available,
#'   invisibly when `n` is given.
#' @examples
#' turboglmm_threads()
#' @export
turboglmm_threads <- function(n = NULL) {
    info <- openmp_info_cpp()
    if (is.null(n)) return(list(threads = info[4L], openmp = info[1L] == 1L))
    if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1 || n != floor(n))
        stop("'n' must be a positive whole number", call. = FALSE)
    set_threads_cpp(cap_threads(n))
    invisible(list(threads = openmp_info_cpp()[4L], openmp = info[1L] == 1L))
}

in_forked_worker <- function() {
    if (.Platform$OS.type == "windows") return(FALSE)
    # A worker can already exist when parallelly would decline to start one.
    # Enable detection only for this query. No process is started here.
    old <- options(parallelly.fork.enable = TRUE)
    on.exit(options(old))
    parallelly::isForkedChild()
}

env_count <- function(var) {
    x <- suppressWarnings(as.integer(strsplit(Sys.getenv(var, ""), ",", fixed = TRUE)[[1L]][1L]))
    if (length(x) == 1L && !is.na(x) && x >= 1L) x else NA_integer_
}
cap_threads <- function(n) {
    info <- openmp_info_cpp()
    n <- min(n, info[2L], info[3L])
    limit <- tolower(Sys.getenv("_R_CHECK_LIMIT_CORES_", ""))
    if (nzchar(Sys.getenv("_R_CHECK_PACKAGE_NAME_", "")) || (nzchar(limit) && limit != "false")) n <- min(n, 2L)
    max(1L, as.integer(n))
}
default_threads <- function() {
    cores <- suppressWarnings(parallel::detectCores(logical = FALSE))
    n <- if (is.na(cores)) 1L else max(1L, min(8L, cores %/% 2L))
    cap_threads(min(n, env_count("OMP_THREAD_LIMIT"), env_count("OMP_NUM_THREADS"), na.rm = TRUE))
}
