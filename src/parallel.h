#ifndef TURBOGLMM_PARALLEL_H
#define TURBOGLMM_PARALLEL_H
// Thread setting and deterministic parallel loops, adapted from
// inst/include/parallel_reduce.h of the fastglm package.
//
// Work is divided into tasks whose boundaries depend only on the problem, never
// on the number of threads, and partial sums are added in task order. Results
// are therefore identical for every thread count. Tasks must not call the R API.
#include "apple_products.h"
#include <algorithm>
#include <atomic>
#include <exception>
#include <stdexcept>
#include <vector>
#ifdef _OPENMP
// CRAN's R for macOS ships libomp.dylib but no omp.h; declare what is used.
#  if defined(__has_include)
#    if __has_include(<omp.h>)
#      include <omp.h>
#      define TURBOGLMM_HAVE_OMP_H 1
#    endif
#  else
#    include <omp.h>
#    define TURBOGLMM_HAVE_OMP_H 1
#  endif
#  ifndef TURBOGLMM_HAVE_OMP_H
extern "C" {
int omp_get_num_procs(void);
int omp_get_thread_num(void);
int omp_get_thread_limit(void);
}
#  endif
#endif
#ifndef _WIN32
#  include <unistd.h>
#endif

namespace fgmm {

typedef Eigen::Index Index;

inline long current_process() {
#ifdef _WIN32
    return 0;
#else
    return static_cast<long>(getpid());
#endif
}
inline int& thread_setting() { static int n = 1; return n; }
// Set when the package is loaded. A process made by fork() inherits this id, which then differs
// from its own, and always runs on one thread: the OpenMP runtime of GCC can wait forever when a
// forked process starts threads after its parent has done so.
inline long& thread_setting_process() { static long p = current_process(); return p; }
// For a package loaded inside a forked process: no process matches, so there is always one thread.
inline void always_one_thread() { thread_setting_process() = -1; thread_setting() = 1; }
inline int effective_threads() {
    return thread_setting_process() == current_process() ? thread_setting() : 1;
}

// f(task, thread) for task = 0, ..., ntask - 1.
template <class F>
void parallel_tasks(Index ntask, int nthread, F f) {
    const int nt = static_cast<int>(std::min<Index>(nthread, ntask));
    // A model inherited from the parent process can still request multiple threads.
    if (nt <= 1 || thread_setting_process() != current_process()) {
        for (Index t = 0; t < ntask; ++t) f(t, 0);
        return;
    }
#ifdef _OPENMP
    // Tasks are handed out through an atomic counter. An OpenMP loop with a dynamic
    // schedule would need a runtime entry point (__kmpc_dispatch_deinit) that recent
    // Apple compilers emit and the libomp shipped with R does not have.
    std::exception_ptr err = nullptr;
    std::atomic<Index> next(0);
#pragma omp parallel num_threads(nt)
    {
        const int th = omp_get_thread_num();
        for (Index t = next.fetch_add(1); t < ntask; t = next.fetch_add(1)) {
            try {
                f(t, th);
            } catch (...) {
#pragma omp critical(turboglmm_error)
                err = std::current_exception();
            }
        }
    }
    if (err) std::rethrow_exception(err);
#else
    for (Index t = 0; t < ntask; ++t) f(t, 0);
#endif
}

// f(begin, end, thread) over consecutive chunks of at most `size` items.
template <class F>
void parallel_chunks(Index n, Index size, int nthread, F f) {
    if (n <= 0) return;
    parallel_tasks((n + size - 1) / size, nthread, [&](Index t, int th) {
        f(t * size, std::min(n, (t + 1) * size), th);
    });
}

// Sum over chunks of vectors of length d: f(begin, end, thread, acc) adds to acc.
template <class F>
Eigen::VectorXd parallel_sum(Index n, Index size, Index d, int nthread, F f) {
    Eigen::VectorXd out = Eigen::VectorXd::Zero(d);
    if (n <= 0) return out;
    size = std::max(size, (n + 63) / 64); // at most 64 partial sums
    const Index nc = (n + size - 1) / size;
    Eigen::MatrixXd part = Eigen::MatrixXd::Zero(d, nc);
    parallel_tasks(nc, nthread, [&](Index t, int th) {
        f(t * size, std::min(n, (t + 1) * size), th, part.data() + t * d);
    });
    for (Index t = 0; t < nc; ++t) out += part.col(t);
    return out;
}

} // namespace fgmm
#endif
