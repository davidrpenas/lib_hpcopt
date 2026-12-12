/* nist_bench.h -- the NIST StRD family as a lib_hpcopt benchmark.
 *
 * Three entry points, and nothing else crosses this boundary:
 *
 *   nistfunction            the output_function callback the solvers call.
 *   setup_nist_benchmark    overrides dim, bounds, initial points and VTR from
 *                           the C seam, i.e. from the problem itself rather
 *                           than from the input file.
 *   nist_suite_next_function  moves an already-set-up experiment to another id.
 *
 * The problem currently loaded is exp->test.bench.current_bench (1..27). It is
 * NOT cached in a file-static here: the OpenMP build sets up one
 * experiment_total per thread and the suite changes the id under them, so a
 * static would be one piece of state shared by callbacks that disagree about
 * which problem they are evaluating.
 */
#ifndef NIST_BENCH_H
#define NIST_BENCH_H

#include <structure_paralleltestbed.h>

#ifdef __cplusplus
extern "C" {
#endif

/* The output_function callback. `data` is the experiment_total. Returns a
 * malloc'ed output_function whose R/J/g are each their own malloc, which is
 * what deallocateoutputfunction_ (src/method_module/evaluationinterface.c)
 * expects. Never returns NULL unless the struct itself cannot be allocated.
 *
 * Which fields are filled is decided by exp->execution.compute_residual,
 * compute_jacobian and compute_gradient (setcomputeopt_). The cost is always
 * computed. A point the port cannot evaluate comes back as
 * value = DBL_MAX with size_r = size_j = size_grad = 0 and every pointer NULL:
 * the convention the rest of the tree reads as "reject this point".
 */
void *nistfunction(double *x, void *data);

/* Loads problem `id` (1..27) into `exp`: dim, min_dom/max_dom, the two NIST
 * start points as X0, the VTR, bench.openmp, and the sampling space through
 * hpcopt_setup_sampling_space. Overrides whatever the input file said about
 * dim and the bounds -- the certified problem, not the input, is the authority.
 *
 * Accepts <log_scale> 0 and 1 (until 2026-10-23 it refused 1 with ERROR[46]):
 * the log scale decides only where new points are drawn -- the sampling space,
 * with eps for a zero lower bound and a shift for a negative one -- and the
 * problem stays natural. Refuses an id outside 1..27 with ERROR[50], and an
 * allocation it cannot make with ERROR[51]. Both exit; there is no
 * configuration in which continuing is right.
 *
 * `first` is setup_benchmark_hpc's own flag (src/setup_benchmarks_HPC.c): 1 on
 * the call that is the first of the process, 0 afterwards. It gates the banner
 * and nothing else. It is a parameter and not a file-static because the OpenMP
 * build calls this once per experiment_total copy, and "the first copy" is a
 * fact the caller has and this file does not.
 *
 * Returns 0. (The failure paths exit rather than return, so the return value
 * exists for callers that want to write `if (setup_nist_benchmark(...) != 0)`
 * without that reading as dead code to a future reader.)
 */
int setup_nist_benchmark(experiment_total *exp, int id, int first);

/* Moves an experiment already set up by setup_nist_benchmark to problem `id`.
 * Everything setup_nist_benchmark reallocates is reallocated again -- dim
 * changes from 2 to 9 across the 27 problems, so every per-dimension array in
 * bench has to be rebuilt, the sampling space included. The generic suite
 * loop that calls this is task 7.4; this function is what it will call.
 *
 * It passes first = 1 to setup_nist_benchmark, so every problem of a sweep
 * prints its own banner: the loop calls this once per problem and not once per
 * OpenMP copy, which is the repetition `first` exists to suppress.
 */
void nist_suite_next_function(experiment_total *exp, int id);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* NIST_BENCH_H */
