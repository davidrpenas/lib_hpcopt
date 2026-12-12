#ifndef BENCHMARK_CELLCYCLE_PETAB_DL_H
#define BENCHMARK_CELLCYCLE_PETAB_DL_H

/*
 * dlopen-based loader for lib_cell_cycle_petab_bench.so.
 * Compiled and active only when -DPETAB is set.
 *
 * Typical call sequence from setup_benchmarks_HPC.c:
 *   petab_dl_set_output_path(path);   -- before open
 *   petab_dl_open(so_path);           -- opens the fat .so
 *   petab_dl_load(bench_id);          -- initialises the chosen variant
 *   exp->test.bench.dim = petab_dl_get_dim();
 *   func = petab_dl_get_eval_fn();
 */

/* Store the HDF5 output path; will be pushed into the .so after dlopen. */
void petab_dl_set_output_path(const char *path);

/* Open the fat .so and resolve required symbols.
   Returns 0 on success, -1 on error (message written to stderr). */
int petab_dl_open(const char *so_path);

/* Call load_benchmark_SystemBiology(bench_id) inside the .so. */
int petab_dl_load(int bench_id);

/* Return a (double *, void *) -> void * wrapper around the .so's evalSB_.
   evalSB_ internally only uses the first argument; the second is ignored. */
typedef void *(*petab_eval_fn_t)(double *, void *);
petab_eval_fn_t petab_dl_get_eval_fn(void);

/* Read globals from the .so after petab_dl_load(). */
int         petab_dl_get_dim(void);
double      petab_dl_get_vtr(void);
const char *petab_dl_get_name(void);

/* Release the .so handle. */
void petab_dl_close(void);

#endif /* BENCHMARK_CELLCYCLE_PETAB_DL_H */
