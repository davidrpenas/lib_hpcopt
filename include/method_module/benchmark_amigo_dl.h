#ifndef BENCHMARK_AMIGO_DL_H
#define BENCHMARK_AMIGO_DL_H

/*
 * dlopen-based loader for libAMIGObench.so (biopredynbench-main).
 *
 * The .so exports:
 *   load_benchmark_SystemBiology(int)  -- selects benchmark variant
 *   evalSBAMIGO_(double *)             -- cost evaluation (returns double)
 *   dim                                -- int global set by load
 *
 * Typical call sequence:
 *   amigo_dl_open(so_path);            (HPCOPT_AMIGO_SO, when set, replaces so_path)
 *   amigo_dl_load(bench_id);
 *   exp->test.bench.dim = amigo_dl_get_dim();
 *   func = amigo_dl_get_eval_fn();
 */

int amigo_dl_open(const char *so_path);
int amigo_dl_load(int bench_id);

typedef void *(*amigo_eval_fn_t)(double *, void *);
amigo_eval_fn_t amigo_dl_get_eval_fn(void);

int         amigo_dl_get_dim(void);
const char *amigo_dl_get_name(int bench_id);
void        amigo_dl_close(void);

/* Derivative accessors (validation mode). Return malloc'd buffers or NULL. */
int     amigo_dl_size_res(void);            /* number of residuals m         */
double  amigo_dl_cost(double *theta);       /* scalar cost                   */
double *amigo_dl_gradient(double *theta);   /* length dim                    */
double *amigo_dl_jacobian(double *theta);   /* m*dim, column-major           */
double *amigo_dl_residuals(double *theta);  /* length m                      */

/* Derivative algebra shared by the production evaluator (evalSBAMIGO_wrapper)
 * and the --derivcheck dump, so the two cannot disagree about what the
 * gradient of an AMIGO benchmark is or about when a Jacobian is usable. */
#define AMIGO_J_OK        0   /* usable                                      */
#define AMIGO_J_ZERO      1   /* identically zero: the sensitivity failed     */
#define AMIGO_J_NONFINITE 2   /* NaN/Inf entries: the sensitivity half-failed */
#define AMIGO_J_MISSING   3   /* no Jacobian at all                           */
int         amigo_dl_jacobian_status(const double *J, int m, int n, int *n_nonfinite);
const char *amigo_dl_jacobian_status_str(int status);
double     *amigo_dl_grad_from_RJ(const double *R, const double *J, int m, int n);

#endif /* BENCHMARK_AMIGO_DL_H */
