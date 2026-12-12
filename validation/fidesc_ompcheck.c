/* LD_PRELOAD shim of check_fidesc_bindings.sh section C2: counts the calls the
   process makes to three BLAS routines fidesc's linked backend imports, and how
   many of them happen inside an OpenMP parallel region; one line on stderr at exit. */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <omp.h>
#include <stdio.h>

static long n_calls, n_par;
static int max_level;

static void note(void)
{
    int lv = omp_get_level();
    __atomic_add_fetch(&n_calls, 1, __ATOMIC_RELAXED);
    if (omp_in_parallel()) __atomic_add_fetch(&n_par, 1, __ATOMIC_RELAXED);
    if (lv > max_level) max_level = lv;
}

typedef double (*ddot_fn)(int, const double *, int, const double *, int);
double cblas_ddot(int n, const double *x, int incx, const double *y, int incy)
{
    static ddot_fn real;
    if (!real) real = (ddot_fn) dlsym(RTLD_NEXT, "cblas_ddot");
    note();
    return real(n, x, incx, y, incy);
}

typedef void (*dgemv_fn)(int, int, int, int, double, const double *, int, const double *, int, double, double *, int);
void cblas_dgemv(int order, int trans, int m, int n, double alpha, const double *a, int lda,
                 const double *x, int incx, double beta, double *y, int incy)
{
    static dgemv_fn real;
    if (!real) real = (dgemv_fn) dlsym(RTLD_NEXT, "cblas_dgemv");
    note();
    real(order, trans, m, n, alpha, a, lda, x, incx, beta, y, incy);
}

typedef double (*dnrm2_fn)(const int *, const double *, const int *);
double dnrm2_(const int *n, const double *x, const int *incx)
{
    static dnrm2_fn real;
    if (!real) real = (dnrm2_fn) dlsym(RTLD_NEXT, "dnrm2_");
    note();
    return real(n, x, incx);
}

__attribute__((destructor)) static void ompcheck_report(void)
{
    fprintf(stderr, "OMPCHECK calls=%ld in_parallel=%ld max_level=%d\n", n_calls, n_par, max_level);
}
