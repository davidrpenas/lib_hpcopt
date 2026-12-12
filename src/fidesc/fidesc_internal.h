/* fidesc internal interface (stage P1a): the internal types and every fx_ function,
 * grouped by unit and plan task (docs/plans/2026-11-16-p1a-foundation.md).
 *
 * - Every fx_ function is exported (default visibility), so harness/fidesc_ffi.py can
 *   call it and compare it bitwise with the fides function it translates (L1) or
 *   the numpy/scipy primitive it replaces (L0).
 * - Each declaration cites the fides 0.8.2 (d6bb20b) lines it translates, or the
 *   numpy/scipy/harness source it reproduces.
 * - Sizes are int; matrices are row-major double * unless a layout argument
 *   (FX_ROW / FX_COL) says otherwise; status codes are those of fidesc.h.
 * - src/pyops.h (Task 2) holds the static inline scalar semantics fx_py_* / fx_np_* /
 *   fx_sp_* / fx_pow2 / fx_cabs; it is included by the .c files that need it, never
 *   from here. Their exported twins fx_l0_* are declared below.
 * - Hazard ids (H*, C*, gap *, corr. *) refer to Appendix T §8.1, Appendix C and
 *   docs/reports/p0-facts.md. */
#ifndef FIDESC_INTERNAL_H
#define FIDESC_INTERNAL_H

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

#include "fidesc.h"

/* Memory layout of a dense matrix operand: numpy C order or F order. */
enum { FX_ROW = 0, FX_COL = 1 };

/* ======================================================================= */
/* Task 1 -- skeleton (src/version.c)                                       */
/* ======================================================================= */

/* FIDESC_VERSION. */
const char *fx_version(void);
/* sizeof of the struct typedef named `type` (every struct of fidesc.h and of this
 * header except fx_blas_tab), -1 if unknown. ABI check of the ctypes mirrors. */
long fx_abi_size(const char *type);
/* Number of members of that struct, -1 if unknown. */
long fx_abi_nfields(const char *type);
/* offsetof(type, field) for a top-level member, -1 if unknown. */
long fx_abi_offset(const char *type, const char *field);
/* Value of a named enum constant or macro of fidesc.h and of this header:
 * 0 and *value set if `name` is known, -1 otherwise. */
int fx_abi_const(const char *name, long *value);

/* ======================================================================= */
/* Task 2 -- numpy / Python scalar semantics (src/pyops.h, src/pyops_export.c) */
/* ======================================================================= */
/* src/pyops.h defines `static inline` fx_py_max2, fx_py_min2, fx_np_maximum,
 * fx_np_minimum, fx_np_clip, fx_np_spacing, fx_np_sign, fx_np_sign_plus_eq0,
 * fx_np_nanmin2, fx_sp_diag_mul, fx_pow2, fx_cabs, fx_np_frexp_scale, fx_np_argmin and
 * fx_np_add_reduce with the signatures and rules below, plus the constants FX_NP_EPS,
 * FX_NP_SQRT_EPS, FX_NP_TINY, FX_NP_EIG_RTOL, FX_NP_RTOL4; these exported twins only
 * call them (L0 tests). */

/* builtin max(a, b): (b > a) ? b : a; NaN in a is kept, NaN in b dropped, a +-0 tie
 * returns a (CPython min_max; minimize.py:510, H8). */
double fx_l0_py_max2(double a, double b);
/* builtin min(a, b): (b < a) ? b : a (minimize.py:815, H8). */
double fx_l0_py_min2(double a, double b);
/* np.maximum: (a > b || isnan(a)) ? a : b; the second operand wins a +-0 tie, a wins
 * when both are NaN (p0-facts corr. 5; minimize.py:994, subproblem.py:377). */
double fx_l0_np_maximum(double a, double b);
/* np.minimum: (a < b || isnan(a)) ? a : b (p0-facts corr. 5; minimize.py:994). */
double fx_l0_np_minimum(double a, double b);
/* np.clip(x, lo, hi) with array bounds, Appendix T C2: t = isnan(x) ? x : (x > lo ? x : lo);
 * isnan(t) ? t : (t < hi ? t : hi) (steps.py:719). numpy's scalar-bound path differs. */
double fx_l0_np_clip(double x, double lo, double hi);
/* np.spacing (npymath npy_spacing): NaN 7ff8000000000000 for +-inf, else
 * _next(x, away from zero) - x; +-0 both give +5e-324, DBL_MAX gives inf, a NaN keeps
 * its payload (a signalling NaN comes back quiet) (minimize.py:963; H17). */
double fx_l0_np_spacing(double x);
/* np.sign: x > 0 ? 1 : (x < 0 ? -1 : (x == 0 ? 0 : x)); +-0 -> +0.0, NaN passes
 * through unchanged, payload and signalling bit included. */
double fx_l0_np_sign(double x);
/* np.sign(g) + (g == 0): 1 for g >= +-0, -1 for g < 0, NaN + 0.0 for NaN (payload kept,
 * signalling NaN quieted) (minimize.py:1050, steps.py:357). */
double fx_l0_np_sign_plus_eq0(double g);
/* np.nanmin([a, b]) (slow list path): NaN -> +inf, then the two-element minimum with the
 * second value winning a +-0 tie; both NaN -> 7ff8000000000000. Not fmin
 * (minimize.py:709, :744). */
double fx_l0_np_nanmin2(double a, double b);
/* One entry of csc_matrix(np.diag(d)) * x: d != 0 ? 0.0 + d*x : 0.0 (structural
 * zeros skipped, never 0*inf; -0 becomes +0; H9; trust_region.py:84, minimize.py:508;
 * at steps.py:171-173 only the two products of scaling * hess * scaling, not the
 * + g_dscaling, which is scipy's _add_dense). */
double fx_l0_sp_diag_mul(double d, double x);
/* np.float64 ** 2: libm pow(x, 2.0) through a non-foldable function pointer, never x*x
 * (H7; steps.py:273, subproblem.py:84, :266). */
double fx_l0_pow2(double x);
/* np.abs on complex128 (p0-facts "complex128 absolute"): a = |re|, b = |im|; inf if a or
 * b is inf; else canonical NaN 7ff8000000000000 if re is NaN; else |im| quieted if im is
 * NaN (corrects p0-facts rule 2); else +0.0 if max(a, b) == 0; else
 * larger*sqrt(fma(q, q, 1)), q = smaller/larger (steps.py:327). */
double fx_l0_cabs(double re, double im);
/* np.ldexp(1.0, np.frexp(m)[1]): 1.0 for +-0, +-inf and NaN; +inf for m >= 2^1023
 * (steps.py:415). */
double fx_l0_np_frexp_scale(double m);
/* np.argmin of n doubles with element stride inc: the first NaN, else the first
 * minimum (strict <); n >= 1 (H8; trust_region.py:181, subproblem.py:92). */
int fx_l0_np_argmin(int n, const double *a, int inc);
/* np.add.reduce of n >= 0 doubles with element stride inc: 0.0 + numpy's pairwise sum
 * (Appendix T C5 settled; subproblem.py:333). NaN payloads exact while every NaN that
 * arises in the sum has the same bits: NaN inputs and inf - inf count, the infs of
 * overflowing finite partial sums included. At subproblem.py:333 the row holds squares
 * (>= 0), so only NaN inputs can make a NaN there. */
double fx_l0_np_add_reduce(int n, const double *a, int inc);
/* Writes FX_NP_EPS, FX_NP_SQRT_EPS, FX_NP_TINY, FX_NP_EIG_RTOL, FX_NP_RTOL4 to out[0..4];
 * returns 5. */
int fx_l0_np_consts(double *out);

/* ======================================================================= */
/* Task 3 -- OpenBLAS layer: dlopen, numpy dot dispatch, norms (src/blas.c)  */
/* ======================================================================= */

enum { FX_NPL = 0, FX_SPL = 1 };     /* numpy's ILP64 build, scipy's LP64 build */
enum {                               /* CBLAS enum values of both builds */
    FX_CBLAS_ROWMAJOR = 101, FX_CBLAS_COLMAJOR = 102,
    FX_CBLAS_NOTRANS = 111, FX_CBLAS_TRANS = 112,
    FX_CBLAS_UPPER = 121, FX_CBLAS_LOWER = 122
};

typedef const char *(*fx_str_fn)(void);
typedef double (*fx_ddot64_fn)(int64_t n, const double *x, int64_t incx,
                               const double *y, int64_t incy);
typedef void (*fx_dgemv64_fn)(int order, int trans, int64_t m, int64_t n, double alpha,
                              const double *a, int64_t lda, const double *x, int64_t incx,
                              double beta, double *y, int64_t incy);
typedef void (*fx_dsyrk64_fn)(int order, int uplo, int trans, int64_t n, int64_t k,
                              double alpha, const double *a, int64_t lda, double beta,
                              double *c, int64_t ldc);
typedef void (*fx_daxpy64_fn)(int64_t n, double alpha, const double *x, int64_t incx,
                              double *y, int64_t incy);
typedef void (*fx_dgemm64_fn)(int order, int transa, int transb, int64_t m, int64_t n,
                              int64_t k, double alpha, const double *a, int64_t lda,
                              const double *b, int64_t ldb, double beta, double *c,
                              int64_t ldc);
typedef double (*fx_dnrm2_32_fn)(const int32_t *n, const double *x, const int32_t *incx);
/* P1b Task 3. The LAPACK symbols with the integer width of their build and gfortran's
 * hidden CHARACTER lengths (size_t, one per CHARACTER argument; eigh-2, svd-2: the bits
 * are the same with or without them); dgelsd has no CHARACTER argument (L1). */
typedef void (*fx_dsyevr32_fn)(const char *jobz, const char *range, const char *uplo,
                               const int32_t *n, double *a, const int32_t *lda,
                               const double *vl, const double *vu, const int32_t *il,
                               const int32_t *iu, const double *abstol, int32_t *m, double *w,
                               double *z, const int32_t *ldz, int32_t *isuppz, double *work,
                               const int32_t *lwork, int32_t *iwork, const int32_t *liwork,
                               int32_t *info, size_t jobz_len, size_t range_len,
                               size_t uplo_len);
typedef void (*fx_dgesdd32_fn)(const char *jobz, const int32_t *m, const int32_t *n, double *a,
                               const int32_t *lda, double *s, double *u, const int32_t *ldu,
                               double *vt, const int32_t *ldvt, double *work,
                               const int32_t *lwork, int32_t *iwork, int32_t *info,
                               size_t jobz_len);
typedef void (*fx_dgelsd64_fn)(const int64_t *m, const int64_t *n, const int64_t *nrhs,
                               double *a, const int64_t *lda, double *b, const int64_t *ldb,
                               double *s, const double *rcond, int64_t *rank, double *work,
                               const int64_t *lwork, int64_t *iwork, int64_t *info);
typedef void (*fx_set_threads_fn)(int n);   /* openblas_set_num_threads (C interface, int) */
typedef int (*fx_get_threads_fn)(void);     /* openblas_get_num_threads */
/* P1c Task 4. np.linalg.eig runs npl dgeev (numpy's _umath_linalg imports scipy_dgeev_64_),
 * scipy.linalg.lstsq spl dgelsd and dgelsy (scipy's _batched_linalg imports scipy_dgelsd_
 * and scipy_dgelsy_). Hidden CHARACTER lengths as above (numpy passes none; the bits are
 * the same); dgelsd and dgelsy have no CHARACTER argument. */
typedef void (*fx_dgeev64_fn)(const char *jobvl, const char *jobvr, const int64_t *n,
                              double *a, const int64_t *lda, double *wr, double *wi,
                              double *vl, const int64_t *ldvl, double *vr,
                              const int64_t *ldvr, double *work, const int64_t *lwork,
                              int64_t *info, size_t jobvl_len, size_t jobvr_len);
typedef void (*fx_dgelsd32_fn)(const int32_t *m, const int32_t *n, const int32_t *nrhs,
                               double *a, const int32_t *lda, double *b, const int32_t *ldb,
                               double *s, const double *rcond, int32_t *rank, double *work,
                               const int32_t *lwork, int32_t *iwork, int32_t *info);
typedef void (*fx_dgelsy32_fn)(const int32_t *m, const int32_t *n, const int32_t *nrhs,
                               double *a, const int32_t *lda, double *b, const int32_t *ldb,
                               int32_t *jpvt, const double *rcond, int32_t *rank,
                               double *work, const int32_t *lwork, int32_t *info);
/* P1d Task 4. np.linalg.eigvalsh runs npl dsyevd (numpy's _umath_linalg imports
 * scipy_dsyevd_64_); hidden CHARACTER lengths as above. */
typedef void (*fx_dsyevd64_fn)(const char *jobz, const char *uplo, const int64_t *n,
                               double *a, const int64_t *lda, double *w, double *work,
                               const int64_t *lwork, int64_t *iwork, const int64_t *liwork,
                               int64_t *info, size_t jobz_len, size_t uplo_len);

/* The process-wide symbol table, the only global state of fidesc besides the test hooks
 * and the brentq context of src/roots.c (P1a conventions; P1b decisions P4, P1b-12,
 * P1b-13).
 * Members after dnrm2: P1b's up to spl_get_num_threads, then P1c Task 4's, then npl_dsyevd
 * (P1d Task 4), in this order (the ABI tables do not cover this struct: the BlasTab mirror
 * of test_c_blas.py does). */
typedef struct fx_blas_tab {
    char npl_path[4096], spl_path[4096];  /* the files dlopened */
    void *npl, *spl;                      /* dlopen handles (flags: fx_blas_init) */
    fx_str_fn npl_corename, npl_config;   /* scipy_openblas_get_corename64_, ..._config64_ */
    fx_str_fn spl_corename, spl_config;   /* scipy_openblas_get_corename, ..._config */
    fx_ddot64_fn ddot;                    /* npl scipy_cblas_ddot64_ */
    fx_dgemv64_fn dgemv;                  /* npl scipy_cblas_dgemv64_ */
    fx_dsyrk64_fn dsyrk;                  /* npl scipy_cblas_dsyrk64_ */
    fx_daxpy64_fn daxpy;                  /* npl scipy_cblas_daxpy64_ (scalar operand, l > 1) */
    fx_dgemm64_fn dgemm;                  /* npl scipy_cblas_dgemm64_ (A.T.dot(A) with m == 1) */
    fx_dnrm2_32_fn dnrm2;                 /* spl scipy_dnrm2_ */
    fx_dsyevr32_fn dsyevr;                /* spl scipy_dsyevr_ (scipy.linalg.eigh, eigh-1) */
    fx_dgesdd32_fn dgesdd;                /* spl scipy_dgesdd_ (scipy.linalg.svd, svd-2) */
    fx_dgelsd64_fn dgelsd;                /* npl scipy_dgelsd_64_ (np.linalg.lstsq, L1) */
    fx_set_threads_fn npl_set_num_threads;  /* npl scipy_openblas_set_num_threads64_ (K10) */
    fx_get_threads_fn npl_get_num_threads;  /* npl scipy_openblas_get_num_threads64_ */
    fx_set_threads_fn spl_set_num_threads;  /* spl scipy_openblas_set_num_threads */
    fx_get_threads_fn spl_get_num_threads;  /* spl scipy_openblas_get_num_threads */
    fx_dgeev64_fn npl_dgeev;              /* npl scipy_dgeev_64_ (np.linalg.eig, st:326) */
    fx_dgelsd32_fn spl_dgelsd;            /* spl scipy_dgelsd_ (scipy.linalg.lstsq, st:58) */
    fx_dgelsy32_fn spl_dgelsy;            /* spl scipy_dgelsy_ (lapack_driver='gelsy') */
    fx_dsyevd64_fn npl_dsyevd;            /* npl scipy_dsyevd_64_ (np.linalg.eigvalsh, mi:898) */
} fx_blas_tab;

/* dlopen NPL_PATH and SPL_PATH (Makefile OBDEFS, the third_party/openblas copies) with
 * RTLD_NOW | RTLD_LOCAL | RTLD_DEEPBIND (the last one dropped in a process where it does
 * harm: src/blas.c fx_deepbind) and resolve every symbol of fx_blas_tab; on success set
 * both builds to one thread (npl_set_num_threads(1), spl_set_num_threads(1); decision
 * P5, K10). Idempotent: once a call succeeded, every later fx_blas_init* returns
 * FIDES_OK and changes nothing.
 * FIDES_ERR_BLAS if a file or symbol is missing, or a path is NULL or longer than
 * 4095 bytes (design spec §3); a failed call leaves nothing loaded. Not thread-safe:
 * call it before starting threads.
 * Built with -DFX_BLAS_LINKED (P5 Task A1, src/blas.c), it fills the table from symbols
 * resolved at link time (each name prefixed with FX_BLAS_LINKED_PREFIX, empty by default),
 * opens nothing, sets no thread count and returns FIDES_OK; then fx_blas_init_paths
 * returns FIDES_ERR_UNSUPPORTED, fx_blas_path NULL, fx_blas_corename and fx_blas_config
 * "linked" for FX_NPL and FX_SPL, and fx_blas_num_threads -1. */
int fx_blas_init(void);
/* The same with explicit paths. The L0/L1 tests pass the files numpy and scipy loaded
 * (harness/blas.py NPL_PATH, SPL_PATH), so C runs the very same library instance:
 * a dlopen of the third_party copy inside a Python process maps a second instance
 * (different inode), identical code but not the instance numpy calls. */
int fx_blas_init_paths(const char *npl_path, const char *spl_path);
/* The symbol table, NULL before a successful init. */
const fx_blas_tab *fx_blas(void);
/* Path of the loaded file of FX_NPL / FX_SPL; NULL before init or for another lib. */
const char *fx_blas_path(int lib);
/* scipy_openblas_get_corename[64_]() of that build (trace-v1 §2.2 npl= / spl=); NULL
 * before init or for another lib. */
const char *fx_blas_corename(int lib);
/* scipy_openblas_get_config[64_]() of that build; NULL before init or for another lib. */
const char *fx_blas_config(int lib);

/* Every compute function below requires a successful fx_blas_init*. They emulate
 * numpy's ndarray.dot (numpy/_core/src/common/cblasfuncs.c cblas_matrixproduct, with
 * DOUBLE_dot of arraytypes.c.src for vector . vector): the shape class of each operand
 * (a 1-D array of length > 1 is a column, of length <= 1 a scalar; a 2-D (r, c) array is
 * a column if r > 1 and c == 1, a scalar if r <= 1 and c == 1, a row if r <= 1 and
 * c > 1, else a matrix) picks the branch, and the output is zeroed first. */

/* np.dot of two 1-D float64 arrays (scalar branch, or DOUBLE_dot):
 * n == 0: +0.0; n == 1: the plain product x[0]*y[0] (no 0.0 +, -0 kept; H11);
 * n > 1: sum = 0.0; sum += ddot(n, x, incx, y, incy), one call (NPY_CBLAS_CHUNK is
 * NPY_MAX_INTP for numpy's ILP64 build, npy_cblas.h; the 0.0 + turns -0 into +0; H13).
 * Element strides incx, incy >= 1. */
double fx_np_dot(int n, const double *x, int incx, const double *y, int incy);
/* np.linalg.norm of a 1-D array (numpy linalg norm, ord=None): sqrt(dot(r, r)) of
 * r = x.ravel('K'): for incx != 1 the n values are first copied into work (n doubles;
 * work may be NULL when incx == 1), then fx_np_dot(n, r, 1, r, 1). Unscaled: overflow
 * above ~1.34e154 is load-bearing (H4). */
double fx_np_norm(int n, const double *x, int incx, double *work);
/* scipy.linalg.norm(x, check_finite=False) of a contiguous 1-D array: n > 0 ->
 * spl scipy_dnrm2_(&n32, x, &one32) (LP64); n == 0 -> 0.0 (minimize.py:507, H4). */
double fx_sp_norm(int n, const double *x);
/* y (n) = r.T.dot(A), r (m), A (m x n, C order) (minimize.py:73); m, n >= 1:
 * m == 1, n == 1: y[0] = r[0] * A[0] (two scalars: the plain product, H11);
 * m == 1: scalar . row: y zeroed, daxpy(n, r[0], A, 1, y, 1) (OpenBLAS skips
 *         alpha == 0, so the zeroed y stays: no 0 * inf);
 * n == 1: column . column: y[0] = fx_np_dot(m, r, 1, A, 1) (0.0 + ddot);
 * else:   vector . matrix: y zeroed, dgemv(RowMajor, Trans, m, n, 1.0, A, n, r, 1, 0.0,
 *         y, 1). */
void fx_np_vecmat(int m, int n, const double *r, const double *A, double *y);
/* y (m) = A.dot(x), A (m x n) in `layout`, x (n) with element stride incx (Appendix T
 * §3.2 case 3); m, n >= 1:
 * m == 1, n == 1: y[0] = A[0] * x[0] (two scalars: the plain product, H11);
 * n == 1: column . scalar: y zeroed, daxpy(m, x[0], A, 1, y, 1) (alpha == 0 skips, as
 *         above). A must be the contiguous column. numpy passes the column's own element
 *         stride to daxpy (cblasfuncs.c scalar branch, ap1stride); the strided column of
 *         st:281 (the stride-2n eig column of steps.py:356/:368) goes through
 *         fx_np_subspace_dot with that stride (P1c Task 3), not through this function.
 *         The strided and unit-stride daxpy
 *         kernels give the same bits, underflowing products included
 *         (test_np_matvec_strided_column_matches_its_contiguous_copy);
 * m == 1: row . column: y[0] = fx_np_dot(n, A, 1, x, incx) (the row is contiguous in
 *         both layouts);
 * else:   matrix . vector: y zeroed; FX_ROW: dgemv(RowMajor, NoTrans, m, n, 1.0, A, n,
 *         x, incx, 0.0, y, 1); FX_COL: dgemv(ColMajor, NoTrans, m, n, 1.0, A, m, x, incx,
 *         0.0, y, 1) (H2: the layout picks the kernel). */
void fx_np_matvec(int layout, int m, int n, const double *A, const double *x, int incx,
                  double *y);
/* C (n x n, C order) = A.T.dot(A), A (m x n, C order) (minimize.py:74; p0-facts item 4);
 * m, n >= 1:
 * m == 1, n == 1: C[0] = A[0] * A[0] (two scalars);
 * n == 1: row . column: C[0] = fx_np_dot(m, A, 1, A, 1);
 * m == 1: column (n, 1) . row (1, n): both operands are C- and F-contiguous, so both get
 *         Trans and the syrk test (Trans1 xor Trans2) fails: C zeroed, dgemm(RowMajor,
 *         Trans, Trans, n, n, 1, 1.0, A, n, A, 1, 0.0, C, n);
 * else:   matrix . matrix on one buffer: C zeroed, dsyrk(RowMajor, Upper, Trans, n, m,
 *         1.0, A, n, 0.0, C, n), then C[j*n+i] = C[i*n+j] for every j > i (upper copied
 *         to lower). */
void fx_np_gram(int m, int n, const double *A, double *C);

/* ======================================================================= */
/* Task 4 -- options and validation (src/options.c)                          */
/* ======================================================================= */
/* public, also Task 4: fides_options_default (constants.py:65-82). */

#define FX_NUM_OPTIONS 13   /* numeric options of the run header (trace-v1 §4.1 records 5-17) */

/* validate_options (constants.py:103-180) applied to the dict of all 16 options in
 * Options order (constants.py:21-36); the first failing check wins:
 * maxiter not integral (int(v) == v fails: NaN, +-inf, fractions) -> FIDES_ERR_TYPE
 * (:148-157, :183-188); a subspace_solver / stepback_strategy outside its enum ->
 * FIDES_ERR_VALUE (:137-146); a value outside OPTION_RANGES, NaN included ->
 * FIDES_ERR_VALUE (:159-172); then mu > eta -> FIDES_ERR_VALUE (:174-180).
 * history_file is not checked here (fides_create rejects a non-empty one). Python checks
 * the user's keys in dict order; C reports in Options order (single-fault equivalence).
 * A dict in its own order goes through the fx_options_set_* calls (decision 6). */
int fx_options_validate(const fides_options *o);
/* Optimizer.__init__: subspace scg with stepback refine -> FIDES_ERR_VALUE
 * (minimize.py:332-339). */
int fx_options_check_init(const fides_options *o);
/* options[key] = v for a number (key = Options value, e.g. "maxiter"), with the checks
 * validate_options runs on this one key, in its order (constants.py:124-172):
 * FIDES_ERR_VALUE for an unknown key (:124-129) or an enum key (the enum conversion of a
 * number fails, :137-146); FIDES_ERR_TYPE for "history_file" or a maxiter that is not
 * integral (:148-157, :183-188); FIDES_ERR_VALUE outside OPTION_RANGES, NaN included
 * (:159-172). v is stored bit for bit (-0.0 stays -0.0), and only on FIDES_OK. So set
 * calls in dict order, then fx_options_validate (then only mu > eta can fail), answer as
 * validate_options(dict) on every dict of the C domain (decision 6). */
int fx_options_set_number(fides_options *o, const char *key, double v);
/* options[key] = v for a string value, v == NULL standing for Python None: enum keys take
 * their value names (FIDES_ERR_VALUE for any other and for NULL, :137-146); numeric keys
 * -> FIDES_ERR_TYPE (neither a str nor None is Real, :148-157); unknown key ->
 * FIDES_ERR_VALUE; "history_file" gives FIDES_OK for NULL and every string (:121). fides
 * tests that option only for truthiness (minimize.py:448 -> :579-581, :562, :565), so ""
 * is stored as NULL, exactly as None; any other string stores v, the caller's pointer,
 * which must outlive *o. A non-NULL path is not supported (P1e-D1): fides_create reports
 * it as FIDES_ERR_UNSUPPORTED after fides' own checks (decision 4, step 7).
 * Nothing is stored on an error. */
int fx_options_set_string(fides_options *o, const char *key, const char *v);
/* SubSpaceDim(name) (constants.py:40-48): *value set, or FIDES_ERR_VALUE. */
int fx_subspace_from_name(const char *name, int *value);
/* StepBackStrategy(name) (constants.py:51-62): *value set, or FIDES_ERR_VALUE. */
int fx_stepback_from_name(const char *name, int *value);
/* SubSpaceDim(value).value ("2D", "full", "scg"); NULL out of range. */
const char *fx_subspace_name(int value);
/* StepBackStrategy(value).value; NULL out of range. */
const char *fx_stepback_name(int value);
/* ExitFlag(flag).name (constants.py:92-100): "DID_NOT_RUN", "MAXITER", ..., "GTOL";
 * NULL for a value that is not an ExitFlag. */
const char *fx_exitflag_name(int flag);
/* Name of numeric option i in trace order (tracer.py:31-32 NUM_OPTIONS: maxiter maxtime
 * fatol frtol xtol gatol grtol theta_max delta_init mu eta gamma1 gamma2); NULL if
 * i is not in [0, FX_NUM_OPTIONS). */
const char *fx_options_number_name(int i);
/* Value of numeric option i of *o (float(eff[o]) of tracer.py:188); NaN out of range. */
double fx_options_number(const fides_options *o, int i);

/* ======================================================================= */
/* Task 5 -- bounds and affine scaling (src/bounds.c)                        */
/* ======================================================================= */

/* Optimizer.__init__ bound checks (minimize.py:307-314): a NaN in lb or ub, or
 * lb[i] > ub[i], -> FIDES_ERR_VALUE. ndim/shape checks (:298-306) are fixed by n. */
int fx_bounds_check(int n, const double *lb, const double *ub);
/* degeneracy_margins (minimize.py:948-972): margin = 1e2 * spacing(np.maximum(1.0,
 * |b|)) where b is finite, else 0; narrow = mlb + mub > width (width = ub - lb);
 * there mlb = mub = width / 2. H17: |b| = DBL_MAX gives an inf margin; lb == ub gives 0;
 * lb == ub == +-inf gives width NaN, not narrow. */
void fx_degeneracy_margins(int n, const double *lb, const double *ub, double *mlb,
                           double *mub);
/* check_in_bounds(x) (minimize.py:1248-1277): for (ub, -1.0) then (lb, 1.0):
 * diff = sign * (ref - x); a diff that is not <= 0 (NaN included: x = ub = inf, H16) ->
 * *exitflag = FIDES_EXIT_EXCEEDED_BOUNDARY, FIDES_ERR_RUNTIME. *exitflag untouched on
 * FIDES_OK. */
int fx_check_in_bounds(int n, const double *lb, const double *ub, const double *x,
                       int *exitflag);
/* project_into_bounds(x) (minimize.py:974-994) with the margins of
 * fx_degeneracy_margins: if any x < lb - mlb or x > ub + mub, fx_check_in_bounds (which
 * may set *exitflag and return FIDES_ERR_RUNTIME, xp then untouched); then
 * xp = np.minimum(np.maximum(x, lb + mlb), ub - mub) elementwise (corr. 5 ties, NaN x
 * propagates). xp may alias x. */
int fx_project_into_bounds(int n, const double *lb, const double *ub, const double *mlb,
                           const double *mub, const double *x, double *xp, int *exitflag);
/* get_affine_scaling(x, grad) (minimize.py:1027-1061): v = np.sign(g) + (g == 0),
 * dv = 0; bound = ub where g < 0, else lb; where bound is finite: v = x - bound,
 * dv = 1. A NaN g takes lb. */
void fx_get_affine_scaling(int n, const double *lb, const double *ub, const double *x,
                           const double *grad, double *v, double *dv);
/* active_at_margin(x, grad) (minimize.py:996-1018): bound and margin taken from ub/mub
 * where g < 0, else lb/mlb; active[i] = isfinite(bound) && |x - bound| <= 2 * margin
 * (0 or 1). */
void fx_active_at_margin(int n, const double *lb, const double *ub, const double *mlb,
                         const double *mub, const double *x, const double *grad,
                         int *active);

/* ======================================================================= */
/* Task 6 -- evaluation and the initial Hessian (src/eval.c, src/hessinit.c) */
/* ======================================================================= */

/* Funout (minimize.py:88-174). Buffers are allocated once by fx_funout_alloc for the
 * fun kind; a member that is None in Python is NULL here. */
typedef struct fx_funout {
    int n, m;
    double fval;    /* Funout.fval */
    double *x;      /* n: Funout.x, a copy of the evaluated point */
    double *grad;   /* n */
    double *hess;   /* n x n row-major; NULL in FG mode (Funout.hess is None) */
    double *res;    /* m; RES mode only, else NULL */
    double *sres;   /* m x n row-major; RES mode only, else NULL */
} fx_funout;

/* FunEvaluator (minimize.py:41-85) plus the call counter of the trace. */
typedef struct fx_evaluator {
    fides_fun fun;  /* the user's callbacks (copy) */
    int nargout;    /* values fides expects: 2 or 3 (minimize.py:264-270) */
    int resfun;     /* fun.kind == FIDES_FUN_RES */
    int n, m;
    long nfev;      /* callback invocations so far (trace `E exit nfev`) */
    double *xeval;  /* n: scratch copy of x handed to the callback (owned) */
} fx_evaluator;

/* x_min / fval_min / grad_min of track_minimum (minimize.py:590-605), owned copies. */
typedef struct fx_minimum {
    int n;
    double fval_min;  /* inf until a finite point is seen (minimize.py:384) */
    double *x_min;    /* n */
    double *grad_min; /* n */
} fx_minimum;

/* State of one HessianApproximation object (hessian_approximation.py). */
typedef struct fx_hess_state fx_hess_state;
struct fx_hess_state {
    fides_hessian_update cfg;  /* the scheme and its parameters */
    int n;
    double *hess;    /* _hess, n x n row-major (non-symmetric for BG/BB, :236-251) */
    double *diff;    /* _diff */
    double *A;       /* StructuredApproximation.A (SSM, TSSM, GNSBFGS), else NULL */
    double *sdiff;   /* StructuredApproximation._structured_diff, else NULL */
    int switched;    /* HybridSwitchApproximation._switched (:332, :337) */
    fx_hess_state *inner;  /* HybridApproximation.hessian_update (hybrids, FX), else NULL */
};

enum { FX_NONFINITE_NONE = 0, FX_NONFINITE_FVAL = 1, FX_NONFINITE_GRAD = 2,
       FX_NONFINITE_HESS = 3 };

/* Optimizer.__init__ (minimize.py:276-294): a scheme whose requires_resfun differs from
 * resfun -> FIDES_ERR_VALUE; hu NULL or FIDES_HU_NONE always passes. */
int fx_check_resfun(int resfun, const fides_hessian_update *hu);
/* nargout of minimize.py:264-270: resfun -> 2; no scheme or requires_hess -> 3; else 2. */
int fx_fun_nargout(int resfun, const fides_hessian_update *hu);
/* Allocates the Funout buffers of `kind` (FG: x, grad; FGH: + hess; RES: + hess, res,
 * sres), zero-filled, fval = NaN (7ff8000000000000); m is stored for RES only (0
 * otherwise). FIDES_ERR_VALUE for a bad kind, n < 1, or m < 1 in RES mode;
 * FIDES_ERR_NOMEM. On an error *fo is zeroed. */
int fx_funout_alloc(fx_funout *fo, int kind, int n, int m);
/* Frees the buffers and NULLs the pointers; a zeroed struct is a no-op. */
void fx_funout_free(fx_funout *fo);
/* Sets up an evaluator for fun (copied), with nargout and resfun from hu
 * (minimize.py:264-274); allocates xeval; nfev = 0. FIDES_ERR_VALUE if fun is NULL, its
 * kind is unknown, the callback that fun->kind needs is NULL, n < 1, or m < 1 in RES
 * mode; FIDES_ERR_NOMEM. On an error *ev is zeroed. */
int fx_evaluator_init(fx_evaluator *ev, const fides_fun *fun, const fides_hessian_update *hu,
                      int n, int m);
/* Frees xeval; a zeroed struct is a no-op. */
void fx_evaluator_free(fx_evaluator *ev);
/* FunEvaluator.__call__ + Funout.__init__ (minimize.py:52-109): copies x to xeval and
 * to out->x; nfev += 1; calls the callback on xeval (FG: H = NULL); non-zero return ->
 * FIDES_ERR_CALLBACK. Arity (:55-65): a FG callback when nargout is 3, or a FGH callback
 * when nargout is 2, -> FIDES_ERR_VALUE after the call. RES (:67-78):
 * fval = 0.5 * fx_np_dot(m, r, 1, r, 1); grad = fx_np_vecmat(m, n, r, J);
 * hess = fx_np_gram(m, n, J). FG/FGH (:79-85): outputs pass through unchanged
 * (NaN signs and payloads kept; trace-v1 §6). C-only precondition: out comes from
 * fx_funout_alloc with the kind, n and m of ev (hess, res and sres non-NULL exactly
 * when that kind has them), else FIDES_ERR_VALUE before anything runs (nfev
 * unchanged). After a callback or arity error, out holds whatever the callback wrote.
 * x may alias out->x. */
int fx_evaluate(fx_evaluator *ev, const double *x, fx_funout *out);
/* Funout.is_finite (minimize.py:165-174): fval, every grad entry and, when
 * fo->hess != NULL, every hess entry finite. 1 or 0. */
int fx_funout_is_finite(const fx_funout *fo);
/* Which quantity non_finite_message reports first (minimize.py:1203-1246): fval, then
 * grad, then hess (hess may be NULL): FX_NONFINITE_*. */
int fx_non_finite_message(int n, double fval, const double *grad, const double *hess);
/* check_finite (minimize.py:1187-1201): if fx_non_finite_message is not NONE,
 * *exitflag = FIDES_EXIT_NOT_FINITE and FIDES_ERR_RUNTIME; else FIDES_OK. */
int fx_check_finite(int n, double fval, const double *grad, const double *hess,
                    int *exitflag);
/* Allocates x_min, grad_min (zero-filled); fval_min = inf. FIDES_ERR_VALUE for n < 1;
 * FIDES_ERR_NOMEM. On an error *mn is zeroed. */
int fx_minimum_alloc(fx_minimum *mn, int n);
/* Frees; a zeroed struct is a no-op. */
void fx_minimum_free(fx_minimum *mn);
/* _reset's fval_min = np.inf (minimize.py:384); x_min, grad_min untouched. */
void fx_minimum_reset(fx_minimum *mn);
/* track_minimum (minimize.py:590-605): if fx_funout_is_finite(fo) && fo->fval <
 * fval_min (strict; Appendix C gap 14): copy fo->x, set fval_min, copy fo->grad. */
void fx_track_minimum(fx_minimum *mn, const fx_funout *fo);

/* public, also Task 6: fides_hessian_update_init (constructor defaults of
 * hessian_approximation.py :146-160, :176-183, :203-210, :308-318, :329-332, :346-365,
 * :380-402, :418-437, :483-515, :619-634). */

/* C-side check of a configuration. FIDES_ERR_VALUE for what no fides object has: hu
 * NULL; kind outside NONE..GNSBFGS; BFGS/GNSBFGS with phi != 0.0, DFP with phi != 1.0;
 * for the hybrids and FX, an inner outside BROYDEN..GNSBFGS (NONE included: fides turns
 * happ=None into BFGS(), :317, which fides_hessian_update_init writes), an inner BFGS
 * with inner_phi != 0.0, an inner DFP with inner_phi != 1.0, an inner GNSBFGS with
 * inner_phi != 0.0 (GNSBFGS takes no phi, :619-634; P1d-3, contract §8 row 29). Any
 * other inner kind 1..12 is accepted (P1d-3): fides stores any happ object unchecked
 * (:308-318, :417-437); a non-iterative inner gives FIDES_ERR_TYPE at its first inner
 * update (fx_hess_iter_update; fides' TypeError at ha:340 / ha:471), never here.
 * FIDES_OK otherwise. switch_iteration is not checked:
 * fides accepts any int (:345-365). */
int fx_hess_config_validate(const fides_hessian_update *hu);
/* requires_resfun (hessian_approximation.py:87-89, :477-479, :546-548): FX, SSM, TSSM,
 * GNSBFGS -> 1; others (and NONE, and hu NULL) -> 0. */
int fx_hess_requires_resfun(const fides_hessian_update *hu);
/* requires_hess (:91-93, :324-326, :550-552): HYBRID_*, FX, SSM, TSSM, GNSBFGS -> 1;
 * iterative schemes -> 0; NONE (and hu NULL) -> 0 (the caller decides nargout,
 * fx_fun_nargout). */
int fx_hess_requires_hess(const fides_hessian_update *hu);
/* Allocates the state of scheme *hu (copied) for dimension n: hess and diff; A and
 * sdiff for SSM/TSSM/GNSBFGS; an inner state for the hybrids and FX, recursively, whose
 * cfg is fides_hessian_update_init(inner) with inner_phi and inner_enforce_curv_cond for
 * the Broyden family, SSM and TSSM, inner_enforce_curv_cond alone for GNSBFGS (an inner
 * hybrid or FX keeps its defaults, inner BFGS; P1d-3). Buffers are zero-filled; their
 * contents are set by fx_hess_init_mat. Checks in this order: hu NULL or n < 1 ->
 * FIDES_ERR_VALUE; then the status of fx_hess_config_validate (FIDES_ERR_VALUE); then
 * kind NONE -> FIDES_ERR_VALUE. FIDES_ERR_NOMEM. On an error *hs is zeroed. */
int fx_hess_state_alloc(fx_hess_state *hs, const fides_hessian_update *hu, int n);
/* Frees everything, the inner state included; a zeroed struct is a no-op. */
void fx_hess_state_free(fx_hess_state *hs);
/* _init_mat(n, hess0) (hessian_approximation.py:27-52; hybrids :320-323, :334-337;
 * structured :517-520): hess = np.eye(n) (+0.0 off the diagonal) or a copy of the
 * row-major hess0; diff = zeros; structured: A = np.eye(n) * np.spacing(1)
 * (off-diagonal 0.0 * eps = +0.0), sdiff = zeros; hybrids and FX initialise the inner
 * state with the same hess0 first; HYBRID_FIXED/HYBRID_FRACTION set switched = 0.
 * FIDES_ERR_VALUE if hs was not allocated, else FIDES_OK. */
int fx_hess_init_mat(fx_hess_state *hs, const double *hess0);
/* get_mat() (hessian_approximation.py:54-61; BG/BB (_hess + _hess.T) / 2 at :247-248,
 * i.e. (h[i][j] + h[j][i]) / 2.0 elementwise; when both are NaN the result is the quieted
 * NaN of h[i][j], except in the tail of each piece numpy adds, where it is the quieted NaN
 * of h[j][i]. The pieces are (8192 / n) * n elements in C order for n <= 4096 (the last
 * piece is the rest), the tail of a piece of c >= 8 elements is its last c % 8; above
 * 4096 there is no tail. FX: the inner get_mat, :474-475) into out (n x n row-major),
 * which must not alias hs->hess. */
void fx_hess_get_mat(const fx_hess_state *hs, double *out);
/* Hessian part of the setup (minimize.py:464-487). With a scheme (hs != NULL):
 * hess0_from_fun -> FIDES_ERR_VALUE if fo->hess is NULL (:472-477), else hess0 =
 * fo->hess; fx_hess_init_mat(hs, hess0); hess = get_mat() copy (:479-480).
 * Without (hs == NULL): FIDES_ERR_VALUE if fo->hess is NULL (:482-486), else
 * hess = fo->hess copy (:487); hess0 and hess0_from_fun are ignored, as in fides.
 * C-only: with a scheme, hess0_from_fun together with a non-NULL hess0, or hs->n !=
 * fo->n, -> FIDES_ERR_VALUE. hess is untouched on every error. */
int fx_setup_hess(fx_hess_state *hs, const fx_funout *fo, const double *hess0,
                  int hess0_from_fun, double *hess);

/* ======================================================================= */
/* Task 7 -- trace-v1 writer, MD5, machine line (src/trace.c, src/md5.c)    */
/* ======================================================================= */

typedef struct fx_trace fx_trace;  /* opaque, defined in src/trace.c */

enum { FX_IT_E = -1 };  /* `it` value written as the exit token E (trace-v1 §3) */

/* RFC 1321 MD5 of len bytes (data may be NULL when len is 0); hex receives 32
 * lowercase digits and a NUL: hashlib.md5(data).hexdigest(). */
void fx_md5(const void *data, size_t len, char hex[33]);
/* MD5 of a file's bytes (harness/blas.py:104-110 md5()). FIDES_ERR_VALUE for a NULL
 * argument; FIDES_ERR_RUNTIME if the file cannot be opened or read (a directory
 * included). hex is written only on FIDES_OK. */
int fx_md5_file(const char *path, char hex[33]);
/* The cpu= value of the machine line, read from cpuinfo_path ("/proc/cpuinfo" in
 * fx_machine_line) with the recipe of blas.py:132-133 and :136:
 * - the first line that starts with "model name"; lines end at \n, \r or \r\n
 *   (Python text mode, universal newlines);
 * - its text after the first ':', stripped of the ASCII part of Python's str.strip()
 *   whitespace (\t \n \v \f \r, 0x1c-0x1f, ' ');
 * - each ' ' replaced by '_'; tabs and every other byte unchanged.
 * The file is read as bytes. Python decodes it (UTF-8 locale) and its strip() also
 * removes Unicode blanks (U+0085, U+00A0, U+2000-U+200A, U+3000, ...), so a value with a
 * byte above 0x7f gives FIDES_ERR_UNSUPPORTED instead of a value that may differ from
 * Python's (the CPUID brand string of /proc/cpuinfo is ASCII). Other lines, and the
 * bytes before the ':', are not decoded: where Python raises UnicodeDecodeError on
 * invalid UTF-8 there, this function does not.
 * FIDES_ERR_RUNTIME if the file cannot be read, has no such line (Python:
 * StopIteration), the first such line has no ':' (IndexError; a later line is never
 * used) or is longer than 4096 bytes. FIDES_ERR_VALUE for a NULL argument or a size
 * that cannot hold the value and its NUL. buf is written only on FIDES_OK. Added by
 * Task 7 so that the parse has its own L0 test on synthetic files. */
int fx_cpu_model(const char *cpuinfo_path, char *buf, size_t size);
/* The text after "# machine " (blas.fingerprint(), harness/blas.py:129-138; trace-v1
 * §2.2), single spaces:
 * "cpu=<fx_cpu_model("/proc/cpuinfo")> npl=<fx_blas_corename(FX_NPL)>
 *  spl=<fx_blas_corename(FX_SPL)> glibc=<last word of confstr(_CS_GNU_LIBC_VERSION)>
 *  npl_md5=<fx_md5_file(fx_blas_path(FX_NPL))> spl_md5=<fx_md5_file(fx_blas_path(FX_SPL))>".
 * Calls fx_blas_init() first: in a process where nothing initialised the BLAS layer it
 * loads the third_party copies (the L2 driver), whose md5s are those of the venv files
 * (MANIFEST); in-process tests call fidesc_ffi.blas_init_as_numpy() before.
 * FIDES_ERR_VALUE for a NULL buf or a size that cannot hold the line and its NUL (buf
 * untouched); FIDES_ERR_RUNTIME on a read error or an empty confstr value;
 * FIDES_ERR_UNSUPPORTED from fx_cpu_model (a non-ASCII cpu value); FIDES_ERR_BLAS from
 * fx_blas_init, or for a NULL corename or path. */
int fx_machine_line(char *buf, size_t size);
/* A writer on a new file (fopen(path, "w")); NULL on failure. */
fx_trace *fx_trace_open(const char *path);
/* A writer on a stream the caller keeps open (stdout in the L2 driver); NULL for a
 * NULL fh or on allocation failure. */
fx_trace *fx_trace_stream(FILE *fh);
/* Flushes, fcloses a file of fx_trace_open (never a stream of fx_trace_stream), frees.
 * FIDES_OK iff every write, the flush and the close succeeded, else FIDES_ERR_RUNTIME.
 * NULL is a no-op returning FIDES_OK. */
int fx_trace_close(fx_trace *tw);
/* "# " text "\n" (tracefmt.py:39-40). FIDES_ERR_VALUE, nothing written, for a NULL
 * argument or a byte outside ASCII 1-127: run_ref writes through an ASCII text stream
 * (run_ref.py:35-37), which raises UnicodeEncodeError, a ValueError. */
int fx_trace_comment(fx_trace *tw, const char *text);
/* The three header lines (tracer.py:158-163; trace-v1 §2): the version line verbatim
 * "# fidesc trace v1 (spec 7.2; line format of Appendix T 4.1)", "# machine " +
 * fx_machine_line(), "# producer " + producer. The machine line is computed first: on
 * its error nothing is written and its status is returned. FIDES_ERR_VALUE for a NULL
 * argument, or a non-ASCII producer or machine line. */
int fx_trace_header(fx_trace *tw, const char *producer);
/* Record lines (tracefmt.py:36-37; trace-v1 §3): "<it> <scope> <key> <type> <values>\n",
 * it = "%d", or "E" for FX_IT_E; scope and key are written as given. Every record
 * function returns FIDES_ERR_VALUE, nothing written, for a NULL tw, scope or key, a
 * scope or key with a byte outside ASCII 1-127 (run_ref.py:35-37: UnicodeEncodeError on
 * the ASCII stream, before the line is written) or an invalid size argument, else
 * fx_trace_status(tw) after the record.
 * Type d (tracefmt.py:24-25, :42-43): "%016" PRIx64 of the bits (lowercase); the bits
 * are copied, so -0.0 and every NaN sign and payload survive. */
int fx_trace_d(fx_trace *tw, int it, const char *scope, const char *key, double x);
/* Type i (tracefmt.py:45-46, str(int(v))): "%ld": optional '-', no '+', no leading
 * zeros. */
int fx_trace_i(fx_trace *tw, int it, const char *scope, const char *key, long v);
/* Type s (tracefmt.py:48-52): FIDES_ERR_VALUE, nothing written, for a NULL or empty
 * value, or one with a byte that Python's str.isspace() calls blank (\t \n \v \f \r,
 * 0x1c-0x1f, ' ') or a byte outside ASCII (UnicodeEncodeError on the ASCII stream). */
int fx_trace_s(fx_trace *tw, int it, const char *scope, const char *key, const char *v);
/* Type vd<n> (tracefmt.py:54-58): n values a[0], a[inc], ..., a[(n-1)*inc]; n == 0
 * writes "vd0 " and the LF (the trailing blank of the f-string with no values); a and
 * inc are then not used, so a may be NULL. FIDES_ERR_VALUE for n < 0, or n > 0 with a
 * NULL a or inc < 1. */
int fx_trace_vd(fx_trace *tw, int it, const char *scope, const char *key, int n,
                const double *a, int inc);
/* Type md<r>x<c> (tracefmt.py:60-71) in logical row-major order whatever `layout`
 * (FX_ROW: a[i*c+j], FX_COL: a[j*r+i]); r == 0 or c == 0 writes "md<r>x<c> " like vd0,
 * and a may then be NULL. FIDES_ERR_VALUE for r < 0, c < 0, a layout other than FX_ROW
 * and FX_COL (checked even for an empty matrix), or r*c > 0 with a NULL a.
 * r > 20 or c > 20 (type mh, sha256) -> FIDES_ERR_UNSUPPORTED, nothing written
 * (deferred to P4; never in P0/P1). */
int fx_trace_md(fx_trace *tw, int it, const char *scope, const char *key, int r, int c,
                const double *a, int layout);
/* FIDES_OK if no write has failed so far, else FIDES_ERR_RUNTIME (sticky);
 * FIDES_ERR_VALUE for NULL. stdio buffers the writes, so a failure can show up only
 * at fx_trace_close. */
int fx_trace_status(const fx_trace *tw);

/* ======================================================================= */
/* Task 8 -- setup phase, run specs, L2 driver support (src/optimizer.c,    */
/*           src/l2spec.c; driver tools/fidesc_l2.c)                         */
/* ======================================================================= */

/* The Optimizer object (minimize.py:191-367): public fides_optimizer, defined here so
 * the driver and the tests can read the state. */
struct fides_optimizer {
    int n, m;
    fides_fun fun;               /* copy of the user's callbacks */
    fides_options options;       /* validated copy (minimize.py:328-330); history_file NULL */
    fides_hessian_update hu;     /* copy; kind FIDES_HU_NONE when there is no scheme */
    int has_scheme;              /* hessian_update is not None */
    double *lb, *ub;             /* n, owned (minimize.py:296-297) */
    double *mlb, *mub;           /* n, fx_degeneracy_margins, computed once at create */
    fx_evaluator ev;             /* self.fevaler (minimize.py:272-274) */
    fx_hess_state hs;            /* self.hessian_update, allocated iff has_scheme */
    fx_funout fo[2];             /* fo[cur] = `funout` (accepted), fo[1 - cur] = `funout_new` */
    int cur;
    double *x, *grad, *hess;     /* self.x, self.grad (n), self.hess (n x n row-major), owned */
    double fval;                 /* self.fval (inf at create, minimize.py:347) */
    fx_minimum min;              /* self.fval_min, x_min, grad_min */
    double delta, delta_iter;    /* minimize.py:341-342, :382-383 */
    double tr_ratio;             /* 1 (minimize.py:344) */
    double sgnorm0;              /* NaN (minimize.py:354) */
    long iteration;              /* minimize.py:361, :378 */
    long iterations_since_tr_update, n_intermediate_tr_radius;  /* :357-358, :379-380 */
    int converged, exitflag;     /* :362-363, :381 */
    int initialized;             /* log_step_initial reached in the last minimize */
    fx_trace *trace;             /* NULL: no records written */
    /* P1d Task 7 */
    double starttime;            /* self.starttime: fx_clock_now(), first in fx_reset (mi:377) */
    uint64_t paths;              /* FX_LP_P_* bits of the current run, cleared by fx_reset */
    /* P1d Task 8a: scratch, allocated in fides_create, freed in fides_destroy (P1d-12) */
    double *v, *dv, *d;          /* n: get_affine_scaling (mi:501), sqrt(|v|) (mi:503) */
    double *trial, *x_new;       /* n: x + s0 + s, its projection (mi:538) */
    double *s, *y, *gamma, *yb;  /* n: the chosen step's s, s0, ss, ss0 (read once, S5-24b) */
    double *shess;               /* n x n: its og_ss, first n (update, curvature work in wk) */
    double *wk;                  /* max(fx_hess_work_len(n, m), 2 * n * n + 4 * n) doubles */
    unsigned hu_paths;           /* OR of the FX_HU_P_* words of this run, cleared by fx_reset */
    /* P1d Task 10 */
    fides_monitor_fn monitor_fn; /* NULL: no monitor */
    void *monitor_ctx;
    int busy;                    /* a fides_minimize of this optimizer is running */
    int stopped;                 /* the last run ended at the monitor; cleared by fx_reset */
    /* P1e (P1e-D3) */
    fides_log_fn log_fn;         /* NULL: no log (the default after fides_create) */
    void *log_ctx;
};

/* The writer that the setup (and later the loop) emits records to, at the hook points
 * of harness/tracer.py; NULL disables tracing. The optimizer does not own it. The setup
 * makes no call the writer refuses: its scopes, keys and arrays are valid, and an
 * optimizer with n > 20 and a trace refuses fx_minimize_setup before anything runs
 * (fx_trace_md has no mh records until P4). What is left is a write error, which is
 * sticky in the writer (fx_trace_status) and never changes a fides status. */
void fx_optimizer_set_trace(fides_optimizer *opt, fx_trace *tw);
/* _reset (minimize.py:376-394): starttime = fx_clock_now() first (:377), iteration = 0,
 * both counters 0, converged = 0, delta = delta_iter = delta_init, fval_min = inf
 * (fx_minimum_reset); initialized = 0; paths and hu_paths = 0 (P1d-10). tr_ratio, exitflag,
 * x_min, grad_min and sgnorm0 are NOT reset (Appendix T §1). */
void fx_reset(fides_optimizer *opt);
/* The setup of minimize (minimize.py:447-495). :448 check_history_file is a no-op:
 * fides_create stores "" as NULL (fides' `if not history_file`, :580) and refuses a
 * non-empty path, so history_file is NULL. Then:
 * fx_reset; x = copy of x0; fx_project_into_bounds (RuntimeError + exitflag -4 at the
 * initial point, x then keeps x0); fx_evaluate into fo[cur] (its errors, the arity
 * ValueError included); fval, grad = copies; fx_setup_hess (ValueError); fx_track_minimum,
 * then record `0 min fval_min`; log_step_initial: records `0 init x`, `0 init fval`,
 * `0 init grad`, `0 init hess` and initialized = 1; fx_check_finite on the Funout
 * (fval, grad, fo->hess; RuntimeError + exitflag -3); converged = 0.
 * C-only, checked before anything runs: opt or x0 NULL, or hess0 non-NULL together with
 * hess0_from_fun -> FIDES_ERR_VALUE; a trace attached while n > 20 (Python writes the
 * Hessian as an mh record, which fx_trace_md refuses until P4) -> FIDES_ERR_UNSUPPORTED;
 * a trace attached together with options.maxiter > INT_MAX (the records carry the
 * iteration as an int, rec_d's (int) cast; P1d-D6 item 2) -> FIDES_ERR_UNSUPPORTED. */
int fx_minimize_setup(fides_optimizer *opt, const double *x0, const double *hess0,
                      int hess0_from_fun);
/* Fills *res from the optimizer state (fides_result field comments), status included;
 * nfev is the evaluator's call count. */
void fx_fill_result(const fides_optimizer *opt, int status, fides_result *res);

/* Hessian scheme of a trace-v1 §5.2 name (harness/matrix.py:15-41 HESS): the
 * constructor defaults of fides_hessian_update_init overlaid with the arguments
 * matrix.HESS passes; an inner scheme gets its own constructor defaults (an SR1 inner:
 * inner_phi 0.0, inner_enforce_curv_cond 0). "none" gives FIDES_HU_NONE with every field
 * zero. FIDES_ERR_VALUE, *hu untouched, for NULL or an unknown name. */
int fx_hess_config_by_name(const char *name, fides_hessian_update *hu);
/* Name i of that table, in matrix.HESS order: i = 0 .. 24 (matrix.HESS has 25 names);
 * NULL outside that range. Added by Task 8, so the binding test can check that the
 * table holds exactly matrix.HESS. */
const char *fx_hess_name(int i);
/* Fun kind of a trace mode (trace-v1 §6): "res" RES, "fgh" FGH, "fg" FG; else
 * FIDES_ERR_VALUE, *kind untouched. */
int fx_fun_kind_from_mode(const char *mode, int *kind);
/* "res", "fgh", "fg"; NULL for another kind. */
const char *fx_mode_name(int kind);

#define FX_RUNSPEC_ID_MAX 256

/* One run of a reference trace, from its 22 header records (trace-v1 §4.1, §5.1). */
typedef struct fx_runspec {
    char run_id[FX_RUNSPEC_ID_MAX];  /* `0 run id s`, verbatim */
    int problem;                     /* `0 run problem i` (libfidesprob id) */
    char mode[8];                    /* `0 run mode s`: res, fgh, fg */
    char hess[32];                   /* `0 run hess s`: trace-v1 §5.2 name */
    fides_options options;           /* records 5-19, from the bit patterns; history_file NULL */
    int n;                           /* length of x0 */
    double *lb, *ub, *x0;            /* records 20-22, n each, owned */
    int nrec;                        /* header records parsed for this run (0-22) */
} fx_runspec;

enum { FX_RS_BAD = -1, FX_RS_MORE = 0, FX_RS_DONE = 1 };

/* Zeroes *rs (no allocation). */
void fx_runspec_init(fx_runspec *rs);
/* Frees lb, ub, x0 and zeroes *rs. */
void fx_runspec_free(fx_runspec *rs);
/* Feeds one trace line (with or without its LF). `0 run id` starts a new run; the
 * other 21 header records must follow in trace-v1 §4.1 order, as the Python writer
 * emits them: single blanks, doubles as 16 lowercase hex digits (stored bit for bit),
 * integers without '+' or leading zeros, a known mode, a trace-v1 §5.2 hess name, the
 * enum value names, vd<n> with n >= 1 and n values, equal n for lb, ub and x0. The
 * numeric options are stored as read, without fides' range checks (fides_create does
 * them). Returns FX_RS_DONE when the line completed a header (*rs then holds the run
 * until the next `0 run id`), FX_RS_MORE for a consumed line (comments, blank lines,
 * records outside a header, header records 1-21), FX_RS_BAD for a malformed or
 * out-of-order header record, a `0 run` record outside a header, a record other than
 * the next header record while a header is incomplete (comments and blank lines are
 * skipped there too), or an allocation failure; *rs is then freed and zeroed. */
int fx_runspec_feed(fx_runspec *rs, const char *line);
/* The 22 run-header records of *rs (tracer.py:181-193), through the writer.
 * FIDES_ERR_VALUE unless rs holds a complete header; else the first writer error. */
int fx_trace_run_header(fx_trace *tw, const fx_runspec *rs);
/* The exit records (tracer.py:216-230; trace-v1 §4.4): status (fides_status_name),
 * nfev; then, when res != NULL (the optimizer was constructed): exitflag, iterations,
 * fval/x/grad/hess if res->initialized, fval_min, and x_min/grad_min if fval_min is
 * finite. n is the problem dimension. */
int fx_trace_exit(fx_trace *tw, int status, long nfev, const fides_result *res, int n);
/* One L2 run, tracer.run_one (tracer.py:180-230): fx_trace_run_header; fides_create with
 * the scheme of rs->hess (NULL for "none") and rs->options; on a create error the exit
 * records of an Optimizer never built (status, nfev 0); else fides_minimize(rs->x0, no
 * hess0, flags 0), the setup and the loop with their records (minimize.py:447-571), then
 * fx_trace_exit with the result. fun->kind must be the kind of rs->mode; m is the residual
 * count (RES). *run_status (may be NULL) receives the run's status. *paths and *hu_paths
 * (each may be NULL) are set to 0 first, then to the run's opt->paths (FX_LP_P_*) and
 * opt->hu_paths (FX_HU_P_*) once fides_minimize returns (0 when fides_create failed): the
 * words tools/fidesc_l2.c counts (P1d-D20). Returns FIDES_OK when the run's records were
 * written; else a harness failure and the trace is not evidence: the run status
 * FIDES_ERR_CALLBACK, FIDES_ERR_NOMEM or FIDES_ERR_BLAS (no exit records written),
 * FIDES_ERR_RUNTIME from the writer, or FIDES_ERR_VALUE for bad arguments (nothing
 * written). Added by P1a Task 8 as fx_l2_run and given the two words by P1d Task 8b, so
 * the driver's run logic is in the library and testable in-process. */
int fx_l2_run_paths(fx_trace *tw, const fx_runspec *rs, const fides_fun *fun, int m,
                    int *run_status, uint64_t *paths, unsigned *hu_paths);
/* fx_l2_run_paths with a monitor (P1d Task 10, P1d-D24 item 6): fides_set_monitor(opt,
 * monitor, monitor_ctx) right after fx_optimizer_set_trace, so the monitor is called at
 * every loop head of the run where fides goes on; monitor NULL is fx_l2_run_paths. The
 * run of tools/fidesc_l2.c --stop-at K. */
int fx_l2_run_monitor(fx_trace *tw, const fx_runspec *rs, const fides_fun *fun, int m,
                      int *run_status, uint64_t *paths, unsigned *hu_paths,
                      fides_monitor_fn monitor, void *monitor_ctx);
/* fx_l2_run_paths(tw, rs, fun, m, run_status, NULL, NULL). */
int fx_l2_run(fx_trace *tw, const fx_runspec *rs, const fides_fun *fun, int m,
              int *run_status);

/* ======================================================================= */
/* P1b: fides/subproblem.py (docs/plans/2026-11-17-p1b-subproblem.md; contract */
/* docs/plans/2026-11-17-p1b-interfaces.md). S: is fides/subproblem.py and  */
/* st: fides/steps.py (0.8.2, d6bb20b); fact ids (eigh-*, svd-*, L*, N*, B*, */
/* D*, C*, K*) are those of docs/plans/2026-11-17-p1b-scout-facts.md.        */
/* ======================================================================= */

/* ======================================================================= */
/* P1b Task 2 -- numpy dot shapes of subproblem.py (src/blas.c)              */
/* ======================================================================= */

/* y (n) = r.dot(A), r (m) contiguous, A (m x n) in `layout` (numpy cblasfuncs.c
 * cblas_matrixproduct, vector . matrix :582-613; facts §6.3, D1, D7); m, n >= 1:
 * m == 1, n == 1: y[0] = r[0] * A[0] (plain product, r the left operand; H11, D8);
 * m == 1: scalar . row: y zeroed, daxpy(n, r[0], A, 1, y, 1) (the row is contiguous in
 *         both layouts);
 * n == 1: column . column: y[0] = fx_np_dot(m, r, 1, A, 1);
 * else:   y zeroed; FX_ROW: dgemv(RowMajor, Trans, m, n, 1.0, A, n, r, 1, 0.0, y, 1);
 *         FX_COL: dgemv(ColMajor, Trans, m, n, 1.0, A, m, r, 1, 0.0, y, 1).
 * fx_np_vecmat(m, n, r, A, y) equals fx_np_vecmat_l(FX_ROW, m, n, r, A, y). Site: S:28
 * x.T.dot(q) (q FX_COL at runtime, FX_ROW in fides' tests; decision P9). */
void fx_np_vecmat_l(int layout, int m, int n, const double *r, const double *A, double *y);
/* C (L x N, C order) = A.dot(B), A (L x M) in layout la, B (M x N) in layout lb, two
 * distinct buffers, L, M, N >= 2 (numpy cblas_matrixproduct, matrix . matrix, Level 3;
 * facts §6.3, D7): C zeroed, then dgemm(RowMajor, ta, tb, L, N, M, 1.0, A, lda, B, ldb,
 * 0.0, C, N) with ta = NoTrans, lda = M for an FX_ROW A and ta = Trans, lda = L for an
 * FX_COL A; tb = NoTrans, ldb = N for an FX_ROW B and tb = Trans, ldb = M for an FX_COL B.
 * Never dsyrk (numpy's syrk branch needs one buffer). A dimension of 1 is another numpy
 * shape class, outside this function: the bounded solver uses fx_np_vecmat / fx_np_dot
 * there (facts §6.8). Site: S:362 null.T.dot(b).dot(null). */
void fx_np_matmat(int la, int lb, int L, int M, int N, const double *A, const double *B,
                  double *C);
/* out (m) = np.linalg.norm(a, axis=1) of a C-ordered a (m x k), m, k >= 0 (numpy
 * _linalg.py:2820-2821, s = (x.conj() * x).real; sqrt(add.reduce(s, axis=1))): per row i,
 * work[j] = a[i*k + j] * a[i*k + j] for every j (one rounding each), then out[i] =
 * sqrt(fx_np_add_reduce(k, work, 1)) (pyops.h). work holds k doubles (NULL when k == 0).
 * C order only: an F-ordered a reduces in another order (K9). Site: S:333 (facts §6.8;
 * the NaN-payload gap of decision P12 is kept). */
void fx_np_norm_axis1(int m, int k, const double *a, double *out, double *work);

/* ======================================================================= */
/* P1b Task 3 -- LAPACK: scipy.linalg.eigh, scipy.linalg.svd,               */
/*               np.linalg.lstsq (src/lapack.c); OpenBLAS threads (blas.c)  */
/* ======================================================================= */

/* openblas_get_num_threads() of build FX_NPL or FX_SPL (fx_blas_tab npl_get_num_threads,
 * spl_get_num_threads); -1 before a successful fx_blas_init* or for another lib. 1 after
 * init in every process (decision P5, K10). */
int fx_blas_num_threads(int lib);

/* Workspace query of scipy.linalg.eigh's driver "evr" (flapack dsyevr_lwork, pyf:826;
 * facts eigh-3): one spl dsyevr call with JOBZ "N", RANGE "A", UPLO "L", N n, A a scalar,
 * LDA max(1, n), VL 0.0, VU 1.0, IL 1, IU 2, ABSTOL 0.0, M, W, Z scalars, LDZ max(1, n),
 * ISUPPZ a scalar, LWORK -1, LIWORK -1; then *lwork = (int32_t) WORK[0], *liwork =
 * IWORK[0]. n >= 0. FIDES_ERR_VALUE for INFO != 0 or WORK[0] > 2^31 - 1 (scipy's
 * ValueError, unreachable) and for n < 0. Outputs written only on FIDES_OK. */
int fx_sp_eigh_query(int n, int32_t *lwork, int32_t *liwork);
/* w, v = scipy.linalg.eigh(a) (scipy _decomp.py:312 with its defaults: lower=True,
 * driver "evr", check_finite=True, overwrite_a=False; facts eigh-1..9) of an n x n a in
 * `layout`, n >= 0. Steps: any non-finite a[i, j] -> FIDES_ERR_VALUE, no LAPACK call
 * (eigh-7); a copied bit for bit into a column-major scratch (f2py's copy; a itself is
 * never written); fx_sp_eigh_query; spl dsyevr("V", "A", "L", n, S, n, 0.0, 1.0, 1, n,
 * 0.0, &m, w, Z, n, isuppz[2n], work, lwork, iwork, liwork, &info) with LWORK and LIWORK
 * exactly the query values (decision P6: never a capacity); INFO != 0 -> FIDES_ERR_LINALG
 * (eigh-8). Outputs, written only on FIDES_OK: w (n) ascending; Z (n x n column-major,
 * numpy's F-ordered v: column j, Z + j*n, belongs to w[j]) (eigh-5). n == 0 writes
 * nothing and returns FIDES_OK (eigh-9). FIDES_ERR_NOMEM; FIDES_ERR_VALUE for a layout
 * other than FX_ROW / FX_COL or n < 0. Site: S:163 (the caller passes 0.5 * (b + b.T),
 * eigh-6). */
int fx_sp_eigh(int layout, int n, const double *a, double *w, double *Z);

/* Workspace query of scipy.linalg.svd's gesdd path (scipy _linalg_svd.hh:46-97; facts
 * svd-2): spl dgesdd("A", m, n, NULL, LDA m, NULL, NULL, LDU m, NULL, LDVT n, &tmp,
 * LWORK -1, NULL, &info); *lwork = (int32_t) tmp, or 1 if that is 0. m, n >= 1.
 * FIDES_ERR_RUNTIME for info != 0 (scipy's RuntimeError "Memory error in
 * scipy.linalg.svd.", unreachable); FIDES_ERR_VALUE for m < 1 or n < 1. *lwork written
 * only on FIDES_OK. The value depends on (m, n) only and is not monotone (svd-5). */
int fx_sp_svd_query(int m, int n, int32_t *lwork);
/* u, s, vt = scipy.linalg.svd(a) (full_matrices=True, compute_uv=True, check_finite=True,
 * lapack_driver "gesdd"; scipy _decomp_svd.py, _batched_linalg_module.cc:431-530,
 * _linalg_svd.hh:46-207; facts svd-1..7) of an m x n a in `layout`, m, n >= 1. Steps:
 * any non-finite element -> FIDES_ERR_VALUE, no LAPACK call (svd-6: dgesdd can hang on
 * inf); max(m, n)^2 > 2^31 - 1 -> FIDES_ERR_VALUE, no LAPACK call (scipy's int32
 * index-overflow ValueError: HAS_ILP64 is False, full_matrices; _decomp_svd.py:184-190);
 * a copied bit for bit into a column-major scratch; fx_sp_svd_query (its
 * FIDES_ERR_RUNTIME); spl dgesdd("A", ...) with LWORK exactly the query value and an
 * IWORK of 8 * min(m, n) (decision P6); info > 0 -> FIDES_ERR_LINALG ("SVD did not
 * converge"), info < 0 -> FIDES_ERR_VALUE (svd-6). Outputs, written only on FIDES_OK:
 * s (min(m, n)) descending as dgesdd writes it (a -0.0 is kept, svd-3); U (m x m, C
 * order) unless U is NULL (fides never reads it; the LAPACK buffer is always passed);
 * VT (n x n, C order: VT[i*n + j] = vt[i, j]). FIDES_ERR_NOMEM; FIDES_ERR_VALUE for a
 * bad layout; m < 1 or n < 1 -> FIDES_ERR_UNSUPPORTED (scipy's size-0 path; unreachable,
 * svd-7). C-only size guard, checked ahead of the first step, before a is read (P1b-5; a
 * domain that the closed list of P1b-6 did not have, recorded in the P1b contract by the
 * audit of 2026-11-18, B2): when max(m, n)^2 <= 2^31 - 1 and the minimum workspace of
 * dgesdd for the shape (MINWRK of dgesdd.f, computed in 64 bits) exceeds 2^31 - 1, i.e.
 * min(m, n) >= 26754, or
 * min(m, n) >= 23170 with max(m, n) >= INT(min(m, n) * 11 / 6) -> FIDES_ERR_UNSUPPORTED;
 * after the query, a queried LWORK < 1 likewise (not reached once the first half passed).
 * The LP64 dgesdd computes these sizes in 32 bits: there its query answers a wrapped
 * LWORK below the minimum. A positive one passes dgesdd's own LWORK test and dgesdd would
 * run on a workspace far below its need; a negative one cannot be allocated at all.
 * scipy has the same hazard and no guard, so for a finite a there is no behaviour to
 * reproduce (inputs of 5.7 GB and more). Because the guard comes before the non-finite
 * step, a non-finite a of such a shape also answers FIDES_ERR_UNSUPPORTED where scipy
 * raises ValueError: a C-only change of the error class (P1b-5), not reached from S:353,
 * whose c[active] is finite (O10).
 * Site: S:353 svd(c[active]) (the caller gathers the rows in list order, svd-4). */
int fx_sp_svd(int layout, int m, int n, const double *a, double *s, double *U, double *VT);

/* Workspace query of np.linalg.lstsq (numpy umath_linalg.cpp init_gelsd :3887-3970;
 * facts L3, L4): npl dgelsd(M m, N n, NRHS 1, A, LDA max(1, m), B, LDB max(1, m, n), S,
 * RCOND, RANK, &wq, LWORK -1, &iq, &info) on scratch arguments it never reads;
 * *lwork = (int64_t) wq, *liwork = iq (the IWORK length). m, n >= 1. FIDES_ERR_RUNTIME
 * for info != 0 (an internal error: numpy fails silently there, L3; unreachable);
 * FIDES_ERR_VALUE for m < 1 or n < 1. Outputs written only on FIDES_OK. Never a formula:
 * iq grows with dgelsd's NLVL (L4). */
int fx_np_lstsq_query(int m, int n, int64_t *lwork, int64_t *liwork);
/* x, residuals, rank, s = np.linalg.lstsq(a, b, rcond=None) of an m x n a in `layout` and
 * a 1-D b (m), m, n >= 1 (numpy _linalg.py:2546-2557, umath_linalg.cpp lstsq<double>
 * :4148-4218; facts L1-L10). Steps: a copied bit for bit into a column-major A (every
 * zero sign kept, L9); any non-finite element of A -> FIDES_ERR_LINALG, no LAPACK call
 * (L6: "SVD did not converge in Linear Least Squares"); b is not checked (L7); B = b in a
 * buffer of max(m, n) doubles (its tail never matters, L5); rcond = (double) max(m, n) *
 * 0x1p-52 (L2); fx_np_lstsq_query; npl dgelsd with NRHS 1, LWORK exactly the query value
 * and an IWORK of the queried length (decision P6); info != 0 -> FIDES_ERR_LINALG.
 * Outputs, written only on FIDES_OK: x (n) = B[0 .. n-1]; s (min(m, n)) unless s is NULL;
 * *rank unless rank is NULL. The residuals are not computed (fides never reads them,
 * L10). FIDES_ERR_NOMEM; FIDES_ERR_VALUE for a bad layout; m < 1 or n < 1 ->
 * FIDES_ERR_UNSUPPORTED (numpy's empty path; unreachable). Never tests FP flags (L8).
 * Site: S:402 (the caller builds lhs = c[active].T, then hstack with -s, decision P9). */
int fx_np_lstsq(int layout, int m, int n, const double *a, const double *b, double *x,
                double *s, int *rank);

/* ======================================================================= */
/* P1b Task 4 -- root finders: scipy.optimize.newton (port), brentq (the     */
/*               wrapper of third_party/scipy/brentq.c), test hooks          */
/*               (src/roots.c)                                               */
/* ======================================================================= */

/* A scalar function f(x) and its closure data: the callback of fx_newton and fx_brentq,
 * with the signature of scipy's callback_type (Zeros/zeros.h). fides' secular and
 * dsecular are fx_secular_cb / fx_dsecular_cb (Task 6); a ctypes caller passes a
 * fidesc_ffi.ROOT_FN. A callback returns normally: fx_brentq longjmps only out of its own
 * NaN test, never out of the callback (B7). */
typedef double (*fx_root_fn)(double x, void *data);

enum {                              /* fx_newton outcomes, *path (facts N3, N6) */
    FX_NEWTON_FVAL0 = 1,            /* fval == 0 (-0.0 counts): returned p0 */
    FX_NEWTON_CLOSE = 2,            /* isclose(p, p0, rtol, atol=tol): returned p */
    FX_NEWTON_ZERO_DERIV = 3,       /* fder == 0: RuntimeError "Derivative was zero. ..." */
    FX_NEWTON_MAXITER = 4,          /* RuntimeError "Failed to converge after %d iterations, ..." */
    FX_NEWTON_BAD_TOL = 5,          /* tol <= 0: ValueError "tol too small (...)" */
    FX_NEWTON_BAD_MAXITER = 6,      /* maxiter < 1: ValueError */
    FX_NEWTON_HOOK = 7              /* the "newton" test hook returned its mode */
};
enum {                              /* fx_brentq outcomes, *path (facts B2-B7) */
    FX_BRENTQ_ENDPOINT = 1,         /* f(a) == 0 or f(b) == 0 (brentq.c:51-58): CONVERGED */
    FX_BRENTQ_CONVERGED = 2,        /* converged inside the loop (brentq.c:84-87) */
    FX_BRENTQ_SIGNERR = 3,          /* ValueError "f(a) and f(b) must have different signs" */
    FX_BRENTQ_CONVERR = 4,          /* RuntimeError "Failed to converge after %d iterations." */
    FX_BRENTQ_NAN = 5,              /* ValueError of _wrap_nan_raise: f returned a NaN */
    FX_BRENTQ_BAD_XTOL = 6,         /* xtol <= 0: ValueError "xtol too small (...)" */
    FX_BRENTQ_BAD_RTOL = 7,         /* rtol < 4 * eps: ValueError "rtol too small (...)" */
    FX_BRENTQ_BAD_MAXITER = 8,      /* maxiter < 0: ValueError "maxiter must be >= 0" */
    FX_BRENTQ_HOOK = 9              /* the "brentq" test hook returned its mode */
};

/* numpy.isclose(x, y, rtol, atol) of two float64 scalars (numpy _core/numeric.py:2412-2449;
 * facts N4): ((fabs(x - y) <= atol + rtol * fabs(y)) && isfinite(y)) || (x == y), every
 * operation rounded on its own (no FMA). 1 or 0. newton calls it as (p, p0): the old
 * iterate p0 is y. */
int fx_np_isclose(double x, double y, double rtol, double atol);
/* scipy.optimize.newton(func, x0, fprime, args, tol, maxiter, rtol=rtol) with fprime given,
 * fprime2 None, x1 None, full_output False, disp True: the scalar Newton branch of scipy
 * 1.18.1 _zeros_py.py (facts N1-N6; the N6 recipe). In order: the "newton" test hook (a
 * non-zero mode is returned at once: FX_NEWTON_HOOK, *iters and *ncalls 0, *root not
 * written, nothing evaluated); tol <= 0 (NaN passes) -> FIDES_ERR_VALUE; maxiter < 1 ->
 * FIDES_ERR_VALUE; p0 = x0 * 1.0 (a signalling NaN x0 is not quieted, decision P8); for
 * itr < maxiter: fval = func(p0, data); fval == 0 -> root p0; fder = fprime(p0, data);
 * fder == 0 -> FIDES_ERR_RUNTIME; p = p0 - fval / fder; fx_np_isclose(p, p0, rtol, tol)
 * -> root p; p0 = p. Exhausted -> FIDES_ERR_RUNTIME. Outputs, each may be NULL: *root the
 * root (FIDES_OK) or the value scipy's RuntimeError message prints (p0 for ZERO_DERIV, p
 * for MAXITER); *iters the iteration count (itr for FVAL0, itr + 1 for CLOSE and
 * ZERO_DERIV, maxiter for MAXITER, 0 for the checks); *ncalls the func + fprime calls
 * (counted in 64 bits; INT_MAX stands for every larger count, C-only: maxiter >= 2^30);
 * *path the FX_NEWTON_* code. func or fprime NULL -> FIDES_ERR_VALUE (C-only, before the
 * hook). ZERO_DERIV and MAXITER are the RuntimeError that S:227 catches; FIDES_ERR_VALUE
 * is not caught there (N6). Reentrant; its only state outside the arguments is the
 * read-only newton test hook (P1b-13). Site: S:212-220. */
int fx_newton(fx_root_fn func, fx_root_fn fprime, void *data, double x0, double tol,
              double rtol, int maxiter, double *root, int *iters, int *ncalls, int *path);
/* scipy.optimize.brentq(f, a, b, xtol=xtol, rtol=rtol, maxiter=maxiter) with full_output
 * False, disp True: the checks of _zeros_py.py:850-859 and _zerosmodule.c:72-135, the NaN
 * test of _wrap_nan_raise (:104-119), around the vendored third_party/scipy/brentq.c
 * (facts B1-B7; the K15 form). In order: the "brentq" test hook (a non-zero mode is
 * returned at once: FX_BRENTQ_HOOK, *ncalls 0, nothing evaluated); xtol <= 0 (NaN passes),
 * rtol < 0x1p-50 (NaN passes), maxiter < 0 -> FIDES_ERR_VALUE; then brentq.c, where every
 * f value is counted, then tested: a NaN -> FIDES_ERR_VALUE (longjmp out of brentq.c,
 * decision P4); SIGNERR -> FIDES_ERR_VALUE; CONVERR -> FIDES_ERR_RUNTIME; CONVERGED ->
 * FIDES_OK. a and b are used as given (fides' Python int 0 is +0.0). Outputs, each may be
 * NULL: *root the root (FIDES_OK), xcur (CONVERR) or the x whose value was NaN
 * (FX_BRENTQ_NAN, scipy's err._x), not written otherwise; *iters solver_stats.iterations,
 * -1 where brentq.c never sets it (the early returns, B5); *ncalls the f calls
 * (err._function_calls); *path the FX_BRENTQ_* code. f NULL -> FIDES_ERR_VALUE (C-only,
 * before the hook). The callback, the counters, the jmp_buf and the scipy_zeros_info live
 * in one _Thread_local context of src/roots.c (decision P4, P1b-12): thread-safe, but not
 * reentrant from its own callback (a nested call returns FIDES_ERR_UNSUPPORTED and
 * changes nothing). Site: S:234-242 (S:247 catches both statuses). */
int fx_brentq(fx_root_fn f, void *data, double a, double b, double xtol, double rtol,
              int maxiter, double *root, int *iters, int *ncalls, int *path);

/* Test hooks, the C twins of fides' tests that monkeypatch a function (decisions P1b-13,
 * P1c-10; contract P1d §2.8). Mode hooks: process-wide plain state in src/roots.c, not
 * thread-safe, never set outside tests; each name accepts the modes of its row of the
 * table there, the first of them FIDES_OK (off, the default):
 * - "newton", "brentq": FIDES_ERR_VALUE or FIDES_ERR_RUNTIME, which fx_newton / fx_brentq
 *   then return at entry, before any check or evaluation (tests/test_subproblem.py:198-215
 *   test_hard_case_sign, :303-315 test_brentq_fallback: the monkeypatched `fail(*args)`
 *   raises before reading its arguments); only these two, the classes S:227 and S:247
 *   treat differently;
 * - "lstsq_gelsd", "lstsq_gelsy": FIDES_ERR_LINALG, scipy.linalg.lstsq raising LinAlgError
 *   for that driver (ts:534-545 failing_lstsq);
 * - "negligible_bounce": FX_HOOK_FORCE_FALSE, is_negligible_bounce answering False
 *   (tsb:91-93).
 * fx_test_hook_set: FIDES_ERR_VALUE for a NULL or unknown name or a mode its row does not
 * list (nothing changed), else FIDES_OK. fx_test_hook_get: the mode of hook `name`, -1 for
 * a NULL or unknown name. fx_test_hook_reset: every mode hook back to FIDES_OK, then every
 * data hook back to off.
 * Data hooks: _Thread_local state in the file that uses it, with its own typed setter,
 * reset by fx_test_hook_reset after the mode hooks, in the order of contract P1d §2.8 (none
 * before P1d Task 7; Tasks 7 and 8a each add one line and Task 13 two, after the last of them):
 * - "clock" (src/clock.c, Task 7): fx_test_clock_script(n, t) scripts fx_clock_now.
 * - "step_shift" (src/loop.c, Task 8a): fx_test_step_shift_set(n, shift) shifts the chosen s.
 * - "refine_niter" (src/steps.c, Task 13): fx_test_refine_niter_set(buf, cap, len) lists niters.
 * - "loop_step" (src/loop.c, Task 13): fx_test_loop_step_set(fn, ctx) sees every loop step.
 */
int fx_test_hook_set(const char *name, int mode);
int fx_test_hook_get(const char *name);
void fx_test_hook_reset(void);

/* ======================================================================= */
/* P1b Task 5 -- quadratic_form and the 1-D subproblem (src/subproblem1d.c) */
/* ======================================================================= */

enum {                              /* fx_solve_1d_trust_region_subproblem paths (C7; keys §6.4) */
    FX_S1D_DELTA0 = 1,              /* S:53  delta == 0: delta * ones((1,)) */
    FX_S1D_S_ZERO = 2,              /* S:56  s == 0 (-0.0 counts, NaN does not): zeros((1,)) */
    FX_S1D_INTERIOR = 3,            /* S:67  a > 0 and norm(minq * s + s0) <= delta: minq */
    FX_S1D_BOUNDARY = 4             /* S:69  get_1d_trust_region_boundary_solution */
};
enum {                              /* fx_get_1d_trust_region_boundary_solution paths */
    FX_B1D_AUX0 = 1,                /* S:89  aux == 0: the Python float 0.0 */
    FX_B1D_ROOT0 = 2,               /* S:92  qs[0] < qs[1]: ts[0] */
    FX_B1D_ROOT1 = 3,               /* S:92  qs[1] < qs[0]: ts[1] */
    FX_B1D_ROOT0_TIE = 4,           /* S:92  qs[0] == qs[1]: ts[0] */
    FX_B1D_NAN_QS = 5               /* S:92  a NaN in qs: ts of the first NaN */
};

/* quadratic_form(q, p, x) (S:17-28; facts D1, §6.4): 0.5 * x.T.dot(q).dot(x) + p.T.dot(x)
 * in bytecode order: t = fx_np_vecmat_l(qlayout, n, n, x, q); v1 = fx_np_dot(n, t, 1, x,
 * 1); v2 = fx_np_dot(n, p, 1, x, 1); *qf = 0.5 * v1 + v2 (np.float64). q (n x n) in
 * qlayout: FX_COL at runtime (shess, C3), FX_ROW in fides' tests (decision P9); p and x
 * contiguous (C3). Never raises in fides. FIDES_ERR_NOMEM; FIDES_ERR_VALUE for a layout
 * other than FX_ROW / FX_COL; n < 1 -> FIDES_ERR_UNSUPPORTED (n >= 2 in every P0 call, C4;
 * n = 1 in the runs of test_c_n1.py, P1d Task 9). *qf written only on FIDES_OK. */
int fx_quadratic_form(int qlayout, int n, const double *q, const double *p, const double *x,
                      double *qf);
/* solve_1d_trust_region_subproblem(b, g, s, delta, s0) (S:31-71; facts D2, §6.5, §8): the
 * step length *tau (fides' fresh (1,)-array, decision P11). b (n x n) in blayout (FX_COL
 * at runtime, FX_ROW in fides' tests, P9); s with element stride incs >= 1 (1 at runtime,
 * 2n for TRStep2D's one-column subspace), passed as is to ddot and dgemv, never compacted
 * (P9); g and s0 contiguous. delta == 0 -> delta * 1.0 (a -0.0 delta gives -0.0); every
 * s[i] == 0 (-0.0 counts, a NaN does not) -> +0.0; a > 0 and norm(minq * s + s0) <= delta
 * -> minq; else fx_get_1d_trust_region_boundary_solution(...) * 1.0 (its +0.0 stays
 * +0.0). *path (may be NULL) gets the FX_S1D_* code. Never raises in fides with a float
 * delta (a Python-int delta is squared exactly there: src/options.c, Domain).
 * FIDES_ERR_NOMEM; FIDES_ERR_VALUE for a bad layout or incs < 1; n < 1 ->
 * FIDES_ERR_UNSUPPORTED. *tau and *path written only on FIDES_OK. */
int fx_solve_1d_trust_region_subproblem(int blayout, int n, const double *b, const double *g,
                                        const double *s, int incs, double delta,
                                        const double *s0, double *tau, int *path);
/* get_1d_trust_region_boundary_solution(b, g, s, s0, delta) (S:74-92; facts §6.6, §8): the
 * root of norm(s0 + t * s) = delta with the lower model value: a = dot(s, s);
 * bc = 2 * dot(s0, s) (s0 the left operand); c = dot(s0, s0) - delta * delta;
 * aux = bc + copysign(sqrt(fx_py_max2(fx_pow2(bc) - (4 * a) * c, 0.0)), bc); aux == 0 ->
 * +0.0 (the Python float 0.0); else ts = {(-aux) / (2 * a), (-2 * c) / aux},
 * qs[j] = quadratic_form(b, g, s0 + ts[j] * s) (fx_quadratic_form with blayout) and
 * *t = ts[fx_np_argmin(2, qs, 1)]. Layouts and strides as in
 * fx_solve_1d_trust_region_subproblem (P9). *path (may be NULL) gets the FX_B1D_* code.
 * Never raises in fides with a float delta (a Python-float delta overflows to inf in
 * delta * delta, without OverflowError; a Python-int delta is squared exactly and raises
 * it at S:79 once the square is too large for a double: src/options.c, Domain).
 * FIDES_ERR_NOMEM; FIDES_ERR_VALUE for a bad layout or incs < 1; n < 1 ->
 * FIDES_ERR_UNSUPPORTED. *t and *path written only on FIDES_OK. */
int fx_get_1d_trust_region_boundary_solution(int blayout, int n, const double *b,
                                             const double *g, const double *s, int incs,
                                             const double *s0, double delta, double *t,
                                             int *path);

/* ======================================================================= */
/* P1b Task 6 -- the n-D subproblem (src/subproblem_nd.c)                    */
/* ======================================================================= */

enum {                              /* step type of solve_nd (decision P11; fides' strings) */
    FX_STEP_ZERO = 0,               /* 'zero'   S:153 */
    FX_STEP_POSDEF = 1,             /* 'posdef' S:182 */
    FX_STEP_INDEF = 2,              /* 'indef'  S:226, S:246 */
    FX_STEP_HARD = 3                /* 'hard'   S:273 */
};
enum {                              /* path flags of solve_nd, a bit set; bit order = tag order of the §6.4 key */
    FX_SND_POSDEF_OUTSIDE = 0x0001,       /* S:184 mineig > 0, norm of the interior step > delta*(1+NORM_RTOL) */
    FX_SND_SECULAR_GE0 = 0x0002,          /* S:199 false: no root finding (tag secular_ge0_skip_root) */
    FX_SND_NEWTON_OK = 0x0004,            /* S:226 newton's root accepted */
    FX_SND_NEWTON_RUNTIME = 0x0008,       /* newton returned FIDES_ERR_RUNTIME, caught at S:227 */
    FX_SND_NEWTON_NORM_TOO_LARGE = 0x0010,/* newton returned a root, S:222 false */
    FX_SND_NEWTON_SKIPPED_POLE = 0x0020,  /* S:210 false: norm(_slam_coefs(mu_lo)) not finite */
    FX_SND_MU_HI_ROOT = 0x0040,           /* S:232 secular(mu_hi) <= 0: r = mu_hi, no brentq */
    FX_SND_BRENTQ_OK = 0x0080,            /* S:234 brentq returned a root */
    FX_SND_BRENTQ_RUNTIME = 0x0100,       /* brentq returned FIDES_ERR_RUNTIME, caught at S:247 */
    FX_SND_BRENTQ_VALUE = 0x0200,         /* brentq returned FIDES_ERR_VALUE, caught at S:247 */
    FX_SND_RET_INDEF_2ND = 0x0400,        /* S:246 returned 'indef' after S:229 */
    FX_SND_2ND_NORM_TOO_LARGE = 0x0800,   /* S:244 false */
    FX_SND_HARD = 0x1000,                 /* S:253 hard case reached */
    FX_SND_HARD_SCALED = 0x2000,          /* S:260 s *= delta / norm(s) */
    FX_SND_HARD_WMIN = 0x4000             /* S:268 norm(wmin) > 0 (clear: S:270 eigvecs[:, jmin]) */
};

/* _slam_coefs(lam, w, eigvals) (S:417-429; facts K3): el = ev[i] + lam; c[i] = el != 0 ?
 * w[i] / el : (w[i] != 0 ? copysign(inf, w[i]) : 0.0) (a NaN el divides; a NaN w at a
 * zero el gives copysign(inf, w)). n >= 0; c aliases neither w nor ev. With two different
 * NaNs in ev[i] and lam, C may keep the other payload than numpy (K3, O11; unreachable
 * from fides, whose eigvals are finite). */
void fx_slam_coefs(int n, double lam, const double *w, const double *ev, double *c);
/* _dslam_coefs(lam, w, eigvals) (S:432-443; K3): dc[i] = -c[i] (a sign flip of the
 * _slam_coefs value), then dc[i] = dc[i] / (ev[i] + lam) where ev[i] + lam != 0. */
void fx_dslam_coefs(int n, double lam, const double *w, const double *ev, double *dc);
/* slam(lam, w, eigvals, eigvecs) (S:446-468; facts §6.7): s = eigvecs.dot(c) with
 * c = _slam_coefs(lam, w, ev) in work (n doubles): fx_np_matvec(FX_COL, n, n, Z, c, 1, s),
 * Z the column-major eigenvectors of fx_sp_eigh. n >= 1. (dslam, S:471-490, is never
 * called by fides and is not translated.) */
void fx_slam(int n, double lam, const double *w, const double *ev, const double *Z, double *s,
             double *work);
/* secular(lam, w, eigvals, eigvecs, delta) (S:493-528; K3): m = min(ev), NaN if any
 * ev[i] is NaN; lam < -m -> +inf; sn = fx_np_norm(n, c, 1, NULL) of c = _slam_coefs (in
 * work, n doubles); sn > 0 ? 1.0 / sn - 1.0 / delta : +inf. eigvecs is never read and not
 * passed. delta has np.float64 semantics (1.0 / 0.0 is inf, never ZeroDivisionError; P8,
 * O13). */
double fx_secular(int n, double lam, const double *w, const double *ev, double delta,
                  double *work);
/* dsecular(lam, w, eigvals, eigvecs, delta) (S:531-567; K3, §6.7): c and dc as above (work
 * holds 2n doubles), sn = norm(c); sn > 0 ? (-fx_np_dot(n, c / sn, 1, dc / sn, 1)) / sn
 * (both quotients elementwise first) : +inf. No lam guard. */
double fx_dsecular(int n, double lam, const double *w, const double *ev, double delta,
                   double *work);

/* The args tuple (w, shifted, eigvecs, delta) of S:192 for the root-finder callbacks
 * (eigvecs is never read by secular or dsecular). */
typedef struct fx_secular_args {
    int n;
    const double *w;   /* n: w = -eigvecs.T.dot(g) */
    const double *ev;  /* n: shifted = eigvals - mineig */
    double delta;
    double *work;      /* 2n doubles of scratch */
} fx_secular_args;
/* fx_secular(a->n, lam, a->w, a->ev, a->delta, a->work) with a = args: an fx_root_fn. */
double fx_secular_cb(double lam, void *args);
/* fx_dsecular(a->n, lam, a->w, a->ev, a->delta, a->work) with a = args: an fx_root_fn. */
double fx_dsecular_cb(double lam, void *args);
/* "zero", "posdef", "indef", "hard" for FX_STEP_*; NULL for any other value. */
const char *fx_step_type_name(int step_type);

/* solve_nd_trust_region_subproblem(b, g, delta) (S:104-273; facts §1, §4, §5, §6.7, §7,
 * §8, §9): the step *s (n) and *step_type (FX_STEP_*). b (n x n) as a row-major buffer;
 * only S = 0.5 * (b + b.T) is read (one addition, then one product, per element, eigh-6),
 * so an F-ordered b may be passed as its own buffer: S is the same; g contiguous. In
 * order: delta == 0 -> zeros (+0.0), FX_STEP_ZERO; S in a column-major scratch;
 * fx_sp_eigh(FX_COL, n, S, ...) (its FIDES_ERR_VALUE for a non-finite S and its
 * FIDES_ERR_LINALG are returned); w = -(Z.T.dot(g)) (fx_np_matvec(FX_ROW, n, n, Z, g),
 * then a sign flip); jmin = fx_np_argmin; mineig > 0: the interior step slam(+0.0, w,
 * eigvals, Z), returned as FX_STEP_POSDEF if its norm is <= delta * (1.0 + 1e-10), else
 * muinit = mineig; otherwise muinit = +0.0; shifted = eigvals - mineig; if
 * secular(muinit) < 0: mu_lo, mu_hi, mutol (K2); if norm(_slam_coefs(mu_lo)) is finite,
 * fx_newton(fx_secular_cb, fx_dsecular_cb, args, mu_lo, mutol, 1e-12, 100): FIDES_OK ->
 * slam(r, w, shifted, Z), returned as FX_STEP_INDEF if its norm is <= delta * (1.0 +
 * 1e-10); FIDES_ERR_RUNTIME -> caught (S:227); any other status is returned (uncaught in
 * fides); then secular(mu_hi) <= 0 -> r = mu_hi, else fx_brentq(fx_secular_cb, args,
 * mu_lo, mu_hi, mutol, 0x1p-50, 500): FIDES_ERR_RUNTIME and FIDES_ERR_VALUE caught
 * (S:247), any other status returned. fides catches by class (S:227 RuntimeError, S:247
 * RuntimeError and ValueError, subclasses included); on the statuses the two root finders
 * can return these C sets are the same, and the C-only FIDES_ERR_UNSUPPORTED always
 * propagates (catch sets of P1b-13). slam(r) within the norm bound -> FX_STEP_INDEF;
 * finally the hard case (K8, K4, §6.7) -> FX_STEP_HARD. *path (may be NULL) gets the
 * FX_SND_* flags of the path taken (0 for 'zero' and 'posdef'); it is written on every
 * return, with the flags reached so far on an error. FIDES_ERR_NOMEM; n < 1 ->
 * FIDES_ERR_UNSUPPORTED (C-only: fides returns zeros for delta == 0 and raises ValueError
 * otherwise; unreachable). *s and *step_type written only on FIDES_OK. A Python-float
 * delta above ~1.34e154 in the hard case (OverflowError in fides) is not modelled
 * (decision P8). */
int fx_solve_nd_trust_region_subproblem(int n, const double *b, const double *g, double delta,
                                        double *s, int *step_type, int *path);

/* ======================================================================= */
/* P1b Task 7 -- the bounded active-set subproblem (src/subproblem_bounded.c) */
/* ======================================================================= */

enum {                              /* termination of solve_bounded (C7; keys §6.4, first match) */
    FX_SBD_MODEL_INCREASE = 1,      /* S:385 t * grad.dot(p) + 0.5 * t * t * p.dot(b.dot(p)) > 0 */
    FX_SBD_RELEASED_T0 = 2,         /* S:390 iblock == released and t == 0 */
    FX_SBD_NOT_ACTIVE = 3,          /* S:394 no active bound and no block */
    FX_SBD_LAM_MIN_OK = 4,          /* S:407 lam.min() >= 10 * eps * (norm(b) * norm(s) + norm(g)) */
    FX_SBD_MAXITER = 5              /* S:410 while-else: niter == maxiter = 2 * len(d) + 10 */
};

/* s, niter = solve_bounded_trust_region_subproblem(b, g, delta, a, lb, ub, s0) (S:281-414;
 * facts D4-D6, §2, §3, §6.8, §6.9, K4-K6, C4, C7): the step *s (k) and *niter. a (n x k),
 * b (k x k), C order required, no layout argument (an exception of P1b-4: K9, the row
 * norms of S:333 hold for a C-ordered a only, and the b products of facts §6.8 are FX_ROW
 * recipes; every runtime a and b is C, C3); g, s0 (k),
 * lb, ub (n) contiguous; the caller's arrays are never written. n >= 0 bounded rows (n == 0
 * or every bound dropped: null = eye(k), S:356, §6.9); k >= 2. Every product follows the
 * recipes of §6.8 (fx_np_norm_axis1 at S:333, fx_np_matvec / fx_np_vecmat / fx_np_matmat
 * for the null space, never a shortcut); svd(c[active]) is fx_sp_svd(FX_ROW, na, k, ...)
 * on the active rows gathered in list order (svd-4), U NULL; the inner call S:361 is
 * fx_solve_nd_trust_region_subproblem(nn, B', g', r, ...) with B' row-major (P9);
 * lstsq(lhs, grad) is fx_np_lstsq(FX_COL, k, na or na + 1, ...) on lhs = c[active].T built
 * column by column, -s appended as the last column when norm(s) >= delta * (1 - 1e-10)
 * (S:399-402). Errors propagate as fides raises them: the FIDES_ERR_VALUE and
 * FIDES_ERR_LINALG of fx_sp_svd (svd-6), of the inner n-D call and of fx_np_lstsq (L6);
 * FIDES_ERR_NOMEM. k < 2 -> FIDES_ERR_UNSUPPORTED (C-only: numpy's dims-of-1 dispatch of
 * null.T.dot(b) at k == 1 is outside fx_np_matmat's domain, O19; trust_region and the
 * tests use k >= 2); n < 0 -> FIDES_ERR_VALUE; n > (INT_MAX - 10) / 4 or k * k > INT_MAX
 * -> FIDES_ERR_UNSUPPORTED (C-only size guard: len(d) <= 2n, so maxiter = 2 * len(d) + 10
 * of S:346 and the k * k length of norm(b) must fit in int). These three checks run in the
 * order n < 0, k < 2, size, before any input is read. The FIDES_ERR_UNSUPPORTED of
 * fx_sp_svd's workspace guard propagates too (C-only: an na x k c[active] of 5.7 GB and
 * more), from inside the loop, after the inputs were read. *path (may be NULL) gets the
 * FX_SBD_* code. *s, *niter and *path written only on FIDES_OK. The S:410 debug message is
 * not emitted (fidesc does not log). */
int fx_solve_bounded_trust_region_subproblem(int n, int k, const double *b, const double *g,
                                             double delta, const double *a, const double *lb,
                                             const double *ub, const double *s0, double *s,
                                             int *niter, int *path);

/* ======================================================================= */
/* P1c Task 2 -- elementwise, sparse and reduction ops of the step layer      */
/* ======================================================================= */

enum { FX_OP_ADD = 0, FX_OP_SUB = 1, FX_OP_MUL = 2, FX_OP_DIV = 3 };

/* out[i] = a[i] <op> b[i], i < n, as numpy's unbuffered inner loop over two contiguous
 * float64 arrays: each element rounded on its own, a the left operand; two NaN operands
 * give the payload of P1c-11's measured rule for <op> (Task 2: the part of numpy's loop
 * that computes element i, FX_K17), quieted. out may alias a or b. n >= 0. */
void fx_np_binop_vv(int op, int n, const double *a, const double *b, double *out);
/* out[i] = s <op> b[i] (a scalar left operand: alpha * d, beta * d, theta * v). */
void fx_np_binop_sv(int op, int n, double s, const double *b, double *out);
/* out[i * inca] = a[i * inca] <op> s (a scalar right operand: v / nv, sc * delta,
 * s * alpha), read and written through the element stride inca >= 1 (out == a at st:33 on
 * the stride-2n eig column of st:356-359). inca != 1 is numpy's strided loop: the scalar
 * part of P1c-11's rule at every i. A caller whose numpy operand is a strided view passes
 * the view and its stride, never a contiguous copy: for n > 8 the copy changes the rule
 * (Task 2 Step 1). */
void fx_np_binop_vs(int op, int n, const double *a, int inca, double s, double *out);
/* nss[iminbr] *= -1 (st:576): for k in order, v[idx[k]] = v[idx[k]] * -1.0 (a Python int
 * -1 times a float64 element is a multiplication by -1.0: MULPD returns a NaN element
 * quieted with its sign kept, unlike unary minus; everything else, +-0 included, flips).
 * Written as isnan(x) ? quiet(x) : -x: GCC folds x * -1.0 into -x (Task 2 replay). */
void fx_np_imul_neg1_at(double *v, int nidx, const int *idx);
/* s0[iminbr] += theta * br[iminbr] * og[iminbr] (st:616-617): numpy's fancy += is
 * getitem, add, setitem: t = fx_np_binop_sv(MUL, theta, br[idx]); t = fx_np_binop_vv(MUL,
 * t, og[idx]); u = s0[idx]; fx_np_iadd(nidx, u, t), an in-place add (one index keeps the
 * NaN of t, P1d Task 9); s0[idx[k]] = u[k] in order.
 * FIDES_ERR_NOMEM. */
int fx_np_iadd_prod_at(double *s0, int nidx, const int *idx, double theta, const double *br,
                       const double *og);
/* np.min / np.max of a 1-D float64 array of n >= 1 elements with element stride inc:
 * value, zero sign and NaN payload of numpy 2.5.4's X86_V4 loop (loops_minmax.dispatch.c.src,
 * read in Task 2 Step 1). r = a[0]; inc == 1 is simd_reduce_c over the n - 1 others: 8
 * lanes set to r, 64 then 8 elements per step with the lane op, the horizontal reduce in
 * GCC's _mm512_reduce_*_pd order (the canonical NaN if a lane is NaN), then a scalar tail;
 * inc != 1 is the 8-accumulator scalar unroll and its tail. The lane and scalar op is
 * fx_np_minimum / fx_np_maximum. P0 item 8 pinned contiguous lengths 1-69; Task 2 pins
 * inc 1 and 2 up to n = 10007. */
double fx_np_min_reduce(int n, const double *a, int inc);
double fx_np_max_reduce(int n, const double *a, int inc);
/* np.max(np.vstack([a, b]), axis=0) (st:228-236), a and b contiguous, out may alias a:
 * out[i] = fx_np_maximum(a[i], b[i]) for n >= 2; for n == 1 numpy reduces the two
 * contiguous elements as a 1-D max, out[0] = fx_np_max_reduce(2, {a[0], b[0]}, 1) (a NaN
 * a[0] gives the canonical NaN; Task 2 Step 1). */
void fx_np_max_axis0_2(int n, const double *a, const double *b, double *out);
/* scaling.dot(v) for scaling = csc_matrix(np.diag(d)) (scipy _matmul_vector, csc_matvec):
 * out[i] = fx_sp_diag_mul(d[i], v[i]); v contiguous (every P1c site, Task 2). */
void fx_sp_diag_matvec(int n, const double *d, const double *v, double *out);
/* shess = np.asarray(scaling * hess * scaling + g_dscaling) (st:171-173), n x n, F order:
 * entry (i, j) = fx_sp_diag_mul(d[j], fx_sp_diag_mul(d[i], H_ij)) (H read by hlayout),
 * then for every i with gd[i] != 0 (stored): shess_ii = shess_ii + gd[i] (scipy
 * _add_dense: csr_todense adds data into the F-ordered copy, no 0.0 +).
 * Then st:174: FIDES_ERR_RUNTIME when an entry of shess or of sg (n) is not finite, with
 * shess written. FIDES_ERR_VALUE for an hlayout that is neither FX_ROW nor FX_COL (C-only,
 * before anything is written). */
int fx_shess(int n, int hlayout, const double *hess, const double *d, const double *gd,
             const double *sg, double *shess);

/* ======================================================================= */
/* P1c Task 3 -- products of the step layer (src/blas.c)                    */
/* ======================================================================= */

/* A subspace (n x k) as fides holds it: layout FX_ROW or FX_COL (a is the C or the F
 * buffer), and for k == 1 the element stride colinc of its one column (1, or 2n for
 * TRStep2D's eig column, read in place; P1c-18). k >= 0; a may be NULL when k == 0. */
typedef struct fx_subspace {
    int n, k, layout, colinc;
    const double *a;
} fx_subspace;

/* chess = subspace.T.dot(shess.dot(subspace)) (st:253): shess F (n x n); out k x k, C
 * order. numpy's dispatch per geometry is §3 row st:253 (Task 3 Step 1): k == 1 is dgemv
 * and 0.0 + ddot with the column's own stride. k == 0 writes nothing. FIDES_ERR_NOMEM
 * (scratch n x k). */
int fx_np_subspace_chess(const fx_subspace *sub, const double *shess, double *chess);
/* cg = subspace.T.dot(v) (st:256, v = shess.dot(ss0) + sg contiguous), out (k); k == 1 is
 * 0.0 + ddot with the column's own stride. k == 0 writes nothing. */
void fx_np_subspace_tdot(const fx_subspace *sub, const double *v, double *out);
/* ss = subspace.dot(c) (st:281 with c = np.real(sc), st:702, st:719), out (n), c (k)
 * contiguous. k == 1, n > 1: numpy's column . scalar branch, daxpy(n, c[0], column, its own
 * stride, out, 1) into the zeroed out (the eig column with stride 2n, never copied).
 * k == 0: out zeroed. Always FIDES_OK (nothing is allocated; the int is kept for the
 * callers of Tasks 6 and 10). */
int fx_np_subspace_dot(const fx_subspace *sub, const double *c, double *out);

/* ======================================================================= */
/* P1c Task 4 -- LAPACK of the step layer (src/lapack.c)                    */
/* ======================================================================= */

/* np.linalg.eig(a) (st:326; p0-facts item 6, correction 2): numpy 2.5.4 _linalg.py eig and
 * umath_linalg.cpp eig_wrapper / init_geev. a (n x n) in layout, finite (else
 * FIDES_ERR_LINALG, numpy's _assert_finite, before LAPACK); npl dgeev('N', 'V') with
 * LDA = LDVL = LDVR = n on numpy's buffer (a | wr | wi | vr in one allocation, VL = vr
 * unreferenced) after its LWORK query on that buffer; w (2n doubles: re, im interleaved,
 * complex128) and v (2n * n doubles, complex128 C order: element (i, j) at 2 * (i * n + j))
 * assembled as numpy assembles them: +0.0 imaginary parts for a real eigenvalue's column,
 * (re, im) and (re, -im) for a conjugate pair. dgeev info != 0 -> FIDES_ERR_LINALG. The
 * C-only refusals of the table above -> FIDES_ERR_UNSUPPORTED. FIDES_ERR_NOMEM. w and v
 * are written only on FIDES_OK. */
int fx_np_eig(int layout, int n, const double *a, double *w, double *v);

enum { FX_LSTSQ_GELSD = 0, FX_LSTSQ_GELSY = 1 };
/* scipy.linalg.lstsq(a, b, lapack_driver=driver)[0] (st:58) for a square a (n x n) in
 * layout and b (n): scipy 1.18.1 _batched_linalg._lstsq (src/_linalg_lstsq.hh), cond = eps
 * (cond=None; not numpy's eps * max(m, n)), M = N = n, NRHS = 1, LDA = LDB = n, the query on
 * NULL arrays with its answer through _calc_lwork (gelsd: and LIWORK), scipy's buffer
 * (work | a | b in one allocation), gelsy's jpvt zeroed. In this order: an unknown driver
 * or layout -> FIDES_ERR_VALUE; n < 1 -> FIDES_ERR_UNSUPPORTED; the hooks lstsq_gelsd /
 * lstsq_gelsy (P1c-10); check_finite: a non-finite a or b -> FIDES_ERR_VALUE; a failed
 * query, an LWORK outside int32 or a failed allocation -> FIDES_ERR_NOMEM (scipy's
 * MemoryError); LAPACK info < 0 -> FIDES_ERR_VALUE ("Internal LAPACK errors"), info > 0 ->
 * FIDES_ERR_UNSUPPORTED (scipy raises nothing and returns x unwritten). scipy 1.18.1 never
 * raises LinAlgError here: FIDES_ERR_LINALG comes only from the hooks. x and *rank (rank
 * may be NULL) are written only on FIDES_OK. */
int fx_sp_lstsq(int driver, int layout, int n, const double *a, const double *b, double *x,
                int *rank);
/* The LWORK that scipy.linalg.svd(a, full_matrices=False) queries (_linalg_svd.hh
 * _svd_gesdd: spl dgesdd JOBZ 'S' on NULL arrays, LDA = LDU = m, LDVT = min(m, n); an
 * answer of 0 becomes 1). Any shape, nothing allocated, a wrapped answer returned as it
 * is. m < 1 or n < 1 -> FIDES_ERR_VALUE; query info != 0 -> FIDES_ERR_RUNTIME (scipy's
 * "Memory error in scipy.linalg.svd."). */
int fx_sp_svd_s_query(int m, int n, int32_t *lwork);
/* scipy.linalg.svd(a, full_matrices=False) (scipy 1.18.1 _decomp_svd.py svd, _linalg_svd.hh
 * _svd_gesdd with JOBZ 'S'): a (m x n) in layout; s (min(m, n)), U (m x min(m, n), C order)
 * and VT (min(m, n) x n, C order); U and VT may be NULL. In this order: an unknown layout
 * -> FIDES_ERR_VALUE; m < 1 or n < 1 -> FIDES_ERR_UNSUPPORTED; the size guard of the table
 * above -> FIDES_ERR_UNSUPPORTED before a is read; a non-finite a -> FIDES_ERR_VALUE;
 * scipy's index guard, m * n > 2^31 - 1 -> FIDES_ERR_VALUE; the query; scipy's buffer
 * (work | a | U | VT in one allocation) and IWORK of 8 * min(m, n); dgesdd info > 0 ->
 * FIDES_ERR_LINALG, info < 0 -> FIDES_ERR_VALUE. FIDES_ERR_NOMEM. The outputs are
 * written only on FIDES_OK. */
int fx_sp_svd_s(int layout, int m, int n, const double *a, double *s, double *U, double *VT);
/* scipy.linalg.orth(a) (st:628; p0-facts correction 4; _decomp_svd.py orth, rcond=None):
 * a (m x k) C order (the fancy-indexed rows); fx_sp_svd_s, then rcond = eps * max(m, k),
 * tol = amax(s, initial=0.) * rcond, *num = count(s > tol), q (m x *num, C order) = the
 * leading *num columns of U. m == 0 or k == 0: svd's size-0 path, *num = 0 and nothing
 * else (measured: orth of a (0, k) array is (0, 0), of an (m, 0) array (m, 0)). m < 0 or
 * k < 0 -> FIDES_ERR_VALUE. Otherwise the statuses of fx_sp_svd_s. */
int fx_sp_orth(int m, int k, const double *a, double *q, int *num);

enum { FX_HOOK_FORCE_FALSE = 100 };   /* a hook mode that no status takes (P1c-10) */
/* fx_test_hook_set/get/reset keep their signatures; the names and modes are P1c-10's
 * table. A name outside the table or a mode its row does not list -> FIDES_ERR_VALUE. */

/* ======================================================================= */
/* P1c Task 6 -- the step core (src/steps.c)                                */
/* ======================================================================= */

enum {                       /* fx_trs types, fides' `type` strings (fx_trs_type_name) */
    FX_TRS_ND = 1,           /* TRStepFull 'nd' */
    FX_TRS_2D = 2,           /* TRStep2D '2d' */
    FX_TRS_CGS = 3,          /* TRStepSteihaug 'cgs' */
    FX_TRS_TRR = 4,          /* TRStepReflected 'trr' */
    FX_TRS_TRT = 5,          /* TRStepTruncated 'trt' */
    FX_TRS_G = 6,            /* GradientStep 'g' */
    FX_TRS_REF = 7           /* RefinedStep 'ref' */
};
const char *fx_trs_type_name(int type);

typedef struct fx_tr_ctx fx_tr_ctx;      /* opaque (P1c-5) */
typedef struct fx_trs fx_trs;            /* opaque */

/* The common arguments of every Step (st:107-191) and the shess they all compute
 * (P1c-4). x, ub, lb are referenced, not copied (st:144, :160-161): they must outlive the
 * context. sg, d, gd and hess are copied. delta and theta are np.float64 values. *status,
 * checked in this order: FIDES_ERR_UNSUPPORTED for n < 1 or n > 46340 (C-only, decision
 * H3: n * n fits in an int; fides_create refuses n < 1), FIDES_ERR_VALUE for an hlayout
 * other than FX_ROW and FX_COL (C-only), FIDES_ERR_NOMEM, FIDES_ERR_RUNTIME (st:175),
 * else FIDES_OK. NULL on any error. */
fx_tr_ctx *fx_tr_ctx_new(int n, const double *x, const double *sg, int hlayout,
                         const double *hess, const double *d, const double *gd, double delta,
                         double theta, const double *ub, const double *lb, int has_sgnorm0,
                         double sgnorm0, int *status);
void fx_tr_ctx_free(fx_tr_ctx *c);
/* Read access for the tests: the context's shess (n x n, F order, copied out). */
int fx_tr_ctx_shess(const fx_tr_ctx *c, double *out);

/* normalize(v) (st:24-33): nv = fx_np_norm(n, v, inc, work); if nv > 0, v[i*inc] = v[i*inc]
 * / nv in place (fx_np_binop_vs); *divided (may be NULL) = (nv > 0). work: n doubles (may
 * be NULL when inc == 1). */
void fx_normalize(int n, double *v, int inc, double *work, int *divided);

/* Constructors: Step.__init__ then the class's own __init__. On error nothing is
 * returned (NULL) and *status says why. */
fx_trs *fx_trs_full_new(const fx_tr_ctx *c, int *status);        /* st:295-309 */
fx_trs *fx_trs_gradient_new(const fx_tr_ctx *c, int *status);    /* st:636-651 */
/* Step.calculate / CGStep.calculate / RefinedStep.calculate by type (P1c-3). */
int fx_trs_calculate(fx_trs *st, const fx_tr_ctx *c);
void fx_trs_free(fx_trs *st);

/* Field accessors (P1c-5). Names are fides' attribute names: "x", "s", "ss", "sc", "og_s",
 * "og_ss", "og_sc", "sg", "s0", "ss0", "br", "subspace", "chess", "cg", "sslb", "ssub",
 * "guess", and the scalars "qpval", "alpha", "theta", "delta", "minbr", "qpval0",
 * "sgnorm0" (CG steps only, st:405-407).
 * fx_trs_get_d copies min(count, cap) doubles to out (a matrix in its own layout) and
 * writes *rows, *cols (a vector: cols = -1; a scalar: rows = cols = 0 and layout -1),
 * *layout (FX_ROW / FX_COL, or -1) and *colinc (the subspace column stride, else 1);
 * FIDES_ERR_VALUE for a name the type does not have (fides would raise AttributeError:
 * "newton" of an n == 1 TRStep2D, "sslb" of a non-refined step). An attribute that is
 * None in fides (the subspace before a constructor sets it, a step not yet calculated) is
 * FIDES_OK with rows = cols = -1 and nothing copied; "k" reads -1 then. "sc" of
 * compute_step's np.empty((0, 0)) gives rows = cols = 0 and layout FX_ROW; CG's zeros((0,))
 * gives rows = 0, cols = -1 (P1c-18 geometry). */
int fx_trs_get_d(const fx_trs *st, const char *name, double *out, int cap, int *rows,
                 int *cols, int *layout, int *colinc);
/* Integer fields: "type", "iminbr" (ordered), "reflection_indices", "truncation_indices"
 * (insertion order, P1c-21), "posdef", "newton", "path" (the FX_TRS_P_* bits), "k". *len
 * = the count (1 for a scalar). FIDES_ERR_VALUE as above. */
int fx_trs_get_i(const fx_trs *st, const char *name, int *out, int cap, int *len);

enum {                                   /* fx_trs path bits (§4.3 derives them in Python) */
    FX_TRS_P_N1 = 1u << 0,               /* st:333 TRStep2D with len(sg) == 1 */
    FX_TRS_P_CASE0 = 1u << 1,            /* st:343-346 newton step inside the region */
    FX_TRS_P_CASE1 = 1u << 2,            /* st:349 posdef, newton step outside */
    FX_TRS_P_CASE2 = 1u << 3,            /* st:356-357 not posdef */
    FX_TRS_P_PARALLEL = 1u << 4,         /* st:368 norm(s_grad) <= spacing(1) */
    FX_TRS_P_NEWTON_GELSY = 1u << 5,     /* st:58 reached with driver gelsy */
    FX_TRS_P_NEWTON_GRAD = 1u << 6,      /* st:64-65 both drivers failed */
    FX_TRS_P_NORMALIZE_SKIP = 1u << 7,   /* a normalize of this step with nv > 0 false */
    FX_TRS_P_K0 = 1u << 8,               /* st:264 compute_step with k == 0 */
    FX_TRS_P_K1 = 1u << 9,               /* st:278 the 1-D solver */
    FX_TRS_P_KN = 1u << 10,              /* st:269 the n-D solver */
    FX_TRS_P_NO_NONZERO = 1u << 11,      /* st:223 false: br stays inf */
    FX_TRS_P_ALPHA0 = 1u << 12,          /* st:242 alpha = 0.0 (not min(1, t) > 0) */
    FX_TRS_P_ALPHA1 = 1u << 13,          /* st:242 alpha = 1.0 (not t < 1) */
    FX_TRS_P_ALPHA_MID = 1u << 14,       /* st:242 alpha = theta * minbr */
    FX_TRS_P_CG_INIT = 1u << 15,         /* st:482 */
    FX_TRS_P_CG_CURV = 1u << 16,         /* st:499 */
    FX_TRS_P_CG_BOUNDARY = 1u << 17,     /* st:505-512 */
    FX_TRS_P_CG_RESID = 1u << 18,        /* st:520 */
    FX_TRS_P_CG_CONV = 1u << 19,         /* st:522 */
    FX_TRS_P_CG_MAXITER = 1u << 20,      /* st:529-533 */
    FX_TRS_P_CG_NSS0 = 1u << 21,         /* st:438-439 */
    FX_TRS_P_CG_ETA = 1u << 22,          /* st:427 */
    FX_TRS_P_REF_IMMOVABLE = 1u << 23,   /* st:677 some dscaling == 0 */
    FX_TRS_P_REF_SC_NONFINITE = 1u << 24,/* st:701 false */
    FX_TRS_P_REF_PULLBACK = 1u << 25,    /* st:708 */
    FX_TRS_P_REF_FALLBACK = 1u << 26,    /* st:710-714 */
    FX_TRS_P_TRUNC_EMPTY = 1u << 27,     /* st:628 orth kept no column */
    FX_TRS_P_BOUNCE_NOT_SUBSET = 1u << 28,  /* sb:44 */
    FX_TRS_P_BOUNCE_SHORT = 1u << 29,    /* sb:45 True */
    FX_TRS_P_BOUNCE_LONG = 1u << 30      /* sb:45 False */
};

/* solve_newton(shess, sg, logger) (st:36-65): for driver gelsd then gelsy,
 * fx_sp_lstsq(driver, FX_COL, n, shess, sg, s, NULL), and on FIDES_OK s[i] = -s[i] (st:58,
 * unary minus: the sign bit flips, NaN included); on FIDES_ERR_LINALG (only the hooks
 * lstsq_gelsd / lstsq_gelsy give it, P1c-7) the next driver; after both, s[i] = -sg[i]
 * (st:65). Any other status propagates with s unwritten: FIDES_ERR_VALUE, FIDES_ERR_NOMEM
 * and the C-only FIDES_ERR_UNSUPPORTED (n < 1; LAPACK info > 0). *path |=
 * FX_TRS_P_NEWTON_GELSY before the gelsy call and FX_TRS_P_NEWTON_GRAD before st:65, the
 * twins of the message sites st:60-63 and st:64 (P1c-8). shess F (n x n), sg and s
 * contiguous. */
int fx_solve_newton(int n, const double *shess, const double *sg, double *s,
                    unsigned *path);
/* TRStep2D.__init__ (st:320-368): eig (st:326), posdef (st:327, fx_cabs: P1c-12), then N1
 * (n == 1), case 0, or case 1 or 2 with or without PARALLEL; in case 2 s_newt and the
 * parallel subspace are the stride-2n eig column (P1c-18), and st:360 multiplies that view
 * (§3). *status: the statuses of fx_np_eig (its FIDES_ERR_LINALG unreachable after st:174)
 * and of fx_solve_newton, FIDES_ERR_NOMEM; NULL on error. */
fx_trs *fx_trs_2d_new(const fx_tr_ctx *c, int *status);

/* TRStepSteihaug.__init__ (st:382-407 via CGStep): Step.__init__, then sgnorm0 = the
 * context's sgnorm0 when it has one (as given: 0, -0.0, inf, NaN payloads; P1c-17), else
 * fx_sp_norm(n, sg) (scipy's dnrm2). The subspace stays None ("k" reads -1) until
 * calculate. *status: FIDES_ERR_NOMEM; NULL on error. */
fx_trs *fx_trs_cgs_new(const fx_tr_ctx *c, int *status);
/* CGStep.calculate (st:409-444) with TRStepSteihaug.conj_grad (st:475-533), the
 * FX_TRS_CGS case of fx_trs_calculate. Path bits: CG_ETA when 0 < scale * nsg < sgnorm0
 * (st:426); exactly one exit, CG_INIT, CG_CURV, CG_BOUNDARY, CG_RESID, CG_CONV or
 * CG_MAXITER; CG_NSS0 when norm(ss) > 0 is false (k = 0, else k = 1). CG_CURV, CG_RESID
 * and CG_MAXITER are the message sites st:495-498, st:516-519 and st:529-532 (P1c-8).
 * Statuses: FIDES_ERR_NOMEM only (the refusals of the boundary solution cannot occur:
 * FX_COL, incs 1, n >= 1). */
int fx_trs_cg_calculate(fx_trs *st);

/* TRStepReflected.__init__ (st:561-581) and TRStepTruncated.__init__ (st:609-633) after
 * prev, a calculated step of context c (any type): Step.__init__; s0 and ss0 (reflected:
 * prev's s + s0 and ss + ss0; truncated: prev's s0 and ss0 plus theta * br * og_s, og_ss at
 * prev's iminbr); x = c's x + s0 (P1c-18); the subspace (reflected: prev's og_ss with the
 * iminbr entries times -1, normalized, one column; truncated: prev's subspace with the iminbr
 * rows zeroed, orth of the rows still nonzero, the other rows exactly +0.0); the reflection
 * or truncation set (prev's iminbr). Path bits: NORMALIZE_SKIP when normalize divided
 * nothing (st:577), TRUNC_EMPTY when orth kept no column (st:628). *status: FIDES_ERR_VALUE
 * (C-only) for prev NULL, of another context or not calculated (fides raises TypeError at
 * st:570, IndexError at st:616); the statuses of fx_sp_orth (FIDES_ERR_VALUE for a kept row
 * that is not finite: scipy's ValueError); FIDES_ERR_NOMEM. NULL on error. */
fx_trs *fx_trs_reflected_new(const fx_tr_ctx *c, const fx_trs *prev, int *status); /* st:544-581 */
fx_trs *fx_trs_truncated_new(const fx_tr_ctx *c, const fx_trs *prev, int *status); /* st:592-633 */
/* is_negligible_bounce(rtr_step) (sb:21-47) on a calculated step: *out = 0 and
 * BOUNCE_NOT_SUBSET when an iminbr index is not in its reflection set (sb:43-44), else
 * *out = norm(ss) <= 1e-8 * norm(ss + ss0) and BOUNCE_SHORT or BOUNCE_LONG (sb:45-47); the
 * bit goes into rtr's path (the outcome is the candidate's path). The hook negligible_bounce
 * at FX_HOOK_FORCE_FALSE answers 0 and sets no bit (P1c-10). FIDES_ERR_VALUE (C-only, before
 * the hook) for rtr NULL or not calculated (fides: TypeError at sb:45); FIDES_ERR_NOMEM. */
int fx_is_negligible_bounce(fx_trs *rtr, int *out);

typedef struct fx_tr_result fx_tr_result;   /* opaque: the candidate list (P1c-6) */
/* An empty list for n variables: capacity 2n + 2, chosen -1, path 0, no context.
 * FIDES_ERR_UNSUPPORTED (C-only, as fx_tr_ctx_new) for n < 1 or n > 46340; FIDES_ERR_NOMEM. */
fx_tr_result *fx_tr_result_new(int n, int *status);
void fx_tr_result_free(fx_tr_result *r);
int fx_tr_result_count(const fx_tr_result *r);
/* Borrowed; NULL outside 0 <= i < count. */
const fx_trs *fx_tr_result_step(const fx_tr_result *r, int i);
int fx_tr_result_chosen(const fx_tr_result *r);
unsigned fx_tr_result_path(const fx_tr_result *r);               /* FX_TR_P_* */
/* The context the result owns (made by fx_trust_region) or NULL; the result's n. A result
 * filled by fx_stepback_* does not own the context its caller passed. */
const fx_tr_ctx *fx_tr_result_ctx(const fx_tr_result *r);
int fx_tr_result_n(const fx_tr_result *r);
/* Internal reads for src/trust_region.c (the structs are private to src/steps.c). */
int fx_tr_ctx_n(const fx_tr_ctx *c);
double fx_trs_alpha_of(const fx_trs *st);
int fx_trs_k_of(const fx_trs *st);           /* subspace.shape[1]; -1 for None */
double fx_trs_qpval_of(const fx_trs *st);
/* stepback_reflect / stepback_truncate (sb:50-111, :114-169): append their candidates to r,
 * in order, each calculated, and OR the loop's exit into r's path (RFL_ALPHA1, RFL_BOUNCE or
 * RFL_MAXN; TRN_ALPHA1 or TRN_EMPTY). FIDES_ERR_VALUE (C-only, nothing appended) for r or c
 * NULL or r's n not c's; else the statuses of the constructors, fx_trs_calculate and
 * fx_is_negligible_bounce, the candidates appended before the error kept. */
int fx_stepback_reflect(fx_tr_result *r, const fx_tr_ctx *c, const fx_trs *tr_step);
int fx_stepback_truncate(fx_tr_result *r, const fx_tr_ctx *c, const fx_trs *tr_step);

enum {                                    /* fx_tr_result path bits */
    FX_TR_P_STEPBACK = 1u << 0,           /* tr:103 true */
    FX_TR_P_REFINE_K1 = 1u << 1,          /* tr:154 refine with subspace.shape[1] <= 1 */
    FX_TR_P_RFL_ALPHA1 = 1u << 2,         /* sb:101-102 alpha == 1.0 */
    FX_TR_P_RFL_BOUNCE = 1u << 3,         /* sb:101-102 negligible bounce */
    FX_TR_P_RFL_MAXN = 1u << 4,           /* sb:100 range exhausted */
    FX_TR_P_TRN_ALPHA1 = 1u << 5,         /* sb:161-162 */
    FX_TR_P_TRN_EMPTY = 1u << 6,          /* sb:160 subspace.shape[1] == 0 */
    FX_TR_P_SEL_TIE = 1u << 7,            /* tr:181 two candidates share the minimum */
    FX_TR_P_SEL_NAN = 1u << 8             /* tr:181 a NaN qpval */
};

/* RefinedStep.__init__ (st:663-685) after prev: the subspace as a C-order copy (st:669),
 * chess and cg copied (st:670-671); sslb and ssub (st:676-681) are -inf and +inf, and for
 * every index whose scaling diagonal is not 0 (a NaN is movable) theta * (lb - x)[i] / d[i]
 * and theta * (ub - x)[i] / d[i]; FX_TRS_P_REF_IMMOVABLE when some d[i] == 0. guess = prev's
 * sc, qpval0 = prev's qpval, the reflection and truncation sets of prev (st:682-685,
 * P1c-18). FIDES_ERR_VALUE (C-only, checked first): c or prev NULL, prev of another context
 * or not calculated, or without chess or cg. FIDES_ERR_UNSUPPORTED (C-only, decision D10):
 * k < 2, the bounded solver's own limit (P1b O19), where fides builds its RefinedStep;
 * trust_region builds one only for k > 1 (tr:154-157), so fides_minimize never asks.
 * FIDES_ERR_NOMEM. NULL on error. */
fx_trs *fx_trs_refined_new(const fx_tr_ctx *c, const fx_trs *prev, int *status);
/* RefinedStep.calculate after the bounded solve (st:700-722), from a given sc of k doubles
 * (the ports of ts:307 and ts:327, P1c-10): nss = norm(subspace . sc) when sc is all finite,
 * else +inf and FX_TRS_P_REF_SC_NONFINITE (st:700-702). When nss > delta: sc * delta / nss
 * and FX_TRS_P_REF_PULLBACK if nss <= delta * (1 + 1e-6) (st:707-708), else sc is the guess
 * and FX_TRS_P_REF_FALLBACK (st:709-714; the message site st:710, P1c-8). The guess stays
 * aliased to sc (P1c-18): step_back's sc *= alpha scales it, and the guess accessor returns
 * sc. Then ss = clip(subspace . sc, sslb, ssub), s, step_back, qpval on ss alone
 * (st:719-722). FIDES_ERR_VALUE (C-only): st NULL, of another context or not a refined
 * step, nothing written; the statuses of fx_np_subspace_dot and fx_quadratic_form,
 * FIDES_ERR_NOMEM. */
int fx_trs_refined_finish(fx_trs *st, const fx_tr_ctx *c, const double *sc);
/* RefinedStep.calculate (st:687-722), the FX_TRS_REF case of fx_trs_calculate: the bounded
 * solve from the guess (P1b, its statuses), then fx_trs_refined_finish. */
int fx_trs_ref_calculate(fx_trs *st);

/* trust_region(x, g, hess, scaling, delta, dv, theta, lb, ub, subspace_dim,
 * stepback_strategy, logger, sgnorm0) (tr:28-181): sg = fx_sp_diag_matvec(d, g) (tr:84);
 * gd[i] = fabs(g[i]) * dv[i] (tr:86, stored iff != 0, so -0.0 is read as +0.0, P1c-4); the
 * context; the candidates in fides' order into r; r's chosen = fx_np_argmin over the
 * qpvals (tr:180-181: the first NaN, else the first minimum). subspace_dim and stepback are
 * the FIDES_SUBSPACE_* / FIDES_STEPBACK_* values (public enums of include/fidesc.h). r must
 * be fresh (fx_tr_result_new(n), nothing added); it owns the context afterwards, which
 * references x, lb and ub: they must outlive r.
 * Path bits of r: FX_TR_P_STEPBACK when tr:103 is true (alpha < 1.0 and n > 1; exactly then
 * the message site tr:169 runs, P1c-8); FX_TR_P_REFINE_K1 inside that block under refine
 * when the step has k <= 1 (tr:154-157: no refined step); fx_stepback_*'s bits (mixed ORs
 * both); FX_TR_P_SEL_NAN when a qpval is NaN, else FX_TR_P_SEL_TIE when two or more qpvals
 * equal the minimum.
 * FIDES_ERR_VALUE (C-only, nothing written): r NULL, not fresh or of another n (so n is
 * 1..46340, fx_tr_result_new's bound, decision H3); subspace_dim or stepback not a public
 * enum value. Then fx_tr_ctx_new's statuses (hlayout: FIDES_ERR_VALUE; a non-finite shess
 * or sg: FIDES_ERR_RUNTIME, st:175) and the candidates' (FIDES_ERR_LINALG,
 * FIDES_ERR_VALUE: fides raises); on such an error r holds the candidates computed so far. */
int fx_trust_region(int n, const double *x, const double *g, int hlayout, const double *hess,
                    const double *d, double delta, const double *dv, double theta,
                    const double *lb, const double *ub, int subspace_dim, int stepback,
                    int has_sgnorm0, double sgnorm0, fx_tr_result *r);

/* ======================================================================= */
/* P1d Task 3 -- broadcast products (src/stepops.c; add_transposed in       */
/*               src/hessinit.c)                                            */
/* ======================================================================= */

/* np.outer(a, b) = multiply(a[:, None], b[None, :]) (numpy 2.5.4 numeric.py:990) into the
 * C-order n x n out: out[i * n + j] = a[i] * b[j], each rounded on its own. Two NaN operands
 * give K17 `*` inside numpy's buffered pieces (P1d-6): for 3 <= n <= 2730 pieces of
 * (8192 / n) * n elements, each a `vv *` call (n <= 2: one sv call per row, left payload); for
 * 2731 <= n <= 4102 the left payload everywhere; above, the nditer rule Task 3 states and
 * probes. Precondition 1 <= n <= 46340; out aliases neither a nor b. */
void fx_np_outer(int n, const double *a, const double *b, double *out);
/* d[:, None] * M * d[None, :] (mi:897), left to right: t = d[:, None] * M (broadcast `*`,
 * d the left operand), out = t * d[None, :] (t the left operand); each element rounded on
 * its own; the two-NaN rule of each broadcast multiply is the one Task 3 measures (probes at
 * n = 1, 2, 3, 9, 91, 300; n = 1 by Task 9); above n = 300 the nditer source rule Task 3
 * states (§8). Precondition 1 <= n <= 46340; out may alias M, not d. */
void fx_np_bcast_rowcol(int n, const double *d, const double *M, double *out);
/* a + a.T for a C-order n x n a (mi:898 shess + shess.T): out[i * n + j] = a[i * n + j] +
 * a[j * n + i], the right payload where np_add_tail(n, i * n + j) is true
 * (src/hessinit.c:95-105, the rule fx_hess_get_mat already uses for BG/BB; measured to
 * n = 9002, above it the same NP_BUFSIZE rule, unmeasured, §8). Precondition
 * 1 <= n <= 46340; out does not alias a. Defined in src/hessinit.c. */
void fx_np_add_transposed(int n, const double *a, double *out);

/* ======================================================================= */
/* P1d Task 4 -- np.linalg.eigvalsh (src/lapack.c)                          */
/* ======================================================================= */

/* np.linalg.eigvalsh(a) with UPLO='L' (mi:898): the row-major n x n a is linearized to a
 * column-major copy (numpy's linearize_matrix), npl dsyevd('N', 'L') after numpy's
 * workspace query (lwork = (int64_t) work[0] of the query, liwork = iwork[0], exactly),
 * w = the n eigenvalues in ascending order. FIDES_ERR_VALUE (C-only): a or w NULL, n < 1 or
 * n > 46340. FIDES_ERR_BLAS: fx_blas() failed. FIDES_ERR_UNSUPPORTED (C-only): the query
 * returned info != 0, a WORK answer outside [0, 2^63) or a negative LIWORK. FIDES_ERR_NOMEM.
 * FIDES_ERR_LINALG: the solve returned info != 0 (numpy's "Eigenvalues did not converge");
 * w is then left unchanged. */
int fx_np_eigvalsh(int n, const double *a, double *w);

/* ======================================================================= */
/* P1d Task 5 -- Hessian updates: iterative schemes (src/hessian.c)         */
/* ======================================================================= */

/* Hessian path bits (P1d-10, §4.3): bit = "line L of hessian_approximation.py executed"
 * during the call unless the comment says otherwise; OR-ed into *path (path may be NULL).
 * Task 5 defines all of them. */
enum {
    FX_HU_P_BROY_SKIP = 1u << 0,        /* ha:695 return zeros (b == 0, or b < 0 and enforce) */
    FX_HU_P_BROY_C0 = 1u << 1,          /* ha:704 `elif np.any(u)` evaluated (c == 0) */
    FX_HU_P_BROY_C0_ANYU = 1u << 2,     /* ha:707 return zeros (c == 0 and any(u)) */
    FX_HU_P_BROY_NOCURV = 1u << 3,      /* ha:697 executed with b < 0 (enforce false) */
    FX_HU_P_BROY_PHI = 1u << 4,         /* ha:702 executed (phi != 0.0 and c != 0) */
    FX_HU_P_PHI_OUTSIDE = 1u << 5,      /* ha:702 executed with phi outside [0, 1] or NaN */
    FX_HU_P_SR1_SKIP = 1u << 6,         /* ha:233 */
    FX_HU_P_BB_SKIP = 1u << 7,          /* ha:305 */
    FX_HU_P_BB_DZERO = 1u << 8,         /* ha:303 executed with d == 0 (v == 0: NaN update) */
    FX_HU_P_SWITCH_ACTIVE = 1u << 9,    /* ha:341 executed with self._switched True: the inner
                                           get_mat (ha:54 or ha:247) is called from ha:341; in C
                                           set only in the switched branch of _switched_update */
    FX_HU_P_SWITCH_DECIDED = 1u << 10,  /* _switched goes False -> True in this call */
    FX_HU_P_HFIX_GATE_TEST = 1u << 11,  /* ha:375 */
    FX_HU_P_HFIX_GATE_BODY = 1u << 12,  /* ha:376 */
    FX_HU_P_HFRAC_GATE_TEST = 1u << 13, /* ha:413 */
    FX_HU_P_HFRAC_GATE_BODY = 1u << 14, /* ha:414 */
    FX_HU_P_FX_SETMAT = 1u << 15,       /* ha:468 (and :469) */
    FX_HU_P_FX_ELSE = 1u << 16,         /* ha:471 */
    FX_HU_P_GNSBFGS_IF = 1u << 17,      /* ha:648 */
    FX_HU_P_GNSBFGS_ELSE = 1u << 18,    /* ha:660 */
    FX_HU_P_INNER_TYPE = 1u << 19       /* the first update of a non-iterative inner raised
                                           TypeError (ha:340 / ha:471); status FIDES_ERR_TYPE */
};

/* Doubles of the caller workspace that every fx_hess_* update and fx_hess_dispatch needs:
 * 3 * n * n + 6 * n + m * n (m = 0 outside RES mode), in size_t; 1 <= n <= 46340. */
size_t fx_hess_work_len(int n, int m);
/* numpy 2.5.4 scalar math of two float64 scalars, a <op> b (op FX_OP_ADD/SUB/MUL/DIV; a
 * Python float operand is converted to float64 first): the IEEE result, and for two NaN
 * operands the payload numpy keeps, written as an explicit pick (as fx_k17 does), never left
 * to the compiler's operand order. The pick is the one Task 5's L0 probe measures
 * (`test_c_hess_iter.py`: Python float * np.float64 and np.float64 <op> np.float64, both
 * orders, both signs, quiet and signalling payloads). Used where fides stores a scalar-scalar
 * result: ha:703 `phi * c` (left phi, right c), mi:664-667 `norm(fn.res) / norm(fo.res)` and
 * mi:723 `actual_decrease / predicted_decrease` (loop.c, the trust-region ratio). */
double fx_np_scalar_binop(int op, double a, double b);

/* broyden_class_update(y, s, mat, phi, enforce_curv_cond) (ha:664-711) into the C-order
 * n x n out (out aliases none of mat, y, s): u = mat.dot(s) (FX_ROW matvec), c = u.s,
 * b = y.s (fx_np_dot); ha:693-695 zeros (+0.0) when b == 0 or (b < 0 and enforce);
 * update = outer(y, y) / b; if c != 0: update -= outer(u, u) / c and, if phi != 0.0,
 * v = y / b - u / c, update += (phi * c) * outer(v, v) with phi * c =
 * fx_np_scalar_binop(FX_OP_MUL, phi, c); elif any(u) (a NaN counts, -0.0 does not): zeros;
 * each operation the helper of §3.2. Path bits BROY_*, PHI_OUTSIDE. */
void fx_hess_broyden_class_update(int n, const double *y, const double *s, const double *mat,
                                  double phi, int enforce_curv_cond, double *out, double *work,
                                  unsigned *path);
/* IterativeHessianApproximation.update(s, y) (ha:105-116): _compute_update (Broyden family
 * ha:162-165, SR1 :223-233, BG :265-267, BB :297-305) into hs->diff, then _apply_update
 * hs->hess += hs->diff (vv `+` of n * n, also after a skip branch, H13). FIDES_ERR_TYPE for
 * a kind outside BROYDEN..BB (fides' TypeError for a non-iterative inner, ha:340 / ha:471):
 * nothing written, FX_HU_P_INNER_TYPE set. FIDES_ERR_VALUE (C-only) for hs NULL. */
int fx_hess_iter_update(fx_hess_state *hs, const double *s, const double *y, double *work,
                        unsigned *path);
/* HessianApproximation.set_mat(mat) (ha:72-85): hs->hess = bit copy of mat; diff untouched. */
void fx_hess_set_mat(fx_hess_state *hs, const double *mat);
/* get_diff() (ha:70; BG/BB ha:250-251: (diff + diff.T) / 2 through fx_np_add_transposed and
 * a vs `/` of n * n). FX and the hybrids: their own diff. out C order. */
void fx_hess_get_diff(const fx_hess_state *hs, double *out);
/* get_structured_diff() (ha:554-555): hs->sdiff copied into out (fides returns the array
 * itself, so the values are equal); FIDES_ERR_VALUE (C-only) when the scheme is not
 * structured. */
int fx_hess_get_structured_diff(const fx_hess_state *hs, double *out);

/* ======================================================================= */
/* P1d Task 7 -- loop pieces and the clock (src/loop.c, src/clock.c)        */
/* ======================================================================= */

/* Loop path bits (P1d-10), OR-ed into opt->paths. */
#define FX_LP_P_SGNORM0                 (1ull << 0)   /* mi:505-508 (iteration == 1) */
#define FX_LP_P_NONFINITE_TRIAL_MSG     (1ull << 1)   /* mi:545-546 (message site) */
#define FX_LP_P_ACCEPTED                (1ull << 2)   /* mi:558 true */
#define FX_LP_P_TRR_NONFINITE           (1ull << 3)   /* mi:707-713 */
#define FX_LP_P_TRR_PRED_NONPOS         (1ull << 4)   /* mi:720-721 */
#define FX_LP_P_TRR_RATIO_NAN           (1ull << 5)   /* mi:723 gives NaN */
#define FX_LP_P_TRR_INCREASE            (1ull << 6)   /* mi:735-741 */
#define FX_LP_P_TRR_DELTA_OVERFLOW      (1ull << 7)   /* mi:740 gives inf */
#define FX_LP_P_TRR_INTERIOR_ETA        (1ull << 8)   /* tr_ratio >= eta and interior_solution */
#define FX_LP_P_TRR_DECREASE            (1ull << 9)   /* mi:742-747 */
#define FX_LP_P_TRR_INTERMEDIATE        (1ull << 10)  /* mi:748-753 */
#define FX_LP_P_TRR_ACCEPT_LE_MU        (1ull << 11)  /* 0 < tr_ratio <= mu (accepted, decreased) */
#define FX_LP_P_EIGVALSH                (1ull << 12)  /* mi:898 called */
#define FX_LP_P_EIG_NONFINITE           (1ull << 13)  /* mi:899-900 returns False */
#define FX_LP_P_SADDLE                  (1ull << 14)  /* mi:828 */
#define FX_LP_P_FTOL                    (1ull << 15)  /* mi:833-845 */
#define FX_LP_P_XTOL                    (1ull << 16)  /* mi:846-853 */
#define FX_LP_P_GTOL_ABS                (1ull << 17)  /* mi:855-861 */
#define FX_LP_P_GTOL_REL                (1ull << 18)  /* mi:863-869 */
#define FX_LP_P_STOP_CONVERGED          (1ull << 19)  /* mi:914-915 */
#define FX_LP_P_STOP_MAXITER            (1ull << 20)  /* mi:917-924 */
#define FX_LP_P_STOP_MAXTIME            (1ull << 21)  /* mi:930-936 */
#define FX_LP_P_STOP_DELTA              (1ull << 22)  /* mi:938-944 */
#define FX_LP_P_STOP_MONITOR            (1ull << 23)  /* Task 10 */
#define FX_LP_P_RAISE_NOT_FINITE        (1ull << 24)  /* mi:515 */
#define FX_LP_P_RAISE_TR                (1ull << 25)  /* trust_region raised (mi:517) */
#define FX_LP_P_EXCEEDED_BOUNDARY_TRIAL (1ull << 26)  /* mi:538 (D39) */
#define FX_LP_P_RAISE_EVAL              (1ull << 27)  /* mi:539 evaluator error */
#define FX_LP_P_RAISE_EIGVALSH          (1ull << 28)  /* mi:898 LinAlgError */
#define FX_LP_P_RAISE_HESS_TYPE         (1ull << 29)  /* mi:628-672 inner TypeError */
#define FX_LP_P_RAISE_IN_BOUNDS         (1ull << 30)  /* mi:677 */
#define FX_LP_P_STEP_SHIFT              (1ull << 31)  /* the step_shift test hook was applied */

/* time.time(): clock_gettime(CLOCK_REALTIME) in seconds as a double, or the next value of
 * the `clock` test hook's script when one is set (its last value repeated once exhausted). */
double fx_clock_now(void);
/* check_continue (mi:905-946): converged -> 0; iteration >= maxiter -> exitflag MAXITER, 0;
 * elapsed = fx_clock_now() - starttime, time_remaining = maxtime - elapsed,
 * avg = elapsed / (iteration + (iteration == 0)); time_remaining < avg -> exitflag MAXTIME,
 * 0; delta < np.spacing(1) -> exitflag DELTA_TOO_SMALL, 0; else 1. The STOP_* bit of the
 * branch taken. */
int fx_check_continue(fides_optimizer *opt);
/* update_tr_radius (mi:682-754) for the trial fn and the chosen step's ss, ss0, og_ss and
 * qpval (read once through the accessors) and this iteration's dv; writes delta, tr_ratio
 * and the counters per §3.1; returns accepted (tr_ratio > 0.0). work: 2 * n doubles. */
int fx_update_tr_radius(fides_optimizer *opt, const fx_funout *fn, const double *ss,
                        const double *ss0, const double *og_ss, double qpval,
                        const double *dv, double *work);
/* check_convergence(step, funout, accepted) (mi:756-872): x, grad, fval_grad, hess from fn
 * when accepted, else the optimizer's; v, dv = fx_get_affine_scaling of that point; the
 * saddle test (mi:822-826) is evaluated only when opt has no scheme and
 * gnorm <= fx_py_max2(gatol, grtol * fabs(fval_grad)), in that order with short-circuit, and
 * only then calls fx_has_negative_curvature; writes converged and exitflag. Returns FIDES_OK,
 * or fx_has_negative_curvature's error status (LINALG, NOMEM, UNSUPPORTED) with converged and
 * exitflag unchanged. work: 2 * n * n + 4 * n doubles. */
int fx_check_convergence(fides_optimizer *opt, const fx_funout *fn, const double *ss,
                         const double *ss0, int accepted, double *work);
/* has_negative_curvature(hess, grad, v, dv) (mi:874-903), op by op (§3.3); *neg = 0 or 1;
 * EIGVALSH / EIG_NONFINITE / RAISE_EIGVALSH OR-ed into *paths (may be NULL). Statuses of
 * fx_np_eigvalsh. work: 2 * n * n + 2 * n doubles. */
int fx_has_negative_curvature(int n, const double *hess, const double *grad, const double *v,
                              const double *dv, int *neg, double *work, uint64_t *paths);
/* clock hook (P1d-14): t NULL or n == 0 turns it off; else fx_clock_now returns t[0],
 * t[1], ... (copied; FIDES_ERR_VALUE for n < 0 or n > 64). C-only, test use. */
int fx_test_clock_script(int n, const double *t);
void fx_clock_hook_reset(void);

/* ======================================================================= */
/* P1d Task 6 -- Hessian updates: hybrids, FX, structured, dispatch          */
/*               (src/hessian.c; nested inners in src/hessinit.c)            */
/* ======================================================================= */

/* HybridFixed.update(s, y, hess, iter_since_tr_update) (ha:367-376): _switched_update
 * (ha:339-342: fx_hess_iter_update on hs->inner first, then new = the inner's get_mat if
 * switched, else hess; diff = new - hess_old (vv `-`); hess = copy of new); then ha:375-376
 * (switched = iter_since_tr_update >= switch_iteration, long compare). FIDES_ERR_TYPE (a
 * non-iterative inner) before any write. */
int fx_hess_hybrid_fixed_update(fx_hess_state *hs, const double *s, const double *y,
                                const double *hess, long iter_since_tr_update, double *work,
                                unsigned *path);
/* HybridFraction.update(s, y, hess, tr_nonupdates, iterations) (ha:404-414): as above, then
 * if !switched and iterations > 25: switched = (double) tr_nonupdates / (double) iterations
 * > switch_threshold (Python int true division, exact for operands below 2^53). */
int fx_hess_hybrid_fraction_update(fx_hess_state *hs, const double *s, const double *y,
                                   const double *hess, long tr_nonupdates, long iterations,
                                   double *work, unsigned *path);
/* FX.update(delta, gamma, r, rprev, hess) (ha:439-472), m the residual length: ratio =
 * (rprev.rprev - r.r) / rprev.rprev (three fx_np_dot of length m, in that order); if
 * ratio >= hybrid_tol: diff = hess - the inner's get_mat (vv `-`), fx_hess_set_mat(inner,
 * hess); else fx_hess_iter_update(inner, delta, gamma), diff = the inner's get_diff.
 * FIDES_ERR_TYPE from the else branch with nothing written. */
int fx_hess_fx_update(fx_hess_state *hs, int m, const double *delta, const double *gamma,
                      const double *r, const double *rprev, const double *hess, double *work,
                      unsigned *path);
/* SSM (ha:575-585), TSSM (ha:605-615), GNSBFGS (ha:644-661) update(s, y, yb, r, hess): the
 * sequences of §3.2, each ending in _update_hess_and_store_diff(new) (ha:95-97:
 * diff = new - hess, vv `-` of n * n with new the left operand, then hess = a bit copy of
 * new); norm(r) = fx_np_norm of length m, evaluated each time fides evaluates it (three
 * times in TSSM). y is used only by GNSBFGS's np.eye(len(y)). FIDES_OK for a structured
 * kind; FIDES_ERR_VALUE (C-only) otherwise. */
int fx_hess_structured_update(fx_hess_state *hs, int m, const double *s, const double *y,
                              const double *yb, const double *r, const double *hess,
                              double *work, unsigned *path);
/* Optimizer.update's scheme part (mi:622-674) as a pure function: s = fn->x - x,
 * y = fn->grad - grad (vv `-`, n); the isinstance order of mi:628-672 (iterative,
 * HybridFixed, HybridFraction, FX, structured); FX's gamma and the structured yb (with
 * mi:664-667's scaling for TSSM and GNSBFGS, q = fx_np_scalar_binop(FX_OP_DIV,
 * norm(fn.res), norm(fo.res))) per §3.2; then hess_out = fx_hess_get_mat(hs).
 * fo is the last accepted Funout, fn the new one; the counters are the values after
 * update_tr_radius of the same iteration (iteration = opt->iteration, mi:643). Returns
 * FIDES_OK, the update's FIDES_ERR_TYPE, or FIDES_ERR_VALUE (C-only) for kind NONE or not a
 * kind (mi:671-672, unreachable in fides); on an error hess_out is untouched. *path gets the
 * update's FX_HU_P_* bits. work: fx_hess_work_len(n, m) doubles. */
int fx_hess_dispatch(fx_hess_state *hs, int n, int m, const fx_funout *fn,
                     const fx_funout *fo, const double *x, const double *grad,
                     long iter_since_tr_update, long n_intermediate, long iteration,
                     double *hess_out, double *work, unsigned *path);

/* ======================================================================= */
/* P1d Task 8a -- the iteration loop (src/loop.c)                           */
/* ======================================================================= */

/* Optimizer.update(step, funout_new, funout) (mi:607-680): with a scheme fx_hess_dispatch
 * (Task 6) into opt->hess (work opt->wk), else a copy of fn->hess (mi:676); then
 * fx_check_in_bounds(fn->x) (FIDES_ERR_RUNTIME, exitflag EXCEEDED_BOUNDARY: hess already
 * new, x/fval/grad old); then fval, x, grad copies. *hu_path (may be NULL) gets the
 * update's bits (0 without a scheme). Returns FIDES_OK, FIDES_ERR_TYPE, FIDES_ERR_RUNTIME,
 * or FIDES_ERR_VALUE (C-only, §8 row 36): fx_hess_dispatch's (a kind it refuses, §8 row 35;
 * hess, x, fval and grad untouched, *hu_path 0) or, without a scheme, fn->hess NULL
 * (nothing written, *hu_path 0; fides' minimize then always evaluates the Hessian,
 * mi:267-268). The `update` entry of the Hessian comparator (§5). */
int fx_optimizer_update(fides_optimizer *opt, const fx_funout *fn, const fx_funout *fo,
                        unsigned *hu_path);
/* The while loop of minimize (mi:497-563) after fx_minimize_setup: :497-560 translated;
 * :562-563 and :565-569 (the history) are never reached, since fides_create refuses a
 * history_file (P1d-2), and :571's return is fides_minimize's. The records and exit states
 * of P1d-11, one fx_tr_result per iteration (P1d-12); returns the run's status.
 * opt->paths gets the FX_LP_P_* bits, opt->hu_paths the OR of every update's FX_HU_P_*
 * word. C-only FIDES_ERR_VALUE: a step_shift whose length is not n, after fx_trust_region
 * and before mi:538 (the test hook only: no §8 row); a chosen step that lacks one of s, s0,
 * ss, ss0 and og_ss (unreachable: every fides step has all five). */
int fx_minimize_loop(fides_optimizer *opt);
/* step_shift hook (P1d-14, D39): shift NULL, or n == 0 with any shift, turns it off; else
 * FIDES_ERR_VALUE for n < 0 or n > 64 (nothing changed), and otherwise a copy of n doubles
 * that the loop adds to the chosen step's s after fx_trust_region and before mi:538 (one
 * fx_np_binop_vv ADD), setting FX_LP_P_STEP_SHIFT. C-only, test use (no §8 row). */
int fx_test_step_shift_set(int n, const double *shift);
/* Resets the data hooks of src/loop.c: step_shift (Task 8a), loop_step (Task 13 adds it);
 * called by fx_test_hook_reset. */
void fx_loop_hooks_reset(void);

/* ======================================================================= */
/* P1d Task 9 -- trace limits and the in-place add                           */
/*               (src/optimizer.c; fx_np_iadd in src/stepops.c)              */
/* ======================================================================= */
/* fx_minimize_setup's comment gains: a trace attached together with
 * options.maxiter > INT_MAX (the trace's iteration token is int, rec_d's `(int)` cast)
 * -> FIDES_ERR_UNSUPPORTED (C-only), checked with the n > 20 test before anything runs. */

/* a += b over n doubles as numpy 2.5.4's in-place add (src/stepops.c): n == 1 runs through
 * numpy's iterator, so two NaN operands give b's NaN, quieted; n >= 2 is the trivial loop,
 * fx_np_binop_vv(FX_OP_ADD, n, a, b, a). The in-place adds of fides: ha:122 _hess += _diff,
 * ha:583, :613, :655 A += _structured_diff, ha:703 update += in broyden_class_update, and
 * the gathered add of st:616-617 (fx_np_iadd_prod_at). n >= 0; b is only read. */
void fx_np_iadd(int n, double *a, const double *b);

/* ======================================================================= */
/* P1d Task 10 -- stop hook (src/loop.c, src/optimizer.c)                    */
/* ======================================================================= */
/* No internal declaration: static int fx_monitor_stops(fides_optimizer *opt) in src/loop.c
 * returns 0 when monitor_fn is NULL; else builds fides_progress {iteration, the evaluator's
 * nfev, fval, delta, fval_min, n, x, grad} and calls fn(&p, ctx); non-zero -> stopped = 1,
 * exitflag = FIDES_EXIT_MAXITER, FX_LP_P_STOP_MONITOR, returns 1. */

/* ======================================================================= */
/* P1d Task 13 -- recorders and make_non_degenerate                          */
/*                (src/steps.c, src/loop.c, src/bounds.c)                    */
/* ======================================================================= */

/* refine_niter hook: buf NULL turns it off; else fx_trs_ref_calculate appends the niter of
 * every bounded solve that returned FIDES_OK (src/steps.c:1341-1356 at f092439) to buf
 * while *len < cap; *len counts the appended values. No clip: niter <= maxiter =
 * 2 * len(d) + 10 (sp:346), which the solver's size guard keeps in an int (§8 row 12).
 * FIDES_ERR_VALUE for cap < 0 or len NULL with buf non-NULL. */
int fx_test_refine_niter_set(int *buf, int cap, int *len);
void fx_steps_hooks_reset(void);
/* loop_step hook: called after every fx_trust_region call of the loop that returned
 * FIDES_OK, with read-only views of the optimizer (x), the scaling diagonal d, delta_iter
 * and the result r. fn NULL turns it off. Distinct from the public monitor. */
typedef void (*fx_loop_step_fn)(const fides_optimizer *opt, const double *d,
                                double delta_iter, const fx_tr_result *r, void *ctx);
int fx_test_loop_step_set(fx_loop_step_fn fn, void *ctx);
/* make_non_degenerate (mi:1020-1025): opt->x = fx_project_into_bounds(opt->x) with the
 * optimizer's margins; its status (FIDES_ERR_RUNTIME, exitflag EXCEEDED_BOUNDARY). */
int fx_make_non_degenerate(fides_optimizer *opt);

#endif /* FIDESC_INTERNAL_H */
