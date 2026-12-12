/* nist_capi.h -- exception-free C seam over the C++17 NIST StRD port.
 *
 * The port (benchmarks/nist/include/nist/nist.hpp) is C++17 and signals a bad
 * problem id by throwing std::out_of_range. lib_hpcopt is C and Fortran: an
 * exception that crosses into a C frame is undefined behaviour, and one that
 * reaches the MPI runtime takes the whole job down. Every function below is
 * therefore a try/catch(...) wrapper that turns any failure into a value:
 *
 *   - int-returning functions:     0 on success, -1 on any failure
 *   - double-returning functions:  NaN on any failure
 *
 * "Any failure" includes an out-of-range id (valid ids are 1..27), a NULL
 * output pointer where one is required, and an out-of-range `which` in
 * nist_c_start. No exception escapes any of these functions.
 *
 * Sizes. nist_c_info gives n (parameters) and m (observations) for a problem;
 * every buffer below is the caller's and must be at least that long:
 *
 *   lb, ub, b   n doubles
 *   R           m doubles
 *   J           m*n doubles
 *
 * Jacobian layout. J is COLUMN-MAJOR: J[i + j*m] = d R_i / d b_j, with
 * 0 <= i < m and 0 <= j < n. That is the port's own layout (see
 * benchmarks/nist/src/nist_jacobian.cpp, "J es m x n column-major:
 * J[j*m + i]") and it is also what the framework's calcj_ and fides.gn read,
 * so no transposition happens in this seam.
 *
 * Sentinels inherited from the port, NOT introduced here. When a point makes
 * the sum of squares non-finite, the port returns f = 1e300 and sets every
 * residual to 1e150, and nist_c_residuals_jacobian additionally returns a
 * Jacobian that is identically zero. A caller that must distinguish "not
 * evaluable" from a genuinely huge cost checks for f == 1e300; the wrappers
 * here do not reinterpret it, because NaN is reserved for "the call itself
 * failed".
 */
#ifndef NIST_CAPI_H
#define NIST_CAPI_H

#ifdef __cplusplus
extern "C" {
#endif

/* Number of problems (27). Ids run 1..27. Returns -1 if it somehow fails. */
int nist_c_num_problems(void);

/* Problem metadata. Any of n, m, name, fbst may be NULL to skip that field.
 * *name points to a string literal with static lifetime; do not free it.
 * Returns 0, or -1 for an id outside 1..27. */
int nist_c_info(int id, int *n, int *m, const char **name, double *fbst);

/* Copies the n lower and upper bounds. lb or ub may be NULL to skip one.
 * Returns 0, or -1 for a bad id. Nothing is written on failure. */
int nist_c_bounds(int id, double *lb, double *ub);

/* Copies one of the three reference points into b (n doubles):
 *   which = 0  NIST start 1 (b0)
 *   which = 1  NIST start 2 (b1)
 *   which = 2  the certified parameters (xbst)
 * Returns 0, or -1 for a bad id, a bad `which`, or b == NULL. */
int nist_c_start(int id, int which, double *b);

/* Sum of squared residuals at b. Returns NaN for a bad id or b == NULL.
 * (1e300 is the port's "not evaluable" sentinel, not a failure of the call.) */
double nist_c_ssr(int id, const double *b);

/* Same, and fills R with the m residuals R_i = yhat_i - y_i.
 * Returns NaN, and leaves R unspecified, on failure. */
double nist_c_ssr_residuals(int id, const double *b, double *R);

/* Fills R (m) and the column-major J (m*n) at b. Returns 0, or -1 on failure.
 *
 * It does NOT hand back the cost, which is why nist_c_ssr_residuals_jacobian
 * below exists. Kept because the port's own C test (benchmarks/nist/test/
 * test_capi.c) checks this signature, and because a caller that wants only the
 * derivatives should not have to read a value it will discard. */
int nist_c_residuals_jacobian(int id, const double *b, double *R, double *J);

/* THE SAME CALL, AND THE COST THAT BELONGS TO THE R IT JUST WROTE.
 *
 * Fills R (m) and the column-major J (m*n) at b and returns the sum of squares
 * of exactly those residuals -- 1e300 when the port's guard fired. Returns NaN,
 * and leaves R and J unspecified, when the CALL failed (bad id, NULL buffer,
 * an exception caught here).
 *
 * WHY IT IS NOT nist_c_residuals_jacobian FOLLOWED BY nist_c_ssr. A caller that
 * needs both the cost and the derivatives used to make those two calls, which
 * is two model evaluations and, more to the point, two DIFFERENT numbers: the
 * decision "this point is not evaluable" was taken on the cost from the second
 * call while the residuals handed to the solver came from the first. They agree
 * today because the port accumulates identically in both, but nothing enforced
 * it. Here the value returned is computed from the R the caller receives, in
 * this translation unit, which is the one compiled with -ffp-contract=off --
 * so the cost and the residuals cannot drift apart, and the model is evaluated
 * once instead of twice.
 */
double nist_c_ssr_residuals_jacobian(int id, const double *b, double *R, double *J);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* NIST_CAPI_H */
