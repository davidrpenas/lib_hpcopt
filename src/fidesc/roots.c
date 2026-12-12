/* fidesc root finders (P1b Task 4): the two scipy 1.18.1 root finders that
 * fides/subproblem.py calls, and the forced-failure test hooks of fides' tests.
 *
 * - fx_np_isclose: numpy 2.5.4 isclose on two float64 scalars
 *   (numpy/_core/numeric.py:2412-2449; facts N4).
 * - fx_newton: a C port of the scalar Newton branch of scipy.optimize.newton
 *   (scipy/optimize/_zeros_py.py, installed md5 c1670707b4db08590bedc015242d87d7:
 *   :300-304 the checks, :313-314 the start, :319-358 the loop, :403-405 the final
 *   RuntimeError; facts N1-N7, the N6 recipe; decision P1b-11). Call site: fides
 *   subproblem.py:212-220 (S:212-220).
 * - fx_brentq: the wrapper semantics of scipy.optimize.brentq (_zeros_py.py:104-119
 *   _wrap_nan_raise, :850-859 brentq; scipy/optimize/_zerosmodule.c:26-64 the callback,
 *   :72-135 call_solver; facts B1-B7, K15; decision P4, P1b-12) around the vendored,
 *   unmodified third_party/scipy/brentq.c. Call site: S:234-242.
 * - fx_test_hook_set/get/reset: the C twins of fides' tests monkeypatching
 *   fides.subproblem.newton and .brentq (tests/test_subproblem.py:198-215, :303-315;
 *   decision P1b-13, O15).
 *
 * Bit-exactness hazards handled in this file:
 * - N4 / O14: isclose is ((fabs(x - y) <= atol + rtol * fabs(y)) && isfinite(y)) || (x == y)
 *   with every operation rounded on its own: the build has -ffp-contract=off and no
 *   -march, so `atol + rtol * fabs(y)` is never an FMA; y is the OLD iterate p0 (newton
 *   calls isclose(p, p0)), never the new one.
 * - N1: p0 = x0 * 1.0 is np.asarray(x0)[()] * 1.0; fides' Python int 0 arrives as +0.0
 *   (C6b); a signalling-NaN x0 is not quieted (decision P8, unreachable).
 * - N3: fval == 0 is tested before fprime is called (-0.0 counts, NaN never); fder == 0
 *   (+-0.0) raises before the division; newton_step = fval / fder and p = p0 - newton_step
 *   are two separately rounded operations in this order.
 * - B5 / B6: brentq.c is compiled verbatim with the fidesc CFLAGS (-ffp-contract=off),
 *   so its three contractible expressions stay unfused (0 FMA); its sign test is
 *   signbit(), so the sign of a zero and of an infinity counts ((+inf, +inf) and
 *   (-5e-324, -inf) are SIGNERR); a NaN value never reaches it, because bq_call aborts
 *   first (B3).
 * - B3: _wrap_nan_raise counts the call BEFORE the NaN test; a NaN (any sign, payload)
 *   aborts with err._x = x and err._function_calls = the count.
 * - B2 / B4 order: xtol <= 0, rtol < 2^-50, maxiter < 0 (NaN tolerances pass), then f(a),
 *   f(b), each with its NaN test, then the zero tests at a and b, then the sign test.
 * - P1b-12 / C11 7.13.2.1: every object written between setjmp and longjmp (the callback
 *   counters, the scipy_zeros_info that brentq.c fills, the NaN x) lives in the
 *   _Thread_local context bq, never in an automatic object of fx_brentq; the automatic z
 *   is assigned only after brentq() returns. longjmp is called only from bq_call, which
 *   runs only inside the brentq() call of fx_brentq on the same thread, so only brentq.c
 *   frames are unwound (B7), never a user callback's. */
#include <limits.h>
#include <math.h>
#include <setjmp.h>
#include <string.h>

#include "fidesc_internal.h"
#include "zeros.h"   /* third_party/scipy, vendored verbatim (P1b-15) */

/* ---- forced-failure test hooks (P1b-13) ------------------------------------------- */

/* Process-wide plain state, the only globals of fidesc besides the BLAS table and the
 * brentq context; FIDES_OK (off) unless a test set it. P1c Task 4 makes them a table
 * (contract P1c-10, §2.4): each name with the modes it accepts, the first mode off. */
static int hook_newton = FIDES_OK;
static int hook_brentq = FIDES_OK;
static int hook_lstsq_gelsd = FIDES_OK;
static int hook_lstsq_gelsy = FIDES_OK;
static int hook_negligible_bounce = FIDES_OK;

static const struct {
    const char *name;
    int *slot;
    int modes[3];                    /* the first nmodes; modes[0] is off */
    int nmodes;
} hooks[] = {
    /* only the two classes S:227 and S:247 tell apart (P1b-13) */
    {"newton", &hook_newton, {FIDES_OK, FIDES_ERR_VALUE, FIDES_ERR_RUNTIME}, 3},
    {"brentq", &hook_brentq, {FIDES_OK, FIDES_ERR_VALUE, FIDES_ERR_RUNTIME}, 3},
    /* ts:534-545 failing_lstsq: scipy.linalg.lstsq raises LinAlgError per driver */
    {"lstsq_gelsd", &hook_lstsq_gelsd, {FIDES_OK, FIDES_ERR_LINALG, 0}, 2},
    {"lstsq_gelsy", &hook_lstsq_gelsy, {FIDES_OK, FIDES_ERR_LINALG, 0}, 2},
    /* tsb:91-93: is_negligible_bounce replaced by lambda _: False */
    {"negligible_bounce", &hook_negligible_bounce, {FIDES_OK, FX_HOOK_FORCE_FALSE, 0}, 2},
};

/* The row of hook `name`, -1 for a NULL or unknown name. */
static int hook_index(const char *name)
{
    size_t i;

    if (name == NULL)
        return -1;
    for (i = 0; i < sizeof hooks / sizeof hooks[0]; i++)
        if (strcmp(name, hooks[i].name) == 0)
            return (int) i;
    return -1;
}

int fx_test_hook_set(const char *name, int mode)
{
    int i = hook_index(name), j;

    if (i < 0)
        return FIDES_ERR_VALUE;
    for (j = 0; j < hooks[i].nmodes; j++)
        if (hooks[i].modes[j] == mode) {
            *hooks[i].slot = mode;
            return FIDES_OK;
        }
    return FIDES_ERR_VALUE;          /* a mode its row does not list: nothing changed */
}

int fx_test_hook_get(const char *name)
{
    int i = hook_index(name);

    return i < 0 ? -1 : *hooks[i].slot;
}

void fx_test_hook_reset(void)
{
    size_t i;

    for (i = 0; i < sizeof hooks / sizeof hooks[0]; i++)
        *hooks[i].slot = FIDES_OK;
    fx_clock_hook_reset();
    fx_loop_hooks_reset();
    fx_steps_hooks_reset();
}

/* ---- numpy.isclose (numeric.py:2443-2445; facts N4) ------------------------------ */

int fx_np_isclose(double x, double y, double rtol, double atol)
{
    /* less_equal(abs(x - y), atol + rtol * abs(y)) & isfinite(y) | (x == y):
     * & binds tighter than |; rtol * abs(y) is rounded, then atol + it is rounded (no
     * FMA, -ffp-contract=off). The invalid-tolerance warning of numeric.py:2430-2437
     * never changes the result under the default errstate (O21). */
    double diff = fabs(x - y);
    double thr = atol + rtol * fabs(y);

    return ((diff <= thr) && isfinite(y)) || (x == y);
}

/* ---- scipy.optimize.newton, scalar Newton branch (facts N3, N6) ------------------ */

/* nc is the 64-bit call count of fx_newton; *ncalls is an int and saturates at INT_MAX
 * (a loop that never converges makes 2 * maxiter calls, more than INT_MAX from maxiter =
 * 2^30 on; C-only: scipy counts in Python integers). */
static void newton_out(int *iters, int *ncalls, int *path, int it, long long nc, int code)
{
    if (iters != NULL)
        *iters = it;
    if (ncalls != NULL)
        *ncalls = nc > INT_MAX ? INT_MAX : (int) nc;
    if (path != NULL)
        *path = code;
}

int fx_newton(fx_root_fn func, fx_root_fn fprime, void *data, double x0, double tol,
              double rtol, int maxiter, double *root, int *iters, int *ncalls, int *path)
{
    double p0, p, fval, fder, newton_step;
    long long calls = 0;                                /* up to 2 * maxiter: not an int */
    int itr;

    if (func == NULL || fprime == NULL)
        return FIDES_ERR_VALUE;                         /* C-only (P1b-5): nothing written */
    if (hook_newton != FIDES_OK) {                      /* P1b-13: fail(*args) raises first */
        newton_out(iters, ncalls, path, 0, 0, FX_NEWTON_HOOK);
        return hook_newton;
    }
    if (tol <= 0.0) {                                   /* :300 "if tol <= 0": NaN passes */
        newton_out(iters, ncalls, path, 0, 0, FX_NEWTON_BAD_TOL);
        return FIDES_ERR_VALUE;                         /* ValueError("tol too small ...") */
    }
    if (maxiter < 1) {                                  /* :303 "if maxiter < 1" */
        newton_out(iters, ncalls, path, 0, 0, FX_NEWTON_BAD_MAXITER);
        return FIDES_ERR_VALUE;                         /* ValueError("maxiter must be ...") */
    }
    p0 = x0 * 1.0;                                      /* :313-314 np.asarray(x0)[()] * 1.0 */
    p = p0;
    for (itr = 0; itr < maxiter; itr++) {               /* :319 for itr in range(maxiter) */
        fval = func(p0, data);                          /* :321 fval = func(p0, *args) */
        calls++;
        if (fval == 0.0) {                              /* :324 if fval == 0: return p0 */
            if (root != NULL)
                *root = p0;
            newton_out(iters, ncalls, path, itr, calls, FX_NEWTON_FVAL0);
            return FIDES_OK;
        }
        fder = fprime(p0, data);                        /* :327 fder = fprime(p0, *args) */
        calls++;
        if (fder == 0.0) {                              /* :329 RuntimeError "Derivative ..." */
            if (root != NULL)
                *root = p0;                             /* the value the message prints */
            newton_out(iters, ncalls, path, itr + 1, calls, FX_NEWTON_ZERO_DERIV);
            return FIDES_ERR_RUNTIME;
        }
        newton_step = fval / fder;                      /* :340 newton_step = fval / fder */
        p = p0 - newton_step;                           /* :354 p = p0 - newton_step */
        if (fx_np_isclose(p, p0, rtol, tol)) {          /* :355 np.isclose(p, p0, rtol, atol=tol) */
            if (root != NULL)
                *root = p;
            newton_out(iters, ncalls, path, itr + 1, calls, FX_NEWTON_CLOSE);
            return FIDES_OK;
        }
        p0 = p;
    }
    if (root != NULL)
        *root = p;                                      /* :403-405 "..., value is {p}." */
    newton_out(iters, ncalls, path, maxiter, calls, FX_NEWTON_MAXITER);
    return FIDES_ERR_RUNTIME;
}

/* ---- scipy.optimize.brentq around the vendored brentq.c (facts B2-B7, K15) -------- */

/* The one context of P1b-12. Thread storage duration (C11 6.2.4p4): not an automatic
 * object of fx_brentq, so nothing in it is indeterminate after the longjmp
 * (C11 7.13.2.1p3), and two threads never share it. */
typedef struct fx_bq_ctx {
    fx_root_fn f;            /* the user callback and its data */
    void *data;
    int calls;               /* f_raise._function_calls (_zeros_py.py:108) */
    int active;              /* set while brentq() runs: a nested call is refused */
    double nan_x;            /* err._x of the NaN abort (_zeros_py.py:113) */
    scipy_zeros_info st;     /* filled by brentq.c (funcalls, iterations, error_num) */
    jmp_buf env;             /* the NaN abort target */
} fx_bq_ctx;

static _Thread_local fx_bq_ctx bq;

/* _wrap_nan_raise (_zeros_py.py:106-116) composed with the module callback
 * (_zerosmodule.c:26-64): call f, count, then test for NaN; a NaN leaves brentq.c by
 * longjmp, as scipy's ValueError leaves it through the module's own longjmp. */
static double bq_call(double x, void *unused)
{
    double v;

    (void) unused;
    v = bq.f(x, bq.data);                    /* fx = f(x, *args) */
    bq.calls++;                              /* f_raise._function_calls += 1 */
    if (isnan(v)) {                          /* np.isnan(fx): any sign or payload */
        bq.nan_x = x;                        /* err._x = x */
        longjmp(bq.env, 1);
    }
    return v;                                /* the very value f returned */
}

static void brentq_out(int *iters, int *ncalls, int *path, int it, int nc, int code)
{
    if (iters != NULL)
        *iters = it;
    if (ncalls != NULL)
        *ncalls = nc;
    if (path != NULL)
        *path = code;
}

int fx_brentq(fx_root_fn f, void *data, double a, double b, double xtol, double rtol,
              int maxiter, double *root, int *iters, int *ncalls, int *path)
{
    double z;

    if (f == NULL)
        return FIDES_ERR_VALUE;                          /* C-only (P1b-5): nothing written */
    if (bq.active)
        return FIDES_ERR_UNSUPPORTED;                    /* nested from its own callback (P1b-6) */
    if (hook_brentq != FIDES_OK) {                       /* P1b-13: fail(*args) raises first */
        brentq_out(iters, ncalls, path, -1, 0, FX_BRENTQ_HOOK);
        return hook_brentq;
    }
    if (xtol <= 0.0) {                                   /* :853: NaN passes, -0.0 raises */
        brentq_out(iters, ncalls, path, -1, 0, FX_BRENTQ_BAD_XTOL);
        return FIDES_ERR_VALUE;
    }
    if (rtol < 0x1p-50) {                                /* :855, _rtol = 4 * eps: NaN passes */
        brentq_out(iters, ncalls, path, -1, 0, FX_BRENTQ_BAD_RTOL);
        return FIDES_ERR_VALUE;
    }
    if (maxiter < 0) {                                   /* _zerosmodule.c:89, before any f call */
        brentq_out(iters, ncalls, path, -1, 0, FX_BRENTQ_BAD_MAXITER);
        return FIDES_ERR_VALUE;
    }
    bq.f = f;
    bq.data = data;
    bq.calls = 0;
    bq.nan_x = 0.0;
    bq.st.funcalls = 0;
    bq.st.iterations = -1;                               /* set at brentq.c:63 only */
    bq.st.error_num = 0;                                 /* _zerosmodule.c: only error_num is set */
    bq.active = 1;
    if (setjmp(bq.env) == 0) {                           /* the 7.13.1.1p4 form */
        z = brentq(bq_call, a, b, xtol, rtol, maxiter, NULL, &bq.st);
    } else {                                             /* the NaN abort (B3) */
        bq.active = 0;
        if (root != NULL)
            *root = bq.nan_x;
        brentq_out(iters, ncalls, path, bq.st.iterations, bq.calls, FX_BRENTQ_NAN);
        return FIDES_ERR_VALUE;                          /* ValueError "... is NaN; ..." */
    }
    bq.active = 0;
    if (bq.st.error_num == SIGNERR) {                    /* brentq.c:59-62 */
        brentq_out(iters, ncalls, path, bq.st.iterations, bq.calls, FX_BRENTQ_SIGNERR);
        return FIDES_ERR_VALUE;                          /* ValueError "f(a) and f(b) must ..." */
    }
    if (root != NULL)
        *root = z;
    if (bq.st.error_num == CONVERR) {                    /* brentq.c:128-129 */
        brentq_out(iters, ncalls, path, bq.st.iterations, bq.calls, FX_BRENTQ_CONVERR);
        return FIDES_ERR_RUNTIME;                        /* RuntimeError "Failed to converge ..." */
    }
    /* CONVERGED: brentq.c:51-58 return before :63, so iterations is still -1 there */
    brentq_out(iters, ncalls, path, bq.st.iterations, bq.calls,
               bq.st.iterations < 0 ? FX_BRENTQ_ENDPOINT : FX_BRENTQ_CONVERGED);
    return FIDES_OK;
}
