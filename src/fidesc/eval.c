/* fidesc evaluation (P1a Task 6): FunEvaluator, Funout, is_finite, non_finite_message,
 * check_finite and track_minimum of fides 0.8.2 (d6bb20b) minimize.py, plus the
 * scheme-versus-mode checks of Optimizer.__init__.
 *
 * Callback contract (trace-v1 §6, design spec §6.2):
 * - a callback returns 0 on success; any other value aborts the run with
 *   FIDES_ERR_CALLBACK (the Python harness raises TracerError there);
 * - a point that cannot be evaluated comes back as NaN outputs with return value 0;
 * - the libfidesprob adapter maps the library's codes onto that: rc < 0 -> non-zero
 *   (abort), rc == 1 -> 0 with the all-NaN outputs the library wrote, rc == 0 -> 0;
 * - outputs are never normalised: NaN signs and payloads, signed zeros and infinities
 *   reach fides' arithmetic exactly as the callback wrote them.
 *
 * Funout.checkdims (minimize.py:111-163, called at x0 only, :462) has no C counterpart:
 * each of its checks is about a Python type or shape (a scalar fval, a 1-D grad with
 * len(x) entries, a square n x n hess) that the C buffers fix by construction.
 * _as_float_array (:180-188) and np.asarray(..., dtype=float) (:69-70) are identities on
 * the float64 C-ordered buffers the callbacks fill.
 *
 * Hazards handled here (Appendix T §8.1, Appendix C, p0-facts):
 * - RES assembly (:72-74) goes through the numpy dot emulator of src/blas.c: fval is
 *   0.5 * (0.0 + ddot) (H13; a plain product for m == 1, H11), grad is dgemv(RowMajor,
 *   Trans) into a zeroed output, hess is dsyrk(Upper, Trans) + upper-to-lower mirror
 *   (p0-facts item 4; dgemm for m == 1). 0.5 * is one rounding with 0.5 first, as the
 *   Python float times np.float64 of :72.
 * - The arity ValueError (Appendix C item 19) fires after the callback ran and was
 *   counted, at every evaluation (decision 5).
 * - track_minimum needs the full is_finite, the Hessian included when the Funout has
 *   one, and a strict < (Appendix C gap 14): an equal value, -0.0 against +0.0, or a
 *   NaN fval never replaces the minimum.
 * - Python aliases funout.x, funout.grad into x_min, grad_min (:603-605); C copies
 *   (decision 12). The bits are the same. */
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "fidesc_internal.h"

/* minimize.py:276-294. */
int fx_check_resfun(int resfun, const fides_hessian_update *hu)
{
    if (hu == NULL || hu->kind == FIDES_HU_NONE)
        return FIDES_OK;                                   /* :276 hessian_update is None */
    if ((resfun != 0) != (fx_hess_requires_resfun(hu) != 0))
        return FIDES_ERR_VALUE;                            /* :279-294, both messages */
    return FIDES_OK;
}

/* minimize.py:264-270. */
int fx_fun_nargout(int resfun, const fides_hessian_update *hu)
{
    if (resfun)
        return 2;                                          /* :264-266 */
    if (hu == NULL || hu->kind == FIDES_HU_NONE || fx_hess_requires_hess(hu))
        return 3;                                          /* :267-268 */
    return 2;                                              /* :269-270 */
}

/* Funout buffers (minimize.py:88-109); fval = NaN until an evaluation writes it. */
int fx_funout_alloc(fx_funout *fo, int kind, int n, int m)
{
    size_t nn;

    memset(fo, 0, sizeof *fo);
    if (n < 1 || (kind != FIDES_FUN_FG && kind != FIDES_FUN_FGH && kind != FIDES_FUN_RES) ||
        (kind == FIDES_FUN_RES && m < 1))
        return FIDES_ERR_VALUE;
    nn = (size_t) n * (size_t) n;
    fo->n = n;
    fo->m = kind == FIDES_FUN_RES ? m : 0;
    fo->fval = NAN;
    fo->x = calloc((size_t) n, sizeof(double));
    fo->grad = calloc((size_t) n, sizeof(double));
    if (fo->x == NULL || fo->grad == NULL)
        goto nomem;
    if (kind != FIDES_FUN_FG) {
        fo->hess = calloc(nn, sizeof(double));
        if (fo->hess == NULL)
            goto nomem;
    }
    if (kind == FIDES_FUN_RES) {
        fo->res = calloc((size_t) m, sizeof(double));
        fo->sres = calloc((size_t) m * (size_t) n, sizeof(double));
        if (fo->res == NULL || fo->sres == NULL)
            goto nomem;
    }
    return FIDES_OK;
nomem:
    fx_funout_free(fo);
    return FIDES_ERR_NOMEM;
}

void fx_funout_free(fx_funout *fo)
{
    free(fo->x);
    free(fo->grad);
    free(fo->hess);
    free(fo->res);
    free(fo->sres);
    memset(fo, 0, sizeof *fo);
}

/* FunEvaluator.__init__ (minimize.py:41-50) with the nargout of :264-274. */
int fx_evaluator_init(fx_evaluator *ev, const fides_fun *fun, const fides_hessian_update *hu,
                      int n, int m)
{
    memset(ev, 0, sizeof *ev);
    if (fun == NULL || n < 1)
        return FIDES_ERR_VALUE;
    switch (fun->kind) {
    case FIDES_FUN_FG:
    case FIDES_FUN_FGH:
        if (fun->fgh == NULL)
            return FIDES_ERR_VALUE;
        break;
    case FIDES_FUN_RES:
        if (fun->res == NULL || m < 1)
            return FIDES_ERR_VALUE;
        break;
    default:
        return FIDES_ERR_VALUE;
    }
    ev->xeval = malloc((size_t) n * sizeof(double));
    if (ev->xeval == NULL)
        return FIDES_ERR_NOMEM;
    ev->fun = *fun;
    ev->resfun = fun->kind == FIDES_FUN_RES;
    ev->nargout = fx_fun_nargout(ev->resfun, hu);
    ev->n = n;
    ev->m = ev->resfun ? m : 0;
    ev->nfev = 0;
    return FIDES_OK;
}

void fx_evaluator_free(fx_evaluator *ev)
{
    free(ev->xeval);
    memset(ev, 0, sizeof *ev);
}

/* FunEvaluator.__call__ (minimize.py:52-85) and Funout.__init__ (:88-109). */
int fx_evaluate(fx_evaluator *ev, const double *x, fx_funout *out)
{
    int n = ev->n, m = ev->m, kind = ev->fun.kind, rc;

    /* C-only precondition: out was allocated by fx_funout_alloc for this evaluator, so
     * hess, res and sres are present exactly when its kind has them (minimize.py:85
     * gives a FG/FGH Funout res = sres = None) and m matches (0 unless RES). */
    if (out->n != n || out->m != m || out->x == NULL || out->grad == NULL ||
        (out->hess != NULL) != (kind != FIDES_FUN_FG) ||
        (out->res != NULL) != (ev->resfun != 0) ||
        (out->sres != NULL) != (ev->resfun != 0))
        return FIDES_ERR_VALUE;

    /* :53 ret = self.fun(x): the callback gets a scratch copy; Funout.x = x (:77, :85).
     * xeval first, so x may alias out->x. */
    memcpy(ev->xeval, x, (size_t) n * sizeof(double));
    memcpy(out->x, ev->xeval, (size_t) n * sizeof(double));
    ev->nfev += 1;               /* every invocation counts, failed ones included */

    if (ev->resfun) {
        /* :67-78; nargout is 2 and a (res, sres) callback cannot return another arity */
        rc = ev->fun.res(ev->xeval, out->res, out->sres, ev->fun.ctx);
        if (rc != 0)
            return FIDES_ERR_CALLBACK;
        out->fval = 0.5 * fx_np_dot(m, out->res, 1, out->res, 1);   /* :72 0.5 * res.T.dot(res) */
        fx_np_vecmat(m, n, out->res, out->sres, out->grad);         /* :73 res.T.dot(sres) */
        fx_np_gram(m, n, out->sres, out->hess);                     /* :74 sres.T.dot(sres) */
        return FIDES_OK;
    }

    /* :79-85 FG returns (fval, grad), FGH (fval, grad, hess); outputs pass through. */
    rc = ev->fun.fgh(ev->xeval, &out->fval, out->grad,
                     kind == FIDES_FUN_FGH ? out->hess : NULL, ev->fun.ctx);
    if (rc != 0)
        return FIDES_ERR_CALLBACK;
    if ((kind == FIDES_FUN_FGH ? 3 : 2) != ev->nargout)
        return FIDES_ERR_VALUE;  /* :55-65, raised after the call */
    return FIDES_OK;
}

/* Funout.is_finite (minimize.py:165-174). */
int fx_funout_is_finite(const fx_funout *fo)
{
    size_t i, nn = (size_t) fo->n * (size_t) fo->n;

    if (!isfinite(fo->fval))                               /* :171 */
        return 0;
    for (i = 0; i < (size_t) fo->n; i++)                   /* :172 */
        if (!isfinite(fo->grad[i]))
            return 0;
    if (fo->hess != NULL)                                  /* :173 hess is None or ... */
        for (i = 0; i < nn; i++)
            if (!isfinite(fo->hess[i]))
                return 0;
    return 1;
}

/* non_finite_message (minimize.py:1203-1246): which quantity it reports. */
int fx_non_finite_message(int n, double fval, const double *grad, const double *hess)
{
    size_t i, nn = (size_t) n * (size_t) n;

    if (!isfinite(fval))                                   /* :1227-1228 */
        return FX_NONFINITE_FVAL;
    for (i = 0; i < (size_t) n; i++)                       /* :1230-1236 */
        if (!isfinite(grad[i]))
            return FX_NONFINITE_GRAD;
    if (hess != NULL)                                      /* :1238-1244 */
        for (i = 0; i < nn; i++)
            if (!isfinite(hess[i]))
                return FX_NONFINITE_HESS;
    return FX_NONFINITE_NONE;                              /* :1246 */
}

/* check_finite (minimize.py:1187-1201). */
int fx_check_finite(int n, double fval, const double *grad, const double *hess,
                    int *exitflag)
{
    if (fx_non_finite_message(n, fval, grad, hess) != FX_NONFINITE_NONE) {
        *exitflag = FIDES_EXIT_NOT_FINITE;                 /* :1200 */
        return FIDES_ERR_RUNTIME;                          /* :1201 */
    }
    return FIDES_OK;
}

int fx_minimum_alloc(fx_minimum *mn, int n)
{
    memset(mn, 0, sizeof *mn);
    if (n < 1)
        return FIDES_ERR_VALUE;
    mn->x_min = calloc((size_t) n, sizeof(double));
    mn->grad_min = calloc((size_t) n, sizeof(double));
    if (mn->x_min == NULL || mn->grad_min == NULL) {
        fx_minimum_free(mn);
        return FIDES_ERR_NOMEM;
    }
    mn->n = n;
    mn->fval_min = INFINITY;   /* minimize.py:347, :351 fval_min = fval = np.inf */
    return FIDES_OK;
}

void fx_minimum_free(fx_minimum *mn)
{
    free(mn->x_min);
    free(mn->grad_min);
    memset(mn, 0, sizeof *mn);
}

/* Optimizer._reset (minimize.py:384); x_min and grad_min keep their values. */
void fx_minimum_reset(fx_minimum *mn)
{
    mn->fval_min = INFINITY;
}

/* track_minimum (minimize.py:590-605). */
void fx_track_minimum(fx_minimum *mn, const fx_funout *fo)
{
    if (fx_funout_is_finite(fo) && fo->fval < mn->fval_min) {             /* :602 */
        memcpy(mn->x_min, fo->x, (size_t) mn->n * sizeof(double));        /* :603 */
        mn->fval_min = fo->fval;                                           /* :604 */
        memcpy(mn->grad_min, fo->grad, (size_t) mn->n * sizeof(double));  /* :605 */
    }
}
