/* fidesc optimizer (P1a Task 8): Optimizer.__init__ (fides 0.8.2 minimize.py:218-367) as
 * fides_create, _reset (:376-394), the setup of minimize (:447-495) and the trace records
 * of harness/tracer.py:102-115 at the hook points the Python tracer uses. The loop
 * (:497-563) is fx_minimize_loop (src/loop.c), which fides_minimize runs after :495.
 *
 * Bit-exactness hazards handled here (Appendix T §1, §3, §8.1; Appendix C; p0-facts):
 * - The setup order is fides' order, because every step can end the run and the trace
 *   shows how far it got: project (EXCEEDED_BOUNDARY, :459), evaluate (arity
 *   ValueError, :461), fval/grad (:464), Hessian (ValueError, :465-487), track_minimum
 *   and its record (:489), the init records (:491), check_finite (NOT_FINITE, :493).
 *   self.fval and self.grad are set before the Hessian can raise, so a ValueError
 *   there leaves them set, as in fides.
 * - check_finite at x0 checks the Funout (fval, grad and funout.hess, which is None in
 *   FG mode), not self.hess (:493, check_finite(funout)); track_minimum uses
 *   Funout.is_finite, the Hessian included (Appendix C gap 14), with a strict <.
 * - _reset does not reset tr_ratio, exitflag, x_min, grad_min or sgnorm0 (Appendix T
 *   §1); a second minimize on the same optimizer starts from them, as fides does.
 * - A failed projection leaves self.x as np.array(x0) (:451, :459 raised before the
 *   assignment): fx_project_into_bounds leaves its output untouched on error.
 * - self.x, self.grad, self.hess, x_min and grad_min are copies (decision 12); fides
 *   aliases the Funout arrays, with the same bits.
 * - fides_create refuses before the checks of fides only what no fides call can express
 *   (decision 4): n < 0, NULL arguments (lb and ub only when n > 0), a bad fun kind, a
 *   scheme configuration no fides object has. n == 0 (fides builds lb = ub = []) goes on
 *   through the checks of fides and ends at step 7 as FIDES_ERR_UNSUPPORTED (P1d-2), so a
 *   TypeError or ValueError of fides keeps its class.
 * - Python's initial values: tr_ratio = 1 (an int, read as 1.0), fval = np.inf,
 *   fval_min = inf, sgnorm0 = np.nan (7ff8000000000000), delta = delta_iter =
 *   options[delta_init] (:341-363). x, grad and hess start zeroed where Python has
 *   np.empty; nothing reads them before the setup writes them, and the trace writes
 *   them only after log_step_initial (trace-v1 §4.4).
 * - P1d (Tasks 7, 8a): starttime is np.nan at create (:360) and the clock at _reset (:377);
 *   the path words paths (FX_LP_P_*) and hu_paths (FX_HU_P_*) are cleared by _reset; the
 *   scratch of the loop (v, dv, d, trial, x_new, s, y, gamma, yb, shess, wk) is allocated
 *   here once and never in the loop (P1d-12).
 * - Trace records go through the writer of fx_optimizer_set_trace, and the setup makes
 *   no call it refuses: Python writes a matrix above 20 x 20 as an mh record
 *   (tracefmt.py:18, :65-71), which fx_trace_md refuses (FIDES_ERR_UNSUPPORTED, not
 *   sticky) until P4, so an optimizer with n > 20 and a trace refuses the setup before
 *   anything runs; a silently missing `0 init hess` record would shorten the trace with
 *   status ok. A write error is sticky in the writer (fx_trace_status), never a fides
 *   status: the Python tracer raises TracerError, a harness failure, there
 *   (tracer.py:88-93), and fx_l2_run returns it. */
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "fidesc_internal.h"

/* tracefmt.py:18 MAXDENSE: a matrix with more rows or columns is an mh record, which
 * fx_trace_md (Task 7) refuses until P4. */
#define TRACE_MAXDENSE 20

/* tracer.py:102-115: records at self.iteration (0 during the setup). The writer accepts
 * every call made here (fx_minimize_setup refuses n > TRACE_MAXDENSE with a trace), so
 * its only failure is a sticky write error, read back with fx_trace_status. */
static void rec_d(fides_optimizer *opt, const char *scope, const char *key, double v)
{
    if (opt->trace != NULL)
        (void) fx_trace_d(opt->trace, (int) opt->iteration, scope, key, v);
}

static void rec_vd(fides_optimizer *opt, const char *scope, const char *key, const double *a)
{
    if (opt->trace != NULL)
        (void) fx_trace_vd(opt->trace, (int) opt->iteration, scope, key, opt->n, a, 1);
}

static void rec_md(fides_optimizer *opt, const char *scope, const char *key, const double *a)
{
    if (opt->trace != NULL)
        (void) fx_trace_md(opt->trace, (int) opt->iteration, scope, key, opt->n, opt->n, a,
                           FX_ROW);
}

void fides_destroy(fides_optimizer *opt)
{
    if (opt == NULL)
        return;
    free(opt->lb);
    free(opt->ub);
    free(opt->mlb);
    free(opt->mub);
    fx_evaluator_free(&opt->ev);
    fx_hess_state_free(&opt->hs);
    fx_funout_free(&opt->fo[0]);
    fx_funout_free(&opt->fo[1]);
    free(opt->x);
    free(opt->grad);
    free(opt->hess);
    free(opt->v);
    free(opt->dv);
    free(opt->d);
    free(opt->trial);
    free(opt->x_new);
    free(opt->s);
    free(opt->y);
    free(opt->gamma);
    free(opt->yb);
    free(opt->shess);
    free(opt->wk);
    fx_minimum_free(&opt->min);
    free(opt);
}

/* Optimizer.__init__ (minimize.py:218-367), checks in the order of decision 4. The
 * C-only checks (steps 1-2) refuse only what no fides call can express, with
 * FIDES_ERR_VALUE; a P1d limit (FIDES_ERR_UNSUPPORTED) is returned at step 7, after the
 * checks of fides (steps 3-6), so it never masks the class of an error fides raises. */
int fides_create(fides_optimizer **out, int n, int m, const double *lb, const double *ub,
                 const fides_fun *fun, const fides_hessian_update *hu,
                 const fides_options *options)
{
    fides_optimizer *opt;
    fides_options o;
    int st, resfun, has_scheme;
    size_t nb;

    if (out == NULL)
        return FIDES_ERR_VALUE;
    *out = NULL;
    /* 1. C-only argument checks (decision 4.1). n == 0 is not one: fides builds an
     * Optimizer with lb = ub = [] (:296-314 pass on empty arrays), so n == 0 goes on to
     * the checks of fides and ends at step 7 (n < 1). lb and ub may be NULL when n == 0,
     * as the data pointer of an empty array can be (std::vector<double>().data()):
     * fx_bounds_check reads no element and step 7 returns before the copies of :296-297.
     * NULL bounds are refused only for n > 0, which no fides call can express. */
    if (fun == NULL || n < 0 || (n > 0 && (lb == NULL || ub == NULL)))
        return FIDES_ERR_VALUE;
    switch (fun->kind) {
    case FIDES_FUN_FG:
    case FIDES_FUN_FGH:
        if (fun->fgh == NULL)
            return FIDES_ERR_VALUE;
        break;
    case FIDES_FUN_RES:
        if (fun->res == NULL)
            return FIDES_ERR_VALUE;
        break;
    default:
        return FIDES_ERR_VALUE;
    }
    /* 2. C-only check of the scheme configuration (decision 4.2): FIDES_ERR_VALUE (a
     * configuration no fides object has) returns here. Every scheme kind 1..12 is a valid
     * inner (fides stores any happ unchecked, hessian_approximation.py:308-318, :417-437;
     * P1d-3), so fx_hess_config_validate returns no other error. */
    if (hu != NULL) {
        st = fx_hess_config_validate(hu);
        if (st != FIDES_OK)
            return st;
    }
    resfun = fun->kind == FIDES_FUN_RES;
    has_scheme = hu != NULL && hu->kind != FIDES_HU_NONE;
    /* 3. :264-274 FunEvaluator (no raise); :276-294 requires_resfun != resfun */
    st = fx_check_resfun(resfun, hu);
    if (st != FIDES_OK)
        return st;
    /* 4. :296-314 lb/ub: ndim and shape are fixed by n; NaN, lb > ub */
    st = fx_bounds_check(n, lb, ub);
    if (st != FIDES_OK)
        return st;
    /* :316-323 x_names: not part of the C API. 5. :325-330 validate_options */
    if (options == NULL)
        fides_options_default(&o);
    else
        o = *options;
    st = fx_options_validate(&o);
    if (st != FIDES_OK)
        return st;
    /* 6. :332-339 scg with refine */
    st = fx_options_check_init(&o);
    if (st != FIDES_OK)
        return st;
    /* 7. P1d limits (decisions P1d-D1, P1d-D3), after the checks of fides: n < 1 (n == 0
     * included), m < 1 in RES mode, a history_file. fides tests
     * history_file only for truthiness (:448 check_history_file returns at :580-581 on
     * `if not history_file`; :562 and :565 likewise), so "" is None: stored as NULL, as
     * fx_options_set_string stores it. Only a non-empty path is refused: history_file is
     * not supported (P1e-D1). */
    if (o.history_file != NULL && o.history_file[0] == '\0')
        o.history_file = NULL;
    if (n < 1 || (resfun && m < 1) || o.history_file != NULL)
        return FIDES_ERR_UNSUPPORTED;
    /* 8. */
    st = fx_blas_init();
    if (st != FIDES_OK)
        return st;
    /* 9. resources and the state of :341-367 */
    opt = calloc(1, sizeof *opt);
    if (opt == NULL)
        return FIDES_ERR_NOMEM;
    opt->n = n;
    opt->m = resfun ? m : 0;
    opt->fun = *fun;
    opt->options = o;
    if (has_scheme)
        opt->hu = *hu;
    else
        fides_hessian_update_init(&opt->hu, FIDES_HU_NONE);
    opt->has_scheme = has_scheme;
    nb = (size_t) n * sizeof(double);
    opt->lb = malloc(nb);
    opt->ub = malloc(nb);
    opt->mlb = malloc(nb);
    opt->mub = malloc(nb);
    opt->x = calloc((size_t) n, sizeof(double));
    opt->grad = calloc((size_t) n, sizeof(double));
    opt->hess = calloc((size_t) n * (size_t) n, sizeof(double));
    {                                                /* P1d-12: the loop's scratch, once */
        size_t nn = (size_t) n * (size_t) n, nw = fx_hess_work_len(n, opt->m);
        size_t nconv = 2 * nn + 4 * (size_t) n;      /* fx_check_convergence's work */

        opt->v = calloc((size_t) n, sizeof(double));
        opt->dv = calloc((size_t) n, sizeof(double));
        opt->d = calloc((size_t) n, sizeof(double));
        opt->trial = calloc((size_t) n, sizeof(double));
        opt->x_new = calloc((size_t) n, sizeof(double));
        opt->s = calloc((size_t) n, sizeof(double));
        opt->y = calloc((size_t) n, sizeof(double));
        opt->gamma = calloc((size_t) n, sizeof(double));
        opt->yb = calloc((size_t) n, sizeof(double));
        opt->shess = calloc(nn, sizeof(double));
        opt->wk = calloc(nw > nconv ? nw : nconv, sizeof(double));
    }
    if (opt->lb == NULL || opt->ub == NULL || opt->mlb == NULL || opt->mub == NULL ||
        opt->x == NULL || opt->grad == NULL || opt->hess == NULL || opt->v == NULL ||
        opt->dv == NULL || opt->d == NULL || opt->trial == NULL || opt->x_new == NULL ||
        opt->s == NULL || opt->y == NULL || opt->gamma == NULL || opt->yb == NULL ||
        opt->shess == NULL || opt->wk == NULL) {
        st = FIDES_ERR_NOMEM;
        goto fail;
    }
    memcpy(opt->lb, lb, nb);                         /* :296 np.array(lb, dtype=float) */
    memcpy(opt->ub, ub, nb);                         /* :297 */
    fx_degeneracy_margins(n, opt->lb, opt->ub, opt->mlb, opt->mub);  /* computed once */
    st = fx_evaluator_init(&opt->ev, fun, has_scheme ? &opt->hu : NULL, n, opt->m);  /* :272 */
    if (st != FIDES_OK)
        goto fail;
    if (has_scheme) {                                /* :356 self.hessian_update */
        st = fx_hess_state_alloc(&opt->hs, &opt->hu, n);
        if (st != FIDES_OK)
            goto fail;
    }
    st = fx_funout_alloc(&opt->fo[0], fun->kind, n, opt->m);
    if (st == FIDES_OK)
        st = fx_funout_alloc(&opt->fo[1], fun->kind, n, opt->m);
    if (st == FIDES_OK)
        st = fx_minimum_alloc(&opt->min, n);         /* :350-352 fval_min = inf */
    if (st != FIDES_OK)
        goto fail;
    opt->cur = 0;
    opt->delta = o.delta_init;                       /* :341 */
    opt->delta_iter = opt->delta;                    /* :342 */
    opt->tr_ratio = 1.0;                             /* :344 */
    opt->fval = INFINITY;                            /* :347 np.inf */
    opt->sgnorm0 = NAN;                              /* :354 np.nan */
    opt->iterations_since_tr_update = 0;             /* :357 */
    opt->n_intermediate_tr_radius = 0;               /* :358 */
    opt->starttime = NAN;                            /* :360 self.starttime = np.nan */
    opt->iteration = 0;                              /* :361 */
    opt->converged = 0;                              /* :362 */
    opt->exitflag = FIDES_EXIT_DID_NOT_RUN;          /* :363 */
    opt->initialized = 0;
    opt->trace = NULL;
    *out = opt;
    return FIDES_OK;
fail:
    fides_destroy(opt);
    return st;
}

void fx_optimizer_set_trace(fides_optimizer *opt, fx_trace *tw)
{
    opt->trace = tw;
}

/* _reset (minimize.py:376-394); the logger, start_id and history are not translated. */
void fx_reset(fides_optimizer *opt)
{
    opt->starttime = fx_clock_now();                 /* :377 self.starttime = time.time() */
    opt->paths = 0;                                  /* P1d-10: the loop path word of this run */
    opt->hu_paths = 0;                               /* P1d-10: the FX_HU_P_* bits of this run */
    opt->stopped = 0;                                /* P1d Task 10: set by a monitor stop (H-10) */
    opt->iteration = 0;                              /* :378 */
    opt->iterations_since_tr_update = 0;             /* :379 */
    opt->n_intermediate_tr_radius = 0;               /* :380 */
    opt->converged = 0;                              /* :381 */
    opt->delta = opt->options.delta_init;            /* :382 */
    opt->delta_iter = opt->delta;                    /* :383 */
    fx_minimum_reset(&opt->min);                     /* :384 fval_min = np.inf */
    opt->initialized = 0;
}

/* The setup of minimize (minimize.py:447-495). */
int fx_minimize_setup(fides_optimizer *opt, const double *x0, const double *hess0,
                      int hess0_from_fun)
{
    fx_funout *fo;
    int n, st;

    if (opt == NULL || x0 == NULL || (hess0_from_fun && hess0 != NULL))
        return FIDES_ERR_VALUE;                      /* C-only, before anything runs */
    if (opt->trace != NULL && opt->n > TRACE_MAXDENSE)
        return FIDES_ERR_UNSUPPORTED;                /* no mh records until P4 */
    if (opt->trace != NULL && opt->options.maxiter > (double) INT_MAX)
        return FIDES_ERR_UNSUPPORTED;                /* (int) iteration, P1d-D6 item 2 */
    n = opt->n;
    fx_reset(opt);                                   /* :447 */
    /* :448 check_history_file returns at :580 (`if not history_file`): history_file is
     * NULL, as fides_create stores "" as NULL and refuses a non-empty path (P1e-D1) */
    if (x0 != opt->x)                                /* x0 == opt->x: a restart from the res.x
                                                      * of the previous call; self.x already
                                                      * holds it, and memcpy must not get
                                                      * dst == src (C11 7.24.2.1) */
        memcpy(opt->x, x0, (size_t) n * sizeof(double)); /* :451 np.array(x0, dtype=float) */
    /* :452-458 ndim and length: fixed by n */
    st = fx_project_into_bounds(n, opt->lb, opt->ub, opt->mlb, opt->mub, opt->x, opt->x,
                                &opt->exitflag);     /* :459, exitflag -4 */
    if (st != FIDES_OK)
        return st;
    fo = &opt->fo[opt->cur];
    st = fx_evaluate(&opt->ev, opt->x, fo);          /* :461 funout = self.fevaler(self.x) */
    if (st != FIDES_OK)
        return st;
    /* :462 checkdims: fval is a C double and every buffer has the shape fides checks */
    opt->fval = fo->fval;                            /* :464 */
    memcpy(opt->grad, fo->grad, (size_t) n * sizeof(double));
    st = fx_setup_hess(opt->has_scheme ? &opt->hs : NULL, fo, hess0, hess0_from_fun,
                       opt->hess);                   /* :465-487 */
    if (st != FIDES_OK)
        return st;
    const double before = opt->min.fval_min;         /* P1e-D3: the log's baseline */
    fx_track_minimum(&opt->min, fo);                 /* :489 */
    rec_d(opt, "min", "fval_min", opt->min.fval_min);    /* tracer.py:102-105 */
    if (opt->log_fn != NULL && opt->min.fval_min < before)  /* P1e-D3: track, record, log */
        opt->log_fn(opt->ev.nfev, opt->min.fval_min, n, opt->min.x_min, opt->log_ctx);
    /* :490 log_header and :491 log_step_initial only log; tracer.py:107-115 records: */
    rec_vd(opt, "init", "x", opt->x);
    rec_d(opt, "init", "fval", opt->fval);
    rec_vd(opt, "init", "grad", opt->grad);
    rec_md(opt, "init", "hess", opt->hess);
    opt->initialized = 1;                            /* tracer.py:115 _fidesc_init_done */
    st = fx_check_finite(n, fo->fval, fo->grad, fo->hess, &opt->exitflag);  /* :493, -3 */
    if (st != FIDES_OK)
        return st;
    opt->converged = 0;                              /* :495 */
    return FIDES_OK;
}

void fx_fill_result(const fides_optimizer *opt, int status, fides_result *res)
{
    res->status = status;
    res->exitflag = opt->exitflag;
    res->iterations = opt->iteration;
    res->nfev = opt->ev.nfev;
    res->initialized = opt->initialized;
    res->fval = opt->fval;
    res->x = opt->x;
    res->grad = opt->grad;
    res->hess = opt->hess;
    res->fval_min = opt->min.fval_min;
    res->x_min = opt->min.x_min;
    res->grad_min = opt->min.grad_min;
}

/* Optimizer.minimize (minimize.py:396-571): the setup (:447-495, fx_minimize_setup), then,
 * when the setup returned FIDES_OK, the loop (:497-563, fx_minimize_loop). The flag check
 * is C-only; 1u, the setup-only flag of P1a, is an unknown flag since P1d Task 8b. So is the
 * busy check of P1d Task 10 (P1d-16, P1d-D24 item 3), which comes before it: a call from
 * the monitor or the objective of a running fides_minimize of opt changes nothing and gives
 * FIDES_ERR_UNSUPPORTED. The three early returns (opt NULL, busy, unknown flag) leave
 * before busy is set, so a refused nested call never touches the outer call's flag; busy is
 * set for the setup and the loop and cleared at the one exit below. res->stopped is
 * opt->stopped for a call that returned FIDES_OK and 0 on every other return (P1d-D24
 * item 4): the early returns and a setup that refuses before fx_reset leave the member as
 * the previous run left it. */
int fides_minimize(fides_optimizer *opt, const double *x0, const double *hess0,
                   unsigned flags, fides_result *res)
{
    int st;

    if (opt == NULL) {
        if (res != NULL) {
            memset(res, 0, sizeof *res);
            res->status = FIDES_ERR_VALUE;
        }
        return FIDES_ERR_VALUE;
    }
    if (opt->busy || (flags & ~FIDES_MIN_HESS0_FROM_FUN)) {
        st = opt->busy ? FIDES_ERR_UNSUPPORTED               /* C-only: a nested call */
                       : FIDES_ERR_VALUE;                    /* C-only: an unknown flag */
        if (res != NULL) {
            fx_fill_result(opt, st, res);
            res->stopped = 0;
        }
        return st;
    }
    opt->busy = 1;
    st = fx_minimize_setup(opt, x0, hess0, (flags & FIDES_MIN_HESS0_FROM_FUN) != 0);
    if (st == FIDES_OK)
        st = fx_minimize_loop(opt);                  /* :497-563 */
    opt->busy = 0;                                   /* the one exit of a call that set it */
    if (res != NULL) {
        fx_fill_result(opt, st, res);
        res->stopped = st == FIDES_OK ? opt->stopped : 0;
    }
    return st;
}

/* fides_set_monitor (include/fidesc.h; P1d Task 10, C-only): sets or, with fn NULL, clears
 * the monitor and its ctx. They stay on the optimizer across fides_minimize calls until
 * the next call of this function (spec :50-51, H-7). Refused with FIDES_ERR_UNSUPPORTED,
 * changing nothing, while a fides_minimize of opt runs (from its monitor or its objective,
 * H-24). */
int fides_set_monitor(fides_optimizer *opt, fides_monitor_fn fn, void *ctx)
{
    if (opt == NULL)
        return FIDES_ERR_VALUE;
    if (opt->busy)
        return FIDES_ERR_UNSUPPORTED;
    opt->monitor_fn = fn;
    opt->monitor_ctx = ctx;
    return FIDES_OK;
}

/* fides_set_log (include/fidesc.h; P1e-D3, C-only): sets or, with fn NULL, clears the log
 * and its ctx, as fides_set_monitor does for the monitor. They stay on the optimizer across
 * fides_minimize calls. Refused with FIDES_ERR_UNSUPPORTED, changing nothing, while a
 * fides_minimize of opt runs. */
int fides_set_log(fides_optimizer *opt, fides_log_fn fn, void *ctx)
{
    if (opt == NULL)
        return FIDES_ERR_VALUE;
    if (opt->busy)
        return FIDES_ERR_UNSUPPORTED;
    opt->log_fn = fn;
    opt->log_ctx = ctx;
    return FIDES_OK;
}

/* fides_log_stderr (include/fidesc.h; P1e-D3): the only stdio output of the library outside
 * the trace writer, and only when a host passes it to fides_set_log. */
void fides_log_stderr(long nfev, double fbest, int n, const double *x, void *ctx)
{
    (void) n;
    (void) x;
    (void) ctx;
    fprintf(stderr, "fides: nfev %ld fbest %.17g\n", nfev, fbest);
}
