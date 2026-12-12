/* fidesc loop pieces (P1d Task 7): the Optimizer methods of fides 0.8.2 minimize.py that the
 * iteration loop calls, translated in fides' order with one C operation per numpy operation
 * (contract P1d §2.6, §3.1b, §3.1c, §3.3). The loop itself (Task 8a), the monitor (Task 10)
 * and the loop_step hook (Task 13) go into this file.
 *
 *   fx_check_continue          Optimizer.check_continue           minimize.py:905-946
 *   fx_update_tr_radius        Optimizer.update_tr_radius         minimize.py:682-754
 *   fx_check_convergence       Optimizer.check_convergence        minimize.py:756-872
 *   fx_has_negative_curvature  Optimizer.has_negative_curvature   minimize.py:874-903
 *
 * Each piece ORs into opt->paths the FX_LP_P_* bit of every branch it takes (P1d-10,
 * decision P1d-D13 item 4); a logger call is only its bit, never text (P1d-D13 item 1).
 * Hazards handled here:
 * - mi:708 stores the Python int 0; C stores +0.0, the same value, which the trace writer
 *   formats as it formats fides' int (S5-51; test_c_loop_pieces.py).
 * - np.nanmin([delta * gamma1, nsx / 4]) (mi:709-711, :744-746) is fx_np_nanmin2, not fmin:
 *   the second value wins a +-0 tie and two NaNs give the canonical NaN (S5-51).
 * - A NaN tr_ratio (mi:723) takes no branch of mi:735-753, so its_since is not reset.
 * - mi:718 (two -) is plain C: for two NaN operands numpy's scalar math keeps the left
 *   operand's NaN (Task 5's measured rule), which is what subsd gives. mi:723 (/) is
 *   fx_np_scalar_binop(FX_OP_DIV, ...): as plain C, GCC folds actual / -qpval into
 *   -actual / qpval (also without -ffast-math), which flips the sign of a NaN qpval.
 * - check_convergence takes x, grad, fval and hess from the trial when the step was accepted
 *   and from the optimizer otherwise (mi:797-803); the saddle test evaluates its three
 *   operands with short-circuit in fides' order (mi:822-826), so eigvalsh runs only without
 *   a scheme and when the gradient test passes.
 * - has_negative_curvature has no finiteness check before eigvalsh, as fides has none: a
 *   non-finite matrix reaches dsyevd; its LinAlgError (info != 0) is FIDES_ERR_LINALG and
 *   check_convergence then returns before writing converged or exitflag.
 * - check_continue compares the long iteration with the double maxiter as Python compares an
 *   int with a float (exactly, for every count below 2^53). */
#include <math.h>
#include <stdint.h>
#include <string.h>

#include "fidesc.h"
#include "fidesc_internal.h"
#include "pyops.h"

/* check_convergence keeps the mask of active_at_margin (n ints) in n doubles of its work */
_Static_assert(sizeof(int) <= sizeof(double), "an int mask must fit in a double slot");

/* ---- check_continue (minimize.py:905-946) ----------------------------------------------- */

int fx_check_continue(fides_optimizer *opt)
{
    double time_elapsed, time_remaining, avg_iter_time;

    if (opt->converged) {                                        /* :914-915 */
        opt->paths |= FX_LP_P_STOP_CONVERGED;
        return 0;
    }
    if ((double) opt->iteration >= opt->options.maxiter) {      /* :917-924 */
        opt->exitflag = FIDES_EXIT_MAXITER;
        opt->paths |= FX_LP_P_STOP_MAXITER;
        return 0;
    }
    time_elapsed = fx_clock_now() - opt->starttime;             /* :926 */
    time_remaining = opt->options.maxtime - time_elapsed;       /* :927-928 */
    avg_iter_time = time_elapsed / (double) (opt->iteration + (opt->iteration == 0)); /* :929 */
    if (time_remaining < avg_iter_time) {                       /* :930-936 */
        opt->exitflag = FIDES_EXIT_MAXTIME;
        opt->paths |= FX_LP_P_STOP_MAXTIME;
        return 0;
    }
    if (opt->delta < FX_NP_EPS) {                               /* :938-944 np.spacing(1) */
        opt->exitflag = FIDES_EXIT_DELTA_TOO_SMALL;
        opt->paths |= FX_LP_P_STOP_DELTA;
        return 0;
    }
    return 1;                                                   /* :946 */
}

/* ---- update_tr_radius (minimize.py:682-754) ---------------------------------------------- */

int fx_update_tr_radius(fides_optimizer *opt, const fx_funout *fn, const double *ss,
                        const double *ss0, const double *og_ss, double qpval,
                        const double *dv, double *work)
{
    const fides_options *o = &opt->options;
    int n = opt->n, i, interior_solution;
    double *stepsx = work, *t = work + n;
    double fval = fn->fval, nsx, aug, actual_decrease, predicted_decrease;

    fx_np_binop_vv(FX_OP_ADD, n, ss, ss0, stepsx);              /* :704 step.ss + step.ss0 */
    nsx = fx_np_norm(n, stepsx, 1, NULL);                       /* :705 */
    opt->iterations_since_tr_update += 1;                       /* :706 */
    if (!fx_funout_is_finite(fn)) {                             /* :707 */
        opt->paths |= FX_LP_P_TRR_NONFINITE;
        opt->tr_ratio = 0.0;                                    /* :708 the int 0 */
        opt->delta = fx_np_nanmin2(opt->delta * o->gamma1, nsx / 4.0);   /* :709-711 */
        opt->iterations_since_tr_update = 0;                    /* :712 */
        return 0;                                               /* :713 */
    }
    /* :717 aug = 0.5 * stepsx.dot(dv * np.abs(self.grad) * stepsx), left to right */
    for (i = 0; i < n; i++)
        t[i] = fabs(opt->grad[i]);
    fx_np_binop_vv(FX_OP_MUL, n, dv, t, t);
    fx_np_binop_vv(FX_OP_MUL, n, t, stepsx, t);
    aug = 0.5 * fx_np_dot(n, stepsx, 1, t, 1);
    actual_decrease = opt->fval - fval - aug;                   /* :718 */
    predicted_decrease = -qpval;                                /* :719 */
    if (predicted_decrease <= 0.0) {                            /* :720-721 */
        opt->paths |= FX_LP_P_TRR_PRED_NONPOS;
        opt->tr_ratio = 0.0;
    } else {                                                    /* :722-723 */
        /* numpy's scalar division, written out: as plain C, GCC folds a / -b into -a / b,
         * which flips the sign of a NaN qpval (Task 7 replay) */
        opt->tr_ratio = fx_np_scalar_binop(FX_OP_DIV, actual_decrease, predicted_decrease);
        if (isnan(opt->tr_ratio))
            opt->paths |= FX_LP_P_TRR_RATIO_NAN;
    }
    /* :731-733 norm(step.og_ss + step.ss0) < self.delta_iter * 0.9 */
    fx_np_binop_vv(FX_OP_ADD, n, og_ss, ss0, t);
    interior_solution = fx_np_norm(n, t, 1, NULL) < opt->delta_iter * 0.9;
    if (opt->tr_ratio >= o->eta && interior_solution)
        opt->paths |= FX_LP_P_TRR_INTERIOR_ETA;                 /* no radius change */
    if (opt->tr_ratio >= o->eta && !interior_solution) {        /* :735-741 increase */
        opt->paths |= FX_LP_P_TRR_INCREASE;
        opt->delta = o->gamma2 * opt->delta;                    /* :740 */
        if (isinf(opt->delta))
            opt->paths |= FX_LP_P_TRR_DELTA_OVERFLOW;
        opt->iterations_since_tr_update = 0;                    /* :741 */
    } else if (opt->tr_ratio <= o->mu) {                        /* :742-747 decrease */
        opt->paths |= FX_LP_P_TRR_DECREASE;
        if (opt->tr_ratio > 0.0)                                /* accepted, 0 < tr_ratio <= mu */
            opt->paths |= FX_LP_P_TRR_ACCEPT_LE_MU;
        opt->delta = fx_np_nanmin2(opt->delta * o->gamma1, nsx / 4.0);   /* :744-746 */
        opt->iterations_since_tr_update = 0;                    /* :747 */
    } else if (o->mu < opt->tr_ratio && opt->tr_ratio < o->eta) {        /* :748-752 */
        opt->paths |= FX_LP_P_TRR_INTERMEDIATE;
        opt->n_intermediate_tr_radius += 1;                     /* :753 */
    }
    return opt->tr_ratio > 0.0;                                 /* :754 */
}

/* ---- check_convergence (minimize.py:756-872) --------------------------------------------- */

int fx_check_convergence(fides_optimizer *opt, const fx_funout *fn, const double *ss,
                         const double *ss0, int accepted, double *work)
{
    const fides_options *o = &opt->options;
    int n = opt->n, i, converged = 0, radius_increased, saddle = 0, neg = 0, st;
    const double *x, *grad, *hess;
    double fval = fn->fval, fval_grad, gnorm, norm_grad, norm_vg, nsx;
    double *v = work, *dv = work + n, *vg = work + 2 * (size_t) n;
    double *stepsx = work + 3 * (size_t) n;
    int *active = (int *) (void *) (work + 3 * (size_t) n);    /* before stepsx is written */

    if (accepted) {                                             /* :797-803 */
        x = fn->x;
        grad = fn->grad;
        fval_grad = fn->fval;
        hess = fn->hess;
    } else {
        x = opt->x;
        grad = opt->grad;
        fval_grad = opt->fval;
        hess = opt->hess;
    }
    fx_get_affine_scaling(n, opt->lb, opt->ub, x, grad, v, dv); /* :809 */
    fx_np_binop_vv(FX_OP_MUL, n, v, grad, vg);                  /* :813 vg = v * grad */
    fx_active_at_margin(n, opt->lb, opt->ub, opt->mlb, opt->mub, x, grad, active);  /* :814 */
    for (i = 0; i < n; i++)
        if (active[i])
            vg[i] = 0.0;
    norm_grad = fx_np_norm(n, grad, 1, NULL);                   /* :815 min(norm(grad), */
    norm_vg = fx_np_norm(n, vg, 1, NULL);                       /*        norm(vg))     */
    gnorm = fx_py_min2(norm_grad, norm_vg);
    fx_np_binop_vv(FX_OP_ADD, n, ss, ss0, stepsx);              /* :816 */
    nsx = fx_np_norm(n, stepsx, 1, NULL);                       /* :817 */
    radius_increased = opt->delta > opt->delta_iter;            /* :818 */
    /* :822-826 hessian_update is None and gnorm <= max(gatol, grtol * |fval_grad|) and
     * has_negative_curvature(hess, grad, v, dv) */
    if (!opt->has_scheme && gnorm <= fx_py_max2(o->gatol, o->grtol * fabs(fval_grad))) {
        st = fx_has_negative_curvature(n, hess, grad, v, dv, &neg, work + 2 * (size_t) n,
                                       &opt->paths);
        if (st != FIDES_OK)
            return st;                                          /* the LinAlgError of :898 */
        saddle = neg;
    }
    if (saddle)                                                 /* :827-831 message site */
        opt->paths |= FX_LP_P_SADDLE;
    if (opt->tr_ratio > o->mu && !radius_increased
        && fabs(fval - opt->fval) < o->fatol + o->frtol * fabs(opt->fval)) {     /* :833-836 */
        opt->exitflag = FIDES_EXIT_FTOL;                        /* :838 */
        opt->paths |= FX_LP_P_FTOL;
        converged = 1;
    } else if (accepted && opt->iteration > 1 && nsx < o->xtol) {                /* :846 */
        opt->exitflag = FIDES_EXIT_XTOL;                        /* :847 */
        opt->paths |= FX_LP_P_XTOL;
        converged = 1;
    } else if (gnorm <= o->gatol && !saddle) {                  /* :855 */
        opt->exitflag = FIDES_EXIT_GTOL;                        /* :856 */
        opt->paths |= FX_LP_P_GTOL_ABS;
        converged = 1;
    } else if (gnorm <= o->grtol * fabs(fval_grad) && !saddle) {                 /* :863 */
        opt->exitflag = FIDES_EXIT_GTOL;                        /* :864 */
        opt->paths |= FX_LP_P_GTOL_REL;
        converged = 1;
    }
    opt->converged = converged;                                 /* :872 */
    return FIDES_OK;
}

/* ---- has_negative_curvature (minimize.py:874-903) ---------------------------------------- */

int fx_has_negative_curvature(int n, const double *hess, const double *grad, const double *v,
                              const double *dv, int *neg, double *work, uint64_t *paths)
{
    size_t nn, i;
    double *A, *B, *d, *w;
    int st;

    *neg = 0;
    if (n < 1 || n > 46340)
        return FIDES_ERR_VALUE;          /* fx_np_eigvalsh's range (C-only), nothing written */
    nn = (size_t) n * (size_t) n;
    A = work;
    B = work + nn;
    d = work + 2 * nn;
    w = work + 2 * nn + (size_t) n;
    for (i = 0; i < (size_t) n; i++)                            /* :896 np.sqrt(np.abs(v)) */
        d[i] = sqrt(fabs(v[i]));
    /* :897 d[:, None] * hess * d[None, :] (Task 3's broadcast rule) */
    fx_np_bcast_rowcol(n, d, hess, A);
    for (i = 0; i < (size_t) n; i++)                            /* :897 np.abs(grad) * dv */
        w[i] = fabs(grad[i]);
    fx_np_binop_vv(FX_OP_MUL, n, w, dv, w);
    memset(B, 0, nn * sizeof *B);                               /* :897 np.diag(...): +0.0 */
    for (i = 0; i < (size_t) n; i++)
        B[i * (size_t) n + i] = w[i];
    fx_np_binop_vv(FX_OP_ADD, (int) nn, A, B, A);               /* :897 shess */
    fx_np_add_transposed(n, A, B);                              /* :898 shess + shess.T */
    fx_np_binop_sv(FX_OP_MUL, (int) nn, 0.5, B, B);             /* :898 0.5 * (...) */
    if (paths)
        *paths |= FX_LP_P_EIGVALSH;
    st = fx_np_eigvalsh(n, B, w);                               /* :898 eigvals */
    if (st != FIDES_OK) {
        if (st == FIDES_ERR_LINALG && paths)
            *paths |= FX_LP_P_RAISE_EIGVALSH;
        return st;
    }
    for (i = 0; i < (size_t) n; i++)                            /* :899-900 */
        if (!isfinite(w[i])) {
            if (paths)
                *paths |= FX_LP_P_EIG_NONFINITE;
            return FIDES_OK;
        }
    /* :901-903 eigvals.min() < -np.sqrt(np.spacing(1)) * np.max(np.abs(eigvals)) */
    for (i = 0; i < (size_t) n; i++)
        d[i] = fabs(w[i]);
    *neg = fx_np_min_reduce(n, w, 1) < -FX_NP_SQRT_EPS * fx_np_max_reduce(n, d, 1);
    return FIDES_OK;
}

/* ---- P1d Task 8a: the loop (minimize.py:497-560), Optimizer.update (:607-680) ------------
 *
 *   fx_optimizer_update        Optimizer.update                   minimize.py:607-680
 *   fx_minimize_loop           the while loop of minimize         minimize.py:497-560
 *   fx_test_step_shift_set     the step_shift data hook           (P1d-14, D39)
 *
 * The records of harness/tracer.py:117-155 are written inline at the points where the
 * TracedOptimizer overrides write them (P1d-11): it, cand<j>, sel, step, eval and trr after
 * update_tr_radius (log_step, mi:552); conv after check_convergence (mi:553); min after
 * track_minimum (mi:556); acc after an update that returned (mi:559). Hazards handled here:
 * - mi:503-508: d = sqrt(|v|) is the diagonal of the csc scaling; sgnorm0 is written at
 *   iteration 1 only, as fx_sp_norm of fx_sp_diag_matvec (scipy's scaled dnrm2, S5-15).
 * - mi:510-513: numpy's norm(v * grad, inf) is abs(v * grad).max(), a NaN propagating
 *   (fx_np_max_reduce); `1 - norm` is a float64 subtraction and Python's max keeps
 *   theta_max unless the second value is greater (fx_py_max2), so a NaN gives theta_max.
 * - mi:515 check_finite reads self.fval, self.grad and self.hess, not a Funout.
 * - mi:538 sums left to right, (x + s0) + s, one fx_np_binop_vv ADD each, into scratch;
 *   self.x is written only by update (mi:679).
 * - One fx_tr_result per iteration (P1d-12). The chosen step's s, s0, ss, ss0, og_ss and
 *   qpval are read once (S5-24b) into scratch; the result is freed after check_convergence
 *   and before update writes opt->x, which the result's context references.
 * - Exit states (P1d-11): every raise site returns at once with the status fides' exception
 *   has and the records fides wrote before it; the path word gets the site's RAISE_* bit.
 * - update writes hess (get_mat into opt->hess, mi:674, or the copy of mi:676) before
 *   check_in_bounds (mi:677) can raise: then hess is new and x, fval and grad are old.
 * - The two Funouts swap roles only after an update that returned (cur ^= 1, mi:560);
 *   self.x, self.grad and self.hess are copies, so the swap never changes them (S5-50).
 * - No P1d site sums through numpy add.reduce (S5-9): the sums here are vv adds and norms. */

#define STEP_SHIFT_MAX 64

/* The step_shift data hook (contract P1d-14, §2.8): _Thread_local storage in the file that
 * uses it. step_shift_len == 0: off. */
static _Thread_local double step_shift[STEP_SHIFT_MAX];
static _Thread_local int step_shift_len;

/* The loop_step data hook (contract P1d-14, §2.8; P1d Task 13, P1d-D23): loop_step_fn NULL is
 * off; called after each fx_trust_region of the loop that returned FIDES_OK. */
static _Thread_local fx_loop_step_fn loop_step_fn;
static _Thread_local void *loop_step_ctx;

int fx_test_step_shift_set(int n, const double *shift)
{
    if (shift == NULL || n == 0) {
        step_shift_len = 0;
        return FIDES_OK;
    }
    if (n < 0 || n > STEP_SHIFT_MAX)
        return FIDES_ERR_VALUE;          /* nothing changed */
    memcpy(step_shift, shift, (size_t) n * sizeof *step_shift);
    step_shift_len = n;
    return FIDES_OK;
}

void fx_loop_hooks_reset(void)
{
    step_shift_len = 0;
    loop_step_fn = NULL;
    loop_step_ctx = NULL;
}

/* Records at opt->iteration (tracer.py:117-155); the writer refuses nothing written here
 * (fx_minimize_setup refuses n > 20 with a trace), so its only failure is a sticky write
 * error, read back with fx_trace_status. */
static void lrec_d(fides_optimizer *opt, const char *scope, const char *key, double v)
{
    if (opt->trace != NULL)
        (void) fx_trace_d(opt->trace, (int) opt->iteration, scope, key, v);
}

static void lrec_i(fides_optimizer *opt, const char *scope, const char *key, long v)
{
    if (opt->trace != NULL)
        (void) fx_trace_i(opt->trace, (int) opt->iteration, scope, key, v);
}

static void lrec_s(fides_optimizer *opt, const char *scope, const char *key, const char *v)
{
    if (opt->trace != NULL)
        (void) fx_trace_s(opt->trace, (int) opt->iteration, scope, key, v);
}

static void lrec_vd(fides_optimizer *opt, const char *scope, const char *key, int n,
                    const double *a)
{
    if (opt->trace != NULL)
        (void) fx_trace_vd(opt->trace, (int) opt->iteration, scope, key, n, a, 1);
}

static void lrec_md(fides_optimizer *opt, const char *scope, const char *key, const double *a)
{
    if (opt->trace != NULL)
        (void) fx_trace_md(opt->trace, (int) opt->iteration, scope, key, opt->n, opt->n, a,
                           FX_ROW);
}

/* "cand" and the decimal digits of j (tracer.py:126, f'cand{j}'); j >= 0. */
static void cand_scope(int j, char buf[16])
{
    char digits[11];
    int k = 0, i = 4;

    memcpy(buf, "cand", 4);
    do {
        digits[k++] = (char) ('0' + j % 10);
        j /= 10;
    } while (j > 0);
    while (k > 0)
        buf[i++] = digits[--k];
    buf[i] = '\0';
}

/* The chosen step's vector `name` into out (n doubles); FIDES_ERR_VALUE (C-only) unless the
 * step holds a vector of n entries (fides' None reads rows = cols = -1). */
static int read_vec(const fx_trs *st, const char *name, int n, double *out)
{
    int rows, cols, layout, colinc;
    int s = fx_trs_get_d(st, name, out, n, &rows, &cols, &layout, &colinc);

    if (s != FIDES_OK)
        return s;
    return rows == n && cols == -1 ? FIDES_OK : FIDES_ERR_VALUE;
}

/* TracedOptimizer.log_step (tracer.py:117-145), after update_tr_radius (mi:552): the chosen
 * step's vectors from the scratch the loop read them into (s, y = s0, gamma = ss,
 * yb = ss0, shess = og_ss). The count of a step's reflection and truncation index sets is
 * read with cap 0 (fides' reflection_count and truncation_count are their lengths). */
static void log_step(fides_optimizer *opt, const fx_tr_result *r, const fx_funout *fn,
                     int accepted)
{
    char sc[16];
    int j, count, type, len, none;

    if (opt->trace == NULL)
        return;
    lrec_d(opt, "it", "delta_iter", opt->delta_iter);
    count = fx_tr_result_count(r);
    for (j = 0; j < count; j++) {
        const fx_trs *c = fx_tr_result_step(r, j);

        cand_scope(j, sc);
        type = 0;
        (void) fx_trs_get_i(c, "type", &type, 1, &len);
        lrec_s(opt, sc, "type", fx_trs_type_name(type));
        len = 0;
        (void) fx_trs_get_i(c, "reflection_indices", &none, 0, &len);
        lrec_i(opt, sc, "refl", len);
        len = 0;
        (void) fx_trs_get_i(c, "truncation_indices", &none, 0, &len);
        lrec_i(opt, sc, "trunc", len);
        lrec_d(opt, sc, "alpha", fx_trs_alpha_of(c));
        lrec_d(opt, sc, "qpval", fx_trs_qpval_of(c));
    }
    lrec_i(opt, "sel", "j", fx_tr_result_chosen(r));
    lrec_vd(opt, "step", "s", opt->n, opt->s);
    lrec_vd(opt, "step", "s0", opt->n, opt->y);
    lrec_vd(opt, "step", "ss", opt->n, opt->gamma);
    lrec_vd(opt, "step", "ss0", opt->n, opt->yb);
    lrec_vd(opt, "step", "og_ss", opt->n, opt->shess);
    lrec_vd(opt, "eval", "x", opt->n, fn->x);
    lrec_d(opt, "eval", "fval", fn->fval);
    lrec_vd(opt, "eval", "grad", opt->n, fn->grad);
    if (fn->hess != NULL)
        lrec_md(opt, "eval", "hess", fn->hess);
    if (fn->res != NULL)
        lrec_vd(opt, "eval", "res", opt->m, fn->res);
    lrec_d(opt, "trr", "tr_ratio", opt->tr_ratio);
    lrec_d(opt, "trr", "delta", opt->delta);
    lrec_i(opt, "trr", "accepted", accepted);
    lrec_i(opt, "trr", "its_since", opt->iterations_since_tr_update);
    lrec_i(opt, "trr", "n_intermediate", opt->n_intermediate_tr_radius);
}

/* ---- Optimizer.update (minimize.py:607-680) ------------------------------------------------ */

int fx_optimizer_update(fides_optimizer *opt, const fx_funout *fn, const fx_funout *fo,
                        unsigned *hu_path)
{
    int n = opt->n, st;
    unsigned word = 0;

    if (opt->has_scheme) {                                       /* :622 */
        /* :623-672 s, y and the scheme's update; :674 self.hess = get_mat() */
        st = fx_hess_dispatch(&opt->hs, n, opt->m, fn, fo, opt->x, opt->grad,
                              opt->iterations_since_tr_update, opt->n_intermediate_tr_radius,
                              opt->iteration, opt->hess, opt->wk, &word);
        if (hu_path != NULL)
            *hu_path = word;
        if (st != FIDES_OK)
            return st;                   /* TypeError: hess and the scheme as fides leaves them */
    } else {
        if (hu_path != NULL)
            *hu_path = 0;
        if (fn->hess == NULL)
            return FIDES_ERR_VALUE;      /* C-only: no Hessian to copy, nothing written */
        memcpy(opt->hess, fn->hess, (size_t) n * (size_t) n * sizeof(double));  /* :676 */
    }
    st = fx_check_in_bounds(n, opt->lb, opt->ub, fn->x, &opt->exitflag);    /* :677 */
    if (st != FIDES_OK)
        return st;                       /* RuntimeError: hess new, x, fval, grad old */
    opt->fval = fn->fval;                                        /* :678 */
    memcpy(opt->x, fn->x, (size_t) n * sizeof(double));          /* :679 (a copy) */
    memcpy(opt->grad, fn->grad, (size_t) n * sizeof(double));    /* :680 (a copy) */
    return FIDES_OK;
}

/* ---- the stop hook (P1d Task 10, stop_hook_design_2026-11-24.md:41-58) --------------------- */

/* fides has no monitor (P1d-16, P1d-D24 items 1 and 2). The loop condition of mi:497 calls
 * this function once fx_check_continue returned 1, so fides' own stops come first and the
 * monitor is never asked where fides ends the run itself (spec :43-46; H-5, H-21, H-23).
 * A non-zero answer at the head where opt->iteration == k leaves the state of the
 * maxiter = k run (spec :17-18): exitflag FIDES_EXIT_MAXITER, written here because
 * fx_check_continue did not (H-9), stopped = 1 (H-10) and the path bit
 * FX_LP_P_STOP_MONITOR. The progress holds views of the accepted iterate, opt->x and
 * opt->grad, valid during the call only (H-22); nothing is copied (H-6). */
static int fx_monitor_stops(fides_optimizer *opt)
{
    fides_progress p;

    if (opt->monitor_fn == NULL)
        return 0;
    p.iteration = opt->iteration;
    p.nfev = opt->ev.nfev;
    p.fval = opt->fval;
    p.delta = opt->delta;
    p.fval_min = opt->min.fval_min;
    p.n = opt->n;
    p.x = opt->x;
    p.grad = opt->grad;
    if (opt->monitor_fn(&p, opt->monitor_ctx) == 0)
        return 0;
    opt->stopped = 1;
    opt->exitflag = FIDES_EXIT_MAXITER;
    opt->paths |= FX_LP_P_STOP_MONITOR;
    return 1;
}

/* ---- the loop of minimize (minimize.py:497-560) -------------------------------------------- */

int fx_minimize_loop(fides_optimizer *opt)
{
    const fides_options *o = &opt->options;
    int n = opt->n, st, accepted, k;
    double *v = opt->v, *dv = opt->dv, *d = opt->d, *trial = opt->trial, *x_new = opt->x_new;
    double *s = opt->s, *s0 = opt->y, *ss = opt->gamma, *ss0 = opt->yb, *og_ss = opt->shess;
    double theta, qpval;
    const fx_trs *chosen;
    fx_tr_result *r;
    fx_funout *fn;
    unsigned word;

    while (fx_check_continue(opt) && !fx_monitor_stops(opt)) {   /* :497 */
        fn = &opt->fo[1 - opt->cur];                             /* funout_new's buffers */
        opt->iteration += 1;                                     /* :498 */
        opt->delta_iter = opt->delta;                            /* :499 */
        fx_get_affine_scaling(n, opt->lb, opt->ub, opt->x, opt->grad, v, dv);  /* :501 */
        for (k = 0; k < n; k++)                                  /* :503 sqrt(abs(v)) */
            d[k] = sqrt(fabs(v[k]));
        if (opt->iteration == 1) {                               /* :504-508 */
            fx_sp_diag_matvec(n, d, opt->grad, trial);           /* scaling.dot(self.grad) */
            opt->sgnorm0 = fx_sp_norm(n, trial);                 /* linalg.norm */
            opt->paths |= FX_LP_P_SGNORM0;
        }
        fx_np_binop_vv(FX_OP_MUL, n, v, opt->grad, trial);       /* :512 v * self.grad */
        for (k = 0; k < n; k++)                                  /* :512 norm(., inf): abs */
            trial[k] = fabs(trial[k]);
        theta = fx_py_max2(o->theta_max, 1.0 - fx_np_max_reduce(n, trial, 1));  /* :510-513 */
        st = fx_check_finite(n, opt->fval, opt->grad, opt->hess, &opt->exitflag);  /* :515 */
        if (st != FIDES_OK) {
            opt->paths |= FX_LP_P_RAISE_NOT_FINITE;
            return st;
        }
        r = fx_tr_result_new(n, &st);
        if (r == NULL)
            return st;
        st = fx_trust_region(n, opt->x, opt->grad, FX_ROW, opt->hess, d, opt->delta_iter, dv,
                             theta, opt->lb, opt->ub, o->subspace_solver, o->stepback_strategy,
                             1, opt->sgnorm0, r);                /* :517-531 */
        if (st != FIDES_OK) {
            opt->paths |= FX_LP_P_RAISE_TR;
            fx_tr_result_free(r);
            return st;
        }
        if (loop_step_fn != NULL)                                /* ts:84-87 recorder (P1d-D23) */
            loop_step_fn(opt, d, opt->delta_iter, r, loop_step_ctx);
        chosen = fx_tr_result_step(r, fx_tr_result_chosen(r));  /* the step fides returns */
        st = chosen == NULL ? FIDES_ERR_VALUE : read_vec(chosen, "s", n, s);
        if (st == FIDES_OK)
            st = read_vec(chosen, "s0", n, s0);
        if (st == FIDES_OK)
            st = read_vec(chosen, "ss", n, ss);
        if (st == FIDES_OK)
            st = read_vec(chosen, "ss0", n, ss0);
        if (st == FIDES_OK)
            st = read_vec(chosen, "og_ss", n, og_ss);
        if (st != FIDES_OK) {
            fx_tr_result_free(r);
            return st;                   /* C-only: fides' chosen step has all five */
        }
        qpval = fx_trs_qpval_of(chosen);
        if (step_shift_len > 0) {                                /* D39 test hook */
            if (step_shift_len != n) {
                fx_tr_result_free(r);
                return FIDES_ERR_VALUE;  /* C-only: a shift of another length */
            }
            fx_np_binop_vv(FX_OP_ADD, n, s, step_shift, s);
            opt->paths |= FX_LP_P_STEP_SHIFT;
        }
        fx_np_binop_vv(FX_OP_ADD, n, opt->x, s0, trial);         /* :538 self.x + step.s0 */
        fx_np_binop_vv(FX_OP_ADD, n, trial, s, trial);           /* :538 ... + step.s */
        st = fx_project_into_bounds(n, opt->lb, opt->ub, opt->mlb, opt->mub, trial, x_new,
                                    &opt->exitflag);             /* :538 */
        if (st != FIDES_OK) {
            opt->paths |= FX_LP_P_EXCEEDED_BOUNDARY_TRIAL;
            fx_tr_result_free(r);
            return st;
        }
        st = fx_evaluate(&opt->ev, x_new, fn);                   /* :539 */
        if (st != FIDES_OK) {
            opt->paths |= FX_LP_P_RAISE_EVAL;
            fx_tr_result_free(r);
            return st;
        }
        if (fx_non_finite_message(n, fn->fval, fn->grad, fn->hess) != FX_NONFINITE_NONE &&
            isfinite(fn->fval))                                  /* :544-546 */
            opt->paths |= FX_LP_P_NONFINITE_TRIAL_MSG;
        accepted = fx_update_tr_radius(opt, fn, ss, ss0, og_ss, qpval, dv, opt->wk);  /* :548 */
        log_step(opt, r, fn, accepted);                          /* :552 (:550 only logs) */
        st = fx_check_convergence(opt, fn, ss, ss0, accepted, opt->wk);  /* :553 */
        fx_tr_result_free(r);                                    /* P1d-12 */
        if (st != FIDES_OK)
            return st;                   /* mi:898 LinAlgError: no conv record */
        lrec_i(opt, "conv", "converged", opt->converged);
        lrec_i(opt, "conv", "exitflag", opt->exitflag);
        const double before = opt->min.fval_min;                 /* P1e-D3: the log's baseline */
        fx_track_minimum(&opt->min, fn);                         /* :556 */
        lrec_d(opt, "min", "fval_min", opt->min.fval_min);
        if (opt->log_fn != NULL && opt->min.fval_min < before)  /* P1e-D3: track, record, log */
            opt->log_fn(opt->ev.nfev, opt->min.fval_min, opt->n, opt->min.x_min,
                        opt->log_ctx);
        if (accepted) {                                          /* :558 */
            opt->paths |= FX_LP_P_ACCEPTED;
            word = 0;
            st = fx_optimizer_update(opt, fn, &opt->fo[opt->cur], &word);  /* :559 */
            opt->hu_paths |= word;
            if (st != FIDES_OK) {
                if (st == FIDES_ERR_TYPE)
                    opt->paths |= FX_LP_P_RAISE_HESS_TYPE;
                else if (st == FIDES_ERR_RUNTIME)
                    opt->paths |= FX_LP_P_RAISE_IN_BOUNDS;
                return st;
            }
            lrec_md(opt, "acc", "hess", opt->hess);
            opt->cur ^= 1;                                       /* :560 funout = funout_new */
        }
    }
    return FIDES_OK;
}

/* ---- P1d Task 13: the loop_step data hook (contract P1d-14, §2.8; P1d-D23) ----------------- */

int fx_test_loop_step_set(fx_loop_step_fn fn, void *ctx)
{
    loop_step_fn = fn;                  /* NULL: off */
    loop_step_ctx = fn == NULL ? NULL : ctx;
    return FIDES_OK;                    /* nothing to refuse: any fn and ctx are valid */
}
