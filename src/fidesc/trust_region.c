/* trust_region.c -- fides 0.8.2 trust_region.py and stepback.py (P1c; plan
 * docs/plans/2026-11-19-p1c-steps.md, contract docs/plans/2026-11-19-p1c-interfaces-start.md
 * §2.9, §2.10). Sections are appended in task order (Tasks 9-10). */
#include <math.h>
#include <stdlib.h>

#include "fidesc_internal.h"
#include "pyops.h"

/* ======================================================================= */
/* P1c Task 9 -- the candidate list, stepback_reflect, stepback_truncate   */
/* (contract §2.9)                                                         */
/* ======================================================================= */

struct fx_tr_result {
    int n, count, cap, chosen;
    unsigned path;                      /* FX_TR_P_* */
    fx_trs **steps;                     /* owned, creation order (P1c-6) */
    fx_tr_ctx *ctx;                     /* owned when fx_trust_region made it */
};

fx_tr_result *fx_tr_result_new(int n, int *status)
{
    fx_tr_result *r;

    if (n < 1 || n > 46340) {               /* C-only, as fx_tr_ctx_new (decision H3) */
        *status = FIDES_ERR_UNSUPPORTED;
        return NULL;
    }
    r = calloc(1, sizeof *r);
    if (r) {
        r->n = n;
        r->cap = 2 * n + 2;
        r->chosen = -1;
        r->steps = malloc(sizeof(fx_trs *) * (size_t) r->cap);
    }
    if (!r || !r->steps) {
        free(r);
        *status = FIDES_ERR_NOMEM;
        return NULL;
    }
    *status = FIDES_OK;
    return r;
}

void fx_tr_result_free(fx_tr_result *r)
{
    int i;

    if (!r)
        return;
    for (i = 0; i < r->count; i++)
        fx_trs_free(r->steps[i]);
    free(r->steps);
    fx_tr_ctx_free(r->ctx);
    free(r);
}

int fx_tr_result_count(const fx_tr_result *r)
{
    return r->count;
}

const fx_trs *fx_tr_result_step(const fx_tr_result *r, int i)
{
    return (i >= 0 && i < r->count) ? r->steps[i] : NULL;
}

int fx_tr_result_chosen(const fx_tr_result *r)
{
    return r->chosen;
}

unsigned fx_tr_result_path(const fx_tr_result *r)
{
    return r->path;
}

const fx_tr_ctx *fx_tr_result_ctx(const fx_tr_result *r)
{
    return r->ctx;
}

int fx_tr_result_n(const fx_tr_result *r)
{
    return r->n;
}

/* Calculate st and append it (steps.append); st is freed on any error. */
static int fx_tr_calc_push(fx_tr_result *r, const fx_tr_ctx *c, fx_trs *st)
{
    int rc = fx_trs_calculate(st, c);
    fx_trs **grown;

    if (rc != FIDES_OK) {
        fx_trs_free(st);
        return rc;
    }
    if (r->count == r->cap) {
        grown = realloc(r->steps, sizeof(fx_trs *) * (size_t) (2 * r->cap));
        if (!grown) {
            fx_trs_free(st);
            return FIDES_ERR_NOMEM;
        }
        r->steps = grown;
        r->cap *= 2;
    }
    r->steps[r->count++] = st;
    return FIDES_OK;
}

int fx_stepback_reflect(fx_tr_result *r, const fx_tr_ctx *c, const fx_trs *tr_step)
{
    int st, rc, i, neg;
    fx_trs *rtr;

    if (!r || !c || r->n != fx_tr_ctx_n(c))                     /* C-only */
        return FIDES_ERR_VALUE;
    rtr = fx_trs_reflected_new(c, tr_step, &st);               /* sb:95-97 */
    if (!rtr)
        return st;
    rc = fx_tr_calc_push(r, c, rtr);                            /* sb:98-99 */
    if (rc != FIDES_OK)
        return rc;
    for (i = 0; i < r->n - 1; i++) {                            /* sb:100, len(x) - 1 */
        if (fx_trs_alpha_of(rtr) == 1.0) {                      /* sb:101-102 */
            r->path |= FX_TR_P_RFL_ALPHA1;
            return FIDES_OK;
        }
        rc = fx_is_negligible_bounce(rtr, &neg);                /* only when alpha != 1.0 */
        if (rc != FIDES_OK)
            return rc;
        if (neg) {
            r->path |= FX_TR_P_RFL_BOUNCE;
            return FIDES_OK;
        }
        rtr = fx_trs_reflected_new(c, rtr, &st);                /* sb:104-107 */
        if (!rtr)
            return st;
        rc = fx_tr_calc_push(r, c, rtr);                        /* sb:108-109 */
        if (rc != FIDES_OK)
            return rc;
    }
    r->path |= FX_TR_P_RFL_MAXN;
    return FIDES_OK;
}

int fx_stepback_truncate(fx_tr_result *r, const fx_tr_ctx *c, const fx_trs *tr_step)
{
    int st, rc;
    fx_trs *rtt;

    if (!r || !c || r->n != fx_tr_ctx_n(c))                     /* C-only */
        return FIDES_ERR_VALUE;
    rtt = fx_trs_truncated_new(c, tr_step, &st);               /* sb:155-157 */
    if (!rtt)
        return st;
    rc = fx_tr_calc_push(r, c, rtt);                            /* sb:158-159 */
    if (rc != FIDES_OK)
        return rc;
    while (fx_trs_k_of(rtt) > 0) {                              /* sb:160 */
        if (fx_trs_alpha_of(rtt) == 1.0) {                      /* sb:161-162 */
            r->path |= FX_TR_P_TRN_ALPHA1;
            return FIDES_OK;
        }
        rtt = fx_trs_truncated_new(c, rtt, &st);                /* sb:163-165 */
        if (!rtt)
            return st;
        rc = fx_tr_calc_push(r, c, rtt);                        /* sb:166-167 */
        if (rc != FIDES_OK)
            return rc;
    }
    r->path |= FX_TR_P_TRN_EMPTY;
    return FIDES_OK;
}

/* ======================================================================= */
/* P1c Task 10 -- trust_region (contract §2.10)                              */
/* ======================================================================= */

int fx_trust_region(int n, const double *x, const double *g, int hlayout, const double *hess,
                    const double *d, double delta, const double *dv, double theta,
                    const double *lb, const double *ub, int subspace_dim, int stepback,
                    int has_sgnorm0, double sgnorm0, fx_tr_result *r)
{
    double *sg, *a, *gd, *q;
    fx_tr_ctx *c;
    fx_trs *tr, *s;
    int st, rc = FIDES_OK, i, ties;

    if (!r || r->count || r->ctx || r->n != n)
        return FIDES_ERR_VALUE;
    if (subspace_dim < FIDES_SUBSPACE_2D || subspace_dim > FIDES_SUBSPACE_SCG
        || stepback < FIDES_STEPBACK_REFLECT_SINGLE || stepback > FIDES_STEPBACK_REFINE)
        return FIDES_ERR_VALUE;
    sg = malloc(sizeof(double) * (size_t) n);
    a = malloc(sizeof(double) * (size_t) n);
    gd = malloc(sizeof(double) * (size_t) n);
    if (!sg || !a || !gd) {
        free(sg);
        free(a);
        free(gd);
        return FIDES_ERR_NOMEM;
    }
    fx_sp_diag_matvec(n, d, g, sg);                             /* tr:84 */
    for (i = 0; i < n; i++)                                     /* tr:86 */
        a[i] = fabs(g[i]);
    fx_np_binop_vv(FX_OP_MUL, n, a, dv, gd);
    for (i = 0; i < n; i++)             /* csc_matrix stores gd[i] iff != 0 (a NaN is stored); */
        if (gd[i] == 0)                 /* .diagonal() reads +0.0 where nothing is stored */
            gd[i] = 0.0;
    c = fx_tr_ctx_new(n, x, sg, hlayout, hess, d, gd, delta, theta, ub, lb, has_sgnorm0,
                      sgnorm0, &st);
    free(sg);
    free(a);
    free(gd);
    if (!c)
        return st;
    r->ctx = c;
    if (subspace_dim == FIDES_SUBSPACE_2D)                      /* tr:88-95 */
        tr = fx_trs_2d_new(c, &st);
    else if (subspace_dim == FIDES_SUBSPACE_FULL)
        tr = fx_trs_full_new(c, &st);
    else
        tr = fx_trs_cgs_new(c, &st);
    if (!tr)
        return st;
    rc = fx_tr_calc_push(r, c, tr);                             /* tr:96, :102 */
    if (rc != FIDES_OK)
        return rc;
    if (fx_trs_alpha_of(tr) < 1.0 && n > 1) {                   /* tr:103 */
        r->path |= FX_TR_P_STEPBACK;
        s = fx_trs_gradient_new(c, &st);                        /* tr:104-108 */
        if (!s)
            return st;
        if ((rc = fx_tr_calc_push(r, c, s)) != FIDES_OK)
            return rc;
        if (stepback == FIDES_STEPBACK_REFLECT_SINGLE) {        /* tr:109-114 */
            s = fx_trs_reflected_new(c, tr, &st);
            if (!s)
                return st;
            if ((rc = fx_tr_calc_push(r, c, s)) != FIDES_OK)
                return rc;
        }
        if (stepback == FIDES_STEPBACK_REFLECT || stepback == FIDES_STEPBACK_MIXED)
            if ((rc = fx_stepback_reflect(r, c, tr)) != FIDES_OK)   /* tr:116-133 */
                return rc;
        if (stepback == FIDES_STEPBACK_TRUNCATE || stepback == FIDES_STEPBACK_MIXED)
            if ((rc = fx_stepback_truncate(r, c, tr)) != FIDES_OK)  /* tr:135-152 */
                return rc;
        if (stepback == FIDES_STEPBACK_REFINE) {                /* tr:154-162 */
            if (fx_trs_k_of(tr) > 1) {
                s = fx_trs_refined_new(c, tr, &st);
                if (!s)
                    return st;
                if ((rc = fx_tr_calc_push(r, c, s)) != FIDES_OK)
                    return rc;
            } else {
                r->path |= FX_TR_P_REFINE_K1;
            }
        }
    }
    q = malloc(sizeof(double) * (size_t) r->count);             /* tr:180 */
    if (!q)
        return FIDES_ERR_NOMEM;
    for (i = 0; i < r->count; i++)
        q[i] = fx_trs_qpval_of(r->steps[i]);
    r->chosen = fx_np_argmin(r->count, q, 1);                   /* tr:181 */
    if (isnan(q[r->chosen])) {
        r->path |= FX_TR_P_SEL_NAN;
    } else {
        for (i = 0, ties = 0; i < r->count; i++)
            ties += q[i] == q[r->chosen];
        if (ties >= 2)
            r->path |= FX_TR_P_SEL_TIE;
    }
    free(q);
    return FIDES_OK;
}
