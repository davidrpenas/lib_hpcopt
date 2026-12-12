/* steps.c -- fides 0.8.2 steps.py (P1c; plan docs/plans/2026-11-19-p1c-steps.md, contract
 * docs/plans/2026-11-19-p1c-interfaces-start.md, cited as interfaces.md). Each function
 * names the fides lines it reproduces; the routing of every expression is §3 of the
 * contract. Sections are appended in task order (Tasks 6-10). */
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "fidesc_internal.h"
#include "pyops.h"

/* ======================================================================= */
/* P1c Task 6 -- the step core (contract §2.5, §2.6)                         */
/* ======================================================================= */

struct fx_tr_ctx {
    int n;
    const double *x, *ub, *lb;          /* the caller's arrays (st:144, :160-161) */
    double *sg, *d, *gd, *shess;        /* copies; shess n x n, F order (P1c-4) */
    double delta, theta;
    int has_sgnorm0;                    /* P1c-17 */
    double sgnorm0;
};

enum { FX_SC_NONE = 0, FX_SC_EMPTY2D = 1, FX_SC_VEC = 2 };   /* None, np.empty((0, 0)), (k,) */

struct fx_trs {
    const fx_tr_ctx *ctx;
    int type, n;
    unsigned path;                      /* FX_TRS_P_* */
    const double *x;                    /* ctx->x, or x_own (trr, trt: st:572, :619) */
    double *x_own;
    double *s, *ss, *og_s, *og_ss;      /* n each; NULL is fides' None */
    double *br, *s0, *ss0;              /* n each */
    double *sc, *og_sc, *guess;         /* *_len values each, shape FX_SC_* */
    int sc_shape, og_sc_shape, guess_shape, sc_len, og_sc_len, guess_len;
    int guess_is_sc;                    /* RefinedStep: sc = self.guess (st:714, P1c-18) */
    double minbr, alpha, qpval, qpval0, sgnorm0;
    int *iminbr, niminbr;               /* st:238, ascending */
    int *refl, nrefl, *trunc, ntrunc;   /* sets in insertion order (P1c-21) */
    double *sub_buf;                    /* storage the subspace lives in (owned) */
    fx_subspace subspace;               /* k == -1: None */
    double *chess, *cg;                 /* k x k (C order), k; NULL is None */
    int posdef, newton;                 /* -1: attribute absent */
    double *sslb, *ssub;                /* RefinedStep only (n each) */
};

static double *fx_dnew(long n)
{
    return malloc(sizeof(double) * (size_t) (n > 0 ? n : 1));
}

static double *fx_ddup(long n, const double *a)
{
    double *p = fx_dnew(n);

    if (p && n > 0)
        memcpy(p, a, sizeof(double) * (size_t) n);
    return p;
}

static double *fx_dzeros(long n)        /* np.zeros: all bits zero is +0.0 */
{
    return calloc((size_t) (n > 0 ? n : 1), sizeof(double));
}

/* static inline: Tasks 9 and 10 are its first callers (an unused static function is a
 * -Wunused-function warning; an unused static inline one is not). */
static inline int *fx_idup(int n, const int *a)
{
    int *p = malloc(sizeof(int) * (size_t) (n > 0 ? n : 1));

    if (p && n > 0)
        memcpy(p, a, sizeof(int) * (size_t) n);
    return p;
}

const char *fx_trs_type_name(int type)
{
    static const char *const names[] = {NULL, "nd", "2d", "cgs", "trr", "trt", "g", "ref"};

    return (type >= FX_TRS_ND && type <= FX_TRS_REF) ? names[type] : NULL;
}

void fx_tr_ctx_free(fx_tr_ctx *c)
{
    if (!c)
        return;
    free(c->sg);
    free(c->d);
    free(c->gd);
    free(c->shess);
    free(c);
}

fx_tr_ctx *fx_tr_ctx_new(int n, const double *x, const double *sg, int hlayout,
                         const double *hess, const double *d, const double *gd, double delta,
                         double theta, const double *ub, const double *lb, int has_sgnorm0,
                         double sgnorm0, int *status)
{
    fx_tr_ctx *c;
    int st;

    if (n < 1 || n > 46340) {               /* C-only: n * n fits in int */
        *status = FIDES_ERR_UNSUPPORTED;
        return NULL;
    }
    if (hlayout != FX_ROW && hlayout != FX_COL) {
        *status = FIDES_ERR_VALUE;
        return NULL;
    }
    c = calloc(1, sizeof *c);
    if (!c) {
        *status = FIDES_ERR_NOMEM;
        return NULL;
    }
    c->n = n;
    c->x = x;
    c->ub = ub;
    c->lb = lb;
    c->delta = delta;
    c->theta = theta;
    c->has_sgnorm0 = has_sgnorm0;
    c->sgnorm0 = sgnorm0;
    c->sg = fx_ddup(n, sg);
    c->d = fx_ddup(n, d);
    c->gd = fx_ddup(n, gd);
    c->shess = fx_dnew((long) n * n);
    if (!c->sg || !c->d || !c->gd || !c->shess) {
        fx_tr_ctx_free(c);
        *status = FIDES_ERR_NOMEM;
        return NULL;
    }
    st = fx_shess(n, hlayout, hess, d, gd, sg, c->shess);     /* st:171-180 */
    if (st != FIDES_OK) {
        fx_tr_ctx_free(c);
        *status = st;
        return NULL;
    }
    *status = FIDES_OK;
    return c;
}

int fx_tr_ctx_shess(const fx_tr_ctx *c, double *out)
{
    memcpy(out, c->shess, sizeof(double) * (size_t) c->n * (size_t) c->n);
    return FIDES_OK;
}

void fx_normalize(int n, double *v, int inc, double *work, int *divided)
{
    double nv = fx_np_norm(n, v, inc, work);                  /* st:31 */

    if (divided)
        *divided = nv > 0;
    if (nv > 0)                                               /* st:32-33 */
        fx_np_binop_vs(FX_OP_DIV, n, v, inc, nv, v);
}

void fx_trs_free(fx_trs *st)
{
    if (!st)
        return;
    free(st->x_own);
    free(st->s);
    free(st->ss);
    free(st->og_s);
    free(st->og_ss);
    free(st->br);
    free(st->s0);
    free(st->ss0);
    free(st->sc);
    free(st->og_sc);
    free(st->guess);
    free(st->iminbr);
    free(st->refl);
    free(st->trunc);
    free(st->sub_buf);
    free(st->chess);
    free(st->cg);
    free(st->sslb);
    free(st->ssub);
    free(st);
}

/* Step.__init__ (st:144-191) for one candidate of context c. */
static fx_trs *fx_trs_base_new(const fx_tr_ctx *c, int type, int *status)
{
    int n = c->n, i;
    fx_trs *st = calloc(1, sizeof *st);

    if (!st) {
        *status = FIDES_ERR_NOMEM;
        return NULL;
    }
    st->ctx = c;
    st->type = type;
    st->n = n;
    st->x = c->x;
    st->br = fx_dnew(n);
    st->s0 = fx_dzeros(n);                                    /* st:186 */
    st->ss0 = fx_dzeros(n);                                   /* st:187 */
    st->iminbr = malloc(sizeof(int) * (size_t) n);
    if (!st->br || !st->s0 || !st->ss0 || !st->iminbr) {
        fx_trs_free(st);
        *status = FIDES_ERR_NOMEM;
        return NULL;
    }
    for (i = 0; i < n; i++)
        st->br[i] = 1.0;                                      /* st:163 */
    st->minbr = 1.0;                                          /* st:164 */
    st->alpha = 1.0;                                          /* st:165 */
    st->qpval = 0.0;                                          /* st:168 */
    st->subspace.k = -1;                                      /* st:184 */
    st->posdef = st->newton = -1;
    *status = FIDES_OK;
    return st;
}

/* Take ownership of buf and make (n x k, layout, colinc, a) the step's subspace. */
static void fx_trs_set_subspace(fx_trs *st, double *buf, int k, int layout, int colinc,
                                const double *a)
{
    if (st->sub_buf != buf)
        free(st->sub_buf);
    st->sub_buf = buf;
    st->subspace.n = st->n;
    st->subspace.k = k;
    st->subspace.layout = layout;
    st->subspace.colinc = colinc;
    st->subspace.a = a;
}

/* Element (i, j) of a step's subspace, whatever its geometry (first callers: Tasks 9 and
 * 10, hence static inline as fx_idup). */
static inline double fx_trs_sub_at(const fx_subspace *s, int i, int j)
{
    if (s->k == 1)
        return s->a[(long) i * s->colinc];
    return s->layout == FX_ROW ? s->a[(long) i * s->k + j] : s->a[(long) j * s->n + i];
}

/* Step.step_back (st:211-246). */
static int fx_trs_step_back(fx_trs *st)
{
    const fx_tr_ctx *c = st->ctx;
    int n = st->n, i, m = 0, *nz = malloc(sizeof(int) * (size_t) n);
    double t, *g = fx_dnew(6L * n), *og_s, *og_ss, *og_sc;

    og_s = fx_ddup(n, st->s);                                  /* st:217-219 */
    og_ss = fx_ddup(n, st->ss);
    og_sc = fx_ddup(st->sc_len, st->sc);
    if (!nz || !g || !og_s || !og_ss || !og_sc) {
        free(nz);
        free(g);
        free(og_s);
        free(og_ss);
        free(og_sc);
        return FIDES_ERR_NOMEM;
    }
    free(st->og_s);
    free(st->og_ss);
    free(st->og_sc);
    st->og_s = og_s;
    st->og_ss = og_ss;
    st->og_sc = og_sc;
    st->og_sc_len = st->sc_len;
    st->og_sc_shape = st->sc_shape;
    for (i = 0; i < n; i++) {
        if (fabs(st->s[i]) > 0)                                /* st:221 (NaN: false) */
            nz[m++] = i;
        st->br[i] = INFINITY;                                  /* st:222 */
    }
    if (m > 0) {                                               /* st:223-236 */
        double *ug = g, *xg = g + m, *sgt = g + 2L * m, *lg = g + 3L * m;
        double *r0 = g + 4L * m, *r1 = g + 5L * m;
        int k;

        for (k = 0; k < m; k++) {
            ug[k] = c->ub[nz[k]];
            xg[k] = st->x[nz[k]];
            sgt[k] = st->s[nz[k]];
            lg[k] = c->lb[nz[k]];
        }
        fx_np_binop_vv(FX_OP_SUB, m, ug, xg, r0);
        fx_np_binop_vv(FX_OP_DIV, m, r0, sgt, r0);
        fx_np_binop_vv(FX_OP_SUB, m, lg, xg, r1);
        fx_np_binop_vv(FX_OP_DIV, m, r1, sgt, r1);
        fx_np_max_axis0_2(m, r0, r1, r0);
        for (k = 0; k < m; k++)
            st->br[nz[k]] = r0[k];
    } else {
        st->path |= FX_TRS_P_NO_NONZERO;
    }
    st->minbr = fx_np_min_reduce(n, st->br, 1);               /* st:237 */
    st->niminbr = 0;
    for (i = 0; i < n; i++)                                    /* st:238 */
        if (st->br[i] == st->minbr)
            st->iminbr[st->niminbr++] = i;
    t = c->theta * st->minbr;                                  /* st:242 */
    st->alpha = fx_py_max2(0.0, fx_py_min2(1.0, t));
    st->path |= !(t < 1.0) ? FX_TRS_P_ALPHA1 : (!(t > 0.0) ? FX_TRS_P_ALPHA0 : FX_TRS_P_ALPHA_MID);
    fx_np_binop_vs(FX_OP_MUL, n, st->s, 1, st->alpha, st->s);            /* st:244 */
    fx_np_binop_vs(FX_OP_MUL, st->sc_len, st->sc, 1, st->alpha, st->sc); /* st:245 */
    fx_np_binop_vs(FX_OP_MUL, n, st->ss, 1, st->alpha, st->ss);          /* st:246 */
    free(nz);
    free(g);
    return FIDES_OK;
}

/* Step.reduce_to_subspace (st:248-256). */
static int fx_trs_reduce(fx_trs *st)
{
    const fx_tr_ctx *c = st->ctx;
    int n = st->n, k = st->subspace.k, rc;
    double *chess = fx_dnew((long) k * k), *cg = fx_dnew(k), *y = fx_dnew(n);

    if (!chess || !cg || !y) {
        free(chess);
        free(cg);
        free(y);
        return FIDES_ERR_NOMEM;
    }
    rc = fx_np_subspace_chess(&st->subspace, c->shess, chess);           /* st:253 */
    if (rc != FIDES_OK) {
        free(chess);
        free(cg);
        free(y);
        return rc;
    }
    fx_np_matvec(FX_COL, n, n, c->shess, st->ss0, 1, y);                 /* st:256 */
    fx_np_binop_vv(FX_OP_ADD, n, y, c->sg, y);
    fx_np_subspace_tdot(&st->subspace, y, cg);
    free(y);
    free(st->chess);
    free(st->cg);
    st->chess = chess;
    st->cg = cg;
    return FIDES_OK;
}

/* Replace sc by a fresh array of len values (contents set by the caller). */
static int fx_trs_new_sc(fx_trs *st, int shape, int len)
{
    double *sc = fx_dnew(len);

    if (!sc)
        return FIDES_ERR_NOMEM;
    free(st->sc);
    st->sc = sc;
    st->sc_shape = shape;
    st->sc_len = len;
    return FIDES_OK;
}

/* Fresh ss and s (n each) if they are None. */
static int fx_trs_ensure_s(fx_trs *st)
{
    if (!st->ss)
        st->ss = fx_dnew(st->n);
    if (!st->s)
        st->s = fx_dnew(st->n);
    return (st->ss && st->s) ? FIDES_OK : FIDES_ERR_NOMEM;
}

/* Step.compute_step (st:258-282). */
static int fx_trs_compute_step(fx_trs *st)
{
    const fx_tr_ctx *c = st->ctx;
    int n = st->n, k = st->subspace.k, rc, i, type;
    double dl, tau;

    if (fx_trs_ensure_s(st) != FIDES_OK)
        return FIDES_ERR_NOMEM;
    if (k == 0) {                                               /* st:263-267 */
        st->path |= FX_TRS_P_K0;
        if (fx_trs_new_sc(st, FX_SC_EMPTY2D, 0) != FIDES_OK)
            return FIDES_ERR_NOMEM;
        for (i = 0; i < n; i++)
            st->ss[i] = st->s[i] = 0.0;
        return FIDES_OK;
    }
    if (fx_trs_new_sc(st, FX_SC_VEC, k) != FIDES_OK)
        return FIDES_ERR_NOMEM;
    if (k > 1) {                                                /* st:268-276 */
        st->path |= FX_TRS_P_KN;
        dl = sqrt(fx_py_max2(c->delta * c->delta - fx_pow2(fx_np_norm(n, st->ss0, 1, NULL)), 0.0));
        rc = fx_solve_nd_trust_region_subproblem(k, st->chess, st->cg, dl, st->sc, &type, NULL);
    } else {                                                    /* st:278-280 */
        st->path |= FX_TRS_P_K1;
        rc = fx_solve_1d_trust_region_subproblem(FX_COL, n, c->shess, c->sg, st->subspace.a,
                                                 st->subspace.colinc, c->delta, st->ss0, &tau,
                                                 NULL);
        if (rc == FIDES_OK)
            st->sc[0] = tau;
    }
    if (rc != FIDES_OK)
        return rc;
    rc = fx_np_subspace_dot(&st->subspace, st->sc, st->ss);    /* st:281 */
    if (rc != FIDES_OK)
        return rc;
    fx_sp_diag_matvec(n, c->d, st->ss, st->s);                  /* st:282 */
    return FIDES_OK;
}

/* qpval = quadratic_form(shess, sg, ss + ss0) (st:292, :444). */
static int fx_trs_set_qpval(fx_trs *st)
{
    int n = st->n, rc;
    double *t = fx_dnew(n);

    if (!t)
        return FIDES_ERR_NOMEM;
    fx_np_binop_vv(FX_OP_ADD, n, st->ss, st->ss0, t);
    rc = fx_quadratic_form(FX_COL, n, st->ctx->shess, st->ctx->sg, t, &st->qpval);
    free(t);
    return rc;
}

/* Step.calculate (st:284-292). */
static int fx_trs_step_calculate(fx_trs *st)
{
    int rc;

    if (st->subspace.k < 0)            /* fides: AttributeError on None.T (unreachable) */
        return FIDES_ERR_VALUE;
    rc = fx_trs_reduce(st);

    if (rc == FIDES_OK)
        rc = fx_trs_compute_step(st);
    if (rc == FIDES_OK)
        rc = fx_trs_step_back(st);
    if (rc == FIDES_OK)
        rc = fx_trs_set_qpval(st);
    return rc;
}

int fx_trs_calculate(fx_trs *st, const fx_tr_ctx *c)
{
    if (!st || st->ctx != c)
        return FIDES_ERR_VALUE;
    switch (st->type) {
    case FX_TRS_ND:
    case FX_TRS_2D:
    case FX_TRS_G:
    case FX_TRS_TRR:
    case FX_TRS_TRT:
        return fx_trs_step_calculate(st);
    case FX_TRS_CGS:
        return fx_trs_cg_calculate(st);
    case FX_TRS_REF:
        return fx_trs_ref_calculate(st);
    default:
        return FIDES_ERR_VALUE;
    }
}

/* TRStepFull.__init__ (st:303-309). */
fx_trs *fx_trs_full_new(const fx_tr_ctx *c, int *status)
{
    int n = c->n, i;
    fx_trs *st = fx_trs_base_new(c, FX_TRS_ND, status);
    double *eye;

    if (!st)
        return NULL;
    eye = fx_dzeros((long) n * n);
    if (!eye) {
        fx_trs_free(st);
        *status = FIDES_ERR_NOMEM;
        return NULL;
    }
    for (i = 0; i < n; i++)
        eye[(long) i * n + i] = 1.0;                            /* st:309 np.eye, C */
    fx_trs_set_subspace(st, eye, n, FX_ROW, 1, eye);
    return st;
}

/* GradientStep.__init__ (st:643-651). */
fx_trs *fx_trs_gradient_new(const fx_tr_ctx *c, int *status)
{
    int n = c->n, div;
    fx_trs *st = fx_trs_base_new(c, FX_TRS_G, status);
    double *sgr;

    if (!st)
        return NULL;
    sgr = fx_ddup(n, c->sg);                                    /* st:649 */
    if (!sgr) {
        fx_trs_free(st);
        *status = FIDES_ERR_NOMEM;
        return NULL;
    }
    fx_normalize(n, sgr, 1, NULL, &div);                        /* st:650 */
    if (!div)
        st->path |= FX_TRS_P_NORMALIZE_SKIP;
    fx_trs_set_subspace(st, sgr, 1, FX_ROW, 1, sgr);            /* st:651 */
    return st;
}

/* ---- accessors (P1c-5, §2.6) ---------------------------------------------------------- */

enum { FX_V_ABSENT, FX_V_NONE, FX_V_SCALAR, FX_V_ARRAY };

typedef struct fx_view {
    int kind, rows, cols, layout, colinc;  /* cols -1: a vector; layout -1: none */
    const double *v;
    long count, inc;                       /* values to copy, element stride of v */
    double scalar;
} fx_view;

static fx_view fx_vec_view(const double *v, int n)
{
    fx_view w = {FX_V_ARRAY, n, -1, -1, 1, v, n, 1, 0.0};

    if (!v)
        w.kind = FX_V_NONE;
    return w;
}

static fx_view fx_sc_view(const double *v, int shape, int len)
{
    fx_view w = {FX_V_ARRAY, len, -1, -1, 1, v, len, 1, 0.0};

    if (shape == FX_SC_NONE)
        w.kind = FX_V_NONE;
    else if (shape == FX_SC_EMPTY2D) {
        w.rows = w.cols = 0;
        w.layout = FX_ROW;
    }
    return w;
}

static fx_view fx_scalar_view(double x)
{
    fx_view w = {FX_V_SCALAR, 0, 0, -1, 1, NULL, 1, 1, x};

    return w;
}

static fx_view fx_trs_view(const fx_trs *st, const char *name)
{
    const fx_tr_ctx *c = st->ctx;
    int n = st->n, k = st->subspace.k, ref = st->type == FX_TRS_REF;
    fx_view absent = {FX_V_ABSENT, 0, 0, -1, 1, NULL, 0, 1, 0.0};
    fx_view w;

    if (!strcmp(name, "x"))
        return fx_vec_view(st->x, n);
    if (!strcmp(name, "s"))
        return fx_vec_view(st->s, n);
    if (!strcmp(name, "ss"))
        return fx_vec_view(st->ss, n);
    if (!strcmp(name, "og_s"))
        return fx_vec_view(st->og_s, n);
    if (!strcmp(name, "og_ss"))
        return fx_vec_view(st->og_ss, n);
    if (!strcmp(name, "sg"))
        return fx_vec_view(c->sg, n);
    if (!strcmp(name, "s0"))
        return fx_vec_view(st->s0, n);
    if (!strcmp(name, "ss0"))
        return fx_vec_view(st->ss0, n);
    if (!strcmp(name, "br"))
        return fx_vec_view(st->br, n);
    if (!strcmp(name, "sc"))
        return fx_sc_view(st->sc, st->sc_shape, st->sc_len);
    if (!strcmp(name, "og_sc"))
        return fx_sc_view(st->og_sc, st->og_sc_shape, st->og_sc_len);
    if (!strcmp(name, "cg"))
        return fx_vec_view(st->cg, k < 0 ? 0 : k);
    if (!strcmp(name, "chess")) {
        if (!st->chess)
            return fx_vec_view(NULL, 0);
        w = fx_vec_view(st->chess, k);
        w.cols = k;
        w.layout = FX_ROW;
        w.count = (long) k * k;
        return w;
    }
    if (!strcmp(name, "subspace")) {
        if (k < 0)
            return fx_vec_view(NULL, 0);
        w = fx_vec_view(st->subspace.a, n);
        w.kind = FX_V_ARRAY;
        w.cols = k;
        w.count = (long) n * k;
        if (k == 1) {
            w.inc = st->subspace.colinc;
            w.colinc = st->subspace.colinc;
            w.layout = w.colinc == 1 ? FX_ROW : -1;
        } else {
            w.layout = k == 0 ? FX_ROW : st->subspace.layout;
        }
        return w;
    }
    if (!strcmp(name, "qpval"))
        return fx_scalar_view(st->qpval);
    if (!strcmp(name, "alpha"))
        return fx_scalar_view(st->alpha);
    if (!strcmp(name, "theta"))
        return fx_scalar_view(c->theta);
    if (!strcmp(name, "delta"))
        return fx_scalar_view(c->delta);
    if (!strcmp(name, "minbr"))
        return fx_scalar_view(st->minbr);
    if (!strcmp(name, "sgnorm0"))
        return st->type == FX_TRS_CGS ? fx_scalar_view(st->sgnorm0) : absent;
    if (!strcmp(name, "qpval0"))
        return ref ? fx_scalar_view(st->qpval0) : absent;
    if (!strcmp(name, "sslb"))
        return ref ? fx_vec_view(st->sslb, n) : absent;
    if (!strcmp(name, "ssub"))
        return ref ? fx_vec_view(st->ssub, n) : absent;
    if (!strcmp(name, "guess")) {
        if (!ref)
            return absent;
        return st->guess_is_sc ? fx_sc_view(st->sc, st->sc_shape, st->sc_len)
                               : fx_sc_view(st->guess, st->guess_shape, st->guess_len);
    }
    return absent;
}

int fx_trs_get_d(const fx_trs *st, const char *name, double *out, int cap, int *rows,
                 int *cols, int *layout, int *colinc)
{
    fx_view w;
    long i, m;

    if (!st || !name)
        return FIDES_ERR_VALUE;
    w = fx_trs_view(st, name);
    if (w.kind == FX_V_ABSENT)
        return FIDES_ERR_VALUE;
    if (w.kind == FX_V_NONE) {
        *rows = *cols = -1;
        *layout = -1;
        *colinc = 1;
        return FIDES_OK;
    }
    *rows = w.rows;
    *cols = w.cols;
    *layout = w.layout;
    *colinc = w.colinc;
    if (w.kind == FX_V_SCALAR) {
        if (out && cap >= 1)
            out[0] = w.scalar;
        return FIDES_OK;
    }
    m = w.count < cap ? w.count : cap;
    if (out)
        for (i = 0; i < m; i++)
            out[i] = w.v[i * w.inc];
    return FIDES_OK;
}

int fx_trs_get_i(const fx_trs *st, const char *name, int *out, int cap, int *len)
{
    const int *v = NULL;
    int one, n = 1, i;

    if (!st || !name)
        return FIDES_ERR_VALUE;
    if (!strcmp(name, "type"))
        one = st->type;
    else if (!strcmp(name, "path"))
        one = (int) st->path;
    else if (!strcmp(name, "k"))
        one = st->subspace.k;
    else if (!strcmp(name, "posdef") && st->posdef >= 0)
        one = st->posdef;
    else if (!strcmp(name, "newton") && st->newton >= 0)
        one = st->newton;
    else if (!strcmp(name, "iminbr"))
        v = st->iminbr, n = st->niminbr;
    else if (!strcmp(name, "reflection_indices"))
        v = st->refl, n = st->nrefl;
    else if (!strcmp(name, "truncation_indices"))
        v = st->trunc, n = st->ntrunc;
    else
        return FIDES_ERR_VALUE;
    *len = n;
    if (!v)
        v = &one;
    for (i = 0; i < n && i < cap; i++)
        out[i] = v[i];
    return FIDES_OK;
}

/* ======================================================================= */
/* P1c Task 7 -- solve_newton and TRStep2D (contract §2.7)                   */
/* ======================================================================= */

int fx_solve_newton(int n, const double *shess, const double *sg, double *s, unsigned *path)
{
    static const int drivers[2] = {FX_LSTSQ_GELSD, FX_LSTSQ_GELSY};
    int i, k, rc;

    for (k = 0; k < 2; k++) {                                   /* st:56-63 */
        if (k == 1)
            *path |= FX_TRS_P_NEWTON_GELSY;
        rc = fx_sp_lstsq(drivers[k], FX_COL, n, shess, sg, s, NULL);
        if (rc == FIDES_OK) {
            for (i = 0; i < n; i++)
                s[i] = -s[i];                                   /* st:58 unary minus */
            return FIDES_OK;
        }
        if (rc != FIDES_ERR_LINALG)                             /* P1c-7 */
            return rc;
    }
    *path |= FX_TRS_P_NEWTON_GRAD;                              /* st:64-65 */
    for (i = 0; i < n; i++)
        s[i] = -sg[i];
    return FIDES_OK;
}

fx_trs *fx_trs_2d_new(const fx_tr_ctx *c, int *status)
{
    int n = c->n, i, j, rc, div, inc = 1;
    fx_trs *st = fx_trs_base_new(c, FX_TRS_2D, status);
    double *w = NULL, *v = NULL, *a = NULL, *snewt = NULL, *sgrad = NULL, *t = NULL;
    double *p = NULL, *buf, mn, mx, cdot;

    if (!st)
        return NULL;
    w = fx_dnew(2L * n);
    v = fx_dnew(2L * n * n);
    a = fx_dnew(n);
    sgrad = fx_dnew(n);
    t = fx_dnew(n);
    if (!w || !v || !a || !sgrad || !t) {
        rc = FIDES_ERR_NOMEM;
        goto fail;
    }
    rc = fx_np_eig(FX_COL, n, c->shess, w, v);                  /* st:326 */
    if (rc != FIDES_OK)
        goto fail;
    mn = fx_np_min_reduce(n, w, 2);                             /* st:327 np.min(np.real(e)) */
    for (i = 0; i < n; i++)
        a[i] = fx_cabs(w[2 * i], w[2 * i + 1]);                 /* np.abs(e); P1c-12 */
    mx = fx_np_max_reduce(n, a, 1);
    st->posdef = mn > (-0x1p-52) * mx;                          /* -np.spacing(1) * max */
    if (n == 1) {                                               /* st:329-334 */
        buf = fx_dnew(1);
        if (!buf) {
            rc = FIDES_ERR_NOMEM;
            goto fail;
        }
        buf[0] = 1.0;
        fx_trs_set_subspace(st, buf, 1, FX_ROW, 1, buf);
        st->path |= FX_TRS_P_N1;
        goto done;
    }
    st->newton = 0;                                             /* st:336 */
    if (st->posdef) {
        snewt = fx_dnew(n);
        if (!snewt) {
            rc = FIDES_ERR_NOMEM;
            goto fail;
        }
        rc = fx_solve_newton(n, c->shess, c->sg, snewt, &st->path);   /* st:339 */
        if (rc != FIDES_OK)
            goto fail;
        if (fx_np_norm(n, snewt, 1, NULL) < c->delta) {         /* st:341-346 case 0 */
            fx_normalize(n, snewt, 1, NULL, &div);
            if (!div)
                st->path |= FX_TRS_P_NORMALIZE_SKIP;
            st->newton = 1;
            st->path |= FX_TRS_P_CASE0;
            fx_trs_set_subspace(st, snewt, 1, FX_ROW, 1, snewt);
            snewt = NULL;
            goto done;
        }
        st->path |= FX_TRS_P_CASE1;                             /* st:349 */
        memcpy(sgrad, c->sg, sizeof(double) * (size_t) n);
    } else {
        st->path |= FX_TRS_P_CASE2;                             /* st:356-357 */
        j = fx_np_argmin(n, w, 2);
        snewt = v + 2L * j;                                     /* real parts, stride 2n */
        inc = 2 * n;
        for (i = 0; i < n; i++)
            t[i] = fx_np_sign_plus_eq0(c->sg[i]);
        fx_sp_diag_matvec(n, c->d, t, sgrad);
    }
    fx_normalize(n, snewt, inc, a, &div);                       /* st:359, a as work */
    if (!div)
        st->path |= FX_TRS_P_NORMALIZE_SKIP;
    p = fx_dnew((long) (n - 1) * inc + 1);                      /* s_newt * c, the view's extent */
    if (!p) {
        rc = FIDES_ERR_NOMEM;
        goto fail;
    }
    cdot = fx_np_dot(n, snewt, inc, sgrad, 1);                  /* st:360 s_newt.dot(s_grad) */
    fx_np_binop_vs(FX_OP_MUL, n, snewt, inc, cdot, p);          /* on the view (P1c-11) */
    for (i = 0; i < n; i++)
        t[i] = p[(long) i * inc];                               /* numpy's new contiguous array */
    fx_np_binop_vv(FX_OP_SUB, n, sgrad, t, sgrad);              /* s_grad - (...) (K17) */
    if (fx_np_norm(n, sgrad, 1, NULL) > 0x1p-52) {              /* st:362-364 */
        fx_normalize(n, sgrad, 1, NULL, &div);
        if (!div)
            st->path |= FX_TRS_P_NORMALIZE_SKIP;
        buf = fx_dnew(2L * n);
        if (!buf) {
            rc = FIDES_ERR_NOMEM;
            goto fail;
        }
        for (i = 0; i < n; i++) {
            buf[i] = snewt[(long) i * inc];                     /* column 0 (F order) */
            buf[n + i] = sgrad[i];                              /* column 1 */
        }
        fx_trs_set_subspace(st, buf, 2, FX_COL, 1, buf);
        if (inc == 1)
            free(snewt);
        snewt = NULL;
    } else {                                                    /* st:366-368 */
        st->path |= FX_TRS_P_PARALLEL;
        if (inc == 1) {
            fx_trs_set_subspace(st, snewt, 1, FX_ROW, 1, snewt);
        } else {
            fx_trs_set_subspace(st, v, 1, FX_ROW, inc, snewt);  /* P1c-18: the eig buffer */
            v = NULL;
        }
        snewt = NULL;
    }
done:
    free(w);
    free(v);
    free(a);
    free(sgrad);
    free(t);
    free(p);
    *status = FIDES_OK;
    return st;
fail:
    if (inc == 1)
        free(snewt);
    free(w);
    free(v);
    free(a);
    free(sgrad);
    free(t);
    free(p);
    fx_trs_free(st);
    *status = rc;
    return NULL;
}

/* ======================================================================= */
/* P1c Task 8 -- CGStep and TRStepSteihaug (contract §2.8)                 */
/* ======================================================================= */

fx_trs *fx_trs_cgs_new(const fx_tr_ctx *c, int *status)
{
    fx_trs *st = fx_trs_base_new(c, FX_TRS_CGS, status);

    if (!st)
        return NULL;
    st->sgnorm0 = c->has_sgnorm0 ? c->sgnorm0 : fx_sp_norm(c->n, c->sg);   /* st:405-407 */
    return st;
}

/* TRStepSteihaug.conj_grad (st:475-533) on the rescaled shs (n x n, F) and sgs; the step in
 * out (n). */
static int fx_cg_steihaug(fx_trs *st, const double *shs, const double *sgs, double eps,
                          double *out)
{
    const fx_tr_ctx *c = st->ctx;
    int n = st->n, i, it, maxiter = 2 * n + 10, rc = FIDES_OK;
    double *z = fx_dzeros(n), *r = fx_ddup(n, sgs), *d = fx_dnew(n), *bd = fx_dnew(n);
    double *zp = fx_dnew(n), *rp = fx_dnew(n), *tmp = fx_dnew(n);
    double cc, r2, alpha = 0.0, rp2, beta, tau;

    if (!z || !r || !d || !bd || !zp || !rp || !tmp) {
        rc = FIDES_ERR_NOMEM;
        goto out;
    }
    for (i = 0; i < n; i++)
        d[i] = -sgs[i];                                         /* st:478 */
    if (fx_np_norm(n, r, 1, NULL) <= eps) {                     /* st:481-482 */
        st->path |= FX_TRS_P_CG_INIT;
        memcpy(out, z, sizeof(double) * (size_t) n);
        goto out;
    }
    for (it = 0; it < maxiter; it++) {
        fx_np_matvec(FX_COL, n, n, shs, d, 1, bd);              /* st:492 */
        cc = fx_np_dot(n, d, 1, bd, 1);                         /* st:493 */
        if (!isfinite(cc)) {                                    /* st:494-499 */
            st->path |= FX_TRS_P_CG_CURV;
            memcpy(out, z, sizeof(double) * (size_t) n);
            goto out;
        }
        r2 = fx_np_dot(n, r, 1, r, 1);                          /* st:500 */
        if (cc > 0) {                                           /* st:501-503 */
            alpha = r2 / cc;
            fx_np_binop_sv(FX_OP_MUL, n, alpha, d, tmp);
            fx_np_binop_vv(FX_OP_ADD, n, z, tmp, zp);
        }
        if (cc <= 0 || fx_np_norm(n, zp, 1, NULL) >= c->delta) {   /* st:504-512 */
            st->path |= FX_TRS_P_CG_BOUNDARY;
            rc = fx_get_1d_trust_region_boundary_solution(FX_COL, n, shs, sgs, d, 1, z,
                                                          c->delta, &tau, NULL);
            if (rc != FIDES_OK)
                goto out;
            fx_np_binop_sv(FX_OP_MUL, n, tau, d, tmp);
            fx_np_binop_vv(FX_OP_ADD, n, z, tmp, out);
            goto out;
        }
        fx_np_binop_sv(FX_OP_MUL, n, alpha, bd, tmp);           /* st:513 */
        fx_np_binop_vv(FX_OP_ADD, n, r, tmp, rp);
        rp2 = fx_np_dot(n, rp, 1, rp, 1);                       /* st:514 */
        if (!isfinite(rp2)) {                                   /* st:515-520 */
            st->path |= FX_TRS_P_CG_RESID;
            memcpy(out, zp, sizeof(double) * (size_t) n);
            goto out;
        }
        if (sqrt(rp2) < eps) {                                  /* st:521-522 */
            st->path |= FX_TRS_P_CG_CONV;
            memcpy(out, zp, sizeof(double) * (size_t) n);
            goto out;
        }
        beta = rp2 / r2;                                        /* st:523 */
        for (i = 0; i < n; i++)
            rp[i] = -rp[i];                                     /* st:525 -rp ... */
        fx_np_binop_sv(FX_OP_MUL, n, beta, d, tmp);             /* ... beta * d */
        fx_np_binop_vv(FX_OP_ADD, n, rp, tmp, d);
        for (i = 0; i < n; i++)
            rp[i] = -rp[i];                                     /* rp itself is unchanged */
        memcpy(z, zp, sizeof(double) * (size_t) n);             /* st:526 */
        memcpy(r, rp, sizeof(double) * (size_t) n);             /* st:527 */
    }
    st->path |= FX_TRS_P_CG_MAXITER;                            /* st:529-533 */
    memcpy(out, z, sizeof(double) * (size_t) n);
out:
    free(z);
    free(r);
    free(d);
    free(bd);
    free(zp);
    free(rp);
    free(tmp);
    return rc;
}

/* CGStep.calculate (st:409-444). */
int fx_trs_cg_calculate(fx_trs *st)
{
    const fx_tr_ctx *c = st->ctx;
    int n = st->n, rc, i;
    double *a = fx_dnew(n), *sgs = fx_dnew(n), *shs = fx_dnew((long) n * n), *ss = fx_dnew(n);
    double *sub = NULL, scale, nsg, eta = 0.5, t, eps, nss;

    if (!a || !sgs || !shs || !ss) {
        rc = FIDES_ERR_NOMEM;
        goto out;
    }
    for (i = 0; i < n; i++)
        a[i] = fabs(c->sg[i]);
    scale = fx_np_frexp_scale(fx_np_max_reduce(n, a, 1));      /* st:415 */
    fx_np_binop_vs(FX_OP_DIV, n, c->sg, 1, scale, sgs);         /* st:416 self.sg / scale */
    nsg = fx_np_norm(n, sgs, 1, NULL);
    t = scale * nsg;                                            /* st:426 */
    if (0 < t && t < st->sgnorm0) {
        st->path |= FX_TRS_P_CG_ETA;
        eta = fx_py_min2(eta, sqrt(t / st->sgnorm0));           /* st:427 */
    }
    eps = eta * nsg;                                            /* st:428 */
    fx_np_binop_vs(FX_OP_DIV, n * n, c->shess, 1, scale, shs);  /* st:429, F kept */
    rc = fx_cg_steihaug(st, shs, sgs, eps, ss);
    if (rc != FIDES_OK)
        goto out;
    nss = fx_np_norm(n, ss, 1, NULL);                           /* st:433 */
    if (nss > 0) {                                              /* st:434-436 */
        sub = fx_dnew(n);
        if (!sub || fx_trs_new_sc(st, FX_SC_VEC, 1) != FIDES_OK) {
            rc = FIDES_ERR_NOMEM;
            goto out;
        }
        fx_np_binop_vs(FX_OP_DIV, n, ss, 1, nss, sub);
        fx_trs_set_subspace(st, sub, 1, FX_ROW, 1, sub);
        sub = NULL;
        st->sc[0] = nss * 1.0;
    } else {                                                    /* st:437-439 */
        st->path |= FX_TRS_P_CG_NSS0;
        if (fx_trs_new_sc(st, FX_SC_VEC, 0) != FIDES_OK) {
            rc = FIDES_ERR_NOMEM;
            goto out;
        }
        fx_trs_set_subspace(st, NULL, 0, FX_ROW, 1, NULL);
    }
    rc = fx_trs_reduce(st);                                     /* st:440 */
    if (rc != FIDES_OK)
        goto out;
    if (fx_trs_ensure_s(st) != FIDES_OK) {
        rc = FIDES_ERR_NOMEM;
        goto out;
    }
    memcpy(st->ss, ss, sizeof(double) * (size_t) n);            /* st:441 */
    fx_sp_diag_matvec(n, c->d, st->ss, st->s);                  /* st:442 */
    rc = fx_trs_step_back(st);                                  /* st:443 */
    if (rc == FIDES_OK)
        rc = fx_trs_set_qpval(st);                              /* st:444 */
out:
    free(a);
    free(sgs);
    free(shs);
    free(ss);
    free(sub);
    return rc;
}

/* ======================================================================= */
/* P1c Task 9 -- TRStepReflected, TRStepTruncated, is_negligible_bounce    */
/* (contract §2.9)                                                         */
/* ======================================================================= */

int fx_tr_ctx_n(const fx_tr_ctx *c)
{
    return c->n;
}

double fx_trs_alpha_of(const fx_trs *st)
{
    return st->alpha;
}

int fx_trs_k_of(const fx_trs *st)
{
    return st->subspace.k;
}

double fx_trs_qpval_of(const fx_trs *st)
{
    return st->qpval;
}

/* prev is a calculated step of context c: step_back wrote og_s and og_ss, and every
 * calculated step has a subspace. */
static int fx_trs_prev_ok(const fx_tr_ctx *c, const fx_trs *prev)
{
    return c && prev && prev->ctx == c && prev->s && prev->ss && prev->og_s && prev->og_ss
           && prev->subspace.k >= 0;
}

fx_trs *fx_trs_reflected_new(const fx_tr_ctx *c, const fx_trs *prev, int *status)
{
    int n, div;
    fx_trs *st;
    double *nss;

    if (!fx_trs_prev_ok(c, prev)) {                             /* C-only */
        *status = FIDES_ERR_VALUE;
        return NULL;
    }
    n = c->n;
    st = fx_trs_base_new(c, FX_TRS_TRR, status);               /* st:561-563 */
    if (!st)
        return NULL;
    st->x_own = fx_dnew(n);
    nss = fx_ddup(n, prev->og_ss);                              /* st:575 */
    st->refl = fx_idup(prev->niminbr, prev->iminbr);
    if (!st->x_own || !nss || !st->refl) {
        free(nss);
        fx_trs_free(st);
        *status = FIDES_ERR_NOMEM;
        return NULL;
    }
    fx_np_binop_vv(FX_OP_ADD, n, prev->s, prev->s0, st->s0);    /* st:570 */
    fx_np_binop_vv(FX_OP_ADD, n, prev->ss, prev->ss0, st->ss0); /* st:571 */
    fx_np_binop_vv(FX_OP_ADD, n, c->x, st->s0, st->x_own);      /* st:572 */
    st->x = st->x_own;
    fx_np_imul_neg1_at(nss, prev->niminbr, prev->iminbr);       /* st:576 */
    fx_normalize(n, nss, 1, NULL, &div);                        /* st:577 */
    if (!div)
        st->path |= FX_TRS_P_NORMALIZE_SKIP;
    fx_trs_set_subspace(st, nss, 1, FX_ROW, 1, nss);            /* st:578 */
    st->nrefl = prev->niminbr;                                  /* st:580-581 */
    return st;
}

fx_trs *fx_trs_truncated_new(const fx_tr_ctx *c, const fx_trs *prev, int *status)
{
    int n, kp, i, j, m = 0, num = 0, rc, *rows = NULL;
    fx_trs *st;
    double *sub = NULL, *ga = NULL, *q = NULL, *basis = NULL;

    if (!fx_trs_prev_ok(c, prev)) {                             /* C-only */
        *status = FIDES_ERR_VALUE;
        return NULL;
    }
    n = c->n;
    kp = prev->subspace.k;
    st = fx_trs_base_new(c, FX_TRS_TRT, status);               /* st:609-611 */
    if (!st)
        return NULL;
    st->x_own = fx_dnew(n);
    st->trunc = fx_idup(prev->niminbr, prev->iminbr);
    sub = fx_dnew((long) n * kp);
    ga = fx_dnew((long) n * kp);
    q = fx_dnew((long) n * kp);
    rows = malloc(sizeof(int) * (size_t) n);
    if (!st->x_own || !st->trunc || !sub || !ga || !q || !rows) {
        rc = FIDES_ERR_NOMEM;
        goto fail;
    }
    memcpy(st->s0, prev->s0, sizeof(double) * (size_t) n);     /* st:613 */
    memcpy(st->ss0, prev->ss0, sizeof(double) * (size_t) n);   /* st:614 */
    rc = fx_np_iadd_prod_at(st->s0, prev->niminbr, prev->iminbr, c->theta, prev->br,
                            prev->og_s);                        /* st:616 */
    if (rc == FIDES_OK)
        rc = fx_np_iadd_prod_at(st->ss0, prev->niminbr, prev->iminbr, c->theta, prev->br,
                                prev->og_ss);                   /* st:617 */
    if (rc != FIDES_OK)
        goto fail;
    fx_np_binop_vv(FX_OP_ADD, n, c->x, st->s0, st->x_own);      /* st:619 */
    st->x = st->x_own;
    for (i = 0; i < n; i++)                                     /* st:621 .copy(), C order */
        for (j = 0; j < kp; j++)
            sub[(long) i * kp + j] = fx_trs_sub_at(&prev->subspace, i, j);
    for (i = 0; i < prev->niminbr; i++)                         /* st:622 */
        for (j = 0; j < kp; j++)
            sub[(long) prev->iminbr[i] * kp + j] = 0.0;
    for (i = 0; i < n; i++) {                                   /* st:627, NaN != 0 */
        for (j = 0; j < kp; j++)
            if (sub[(long) i * kp + j] != 0)
                break;
        if (j < kp) {
            memcpy(ga + (long) m * kp, sub + (long) i * kp, sizeof(double) * (size_t) kp);
            rows[m++] = i;
        }
    }
    rc = fx_sp_orth(m, kp, ga, q, &num);                        /* st:628 */
    if (rc != FIDES_OK)
        goto fail;
    if (num == 0)
        st->path |= FX_TRS_P_TRUNC_EMPTY;
    basis = fx_dzeros((long) n * num);                          /* st:629 */
    if (!basis) {
        rc = FIDES_ERR_NOMEM;
        goto fail;
    }
    for (i = 0; i < m; i++)                                     /* st:630 */
        memcpy(basis + (long) rows[i] * num, q + (long) i * num, sizeof(double) * (size_t) num);
    fx_trs_set_subspace(st, basis, num, FX_ROW, 1, basis);
    st->ntrunc = prev->niminbr;                                 /* st:632-633 */
    free(sub);
    free(ga);
    free(q);
    free(rows);
    *status = FIDES_OK;
    return st;
fail:
    free(sub);
    free(ga);
    free(q);
    free(rows);
    fx_trs_free(st);
    *status = rc;
    return NULL;
}

int fx_is_negligible_bounce(fx_trs *rtr, int *out)
{
    int n, i, j;
    double *t, a, b;

    if (!rtr || !rtr->ss)                                       /* C-only, before the hook */
        return FIDES_ERR_VALUE;
    if (fx_test_hook_get("negligible_bounce") == FX_HOOK_FORCE_FALSE) {   /* P1c-10 */
        *out = 0;
        return FIDES_OK;
    }
    for (i = 0; i < rtr->niminbr; i++) {                        /* sb:43 */
        for (j = 0; j < rtr->nrefl; j++)
            if (rtr->refl[j] == rtr->iminbr[i])
                break;
        if (j == rtr->nrefl) {
            rtr->path |= FX_TRS_P_BOUNCE_NOT_SUBSET;            /* sb:44 */
            *out = 0;
            return FIDES_OK;
        }
    }
    n = rtr->n;
    t = fx_dnew(n);
    if (!t)
        return FIDES_ERR_NOMEM;
    a = fx_np_norm(n, rtr->ss, 1, NULL);                        /* sb:45 */
    fx_np_binop_vv(FX_OP_ADD, n, rtr->ss, rtr->ss0, t);         /* sb:46 */
    b = fx_np_norm(n, t, 1, NULL);
    free(t);
    *out = a <= 1e-8 * b;
    rtr->path |= *out ? FX_TRS_P_BOUNCE_SHORT : FX_TRS_P_BOUNCE_LONG;
    return FIDES_OK;
}

/* ======================================================================= */
/* P1c Task 10 -- RefinedStep (contract §2.10)                               */
/* ======================================================================= */

fx_trs *fx_trs_refined_new(const fx_tr_ctx *c, const fx_trs *prev, int *status)
{
    int n, k, i, j, m = 0, *mv = NULL;
    fx_trs *st;
    double *sub, *t = NULL;

    if (!fx_trs_prev_ok(c, prev) || !prev->chess || !prev->cg) {   /* C-only */
        *status = FIDES_ERR_VALUE;
        return NULL;
    }
    n = c->n;
    k = prev->subspace.k;
    if (k < 2) {                                                /* C-only, tr:156 */
        *status = FIDES_ERR_UNSUPPORTED;
        return NULL;
    }
    st = fx_trs_base_new(c, FX_TRS_REF, status);
    if (!st)
        return NULL;
    sub = fx_dnew((long) n * k);
    st->chess = fx_ddup((long) k * k, prev->chess);            /* st:670 */
    st->cg = fx_ddup(k, prev->cg);                              /* st:671 */
    st->sslb = fx_dnew(n);
    st->ssub = fx_dnew(n);
    st->guess = fx_ddup(prev->sc_len, prev->sc);                /* st:682 */
    st->refl = fx_idup(prev->nrefl, prev->refl);                /* st:684 (P1c-18) */
    st->trunc = fx_idup(prev->ntrunc, prev->trunc);             /* st:685 */
    t = fx_dnew(4L * n);
    mv = malloc(sizeof(int) * (size_t) n);
    if (!sub || !st->chess || !st->cg || !st->sslb || !st->ssub || !st->guess || !st->refl
        || !st->trunc || !t || !mv) {
        free(sub);
        free(t);
        free(mv);
        fx_trs_free(st);
        *status = FIDES_ERR_NOMEM;
        return NULL;
    }
    for (i = 0; i < n; i++)                                     /* st:669 .copy(), C */
        for (j = 0; j < k; j++)
            sub[(long) i * k + j] = fx_trs_sub_at(&prev->subspace, i, j);
    fx_trs_set_subspace(st, sub, k, FX_ROW, 1, sub);
    st->guess_len = prev->sc_len;
    st->guess_shape = prev->sc_shape;
    st->nrefl = prev->nrefl;
    st->ntrunc = prev->ntrunc;
    st->qpval0 = prev->qpval;                                   /* st:683 */
    for (i = 0; i < n; i++) {                                   /* st:676-679 */
        st->sslb[i] = -INFINITY;
        st->ssub[i] = INFINITY;
        if (c->d[i] != 0)
            mv[m++] = i;
    }
    if (m < n)
        st->path |= FX_TRS_P_REF_IMMOVABLE;
    {
        double *lx = t, *ux = t + n, *g0 = t + 2L * n, *dg = t + 3L * n;

        fx_np_binop_vv(FX_OP_SUB, n, c->lb, c->x, lx);          /* (lb - x), full length */
        fx_np_binop_vv(FX_OP_SUB, n, c->ub, c->x, ux);
        for (j = 0; j < m; j++) {
            g0[j] = lx[mv[j]];
            dg[j] = c->d[mv[j]];
        }
        fx_np_binop_sv(FX_OP_MUL, m, c->theta, g0, g0);        /* st:680 theta * (.)[mv] */
        fx_np_binop_vv(FX_OP_DIV, m, g0, dg, g0);               /* / dscaling[mv] */
        for (j = 0; j < m; j++)
            st->sslb[mv[j]] = g0[j];
        for (j = 0; j < m; j++)
            g0[j] = ux[mv[j]];
        fx_np_binop_sv(FX_OP_MUL, m, c->theta, g0, g0);        /* st:681 */
        fx_np_binop_vv(FX_OP_DIV, m, g0, dg, g0);
        for (j = 0; j < m; j++)
            st->ssub[mv[j]] = g0[j];
    }
    free(t);
    free(mv);
    return st;
}

int fx_trs_refined_finish(fx_trs *st, const fx_tr_ctx *c, const double *sc_in)
{
    int n, k, i, rc, fin = 1;
    double nss = INFINITY, *y, *sc;

    if (!st || st->ctx != c || st->type != FX_TRS_REF)
        return FIDES_ERR_VALUE;
    n = st->n;
    k = st->subspace.k;
    y = fx_dnew(n);
    sc = fx_dnew(k);
    if (!y || !sc) {
        free(y);
        free(sc);
        return FIDES_ERR_NOMEM;
    }
    memcpy(sc, sc_in, sizeof(double) * (size_t) k);
    for (i = 0; i < k; i++)                                     /* st:701 */
        fin = fin && isfinite(sc[i]);
    if (fin) {
        rc = fx_np_subspace_dot(&st->subspace, sc, y);          /* st:702 */
        if (rc != FIDES_OK) {
            free(y);
            free(sc);
            return rc;
        }
        nss = fx_np_norm(n, y, 1, NULL);
    } else {
        st->path |= FX_TRS_P_REF_SC_NONFINITE;
    }
    if (nss > c->delta) {                                       /* st:703 */
        if (nss <= c->delta * (1 + 1e-6)) {                     /* st:707-708 */
            st->path |= FX_TRS_P_REF_PULLBACK;
            fx_np_binop_vs(FX_OP_MUL, k, sc, 1, c->delta, sc);
            fx_np_binop_vs(FX_OP_DIV, k, sc, 1, nss, sc);
        } else {                                                /* st:709-714 */
            st->path |= FX_TRS_P_REF_FALLBACK;
            memcpy(sc, st->guess, sizeof(double) * (size_t) k);
            st->guess_is_sc = 1;
        }
    }
    free(st->sc);                                               /* st:715 */
    st->sc = sc;
    st->sc_len = k;
    st->sc_shape = st->guess_is_sc ? st->guess_shape : FX_SC_VEC;
    if (fx_trs_ensure_s(st) != FIDES_OK) {
        free(y);
        return FIDES_ERR_NOMEM;
    }
    rc = fx_np_subspace_dot(&st->subspace, st->sc, st->ss);    /* st:719 */
    if (rc == FIDES_OK) {
        for (i = 0; i < n; i++)
            st->ss[i] = fx_np_clip(st->ss[i], st->sslb[i], st->ssub[i]);
        fx_sp_diag_matvec(n, c->d, st->ss, st->s);              /* st:720 */
        rc = fx_trs_step_back(st);                              /* st:721 */
    }
    if (rc == FIDES_OK)                                         /* st:722: ss alone */
        rc = fx_quadratic_form(FX_COL, n, c->shess, c->sg, st->ss, &st->qpval);
    free(y);
    return rc;
}

/* ---- P1d Task 13: the refine_niter data hook (contract P1d-14, §2.8; P1d-D23) -------------- */

/* _Thread_local storage in the file that uses it; refine_buf NULL: off. fx_trs_ref_calculate
 * appends the niter of each bounded solve that returned FIDES_OK while *refine_len <
 * refine_cap, as ts:353-356 lists the niter of each call that returns. niter is an int
 * already: the solver's own count, at most its maxiter = 2 * len(d) + 10 (S:346), which the
 * solver's size guard keeps in an int, so the recorder writes it with no clip (contract
 * §2.6; §8 row 12, unreachable). */
static _Thread_local int *refine_buf;
static _Thread_local int refine_cap;
static _Thread_local int *refine_len;

int fx_test_refine_niter_set(int *buf, int cap, int *len)
{
    if (buf == NULL) {
        fx_steps_hooks_reset();
        return FIDES_OK;
    }
    if (cap < 0 || len == NULL)
        return FIDES_ERR_VALUE;          /* nothing changed */
    refine_buf = buf;
    refine_cap = cap;
    refine_len = len;
    *len = 0;
    return FIDES_OK;
}

void fx_steps_hooks_reset(void)
{
    refine_buf = NULL;
    refine_cap = 0;
    refine_len = NULL;
}

int fx_trs_ref_calculate(fx_trs *st)
{
    const fx_tr_ctx *c = st->ctx;
    int k = st->subspace.k, niter, rc;
    double *sc = fx_dnew(k);

    if (!sc)
        return FIDES_ERR_NOMEM;
    rc = fx_solve_bounded_trust_region_subproblem(st->n, k, st->chess, st->cg, c->delta,
                                                  st->subspace.a, st->sslb, st->ssub,
                                                  st->guess, sc, &niter, NULL);  /* st:690-699 */
    if (rc == FIDES_OK && refine_buf != NULL && *refine_len < refine_cap)
        refine_buf[(*refine_len)++] = niter;  /* ts:353-356 recording_solve (P1d-D23) */
    if (rc == FIDES_OK)
        rc = fx_trs_refined_finish(st, c, sc);
    free(sc);
    return rc;
}
