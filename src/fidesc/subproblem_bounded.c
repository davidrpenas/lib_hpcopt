/* fidesc bounded trust-region subproblem (P1b Task 7): fides 0.8.2 (d6bb20b)
 * fides/subproblem.py:281-414 (S:, installed md5 bb861a8548b6e42ec0cfefc951f77454),
 * solve_bounded_trust_region_subproblem, the primal active-set method.
 *
 * Plan docs/plans/2026-11-17-p1b-subproblem.md, Task 7; contract
 * docs/plans/2026-11-17-p1b-interfaces.md §2.7 (P1b-4, P1b-5, P1b-6, P1b-7, P1b-14);
 * facts docs/plans/2026-11-17-p1b-scout-facts.md §2 (svd-2..svd-7), §3 (L1-L10), §6.8
 * (D4-D6, the null-space table), §6.9, §6.10, §7 (K1, K4-K7), §8, §9, §10 (C4, C7), §11,
 * O10, O19; decisions P7, P9, P11, P12.
 *
 * Translation rules applied to every line below (plan, "Translate literally"):
 * - Every numpy product is a P1a / Task 2 dot twin with numpy's shape class, layout and
 *   operand order (facts §6.8): the row norms of S:333 are fx_np_norm_axis1 (C order
 *   only, K9); c.dot(x) of the m kept rows is fx_np_matvec(FX_ROW, ...) (m == 1: 0.0 +
 *   ddot; m == 0: nothing, numpy returns an empty array without BLAS); c[blocking].dot(s)
 *   is that recipe on a fresh gather, never rows of a full product; b.dot(x) is
 *   fx_np_matvec(FX_ROW, k, k, ...); the null-space products follow the table of §6.8
 *   (sbd_null_t_dot, sbd_null_dot, sbd_null_b) with the null space of S:354 as the C rows
 *   vt[r:] (null itself the F view of them) and the identity of S:356 materialised, never
 *   a copy shortcut (decision P9, dots verifier v4); every norm is the unscaled
 *   fx_np_norm (H4), norm(b) on the ravel('K') buffer of the C-ordered b (§6.2).
 * - Every elementwise numpy operation and every np.float64 / Python scalar operation is
 *   one C operation in the Python operand order, rounded on its own (-ffp-contract=off):
 *   (cnorm, d) by row, then c / cnorm and d / cnorm; (c.dot(s) - d) <= (ACTIVE_RTOL *
 *   delta); s - null.dot(...); (delta * delta) - sp.dot(sp); (sp + null.dot(w)) - s;
 *   np.maximum(c[blocking].dot(s) - d[blocking], 0.0) / (-cp); (t * gp) + (((0.5 * t) *
 *   t) * pbp); s + (t * p); (10 * eps) * ((norm(b) * norm(s)) + norm(g)).
 * - Two NaN operands of an array + array sum: numpy 2.5.4 on FT3 (AVX512F) keeps the
 *   first operand's NaN at i < nb and the second's at i >= nb, nb = k if k < 8 else
 *   k - k % 8 (its 8-lane body); array - array keeps the first operand's everywhere,
 *   which is what subsd does (t7-stage/probe_nan2.py: 0 violations on 13,204 add and
 *   13,051 subtract two-NaN positions, n 1..40). Every array sum goes through sbd_add
 *   with that rule, never through gcc's register order (the S:271 rule of Task 6).
 * - The unary minus of an array (-a, -ub, -cp, -s) is a sign flip, never 0.0 - x (L9,
 *   decision P9). The builtin max is fx_py_max2, np.maximum fx_np_maximum (the second
 *   operand on a +-0 tie: a -0.0 slack becomes +0.0), np.argmin fx_np_argmin (the first
 *   NaN, else the first minimum), ndarray.min() sbd_min (NaN if any NaN, read only by
 *   comparisons and as t, which is never -0.0: K5).
 * - active is a list in insertion order (svd-4: sorting it changes s, vt and null bits):
 *   flatnonzero order at S:344, append at S:391, pop(argmin) at S:408 with the order of
 *   the rest kept.
 * - Errors are statuses (plan, "Error model"): the FIDES_ERR_VALUE / FIDES_ERR_LINALG of
 *   fx_sp_svd (svd-6), of the inner fx_solve_nd_trust_region_subproblem (eigh-7, eigh-8)
 *   and of fx_np_lstsq (L6) propagate with nothing written, as fides raises them; C never
 *   tests FP flags (D9, L8). */
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "fidesc_internal.h"
#include "pyops.h"

#define SBD_ACTIVE_RTOL 1e-10            /* S:278 ACTIVE_RTOL, 3ddb7cdfd9d7bdbb (K1) */
#define SBD_ACTIVE_BOUND (1.0 - 1e-10)   /* S:400 1 - ACTIVE_RTOL: the Python float
                                            3feffffffff24190, the same fold in gcc (K1) */
#define SBD_LAM_RTOL (10.0 * FX_NP_EPS)  /* S:406 10 * np.spacing(1), exact (K6) */
#define SBD_NBUF 40                      /* the buffers of one call (sbd_alloc) */

/* Every scratch buffer of one call, freed together (P1b-7). */
typedef struct sbd_pool {
    void *p[SBD_NBUF];
    int n;
} sbd_pool;

/* count elements of size bytes, at least one; NULL on overflow or allocation failure. */
static void *sbd_alloc(sbd_pool *pl, size_t count, size_t size)
{
    void *p;

    if (count == 0)
        count = 1;
    if (count > SIZE_MAX / size || pl->n == SBD_NBUF)
        return NULL;
    p = malloc(count * size);
    if (p != NULL)
        pl->p[pl->n++] = p;
    return p;
}

static void sbd_free(sbd_pool *pl)
{
    while (pl->n > 0)
        free(pl->p[--pl->n]);
}

/* The NaN x86 returns for a NaN operand x: quiet bit set, sign and payload kept. */
static double sbd_qnan(double x)
{
    uint64_t u;

    memcpy(&u, &x, sizeof u);
    u |= UINT64_C(0x0008000000000000);
    memcpy(&x, &u, sizeof x);
    return x;
}

/* Element i of numpy's x + y for two contiguous float64 arrays of length k, nb = k if
 * k < 8 else k - k % 8: one addition; with two NaN operands numpy keeps x's NaN at i < nb
 * and y's at i >= nb (probe_nan2), so the choice is explicit, never gcc's register order.
 * Sites S:362 (b.dot(sp) + g), :364 (sp + null.dot(w)), :383 and :398 (b.dot(s) + g),
 * :386 (s + t * p). */
static double sbd_add(double x, double y, int i, int nb)
{
    if (isnan(x) && isnan(y))
        return sbd_qnan(i < nb ? x : y);
    return x + y;
}

/* ndarray.min() of n >= 1 float64 values: NaN if any value is NaN, else the smallest. Read
 * by comparisons (S:379, :406) and as t (S:380), never -0.0 there (K5), so the zero sign
 * and the NaN payload numpy's reduction returns never matter (K7). */
static double sbd_min(int n, const double *x)
{
    double m = x[0];
    int i;

    if (isnan(m))
        return m;
    for (i = 1; i < n; i++) {
        if (isnan(x[i]))
            return x[i];
        if (x[i] < m)
            m = x[i];
    }
    return m;
}

/* The null space of S:352-356 (facts §2 svd-3, §6.8, §6.9). eye == 0: null = vt[r:].T,
 * N0 = VT + r * k the C (nn x k) rows of null.T, null itself the F (k x nn) view of the
 * same buffer (strides (8, 8k)); eye == 1: null = np.eye(k), I the materialised C
 * identity, nn = k. */
typedef struct sbd_null {
    int k, nn, eye;
    const double *N0, *I;
} sbd_null;

/* y (nn) = null.T.dot(x), x (k) contiguous (S:357, :362; facts §6.8 first row). */
static void sbd_null_t_dot(const sbd_null *ns, const double *x, double *y)
{
    int k = ns->k, nn = ns->nn;

    if (ns->eye)
        fx_np_matvec(FX_COL, k, k, ns->I, x, 1, y);   /* eye.T is F: dgemv(ColMajor) */
    else if (nn == 1)
        y[0] = fx_np_dot(k, ns->N0, 1, x, 1);         /* (1, k) ROW . COL: 0.0 + ddot */
    else if (nn >= 2)
        fx_np_matvec(FX_ROW, nn, k, ns->N0, x, 1, y); /* C (nn x k): dgemv(RowMajor) */
    /* nn == 0: (0, k) . (k,) is an empty array, no BLAS (§6.9) */
}

/* z (k) = null.dot(y), y (nn) contiguous (S:357, :364; facts §6.8 second row). */
static void sbd_null_dot(const sbd_null *ns, const double *y, double *z)
{
    int k = ns->k, nn = ns->nn, i;

    if (ns->eye) {
        fx_np_matvec(FX_ROW, k, k, ns->I, y, 1, z);   /* eye is C: dgemv(RowMajor) */
    } else if (nn == 0) {
        for (i = 0; i < k; i++)
            z[i] = 0.0;                               /* (k, 0) . (0,): zeros(k), +0.0 */
    } else {
        fx_np_matvec(FX_COL, k, nn, ns->N0, y, 1, z); /* F (k x nn): nn == 1 daxpy on the
                                                         contiguous column (y[0] == +-0
                                                         leaves the zeroed +0.0), else
                                                         dgemv(ColMajor, lda k) */
    }
}

/* X (nn x k) = null.T.dot(b), Bp (nn x nn) = X.dot(null), for nn >= 1 (S:362 first
 * argument; facts §6.8 third and fourth rows). X and Bp are C ordered. */
static void sbd_null_b(const sbd_null *ns, const double *b, double *X, double *Bp)
{
    int k = ns->k, nn = ns->nn;

    if (ns->eye) {
        fx_np_matmat(FX_COL, FX_ROW, k, k, k, ns->I, b, X);       /* eye.T (F) . b (C) */
        fx_np_matmat(FX_ROW, FX_ROW, k, k, k, X, ns->I, Bp);      /* X (C) . eye (C) */
    } else if (nn == 1) {
        fx_np_vecmat(k, k, ns->N0, b, X);                         /* (1, k) ROW . MAT:
                                                                     dgemv(RowMajor, Trans) */
        Bp[0] = fx_np_dot(k, X, 1, ns->N0, 1);                    /* (1, k) . (k, 1): 0.0 +
                                                                     ddot, shape (1, 1) */
    } else {
        fx_np_matmat(FX_ROW, FX_ROW, nn, k, k, ns->N0, b, X);     /* null.T (C) . b (C) */
        fx_np_matmat(FX_ROW, FX_COL, nn, k, nn, X, ns->N0, Bp);   /* X (C) . null (F, ld k) */
    }
}

int fx_solve_bounded_trust_region_subproblem(int n, int k, const double *b, const double *g,
                                             double delta, const double *a, const double *lb,
                                             const double *ub, const double *s0, double *s,
                                             int *niter, int *path)
{
    sbd_pool pl;
    sbd_null ns;
    size_t kk, mk, mcap;
    double *anorm, *sq, *c, *d, *st, *cs, *A, *sv, *VT, *I, *ny, *z, *sp, *X, *Bp, *bsp, *v;
    double *gp, *w, *z2, *p, *cp, *Gb, *cbs, *ratio, *grad, *bv, *lhs, *x;
    double rr, thr, t, rmin, gpd, pbp, tol, nb_norm;
    int *active, *inactive, *blocking;
    int m, na, mb, nn, maxiter, it, i, j, jj, r, mn, iblock, released, use_s, typ, nb;
    int code = FX_SBD_MAXITER, status = FIDES_OK;

    if (n < 0)
        return FIDES_ERR_VALUE;                 /* C-only (P1b-5): a negative row count */
    if (k < 2)
        return FIDES_ERR_UNSUPPORTED;           /* O19, P1b-6: numpy's dims-of-1 dispatch of
                                                   null.T.dot(b) at k == 1 is outside
                                                   fx_np_matmat */
    if (n > (INT_MAX - 10) / 4 || (size_t) k * (size_t) k > (size_t) INT_MAX)
        return FIDES_ERR_UNSUPPORTED;           /* C-only: len(d) <= 2n (S:336), so 2 * len(d)
                                                   + 10 (S:346) and k * k must fit in int */

    pl.n = 0;
    kk = (size_t) k * (size_t) k;
    mcap = 2 * (size_t) n;                      /* rows of c before the masks: 2n */
    mk = mcap * (size_t) k;
    anorm = sbd_alloc(&pl, (size_t) n, sizeof(double));
    sq = sbd_alloc(&pl, (size_t) k, sizeof(double));
    c = sbd_alloc(&pl, mk, sizeof(double));
    d = sbd_alloc(&pl, mcap, sizeof(double));
    st = sbd_alloc(&pl, (size_t) k, sizeof(double));
    cs = sbd_alloc(&pl, mcap, sizeof(double));
    A = sbd_alloc(&pl, mk, sizeof(double));
    sv = sbd_alloc(&pl, (size_t) k, sizeof(double));
    VT = sbd_alloc(&pl, kk, sizeof(double));
    I = sbd_alloc(&pl, kk, sizeof(double));
    ny = sbd_alloc(&pl, (size_t) k, sizeof(double));
    z = sbd_alloc(&pl, (size_t) k, sizeof(double));
    sp = sbd_alloc(&pl, (size_t) k, sizeof(double));
    X = sbd_alloc(&pl, kk, sizeof(double));
    Bp = sbd_alloc(&pl, kk, sizeof(double));
    bsp = sbd_alloc(&pl, (size_t) k, sizeof(double));
    v = sbd_alloc(&pl, (size_t) k, sizeof(double));
    gp = sbd_alloc(&pl, (size_t) k, sizeof(double));
    w = sbd_alloc(&pl, (size_t) k, sizeof(double));
    z2 = sbd_alloc(&pl, (size_t) k, sizeof(double));
    p = sbd_alloc(&pl, (size_t) k, sizeof(double));
    cp = sbd_alloc(&pl, mcap, sizeof(double));
    Gb = sbd_alloc(&pl, mk, sizeof(double));
    cbs = sbd_alloc(&pl, mcap, sizeof(double));
    ratio = sbd_alloc(&pl, mcap, sizeof(double));
    grad = sbd_alloc(&pl, (size_t) k, sizeof(double));
    bv = sbd_alloc(&pl, (size_t) k, sizeof(double));
    lhs = sbd_alloc(&pl, (mcap + 1) * (size_t) k, sizeof(double));
    x = sbd_alloc(&pl, mcap + 1, sizeof(double));
    active = sbd_alloc(&pl, mcap, sizeof(int));
    inactive = sbd_alloc(&pl, mcap, sizeof(int));
    blocking = sbd_alloc(&pl, mcap, sizeof(int));
    if (anorm == NULL || sq == NULL || c == NULL || d == NULL || st == NULL || cs == NULL
        || A == NULL || sv == NULL || VT == NULL || I == NULL || ny == NULL || z == NULL
        || sp == NULL || X == NULL || Bp == NULL || bsp == NULL || v == NULL || gp == NULL
        || w == NULL || z2 == NULL || p == NULL || cp == NULL || Gb == NULL || cbs == NULL
        || ratio == NULL || grad == NULL || bv == NULL || lhs == NULL || x == NULL
        || active == NULL || inactive == NULL || blocking == NULL) {
        status = FIDES_ERR_NOMEM;
        goto done;
    }
    nb = (k < 8) ? k : k - k % 8;               /* numpy's 8-lane body of an array sum */

    /* S:333 anorm = norm(a, axis=1): squares in their own pass, then add.reduce per row
     * (C-ordered a only, K9; the add.reduce payload gap of decision P12 is kept: a NaN
     * anorm only fails cnorm > 0 below). */
    fx_np_norm_axis1(n, k, a, anorm, sq);
    /* S:334-341, row by row in vstack order (the n rows of a, then the n rows of -a):
     * cnorm = concatenate([anorm, anorm]), c = vstack([a, -a]), d = concatenate([lb, -ub])
     * (both minus signs are sign flips); keep = (cnorm > 0) & isfinite(d) (a zero or NaN
     * row of a and an infinite or NaN bound drop the row); c = c[keep] / cnorm[keep, None]
     * and d = d[keep] / cnorm[keep] (one division per element); keep = d > -delta (-delta
     * a sign flip; a NaN delta drops every row); c, d = c[keep], d[keep] (row order kept).
     * The divisions of a row that the second mask drops are skipped: no output reads them. */
    m = 0;
    for (i = 0; i < 2 * n; i++) {
        int row = i < n ? i : i - n;
        double cn = anorm[row];
        double dv = i < n ? lb[row] : -ub[row];
        double di;

        if (!(cn > 0 && isfinite(dv)))
            continue;
        di = dv / cn;
        if (!(di > -delta))
            continue;
        for (j = 0; j < k; j++) {
            double aij = a[(size_t) row * (size_t) k + (size_t) j];

            c[(size_t) m * (size_t) k + (size_t) j] = (i < n ? aij : -aij) / cn;
        }
        d[m] = di;
        m++;
    }

    /* S:343 s = s0.copy() */
    memcpy(st, s0, (size_t) k * sizeof(double));
    /* S:344 active = list(np.flatnonzero(c.dot(s) - d <= ACTIVE_RTOL * delta)) */
    na = 0;
    if (m > 0) {
        fx_np_matvec(FX_ROW, m, k, c, st, 1, cs);
        for (i = 0; i < m; i++)
            if (cs[i] - d[i] <= SBD_ACTIVE_RTOL * delta)
                active[na++] = i;
    }
    released = -1;                              /* S:345 released = None */
    maxiter = 2 * m + 10;                       /* S:346 2 * len(d) + 10 */
    for (i = 0; i < k; i++)                     /* S:356 np.eye(len(s)), materialised once */
        for (j = 0; j < k; j++)                 /* (every np.eye(k) has these bits) */
            I[(size_t) i * (size_t) k + (size_t) j] = (i == j) ? 1.0 : 0.0;
    ns.k = k;
    ns.I = I;

    it = 0;                                     /* S:347 niter = 0 */
    while (it < maxiter) {                      /* S:348 */
        it++;                                   /* S:349 */
        if (na > 0) {                           /* S:352 if active: */
            /* S:353 svd(c[active]): a fresh C (na x k) gather in list order (svd-4), U not
             * wanted (fides discards it); FIDES_ERR_VALUE / FIDES_ERR_LINALG propagate
             * (svd-6; c[active] is finite: a NaN row of c never becomes active, O10), and
             * so does the C-only FIDES_ERR_UNSUPPORTED of fx_sp_svd's workspace guard (a
             * c[active] of 5.7 GB and more). */
            for (jj = 0; jj < na; jj++)
                memcpy(A + (size_t) jj * (size_t) k, c + (size_t) active[jj] * (size_t) k,
                       (size_t) k * sizeof(double));
            status = fx_sp_svd(FX_ROW, na, k, A, sv, NULL, VT);
            if (status != FIDES_OK)
                goto done;
            /* S:354 null = vt[np.sum(sv > ACTIVE_RTOL * sv[0]):].T: one multiply, a strict
             * > count over the min(na, k) values (a -0.0 sv[0] gives thr -0.0, svd-3) */
            mn = na < k ? na : k;
            thr = SBD_ACTIVE_RTOL * sv[0];
            r = 0;
            for (i = 0; i < mn; i++)
                r += (sv[i] > thr);
            ns.eye = 0;
            ns.nn = k - r;
            ns.N0 = VT + (size_t) r * (size_t) k;
        } else {
            ns.eye = 1;                         /* S:356 null = np.eye(len(s)) */
            ns.nn = k;
            ns.N0 = NULL;
        }
        nn = ns.nn;

        /* S:357 sp = s - null.dot(null.T.dot(s)) */
        sbd_null_t_dot(&ns, st, ny);
        sbd_null_dot(&ns, ny, z);
        for (i = 0; i < k; i++)
            sp[i] = st[i] - z[i];               /* subtract keeps the first NaN (= subsd) */
        /* S:358 r = np.sqrt(max(delta * delta - sp.dot(sp), 0.0)) (K4: the builtin max keeps
         * a NaN or -0.0 difference, a negative one becomes the float 0.0) */
        rr = sqrt(fx_py_max2(delta * delta - fx_np_dot(k, sp, 1, sp, 1), 0.0));
        /* S:359 w = np.zeros(null.shape[1]) */
        for (i = 0; i < nn; i++)
            w[i] = 0.0;
        if (nn > 0 && rr > 0) {                 /* S:360 null.shape[1] and r > 0 */
            /* S:361-363 w, _ = solve_nd_trust_region_subproblem(null.T.dot(b).dot(null),
             * null.T.dot(b.dot(sp) + g), r, logger): B' C ordered (P9), r an np.float64
             * (no OverflowError, P8); its errors propagate uncaught */
            sbd_null_b(&ns, b, X, Bp);
            fx_np_matvec(FX_ROW, k, k, b, sp, 1, bsp);
            for (i = 0; i < k; i++)
                v[i] = sbd_add(bsp[i], g[i], i, nb);
            sbd_null_t_dot(&ns, v, gp);
            status = fx_solve_nd_trust_region_subproblem(nn, Bp, gp, rr, w, &typ, NULL);
            if (status != FIDES_OK)
                goto done;
        }
        /* S:364 p = sp + null.dot(w) - s: (sp + z2) - s, null.dot(w) computed also for the
         * zeros w of S:359 (no shortcut) */
        sbd_null_dot(&ns, w, z2);
        for (i = 0; i < k; i++)
            p[i] = sbd_add(sp[i], z2[i], i, nb) - st[i];
        /* S:365-367 norm(p) <= ACTIVE_RTOL * delta: p = np.zeros(len(s)) (+0.0) */
        if (fx_np_norm(k, p, 1, NULL) <= SBD_ACTIVE_RTOL * delta)
            for (i = 0; i < k; i++)
                p[i] = 0.0;

        /* S:371 cp = c.dot(p) */
        if (m > 0)
            fx_np_matvec(FX_ROW, m, k, c, p, 1, cp);
        /* S:372-374 inactive[active] = False; blocking = flatnonzero(inactive & (cp < 0)),
         * ascending */
        for (i = 0; i < m; i++)
            inactive[i] = 1;
        for (jj = 0; jj < na; jj++)
            inactive[active[jj]] = 0;
        mb = 0;
        for (i = 0; i < m; i++)
            if (inactive[i] && cp[i] < 0)
                blocking[mb++] = i;
        t = 1.0;                                /* S:375 t, iblock = 1.0, None */
        iblock = -1;
        if (mb > 0) {                           /* S:376 */
            /* S:377 slack = np.maximum(c[blocking].dot(s) - d[blocking], 0.0): a fresh C
             * gather, then the c.dot recipe (never rows of a full product, §6.8) */
            for (jj = 0; jj < mb; jj++)
                memcpy(Gb + (size_t) jj * (size_t) k, c + (size_t) blocking[jj] * (size_t) k,
                       (size_t) k * sizeof(double));
            fx_np_matvec(FX_ROW, mb, k, Gb, st, 1, cbs);
            for (jj = 0; jj < mb; jj++) {
                double slack = fx_np_maximum(cbs[jj] - d[blocking[jj]], 0.0);

                ratio[jj] = slack / (-cp[blocking[jj]]);   /* S:378 slack / -cp[blocking] */
            }
            /* S:379-380 ratios.min() < 1: t = ratios.min(), iblock = blocking[argmin]
             * (a NaN minimum fails the test and t stays 1.0, K5; with no NaN the argmin
             * is the first minimum) */
            rmin = sbd_min(mb, ratio);
            if (rmin < 1) {
                t = rmin;
                iblock = blocking[fx_np_argmin(mb, ratio, 1)];
            }
        }
        /* S:383-385 grad = b.dot(s) + g; t * grad.dot(p) + 0.5 * t * t * p.dot(b.dot(p)) > 0
         * (bytecode: (t * gp) + (((0.5 * t) * t) * pbp)) */
        fx_np_matvec(FX_ROW, k, k, b, st, 1, bv);
        for (i = 0; i < k; i++)
            grad[i] = sbd_add(bv[i], g[i], i, nb);
        gpd = fx_np_dot(k, grad, 1, p, 1);
        fx_np_matvec(FX_ROW, k, k, b, p, 1, bv);
        pbp = fx_np_dot(k, p, 1, bv, 1);
        if (t * gpd + ((0.5 * t) * t) * pbp > 0) {
            code = FX_SBD_MODEL_INCREASE;       /* S:385 */
            break;
        }
        /* S:386 s = s + t * p: the product, then the sum */
        for (i = 0; i < k; i++)
            st[i] = sbd_add(st[i], t * p[i], i, nb);
        if (iblock >= 0) {                      /* S:387 iblock is not None */
            if (iblock == released && t == 0) {
                code = FX_SBD_RELEASED_T0;      /* S:388-390 */
                break;
            }
            active[na++] = iblock;              /* S:391 active.append(iblock) */
            continue;                           /* S:392 */
        }
        if (na == 0) {
            code = FX_SBD_NOT_ACTIVE;           /* S:393-394 */
            break;
        }

        /* S:398 grad = b.dot(s) + g */
        fx_np_matvec(FX_ROW, k, k, b, st, 1, bv);
        for (i = 0; i < k; i++)
            grad[i] = sbd_add(bv[i], g[i], i, nb);
        /* S:399-401 lhs = c[active].T (column jj = row active[jj] of c, column major), then
         * hstack([lhs, -s[:, None]]) if norm(s) >= delta * (1 - ACTIVE_RTOL): the column -s
         * is a sign flip (L9) */
        for (jj = 0; jj < na; jj++)
            memcpy(lhs + (size_t) jj * (size_t) k, c + (size_t) active[jj] * (size_t) k,
                   (size_t) k * sizeof(double));
        use_s = fx_np_norm(k, st, 1, NULL) >= delta * SBD_ACTIVE_BOUND;
        if (use_s)
            for (i = 0; i < k; i++)
                lhs[(size_t) na * (size_t) k + (size_t) i] = -st[i];
        /* S:402 lam = np.linalg.lstsq(lhs, grad, rcond=None)[0][:len(active)]: numpy copies
         * lhs element by element, so its layout never matters (§3); FIDES_ERR_LINALG for a
         * non-finite lhs (L6) propagates, a non-finite grad is not checked (L7) */
        status = fx_np_lstsq(FX_COL, k, na + use_s, lhs, grad, x, NULL, NULL);
        if (status != FIDES_OK)
            goto done;
        /* S:406 lam.min() >= 10 * np.spacing(1) * (norm(b) * norm(s) + norm(g)) (K6; a NaN
         * on either side fails it) */
        nb_norm = fx_np_norm(k * k, b, 1, NULL);
        tol = SBD_LAM_RTOL * ((nb_norm * fx_np_norm(k, st, 1, NULL)) + fx_np_norm(k, g, 1, NULL));
        if (sbd_min(na, x) >= tol) {
            code = FX_SBD_LAM_MIN_OK;           /* S:407 */
            break;
        }
        /* S:408 released = active.pop(int(lam.argmin())) */
        j = fx_np_argmin(na, x, 1);
        released = active[j];
        for (jj = j; jj < na - 1; jj++)
            active[jj] = active[jj + 1];
        na--;
    }
    /* S:409-413 while-else: the loop ran out (code stays FX_SBD_MAXITER); the debug message
     * is not emitted (fidesc does not log) */

    memcpy(s, st, (size_t) k * sizeof(double));  /* S:414 return s, niter */
    *niter = it;
    if (path != NULL)
        *path = code;
done:
    sbd_free(&pl);
    return status;
}
