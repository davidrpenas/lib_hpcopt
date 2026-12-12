/* fidesc n-D trust-region subproblem (P1b Task 6): fides 0.8.2 (d6bb20b)
 * fides/subproblem.py:104-273 and :417-567 (S:, installed md5 bb861a8548b6e42ec0cfefc951f77454).
 *
 * - fx_slam_coefs                        S:417-429  _slam_coefs(lam, w, eigvals)
 * - fx_dslam_coefs                       S:432-443  _dslam_coefs(lam, w, eigvals)
 * - fx_slam                              S:446-468  slam(lam, w, eigvals, eigvecs)
 * - fx_secular, fx_secular_cb            S:493-528  secular(lam, w, eigvals, eigvecs, delta)
 * - fx_dsecular, fx_dsecular_cb          S:531-567  dsecular(lam, w, eigvals, eigvecs, delta)
 * - fx_step_type_name                    the step-type strings of S:153, :182, :226, :246, :273
 * - fx_solve_nd_trust_region_subproblem  S:104-273
 * dslam (S:471-490) is never called by fides and is not translated (P1b-28).
 *
 * Plan docs/plans/2026-11-17-p1b-subproblem.md, Task 6; contract
 * docs/plans/2026-11-17-p1b-interfaces.md §2.6 (P1b-4, P1b-5, P1b-7, P1b-10, P1b-11,
 * P1b-13, P1b-14, P1b-27, P1b-28); facts docs/plans/2026-11-17-p1b-scout-facts.md §1
 * (eigh-5, eigh-6, eigh-7), §4 (N2, N5, N6 and the S:199-228 control flow), §5 (B7, B8,
 * the S:229-248 block), §6.7 (D3), §7 (K1-K4, K7, K8), §8, §9, §11; decisions P7, P8,
 * P10, P11.
 *
 * Translation rules applied to every line below (plan, "Translate literally"):
 * - Every numpy product is a P1a dot twin with numpy's layout and operand order (facts
 *   §6.7): w = -eigvecs.T.dot(g) is fx_np_matvec(FX_ROW, ...) on the column-major Z
 *   (eigvecs.T is C-ordered), slam's eigvecs.dot(c) is fx_np_matvec(FX_COL, ...), the
 *   hard-case eigvecs[:, degenerate].dot(wmin) is fx_np_matvec(FX_COL, ...) on numpy's
 *   F-ordered gather; every norm is the unscaled fx_np_norm (H4); the length-1 products
 *   keep numpy's left operand (H11).
 * - Every elementwise numpy operation and every np.float64 / Python scalar operation is
 *   one C operation in the Python operand order, rounded on its own (-ffp-contract=off:
 *   no FMA, no reassociation): (|w| / delta) - shifted, (1 / sn) - (1 / delta),
 *   (c / sn) and (dc / sn) before the dot, s + (sigma * v), a division by norm(wmin),
 *   never a multiplication by its reciprocal. Where two NaN operands can meet in a
 *   result that reaches the step (S:271 only), the NaN numpy keeps is chosen explicitly
 *   (nd_qnan), never left to gcc's register order.
 * - The builtin max is fx_py_max2 (H8, K2, K4: the first operand is kept unless the second
 *   compares greater, so the Python int 0 of S:186 and S:266 survives as +0.0 and a NaN
 *   or -0.0 first operand is kept); np.argmin is fx_np_argmin (the first NaN, else the
 *   first minimum); x**2 of an np.float64 is fx_pow2 (libm pow, H7); the unary minus of
 *   an array is a sign flip (never 0.0 - x).
 * - The Python int 0 (S:179, :186, :256, the lam of slam(0, ...)) is +0.0 in C: numpy
 *   adds it as a float64 +0.0, so -0.0 + 0 is +0.0 on both sides (K3).
 * - Errors are statuses, never longjmps (plan, "Error model"): eigh's ValueError
 *   (non-finite 0.5 * (b + b.T), eigh-7) and LinAlgError (eigh-8) propagate; S:227
 *   catches only FIDES_ERR_RUNTIME from fx_newton; S:247 catches FIDES_ERR_RUNTIME and
 *   FIDES_ERR_VALUE from fx_brentq; every other status (FIDES_ERR_VALUE from newton,
 *   FIDES_ERR_UNSUPPORTED, FIDES_ERR_NOMEM) propagates (catch sets of P1b-13). The
 *   forced-failure hooks of src/roots.c act inside fx_newton / fx_brentq; this file
 *   never reads them.
 * - C never tests FP flags (D9): numpy's warnings change no value. */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "fidesc_internal.h"
#include "pyops.h"

/* delta * (1 + NORM_RTOL) (S:97, :180, :222, :244): 1 + NORM_RTOL is the Python float sum
 * 0x3ff000000006df38, and gcc folds 1.0 + 1e-10 to the same bits (facts K1); the bound is
 * then one multiply by delta. */
#define ND_NORM_BOUND (1.0 + 1e-10)

/* np.min / np.max of a 1-D float64 array, n >= 1: NaN if any element is NaN, else the
 * smallest / largest value. Only comparisons read the result (S:203, :253, :522), so the
 * zero sign and the NaN payload numpy's reduction returns never matter (facts K2, K7). */
static double np_min(int n, const double *x)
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

static double np_max(int n, const double *x)
{
    double m = x[0];
    int i;

    if (isnan(m))
        return m;
    for (i = 1; i < n; i++) {
        if (isnan(x[i]))
            return x[i];
        if (x[i] > m)
            m = x[i];
    }
    return m;
}

/* The NaN x86 returns for a NaN operand x: x with the quiet bit set, sign and payload kept.
 * Used where two NaNs meet and numpy's choice of operand is pinned (S:271). */
static double nd_qnan(double x)
{
    uint64_t u;

    memcpy(&u, &x, sizeof u);
    u |= UINT64_C(0x0008000000000000);
    memcpy(&x, &u, sizeof x);
    return x;
}

/* _slam_coefs (S:417-429; facts K3). */
void fx_slam_coefs(int n, double lam, const double *w, const double *ev, double *c)
{
    int i;

    for (i = 0; i < n; i++) {
        double el = ev[i] + lam;                /* S:423 el = eigvals + lam (P1b-27: with two
                                                   NaN operands the kept payload is gcc's
                                                   choice, unreachable from fides) */
        if (el != 0.0)                          /* S:425 nz = el != 0 (a NaN el is nz) */
            c[i] = w[i] / el;                   /* S:426 c[nz] = w[nz] / el[nz] */
        else if (w[i] != 0.0)                   /* S:427 pole = ~nz & (w != 0): a NaN w too */
            c[i] = copysign(INFINITY, w[i]);    /* S:428 np.copysign(np.inf, w[pole]) */
        else
            c[i] = 0.0;                         /* S:424 np.zeros(w.shape): +0.0 */
    }
}

/* _dslam_coefs (S:432-443; facts K3). */
void fx_dslam_coefs(int n, double lam, const double *w, const double *ev, double *dc)
{
    int i;

    fx_slam_coefs(n, lam, w, ev, dc);           /* S:439 _slam_coefs(lam, w, eigvals) */
    for (i = 0; i < n; i++)
        dc[i] = -dc[i];                         /* S:439 unary minus: np.negative, a sign flip */
    for (i = 0; i < n; i++) {
        double el = ev[i] + lam;                /* S:438 el = eigvals + lam */
        if (el != 0.0)                          /* S:440 nz = el != 0 */
            dc[i] = dc[i] / el;                 /* S:442 dc[nz] /= el[nz] (in place) */
    }
}

/* slam (S:446-468; facts §6.7). */
void fx_slam(int n, double lam, const double *w, const double *ev, const double *Z, double *s,
             double *work)
{
    fx_slam_coefs(n, lam, w, ev, work);         /* S:468 _slam_coefs(lam, w, eigvals) */
    fx_np_matvec(FX_COL, n, n, Z, work, 1, s);  /* S:468 eigvecs.dot(c): eigvecs is numpy's
                                                   F-ordered v (eigh-5): dgemv(ColMajor,
                                                   NoTrans); n == 1: Z[0] * c[0] */
}

/* secular (S:493-528; facts K3, B8, O13). */
double fx_secular(int n, double lam, const double *w, const double *ev, double delta,
                  double *work)
{
    double sn;

    if (n < 1)                                  /* C-only: fides' np.min of an empty eigvals
                                                   raises ValueError (unreachable: solve_nd
                                                   has n >= 1); nothing is read */
        return INFINITY;
    if (lam < -np_min(n, ev))                   /* S:522 lam < -np.min(eigvals): false for a
                                                   NaN min or a NaN lam */
        return INFINITY;                        /* S:523 np.inf */
    fx_slam_coefs(n, lam, w, ev, work);         /* S:524 _slam_coefs(lam, w, eigvals) */
    sn = fx_np_norm(n, work, 1, NULL);          /* S:524 norm(...): unscaled sqrt(dot) (H4) */
    if (sn > 0)                                 /* S:525 (a NaN sn is not > 0) */
        return 1.0 / sn - 1.0 / delta;          /* S:526 (1 / sn) - (1 / delta): an np.float64
                                                   delta of 0.0 gives inf, never
                                                   ZeroDivisionError (P8, O13) */
    return INFINITY;                            /* S:528 np.inf */
}

/* dsecular (S:531-567; facts K3, §6.7). delta is an argument of the Python function that
 * its body never reads. */
double fx_dsecular(int n, double lam, const double *w, const double *ev, double delta,
                   double *work)
{
    double *c = work, *dc = work + n, sn;
    int i;

    (void) delta;
    fx_slam_coefs(n, lam, w, ev, c);            /* S:560 c = _slam_coefs(lam, w, eigvals) */
    fx_dslam_coefs(n, lam, w, ev, dc);          /* S:561 dc = _dslam_coefs(lam, w, eigvals) */
    sn = fx_np_norm(n, c, 1, NULL);             /* S:562 sn = norm(c) */
    if (sn > 0) {                               /* S:563 (no lam guard, unlike secular) */
        for (i = 0; i < n; i++)
            c[i] = c[i] / sn;                   /* S:565 c / sn, evaluated first */
        for (i = 0; i < n; i++)
            dc[i] = dc[i] / sn;                 /* S:565 dc / sn */
        return (-fx_np_dot(n, c, 1, dc, 1)) / sn;   /* S:565 -(c / sn).dot(dc / sn) / sn:
                                                       the call binds tighter than the unary
                                                       minus, the minus tighter than / */
    }
    return INFINITY;                            /* S:567 np.inf */
}

double fx_secular_cb(double lam, void *args)
{
    const fx_secular_args *a = args;

    return fx_secular(a->n, lam, a->w, a->ev, a->delta, a->work);
}

double fx_dsecular_cb(double lam, void *args)
{
    const fx_secular_args *a = args;

    return fx_dsecular(a->n, lam, a->w, a->ev, a->delta, a->work);
}

const char *fx_step_type_name(int step_type)
{
    switch (step_type) {
    case FX_STEP_ZERO: return "zero";
    case FX_STEP_POSDEF: return "posdef";
    case FX_STEP_INDEF: return "indef";
    case FX_STEP_HARD: return "hard";
    default: return NULL;
    }
}

/* solve_nd_trust_region_subproblem (S:104-273). The scratch is one allocation (P1b-7):
 * S, Z, G (n x n each, column-major), then eigvals, w, shifted, c, the 2n of the root-finder
 * work, the step, wmin and v (n each), then n ints for the degenerate indices. */
int fx_solve_nd_trust_region_subproblem(int n, const double *b, const double *g, double delta,
                                        double *s, int *step_type, int *path)
{
    size_t nn, ndbl;
    double *mem = NULL, *S, *Z, *G, *ev, *w, *sh, *c, *work, *st, *wmin, *v;
    const double *vp;
    double mineig, muinit, X, mu_lo, mu_hi, mutol, r, M, thr, sigma, nw;
    fx_secular_args args;
    int flags = 0, status = FIDES_OK, type = FX_STEP_ZERO, jmin, d, i, j, nb;
    int *deg;

    if (n < 1) {                                /* P1b-6: C-only (fides returns zeros for
                                                   delta == 0, else eigh raises) */
        status = FIDES_ERR_UNSUPPORTED;
        goto done;
    }
    if (delta == 0) {                           /* S:152 delta == 0: -0.0 too, NaN not */
        for (i = 0; i < n; i++)
            s[i] = 0.0;                         /* S:153 np.zeros(g.shape): +0.0 */
        *step_type = FX_STEP_ZERO;              /* S:153 'zero' */
        goto done;
    }

    nn = (size_t) n * (size_t) n;
    ndbl = 3 * nn + 9 * (size_t) n;
    mem = malloc(ndbl * sizeof(double) + (size_t) n * sizeof(int));
    if (mem == NULL) {
        status = FIDES_ERR_NOMEM;
        goto done;
    }
    S = mem;
    Z = S + nn;
    G = Z + nn;
    ev = G + nn;
    w = ev + n;
    sh = w + n;
    c = sh + n;
    work = c + n;                               /* 2n: the secular / dsecular scratch */
    st = work + 2 * (size_t) n;
    wmin = st + n;
    v = wmin + n;
    deg = (int *) (mem + ndbl);

    /* S:163 eigvals, eigvecs = linalg.eigh(0.5 * (b + b.T)): one addition, then one
     * product, per element (eigh-6), into a column-major scratch; b(i, j) = b[i*n + j], and
     * an F-ordered b read as this buffer gives the same S (the commuted addition is
     * bitwise equal for non-NaN operands; a NaN fails the finiteness check either way). */
    for (j = 0; j < n; j++)
        for (i = 0; i < n; i++)
            S[(size_t) j * n + i] = 0.5 * (b[(size_t) i * n + j] + b[(size_t) j * n + i]);
    status = fx_sp_eigh(FX_COL, n, S, ev, Z);   /* FIDES_ERR_VALUE for a non-finite S
                                                   (eigh-7), FIDES_ERR_LINALG for INFO != 0
                                                   (eigh-8): both uncaught in fides */
    if (status != FIDES_OK)
        goto done;
    fx_np_matvec(FX_ROW, n, n, Z, g, 1, w);     /* S:164 eigvecs.T.dot(g): eigvecs.T is the
                                                   C-ordered view of Z (§6.7); n == 1:
                                                   Z[0] * g[0] */
    for (i = 0; i < n; i++)
        w[i] = -w[i];                           /* S:164 unary minus of the product */
    jmin = fx_np_argmin(n, ev, 1);              /* S:165 eigvals.argmin() (0 for dsyevr's
                                                   ascending output, K8) */
    mineig = ev[jmin];                          /* S:166 */

    if (mineig > 0) {                           /* S:178 */
        fx_slam(n, 0.0, w, ev, Z, st, c);       /* S:179 slam(0, w, eigvals, eigvecs) */
        if (fx_np_norm(n, st, 1, NULL) <= delta * ND_NORM_BOUND) {     /* S:180 */
            type = FX_STEP_POSDEF;              /* S:182 'posdef' */
            goto ok;
        }
        flags |= FX_SND_POSDEF_OUTSIDE;
        muinit = mineig;                        /* S:184 */
    } else {
        muinit = 0.0;                           /* S:186 the int 0 */
    }

    for (i = 0; i < n; i++)
        sh[i] = ev[i] - mineig;                 /* S:191 shifted = eigvals - mineig */
    args.n = n;                                 /* S:192 args = (w, shifted, eigvecs, delta) */
    args.w = w;
    args.ev = sh;
    args.delta = delta;
    args.work = work;

    if (fx_secular(n, muinit, w, sh, delta, work) < 0) {   /* S:199 (NaN: false, so a NaN
                                                              delta or g goes to the hard
                                                              case, O13) */
        for (i = 0; i < n; i++)
            c[i] = fabs(w[i]) / delta - sh[i];  /* S:203 np.abs(w) / delta - shifted */
        X = np_max(n, c);                       /* S:203 np.max(...) */
        mu_lo = fx_py_max2(muinit, X);          /* S:203 max(muinit, X): the int 0 stays +0.0
                                                   unless X > 0; never NaN (K2) */
        mu_hi = fx_py_max2(mu_lo, fx_np_norm(n, w, 1, NULL) / delta);  /* S:204 */
        mutol = fx_py_max2(1e-12 * mu_lo, FX_NP_TINY);  /* S:206 max(1e-12 * mu_lo, tiny) */
        fx_slam_coefs(n, mu_lo, w, sh, c);      /* S:210 _slam_coefs(mu_lo, w, shifted) */
        if (isfinite(fx_np_norm(n, c, 1, NULL))) {     /* S:210 np.isfinite(norm(...)):
                                                          false at a pole of mu_lo */
            status = fx_newton(fx_secular_cb, fx_dsecular_cb, &args, mu_lo, mutol, 1e-12, 100,
                               &r, NULL, NULL, NULL);   /* S:212-220 newton(secular, mu_lo,
                                                           dsecular, tol=mutol, rtol=1e-12,
                                                           maxiter=100, args=args) (N2, N6) */
            if (status == FIDES_OK) {
                fx_slam(n, r, w, sh, Z, st, c); /* S:221 slam(r, w, shifted, eigvecs) */
                if (fx_np_norm(n, st, 1, NULL) <= delta * ND_NORM_BOUND) {     /* S:222 */
                    flags |= FX_SND_NEWTON_OK;
                    type = FX_STEP_INDEF;       /* S:226 'indef' */
                    goto ok;
                }
                flags |= FX_SND_NEWTON_NORM_TOO_LARGE;
            } else if (status == FIDES_ERR_RUNTIME) {  /* S:227 except RuntimeError: pass */
                flags |= FX_SND_NEWTON_RUNTIME;
                status = FIDES_OK;
            } else {
                goto done;                      /* not caught at S:227 (P1b-13): e.g. the
                                                   ValueError of tol <= 0 or of the hook */
            }
        } else {
            flags |= FX_SND_NEWTON_SKIPPED_POLE;
        }
        /* S:229-248: try ... except (RuntimeError, ValueError): pass */
        if (fx_secular(n, mu_hi, w, sh, delta, work) <= 0) {   /* S:230 */
            r = mu_hi;                          /* S:232 */
            flags |= FX_SND_MU_HI_ROOT;
        } else {
            status = fx_brentq(fx_secular_cb, &args, mu_lo, mu_hi, mutol, FX_NP_RTOL4, 500,
                               &r, NULL, NULL, NULL);   /* S:234-242 brentq(secular, mu_lo,
                                                           mu_hi, xtol=mutol, rtol=4 *
                                                           np.spacing(1), maxiter=500,
                                                           args=args) (B2-B7) */
            if (status == FIDES_ERR_RUNTIME) {  /* S:247 RuntimeError */
                flags |= FX_SND_BRENTQ_RUNTIME;
                status = FIDES_OK;
                goto hard;
            }
            if (status == FIDES_ERR_VALUE) {    /* S:247 ValueError */
                flags |= FX_SND_BRENTQ_VALUE;
                status = FIDES_OK;
                goto hard;
            }
            if (status != FIDES_OK)
                goto done;                      /* not caught at S:247 (P1b-13) */
            flags |= FX_SND_BRENTQ_OK;
        }
        fx_slam(n, r, w, sh, Z, st, c);         /* S:243 slam(r, w, shifted, eigvecs) */
        if (fx_np_norm(n, st, 1, NULL) <= delta * ND_NORM_BOUND) {     /* S:244 */
            flags |= FX_SND_RET_INDEF_2ND;
            type = FX_STEP_INDEF;               /* S:246 'indef' */
            goto ok;
        }
        flags |= FX_SND_2ND_NORM_TOO_LARGE;
    } else {
        flags |= FX_SND_SECULAR_GE0;
    }

hard:
    flags |= FX_SND_HARD;
    for (i = 0; i < n; i++)
        c[i] = fabs(ev[i]);                     /* S:253 np.abs(eigvals) */
    M = np_max(n, c);                           /* S:253 np.max(...) */
    thr = FX_NP_EIG_RTOL * M;                   /* S:253 EIG_RTOL * ... (np.float64, K1) */
    d = 0;
    for (i = 0; i < n; i++)
        if (sh[i] <= thr)                       /* S:253 degenerate = shifted <= ...; d >= 1:
                                                   shifted[jmin] is +0.0 (K8) */
            deg[d++] = i;
    for (j = 0; j < d; j++)
        wmin[j] = w[deg[j]];                    /* S:254 wmin = w[degenerate]: a copy, index
                                                   order */
    for (j = 0; j < d; j++)
        w[deg[j]] = 0.0;                        /* S:255 w[degenerate] = 0: w itself is
                                                   mutated (+0.0) */
    fx_slam(n, 0.0, w, sh, Z, st, c);           /* S:256 slam(0, w, shifted, eigvecs) */
    if (fx_np_norm(n, st, 1, NULL) > delta) {   /* S:257 */
        double q = delta / fx_np_norm(n, st, 1, NULL);   /* S:260 delta / norm(s) */
        for (i = 0; i < n; i++)
            st[i] = st[i] * q;                  /* S:260 s *= ...: in place */
        flags |= FX_SND_HARD_SCALED;
    }
    sigma = sqrt(fx_py_max2(fx_pow2(delta) - fx_pow2(fx_np_norm(n, st, 1, NULL)), 0.0));
                                                /* S:266 np.sqrt(max(delta**2 - norm(s)**2,
                                                   0)): np.float64 powers (H7), the builtin
                                                   max keeps -0.0 and NaN and turns a
                                                   negative value into the int 0, whose
                                                   sqrt is +0.0 (K4); a Python-float delta
                                                   above ~1.34e154 would raise
                                                   OverflowError in fides (not modelled, P8) */
    nw = fx_np_norm(d, wmin, 1, NULL);          /* S:267 norm(wmin) */
    if (nw > 0) {                               /* S:267 (a NaN norm is not > 0) */
        flags |= FX_SND_HARD_WMIN;
        if (d == 1) {                           /* S:268 eigvecs[:, degenerate] is (n, 1):
                                                   the contiguous column; n >= 2: daxpy on a
                                                   zeroed v; n == 1: Z[0] * wmin[0] */
            fx_np_matvec(FX_COL, n, 1, Z + (size_t) deg[0] * n, wmin, 1, v);
        } else {                                /* d >= 2: numpy's F-ordered gather, strides
                                                   (8, 8n), then dgemv(ColMajor) (§6.7) */
            for (j = 0; j < d; j++)
                memcpy(G + (size_t) j * n, Z + (size_t) deg[j] * n,
                       (size_t) n * sizeof(double));
            fx_np_matvec(FX_COL, n, d, G, wmin, 1, v);
        }
        nw = fx_np_norm(d, wmin, 1, NULL);      /* S:268 norm(wmin), evaluated again */
        for (i = 0; i < n; i++)
            v[i] = v[i] / nw;                   /* S:268 .dot(wmin) / norm(wmin): a division */
        vp = v;
    } else {
        vp = Z + (size_t) jmin * n;             /* S:270 eigvecs[:, jmin]: the contiguous
                                                   column of the F-ordered eigvecs (eigh-5) */
    }
    /* S:271 s = s + sigma * v: the product first, then the sum (two roundings, no FMA).
     * Two NaN operands: numpy 2.5.4 on AVX512F (FT3) keeps sigma's NaN in the np.float64
     * times array product at every position, and in the array sum the first operand's (s)
     * at i < nb and the second's (sigma * v) at i >= nb, nb = n if n < 8 else n - n % 8 (its
     * 8-lane body; critic probes probe6 and probe8 in runs/p1b-draft/t6-fid/fid). gcc emits
     * the product as the destination of addsd, so the plain sum would keep the product's
     * NaN everywhere: the choice is explicit. */
    nb = (n < 8) ? n : n - n % 8;
    for (i = 0; i < n; i++) {
        double p, a = st[i];

        p = (isnan(sigma) && isnan(vp[i])) ? nd_qnan(sigma) : sigma * vp[i];
                                                /* S:271 sigma * v */
        st[i] = (isnan(a) && isnan(p)) ? nd_qnan(i < nb ? a : p) : a + p;
                                                /* S:271 s + (sigma * v) */
    }
    type = FX_STEP_HARD;                        /* S:273 'hard' */

ok:
    memcpy(s, st, (size_t) n * sizeof(double));
    *step_type = type;
done:
    free(mem);
    if (path != NULL)
        *path = flags;                          /* every return: the flags reached so far */
    return status;
}
