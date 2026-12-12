/* fidesc 1-D trust-region subproblem (P1b Task 5): fides 0.8.2 (d6bb20b)
 * fides/subproblem.py:17-92 (S:, installed md5 bb861a8548b6e42ec0cfefc951f77454).
 *
 * - fx_quadratic_form                         S:17-28  quadratic_form(q, p, x)
 * - fx_solve_1d_trust_region_subproblem       S:31-71
 * - fx_get_1d_trust_region_boundary_solution  S:74-92
 *
 * Plan docs/plans/2026-11-17-p1b-subproblem.md, Task 5; contract
 * docs/plans/2026-11-17-p1b-interfaces.md §2.5 (P1b-2, P1b-4..7, P1b-14); facts
 * docs/plans/2026-11-17-p1b-scout-facts.md §6.4 (D1), §6.5 (D2), §6.6, §7 (C13), §8, §9;
 * decisions P8, P9, P11.
 *
 * Translation rules applied to every line below (plan, "Translate literally"):
 * - Every numpy product is a P1a/P1b dot twin with numpy's operand order, layout and
 *   stride: fx_np_dot (the length-1 plain product keeps the LEFT operand, H11; n > 1 is
 *   0.0 + ddot, H13), fx_np_matvec and fx_np_vecmat_l (the layout picks the dgemv kernel,
 *   H2, decision P9: b and q are FX_COL at runtime, FX_ROW in fides' tests, and the two
 *   give other bits, census E3).
 * - The search direction s keeps its element stride incs in every ddot and dgemv and in
 *   every elementwise loop; it is never compacted (P9, facts §6.5: 705 to 1,604 of 8,000
 *   draws differ when copied; incs is 2n for TRStep2D's eig column, st:356/:368/:278).
 * - Every elementwise numpy operation and every np.float64 / Python float scalar
 *   operation is one C operation in the Python operand order, rounded on its own
 *   (-ffp-contract=off: no FMA, no reassociation).
 * - b_coef**2 is fx_pow2 (an np.float64 power is libm pow, H7); the builtin max is
 *   fx_py_max2 (H8, C13: a NaN and a -0.0 first operand are kept, a negative one gives
 *   the Python float 0.0); np.argmin is fx_np_argmin (the first NaN, else the first
 *   minimum).
 * - None of the three raises in fides (facts §9): a zero or NaN denominator gives inf or
 *   NaN without ZeroDivisionError, because one operand is always an np.float64; a
 *   Python-float delta overflows to inf in delta * delta without OverflowError (S:77-79).
 *   C never tests FP flags (D9).
 * - Return values (P11, facts §8): s1d's fresh (1,)-array is one double, b1d's np.float64
 *   or Python float 0.0 is a double (the 0.0 is +0.0).
 * - The C-only checks come first, in this order: a layout other than FX_ROW / FX_COL or
 *   incs < 1 -> FIDES_ERR_VALUE, then n < 1 -> FIDES_ERR_UNSUPPORTED (P1b-5, P1b-6), then
 *   the allocation (FIDES_ERR_NOMEM, P1b-7). Outputs are written only on FIDES_OK. */
#include <math.h>
#include <stdlib.h>

#include "fidesc_internal.h"
#include "pyops.h"

static int bad_layout(int layout)
{
    return layout != FX_ROW && layout != FX_COL;
}

/* S:28 `return 0.5 * x.T.dot(q).dot(x) + p.T.dot(x)` (facts §6.4, D1). Bytecode order:
 * x.T.dot(q) (x is 1-D, so x.T is x itself: r.dot(A) with the vector LEFT, numpy's
 * vector . matrix branch on q's own layout, fx_np_vecmat_l), then .dot(x) with that
 * result LEFT, then 0.5 * (...), then p.T.dot(x) with p LEFT, then the np.float64 add
 * (0.5 * v1) + v2. x and p are contiguous (C3); t holds n doubles.
 * Hazard (NaN payload): when v1 and v2 are both NaN, numpy's np.float64 add keeps v2's
 * payload. gcc 8.4.1 -O2 compiles the add below to `addsd` with v2 in the destination
 * register, which keeps it too; the source order cannot pin this (v2 + 0.5 * v1 compiles
 * to the same instruction). Guarded by test_quadratic_form_final_add_and_layouts. */
static double qf_value(int qlayout, int n, const double *q, const double *p, const double *x,
                       double *t)
{
    double v1, v2;

    fx_np_vecmat_l(qlayout, n, n, x, q, t);   /* x.T.dot(q) (H2: q's layout picks the kernel) */
    v1 = fx_np_dot(n, t, 1, x, 1);            /* .dot(x): t LEFT (H11 at n == 1, H13) */
    v2 = fx_np_dot(n, p, 1, x, 1);            /* p.T.dot(x): p LEFT */
    return 0.5 * v1 + v2;                     /* (0.5 * v1) + v2, two roundings */
}

/* S:75-92, get_1d_trust_region_boundary_solution(b, g, s, s0, delta) (facts §6.6, §7,
 * §8): the step t along s from s0 to the trust-region boundary with the lower model
 * value. work holds 2n doubles (x_j and the qf scratch). Writes *t and returns the
 * FX_B1D_* path (contract §6.4: aux0; else nan_qs, root0_tie, root0, root1 from qs). */
static int b1d_value(int blayout, int n, const double *b, const double *g, const double *s,
                     int incs, const double *s0, double delta, double *work, double *t)
{
    double *x = work, *tq = work + n;
    double a, b_coef, c, aux, ts[2], qs[2];
    int i, j;

    /* S:75 a = np.dot(s, s) (both operands the strided s) */
    a = fx_np_dot(n, s, incs, s, incs);
    /* S:76 b_coef = 2 * np.dot(s0, s): s0 LEFT; the int 2 is 2.0 times an np.float64 */
    b_coef = 2.0 * fx_np_dot(n, s0, 1, s, incs);
    /* S:79 c = np.dot(s0, s0) - delta * delta: delta * delta is one multiply for a Python
     * float and for an np.float64 alike (inf on overflow, no OverflowError; P8). A Python
     * int delta, which fides squares exactly, is outside this (src/options.c, Domain). */
    c = fx_np_dot(n, s0, 1, s0, 1) - delta * delta;
    /* S:83-85 aux = b_coef + math.copysign(np.sqrt(max(b_coef**2 - 4 * a * c, 0.0)),
     * b_coef): b_coef**2 is the np.float64 power fx_pow2 (H7; never b_coef * b_coef by
     * construction, although equal on 1,000,000 draws, p0-facts); 4 * a * c is
     * (4 * a) * c; max is the builtin (fx_py_max2, H8, C13: a NaN or -0.0 discriminant is
     * kept, a negative one is clamped to the Python float 0.0, O18); np.sqrt keeps -0.0
     * and a NaN payload; math.copysign takes b_coef's sign bit (a NaN b_coef too). */
    aux = b_coef + copysign(sqrt(fx_py_max2(fx_pow2(b_coef) - (4.0 * a) * c, 0.0)), b_coef);
    /* S:86 `if aux == 0`: -0.0 compares equal; a NaN aux does not */
    if (aux == 0.0) {
        *t = 0.0;                             /* S:89 the Python float 0.0: +0.0, even for aux -0.0 */
        return FX_B1D_AUX0;
    }
    /* S:90 ts = [-aux / (2 * a), -2 * c / aux]: unary minus first (a sign flip), the int
     * 2 times a, then the true division; -2 * c is the folded constant -2 times c, then
     * / aux. a == 0 or aux NaN give inf / NaN (np.float64 division, no exception). */
    ts[0] = (-aux) / (2.0 * a);
    ts[1] = (-2.0 * c) / aux;
    /* S:91 qs = [quadratic_form(b, g, s0 + t * s) for t in ts]: elementwise t * s (the
     * strided s), then s0 + that (s0 LEFT), then the qf of S:28 on b's layout (the C vs F
     * layout can flip a near-tie of the argmin, facts §6.6, so it is never assumed). */
    for (j = 0; j < 2; j++) {
        for (i = 0; i < n; i++)
            x[i] = s0[i] + ts[j] * s[(size_t) i * (size_t) incs];
        qs[j] = qf_value(blayout, n, b, g, x, tq);
    }
    /* S:92 return ts[np.argmin(qs)]: the first NaN wins, else the first minimum (a tie,
     * -0.0 against +0.0 included, keeps index 0). */
    *t = ts[fx_np_argmin(2, qs, 1)];
    if (isnan(qs[0]) || isnan(qs[1]))
        return FX_B1D_NAN_QS;
    if (qs[0] == qs[1])
        return FX_B1D_ROOT0_TIE;
    return (qs[0] < qs[1]) ? FX_B1D_ROOT0 : FX_B1D_ROOT1;
}

int fx_quadratic_form(int qlayout, int n, const double *q, const double *p, const double *x,
                      double *qf)
{
    double *t, v;

    if (bad_layout(qlayout))
        return FIDES_ERR_VALUE;
    if (n < 1)
        return FIDES_ERR_UNSUPPORTED;
    t = malloc((size_t) n * sizeof *t);
    if (t == NULL)
        return FIDES_ERR_NOMEM;
    v = qf_value(qlayout, n, q, p, x, t);
    free(t);
    *qf = v;
    return FIDES_OK;
}

/* S:71 `return tau * np.ones((1,))`: the one element of the fresh array is tau * 1.0
 * (exact for every tau that reaches it: arithmetic results and the Python float 0.0,
 * never a signalling NaN). */
static int s1d_return(double tau_value, int code, double *tau, int *path)
{
    *tau = tau_value * 1.0;
    if (path != NULL)
        *path = code;
    return FIDES_OK;
}

int fx_solve_1d_trust_region_subproblem(int blayout, int n, const double *b, const double *g,
                                        const double *s, int incs, double delta,
                                        const double *s0, double *tau, int *path)
{
    double *work, *bs, *v, *u;
    double a, b_coef, minq, t;
    int i;

    if (bad_layout(blayout) || incs < 1)
        return FIDES_ERR_VALUE;
    if (n < 1)
        return FIDES_ERR_UNSUPPORTED;
    /* S:52-53 `if delta == 0.0: return delta * np.ones((1,))`: -0.0 counts and stays
     * -0.0 (census E4: 8000000000000000), before any product. */
    if (delta == 0.0)
        return s1d_return(delta, FX_S1D_DELTA0, tau, path);
    /* S:55-56 `if np.array_equal(s, np.zeros_like(s)): return np.zeros((1,))`:
     * array_equal is (s == 0).all() (numpy numeric.py:2537): -0.0 counts as zero, a NaN
     * does not; the result is np.zeros' +0.0. */
    for (i = 0; i < n; i++)
        if (!(s[(size_t) i * (size_t) incs] == 0.0))
            break;
    if (i == n) {
        *tau = 0.0;
        if (path != NULL)
            *path = FX_S1D_S_ZERO;
        return FIDES_OK;
    }
    /* bs, v, u: n doubles each; the boundary branch reuses the first 2n (bs and v are
     * not read after S:65) as b1d_value's work. */
    work = malloc((size_t) 3 * (size_t) n * sizeof *work);
    if (work == NULL)
        return FIDES_ERR_NOMEM;
    bs = work;
    v = work + n;
    u = work + 2 * (size_t) n;
    /* S:58 a = 0.5 * b.dot(s).dot(s): the matrix . vector product on b's layout with s's
     * own stride (H2, P9), then the dot with that product LEFT, then 0.5 * (...). */
    fx_np_matvec(blayout, n, n, b, s, incs, bs);
    a = 0.5 * fx_np_dot(n, bs, 1, s, incs);
    /* S:59-60: `isinstance(a, float)` is true for the np.float64 a (a float subclass), so
     * a[0, 0] never runs. */
    /* S:61 b_coef = s.T.dot(b.dot(s0) + g): b.dot(s0) on b's layout, + g elementwise
     * (the product LEFT), then the dot with s LEFT (s.T of a 1-D s is s). */
    fx_np_matvec(blayout, n, n, b, s0, 1, v);
    for (i = 0; i < n; i++)
        v[i] = v[i] + g[i];
    b_coef = fx_np_dot(n, s, incs, v, 1);    /* s LEFT (only a > 0 reads it, and then s
                                                 holds no NaN: the order cannot show) */
    /* S:65 `if a > 0 and norm((minq := -b_coef / (2 * a)) * s + s0) <= delta`: `and`
     * short-circuits (no minq for a <= 0 or NaN); minq is the unary minus of b_coef, then
     * ONE division by (2.0 * a) (never (-b_coef) / a * 0.5: b_coef / a can overflow where
     * b_coef / (2 * a) does not; never (-0.5 * b_coef) / a: halving an odd subnormal
     * rounds); minq * s elementwise (strided s), then + s0 (two roundings, no FMA); the
     * norm is numpy's unscaled sqrt(dot(u, u)) of the contiguous result (H4: it overflows
     * to inf above ~1.34e154, so neither fx_sp_norm nor dot(u, u) <= delta * delta);
     * <= is false for NaN. */
    if (a > 0.0) {
        minq = (-b_coef) / (2.0 * a);
        for (i = 0; i < n; i++)
            u[i] = minq * s[(size_t) i * (size_t) incs] + s0[i];
        if (fx_np_norm(n, u, 1, NULL) <= delta) {
            free(work);
            return s1d_return(minq, FX_S1D_INTERIOR, tau, path);   /* S:67 tau = minq */
        }
    }
    /* S:69 tau = get_1d_trust_region_boundary_solution(b, g, s, s0, delta): the internal
     * call through the fides.subproblem global (C1); its Python 0.0 times 1.0 stays +0.0. */
    (void) b1d_value(blayout, n, b, g, s, incs, s0, delta, work, &t);
    free(work);
    return s1d_return(t, FX_S1D_BOUNDARY, tau, path);
}

int fx_get_1d_trust_region_boundary_solution(int blayout, int n, const double *b,
                                             const double *g, const double *s, int incs,
                                             const double *s0, double delta, double *t,
                                             int *path)
{
    double *work, r;
    int code;

    if (bad_layout(blayout) || incs < 1)
        return FIDES_ERR_VALUE;
    if (n < 1)
        return FIDES_ERR_UNSUPPORTED;
    work = malloc((size_t) 2 * (size_t) n * sizeof *work);
    if (work == NULL)
        return FIDES_ERR_NOMEM;
    code = b1d_value(blayout, n, b, g, s, incs, s0, delta, work, &r);
    free(work);
    *t = r;
    if (path != NULL)
        *path = code;
    return FIDES_OK;
}
