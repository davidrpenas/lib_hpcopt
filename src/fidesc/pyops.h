/* numpy / Python scalar semantics for fidesc (P1a plan, Task 2).
 *
 * Every helper reproduces, bit for bit, one numpy 2.5.4 / CPython 3.12.16 expression
 * that fides 0.8.2 (d6bb20b) evaluates; harness/tests/test_c_pyops.py checks each one
 * through its exported twin fx_l0_<name> (src/pyops_export.c) against the real
 * expression, on random bit patterns and on +-0, +-inf, quiet/negative/signalling NaNs
 * with payloads, subnormals, DBL_MIN and DBL_MAX.
 *
 * Rules (binding for every P1 unit):
 * - fides code that uses one of these expressions calls the helper; it never
 *   open-codes fmax/fmin/copysign variants (Appendix T H8). fmin/fmax are banned:
 *   not even np.nanmin is fmin (fx_np_nanmin2).
 * - Included by the .c files that need it, never by fidesc_internal.h.
 * - Built with -ffp-contract=off -fno-fast-math -fno-builtin-pow (Makefile CFLAGS): no
 *   contraction, no reassociation, IEEE comparisons with NaN, pow kept as a call.
 * - Hazard ids: Appendix T §8.1 (H*), Appendix T §0 (C*), Appendix C (E*, must-verify *),
 *   docs/reports/p0-facts.md (corr. *). */
#ifndef FIDESC_PYOPS_H
#define FIDESC_PYOPS_H

#include <math.h>
#include <stdint.h>
#include <string.h>

/* ---- constants (Appendix T §3.5 row "np.finfo"; all exact powers or exact products) ---- */
#define FX_NP_EPS 0x1p-52                /* np.spacing(1) == np.finfo(float).eps
                                            (minimize.py:938; steps.py:327, :362;
                                            hessian_approximation.py:518) */
#define FX_NP_SQRT_EPS 0x1p-26           /* np.sqrt(np.spacing(1)), exact
                                            (minimize.py:901; hessian_approximation.py:230, :302) */
#define FX_NP_TINY 0x1p-1022             /* np.finfo(float).tiny == DBL_MIN (subproblem.py:206) */
#define FX_NP_EIG_RTOL (10.0 * 0x1p-52)  /* 10 * np.spacing(1), exact (subproblem.py:101 EIG_RTOL, :406) */
#define FX_NP_RTOL4 (4.0 * 0x1p-52)      /* 4 * np.spacing(1), exact (subproblem.py:239) */

/* ---- bit access (memcpy: no aliasing UB, compiles to one movq) ------------------------- */
static inline uint64_t fx_dbits(double x)
{
    uint64_t u;
    memcpy(&u, &x, sizeof u);
    return u;
}

static inline double fx_dfrom(uint64_t u)
{
    double x;
    memcpy(&x, &u, sizeof x);
    return x;
}

/* numpy's NPY_NAN and np.nan: the positive quiet NaN without payload. */
static inline double fx_np_nan(void)
{
    return fx_dfrom(UINT64_C(0x7ff8000000000000));
}

/* ---- builtin max / min (CPython bltinmodule.c min_max) -------------------------------- */
/* max(a, b): the first item is kept unless the next compares greater (Py_GT), so a NaN
 * in a is kept, a NaN in b is dropped and a +-0 tie returns a (H8). The result is the
 * operand itself: NaN payloads pass unchanged.
 * Sites: minimize.py:510, :824; steps.py:242, :273; subproblem.py:84, :203, :204, :206,
 * :266, :358. */
static inline double fx_py_max2(double a, double b)
{
    return (b > a) ? b : a;
}

/* min(a, b): (b < a) ? b : a, same rules (H8). Sites: minimize.py:815; steps.py:242, :427. */
static inline double fx_py_min2(double a, double b)
{
    return (b < a) ? b : a;
}

/* ---- np.maximum / np.minimum (float64 loops, SIMD body and tail alike) ----------------- */
/* np.maximum(a, b): a NaN in a wins (with its payload), else a NaN in b; a +-0 tie
 * returns the SECOND operand (p0-facts corr. 5, superseding Appendix T §3.5's `>=`).
 * Both NaN: a. Sites: minimize.py:964 (with the Python float 1.0 first), :994;
 * subproblem.py:377 (Python float 0.0 second: a -0.0 slack becomes +0.0). */
static inline double fx_np_maximum(double a, double b)
{
    return (a > b || isnan(a)) ? a : b;
}

/* np.minimum(a, b): (a < b || isnan(a)) ? a : b (corr. 5). Site: minimize.py:994. */
static inline double fx_np_minimum(double a, double b)
{
    return (a < b || isnan(a)) ? a : b;
}

/* ---- np.clip with array bounds (numpy clip.cpp _NPY_CLIP, Appendix T C2) --------------- */
/* t = _NPY_MAX(x, lo) = isnan(x) ? x : (x > lo ? x : lo);
 * r = _NPY_MIN(t, hi) = isnan(t) ? t : (t < hi ? t : hi).
 * A NaN in x wins, then a NaN in lo, then a NaN in hi; on a +-0 tie the bound wins
 * (clip(-0, +0, 1) is +0). Only the array-bound loop has this rule: numpy's scalar-bound
 * fast path keeps x on a tie and lets a NaN bound beat a NaN x. fides passes arrays
 * (sslb, ssub, steps.py:678-681). Site: steps.py:719. */
static inline double fx_np_clip(double x, double lo, double hi)
{
    double t = isnan(x) ? x : (x > lo ? x : lo);
    return isnan(t) ? t : (t < hi ? t : hi);
}

/* ---- np.spacing (npymath npy_spacing and _next(x, p = 1)) ------------------------------ */
/* _next(x, 1): NaN -> x; +-0 -> +min subnormal (p >= 0 always gives the positive one);
 * otherwise the magnitude grows by one ulp (the low 63 bits + 1, carrying into the
 * exponent); if that reaches the inf/NaN exponent, x + x (+-inf, the overflow). */
static inline double fx_np_next_away(double x)
{
    uint64_t u = fx_dbits(x);
    uint64_t mag = u & UINT64_C(0x7fffffffffffffff);

    if (mag > UINT64_C(0x7ff0000000000000))
        return x;                               /* NaN */
    if (mag == 0)
        return fx_dfrom(UINT64_C(1));           /* +-0 -> +5e-324 */
    u += 1;                                     /* lx += 1, carry into hx */
    if ((u & UINT64_C(0x7ff0000000000000)) == UINT64_C(0x7ff0000000000000))
        return x + x;                           /* overflow: +-inf */
    return fx_dfrom(u);
}

/* np.spacing(x): +-inf -> NPY_NAN (7ff8000000000000); else _next(x, 1) - x.
 * So: +-0 -> +5e-324 (not -5e-324 for -0); x < 0 -> a negative spacing; +-DBL_MAX ->
 * +-inf (H17: the margin of a bound at +-DBL_MAX is inf); NaN -> x - x (payload kept,
 * a signalling NaN comes back quiet). The same function serves the x >= 1 sites,
 * where it is nextafter(x, inf) - x.
 * Sites: minimize.py:963 (np.spacing(np.maximum(1.0, np.abs(bound)))); the spacing(1)
 * sites use FX_NP_EPS. */
static inline double fx_np_spacing(double x)
{
    if (isinf(x))
        return fx_np_nan();
    return fx_np_next_away(x) - x;
}

/* ---- np.sign and np.sign(g) + (g == 0) ------------------------------------------------- */
/* np.sign (float64 loop): x > 0 ? 1 : (x < 0 ? -1 : (x == 0 ? 0 : x)). +-0 -> +0.0; a NaN
 * comes back unchanged, payload and signalling bit included. */
static inline double fx_np_sign(double x)
{
    return x > 0 ? 1.0 : (x < 0 ? -1.0 : (x == 0 ? 0.0 : x));
}

/* np.sign(g) + (g == 0): the bool array is cast to 0.0 / 1.0 and added in its own pass.
 * g > 0 -> 1, g < 0 -> -1, g == +-0 -> 1, NaN -> NaN + 0.0 (payload kept, a signalling
 * NaN comes back quiet; Appendix T §3.5 wrote a plain NAN).
 * Sites: minimize.py:1050 (get_affine_scaling), steps.py:357. */
static inline double fx_np_sign_plus_eq0(double g)
{
    return fx_np_sign(g) + (g == 0 ? 1.0 : 0.0);
}

/* ---- np.nanmin of the two-element list [a, b] ----------------------------------------- */
/* numpy _nanfunctions_impl.nanmin on a list takes the slow path: NaNs replaced by +inf
 * (_replace_nan), np.amin of the two (the two-element minimum.reduce: the SECOND value
 * wins a +-0 tie), then the all-NaN case is overwritten with np.nan (canonical
 * 7ff8000000000000, with a RuntimeWarning in Python). This is NOT fmin: fmin(+0, -0)
 * is +0, np.nanmin([+0., -0.]) is -0 (Appendix T §3.5 / H8 / Appendix C must-verify 8
 * said fmin; the P0 open item "nanmin beyond the two trivial list cases" is settled
 * here). Sites: minimize.py:709, :744 (np.nanmin([delta * gamma1, nsx / 4])). */
static inline double fx_np_nanmin2(double a, double b)
{
    double a1, b1;

    if (isnan(a) && isnan(b))
        return fx_np_nan();
    a1 = isnan(a) ? INFINITY : a;
    b1 = isnan(b) ? INFINITY : b;
    return (a1 < b1) ? a1 : b1;
}

/* ---- np.argmin of a 1-D float64 array -------------------------------------------------- */
/* The first NaN wins; else the first minimum (strict <, so a +-0 tie keeps the earlier
 * index). n >= 1 (np.argmin of an empty array raises), inc >= 1 elements.
 * Sites: trust_region.py:181; subproblem.py:92, :165, :380, :408; steps.py:356. */
static inline int fx_np_argmin(int n, const double *a, int inc)
{
    int i, idx = 0;
    double mn = a[0];

    if (isnan(mn))
        return 0;
    for (i = 1; i < n; i++) {
        double v = a[(long) i * inc];
        if (isnan(v))
            return i;
        if (v < mn) {
            mn = v;
            idx = i;
        }
    }
    return idx;
}

/* ---- one entry of csc_matrix(np.diag(d)) . x ------------------------------------------ */
/* csc_matrix(np.diag(d)) stores only d != 0 (a -0.0 is dropped too); the matvec starts
 * from a zeroed output and adds data * x: d != 0 ? 0.0 + d*x : 0.0. A dropped entry
 * never forms 0*inf or 0*NaN; the 0.0 + turns -0 into +0 (H9, H13). A NaN d is stored.
 * Sites: minimize.py:508 (scaling.dot(grad)); trust_region.py:84 (sg = scaling.dot(g));
 * steps.py:282, :357, :442, :720 (scaling.dot(...)); steps.py:171-173, for the two
 * products of scaling * hess * scaling only: entry (i,j) is
 * fx_sp_diag_mul(d_j, fx_sp_diag_mul(d_i, H_ij)), never mirrored (Appendix C gap 2).
 * Not this helper: the + g_dscaling of steps.py:171-173 is scipy's _add_dense, an
 * F-ordered copy of the dense H' (an np.matrix) with H'_ii + g_ii added only where
 * g_ii != 0 and no 0.0 + (Appendix C must-verify 9); no pyops helper describes it.
 * trust_region.py:86 only builds g_dscaling (its zeros, -0.0 included, are dropped). */
static inline double fx_sp_diag_mul(double d, double x)
{
    return (d != 0.0) ? 0.0 + d * x : 0.0;
}

/* ---- np.float64 ** 2 -------------------------------------------------------------------- */
/* numpy's scalar power is npy_pow = libm pow, with no square fast path (Appendix C
 * must-verify 7; p0-facts: equal to pow(x, 2.0) on 200,000 draws). The pointer is read
 * through a volatile local, so GCC cannot fold pow(x, 2.0) into x*x (H7; the build adds
 * -fno-builtin-pow). Overflow gives inf (numpy warns). A Python float ** 2 is the same
 * value except that CPython raises OverflowError on overflow and returns a NaN operand
 * itself (pow quiets a signalling NaN).
 * Sites: steps.py:273 (norm(ss0) ** 2); subproblem.py:84 (b_coef**2), :266. */
static inline double fx_pow2(double x)
{
    double (*volatile p)(double, double) = pow;

    return p(x, 2.0);
}

/* ---- complex128 np.abs (p0-facts "complex128 absolute", superseding H15) -------------- */
/* a = |re|, b = |im|: inf if a or b is inf (even with a NaN); else, if re is NaN, the
 * canonical NaN 7ff8000000000000 (whatever im is); else, if only im is NaN, |im| quieted
 * (sign bit cleared, payload kept, quiet bit set); else +0.0 if both are 0; else
 * larger * sqrt(fma(q, q, 1)) with q = smaller / larger (libm fma: correctly rounded,
 * a call, never contracted). Not hypot (33,325 of 200,000 differ).
 * The NaN-in-im branch corrects p0-facts rule 2 ("always 7ff8000000000000"): numpy
 * 2.5.4 returns 7ff8000000000123 for (0, 7ff8000000000123), 7ff8000000000456 for
 * (1, fff8000000000456) and 7ff8000000000001 for (0, 7ff0000000000001), in the array and the 0-d path, at
 * every length and position (Task 2 probe). Unreachable in fides, whose eig rejects
 * non-finite input, but the helper is exact.
 * Site: steps.py:327 (np.max(np.abs(e)) of the eig eigenvalues; branch 3 matters for
 * a singular shess). */
static inline double fx_cabs(double re, double im)
{
    double a = fabs(re), b = fabs(im), larger, smaller, q;

    if (isinf(a) || isinf(b))
        return INFINITY;
    if (isnan(a))
        return fx_np_nan();
    if (isnan(b))
        return fx_dfrom(fx_dbits(b) | UINT64_C(0x0008000000000000));
    larger = (a > b) ? a : b;
    smaller = (a > b) ? b : a;
    if (larger == 0.0)
        return 0.0;
    q = smaller / larger;
    return larger * sqrt(fma(q, q, 1.0));
}

/* ---- np.ldexp(1.0, np.frexp(m)[1]) --------------------------------------------------- */
/* The power-of-two scale of CGStep (steps.py:415, m = np.max(np.abs(sg))): npy_frexp /
 * npy_ldexp are libm frexp / ldexp; frexp gives exponent 0 for +-0, +-inf and NaN, so
 * the scale is 1.0 there; m >= 2^1023 gives exponent 1024 and the scale is +inf (then
 * sg / scale is all zeros); subnormal m gives a subnormal scale (5e-324 -> 2^-1073).
 * The caller divides by the scale (Appendix T §3.5), never multiplies by its inverse. */
static inline double fx_np_frexp_scale(double m)
{
    int e;

    (void) frexp(m, &e);
    return ldexp(1.0, e);
}

/* ---- np.add.reduce of a 1-D float64 row ----------------------------------------------- */
/* numpy DOUBLE_pairwise_sum (loops_utils.h): n < 8: sequential from a zero start;
 * 8 <= n <= 128: eight accumulators seeded with the first eight values, stepped by 8,
 * combined ((r0+r1)+(r2+r3))+((r4+r5)+(r6+r7)), then the tail added in order;
 * n > 128: split at n2 = n/2 rounded down to a multiple of 8, both halves summed
 * recursively. The leaves of the split always have n >= 8, so the zero start of the
 * n < 8 branch (numpy writes -0.0 in recent versions) is only reached at the top,
 * where fx_np_add_reduce's 0.0 + makes both starts give the same bits.
 * inc is the element stride; a + i*inc is never formed for i >= n.
 * NaN payloads: bit-exact while every NaN that arises anywhere in the sum has the same
 * bits. A NaN arises from a NaN input or from inf - inf, and the infs of inf - inf
 * include those of finite partial sums that overflow (to +inf in one accumulator and
 * -inf in another), not only +-inf inputs. inf - inf alone always gives the x86 default
 * NaN fff8000000000000, so a row without NaN inputs is exact; a row with one NaN input
 * is exact unless an inf - inf also happens. When two different NaNs meet in one
 * addition, x86 keeps the first source operand's payload, and which operand that is was
 * chosen by the compiler of numpy's (vectorised) loop and of this one, freely, since +
 * commutes: about half of the two-NaN placements give the other payload (Task 2 probe;
 * one NaN input plus overflowing +-1.7e308 values: 1,026 of 9,036 rows). The result is
 * NaN either way. The only fides site sums squares (subproblem.py:333, a * a >= 0), so
 * no inf - inf can happen there and only NaN inputs make a NaN; with two of them the
 * payload is invisible too: a NaN anorm is only compared (cnorm > 0 is False) and its
 * row is dropped (:337-338). */
static inline double fx_np_pairwise_sum(const double *a, long n, long inc)
{
    if (n < 8) {
        double res = 0.0;
        long i;

        for (i = 0; i < n; i++)
            res += a[i * inc];
        return res;
    } else if (n <= 128) {
        double r[8], res;
        long i;
        int j;

        for (j = 0; j < 8; j++)
            r[j] = a[j * inc];
        for (i = 8; i < n - (n % 8); i += 8) {
            r[0] += a[(i + 0) * inc];
            r[1] += a[(i + 1) * inc];
            r[2] += a[(i + 2) * inc];
            r[3] += a[(i + 3) * inc];
            r[4] += a[(i + 4) * inc];
            r[5] += a[(i + 5) * inc];
            r[6] += a[(i + 6) * inc];
            r[7] += a[(i + 7) * inc];
        }
        res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        for (; i < n; i++)
            res += a[i * inc];
        return res;
    } else {
        long n2 = n / 2;

        n2 -= n2 % 8;
        return fx_np_pairwise_sum(a, n2, inc) + fx_np_pairwise_sum(a + n2 * inc, n - n2, inc);
    }
}

/* np.add.reduce(row) for a 1-D float64 row of n >= 0 elements with element stride inc,
 * and each row of np.add.reduce(s, axis=1) for a C-ordered 2-D s: the output starts at
 * the identity 0.0 and the reduce loop adds the pairwise sum of the whole row (no
 * chunking at the 8192-element buffer size: P0-style probe, n up to 70,000).
 * So a row of -0.0 sums to +0.0 (H13). Appendix T C5 is settled: identity 0.0, then
 * pairwise. Site: subproblem.py:333 (norm(a, axis=1) = sqrt(add.reduce(a*a, axis=1)),
 * Appendix C 17). */
static inline double fx_np_add_reduce(int n, const double *a, int inc)
{
    return 0.0 + fx_np_pairwise_sum(a, n, inc);
}

#endif /* FIDESC_PYOPS_H */
