/* P1c Task 2: elementwise, sparse and reduction operations of fides' step layer
 * (steps.py, trust_region.py, stepback.py), bit for bit with numpy 2.5.4 and scipy 1.18.1.
 * Contract docs/plans/2026-11-19-p1c-interfaces-start.md P1c-4, P1c-11, §2.1, §3. numpy's
 * loops as read in the 2.5.4 source (Task 2 Step 1): loops_arithm_fp.dispatch.c.src (X86_V3
 * on the login node) for + - * /, loops_minmax.dispatch.c.src (X86_V4) for min and max. */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#include "fidesc.h"
#include "fidesc_internal.h"
#include "pyops.h"

enum { FX_LEFT = 0, FX_RIGHT = 1 };
enum { FX_FORM_VV = 0, FX_FORM_SV = 1, FX_FORM_VS = 2 };
enum { FX_PART_SCALAR = 0, FX_PART_BODY = 1, FX_PART_TAIL = 2 };

/* Which operand's payload numpy keeps when both are NaN (P1c-11), per form (FX_FORM_*),
 * operator (FX_OP_*) and part of numpy's loop (FX_PART_*). Values: the table measured in
 * Task 2 Step 1 (the commit message of this task). */
static const signed char FX_K17[3][4][3] = {
    /* vv: add, sub, mul, div */
    { {FX_LEFT, FX_LEFT, FX_RIGHT}, {FX_LEFT, FX_LEFT, FX_LEFT},
      {FX_LEFT, FX_LEFT, FX_RIGHT}, {FX_LEFT, FX_LEFT, FX_LEFT} },
    /* sv */
    { {FX_LEFT, FX_LEFT, FX_LEFT}, {FX_LEFT, FX_LEFT, FX_LEFT},
      {FX_LEFT, FX_LEFT, FX_LEFT}, {FX_LEFT, FX_LEFT, FX_LEFT} },
    /* vs */
    { {FX_LEFT, FX_RIGHT, FX_RIGHT}, {FX_LEFT, FX_LEFT, FX_LEFT},
      {FX_LEFT, FX_RIGHT, FX_RIGHT}, {FX_LEFT, FX_LEFT, FX_LEFT} },
};

/* The part of numpy's float64 + - * / loop that computes element i of an n-element call
 * (loops_arithm_fp.dispatch.c.src:93-178): the scalar loop when n <= 8 (the AVX2 path needs
 * len > 2 * 4 lanes) or an operand is strided; else the AVX2 body (two vectors per step,
 * i < n - n % 8) and its tail (i >= n - n % 8). */
static inline int fx_k17_part(int n, int strided, int i)
{
    if (n <= 8 || strided)
        return FX_PART_SCALAR;
    return i < n - n % 8 ? FX_PART_BODY : FX_PART_TAIL;
}

static inline double fx_quiet(double x)
{
    return fx_dfrom(fx_dbits(x) | UINT64_C(0x0008000000000000));
}

static inline double fx_arith(int op, double a, double b)
{
    switch (op) {
    case FX_OP_ADD: return a + b;
    case FX_OP_SUB: return a - b;
    case FX_OP_MUL: return a * b;
    default: return a / b;
    }
}

static inline double fx_k17(int form, int op, int part, double a, double b)
{
    if (isnan(a) && isnan(b))
        return fx_quiet(FX_K17[form][op][part] == FX_LEFT ? a : b);
    return fx_arith(op, a, b);
}

void fx_np_binop_vv(int op, int n, const double *a, const double *b, double *out)
{
    int i;

    for (i = 0; i < n; i++)
        out[i] = fx_k17(FX_FORM_VV, op, fx_k17_part(n, 0, i), a[i], b[i]);
}

void fx_np_binop_sv(int op, int n, double s, const double *b, double *out)
{
    int i;

    for (i = 0; i < n; i++)
        out[i] = fx_k17(FX_FORM_SV, op, fx_k17_part(n, 0, i), s, b[i]);
}

void fx_np_binop_vs(int op, int n, const double *a, int inca, double s, double *out)
{
    int i;

    for (i = 0; i < n; i++)
        out[(long) i * inca] = fx_k17(FX_FORM_VS, op, fx_k17_part(n, inca != 1, i),
                                      a[(long) i * inca], s);
}

/* The lane op npyv_minn_f64 / npyv_maxn_f64 (avx512/math.h:72-76, :117-121) and the SSE2
 * scalar_min_d / scalar_max_d of the scalar loops (loops_minmax.dispatch.c.src:49-64): a NaN
 * first operand is kept, else MINPD/MAXPD (the second operand on a +-0 tie or when it is
 * NaN). */
static inline double fx_mm(int ismax, double a, double b)
{
    return ismax ? fx_np_maximum(a, b) : fx_np_minimum(a, b);
}

/* npyv_reduce_minn_f64 / maxn (avx512/math.h:243-258): a NaN lane gives the canonical NaN;
 * else _mm512_reduce_min_pd / max_pd (:139-151), GCC's __MM512_REDUCE_OP: op(high 4, low 4),
 * then op(high 2, low 2), then op(lane 0, lane 1). */
static double fx_mm_hreduce(int ismax, const double acc[8])
{
    double t3[4], t6[2];
    int l;

    for (l = 0; l < 8; l++)
        if (isnan(acc[l]))
            return fx_np_nan();
    for (l = 0; l < 4; l++)
        t3[l] = fx_mm(ismax, acc[l + 4], acc[l]);
    for (l = 0; l < 2; l++)
        t6[l] = fx_mm(ismax, t3[l + 2], t3[l]);
    return fx_mm(ismax, t6[0], t6[1]);
}

/* numpy's reduce of n >= 1 elements: r = a[0], then the inner loop over the n - 1 others
 * (IS_BINARY_REDUCE, loops_minmax.dispatch.c.src:327-437). */
static double fx_np_minmax_reduce(int ismax, int n, const double *a, int inc)
{
    double r = a[0], m[8];
    long len = (long) n - 1;
    const double *ip = a + inc;
    int l;

    if (inc == 1) {
        /* simd_reduce_c (:115-154): 8 lanes of r, 64 then 8 elements per step */
        if (len < 1)
            return r;
        for (l = 0; l < 8; l++)
            m[l] = r;
        for (; len >= 64; len -= 64, ip += 64)
            for (l = 0; l < 8; l++) {
                double r01 = fx_mm(ismax, ip[l], ip[8 + l]);
                double r23 = fx_mm(ismax, ip[16 + l], ip[24 + l]);
                double r45 = fx_mm(ismax, ip[32 + l], ip[40 + l]);
                double r67 = fx_mm(ismax, ip[48 + l], ip[56 + l]);

                m[l] = fx_mm(ismax, m[l], fx_mm(ismax, fx_mm(ismax, r01, r23),
                                                fx_mm(ismax, r45, r67)));
            }
        for (; len >= 8; len -= 8, ip += 8)
            for (l = 0; l < 8; l++)
                m[l] = fx_mm(ismax, m[l], ip[l]);
        r = fx_mm_hreduce(ismax, m);
    } else if (len >= 8) {
        /* a strided input: the 8-accumulator scalar unroll (:364-409) */
        for (l = 0; l < 8; l++)
            m[l] = ip[(long) l * inc];
        for (ip += 8L * inc, len -= 8; len >= 8; len -= 8, ip += 8L * inc)
            for (l = 0; l < 8; l++)
                m[l] = fx_mm(ismax, m[l], ip[(long) l * inc]);
        m[0] = fx_mm(ismax, m[0], m[1]);
        m[2] = fx_mm(ismax, m[2], m[3]);
        m[4] = fx_mm(ismax, m[4], m[5]);
        m[6] = fx_mm(ismax, m[6], m[7]);
        m[0] = fx_mm(ismax, m[0], m[2]);
        m[4] = fx_mm(ismax, m[4], m[6]);
        m[0] = fx_mm(ismax, m[0], m[4]);
        r = fx_mm(ismax, r, m[0]);
    }
    for (; len > 0; len--, ip += inc)       /* the scalar tail (:149-152, :430-437) */
        r = fx_mm(ismax, r, *ip);
    return r;
}

double fx_np_min_reduce(int n, const double *a, int inc)
{
    return fx_np_minmax_reduce(0, n, a, inc);
}

double fx_np_max_reduce(int n, const double *a, int inc)
{
    return fx_np_minmax_reduce(1, n, a, inc);
}

/* np.max(np.vstack([a, b]), axis=0): for n >= 2 numpy reduces row 1 into row 0 element by
 * element (fx_np_maximum: a NaN a[i] kept, b on a +-0 tie); for n == 1 the (2, 1) array is
 * one contiguous run and numpy reduces it as a 1-D max (a NaN a[0] gives the canonical
 * NaN). out may alias a. */
void fx_np_max_axis0_2(int n, const double *a, const double *b, double *out)
{
    int i;

    if (n == 1) {
        double col[2];

        col[0] = a[0];
        col[1] = b[0];
        out[0] = fx_np_max_reduce(2, col, 1);
        return;
    }
    for (i = 0; i < n; i++)
        out[i] = fx_np_maximum(a[i], b[i]);
}

void fx_sp_diag_matvec(int n, const double *d, const double *v, double *out)
{
    int i;

    for (i = 0; i < n; i++)
        out[i] = fx_sp_diag_mul(d[i], v[i]);
}

int fx_shess(int n, int hlayout, const double *hess, const double *d, const double *gd,
             const double *sg, double *shess)
{
    int i, j, finite = 1;

    if (hlayout != FX_ROW && hlayout != FX_COL)
        return FIDES_ERR_VALUE;
    for (j = 0; j < n; j++)
        for (i = 0; i < n; i++) {
            double h = hlayout == FX_ROW ? hess[(long) i * n + j] : hess[(long) j * n + i];
            shess[(long) j * n + i] = fx_sp_diag_mul(d[j], fx_sp_diag_mul(d[i], h));
        }
    for (i = 0; i < n; i++)
        if (gd[i] != 0.0)
            shess[(long) i * n + i] = shess[(long) i * n + i] + gd[i];
    for (i = 0; i < n * n && finite; i++)
        finite = isfinite(shess[i]);
    for (i = 0; i < n && finite; i++)
        finite = isfinite(sg[i]);
    return finite ? FIDES_OK : FIDES_ERR_RUNTIME;
}

/* numpy multiplies by -1.0 (MULSD/MULPD): a NaN element comes back quieted with its sign
 * kept, everything else has its sign flipped. Written out: GCC folds x * -1.0 into -x
 * (also without -ffast-math), which would flip a NaN's sign too. */
void fx_np_imul_neg1_at(double *v, int nidx, const int *idx)
{
    int k;

    for (k = 0; k < nidx; k++) {
        double x = v[idx[k]];

        v[idx[k]] = isnan(x) ? fx_quiet(x) : -x;
    }
}

int fx_np_iadd_prod_at(double *s0, int nidx, const int *idx, double theta, const double *br,
                       const double *og)
{
    double *g = malloc(sizeof(double) * 4 * (size_t) (nidx > 0 ? nidx : 1));
    int k;

    if (!g)
        return FIDES_ERR_NOMEM;
    for (k = 0; k < nidx; k++) {
        g[k] = br[idx[k]];
        g[nidx + k] = og[idx[k]];
        g[2 * nidx + k] = s0[idx[k]];
    }
    fx_np_binop_sv(FX_OP_MUL, nidx, theta, g, g + 3 * nidx);
    fx_np_binop_vv(FX_OP_MUL, nidx, g + 3 * nidx, g + nidx, g + 3 * nidx);
    fx_np_iadd(nidx, g + 2 * nidx, g + 3 * nidx);      /* the gathered copy += (st:616) */
    for (k = 0; k < nidx; k++)
        s0[idx[k]] = g[2 * nidx + k];
    free(g);
    return FIDES_OK;
}

/* ---- P1d Task 3: broadcast products (np.outer, d[:, None] * M * d[None, :]) ---------- */

/* Contract docs/plans/2026-11-30-p1d-interfaces-start.md P1d-5, P1d-6, §2.2, §3.2 rows
 * ha:231, :267, :303, :697, :700, :703, §3.3 row mi:897, §8 rows 24 and 26; decision P1d-D9
 * items 2, 3 and 7. The sources read in Task 3 Step 1 (numpy 2.5.4 sdist, md5 in the commit
 * message):
 * - numeric.py:990: np.outer(a, b) is multiply(a.ravel()[:, newaxis], b.ravel()[newaxis, :]),
 *   a broadcast multiply of an (n, 1) and a (1, n) view, a the left operand;
 * - ufunc_object.c:1110-1120: such a call runs numpy's iterator with NPY_ITER_BUFFERED and
 *   NPY_ITER_GROWINNER (operands of one shape and one contiguous layout take the trivial
 *   loop instead, :869-1034, one call over every element: fx_np_binop_* of length n * n);
 * - nditer_constr.c:2008-2333, npyiter_find_buffering_setup, for the n x n iteration:
 *   cost = 1 + the operands whose strides do not collapse the two dimensions into one
 *   (:2099-2112; the output and a C-contiguous input collapse, a stride-0 operand does
 *   not): 3 for np.outer, 2 for d[:, None] * M and for t * d[None, :]. The two dimensions
 *   are iterated as one iff cost * n <= min(n * n, NPY_BUFSIZE) (:2151, bufsize capped at
 *   :2141). Then the broadcast operands are buffered and each call of the inner loop gets
 *   whole rows, (8192 / n) * n elements (:2319-2326), the last call the rows that are left
 *   (nditer_api.c:2123-2135), on contiguous buffers: the vv form. Otherwise no operand is
 *   buffered (:2239-2316, NPY_OP_ITFLAG_BUFNEVER at :2310), the cap to NPY_BUFSIZE at
 *   :2321-2323 is skipped (nothing buffered, GROWINNER set), and the inner loop is called
 *   once per row, n elements even for n > 8192, on the operands' own strides, a stride-0
 *   operand being the loop's scalar operand: one sv call per row when that operand is the
 *   left one (np.outer, d[:, None] * M), one vv call per row when the left operand is the
 *   matrix (t * d[None, :]).
 * Every call keeps the K17 payloads of its own length (fx_k17_part above). Hence np.outer:
 * one call of n * n elements for 3 <= n <= 90, calls of (8192 / n) * n for 91 <= n <= 2730,
 * the left payload everywhere for n <= 2 and n >= 2731; the broadcast products: calls of
 * whole rows for 2 <= n <= 4096, one call per row for n = 1 and n >= 4097. Measured in
 * harness/tests/test_c_outer.py: np.outer at every n from 1 to 300 and at sizes sampled to
 * 8194, the broadcast products at n = 2, 3, 9, 91, 300, 4096 and 4097 and their numpy rule
 * also at 8193 (n = 1 by Task 9).
 * Above the measured sizes the same source rule holds to n = 46340 (contract §8 rows 24 and
 * 26); values never depend on it, only the payload of two different NaN operands. */

#define FX_NP_BUFSIZE ((size_t) 8192)   /* NPY_BUFSIZE, ndarraytypes.h:1072 (np.getbufsize()) */

/* The K17 form (into *form) and part of element k, in C order, of an n x n broadcast `*`
 * whose iteration has the given cost; row_form is the form of its per-row calls. */
static int fx_np_bcast_part(int n, int cost, int row_form, size_t k, int *form)
{
    size_t nn = (size_t) n * (size_t) n;
    size_t cap = nn < FX_NP_BUFSIZE ? nn : FX_NP_BUFSIZE;
    size_t piece, s, c;

    if ((size_t) cost * (size_t) n <= cap) {       /* :2151: rows coalesced, buffered */
        piece = (FX_NP_BUFSIZE / (size_t) n) * (size_t) n;     /* :2323 */
        s = k - k % piece;                         /* the call of k starts here */
        c = nn - s < piece ? nn - s : piece;       /* and has c elements */
        *form = FX_FORM_VV;
        return fx_k17_part((int) c, 0, (int) (k - s));
    }
    *form = row_form;                              /* one unbuffered call per row */
    return fx_k17_part(n, 0, (int) (k % (size_t) n));
}

void fx_np_outer(int n, const double *a, const double *b, double *out)
{
    int i, j, part, form = FX_FORM_VV;
    size_t k;

    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++) {
            k = (size_t) i * (size_t) n + (size_t) j;
            part = fx_np_bcast_part(n, 3, FX_FORM_SV, k, &form);
            out[k] = fx_k17(form, FX_OP_MUL, part, a[i], b[j]);    /* a[i] * b[j] */
        }
}

void fx_np_bcast_rowcol(int n, const double *d, const double *M, double *out)
{
    size_t nn = (size_t) n * (size_t) n, k;
    int part, form = FX_FORM_VV;

    for (k = 0; k < nn; k++) {                     /* t = d[:, None] * M */
        part = fx_np_bcast_part(n, 2, FX_FORM_SV, k, &form);
        out[k] = fx_k17(form, FX_OP_MUL, part, d[k / (size_t) n], M[k]);
    }
    for (k = 0; k < nn; k++) {                     /* out = t * d[None, :] */
        part = fx_np_bcast_part(n, 2, FX_FORM_VV, k, &form);
        out[k] = fx_k17(form, FX_OP_MUL, part, out[k], d[k % (size_t) n]);
    }
}

/* ---- P1d Task 9: the in-place add of one element (a += b) ---------------------------- */

/* numpy 2.5.4 runs a += b over one float64 element through its iterator, not the trivial
 * loop: an array of one element has the stride 0 (lowlevel_strided_loops.h:690-693) and
 * the in-place trivial loop needs a non-zero one (:715-717), so the call goes to the
 * iterator (ufunc_object.c:967-976). Its add loop sees the in-place operands as a reduction
 * and runs `*src0 += DOUBLE_pairwise_sum` (loops_arithm_fp.dispatch.c.src:52-54), and the
 * pairwise sum of one element is `res = -0.0; res += b` (loops_utils.h.src:83-95). So two
 * NaN operands give b's NaN, quieted, where the trivial loop (FX_K17, scalar part) keeps
 * a's; every other pair gives a + b. In-place subtract, multiply and divide, and every add
 * that is not in place, keep the left operand at one element; from two elements on, the
 * in-place add is the trivial loop. Measured on FT3 (2026-12-01): every ordered pair of a
 * pool of 14 values (signed zeros, infinities, the smallest subnormal, 1e308, quiet and
 * signalling NaNs of both signs) in the shapes (1,) and (1, 1), harness/tests/test_c_n1.py
 * (contract P1d-2: the routing of n = 1 the existing helpers do not reproduce). */
void fx_np_iadd(int n, double *a, const double *b)
{
    if (n == 1) {
        if (isnan(a[0]) && isnan(b[0]))
            a[0] = fx_quiet(b[0]);
        else
            a[0] = a[0] + b[0];
        return;
    }
    fx_np_binop_vv(FX_OP_ADD, n, a, b, a);
}
