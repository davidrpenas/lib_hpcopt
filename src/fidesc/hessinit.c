/* fidesc initial Hessian (P1a Task 6): the scheme constructors' defaults, requires_resfun
 * and requires_hess, _init_mat and get_mat of every scheme of fides 0.8.2 (d6bb20b)
 * hessian_approximation.py, and the Hessian part of the minimize setup
 * (minimize.py:464-487). The updates (update, _compute_update, set_mat, get_diff,
 * get_structured_diff) are in src/hessian.c (P1d Tasks 5 and 6).
 *
 * Hazards handled here (Appendix T §3.5, §8.1, Appendix C, p0-facts):
 * - np.eye(n) has +0.0 off the diagonal and np.zeros_like gives +0.0 (calloc); the
 *   structured A is np.eye(n) * np.spacing(1): 1.0 * eps on the diagonal, 0.0 * eps =
 *   +0.0 elsewhere, each product written as in Python (hessian_approximation.py:518).
 * - _init_mat copies hess0 with np.array(hess, dtype=float) (:51), a bit copy: NaN
 *   payloads, signalling NaNs and -0.0 survive (memcpy). The inner scheme of a hybrid
 *   or FX gets its own copy first (:321).
 * - BG/BB get_mat is (_hess + _hess.T) / 2 (:247-248): h[i][j] + h[j][i], then a true
 *   division by 2.0 in its own rounding (H10). When both addends are NaN, numpy keeps the
 *   NaN of h[i][j] (the first operand) in the body of its add loop and the NaN of h[j][i]
 *   (the second) in the tail of every piece it adds (K17); np_add and np_add_tail below
 *   write that rule out. numpy's result is C-ordered.
 * - FX.get_mat is the inner scheme's get_mat (:474-475; Appendix C E5), so an FX over
 *   BG/BB returns the symmetric part; HybridFixed/HybridFraction use the base get_mat,
 *   their own _hess (:54-61).
 * - self.hess = get_mat().copy() (minimize.py:480) and funout.hess.copy() (:487) are
 *   C-ordered (Appendix C item 20). C takes hess0 row-major only, which is the order of
 *   every hess0 fides can see from the harness (fidesprob H, sres.T.dot(sres)); an
 *   F-ordered hess0 would leak its layout into P1d's _hess.dot(s) in fides.
 * - Broyden(phi) has no default phi: fides_hessian_update_init writes 0.0.
 * - fides stores any object as the inner scheme of a hybrid or FX (:308-318, :417-437),
 *   so any kind 1..12 is accepted as an inner (P1d-3); an inner hybrid or FX takes its
 *   constructor defaults (its own inner BFGS). A non-iterative inner gives FIDES_ERR_TYPE
 *   at its first inner update (src/hessian.c; fides' TypeError at ha:340 / ha:471).
 *   FIDES_ERR_VALUE is kept for what no fides object has. */
#include <stdlib.h>
#include <string.h>

#include "fidesc_internal.h"
#include "pyops.h"

static int is_hybrid(int kind)    /* HybridApproximation subclasses (:308) */
{
    return kind == FIDES_HU_HYBRID_FIXED || kind == FIDES_HU_HYBRID_FRACTION ||
           kind == FIDES_HU_FX;
}

static int is_structured(int kind)    /* StructuredApproximation subclasses (:482) */
{
    return kind == FIDES_HU_SSM || kind == FIDES_HU_TSSM || kind == FIDES_HU_GNSBFGS;
}

static int is_broyden_family(int kind)    /* Broyden and its subclasses (:125-210) */
{
    return kind == FIDES_HU_BROYDEN || kind == FIDES_HU_BFGS || kind == FIDES_HU_DFP;
}

/* One element of a float64 add on x86-64 with a as the first source: with a NaN operand
 * the result is the first NaN operand, quieted, so the sign and payload of a win when
 * both are NaN (a signalling NaN on either side included). numpy's in1 + in2 gives
 * np_add(in1, in2) in the body of its loop and np_add(in2, in1) in the tail (np_add_tail
 * below); the two differ only when both operands are NaN. GCC treats a + b as commutative
 * and may put either operand in the destination register of addsd, which decides the
 * payload, so the rule is written out; a + 0.0 only quiets a NaN. */
static double np_add(double a, double b)
{
    if (isnan(a))
        return a + 0.0;
    if (isnan(b))
        return b + 0.0;
    return a + b;
}

/* numpy's ufunc buffer in elements (the default of np.getbufsize(); fides never changes
 * it). */
#define NP_BUFSIZE ((size_t) 8192)

/* Whether element k = i * n + j of _hess + _hess.T (n x n) lies in the tail of numpy's
 * add loop, where numpy 2.5.4 on AVX512F (FT3) keeps the NaN of the second operand,
 * _hess[j, i], when both operands are NaN; everywhere else it keeps the first operand's
 * (the rule of K17, subproblem_nd.c S:271, applied to the pieces numpy adds here):
 * - numpy adds in C order of (i, j), in pieces. While at least two whole rows fit into
 *   its buffer (2 * n <= 8192) a piece is the whole rows that fit, (8192 / n) * n
 *   elements; the last piece is what is left, and for n <= 90 the first piece is the
 *   whole matrix. A piece of c >= 8 elements has the first c - c % 8 in the 8-lane body
 *   of the loop and the last c % 8 in its tail; a shorter piece (n = 1, 2) has no tail.
 * - For n > 4096, where no two rows fit, there is no tail: the first operand's NaN is
 *   kept at every element.
 * So the cells (n-1, n-4..n-2) for n = 6, 10, ... 90, the tails of the pieces from n = 91,
 * none from n = 4097. Measured against numpy bit for bit, with a NaN of its own payload
 * (any sign, quiet or signalling) in every entry and with NaNs mixed with numbers, +-inf
 * and +-0.0, for every n from 1 to 300 and for n = 362, 363, 511, 512, 513, 1000, 1024,
 * 2047, 2048, 2049, 2730, 2731, 4095, 4096, 4097, 4098, 4100, 4102, 4106, 4110, 5001,
 * 5002, 6006, 6007, 8191, 8192, 8193, 8198, 8199, 8201, 8202, 8204, 9000 and 9002; not
 * checked above 9002. At 4102, 4106, 4110, 5002, 6006, 8198, 8202 and 9002 (n = 2 mod 4
 * and n * n % 8192 >= 8) pieces of 8192 elements cut without regard to the rows would
 * show a tail, the cells (n-1, n-4..n-2), and numpy has none; the other listed sizes
 * above 4096 cannot tell such pieces from no tail. The pieces followed np.setbufsize in
 * the probes (buffer sizes from 16 to 16384 elements); the result did not depend on the
 * heap layout or the alignment of the arrays (n up to 300), nor on the layout of hess0
 * (a list, C- or F-ordered, strided), which fides copies (:51). */
static int np_add_tail(int n, size_t k)
{
    size_t nn = (size_t) n * (size_t) n, piece, s, c;

    if ((size_t) n > NP_BUFSIZE / 2)
        return 0;                                  /* no two rows fit: no tail */
    piece = (NP_BUFSIZE / (size_t) n) * (size_t) n;
    s = k - k % piece;                             /* the piece of k starts here */
    c = nn - s < piece ? nn - s : piece;           /* and has c elements */
    return c >= 8 && k - s >= c - c % 8;
}

/* P1d Task 3: a + a.T for a C-order n x n a (mi:898 shess + shess.T; contract §2.2, §3.3
 * row mi:898, §8 row 27). The same numpy iteration as _hess + _hess.T in fx_hess_get_mat
 * below: a C-ordered first operand, its transpose (a view with the strides swapped) as the
 * second, a new C-ordered result, so the pieces and tails of np_add_tail (in the nditer
 * terms of src/stepops.c: cost 2, calls of whole rows while 2 * n <= 8192, else one call
 * per row with a strided second operand, the scalar loop, the first operand's NaN). */
void fx_np_add_transposed(int n, const double *a, double *out)
{
    int i, j;

    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++) {
            size_t k = (size_t) i * n + j;
            double x = a[k];                               /* a[i, j] */
            double y = a[(size_t) j * n + i];              /* a.T[i, j] */

            out[k] = (isnan(x) && isnan(y) && np_add_tail(n, k))
                ? np_add(y, x)                             /* numpy keeps a.T's NaN there */
                : np_add(x, y);                            /* a + a.T */
        }
}

/* The constructor defaults (trace-v1 §5.2 "Signatures behind the defaults"). */
void fides_hessian_update_init(fides_hessian_update *hu, int kind)
{
    memset(hu, 0, sizeof *hu);   /* every unused field 0 / +0.0 / FIDES_HU_NONE */
    switch (kind) {
    case FIDES_HU_BROYDEN:      /* Broyden(phi, enforce_curv_cond=True) :146-160 */
        hu->phi = 0.0;          /* no Python default */
        hu->enforce_curv_cond = 1;
        break;
    case FIDES_HU_BFGS:         /* BFGS(enforce_curv_cond=True) -> phi=0.0 :176-183 */
        hu->phi = 0.0;
        hu->enforce_curv_cond = 1;
        break;
    case FIDES_HU_DFP:          /* DFP(enforce_curv_cond=True) -> phi=1.0 :203-210 */
        hu->phi = 1.0;
        hu->enforce_curv_cond = 1;
        break;
    case FIDES_HU_SR1:          /* SR1() :213-233 */
    case FIDES_HU_BG:           /* BG() :254-267 */
    case FIDES_HU_BB:           /* BB() :270-305 */
        break;
    case FIDES_HU_HYBRID_FIXED: /* HybridFixed(happ=None, switch_iteration=20) :346-365 */
        hu->switch_iteration = 20;
        break;
    case FIDES_HU_HYBRID_FRACTION:  /* HybridFraction(happ=None, switch_threshold=0.8) :380-402 */
        hu->switch_threshold = 0.8;
        break;
    case FIDES_HU_FX:           /* FX(happ=None, hybrid_tol=0.2) :418-437 */
        hu->hybrid_tol = 0.2;
        break;
    case FIDES_HU_SSM:          /* SSM(phi=0.0, enforce_curv_cond=True) :483-515 */
    case FIDES_HU_TSSM:         /* TSSM(phi=0.0, enforce_curv_cond=True) :483-515 */
        hu->phi = 0.0;
        hu->enforce_curv_cond = 1;
        break;
    case FIDES_HU_GNSBFGS:      /* GNSBFGS(hybrid_tol=1e-06, enforce_curv_cond=True), phi=0.0 :619-634 */
        hu->hybrid_tol = 1e-06;
        hu->phi = 0.0;
        hu->enforce_curv_cond = 1;
        break;
    default:                    /* unknown: FIDES_HU_NONE, every field zero */
        return;
    }
    if (is_hybrid(kind)) {      /* happ=None -> BFGS() (:317) */
        hu->inner = FIDES_HU_BFGS;
        hu->inner_phi = 0.0;
        hu->inner_enforce_curv_cond = 1;
    }
    hu->kind = kind;
}

int fx_hess_config_validate(const fides_hessian_update *hu)
{
    if (hu == NULL || hu->kind < FIDES_HU_NONE || hu->kind > FIDES_HU_GNSBFGS)
        return FIDES_ERR_VALUE;
    if ((hu->kind == FIDES_HU_BFGS || hu->kind == FIDES_HU_GNSBFGS) && hu->phi != 0.0)
        return FIDES_ERR_VALUE;
    if (hu->kind == FIDES_HU_DFP && hu->phi != 1.0)
        return FIDES_ERR_VALUE;
    /* switch_iteration has no range check: HybridFixed.__init__ (:345-365) stores any
     * int and only compares iter_since_tr_update >= switch_iteration (:376); a negative
     * value switches after the first update. */
    if (is_hybrid(hu->kind)) {
        /* not a scheme kind, or NONE (happ=None is BFGS() in fides, :317): no fides object */
        if (hu->inner < FIDES_HU_BROYDEN || hu->inner > FIDES_HU_GNSBFGS)
            return FIDES_ERR_VALUE;
        if (hu->inner == FIDES_HU_BFGS && hu->inner_phi != 0.0)
            return FIDES_ERR_VALUE;
        if (hu->inner == FIDES_HU_DFP && hu->inner_phi != 1.0)
            return FIDES_ERR_VALUE;
        /* happ is stored unchecked (:308-318, :417-437): any kind is an inner (P1d-3).
         * GNSBFGS takes no phi (:619-634): a flat config with an inner GNSBFGS and
         * inner_phi != 0.0 has no fides object (contract §8 row 29) */
        if (hu->inner == FIDES_HU_GNSBFGS && hu->inner_phi != 0.0)
            return FIDES_ERR_VALUE;
    }
    return FIDES_OK;
}

/* requires_resfun: base False (:87-89), FX True (:477-479), structured True (:546-548). */
int fx_hess_requires_resfun(const fides_hessian_update *hu)
{
    if (hu == NULL)
        return 0;
    return hu->kind == FIDES_HU_FX || is_structured(hu->kind);
}

/* requires_hess: base False (:91-93), hybrids and FX True (:324-326), structured True
 * (:550-552). */
int fx_hess_requires_hess(const fides_hessian_update *hu)
{
    if (hu == NULL)
        return 0;
    return is_hybrid(hu->kind) || is_structured(hu->kind);
}

int fx_hess_state_alloc(fx_hess_state *hs, const fides_hessian_update *hu, int n)
{
    size_t nn;
    int st;

    memset(hs, 0, sizeof *hs);
    if (hu == NULL || n < 1)
        return FIDES_ERR_VALUE;
    st = fx_hess_config_validate(hu);   /* FIDES_OK or FIDES_ERR_VALUE (P1d-3) */
    if (st != FIDES_OK)
        return st;
    if (hu->kind == FIDES_HU_NONE)
        return FIDES_ERR_VALUE;
    nn = (size_t) n * (size_t) n;
    hs->cfg = *hu;
    hs->n = n;                    /* switched = 0 by the memset (:332) */
    hs->hess = calloc(nn, sizeof(double));
    hs->diff = calloc(nn, sizeof(double));
    if (hs->hess == NULL || hs->diff == NULL)
        goto nomem;
    if (is_structured(hu->kind)) {
        hs->A = calloc(nn, sizeof(double));
        hs->sdiff = calloc(nn, sizeof(double));
        if (hs->A == NULL || hs->sdiff == NULL)
            goto nomem;
    }
    if (is_hybrid(hu->kind)) {                             /* self.hessian_update (:317) */
        fides_hessian_update in;

        memset(&in, 0, sizeof in);
        fides_hessian_update_init(&in, hu->inner);         /* the inner's defaults (P1d-3) */
        if (is_broyden_family(hu->inner) || hu->inner == FIDES_HU_SSM
            || hu->inner == FIDES_HU_TSSM) {
            in.phi = hu->inner_phi;
            in.enforce_curv_cond = hu->inner_enforce_curv_cond;
        } else if (hu->inner == FIDES_HU_GNSBFGS) {
            in.enforce_curv_cond = hu->inner_enforce_curv_cond;    /* phi stays 0.0 */
        }
        hs->inner = malloc(sizeof *hs->inner);
        if (hs->inner == NULL)
            goto nomem;
        st = fx_hess_state_alloc(hs->inner, &in, n);
        if (st != FIDES_OK) {
            fx_hess_state_free(hs);
            return st;
        }
    }
    return FIDES_OK;
nomem:
    fx_hess_state_free(hs);
    return FIDES_ERR_NOMEM;
}

void fx_hess_state_free(fx_hess_state *hs)
{
    if (hs->inner != NULL) {
        fx_hess_state_free(hs->inner);
        free(hs->inner);
    }
    free(hs->hess);
    free(hs->diff);
    free(hs->A);
    free(hs->sdiff);
    memset(hs, 0, sizeof *hs);
}

/* HessianApproximation._init_mat (hessian_approximation.py:27-52). */
static void base_init_mat(fx_hess_state *hs, const double *hess0)
{
    int n = hs->n, i, j;
    size_t k, nn = (size_t) n * (size_t) n;

    if (hess0 == NULL) {                                   /* :39-40 np.eye(dim) */
        for (i = 0; i < n; i++)
            for (j = 0; j < n; j++)
                hs->hess[(size_t) i * n + j] = i == j ? 1.0 : 0.0;
    } else {                                               /* :41-51 np.array(hess, dtype=float) */
        memcpy(hs->hess, hess0, nn * sizeof(double));
    }
    for (k = 0; k < nn; k++)                               /* :52 np.zeros_like(self._hess) */
        hs->diff[k] = 0.0;
}

int fx_hess_init_mat(fx_hess_state *hs, const double *hess0)
{
    int n = hs->n, i, j, st;
    size_t k, nn = (size_t) n * (size_t) n;

    if (hs->hess == NULL || hs->diff == NULL)
        return FIDES_ERR_VALUE;
    if (is_structured(hs->cfg.kind)) {                     /* :517-520 */
        for (i = 0; i < n; i++)                            /* :518 np.eye(dim) * np.spacing(1) */
            for (j = 0; j < n; j++)
                hs->A[(size_t) i * n + j] = (i == j ? 1.0 : 0.0) * FX_NP_EPS;
        for (k = 0; k < nn; k++)                           /* :519 np.zeros_like(self.A) */
            hs->sdiff[k] = 0.0;
    }
    if (is_hybrid(hs->cfg.kind)) {                         /* :320-322, inner first */
        st = fx_hess_init_mat(hs->inner, hess0);
        if (st != FIDES_OK)
            return st;
    }
    base_init_mat(hs, hess0);                              /* :322, :520 super()._init_mat */
    if (hs->cfg.kind == FIDES_HU_HYBRID_FIXED || hs->cfg.kind == FIDES_HU_HYBRID_FRACTION)
        hs->switched = 0;                                  /* :334-337 */
    return FIDES_OK;
}

void fx_hess_get_mat(const fx_hess_state *hs, double *out)
{
    int n = hs->n, i, j;

    switch (hs->cfg.kind) {
    case FIDES_HU_FX:                                      /* :474-475 */
        fx_hess_get_mat(hs->inner, out);
        return;
    case FIDES_HU_BG:
    case FIDES_HU_BB:                                      /* :247-248 */
        for (i = 0; i < n; i++)
            for (j = 0; j < n; j++) {
                size_t k = (size_t) i * n + j;
                double a = hs->hess[k];                    /* self._hess[i, j] */
                double b = hs->hess[(size_t) j * n + i];   /* self._hess.T[i, j] */
                double s = (isnan(a) && isnan(b) && np_add_tail(n, k))
                    ? np_add(b, a)                         /* numpy keeps b's NaN there */
                    : np_add(a, b);                        /* _hess + _hess.T */
                out[k] = s / 2.0;                          /* / 2, its own rounding */
            }
        return;
    default:                                               /* :54-61 self._hess.copy() */
        memcpy(out, hs->hess, (size_t) n * (size_t) n * sizeof(double));
        return;
    }
}

/* minimize.py:464-487 (the hess part of the setup). */
int fx_setup_hess(fx_hess_state *hs, const fx_funout *fo, const double *hess0,
                  int hess0_from_fun, double *hess)
{
    int st;
    size_t nn = (size_t) fo->n * (size_t) fo->n;

    if (hs != NULL) {                                      /* :465 */
        if (hs->n != fo->n)
            return FIDES_ERR_VALUE;                        /* C-only */
        if (hess0_from_fun) {                              /* :466-478 hess0 == 'hess' */
            if (hess0 != NULL)
                return FIDES_ERR_VALUE;                    /* C-only: both given */
            if (fo->hess == NULL)
                return FIDES_ERR_VALUE;                    /* :472-477 */
            hess0 = fo->hess;                              /* :478 */
        }
        st = fx_hess_init_mat(hs, hess0);                  /* :479 */
        if (st != FIDES_OK)
            return st;
        fx_hess_get_mat(hs, hess);                         /* :480 get_mat().copy() */
        return FIDES_OK;
    }
    if (fo->hess == NULL)                                  /* :482-486 */
        return FIDES_ERR_VALUE;
    memcpy(hess, fo->hess, nn * sizeof(double));           /* :487 funout.hess.copy() */
    return FIDES_OK;
}
