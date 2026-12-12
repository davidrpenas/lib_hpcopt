/* fidesc Hessian updates (P1d Tasks 5 and 6): update, set_mat and get_diff of every scheme of
 * fides 0.8.2 (d6bb20b) hessian_approximation.py (ha), translated literally in fides' order
 * (contract docs/plans/2026-11-30-p1d-interfaces-start.md P1d-4, §2.4, §3.2).
 *
 * Task 5: broyden_class_update (ha:664-711); IterativeHessianApproximation.update
 * (ha:105-122) with _compute_update of the Broyden family (ha:162-165), SR1 (ha:223-233),
 * BG (ha:265-267) and BB (ha:297-305); set_mat (ha:72-85); get_diff (ha:63-70, BG/BB
 * ha:250-251); get_structured_diff (ha:554-555); numpy's scalar math of two float64 values.
 *
 * Routing (contract §3.2, P1d-5, P1d-6): every elementwise op on C-contiguous operands is one
 * fx_np_binop_vv / _sv / _vs call over the whole array (n for a vector, n * n for a matrix:
 * numpy's trivial loop, in place included); np.outer(a, b) is fx_np_outer; mat.dot(s) is
 * fx_np_matvec(FX_ROW) and mat.T.dot(y) fx_np_matvec(FX_COL) on the same buffer; x.T.dot(s)
 * is fx_np_dot and norm fx_np_norm; np.zeros_like is +0.0 in every element. Every temporary
 * of fides is a slice of the caller's work array (fx_hess_work_len doubles). The path bits
 * FX_HU_P_* are those of contract §4.3, OR-ed into *path when path is not NULL. */
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

#include "fidesc.h"
#include "fidesc_internal.h"
#include "pyops.h"

size_t fx_hess_work_len(int n, int m)
{
    size_t un = (size_t) n;

    return 3 * un * un + 6 * un + (size_t) m * un;
}

/* The two-NaN rule of numpy 2.5.4's scalar math, measured by Task 5's L0 probe
 * (test_c_hess_iter.py::test_scalar_binop_matches_numpy; the commit message of Task 5):
 * + and * keep the NaN of the right operand, - and / that of the left one, quieted, signalling
 * NaNs included, for a Python float with an np.float64 in either order and for two
 * np.float64. GCC may put either operand of a + b or a * b in the destination register of the
 * SSE instruction, which decides the payload on x86-64, so the pick is written out. */
double fx_np_scalar_binop(int op, double a, double b)
{
    if (isnan(a) && isnan(b)) {
        double keep = (op == FX_OP_ADD || op == FX_OP_MUL) ? b : a;

        return fx_dfrom(fx_dbits(keep) | UINT64_C(0x0008000000000000));
    }
    switch (op) {
    case FX_OP_ADD:
        return a + b;
    case FX_OP_SUB:
        return a - b;
    case FX_OP_MUL:
        return a * b;
    default:
        return a / b;
    }
}

/* np.zeros_like(mat): +0.0 in every element (all bits zero). */
static void zeros(size_t len, double *out)
{
    memset(out, 0, len * sizeof(double));
}

void fx_hess_broyden_class_update(int n, const double *y, const double *s, const double *mat,
                                  double phi, int enforce_curv_cond, double *out, double *work,
                                  unsigned *path)
{
    size_t un = (size_t) n, nn = un * un;
    double *u = work, *yb = work + un, *uc = work + 2 * un, *t = work + 3 * un;
    unsigned bits = 0;
    double b, c, pc;
    int i;

    fx_np_matvec(FX_ROW, n, n, mat, s, 1, u);                /* ha:689 u = mat.dot(s) */
    c = fx_np_dot(n, u, 1, s, 1);                            /* ha:690 c = u.T.dot(s) */
    b = fx_np_dot(n, y, 1, s, 1);                            /* ha:691 b = y.T.dot(s) */
    if (b == 0.0 || (b < 0.0 && enforce_curv_cond)) {        /* ha:693 (a NaN b passes) */
        zeros(nn, out);                                      /* ha:695 */
        bits |= FX_HU_P_BROY_SKIP;
    } else {
        if (b < 0.0)
            bits |= FX_HU_P_BROY_NOCURV;                     /* ha:697 reached with b < 0 */
        fx_np_outer(n, y, y, t);                             /* ha:697 np.outer(y, y.T) */
        fx_np_binop_vs(FX_OP_DIV, (int) nn, t, 1, b, out);   /*        / b */
        if (c != 0.0) {                                      /* ha:699 (a NaN c enters) */
            fx_np_outer(n, u, u, t);                         /* ha:700 np.outer(u, u.T) */
            fx_np_binop_vs(FX_OP_DIV, (int) nn, t, 1, c, t); /*        / c */
            fx_np_binop_vv(FX_OP_SUB, (int) nn, out, t, out); /*       update -= */
            if (phi != 0.0) {                                /* ha:701 (a NaN phi enters) */
                bits |= FX_HU_P_BROY_PHI;
                if (!(phi >= 0.0 && phi <= 1.0))
                    bits |= FX_HU_P_PHI_OUTSIDE;
                fx_np_binop_vs(FX_OP_DIV, n, y, 1, b, yb);   /* ha:702 y / b */
                fx_np_binop_vs(FX_OP_DIV, n, u, 1, c, uc);   /*        u / c */
                fx_np_binop_vv(FX_OP_SUB, n, yb, uc, yb);    /*        v = y / b - u / c */
                pc = fx_np_scalar_binop(FX_OP_MUL, phi, c);  /* ha:703 phi * c */
                fx_np_outer(n, yb, yb, t);                   /*        np.outer(v, v.T) */
                fx_np_binop_sv(FX_OP_MUL, (int) nn, pc, t, t); /*      (phi * c) * outer */
                fx_np_iadd((int) nn, out, t);                     /*   update += */
            }
        } else {
            bits |= FX_HU_P_BROY_C0;                         /* ha:704 elif np.any(u) */
            for (i = 0; i < n; i++)
                if (u[i] != 0.0)                             /* a NaN counts, -0.0 does not */
                    break;
            if (i < n) {
                zeros(nn, out);                              /* ha:707 */
                bits |= FX_HU_P_BROY_C0_ANYU;
            }
        }
    }
    if (path != NULL)
        *path |= bits;
}

int fx_hess_iter_update(fx_hess_state *hs, const double *s, const double *y, double *work,
                        unsigned *path)
{
    size_t un, nn;
    double *z, *t, *v, d;
    unsigned bits = 0;
    int n;

    if (hs == NULL)
        return FIDES_ERR_VALUE;
    if (hs->cfg.kind < FIDES_HU_BROYDEN || hs->cfg.kind > FIDES_HU_BB) {
        /* ha:340 / ha:471: update(s, y) of a non-iterative scheme raises TypeError */
        if (path != NULL)
            *path |= FX_HU_P_INNER_TYPE;
        return FIDES_ERR_TYPE;
    }
    n = hs->n;
    un = (size_t) n;
    nn = un * un;
    z = work;
    t = work + un;
    v = work + 2 * un;
    switch (hs->cfg.kind) {                                  /* ha:115 _compute_update */
    case FIDES_HU_SR1:
        fx_np_matvec(FX_ROW, n, n, hs->hess, s, 1, t);       /* ha:224 self._hess.dot(s) */
        fx_np_binop_vv(FX_OP_SUB, n, y, t, z);               /*        z = y - ... */
        d = fx_np_dot(n, z, 1, s, 1);                        /* ha:225 d = z.T.dot(s) */
        if (fabs(d) > FX_NP_SQRT_EPS * fx_np_norm(n, s, 1, NULL)
                          * fx_np_norm(n, z, 1, NULL)) {     /* ha:230 (a NaN skips) */
            fx_np_outer(n, z, z, hs->diff);                  /* ha:231 np.outer(z, z.T) */
            fx_np_binop_vs(FX_OP_DIV, (int) nn, hs->diff, 1, d, hs->diff);    /* / d */
        } else {
            zeros(nn, hs->diff);                             /* ha:233 */
            bits |= FX_HU_P_SR1_SKIP;
        }
        break;
    case FIDES_HU_BG:
        fx_np_matvec(FX_ROW, n, n, hs->hess, s, 1, t);       /* ha:266 self._hess.dot(s) */
        fx_np_binop_vv(FX_OP_SUB, n, y, t, z);               /*        z = y - ... */
        fx_np_outer(n, z, s, hs->diff);                      /* ha:267 np.outer(z, s.T) */
        d = fx_np_dot(n, s, 1, s, 1);                        /*        s.T.dot(s) */
        fx_np_binop_vs(FX_OP_DIV, (int) nn, hs->diff, 1, d, hs->diff);        /* / */
        break;
    case FIDES_HU_BB:
        fx_np_matvec(FX_ROW, n, n, hs->hess, s, 1, t);       /* ha:298 self._hess.dot(s) */
        fx_np_binop_vv(FX_OP_SUB, n, y, t, z);               /*        z = y - ... */
        fx_np_matvec(FX_COL, n, n, hs->hess, y, 1, v);       /* ha:299 v = self._hess.T.dot(y) */
        d = fx_np_dot(n, v, 1, s, 1);                        /* ha:300 d = v.T.dot(s) */
        if (fabs(d) >= FX_NP_SQRT_EPS * fx_np_norm(n, s, 1, NULL)
                           * fx_np_norm(n, v, 1, NULL)) {    /* ha:302 (a NaN skips) */
            if (d == 0.0)
                bits |= FX_HU_P_BB_DZERO;                    /* v == 0: 0 / 0 below */
            fx_np_outer(n, z, v, hs->diff);                  /* ha:303 np.outer(z, v.T) */
            fx_np_binop_vs(FX_OP_DIV, (int) nn, hs->diff, 1, d, hs->diff);    /* / d */
        } else {
            zeros(nn, hs->diff);                             /* ha:305 */
            bits |= FX_HU_P_BB_SKIP;
        }
        break;
    default:                                                 /* Broyden, BFGS, DFP: ha:162-165 */
        fx_hess_broyden_class_update(n, y, s, hs->hess, hs->cfg.phi, hs->cfg.enforce_curv_cond,
                                     hs->diff, work, &bits);
        break;
    }
    /* ha:116, :121-122 _apply_update: self._hess += self._diff, also after a skip branch (H13:
     * -0.0 + 0.0 is +0.0 and a signalling NaN is quieted) */
    fx_np_iadd((int) nn, hs->hess, hs->diff);
    if (path != NULL)
        *path |= bits;
    return FIDES_OK;
}

void fx_hess_set_mat(fx_hess_state *hs, const double *mat)
{
    /* ha:85 self._hess = np.array(mat, dtype=float): a bit copy; _diff is untouched */
    memcpy(hs->hess, mat, (size_t) hs->n * (size_t) hs->n * sizeof(double));
}

void fx_hess_get_diff(const fx_hess_state *hs, double *out)
{
    int n = hs->n;
    size_t nn = (size_t) n * (size_t) n;

    if (hs->cfg.kind == FIDES_HU_BG || hs->cfg.kind == FIDES_HU_BB) {    /* ha:250-251 */
        fx_np_add_transposed(n, hs->diff, out);              /* self._diff + self._diff.T */
        fx_np_binop_vs(FX_OP_DIV, (int) nn, out, 1, 2.0, out);   /* / 2 */
        return;
    }
    memcpy(out, hs->diff, nn * sizeof(double));              /* ha:70 self._diff.copy() */
}

int fx_hess_get_structured_diff(const fx_hess_state *hs, double *out)
{
    if (hs->cfg.kind < FIDES_HU_SSM || hs->cfg.kind > FIDES_HU_GNSBFGS || hs->sdiff == NULL)
        return FIDES_ERR_VALUE;                              /* no such method in fides */
    /* ha:554-555 return self._structured_diff (fides returns the array itself) */
    memcpy(out, hs->sdiff, (size_t) hs->n * (size_t) hs->n * sizeof(double));
    return FIDES_OK;
}

/* ======================================================================= */
/* P1d Task 6: the hybrids (ha:308-414), FX (ha:417-479), the structured   */
/* schemes (ha:482-661) and Optimizer.update's scheme part (mi:622-674)    */
/* ======================================================================= */
/* Workspaces, slices of the caller's work (fx_hess_dispatch gets fx_hess_work_len(n, m)):
 * - fx_hess_hybrid_fixed_update, fx_hess_hybrid_fraction_update, fx_hess_fx_update:
 *   n * n + 3 * n, the inner's fx_hess_iter_update, then the inner's get_mat in the first
 *   n * n (the update's temporaries are dead by then);
 * - fx_hess_structured_update: 2 * n * n + 4 * n: bs (n * n), ys (n), then the work of
 *   fx_hess_broyden_class_update (3 * n + n * n), whose first n doubles hold hess.dot(s)
 *   until ys is formed;
 * - fx_hess_dispatch: s, y and gamma or yb (n each), fn.sres - fo.sres (m * n), the second
 *   term of gamma (n), then the callee's slice: at most 3 * n * n + 6 * n + m * n in all for
 *   n >= 1 (the structured callee uses all of it at n = 1). */

/* HessianApproximation._update_hess_and_store_diff(hess) (ha:95-97): diff = new - hess
 * (vv `-` of n * n, new the left operand), then hess = a bit copy of new. new aliases
 * neither hs->hess nor hs->diff. */
static void store_diff(fx_hess_state *hs, const double *new_hess)
{
    size_t nn = (size_t) hs->n * (size_t) hs->n;

    fx_np_binop_vv(FX_OP_SUB, (int) nn, new_hess, hs->hess, hs->diff);  /* ha:96 */
    memcpy(hs->hess, new_hess, nn * sizeof(double));                     /* ha:97 hess.copy() */
}

/* HybridSwitchApproximation._switched_update(s, y, hess) (ha:339-342); work n * n + 3 * n. */
static int switched_update(fx_hess_state *hs, const double *s, const double *y,
                           const double *hess, double *work, unsigned *bits)
{
    int st = fx_hess_iter_update(hs->inner, s, y, work, bits);           /* ha:340 */

    if (st != FIDES_OK)
        return st;                       /* TypeError: raised before any assignment */
    if (hs->switched) {                                                  /* ha:341 */
        *bits |= FX_HU_P_SWITCH_ACTIVE;
        fx_hess_get_mat(hs->inner, work);            /* self.hessian_update.get_mat() */
        store_diff(hs, work);                                            /* ha:342 */
    } else {
        store_diff(hs, hess);
    }
    return FIDES_OK;
}

int fx_hess_hybrid_fixed_update(fx_hess_state *hs, const double *s, const double *y,
                                const double *hess, long iter_since_tr_update, double *work,
                                unsigned *path)
{
    unsigned bits = 0;
    int st = switched_update(hs, s, y, hess, work, &bits);              /* ha:374 */

    if (st == FIDES_OK) {
        bits |= FX_HU_P_HFIX_GATE_TEST;                                 /* ha:375 */
        if (!hs->switched) {
            bits |= FX_HU_P_HFIX_GATE_BODY;                             /* ha:376 */
            hs->switched = iter_since_tr_update >= hs->cfg.switch_iteration;
            if (hs->switched)
                bits |= FX_HU_P_SWITCH_DECIDED;
        }
    }
    if (path != NULL)
        *path |= bits;
    return st;
}

int fx_hess_hybrid_fraction_update(fx_hess_state *hs, const double *s, const double *y,
                                   const double *hess, long tr_nonupdates, long iterations,
                                   double *work, unsigned *path)
{
    unsigned bits = 0;
    int st = switched_update(hs, s, y, hess, work, &bits);              /* ha:412 */

    if (st == FIDES_OK) {
        bits |= FX_HU_P_HFRAC_GATE_TEST;                                /* ha:413 */
        if (!hs->switched && iterations > 25) {         /* `and` short-circuits, in order */
            bits |= FX_HU_P_HFRAC_GATE_BODY;                            /* ha:414 */
            /* tr_nonupdates / iterations: Python's true division, exact operands below 2^53 */
            hs->switched = (double) tr_nonupdates / (double) iterations
                           > hs->cfg.switch_threshold;
            if (hs->switched)
                bits |= FX_HU_P_SWITCH_DECIDED;
        }
    }
    if (path != NULL)
        *path |= bits;
    return st;
}

int fx_hess_fx_update(fx_hess_state *hs, int m, const double *delta, const double *gamma,
                      const double *r, const double *rprev, const double *hess, double *work,
                      unsigned *path)
{
    size_t nn = (size_t) hs->n * (size_t) hs->n;
    unsigned bits = 0;
    double a, b, c, ratio;
    int st = FIDES_OK;

    a = fx_np_dot(m, rprev, 1, rprev, 1);                    /* ha:466 rprev.dot(rprev) */
    b = fx_np_dot(m, r, 1, r, 1);                            /*        r.dot(r) */
    c = fx_np_dot(m, rprev, 1, rprev, 1);                    /*        rprev.dot(rprev) */
    ratio = (a - b) / c;                 /* compared only, never stored: plain C (header) */
    if (ratio >= hs->cfg.hybrid_tol) {                       /* ha:467 (a NaN takes the else) */
        bits |= FX_HU_P_FX_SETMAT;
        fx_hess_get_mat(hs->inner, work);                    /* ha:468 the inner's get_mat() */
        fx_np_binop_vv(FX_OP_SUB, (int) nn, hess, work, hs->diff);  /* hess - ... */
        fx_hess_set_mat(hs->inner, hess);                    /* ha:469 the base set_mat */
    } else {
        bits |= FX_HU_P_FX_ELSE;
        st = fx_hess_iter_update(hs->inner, delta, gamma, work, &bits);   /* ha:471 */
        if (st == FIDES_OK)
            fx_hess_get_diff(hs->inner, hs->diff);           /* ha:472 the inner's get_diff() */
    }
    if (path != NULL)
        *path |= bits;
    return st;
}

int fx_hess_structured_update(fx_hess_state *hs, int m, const double *s, const double *y,
                              const double *yb, const double *r, const double *hess,
                              double *work, unsigned *path)
{
    int n = hs->n, i, j;
    size_t un = (size_t) n, nn = un * un;
    double *bs = work, *ys = work + nn, *bw = work + nn + un, *hds = bw;
    unsigned bits = 0;
    double nr, a, b, ratio;

    (void) y;                                /* GNSBFGS's np.eye(len(y)): len(y) is n */
    switch (hs->cfg.kind) {
    case FIDES_HU_SSM:                                                   /* ha:567-585 */
        fx_np_binop_vv(FX_OP_ADD, (int) nn, hess, hs->A, bs);           /* ha:576 hess + A */
        fx_np_matvec(FX_ROW, n, n, hess, s, 1, hds);                    /* ha:578 hess.dot(s) */
        fx_np_binop_vv(FX_OP_ADD, n, yb, hds, ys);                      /*        yb + ... */
        fx_hess_broyden_class_update(n, ys, s, bs, hs->cfg.phi, hs->cfg.enforce_curv_cond,
                                     hs->sdiff, bw, &bits);             /* ha:580-582 */
        fx_np_iadd((int) nn, hs->A, hs->sdiff);                         /* ha:583 A += */
        fx_np_binop_vv(FX_OP_ADD, (int) nn, hess, hs->A, bs);           /* ha:585 hess + A */
        break;
    case FIDES_HU_TSSM:                                                  /* ha:597-615 */
        nr = fx_np_norm(m, r, 1, NULL);                                 /* ha:606 norm(r) */
        fx_np_binop_sv(FX_OP_MUL, (int) nn, nr, hs->A, bs);             /*        norm(r) * A */
        fx_np_binop_vv(FX_OP_ADD, (int) nn, hess, bs, bs);              /*        hess + ... */
        fx_np_matvec(FX_ROW, n, n, hess, s, 1, hds);                    /* ha:608 hess.dot(s) */
        fx_np_binop_vv(FX_OP_ADD, n, hds, yb, ys);                      /*        ... + yb */
        fx_hess_broyden_class_update(n, ys, s, bs, hs->cfg.phi, hs->cfg.enforce_curv_cond,
                                     hs->sdiff, bw, &bits);             /* ha:610-611 */
        nr = fx_np_norm(m, r, 1, NULL);                                 /* ha:612 / norm(r) */
        fx_np_binop_vs(FX_OP_DIV, (int) nn, hs->sdiff, 1, nr, hs->sdiff);
        fx_np_iadd((int) nn, hs->A, hs->sdiff);                         /* ha:613 A += */
        nr = fx_np_norm(m, r, 1, NULL);                                 /* ha:615 norm(r) */
        fx_np_binop_sv(FX_OP_MUL, (int) nn, nr, hs->A, bs);             /*        norm(r) * A */
        fx_np_binop_vv(FX_OP_ADD, (int) nn, hess, bs, bs);              /*        hess + ... */
        break;
    case FIDES_HU_GNSBFGS:                                               /* ha:636-661 */
        a = fx_np_dot(n, yb, 1, s, 1);                                  /* ha:645 yb.T.dot(s) */
        b = fx_np_dot(n, s, 1, s, 1);                                   /*        s.dot(s) */
        ratio = a / b;                   /* compared only, never stored: plain C (header) */
        if (ratio > hs->cfg.hybrid_tol) {                /* ha:646 (a NaN takes the else) */
            bits |= FX_HU_P_GNSBFGS_IF;
            fx_hess_broyden_class_update(n, yb, s, hs->A, hs->cfg.phi,
                                         hs->cfg.enforce_curv_cond, hs->sdiff, bw,
                                         &bits);                        /* ha:648-654 */
            fx_np_iadd((int) nn, hs->A, hs->sdiff);                         /* ha:655 A += */
            fx_np_binop_vv(FX_OP_ADD, (int) nn, hess, hs->A, bs);       /* ha:657 hess + A */
        } else {
            bits |= FX_HU_P_GNSBFGS_ELSE;
            zeros(nn, hs->sdiff);                       /* ha:660 np.zeros_like(self.A) */
            nr = fx_np_norm(m, r, 1, NULL);                             /* ha:661 norm(r) */
            for (i = 0; i < n; i++)                                     /*  np.eye(len(y)) */
                for (j = 0; j < n; j++)
                    bs[(size_t) i * un + j] = i == j ? 1.0 : 0.0;
            fx_np_binop_sv(FX_OP_MUL, (int) nn, nr, bs, bs);            /*  norm(r) * eye */
            fx_np_binop_vv(FX_OP_ADD, (int) nn, hess, bs, bs);          /*  hess + ... */
        }
        break;
    default:
        return FIDES_ERR_VALUE;          /* C-only: not a structured scheme, nothing written */
    }
    store_diff(hs, bs);                                  /* ha:585, :615, :657, :661 */
    if (path != NULL)
        *path |= bits;
    return FIDES_OK;
}

int fx_hess_dispatch(fx_hess_state *hs, int n, int m, const fx_funout *fn,
                     const fx_funout *fo, const double *x, const double *grad,
                     long iter_since_tr_update, long n_intermediate, long iteration,
                     double *hess_out, double *work, unsigned *path)
{
    size_t un = (size_t) n, mn = (size_t) m * un;
    double *s = work, *y = work + un, *g = work + 2 * un, *d = work + 3 * un, *t2 = d + mn;
    double a, b, q;
    int st;

    fx_np_binop_vv(FX_OP_SUB, n, fn->x, x, s);                  /* mi:625 s = fn.x - x */
    fx_np_binop_vv(FX_OP_SUB, n, fn->grad, grad, y);            /* mi:626 y = fn.grad - grad */
    switch (hs->cfg.kind) {
    case FIDES_HU_BROYDEN:
    case FIDES_HU_BFGS:
    case FIDES_HU_DFP:
    case FIDES_HU_SR1:
    case FIDES_HU_BG:
    case FIDES_HU_BB:                                           /* mi:628-629 */
        st = fx_hess_iter_update(hs, s, y, g, path);
        break;
    case FIDES_HU_HYBRID_FIXED:                                 /* mi:630-637 */
        st = fx_hess_hybrid_fixed_update(hs, s, y, fn->hess, iter_since_tr_update, g, path);
        break;
    case FIDES_HU_HYBRID_FRACTION:                              /* mi:638-644 */
        st = fx_hess_hybrid_fraction_update(hs, s, y, fn->hess, n_intermediate, iteration, g,
                                            path);
        break;
    case FIDES_HU_FX:                                           /* mi:645-660 */
        fx_np_matvec(FX_ROW, n, n, fn->hess, s, 1, g);          /* mi:651 fn.hess.dot(s) */
        fx_np_binop_vv(FX_OP_SUB, (int) mn, fn->sres, fo->sres, d);   /* fn.sres - fo.sres */
        fx_np_matvec(FX_COL, n, m, d, fn->res, 1, t2);          /* (...).T.dot(fn.res) */
        fx_np_binop_vv(FX_OP_ADD, n, g, t2, g);                 /* gamma = ... + ... */
        st = fx_hess_fx_update(hs, m, s, g, fn->res, fo->res, fn->hess, t2 + un, path);
        break;
    case FIDES_HU_SSM:
    case FIDES_HU_TSSM:
    case FIDES_HU_GNSBFGS:                                      /* mi:661-670 */
        fx_np_binop_vv(FX_OP_SUB, (int) mn, fn->sres, fo->sres, d);   /* mi:663 */
        fx_np_matvec(FX_COL, n, m, d, fn->res, 1, g);           /* yb = (...).T.dot(fn.res) */
        if (hs->cfg.kind != FIDES_HU_SSM) {                     /* mi:664-667 TSSM, GNSBFGS */
            a = fx_np_norm(m, fn->res, 1, NULL);                /* norm(funout_new.res) */
            b = fx_np_norm(m, fo->res, 1, NULL);                /* norm(funout.res) */
            q = fx_np_scalar_binop(FX_OP_DIV, a, b);
            fx_np_binop_vs(FX_OP_MUL, n, g, 1, q, g);           /* yb *= q */
        }
        st = fx_hess_structured_update(hs, m, s, y, g, fn->res, fn->hess, t2, path);
        break;
    default:            /* NONE or not a kind (C-only): mi:671-672 is unreachable in fides */
        return FIDES_ERR_VALUE;
    }
    if (st != FIDES_OK)
        return st;                                              /* hess_out untouched */
    fx_hess_get_mat(hs, hess_out);                              /* mi:674 */
    return FIDES_OK;
}
