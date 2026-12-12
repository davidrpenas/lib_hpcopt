/* fidesc LAPACK layer (P1b Task 3): the three LAPACK calls of fides/subproblem.py.
 *
 * - fx_sp_eigh:  scipy.linalg.eigh(0.5 * (b + b.T)) at S:163, spl dsyevr (facts §1).
 * - fx_sp_svd:   scipy.linalg.svd(c[active]) at S:353, spl dgesdd JOBZ "A" (facts §2).
 * - fx_np_lstsq: np.linalg.lstsq(lhs, grad, rcond=None) at S:402, npl dgelsd (facts §3).
 *
 * S: is fides 0.8.2 fides/subproblem.py; fact ids are those of
 * docs/plans/2026-11-17-p1b-scout-facts.md; decisions P5-P7 are those of its §12 and
 * P1b-* those of docs/plans/2026-11-17-p1b-interfaces-start.md.
 *
 * Hazards handled in this file:
 * - The routine, the build and the integer width are those scipy and numpy call (K12):
 *   eigh and svd run spl (LP64, int32_t), lstsq runs npl (ILP64, int64_t).
 * - Exact workspace (decision P6, P1b-8): every driver runs its own query on every call
 *   and passes exactly the queried LWORK. An oversized LWORK changes dsyevr bits at
 *   n >= 33 (eigh-3, eigh-4) and dgesdd bits at min(m, n) >= 33 (svd-5); an undersized
 *   one changes dgelsd bits (L5). The query value is never cached and never a formula
 *   (33n, 10n, 11 min(m, n) are ILAENV values of this build, L4).
 * - Finiteness before LAPACK (decision P7): raw dgesdd can hang on inf (svd-6), raw
 *   dgelsd may not terminate on inf (L6). The class of the error follows the library:
 *   eigh and svd raise ValueError (asarray_chkfinite), lstsq LinAlgError.
 * - Bit copies (eigh-5, svd-2, L3, L9): the inputs are copied element by element into
 *   column-major scratch, the outputs out of it; nothing is rescaled or re-signed, so
 *   every -0.0 survives (a -0.0 singular value is kept, svd-3).
 * - The LAPACK buffers are never the caller's: dsyevr and dgesdd destroy their A,
 *   dgelsd its A and B, and the outputs are written only on FIDES_OK (P1b-5).
 * - OpenBLAS runs one thread in both builds (decision P5): fx_blas_init* sets it. */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "fidesc_internal.h"

/* An r x c matrix a in `layout` copied into the column-major dst, dst[i + j*r] = a(i, j),
 * one double assignment per element (f2py's intent(copy) of scipy's flapack wrappers,
 * scipy's copy_slice_F, numpy's linearize_matrix: bit copies, L3). */
static void to_colmajor(int layout, int r, int c, const double *a, double *dst)
{
    size_t i, j, rr = (size_t) r, cc = (size_t) c;

    if (layout == FX_COL) {
        memcpy(dst, a, rr * cc * sizeof(double));
        return;
    }
    for (j = 0; j < cc; j++)
        for (i = 0; i < rr; i++)
            dst[i + j * rr] = a[i * cc + j];
}

/* The column-major r x c src copied into the C-ordered dst, dst[i*c + j] = src[i + j*r]
 * (scipy _linalg_svd.hh copy_slice_F_to_C). */
static void to_rowmajor(int r, int c, const double *src, double *dst)
{
    size_t i, j, rr = (size_t) r, cc = (size_t) c;

    for (i = 0; i < rr; i++)
        for (j = 0; j < cc; j++)
            dst[i * cc + j] = src[i + j * rr];
}

/* 1 iff every one of the cnt doubles at a is finite (numpy asarray_chkfinite,
 * _function_base_impl.py:684-686; numpy umath_linalg.cpp all_finite :1001-1013). */
static int all_finite(size_t cnt, const double *a)
{
    size_t k;

    for (k = 0; k < cnt; k++)
        if (!isfinite(a[k]))
            return 0;
    return 1;
}

/* malloc of cnt elements of size sz, at least one (LAPACK never reads past the sizes
 * it is given; malloc(0) may return NULL). */
static void *alloc(size_t cnt, size_t sz)
{
    return malloc((cnt > 0 ? cnt : 1) * sz);
}

/* ---- scipy.linalg.eigh ------------------------------------------------------------- */

/* scipy/linalg/flapack_sym_herm.pyf.src:826 (dsyevr_lwork), called by
 * scipy.linalg.lapack._compute_lwork, checked by _check_work_float (facts eigh-3, O8). */
int fx_sp_eigh_query(int n, int32_t *lwork, int32_t *liwork)
{
    const fx_blas_tab *t = fx_blas();
    int32_t N = n, LD = n > 1 ? n : 1, IL = 1, IU = 2, M = 1, ISUPPZ = 0;
    int32_t LWORK = -1, LIWORK = -1, IQ = 0, INFO = 0;
    double A = 0.0, VL = 0.0, VU = 1.0, ABSTOL = 0.0, W = 0.0, Z = 0.0, WQ = 0.0;

    if (n < 0)
        return FIDES_ERR_VALUE;
    t->dsyevr("N", "A", "L", &N, &A, &LD, &VL, &VU, &IL, &IU, &ABSTOL, &M, &W, &Z, &LD,
              &ISUPPZ, &WQ, &LWORK, &IQ, &LIWORK, &INFO, 1, 1, 1);
    /* _compute_lwork: info != 0 -> ValueError("Internal work array size computation
     * failed"); _check_work_float: int(value) truncates, then 0 <= value <= 2^31 - 1 or
     * ValueError("Too large work array required"). Both unreachable (eigh-3). The range
     * test also keeps a NaN or an overflowing WQ out of the (int32_t) cast. */
    if (INFO != 0 || !(WQ > -1.0 && WQ < 2147483648.0) || IQ < 0)
        return FIDES_ERR_VALUE;
    *lwork = (int32_t) WQ;
    *liwork = IQ;
    return FIDES_OK;
}

/* scipy/linalg/_decomp.py:312 eigh with its defaults (lower=True, driver "evr",
 * check_finite=True, overwrite_a=False); facts eigh-1..9. */
int fx_sp_eigh(int layout, int n, const double *a, double *w, double *Z)
{
    const fx_blas_tab *t = fx_blas();
    int32_t N = n, LD = n, IL = 1, IU = n, M = 0, INFO = 0, LWORK, LIWORK;
    double VL = 0.0, VU = 1.0, ABSTOL = 0.0;
    double *S, *W, *ZZ, *work;
    int32_t *isuppz, *iwork;
    size_t nn;
    int st;

    if ((layout != FX_ROW && layout != FX_COL) || n < 0)
        return FIDES_ERR_VALUE;
    if (n == 0)
        return FIDES_OK;             /* eigh-9: scipy's size-0 path, no LAPACK call */
    nn = (size_t) n * (size_t) n;
    if (!all_finite(nn, a))
        return FIDES_ERR_VALUE;      /* eigh-7: asarray_chkfinite, before any LAPACK call */
    st = fx_sp_eigh_query(n, &LWORK, &LIWORK);   /* eigh-3: the query of this n */
    if (st != FIDES_OK)
        return st;
    S = alloc(nn, sizeof(double));
    W = alloc((size_t) n, sizeof(double));
    ZZ = alloc(nn, sizeof(double));
    isuppz = alloc(2 * (size_t) n, sizeof(int32_t));
    work = alloc((size_t) LWORK, sizeof(double));
    iwork = alloc((size_t) LIWORK, sizeof(int32_t));
    if (S == NULL || W == NULL || ZZ == NULL || isuppz == NULL || work == NULL || iwork == NULL) {
        st = FIDES_ERR_NOMEM;
    } else {
        to_colmajor(layout, n, n, a, S);   /* f2py's F copy; a itself is never written */
        /* eigh-2: JOBZ "V", RANGE "A", UPLO "L" (only the lower triangle is read, eigh-4),
         * LWORK and LIWORK exactly the query values (decision P6: never a capacity). */
        t->dsyevr("V", "A", "L", &N, S, &LD, &VL, &VU, &IL, &IU, &ABSTOL, &M, W, ZZ, &LD,
                  isuppz, work, &LWORK, iwork, &LIWORK, &INFO, 1, 1, 1);
        if (INFO != 0) {
            st = FIDES_ERR_LINALG;   /* eigh-8: every INFO != 0 is a LinAlgError */
        } else {
            memcpy(w, W, (size_t) n * sizeof(double));   /* ascending (eigh-5) */
            memcpy(Z, ZZ, nn * sizeof(double));          /* numpy's F-ordered v */
        }
    }
    free(S);
    free(W);
    free(ZZ);
    free(isuppz);
    free(work);
    free(iwork);
    return st;
}

/* ---- scipy.linalg.svd -------------------------------------------------------------- */

/* scipy/linalg/src/_linalg_svd.hh:89-97 (_svd_gesdd<double>, the LWORK query): facts
 * svd-2, svd-5. */
int fx_sp_svd_query(int m, int n, int32_t *lwork)
{
    const fx_blas_tab *t = fx_blas();
    int32_t M = m, N = n, LDU = m, LDVT = n, LWORK = -1, INFO = 0;
    double tmp = 0.0;

    if (m < 1 || n < 1)
        return FIDES_ERR_VALUE;
    /* call_gesdd(&jobz, &intm, &intn, NULL, &intm, NULL, NULL, &ldu, NULL, &ldvh, &tmp,
     * &lwork, NULL, NULL, &info): LDA is M, not max(1, M) (hh:92). */
    t->dgesdd("A", &M, &N, NULL, &M, NULL, NULL, &LDU, NULL, &LDVT, &tmp, &LWORK, NULL,
              &INFO, 1);
    if (INFO != 0)
        return FIDES_ERR_RUNTIME;    /* module.cc:525-527 "Memory error in scipy.linalg.svd." */
    LWORK = (int32_t) tmp;           /* hh:95 (CBLAS_INT)(real_part(tmp)) */
    if (LWORK == 0)
        LWORK = 1;                   /* hh:96 */
    *lwork = LWORK;
    return FIDES_OK;
}

/* MINWRK of LAPACK's dgesdd for JOBZ "A" (dgesdd.f, the workspace section), in 64 bits:
 * BDSPAC = 3*N*N + 4*N and MNTHR = INT( MINMN*11.0D0 / 6.0D0 ); path 4 (M >= MNTHR):
 * MINWRK = N*N + MAX( 3*N + BDSPAC, N + M ); path 5: MINWRK = 3*N + MAX( M, BDSPAC );
 * for M < N the same with M and N swapped (paths 4t, 5t). One double less is refused by
 * this build's dgesdd (INFO -12), exactly this many are accepted (test_c_limits.py).
 * The caller keeps max(m, n)^2 <= INT32_MAX, so nothing here overflows an int64_t. */
static int64_t svd_minwrk(int m, int n)
{
    int64_t mn = m < n ? m : n, mx = m > n ? m : n;
    int64_t mnthr = (int64_t) ((double) mn * 11.0 / 6.0);
    int64_t bdspac = 3 * mn * mn + 4 * mn;
    int64_t w;

    if (mx >= mnthr) {
        w = 3 * mn + bdspac;
        return mn * mn + (w > mn + mx ? w : mn + mx);
    }
    return 3 * mn + (mx > bdspac ? mx : bdspac);
}

/* scipy.linalg.svd(a) (full_matrices=True, compute_uv=True, check_finite=True,
 * lapack_driver "gesdd"): scipy/linalg/_decomp_svd.py, _batched_linalg_module.cc:431-530,
 * src/_linalg_svd.hh:46-207; facts svd-1..7. */
int fx_sp_svd(int layout, int m, int n, const double *a, double *s, double *U, double *VT)
{
    const fx_blas_tab *t = fx_blas();
    int32_t M = m, N = n, LDU = m, LDVT = n, LWORK, INFO = 0;
    double *work, *data, *bufU, *bufVT, *S;
    int32_t *iwork;
    int64_t mx;
    size_t mn, k;
    int st;

    if (layout != FX_ROW && layout != FX_COL)
        return FIDES_ERR_VALUE;
    if (m < 1 || n < 1)
        return FIDES_ERR_UNSUPPORTED;    /* scipy's size-0 path (svd-7), unreachable */
    mx = m > n ? m : n;
    /* C-only size guard, before a is read (P1b-5; the P1b-6 domain gained it with the audit
     * of 2026-11-18, B2, recorded in the P1b contract). The LP64 dgesdd computes its
     * workspace sizes in 32 bits. Once MINWRK passes 2^31 - 1 (min(m, n) >= 26754 on path
     * 5, >= 23170 on path 4) they wrap and the query answers an LWORK below the minimum.
     * On path 5 the answer is positive: the LWORK < MINWRK test of dgesdd compares against
     * a wrapped MINWRK and passes, and dgesdd would run on a `work` far smaller than its
     * DBDSDC step needs (3 min^2 + 4 min doubles). On path 4 it is negative: no `work` of
     * that size can be allocated (FIDES_ERR_NOMEM after the scan of a, without this
     * guard). scipy has the same hazard and no guard for it (its only one is the index
     * guard below), so for a finite a there is no behaviour to reproduce:
     * FIDES_ERR_UNSUPPORTED. The guard comes before the non-finite step, so a non-finite
     * a of such a shape answers FIDES_ERR_UNSUPPORTED too, where scipy raises ValueError
     * (a C-only change of the error class, P1b-5; not reached from S:353, whose c[active]
     * is finite, O10). Where the index guard applies, scipy raises its ValueError
     * whatever a holds, and that class is kept. */
    if (mx * mx <= INT32_MAX && svd_minwrk(m, n) > INT32_MAX)
        return FIDES_ERR_UNSUPPORTED;
    mn = (size_t) m * (size_t) n;
    if (!all_finite(mn, a))
        return FIDES_ERR_VALUE;          /* svd-6: _util.py:408-409, dgesdd may hang on inf */
    if (mx * mx > INT32_MAX)
        return FIDES_ERR_VALUE;          /* _decomp_svd.py:184-190: HAS_ILP64 is False and
                                          * full_matrices: ValueError("Indexing a matrix size
                                          * N x N would incur integer overflow in LAPACK"),
                                          * after the finiteness check, before any LAPACK
                                          * call (the query included) */
    st = fx_sp_svd_query(m, n, &LWORK);
    if (st != FIDES_OK)
        return st;
    if (LWORK < 1)
        return FIDES_ERR_UNSUPPORTED;    /* C-only, the second half of the size guard: a
                                          * wrapped query answer never becomes the size of
                                          * `work`. Not reached once the guard above
                                          * passed: MAXWRK, the query's answer, is then
                                          * within int32 as well */
    k = (size_t) (m < n ? m : n);
    work = alloc((size_t) LWORK, sizeof(double));
    data = alloc(mn, sizeof(double));
    bufU = alloc((size_t) m * (size_t) m, sizeof(double));
    bufVT = alloc((size_t) n * (size_t) n, sizeof(double));
    S = alloc(k, sizeof(double));
    iwork = alloc(8 * k, sizeof(int32_t));   /* hh:139 8*min_mn */
    if (work == NULL || data == NULL || bufU == NULL || bufVT == NULL || S == NULL
        || iwork == NULL) {
        st = FIDES_ERR_NOMEM;
    } else {
        to_colmajor(layout, m, n, a, data);   /* hh:178 copy_slice_F */
        /* hh:182: LDA M, LWORK exactly the query value (decision P6). The U buffer is
         * always passed (JOBZ "A" writes it) even when the caller does not want U. */
        t->dgesdd("A", &M, &N, data, &M, S, bufU, &LDU, bufVT, &LDVT, work, &LWORK, iwork,
                  &INFO, 1);
        if (INFO > 0) {
            st = FIDES_ERR_LINALG;    /* _decomp_svd.py:25-26 "SVD did not converge" */
        } else if (INFO < 0) {
            st = FIDES_ERR_VALUE;     /* _decomp_svd.py:28-34 */
        } else {
            memcpy(s, S, k * sizeof(double));   /* descending, -0.0 kept (svd-3) */
            if (U != NULL)
                to_rowmajor(m, m, bufU, U);     /* hh:194 copy_slice_F_to_C */
            to_rowmajor(n, n, bufVT, VT);       /* hh:197: VT[i*n + j] = vt[i, j] */
        }
    }
    free(work);
    free(data);
    free(bufU);
    free(bufVT);
    free(S);
    free(iwork);
    return st;
}

/* ---- np.linalg.lstsq --------------------------------------------------------------- */

/* numpy/linalg/umath_linalg.cpp init_gelsd :3887-3970, the query (facts L3, L4). */
int fx_np_lstsq_query(int m, int n, int64_t *lwork, int64_t *liwork)
{
    const fx_blas_tab *t = fx_blas();
    int64_t M = m, N = n, NRHS = 1, LDA = m, LDB = m > n ? m : n, RANK = 0;
    int64_t LWORK = -1, IQ = 0, INFO = 0;
    double A = 0.0, B = 0.0, S = 0.0, RCOND = 0.0, WQ = 0.0;

    if (m < 1 || n < 1)
        return FIDES_ERR_VALUE;
    /* LDA max(1, m) and LDB max(1, m, n) with m, n >= 1. The query reads neither A, B,
     * S nor RCOND (L3: NaN or garbage there gives the same values). */
    t->dgelsd(&M, &N, &NRHS, &A, &LDA, &B, &LDB, &S, &RCOND, &RANK, &WQ, &LWORK, &IQ, &INFO);
    if (INFO != 0)
        return FIDES_ERR_RUNTIME;    /* numpy fails silently there (:3943-3944): internal */
    *lwork = (int64_t) WQ;           /* :3946 (fortran_int)work_size_query; WQ is integral */
    *liwork = IQ;                    /* :3947 the IWORK length; grows with NLVL (L4) */
    return FIDES_OK;
}

/* np.linalg.lstsq(a, b, rcond=None) with a 1-D b: numpy/linalg/_linalg.py:2546-2557,
 * umath_linalg.cpp lstsq<double> :4148-4218; facts L1-L10. */
int fx_np_lstsq(int layout, int m, int n, const double *a, const double *b, double *x,
                double *s, int *rank)
{
    const fx_blas_tab *t = fx_blas();
    int64_t M = m, N = n, NRHS = 1, LDA = m, LDB = m > n ? m : n, RANK = 0, INFO = 0;
    int64_t LWORK, LIWORK;
    double RCOND, *A, *B, *S, *work = NULL;
    int64_t *iwork = NULL;
    size_t mn, k, i;
    int st;

    if (layout != FX_ROW && layout != FX_COL)
        return FIDES_ERR_VALUE;
    if (m < 1 || n < 1)
        return FIDES_ERR_UNSUPPORTED;    /* numpy's empty-array path, unreachable */
    mn = (size_t) m * (size_t) n;
    k = (size_t) (m < n ? m : n);
    A = alloc(mn, sizeof(double));
    B = alloc((size_t) LDB, sizeof(double));
    S = alloc(k, sizeof(double));
    if (A == NULL || B == NULL || S == NULL) {
        st = FIDES_ERR_NOMEM;
        goto done;
    }
    to_colmajor(layout, m, n, a, A);     /* linearize_matrix: bit copies, -0.0 kept (L9) */
    if (!all_finite(mn, A)) {
        st = FIDES_ERR_LINALG;           /* L6: "SVD did not converge in Linear Least
                                          * Squares", dgelsd not called */
        goto done;
    }
    /* b is not checked (L7): a non-finite b reaches dgelsd. B[m .. LDB-1] never matters
     * (L5); it is zeroed so that no uninitialised value is read. */
    memcpy(B, b, (size_t) m * sizeof(double));
    for (i = (size_t) m; i < (size_t) LDB; i++)
        B[i] = 0.0;
    RCOND = (double) LDB * 0x1p-52;      /* L2: finfo.eps * max(n, m), exact */
    st = fx_np_lstsq_query(m, n, &LWORK, &LIWORK);
    if (st != FIDES_OK)
        goto done;
    work = alloc((size_t) LWORK, sizeof(double));
    iwork = alloc((size_t) LIWORK, sizeof(int64_t));
    if (work == NULL || iwork == NULL) {
        st = FIDES_ERR_NOMEM;
        goto done;
    }
    /* LWORK exactly the query value (decision P6; below it the bits change, L5) and an
     * IWORK of the queried length (never 11*min(m, n), L4). FP flags are never tested
     * (L8). */
    t->dgelsd(&M, &N, &NRHS, A, &LDA, B, &LDB, S, &RCOND, &RANK, work, &LWORK, iwork, &INFO);
    if (INFO != 0) {
        st = FIDES_ERR_LINALG;
        goto done;
    }
    memcpy(x, B, (size_t) n * sizeof(double));   /* x = B[0 .. n-1] (L10) */
    if (s != NULL)
        memcpy(s, S, k * sizeof(double));
    if (rank != NULL)
        *rank = (int) RANK;
    st = FIDES_OK;
done:
    free(A);
    free(B);
    free(S);
    free(work);
    free(iwork);
    return st;
}

/* ======================================================================= */
/* P1c Task 4 -- eig, scipy lstsq, svd 'S' and orth of steps.py            */
/* ======================================================================= */
/* Plan docs/plans/2026-11-19-p1c-steps.md, Task 4; contract
 * docs/plans/2026-11-19-p1c-interfaces-start.md §2.3, P1c-7, §3 rows st:58, st:326, st:628.
 * The sources read in Task 4 Step 1: numpy 2.5.4 numpy/linalg/_linalg.py and
 * umath_linalg.cpp (the sdist); scipy 1.18.1 scipy/linalg/_basic.py and _decomp_svd.py
 * (the venv), src/_batched_linalg_module.cc (module.cc below), src/_linalg_lstsq.hh (hh in
 * fx_sp_lstsq), src/_linalg_svd.hh (hh in fx_sp_svd_s*) and src/_common_array_utils.hh
 * (the tag e4e854ea, decision H1). The helpers of P1b above are reused: to_colmajor and
 * to_rowmajor (bit copies), all_finite (stops at the first non-finite element), alloc (at
 * least one element). */

/* ---- np.linalg.eig ------------------------------------------------------------------ */

int fx_np_eig(int layout, int n, const double *a, double *w, double *v)
{
    const fx_blas_tab *t = fx_blas();
    int64_t N = n, LD = n > 1 ? n : 1, LWORK = -1, INFO = 0;
    double *mem, *A, *wr, *wi, *vr, *work, wq = 0.0;
    size_t un, nn, cnt, i, j;
    int st = FIDES_OK;

    if (layout != FX_ROW && layout != FX_COL)
        return FIDES_ERR_VALUE;
    if (n < 1)
        return FIDES_ERR_UNSUPPORTED;    /* C-only (contract 2.3): numpy answers a (0, 0)
                                          * array with empty outputs; st:326 has n >= 1 */
    un = (size_t) n;
    nn = un * un;
    if (!all_finite(nn, a))
        return FIDES_ERR_LINALG;         /* _linalg.py:1499 _assert_finite (:260-263) */
    /* init_geev (umath_linalg.cpp:2188-2274): one buffer a | wr | wi | vlr | vrr (:2209-2220;
     * then w | vl | vr, the complex outputs, which C writes into w and v directly); vlr has
     * size 0 for JOBVL 'N', so VL is vrr; LDA = LDVL = LDVR = max(n, 1) (:2206, :2234-2236) */
    mem = alloc(2 * nn + 2 * un, sizeof(double));
    if (mem == NULL)
        return FIDES_ERR_NOMEM;
    A = mem;
    wr = A + nn;
    wi = wr + un;
    vr = wi + un;
    /* :2244-2251: the LWORK query on that buffer. If it fails, init_geev returns 0 and
     * eig_wrapper writes nothing and raises nothing (:2540, :2607): numpy's outputs stay
     * unwritten, which C cannot reproduce (C-only, unreachable for a valid N) */
    t->npl_dgeev("N", "V", &N, A, &LD, wr, wi, vr, &LD, vr, &LD, &wq, &LWORK, &INFO, 1, 1);
    if (INFO != 0 || !(wq >= 0.0 && wq < 0x1p63)) {
        free(mem);
        return FIDES_ERR_UNSUPPORTED;
    }
    cnt = (size_t) wq;                   /* :2251 work_count = (size_t)work_size_query */
    work = alloc(cnt, sizeof(double));   /* :2254 */
    if (work == NULL) {
        free(mem);
        return FIDES_ERR_NOMEM;
    }
    LWORK = (int64_t) cnt;               /* :2260 */
    to_colmajor(layout, n, n, a, A);     /* :2570 linearize_matrix (dcopy: bit copies) */
    t->npl_dgeev("N", "V", &N, A, &LD, wr, wi, vr, &LD, vr, &LD, work, &LWORK, &INFO, 1, 1);
    if (INFO != 0) {
        /* :2571-2598: any info != 0 is "geev failed": FE_INVALID (:2607), which
         * _linalg.py:1503-1506 turns into LinAlgError("Eigenvalues did not converge") */
        st = FIDES_ERR_LINALG;
    } else {
        /* mk_geev_complex_eigenvectors (:2325-2349) has no bound check: a conjugate pair
         * that starts at the last eigenvalue would make numpy read and write past its
         * buffers. dgeev returns pairs whole; C refuses instead (C-only, unreachable). */
        j = 0;
        while (j < un)
            j += wi[j] == 0.0 ? 1 : 2;
        if (j > un)
            st = FIDES_ERR_UNSUPPORTED;
    }
    if (st == FIDES_OK) {
        for (i = 0; i < un; i++) {       /* :2360 mk_complex_array(W, WR, WI) */
            w[2 * i] = wr[i];
            w[2 * i + 1] = wi[i];
        }
        /* :2325-2349 builds the complex columns in numpy's F-ordered vr buffer, and
         * delinearize_matrix (:2586, zcopy: bit copies) writes them into the C-ordered
         * output: element (i, j) at 2 * (i * n + j) */
        for (j = 0; j < un;) {
            if (wi[j] == 0.0) {          /* :2335; mk_complex_array_from_real :2276-2285 */
                for (i = 0; i < un; i++) {
                    v[2 * (i * un + j)] = vr[j * un + i];
                    v[2 * (i * un + j) + 1] = 0.0;      /* :2283 numeric_limits zero: +0.0 */
                }
                j += 1;
            } else {                     /* mk_complex_array_conjugate_pair :2301-2316 */
                for (i = 0; i < un; i++) {
                    double re = vr[j * un + i], im = vr[(j + 1) * un + i];

                    v[2 * (i * un + j)] = re;
                    v[2 * (i * un + j) + 1] = im;
                    v[2 * (i * un + j + 1)] = re;
                    v[2 * (i * un + j + 1) + 1] = -im;  /* :2314 */
                }
                j += 2;
            }
        }
    }
    free(work);
    free(mem);
    return st;
}

/* ---- scipy.linalg.lstsq --------------------------------------------------------------- */

int fx_sp_lstsq(int driver, int layout, int n, const double *a, const double *b, double *x,
                int *rank)
{
    const fx_blas_tab *t = fx_blas();
    int32_t M = n, N = n, NRHS = 1, LDA = n > 1 ? n : 1, LDB = LDA, RANK = n;
    int32_t LWORK = -1, LIWORK = 0, INFO = 0, *iwork = NULL, *jpvt = NULL;
    double rcond = 0x1p-52, wq = 0.0, *buffer, *data_a, *data_b, *S = NULL;
    size_t un, nn, i;
    int mode, fail, st = FIDES_OK;

    if (driver != FX_LSTSQ_GELSD && driver != FX_LSTSQ_GELSY)
        return FIDES_ERR_VALUE;          /* _basic.py:1389-1390 ValueError for any other */
    if (layout != FX_ROW && layout != FX_COL)
        return FIDES_ERR_VALUE;
    if (n < 1)
        return FIDES_ERR_UNSUPPORTED;    /* C-only (contract 2.3): scipy's size-0 path
                                          * :1408-1414 answers zeros; st:58 has n >= 1 */
    mode = fx_test_hook_get(driver == FX_LSTSQ_GELSD ? "lstsq_gelsd" : "lstsq_gelsy");
    if (mode != FIDES_OK)
        return mode;                     /* P1c-10: before any work */
    un = (size_t) n;
    nn = un * un;
    if (!all_finite(nn, a) || !all_finite(un, b))
        return FIDES_ERR_VALUE;          /* :1395-1396 _asarray_validated: ValueError */
    /* :1437 cond = np.finfo(float64).eps, passed as r_rcond (hh:208 / :369); hh:203-209 /
     * :364-370: lda = max(m, 1), ldb = max(m, n, 1), rank = min(m, n); the query on NULL
     * arrays (hh:216 / :374) */
    if (driver == FX_LSTSQ_GELSD)
        t->spl_dgelsd(&M, &N, &NRHS, NULL, &LDA, NULL, &LDB, NULL, &rcond, &RANK, &wq, &LWORK,
                      &LIWORK, &INFO);
    else
        t->spl_dgelsy(&M, &N, &NRHS, NULL, &LDA, NULL, &LDB, NULL, &rcond, &RANK, &wq, &LWORK,
                      &INFO);
    /* hh:218 / :375: info != 0 -> -100; hh:219-222 / :377-378 _calc_lwork
     * (_common_array_utils.hh:1006-1027): a negative or non-int32 answer, or a negative
     * LIWORK -> -111; module.cc:671-674: any negative return -> MemoryError */
    if (INFO != 0 || wq < 0 || !(wq <= 2147483647.0) || LIWORK < 0)
        return FIDES_ERR_NOMEM;
    LWORK = wq > 0 ? (int32_t) wq : 1;
    /* hh:237-241 / :393-397: one buffer work | data_a | data_b (lwork + m n + ldb nrhs);
     * gelsd: S is the output array (module.cc:639), iwork of LIWORK (hh:271); gelsy: jpvt
     * of n, zeroed (hh:426-432 and :451, one slice) */
    buffer = alloc((size_t) LWORK + nn + un, sizeof(double));
    if (driver == FX_LSTSQ_GELSD) {
        S = alloc(un, sizeof(double));
        iwork = alloc((size_t) LIWORK, sizeof(int32_t));
        fail = S == NULL || iwork == NULL;
    } else {
        jpvt = alloc(un, sizeof(int32_t));
        fail = jpvt == NULL;
    }
    if (buffer == NULL || fail) {
        st = FIDES_ERR_NOMEM;            /* -101 / -103: MemoryError */
    } else {
        data_a = buffer + LWORK;
        data_b = data_a + nn;
        to_colmajor(layout, n, n, a, data_a);    /* hh:286 / :443 copy_slice_F */
        for (i = 0; i < un; i++)
            data_b[i] = b[i];                    /* hh:292 / :448 copy_slice_F, ldb = n */
        if (driver == FX_LSTSQ_GELSD) {
            t->spl_dgelsd(&M, &N, &NRHS, data_a, &LDA, data_b, &LDB, S, &rcond, &RANK,
                          buffer, &LWORK, iwork, &INFO);             /* hh:296 */
        } else {
            for (i = 0; i < un; i++)
                jpvt[i] = 0;
            t->spl_dgelsy(&M, &N, &NRHS, data_a, &LDA, data_b, &LDB, jpvt, &rcond, &RANK,
                          buffer, &LWORK, &INFO);                    /* hh:454 */
        }
        if (INFO < 0) {
            st = FIDES_ERR_VALUE;        /* hh:298-303 lapack_info -> _basic.py:46-47
                                          * ValueError("Internal LAPACK errors: ...") */
        } else if (INFO > 0) {
            /* hh:298-303: is_singular is never set on this route, so
             * _format_emit_errors_warnings (_basic.py:27-54) raises nothing and lstsq
             * returns its unwritten x (module.cc:620 PyArray_SimpleNew): C-only */
            st = FIDES_ERR_UNSUPPORTED;
        } else {
            for (i = 0; i < un; i++)
                x[i] = data_b[i];        /* hh:308 copy_slice_F_to_C; _basic.py:1448, :1458 */
            if (rank != NULL)
                *rank = RANK;            /* hh:310 */
        }
    }
    free(buffer);
    free(S);
    free(iwork);
    free(jpvt);
    return st;
}

/* ---- scipy.linalg.svd(full_matrices=False) and orth ----------------------------------- */

/* MINWRK of LAPACK's dgesdd for JOBZ "S" (dgesdd.f, the workspace section), in 64 bits:
 * BDSPAC = 3*N*N + 4*N and MNTHR = INT( MINMN*11.0D0 / 6.0D0 ); path 3 (M >= MNTHR):
 * MINWRK = BDSPAC + N*N + 3*N; path 5: MINWRK = 3*N + MAX( M, BDSPAC ); for M < N the same
 * with M and N swapped (paths 3t, 5t). One double less is refused by this build's dgesdd
 * (INFO -12), exactly this many are accepted (test_c_lapack_steps.py). The caller keeps
 * m * n <= INT32_MAX, so min(m, n) <= 46340 and nothing here overflows an int64_t. */
static int64_t svd_s_minwrk(int m, int n)
{
    int64_t mn = m < n ? m : n, mx = m > n ? m : n;
    int64_t mnthr = (int64_t) ((double) mn * 11.0 / 6.0);
    int64_t bdspac = 3 * mn * mn + 4 * mn;

    if (mx >= mnthr)
        return bdspac + mn * mn + 3 * mn;
    return 3 * mn + (mx > bdspac ? mx : bdspac);
}

int fx_sp_svd_s_query(int m, int n, int32_t *lwork)
{
    const fx_blas_tab *t = fx_blas();
    int32_t M = m, N = n, LDU = m, LDVT = m < n ? m : n, LWORK = -1, INFO = 0;
    double tmp = 0.0;

    if (m < 1 || n < 1)
        return FIDES_ERR_VALUE;
    /* _linalg_svd.hh:79-93: ldu = u_shape0 = m and ldvh = vh_shape0 = min(m, n) for "S"
     * (u_vh_shapes :33-37); call_gesdd(&jobz, &intm, &intn, NULL, &intm, NULL, NULL, &ldu,
     * NULL, &ldvh, &tmp, &lwork, NULL, NULL, &info): LDA is M */
    t->dgesdd("S", &M, &N, NULL, &M, NULL, NULL, &LDU, NULL, &LDVT, &tmp, &LWORK, NULL,
              &INFO, 1);
    if (INFO != 0)
        return FIDES_ERR_RUNTIME;    /* hh:94 -100 -> module.cc:525-528 "Memory error in
                                      * scipy.linalg.svd." (RuntimeError) */
    LWORK = (int32_t) tmp;           /* hh:96 (CBLAS_INT)(real_part(tmp)) */
    if (LWORK == 0)
        LWORK = 1;                   /* hh:97 */
    *lwork = LWORK;
    return FIDES_OK;
}

int fx_sp_svd_s(int layout, int m, int n, const double *a, double *s, double *U, double *VT)
{
    const fx_blas_tab *t = fx_blas();
    int32_t M = m, N = n, LDU = m, LDVT, LWORK, INFO = 0, *iwork;
    double *buf, *data, *bufU, *bufVT, *S;
    int64_t mn;
    size_t k;
    int st;

    if (layout != FX_ROW && layout != FX_COL)
        return FIDES_ERR_VALUE;
    if (m < 1 || n < 1)
        return FIDES_ERR_UNSUPPORTED;    /* C-only (contract 2.3): scipy's size-0 path
                                          * _decomp_svd.py:167-183; fx_sp_orth answers
                                          * m == 0 and k == 0 itself */
    mn = (int64_t) m * n;
    /* C-only size guard (decision H3, fx_sp_svd's pattern), before a is read: where m * n
     * fits an int32 but dgesdd's MINWRK for JOBZ "S" does not, the LP64 query wraps and
     * answers less than the minimum (from min(m, n) = 26754 on path 5, 23170 on path 3),
     * and scipy has no guard for it. Where m * n does not fit, scipy's index guard below
     * applies whatever the workspace, after the finiteness check, as in scipy. */
    if (mn <= INT32_MAX && svd_s_minwrk(m, n) > INT32_MAX)
        return FIDES_ERR_UNSUPPORTED;
    if (!all_finite((size_t) mn, a))
        return FIDES_ERR_VALUE;          /* _decomp_svd.py:151 _asarray_validated */
    if (mn > INT32_MAX)
        return FIDES_ERR_VALUE;          /* _decomp_svd.py:193-199: HAS_ILP64 is False and
                                          * max(m * min_mn, n * min_mn) = m * n: ValueError
                                          * ("Indexing a matrix of ... elements would incur
                                          * an in integer overflow in LAPACK ..."), before
                                          * any LAPACK call */
    st = fx_sp_svd_s_query(m, n, &LWORK);
    if (st != FIDES_OK)
        return st;
    if (LWORK < 1)
        return FIDES_ERR_UNSUPPORTED;    /* C-only, the second half of the guard: never
                                          * reached once it passed (MAXWRK >= MINWRK) */
    k = (size_t) (m < n ? m : n);
    LDVT = (int32_t) k;
    /* hh:114-137: one buffer work | data | buf_U | buf_Vh (lwork + m n + m k + k n); S is
     * the output array (module.cc:474); iwork of 8 * min(m, n) (hh:142) */
    buf = alloc((size_t) LWORK + (size_t) mn + (size_t) m * k + k * (size_t) n,
                sizeof(double));
    S = alloc(k, sizeof(double));
    iwork = alloc(8 * k, sizeof(int32_t));
    if (buf == NULL || S == NULL || iwork == NULL) {
        st = FIDES_ERR_NOMEM;
    } else {
        data = buf + LWORK;
        bufU = data + mn;
        bufVT = bufU + (size_t) m * k;
        to_colmajor(layout, m, n, a, data);         /* hh:174 copy_slice_F */
        t->dgesdd("S", &M, &N, data, &M, S, bufU, &LDU, bufVT, &LDVT, buf, &LWORK, iwork,
                  &INFO, 1);                        /* hh:178 */
        if (INFO > 0) {
            st = FIDES_ERR_LINALG;    /* _decomp_svd.py:25-26 "SVD did not converge" */
        } else if (INFO < 0) {
            st = FIDES_ERR_VALUE;     /* _decomp_svd.py:27-34 */
        } else {
            memcpy(s, S, k * sizeof(double));
            if (U != NULL)
                to_rowmajor(m, (int) k, bufU, U);     /* hh:191 copy_slice_F_to_C */
            if (VT != NULL)
                to_rowmajor((int) k, n, bufVT, VT);   /* hh:194 */
        }
    }
    free(buf);
    free(S);
    free(iwork);
    return st;
}

int fx_sp_orth(int m, int k, const double *a, double *q, int *num)
{
    int r = m < k ? m : k, i, j, cnt = 0, st;
    double *s, *U, tol;

    if (m < 0 || k < 0)
        return FIDES_ERR_VALUE;
    if (m == 0 || k == 0) {
        *num = 0;                        /* svd's size-0 path (_decomp_svd.py:167-183): no
                                          * singular value, num = 0, Q = u[:, :0] (:402) */
        return FIDES_OK;
    }
    s = alloc((size_t) r + (size_t) m * (size_t) r, sizeof(double));
    if (s == NULL)
        return FIDES_ERR_NOMEM;
    U = s + r;
    st = fx_sp_svd_s(FX_ROW, m, k, a, s, U, NULL);    /* :396 svd(A, full_matrices=False) */
    if (st == FIDES_OK) {
        /* :397-400: M, N = u.shape[0], vh.shape[1] = m, k; rcond = eps * max(M, N), one
         * exact product; tol = np.amax(s, initial=0.) * rcond. s >= 0 (dgesdd), so the
         * initial 0. changes nothing that s > tol sees, and tol only feeds s > tol: its
         * zero sign and NaN payload do not matter, and fx_np_max_reduce propagates a NaN
         * as np.amax does. */
        tol = fx_np_max_reduce(r, s, 1) * (0x1p-52 * (double) (m > k ? m : k));
        for (i = 0; i < r; i++)
            cnt += s[i] > tol;                        /* :401 np.sum(s > tol) */
        for (i = 0; i < m; i++)
            for (j = 0; j < cnt; j++)
                q[(size_t) i * cnt + j] = U[(size_t) i * r + j];    /* :402 u[:, :num] */
        *num = cnt;
    }
    free(s);
    return st;
}

/* ======================================================================= */
/* P1d Task 4 -- np.linalg.eigvalsh of has_negative_curvature (mi:898)      */
/* ======================================================================= */
/* Contract docs/plans/2026-11-30-p1d-interfaces-start.md P1d-8, §2.3, §3.3 row mi:898;
 * decision P1d-D11. The sources read in Task 4 Step 1 (numpy 2.5.4 sdist, md5 in the
 * commit message): numpy/linalg/_linalg.py eigvalsh (py below, :1343-1360) and
 * numpy/linalg/umath_linalg.cpp (cpp below: call_evd :1323-1335, init_evd :1342-1416,
 * eigh_wrapper :1557-1618, eigvalshlo :1641-1649, linearize_matrix :867-910,
 * get_fp_invalid_and_clear and set_fp_invalid_or_clear :432-447). The P1b helpers above are
 * reused: to_colmajor (numpy's linearize_matrix, dcopy: bit copies) and alloc (at least one
 * element). There is no finiteness check: every input reaches dsyevd, which reads the lower
 * triangle only. */

/* ---- np.linalg.eigvalsh -------------------------------------------------------------- */

int fx_np_eigvalsh(int n, const double *a, double *w)
{
    const fx_blas_tab *t;
    int64_t N = n, LDA = n, LWORK = -1, LIWORK = -1, IQ = 0, INFO = 0;
    double WQ = 0.0, *mem, *A, *W, *work;
    int64_t *iwork;
    void *mem2;
    size_t un, nn;
    int st;

    if (a == NULL || w == NULL || n < 1 || n > 46340)
        return FIDES_ERR_VALUE;          /* C-only (contract §2.3) */
    t = fx_blas();
    if (t == NULL)
        return FIDES_ERR_BLAS;
    un = (size_t) n;
    nn = un * un;
    /* cpp:1352-1371 init_evd: one buffer a | w of N * (N + 1) doubles, W after N * N;
     * LDA = max(N, 1) = N (n >= 1 here) */
    mem = alloc(nn + un, sizeof(double));
    if (mem == NULL)
        return FIDES_ERR_NOMEM;          /* cpp:1356-1359, :1406-1407: MemoryError */
    A = mem;
    W = mem + nn;
    /* cpp:1373-1389: the query, LWORK = LIWORK = -1, on one double and one fortran_int
     * (int64_t in this ILP64 build); A and W are not read. A query with info != 0 makes
     * init_evd return 0, and eigh_wrapper then writes nothing and raises nothing
     * (cpp:1576, :1617): numpy's output stays unwritten, which C cannot reproduce (C-only;
     * every argument is valid for 1 <= n <= 46340, so dsyevd answers info 0). An answer
     * that a cast to int64_t cannot hold, or a negative LIWORK, is refused the same way
     * (numpy casts without a check; unreachable at these sizes). */
    t->npl_dsyevd("N", "L", &N, A, &LDA, W, &WQ, &LWORK, &IQ, &LIWORK, &INFO, 1, 1);
    if (INFO != 0 || !(WQ >= 0.0 && WQ < 0x1p63) || IQ < 0) {
        free(mem);
        return FIDES_ERR_UNSUPPORTED;
    }
    LWORK = (int64_t) WQ;                /* cpp:1387 (fortran_int)query_work_size */
    LIWORK = IQ;                         /* cpp:1388 */
    /* cpp:1391-1402: one buffer work | iwork of LWORK doubles, then LIWORK fortran_ints */
    mem2 = alloc((size_t) LWORK * sizeof(double) + (size_t) LIWORK * sizeof(int64_t), 1);
    if (mem2 == NULL) {
        free(mem);
        return FIDES_ERR_NOMEM;          /* cpp:1392-1394, :1406-1407 */
    }
    work = mem2;
    iwork = (int64_t *) ((char *) mem2 + (size_t) LWORK * sizeof(double));
    /* cpp:1580, :1590 linearize_matrix: the C-ordered a into the column-major A, element by
     * element (dcopy: bit copies, signed zeros and NaN payloads kept) */
    to_colmajor(FX_ROW, n, n, a, A);
    /* cpp:1591 call_evd: JOBZ 'N', UPLO 'L' (eigvalshlo, cpp:1648), LWORK and LIWORK exactly
     * the query values (P1d-D11; S5-13) */
    t->npl_dsyevd("N", "L", &N, A, &LDA, W, work, &LWORK, iwork, &LIWORK, &INFO, 1, 1);
    if (INFO != 0) {
        /* cpp:1603-1606: error_occurred, so FE_INVALID is set at cpp:1617, which the
         * errstate of py:1356-1359 turns into LinAlgError("Eigenvalues did not converge").
         * numpy fills its own output with NaNs (nan_matrix); C leaves w as it was. */
        st = FIDES_ERR_LINALG;
    } else {
        /* cpp:1592-1596 delinearize_matrix (dcopy: bit copies), ascending. With info 0 an
         * FE_INVALID raised inside dsyevd is cleared (cpp:1617; p0-facts correction 3): C
         * never reads the FP flags. */
        memcpy(w, W, un * sizeof(double));
        st = FIDES_OK;
    }
    free(mem2);
    free(mem);
    return st;
}
