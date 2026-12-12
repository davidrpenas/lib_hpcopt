/* test_capi.c -- the C side of the seam, compiled as C.
 *
 * This is the only test in benchmarks/nist/test that is not C++, and that is
 * the whole point: it is a translation unit that has never seen a C++ header,
 * linked against the same objects the CORE binary links, exactly as the task
 * 7.3 benchmark will be. A seam that only ever gets compiled by the C++
 * compiler proves nothing about the thing it exists for.
 *
 * It does NOT re-test the numerics of the port -- test_certified, test_golden
 * and test_jacobian already do that from C++. It tests the seam: that ids,
 * metadata, start points, bounds and the Jacobian LAYOUT survive the crossing,
 * and that a bad id comes back as a value instead of an exception.
 *
 * Its own test harness is eight lines, rather than a C port of
 * test_harness.hpp, because that header is C++ (inline variables, namespaces).
 */
#include "nist/nist_capi.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#define MAX_M 256   /* largest m over the 27 problems is 250 (gauss1-3) */
#define MAX_N 16    /* largest n is 9 (enso) */

static int g_checks;
static int g_failures;

static void check(int cond, const char *what)
{
    ++g_checks;
    if (!cond) {
        ++g_failures;
        printf("FAIL %s\n", what);
    }
}

/* MEIGO's convention, the same one test_harness.hpp uses: denom is
 * max(|want|, 1), so for a certified SSR below 1 the "relative" check is in
 * fact an absolute one. */
static int close_rel(double got, double want, double tol)
{
    const double denom = fabs(want) > 1.0 ? fabs(want) : 1.0;
    return fabs(got - want) / denom <= tol;
}

/* ------------------------------------------------------------------ */
/* 1. The count, and the two problems the brief names explicitly.      */
/* ------------------------------------------------------------------ */
static void test_info(void)
{
    int n = -1, m = -1, rc;
    const char *name = NULL;
    double fbst = -1.0;

    check(nist_c_num_problems() == 27, "num_problems == 27");

    rc = nist_c_info(1, &n, &m, &name, &fbst);
    check(rc == 0, "info(1) returns 0");
    check(n == 3, "info(1): n == 3");
    check(m == 154, "info(1): m == 154");
    check(name != NULL && strcmp(name, "bennett5") == 0, "info(1): name bennett5");
    check(close_rel(fbst, 0.00052404744073000005, 1e-15), "info(1): fbst");

    n = -1; m = -1; name = NULL; fbst = -1.0;
    rc = nist_c_info(27, &n, &m, &name, &fbst);
    check(rc == 0, "info(27) returns 0");
    check(n == 2, "info(27): n == 2");
    check(m == 6, "info(27): m == 6");
    check(name != NULL && strcmp(name, "boxbod") == 0, "info(27): name boxbod");
    check(close_rel(fbst, 1168.0088765999999, 1e-15), "info(27): fbst");

    /* Every out-pointer is optional. A caller that only wants m must not have
     * to declare four variables. */
    m = -1;
    check(nist_c_info(18, NULL, &m, NULL, NULL) == 0, "info(18) with NULLs");
    check(m == 14, "info(18): m == 14 through NULL siblings");
}

/* ------------------------------------------------------------------ */
/* 2. Bad ids. The port throws std::out_of_range; nothing may escape.  */
/*    If one did, this process would std::terminate instead of        */
/*    printing a verdict -- which is itself the RED for this block.    */
/* ------------------------------------------------------------------ */
static void test_bad_ids(void)
{
    static const int bad[] = { 0, 28, -1, 1000 };
    double b[MAX_N], R[MAX_M], J[MAX_M * MAX_N];
    double lb[MAX_N], ub[MAX_N];
    int k;

    /* Nonsense, on purpose: the id has to be rejected before the port looks
     * at the point at all. */
    for (k = 0; k < MAX_N; ++k) b[k] = -98765.0;

    for (k = 0; k < (int)(sizeof bad / sizeof bad[0]); ++k) {
        const int id = bad[k];
        char what[96];
        double f;

        snprintf(what, sizeof what, "id=%d info -> -1", id);
        check(nist_c_info(id, NULL, NULL, NULL, NULL) == -1, what);

        snprintf(what, sizeof what, "id=%d bounds -> -1", id);
        check(nist_c_bounds(id, lb, ub) == -1, what);

        snprintf(what, sizeof what, "id=%d start -> -1", id);
        check(nist_c_start(id, 0, b) == -1, what);

        f = nist_c_ssr(id, b);
        snprintf(what, sizeof what, "id=%d ssr -> NaN", id);
        check(isnan(f), what);

        f = nist_c_ssr_residuals(id, b, R);
        snprintf(what, sizeof what, "id=%d ssr_residuals -> NaN", id);
        check(isnan(f), what);

        snprintf(what, sizeof what, "id=%d residuals_jacobian -> -1", id);
        check(nist_c_residuals_jacobian(id, b, R, J) == -1, what);
    }
}

/* ------------------------------------------------------------------ */
/* 3. NULL arguments and a `which` outside 0..2.                       */
/* ------------------------------------------------------------------ */
static void test_bad_args(void)
{
    double b[MAX_N], R[MAX_M], J[MAX_M * MAX_N];

    check(nist_c_start(18, 3, b) == -1, "start(18, which=3) -> -1");
    check(nist_c_start(18, -1, b) == -1, "start(18, which=-1) -> -1");
    check(nist_c_start(18, 0, NULL) == -1, "start(18, b=NULL) -> -1");

    check(isnan(nist_c_ssr(18, NULL)), "ssr(18, NULL) -> NaN");
    check(isnan(nist_c_ssr_residuals(18, NULL, R)), "ssr_residuals(18, b=NULL) -> NaN");
    check(nist_c_start(18, 2, b) == 0, "start(18, xbst) for the NULL-R check");
    check(isnan(nist_c_ssr_residuals(18, b, NULL)), "ssr_residuals(18, R=NULL) -> NaN");
    check(nist_c_residuals_jacobian(18, b, R, NULL) == -1, "rj(18, J=NULL) -> -1");
    check(nist_c_residuals_jacobian(18, b, NULL, J) == -1, "rj(18, R=NULL) -> -1");

    /* bounds takes NULL for either side independently. */
    check(nist_c_bounds(18, b, NULL) == 0, "bounds(18, ub=NULL) -> 0");
    check(nist_c_bounds(18, NULL, b) == 0, "bounds(18, lb=NULL) -> 0");
}

/* ------------------------------------------------------------------ */
/* 4. The certified check, through the seam, for all 27.               */
/*    Same two tolerances as test_certified.cpp: 1e-9 relative, and    */
/*    1e-18 ABSOLUTE for lanczos1-3 (ids 12-14), whose certified SSR   */
/*    is so small that the standard check would be vacuous. mgh17 is   */
/*    deliberately NOT in the absolute group.                          */
/* ------------------------------------------------------------------ */
static void test_certified(void)
{
    int id;
    for (id = 1; id <= 27; ++id) {
        int n = 0, m = 0;
        const char *name = NULL;
        double fbst = 0.0, f;
        double xbst[MAX_N];
        char what[128];

        check(nist_c_info(id, &n, &m, &name, &fbst) == 0, "info in certified loop");
        check(n > 0 && n <= MAX_N && m > 0 && m <= MAX_M, "n, m within the test buffers");
        check(nist_c_start(id, 2, xbst) == 0, "start(which=2) in certified loop");

        f = nist_c_ssr(id, xbst);
        snprintf(what, sizeof what, "id=%2d %-10s ssr(xbst) vs fbst", id, name);
        if (id >= 12 && id <= 14)
            check(fabs(f - fbst) <= 1e-18, what);       /* lanczos1-3 */
        else
            check(close_rel(f, fbst, 1e-9), what);

        printf("  %2d %-10s n=%d m=%3d ssr=%.10e cert=%.10e\n",
               id, name, n, m, f, fbst);
    }
}

/* ------------------------------------------------------------------ */
/* 5. The three start points and the bounds.                           */
/* ------------------------------------------------------------------ */
static void test_starts_and_bounds(void)
{
    int id;
    for (id = 1; id <= 27; ++id) {
        int n = 0, j, w;
        double lb[MAX_N], ub[MAX_N], b[MAX_N];
        char what[128];

        check(nist_c_info(id, &n, NULL, NULL, NULL) == 0, "info in bounds loop");

        for (j = 0; j < MAX_N; ++j) lb[j] = ub[j] = -98765.0;
        check(nist_c_bounds(id, lb, ub) == 0, "bounds returns 0");
        for (j = 0; j < n; ++j) {
            snprintf(what, sizeof what, "id=%d bounds[%d] written and lb < ub", id, j);
            check(lb[j] != -98765.0 && ub[j] != -98765.0 && lb[j] < ub[j], what);
        }
        snprintf(what, sizeof what, "id=%d bounds wrote exactly n entries", id);
        check(lb[n] == -98765.0 && ub[n] == -98765.0, what);

        for (w = 0; w <= 2; ++w) {
            for (j = 0; j < MAX_N; ++j) b[j] = -98765.0;
            snprintf(what, sizeof what, "id=%d start(which=%d) -> 0", id, w);
            check(nist_c_start(id, w, b) == 0, what);
            for (j = 0; j < n; ++j) {
                snprintf(what, sizeof what, "id=%d start(%d)[%d] finite", id, w, j);
                check(b[j] != -98765.0 && isfinite(b[j]), what);
            }
            snprintf(what, sizeof what, "id=%d start(%d) wrote exactly n", id, w);
            check(b[n] == -98765.0, what);
        }

        /* The certified point is inside the box the library will be given. */
        check(nist_c_start(id, 2, b) == 0, "start(xbst) for the in-box check");
        for (j = 0; j < n; ++j) {
            snprintf(what, sizeof what, "id=%d xbst[%d] in [lb, ub]", id, j);
            check(b[j] >= lb[j] && b[j] <= ub[j], what);
        }
    }
}

/* ------------------------------------------------------------------ */
/* 6. residuals_jacobian fills m residuals and m*n Jacobian entries,   */
/*    and not one double more.                                         */
/* ------------------------------------------------------------------ */
static void test_fill(void)
{
    int id;
    for (id = 1; id <= 27; ++id) {
        int n = 0, m = 0, i, k;
        double b[MAX_N], R[MAX_M], J[MAX_M * MAX_N];
        double f, ssq;
        char what[128];

        check(nist_c_info(id, &n, &m, NULL, NULL) == 0, "info in fill loop");
        check(nist_c_start(id, 2, b) == 0, "start in fill loop");

        for (i = 0; i < MAX_M; ++i) R[i] = -98765.0;
        for (k = 0; k < MAX_M * MAX_N; ++k) J[k] = -98765.0;

        snprintf(what, sizeof what, "id=%d residuals_jacobian -> 0", id);
        check(nist_c_residuals_jacobian(id, b, R, J) == 0, what);

        for (i = 0; i < m; ++i) {
            snprintf(what, sizeof what, "id=%d R[%d] written and finite", id, i);
            check(R[i] != -98765.0 && isfinite(R[i]), what);
        }
        snprintf(what, sizeof what, "id=%d wrote exactly m residuals", id);
        check(R[m] == -98765.0, what);

        for (k = 0; k < m * n; ++k) {
            snprintf(what, sizeof what, "id=%d J[%d] written and finite", id, k);
            check(J[k] != -98765.0 && isfinite(J[k]), what);
        }
        snprintf(what, sizeof what, "id=%d wrote exactly m*n Jacobian entries", id);
        check(J[m * n] == -98765.0, what);

        /* The two cost paths agree, and R really is the residual vector whose
         * squares that cost is. */
        f = nist_c_ssr(id, b);
        ssq = 0.0;
        for (i = 0; i < m; ++i) ssq += R[i] * R[i];
        snprintf(what, sizeof what, "id=%d sum R^2 == ssr", id);
        check(close_rel(ssq, f, 1e-12), what);
    }
}

/* ------------------------------------------------------------------ */
/* 7. THE LAYOUT. J is column-major, J[i + j*m] = dR_i/db_j.           */
/*                                                                     */
/* Central differences of the residual vector, on five problems whose  */
/* models are algebraically tame at the certified point, compared      */
/* column by column and scaled by the column's own magnitude (an       */
/* absolute tolerance would pass trivially on columns whose entries    */
/* are tiny; a plain relative one would trip on the entries that cross */
/* zero).                                                              */
/*                                                                     */
/* The last check is the one that gives this block teeth: it asserts   */
/* that reading the SAME buffer row-major, J[i*n + j], does NOT match. */
/* Without it a transposed port would still pass every check above for */
/* a problem that happened to be symmetric enough.                     */
/* ------------------------------------------------------------------ */
static void fd_column(int id, const double *b, int n, int m, int j, double *col)
{
    double bp[MAX_N], bm[MAX_N];
    double Rp[MAX_M], Rm[MAX_M];
    const double scale = fabs(b[j]) > 1.0 ? fabs(b[j]) : 1.0;
    const double h = 1e-6 * scale;
    int k, i;

    for (k = 0; k < n; ++k) { bp[k] = b[k]; bm[k] = b[k]; }
    bp[j] += h;
    bm[j] -= h;
    nist_c_ssr_residuals(id, bp, Rp);
    nist_c_ssr_residuals(id, bm, Rm);
    for (i = 0; i < m; ++i) col[i] = (Rp[i] - Rm[i]) / (2.0 * h);
}

static void test_layout(void)
{
    static const int ids[] = { 4, 3, 18, 23, 27 };  /* danwood, chwirut2,
                                                       misra1a, rat42, boxbod */
    int t;
    for (t = 0; t < (int)(sizeof ids / sizeof ids[0]); ++t) {
        const int id = ids[t];
        int n = 0, m = 0, i, j;
        const char *name = NULL;
        double b[MAX_N], R[MAX_M], J[MAX_M * MAX_N], col[MAX_M];
        double worst_cm = 0.0, worst_rm = 0.0;
        char what[160];

        check(nist_c_info(id, &n, &m, &name, NULL) == 0, "info in layout loop");
        check(nist_c_start(id, 2, b) == 0, "start in layout loop");
        check(nist_c_residuals_jacobian(id, b, R, J) == 0, "rj in layout loop");

        for (j = 0; j < n; ++j) {
            double colmax = 0.0;
            fd_column(id, b, n, m, j, col);
            for (i = 0; i < m; ++i)
                if (fabs(col[i]) > colmax) colmax = fabs(col[i]);
            if (colmax < 1e-300) colmax = 1e-300;

            for (i = 0; i < m; ++i) {
                const double e_cm = fabs(J[i + j * m] - col[i]) / colmax;
                const double e_rm = fabs(J[i * n + j] - col[i]) / colmax;
                if (e_cm > worst_cm) worst_cm = e_cm;
                if (e_rm > worst_rm) worst_rm = e_rm;
            }
        }

        snprintf(what, sizeof what,
                 "id=%d %s column-major J[i + j*m] matches central differences"
                 " (worst %.3e)", id, name, worst_cm);
        check(worst_cm <= 1e-5, what);

        snprintf(what, sizeof what,
                 "id=%d %s row-major J[i*n + j] does NOT match (worst %.3e)"
                 " -- the layout check has teeth", id, name, worst_rm);
        check(worst_rm > 1e-5, what);

        printf("  %2d %-10s layout: column-major err %.3e, row-major err %.3e\n",
               id, name, worst_cm, worst_rm);
    }
}

int main(void)
{
    g_checks = 0;
    g_failures = 0;

    test_info();
    test_bad_ids();
    test_bad_args();
    test_certified();
    test_starts_and_bounds();
    test_fill();
    test_layout();

    printf("test_capi: %d checks, %d failures\n", g_checks, g_failures);
    return g_failures == 0 ? 0 : 1;
}
