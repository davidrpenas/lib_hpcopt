/*
 * test_fidesc_linked.c -- block 1fl of validation/run_all_tests.sh: fidesc's
 * linked OpenBLAS backend, the way CORE builds and links it.
 *
 * The vendored fidesc (src/fidesc/, compiled with the flags the Makefile gives
 * it, -DFX_BLAS_LINKED among them) linked to the system OpenBLAS that CORE
 * links, run on the reference problems of fidesc's own linked-check: the
 * fixtures of fidesc's A3 test, copied into validation/fidesc_linked_ref.json
 * by tools/vendor_fidesc.sh. fidesc's bit-exact build dlopens numpy's and
 * scipy's OpenBLAS copies; here the kernels and libm differ, so the final f
 * and x must agree within the fixture's tolerance, not bit for bit:
 *     |f - f_ref|        <= f_rel * max(1, |f_ref|)
 *     max_i |x_i - xr_i| <= x_rel * max(1, max_i |xr_i|)
 *
 * The problems are rebuilt in C, with no Python in the loop:
 *   rosen     fidesc's problems/fidesprob.c rosen(): f, g, H in closed form;
 *   fletcher  fidesprob.c fletcher_eval(): 4 residuals in 2 parameters;
 *   NIST      by name, through lib's own benchmarks/nist C seam
 *             (nist_c_ssr_residuals_jacobian); fidesc's problems/nist is the
 *             same port, md5-identical (vendored from lib_hpcopt 30aaeef).
 *   Cost form: f = sum r^2, g = 2 J^T r, H = 2 J^T J in fidesprob.c's loop
 *   order; residual form: r and J (m x n, row-major).
 *
 * stdin, as validation/fidesc_linked_ref.py writes it from the JSON:
 *   TOL <f_rel> <x_rel>
 *   PROBLEMS <count>
 *   then, once per problem:
 *   P <label> <pid> <fun_kind> <hu_kind> <n> <m>   pid: fidesprob id (101
 *                                  rosen, 102 fletcher, 1..27 NIST);
 *                                  fun_kind 0 FG, 1 FGH, 2 RES
 *   LB <n values>
 *   UB <n values>
 *   X0 <n values>
 *   F <value>
 *   X <n values>
 *
 * fidesc runs with fides_options_default and, for hu_kind != 0 (FIDES_HU_NONE),
 * fides_hessian_update_init(hu_kind). The final f and x compared are
 * fides_result.fval_min and .x_min, as fidesc's A2 generator
 * (tools/gen_linked_fixtures.py, harness/linked_ref.py run()) records them. One "ok  :" or "FAIL:" line per
 * problem, then the linked-backend check, then a summary line. Exit 0 iff
 * every line is ok.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "fidesc.h"
#include "fidesc_internal.h"
#include "nist/nist_capi.h"

/* The port's "this point is not evaluable" cost (benchmarks/nist/nist_bench.c). */
#define NIST_NOT_EVALUABLE 1e300

enum { PK_ROSEN = 0, PK_FLETCHER = 1, PK_NIST = 2 };

typedef struct problem {
    int kind;   /* PK_* */
    int id;     /* NIST id 1..27; 0 otherwise */
    int n, m;   /* parameters, residuals (0: no residual form) */
} problem;

static int all_finite(int n, const double *x)
{
    int i;
    for (i = 0; i < n; i++)
        if (!isfinite(x[i])) return 0;
    return 1;
}

static void fill_nan(size_t k, double *a)
{
    size_t i;
    if (a)
        for (i = 0; i < k; i++) a[i] = NAN;
}

/* fidesprob.c rosen(), unchanged: fides' tests/test_minimize.py:32-58. */
static void rosen(const double *x, double *f, double *g, double *H)
{
    const double a = x[1] - x[0] * x[0], b = 1.0 - x[0];
    *f = 100.0 * (a * a) + b * b;
    if (g) {
        g[0] = -400.0 * a * x[0] - 2.0 * b;
        g[1] = 200.0 * a;
    }
    if (H) {
        H[0] = 1200.0 * (x[0] * x[0]) - 400.0 * x[1] + 2.0;
        H[1] = -400.0 * x[0];
        H[2] = -400.0 * x[0];
        H[3] = 200.0;
    }
}

/* fidesprob.c fletcher_eval(), unchanged: test_minimize.py:61-80; J column-major 4 x 2. */
static void fletcher_eval(const double *x, double *r, double *Jc)
{
    const double s102 = sqrt(10.2), s108 = sqrt(10.8);
    r[0] = s102 * x[0];
    r[1] = s108 * x[1];
    r[2] = 4.6 - x[0] * x[0];
    r[3] = 4.9 - x[1] * x[1];
    Jc[0] = s102; Jc[1] = 0.0;  Jc[2] = -2.0 * x[0]; Jc[3] = 0.0;
    Jc[4] = 0.0;  Jc[5] = s108; Jc[6] = 0.0;         Jc[7] = -2.0 * x[1];
}

/* fidesprob.c ssq_derivatives(), unchanged: g = 2 J^T r, H = 2 J^T J from a
   column-major J, bitwise symmetric H. */
static void ssq_derivatives(int n, int m, const double *r, const double *Jc, double *g, double *H)
{
    int i, j, k;
    if (g)
        for (j = 0; j < n; j++) {
            const double *cj = Jc + (size_t) j * m;
            double acc = 0.0;
            for (i = 0; i < m; i++) acc += cj[i] * r[i];
            g[j] = 2.0 * acc;
        }
    if (H)
        for (j = 0; j < n; j++)
            for (k = 0; k < n; k++) {
                const double *cj = Jc + (size_t) j * m, *ck = Jc + (size_t) k * m;
                double acc = 0.0;
                for (i = 0; i < m; i++) acc += cj[i] * ck[i];
                H[(size_t) j * n + k] = 2.0 * acc;
            }
}

/* r (m) and the column-major J (m*n) at a finite x, *ssr = sum r^2:
   0 ok, 1 not evaluable, -1 bad call. */
static int res_colmajor(const problem *p, const double *x, double *r, double *Jc, double *ssr)
{
    if (p->kind == PK_FLETCHER) {
        int i;
        double s = 0.0;
        fletcher_eval(x, r, Jc);
        for (i = 0; i < p->m; i++) s += r[i] * r[i];
        *ssr = s;
        return 0;
    } else {
        double f = nist_c_ssr_residuals_jacobian(p->id, x, r, Jc);
        if (isnan(f)) return -1;
        if (f == NIST_NOT_EVALUABLE) return 1;
        *ssr = f;
        return 0;
    }
}

/* FIDES_FUN_FG / FIDES_FUN_FGH (H is NULL in FG mode). A point that cannot be
   evaluated is NaN outputs and 0; -1 from the port is a harness error (1). */
static int cb_fgh(const double *x, double *f, double *g, double *H, void *ctx)
{
    const problem *p = (const problem *) ctx;
    const size_t n = (size_t) p->n, m = (size_t) p->m;
    double *r, *Jc, ssr = 0.0;
    int rc;
    if (!all_finite(p->n, x)) {
        *f = NAN;
        fill_nan(n, g);
        fill_nan(n * n, H);
        return 0;
    }
    if (p->kind == PK_ROSEN) {
        rosen(x, f, g, H);
        return 0;
    }
    r = (double *) malloc(sizeof(double) * m);
    Jc = (double *) malloc(sizeof(double) * m * n);
    if (r == NULL || Jc == NULL) {
        free(r);
        free(Jc);
        return 1;
    }
    rc = res_colmajor(p, x, r, Jc, &ssr);
    if (rc == 0) {
        *f = ssr;
        ssq_derivatives(p->n, p->m, r, Jc, g, H);
    } else if (rc == 1) {
        *f = NAN;
        fill_nan(n, g);
        fill_nan(n * n, H);
    }
    free(r);
    free(Jc);
    return rc < 0 ? 1 : 0;
}

/* FIDES_FUN_RES: r (m) and J (m x n, row-major). */
static int cb_res(const double *x, double *r, double *J, void *ctx)
{
    const problem *p = (const problem *) ctx;
    const size_t n = (size_t) p->n, m = (size_t) p->m;
    size_t i, j;
    double *Jc, ssr;
    int rc;
    if (!all_finite(p->n, x)) {
        fill_nan(m, r);
        fill_nan(m * n, J);
        return 0;
    }
    Jc = (double *) malloc(sizeof(double) * m * n);
    if (Jc == NULL) return 1;
    rc = res_colmajor(p, x, r, Jc, &ssr);
    if (rc == 0) {
        for (i = 0; i < m; i++)
            for (j = 0; j < n; j++) J[i * n + j] = Jc[j * m + i];
    } else if (rc == 1) {
        fill_nan(m, r);
        fill_nan(m * n, J);
    }
    free(Jc);
    return rc < 0 ? 1 : 0;
}

/* The problem a fixture's pid names (fidesprob ids, problems/fidesprob.h):
   101 rosen, 102 fletcher, 1..27 NIST (lib_hpcopt numbering). */
static int resolve(int pid, problem *p)
{
    int n = 0, m = 0;
    memset(p, 0, sizeof *p);
    if (pid == 101) {
        p->kind = PK_ROSEN;
        p->n = 2;
        p->m = 0;
        return 0;
    }
    if (pid == 102) {
        p->kind = PK_FLETCHER;
        p->n = 2;
        p->m = 4;
        return 0;
    }
    if (pid >= 1 && pid <= 27 && nist_c_info(pid, &n, &m, NULL, NULL) == 0) {
        p->kind = PK_NIST;
        p->id = pid;
        p->n = n;
        p->m = m;
        return 0;
    }
    return -1;
}

/* "<tag> v1 ... vk" from stdin into v; 0 on success. */
static int read_vec(const char *tag, int k, double *v)
{
    char got[32];
    int i;
    if (scanf("%31s", got) != 1 || strcmp(got, tag) != 0) return -1;
    for (i = 0; i < k; i++)
        if (scanf("%lf", &v[i]) != 1) return -1;
    return 0;
}

int main(void)
{
    char tag[32], name[128];
    double frel = 0.0, xrel = 0.0;
    int np = 0, k, passes = 0, fails = 0, linked_ok;
    const char *cn, *cs;

    if (scanf("%31s %lf %lf", tag, &frel, &xrel) != 3 || strcmp(tag, "TOL") != 0 ||
        !(frel > 0.0) || !(xrel > 0.0)) {
        printf("FAIL: input: no valid TOL line\n");
        return 1;
    }
    if (scanf("%31s %d", tag, &np) != 2 || strcmp(tag, "PROBLEMS") != 0 || np < 1) {
        printf("FAIL: input: no valid PROBLEMS line\n");
        return 1;
    }
    for (k = 0; k < np; k++) {
        int pid, fk, hk, n, m, i, st;
        double *lb, *ub, *x0, *xr, fr, df, dx, xinf, ftol, xtol;
        problem p;
        fides_fun fun;
        fides_hessian_update hu;
        const fides_hessian_update *hup = NULL;
        fides_optimizer *opt = NULL;
        fides_result res;
        static const char *kinds[] = { "FG", "FGH", "RES" };

        if (scanf("%31s %127s %d %d %d %d %d", tag, name, &pid, &fk, &hk, &n, &m) != 7 || strcmp(tag, "P") != 0 ||
            fk < 0 || fk > 2 || hk < 0 || hk > 12 || n < 1 || n > 1000 || m < 0 || m > 1000000) {
            printf("FAIL: input: problem %d has no valid P line\n", k + 1);
            return 1;
        }
        lb = (double *) malloc(sizeof(double) * (size_t) n);
        ub = (double *) malloc(sizeof(double) * (size_t) n);
        x0 = (double *) malloc(sizeof(double) * (size_t) n);
        xr = (double *) malloc(sizeof(double) * (size_t) n);
        if (lb == NULL || ub == NULL || x0 == NULL || xr == NULL) {
            printf("FAIL: out of memory\n");
            return 1;
        }
        if (read_vec("LB", n, lb) || read_vec("UB", n, ub) || read_vec("X0", n, x0) ||
            read_vec("F", 1, &fr) || read_vec("X", n, xr)) {
            printf("FAIL: input: problem %d (%s) is not P/LB/UB/X0/F/X\n", k + 1, name);
            return 1;
        }
        if (resolve(pid, &p) != 0) {
            printf("FAIL: %s: no problem with pid %d here (101 rosen, 102 fletcher, 1..27 NIST)\n", name, pid);
            fails++;
            goto next;
        }
        if (p.n != n || p.m != m) {
            printf("FAIL: %s %s: the fixture says n=%d m=%d, the problem has n=%d m=%d\n",
                   name, kinds[fk], n, m, p.n, p.m);
            fails++;
            goto next;
        }
        if (fk == FIDES_FUN_RES && p.m == 0) {
            printf("FAIL: %s RES: this problem has no residual form\n", name);
            fails++;
            goto next;
        }
        fun.kind = fk;
        fun.fgh = (fk == FIDES_FUN_RES) ? NULL : cb_fgh;
        fun.res = (fk == FIDES_FUN_RES) ? cb_res : NULL;
        fun.ctx = &p;
        if (hk != FIDES_HU_NONE) {
            fides_hessian_update_init(&hu, hk);
            hup = &hu;
        }
        st = fides_create(&opt, n, (fk == FIDES_FUN_RES) ? p.m : 0, lb, ub, &fun, hup, NULL);
        if (st != FIDES_OK) {
            printf("FAIL: %s %s hu=%d: fides_create returned %s\n", name, kinds[fk], hk, fides_status_name(st));
            fails++;
            goto next;
        }
        st = fides_minimize(opt, x0, NULL, 0u, &res);
        if (!res.initialized || !isfinite(res.fval_min) || res.x_min == NULL) {
            printf("FAIL: %s %s hu=%d: no finite point (status %s, exitflag %d, fval_min %g)\n",
                   name, kinds[fk], hk, fides_status_name(st), res.exitflag, res.fval_min);
            fides_destroy(opt);
            fails++;
            goto next;
        }
        df = fabs(res.fval_min - fr);
        dx = 0.0;
        xinf = 0.0;
        for (i = 0; i < n; i++) {
            double d = fabs(res.x_min[i] - xr[i]);
            if (isnan(d) || isnan(dx)) dx = NAN; /* a NaN coordinate keeps dx NaN: a FAIL below */
            else if (d > dx) dx = d;
            if (fabs(xr[i]) > xinf) xinf = fabs(xr[i]);
        }
        ftol = frel * (fabs(fr) > 1.0 ? fabs(fr) : 1.0);
        xtol = xrel * (xinf > 1.0 ? xinf : 1.0);
        if (df <= ftol && dx <= xtol) {
            printf("ok  : %s %s hu=%d: f=%.17g (ref %.17g), |df|=%.2e <= %.2e, max|dx|=%.2e <= %.2e "
                   "(status %s, exitflag %d, %ld iterations)\n", name, kinds[fk], hk, res.fval_min, fr, df, ftol,
                   dx, xtol, fides_status_name(st), res.exitflag, res.iterations);
            passes++;
        } else {
            printf("FAIL: %s %s hu=%d: f=%.17g (ref %.17g), |df|=%.2e (limit %.2e), max|dx|=%.2e (limit %.2e) "
                   "(status %s, exitflag %d, %ld iterations)\n", name, kinds[fk], hk, res.fval_min, fr, df, ftol,
                   dx, xtol, fides_status_name(st), res.exitflag, res.iterations);
            printf("      x =");
            for (i = 0; i < n; i++) printf(" %.17g", res.x_min[i]);
            printf("\n");
            fails++;
        }
        fides_destroy(opt);
next:
        free(lb);
        free(ub);
        free(x0);
        free(xr);
    }

    /* The backend these runs used: the linked one answers "linked" for both
       builds and -1 for the thread count, the dlopen one names an
       OpenBLAS core and a thread count. fx_blas_init is idempotent (fides_create
       already called it); it is called here so the check holds even if no run started. */
    (void) fx_blas_init();
    cn = fx_blas_config(FX_NPL);
    cs = fx_blas_config(FX_SPL);
    linked_ok = cn != NULL && cs != NULL && strcmp(cn, "linked") == 0 && strcmp(cs, "linked") == 0 &&
                fx_blas_num_threads(FX_NPL) == -1 && fx_blas_num_threads(FX_SPL) == -1;
    if (linked_ok)
        printf("ok  : the BLAS layer is fidesc's linked backend (config \"linked\", thread count -1)\n");
    else
        printf("FAIL: the BLAS layer is not the linked backend: config \"%s\" / \"%s\", threads %d / %d\n",
               cn ? cn : "(null)", cs ? cs : "(null)", fx_blas_num_threads(FX_NPL), fx_blas_num_threads(FX_SPL));

    printf("1fl: %d of %d problems within the tolerance (f_rel %g, x_rel %g)\n", passes, np, frel, xrel);
    return (fails == 0 && passes == np && linked_ok) ? 0 : 1;
}
