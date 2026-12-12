/* test_nist_bench.c -- the NIST framework benchmark, checked against the port.
 *
 * Links the REAL benchmarks/nist/nist_bench.c (not a copy) against the four
 * NIST C++ objects the CORE binary links, plus the REAL
 * src/method_module/ls_gn.c.  The only thing stubbed is
 * hpcopt_setup_sampling_space: pulling in sampling_space.c and its callers
 * would drag half the solver layer into a unit test, and what this test needs
 * to know about it is exactly what the stub records -- that
 * setup_nist_benchmark calls it once per problem, so the sampling space is
 * rebuilt when the dimension changes under a suite.
 *
 * What is under test, in the order the assertions run:
 *
 *   1. setup_nist_benchmark(id=18) overrides dim, bounds, start points and VTR
 *      from the C seam rather than from the input file, and marks F0 with the
 *      input module's DBL_MAX "cost unknown" convention.
 *   2. The request-flag matrix of nistfunction: which of value/R/J/g comes
 *      back for each combination of compute_residual / compute_jacobian /
 *      compute_gradient, and that the sizes match the pointers.
 *   3. The numbers: value == sum(r^2) bit-exact, J == the complex-step golden
 *      Jacobian, g == 2*J^T*R (the SSQ convention ls_gn.c declares for this
 *      family).
 *   4. The certified point of ALL 27 problems reached through
 *      nist_suite_next_function, which is also what proves the suite rebuilds
 *      everything when the dimension changes (2 for misra1a, 9 for enso).
 *   5. The non-evaluable point: f == 1e300 from the port becomes
 *      value == DBL_MAX with every size 0 and every pointer NULL.  Checked to
 *      be the SENTINEL path and not the NaN one -- they are different failures
 *      and the report of task 7.2 is explicit that merging them makes every
 *      non-evaluable point look evaluable.
 *
 * Build (this is what block 1s of validation/run_all_tests.sh runs):
 *
 *   gcc -O2 -Wall -Wextra -ffp-contract=off -o t test_nist_bench.c \
 *       ../benchmarks/nist/nist_bench.c ../src/method_module/ls_gn.c \
 *       -I../include -I../include/method_module -I../include/method_module/eSS \
 *       -I../include/input -I../include/structure_data -I../include/output \
 *       -I../include/error -I../include/method_module_fortran \
 *       -I../benchmarks/bbob -I../benchmarks/nist -I../benchmarks/nist/include \
 *       ../benchmarks/nist/src/nist.o ../benchmarks/nist/src/nist_models.o \
 *       ../benchmarks/nist/src/nist_jacobian.o ../benchmarks/nist/src/nist_capi.o \
 *       -lstdc++ -lm && ./t
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#include <structure_paralleltestbed.h>
#include <ls_gn.h>

#include "nist/nist_capi.h"
#include "nist_bench.h"

/* The complex-step golden Jacobian shipped with the port.  Same file
 * test_jacobian.cpp reads; overridable so the block can pass an absolute path. */
#ifndef NIST_JAC_PATH
#define NIST_JAC_PATH "../benchmarks/nist/test/golden/nist_golden_jac.csv"
#endif

#define MISRA1A 18          /* n = 2, m = 14 */
#define MISRA1A_N 2
#define MISRA1A_M 14

static int checks   = 0;
static int failures = 0;

#define CHECK(cond, ...)                                                      \
    do {                                                                      \
        checks++;                                                             \
        if (!(cond)) {                                                        \
            failures++;                                                       \
            printf("FAIL: ");                                                 \
            printf(__VA_ARGS__);                                              \
            printf("\n");                                                     \
        }                                                                     \
    } while (0)

/* ------------------------------------------------------------------------- */
/* The one stub.                                                             */
/* ------------------------------------------------------------------------- */
/* Mirrors what the real hpcopt_setup_sampling_space does for _log == 0
 * (src/method_module/sampling_space.c): a space for the CURRENT dimension.
 * The counter is the point: setup_nist_benchmark must call it exactly once
 * per problem. A static object is enough -- nothing here reads inside it. */
static int g_lat_calls = 0;
static struct { int n; } g_space;

void hpcopt_setup_sampling_space(experiment_total *e)
{
    g_lat_calls++;
    g_space.n = e->test.bench.dim;
    e->test.bench.sampling = (struct hpcopt_sampling_space *) &g_space;
}

/* ------------------------------------------------------------------------- */
/* Helpers                                                                   */
/* ------------------------------------------------------------------------- */

/* Mirrors deallocateoutputfunction_ (src/method_module/evaluationinterface.c),
 * which is what the library calls.  Freeing each buffer on its own is the
 * property under test: every one of them has to be its OWN malloc, not a slice
 * of a single block. */
static void release(output_function *r)
{
    if (r == NULL) return;
    free(r->R);
    free(r->J);
    free(r->g);
    free(r->hess);
    free(r);
}

static output_function *eval(experiment_total *e, double *x, int r, int j, int g)
{
    e->execution.compute_costfunction = 1;
    e->execution.compute_residual     = r;
    e->execution.compute_jacobian     = j;
    e->execution.compute_hessian      = 0;
    e->execution.compute_gradient     = g;
    return (output_function *) nistfunction(x, e);
}

static double vtr_of(int id, double fbst)
{
    double denom;

    if (id >= 12 && id <= 14) return fbst + 1e-18;
    denom = fabs(fbst);
    if (denom < 1.0) denom = 1.0;
    return fbst + 1e-9 * denom;
}

/* Reads the golden row (id, kind) into b (dim) and J (m*dim, column-major).
 * Row layout: id, kind, dim, m, b[dim], J[m*dim].  kind 1 = certified point,
 * 2 = NIST start 1 (b0), 3 = NIST start 2 (b1) -- and the test CHECKS that
 * mapping against nist_c_start instead of trusting it. */
static int load_golden_jac(int want_id, int want_kind, int dim, int m,
                           double *b, double *J)
{
    FILE *f = fopen(NIST_JAC_PATH, "r");
    char *line = NULL;
    size_t cap = 0;
    int found = 0;

    if (f == NULL) {
        printf("FAIL: cannot open %s\n", NIST_JAC_PATH);
        return 0;
    }
    while (getline(&line, &cap, f) != -1) {
        char *save = line, *tok;
        int   id, kind, d, mm, k;

        tok = strtok(save, ",");  if (!tok) continue;  id   = atoi(tok);
        tok = strtok(NULL, ",");  if (!tok) continue;  kind = atoi(tok);
        if (id != want_id || kind != want_kind) continue;
        tok = strtok(NULL, ",");  if (!tok) continue;  d    = atoi(tok);
        tok = strtok(NULL, ",");  if (!tok) continue;  mm   = atoi(tok);
        if (d != dim || mm != m) {
            printf("FAIL: golden row id=%d kind=%d says dim=%d m=%d, the port "
                   "says dim=%d m=%d\n", id, kind, d, mm, dim, m);
            break;
        }
        for (k = 0; k < dim; k++) {
            tok = strtok(NULL, ",");  if (!tok) goto done;
            b[k] = strtod(tok, NULL);
        }
        for (k = 0; k < dim * m; k++) {
            tok = strtok(NULL, ",");  if (!tok) goto done;
            J[k] = strtod(tok, NULL);
        }
        found = 1;
        break;
    }
done:
    free(line);
    fclose(f);
    if (!found)
        printf("FAIL: golden row id=%d kind=%d not found in %s\n",
               want_id, want_kind, NIST_JAC_PATH);
    return found;
}

/* ------------------------------------------------------------------------- */

int main(void)
{
    experiment_total exp;
    output_function *res;
    const char *name = NULL;
    double fbst = 0.0;
    double lb[16], ub[16], b0[16], b1[16], xbst[16];
    double gold_b[MISRA1A_N], gold_J[MISRA1A_N * MISRA1A_M];
    double ref_R[MISRA1A_M], ref_f;
    double route_R[MISRA1A_M], route_f, route_cost_only;
    double bad[MISRA1A_N];
    int n = 0, m = 0, i, j, id, before, ls, nlog;

    memset(&exp, 0, sizeof(exp));
    exp.test.bench.type = "nist";
    exp.test._log       = 0;
    exp.execution.idp   = 0;      /* the banner is part of the evidence */
    /* Deliberately loose, so the DERIVED VTR is the one that must win.  An
     * input asking for something tighter keeps it; that is the other branch. */
    exp.test.VTR        = 1e300;

    /* ---- 1. setup ------------------------------------------------------- */
    CHECK(nist_c_info(MISRA1A, &n, &m, &name, &fbst) == 0, "nist_c_info(18) failed");
    CHECK(n == MISRA1A_N && m == MISRA1A_M,
          "the port says id 18 is n=%d m=%d, expected n=2 m=14", n, m);

    setup_nist_benchmark(&exp, MISRA1A, 1);

    CHECK(exp.test.bench.dim == MISRA1A_N,
          "bench.dim = %d after setup, expected %d", exp.test.bench.dim, MISRA1A_N);
    CHECK(exp.test.bench.current_bench == MISRA1A,
          "current_bench = %d, expected %d", exp.test.bench.current_bench, MISRA1A);
    CHECK(exp.test.bench.openmp == 1, "bench.openmp = %d, expected 1", exp.test.bench.openmp);
    CHECK(g_lat_calls == 1, "hpcopt_setup_sampling_space called %d times, expected 1", g_lat_calls);
    CHECK(exp.test.bench.sampling != NULL, "sampling space is NULL after setup");

    CHECK(nist_c_bounds(MISRA1A, lb, ub) == 0, "nist_c_bounds(18) failed");
    for (i = 0; i < MISRA1A_N; i++) {
        CHECK(exp.test.bench.min_dom[i] == lb[i],
              "min_dom[%d] = %.17g, the port says %.17g", i, exp.test.bench.min_dom[i], lb[i]);
        CHECK(exp.test.bench.max_dom[i] == ub[i],
              "max_dom[%d] = %.17g, the port says %.17g", i, exp.test.bench.max_dom[i], ub[i]);
    }

    CHECK(exp.test.bench.number_init_sol == 2,
          "number_init_sol = %d, expected 2 (the two NIST start points)",
          exp.test.bench.number_init_sol);
    CHECK(nist_c_start(MISRA1A, 0, b0) == 0, "nist_c_start(18, 0) failed");
    CHECK(nist_c_start(MISRA1A, 1, b1) == 0, "nist_c_start(18, 1) failed");
    for (i = 0; i < MISRA1A_N; i++) {
        CHECK(exp.test.bench.X0[0][i] == b0[i],
              "X0[0][%d] = %.17g, b0 is %.17g", i, exp.test.bench.X0[0][i], b0[i]);
        CHECK(exp.test.bench.X0[1][i] == b1[i],
              "X0[1][%d] = %.17g, b1 is %.17g", i, exp.test.bench.X0[1][i], b1[i]);
    }
    CHECK(exp.test.bench.F0[0] == DBL_MAX && exp.test.bench.F0[1] == DBL_MAX,
          "F0 = {%.17g, %.17g}, expected DBL_MAX twice (the input module's "
          "\"cost unknown, evaluate it\" marker)",
          exp.test.bench.F0[0], exp.test.bench.F0[1]);

    CHECK(exp.test.VTR == vtr_of(MISRA1A, fbst),
          "VTR = %.17g, expected fbst + 1e-9*max(1,|fbst|) = %.17g",
          exp.test.VTR, vtr_of(MISRA1A, fbst));
    CHECK(exp.test.VTR_default == exp.test.VTR,
          "VTR_default = %.17g but VTR = %.17g", exp.test.VTR_default, exp.test.VTR);
    printf("ok  : setup id=18 %s  dim=%d  box=[%g,%g]x[%g,%g]  VTR=%.10e\n",
           name, exp.test.bench.dim, lb[0], ub[0], lb[1], ub[1], exp.test.VTR);

    /* The reference residuals and cost at b0, straight from the seam. */
    ref_f = nist_c_ssr_residuals(MISRA1A, b0, ref_R);

    /* ---- 2/3. the request-flag matrix at b0 ----------------------------- */

    /* cost only: every compute_* flag at 0, which is what the global phase and
     * every derivative-free local solver send. */
    res = eval(&exp, b0, 0, 0, 0);
    CHECK(res != NULL, "nistfunction returned NULL");
    CHECK(res->value == nist_c_ssr(MISRA1A, b0),
          "cost-only value = %.17g, the port says %.17g", res->value,
          nist_c_ssr(MISRA1A, b0));
    CHECK(res->size_r == 0 && res->R == NULL, "cost-only produced residuals (size_r=%d)", res->size_r);
    CHECK(res->size_j == 0 && res->J == NULL, "cost-only produced a Jacobian (size_j=%d)", res->size_j);
    CHECK(res->size_grad == 0 && res->g == NULL, "cost-only produced a gradient (size_grad=%d)", res->size_grad);
    CHECK(res->size_hess == 0 && res->hess == NULL, "cost-only produced a Hessian");
    printf("ok  : flags(r=0,j=0,g=0) -> value only, %.17g\n", res->value);
    release(res);

    /* compute_residual: nl2sol's request. */
    res = eval(&exp, b0, 1, 0, 0);
    CHECK(res->size_r == MISRA1A_M, "size_r = %d, expected %d", res->size_r, MISRA1A_M);
    CHECK(res->R != NULL, "size_r = %d but R is NULL", res->size_r);
    {
        double s = 0.0;
        for (i = 0; i < MISRA1A_M; i++) {
            CHECK(res->R[i] == ref_R[i], "R[%d] = %.17g, the seam says %.17g",
                  i, res->R[i], ref_R[i]);
            s += res->R[i] * res->R[i];
        }
        /* BIT-EXACT, not "close": the cost this family reports has to be the
         * same number as the sum of the squares of the residuals it reports,
         * or a residual-based solver is minimising a different function from
         * the one the run is scored on. */
        CHECK(res->value == s, "value = %.17g but sum(R^2) = %.17g", res->value, s);
        CHECK(res->value == ref_f, "value = %.17g but the seam says %.17g", res->value, ref_f);
        printf("ok  : flags(r=1,j=0,g=0) -> size_r=%d, value == sum(R^2) bit-exact\n",
               res->size_r);
    }
    CHECK(res->size_j == 0 && res->J == NULL, "residual request produced a Jacobian");
    CHECK(res->size_grad == 0 && res->g == NULL, "residual request produced a gradient");
    release(res);

    /* compute_jacobian, against the complex-step golden. */
    if (!load_golden_jac(MISRA1A, 2, MISRA1A_N, MISRA1A_M, gold_b, gold_J)) {
        checks++;
        failures++;
    } else {
        for (i = 0; i < MISRA1A_N; i++) {
            /* kind=2 really is b0 -- checked, not assumed. */
            CHECK(gold_b[i] == b0[i],
                  "golden kind=2 b[%d] = %.17g but nist_c_start(18,0) says %.17g",
                  i, gold_b[i], b0[i]);
        }
        res = eval(&exp, b0, 0, 1, 0);
        CHECK(res->size_j == MISRA1A_N * MISRA1A_M,
              "size_j = %d, expected %d", res->size_j, MISRA1A_N * MISRA1A_M);
        CHECK(res->J != NULL, "size_j = %d but J is NULL", res->size_j);
        CHECK(res->size_r == 0 && res->R == NULL, "Jacobian request produced residuals");
        CHECK(res->size_grad == 0 && res->g == NULL, "Jacobian request produced a gradient");
        for (j = 0; j < MISRA1A_N; j++) {
            double scale = 0.0;
            for (i = 0; i < MISRA1A_M; i++) {
                double a = fabs(gold_J[(size_t) j * MISRA1A_M + i]);
                if (a > scale) scale = a;
            }
            if (scale < 1e-30) scale = 1.0;
            for (i = 0; i < MISRA1A_M; i++) {
                size_t k = (size_t) j * MISRA1A_M + i;   /* J[i + j*m] */
                CHECK(fabs(res->J[k] - gold_J[k]) <= 1e-12 * scale,
                      "J(%d,%d) = %.17g, golden %.17g (tol %.3e)",
                      i + 1, j + 1, res->J[k], gold_J[k], 1e-12 * scale);
            }
        }
        printf("ok  : flags(r=0,j=1,g=0) -> size_j=%d, J == complex-step golden "
               "to 1e-12 (column-major J[i + j*m])\n", res->size_j);
        release(res);

        /* compute_gradient: 2*J^T*R, the SSQ convention of this family. */
        res = eval(&exp, b0, 0, 0, 1);
        CHECK(res->size_grad == MISRA1A_N, "size_grad = %d, expected %d",
              res->size_grad, MISRA1A_N);
        CHECK(res->g != NULL, "size_grad = %d but g is NULL", res->size_grad);
        CHECK(res->size_r == 0 && res->R == NULL,
              "gradient request leaked the residuals it fetched to build it");
        CHECK(res->size_j == 0 && res->J == NULL,
              "gradient request leaked the Jacobian it fetched to build it");
        for (j = 0; j < MISRA1A_N; j++) {
            double acc = 0.0, want, tol;
            for (i = 0; i < MISRA1A_M; i++)
                acc += gold_J[(size_t) j * MISRA1A_M + i] * ref_R[i];
            want = 2.0 * acc;
            tol  = 1e-12 * (fabs(want) > 1.0 ? fabs(want) : 1.0);
            CHECK(fabs(res->g[j] - want) <= tol,
                  "g[%d] = %.17g, 2*(J^T R)[%d] = %.17g (tol %.3e)",
                  j, res->g[j], j, want, tol);
        }
        printf("ok  : flags(r=0,j=0,g=1) -> size_grad=%d, g == 2*J^T*R to 1e-12\n",
               res->size_grad);
        release(res);
    }

    /* everything at once: fides.gn's request. */
    res = eval(&exp, b0, 1, 1, 1);
    CHECK(res->size_r == MISRA1A_M && res->R != NULL, "r=1,j=1,g=1: size_r = %d", res->size_r);
    CHECK(res->size_j == MISRA1A_N * MISRA1A_M && res->J != NULL, "r=1,j=1,g=1: size_j = %d", res->size_j);
    CHECK(res->size_grad == MISRA1A_N && res->g != NULL, "r=1,j=1,g=1: size_grad = %d", res->size_grad);
    CHECK(res->value == ref_f, "r=1,j=1,g=1: value = %.17g, the seam says %.17g",
          res->value, ref_f);
    for (j = 0; j < MISRA1A_N; j++) {
        double acc = 0.0;
        for (i = 0; i < MISRA1A_M; i++) acc += res->J[(size_t) j * MISRA1A_M + i] * res->R[i];
        CHECK(fabs(res->g[j] - 2.0 * acc) <= 1e-12 * (fabs(2.0 * acc) > 1.0 ? fabs(2.0 * acc) : 1.0),
              "r=1,j=1,g=1: g[%d] = %.17g does not match 2*J^T*R = %.17g built from "
              "the SAME buffers it handed back", j, res->g[j], 2.0 * acc);
    }
    printf("ok  : flags(r=1,j=1,g=1) -> value, R, J and g all present and mutually consistent\n");
    /* Kept for the next block, which compares the two routes to the SAME
     * numbers: this one reaches them through nist_c_ssr_residuals_jacobian. */
    route_f = res->value;
    for (i = 0; i < MISRA1A_M; i++) route_R[i] = res->R[i];
    release(res);

    /* ---- THE TWO ROUTES TO THE COST AND THE RESIDUALS, BIT FOR BIT --------
     *
     * (r=1,j=1,g=1) goes through nist_c_ssr_residuals_jacobian, which sums the
     * residuals it has just written; (r=1,j=0,g=0) goes through
     * nist_c_ssr_residuals, which is the port's own accumulation; (0,0,0) goes
     * through nist_c_ssr, which does not materialise R at all. All three are
     * the cost of this family, so all three have to be the same double -- not
     * "close": a run whose reported cost depends on which local solver is
     * asking is one where switching solver moves the objective, and no
     * convergence plot in the tree would show it. The residuals are compared
     * the same way, because that is what makes the non-evaluable decision the
     * seam takes (taken on the sum of THESE residuals) the same decision every
     * other caller would have taken.
     *
     * This is the regression guard for the change that made the (j|g) route
     * stop calling nist_c_ssr a second time. */
    res = eval(&exp, b0, 1, 0, 0);
    CHECK(res->value == route_f,
          "(r=1) value = %.17g but (r=1,j=1,g=1) value = %.17g -- the two routes "
          "to the cost of the same point disagree", res->value, route_f);
    for (i = 0; i < MISRA1A_M; i++)
        CHECK(res->R[i] == route_R[i],
              "(r=1) R[%d] = %.17g but (r=1,j=1,g=1) R[%d] = %.17g", i,
              res->R[i], i, route_R[i]);
    release(res);

    res = eval(&exp, b0, 0, 0, 0);
    route_cost_only = res->value;
    CHECK(route_cost_only == route_f,
          "(r=0,j=0,g=0) value = %.17g but (r=1,j=1,g=1) value = %.17g -- the "
          "cost a derivative-free solver sees is not the cost fides.gn sees",
          route_cost_only, route_f);
    release(res);
    printf("ok  : the (r,j,g), (r) and cost-only routes agree on value and R "
           "BIT-EXACTLY (%.17g)\n", route_f);

    /* ---- the Gauss-Newton convention this gradient assumes --------------- */
    CHECK(ls_gn_convention("nist") == GN_SSQ,
          "ls_gn_convention(\"nist\") = %d, expected GN_SSQ (%d)",
          ls_gn_convention("nist"), GN_SSQ);
    CHECK(ls_gn_convention("nist_suite") == GN_SSQ,
          "ls_gn_convention(\"nist_suite\") = %d, expected GN_SSQ (%d)",
          ls_gn_convention("nist_suite"), GN_SSQ);
    CHECK(ls_gn_alpha(GN_SSQ) == 2.0, "ls_gn_alpha(GN_SSQ) = %g, expected 2",
          ls_gn_alpha(GN_SSQ));
    printf("ok  : ls_gn_convention(nist) == GN_SSQ, alpha == 2 -- the same 2 as in g = 2*J^T*R\n");

    /* ---- 4. every certified point, through nist_suite_next_function ------ */
    /* This is also the dimension test: 2 (misra1a) through 9 (enso), and every
     * per-dimension array in bench is rebuilt at each step. */
    exp.execution.idp = 1;          /* one banner in this log is enough */
    for (id = 1; id <= 27; id++) {
        double tol;

        before = g_lat_calls;
        nist_suite_next_function(&exp, id);
        CHECK(g_lat_calls == before + 1,
              "id %d: hpcopt_setup_sampling_space called %d times, expected one more (%d)",
              id, g_lat_calls - before, 1);
        CHECK(nist_c_info(id, &n, &m, &name, &fbst) == 0, "nist_c_info(%d) failed", id);
        CHECK(exp.test.bench.dim == n, "id %d: bench.dim = %d, the port says %d",
              id, exp.test.bench.dim, n);
        CHECK(exp.test.bench.sampling != NULL, "id %d: sampling space is NULL", id);
        CHECK(exp.test.VTR == vtr_of(id, fbst),
              "id %d: VTR = %.17g, expected %.17g -- the derived VTR must follow "
              "the CURRENT problem, not the previous one",
              id, exp.test.VTR, vtr_of(id, fbst));
        CHECK(nist_c_bounds(id, lb, ub) == 0, "nist_c_bounds(%d) failed", id);
        for (i = 0; i < n; i++) {
            CHECK(exp.test.bench.min_dom[i] == lb[i], "id %d: min_dom[%d]", id, i);
            CHECK(exp.test.bench.max_dom[i] == ub[i], "id %d: max_dom[%d]", id, i);
        }
        CHECK(nist_c_start(id, 2, xbst) == 0, "nist_c_start(%d, 2) failed", id);

        res = eval(&exp, xbst, 0, 0, 0);
        tol = (id >= 12 && id <= 14) ? 1e-18
                                     : 1e-9 * (fabs(fbst) > 1.0 ? fabs(fbst) : 1.0);
        CHECK(fabs(res->value - fbst) <= tol,
              "id %2d %-10s: value at the certified point = %.10e, certified %.10e, "
              "tol %.3e", id, name, res->value, fbst, tol);
        release(res);
    }
    printf("ok  : all 27 certified points reached through nist_suite_next_function "
           "(dim 2..9, %d setup calls)\n", g_lat_calls);

    /* ---- 5. the non-evaluable point ------------------------------------- */
    nist_suite_next_function(&exp, MISRA1A);
    bad[0] =  1e200;
    bad[1] = -1e200;
    /* Assert the PATH first.  If this point stopped overflowing, the assertions
     * below would pass for the wrong reason. */
    CHECK(nist_c_ssr(MISRA1A, bad) == 1e300,
          "the chosen point does not trip the port's 1e300 sentinel "
          "(ssr = %.17g), so what follows is not the non-evaluable path",
          nist_c_ssr(MISRA1A, bad));
    CHECK(!isnan(nist_c_ssr(MISRA1A, bad)),
          "the port returned NaN, which means the CALL failed -- a different "
          "failure from a non-evaluable point, and they must not be merged");

    res = eval(&exp, bad, 1, 1, 1);
    CHECK(res->value == DBL_MAX, "non-evaluable value = %.17g, expected DBL_MAX", res->value);
    CHECK(res->size_r == 0 && res->R == NULL, "non-evaluable point handed back residuals");
    CHECK(res->size_j == 0 && res->J == NULL, "non-evaluable point handed back a Jacobian");
    CHECK(res->size_grad == 0 && res->g == NULL, "non-evaluable point handed back a gradient");
    CHECK(res->size_hess == 0 && res->hess == NULL, "non-evaluable point handed back a Hessian");
    printf("ok  : non-evaluable point -> value == DBL_MAX, every size 0, every pointer NULL\n");
    release(res);

    /* ---- 6. <log_scale> 1 is accepted ----------------------------------- */
    /* setup_nist_benchmark refused it with ERROR[46] -- exit(46) -- until
     * 2026-10-23, so on such a build this section ends the test here, before
     * the summary line: that is the RED. Now every problem sets up under
     * <log_scale> 1, with <log_search> 0 and 1, exactly as under 0: once per
     * problem through the sampling-space setup (what that space then holds is
     * sampling_space.c's, stubbed here and checked by test_sampling_space.c),
     * with the certified problem's dim, box and start points, the box holding
     * the certified point, and the log scale itself left as the input said. */
    for (ls = 0; ls <= 1; ls++) {
        nlog = 0;
        for (id = 1; id <= 27; id++) {
            exp.test._log = 1;
            exp.test.log_search = ls;
            before = g_lat_calls;
            nist_suite_next_function(&exp, id);
            nlog++;
            CHECK(g_lat_calls == before + 1,
                  "log_scale 1, log_search %d, id %d: hpcopt_setup_sampling_space called %d "
                  "times, expected one more", ls, id, g_lat_calls - before);
            CHECK(exp.test._log == 1 && exp.test.log_search == ls,
                  "log_scale 1, log_search %d, id %d: the setup changed them to %d and %d",
                  ls, id, exp.test._log, exp.test.log_search);
            CHECK(nist_c_info(id, &n, &m, &name, &fbst) == 0, "nist_c_info(%d) failed", id);
            CHECK(exp.test.bench.dim == n, "log_scale 1, id %d: bench.dim = %d, the port says %d",
                  id, exp.test.bench.dim, n);
            CHECK(exp.test.bench.number_init_sol == 2,
                  "log_scale 1, id %d: %d start points, expected NIST's two", id,
                  exp.test.bench.number_init_sol);
            CHECK(nist_c_bounds(id, lb, ub) == 0 && nist_c_start(id, 2, xbst) == 0,
                  "nist_c_bounds/start(%d) failed", id);
            for (i = 0; i < n; i++) {
                CHECK(exp.test.bench.min_dom[i] == lb[i] && exp.test.bench.max_dom[i] == ub[i],
                      "log_scale 1, id %d: the box of b%d is not the certified problem's", id, i + 1);
                CHECK(lb[i] <= xbst[i] && xbst[i] <= ub[i],
                      "id %d: the certified b%d = %.17g is outside [%.17g, %.17g]",
                      id, i + 1, xbst[i], lb[i], ub[i]);
            }
        }
        CHECK(nlog == 27, "log_scale 1, log_search %d: %d problems set up, expected 27", ls, nlog);
    }
    exp.test._log = 0;
    exp.test.log_search = 0;
    printf("ok  : <log_scale> 1 accepted on all 27 problems, with <log_search> 0 and 1 "
           "(the box, the start points and the certified point unchanged)\n");

    printf("test_nist_bench: %d checks, %d failures\n", checks, failures);
    return failures != 0;
}
