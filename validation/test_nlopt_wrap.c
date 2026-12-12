/* validation/test_nlopt_wrap.c -- block 1ng.
 *
 * THE GRADIENT NLopt SOLVERS' WRAPPER (nlopt.LBFGS, nlopt.VAR1). callnlopt_ and
 * fitnessfunction_nlopt (src/method_module/localsolvers.c) are extracted VERBATIM
 * by the suite block into nlopt_wrap.inc, with the statics ls_bound_check and
 * nlopt_box_unscale they call and the path callnlopt_ hands nlopt.SBPLX, BOBYQA and
 * PRAXIS to (the ls_box and nlopt_dfo blocks, with hpcopt_seed_for: block 1nd
 * drives it, and callnlopt_ does not link without it since the merge of the two
 * NLopt branches); what they call in turn -- the evaluation entry's E and box check, the
 * budget guard, the sampling space, the anytime record -- is linked as shipped,
 * and NLopt is the vendored library. The objectives are scripted.
 *
 * 1. <log_search> 1: NLopt steps in the
 *    method's coordinates y, so the objective must be handed E(y), the natural
 *    point, and NLopt must get d f / d y -- the benchmark's gradient, taken with
 *    respect to x, times dx/dy: exp(y) for a LOG variable, 1 for a LINEAR one. Held
 *    to a central difference of y -> f(E(y)) computed here from the objective
 *    itself, on a box with each kind of variable: LOG (lb > 0), LOG with a shift
 *    (lb < 0) and LINEAR. Until 2026-10-21 the wrapper handed the objective y and
 *    the gradient as it came, which is why the log variant refused nlopt.LBFGS and
 *    nlopt.VAR1 (ERROR[67]).
 * 2. The natural variant: the objective is handed NLopt's own x and NLopt the
 *    benchmark's gradient, bit for bit (no copy, no scaling).
 * 3. LBFGS and VAR1 in the log variant, on the method's box -- the sampling box,
 *    which is what problem1%XL/XU are with <log_search> 1 -- reach the natural
 *    optimum, every point the objective is handed lies in [lb, ub], and the count
 *    the search reports is the number of evaluations the objective saw.
 * 4. No absolute stopping tolerance on f: NIST's lanczos1 model (three
 *    exponentials, six parameters) on exact data, so that its sum of squares goes
 *    to 0, from NIST's start1 on NIST's box. With |delta f| < 1e-12 as a stop,
 *    LBFGS and VAR1 ended near f = 1e-7, still descending (FTOL_REACHED; the
 *    same stop on NIST lanczos1-3 from both official start points); without it
 *    they go on to their own gradient test and f < 1e-12.
 * 5. The guard before every evaluation: NLopt reads its evaluation count and
 *    its clock only between iterations, and a luksan line search makes up to ten
 *    evaluations without looking. With every trial point not evaluable (no
 *    gradient there, as where AMIGO's sensitivities fail) LBFGS and VAR1 made 21
 *    and more evaluations on a cap of 6, and with 0.4 s per evaluation they ran
 *    past a <maxtime> of 4 s. Now: at most the cap, the run's time kept, the
 *    refused callbacks not counted, and the start point handed back.
 * 6. The relative x test in the box's units: two small, sensitive parameters
 *    (scale 1e-3) next to a large one the cost does not depend on (3e7), the
 *    shape of AMIGO B2 (parameters from 1e-6 to 5.6e7). NLopt's xtol_rel weighs
 *    every |dx_i| alike against |x|_1, which the large one makes 3e7, so LBFGS and
 *    VAR1 stopped (XTOL_REACHED) long before the small ones converged; weighted by
 *    1 / (ub - lb) they converge.
 * 7. The search in the box's units: NIST's misra1a, b1 (1 - exp(-b2 x)) with b1 ~ 239
 *    and b2 ~ 5.5e-4, on NIST's data and box, from NIST's two start points. In x
 *    itself the two ranges differ by 4e5 and the gradient by as much the other way:
 *    LBFGS and VAR1 stopped at a sum of squares of 19.5 from start 1 (FTOL_REACHED,
 *    26 evaluations) and 0.137 / 0.278 from start 2 (certified 0.12455), the
 *    curvature model never recovering from steps scaled for b2. Iterating
 *    z = x / (ub - lb) they reach the certified value (the VTR of the NIST family,
 *    1e-9) from both.
 * 8. Points that are not points. An iterate with a NaN in it is not handed to the
 *    objective (the box clamps let a NaN through; the box check stops it, but only
 *    with HPCOPT_CHECK_BOX=1, which is off by default); a gradient
 *    with a component that is not
 *    finite, and any gradient at a point whose cost is not finite, make the point
 *    not evaluable, with a zero gradient -- luksan's line search interpolates with
 *    the directional derivative at the points it rejects, so whatever is written
 *    there becomes its next step. Directly on the callback; and a search where the
 *    gradient is NaN wherever the cost is high (a characterisation) ends at a finite
 *    point of the box with no non-finite point handed to the objective.
 *
 *   test_nlopt_wrap     (built by the block: -I<dir with nlopt_wrap.inc>)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <time.h>
#include <limits.h>
#include <unistd.h>
#include <nlopt.h>
#include <structure_paralleltestbed.h>
#include <evaluationinterface.h>
#include <ls_budget.h>
#include <localsolvers.h>
#include <common_solver_operations.h>
#include "sampling_space.h"
#include "anytime.h"
#include "boundary_transformation.h"

/* ls_budget.c asks how many ranks evaluate; output.c owns the banner. */
int evaluating_processes(experiment_total *exp) { (void) exp; return 1; }
void printtranslationmassage(void) { }

/* What localsolvers.c defines around the functions it hands NLopt. */
#define LS_T_SAFETY 3.0

/* The evaluation mode callnlopt_ asks for: cost, or cost and gradient. */
static int g_cost = 0, g_grad = 0;
void setcomputeopt_(void *exp_, int cost, int res, int jac, int hess, int gr)
{
    (void) exp_; (void) res; (void) jac; (void) hess;
    g_cost = cost;
    g_grad = gr;
}

#include "nlopt_wrap.inc"

#define N 3

static int checks = 0, failures = 0;
#define CHECK(cond, ...)                                                      \
    do {                                                                      \
        checks++;                                                             \
        if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } \
    } while (0)

/* The box: a LOG variable (lb > 0), a LOG variable with a shift (lb < 0, shift
   1 - lb = 3) and a LINEAR one. The optimum c is inside it. */
static double g_lb[N] = { 1e-3, -2.0, 0.5 }, g_ub[N] = { 1e3, 3.0, 4.0 };
static int    g_want[N] = { 1, 1, 0 };
static const double C_OPT[N] = { 0.05, 1.0, 2.0 }, S_OPT[N] = { 0.05, 1.0, 1.0 };

/* f(x) = sum ((x_i - c_i) / s_i)^2, with its gradient when it is asked for. */
static long   g_calls = 0;
static double g_last_x[N], g_min_x[N], g_max_x[N];

static double f_nat(const double *x)
{
    double f = 0.0;
    int i;
    for (i = 0; i < N; i++) f += ((x[i] - C_OPT[i]) / S_OPT[i]) * ((x[i] - C_OPT[i]) / S_OPT[i]);
    return f;
}

static void *objective(double *x, void *data)
{
    output_function *r = (output_function *) calloc(1, sizeof *r);
    int i;
    (void) data;
    g_calls++;
    for (i = 0; i < N; i++) {
        g_last_x[i] = x[i];
        if (x[i] < g_min_x[i]) g_min_x[i] = x[i];
        if (x[i] > g_max_x[i]) g_max_x[i] = x[i];
    }
    r->value = f_nat(x);
    if (g_grad) {
        r->g = (double *) malloc(N * sizeof(double));
        for (i = 0; i < N; i++) r->g[i] = 2.0 * (x[i] - C_OPT[i]) / (S_OPT[i] * S_OPT[i]);
        r->size_grad = N;
    }
    return r;
}

static experiment_total g_exp;
static experiment_method_ScatterSearch g_method;

static void reset_objective(void)
{
    int i;
    g_calls = 0;
    for (i = 0; i < N; i++) { g_min_x[i] = DBL_MAX; g_max_x[i] = -DBL_MAX; }
}

static hpcopt_sampling_space *make_space(int search_log)
{
    hpcopt_sampling_space *s = hpcopt_sampling_build(N, g_lb, g_ub, g_want);
    if (s == NULL) { printf("FAIL: the sampling space could not be built\n"); exit(1); }
    s->search_log = search_log;
    hpcopt_sampling_free(g_exp.test.bench.sampling);
    g_exp.test.bench.sampling = s;
    return s;
}

/* 1. the chain rule, and E: y -> the objective gets E(y), NLopt gets d f(E(y)) / d y */
static void case_log_gradient(void)
{
    hpcopt_sampling_space *s = make_space(1);
    nlopt_interface_data d;
    double y[N], xn[N], grad[N], fd[N], f;
    int j, fail0 = failures;

    memset(&d, 0, sizeof d);
    d.func = objective;
    d.exp = &g_exp;
    CHECK(s->kind[0] == HPCOPT_SAMPLE_LOG && s->kind[1] == HPCOPT_SAMPLE_LOG && s->shift[1] == 3.0 &&
          s->kind[2] == HPCOPT_SAMPLE_LINEAR, "the test box has a LOG, a shifted LOG and a LINEAR variable");
    y[0] = log(0.2); y[1] = log(0.5 + 3.0); y[2] = 3.0;
    hpcopt_sampling_method_to_natural(s, y, xn);

    setcomputeopt_(&g_exp, 1, 0, 0, 0, 1);         /* what callnlopt_ arms for LBFGS and VAR1 */
    reset_objective();
    f = fitnessfunction_nlopt(N, y, grad, &d);
    CHECK(g_calls == 1, "log variant: one objective call per evaluation (%ld)", g_calls);
    CHECK(memcmp(g_last_x, xn, sizeof xn) == 0, "log variant: the objective is handed E(y) = (%.6g, %.6g, %.6g), "
          "got (%.6g, %.6g, %.6g)", xn[0], xn[1], xn[2], g_last_x[0], g_last_x[1], g_last_x[2]);
    CHECK(f == f_nat(xn), "log variant: the value is f(E(y)) (%.17g against %.17g)", f, f_nat(xn));
    /* the reference: a central difference in y of f(E(y)), the objective's own function */
    for (j = 0; j < N; j++) {
        double yp[N], ym[N], xp[N], xm[N], h = 1e-6 * (fabs(y[j]) > 1.0 ? fabs(y[j]) : 1.0);
        memcpy(yp, y, sizeof yp); memcpy(ym, y, sizeof ym);
        yp[j] += h; ym[j] -= h;
        hpcopt_sampling_method_to_natural(s, yp, xp);
        hpcopt_sampling_method_to_natural(s, ym, xm);
        fd[j] = (f_nat(xp) - f_nat(xm)) / (2.0 * h);
    }
    for (j = 0; j < N; j++)
        CHECK(fabs(grad[j] - fd[j]) <= 1e-6 * (fabs(fd[j]) > 1.0 ? fabs(fd[j]) : 1.0),
              "log variant: d f / d y[%d] = %.10g, a central difference of f(E(y)) in y says %.10g", j, grad[j],
              fd[j]);
    if (failures == fail0)
        printf("ok  : log variant: the objective gets E(y), NLopt gets d f(E(y))/dy (LOG, shifted LOG, LINEAR; "
           "a central difference in y agrees to 1e-6)\n");
}

/* 2. the natural variant: nothing is mapped, copied or scaled */
static void case_natural_identity(void)
{
    nlopt_interface_data d;
    double x[N] = { 0.2, 0.5, 3.0 }, grad[N], f;
    output_function *ref;
    int fail0 = failures;

    make_space(0);
    memset(&d, 0, sizeof d);
    d.func = objective;
    d.exp = &g_exp;
    setcomputeopt_(&g_exp, 1, 0, 0, 0, 1);
    reset_objective();
    f = fitnessfunction_nlopt(N, x, grad, &d);
    CHECK(g_calls == 1 && memcmp(g_last_x, x, sizeof x) == 0, "natural variant: the objective is handed NLopt's x");
    ref = (output_function *) objective(x, NULL);
    CHECK(f == ref->value, "natural variant: the value is passed through");
    CHECK(memcmp(grad, ref->g, sizeof grad) == 0, "natural variant: the gradient is passed through bit for bit");
    deallocateoutputfunction_(ref, NULL);
    printf("ok  : natural variant: x and the gradient pass through bit for bit\n");
}

/* 3. LBFGS and VAR1 in the log variant, on the method's box, from a natural start */
static void case_log_search(int algo, const char *name)
{
    hpcopt_sampling_space *s = make_space(1);
    double x0[N] = { 10.0, -1.5, 3.5 }, y[N], xs[N], F0 = 0.0;
    long neval = 0, iter = 0;
    int maxevals = 2000, i, inside = 1, fail0 = failures;

    hpcopt_sampling_natural_to_method(s, x0, y);
    reset_objective();
    g_exp.execution.inner_ls_evals = 0;
    /* problem1%XU / problem1%XL: the method's box, [a, b] with <log_search> 1 */
    callnlopt_(&g_exp, objective, y, &F0, &neval, &maxevals, &iter, s->b, s->a, &algo);
    hpcopt_sampling_method_to_natural(s, y, xs);
    for (i = 0; i < N; i++)
        CHECK(fabs(xs[i] - C_OPT[i]) <= 1e-5 * S_OPT[i], "%s, log variant: x[%d] = %.10g at the end, the optimum "
              "is %.10g", name, i, xs[i], C_OPT[i]);
    CHECK(F0 <= 1e-10, "%s, log variant: the search reports f = %.6g at the end", name, F0);
    for (i = 0; i < N; i++)
        if (!(g_min_x[i] >= g_lb[i] && g_max_x[i] <= g_ub[i])) inside = 0;
    CHECK(inside, "%s, log variant: every point the objective was handed lies in [lb, ub] (x[0] in [%.3g, %.3g], "
          "x[1] in [%.3g, %.3g], x[2] in [%.3g, %.3g])", name, g_min_x[0], g_max_x[0], g_min_x[1], g_max_x[1],
          g_min_x[2], g_max_x[2]);
    CHECK(neval == g_calls && g_exp.execution.inner_ls_evals == g_calls, "%s: the search counts %ld evaluations "
          "(inner %ld), the objective saw %ld", name, neval, (long) g_exp.execution.inner_ls_evals, g_calls);
    if (failures == fail0)
        printf("ok  : %s, log variant: reaches the natural optimum on the method's box in %ld evaluations, every "
           "point in [lb, ub]\n", name, g_calls);
}

/* 4. NIST lanczos1's model, b1 e^{-b2 t} + b3 e^{-b4 t} + b5 e^{-b6 t} at t = 0, 0.05, ..., 1.15, on data made
   exactly from its certified parameters: the sum of squares goes to 0. NIST's box and start1. */
#define LZ_N 6
#define LZ_M 24
static const double LZ_B[LZ_N] = { 0.0951, 1.0, 0.8607, 3.0, 1.5576, 5.0 };
static double g_lz_lb[LZ_N] = { 0.009510000002700001, 0.10000000001, 0.086070000013, 0.30000000002, 0.15575999998,
                                0.50000000001 };
static double g_lz_ub[LZ_N] = { 1.209414900002673, 10.000000001, 8.607000001300001, 30.000000002, 15.575999998,
                                50.000000001000004 };
static double g_lz_y[LZ_M];

static double lz_model(const double *b, double t)
{
    return b[0] * exp(-b[1] * t) + b[2] * exp(-b[3] * t) + b[4] * exp(-b[5] * t);
}

static void *objective_lz(double *b, void *data)
{
    output_function *r = (output_function *) calloc(1, sizeof *r);
    double f = 0.0, *g = NULL;
    int i;
    (void) data;
    g_calls++;
    if (g_grad) g = (double *) calloc(LZ_N, sizeof(double));
    for (i = 0; i < LZ_M; i++) {
        double t = 0.05 * i, e1 = exp(-b[1] * t), e2 = exp(-b[3] * t), e3 = exp(-b[5] * t);
        double res = lz_model(b, t) - g_lz_y[i];
        f += res * res;
        if (g) {
            g[0] += 2.0 * res * e1;  g[1] += -2.0 * res * b[0] * t * e1;
            g[2] += 2.0 * res * e2;  g[3] += -2.0 * res * b[2] * t * e2;
            g[4] += 2.0 * res * e3;  g[5] += -2.0 * res * b[4] * t * e3;
        }
    }
    r->value = f;
    if (g) { r->g = g; r->size_grad = LZ_N; }
    return r;
}

static void case_small_ssr(int algo, const char *name)
{
    static const int want[LZ_N] = { 0, 0, 0, 0, 0, 0 };
    double b[LZ_N] = { 1.2, 0.3, 5.6, 5.5, 6.5, 7.6 }, F0 = 0.0, ssr;
    output_function *r;
    long neval = 0, iter = 0;
    int maxevals = 5000, i, fail0 = failures;
    hpcopt_sampling_space *s = hpcopt_sampling_build(LZ_N, g_lz_lb, g_lz_ub, want);

    for (i = 0; i < LZ_M; i++) g_lz_y[i] = lz_model(LZ_B, 0.05 * i);
    hpcopt_sampling_free(g_exp.test.bench.sampling);
    g_exp.test.bench.sampling = s;
    g_exp.test.bench.dim = LZ_N;
    g_exp.test.bench.min_dom = g_lz_lb;
    g_exp.test.bench.max_dom = g_lz_ub;
    reset_objective();
    callnlopt_(&g_exp, objective_lz, b, &F0, &neval, &maxevals, &iter, g_lz_ub, g_lz_lb, &algo);
    g_grad = 0;
    r = (output_function *) objective_lz(b, NULL);
    ssr = r->value;
    deallocateoutputfunction_(r, NULL);
    CHECK(ssr <= 1e-12, "%s, lanczos1 on exact data from start1: the search ends at a sum of squares of %.3e "
          "(%ld evaluations); 1e-12 or less was asked", name, ssr, g_calls);
    if (failures == fail0)
        printf("ok  : %s, lanczos1 on exact data from start1: sum of squares %.3e in %ld evaluations -- no "
               "absolute f tolerance stops it at 1e-7\n", name, ssr, g_calls);
    g_exp.test.bench.dim = N;
    g_exp.test.bench.min_dom = g_lb;
    g_exp.test.bench.max_dom = g_ub;
}

/* 5. the guard before every evaluation: an objective with no gradient anywhere but at the start point, so that
   every line-search trial is rejected and the search can only end on a budget -- the evaluation cap, or the time */
static double g_x0[N];
static double g_sleep = 0.0;          /* seconds per evaluation */

static void *objective_strict(double *x, void *data)
{
    output_function *r;
    if (g_sleep > 0.0) {
        struct timespec ts;
        ts.tv_sec = (time_t) g_sleep;
        ts.tv_nsec = (long) ((g_sleep - (double) ts.tv_sec) * 1e9);
        nanosleep(&ts, NULL);
    }
    r = (output_function *) objective(x, data);
    if (memcmp(x, g_x0, sizeof g_x0) != 0 && r->g != NULL) {   /* not evaluable: no gradient here */
        free(r->g);
        r->g = NULL;
        r->size_grad = 0;
    }
    return r;
}

static double wall_now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double) ts.tv_sec + 1e-9 * (double) ts.tv_nsec;
}

static void case_budgets(int algo, const char *name)
{
    double x[N] = { 10.0, -1.5, 3.5 }, F0 = 0.0, t0, wall;
    long neval = 0, iter = 0;
    int maxevals = 6, fail0 = failures;

    make_space(0);
    memcpy(g_x0, x, sizeof g_x0);
    /* the evaluation cap */
    reset_objective();
    callnlopt_(&g_exp, objective_strict, x, &F0, &neval, &maxevals, &iter, g_ub, g_lb, &algo);
    CHECK(g_calls <= maxevals, "%s, every trial rejected: %ld evaluations on a cap of %d", name, g_calls, maxevals);
    CHECK(neval == g_calls, "%s: the search counts %ld evaluations, the objective made %ld (refused callbacks are "
          "not evaluations)", name, neval, g_calls);
    CHECK(memcmp(x, g_x0, sizeof g_x0) == 0, "%s: the start point is handed back", name);
    /* the time: 0.4 s per evaluation, <maxtime> 4 s from now */
    memcpy(x, g_x0, sizeof x);
    maxevals = 1000;
    neval = 0;
    g_sleep = 0.4;
    g_exp.test.maxtime = 4.0;
    ls_budget_mark_start(&g_exp);
    budget_global_reset();
    reset_objective();
    t0 = wall_now();
    callnlopt_(&g_exp, objective_strict, x, &F0, &neval, &maxevals, &iter, g_ub, g_lb, &algo);
    wall = wall_now() - t0;
    g_sleep = 0.0;
    g_exp.test.maxtime = 0.0;
    CHECK(wall <= 4.0, "%s, every trial rejected, 0.4 s per evaluation: the search took %.2f s of a 4-s <maxtime> "
          "(%ld evaluations)", name, wall, g_calls);
    CHECK(neval == g_calls, "%s: the timed search counts %ld evaluations, the objective made %ld", name, neval,
          g_calls);
    if (failures == fail0)
        printf("ok  : %s, every line-search trial rejected: at most the cap of 6 evaluations, and a 4-s <maxtime> "
               "kept (%.2f s, %ld evaluations of 0.4 s), refused callbacks not counted\n", name, wall, g_calls);
}

/* 6. scale: f = ((x1 - c1) / 1e-3)^2 + ((x2 - c2) / 1e-3)^2, x3 in [1e5, 1e9] not in it at all */
static double g_sc_lb[N] = { 1e-6, 1e-6, 1e5 }, g_sc_ub[N] = { 1e-2, 1e-2, 1e9 };
static const double SC_C[2] = { 2e-3, 5e-4 };

static void *objective_sc(double *x, void *data)
{
    output_function *r = (output_function *) calloc(1, sizeof *r);
    double d1 = (x[0] - SC_C[0]) / 1e-3, d2 = (x[1] - SC_C[1]) / 1e-3;
    (void) data;
    g_calls++;
    r->value = d1 * d1 + d2 * d2;
    if (g_grad) {
        r->g = (double *) calloc(N, sizeof(double));
        r->g[0] = 2.0 * d1 / 1e-3;
        r->g[1] = 2.0 * d2 / 1e-3;
        r->size_grad = N;
    }
    return r;
}

static void case_scaled_x(int algo, const char *name)
{
    static const int want[N] = { 0, 0, 0 };
    double x[N] = { 8e-3, 4e-3, 3e7 }, F0 = 0.0;
    long neval = 0, iter = 0;
    int maxevals = 2000, i, fail0 = failures;
    hpcopt_sampling_space *sp = hpcopt_sampling_build(N, g_sc_lb, g_sc_ub, want);

    hpcopt_sampling_free(g_exp.test.bench.sampling);
    g_exp.test.bench.sampling = sp;
    g_exp.test.bench.min_dom = g_sc_lb;
    g_exp.test.bench.max_dom = g_sc_ub;
    reset_objective();
    callnlopt_(&g_exp, objective_sc, x, &F0, &neval, &maxevals, &iter, g_sc_ub, g_sc_lb, &algo);
    for (i = 0; i < 2; i++)
        CHECK(fabs(x[i] - SC_C[i]) <= 1e-8, "%s, small parameters next to a large insensitive one: x[%d] = %.10g at "
              "the end, the optimum is %.10g (%ld evaluations)", name, i, x[i], SC_C[i], g_calls);
    if (failures == fail0)
        printf("ok  : %s: small parameters next to a large one converge (%ld evaluations): the x test is in the "
               "units of each range\n", name, g_calls);
    g_exp.test.bench.min_dom = g_lb;
    g_exp.test.bench.max_dom = g_ub;
}

/* 7. NIST misra1a (benchmarks/nist/src/nist_data.hpp, problem 18: data, box, start points, certified sum of
   squares, copied as stored there), sum of squares and its gradient */
#define MS_M 14
static const double MS_X[MS_M] = { 77.599999999999994, 114.90000000000001, 141.09999999999999, 190.80000000000001,
                                   239.90000000000001, 289, 332.80000000000001, 378.39999999999998,
                                   434.80000000000001, 477.30000000000001, 536.79999999999995, 593.10000000000002,
                                   689.10000000000002, 760 };
static const double MS_Y[MS_M] = { 10.07, 14.73, 17.940000000000001, 23.93, 29.609999999999999, 35.18,
                                   40.020000000000003, 44.82, 50.759999999999998, 55.049999999999997,
                                   61.009999999999998, 66.400000000000006, 75.469999999999999, 81.780000000000001 };
static double g_ms_lb[2] = { 23.894212918000001, 4.5534513250810004e-05 };
static double g_ms_ub[2] = { 2389.4212917999998, 0.0055015643180999999 };
static const double MS_START[2][2] = { { 500, 0.0001 }, { 250, 0.00050000000000000001 } };
static const double MS_SSR = 0.12455138893999999;

static void *objective_ms(double *b, void *data)
{
    output_function *r = (output_function *) calloc(1, sizeof *r);
    double f = 0.0, g0 = 0.0, g1 = 0.0;
    int i;
    (void) data;
    g_calls++;
    for (i = 0; i < MS_M; i++) {
        double e = exp(-b[1] * MS_X[i]), res = b[0] * (1.0 - e) - MS_Y[i];
        f += res * res;
        g0 += 2.0 * res * (1.0 - e);
        g1 += 2.0 * res * b[0] * MS_X[i] * e;
    }
    r->value = f;
    if (g_grad) {
        r->g = (double *) malloc(2 * sizeof(double));
        r->g[0] = g0;
        r->g[1] = g1;
        r->size_grad = 2;
    }
    return r;
}

static void case_box_units(int algo, const char *name)
{
    static const int want[2] = { 0, 0 };
    hpcopt_sampling_space *sp = hpcopt_sampling_build(2, g_ms_lb, g_ms_ub, want);
    int k, fail0 = failures;

    hpcopt_sampling_free(g_exp.test.bench.sampling);
    g_exp.test.bench.sampling = sp;
    g_exp.test.bench.dim = 2;
    g_exp.test.bench.min_dom = g_ms_lb;
    g_exp.test.bench.max_dom = g_ms_ub;
    for (k = 0; k < 2; k++) {
        double b[2], F0 = 0.0, ssr;
        long neval = 0, iter = 0;
        int maxevals = 20000;
        output_function *r;

        memcpy(b, MS_START[k], sizeof b);
        reset_objective();
        callnlopt_(&g_exp, objective_ms, b, &F0, &neval, &maxevals, &iter, g_ms_ub, g_ms_lb, &algo);
        g_grad = 0;
        r = (output_function *) objective_ms(b, NULL);
        ssr = r->value;
        deallocateoutputfunction_(r, NULL);
        /* the VTR of the NIST family: cert + 1e-9 max(1, cert) */
        CHECK(ssr <= MS_SSR + 1e-9, "%s, misra1a from NIST start %d: the search ends at a sum of squares of %.10g "
              "(%ld evaluations); the certified one is %.10g", name, k + 1, ssr, g_calls, MS_SSR);
    }
    if (failures == fail0)
        printf("ok  : %s, misra1a from both NIST start points: the certified sum of squares -- the search is in "
               "the box's units\n", name);
    g_exp.test.bench.dim = N;
    g_exp.test.bench.min_dom = g_lb;
    g_exp.test.bench.max_dom = g_ub;
}

/* 8. points that are not points */
static int  g_bad = 0;            /* 1: a NaN gradient component; 2: an infinite cost with a finite gradient */
static long g_nonfinite_x = 0;    /* objective calls handed a coordinate that is not finite */

static void *objective_bad(double *x, void *data)
{
    output_function *r = (output_function *) objective(x, data);
    int i;
    for (i = 0; i < N; i++)
        if (!isfinite(x[i])) { g_nonfinite_x++; break; }
    if (r->g != NULL && g_bad == 1) r->g[1] = NAN;
    if (g_bad == 2) r->value = INFINITY;
    return r;
}

/* 100 sum (x_i - 2)^2 on [0, 10]^3, its gradient NaN wherever the cost exceeds 1000 -- the start's is 300 -- with
   the cost itself finite there: a sensitivity that fails where the model is far off and the simulation does not.
   A characterisation: luksan's first reduction of a step interpolates on costs alone, and on this objective it never
   took a NaN step, before the change either; the search must end, at a finite point of the box. */
static double g_nan_lb[N] = { 0.0, 0.0, 0.0 }, g_nan_ub[N] = { 10.0, 10.0, 10.0 };

static void *objective_nanregion(double *x, void *data)
{
    output_function *r = (output_function *) calloc(1, sizeof *r);
    int i;
    (void) data;
    g_calls++;
    for (i = 0; i < N; i++)
        if (!isfinite(x[i])) { g_nonfinite_x++; break; }
    r->value = 0.0;
    for (i = 0; i < N; i++) r->value += 100.0 * (x[i] - 2.0) * (x[i] - 2.0);
    if (g_grad) {
        r->g = (double *) malloc(N * sizeof(double));
        for (i = 0; i < N; i++) r->g[i] = (r->value > 1000.0) ? NAN : 200.0 * (x[i] - 2.0);
        r->size_grad = N;
    }
    return r;
}

static void case_not_points(void)
{
    nlopt_interface_data d;
    double x[N] = { 0.2, 0.5, 3.0 }, xnan[N] = { NAN, 0.5, 3.0 }, grad[N], f;
    int j, zero, fail0 = failures;

    make_space(0);
    setcomputeopt_(&g_exp, 1, 0, 0, 0, 1);
    /* a NaN iterate */
    memset(&d, 0, sizeof d);
    d.func = objective_bad;
    d.exp = &g_exp;
    d.guard = 1;
    d.cap = 100;
    g_bad = 0;
    g_nonfinite_x = 0;
    reset_objective();
    for (j = 0; j < N; j++) grad[j] = 1.0;
    f = fitnessfunction_nlopt(N, xnan, grad, &d);
    for (zero = 1, j = 0; j < N; j++) if (grad[j] != 0.0) zero = 0;
    CHECK(g_calls == 0 && g_nonfinite_x == 0, "a NaN iterate: the objective was called %ld time(s), %ld with a "
          "coordinate that is not finite; none was asked", g_calls, g_nonfinite_x);
    CHECK(f == DBL_MAX && zero && d.refused == 1, "a NaN iterate: value %.6g, gradient %s, refused %ld -- DBL_MAX, "
          "zero and 1 were asked", f, zero ? "zero" : "not zero", d.refused);
    /* a NaN in the gradient */
    memset(&d, 0, sizeof d);
    d.func = objective_bad;
    d.exp = &g_exp;
    d.guard = 1;
    d.cap = 100;
    g_bad = 1;
    f = fitnessfunction_nlopt(N, x, grad, &d);
    for (zero = 1, j = 0; j < N; j++) if (grad[j] != 0.0) zero = 0;
    CHECK(f == DBL_MAX && zero && d.nonfinite == 1, "a NaN gradient component: value %.6g, gradient %s, nonfinite "
          "%ld -- DBL_MAX, zero and 1 were asked", f, zero ? "zero" : "not zero", d.nonfinite);
    /* an infinite cost with a finite gradient */
    memset(&d, 0, sizeof d);
    d.func = objective_bad;
    d.exp = &g_exp;
    d.guard = 1;
    d.cap = 100;
    g_bad = 2;
    f = fitnessfunction_nlopt(N, x, grad, &d);
    for (zero = 1, j = 0; j < N; j++) if (grad[j] != 0.0) zero = 0;
    CHECK(f == DBL_MAX && zero && d.nonfinite == 1, "an infinite cost: value %.6g, gradient %s, nonfinite %ld -- "
          "DBL_MAX, zero and 1 were asked", f, zero ? "zero" : "not zero", d.nonfinite);
    g_bad = 0;
    setcomputeopt_(&g_exp, 1, 0, 0, 0, 0);
    if (failures == fail0)
        printf("ok  : the callback: a NaN iterate is not evaluated (refused), and a NaN gradient or an infinite cost "
               "make the point not evaluable with a zero gradient\n");
}

static void case_nan_region(int algo, const char *name)
{
    static const int want[N] = { 0, 0, 0 };
    double x[N] = { 1.0, 1.0, 1.0 }, F0 = 0.0;
    long neval = 0, iter = 0;
    int maxevals = 500, i, inside = 1, fail0 = failures;
    hpcopt_sampling_space *sp = hpcopt_sampling_build(N, g_nan_lb, g_nan_ub, want);

    hpcopt_sampling_free(g_exp.test.bench.sampling);
    g_exp.test.bench.sampling = sp;
    g_exp.test.bench.min_dom = g_nan_lb;
    g_exp.test.bench.max_dom = g_nan_ub;
    g_nonfinite_x = 0;
    reset_objective();
    callnlopt_(&g_exp, objective_nanregion, x, &F0, &neval, &maxevals, &iter, g_nan_ub, g_nan_lb, &algo);
    for (i = 0; i < N; i++)
        if (!(isfinite(x[i]) && x[i] >= g_nan_lb[i] && x[i] <= g_nan_ub[i])) inside = 0;
    CHECK(g_nonfinite_x == 0, "%s, gradient NaN where the cost exceeds 1000: %ld of the %ld objective calls were "
          "handed a coordinate that is not finite", name, g_nonfinite_x, g_calls);
    CHECK(inside && isfinite(F0) && F0 <= 300.0, "%s, gradient NaN where the cost exceeds 1000: the search ends at "
          "(%.6g, %.6g, %.6g), f = %.6g; a finite point of the box no worse than the start (300) was asked", name,
          x[0], x[1], x[2], F0);
    if (failures == fail0)
        printf("ok  : %s, gradient NaN where the cost exceeds 1000: no point that is not finite reaches the "
               "objective (%ld calls), the search ends at f = %.6g in the box\n", name, g_calls, F0);
    g_exp.test.bench.min_dom = g_lb;
    g_exp.test.bench.max_dom = g_ub;
}

int main(void)
{
    static local_options lopt;
    alarm(300);                          /* a search that never ends is a failure, not a hung suite */
    memset(&g_exp, 0, sizeof g_exp);
    memset(&g_method, 0, sizeof g_method);
    g_method.eSSversion = "ScatterSearch";
    g_method.loptions = &lopt;
    g_exp.methodScatterSearch = &g_method;
    g_exp.test.bench.dim = N;
    g_exp.test.bench.min_dom = g_lb;
    g_exp.test.bench.max_dom = g_ub;
    g_exp.test.maxtime = 0.0;            /* no time budget: the guards stay out of it */
    ls_budget_mark_start(&g_exp);
    budget_global_reset();

    case_log_gradient();
    case_natural_identity();
    case_log_search(3, "nlopt.LBFGS");
    case_log_search(4, "nlopt.VAR1");
    case_small_ssr(3, "nlopt.LBFGS");
    case_small_ssr(4, "nlopt.VAR1");
    case_budgets(3, "nlopt.LBFGS");
    case_budgets(4, "nlopt.VAR1");
    case_scaled_x(3, "nlopt.LBFGS");
    case_scaled_x(4, "nlopt.VAR1");
    case_box_units(3, "nlopt.LBFGS");
    case_box_units(4, "nlopt.VAR1");
    case_not_points();
    case_nan_region(3, "nlopt.LBFGS");
    case_nan_region(4, "nlopt.VAR1");

    printf("%s: %d checks, %d failed\n", failures ? "FAILED" : "PASSED", checks, failures);
    return failures ? 1 : 0;
}
