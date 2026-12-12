/* validation/test_misqp_log_main.c -- block 1na. The experiment and the objective
   test_misqp_log.f90 differentiates through, and the reference it is held to: a
   central difference in y of f(E(y)). The experiment goes in as the address of
   exp1 and the objective as the address of fitnessfunction, which is how the
   solver interface calls every method; evaluationinterface.c, ls_budget.c,
   sampling_space.c and anytime.c are linked as shipped. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <structure_paralleltestbed.h>
#include <ls_budget.h>
#include "sampling_space.h"

void printtranslationmassage(void) { }
int evaluating_processes(experiment_total *exp) { (void) exp; return 1; }
/* what common_functions.f90 references; this test draws nothing */
double getrngrandomserial_(void *e) { (void) e; return 0.5; }
double rcauchy_(void)               { return 0.0; }
double rgauss_(void)                { return 0.0; }
int    returnseedcounter_(void)     { return 0; }
int    returnseed_(void)            { return 0; }
int    setinfinity_(double *v)      { *v = INFINITY; return 0; }
int    setnan_(double *v)           { *v = NAN; return 0; }
int    setdblmax_(double *v)        { *v = DBL_MAX; return 0; }

void misqp_log_case(void *exp1, void *ff, int *n, const double *y, const double *a, const double *b,
                    const double *ref, double *tol, int *fails);

#define N 3
static double g_lb[N] = { 1e-3, -2.0, 0.5 }, g_ub[N] = { 1e3, 3.0, 4.0 };
static int    g_want[N] = { 1, 1, 0 };
static const double C_OPT[N] = { 0.05, 1.0, 2.0 }, S_OPT[N] = { 0.05, 1.0, 1.0 };
static double g_min[N], g_max[N];
static long   g_calls = 0;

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
        if (x[i] < g_min[i]) g_min[i] = x[i];
        if (x[i] > g_max[i]) g_max[i] = x[i];
    }
    r->value = f_nat(x);
    return r;
}

static int run(experiment_total *exp, int search_log, const double *y, const char *what)
{
    hpcopt_sampling_space *s;
    const double *a, *b;
    double ref[N], tol = 1e-5;
    int n = N, fails = 0, i, j, inside = 1;

    /* built by hand: the setup makes every variable LOG under <log_scale> 1, and the
       third one is to stay LINEAR */
    exp->test.log_search = search_log;
    s = hpcopt_sampling_build(N, g_lb, g_ub, g_want);
    if (s == NULL) { printf("FAIL: the sampling space could not be built\n"); return 1; }
    s->search_log = search_log;
    exp->test.bench.sampling = s;
    a = s->lb; b = s->ub;
    hpcopt_sampling_method_box(s, &a, &b);           /* what chargebounds_ hands the method */
    for (j = 0; j < N; j++) {                         /* a central difference of y -> f(E(y)) */
        double yp[N], ym[N], xp[N], xm[N], h = 1e-6 * (fabs(y[j]) > 1.0 ? fabs(y[j]) : 1.0);
        memcpy(yp, y, sizeof yp); memcpy(ym, y, sizeof ym);
        yp[j] += h; ym[j] -= h;
        hpcopt_sampling_method_to_natural(s, yp, xp);
        hpcopt_sampling_method_to_natural(s, ym, xm);
        ref[j] = (f_nat(xp) - f_nat(xm)) / (2.0 * h);
    }
    for (i = 0; i < N; i++) { g_min[i] = DBL_MAX; g_max[i] = -DBL_MAX; }
    g_calls = 0;
    ls_budget_reset(0);
    misqp_log_case(exp, (void *) objective, &n, y, a, b, ref, &tol, &fails);
    for (i = 0; i < N; i++)
        if (!(g_min[i] >= g_lb[i] && g_max[i] <= g_ub[i])) inside = 0;
    if (!inside) {
        printf("FAIL: %s: a point handed to the objective lies outside [lb, ub]\n", what);
        fails++;
    }
    if (g_calls != N + 1) {
        printf("FAIL: %s: the objective saw %ld evaluations, expected %d\n", what, g_calls, N + 1);
        fails++;
    }
    printf("%s: %s: misqp's finite-difference gradient is the derivative of f(E(.)) in the method's "
           "coordinates (a central difference there agrees to 1e-5), every point natural and in [lb, ub]\n",
           fails ? "FAIL" : "ok  ", what);
    hpcopt_sampling_free(exp->test.bench.sampling);
    exp->test.bench.sampling = NULL;
    return fails;
}

int main(void)
{
    static experiment_method_ScatterSearch m;
    static char version[] = "ScatterSearch";
    experiment_total *exp = (experiment_total *) calloc(1, sizeof *exp);
    double y_log[N], x_nat[N] = { 0.2, 0.5, 3.0 };
    int fails = 0;

    m.eSSversion = version;
    exp->methodScatterSearch = &m;
    exp->test._log = 1;
    exp->test.local_search = 0;        /* the setup's solver refusals are block 1ls's */
    exp->test.bench.dim = N;
    exp->test.bench.min_dom = g_lb;
    exp->test.bench.max_dom = g_ub;
    exp->test.maxtime = 0.0;           /* no time budget: the guards stay out of it */
    exp->execution.idp = 1;            /* no banner */
    ls_budget_mark_start(exp);
    budget_global_reset();

    y_log[0] = log(0.2); y_log[1] = log(0.5 + 3.0); y_log[2] = 3.0;
    fails += run(exp, 1, y_log, "log variant (LOG, shifted LOG, LINEAR)");
    fails += run(exp, 0, x_nat, "natural variant");
    free(exp);
    return fails != 0;
}
