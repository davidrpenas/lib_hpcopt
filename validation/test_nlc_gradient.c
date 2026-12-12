/* Checks what the evaluation interface puts in the nonlinear-constraint vector.
 *
 * output_function.g means two different things depending on who filled it:
 *
 *   - the built-in benchmarks (AMIGO, PEtab/parPE, the Python interface) put
 *     the objective GRADIENT there and set size_grad to dim;
 *   - an objective written against benchmarks/customized/example.c puts the
 *     CONSTRAINT vector there and leaves size_grad at 0.
 *
 * The interface used to copy g into nlc unconditionally, so a constrained run
 * on any benchmark that provides derivatives penalised gradient components,
 * and an objective providing neither left nlc at whatever the allocation held.
 *
 * The three objectives below are the three producers. This links the real
 * src/method_module/evaluationinterface.c -- a copy of the rule would pass by
 * construction and prove nothing.
 *
 *   gcc -O0 -o t test_nlc_gradient.c ../src/method_module/evaluationinterface.c \
 *       ../src/method_module/ls_budget.c -I../include -I../include/method_module \
 *       -I../include/method_module/eSS -I../include/input -I../include/structure_data \
 *       -I../include/output -I../include/error -I../include/method_module_fortran \
 *       -I../benchmarks/bbob -I../benchmarks/systemsBiology \
 *       -I../benchmarks/customized -lm && ./t
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <structure_paralleltestbed.h>
#include <ls_budget.h>

#define DIM   6
#define NEQ   4                 /* the shipped TEMPLATE_CONSTRAINTS_EXAMPLE.xml */
#define INEQ  1
#define NC    (NEQ + INEQ)
#define POISON (-777.0)

/* 2402be2 made ls_budget.c call evaluating_processes to turn a per-rank
 * evaluation count into a run-wide one; this test never runs under MPI, so
 * the real one -- structure_paralleltestbed.c, too heavy to link here --
 * is never exercised. NPROC is what it falls back to for id==0, NPROC==1. */
int evaluating_processes(experiment_total *exp) { (void) exp; return 1; }

double callfitnessfunctionfortranopenmp_(void *(*fitnessfunction)(double*, void *),
        void *exp1_, double *U, int *D, double *Xl, double *Xm, double *nlc, int *idp);

static int failures = 0;

static void ok(int cond, const char *what)
{
    printf("%-4s: %s\n", cond ? "ok" : "FAIL", what);
    if (!cond) failures++;
}

/* A benchmark that provides derivatives: g is the gradient, size_grad is dim.
 * The values are deliberately large so that leaking them into the constraint
 * vector cannot be mistaken for a feasible point. */
static void *obj_gradient(double *x, void *data)
{
    output_function *r = (output_function *) calloc(1, sizeof (output_function));
    double *g = (double *) calloc(DIM, sizeof (double));
    int i;
    (void) x; (void) data;
    for (i = 0; i < DIM; i++) g[i] = 100.0 + i;
    r->value = 1.0;
    r->g = g;
    r->size_grad = DIM;
    return r;
}

/* A user objective following benchmarks/customized/example.c: g is the
 * constraint vector, equalities first, and size_grad is never set. */
static void *obj_constraints(double *x, void *data)
{
    output_function *r = (output_function *) calloc(1, sizeof (output_function));
    double *g = (double *) calloc(NC, sizeof (double));
    (void) x; (void) data;
    g[0] = 0.0; g[1] = 0.0; g[2] = 0.0; g[3] = 2.0; g[4] = 10.0;
    r->value = 1.0;
    r->g = g;
    r->size_grad = 0;
    return r;
}

/* An objective that provides neither, which is most of them. */
static void *obj_bare(double *x, void *data)
{
    output_function *r = (output_function *) calloc(1, sizeof (output_function));
    (void) x; (void) data;
    r->value = 1.0;
    return r;
}

static void run(experiment_total *e, void *(*obj)(double*, void*), double *nlc)
{
    double U[DIM + 1], Xl[DIM], Xu[DIM];
    int D = DIM, idp = 0, i;

    for (i = 0; i < DIM; i++) { U[i] = 0.5; Xl[i] = 0.0; Xu[i] = 1.0; }
    U[DIM] = 0.0;
    for (i = 0; i < NC; i++) nlc[i] = POISON;

    callfitnessfunctionfortranopenmp_(obj, e, U, &D, Xl, Xu, nlc, &idp);
}

int main(void)
{
    experiment_total e;
    double nlc[NC];
    int i, clean;

    memset(&e, 0, sizeof e);
    e.test.ineq            = INEQ;
    e.test.neq             = NEQ;
    e.test.bench.dim       = DIM;
    e.test.maxtime         = 0.0;   /* no budget stop on the way through */
    e.execution.maxfunevals = 0;
    e.execution.NPROC      = 1;
    ls_budget_reset(0);

    run(&e, obj_gradient, nlc);
    clean = 1;
    for (i = 0; i < NC; i++) if (nlc[i] != 0.0) clean = 0;
    ok(clean, "a gradient is not copied into the constraint vector");

    run(&e, obj_constraints, nlc);
    ok(nlc[0] == 0.0 && nlc[1] == 0.0 && nlc[2] == 0.0 &&
       nlc[3] == 2.0 && nlc[4] == 10.0,
       "a customized objective still delivers its constraints");

    run(&e, obj_bare, nlc);
    clean = 1;
    for (i = 0; i < NC; i++) if (nlc[i] != 0.0) clean = 0;
    ok(clean, "an objective with no g leaves the constraint vector defined");

    printf("\n%s (%d failure%s)\n", failures ? "FAILED" : "PASSED",
           failures, failures == 1 ? "" : "s");
    return failures != 0;
}
