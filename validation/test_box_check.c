/* validation/test_box_check.c -- block 1na.
 *
 * HPCOPT_CHECK_BOX (src/method_module/evaluationinterface.c). Off, it never
 * stops a run. On, the first point outside [lb, ub] that reaches the objective
 * or a local solver ends the run with ERROR[60], naming the method, the site and
 * the variable; a NaN is outside; a point on a bound is inside. And the
 * evaluation entries test the point AFTER their bound correction -- the point
 * actually evaluated -- which is why an out-of-box point handed to
 * callfitnessfunctionfortranopenmp_ passes and the same point handed to
 * callfitnessfunctionfortranopenmp2_ (dhc and misqp, no correction) does not.
 * Every case that may end the process runs in a child. Links the shipped
 * evaluationinterface.c, ls_budget.c and sampling_space.c. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <unistd.h>
#include <sys/wait.h>

#include <structure_paralleltestbed.h>
#include <common_solver_operations.h>
#include <evaluationinterface.h>
#include <ls_budget.h>
#include "sampling_space.h"

/* ls_budget.c asks how many ranks evaluate; output.c owns the banner. */
int evaluating_processes(experiment_total *exp) { (void) exp; return 1; }
void printtranslationmassage(void) { }

static int checks = 0, failures = 0;
#define CHECK(cond, ...)                                                      \
    do {                                                                      \
        checks++;                                                             \
        if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } \
    } while (0)

static double g_seen[3];
static void *record_objective(double *x, void *data)
{
    output_function *r = (output_function *) calloc(1, sizeof *r);
    (void) data;
    memcpy(g_seen, x, sizeof g_seen);
    r->value = 1.0;
    return r;
}

static experiment_total g_exp;
static experiment_method_ScatterSearch g_method;
static double g_lb[3] = { -5.0, 0.0, 1.0 }, g_ub[3] = { 5.0, 1e-7, 2.0 };

static void setup(void)
{
    memset(&g_exp, 0, sizeof g_exp);
    memset(&g_method, 0, sizeof g_method);
    g_method.eSSversion = "saCeSS";
    g_exp.methodScatterSearch = &g_method;
    g_exp.test.bench.dim = 3;
    g_exp.test.bench.min_dom = g_lb;
    g_exp.test.bench.max_dom = g_ub;
    g_exp.test._log = 1;
    g_exp.test.maxtime = 0.0;           /* no budget stop on the way through */
    g_exp.execution.maxfunevals = 0;
    g_exp.execution.NPROC = 1;
    g_exp.execution.idp = 1;            /* the setup is silent on rank 1 */
    ls_budget_reset(0);
    hpcopt_setup_sampling_space(&g_exp);
}

static char g_err[4096];

/* body() in a child, with HPCOPT_CHECK_BOX on or off: its exit status, and what
   it wrote on stderr in g_err. */
static int in_child(void (*body)(void), int enable)
{
    int fd[2], status = -1;
    ssize_t got, n = 0;
    pid_t pid;
    if (pipe(fd) != 0) return -1;
    fflush(stdout); fflush(stderr);
    pid = fork();
    if (pid == 0) {
        close(fd[0]);
        dup2(fd[1], 2);
        if (enable) setenv("HPCOPT_CHECK_BOX", "1", 1); else unsetenv("HPCOPT_CHECK_BOX");
        hpcopt_box_check_refresh();
        body();
        fflush(stderr);
        _exit(0);
    }
    close(fd[1]);
    while ((got = read(fd[0], g_err + n, sizeof g_err - 1 - (size_t) n)) > 0) n += got;
    g_err[n] = '\0';
    close(fd[0]);
    waitpid(pid, &status, 0);
    return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
}

static void body_outside(void) { double x[3] = { 0.0, 5e-8, 2.0000000000000004 }; hpcopt_check_box(&g_exp, x, 3, "test site"); }
static void body_inside(void)  { double x[3] = { 0.0, 5e-8, 1.5 }; hpcopt_check_box(&g_exp, x, 3, "test site"); }
static void body_bounds(void)
{
    double x[3] = { -5.0, 1e-7, 2.0 }, y[3] = { 5.0, 0.0, 1.0 };
    hpcopt_check_box(&g_exp, x, 3, "test site");
    hpcopt_check_box(&g_exp, y, 3, "test site");
}
static void body_nan(void) { double x[3] = { NAN, 5e-8, 1.5 }; hpcopt_check_box(&g_exp, x, 3, "test site"); }
static void body_eval_clamp(void)
{
    double U[3] = { 7.0, -1.0, 3.0 }, nlc[1];
    int D = 3, idp = 0;
    g_exp.execution.family_slave = 0;              /* DE_correction_bounds2: clamp */
    callfitnessfunctionfortranopenmp_(record_objective, &g_exp, U, &D, g_lb, g_ub, nlc, &idp);
    if (!(g_seen[0] == 5.0 && g_seen[1] == 0.0 && g_seen[2] == 2.0)) _exit(3);
}
static void body_eval_reflect(void)
{
    double U[3] = { 6.0, -2e-8, 2.5 }, nlc[1];
    int D = 3, idp = 0;
    g_exp.execution.family_slave = 1;              /* DE_correction_bounds: reflect */
    callfitnessfunctionfortranopenmp_(record_objective, &g_exp, U, &D, g_lb, g_ub, nlc, &idp);
    if (!(g_seen[0] == 4.0 && g_seen[1] == 2e-8 && g_seen[2] == 1.5)) _exit(3);
}
static void body_eval_local(void)
{
    double U[3] = { 0.0, 5e-8, 2.0000000000000004 }, nlc[1];
    int idp = 0;
    callfitnessfunctionfortranopenmp2_(record_objective, &g_exp, U, nlc, &idp);
}
static void ls_entry(double x2)
{
    double x0[3] = { 0.0, 5e-8, x2 };
    int n = 3;
    char name[20];
    memset(name, ' ', sizeof name);          /* a Fortran CHARACTER(len=20), blank padded */
    memcpy(name, "dhc", 3);
    hpcopt_check_box_ls_(&g_exp, x0, &n, name, sizeof name);
}
static void body_ls_outside(void) { ls_entry(2.0000000000000004); }
static void body_ls_inside(void)  { ls_entry(1.5); }

/* The coordinator's assertion (2026-10-17): whatever the generators draw -- the
   corner draws included, which land outside [lb, ub] by the rounding of
   exp(log(.)) -- the point the objective RECEIVES, after the entry's correction
   (clamp for family_slave 0, reflection for 1), is inside the box exactly. */
static void body_corner_eval(void)
{
    const hpcopt_sampling_space *s = g_exp.test.bench.sampling;
    double nlc[1], U[3];
    int D = 3, idp = 0, fam, k, c, i;
    for (fam = 0; fam <= 1; fam++) {
        g_exp.execution.family_slave = fam;
        for (k = 0; k < 3; k++) {
            for (c = 0; c < 2; c++) {
                for (i = 0; i < 3; i++) U[i] = 0.5 * (s->a[i] + s->b[i]);
                /* the corner of random_Vector_SEED's (Xu-Xl)*r+Xl, r = 0 or the largest r < 1 */
                U[k] = (s->b[k] - s->a[k]) * (c ? 1.0 - 0x1p-53 : 0.0) + s->a[k];
                hpcopt_sampling_map(s, U);
                callfitnessfunctionfortranopenmp_(record_objective, &g_exp, U, &D, g_lb, g_ub, nlc, &idp);
                for (i = 0; i < 3; i++)
                    if (!(g_seen[i] >= g_lb[i] && g_seen[i] <= g_ub[i])) _exit(5);
            }
        }
    }
}

/* COSHADE's master holds rows its workers evaluated and corrected in their own
   copies. hpcopt_correct_point_ must be exactly the correction the global
   evaluation entry applies -- clamp for family_slave 0, reflection for 1 --
   so the master can hold the point the objective saw without evaluating it
   again. */
static void body_correct(void)
{
    double lo[3] = { -5.0, 0.0, 1.0 }, hi[3] = { 5.0, 1e-7, 2.0 };
    int fam, k, n = 3, idp = 0;
    for (fam = 0; fam <= 1; fam++) {
        for (k = 0; k < 200; k++) {
            double U[3] = { 7.0 - 0.07 * k, -1e-7 + 1e-9 * k, 0.5 + 0.01 * k }, V[3], nlc[1];
            memcpy(V, U, sizeof U);
            g_exp.execution.family_slave = fam;
            callfitnessfunctionfortranopenmp_(record_objective, &g_exp, U, &n, lo, hi, nlc, &idp);
            hpcopt_correct_point_(&g_exp, V, &n, lo, hi);
            if (memcmp(V, g_seen, sizeof V) != 0) _exit(4);   /* not the point the objective saw */
        }
    }
}

int main(void)
{
    int rc;
    setup();
    rc = in_child(body_outside, 0);
    CHECK(rc == 0, "off: an outside point stopped the run (rc %d)", rc);
    rc = in_child(body_inside, 1);
    CHECK(rc == 0, "on: an inside point stopped the run (rc %d): %s", rc, g_err);
    rc = in_child(body_bounds, 1);
    CHECK(rc == 0, "on: a point on the bounds stopped the run (rc %d): %s", rc, g_err);
    rc = in_child(body_outside, 1);
    CHECK(rc == 60, "on: an outside point did not end the run with 60 (rc %d)", rc);
    CHECK(strstr(g_err, "ERROR[60]") && strstr(g_err, "saCeSS") && strstr(g_err, "test site") &&
          strstr(g_err, "x[2]"), "on: the message must name the error, method, site and variable: %s", g_err);
    rc = in_child(body_nan, 1);
    CHECK(rc == 60, "on: a NaN was not caught (rc %d)", rc);
    rc = in_child(body_eval_clamp, 1);
    CHECK(rc == 0, "the global entry checked before DE_correction_bounds2, or did not clamp (rc %d): %s", rc, g_err);
    rc = in_child(body_eval_reflect, 1);
    CHECK(rc == 0, "the global entry checked before DE_correction_bounds, or did not reflect (rc %d): %s", rc, g_err);
    rc = in_child(body_eval_local, 1);
    CHECK(rc == 60 && strstr(g_err, "callfitnessfunctionfortranopenmp2_") != NULL,
          "the dhc/misqp entry let an outside point through (rc %d): %s", rc, g_err);
    rc = in_child(body_ls_outside, 1);
    CHECK(rc == 60 && strstr(g_err, "call_local_solver (start point of dhc)") != NULL,
          "the local-solver entry let an outside start point through (rc %d): %s", rc, g_err);
    rc = in_child(body_ls_inside, 1);
    CHECK(rc == 0, "the local-solver entry stopped an inside start point (rc %d): %s", rc, g_err);
    rc = in_child(body_corner_eval, 1);
    CHECK(rc == 0, "a corner draw reached the objective outside [lb, ub] after the correction (rc %d): %s", rc, g_err);
    rc = in_child(body_correct, 1);
    CHECK(rc == 0, "hpcopt_correct_point_ is not the evaluation's correction (rc %d): %s", rc, g_err);
    printf("test_box_check: %d checks, %d failure%s -- %s\n", checks, failures,
           failures == 1 ? "" : "s", failures ? "FAILED" : "PASSED");
    return failures != 0;
}
