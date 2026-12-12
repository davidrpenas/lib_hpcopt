/* validation/test_natural_eval.c -- block 1na.
 * The objective sees the point the search holds, bit for bit, at every entry
 * evaluationinterface.c offers, and the setup leaves the problem's box as the
 * input declared it. Until 2026-10 a <log_scale> 1 problem with a negative lower
 * bound was searched in translated coordinates and every entry shifted the point
 * back and forth around the objective call.
 *
 * A FORWARD GUARD, NOT A RED TEST (independent review, 2026-10-19). The entries
 * before b16c038 shifted the point only when bench.translation was 1, a flag
 * only the old setup set, and this test builds its experiment by hand: on them
 * it passes too. What failed there were block 1na's source assertions and
 * test_generator_natural. This test pins what the entries do now -- nothing to
 * the point, whatever the box -- and the setup's hands-off box. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <structure_paralleltestbed.h>
#include <common_solver_operations.h>
#include <evaluationinterface.h>
#include <ls_budget.h>
#include "sampling_space.h"

int evaluating_processes(experiment_total *exp) { (void) exp; return 1; }
static int g_banner = 0;
void printtranslationmassage(void) { g_banner++; }

static int failures = 0;
static void ok(int cond, const char *what) { printf("%-4s: %s\n", cond ? "ok" : "FAIL", what); if (!cond) failures++; }

static double g_seen[3];
static void *record(double *x, void *data)
{
    output_function *r = (output_function *) calloc(1, sizeof *r);
    (void) data;
    memcpy(g_seen, x, sizeof g_seen);
    r->value = 1.0;
    return r;
}

int main(void)
{
    double lb[3] = { -5.0, 0.0, 1e-3 }, ub[3] = { 5.0, 1e-7, 10.0 }, lb0[3], ub0[3];
    double U[3] = { -4.25, 3e-8, 2.5 }, U0[3], nlc[1];
    int D = 3, idp = 0;
    experiment_total e;

    memcpy(lb0, lb, sizeof lb); memcpy(ub0, ub, sizeof ub); memcpy(U0, U, sizeof U);
    memset(&e, 0, sizeof e);
    e.test.bench.dim = 3; e.test.bench.min_dom = lb; e.test.bench.max_dom = ub;
    e.test._log = 1; e.test.maxtime = 0.0; e.execution.maxfunevals = 0; e.execution.NPROC = 1;
    ls_budget_reset(0);
    hpcopt_setup_sampling_space(&e);
    ok(memcmp(lb, lb0, sizeof lb) == 0 && memcmp(ub, ub0, sizeof ub) == 0,
       "the setup leaves min_dom/max_dom as the input declared them");
    ok(g_banner == 1, "the TRANSLATION ENABLED banner is printed: x[0] is shifted for sampling");
    ok(hpcopt_sampling_any_shift(e.test.bench.sampling) == 1, "translation attribute = 1");
    e.execution.family_slave = 0;
    callfitnessfunctionfortranopenmp_(record, &e, U, &D, lb, ub, nlc, &idp);
    ok(memcmp(g_seen, U0, sizeof U0) == 0, "openmp_ (clamp): the objective sees the natural point");
    ok(memcmp(U, U0, sizeof U0) == 0, "openmp_ (clamp): the caller's point is unchanged");
    e.execution.family_slave = 1;
    callfitnessfunctionfortranopenmp_(record, &e, U, &D, lb, ub, nlc, &idp);
    ok(memcmp(g_seen, U0, sizeof U0) == 0 && memcmp(U, U0, sizeof U0) == 0,
       "openmp_ (reflect): the natural point, unchanged");
    callfitnessfunctionfortranopenmp2_(record, &e, U, nlc, &idp);
    ok(memcmp(g_seen, U0, sizeof U0) == 0 && memcmp(U, U0, sizeof U0) == 0,
       "openmp2_ (dhc/misqp): the natural point, unchanged");
    lb[0] = 1.0;
    g_banner = 0;
    hpcopt_setup_sampling_space(&e);
    ok(hpcopt_sampling_any_shift(e.test.bench.sampling) == 0 && g_banner == 0,
       "no negative bound: translation attribute 0 and no banner");
    hpcopt_sampling_free(e.test.bench.sampling);
    printf("\n%s (%d failure%s)\n", failures ? "FAILED" : "PASSED", failures, failures == 1 ? "" : "s");
    return failures != 0;
}
