/* Layer 1b: how many ranks of a run actually evaluate the objective, which is
 * the number <maxevaluation> is divided by.
 *
 * ONE MEANING FOR <maxevaluation>: the total number of REAL evaluations across
 * the ranks that make them. Two places turn a per-rank count into a run-wide
 * one -- the four stop sites of asynchronousstoppingcriteriaess_ and its
 * synchronous siblings (parallel_functions_cooperative_eSS.c) and the global
 * budget guard (ls_budget.c) -- and both used to multiply by NPROC. On
 * saCeSS, hyper, saCDE and coshade rank 0 runs asynchronous_master_acess: it
 * migrates, adapts and gathers, and never calls the objective. Counting it
 * made the estimate NPROC/(NPROC-1) too large, so the run stopped that much
 * early and a <maxevaluation> of 30000 was spent as 20000 at three ranks and
 * as 15000 at two.
 *
 * evaluating_processes and getnumversion are EXTRACTED VERBATIM from
 * src/method_module/structure_paralleltestbed.c by run_all_tests.sh, for the
 * reason the Fortran tests in block 1c extract theirs: linking that
 * translation unit drags in the GSL and the whole input layer, and a COPY of
 * the decision table would stay green while the shipped one rotted.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <structure_paralleltestbed.h>

static int failures = 0;

static void ok(int cond, const char *what)
{
    if (cond) {
        printf("ok  : %s\n", what);
    } else {
        printf("FAIL: %s\n", what);
        failures++;
    }
}

/* evaluating_processes and getnumversion are declared by
   structure_paralleltestbed.h and linked in from the object run_all_tests.sh
   extracts them into. */

/* Every method the input layer accepts, with the number of ranks each of them
 * evaluates on at NPROC ranks. master == 1 means rank 0 does not evaluate. */
static const struct { const char *name; int master; } METHODS[] = {
    { "ScatterSearch", 0 },   /* sequential: NPROC is 1 anyway */
    { "CeSS",          0 },
    { "aCeSS_dist",    0 },
    { "saCeSS",        1 },
    { "eSSm",          0 },
    { "hyper",         1 },
    { "saCDE",         1 },
    { "shade",         0 },
    { "coshade",       1 },
};
#define NMETHODS ((int) (sizeof(METHODS) / sizeof(METHODS[0])))

int main(void)
{
    experiment_total exp;
    experiment_method_ScatterSearch method;
    char what[160];
    int m, n, want, got;

    /* NPROC 1 to 4, which is the range the hotfix review asked for: 1 is the
       degenerate case every method must survive, 2 is where the master costs
       half the budget, and 3 and 4 are the matrix layouts. */
    for (m = 0; m < NMETHODS; m++) {
        for (n = 1; n <= 4; n++) {
            memset(&exp, 0, sizeof(exp));
            memset(&method, 0, sizeof(method));
            method.eSSversion = (char *) METHODS[m].name;
            exp.methodScatterSearch = &method;
            exp.execution.NPROC = n;

            want = (METHODS[m].master && n > 1) ? n - 1 : n;
            got  = evaluating_processes(&exp);
            snprintf(what, sizeof(what),
                     "%-14s at NPROC %d evaluates on %d rank(s)",
                     METHODS[m].name, n, want);
            ok(got == want, what);
        }
    }

    /* A method name the input layer would have refused. getnumversion returns
       -1 for it, and the default is "evaluates everywhere": an unknown method
       must OVER-count the budget, never truncate a run. It prints a warning
       on stderr, which is why stderr is not part of this test's verdict. */
    memset(&exp, 0, sizeof(exp));
    memset(&method, 0, sizeof(method));
    method.eSSversion = (char *) "no such method";
    exp.methodScatterSearch = &method;
    exp.execution.NPROC = 3;
    ok(evaluating_processes(&exp) == 3,
       "an unknown method is assumed to evaluate on every rank");

    /* And the two ways the struct can be empty. A run with no method block at
       all reaches the budget guard through the sequential path, where there is
       exactly one evaluating process. */
    memset(&exp, 0, sizeof(exp));
    exp.execution.NPROC = 4;
    ok(evaluating_processes(&exp) == 4,
       "a NULL methodScatterSearch is assumed to evaluate on every rank");
    ok(evaluating_processes(NULL) == 1, "and a NULL experiment reports 1");

    /* NPROC as the struct holds it before anything sets it. */
    memset(&exp, 0, sizeof(exp));
    memset(&method, 0, sizeof(method));
    method.eSSversion = (char *) "saCeSS";
    exp.methodScatterSearch = &method;
    exp.execution.NPROC = 0;
    ok(evaluating_processes(&exp) == 1,
       "an unset NPROC reports 1, never 0 -- it is a divisor");

    if (failures > 0) {
        printf("test_evaluating_ranks: FAILED %d\n", failures);
        return 1;
    }
    printf("test_evaluating_ranks: PASSED (0 failures)\n");
    return 0;
}
