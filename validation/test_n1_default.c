/* The C boundary that decides whether a run has a local search at all.
 *
 * chargelocaloptions_ is the one function that copies <local_options> into the
 * Fortran side, and its return value is the ONLY thing problem_specifications
 * turns into opts1%localoptions%empty: 1 means "there is a local-solver
 * configuration", 0 means "there is none, run without a local search".
 *
 * It used to decide that on `*n1 > -1`, and n1 == -1 is what the parser writes
 * for TWO different situations (input_module.c): "<n1> default", and "the XML
 * has no <local_options> block at all". One field, two meanings -- so an input
 * that asked for the default local-search cadence got no local search, the
 * solver name was not even copied into the Fortran buffer, and the only visible
 * symptom was a run with no local solver in it. Measured on the sequential
 * build, 2026-09-12: a shade run with <n1> default made 0 local searches.
 *
 * The absent block is now marked with -2, which is what the guard was always
 * asking about, and -1 travels to Fortran, where initlocaloptions resolves it
 * to 1 -- the same layer, and the same line, that resolves <n2> default to 10
 * (76ba010). validation/test_finish_xbest.f90, case_n2_default, is the other
 * half of this test: it asserts -1 -> 1 with empty still 0.
 *
 * chargelocaloptions_ and the string helper it calls are extracted VERBATIM
 * from src/method_module/structure_paralleltestbed.c by run_all_tests.sh, the
 * way the Fortran blocks extract their subroutines: a copy of the guard would
 * stay green while the shipped one rotted.
 *
 *   run_all_tests.sh, block 1f
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <structure_paralleltestbed.h>
#include <def_errors.h>

/* hpcopt_copy_fortran_str and chargelocaloptions_, verbatim from the shipped
 * source; run_all_tests.sh writes this file next to the test. */
#include "chargelocaloptions.inc"

static int failures = 0;

static void check(int cond, const char *what)
{
    printf("%s: %s\n", cond ? "ok  " : "FAIL", what);
    if (!cond) failures++;
}

/* One call of the real chargelocaloptions_ on a minimal but complete
 * experiment_total. Returns what it returned; n1_out and solver_out report what
 * it handed the Fortran side. */
static int call_charge(int local_search, int n1_in, int *n1_out, char *solver_out)
{
    experiment_total exp;
    experiment_method_ScatterSearch method;
    local_options loptions;
    char *solver_owned;
    int rc;
    int tol, iterprint, n2, bestx, merit_filter, distance_filter;
    int wait_maxdist_limit, wait_th_limit;
    double balance, thfactor, maxdistfactor;
    /* The Fortran buffers these two point at are CHARACTER(len=20); the
     * <local_solvers> one is CHARACTER(len=64). */
    char solver[20], finish[20], local_solvers[64];

    memset(&exp, 0, sizeof exp);
    memset(&method, 0, sizeof method);
    memset(&loptions, 0, sizeof loptions);
    memset(solver, 0, sizeof solver);
    memset(finish, 0, sizeof finish);
    memset(local_solvers, 0, sizeof local_solvers);

    exp.test.local_search = local_search;
    exp.methodScatterSearch = &method;
    method.loptions = &loptions;

    /* What the parser writes for a block that named a solver and nothing else:
     * every other field at its own "default" sentinel. strtok writes into the
     * solver string, so it cannot be a literal. */
    solver_owned = strdup("dhc");
    loptions.solver = solver_owned;
    loptions.finish = NULL;
    loptions.local_solvers = "";
    loptions.n1 = n1_in;
    loptions.n2 = -1;
    loptions.tol = -1;
    loptions.iterprint = -1;
    loptions.balance = -1.0;
    loptions.bestx = -1;
    loptions.merit_filter = -1;
    loptions.distance_filter = -1;
    loptions.thfactor = -1.0;
    loptions.maxdistfactor = -1.0;
    loptions.wait_maxdist_limit = -1;
    loptions.wait_th_limit = -1;
    loptions.evalmax = 5000;

    tol = iterprint = n2 = bestx = merit_filter = distance_filter = 0;
    wait_maxdist_limit = wait_th_limit = 0;
    balance = thfactor = maxdistfactor = 0.0;
    *n1_out = 0;

    rc = chargelocaloptions_(&exp, &tol, &iterprint, n1_out, &n2, &balance,
                             finish, &bestx, &merit_filter, &distance_filter,
                             &thfactor, &maxdistfactor, &wait_maxdist_limit,
                             &wait_th_limit, solver, local_solvers);

    if (solver_out != NULL) {
        memcpy(solver_out, solver, sizeof solver);
    }
    free(solver_owned);
    return rc;
}

int main(void)
{
    int n1 = 0, rc;
    char solver[20];

    /* <n1> default. The block exists, the user asked for the default cadence.
     * This is the case that was returning 0. */
    rc = call_charge(1, -1, &n1, solver);
    check(rc == 1, "<n1> default: the local-solver block is reported present "
                   "(=> localoptions%empty = 0)");
    check(n1 == -1, "<n1> default: the -1 reaches Fortran, which resolves it to 1");
    check(strcmp(solver, "dhc") == 0,
          "<n1> default: and the solver name is copied into the Fortran buffer");

    /* No <local_options> block at all: input_module.c writes -2 there, and
     * nothing else ever writes -2. This must keep returning 0. */
    rc = call_charge(1, -2, &n1, NULL);
    check(rc == 0, "no <local_options> block: reported absent (=> empty = 1)");

    /* A cadence the input DID set travels through untouched. */
    rc = call_charge(1, 3, &n1, solver);
    check(rc == 1 && n1 == 3, "<n1> 3: reported present, and the value is unchanged");

    /* 0 is a value the input can legitimately give -- it is not a sentinel. */
    rc = call_charge(1, 0, &n1, NULL);
    check(rc == 1 && n1 == 0, "<n1> 0: a block that exists, and 0 is not a sentinel");

    /* <local_search> 0 switches the local search off before any of this. */
    rc = call_charge(0, 1, &n1, NULL);
    check(rc == 0, "<local_search> 0: no local search whatever <n1> says");

    printf("\n");
    if (failures == 0) {
        printf("test_n1_default: PASSED (0 failures)\n");
        return 0;
    }
    printf("test_n1_default: FAILED (%d failures)\n", failures);
    return 1;
}
