/* Which exit status a fides local search reports, and in particular what a
 * search cut by the global budget reports.
 *
 * fides_eval_cb answers DBL_MAX with a zero gradient once ls_budget_stop says
 * the budget is gone -- that is how the search is stopped without evaluating
 * anything else. But fides then sees two iterations with the SAME value,
 * computes a difference of 0 < fatol and terminates with its own code 1
 * (ftol). So a search killed by the clock, as long as it had already found a
 * finite best, was logged as `exit=1 (ftol)`: a convergence it never reached.
 *
 * The wrapper's recode did not catch it either. fides_wrap turns a
 * non-evaluable optimum into -6, and callfides_ turned -6 into -7 when the
 * guard had fired -- but only -6. A search that HAD a finite best never went
 * through -6, so it kept the 1. The only thing that told the truth was the
 * `budget_exhausted=1` suffix on the printed line, which no table read.
 *
 * fides_final_status is that decision pulled out of callfides_ into its own
 * function. It is extracted VERBATIM from src/method_module/localsolvers.c by
 * run_all_tests.sh, the way test_n1_default.c and the Fortran blocks extract
 * theirs: a copy of the rule would stay green while the shipped one rotted.
 *
 *   run_all_tests.sh, block 1g
 */
#include <stdio.h>
#include <float.h>

/* FIDES_NO_EVALUABLE, FIDES_BUDGET and fides_final_status, verbatim from
 * the shipped source; run_all_tests.sh writes this file next to the test. */
#include "fides_final_status.inc"

static int failures = 0;

static void check(int code, int budget, double fbest, int expected,
                  const char *what)
{
    int got = fides_final_status(code, budget, fbest);
    printf("%s: %s  (code=%d budget=%d fbest=%.3g -> %d, expected %d)\n",
           got == expected ? "ok  " : "FAIL", what,
           code, budget, fbest, got, expected);
    if (got != expected) failures++;
}

int main(void)
{
    /* THE case of this test: the search ran, found a finite best, and the guard
     * cut it. fides says ftol; the budget is what stopped it. */
    check(1, 1, 3.0, -7,
          "ftol with a finite best and the guard fired -> budget_exhausted");

    /* The same code without the guard IS a real ftol and must survive. */
    check(1, 0, 3.0, 1, "ftol with no guard stays ftol");

    /* The case that already worked: nothing evaluable and the guard fired. */
    check(-6, 1, DBL_MAX, -7,
          "point_not_evaluable + guard -> budget_exhausted");

    /* And without the guard it is a genuine derivative/evaluation failure. */
    check(-6, 0, DBL_MAX, -6,
          "point_not_evaluable with no guard stays point_not_evaluable");

    /* The rule is about the budget, not about which code fides chose: every
     * other termination reason is overridden the same way. */
    check(3, 1, 2.0, -7, "gtol + guard -> budget_exhausted");
    check(2, 1, 2.0, -7, "xtol + guard -> budget_exhausted");
    check(-1, 1, 2.0, -7, "max_iter + guard -> budget_exhausted");
    check(-5, 1, 2.0, -7, "delta_too_small + guard -> budget_exhausted");

    /* fides' own non-convergent codes are untouched when the guard is silent. */
    check(-2, 0, 2.0, -2, "max_time with no guard stays max_time");
    check(-4, 0, 2.0, -4, "exceeded_boundary with no guard is unchanged");
    check(0, 0, DBL_MAX, 0, "did_not_run with no guard is unchanged");

    /* Same convention as fides_wrap: a declared convergence whose best is not
     * finite is not a convergence. The wrapper already recodes it; this is the
     * guard for the paths that never reach that line. */
    check(1, 0, DBL_MAX, -6,
          "ftol with a non-finite best is point_not_evaluable, not ftol");

    /* An exception is reported as an exception: it must not be dressed up as a
     * non-evaluable point just because fbest was never written. */
    check(-100, 0, DBL_MAX, -100, "exception with no guard stays an exception");

    printf("\n");
    if (failures == 0) {
        printf("test_fides_exit: PASSED (0 failures)\n");
        return 0;
    }
    printf("test_fides_exit: FAILED (%d failures)\n", failures);
    return 1;
}
