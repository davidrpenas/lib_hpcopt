/* Which initial step size a CMA-ES local search starts from.
 *
 * callcmaes_ set `sigma[i] = (XU[i] - XL[i]) / 4.0` under a comment that says
 * "As local solver, we use a smaller sigma to search locally". A quarter of the
 * box is not a smaller sigma: it is pycma's recommendation for a GLOBAL search
 * from an arbitrary start, and the eSS hands a local solver a point that is
 * already good. On VEP P1 (dim 85) that showed up as 94 % of the searches
 * burning the whole <evalmax> and giving the point back unchanged (task 2.8).
 *
 * cmaes_sigma_rule_name + cmaes_initial_sigma are that decision pulled out of
 * callcmaes_ into two functions, so the mapping can be pinned without running
 * an 85-dimensional benchmark. They are extracted VERBATIM from
 * src/method_module/localsolvers.c by run_all_tests.sh, the way blocks 1f and
 * 1g extract chargelocaloptions_ and fides_final_status: a copy of the rule
 * would stay green while the shipped one rotted.
 *
 * What this test owns:
 *   - the three named rules map to the fractions of the box they claim to, and
 *     the step is per coordinate (VEP P1 is 84 coordinates of width 5 and one
 *     of width 2, so a single scalar step would be wrong for the last one);
 *   - an absent, empty or misspelt HPCOPT_CMAES_SIGMA resolves to the default
 *     rule and never to a step of zero or NaN -- a bad env var must not be
 *     able to disarm a local search silently;
 *   - `range4` -- the default until 2026-10-21, which every campaign recorded
 *     before then used -- is reachable by name, so those campaigns can be
 *     repeated;
 *   - a bare numeric fraction is accepted, so a follow-up measurement needs no
 *     new named rule;
 *   - a zero-width coordinate gets a strictly positive floor: c-cmaes sets
 *     rgD[i] = stddev[i] * sqrt(N/trace), so a 0 there gives minEW = 0 and the
 *     search terminates on ConditionNumber before taking a step (cmaes.c:369,
 *     374, 1592) -- not "hold this coordinate fixed".
 *
 * EXPECTED ON STDERR: exactly one line,
 *   WARNING: HPCOPT_CMAES_SIGMA="..." is not a CMA-ES initial-step rule ...
 * The resolver warns once per process when the variable is set to something it
 * does not implement, and the cases below feed it nine such values. Seeing it
 * here is the warning working; seeing it twice, or not at all, is not.
 *
 *   run_all_tests.sh, block 1j
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* CMAES_SIGMA_*, cmaes_sigma_rule_name and cmaes_initial_sigma, verbatim from
 * the shipped source; run_all_tests.sh writes this file next to the test. */
#include "cmaes_initial_sigma.inc"

static int failures = 0;

static void check_name(const char *requested, const char *expected)
{
    const char *got = cmaes_sigma_rule_name(requested);
    int ok = got && !strcmp(got, expected);
    printf("%s: rule %-12s -> %-8s (expected %s)\n",
           ok ? "ok  " : "FAIL",
           requested ? requested : "(unset)", got ? got : "(null)", expected);
    if (!ok) failures++;
}

/* One rule, one 3-dimensional box, the three steps it must produce. */
static void check_sigma(const char *rule, const double *lb, const double *ub,
                        double e0, double e1, double e2, const char *what)
{
    double sigma[3] = { -1.0, -1.0, -1.0 };
    double x0[3] = { 0.0, 0.0, 0.0 };
    double want[3];
    int i, ok = 1;

    want[0] = e0; want[1] = e1; want[2] = e2;
    cmaes_initial_sigma(3, lb, ub, x0, sigma, rule);

    for (i = 0; i < 3; i++)
        if (!(fabs(sigma[i] - want[i]) <= 1e-15 * (1.0 + fabs(want[i]))))
            ok = 0;

    printf("%s: %-56s sigma = %.6g %.6g %.6g (expected %.6g %.6g %.6g)\n",
           ok ? "ok  " : "FAIL", what,
           sigma[0], sigma[1], sigma[2], want[0], want[1], want[2]);
    if (!ok) failures++;
}

int main(void)
{
    /* A box with three different widths: 10, 4 and 1. */
    const double lb[3] = { -5.0, -1.0,  0.0 };
    const double ub[3] = {  5.0,  3.0,  1.0 };

    /*---------------- the name resolver ----------------*/

    check_name("range4",  "range4");
    check_name("range10", "range10");
    check_name("local",   "local");

    /* No env var set is the overwhelmingly common case. */
    check_name(NULL, CMAES_SIGMA_RULE_DEFAULT);
    check_name("",   CMAES_SIGMA_RULE_DEFAULT);

    /* A misspelt rule is the dangerous one: silently mapping it to a step of
     * zero would make every CMA-ES search a no-op and the run would look like
     * a converged one. It resolves to the default instead. */
    check_name("range_4", CMAES_SIGMA_RULE_DEFAULT);
    check_name("RANGE4",  CMAES_SIGMA_RULE_DEFAULT);
    check_name("global",  CMAES_SIGMA_RULE_DEFAULT);

    /* The numeric form is a fraction of the box and only makes sense in
     * (0, 1]. strtod also parses "nan" and "inf"; both must be refused. */
    check_name("0",       CMAES_SIGMA_RULE_DEFAULT);
    check_name("-0.1",    CMAES_SIGMA_RULE_DEFAULT);
    check_name("2",       CMAES_SIGMA_RULE_DEFAULT);
    check_name("0.05abc", CMAES_SIGMA_RULE_DEFAULT);
    check_name("nan",     CMAES_SIGMA_RULE_DEFAULT);
    check_name("inf",     CMAES_SIGMA_RULE_DEFAULT);
    check_name("0.01",    "0.01");
    check_name("1",       "1");

    /*---------------- the step itself ----------------*/

    /* range4: what the tree shipped, kept selectable so the campaigns already
     * recorded against it can be reproduced. */
    check_sigma("range4", lb, ub, 2.5, 1.0, 0.25,
                "range4 = a quarter of each range (the old global step)");

    check_sigma("range10", lb, ub, 1.0, 0.4, 0.1,
                "range10 = a tenth of each range");

    check_sigma("local", lb, ub, 0.5, 0.2, 0.05,
                "local = a twentieth of each range");

    /* The numeric form goes through the same per-coordinate arithmetic. */
    check_sigma("0.01", lb, ub, 0.1, 0.04, 0.01,
                "a bare fraction is a fraction of each range");

    /* THE DEFAULT. Pinned by name and by value, so a change of default is a
     * deliberate edit of these lines together with the measurement that
     * justifies it, and never a silent drift.
     *
     * It is `local` (a twentieth of the box) since 2026-10-21. It was `range4`
     * because the 3-rule x 3-seed VEP P1 measurement of task 2.13
     * (internal note 2026-09-13-cmaes-sigma) did not clear its bar, at a budget
     * of 100*dim on which no search ever converged. With the search in box
     * units (6ca5027) and the programme's budget of 10*dim, the measurement of
     * internal note 2026-10-21-cmaes-dfo is not close: the share of local
     * searches that improve their start point, ScatterSearch on B4, B6 and VEP
     * P1/P2/P4 in both search spaces, is 23 % (21 of 93) with range4, 40 %
     * (33 of 83) with range10 and 67 % (62 of 93) with local, and on the 54 NIST
     * searches from the official start points 34, 40 and 41 reach LRE >= 4. */
    check_name(NULL, "local");
    check_sigma(cmaes_sigma_rule_name(NULL), lb, ub, 0.5, 0.2, 0.05,
                "the default is local, a twentieth of each range");

    /* cmaes_initial_sigma re-resolves the rule instead of trusting it, so a
     * caller that skips cmaes_sigma_rule_name gets the default step and not a
     * fraction of 0 -- which would be CMAES_SIGMA_MIN in every coordinate, a
     * search that cannot move, and indistinguishable from a converged one. */
    check_sigma("range_4", lb, ub, 0.5, 0.2, 0.05,
                "an unvalidated rule falls back to the default, not to 0");
    check_sigma("", lb, ub, 0.5, 0.2, 0.05,
                "an empty rule falls back to the default, not to 0");

    /* A degenerate coordinate (lb == ub) has no step to take, and c-cmaes
     * cannot be handed a 0. The shipped range4 rule did hand it a 0. */
    {
        const double dlb[3] = { -5.0, 2.0, 0.0 };
        const double dub[3] = {  5.0, 2.0, 1.0 };
        check_sigma("local", dlb, dub, 0.5, CMAES_SIGMA_MIN, 0.05,
                    "a zero-width coordinate gets a positive floor, not 0");
        check_sigma("range4", dlb, dub, 2.5, CMAES_SIGMA_MIN, 0.25,
                    "range4 gets the same floor (the only way it differs)");
    }

    if (failures) printf("\nFAILURES: %d\n", failures);
    else          printf("\nall sigma rules ok\n");
    return failures ? 1 : 0;
}
