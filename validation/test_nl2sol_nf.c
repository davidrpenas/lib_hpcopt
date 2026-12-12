/* validation/test_nl2sol_nf.c -- block 1nl.
 *
 * NL2SOL AND A POINT THAT CANNOT BE EVALUATED. NL2SOL (nl2sol.dn2gb, nl2sol.dn2fb)
 * evaluates through calcr_ and calcj_ (src/method_module/localsolvers.c) by
 * reverse communication, and its contract for "R, or J, cannot be computed at
 * X" is NF = 0: dn2gb.f turns it into IV(TOOBIG) = 1 for either routine, and
 * NL2SOL then tries a shorter step from the last point it accepted. When AMIGO's
 * integration fails at a trial point, calcramigo_ hands back DBL_MAX in every
 * residual of the failed experiment; calcr_ passed that vector on with NF
 * untouched, NL2SOL took it for a value, and from the next call on its iterate
 * was all NaN -- measurement V, 2026-10-21: AMIGO B4, eSS + nl2sol.dn2gb, 1098 of
 * 1147 residual calls of one search on NaN points until MXFCAL ended it, and
 * with HPCOPT_CHECK_BOX=1 ERROR[60] on x[0] = -nan.
 *
 * calcr_ and calcj_ are extracted VERBATIM from localsolvers.c by the suite
 * block (calcr_calcj.inc), with the statics they read and setcomputeopt_
 * defined here; what they call -- the evaluation entry's E and box check, the
 * budget guard, the anytime record -- is linked as shipped. The objective is
 * scripted: an evaluable residual vector and Jacobian, then a failed one of
 * each (DBL_MAX, a NaN, an infinity).
 *
 * NF = 0 IS NOT ENOUGH: THE ARRAY MUST BE LEFT ALONE. NL2SOL keeps the residuals
 * of the point it is at in the very array CALCR writes, and records which
 * evaluation they came from (IV(NF1), drn2gb.f), updating that only for a
 * successful one. After a failed trial it still takes the array for the
 * accepted point's residuals -- when it then asks for the Jacobian there
 * (NF1 == NFGCAL) it saves the array into RD and builds its next step from it.
 * calcr_ had already overwritten it with the DBL_MAX vector, and that step was
 * NaN: V's B4 run went on to ERROR[60] with NF = 0 set (calcr nf=13 nbad=156,
 * calcj nf_in=12, then calcr with x[0] = -nan). PORT's contract is "simply set
 * NF to 0 and return": a failed call must leave the array as it was.
 *
 * THE LAST JACOBIAN OF A RUN. The guards decide before an evaluation and cannot
 * stop one in flight, and their reserve is sized for the run's mean evaluation;
 * a Jacobian can cost hundreds of those (PLANG 4.0.0: a cost 0.1-0.2 s, a cost
 * with its Jacobian 154-164 s), so one started a few seconds before <maxtime>
 * carried the run past it by its whole length -- nl2sol.dn2gb on AMIGO B2 187 s,
 * fides.gn on PLANG 4.0.0 141-160 s (S1, 2026-10-22). calcj_ does not start a
 * Jacobian when the time left is shorter than the last one took in this run
 * (ls_budget_deriv_refuse): a Jacobian of 0.5 s, then cheap residuals until
 * 0.3 s of a 2-s <maxtime> is left -- more than the guard's reserve, less than
 * a Jacobian -- and calcj_ must stop NL2SOL without calling the objective. A new
 * run has timed none yet and is not refused (budget_global_reset).
 *
 *   test_nl2sol_nf      (built by the block: -I<dir with calcr_calcj.inc>)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <time.h>
#include <unistd.h>
#include <structure_paralleltestbed.h>
#include <evaluationinterface.h>
#include <ls_budget.h>
#include "sampling_space.h"
#include "anytime.h"
#include "ls_gn.h"

/* ls_budget.c asks how many ranks evaluate; output.c owns the banner. */
int evaluating_processes(experiment_total *exp) { (void) exp; return 1; }
void printtranslationmassage(void) { }

/* What localsolvers.c defines around the two functions it hands NL2SOL. */
#define LS_T_SAFETY 3.0
static long    s_ls_evalmax = 0;
static double *s_ls_best_x  = NULL;
static double  s_ls_best_f  = 0.0;
static int     s_ls_best_ok = 0;
static int     s_ls_p       = 0;
static long    s_ls_trace_i = 0;
static int     s_ls_trace   = 0;
static double *s_ls_bestc_x  = NULL;
static double  s_ls_bestc_f  = 0.0;
static int     s_ls_bestc_ok = 0;
static int     s_ls_sample_conv = GN_NONE;

/* The evaluation mode calcr_/calcj_ ask for: residuals, or the Jacobian. */
static int g_res = 0, g_jac = 0;
void setcomputeopt_(void *exp_, int cosf, int res, int jac, int hess, int gr)
{
    (void) exp_; (void) cosf; (void) hess; (void) gr;
    g_res = res;
    g_jac = jac;
}

#include "calcr_calcj.inc"

#define NRES 4
#define NPAR 3

static int checks = 0, failures = 0;
#define CHECK(cond, ...)                                                      \
    do {                                                                      \
        checks++;                                                             \
        if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } \
    } while (0)

/* The scripted objective: what the next residual vector and Jacobian hold. */
static double g_rbad = 0.0;   /* 0: an evaluable vector; else every residual this (DBL_MAX: AMIGO's failure) */
static long   g_sleep_r_us = 0, g_sleep_j_us = 0;   /* what a residual vector and a Jacobian cost */
static long   g_ncalls_j = 0;                       /* objective calls in Jacobian mode */
static long   g_ncalls_r = 0;                       /* objective calls in residual mode */
static int    g_rnan = -1;    /* a residual that is NaN, -1 none */
static int    g_jbad = -1;    /* a Jacobian cell that is g_jval, -1 none */
static double g_jval = 0.0;
static double g_rscale = 1.0; /* every residual times this */
static double g_value = 1.0;  /* the cost the objective reports */

static void *objective(double *x, void *data)
{
    output_function *r = (output_function *) calloc(1, sizeof *r);
    int k;
    (void) x; (void) data;
    r->value = g_value;
    if (g_jac) g_ncalls_j++;
    if (g_res) g_ncalls_r++;
    if (g_jac && g_sleep_j_us > 0) usleep((useconds_t) g_sleep_j_us);
    if (g_res && g_sleep_r_us > 0) usleep((useconds_t) g_sleep_r_us);
    if (g_res) {
        r->size_r = NRES;
        r->R = (double *) malloc(NRES * sizeof(double));
        for (k = 0; k < NRES; k++) r->R[k] = (g_rbad != 0.0) ? g_rbad : g_rscale * 0.25 * (k + 1);
        if (g_rnan >= 0) r->R[g_rnan] = NAN;
    }
    if (g_jac) {
        r->size_j = NRES * NPAR;
        r->J = (double *) malloc(NRES * NPAR * sizeof(double));
        for (k = 0; k < NRES * NPAR; k++) r->J[k] = 1.0 + k;
        if (g_jbad >= 0) r->J[g_jbad] = g_jval;
    }
    return r;
}

static experiment_total g_exp;
static experiment_method_ScatterSearch g_method;
static local_options g_lopt;
static double g_lb[NPAR] = { 0.1, 0.1, 0.1 }, g_ub[NPAR] = { 10.0, 10.0, 10.0 };

static int call_r(double *x, double *r, int nf_in)
{
    int n = NRES, p = NPAR, nf = nf_in, lty = 0, stop = 0, np = 1;
    double ty[1] = { 0.0 };
    calcr_(&n, &p, x, &nf, r, &lty, ty, &g_exp, &stop, &np, objective);
    return stop ? -1 : nf;
}

static int call_j(double *x, double *dr, int nf_in)
{
    int n = NRES, p = NPAR, nf = nf_in, lty = 0, stop = 0, np = 1;
    double ty[1] = { 0.0 };
    calcj_(&n, &p, x, &nf, dr, &lty, ty, &g_exp, &stop, &np, objective);
    return stop ? -1 : nf;
}

int main(void)
{
    double x[NPAR] = { 1.0, 2.0, 3.0 }, r[NRES], dr[NRES * NPAR], best[NPAR];
    int nf;

    memset(&g_exp, 0, sizeof g_exp);
    memset(&g_method, 0, sizeof g_method);
    memset(&g_lopt, 0, sizeof g_lopt);
    g_lopt.evalmax = 1000;
    g_method.loptions = &g_lopt;
    g_method.eSSversion = "ScatterSearch";
    g_exp.methodScatterSearch = &g_method;
    g_exp.test.bench.dim = NPAR;
    g_exp.test.bench.min_dom = g_lb;
    g_exp.test.bench.max_dom = g_ub;
    g_exp.test.maxtime = 0.0;                 /* no time budget: the guard never stops it */
    g_exp.execution.NPROC = 1;
    g_exp.execution.idp = 1;                  /* the sampling setup is silent off rank 0 */
    hpcopt_setup_sampling_space(&g_exp);      /* natural variant: E is the identity */
    budget_global_reset();
    ls_budget_reset(0);
    unsetenv("HPCOPT_CHECK_BOX");
    hpcopt_box_check_refresh();
    s_ls_p = NPAR;
    s_ls_best_x = best;

    /* An evaluable residual vector: a value, NF untouched, the best point kept. */
    nf = call_r(x, r, 7);
    CHECK(nf == 7, "an evaluable residual vector leaves NF at 7 (it is %d)", nf);
    CHECK(r[0] == 0.25 && r[NRES - 1] == 0.25 * NRES, "and is handed to NL2SOL as it came");
    CHECK(s_ls_best_ok == 1 && s_ls_best_f == 0.25 * 0.25 * (1 + 4 + 9 + 16),
          "and its point becomes the best seen (||R||^2 %.6g)", s_ls_best_f);

    /* The vector AMIGO hands back when the integration fails at a trial point. */
    g_rbad = DBL_MAX;
    x[0] = 1.5;
    {
        double keep[NRES];
        memcpy(keep, r, sizeof keep);
        nf = call_r(x, r, 8);
        CHECK(memcmp(keep, r, sizeof keep) == 0,
              "and NL2SOL's residual array is left as it was: it still holds the residuals of the "
              "point NL2SOL accepted (r[0] = %.17g)", r[0]);
    }
    CHECK(nf == 0, "a residual vector of DBL_MAX (AMIGO's failed integration) is NF = 0, "
                   "NL2SOL's 'cannot be computed here' (it is %d)", nf);
    CHECK(best[0] == 1.0, "and its point is not taken for the best one");
    g_rbad = 0.0;

    g_rnan = 2;
    {
        double keep[NRES];
        memcpy(keep, r, sizeof keep);
        nf = call_r(x, r, 9);
        CHECK(memcmp(keep, r, sizeof keep) == 0, "a NaN residual leaves the array as it was too");
    }
    CHECK(nf == 0, "one NaN residual is NF = 0 too (it is %d)", nf);
    g_rnan = -1;

    nf = call_r(x, r, 10);
    CHECK(nf == 10, "and the next evaluable vector is a value again (NF %d)", nf);

    /* A TRIAL POINT THAT IS NOT A POINT (finding A of the NIST verification,
       2026-10-23). From a Jacobian whose columns sit at the bottom of the
       double range -- a Gaussian term of gauss1-3 underflowed -- NL2SOL's
       Levenberg-Marquardt step is NaN in every coordinate (DL7SVN divides by a
       diagonal entry near 1e-305). calcr_ handed that point to the objective,
       the NIST port answered "not evaluable", and NL2SOL proposed NaN again
       until the budget ended the search: ~200 evaluations of nothing. Such a
       point is neither evaluated nor counted, and NL2SOL is stopped at once
       (NL2SOL_pe then returns the best point the search evaluated). */
    {
        double xnan[NPAR] = { NAN, NAN, NAN }, xinf[NPAR] = { 1.0, INFINITY, 3.0 };
        double keep[NRES], keepb[NPAR], keepf = s_ls_best_f;
        long calls_r = g_ncalls_r, calls_j = g_ncalls_j, evals = g_exp.execution.inner_ls_evals;
        memcpy(keep, r, sizeof keep);
        memcpy(keepb, best, sizeof keepb);
        nf = call_r(xnan, r, 15);
        CHECK(nf == -1, "a trial point that is NaN in every coordinate stops NL2SOL (calcr_ gave NF %d, "
                        "no stop)", nf);
        CHECK(g_ncalls_r == calls_r && g_exp.execution.inner_ls_evals == evals,
              "and is neither evaluated nor counted (objective calls %ld -> %ld, evaluations %ld -> %ld)",
              calls_r, g_ncalls_r, evals, g_exp.execution.inner_ls_evals);
        CHECK(memcmp(keep, r, sizeof keep) == 0 && memcmp(keepb, best, sizeof keepb) == 0 &&
              s_ls_best_f == keepf, "and leaves the residual array and the best point as they were");
        nf = call_r(xinf, r, 16);
        CHECK(nf == -1 && g_ncalls_r == calls_r, "one infinite coordinate is not a point either (NF %d)", nf);
        nf = call_j(xnan, dr, 17);
        CHECK(nf == -1 && g_ncalls_j == calls_j && g_exp.execution.inner_ls_evals == evals,
              "and no Jacobian is taken at one (NF %d, objective calls in Jacobian mode %ld -> %ld)",
              nf, calls_j, g_ncalls_j);
        nf = call_r(x, r, 18);
        CHECK(nf == 18 && g_ncalls_r == calls_r + 1, "while a finite point is evaluated as before (NF %d)", nf);
    }

    /* The Jacobian: evaluable, then a cell that is not a number. */
    nf = call_j(x, dr, 3);
    CHECK(nf == 3, "an evaluable Jacobian leaves NF at 3 (it is %d)", nf);
    CHECK(dr[0] == 1.0 && dr[NRES * NPAR - 1] == (double) (NRES * NPAR), "and is handed on as it came");

    g_jbad = 5; g_jval = NAN;
    {
        double keep[NRES * NPAR];
        memcpy(keep, dr, sizeof keep);
        nf = call_j(x, dr, 4);
        CHECK(memcmp(keep, dr, sizeof keep) == 0, "a failed Jacobian leaves NL2SOL's array as it was");
    }
    CHECK(nf == 0, "a Jacobian with a NaN cell is NF = 0 (it is %d)", nf);
    g_jval = DBL_MAX;
    nf = call_j(x, dr, 5);
    CHECK(nf == 0, "a Jacobian with a DBL_MAX cell is NF = 0 (it is %d)", nf);
    g_jval = -INFINITY;
    nf = call_j(x, dr, 6);
    CHECK(nf == 0, "a Jacobian with an infinite cell is NF = 0 (it is %d)", nf);
    g_jbad = -1;

    /* The last Jacobian of a run (see the header). */
    {
        struct timespec ts;
        double left = 0.0, end;
        long before;
        g_exp.test.maxtime = 2.0;
        budget_global_reset();                /* a new run: no derivative evaluation timed yet */
        ls_budget_mark_start(&g_exp);
        ls_budget_reset(0);
        g_sleep_j_us = 500000;
        g_sleep_r_us = 10000;
        nf = call_j(x, dr, 11);
        CHECK(nf == 11, "the first Jacobian of a run is made: there is nothing to go by (nf %d)", nf);
        do {
            nf = call_r(x, r, 12);
            clock_gettime(CLOCK_MONOTONIC, &ts);
            left = g_exp.test.maxtime - ((double) ts.tv_sec + 1.0e-9 * (double) ts.tv_nsec - g_exp.execution.initTIME);
        } while (nf == 12 && left > 0.3);
        CHECK(nf == 12, "cheap residuals are evaluated until 0.3 s is left (stopped with %.3f s left)", left);
        before = g_ncalls_j;
        nf = call_j(x, dr, 13);
        clock_gettime(CLOCK_MONOTONIC, &ts);
        end = (double) ts.tv_sec + 1.0e-9 * (double) ts.tv_nsec - g_exp.execution.initTIME;
        CHECK(nf == -1 && g_ncalls_j == before,
              "with %.3f s left and the last Jacobian 0.5 s long, calcj_ starts no Jacobian: it stops NL2SOL "
              "(nf %d, objective calls in Jacobian mode %ld -> %ld)", left, nf, before, g_ncalls_j);
        CHECK(end < g_exp.test.maxtime, "and the run is still inside its <maxtime> (%.3f s of %.1f)", end,
              g_exp.test.maxtime);
        budget_global_reset();                /* the next run: the Jacobian's length is forgotten */
        ls_budget_reset(0);
        before = g_ncalls_j;
        g_sleep_j_us = 0;
        nf = call_j(x, dr, 14);
        CHECK(nf == 14 && g_ncalls_j == before + 1,
              "a new run has timed no Jacobian yet, and its first one is made (nf %d)", nf);
        g_sleep_r_us = 0;
        g_exp.test.maxtime = 0.0;
    }

    /* THE BEST POINTS, AND THE VERDICT AT NL2SOL'S OWN EVALUATIONS. calcr_
       keeps two best points of a search: by ||R||^2 -- the cost's own order
       wherever the class's convention holds (SSQ, HALF_SSQ with a constant
       offset, NORM), what NL2SOL_pe returns when the budget cuts a search, and
       there it must stay exactly what it was -- and by the cost, res->value,
       which NL2SOL_pe returns instead where the convention is found broken
       (ls_gn_offset_broken; PEtab_PL_v4_0_0, whose cost carries
       0.5 sum(log(2 pi sigma^2)) of estimated noise parameters). Where the
       residual-mode value is the cost (HALF_SSQ, NORM: s_ls_sample_conv, set by
       NL2SOL_pe in a one-process run) calcr_ also samples the convention at
       every evaluation while the verdict is open, so a broken one is seen
       within the first search; those samples never CLOSE the verdict (the
       points of one search are too close to tell a constant offset from a
       term of x), only the start points of the searches do.
       Point A: ||R||^2 1.875, cost 10; point B: ||R||^2 7.5, cost -5; point
       C: residuals but a cost that is not a number. */
    {
        double xa[NPAR] = { 1.0, 1.0, 1.0 }, xb[NPAR] = { 2.0, 2.0, 2.0 }, xc[NPAR] = { 3.0, 3.0, 3.0 };
        double xd[NPAR] = { 4.0, 4.0, 4.0 }, bestc[NPAR];
        const double ssq_a = 0.0625 * (1 + 4 + 9 + 16);
        int k;

        s_ls_bestc_x = bestc;

        /* no sampling (SSQ, or more than one process): nothing is decided here */
        ls_gn_offset_reset();
        s_ls_sample_conv = GN_NONE;
        s_ls_best_ok = 0; s_ls_bestc_ok = 0;
        g_rscale = 1.0; g_value = 10.0; nf = call_r(xa, r, 20);
        g_rscale = 2.0; g_value = -5.0; nf = call_r(xb, r, 21);
        CHECK(s_ls_best_ok == 1 && memcmp(best, xa, sizeof xa) == 0 && s_ls_best_f == ssq_a,
              "the best point by ||R||^2 is the one with the smaller ||R||^2, as it was "
              "(best %g %g %g, key %.6g)", best[0], best[1], best[2], s_ls_best_f);
        CHECK(s_ls_bestc_ok == 1 && memcmp(bestc, xb, sizeof xb) == 0 && s_ls_bestc_f == -5.0,
              "and the best point by the cost, kept next to it, the one with the lower cost (key %.6g)",
              s_ls_bestc_f);
        CHECK(ls_gn_offset_broken() == 0 && ls_gn_offset_needed() == 1,
              "and with no class to sample calcr_ decides nothing about the convention");

        /* HALF_SSQ sampled: offsets cost - 0.5 ssq 9.0625 at A and -8.75 at B */
        ls_gn_offset_reset();
        s_ls_sample_conv = GN_HALF_SSQ;
        s_ls_best_ok = 0; s_ls_bestc_ok = 0;
        g_rscale = 1.0; g_value = 10.0; nf = call_r(xa, r, 22);
        CHECK(ls_gn_offset_broken() == 0, "one HALF_SSQ sample decides nothing");
        g_rscale = 2.0; g_value = -5.0; nf = call_r(xb, r, 23);
        CHECK(ls_gn_offset_broken() == 1,
              "the second evaluation of the search, whose offset differs, breaks HALF_SSQ there: the verdict "
              "comes within the first search, not at the start of the second");
        g_rscale = 0.5; g_value = NAN;  nf = call_r(xc, r, 24);
        CHECK(s_ls_bestc_ok == 1 && memcmp(bestc, xb, sizeof xb) == 0 && s_ls_bestc_f == -5.0,
              "the best point by the cost is the one with the lower COST, and a cost that is not a number is "
              "never the best (best %g %g %g, key %.6g)", bestc[0], bestc[1], bestc[2], s_ls_bestc_f);
        CHECK(s_ls_best_ok == 1 && memcmp(best, xc, sizeof xc) == 0,
              "while the one by ||R||^2 is still the smaller ||R||^2 (C), bit for bit as it was");
        CHECK(nf == 24, "and a point with residuals and no cost is still a residual vector for NL2SOL (NF %d)", nf);

        /* HALF_SSQ with a constant offset (fixed noise, PEtab v3): never broken,
           and five of nl2sol's points do not close the verdict -- three start
           points do */
        ls_gn_offset_reset();
        for (k = 0; k < 5; k++) {
            double xs[NPAR] = { 1.0 + k, 1.0, 1.0 };
            g_rscale = 1.0 + 0.5 * k;
            g_value = 0.5 * (g_rscale * g_rscale * ssq_a) + 7.0;
            nf = call_r(xs, r, 30 + k);
        }
        CHECK(ls_gn_offset_broken() == 0 && ls_gn_offset_needed() == 1,
              "a HALF_SSQ cost 0.5 ||R||^2 + 7 at five of nl2sol's points is not broken, and they leave the "
              "verdict open");
        {
            double ref = 0.0, got = 0.0;
            for (k = 0; k < LS_GN_OFFSET_SAMPLES; k++) {
                double s = 3.0 + k;
                ls_gn_offset_sample(GN_HALF_SSQ, 0.5 * s * s * ssq_a + 7.0, s * s * ssq_a, &ref, &got);
            }
        }
        CHECK(ls_gn_offset_broken() == 0 && ls_gn_offset_needed() == 0,
              "and %d start-point samples with the same offset close it", LS_GN_OFFSET_SAMPLES);
        /* and a search whose points move the offset by less than the tolerance
           -- dn2fb's finite differences, a coordinate the offset does not
           depend on -- cannot close the check before a far point breaks it */
        ls_gn_offset_reset();
        for (k = 0; k < 5; k++) {
            double xs[NPAR] = { 1.0, 1.0, 1.0 + 1e-7 * k };
            g_rscale = 1.0 + 1e-7 * k;
            g_value = 0.5 * (g_rscale * g_rscale * ssq_a) + 7.0;
            nf = call_r(xs, r, 40 + k);
        }
        g_rscale = 2.0; g_value = 0.5 * 4.0 * ssq_a + 9.0;   /* the offset 9, not 7 */
        nf = call_r(xd, r, 45);
        CHECK(ls_gn_offset_broken() == 1,
              "five points of one search with the same offset, then one whose offset differs: broken (calcr_'s "
              "samples did not close the check as holding)");

        /* NORM sampled: the cost ||R|| holds; a cost that is not ||R|| breaks it */
        ls_gn_offset_reset();
        s_ls_sample_conv = GN_NORM;
        g_rscale = 1.0; g_value = sqrt(ssq_a); nf = call_r(xa, r, 40);
        g_rscale = 2.0; g_value = 2.0 * sqrt(ssq_a); nf = call_r(xb, r, 41);
        CHECK(ls_gn_offset_broken() == 0, "a VEP cost ||R|| sampled at nl2sol's evaluations is not broken");
        g_rscale = 1.0; g_value = ssq_a; nf = call_r(xd, r, 42);
        CHECK(ls_gn_offset_broken() == 1, "and a cost that is sum(r^2), not ||R||, is");

        ls_gn_offset_reset();
        s_ls_sample_conv = GN_NONE;
        s_ls_bestc_x = NULL;
        g_rscale = 1.0; g_value = 1.0;
    }

    printf("%s: test_nl2sol_nf: %d checks, %d failed\n", failures ? "FAIL" : "ok  ", checks, failures);
    return failures ? 1 : 0;
}
