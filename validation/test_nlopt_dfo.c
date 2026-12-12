/* validation/test_nlopt_dfo.c -- block 1nd.
 *
 * THE DERIVATIVE-FREE NLopt SEARCHES (nlopt.SBPLX, nlopt.BOBYQA, nlopt.PRAXIS)
 * as the eSS local search runs them: callnlopt_ (src/method_module/localsolvers.c)
 * extracted VERBATIM with what it calls in that file -- fitnessfunction_nlopt, the
 * ls_box and nlopt_dfo blocks, ls_bound_check, nlopt_box_unscale (the two gradient
 * solvers' box units, which callnlopt_ and fitnessfunction_nlopt call) -- and
 * hpcopt_seed_for, linked with
 * the vendored NLopt 2.7.1, c-cmaes' boundary transformation, the evaluation
 * entry, the budget guard and the anytime record as shipped. The objective is
 * scripted and counts what it is given: points outside [lb, ub], NaN points, its
 * calls. Measured on the 27 NIST StRD problems from their two official start
 * points first (S2, 2026-10-21, runs/nist_base), then pinned here:
 *
 *   count    the evaluations the wrapper reports are the objective calls made,
 *            and <evalmax> bounds them. PRAXIS's count was nlopt_get_numevals,
 *            which counts trials NLopt refused at the bounds without calling the
 *            objective and misses the evaluation after each random step (42 of 54
 *            NIST searches).
 *   box      no point outside [lb, ub] reaches the objective: BOBYQA's
 *            rescaling left the box by an ulp (3 of 54 NIST searches ended on
 *            ERROR[60]).
 *   nan      no NaN point reaches the objective: PRAXIS's line search made NaN
 *            iterates of NLopt's HUGE_VAL for a trial outside the box (10 of 54
 *            NIST searches ended on ERROR[60], x = nan).
 *   failed   next to a region where the objective cannot be evaluated (NaN) the
 *            search goes on: DBL_MAX in BOBYQA's quadratic model ended it early.
 *   edge     PRAXIS from a start by the bounds, its optimum on them, reaches it:
 *            no trial of a search in R^m is refused, so none turns into a NaN.
 *   scale    PRAXIS on a box whose widths span twelve orders of magnitude: NLopt
 *            gave it one step, the smallest of the per-coordinate defaults.
 *   repeat   a seeded PRAXIS search repeats (its random steps used NLopt's
 *            clock-seeded generator).
 *   tiny     a cost whose whole range is below 1e-12 is searched: an absolute ftol
 *            of 1e-12 ended the search at once (PRAXIS on NIST lanczos2 at
 *            f = 2.5e-9 for a certified 2.2e-11).
 *   nearbound BOBYQA from a start next to a bound in one coordinate goes on past
 *            its initial interpolation: NLopt's absolute xtol, divided by that
 *            coordinate's step ratio, became a final trust radius above the first
 *            one (PLANG 4.0.0's searches ended after 2n+3 = 591 evaluations).
 *   log      with <log_search> 1 the search runs in the sampling space and the
 *            objective gets the natural image (E) of every point; the log variant
 *            refused the three (ERROR[67]) because the callback handed NLopt's
 *            iterate to the objective.
 *
 *   test_nlopt_dfo      (built by the block: -I<dir with the extracted .inc files>)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <limits.h>
#include <unistd.h>
#include <sys/wait.h>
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

/* What localsolvers.c defines above the extracted functions and they use. */
#define LS_T_SAFETY 3.0
void setcomputeopt_(void *exp_, int cosf, int res, int jac, int hess, int gr)
{
    (void) exp_; (void) cosf; (void) res; (void) jac; (void) hess; (void) gr;
}

#include "hpcopt_seed_for.inc"
#include "ls_bound_check.inc"
#include "ls_box.inc"
#include "nlopt_box_unscale.inc"
#include "fitnessfunction_nlopt.inc"
#include "nlopt_dfo.inc"
#include "callnlopt.inc"

static int checks = 0, failures = 0;
#define CHECK(cond, ...)                                                      \
    do {                                                                      \
        checks++;                                                             \
        if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } \
        else { printf("ok  : "); printf(__VA_ARGS__); printf("\n"); }         \
    } while (0)

static const char *ALG[3] = { "SBPLX", "BOBYQA", "PRAXIS" };

/* ---- the scripted objective ------------------------------------------------ */
#define NMAX 8
static int    g_n = 0;
static double g_lb[NMAX], g_ub[NMAX], g_c[NMAX], g_wt[NMAX];
static long   g_calls = 0, g_outside = 0, g_nan = 0;
static int    g_fail_above = 0;          /* 1: NaN where x[0] > g_fail_x0 */
static double g_fail_x0 = 0.0;
static int    g_rotate = 0;              /* 1: an ill-conditioned rotated quadratic */
static int    g_square = 0;              /* 1: the square of the quadratic, a quartic */

/* sum of wt_i * ((x_i - c_i) / width_i)^2, or its 45-degree rotation in the first two */
static double quad(const double *x)
{
    double f = 0.0, t[NMAX];
    int i;
    for (i = 0; i < g_n; i++) {
        double w = g_ub[i] - g_lb[i];
        t[i] = (w > 0.0) ? (x[i] - g_c[i]) / w : 0.0;
    }
    if (g_rotate && g_n >= 2) {
        double a = (t[0] + t[1]) / sqrt(2.0), b = (t[0] - t[1]) / sqrt(2.0);
        t[0] = a; t[1] = b;
    }
    for (i = 0; i < g_n; i++) f += g_wt[i] * t[i] * t[i];
    return f;
}

static void *objective(double *x, void *data)
{
    output_function *r = (output_function *) calloc(1, sizeof *r);
    int i, nan = 0, out = 0;
    (void) data;
    g_calls++;
    for (i = 0; i < g_n; i++) {
        if (x[i] != x[i]) nan = 1;
        else if (!(x[i] >= g_lb[i] && x[i] <= g_ub[i])) out = 1;
    }
    g_nan += nan;
    g_outside += out;
    r->value = (g_fail_above && x[0] > g_fail_x0) ? NAN : (g_square ? quad(x) * quad(x) : quad(x));
    return r;
}

/* ---- the experiment callnlopt_ reads --------------------------------------- */
static experiment_total g_exp;
static experiment_method_ScatterSearch g_method;
static local_options g_lopt;

static void setup(int n, const double *lb, const double *ub, const double *c, const double *wt)
{
    int i;
    memset(&g_exp, 0, sizeof g_exp);
    memset(&g_method, 0, sizeof g_method);
    memset(&g_lopt, 0, sizeof g_lopt);
    g_lopt.iterprint = 0;
    g_lopt.solver = "nlopt";
    g_method.loptions = &g_lopt;
    g_method.eSSversion = "ScatterSearch";
    g_exp.methodScatterSearch = &g_method;
    g_exp.test.bench.dim = n;
    g_exp.test.seed_user = 20261021L;
    g_exp.test.maxtime = 0.0;
    g_n = n;
    memcpy(g_lb, lb, n * sizeof(double));
    memcpy(g_ub, ub, n * sizeof(double));
    memcpy(g_c, c, n * sizeof(double));
    for (i = 0; i < n; i++) g_wt[i] = (wt != NULL) ? wt[i] : 1.0;
    g_exp.test.bench.min_dom = g_lb;
    g_exp.test.bench.max_dom = g_ub;
    g_calls = g_outside = g_nan = 0;
    g_fail_above = 0;
    g_rotate = 0;
    g_square = 0;
    ls_budget_mark_start(&g_exp);
}

/* One search of algorithm id alg (0 SBPLX, 1 BOBYQA, 2 PRAXIS); returns the calls. */
static long search(int alg, double *x, double *f, long *neval, int maxevals)
{
    long iter = 0, calls0 = g_calls;
    double XL[NMAX], XU[NMAX];
    memcpy(XL, g_lb, g_n * sizeof(double));
    memcpy(XU, g_ub, g_n * sizeof(double));
    *f = 0.0;
    *neval = 0;
    callnlopt_(&g_exp, objective, x, f, neval, &maxevals, &iter, XU, XL, &alg);
    fflush(stdout);
    return g_calls - calls0;
}

/* The constrained optimum on the bounds, the start near the corners, with the
   bounds of NIST lanczos2's x[4] and boxbod's x[1] (where BOBYQA left the box). */
static const double B_LB[3] = { 0.15529016878999999, 0.054723748541999996, -1.0 };
static const double B_UB[3] = { 15.529016879, 5.4723748541999999, 1.0 };
static const double B_C[3]  = { -3.0, 7.0, 0.3 };     /* below lb[0], above ub[1], inside for x[2] */
static const double B_X0[3] = { 0.2, 5.3, 0.9 };

/* ---- the cases -------------------------------------------------------------- */

static void case_count(void)
{
    int alg;
    for (alg = 0; alg < 3; alg++) {
        double x[3], f, f0;
        long neval, calls;
        memcpy(x, B_X0, sizeof x);
        setup(3, B_LB, B_UB, B_C, NULL);
        f0 = quad(x);
        calls = search(alg, x, &f, &neval, 600);
        CHECK(neval == calls && g_exp.execution.inner_ls_evals == calls,
              "count %s: the evaluations reported (%ld, inner_ls_evals %ld) are the calls made (%ld)",
              ALG[alg], neval, g_exp.execution.inner_ls_evals, calls);
        CHECK(calls <= 600, "budget %s: %ld calls within <evalmax> 600", ALG[alg], calls);
        CHECK(f <= f0 && f == quad(x), "result %s: the value handed back (%.6g, start %.6g) is the cost of the point "
              "handed back and no worse than the start", ALG[alg], f, f0);
    }
}

static void case_never_worse(void)
{
    const double lb[2] = { -1, -1 }, ub[2] = { 1, 1 }, c[2] = { 0.3, -0.2 };
    int alg;
    for (alg = 0; alg < 3; alg++) {
        double x[2] = { 0.3, -0.2 }, f;
        long neval;
        setup(2, lb, ub, c, NULL);
        search(alg, x, &f, &neval, 200);
        CHECK(f == 0.0 && x[0] == 0.3 && x[1] == -0.2, "never worse %s: from the optimum the search hands the optimum "
              "back (f %.3g)", ALG[alg], f);
    }
}

/* BOBYQA's iterates on the bounds, in coordinates its rescaling changes (all but
   the first): ten 6-D boxes with bounds like NIST's, the optimum outside each
   on alternate sides. */
static void case_box(void)
{
    long outside = 0, nan = 0, calls = 0;
    int k, i;
    for (k = 0; k < 10; k++) {
        double lb[6], ub[6], c[6], x[6], f;
        long neval;
        for (i = 0; i < 6; i++) {
            lb[i] = 0.15529016878999999 * (1.0 + 0.37 * i + 0.113 * k);
            ub[i] = lb[i] * (10.0 + 3.7 * i);
            c[i]  = (i % 2) ? ub[i] * 1.5 : lb[i] * 0.5;
            x[i]  = lb[i] + (0.3 + 0.05 * k) * (ub[i] - lb[i]);
        }
        setup(6, lb, ub, c, NULL);
        calls += search(1, x, &f, &neval, 400);
        outside += g_outside;
        nan += g_nan;
    }
    CHECK(outside == 0 && nan == 0, "box BOBYQA: on ten boxes whose optimum is outside them, no point outside "
          "[lb, ub] (%ld) and no NaN (%ld) reached the objective in %ld calls", outside, nan, calls);
}

static void case_failed(void)
{
    /* NaN wherever x[0] > 0.6; the optimum (0.7, 0.4, 0.4, 0.4) is in that region,
       so the searches keep stepping into it, and the best evaluable value, 0.01,
       is on its edge. */
    const double lb[4] = { 0, 0, 0, 0 }, ub[4] = { 1, 1, 1, 1 }, c[4] = { 0.7, 0.4, 0.4, 0.4 };
    int alg;
    for (alg = 0; alg < 3; alg++) {
        double x[4] = { 0.3, 0.6, 0.2, 0.7 }, f, f0;
        long neval, calls;
        setup(4, lb, ub, c, NULL);
        g_fail_above = 1;
        g_fail_x0 = 0.6;
        f0 = quad(x);
        calls = search(alg, x, &f, &neval, 800);
        CHECK(isfinite(f) && f <= 0.1 && x[0] <= 0.6,
              "failed %s: next to a region it cannot evaluate the search goes on to an evaluated point within 0.1 "
              "of it (f %.6g, start %.6g, best evaluable 0.01, x[0] %.6g, %ld calls)", ALG[alg], f, f0, x[0], calls);
    }
}

/* PRAXIS from a start close to the bounds of [0, 1]^6, its optimum outside: its
   line searches cross a bound at once. */
static const double E_LB[6] = { 0, 0, 0, 0, 0, 0 }, E_UB[6] = { 1, 1, 1, 1, 1, 1 };
static const double E_C[6]  = { 1.3, -0.4, 0.5, 1.1, 0.2, -0.1 };
static const double E_X0[6] = { 0.999, 0.002, 0.5, 0.98, 0.3, 0.01 };

static void case_nan(void)
{
    double x6[6], f;
    long neval;
    int alg;
    for (alg = 0; alg < 3; alg++) {
        double x[3];
        memcpy(x, B_X0, sizeof x);
        setup(3, B_LB, B_UB, B_C, NULL);
        search(alg, x, &f, &neval, 600);
        CHECK(g_nan == 0 && g_outside == 0, "nan %s: no NaN point (%ld) and none outside the box (%ld) reached "
              "the objective", ALG[alg], g_nan, g_outside);
    }
    memcpy(x6, E_X0, sizeof x6);
    setup(6, E_LB, E_UB, E_C, NULL);
    search(2, x6, &f, &neval, 2000);
    CHECK(g_nan == 0 && g_outside == 0, "nan PRAXIS by the bounds: no NaN point (%ld) and none outside the box "
          "(%ld) reached the objective", g_nan, g_outside);
}

static void case_edge(void)
{
    /* The constrained optimum is the start clamped to the box, clamp(c) =
       (1, 0, 0.5, 1, 0.2, 0), with f* = 0.09 + 0.16 + 0.01 + 0.01 = 0.27. */
    double x6[6], f;
    long neval, calls;
    memcpy(x6, E_X0, sizeof x6);
    setup(6, E_LB, E_UB, E_C, NULL);
    calls = search(2, x6, &f, &neval, 2000);
    CHECK(f <= 0.27 * (1.0 + 1e-6), "edge PRAXIS: from a start by the bounds the search reaches the optimum on them "
          "(f %.10g, f* 0.27, %ld calls)", f, calls);
}

static void case_scale(void)
{
    /* Widths 1e-6 .. 1e6, the sphere in box units, the optimum inside. */
    const double lb[4] = { 0.0, 0.0, 0.0, 0.0 }, ub[4] = { 1e-6, 1e-2, 1e2, 1e6 };
    double c[4], x[4], f, f0;
    long neval;
    int i, alg;
    for (alg = 0; alg < 3; alg++) {
        for (i = 0; i < 4; i++) { c[i] = 0.37 * ub[i]; x[i] = 0.8 * ub[i]; }
        setup(4, lb, ub, c, NULL);
        f0 = quad(x);
        search(alg, x, &f, &neval, 2000);
        CHECK(f < 1e-6 * f0, "scale %s: the sphere in box units went from %.3g to %.3g (wanted < %.3g)",
              ALG[alg], f0, f, 1e-6 * f0);
    }
}

static void case_repeat(void)
{
    /* An ill-conditioned rotated quadratic; three child processes start from the
       parent's state, and report where the search left NLopt's generator too. */
    const double lb[4] = { -1, -1, -1, -1 }, ub[4] = { 1, 1, 1, 1 }, c[4] = { 0.2, -0.3, 0.1, 0.4 };
    const double wt[4] = { 1.0, 1e6, 1.0, 1e3 };
    double got[3][7];
    int k, i, same = 1, okrun = 1;
    for (k = 0; k < 3; k++) {
        int fd[2];
        pid_t pid;
        if (pipe(fd) != 0) { okrun = 0; break; }
        fflush(stdout);
        pid = fork();
        if (pid == 0) {
            double x[4] = { 0.9, 0.9, -0.9, -0.9 }, f, out[7];
            long neval, calls;
            close(fd[0]);
            setup(4, lb, ub, c, wt);
            g_rotate = 1;
            calls = search(2, x, &f, &neval, 1500);
            out[0] = (double) calls; out[1] = f;
            for (i = 0; i < 4; i++) out[2 + i] = x[i];
            /* where the search left NLopt's generator: the same seed, the same
               state -- whether or not this search took a random step */
            out[6] = nlopt_urand(0.0, 1.0);
            if (write(fd[1], out, sizeof out) != (ssize_t) sizeof out) _exit(2);
            _exit(0);
        }
        close(fd[1]);
        if (pid < 0 || read(fd[0], got[k], sizeof got[k]) != (ssize_t) sizeof got[k]) okrun = 0;
        close(fd[0]);
        if (pid > 0) waitpid(pid, NULL, 0);
    }
    for (k = 1; okrun && k < 3; k++)
        if (memcmp(got[k], got[0], sizeof got[0]) != 0) same = 0;
    CHECK(okrun && same, "repeat PRAXIS: three runs of the same seeded search give the same search, bit for bit "
          "(calls %.0f %.0f %.0f, f %.6g %.6g %.6g)", okrun ? got[0][0] : -1.0, okrun ? got[1][0] : -1.0,
          okrun ? got[2][0] : -1.0, okrun ? got[0][1] : -1.0, okrun ? got[1][1] : -1.0, okrun ? got[2][1] : -1.0);
}

static void case_tiny(void)
{
    /* The sphere of case_scale times 1e-14: a cost whose whole range is below
       1e-12. NLopt's absolute ftol of 1e-12 (a step that changes f by less ends
       the search) ended every search at its first iteration. On NIST lanczos2
       and lanczos3, whose certified SSRs are 2.2e-11 and 1.6e-8, PRAXIS stopped
       with result 3 (FTOL_REACHED) at f = 2.5e-9 / 2.0e-9 and 3.2e-7 / 2.0e-8
       from the two start points (LRE -2.0, -2.0, -1.3, 0.6); with the relative
       ftol alone it reaches LRE 5.1, 10.0, 9.8 and 3.4. A tolerance that ends a
       search has to be relative to the cost: nothing else in these searches
       depends on the cost's scale. */
    const double lb[4] = { 0.0, 0.0, 0.0, 0.0 }, ub[4] = { 1e-6, 1e-2, 1e2, 1e6 };
    const double wt[4] = { 1e-14, 1e-14, 1e-14, 1e-14 };
    double c[4], x[4], f, f0;
    long neval;
    int i, alg;
    for (alg = 0; alg < 3; alg++) {
        for (i = 0; i < 4; i++) { c[i] = 0.37 * ub[i]; x[i] = 0.8 * ub[i]; }
        setup(4, lb, ub, c, wt);
        f0 = quad(x);
        search(alg, x, &f, &neval, 2000);
        CHECK(f < 1e-6 * f0, "tiny %s: a cost of scale 1e-14 went from %.3g to %.3g (wanted < %.3g)",
              ALG[alg], f0, f, 1e-6 * f0);
    }
}

static void case_nearbound(void)
{
    /* BOBYQA from a start 8.9e-16 below the upper bound of its second coordinate,
       where the optimum of that coordinate also is, on the square of the sphere:
       a quartic, so that BOBYQA's first quadratic model is not exact and a search
       that stops after it stops short (on the sphere itself that first model step
       lands on the optimum). NLopt gives each coordinate a
       default step of a quarter of its box, or 0.75 of the distance to the nearer
       bound when that is less (nlopt_set_default_initial_step); BOBYQA rescales
       the coordinates so the steps are equal, s_j = dx_j / dx_0
       (nlopt_compute_rescaling), and stops when its trust radius falls to
       rhoend = max(xtol_rel * rhobeg, max_j xtol_abs / s_j) (bobyqa.c:3125). Here
       s_1 = 2.7e-15, so the absolute xtol of 1e-10 made rhoend 3.7e4 against a
       rhobeg of 0.25: BOBYQA returned after its 2n+1 initial interpolation points.
       On PLANG 4.0.0 in natural coordinates, where three coordinates have a
       -1e24 sentinel lower bound and an upper bound of a few units below zero
       (a start a unit or so inside such a box is ~1e-24 box widths from its
       upper bound), both BOBYQA local searches of
       S2's 600 s runs ended after 591 = 2*294 + 3 evaluations, result 1 and 4. */
    const double lb[4] = { 0.0, 0.0, 0.0, 0.0 }, ub[4] = { 1.0, 1.0, 1.0, 1.0 };
    double c[4], x[4], f0, f;
    long neval, calls;
    int i;
    for (i = 0; i < 4; i++) { c[i] = 0.37; x[i] = 0.8; }
    c[1] = x[1] = 1.0 - 0x1p-50;
    setup(4, lb, ub, c, NULL);
    g_square = 1;
    f0 = quad(x) * quad(x);
    calls = search(1, x, &f, &neval, 2000);
    CHECK(calls > 3 * (2 * 4 + 3), "nearbound BOBYQA: the search went on well past its initial interpolation "
          "(%ld calls; 2n+3 = 11)", calls);
    CHECK(f < 1e-6 * f0, "nearbound BOBYQA: from a start next to a bound in one coordinate the quartic went from "
          "%.3g to %.3g (wanted < %.3g)", f0, f, 1e-6 * f0);
    CHECK(g_outside == 0, "nearbound BOBYQA: no objective call outside [lb, ub] (%ld)", g_outside);
}

static void case_log(void)
{
    /* <log_search> 1: each search runs in the sampling space's coordinates (here
       y = log x on [10, 1000]^3, whose box [2.30, 6.91]^3 lies outside [10, 1000])
       and the objective must get E(y). In a child per solver, with
       HPCOPT_CHECK_BOX=1: a y reaching the objective ends it with ERROR[60]. */
    int alg;
    for (alg = 0; alg < 3; alg++) {
        pid_t pid;
        int status = -1;
        fflush(stdout);
        pid = fork();
        if (pid == 0) {
            const double lb[3] = { 10, 10, 10 }, ub[3] = { 1000, 1000, 1000 }, c[3] = { 30, 200, 600 };
            const double x800[3] = { 800, 800, 800 };
            const int want[3] = { 1, 1, 1 };
            double y[3], f, XL[3], XU[3];
            long neval = 0, iter = 0;
            int maxevals = 600, i, a = alg;
            hpcopt_sampling_space *s;
            setenv("HPCOPT_CHECK_BOX", "1", 1);
            hpcopt_box_check_refresh();
            setup(3, lb, ub, c, NULL);
            s = hpcopt_sampling_build(3, lb, ub, want);
            if (s == NULL) _exit(20);
            s->search_log = 1;
            g_exp.test.bench.sampling = s;
            for (i = 0; i < 3; i++) { XL[i] = s->a[i]; XU[i] = s->b[i]; y[i] = log(800.0); }
            callnlopt_(&g_exp, objective, y, &f, &neval, &maxevals, &iter, XU, XL, &a);
            if (g_outside || g_nan) _exit(21);            /* a point outside [10, 1000] reached the objective */
            for (i = 0; i < 3; i++) if (!(y[i] >= XL[i] && y[i] <= XU[i])) _exit(22);   /* not a method point */
            if (!(f < quad(x800))) _exit(23);
            _exit(0);
        }
        if (pid > 0) waitpid(pid, &status, 0);
        CHECK(pid > 0 && WIFEXITED(status) && WEXITSTATUS(status) == 0,
              "log %s: with <log_search> 1 the objective gets natural points and the search hands back a better "
              "point of the sampling space (child %s %d; 60 = ERROR[60], a point of the method's space reached the "
              "objective; 21 outside, 22 result outside the method box, 23 no progress)", ALG[alg],
              (pid > 0 && WIFEXITED(status)) ? "exit" : "status",
              (pid > 0 && WIFEXITED(status)) ? WEXITSTATUS(status) : status);
    }
}

int main(void)
{
    unsetenv("HPCOPT_CHECK_BOX");   /* the objective counts what it is given; ERROR[60] would end the test */
    hpcopt_box_check_refresh();
    /* FIRST: before any search of this process lets NLopt seed its generator from
       the clock (nlopt_srand_time_default), which every child would inherit */
    case_repeat();
    case_count();
    case_never_worse();
    case_box();
    case_nan();
    case_failed();
    case_edge();
    case_scale();
    case_tiny();
    case_nearbound();
    case_log();
    printf("\n%s: %d checks, %d failed\n", failures ? "FAILED" : "PASSED", checks, failures);
    return failures ? 1 : 0;
}
