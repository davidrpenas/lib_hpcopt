/* validation/test_cmaes_ls.c -- block 1cm.
 *
 * CMA-ES AS A LOCAL SEARCH. callcmaes_ (src/method_module/localsolvers.c) is the
 * wrapper the eSS local search calls for <solver> cmaes. The suite block extracts
 * it VERBATIM -- the CMA-ES section of localsolvers.c, from the cmaes_initial_sigma
 * block to the end of callcmaes_, and ls_bound_check -- together with
 * hpcopt_seed_for from common_solver_operations.c; what it calls (c-cmaes and its
 * boundary transformation, the evaluation entry's box check and E, the budget
 * guard, the anytime record) is linked as shipped. The objective is scripted
 * here, so every case knows exactly what the search was given and what it gave
 * back.
 *
 *   box     a box whose widths span twelve orders of magnitude, the sphere in box
 *           units: c-cmaes was started with a per-coordinate step proportional to
 *           the width, i.e. a covariance whose condition number is the squared
 *           width ratio (1e24 here; 2.9e23 on AMIGO B2), and stopped at
 *           generation 0 on ConditionNumber (maximal condition 9.01e12) -- every
 *           local search one evaluation long (measurement T, 2026-10-20, B2).
 *   fixed   a coordinate whose bounds coincide: c-cmaes' boundary transformation
 *           ended the process (exit 1, "lower and upper bounds must be different").
 *   budget  the objective calls never exceed <evalmax>, and the count the wrapper
 *           reports is the number of calls made; the returned point is the best
 *           evaluated one, never worse than the start.
 *   files   nothing is written to the working directory: c-cmaes appended its
 *           parameters to ./actparcmaes.par at every cmaes_init and its warnings
 *           to ./errcmaes.err (and ended the process when that file could not be
 *           opened); a run writes only into its output directory.
 *   clock   25 ms evaluations and 0.15 s of <maxtime> left: the guard was asked
 *           once per generation and the search finished the generation it had
 *           begun, four evaluations past <maxtime> here (a whole generation, 21
 *           evaluations, of PLANG 4.0.0's); it must stop within one.
 *   repeat  the same seeded search in three processes is the same search: c-cmaes
 *           skipped eigendecompositions by CPU-time share, so which generations
 *           sampled a stale eigensystem depended on the machine's timing.
 *   tiny    the box search on the sphere times 1e-14: c-cmaes' TolFun and
 *           TolFunHist (1e-11, 1e-12) are absolute, and a cost whose whole range
 *           is below them stopped the search at its first generation -- on NIST
 *           lanczos2 at f = 1.9e-8 for a certified 2.2e-11.
 *   log     with <log_search> 1 the search runs in the sampling space and the
 *           objective gets the natural image (E) of every point; the log variant
 *           refused cmaes (ERROR[67]) because the wrapper handed its own iterate
 *           to the objective.
 *   boundchk  HPCOPT_BOUNDCHK=1 (ls_bound_check, the diagnostic callcmaes_ and
 *           callnlopt_ run on the start point they are handed) reports a start
 *           with a NaN coordinate: its test was x0 < XL || x0 > XU, which a NaN
 *           passes, where hpcopt_check_box's has always been !(lb <= x <= ub).
 *
 *   test_cmaes_ls      (built by the block: -I<dir with the extracted .inc files>)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <time.h>
#include <unistd.h>
#include <sys/wait.h>
#include <structure_paralleltestbed.h>
#include <evaluationinterface.h>
#include <ls_budget.h>
#include "sampling_space.h"
#include "anytime.h"
#include "cmaes_interface.h"
#include "boundary_transformation.h"

/* ls_budget.c asks how many ranks evaluate; output.c owns the banner. */
int evaluating_processes(experiment_total *exp) { (void) exp; return 1; }
void printtranslationmassage(void) { }

/* What localsolvers.c defines above the extracted section and the section uses. */
#define LS_T_SAFETY 3.0
static int s_ls_trace = 0;
void setcomputeopt_(void *exp_, int cosf, int res, int jac, int hess, int gr)
{
    (void) exp_; (void) cosf; (void) res; (void) jac; (void) hess; (void) gr;
}

#include "hpcopt_seed_for.inc"
#include "ls_bound_check.inc"
#include "ls_box.inc"
#include "cmaes_section.inc"

static int checks = 0, failures = 0;
#define CHECK(cond, ...)                                                      \
    do {                                                                      \
        checks++;                                                             \
        if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } \
        else { printf("ok  : "); printf(__VA_ARGS__); printf("\n"); }         \
    } while (0)

/* ---- the scripted objective ------------------------------------------------ */
#define NMAX 8
static int    g_n = 0;
static double g_lb[NMAX], g_ub[NMAX], g_c[NMAX];   /* the natural box and the optimum */
static long   g_calls = 0;
static int    g_outside = 0;                        /* calls with a point outside [lb, ub] */
static int    g_flat = 0;                           /* 1: a constant objective             */
static long   g_sleep_us = 0;                       /* the cost of one evaluation          */
static double g_scale = 1.0;                        /* the cost is g_scale * the sphere    */

static double sphere(const double *x)
{
    double f = 0.0;
    int i;
    for (i = 0; i < g_n; i++) {
        double w = g_ub[i] - g_lb[i], t = (w > 0.0) ? (x[i] - g_c[i]) / w : 0.0;
        f += t * t;
    }
    return f;
}

static void *objective(double *x, void *data)
{
    output_function *r = (output_function *) calloc(1, sizeof *r);
    int i;
    (void) data;
    g_calls++;
    if (g_sleep_us > 0) usleep((useconds_t) g_sleep_us);
    for (i = 0; i < g_n; i++)
        if (!(x[i] >= g_lb[i] && x[i] <= g_ub[i])) { g_outside++; break; }
    r->value = g_flat ? 1.0 : g_scale * sphere(x);
    return r;
}

/* The clock ls_budget.c reads in this (sequential) build. */
static double now_s(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double) ts.tv_sec + 1.0e-9 * (double) ts.tv_nsec;
}

/* ---- the experiment callcmaes_ reads -------------------------------------- */
static experiment_total g_exp;
static experiment_method_ScatterSearch g_method;
static local_options g_lopt;

static void setup(int n, const double *lb, const double *ub, const double *c)
{
    memset(&g_exp, 0, sizeof g_exp);
    memset(&g_method, 0, sizeof g_method);
    memset(&g_lopt, 0, sizeof g_lopt);
    g_lopt.iterprint = 0;
    g_lopt.solver = "cmaes";
    g_method.loptions = &g_lopt;
    g_method.eSSversion = "ScatterSearch";
    g_exp.methodScatterSearch = &g_method;
    g_exp.test.bench.dim = n;
    g_exp.test.seed_user = 20261021L;
    g_exp.test.maxtime = 0.0;                    /* no time budget unless a case sets one */
    g_n = n;
    memcpy(g_lb, lb, n * sizeof(double));
    memcpy(g_ub, ub, n * sizeof(double));
    memcpy(g_c, c, n * sizeof(double));
    /* the box the checker holds the objective's points to (no sampling space: the natural box) */
    g_exp.test.bench.min_dom = g_lb;
    g_exp.test.bench.max_dom = g_ub;
    g_calls = 0;
    g_outside = 0;
    g_flat = 0;
    g_sleep_us = 0;
    g_scale = 1.0;
    ls_budget_mark_start(&g_exp);
}

/* One search: x is the start in, the result out; returns the calls it made. */
static long search(double *x, double *f, long *neval, int maxevals)
{
    long iter = 0, calls0 = g_calls;
    double XL[NMAX], XU[NMAX];
    memcpy(XL, g_lb, g_n * sizeof(double));
    memcpy(XU, g_ub, g_n * sizeof(double));
    *f = 0.0;
    callcmaes_(&g_exp, objective, x, f, neval, &maxevals, &iter, XU, XL);
    fflush(stdout);
    return g_calls - calls0;
}

/* ---- the cases -------------------------------------------------------------- */

static void case_box(void)
{
    /* Widths 1e-6 .. 1e6: the squared ratio is 1e24, far past c-cmaes' 9.01e12. */
    const double lb[4] = { 0.0, 0.0, 0.0, 0.0 }, ub[4] = { 1e-6, 1e-2, 1e2, 1e6 };
    double c[4], x[4], f0, f;
    long neval = 0, calls;
    int i;
    for (i = 0; i < 4; i++) { c[i] = 0.37 * ub[i]; }
    setup(4, lb, ub, c);
    for (i = 0; i < 4; i++) x[i] = 0.8 * ub[i];
    f0 = sphere(x);
    calls = search(x, &f, &neval, 1000);
    CHECK(calls > 100, "box: the search ran past its start (%ld objective calls; one is the start alone)", calls);
    CHECK(f < 1e-4 * f0, "box: the sphere in box units went from %.3g to %.3g (wanted < %.3g)", f0, f, 1e-4 * f0);
    CHECK(calls <= 1000, "box: %ld objective calls within <evalmax> 1000", calls);
    CHECK(neval == calls && g_exp.execution.inner_ls_evals == calls,
          "box: the evaluations reported (%ld, inner_ls_evals %ld) are the calls made (%ld)",
          neval, g_exp.execution.inner_ls_evals, calls);
    CHECK(f == sphere(x), "box: the value handed back is the cost of the point handed back");
    CHECK(g_outside == 0, "box: no objective call outside [lb, ub] (%d)", g_outside);
}

static void case_fixed(void)
{
    /* x[1] has lb == ub. Run in a child: before the fix c-cmaes exited the process. */
    pid_t pid;
    int status = -1;
    fflush(stdout);
    pid = fork();
    if (pid == 0) {
        const double lb[3] = { 0.0, 2.0, -1.0 }, ub[3] = { 1.0, 2.0, 1.0 }, c[3] = { 0.25, 2.0, 0.5 };
        double x[3] = { 0.9, 2.0, -0.8 }, f0, f;
        long neval = 0, calls;
        setup(3, lb, ub, c);
        f0 = sphere(x);
        calls = search(x, &f, &neval, 600);
        if (!(x[1] == 2.0)) _exit(11);           /* the fixed coordinate moved */
        if (!(f < 1e-3 * f0)) _exit(12);         /* the free ones did not */
        if (calls > 600 || g_outside) _exit(13);
        _exit(0);
    }
    if (pid > 0) waitpid(pid, &status, 0);
    CHECK(pid > 0 && WIFEXITED(status) && WEXITSTATUS(status) == 0,
          "fixed: a coordinate with lb == ub is held at its value and the others are searched "
          "(child %s %d; 1 = c-cmaes ended the process, 11 moved, 12 no progress, 13 budget/box)",
          (pid > 0 && WIFEXITED(status)) ? "exit" : "status", (pid > 0 && WIFEXITED(status)) ? WEXITSTATUS(status) : status);
}

static void case_never_worse(void)
{
    /* A search that cannot improve (the start is the optimum) returns its start. */
    const double lb[2] = { -1.0, -1.0 }, ub[2] = { 1.0, 1.0 }, c[2] = { 0.3, -0.2 };
    double x[2] = { 0.3, -0.2 }, f;
    long neval = 0;
    setup(2, lb, ub, c);
    search(x, &f, &neval, 200);
    CHECK(f == 0.0 && x[0] == 0.3 && x[1] == -0.2, "never worse: from the optimum the search hands the optimum back "
          "(f %.3g, x %.17g %.17g)", f, x[0], x[1]);
}

/* Nothing in the working directory. The block runs this test in an empty one; a
   run's working directory is not its output directory, and two runs started in
   the same one would write into the same files. */
static int cwd_entries(char *names, size_t len)
{
    FILE *p = popen("ls -A", "r");
    int n = 0;
    size_t used = 0;
    char line[256];
    names[0] = '\0';
    if (p == NULL) return -1;
    while (fgets(line, sizeof line, p) != NULL) {
        line[strcspn(line, "\n")] = '\0';
        n++;
        used += (size_t) snprintf(names + used, used < len ? len - used : 0, "%s ", line);
    }
    pclose(p);
    return n;
}

static void case_files(void)
{
    /* A constant objective: every population's best equals its median, which
       c-cmaes answers by raising sigma and saying so ("sigma increased due to
       equal function values"); it used to say it in ./errcmaes.err, and every
       cmaes_init appended its parameters to ./actparcmaes.par. */
    const double lb[3] = { 0.0, 0.0, 0.0 }, ub[3] = { 1.0, 1.0, 1.0 }, c[3] = { 0.5, 0.5, 0.5 };
    double x[3] = { 0.2, 0.4, 0.6 }, f;
    long neval = 0;
    char names[1024];
    int n;
    setup(3, lb, ub, c);
    g_flat = 1;
    search(x, &f, &neval, 300);
    g_flat = 0;
    n = cwd_entries(names, sizeof names);
    CHECK(n == 0, "files: the searches left nothing in the working directory (%d entr%s: %s)",
          n, n == 1 ? "y" : "ies", n > 0 ? names : "-");
}

static void case_clock(void)
{
    /* 25 ms evaluations, lambda 9 (n = 6): a generation is 0.225 s. The run's
       clock has 0.15 s of <maxtime> 1 s left when the search starts. The guard
       was asked once per generation, so the search finished the generation it
       had started -- four evaluations past <maxtime> here, a whole generation
       of PEtab's (lambda 21 at dim 294) in general. A search must end within
       one evaluation of <maxtime>. */
    const double lb[6] = { 0, 0, 0, 0, 0, 0 }, ub[6] = { 1, 1, 1, 1, 1, 1 };
    const double c[6] = { 0.3, 0.3, 0.3, 0.3, 0.3, 0.3 };
    double x[6] = { 0.7, 0.7, 0.7, 0.7, 0.7, 0.7 }, f, over;
    long neval = 0, calls;
    setup(6, lb, ub, c);
    g_sleep_us = 25000;
    g_exp.test.maxtime = 1.0;
    g_exp.execution.initTIME -= 0.85;
    calls = search(x, &f, &neval, 1000);
    over = now_s() - (g_exp.execution.initTIME + g_exp.test.maxtime);
    CHECK(over <= 0.035, "clock: the search ended %.3f s after <maxtime> with 25 ms evaluations (at most one, plus "
          "10 ms; %ld calls)", over, calls);
    CHECK(neval == calls, "clock: the evaluations reported (%ld) are the calls made (%ld)", neval, calls);
    g_sleep_us = 0;
}

static void case_repeat(void)
{
    /* The same search three times: each child process starts from the parent's
       state, so its first search draws the same seed. c-cmaes skipped an
       eigendecomposition whenever those had taken more than 20 % of the CPU
       time so far (cmaes.c, updateCmode.maxtime 0.20): on a cheap objective
       WHICH generations sampled from a stale eigensystem depended on the
       machine's timing, and a seeded search did not repeat -- 993, 969 and 961
       evaluations for the same seeded box search in three runs of this test. */
    const double lb[4] = { 0.0, 0.0, 0.0, 0.0 }, ub[4] = { 1e-6, 1e-2, 1e2, 1e6 };
    double c[4], got[3][6];
    int k, i, same = 1, okrun = 1;
    for (i = 0; i < 4; i++) c[i] = 0.37 * ub[i];
    for (k = 0; k < 3; k++) {
        int fd[2];
        pid_t pid;
        if (pipe(fd) != 0) { okrun = 0; break; }
        fflush(stdout);
        pid = fork();
        if (pid == 0) {
            double x[4], f, out[6];
            long neval = 0, calls;
            close(fd[0]);
            setup(4, lb, ub, c);
            for (i = 0; i < 4; i++) x[i] = 0.8 * ub[i];
            calls = search(x, &f, &neval, 1000);
            out[0] = (double) calls; out[1] = f;
            for (i = 0; i < 4; i++) out[2 + i] = x[i];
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
    CHECK(okrun && same, "repeat: three runs of the same seeded search give the same search, bit for bit "
          "(calls %.0f %.0f %.0f)", okrun ? got[0][0] : -1.0, okrun ? got[1][0] : -1.0, okrun ? got[2][0] : -1.0);
}

static void case_tiny(void)
{
    /* case_box's search, on the sphere times 1e-14. CMA-ES only ranks the costs,
       so the scale of the cost changes nothing in the search -- except in the
       two stopping tests that compare the costs with a constant: TolFun (the
       range of the recent best values and of the population, 1e-11) and
       TolFunHist (the range of the recent best values, 1e-12), pycma's defaults
       and absolute. Here the range is below both at the first generation and
       the search stopped there. On NIST StRD lanczos1-3, whose certified SSRs
       are 1.4e-25, 2.2e-11 and 1.6e-08, cmaes stopped on TolFun at f = 8.7e-12,
       1.9e-8 and 1.617e-8 (LRE -13.8, -2.9, 2.5). */
    const double lb[4] = { 0.0, 0.0, 0.0, 0.0 }, ub[4] = { 1e-6, 1e-2, 1e2, 1e6 };
    double c[4], x[4], f0, f;
    long neval = 0, calls;
    int i;
    for (i = 0; i < 4; i++) c[i] = 0.37 * ub[i];
    setup(4, lb, ub, c);
    g_scale = 1e-14;
    for (i = 0; i < 4; i++) x[i] = 0.8 * ub[i];
    f0 = g_scale * sphere(x);
    calls = search(x, &f, &neval, 1000);
    CHECK(calls > 100, "tiny: the search on a cost of scale 1e-14 ran past its first generation (%ld objective "
          "calls)", calls);
    CHECK(f < 1e-4 * f0, "tiny: the sphere times 1e-14 went from %.3g to %.3g (wanted < %.3g)", f0, f, 1e-4 * f0);
    CHECK(f == g_scale * sphere(x), "tiny: the value handed back is the cost of the point handed back");
    g_scale = 1.0;
}

static void case_log(void)
{
    /* <log_search> 1: the search runs in the sampling space's coordinates (here
       y = log x on [10, 1000]^3, whose box [2.30, 6.91]^3 lies outside [10, 1000])
       and the objective must get the natural image E(y) of every point. In a child:
       with HPCOPT_CHECK_BOX=1 a y reaching the objective ends the process with
       ERROR[60]. */
    pid_t pid;
    int status = -1;
    fflush(stdout);
    pid = fork();
    if (pid == 0) {
        const double lb[3] = { 10, 10, 10 }, ub[3] = { 1000, 1000, 1000 }, c[3] = { 30, 200, 600 };
        const int want[3] = { 1, 1, 1 };
        double y[3], f, f0, XL[3], XU[3];
        long neval = 0, iter = 0;
        int maxevals = 600, i;
        hpcopt_sampling_space *s;
        setup(3, lb, ub, c);
        s = hpcopt_sampling_build(3, lb, ub, want);
        if (s == NULL) _exit(20);
        s->search_log = 1;
        g_exp.test.bench.sampling = s;
        for (i = 0; i < 3; i++) { XL[i] = s->a[i]; XU[i] = s->b[i]; y[i] = log(800.0); }
        f0 = 3.0;   /* not used: the start's cost is whatever the objective says */
        (void) f0;
        callcmaes_(&g_exp, objective, y, &f, &neval, &maxevals, &iter, XU, XL);
        if (g_outside) _exit(21);                      /* a point outside [10, 1000] reached the objective */
        for (i = 0; i < 3; i++) if (!(y[i] >= XL[i] && y[i] <= XU[i])) _exit(22);   /* the result is a method point */
        if (!(f < sphere((double[]) { 800, 800, 800 }))) _exit(23);
        _exit(0);
    }
    if (pid > 0) waitpid(pid, &status, 0);
    CHECK(pid > 0 && WIFEXITED(status) && WEXITSTATUS(status) == 0,
          "log: with <log_search> 1 the objective gets natural points and the search hands back a better point of "
          "the sampling space (child %s %d; 60 = ERROR[60], a point of the method's space reached the objective; "
          "21 outside, 22 result outside the method box, 23 no progress)",
          (pid > 0 && WIFEXITED(status)) ? "exit" : "status", (pid > 0 && WIFEXITED(status)) ? WEXITSTATUS(status) : status);
}

/* ls_bound_check in a child with HPCOPT_BOUNDCHK=1, stderr read back: a start
   point with a NaN coordinate is not a point of the box and is reported. */
static void case_boundchk(void)
{
    int fd[2], status = -1;
    char err[2048];
    ssize_t got, n = 0;
    pid_t pid;
    if (pipe(fd) != 0) { CHECK(0, "boundchk: no pipe"); return; }
    fflush(stdout); fflush(stderr);
    pid = fork();
    if (pid == 0) {
        const double lb[3] = { -1.0, 0.0, 1.0 }, ub[3] = { 1.0, 1.0, 2.0 }, c[3] = { 0.0, 0.5, 1.5 };
        double x0[3] = { NAN, 0.5, 1.5 };
        close(fd[0]);
        dup2(fd[1], 2);
        setup(3, lb, ub, c);
        setenv("HPCOPT_BOUNDCHK", "1", 1);
        ls_bound_check("cmaes", &g_exp, x0, lb, ub);
        fflush(stderr);
        _exit(0);
    }
    close(fd[1]);
    while (pid > 0 && (got = read(fd[0], err + n, sizeof err - 1 - (size_t) n)) > 0) n += got;
    err[n] = '\0';
    close(fd[0]);
    if (pid > 0) waitpid(pid, &status, 0);
    CHECK(pid > 0 && WIFEXITED(status) && WEXITSTATUS(status) == 0 &&
          strstr(err, "BOUNDCHK[cmaes] i=0 x0=nan") != NULL && strstr(err, "1/3 components outside the box") != NULL,
          "boundchk: HPCOPT_BOUNDCHK=1 reports a start point with a NaN coordinate as outside the box (stderr: %.300s)",
          err);
}

int main(void)
{
    setenv("HPCOPT_CHECK_BOX", "1", 1);   /* every objective call held to [lb, ub] (ERROR[60] ends the run) */
    hpcopt_box_check_refresh();
    case_box();
    case_fixed();
    case_never_worse();
    case_files();
    case_clock();
    case_repeat();
    case_tiny();
    case_log();
    case_boundchk();
    printf("\n%s: %d checks, %d failed\n", failures ? "FAILED" : "PASSED", checks, failures);
    return failures ? 1 : 0;
}
