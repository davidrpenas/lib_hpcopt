/* validation/test_anytime.c -- block 1at, ctest test_anytime.
 *
 * THE ANYTIME RECORD (src/output/anytime.c). Part A drives the recorder alone
 * through a scripted sequence of evaluations with an injected clock and checks
 * every row exactly: improvements make rows, ties and worse values do not,
 * NaN, the infinities and +-DBL_MAX never do, an evaluation in a derivative
 * mode is counted and makes no row, a count-only evaluation is counted. The
 * time origin is the run's start: initTIME, read when the row is made, or the
 * instant the sequential methods register with hpcopt_anytime_clock_start_.
 * The text file holds the rows byte for byte; a new run starts empty; a
 * constrained problem records nothing and writes nothing; no file without
 * test.output; the instrumented mode writes one line per counted evaluation;
 * threads evaluating at once still give a strictly decreasing fx and
 * non-decreasing time and n_eval.
 *
 * Part B goes through the two evaluation entry points of
 * src/method_module/evaluationinterface.c, linked as shipped with ls_budget.c
 * and sampling_space.c: an evaluation is counted and recorded, a failed one
 * counted only, and a point the run-time guard refuses -- never evaluated --
 * neither counted nor recorded.
 *
 *   test_anytime <scratch dir>
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <pthread.h>
#include <unistd.h>
#include <sys/stat.h>

#include <structure_paralleltestbed.h>
#include <common_solver_operations.h>
#include <evaluationinterface.h>
#include <ls_budget.h>
#include "sampling_space.h"
#include "anytime.h"

/* ls_budget.c asks how many ranks evaluate; output.c owns the banner. */
int evaluating_processes(experiment_total *exp) { (void) exp; return 1; }
void printtranslationmassage(void) { }

static int checks = 0, failures = 0;
#define CHECK(cond, ...)                                                      \
    do {                                                                      \
        checks++;                                                             \
        if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } \
    } while (0)

static double g_now = 0.0;
static double fake_now(void) { return g_now; }

static char g_dir[2048];

static char *slurp(const char *path)
{
    FILE *f = fopen(path, "rb");
    long n;
    char *buf;
    if (f == NULL) return NULL;
    fseek(f, 0, SEEK_END);
    n = ftell(f);
    fseek(f, 0, SEEK_SET);
    buf = (char *) calloc((size_t) n + 1, 1);
    if (buf != NULL && fread(buf, 1, (size_t) n, f) != (size_t) n) { free(buf); buf = NULL; }
    fclose(f);
    return buf;
}

static int exists(const char *path) { return access(path, F_OK) == 0; }

static void subdir(char *out, size_t cap, const char *name)
{
    snprintf(out, cap, "%s/%s", g_dir, name);
    mkdir(out, 0777);
}

static void cost_mode(experiment_total *e)
{
    e->execution.compute_costfunction = 1;
    e->execution.compute_residual = 0;
    e->execution.compute_jacobian = 0;
    e->execution.compute_hessian = 0;
    e->execution.compute_gradient = 0;
}

/* the rows of the run, against an expected table */
static void expect_rows(const char *what, size_t n, const double *t, const long *ne, const double *fx)
{
    const double *rt, *rfx;
    const long *rne;
    size_t got = hpcopt_anytime_records(&rt, &rne, &rfx), i;
    CHECK(got == n, "%s: %zu rows, expected %zu", what, got, n);
    for (i = 0; i < n && i < got; i++) {
        CHECK(rt[i] == t[i] && rne[i] == ne[i] && rfx[i] == fx[i],
              "%s: row %zu is (%.17g, %ld, %.17g), expected (%.17g, %ld, %.17g)",
              what, i, rt[i], rne[i], rfx[i], t[i], ne[i], fx[i]);
    }
}

/* ---------------------------------------------------------------- part A */

static void part_a_sequence(void)
{
    experiment_total e;
    char dir[2100], path[2200], *txt;
    const char *want;

    memset(&e, 0, sizeof e);
    cost_mode(&e);
    e.test.output = 1;
    e.execution.idp = 0;
    e.execution.initTIME = 100.0;
    subdir(dir, sizeof dir, "seq");

    CHECK(hpcopt_anytime_active() == 0, "the module is off before the first begin_run");
    hpcopt_anytime_eval(&e, &e, 1.0, ANYTIME_SITE_GLOBAL);
    CHECK(hpcopt_anytime_counted() == 0, "an evaluation before begin_run is not counted");

    hpcopt_anytime_begin_run(&e, dir);
    CHECK(hpcopt_anytime_active() == 1, "a box-constrained run records");

    g_now = 100.5;  hpcopt_anytime_eval(&e, &e, 5.0, ANYTIME_SITE_GLOBAL);       /* first: a row  */
    g_now = 101.0;  hpcopt_anytime_eval(&e, &e, 7.0, ANYTIME_SITE_GLOBAL);       /* worse         */
    g_now = 101.5;  hpcopt_anytime_eval(&e, &e, 5.0, ANYTIME_SITE_FORTRAN_LS);   /* a tie         */
    g_now = 101.6;  hpcopt_anytime_eval(&e, &e, NAN, ANYTIME_SITE_GLOBAL);
    hpcopt_anytime_eval(&e, &e, INFINITY, ANYTIME_SITE_GLOBAL);
    hpcopt_anytime_eval(&e, &e, -INFINITY, ANYTIME_SITE_GLOBAL);
    hpcopt_anytime_eval(&e, &e, DBL_MAX, ANYTIME_SITE_GLOBAL);
    hpcopt_anytime_eval(&e, &e, -DBL_MAX, ANYTIME_SITE_GLOBAL);
    e.execution.compute_gradient = 1;                                            /* cost + gradient */
    hpcopt_anytime_eval(&e, &e, 1.0, ANYTIME_SITE_NLOPT);
    cost_mode(&e);
    e.execution.compute_costfunction = 0; e.execution.compute_residual = 1;      /* residuals only  */
    hpcopt_anytime_eval(&e, &e, 1.0, ANYTIME_SITE_NL2SOL_R);
    cost_mode(&e);
    e.execution.compute_jacobian = 1;                                            /* the Jacobian    */
    hpcopt_anytime_eval(&e, &e, 0.0, ANYTIME_SITE_NL2SOL_J);
    cost_mode(&e);
    e.execution.compute_hessian = 1;
    hpcopt_anytime_eval(&e, &e, 0.5, ANYTIME_SITE_GLOBAL);
    cost_mode(&e);
    hpcopt_anytime_count(&e, ANYTIME_SITE_FIDES_REFUSED);                        /* counted only    */
    CHECK(hpcopt_anytime_counted() == 13, "13 evaluations counted, got %ld", hpcopt_anytime_counted());
    g_now = 102.25; hpcopt_anytime_eval(&e, &e, 3.0, ANYTIME_SITE_CMAES);        /* improvement     */
    g_now = 103.0;  hpcopt_anytime_eval(&e, &e, -1.5, ANYTIME_SITE_GLOBAL);      /* below zero too  */
    {
        double t[3] = { 0.5, 2.25, 3.0 }, fx[3] = { 5.0, 3.0, -1.5 };
        long ne[3] = { 1, 14, 15 };
        expect_rows("the scripted sequence", 3, t, ne, fx);
    }
    hpcopt_anytime_end_run();

    snprintf(path, sizeof path, "%s/anytime_id0.csv", dir);
    txt = slurp(path);
    want = "time,n_eval,fx\n0.5,1,5\n2.25,14,3\n3,15,-1.5\n";
    CHECK(txt != NULL && strcmp(txt, want) == 0, "anytime_id0.csv is %s%s%s, expected the three rows",
          txt ? "\"" : "", txt ? txt : "missing", txt ? "\"" : "");
    free(txt);
    {
        const double *rt, *rfx; const long *rne;
        CHECK(hpcopt_anytime_records(&rt, &rne, &rfx) == 3, "the rows outlive end_run, for the writers");
    }

    /* A NEW RUN starts empty, and the origin registered by a sequential method
       wins over initTIME. The run writes the same directory's file anew. */
    hpcopt_anytime_begin_run(&e, dir);
    {
        const double *rt, *rfx; const long *rne;
        CHECK(hpcopt_anytime_records(&rt, &rne, &rfx) == 0 && hpcopt_anytime_counted() == 0,
              "a new run starts with no row and a zero counter");
    }
    g_now = 200.0;  hpcopt_anytime_clock_start_(&e);
    g_now = 200.75; hpcopt_anytime_eval(&e, &e, 10.0, ANYTIME_SITE_GLOBAL);
    {
        double t[1] = { 0.75 }, fx[1] = { 10.0 };
        long ne[1] = { 1 };
        expect_rows("the registered origin", 1, t, ne, fx);
    }
    hpcopt_anytime_end_run();
    txt = slurp(path);
    CHECK(txt != NULL && strcmp(txt, "time,n_eval,fx\n0.75,1,10\n") == 0,
          "the second run's file holds that run only: %s", txt ? txt : "missing");
    free(txt);

    /* WITHOUT a registration the origin is initTIME AS IT IS WHEN THE ROW IS
       MADE: the MPI methods store their start there after begin_run. */
    e.execution.initTIME = 0.0;
    hpcopt_anytime_begin_run(&e, dir);
    e.execution.initTIME = 300.0;               /* saveinittime_, inside the method */
    g_now = 301.0;  hpcopt_anytime_eval(&e, &e, 2.0, ANYTIME_SITE_GLOBAL);
    {
        double t[1] = { 1.0 }, fx[1] = { 2.0 };
        long ne[1] = { 1 };
        expect_rows("initTIME read at the row", 1, t, ne, fx);
    }
    hpcopt_anytime_end_run();
}

static void part_a_off_cases(void)
{
    experiment_total e;
    char dir[2100], path[2200];

    /* nonlinear constraints: off, no row, no file */
    memset(&e, 0, sizeof e);
    cost_mode(&e);
    e.test.output = 1;
    e.test.ineq = 2;
    subdir(dir, sizeof dir, "constrained");
    hpcopt_anytime_begin_run(&e, dir);
    CHECK(hpcopt_anytime_active() == 0, "a constrained problem does not record");
    hpcopt_anytime_eval(&e, &e, 1.0, ANYTIME_SITE_GLOBAL);
    {
        const double *rt, *rfx; const long *rne;
        CHECK(hpcopt_anytime_records(&rt, &rne, &rfx) == 0, "no row on a constrained problem");
    }
    hpcopt_anytime_end_run();
    snprintf(path, sizeof path, "%s/anytime_id0.csv", dir);
    CHECK(!exists(path), "no file on a constrained problem");
    e.test.ineq = 0;
    e.test.neq = 1;
    hpcopt_anytime_begin_run(&e, dir);
    CHECK(hpcopt_anytime_active() == 0, "an equality constraint turns it off too");
    hpcopt_anytime_end_run();

    /* test.output 0: the rows, but no file */
    memset(&e, 0, sizeof e);
    cost_mode(&e);
    e.test.output = 0;
    subdir(dir, sizeof dir, "nooutput");
    hpcopt_anytime_begin_run(&e, dir);
    g_now = 1.0; hpcopt_anytime_eval(&e, &e, 4.0, ANYTIME_SITE_GLOBAL);
    {
        const double *rt, *rfx; const long *rne;
        CHECK(hpcopt_anytime_records(&rt, &rne, &rfx) == 1, "rows without files");
    }
    hpcopt_anytime_end_run();
    snprintf(path, sizeof path, "%s/anytime_id0.csv", dir);
    CHECK(!exists(path), "no file when the run writes no files");

    /* the rank is in the name */
    memset(&e, 0, sizeof e);
    cost_mode(&e);
    e.test.output = 1;
    e.execution.idp = 3;
    subdir(dir, sizeof dir, "rank3");
    hpcopt_anytime_begin_run(&e, dir);
    g_now = 1.0; hpcopt_anytime_eval(&e, &e, 4.0, ANYTIME_SITE_GLOBAL);
    hpcopt_anytime_end_run();
    snprintf(path, sizeof path, "%s/anytime_id3.csv", dir);
    CHECK(exists(path), "rank 3 writes anytime_id3.csv");
    snprintf(path, sizeof path, "%s/anytime_id0.csv", dir);
    CHECK(!exists(path), "and nothing under rank 0's name");

    /* a rank that never makes a row leaves no file (a saCeSS master) */
    memset(&e, 0, sizeof e);
    cost_mode(&e);
    e.test.output = 1;
    subdir(dir, sizeof dir, "norow");
    hpcopt_anytime_begin_run(&e, dir);
    hpcopt_anytime_eval(&e, &e, NAN, ANYTIME_SITE_GLOBAL);
    hpcopt_anytime_end_run();
    snprintf(path, sizeof path, "%s/anytime_id0.csv", dir);
    CHECK(!exists(path), "no row, no file");
}

/* A RERUN INTO THE SAME DIRECTORY. The text file is made at the first row, so a
   run that ended before its first row -- killed while it loaded its model, say --
   used to leave the previous attempt's file in place, to be read as this run's.
   begin_run removes this rank's two files when the run writes files, and touches
   nothing when it does not. */
static void part_a_stale(void)
{
    experiment_total e;
    char dir[2100], path[2200], apath[2200], other[2200];
    FILE *f;

    memset(&e, 0, sizeof e);
    cost_mode(&e);
    e.test.output = 1;
    subdir(dir, sizeof dir, "stale");
    snprintf(path, sizeof path, "%s/anytime_id0.csv", dir);
    snprintf(apath, sizeof apath, "%s/anytime_all_id0.csv", dir);
    snprintf(other, sizeof other, "%s/anytime_id1.csv", dir);
    f = fopen(path, "w");  if (f) { fputs("time,n_eval,fx\n9,9,9\n", f); fclose(f); }
    f = fopen(apath, "w"); if (f) { fputs("time,n_eval,fx,recordable,site\n9,9,9,1,1\n", f); fclose(f); }
    f = fopen(other, "w"); if (f) { fputs("time,n_eval,fx\n9,9,9\n", f); fclose(f); }
    hpcopt_anytime_begin_run(&e, dir);
    CHECK(!exists(path), "a new run removes the previous run's anytime_id0.csv before its first row");
    CHECK(!exists(apath), "and the previous run's anytime_all_id0.csv");
    CHECK(exists(other), "but not another rank's file");
    hpcopt_anytime_end_run();

    e.test.output = 0;
    f = fopen(path, "w"); if (f) { fputs("time,n_eval,fx\n9,9,9\n", f); fclose(f); }
    hpcopt_anytime_begin_run(&e, dir);
    CHECK(exists(path), "a run that writes no files touches no file of the directory");
    hpcopt_anytime_end_run();
}

/* A ROW THE ARRAYS COULD NOT TAKE. reserve() failing (out of memory) leaves the
   row in the text file only, so the merged files will not hold the whole record
   and the drop must keep the text file: the module says so through
   hpcopt_anytime_complete, which main_file.c reduces over the ranks. A writer
   that could not write the rows says so too; a new run starts whole. */
static void part_a_incomplete(void)
{
    experiment_total e;
    char dir[2100], path[2200], *txt;

    memset(&e, 0, sizeof e);
    cost_mode(&e);
    e.test.output = 1;
    subdir(dir, sizeof dir, "incomplete");
    hpcopt_anytime_begin_run(&e, dir);
    CHECK(hpcopt_anytime_complete() == 1, "a run starts with its record whole");
    g_now = 1.0; hpcopt_anytime_eval(&e, &e, 5.0, ANYTIME_SITE_GLOBAL);
    hpcopt_anytime_debug_fail_alloc(1);
    g_now = 2.0; hpcopt_anytime_eval(&e, &e, 4.0, ANYTIME_SITE_GLOBAL);
    hpcopt_anytime_debug_fail_alloc(0);
    g_now = 3.0; hpcopt_anytime_eval(&e, &e, 3.0, ANYTIME_SITE_GLOBAL);
    hpcopt_anytime_end_run();
    {
        double t[2] = { 1.0, 3.0 }, fx[2] = { 5.0, 3.0 };
        long ne[2] = { 1, 3 };
        expect_rows("a row the arrays could not take", 2, t, ne, fx);
    }
    CHECK(hpcopt_anytime_complete() == 0,
          "a row that reached only the text file leaves the record not whole");
    snprintf(path, sizeof path, "%s/anytime_id0.csv", dir);
    txt = slurp(path);
    CHECK(txt != NULL && strcmp(txt, "time,n_eval,fx\n1,1,5\n2,2,4\n3,3,3\n") == 0,
          "and the text file holds all three rows: %s", txt ? txt : "missing");
    free(txt);
    hpcopt_anytime_begin_run(&e, dir);
    CHECK(hpcopt_anytime_complete() == 1, "the next run starts whole again");
    hpcopt_anytime_mark_incomplete();
    CHECK(hpcopt_anytime_complete() == 0, "a writer that could not write the rows marks it too");
    hpcopt_anytime_end_run();
}

static void part_a_instrumented(void)
{
    experiment_total e;
    char dir[2100], path[2200], *txt;

    memset(&e, 0, sizeof e);
    cost_mode(&e);
    e.test.output = 1;
    e.execution.initTIME = 10.0;
    subdir(dir, sizeof dir, "all");
    setenv("HPCOPT_ANYTIME_ALL", "1", 1);
    hpcopt_anytime_begin_run(&e, dir);
    unsetenv("HPCOPT_ANYTIME_ALL");
    g_now = 10.5; hpcopt_anytime_eval(&e, &e, 8.0, ANYTIME_SITE_GLOBAL);
    g_now = 11.0; hpcopt_anytime_eval(&e, &e, 9.0, ANYTIME_SITE_FORTRAN_LS);
    g_now = 11.5; hpcopt_anytime_count(&e, ANYTIME_SITE_NL2SOL_PROBE);
    e.execution.compute_gradient = 1;
    g_now = 12.0; hpcopt_anytime_eval(&e, &e, 1.0, ANYTIME_SITE_FIDES);
    cost_mode(&e);
    g_now = 12.5; hpcopt_anytime_eval(&e, &e, 6.0, ANYTIME_SITE_GLOBAL);
    hpcopt_anytime_end_run();
    snprintf(path, sizeof path, "%s/anytime_all_id0.csv", dir);
    txt = slurp(path);
    CHECK(txt != NULL && strcmp(txt, "time,n_eval,fx,recordable,site\n"
                                     "0.5,1,8,1,1\n1,2,9,1,2\n1.5,3,nan,0,3\n2,4,1,0,7\n2.5,5,6,1,1\n") == 0,
          "the instrumented file has every counted evaluation: %s", txt ? txt : "missing");
    free(txt);
    snprintf(path, sizeof path, "%s/anytime_id0.csv", dir);
    txt = slurp(path);
    CHECK(txt != NULL && strcmp(txt, "time,n_eval,fx\n0.5,1,8\n2.5,5,6\n") == 0,
          "and the record is unchanged by it: %s", txt ? txt : "missing");
    free(txt);
}

/* Threads evaluating at once: the evaluation entry runs on OpenMP threads in
   an OpenMP build. */
#define NTHREADS 4
#define NEVALS 20000
static experiment_total g_texp;
static double g_tmin[NTHREADS];
static void *worker(void *arg)
{
    long k = (long) arg, i;
    unsigned long long s = 88172645463325252ULL + (unsigned long long) k * 7919ULL;
    double lo = DBL_MAX;
    for (i = 0; i < NEVALS; i++) {
        double v;
        s ^= s << 13; s ^= s >> 7; s ^= s << 17;
        v = 1e6 * (double) (s >> 11) / 9007199254740992.0;    /* [0, 1e6) */
        if (v < lo) lo = v;
        hpcopt_anytime_eval(&g_texp, &g_texp, v, ANYTIME_SITE_GLOBAL);
    }
    g_tmin[k] = lo;
    return NULL;
}

static void part_a_threads(void)
{
    pthread_t th[NTHREADS];
    const double *rt, *rfx;
    const long *rne;
    size_t n, i;
    long k;
    double lo = DBL_MAX;
    int mono = 1;
    char dir[2100], path[2200], *txt, *p;
    size_t lines = 0;

    memset(&g_texp, 0, sizeof g_texp);
    cost_mode(&g_texp);
    g_texp.test.output = 1;
    subdir(dir, sizeof dir, "threads");
    hpcopt_anytime_set_clock(NULL);                 /* the real clock */
    hpcopt_anytime_begin_run(&g_texp, dir);
    hpcopt_anytime_clock_start_(&g_texp);
    for (k = 0; k < NTHREADS; k++) pthread_create(&th[k], NULL, worker, (void *) k);
    for (k = 0; k < NTHREADS; k++) pthread_join(th[k], NULL);
    hpcopt_anytime_end_run();
    for (k = 0; k < NTHREADS; k++) if (g_tmin[k] < lo) lo = g_tmin[k];
    n = hpcopt_anytime_records(&rt, &rne, &rfx);
    CHECK(hpcopt_anytime_counted() == (long) NTHREADS * NEVALS, "every evaluation of every thread counted: %ld",
          hpcopt_anytime_counted());
    CHECK(n > 0 && rfx[n - 1] == lo, "the last row is the minimum over all threads (%.17g vs %.17g)",
          n ? rfx[n - 1] : 0.0, lo);
    for (i = 1; i < n; i++)
        if (!(rfx[i] < rfx[i - 1]) || rne[i] < rne[i - 1] || rt[i] < rt[i - 1]) mono = 0;
    CHECK(mono, "fx strictly decreasing, n_eval and time non-decreasing, under %d threads", NTHREADS);
    CHECK(n > 0 && rt[0] >= 0.0, "times start at or after the origin");
    snprintf(path, sizeof path, "%s/anytime_id0.csv", dir);
    txt = slurp(path);
    if (txt != NULL) for (p = txt; *p; p++) if (*p == '\n') lines++;
    CHECK(txt != NULL && lines == n + 1, "the file has the header and one line per row (%zu lines, %zu rows)",
          lines, n);
    free(txt);
    hpcopt_anytime_set_clock(fake_now);
}

/* ---------------------------------------------------------------- part B */

static double g_value;
static void *objective(double *x, void *data)
{
    output_function *r = (output_function *) calloc(1, sizeof *r);
    (void) x; (void) data;
    r->value = g_value;
    return r;
}

static experiment_total g_exp;
static experiment_method_ScatterSearch g_method;
static double g_lb[2] = { -5.0, -5.0 }, g_ub[2] = { 5.0, 5.0 };

static void part_b_entries(void)
{
    double U[2] = { 1.0, 2.0 }, nlc[1];
    int D = 2, idp = 0;
    char dir[2100];

    memset(&g_exp, 0, sizeof g_exp);
    memset(&g_method, 0, sizeof g_method);
    g_method.eSSversion = "ScatterSearch";
    g_exp.methodScatterSearch = &g_method;
    g_exp.test.bench.dim = 2;
    g_exp.test.bench.min_dom = g_lb;
    g_exp.test.bench.max_dom = g_ub;
    g_exp.test.maxtime = 0.0;                 /* no budget: every point is evaluated */
    g_exp.execution.maxfunevals = 0;
    g_exp.execution.NPROC = 1;
    g_exp.execution.idp = 1;                  /* the sampling setup is silent off rank 0 */
    g_exp.execution.initTIME = 50.0;
    cost_mode(&g_exp);
    hpcopt_setup_sampling_space(&g_exp);
    budget_global_reset();
    unsetenv("HPCOPT_CHECK_BOX");
    hpcopt_box_check_refresh();

    subdir(dir, sizeof dir, "entries");
    hpcopt_anytime_begin_run(&g_exp, dir);
    g_now = 51.0; g_value = 4.0;
    callfitnessfunctionfortranopenmp_(objective, &g_exp, U, &D, g_lb, g_ub, nlc, &idp);
    g_now = 52.0; g_value = 2.0;
    callfitnessfunctionfortranopenmp2_(objective, &g_exp, U, nlc, &idp);
    g_now = 53.0; g_value = NAN;
    callfitnessfunctionfortranopenmp_(objective, &g_exp, U, &D, g_lb, g_ub, nlc, &idp);
    g_now = 54.0; g_value = DBL_MAX;
    callfitnessfunctionfortranopenmp2_(objective, &g_exp, U, nlc, &idp);
    CHECK(hpcopt_anytime_counted() == 4, "4 evaluations through the two entries, got %ld",
          hpcopt_anytime_counted());
    {
        double t[2] = { 1.0, 2.0 }, fx[2] = { 4.0, 2.0 };
        long ne[2] = { 1, 2 };
        expect_rows("the two entry points", 2, t, ne, fx);
    }

    /* THE GUARD LATCHES: maxtime in the past. A refused point is not an
       evaluation, so neither entry counts it, and the better value it would
       have had cannot make a row. */
    g_exp.test.maxtime = 1e-9;
    g_exp.execution.initTIME = -1.0e9;        /* a new initTIME re-arms the guard's latch */
    g_value = -100.0;
    callfitnessfunctionfortranopenmp_(objective, &g_exp, U, &D, g_lb, g_ub, nlc, &idp);
    callfitnessfunctionfortranopenmp2_(objective, &g_exp, U, nlc, &idp);
    CHECK(ls_budget_skipped_count() == 2, "the guard refused both points (%ld)", ls_budget_skipped_count());
    CHECK(hpcopt_anytime_counted() == 4, "a refused point is not counted (%ld)", hpcopt_anytime_counted());
    {
        const double *rt, *rfx; const long *rne;
        size_t n = hpcopt_anytime_records(&rt, &rne, &rfx);
        CHECK(n == 2 && rfx[1] == 2.0, "and makes no row (%zu rows, last %.17g)", n, n ? rfx[n - 1] : 0.0);
    }
    hpcopt_anytime_end_run();
}

int main(int argc, char **argv)
{
    if (argc < 2) { fprintf(stderr, "usage: %s <scratch dir>\n", argv[0]); return 2; }
    snprintf(g_dir, sizeof g_dir, "%s", argv[1]);
    mkdir(g_dir, 0777);                      /* ctest hands a directory that may not exist yet */
    hpcopt_anytime_set_clock(fake_now);
    part_a_sequence();
    part_a_off_cases();
    part_a_stale();
    part_a_incomplete();
    part_a_instrumented();
    part_a_threads();
    part_b_entries();
    printf("%s: test_anytime: %d checks, %d failed\n", failures ? "FAIL" : "ok  ", checks, failures);
    return failures ? 1 : 0;
}
