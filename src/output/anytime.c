/*
 * ============================================================================
 *  THE ANYTIME RECORD   (see include/output/anytime.h for the contract, and
 *  internal note 2026-10-20-anytime-trace-design for the reasons)
 * ----------------------------------------------------------------------------
 *  WHY IT EXISTS. /worker_N/convergence is written by the methods at the end of
 *  an iteration or a generation. On AMIGO B1 one eSS iteration or one
 *  eLSHADE+ generation lasts longer than a whole 3-hour budget, so that curve
 *  holds a point near the start and one past the limit, and the value a run
 *  had found BY <maxtime> cannot be read from it. This record is made from the
 *  evaluation hooks instead: every new best is written down at the moment the
 *  objective returns it, with the clock the method stops on.
 *
 *  THE HOT PATH is every objective evaluation of the run, BBOB's microsecond
 *  ones included, so a call that makes no row costs one test of a plain int,
 *  one relaxed atomic increment, four flag tests and two compares. A row --
 *  an improvement, which is rare -- takes the lock, reads the clock, appends
 *  to three arrays and writes and flushes one line.
 *
 *  ONE WRITER PER PROCESS, many evaluating threads. The global phase evaluates
 *  from OpenMP threads in an OpenMP build (evaluate_solutions_set_parallel and
 *  its neighbours in scattersearchfunctions.f90), so the counter is atomic and
 *  the improvement test is repeated under the lock. Inside the lock the row
 *  takes the counter and the clock as they are THEN, which is what keeps
 *  n_eval and time non-decreasing whatever order the threads arrive in; with
 *  one thread it is exactly the ordinal and the instant of the evaluation.
 *  The lock is a GCC atomic flag rather than a pthread mutex: rows are rare
 *  and short, and the unit needs no thread library of its own.
 * ============================================================================
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>
#include <errno.h>
#include <math.h>
#include <time.h>
#include <unistd.h>

#ifdef MPI2
#include <mpi.h>
#endif

#include <structure_paralleltestbed.h>
#include "anytime.h"

/* THE CLOCK. The one ls_budget.c reads (ls_wtime), for the same reason: under
   MPI the methods time themselves with MPI_Wtime (initmpi_, calctimempi_), and
   in the sequential build CLOCK_MONOTONIC is the clock ScatterSearch and shade
   read through their 8-byte SYSTEM_CLOCK -- measured on the cluster's gfortran
   10.1.0: rate 1e9, count = CLOCK_MONOTONIC in nanoseconds (test_system_clock,
   block 1at; the default-integer reading they used until 2026-10-21 was the
   same clock in milliseconds, folded at 2^31) -- so the record and the method's
   cputime1 are one clock. In an MPI build the sequential methods still time
   themselves with SYSTEM_CLOCK while this reads MPI_Wtime, which is the same
   clock only where MPI_Wtime is CLOCK_MONOTONIC; the campaigns run them from
   the sequential build. */
static double real_now(void)
{
#ifdef MPI2
    return MPI_Wtime();
#else
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double) ts.tv_sec + 1.0e-9 * (double) ts.tv_nsec;
#endif
}

static double (*s_now)(void) = real_now;

void hpcopt_anytime_set_clock(double (*now)(void))
{
    s_now = (now != NULL) ? now : real_now;
}

/* -- the state of the run ------------------------------------------------- */

static int     s_active = 0;          /* begin_run done, no nonlinear constraints */
static int     s_files  = 0;          /* the run writes files (test.output)       */
static int     s_all    = 0;          /* HPCOPT_ANYTIME_ALL=1                     */
static int     s_idp    = 0;
static char    s_dir[1400] = "";

static long    s_count  = 0;          /* atomic: the evaluations counted          */
/* The best finite cost recorded, read without the lock and written under it.
   DBL_MAX before the first row: every recordable value is below it, so the
   first one always makes a row. */
static double  s_best   = DBL_MAX;

static int     s_origin_set = 0;      /* hpcopt_anytime_clock_start_ was called   */
static double  s_origin     = 0.0;

static double *s_t   = NULL;
static double *s_fx  = NULL;
static long   *s_ne  = NULL;
static size_t  s_n   = 0;
static size_t  s_cap = 0;

static FILE   *s_file      = NULL;    /* anytime_id<N>.csv, opened at the first row */
static int     s_file_dead = 0;       /* could not be opened or written: stop trying */
static FILE   *s_all_file  = NULL;    /* anytime_all_id<N>.csv (instrumented)        */
static int     s_all_dead  = 0;

/* EVERY ROW IS IN THE ARRAYS, and so in what the writers write: 0 once a row
   reached the text file only (reserve failed) or a writer could not write the
   rows (hpcopt_anytime_mark_incomplete). The merged files then lack rows the
   text file has, and the drop must not remove it (main_file.c). */
static int     s_complete   = 1;
static int     s_fail_alloc = 0;      /* tests only: reserve() fails */

static char    s_lock = 0;

static void lock(void)   { while (__atomic_test_and_set(&s_lock, __ATOMIC_ACQUIRE)) ; }
static void unlock(void) { __atomic_clear(&s_lock, __ATOMIC_RELEASE); }

static void close_files(void)
{
    if (s_file != NULL)     { fclose(s_file);     s_file = NULL; }
    if (s_all_file != NULL) { fclose(s_all_file); s_all_file = NULL; }
}

/* -------------------------------------------------------------------------- */
void hpcopt_anytime_begin_run(const experiment_total *exp, const char *rundir)
{
    const char *all;
    double big = DBL_MAX;

    lock();
    close_files();
    s_n = 0;                      /* the arrays are kept: their capacity is reused */
    __atomic_store_n(&s_count, 0, __ATOMIC_RELAXED);
    __atomic_store(&s_best, &big, __ATOMIC_RELAXED);
    s_origin_set = 0;
    s_origin = 0.0;
    s_file_dead = 0;
    s_all_dead = 0;
    s_complete = 1;

    if (exp == NULL) { s_active = 0; unlock(); return; }

    /* NONLINEAR CONSTRAINTS TURN THE RECORD OFF. The method's best on such a
       problem is value + weight * penalty over the points whose penalty is
       within tolc, computed in Fortran from the constraint vector, CL, CU, tolc
       and weight -- and the C local solvers never see the constraints at all.
       A record that cannot be exact is not written: no rows, no file, no
       /anytime group, "anytime": null. */
    s_active = (exp->test.ineq + exp->test.neq == 0) ? 1 : 0;
    s_files  = (exp->test.output != 0) ? 1 : 0;
    s_idp    = exp->execution.idp;
    if (rundir != NULL) {
        strncpy(s_dir, rundir, sizeof(s_dir) - 1);
        s_dir[sizeof(s_dir) - 1] = '\0';
    } else {
        s_dir[0] = '\0';
    }
    /* A RUN STARTS WITH NO RECORD ON DISK. The text file is made at the first
       row, so a rerun into the same directory that ended before its first row --
       killed while it loaded its model, say -- left the previous attempt's
       anytime_id<N>.csv in place, to be read as this run's. Both files of this
       rank are this module's, by name: they go now, when the run writes files
       at all; a run that writes none leaves the directory alone. */
    if (s_files && s_dir[0] != '\0') {
        char path[1600];
        snprintf(path, sizeof(path), "%s/anytime_id%d.csv", s_dir, s_idp);
        (void) unlink(path);
        snprintf(path, sizeof(path), "%s/anytime_all_id%d.csv", s_dir, s_idp);
        (void) unlink(path);
    }
    /* Read once per run, here, and never on the hot path: getenv walks environ. */
    all = getenv("HPCOPT_ANYTIME_ALL");
    s_all = (all != NULL && all[0] == '1' && all[1] == '\0') ? 1 : 0;
    unlock();
}

void hpcopt_anytime_end_run(void)
{
    lock();
    close_files();
    unlock();
}

/* ScatterSearch and shade call this on the line after
   SYSTEM_CLOCK(count=clock_start): their cputime1, the time they compare with
   <maxtime>, counts from there. The run-time guard counts from initTIME, set
   by execute_Solver a few milliseconds earlier; the record follows the method.
   The MPI methods never call it and their origin is initTIME, where
   saveinittime_ puts the start their calctimempi_ measures from. */
void hpcopt_anytime_clock_start_(void *exp)
{
    double t = s_now();
    (void) exp;
    lock();
    s_origin = t;
    s_origin_set = 1;
    unlock();
}

int hpcopt_anytime_active(void) { return s_active; }

long hpcopt_anytime_counted(void) { return __atomic_load_n(&s_count, __ATOMIC_RELAXED); }

int  hpcopt_anytime_complete(void) { return s_complete; }

void hpcopt_anytime_mark_incomplete(void) { s_complete = 0; }

void hpcopt_anytime_debug_fail_alloc(int on) { s_fail_alloc = on ? 1 : 0; }

size_t hpcopt_anytime_records(const double **time, const long **n_eval, const double **fx)
{
    if (time != NULL)   *time   = s_t;
    if (n_eval != NULL) *n_eval = s_ne;
    if (fx != NULL)     *fx     = s_fx;
    return s_n;
}

/* -- the text files ---------------------------------------------------------- */

/* Opened at the first line, so a rank that never makes a row -- a saCeSS master
   evaluates nothing -- leaves no file. "w": a run starts its file anew. A file
   that cannot be opened or written is said once and then left alone; the rows
   stay in memory for results.h5/results.json. Called under the lock. */
static FILE *open_csv(const char *stem, const char *header, int *dead)
{
    char path[1600];
    FILE *f;

    if (*dead || !s_files || s_dir[0] == '\0') return NULL;
    snprintf(path, sizeof(path), "%s/%s_id%d.csv", s_dir, stem, s_idp);
    f = fopen(path, "w");
    if (f == NULL) {
        fprintf(stderr, "WARNING: the anytime record cannot open %s (%s); its rows stay in "
                        "results.h5/results.json only.\n", path, strerror(errno));
        fflush(stderr);
        *dead = 1;
        return NULL;
    }
    if (fputs(header, f) == EOF) {
        fclose(f);
        *dead = 1;
        return NULL;
    }
    return f;
}

/* One line, flushed: what a run killed by SLURM leaves behind is every line
   written up to then. A failed write (a full quota) closes the file for the
   rest of the run rather than leaving lines half there. */
static void put_line(FILE **f, int *dead, const char *line)
{
    if (*f == NULL) return;
    if (fputs(line, *f) == EOF || fflush(*f) != 0) {
        fprintf(stderr, "WARNING: the anytime record could not write its text file (%s); "
                        "it stops writing it for this run.\n", strerror(errno));
        fflush(stderr);
        fclose(*f);
        *f = NULL;
        *dead = 1;
    }
}

/* -- the record ---------------------------------------------------------------- */

static double origin_of(const experiment_total *run)
{
    if (s_origin_set) return s_origin;
    return (run != NULL) ? run->execution.initTIME : 0.0;
}

/* Geometric growth from 64, as output_json.c's buffer: O(rows) reallocations
   over the run. A failed growth keeps the rows made so far and says so once. */
static int reserve(size_t want)
{
    static int warned = 0;
    size_t cap;
    double *nt, *nfx = NULL;
    long *nne = NULL;

    if (s_fail_alloc) return 0;           /* tests only: the allocation that fails */
    if (want <= s_cap) return 1;
    cap = (s_cap == 0) ? 64 : 2 * s_cap;
    while (cap < want) cap *= 2;
    nt = (double *) realloc(s_t, cap * sizeof(double));
    if (nt != NULL) {
        s_t = nt;
        nfx = (double *) realloc(s_fx, cap * sizeof(double));
        if (nfx != NULL) {
            s_fx = nfx;
            nne = (long *) realloc(s_ne, cap * sizeof(long));
            if (nne != NULL) s_ne = nne;
        }
    }
    if (nt == NULL || nfx == NULL || nne == NULL) {
        if (!warned) {
            warned = 1;
            fprintf(stderr, "WARNING: the anytime record is out of memory; later rows reach "
                            "only its text file.\n");
            fflush(stderr);
        }
        return 0;
    }
    s_cap = cap;
    return 1;
}

/* The instrumented line, one per counted evaluation (HPCOPT_ANYTIME_ALL=1),
   timed with the same reading as the row it may make. Under the lock. */
static void all_line(double t, long n, double value, int recordable, int site)
{
    char line[160];
    if (s_all_file == NULL) {
        s_all_file = open_csv("anytime_all", "time,n_eval,fx,recordable,site\n", &s_all_dead);
        if (s_all_file == NULL) return;
    }
    if (value != value)
        snprintf(line, sizeof(line), "%.17g,%ld,nan,%d,%d\n", t, n, recordable, site);
    else
        snprintf(line, sizeof(line), "%.17g,%ld,%.17g,%d,%d\n", t, n, value, recordable, site);
    put_line(&s_all_file, &s_all_dead, line);
}

/* A row, under the lock. The improvement test is made AGAIN here: another
   thread may have recorded something better since the unlocked one. `n` is
   the counter as it is now, so rows never go back in n_eval. */
static void row_locked(double t, double value)
{
    char line[96];
    long n;

    if (!(value < s_best)) return;
    n = __atomic_load_n(&s_count, __ATOMIC_RELAXED);
    if (reserve(s_n + 1)) {
        s_t[s_n]  = t;
        s_ne[s_n] = n;
        s_fx[s_n] = value;
        s_n++;
    } else {
        s_complete = 0;           /* in the text file below, and in no merged file */
    }
    __atomic_store(&s_best, &value, __ATOMIC_RELAXED);
    if (s_file == NULL)
        s_file = open_csv("anytime", "time,n_eval,fx\n", &s_file_dead);
    snprintf(line, sizeof(line), "%.17g,%ld,%.17g\n", t, n, value);
    put_line(&s_file, &s_file_dead, line);
}

void hpcopt_anytime_eval(const experiment_total *run, const experiment_total *evaluated,
                         double value, int site)
{
    long n;
    int recordable;
    double best;

    if (!s_active) return;
    n = __atomic_add_fetch(&s_count, 1, __ATOMIC_RELAXED);

    /* COST MODE ONLY. In any other mode the value is not the cost the method
       credits: AMIGO returns ||R||^2 summed from the residuals when they are
       asked for (benchmark_amigo_dl.c), and 0 with the Jacobian alone; a
       derivative solve integrates a different system. The improvement such a
       search finds reaches this record when the method re-evaluates the
       search's result, which it always does in cost mode. */
    recordable = (evaluated != NULL
                  && evaluated->execution.compute_residual == 0
                  && evaluated->execution.compute_jacobian == 0
                  && evaluated->execution.compute_hessian  == 0
                  && evaluated->execution.compute_gradient == 0);
    /* A FINITE COST ONLY: NaN fails both compares, and +-DBL_MAX is the
       library's "this point could not be evaluated" (evaluation_failed in
       common_functions.f90 tests ABS(value) >= HUGE(1d0)). */
    if (!(value > -DBL_MAX && value < DBL_MAX)) recordable = 0;

    if (s_all) {                    /* instrumented: one clock reading for both lines */
        double t;
        lock();
        t = s_now() - origin_of(run);
        all_line(t, n, value, recordable, site);
        if (recordable) row_locked(t, value);
        unlock();
        return;
    }
    if (!recordable) return;

    __atomic_load(&s_best, &best, __ATOMIC_RELAXED);
    if (!(value < best)) return;    /* not an improvement: the common case */
    lock();
    row_locked(s_now() - origin_of(run), value);
    unlock();
}

void hpcopt_anytime_count(const experiment_total *run, int site)
{
    long n;
    if (!s_active) return;
    n = __atomic_add_fetch(&s_count, 1, __ATOMIC_RELAXED);
    if (s_all) {
        lock();
        all_line(s_now() - origin_of(run), n, NAN, 0, site);
        unlock();
    }
}
