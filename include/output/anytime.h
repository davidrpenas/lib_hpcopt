#ifndef HPCOPT_ANYTIME_H
#define HPCOPT_ANYTIME_H

/*
 * ============================================================================
 *  THE ANYTIME RECORD  (src/output/anytime.c;
 *  internal note 2026-10-20-anytime-trace-design)
 * ----------------------------------------------------------------------------
 *  Per rank, every strict improvement of the best cost this rank has
 *  evaluated in the run, recorded from the evaluation hooks AT THE MOMENT IT
 *  HAPPENS, as (time, n_eval, fx):
 *
 *    time    seconds since the run started, on the clock and from the origin
 *            the method compares with <maxtime>: MPI_Wtime() - initTIME for the
 *            MPI methods (saveinittime_ stores their start there), and
 *            CLOCK_MONOTONIC from the instant ScatterSearch and shade start
 *            their SYSTEM_CLOCK (hpcopt_anytime_clock_start_), which is the
 *            clock their 8-byte SYSTEM_CLOCK reads, in nanoseconds;
 *    n_eval  this rank's evaluation counter, counted the way the method
 *            counts what it adds to /global/n_eval;
 *    fx      the cost the objective returned.
 *
 *  Only evaluations made in COST mode (the global phase's: no residuals, no
 *  Jacobian, no Hessian, no gradient requested) can make a row: in the other
 *  modes the value the objective returns is not the cost the method credits
 *  (AMIGO returns ||R||^2 summed from the residuals, and 0 with the Jacobian
 *  alone). Those evaluations are counted, not recorded; every local search
 *  ends with the method re-evaluating its result in cost mode, and that
 *  evaluation records what the search found. A finite cost only: NaN, the
 *  infinities and +-DBL_MAX (the library's "not evaluable") never make a row.
 *  On a problem with nonlinear constraints the record is off altogether.
 *
 *  Written by this module, flushed per row, to <rundir>/anytime_id<N>.csv
 *  (header time,n_eval,fx) when the run writes files at all, and by the two
 *  writers to /worker_N/anytime/{time,n_eval,fx} (results.h5) and
 *  workers[k].anytime (results.json). THIS UNIT MUST NOT INCLUDE hdf5.h: the
 *  HDF5 writer reads the rows through hpcopt_anytime_records.
 * ============================================================================
 */

#include <stddef.h>
#include <structure_paralleltestbed.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Where a counted evaluation came from: the `site` column of the instrumented
   mode (HPCOPT_ANYTIME_ALL=1), nothing else reads it. */
enum {
    ANYTIME_SITE_GLOBAL        = 1,  /* callfitnessfunctionfortranopenmp_ (every ssm_evalfc) */
    ANYTIME_SITE_FORTRAN_LS    = 2,  /* callfitnessfunctionfortranopenmp2_ (dhc, misqp)     */
    ANYTIME_SITE_NL2SOL_PROBE  = 3,  /* NL2SOL_pe's size_r probe, when NL2SOL then runs     */
    ANYTIME_SITE_NL2SOL_R      = 4,  /* calcr_                                               */
    ANYTIME_SITE_NL2SOL_J      = 5,  /* calcj_                                               */
    ANYTIME_SITE_NLOPT         = 6,  /* fitnessfunction_nlopt                                */
    ANYTIME_SITE_FIDES         = 7,  /* fides_eval_cb, an evaluation                         */
    ANYTIME_SITE_FIDES_REFUSED = 8,  /* no longer written: a refused fides callback is not counted */
    ANYTIME_SITE_CMAES         = 9,  /* callcmaes_                                           */
    ANYTIME_SITE_FIDESC        = 10  /* fidesc_eval_cost / fidesc_eval_full, an evaluation   */
};

/* One run: called by main_file.c on every rank, next to h5out_set_rundir, before
   execute_Solver. Drops the previous run's rows and counter, reads whether the
   record is on (no nonlinear constraints), whether files are written
   (test.output), the rank (execution.idp), HPCOPT_ANYTIME_ALL, and the run
   directory the text file goes to; when the run writes files, it removes this
   rank's anytime_id<N>.csv and anytime_all_id<N>.csv left there by an earlier
   run. Before the first call the module is off and every hook returns at once. */
void   hpcopt_anytime_begin_run(const experiment_total *exp, const char *rundir);

/* After the run: closes the text files. The rows stay for the writers. */
void   hpcopt_anytime_end_run(void);

/* Fortran (ScatterSearch, shade), right after SYSTEM_CLOCK(count=clock_start):
   the origin of the record's time for this run. */
void   hpcopt_anytime_clock_start_(void *exp);

/* After one objective evaluation the method counts. `run` is the experiment
   the method runs on (its initTIME is the MPI methods' origin), `evaluated` the
   one the objective was handed (its compute_* flags say which mode the value
   is from); in a local solver they are the same. */
void   hpcopt_anytime_eval(const experiment_total *run, const experiment_total *evaluated,
                           double value, int site);

/* An evaluation the method counts and that cannot make a row (NL2SOL's probe). */
void   hpcopt_anytime_count(const experiment_total *run, int site);

/* 1 when this run records (begin_run was called and the problem has no
   nonlinear constraints). The writers write the group/key only then. */
int    hpcopt_anytime_active(void);

/* The rows of this run, three parallel arrays of the returned length (NULL
   pointers and 0 when there is none). Valid until the next begin_run. */
size_t hpcopt_anytime_records(const double **time, const long **n_eval, const double **fx);

/* The evaluations counted so far in this run. */
long   hpcopt_anytime_counted(void);

/* 1 while every row this run made is in the arrays the writers write: 0 once a
   row could reach only the text file (the arrays could not grow), or once a
   writer said it could not write the rows (hpcopt_anytime_mark_incomplete,
   output_hdf5.c). main_file.c reduces it over the ranks before the drop: the
   text files stay unless the merged files hold every rank's whole record. */
int    hpcopt_anytime_complete(void);
void   hpcopt_anytime_mark_incomplete(void);

/* Tests only: 1 makes the arrays' growth fail, as out of memory would. */
void   hpcopt_anytime_debug_fail_alloc(int on);

/* Tests only: the clock rows are timed with (NULL restores the real one). */
void   hpcopt_anytime_set_clock(double (*now)(void));

#ifdef __cplusplus
}
#endif

#endif /* HPCOPT_ANYTIME_H */
