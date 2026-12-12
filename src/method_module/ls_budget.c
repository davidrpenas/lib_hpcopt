/*
 * ls_budget.c — smart stopping guard for local solvers.
 *
 * Injects the GLOBAL budget (time: exp->test.maxtime measured from
 * exp->execution.initTIME via MPI_Wtime, the same clock the eSS global loop
 * uses; and/or a max-eval budget passed at reset) into the local search so it
 * aborts gracefully BEFORE the queue wall kills the job — instead of getting
 * stuck inside the local solver.
 *
 * Check-frequency heuristic (two ideas):
 *   1. The overhead of checking is a clock read (~tens of ns). For VERY LIGHT
 *      objectives (BBOB, microseconds) that would be measurable if done every
 *      eval, so we check very rarely (large stride). For HEAVY objectives
 *      (ODE/PEtab, ~seconds) a clock read is negligible, so we can afford to
 *      check often.
 *   2. Independently of cost, ramp the frequency UP as we approach the end of
 *      the budget (time OR evaluations): far from the end, checking is a waste;
 *      near the end one overrun eval blows the deadline, so check every eval.
 *
 * stride = f(eval_cost) scaled down by proximity-to-end. Between checkpoints we
 * only compare a counter (no clock read). State is static: one local search at
 * a time per MPI rank (the LS is not OpenMP-parallel). Call ls_budget_reset()
 * when entering a local search.
 */
#ifdef MPI2
#include <mpi.h>
#endif
/* omp_in_parallel, for the evaluation bound of saCeSS and COSHADE: only the
   thread that configured the solve, outside any OpenMP team, may refresh the
   bound through MPI (on_main_thread, at the end of this file). Every real build
   compiles this file with -fopenmp; the standalone test compiles of it do not. */
#ifdef _OPENMP
#include <omp.h>
#endif
#include <limits.h>
#include <math.h>
#include <time.h>

/* This module timed everything with MPI_Wtime, unconditionally, and it is the
   only thing standing between the sequential build and a working binary: with
   no -DMPI2 the link fails with four undefined references to MPI_Wtime. The
   clock has to agree with exp->execution.initTIME, which the eSS loop also
   takes from MPI_Wtime under MPI, so MPI_Wtime is kept whenever it exists and
   CLOCK_MONOTONIC stands in when it does not. Both are seconds since an
   arbitrary origin, which is all the differences below need. */
static double ls_wtime(void)
{
#ifdef MPI2
    return MPI_Wtime();
#else
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double) ts.tv_sec + 1.0e-9 * (double) ts.tv_nsec;
#endif
}
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <structure_paralleltestbed.h>
#include <ls_budget.h>

static double s_t_last;
static long   s_calls, s_last_calls, s_next_check, s_stride, s_maxeval;
static double s_ema_dt;
/* Number of clock reads (checkpoints) taken since the last reset. Read only by
   the tests -- what the stride schedule buys is precisely the calls that do NOT
   read the clock, and that ratio is otherwise invisible from outside.
   It stays in the production build on purpose, rather than behind an
   #ifdef LS_BUDGET_DEBUG: one increment of a static long, taken only on a call
   that is already paying for a clock read (tens of ns against ~1 ns), is not
   measurable, while a compile-time switch would mean the shipped guard is not
   the guard the suite runs -- the same "a copy stays green while the shipped
   one rots" failure the Fortran blocks of run_all_tests.sh go out of their way
   to avoid. */
static long   s_checkpoints;
/* How many intervals timed so far actually CONTAINED evaluations. The guard is
   called before each evaluation, so reset -> first call encloses none. */
static long   s_samples;
/* DID THIS LOCAL SEARCH RUN AT ALL.
   Every call site asks the guard BEFORE an evaluation, so if its very FIRST
   answer is "stop" the search never got past the starting point it was handed:
   cmaes returns at generation 0, misqp never enters the MISQP loop, fides gets
   a non-evaluable point at its first evaluation, nl2sol the same in calcr_.
   improvelocalsolver_ still records one of those as a local search, so they sit
   in the denominator of every improved% in the audit tables -- 45 % of the rows
   in task 2.13's cmaes campaign, 29 % in task 2.8's -- and the fraction they
   make up depends on <maxtime> and on how fast each solver returns when the
   guard fires, which is why those tables are not comparable between solvers.
   s_stop_seen is 0 until the guard has answered once, so a solver that never
   asks it (callnlopt_, which uses nlopt's own wall clock) reports "ran". */
static int    s_stop_seen;
static int    s_stopped_first;

/* ls_maxeval: the local search's own evaluation budget (<=0 if none/unknown). */
void ls_budget_reset(long ls_maxeval)
{
    /* NOT ls_wtime(): every call site runs the guard BEFORE the evaluation, so
       the reset -> first call interval is setup only -- microseconds, with no
       evaluation inside it. Timing it and calling the result "the cost of one
       evaluation" is what used to push the stride to 512 on the first call and
       leave the guard blind for 512 evaluations. A negative mark says "no
       timestamp yet" and makes the first call take no sample at all. */
    s_t_last     = -1.0;
    s_calls      = 0;
    s_last_calls = 0;
    s_next_check = 1;
    s_stride     = 1;
    s_ema_dt     = -1.0;
    s_maxeval    = ls_maxeval;
    s_checkpoints = 0;
    s_samples    = 0;
    s_stop_seen     = 0;
    s_stopped_first = 0;
    /* Every local search starts here, so this is where the GLOBAL guard learns
       that the interval it has open is about to hold a search: see
       budget_global_forget_interval. */
    budget_global_forget_interval();
}

/* 1 when the local search armed by the last ls_budget_reset actually ran: the
 * guard did not stop it on the first question, or was never asked. See
 * s_stop_seen above. Read by improvelocalsolver_ (output.c) for the `ran`
 * column of the LS_AUDIT rows. */
int ls_budget_search_ran(void)
{
    return s_stopped_first ? 0 : 1;
}

/* The flag above is set by ls_budget_stop, so it only ever describes a search
 * that consulted the guard. callnlopt_ does not: nlopt bounds itself with
 * nlopt_set_maxtime, and when what is left of the run budget is too short to be
 * worth a search at all, callnlopt_ hands the point straight back without
 * creating the nlopt object. That is a search that never ran, and it has to say
 * so, or its LS_AUDIT row lands in the denominator of `improved %` as a search
 * that ran and improved nothing -- the very miscount the `ran` column exists to
 * remove. Call it AFTER ls_budget_reset, which clears both flags. */
void ls_budget_mark_search_skipped(void)
{
    s_stop_seen     = 1;
    s_stopped_first = 1;
}

/* Test hook: clock reads taken by ls_budget_stop since the last reset. */
long ls_budget_debug_checkpoints(void) { return s_checkpoints; }

/* Start the clock the budget checks below measure against.
 *
 * They all compute elapsed = ls_wtime() - exp->execution.initTIME, so that
 * field has to hold a reading of THIS clock. Under MPI the eSS methods set it
 * themselves from MPI_Wtime, which is what ls_wtime() returns there, and the
 * two agree; the sequential methods set nothing at all, and the field still
 * held whatever malloc handed over. Writing it here keeps the mark and the
 * checks on one clock by construction, whichever build this is. */
void ls_budget_mark_start(void *exp_)
{
    experiment_total *exp = (experiment_total *) exp_;
    exp->execution.initTIME = ls_wtime();
}

/* Remaining global time (seconds) minus a safety reserve, clamped at 0.
 * Used to arm nlopt's native nlopt_set_maxtime (no per-eval overhead). */
double ls_budget_time_left(void *exp_, double t_safety)
{
    experiment_total *exp = (experiment_total *) exp_;
    double maxtime = exp->test.maxtime;
    if (maxtime <= 0.0) return 1.0e30;             /* no time limit */
    double elapsed = ls_wtime() - exp->execution.initTIME;
    double tl = maxtime - elapsed - t_safety;
    return tl > 0.0 ? tl : 0.0;
}

/* The maxtime to hand nlopt_set_maxtime, given what ls_budget_time_left above
 * has left. TWO ANSWERS ONLY: a positive number of seconds, or -1.0 meaning
 * "do not run this local search at all".
 *
 * There is no third answer in which nlopt is handed a non-positive limit,
 * because that is not a short limit -- it is NO limit. The vendored manual,
 * lib/nlopt/share/man/man3/nlopt.3:596-606:
 *
 *     nlopt_result nlopt_set_maxtime(nlopt_opt opt, double maxtime);
 *     Stop when the optimization time (in seconds) exceeds maxtime. (This is
 *     not a strict maximum: the time may exceed maxtime slightly, depending
 *     upon the algorithm and on how slow your function evaluation is.)
 *     Criterion is disabled if maxtime is non-positive.
 *
 * ls_budget_time_left clamps at 0.0, so callnlopt_ used to arm exactly that
 * disabled criterion on precisely the local searches that most needed a limit:
 * the ones eSS starts when the run budget is already spent. On VEP P1, where
 * one finite-difference gradient costs 85 s, that is the shape of the LBFGS and
 * VAR1 overruns of up to 63 s past <maxtime> measured in task 2.8
 * (internal note 2026-09-12-phase2-smoke).
 *
 * The floor is not cosmetic either. NLopt checks its clock BETWEEN evaluations
 * (the manual says so: the time may exceed maxtime "depending ... on how slow
 * your function evaluation is"), so a cap of a few milliseconds buys nothing --
 * the search still pays one whole evaluation before the limit is consulted.
 * Under LS_MIN_LOCAL_TIME the honest answer is not to start.
 *
 * The boundary is CLOSED, `remaining <= LS_MIN_LOCAL_TIME`: the caller has
 * already subtracted LS_T_SAFETY, so half a second left IS the reserve, not
 * spare time. Pinned by test_ls_budget_clock.c so it cannot drift.
 *
 * The 1.0e30 "no time budget configured" sentinel passes through untouched;
 * recognising it and arming no limit on purpose is the caller's decision, and a
 * different one from "the budget is spent". */
double ls_budget_nlopt_maxtime(double remaining)
{
    if (remaining <= LS_MIN_LOCAL_TIME) return -1.0;
    return remaining;
}

/* The stride schedule BOTH guards use: how many calls may pass before the
 * clock is read again.
 *
 *   samples  intervals timed so far that really enclosed evaluations. Every
 *            call site runs the guard BEFORE the evaluation, so the first
 *            interval a guard can measure is setup only; with fewer than two
 *            real samples there is no cost estimate worth betting hundreds of
 *            evaluations on, and the guard checks every call. Two calls of
 *            overhead, once.
 *   frac     fraction of the budget (time or evaluations) already spent.
 *
 * One function rather than two copies: the two guards had drifted already --
 * the local one was fixed in 33df4b8 and the global one kept seeding its
 * schedule from a setup gap. */
static long ls_stride_schedule(long samples, double ema_dt, double frac,
                               double maxtime, double elapsed)
{
    long stride;
    if (samples < 2) {
        stride = 1;
    } else {
        /* baseline stride from eval cost: cheap -> large (minimal overhead) */
        long base;
        if      (ema_dt >= 0.05)   base = 4;     /* heavy   (>=50 ms) */
        else if (ema_dt >= 0.005)  base = 32;    /* medium  (>=5 ms)  */
        else if (ema_dt >= 5.0e-5) base = 128;   /* light   (>=50 us) */
        else                       base = 512;   /* ultra-light (BBOB) */

        /* ramp up frequency near the end (time or evals) */
        if      (frac >= 0.98) stride = 1;
        else if (frac >= 0.90) stride = base / 8;
        else if (frac >= 0.75) stride = base / 2;
        else                   stride = base;
    }
    if (stride < 1) stride = 1;

    /* A stride of N leaves the guard unable to react for N * ema_dt seconds,
     * and that blind window must stay small against the time still left --
     * bounded here at a tenth of it. The `frac` ramp above does not do this on
     * its own: it looks at the fraction of the budget spent, not at how much
     * wall clock the stride it hands out is worth, so 32 calls of a 20 ms
     * objective (0.64 s) still applied with 0.06 s left on the budget.
     *
     * The cap is only as good as ema_dt, which is a two-sample EMA the first
     * time it is consulted: if those first evaluations happened to be cheaper
     * than the ones that follow, the window this allows can exceed a tenth of
     * the remaining budget once, until the next checkpoint re-measures and the
     * following stride is cut. It bounds the systematic case, not a single
     * mis-estimated interval. */
    if (maxtime > 0.0 && ema_dt > 0.0) {
        double cap = 0.1 * (maxtime - elapsed) / ema_dt;
        if (cap < (double) stride) stride = (cap >= 1.0) ? (long) cap : 1;
    }
    return stride;
}

/* THE RESERVE BOTH GUARDS KEEP, and the two caps that stop it eating the run.
 *
 * It is two things added together and only one of them scales with the
 * problem: `2 * ema` is "one more evaluation would not finish in time", which
 * is the whole point of the guard; t_safety is a flat flush-and-return
 * allowance (GLOBAL_T_SAFETY = 3 s for the global phase, LS_T_SAFETY = 3 s at
 * the local-solver call sites), sized for a model whose evaluation costs
 * seconds.
 *
 * On a 3 s BBOB run that flat 3 s IS the budget: `elapsed >= maxtime - reserve`
 * was true on the very first call, every evaluation from then on came back as
 * the non-evaluable sentinel, the initial population was empty, and the run
 * died at create_refset having evaluated nothing -- a healthy run destroyed by
 * a guard meant to protect it (job 9745901_2). So the flat part is capped at a
 * twentieth of the budget.
 *
 * The `2 * ema` term is not covered by that cap, and it can be arbitrarily
 * large: one evaluation of PEtab v4.0.0 costs ~12 s, so on a 10 s budget the
 * reserve alone would be 24 s and every evaluation after the first would be
 * skipped -- again from the first timed checkpoint. The WHOLE reserve is
 * therefore capped at half the budget: whatever the objective costs, the guard
 * can cut the tail of a run and never more than its second half.
 *
 * Both caps are a function of maxtime only, so a run with no time budget
 * (maxtime <= 0) never reaches this: the callers do not ask.
 *
 * One function rather than two copies. The local guard kept the uncapped flat
 * reserve after the global one was fixed, which is the same defect in the same
 * file: a local search started with a maxtime below its LS_T_SAFETY saw
 * "budget already spent" on its first question. */
static double ls_budget_reserve(double t_safety, double ema, double maxtime)
{
    double flush   = (t_safety < 0.05 * maxtime) ? t_safety : 0.05 * maxtime;
    double reserve = flush + 2.0 * (ema > 0.0 ? ema : 0.0);
    double cap     = 0.5 * maxtime;
    return (reserve < cap) ? reserve : cap;
}

/* Per-eval guard. Returns 1 when the local search should abort because another
 * evaluation would not safely finish before the time budget (maxtime - safety),
 * or the eval budget is essentially spent.
 *
 * ls_budget_stop is a two-line wrapper around it so that the FIRST verdict of a
 * local search is recorded on every one of the five return paths below, rather
 * than at four of them and not the fifth the next time one is added. */
static int ls_budget_stop_verdict(void *exp_, double t_safety)
{
    experiment_total *exp = (experiment_total *) exp_;

    s_calls++;
    if (s_calls < s_next_check) return 0;          /* between checkpoints: counter only */

    double now = ls_wtime();
    s_checkpoints++;
    if (s_t_last > 0.0 && s_calls > s_last_calls) {
        double dt_per = (now - s_t_last) / (double)(s_calls - s_last_calls);
        s_ema_dt = (s_samples == 0) ? dt_per : 0.3 * dt_per + 0.7 * s_ema_dt;
        s_samples++;
    }
    s_t_last     = now;
    s_last_calls = s_calls;

    double maxtime = exp->test.maxtime;

    /* proximity to the end of the budget: max of time- and eval-fraction */
    double frac    = 0.0;
    double elapsed = 0.0;
    if (maxtime > 0.0) {
        /* Capped, like the global guard's: see ls_budget_reserve. */
        double reserve = ls_budget_reserve(t_safety, s_ema_dt, maxtime);
        elapsed = now - exp->execution.initTIME;
        if (elapsed >= maxtime - reserve) return 1;      /* can't fit another eval */
        double ft = elapsed / maxtime;
        if (ft > frac) frac = ft;
    }
    if (s_maxeval > 0) {
        if (s_calls >= s_maxeval - s_stride) return 1;   /* eval budget essentially spent */
        double fe = (double) s_calls / (double) s_maxeval;
        if (fe > frac) frac = fe;
    }
    if (maxtime <= 0.0 && s_maxeval <= 0) { s_next_check = s_calls + 256; return 0; }

    long stride = ls_stride_schedule(s_samples, s_ema_dt, frac, maxtime, elapsed);

    s_stride     = stride;
    s_next_check = s_calls + stride;
    return 0;
}

int ls_budget_stop(void *exp_, double t_safety)
{
    int stop = ls_budget_stop_verdict(exp_, t_safety);

    /* The first answer, and only the first: a search stopped later did run. */
    if (!s_stop_seen) {
        s_stop_seen = 1;
        s_stopped_first = stop;
    }
    return stop;
}

/* --------------------------------------------------------------------------
 * Fortran entry points.
 *
 * dhc and misqp are the only two local solvers with no C wrapper of their own:
 * they run the objective straight from Fortran, and so they were the only two
 * with no time cap at all. dhc stopped on `numeval .GE. budget` and on the MPI
 * migration test; misqp on `nfunc .GE. evals_per_iter`, and only on its
 * ifail = -1 path. Both call the guard above through these shims.
 *
 * Nothing in this code base declares bind(C) interfaces for the C side, so the
 * convention is the traditional one: lower-case name with a trailing
 * underscore and every argument by reference. `exp` is the TYPE(C_PTR) dummy
 * the eSS chain passes around, which is storage-associated with the
 * experiment_total itself (it is the dummy of a C-called entry point, see
 * sscattersearch), so it arrives here AS the struct pointer -- exactly as in
 * getdistcriteria_ and chargelsevalmax_.
 *
 * MIND THE TYPES: ls_budget_reset takes a long, but what Fortran passes is
 * local_solver_vars%evals_per_iter, a plain 4-byte INTEGER
 * (scattersearchtypes.f90:40). A long* facing it would read four bytes of
 * garbage in the high half, so the shim takes int* and widens here.
 * -------------------------------------------------------------------------- */

/* Returns non-zero when the Fortran local search must stop now. */
int lsbudgetstop_(void *exp, double *t_safety)
{
    return ls_budget_stop(exp, *t_safety);
}

/* Arms the guard for one local search, with that search's evaluation cap. */
void lsbudgetreset_(int *maxeval)
{
    ls_budget_reset((long) *maxeval);
}

/* --------------------------------------------------------------------------
 * Global-phase guard.
 *
 * The eSS global loop only checks its stopping criteria BETWEEN iterations
 * (stoppingcriteriamodule -> asynchronousstoppingcriteriaess_), so with heavy
 * objectives a single iteration or the initial population can overrun the wall
 * clock, or overshoot the evaluation budget, before the next check. This guard
 * is called from the evaluation entry points themselves; once the budget is
 * spent it LATCHES and every subsequent call returns 1, so the caller skips the
 * expensive objective and returns a penalty instead. Remaining evaluations then
 * become instant and the normal between-iteration stop fires immediately —
 * bounding the overrun to ~one evaluation without touching the Fortran loop.
 *
 * Budget semantics MIRROR asynchronousstoppingcriteriaess_ exactly:
 *     evals:  local_evals * evaluating_processes(exp) >= execution.maxfunevals
 *     time:   elapsed              >= test.maxtime
 * so this guard can only ever trip at (or marginally before) the point where
 * eSS itself would stop — never earlier, i.e. no false positives that would
 * truncate a healthy run.
 *
 * EXCEPT FOR saCeSS AND COSHADE (versions 3 and 8), whose evaluation bound is
 * not this latch but the gate of the count section at the end of this file.
 * Their <maxevaluation> is the run's total over all ranks, and their stop
 * compares the total as each rank knows it -- its own count plus the counts the
 * others sent (budget_count_*) -- with it, between iterations. The `calls *
 * evaluating ranks` latch extrapolated one fast rank to all of them and refused
 * every later evaluation, inside a population or a local search: saCeSS at 4
 * ranks spent 0.45 of a 3000 budget (2026-11-18). So for them maxevals is read
 * as 0 in the verdict below -- no evaluation latch, and no evaluation fraction
 * in the checkpoint schedule, which would only read a clock that has no
 * evaluation test behind it -- and budget_global_exhausted asks the gate
 * (budget_count_gate, "THE BOUND INSIDE AN ITERATION") before the verdict: once
 * the initial population is in, a worker evaluates only while the run's total
 * as it knows it is below the budget, and a refusal there latches nothing.
 * Every other method keeps the guard exactly as it was: the same formula, the
 * same refusal of the E-th call, the same schedule.
 *
 * Thread safety: the evaluation entry points may run on OpenMP worker threads
 * (test.bench.openmp == 1 for AMIGO), so the counter uses a relaxed atomic and
 * the latch is a plain int (aligned word write/read is atomic on x86-64).
 * Races on the EMA/stride bookkeeping are benign: worst case a checkpoint is
 * taken one call early or late.
 * -------------------------------------------------------------------------- */

#include <float.h>

/* The value a skipped evaluation reports.
 *
 * DBL_MAX, not the finite 1.0e30 it used to be. The guard does not evaluate the
 * point; the honest report is therefore the one the PEtab seam and the AMIGO
 * layer already make for a point they could not evaluate, and the single
 * predicate that recognises it -- evaluation_failed in common_functions.f90 --
 * tests ABS(value) >= HUGE(1d0). A finite 1.0e30 sailed through that predicate,
 * so every skipped point entered the reference set as a real (very bad) cost:
 * with the guard on, AMIGO B2 at maxtime = 25 went from 4,338 evaluations to
 * 196,934 and fbest from 807.9 to 897.4 -- WORSE than with no guard at all, and
 * the whole case for keeping the guard off. Reported as DBL_MAX the skipped
 * point is counted in EVALUATION FAILED, stays out of the refset, and cannot
 * displace a real incumbent. */
#define BUDGET_PENALTY DBL_MAX

/* State of the global guard. At file scope rather than inside the function so
 * that budget_global_reset can clear it: g_calls in particular is compared
 * against execution.maxfunevals, and a BBOB suite runs many problems and
 * repetitions in one process -- with the counter never cleared, run 2 started
 * with run 1's evaluations already spent and was skipped entirely. */
static volatile int g_latched   = 0;
/* WHY it latched: BUDGET_LATCH_EVALS or BUDGET_LATCH_TIME, 0 while it has not.
 *
 * The eSS stopping test asks for it. Its own tests run in the other order --
 * `nfuneval >= maxeval` before `cputime >= maxtime` -- so a run stopped by the
 * TIME guard reported the EVALUATION stop: the skipped evaluations come back at
 * ~40,000/s, a finite <maxevaluation> is exhausted inside the reserve window,
 * and the banner said "maximum number of evaluations" on a run that ran out of
 * time. The reason is recorded where the latch is set and nowhere else. */
static volatile int g_latch_why = 0;
static double       g_init_seen = -1.0;
static long         g_calls = 0, g_last = 0, g_next = 1;
static double       g_tlast = -1.0, g_ema = -1.0;
/* Intervals timed so far that really enclosed evaluations -- the same rule
 * 33df4b8 gave ls_budget_stop. This guard is called BEFORE the evaluation too,
 * so its first checkpoint takes no sample at all and the schedule used to be
 * decided with g_ema still at -1.0: that reads "ultra-light" and handed out a
 * 512-call stride before a single evaluation had been timed. On an ODE
 * objective of a second per evaluation that is eight minutes in which the time
 * budget cannot be noticed. */
static long         g_samples = 0;
/* -1 = LSBUDGET_GLOBAL not read yet. Cached: this is the hottest path in the
 * library and getenv walks environ. */
static int          g_enabled = -1;
/* 1 while the solve is saCeSS's or COSHADE's: <maxevaluation> is the run's
 * total and this guard has no evaluation latch (see the head of this section).
 * Set by budget_count_configure, which every MPI method calls first thing on
 * every rank; never set in a sequential build or by any other method. */
static int          c_total = 0;
/* 1 on a worker of saCeSS or COSHADE between budget_count_open (after the
 * initial population) and budget_count_close (before the final refinement):
 * the evaluation bound of the count section is in force. Declared here
 * because budget_global_exhausted reads it on every evaluation; for every other
 * method it stays 0 and that read is all the bound costs. The gate itself is
 * at the end of the file, with the rest of the count. */
static volatile int c_gate_on = 0;
static int  budget_count_gate(int end_of_search);
static void budget_count_gate_undo(void);

/* EVALUATIONS THE GUARD SKIPPED, this run, this process.
 *
 * A skipped point is not an evaluation: nothing was computed, no objective was
 * called, and the only thing it costs is the loop iteration that asked. Counted
 * in TOTAL EVALUATIONS and in EVALUATION FAILED -- which is where it used to
 * go -- it swamps both: a PEtab v4.0.0 run at maxtime 120 reported 112,648
 * total and 110,335 failed for ~2,313 real evaluations, and a finite
 * <maxevaluation> was spent by points that were never evaluated, at ~40,000 a
 * second, so the run stopped reporting an evaluation limit it had not really
 * reached. It gets its own counter and its own line in the final output.
 *
 * g_skipped is process-wide (the evaluation entry points run on OpenMP worker
 * threads for AMIGO, hence the relaxed atomic); g_last_skipped answers "was the
 * call THIS thread just made a skip", which is what ssm_evalfc needs in order
 * to tell a point the guard refused from a point the model could not evaluate,
 * without comparing anything against the penalty value. It is __thread for the
 * same reason the counter is atomic. */
static long          g_skipped = 0;
static __thread int  g_last_skipped = 0;
/* THE EVALUATION THAT ENDS A LOCAL SEARCH, armed by its caller for this thread's
   next call (lsbudgetendofsearch_): see budget_global_exhausted. __thread for
   the same reason as g_last_skipped. */
static __thread int  g_end_of_search = 0;

/* --------------------------------------------------------------------------
 * A DERIVATIVE EVALUATION IS NOT STARTED WHEN IT CANNOT END BY <maxtime>.
 *
 * The guards decide BEFORE an evaluation and cannot stop one in flight, and the
 * reserve they keep -- the flush allowance plus twice the moving mean of one
 * evaluation -- is sized for the run's mean evaluation. An evaluation that
 * computes derivatives can cost a hundred or a thousand of those: on PLANG
 * 4.0.0 a cost takes 0.1-0.2 s, a gradient 26-32 s and a cost with its
 * Jacobian 154-164 s. The one a local search started a few seconds before
 * <maxtime> carried the run past it by its whole length: fides.gn's final
 * refinement, started at ~597 s, ended 141-160 s past a 600-s <maxtime>, and
 * nl2sol.dn2gb on AMIGO B2 187 s past it on one Jacobian (S1, 2026-10-22). What
 * it computed was not credited -- the anytime record keeps a value only if its
 * evaluation ended by <maxtime> -- and the run held its core for the length of
 * the evaluation.
 *
 * Each call site of such an evaluation asks first, right after the ordinary
 * guard: calcj_ (NL2SOL's Jacobian), fides_eval_cb when fides asks for the
 * derivatives (a gradient, or the Jacobian of the Gauss-Newton Hessian), and
 * fitnessfunction_nlopt for nlopt.LBFGS and nlopt.VAR1 (a gradient). The answer
 * is no when the time left before <maxtime> is shorter than the last evaluation
 * of the same kind took in this run -- the best estimate there is of what this
 * one will take: the same model and derivatives at a nearby point. Refused, the
 * call site answers as on a spent budget: the search ends at its best point,
 * and the evaluation that hands it to the method is made if it fits
 * (budget_global_exhausted). Per kind, because the kinds cost differently
 * (PEtab's adjoint gradient against its forward Jacobian); per run, because
 * budget_global_reset forgets them, as it does the global guard's estimate. The
 * first derivative evaluation of a run has nothing to go by and is made. A run
 * with no <maxtime> is never refused one, so a run bounded by evaluations does
 * what it did, bit for bit -- nothing here is read but the clock. */
static double s_deriv_last[LS_DERIV_KINDS] = { -1.0, -1.0, -1.0 };   /* s; < 0: none timed this run */
static double s_deriv_t0[LS_DERIV_KINDS]   = { -1.0, -1.0, -1.0 };   /* the start of the one in flight */

static void ls_budget_deriv_forget(void)
{
    int k;
    for (k = 0; k < LS_DERIV_KINDS; k++) {
        s_deriv_last[k] = -1.0;
        s_deriv_t0[k]   = -1.0;
    }
}

int ls_budget_deriv_refuse(void *exp_, int kind)
{
    experiment_total *exp = (experiment_total *) exp_;
    double now;

    if (kind < 0 || kind >= LS_DERIV_KINDS || exp == NULL) return 0;
    now = ls_wtime();
    if (exp->test.maxtime > 0.0 && s_deriv_last[kind] > 0.0 &&
        exp->test.maxtime - (now - exp->execution.initTIME) < s_deriv_last[kind]) {
        s_deriv_t0[kind] = -1.0;
        return 1;
    }
    s_deriv_t0[kind] = now;
    return 0;
}

void ls_budget_deriv_done(int kind)
{
    if (kind < 0 || kind >= LS_DERIV_KINDS || s_deriv_t0[kind] < 0.0) return;
    s_deriv_last[kind] = ls_wtime() - s_deriv_t0[kind];
    s_deriv_t0[kind] = -1.0;
}

double ls_budget_deriv_debug_last(int kind)
{
    return (kind < 0 || kind >= LS_DERIV_KINDS) ? -1.0 : s_deriv_last[kind];
}

/* Arms the global guard for one run. Called once per run from main_file.c,
 * beside the reset of execution.failevals, and by the tests. */
void budget_global_reset(void)
{
    g_latched   = 0;
    g_latch_why = 0;
    g_init_seen = -1.0;
    g_calls = 0; g_last = 0; g_next = 1;
    g_tlast = -1.0; g_ema = -1.0;
    g_samples = 0;
    g_enabled = -1;
    g_skipped = 0;
    g_end_of_search = 0;
    /* the lengths of the derivative evaluations are this run's too */
    ls_budget_deriv_forget();
    /* THIS THREAD'S flag only: g_last_skipped is __thread, so the copies
     * belonging to the OpenMP workers are not cleared here. That is harmless
     * -- every entry point rewrites the flag before anything reads it, so a
     * worker's stale copy cannot outlive its next call -- but the line reads
     * like a process-wide clear and is not one. */
    g_last_skipped = 0;
}

/* Called by the evaluation entry points (evaluationinterface.c) on the two
 * paths the guard decides between: mark_skipped for the point it refused,
 * mark_evaluated for the one it let through. */
void ls_budget_mark_skipped(void)
{
    g_last_skipped = 1;
    __atomic_add_fetch(&g_skipped, 1, __ATOMIC_RELAXED);
}

void ls_budget_mark_evaluated(void) { g_last_skipped = 0; }

/* 1 when the evaluation this thread has just made was skipped by the guard. */
int ls_budget_last_skipped(void) { return g_last_skipped; }

/* Evaluations this process skipped since the last budget_global_reset. */
long ls_budget_skipped_count(void)
{
    return __atomic_load_n(&g_skipped, __ATOMIC_RELAXED);
}

/* Why the global guard latched: 0 not latched, BUDGET_LATCH_EVALS,
 * BUDGET_LATCH_TIME. Read by the eSS stopping test through the Fortran shim
 * below, so that a run the guard stopped reports the criterion the guard
 * actually hit. */
int budget_global_latched_why(void) { return g_latched ? g_latch_why : 0; }

/* ON BY DEFAULT; LSBUDGET_GLOBAL=0 opts out (see the verdict below). One cached
 * read for both its readers: the verdict, and budget_count_configure, which
 * turns the evaluation bound of saCeSS and COSHADE off with the rest of the
 * guard. budget_global_reset clears the cache, so a run reads it afresh. */
static int global_guard_enabled(void)
{
    if (g_enabled < 0) {
        const char *e = getenv("LSBUDGET_GLOBAL");
        g_enabled = (e && *e == '0') ? 0 : 1;
    }
    return g_enabled;
}

static int budget_global_verdict(void *exp_, double t_safety)
{
    experiment_total *exp = (experiment_total *) exp_;

    /* ON BY DEFAULT; LSBUDGET_GLOBAL=0 opts out.
     *
     * It was off, on the evidence that skipping the evaluation did not stop the
     * eSS loop but made it spin on penalties. That evidence was about the
     * PENALTY, not about the guard: a finite 1.0e30 is a cost, so the skipped
     * points were admitted to the refset and displaced the real incumbent.
     * BUDGET_PENALTY is DBL_MAX now, which every "was this evaluation usable"
     * test in the library rejects, so the spin is bounded by the between-
     * iteration stop and costs only failed evaluations, not quality.
     *
     * What it buys: the eSS global loop checks its stopping criteria only
     * BETWEEN iterations, so on the PEtab v4.0.0 model (~12 s per evaluation)
     * one iteration or one initial population runs far past <maxtime> and the
     * queue wall kills the job inside it. Off by default, the default run is
     * the one that overruns.
     *
     * Only an explicit "0" disables: an empty or malformed value leaves the
     * guard armed, because losing a whole queue slot is worse than the guard. */
    if (!global_guard_enabled()) return 0;

    /* A new run resets initTIME: release the latch, or the later repetitions
       or problems of the same process would be skipped entirely. */
    if (exp->execution.initTIME != g_init_seen) {
        g_init_seen = exp->execution.initTIME;
        g_latched = 0;
        g_latch_why = 0;
    }
    if (g_latched) return 1;                       /* fast path once tripped */

    double maxtime  = exp->test.maxtime;
    long   maxevals = exp->execution.maxfunevals;
    /* The ranks that EVALUATE IN THE LOOP, not the ranks that exist: on
       saCeSS, hyper and saCDE rank 0 never calls the objective, so NPROC here
       over-counted the spend by NPROC/(NPROC-1) and latched the guard that
       much early. One meaning for <maxevaluation>, in both of the places
       that spend it -- see evaluating_processes. (COSHADE's rank 0 does
       evaluate, the probe and tail rows of the initial population, but not in
       the loop.) For saCeSS and COSHADE maxevals is forced to 0 just below and
       nproc is never read, so the call is not made: this is the hottest path
       in the library. */
    int    nproc    = c_total ? 1 : evaluating_processes(exp);
    /* saCeSS and COSHADE: no evaluation latch, and no evaluation fraction in
       the schedule (see the head of this section). */
    if (c_total) maxevals = 0;
    if (maxtime <= 0.0 && maxevals <= 0) return 0; /* no budget at all */

    /* No g_stride. It was assigned at the bottom of this function and read
       nowhere, in this file or any other -- gcc says so: "variable 'g_stride'
       set but not used". It was a mirror of the local guard's s_stride, which
       IS read (the eval-budget test uses it to stop one stride early), so
       keeping a copy here only suggested the two guards were symmetric. The
       schedule they share lives in ls_stride_schedule; the stride in force is
       recoverable from g_next - calls. */

    long calls = __atomic_add_fetch(&g_calls, 1, __ATOMIC_RELAXED);

    /* Evaluation budget: the same expression asynchronousstoppingcriteriaess_
       uses, local count * the number of EVALUATING ranks. */
    if (maxevals > 0 && calls * (long) nproc >= maxevals) {
        g_latch_why = BUDGET_LATCH_EVALS; g_latched = 1; return 1;
    }

    if (calls < g_next) return 0;                  /* between checkpoints */

    double now = ls_wtime();
    if (g_tlast > 0.0 && calls > g_last) {
        double dt_per = (now - g_tlast) / (double)(calls - g_last);
        g_ema = (g_samples == 0) ? dt_per : 0.3 * dt_per + 0.7 * g_ema;
        g_samples++;
    }
    g_tlast = now;
    g_last  = calls;

    double frac    = 0.0;
    double elapsed = 0.0;
    if (maxtime > 0.0) {
        /* The reserve, and the two caps that stop it eating the run: see
         * ls_budget_reserve. */
        double reserve = ls_budget_reserve(t_safety, g_ema, maxtime);
        elapsed = now - exp->execution.initTIME;
        if (elapsed >= maxtime - reserve) {
            g_latch_why = BUDGET_LATCH_TIME; g_latched = 1; return 1;
        }
        double ft = elapsed / maxtime;
        if (ft > frac) frac = ft;
    }
    if (maxevals > 0) {
        double fe = (double)(calls * (long) nproc) / (double) maxevals;
        if (fe > frac) frac = fe;
    }

    /* The same schedule as the local guard, from the same function: seeded from
     * real evaluation intervals, ramped up near the end of the budget, and
     * never leaving the guard blind for more than a tenth of the time left. */
    long stride = ls_stride_schedule(g_samples, g_ema, frac, maxtime, elapsed);

    g_next   = calls + stride;
    return 0;
}

/* THE EVALUATION THAT ENDS A LOCAL SEARCH IS MADE WHEN IT FITS.
 *
 * A local search hands its result to the method through one cost evaluation
 * of it: ssm_local_filters re-evaluates what call_local_solver returned, and
 * finalize_algorithm the final refinement's. A search that ran into the end of
 * the run met the time latch there -- it latches at maxtime minus the reserve,
 * the flush allowance plus two evaluations' worth -- and that evaluation was
 * refused ("Stop local solver. Output Fx: ****"), so the run ended with /global
 * at the point from BEFORE the search. dhc's improvements, cost evaluations,
 * still reached the anytime record, and /global and the record disagreed;
 * nl2sol's, residual evaluations, reach the record only through this
 * evaluation and were lost from both. Measurement V, 2026-10-21, shade roulette at
 * 300 s: PLANG 4.0.0 /global 9997.41 against a record of -1292.14 (dhc from
 * 105 s to 296 s, then the refused evaluation), B5 8026.2 against 4848.4, B3
 * 559.86 against 394.78; both variants, every binary since the guard.
 *
 * The reserve exists for exactly this evaluation, so the two callers arm it
 * (lsbudgetendofsearch_, the statement before it) and the TIME latch lets it
 * through when the per-evaluation estimate says it ends by <maxtime>. Armed
 * by the callers rather than read off the timing: the guard cannot tell the
 * evaluation that ends a search from any other, and a local reserve made one
 * evaluation larger than the global one would hang on two estimates staying
 * ordered (the local guard's and this one's, measured on different calls).
 * The flag is per thread and lasts one call, whatever its answer. The
 * search's own evaluations are cut as before; an evaluation budget is the
 * budget; an evaluation that ends past <maxtime> all the same (the estimate is
 * an estimate) is in the anytime record with its time and is not credited.
 *
 * saCeSS AND COSHADE ASK THE EVALUATION BOUND FIRST (budget_count_gate, at the
 * end of this file), while it is open on this worker and the time latch is not
 * set. Before the verdict, so that a refused attempt never counts as a call of
 * the guard, moves its checkpoint schedule or enters its estimate; a refusal
 * there sets no latch and no reason (the stop stays the between-iteration test
 * on the same view), and the caller treats it as it treats the time guard's: no
 * evaluation, DBL_MAX, not counted. An admission the verdict then refuses on
 * time is taken back, so that the gate counts only evaluations that are made. */
int budget_global_exhausted(void *exp_, double t_safety)
{
    const int end_of_search = g_end_of_search;
    int stop, gate = 0;

    g_end_of_search = 0;
    if (c_gate_on && !g_latched) {                 /* every other method: one load and a branch */
        gate = budget_count_gate(end_of_search);   /* 1 counted, 0 inside a search, -1 refused */
        if (gate < 0) return 1;
    }
    stop = budget_global_verdict(exp_, t_safety);
    if (stop && end_of_search && g_latch_why == BUDGET_LATCH_TIME) {
        experiment_total *exp = (experiment_total *) exp_;
        double est = (g_ema > 0.0) ? g_ema : 0.0;
        if (ls_wtime() - exp->execution.initTIME + est <= exp->test.maxtime) stop = 0;
    }
    if (stop && gate > 0) budget_count_gate_undo();
    return stop;
}

/* A LOCAL SEARCH IS NOT A GLOBAL EVALUATION.
 *
 * g_ema, the cost of one evaluation that the reserve is built from, is the
 * wall time between two checkpoints of this guard over the global calls made
 * in between. The C local solvers -- nl2sol (calcr_, calcj_), fides, NLopt and
 * CMA-ES -- evaluate without calling this guard, so an interval that contains
 * one of their searches contains the whole search and only the few global
 * calls around it: a search of D seconds at a stride of k calls added
 * 0.3 * D / k to the estimate, i.e. 0.6 * D / k seconds to the reserve
 * (ls_budget_reserve caps it at maxtime / 2), and the run latched the time
 * guard that much before <maxtime>. What it refused then, with minutes to
 * spare, was the cost re-evaluation that ends every later local search
 * (localsolver.f90, after call_local_solver; finalize_algorithm), so the
 * search's result reached neither the incumbent nor the anytime record. The
 * 2026-10-20 natural campaign: eSS's last search refused in 5 of 10 B2 runs
 * with nl2sol against 1 of 10 with dhc, and in eLSHADE+'s roulette 11 of 24
 * when nl2sol ran last against 4 of 16 for dhc.
 *
 * ls_budget_reset, which every local search calls as it starts, calls this:
 * the open interval is dropped, the next checkpoint takes no sample and times
 * from there. dhc and misqp, which evaluate through this guard, lose one sample
 * and nothing else. WHEN the guard reads the clock (g_next) is untouched, so a
 * run with no time budget, or one that never comes near it, is unchanged. */
void budget_global_forget_interval(void)
{
    g_tlast = -1.0;
}

/* Penalty the callers should report for a skipped evaluation. */
double budget_penalty_value(void) { return BUDGET_PENALTY; }

/* Test hook: the estimate the reserve is built from, and the intervals it was
   built from. test_ls_budget_clock.c, case 10. */
double budget_global_debug_estimate(long *samples)
{
    if (samples != NULL) *samples = g_samples;
    return g_ema;
}

/* --------------------------------------------------------------------------
 * Fortran entry points of the global guard. Same convention as lsbudgetstop_
 * above: lower case, trailing underscore, everything by reference. All three
 * take no argument, so there is no long*-against-INTEGER hazard here; the one
 * that returns a count returns a C long, and the Fortran side declares it
 * INTEGER(C_LONG).
 * -------------------------------------------------------------------------- */

/* 1 when the evaluation this thread just made was skipped by the guard rather
 * than computed. ssm_evalfc asks before deciding whether to count the point in
 * EVALUATION FAILED -- the alternative, comparing the returned cost against the
 * penalty, would also catch the points a model genuinely cannot evaluate, which
 * report the same DBL_MAX on purpose. */
int lsbudgetlastskipped_(void) { return ls_budget_last_skipped(); }

/* Why the global guard has latched: 0 / BUDGET_LATCH_EVALS / BUDGET_LATCH_TIME.
 * check_stopping_criteria reports the matching stop code. */
int lsbudgetlatchedwhy_(void) { return budget_global_latched_why(); }

/* Evaluations this process skipped since the run was armed. */
long lsbudgetskipped_(void) { return ls_budget_skipped_count(); }

/* The next evaluation this thread makes is the one that ends a local search:
   the re-evaluation of its result (ssm_local_filters, localsolver.f90) or of the
   final refinement's (finalize_algorithm). See budget_global_exhausted. */
void lsbudgetendofsearch_(void) { g_end_of_search = 1; }

/* --------------------------------------------------------------------------
 * THE RUN'S DEADLINE, FOR AN EVALUATION IN PROGRESS.
 *
 * Every guard above decides BEFORE an evaluation, and none can end one that
 * has started: one AMIGO gradient on BioPreDyn B4 integrated its forward
 * sensitivities for minutes (the step size collapsed to 1e-12, to 1e-323), a
 * cost evaluation can take a minute (a state solve collapsed the same way),
 * and the run went on past <maxtime> and past its queue limit with it
 * (internal note 2026-10-22-amigo-time-bound). An objective that integrates
 * can be asked mid-solve whether to go on: the AMIGO library asks
 * ls_budget_deadline_passed every few dozen calls of its right-hand side
 * (amigo_set_time_guard, registered by amigo_dl_open) and abandons the solve on
 * a yes, which makes the point one it could not evaluate.
 *
 * The deadline is <maxtime> itself, on the clock and from the start every
 * guard here uses (ls_wtime() - execution.initTIME, read at each question:
 * the MPI methods re-mark initTIME after execute_Solver did). An evaluation
 * that ends by <maxtime> is untouched, and one that could not is cut there: it
 * would not be credited anyway -- the anytime record keeps a value only if its
 * evaluation ended by <maxtime> -- and the run no longer waits for it. It is
 * armed for the length of one run (execute_Solver, around the method), so an
 * evaluation outside a run -- the set-up, --derivcheck, a probe -- is never
 * cut, and a run with no <maxtime> never sees it. Nothing but the clock is
 * read: until the deadline a run does what it did, bit for bit.
 *
 * s_deadline_said_yes is this thread's "a yes was given" since the last
 * ls_budget_deadline_take_stop: the evaluation entry point clears it before
 * calling the objective and takes it after, and so knows that what came back
 * was cut and not computed (benchmark_amigo_dl.c). __thread for the reason
 * g_last_skipped is: the AMIGO entry points can run on OpenMP workers.
 * -------------------------------------------------------------------------- */
static void *volatile s_deadline_exp = NULL;
static __thread int   s_deadline_said_yes = 0;

void ls_budget_deadline_arm(void *exp_) { s_deadline_exp = exp_; }
void ls_budget_deadline_disarm(void)    { s_deadline_exp = NULL; }

int ls_budget_deadline_passed(void)
{
    experiment_total *exp = (experiment_total *) s_deadline_exp;

    if (exp == NULL || !(exp->test.maxtime > 0.0)) return 0;
    if (ls_wtime() - exp->execution.initTIME < exp->test.maxtime) return 0;
    s_deadline_said_yes = 1;
    return 1;
}

int ls_budget_deadline_take_stop(void)
{
    int said = s_deadline_said_yes;
    s_deadline_said_yes = 0;
    return said;
}

/* --------------------------------------------------------------------------
 * saCeSS AND COSHADE: THE RUN'S TOTAL NUMBER OF EVALUATIONS, AS THIS RANK
 * KNOWS IT.
 *
 * SCOPE. Versions 3 (saCeSS) and 8 (COSHADE), the two methods the campaigns
 * compare, and nothing else. chargecooperativeparametersfortran_ tells
 * budget_count_configure the version at the start of every solve, on every
 * rank, before any evaluation. For any other version it sets c_total and
 * c_armed to 0 and every function below is a no-op: budget_count_sync returns
 * the rank's own count without an MPI call, budget_count_open returns at once
 * (so the evaluation bound below never opens), budget_count_end_solve waits
 * nothing, and the stop (asynchronousstoppingcriteriaess_), the run-time guard
 * and the local searches do exactly what they did. A sequential build never
 * calls it.
 *
 * For saCeSS and COSHADE <maxevaluation> is the total number of objective
 * evaluations of a run, summed over all ranks. No rank sees the others'
 * counters, so each keeps a VIEW: its own count plus the last count every
 * other rank sent it. Counts are absolute and only grow during a solve
 * (nfuneval is zeroed at method start and only ever incremented), so a late,
 * lost or reordered message is harmless -- the next one supersedes it, merged
 * with max -- and the view is a LOWER bound of the true total: no rank can stop
 * early on evaluations. What a rank can do is stop late, by the evaluations its
 * view had not seen yet; the stop is tested between iterations, and what an
 * iteration may evaluate past the budget is bounded by the gate of THE BOUND
 * INSIDE AN ITERATION, below.
 *
 * HOW OFTEN A RANK TELLS THE OTHERS. It sends its count once it has made
 * `stride` evaluations since its last send,
 *
 *     stride = max(1, floor(R / (BUDGET_COUNT_C * W))),
 *
 * R the budget its view says is left and W the number of evaluating ranks
 * (evaluating_processes, NPROC - 1 for both methods). Far from the end that is
 * rare -- a run bounded by time, whose <maxevaluation> is 1e10, never sends at
 * all and pays BUDGET_DRAIN_EMPTY (3) MPI_Iprobes per check -- and the stride
 * shrinks with R: about C ln(E / W) sends per rank and peer while it is above 1,
 * and over the last stretch, where it is 1, a send at every check. A CHECK
 * (count_exchange) is made at the stop test, once per iteration; before each
 * local search (ssm_local_filters); when the bound opens; and inside an
 * iteration whenever the gate refreshes its view (below), which is what keeps
 * the views fresh as the budget left shrinks. A rank whose own test has just
 * tripped sends its final count at once, whatever the stride, and so does a
 * rank whose view has just reached the budget (a crosser, below).
 *
 * WHO LISTENS. The ranks that decide the evaluation stop: every rank but rank
 * 0, which in both methods runs the master loop and does not evaluate in it.
 * Rank 0 is never sent to and never probes. COSHADE's rank 0 evaluates the
 * probe and tail rows of the collective initial population, and every rank
 * learns every rank's count of that population at once, from the Allgather
 * with which budget_count_open opens the bound; saCeSS's rank 0 evaluates
 * nothing.
 *
 * HOW. Point-to-point on MPI_COMM_WORLD (the star topology's communicator,
 * so idp is the WORLD rank), tag BUDGET_COUNT_TAG, one MPI_LONG per message
 * (a negative one is a flagged count, below), and only on the thread that
 * configured the solve, outside any OpenMP team (on_main_thread): the stop,
 * ssm_local_filters and the gate's refreshes run there, and OpenMP team threads
 * never make an MPI call. One send buffer and one request per peer, for the
 * life of the process: a peer is sent to only when its previous send has
 * completed (MPI_Test), and skipped this time otherwise -- the next absolute
 * count supersedes the one not sent, and the buffer under a pending send is
 * never touched. A send is pending because the peer has not received for a
 * while (testing again after more progress completed none of 1904 such skips
 * at dimension 1759); when the sender sends nothing more -- it has become a
 * follower or left the loop -- nothing supersedes it, and that peer learns the
 * run is over from the stop signal instead (A WORKER THE RUN HAS LEFT BEHIND,
 * below). At the end of every parallel solve execute_Solver's sentinel
 * drain receives whatever is still in flight (it takes every tag), and
 * budget_count_end_solve waits the requests: no message and no request
 * outlives the solve, so a suite's next solve cannot see this one's counts.
 *
 * All the state is here rather than in experiment_total: a field there is a
 * change to structure_paralleltestbed.h, its Fortran mirror and a full
 * rebuild, and the sequential build, which has no MPI, compiles this file too.
 * -------------------------------------------------------------------------- */

/* --------------------------------------------------------------------------
 * THE BOUND INSIDE AN ITERATION.
 *
 * The stop above is decided between iterations only, so a worker overran
 * <maxevaluation> by whatever its current iteration evaluated, and at high
 * dimension that is a whole saCeSS iteration or COSHADE generation: 1.92 E,
 * 2.88 E and 4.70 E on the cases measured on 2026-11-19. So, while the bound is
 * open, the evaluation path itself asks a gate (budget_count_gate, from
 * budget_global_exhausted) before every evaluation of a worker:
 *
 *  - OPEN AFTER THE INITIAL POPULATION, CLOSED BEFORE THE FINAL REFINEMENT
 *    (budget_count_open / budget_count_close, sacess.f90 and coshade.f90). The
 *    initial population is never cut, so NP0, the refset sizing and COSHADE's
 *    collective initialisation are what they were; the refinement keeps its
 *    whole <evalmax>.
 *  - ONE COMPARISON PER EVALUATION. An evaluation is admitted while the view
 *    is below E. The view is not re-read at every evaluation: the gate counts
 *    its admissions with one relaxed atomic add and compares the count with a
 *    threshold, and every s = max(1, floor((E - view) / (4 W))) of its own
 *    admissions it REFRESHES the view through an exchange. The interval shrinks
 *    as the budget left does, so the views converge as the end nears. A worker
 *    that is slow or descheduled would refresh too rarely by count alone, so
 *    when the evaluation budget can bind before <maxtime> the gate also arms a
 *    deadline -- the time the run needs to spend a quarter of what is left, at
 *    the rate it has been spending -- and refreshes once it has passed. A run
 *    bounded by time never arms it (its s is about E / (4 W) and the deadline
 *    test is false), so it neither refreshes nor reads a clock on this path.
 *  - THE MAIN THREAD REFRESHES, A TEAM USES A SHARE. Only the thread that
 *    configured the solve, outside any OpenMP team, makes the exchange. A team
 *    (AMIGO's OpenMP children) admits up to the worker's share of what was
 *    left, ceil((E - view) / W), taken at the last refresh.
 *  - EVERY OTHER CHECK RE-ANCHORS THE GATE on the true count: the stop test
 *    and the view before a local search pass nfuneval, and the gate starts
 *    counting again from it. Between two re-anchorings the count the gate
 *    sends is the count at the last one plus its own admissions since, each of
 *    which is an evaluation the caller counts, so it is never above the count
 *    the rank will report: a view stays a lower bound of the run's total.
 *  - A REFUSAL IS THE TIME GUARD'S SKIP: no evaluation, DBL_MAX, not counted,
 *    and no latch. The stop stays the between-iteration test on the same view.
 *  - A LOCAL SEARCH THAT STARTS IS NEVER REFUSED. budgetcountsyncview_ opens a
 *    window in which every evaluation is admitted and not counted by the gate;
 *    the search keeps the cap ls_budget_search_cap gives it, its share of what
 *    was left. The window closes at the evaluation that ends the search, at a
 *    search skipped for want of budget, and at the next re-anchoring. A worker
 *    that is spent or blind (below) starts no search: the view it is handed is
 *    at least E, which ls_budget_search_cap reads as a budget skip.
 *
 * WHO TRIPS. A worker becomes SPENT, for the rest of the solve, in exactly two
 * ways. Its own view reaches E at an exchange with no flagged count received
 * before: it is a CROSSER, it owes its count to every other worker and sends it
 * at once, and every count it sends from then on is flagged, -(count + 1). Or
 * it decodes a flagged count, whatever its own view: it is a FOLLOWER. The flag
 * certifies that a crosser's view -- a lower bound of the run's final total --
 * reached E, so the run ends at or above the budget all the same. A follower
 * starts no search, sends no more counts, and does not trip the stop: it waits
 * for the stop signal of the rank that does (tag 200). A crosser that has
 * received a flagged count from a LOWER rank does not trip either
 * (budget_count_follower), and the lowest crosser never defers, so a crossing
 * always ends in a trip unless a peer's stop signal came first. The trip rule
 * is budget_count_trips, the one function the stop test and block 1bt ask. Two workers that
 * cross within one message latency, or one that crosses at the stop test itself
 * (it syncs and trips in the same call, so its flag has no lead time), may both
 * trip and both refine: tolerated and measured, not forbidden.
 *
 * HOW THE VIEWS START. COSHADE opens collectively: an MPI_Allgather of the
 * ranks' counts gives every rank the run's exact total after the initial
 * population. When that alone is at least E, rank 1 is the crosser and every
 * other worker a follower, decided the same way on every rank with no message.
 * saCeSS opens with no collective, so a worker that has not heard from every
 * other worker yet adds `unheard * its own count at open` to its view -- for
 * the gate only: never in a count it sends, never in the stop. A worker whose
 * estimate reaches E but whose view does not is BLIND: it refuses without
 * becoming spent, starts no search, asks the master for no adaptation
 * (budget_count_holding: a refused refill would leave copies of one member in
 * its refset) and probes for counts at each attempt. The estimate does not
 * expire: it is a lower bound of what the run will have made once every worker
 * has opened (the initial population is never cut, and saCeSS's workers make
 * equal ones), so refusing on it never stops a run early, and a blind worker
 * waits for counts, not for a clock. It ends because it hears from every peer:
 * the exchange that makes a worker blind sends its count to every peer (its
 * stride, (E - view) / (4 W), is then below the unheard part of its estimate,
 * which is below its own count, so due), and the first count to a peer is never
 * skipped (no request is pending yet), so every worker that is or was blind has
 * been heard; one never blind keeps evaluating and sends once it has made its
 * stride, or crosses and owes every peer its flagged count; and a worker that
 * stops the run sends tag 200, which the blind worker's re-check reads (A WORKER
 * THE RUN HAS LEFT BEHIND, below) and its stop test too. An expiry after one
 * initial population's duration (until 2026-11-19) let a blind worker admit
 * when a peer opened late, or when its count was still in flight -- 3 of 72
 * saCeSS np 4 E 300 solves under forced rendezvous on one CPU ended at 1.35-1.45
 * E with I = 1.05 E, and 1 of 72 with eager sends.
 *
 * A WORKER THE RUN HAS LEFT BEHIND. A worker can be silent for seconds -- at
 * dimension 1759 one saCeSS worker evaluated nothing for 12-15 s after its open,
 * 45-65 s on an oversubscribed node -- while the others spend the budget, cross,
 * trip and leave the loop. Its counts cannot reach it meanwhile: its queue
 * fills after a few messages per sender, the later sends find the previous one
 * pending and are skipped, and a follower or a rank that has left sends nothing
 * more. It woke with a view thousands below the run's true total, which never
 * improved, and admitted its whole iteration: 89-93 % of the overshoot of
 * 1.13-1.18 E measured there. What does reach it is the stop signal (tag 200;
 * the stopped ranks progress it from execute_Solver's barrier). So at each
 * refresh, and before a local search once it has refreshed, the gate asks the
 * stop probe the cooperative code registers (budget_count_stop_probe;
 * peer_stop_arrived): once
 * a peer has stopped the solve this worker becomes a FOLLOWER without a flag --
 * spent, it refuses the rest of its iteration, starts no search and does not
 * trip -- and its stop test then takes the peer's stop (fin = 3). Measured on
 * the same runs: 1.006-1.019 E. Whatever the peer stopped on: on a stop by time
 * or by target the run is over too, and only this worker's last admissions
 * are lost. A refresh costs NPROC MPI_Request_get_status more; a run bounded by
 * time never refreshes, so never asks -- not before a search either, where
 * the probe waits for the worker's first refresh: a left-behind worker has
 * refreshed long before its iteration ends (every (E - view) / (4 W)
 * admissions), while a run stopped by time or by target would otherwise lose
 * the search of every worker that reaches one after the stop (2026-11-19, the
 * first form asked there whenever the gate was on: 4 of 11 workers per run of
 * a saCeSS np 12 run with E 1e12 skipped a search).
 *
 * THE BOUND, then. n_eval >= E whenever the run stops on evaluations. Above it a
 * run ends by: the initial population, when it alone exceeds E; what the
 * workers admitted before they learned that the budget was spent (the rest of
 * each one's refresh interval, the counts the others had not sent yet, what was
 * in flight: a few evaluations per worker at similar rates, more with skew, and
 * up to a refresh interval for a worker that was silent across the crossing
 * until someone stopped the run); the local searches already started, each
 * capped to its share and invisible to the others until it ends; and the final
 * refinement of each worker that tripped.
 *
 * LSBUDGET_GLOBAL=0 turns the bound off with the rest of the guard (c_bound,
 * fixed at configure): no gate, no role, no flag, no owed send, and the
 * exchange is the one before the bound -- except that COSHADE still seeds the
 * views with the Allgather, which depends on c_armed alone so that every rank
 * makes the same collective call.
 * -------------------------------------------------------------------------- */
#define BUDGET_COUNT_C 4

/* The receive of an exchange stops after this many consecutive MPI_Iprobes that
   found nothing. One empty probe does not show that nothing has arrived: Open
   MPI 4.1 (ob1, shared memory) answers a probe from the messages earlier
   progress has matched, and progresses only after answering, so the first probe
   after a stretch without MPI calls misses every count that arrived meanwhile.
   Measured on the login node (every worker's counts sent and completed, then
   100 ms without MPI calls, then the drain): stopping at the first empty probe
   received 0 of 40 counts at np 4 and 0 of 120 at np 8; two empty probes
   received them all at np 4 but not always at np 8; three received them all,
   at about 10 us a drain. */
#define BUDGET_DRAIN_EMPTY 3

/* Why the gate refreshed its view (the debug counters). */
#define REFRESH_COUNT 0
#define REFRESH_TIMED 1
#define REFRESH_BLIND 2

static int   c_armed = 0;            /* the exchange runs this solve */
static int   c_nproc = 1;
static int   c_idp = 0;
static int   c_evaluating = 1;       /* W */
static long  c_maxevals = 0;
static int   c_alloc = 0;
static long *c_known = NULL;         /* last count received from each rank */
static long  c_known_sum = 0;
static long  c_last_sent = 0;        /* own count at the last send */
static int   c_final_sent = 0;
/* Per solve, for HPCOPT_BUDGET_DEBUG and the tests. */
static long  c_n_sent = 0, c_n_recv = 0, c_n_skipped = 0, c_stride_last = 0;
/* Local searches ssm_local_filters capped to the budget left, and skipped for
   want of it (budgetcountnotesearch_). */
static long  c_n_ls_capped = 0, c_n_ls_skipped = 0;
#ifdef MPI2
static long        *c_sendbuf = NULL;
static MPI_Request *c_req = NULL;
#endif

/* THE BOUND INSIDE AN ITERATION, per solve (c_gate_on is declared with c_total,
   near the top of the file). The fields the OpenMP team threads read are
   volatile, and the two they write are updated with relaxed atomics, as g_calls
   is; every other field is written by the main thread only, outside a team. */
static int   c_bound = 0;              /* c_armed and the guard enabled (LSBUDGET_GLOBAL) */
static volatile int c_spent = 0;       /* crosser or follower: sticky for the solve */
static volatile int c_search = 0;      /* a local search's window is open */
static volatile int c_blind = 0;       /* saCeSS: the estimate of the unheard reaches E */
static volatile int c_timed = 0;       /* the time-triggered refresh is armed */
static int   c_crosser = 0, c_follower = 0, c_flag_seen = 0, c_min_flag_src = INT_MAX;
/* The role this rank had when it tripped the evaluation stop (BUDGET_ROLE_*),
   BUDGET_ROLE_NOT_TRIPPED while it has not: latched by the final count's
   exchange, before it receives anything (count_exchange). */
static int   c_trip_role = BUDGET_ROLE_NOT_TRIPPED;
static long  c_adm = 0;                /* admissions the gate counted since open (atomic) */
static volatile long c_fast = 0, c_allow = 0;   /* thresholds, in c_adm units */
static double c_deadline = 0.0, c_t_open = 0.0, c_t_ref = 0.0;
static long  c_v_ref = 0, c_base_own = 0, c_base_adm = 0, c_s_last = 0;
static long  c_own_open = -1, c_own_close = -1, c_unsent_close = -1, c_seed_view = -1;
static long  c_skipped_at_close = -1;  /* ls_budget_skipped_count() at close */
static int   c_unheard = 0;            /* other workers not heard from yet (saCeSS) */
static char *c_heard = NULL, *c_owe = NULL;     /* per rank: heard from; a crossing send owed */
static long *c_seedbuf = NULL;         /* the Allgather of COSHADE's open */
static const experiment_total *c_exp = NULL;    /* this solve's experiment (maxtime, initTIME) */
static long  c_n_refresh = 0, c_n_timed = 0, c_n_blindchk = 0;
static long  c_n_exchange = 0, c_n_flag_sent = 0;
static long  c_n_refused = 0, c_n_win = 0;      /* atomic: the refusal and window paths */
static __thread int c_main = 0;        /* 1 on the thread that ran configure */
/* The stop probe (budget_count_stop_probe) and how often it made this worker
   spent: A WORKER THE RUN HAS LEFT BEHIND. Main thread only. */
static int  (*c_stop_probe)(void *) = NULL;
static void  *c_stop_arg = NULL;
static long   c_n_stop_seen = 0;

/* May this thread make the exchange? Only the thread that configured the solve
   (the method's main thread: chargecooperativeparametersfortran_ runs outside
   any team), and only while it is not inside an OpenMP team, where it is one
   evaluator among others and the library has asked MPI for no thread support. */
static int on_main_thread(void)
{
#ifdef _OPENMP
    return c_main && !omp_in_parallel();
#else
    return c_main;
#endif
}

/* Per-solve state: what was received and sent, and the bound. The buffers and
   the requests are left alone -- the requests were waited at the end of the
   last solve. */
static void budget_count_forget(void)
{
    int j;
    for (j = 0; j < c_alloc; j++) {
        c_known[j] = 0;
        c_heard[j] = 0;
        c_owe[j]   = 0;
    }
    c_known_sum   = 0;
    c_last_sent   = 0;
    c_final_sent  = 0;
    c_n_sent = c_n_recv = c_n_skipped = 0;
    c_n_ls_capped = c_n_ls_skipped = 0;
    c_stride_last = 0;

    c_gate_on = 0;
    c_spent = c_search = c_blind = c_timed = 0;
    c_crosser = c_follower = c_flag_seen = 0;
    c_min_flag_src = INT_MAX;
    c_trip_role = BUDGET_ROLE_NOT_TRIPPED;
    c_adm = 0;
    c_fast = c_allow = 0;
    c_deadline = c_t_open = c_t_ref = 0.0;
    c_v_ref = c_base_own = c_base_adm = c_s_last = 0;
    c_own_open = c_own_close = c_unsent_close = c_seed_view = -1;
    c_skipped_at_close = -1;
    c_unheard = (c_idp >= 1 && c_evaluating > 1) ? c_evaluating - 1 : 0;
    c_n_refresh = c_n_timed = c_n_blindchk = 0;
    c_n_exchange = c_n_flag_sent = 0;
    c_n_refused = c_n_win = 0;
    /* A probe belongs to one solve's stop receives (registered after this,
       by initcooperativestoppingcriteriaess_). */
    c_stop_probe = NULL;
    c_stop_arg = NULL;
    c_n_stop_seen = 0;
}

/* exp is the solve's experiment_total: the time-triggered refresh reads its
   <maxtime> and initTIME when it needs them -- initTIME is written after this
   call (saveinittime), so it is never copied here. */
void budget_count_configure(int version, int nproc, int idp, int evaluating,
                            long maxfunevals, void *exp)
{
    int j;

    /* 3 saCeSS, 8 COSHADE (getnumversion). */
    c_total          = (version == 3 || version == 8) ? 1 : 0;
    c_armed          = (c_total && maxfunevals > 0 && nproc > 1) ? 1 : 0;
    c_nproc          = (nproc > 0) ? nproc : 1;
    c_idp            = idp;
    c_evaluating     = (evaluating > 0) ? evaluating : 1;
    c_maxevals       = maxfunevals;
    /* The bound obeys the guard's switch, read once per solve. */
    c_bound          = (c_armed && global_guard_enabled()) ? 1 : 0;
    c_exp            = (const experiment_total *) exp;
    /* Configure runs on the method's main thread, outside any team. */
    c_main           = 1;

    if (c_armed && nproc > c_alloc) {
        /* Grown between solves only, when no request is live. */
        long *k = (long *) realloc(c_known, (size_t) nproc * sizeof(long));
        char *h = (char *) realloc(c_heard, (size_t) nproc);
        char *o = (char *) realloc(c_owe, (size_t) nproc);
        long *g = (long *) realloc(c_seedbuf, (size_t) nproc * sizeof(long));
#ifdef MPI2
        long *b = (long *) realloc(c_sendbuf, (size_t) nproc * sizeof(long));
        MPI_Request *r = (MPI_Request *) realloc(c_req, (size_t) nproc * sizeof(MPI_Request));
        if (k == NULL || h == NULL || o == NULL || g == NULL || b == NULL || r == NULL) {
            /* A few words per rank. Left unarmed instead, every worker would
               stop on its own count alone and spend W times the budget. */
            fprintf(stderr, "[hpcopt] budget count: out of memory for %d ranks\n", nproc);
            fflush(stderr);
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        c_sendbuf = b;
        c_req = r;
        for (j = c_alloc; j < nproc; j++) { c_sendbuf[j] = 0; c_req[j] = MPI_REQUEST_NULL; }
#else
        if (k == NULL || h == NULL || o == NULL || g == NULL) {
            fprintf(stderr, "[hpcopt] budget count: out of memory for %d ranks\n", nproc);
            exit(1);
        }
#endif
        c_known = k;
        c_heard = h;
        c_owe = o;
        c_seedbuf = g;
        for (j = c_alloc; j < nproc; j++) {
            c_known[j] = 0;
            c_heard[j] = 0;
            c_owe[j] = 0;
            c_seedbuf[j] = 0;
        }
        c_alloc = nproc;
    }
    budget_count_forget();
}

int budget_count_total(void) { return c_total; }

int budget_count_armed(void) { return c_armed; }

/* 1 when this rank decides the evaluation stop: every rank but rank 0 (a rank
   alone decides for itself). */
int budget_count_listens(void)
{
    return (c_nproc < 2) || (c_idp >= 1);
}

/* The view without any communication: own + the counts received so far (none
   when not armed). */
long budget_count_view(long own)
{
    return own + c_known_sum;
}

/* SPENT, sticky for the solve (see THE BOUND INSIDE AN ITERATION): a follower
   when a flagged count has been decoded, a crosser otherwise, which owes its
   count to every other worker. A worker already spent stays what it is; a
   crosser that decodes a flag from a lower rank afterwards is demoted by
   budget_count_follower, not here. */
static void mark_spent(void)
{
    int j;

    if (c_spent) return;
    c_spent = 1;
    c_blind = 0;
    if (c_flag_seen) {
        c_follower = 1;
    } else {
        c_crosser = 1;
        for (j = 1; j < c_nproc; j++)
            if (j != c_idp) c_owe[j] = 1;
    }
}

/* This rank's role in the bound now: a follower; a crosser, DEMOTED once it has
   decoded a flag from a lower rank (budget_count_follower); or none. */
static int role_now(void)
{
    if (c_follower) return BUDGET_ROLE_FOLLOWER;
    if (c_crosser)  return (c_min_flag_src < c_idp) ? BUDGET_ROLE_DEMOTED : BUDGET_ROLE_CROSSER;
    return BUDGET_ROLE_NONE;
}

static const char *role_name(int role)
{
    switch (role) {
    case BUDGET_ROLE_NONE:     return "none";
    case BUDGET_ROLE_CROSSER:  return "crosser";
    case BUDGET_ROLE_FOLLOWER: return "follower";
    case BUDGET_ROLE_DEMOTED:  return "demoted";
    default:                   return "-";
    }
}

void budget_count_stop_probe(int (*probe)(void *), void *arg)
{
    c_stop_probe = probe;
    c_stop_arg   = arg;
}

/* A WORKER THE RUN HAS LEFT BEHIND: 1 when this call found that a peer has
   stopped the solve and made this worker a follower (spent, refusing, starting
   no search, not tripping), with no flag decoded -- the counts that would have
   told it may never come. A worker already spent is left as it is: a crosser
   still trips unless the stop test sees the peer's stop first. Main thread,
   while the bound is open. */
static int peer_stopped(void)
{
    if (c_spent || c_stop_probe == NULL || !c_stop_probe(c_stop_arg)) return 0;
    c_spent    = 1;
    c_follower = 1;
    c_blind    = 0;
    c_n_stop_seen++;
    return 1;
}

/* One count received from rank j: x, or -(count + 1) when the sender is a
   crosser. */
static void count_receive(int j, long x)
{
    long v = x;

    if (j < 0 || j >= c_nproc || j == c_idp) return;
    if (x < 0) {
        v = -x - 1;
        c_flag_seen = 1;
        if (j < c_min_flag_src) c_min_flag_src = j;
        /* A follower at once, whatever this worker's own view (R6). */
        if (c_bound && c_idp >= 1) mark_spent();
    }
    if (!c_heard[j]) {
        c_heard[j] = 1;
        if (j >= 1 && c_unheard > 0) c_unheard--;
    }
    if (v > c_known[j]) {
        c_known_sum += v - c_known[j];
        c_known[j] = v;
    }
}

/* THE EXCHANGE: receive what has arrived, become a crosser if the view has
   reached the budget, and send. Returns the view. Main thread only.

   A count goes to peer j (j >= 1, not this rank; one send per peer per call,
   never over a pending one) when (a) it is owed -- this rank crossed and j has
   not been told yet: posted and cleared, or retried at the next exchange if j's
   previous send is pending, and c_last_sent stays where it was; (b) this rank
   is not spent and has made `stride` evaluations since its last send (the rule
   before the bound: c_last_sent moves and the stride is recorded even when every
   peer was skipped); or (c) it is the final count of a rank that tripped and
   something is unsent. A follower sends under none of them. A crosser's counts
   are flagged.

   Without MPI (the sequential build, which never arms, and the unit test of
   block 1b) the same steps run with no receive, and a send is only counted. */
static long count_exchange(long own, int final_count)
{
    long left, stride, value;
    int  j, due_b, due_c;
#ifdef MPI2
    MPI_Status st;
    long v;
    int  flag, empty = 0;
#endif

    c_n_exchange++;
    /* THE ROLE AT THE TRIP. The final count is sent by the exchange that
       follows the trip in the same stop test (asynchronousstoppingcriteriaess_
       makes no exchange between budget_count_trips and this call), so the role
       before this exchange receives anything is the role the trip rule saw. A
       crosser that trips before a lower crosser's flag reaches it and decodes
       that flag here or later ends the solve "demoted"; it tripped as a
       crosser, and that is what the end-of-solve line reports at the trip. */
    if (final_count && !c_final_sent) c_trip_role = role_now();
#ifdef MPI2
    if (c_idp >= 1) {
        while (empty < BUDGET_DRAIN_EMPTY) {
            flag = 0;
            MPI_Iprobe(MPI_ANY_SOURCE, BUDGET_COUNT_TAG, MPI_COMM_WORLD, &flag, &st);
            if (!flag) { empty++; continue; }
            empty = 0;
            MPI_Recv(&v, 1, MPI_LONG, st.MPI_SOURCE, BUDGET_COUNT_TAG, MPI_COMM_WORLD,
                     MPI_STATUS_IGNORE);
            c_n_recv++;
            count_receive(st.MPI_SOURCE, v);
        }
    }
#endif

    if (c_bound && c_idp >= 1 && !c_spent && own + c_known_sum >= c_maxevals) mark_spent();

    left   = c_maxevals - (own + c_known_sum);
    stride = left / ((long) BUDGET_COUNT_C * (long) c_evaluating);
    if (stride < 1) stride = 1;
    due_b  = !c_spent && own - c_last_sent >= stride;
    due_c  = final_count && !c_final_sent && own > c_last_sent;
    value  = c_crosser ? -(own + 1) : own;
    for (j = 1; j < c_nproc; j++) {
        if (j == c_idp) continue;
        if (!c_owe[j] && !due_b && !due_c) continue;
#ifdef MPI2
        if (c_req[j] != MPI_REQUEST_NULL) {
            flag = 0;
            MPI_Test(&c_req[j], &flag, MPI_STATUS_IGNORE);
            if (!flag) { c_n_skipped++; continue; }
        }
        c_sendbuf[j] = value;
        MPI_Isend(&c_sendbuf[j], 1, MPI_LONG, j, BUDGET_COUNT_TAG, MPI_COMM_WORLD, &c_req[j]);
#endif
        c_n_sent++;
        if (value < 0) c_n_flag_sent++;
        c_owe[j] = 0;
    }
    if (due_b || due_c) {
        c_last_sent   = own;
        c_stride_last = stride;
    }
    if (final_count) c_final_sent = 1;
    return own + c_known_sum;
}

/* Where the gate stands after an exchange that returned the view v, with a0
   admissions already counted: spent, blind, or the two thresholds (the next
   refresh by count, and a team's share) and the deadline of the next refresh by
   time. */
static void gate_set(long a0, long v)
{
    const experiment_total *e = c_exp;
    double now = ls_wtime(), rate = 0.0, el = 0.0;
    long vg, left, s, share;

    if (v >= c_maxevals) { mark_spent(); return; }
    /* saCeSS's estimate of the workers not heard from yet: it lasts until
       each has been heard from (count_receive), or a flag makes this worker
       spent (see THE BOUND INSIDE AN ITERATION, "HOW THE VIEWS START"). */
    vg = v + (long) c_unheard * c_own_open;
    if (vg >= c_maxevals) {
        c_blind = 1;
        c_fast = c_allow = a0;
        c_timed = 0;
        return;
    }
    c_blind = 0;
    left  = c_maxevals - vg;
    s     = left / ((long) BUDGET_COUNT_C * (long) c_evaluating);
    if (s < 1) s = 1;
    share = (left + c_evaluating - 1) / c_evaluating;
    c_fast   = a0 + s;
    c_allow  = a0 + share;
    c_s_last = s;

    /* The rate the run spends at: the whole run's mean, or what this view grew
       by since the last setting when that is faster. The deadline is armed only
       when the evaluation budget can bind before <maxtime>: never in a run
       bounded by time, which then reads no clock on the evaluation path. */
    if (e != NULL) {
        el = now - e->execution.initTIME;
        if (el > 0.0) rate = (double) vg / el;
    }
    if (c_t_ref > 0.0 && v > c_v_ref && now > c_t_ref)
        rate = fmax(rate, (double) (v - c_v_ref) / (now - c_t_ref));
    c_t_ref = now;
    c_v_ref = v;
    c_timed = (e != NULL && rate > 0.0 &&
               (e->test.maxtime <= 0.0 ||
                (double) left < 2.0 * rate * (e->test.maxtime - el))) ? 1 : 0;
    if (c_timed) c_deadline = now + (double) left / ((double) BUDGET_COUNT_C * rate);
}

/* A refresh, on the main thread: t is this attempt's ticket (c_adm after its
   own add), or 0 for a blind worker's re-check, which has added nothing. The
   count sent is the count at the last re-anchoring plus the admissions since,
   each of which the caller counts: never above the count the rank will report. */
static int gate_refresh(long t, int why)
{
    long a = t ? t - 1 : __atomic_load_n(&c_adm, __ATOMIC_RELAXED);
    long own_est = c_base_own + (a - c_base_adm);
    long v = count_exchange(own_est, 0);

    if (why == REFRESH_COUNT)      c_n_refresh++;
    else if (why == REFRESH_TIMED) c_n_timed++;
    else                           c_n_blindchk++;
    gate_set(a, v);
    /* The view may never catch up with a run that has already stopped. */
    (void) peer_stopped();
    if (c_spent || c_blind) {
        if (t) (void) __atomic_sub_fetch(&c_adm, 1, __ATOMIC_RELAXED);
        (void) __atomic_add_fetch(&c_n_refused, 1, __ATOMIC_RELAXED);
        return -1;
    }
    if (!t) (void) __atomic_add_fetch(&c_adm, 1, __ATOMIC_RELAXED);
    return 1;
}

/* THE GATE, per evaluation, from budget_global_exhausted while the bound is
   open and the time latch is not set. 1: admitted and counted; 0: admitted in a
   local search's window, not counted; -1: refused. The fast path is the atomic
   add and the compare with c_fast; c_timed is 0 in a run bounded by time. */
static int budget_count_gate(int end_of_search)
{
    long t;

    if (c_search) {
        if (end_of_search && on_main_thread()) c_search = 0;
        (void) __atomic_add_fetch(&c_n_win, 1, __ATOMIC_RELAXED);
        return 0;
    }
    if (c_spent) goto refuse;
    if (c_blind) {
        if (on_main_thread()) return gate_refresh(0, REFRESH_BLIND);
        goto refuse;
    }
    t = __atomic_add_fetch(&c_adm, 1, __ATOMIC_RELAXED);
    if (t <= c_fast) {
        if (!c_timed || !on_main_thread() || ls_wtime() < c_deadline) return 1;
        return gate_refresh(t, REFRESH_TIMED);
    }
    if (on_main_thread()) return gate_refresh(t, REFRESH_COUNT);
    if (t <= c_allow) return 1;                    /* a team thread: the share */
    (void) __atomic_sub_fetch(&c_adm, 1, __ATOMIC_RELAXED);
refuse:
    (void) __atomic_add_fetch(&c_n_refused, 1, __ATOMIC_RELAXED);
    return -1;
}

/* An admission the time verdict refused after all: no evaluation was made. */
static void budget_count_gate_undo(void)
{
    (void) __atomic_sub_fetch(&c_adm, 1, __ATOMIC_RELAXED);
}

long budget_count_sync(long own, int final_count)
{
    long view;

    if (!c_armed) return own;
    view = count_exchange(own, final_count);
    /* Every check outside the gate re-anchors it on the true count, and ends a
       local search's window (none is open across a check). */
    if (c_gate_on) {
        c_base_own = own;
        c_base_adm = __atomic_load_n(&c_adm, __ATOMIC_RELAXED);
        c_search   = 0;
        gate_set(c_base_adm, view);
    }
    return view;
}

/* THE BOUND OPENS, on every rank of an armed solve, right after the initial
   population (own: this rank's count of it). collective: COSHADE, whose ranks
   all reach this point together -- an Allgather seeds every view with the
   exact total, rank 0's probe and tail rows included, and when that total
   alone is at least the budget decides the roles with no message. It depends on
   c_armed alone, so every rank makes the same collective call. Rank 0 is never
   gated. */
void budget_count_open(long own, int collective)
{
    if (!c_armed) return;
    c_own_open  = own;
    c_t_open    = ls_wtime();
#ifdef MPI2
    if (collective) {
        int j;
        MPI_Allgather(&own, 1, MPI_LONG, c_seedbuf, 1, MPI_LONG, MPI_COMM_WORLD);
        for (j = 0; j < c_nproc; j++) {
            if (j == c_idp) continue;
            if (c_seedbuf[j] > c_known[j]) {
                c_known_sum += c_seedbuf[j] - c_known[j];
                c_known[j] = c_seedbuf[j];
            }
            c_heard[j] = 1;
        }
        /* Not counted as received: "received" stays the point-to-point count. */
        c_unheard   = 0;
        c_last_sent = own;
        c_seed_view = own + c_known_sum;
        if (c_bound && c_idp >= 1 && c_seed_view >= c_maxevals) {
            c_spent = 1;
            if (c_idp == 1) {
                c_crosser = 1;
            } else {
                c_follower = 1;
                c_flag_seen = 1;
                c_min_flag_src = 1;
            }
        }
    }
#else
    (void) collective;
#endif
    if (c_idp < 1 || !c_bound) return;
    c_gate_on  = 1;
    c_adm      = 0;
    c_base_own = own;
    c_base_adm = 0;
    (void) budget_count_sync(own, 0);
}

/* THE BOUND CLOSES before the final refinement, which keeps its whole
   <evalmax>: from here on nothing is gated. */
void budget_count_close(long own)
{
    if (!c_armed) return;
    c_own_close        = own;
    c_unsent_close     = own - c_last_sent;
    c_skipped_at_close = ls_budget_skipped_count();
    c_gate_on = 0;
    c_search  = 0;
}

/* 1 when this rank must not trip the evaluation stop although its view says
   the budget is spent: a follower, or a crosser that has heard a lower-ranked
   crosser (which trips instead). asynchronousstoppingcriteriaess_ asks it. */
int budget_count_follower(void)
{
    return c_bound && (c_follower || (c_crosser && c_min_flag_src < c_idp));
}

/* WHO TRIPS THE EVALUATION STOP, at the view `view` of this rank's stop test:
   a rank that decides the stop (budget_count_listens: not rank 0), whose view
   has reached <maxevaluation>, and that is not a follower of the bound
   (budget_count_follower: R6 and R10). ONE definition, for its two users:
   asynchronousstoppingcriteriaess_, which also leaves out a rank a peer's stop
   signal has reached (peer_stop_arrived), and the MPI harness of block 1bt
   (test_budget_total.c), so that the harness's T == 1 checks hold the rule
   that ships and not a copy of it. Pure: no communication. */
int budget_count_trips(long view, long maxfunevals)
{
    return budget_count_listens() && view >= maxfunevals && !budget_count_follower();
}

/* 1 while this worker refuses everything for want of budget (spent) or of news
   (blind): saCeSS's adapt_slave asks the master for no adaptation then. */
int budget_count_holding(void)
{
    return c_gate_on && (c_spent || c_blind);
}

void budget_count_end_solve(void)
{
    const char *dbg;

    if (!c_armed) return;
#ifdef MPI2
    if (c_req != NULL && c_alloc > 0) MPI_Waitall(c_alloc, c_req, MPI_STATUSES_IGNORE);
#endif
    c_gate_on = 0;
    c_search  = 0;
    dbg = getenv("HPCOPT_BUDGET_DEBUG");
    if (dbg != NULL && *dbg == '1') {
        long adm     = __atomic_load_n(&c_adm, __ATOMIC_RELAXED);
        long refused = __atomic_load_n(&c_n_refused, __ATOMIC_RELAXED);
        long win     = __atomic_load_n(&c_n_win, __ATOMIC_RELAXED);
        long after   = (c_skipped_at_close >= 0)
                       ? ls_budget_skipped_count() - c_skipped_at_close : -1;
        /* A worker sends its final count only when its own test tripped
           (asynchronousstoppingcriteriaess_). "workers" is the part of the view
           of the others that came from the other workers, i.e. without rank 0's
           count (which COSHADE's open seeds by the Allgather): the part that
           only the exchange between workers can deliver. The "; bound:" part is
           the gate's (THE BOUND INSIDE AN ITERATION): open and close are this
           rank's count at budget_count_open and budget_count_close (-1: not
           reached; rank 0 is never closed), admitted the evaluations the gate
           counted, refused those it refused, refreshes/timed/blind checks its
           refreshes by count, by time and while blind. MISMATCH says the gate
           counted more evaluations than the rank made between open and close,
           i.e. that a count it sent may have been above the rank's. "role" is
           the role at the end of the solve, "trip role" the role the rank
           tripped the stop with ("-": it did not trip): a crosser that tripped
           and then decoded a lower crosser's flag ends "role demoted, trip role
           crosser". "stop seen" is 1 when the stop probe made this worker a
           follower (A WORKER THE RUN HAS LEFT BEHIND). Blocks 1me and 1mh read
           this line. Armed, so c_known has
           c_alloc >= c_nproc >= 2 entries. */
        fprintf(stderr, "[hpcopt] budget count: rank %d sent %ld, received %ld, skipped %ld "
                        "(peer busy), last stride %ld, view of the others %ld (workers %ld), "
                        "local searches capped %ld, skipped %ld, "
                        "stopped the run on evaluations: %s"
                        "; bound: open %ld, close %ld, admitted %ld, refused %ld, "
                        "skipped after close %ld, refreshes %ld, timed %ld, blind checks %ld, "
                        "in searches %ld, last s %ld, unsent at close %ld, seed view %ld, "
                        "stop seen %ld, role %s, trip role %s%s\n",
                c_idp, c_n_sent, c_n_recv, c_n_skipped, c_stride_last, c_known_sum,
                c_known_sum - c_known[0],
                c_n_ls_capped, c_n_ls_skipped,
                (c_final_sent && c_idp >= 1) ? "yes" : "no",
                c_own_open, c_own_close, adm, refused, after,
                c_n_refresh, c_n_timed, c_n_blindchk, win, c_s_last,
                c_unsent_close, c_seed_view, c_n_stop_seen,
                role_name(role_now()), role_name(c_trip_role),
                (c_own_close >= 0 && c_own_open >= 0 && c_own_close - c_own_open < adm)
                    ? ", MISMATCH" : "");
        fflush(stderr);
    }
}

/* Test hooks: this solve's counters, the count last received from rank j, and
   the number of send requests still live. Read-only. */
void budget_count_debug(long *sent, long *received, long *skipped, long *last_stride)
{
    if (sent != NULL)        *sent = c_n_sent;
    if (received != NULL)    *received = c_n_recv;
    if (skipped != NULL)     *skipped = c_n_skipped;
    if (last_stride != NULL) *last_stride = c_stride_last;
}

long budget_count_debug_known(int j)
{
    return (j >= 0 && j < c_alloc) ? c_known[j] : -1;
}

int budget_count_debug_live_requests(void)
{
    int n = 0;
#ifdef MPI2
    int j;
    for (j = 0; j < c_alloc; j++) if (c_req[j] != MPI_REQUEST_NULL) n++;
#endif
    return n;
}

/* Test hooks of the bound. inject: `value` from `rank` as if received (negative
   = flagged); expire: the time-triggered refresh is due now; gate: the state. */
void budget_count_debug_inject(int rank, long value)
{
    if (!c_armed) return;
    c_n_recv++;
    count_receive(rank, value);
}

void budget_count_debug_expire(void)
{
    c_deadline  = ls_wtime();
}

void budget_count_debug_gate(budget_gate_state *g)
{
    int j, owed = 0;

    if (g == NULL) return;
    memset(g, 0, sizeof *g);
    for (j = 0; j < c_alloc; j++) if (c_owe[j]) owed++;
    g->bound = c_bound;           g->gate_on = c_gate_on;      g->spent = c_spent;
    g->search = c_search;         g->blind = c_blind;          g->timed = c_timed;
    g->crosser = c_crosser;       g->follower = c_follower;    g->flag_seen = c_flag_seen;
    g->min_flag_src = c_min_flag_src;                          g->unheard = c_unheard;
    g->owed = owed;
    g->role = role_now();         g->trip_role = c_trip_role;
    g->probe = (c_stop_probe != NULL);                         g->n_stop_seen = c_n_stop_seen;
    g->adm = __atomic_load_n(&c_adm, __ATOMIC_RELAXED);
    g->fast = c_fast;             g->allow = c_allow;          g->s_last = c_s_last;
    g->base_own = c_base_own;     g->base_adm = c_base_adm;    g->v_ref = c_v_ref;
    g->deadline = c_deadline;     g->t_open = c_t_open;        g->t_ref = c_t_ref;
    g->own_open = c_own_open;     g->own_close = c_own_close;  g->unsent_close = c_unsent_close;
    g->seed_view = c_seed_view;   g->skipped_at_close = c_skipped_at_close;
    g->n_refresh = c_n_refresh;   g->n_timed = c_n_timed;      g->n_blindchk = c_n_blindchk;
    g->n_refused = __atomic_load_n(&c_n_refused, __ATOMIC_RELAXED);
    g->n_win = __atomic_load_n(&c_n_win, __ATOMIC_RELAXED);
    g->n_exchange = c_n_exchange; g->n_flag_sent = c_n_flag_sent;
}

/* --------------------------------------------------------------------------
 * Fortran entry points of the count, same convention as the rest of this file.
 * nfuneval is INTEGER(C_LONG) on every caller; the `collective` flag of
 * budgetcountopen_ is an INTEGER(C_INT) literal.
 *
 * budgetcountopen_ / budgetcountclose_: the bound opens right after the
 * initial population (sacess.f90, and coshade.f90 collectively on every rank)
 * and closes as the statement right before the final refinement
 * (finalize_algorithm), which keeps its whole <evalmax>. budgetcountholding_:
 * 1 while this worker is spent or blind, when saCeSS's adapt_slave asks the
 * master for no adaptation.
 *
 * THE LOCAL SEARCH AND THE BUDGET LEFT (ssm_local_filters) asks
 * budgetcountarmed_ first and does nothing more when it answers 0 -- every
 * method but saCeSS and COSHADE, every sequential run, a run on one rank.
 * Armed, a local search is never interrupted by the evaluation budget, so a
 * search gets at most this rank's share of what is left, ceil((E - view) / W):
 * its <evalmax> becomes the share whenever the share is the smaller, which
 * when E / W is below <evalmax> is from the first search, not only near the
 * end; a search configured uncapped (<evalmax> 0) is left so. It is skipped
 * when the share is below what its solver runs with (the rule is
 * ls_budget_search_cap in common_functions.f90).
 * budgetcountsyncview_ gives it the view after a sync, so that the decision
 * sees what has arrived and the rank reports its own count, when the stride
 * says so, before a search that may be long; and, while the bound is open, it
 * opens the search's window -- or, on a worker that is spent or blind, or that
 * the stop probe finds a peer has stopped the solve (asked once the worker's
 * gate has refreshed: never in a run bounded by time), opens none and answers
 * a view of at least the budget, which skips the search.
 * budgetcountevaluating_ gives W. ssm_local_filters runs on the main thread
 * between iterations, like the stop. COSHADE's LPSR reads the view without
 * communicating (budgetcountview_).
 *
 * WHETHER A SEARCH WAS SKIPPED FOR WANT OF BUDGET (budgetcountlsskipped_):
 * this solve's number of such skips, which only budgetcountnotesearch_ raises.
 * COSHADE's roulette reads it before and after ssm_local_filters and leaves the
 * arm's weight alone when it moved. A C counter on purpose, and not an OPTIONAL
 * argument of ssm_local_filters: the Makefile does not track Fortran module
 * dependencies, so an incremental build after a change to that interface would
 * leave the callers that are not recompiled (CeSS, aCeSS_dist, eSSm,
 * ScatterSearch, shade, saCeSS's scattersearchfunctions.f90) passing one
 * argument fewer than the routine reads. The interface stays master's.
 * -------------------------------------------------------------------------- */
void budgetcountopen_(long *own, int *collective) { budget_count_open(*own, *collective); }

void budgetcountclose_(long *own) { budget_count_close(*own); }

int budgetcountholding_(void) { return budget_count_holding(); }

int budgetcountarmed_(void) { return c_armed; }

long budgetcountsyncview_(long *own)
{
    long v = budget_count_sync(*own, 0);

    /* No search in a run that has stopped -- asked only once this worker's
       gate has refreshed, i.e. once the evaluation budget has come within its
       reach: a run bounded by time never refreshes, and keeps its searches. */
    if (c_gate_on && c_n_refresh + c_n_timed + c_n_blindchk > 0) (void) peer_stopped();
    if (c_gate_on && c_spent) return (v > c_maxevals) ? v : c_maxevals;
    if (c_gate_on && c_blind) return v + (long) c_unheard * c_own_open;   /* >= E */
    if (c_gate_on) c_search = 1;
    return v;
}

long budgetcountview_(long *own) { return budget_count_view(*own); }

int budgetcountevaluating_(void) { return (c_nproc > 1) ? c_evaluating : 1; }

long budgetcountlsskipped_(void) { return c_n_ls_skipped; }

/* A search was capped (skipped 0) or skipped (1): counted for the
   HPCOPT_BUDGET_DEBUG line at the end of the solve, and said at once on stderr
   under HPCOPT_BUDGET_DEBUG=1. Never on stdout, whose format the gate pins. A
   skipped search will not end with the evaluation that closes its window, so
   the window closes here. */
void budgetcountnotesearch_(int *skipped, int *cap, int *cap_new, long *view, long long *maxeval)
{
    const char *dbg = getenv("HPCOPT_BUDGET_DEBUG");

    if (*skipped) c_search = 0;
    if (*skipped) c_n_ls_skipped++;
    else          c_n_ls_capped++;
    if (dbg != NULL && *dbg == '1') {
        if (*skipped)
            fprintf(stderr, "[hpcopt] budget: rank %d local search skipped (cap %d), "
                            "view %ld of %lld\n", c_idp, *cap, *view, *maxeval);
        else
            fprintf(stderr, "[hpcopt] budget: rank %d local search capped %d -> %d, "
                            "view %ld of %lld\n", c_idp, *cap, *cap_new, *view, *maxeval);
        fflush(stderr);
    }
}
