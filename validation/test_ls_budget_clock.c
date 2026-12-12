/* Checks that the local-solver time budget is measured from a start mark that
 * somebody actually writes.
 *
 * exp->execution.initTIME is the origin every budget check subtracts from, and
 * exptotal comes out of malloc. Only the seven MPI methods ever wrote it (via
 * saveinittime, from MPI_Wtime); ScatterSearch and shade never did, so in the
 * sequential build every local search computed
 *
 *     elapsed = CLOCK_MONOTONIC - whatever_was_in_that_heap_slot
 *
 * and fides died with -7 budget_exhausted on its first evaluation, 80 local
 * searches in a row without a single improvement.
 *
 * The tests below deliberately never assume anything about the machine's
 * uptime: the poisoned value is compared against what mark_start writes, and
 * the expired case is built by shifting that same value backwards.
 *
 *   gcc -O0 -o t test_ls_budget_clock.c ../src/method_module/ls_budget.c \
 *       -I../include -I../include/method_module -I../include/method_module/eSS \
 *       -I../include/input -I../include/structure_data -I../include/output \
 *       -I../include/error -I../include/method_module_fortran \
 *       -I../benchmarks/bbob -I../benchmarks/systemsBiology \
 *       -I../benchmarks/customized -fopenmp -lm && ./t
 *
 * Built WITHOUT -DMPI2 on purpose: that is the sequential build, the one where
 * the bug bit. With -fopenmp (block 1b) for case 14c, the OpenMP team; without
 * it 14c is skipped and said.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <float.h>
#include <unistd.h>
#include <structure_paralleltestbed.h>
#include <ls_budget.h>

#define MAXTIME  600.0
#define SAFETY     1.0
#define POISON 12345.0          /* stands in for the malloc leftovers */

/* An UPPER BOUND on the stride ls_budget_stop can settle on: the `base = 512`
 * branch, the one for an ultra-light evaluation. Between checkpoints the guard
 * only compares a counter and never reads the clock, so an expired budget is
 * NOT reported on the very next call -- it is reported within whatever stride
 * is in force, and that is at most this and usually far less, because the
 * schedule also caps the stride at a tenth of the time still left and holds it
 * at 1 until two evaluation intervals have been timed. It is used below only to
 * bound the loop that waits for the guard to fire. */
#define LS_STRIDE_ULTRA_LIGHT 512

static int failures = 0;

static void ok(int cond, const char *what)
{
    printf("%-4s: %s\n", cond ? "ok" : "FAIL", what);
    if (!cond) failures++;
}

/* THE METHOD THE GUARD IS TOLD ABOUT, as chargecooperativeparametersfortran_
 * tells it at the start of every MPI solve (budget_count_configure). 3 saCeSS
 * and 8 COSHADE: <maxevaluation> is the run's total and the guard has no
 * evaluation latch; their bound acts only after budget_count_open, which this
 * helper never calls (case 14). Any other version (and a guard never told, as
 * in a sequential run): the latch `calls * evaluating ranks >= maxfunevals`. */
static void as_version(int version, int nproc, long maxevals)
{
    budget_count_configure(version, nproc, 1, nproc, maxevals, NULL);
}

/* The versions that keep the evaluation latch: sequential eSS, CeSS,
 * aCeSS_dist, eSSm, hyper, saCDE, the sequential shade (7) and an unknown
 * version (-1); and the two that do not. */
static const int keep_latch[] = { 0, 1, 2, 4, 5, 6, 7, -1 };
#define N_KEEP_LATCH ((int) (sizeof keep_latch / sizeof keep_latch[0]))
static const int no_latch[] = { 3, 8 };

/* Spin, do not sleep: what is being measured is the same monotonic clock
 * ls_budget.c reads in this build (no -DMPI2 -> CLOCK_MONOTONIC). */
static void busy_wait(double seconds)
{
    struct timespec t0, t;
    double start;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    start = (double) t0.tv_sec + 1.0e-9 * (double) t0.tv_nsec;
    do {
        clock_gettime(CLOCK_MONOTONIC, &t);
    } while (((double) t.tv_sec + 1.0e-9 * (double) t.tv_nsec) - start < seconds);
}

/* CASE 14's driver. An evaluation entry point as evaluationinterface.c is one:
 * ask the guard, mark the point skipped when it says no, count it in the rank's
 * nfuneval when it says yes. Atomic: case 14c calls it from an OpenMP team. */
static long g14_own = 0;

static int attempt_ts(experiment_total *e, double t_safety)
{
    if (budget_global_exhausted(e, t_safety)) { ls_budget_mark_skipped(); return 0; }
    ls_budget_mark_evaluated();
    (void) __atomic_add_fetch(&g14_own, 1, __ATOMIC_RELAXED);
    return 1;
}

static int attempt(experiment_total *e) { return attempt_ts(e, 0.0); }

/* n attempts in a row; how many were admitted. */
static long attempts(experiment_total *e, long n)
{
    long i, a = 0;
    for (i = 0; i < n; i++) a += attempt(e);
    return a;
}

/* One solve of saCeSS (3) or COSHADE (8) as rank idp of 4 ranks, 3 of which
 * evaluate, told what chargecooperativeparametersfortran_ tells the guard and
 * handed the fixture's experiment, with a fresh start mark. The guard is reset
 * first, as main_file.c does once per run, so that LSBUDGET_GLOBAL is read
 * afresh. The bound is not open yet. */
static void bound_solve(experiment_total *e, int version, int idp, long maxevals, double maxtime)
{
    budget_global_reset();
    e->test.maxtime          = maxtime;
    e->execution.maxfunevals = maxevals;
    e->execution.NPROC       = 4;
    ls_budget_mark_start(e);
    budget_count_configure(version, 4, idp, 3, maxevals, e);
    g14_own = 0;
}

static budget_gate_state gate_now(void)
{
    budget_gate_state g;
    budget_count_debug_gate(&g);
    return g;
}

static long sent_now(void)
{
    long s = 0;
    budget_count_debug(&s, NULL, NULL, NULL);
    return s;
}

/* What budget_count_end_solve prints on stderr under HPCOPT_BUDGET_DEBUG=1,
   into line ("" when it could not be captured). */
static void end_solve_line(char *line, size_t n)
{
    FILE *tf = tmpfile();
    int saved = -1;
    size_t nr = 0;

    line[0] = '\0';
    fflush(stderr);
    if (tf != NULL) saved = dup(fileno(stderr));
    if (saved >= 0 && dup2(fileno(tf), fileno(stderr)) >= 0) {
        setenv("HPCOPT_BUDGET_DEBUG", "1", 1);
        budget_count_end_solve();
        unsetenv("HPCOPT_BUDGET_DEBUG");
        fflush(stderr);
        dup2(saved, fileno(stderr));
        rewind(tf);
        nr = fread(line, 1, n - 1, tf);
        line[nr] = '\0';
    }
    if (saved >= 0) close(saved);
    if (tf != NULL) fclose(tf);
}

/* CASE 14q's stop probe: what peer_stop_arrived would answer, and how often
   the gate asked. */
static int g14_peer_stopped = 0;
static long g14_probe_calls = 0;

static int probe14(void *arg)
{
    (void) arg;
    g14_probe_calls++;
    return g14_peer_stopped;
}

int main(void)
{
    experiment_total e;
    double tl, marked;

    memset(&e, 0, sizeof e);
    e.test.maxtime          = MAXTIME;
    e.execution.maxfunevals = 0;        /* time budget only */
    e.execution.NPROC       = 1;

    /* 1. The field nobody wrote. A start mark left at some arbitrary heap value
     *    has no relation to the clock the guard reads, so the budget it yields
     *    is meaningless. mark_start has to overwrite it. */
    e.execution.initTIME = POISON;
    ls_budget_reset(0);
    ls_budget_mark_start(&e);
    marked = e.execution.initTIME;
    ok(marked != POISON, "mark_start overwrites an unwritten initTIME");

    /* 2. Right after the mark the local search must see the whole budget, minus
     *    the safety reserve. This is what fides was denied. */
    tl = ls_budget_time_left(&e, SAFETY);
    ok(fabs(tl - (MAXTIME - SAFETY)) < 1.0,
       "a freshly marked run has its full time budget");
    ok(ls_budget_stop(&e, SAFETY) == 0,
       "a freshly marked run is not asked to stop on its first evaluation");
    /* 2b. THE LS_AUDIT `ran` FLAG. Every call site asks the guard before an
     *     evaluation, so its first answer decides whether the local search got
     *     past the point it was handed at all. improvelocalsolver_ records a
     *     search that did not as a local search all the same, which is how
     *     45 % of the rows in task 2.13's cmaes campaign and 29 % of task
     *     2.8's ended up in the denominator of an improved%. */
    ok(ls_budget_search_ran() == 1,
       "a search the guard let start is recorded as having run");

    /* 3. The mark and the guard must read the SAME clock. If they disagreed
     *    (MPI_Wtime against CLOCK_MONOTONIC, say) the difference above would be
     *    an arbitrary number rather than roughly maxtime, which 2 already
     *    covers; what is checked here is the other direction: shift the origin
     *    back past the budget and the guard must fire. */
    e.execution.initTIME = marked - (MAXTIME + 10.0);
    ls_budget_reset(0);
    ok(ls_budget_time_left(&e, SAFETY) == 0.0,
       "an exhausted budget leaves no time");
    ok(ls_budget_stop(&e, SAFETY) == 1,
       "an exhausted budget stops the local search");
    ok(ls_budget_search_ran() == 0,
       "and a search stopped on the guard's FIRST question did not run");

    /* 4. No time limit configured means no time-based stopping, whatever the
     *    mark says -- otherwise fixing the mark would break the runs that only
     *    bound evaluations. */
    e.test.maxtime = 0.0;
    e.execution.initTIME = POISON;
    ls_budget_reset(0);
    ok(ls_budget_time_left(&e, SAFETY) > 1.0e29,
       "no maxtime means unlimited time left");
    ok(ls_budget_stop(&e, SAFETY) == 0,
       "no maxtime means no time-based stop");
    ok(ls_budget_search_ran() == 1,
       "the flag is armed by the reset, so the next search starts at ran = 1");

    /* 5. The same guard, reached the way dhc.f90 and misqp_interface.f90 reach
     *    it. Those two local solvers are pure Fortran with no C wrapper of
     *    their own: dhc stopped on its evaluation counter and on the MPI
     *    migration test, misqp on its counter and only on the ifail = -1 path,
     *    and NEITHER ever looked at the wall clock -- so one local search on a
     *    heavy objective ran past test.maxtime and the queue wall killed the
     *    job inside it. They call these two shims, which take everything by
     *    reference and carry a trailing underscore because nothing in this code
     *    base declares bind(C) interfaces for the C side. */
    {
        int maxeval = 1000000;      /* eval budget out of the way: time only */
        double ts = 0.0;
        int fired = 0, i;

        e.test.maxtime = 0.05;      /* 50 ms */
        ls_budget_mark_start(&e);
        lsbudgetreset_(&maxeval);
        ok(lsbudgetstop_(&e, &ts) == 0,
           "the Fortran shim lets a local search that has just started run");

        busy_wait(0.2);             /* four times the budget */

        for (i = 0; i <= LS_STRIDE_ULTRA_LIGHT; i++) {
            if (lsbudgetstop_(&e, &ts) == 1) { fired = 1; break; }
        }
        ok(fired,
           "the Fortran shim stops the local search once maxtime is spent");
    }

    /* 6. WHERE THE STRIDE COMES FROM. Every call site runs the guard BEFORE the
     *    evaluation (localsolvers.c:976, dhc.f90:154, ...), so the very first
     *    interval the guard can measure is reset -> first call: pure setup,
     *    microseconds, with no evaluation inside it. Taken as a sample of the
     *    per-evaluation cost it reads "ultra-light" and the schedule jumps
     *    straight to a 512-call stride, so the clock is not read again until
     *    call 513 -- on a 20 ms objective that is ten seconds, a hundredfold
     *    overrun of the budget below. This is what let fides declare
     *    convergence well past maxtime in the field.
     *
     *    The first sample has to come from the first -> second call interval
     *    (which does contain one evaluation), the stride has to stay at 1 until
     *    two real samples exist, and no stride may ever leave the guard blind
     *    for more than a tenth of the time still left. */
    {
        const double dt_eval   = 0.020;     /* heavy objective: 20 ms per eval */
        const double budget    = 0.1;       /* five evaluations' worth */
        /* the deadline, plus the eight evaluations of slack allowed past it */
        const int    max_calls = (int)(budget / dt_eval + 0.5) + 8;
        int maxeval = 1000000;              /* eval budget out of the way */
        double ts = 0.0;
        int fired_at = 0, i;

        e.test.maxtime = budget;
        ls_budget_mark_start(&e);
        lsbudgetreset_(&maxeval);
        for (i = 1; i <= 60; i++) {         /* bounded: 60 * 20 ms = 1.2 s */
            if (lsbudgetstop_(&e, &ts) == 1) { fired_at = i; break; }
            busy_wait(dt_eval);             /* the evaluation itself */
        }
        printf("      heavy objective: guard fired at call %d (limit %d, %ld clock reads)\n",
               fired_at, max_calls, ls_budget_debug_checkpoints());
        ok(fired_at != 0,
           "a 20 ms objective is stopped at all within 60 evaluations");
        ok(fired_at != 0 && fired_at <= max_calls,
           "a 20 ms objective is stopped within 8 evaluations of the deadline");
        /* The other half of the `ran` flag: it says whether the search
         * STARTED, not whether it finished. This one was cut after several
         * evaluations, so it ran. */
        ok(fired_at > 1 && ls_budget_search_ran() == 1,
           "a search cut part way through still counts as having run");
    }

    /* 7. The other half of the bargain: the stride exists so that a cheap
     *    objective does not pay a clock read per evaluation. Fixing 6 must not
     *    collapse the schedule to "check every call" -- with 50 us evaluations
     *    and a budget nowhere near spent, the clock may be read on only a small
     *    fraction of the calls. */
    {
        const double dt_eval = 5.0e-5;      /* light objective: 50 us per eval */
        const int    n_calls = 4000;        /* ~0.2 s of evaluations */
        int maxeval = 1000000;
        double ts = 0.0;
        int i, stopped = 0;
        long checks;

        /* never reached by the loop above, even on a login core shared with
           other work (0.5 s was, once: 4000 calls of 50 us are 0.2 s of CPU
           but not of wall clock); the check counts clock reads, so the budget
           only has to stay out of the way */
        e.test.maxtime = 5.0;
        ls_budget_mark_start(&e);
        lsbudgetreset_(&maxeval);
        for (i = 0; i < n_calls; i++) {
            if (lsbudgetstop_(&e, &ts) == 1) { stopped = 1; break; }
            busy_wait(dt_eval);
        }
        checks = ls_budget_debug_checkpoints();
        printf("      light objective: %ld clock reads in %d calls\n", checks, n_calls);
        ok(!stopped,
           "a light objective well inside its budget is not stopped early");
        ok(checks * 10 <= (long) n_calls,
           "a light objective reads the clock on at most a tenth of the calls");
    }

    /* 7b. THE NLOPT TIME CAP: WHAT `0 SECONDS LEFT` MEANS TO NLopt.
     *
     * callnlopt_ is the one local solver that does not ask the guard above per
     * evaluation: it arms NLopt's own wall clock instead, with whatever
     * ls_budget_time_left has left. And that function CLAMPS AT ZERO (case 3
     * above pins it), while the vendored manual says of the option it is fed
     * to, lib/nlopt/share/man/man3/nlopt.3:596-606:
     *
     *     nlopt_result nlopt_set_maxtime(nlopt_opt opt, double maxtime);
     *     Stop when the optimization time (in seconds) exceeds maxtime. (This
     *     is not a strict maximum: the time may exceed maxtime slightly,
     *     depending upon the algorithm and on how slow your function evaluation
     *     is.)  Criterion is disabled if maxtime is non-positive.
     *
     * So a local search that STARTS with the run budget already spent was armed
     * with maxtime = 0, i.e. with NO TIME LIMIT AT ALL -- the exact opposite of
     * what the call site intends, and only ever on the searches that most need
     * the limit. On VEP P1 one finite-difference gradient costs 85 s, and this
     * is what the LBFGS/VAR1 overruns of up to 63 s past <maxtime> measured in
     * task 2.8 (internal note 2026-09-12-phase2-smoke) look like from outside.
     *
     * The cap is therefore not a number the caller can pass straight through.
     * ls_budget_nlopt_maxtime answers the only two questions callnlopt_ has:
     * run with this many seconds, or do not run at all (-1). There is no third
     * answer in which nlopt is handed a non-positive limit.
     *
     * WHY A FLOOR AND NOT JUST `> 0`: a cap of a few milliseconds is not a
     * short search, it is a full evaluation followed by a check -- NLopt reads
     * its clock BETWEEN evaluations (the manual: "the time may exceed maxtime
     * slightly ... depending on how slow your function evaluation is"), so the
     * overrun of an 85 s objective is the same 85 s whether the cap was 0.001 s
     * or 0.5 s. Below the floor the search is not worth one evaluation and does
     * not start.
     *
     * THE BOUNDARY IS CLOSED (`remaining <= LS_MIN_LOCAL_TIME` does not run),
     * pinned here so it cannot drift: at exactly the floor there is time for at
     * most one evaluation of an objective that costs the floor, and the caller
     * already subtracted LS_T_SAFETY, so the half-second is the reserve itself,
     * not spare time. */
    {
        ok(ls_budget_nlopt_maxtime(0.0) == -1.0,
           "a spent budget does NOT run the nlopt search (0 would disable the limit)");
        ok(ls_budget_nlopt_maxtime(0.4) == -1.0,
           "less than the minimum useful time does not run it either");
        ok(ls_budget_nlopt_maxtime(LS_MIN_LOCAL_TIME) == -1.0,
           "the floor itself does not run: the boundary is closed");
        ok(ls_budget_nlopt_maxtime(LS_MIN_LOCAL_TIME + 0.01) == LS_MIN_LOCAL_TIME + 0.01,
           "just above the floor the search runs, capped at the time left");
        ok(ls_budget_nlopt_maxtime(30.0) == 30.0,
           "a healthy budget is passed through unchanged");
        ok(ls_budget_nlopt_maxtime(-2.0) == -1.0,
           "a negative remaining time is a spent budget, not a disabled limit");
        /* The sentinel ls_budget_time_left returns when the run has no time
         * budget at all. It must survive untouched: callnlopt_ recognises it
         * (tl < 1.0e30) and then arms no limit on purpose, which is a different
         * decision from "the budget is spent". */
        ok(ls_budget_nlopt_maxtime(1.0e30) == 1.0e30,
           "the no-time-budget sentinel passes through untouched");

        /* End to end, the way callnlopt_ asks: an exhausted experiment must
         * come out as "do not run", not as "no limit". */
        e.test.maxtime = MAXTIME;
        ls_budget_mark_start(&e);
        e.execution.initTIME -= (MAXTIME + 10.0);
        ok(ls_budget_time_left(&e, SAFETY) == 0.0,
           "(the exhausted budget still clamps at 0)");
        ok(ls_budget_nlopt_maxtime(ls_budget_time_left(&e, SAFETY)) == -1.0,
           "an exhausted run does not start an nlopt local search");
    }

    /* 8. THE GLOBAL GUARD, budget_global_exhausted.
     *
     *    It bounds the GLOBAL phase, which the local guard above cannot: the
     *    eSS loop checks its stopping criteria only BETWEEN iterations
     *    (stoppingcriteriamodule -> asynchronousstoppingcriteriaess_), so with
     *    a heavy objective one iteration -- or the initial population -- runs
     *    far past <maxtime> and the queue wall kills the job inside it. On the
     *    PEtab v4.0.0 model one evaluation is ~12 s.
     *
     *    It shares ls_stride_schedule with the local guard, so the seeding
     *    defect fixed there is fixed here by construction: called before the
     *    evaluation, its first checkpoint times nothing, and it used to pick a
     *    stride with its EMA still unset -- which reads "ultra-light" and hands
     *    out 512 blind calls before a single evaluation has been measured.
     *
     *    budget_global_reset clears the latch, the counter, the schedule AND
     *    the cached LSBUDGET_GLOBAL decision, so these cases are independent of
     *    each other and of their order -- which the single case that used to
     *    live here was not (it had to be last in the file, and said so).
     */
    {
        const double dt_eval   = 0.020;     /* heavy objective: 20 ms per eval */
        const double budget    = 0.1;       /* five evaluations' worth */
        /* the deadline, plus the eight evaluations of slack allowed past it */
        const int    max_calls = (int)(budget / dt_eval + 0.5) + 8;
        int fired_at, i;

        /* 8a. ON BY DEFAULT.
         *
         * It was off unless LSBUDGET_GLOBAL=1, on evidence that the skipped
         * evaluations made the eSS loop spin on penalties and left fbest WORSE
         * than with no guard (AMIGO B2, maxtime 25: 4,338 evaluations -> 196,934,
         * fbest 807.9 -> 897.4). That was the PENALTY's doing, not the guard's:
         * a finite 1.0e30 is a cost, so every skipped point was admitted to the
         * reference set and could displace the real incumbent. 8c below pins the
         * penalty that fixes it. What being off cost in exchange was the whole
         * point of the guard -- the DEFAULT run of a 12 s/evaluation model was
         * the one that overran its budget.
         *
         * unsetenv, not "leave it alone": the caller's environment must not be
         * able to decide what this case measures. */
        unsetenv("LSBUDGET_GLOBAL");
        budget_global_reset();
        e.test.maxtime          = budget;
        e.execution.maxfunevals = 0;        /* time budget only */
        e.execution.NPROC       = 1;
        ls_budget_mark_start(&e);
        fired_at = 0;
        for (i = 1; i <= 60; i++) {         /* bounded: 60 * 20 ms = 1.2 s */
            if (budget_global_exhausted(&e, 0.0) == 1) { fired_at = i; break; }
            busy_wait(dt_eval);             /* the evaluation itself */
        }
        printf("      global guard (default): fired at call %d (limit %d)\n",
               fired_at, max_calls);
        ok(fired_at != 0,
           "the global guard is ON by default, with no environment variable set");
        ok(fired_at != 0 && fired_at <= max_calls,
           "and it stops within 8 evaluations of the deadline");

        /* 8b. LSBUDGET_GLOBAL=0 OPTS OUT. The escape hatch for a campaign that
         * wants the old unbounded behaviour, e.g. to reproduce a measurement
         * taken before the guard existed. Past the deadline by twenty times the
         * budget it must still answer 0. */
        setenv("LSBUDGET_GLOBAL", "0", 1);
        budget_global_reset();
        e.test.maxtime = budget;
        ls_budget_mark_start(&e);
        e.execution.initTIME -= 20.0 * budget;   /* long past the deadline */
        fired_at = 0;
        for (i = 1; i <= 10; i++) {
            if (budget_global_exhausted(&e, 0.0) == 1) { fired_at = i; break; }
        }
        ok(fired_at == 0,
           "LSBUDGET_GLOBAL=0 disables the global guard on an exhausted budget");

        /* Anything that is not "0" leaves it armed: an empty or misspelt value
         * must not silently give back the behaviour that loses queue slots. */
        setenv("LSBUDGET_GLOBAL", "", 1);
        budget_global_reset();
        ls_budget_mark_start(&e);
        e.execution.initTIME -= 20.0 * budget;
        fired_at = 0;
        for (i = 1; i <= 10; i++) {
            if (budget_global_exhausted(&e, 0.0) == 1) { fired_at = i; break; }
        }
        ok(fired_at != 0,
           "an empty LSBUDGET_GLOBAL does not disable it -- only \"0\" does");
        unsetenv("LSBUDGET_GLOBAL");

        /* 8c. WHAT A SKIPPED EVALUATION REPORTS.
         *
         * DBL_MAX, which is what evaluation_failed (common_functions.f90) and
         * hpcopt_evaluation_failed (structure_paralleltestbed.c) both call a
         * failed evaluation: ssm_evalfc counts it in EVALUATION FAILED and
         * keeps it out of the reference set. The old 1.0e30 was FINITE and
         * below DBL_MAX, so it passed both predicates as an ordinary (terrible)
         * cost -- and a point the guard never evaluated could become the answer.
         * A test on the exact value, not on "big": that is the contract. */
        ok(budget_penalty_value() >= DBL_MAX,
           "a skipped evaluation is reported as DBL_MAX, i.e. as a failed one");
        ok(!(budget_penalty_value() < DBL_MAX),
           "and not as the finite 1e30 the refset used to accept");

        /* 8e. A SHORT BUDGET IS NOT AN EXHAUSTED ONE.
         *
         * The caller passes GLOBAL_T_SAFETY = 3 s as t_safety: a flat allowance
         * for flushing and returning, sized for a model whose evaluation costs
         * seconds. On a 3 s BBOB smoke run that flat allowance IS the whole
         * budget, so `elapsed >= maxtime - reserve` was true on the guard's very
         * first question -- before a single evaluation. Every evaluation then
         * came back as the non-evaluable sentinel, the initial population was
         * empty, and the run died at create_refset with exit 48 having computed
         * nothing (job 9745901_2, a run that takes 3 seconds and always worked).
         *
         * A guard that stops a run before it starts is worse than no guard.
         * Whatever t_safety it is handed, the first evaluation of a fresh run
         * must go ahead. */
        budget_global_reset();
        e.test.maxtime          = 3.0;
        e.execution.maxfunevals = 0;
        e.execution.NPROC       = 1;
        ls_budget_mark_start(&e);
        ok(budget_global_exhausted(&e, 3.0) == 0,
           "a t_safety as large as the whole budget does not stop the first evaluation");
        ok(budget_global_exhausted(&e, 30.0) == 0,
           "nor does a t_safety ten times the budget");
        /* And the budget is still bounded from the other end: most of a 3 s run
         * is left after 0.2 s, so the guard has no business firing yet. */
        busy_wait(0.2);
        ok(budget_global_exhausted(&e, 3.0) == 0,
           "and a fifteenth of the way through a short run it still has not fired");

        /* 8d. THE COUNTER IS CLEARED BETWEEN RUNS. A BBOB suite runs many
         * problems and repetitions in one process, and the evaluation budget is
         * tested as `calls * NPROC >= maxfunevals`. With the counter never
         * cleared, run 2 started with run 1's evaluations already spent and
         * every one of its evaluations was skipped. */
        budget_global_reset();
        e.test.maxtime          = 0.0;      /* evaluation budget only */
        e.execution.maxfunevals = 10;
        e.execution.NPROC       = 1;
        ls_budget_mark_start(&e);
        fired_at = 0;
        for (i = 1; i <= 40; i++) {
            if (budget_global_exhausted(&e, 0.0) == 1) { fired_at = i; break; }
        }
        ok(fired_at == 10, "the evaluation budget trips at call maxfunevals");
        ok(budget_global_latched_why() == BUDGET_LATCH_EVALS,
           "and it latches saying it was the EVALUATION budget");
        budget_global_reset();
        ls_budget_mark_start(&e);
        ok(budget_global_exhausted(&e, 0.0) == 0,
           "and a reset run starts with its whole evaluation budget again");
        ok(budget_global_latched_why() == 0,
           "a guard that has not latched gives no reason");

        /* 8d'. THE SAME FOR EVERY METHOD BUT saCeSS AND COSHADE, told which it
         * is as an MPI solve tells it (budget_count_configure); and NO
         * EVALUATION LATCH AT ALL FOR THOSE TWO. Their <maxevaluation> is the
         * run's total over all ranks: only their stop, which adds the counts
         * the other ranks send (budget_count_*), can tell when it is spent,
         * and a guard that latched at `calls * evaluating ranks` refused every
         * later evaluation of a fast rank, inside a population or a search
         * (saCeSS at 4 ranks spent 0.45 of the budget). The guard is time only
         * for them (8f' below): no latch; the bound acts after
         * budget_count_open, case 14. */
        {
            char what[200];
            int  k;
            for (k = 0; k < N_KEEP_LATCH; k++) {
                as_version(keep_latch[k], 1, 10);
                budget_global_reset();
                e.test.maxtime          = 0.0;
                e.execution.maxfunevals = 10;
                e.execution.NPROC       = 1;
                ls_budget_mark_start(&e);
                fired_at = 0;
                for (i = 1; i <= 40; i++) {
                    if (budget_global_exhausted(&e, 0.0) == 1) { fired_at = i; break; }
                }
                snprintf(what, sizeof what, "version %d: the evaluation budget trips at call "
                         "maxfunevals, as before, saying EVALUATIONS", keep_latch[k]);
                ok(fired_at == 10 && budget_global_latched_why() == BUDGET_LATCH_EVALS, what);
            }
            for (k = 0; k < 2; k++) {
                as_version(no_latch[k], 1, 10);
                budget_global_reset();
                e.test.maxtime          = 0.0;
                e.execution.maxfunevals = 10;
                e.execution.NPROC       = 1;
                ls_budget_mark_start(&e);
                fired_at = 0;
                for (i = 1; i <= 40; i++) {
                    if (budget_global_exhausted(&e, 0.0) == 1) { fired_at = i; break; }
                }
                snprintf(what, sizeof what, "version %d: an evaluation budget alone never "
                         "latches the guard (40 calls, maxfunevals 10)", no_latch[k]);
                ok(fired_at == 0 && budget_global_latched_why() == 0, what);
            }
            /* 8f'. And the time half is theirs as it is everyone's. */
            as_version(3, 4, 30000);
            budget_global_reset();
            e.test.maxtime          = budget;
            e.execution.maxfunevals = 30000;
            e.execution.NPROC       = 4;
            ls_budget_mark_start(&e);
            e.execution.initTIME -= 20.0 * budget;   /* long past the deadline */
            ok(budget_global_exhausted(&e, 0.0) == 1 &&
               budget_global_latched_why() == BUDGET_LATCH_TIME,
               "version 3: an exhausted time budget still latches the guard, saying TIME");
            /* Back to a guard that was told nothing about saCeSS or COSHADE,
               for every case below. */
            as_version(-1, 1, 0);
        }

        /* 8f. WHICH BUDGET RAN OUT.
         *
         * The eSS stopping test asks, and reports the matching criterion. Its
         * own tests run `nfuneval >= maxeval` BEFORE `cputime >= maxtime`, and
         * a latched guard answers every evaluation instantly -- ~40,000 a
         * second -- so a finite <maxevaluation> is exhausted inside the reserve
         * window and a run stopped by the TIME guard reported the EVALUATION
         * stop. The guard is the only thing that knows which it was. */
        budget_global_reset();
        e.test.maxtime          = budget;
        e.execution.maxfunevals = 0;
        e.execution.NPROC       = 1;
        ls_budget_mark_start(&e);
        e.execution.initTIME -= 20.0 * budget;   /* long past the deadline */
        ok(budget_global_exhausted(&e, 0.0) == 1,
           "an exhausted time budget latches the global guard");
        ok(budget_global_latched_why() == BUDGET_LATCH_TIME,
           "and it latches saying it was the TIME budget");

        /* 8g. A SKIPPED POINT IS NOT AN EVALUATION.
         *
         * It is counted apart from both TOTAL EVALUATIONS and EVALUATION
         * FAILED: no objective ran, so nothing was evaluated and nothing
         * failed. Counted as a failure -- which is where it used to go -- it
         * swamped the column (PEtab v4.0.0 at maxtime 120: 110,335 skips
         * against ~2,313 real evaluations) and spent a finite <maxevaluation>
         * on points nobody evaluated.
         *
         * ls_budget_last_skipped is what ssm_evalfc asks before deciding, and
         * it has to be asked rather than inferred: the guard reports a skipped
         * point with the same DBL_MAX a model that cannot be evaluated
         * reports, deliberately, so the value cannot tell them apart. */
        budget_global_reset();
        ok(ls_budget_skipped_count() == 0,
           "a freshly armed run has skipped nothing");
        ls_budget_mark_evaluated();
        ok(ls_budget_last_skipped() == 0,
           "after an evaluation that happened, the last call was not a skip");
        ls_budget_mark_skipped();
        ok(ls_budget_last_skipped() == 1,
           "after a skip, the last call was a skip");
        ok(ls_budget_skipped_count() == 1,
           "and the skipped counter counts it");
        ls_budget_mark_skipped();
        ls_budget_mark_evaluated();
        ok(ls_budget_last_skipped() == 0,
           "an evaluation that happened clears the per-call flag");
        ok(ls_budget_skipped_count() == 2,
           "but does not undo the two skips already counted");
        budget_global_reset();
        ok(ls_budget_skipped_count() == 0,
           "and the skipped count is cleared between runs, like failevals");

        /* 8h. THE EVALUATION LATCH IS AT THE BUDGET, AND IT SAYS SO.
         *
         * The reserve exists for TIME: a run that is out of time still has to
         * write its results, so the guard stops a little early and leaves room
         * to flush. Evaluations have no such need -- the budget IS the number
         * of evaluations, and stopping early would simply throw away work the
         * user asked for. The eval test above (ls_budget.c: `calls * nproc >=
         * maxevals`) therefore subtracts nothing, and ls_budget_reserve is
         * read ONLY inside the `maxtime > 0` branch. This pins both halves of
         * that, because the cooperative stop now ends the run at the latch:
         * whatever the latch lets through is what TOTAL EVALUATIONS reports.
         *
         * At NPROC ranks the budget is shared, so each rank latches at
         * ceil(maxevals / nproc) -- the first call whose `calls * nproc`
         * reaches the budget. The evaluations that actually happened are the
         * calls BEFORE that one, and across the ranks they must stay at or
         * under <maxevaluation>: over it, the run overspends the budget it was
         * given; well under it, the reserve is eating evaluations. */
        {
            long maxevals = 30000;
            int  np;
            for (np = 1; np <= 4; np++) {
                long expect = (maxevals + np - 1) / np;   /* ceil */
                long performed;
                budget_global_reset();
                unsetenv("LSBUDGET_GLOBAL");
                e.test.maxtime          = 1.0e6;   /* far away: time cannot win */
                e.execution.maxfunevals = maxevals;
                e.execution.NPROC       = np;
                ls_budget_mark_start(&e);
                fired_at = 0;
                for (i = 1; i <= expect + 8; i++) {
                    if (budget_global_exhausted(&e, 0.0) == 1) { fired_at = i; break; }
                }
                performed = (long) (fired_at - 1) * np;
                printf("      eval latch at NPROC %d: call %d (expected %ld), "
                       "%ld evaluations performed of %ld\n",
                       np, fired_at, expect, performed, maxevals);
                ok(fired_at == (int) expect,
                   "the evaluation latch fires AT the budget, with no reserve "
                   "subtracted from it");
                ok(performed <= maxevals,
                   "so the evaluations that really happened never exceed "
                   "<maxevaluation>");
                ok(performed > maxevals - 2 * (long) np,
                   "and the budget is spent, not trimmed away by a reserve");
                ok(budget_global_latched_why() == BUDGET_LATCH_EVALS,
                   "and the guard names the EVALUATION budget, which is the fin "
                   "code the cooperative stop reports");
            }
            /* 8h'. The same runs told they are CeSS (version 1, which keeps the
             * latch, as every method but saCeSS and COSHADE does): the same
             * call. And told they are saCeSS or COSHADE: no latch, even past
             * the whole budget on this one rank, because the budget is shared
             * with ranks this guard cannot see. */
            for (np = 1; np <= 4; np++) {
                long expect = (maxevals + np - 1) / np;   /* ceil */
                int  k;
                char what[200];
                as_version(1, np, maxevals);
                budget_global_reset();
                e.test.maxtime          = 1.0e6;
                e.execution.maxfunevals = maxevals;
                e.execution.NPROC       = np;
                ls_budget_mark_start(&e);
                fired_at = 0;
                for (i = 1; i <= expect + 8; i++) {
                    if (budget_global_exhausted(&e, 0.0) == 1) { fired_at = i; break; }
                }
                snprintf(what, sizeof what, "NPROC %d, version 1: the latch is at call %ld, as "
                         "before (fired at %d)", np, expect, fired_at);
                ok(fired_at == (int) expect && budget_global_latched_why() == BUDGET_LATCH_EVALS,
                   what);
                for (k = 0; k < 2; k++) {
                    as_version(no_latch[k], np, maxevals);
                    budget_global_reset();
                    e.test.maxtime          = 1.0e6;
                    e.execution.maxfunevals = maxevals;
                    e.execution.NPROC       = np;
                    ls_budget_mark_start(&e);
                    fired_at = 0;
                    for (i = 1; i <= maxevals + 8; i++) {
                        if (budget_global_exhausted(&e, 0.0) == 1) { fired_at = i; break; }
                    }
                    snprintf(what, sizeof what, "NPROC %d, version %d: %ld calls and the guard "
                             "never fires (fired at %d)", np, no_latch[k], maxevals + 8, fired_at);
                    ok(fired_at == 0 && budget_global_latched_why() == 0, what);
                }
            }
            as_version(-1, 1, 0);
        }

        /* 8i. A LARGE <maxtime> DOES NOT MOVE THE EVALUATION LATCH.
         *
         * The shape of the run that hung: <maxevaluation> 30000 against
         * <maxtime> 1e6. The time reserve is computed from that 1e6 and is
         * enormous in absolute terms (capped at half the budget, so 5e5 s),
         * and if it were ever subtracted from the evaluation side there would
         * be no evaluation budget left at all. It is not: the reason is EVALS
         * and the latch is exactly where 8h put it. */
        {
            budget_global_reset();
            e.test.maxtime          = 1.0e6;
            e.execution.maxfunevals = 20;
            e.execution.NPROC       = 1;
            ls_budget_mark_start(&e);
            fired_at = 0;
            for (i = 1; i <= 40; i++) {
                if (budget_global_exhausted(&e, 0.0) == 1) { fired_at = i; break; }
            }
            ok(fired_at == 20,
               "an enormous <maxtime> beside a small <maxevaluation> leaves the "
               "evaluation latch exactly at the budget");
            ok(budget_global_latched_why() == BUDGET_LATCH_EVALS,
               "and the run stops on evaluations, not on the time reserve");

            /* 8i'. saCeSS and COSHADE: the time reserve is not taken for an
             * evaluation stop either -- the guard has none for them. */
            {
                int  k;
                char what[200];
                for (k = 0; k < 2; k++) {
                    as_version(no_latch[k], 3, 20);
                    budget_global_reset();
                    e.test.maxtime          = 1.0e6;
                    e.execution.maxfunevals = 20;
                    e.execution.NPROC       = 1;
                    ls_budget_mark_start(&e);
                    fired_at = 0;
                    for (i = 1; i <= 40; i++) {
                        if (budget_global_exhausted(&e, 0.0) == 1) { fired_at = i; break; }
                    }
                    snprintf(what, sizeof what, "version %d: an enormous <maxtime> beside a small "
                             "<maxevaluation> does not latch the guard", no_latch[k]);
                    ok(fired_at == 0 && budget_global_latched_why() == 0, what);
                }
                as_version(-1, 1, 0);
            }
        }

        /* 8j'. EVERY METHOD NAMED AS A RUN NAMES IT, AT THE RANKS IT RUNS ON.
         *
         * 8d', 8h' and 8i' tell budget_count_configure a version but leave the
         * fixture's method unnamed, so evaluating_processes takes its unknown-
         * version path and returns NPROC: the NPROC - 1 of hyper and saCDE (their
         * rank 0 does not evaluate in the loop) was never exercised, and neither
         * was the schedule of clock reads. Here e.methodScatterSearch->eSSversion
         * names the method as the parser does, budget_count_configure is told
         * what chargecooperativeparametersfortran_ tells it (getnumversion,
         * evaluating_processes) -- and nothing at all for the sequential
         * ScatterSearch and shade, which never call it -- and for each method:
         *   - evaluating_processes is NPROC - 1 for saCeSS, hyper, saCDE and
         *     COSHADE and NPROC for the others (master's rule, which v3 keeps);
         *   - CeSS, aCeSS_dist, eSSm, hyper and saCDE at 2, 3 and 4 ranks, and
         *     the sequential two: the evaluation latch fires at call
         *     ceil(maxevals / evaluating ranks), saying EVALUATIONS, as on
         *     master; and at 99 % of that budget the guard reads the clock on
         *     EVERY call, which only the evaluation fraction of the schedule
         *     (`calls * evaluating ranks / maxevals`, frac >= 0.98 gives a stride
         *     of 1 whatever the timing) can make it do with a 1e6 s <maxtime>;
         *   - saCeSS and COSHADE: no latch through the whole budget, and at the
         *     same point at most two clock reads in five calls (no evaluation
         *     fraction: the time fraction of a 1e6 s budget is nil, so the stride
         *     is the schedule's base one, 4 or more).
         * An edit that dropped the latch, or the evaluation fraction, for any of
         * the unchanged methods at any of these rank counts fails here. */
        {
            static const struct { int v; const char *name; } named[] = {
                { 1, "CeSS" }, { 2, "aCeSS_dist" }, { 4, "eSSm" }, { 5, "hyper" },
                { 6, "saCDE" }, { 0, "ScatterSearch" }, { 7, "shade" },
                { 3, "saCeSS" }, { 8, "coshade" } };
            const int n_named = (int) (sizeof named / sizeof named[0]);
            experiment_method_ScatterSearch ess;
            char vname[32];
            char what[260];
            const long maxevals = 100000;
            int  k, np;

            memset(&ess, 0, sizeof ess);
            e.methodScatterSearch = &ess;
            for (k = 0; k < n_named; k++) {
                const int v     = named[k].v;
                const int seq   = (v == 0 || v == 7);
                const int total = (v == 3 || v == 8);
                for (np = seq ? 1 : 2; np <= (seq ? 1 : 4); np++) {
                    int  ev, ev_want, fired_early = 0, fired_probe = 0;
                    long latch_at, probe_at, s0 = 0, s1 = 0;

                    snprintf(vname, sizeof vname, "%s", named[k].name);
                    ess.eSSversion          = vname;
                    e.test.maxtime          = 1.0e6;
                    e.execution.maxfunevals = maxevals;
                    e.execution.NPROC       = np;
                    ev = evaluating_processes(&e);
                    ev_want = (v == 3 || v == 5 || v == 6 || v == 8) ? np - 1 : np;
                    snprintf(what, sizeof what, "%s at NPROC %d: evaluating_processes is %d "
                             "(got %d), as on master", named[k].name, np, ev_want, ev);
                    ok(ev == ev_want, what);
                    if (ev < 1) ev = 1;

                    if (seq) as_version(-1, 1, 0);       /* never configured */
                    else     budget_count_configure(getnumversion(&e), np, 1, ev, maxevals, &e);
                    budget_global_reset();
                    ls_budget_mark_start(&e);
                    latch_at = (maxevals + ev - 1) / ev;
                    probe_at = (99 * maxevals / 100 + ev - 1) / ev;

                    fired_at = 0;
                    for (i = 1; i < (int) probe_at; i++)
                        if (budget_global_exhausted(&e, 0.0) == 1) { fired_early = i; break; }
                    (void) budget_global_debug_estimate(&s0);
                    for (i = 0; i < 5 && !fired_early; i++)
                        if (budget_global_exhausted(&e, 0.0) == 1) fired_probe = 1;
                    (void) budget_global_debug_estimate(&s1);
                    for (i = (int) probe_at + 5; !fired_early && !fired_probe && i <= (int) maxevals + 8; i++)
                        if (budget_global_exhausted(&e, 0.0) == 1) { fired_at = i; break; }

                    if (!total) {
                        snprintf(what, sizeof what, "%s at NPROC %d: the evaluation latch is at call %ld, "
                                 "saying EVALUATIONS, as on master (fired at %d)",
                                 named[k].name, np, latch_at,
                                 fired_early ? fired_early : (fired_probe ? (int) probe_at : fired_at));
                        ok(!fired_early && !fired_probe && fired_at == (int) latch_at &&
                           budget_global_latched_why() == BUDGET_LATCH_EVALS, what);
                        snprintf(what, sizeof what, "%s at NPROC %d: at 99%% of the budget the clock is "
                                 "read on every call (%ld reads in 5 calls), as on master",
                                 named[k].name, np, s1 - s0);
                        ok(s1 - s0 == 5, what);
                    } else {
                        snprintf(what, sizeof what, "%s at NPROC %d: no evaluation latch through %ld calls "
                                 "(fired at %d)", named[k].name, np, maxevals + 8,
                                 fired_early ? fired_early : (fired_probe ? (int) probe_at : fired_at));
                        ok(!fired_early && !fired_probe && fired_at == 0 &&
                           budget_global_latched_why() == 0, what);
                        snprintf(what, sizeof what, "%s at NPROC %d: and no evaluation fraction in the "
                                 "schedule (%ld clock reads in 5 calls at the same point, at most 2)",
                                 named[k].name, np, s1 - s0);
                        ok(s1 - s0 <= 2, what);
                    }
                }
            }
            e.methodScatterSearch = NULL;
            as_version(-1, 1, 0);
        }
    }

    /* 9. THE RESERVE CANNOT EAT THE BUDGET -- IN EITHER GUARD.
     *
     * The reserve is `t_safety + 2 * ema`. Only the second term scales with the
     * problem; t_safety is a flat flush-and-return allowance of 3 s, sized for
     * a model whose evaluation costs seconds, and on a short run that flat 3 s
     * IS the budget. The global guard was capped at a twentieth of the budget
     * after a 3 s BBOB control died at create_refset having evaluated nothing
     * (job 9745901_2); the LOCAL guard kept the uncapped version -- the same
     * defect in the same file, refusing to start a local search whose maxtime
     * is below LS_T_SAFETY.
     *
     * And the `2 * ema` term was covered by neither cap. One evaluation of
     * PEtab v4.0.0 costs ~12 s, so on a short budget the reserve alone exceeds
     * it and every evaluation after the first is refused -- from the first
     * timed checkpoint, i.e. from the head of the run rather than its tail.
     * The WHOLE reserve is capped at half the budget. */
    {
        /* 9a. The flat allowance, in the LOCAL guard. */
        ls_budget_reset(0);
        e.test.maxtime          = 3.0;
        e.execution.maxfunevals = 0;
        e.execution.NPROC       = 1;
        ls_budget_mark_start(&e);
        ok(ls_budget_stop(&e, 3.0) == 0,
           "local guard: a t_safety as large as the whole budget still lets the "
           "first evaluation run");
        ok(ls_budget_search_ran() == 1,
           "and the local search is recorded as having run");
        ls_budget_reset(0);
        ls_budget_mark_start(&e);
        ok(ls_budget_stop(&e, 30.0) == 0,
           "local guard: nor does a t_safety ten times the budget");
        /* Still bounded from the other end: case 3 above has an exhausted
         * budget stopping the search, and the cap must not have touched that. */
        ls_budget_reset(0);
        ls_budget_mark_start(&e);
        e.execution.initTIME -= 10.0;
        ok(ls_budget_stop(&e, 3.0) == 1,
           "local guard: and a budget that really is spent still stops it");

        /* 9b. The per-evaluation term, in the GLOBAL guard.
         *
         * An evaluation costing between a quarter and a half of the budget:
         * `2 * ema` is then larger than half the budget, so the uncapped
         * reserve refuses the SECOND evaluation of the run -- less than half
         * way through -- while the capped one lets it through and stops the
         * run in its second half, which is what a tail-trimming guard is for.
         * 0.7 s of a 2.0 s budget: uncapped threshold 0.6 s, capped 1.0 s. */
        budget_global_reset();
        e.test.maxtime          = 2.0;
        e.execution.maxfunevals = 0;
        e.execution.NPROC       = 1;
        ls_budget_mark_start(&e);
        ok(budget_global_exhausted(&e, 0.0) == 0,
           "global guard: the first evaluation of a fresh run always goes ahead");
        busy_wait(0.7);
        ok(budget_global_exhausted(&e, 0.0) == 0,
           "global guard: and so does the second, a third of the way in, however "
           "expensive the first one was");
        busy_wait(0.7);
        ok(budget_global_exhausted(&e, 0.0) == 1,
           "global guard: past the capped reserve it does stop");
        ok(budget_global_latched_why() == BUDGET_LATCH_TIME,
           "global guard: on the time budget");
    }

    /* 10. A LOCAL SEARCH IS NOT A GLOBAL EVALUATION.
     *
     * The global guard's estimate of one evaluation is the wall time between
     * two of its checkpoints over the global calls made in between, and the
     * reserve it keeps before <maxtime> is twice that estimate (plus the flat
     * flush allowance). nl2sol, fides, NLopt and CMA-ES evaluate without
     * calling it, so an interval that holds one of their searches holds the
     * whole search and only the few global calls around it: a search of D
     * seconds at a stride of k calls added 0.3 D / k to the estimate, and the
     * run latched the time guard 0.6 D / k seconds before <maxtime> (capped at
     * half of it) -- refusing, minutes early, the cost re-evaluation that ends
     * every later local search. The 2026-10-20 natural campaign: eSS's last
     * search refused in 5 of 10 B2 runs with nl2sol, 1 of 10 with dhc.
     *
     * Every local search arms the local guard (ls_budget_reset) when it
     * starts. 60 ms per global evaluation (the heavy stride, 4), then a 1.5 s
     * search that calls no global entry, then global calls until the guard has
     * timed one more interval: the estimate must still be one evaluation's
     * cost. Before the fix that interval held the search: ~0.17 s. */
    {
        const double dt_eval = 0.060;
        const double search  = 1.5;
        double ema_before, ema_after;
        long   n0 = 0, n1 = 0;
        int    i;

        unsetenv("LSBUDGET_GLOBAL");
        budget_global_reset();
        e.test.maxtime          = 600.0;    /* far away: only the estimate is watched */
        e.execution.maxfunevals = 0;
        e.execution.NPROC       = 1;
        ls_budget_mark_start(&e);
        for (i = 0; i < 12; i++) {
            (void) budget_global_exhausted(&e, 3.0);
            busy_wait(dt_eval);
        }
        ema_before = budget_global_debug_estimate(&n0);
        ls_budget_reset(1000);              /* a C local search starts ...    */
        busy_wait(search);                  /* ... and calls no global entry  */
        for (i = 0; i < 64; i++) {          /* bounded: the stride is 4 here  */
            (void) budget_global_exhausted(&e, 3.0);
            busy_wait(dt_eval);
            (void) budget_global_debug_estimate(&n1);
            if (n1 > n0) break;             /* the first interval timed after the search */
        }
        ema_after = budget_global_debug_estimate(NULL);
        printf("      global estimate: %.4f s before a %.1f s local search, %.4f s at the first "
               "interval timed after it (one evaluation: %.3f s; %ld samples, then %ld)\n",
               ema_before, search, ema_after, dt_eval, n0, n1);
        ok(ema_before > 0.5 * dt_eval && ema_before < 2.0 * dt_eval,
           "the global guard estimates one evaluation's cost from its own calls");
        ok(n1 > n0,
           "and goes on timing intervals after a local search");
        ok(ema_after > 0.5 * dt_eval && ema_after < 2.0 * dt_eval,
           "a local search between two global calls does not enter the estimate, so the "
           "reserve stays at the scale of one evaluation");
    }

    /* 11. THE EVALUATION THAT ENDS A LOCAL SEARCH IS MADE IF IT FITS.
     *
     * A local search hands its result to the method through one cost
     * evaluation of it (ssm_local_filters after call_local_solver, and the
     * final refinement's in finalize_algorithm). A search that ran into the end
     * of the run met the time latch there -- maxtime minus the reserve -- and
     * that evaluation was refused, so the run ended with /global at the point
     * from before the search (measurement V, 2026-10-21, shade roulette at 300 s:
     * PLANG 4.0.0 /global 9997.41 against an anytime record of -1292.14). The
     * callers arm it (lsbudgetendofsearch_) and the latch lets it through when
     * the per-evaluation estimate says it ends by <maxtime>; the evaluation
     * after it is refused again, one that would end past <maxtime> is refused,
     * and an evaluation budget is the budget. */
    {
        const double dt_eval = 0.020;
        int i, latched = 0;

        unsetenv("LSBUDGET_GLOBAL");
        budget_global_reset();
        e.test.maxtime          = 100.0;
        e.execution.maxfunevals = 0;
        e.execution.NPROC       = 1;
        ls_budget_mark_start(&e);
        for (i = 0; i < 8; i++) {
            (void) budget_global_exhausted(&e, 3.0);
            busy_wait(dt_eval);
        }
        e.execution.initTIME -= 98.0;       /* 98 s in: inside the ~3 s reserve, 2 s before maxtime */
        for (i = 0; i < 1000 && !latched; i++) latched = budget_global_exhausted(&e, 3.0);
        ok(latched && budget_global_latched_why() == BUDGET_LATCH_TIME,
           "end of search: 2 s before <maxtime>, inside the reserve, the time guard latches");
        ok(budget_global_exhausted(&e, 3.0) == 1,
           "end of search: and refuses an ordinary evaluation");
        lsbudgetendofsearch_();
        ok(budget_global_exhausted(&e, 3.0) == 0,
           "end of search: but makes the evaluation that ends a local search, which ends in time");
        ok(budget_global_exhausted(&e, 3.0) == 1,
           "end of search: once -- the evaluation after it is refused again");
        e.execution.initTIME -= 1.999;      /* 1 ms before maxtime; an evaluation costs ~20 ms */
        lsbudgetendofsearch_();
        ok(budget_global_exhausted(&e, 3.0) == 1,
           "end of search: an evaluation that would end past <maxtime> is refused");

        budget_global_reset();
        e.test.maxtime          = 0.0;
        e.execution.maxfunevals = 5;
        ls_budget_mark_start(&e);
        for (i = 0; i < 10; i++) if (budget_global_exhausted(&e, 0.0)) break;
        lsbudgetendofsearch_();
        ok(budget_global_latched_why() == BUDGET_LATCH_EVALS && budget_global_exhausted(&e, 0.0) == 1,
           "end of search: the evaluation budget is not stretched by it");
    }

    /* 12. A DERIVATIVE EVALUATION IS NOT STARTED WHEN IT CANNOT END BY <maxtime>.
     *
     * ls_budget_deriv_refuse, asked by calcj_, fides_eval_cb (derivatives) and
     * fitnessfunction_nlopt (LBFGS, VAR1) before such an evaluation, says no when
     * the time left is shorter than the last evaluation of the same kind took in
     * this run; ls_budget_deriv_done records that length. Per kind, per run, and
     * never without a <maxtime>. */
    {
        int r;
        budget_global_reset();
        e.test.maxtime = 10.0;
        ls_budget_mark_start(&e);
        ok(ls_budget_deriv_debug_last(LS_DERIV_GRADIENT) < 0.0 && ls_budget_deriv_debug_last(LS_DERIV_JACOBIAN) < 0.0,
           "derivatives: a new run has timed no derivative evaluation");
        ok(ls_budget_deriv_refuse(&e, LS_DERIV_GRADIENT) == 0,
           "derivatives: the first gradient of a run is not refused: nothing to go by");
        busy_wait(0.05);
        ls_budget_deriv_done(LS_DERIV_GRADIENT);
        ok(ls_budget_deriv_debug_last(LS_DERIV_GRADIENT) >= 0.05 && ls_budget_deriv_debug_last(LS_DERIV_GRADIENT) < 1.0,
           "derivatives: its length is recorded, ~0.05 s");
        e.execution.initTIME -= 9.93;     /* ~0.02 s left (0.05 s have passed), less than the gradient's 0.05 s */
        ok(ls_budget_deriv_refuse(&e, LS_DERIV_GRADIENT) == 1,
           "derivatives: with less time left than the last gradient took, another is not started");
        ok(ls_budget_deriv_refuse(&e, LS_DERIV_JACOBIAN) == 0,
           "derivatives: per kind -- no Jacobian timed yet, so a Jacobian is not refused by the gradient's length");
        ls_budget_deriv_done(LS_DERIV_JACOBIAN);
        e.execution.initTIME += 9.0;      /* 9.02 s left */
        ok(ls_budget_deriv_refuse(&e, LS_DERIV_GRADIENT) == 0,
           "derivatives: with more time left than the last one took, it is started");
        ls_budget_deriv_done(LS_DERIV_GRADIENT);
        budget_global_reset();            /* the next run */
        ls_budget_mark_start(&e);
        e.execution.initTIME -= 9.999;    /* 1 ms left */
        ok(ls_budget_deriv_debug_last(LS_DERIV_GRADIENT) < 0.0 && ls_budget_deriv_refuse(&e, LS_DERIV_GRADIENT) == 0,
           "derivatives: per run -- budget_global_reset forgets the lengths, and the new run's first is made");
        ls_budget_deriv_done(LS_DERIV_GRADIENT);
        e.test.maxtime = 0.0;             /* no time budget: a run bounded by evaluations */
        r = ls_budget_deriv_refuse(&e, LS_DERIV_GRADIENT);
        ls_budget_deriv_done(LS_DERIV_GRADIENT);
        ok(r == 0 && ls_budget_deriv_refuse(&e, LS_DERIV_GRADIENT) == 0,
           "derivatives: a run with no <maxtime> is never refused one");
        ls_budget_deriv_done(LS_DERIV_GRADIENT);
        ls_budget_deriv_done(LS_DERIV_HESSIAN);   /* a done with nothing in flight records nothing */
        ok(ls_budget_deriv_debug_last(LS_DERIV_HESSIAN) < 0.0 && ls_budget_deriv_refuse(&e, -1) == 0 &&
           ls_budget_deriv_refuse(&e, LS_DERIV_KINDS) == 0,
           "derivatives: a done with nothing in flight records nothing; a kind out of range is never refused");
    }

    /* 13. THE RUN'S DEADLINE, FOR AN EVALUATION IN PROGRESS.
     *
     * ls_budget_deadline_passed is the question the AMIGO library asks while a
     * solve runs (amigo_set_time_guard): yes from <maxtime> on, on the clock and
     * from the start every guard here uses, only while a run has armed it
     * (execute_Solver), never without a <maxtime>; initTIME is read at each
     * question (the MPI methods re-mark it after execute_Solver did). And
     * ls_budget_deadline_take_stop tells the evaluation entry point whether a
     * yes was given since it last asked. */
    {
        budget_global_reset();
        e.test.maxtime = 10.0;
        ls_budget_deadline_disarm();
        ls_budget_mark_start(&e);
        e.execution.initTIME -= 20.0;     /* 20 s into a 10-s run */
        ok(ls_budget_deadline_passed() == 0 && ls_budget_deadline_take_stop() == 0,
           "deadline: disarmed -- outside a run -- it never says yes, past <maxtime> or not");
        ls_budget_deadline_arm(&e);
        ok(ls_budget_deadline_passed() == 1, "deadline: armed, past <maxtime> it says yes");
        ok(ls_budget_deadline_take_stop() == 1 && ls_budget_deadline_take_stop() == 0,
           "deadline: the entry point takes that yes once, and it is cleared");
        ls_budget_mark_start(&e);         /* a re-mark: initTIME is read at each question, not kept at arming */
        e.execution.initTIME -= 9.9;      /* 0.1 s before <maxtime> */
        ok(ls_budget_deadline_passed() == 0 && ls_budget_deadline_take_stop() == 0,
           "deadline: 0.1 s before <maxtime> it says no, and records no yes");
        busy_wait(0.15);
        ok(ls_budget_deadline_passed() == 1, "deadline: and yes once <maxtime> has passed on the clock it reads");
        (void) ls_budget_deadline_take_stop();
        e.test.maxtime = 0.0;             /* a run bounded by evaluations only */
        ok(ls_budget_deadline_passed() == 0 && ls_budget_deadline_take_stop() == 0,
           "deadline: a run with no <maxtime> never sees it");
        e.test.maxtime = 10.0;
        ls_budget_deadline_disarm();      /* the run has ended */
        ok(ls_budget_deadline_passed() == 0, "deadline: disarmed again when the run ends");
    }

    /* 14. THE BOUND INSIDE AN ITERATION (saCeSS and COSHADE).
     *
     * Their <maxevaluation> is the run's total, and before the bound only the
     * stop between iterations knew it: a worker past the budget finished its
     * iteration, so that saCeSS at dim 300 ended at 1.9 E and COSHADE at dim 200
     * at 2.9 E. From budget_count_open on, budget_global_exhausted asks the gate
     * before every evaluation of a worker. It admits while the run's total as
     * the worker knows it (its count at the last re-anchoring, the admissions
     * since, and what the others sent) is below E; it refuses for good once it
     * is not (spent: the crosser, or a follower that heard a crosser's flag); it
     * refuses without becoming spent while saCeSS's estimate of the workers not
     * heard from yet reaches E (blind); it admits a local search's evaluations
     * without counting them (the window); and it gates nothing after
     * budget_count_close. Who trips the stop between iterations is
     * budget_count_trips, asked here in b, i, l, m and p and on rank 0. Rank 1
     * of 4 (rank 2 in m and p), 3 evaluating ranks, this fixture's experiment. No MPI in
     * this build: a count "received" is injected (budget_count_debug_inject,
     * negative = flagged) and a send is only counted. */
    {
        budget_gate_state g, g0, g1;
        char what[300];
        long a, i, n0, n1, s0, s1, s2, own, v, adm0;
        double ema0, ema1;
        int  k, latched;

        unsetenv("LSBUDGET_GLOBAL");
        e.methodScatterSearch = NULL;

        /* The state every configured solve starts from, for (o). */
        bound_solve(&e, 3, 1, 1000, 0.0);
        g0 = gate_now();

        /* (a) Before the bound opens nothing is gated: the initial population
         *     is never cut. */
        bound_solve(&e, 3, 1, 10, 0.0);
        a = attempts(&e, 1000);
        g = gate_now();
        ok(a == 1000 && g.adm == 0 && !g.gate_on && g.n_refused == 0,
           "14a: before budget_count_open, 1000 evaluations at E 10 are all admitted, "
           "none counted by the gate");

        /* (b) Refused from the evaluation that would take the view to E: open at
         *     100, 400 from each of the two other workers, E 1000. */
        bound_solve(&e, 3, 1, 1000, 0.0);
        budget_count_open(100, 0);
        g14_own = 100;
        budget_count_debug_inject(2, 400);
        budget_count_debug_inject(3, 400);
        a = attempts(&e, 1000);
        g = gate_now();
        snprintf(what, sizeof what, "14b: open at 100, 800 from the others, E 1000: exactly 100 "
                 "admitted (%ld), the other 900 refused (%ld)", a, g.n_refused);
        ok(a == 100 && g.n_refused == 900, what);
        ok(budget_global_latched_why() == 0,
           "14b: a refusal of the bound sets no latch and gives no reason (the stop stays "
           "the between-iteration test)");
        snprintf(what, sizeof what, "14b: every refusal is a skipped evaluation "
                 "(ls_budget_skipped_count %ld)", ls_budget_skipped_count());
        ok(ls_budget_skipped_count() == 900, what);
        ok(g.spent && g.crosser && !g.follower,
           "14b: the worker whose own evaluation took the view to E is the crosser, spent");
        ok(budget_count_trips(1000, 1000) == 1 && budget_count_trips(999, 1000) == 0,
           "14b: the crosser trips the stop at a view of E (budget_count_trips), not below it");
        bound_solve(&e, 3, 0, 1000, 0.0);
        budget_count_open(5000, 0);
        ok(budget_count_trips(5000, 1000) == 0,
           "14b: rank 0 never trips the evaluation stop, whatever its view");

        /* (c) A team's share: inside an OpenMP team only the share of the budget
         *     left is admitted, and no thread makes the exchange (the library asks
         *     MPI for no thread support). */
#ifdef _OPENMP
        bound_solve(&e, 3, 1, 400, 0.0);
        budget_count_open(0, 0);
        n0 = gate_now().n_exchange;
        a = 0;
#pragma omp parallel for num_threads(4) reduction(+:a) schedule(dynamic, 16)
        for (i = 0; i < 10000; i++) a += attempt(&e);
        g = gate_now();
        /* With no refresh inside the team, the thresholds stay those of the
           open: a thread is admitted while the ticket is within the refresh
           interval s or the share ceil(400/3) = 134, whichever is larger, so
           the team admits exactly that many, however the threads interleave. */
        snprintf(what, sizeof what, "14c: 4 OpenMP threads, 10000 attempts after open at 0, "
                 "E 400: %ld admitted, exactly max(ceil(400/3), s %ld) = %ld", a, g.s_last,
                 (g.s_last > 134) ? g.s_last : 134L);
        ok(a == ((g.s_last > 134) ? g.s_last : 134L), what);
        ok(g.n_exchange == n0 && g.n_refresh == 0 && g.n_timed == 0 && g.n_blindchk == 0,
           "14c: no thread of the team refreshed, so none probed or sent");
#else
        printf("info: 14c skipped: built without -fopenmp\n");
        (void) n0;
#endif

        /* (d) A local search's window: admitted, not counted, closed by the
         *     evaluation that ends the search or by a skipped search. */
        bound_solve(&e, 3, 1, 100000, 0.0);
        budget_count_open(100, 0);
        g14_own = 100;
        (void) attempts(&e, 10);
        own = g14_own;
        (void) budgetcountsyncview_(&own);
        g = gate_now();
        n0 = g.adm;
        ok(g.search == 1, "14d: budgetcountsyncview_ opens a local search's window");
        a = attempts(&e, 500);
        g = gate_now();
        ok(a == 500 && g.adm == n0 && g.n_win == 500,
           "14d: inside it 500 evaluations are admitted and none counted by the gate");
        lsbudgetendofsearch_();
        a = attempts(&e, 1);
        g = gate_now();
        ok(a == 1 && g.search == 0 && g.adm == n0,
           "14d: the evaluation that ends the search is admitted and closes the window");
        own = g14_own;
        (void) budgetcountsyncview_(&own);
        {
            int sk = 1, cap = 10, cap_new = 0;
            long view = own;
            long long me = 100000;
            budgetcountnotesearch_(&sk, &cap, &cap_new, &view, &me);
        }
        ok(gate_now().search == 0,
           "14d: a search skipped for want of budget (budgetcountnotesearch_) closes its window");

        /* (e) After budget_count_close nothing is gated: the final refinement
         *     keeps its whole <evalmax>. */
        bound_solve(&e, 3, 1, 1000, 0.0);
        budget_count_open(1000, 0);              /* the init alone reached E */
        a = attempts(&e, 10);
        g = gate_now();
        ok(a == 0 && g.spent, "14e: a worker spent at open refuses");
        budget_count_close(1000);
        a = attempts(&e, 1000);
        g = gate_now();
        snprintf(what, sizeof what, "14e: after budget_count_close, spent, 1000 evaluations are "
                 "admitted (%ld) and none skipped after close (%ld)",
                 a, ls_budget_skipped_count() - g.skipped_at_close);
        ok(a == 1000 && !g.gate_on && ls_budget_skipped_count() - g.skipped_at_close == 0, what);
        bound_solve(&e, 3, 1, 100000, 0.0);
        budget_count_open(10, 0);
        budget_count_close(10);
        a = attempts(&e, 1000);
        ok(a == 1000 && gate_now().adm == 0, "14e: and not spent: 1000 admitted, none counted");

        /* (f) Every other method: budget_count_open is a no-op, the guard answers
         *     what it answers without it, and every counter of the bound stays 0. */
        {
            static const int others[] = { 1, 2, 4, 5, 6, 7 };
            for (k = 0; k < 6; k++) {
                int r0[60], r1[60], same = 1;
                bound_solve(&e, others[k], 1, 40, 0.0);
                for (i = 0; i < 60; i++) r0[i] = budget_global_exhausted(&e, 0.0);
                bound_solve(&e, others[k], 1, 40, 0.0);
                budget_count_open(0, 0);
                own = 0;
                {
                    int coll = 1;
                    budgetcountopen_(&own, &coll);
                }
                for (i = 0; i < 60; i++) r1[i] = budget_global_exhausted(&e, 0.0);
                budget_count_close(60);
                for (i = 0; i < 60; i++) if (r0[i] != r1[i]) same = 0;
                g = gate_now();
                snprintf(what, sizeof what, "14f: version %d: open changes nothing (the same %s), "
                         "gate never on, every counter of the bound 0, not holding",
                         others[k], same ? "answers" : "answers NOT");
                ok(same && !g.gate_on && !g.bound && g.adm == 0 && g.n_refresh == 0 &&
                   g.n_timed == 0 && g.n_blindchk == 0 && g.n_refused == 0 && g.n_win == 0 &&
                   g.n_exchange == 0 && g.own_open == -1 && g.own_close == -1 &&
                   budgetcountholding_() == 0, what);
            }
        }

        /* (g) A run bounded by time: E 1e12 and <maxtime> 30. A million
         *     admissions on the fast path, no refresh, no clock read for the
         *     bound (no timed refresh armed), no send. */
        bound_solve(&e, 3, 1, 1000000000000L, 30.0);
        busy_wait(0.01);
        budget_count_open(100, 0);
        a = attempts(&e, 1000000);
        g = gate_now();
        snprintf(what, sizeof what, "14g: E 1e12, <maxtime> 30: 1e6 admitted (%ld), refreshes %ld, "
                 "timed %ld, timed refresh armed %d, sends %ld", a, g.n_refresh, g.n_timed,
                 g.timed, sent_now());
        ok(a == 1000000 && g.n_refresh == 0 && g.n_timed == 0 && g.timed == 0 && sent_now() == 0,
           what);

        /* (h) With no <maxtime> the verdict returns at once; the gate is asked
         *     before it and still refuses. */
        bound_solve(&e, 8, 1, 100, 0.0);
        budget_count_open(100, 1);
        a = attempts(&e, 10);
        ok(a == 0 && budget_global_latched_why() == 0,
           "14h: no <maxtime>, E reached at open: the gate refuses all the same");
        /* The gate is asked BEFORE the verdict: a refused attempt never counts
           as a call of the time guard, never reaches a checkpoint and never
           enters the estimate. With <maxtime> 100 every verdict call would; the
           schedule holds its stride at 1 until two intervals are timed, so 10000
           calls of it would take samples. */
        bound_solve(&e, 8, 1, 100, 100.0);
        budget_count_open(100, 1);
        ema0 = budget_global_debug_estimate(&n0);
        a = attempts(&e, 10000);
        ema1 = budget_global_debug_estimate(&n1);
        snprintf(what, sizeof what, "14h: <maxtime> 100, spent: 10000 refusals (%ld admitted) "
                 "leave the time guard's samples (%ld -> %ld) and estimate untouched", a, n0, n1);
        ok(a == 0 && n1 == n0 && ema1 == ema0 && budget_global_latched_why() == 0, what);

        /* (i) LSBUDGET_GLOBAL=0 turns the bound off with the rest of the guard. */
        setenv("LSBUDGET_GLOBAL", "0", 1);
        bound_solve(&e, 3, 1, 100, 0.0);
        budget_count_open(100, 0);
        a = attempts(&e, 1000);
        budget_count_debug_inject(2, -(50 + 1));
        g = gate_now();
        ok(a == 1000 && !g.bound && !g.gate_on && !g.spent && !g.crosser && !g.follower &&
           budget_count_follower() == 0 && budgetcountholding_() == 0 &&
           budget_count_trips(1100, 100) == 1,
           "14i: LSBUDGET_GLOBAL=0: nothing refused past E, no role after a flagged count, "
           "no follower, and a view >= E trips (the stop before the bound)");
        unsetenv("LSBUDGET_GLOBAL");

        /* (j) The evaluation that ends a local search. */
        bound_solve(&e, 3, 1, 100, 0.0);
        budget_count_open(100, 0);
        lsbudgetendofsearch_();
        ok(attempts(&e, 1) == 0,
           "14j: outside a window, on a spent worker, the evaluation that ends a search is refused");
        bound_solve(&e, 3, 1, 100000, 0.0);
        budget_count_open(100, 0);
        own = 100;
        (void) budgetcountsyncview_(&own);
        lsbudgetendofsearch_();
        a = attempts(&e, 1);
        ok(a == 1 && gate_now().search == 0,
           "14j: inside a window it is admitted and closes the window");
        /* Case 11's time-latch exemption, with the bound open. */
        bound_solve(&e, 3, 1, 1000000000L, 100.0);
        budget_count_open(0, 0);
        for (i = 0; i < 8; i++) {
            (void) attempt_ts(&e, 3.0);
            busy_wait(0.020);
        }
        e.execution.initTIME -= 98.0;
        latched = 0;
        adm0 = gate_now().adm;
        n0 = 0;
        for (i = 0; i < 1000 && !latched; i++) {
            latched = budget_global_exhausted(&e, 3.0);
            if (!latched) n0++;
        }
        ok(latched && budget_global_latched_why() == BUDGET_LATCH_TIME &&
           budget_global_exhausted(&e, 3.0) == 1,
           "14j: with the bound open, 2 s before <maxtime> the time guard latches and refuses");
        /* The call that latched was admitted by the gate first: the gate takes
           it back (budget_count_gate_undo), so it counts only evaluations made. */
        snprintf(what, sizeof what, "14j: the gate counted %ld admissions for the %ld made "
                 "before the latch: the refused one was taken back", gate_now().adm - adm0, n0);
        ok(gate_now().adm - adm0 == n0, what);
        lsbudgetendofsearch_();
        ok(budget_global_exhausted(&e, 3.0) == 0 && budget_global_exhausted(&e, 3.0) == 1,
           "14j: and still makes the evaluation that ends a local search, once (case 11)");

        /* (k) Blind: saCeSS opens with no collective, so a worker counts each
         *     worker not heard from yet as its own count at open. */
        bound_solve(&e, 3, 1, 800, 0.0);
        budget_count_open(300, 0);
        g14_own = 300;
        a = attempts(&e, 5);
        g = gate_now();
        ok(a == 0 && g.blind && !g.spent && g.n_refused == 5 && g.n_blindchk == 5,
           "14k: open at 300, two workers unheard (estimate 900 >= E 800): blind, refused, "
           "not spent, one re-check per attempt");
        own = 300;
        v = budgetcountsyncview_(&own);
        snprintf(what, sizeof what, "14k: blind, budgetcountsyncview_ answers %ld >= E (the search "
                 "is skipped), opens no window, and adapt_slave is held", v);
        ok(v >= 800 && gate_now().search == 0 && budgetcountholding_() == 1, what);
        budget_count_debug_inject(2, 100);
        budget_count_debug_inject(3, 100);
        a = attempts(&e, 1);
        g = gate_now();
        ok(a == 1 && !g.blind && !g.spent && g.unheard == 0 && budgetcountholding_() == 0,
           "14k: heard from both (view 500): admitted again");
        bound_solve(&e, 3, 1, 800, 0.0);
        budget_count_open(300, 0);
        budget_count_debug_inject(2, 250);
        a = attempts(&e, 1);
        g = gate_now();
        ok(a == 0 && g.blind && g.unheard == 1,
           "14k: rank 3 still unheard (550 + 300 >= 800): blind");
        busy_wait(0.15);                  /* the 0.1 s the estimate used to last */
        budget_count_debug_expire();
        a = attempts(&e, 1);
        g = gate_now();
        ok(a == 0 && g.blind && g.unheard == 1,
           "14k: the estimate does not expire: past 0.1 s and a timed refresh, rank 3 "
           "unheard, still blind");
        budget_count_debug_inject(3, 1);  /* any count: rank 3 has opened */
        a = attempts(&e, 1);
        g = gate_now();
        ok(a == 1 && !g.blind && g.unheard == 0,
           "14k: once rank 3 is heard from (view 300 + 250 + 1 = 551 < E 800): admitted");

        /* (l) A follower at once: a flagged count makes this worker spent
         *     whatever its own view says. */
        bound_solve(&e, 3, 1, 800, 0.0);
        budget_count_open(100, 0);
        g14_own = 100;
        budget_count_debug_inject(2, 200);
        budget_count_debug_inject(3, 200);
        a = attempts(&e, 1);
        budget_count_debug_inject(2, -(250 + 1));
        g = gate_now();
        ok(a == 1 && g.follower && g.spent && !g.crosser && budget_count_follower() == 1,
           "14l: view 551 < E 800, a flagged count from rank 2: a follower at once, spent");
        ok(budget_count_trips(800, 800) == 0 && budget_count_trips(5000, 800) == 0,
           "14l: a follower does not trip the stop, whatever its view (budget_count_trips)");
        own = g14_own;
        v = budgetcountsyncview_(&own);
        snprintf(what, sizeof what, "14l: budgetcountsyncview_ answers E (%ld)", v);
        ok(v == 800, what);
        s0 = sent_now();
        (void) budget_count_sync(g14_own + 1000, 0);
        s1 = sent_now();
        ok(s1 == s0 && attempts(&e, 10) == 0,
           "14l: a follower sends no further count (but a final one) and refuses");

        /* (m) The crosser, and the tie-break between crossers (rank 2 here). */
        bound_solve(&e, 3, 2, 200, 0.0);
        budget_count_open(100, 0);
        g14_own = 100;
        budget_count_debug_inject(1, 10);
        budget_count_debug_inject(3, 10);
        a = attempts(&e, 200);
        g = gate_now();
        s1 = sent_now();
        snprintf(what, sizeof what, "14m: own count crossing E (80 admitted: %ld), no flag heard: "
                 "the crosser, its count sent flagged to the W - 1 = 2 other workers "
                 "(flagged sends %ld, owed left %d)", a, g.n_flag_sent, g.owed);
        ok(a == 80 && g.crosser && !g.follower && g.spent && g.n_flag_sent == 2 && g.owed == 0,
           what);
        (void) budget_count_sync(g14_own, 1);
        g1 = gate_now();
        s2 = sent_now();
        snprintf(what, sizeof what, "14m: every later send is flagged (%ld sends after the "
                 "crossing, flagged %ld)", s2 - s1, g1.n_flag_sent - g.n_flag_sent);
        ok(s2 > s1 && g1.n_flag_sent - g.n_flag_sent == s2 - s1, what);
        budget_count_debug_inject(3, -(30 + 1));
        ok(budget_count_follower() == 0 && budget_count_trips(200, 200) == 1,
           "14m: a flagged count from a higher rank (3) leaves crosser 2 the one that trips");
        budget_count_debug_inject(1, -(20 + 1));
        ok(budget_count_follower() == 1 && budget_count_trips(200, 200) == 0,
           "14m: one from a lower rank (1) demotes it: it trips no stop");

        /* (n) The time-triggered refresh: armed when the evaluation budget can
         *     bind before <maxtime> (none here), due at its deadline. */
        bound_solve(&e, 3, 1, 100000, 0.0);
        busy_wait(0.01);
        budget_count_open(100, 0);
        g14_own = 100;
        (void) budget_count_sync(200, 0);
        g = gate_now();
        ok(g.timed == 1, "14n: E 1e5, no <maxtime>: after a re-anchoring with progress the "
                         "timed refresh is armed");
        n0 = g.n_timed;
        budget_count_debug_expire();
        a = attempts(&e, 1);
        g = gate_now();
        snprintf(what, sizeof what, "14n: at its deadline the next admission refreshes by time "
                 "(timed %ld -> %ld)", n0, g.n_timed);
        ok(a == 1 && g.n_timed == n0 + 1, what);

        /* (p) The role at the trip. A crosser trips the stop before a lower
         *     crosser's flag reaches it (the lead-time race of "WHO TRIPS"), and
         *     decodes the flag afterwards, in the final count's exchange or a
         *     later stop test: it ends the solve demoted, and it tripped as a
         *     crosser. The end-of-solve line says both; blocks 1me and 1mh check
         *     the stoppers' trip role. Rank 2, as in (m). Seen once in 84 runs
         *     (COSHADE, E 1e5, np 12, 2026-11-19), where the end-of-solve role
         *     alone made the stopper look like one that had not crossed. */
        bound_solve(&e, 3, 2, 200, 0.0);
        budget_count_open(100, 0);
        g14_own = 100;
        budget_count_debug_inject(1, 10);
        budget_count_debug_inject(3, 10);
        (void) attempts(&e, 200);
        g = gate_now();
        ok(g.crosser && g.role == BUDGET_ROLE_CROSSER && g.trip_role == BUDGET_ROLE_NOT_TRIPPED,
           "14p: a crosser that has not tripped: role crosser, no trip role");
        /* The stop test: budget_count_trips, then the final count. */
        ok(budget_count_trips(g14_own + 20, 200) == 1, "14p: it trips the stop (budget_count_trips)");
        (void) budget_count_sync(g14_own, 1);
        g = gate_now();
        ok(g.trip_role == BUDGET_ROLE_CROSSER, "14p: the final count latches the trip role: crosser");
        budget_count_debug_inject(1, -(20 + 1));   /* rank 1's flag, after the trip */
        (void) budget_count_sync(g14_own, 0);      /* a later stop test */
        g = gate_now();
        snprintf(what, sizeof what, "14p: a lower crosser's flag after the trip: role demoted (%d), "
                 "trip role still crosser (%d)", g.role, g.trip_role);
        ok(g.role == BUDGET_ROLE_DEMOTED && g.trip_role == BUDGET_ROLE_CROSSER &&
           budget_count_follower() == 1, what);
        {
            char line[2048];
            end_solve_line(line, sizeof line);
            if (strstr(line, "role demoted, trip role crosser") == NULL)
                printf("      end-of-solve line: %s", line);
            ok(strstr(line, "stopped the run on evaluations: yes") != NULL &&
               strstr(line, "role demoted, trip role crosser") != NULL,
               "14p: the end-of-solve line says \"stopped the run on evaluations: yes\" and "
               "\"role demoted, trip role crosser\"");
        }
        /* A worker that never tripped says "trip role -". */
        bound_solve(&e, 3, 2, 200, 0.0);
        budget_count_open(100, 0);
        budget_count_debug_inject(1, -(150 + 1));
        g = gate_now();
        ok(g.role == BUDGET_ROLE_FOLLOWER && g.trip_role == BUDGET_ROLE_NOT_TRIPPED,
           "14p: a follower that did not trip: role follower, no trip role");

        /* (q) A worker the run has left behind. It was silent while the others
         *     spent the budget and stopped the run; the counts could not reach
         *     it and its view stayed far below E, and only the stop signal (tag
         *     200) did -- at dimension 1759 such a worker then admitted its
         *     whole iteration, most of a 1.13-1.18 E overshoot. The gate asks
         *     the stop probe the cooperative code registers (peer_stop_arrived)
         *     at each refresh and, once it has refreshed, before a local
         *     search: once a peer has stopped, this worker is a follower --
         *     spent, no flag decoded, no trip -- and refuses from that refresh
         *     on. Asked nowhere else: not on the fast path, not once spent, not
         *     before a search ahead of the first refresh, not in a run bounded
         *     by time (no refresh, no search lost).
         *     initTIME is put a long way back, so that the run's mean rate does
         *     not arm an early timed refresh. */
        {
            long nf, calls0;
            char line[2048];

            bound_solve(&e, 3, 1, 1000, 0.0);
            ok(gate_now().probe == 0, "14q: a configured solve has no stop probe");
            e.execution.initTIME -= 1.0e6;
            budget_count_open(100, 0);
            g14_own = 100;
            budget_count_debug_inject(2, 100);
            budget_count_debug_inject(3, 100);
            budget_count_stop_probe(probe14, &e);   /* initcooperativestoppingcriteriaess_ */
            g14_peer_stopped = 0;
            g14_probe_calls = 0;
            g = gate_now();
            nf = g.fast - g.adm;
            a = attempts(&e, nf);
            snprintf(what, sizeof what, "14q: %ld admissions on the fast path, the probe asked %ld "
                     "times (0)", a, g14_probe_calls);
            ok(g.probe == 1 && nf >= 10 && a == nf && g14_probe_calls == 0, what);
            a = attempts(&e, 1);
            g = gate_now();
            ok(a == 1 && g14_probe_calls == 1 && g.n_refresh == 1 && !g.spent,
               "14q: the refresh asks the probe once; no peer has stopped: admitted");
            g14_peer_stopped = 1;                   /* a peer's tag 200 has arrived */
            nf = g.fast - g.adm;
            a = attempts(&e, nf + 100);
            g = gate_now();
            /* The view grew by 258 in microseconds at that refresh, so the timed
               refresh may come first: at most the admissions to the next refresh
               by count. */
            snprintf(what, sizeof what, "14q: a peer has stopped the solve: admitted %ld, at most "
                     "the %ld to the next refresh, then refused (%ld), a follower without a flag",
                     a, nf, g.n_refused);
            ok(a <= nf && a + g.n_refused == nf + 100 && g.spent && g.follower && !g.crosser &&
               !g.flag_seen && !g.blind && g.n_stop_seen == 1 && g14_probe_calls == 2, what);
            ok(budget_count_follower() == 1 && budget_count_trips(5000, 1000) == 0 &&
               budget_count_holding() == 1 && g.role == BUDGET_ROLE_FOLLOWER &&
               g.trip_role == BUDGET_ROLE_NOT_TRIPPED,
               "14q: it does not trip the stop (budget_count_trips), adapt_slave is held, "
               "role follower, no trip role");
            own = g14_own;
            v = budgetcountsyncview_(&own);
            ok(v >= 1000 && gate_now().search == 0 && g14_probe_calls == 2,
               "14q: budgetcountsyncview_ answers E (no search), the probe not asked again");
            end_solve_line(line, sizeof line);
            if (strstr(line, "stop seen 1, role follower, trip role -") == NULL)
                printf("      end-of-solve line: %s", line);
            ok(strstr(line, "stop seen 1, role follower, trip role -") != NULL,
               "14q: the end-of-solve line says \"stop seen 1, role follower, trip role -\"");

            /* Before a local search: asked once the gate has refreshed, i.e.
               once the evaluation budget has come within this worker's reach
               (a run bounded by time never refreshes: below). Before its first
               refresh a worker keeps its search whatever a peer did. */
            bound_solve(&e, 3, 1, 1000, 0.0);
            e.execution.initTIME -= 1.0e6;
            budget_count_open(100, 0);
            g14_own = 100;
            budget_count_debug_inject(2, 100);
            budget_count_debug_inject(3, 100);
            budget_count_stop_probe(probe14, &e);
            g14_peer_stopped = 1;
            g14_probe_calls = 0;
            own = g14_own;
            v = budgetcountsyncview_(&own);
            g = gate_now();
            snprintf(what, sizeof what, "14q: before a local search, no refresh yet, a peer's stop: "
                     "budgetcountsyncview_ answers %ld < E, the window opens, the probe asked %ld "
                     "times (0)", v, g14_probe_calls);
            ok(v < 1000 && g.search && !g.spent && g.n_stop_seen == 0 && g14_probe_calls == 0, what);
            g14_peer_stopped = 0;
            (void) budget_count_sync(g14_own, 0);   /* the next stop test closes the window */
            g = gate_now();
            nf = g.fast - g.adm;
            a = attempts(&e, nf);
            a += attempts(&e, 1);
            g = gate_now();
            ok(a == nf + 1 && g.n_refresh == 1 && !g.spent && g14_probe_calls == 1,
               "14q: one refresh, no peer has stopped: every attempt admitted");
            g14_peer_stopped = 1;
            own = g14_own;
            v = budgetcountsyncview_(&own);
            g = gate_now();
            snprintf(what, sizeof what, "14q: before a local search, after a refresh, a peer's stop: "
                     "budgetcountsyncview_ answers %ld >= E, no window, a follower", v);
            ok(v >= 1000 && !g.search && g.follower && g.n_stop_seen == 1 && g14_probe_calls == 2,
               what);

            /* A blind worker re-checks through the refresh, so it asks too. */
            bound_solve(&e, 3, 1, 800, 0.0);
            e.execution.initTIME -= 1.0e6;
            budget_count_open(300, 0);
            g14_own = 300;
            budget_count_stop_probe(probe14, &e);
            g14_peer_stopped = 0;
            a = attempts(&e, 3);
            g = gate_now();
            ok(a == 0 && g.blind && !g.spent && g.n_stop_seen == 0,
               "14q: blind (300 + 2 x 300 >= 800), no peer stopped: refused, not spent");
            g14_peer_stopped = 1;
            a = attempts(&e, 1);
            g = gate_now();
            ok(a == 0 && g.spent && g.follower && !g.blind && g.n_stop_seen == 1,
               "14q: blind, a peer's stop at the re-check: a follower, no longer blind");

            /* A crosser is left a crosser: once spent the probe is not asked,
               and its stop test trips unless it sees the peer's stop first. */
            bound_solve(&e, 3, 1, 200, 0.0);
            e.execution.initTIME -= 1.0e6;
            budget_count_open(100, 0);
            g14_own = 100;
            budget_count_debug_inject(2, 10);
            budget_count_debug_inject(3, 10);
            budget_count_stop_probe(probe14, &e);
            g14_peer_stopped = 0;
            (void) attempts(&e, 200);
            g14_peer_stopped = 1;
            calls0 = g14_probe_calls;
            a = attempts(&e, 50);
            g = gate_now();
            ok(g.crosser && !g.follower && a == 0 && g.n_stop_seen == 0 &&
               g14_probe_calls == calls0 && budget_count_trips(g14_own + 20, 200) == 1,
               "14q: a crosser stays a crosser: spent, the probe not asked, it trips");

            /* A run bounded by time never refreshes, so never asks. */
            bound_solve(&e, 3, 1, 1000000000000L, 30.0);
            e.execution.initTIME -= 1.0;
            budget_count_open(100, 0);
            budget_count_stop_probe(probe14, &e);
            g14_peer_stopped = 1;
            g14_probe_calls = 0;
            a = attempts(&e, 100000);
            g = gate_now();
            snprintf(what, sizeof what, "14q: E 1e12 with a <maxtime>: %ld of 100000 admitted, "
                     "refreshes %ld, timed %ld, the probe asked %ld times (all 0)", a, g.n_refresh,
                     g.n_timed, g14_probe_calls);
            ok(a == 100000 && g.n_refresh == 0 && g.n_timed == 0 && g14_probe_calls == 0 &&
               !g.spent, what);
            /* Nor before a local search: a peer that stopped on time or on its
               target leaves this worker its search, as before the probe. */
            own = g14_own;
            v = budgetcountsyncview_(&own);
            g = gate_now();
            snprintf(what, sizeof what, "14q: E 1e12, a peer has stopped: budgetcountsyncview_ "
                     "answers %ld < E, the window opens, not spent, not held, the probe asked %ld "
                     "times (0)", v, g14_probe_calls);
            ok(v < 1000000000000L && g.search && !g.spent && !g.follower && g.n_stop_seen == 0 &&
               budget_count_holding() == 0 && g14_probe_calls == 0, what);
        }

        /* (o) A new solve starts clean. */
        bound_solve(&e, 3, 1, 1000, 0.0);
        g1 = gate_now();
        ok(memcmp(&g0, &g1, sizeof g0) == 0,
           "14o: configured again, every field of the bound is back to its initial value");

        as_version(-1, 1, 0);
    }

    printf("\n%s (%d failure%s)\n", failures ? "FAILED" : "PASSED",
           failures, failures == 1 ? "" : "s");
    return failures != 0;
}
