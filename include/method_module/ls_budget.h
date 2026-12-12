#ifndef LS_BUDGET_H
#define LS_BUDGET_H
/* Smart stopping guard for local solvers and the global phase - see ls_budget.c. */
void   ls_budget_mark_start(void *exp);
void   ls_budget_reset(long ls_maxeval);
double ls_budget_time_left(void *exp, double t_safety);
/* The shortest time worth starting a local search for, in seconds. Below it
   the search is not run at all: NLopt reads its clock BETWEEN evaluations, so a
   cap of a few milliseconds does not shorten anything -- it still pays one full
   evaluation (85 s on VEP P1) before the limit is looked at. */
#define LS_MIN_LOCAL_TIME 0.5
/* The maxtime to arm nlopt with, given the time the run budget has left.
   Returns -1.0 -- "do not run this local search at all" -- when what is left is
   at most LS_MIN_LOCAL_TIME, and `remaining` unchanged otherwise. It exists
   because nlopt_set_maxtime reads a NON-POSITIVE limit as NO LIMIT, so the 0.0
   ls_budget_time_left clamps to cannot be passed through. See ls_budget.c. */
double ls_budget_nlopt_maxtime(double remaining);
int    ls_budget_stop(void *exp, double t_safety);
/* Test hook: clock reads taken by ls_budget_stop since the last reset. */
long   ls_budget_debug_checkpoints(void);
/* 0 when the guard stopped the local search on its very first question, i.e.
 * the search never got past the point it was handed. See ls_budget.c. */
int    ls_budget_search_ran(void);
/* Records that the local search armed by the last ls_budget_reset never ran,
   for a caller that decided not to run it WITHOUT asking the guard -- the nlopt
   time-cap skip in callnlopt_. NOT ls_budget_mark_skipped, which is about one
   EVALUATION the global guard refused; this one is about a whole search. */
void   ls_budget_mark_search_skipped(void);
/* Fortran entry points (dhc.f90, misqp_interface.f90, localsolver.f90): no
   bind(C) anywhere in this code base, so trailing underscore and everything by
   reference. maxeval is int* on purpose - the Fortran side passes a plain
   INTEGER (evals_per_iter), never an INTEGER(C_LONG). */
int    lsbudgetstop_(void *exp, double *t_safety);
void   lsbudgetreset_(int *maxeval);
int    budget_global_exhausted(void *exp, double t_safety);
/* Arms the global guard for one run: clears its latch, its call counter
   and its checkpoint schedule, and re-reads LSBUDGET_GLOBAL. Call it once
   per run -- a BBOB suite runs many in one process and the counter is
   compared against execution.maxfunevals. */
void   budget_global_reset(void);
/* A local search is starting: the global guard's next checkpoint must not time
   the interval that spans it. ls_budget_reset calls it. See ls_budget.c. */
void   budget_global_forget_interval(void);
/* What a skipped evaluation reports: DBL_MAX, i.e. the value every
   "was this evaluation usable" test in the library treats as a failure. */
double budget_penalty_value(void);
/* Test hook: the global guard's estimate of one evaluation's cost (seconds, -1
   before its first sample), and how many intervals it has timed (samples, when
   not NULL). Read-only. */
double budget_global_debug_estimate(long *samples);

/* Why the global guard latched. 0 means it has not. BUDGET_LATCH_EVALS is
   never reported for saCeSS and COSHADE (budget_count_total, below): their
   evaluation bound is the gate opened by budget_count_open, which refuses
   without latching anything. */
#define BUDGET_LATCH_EVALS 1
#define BUDGET_LATCH_TIME  2
int    budget_global_latched_why(void);

/* SACESS AND COSHADE: <maxevaluation> IS THE RUN'S TOTAL (see ls_budget.c,
   "THE RUN'S TOTAL NUMBER OF EVALUATIONS"). Only versions 3 (saCeSS) and 8
   (COSHADE): each rank keeps its own count plus the last count every other rank
   sent it, a lower bound of the true total, stops on that, and sends its own
   count more often as the budget left shrinks. Between the initial population
   and the final refinement a worker also evaluates only while that total is
   below <maxevaluation> (ls_budget.c, "THE BOUND INSIDE AN ITERATION"). Every
   other method, and every sequential run, is not touched by anything below.
   The tag is one no other part of the code uses; execute_Solver's drain
   recognises it. A count is one MPI_LONG; a negative one, -(count + 1), is
   the count of a worker whose view has reached the budget. */
#define BUDGET_COUNT_TAG 919
/* Per solve, on every rank, before any evaluation
   (chargecooperativeparametersfortran_): version is getnumversion's, evaluating
   evaluating_processes', exp the solve's experiment_total (its <maxtime> and
   initTIME are read when the bound needs them, never copied). */
void   budget_count_configure(int version, int nproc, int idp, int evaluating,
                              long maxfunevals, void *exp);
/* 1 for saCeSS and COSHADE this solve: the stop compares the run's total with
   <maxevaluation> and the run-time guard has no evaluation latch. */
int    budget_count_total(void);
/* 1 when the exchange runs: budget_count_total, maxfunevals > 0, NPROC > 1. */
int    budget_count_armed(void);
/* 1 when this rank decides the evaluation stop (every rank but rank 0). */
int    budget_count_listens(void);
/* Receive what has arrived, send this rank's count when the stride says so (or
   now, once, when final_count is set, or when this rank has just reached the
   budget) and return the view; while the bound is open, re-anchor it on `own`.
   Main thread only. Not armed: no communication, and the view is own. */
long   budget_count_sync(long own, int final_count);
/* The view, with no communication. */
long   budget_count_view(long own);
/* End of a parallel solve, after execute_Solver's drain: waits the requests and
   closes the bound. */
void   budget_count_end_solve(void);
/* THE BOUND INSIDE AN ITERATION (see ls_budget.c). open: every rank, right
   after the initial population (own = this rank's count; collective = 1 for
   COSHADE, whose ranks all call it at once and are seeded by an Allgather);
   close: right before the final refinement. follower: 1 when this rank must not
   trip the evaluation stop although its view says the budget is spent (it has
   decoded a flagged count, or it is a crosser that heard a lower-ranked one).
   holding: 1 while this worker refuses every evaluation (spent, or blind). */
void   budget_count_open(long own, int collective);
void   budget_count_close(long own);
int    budget_count_follower(void);
int    budget_count_holding(void);
/* 1 when this rank trips the evaluation stop at this view: it decides the stop
   (budget_count_listens), view >= maxfunevals, and it is not a follower. The
   one rule asynchronousstoppingcriteriaess_ and block 1bt's harness apply; a
   peer's stop signal is the caller's to test. */
int    budget_count_trips(long view, long maxfunevals);
/* THE STOP SIGNAL, AS THE GATE READS IT (ls_budget.c, "A WORKER THE RUN HAS
   LEFT BEHIND"): probe(arg) answers 1 once a peer has stopped the solve (its
   tag-200 message has arrived). Registered by initcooperativestoppingcriteriaess_
   when it posts those receives and cleared (NULL) by
   finalizecooperativestoppingcriteriaess_ before it frees them, and by
   budget_count_configure. A callback, so that this file does not link against
   the cooperative MPI code: the sequential build and the unit tests have none.
   While the bound is open the gate asks it at each refresh and, once it has
   refreshed, before a local search (never in a run bounded by time, which
   does not refresh); a worker it answers 1 to refuses from then on. */
void   budget_count_stop_probe(int (*probe)(void *), void *arg);
/* Test hooks. */
void   budget_count_debug(long *sent, long *received, long *skipped, long *last_stride);
long   budget_count_debug_known(int j);
int    budget_count_debug_live_requests(void);
/* Test hooks of the bound: the state of the gate, a count delivered as if
   received from `rank` (negative = flagged), and the time-triggered refresh
   made due now. In every build, like the
   hooks above; read-only but for inject and expire, which only the tests call.
   role: this rank's role now; trip_role: the role it tripped the evaluation
   stop with (latched by the final count's exchange), BUDGET_ROLE_NOT_TRIPPED
   while it has not. The end-of-solve debug line prints both by name. probe:
   a stop probe is registered; n_stop_seen: the times it made this worker
   spent (0 or 1 per solve). */
#define BUDGET_ROLE_NOT_TRIPPED (-1)
#define BUDGET_ROLE_NONE     0
#define BUDGET_ROLE_CROSSER  1
#define BUDGET_ROLE_FOLLOWER 2
#define BUDGET_ROLE_DEMOTED  3     /* a crosser that decoded a lower rank's flag */
typedef struct {
    int    bound, gate_on, spent, search, blind, timed;
    int    crosser, follower, flag_seen, min_flag_src, unheard, owed;
    int    role, trip_role, probe;
    long   n_stop_seen;
    long   adm, fast, allow, s_last, base_own, base_adm, v_ref;
    double deadline, t_open, t_ref;
    long   own_open, own_close, unsent_close, seed_view, skipped_at_close;
    long   n_refresh, n_timed, n_blindchk, n_refused, n_win, n_exchange, n_flag_sent;
} budget_gate_state;
void   budget_count_debug_gate(budget_gate_state *g);
void   budget_count_debug_inject(int rank, long value);
void   budget_count_debug_expire(void);
/* Fortran entry points. sacess.f90 and coshade.f90: the bound opens after the
   initial population (budgetcountopen_; COSHADE collectively, which also gives
   every rank the count of rank 0's probe and tail rows) and closes before the
   final refinement (budgetcountclose_); adapt_slave asks for no adaptation
   while this worker is held (budgetcountholding_). coshade.f90's LPSR reads the
   view and W (budgetcountview_, budgetcountevaluating_). localsolver.f90
   (ssm_local_filters): a local search is capped to this rank's share of what
   is left whenever that share is below its cap (from the first search when
   E / W is below it), or skipped, only while the exchange is armed
   (budgetcountarmed_), from the view after a sync (budgetcountsyncview_, which
   also opens the search's window in the bound, or answers at least the budget
   on a worker that is spent or blind); budgetcountnotesearch_ notes a capped
   (skipped 0) or skipped (1) search for HPCOPT_BUDGET_DEBUG and for COSHADE's
   roulette, which reads this solve's number of skipped searches before and
   after ssm_local_filters (budgetcountlsskipped_) and does not re-weight an arm
   that was skipped. */
void   budgetcountopen_(long *own, int *collective);
void   budgetcountclose_(long *own);
int    budgetcountholding_(void);
int    budgetcountarmed_(void);
long   budgetcountsyncview_(long *own);
long   budgetcountview_(long *own);
int    budgetcountevaluating_(void);
void   budgetcountnotesearch_(int *skipped, int *cap, int *cap_new, long *view,
                              long long *maxeval);
long   budgetcountlsskipped_(void);

/* A SKIPPED POINT IS NOT AN EVALUATION. The guard returns the same DBL_MAX a
   model that cannot be evaluated returns -- deliberately, so that nothing
   downstream can mistake it for a cost -- so the two are told apart here and
   not by comparing costs. The evaluation entry points mark every call; the
   count is per process and per run (budget_global_reset clears it), and
   ls_budget_last_skipped is per THREAD, because the entry points run on OpenMP
   workers for AMIGO. */
void   ls_budget_mark_skipped(void);
void   ls_budget_mark_evaluated(void);
int    ls_budget_last_skipped(void);
long   ls_budget_skipped_count(void);

/* Fortran shims for the three above (see ls_budget.c). */
int    lsbudgetlastskipped_(void);
int    lsbudgetlatchedwhy_(void);
long   lsbudgetskipped_(void);
/* Fortran: the next evaluation of this thread ends a local search; the time
   latch lets it through when it can end by <maxtime> (see ls_budget.c). */
void   lsbudgetendofsearch_(void);

/* THE TIME GUARD OF DERIVATIVE EVALUATIONS (see ls_budget.c). An evaluation
   that computes derivatives is not started when the time left before
   <maxtime> is shorter than the last one of the same kind took in this run.
   The kinds, each timed on its own: */
#define LS_DERIV_GRADIENT 0
#define LS_DERIV_JACOBIAN 1
#define LS_DERIV_HESSIAN  2
#define LS_DERIV_KINDS    3
/* 1: do not start it. 0: start it -- its length is timed from now, until
   ls_budget_deriv_done(kind) after the objective returns. */
int    ls_budget_deriv_refuse(void *exp, int kind);
void   ls_budget_deriv_done(int kind);
/* Test hook: the length of the last evaluation of `kind` this run, in seconds;
   -1 when none has been timed. */
double ls_budget_deriv_debug_last(int kind);

/* THE RUN'S DEADLINE, FOR AN EVALUATION IN PROGRESS (see ls_budget.c). Armed
   with the run's experiment for the length of one run (execute_Solver);
   ls_budget_deadline_passed answers 1 from <maxtime> on, 0 before it, when
   disarmed or without a <maxtime>. It is the question an objective that can stop
   mid-evaluation asks (the AMIGO library, through amigo_set_time_guard);
   ls_budget_deadline_take_stop returns whether this thread was answered 1 since
   it was last called, and clears that. */
void   ls_budget_deadline_arm(void *exp);
void   ls_budget_deadline_disarm(void);
int    ls_budget_deadline_passed(void);
int    ls_budget_deadline_take_stop(void);
#endif
