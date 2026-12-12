/* Layer 1bt: saCeSS AND COSHADE -- <maxevaluation> IS THE RUN'S TOTAL
 * (ls_budget.c, budget_count_*), AND THE BOUND INSIDE AN ITERATION.
 *
 * For saCeSS (version 3) and COSHADE (version 8) every worker keeps a view of
 * the run's total -- its own count plus the last count every other rank sent it
 * -- and stops on evaluations when that view reaches <maxevaluation>. The stop
 * used to be `own count * evaluating ranks`, which ignored what the other
 * workers had done: on BBOB f15 (E 3000, np 2-4, master f5f2961) saCeSS ended
 * at 0.45-1.00 of the budget, always below it, and COSHADE at 0.69-1.46 (7
 * and 6 runs of block 1me's input up to <iterprint>). And the stop is asked only
 * between iterations, so a worker past the budget finished its iteration: from
 * budget_count_open on, after the initial population, a gate in
 * budget_global_exhausted refuses every evaluation of a worker whose view has
 * reached E. Every other method keeps the old stop and must not see any of
 * this. This test links the shipped ls_budget.c with -DMPI2 and drives it the
 * way the methods, asynchronousstoppingcriteriaess_ and execute_Solver do, on
 * real ranks under mpirun:
 *
 *   * uneven workers: each makes a different number of evaluations per
 *     iteration, and now and then a long "local search" of many more;
 *   * every rank makes an initial population and opens the bound
 *     (budget_count_open; COSHADE's open is an Allgather of the counts, which
 *     gives every rank the exact total);
 *   * a worker whose view reaches the budget, and that has heard no lower
 *     worker's crossing (budget_count_trips, the trip rule
 *     asynchronousstoppingcriteriaess_ applies, called here as it is there),
 *     sends the others a stop message (the methods' tag 200) and then its final
 *     count; a worker that finds a stop message before it asks its view stops
 *     without tripping;
 *   * rank 0 does not evaluate in the loop and does not decide: it waits;
 *   * the end of a solve is execute_Solver's: a barrier, the sentinel drain
 *     (a copy of suite_drain_stale_messages, which lives in solversinterface.c
 *     and cannot be linked here), then budget_count_end_solve;
 *   * several solves in the same processes, as a BBOB suite runs them.
 *
 * TWO MODES. In the first (assertions 0-8) an iteration's evaluations are not
 * asked one by one: only the exchange is exercised, at the stop test, against
 * the send rule. A worker the bound holds (spent or blind) adds none, as the
 * gate would refuse them all. In the second, the in-path mode (9-15), every
 * evaluation of an iteration of K is asked of budget_global_exhausted, as the
 * evaluation entry points ask it, with an optional busy cost per admitted one.
 *
 * What it holds, per solve of versions 3 and 8 in the first mode:
 *   0. THE SEND RULE, at every call, from the outside: with the view v the call
 *      returns, the stride is s = max(1, floor((E - v) / (4 W))).
 *      A call sends this rank's count to every peer that is not busy (and
 *      counts the busy ones as skipped) when the rank is not spent and has made
 *      at least s evaluations since the count it last sent, or it is the final
 *      count of a rank that tripped and something is unsent -- and then the
 *      count it last sent is this one; and, THE CROSSING RULE, to every peer
 *      when this call made the rank a crosser (its own view reached E with no
 *      flag heard), or to the peers still owed that send -- which does not move
 *      the count last sent. Otherwise it sends nothing. Every count a crosser
 *      sends is flagged, and no other. The test keeps its own record of what
 *      was sent, so the bound in 2 is measured against the rule and not against
 *      what ls_budget.c says it did;
 *   1. the run spent at least <maxevaluation> -- the view is a lower bound, so
 *      no rank stops early;
 *   2. and at most max(E, I) + sum over ranks of (longest iteration + U), I the
 *      total at open, U the most evaluations the rank ever held unsent, by the
 *      rule of 0, at a check: take the rank whose last check that did not stop
 *      it came last; its view was below E there, what it had not seen of
 *      another rank was at most that rank's U, and after that check every rank
 *      made at most one more iteration (a follower makes none). The intended
 *      form, E + sum over workers (2 * longest iteration + the stride of the
 *      last send), is printed beside it;
 *   2b. with at least two workers, the workers sent each other counts and
 *      received them;
 *   3. what a rank knows of another rank's count never exceeds that count;
 *   4. a budget no run reaches (1e12, a time-bound run) makes the workers send
 *      and receive no count message at all (the open's Allgather is not one);
 *   5. after the drain and budget_count_end_solve no request is live and no
 *      message of any tag is left to receive;
 *   6. the next solve starts from a view of zero;
 *   7. COSHADE's open: every rank's view right after it is the exact total of
 *      the initial population; when that total is at least E, rank 1 is the
 *      crosser and every other worker a follower, with no message; rank 0
 *      receives no count and is sent none, and a worker knows rank 0's count
 *      whole (saCeSS: rank 0 counts nothing and is known as 0).
 * In the in-path mode (K in {10, 1000}, E in {100, 1000, 1e5}, a busy cost of
 * 0 or 2 us per admitted evaluation), tallied over the solves:
 *   9. E <= the run's total; at cost 2 us, total <= max(E, I) + E/4 + 10 W. At
 *      cost 0 the ranks are descheduled more than they run (the login node's
 *      4-CPU quota): the total and the slack sum_w (last s_w + last stride_w)
 *      + 2 W are printed, not asserted;
 *  10. no evaluation is refused before the bound opens;
 *  11. a local search's window (budgetcountsyncview_) admits every evaluation
 *      of the search and the one that ends it, and the gate counts none;
 *  12. E 1e12 with a <maxtime>: no refresh, no timed refresh, no send;
 *  13. 1 <= T <= W workers trip; T = 1 when COSHADE's open alone reaches E. The
 *      histogram of T over 200 solves at np 4 is printed, not asserted;
 *  14. every solve starts clean: no refresh, no role, no refusal;
 *  15. with LSBUDGET_GLOBAL=0 nothing is refused and every worker whose view
 *      reaches E at its stop test trips (the stop before the bound).
 * And at np >= 3, versions 3 and 8, E 1e5, the stop probe registered as
 * initcooperativestoppingcriteriaess_ registers it:
 *  16. one worker stops the run right after the open (a stop signal, no
 *      count); every other worker, once that signal has reached it, runs an
 *      iteration through the guard with a view far below E that no count will
 *      correct: it admits no more than up to its next refresh and refuses the
 *      rest, a follower with no flag that does not trip, and no request is
 *      left live;
 *  17. (version 8, E 1000) a crosser that tripped decodes a lower crosser's
 *      flag in the drain of its final count's exchange: it ends the solve
 *      demoted, and its trip role, latched before that drain, is crosser.
 * And for every other version (CeSS 1, aCeSS_dist 2, eSSm 4, hyper 5, saCDE 6)
 * and for versions 3 and 8 with no finite budget:
 *   8. the exchange is off: budget_count_total and budget_count_armed say so
 *      (budget_count_total stays 1 for 3 and 8), the view is the rank's own
 *      count, budget_count_open does nothing, no message is sent or received,
 *      no request is live, and the drain finds no count message.
 */
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <time.h>
#include <structure_paralleltestbed.h>
#include <ls_budget.h>

#define TEST_STOP_TAG      200   /* the methods' cooperative stop */
#define TEST_SENTINEL_TAG  909   /* execute_Solver's drain */
#define WATCHDOG_S         60.0  /* one solve; block 1bt's timeout is 120 s per np */

static int idp, nproc, failures = 0;
static experiment_total g_exp;   /* the solve's experiment, as configure is handed it */

static void fail(const char *what, long a, long b)
{
    printf("FAIL: rank %d: %s (%ld vs %ld)\n", idp, what, a, b);
    fflush(stdout);
    failures++;
}

/* 1 when cond holds on every rank. */
static int all_agree(int cond)
{
    int mine = cond ? 0 : 1, any = 0;
    MPI_Allreduce(&mine, &any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    return !any;
}

/* Rank 0 reports an assertion every rank agreed on. */
static void collective_ok(int cond, const char *what)
{
    int any = !all_agree(cond);
    if (idp == 0) {
        printf("%s: %s\n", any ? "FAIL" : "ok  ", what);
        fflush(stdout);
    }
    if (any && idp == 0) failures++;
}

static long sum_long(long x)
{
    long s = 0;
    MPI_Allreduce(&x, &s, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    return s;
}

static budget_gate_state gate_now(void)
{
    budget_gate_state g;
    budget_count_debug_gate(&g);
    return g;
}

/* A solve starts as main_file.c and chargecooperativeparametersfortran_ start
   one: the guard reset (LSBUDGET_GLOBAL read afresh), the start mark, and the
   count told the method, the ranks and the experiment. */
static void start_solve(int version, int W, long E, double maxtime)
{
    budget_global_reset();
    g_exp.test.maxtime          = maxtime;
    g_exp.execution.maxfunevals = E;
    g_exp.execution.NPROC       = nproc;
    ls_budget_mark_start(&g_exp);
    budget_count_configure(version, nproc, idp, W, E, &g_exp);
}

/* The drain of execute_Solver: a sentinel to every peer, then receive
   everything until a sentinel from every peer has arrived. MPI keeps the
   order of the messages between two ranks, so everything a peer sent during
   the solve is received before its sentinel. Returns how many count messages
   it took. */
static long sentinel_drain(void)
{
    MPI_Request *req = (MPI_Request *) malloc((size_t) nproc * sizeof(MPI_Request));
    int dummy = 0, got = 0, j;
    long counts = 0, v;
    MPI_Status st;

    for (j = 0; j < nproc; j++) {
        req[j] = MPI_REQUEST_NULL;
        if (j != idp)
            MPI_Isend(&dummy, 1, MPI_INT, j, TEST_SENTINEL_TAG, MPI_COMM_WORLD, &req[j]);
    }
    while (got < nproc - 1) {
        MPI_Probe(MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_COMM_WORLD, &st);
        if (st.MPI_TAG == TEST_SENTINEL_TAG) {
            int s;
            MPI_Recv(&s, 1, MPI_INT, st.MPI_SOURCE, TEST_SENTINEL_TAG, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            got++;
        } else if (st.MPI_TAG == BUDGET_COUNT_TAG) {
            MPI_Recv(&v, 1, MPI_LONG, st.MPI_SOURCE, BUDGET_COUNT_TAG, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            counts++;
        } else {
            int s;
            MPI_Recv(&s, 1, MPI_INT, st.MPI_SOURCE, st.MPI_TAG, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        }
    }
    MPI_Waitall(nproc, req, MPI_STATUSES_IGNORE);
    free(req);
    return counts;
}

/* The end of a solve: execute_Solver's barrier and drain, the count's end, the
   stop requests. Returns the count messages the drain took. */
static long end_of_solve(MPI_Request *stop_req)
{
    long drained;
    MPI_Barrier(MPI_COMM_WORLD);
    drained = sentinel_drain();
    budget_count_end_solve();
    MPI_Waitall(nproc, stop_req, MPI_STATUSES_IGNORE);
    return drained;
}

/* One iteration of rank r: a few evaluations, and every (5 + r)-th iteration a
   long local search. The sleep makes evaluation time proportional to the
   count, so the ranks drift apart as real ones do. */
static long iteration(int r, long it)
{
    long n = 1 + (r * 5) % 9;
    if (it % (5 + r) == 4) n += 40 + 15 * r;
    usleep((useconds_t) (n * 15));
    return n;
}

/* The initial population of rank r in the first mode: a few evaluations, made
   before the bound opens. */
static long init_count(int version, int r, long init0)
{
    if (r == 0) return (version == 8) ? init0 : 0;
    return 3 + r;
}

struct solve_result { long total, bound, design_bound, sent, skipped, recv; int tripped; };

/* 0. THE SEND RULE, FROM THE OUTSIDE. The test's own record of what this rank
   has sent by the rule -- the count at its last send, the stride of that send,
   whether the final count went -- and how many calls did something else. The
   stride constant 4 is the send rule's (max(1, floor(R / (4 W)))); W is what
   the solve told budget_count_configure; peers the ranks a send goes to (the
   other workers). */
struct send_model {
    long E, last_sent, stride_last, calls, sends, broken;
    int  W, peers, final_sent;
};

static void model_start(struct send_model *m, long E, int W, int peers)
{
    memset(m, 0, sizeof *m);
    m->E = E;
    m->W = W;
    m->peers = peers;
}

static void model_broken(struct send_model *m, const char *what, long a, long b)
{
    if (m->broken == 0) fail(what, a, b);
    m->broken++;
}

/* One call of the exchange, as the methods make it -- budget_count_sync (the
   stop), or saCeSS's budget_count_open (its_open: the open's own sync) --
   checked against the rule. Returns the view. */
static long checked_call(struct send_model *m, long own, int final_count, int its_open)
{
    long s0, k0, s1, k1, stride_mod, v, left, stride, expect, got;
    int  due_b, due_c, crossed;
    budget_gate_state g0, g1;

    budget_count_debug(&s0, NULL, &k0, NULL);
    g0 = gate_now();
    if (its_open) {
        budget_count_open(own, 0);
        v = budget_count_view(own);
    } else {
        v = budget_count_sync(own, final_count);
    }
    budget_count_debug(&s1, NULL, &k1, &stride_mod);
    g1 = gate_now();

    left   = m->E - v;
    stride = left / (4L * (long) m->W);
    if (stride < 1) stride = 1;
    crossed = !g0.crosser && g1.crosser;
    due_b = !g1.spent && own - m->last_sent >= stride;
    due_c = final_count && !m->final_sent && own > m->last_sent;
    expect = (due_b || due_c || crossed) ? (long) m->peers : (long) g0.owed;
    got    = (s1 - s0) + (k1 - k0);
    m->calls++;
    if (got != expect)
        model_broken(m, "the send rule: counts sent + peers skipped as busy at this call, "
                     "against what the rule asks", got, expect);
    if (crossed && g1.owed != k1 - k0)
        model_broken(m, "the crossing rule: the peers still owed the crossing send after it "
                     "are the busy ones", g1.owed, k1 - k0);
    if (g1.crosser ? (g1.n_flag_sent - g0.n_flag_sent != s1 - s0)
                   : (g1.n_flag_sent != g0.n_flag_sent))
        model_broken(m, "the crossing rule: every count a crosser sends is flagged, and no other",
                     g1.n_flag_sent - g0.n_flag_sent, g1.crosser ? s1 - s0 : 0);
    if (due_b || due_c) {
        if (stride_mod != stride)
            model_broken(m, "the send rule: the stride ls_budget.c recorded for this send, "
                         "against max(1, floor((E - view) / (4 W)))", stride_mod, stride);
        m->last_sent   = own;
        m->stride_last = stride;
        m->sends++;
    }
    if (final_count) m->final_sent = 1;
    return v;
}

/* version: 3 or 8 (both: rank 0 does not evaluate in the loop, W = NPROC - 1).
   init0: COSHADE's rank 0 count at open (its probe and tail rows).
   time_stop_after: > 0 makes the last rank stop the run after that many
   iterations, as <maxtime> would. */
static struct solve_result solve(int version, long E, long init0, long time_stop_after)
{
    struct solve_result res;
    int W = nproc - 1;
    int decides, flag, j, stopped = 0, tripped = 0, trip, s;
    long own = 0, it = 0, seg, maxseg = 0, sent, recv, skipped, stride, drained, view;
    long unsent_max = 0, broken_all = 0, calls_all = 0, sends_all = 0, I, seed_v;
    long *all_own, sum, term, bound, design_bound, worker_sent, worker_recv;
    MPI_Request *stop_req = (MPI_Request *) malloc((size_t) nproc * sizeof(MPI_Request));
    MPI_Status st;
    int stop_msg = 1;
    char what[300];
    struct send_model m;
    budget_gate_state g;

    for (j = 0; j < nproc; j++) stop_req[j] = MPI_REQUEST_NULL;
    model_start(&m, E, W, nproc - 2);

    start_solve(version, W, E, 0.0);
    if (!budget_count_total() || !budget_count_armed())
        fail("versions 3 and 8 with a finite budget on several ranks arm the exchange",
             budget_count_armed(), 1);
    if (budget_count_view(0) != 0) fail("a fresh solve starts from a view of zero", budget_count_view(0), 0);
    budget_count_debug(&sent, &recv, &skipped, &stride);
    if (sent != 0 || recv != 0 || skipped != 0)
        fail("a fresh solve starts with no message counted", sent + recv + skipped, 0);

    decides = budget_count_listens();
    if (decides != (idp != 0))
        fail("budget_count_listens: every rank but rank 0", decides, idp != 0);
    MPI_Barrier(MPI_COMM_WORLD);

    /* The initial population, then the open on every rank. */
    own = init_count(version, idp, init0);
    I = sum_long(own);
    if (version == 8) {
        budget_count_open(own, 1);
        m.last_sent = own;                 /* the Allgather is every rank's count */
    } else if (decides) {
        (void) checked_call(&m, own, 0, 1);
    } else {
        budget_count_open(own, 0);         /* rank 0: no gate, no send */
    }
    seed_v = budget_count_view(own);
    g = gate_now();
    if (version == 8) {
        /* 7. The seed. */
        snprintf(what, sizeof(what), "np %d, version 8, E %ld: after the open every rank's view is "
                 "the total of the initial population (%ld)", nproc, E, I);
        collective_ok(seed_v == I, what);
        if (I >= E) {
            snprintf(what, sizeof(what), "np %d, version 8, E %ld: that total alone reaches E: rank 1 "
                     "is the crosser, every other worker a follower, rank 0 neither", nproc, E);
            collective_ok(idp == 0 ? (!g.crosser && !g.follower)
                        : idp == 1 ? (g.crosser && !g.follower && g.spent && g.owed == 0)
                        : (g.follower && !g.crosser && g.spent && budget_count_follower()), what);
        }
    }

    if (!decides) {
        /* Rank 0 waits. */
        MPI_Recv(&s, 1, MPI_INT, MPI_ANY_SOURCE, TEST_STOP_TAG, MPI_COMM_WORLD, &st);
        stopped = 1;
    } else {
        while (!stopped) {
            /* What this rank holds unsent: own minus its count at its last send
               BY THE RULE (0.), which the calls below hold ls_budget.c to -- not
               what ls_budget.c says it sent. A peer skipped as busy is not seen
               here and only makes the true figure larger. */
            if (own - m.last_sent > unsent_max) unsent_max = own - m.last_sent;
            /* A peer's stop first: a rank that knows the run is over does not
               trip on its own (the methods' poll; in
               asynchronousstoppingcriteriaess_, peer_stop_arrived). */
            MPI_Iprobe(MPI_ANY_SOURCE, TEST_STOP_TAG, MPI_COMM_WORLD, &flag, &st);
            if (flag) {
                MPI_Recv(&s, 1, MPI_INT, st.MPI_SOURCE, TEST_STOP_TAG, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                stopped = 1;
                break;
            }
            /* asynchronousstoppingcriteriaess_: sync, then the test, with the
               tie-break of the bound: the shipped rule, budget_count_trips. */
            view = checked_call(&m, own, 0, 0);
            trip = budget_count_trips(view, E);
            if (trip || (time_stop_after > 0 && idp == nproc - 1 && it >= time_stop_after)) {
                tripped = trip;
                stopped = 1;
                for (j = 0; j < nproc; j++)
                    if (j != idp)
                        MPI_Isend(&stop_msg, 1, MPI_INT, j, TEST_STOP_TAG, MPI_COMM_WORLD, &stop_req[j]);
                /* the final count, after the stop signal, on an evaluation
                   trip only */
                if (tripped) (void) checked_call(&m, own, 1, 0);
                break;
            }
            /* A worker the bound holds would have every evaluation refused. */
            seg = budget_count_holding() ? 0 : iteration(idp, it);
            it++;
            own += seg;
            if (seg > maxseg) maxseg = seg;
        }
    }

    drained = end_of_solve(stop_req);
    free(stop_req);

    budget_count_debug(&sent, &recv, &skipped, &stride);

    /* 5. Nothing live, nothing left. */
    if (budget_count_debug_live_requests() != 0)
        fail("no count request is live after budget_count_end_solve",
             budget_count_debug_live_requests(), 0);
    MPI_Barrier(MPI_COMM_WORLD);
    /* Three probes, not one: an empty MPI_Iprobe can miss a message that has
       arrived (ls_budget.c, BUDGET_DRAIN_EMPTY). */
    flag = 0;
    for (s = 0; s < 3 && !flag; s++)
        MPI_Iprobe(MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_COMM_WORLD, &flag, &st);
    if (flag) fail("a message is left after the drain, tag", st.MPI_TAG, 0);
    MPI_Barrier(MPI_COMM_WORLD);

    /* 3. and 7. What every rank knows of the others. */
    all_own = (long *) malloc((size_t) nproc * sizeof(long));
    MPI_Allgather(&own, 1, MPI_LONG, all_own, 1, MPI_LONG, MPI_COMM_WORLD);
    for (j = 0; j < nproc; j++) {
        if (j == idp) continue;
        if (budget_count_debug_known(j) > all_own[j])
            fail("the count known of a rank exceeds that rank's count", budget_count_debug_known(j), all_own[j]);
        /* rank 0's count is its initial population, which the open gave every
           rank whole (COSHADE); saCeSS's is 0 */
        if (j == 0 && budget_count_debug_known(0) != all_own[0])
            fail("every rank knows rank 0's count whole", budget_count_debug_known(0), all_own[0]);
    }
    if (idp == 0) {
        if (recv != 0) fail("rank 0 receives no count", recv, 0);
        if (drained != 0) fail("rank 0 is sent no count", drained, 0);
    }

    /* 1. and 2. The run's total against the budget. */
    MPI_Allreduce(&own, &sum, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    term = maxseg + unsent_max;
    MPI_Allreduce(&term, &bound, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    bound += (I > E) ? I : E;
    /* The intended form: per worker two iterations and the stride of its last
       send by the rule. */
    term = decides ? 2 * maxseg + m.stride_last : 0;
    MPI_Allreduce(&term, &design_bound, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    design_bound += (I > E) ? I : E;
    /* 0. How many calls broke the send rule, of how many, with how many sends. */
    MPI_Allreduce(&m.broken, &broken_all, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&m.calls, &calls_all, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&m.sends, &sends_all, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    res.total = sum;
    res.bound = bound;
    res.design_bound = design_bound;
    MPI_Allreduce(&sent, &res.sent, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&skipped, &res.skipped, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&recv, &res.recv, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&tripped, &res.tripped, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    /* What the workers sent, and what they received from each other. */
    term = decides ? sent : 0;
    MPI_Allreduce(&term, &worker_sent, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    term = decides ? recv : 0;
    MPI_Allreduce(&term, &worker_recv, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);

    snprintf(what, sizeof(what), "np %d, version %d, E %ld%s: every call of the exchange "
             "followed the send and crossing rules (%ld calls, %ld sends by the rule, %ld broke them)",
             nproc, version, E, time_stop_after > 0 ? ", a time stop" : "",
             calls_all, sends_all, broken_all);
    collective_ok(broken_all == 0, what);
    if (time_stop_after <= 0) {
        snprintf(what, sizeof(what), "np %d, version %d, E %ld: the run spent %ld >= E",
                 nproc, version, E, sum);
        collective_ok(sum >= E, what);
        snprintf(what, sizeof(what), "np %d, version %d, E %ld: and %ld <= %ld "
                 "(overrun %ld, total at open %ld; %ld count messages, %ld skipped, %d rank(s) tripped)",
                 nproc, version, E, sum, bound, sum - E, I, res.sent, res.skipped, res.tripped);
        collective_ok(sum <= bound, what);
        /* 2b. With two workers or more the run's total is only known through
           the counts they send each other: none sent, or none received, and
           every worker would stop on its own count alone. */
        if (W >= 2 && I < E) {
            snprintf(what, sizeof(what), "np %d, version %d, E %ld: the workers sent each "
                     "other %ld count messages and received %ld (both must be > 0)",
                     nproc, version, E, worker_sent, worker_recv);
            collective_ok(worker_sent > 0 && worker_recv > 0, what);
        }
        if (idp == 0) {
            printf("info: np %d, version %d, E %ld: the intended bound max(E, I) + sum over workers "
                   "(2 * longest iteration + stride of the last send) is %ld, %s\n",
                   nproc, version, E, design_bound,
                   sum <= design_bound ? "held" : "NOT held");
            fflush(stdout);
        }
    } else {
        snprintf(what, sizeof(what), "np %d, version %d, E %ld, a time stop: "
                 "the workers sent %ld count messages and received %ld from each other "
                 "(both must be 0)", nproc, version, E, worker_sent, worker_recv);
        collective_ok(worker_sent == 0 && worker_recv == 0, what);
    }
    free(all_own);
    return res;
}

/* ---------------------------------------------------------------------------
 * THE IN-PATH MODE: every evaluation asked of the gate.
 * ------------------------------------------------------------------------- */
#define NA 16
static long a_checked[NA], a_failed[NA];
static char a_first[NA][320];

/* cond_all: already agreed by every rank. */
static void tally(int k, int cond_all, const char *what)
{
    a_checked[k]++;
    if (!cond_all) {
        if (a_failed[k] == 0) snprintf(a_first[k], sizeof a_first[k], "%s", what);
        a_failed[k]++;
    }
}

static void report(int k, const char *what)
{
    if (idp != 0) return;
    if (a_checked[k] == 0) {
        printf("FAIL: %d. %s: checked in no solve\n", k, what);
        failures++;
    } else if (a_failed[k]) {
        printf("FAIL: %d. %s: %ld of %ld checks; the first: %s\n", k, what, a_failed[k],
               a_checked[k], a_first[k]);
        failures++;
    } else {
        printf("ok  : %d. %s (%ld checks at np %d)\n", k, what, a_checked[k], nproc);
    }
    fflush(stdout);
}

static void busy_ns(long ns)
{
    struct timespec t0, t;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    do {
        clock_gettime(CLOCK_MONOTONIC, &t);
    } while ((t.tv_sec - t0.tv_sec) * 1000000000L + (t.tv_nsec - t0.tv_nsec) < ns);
}

struct path_cfg {
    int    version;
    long   E, K, cost_ns;
    double maxtime;
    long   time_stop_after;      /* > 0: the last rank stops the run by "time" */
    int    windows;              /* local searches through budgetcountsyncview_ */
    int    guard_off;            /* LSBUDGET_GLOBAL=0 */
    long   init0, init_w;        /* initial population: rank 0 (COSHADE), each worker */
    int    quiet;                /* no info line (the histogram's solves) */
};

/* One in-path solve; returns T (the workers that tripped on evaluations). */
static int path_solve(const struct path_cfg *c)
{
    int W = nproc - 1, j, flag, s, stop_msg = 1, stopped = 0, tripped = 0, trip, T, clean;
    long own = 0, i, it = 0, view, pre_refused = 0, path_refused = 0, reached_no_trip = 0;
    long win_open = 0, win_bad = 0, win_refused = 0, sent, stride_last, I, sum, init, slack;
    long refused, refreshes, timed, sends;
    double t0;
    MPI_Request *stop_req = (MPI_Request *) malloc((size_t) nproc * sizeof(MPI_Request));
    MPI_Status st;
    budget_gate_state g;
    char what[320], tag[160];
    const int time_bound = (c->time_stop_after > 0);

    for (j = 0; j < nproc; j++) stop_req[j] = MPI_REQUEST_NULL;
    if (c->guard_off) setenv("LSBUDGET_GLOBAL", "0", 1);
    else              unsetenv("LSBUDGET_GLOBAL");
    start_solve(c->version, W, c->E, c->maxtime);
    snprintf(tag, sizeof tag, "v%d E %ld K %ld cost %ld ns%s%s%s", c->version, c->E, c->K,
             c->cost_ns, c->windows ? ", searches" : "", time_bound ? ", time-bound" : "",
             c->guard_off ? ", LSBUDGET_GLOBAL=0" : "");

    /* 14. A clean start. */
    g = gate_now();
    clean = (g.n_refresh == 0 && g.n_timed == 0 && g.n_refused == 0 && g.adm == 0 &&
             !g.spent && !g.crosser && !g.follower && !g.gate_on && g.own_open == -1);
    MPI_Barrier(MPI_COMM_WORLD);

    /* The initial population, through the guard, then the open. */
    init = (idp == 0) ? ((c->version == 8) ? c->init0 : 0) : c->init_w + idp;
    for (i = 0; i < init; i++) {
        if (budget_global_exhausted(&g_exp, 0.0)) pre_refused++;
        else own++;
    }
    pre_refused += gate_now().n_refused;
    budget_count_open(own, c->version == 8);
    I = sum_long(own);
    if (c->version == 8) {
        long v0 = budget_count_view(own);
        snprintf(what, sizeof what, "%s: the view after the open is the total %ld", tag, I);
        tally(7, all_agree(v0 == I), what);
    }

    t0 = MPI_Wtime();
    if (idp == 0) {
        MPI_Recv(&s, 1, MPI_INT, MPI_ANY_SOURCE, TEST_STOP_TAG, MPI_COMM_WORLD, &st);
    } else {
        while (!stopped) {
            MPI_Iprobe(MPI_ANY_SOURCE, TEST_STOP_TAG, MPI_COMM_WORLD, &flag, &st);
            if (flag) {
                MPI_Recv(&s, 1, MPI_INT, st.MPI_SOURCE, TEST_STOP_TAG, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                break;
            }
            view = budget_count_sync(own, 0);
            trip = budget_count_trips(view, c->E);
            if (trip || (time_bound && idp == nproc - 1 && it >= c->time_stop_after)) {
                tripped = trip;
                stopped = 1;
                for (j = 0; j < nproc; j++)
                    if (j != idp)
                        MPI_Isend(&stop_msg, 1, MPI_INT, j, TEST_STOP_TAG, MPI_COMM_WORLD, &stop_req[j]);
                if (tripped) (void) budget_count_sync(own, 1);
                break;
            }
            if (view >= c->E) reached_no_trip++;
            /* An iteration of K evaluations, each asked of the guard. */
            for (i = 0; i < c->K; i++) {
                if (budget_global_exhausted(&g_exp, 0.0)) { path_refused++; continue; }
                own++;
                if (c->cost_ns > 0) busy_ns(c->cost_ns);
            }
            /* A local search every third iteration, capped to the share of what
               is left and skipped when the view says nothing is
               (ls_budget_search_cap), its evaluations and the one that ends it
               asked of the guard. */
            if (c->windows && it % 3 == 2) {
                long vv = budgetcountsyncview_(&own);
                if (vv < c->E) {
                    long share = (c->E - vv + W - 1) / W, L = (share < 50) ? share : 50, a0;
                    g = gate_now();
                    a0 = g.adm;
                    win_open += g.search;
                    for (i = 0; i <= L; i++) {
                        if (i == L) lsbudgetendofsearch_();
                        if (budget_global_exhausted(&g_exp, 0.0)) win_refused++;
                        else own++;
                    }
                    g = gate_now();
                    if (g.adm != a0 || g.search) win_bad++;
                } else {
                    int sk = 1, cap = 50, cap_new = 0;
                    long long me = c->E;
                    budgetcountnotesearch_(&sk, &cap, &cap_new, &vv, &me);
                }
            }
            it++;
            if (MPI_Wtime() - t0 > WATCHDOG_S) {
                printf("FAIL: rank %d: %s: no stop after %.0f s (own %ld, view %ld, %ld iterations)\n",
                       idp, tag, WATCHDOG_S, own, budget_count_view(own), it);
                fflush(stdout);
                MPI_Abort(MPI_COMM_WORLD, 2);
            }
        }
    }
    (void) end_of_solve(stop_req);
    free(stop_req);

    g = gate_now();
    budget_count_debug(&sent, NULL, NULL, &stride_last);
    sum       = sum_long(own);
    T         = (int) sum_long(tripped);
    refused   = sum_long((idp >= 1) ? g.n_refused : 0);
    refreshes = sum_long((idp >= 1) ? g.n_refresh : 0);
    timed     = sum_long((idp >= 1) ? g.n_timed : 0);
    sends     = sum_long(sent);
    slack     = sum_long((idp >= 1) ? g.s_last + stride_last + 2 : 0);

    tally(14, all_agree(clean), tag);
    snprintf(what, sizeof what, "%s: %ld refused before the open", tag, sum_long(pre_refused));
    tally(10, all_agree(pre_refused == 0), what);
    if (!time_bound) {
        long ceiling = ((I > c->E) ? I : c->E) + c->E / 4 + 10L * W;
        snprintf(what, sizeof what, "%s: total %ld >= E", tag, sum);
        tally(9, sum >= c->E, what);
        if (c->cost_ns > 0 && !c->windows && !c->guard_off) {
            snprintf(what, sizeof what, "%s: total %ld <= max(E, I %ld) + E/4 + 10 W = %ld",
                     tag, sum, I, ceiling);
            tally(9, sum <= ceiling, what);
        }
        snprintf(what, sizeof what, "%s: T %d in [1, W %d]", tag, T, W);
        tally(13, T >= 1 && T <= W, what);
        if (c->version == 8 && I >= c->E && !c->guard_off) {
            snprintf(what, sizeof what, "%s: the open alone reached E (I %ld): T %d, want 1", tag, I, T);
            tally(13, T == 1 && all_agree(idp != 1 || tripped), what);
        }
    }
    if (c->windows) {
        long wo = sum_long(win_open), wb = sum_long(win_bad), wr = sum_long(win_refused);
        snprintf(what, sizeof what, "%s: %ld windows, %ld refused in them, %ld left the gate's "
                 "count moved or the window open", tag, wo, wr, wb);
        tally(11, wo > 0 && wr == 0 && wb == 0, what);
    }
    if (time_bound) {
        snprintf(what, sizeof what, "%s: refreshes %ld, timed %ld, sends %ld (all 0)", tag,
                 refreshes, timed, sends);
        tally(12, refreshes == 0 && timed == 0 && sends == 0, what);
    }
    if (c->guard_off) {
        long pr = sum_long(path_refused), nt = sum_long(reached_no_trip);
        snprintf(what, sizeof what, "%s: %ld refused, %ld stop tests at a view >= E without a trip",
                 tag, pr + refused, nt);
        tally(15, pr + refused == 0 && nt == 0, what);
        unsetenv("LSBUDGET_GLOBAL");
    }
    if (idp == 0 && !c->quiet && nproc == 4) {
        printf("info: in-path np %d, %s: I %ld, n %ld (n/E %.3f, n - max(E, I) %ld, slack %ld), T %d, "
               "refused %ld, refreshes %ld, timed %ld\n", nproc, tag, I, sum, (double) sum / (double) c->E,
               sum - ((I > c->E) ? I : c->E), slack, T, refused, refreshes, timed);
        fflush(stdout);
    }
    return T;
}

static void path_mode(void)
{
    static const long Ks[] = { 10, 1000 };
    static const long Es[] = { 100, 1000, 100000 };
    static const long costs[] = { 0, 2000 };
    struct path_cfg c;
    int v, a, b, d, n, hist[64];

    for (v = 3; v <= 8; v += 5)
        for (a = 0; a < 2; a++)
            for (b = 0; b < 3; b++)
                for (d = 0; d < 2; d++) {
                    memset(&c, 0, sizeof c);
                    c.version = v; c.K = Ks[a]; c.E = Es[b]; c.cost_ns = costs[d];
                    c.init0 = 7; c.init_w = 5;
                    (void) path_solve(&c);
                }
    for (v = 3; v <= 8; v += 5) {
        /* 11. Local searches. */
        memset(&c, 0, sizeof c);
        c.version = v; c.K = 10; c.E = 1000; c.windows = 1; c.init0 = 7; c.init_w = 5;
        (void) path_solve(&c);
        /* 12. A run bounded by time. */
        memset(&c, 0, sizeof c);
        c.version = v; c.K = 100; c.E = 1000000000000L; c.maxtime = 30.0; c.time_stop_after = 200;
        c.init0 = 7; c.init_w = 5;
        (void) path_solve(&c);
        /* 15. The guard switched off. */
        memset(&c, 0, sizeof c);
        c.version = v; c.K = 10; c.E = 1000; c.guard_off = 1; c.init0 = 7; c.init_w = 5;
        (void) path_solve(&c);
        /* 13. The initial population alone reaches E. */
        for (a = 0; a < 2; a++) {
            memset(&c, 0, sizeof c);
            c.version = v; c.K = Ks[a]; c.E = 10; c.init0 = 7; c.init_w = 5;
            (void) path_solve(&c);
        }
    }
    /* 13. How often more than one worker trips, at np 4. */
    if (nproc == 4) {
        memset(hist, 0, sizeof hist);
        for (n = 0; n < 200; n++) {
            int T;
            memset(&c, 0, sizeof c);
            c.version = (n % 2) ? 8 : 3; c.K = 10; c.E = 1000; c.init0 = 7; c.init_w = 5; c.quiet = 1;
            T = path_solve(&c);
            if (T >= 0 && T < 64) hist[T]++;
        }
        if (idp == 0) {
            printf("info: in-path np 4, E 1000, K 10, cost 0, 200 solves (v3 and v8 alternating): "
                   "T = 0: %d, 1: %d, 2: %d, 3: %d\n", hist[0], hist[1], hist[2], hist[3]);
            fflush(stdout);
        }
    }
    report(7,  "(in-path) COSHADE's open gives every rank the exact total");
    report(9,  "E <= the run's total, and at cost 2 us total <= max(E, I) + E/4 + 10 W");
    report(10, "no evaluation is refused before the bound opens");
    report(11, "a local search's window admits all its evaluations and the gate counts none");
    report(12, "E 1e12 with a <maxtime>: no refresh, no timed refresh, no send");
    report(13, "1 <= T <= W workers trip; T = 1 when COSHADE's open alone reaches E");
    report(14, "every solve starts clean (no refresh, no role, no refusal)");
    report(15, "LSBUDGET_GLOBAL=0: nothing refused, every worker whose view reaches E trips");
}

/* 16. A WORKER THE RUN HAS LEFT BEHIND (ls_budget.c). The stop receives as
   initcooperativestoppingcriteriaess_ posts them, one per source, and the probe
   it registers, peer_stop_arrived's loop: 1 once one of them has completed. */
static MPI_Request *lb_req = NULL;

static int lb_probe(void *arg)
{
    int i, flag;
    (void) arg;
    for (i = 0; i < nproc; i++) {
        if (i == idp) continue;
        flag = 0;
        MPI_Request_get_status(lb_req[i], &flag, MPI_STATUS_IGNORE);
        if (flag) return 1;
    }
    return 0;
}

/* The last worker stops the run (as <maxtime> would: a stop signal, no count)
   right after the open, far below E. Every other worker waits until that stop
   has reached it, without an MPI call that would deliver counts -- it was
   descheduled, or its evaluations were long -- and then runs an iteration of
   (admissions to its next refresh) + 1000 evaluations through the guard. Its
   view is the initial population, nowhere near E, and nobody will send it a
   count again: without the probe it would admit them all. With it the refresh
   finds the peer's stop: admitted no more than up to that refresh, the rest
   refused, a follower with no flag that does not trip. */
static void left_behind_solve(int version)
{
    const long E = 100000;
    int W = nproc - 1, S = nproc - 1, j, flag, s, stop_msg = 1, good = 1;
    long own, i, nf = -1, adm = 0, ref = 0;
    double t0;
    MPI_Request *stop_req = (MPI_Request *) malloc((size_t) nproc * sizeof(MPI_Request));
    MPI_Status st;
    budget_gate_state g;
    char what[320];

    lb_req = (MPI_Request *) malloc((size_t) nproc * sizeof(MPI_Request));
    for (j = 0; j < nproc; j++) { stop_req[j] = MPI_REQUEST_NULL; lb_req[j] = MPI_REQUEST_NULL; }
    unsetenv("LSBUDGET_GLOBAL");
    start_solve(version, W, E, 0.0);
    g_exp.execution.initTIME -= 1.0e6;   /* the run's mean rate arms no early timed refresh */
    own = (idp == 0) ? ((version == 8) ? 7 : 0) : 5 + idp;
    budget_count_open(own, version == 8);
    if (idp >= 1) {
        static int st_buf[64];
        for (j = 0; j < nproc && j < 64; j++)
            if (j != idp)
                MPI_Irecv(&st_buf[j], 1, MPI_INT, j, TEST_STOP_TAG, MPI_COMM_WORLD, &lb_req[j]);
        budget_count_stop_probe(lb_probe, NULL);
    }
    MPI_Barrier(MPI_COMM_WORLD);

    if (idp == 0) {
        MPI_Recv(&s, 1, MPI_INT, S, TEST_STOP_TAG, MPI_COMM_WORLD, &st);
    } else if (idp == S) {
        for (j = 0; j < nproc; j++)
            if (j != idp)
                MPI_Isend(&stop_msg, 1, MPI_INT, j, TEST_STOP_TAG, MPI_COMM_WORLD, &stop_req[j]);
    } else {
        t0 = MPI_Wtime();
        flag = 0;
        while (!flag) {
            MPI_Request_get_status(lb_req[S], &flag, MPI_STATUS_IGNORE);
            if (MPI_Wtime() - t0 > WATCHDOG_S) {
                printf("FAIL: rank %d: the left-behind solve: the stop of rank %d never arrived\n", idp, S);
                fflush(stdout);
                MPI_Abort(MPI_COMM_WORLD, 2);
            }
        }
        g = gate_now();
        nf = g.fast - g.adm;
        for (i = 0; i < nf + 1000; i++) {
            if (budget_global_exhausted(&g_exp, 0.0)) ref++;
            else { adm++; own++; }
        }
        g = gate_now();
        good = (nf >= 1 && adm <= nf && ref >= 1000 && g.spent && g.follower && !g.crosser &&
                !g.flag_seen && g.n_stop_seen == 1 && budget_count_follower() &&
                !budget_count_trips(budget_count_sync(own, 0), E));
        if (!good) {
            printf("FAIL: rank %d: left behind (version %d): admitted %ld of %ld to the refresh, "
                   "refused %ld, spent %d, follower %d, crosser %d, flag %d, stop seen %ld\n",
                   idp, version, adm, nf, ref, g.spent, g.follower, g.crosser, g.flag_seen,
                   g.n_stop_seen);
            fflush(stdout);
        }
    }
    /* finalizecooperativestoppingcriteriaess_: the probe goes before the
       receives it reads; the ones nobody matched are cancelled. */
    budget_count_stop_probe(NULL, NULL);
    for (j = 0; j < nproc; j++) {
        if (lb_req[j] == MPI_REQUEST_NULL) continue;
        flag = 0;
        MPI_Test(&lb_req[j], &flag, MPI_STATUS_IGNORE);
        if (!flag) {
            MPI_Cancel(&lb_req[j]);
            MPI_Wait(&lb_req[j], MPI_STATUS_IGNORE);
        }
    }
    (void) end_of_solve(stop_req);
    free(stop_req);
    free(lb_req);
    lb_req = NULL;
    snprintf(what, sizeof what, "16. np %d, version %d, E %ld: a worker whose view lags a run a peer "
             "has stopped refuses from its next refresh on (a follower, no flag, no trip), "
             "nothing left behind", nproc, version, E);
    collective_ok(good && budget_count_debug_live_requests() == 0, what);
}

/* 17. THE ROLE AT THE TRIP is latched before the final count's exchange
   receives anything (count_exchange, "THE ROLE AT THE TRIP"). COSHADE, E 1000:
   rank 2 crosses with no flag heard, its stop test trips (budget_count_trips)
   and sends the stop signal. Only then does rank 1, told by that signal, send
   rank 2 a flagged count -- a lower crosser whose crossing raced rank 2's and
   whose flag was still in flight at rank 2's trip; the harness sends it itself,
   as its own crossing does not matter here. Rank 2 waits until MPI shows that
   count queued (MPI_Iprobe, nothing received) and sends its final count
   (budget_count_sync(own, 1)), whose drain decodes it: rank 2 ends the solve
   demoted (role) but tripped as a crosser (trip role). A latch placed after
   the drain would report "demoted" at the trip, and blocks 1me/1mh would fail a
   stopper that did nothing wrong (seen at np 12, 4 runs in 120). Every other
   rank only opens and ends the solve. */
static void trip_role_solve(void)
{
    const long E = 1000;
    int W = nproc - 1, j, flag = 0, s, stop_msg = 1, good = 1;
    long own, view, raw;
    double t0;
    MPI_Request *stop_req = (MPI_Request *) malloc((size_t) nproc * sizeof(MPI_Request));
    MPI_Status st;
    budget_gate_state g;
    char what[320];

    for (j = 0; j < nproc; j++) stop_req[j] = MPI_REQUEST_NULL;
    unsetenv("LSBUDGET_GLOBAL");
    start_solve(8, W, E, 0.0);
    g_exp.execution.initTIME -= 1.0e6;   /* the run's mean rate arms no early timed refresh */
    own = (idp == 0) ? 7 : 5 + idp;
    budget_count_open(own, 1);           /* the Allgather: no count message */
    MPI_Barrier(MPI_COMM_WORLD);

    if (idp == 2) {
        own = E;                                  /* its iteration took it to E */
        (void) budget_count_sync(own, 0);         /* it crosses: nothing to receive */
        g = gate_now();
        good = g.crosser && !g.flag_seen;
        view = budget_count_sync(own, 0);         /* its stop test */
        good = good && budget_count_trips(view, E);
        for (j = 0; j < nproc; j++)
            if (j != idp)
                MPI_Isend(&stop_msg, 1, MPI_INT, j, TEST_STOP_TAG, MPI_COMM_WORLD, &stop_req[j]);
        t0 = MPI_Wtime();
        while (!flag) {
            MPI_Iprobe(1, BUDGET_COUNT_TAG, MPI_COMM_WORLD, &flag, &st);
            if (!flag && MPI_Wtime() - t0 > WATCHDOG_S) {
                printf("FAIL: rank %d: the trip-role solve: rank 1's flagged count never arrived\n", idp);
                fflush(stdout);
                MPI_Abort(MPI_COMM_WORLD, 2);
            }
        }
        (void) budget_count_sync(own, 1);         /* the final count; its drain decodes the flag */
        g = gate_now();
        good = good && g.trip_role == BUDGET_ROLE_CROSSER && g.role == BUDGET_ROLE_DEMOTED;
        if (!good) {
            printf("FAIL: rank %d: the trip-role solve: crosser %d, flag %d, trip role %d (crosser %d), "
                   "role %d (demoted %d)\n", idp, g.crosser, g.flag_seen, g.trip_role,
                   BUDGET_ROLE_CROSSER, g.role, BUDGET_ROLE_DEMOTED);
            fflush(stdout);
        }
    } else if (idp == 1) {
        MPI_Recv(&s, 1, MPI_INT, 2, TEST_STOP_TAG, MPI_COMM_WORLD, &st);
        raw = -(own + 1);                         /* flagged; its true count */
        MPI_Send(&raw, 1, MPI_LONG, 2, BUDGET_COUNT_TAG, MPI_COMM_WORLD);
    }
    (void) end_of_solve(stop_req);
    free(stop_req);
    snprintf(what, sizeof what, "17. np %d, version 8, E %ld: a crosser that trips and then decodes a "
             "lower crosser's flag in its final count's drain ends demoted, with trip role crosser; "
             "nothing left behind", nproc, E);
    collective_ok(good && budget_count_debug_live_requests() == 0, what);
}

/* 8. The exchange off: every rank calls what the stop and ssm_local_filters
   call, as often as a solve would, and nothing may happen. */
static void solve_off(int version, long E)
{
    long own = 0, v, sent, recv, skipped, stride, drained, it;
    int  bad = 0;
    char what[220];
    budget_gate_state g;

    start_solve(version, (version == 2 || version == 4) ? nproc : nproc - 1, E, 0.0);
    if (budget_count_armed()) bad = 1;
    if (budget_count_total() != ((version == 3 || version == 8) ? 1 : 0)) bad = 1;
    for (it = 0; it < 200; it++) {
        own += 1 + (idp * 5) % 9;
        if (it == 0) budget_count_open(own, 1);
        v = budget_count_sync(own, (it % 50) == 49);
        if (v != own) bad = 1;
        if (budgetcountsyncview_(&own) != own || budgetcountview_(&own) != own) bad = 1;
        if (budget_global_exhausted(&g_exp, 0.0)) bad = 1;
    }
    budget_count_close(own);
    if (budgetcountarmed_() != 0 || budgetcountholding_() != 0) bad = 1;
    g = gate_now();
    if (g.gate_on || g.own_open != -1 || g.adm != 0 || g.n_exchange != 0) bad = 1;
    MPI_Barrier(MPI_COMM_WORLD);
    drained = sentinel_drain();
    budget_count_end_solve();
    budget_count_debug(&sent, &recv, &skipped, &stride);
    if (sent != 0 || recv != 0 || skipped != 0 || drained != 0) bad = 1;
    if (budget_count_debug_live_requests() != 0) bad = 1;
    snprintf(what, sizeof(what), "np %d, version %d, E %ld: the exchange is off -- view = own, "
             "no gate, no count sent, received or left, no request live", nproc, version, E);
    collective_ok(!bad, what);
}

int main(int argc, char **argv)
{
    int any = 0, k;
    static const int off_versions[] = { 1, 2, 4, 5, 6 };

    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &idp);
    MPI_Comm_size(MPI_COMM_WORLD, &nproc);
    if (nproc < 2) {
        if (idp == 0) printf("FAIL: test_budget_total needs at least 2 ranks\n");
        MPI_Finalize();
        return 1;
    }
    memset(&g_exp, 0, sizeof g_exp);
    unsetenv("LSBUDGET_GLOBAL");

    /* 8, first: a process that never ran saCeSS or COSHADE. */
    for (k = 0; k < 5; k++) solve_off(off_versions[k], 3000);

    /* 0-3, 5, 7, then 6: several solves in a row in the same processes, with
       different budgets, as a suite runs them; COSHADE's rank 0 counts its
       probe and tail rows. The last two of version 8 open at a total that
       already reaches E. */
    (void) solve(3, 20000, 0, 0);
    (void) solve(3, 7000, 0, 0);
    (void) solve(8, 20000, 37, 0);
    (void) solve(8, 7000, 11, 0);
    (void) solve(8, 30, 37, 0);
    (void) solve(8, 37, 37, 0);
    /* 4. A run bounded by time. */
    (void) solve(3, 1000000000000L, 0, 60);
    (void) solve(8, 1000000000000L, 23, 60);

    /* 9-15. */
    path_mode();

    /* 16. Two workers or more: one stops, the others are left behind. */
    if (nproc >= 3) {
        left_behind_solve(3);
        left_behind_solve(8);
        /* 17. A crosser decodes a lower crosser's flag after its trip. */
        trip_role_solve();
    }

    /* 8, after: the same processes, now told another method, or no finite
       budget. */
    for (k = 0; k < 5; k++) solve_off(off_versions[k], 3000);
    solve_off(3, 0);
    solve_off(8, -1);

    MPI_Allreduce(&failures, &any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (idp == 0) {
        if (any) printf("test_budget_total (np %d): FAILED\n", nproc);
        else     printf("test_budget_total (np %d): PASSED (0 failures)\n", nproc);
    }
    MPI_Finalize();
    return any ? 1 : 0;
}
