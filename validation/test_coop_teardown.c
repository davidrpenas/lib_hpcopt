/*
 * test_coop_teardown.c -- the cooperative teardown must not deadlock when the
 * last migration of a solve is a RENDEZVOUS message that finds its receiver's
 * one slot already full, and a worker's own wait for its previous send must
 * give up once a stop is known, and only then.
 *
 * Built with mpicc together with the SHIPPED src/method_module/eSS/
 * parallel_functions_cooperative_eSS.c (the twelve symbols it needs from the
 * rest of the tree are stubbed below), and run under mpirun -np 3 (block 1td).
 *
 * WHAT IT BUILDS. Every asynchronous channel of that file is one posted Irecv
 * per peer and tag, re-posted only when its owner tests it from the search
 * loop. Two sends in a row from the same peer, with no test in between, leave
 * the first message in the slot and the second one unmatched. The test does
 * exactly that on both channels, with a payload well above the intra-node
 * eager limit (8 252 bytes here; PAYLOAD doubles = 128 KiB, argv[1] sets
 * another count of doubles, e.g. 1763 = the COSHADE message of B1), so between
 * ranks of one node the second send of every rank is a rendezvous that only
 * the receiver can complete (other placements and settings: see ARMED below):
 *
 *   phase A  asynchinitmasterandwindows_ -> workers sendbestsolutionslave_ x2
 *            (tag 150 to the master) and the master masterupdatesolutionslaves_
 *            x2 (tag 150 to every worker) -> destroyasynchinitmasterandwindows_
 *            (saCeSS, saCDE, hyper, coshade);
 *   phase B  asynchinitasynchronousvars_ -> sendbestsolutiondist_ x2 (tag 100
 *            to both ring neighbours) -> destroyasynchvars_ (aCeSS_dist).
 *   phase C  the same full slot INSIDE the loop: every worker's second
 *            tag-150 send is pending, the master signals the stop (tag 200,
 *            asynchronousstoppingcriteriaess_) as it does when it leaves its
 *            loop, and each worker offers a third point: sendbestsolutionslave_
 *            must return instead of waiting forever for the second one; then
 *            finalizecooperativestoppingcriteriaess_ and the destructor.
 *   phase D  the same full slot inside the loop with NO stop known anywhere:
 *            the third offer must still wait for the second send, as the old
 *            MPI_Wait did, and then go out. The master serves its slots only
 *            after a second (busy elsewhere, as between two sweeps) and must
 *            then receive the first, second and third point of every worker,
 *            in that order; a worker that gave up without a stop never sends
 *            the third.
 *   phase E  as C, but the stop comes from the last worker itself
 *            (asynchronousstoppingcriteriaess_ sets its st_sent): that worker
 *            gives up on its own stop, the others on the tag-200 message it
 *            sent them; then finalizecooperativestoppingcriteriaess_ and the
 *            destructor once more.
 *
 * ARMED. Before the second send of each phase every rank completes its first
 * one, so the first messages are really sitting in the slots; after it, every
 * rank checks for half a second that its second send is still pending. A pair
 * whose second send completes anyway was sent eagerly and exercises nothing:
 * the phase reports SKIP and names every such pair in that one line. Measured
 * on FinisTerrae III with OpenMPI 4.1.1 + UCX 1.11.2: every intra-node pair is
 * armed from 8 256 bytes up; inter-node pairs went eager at 14 104, 30 400 and
 * sometimes even 131 072 bytes, and a raised UCX_RNDV_THRESH makes any pair
 * eager. A deadlock among the pairs that are armed still fails the test.
 *
 * The verdict is every call under test returning, and in phase D every
 * worker's third point reaching the master. The old destructors waited on the
 * pending send with MPI_Wait and then entered MPI_Barrier: every rank blocked
 * for good (the 2026-11-13 validation reproduced it with B1-sized payloads at
 * the default UCX settings). A 30-second alarm turns that into "FAIL" and
 * exit 1 instead of a hung suite; a phase-D failure prints FAIL and exits 1.
 */
#include <mpi.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <structure_paralleltestbed.h>
#include <parallel_functions.h>
#include "output.h"
#include "common_solver_operations.h"
#include <ls_budget.h>

#define PAYLOAD 16384          /* doubles: 128 KiB per message, unless argv[1] says otherwise */
#define MAXNP 64               /* one bit per peer in eager_peers */

/* The functions under test, all from parallel_functions_cooperative_eSS.c
   (Fortran-callable, hence void * and the trailing underscore). */
void asynchinitmasterandwindows_(void *, int *);
void sendbestsolutionslave_(void *, double *, int *, int *);
void masterupdatesolutionslaves_(void *, double *, int *, int *, int *);
void receivesolutionsmaster_(void *, int *, double *, int *, int *);
void destroyasynchinitmasterandwindows_(void *);
void asynchinitasynchronousvars_(void *, int *);
void sendbestsolutiondist_(void *, double *, int *, int *);
void destroyasynchvars_(void *);
void initcooperativestoppingcriteriaess_(void *);
void asynchronousstoppingcriteriaess_(void *, int *, long *, double *, double *, double *, int *);
void finalizecooperativestoppingcriteriaess_(void *);
#define WATCHDOG_S 30

/* The six symbols parallel_functions_cooperative_eSS.c takes from the rest of
   the tree; none of them is reached by the functions this test calls. */
double calctimempi_(void *e, double *t) { (void) e; return MPI_Wtime() - *t; }
int createtopology_(void *e) { (void) e; return 0; }
int evaluating_processes(experiment_total *e) { return e->execution.NPROC; }
void printdescartsolution_(void *e, double *f, int *p) { (void) e; (void) f; (void) p; }
double returninittime_(void *e) { (void) e; return 0.0; }
double sumvar(double *m, int a, int b) { (void) m; (void) a; (void) b; return 0.0; }

/* And the six of the evaluation-count exchange of saCeSS and COSHADE
   (ls_budget.c and structure_paralleltestbed.c), as no-ops: the exchange is
   off. Only budget_count_total is reached -- asynchronousstoppingcriteriaess_
   asks it first thing, and initcooperativestoppingcriteriaess_ before it
   registers the stop probe -- and its 0 leaves that function on the per-rank
   stop of every other method; the stop this test passes in is set already;
   and finalizecooperativestoppingcriteriaess_ clears the probe. The
   prototypes come from ls_budget.h and structure_paralleltestbed.h. */
int  getnumversion(experiment_total *e) { (void) e; return -1; }
void budget_count_configure(int version, int nproc, int idp, int evaluating, long maxfunevals,
                            void *exp)
{ (void) version; (void) nproc; (void) idp; (void) evaluating; (void) maxfunevals; (void) exp; }
int  budget_count_total(void) { return 0; }
int  budget_count_trips(long view, long maxfunevals) { (void) view; (void) maxfunevals; return 0; }
long budget_count_sync(long own, int final_count) { (void) final_count; return own; }
void budget_count_stop_probe(int (*probe)(void *), void *arg) { (void) probe; (void) arg; }

static int g_rank;
static const char *g_where = "";

static void watchdog(int sig)
{
    char msg[256];
    int n;
    (void) sig;
    n = snprintf(msg, sizeof msg, "FAIL: rank %d still inside %s after %d s: the cooperative "
                 "teardown deadlocked on a pending rendezvous send\n", g_rank, g_where, WATCHDOG_S);
    if (n > 0) { ssize_t w = write(1, msg, (size_t) n); (void) w; }
    _exit(1);
}

/* Completes the given requests by polling (every rank polls, so every
   rendezvous in flight makes progress). 1 on success, 0 after 20 s. */
static int complete_all(MPI_Request *r, int n)
{
    double t0 = MPI_Wtime();
    int done = 0;
    while (!done) {
        MPI_Testall(n, r, &done, MPI_STATUSES_IGNORE);
        if (MPI_Wtime() - t0 > 20.0) return 0;
    }
    return 1;
}

/* Polls the given sends for half a second and returns one bit per peer whose
   send completed anyway, i.e. went eagerly with nothing to match it. 0 means
   every send is still pending: this rank is armed. */
static unsigned long long eager_peers(MPI_Request *r, const int *peer, int n)
{
    double t0 = MPI_Wtime();
    unsigned long long mask = 0;
    int i, flag;
    do {
        for (i = 0; i < n; i++) {
            flag = (r[i] == MPI_REQUEST_NULL);
            if (!flag) MPI_Request_get_status(r[i], &flag, MPI_STATUS_IGNORE);
            if (flag) mask |= 1ULL << peer[i];
        }
    } while (MPI_Wtime() - t0 < 0.5);
    return mask;
}

/* Agreement on "armed" across the ranks: 1 only if no rank's send went
   eagerly. Otherwise rank 0 says SKIP and names every pair that did, in the
   line the gate forwards (a line of its own per rank would not reach it). */
static int report_armed(unsigned long long mine, const char *phase, const char *what, int nbytes,
                        const char *exercised)
{
    unsigned long long all[MAXNP];
    char pairs[4096];
    int np, i, j, n = 0, armed = 1;

    MPI_Comm_size(MPI_COMM_WORLD, &np);
    MPI_Allgather(&mine, 1, MPI_UNSIGNED_LONG_LONG, all, 1, MPI_UNSIGNED_LONG_LONG, MPI_COMM_WORLD);
    pairs[0] = '\0';
    for (i = 0; i < np; i++)
        for (j = 0; j < np; j++)
            if (all[i] & (1ULL << j)) {
                armed = 0;
                if (n < (int) sizeof pairs - 64)
                    n += snprintf(pairs + n, sizeof pairs - (size_t) n, "%srank %d to rank %d",
                                  n ? ", " : "", i, j);
            }
    if (!armed && g_rank == 0) {
        printf("SKIP: phase %s: not every %d-byte %s stayed pending (sent eagerly: %s): %s is not "
               "exercised on every pair\n", phase, nbytes, what, pairs, exercised);
        fflush(stdout);
    }
    return armed;
}

/* Rank 0 serving its tag-150 slots with receivesolutionsmaster_, as the
   master's loop does, until it has `want` points from every worker or `limit`
   seconds have passed. got[w] counts worker w's points; returns 0 when one
   arrived out of order (its first double is the number the worker gave it). */
static int master_serves(experiment_total *exp, double *rbuf, int sizeser, int np, int want,
                         double limit, int *got)
{
    double t0 = MPI_Wtime();
    int w, res, all = 0, in_order = 1;

    for (w = 0; w < np; w++) got[w] = 0;
    while (!all && MPI_Wtime() - t0 < limit) {
        all = 1;
        for (w = 1; w < np; w++) {
            if (got[w] < want) {
                res = 0;
                receivesolutionsmaster_(exp, &w, rbuf, &sizeser, &res);
                if (res) {
                    got[w]++;
                    if ((int) rbuf[0] != got[w]) in_order = 0;
                }
            }
            if (got[w] < want) all = 0;
        }
    }
    return in_order;
}

static void arm_watchdog(const char *name) { g_where = name; alarm(WATCHDOG_S); }
static void disarm_watchdog(void) { alarm(0); }

static int timed_destroy(void (*destroy)(void *), void *exp, const char *name)
{
    g_where = name;
    alarm(WATCHDOG_S);
    destroy(exp);
    alarm(0);
    MPI_Barrier(MPI_COMM_WORLD);
    return 1;
}

static void stop_here(void *exp)
{
    int stop = 1, stopopt = 0;
    long evals = 0;
    double best = 0.0, cputime = 0.0, maxtime = 1.0;
    asynchronousstoppingcriteriaess_(exp, &stop, &evals, &best, &cputime, &maxtime, &stopopt);
}

static void first_send_or_abort(int fail, const char *phase)
{
    MPI_Allreduce(MPI_IN_PLACE, &fail, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (fail) {
        if (g_rank == 0) printf("FAIL: phase %s: a first send did not complete into a posted receive\n", phase);
        fflush(stdout);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
}

int main(int argc, char **argv)
{
    experiment_total *exp;
    double *buf, *rbuf;
    int np, i, sizeser = PAYLOAD, init, sender = 1, armed, nreq, fail = 0, bad = 0, nbytes;
    int peer[MAXNP], zero = 0, ring[2], got[MAXNP];
    unsigned long long eager;
    MPI_Request req[MAXNP];

    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &g_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &np);
    if (np < 3 || np > MAXNP) {
        if (g_rank == 0) printf("FAIL: run it with mpirun -np 3 (up to %d)\n", MAXNP);
        MPI_Finalize();
        return 1;
    }
    if (argc > 1 && atoi(argv[1]) > 0) sizeser = atoi(argv[1]);
    nbytes = (int) (sizeser * sizeof(double));
    signal(SIGALRM, watchdog);
    exp = (experiment_total *) calloc(1, sizeof(experiment_total));
    exp->execution.idp = g_rank;
    exp->execution.NPROC = np;
    buf = (double *) malloc(sizeof(double) * (size_t) sizeser);
    rbuf = (double *) malloc(sizeof(double) * (size_t) sizeser);
    for (i = 0; i < sizeser; i++) buf[i] = (double) (g_rank * sizeser + i);

    /* ---- phase A: master/worker windows, tag 150 both ways ---- */
    asynchinitmasterandwindows_(exp, &sizeser);
    init = 0;
    if (g_rank == 0) masterupdatesolutionslaves_(exp, buf, &sizeser, &sender, &init);
    else             sendbestsolutionslave_(exp, buf, &sizeser, &init);
    /* first sends complete: their messages now sit, untested, in the slots */
    if (g_rank == 0) {
        nreq = np - 1;
        if (!complete_all(exp->execution.sendrequestmaster, nreq)) fail = 1;
    } else {
        if (!complete_all(exp->execution.sendrequestslave, 1)) fail = 1;
    }
    first_send_or_abort(fail, "A");
    MPI_Barrier(MPI_COMM_WORLD);
    /* second sends: nothing can match them any more */
    if (g_rank == 0) masterupdatesolutionslaves_(exp, buf, &sizeser, &sender, &init);
    else             sendbestsolutionslave_(exp, buf, &sizeser, &init);
    if (g_rank == 0) {
        for (i = 0; i < np - 1; i++) { req[i] = exp->execution.sendrequestmaster[i]; peer[i] = i + 1; }
        eager = eager_peers(req, peer, np - 1);
    } else {
        eager = eager_peers(exp->execution.sendrequestslave, &zero, 1);
    }
    armed = report_armed(eager, "A", "second tag-150 send", nbytes, "the deadlock");
    if (armed && g_rank == 0)
        printf("ok  : phase A armed: every rank has a %d-byte tag-150 send that no posted receive can take\n",
               nbytes);
    fflush(stdout);
    timed_destroy(destroyasynchinitmasterandwindows_, exp, "destroyasynchinitmasterandwindows_");
    if (g_rank == 0 && armed) printf("ok  : destroyasynchinitmasterandwindows_ returned on every rank\n");
    fflush(stdout);

    /* ---- phase B: the ring of aCeSS_dist, tag 100 to both neighbours ---- */
    asynchinitasynchronousvars_(exp, &sizeser);
    init = 0;
    sendbestsolutiondist_(exp, buf, &sizeser, &init);
    if (!complete_all(exp->execution.sendrequestmaster, 2)) fail = 1;
    first_send_or_abort(fail, "B");
    MPI_Barrier(MPI_COMM_WORLD);
    sendbestsolutiondist_(exp, buf, &sizeser, &init);
    ring[0] = (g_rank > 0) ? g_rank - 1 : np - 1;
    ring[1] = (g_rank < np - 1) ? g_rank + 1 : 0;
    armed = report_armed(eager_peers(exp->execution.sendrequestmaster, ring, 2), "B", "second ring send",
                         nbytes, "the deadlock");
    if (armed && g_rank == 0)
        printf("ok  : phase B armed: every rank has two %d-byte tag-100 ring sends that no posted receive "
               "can take\n", nbytes);
    fflush(stdout);
    timed_destroy(destroyasynchvars_, exp, "destroyasynchvars_");
    if (g_rank == 0 && armed) printf("ok  : destroyasynchvars_ returned on every rank\n");
    fflush(stdout);

    /* ---- phase C: a worker's own wait inside the loop, after the master's stop ---- */
    asynchinitmasterandwindows_(exp, &sizeser);
    initcooperativestoppingcriteriaess_(exp);
    init = 0;
    if (g_rank != 0) {
        sendbestsolutionslave_(exp, buf, &sizeser, &init);
        if (!complete_all(exp->execution.sendrequestslave, 1)) fail = 1;
    }
    first_send_or_abort(fail, "C");
    MPI_Barrier(MPI_COMM_WORLD);
    eager = 0;
    if (g_rank != 0) {
        sendbestsolutionslave_(exp, buf, &sizeser, &init);
        eager = eager_peers(exp->execution.sendrequestslave, &zero, 1);
    }
    armed = report_armed(eager, "C", "second tag-150 send", nbytes, "the in-loop wait");
    if (g_rank == 0) {
        /* the master leaves its loop: stop to every rank, as coshade_master does */
        stop_here(exp);
    } else {
        /* one more improvement offered after the stop: the old wait never returned */
        arm_watchdog("sendbestsolutionslave_ (third send, after the stop)");
        sendbestsolutionslave_(exp, buf, &sizeser, &init);
        disarm_watchdog();
    }
    MPI_Barrier(MPI_COMM_WORLD);
    if (g_rank == 0 && armed)
        printf("ok  : phase C armed, and sendbestsolutionslave_ returned on every worker after the stop\n");
    fflush(stdout);
    arm_watchdog("finalizecooperativestoppingcriteriaess_");
    finalizecooperativestoppingcriteriaess_(exp);
    disarm_watchdog();
    timed_destroy(destroyasynchinitmasterandwindows_, exp, "destroyasynchinitmasterandwindows_ (phase C)");
    if (g_rank == 0 && armed) printf("ok  : the phase-C teardown returned on every rank\n");
    fflush(stdout);

    /* ---- phase D: a worker's own wait inside the loop, with NO stop known ---- */
    /* st_sent belongs to one solve: chargecooperativeparametersfortran_ clears
       it at the start of each, and phase C left rank 0's set */
    exp->execution.st_sent = 0;
    asynchinitmasterandwindows_(exp, &sizeser);
    initcooperativestoppingcriteriaess_(exp);
    init = 0;
    if (g_rank != 0) {
        buf[0] = 1.0;                       /* the master checks the order of the points */
        sendbestsolutionslave_(exp, buf, &sizeser, &init);
        if (!complete_all(exp->execution.sendrequestslave, 1)) fail = 1;
    }
    first_send_or_abort(fail, "D");
    MPI_Barrier(MPI_COMM_WORLD);
    eager = 0;
    if (g_rank != 0) {
        buf[0] = 2.0;
        sendbestsolutionslave_(exp, buf, &sizeser, &init);
        eager = eager_peers(exp->execution.sendrequestslave, &zero, 1);
    }
    armed = report_armed(eager, "D", "second tag-150 send", nbytes, "the in-loop wait with no stop known");
    if (g_rank == 0) {
        /* busy elsewhere for a second, then the master serves its slots: the
           first point, then the second (the re-posted receive takes it), then
           the third, which only a worker that waited has sent */
        usleep(1000000);
        if (!master_serves(exp, rbuf, sizeser, np, 3, 20.0, got)) {
            printf("FAIL: phase D: the master received a worker's points out of order\n");
            bad = 1;
        }
        for (i = 1; i < np; i++)
            if (got[i] != 3) {
                printf("FAIL: phase D: the master received %d of worker %d's 3 points: with no stop known, "
                       "sendbestsolutionslave_ returned without sending the third\n", got[i], i);
                bad = 1;
            }
    } else {
        buf[0] = 3.0;
        arm_watchdog("sendbestsolutionslave_ (phase D: third send, no stop known)");
        sendbestsolutionslave_(exp, buf, &sizeser, &init);
        disarm_watchdog();
        if (!complete_all(exp->execution.sendrequestslave, 1)) fail = 1;
    }
    MPI_Allreduce(MPI_IN_PLACE, &fail, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (fail) {
        if (g_rank == 0) printf("FAIL: phase D: a worker's last send never reached the master's slot\n");
        fflush(stdout);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (g_rank == 0 && armed && !bad)
        printf("ok  : phase D armed, and with no stop known sendbestsolutionslave_ waited for its unmatched "
               "send, then sent: every worker's third point reached the master\n");
    fflush(stdout);

    /* ---- phase E: the worker that stops the run itself (its own st_sent) ---- */
    if (g_rank != 0) {
        buf[0] = 4.0;                       /* into the slot re-posted after the third point */
        sendbestsolutionslave_(exp, buf, &sizeser, &init);
        if (!complete_all(exp->execution.sendrequestslave, 1)) fail = 1;
    }
    first_send_or_abort(fail, "E");
    MPI_Barrier(MPI_COMM_WORLD);
    eager = 0;
    if (g_rank != 0) {
        buf[0] = 5.0;
        sendbestsolutionslave_(exp, buf, &sizeser, &init);
        eager = eager_peers(exp->execution.sendrequestslave, &zero, 1);
    }
    armed = report_armed(eager, "E", "second tag-150 send", nbytes, "the in-loop wait after a worker's own stop");
    /* the last worker meets a stopping criterion itself: no other rank has
       sent a stop to it, so only its own st_sent can tell it */
    if (g_rank == np - 1) stop_here(exp);
    if (g_rank != 0) {
        buf[0] = 6.0;
        arm_watchdog("sendbestsolutionslave_ (phase E: third send, after a worker's own stop)");
        sendbestsolutionslave_(exp, buf, &sizeser, &init);
        disarm_watchdog();
    }
    MPI_Barrier(MPI_COMM_WORLD);
    if (g_rank == 0 && armed)
        printf("ok  : phase E armed, and sendbestsolutionslave_ returned on every worker after worker %d "
               "sent the stop itself (its own st_sent)\n", np - 1);
    fflush(stdout);
    arm_watchdog("finalizecooperativestoppingcriteriaess_ (phase E)");
    finalizecooperativestoppingcriteriaess_(exp);
    disarm_watchdog();
    timed_destroy(destroyasynchinitmasterandwindows_, exp, "destroyasynchinitmasterandwindows_ (phases D and E)");
    if (g_rank == 0 && armed) printf("ok  : the phase-D/E teardown returned on every rank\n");
    fflush(stdout);

    free(rbuf);
    free(buf);
    free(exp);
    MPI_Finalize();
    return bad ? 1 : 0;
}
