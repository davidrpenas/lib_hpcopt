/* src/method_module/eSS/coshade_collective.c
   The C side of COSHADE: class capabilities, the env
   override of the initial-population fraction, the block dispatch of the
   collective evaluation, the 12-double settings message, telemetry records.
   Every entry point is called from Fortran without an interface: pointers
   only, trailing underscore, exp1 cast as everywhere else. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "structure_paralleltestbed.h"
#include "coshade_collective.h"

/* The length of the settings message, ABOVE #ifdef MPI2: the telemetry row
   below is [iter, time, branch] plus this message, so the width check next to
   coshaderecordsettings_ has to be able to name it in every build. */
#define COSHADE_SETTINGS_LEN 12

void coshade_plan_init(coshade_plan *p, int n0, int n_given, int block)
{
    p->n0 = n0; p->n_given = n_given; p->block = (block > 0) ? block : 1;
    p->head = 0; p->tail = n0 - n_given; p->evaluated = 0; p->claimed = 0;
    if (p->tail < 0) p->tail = 0;
}
int coshade_plan_next_block(coshade_plan *p, int *first, int *count)
{
    if (p->head >= p->tail) return 0;
    *first = p->head;
    *count = p->tail - p->head;
    if (*count > p->block) *count = p->block;
    p->head += *count;
    p->claimed += *count;
    return 1;
}
int coshade_plan_claim_tail(coshade_plan *p, int *row)
{
    if (p->tail <= p->head) return 0;
    p->tail -= 1;
    *row = p->tail;
    p->claimed += 1;
    return 1;
}
void coshade_plan_mark(coshade_plan *p, int first, int count)
{
    int max_evaluated = p->n0 - p->n_given;
    (void) first;
    p->evaluated += count;
    if (p->evaluated > max_evaluated) {
        fprintf(stderr, "ERROR: coshade dispatch over-count: evaluated %d of %d\n",
                p->evaluated, max_evaluated);
        p->evaluated = max_evaluated;
    }
}
int  coshade_plan_done(const coshade_plan *p) { return p->evaluated >= p->n0 - p->n_given; }

/* -- telemetry records (task 9) ---------------------------------------------
   OUTSIDE #ifdef MPI2: output_hdf5.c and output_json.c call the accessors in
   every build. A growable array of 15-double rows and four counters, per
   process, cleared once per run by coshade_telemetry_reset (called from
   h5out_set_rundir, the one per-run entry point both writers share). */
static double *g_set_rows = NULL;
static int     g_set_n = 0, g_set_cap = 0;
static int     g_recv[4] = {0, 0, 0, 0};
static int     g_recv_set = 0;

void coshade_telemetry_reset(void)
{
    free(g_set_rows);
    g_set_rows = NULL;
    g_set_n = 0;
    g_set_cap = 0;
    g_recv_set = 0;
    memset(g_recv, 0, sizeof g_recv);
}

/* One row: [iter, time, branch] then the 12 doubles of the settings message.
   A failed realloc drops the row rather than the run: telemetry is never a
   reason for an optimization to die. */
/* THE ROW WIDTH AND THE MESSAGE ARE ONE FACT held in two places, so the
   compiler is made to check it: a row is three leading columns plus the whole
   settings message. Widen COSHADE_SETTINGS_NCOL without widening the message
   (or the other way round) and the memcpy below would copy the wrong number of
   doubles into the row; this typedef turns that into a build error ("size of
   array is negative") instead of a silently short row. */
typedef char coshade_ncol_check[(COSHADE_SETTINGS_NCOL - 3 == COSHADE_SETTINGS_LEN) ? 1 : -1];

void coshaderecordsettings_(void *exp1_, int *iter, double *time, int *branch, double *buf12)
{
    double *r;
    (void) exp1_;
    if (g_set_n == g_set_cap) {
        int nc = g_set_cap ? 2 * g_set_cap : 16;
        double *nr = (double *) realloc(g_set_rows,
                                        sizeof(double) * COSHADE_SETTINGS_NCOL * (size_t) nc);
        if (nr == NULL) return;
        g_set_rows = nr;
        g_set_cap = nc;
    }
    r = g_set_rows + (size_t) COSHADE_SETTINGS_NCOL * (size_t) g_set_n;
    r[0] = (double) *iter;
    r[1] = *time;
    r[2] = (double) *branch;
    memcpy(r + 3, buf12, sizeof(double) * (COSHADE_SETTINGS_NCOL - 3));
    g_set_n++;
}

void coshaderecordreception_(void *exp1_, int *lineage, int *worst, int *discard, int *sent)
{
    (void) exp1_;
    g_recv[0] = *lineage;
    g_recv[1] = *worst;
    g_recv[2] = *discard;
    g_recv[3] = *sent;
    g_recv_set = 1;
}

int coshade_telemetry_settings(const double **rows, int *nrows)
{
    *rows = g_set_rows;
    *nrows = g_set_n;
    return g_set_n > 0;
}

int coshade_telemetry_reception(int out[4])
{
    memcpy(out, g_recv, sizeof g_recv);
    return g_recv_set;
}


#ifdef MPI2
#include <mpi.h>
#define COSHADE_TAG_BLOCK  160
#define COSHADE_TAG_RESULT 161

static coshade_plan g_plan;
static int         *g_first;      /* per worker: first row of the block in flight (-1 none) */
static int         *g_count;
static int        (*g_blockmsg)[2];
static double     **g_resbuf;
static MPI_Request *g_sendreq, *g_recvreq;
static int          g_nw, g_width;

static void master_hand_out(experiment_total *e, int w)
{
    int first, count;
    /* The previous Isend into g_blockmsg[w] must be complete before we
       overwrite that buffer: MPI forbids touching a nonblocking send's
       buffer while the send is still in flight. */
    if (g_sendreq[w] != MPI_REQUEST_NULL) MPI_Wait(&g_sendreq[w], MPI_STATUS_IGNORE);
    if (coshade_plan_next_block(&g_plan, &first, &count)) {
        g_first[w] = first; g_count[w] = count;
        g_blockmsg[w][0] = first + 1;     /* 1-based for Fortran */
        g_blockmsg[w][1] = count;
        /* Posted for the block maximum, not just this block's count: a
           short reply must not overflow past what MPI_Test/Wait expects,
           and the buffer was allocated to this size in coshadedispatchstart_. */
        MPI_Irecv(g_resbuf[w], g_plan.block * g_width, MPI_DOUBLE, w + 1, COSHADE_TAG_RESULT,
                  MPI_COMM_WORLD, &g_recvreq[w]);
    } else {
        g_first[w] = -1; g_count[w] = 0;
        g_blockmsg[w][0] = 0; g_blockmsg[w][1] = 0;
    }
    MPI_Isend(g_blockmsg[w], 2, MPI_INT, w + 1, COSHADE_TAG_BLOCK, MPI_COMM_WORLD, &g_sendreq[w]);
    (void) e;
}

void coshadedispatchstart_(void *exp1_, int *n0, int *n_given, int *block, int *nconst)
{
    experiment_total *e = (experiment_total *) exp1_;
    int w;
    g_nw = e->execution.NPROC - 1;
    g_width = 3 + *nconst;
    coshade_plan_init(&g_plan, *n0, *n_given, *block);
    g_first = malloc(sizeof(int) * g_nw);  g_count = malloc(sizeof(int) * g_nw);
    g_blockmsg = malloc(sizeof(int[2]) * g_nw);
    g_resbuf = malloc(sizeof(double *) * g_nw);
    g_sendreq = malloc(sizeof(MPI_Request) * g_nw); g_recvreq = malloc(sizeof(MPI_Request) * g_nw);
    for (w = 0; w < g_nw; ++w) {
        g_resbuf[w] = malloc(sizeof(double) * (size_t) g_plan.block * g_width);
        g_sendreq[w] = MPI_REQUEST_NULL; g_recvreq[w] = MPI_REQUEST_NULL;
        master_hand_out(e, w);
    }
}

void coshadedispatchpoll_(void *exp1_, int *nconst, double *results, int *finished)
{
    experiment_total *e = (experiment_total *) exp1_;
    int w, flag, outstanding = 0;
    if (3 + *nconst != g_width) {
        /* NOT A STOP. Every memcpy below strides the caller's results array by
           g_width, so a different nconst here means the results land at the
           wrong offsets. Answering *finished = 1 ended the collective phase
           with the population half evaluated and let the run continue on those
           rows. No input can produce this -- it is a defect in the calling
           sequence -- so it aborts instead of corrupting the population
           silently. */
        fprintf(stderr, "ERROR: coshade dispatch: nconst changed between start (%d) and poll (%d)\n",
                g_width - 3, *nconst);
        fflush(stderr);
        MPI_Abort(MPI_COMM_WORLD, 52);
    }
    for (w = 0; w < g_nw; ++w) {
        if (g_first[w] < 0) continue;
        MPI_Test(&g_recvreq[w], &flag, MPI_STATUS_IGNORE);
        if (!flag) { outstanding++; continue; }
        memcpy(results + (size_t) g_first[w] * g_width, g_resbuf[w], sizeof(double) * (size_t) g_count[w] * g_width);
        coshade_plan_mark(&g_plan, g_first[w], g_count[w]);
        master_hand_out(e, w);
        if (g_first[w] >= 0) outstanding++;
    }
    *finished = (coshade_plan_done(&g_plan) && outstanding == 0) ? 1 : 0;
}

void coshadedispatchclaimtail_(void *exp1_, int *row, int *ok)
{
    int r; (void) exp1_;
    *ok = coshade_plan_claim_tail(&g_plan, &r);
    *row = *ok ? r + 1 : 0;
}
void coshadedispatchmark_(void *exp1_, int *count) { (void) exp1_; coshade_plan_mark(&g_plan, 0, *count); }

void coshadedispatchend_(void *exp1_)
{
    int w; (void) exp1_;
    /* Safe net for an early exit (the outer stopping criterion fires while
       blocks are still in flight): drain every worker that has one, so no
       Isend/Irecv is torn down while posted. */
    for (w = 0; w < g_nw; ++w) {
        if (g_first[w] >= 0) {
            /* Wait the previous send so its buffer is free to reuse, then
               tell the worker to stop. A worker always RETURNS the result of
               the block it holds (coshadeworkerreturn_) before it reads the
               next block message, so the posted Irecv is guaranteed to
               complete: wait for it, do not cancel it. A cancelled receive
               would leave that result as a stray tag-161 message that the
               NEXT solve's Irecvs would silently match -- the same shape as
               the undrained tag-200 stop that used to kill n_run > 1. */
            if (g_sendreq[w] != MPI_REQUEST_NULL) MPI_Wait(&g_sendreq[w], MPI_STATUS_IGNORE);
            g_blockmsg[w][0] = 0; g_blockmsg[w][1] = 0;
            MPI_Isend(g_blockmsg[w], 2, MPI_INT, w + 1, COSHADE_TAG_BLOCK, MPI_COMM_WORLD, &g_sendreq[w]);
            MPI_Wait(&g_recvreq[w], MPI_STATUS_IGNORE);
        }
    }
    for (w = 0; w < g_nw; ++w) {
        if (g_sendreq[w] != MPI_REQUEST_NULL) MPI_Wait(&g_sendreq[w], MPI_STATUS_IGNORE);
        free(g_resbuf[w]);
    }
    free(g_first);    g_first    = NULL;
    free(g_count);    g_count    = NULL;
    free(g_blockmsg); g_blockmsg = NULL;
    free(g_resbuf);   g_resbuf   = NULL;
    free(g_sendreq);  g_sendreq  = NULL;
    free(g_recvreq);  g_recvreq  = NULL;
    if (g_plan.claimed != g_plan.evaluated)
        fprintf(stderr, "ERROR: coshade dispatch: %d rows claimed but %d evaluated\n",
                g_plan.claimed, g_plan.evaluated);
    memset(&g_plan, 0, sizeof g_plan);
    g_nw = 0;
    g_width = 0;
}

void coshadeworkerblock_(void *exp1_, int *first, int *count)
{
    int msg[2]; (void) exp1_;
    MPI_Recv(msg, 2, MPI_INT, 0, COSHADE_TAG_BLOCK, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    *first = msg[0]; *count = msg[1];
}
void coshadeworkerreturn_(void *exp1_, int *first, int *count, int *nconst, double *vals)
{
    (void) exp1_; (void) first;
    MPI_Send(vals, (*count) * (3 + *nconst), MPI_DOUBLE, 0, COSHADE_TAG_RESULT, MPI_COMM_WORLD);
}

/* The 12-double settings message, raw. Same slots and tag as saCeSS's 9. */
void coshadeadaptationsend_(void *exp1_, int *idsend, double *buf)
{
    experiment_total *e = (experiment_total *) exp1_;
    double *b;
    if (e->execution.adaptation_master_send[*idsend - 1] != MPI_REQUEST_NULL)
        MPI_Wait(&e->execution.adaptation_master_send[*idsend - 1], MPI_STATUS_IGNORE);
    b = e->execution.adaptation_master_buffer_send[*idsend - 1];
    memcpy(b, buf, sizeof(double) * COSHADE_SETTINGS_LEN);
    MPI_Isend(b, COSHADE_SETTINGS_LEN, MPI_DOUBLE, *idsend, 155, MPI_COMM_WORLD,
              &e->execution.adaptation_master_send[*idsend - 1]);
}
void coshadecheckadaptsettings_(void *exp1_, double *buf, int *adaptflag)
{
    experiment_total *e = (experiment_total *) exp1_;
    int flag = 0;
    *adaptflag = 0;
    MPI_Test(e->execution.adaptation_slave_recv, &flag, MPI_STATUS_IGNORE);
    if (flag) {
        memcpy(buf, e->execution.adaptation_slave_buffer_recv, sizeof(double) * COSHADE_SETTINGS_LEN);
        *adaptflag = 1;
        MPI_Irecv(e->execution.adaptation_slave_buffer_recv, COSHADE_SETTINGS_LEN, MPI_DOUBLE, 0, 155,
                  MPI_COMM_WORLD, e->execution.adaptation_slave_recv);
    }
}
#endif /* MPI2 */
