/**
 * @file mpi_request_probe.c
 * @brief LD_PRELOAD probe that counts every non-blocking MPI request a run
 *        creates and reports the ones never completed, at MPI_Finalize.
 *
 * The Open MPI 4.0.5 build on this machine is compiled without internal debug
 * support ("ompi_info | grep debug" -> no), so its own
 * "--mca mpi_show_handle_leaks 1" prints nothing at all. This probe supplies
 * the same signal from outside the library: it wraps every call that creates a
 * request and every call that completes or frees one, and prints one
 * "handle leak" line per outstanding (tag, kind) group at MPI_Finalize.
 *
 * It is the executable form of design rule D-C: an MPI_Isend / MPI_Irecv
 * request is either waited on before its buffer is reused or freed, or
 * released with MPI_Request_free right after posting when the buffer is
 * persistent. A run that obeys the rule finalizes with nothing outstanding.
 *
 * Requests are counted, not identified. Open MPI hands back the same
 * ompi_request_empty singleton for every send it manages to put on the wire
 * inline, so several live entries legitimately share one handle value. The
 * table is therefore a multiset: one entry per posted request, one entry
 * removed per completion, and what is left over is how many posted requests
 * the program never completed.
 *
 * The probe interposes only the C-side MPI symbols (MPI_Isend, MPI_Wait, ...).
 * That is sound here because no Fortran unit under src/ posts a request: a grep
 * for MPI_ISEND, MPI_IRECV, MPI_*_INIT and MPI_START over the Fortran sources
 * finds nothing, the whole non-blocking protocol lives in
 * src/method_module/eSS/parallel_functions_cooperative_eSS.c. The Fortran
 * bindings are distinct symbols in libmpi_mpifh and are NOT wrapped, so this
 * accounting would become incomplete the day a Fortran unit posts a request of
 * its own.
 *
 * Build:  mpicc -O2 -fPIC -shared -o mpi_request_probe.so mpi_request_probe.c
 * Use:    LD_PRELOAD=<path>/mpi_request_probe.so mpirun -np 3 ./binary ...
 */

/* mpi.h under some OpenMPI/mpicc combinations (notably 4.1.1_ft3's headers
 * used with certain compiler versions) references ptrdiff_t without pulling
 * in the header that defines it, failing with "unknown type name 'ptrdiff_t'"
 * -- pull it in ourselves before mpi.h so the probe compiles regardless of
 * which mpicc builds it. */
#include <stddef.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PROBE_SLOTS   65536u
#define PROBE_EMPTY   0
#define PROBE_LIVE    1
#define PROBE_TOMB    2
#define PROBE_STACK   64

typedef struct {
    MPI_Request handle;
    int tag;
    int is_send;
    int state;
} probe_entry;

static probe_entry probe_table[PROBE_SLOTS];
static long probe_posted   = 0;
static long probe_released = 0;
static long probe_live     = 0;
static long probe_tombs    = 0;
static long probe_overflow = 0;   /* table full: accounting incomplete */

static unsigned probe_hash(MPI_Request r)
{
    unsigned char raw[sizeof(MPI_Request)];
    unsigned long long h = 1469598103934665603ULL;
    size_t i;

    memcpy(raw, &r, sizeof(MPI_Request));
    for (i = 0; i < sizeof(MPI_Request); i++) {
        h ^= (unsigned long long) raw[i];
        h *= 1099511628211ULL;
    }
    return (unsigned) (h % PROBE_SLOTS);
}

static void probe_place(probe_entry *table, MPI_Request r, int tag, int is_send)
{
    unsigned slot = probe_hash(r);
    unsigned i;

    for (i = 0; i < PROBE_SLOTS; i++) {
        unsigned k = (slot + i) % PROBE_SLOTS;
        if (table[k].state != PROBE_LIVE) {
            table[k].state = PROBE_LIVE;
            table[k].handle = r;
            table[k].tag = tag;
            table[k].is_send = is_send;
            return;
        }
    }
}

/* Drop the tombstones once they crowd the table. */
static void probe_compact(void)
{
    probe_entry *fresh;
    unsigned i;

    fresh = (probe_entry *) calloc(PROBE_SLOTS, sizeof(probe_entry));
    if (fresh == NULL)
        return;
    for (i = 0; i < PROBE_SLOTS; i++) {
        if (probe_table[i].state == PROBE_LIVE)
            probe_place(fresh, probe_table[i].handle, probe_table[i].tag,
                        probe_table[i].is_send);
    }
    memcpy(probe_table, fresh, PROBE_SLOTS * sizeof(probe_entry));
    free(fresh);
    probe_tombs = 0;
}

static void probe_insert(MPI_Request r, int tag, int is_send)
{
    unsigned slot, i;

    if (r == MPI_REQUEST_NULL)
        return;
    if ((probe_live + probe_tombs) > (long) ((PROBE_SLOTS / 4) * 3))
        probe_compact();

    probe_posted++;
    slot = probe_hash(r);
    for (i = 0; i < PROBE_SLOTS; i++) {
        unsigned k = (slot + i) % PROBE_SLOTS;
        if (probe_table[k].state != PROBE_LIVE) {
            if (probe_table[k].state == PROBE_TOMB)
                probe_tombs--;
            probe_table[k].state = PROBE_LIVE;
            probe_table[k].handle = r;
            probe_table[k].tag = tag;
            probe_table[k].is_send = is_send;
            probe_live++;
            return;
        }
    }
    probe_overflow++;
}

static void probe_release(MPI_Request r)
{
    unsigned slot, i;

    if (r == MPI_REQUEST_NULL)
        return;
    slot = probe_hash(r);
    for (i = 0; i < PROBE_SLOTS; i++) {
        unsigned k = (slot + i) % PROBE_SLOTS;
        if (probe_table[k].state == PROBE_EMPTY)
            return;                       /* end of the chain: not tracked */
        if (probe_table[k].state == PROBE_LIVE && probe_table[k].handle == r) {
            probe_table[k].state = PROBE_TOMB;
            probe_tombs++;
            probe_live--;
            probe_released++;
            return;
        }
    }
}

static MPI_Request *probe_alloc_snapshot(int count, MPI_Request *array,
                                         MPI_Request *stack)
{
    MPI_Request *out = stack;
    int i;

    if (count > PROBE_STACK) {
        out = (MPI_Request *) malloc((size_t) count * sizeof(MPI_Request));
        if (out == NULL)
            return NULL;
    }
    for (i = 0; i < count; i++)
        out[i] = array[i];
    return out;
}

static void probe_free_snapshot(int count, MPI_Request *snap, MPI_Request *stack)
{
    if (count > PROBE_STACK && snap != stack && snap != NULL)
        free(snap);
}

/* ------------------------------------------------------------------ */
/* request creation                                                    */
/* ------------------------------------------------------------------ */

int MPI_Isend(const void *buf, int count, MPI_Datatype type, int dest, int tag,
              MPI_Comm comm, MPI_Request *request)
{
    int rc = PMPI_Isend(buf, count, type, dest, tag, comm, request);
    if (rc == MPI_SUCCESS)
        probe_insert(*request, tag, 1);
    return rc;
}

int MPI_Issend(const void *buf, int count, MPI_Datatype type, int dest, int tag,
               MPI_Comm comm, MPI_Request *request)
{
    int rc = PMPI_Issend(buf, count, type, dest, tag, comm, request);
    if (rc == MPI_SUCCESS)
        probe_insert(*request, tag, 1);
    return rc;
}

int MPI_Ibsend(const void *buf, int count, MPI_Datatype type, int dest, int tag,
               MPI_Comm comm, MPI_Request *request)
{
    int rc = PMPI_Ibsend(buf, count, type, dest, tag, comm, request);
    if (rc == MPI_SUCCESS)
        probe_insert(*request, tag, 1);
    return rc;
}

int MPI_Irsend(const void *buf, int count, MPI_Datatype type, int dest, int tag,
               MPI_Comm comm, MPI_Request *request)
{
    int rc = PMPI_Irsend(buf, count, type, dest, tag, comm, request);
    if (rc == MPI_SUCCESS)
        probe_insert(*request, tag, 1);
    return rc;
}

int MPI_Irecv(void *buf, int count, MPI_Datatype type, int source, int tag,
              MPI_Comm comm, MPI_Request *request)
{
    int rc = PMPI_Irecv(buf, count, type, source, tag, comm, request);
    if (rc == MPI_SUCCESS)
        probe_insert(*request, tag, 0);
    return rc;
}

/* ------------------------------------------------------------------ */
/* request completion and release                                      */
/* ------------------------------------------------------------------ */

int MPI_Wait(MPI_Request *request, MPI_Status *status)
{
    MPI_Request before = *request;
    int rc = PMPI_Wait(request, status);

    probe_release(before);
    return rc;
}

int MPI_Waitall(int count, MPI_Request array[], MPI_Status statuses[])
{
    MPI_Request stack[PROBE_STACK];
    MPI_Request *snap = probe_alloc_snapshot(count, array, stack);
    int rc = PMPI_Waitall(count, array, statuses);
    int i;

    if (snap != NULL) {
        for (i = 0; i < count; i++)
            probe_release(snap[i]);
        probe_free_snapshot(count, snap, stack);
    }
    return rc;
}

int MPI_Waitany(int count, MPI_Request array[], int *index, MPI_Status *status)
{
    MPI_Request stack[PROBE_STACK];
    MPI_Request *snap = probe_alloc_snapshot(count, array, stack);
    int rc = PMPI_Waitany(count, array, index, status);

    if (snap != NULL) {
        if (*index != MPI_UNDEFINED && *index >= 0 && *index < count)
            probe_release(snap[*index]);
        probe_free_snapshot(count, snap, stack);
    }
    return rc;
}

int MPI_Waitsome(int incount, MPI_Request array[], int *outcount,
                 int indices[], MPI_Status statuses[])
{
    MPI_Request stack[PROBE_STACK];
    MPI_Request *snap = probe_alloc_snapshot(incount, array, stack);
    int rc = PMPI_Waitsome(incount, array, outcount, indices, statuses);
    int i;

    if (snap != NULL) {
        if (*outcount != MPI_UNDEFINED) {
            for (i = 0; i < *outcount; i++)
                probe_release(snap[indices[i]]);
        }
        probe_free_snapshot(incount, snap, stack);
    }
    return rc;
}

int MPI_Test(MPI_Request *request, int *flag, MPI_Status *status)
{
    MPI_Request before = *request;
    int rc = PMPI_Test(request, flag, status);

    if (*flag)
        probe_release(before);
    return rc;
}

int MPI_Testall(int count, MPI_Request array[], int *flag, MPI_Status statuses[])
{
    MPI_Request stack[PROBE_STACK];
    MPI_Request *snap = probe_alloc_snapshot(count, array, stack);
    int rc = PMPI_Testall(count, array, flag, statuses);
    int i;

    if (snap != NULL) {
        if (*flag) {
            for (i = 0; i < count; i++)
                probe_release(snap[i]);
        }
        probe_free_snapshot(count, snap, stack);
    }
    return rc;
}

int MPI_Testany(int count, MPI_Request array[], int *index, int *flag,
                MPI_Status *status)
{
    MPI_Request stack[PROBE_STACK];
    MPI_Request *snap = probe_alloc_snapshot(count, array, stack);
    int rc = PMPI_Testany(count, array, index, flag, status);

    if (snap != NULL) {
        if (*flag && *index != MPI_UNDEFINED && *index >= 0 && *index < count)
            probe_release(snap[*index]);
        probe_free_snapshot(count, snap, stack);
    }
    return rc;
}

int MPI_Testsome(int incount, MPI_Request array[], int *outcount,
                 int indices[], MPI_Status statuses[])
{
    MPI_Request stack[PROBE_STACK];
    MPI_Request *snap = probe_alloc_snapshot(incount, array, stack);
    int rc = PMPI_Testsome(incount, array, outcount, indices, statuses);
    int i;

    if (snap != NULL) {
        if (*outcount != MPI_UNDEFINED) {
            for (i = 0; i < *outcount; i++)
                probe_release(snap[indices[i]]);
        }
        probe_free_snapshot(incount, snap, stack);
    }
    return rc;
}

int MPI_Request_free(MPI_Request *request)
{
    MPI_Request before = *request;
    int rc = PMPI_Request_free(request);

    probe_release(before);
    return rc;
}

/* ------------------------------------------------------------------ */
/* report                                                              */
/* ------------------------------------------------------------------ */

int MPI_Finalize(void)
{
    int rank = -1;
    unsigned i, j;
    int seen_tag[256];
    int seen_kind[256];
    long seen_count[256];
    int nseen = 0;

    PMPI_Comm_rank(MPI_COMM_WORLD, &rank);

    for (i = 0; i < PROBE_SLOTS; i++) {
        int found = 0;
        if (probe_table[i].state != PROBE_LIVE)
            continue;
        for (j = 0; j < (unsigned) nseen; j++) {
            if (seen_tag[j] == probe_table[i].tag &&
                seen_kind[j] == probe_table[i].is_send) {
                seen_count[j]++;
                found = 1;
                break;
            }
        }
        if (!found && nseen < 256) {
            seen_tag[nseen] = probe_table[i].tag;
            seen_kind[nseen] = probe_table[i].is_send;
            seen_count[nseen] = 1;
            nseen++;
        }
    }

    fprintf(stderr,
            "MPI-PROBE rank %d: posted=%ld released=%ld outstanding=%ld "
            "overflow=%ld\n",
            rank, probe_posted, probe_released, probe_live, probe_overflow);
    for (j = 0; j < (unsigned) nseen; j++) {
        fprintf(stderr, "MPI-PROBE rank %d: handle leak tag=%d kind=%s count=%ld\n",
                rank, seen_tag[j], seen_kind[j] ? "send" : "recv", seen_count[j]);
    }
    fflush(stderr);

    return PMPI_Finalize();
}
