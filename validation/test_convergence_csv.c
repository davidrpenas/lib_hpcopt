/* validation/test_convergence_csv.c -- block 1cv.
 *
 * THE CONVERGENCE CSV IS OPENED ONCE A RUN. printiteration_ (ScatterSearch,
 * shade) and printiterationcess_ (the MPI methods) run at every iteration, and
 * they opened <rundir>/convergence_id<N>.csv in append mode, sought its end and
 * closed it each time, a row due or not: on Lustre a NIST run did 1.6-11 times
 * fewer evaluations than with its run directory on node-local scratch (finding
 * D of the NIST verification, 2026-10-23; strace: 39 568 openat in a 30-s
 * run). src/output/output.c now keeps the file open (convergence_csv) and
 * flushes every row as it writes it.
 *
 * output.c is compiled as shipped and linked with fopen wrapped
 * (-Wl,--wrap=fopen), so every open it makes is counted by path; its few calls
 * into other modules are stubbed, as the output replay stubs them
 * (validation/replay/trace_replay.c). What must hold:
 *   - a sequential run (initprintfile_ with par 0, then 3000 iterations of
 *     printiteration_, an improvement every 7th) opens its CSV ONCE (it was
 *     once per iteration, 3001), and its bytes are exactly the header and the
 *     rows the format strings make -- the file the old code wrote;
 *   - every row is on disk the moment it is written: read back through a
 *     second, independent open after each improvement, the file ends with that
 *     row (what a kill finds, as before);
 *   - the VTR latch drops the rows after the one that met it, as before;
 *   - the next run of a suite (a new run directory, initprintfile_ again) gets
 *     its own file, opened once, and the first one is left complete;
 *   - an MPI worker (par 1, idp 2: printiterationcess_ with local-search and
 *     migration rows) the same, opened once;
 *   - a path that cannot be opened -- the saCeSS master keeps its run
 *     directory in output_graph, and an open of a directory fails -- is tried
 *     once, not at every iteration, and nothing is written;
 *   - and the END OF THE RUN (review of 2026-11-13): plot(), which every rank
 *     calls before its root reads every rank's CSV for the .m files, closes the
 *     file first -- on NFS a reader on another node sees a writer's last rows
 *     only after the writer's close -- and a later write to the same path opens
 *     it again in append mode, the bytes continuing where they were;
 *   - and FIRST, not merely by the time plot() returns (second review of
 *     2026-11-13: a close moved to plot()'s last statement, after the .m
 *     writer's reads, passed the count of closes): in the plain build, where
 *     plot() runs whole, no open of the CSV for reading during plot() may find
 *     the run's append stream still open (end_of_run says why the MPI build
 *     cannot check the order).
 *
 *   test_convergence_csv <scratch dir>
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <sys/stat.h>
#include <structure_paralleltestbed.h>

void initprintfile_(void *, double *, int *, int *, double *, long *, int *);
void printiteration_(void *, int *, double *, long *, double *);
void printiterationcess_(void *, double *, long *, double *, int *, int *);
void plot(experiment_total *);

/* ---- fopen and fclose, counted per path: g_opens counts the opens for writing
   (append), what the writer does; g_reads the opens for reading -- plot()'s .m
   writer reads the CSV -- and g_reads_open those of them made while the path's
   append stream was still open: a read before the writer's close ---- */
FILE *__real_fopen(const char *path, const char *mode);
int __real_fclose(FILE *f);
static char g_watch[3][1024];
static long g_opens[3], g_closes[3], g_reads[3], g_reads_open[3];
static FILE *g_fp[3];               /* the watched path's open append stream, or NULL */
FILE *__wrap_fopen(const char *path, const char *mode)
{
    int k;
    FILE *f = __real_fopen(path, mode);
    for (k = 0; k < 3; k++) {
        if (path == NULL || g_watch[k][0] == '\0' || strcmp(path, g_watch[k]) != 0) continue;
        if (mode[0] == 'a') {
            g_opens[k]++;
            g_fp[k] = f;
        } else if (mode[0] == 'r') {
            g_reads[k]++;
            if (g_fp[k] != NULL) g_reads_open[k]++;
        }
    }
    return f;
}
int __wrap_fclose(FILE *f)
{
    int k;
    for (k = 0; k < 3; k++)
        if (f != NULL && f == g_fp[k]) { g_closes[k]++; g_fp[k] = NULL; }
    return __real_fclose(f);
}

/* ---- what output.c calls in other modules (as validation/replay/trace_replay.c stubs them) ---- */
int getnumversion(experiment_total *e) { (void) e; return 1; }
const char *getname(experiment_total *e) { (void) e; return "algorithm"; }
const char *getversioness(int i) { (void) i; return "v"; }
const char *gettopologyess(int i) { (void) i; return "t"; }
const char *getlsess(experiment_total *e) { (void) e; return "none"; }
int hpcopt_evaluation_failed(double v) { return (v != v) || (fabs(v) >= DBL_MAX); }
long ls_budget_skipped_count(void) { return 0; }
int ls_budget_search_ran(void) { return 0; }
void savehdf5point_(void *e, double *fx, double *x, int *n, long *ne, double *t)
{ (void) e; (void) fx; (void) x; (void) n; (void) ne; (void) t; }
void coshaderecordsettings_(void *e, int *it, double *t, int *br, double *b)
{ (void) e; (void) it; (void) t; (void) br; (void) b; }
void coshaderecordreception_(void *e, int *l, int *w, int *d, int *s)
{ (void) e; (void) l; (void) w; (void) d; (void) s; }

static int checks = 0, failures = 0;
#define CHECK(cond, ...)                                                      \
    do {                                                                      \
        checks++;                                                             \
        if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } \
    } while (0)

/* the whole file, read through an open of its own (not counted: __real_fopen) */
static char *slurp(const char *path)
{
    FILE *f = __real_fopen(path, "rb");
    char *b;
    long n;
    if (f == NULL) return NULL;
    fseek(f, 0, SEEK_END);
    n = ftell(f);
    fseek(f, 0, SEEK_SET);
    b = (char *) calloc((size_t) n + 1, 1);
    if (n > 0 && fread(b, 1, (size_t) n, f) != (size_t) n) { free(b); fclose(f); return NULL; }
    fclose(f);
    return b;
}

static int ends_with(const char *s, const char *t)
{
    size_t a = strlen(s), b = strlen(t);
    return a >= b && strcmp(s + a - b, t) == 0;
}

/* appends to a growing expected text */
static char *g_exp = NULL;
static size_t g_exp_n = 0;
static void expect(const char *row)
{
    size_t k = strlen(row);
    g_exp = (char *) realloc(g_exp, g_exp_n + k + 1);
    memcpy(g_exp + g_exp_n, row, k + 1);
    g_exp_n += k;
}

static experiment_total *new_exp(const char *dir)
{
    experiment_total *e = (experiment_total *) calloc(1, sizeof(experiment_total));
    e->output = (output_struct *) calloc(1, sizeof(output_struct));
    e->ls = (local_solver *) calloc(1, sizeof(local_solver));
    e->methodScatterSearch = (experiment_method_ScatterSearch *) calloc(1, sizeof(experiment_method_ScatterSearch));
    e->methodScatterSearch->loptions = (local_options *) calloc(1, sizeof(local_options));
    e->test.output_graph = (char *) calloc(1000, 1);
    snprintf(e->test.output_graph, 1000, "%s", dir);
    e->test.output = 1;
    e->test.VTR = -1e300;
    e->test.bench.dim = 2;
    e->test.bench.type = "nist";
    e->execution.initpath = 1;
    return e;
}

/* plot() as every rank calls it at the end of a run, e being the run whose CSV
   is g_watch[0]. Its first act is the close. What follows it with test.output 1
   -- the .m writer -- is MPI code in the MPI build (MPI_Comm_size, the gather),
   and this test never initialises MPI, so the MPI build calls it with
   test.output 0: the close comes before that test, on every rank, whatever
   <output> says. The plain build runs plot() whole, the .m writer reading the
   CSV included, and that is where the ORDER is checked: a count of closes taken
   once plot() has returned cannot tell a close at its top from one at its end,
   after the reads, so every open of the CSV for reading during plot() must find
   the run's append stream already closed -- and there must be such an open, or
   the check proves nothing. The plain build only: in the MPI build nothing
   reads the CSV during plot() (its reader is the MPI .m writer, which needs the
   MPI_Init and the gather this test does not make), and the close it checks
   there is the same unconditional first statement of plot(). */
static void end_of_run(experiment_total *e, const char *label)
{
#ifdef MPI2
    int keep = e->test.output;
    (void) label;
    e->test.output = 0;
    plot(e);
    e->test.output = keep;
#else
    g_reads[0] = 0;
    g_reads_open[0] = 0;
    plot(e);
    CHECK(g_reads[0] >= 1 && g_reads_open[0] == 0, "%s: plot()'s .m writer opened the CSV for reading %ld "
          "times, %ld of them while the run's append stream was still open (the close comes first)", label,
          g_reads[0], g_reads_open[0]);
#endif
}

/* a sequential run in dir: initprintfile_, then n iterations, an improvement
   every 7th; the VTR (if not -1e300) met at the improvement that reaches it */
static experiment_total *seq_run(const char *dir, int n, double vtr, const char *label)
{
    experiment_total *e = new_exp(dir);
    char path[1100], row[200], *got;
    double best = 1000.0, t = 0.0;
    long ev = 10;
    int par = 0, idp = 0, master = 0, k, rows_checked = 0, rows_ok = 0, latched = 0;

    e->test.VTR = vtr;
    snprintf(path, sizeof path, "%s/convergence_id0.csv", dir);
    snprintf(g_watch[0], sizeof g_watch[0], "%s", path);
    g_opens[0] = 0;
    free(g_exp); g_exp = NULL; g_exp_n = 0;

    initprintfile_(e, &best, &par, &idp, &t, &ev, &master);
    expect("Time,BestFx,N_evals,N_Call_Local_solver,N_Migration\n");
    snprintf(row, sizeof row, "%.20lf,%.20lf,%ld,0,0\n", t, best, ev);
    expect(row);
    got = slurp(path);
    CHECK(got != NULL && strcmp(got, g_exp) == 0, "%s: the header and the first row are on disk after "
          "initprintfile_", label);
    free(got);

    for (k = 1; k <= n; k++) {
        t += 0.001;
        ev += 13;
        if (k % 7 == 0) best *= 0.97;
        printiteration_(e, &k, &best, &ev, &t);
        if (k % 7 == 0) {
            /* the row the old code wrote, unless the latch already dropped it */
            if (!latched) {
                snprintf(row, sizeof row, "%.20lf,%.20lf,%ld,0,0\n", t, best, ev);
                expect(row);
                if (vtr >= best) latched = 1;
            }
            if (k % 98 == 0) {   /* read back every 14th improvement */
                rows_checked++;
                got = slurp(path);
                if (got != NULL && strcmp(got, g_exp) == 0) rows_ok++;
                free(got);
            }
        }
    }
    CHECK(rows_checked > 0 && rows_ok == rows_checked, "%s: every row is on disk as it is written (%d of %d "
          "read-backs complete)", label, rows_ok, rows_checked);
    got = slurp(path);
    CHECK(got != NULL && strcmp(got, g_exp) == 0, "%s: the file is byte for byte the header and the rows "
          "of the format strings (%zu bytes expected, %zu read)", label, g_exp_n, got ? strlen(got) : 0);
    free(got);
    CHECK(g_opens[0] == 1, "%s: %d iterations opened the CSV %ld times (once a run; it was once an "
          "iteration)", label, n, g_opens[0]);
    return e;
}

int main(int argc, char **argv)
{
    char d1[1024], d2[1024], d3[1024], d4[1024], path[1100], row[200], *got;
    if (argc < 2) { fprintf(stderr, "usage: %s <scratch dir>\n", argv[0]); return 2; }
    snprintf(d1, sizeof d1, "%s/run01", argv[1]);
    snprintf(d2, sizeof d2, "%s/run02", argv[1]);
    snprintf(d3, sizeof d3, "%s/mpi", argv[1]);
    snprintf(d4, sizeof d4, "%s/master", argv[1]);
    mkdir(d1, 0777); mkdir(d2, 0777); mkdir(d3, 0777); mkdir(d4, 0777);

    /* 1. a sequential run, no target */
    {
        experiment_total *e1 = seq_run(d1, 3000, -1e300, "run 1");
        char *before, *after;
        int k = 3001;
        double best = 1e-300, t = 99.0;
        long ev = 99999;

        /* 1b. the end of the run: plot() closes the CSV, before the root reads it */
        g_closes[0] = 0;
        end_of_run(e1, "run 1, the end of the run");
        CHECK(g_closes[0] == 1 && g_fp[0] == NULL, "plot() closes the run's convergence CSV (%ld closes; the "
              "stream %s)", g_closes[0], g_fp[0] == NULL ? "is closed" : "is still open");
        /* and a later write to the same path opens it again, appending */
        before = slurp(g_watch[0]);
        printiteration_(e1, &k, &best, &ev, &t);
        after = slurp(g_watch[0]);
        snprintf(path, sizeof path, "%.20lf,%.20lf,%ld,0,0\n", t, best, ev);
        CHECK(before != NULL && after != NULL && strncmp(after, before, strlen(before)) == 0 &&
              strcmp(after + strlen(before), path) == 0 && g_opens[0] == 2,
              "a row written after the close opens the file again in append mode: the bytes before it unchanged, "
              "the row after them (%ld opens)", g_opens[0]);
        free(before); free(after);
        end_of_run(e1, "run 1, the next end");
        CHECK(g_closes[0] == 2 && g_fp[0] == NULL, "and the next plot() closes it again");
    }
    {
        char *first = slurp(g_watch[0]);
        /* 2. the next run of a suite: a new directory, a new file; the first one complete */
        double vtr = 1000.0;
        int i;
        for (i = 0; i < 200; i++) vtr *= 0.97;   /* the 200th improvement's value, bit for bit */
        seq_run(d2, 3000, vtr, "run 2 (VTR met at the 200th improvement)");
        snprintf(path, sizeof path, "%s/convergence_id0.csv", d1);
        got = slurp(path);
        CHECK(first != NULL && got != NULL && strcmp(first, got) == 0,
              "the next run of a suite leaves the first run's CSV as it was");
        free(got); free(first);
    }
    {
        /* the latch: rows after the one that met the VTR are dropped */
        int nl = 0;
        const char *c;
        snprintf(path, sizeof path, "%s/convergence_id0.csv", d2);
        got = slurp(path);
        for (c = got; c && *c; c++) nl += (*c == '\n');
        CHECK(nl == 2 + 200, "the VTR latch drops the rows after the one that met it (%d lines, 202 expected)", nl);
        free(got);
    }

    /* 3. an MPI worker: par 1, idp 2, printiterationcess_ with local-search and migration rows */
    {
        experiment_total *e = new_exp(d3);
        double best = 50.0, t = 0.0;
        long ev = 1;
        int par = 1, idp = 2, master = 0, k, zero = 0, one = 1;
        snprintf(path, sizeof path, "%s/convergence_id2.csv", d3);
        snprintf(g_watch[1], sizeof g_watch[1], "%s", path);
        g_opens[1] = 0;
        free(g_exp); g_exp = NULL; g_exp_n = 0;
        initprintfile_(e, &best, &par, &idp, &t, &ev, &master);
        expect("Time,BestFx,N_evals,N_Call_Local_solver,N_Migration\n");
        snprintf(row, sizeof row, "%.20lf,%.20lf,%ld,0,0\n", t, best, ev);
        expect(row);
        for (k = 1; k <= 2000; k++) {
            t += 0.01; ev += 5;
            if (k % 5 == 0) {
                best *= 0.99;
                printiterationcess_(e, &best, &ev, &t, &zero, &zero);
                snprintf(row, sizeof row, "%.20lf,%.20lf,%ld,0,0\n", t, best, ev);
                expect(row);
            } else if (k % 11 == 0) {
                printiterationcess_(e, &best, &ev, &t, &one, &zero);
                snprintf(row, sizeof row, "%.20lf,%.20lf,%ld,%d,%d\n", t, best, ev, 1, 0);
                expect(row);
            } else if (k % 13 == 0) {
                printiterationcess_(e, &best, &ev, &t, &zero, &one);
                snprintf(row, sizeof row, "%.20lf,%.20lf,%ld,%d,%d\n", t, best, ev, 0, 1);
                expect(row);
            } else {
                printiterationcess_(e, &best, &ev, &t, &zero, &zero);
            }
        }
        got = slurp(path);
        CHECK(got != NULL && strcmp(got, g_exp) == 0, "an MPI worker's CSV (printiterationcess_, local-search "
              "and migration rows) is byte for byte what the format strings make");
        free(got);
        CHECK(g_opens[1] == 1, "an MPI worker's 2000 iterations opened its CSV %ld times (once)", g_opens[1]);
    }

    /* 4. a path that cannot be opened: the saCeSS master (par 1, master 1, idp 0) keeps
          the run directory itself in output_graph */
    {
        experiment_total *e = new_exp(d4);
        double best = 50.0, t = 0.0;
        long ev = 1;
        int par = 1, idp = 0, master = 1, k, zero = 0;
        snprintf(g_watch[2], sizeof g_watch[2], "%s", d4);
        g_opens[2] = 0;
        initprintfile_(e, &best, &par, &idp, &t, &ev, &master);
        for (k = 1; k <= 500; k++) {
            best *= 0.9; t += 0.01;
            printiterationcess_(e, &best, &ev, &t, &zero, &zero);
        }
        CHECK(g_opens[2] <= 1, "the master's run directory, which cannot be opened as a file, was tried %ld "
              "times over 500 iterations (once at most)", g_opens[2]);
    }

    printf("%s: test_convergence_csv: %d checks, %d failed\n", failures ? "FAIL" : "ok  ", checks, failures);
    return failures ? 1 : 0;
}
