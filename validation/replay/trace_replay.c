/*
 * trace_replay.c -- drives an output.c from a trace written by trace_record.c.
 *
 *   replay_<version>_<seq|mpi> <trace prefix> <replay root>
 *
 * Built by build_replayers.sh against src/output/output.c (REPLAY_HEAD) and
 * against the May-2026 layer vendored in baseline_b2/ (REPLAY_B2), each in a
 * sequential and an MPI flavour; the MPI one runs under mpirun with as many
 * ranks as the trace has, rank r reading <prefix>.rank<r>, so the collectives
 * of updateresultsess_ and plot() meet exactly as they did in the run.
 *
 * It owns an experiment_total of its version's layout and a result_solver;
 * the C records of the trace set the fields other code owned in the run, the
 * K records call the entry points with the recorded inputs, and everything the
 * output layer does to its own fields happens here again, from scratch. Paths
 * recorded under the run's root are moved under <replay root>. The output
 * layer's few calls into other modules are stubbed below with the values the
 * run had (the budget counters come back as V records) or with the library's
 * own definitions (the MPI gathers, and for the May-2026 layer alone
 * converttonormal_, which natural coordinates removed from head together with
 * its one caller in output.c); sleep() is a no-op.
 *
 * Next to the root it writes <root>.stdout.rank<r>, .stderr.rank<r> and
 * .notes.rank<r>; a note is anything the replay could not do as recorded.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <unistd.h>
#include <sys/stat.h>
#include <structure_paralleltestbed.h>
#ifdef REPLAY_B2
#include <configuration.h>      /* EPSILON_LOG, for the May-2026 converttonormal_ */
#endif
/* configuration.h also defines a macro named e (expl(1.0)); here e is what
   the library's own callers call it, an experiment pointer. */
#undef e
#ifdef MPI2
#include <mpi.h>
#endif
#include "trace_codec.h"

#if !defined(REPLAY_HEAD) && !defined(REPLAY_B2)
#error "define REPLAY_HEAD or REPLAY_B2"
#endif

/* ---- the entry points, with the signatures the methods call them with ---- */
void init_message(int, experiment_total *, int);
void bechmark_message(experiment_total *, const char *);
void printtranslationmassage();
void printsolution_(void *, double *, double *);
void printresults_end(experiment_total *, result_solver);
void plot(experiment_total *);
void graphs_message(experiment_total *);
void initoutputvars_(void *);
void initprintfile_(void *, double *, int *, int *, double *, long *, int *);
void printiteration_(void *, int *, double *, long *, double *);
void printiterationcess_(void *, double *, long *, double *, int *, int *);
void printiterationcesslog_(void *, double *, long *, double *, int *);
void printgant_(void *, double *, int *);
void printganthyper_(void *, double *, int *);
void printpercentage_(void *, double *, double *, double *);
void printcheckvtr_(void *, double *, long *, double *, double *);
void printinititeration_(void *, int *, double *);
void printenditeration_(void *);
void printrefset_(void *, double *, int *, double *, int *, int *);
void printcooperative_(void *, int *, int *, double *, int *);
#ifdef MPI2
void printmasterocurrencesend_(void *, int *, int *, int *, int *, int *, double *);
#endif
void printresults_(void *, double *, long *, double *, double *, double *);
void updateresultsess_(void *, void *, double *, long *, double *, double *, double *, double *);
void printcombine_(void *, int *, double *);
void printadaptation_(void *, double *, int *, int *, double *, int *, int *, int *, double *, double *);
void printadaptationmaster_(void *, int *, int *, double *, int *, int *, int *, int *, double *, int *, int *, double *, double *, int *);
void printadaptationscores_(void *, double *, int *);
void printadaptationslave_(void *, int *, int *, long *, double *);
void printdesadaptationmaster_(void *, int *, int *, double *, int *, int *, double *, int *, int *, double *, double *, int *);
void printcomparenewsolutionmasterlog_(void *, double *, double *, double *, double *, double *);
void printcomparenewsolutionslavelog_(void *, double *, double *, double *, double *, double *);
void printfinalsendslavelog_(void *, double *, double *);
void printputmasterendlog_(void *, double *, double *, double *, int *);
void printreceivedslave_(void *, double *, double *);
void printrecvmasterlog_(void *, double *, double *, double *, int *);
void printreplaceslavelog_(void *, double *, double *, int *);
void printreturnselectsolution_(void *, double *, double *, double *, int *);
void printreceptioncompare_(void *, double *, double *, double *, double *, double *);
void printdiscardreceivedslave_(void *, double *, double *, double *);
void printdescartsolution_(void *, double *, int *);
void printlocalsolverinsert_(void *, double *, double *, int *, int *, double *, double *);
void printlsinitlog_(void *, double *);
void printlsendlog_(void *, double *, double *, long *);
void printstatemaster_(double *, double *);
void printverboselocaloutput_(void *, int *, double *, double *, int *);
void printverboselocaloutput2_(void *, double *, int *);
void improvelocalsolver_(void *, double *, double *);
#ifdef REPLAY_HEAD
void suite_run_header(const char *, int, int, int, double, double, double);
void output_skipped_reset(void);
void noevaluablepointabort_(void *);   /* exits: 48, or MPI_Abort */
void printcoshadeadapt_(void *, int *, int *, int *, int *, int *, int *, int *, int *, double *);
void printcoshadesettings_(void *, int *, double *, int *, double *);
void printcoshadereception_(void *, int *, int *, int *, int *);
void printshadenp0_(void *, int *);
#endif

static experiment_total *E;
static result_solver R;
static char *ROOT_REC = NULL, *ROOT_REP = NULL;
static FILE *NOTES = NULL;
static FILE *g_in = NULL;
static char *g_pending = NULL;
static tc_cur g_cur;
static int g_rank = 0;
static long c_numversion = -1;
static char *c_algorithm = NULL, *c_version = NULL, *c_topology = NULL;

static void note(const char *kind, const char *what)
{
    if (NOTES != NULL) fprintf(NOTES, "%s %s\n", kind, what ? what : "");
}

static void mkdirs(const char *dir)
{
    char buf[2048], *p;
    snprintf(buf, sizeof buf, "%s", dir);
    for (p = buf + 1; *p != '\0'; ++p)
        if (*p == '/') { *p = '\0'; mkdir(buf, 0777); *p = '/'; }
    mkdir(buf, 0777);
}

/* malloc'd: a recorded path moved under the replay root */
static char *map_path(const char *p)
{
    size_t n;
    char *out;
    if (p == NULL) return NULL;
    if (ROOT_REC != NULL && strncmp(p, ROOT_REC, (n = strlen(ROOT_REC))) == 0) {
        out = (char *) malloc(strlen(ROOT_REP) + strlen(p + n) + 1);
        strcpy(out, ROOT_REP);
        strcat(out, p + n);
        return out;
    }
    note("UNMAPPED", p);
    return strdup(p);
}

/* a heap path field of experiment_total: NULL frees it, a string replaces it
   in a 1024-byte buffer (the size HEAD allocates; B2 allocated less) */
static void set_heap_path(char **field)
{
    char *v = tc_get_s(&g_cur), *m;
    free(*field);
    *field = NULL;
    if (v != NULL) {
        m = map_path(v);
        *field = (char *) calloc(1024, 1);
        snprintf(*field, 1024, "%s", m);
        free(m);
        free(v);
    }
}

static void exp_setup(void)
{
    E = (experiment_total *) calloc(1, sizeof(experiment_total));
    E->output = (output_struct *) calloc(1, sizeof(output_struct));
    E->ls = (local_solver *) calloc(1, sizeof(local_solver));
    E->methodScatterSearch = (experiment_method_ScatterSearch *) calloc(1, sizeof(experiment_method_ScatterSearch));
    E->methodScatterSearch->loptions = (local_options *) calloc(1, sizeof(local_options));
    E->test.output_graph = (char *) calloc(1000, 1);
    E->test.bench.type = strdup("");
#ifdef MPI2
    E->execution.topology.comunicator = MPI_COMM_WORLD;
#endif
}

static void result_init(long dim)
{
    free(R.bestx_value);
    memset(&R, 0, sizeof R);
    R.best_value = DBL_MAX;
    R.bestx_value = (double *) calloc((size_t) (dim > 0 ? dim : 1), sizeof(double));
}

#define KEY(k) (strcmp(key, (k)) == 0)
static void apply_ctx(const char *key)
{
    if (KEY("test.output")) E->test.output = (int) tc_get_l(&g_cur);
    else if (KEY("test.verbose")) E->test.verbose = (int) tc_get_l(&g_cur);
    else if (KEY("test._log")) E->test._log = (int) tc_get_l(&g_cur);
    else if (KEY("test.VTR")) E->test.VTR = tc_get_d(&g_cur);
    else if (KEY("test.VTR_default")) E->test.VTR_default = tc_get_d(&g_cur);
    else if (KEY("test.max_eval")) E->test.max_eval = tc_get_d(&g_cur);
    else if (KEY("test.maxtime")) E->test.maxtime = tc_get_d(&g_cur);
    else if (KEY("test.local_search")) E->test.local_search = (int) tc_get_l(&g_cur);
    else if (KEY("test.jfprint")) E->test.jfprint = (int) tc_get_l(&g_cur);
    else if (KEY("test.output_stop")) E->test.output_stop = (int) tc_get_l(&g_cur);
    else if (KEY("test.bench.dim")) E->test.bench.dim = (int) tc_get_l(&g_cur);
    else if (KEY("test.bench.current_bench")) E->test.bench.current_bench = (int) tc_get_l(&g_cur);
#ifdef REPLAY_B2
    else if (KEY("test.bench.translation")) E->test.bench.translation = (int) tc_get_l(&g_cur);
#else
    /* natural coordinates removed the field from head's struct; neither
       output.c reads it, so the value is consumed and dropped */
    else if (KEY("test.bench.translation")) (void) tc_get_l(&g_cur);
#endif
    else if (KEY("test.bench.type")) {
        char *v = tc_get_s(&g_cur);
        free((void *) E->test.bench.type);
        E->test.bench.type = v ? v : strdup("");
    }
    else if (KEY("test.output_path")) {
        char *v = tc_get_s(&g_cur);
        if (ROOT_REC == NULL && v != NULL) ROOT_REC = strdup(v);
        free(E->test.output_path);
        E->test.output_path = map_path(v);
        free(v);
    }
    else if (KEY("test.output_graph")) {
        char *v = tc_get_s(&g_cur), *m = map_path(v);
        E->test.output_graph[0] = '\0';
        if (m != NULL) {
            snprintf(E->test.output_graph, 1000, "%s", m);
            mkdirs(m);       /* main_file.c made it in the run: ensure_output_dir */
        }
        free(m);
        free(v);
    }
    else if (KEY("test.log_output")) set_heap_path(&E->test.log_output);
    else if (KEY("test.output_gant_log")) set_heap_path(&E->test.output_gant_log);
    else if (KEY("test.hyper_log")) set_heap_path(&E->test.hyper_log);
    else if (KEY("test.log_percentage")) set_heap_path(&E->test.log_percentage);
    else if (KEY("test.result_output")) set_heap_path(&E->test.result_output);
    else if (KEY("execution.idp")) E->execution.idp = (int) tc_get_l(&g_cur);
    else if (KEY("execution.NPROC")) E->execution.NPROC = (int) tc_get_l(&g_cur);
    else if (KEY("execution.initpath")) E->execution.initpath = (int) tc_get_l(&g_cur);
    else if (KEY("execution.failevals")) E->execution.failevals = tc_get_l(&g_cur);
    else if (KEY("ls.state_ls")) E->ls->state_ls = (int) tc_get_l(&g_cur);
    else if (KEY("ls.total_local")) E->ls->total_local = tc_get_d(&g_cur);
    else if (KEY("ls.sucess_local")) E->ls->sucess_local = tc_get_d(&g_cur);
    else if (KEY("ls.num_ls")) E->ls->num_ls = (int) tc_get_l(&g_cur);
    else if (KEY("ls.sucess_interval")) E->ls->sucess_interval = (int) tc_get_l(&g_cur);
    else if (KEY("output.st1")) E->output->st1 = tc_get_d(&g_cur);
    else if (KEY("output.st2")) E->output->st2 = tc_get_d(&g_cur);
    else if (KEY("output.st3")) E->output->st3 = tc_get_d(&g_cur);
    else if (KEY("output.point1")) E->output->point1 = tc_get_d(&g_cur);
    else if (KEY("output.point_counter")) E->output->point_counter = (int) tc_get_l(&g_cur);
    else if (KEY("output.oldbest")) E->output->oldbest = tc_get_d(&g_cur);
    else if (KEY("method.has_de")) {
        long v = tc_get_l(&g_cur);
        if (v && E->methodDE == NULL) E->methodDE = (experiment_method_DE *) calloc(1, sizeof(experiment_method_DE));
        if (!v && E->methodDE != NULL) { free(E->methodDE); E->methodDE = NULL; }
    }
    else if (KEY("method.essversion")) {
        free(E->methodScatterSearch->eSSversion);
        E->methodScatterSearch->eSSversion = tc_get_s(&g_cur);
    }
    else if (KEY("method.ls_solver")) {
        free(E->methodScatterSearch->loptions->solver);
        E->methodScatterSearch->loptions->solver = tc_get_s(&g_cur);
    }
    else if (KEY("name.numversion")) c_numversion = tc_get_l(&g_cur);
    else if (KEY("name.algorithm")) { free(c_algorithm); c_algorithm = tc_get_s(&g_cur); }
    else if (KEY("name.version")) { free(c_version); c_version = tc_get_s(&g_cur); }
    else if (KEY("name.topology")) { free(c_topology); c_topology = tc_get_s(&g_cur); }
#ifdef REPLAY_HEAD
    else if (KEY("test.detail_output")) E->test.detail_output = (int) tc_get_l(&g_cur);
    else if (KEY("test.n_run")) E->test.n_run = (int) tc_get_l(&g_cur);
    else if (KEY("test.no_logfile")) E->test.no_logfile = (int) tc_get_l(&g_cur);
    else if (KEY("test.hdf5_output")) E->test.hdf5_output = (int) tc_get_l(&g_cur);
    else if (KEY("test.json_output")) E->test.json_output = (int) tc_get_l(&g_cur);
#else
    /* fields the May-2026 struct does not have: the switches came later */
    else if (KEY("test.detail_output") || KEY("test.n_run") || KEY("test.hdf5_output") || KEY("test.json_output"))
        (void) tc_get_l(&g_cur);
    else if (KEY("test.no_logfile")) { if (tc_get_l(&g_cur)) note("IGNORED", "test.no_logfile=1"); }
#endif
    else note("UNKNOWN-KEY", key);
}

/* ---- the next record, or the one a V stub read ahead and did not want --- */
static char *next_record(char **buf, size_t *cap)
{
    if (g_pending != NULL) {
        free(*buf);
        *buf = g_pending;
        *cap = strlen(g_pending) + 1;
        g_pending = NULL;
        return *buf;
    }
    if (getline(buf, cap, g_in) < 0) return NULL;
    return *buf;
}

static long pop_v(const char *want)
{
    static char *vb = NULL;
    static size_t vc = 0;
    tc_cur c;
    char *copy, *k, *n;
    if (g_pending != NULL || getline(&vb, &vc, g_in) < 0) { note("MISSING-V", want); return 0; }
    copy = strdup(vb);
    c.p = vb;
    c.bad = 0;
    k = tc_tok(&c);
    n = tc_tok(&c);
    if (k != NULL && n != NULL && strcmp(k, "V") == 0 && strcmp(n, want) == 0) {
        free(copy);
        return tc_get_l(&c);
    }
    g_pending = copy;
    note("MISSING-V", want);
    return 0;
}

/* ---- what output.c needs from the rest of the library ------------------- */
int getnumversion(experiment_total *e) { (void) e; return (int) c_numversion; }
const char *getname(experiment_total *e) { (void) e; return c_algorithm ? c_algorithm : "algorithm"; }
const char *getversioness(int i) { (void) i; return c_version; }
const char *gettopologyess(int i) { (void) i; return c_topology; }
const char *getlsess(experiment_total *e) { return e->methodScatterSearch->loptions->solver; }
#ifdef REPLAY_B2
/* the May-2026 print_end_file_ maps a DE point out of the log box with it */
void converttonormal_(double *v, int *D)
{
    int i;
    for (i = 0; i < *D; i++) v[i] = (v[i] == EPSILON_LOG) ? 0.0 : exp(v[i]);
}
#endif
unsigned int sleep(unsigned int s) { (void) s; return 0; }
#ifdef MPI2
void cooperativegathertelement_(void *e, double *v, int *n, double *m)
{ (void) e; MPI_Gather(v, *n, MPI_DOUBLE, m, *n, MPI_DOUBLE, 0, MPI_COMM_WORLD); }
void cooperativegathertelementint_(void *e, int *v, int *n, int *m)
{ (void) e; MPI_Gather(v, *n, MPI_INT, m, *n, MPI_INT, 0, MPI_COMM_WORLD); }
#endif
#ifdef REPLAY_HEAD
int hpcopt_evaluation_failed(double v) { return (v != v) || (fabs(v) >= DBL_MAX); }
long ls_budget_skipped_count(void) { return pop_v("ls_budget_skipped_count"); }
int ls_budget_search_ran(void) { return (int) pop_v("ls_budget_search_ran"); }
void savehdf5point_(void *e, double *fx, double *x, int *n, long *ne, double *t)
{ (void) e; (void) fx; (void) x; (void) n; (void) ne; (void) t; }
void coshaderecordsettings_(void *e, int *it, double *t, int *br, double *b)
{ (void) e; (void) it; (void) t; (void) br; (void) b; }
void coshaderecordreception_(void *e, int *l, int *w, int *d, int *s)
{ (void) e; (void) l; (void) w; (void) d; (void) s; }
#endif

static void note_result(const char *field, double rec, double rep)
{
    char buf[256];
    if (memcmp(&rec, &rep, sizeof rec) != 0) {
        snprintf(buf, sizeof buf, "%s %a %a", field, rec, rep);
        note("RESULT-DIFF", buf);
    }
}

#define IS(n) (strcmp(name, (n)) == 0)
#define RL()  tc_get_l(&g_cur)
#define RD()  tc_get_d(&g_cur)
#define RI()  ((int) tc_get_l(&g_cur))

static void dispatch(const char *name)
{
    if (IS("init_message")) { int np = RI(), nt = RI(); init_message(np, E, nt); }
    else if (IS("bechmark_message")) { char *s = tc_get_s(&g_cur); bechmark_message(E, s ? s : ""); free(s); }
    else if (IS("printtranslationmassage")) printtranslationmassage();
    else if (IS("printsolution_")) {
        long n, i;
        double *x = tc_get_da(&g_cur, &n), f = RD();
        for (i = 0; i < n && x != NULL; ++i) note_result("bestx", x[i], R.bestx_value[i]);
        note_result("best_value", f, R.best_value);
        printsolution_(E, R.bestx_value, &R.best_value);
        free(x);
    }
    else if (IS("printresults_end")) {
        long ev = RL();
        double tv = RD(), vt = RD(), it = RD(), bv = RD(), tt = RD();
        note_result("eval_value", (double) ev, (double) R.eval_value);
        note_result("time_value", tv, R.time_value);
        note_result("time_vtr_value", vt, R.time_vtr_value);
        note_result("iterations_value", it, R.iterations_value);
        note_result("best_value", bv, R.best_value);
        (void) tt;          /* settotaltime_ is method code: not the output layer's */
        printresults_end(E, R);
    }
    else if (IS("plot")) plot(E);
    else if (IS("graphs_message")) graphs_message(E);
    else if (IS("initoutputvars_")) initoutputvars_(E);
    else if (IS("initprintfile_")) {
        double b = RD(); int par = RI(), idp = RI(); double t = RD(); long ev = RL(); int ms = RI();
        initprintfile_(E, &b, &par, &idp, &t, &ev, &ms);
    }
    else if (IS("printiteration_")) { int k = RI(); double b = RD(); long ev = RL(); double t = RD(); printiteration_(E, &k, &b, &ev, &t); }
    else if (IS("printiterationcess_")) {
        double b = RD(); long ev = RL(); double t = RD(); int lo = RI(), mi = RI();
        printiterationcess_(E, &b, &ev, &t, &lo, &mi);
    }
    else if (IS("printiterationcesslog_")) { double b = RD(); long ev = RL(); double t = RD(); int it = RI(); printiterationcesslog_(E, &b, &ev, &t, &it); }
    else if (IS("printgant_")) { double t = RD(); int c = RI(); printgant_(E, &t, &c); }
    else if (IS("printganthyper_")) { double t = RD(); int c = RI(); printganthyper_(E, &t, &c); }
    else if (IS("printpercentage_")) { double t = RD(), v = RD(), p = RD(); printpercentage_(E, &t, &v, &p); }
    else if (IS("printcheckvtr_")) { double b = RD(); long ev = RL(); double t = RD(), vtr = RD(); printcheckvtr_(E, &b, &ev, &t, &vtr); }
    else if (IS("printinititeration_")) { int it = RI(); double t = RD(); printinititeration_(E, &it, &t); }
    else if (IS("printenditeration_")) printenditeration_(E);
    else if (IS("printrefset_")) {
        long n, m;
        double *rs = tc_get_da(&g_cur, &n), t = RD();
        int it = RI(), *ix = tc_get_ia(&g_cur, &m), sz = (int) n;
        printrefset_(E, rs, &sz, &t, &it, ix);
        free(rs); free(ix);
    }
    else if (IS("printcooperative_")) {
        long n;
        int *co = tc_get_ia(&g_cur, &n); double t = RD(); int it = RI(), sz = (int) n;
        printcooperative_(E, co, &sz, &t, &it);
        free(co);
    }
#ifdef MPI2
    else if (IS("printmasterocurrencesend_")) {
        long n;
        int *v = tc_get_ia(&g_cur, &n), ms = RI(), dr = RI(), n2 = RI(), sz = (int) n; double bal = RD();
        printmasterocurrencesend_(E, v, &sz, &ms, &dr, &n2, &bal);
        free(v);
    }
#endif
    else if (IS("printresults_")) { double fx = RD(); long ev = RL(); double tt = RD(), tv = RD(), it = RD(); printresults_(E, &fx, &ev, &tt, &tv, &it); }
    else if (IS("updateresultsess_")) {
        long n;
        double tt = RD(); long ev = RL(); double fx = RD();
        double *x = tc_get_da(&g_cur, &n), ti = RD(), tv = RD();
        updateresultsess_(E, &R, &tt, &ev, &fx, x, &ti, &tv);
        free(x);
    }
    else if (IS("printcombine_")) { int o = RI(); double t = RD(); printcombine_(E, &o, &t); }
    else if (IS("printadaptation_")) {
        double bal = RD(); int dim = RI(), cnt = RI(); double t = RD(); int gs = RI(), mt = RI(), sd = RI(); double f = RD(), cr = RD();
        printadaptation_(E, &bal, &dim, &cnt, &t, &gs, &mt, &sd, &f, &cr);
    }
    else if (IS("printadaptationmaster_")) {
        int o = RI(), d = RI(); double bal = RD(); int dim = RI(), cnt = RI(), acc = RI(), ad = RI(); double t = RD();
        int gs = RI(), sd = RI(); double f = RD(), cr = RD(); int mt = RI();
        printadaptationmaster_(E, &o, &d, &bal, &dim, &cnt, &acc, &ad, &t, &gs, &sd, &f, &cr, &mt);
    }
    else if (IS("printadaptationscores_")) { long n; double *sc = tc_get_da(&g_cur, &n); int np = (int) n; printadaptationscores_(E, sc, &np); free(sc); }
    else if (IS("printadaptationslave_")) { int r = RI(), s = RI(); long de = RL(); double t = RD(); printadaptationslave_(E, &r, &s, &de, &t); }
    else if (IS("printdesadaptationmaster_")) {
        int o = RI(), d = RI(); double bal = RD(); int dim = RI(), cnt = RI(); double t = RD();
        int gs = RI(), sd = RI(); double f = RD(), cr = RD(); int mt = RI();
        printdesadaptationmaster_(E, &o, &d, &bal, &dim, &cnt, &t, &gs, &sd, &f, &cr, &mt);
    }
    else if (IS("printcomparenewsolutionmasterlog_")) { double a = RD(), b = RD(), c = RD(), t = RD(), m = RD(); printcomparenewsolutionmasterlog_(E, &a, &b, &c, &t, &m); }
    else if (IS("printcomparenewsolutionslavelog_")) { double a = RD(), b = RD(), c = RD(), t = RD(), th = RD(); printcomparenewsolutionslavelog_(E, &a, &b, &c, &t, &th); }
    else if (IS("printfinalsendslavelog_")) { double a = RD(), t = RD(); printfinalsendslavelog_(E, &a, &t); }
    else if (IS("printputmasterendlog_")) { double t1 = RD(), t2 = RD(), v = RD(); int id = RI(); printputmasterendlog_(E, &t1, &t2, &v, &id); }
    else if (IS("printreceivedslave_")) { double f = RD(), t = RD(); printreceivedslave_(E, &f, &t); }
    else if (IS("printrecvmasterlog_")) { double f = RD(), o = RD(), t = RD(); int id = RI(); printrecvmasterlog_(E, &f, &o, &t, &id); }
    else if (IS("printreplaceslavelog_")) { double f = RD(), t = RD(); int p = RI(); printreplaceslavelog_(E, &f, &t, &p); }
    else if (IS("printreturnselectsolution_")) { double f = RD(), o = RD(), t = RD(); int id = RI(); printreturnselectsolution_(E, &f, &o, &t, &id); }
    else if (IS("printreceptioncompare_")) { double a = RD(), b = RD(), c = RD(), t = RD(), m = RD(); printreceptioncompare_(E, &a, &b, &c, &t, &m); }
    else if (IS("printdiscardreceivedslave_")) { double f = RD(), t = RD(), b = RD(); printdiscardreceivedslave_(E, &f, &t, &b); }
    else if (IS("printdescartsolution_")) { double f = RD(); int id = RI(); printdescartsolution_(E, &f, &id); }
    else if (IS("printlocalsolverinsert_")) {
        /* the tabu list is not written by any version (its loop is commented out), so it is not recorded */
        double v = RD(); int n = RI(), ex = RI(); double c1 = RD(), c2 = RD();
        printlocalsolverinsert_(E, &v, NULL, &n, &ex, &c1, &c2);
    }
    else if (IS("printlsinitlog_")) { double b = RD(); printlsinitlog_(E, &b); }
    else if (IS("printlsendlog_")) { double b = RD(), t = RD(); long ev = RL(); printlsendlog_(E, &b, &t, &ev); }
    else if (IS("printstatemaster_")) { double b = RD(), t = RD(); printstatemaster_(&b, &t); }
    else if (IS("printverboselocaloutput_")) { int D = RI(); double f = RD(); int id = RI(); printverboselocaloutput_(E, &D, NULL, &f, &id); }
    else if (IS("printverboselocaloutput2_")) { double f = RD(); int id = RI(); printverboselocaloutput2_(E, &f, &id); }
    else if (IS("improvelocalsolver_")) { double f = RD(), fo = RD(); improvelocalsolver_(E, &f, &fo); }
#ifdef REPLAY_HEAD
    else if (IS("suite_run_header")) {
        char *fam = tc_get_s(&g_cur); int fn = RI(), run = RI(), nr = RI(); double v = RD(), me = RD(), mt = RD();
        suite_run_header(fam, fn, run, nr, v, me, mt);
        free(fam);
    }
    else if (IS("output_skipped_reset")) output_skipped_reset();
    else if (IS("noevaluablepointabort_")) noevaluablepointabort_(E);   /* ends the replay, as it ended the run */
    else if (IS("printcoshadeadapt_")) {
        int rq = RI(), sr = RI(), ac = RI(), acc = RI(), cf = RI(), pf = RI(), sa = RI(), sb = RI(); double t = RD();
        printcoshadeadapt_(E, &rq, &sr, &ac, &acc, &cf, &pf, &sa, &sb, &t);
    }
    else if (IS("printcoshadesettings_")) {
        long n;
        int it = RI(); double t = RD(); int br = RI(); double *b = tc_get_da(&g_cur, &n);
        printcoshadesettings_(E, &it, &t, &br, b);
        free(b);
    }
    else if (IS("printcoshadereception_")) { int l = RI(), w = RI(), d = RI(), s = RI(); printcoshadereception_(E, &l, &w, &d, &s); }
    else if (IS("printshadenp0_")) { int n = RI(); printshadenp0_(E, &n); }
#else
    /* functions the May-2026 layer does not have */
    else if (IS("suite_run_header") || IS("output_skipped_reset") || IS("noevaluablepointabort_") ||
             IS("printcoshadeadapt_") ||
             IS("printcoshadesettings_") || IS("printcoshadereception_") ||
             IS("printshadenp0_"))
        note("ABSENT", name);
#endif
    else note("UNKNOWN-CALL", name);
}

int main(int argc, char **argv)
{
    char path[2048], *line = NULL, *kind, *name;
    size_t cap = 0;
#ifdef MPI2
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &g_rank);
#endif
    if (argc < 3) { fprintf(stderr, "usage: %s <trace prefix> <replay root>\n", argv[0]); return 2; }
    ROOT_REP = strdup(argv[2]);
#ifdef REPLAY_B2
    /* The May-2026 initprintfile_ keeps the percentage, gantt and hyper paths
       in adjacent 100-byte buffers (baseline_b2/output.c:252-264): a root
       longer than 78 characters overflows them -- on 2026-10-17 that turned a
       gantt path into "id0.csv" in the working directory. Short relative roots
       (run from the replay base) keep the replay inside what b2 could write. */
    if (strlen(ROOT_REP) > 60) {
        fprintf(stderr, "replay_b2: root of %zu characters; the May-2026 layer's 100-byte path buffers "
                "need at most 60 here: run from the replay base with a relative root\n", strlen(ROOT_REP));
        return 2;
    }
#endif
    mkdirs(ROOT_REP);
    snprintf(path, sizeof path, "%s.rank%d", argv[1], g_rank);
    g_in = fopen(path, "r");
    if (g_in == NULL) { fprintf(stderr, "replay: cannot read %s\n", path); return 2; }
    snprintf(path, sizeof path, "%s.notes.rank%d", ROOT_REP, g_rank);
    NOTES = fopen(path, "w");
    snprintf(path, sizeof path, "%s.stdout.rank%d", ROOT_REP, g_rank);
    if (freopen(path, "w", stdout) == NULL) return 2;
    snprintf(path, sizeof path, "%s.stderr.rank%d", ROOT_REP, g_rank);
    if (freopen(path, "w", stderr) == NULL) return 2;
    exp_setup();
    result_init(1);
    while (next_record(&line, &cap) != NULL) {
        g_cur.p = line;
        g_cur.bad = 0;
        kind = tc_tok(&g_cur);
        if (kind == NULL) continue;
        if (strcmp(kind, "H") == 0) {
            char *root;
            (void) tc_tok(&g_cur); (void) tc_get_l(&g_cur); (void) tc_get_l(&g_cur);
            root = tc_get_s(&g_cur);
            if (root != NULL) { free(ROOT_REC); ROOT_REC = root; }
        }
        else if (strcmp(kind, "C") == 0) { name = tc_tok(&g_cur); if (name) apply_ctx(name); }
        else if (strcmp(kind, "K") == 0) { name = tc_tok(&g_cur); if (name) dispatch(name); }
        else if (strcmp(kind, "V") == 0) { name = tc_tok(&g_cur); note("UNCONSUMED-V", name); }
        else if (strcmp(kind, "M") == 0) {
            name = tc_tok(&g_cur);
            if (name != NULL && strcmp(name, "init_result_data") == 0) result_init(tc_get_l(&g_cur));
        }
        if (g_cur.bad) note("PARSE", kind);
        fflush(stdout);
    }
    fflush(stdout);
    fflush(stderr);
    if (NOTES != NULL) fclose(NOTES);
#ifdef MPI2
    MPI_Barrier(MPI_COMM_WORLD);
    MPI_Finalize();
#endif
    return 0;
}
