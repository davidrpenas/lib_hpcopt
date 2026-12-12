/*
 * trace_record.c -- records every call a run makes into its output layer.
 *
 * NOT part of the library. build_recorder.sh links it into a SEPARATE binary,
 * with -Wl,--wrap=<name> for every __wrap_<name> below: each call a method or
 * main_file.c makes into src/output/output.c lands here first, is written to
 * $HPCOPT_OUTPUT_TRACE.rank<N>, and goes on unchanged to __real_<name>.
 * Calls output.c makes to itself never leave the object file and are not
 * seen -- which keeps the trace at the level the replay drives: the entry
 * points, with the inputs they were given.
 *
 * Only the outermost call is recorded (g_depth): HEAD's printiteration_ calls
 * savehdf5point_, which is not wrapped, and printcoshadeadapt_ calls
 * printganthyper_ inside the same object; a nested wrapped call would be a
 * second replay of the same output.
 *
 * CONTEXT. The output layer reads some forty fields of experiment_total that
 * other code owns: failevals, the per-run path resets of main_file.c, the
 * latches chargeuseroptions_ clears at the start of a solve, the method name.
 * Before each recorded call those fields are compared with a shadow copy, and
 * every one that changed since the previous call -- changed OUTSIDE the output
 * layer -- is written as a C record. After the call the shadow is refreshed
 * silently: what the output layer did to its own fields is never replayed; the
 * replay recomputes it, and that is the comparison.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <structure_paralleltestbed.h>
#include <sampling_space.h>     /* hpcopt_sampling_any_shift, header-only */
#ifdef MPI2
#include <mpi.h>
#endif
#include "trace_codec.h"

static FILE *g_tr = NULL;
static int g_open_failed = 0;
static int g_depth = 0;
static experiment_total *g_exp = NULL;

/* ---- the shadow of the context fields ----------------------------------- */
#define NSLOT 64
typedef struct { int set; long i; double d; char *s; int null; } slot_t;
static slot_t g_slot[NSLOT];
static int g_emit;
static int g_k;

static void sl_i(const char *key, long v)
{
    slot_t *s = &g_slot[g_k++];
    if (!s->set || s->i != v) {
        if (g_emit) { fprintf(g_tr, "C %s", key); tc_put_l(g_tr, v); fputc('\n', g_tr); }
        s->set = 1;
        s->i = v;
    }
}

static void sl_d(const char *key, double v)
{
    slot_t *s = &g_slot[g_k++];
    if (!s->set || memcmp(&s->d, &v, sizeof v) != 0) {
        if (g_emit) { fprintf(g_tr, "C %s", key); tc_put_d(g_tr, v); fputc('\n', g_tr); }
        s->set = 1;
        s->d = v;
    }
}

static void sl_s(const char *key, const char *v)
{
    slot_t *s = &g_slot[g_k++];
    int same = s->set && ((v == NULL && s->null) || (v != NULL && !s->null && strcmp(s->s, v) == 0));
    if (!same) {
        if (g_emit) { fprintf(g_tr, "C %s", key); tc_put_s(g_tr, v); fputc('\n', g_tr); }
        free(s->s);
        s->s = (v != NULL) ? strdup(v) : NULL;
        s->null = (v == NULL);
        s->set = 1;
    }
}

static void ctx_pass(experiment_total *e, int emit)
{
    int v;
    if (e == NULL || g_tr == NULL) return;
    g_emit = emit;
    g_k = 0;
    sl_i("test.output", e->test.output);
    sl_i("test.detail_output", e->test.detail_output);
    sl_i("test.verbose", e->test.verbose);
    sl_i("test._log", e->test._log);
    sl_d("test.VTR", e->test.VTR);
    sl_d("test.VTR_default", e->test.VTR_default);
    sl_d("test.max_eval", e->test.max_eval);
    sl_d("test.maxtime", e->test.maxtime);
    sl_i("test.local_search", e->test.local_search);
    sl_i("test.n_run", e->test.n_run);
    sl_i("test.no_logfile", e->test.no_logfile);
    sl_i("test.hdf5_output", e->test.hdf5_output);
    sl_i("test.json_output", e->test.json_output);
    sl_i("test.jfprint", e->test.jfprint);
    sl_i("test.output_stop", e->test.output_stop);
    sl_i("test.bench.dim", e->test.bench.dim);
    sl_i("test.bench.current_bench", e->test.bench.current_bench);
    /* Natural coordinates removed bench.translation; the key stays, so the
       trace format and the committed traces do not change. Its value is now
       what results.h5/results.json call `translation`: 1 when some variable is
       shifted for sampling. Neither output.c reads it; the May-2026 replay
       keeps it in its own struct (trace_replay.c). */
    sl_i("test.bench.translation", hpcopt_sampling_any_shift(e->test.bench.sampling));
    sl_s("test.bench.type", e->test.bench.type);
    sl_s("test.output_path", e->test.output_path);
    sl_s("test.output_graph", e->test.output_graph);
    sl_s("test.log_output", e->test.log_output);
    sl_s("test.output_gant_log", e->test.output_gant_log);
    sl_s("test.hyper_log", e->test.hyper_log);
    sl_s("test.log_percentage", e->test.log_percentage);
    sl_s("test.result_output", e->test.result_output);
    sl_i("execution.idp", e->execution.idp);
    sl_i("execution.NPROC", e->execution.NPROC);
    sl_i("execution.initpath", e->execution.initpath);
    sl_i("execution.failevals", e->execution.failevals);
    if (e->ls != NULL) {
        sl_i("ls.state_ls", e->ls->state_ls);
        sl_d("ls.total_local", e->ls->total_local);
        sl_d("ls.sucess_local", e->ls->sucess_local);
        sl_i("ls.num_ls", e->ls->num_ls);
        sl_i("ls.sucess_interval", e->ls->sucess_interval);
    } else {
        g_k += 5;
    }
    if (e->output != NULL) {
        sl_d("output.st1", e->output->st1);
        sl_d("output.st2", e->output->st2);
        sl_d("output.st3", e->output->st3);
        sl_d("output.point1", e->output->point1);
        sl_i("output.point_counter", e->output->point_counter);
        sl_d("output.oldbest", e->output->oldbest);
    } else {
        g_k += 6;
    }
    sl_i("method.has_de", e->methodDE != NULL);
    sl_s("method.essversion", e->methodScatterSearch ? e->methodScatterSearch->eSSversion : NULL);
    sl_s("method.ls_solver", (e->methodScatterSearch && e->methodScatterSearch->loptions)
                             ? e->methodScatterSearch->loptions->solver : NULL);
    v = getnumversion(e);
    sl_i("name.numversion", v);
    sl_s("name.algorithm", getname(e));
    sl_s("name.version", (v >= 0 && v <= 8) ? getversioness(v) : NULL);
    sl_s("name.topology", (v >= 0 && v <= 8) ? gettopologyess(v) : NULL);
    if (emit) fflush(g_tr);
}

static void tr_open(void)
{
    const char *pre;
    char path[2048];
    int rank = 0, nproc = 1;
    if (g_tr != NULL || g_open_failed) return;
    pre = getenv("HPCOPT_OUTPUT_TRACE");
    if (pre == NULL || pre[0] == '\0') { g_open_failed = 1; return; }
#ifdef MPI2
    {
        int up = 0;
        MPI_Initialized(&up);
        if (up) { MPI_Comm_rank(MPI_COMM_WORLD, &rank); MPI_Comm_size(MPI_COMM_WORLD, &nproc); }
    }
#endif
    snprintf(path, sizeof(path), "%s.rank%d", pre, rank);
    g_tr = fopen(path, "w");
    if (g_tr == NULL) {
        g_open_failed = 1;
        fprintf(stderr, "trace_record: cannot write %s\n", path);
        return;
    }
    fputs("H " TRACE_FORMAT, g_tr);
    tc_put_l(g_tr, rank);
    tc_put_l(g_tr, nproc);
    tc_put_s(g_tr, g_exp ? g_exp->test.output_path : NULL);
    fputc('\n', g_tr);
}

static int tr_begin(void *e, const char *name)
{
    g_depth++;
    if (g_depth != 1) return 0;
    if (e != NULL) g_exp = (experiment_total *) e;
    tr_open();
    if (g_tr == NULL) return 0;
    ctx_pass(g_exp, 1);
    fprintf(g_tr, "K %s", name);
    return 1;
}

static void tr_finish(void) { fputc('\n', g_tr); fflush(g_tr); }

static void tr_after(void)
{
    if (g_depth == 1) ctx_pass(g_exp, 0);
    g_depth--;
}

static void tr_marker(void *e, const char *name, long a)
{
    if (g_depth != 0) return;
    if (e != NULL) g_exp = (experiment_total *) e;
    tr_open();
    if (g_tr == NULL) return;
    ctx_pass(g_exp, 1);
    fprintf(g_tr, "M %s", name);
    tc_put_l(g_tr, a);
    fputc('\n', g_tr);
    fflush(g_tr);
}

#define TR(E, NAME, ARGS) do { if (tr_begin((void *) (E), NAME)) { ARGS; tr_finish(); } } while (0)
#define PL(v)     tc_put_l(g_tr, (long) (v))
#define PD(v)     tc_put_d(g_tr, (double) (v))
#define PS(v)     tc_put_s(g_tr, (v))
#define PDA(a, n) tc_put_da(g_tr, (a), (long) (n))
#define PIA(a, n) tc_put_ia(g_tr, (a), (long) (n))
#define DIM(E)    (((experiment_total *) (E))->test.bench.dim)
#define NOARGS    (void) 0

/* ---- values the output layer reads from the budget guard ----------------- */
long __real_ls_budget_skipped_count(void);
long __wrap_ls_budget_skipped_count(void)
{
    long v = __real_ls_budget_skipped_count();
    if (g_depth > 0 && g_tr != NULL) { fputs("V ls_budget_skipped_count", g_tr); PL(v); fputc('\n', g_tr); fflush(g_tr); }
    return v;
}
int __real_ls_budget_search_ran(void);
int __wrap_ls_budget_search_ran(void)
{
    int v = __real_ls_budget_search_ran();
    if (g_depth > 0 && g_tr != NULL) { fputs("V ls_budget_search_ran", g_tr); PL(v); fputc('\n', g_tr); fflush(g_tr); }
    return v;
}

/* ---- the driver: main_file.c, setup_benchmarks_HPC.c, structure_paralleltestbed.c */
int __real_execute_Solver(experiment_total *, result_solver *, void *(*)(double *, void *));
int __wrap_execute_Solver(experiment_total *e, result_solver *r, void *(*fn)(double *, void *))
{
    int rc;
    tr_marker(e, "solve_begin", 0);
    rc = __real_execute_Solver(e, r, fn);
    tr_marker(e, "solve_end", rc);
    return rc;
}
void __real_init_result_data(result_solver *, int);
void __wrap_init_result_data(result_solver *r, int size)
{ tr_marker(NULL, "init_result_data", size); __real_init_result_data(r, size); }

void __real_init_message(int, experiment_total *, int);
void __wrap_init_message(int np, experiment_total *e, int nt)
{ TR(e, "init_message", PL(np); PL(nt)); __real_init_message(np, e, nt); tr_after(); }
void __real_bechmark_message(experiment_total *, const char *);
void __wrap_bechmark_message(experiment_total *e, const char *name)
{ TR(e, "bechmark_message", PS(name)); __real_bechmark_message(e, name); tr_after(); }
void __real_suite_run_header(const char *, int, int, int, double, double, double);
void __wrap_suite_run_header(const char *fam, int fn, int run, int nr, double vtr, double me, double mt)
{ TR(NULL, "suite_run_header", PS(fam); PL(fn); PL(run); PL(nr); PD(vtr); PD(me); PD(mt));
  __real_suite_run_header(fam, fn, run, nr, vtr, me, mt); tr_after(); }
void __real_printtranslationmassage(void);
void __wrap_printtranslationmassage(void)
{ TR(NULL, "printtranslationmassage", NOARGS); __real_printtranslationmassage(); tr_after(); }
void __real_printsolution_(void *, double *, double *);
void __wrap_printsolution_(void *e, double *x, double *f)
{ TR(e, "printsolution_", PDA(x, DIM(e)); PD(*f)); __real_printsolution_(e, x, f); tr_after(); }
void __real_printresults_end(experiment_total *, result_solver);
void __wrap_printresults_end(experiment_total *e, result_solver r)
{ TR(e, "printresults_end", PL(r.eval_value); PD(r.time_value); PD(r.time_vtr_value);
      PD(r.iterations_value); PD(r.best_value); PD(r.totaltime));
  __real_printresults_end(e, r); tr_after(); }
/* create_refset calls this when no point of the initial population could be
   evaluated (delta D20). It never returns -- exit(48), or MPI_Abort -- so the
   record is flushed before the call (tr_finish), its V record by the value
   wrapper above, and tr_after is never reached. */
void __real_noevaluablepointabort_(void *);
void __wrap_noevaluablepointabort_(void *e)
{ TR(e, "noevaluablepointabort_", NOARGS); __real_noevaluablepointabort_(e); tr_after(); }
void __real_plot(experiment_total *);
void __wrap_plot(experiment_total *e) { TR(e, "plot", NOARGS); __real_plot(e); tr_after(); }
void __real_graphs_message(experiment_total *);
void __wrap_graphs_message(experiment_total *e) { TR(e, "graphs_message", NOARGS); __real_graphs_message(e); tr_after(); }
void __real_output_skipped_reset(void);
void __wrap_output_skipped_reset(void)
{ TR(NULL, "output_skipped_reset", NOARGS); __real_output_skipped_reset(); tr_after(); }

/* ---- the methods (Fortran and C callers) --------------------------------- */
void __real_initoutputvars_(void *);
void __wrap_initoutputvars_(void *e) { TR(e, "initoutputvars_", NOARGS); __real_initoutputvars_(e); tr_after(); }
void __real_initprintfile_(void *, double *, int *, int *, double *, long *, int *);
void __wrap_initprintfile_(void *e, double *b, int *par, int *idp, double *t, long *ev, int *ms)
{ TR(e, "initprintfile_", PD(*b); PL(*par); PL(*idp); PD(*t); PL(*ev); PL(*ms));
  __real_initprintfile_(e, b, par, idp, t, ev, ms); tr_after(); }
void __real_printiteration_(void *, int *, double *, long *, double *);
void __wrap_printiteration_(void *e, int *k, double *b, long *ev, double *t)
{ TR(e, "printiteration_", PL(*k); PD(*b); PL(*ev); PD(*t)); __real_printiteration_(e, k, b, ev, t); tr_after(); }
void __real_printiterationcess_(void *, double *, long *, double *, int *, int *);
void __wrap_printiterationcess_(void *e, double *b, long *ev, double *t, int *lo, int *mi)
{ TR(e, "printiterationcess_", PD(*b); PL(*ev); PD(*t); PL(*lo); PL(*mi));
  __real_printiterationcess_(e, b, ev, t, lo, mi); tr_after(); }
void __real_printiterationcesslog_(void *, double *, long *, double *, int *);
void __wrap_printiterationcesslog_(void *e, double *b, long *ev, double *t, int *it)
{ TR(e, "printiterationcesslog_", PD(*b); PL(*ev); PD(*t); PL(*it));
  __real_printiterationcesslog_(e, b, ev, t, it); tr_after(); }
void __real_printgant_(void *, double *, int *);
void __wrap_printgant_(void *e, double *t, int *c) { TR(e, "printgant_", PD(*t); PL(*c)); __real_printgant_(e, t, c); tr_after(); }
void __real_printganthyper_(void *, double *, int *);
void __wrap_printganthyper_(void *e, double *t, int *c) { TR(e, "printganthyper_", PD(*t); PL(*c)); __real_printganthyper_(e, t, c); tr_after(); }
void __real_printpercentage_(void *, double *, double *, double *);
void __wrap_printpercentage_(void *e, double *t, double *v, double *p)
{ TR(e, "printpercentage_", PD(*t); PD(*v); PD(*p)); __real_printpercentage_(e, t, v, p); tr_after(); }
void __real_printcheckvtr_(void *, double *, long *, double *, double *);
void __wrap_printcheckvtr_(void *e, double *b, long *ev, double *t, double *vtr)
{ TR(e, "printcheckvtr_", PD(*b); PL(*ev); PD(*t); PD(*vtr)); __real_printcheckvtr_(e, b, ev, t, vtr); tr_after(); }
void __real_printinititeration_(void *, int *, double *);
void __wrap_printinititeration_(void *e, int *it, double *t)
{ TR(e, "printinititeration_", PL(*it); PD(*t)); __real_printinititeration_(e, it, t); tr_after(); }
void __real_printenditeration_(void *);
void __wrap_printenditeration_(void *e) { TR(e, "printenditeration_", NOARGS); __real_printenditeration_(e); tr_after(); }
void __real_printrefset_(void *, double *, int *, double *, int *, int *);
void __wrap_printrefset_(void *e, double *rs, int *n, double *t, int *it, int *ix)
{ TR(e, "printrefset_", PDA(rs, *n); PD(*t); PL(*it); PIA(ix, *n)); __real_printrefset_(e, rs, n, t, it, ix); tr_after(); }
void __real_printcooperative_(void *, int *, int *, double *, int *);
void __wrap_printcooperative_(void *e, int *co, int *n, double *t, int *it)
{ TR(e, "printcooperative_", PIA(co, *n); PD(*t); PL(*it)); __real_printcooperative_(e, co, n, t, it); tr_after(); }
#ifdef MPI2
void __real_printmasterocurrencesend_(void *, int *, int *, int *, int *, int *, double *);
void __wrap_printmasterocurrencesend_(void *e, int *v, int *n, int *ms, int *dr, int *n2, double *bal)
{ TR(e, "printmasterocurrencesend_", PIA(v, *n); PL(*ms); PL(*dr); PL(*n2); PD(*bal));
  __real_printmasterocurrencesend_(e, v, n, ms, dr, n2, bal); tr_after(); }
#endif
void __real_printresults_(void *, double *, long *, double *, double *, double *);
void __wrap_printresults_(void *e, double *fx, long *ev, double *tt, double *tv, double *it)
{ TR(e, "printresults_", PD(*fx); PL(*ev); PD(*tt); PD(*tv); PD(*it)); __real_printresults_(e, fx, ev, tt, tv, it); tr_after(); }
void __real_updateresultsess_(void *, void *, double *, long *, double *, double *, double *, double *);
void __wrap_updateresultsess_(void *e, void *r, double *tt, long *ev, double *fx, double *x, double *ti, double *tv)
{ TR(e, "updateresultsess_", PD(*tt); PL(*ev); PD(*fx); PDA(x, DIM(e)); PD(*ti); PD(*tv));
  __real_updateresultsess_(e, r, tt, ev, fx, x, ti, tv); tr_after(); }
void __real_printcombine_(void *, int *, double *);
void __wrap_printcombine_(void *e, int *o, double *t) { TR(e, "printcombine_", PL(*o); PD(*t)); __real_printcombine_(e, o, t); tr_after(); }
void __real_printadaptation_(void *, double *, int *, int *, double *, int *, int *, int *, double *, double *);
void __wrap_printadaptation_(void *e, double *bal, int *dim, int *cnt, double *t, int *gs, int *mt, int *sd, double *f, double *cr)
{ TR(e, "printadaptation_", PD(*bal); PL(*dim); PL(*cnt); PD(*t); PL(*gs); PL(*mt); PL(*sd); PD(*f); PD(*cr));
  __real_printadaptation_(e, bal, dim, cnt, t, gs, mt, sd, f, cr); tr_after(); }
void __real_printadaptationmaster_(void *, int *, int *, double *, int *, int *, int *, int *, double *, int *, int *, double *, double *, int *);
void __wrap_printadaptationmaster_(void *e, int *o, int *d, double *bal, int *dim, int *cnt, int *acc, int *ad,
                                   double *t, int *gs, int *sd, double *f, double *cr, int *mt)
{ TR(e, "printadaptationmaster_", PL(*o); PL(*d); PD(*bal); PL(*dim); PL(*cnt); PL(*acc); PL(*ad); PD(*t);
      PL(*gs); PL(*sd); PD(*f); PD(*cr); PL(*mt));
  __real_printadaptationmaster_(e, o, d, bal, dim, cnt, acc, ad, t, gs, sd, f, cr, mt); tr_after(); }
void __real_printadaptationscores_(void *, double *, int *);
void __wrap_printadaptationscores_(void *e, double *sc, int *np)
{ TR(e, "printadaptationscores_", PDA(sc, *np)); __real_printadaptationscores_(e, sc, np); tr_after(); }
void __real_printadaptationslave_(void *, int *, int *, long *, double *);
void __wrap_printadaptationslave_(void *e, int *r, int *s, long *de, double *t)
{ TR(e, "printadaptationslave_", PL(*r); PL(*s); PL(*de); PD(*t)); __real_printadaptationslave_(e, r, s, de, t); tr_after(); }
void __real_printdesadaptationmaster_(void *, int *, int *, double *, int *, int *, double *, int *, int *, double *, double *, int *);
void __wrap_printdesadaptationmaster_(void *e, int *o, int *d, double *bal, int *dim, int *cnt, double *t,
                                      int *gs, int *sd, double *f, double *cr, int *mt)
{ TR(e, "printdesadaptationmaster_", PL(*o); PL(*d); PD(*bal); PL(*dim); PL(*cnt); PD(*t); PL(*gs); PL(*sd);
      PD(*f); PD(*cr); PL(*mt));
  __real_printdesadaptationmaster_(e, o, d, bal, dim, cnt, t, gs, sd, f, cr, mt); tr_after(); }
void __real_printcomparenewsolutionmasterlog_(void *, double *, double *, double *, double *, double *);
void __wrap_printcomparenewsolutionmasterlog_(void *e, double *a, double *b, double *c, double *t, double *m)
{ TR(e, "printcomparenewsolutionmasterlog_", PD(*a); PD(*b); PD(*c); PD(*t); PD(*m));
  __real_printcomparenewsolutionmasterlog_(e, a, b, c, t, m); tr_after(); }
void __real_printcomparenewsolutionslavelog_(void *, double *, double *, double *, double *, double *);
void __wrap_printcomparenewsolutionslavelog_(void *e, double *a, double *b, double *c, double *t, double *th)
{ TR(e, "printcomparenewsolutionslavelog_", PD(*a); PD(*b); PD(*c); PD(*t); PD(*th));
  __real_printcomparenewsolutionslavelog_(e, a, b, c, t, th); tr_after(); }
void __real_printfinalsendslavelog_(void *, double *, double *);
void __wrap_printfinalsendslavelog_(void *e, double *a, double *t)
{ TR(e, "printfinalsendslavelog_", PD(*a); PD(*t)); __real_printfinalsendslavelog_(e, a, t); tr_after(); }
void __real_printputmasterendlog_(void *, double *, double *, double *, int *);
void __wrap_printputmasterendlog_(void *e, double *t1, double *t2, double *v, int *id)
{ TR(e, "printputmasterendlog_", PD(*t1); PD(*t2); PD(*v); PL(*id)); __real_printputmasterendlog_(e, t1, t2, v, id); tr_after(); }
void __real_printreceivedslave_(void *, double *, double *);
void __wrap_printreceivedslave_(void *e, double *f, double *t)
{ TR(e, "printreceivedslave_", PD(*f); PD(*t)); __real_printreceivedslave_(e, f, t); tr_after(); }
void __real_printrecvmasterlog_(void *, double *, double *, double *, int *);
void __wrap_printrecvmasterlog_(void *e, double *f, double *o, double *t, int *id)
{ TR(e, "printrecvmasterlog_", PD(*f); PD(*o); PD(*t); PL(*id)); __real_printrecvmasterlog_(e, f, o, t, id); tr_after(); }
void __real_printreplaceslavelog_(void *, double *, double *, int *);
void __wrap_printreplaceslavelog_(void *e, double *f, double *t, int *p)
{ TR(e, "printreplaceslavelog_", PD(*f); PD(*t); PL(*p)); __real_printreplaceslavelog_(e, f, t, p); tr_after(); }
void __real_printreturnselectsolution_(void *, double *, double *, double *, int *);
void __wrap_printreturnselectsolution_(void *e, double *f, double *o, double *t, int *id)
{ TR(e, "printreturnselectsolution_", PD(*f); PD(*o); PD(*t); PL(*id)); __real_printreturnselectsolution_(e, f, o, t, id); tr_after(); }
void __real_printreceptioncompare_(void *, double *, double *, double *, double *, double *);
void __wrap_printreceptioncompare_(void *e, double *a, double *b, double *c, double *t, double *m)
{ TR(e, "printreceptioncompare_", PD(*a); PD(*b); PD(*c); PD(*t); PD(*m)); __real_printreceptioncompare_(e, a, b, c, t, m); tr_after(); }
void __real_printdiscardreceivedslave_(void *, double *, double *, double *);
void __wrap_printdiscardreceivedslave_(void *e, double *f, double *t, double *b)
{ TR(e, "printdiscardreceivedslave_", PD(*f); PD(*t); PD(*b)); __real_printdiscardreceivedslave_(e, f, t, b); tr_after(); }
void __real_printdescartsolution_(void *, double *, int *);
void __wrap_printdescartsolution_(void *e, double *f, int *id)
{ TR(e, "printdescartsolution_", PD(*f); PL(*id)); __real_printdescartsolution_(e, f, id); tr_after(); }
void __real_printlocalsolverinsert_(void *, double *, double *, int *, int *, double *, double *);
void __wrap_printlocalsolverinsert_(void *e, double *v, double *m, int *n, int *ex, double *c1, double *c2)
{ TR(e, "printlocalsolverinsert_", PD(*v); PL(*n); PL(*ex); PD(*c1); PD(*c2));
  __real_printlocalsolverinsert_(e, v, m, n, ex, c1, c2); tr_after(); }
void __real_printlsinitlog_(void *, double *);
void __wrap_printlsinitlog_(void *e, double *b) { TR(e, "printlsinitlog_", PD(*b)); __real_printlsinitlog_(e, b); tr_after(); }
void __real_printlsendlog_(void *, double *, double *, long *);
void __wrap_printlsendlog_(void *e, double *b, double *t, long *ev)
{ TR(e, "printlsendlog_", PD(*b); PD(*t); PL(*ev)); __real_printlsendlog_(e, b, t, ev); tr_after(); }
void __real_printstatemaster_(double *, double *);
void __wrap_printstatemaster_(double *b, double *t)
{ TR(NULL, "printstatemaster_", PD(*b); PD(*t)); __real_printstatemaster_(b, t); tr_after(); }
void __real_printverboselocaloutput_(void *, int *, double *, double *, int *);
void __wrap_printverboselocaloutput_(void *e, int *D, double *U, double *f, int *id)
{ TR(e, "printverboselocaloutput_", PL(*D); PD(*f); PL(*id)); __real_printverboselocaloutput_(e, D, U, f, id); tr_after(); }
void __real_printverboselocaloutput2_(void *, double *, int *);
void __wrap_printverboselocaloutput2_(void *e, double *f, int *id)
{ TR(e, "printverboselocaloutput2_", PD(*f); PL(*id)); __real_printverboselocaloutput2_(e, f, id); tr_after(); }
void __real_improvelocalsolver_(void *, double *, double *);
void __wrap_improvelocalsolver_(void *e, double *f, double *fo)
{ TR(e, "improvelocalsolver_", PD(*f); PD(*fo)); __real_improvelocalsolver_(e, f, fo); tr_after(); }
void __real_printcoshadeadapt_(void *, int *, int *, int *, int *, int *, int *, int *, int *, double *);
void __wrap_printcoshadeadapt_(void *e, int *rq, int *src, int *act, int *acc, int *cfg, int *prof, int *sa, int *sb, double *t)
{ TR(e, "printcoshadeadapt_", PL(*rq); PL(*src); PL(*act); PL(*acc); PL(*cfg); PL(*prof); PL(*sa); PL(*sb); PD(*t));
  __real_printcoshadeadapt_(e, rq, src, act, acc, cfg, prof, sa, sb, t); tr_after(); }
void __real_printcoshadesettings_(void *, int *, double *, int *, double *);
void __wrap_printcoshadesettings_(void *e, int *it, double *t, int *br, double *b12)
{ TR(e, "printcoshadesettings_", PL(*it); PD(*t); PL(*br); PDA(b12, 12)); __real_printcoshadesettings_(e, it, t, br, b12); tr_after(); }
void __real_printcoshadereception_(void *, int *, int *, int *, int *);
void __wrap_printcoshadereception_(void *e, int *l, int *w, int *d, int *s)
{ TR(e, "printcoshadereception_", PL(*l); PL(*w); PL(*d); PL(*s)); __real_printcoshadereception_(e, l, w, d, s); tr_after(); }
void __real_printshadenp0_(void *, int *);
void __wrap_printshadenp0_(void *e, int *np0)
{ TR(e, "printshadenp0_", PL(*np0)); __real_printshadenp0_(e, np0); tr_after(); }
