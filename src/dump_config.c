/*
 * dump_config.c -- `--dump-config <input>`: parse an input file and print the
 * configuration it produced, then exit. Nothing is run and nothing is written
 * to disk.
 *
 * WHY IT EXISTS. The library accepts two input formats, the classic XML and a
 * JSON that is meant to say the same thing (json_input.c converts JSON to an
 * in-memory XML document and hands it to the same field-mapping code). "Meant
 * to" was the whole problem: the only way to compare an XML input with its JSON
 * twin was to run both and compare the results, which is slow, noisy, and blind
 * to every field that does not change the outcome of the particular run chosen.
 * This mode prints what the parser actually put in experiment_total, so the
 * comparison is a `diff` of two text files and a difference names its field.
 *
 * WHAT IS PRINTED. Every field the parser writes, and only those. The fields
 * that setup_benchmark_hpc, the solvers or the Fortran side fill in later
 * (bench.sampling, bench.BestSol, par_st.NPROC, local_options.extrap, ...)
 * are not configuration and are left out; printing
 * them would mean printing whatever calloc left there, which is not an input
 * property and would make the dump depend on the run. The two fields that are
 * parser-written but come from the COMMAND LINE rather than from the input file
 * -- test.namexml (the input path) and execution.nameMatlab (derived from the
 * output directory in argv[2]) -- are left out for the same reason: they would
 * differ between an XML file and its JSON twin by construction, which is
 * exactly the false positive this instrument must not produce.
 *
 * <absent> IS NARROWER THAN IT LOOKS. The parser does not keep the distinction
 * between "the element was missing" and "the element said default": both become
 * a sentinel, -1 for most numbers, 5000 for evalmax, -2 for the n1 that means
 * "there is no <local_options> block at all". Those sentinels ARE the parsed
 * value and they are printed as they stand -- inventing an <absent> for them
 * here would be the dump claiming a distinction the program does not make.
 * <absent> is used only where the parser genuinely leaves nothing: a null
 * string pointer (local_options.finish, the five parallelization policy names)
 * or an array it never allocated (problem.cl/cu with no <cl>/<cu>, the initial
 * points with no <point>).
 *
 * FORMAT. One `key=value` per line, keys dotted and sorted with qsort/strcmp
 * (so the byte order of the sort is LC_ALL=C), doubles as %.17g -- the shortest
 * form that round-trips an IEEE double, so two inputs that differ in the last
 * bit of a bound cannot dump the same -- arrays comma-separated, strings
 * verbatim.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdarg.h>
#include <structure_paralleltestbed.h>
#include <input_module.h>
#include <dump_config.h>

#define DC_ABSENT "<absent>"

typedef struct {
    char *key;
    char *val;
} dc_line;

typedef struct {
    dc_line *v;
    size_t   n;
    size_t   cap;
} dc_set;

static void dc_oom(void)
{
    fprintf(stderr, "--dump-config: out of memory\n");
    exit(1);
}

static char *dc_dup(const char *s)
{
    size_t n = strlen(s) + 1;
    char *p = (char *) malloc(n);
    if (p == NULL) dc_oom();
    memcpy(p, s, n);
    return p;
}

/* printf into a fresh allocation of exactly the right size */
static char *dc_fmt(const char *fmt, ...)
{
    va_list ap, ap2;
    int n;
    char *p;

    va_start(ap, fmt);
    va_copy(ap2, ap);
    n = vsnprintf(NULL, 0, fmt, ap);
    va_end(ap);
    if (n < 0) n = 0;
    p = (char *) malloc((size_t) n + 1);
    if (p == NULL) dc_oom();
    vsnprintf(p, (size_t) n + 1, fmt, ap2);
    va_end(ap2);
    return p;
}

/* takes ownership of val */
static void dc_push(dc_set *s, const char *key, char *val)
{
    if (s->n == s->cap) {
        size_t nc = (s->cap == 0) ? 64 : s->cap * 2;
        dc_line *nv = (dc_line *) realloc(s->v, nc * sizeof(dc_line));
        if (nv == NULL) dc_oom();
        s->v = nv;
        s->cap = nc;
    }
    s->v[s->n].key = dc_dup(key);
    s->v[s->n].val = val;
    s->n++;
}

static void dc_int(dc_set *s, const char *k, int v)          { dc_push(s, k, dc_fmt("%d", v)); }
static void dc_long(dc_set *s, const char *k, long v)        { dc_push(s, k, dc_fmt("%ld", v)); }
static void dc_dbl(dc_set *s, const char *k, double v)       { dc_push(s, k, dc_fmt("%.17g", v)); }
static void dc_str(dc_set *s, const char *k, const char *v)  { dc_push(s, k, dc_fmt("%s", (v != NULL) ? v : DC_ABSENT)); }

/* comma-separated %.17g, or <absent> when the parser never allocated it */
static void dc_darray(dc_set *s, const char *k, const double *a, int n)
{
    size_t cap, used;
    char *buf;
    int i;

    if (a == NULL || n <= 0) {
        dc_push(s, k, dc_dup(DC_ABSENT));
        return;
    }
    cap = 64;
    used = 0;
    buf = (char *) malloc(cap);
    if (buf == NULL) dc_oom();
    buf[0] = '\0';
    for (i = 0; i < n; i++) {
        char one[64];          /* "%.17g" of a double is at most 24 bytes */
        int w = snprintf(one, sizeof one, "%s%.17g", (i > 0) ? "," : "", a[i]);
        if (w < 0) w = 0;
        if (used + (size_t) w + 1 > cap) {
            while (used + (size_t) w + 1 > cap) cap *= 2;
            buf = (char *) realloc(buf, cap);
            if (buf == NULL) dc_oom();
        }
        memcpy(buf + used, one, (size_t) w + 1);
        used += (size_t) w;
    }
    dc_push(s, k, buf);
}

static int dc_cmp(const void *a, const void *b)
{
    return strcmp(((const dc_line *) a)->key, ((const dc_line *) b)->key);
}

/* ------------------------------------------------------------------ */
/* the inventory: every field the parser writes                        */
/* ------------------------------------------------------------------ */
static void dc_collect(dc_set *s, const experiment_total *exp)
{
    const experiment_testbed *t = &exp->test;
    int i;

    /* <run> (extract_element_test) */
    dc_str (s, "run.typebench",       t->bench.type);
    dc_int (s, "run.id",              t->bench.current_bench);
    dc_int (s, "run.use_amigo",       t->bench.use_amigo);
    dc_int (s, "run.log_scale",       t->_log);
    dc_int (s, "run.log_search",      t->log_search);
    dc_int (s, "run.detail_output",   t->detail_output);
    dc_int (s, "run.hdf5_output",     t->hdf5_output);
    dc_int (s, "run.json_output",     t->json_output);
    dc_int (s, "run.logfile",         t->no_logfile ? 0 : 1);
    dc_int (s, "run.verbose",         t->verbose);
    dc_long(s, "run.seed",            t->seed_user);
    dc_int (s, "run.local_search",    t->local_search);
    dc_int (s, "run.init_repetition", t->init_repetition);
    /* The INTERNAL "write the CSVs at all" switch, which is none of the three
       user options but is derived from all of them
       (detail_output || hdf5_output || json_output).
       Named apart from the <output> element, which is the legacy spelling of
       <detail_output> and is already reported as run.detail_output. */
    dc_int (s, "run.output_internal", t->output);

    /* <stopping_criteria>.
       maxtime appears here and NOT under run. The element is read twice --
       once inside <run> and once inside <stopping_criteria> -- into the SAME
       field, and the second read always wins: extract_element_test assigns it
       unconditionally, -1 when the element is missing from the block. So the
       struct holds the stopping-criteria value and there is no second one to
       report. */
    dc_dbl (s, "stopping_criteria.maxevaluation", t->max_eval);
    dc_dbl (s, "stopping_criteria.maxtime",       t->maxtime);
    dc_dbl (s, "stopping_criteria.vtr",           t->VTR);
    dc_int (s, "stopping_criteria.n_run",         t->n_run);

    /* <method name="..."> and its three option blocks.
       eSSversion, not methodScatterSearch->name: the name attribute is copied
       into eSSversion by load_configuration_from_doc and the `name` field of
       the struct is never written by either loader. */
    if (exp->methodScatterSearch == NULL) {
        dc_str(s, "method.name", NULL);
    } else {
        const experiment_method_ScatterSearch *m = exp->methodScatterSearch;

        dc_str(s, "method.name", m->eSSversion);

        if (m->uoptions == NULL) {
            dc_str(s, "user_options", NULL);
        } else {
            dc_int(s, "user_options.weight",          m->uoptions->weight);
            dc_dbl(s, "user_options.tolc",            m->uoptions->tolc);
            dc_dbl(s, "user_options.prob_bound",      m->uoptions->prob_bound);
            dc_int(s, "user_options.nstuck_solution", m->uoptions->nstuck_solution);
            dc_int(s, "user_options.strategy",        m->uoptions->strategy);
            dc_int(s, "user_options.inter_save",      m->uoptions->inter_save);
        }

        if (m->goptions == NULL) {
            dc_str(s, "global_options", NULL);
        } else {
            dc_int(s, "global_options.dim_ref",          m->goptions->dim_ref);
            dc_int(s, "global_options.ndiverse",         m->goptions->ndiverse);
            dc_int(s, "global_options.initiate",         m->goptions->initiate);
            dc_int(s, "global_options.combination",      m->goptions->combination);
            /* This is the field the dump was written to catch, and it caught
               it: <regenerate> was the one global option with no else branch
               and no value in the no-<global_options> fallback either, so
               unless the element was present and not "default" this read
               whatever malloc had left in the struct -- the same family of
               defect as the parallelization fields that had to be zeroed in
               extract_element_parallelization. Both branches now assign the -1
               that every sibling uses for "the input did not say"; see the
               comment at the assignment in extract_element_method. */
            dc_int(s, "global_options.regenerate",       m->goptions->regenerate);
            dc_str(s, "global_options.delete",           m->goptions->delete1);
            dc_int(s, "global_options.intens",           m->goptions->intens);
            dc_dbl(s, "global_options.tolf",             m->goptions->tolf);
            dc_int(s, "global_options.diverse_criteria", m->goptions->diverse_criteria);
            dc_dbl(s, "global_options.tolx",             m->goptions->tolx);
            dc_int(s, "global_options.n_stuck",          m->goptions->n_stuck);
        }

        if (m->loptions == NULL) {
            dc_str(s, "local_options", NULL);
        } else {
            dc_str (s, "local_options.solver",             m->loptions->solver);
            /* The roulette pair, canonical "a,b" as the parser stores it and ""
               when the input has none. It was parsed (input_module.c) and handed
               to Fortran, but never printed: the one local setting no XML/JSON
               parity test could see. validation/test_dump_completeness.py now
               fails for any field of tools/input_fields.py without a key here. */
            dc_str (s, "local_options.local_solvers",      m->loptions->local_solvers);
            dc_str (s, "local_options.finish",             m->loptions->finish);
            dc_int (s, "local_options.tol",                m->loptions->tol);
            dc_int (s, "local_options.iterprint",          m->loptions->iterprint);
            dc_int (s, "local_options.n1",                 m->loptions->n1);
            dc_int (s, "local_options.n2",                 m->loptions->n2);
            dc_dbl (s, "local_options.balance",            m->loptions->balance);
            dc_long(s, "local_options.evalmax",            m->loptions->evalmax);
            dc_int (s, "local_options.bestx",              m->loptions->bestx);
            dc_int (s, "local_options.merit_filter",       m->loptions->merit_filter);
            dc_int (s, "local_options.distance_filter",    m->loptions->distance_filter);
            dc_dbl (s, "local_options.thfactor",           m->loptions->thfactor);
            dc_dbl (s, "local_options.maxdistfactor",      m->loptions->maxdistfactor);
            dc_int (s, "local_options.wait_maxdist_limit", m->loptions->wait_maxdist_limit);
            dc_int (s, "local_options.wait_th_limit",      m->loptions->wait_th_limit);
        }
    }

    /* <parallelization name="...">.
       NPROC and NPROC_OPENMP are left out: they come from the launcher, not
       from the input. The eight fields extract_element_parallelization sets to
       a known state are in, precisely because they used to come from the heap. */
    if (exp->par_st == NULL) {
        dc_str(s, "parallelization", NULL);
    } else {
        const parallelization_strategy *p = exp->par_st;

        dc_str(s, "parallelization.name",                p->type);
        dc_int(s, "parallelization.reception_threshold", p->reception_threshold);
        dc_int(s, "parallelization.evals_threshold",     p->evals_threshold);
        dc_int(s, "parallelization.mult_num_sendSol",    p->mult_num_sendSol);
        dc_int(s, "parallelization.minimum_num_sendSol", p->minimum_num_sendSol);
        dc_dbl(s, "parallelization.migration_max_time",  p->max_time_ite);
        dc_int(s, "parallelization.migration_size",      p->migration_size);
        dc_int(s, "parallelization.migration_freq_ite",  p->migration_freq_ite);
        dc_dbl(s, "parallelization.max_time",            p->max_time);
        dc_str(s, "parallelization.commu",               p->commu);
        dc_str(s, "parallelization.islandstrategy",      p->islandstrategy);
        dc_str(s, "parallelization.topology",            p->topology);
        dc_str(s, "parallelization.SelectionPolicy",     p->SelectionPolicy);
        dc_str(s, "parallelization.ReplacePolicy",       p->ReplacePolicy);
    }

    /* <problem> (extract_element_problem) */
    dc_int    (s, "problem.dim",     t->bench.dim);
    dc_int    (s, "problem.ineq",    t->ineq);
    dc_int    (s, "problem.neq",     t->neq);
    dc_int    (s, "problem.int_var", t->int_var);
    dc_int    (s, "problem.bin_var", t->bin_var);
    dc_darray (s, "problem.lb",      t->bench.min_dom, t->bench.dim);
    dc_darray (s, "problem.ub",      t->bench.max_dom, t->bench.dim);
    /* CL and CU are allocated only when <cl>/<cu> are there; with <ineq> 0 and
       no elements the pointers are still the calloc NULL of experiment_total. */
    dc_darray (s, "problem.cl",      t->bench.CL, t->ineq);
    dc_darray (s, "problem.cu",      t->bench.CU, t->ineq);

    /* <point fx="..."> ... </point>, one line for the vector and one for its
       fx. The index is zero-padded so that the lexicographic sort below is
       also the numeric order (point[010] after point[009], not after
       point[001]). */
    dc_int(s, "problem.number_init_sol", t->bench.number_init_sol);
    for (i = 0; i < t->bench.number_init_sol; i++) {
        char k[64];
        snprintf(k, sizeof k, "problem.point[%03d]", i);
        dc_darray(s, k, (t->bench.X0 != NULL) ? t->bench.X0[i] : NULL, t->bench.dim);
        snprintf(k, sizeof k, "problem.point[%03d].fx", i);
        if (t->bench.F0 != NULL) dc_dbl(s, k, t->bench.F0[i]);
        else                     dc_str(s, k, NULL);
    }
}

int run_dump_config(const char *input_path, FILE *out)
{
    experiment_total *exp;
    dc_set s;
    char *path;
    int is_json, ok;
    size_t i;

    if (input_path == NULL) {
        fprintf(stderr, "usage: paralleltestbed --dump-config <input.xml|input.json>\n");
        return 2;
    }
    if (out == NULL) out = stdout;

    /* calloc for the same reason main does it: the loader only writes the
       fields the input mentions, and the ones it does not -- bench.CL, bench.CU,
       bench.X0, bench.F0 -- are read back here and have to be NULL, not heap
       leftovers. */
    exp = (experiment_total *) calloc(1, sizeof(experiment_total));
    if (exp == NULL) dc_oom();

    /* What create_expetiment_struct sets before the loader runs, minus
       everything that has a side effect. No mkdir: a mode that describes an
       input must not create a directory, and the run-directory retry loop in
       create_expetiment_struct would create one on every dump. No MPI either --
       the dispatch in main_file.c is before MPI_Init, so that this works from a
       plain shell -- which is why the two ranks fields are set by hand. */
    exp->execution.idp   = 0;
    exp->execution.NPROC = 1;
    /* load_configuration_from_doc derives execution.nameMatlab from this and
       would dereference it; 1000 bytes is the size the rest of the program
       assumes for both. */
    exp->test.output_graph = (char *) calloc(1000, sizeof(char));
    exp->test.output_path  = (char *) calloc(1000, sizeof(char));
    if (exp->test.output_graph == NULL || exp->test.output_path == NULL) dc_oom();
    strcpy(exp->test.output_graph, "dump-config");

    /* The loaders take char*, and the XML one hands the pointer to libxml2 and
       keeps it in test.namexml, so it must outlive the parse. */
    path = dc_dup(input_path);

    /* THE SAME DISPATCH create_expetiment_struct MAKES -- the same function, not
       the same line written twice. It was a copy, on the grounds that what this
       mode has to reproduce is which loader runs and nothing else that function
       does. That is true, and it is also why the copy was wrong: as soon as the
       real dispatch learned to accept input.JSON, this one did not, and the
       instrument the parity tests measure with disagreed with the program it
       was measuring. */
    is_json = input_is_json(path);
    ok = is_json ? load_configuration_JSON(path, exp)
                 : load_configuration_XML(path, exp);
    if (ok == 0) {
        /* Every validation failure has already exited with its own ERROR[nn]
           code by now. What reaches here is the loader's own "I could not read
           this at all" return, which create_expetiment_struct reports with this
           text and exit(1). */
        fprintf(stderr, " Error in load configuration\n\n");
        return 1;
    }
    input_release_scratch();

    s.v = NULL;
    s.n = 0;
    s.cap = 0;
    dc_collect(&s, exp);

    qsort(s.v, s.n, sizeof(dc_line), dc_cmp);
    for (i = 0; i < s.n; i++)
        fprintf(out, "%s=%s\n", s.v[i].key, s.v[i].val);
    fflush(out);

    for (i = 0; i < s.n; i++) {
        free(s.v[i].key);
        free(s.v[i].val);
    }
    free(s.v);
    return 0;
}
