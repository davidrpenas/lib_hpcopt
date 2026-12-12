/*
 * ============================================================================
 *  JSON output for lib_hpcopt   (see include/output/output_json.h)
 * ----------------------------------------------------------------------------
 *  Hand-rolled emitter: no library is linked for this, and in particular NO
 *  HDF5 -- see the header for why that matters in this tree.
 *
 *  Unlike the HDF5 writer, which appends to an open file on every improvement,
 *  this one buffers the curve in memory and writes the part once, at
 *  jsonout_end. A text file cannot be extended in place, and rewriting it on
 *  every improvement would put an O(n^2) formatter in the inner loop of the
 *  optimisation. The buffer grows geometrically, so the whole run costs
 *  O(rows) reallocations.
 *
 *  Every failure degrades the same way the HDF5 writer does: the module turns
 *  itself off for the rest of the run and the optimisation is never disturbed.
 * ============================================================================
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>
#include <math.h>
#include <unistd.h>

#include <structure_paralleltestbed.h>
#include <method_module/evaluationinterface.h>
#include "csv_table.h"
#include "output_json.h"
#include "sampling_space.h"
#include "anytime.h"
#include <method_module/shade_np0.h>
#include <method_module/eSS/coshade_collective.h>

/* --------------------------------------------------------------------------
 *  Per-process writer state. One MPI rank == one writer; the BBOB suite runs
 *  its repetitions sequentially, so a file-scope singleton is enough, exactly
 *  as in output_hdf5.c. jsonout_reset() clears it between runs.
 * -------------------------------------------------------------------------- */
static int     g_checked   = 0;    /* env var already inspected?              */
static int     g_enabled   = 0;    /* writing at all?                         */
static int     g_requested = 0;    /* what the input asked for, as opposed to
                                      what the last run managed to do         */

static char    g_rundir[1400] = "";

/* the convergence curve, three parallel arrays grown geometrically */
static double *g_t   = NULL;
static double *g_fx  = NULL;
static long   *g_ne  = NULL;
static size_t  g_n   = 0;
static size_t  g_cap = 0;

/* the running best */
static int     g_have    = 0;      /* at least one improving point recorded?  */
static int     g_have_x  = 0;      /* ...and did any call carry a vector?     */
static double  g_best    = DBL_MAX;
static double  g_best_t  = 0.0;
static long    g_best_ne = 0;
static double *g_best_x  = NULL;
static int     g_dim     = 0;

/* -------------------------------------------------------------------------- */
void jsonout_configure(int on)
{
    if (on) {                 /* the input field wins when it asks for JSON */
        g_enabled   = 1;
        g_requested = 1;
        g_checked   = 1;
        return;
    }
    {
        const char *e = getenv("HPCOPT_JSON");
        g_enabled   = (e != NULL && e[0] == '1' && e[1] == '\0');
        g_requested = g_enabled;
        g_checked   = 1;
    }
}

int jsonout_enabled(void)
{
    if (!g_checked) {
        const char *e = getenv("HPCOPT_JSON");
        g_enabled = (e != NULL && e[0] == '1' && e[1] == '\0');
        g_checked = 1;
    }
    return g_enabled;
}

/* Was this format ASKED for. See h5out_requested: g_enabled is cleared on a
   write failure and g_requested is not, and jsonout_merge below runs on
   `enabled || requested`. */
int jsonout_requested(void)
{
    return g_requested || jsonout_enabled();
}

void jsonout_set_rundir(const char *dir)
{
    /* Called once per run, which makes it the place to undo a previous run's
       failure: g_enabled is cleared whenever a buffer cannot grow or a part
       cannot be opened, and what the input asked for does not change between
       runs. Same reasoning as h5out_set_rundir. */
    /* The COSHADE telemetry store is reset here as well as in
       h5out_set_rundir: the reset is idempotent at run start, and this way a
       JSON-only run does not depend on the HDF5 setter being called. */
    coshade_telemetry_reset();
    if (g_requested) g_enabled = 1;
    if (!jsonout_enabled()) return;
    if (dir == NULL) { g_rundir[0] = '\0'; return; }
    strncpy(g_rundir, dir, sizeof(g_rundir) - 1);
    g_rundir[sizeof(g_rundir) - 1] = '\0';
}

/* -------------------------------------------------------------------------- */
void jsonout_reset(void)
{
    if (g_t)      { free(g_t);      g_t      = NULL; }
    if (g_fx)     { free(g_fx);     g_fx     = NULL; }
    if (g_ne)     { free(g_ne);     g_ne     = NULL; }
    if (g_best_x) { free(g_best_x); g_best_x = NULL; }
    g_n = 0;
    g_cap = 0;
    g_have = 0;
    g_have_x = 0;
    g_best = DBL_MAX;
    g_best_t = 0.0;
    g_best_ne = 0;
    g_dim = 0;
}

/* Geometric growth: doubling from 64. A linear growth here would be a realloc
   per improvement, and the improving points of a long saCeSS run are thousands.
   Returns 0 when the buffer could not grow, and then nothing is appended. */
static int rows_reserve(size_t want)
{
    size_t  newcap;
    double *nt, *nfx;
    long   *nne;

    if (want <= g_cap) return 1;
    newcap = (g_cap == 0) ? 64 : g_cap * 2;
    while (newcap < want) newcap *= 2;

    nt = (double *) realloc(g_t, newcap * sizeof(double));
    if (nt == NULL) return 0;
    g_t = nt;
    nfx = (double *) realloc(g_fx, newcap * sizeof(double));
    if (nfx == NULL) return 0;
    g_fx = nfx;
    nne = (long *) realloc(g_ne, newcap * sizeof(long));
    if (nne == NULL) return 0;
    g_ne = nne;

    g_cap = newcap;
    return 1;
}

/* -------------------------------------------------------------------------- */
void jsonout_record_point(double fx, double t, long n_eval, const double *x, int dim)
{
    int improves, carries_x;

    if (!jsonout_enabled()) return;

    /* Two callers reach this hook with different halves of the same point: the
       methods that track their own best pass the vector, and
       printiteration_/printiterationcess_ -- the path every method goes
       through -- know only the value. Neither may lock the other out, so the
       decisions are separate: a row joins the curve on a genuine improvement,
       while the best vector is taken from any call that carries one and is no
       worse than what is already on record. Same rule as the HDF5 writer, so
       the two curves are the same curve. */
    improves  = (!g_have || fx <  g_best);
    carries_x = (x != NULL && (!g_have || fx <= g_best));
    if (!improves && !carries_x) return;

    if (g_dim <= 0 && dim > 0) g_dim = dim;

    if (carries_x && g_dim > 0) {
        int d, i;
        if (g_best_x == NULL) {
            g_best_x = (double *) calloc((size_t) g_dim, sizeof(double));
            if (g_best_x == NULL) { g_enabled = 0; return; }
        }
        d = (dim < g_dim) ? dim : g_dim;
        for (i = 0; i < d; ++i) g_best_x[i] = x[i];
        g_have_x = 1;
    }

    if (!improves) return;   /* vector refreshed; the curve gains nothing */

    g_best    = fx;
    g_best_t  = t;
    g_best_ne = n_eval;
    g_have    = 1;

    if (!rows_reserve(g_n + 1)) { g_enabled = 0; return; }
    g_t[g_n]  = t;
    g_fx[g_n] = fx;
    g_ne[g_n] = n_eval;
    g_n++;
}

/* --------------------------------------------------------------------------
 *  The emitter.
 * -------------------------------------------------------------------------- */

/* JSON has no NaN, no infinity and no "very large"; DBL_MAX is how this library
   spells "no value" for VTR and for a best that was never set. All four become
   null rather than a number nobody can parse back. */
static int j_finite(double v)
{
    if (v != v)                      return 0;   /* NaN */
    if (v >= DBL_MAX || v <= -DBL_MAX) return 0; /* DBL_MAX and the infinities */
    return 1;
}

static void j_num(FILE *f, double v)
{
    char buf[64];
    if (!j_finite(v)) { fputs("null", f); return; }
    snprintf(buf, sizeof(buf), "%.17g", v);
    fputs(buf, f);
    /* %.17g drops the point for an integral value, and `10` is then an INTEGER
       to every JSON parser there is. The counting columns ARE integers, on
       purpose; a measured double that happens to land on 10 is not, and a
       consumer that checks the type would see the two swap places from one run
       to the next. So a double always carries a point. */
    if (strcspn(buf, ".eE") == strlen(buf)) fputs(".0", f);
}

static void j_str(FILE *f, const char *s)
{
    const unsigned char *p;
    fputc('"', f);
    if (s != NULL) {
        for (p = (const unsigned char *) s; *p; ++p) {
            switch (*p) {
                case '"':  fputs("\\\"", f); break;
                case '\\': fputs("\\\\", f); break;
                case '\b': fputs("\\b",  f); break;
                case '\f': fputs("\\f",  f); break;
                case '\n': fputs("\\n",  f); break;
                case '\r': fputs("\\r",  f); break;
                case '\t': fputs("\\t",  f); break;
                default:
                    if (*p < 0x20) fprintf(f, "\\u%04x", (unsigned int) *p);
                    /* >= 0x80 is a UTF-8 continuation or lead byte and goes
                       through untouched: re-encoding it would need a decoder
                       and would change bytes the logfile owns. */
                    else           fputc((int) *p, f);
            }
        }
    }
    fputc('"', f);
}

/* A string field that may legitimately have no value at all. The run block
   carries four of them -- the method, the local solver, the input file and the
   output directory -- and any of the four can be absent from a configuration
   (a run with no <method> block has no eSSversion to report). "" and "absent"
   are different answers and the module's rule is that a key is always there
   and null when there is nothing to say. benchmark_type is NOT one of these:
   the part carries it too, through j_str, and the merged file must render it
   the same way there and here. */
static void j_str_or_null(FILE *f, const char *s)
{
    if (s == NULL) fputs("null", f);
    else           j_str(f, s);
}

/* The columns that COUNT things. They reach here as doubles because the CSV is
   read as doubles, and "3.0000000000000000" for an evaluation count is both
   ugly and a lie about the type. The HDF5 keeps them as doubles too, so this is
   the one place where the JSON is more precise than the HDF5 about what a
   column means; the comparator in task 5.3 knows it. */
static int col_is_integer(const char *name)
{
    static const char *const ints[] = {
        "N_evals", "N_Call_Local_solver", "N_Migration", "State", "Metaheuristic", NULL
    };
    int i;
    if (name == NULL) return 0;
    for (i = 0; ints[i] != NULL; ++i)
        if (strcmp(name, ints[i]) == 0) return 1;
    return 0;
}

/* The largest magnitude a double represents every integer below exactly, and
   therefore the largest one that can be printed as an integer without the
   rendering becoming a claim the value never made. j_finite alone is not a
   range check: it admits 1e300, and (long long) llround(1e300) is UNDEFINED
   and in practice LLONG_MIN -- a counting column would come out as
   -9223372036854775808, a number with no relation to the CSV it was read from.
   Out-of-range values fall back to the double rendering, which is at least
   true about what is in the file. */
#define CSV_INT_LIMIT 9007199254740992.0   /* 2^53 */

static int col_fits_integer(double v)
{
    return j_finite(v) && v >= -CSV_INT_LIMIT && v <= CSV_INT_LIMIT;
}

/* one legacy CSV as {name: [values], ...}; a missing file is {} */
static void write_csv_obj(FILE *f, const char *path)
{
    csv_table t;
    int  c;
    long r;

    if (csv_table_read(path, &t) != 0) { fputs("{}", f); return; }

    fputc('{', f);
    for (c = 0; c < t.ncol; ++c) {
        int asint = col_is_integer(t.names[c]);
        if (c) fputc(',', f);
        j_str(f, t.names[c]);
        fputc(':', f);
        fputc('[', f);
        for (r = 0; r < t.nrows; ++r) {
            double v = t.cols[c][r];
            if (r) fputc(',', f);
            if (asint && col_fits_integer(v))
                 fprintf(f, "%lld", (long long) llround(v));
            else j_num(f, v);
        }
        fputc(']', f);
    }
    fputc('}', f);
    csv_table_free(&t);
}

static void write_log_value(FILE *f, const char *path)
{
    char *buf = NULL;
    if (text_file_slurp(path, &buf) < 0) { fputs("null", f); return; }
    j_str(f, buf);
    free(buf);
}

/* The run directory recovered from the convergence CSV path, which the legacy
   output code builds as "<rundir>/convergence_id<N>.csv". Same recovery
   output_hdf5.c does in its own derive_rundir, and for the same reason: a
   process whose jsonout_set_rundir was never called still has to put its part
   where the merge will look for it.
   It differs from the HDF5 one in the no-slash case, which that one answers
   with "." -- the current working directory. That is where mpirun happened to
   be started, it is not the run, and a part written there is a part the merge
   never sees and nobody ever deletes. Here it is a refusal instead.
   Returns 1 when `out` holds a directory. */
static int derive_rundir(const char *conv_path, char *out, size_t n)
{
    const char *slash;
    size_t      len;

    if (conv_path == NULL || conv_path[0] == '\0') return 0;
    slash = strrchr(conv_path, '/');
    if (slash == NULL || slash == conv_path)       return 0;
    len = (size_t) (slash - conv_path);
    if (len >= n)                                  return 0;
    memcpy(out, conv_path, len);
    out[len] = '\0';
    return 1;
}

/* -------------------------------------------------------------------------- */
static void write_part(int idp, const jsonout_meta *m)
{
    char   path[1600];
    char   dir[1400];
    FILE  *f;
    size_t i;
    int    k;

    if (m == NULL) return;

    if (g_rundir[0] != '\0') {
        snprintf(path, sizeof(path), "%s/part_id%d.json", g_rundir, idp);
    } else if (derive_rundir(m->csv_convergence, dir, sizeof(dir))) {
        snprintf(path, sizeof(path), "%s/part_id%d.json", dir, idp);
    } else {
        fprintf(stderr, "WARNING: rank %d has no run directory for its JSON part "
                        "(jsonout_set_rundir was never called and the convergence "
                        "path names none); nothing was written.\n", idp);
        g_enabled = 0;
        return;
    }

    f = fopen(path, "w");
    if (f == NULL) { g_enabled = 0; return; }

    fputs("{\n", f);
    fprintf(f, "  \"idp\": %d,\n", idp);
    fprintf(f, "  \"is_master\": %d,\n", (idp == 0) ? 1 : 0);

    fputs("  \"run\": {", f);
    fputs("\"benchmark_type\": ", f); j_str(f, m->benchmark_type);
    fprintf(f, ", \"dim\": %d", m->dim);
    fputs(", \"VTR\": ", f);          j_num(f, m->VTR);
    fputs(", \"VTR_default\": ", f);  j_num(f, m->VTR_default);
    fputs(", \"max_eval\": ", f);     j_num(f, m->max_eval);
    fputs(", \"maxtime\": ", f);      j_num(f, m->maxtime);
    fprintf(f, ", \"n_run\": %d", m->n_run);
    fputs("},\n", f);

    fputs("  \"convergence\": {\n", f);
    fputs("    \"time\": [", f);
    for (i = 0; i < g_n; ++i) { if (i) fputc(',', f); j_num(f, g_t[i]); }
    fputs("],\n", f);
    fputs("    \"fx\": [", f);
    for (i = 0; i < g_n; ++i) { if (i) fputc(',', f); j_num(f, g_fx[i]); }
    fputs("],\n", f);
    fputs("    \"n_eval\": [", f);
    for (i = 0; i < g_n; ++i) { if (i) fputc(',', f); fprintf(f, "%ld", g_ne[i]); }
    fputs("]\n", f);
    fputs("  },\n", f);

    /* The keys are always there, null when there is nothing to say: a rank that
       never improved and a rank whose best is genuinely null read the same, and
       a consumer never has to ask whether a key exists. */
    fputs("  \"best\": {", f);
    fputs("\"fx\": ", f);
    if (g_have) j_num(f, g_best); else fputs("null", f);
    fputs(", \"time\": ", f);
    if (g_have) j_num(f, g_best_t); else fputs("null", f);
    fputs(", \"n_eval\": ", f);
    if (g_have) fprintf(f, "%ld", g_best_ne); else fputs("null", f);
    fputs(", \"x\": ", f);
    if (g_have_x && g_dim > 0 && g_best_x != NULL) {
        fputc('[', f);
        for (k = 0; k < g_dim; ++k) { if (k) fputc(',', f); j_num(f, g_best_x[k]); }
        fputc(']', f);
    } else {
        fputs("null", f);
    }
    fputs("},\n", f);

    /* The anytime record (src/output/anytime.c): every new best of this rank at
       the moment it was evaluated, the same three arrays as /anytime in the
       HDF5 part. null when the record is off (nonlinear constraints), where
       the HDF5 part has no /anytime group. */
    fputs("  \"anytime\": ", f);
    if (hpcopt_anytime_active()) {
        const double *at, *afx;
        const long   *ane;
        size_t        an = hpcopt_anytime_records(&at, &ane, &afx), ai;
        fputs("{\"time\": [", f);
        for (ai = 0; ai < an; ++ai) { if (ai) fputc(',', f); j_num(f, at[ai]); }
        fputs("], \"n_eval\": [", f);
        for (ai = 0; ai < an; ++ai) { if (ai) fputc(',', f); fprintf(f, "%ld", ane[ai]); }
        fputs("], \"fx\": [", f);
        for (ai = 0; ai < an; ++ai) { if (ai) fputc(',', f); j_num(f, afx[ai]); }
        fputs("]}", f);
    } else {
        fputs("null", f);
    }
    fputs(",\n", f);

    /* -- the COSHADE telemetry keys (task 9) -------------------------------
       THE ONE EXCEPTION TO "every key is always present": these two appear
       only when the method recorded something, exactly as their HDF5 groups
       are created only then, so a saCeSS part is byte for byte what it was.
       The merge splices the part in verbatim, so nothing else has to know.
       Same names, same values and same order as /settings and /reception in
       results.h5 -- compare_json_h5.py holds the two to each other. */
    {
        const double *rows;
        int nrows, rc[4], r, c;

        if (coshade_telemetry_settings(&rows, &nrows)) {
            const char *cols = COSHADE_SETTINGS_COLUMNS, *p, *q;
            fputs("  \"settings\": {\"columns\": [", f);
            for (p = cols; ; p = q + 1) {
                char name[64];
                size_t len;
                q = strchr(p, ',');
                len = (q != NULL) ? (size_t) (q - p) : strlen(p);
                if (len >= sizeof(name)) len = sizeof(name) - 1;
                memcpy(name, p, len);
                name[len] = '\0';
                if (p != cols) fputc(',', f);
                j_str(f, name);
                if (q == NULL) break;
            }
            fputs("], \"rows\": [", f);
            for (r = 0; r < nrows; ++r) {
                if (r) fputc(',', f);
                fputc('[', f);
                for (c = 0; c < COSHADE_SETTINGS_NCOL; ++c) {
                    if (c) fputc(',', f);
                    j_num(f, rows[(size_t) r * COSHADE_SETTINGS_NCOL + c]);
                }
                fputc(']', f);
            }
            fputs("]},\n", f);
        }
        if (coshade_telemetry_reception(rc)) {
            fprintf(f, "  \"reception\": {\"lineage\": %d, \"worst\": %d, "
                       "\"discard\": %d, \"sent\": %d},\n", rc[0], rc[1], rc[2], rc[3]);
        }
    }

    fputs("  \"csv\": {\n", f);
    fputs("    \"convergence\": ",  f); write_csv_obj(f, m->csv_convergence);  fputs(",\n", f);
    fputs("    \"gantt\": ",        f); write_csv_obj(f, m->csv_gantt);        fputs(",\n", f);
    fputs("    \"hyper_gantt\": ",  f); write_csv_obj(f, m->csv_hyper_gantt);  fputs(",\n", f);
    fputs("    \"percentage\": ",   f); write_csv_obj(f, m->csv_percentage);   fputs("\n", f);
    fputs("  },\n", f);

    fputs("  \"log\": ", f); write_log_value(f, m->logfile); fputs("\n", f);
    fputs("}\n", f);

    /* CHECK AFTER THE WRITE, not before it: fputs and fprintf report nothing,
       and a full quota or a dead filesystem would otherwise leave a truncated
       part that parses as far as it goes and then lies about the run. */
    if (ferror(f)) {
        fclose(f);
        remove(path);
        fprintf(stderr, "WARNING: could not write %s; the JSON part was removed "
                        "rather than left truncated.\n", path);
        g_enabled = 0;
        return;
    }
    if (fclose(f) != 0) {
        remove(path);
        fprintf(stderr, "WARNING: could not close %s; the JSON part was removed "
                        "rather than left truncated.\n", path);
        g_enabled = 0;
    }
}

/* -------------------------------------------------------------------------- */
void jsonout_end(experiment_total *exp)
{
    jsonout_meta m;
    int idp;

    if (!jsonout_enabled() || exp == NULL) { jsonout_reset(); return; }

    idp = exp[0].execution.idp;

    memset(&m, 0, sizeof(m));
    m.benchmark_type  = exp[0].test.bench.type;
    m.dim             = exp[0].test.bench.dim;
    m.VTR             = exp[0].test.VTR;
    m.VTR_default     = exp[0].test.VTR_default;
    m.max_eval        = exp[0].test.max_eval;
    m.maxtime         = exp[0].test.maxtime;
    m.n_run           = exp[0].test.n_run;
    m.csv_convergence = exp[0].test.output_graph;
    m.csv_gantt       = exp[0].test.output_gant_log;
    m.csv_hyper_gantt = exp[0].test.hyper_log;
    /* In sacess the master coordinates and the percentage log is its own; the
       workers have none, and asking for one would embed another rank's file. */
    m.csv_percentage  = (idp == 0) ? exp[0].test.log_percentage : NULL;
    m.logfile         = exp[0].test.log_output;

    write_part(idp, &m);
    jsonout_reset();
}

void jsonout_end_for_test(int idp, const jsonout_meta *meta)
{
    if (!jsonout_enabled() || meta == NULL) { jsonout_reset(); return; }
    write_part(idp, meta);
    jsonout_reset();
}

/* ==========================================================================
 *  THE MERGE (master only)
 * --------------------------------------------------------------------------
 *  The parts are spliced in VERBATIM. They are already valid JSON objects,
 *  written by this same module, and re-parsing them here would mean a second
 *  parser in the output path -- one that could disagree with python's about a
 *  file this module wrote, and that would have to be maintained alongside the
 *  emitter forever. Copying the bytes is the only way "results.json carries
 *  exactly what the parts carry" can be a property of the code.
 *
 *  Two blocks are added that no part can hold, because they are not per rank:
 *  `run`, the configuration, identical on every process; and `global`, the
 *  run's answer, which only rank 0 knows and only after updateresultsess_ has
 *  reduced it.
 * ========================================================================== */

/* The configuration of the run. Every field is the same on every rank, which
   is why it lives here and not in the parts. The HDF5 half writes the same
   fields as root attributes of results.h5 (output_hdf5.c). */
static void write_run_block(FILE *f, const experiment_total *e)
{
    const char *method = NULL;
    const char *lsolver = NULL;
    const char *lsolvers = NULL;   /* the roulette pair: see write_run_attrs in output_hdf5.c */

    /* Not every configuration has a scatter-search method block, and one that
       has it need not have local options. Both are read through, never
       assumed. */
    if (e->methodScatterSearch != NULL) {
        method = e->methodScatterSearch->eSSversion;
        if (e->methodScatterSearch->loptions != NULL) {
            lsolver = e->methodScatterSearch->loptions->solver;
            lsolvers = e->methodScatterSearch->loptions->local_solvers;
        }
    }

    fputc('{', f);
    fputs("\"benchmark_type\": ", f);  j_str(f, e->test.bench.type);
    fprintf(f, ", \"dim\": %d", e->test.bench.dim);
    fputs(", \"VTR\": ", f);           j_num(f, e->test.VTR);
    fputs(", \"VTR_default\": ", f);   j_num(f, e->test.VTR_default);
    fputs(", \"max_eval\": ", f);      j_num(f, e->test.max_eval);
    fputs(", \"maxtime\": ", f);       j_num(f, e->test.maxtime);
    fprintf(f, ", \"n_run\": %d", e->test.n_run);
    /* 0 is what <seed> absent leaves in the field, and it is reported as the 0
       it is: "no seed given" is a fact about the configuration, not a missing
       value. */
    fprintf(f, ", \"seed\": %ld", e->test.seed_user);
    fputs(", \"method\": ", f);        j_str_or_null(f, method);
    fputs(", \"local_solver\": ", f);  j_str_or_null(f, lsolver);
    fputs(", \"local_solvers\": ", f); j_str_or_null(f, lsolvers);
    fprintf(f, ", \"log_search\": %d", e->test.log_search);   /* write_run_attrs: the same flag */
    fputs(", \"input_file\": ", f);    j_str_or_null(f, e->test.namexml);
    fputs(", \"output_dir\": ", f);    j_str_or_null(f, e->test.output_path);
    fprintf(f, ", \"nproc\": %d", e->execution.NPROC);
    fprintf(f, ", \"log_scale\": %d", e->test._log);
    fprintf(f, ", \"translation\": %d", hpcopt_sampling_any_shift(e->test.bench.sampling));
    /* HPCOPT_SHADE_NP0 (experimental), as the HDF5 root attribute: only when
       the override set the population of this shade run. */
    if (hpcopt_shade_np0_applied() > 0)
        fprintf(f, ", \"shade_np0\": %d", hpcopt_shade_np0_applied());
    fputc('}', f);
}

/* The run's answer, as the result struct holds it once updateresultsess_ has
   reduced every process into it.
   `x` is in the PROBLEM's space, like every point the search holds, so this
   vector is directly comparable with the `best.x` of the parts.
   best_value is DBL_MAX exactly when no evaluation produced a usable value,
   and time_vtr_value is DBL_MAX exactly when the target was never reached;
   both become null here. The HDF5 half writes the raw double instead, because
   /global/time_vtr is a f64 dataset and HDF5 can spell DBL_MAX. */
static void write_global_block(FILE *f, const result_solver *g,
                               const experiment_total *e)
{
    int dim = e->test.bench.dim;
    int i;

    fputc('{', f);
    fputs("\"fx\": ", f); j_num(f, g->best_value);
    fputs(", \"x\": ", f);
    if (g->bestx_value != NULL && dim > 0) {
        fputc('[', f);
        for (i = 0; i < dim; ++i) { if (i) fputc(',', f); j_num(f, g->bestx_value[i]); }
        fputc(']', f);
    } else {
        fputs("null", f);
    }
    fprintf(f, ", \"n_eval\": %ld", g->eval_value);
    fputs(", \"time\": ", f);        j_num(f, g->time_value);
    fputs(", \"time_vtr\": ", f);    j_num(f, g->time_vtr_value);
    fputs(", \"iterations\": ", f);  j_num(f, g->iterations_value);
    fputs(", \"totaltime\": ", f);   j_num(f, g->totaltime);
    /* Reduced across the processes by updateresultsess_ and broadcast back, so
       this is the run-wide count and not rank 0's own. */
    fprintf(f, ", \"fail_evals\": %ld", e->execution.failevals);
    fputc('}', f);
}

int jsonout_merge(const char *dir, int nproc, const result_solver *global,
                  const experiment_total *exp)
{
    char  respath[1600];
    char  part[1600];
    int  *present;
    int   npresent = 0;
    int   idp, k;
    FILE *f;

    /* g_requested, not only g_enabled: a rank 0 whose OWN part could not be
       written has g_enabled cleared, and the workers' parts are still on disk
       waiting to be merged. What the input asked for is what decides. */
    if (!jsonout_enabled() && !g_requested) return 0;
    if (dir == NULL || global == NULL || exp == NULL) return 0;
    if (nproc < 1) nproc = 1;

    /* WHICH parts exist is decided BEFORE results.json is created. Creating the
       file first and discovering there is nothing to put in it is how the HDF5
       half used to leave an 888-byte results.h5 that looks like a result
       (defect O1); the same mistake is not made twice. */
    present = (int *) malloc((size_t) nproc * sizeof(int));
    if (present == NULL) return 0;
    for (idp = 0; idp < nproc; ++idp) {
        snprintf(part, sizeof(part), "%s/part_id%d.json", dir, idp);
        if (access(part, F_OK) == 0) present[npresent++] = idp;
    }
    if (npresent == 0) { free(present); return 0; }

    snprintf(respath, sizeof(respath), "%s/results.json", dir);
    f = fopen(respath, "w");
    if (f == NULL) { free(present); return 0; }

    fputs("{\n", f);
    fputs("\"format\": \"hpcopt-results/1\",\n", f);
    fputs("\"run\": ", f);    write_run_block(f, exp);          fputs(",\n", f);
    fputs("\"global\": ", f); write_global_block(f, global, exp); fputs(",\n", f);
    fprintf(f, "\"num_workers\": %d,\n", npresent);
    fputs("\"workers\": [\n", f);

    for (k = 0; k < npresent; ++k) {
        char *buf = NULL;
        long  len;
        snprintf(part, sizeof(part), "%s/part_id%d.json", dir, present[k]);
        len = text_file_slurp(part, &buf);
        if (len < 0) {
            /* The part was there a moment ago and cannot be read now. There is
               no honest way to finish the file: num_workers is already written
               and the array would be one entry short of it. So the whole merge
               is abandoned -- results.json is removed and NOTHING is unlinked,
               which leaves every part on disk for whoever comes looking. */
            fclose(f);
            remove(respath);
            fprintf(stderr, "WARNING: %s could not be read during the merge; "
                            "results.json was not written and the parts were "
                            "kept.\n", part);
            free(present);
            return 0;
        }
        /* the part ends with "}\n"; the trailing whitespace is dropped so the
           array separator lands where a reader expects it */
        while (len > 0 && (buf[len-1] == '\n' || buf[len-1] == '\r' ||
                           buf[len-1] == ' '  || buf[len-1] == '\t')) len--;
        fwrite(buf, 1, (size_t) len, f);
        free(buf);
        fputs((k + 1 < npresent) ? ",\n" : "\n", f);
    }

    fputs("]\n}\n", f);

    /* CHECK AFTER THE WRITE, the same rule the part writer follows: a merged
       file truncated by a full quota parses as far as it goes and then lies
       about the run, and -- worse here -- the parts it came from would be
       deleted right after. */
    if (ferror(f)) {
        fclose(f);
        remove(respath);
        fprintf(stderr, "WARNING: could not write %s; it was removed and the "
                        "JSON parts were kept.\n", respath);
        free(present);
        return 0;
    }
    if (fclose(f) != 0) {
        remove(respath);
        fprintf(stderr, "WARNING: could not close %s; it was removed and the "
                        "JSON parts were kept.\n", respath);
        free(present);
        return 0;
    }

    /* ONLY the parts that went in (defect O2). The loop used to run over every
       rank of the run, so a part that was skipped -- unreadable, or belonging
       to a rank that wrote none -- was deleted by a merge that never carried
       it. */
    for (k = 0; k < npresent; ++k) {
        snprintf(part, sizeof(part), "%s/part_id%d.json", dir, present[k]);
        unlink(part);
    }

    free(present);
    return npresent;
}
