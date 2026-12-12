/*
 * ============================================================================
 *  PROTOTYPE HDF5 output for lib_hpcopt   (see output_hdf5.h for the contract)
 * ----------------------------------------------------------------------------
 *  Isolated, opt-in (env HPCOPT_HDF5=1), never disturbs the legacy CSV path.
 *  All HDF5 failures degrade gracefully: on any error this process silently
 *  stops writing so the optimisation run itself can never be destabilised.
 * ============================================================================
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>
#include <unistd.h>
#include <sys/stat.h>
#include <dirent.h>
#include <hdf5.h>

#include <structure_paralleltestbed.h>
#include <method_module/evaluationinterface.h>
#include "csv_table.h"
#include "output_hdf5.h"
#include "output_json.h"
#include "sampling_space.h"
#include "anytime.h"
#include <method_module/shade_np0.h>
#include <method_module/eSS/coshade_collective.h>

/* --------------------------------------------------------------------------
 *  Per-process writer state (one MPI rank == one writer; OpenMP threads == 1
 *  for the BBOB suite, and runs are sequential, so a file-scope singleton is
 *  sufficient. h5out_end() resets everything between runs).
 * -------------------------------------------------------------------------- */
static int     g_checked = 0;      /* env var already inspected?              */
static int     g_enabled = 0;      /* HPCOPT_HDF5 == 1 ?                      */
static int     g_requested = 0;    /* what was asked for, as opposed to what
                                      the last run managed to do              */

static hid_t   g_file    = -1;     /* open part file, or -1                   */
static hid_t   g_d_time  = -1;
static hid_t   g_d_fx    = -1;
static hid_t   g_d_neval = -1;
static hsize_t g_n       = 0;      /* rows written to convergence datasets    */

static int     g_have    = 0;      /* at least one improving point recorded?  */
static int     g_have_x  = 0;      /* ...and did any of them carry a vector?  */
static double  g_best    = DBL_MAX;
static double  g_best_t  = 0.0;
static long    g_best_ne = 0;
static double *g_best_x  = NULL;
static int     g_dim     = 0;
static int     g_idp     = -1;

static char    g_partpath[1600];
static char    g_rundir[1400] = "";   /* explicit run dir (see h5out_set_rundir) */

/* One-time HDF5 library setup: silence the error stack and DISABLE the internal
 * free-list caching. HDF5 1.8.12's free lists (H5FL) corrupt across repeated
 * H5Ocopy/H5Fclose cycles on some nodes -> segfault in H5FL_blk_malloc during
 * the 2nd+ per-run merge. Setting all limits to 0 forces plain malloc/free. */
static int g_h5init = 0;
static void h5_lib_init(void)
{
    if (g_h5init) return;
    g_h5init = 1;
    H5Eset_auto2(H5E_DEFAULT, NULL, NULL);
    H5set_free_list_limits(0, 0, 0, 0, 0, 0);
}

/* -------------------------------------------------------------------------- */
void h5out_configure(int on)
{
    if (on) {                 /* the input field wins when it asks for HDF5 */
        g_enabled = 1;
        g_requested = 1;
        g_checked = 1;
        return;
    }
    /* the input does not ask for it: let the environment decide.  Setting
       g_checked=1 here used to kill HPCOPT_HDF5=1 before h5out_enabled
       ever looked at it. */
    {
        const char *e = getenv("HPCOPT_HDF5");
        g_enabled = (e != NULL && e[0] == '1' && e[1] == '\0');
        g_requested = g_enabled;
        g_checked = 1;
    }
}

int h5out_enabled(void)
{
    if (!g_checked) {
        const char *e = getenv("HPCOPT_HDF5");
        g_enabled = (e != NULL && e[0] == '1' && e[1] == '\0');
        g_checked = 1;
    }
    return g_enabled;
}

/* Was this format ASKED for -- which is not the same question as "is it still
   writing". g_enabled is cleared on any write failure; g_requested is not.
   h5out_merge runs on this predicate (`enabled || requested`), so the caller
   that judges the merge complete has to use the same one, or a run that lost a
   part stops being checked exactly when it matters. */
int h5out_requested(void)
{
    return g_requested || h5out_enabled();
}

void h5out_set_rundir(const char *dir)
{
    /* THE ONE PER-RUN ENTRY POINT BOTH FORMATS SHARE. main_file.c calls this
       and jsonout_set_rundir side by side, on every rank and on every run of
       a suite, before the solver starts -- so it is where the COSHADE
       telemetry of the PREVIOUS run is dropped. It cannot go at the end of
       either writer: h5out_end and jsonout_end both read the records, and
       whichever ran first would leave the other with nothing. It is also
       ahead of the early return below on purpose, because a run with
       <hdf5_output>0</hdf5_output> and <json_output>1</json_output> still
       has to start from an empty record set. */
    coshade_telemetry_reset();

    /* Called once per run, which makes it the place to undo a previous run's
       failure. g_enabled is cleared whenever a file cannot be created or a
       dataset cannot be made, and nothing ever set it back: one bad run in a
       BBOB sweep silently took the rest of the sweep with it. What the input
       asked for does not change between runs, so each run starts from that
       again and fails on its own merits if it is going to. */
    if (g_requested) g_enabled = 1;
    if (!h5out_enabled()) return;
    if (dir == NULL) { g_rundir[0] = '\0'; return; }
    strncpy(g_rundir, dir, sizeof(g_rundir) - 1);
    g_rundir[sizeof(g_rundir) - 1] = '\0';
}

/* -- small helpers --------------------------------------------------------- */
static void write_int_attr(hid_t loc, const char *name, int v)
{
    hid_t s = H5Screate(H5S_SCALAR);
    hid_t a = H5Acreate2(loc, name, H5T_NATIVE_INT, s, H5P_DEFAULT, H5P_DEFAULT);
    if (a >= 0) { H5Awrite(a, H5T_NATIVE_INT, &v); H5Aclose(a); }
    H5Sclose(s);
}

static void write_dbl_attr(hid_t loc, const char *name, double v)
{
    hid_t s = H5Screate(H5S_SCALAR);
    hid_t a = H5Acreate2(loc, name, H5T_NATIVE_DOUBLE, s, H5P_DEFAULT, H5P_DEFAULT);
    if (a >= 0) { H5Awrite(a, H5T_NATIVE_DOUBLE, &v); H5Aclose(a); }
    H5Sclose(s);
}

/* A C `long` and nothing else. The counters this writes -- the seed, the
   evaluation count, the failed evaluations -- are `long` in the structs and in
   the Fortran that feeds them (INTEGER(C_LONG)); H5T_NATIVE_LONG is the type
   that says so, and an int attribute would silently truncate a run that made
   more than 2^31 evaluations. */
static void write_long_attr(hid_t loc, const char *name, long v)
{
    hid_t s = H5Screate(H5S_SCALAR);
    hid_t a = H5Acreate2(loc, name, H5T_NATIVE_LONG, s, H5P_DEFAULT, H5P_DEFAULT);
    if (a >= 0) { H5Awrite(a, H5T_NATIVE_LONG, &v); H5Aclose(a); }
    H5Sclose(s);
}

static void write_str_attr(hid_t loc, const char *name, const char *v)
{
    if (v == NULL) v = "";
    hid_t t = H5Tcopy(H5T_C_S1);
    H5Tset_size(t, strlen(v) + 1);
    H5Tset_strpad(t, H5T_STR_NULLTERM);
    hid_t s = H5Screate(H5S_SCALAR);
    hid_t a = H5Acreate2(loc, name, t, s, H5P_DEFAULT, H5P_DEFAULT);
    if (a >= 0) { H5Awrite(a, t, v); H5Aclose(a); }
    H5Sclose(s);
    H5Tclose(t);
}

/* create a 1-D extensible f64/i64 dataset in group `grp` */
static hid_t make_ext_dataset(hid_t grp, const char *name, hid_t type)
{
    hsize_t dims[1]    = {0};
    hsize_t maxdims[1] = {H5S_UNLIMITED};
    hsize_t chunk[1]   = {64};
    hid_t space = H5Screate_simple(1, dims, maxdims);
    hid_t plist = H5Pcreate(H5P_DATASET_CREATE);
    H5Pset_chunk(plist, 1, chunk);
    hid_t dset = H5Dcreate2(grp, name, type, space, H5P_DEFAULT, plist, H5P_DEFAULT);
    H5Pclose(plist);
    H5Sclose(space);
    return dset;
}

/* append one element to a 1-D extensible dataset already holding g_n rows */
static void append_one(hid_t dset, hid_t mem_type, const void *val)
{
    hsize_t newsize[1] = { g_n + 1 };
    if (H5Dset_extent(dset, newsize) < 0) return;
    hid_t fspace = H5Dget_space(dset);
    hsize_t start[1] = { g_n };
    hsize_t count[1] = { 1 };
    H5Sselect_hyperslab(fspace, H5S_SELECT_SET, start, NULL, count, NULL);
    hid_t mspace = H5Screate_simple(1, count, NULL);
    H5Dwrite(dset, mem_type, mspace, fspace, H5P_DEFAULT, val);
    H5Sclose(mspace);
    H5Sclose(fspace);
}

/* derive the run directory from output_graph = "<dir>/convergence_id<idp>.csv" */
static void derive_rundir(const char *conv_path, char *out, size_t n)
{
    strncpy(out, conv_path ? conv_path : ".", n - 1);
    out[n - 1] = '\0';
    char *slash = strrchr(out, '/');
    if (slash) *slash = '\0';
    else       strncpy(out, ".", n - 1);
}

/* -------------------------------------------------------------------------- */
static void open_part_file(void *exp1_, int nvar)
{
    experiment_total *e = (experiment_total *) exp1_;
    char rundir[1400];

    g_idp = e[0].execution.idp;
    g_dim = nvar;

    if (g_rundir[0] != '\0') {
        strncpy(rundir, g_rundir, sizeof(rundir) - 1);
        rundir[sizeof(rundir) - 1] = '\0';
    } else {
        derive_rundir(e[0].test.output_graph, rundir, sizeof(rundir));
    }
    snprintf(g_partpath, sizeof(g_partpath), "%s/part_id%d.h5", rundir, g_idp);

    h5_lib_init();

    g_file = H5Fcreate(g_partpath, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (g_file < 0) { g_enabled = 0; return; }

    /* root metadata attributes */
    int is_master = (g_idp == 0) ? 1 : 0;
    write_int_attr(g_file, "idp",            g_idp);
    write_int_attr(g_file, "is_master",      is_master);
    write_str_attr(g_file, "benchmark_type", e[0].test.bench.type);
    write_int_attr(g_file, "dim",            e[0].test.bench.dim);
    write_dbl_attr(g_file, "VTR",            e[0].test.VTR);
    write_dbl_attr(g_file, "VTR_default",    e[0].test.VTR_default);
    write_dbl_attr(g_file, "max_eval",       e[0].test.max_eval);
    write_dbl_attr(g_file, "maxtime",        e[0].test.maxtime);
    write_int_attr(g_file, "n_run",          e[0].test.n_run);

    /* /convergence group + extensible datasets */
    hid_t gconv = H5Gcreate2(g_file, "/convergence", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (gconv < 0) { g_enabled = 0; H5Fclose(g_file); g_file = -1; return; }
    g_d_time  = make_ext_dataset(gconv, "time",   H5T_NATIVE_DOUBLE);
    g_d_fx    = make_ext_dataset(gconv, "fx",     H5T_NATIVE_DOUBLE);
    g_d_neval = make_ext_dataset(gconv, "n_eval", H5T_NATIVE_LONG);
    H5Gclose(gconv);

    if (g_d_time < 0 || g_d_fx < 0 || g_d_neval < 0) {
        g_enabled = 0;
        h5out_end(exp1_);
        return;
    }

    g_best_x = (double *) calloc(g_dim > 0 ? g_dim : 1, sizeof(double));
    g_n = 0;
}

/* -------------------------------------------------------------------------- */
void savehdf5point_(void *exp1_, double *fx, double *x, int *nvar,
                    long *n_eval, double *t)
{
    if (exp1_ == NULL || fx == NULL) return;
    /* <log_search> 1: x is the method's point in the sampling space; both writers get its natural image (E). */
    x = hpcopt_sampling_output_point(((experiment_total *) exp1_)->test.bench.sampling, x, nvar ? *nvar : 0);

    /* THE JSON WRITER IS A SECOND, INDEPENDENT CONSUMER OF THIS HOOK, and it
     * is fed FIRST, before the HDF5 guard below. <json_output>1 with
     * <hdf5_output>0 is a legal combination, and this function returns at that
     * guard: a JSON call placed after the H5 append would never see a point in
     * the one configuration where it is the only output there is. The module
     * keeps its own running best and its own improvement test -- the same test
     * as below -- so the two curves are the same curve, and it is a no-op when
     * JSON output is off. It takes no ownership of x. */
    jsonout_record_point(*fx, t ? *t : 0.0, n_eval ? *n_eval : 0L,
                         x, nvar ? *nvar : 0);

    if (!h5out_enabled()) return;

    /* Two callers reach here with different halves of the same point: the
     * methods that track their own best pass the vector, and
     * printiteration_/printiterationcess_ -- the path every method goes through
     * -- know only the value. Neither may lock the other out, so the decisions
     * are separate: a row joins the curve on a genuine improvement, while the
     * best vector is taken from any call that carries one and is no worse than
     * what is already on record. Ordering between the two callers then stops
     * mattering. */
    const int improves  = (!g_have || *fx <  g_best);
    const int carries_x = (x != NULL && (!g_have || *fx <= g_best));
    if (!improves && !carries_x) return;

    if (g_file < 0) {
        open_part_file(exp1_, nvar ? *nvar : 0);
        if (g_file < 0) return;          /* open failed -> disabled */
    }

    if (carries_x && g_best_x && nvar) {
        int d = (*nvar < g_dim) ? *nvar : g_dim;
        /* x is natural here in both variants: the output map at the top of
           this function handed the writers the natural image of the method's
           point (the point itself with <log_search> 0), which is the point the
           objective was given. */
        for (int i = 0; i < d; ++i) g_best_x[i] = x[i];
        g_have_x = 1;
    }

    if (!improves) return;   /* vector refreshed; the curve gains nothing */

    /* update running best */
    g_best    = *fx;
    g_best_t  = t      ? *t      : 0.0;
    g_best_ne = n_eval ? *n_eval : 0;
    g_have    = 1;

    /* append the convergence row and flush for crash-safety */
    {
        double tv = g_best_t;
        double fv = g_best;
        long   nv = g_best_ne;
        append_one(g_d_time,  H5T_NATIVE_DOUBLE, &tv);
        append_one(g_d_fx,    H5T_NATIVE_DOUBLE, &fv);
        append_one(g_d_neval, H5T_NATIVE_LONG,   &nv);
        g_n++;
    }
    H5Fflush(g_file, H5F_SCOPE_GLOBAL);
}

/* --------------------------------------------------------------------------
 *  Embed a legacy numeric CSV (header row + comma-separated doubles) verbatim
 *  into the HDF5 file under `grppath` (intermediate groups auto-created). Each
 *  CSV column becomes a 1-D double dataset named after its header. Missing or
 *  empty files are silently skipped. This guarantees the HDF5 carries exactly
 *  the same data the CSV files hold (gantt / hyper_gantt / percentage / conv).
 * -------------------------------------------------------------------------- */

/* Stores a whole text file as one variable-length string dataset.
 *
 * embed_csv only handles the four comma-separated artifacts. logfile_idN is
 * free-form text and was in neither the HDF5 nor -- once
 * output_drop_detail_files removed it -- on disk. With detail_output=0 that was
 * a straight loss of the human-readable run log, which contradicts the whole
 * point of the single-file mode. */
static void embed_text(hid_t file, const char *dsname, const char *path)
{
    char  *buf;
    hid_t  sp, ty, ds;

    /* The reading half now lives in csv_table.c, which the JSON output
       shares: one reader means the two formats cannot end up carrying
       different bytes for the same file. */
    if (text_file_slurp(path, &buf) < 0) return;

    sp = H5Screate(H5S_SCALAR);
    ty = H5Tcopy(H5T_C_S1);
    if (sp >= 0 && ty >= 0 && H5Tset_size(ty, H5T_VARIABLE) >= 0) {
        ds = H5Dcreate2(file, dsname, ty, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        if (ds >= 0) {
            const char *p = buf;
            H5Dwrite(ds, ty, H5S_ALL, H5S_ALL, H5P_DEFAULT, &p);
            H5Dclose(ds);
        }
    }
    if (ty >= 0) H5Tclose(ty);
    if (sp >= 0) H5Sclose(sp);
    free(buf);
}

static void embed_csv(hid_t file, const char *grppath, const char *csvpath)
{
    csv_table t;
    hid_t     lcpl, g;
    int       c;

    /* The parsing half now lives in csv_table.c, shared with the JSON output --
       same column cap, same trimming, same 0.0 fill for a short row -- so that
       "the JSON carries exactly what the HDF5 carries" is a property of the code
       rather than of two parsers agreeing by luck. */
    if (csv_table_read(csvpath, &t) != 0) return;

    lcpl = H5Pcreate(H5P_LINK_CREATE);
    H5Pset_create_intermediate_group(lcpl, 1);
    g = H5Gcreate2(file, grppath, lcpl, H5P_DEFAULT, H5P_DEFAULT);
    H5Pclose(lcpl);
    if (g >= 0) {
        hsize_t dd[1] = { (hsize_t) t.nrows };
        for (c = 0; c < t.ncol; c++) {
            hid_t sp = H5Screate_simple(1, dd, NULL);
            hid_t ds = H5Dcreate2(g, t.names[c], H5T_NATIVE_DOUBLE, sp,
                                  H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            if (ds >= 0) {
                if (t.nrows > 0)
                    H5Dwrite(ds, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, t.cols[c]);
                H5Dclose(ds);
            }
            H5Sclose(sp);
        }
        H5Gclose(g);
    }
    csv_table_free(&t);
}

/* One fixed-size 1-D dataset of n elements of `type`, possibly empty. 1 when
   it was created and written, 0 otherwise. */
static int write_1d(hid_t grp, const char *name, hid_t type, size_t n, const void *buf)
{
    hsize_t d[1] = { (hsize_t) n };
    hid_t   sp = H5Screate_simple(1, d, NULL);
    hid_t   ds;
    int     ok = 0;
    if (sp < 0) return 0;
    ds = H5Dcreate2(grp, name, type, sp, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (ds >= 0) {
        ok = (n == 0 || H5Dwrite(ds, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0);
        if (H5Dclose(ds) < 0) ok = 0;
    }
    H5Sclose(sp);
    return ok;
}

/* /anytime: the rows of this process's anytime record (src/output/anytime.c),
   every new best at the moment it was evaluated, on the method's clock. The
   three datasets of one length, possibly 0 (a saCeSS master evaluates
   nothing). Absent when the record is off -- a problem with nonlinear
   constraints -- which results.json says with "anytime": null. The merge
   copies it into /worker_N with every other group of the part. */
static void write_anytime_group(hid_t file)
{
    const double *t, *fx;
    const long   *ne;
    size_t        n;
    hid_t         g;

    if (!hpcopt_anytime_active()) return;
    n = hpcopt_anytime_records(&t, &ne, &fx);
    g = H5Gcreate2(file, "/anytime", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (g >= 0) {
        int ok;
        ok  = write_1d(g, "time",   H5T_NATIVE_DOUBLE, n, t);
        ok &= write_1d(g, "n_eval", H5T_NATIVE_LONG,   n, ne);
        ok &= write_1d(g, "fx",     H5T_NATIVE_DOUBLE, n, fx);
        if (H5Gclose(g) >= 0 && ok) return;
    }
    /* The rows are not in this part, so not in results.h5 either: the record's
       text file has to outlive the drop (hpcopt_anytime_complete, main_file.c). */
    fprintf(stderr, "WARNING: the anytime record could not be written to rank %d's results.h5 part; "
                    "its text file anytime_id%d.csv is kept.\n", g_idp, g_idp);
    fflush(stderr);
    hpcopt_anytime_mark_incomplete();
}

/* -------------------------------------------------------------------------- */
void h5out_end(void *exp1_)
{
    experiment_total *e = (experiment_total *) exp1_;

    /* This process' file is opened LAZILY, and only from savehdf5point_, which
     * also returns early when the point does not improve on the process' own
     * best. A process that never records an improvement ended up with no
     * part_idN.h5, and then h5out_merge found nothing to copy: results.h5 came
     * out with the root group and nothing inside.
     *
     * This is not a corner case. In the shcmp campaign it was 5 runs out of 12,
     * same binary and same configuration, with no warning at all: an 888-byte
     * file that looks like a result. The master, which in sacess coordinates and
     * does not always improve on its own, is the first candidate to be left
     * without a part file.
     *
     * So the file is created here if it does not exist yet. It ends up with an
     * empty /convergence, which is the truth about that run, rather than with
     * nothing at all. */
    if (g_file < 0 && h5out_enabled() && e != NULL) {
        open_part_file(exp1_, e[0].test.bench.dim);
    }

    if (g_file >= 0) {
        /* embed the legacy CSVs written by this process for this run, verbatim */
        if (e) {
            /* In sacess the master coordinates and writes no convergence csv,
               which is where the idp!=0 test came from. It is not true of every
               method -- CeSS and hyper do write one on rank 0 -- and it cost
               that file its curve. embed_csv already does nothing when the file
               is absent, so asking is enough. */
            embed_csv(g_file, "/csv/convergence", (char *) e[0].test.output_graph);
            embed_csv(g_file, "/csv/gantt",       (char *) e[0].test.output_gant_log);
            embed_csv(g_file, "/csv/hyper_gantt",  (char *) e[0].test.hyper_log);
            if (g_idp == 0)
                embed_csv(g_file, "/csv/percentage", (char *) e[0].test.log_percentage);
            /* the logfile is not a CSV, but it is the only human-readable
               account of the run and output_drop_detail_files removes it */
            embed_text(g_file, "/log", (char *) e[0].test.log_output);
        }
        /* write the /best group from the running best (if any point recorded) */
        if (g_have) {
            hid_t gb = H5Gcreate2(g_file, "/best", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            if (gb >= 0) {
                hid_t ss = H5Screate(H5S_SCALAR);
                hid_t d;
                d = H5Dcreate2(gb, "fx", H5T_NATIVE_DOUBLE, ss, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
                if (d >= 0) { H5Dwrite(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &g_best);   H5Dclose(d); }
                d = H5Dcreate2(gb, "time", H5T_NATIVE_DOUBLE, ss, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
                if (d >= 0) { H5Dwrite(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &g_best_t); H5Dclose(d); }
                d = H5Dcreate2(gb, "n_eval", H5T_NATIVE_LONG, ss, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
                if (d >= 0) { H5Dwrite(d, H5T_NATIVE_LONG, H5S_ALL, H5S_ALL, H5P_DEFAULT, &g_best_ne);  H5Dclose(d); }
                H5Sclose(ss);

                if (g_have_x && g_dim > 0 && g_best_x) {
                    hsize_t xd[1] = { (hsize_t) g_dim };
                    hid_t xs = H5Screate_simple(1, xd, NULL);
                    d = H5Dcreate2(gb, "x", H5T_NATIVE_DOUBLE, xs, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
                    if (d >= 0) { H5Dwrite(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, g_best_x); H5Dclose(d); }
                    H5Sclose(xs);
                }
                H5Gclose(gb);
            }
        }
        write_anytime_group(g_file);
        /* -- the COSHADE telemetry groups (task 9) -------------------------
           Written ONLY when the method recorded something, which is what
           keeps a saCeSS results.h5 byte for byte what it was: saCeSS calls
           neither record function, both accessors answer 0, and neither
           group is created. */
        {
            const double *rows;
            int nrows, rc[4];

            if (coshade_telemetry_settings(&rows, &nrows)) {
                hid_t gs = H5Gcreate2(g_file, "/settings", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
                if (gs >= 0) {
                    hsize_t d[2] = { (hsize_t) nrows, (hsize_t) COSHADE_SETTINGS_NCOL };
                    hid_t sp = H5Screate_simple(2, d, NULL);
                    hid_t ds = H5Dcreate2(gs, "rows", H5T_NATIVE_DOUBLE, sp,
                                          H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
                    if (ds >= 0) {
                        H5Dwrite(ds, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, rows);
                        H5Dclose(ds);
                    }
                    H5Sclose(sp);
                    /* What the 15 columns are, next to the numbers. The JSON
                       says the same thing as a list of names; one string and
                       one list of the same names is the documented shape. */
                    write_str_attr(gs, "columns", COSHADE_SETTINGS_COLUMNS);
                    H5Gclose(gs);
                }
            }
            if (coshade_telemetry_reception(rc)) {
                static const char *names[4] = { "lineage", "worst", "discard", "sent" };
                hid_t gr = H5Gcreate2(g_file, "/reception", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
                if (gr >= 0) {
                    hid_t ss = H5Screate(H5S_SCALAR);
                    int k;
                    for (k = 0; k < 4; ++k) {
                        hid_t ds = H5Dcreate2(gr, names[k], H5T_NATIVE_INT, ss,
                                              H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
                        if (ds >= 0) {
                            H5Dwrite(ds, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &rc[k]);
                            H5Dclose(ds);
                        }
                    }
                    H5Sclose(ss);
                    H5Gclose(gr);
                }
            }
        }
        if (g_d_time  >= 0) H5Dclose(g_d_time);
        if (g_d_fx    >= 0) H5Dclose(g_d_fx);
        if (g_d_neval >= 0) H5Dclose(g_d_neval);
        H5Fclose(g_file);
    }

    /* reset for the next run */
    if (g_best_x) { free(g_best_x); g_best_x = NULL; }
    g_file = g_d_time = g_d_fx = g_d_neval = -1;
    g_n = 0;
    g_have = 0;
    g_have_x = 0;
    g_best = DBL_MAX;
    g_best_t = 0.0;
    g_best_ne = 0;
    g_dim = 0;
    g_idp = -1;
}

/* copy one scalar int/double attribute from src root to dst group, if present */
static void copy_int_attr(hid_t src, hid_t dst, const char *name)
{
    if (H5Aexists(src, name) <= 0) return;
    hid_t a = H5Aopen(src, name, H5P_DEFAULT);
    if (a < 0) return;
    int v = 0;
    H5Aread(a, H5T_NATIVE_INT, &v);
    H5Aclose(a);
    write_int_attr(dst, name, v);
}

static void copy_dbl_attr(hid_t src, hid_t dst, const char *name)
{
    if (H5Aexists(src, name) <= 0) return;
    hid_t a = H5Aopen(src, name, H5P_DEFAULT);
    if (a < 0) return;
    double v = 0.0;
    H5Aread(a, H5T_NATIVE_DOUBLE, &v);
    H5Aclose(a);
    write_dbl_attr(dst, name, v);
}

static void copy_str_attr(hid_t src, hid_t dst, const char *name)
{
    if (H5Aexists(src, name) <= 0) return;
    hid_t a = H5Aopen(src, name, H5P_DEFAULT);
    if (a < 0) return;
    hid_t t = H5Aget_type(a);
    size_t sz = H5Tget_size(t);
    char *buf = (char *) calloc(sz + 1, 1);
    if (buf) {
        H5Aread(a, t, buf);
        buf[sz] = '\0';
        write_str_attr(dst, name, buf);
        free(buf);
    }
    H5Tclose(t);
    H5Aclose(a);
}

/* Manual deep copy (avoids H5Ocopy, which segfaults in HDF5 1.8.12 on repeated
 * per-run merges on the compute nodes). Copies one dataset by value. */
static void copy_dataset(hid_t src_loc, hid_t dst_loc, const char *name)
{
    hid_t sds = H5Dopen2(src_loc, name, H5P_DEFAULT);
    if (sds < 0) return;
    hid_t tp = H5Dget_type(sds);
    hid_t sp = H5Dget_space(sds);
    hssize_t np = H5Sget_simple_extent_npoints(sp);
    size_t esz = H5Tget_size(tp);
    void *buf = malloc((np > 0 ? (size_t) np : 1) * esz);
    if (buf && np > 0)
        H5Dread(sds, tp, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf);
    /* THE SOURCE DATASPACE CANNOT BE REUSED AS IS. The /convergence datasets are
     * created extensible (maxdims = H5S_UNLIMITED) because they grow during the
     * run, and HDF5 REQUIRES a chunked layout for unlimited maxdims. Handing
     * that dataspace to H5Dcreate2 with the default DCPL -- which is contiguous
     * -- makes the call FAIL. And since the result was not checked, it failed
     * SILENTLY: the merge skipped the dataset, deleted the part files and left a
     * results.h5 with no /worker_N/convergence. This happened on 100% of the
     * runs; /csv and /best only survived because their dimensions are fixed.
     *
     * In the merged file the data no longer grows, so it is created with FIXED
     * dimensions (whatever the source has now). For scalars the source dataspace
     * is reused, as it does not have this problem. */
    hid_t sp_dst = sp;
    int rank = H5Sget_simple_extent_ndims(sp);
    hsize_t dims_fixed[H5S_MAX_RANK];
    if (rank > 0 && H5Sget_simple_extent_dims(sp, dims_fixed, NULL) >= 0) {
        hid_t tmp = H5Screate_simple(rank, dims_fixed, NULL);   /* maxdims = dims */
        if (tmp >= 0) sp_dst = tmp;
    }

    hid_t dds = H5Dcreate2(dst_loc, name, tp, sp_dst, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (dds >= 0) {
        if (np > 0) H5Dwrite(dds, tp, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf);
        H5Dclose(dds);
    } else {
        /* Never lose anything silently again. */
        static int warned_cp = 0;
        if (!warned_cp) {
            warned_cp = 1;
            fprintf(stderr, "WARNING: the HDF5 merge could not create the "
                    "dataset '%s' in the final file; that data is lost.\n",
                    name);
        }
    }
    if (sp_dst != sp) H5Sclose(sp_dst);
    /* For a variable-length type -- /log is one, a whole logfile as a single
       string -- H5Dread allocated the body of the data as well as the pointer
       to it, and free() releases only the pointer. Once per worker per merge. */
    if (buf && np > 0 && H5Tis_variable_str(tp) > 0)
        H5Dvlen_reclaim(tp, sp, H5P_DEFAULT, buf);
    free(buf);
    H5Sclose(sp);
    H5Tclose(tp);
    H5Dclose(sds);
}

/* Copy every attribute of one object onto another, by value.
 *
 * deep_copy_group used to carry groups and datasets and nothing else, and
 * that was invisible for as long as no group below the root of a part file
 * had an attribute -- the root's are copied by name in h5out_merge. /settings
 * carries its column names as one, so an attribute below the root now exists
 * and a merge that dropped it would leave results.h5 without the only thing
 * that says what the 15 columns of /settings/rows mean, while results.json
 * kept its `columns` list: the two formats would stop agreeing. A part with
 * no such attribute copies nothing, which is why every existing file comes
 * out of the merge exactly as before. */
static void copy_all_attrs(hid_t src, hid_t dst)
{
    H5O_info_t oi;
    hsize_t    i;

    if (H5Oget_info(src, &oi) < 0) return;
    for (i = 0; i < (hsize_t) oi.num_attrs; ++i) {
        char     name[256];
        hid_t    sa, tp, sp, da;
        hssize_t np;
        void    *buf;

        sa = H5Aopen_by_idx(src, ".", H5_INDEX_NAME, H5_ITER_INC, i,
                            H5P_DEFAULT, H5P_DEFAULT);
        if (sa < 0) continue;
        if (H5Aget_name(sa, sizeof(name), name) < 0) { H5Aclose(sa); continue; }
        tp = H5Aget_type(sa);
        sp = H5Aget_space(sa);
        np = H5Sget_simple_extent_npoints(sp);
        buf = malloc((np > 0 ? (size_t) np : 1) * H5Tget_size(tp));
        if (buf != NULL && H5Aread(sa, tp, buf) >= 0) {
            da = H5Acreate2(dst, name, tp, sp, H5P_DEFAULT, H5P_DEFAULT);
            if (da >= 0) { H5Awrite(da, tp, buf); H5Aclose(da); }
        }
        /* Same trap copy_dataset documents: for a variable-length type
           H5Aread allocated the bodies as well as the pointers, and free()
           releases only the pointers. No attribute this library writes is
           one today; the reclaim is here so that the first one that is does
           not leak on every worker of every merge. */
        if (buf != NULL && np > 0 && H5Tis_variable_str(tp) > 0)
            H5Dvlen_reclaim(tp, sp, H5P_DEFAULT, buf);
        free(buf);
        H5Sclose(sp);
        H5Tclose(tp);
        H5Aclose(sa);
    }
}

/* Recursively copy every group/dataset under src_gid into dst_gid. */
static void deep_copy_group(hid_t src_gid, hid_t dst_gid)
{
    H5G_info_t gi;
    if (H5Gget_info(src_gid, &gi) < 0) return;
    for (hsize_t i = 0; i < gi.nlinks; i++) {
        char name[256];
        ssize_t n = H5Lget_name_by_idx(src_gid, ".", H5_INDEX_NAME, H5_ITER_INC,
                                       i, name, sizeof(name), H5P_DEFAULT);
        if (n <= 0) continue;
        H5O_info_t oi;
        if (H5Oget_info_by_name(src_gid, name, &oi, H5P_DEFAULT) < 0) continue;
        if (oi.type == H5O_TYPE_GROUP) {
            hid_t sg = H5Gopen2(src_gid, name, H5P_DEFAULT);
            hid_t dg = H5Gcreate2(dst_gid, name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            if (sg >= 0 && dg >= 0) { copy_all_attrs(sg, dg); deep_copy_group(sg, dg); }
            if (dg >= 0) H5Gclose(dg);
            if (sg >= 0) H5Gclose(sg);
        } else if (oi.type == H5O_TYPE_DATASET) {
            copy_dataset(src_gid, dst_gid, name);
        }
    }
}

/* -- the two run-wide blocks, written only into the merged file ------------- */

/* The configuration, as root attributes. Every field is the same on every rank,
 * which is why it is here and not in the parts; results.json carries exactly
 * these as its "run" object (output_json.c: write_run_block). The seven fields
 * the parts already carry are repeated here on purpose -- the root attribute
 * set IS the run block, so nobody has to open /worker_0 to learn what was run,
 * and the two formats answer the same question with the same names. */
static void write_run_attrs(hid_t dst, const experiment_total *e)
{
    const char *method = NULL;
    const char *lsolver = NULL;
    const char *lsolvers = NULL;

    if (e->methodScatterSearch != NULL) {
        method = e->methodScatterSearch->eSSversion;
        if (e->methodScatterSearch->loptions != NULL) {
            lsolver = e->methodScatterSearch->loptions->solver;
            /* The roulette pair (shade, coshade), "a,b" as the parser stored
               it: with an empty <solver> it is what the local search drew
               from, and the COSHADE /settings rows number its two names.
               "" for a fixed solver. */
            lsolvers = e->methodScatterSearch->loptions->local_solvers;
        }
    }

    write_str_attr(dst, "format",         "hpcopt-results/1");
    write_str_attr(dst, "benchmark_type", e->test.bench.type);
    write_int_attr(dst, "dim",            e->test.bench.dim);
    write_dbl_attr(dst, "VTR",            e->test.VTR);
    write_dbl_attr(dst, "VTR_default",    e->test.VTR_default);
    write_dbl_attr(dst, "max_eval",       e->test.max_eval);
    write_dbl_attr(dst, "maxtime",        e->test.maxtime);
    write_int_attr(dst, "n_run",          e->test.n_run);
    write_long_attr(dst, "seed",          e->test.seed_user);
    write_str_attr(dst, "method",         method);
    write_str_attr(dst, "local_solver",   lsolver);
    write_str_attr(dst, "local_solvers",  lsolvers);
    /* <log_search>: 1 when ScatterSearch/shade searched the sampling space itself;
       every x of the file is natural either way. */
    write_int_attr(dst, "log_search",     e->test.log_search);
    write_str_attr(dst, "input_file",     e->test.namexml);
    write_str_attr(dst, "output_dir",     e->test.output_path);
    write_int_attr(dst, "nproc",          e->execution.NPROC);
    write_int_attr(dst, "log_scale",      e->test._log);
    /* 1 when some variable is shifted for SAMPLING (a log variable with
       lb < 0); no point is ever stored shifted. */
    write_int_attr(dst, "translation",    hpcopt_sampling_any_shift(e->test.bench.sampling));
    /* HPCOPT_SHADE_NP0 (experimental): the initial population shade took from
       the environment. Only when it did -- absent, the 18*nvar rule held -- so
       a run with the variable unset writes the attribute set it always did. */
    if (hpcopt_shade_np0_applied() > 0)
        write_int_attr(dst, "shade_np0", hpcopt_shade_np0_applied());
}

/* One scalar dataset of the given native type in /global. */
static void write_scalar_dset(hid_t grp, const char *name, hid_t type,
                              const void *val)
{
    hid_t s = H5Screate(H5S_SCALAR);
    hid_t d = H5Dcreate2(grp, name, type, s, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (d >= 0) { H5Dwrite(d, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, val); H5Dclose(d); }
    H5Sclose(s);
}

/* The run's answer, as the result struct holds it once updateresultsess_ has
 * reduced every process into it.
 *
 * `x` is in the PROBLEM's space, like every point the search holds, so it is
 * directly comparable with /worker_N/best/x.
 *
 * DBL_MAX IS WRITTEN AS DBL_MAX, not as a marker and not as a NaN. fx is
 * DBL_MAX exactly when no evaluation produced a usable value, and time_vtr is
 * DBL_MAX exactly when the target was never reached; both are f64 datasets and
 * HDF5 spells DBL_MAX perfectly well, so the value is stored as it is and the
 * reader tests it the same way printresults_end does. results.json writes null
 * in those two places because JSON has no way to spell it -- that is the one
 * documented difference between the two files. */
static void write_global_group(hid_t dst, const result_solver *g,
                               const experiment_total *e)
{
    hid_t grp = H5Gcreate2(dst, "/global", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (grp < 0) return;

    write_scalar_dset(grp, "fx",         H5T_NATIVE_DOUBLE, &g->best_value);
    write_scalar_dset(grp, "n_eval",     H5T_NATIVE_LONG,   &g->eval_value);
    write_scalar_dset(grp, "time",       H5T_NATIVE_DOUBLE, &g->time_value);
    write_scalar_dset(grp, "time_vtr",   H5T_NATIVE_DOUBLE, &g->time_vtr_value);
    write_scalar_dset(grp, "iterations", H5T_NATIVE_DOUBLE, &g->iterations_value);
    write_scalar_dset(grp, "totaltime",  H5T_NATIVE_DOUBLE, &g->totaltime);
    /* reduced across the processes and broadcast back by updateresultsess_, so
       this is the run-wide count and not rank 0's own */
    write_scalar_dset(grp, "fail_evals", H5T_NATIVE_LONG,   &e->execution.failevals);

    if (g->bestx_value != NULL && e->test.bench.dim > 0) {
        hsize_t xd[1] = { (hsize_t) e->test.bench.dim };
        hid_t   xs = H5Screate_simple(1, xd, NULL);
        hid_t   d  = H5Dcreate2(grp, "x", H5T_NATIVE_DOUBLE, xs,
                                H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        if (d >= 0) {
            H5Dwrite(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT,
                     g->bestx_value);
            H5Dclose(d);
        }
        H5Sclose(xs);
    }
    H5Gclose(grp);
}

/* -------------------------------------------------------------------------- */
int h5out_merge(const char *rundir, int nproc, const result_solver *global,
                const experiment_total *exp)
{
    char  respath[1600];
    char  part[1600];
    int  *present;
    int   npresent = 0;
    int   merged = 0;
    int   idp, k;
    hid_t dst;

    /* g_requested as well as g_enabled: a rank 0 whose own part could not be
       written has g_enabled cleared, and the workers' parts are still on disk
       waiting to be merged. What the input asked for is what decides. */
    if (!h5out_enabled() && !g_requested) return 0;
    if (rundir == NULL || global == NULL || exp == NULL) return 0;
    if (nproc < 1) nproc = 1;

    /* DEFECT O1. results.h5 used to be CREATED FIRST and filled afterwards, so
       a run where no rank produced a part -- or where every part failed to open
       -- left an 888-byte file with a root group and nothing in it. It looks
       like a result, it is named like a result, and output_drop_detail_files was
       then invited to delete the CSVs that held the only real data. Nothing is
       created until there is something to put in it. */
    present = (int *) malloc((size_t) nproc * sizeof(int));
    if (present == NULL) return 0;
    for (idp = 0; idp < nproc; ++idp) {
        snprintf(part, sizeof(part), "%s/part_id%d.h5", rundir, idp);
        if (access(part, F_OK) == 0) present[npresent++] = idp;
    }
    if (npresent == 0) { free(present); return 0; }

    snprintf(respath, sizeof(respath), "%s/results.h5", rundir);

    h5_lib_init();

    dst = H5Fcreate(respath, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (dst < 0) { free(present); return 0; }

    for (k = 0; k < npresent; ++k) {
        hid_t src, grp, sroot;
        char  gname[64];

        idp = present[k];
        snprintf(part, sizeof(part), "%s/part_id%d.h5", rundir, idp);

        src = H5Fopen(part, H5F_ACC_RDONLY, H5P_DEFAULT);
        if (src < 0) { present[k] = -1; continue; }   /* not merged: not deleted */

        snprintf(gname, sizeof(gname), "worker_%d", idp);
        grp = H5Gcreate2(dst, gname, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        if (grp >= 0) {
            /* replicate the root metadata as attributes on the worker group */
            copy_int_attr(src, grp, "idp");
            copy_int_attr(src, grp, "is_master");
            copy_str_attr(src, grp, "benchmark_type");
            copy_int_attr(src, grp, "dim");
            copy_dbl_attr(src, grp, "VTR");
            copy_dbl_attr(src, grp, "VTR_default");
            copy_dbl_attr(src, grp, "max_eval");
            copy_dbl_attr(src, grp, "maxtime");
            copy_int_attr(src, grp, "n_run");
            /* copy all data groups (convergence/best/csv) by value */
            sroot = H5Gopen2(src, "/", H5P_DEFAULT);
            if (sroot >= 0) { deep_copy_group(sroot, grp); H5Gclose(sroot); }
            H5Gclose(grp);
            merged++;
        } else {
            present[k] = -1;                          /* not merged: not deleted */
        }
        H5Fclose(src);
    }

    if (merged == 0) {
        /* Every part that was there failed to open. Same rule as above: no
           empty file is left behind pretending to be a result. */
        H5Fclose(dst);
        H5garbage_collect();
        unlink(respath);
        free(present);
        return 0;
    }

    write_run_attrs(dst, exp);
    write_global_group(dst, global, exp);
    write_int_attr(dst, "num_workers", merged);
    H5Fclose(dst);
    H5garbage_collect();   /* release internal caches between per-run merges */

    /* DEFECT O2: ONLY the parts that went in. The loop used to run over every
       rank of the run and delete any part_id<N>.h5 it found, so a part that had
       been skipped -- unreadable, or from a rank of a previous run sharing the
       directory -- was deleted by a merge that never carried it. */
    for (k = 0; k < npresent; ++k) {
        if (present[k] < 0) continue;
        snprintf(part, sizeof(part), "%s/part_id%d.h5", rundir, present[k]);
        unlink(part);
    }

    free(present);
    return merged;
}
