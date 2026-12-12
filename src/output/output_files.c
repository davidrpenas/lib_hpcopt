/*
 * ============================================================================
 *  Output files that belong to no single format.  (see output_files.h)
 * ----------------------------------------------------------------------------
 *  THIS UNIT MUST NOT INCLUDE hdf5.h, AND MUST NOT NAME AN HDF5 SYMBOL.
 *  output_hdf5.c is compiled against the embedded 1.8.12 headers by a rule of
 *  its own in the Makefile, while everything else in src/output sees the
 *  module 1.12.1 ones. What both formats need therefore has to live outside
 *  that translation unit, or it can only be reached from code compiled against
 *  the wrong pair of headers.
 *
 *  What lives here is the bookkeeping around the merges rather than either
 *  merge: the removal of the detail files once they are safely inside
 *  results.h5 or results.json. All of it is keyed on plain paths and stat(),
 *  and it knows nothing about what is inside either file.
 * ============================================================================
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include "output_files.h"

/* See the header: this is the before-picture, and without it a rank that was
   merged and a rank that never wrote a part look the same afterwards. */
void output_scan_parts(const char *rundir, int nproc, const char *part_ext,
                       unsigned char *present)
{
    char path[1600];
    struct stat st;
    int k;

    if (present == NULL || rundir == NULL || part_ext == NULL) return;
    if (nproc < 1) nproc = 1;
    for (k = 0; k < nproc; ++k) {
        snprintf(path, sizeof(path), "%s/part_id%d%s", rundir, k, part_ext);
        present[k] = (stat(path, &st) == 0) ? 1u : 0u;
    }
}

/* ONE LINE, ON stderr, NAMING THE RANKS WHOSE DATA IS IN NO MERGED FILE.
   A merge that took some parts and not others is not a failure the caller can
   see in the return value, which is a count -- and it is precisely the case
   where dropping the detail files destroys the only copy of what is missing.
   The caller keeps the files; this says which ranks are affected, so the run
   leaves a record of what the merged file does not hold rather than a merged
   file that quietly holds less than its num_workers claims. */
void output_report_partial_merge(const char *rundir, int nproc,
                                 const char *part_ext, const char *merged_name,
                                 const unsigned char *before, int merged)
{
    char path[1600];
    struct stat st;
    int k, named = 0;

    if (rundir == NULL || merged_name == NULL || part_ext == NULL) return;
    if (nproc < 1) nproc = 1;
    if (merged >= nproc) return;

    fprintf(stderr, "[WARN] %s/%s: merged %d of %d ranks; the detail files are"
                    " kept", rundir, merged_name, merged, nproc);
    if (before != NULL) {
        for (k = 0; k < nproc; ++k) {
            int now;
            snprintf(path, sizeof(path), "%s/part_id%d%s", rundir, k, part_ext);
            now = (stat(path, &st) == 0);
            if (before[k] && !now) continue;          /* merged, then removed */
            fprintf(stderr, "%s rank %d (%s)", named ? "," : ", missing:", k,
                    before[k] ? "part kept, not merged" : "no part written");
            named = 1;
        }
    }
    fputc('\n', stderr);
    fflush(stderr);
}


/* Deletes the per-run artifacts that are now inside a merged file.
 *
 * THE CALLER MUST HAVE ESTABLISHED THAT THE MERGE WAS COMPLETE. The stat()
 * below proves a merged file exists, not that every rank is in it; see
 * merge_and_drop_outputs in main_file.c, which is the one caller.
 *
 * Three things this got wrong when it went in, all found by the 2026-08-29
 * re-audit:
 *
 *  - IT DELETED WITHOUT CHECKING THE MERGE WORKED. A merge can fail outright
 *    and can also merge zero workers. With detail_output=0 that combination
 *    wiped the CSVs and left nothing at all. The caller now only reaches this
 *    after a merge that came back with at least one worker, and the merged file
 *    is re-checked here as well.
 *
 * The merged file it looks for is results.h5 OR results.json. The CSVs are
 * embedded in both formats and either one on its own is a complete record of
 * the run, so requiring the HDF5 specifically would have made the drop a silent
 * no-op for a <json_output>1 <hdf5_output>0 run -- exactly the configuration
 * the single-file mode exists for.
 *
 *  - IT MATCHED BY PREFIX. "result" also matches results_old.h5, and
 *    "convergence_id" matches a previous run that shares the directory. Names
 *    are now matched exactly against the set this run generates, for the ranks
 *    of this run.
 *
 *  - IT DELETED logfile_idN AND result, WHICH ARE NOT IN THE HDF5. Only the
 *    four CSVs were ever embedded. The logfile is now stored as /log by
 *    embed_text, so it is safe to remove; `result` is not embedded and is left
 *    alone.
 *
 * The .m companions are generated plot scripts, derived from the CSVs that are
 * inside the file, so they go too. So does anytime_idN.csv, the flushed copy of
 * the anytime record that a run killed before its merge leaves behind: the
 * merged files carry its rows (/worker_N/anytime, "anytime") -- unless
 * keep_anytime says they do not hold every rank's whole record (a row the memory
 * could not take, a part that could not be written: main_file.c asks
 * hpcopt_anytime_complete on every rank), and then the text files stay as the
 * only copy of the missing rows. Returns how many files were removed. */
int output_drop_detail_files(const char *rundir, int nproc, int keep_anytime)
{
    char path[1600];
    struct stat st;
    int removed = 0;
    int idp;

    if (rundir == NULL) return 0;

    /* never delete anything unless a merged file is really there */
    {
        int have = 0;
        snprintf(path, sizeof(path), "%s/results.h5", rundir);
        if (stat(path, &st) == 0 && st.st_size > 0) have = 1;
        if (!have) {
            snprintf(path, sizeof(path), "%s/results.json", rundir);
            if (stat(path, &st) == 0 && st.st_size > 0) have = 1;
        }
        if (!have) return 0;
    }

    if (nproc < 1) nproc = 1;
    for (idp = 0; idp < nproc; ++idp) {
        const char *fmt[] = {
            "%s/convergence_id%d.csv", "%s/convergence_id%d.m",
            "%s/gantt_id%d.csv",
            "%s/hyper_gantt_id%d.csv",
            "%s/percentage_id%d.csv", "%s/percentage_id%d.m",
            "%s/logfile_id%d"          /* stored as /log */
        };
        size_t k;
        for (k = 0; k < sizeof(fmt) / sizeof(fmt[0]); ++k) {
            snprintf(path, sizeof(path), fmt[k], rundir, idp);
            if (unlink(path) == 0) removed++;
        }
        if (!keep_anytime) {       /* stored as /anytime and "anytime" */
            snprintf(path, sizeof(path), "%s/anytime_id%d.csv", rundir, idp);
            if (unlink(path) == 0) removed++;
        }
    }
    /* the one file with no rank in its name */
    snprintf(path, sizeof(path), "%s/gantt.m", rundir);
    if (unlink(path) == 0) removed++;

    return removed;
}
