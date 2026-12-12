#ifndef OUTPUT_FILES_H
#define OUTPUT_FILES_H

/*
 * ============================================================================
 *  Output files that belong to no single format.
 * ----------------------------------------------------------------------------
 *  results.h5 and results.json embed the same per-rank CSVs and the same
 *  logfile, so "are the detail files safe to remove now" is not a question
 *  about either format. It used to be answered inside the HDF5 translation
 *  unit, under the name h5out_drop_detail_files, which put a decision keyed on
 *  results.json inside the one file in src/output that is compiled against the
 *  embedded HDF5 1.8.12 headers. It lives here instead, with nothing but
 *  <stdio.h>, <stdlib.h>, <string.h>, <sys/stat.h> and <unistd.h> behind it.
 * ============================================================================
 */

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Records which per-rank parts are on disk, one byte per rank:
 * present[k] == 1 when <rundir>/part_id<k><part_ext> exists.
 *
 * CALL IT BEFORE THE MERGE. A merge unlinks exactly the parts it took, so this
 * picture and the state afterwards are together what tells a rank that was
 * merged (there, then gone) apart from a rank that never wrote a part (absent
 * both times) and from one the merge skipped (there both times). Afterwards
 * the three are one indistinguishable absence.
 *
 * `present` must have room for `nproc` bytes. A NULL array is ignored, so a
 * caller whose allocation failed can carry on without the report.
 */
void output_scan_parts(const char *rundir, int nproc, const char *part_ext,
                       unsigned char *present);

/*
 * One line on stderr naming the ranks whose data reached no merged file, for a
 * merge that came back with fewer parts than there are ranks. `before` is the
 * array output_scan_parts filled beforehand; NULL reports the counts only.
 * Does nothing when merged >= nproc.
 */
void output_report_partial_merge(const char *rundir, int nproc,
                                 const char *part_ext, const char *merged_name,
                                 const unsigned char *before, int merged);

/*
 * Removes the per-run artifacts that are now inside the merged file, keeping
 * the merged file itself. ONLY call it when EVERY rank of the run went into a
 * merged file. It refuses to delete anything unless results.h5 or
 * results.json is there and non-empty, but that test cannot tell a complete
 * merge from a partial one, and a partial merge is exactly the case where
 * these files are the only remaining copy of the missing ranks output.
 * The caller owns that decision; this function cannot make it.
 * `nproc` bounds the ranks whose files are matched, by exact name, so a
 * previous run sharing the directory is left alone. `keep_anytime` non-zero
 * keeps every anytime_id<N>.csv: the merged files do not hold every rank's
 * whole anytime record (main_file.c reduces hpcopt_anytime_complete over the
 * ranks), and the text files are the only copy of the missing rows.
 * Returns how many files it dropped.
 */
int  output_drop_detail_files(const char *rundir, int nproc, int keep_anytime);

#ifdef __cplusplus
}
#endif

#endif /* OUTPUT_FILES_H */
