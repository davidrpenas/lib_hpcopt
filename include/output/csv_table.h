#ifndef CSV_TABLE_H
#define CSV_TABLE_H

/*
 * ============================================================================
 *  Readers for the legacy run artifacts, shared by every output format.
 * ----------------------------------------------------------------------------
 *  The four CSVs (convergence / gantt / hyper_gantt / percentage) and the
 *  logfile are written by the classic output path and then EMBEDDED, verbatim,
 *  into whatever single-file format the run asked for. output_hdf5.c did the
 *  reading inline; output_json.c needs the same bytes turned into the same
 *  numbers, and a second copy of the parser is a second set of decisions about
 *  the column cap, the trimming and the missing-field fill. There is one copy
 *  here so that "the JSON carries exactly what the HDF5 carries" is a property
 *  of the code and not of two parsers agreeing by luck.
 *
 *  Nothing in here knows about HDF5 or about JSON.
 * ============================================================================
 */

#ifdef __cplusplus
extern "C" {
#endif

/* At most this many columns are kept. The shipped artifacts have five at most;
   the cap is the one the HDF5 embedder has always applied. */
#define CSV_TABLE_MAXCOL 16

typedef struct {
    int     ncol;                      /* columns actually read (<= MAXCOL)   */
    long    nrows;                     /* data rows; a header-only file is 0  */
    char   *names[CSV_TABLE_MAXCOL];   /* column names, trimmed               */
    double *cols[CSV_TABLE_MAXCOL];    /* nrows doubles each (never NULL when
                                          ncol > 0)                           */
} csv_table;

/*
 * Reads a header row of comma-separated names followed by rows of
 * comma-separated doubles. Short rows are filled with 0.0, extra fields are
 * dropped, a field that is not a number reads as 0.0 (atof), exactly as the
 * HDF5 embedder has always done.
 *
 * Returns 0 on success, non-zero when the path is NULL/empty, the file cannot
 * be opened, the header is missing or empty, or memory runs out. On a non-zero
 * return `t` is zeroed and must NOT be freed; on 0 the caller owns it and must
 * call csv_table_free.
 *
 * A file with a header and no data rows is a SUCCESS with nrows == 0.
 */
int  csv_table_read(const char *path, csv_table *t);

/* Frees everything csv_table_read allocated and zeroes the struct. Safe on a
   zeroed struct and safe to call twice. */
void csv_table_free(csv_table *t);

/*
 * Reads a whole text file into one NUL-terminated heap buffer. Returns its
 * length in bytes (>= 0) and stores the buffer in *out, which the caller frees;
 * returns -1 and sets *out to NULL when the path is NULL/empty, the file cannot
 * be opened or read, or memory runs out.
 */
long text_file_slurp(const char *path, char **out);

#ifdef __cplusplus
}
#endif

#endif /* CSV_TABLE_H */
