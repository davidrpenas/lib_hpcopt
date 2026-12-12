/*
 * ============================================================================
 *  csv_table.c -- the shared readers for the legacy run artifacts.
 *  See include/output/csv_table.h for the contract. Lifted VERBATIM out of
 *  embed_csv/embed_text in src/output/output_hdf5.c: same 8192-byte line
 *  buffer, same trimming, same "col" fallback for an empty header name, same
 *  atof, same 0.0 fill for a short row. The only behaviour that is new is that
 *  an allocation failure is now detected and reported as a failed read instead
 *  of being dereferenced.
 * ============================================================================
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "csv_table.h"

void csv_table_free(csv_table *t)
{
    int c;
    if (t == NULL) return;
    for (c = 0; c < CSV_TABLE_MAXCOL; c++) {
        if (t->names[c]) { free(t->names[c]); t->names[c] = NULL; }
        if (t->cols[c])  { free(t->cols[c]);  t->cols[c]  = NULL; }
    }
    t->ncol  = 0;
    t->nrows = 0;
}

int csv_table_read(const char *path, csv_table *t)
{
    FILE *fp;
    char  line[8192];
    long  nrows = 0, r;
    int   c;

    if (t == NULL) return 1;
    memset(t, 0, sizeof(*t));
    if (path == NULL || path[0] == '\0') return 1;

    fp = fopen(path, "r");
    if (fp == NULL) return 1;

    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return 1; }
    line[strcspn(line, "\r\n")] = '\0';

    {
        char *save = NULL;
        char *tok  = strtok_r(line, ",", &save);
        while (tok && t->ncol < CSV_TABLE_MAXCOL) {
            size_t L;
            while (*tok == ' ' || *tok == '\t') tok++;
            L = strlen(tok);
            while (L > 0 && (tok[L-1] == ' ' || tok[L-1] == '\t')) tok[--L] = '\0';
            t->names[t->ncol] = strdup(tok[0] ? tok : "col");
            if (t->names[t->ncol] == NULL) { fclose(fp); csv_table_free(t); return 1; }
            t->ncol++;
            tok = strtok_r(NULL, ",", &save);
        }
    }
    if (t->ncol == 0) { fclose(fp); csv_table_free(t); return 1; }

    /* count data rows */
    while (fgets(line, sizeof(line), fp))
        if (line[0] != '\n' && line[0] != '\r' && line[0] != '\0') nrows++;

    for (c = 0; c < t->ncol; c++) {
        t->cols[c] = (double *) malloc((size_t)(nrows > 0 ? nrows : 1) * sizeof(double));
        if (t->cols[c] == NULL) { fclose(fp); csv_table_free(t); return 1; }
    }

    rewind(fp);
    if (!fgets(line, sizeof(line), fp)) { /* the header again */ }
    r = 0;
    while (r < nrows && fgets(line, sizeof(line), fp)) {
        char *save = NULL;
        char *tok;
        if (line[0] == '\n' || line[0] == '\r' || line[0] == '\0') continue;
        tok = strtok_r(line, ",", &save);
        c = 0;
        while (tok && c < t->ncol) { t->cols[c][r] = atof(tok); c++; tok = strtok_r(NULL, ",", &save); }
        for (; c < t->ncol; c++) t->cols[c][r] = 0.0;
        r++;
    }
    fclose(fp);

    t->nrows = nrows;
    return 0;
}

long text_file_slurp(const char *path, char **out)
{
    FILE *fp;
    long  len;
    char *buf;

    if (out == NULL) return -1;
    *out = NULL;
    if (path == NULL || path[0] == '\0') return -1;

    fp = fopen(path, "rb");
    if (fp == NULL) return -1;
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return -1; }
    len = ftell(fp);
    if (len < 0) { fclose(fp); return -1; }
    rewind(fp);

    buf = (char *) malloc((size_t) len + 1);
    if (buf == NULL) { fclose(fp); return -1; }
    if (len > 0 && fread(buf, 1, (size_t) len, fp) != (size_t) len) {
        free(buf); fclose(fp); return -1;
    }
    buf[len] = '\0';
    fclose(fp);

    *out = buf;
    return len;
}
