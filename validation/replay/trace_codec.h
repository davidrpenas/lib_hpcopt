/*
 * trace_codec.h -- the text encoding of an output-call trace ("hpcopt-output-trace/1").
 *
 * Shared by the recorder (trace_record.c, linked into a separately built binary
 * with -Wl,--wrap) and the replayer (trace_replay.c). One record per line,
 * tokens separated by one space:
 *
 *   H hpcopt-output-trace/1 <rank> <nproc> <root>   first line; <root> = test.output_path,
 *                          or ~ when the first record comes before the run's
 *                          configuration (the init_result_data marker): the
 *                          replayer then takes the root from the first
 *                          "C test.output_path", which precedes any path
 *   C <key> <token>        a context field changed OUTSIDE the output layer
 *   K <function> <tok>...  one call into the output layer, its inputs
 *   V <function> <token>   a value the output layer read from another module
 *                          during the previous K (the budget guard's counters)
 *   M <marker> <token>     a driver event: solve_begin, solve_end, init_result_data
 *
 * Integers in decimal. Doubles in C99 hex-float (%a): the replay must see the
 * bit pattern the run had, and %.17g would already be a rounding. Strings
 * percent-encoded (every byte <= 0x20, >= 0x7f, '%' and '~'), "~" for NULL and
 * "%00" for "". Arrays: a count, then that many tokens; -1 for a NULL array.
 */
#ifndef HPCOPT_TRACE_CODEC_H
#define HPCOPT_TRACE_CODEC_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define TRACE_FORMAT "hpcopt-output-trace/1"

static void tc_put_l(FILE *f, long v) { fprintf(f, " %ld", v); }
static void tc_put_d(FILE *f, double v) { fprintf(f, " %a", v); }

static void tc_put_s(FILE *f, const char *s)
{
    const unsigned char *p;
    fputc(' ', f);
    if (s == NULL) { fputc('~', f); return; }
    if (s[0] == '\0') { fputs("%00", f); return; }
    for (p = (const unsigned char *) s; *p != '\0'; ++p) {
        if (*p <= 0x20 || *p >= 0x7f || *p == '%' || *p == '~')
            fprintf(f, "%%%02X", (unsigned) *p);
        else
            fputc((int) *p, f);
    }
}

static void tc_put_da(FILE *f, const double *a, long n)
{
    long i;
    if (a == NULL || n < 0) { tc_put_l(f, -1); return; }
    tc_put_l(f, n);
    for (i = 0; i < n; ++i) tc_put_d(f, a[i]);
}

static void tc_put_ia(FILE *f, const int *a, long n)
{
    long i;
    if (a == NULL || n < 0) { tc_put_l(f, -1); return; }
    tc_put_l(f, n);
    for (i = 0; i < n; ++i) tc_put_l(f, (long) a[i]);
}

/* A cursor over one line; tc_tok cuts it in place. bad is set by any token
   that is missing or does not parse, and stays set. */
typedef struct { char *p; int bad; } tc_cur;

static char *tc_tok(tc_cur *c)
{
    char *s;
    if (c->p == NULL) { c->bad = 1; return NULL; }
    while (*c->p == ' ') c->p++;
    if (*c->p == '\0' || *c->p == '\n') { c->bad = 1; return NULL; }
    s = c->p;
    while (*c->p != '\0' && *c->p != ' ' && *c->p != '\n') c->p++;
    if (*c->p != '\0') { *c->p = '\0'; c->p++; }
    return s;
}

static long tc_get_l(tc_cur *c)
{
    char *t = tc_tok(c), *end;
    long v;
    if (t == NULL) return 0;
    v = strtol(t, &end, 10);
    if (*end != '\0') c->bad = 1;
    return v;
}

static double tc_get_d(tc_cur *c)
{
    char *t = tc_tok(c), *end;
    double v;
    if (t == NULL) return 0.0;
    v = strtod(t, &end);
    if (*end != '\0') c->bad = 1;
    return v;
}

static int tc_hex(int ch)
{
    if (ch >= '0' && ch <= '9') return ch - '0';
    if (ch >= 'A' && ch <= 'F') return ch - 'A' + 10;
    if (ch >= 'a' && ch <= 'f') return ch - 'a' + 10;
    return -1;
}

/* malloc'd; NULL for "~". */
static char *tc_get_s(tc_cur *c)
{
    char *t = tc_tok(c), *out, *q;
    if (t == NULL || strcmp(t, "~") == 0) return NULL;
    out = (char *) malloc(strlen(t) + 1);
    if (out == NULL) { c->bad = 1; return NULL; }
    for (q = out; *t != '\0'; ++t) {
        if (*t == '%' && tc_hex(t[1]) >= 0 && tc_hex(t[2]) >= 0) {
            *q++ = (char) (tc_hex(t[1]) * 16 + tc_hex(t[2]));
            t += 2;
        } else {
            *q++ = *t;
        }
    }
    *q = '\0';
    return out;
}

static double *tc_get_da(tc_cur *c, long *n)
{
    long i, k = tc_get_l(c);
    double *a;
    *n = k;
    if (k < 0) return NULL;
    a = (double *) calloc((size_t) (k > 0 ? k : 1), sizeof(double));
    if (a == NULL) { c->bad = 1; return NULL; }
    for (i = 0; i < k; ++i) a[i] = tc_get_d(c);
    return a;
}

static int *tc_get_ia(tc_cur *c, long *n)
{
    long i, k = tc_get_l(c);
    int *a;
    *n = k;
    if (k < 0) return NULL;
    a = (int *) calloc((size_t) (k > 0 ? k : 1), sizeof(int));
    if (a == NULL) { c->bad = 1; return NULL; }
    for (i = 0; i < k; ++i) a[i] = (int) tc_get_l(c);
    return a;
}

#endif /* HPCOPT_TRACE_CODEC_H */
