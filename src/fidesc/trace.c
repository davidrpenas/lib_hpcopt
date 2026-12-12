/* trace-v1 writer (P1a Task 7; docs/specs/trace-v1.md §2-3, normative).
 *
 * The bytes are those of the Python producer:
 * - records and comments: harness/tracefmt.py TraceWriter (tracefmt.py:24-71);
 * - the three header lines: harness/tracer.py write_file_header (tracer.py:158-163);
 * - the machine line: harness/blas.py fingerprint() (blas.py:129-138);
 * - the stream: run_ref.py:35-37, an ASCII TextIOWrapper with newline='\n'.
 * The ASCII part of Python's str.isspace() and str.strip()/split() whitespace is
 * \t \n \v \f \r, 0x1c-0x1f and ' ' (measured with $FIDES_PY: 0x09-0x0d, 0x1c-0x20).
 * Non-ASCII bytes never reach a test against it: the writer refuses them (ASCII
 * stream), and fx_cpu_model refuses a non-ASCII value (Unicode strip). */
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "fidesc_internal.h"

#define FX_MAXDENSE 20          /* tracefmt.py:18 MAXDENSE */
#define FX_LINE_MAX 4096        /* longest cpuinfo line fx_cpu_model reads */
#define FX_MACHINE_MAX 8192     /* "machine " + the machine line, in fx_trace_header */

struct fx_trace {
    FILE *fh;
    int owned;    /* opened by fx_trace_open: fclose at fx_trace_close */
    int failed;   /* some write has failed (sticky) */
};

/* Python str.isspace() of an ASCII byte (the blank test of tracefmt.py:50 and the
 * whitespace of str.strip() / str.split() in blas.py:133-134). */
static int py_space(unsigned char ch)
{
    return (ch >= 0x09 && ch <= 0x0d) || (ch >= 0x1c && ch <= 0x20);
}

/* 1 iff every byte is ASCII (1-127): anything else makes the write of run_ref's ASCII
 * stream raise UnicodeEncodeError, a subclass of ValueError (run_ref.py:37). */
static int ascii_only(const char *s)
{
    for (; *s != '\0'; s++)
        if ((unsigned char) *s > 0x7f)
            return 0;
    return 1;
}

static void put(fx_trace *tw, const char *s)
{
    if (fputs(s, tw->fh) == EOF)
        tw->failed = 1;
}

static void put_char(fx_trace *tw, int ch)
{
    if (putc(ch, tw->fh) == EOF)
        tw->failed = 1;
}

/* hexd (tracefmt.py:24-25): '%016x' % struct.unpack('<Q', struct.pack('<d', x)).
 * The bits are copied, never converted: -0.0 and every NaN sign and payload survive
 * (trace-v1 §3; never %a, %g or float.hex()). */
static void put_hexd(fx_trace *tw, double x)
{
    uint64_t u;

    memcpy(&u, &x, sizeof u);
    if (fprintf(tw->fh, "%016" PRIx64, u) < 0)
        tw->failed = 1;
}

/* f'{it} {scope} {key} {typ} ' (tracefmt.py:36-37 _w, up to the values): str(int) of
 * it, or the token E that tracer.py passes for the exit records (FX_IT_E). */
static void put_head(fx_trace *tw, int it, const char *scope, const char *key,
                     const char *type)
{
    int rc;

    if (it == FX_IT_E)
        rc = fprintf(tw->fh, "E %s %s %s ", scope, key, type);
    else
        rc = fprintf(tw->fh, "%d %s %s %s ", it, scope, key, type);
    if (rc < 0)
        tw->failed = 1;
}

/* The LF that ends every line (newline='\n': no translation). */
static int end_line(fx_trace *tw)
{
    put_char(tw, '\n');
    return fx_trace_status(tw);
}

/* The checks every record function makes before writing: run_ref's ASCII stream
 * raises UnicodeEncodeError for a non-ASCII byte anywhere in the f-string of
 * tracefmt.py:36-37, scope and key included, and nothing of the line is written. */
static int bad_record(const fx_trace *tw, const char *scope, const char *key)
{
    return tw == NULL || scope == NULL || key == NULL || !ascii_only(scope)
           || !ascii_only(key);
}

fx_trace *fx_trace_open(const char *path)
{
    fx_trace *tw;
    FILE *fh;

    if (path == NULL)
        return NULL;
    fh = fopen(path, "w");
    if (fh == NULL)
        return NULL;
    tw = fx_trace_stream(fh);
    if (tw == NULL) {
        fclose(fh);
        return NULL;
    }
    tw->owned = 1;
    return tw;
}

fx_trace *fx_trace_stream(FILE *fh)
{
    fx_trace *tw;

    if (fh == NULL)
        return NULL;
    tw = calloc(1, sizeof *tw);
    if (tw == NULL)
        return NULL;
    tw->fh = fh;
    return tw;
}

int fx_trace_close(fx_trace *tw)
{
    int failed;

    if (tw == NULL)
        return FIDES_OK;
    failed = tw->failed;
    if (fflush(tw->fh) != 0)
        failed = 1;
    if (tw->owned && fclose(tw->fh) != 0)
        failed = 1;
    free(tw);
    return failed ? FIDES_ERR_RUNTIME : FIDES_OK;
}

int fx_trace_status(const fx_trace *tw)
{
    if (tw == NULL)
        return FIDES_ERR_VALUE;
    return tw->failed ? FIDES_ERR_RUNTIME : FIDES_OK;
}

/* TraceWriter.comment (tracefmt.py:39-40): '# ' + text + '\n'. */
int fx_trace_comment(fx_trace *tw, const char *text)
{
    if (tw == NULL || text == NULL || !ascii_only(text))
        return FIDES_ERR_VALUE;
    put(tw, "# ");
    put(tw, text);
    return end_line(tw);
}

/* write_file_header (tracer.py:158-163). Python writes the version line before it
 * calls blas.fingerprint(); here the machine line is computed first, so a failure
 * writes nothing (the Python run aborts in both cases). */
int fx_trace_header(fx_trace *tw, const char *producer)
{
    static const char prefix[] = "machine ";
    char machine[FX_MACHINE_MAX];
    int st;

    if (tw == NULL || producer == NULL || !ascii_only(producer))
        return FIDES_ERR_VALUE;
    memcpy(machine, prefix, sizeof prefix);
    st = fx_machine_line(machine + sizeof prefix - 1, sizeof machine - (sizeof prefix - 1));
    if (st != FIDES_OK)
        return st;
    if (!ascii_only(machine))
        return FIDES_ERR_VALUE;
    st = fx_trace_comment(tw, "fidesc trace v1 (spec 7.2; line format of Appendix T 4.1)");
    if (st == FIDES_OK)
        st = fx_trace_comment(tw, machine);
    if (st == FIDES_OK) {
        put(tw, "# producer ");
        put(tw, producer);
        st = end_line(tw);
    }
    return st;
}

/* TraceWriter.d (tracefmt.py:42-43). */
int fx_trace_d(fx_trace *tw, int it, const char *scope, const char *key, double x)
{
    if (bad_record(tw, scope, key))
        return FIDES_ERR_VALUE;
    put_head(tw, it, scope, key, "d");
    put_hexd(tw, x);
    return end_line(tw);
}

/* TraceWriter.i (tracefmt.py:45-46): str(int(v)). */
int fx_trace_i(fx_trace *tw, int it, const char *scope, const char *key, long v)
{
    if (bad_record(tw, scope, key))
        return FIDES_ERR_VALUE;
    put_head(tw, it, scope, key, "i");
    if (fprintf(tw->fh, "%ld", v) < 0)
        tw->failed = 1;
    return end_line(tw);
}

/* TraceWriter.s (tracefmt.py:48-52): `not v or any(c.isspace() for c in v)` raises
 * ValueError before anything is written; a non-ASCII byte raises at the write. */
int fx_trace_s(fx_trace *tw, int it, const char *scope, const char *key, const char *v)
{
    const char *p;

    if (bad_record(tw, scope, key) || v == NULL || *v == '\0')
        return FIDES_ERR_VALUE;
    for (p = v; *p != '\0'; p++)
        if (py_space((unsigned char) *p) || (unsigned char) *p > 0x7f)
            return FIDES_ERR_VALUE;
    put_head(tw, it, scope, key, "s");
    put(tw, v);
    return end_line(tw);
}

/* TraceWriter.vd (tracefmt.py:54-58): f'vd{a.size}', then ' '.join(hexd(v) for v in a).
 * With n == 0 the join is empty and the line ends in "vd0 " (trace-v1 §3). */
int fx_trace_vd(fx_trace *tw, int it, const char *scope, const char *key, int n,
                const double *a, int inc)
{
    char type[24];
    int k;

    if (bad_record(tw, scope, key) || n < 0 || (n > 0 && (a == NULL || inc < 1)))
        return FIDES_ERR_VALUE;
    snprintf(type, sizeof type, "vd%d", n);
    put_head(tw, it, scope, key, type);
    for (k = 0; k < n; k++) {
        if (k > 0)
            put_char(tw, ' ');
        put_hexd(tw, a[(size_t) k * (size_t) inc]);
    }
    return end_line(tw);
}

/* TraceWriter.md (tracefmt.py:60-71): f'md{r}x{c}', then the values of
 * a.ravel(order='C'), the logical row-major order, whatever the memory layout. Above
 * MAXDENSE rows or columns Python writes type mh (sha256), deferred to P4. */
int fx_trace_md(fx_trace *tw, int it, const char *scope, const char *key, int r, int c,
                const double *a, int layout)
{
    char type[40];
    int i, j;
    size_t idx;

    if (bad_record(tw, scope, key) || r < 0 || c < 0
        || (layout != FX_ROW && layout != FX_COL) || (r > 0 && c > 0 && a == NULL))
        return FIDES_ERR_VALUE;
    if (r > FX_MAXDENSE || c > FX_MAXDENSE)
        return FIDES_ERR_UNSUPPORTED;
    snprintf(type, sizeof type, "md%dx%d", r, c);
    put_head(tw, it, scope, key, type);
    for (i = 0; i < r; i++)
        for (j = 0; j < c; j++) {
            idx = layout == FX_ROW ? (size_t) i * (size_t) c + (size_t) j
                                   : (size_t) j * (size_t) r + (size_t) i;
            if (i > 0 || j > 0)
                put_char(tw, ' ');
            put_hexd(tw, a[idx]);
        }
    return end_line(tw);
}

/* cpu= of fingerprint (blas.py:132-133, :136):
 *     with open('/proc/cpuinfo') as fh:
 *         cpu = next(line.split(':', 1)[1].strip() for line in fh
 *                    if line.startswith('model name'))
 *     ... 'cpu=' + cpu.replace(' ', '_')
 * Text mode reads with universal newlines: \n, \r and \r\n all end a line. The strip
 * here knows only the ASCII blanks, so a value with a non-ASCII byte (where Python's
 * Unicode strip() may remove more) is refused with FIDES_ERR_UNSUPPORTED. Every
 * non-ASCII byte after the ':' lies in [b, e), since the ASCII strip stops at it. */
int fx_cpu_model(const char *cpuinfo_path, char *buf, size_t size)
{
    char line[FX_LINE_MAX];
    const char *colon;
    size_t len = 0, b, e, k;
    int ch, next, over = 0, st = FIDES_ERR_RUNTIME;
    FILE *fh;

    if (cpuinfo_path == NULL || buf == NULL)
        return FIDES_ERR_VALUE;
    fh = fopen(cpuinfo_path, "r");
    if (fh == NULL)
        return FIDES_ERR_RUNTIME;
    for (;;) {
        ch = getc(fh);
        if (ch != EOF && ch != '\n' && ch != '\r') {
            if (len < sizeof line)
                line[len++] = (char) ch;
            else
                over = 1;
            continue;
        }
        if (ch == '\r') {             /* \r\n is one line end */
            next = getc(fh);
            if (next != '\n' && next != EOF)
                ungetc(next, fh);
        }
        if (len >= 10 && memcmp(line, "model name", 10) == 0) {
            /* next() takes the first match; a line too long for line[] is an error */
            colon = over ? NULL : memchr(line, ':', len);
            if (colon != NULL) {      /* split(':', 1)[1] needs a ':' (IndexError) */
                b = (size_t) (colon - line) + 1;
                e = len;
                while (b < e && py_space((unsigned char) line[b]))
                    b++;
                while (e > b && py_space((unsigned char) line[e - 1]))
                    e--;
                k = b;
                while (k < e && (unsigned char) line[k] <= 0x7f)
                    k++;
                if (k < e) {
                    st = FIDES_ERR_UNSUPPORTED;
                } else if (e - b + 1 > size) {
                    st = FIDES_ERR_VALUE;
                } else {
                    for (k = b; k < e; k++)
                        buf[k - b] = line[k] == ' ' ? '_' : line[k];
                    buf[e - b] = '\0';
                    st = FIDES_OK;
                }
            }
            break;
        }
        if (ch == EOF)                /* no "model name" line: StopIteration */
            break;
        len = 0;
        over = 0;
    }
    if (ferror(fh))
        st = FIDES_ERR_RUNTIME;
    fclose(fh);
    return st;
}

/* glibc= of fingerprint (blas.py:134): os.confstr('CS_GNU_LIBC_VERSION').split()[-1]
 * ("glibc 2.28" gives "2.28"). */
static int glibc_version(char *out, size_t size)
{
    char s[256];
    size_t n, b, e;

    n = confstr(_CS_GNU_LIBC_VERSION, s, sizeof s);
    if (n == 0 || n > sizeof s)
        return FIDES_ERR_RUNTIME;
    e = strlen(s);
    while (e > 0 && py_space((unsigned char) s[e - 1]))
        e--;
    b = e;
    while (b > 0 && !py_space((unsigned char) s[b - 1]))
        b--;
    if (b == e || e - b + 1 > size)  /* split() empty: IndexError */
        return FIDES_ERR_RUNTIME;
    memcpy(out, s + b, e - b);
    out[e - b] = '\0';
    return FIDES_OK;
}

/* fingerprint (blas.py:129-138): ' '.join of the six key=value fields. */
int fx_machine_line(char *buf, size_t size)
{
    static const char fmt[] = "cpu=%s npl=%s spl=%s glibc=%s npl_md5=%s spl_md5=%s";
    char cpu[FX_LINE_MAX], glibc[256], npl_md5[33], spl_md5[33];
    const char *npl, *spl, *npl_path, *spl_path;
    int st, need;

    if (buf == NULL)
        return FIDES_ERR_VALUE;
    st = fx_blas_init();
    if (st != FIDES_OK)
        return st;
    npl = fx_blas_corename(FX_NPL);
    spl = fx_blas_corename(FX_SPL);
    npl_path = fx_blas_path(FX_NPL);
    spl_path = fx_blas_path(FX_SPL);
    if (npl == NULL || spl == NULL || npl_path == NULL || spl_path == NULL)
        return FIDES_ERR_BLAS;
    st = fx_cpu_model("/proc/cpuinfo", cpu, sizeof cpu);
    if (st == FIDES_OK)
        st = glibc_version(glibc, sizeof glibc);
    if (st == FIDES_OK)
        st = fx_md5_file(npl_path, npl_md5);
    if (st == FIDES_OK)
        st = fx_md5_file(spl_path, spl_md5);
    if (st != FIDES_OK)
        return st;
    need = snprintf(NULL, 0, fmt, cpu, npl, spl, glibc, npl_md5, spl_md5);
    if (need < 0)
        return FIDES_ERR_RUNTIME;
    if ((size_t) need + 1 > size)
        return FIDES_ERR_VALUE;
    snprintf(buf, size, fmt, cpu, npl, spl, glibc, npl_md5, spl_md5);
    return FIDES_OK;
}
