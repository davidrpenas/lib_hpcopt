/* Round trip of every token kind validation/replay/trace_codec.h writes:
   a double must come back bit for bit (the replay depends on it), a string
   with blanks and control bytes must survive, "" must not read back as NULL. */
#include <math.h>
#include <float.h>
#include <stdio.h>
#include <string.h>
#include "trace_codec.h"

static int fails = 0;
#define CHECK(c, what) do { if (c) printf("ok  : %s\n", what); \
                            else { printf("FAIL: %s\n", what); fails++; } } while (0)

int main(int argc, char **argv)
{
    char path[1024];
    FILE *f;
    char *line = NULL;
    size_t cap = 0;
    tc_cur c;
    const double d[] = { 0.0, -0.0, 1.0 / 3.0, -DBL_MAX, DBL_MIN / 4.0, HUGE_VAL, 123456.789e-300 };
    const int ia[] = { -2147483647 - 1, 0, 7 };
    const char *s1 = "a b%c~\t\n\xe2\x82\xac";
    long n, i;
    double *da;
    int *ib;
    char *s;

    snprintf(path, sizeof(path), "%s/codec.trace", argc > 1 ? argv[1] : ".");
    f = fopen(path, "w");
    if (f == NULL) { printf("FAIL: cannot write %s\n", path); return 1; }
    fputs("K t", f);
    tc_put_l(f, -9223372036854775807L - 1);
    for (i = 0; i < 7; ++i) tc_put_d(f, d[i]);
    tc_put_d(f, NAN);
    tc_put_s(f, s1);
    tc_put_s(f, "");
    tc_put_s(f, NULL);
    tc_put_da(f, d, 7);
    tc_put_da(f, NULL, 3);
    tc_put_ia(f, ia, 3);
    fputc('\n', f);
    fclose(f);

    f = fopen(path, "r");
    if (f == NULL || getline(&line, &cap, f) < 0) { printf("FAIL: nothing read back\n"); return 1; }
    fclose(f);
    c.p = line;
    c.bad = 0;
    CHECK(strcmp(tc_tok(&c), "K") == 0 && strcmp(tc_tok(&c), "t") == 0, "record kind and name");
    CHECK(tc_get_l(&c) == -9223372036854775807L - 1, "LONG_MIN survives");
    for (i = 0; i < 7; ++i) {
        double v = tc_get_d(&c);
        CHECK(memcmp(&v, &d[i], sizeof v) == 0, "a double comes back bit for bit (incl. -0, subnormal, inf)");
    }
    CHECK(isnan(tc_get_d(&c)), "NaN comes back as NaN");
    s = tc_get_s(&c);
    CHECK(s != NULL && strcmp(s, s1) == 0, "a string with blanks, %, ~, control and UTF-8 bytes");
    free(s);
    s = tc_get_s(&c);
    CHECK(s != NULL && s[0] == '\0', "the empty string is not NULL");
    free(s);
    CHECK(tc_get_s(&c) == NULL, "NULL is NULL");
    da = tc_get_da(&c, &n);
    CHECK(n == 7 && da != NULL && memcmp(da, d, sizeof d) == 0, "a double array");
    free(da);
    da = tc_get_da(&c, &n);
    CHECK(n == -1 && da == NULL, "a NULL array");
    ib = tc_get_ia(&c, &n);
    CHECK(n == 3 && ib != NULL && ib[0] == ia[0] && ib[1] == 0 && ib[2] == 7, "an int array");
    free(ib);
    CHECK(!c.bad, "every token parsed cleanly");
    CHECK(tc_tok(&c) == NULL, "and the line is consumed exactly");
    free(line);
    return fails ? 1 : 0;
}
