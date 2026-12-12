/* validation/test_sampling_space.c -- block 1na.
 *
 * The sampling space (src/method_module/sampling_space.c) held to the table of variable
 * kinds of internal note 2026-10-16-natural-coordinates-design: every row --
 * linear, log with lb > 0, log with lb == 0 (eps, as MEIGO's eSS), log with
 * lb < 0 (shift 1 - lb), and the fallback of a log box that is empty, inverted or
 * not finite -- plus the boxes of the shipped inputs, the one warning on rank 0,
 * the banner, and the two Fortran entry points.
 *
 * Links the shipped sampling_space.c and nothing else of the library.
 * printtranslationmassage lives in output.c, which would drag the output layer
 * in; it is stubbed and COUNTED here, because when it is called is part of what
 * is under test. Run from validation/: the shipped inputs are read from ../inputs.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <unistd.h>
#include <sys/wait.h>

#include <structure_paralleltestbed.h>
#include <common_solver_operations.h>
#include "sampling_space.h"

static int checks = 0, failures = 0;
#define CHECK(cond, ...)                                                      \
    do {                                                                      \
        checks++;                                                             \
        if (!(cond)) {                                                        \
            failures++;                                                       \
            printf("FAIL: "); printf(__VA_ARGS__); printf("\n");              \
        }                                                                     \
    } while (0)

static int g_banner = 0;
void printtranslationmassage(void) { g_banner++; }

/* A deterministic uniform draw in [0,1): 64-bit LCG, top 53 bits. */
static unsigned long long g_lcg = 88172645463325252ULL;
static double uniform01(void)
{
    g_lcg = g_lcg * 6364136223846793005ULL + 1442695040888963407ULL;
    return (double) (g_lcg >> 11) / 9007199254740992.0;
}

/* The draw random_Vector_SEED makes for one coordinate (common_functions.f90):
   X(i) = (Xu(i)-Xl(i))*random+Xl(i) -- same expression, same order. */
static double draw(double a, double b, double r) { return (b - a) * r + a; }

static hpcopt_sampling_space *one(double lo, double hi, int want_log)
{
    double l = lo, u = hi;
    int w = want_log;
    return hpcopt_sampling_build(1, &l, &u, &w);
}

/* HOW FAR OUTSIDE [lb, ub] A DRAW MAY LAND. The generators do not clamp (spec
   3.1: the evaluation-time correction does, as it always has), and exp(log v)
   is not v: log(ub + s) is rounded to half an ulp of a number the size of
   |log(ub + s)|, and exp turns that absolute error into a relative one, so a
   corner draw can land up to about (1 + |log|) * eps * (ub + s) outside. On the
   shipped boxes that is up to 27 ulps of ub (a PLANG upper bound above 1e14), 17 below
   B3's lb 1e-80, 12 above B3's 9.5e8, 2 above BBOB's 5 (measured on the
   shipped boxes, 2026-10-17) -- the same arithmetic, and the same excursions, as 8a72c22 for
   every lb > 0. The tolerance is twice that bound; the largest excursion seen is
   printed at the end. */
static double edge_tol(const hpcopt_sampling_space *s, int i)
{
    double big = fmax(fabs(s->a[i]), fabs(s->b[i]));
    double scale = fmax(fabs(s->lb[i] + s->shift[i]), fabs(s->ub[i] + s->shift[i]));
    return 2.0 * DBL_EPSILON * (1.0 + big) * scale;
}

static double g_worst_ulps = 0.0;   /* the largest excursion seen, in ulps of the bound */

/* ndraw draws of a one-variable space, plus r = 0 and the largest r below 1:
   how many land inside [lo, hi] up to the rounding of exp(log(.)). */
static int draws_inside(const hpcopt_sampling_space *s, double lo, double hi, int ndraw)
{
    int k, inside = 0;
    double tol = edge_tol(s, 0);
    for (k = 0; k < ndraw + 2; k++) {
        double r = (k == 0) ? 0.0 : (k == 1) ? 1.0 - 0x1p-53 : uniform01();
        double y = draw(s->a[0], s->b[0], r);
        hpcopt_sampling_map(s, &y);
        if (y >= lo - tol && y <= hi + tol) inside++;
        if (y > hi) g_worst_ulps = fmax(g_worst_ulps, (y - hi) / (nextafter(hi, INFINITY) - hi));
        if (y < lo) g_worst_ulps = fmax(g_worst_ulps, (lo - y) / (lo - nextafter(lo, -INFINITY)));
    }
    return inside;
}

/* Row 1: <log_scale> 0, or a variable not asked for in log. */
static void case_linear(void)
{
    double lb[3] = { -5.0, 0.0, 1e-3 }, ub[3] = { 5.0, 1e-7, 10.0 };
    int no[3] = { 0, 0, 0 }, i;
    double y[3] = { -1.25, 3e-8, 7.5 }, x[3];
    hpcopt_sampling_space *s = hpcopt_sampling_build(3, lb, ub, no);

    CHECK(s != NULL, "linear: build returned NULL");
    if (s == NULL) return;
    for (i = 0; i < 3; i++) {
        CHECK(s->kind[i] == HPCOPT_SAMPLE_LINEAR, "linear: kind[%d] = %d", i, s->kind[i]);
        CHECK(s->a[i] == lb[i] && s->b[i] == ub[i], "linear: box[%d] is not [lb, ub] bit for bit", i);
        CHECK(s->shift[i] == 0.0, "linear: shift[%d] = %g", i, s->shift[i]);
        CHECK(s->lb[i] == lb[i] && s->ub[i] == ub[i], "linear: natural box[%d] not copied", i);
    }
    CHECK(s->n_log == 0 && s->n_shifted == 0 && s->n_fallback == 0,
          "linear: counters %d/%d/%d, expected 0/0/0", s->n_log, s->n_shifted, s->n_fallback);
    memcpy(x, y, sizeof x);
    hpcopt_sampling_map(s, x);
    CHECK(memcmp(x, y, sizeof x) == 0, "linear: the map is not the identity");
    hpcopt_sampling_free(s);
    s = hpcopt_sampling_build(3, lb, ub, NULL);
    CHECK(s != NULL && s->n_log == 0 && s->n_fallback == 0, "linear: want_log NULL is not all-linear");
    hpcopt_sampling_free(s);
    printf("ok  : row 1, linear: box [lb, ub] and the identity map, bit for bit\n");
}

/* Row 2: lb > 0. log(lb), log(ub) is the call converttolog2_ made on the same
   double, so B1/B2/B4/B5 draw the same bits as before; the map is exp(y) and
   nothing is subtracted. */
static void case_positive(void)
{
    /* B2's first and last variables, inputs/AMIGO/TEMPLATE_B2_SACESS.xml */
    double lb[2] = { 8.7999999999999988e-3, 0.20000000000000001 };
    double ub[2] = { 0.87999999999999989, 20.0 };
    int yes[2] = { 1, 1 }, i;
    double y[2] = { 0.3, -1.7 }, x[2];
    hpcopt_sampling_space *s = hpcopt_sampling_build(2, lb, ub, yes);

    CHECK(s != NULL, "positive: build returned NULL");
    if (s == NULL) return;
    for (i = 0; i < 2; i++) {
        CHECK(s->kind[i] == HPCOPT_SAMPLE_LOG, "positive: kind[%d] = %d", i, s->kind[i]);
        CHECK(s->shift[i] == 0.0, "positive: shift[%d] = %g", i, s->shift[i]);
        CHECK(s->a[i] == log(lb[i]) && s->b[i] == log(ub[i]),
              "positive: box[%d] is not [log lb, log ub] bit for bit", i);
    }
    CHECK(s->n_log == 2 && s->n_shifted == 0 && s->n_fallback == 0,
          "positive: counters %d/%d/%d, expected 2/0/0", s->n_log, s->n_shifted, s->n_fallback);
    memcpy(x, y, sizeof x);
    hpcopt_sampling_map(s, x);
    CHECK(x[0] == exp(y[0]) && x[1] == exp(y[1]), "positive: the map is not exp(y) bit for bit");
    hpcopt_sampling_free(s);
    s = one(lb[0], ub[0], 1);
    CHECK(draws_inside(s, lb[0], ub[0], 20000) == 20002, "positive: a draw left [lb, ub] by more than rounding");
    hpcopt_sampling_free(s);
    printf("ok  : row 2, lb > 0: [log lb, log ub], map exp(y), every draw inside up to rounding\n");
}

/* Row 3: lb == 0. eps is the lower log limit, not EPSILON_LOG = 1e-6, which made
   B3's [0, 1e-7] the inverted [log 1e-6, log 1e-7] and pinned all ten of those
   parameters at 1e-7 in every run without a local search. */
static void case_zero(void)
{
    hpcopt_sampling_space *s = one(0.0, 1e-7, 1);
    int k, below = 0, at_ub = 0, n = 20000;
    double frac, expect;

    CHECK(s != NULL, "zero: build returned NULL");
    if (s == NULL) return;
    CHECK(HPCOPT_SAMPLING_EPS == DBL_EPSILON, "zero: HPCOPT_SAMPLING_EPS is not DBL_EPSILON");
    CHECK(s->kind[0] == HPCOPT_SAMPLE_LOG && s->shift[0] == 0.0, "zero: not a log variable without a shift");
    CHECK(s->a[0] == log(HPCOPT_SAMPLING_EPS) && s->b[0] == log(1e-7), "zero: the box is not [log eps, log 1e-7]");
    CHECK(s->a[0] < s->b[0], "zero: the box is not increasing");
    CHECK(log(1e-6) > s->b[0], "zero: premise -- the EPSILON_LOG box would not have been inverted");
    CHECK(draws_inside(s, 0.0, 1e-7, n) == n + 2, "zero: a draw left [0, 1e-7] by more than rounding");
    for (k = 0; k < n; k++) {
        double y = draw(s->a[0], s->b[0], uniform01());
        hpcopt_sampling_map(s, &y);
        if (y < 1e-12) below++;
        if (y == 1e-7) at_ub++;
    }
    frac = (double) below / n;
    expect = (log(1e-12) - log(HPCOPT_SAMPLING_EPS)) / (log(1e-7) - log(HPCOPT_SAMPLING_EPS));
    CHECK(fabs(frac - expect) < 0.03, "zero: %.3f of the draws below 1e-12, log-uniform says %.3f", frac, expect);
    CHECK(at_ub < n / 100, "zero: %d of %d draws pinned at ub", at_ub, n);
    hpcopt_sampling_free(s);
    printf("ok  : row 3, lb == 0: [log eps, log ub], log-uniform, none pinned at ub\n");
}

/* Row 4: lb < 0. shift = 1 - lb, box [log(lb+s), log(ub+s)]: the translated box
   of before, by the same expression (min_dom + (1 - min_dom)), now the
   generator's alone. */
static void case_negative(void)
{
    double lb[3] = { -5.0, -5.0, -2.3 }, ub[3] = { 5.0, 3.0, 1.7 };
    int yes[3] = { 1, 1, 1 }, i;
    double y;
    hpcopt_sampling_space *s = hpcopt_sampling_build(3, lb, ub, yes);

    CHECK(s != NULL, "negative: build returned NULL");
    if (s == NULL) return;
    for (i = 0; i < 3; i++) {
        double sh = 1.0 - lb[i];
        CHECK(s->kind[i] == HPCOPT_SAMPLE_LOG, "negative: kind[%d] = %d", i, s->kind[i]);
        CHECK(s->shift[i] == sh, "negative: shift[%d] = %.17g, expected 1 - lb = %.17g", i, s->shift[i], sh);
        CHECK(s->a[i] == log(lb[i] + sh) && s->b[i] == log(ub[i] + sh),
              "negative: box[%d] is not [log(lb+s), log(ub+s)] bit for bit", i);
    }
    CHECK(s->a[0] == 0.0 && s->b[0] == log(11.0), "negative: BBOB [-5, 5] is not [0, log 11]");
    CHECK(s->n_log == 3 && s->n_shifted == 3 && s->n_fallback == 0,
          "negative: counters %d/%d/%d, expected 3/3/0", s->n_log, s->n_shifted, s->n_fallback);
    hpcopt_sampling_free(s);
    s = one(-5.0, 5.0, 1);
    y = 0.0;
    hpcopt_sampling_map(s, &y);
    CHECK(y == -5.0, "negative: y = a does not map to lb exactly (%.17g)", y);
    CHECK(draws_inside(s, -5.0, 5.0, 20000) == 20002, "negative: a BBOB draw left [-5, 5] by more than rounding");
    hpcopt_sampling_free(s);
    s = one(-2.3, 1.7, 1);
    CHECK(draws_inside(s, -2.3, 1.7, 20000) == 20002, "negative: a B6-like draw left [-2.3, 1.7] by more than rounding");
    hpcopt_sampling_free(s);
    s = one(0.0, 1.0, 1);
    CHECK(s->shift[0] == 0.0, "negative: lb == 0 got a shift; the shift is for lb < 0 only");
    hpcopt_sampling_free(s);
    printf("ok  : row 4, lb < 0: shift 1 - lb, [log(lb+s), log(ub+s)], every draw inside up to rounding\n");
}

/* Row 5: a log box that is empty, inverted or not finite is drawn linearly.
   The first case is PLANG v3.0.1's sentinel: the shift 1 - lb loses its 1 to
   rounding, lb + s is 0 and the box has no lower end. Linear over [lb, ub] is
   the rule as written (coordinator, 2026-10-18): for those natural-log
   parameters exp(x) underflows to 0 for practically every draw, which is what
   8a72c22 evaluated in practice too (Task 1's measurement). The non-finite rows
   are the build's own defence: the setup refuses such a bound outright
   (case_nonfinite), so no run samples one. */
static void case_fallback(void)
{
    static const char *what[9] = { "sentinel lb -1e25 (PLANG 3.0.1)", "lb 0, ub below eps",
                                   "degenerate lb == ub > 0", "degenerate 0 == 0", "degenerate lb == ub < 0",
                                   "inverted lb > ub", "ub = +inf", "lb = -inf", "lb NaN" };
    double lb[9] = { -1e25, 0.0, 2.0, 0.0, -3.0, 5.0, 1.0, -INFINITY, NAN };
    double ub[9] = { -3.25, 1e-17, 2.0, 0.0, -3.0, 1.0, INFINITY, 1.0, 1.0 };
    int yes[9] = { 1, 1, 1, 1, 1, 1, 1, 1, 1 }, i;
    double y[9], x[9];
    char msg[1024];
    hpcopt_sampling_space *s = hpcopt_sampling_build(9, lb, ub, yes);

    CHECK(-1e25 + (1.0 - -1e25) == 0.0, "fallback: premise -- the shift of -1e25 keeps its 1");
    CHECK(s != NULL, "fallback: build returned NULL");
    if (s == NULL) return;
    for (i = 0; i < 9; i++) {
        CHECK(s->kind[i] == HPCOPT_SAMPLE_FALLBACK, "fallback: %s is kind %d", what[i], s->kind[i]);
        CHECK(s->shift[i] == 0.0, "fallback: %s kept a shift", what[i]);
        CHECK((s->a[i] == lb[i] || (isnan(lb[i]) && isnan(s->a[i]))) && s->b[i] == ub[i],
              "fallback: %s box is not [lb, ub]", what[i]);
        y[i] = 0.5;
    }
    CHECK(s->n_fallback == 9 && s->n_log == 0 && s->n_shifted == 0,
          "fallback: counters log/shift/fallback = %d/%d/%d, expected 0/0/9", s->n_log, s->n_shifted, s->n_fallback);
    memcpy(x, y, sizeof x);
    hpcopt_sampling_map(s, x);
    CHECK(memcmp(x, y, sizeof x) == 0, "fallback: the map is not the identity");
    CHECK(hpcopt_sampling_fallback_message(s, msg, sizeof msg) > 0, "fallback: no message");
    CHECK(strstr(msg, "WARNING: log_scale") != NULL && strstr(msg, "9 variable") != NULL, "fallback: message '%s'", msg);
    CHECK(strstr(msg, "x[0] in [-1e+25, -3.25]") != NULL && strstr(msg, "and 4 more") != NULL,
          "fallback: the message must name the variable with its box, list five and count the rest: '%s'", msg);
    hpcopt_sampling_free(s);
    s = one(1.0, 2.0, 1);
    CHECK(hpcopt_sampling_fallback_message(s, msg, sizeof msg) == 0 && msg[0] == '\0',
          "fallback: a message with nothing to say");
    hpcopt_sampling_free(s);
    printf("ok  : row 5, empty / inverted / non-finite log box: linear, counted, and said\n");
}

/* What one setup call writes on stderr, through a pipe in place of fd 2 for its
   duration: how many times `needle` occurs. The setup writes one line at most,
   far below a pipe's capacity, so reading after the call cannot block. A pipe
   and not a temporary file: nothing in this test touches /tmp. */
static int setup_captured(experiment_total *exp, const char *needle)
{
    char buf[8192], *p;
    int fd[2], saved, n = 0;
    ssize_t got, len = 0;

    fflush(stderr);
    if (pipe(fd) != 0) return -1;
    saved = dup(2);
    dup2(fd[1], 2);
    hpcopt_setup_sampling_space(exp);
    fflush(stderr);
    dup2(saved, 2);
    close(saved);
    close(fd[1]);
    while ((got = read(fd[0], buf + len, sizeof buf - 1 - (size_t) len)) > 0) len += got;
    close(fd[0]);
    buf[len] = '\0';
    for (p = buf; (p = strstr(p, needle)) != NULL; p += strlen(needle)) n++;
    return n;
}

/* The setup a run calls: the problem's box is left as declared, the fallback
   warning is said once on rank 0, the banner is printed when some variable is
   shifted. x[0] is a sentinel lower bound as PLANG v4.0.0 has (-1e24). */
static void case_setup(void)
{
    double lb[3] = { -1e24, -5.0, 1.0 }, ub[3] = { -4.5, 5.0, 2.0 };
    experiment_total *exp = (experiment_total *) calloc(1, sizeof *exp);
    int lines;

    exp->test._log = 1;
    exp->test.bench.dim = 3;
    exp->test.bench.min_dom = lb;
    exp->test.bench.max_dom = ub;
    exp->execution.idp = 0;
    g_banner = 0;
    lines = setup_captured(exp, "WARNING: log_scale");
    CHECK(exp->test.bench.sampling != NULL, "setup: no sampling space");
    CHECK(lb[1] == -5.0 && ub[1] == 5.0 && lb[0] == -1e24, "setup: the problem's box was rewritten");
    CHECK(exp->test.bench.sampling->n_fallback == 1 && exp->test.bench.sampling->n_shifted == 1,
          "setup: fallback/shifted = %d/%d, expected 1/1",
          exp->test.bench.sampling->n_fallback, exp->test.bench.sampling->n_shifted);
    CHECK(g_banner == 1, "setup: the banner was printed %d times, expected once", g_banner);
    CHECK(lines == 1, "setup: %d warning lines on rank 0, expected 1", lines);
    lines = setup_captured(exp, "WARNING: log_scale");
    CHECK(g_banner == 2, "setup: a second setup did not print the banner (the old setup did, every call)");
    CHECK(lines == 0, "setup: the warning was repeated (%d lines); it is said once per process", lines);
    exp->execution.idp = 1;
    g_banner = 0;
    lines = setup_captured(exp, "WARNING");
    CHECK(g_banner == 0 && lines == 0, "setup: rank 1 printed (banner %d, warnings %d)", g_banner, lines);
    exp->execution.idp = 0;
    exp->test._log = 0;
    g_banner = 0;
    hpcopt_setup_sampling_space(exp);
    CHECK(exp->test.bench.sampling->n_log == 0 && exp->test.bench.sampling->n_fallback == 0 && g_banner == 0,
          "setup: log_scale 0 is not all-linear and silent");
    CHECK(hpcopt_sampling_any_shift(exp->test.bench.sampling) == 0, "setup: log_scale 0 reports a shift");
    hpcopt_sampling_free(exp->test.bench.sampling);
    free(exp);
    printf("ok  : setup: box untouched, one warning on rank 0, the banner when a variable is shifted\n");
}

/* The two entry points the Fortran generators call. */
static void case_fortran(void)
{
    double lb[3] = { -5.0, 0.0, 2.0 }, ub[3] = { 5.0, 1e-7, 8.0 };
    double a[3], b[3], x[3], y[3];
    int n = 3;
    experiment_total *exp = (experiment_total *) calloc(1, sizeof *exp);

    exp->test._log = 1;
    exp->test.bench.dim = 3;
    exp->test.bench.min_dom = lb;
    exp->test.bench.max_dom = ub;
    exp->execution.idp = 1;
    hpcopt_setup_sampling_space(exp);
    hpcopt_sampling_box_(exp, a, b, &n);
    CHECK(memcmp(a, exp->test.bench.sampling->a, sizeof a) == 0 &&
          memcmp(b, exp->test.bench.sampling->b, sizeof b) == 0, "fortran: hpcopt_sampling_box_ is not the box");
    x[0] = a[0]; x[1] = b[1]; x[2] = 0.5 * (a[2] + b[2]);
    memcpy(y, x, sizeof x);
    hpcopt_sampling_to_method_(exp, x, &n);   /* G, natural variant (<log_search> 0) */
    hpcopt_sampling_map(exp->test.bench.sampling, y);
    CHECK(memcmp(x, y, sizeof x) == 0, "fortran: hpcopt_sampling_to_method_ is not the map");
    CHECK(x[0] == -5.0, "fortran: the lower corner does not map to lb");
    CHECK(hpcopt_sampling_any_shift(exp->test.bench.sampling) == 1, "fortran: lb -5 is not reported as shifted");
    hpcopt_sampling_free(exp->test.bench.sampling);
    free(exp);
    printf("ok  : fortran entries: the box and the map the C side computes\n");
}

/* body() in a child: its exit status, and what it wrote on stderr in g_err.
   The cases below end the process when they are right, so they run apart. */
static char g_err[4096];
static int in_child(void (*body)(void))
{
    int fd[2], status = -1;
    ssize_t got, n = 0;
    pid_t pid;
    if (pipe(fd) != 0) return -1;
    fflush(stdout); fflush(stderr);
    pid = fork();
    if (pid == 0) {
        close(fd[0]);
        dup2(fd[1], 2);
        body();
        fflush(stderr);
        _exit(0);
    }
    close(fd[1]);
    while ((got = read(fd[0], g_err + n, sizeof g_err - 1 - (size_t) n)) > 0) n += got;
    g_err[n] = '\0';
    close(fd[0]);
    waitpid(pid, &status, 0);
    return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
}

/* HPCOPT_CHECK_BOX=1, THE GENERATORS' HALF. hpcopt_sampling_to_method_ (G, the natural variant) ends
   the run with ERROR[60] when the point it hands back lies outside [lb, ub]
   beyond the rounding of the map -- a point of another space handed to a
   generator, the mixing that put COSHADE's opposition rows outside the box
   until 2026-10 (the evaluation clamped them before the objective's half of the
   checker could see them). Every draw of the sampling box goes through, its
   corners included; with the switch off nothing is checked. The switch is read
   at setup. The box: B2's variable 1 (two decades, lb > 0) and BBOB's [-5, 5]. */
static double g_map_y[2];
static int g_map_enable;
static void map_body(void)
{
    double lb[2] = { 0.0088, -5.0 }, ub[2] = { 0.88, 5.0 }, y[2];
    int n = 2;
    experiment_total *exp = (experiment_total *) calloc(1, sizeof *exp);
    if (g_map_enable) setenv("HPCOPT_CHECK_BOX", "1", 1); else unsetenv("HPCOPT_CHECK_BOX");
    exp->test._log = 1;
    exp->test.bench.dim = 2;
    exp->test.bench.min_dom = lb;
    exp->test.bench.max_dom = ub;
    exp->execution.idp = 1;
    hpcopt_setup_sampling_space(exp);
    memcpy(y, g_map_y, sizeof y);
    hpcopt_sampling_to_method_(exp, y, &n);
}
static void case_map_check(void)
{
    double lb[2] = { 0.0088, -5.0 }, ub[2] = { 0.88, 5.0 };
    int yes[2] = { 1, 1 }, rc, c;
    hpcopt_sampling_space *s = hpcopt_sampling_build(2, lb, ub, yes);
    for (c = 0; c < 2; c++) {        /* the two corners of the draw: r = 0, the largest r < 1 */
        double r = c ? 1.0 - 0x1p-53 : 0.0;
        g_map_y[0] = draw(s->a[0], s->b[0], r);
        g_map_y[1] = draw(s->a[1], s->b[1], r);
        g_map_enable = 1;
        rc = in_child(map_body);
        CHECK(rc == 0, "map check: a corner draw (r = %s) was refused (rc %d): %s", c ? "1-2^-53" : "0", rc, g_err);
    }
    /* a NATURAL point handed to the map as a draw: 0.5 read as log(x) is 1.65 > 0.88 */
    g_map_y[0] = 0.5;
    g_map_y[1] = 0.5 * (s->a[1] + s->b[1]);
    g_map_enable = 1;
    rc = in_child(map_body);
    CHECK(rc == 60 && strstr(g_err, "ERROR[60]") != NULL && strstr(g_err, "hpcopt_sampling_to_method") != NULL &&
          strstr(g_err, "x[0]") != NULL,
          "map check: a point of another space was not refused with ERROR[60] (rc %d): %s", rc, g_err);
    g_map_enable = 0;
    rc = in_child(map_body);
    CHECK(rc == 0, "map check: off, it refused a point (rc %d): %s", rc, g_err);
    g_map_y[0] = NAN;
    g_map_enable = 1;
    rc = in_child(map_body);
    CHECK(rc == 60, "map check: a NaN draw was not refused (rc %d)", rc);
    hpcopt_sampling_free(s);
    printf("ok  : HPCOPT_CHECK_BOX: every mapped point inside [lb, ub] up to the map's rounding, the corners pass, another space does not\n");
}

/* A NON-FINITE BOUND IS REFUSED AT SETUP. No draw can sample a box with an
   infinite or NaN end: "linearly in [lb, ub]" hands the objective -inf, +inf or
   NaN (independent review, 2026-10-19). The input parser accepts an infinite
   side in a bound; the setup ends the run with ERROR[61], naming the variable
   and its box, whatever <log_scale> says. hpcopt_sampling_build itself still
   falls back on such a box (case_fallback): the refusal is the setup's. */
static double g_nf_lb[2], g_nf_ub[2];
static int g_nf_log;
static void nonfinite_body(void)
{
    experiment_total *exp = (experiment_total *) calloc(1, sizeof *exp);
    exp->test._log = g_nf_log;
    exp->test.bench.dim = 2;
    exp->test.bench.min_dom = g_nf_lb;
    exp->test.bench.max_dom = g_nf_ub;
    exp->execution.idp = 1;
    hpcopt_setup_sampling_space(exp);
}
static void case_nonfinite(void)
{
    static const char *what[4] = { "lb = -inf", "ub = +inf", "lb NaN", "ub NaN" };
    double lo[4] = { -INFINITY, 1.0, NAN, 1.0 }, hi[4] = { 1.0, INFINITY, 1.0, NAN };
    int k, rc;
    for (k = 0; k < 4; k++) {
        for (g_nf_log = 0; g_nf_log <= 1; g_nf_log++) {
            g_nf_lb[0] = 0.5; g_nf_ub[0] = 2.0;           /* x[0] is fine, x[1] is not */
            g_nf_lb[1] = lo[k]; g_nf_ub[1] = hi[k];
            rc = in_child(nonfinite_body);
            CHECK(rc == 61 && strstr(g_err, "ERROR[61]") != NULL && strstr(g_err, "x[1]") != NULL &&
                  strstr(g_err, "not finite") != NULL,
                  "non-finite: %s with log_scale %d was not refused with ERROR[61] naming x[1] (rc %d): %s",
                  what[k], g_nf_log, rc, g_err);
        }
    }
    g_nf_lb[1] = -5.0; g_nf_ub[1] = 5.0;
    g_nf_log = 1;
    rc = in_child(nonfinite_body);
    CHECK(rc == 0, "non-finite: a finite box was refused (rc %d): %s", rc, g_err);
    printf("ok  : setup: a non-finite bound is refused with ERROR[61], naming the variable, with or without log_scale\n");
}

/* <lb>/<ub> of a shipped input, read as the parser accepts them: separated by
   commas or blanks, Fortran d exponents allowed. Its own reader, because the
   library's lives in src/input_module, which this test must not link. */
static int read_list(const char *text, const char *tag, double **out)
{
    char open[16], close[16], *buf, *c, *end;
    const char *p, *q;
    int n = 0, cap = 64;
    double *v;
    snprintf(open, sizeof open, "<%s>", tag);
    snprintf(close, sizeof close, "</%s>", tag);
    if ((p = strstr(text, open)) == NULL) return -1;
    p += strlen(open);
    if ((q = strstr(p, close)) == NULL) return -1;
    buf = (char *) malloc((size_t) (q - p) + 1);
    memcpy(buf, p, (size_t) (q - p));
    buf[q - p] = '\0';
    for (c = buf; *c; c++) { if (*c == 'd' || *c == 'D') *c = 'e'; if (*c == ',') *c = ' '; }
    v = (double *) malloc(cap * sizeof *v);
    for (c = buf;;) {
        double d = strtod(c, &end);
        if (end == c) break;
        if (n == cap) { cap *= 2; v = (double *) realloc(v, cap * sizeof *v); }
        v[n++] = d;
        c = end;
    }
    free(buf);
    *out = v;
    return n;
}

static int read_box(const char *path, double **lb, double **ub)
{
    FILE *f = fopen(path, "rb");
    long len;
    char *text;
    int nl, nu;
    if (f == NULL) return -1;
    fseek(f, 0, SEEK_END); len = ftell(f); rewind(f);
    text = (char *) malloc((size_t) len + 1);
    if (fread(text, 1, (size_t) len, f) != (size_t) len) { fclose(f); free(text); return -1; }
    text[len] = '\0';
    fclose(f);
    nl = read_list(text, "lb", lb);
    nu = read_list(text, "ub", ub);
    free(text);
    return (nl == nu) ? nl : -1;
}

/* The PLANG run configurations are not in the public snapshot of this
   repository. The rule of run_all_tests.sh's skip_component: a SKIP line and
   one "part" entry in $HPCOPT_SUITE_SKIPS, or a failure when
   HPCOPT_SUITE_REQUIRE_ALL=1. 1: the box is not read (skipped, or failed); 0: it is there. */
static int plang_box_absent(const char *path)
{
    static int logged = 0;
    const char *all = getenv("HPCOPT_SUITE_REQUIRE_ALL"), *skips = getenv("HPCOPT_SUITE_SKIPS");
    FILE *f;
    if (strstr(path, "PEtab_PL_") == NULL) return 0;
    if ((f = fopen(path, "rb")) != NULL) { fclose(f); return 0; }
    if (all != NULL && strcmp(all, "1") == 0) {
        CHECK(0, "real: PLANG problems not in this tree (%s is missing), and HPCOPT_SUITE_REQUIRE_ALL=1", path);
        return 1;
    }
    printf("SKIP: PLANG problems not in this tree (%s)\n", path);
    if (!logged && skips != NULL && *skips != '\0' && (f = fopen(skips, "a")) != NULL) {
        fputs("part PLANG problems\n", f);
        fclose(f);
        logged = 1;
    }
    return 1;
}

/* The real boxes: B2 (lb > 0), B3 (ten [0, 1e-7]), B6 (lb < 0), the three
   PLANG boxes (see test_sampling_space_plang.inc), BBOB [-5, 5]. The counts
   come from a scan of the shipped inputs on 2026-10-17. The expected counts of
   the PLANG boxes are kept in test_sampling_space_plang.inc, which is not in
   the public snapshot of this repository (with the PLANG problems); without
   it a PLANG box is not checked (n < 0 below). */
static void case_real_boxes(void)
{
    static const struct {
        const char *path; int n, n_log, n_shifted, n_fallback, nzero, zero[10], nfb, fb[3];
    } T[] = {
        { "../inputs/AMIGO/TEMPLATE_B2_SACESS.xml", 116, 116,   0, 0, 0, {0}, 0, {0} },
        { "../inputs/AMIGO/TEMPLATE_B3_SACESS.xml", 178, 178,   0, 0, 10,
          { 117, 121, 126, 128, 132, 134, 137, 144, 147, 156 }, 0, {0} },
        { "../inputs/AMIGO/TEMPLATE_B6_SACESS.xml",  37,  37,  29, 0, 0, {0}, 0, {0} },
#if defined(__has_include)
#if __has_include("test_sampling_space_plang.inc")
#define HPCOPT_PLANG_BOX_COUNTS 1
#include "test_sampling_space_plang.inc"
#endif
#endif
#ifndef HPCOPT_PLANG_BOX_COUNTS
        { "../inputs/PEtab_PL_v3_0_0_SACESS.xml", -1, 0, 0, 0, 0, {0}, 0, {0} },
        { "../inputs/PEtab_PL_v3_0_1_SACESS.xml", -1, 0, 0, 0, 0, {0}, 0, {0} },
        { "../inputs/PEtab_PL_v4_0_0_SACESS.xml", -1, 0, 0, 0, 0, {0}, 0, {0} },
#endif
        { "../inputs/TEMPLATE_BBOB.xml",            100, 100, 100, 0, 0, {0}, 0, {0} },
    };
    size_t t;
    for (t = 0; t < sizeof T / sizeof T[0]; t++) {
        double *lb = NULL, *ub = NULL;
        int n, k, *want, badbox = 0, cornerout = 0;
        hpcopt_sampling_space *s;
        if (plang_box_absent(T[t].path)) continue;
        if (T[t].n < 0) {
            const char *all = getenv("HPCOPT_SUITE_REQUIRE_ALL");
            if (all != NULL && strcmp(all, "1") == 0)
                CHECK(0, "real: the expected counts of %s (test_sampling_space_plang.inc) are not in this tree, and HPCOPT_SUITE_REQUIRE_ALL=1", T[t].path);
            else
                printf("SKIP: PLANG problems not in this tree (the expected counts of %s, test_sampling_space_plang.inc)\n", T[t].path);
            continue;
        }
        n = read_box(T[t].path, &lb, &ub);
        CHECK(n == T[t].n, "real: %s has %d bounds, expected %d", T[t].path, n, T[t].n);
        if (n != T[t].n) { free(lb); free(ub); continue; }
        want = (int *) malloc(n * sizeof *want);
        for (k = 0; k < n; k++) want[k] = 1;
        s = hpcopt_sampling_build(n, lb, ub, want);
        CHECK(s->n_log == T[t].n_log && s->n_shifted == T[t].n_shifted && s->n_fallback == T[t].n_fallback,
              "real: %s log/shifted/fallback = %d/%d/%d, expected %d/%d/%d", T[t].path,
              s->n_log, s->n_shifted, s->n_fallback, T[t].n_log, T[t].n_shifted, T[t].n_fallback);
        for (k = 0; k < T[t].nzero; k++) {
            int i = T[t].zero[k];
            CHECK(lb[i] == 0.0 && s->kind[i] == HPCOPT_SAMPLE_LOG && s->a[i] == log(HPCOPT_SAMPLING_EPS)
                  && s->a[i] < s->b[i], "real: %s x[%d] (lb 0, ub %g) has no valid [log eps, log ub] box",
                  T[t].path, i, ub[i]);
        }
        for (k = 0; k < T[t].nfb; k++) {
            int i = T[t].fb[k];
            CHECK(s->kind[i] == HPCOPT_SAMPLE_FALLBACK && lb[i] < -1e20 && s->a[i] == lb[i] && s->b[i] == ub[i],
                  "real: %s x[%d] (lb %g) should fall back to linear in [lb, ub]", T[t].path, i, lb[i]);
        }
        for (k = 0; k < n; k++) {
            hpcopt_sampling_space *v;
            if (s->kind[k] != HPCOPT_SAMPLE_LOG) continue;
            if (!(isfinite(s->a[k]) && isfinite(s->b[k]) && s->a[k] < s->b[k])) badbox++;
            /* both corner draws of this variable, within the rounding bound */
            v = one(lb[k], ub[k], 1);
            if (draws_inside(v, lb[k], ub[k], 0) != 2) cornerout++;
            hpcopt_sampling_free(v);
        }
        CHECK(badbox == 0, "real: %s has %d log boxes that are not finite and increasing", T[t].path, badbox);
        CHECK(cornerout == 0, "real: %s has %d variables whose corner draws leave the box by more than rounding",
              T[t].path, cornerout);
        printf("ok  : real box %s: %d log (%d shifted), %d fallback\n", T[t].path, s->n_log, s->n_shifted,
               s->n_fallback);
        hpcopt_sampling_free(s);
        free(want); free(lb); free(ub);
    }
}

int main(void)
{
    case_linear();
    case_positive();
    case_zero();
    case_negative();
    case_fallback();
    case_setup();
    case_fortran();
    case_map_check();
    case_nonfinite();
    case_real_boxes();
    /* Not a pass/fail line: the number the gate report quotes for "how far a
       draw can land outside before the evaluation corrects it". */
    printf("info: the largest excursion of a draw seen here is %.1f ulps of the bound "
           "(phase 1 measured 27 on PLANG 4.0.0)\n", g_worst_ulps);
    printf("test_sampling_space: %d checks, %d failure%s -- %s\n", checks, failures,
           failures == 1 ? "" : "s", failures ? "FAILED" : "PASSED");
    return failures != 0;
}
