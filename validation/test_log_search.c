/* validation/test_log_search.c -- block 1na: the two maps of <log_search>
 * (internal note 2026-10-20-log-search-design).
 *
 *   * E (method -> natural), N (natural -> method) and dx/dy per kind of variable --
 *     LOG with lb > 0, LOG with lb == 0 (eps), LOG with a shift, LINEAR, FALLBACK --
 *     in both variants: the identity, bit for bit, in the natural one; in the log one
 *     E is hpcopt_sampling_map's expression, put on [lb, ub] (D1), a NaN stays a NaN,
 *     and E(N(x)) is x up to the rounding of exp(log(.)).
 *   * the output map passes the no-point sentinel through (D6) and is the same
 *     pointer in the natural variant; the method box is the natural box's own memory
 *     there and the sampling box in the log variant.
 *   * the chain rule of calcj_ (hpcopt_sampling_jacobian_to_method) against central
 *     finite differences of a residual vector through E, in y.
 *   * G (hpcopt_sampling_to_method_): A's map bit for bit in the natural variant,
 *     the identity in the log one; with HPCOPT_CHECK_BOX=1 a point of the wrong space
 *     handed to it ends the run with ERROR[60] (forked).
 *   * the refusals, ERROR[66] and ERROR[67], by hpcopt_log_search_refusal and through
 *     a forked hpcopt_setup_sampling_space (exit code, stderr), and the stdout line
 *     an accepted log variant prints.
 *
 *   * the two objective entries of evaluationinterface.c: in the log variant the
 *     objective gets E of the method's point, which the caller keeps (corrected in
 *     the METHOD's box); in the natural variant the method's point itself, bit for
 *     bit. With HPCOPT_CHECK_BOX=1 the method's point is held to the sampling box
 *     before E, and a local solver's start point too (forked).
 *   * with -DHPCOPT_TEST_CHARGE (block 1na, which extracts them verbatim from
 *     structure_paralleltestbed.c into charge.inc): chargebounds_ and
 *     chargeboundsnconst_ hand the method the sampling box in the log variant and
 *     the natural box's own values otherwise; loadinitpoints_ maps an input point
 *     through N in the log variant only.
 *
 * Links sampling_space.c, evaluationinterface.c and ls_budget.c;
 * printtranslationmassage (output.c) and evaluating_processes are stubbed.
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
#include <evaluationinterface.h>
#include <ls_budget.h>
#include "sampling_space.h"

int evaluating_processes(experiment_total *exp) { (void) exp; return 1; }

#ifdef HPCOPT_TEST_CHARGE
#include "charge.inc"
#endif

static int checks = 0, failures = 0;
#define CHECK(cond, ...)                                                      \
    do {                                                                      \
        checks++;                                                             \
        if (!(cond)) {                                                        \
            failures++;                                                       \
            printf("FAIL: "); printf(__VA_ARGS__); printf("\n");              \
        }                                                                     \
    } while (0)

void printtranslationmassage(void) { }

/* ---- a space of five variables, one per kind ---------------------------------
 *   0  LOG, lb > 0        B2's first box, [8.8e-3, 0.88]
 *   1  LOG, lb == 0       B3's [0, 1e-7]: a = log eps
 *   2  LOG, shifted       BBOB's [-5, 5]: shift 6, [0, log 11]
 *   3  FALLBACK           a sentinel lower bound as PLANG v3.0.1 has, [-1e24, -3.25]
 *   4  LINEAR             not asked for in log
 */
#define NV 5
static double LB[NV] = { 8.7999999999999988e-3, 0.0, -5.0, -1e24, -2.0 };
static double UB[NV] = { 0.87999999999999989, 1e-7, 5.0, -3.25, 3.0 };
static int WANT[NV] = { 1, 1, 1, 1, 0 };

static hpcopt_sampling_space *five(int search_log)
{
    hpcopt_sampling_space *s = hpcopt_sampling_build(NV, LB, UB, WANT);
    if (s != NULL) s->search_log = search_log;
    return s;
}

/* The space hpcopt_setup_sampling_space builds from the same box: <log_scale> 1 asks
   EVERY variable for log, so variable 4 is LOG there (shift 3), not LINEAR. The
   experiment-level cases take their points from this one. */
static hpcopt_sampling_space *as_setup(int search_log)
{
    static int all[NV] = { 1, 1, 1, 1, 1 };
    hpcopt_sampling_space *s = hpcopt_sampling_build(NV, LB, UB, all);
    if (s != NULL) s->search_log = search_log;
    return s;
}

static int bits_equal(double a, double b) { return memcmp(&a, &b, sizeof a) == 0; }

static double ulps(double a, double b)
{
    double u = nextafter(fabs(b), INFINITY) - fabs(b);
    return fabs(a - b) / (u > 0.0 ? u : DBL_MIN);
}

static void case_kinds(void)
{
    hpcopt_sampling_space *s = five(1);
    int i, k;

    CHECK(s != NULL, "kinds: build returned NULL");
    if (s == NULL) return;
    CHECK(s->kind[0] == HPCOPT_SAMPLE_LOG && s->kind[1] == HPCOPT_SAMPLE_LOG && s->kind[2] == HPCOPT_SAMPLE_LOG &&
          s->kind[3] == HPCOPT_SAMPLE_FALLBACK && s->kind[4] == HPCOPT_SAMPLE_LINEAR,
          "kinds: the fixture is not LOG, LOG, LOG, FALLBACK, LINEAR (%d %d %d %d %d)",
          s->kind[0], s->kind[1], s->kind[2], s->kind[3], s->kind[4]);
    CHECK(s->shift[2] == 6.0 && s->shift[0] == 0.0 && s->shift[1] == 0.0, "kinds: shifts are not 0, 0, 6");
    CHECK(s->a[1] == log(HPCOPT_SAMPLING_EPS), "kinds: lb == 0 does not start at log eps");

    /* E inside the box: hpcopt_sampling_map's value, bit for bit. */
    for (k = 0; k <= 10; k++) {
        double y[NV], x[NV], g[NV];
        /* strictly inside: from a + 0.001 (b - a) to a + 0.991 (b - a), where no clamp acts */
        for (i = 0; i < NV; i++) y[i] = s->a[i] + (s->b[i] - s->a[i]) * (k / 10.0) * 0.99 + 1e-3 * (s->b[i] - s->a[i]);
        memcpy(g, y, sizeof g);
        hpcopt_sampling_map(s, g);
        hpcopt_sampling_method_to_natural(s, y, x);
        for (i = 0; i < NV; i++)
            CHECK(bits_equal(x[i], g[i]), "E: variable %d at %g is not G's natural point bit for bit", i, y[i]);
        for (i = 0; i < NV; i++)
            CHECK(x[i] >= LB[i] && x[i] <= UB[i], "E: variable %d maps outside [lb, ub]: %.17g", i, x[i]);
    }
    /* E at and beyond the box edges: on [lb, ub] exactly (D1). */
    {
        double y[NV], x[NV];
        for (i = 0; i < NV; i++) y[i] = s->b[i];
        hpcopt_sampling_method_to_natural(s, y, x);
        for (i = 0; i < NV; i++) CHECK(x[i] <= UB[i], "E(b): variable %d above ub: %.17g > %.17g", i, x[i], UB[i]);
        for (i = 0; i < NV; i++) y[i] = s->a[i];
        hpcopt_sampling_method_to_natural(s, y, x);
        for (i = 0; i < NV; i++) CHECK(x[i] >= LB[i], "E(a): variable %d below lb: %.17g < %.17g", i, x[i], LB[i]);
        for (i = 0; i < 3; i++) y[i] = nextafter(s->b[i], INFINITY) + 1e-9;
        hpcopt_sampling_method_to_natural(s, y, x);
        for (i = 0; i < 3; i++) CHECK(x[i] == UB[i], "E: variable %d past b is not clamped onto ub", i);
        y[2] = NAN;
        hpcopt_sampling_method_to_natural(s, y, x);
        CHECK(x[2] != x[2], "E: a NaN did not stay a NaN");
    }
    /* N, and the round trips. */
    {
        double xs[NV] = { 0.05, 3e-9, 1.25, -7.5e20, 0.5 }, y[NV], x2[NV];
        hpcopt_sampling_natural_to_method(s, xs, y);
        CHECK(y[0] == log(xs[0]) && y[1] == log(xs[1]) && y[2] == log(xs[2] + 6.0),
              "N: not log(x + shift) for the three LOG variables");
        CHECK(bits_equal(y[3], xs[3]) && bits_equal(y[4], xs[4]), "N: FALLBACK/LINEAR are not the identity");
        hpcopt_sampling_method_to_natural(s, y, x2);
        /* exp(log(.)) turns the half-ulp rounding of log(x + s) into a relative error of
           about |log(x + s)| eps: the bound edge_tol of test_sampling_space.c, twice. */
        for (i = 0; i < NV; i++) {
            double tol = (s->kind[i] == HPCOPT_SAMPLE_LOG)
                         ? 2.0 * DBL_EPSILON * (1.0 + fabs(y[i])) * fabs(xs[i] + s->shift[i]) : 0.0;
            CHECK(fabs(x2[i] - xs[i]) <= tol, "E(N(x)): variable %d is %g ulps from x (tolerance %.3g)", i,
                  ulps(x2[i], xs[i]), tol);
        }
    }
    {
        double xs[NV], y[NV];
        memcpy(xs, LB, sizeof xs);
        hpcopt_sampling_natural_to_method(s, xs, y);
        CHECK(y[0] == s->a[0] && y[1] == s->a[1] && y[2] == s->a[2], "N(lb) is not a for the LOG variables "
              "(lb == 0 must land on log eps)");
        memcpy(xs, UB, sizeof xs);
        hpcopt_sampling_natural_to_method(s, xs, y);
        CHECK(y[0] == s->b[0] && y[1] == s->b[1] && y[2] == s->b[2], "N(ub) is not b for the LOG variables");
        xs[0] = 10.0; xs[2] = -50.0;   /* outside: on the box first (D4) */
        hpcopt_sampling_natural_to_method(s, xs, y);
        CHECK(y[0] == s->b[0] && y[2] == s->a[2], "N: a point outside [lb, ub] is not put on the box first");
    }
    hpcopt_sampling_free(s);
    printf("ok  : E and N per kind: G's point bit for bit, on [lb, ub] (D1), NaN kept, E(N(x)) = x to rounding\n");
}

static void case_natural_variant(void)
{
    hpcopt_sampling_space *s = five(0);
    double y[NV] = { -2.0, -20.0, 1.5, -1e20, 0.25 }, x[NV], J[2 * NV];
    const double *lo = LB, *hi = UB;
    int i;

    if (s == NULL) { CHECK(0, "natural: build returned NULL"); return; }
    hpcopt_sampling_method_to_natural(s, y, x);
    CHECK(memcmp(x, y, sizeof x) == 0, "natural variant: E is not the identity");
    hpcopt_sampling_natural_to_method(s, y, x);
    CHECK(memcmp(x, y, sizeof x) == 0, "natural variant: N is not the identity");
    for (i = 0; i < NV; i++) CHECK(hpcopt_sampling_dxdy(s, i, y[i]) == 1.0, "natural variant: dx/dy %d is not 1", i);
    for (i = 0; i < 2 * NV; i++) J[i] = 0.5 + i;
    hpcopt_sampling_jacobian_to_method(s, y, J, 2);
    for (i = 0; i < 2 * NV; i++) CHECK(J[i] == 0.5 + i, "natural variant: the Jacobian changed");
    hpcopt_sampling_method_box(s, &lo, &hi);
    CHECK(lo == LB && hi == UB, "natural variant: the method box is not the natural box's own memory");
    CHECK(hpcopt_sampling_output_point(s, y, NV) == y, "natural variant: the output map is not the same pointer");
    CHECK(hpcopt_sampling_output_point(NULL, y, NV) == y, "no space: the output map is not the same pointer");
    CHECK(hpcopt_sampling_search_log(NULL) == 0 && hpcopt_sampling_search_log(s) == 0, "natural variant: search_log");
    hpcopt_sampling_free(s);
    printf("ok  : natural variant: E, N, dx/dy, the Jacobian, the method box and the output map do nothing\n");
}

static void case_log_variant_helpers(void)
{
    hpcopt_sampling_space *s = five(1);
    const double *lo = LB, *hi = UB;
    double y[NV], *out, sent[NV];
    int i;

    if (s == NULL) { CHECK(0, "helpers: build returned NULL"); return; }
    hpcopt_sampling_method_box(s, &lo, &hi);
    CHECK(lo == s->a && hi == s->b, "log variant: the method box is not the sampling box");
    for (i = 0; i < NV; i++) y[i] = 0.5 * (s->a[i] + s->b[i]);
    for (i = 0; i < NV; i++) {
        double want = (s->kind[i] == HPCOPT_SAMPLE_LOG) ? exp(y[i]) : 1.0;
        CHECK(hpcopt_sampling_dxdy(s, i, y[i]) == want, "log variant: dx/dy of %d is not %s", i,
              s->kind[i] == HPCOPT_SAMPLE_LOG ? "exp(y)" : "1");
    }
    out = hpcopt_sampling_output_point(s, y, NV);
    CHECK(out != y, "log variant: the output map handed back the method point itself");
    {
        double x[NV];
        hpcopt_sampling_method_to_natural(s, y, x);
        CHECK(out != y && memcmp(out, x, sizeof x) == 0, "log variant: the output map is not E");
    }
    for (i = 0; i < NV; i++) sent[i] = DBL_MAX;
    out = hpcopt_sampling_output_point(s, sent, NV);
    for (i = 0; i < NV; i++) CHECK(out[i] == DBL_MAX, "the no-point sentinel did not pass through (variable %d)", i);
    sent[1] = y[1];
    out = hpcopt_sampling_output_point(s, sent, NV);
    CHECK(out[0] == DBL_MAX && out[1] == exp(y[1]), "a vector half sentinel is not mapped coordinate by coordinate");
    hpcopt_sampling_free(s);
    printf("ok  : log variant: the sampling box, dx/dy = exp(y), the output map is E with the sentinel passed\n");
}

/* A residual vector of x with a known Jacobian: r0 = x0*x1 + sin(x2), r1 = x2^2 - x3/1e20 + x4,
   r2 = log(x0) * x4 + 1e7 * x1. */
static void resid(const double *x, double *r)
{
    r[0] = x[0] * x[1] * 1e7 + sin(x[2]);
    r[1] = x[2] * x[2] - x[3] / 1e20 + x[4];
    r[2] = log(x[0]) * x[4] + 1e7 * x[1];
}

static void jac_x(const double *x, double *J)   /* column-major 3 x NV */
{
    memset(J, 0, 3 * NV * sizeof *J);
    J[0 + 0 * 3] = x[1] * 1e7;          J[0 + 1 * 3] = x[0] * 1e7;   J[0 + 2 * 3] = cos(x[2]);
    J[1 + 2 * 3] = 2.0 * x[2];          J[1 + 3 * 3] = -1e-20;       J[1 + 4 * 3] = 1.0;
    J[2 + 0 * 3] = x[4] / x[0];         J[2 + 1 * 3] = 1e7;          J[2 + 4 * 3] = log(x[0]);
}

static void case_chain_rule(void)
{
    hpcopt_sampling_space *s = five(1);
    double y[NV] = { -1.5, -18.0, 1.2, -2.0e20, 0.7 }, x[NV], J[3 * NV];
    int i, j, bad = 0;
    double worst = 0.0;

    if (s == NULL) { CHECK(0, "chain rule: build returned NULL"); return; }
    hpcopt_sampling_method_to_natural(s, y, x);
    jac_x(x, J);
    hpcopt_sampling_jacobian_to_method(s, y, J, 3);
    for (j = 0; j < NV; j++) {
        double h = 1e-6 * (1.0 + fabs(y[j])), yp[NV], ym[NV], xp[NV], xm[NV], rp[3], rm[3];
        memcpy(yp, y, sizeof yp); memcpy(ym, y, sizeof ym);
        yp[j] += h; ym[j] -= h;
        hpcopt_sampling_method_to_natural(s, yp, xp);
        hpcopt_sampling_method_to_natural(s, ym, xm);
        resid(xp, rp); resid(xm, rm);
        for (i = 0; i < 3; i++) {
            double fd = (rp[i] - rm[i]) / (2.0 * h), an = J[i + j * 3];
            double err = fabs(fd - an) / fmax(1e-300, fmax(fabs(fd), fabs(an)));
            if (fd == 0.0 && an == 0.0) err = 0.0;
            if (err > worst) worst = err;
            if (err > 1e-6) {
                bad++;
                printf("      J_y[%d,%d]: chain rule %.12g, finite differences %.12g\n", i, j, an, fd);
            }
        }
    }
    CHECK(bad == 0, "chain rule: %d of %d entries of J_y disagree with finite differences in y", bad, 3 * NV);
    hpcopt_sampling_free(s);
    printf("ok  : chain rule J_y[:, j] = J_x[:, j] dx_j/dy_j against central differences in y (worst rel. %.2e)\n",
           worst);
}

/* ---- the experiment-level entries -------------------------------------------- */

static experiment_method_ScatterSearch g_method;
static local_options g_lopt;
static char g_version[64];

static void make_exp(experiment_total *e, const char *method, int log_scale, int log_search)
{
    memset(e, 0, sizeof *e);
    memset(&g_method, 0, sizeof g_method);
    memset(&g_lopt, 0, sizeof g_lopt);
    snprintf(g_version, sizeof g_version, "%s", method);
    g_method.eSSversion = g_version;
    g_method.loptions = &g_lopt;
    g_lopt.solver = (char *) "dhc";
    g_lopt.finish = NULL;
    g_lopt.local_solvers = (char *) "";
    e->methodScatterSearch = &g_method;
    e->test._log = log_scale;
    e->test.log_search = log_search;
    e->test.local_search = 1;
    e->test.bench.dim = NV;
    e->test.bench.min_dom = LB;
    e->test.bench.max_dom = UB;
    e->execution.idp = 0;
}

static void case_generator(void)
{
    experiment_total e;
    double y[NV], g[NV], h[NV];
    int i, n = NV;

    make_exp(&e, "ScatterSearch", 1, 0);
    hpcopt_setup_sampling_space(&e);
    for (i = 0; i < NV; i++) y[i] = e.test.bench.sampling->a[i] + 0.37 * (e.test.bench.sampling->b[i] -
                                                                            e.test.bench.sampling->a[i]);
    memcpy(g, y, sizeof g); memcpy(h, y, sizeof h);
    hpcopt_sampling_to_method_(&e, g, &n);
    hpcopt_sampling_map(e.test.bench.sampling, h);
    CHECK(memcmp(g, h, sizeof g) == 0, "G, natural variant: not hpcopt_sampling_map bit for bit");
    CHECK(e.test.bench.sampling->search_log == 0, "G, natural variant: the setup set search_log");
    hpcopt_sampling_free(e.test.bench.sampling);

    make_exp(&e, "shade", 1, 1);
    hpcopt_setup_sampling_space(&e);
    CHECK(e.test.bench.sampling != NULL && e.test.bench.sampling->search_log == 1,
          "the setup did not record the log variant");
    memcpy(g, y, sizeof g);
    hpcopt_sampling_to_method_(&e, g, &n);
    CHECK(memcmp(g, y, sizeof g) == 0, "G, log variant: not the identity");
    hpcopt_sampling_free(e.test.bench.sampling);
    printf("ok  : G is A's map bit for bit in the natural variant and the identity in the log one\n");
}

/* ---- forked runs: exit code, stdout, stderr ---------------------------------- */

typedef void (*child_fn)(void);
static int run_child(child_fn fn, char *out, size_t nout, char *err, size_t nerr)
{
    int po[2], pe[2], status = -1;
    pid_t pid;
    ssize_t k;
    size_t uo = 0, ue = 0;

    if (pipe(po) != 0 || pipe(pe) != 0) return -1;
    fflush(stdout); fflush(stderr);
    pid = fork();
    if (pid == 0) {
        close(po[0]); close(pe[0]);
        dup2(po[1], 1); dup2(pe[1], 2);
        fn();
        fflush(stdout); fflush(stderr);
        _exit(0);
    }
    close(po[1]); close(pe[1]);
    /* small outputs: read stdout to EOF, then stderr */
    while (uo + 1 < nout && (k = read(po[0], out + uo, nout - 1 - uo)) > 0) uo += (size_t) k;
    while (ue + 1 < nerr && (k = read(pe[0], err + ue, nerr - 1 - ue)) > 0) ue += (size_t) k;
    out[uo] = '\0'; err[ue] = '\0';
    close(po[0]); close(pe[0]);
    waitpid(pid, &status, 0);
    return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
}

/* THE OUTPUT MAP AND A POINT OF ANOTHER LENGTH: ERROR[61] and exit code 61, the
   code of every other size mismatch of the sampling space (sampling_of), and not
   a bare exit(1). The map is inline in the output layer, so the message is its
   own; the headline is def_errors.h's. */
static hpcopt_sampling_space *g_c_space;
static void child_output_size(void)
{
    double y[NV + 1];
    int i;
    for (i = 0; i < NV + 1; i++) y[i] = 0.5;
    (void) hpcopt_sampling_output_point(g_c_space, y, NV + 1);
}

static void case_output_size(void)
{
    char out[256], err[2048];
    int rc, said;

    g_c_space = five(1);
    if (g_c_space == NULL) { CHECK(0, "output size: build returned NULL"); return; }
    rc = run_child(child_output_size, out, sizeof out, err, sizeof err);
    said = strstr(err, "ERROR[61]") != NULL
           && strstr(err, "hpcopt_sampling_output_point: the sampling space is of another size") != NULL;
    CHECK(rc == 61, "the output map handed a point of another length exits %d, expected 61 (ERROR[61])", rc);
    CHECK(said, "and says ERROR[61] with the line that names the map: %s", err);
    hpcopt_sampling_free(g_c_space);
    if (rc == 61 && said)
        printf("ok  : the output map refuses a point of another length with ERROR[61], exit code 61\n");
}

static const char *g_c_method = "ScatterSearch";
static int g_c_log = 1, g_c_search = 1, g_c_intvar = 0;
static const char *g_c_solver = "dhc", *g_c_finish = NULL, *g_c_pair = "";
static int g_c_check = 0;
static double g_c_point[NV];

static void child_setup(void)
{
    experiment_total e;
    make_exp(&e, g_c_method, g_c_log, g_c_search);
    e.test.int_var = g_c_intvar;
    g_lopt.solver = (char *) g_c_solver;
    g_lopt.finish = (char *) g_c_finish;
    g_lopt.local_solvers = (char *) g_c_pair;
    if (g_c_check) setenv("HPCOPT_CHECK_BOX", "1", 1);
    hpcopt_setup_sampling_space(&e);
    if (g_c_check) {
        int n = NV;
        double p[NV];
        memcpy(p, g_c_point, sizeof p);
        hpcopt_sampling_to_method_(&e, p, &n);
    }
}

static void expect_setup(const char *what, int code, const char *needle)
{
    char out[4096], err[4096];
    int rc = run_child(child_setup, out, sizeof out, err, sizeof err);
    char head[32];

    snprintf(head, sizeof head, "ERROR[%d]", code);
    if (code == 0) {
        CHECK(rc == 0, "%s: the setup exited %d (stderr: %.300s)", what, rc, err);
        return;
    }
    CHECK(rc == code, "%s: exit %d, expected %d", what, rc, code);
    CHECK(strstr(err, head) != NULL, "%s: stderr has no %s (%.300s)", what, head, err);
    CHECK(strstr(err, "*\tlog_search: ") != NULL, "%s: stderr has no '*\\tlog_search:' cause line", what);
    CHECK(needle == NULL || strstr(err, needle) != NULL, "%s: the cause does not name %s (%.300s)", what, needle, err);
}

static void case_refusals(void)
{
    struct { const char *method; int log, search, intvar, ls; const char *solver, *finish, *pair; int code;
             const char *needle; } t[] = {
        { "saCeSS",        1, 1, 0, 1, "dhc",          NULL,    "",                  66, "saCeSS" },
        { "coshade",       1, 1, 0, 1, "",             NULL,    "dhc,nl2sol.dn2gb",  66, "coshade" },
        { "CeSS",          1, 1, 0, 1, "dhc",          NULL,    "",                  66, "CeSS" },
        { "ScatterSearch", 0, 1, 0, 1, "dhc",          NULL,    "",                  66, "<log_scale> 0" },
        { "ScatterSearch", 1, 1, 2, 1, "dhc",          NULL,    "",                  66, "<int_var> 2" },
        { "ScatterSearch", 1, 1, -1, 1, "dhc",         NULL,    "",                   0, NULL },
        { "ScatterSearch", 1, 1, 0, 1, "misqp",        NULL,    "",                   0, NULL },
        { "ScatterSearch", 1, 1, 0, 1, "fides",        NULL,    "",                   0, NULL },
        { "ScatterSearch", 1, 1, 0, 1, "fides.gn",     NULL,    "",                   0, NULL },
        { "ScatterSearch", 1, 1, 0, 1, "fidesc",       NULL,    "",                   0, NULL },
        { "ScatterSearch", 1, 1, 0, 1, "fidesc.gn",    NULL,    "",                   0, NULL },
        { "ScatterSearch", 1, 1, 0, 1, "nlopt.SBPLX",  NULL,    "",                   0, NULL },
        { "ScatterSearch", 1, 1, 0, 1, "nlopt.BOBYQA", NULL,    "",                   0, NULL },
        { "ScatterSearch", 1, 1, 0, 1, "nlopt.PRAXIS", NULL,    "",                   0, NULL },
        { "ScatterSearch", 1, 1, 0, 1, "nlopt.LBFGS",  NULL,    "",                   0, NULL },
        { "ScatterSearch", 1, 1, 0, 1, "nlopt.VAR1",   NULL,    "",                   0, NULL },
        { "ScatterSearch", 1, 1, 0, 1, "cmaes",        NULL,    "",                   0, NULL },
        /* Every local solver of the input's list runs in the log variant since 2026-10-22, so the refusal is
           held with a name off log_search_solvers, in each slot: ipopt, whose branch of call_local_solver is
           commented out -- what a solver added to the input's list without a wrapper that applies E would
           be. The cause names the fourteen the variant runs, whole. */
        { "ScatterSearch", 1, 1, 0, 1, "ipopt",        NULL,    "",                  67,
          "which only dhc, nl2sol.dn2gb, nl2sol.dn2fb, misqp, nlopt.SBPLX, nlopt.BOBYQA, nlopt.PRAXIS, "
          "nlopt.LBFGS, nlopt.VAR1, cmaes, fides, fides.gn, fidesc and fidesc.gn do; <solver> says ipopt" },
        { "ScatterSearch", 1, 1, 0, 1, "dhc",          "ipopt", "",                  67, "<finish> says ipopt" },
        { "ScatterSearch", 1, 1, 0, 1, "dhc",          "misqp", "",                   0, NULL },
        { "ScatterSearch", 1, 1, 0, 1, "dhc",          "cmaes", "",                   0, NULL },
        { "ScatterSearch", 1, 1, 0, 1, "nlopt.VAR1",   "nlopt.LBFGS", "",             0, NULL },
        { "shade",         1, 1, 0, 1, "",             NULL,    "dhc,ipopt",         67, "<local_solvers> says ipopt" },
        { "shade",         1, 1, 0, 1, "",             NULL,    "dhc,nlopt.SBPLX",    0, NULL },
        { "shade",         1, 1, 0, 1, "",             NULL,    "fides,dhc",          0, NULL },
        { "ScatterSearch", 1, 1, 0, 1, "fides",        "fides.gn", "",                0, NULL },
        { "ScatterSearch", 1, 1, 0, 1, "fidesc",       "fidesc.gn", "",               0, NULL },
        { "shade",         1, 1, 0, 1, "",             NULL,    "fidesc,fidesc.gn",   0, NULL },
        { "shade",         1, 1, 0, 1, "",             NULL,    "dhc,nl2sol.dn2gb",   0, NULL },
        { "shade",         1, 1, 0, 1, "",             NULL,    "nl2sol.dn2fb,dhc",   0, NULL },
        { "shade",         1, 1, 0, 1, "",             NULL,    "dhc,misqp",          0, NULL },
        { "shade",         1, 1, 0, 1, "",             NULL,    "nlopt.LBFGS,nl2sol.dn2gb", 0, NULL },
        { "shade",         1, 1, 0, 1, "",             NULL,    "nlopt.VAR1,cmaes",   0, NULL },
        { "ScatterSearch", 1, 1, 0, 1, "nl2sol.dn2gb", "dhc",   "",                   0, NULL },
        { "ScatterSearch", 1, 1, 0, 1, "nl2sol.dn2fb", NULL,    "",                   0, NULL },
        { "ScatterSearch", 1, 1, 0, 0, "misqp",        "fides", "",                   0, NULL },   /* no local search */
        { "saCeSS",        1, 0, 3, 1, "misqp",        NULL,    "",                   0, NULL },   /* log_search 0 */
    };
    int k, n = (int) (sizeof t / sizeof t[0]);
    char why[512], label[160];

    for (k = 0; k < n; k++) {
        experiment_total e;
        int code;
        make_exp(&e, t[k].method, t[k].log, t[k].search);
        e.test.int_var = t[k].intvar;
        e.test.local_search = t[k].ls;
        g_lopt.solver = (char *) t[k].solver;
        g_lopt.finish = (char *) t[k].finish;
        g_lopt.local_solvers = (char *) t[k].pair;
        code = hpcopt_log_search_refusal(&e, why, sizeof why);
        snprintf(label, sizeof label, "%s log_scale %d log_search %d int_var %d local_search %d solver '%s' finish '%s' "
                 "pair '%s'", t[k].method, t[k].log, t[k].search, t[k].intvar, t[k].ls, t[k].solver,
                 t[k].finish ? t[k].finish : "-", t[k].pair);
        CHECK(code == t[k].code, "refusal: %s gave %d, expected %d (%s)", label, code, t[k].code, why);
        CHECK(t[k].needle == NULL || strstr(why, t[k].needle) != NULL, "refusal: %s: the cause '%s' does not name %s",
              label, why, t[k].needle);
    }
    printf("ok  : hpcopt_log_search_refusal: %d configurations, ERROR[66] for method / log_scale / integers, "
           "ERROR[67] for each unsupported slot\n", n);

    /* the same through the setup itself, in a child: exit code and stderr */
    g_c_method = "saCeSS"; g_c_log = 1; g_c_search = 1; g_c_intvar = 0;
    g_c_solver = "dhc"; g_c_finish = NULL; g_c_pair = ""; g_c_check = 0;
    expect_setup("setup, saCeSS", 66, "this input runs saCeSS");
    g_c_method = "ScatterSearch"; g_c_log = 0;
    expect_setup("setup, <log_scale> 0", 66, "<log_scale> 0");
    g_c_log = 1; g_c_solver = "ipopt";
    expect_setup("setup, ipopt", 67, "<solver> says ipopt");
    g_c_solver = "fides";
    expect_setup("setup, fides", 0, NULL);
    g_c_solver = "misqp";
    expect_setup("setup, misqp", 0, NULL);
    g_c_solver = "nlopt.LBFGS";
    expect_setup("setup, nlopt.LBFGS", 0, NULL);
    g_c_solver = "nlopt.VAR1";
    expect_setup("setup, nlopt.VAR1", 0, NULL);
    g_c_solver = "cmaes";
    expect_setup("setup, cmaes", 0, NULL);
    g_c_method = "shade"; g_c_solver = ""; g_c_pair = "dhc,ipopt";
    expect_setup("setup, a roulette with ipopt", 67, "<local_solvers> says ipopt");
    g_c_pair = "cmaes,nlopt.PRAXIS";
    expect_setup("setup, shade on cmaes / nlopt.PRAXIS", 0, NULL);
    g_c_pair = "dhc,nl2sol.dn2gb";
    expect_setup("setup, shade on dhc / nl2sol.dn2gb", 0, NULL);
    printf("ok  : the setup exits 66/67 with the cause on stderr, and accepts what the log variant runs\n");
}

static void case_banner(void)
{
    char out[4096], err[4096];
    int rc;

    g_c_method = "ScatterSearch"; g_c_log = 1; g_c_search = 1; g_c_intvar = 0;
    g_c_solver = "nl2sol.dn2fb"; g_c_finish = NULL; g_c_pair = ""; g_c_check = 0;
    rc = run_child(child_setup, out, sizeof out, err, sizeof err);
    /* as the setup builds it: four LOG variables, the sentinel one drawn linearly */
    CHECK(rc == 0 && strstr(out, "* LOG SEARCH ENABLED: <log_search> 1: ScatterSearch searches the sampling space "
                                 "(4 variable(s) as log(x + shift), 1 linearly); the objective and every output "
                                 "get natural x\n") != NULL,
          "the log variant's stdout line is missing or reworded (rc %d, stdout %.300s)", rc, out);
    g_c_search = 0;
    rc = run_child(child_setup, out, sizeof out, err, sizeof err);
    CHECK(rc == 0 && strstr(out, "LOG SEARCH") == NULL, "the natural variant printed a log-search line");
    printf("ok  : the log variant says so on stdout at setup; the natural variant prints nothing new\n");
}

static void case_check_box(void)
{
    char out[4096], err[4096];
    int rc, i;
    hpcopt_sampling_space *s = as_setup(1);

    if (s == NULL) { CHECK(0, "check: build returned NULL"); return; }
    g_c_method = "shade"; g_c_log = 1; g_c_search = 1; g_c_intvar = 0;
    g_c_solver = "dhc"; g_c_finish = NULL; g_c_pair = ""; g_c_check = 1;
    /* a draw on its edges: inside the sampling box, no abort */
    for (i = 0; i < NV; i++) g_c_point[i] = s->b[i];
    rc = run_child(child_setup, out, sizeof out, err, sizeof err);
    CHECK(rc == 0, "check, log variant: a draw on b was refused (rc %d, %.300s)", rc, err);
    /* a NATURAL point handed to G in the log variant: B2's 0.5 is above b = log 0.88 */
    for (i = 0; i < NV; i++) g_c_point[i] = 0.5 * (s->a[i] + s->b[i]);
    g_c_point[0] = 0.5;
    rc = run_child(child_setup, out, sizeof out, err, sizeof err);
    CHECK(rc == 60 && strstr(err, "ERROR[60]") != NULL &&
          strstr(err, "site hpcopt_sampling_to_method (a generated point, kept in the sampling space)") != NULL &&
          strstr(err, "first x[0] = 0.5") != NULL,
          "check, log variant: a natural point handed to G did not end with ERROR[60] at G (rc %d, %.300s)", rc, err);
    /* the natural variant keeps A's check: a log-space value handed to G maps far outside */
    g_c_search = 0;
    for (i = 0; i < NV; i++) g_c_point[i] = 0.5 * (s->a[i] + s->b[i]);
    g_c_point[2] = 40.0;
    rc = run_child(child_setup, out, sizeof out, err, sizeof err);
    CHECK(rc == 60 && strstr(err, "site hpcopt_sampling_to_method (a generated point, mapped to natural)") != NULL,
          "check, natural variant: a draw outside the sampling box did not end with ERROR[60] (rc %d, %.300s)", rc, err);
    g_c_check = 0;
    hpcopt_sampling_free(s);
    printf("ok  : HPCOPT_CHECK_BOX at G: the method box of each variant, ERROR[60] for a point of the other space\n");
}

/* ---- the objective entries (evaluationinterface.c) ---------------------------- */

static double g_seen[NV];
static int g_calls;
static void *record(double *x, void *data)
{
    output_function *r = (output_function *) calloc(1, sizeof *r);
    (void) data;
    memcpy(g_seen, x, sizeof g_seen);
    g_calls++;
    r->value = 1.0;
    return r;
}

static void entry_exp(experiment_total *e, const char *method, int log_search)
{
    make_exp(e, method, 1, log_search);
    e->test.maxtime = 0.0;
    e->execution.maxfunevals = 0;
    e->execution.NPROC = 1;
    ls_budget_reset(0);
    hpcopt_setup_sampling_space(e);
}

static void case_entries(void)
{
    experiment_total e;
    hpcopt_sampling_space *s;
    double U[NV], U0[NV], X[NV], nlc[1], xl[NV], xu[NV];
    int D = NV, idp = 0, i, fs;

    entry_exp(&e, "ScatterSearch", 1);
    s = e.test.bench.sampling;
    for (i = 0; i < NV; i++) {
        U[i] = s->a[i] + 0.3 * (s->b[i] - s->a[i]);
        xl[i] = s->a[i];      /* the Fortran passes problem1%XL/XU: the method's box */
        xu[i] = s->b[i];
    }
    memcpy(U0, U, sizeof U);
    hpcopt_sampling_method_to_natural(s, U0, X);
    for (fs = 0; fs <= 1; fs++) {
        e.execution.family_slave = fs;
        g_calls = 0;
        callfitnessfunctionfortranopenmp_(record, &e, U, &D, xl, xu, nlc, &idp);
        CHECK(g_calls == 1 && memcmp(g_seen, X, sizeof X) == 0,
              "log variant, global entry (family_slave %d): the objective does not get E(U)", fs);
        CHECK(memcmp(U, U0, sizeof U) == 0, "log variant, global entry (family_slave %d): the caller's point "
              "changed", fs);
    }
    callfitnessfunctionfortranopenmp2_(record, &e, U, nlc, &idp);
    CHECK(memcmp(g_seen, X, sizeof X) == 0 && memcmp(U, U0, sizeof U) == 0,
          "log variant, dhc entry: the objective does not get E(U), or the caller's point changed");
    /* a combination past b: corrected in the METHOD's box, then mapped */
    e.execution.family_slave = 0;
    U[2] = s->b[2] + 0.25;
    callfitnessfunctionfortranopenmp_(record, &e, U, &D, xl, xu, nlc, &idp);
    CHECK(U[2] == s->b[2], "log variant: the entry's correction did not put y on b (%.17g, b %.17g)", U[2], s->b[2]);
    CHECK(g_seen[2] <= UB[2] && g_seen[2] >= UB[2] - 1e-12, "log variant: E(b) is not on ub (%.17g)", g_seen[2]);
    hpcopt_sampling_free(s);

    /* the natural variant: the method's point is the objective's, bit for bit */
    entry_exp(&e, "ScatterSearch", 0);
    s = e.test.bench.sampling;
    for (i = 0; i < NV; i++) U[i] = LB[i] + 0.3 * (UB[i] - LB[i]);
    memcpy(U0, U, sizeof U);
    for (fs = 0; fs <= 1; fs++) {
        e.execution.family_slave = fs;
        callfitnessfunctionfortranopenmp_(record, &e, U, &D, LB, UB, nlc, &idp);
        CHECK(memcmp(g_seen, U0, sizeof U0) == 0 && memcmp(U, U0, sizeof U0) == 0,
              "natural variant, global entry (family_slave %d): the objective does not see U itself", fs);
    }
    callfitnessfunctionfortranopenmp2_(record, &e, U, nlc, &idp);
    CHECK(memcmp(g_seen, U0, sizeof U0) == 0, "natural variant, dhc entry: the objective does not see U itself");
    CHECK(hpcopt_eval_point(&e, U, NV, "test") == U, "natural variant: hpcopt_eval_point is not U itself");
    hpcopt_sampling_free(s);
    printf("ok  : the objective entries: E(U) in the log variant (U kept, corrected in the method box), U itself "
           "in the natural one\n");
}

static int g_k_which;          /* 0 global entry, 1 dhc entry, 2 local-solver start point */
static double g_k_point[NV];
static void child_entry_check(void)
{
    experiment_total e;
    double nlc[1], U[NV], xl[NV], xu[NV];
    int D = NV, idp = 0, n = NV, i;
    setenv("HPCOPT_CHECK_BOX", "1", 1);
    hpcopt_box_check_refresh();
    entry_exp(&e, "shade", 1);
    for (i = 0; i < NV; i++) { xl[i] = e.test.bench.sampling->a[i]; xu[i] = e.test.bench.sampling->b[i]; }
    memcpy(U, g_k_point, sizeof U);
    if (g_k_which == 0) callfitnessfunctionfortranopenmp_(record, &e, U, &D, xl, xu, nlc, &idp);
    else if (g_k_which == 1) callfitnessfunctionfortranopenmp2_(record, &e, U, nlc, &idp);
    else hpcopt_check_box_ls_(&e, U, &n, "dhc                 ", 20);
}

static void case_entry_checks(void)
{
    char out[4096], err[4096];
    hpcopt_sampling_space *s = as_setup(1);
    int rc, i, w;
    const char *site[3] = { "callfitnessfunctionfortranopenmp_ (global phase",
                            "callfitnessfunctionfortranopenmp2_ (dhc, the method's point, before E)",
                            "call_local_solver (start point of dhc)" };

    if (s == NULL) { CHECK(0, "entry checks: build returned NULL"); return; }
    for (w = 0; w < 3; w++) {
        /* a method point on the edges of its box: passes */
        g_k_which = w;
        for (i = 0; i < NV; i++) g_k_point[i] = (i % 2) ? s->a[i] : s->b[i];
        rc = run_child(child_entry_check, out, sizeof out, err, sizeof err);
        CHECK(rc == 0, "check, %s: a method point on its box was refused (rc %d, %.300s)", site[w], rc, err);
    }
    /* a NATURAL point where the method's is expected: B2's 0.5 is above b = log 0.88 */
    for (i = 0; i < NV; i++) g_k_point[i] = 0.5 * (s->a[i] + s->b[i]);
    g_k_point[0] = 0.5;
    for (w = 1; w < 3; w++) {   /* the global entry corrects first, by design: 0.5 is put on b */
        g_k_which = w;
        rc = run_child(child_entry_check, out, sizeof out, err, sizeof err);
        CHECK(rc == 60 && strstr(err, site[w]) != NULL && strstr(err, "first x[0] = 0.5") != NULL,
              "check, %s: a natural point handed in as the method's was not refused at that site (rc %d, %.300s)",
              site[w], rc, err);
    }
    g_k_which = 0;
    rc = run_child(child_entry_check, out, sizeof out, err, sizeof err);
    CHECK(rc == 0, "check, global entry: the corrected point was refused (rc %d, %.300s)", rc, err);
    hpcopt_sampling_free(s);
    printf("ok  : HPCOPT_CHECK_BOX in the log variant: the method's point on the sampling box before E, and a "
           "local solver's start point\n");
}

#ifdef HPCOPT_TEST_CHARGE
static void case_charge(void)
{
    experiment_total e;
    double xu[NV], xl[NV], x0[NV] = { 0.05, 3e-9, 1.25, -7.5e20, 0.5 }, f0[1] = { 2.5 }, pt[NV], fx[1], y[NV];
    double *X0[1];
    int n = NV, pos = 0, ineq = 0;

    X0[0] = x0;
    entry_exp(&e, "ScatterSearch", 1);
    e.test.bench.X0 = X0; e.test.bench.F0 = f0; e.test.bench.number_init_sol = 1;
    chargebounds_(&e, xu, xl, &n);
    CHECK(memcmp(xl, e.test.bench.sampling->a, sizeof xl) == 0 && memcmp(xu, e.test.bench.sampling->b, sizeof xu) == 0,
          "charge, log variant: chargebounds_ does not hand the method the sampling box");
    memset(xl, 0, sizeof xl); memset(xu, 0, sizeof xu);
    chargeboundsnconst_(&e, xu, xl, &n, NULL, NULL, &ineq);
    CHECK(memcmp(xl, e.test.bench.sampling->a, sizeof xl) == 0 && memcmp(xu, e.test.bench.sampling->b, sizeof xu) == 0,
          "charge, log variant: chargeboundsnconst_ does not hand the method the sampling box");
    loadinitpoints_(&e, pt, &pos, fx);
    hpcopt_sampling_natural_to_method(e.test.bench.sampling, x0, y);
    CHECK(memcmp(pt, y, sizeof y) == 0 && fx[0] == 2.5, "charge, log variant: loadinitpoints_ is not N(x0), fx kept");
    hpcopt_sampling_free(e.test.bench.sampling);

    entry_exp(&e, "ScatterSearch", 0);
    e.test.bench.X0 = X0; e.test.bench.F0 = f0; e.test.bench.number_init_sol = 1;
    chargebounds_(&e, xu, xl, &n);
    CHECK(memcmp(xl, LB, sizeof xl) == 0 && memcmp(xu, UB, sizeof xu) == 0,
          "charge, natural variant: chargebounds_ is not [lb, ub] bit for bit");
    chargeboundsnconst_(&e, xu, xl, &n, NULL, NULL, &ineq);
    CHECK(memcmp(xl, LB, sizeof xl) == 0 && memcmp(xu, UB, sizeof xu) == 0,
          "charge, natural variant: chargeboundsnconst_ is not [lb, ub] bit for bit");
    loadinitpoints_(&e, pt, &pos, fx);
    CHECK(memcmp(pt, x0, sizeof x0) == 0, "charge, natural variant: loadinitpoints_ is not x0 bit for bit");
    hpcopt_sampling_free(e.test.bench.sampling);
    printf("ok  : chargebounds_, chargeboundsnconst_ (verbatim): the sampling box in the log variant, [lb, ub] "
           "otherwise; loadinitpoints_: N(x0) in the log variant, x0 otherwise\n");
}
#endif

int main(void)
{
    case_kinds();
    case_natural_variant();
    case_log_variant_helpers();
    case_output_size();
    case_chain_rule();
    /* The forked setups first: hpcopt_setup_sampling_space prints the stdout line once
       per process, and a child inherits the flag of a parent that has already printed. */
    case_banner();
    case_refusals();
    case_check_box();
    case_entry_checks();
    case_generator();
    case_entries();
#ifdef HPCOPT_TEST_CHARGE
    case_charge();
#else
    printf("note: chargebounds_/loadinitpoints_ are checked by block 1na, which extracts them (-DHPCOPT_TEST_CHARGE)\n");
#endif
    printf("\n%s: %d checks, %d failed\n", failures ? "FAILED" : "PASSED", checks, failures);
    return failures != 0;
}
