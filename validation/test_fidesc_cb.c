/* test_fidesc_cb.c -- block 1fc of validation/run_all_tests.sh.
 *
 * callfidesc_ and its callback (the fidesc adapter region of
 * src/method_module/localsolvers.c), extracted VERBATIM by the block with the
 * FIDES_* codes, the gn_shared region and the two helpers they call
 * (fidesc_block.inc, ls_helpers.inc), against the vendored fidesc (src/fidesc)
 * and what the adapter calls, linked as shipped: E and the box check
 * (evaluationinterface.c), the guards (ls_budget.c), the sampling space, the
 * anytime record, the Gauss-Newton convention (ls_gn.c) and the real NIST
 * benchmark (nist_bench.c and its four objects).
 *
 *  1. the adapter's error table (the codes callfidesc_ documents): the code,
 *     x0, F0 and the count for each row, the native evaluation cap
 *     alone included;
 *  2. the callback: x0 in full, cost first after it, refusals not counted, the
 *     mode put back, the anytime record;
 *  3. the monitor, fidesc_configure and fidesc_exit_code, as units;
 *  4. the log-space chain rule of the gradient and of the Gauss-Newton matrix,
 *     and its symmetry;
 *  5. whole runs: cost first and full evaluation take the same iterates bit for
 *     bit, and callfidesc_ returns the same point.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <unistd.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <structure_paralleltestbed.h>
#include <evaluationinterface.h>
#include <ls_budget.h>
#include "ls_gn.h"
#include "sampling_space.h"
#include "anytime.h"
#include <fidesc.h>
#include "nist_bench.h"

/* What the code under test needs from the rest of the library. */
int evaluating_processes(experiment_total *exp) { (void) exp; return 1; }
void printtranslationmassage(void) { }

/* What localsolvers.c defines around the code under test. */
#define LS_T_SAFETY 3.0

/* The evaluation mode the code under test asks for. */
static int g_cost = 1, g_res = 0, g_jac = 0, g_grad = 0;
void setcomputeopt_(void *exp_, int cosf, int res, int jac, int hess, int gr)
{
    experiment_total *e = (experiment_total *) exp_;
    (void) hess;
    g_cost = cosf; g_res = res; g_jac = jac; g_grad = gr;
    e->execution.compute_costfunction = cosf;
    e->execution.compute_residual = res;
    e->execution.compute_jacobian = jac;
    e->execution.compute_hessian = 0;
    e->execution.compute_gradient = gr;
}

/* fidesc's forced-failure hooks (src/fidesc/roots.c): C-only test entry points,
 * not in fidesc.h, the twins of fides' tests monkeypatching scipy. */
int fx_test_hook_set(const char *name, int mode);
void fx_test_hook_reset(void);

/* sampling_space.c, declared in no header the test includes. */
void hpcopt_setup_sampling_space(experiment_total *exp);

#include "ls_helpers.inc"
#include "fidesc_block.inc"

static int checks = 0, failures = 0;
#define CHECK(cond, ...)                                                      \
    do {                                                                      \
        checks++;                                                             \
        if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } \
    } while (0)

/* ---- the objectives ---------------------------------------------------- */
/* DECAY: block 1fs' residual model, r_k = a_k x0 exp(-b_k x1) + c_k x2 - d_k
 * (n 3, m 4). ROSEN: Rosenbrock's residuals, r = (10 (x1 - x0^2), 1 - x0)
 * (n 2, m 2). NIST: nistfunction itself. The cost and gradient are those of the
 * class's convention (ls_gn.c), from r and the column-major J. */
enum { M_DECAY = 0, M_ROSEN = 1, M_NIST = 2 };
#define NMAX 9
static const double A_[4] = { 1.0, 2.0, 0.5, 1.5 }, B_[4] = { 0.1, 0.5, 1.0, 2.0 },
                    C_[4] = { 0.3, -0.2, 0.1, 0.4 }, D_[4] = { 1.0, 0.5, 2.0, 0.1 };
static int    g_model = M_ROSEN;
static long   g_calls = 0, g_calls_cost = 0, g_calls_full = 0;   /* objective calls, by mode */
static int    g_first_full = -1;      /* 1: the search's first call was a full evaluation */
static long   g_nan_at = 0;           /* the objective call (1-based) that answers NaN; 0 none */
static long   g_hook_at = 0;          /* the call during which fidesc's Newton hook is set; 0 none */

static int model_m(void) { return g_model == M_DECAY ? 4 : 2; }

static void model_rj(const double *x, double *r, double *J)
{
    int k;
    if (g_model == M_DECAY) {
        for (k = 0; k < 4; k++) {
            double e = exp(-B_[k] * x[1]);
            r[k] = A_[k] * x[0] * e + C_[k] * x[2] - D_[k];
            J[k + 0 * 4] = A_[k] * e;
            J[k + 1 * 4] = -A_[k] * B_[k] * x[0] * e;
            J[k + 2 * 4] = C_[k];
        }
    } else {
        r[0] = 10.0 * (x[1] - x[0] * x[0]);
        r[1] = 1.0 - x[0];
        J[0 + 0 * 2] = -20.0 * x[0];
        J[1 + 0 * 2] = -1.0;
        J[0 + 1 * 2] = 10.0;
        J[1 + 1 * 2] = 0.0;
    }
}

static double cost_of(int conv, int n, int m, const double *r, const double *J, double *g)
{
    double ssq = 0.0, nr, f;
    int k, j;
    for (k = 0; k < m; k++) ssq += r[k] * r[k];
    nr = sqrt(ssq);
    f = (conv == GN_HALF_SSQ) ? 0.5 * ssq + 1.0 : (conv == GN_NORM) ? nr : ssq;
    if (g != NULL)
        for (j = 0; j < n; j++) {
            double s = 0.0;
            for (k = 0; k < m; k++) s += J[k + j * m] * r[k];
            g[j] = (conv == GN_HALF_SSQ) ? s : (conv == GN_NORM) ? s / nr : 2.0 * s;
        }
    return f;
}

static void *objective(double *x, void *data)
{
    experiment_total *e = (experiment_total *) data;
    output_function *o;
    const int n = e->test.bench.dim, m = model_m();
    const int conv = ls_gn_convention(e->test.bench.type);
    double r[4], J[8 * 2], g[NMAX];

    g_calls++;
    if (g_grad || g_jac) g_calls_full++; else g_calls_cost++;
    if (g_first_full < 0) g_first_full = (g_grad || g_jac);
    if (g_hook_at && g_calls == g_hook_at) fx_test_hook_set("newton", FIDES_ERR_VALUE);
    if (g_model == M_NIST) return nistfunction(x, data);
    o = (output_function *) calloc(1, sizeof *o);
    model_rj(x, r, J);
    o->value = cost_of(conv, n, m, r, J, g);
    if (g_nan_at && g_calls == g_nan_at) o->value = NAN;
    if (g_res) {
        o->size_r = m;
        o->R = (double *) malloc(m * sizeof(double));
        memcpy(o->R, r, m * sizeof(double));
    }
    if (g_jac) {
        o->size_j = m * n;
        o->J = (double *) malloc((size_t) m * n * sizeof(double));
        memcpy(o->J, J, (size_t) m * n * sizeof(double));
    }
    if (g_grad) {
        o->size_grad = n;
        o->g = (double *) malloc(n * sizeof(double));
        memcpy(o->g, g, n * sizeof(double));
    }
    return o;
}


/* ---- the experiment ---------------------------------------------------- */
static experiment_total g_exp;
static experiment_method_ScatterSearch g_method;
static local_options g_lopt;
static double g_lb[NMAX], g_ub[NMAX];
static const double DECAY_LB[3] = { 0.1, -1.0, 0.0 }, DECAY_UB[3] = { 10.0, 3.0, 4.0 };

/* type "nist" for all three objectives: GN_SSQ, f = sum(r^2), H = 2 J^T J.
 * idp 1: the setup banner and the residual-convention check are rank 0's. */
static void make_exp(int model, int nist_id)
{
    int j;
    hpcopt_sampling_free(g_exp.test.bench.sampling);
    memset(&g_exp, 0, sizeof g_exp);
    memset(&g_method, 0, sizeof g_method);
    memset(&g_lopt, 0, sizeof g_lopt);
    g_lopt.evalmax = 1000;
    g_lopt.solver = (char *) "fidesc";
    g_method.loptions = &g_lopt;
    g_method.eSSversion = (char *) "ScatterSearch";
    g_exp.methodScatterSearch = &g_method;
    g_exp.test.bench.type = "nist";
    g_exp.test._log = 0;
    g_exp.test.log_search = 0;
    g_exp.test.local_search = 1;
    g_exp.test.maxtime = 0.0;              /* no time budget unless a case sets one */
    g_exp.test.VTR = 1e300;
    g_exp.execution.NPROC = 1;
    g_exp.execution.idp = 1;
    g_model = model;
    if (model == M_NIST) {
        setup_nist_benchmark(&g_exp, nist_id, 1);   /* dim, box, start points, sampling space */
    } else {
        const int n = (model == M_DECAY) ? 3 : 2;
        for (j = 0; j < n; j++) {
            g_lb[j] = (model == M_DECAY) ? DECAY_LB[j] : -2.0;
            g_ub[j] = (model == M_DECAY) ? DECAY_UB[j] : 2.0;
        }
        g_exp.test.bench.dim = n;
        g_exp.test.bench.min_dom = g_lb;
        g_exp.test.bench.max_dom = g_ub;
        hpcopt_setup_sampling_space(&g_exp);
    }
    budget_global_reset();
    hpcopt_anytime_begin_run(&g_exp, NULL);   /* test.output 0: counts, writes no file */
    g_calls = g_calls_cost = g_calls_full = 0;
    g_first_full = -1;
    g_nan_at = 0;
    g_hook_at = 0;
    fx_test_hook_reset();
    setcomputeopt_(&g_exp, 1, 0, 0, 0, 0);
}

/* The objective's cost at x, outside every count: the reference. */
static double cost_at(const double *x)
{
    int s[4] = { g_cost, g_res, g_jac, g_grad }, ff = g_first_full;
    long c[3] = { g_calls, g_calls_cost, g_calls_full }, nan_at = g_nan_at, hook_at = g_hook_at;
    output_function *o;
    double v;

    g_nan_at = 0; g_hook_at = 0;
    setcomputeopt_(&g_exp, 1, 0, 0, 0, 0);
    o = (output_function *) objective((double *) x, (void *) &g_exp);
    v = o->value;
    deallocateoutputfunction_(o, &g_exp);
    setcomputeopt_(&g_exp, s[0], s[1], s[2], 0, s[3]);
    g_calls = c[0]; g_calls_cost = c[1]; g_calls_full = c[2]; g_first_full = ff;
    g_nan_at = nan_at; g_hook_at = hook_at;
    return v;
}

/* callfidesc_ as localsolver.f90 calls it, its line captured: the exit code. */
static char g_line[2048];
static int run_search(int use_gn, double *x, double *F, long *neval, int maxevals,
                      double *lb, double *ub)
{
    int fd[2], saved, mode = use_gn, code = 999;
    long iter = 0;
    ssize_t k, got = 0;
    char *p;

    fflush(stdout);
    if (pipe(fd) != 0) return 998;
    saved = dup(1);
    dup2(fd[1], 1);
    close(fd[1]);
    callfidesc_(&g_exp, objective, x, F, neval, &maxevals, &iter, ub, lb, &mode);
    fflush(stdout);
    dup2(saved, 1);
    close(saved);
    while (got < (ssize_t) sizeof g_line - 1 &&
           (k = read(fd[0], g_line + got, sizeof g_line - 1 - got)) > 0)
        got += k;
    close(fd[0]);
    g_line[got] = 0;
    p = strstr(g_line, "fidesc gn=");
    if (p == NULL || sscanf(p, "fidesc gn=%*d exit=%d", &code) != 1) code = 999;
    return code;
}

/* 1. THE SPEC'S ERROR TABLE, row by row, in both modes. */
static void case_table(int gn)
{
    double lb[2] = { -2.0, -2.0 }, ub[2] = { 2.0, 2.0 };
    double x[2], F, f0;
    long nev;
    int code;
    const char *m = gn ? "fidesc.gn" : "fidesc";

    /* no time left before the start: 1 s of budget and a 3 s safety margin */
    make_exp(M_ROSEN, 0);
    g_exp.test.maxtime = 1.0;
    ls_budget_mark_start(&g_exp);
    x[0] = -1.2; x[1] = 1.0; F = 123.0; nev = 5;
    code = run_search(gn, x, &F, &nev, 100, lb, ub);
    CHECK(code == -7 && g_calls == 0 && x[0] == -1.2 && x[1] == 1.0 && F == 123.0 && nev == 5,
          "%s, no time left: -7, nothing evaluated, x0/F0/count as they came (code %d, %ld calls)",
          m, code, g_calls);
    CHECK(strstr(g_line, "budget_exhausted=1") != NULL && ls_budget_search_ran() == 0,
          "%s, no time left: the line says budget_exhausted=1 and the search is recorded as not run", m);

    /* fides_create refuses the box: lb > ub, then a NaN bound */
    make_exp(M_ROSEN, 0);
    {
        double blb[2] = { 1.0, -2.0 }, bub[2] = { -1.0, 2.0 };
        x[0] = 0.0; x[1] = 1.0; F = 123.0; nev = 5;
        code = run_search(gn, x, &F, &nev, 100, blb, bub);
        CHECK(code == -100 && strstr(g_line, "status=ValueError") != NULL && g_calls == 0 &&
              x[0] == 0.0 && x[1] == 1.0 && F == 123.0 && nev == 5,
              "%s, lb > ub: -100 (ValueError on the line), nothing evaluated, x0/F0/count unchanged (code %d)",
              m, code);
        blb[0] = NAN; bub[0] = 2.0;
        code = run_search(gn, x, &F, &nev, 100, blb, bub);
        CHECK(code == -100 && strstr(g_line, "status=ValueError") != NULL && g_calls == 0 && nev == 5,
              "%s, a NaN bound: -100 (ValueError), nothing evaluated (code %d)", m, code);
    }

    /* x0 beyond fidesc's bound margin (100 ulp): its setup refuses it unevaluated */
    make_exp(M_ROSEN, 0);
    x[0] = 2.0 + 1e-6; x[1] = 1.0; F = 123.0; nev = 5;
    code = run_search(gn, x, &F, &nev, 100, lb, ub);
    CHECK(code == -4 && g_calls == 0 && x[0] == 2.0 + 1e-6 && F == 123.0 && nev == 5,
          "%s, x0 outside the box: -4 before any evaluation, x0/F0/count unchanged (code %d, %ld calls)",
          m, code, g_calls);

    /* x0 the objective cannot evaluate */
    make_exp(M_ROSEN, 0);
    g_nan_at = 1;
    x[0] = -1.2; x[1] = 1.0; F = 123.0; nev = 5;
    code = run_search(gn, x, &F, &nev, 100, lb, ub);
    CHECK(code == -6 && g_calls == 1 && g_first_full == 1 && x[0] == -1.2 && F == 123.0 && nev == 6,
          "%s, x0 not evaluable: -6 after one full evaluation, counted; x0/F0 unchanged (code %d, %ld calls)",
          m, code, g_calls);

    /* the guard refuses x0: *maxevals 1 arms ls_budget so that the first call is refused */
    make_exp(M_ROSEN, 0);
    x[0] = -1.2; x[1] = 1.0; F = 123.0; nev = 5;
    code = run_search(gn, x, &F, &nev, 1, lb, ub);
    CHECK(code == -7 && g_calls == 0 && x[0] == -1.2 && F == 123.0 && nev == 5,
          "%s, the guard refuses x0: -7, no evaluation, x0/F0/count unchanged (code %d, %ld calls)",
          m, code, g_calls);

    /* converged: the minimum, F0 its cost, the count what the objective saw */
    make_exp(M_ROSEN, 0);
    x[0] = -1.2; x[1] = 1.0; F = 123.0; nev = 5;
    code = run_search(gn, x, &F, &nev, 1000, lb, ub);
    CHECK(code >= 1 && code <= 3 && fabs(x[0] - 1.0) < 1e-4 && fabs(x[1] - 1.0) < 1e-4 && F < 1e-10,
          "%s, Rosenbrock from (-1.2, 1): converges (code %d) to (%.6g, %.6g), F0 %.3g",
          m, code, x[0], x[1], F);
    CHECK(F == cost_at(x), "%s: F0 is the cost at the returned x, bit for bit", m);
    CHECK(nev - 5 == g_calls && g_exp.execution.inner_ls_evals == g_calls,
          "%s: the count grows by the evaluations made (%ld), as inner_ls_evals (%ld)",
          m, nev - 5, g_exp.execution.inner_ls_evals);
    CHECK(g_first_full == 1 && g_calls_cost > 0,
          "%s: x0 in full, later points cost first (%ld cost-only, %ld full)", m, g_calls_cost, g_calls_full);

    /* a trial point that cannot be evaluated is a rejected step: the search goes on */
    make_exp(M_ROSEN, 0);
    g_nan_at = 3;
    x[0] = -1.2; x[1] = 1.0; F = 123.0; nev = 5;
    code = run_search(gn, x, &F, &nev, 1000, lb, ub);
    CHECK(code >= 1 && code <= 3 && F < 1e-10 && g_calls > 3,
          "%s, the third evaluation is NaN: the search goes on and converges (code %d, F0 %.3g)", m, code, F);

    /* the guard or the cap mid-run: -7 at the best point */
    make_exp(M_ROSEN, 0);
    x[0] = -1.2; x[1] = 1.0; F = 123.0; nev = 5;
    f0 = cost_at(x);
    code = run_search(gn, x, &F, &nev, 8, lb, ub);
    CHECK(code == -7 && strstr(g_line, "budget_exhausted=1") != NULL &&
          g_exp.execution.inner_ls_evals <= 9 && nev - 5 == g_exp.execution.inner_ls_evals,
          "%s, *maxevals 8: -7 after %ld evaluations (at most 9: a trial after the last loop head costs two)",
          m, g_exp.execution.inner_ls_evals);
    CHECK(F < f0 && F == cost_at(x), "%s, *maxevals 8: the best point is returned (F0 %.6g < %.6g, its cost)",
          m, F, f0);
}

/* fidesc's own error after its setup: its Newton root finder forced to fail
 * from the second evaluation on (fx_test_hook_set, the twin of fides' tests'
 * failing newton): -100, with the best point seen. */
static void case_exception(int gn)
{
    double lb[2] = { -2.0, -2.0 }, ub[2] = { 2.0, 2.0 };
    double x[2], F, f0;
    long nev;
    int code;
    const char *m = gn ? "fidesc.gn" : "fidesc";

    make_exp(M_ROSEN, 0);
    x[0] = -1.9; x[1] = 1.9; F = 123.0; nev = 5;
    f0 = cost_at(x);
    g_hook_at = 2;
    code = run_search(gn, x, &F, &nev, 1000, lb, ub);
    fx_test_hook_reset();
    if (getenv("TFC_VERBOSE") != NULL) printf("      %s", g_line);
    CHECK(code == -100 && strstr(g_line, "status=ValueError") != NULL,
          "%s, the Newton root finder fails mid-run: -100 with ValueError on the line (code %d: %s)",
          m, code, g_line);
    CHECK(F <= f0 && F == cost_at(x) && nev - 5 == g_exp.execution.inner_ls_evals,
          "%s, -100: the best point seen is returned (F0 %.6g, start %.6g) and the count kept", m, F, f0);
}

/* the native cap alone: the guard never refuses (ls_budget_reset(0), as when
 * its stride skips checks), fidesc's own maxiter is far away, and the monitor
 * ends the search once *maxevals evaluations are made, cost-only ones included:
 * -7 through cap_stop at the best point, at most one trial past the cap. */
static void case_cap(int gn)
{
    double x0[2] = { -1.2, 1.0 }, f0;
    fidesc_ctx c;
    fides_fun fun;
    fides_hessian_update hu;
    fides_options opt;
    fides_optimizer *o = NULL;
    fides_result r;
    int st, code;
    long ev;
    const char *m = gn ? "fidesc.gn" : "fidesc";

    make_exp(M_ROSEN, 0);
    f0 = cost_at(x0);
    c.func = objective; c.exp = &g_exp; c.accepted = INFINITY;
    c.budget_exhausted = 0; c.cap_stop = 0;
    fidesc_configure(gn, 1000, 1.0e30, &c, &fun, &hu, &opt);
    c.maxevals = 8;
    if (gn) setcomputeopt_(&g_exp, 1, 1, 1, 0, 1);
    else    setcomputeopt_(&g_exp, 1, 0, 0, 0, 1);
    g_exp.execution.inner_ls_evals = 0;
    ls_budget_reset(0);
    st = fides_create(&o, 2, 0, g_exp.test.bench.min_dom, g_exp.test.bench.max_dom, &fun,
                      gn ? NULL : &hu, &opt);
    CHECK(st == FIDES_OK, "%s, the cap alone: fides_create (status %d)", m, st);
    if (st != FIDES_OK) return;
    fides_set_monitor(o, fidesc_monitor, (void *) &c);
    st = fides_minimize(o, x0, NULL, 0u, &r);
    code = fidesc_exit_code(st, &r, c.budget_exhausted, c.cap_stop);
    ev = g_exp.execution.inner_ls_evals;
    CHECK(code == -7 && c.cap_stop == 1 && c.budget_exhausted == 0 && st == FIDES_OK && r.stopped == 1 &&
          r.exitflag == FIDES_EXIT_MAXITER,
          "%s, the cap alone: the monitor stops the search, -7 through cap_stop (code %d, exitflag %d)",
          m, code, r.exitflag);
    CHECK(ev >= 8 && ev <= 9 && r.fval_min < f0 && r.fval_min == cost_at(r.x_min),
          "%s, the cap alone: %ld evaluations for a cap of 8, the best point kept (%.6g < %.6g)",
          m, ev, r.fval_min, f0);
    fides_destroy(o);
    setcomputeopt_(&g_exp, 1, 0, 0, 0, 0);
}

/* 2. THE CALLBACK, called directly. */
static void case_callback(void)
{
    double y[3] = { 1.5, 0.0, 0.4 }, f, g[3], H[9], r[4], J[12], gref[3], fref;
    fidesc_ctx c;
    long at0, n0;
    int i, j, nan_g, sym = 1, hok = 1;

    make_exp(M_DECAY, 0);
    c.func = objective; c.exp = &g_exp; c.maxevals = 1000; c.accepted = INFINITY;
    c.budget_exhausted = 0; c.cap_stop = 0;
    model_rj(y, r, J);
    fref = cost_of(GN_SSQ, 3, 4, r, J, gref);
    setcomputeopt_(&g_exp, 1, 0, 0, 0, 1);            /* the search's mode, fidesc */
    g_exp.execution.inner_ls_evals = 0;
    ls_budget_reset(0);
    at0 = hpcopt_anytime_counted();

    CHECK(fidesc_cb(y, &f, g, NULL, &c) == 0 && g_calls == 1 && g_calls_full == 1 && f == fref &&
          memcmp(g, gref, sizeof g) == 0 && g_exp.execution.inner_ls_evals == 1 &&
          hpcopt_anytime_counted() - at0 == 1 && hpcopt_anytime_records(NULL, NULL, NULL) == 0,
          "callback, no accepted value yet (x0): one full evaluation, counted (not recorded: derivative mode), "
          "f and g the model's");

    c.accepted = fref;                                /* the cost is not below it */
    fidesc_cb(y, &f, g, NULL, &c);
    nan_g = isnan(g[0]) && isnan(g[1]) && isnan(g[2]);
    CHECK(g_calls == 2 && g_calls_cost == 1 && f == INFINITY && nan_g && g_exp.execution.inner_ls_evals == 2,
          "callback, cost not below the accepted value: one cost-only evaluation, answered +inf with a NaN gradient");
    {
        /* fidesc_eval_cost evaluates in cost mode (site 10, ANYTIME_SITE_FIDESC): the
           record, empty after the derivative-mode evaluation above, takes its value. */
        const double *rfx = NULL;
        size_t nrec = hpcopt_anytime_records(NULL, NULL, &rfx);
        CHECK(hpcopt_anytime_counted() - at0 == 2 && nrec == 1 && rfx != NULL && rfx[0] == fref,
              "callback: the cost-only evaluation is a cost-mode row of the anytime record (%zu rows, counted %ld)",
              nrec, hpcopt_anytime_counted() - at0);
    }
    CHECK(g_cost == 1 && g_res == 0 && g_jac == 0 && g_grad == 1,
          "callback: the search's mode is put back after the cost alone");

    c.accepted = 2.0 * fref + 1.0;                    /* the cost is below it */
    fidesc_cb(y, &f, g, NULL, &c);
    CHECK(g_calls == 4 && g_calls_cost == 2 && g_calls_full == 2 && f == fref &&
          memcmp(g, gref, sizeof g) == 0 && g_exp.execution.inner_ls_evals == 4,
          "callback, cost below the accepted value: the cost alone, then the full evaluation (two counted)");

    setcomputeopt_(&g_exp, 1, 1, 1, 0, 1);            /* fidesc.gn */
    fidesc_cb(y, &f, g, H, &c);
    for (i = 0; i < 3; i++)
        for (j = 0; j < 3; j++) {
            double s = 0.0;
            int k;
            for (k = 0; k < 4; k++) s += J[k + i * 4] * J[k + j * 4];
            if (fabs(H[i * 3 + j] - 2.0 * s) > 1e-12 * (1.0 + fabs(2.0 * s))) hok = 0;
            if (memcmp(&H[i * 3 + j], &H[j * 3 + i], sizeof(double)) != 0) sym = 0;
        }
    CHECK(f == fref && hok && sym, "callback, Gauss-Newton: H = 2 J^T J, symmetric bit for bit");

    n0 = g_calls;
    g_nan_at = g_calls + 2;                           /* the full evaluation answers NaN */
    fidesc_cb(y, &f, g, H, &c);
    CHECK(g_calls == n0 + 2 && f == INFINITY && isnan(g[0]) && isnan(H[0]),
          "callback: a full evaluation that fails is +inf with NaN derivatives, and counted");
    g_nan_at = 0;

    ls_budget_reset(1);                               /* the next call is refused */
    n0 = g_calls;
    {
        long ev0 = g_exp.execution.inner_ls_evals;
        fidesc_cb(y, &f, g, NULL, &c);
        CHECK(g_calls == n0 && g_exp.execution.inner_ls_evals == ev0 && c.budget_exhausted == 1 &&
              f == INFINITY && isnan(g[0]),
              "callback, the guard refuses: no evaluation, not counted, budget_exhausted set, +inf");
        c.accepted = INFINITY; c.budget_exhausted = 0;
        ls_budget_reset(1);
        fidesc_cb(y, &f, g, NULL, &c);
        CHECK(g_calls == n0 && g_exp.execution.inner_ls_evals == ev0 && c.budget_exhausted == 1,
              "callback, the guard refuses x0's full evaluation: not counted either");
    }
    setcomputeopt_(&g_exp, 1, 0, 0, 0, 0);
}

/* 3. THE MONITOR, fidesc_configure AND fidesc_exit_code, as units. */
static void case_units(void)
{
    fidesc_ctx c;
    fides_progress p;
    fides_fun fun;
    fides_hessian_update hu;
    fides_options o, d;
    fides_result r;
    long ck;
    const int flags[8] = { 1, 2, 3, -1, -2, -3, -4, -5 };
    int i, all = 1;

    make_exp(M_ROSEN, 0);
    c.func = objective; c.exp = &g_exp; c.maxevals = 5; c.accepted = INFINITY;
    c.budget_exhausted = 0; c.cap_stop = 0;
    memset(&p, 0, sizeof p);
    p.fval = 3.0;
    ls_budget_reset(0);
    ck = ls_budget_debug_checkpoints();
    g_exp.execution.inner_ls_evals = 4;
    CHECK(fidesc_monitor(&p, &c) == 0 && c.accepted == 3.0 && c.cap_stop == 0,
          "monitor: keeps the accepted value, goes on below the cap");
    g_exp.execution.inner_ls_evals = 5;
    CHECK(fidesc_monitor(&p, &c) == 1 && c.cap_stop == 1, "monitor: stops at the cap, cap_stop set");
    c.cap_stop = 0; g_exp.execution.inner_ls_evals = 0; c.budget_exhausted = 1;
    CHECK(fidesc_monitor(&p, &c) == 1 && c.cap_stop == 0, "monitor: stops after a refusal");
    CHECK(ls_budget_debug_checkpoints() == ck, "monitor: asks the guard nothing");

    fidesc_configure(0, 5, 1.0e30, &c, &fun, &hu, &o);
    fides_options_default(&d);
    CHECK(fun.kind == FIDES_FUN_FG && fun.fgh == fidesc_cb && fun.res == NULL && fun.ctx == (void *) &c &&
          hu.kind == FIDES_HU_BFGS, "configure, fidesc: FG, fidesc_cb, BFGS");
    CHECK(o.maxiter == 5.0 && isinf(o.maxtime) && o.maxtime > 0.0,
          "configure: maxiter = *maxevals, the no-limit 1.0e30 becomes INFINITY");
    CHECK(o.fatol == d.fatol && o.frtol == d.frtol && o.xtol == d.xtol && o.gatol == d.gatol &&
          o.grtol == d.grtol && o.subspace_solver == d.subspace_solver &&
          o.stepback_strategy == d.stepback_strategy && o.theta_max == d.theta_max &&
          o.delta_init == d.delta_init && o.mu == d.mu && o.eta == d.eta && o.gamma1 == d.gamma1 &&
          o.gamma2 == d.gamma2 && o.history_file == d.history_file,
          "configure: every other option is fides' default");
    fidesc_configure(1, 7, 12.5, &c, &fun, &hu, &o);
    CHECK(fun.kind == FIDES_FUN_FGH && hu.kind == FIDES_HU_NONE && o.maxiter == 7.0 && o.maxtime == 12.5,
          "configure, fidesc.gn: FGH, no scheme, maxtime the time left");

    memset(&r, 0, sizeof r);
    r.initialized = 1; r.fval_min = 1.0; r.exitflag = FIDES_EXIT_FTOL;
    CHECK(fidesc_exit_code(FIDES_OK, &r, 1, 0) == -7 && fidesc_exit_code(FIDES_OK, &r, 0, 1) == -7 &&
          fidesc_exit_code(FIDES_ERR_LINALG, &r, 1, 0) == -7,
          "exit code: a refusal or the cap is -7, over everything");
    for (i = 0; i < 8; i++) {
        r.exitflag = flags[i];
        if (fidesc_exit_code(FIDES_OK, &r, 0, 0) != flags[i] ||
            fidesc_exit_code(FIDES_ERR_RUNTIME, &r, 0, 0) != flags[i]) all = 0;
    }
    CHECK(all, "exit code: fidesc's exitflag on ok and RuntimeError");
    r.exitflag = FIDES_EXIT_NOT_FINITE; r.fval_min = INFINITY;
    CHECK(fidesc_exit_code(FIDES_ERR_RUNTIME, &r, 0, 0) == -6, "exit code: setup ran, no finite point: -6");
    r.initialized = 0; r.exitflag = FIDES_EXIT_EXCEEDED_BOUNDARY;
    CHECK(fidesc_exit_code(FIDES_ERR_RUNTIME, &r, 0, 0) == -4, "exit code: x0 refused in the setup: -4");
    r.initialized = 1; r.fval_min = 1.0;
    CHECK(fidesc_exit_code(FIDES_ERR_LINALG, &r, 0, 0) == -100 && fidesc_exit_code(FIDES_ERR_NOMEM, &r, 0, 0) == -100 &&
          fidesc_exit_code(FIDES_ERR_VALUE, &r, 0, 0) == -100,
          "exit code: any other error is -100");
    CHECK(strcmp(fidesc_exit_str(-7), "budget_exhausted") == 0 && strcmp(fidesc_exit_str(-100), "exception") == 0 &&
          strcmp(fidesc_exit_str(-6), "point_not_evaluable") == 0 && strcmp(fidesc_exit_str(7), "unknown") == 0,
          "exit names: fides-cpp's table");
}

/* 4. THE CHAIN RULE IN THE LOG VARIANT, per convention. */
static void use_log_space(void)
{
    int want[3] = { 1, 1, 1 };
    hpcopt_sampling_space *s = hpcopt_sampling_build(3, g_lb, g_ub, want);
    s->search_log = 1;
    hpcopt_sampling_free(g_exp.test.bench.sampling);
    g_exp.test.bench.sampling = s;
    g_exp.test._log = 1;
    g_exp.test.log_search = 1;
}

static double f_at_y(int conv, const double *y, double *r)
{
    double x[3], J[12];
    hpcopt_sampling_method_to_natural(g_exp.test.bench.sampling, y, x);
    model_rj(x, r, J);
    return cost_of(conv, 3, 4, r, J, NULL);
}

static void case_chain(const char *type)
{
    const double y0[3] = { 0.4, 0.7, -1.0 };
    double y[3], f, g[3], H[9], Jy[12], rp[4], rm[4], scale = 0.0;
    fidesc_ctx c;
    int i, j, k, conv, rc, gok = 1, hok = 1, sym = 1;

    make_exp(M_DECAY, 0);
    g_exp.test.bench.type = type;
    conv = ls_gn_convention(type);
    use_log_space();
    c.func = objective; c.exp = &g_exp; c.maxevals = 1000; c.accepted = INFINITY;
    c.budget_exhausted = 0; c.cap_stop = 0;
    setcomputeopt_(&g_exp, 1, 1, 1, 0, 1);
    ls_budget_reset(0);
    memcpy(y, y0, sizeof y);
    rc = fidesc_eval_full(&c, y, &f, g, H);
    for (j = 0; j < 3; j++) {
        double h = 1e-6 * (1.0 + fabs(y0[j])), fp, fm, gfd;
        memcpy(y, y0, sizeof y); y[j] += h; fp = f_at_y(conv, y, rp);
        memcpy(y, y0, sizeof y); y[j] -= h; fm = f_at_y(conv, y, rm);
        gfd = (fp - fm) / (2.0 * h);
        if (fabs(g[j] - gfd) > 1e-6 * (1.0 + fabs(gfd))) gok = 0;
        for (k = 0; k < 4; k++) Jy[k + j * 4] = (rp[k] - rm[k]) / (2.0 * h);
    }
    for (i = 0; i < 3; i++)
        for (j = 0; j < 3; j++) {
            double s = 0.0;
            for (k = 0; k < 4; k++) s += Jy[k + i * 4] * Jy[k + j * 4];
            s *= ls_gn_alpha(conv);
            if (conv == GN_NORM) s = (s - g[i] * g[j]) / f;
            if (fabs(s) > scale) scale = fabs(s);
            if (memcmp(&H[i * 3 + j], &H[j * 3 + i], sizeof(double)) != 0) sym = 0;
        }
    for (i = 0; i < 3; i++)
        for (j = 0; j < 3; j++) {
            double s = 0.0;
            for (k = 0; k < 4; k++) s += Jy[k + i * 4] * Jy[k + j * 4];
            s *= ls_gn_alpha(conv);
            if (conv == GN_NORM) s = (s - g[i] * g[j]) / f;
            if (fabs(H[i * 3 + j] - s) > 1e-6 * (1.0 + scale)) hok = 0;
        }
    CHECK(rc == FIDESC_EVAL_OK && f == f_at_y(conv, y0, rp),
          "chain rule, %s (%s), log variant: the value is the cost at E(y)", type, ls_gn_convention_name(conv));
    CHECK(gok, "chain rule, %s: the gradient is d f / d y (central differences)", type);
    CHECK(hok && sym, "chain rule, %s: H is the convention's Gauss-Newton matrix of J_y, symmetric bit for bit", type);
    setcomputeopt_(&g_exp, 1, 0, 0, 0, 0);
}

/* 5. WHOLE RUNS: cost first against full evaluation, and callfidesc_. */
#define RCAP 20000
#define IDENT_MAXITER 100000
typedef struct {
    fidesc_ctx *c;
    long k;
    int over;
    long it[RCAP];
    double fv[RCAP], dl[RCAP], x[RCAP][NMAX];
} rec_t;
static rec_t g_rec[2];

static int rec_monitor(const fides_progress *p, void *ctx)
{
    rec_t *r = (rec_t *) ctx;
    if (r->k < RCAP) {
        r->it[r->k] = p->iteration;
        r->fv[r->k] = p->fval;
        r->dl[r->k] = p->delta;
        memcpy(r->x[r->k], p->x, (size_t) p->n * sizeof(double));
        r->k++;
    } else {
        r->over = 1;
    }
    return fidesc_monitor(p, r->c);
}

static int full_cb(const double *x, double *f, double *g, double *H, void *ctx)
{
    (void) fidesc_eval_full((fidesc_ctx *) ctx, x, f, g, H);
    return 0;
}

typedef struct { int status; fides_result r; double xmin[NMAX]; long nfull; } end_t;

static void drive(int use_gn, int cost_first, const double *x0, rec_t *rec, end_t *e)
{
    const int n = g_exp.test.bench.dim;
    fidesc_ctx c;
    fides_fun fun;
    fides_hessian_update hu;
    fides_options opt;
    fides_optimizer *o = NULL;
    long f0 = g_calls_full;

    c.func = objective; c.exp = &g_exp; c.maxevals = IDENT_MAXITER * 4L; c.accepted = INFINITY;
    c.budget_exhausted = 0; c.cap_stop = 0;
    fidesc_configure(use_gn, IDENT_MAXITER, 1.0e30, &c, &fun, &hu, &opt);
    if (!cost_first) fun.fgh = full_cb;
    if (use_gn) setcomputeopt_(&g_exp, 1, 1, 1, 0, 1);
    else        setcomputeopt_(&g_exp, 1, 0, 0, 0, 1);
    g_exp.execution.inner_ls_evals = 0;
    ls_budget_reset(0);                        /* no guard: nothing may cut either search */
    rec->c = &c; rec->k = 0; rec->over = 0;
    memset(e, 0, sizeof *e);
    e->status = fides_create(&o, n, 0, g_exp.test.bench.min_dom, g_exp.test.bench.max_dom, &fun,
                             use_gn ? NULL : &hu, &opt);
    if (e->status == FIDES_OK) {
        fides_set_monitor(o, rec_monitor, rec);
        e->status = fides_minimize(o, x0, NULL, 0u, &e->r);
        if (e->r.fval_min < INFINITY) memcpy(e->xmin, e->r.x_min, (size_t) n * sizeof(double));
        e->r.x = e->r.grad = e->r.hess = e->r.x_min = e->r.grad_min = NULL;   /* freed below */
        fides_destroy(o);
    }
    e->nfull = g_calls_full - f0;
    setcomputeopt_(&g_exp, 1, 0, 0, 0, 0);
}

static long g_runs = 0, g_full_all = 0, g_full_cf = 0;

static void identity(const char *what, int use_gn, const double *x0)
{
    const int n = g_exp.test.bench.dim;
    rec_t *a = &g_rec[0], *b = &g_rec[1];
    end_t ea, eb;
    double x[NMAX], F = 1e300;
    long nev = 0, i;
    int same, code, want;

    drive(use_gn, 0, x0, a, &ea);
    drive(use_gn, 1, x0, b, &eb);
    same = !a->over && !b->over && a->k == b->k;
    for (i = 0; same && i < a->k; i++)
        if (a->it[i] != b->it[i] || memcmp(&a->fv[i], &b->fv[i], sizeof(double)) != 0 ||
            memcmp(&a->dl[i], &b->dl[i], sizeof(double)) != 0 ||
            memcmp(a->x[i], b->x[i], (size_t) n * sizeof(double)) != 0) same = 0;
    CHECK(same, "%s %s: cost first and full evaluation take the same iterates (%ld and %ld loop heads)",
          what, use_gn ? "gn" : "bfgs", a->k, b->k);
    CHECK(ea.status == eb.status && ea.r.exitflag == eb.r.exitflag && ea.r.iterations == eb.r.iterations &&
          memcmp(&ea.r.fval_min, &eb.r.fval_min, sizeof(double)) == 0 &&
          memcmp(ea.xmin, eb.xmin, (size_t) n * sizeof(double)) == 0,
          "%s %s: the same end (status %d/%d, exitflag %d/%d, best %.10g/%.10g)", what, use_gn ? "gn" : "bfgs",
          ea.status, eb.status, ea.r.exitflag, eb.r.exitflag, ea.r.fval_min, eb.r.fval_min);
    memcpy(x, x0, (size_t) n * sizeof(double));
    code = run_search(use_gn, x, &F, &nev, IDENT_MAXITER, g_exp.test.bench.min_dom, g_exp.test.bench.max_dom);
    want = fidesc_exit_code(eb.status, &eb.r, 0, 0);
    if (eb.r.fval_min < INFINITY)
        CHECK(code == want && memcmp(x, eb.xmin, (size_t) n * sizeof(double)) == 0 && F == eb.r.fval_min,
              "%s %s: callfidesc_ ends as the cost-first search (code %d/%d) at its best point",
              what, use_gn ? "gn" : "bfgs", code, want);
    else
        CHECK(code == want && memcmp(x, x0, (size_t) n * sizeof(double)) == 0 && F == 1e300,
              "%s %s: callfidesc_ ends as the cost-first search (code %d/%d), x0/F0 unchanged",
              what, use_gn ? "gn" : "bfgs", code, want);
    g_runs++;
    g_full_all += ea.nfull;
    g_full_cf += eb.nfull;
    if (getenv("TFC_VERBOSE") != NULL)
        printf("      %-22s %-4s code %4d  loop heads %5ld  best %.10g  full evaluations %ld -> %ld\n",
               what, use_gn ? "gn" : "bfgs", code, b->k, eb.r.fval_min, ea.nfull, eb.nfull);
}

static void case_identity(void)
{
    const double rs[3][2] = { { -1.2, 1.0 }, { -1.9, 1.9 }, { 0.5, -1.5 } };
    const double ds[2][3] = { { 1.5, 0.0, 0.4 }, { 5.0, 2.0, 3.0 } };
    char what[64];
    int gn, s, id;
    const int failures0 = failures;

    for (gn = 0; gn < 2; gn++) {
        for (s = 0; s < 3; s++) {
            make_exp(M_ROSEN, 0);
            snprintf(what, sizeof what, "rosenbrock start %d", s + 1);
            identity(what, gn, rs[s]);
        }
        for (s = 0; s < 2; s++) {
            make_exp(M_DECAY, 0);
            snprintf(what, sizeof what, "decay start %d", s + 1);
            identity(what, gn, ds[s]);
        }
        for (id = 1; id <= 27; id++)
            for (s = 0; s < 2; s++) {
                double x0[NMAX];
                make_exp(M_NIST, id);
                memcpy(x0, g_exp.test.bench.X0[s], (size_t) g_exp.test.bench.dim * sizeof(double));
                snprintf(what, sizeof what, "nist %d start %d", id, s + 1);
                identity(what, gn, x0);
            }
    }
    CHECK(g_runs == 118, "whole runs: %ld searches compared, expected 118", g_runs);
    /* The summary is a pass line only when no check of the whole runs failed. */
    if (failures == failures0)
        printf("ok  : whole runs: %ld searches (Rosenbrock, decay, 27 NIST x 2 starts; BFGS and GN), the same iterates "
               "cost first; derivative evaluations %ld with full evaluation, %ld cost first\n",
               g_runs, g_full_all, g_full_cf);
    else
        printf("FAIL: whole runs: %d of the checks over %ld searches failed (see above)\n",
               failures - failures0, g_runs);
}

int main(void)
{
    unsetenv("HPCOPT_CHECK_BOX");
    unsetenv("HPCOPT_BOUNDCHK");
    case_table(0);
    case_table(1);
    case_exception(0);
    case_exception(1);
    case_cap(0);
    case_cap(1);
    case_callback();
    case_units();
    case_chain("systemBiology_AMIGO");
    case_chain("systemBiology_PETAB");
    case_chain("pythonNLP");
    case_identity();
    printf("%s: test_fidesc_cb: %d checks, %d failed\n", failures ? "FAIL" : "ok  ", checks, failures);
    return failures ? 1 : 0;
}
