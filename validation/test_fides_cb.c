/* validation/test_fides_cb.c -- block 1fs.
 *
 * WHAT A fides LOCAL SEARCH COUNTS, AND WHAT IT HANDS FIDES. callfides_ and
 * fides_eval_cb (src/method_module/localsolvers.c) are extracted VERBATIM by the
 * suite block -- fides_block.inc, from the FIDES_* codes to the end of
 * callfides_; ls_helpers.inc, ls_bound_check and ls_check_residual_convention --
 * with fides itself replaced by a scripted fidescpp_minimize that makes the
 * callbacks a search makes, at the points the case gives it. Everything they
 * call -- the run-time guard, the evaluation entry's E and box check, the
 * anytime record, the Gauss-Newton convention, BLAS's dsyrk -- is linked as
 * shipped. The objective is a residual model with its analytic Jacobian, made
 * into the cost and the gradient of each problem class's convention (ls_gn.c).
 *
 *   count   a search whose guard refuses part of its callbacks adds to the run's
 *           count the evaluations it made and nothing else, and so does the
 *           anytime record. Until 2026-10-21 callfides_ added fides' count of
 *           callbacks, refusals included (measurement T's finding).
 *   answers what fides_eval_cb hands fides (include/method_module/fides_wrap.hpp):
 *           a point the objective could not evaluate -- DBL_MAX (AMIGO's failed
 *           integration), NaN, an infinity, no gradient, no Jacobian in
 *           Gauss-Newton mode -- is +inf, a rejected step; a refusal of the guard
 *           is DBL_MAX with zero derivatives, the stop. Until 2026-10-21 both were
 *           DBL_MAX with a zero gradient, which fides took for convergence.
 *   convention  ls_check_residual_convention warns when the cost is not what
 *           the residuals give in the class's convention (an AMIGO model on
 *           llk), and no longer for VEP (cost ||R||) or PEtab (0.5 sum(r^2) +
 *           const), whose runs it told they minimised a different function.
 *   chain   <log_search> 1: fides searches the sampling space y, the objective
 *           gets E(y), and what fides is handed is d f / d y and the Gauss-Newton
 *           Hessian of J_y = J_x diag(dx/dy) in the class's convention -- held to
 *           central finite differences in y of f(E(y)) and r(E(y)), for the three
 *           conventions (SSQ, HALF_SSQ, NORM), on a box with each kind of log
 *           variable (lb > 0, lb < 0 with its shift, lb = 0); and in the natural
 *           variant the derivatives are the objective's, bit for bit.
 *
 *   test_fides_cb      (built by the block: -I<dir with the two .inc files>)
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

/* ls_budget.c asks how many ranks evaluate; output.c owns the banner. */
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

/* fides, scripted (defined below the extracted code that calls it). */
int fidescpp_minimize(int n, double *x, double *fval, const double *lb, const double *ub,
                      void (*eval)(const double *, double *, double *, double *, void *), void *ctx,
                      int use_gn, int maxiter, double maxtime_s, long *nevals_out, int *niter_out);
const char *fidescpp_status_str(int code) { (void) code; return "scripted"; }

#include "ls_helpers.inc"
#include "fides_block.inc"

static int checks = 0, failures = 0;
#define CHECK(cond, ...)                                                      \
    do {                                                                      \
        checks++;                                                             \
        if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } \
    } while (0)

/* ---- the objective: residuals r_k(x) = a_k x0 exp(-b_k x1) + c_k x2 - d_k ---- */
#define NPAR 3
#define NRES 4
static const double A_[NRES] = { 1.0, 2.0, 0.5, 1.5 }, B_[NRES] = { 0.1, 0.5, 1.0, 2.0 },
                    C_[NRES] = { 0.3, -0.2, 0.1, 0.4 }, D_[NRES] = { 1.0, 0.5, 2.0, 0.1 };
static long g_obj_calls = 0;          /* objective evaluations: what really ran */
static int    g_obj_override = 0;     /* 1: the value is g_obj_value instead of the cost */
static double g_obj_value = 0.0;
static double g_obj_offset = 0.0;     /* the value plus this times x0: an offset that is not a constant */
static int    g_obj_llk = 0;          /* 1: an AMIGO model on llk, as benchmark_amigo_dl.c answers it --
                                         the cost 1.5 sum(r^2), and sum(r^2) when residuals are asked for */
static int    g_obj_no_grad = 0, g_obj_no_jac = 0;   /* 1: that derivative is not provided */
static int    g_obj_no_res = 0;       /* 1: no residuals either (a VEP model that exposes none) */
static double g_obj_last_x[3];        /* the point the objective was last handed */
static int    g_obj_last_mode = -1;   /* and the mode it was asked in: res*4 + jac*2 + grad */

static void model(const double *x, double *r, double *J)
{
    int k;
    for (k = 0; k < NRES; k++) {
        double e = exp(-B_[k] * x[1]);
        r[k] = A_[k] * x[0] * e + C_[k] * x[2] - D_[k];
        if (J != NULL) {                              /* column-major m x n, calcj_'s layout */
            J[k + 0 * NRES] = A_[k] * e;
            J[k + 1 * NRES] = -A_[k] * B_[k] * x[0] * e;
            J[k + 2 * NRES] = C_[k];
        }
    }
}

/* The cost and gradient of the class's convention (ls_gn.c), from the model. */
static double cost_of(int conv, const double *r, const double *J, double *g)
{
    double ssq = 0.0, nr, f;
    int k, j;
    for (k = 0; k < NRES; k++) ssq += r[k] * r[k];
    nr = sqrt(ssq);
    f = (conv == GN_HALF_SSQ) ? 0.5 * ssq + 1.0 : (conv == GN_NORM) ? nr : ssq;
    if (g != NULL)
        for (j = 0; j < NPAR; j++) {
            double s = 0.0;
            for (k = 0; k < NRES; k++) s += J[k + j * NRES] * r[k];
            g[j] = (conv == GN_HALF_SSQ) ? s : (conv == GN_NORM) ? s / nr : 2.0 * s;
        }
    return f;
}

static void *objective(double *x, void *data)
{
    experiment_total *e = (experiment_total *) data;
    output_function *o = (output_function *) calloc(1, sizeof *o);
    double r[NRES], J[NRES * NPAR], g[NPAR];
    int conv = ls_gn_convention(e->test.bench.type);
    g_obj_calls++;
    memcpy(g_obj_last_x, x, sizeof g_obj_last_x);
    g_obj_last_mode = g_res * 4 + g_jac * 2 + g_grad;
    model(x, r, J);
    o->value = cost_of(conv, r, J, g);
    if (g_obj_override) o->value = g_obj_value;
    o->value += g_obj_offset * x[0];
    if (g_obj_llk) {
        double s = 0.0;
        int k;
        for (k = 0; k < NRES; k++) s += r[k] * r[k];
        o->value = g_res ? s : 1.5 * s;
    }
    if (g_res && !g_obj_no_res) {
        o->size_r = NRES;
        o->R = (double *) malloc(sizeof r);
        memcpy(o->R, r, sizeof r);
    }
    if (g_jac && !g_obj_no_jac) {
        o->size_j = NRES * NPAR;
        o->J = (double *) malloc(sizeof J);
        memcpy(o->J, J, sizeof J);
    }
    if (g_grad && !g_obj_no_grad) {
        o->size_grad = NPAR;
        o->g = (double *) malloc(sizeof g);
        memcpy(o->g, g, sizeof g);
    }
    return o;
}

/* ---- fides, scripted: the callbacks a search makes ---- */
static int    g_fm_calls = 0;               /* how many callbacks to make */
static double g_fm_f[32];                   /* what each one answered */

int fidescpp_minimize(int n, double *x, double *fval, const double *lb, const double *ub,
                      void (*eval)(const double *, double *, double *, double *, void *), void *ctx,
                      int use_gn, int maxiter, double maxtime_s, long *nevals_out, int *niter_out)
{
    double *g = (double *) calloc((size_t) n, sizeof(double));
    double *H = use_gn ? (double *) calloc((size_t) n * n, sizeof(double)) : NULL;
    double f = 0.0;
    int k;
    (void) lb; (void) ub; (void) maxiter; (void) maxtime_s;
    for (k = 0; k < g_fm_calls && k < 32; k++) {
        eval(x, &f, g, H, ctx);
        g_fm_f[k] = f;
    }
    free(g);
    free(H);
    /* fides counts its callbacks, and so does fides_wrap.cpp's nevals */
    *nevals_out = g_fm_calls;
    *niter_out  = g_fm_calls - 1;
    if (fval) *fval = g_fm_f[0];
    return 1;
}

/* ---- the experiment ---- */
static experiment_total g_exp;
static experiment_method_ScatterSearch g_method;
static local_options g_lopt;
static double g_lb[NPAR] = { 0.1, -1.0, 0.0 }, g_ub[NPAR] = { 10.0, 3.0, 4.0 };

static void make_exp(const char *type, int log_scale, int log_search)
{
    hpcopt_sampling_free(g_exp.test.bench.sampling);
    memset(&g_exp, 0, sizeof g_exp);
    memset(&g_method, 0, sizeof g_method);
    memset(&g_lopt, 0, sizeof g_lopt);
    g_lopt.evalmax = 1000;
    g_lopt.solver = (char *) "fides";
    g_method.loptions = &g_lopt;
    g_method.eSSversion = (char *) "ScatterSearch";
    g_exp.methodScatterSearch = &g_method;
    g_exp.test.bench.type = type;
    g_exp.test.bench.dim = NPAR;
    g_exp.test.bench.min_dom = g_lb;
    g_exp.test.bench.max_dom = g_ub;
    g_exp.test._log = log_scale;
    g_exp.test.log_search = log_search;
    g_exp.test.local_search = 1;
    g_exp.test.maxtime = 0.0;              /* no time budget: the evaluation cap decides */
    g_exp.execution.NPROC = 1;
    g_exp.execution.idp = 1;               /* the setup and the residual check are silent off rank 0 */
    hpcopt_setup_sampling_space(&g_exp);
    budget_global_reset();
    hpcopt_anytime_begin_run(&g_exp, NULL);   /* test.output 0: counts, writes no file */
}

/* 1. THE COUNT. *maxevals = 4 arms the guard so that the first two callbacks
 * evaluate and every later one is refused (ls_budget.c: a call is refused once
 * s_calls >= s_maxeval - stride, and the stride is 1 until two intervals are
 * timed). The scripted fides makes five callbacks: two evaluations, three
 * refusals, and five is what it reports as its count. */
static void case_count(void)
{
    double x0[NPAR] = { 1.0, 0.5, 2.0 }, F0 = 0.0;
    long neval = 0, iter = 0;
    int maxevals = 4, mode = 0, k;

    make_exp("systemBiology_AMIGO", 0, 0);
    g_obj_calls = 0;
    g_fm_calls = 5;
    callfides_(&g_exp, objective, x0, &F0, &neval, &maxevals, &iter, g_ub, g_lb, &mode);

    CHECK(g_obj_calls == 2, "count: the guard let two callbacks through (the objective ran %ld times)",
          g_obj_calls);
    for (k = 2; k < 5; k++)
        CHECK(g_fm_f[k] == DBL_MAX, "count: refused callback %d answered the stop, DBL_MAX (%.17g)", k + 1,
              g_fm_f[k]);
    CHECK(neval == 2, "count: the search adds the 2 evaluations it made to the run's count, not fides' "
          "5 callbacks (it added %ld)", neval);
    CHECK(g_exp.execution.inner_ls_evals == 2, "count: inner_ls_evals is 2 (%ld)",
          g_exp.execution.inner_ls_evals);
    CHECK(hpcopt_anytime_counted() == 2, "count: the anytime record counted the 2 evaluations, not the "
          "refusals (%ld)", hpcopt_anytime_counted());
}

/* 2. THE ANSWERS. fides_eval_cb called directly, as fides calls it. */
static void case_answers(void)
{
    const double bad[4] = { DBL_MAX, NAN, INFINITY, -INFINITY };
    const char *bad_name[4] = { "DBL_MAX (AMIGO's failed integration)", "NaN", "+inf", "-inf" };
    double x[NPAR] = { 1.0, 0.5, 2.0 }, f, g[NPAR], H[NPAR * NPAR], r[NRES], J[NRES * NPAR], gx[NPAR], fx;
    fides_ctx c;
    int k, j, zero;

    make_exp("systemBiology_AMIGO", 0, 0);
    c.func = objective;
    c.exp = &g_exp;
    c.budget_exhausted = 0;
    model(x, r, J);
    fx = cost_of(GN_SSQ, r, J, gx);

    ls_budget_reset(0);                       /* no cap and no time budget: every call evaluates */
    setcomputeopt_(&g_exp, 1, 0, 0, 0, 1);    /* callfides_' BFGS mode: cost + gradient */
    fides_eval_cb(x, &f, g, NULL, &c);
    CHECK(f == fx && g[0] == gx[0] && g[1] == gx[1] && g[2] == gx[2],
          "answers: an evaluation is the cost and the gradient as the objective gave them (f %.17g)", f);
    for (k = 0; k < 4; k++) {
        g_obj_override = 1;
        g_obj_value = bad[k];
        fides_eval_cb(x, &f, g, NULL, &c);
        CHECK(isinf(f) && f > 0.0, "answers: an objective value of %s is +inf to fides, a rejected step, not "
              "the guard's stop DBL_MAX (it is %.17g)", bad_name[k], f);
    }
    g_obj_override = 0;
    g_obj_no_grad = 1;
    fides_eval_cb(x, &f, g, NULL, &c);
    CHECK(isinf(f) && f > 0.0, "answers: no gradient is +inf, a rejected step (%.17g)", f);
    g_obj_no_grad = 0;

    setcomputeopt_(&g_exp, 1, 1, 1, 0, 1);    /* callfides_' Gauss-Newton mode */
    g_obj_no_jac = 1;
    fides_eval_cb(x, &f, g, H, &c);
    CHECK(isinf(f) && f > 0.0, "answers: Gauss-Newton without a Jacobian is +inf, a rejected step (%.17g)", f);
    g_obj_no_jac = 0;
    CHECK(c.budget_exhausted == 0, "answers: none of those was the guard");

    ls_budget_reset(1);                       /* a cap of one: the first call is refused */
    g_obj_calls = 0;
    fides_eval_cb(x, &f, g, H, &c);
    for (zero = 1, j = 0; j < NPAR; j++) if (g[j] != 0.0) zero = 0;
    for (j = 0; j < NPAR * NPAR; j++) if (H[j] != 0.0) zero = 0;
    CHECK(f == DBL_MAX && zero && c.budget_exhausted == 1 && g_obj_calls == 0,
          "answers: a refusal of the guard is the stop -- DBL_MAX, zero gradient and Hessian, the objective "
          "not called (f %.17g, objective calls %ld)", f, g_obj_calls);
}

/* 3. THE CHAIN RULE. The sampling space of the box g_lb/g_ub with every variable
 * asked in log -- [0.1, 10] (lb > 0), [-1, 3] (lb < 0: shift 2), [0, 4] (lb = 0:
 * a = log eps) -- searched by the method (<log_search> 1). It is built here and
 * not through the setup, whose refusal of a solver the variant does not run is
 * test_log_search.c's. */
static void use_log_space(void)
{
    int want[NPAR] = { 1, 1, 1 };
    hpcopt_sampling_space *s = hpcopt_sampling_build(NPAR, g_lb, g_ub, want);
    s->search_log = 1;
    hpcopt_sampling_free(g_exp.test.bench.sampling);
    g_exp.test.bench.sampling = s;
    g_exp.test._log = 1;
    g_exp.test.log_search = 1;
}

/* f(E(y)) and r(E(y)), as a reference only: the model at the natural image. */
static double cost_at_y(int conv, const double *y, double *r)
{
    double x[NPAR], J[NRES * NPAR];
    hpcopt_sampling_method_to_natural(g_exp.test.bench.sampling, y, x);
    model(x, r, J);
    return cost_of(conv, r, J, NULL);
}

static void case_chain(const char *type, int log_variant)
{
    const int conv = ls_gn_convention(type);
    const double alpha = ls_gn_alpha(conv), h = 1e-6;
    double y[NPAR] = { 0.4, 0.7, -1.0 }, xe[NPAR], f, fe, g[NPAR], H[NPAR * NPAR];
    double r[NRES], rp[NRES], rm[NRES], yp[NPAR], ym[NPAR], gfd[NPAR], Jy[NRES * NPAR], Href[NPAR * NPAR];
    double gerr = 0.0, gmax = 0.0, herr = 0.0, hmax = 0.0, nr = 0.0;
    fides_ctx c;
    int i, j, k, same_x;
    char what[96];

    make_exp(type, 0, 0);
    if (log_variant) use_log_space();
    else { y[0] = 1.5; y[1] = 0.0; y[2] = 0.4; }         /* a natural point of the box */
    snprintf(what, sizeof what, "chain, %s, %s variant", type, log_variant ? "log" : "natural");
    c.func = objective;
    c.exp = &g_exp;
    c.budget_exhausted = 0;
    ls_budget_reset(0);

    /* the references: E(y), the cost there, d f / d y and d r / d y by central differences */
    hpcopt_sampling_method_to_natural(g_exp.test.bench.sampling, y, xe);
    fe = cost_at_y(conv, y, r);
    for (k = 0; k < NRES; k++) nr += r[k] * r[k];
    nr = sqrt(nr);
    for (j = 0; j < NPAR; j++) {
        memcpy(yp, y, sizeof yp);
        memcpy(ym, y, sizeof ym);
        yp[j] += h;
        ym[j] -= h;
        gfd[j] = (cost_at_y(conv, yp, rp) - cost_at_y(conv, ym, rm)) / (2.0 * h);
        for (k = 0; k < NRES; k++) Jy[k + j * NRES] = (rp[k] - rm[k]) / (2.0 * h);
    }
    for (i = 0; i < NPAR; i++)
        for (j = 0; j < NPAR; j++) {
            double s = 0.0;
            for (k = 0; k < NRES; k++) s += Jy[k + i * NRES] * Jy[k + j * NRES];
            Href[j * NPAR + i] = (conv == GN_NORM) ? (s - gfd[i] * gfd[j]) / nr : alpha * s;
        }

    /* fides' cost + gradient mode */
    setcomputeopt_(&g_exp, 1, 0, 0, 0, 1);
    fides_eval_cb(y, &f, g, NULL, &c);
    for (same_x = 1, j = 0; j < NPAR; j++) if (g_obj_last_x[j] != xe[j]) same_x = 0;
    CHECK(same_x, "%s: the objective was handed E(y) = (%.6g, %.6g, %.6g), it got (%.6g, %.6g, %.6g)", what,
          xe[0], xe[1], xe[2], g_obj_last_x[0], g_obj_last_x[1], g_obj_last_x[2]);
    CHECK(f == fe, "%s: the value is the cost at E(y) (%.17g, expected %.17g)", what, f, fe);
    for (j = 0; j < NPAR; j++) {
        if (fabs(g[j] - gfd[j]) > gerr) gerr = fabs(g[j] - gfd[j]);
        if (fabs(gfd[j]) > gmax) gmax = fabs(gfd[j]);
    }
    CHECK(gerr <= 1e-6 * gmax, "%s: the gradient is d f / d y, central differences in y agree to %.2e of "
          "%.3g (g = %.9g %.9g %.9g, FD = %.9g %.9g %.9g)", what, gerr / gmax, gmax, g[0], g[1], g[2],
          gfd[0], gfd[1], gfd[2]);

    /* Gauss-Newton mode: the Hessian of the class's convention, from J_y */
    setcomputeopt_(&g_exp, 1, 1, 1, 0, 1);
    fides_eval_cb(y, &f, g, H, &c);
    for (i = 0; i < NPAR * NPAR; i++) {
        if (fabs(H[i] - Href[i]) > herr) herr = fabs(H[i] - Href[i]);
        if (fabs(Href[i]) > hmax) hmax = fabs(Href[i]);
    }
    CHECK(herr <= 1e-6 * hmax, "%s: the Gauss-Newton Hessian is %s of J_y = d r / d y, central differences "
          "agree to %.2e of %.3g", what, conv == GN_NORM ? "(J^TJ - gg^T)/||R||" : alpha == 1.0 ? "J^TJ" : "2 J^TJ",
          herr / hmax, hmax);
    if (!log_variant) {
        /* the natural variant hands fides the objective's own gradient, untouched */
        double gx[NPAR], Jx[NRES * NPAR];
        model(y, r, Jx);
        cost_of(conv, r, Jx, gx);
        CHECK(g[0] == gx[0] && g[1] == gx[1] && g[2] == gx[2],
              "%s: the gradient is the objective's, bit for bit", what);
    }
}

/* 4. THE COST ALONE. fides_wrap.cpp asks for it (g == NULL) first at every trial
 * point: one evaluation in the global phase's mode -- so the anytime record takes
 * it as a cost -- with callfides_' mode put back after it, and the refusal and
 * the not-evaluable answers as for any other callback. */
static void case_cost_alone(int log_variant)
{
    double y[NPAR] = { 0.4, 0.7, -1.0 }, f, r[NRES], fe;
    const double *rt, *rf;
    const long *rn;
    size_t rows;
    fides_ctx c;
    char what[64];

    make_exp("systemBiology_AMIGO", 0, 0);
    if (log_variant) use_log_space();
    else { y[0] = 1.5; y[1] = 0.0; y[2] = 0.4; }
    snprintf(what, sizeof what, "cost alone, %s variant", log_variant ? "log" : "natural");
    c.func = objective;
    c.exp = &g_exp;
    c.budget_exhausted = 0;
    fe = cost_at_y(GN_SSQ, y, r);
    ls_budget_reset(0);
    setcomputeopt_(&g_exp, 1, 1, 1, 0, 1);    /* callfides_' Gauss-Newton mode */
    g_obj_calls = 0;
    fides_eval_cb(y, &f, NULL, NULL, &c);
    CHECK(g_obj_calls == 1 && f == fe, "%s: one evaluation, the cost at E(y) (%ld, %.17g, expected %.17g)", what,
          g_obj_calls, f, fe);
    CHECK(g_obj_last_mode == 0, "%s: asked in cost mode, no residual, Jacobian or gradient (mode %d)", what,
          g_obj_last_mode);
    CHECK(g_exp.execution.compute_costfunction == 1 && g_exp.execution.compute_residual == 1 &&
          g_exp.execution.compute_jacobian == 1 && g_exp.execution.compute_gradient == 1,
          "%s: callfides_' mode is put back after it", what);
    rows = hpcopt_anytime_records(&rt, &rn, &rf);
    CHECK(rows == 1 && rf[0] == fe, "%s: the anytime record took it as a cost (%zu row(s))", what, rows);
    g_obj_override = 1;
    g_obj_value = DBL_MAX;
    fides_eval_cb(y, &f, NULL, NULL, &c);
    g_obj_override = 0;
    CHECK(isinf(f) && f > 0.0, "%s: a cost that cannot be evaluated is +inf (%.17g)", what, f);
    ls_budget_reset(1);
    g_obj_calls = 0;
    fides_eval_cb(y, &f, NULL, NULL, &c);
    CHECK(f == DBL_MAX && g_obj_calls == 0 && c.budget_exhausted == 1,
          "%s: a refusal is the stop, the objective not called (%.17g)", what, f);
}

/* 5. THE RESIDUAL-CONVENTION CHECK fides.gn and nl2sol run at the start of their
 * first searches (ls_check_residual_convention): it warns when the cost is not
 * what the residuals give in the class's convention -- an AMIGO model on llk --
 * and not for a class whose convention is not sum(r^2): a VEP cost is ||R||, a
 * PEtab one 0.5 sum(r^2) + const. Its state lives for the process, so each case
 * in a child, its stderr read back. */
static int convention_warns(const char *type, int override, double value)
{
    int fd[2], status = 0;
    char buf[4096];
    ssize_t got, total = 0;
    pid_t pid;

    if (pipe(fd) != 0) return -1;
    fflush(stdout);
    fflush(stderr);
    pid = fork();
    if (pid == 0) {
        double x[NPAR] = { 1.0, 0.5, 2.0 };
        close(fd[0]);
        dup2(fd[1], 2);
        make_exp(type, 0, 0);
        g_exp.execution.idp = 0;              /* rank 0: the one that warns */
        g_obj_override = override;
        g_obj_value = value;
        ls_check_residual_convention(&g_exp, objective, x);
        fflush(stderr);
        _exit(0);
    }
    close(fd[1]);
    while ((got = read(fd[0], buf + total, sizeof buf - 1 - (size_t) total)) > 0) total += got;
    buf[total] = '\0';
    close(fd[0]);
    waitpid(pid, &status, 0);
    return strstr(buf, "WARNING: the cost is NOT") != NULL;
}

static void case_convention(void)
{
    double r[NRES], J[NRES * NPAR], x[NPAR] = { 1.0, 0.5, 2.0 }, ssq;
    int k;
    model(x, r, J);
    for (ssq = 0.0, k = 0; k < NRES; k++) ssq += r[k] * r[k];
    CHECK(convention_warns("systemBiology_AMIGO", 0, 0.0) == 0,
          "convention: an AMIGO cost that is sum(r^2) gives no warning");
    CHECK(convention_warns("systemBiology_AMIGO", 1, 1.5 * ssq) == 1,
          "convention: an AMIGO cost 1.5 times sum(r^2) (a model on llk) warns");
    CHECK(convention_warns("nist", 0, 0.0) == 0, "convention: a NIST SSR gives no warning");
    CHECK(convention_warns("pythonNLP", 0, 0.0) == 0,
          "convention: a VEP cost that is ||R|| gives no warning (it said the cost was not sum(r^2))");
    CHECK(convention_warns("pythonNLP", 1, ssq) == 1, "convention: a VEP cost that is sum(r^2), not ||R||, warns");
    CHECK(convention_warns("systemBiology_PETAB", 0, 0.0) == 0,
          "convention: a PEtab cost 0.5 sum(r^2) + const gives no warning");
}

/* 5b. THE CHECK SAMPLES THE START POINTS OF THE FIRST SEARCHES (ls_gn.c,
 * LS_GN_OFFSET_SAMPLES): four searches from four points, in one process (a
 * child), as nl2sol and fides.gn call it. A PEtab cost whose offset
 * cost - 0.5 sum(r^2) changes with x -- the 0.5 sum(log(2 pi sigma^2)) of
 * estimated noise parameters, PEtab_PL_v4_0_0 -- must warn: the check never
 * compared HALF_SSQ at all. An AMIGO model on llk must warn as the AMIGO
 * wrapper answers it -- the cost 1.5 sum(r^2) in cost-only mode, sum(r^2) as
 * the value whenever residuals are asked for -- which the single (cost and
 * residuals) evaluation the check made compared with itself. Constant offsets
 * and the SSQ cost do not warn, and the check makes two evaluations per sample
 * and none after the third. And the TRIES are capped, not only the samples
 * (LS_GN_OFFSET_TRIES): eight searches whose start points give no sample -- no
 * residuals (a VEP model that exposes none), or the first sample's point again
 * -- pay 4 x LS_GN_OFFSET_SAMPLES evaluations, not two at every search. */
static int g_off_nsearch = 4;         /* searches per child */
static int g_off_same = 0;            /* 1: every search from the first point */
static int offsets_warn(const char *type, double slope, int llk, char *state, size_t cap)
{
    int fd[2], status = 0;
    char buf[8192];
    ssize_t got, total = 0;
    pid_t pid;
    const char *st;

    if (pipe(fd) != 0) return -1;
    fflush(stdout);
    fflush(stderr);
    pid = fork();
    if (pid == 0) {
        double xs[4][NPAR] = { { 1.0, 0.5, 2.0 }, { 2.0, 1.0, 1.0 }, { 0.5, 2.0, 3.0 }, { 3.0, 0.0, 0.5 } };
        int k;
        close(fd[0]);
        dup2(fd[1], 2);
        make_exp(type, 0, 0);
        g_exp.execution.idp = 0;              /* rank 0: the one that checks */
        g_obj_offset = slope;
        g_obj_llk = llk;
        g_obj_calls = 0;
        for (k = 0; k < g_off_nsearch; k++)
            ls_check_residual_convention(&g_exp, objective, xs[g_off_same ? 0 : k % 4]);
#ifdef LS_GN_OFFSET_SAMPLES
        fprintf(stderr, "STATE broken=%d calls=%ld\n", ls_gn_offset_broken(), g_obj_calls);
#endif
        fflush(stderr);
        _exit(0);
    }
    close(fd[1]);
    while ((got = read(fd[0], buf + total, sizeof buf - 1 - (size_t) total)) > 0) total += got;
    buf[total] = '\0';
    close(fd[0]);
    waitpid(pid, &status, 0);
    st = strstr(buf, "STATE ");
    snprintf(state, cap, "%s", st ? st : "STATE (none)");
    if (strchr(state, '\n')) *strchr(state, '\n') = '\0';
    return strstr(buf, "WARNING: the cost is NOT") != NULL;
}

static void case_offsets(void)
{
    char st[256];
    int w;
    w = offsets_warn("systemBiology_PETAB", 3.0, 0, st, sizeof st);
    CHECK(w == 1, "offsets: a PEtab cost 0.5 sum(r^2) + 1 + 3 x0 (estimated noise) warns (%s)", st);
#ifdef LS_GN_OFFSET_SAMPLES
    CHECK(strcmp(st, "STATE broken=1 calls=4") == 0,
          "offsets: it is found broken at the second search and no sample is taken after (%s)", st);
#endif
    /* the offset moving by a few 1e-6 of the cost: v4.0.0's 3e-7 at in-box points of cost 8.5e10 is this
       kind of change, and a tolerance of 1e-4 of the cost let it through */
    w = offsets_warn("systemBiology_PETAB", 1e-5, 0, st, sizeof st);
    CHECK(w == 1, "offsets: a PEtab offset that moves by 1e-5 x0 (a few 1e-6 of the cost) warns (%s)", st);
    w = offsets_warn("systemBiology_PETAB", 0.0, 0, st, sizeof st);
    CHECK(w == 0, "offsets: a PEtab cost 0.5 sum(r^2) + 1 at four points gives no warning (%s)", st);
#ifdef LS_GN_OFFSET_SAMPLES
    CHECK(strcmp(st, "STATE broken=0 calls=6") == 0,
          "offsets: three samples of two evaluations each, none at the fourth search (%s)", st);
#endif
    w = offsets_warn("systemBiology_AMIGO", 0.0, 1, st, sizeof st);
    CHECK(w == 1, "offsets: an AMIGO model on llk, as the AMIGO wrapper answers it (the value sum(r^2) whenever "
          "residuals are asked for), warns (%s)", st);
    w = offsets_warn("systemBiology_AMIGO", 0.0, 0, st, sizeof st);
    CHECK(w == 0, "offsets: an AMIGO cost that is sum(r^2) at four points gives no warning (%s)", st);
    w = offsets_warn("pythonNLP", 0.0, 0, st, sizeof st);
    CHECK(w == 0, "offsets: a VEP cost ||R|| at four points gives no warning (%s)", st);
#ifdef LS_GN_OFFSET_SAMPLES
    {   /* the tries, capped: eight searches, no sample from any of them */
        char want[64];
        snprintf(want, sizeof want, "STATE broken=0 calls=%d", 4 * LS_GN_OFFSET_SAMPLES);
        g_off_nsearch = 8;
        g_obj_no_res = 1;
        w = offsets_warn("pythonNLP", 0.0, 0, st, sizeof st);
        g_obj_no_res = 0;
        CHECK(w == 0 && strcmp(st, want) == 0,
              "offsets: eight searches from points with no residuals (a VEP model that exposes none) pay "
              "2 x %d tries of two evaluations, not two at every search (%s, want %s)",
              LS_GN_OFFSET_SAMPLES, st, want);
        g_off_same = 1;
        w = offsets_warn("systemBiology_PETAB", 0.0, 0, st, sizeof st);
        g_off_same = 0;
        CHECK(w == 0 && strcmp(st, want) == 0,
              "offsets: eight PEtab searches from the same point (one sample, then the same pair again) pay "
              "2 x %d tries, not two at every search (%s, want %s)", LS_GN_OFFSET_SAMPLES, st, want);
        g_off_nsearch = 4;
    }
#endif
}

/* 6. THE SHARED GAUSS-NEWTON HELPER. ls_gn_hessian_assemble against the code
 * it replaced in fides_eval_cb, copied here as it stood at ec70920: the same
 * bits for each convention (SSQ, HALF_SSQ, NORM), in the natural and the log
 * variant, on a column-major 4 x 3 Jacobian; symmetric bit for bit; and -1
 * with H all zeros when there is no Jacobian of n columns. */
static void gn_inline_ec70920(experiment_total *exp, const double *x, output_function *res, int n,
                              double value, const double *g, double *H)
{
    memset(H, 0, (size_t) n * n * sizeof(double));
    if (res->J != NULL && res->size_j > 0 && (res->size_j % n) == 0) {
        const int m = res->size_j / n;
        const double beta = 0.0;
        const int conv = ls_gn_convention(exp->test.bench.type);
        double alpha = ls_gn_alpha(conv);
        int i, j;
        hpcopt_sampling_jacobian_to_method(exp->test.bench.sampling, x, res->J, m);
        dsyrk_("U", "T", &n, &m, &alpha, res->J, &m, &beta, H, &n);
        for (i = 0; i < n; i++)
            for (j = i + 1; j < n; j++)
                H[i * n + j] = H[j * n + i];
        if (conv == GN_NORM && value > 0.0 && isfinite(value)) {
            const double inv = 1.0 / value;
            for (i = 0; i < n; i++)
                for (j = 0; j < n; j++)
                    H[j * n + i] = (H[j * n + i] - g[i] * g[j]) * inv;
        }
    }
}

static void case_gn_helper(const char *type, int log_variant)
{
    const int conv = ls_gn_convention(type);
    double y[NPAR] = { 0.4, 0.7, -1.0 }, xe[NPAR], r[NRES], J[NRES * NPAR], g[NPAR], f;
    double Ja[NRES * NPAR], Jb[NRES * NPAR], Ha[NPAR * NPAR], Hb[NPAR * NPAR];
    output_function oa, ob;
    int rc, i, j, sym = 1, zero = 1;
    char what[96];

    make_exp(type, 0, 0);
    if (log_variant) use_log_space();
    else { y[0] = 1.5; y[1] = 0.0; y[2] = 0.4; }
    snprintf(what, sizeof what, "gn helper, %s, %s variant", type, log_variant ? "log" : "natural");
    hpcopt_sampling_method_to_natural(g_exp.test.bench.sampling, y, xe);
    model(xe, r, J);
    f = cost_of(conv, r, J, g);
    fides_gradient_to_method(g_exp.test.bench.sampling, y, g, NPAR);
    memcpy(Ja, J, sizeof J);
    memcpy(Jb, J, sizeof J);
    memset(&oa, 0, sizeof oa);
    memset(&ob, 0, sizeof ob);
    oa.J = Ja; oa.size_j = NRES * NPAR;
    ob.J = Jb; ob.size_j = NRES * NPAR;
    memset(Ha, 0x5a, sizeof Ha);                 /* garbage: every entry must be written */
    rc = ls_gn_hessian_assemble(&g_exp, "fides.gn", y, &oa, NPAR, f, g, Ha);
    gn_inline_ec70920(&g_exp, y, &ob, NPAR, f, g, Hb);
    CHECK(rc == 0, "%s: returns 0 with a Jacobian (%d)", what, rc);
    CHECK(memcmp(Ha, Hb, sizeof Ha) == 0, "%s: H is the ec70920 inline code's, bit for bit", what);
    CHECK(memcmp(Ja, Jb, sizeof Ja) == 0, "%s: J is turned into J_y in place as before", what);
    for (i = 0; i < NPAR; i++)
        for (j = 0; j < NPAR; j++)
            if (memcmp(&Ha[i * NPAR + j], &Ha[j * NPAR + i], sizeof(double)) != 0) sym = 0;
    CHECK(sym, "%s: H is symmetric bit for bit (row-major = column-major)", what);
    oa.size_j = NRES * NPAR - 1;                 /* not n columns */
    memset(Ha, 0x5a, sizeof Ha);
    rc = ls_gn_hessian_assemble(&g_exp, "fides.gn", y, &oa, NPAR, f, g, Ha);
    for (i = 0; i < NPAR * NPAR; i++) if (Ha[i] != 0.0) zero = 0;
    CHECK(rc == -1 && zero, "%s: a Jacobian that is not m x n gives -1 and H = 0 (%d)", what, rc);
    oa.J = NULL; oa.size_j = 0;
    rc = ls_gn_hessian_assemble(&g_exp, "fides.gn", y, &oa, NPAR, f, g, Ha);
    CHECK(rc == -1, "%s: no Jacobian gives -1 (%d)", what, rc);
}

int main(void)
{
    unsetenv("HPCOPT_CHECK_BOX");
    hpcopt_box_check_refresh();
    case_count();
    case_convention();
    case_offsets();
    case_answers();
    case_chain("systemBiology_AMIGO", 1);
    case_chain("systemBiology_PETAB", 1);
    case_chain("pythonNLP", 1);
    case_chain("nist", 1);
    case_chain("systemBiology_AMIGO", 0);
    case_chain("pythonNLP", 0);
    fflush(stdout);          /* the cases below crashed the callback that always wrote g */
    case_cost_alone(0);
    case_cost_alone(1);
    case_gn_helper("systemBiology_AMIGO", 0);
    case_gn_helper("systemBiology_AMIGO", 1);
    case_gn_helper("systemBiology_PETAB", 1);
    case_gn_helper("pythonNLP", 0);
    case_gn_helper("pythonNLP", 1);
    printf("%s: test_fides_cb: %d checks, %d failed\n", failures ? "FAIL" : "ok  ", checks, failures);
    return failures ? 1 : 0;
}
