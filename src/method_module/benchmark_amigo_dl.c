/*
 * Runtime loader for libAMIGObench.so using dlopen/dlsym.
 *
 * libAMIGObench.so depends on HDF5 1.8 API, GSL, and BLAS/LAPACK.
 * These are resolved at runtime from the main binary's symbol table:
 *   - HDF5 1.8.12: statically embedded in the main binary via --whole-archive
 *   - BLAS/LAPACK:  libopenblas.so.0 (DT_NEEDED of main binary)
 *   - GSL:          pre-loaded here via preload("libgsl.so")
 */

#include <dlfcn.h>
#include <float.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "benchmark_amigo_dl.h"
#include <structure_paralleltestbed.h>
#include <ls_budget.h>

typedef int    (*fp_load_t)(int);
typedef double (*fp_eval_raw_t)(double *);

static void          *g_handle   = NULL;
static fp_load_t      g_load     = NULL;
static fp_eval_raw_t  g_eval_raw = NULL;
static int           *g_dim      = NULL;

/* Optional analytical-derivative entry points (present since the AMIGO source
 * exposes compute_* via CVODES forward sensitivity). Resolved best-effort in
 * amigo_dl_open; NULL if the .so predates them. */
typedef double *(*fp_der_t)(double *, int, int);
typedef int     (*fp_sizer_t)(void);
static fp_der_t   g_compute_gradient  = NULL;
static fp_der_t   g_compute_jacobian  = NULL;
static fp_der_t   g_compute_residuals = NULL;
static fp_sizer_t g_return_size_res   = NULL;

/* Globals of the .so that say whether the problem really uses the AMIGO
 * structure. B6 (id 8) does NOT: it has its own fitnessfunctionB6 and leaves
 * `amigo` NULL, so return_size_residual() (which reads amigo->n_models) would
 * segfault. */
static int   *g_use_amigo = NULL;
static void **g_amigo_ptr = NULL;

/* B6 does not use the AMIGO structure but DOES compute residuals internally
 * (ggn.c now keeps them instead of discarding them). The route for that case. */
typedef int     (*fp_b6_size_t)(void);
typedef double *(*fp_b6_res_t)(int *);
static fp_b6_size_t g_b6_size = NULL;
static fp_b6_res_t  g_b6_res  = NULL;
/* B6's own Jacobian: the model computes it (finite differences on its
 * residuals, since its CVODES has no sensitivities) and exposes it the way
 * the other benchmarks expose theirs. */
typedef double *(*fp_b6_jac_t)(double *, int, int *, int *);
static fp_b6_jac_t  g_b6_jac  = NULL;

/* THE RUN'S DEADLINE REACHES AN EVALUATION IN PROGRESS: the library's
 * amigo_set_time_guard (simulate_amigo_model.c) is handed
 * ls_budget_deadline_passed (ls_budget.c), and every CVODES solve asks it
 * while it runs. 0 when the loaded library predates it -- the shared copy
 * until it is rebuilt -- and then an evaluation in progress at <maxtime> runs
 * to its end, as it always did. */
typedef void (*fp_set_time_guard_t)(int (*)(void));
static int g_has_time_guard = 0;

/* 1 only if the loaded problem really exposes residuals/sensitivities. */
static int amigo_derivs_available(void)
{
    if (g_use_amigo && *g_use_amigo != 1) return 0;
    if (g_amigo_ptr && *g_amigo_ptr == NULL) return 0;
    return g_return_size_res != NULL;
}

static void preload(const char *lib)
{
    dlerror();
    void *h = dlopen(lib, RTLD_NOW | RTLD_GLOBAL | RTLD_NOLOAD);
    if (h) return;   /* already in process */
    dlerror();
    h = dlopen(lib, RTLD_NOW | RTLD_GLOBAL);
    if (!h)
        fprintf(stderr, "[amigo_dl] warning: pre-load %s: %s\n", lib, dlerror());
}

static void *dl_sym_checked(const char *name)
{
    dlerror();
    void *sym = dlsym(g_handle, name);
    const char *err = dlerror();
    if (err) {
        fprintf(stderr, "[amigo_dl] dlsym(%s): %s\n", name, err);
        return NULL;
    }
    return sym;
}

/*
 * AN EVALUATION THE DEADLINE CUT IS NOT EVALUABLE, as a whole. The library
 * abandoned one of its solves on ls_budget_deadline_passed's yes (or did not
 * start it), so what came back is a failed solve's -- and whatever was
 * computed before the cut (the residuals' state solve ahead of a Jacobian's
 * sensitivity solve, the experiments solved before the one cut) ended past
 * <maxtime> with it and is not credited either. It is reported the way a point
 * the model cannot integrate is: cost DBL_MAX, residuals DBL_MAX, no Jacobian
 * and no gradient -- what calcr_, calcj_, fitnessfunction_nlopt, fides_eval_cb
 * and the global phase already handle.
 */
static void amigo_dl_cut(output_function *out)
{
    static int noted = 0;
    int i;

    for (i = 0; out->R != NULL && i < out->size_r; i++) out->R[i] = DBL_MAX;
    free(out->J); out->J = NULL; out->size_j = 0;
    free(out->g); out->g = NULL; out->size_grad = 0;
    out->value = DBL_MAX;
    if (!noted) {
        noted = 1;
        fprintf(stderr, "[amigo_dl] <maxtime> reached during an AMIGO evaluation: it was stopped and is"
                        " reported not evaluable, and no further solve is started.\n");
    }
}

static int evalSBAMIGO_compute(double *x, experiment_total *exp, output_function *out,
                               int *J_nonfinite);

/*
 * evalSBAMIGO_ returns double; framework expects void *(*)(double *, void *).
 * Returns malloc'd output_function* so deallocateoutputfunction_() can free() it.
 */
static void *evalSBAMIGO_wrapper(double *x, void *exp_)
{
    experiment_total *exp = (experiment_total *) exp_;
    output_function *out = calloc(1, sizeof(output_function));
    int J_status, J_nonfinite = 0;
    if (!out) return NULL;

    if (!g_has_time_guard && exp && exp->test.maxtime > 0.0) {
        static int noted = 0;
        if (!noted) {
            noted = 1;
            fprintf(stderr, "[amigo_dl] note: this libAMIGObench.so has no amigo_set_time_guard: an"
                            " AMIGO evaluation in progress at <maxtime> runs to its end.\n");
        }
    }
    /* the deadline's answers to THIS evaluation only (ls_budget_deadline_take_stop) */
    (void) ls_budget_deadline_take_stop();
    J_status = evalSBAMIGO_compute(x, exp, out, &J_nonfinite);
    if (ls_budget_deadline_take_stop()) {
        amigo_dl_cut(out);
        return out;            /* a cut solve's zero Jacobian is not a failed sensitivity */
    }

    /* A FAILED SENSITIVITY IS NOT PROPAGATED AS AN ERROR: calcjamigo_ fills J
     * with zeros and returns 0. If R is finite (the simulation did run) but J
     * is identically zero, the sensitivity failed. Exposing g = 2*J^T R = 0
     * would be indistinguishable from an optimum, and a gradient-based solver
     * would stop believing it had converged. It is detected here and NO
     * gradient is exposed (B3 triggers this one). */
    /* The other way to fail is the one measured on B5: the sensitivity
     * half-converges and returns a Jacobian with NaN/Inf entries (8664 of
     * 82560 at the entry point of the local search). That J is not zero, so it
     * passed the test above and reached NL2SOL; the step comes out NaN, the
     * whole of X turns NaN, and from there EVERY simulation fails -- the local
     * search spent its entire budget evaluating a NaN point and returned
     * f = inf. A non-finite Jacobian is not a Jacobian: it is treated exactly
     * like the identically zero one. */
    if (J_status == AMIGO_J_ZERO) {
        static int warned = 0;
        if (!warned) {
            warned = 1;
            fprintf(stderr, "[amigo_dl] WARNING: the sensitivity failed (J is"
                            " identically zero with finite residuals): no gradient"
                            " is exposed.\n");
        }
    } else if (J_status == AMIGO_J_NONFINITE) {
        static int warned_nf = 0;
        if (!warned_nf) {
            warned_nf = 1;
            fprintf(stderr, "[amigo_dl] WARNING: the sensitivity failed (%d of %ld"
                            " Jacobian entries are not finite): neither the Jacobian"
                            " nor the gradient is exposed at that point.\n",
                            J_nonfinite, (long) amigo_dl_size_res() * amigo_dl_get_dim());
        }
    }
    return out;
}

/* The evaluation itself: the solves the active local solver asked for. Returns
 * the verdict on the Jacobian it computed (AMIGO_J_MISSING when none), and in
 * *J_nonfinite its count of non-finite entries. */
static int evalSBAMIGO_compute(double *x, experiment_total *exp, output_function *out,
                               int *J_nonfinite)
{
    /* Compute ONLY what the active local solver requested (set via
     * setcomputeopt_). The global phase and derivative-free local solvers
     * leave all derivative flags at 0 => cost only, no sensitivity solve. */
    int want_res  = exp ? exp->execution.compute_residual : 0;
    int want_jac  = exp ? exp->execution.compute_jacobian : 0;
    int want_grad = exp ? exp->execution.compute_gradient : 0;

    if (!want_res && !want_jac && !want_grad) {
        out->value = g_eval_raw(x);      /* cost only: one ODE solve */
        return AMIGO_J_MISSING;
    }

    int m = amigo_dl_size_res();
    int n = amigo_dl_get_dim();
    int need_R = want_res || want_grad;  /* gradient = 2 J^T R needs R */
    int need_J = want_jac || want_grad;

    double *R = need_R ? amigo_dl_residuals(x) : NULL;  /* 1 state solve   */
    /* NO SENSITIVITY SOLVE WHERE THE STATE SOLVE HAS ALREADY FAILED. calcramigo_
     * writes DBL_MAX into the residuals of an experiment it cannot integrate, so
     * the cost of such a point is not finite, and every caller that asks for the
     * residuals and the Jacobian together throws the Jacobian away there:
     * fitnessfunction_nlopt ("neither is any gradient at a point whose cost is not
     * finite") and fides_eval_cb (+inf, a rejected step); NL2SOL's calcj_ asks for
     * the Jacobian alone and does not come here. It was computed all the same, and
     * the sensitivity solve does not take the state solve's steps -- a sensitivity
     * corrector that wants a new Newton matrix refreshes it for the states too --
     * so it can go on past the state solve's failure: at two B4 points of the
     * LBFGS and VAR1 runs of the local-solver integration of 2026-10-22 the state solve failed in 4 ms and in 1.2 s, and the
     * sensitivity solve ground at a step collapsed to 1e-12 and to 1e-323 for
     * 364 s and for more than five minutes (internal note
     * 2026-10-22-amigo-time-bound). The cost is what it was. */
    int R_failed = 0;
    if (R) {
        int i;
        for (i = 0; i < m && !R_failed; i++) R_failed = !(R[i] > -DBL_MAX && R[i] < DBL_MAX);
    }
    double *J = (need_J && !R_failed) ? amigo_dl_jacobian(x) : NULL;  /* 1 sensitivity   */

    if (R) {
        out->R = R; out->size_r = m;
        double s = 0.0; int i;
        for (i = 0; i < m; i++) s += R[i] * R[i];
        out->value = s;                  /* cost = ||R||^2 (no extra solve) */
    }
    /* The verdict on J (the wrapper above warns on a bad one, unless the
     * deadline cut it): a zero or non-finite J is no Jacobian. */
    int J_status = amigo_dl_jacobian_status(J, m, n, J_nonfinite);
    /* J == NULL keeps J_bad at 0, as before: every use below is guarded by
     * `J &&` anyway, and this way the refactor is literally behaviour-neutral. */
    int J_bad = J && (J_status != AMIGO_J_OK);

    if (want_jac && J && !J_bad) { out->J = J; out->size_j = m * n; }
    if (want_grad && J && R && !J_bad) {
        double *g = amigo_dl_grad_from_RJ(R, J, m, n);
        if (g) { out->g = g; out->size_grad = n; }
    }
    if (J && (!want_jac || J_bad)) free(J);   /* J no cedido a out->J */
    return J_status;
}

int amigo_dl_open(const char *so_path)
{
    /* HPCOPT_AMIGO_SO names the libAMIGObench.so to load instead of so_path, the
     * in-tree path every caller passes. That path is a symlink into ONE shared
     * copy, built in place for every checkout and every running campaign, so a
     * library built from this checkout's sources (tools/build_amigo_so.sh) can
     * only be measured, or deployed run by run, through this. Said on stderr,
     * so that a run's log names the library it used. */
    const char *so_override = getenv("HPCOPT_AMIGO_SO");
    if (so_override && *so_override) {
        so_path = so_override;
        fprintf(stderr, "[amigo_dl] HPCOPT_AMIGO_SO: loading %s\n", so_path);
    }

    /* GSL is not a DT_NEEDED of the main binary; pre-load it so
     * libAMIGObench.so can resolve gsl_interp_* etc. */
    preload("libgsl.so");
    preload("libgslcblas.so");

    dlerror();
    g_handle = dlopen(so_path, RTLD_NOW | RTLD_GLOBAL);
    if (!g_handle) {
        fprintf(stderr, "[amigo_dl] dlopen(%s): %s\n", so_path, dlerror());
        return -1;
    }

    g_load = (fp_load_t) dl_sym_checked("load_benchmark_SystemBiology");
    if (!g_load) goto fail;

    g_eval_raw = (fp_eval_raw_t) dl_sym_checked("evalSBAMIGO_");
    if (!g_eval_raw) goto fail;

    g_dim = (int *) dl_sym_checked("dim");

    /* Derivative entry points are optional: resolve without failing if absent. */
    g_compute_gradient  = (fp_der_t)   dlsym(g_handle, "compute_gradient");
    g_compute_jacobian  = (fp_der_t)   dlsym(g_handle, "compute_jacobian");
    g_compute_residuals = (fp_der_t)   dlsym(g_handle, "compute_residuals");
    g_return_size_res   = (fp_sizer_t) dlsym(g_handle, "return_size_residual");
    g_use_amigo         = (int *)      dlsym(g_handle, "use_amigo");
    g_amigo_ptr         = (void **)    dlsym(g_handle, "amigo");
    g_b6_size           = (fp_b6_size_t) dlsym(g_handle, "b6_size_residual");
    g_b6_res            = (fp_b6_res_t)  dlsym(g_handle, "b6_get_residuals");
    g_b6_jac            = (fp_b6_jac_t)  dlsym(g_handle, "b6_get_jacobian");

    /* The run's deadline, asked by every solve in progress (g_has_time_guard). */
    {
        fp_set_time_guard_t set_guard = (fp_set_time_guard_t) dlsym(g_handle, "amigo_set_time_guard");
        g_has_time_guard = (set_guard != NULL);
        if (set_guard) set_guard(ls_budget_deadline_passed);
    }

    return 0;

fail:
    dlclose(g_handle);
    g_handle = NULL;
    return -1;
}

int amigo_dl_load(int bench_id)
{
    if (!g_load) return -1;
    return g_load(bench_id);
}

amigo_eval_fn_t amigo_dl_get_eval_fn(void)
{
    return evalSBAMIGO_wrapper;
}

int amigo_dl_get_dim(void)
{
    return g_dim ? *g_dim : 0;
}

const char *amigo_dl_get_name(int bench_id)
{
    static const char *names[] = {
        "Circadian problem",
        "3-step-pathway problem",
        "NfkB problem",
        "B1 problem",
        "B2 problem",
        "B3 problem",
        "B4 problem",
        "B5 problem",
        "B6 problem",
    };
    if (bench_id >= 0 && bench_id <= 8)
        return names[bench_id];
    return "SB problem";
}

void amigo_dl_close(void)
{
    if (g_handle) {
        dlclose(g_handle);
        g_handle = NULL;
    }
}

/* ---- shared derivative algebra ------------------------------------------- *
 * The production evaluator above and the --derivcheck dump used to reach the
 * gradient by two different routes: evalSBAMIGO_wrapper builds g = 2 J^T R from
 * R and J, while the dump called amigo_dl_gradient(), which is NULL for every
 * problem that does not carry an AMIGO structure (B6). The dump then printed
 * zeros and the integrity test reported a false stationary point for a
 * benchmark whose production gradient is perfectly good. One formula, one
 * verdict on J, both callers. */

/* Classify a Jacobian. A failed CVODES sensitivity is not reported as an error:
 * calcjamigo_ fills J with zeros and returns 0 (B3), or the run half-converges
 * and leaves NaN/Inf entries (B5). Neither is a Jacobian, and exposing
 * g = 2 J^T R = 0 from the first is indistinguishable from an optimum.
 * *n_nonfinite, when given, receives the number of non-finite entries. */
int amigo_dl_jacobian_status(const double *J, int m, int n, int *n_nonfinite)
{
    long k, total = (long) m * (long) n;
    int nonfinite = 0, all_zero = 1;

    if (n_nonfinite) *n_nonfinite = 0;
    if (!J || total <= 0) return AMIGO_J_MISSING;

    for (k = 0; k < total; k++) {
        double v = J[k];
        if (v != v || v > 1e300 || v < -1e300) nonfinite++;
        else if (v != 0.0) all_zero = 0;
    }
    if (n_nonfinite) *n_nonfinite = nonfinite;

    if (nonfinite) return AMIGO_J_NONFINITE;   /* garbage wins over "zero" */
    return all_zero ? AMIGO_J_ZERO : AMIGO_J_OK;
}

const char *amigo_dl_jacobian_status_str(int status)
{
    switch (status) {
    case AMIGO_J_OK:        return "ok";
    case AMIGO_J_ZERO:      return "jacobian-identically-zero";
    case AMIGO_J_NONFINITE: return "jacobian-non-finite";
    default:                return "jacobian-missing";
    }
}

/* g = 2 J^T R, the gradient of the AMIGO cost ||R||^2, with J column-major
 * m x n (column j starts at J + j*m, the layout calcj_ fills dr__ with).
 * Returns a malloc'd vector of length n (caller frees) or NULL. */
double *amigo_dl_grad_from_RJ(const double *R, const double *J, int m, int n)
{
    double *g;
    int i, j;

    if (!R || !J || m <= 0 || n <= 0) return NULL;
    g = (double *) malloc((size_t) n * sizeof(double));
    if (!g) return NULL;

    for (j = 0; j < n; j++) {
        double t = 0.0;
        for (i = 0; i < m; i++) t += J[i + (long) j * m] * R[i];
        g[j] = 2.0 * t;
    }
    return g;
}


/* ---- derivative accessors (for the --derivcheck validation mode) ---------- */

int amigo_dl_size_res(void)
{
    /* Without the AMIGO structure (e.g. B6) there are no AMIGO residuals:
     * calling return_size_residual() here would dereference a NULL pointer. */
    if (!amigo_derivs_available())
        return g_b6_size ? g_b6_size() : 0;      /* the B6 route */
    return g_return_size_res();
}

double amigo_dl_cost(double *theta)
{
    return g_eval_raw ? g_eval_raw(theta) : 0.0;
}

/* Each returns a malloc'd buffer (caller frees) or NULL if unavailable.
 * gradient: length dim; residuals: length m; jacobian: m*dim column-major. */
double *amigo_dl_gradient(double *theta)
{
    if (!g_compute_gradient || !amigo_derivs_available()) return NULL;
    int n = amigo_dl_get_dim();
    double *g = g_compute_gradient(theta, n, amigo_dl_size_res());
    /* compute_gradient returns J^T R, i.e. grad of (1/2)||R||^2. The AMIGO cost
     * evalSBAMIGO_ is ||R||^2, whose gradient is 2 J^T R. Scale so the exposed
     * scalar gradient is consistent with the cost fed to gradient-based solvers. */
    if (g) { int i; for (i = 0; i < n; i++) g[i] *= 2.0; }
    return g;
}

double *amigo_dl_jacobian(double *theta)
{
    if (!amigo_derivs_available()) {
        /* B6: its CVODES has no sensitivities (only CVodeInit/CVode), so the
         * model itself computes the Jacobian by finite differences on its
         * residuals and exposes it in b6_get_jacobian. The interface is the
         * same as for the others: the model hands over R and J. */
        /* ON A COPY OF theta. b6_get_jacobian evaluates through ggn(), which
         * truncates the array it is handed IN PLACE to a grid of 1e-5
         * (x[i] = Trunc(x[i], 5), ggn.c), and it leaves that array truncated.
         * theta is the caller's. In the natural variant calcj_ hands the
         * objective NL2SOL's own iterate (hpcopt_eval_point returns x itself),
         * so every Jacobian floored nl2sol.dn2gb's point behind its back --
         * 66.9 % of the campaign's 30 125 natural dn2gb searches on B6 ended
         * worse than they started, against none of the 29 531 in the log
         * variant, whose objective gets a fresh copy (negative-variable review,
         * 2026-10-23). The gradient mode (evalSBAMIGO_compute) reaches this
         * too, but moved no other search's iterate: fides and fides.gn evaluate
         * a copy (px, fides_wrap.cpp), which was floored and is what they return
         * only from a search that never improves on its start (the start is the
         * one point whose best_x is taken after the derivative evaluation; a
         * later best point is copied from the cost-only evaluation before it);
         * nlopt.LBFGS and VAR1 evaluate a scratch point that callnlopt_'s box
         * scaling rebuilds at every call. The Jacobian is the same either way:
         * it is taken at the
         * truncated point, which ggn() computes from the copy as it did from
         * theta (test_b6_jacobian_alias.c, block 1zv). */
        if (!g_b6_jac) return NULL;
        int mb = 0, nb = 0, nd = amigo_dl_get_dim();
        double *xc = (double *) malloc((size_t) (nd > 0 ? nd : 1) * sizeof(double));
        if (!xc) return NULL;
        if (nd > 0) memcpy(xc, theta, (size_t) nd * sizeof(double));
        double *J = g_b6_jac(xc, nd, &mb, &nb);
        free(xc);
        return J;
    }
    if (!g_compute_jacobian) return NULL;
    return g_compute_jacobian(theta, amigo_dl_get_dim(), amigo_dl_size_res());
}

double *amigo_dl_residuals(double *theta)
{
    if (!amigo_derivs_available()) {             /* the B6 route: evaluate and collect R */
        if (!g_b6_res || !g_eval_raw) return NULL;
        (void) g_eval_raw(theta);
        int nb = 0;
        return g_b6_res(&nb);
    }
    if (!g_compute_residuals) return NULL;
    return g_compute_residuals(theta, amigo_dl_get_dim(), amigo_dl_size_res());
}
