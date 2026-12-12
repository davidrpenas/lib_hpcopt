/**
 * @file nist_bench.c
 * @brief The 27 NIST StRD nonlinear-regression problems as a lib_hpcopt
 *        benchmark family (typebench "nist" and "nist_suite", phase 7).
 *
 * This file is the only place where the framework meets the vendored C++ port.
 * It talks to it exclusively through the exception-free C seam of task 7.2
 * (benchmarks/nist/include/nist/nist_capi.h); nothing here includes a C++
 * header and nothing here can see an exception.
 *
 * THE COST CONVENTION IS f = sum(r^2).  The NIST certified values ARE residual
 * sums of squares, so the Gauss-Newton Hessian of this family is 2*J^T*J and
 * the gradient is g = 2*J^T*R.  That is declared once, in
 * src/method_module/ls_gn.c (`{ "nist", GN_SSQ }`), and the gradient built
 * below has to agree with it: a gradient scaled differently from the Hessian
 * is a Newton step of the wrong length, which is exactly the defect the
 * GN-convention table was written to retire.
 *
 * TWO SENTINELS THAT LOOK ALIKE AND ARE NOT (see benchmarks/nist/include/nist/
 * nist_capi.h and the task-7.2 report):
 *
 *   NaN from a seam function  -- THE CALL failed: a bad id, a NULL buffer, an
 *                                exception caught in the seam.  That is a
 *                                configuration defect, not a property of the
 *                                point, and it is reported to stderr.
 *   f == 1e300 (exactly)      -- a SUCCESSFUL call at a point where the sum of
 *                                squares is not finite.  Every residual comes
 *                                back as 1e150 and the Jacobian identically
 *                                zero.  This is the "not evaluable" point, and
 *                                testing isnan() for it would classify every
 *                                one of them as evaluable.
 *
 * Both end up as value = DBL_MAX with size_r = size_j = size_grad = 0, because
 * that is what "there is nothing to read here" means everywhere else in this
 * tree -- but they are distinguished, and only the first one is a defect.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#include <structure_paralleltestbed.h>
#include <def_errors.h>
#include <common_solver_operations.h>

#include "nist/nist_capi.h"
#include "nist_bench.h"

/* The port's "this point is not evaluable" cost.  Compared with ==, which is
 * exact and intended: it is a literal the port writes, not a computed value
 * that might land near it.  1e300 is representable exactly as the nearest
 * double to 10^300 and the port and this file spell it identically. */
#define NIST_NOT_EVALUABLE 1e300

/* The ids whose certified sum of squares is so small that a relative criterion
 * is vacuous: lanczos1, lanczos2, lanczos3.  nist_c_ssr(12, xbst) is 3.98e-21
 * against a certified 1.43e-25 -- four orders of magnitude, and both are
 * numerically zero.  Verified against the port's own test_certified, which
 * uses the same three ids for the same reason. */
static int nist_uses_absolute_tol(int id)
{
    return (id >= 12 && id <= 14);
}

/* VTR = fbst + tol.  MEIGO's denominator, max(1, |fbst|), so a certified value
 * below 1 does not get a tolerance smaller than 1e-9 in absolute terms. */
static double nist_vtr_tolerance(int id, double fbst)
{
    double denom;

    if (nist_uses_absolute_tol(id)) return 1e-18;

    denom = fabs(fbst);
    if (denom < 1.0) denom = 1.0;
    return 1e-9 * denom;
}

/* ------------------------------------------------------------------------- */
/* THE CALLBACK                                                              */
/* ------------------------------------------------------------------------- */

/* Reported at most once per process.  A failing seam call means the experiment
 * is misconfigured, and a message per evaluation would bury the run.
 *
 * `why` IS THE CONDITION, and it is a parameter because the call sites do not
 * report the same thing.  The message used to name only "a bad id, or a NULL
 * buffer", which is the seam's own failure; the caller that finds
 * n != bench.dim has found something else entirely -- the experiment and the
 * problem disagreeing about how many parameters there are -- and a reader given
 * the generic sentence would go looking for a bad id that is not there. */
static void nist_report_call_failure(int id, const char *why)
{
    static int reported = 0;

    if (reported) return;
    reported = 1;
    fprintf(stderr, "[nist] problem id %d cannot be evaluated: %s  That is a "
                    "setup defect and not a property of the point.  Every "
                    "evaluation from here on will be reported as "
                    "non-evaluable.\n", id, why);
}

/* The two conditions, spelled once each. */
#define NIST_WHY_SEAM "the C seam refused the call itself (a bad id, or a " \
                      "NULL buffer)."
#define NIST_WHY_DIM  "the port says this problem has a different number of " \
                      "parameters from test.bench.dim, so every buffer here " \
                      "would be sized from one of two numbers that disagree."

void *nistfunction(double *x, void *data)
{
    experiment_total *exp1;
    output_function  *res;
    double *R = NULL, *J = NULL, *g = NULL;
    int     id, n = 0, m = 0, i, j;
    int     need_r, need_j, need_g;
    double  f;

    /* calloc: every field not written below has to read as "absent", and the
     * sizes are what the callers test before touching the pointers. */
    res = (output_function *) calloc(1, sizeof(output_function));
    if (res == NULL) return NULL;
    res->value = DBL_MAX;

    exp1 = (experiment_total *) data;
    if (exp1 == NULL || x == NULL) return res;

    id = exp1->test.bench.current_bench;
    if (nist_c_info(id, &n, &m, NULL, NULL) != 0) {
        nist_report_call_failure(id, NIST_WHY_SEAM);
        return res;
    }
    /* x carries bench.dim doubles.  If the two ever disagree, every buffer
     * below is sized from the WRONG one of them, so refuse instead. It cannot
     * happen after setup_nist_benchmark, which sets bench.dim from this same
     * call -- which is why it is worth saying so out loud if it does. */
    if (n != exp1->test.bench.dim) {
        nist_report_call_failure(id, NIST_WHY_DIM);
        return res;
    }

    need_r = exp1->execution.compute_residual;
    need_j = exp1->execution.compute_jacobian;
    need_g = exp1->execution.compute_gradient;

    /* The gradient is built from R and J, so asking for it fetches both even
     * when neither was requested in its own right; what was fetched only for
     * the gradient is released at the end. */
    if (need_j || need_g) {
        R = (double *) malloc((size_t) m * sizeof(double));
        J = (double *) malloc((size_t) m * (size_t) n * sizeof(double));
        if (R == NULL || J == NULL) { free(R); free(J); return res; }
        /* ONE CALL, AND ONE NUMBER.  This was nist_c_residuals_jacobian
         * followed by nist_c_ssr: two model evaluations, and -- the reason it
         * changed -- a "not evaluable" decision taken on the cost of the SECOND
         * call while the residuals handed to the solver came from the first.
         * The seam now returns the sum of squares of the R it has just written,
         * accumulated in the one translation unit that carries
         * -ffp-contract=off, so the cost reported below and the residuals
         * reported below are the same numbers by construction and not by
         * coincidence.  NaN still means the CALL failed and 1e300 still means
         * the POINT is not evaluable; both are tested below, in that order. */
        f = nist_c_ssr_residuals_jacobian(id, x, R, J);
    } else if (need_r) {
        R = (double *) malloc((size_t) m * sizeof(double));
        if (R == NULL) return res;
        f = nist_c_ssr_residuals(id, x, R);
    } else {
        /* Derivative-free solvers and the global phase leave every compute_*
         * flag at 0 and pay for the cost alone. */
        f = nist_c_ssr(id, x);
    }

    /* THE CALL failed.  Not the same thing as the point being unevaluable, and
     * checked first so the two cannot be confused. */
    if (isnan(f)) {
        nist_report_call_failure(id, NIST_WHY_SEAM);
        free(R); free(J);
        return res;
    }

    /* The POINT is not evaluable.  A successful call: R is all 1e150 and J is
     * identically zero, neither of which is a derivative.  Hand back nothing,
     * which is what stops fides.gn from building a Hessian out of a sentinel
     * and nl2sol from taking a step along it. */
    if (f == NIST_NOT_EVALUABLE) {
        free(R); free(J);
        return res;
    }

    if (need_g) {
        g = (double *) malloc((size_t) n * sizeof(double));
        if (g == NULL) { free(R); free(J); return res; }
        /* g = 2 * J^T * R, the gradient of f = sum(r^2).  J is COLUMN-MAJOR
         * m x n: column j starts at J + j*m, which is the layout calcj_ and
         * fides.gn read and the layout the port writes (no transposition
         * anywhere in the chain -- see the task-7.2 report, section 2). */
        for (j = 0; j < n; j++) {
            const double *col = J + (size_t) j * (size_t) m;
            double acc = 0.0;
            for (i = 0; i < m; i++) acc += col[i] * R[i];
            g[j] = 2.0 * acc;
        }
        res->g = g;
        res->size_grad = n;
    }

    /* Each buffer is its own malloc and is handed over only to the caller that
     * asked for it; deallocateoutputfunction_ frees them one by one. */
    if (need_r) {
        res->R = R;
        res->size_r = m;
        R = NULL;
    }
    if (need_j) {
        res->J = J;
        res->size_j = m * n;
        J = NULL;
    }
    free(R);
    free(J);

    /* res->hess stays NULL and size_hess 0 on purpose: the Gauss-Newton
     * Hessian of this family is built by callfides_ from J with the alpha
     * ls_gn_alpha(GN_SSQ) = 2 gives it.  A Hessian computed here as well would
     * be a second place for that scale to live. */
    res->value = f;
    return res;
}

/* ------------------------------------------------------------------------- */
/* SETUP                                                                     */
/* ------------------------------------------------------------------------- */

/* THE INPUT FILE'S <vtr>, captured ON THE FIRST SETUP OF THE PROCESS.
 *
 * The VTR of a NIST problem is derived from its own certified value, so the
 * suite overwrites exp->test.VTR at every id.  Comparing the newly derived VTR
 * against exp->test.VTR would therefore compare it against the PREVIOUS
 * problem's derived VTR, not against what the user asked for: the first
 * problem's target would be carried through all 27, and since the derived VTRs
 * differ by many orders of magnitude between (say) lanczos1 and rat43, that is
 * not a small error.  There is no field in experiment_total that survives the
 * override, so the user's value is kept here.
 *
 * A file-static is the right scope and not a shortcut: every experiment_total
 * in a process comes from the same input file and therefore from the same
 * <vtr>, and setup_benchmark_hpc runs its per-OpenMP-copy loop serially before
 * any worker thread exists (src/main_file.c). */
static int    nist_user_vtr_known = 0;
static double nist_user_vtr       = 0.0;

static void nist_free_init_points(experiment_total *exp)
{
    int i;

    if (exp->test.bench.X0 != NULL) {
        for (i = 0; i < exp->test.bench.number_init_sol; i++)
            free(exp->test.bench.X0[i]);
        free(exp->test.bench.X0);
        exp->test.bench.X0 = NULL;
    }
    free(exp->test.bench.F0);
    exp->test.bench.F0 = NULL;
    exp->test.bench.number_init_sol = 0;
}

/* OUT OF MEMORY IN THE SETUP, AND IT IS NOT ERROR[50].  These three
 * allocations used to exit 50, which is "the NIST id is outside 1..27" -- a
 * configuration mistake the user fixes by editing one number in the input.  A
 * failed malloc is not that, and a run that died of it reported an id range
 * that was perfectly correct.  ERROR[51] is its own condition with its own
 * number (include/error/def_errors.h), and `what` names which of the arrays
 * could not be had.  It exits rather than returns for the same reason every
 * other refusal in this function does: the caller has no way to continue with
 * a benchmark that is half set up. */
static void nist_out_of_memory(int id, const char *what)
{
    printf("\n*\tERROR[51]: out of memory allocating the %s of NIST id %d.\n",
           what, id);
    fprintf(stderr, "%s\n", error51);
    exit(51);
}

static void nist_setup_banner(experiment_total *exp, int id, const char *name,
                              int n, int m, double fbst)
{
    int i;

    printf("\n*********** NIST StRD PROBLEM *********************\n");
    printf("    id / name                : %d / %s\n", id, name ? name : "?");
    printf("    parameters / observations: %d / %d\n", n, m);
    for (i = 0; i < n; i++)
        printf("    b%-2d in [% .10g, % .10g]   start1 = % .10g  start2 = % .10g\n",
               i + 1,
               exp->test.bench.min_dom[i], exp->test.bench.max_dom[i],
               exp->test.bench.X0[0][i],   exp->test.bench.X0[1][i]);
    printf("    certified SSR            : %.10e\n", fbst);
    printf("    Value To Reach           : %.10e  (%s tolerance)\n",
           exp->test.VTR, nist_uses_absolute_tol(id) ? "absolute 1e-18"
                                                     : "relative 1e-9");
    printf("***************************************************\n");
    fflush(stdout);
}

int setup_nist_benchmark(experiment_total *exp, int id, int first)
{
    const char *name = NULL;
    double fbst = 0.0, vtr;
    int n = 0, m = 0;

    if (exp == NULL) return -1;

    /* <log_scale> 1 IS ACCEPTED (2026-10-23).  It was refused with ERROR[46]
     * from when the log scale translated the whole problem and so moved the
     * certified point (3f73274): the boxes reach and cross zero -- boxbod's
     * lower bounds are negative, hahn1's fourth upper bound is 0 -- and several
     * certified parameters are negative.  Since the natural-coordinates work
     * the log scale changes nothing but where new points
     * are drawn: the sampling space built at the end of this function maps
     * each variable through log(x + shift) -- lb > 0 as it is, lb == 0 from
     * log eps, lb < 0 with the shift 1 - lb -- and the box, the two start
     * points, the certified point and the cost all stay natural.  With
     * <log_search> 1 the method searches that space and the objective still
     * gets natural x (E, sampling_space.h).  The refusal was kept "until a NIST
     * run needs log_scale 1"; the campaign of 2026-10-20 (normal and log search
     * spaces, both drawn in the log box) is that run.  error46 stays defined
     * in def_errors.h so that its number is not given to another error. */

    if (nist_c_info(id, &n, &m, &name, &fbst) != 0) {
        printf("\n*\tERROR[50]: NIST id %d is outside 1..27.\n", id);
        fprintf(stderr, "%s\n", error50);
        exit(50);
    }

    exp->test.bench.current_bench = id;
    exp->test.bench.dim = n;

    /* BOUNDS.  The input file's <lb>/<ub> are overridden, not merged: the
     * certified problem owns its box.  The XML validator still requires as many
     * bounds as <dim> (that check runs during the parse, before this), so an
     * input for a single problem has to carry the right dim -- task 7.5
     * generates them. */
    free(exp->test.bench.min_dom);
    free(exp->test.bench.max_dom);
    exp->test.bench.min_dom = (double *) malloc((size_t) n * sizeof(double));
    exp->test.bench.max_dom = (double *) malloc((size_t) n * sizeof(double));
    if (exp->test.bench.min_dom == NULL || exp->test.bench.max_dom == NULL) {
        nist_out_of_memory(id, "bounds");
    }
    if (nist_c_bounds(id, exp->test.bench.min_dom, exp->test.bench.max_dom) != 0) {
        printf("\n*\tERROR[50]: the bounds of NIST id %d could not be read.\n", id);
        fprintf(stderr, "%s\n", error50);
        exit(50);
    }

    /* THE TWO NIST START POINTS.  start1 is deliberately far from the solution
     * and start2 close to it; both are part of the problem definition, so both
     * are offered to the global phase.  F0 = DBL_MAX is the input module's own
     * "this point has no known cost, evaluate it" marker
     * (extract_atribute_multi, src/input_module/input_module.c) and
     * scattersearchfunctions.f90 tests for exactly that value. */
    nist_free_init_points(exp);
    exp->test.bench.X0 = (double **) malloc(2 * sizeof(double *));
    exp->test.bench.F0 = (double *)  malloc(2 * sizeof(double));
    if (exp->test.bench.X0 == NULL || exp->test.bench.F0 == NULL) {
        nist_out_of_memory(id, "start-point table");
    }
    exp->test.bench.X0[0] = (double *) malloc((size_t) n * sizeof(double));
    exp->test.bench.X0[1] = (double *) malloc((size_t) n * sizeof(double));
    if (exp->test.bench.X0[0] == NULL || exp->test.bench.X0[1] == NULL) {
        nist_out_of_memory(id, "start points");
    }
    if (nist_c_start(id, 0, exp->test.bench.X0[0]) != 0 ||
        nist_c_start(id, 1, exp->test.bench.X0[1]) != 0) {
        printf("\n*\tERROR[50]: the start points of NIST id %d could not be read.\n", id);
        fprintf(stderr, "%s\n", error50);
        exit(50);
    }
    exp->test.bench.F0[0] = DBL_MAX;
    exp->test.bench.F0[1] = DBL_MAX;
    exp->test.bench.number_init_sol = 2;

    /* VTR.  The certified value plus the tolerance the port's own test_certified
     * uses, so "the run reached its VTR" and "the port reproduces NIST" mean the
     * same thing.  An input that asked for something TIGHTER keeps it: the
     * certified value is a floor for the cost, never a ceiling for the demand. */
    if (!nist_user_vtr_known) {
        nist_user_vtr       = exp->test.VTR;
        nist_user_vtr_known = 1;
    }
    vtr = fbst + nist_vtr_tolerance(id, fbst);
    if (nist_user_vtr < vtr) vtr = nist_user_vtr;
    exp->test.VTR = vtr;
    exp->test.VTR_default = vtr;

    /* Thread-safe: nist::ssr uses a thread_local scratch vector and every other
     * path writes only into caller buffers (task-7.2 report, section 1). */
    exp->test.bench.openmp = 1;

    /* The sampling space is rebuilt for every problem -- dim goes from 2 to 9
     * across the family and nist_suite_next_function calls this once per
     * problem -- and hpcopt_setup_sampling_space releases the previous one
     * itself. With <log_scale> 0 every variable is drawn linearly; with 1,
     * each one by the table of sampling_space.h (eps for lb == 0, the shift
     * 1 - lb for lb < 0), and <log_search> is recorded there too. */
    hpcopt_setup_sampling_space(exp);

    /* ONE BANNER PER PROBLEM, NOT ONE PER OpenMP COPY.  idp == 0 alone is the
     * MPI rank; it says nothing about the loop in src/main_file.c that calls
     * setup_benchmark_hpc once for each of the NPROC_OPENMP experiment_total
     * copies, so an OpenMP build printed this block NPROC_OPENMP times before
     * a single evaluation had happened.  `first` is the flag setup_benchmark_hpc
     * already owns for exactly this -- it is what gates bechmark_message -- and
     * it is threaded in rather than reinvented here. */
    if (exp->execution.idp == 0 && first == 1)
        nist_setup_banner(exp, id, name, n, m, fbst);

    return 0;
}

void nist_suite_next_function(experiment_total *exp, int id)
{
    if (exp == NULL) return;
    /* Everything that depends on the dimension is rebuilt, because the
     * dimension itself changes: 2 (misra1a) to 9 (enso) across the 27.
     *
     * first = 1, AND THAT IS NOT A COPY-PASTE.  The suite loop calls this once
     * per problem, on one experiment_total -- not once per OpenMP copy -- so
     * each of the 27 announces itself exactly once, which is the whole point of
     * a banner that prints the box and the certified value of the problem now
     * loaded.  The flag suppresses the per-copy repetition, not the per-problem
     * one. */
    setup_nist_benchmark(exp, id, 1);
}
