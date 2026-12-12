/*
 * --localsolve-nist mode: ONE local search from one of the two official start
 * points of a NIST StRD problem, and the certified residual sum of squares it
 * reaches. The NIST problems are the reference test of a local solver -- their
 * optima are certified and each comes with two start points, start1 far from
 * the solution and start2 near it -- but no input runs a local solver from a
 * given point: the methods start theirs from the population they build. This
 * mode does, through the same C wrapper the methods call and nothing else.
 *
 *   paralleltestbed_CORE --localsolve-nist <solver> <id> <start> [<log_search> [<evalmax> [<maxtime>]]]
 *
 *   solver      any local solver of the input's list (hpcopt_local_solvers,
 *               input_fields.h): fides, fides.gn, fidesc, fidesc.gn,
 *               nl2sol.dn2gb and nl2sol.dn2fb through their C wrappers
 *               callfides_, callfidesc_ and callnl2sol_, as call_local_solver
 *               dispatches them (callfidesc_ makes no MPI call, so it is safe
 *               here before MPI_Init); dhc, misqp, the five
 *               nlopt.* and cmaes through call_local_solver itself, with the
 *               set-up ScatterSearch makes before its first local search
 *               (src/method_module_fortran/eSS/localsolvers/localsolve_one.f90:
 *               the start point's cost first, as the reference set knows it).
 *               dhc and misqp only in the sequential build: in the MPI build
 *               their searches test for cooperative migration messages
 *               (setnproc_ reads the method's par_st, cooperativempitestess_
 *               tests its MPI requests), the state of a cooperative method
 *               that a search started here, before MPI_Init, has not got --
 *               the MPI build refuses them (exit 2) instead of crashing
 *   id          1..27
 *   start       1 or 2: NIST's start1 or start2; or x:<v1>,<v2>,...,<vn>, a
 *               start point of the caller's in natural coordinates (n values,
 *               each finite and inside the problem's box, or a usage error):
 *               the points where a defect of a wrapper shows -- a Gaussian
 *               term of gauss1 underflowed at every observation, eckerle4's
 *               plateau -- are not NIST's own start points
 *   log_search  0 (default): the search in the problem's natural coordinates;
 *               1: in the sampling space of <log_scale> 1, every variable
 *               log(x + shift) -- the log variant's maps and chain rules,
 *               which an input reaches too since setup_nist_benchmark
 *               accepts <log_scale> 1 (2026-10-23; it was ERROR[46]))
 *   evalmax     the search's evaluation budget, <evalmax> (default 5000)
 *   maxtime     seconds, <maxtime> (default 60)
 *
 * The experiment is built the way run_derivcheck_nist builds it (calloc, the
 * NIST setup), with the local options a run would have -- and the shipped NIST
 * inputs' <tol> 2 and <seed> 20260914, so that dhc and misqp take their usual
 * accuracy and a seeded solver (cmaes, nlopt.PRAXIS) repeats; fides, fidesc
 * and nl2sol read neither -- and the start point enters
 * the method's coordinates through N, as an input's <point> does, and the
 * result leaves through E. Besides the solver's own line, one summary on stdout:
 *
 *   LSNIST id=<id> name=<name> solver=<solver> start=<1|2|x> log=<0|1> f=<SSR>
 *          fcert=<certified SSR> relerr=<|f - fcert| / fcert> lre=<-log10 relerr>
 *          reached=<0|1> evals=<n> time=<s> f0=<SSR at the start> xsame=<0|1>
 *
 * f is a cost-only evaluation of the natural point the search returned, f0 the
 * same evaluation of the start point (made before the search, not counted in
 * evals), and xsame is 1 when the search handed back the start point itself,
 * bit for bit in the method's coordinates: what a search that found nothing
 * better must return (f > f0 is a search that handed back a worse point).
 * reached is 1 when |f - fcert| <= 1e-6 fcert + 1e-18: a relative error of 1e-6
 * on the sum of squares, with an absolute floor for lanczos1, whose certified
 * value (1.4e-25) is rounding of a zero-residual problem. lre is capped at 15.
 * Exit 0 once the summary is printed, whatever the search reached.
 *
 * No MPI: dispatched by src/main_file.c before MPI_Init, like --derivcheck-nist.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>
#include <math.h>
#include <time.h>

#include <structure_paralleltestbed.h>

#include "nist/nist_capi.h"
#include "nist_bench.h"
#include "ls_budget.h"
#include "sampling_space.h"
#include <input_fields.h>

void setcomputeopt_(void *exp_, int cosf, int res, int jac, int hess, int gr);
void deallocateoutputfunction_(output_function *res, void *data);
void callfides_(void *exp1_, void *(*fitnessfunction)(double*, void*),
                double *x0, double *F0, long *neval, int *maxevals,
                long *iter, double *XU, double *XL, int *mode);
void callfidesc_(void *exp1_, void *(*fitnessfunction)(double*, void*),
                 double *x0, double *F0, long *neval, int *maxevals,
                 long *iter, double *XU, double *XL, int *mode);
void callnl2sol_(void *exp1_, void *(*fitnessfunction)(double*, void*),
                 double *x0, long *neval, int *maxevals, long *iter, int *NPROC, int *opt);
/* The other eight, through call_local_solver (localsolve_one.f90): x in the
   method's coordinates in and out, f0 the start's cost, nev the search's
   evaluations; 0, or 1 when the problem is not of dimension *nvar. */
int hpcopt_localsolve_one(void *exp1, void *(*fitnessfunction)(double*, void*), int *nvar,
                          double *x, double *f0, long *nev);

static double ls_nist_now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double) ts.tv_sec + 1.0e-9 * (double) ts.tv_nsec;
}

int run_localsolve_nist(int argc, char **argv)
{
    experiment_total *exp;
    experiment_method_ScatterSearch *method;
    local_options *lopt;
    hpcopt_sampling_space *s;
    output_function *res;
    const char *solver, *name = NULL;
    const double *lo, *hi;
    double *y, *y0, *x, *xl, *xu, *xs = NULL, fbst = 0.0, F0 = 0.0, f, f0, relerr, lre, maxtime, t0, t1;
    long neval = 0, iter = 0;
    int id, start, log_search, evalmax, n = 0, m = 0, i, mode, nproc = 1, gradient, is_fides, is_fidesc, is_nl2sol;
    int xsame;
    const char *xspec = NULL;   /* start x:<v1>,...: the caller's point */

    if (argc < 5) {
        fprintf(stderr, "usage: %s --localsolve-nist <local solver> <id 1..27> "
                "<start 1|2|x:v1,...,vn> [<log_search 0|1> [<evalmax> [<maxtime s>]]]\n", argv[0]);
        return 2;
    }
    solver     = argv[2];
    id         = atoi(argv[3]);
    if (strncmp(argv[4], "x:", 2) == 0) {
        xspec = argv[4] + 2;
        start = 0;
    } else {
        start = atoi(argv[4]);
    }
    log_search = (argc > 5) ? atoi(argv[5]) : 0;
    evalmax    = (argc > 6) ? atoi(argv[6]) : 5000;
    maxtime    = (argc > 7) ? atof(argv[7]) : 60.0;
    is_fides   = (strcmp(solver, "fides") == 0 || strcmp(solver, "fides.gn") == 0);
    is_fidesc  = (strcmp(solver, "fidesc") == 0 || strcmp(solver, "fidesc.gn") == 0);
    gradient   = (strcmp(solver, "nl2sol.dn2gb") == 0);
    is_nl2sol  = gradient || strcmp(solver, "nl2sol.dn2fb") == 0;
    if (solver[0] == '\0' || !hpcopt_input_in_list(hpcopt_local_solvers, solver)) {
        fprintf(stderr, "[localsolve-nist] %s is not a local solver of the input's list (input_fields.h)\n",
                solver);
        return 2;
    }
#ifdef MPI2
    if (strcmp(solver, "dhc") == 0 || strcmp(solver, "misqp") == 0) {
        fprintf(stderr, "[localsolve-nist] %s runs here in the sequential build only: in the MPI build its "
                "search tests for cooperative migration messages, which need a cooperative method's MPI "
                "state\n", solver);
        return 2;
    }
#endif
    if ((xspec == NULL && start != 1 && start != 2) || (log_search != 0 && log_search != 1) ||
        evalmax <= 0 || !(maxtime > 0.0)) {
        fprintf(stderr, "[localsolve-nist] start must be 1, 2 or x:<v1>,...,<vn>, log_search 0 or 1, "
                "evalmax and maxtime positive\n");
        return 2;
    }
    if (nist_c_info(id, &n, &m, &name, &fbst) != 0) {
        fprintf(stderr, "[localsolve-nist] id %d is outside 1..27\n", id);
        return 2;
    }

    /* THE EXPERIMENT, as run_derivcheck_nist builds it, with the local options
       and the budget a run with <local_search> 1 would carry. */
    exp    = (experiment_total *) calloc(1, sizeof(experiment_total));
    method = (experiment_method_ScatterSearch *) calloc(1, sizeof(experiment_method_ScatterSearch));
    lopt   = (local_options *) calloc(1, sizeof(local_options));
    if (exp == NULL || method == NULL || lopt == NULL) {
        fprintf(stderr, "[localsolve-nist] out of memory\n");
        return 1;
    }
    lopt->solver = (char *) solver;
    lopt->evalmax = evalmax;
    lopt->tol = 2;
    exp->test.seed_user = 20260914L;
    method->loptions = lopt;
    method->eSSversion = (char *) "ScatterSearch";
    exp->methodScatterSearch = method;
    exp->test.bench.type = "nist";
    exp->test._log = 0;
    exp->test.VTR = 1e300;
    exp->test.local_search = 1;
    exp->test.maxtime = maxtime;
    exp->execution.idp = 0;
    exp->execution.NPROC = 1;
    setup_nist_benchmark(exp, id, 0);
    if (log_search) {
        /* The sampling space of <log_scale> 1, searched by the method: built by
           the setup every input goes through, with its refusals (a local solver
           the log variant does not run is ERROR[67]). */
        exp->test._log = 1;
        exp->test.log_search = 1;
        hpcopt_setup_sampling_space(exp);
    }
    s = exp->test.bench.sampling;
    n = exp->test.bench.dim;

    y  = (double *) malloc((size_t) n * sizeof(double));
    y0 = (double *) malloc((size_t) n * sizeof(double));
    x  = (double *) malloc((size_t) n * sizeof(double));
    xl = (double *) malloc((size_t) n * sizeof(double));
    xu = (double *) malloc((size_t) n * sizeof(double));
    if (y == NULL || y0 == NULL || x == NULL || xl == NULL || xu == NULL) {
        fprintf(stderr, "[localsolve-nist] out of memory\n");
        return 1;
    }
    if (xspec != NULL) {
        /* The caller's start point: exactly n finite values, comma-separated,
           each inside the problem's natural box -- the box every point a method
           hands a local solver lies in (HPCOPT_CHECK_BOX's test). */
        const char *p = xspec;
        char *end;
        xs = (double *) malloc((size_t) n * sizeof(double));
        if (xs == NULL) {
            fprintf(stderr, "[localsolve-nist] out of memory\n");
            return 1;
        }
        for (i = 0; i < n; i++) {
            const char *why = NULL;
            xs[i] = strtod(p, &end);
            if (end == p)
                why = "is missing or not a number";
            else if (!(xs[i] >= exp->test.bench.min_dom[i] && xs[i] <= exp->test.bench.max_dom[i]))
                why = "is outside the box";
            else if (i < n - 1 && *end != ',')
                why = "is the last one: too few values";
            else if (i == n - 1 && *end != '\0')
                why = "is followed by more: too many values";
            if (why != NULL) {
                fprintf(stderr, "[localsolve-nist] start x: needs %d comma-separated values inside the box "
                        "of %s; value %d %s ([%.17g, %.17g])\n", n, name ? name : "?", i + 1, why,
                        exp->test.bench.min_dom[i], exp->test.bench.max_dom[i]);
                return 2;
            }
            p = end + 1;
        }
    }
    /* The start point enters the method's coordinates through N, as an input's
       <point> does (loadinitpoints_), and the solver gets the method's box. */
    hpcopt_sampling_natural_to_method(s, (xs != NULL) ? xs : exp->test.bench.X0[start - 1], y);
    memcpy(y0, y, (size_t) n * sizeof(double));
    lo = exp->test.bench.min_dom;
    hi = exp->test.bench.max_dom;
    hpcopt_sampling_method_box(s, &lo, &hi);
    memcpy(xl, lo, (size_t) n * sizeof(double));
    memcpy(xu, hi, (size_t) n * sizeof(double));

    /* The start's cost, the same cost-only evaluation of its natural image as f
       below, made before the guards are armed: not part of the search. */
    hpcopt_sampling_method_to_natural(s, y0, x);
    setcomputeopt_(exp, 1, 0, 0, 0, 0);
    res = (output_function *) nistfunction(x, exp);
    f0 = res->value;
    deallocateoutputfunction_(res, exp);

    budget_global_reset();
    ls_budget_mark_start(exp);
    t0 = ls_nist_now();
    if (is_fides) {
        mode = (strcmp(solver, "fides.gn") == 0) ? 1 : 0;
        callfides_(exp, nistfunction, y, &F0, &neval, &evalmax, &iter, xu, xl, &mode);
    } else if (is_fidesc) {
        mode = (strcmp(solver, "fidesc.gn") == 0) ? 1 : 0;
        callfidesc_(exp, nistfunction, y, &F0, &neval, &evalmax, &iter, xu, xl, &mode);
    } else if (is_nl2sol) {
        callnl2sol_(exp, nistfunction, y, &neval, &evalmax, &iter, &nproc, &gradient);
    } else if (hpcopt_localsolve_one(exp, nistfunction, &n, y, &F0, &neval) != 0) {
        fprintf(stderr, "[localsolve-nist] the problem set up is not of dimension %d\n", n);
        return 1;
    }
    t1 = ls_nist_now();

    /* The result leaves through E, and its cost is the cost-only evaluation the
       global phase would make of it. */
    hpcopt_sampling_method_to_natural(s, y, x);
    setcomputeopt_(exp, 1, 0, 0, 0, 0);
    res = (output_function *) nistfunction(x, exp);
    f = res->value;
    deallocateoutputfunction_(res, exp);

    xsame = (memcmp(y, y0, (size_t) n * sizeof(double)) == 0);
    relerr = (fbst > 0.0) ? fabs(f - fbst) / fbst : fabs(f - fbst);
    lre = (relerr > 0.0) ? -log10(relerr) : 15.0;
    if (lre > 15.0) lre = 15.0;
    if (!(f < DBL_MAX)) lre = 0.0;
    {
        char st[8];
        if (xs != NULL) snprintf(st, sizeof st, "x");
        else            snprintf(st, sizeof st, "%d", start);
        printf("LSNIST id=%d name=%s solver=%s start=%s log=%d f=%.17g fcert=%.17g relerr=%.3e lre=%.2f "
               "reached=%d evals=%ld time=%.3f f0=%.17g xsame=%d\n", id, name ? name : "?", solver, st,
               log_search, f, fbst, relerr, lre, (f < DBL_MAX && fabs(f - fbst) <= 1e-6 * fbst + 1e-18) ? 1 : 0,
               neval, t1 - t0, f0, xsame);
    }
    fflush(stdout);

    free(y); free(y0); free(x); free(xl); free(xu); free(xs);
    return 0;
}
