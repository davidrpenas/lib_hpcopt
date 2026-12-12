/**
 * @file localsolvers.c
 * @author David R. Penas
 * @brief File containing function interfaces to use N2SOL local solver with 
 * eSS.
 */
#include <float.h>  /* DBL_MAX */
#include <stdio.h>
#include <stdlib.h>
#include <structure_paralleltestbed.h>
#include "evaluationinterface.h"
#include <limits.h>
#include <common_solver_operations.h>
#include <output.h>
#include <benchmark_functions_SystemBiology.h>
#include <string.h>
#include "ls_budget.h"
#include "ls_gn.h"
#include "sampling_space.h"
#include "anytime.h"
#include "../fidesc/fidesc.h"      /* the vendored fidesc (src/fidesc): callfidesc_ */

/* Reserve (seconds) kept before maxtime so an aborting local search still has
 * time to flush CSV/HDF5 and return through MPI before the queue wall. */
#define LS_T_SAFETY 3.0
#include <time.h>
#include <parallel_functions_cooperative_eSS.h>
#include <string.h>
#include "cmaes_interface.h"
#include "boundary_transformation.h"
#include <math.h>

#ifdef MPI2
#include <mpi.h>
#endif
#ifdef OPENMP
#include <omp.h>
#endif
#include <nlopt.h>
#include <localsolvers.h>


/* Effective local-search budget. The calcr_/calcj_ guard used to read
 * loptions->evalmax (the XML value, fixed and unrelated to the dimension);
 * when NL2SOL_pe raises it so dn2fb can complete Jacobians, it has to be
 * raised here too or the guard keeps cutting at the old value. */
static long s_ls_evalmax = 0;

/* Best evaluable point seen during the current local search.
 *
 * Our budget interrupt (STOP1) makes dn2gb.f:141 and dn2fb.f:127 RETURN
 * immediately, and at that moment X is the TRIAL point being evaluated, not the
 * best one: it can be worse than the entry point, or one where the simulation
 * fails outright. The best one is kept and returned instead.
 *
 * This is NOT optional or configurable: a local search cannot return something
 * worse than the best it evaluated. Measured on B5 with dn2gb (job 8759821):
 * without this, all 6 searches return f=inf; with it, none do, and 33% improve. */
static double *s_ls_best_x  = NULL;  /* best evaluable point seen */
static double  s_ls_best_f  = 0.0;   /* its ||R||^2 */
static int     s_ls_best_ok = 0;
static int     s_ls_p       = 0;
static long    s_ls_trace_i = 0;

/* AND THE BEST BY THE COST, kept next to it at every evaluation of the search:
 * the point NL2SOL_pe returns instead where the class's convention is found
 * broken (ls_gn_offset_broken) in a one-process run -- whenever the verdict
 * came, before the search or during it, and whatever ended the search. With
 * the convention holding the order is ||R||^2's and this one is never read.
 * s_ls_sample_conv: the convention calcr_ samples at nl2sol's own evaluations
 * (HALF_SSQ and NORM, whose residual-mode value is the cost; GN_NONE: no
 * sampling); s_ls_bycost: 1 in a one-process run (ls_one_process). */
static double *s_ls_bestc_x  = NULL;
static double  s_ls_bestc_f  = 0.0;  /* its cost, res->value */
static int     s_ls_bestc_ok = 0;
static int     s_ls_sample_conv = GN_NONE;
static int     s_ls_bycost   = 0;

/* ONE PROCESS. The verdict of the convention check is a process's own (rank 0
 * takes the start-point samples), so in an MPI method the ranks could not agree
 * on how nl2sol ranks its points; with more than one process the verdict only
 * warns, and the ranking stays by ||R||^2 on every rank, as it always was. */
static int ls_one_process(const experiment_total *exp)
{
    return exp->execution.NPROC <= 1;
}

/* Per-evaluation trace. Diagnostics ONLY: it does not change a single result,
 * which is why it stays an environment variable and not an XML option. */
static int s_ls_trace = 0;           /* NL2SOL_TRACE */

/* The fewest evaluations an nl2sol search runs with, whatever its <evalmax>:
 * NL2SOL_pe raises a smaller limit to it (see the floor there). One step costs
 * 2 evaluations with the analytical Jacobian (dn2gb) and p+2 by finite
 * differences (dn2fb), and the floor is 100 of the first or 3 of the second. */
#define LS_NL2SOL_MIN_STEPS_GRAD 100L
#define LS_NL2SOL_MIN_STEPS_FD   3L
static long ls_nl2sol_evals_per_step(int p, int gradient)
{
    return gradient ? 2L : (long) p + 2L;
}
static long ls_nl2sol_min_evals(int p, int gradient)
{
    return ls_nl2sol_evals_per_step(p, gradient)
           * (gradient ? LS_NL2SOL_MIN_STEPS_GRAD : LS_NL2SOL_MIN_STEPS_FD);
}
/* Fortran entry (localsolver.f90, ssm_local_filters): a search whose share of
 * the evaluation budget left is below this floor is skipped, because nl2sol
 * would lift its cap back to the floor. gradient is 1 for dn2gb, 0 for dn2fb. */
long lsnl2solminevals_(int *p, int *gradient)
{
    return ls_nl2sol_min_evals(*p, *gradient);
}

void NL2SOL_pe(double *x0, int gradient, long *nevals, void *exp1,
               long maxevals, long iter, int *NPROC,
               void *(*fitnessfunction)(double*, void*))
{
    int i, counter;
    int *ui;
    int liv, lty, lv, n, p, one, printLevel;
    int *IV;
    double *TY, *B, *X, *V;
    experiment_total *exp;
    int evalaux;
    output_function *res;

    exp = (experiment_total *) exp1;

    one = 1;
    lty = 10;
	iter = 1e10;

    p = (*exp).test.bench.dim;

    {   /* Probe: learn size_r before allocating NL2SOL's work arrays. At the
         * start point, the method's like every point the search holds (natural,
         * or with <log_search> 1 the sampling space's, whose natural image the
         * objective gets: xn); on a private copy because nothing here may touch
         * the caller's start point. */
        double *x0_probe = (double *) malloc(p * sizeof(double)), *xn;
        memcpy(x0_probe, x0, p * sizeof(double));
        xn = hpcopt_eval_point(exp, x0_probe, p, "NL2SOL_pe (size_r probe, the method's point, before E)");
        hpcopt_check_box(exp, xn, p, "NL2SOL_pe (size_r probe at the start point)");

        setcomputeopt_(exp, 0, 1, 0, 0, 0); // only residual
        res = (output_function *) fitnessfunction(xn, (void *) exp);
        hpcopt_eval_point_release(x0_probe, xn);
        n = (res->size_r > 0) ? res->size_r : 0;
        deallocateoutputfunction_(res, exp1);

        free(x0_probe);
    }


    if (n == 0 || p == 0) {
        /* Without residuals NL2SOL can do nothing. It used to return
         * SILENTLY, so picking nl2sol on a benchmark that exposes no residuals
         * (parPE/PEtab, scalar VEP) amounted to running no local search at all
         * with no warning whatsoever. Warn once per process. */
        static int warned = 0;
        if (!warned) {
            warned = 1;
            fprintf(stderr,
                    "WARNING: nl2sol selected but the benchmark exposes no "
                    "residuals (size_r=%d, dim=%d): the local search is NOT run. "
                    "Use a gradient solver (nlopt.LBFGS/VAR1) or a derivative-free "
                    "one (dhc, nlopt.SBPLX).\n", n, p);
        }
        /* RESTORE THE FLAGS BEFORE LEAVING. Above, the evaluator was put in
         * "residuals only" mode to ask how many there are, and this function's
         * normal return undoes that at the end. This early return skipped it, so
         * after a benchmark without residuals the WHOLE subsequent global phase
         * kept evaluating through the residual path with compute_costfunction=0:
         * much more expensive on PEtab, and on AMIGO with llk it silently
         * changes the cost convention. */
        setcomputeopt_(exp, 1, 0, 0, 0, 0);
        return;
    }
    /* The probe is counted from here on (inner_ls_evals = 1 below), and so it
       is by the anytime record; residuals only, so it makes no row. */
    hpcopt_anytime_count(exp, ANYTIME_SITE_NL2SOL_PROBE);

    {   /* Which sizes the benchmark exposes, for auditing PEtab/VEP. */
        const char *diag = getenv("NL2SOL_DIAG");
        if (diag && *diag)
            fprintf(stderr, "[nl2sol-enter] size_r=%d dim=%d alg=%s\n",
                    n, p, gradient ? "dn2gb" : "dn2fb");
    }

    printLevel = 0;

    /* LIV must be at least 82 + 4*P */
    liv = 82 + 4 * p;
    IV = (int*) calloc(liv, sizeof(int));

    TY = (double*) calloc(2, sizeof(double));

    /* LV must be at least 105 + P*(N + 2*P + 21) + 2*N */
    lv = 105 + p * (n + 2 * p + 21) + 2 * n;
    V = (double*) calloc(lv, sizeof(double));

    X = (double*) malloc(p * sizeof(double));

    ui = (int*) calloc(2, sizeof(int));
    

    /* Initialize defaults via DIVSET (sets IV(1)=12) */
    divset_(&one, IV, &liv, &lv, V);

    /*=================================================================
     * IV settings (Fortran base-1 → C base-0: subtract 1)
     *
     * IV(14) = COVPRT  : covariance printing (0=off)
     * IV(15) = COVREQ  : covariance computation (0=none)
     * IV(17) = MXFCAL  : max function evaluations
     * IV(18) = MXITER  : max iterations
     * IV(19) = OUTLEV  : output level (0=full, 1=none)
     * IV(20) = PARPRT  : parameter printing (0=off)
     * IV(21) = PRUNIT  : print unit (0=suppress)
     * IV(22) = SOLPRT  : solution printing (0=off)
     * IV(23) = STATPR  : statistics printing
     * IV(24) = X0PRT   : initial x printing
     *=================================================================*/
    IV[14-1] = 0;   /* COVPRT = 0 (no covariance printing) */
    IV[15-1] = 0;   /* COVREQ = 0 (no covariance computation) */
    IV[17-1] = (int)maxevals; /* MXFCAL */
    IV[18-1] = (int)iter;     /* MXITER */
    IV[19-1] = 0;   /* OUTLEV = 0 (suppress iteration output) */
    IV[20-1] = 0;   /* PARPRT = 0 */
    IV[21-1] = 0;   /* PRUNIT = 0 (suppress print unit) */
    IV[22-1] = 0;   /* SOLPRT = 0 */
    IV[23-1] = 0;   /* STATPR = 0 */
    IV[24-1] = 0;   /* X0PRT  = 0 */
    /* RDREQ = 0: neither covariance nor regression diagnostics.
     * divset leaves it at 3. After converging, dg7itb.f:580 -> DF7DHB builds a
     * finite-difference Hessian by requesting the Jacobian ONCE PER PARAMETER.
     * Measured on B2 (p=116): ngcall=99 vs nfcall=1 with niter=0, i.e. the whole
     * local-search budget went into a covariance matrix nobody reads (COVPRT was
     * already 0). Note: COVPRT/COVREQ are NOT enough, line 580 only looks at
     * RDREQ. */
    IV[57-1] = 0;   /* RDREQ */

    /*=================================================================
     * V settings (Fortran base-1 → C base-0: subtract 1)
     *
     * V(32) = RFCTOL  : relative function convergence tol
     * V(33) = XCTOL   : x-convergence tolerance
     * V(34) = XFTOL   : false convergence tolerance
     * V(35) = LMAX0   : max 2-norm for first step
     * V(36) = LMAXS   : max reasonable step size AND initial step bound
     * V(37) = SCTOL   : singular convergence tolerance
     * V(42) = DLTFDC  : step for FD covariance
     * V(43) = DLTFDJ  : step for FD Jacobian (only dn2fb)
     *
     * NOTE: the V indices changed between NL2SOL v2.2 and ***SOL v2.3 (the one
     * linked here, see dv7dfl.f). In v2.2 DLTFDJ was V(36) and DLTFDC was V(40);
     * in v2.3 those slots are taken by LMAXS and D0INIT.
     *=================================================================*/
    /* V[32-1] = 1e-9;  */  /* RFCTOL - uncomment to override default */
    /* V[33-1] = 1e-9;  */  /* XCTOL  - uncomment to override default */
    V[34-1] = 1e-9;          /* XFTOL (false convergence tol) */
    /* NOTE: these two values were originally written believing they were
     * DLTFDJ and DLTFDC (NL2SOL v2.2 indices). In the v2.3 that is linked they
     * are in fact LMAXS (step bound / initial trust-region radius) and D0INIT
     * (initial value of the scale vector).
     *
     * Their values are KEPT because the A/B (job 8710946, AMIGO B2, dn2gb) shows
     * that removing them makes things WORSE: with LMAXS=3.1623e-4, 46% of the
     * points entering the local search improve; with the default LMAXS=1.0, 0%
     * improve, because the longer step reaches regions where AMIGO's sensitivity
     * fails and NL2SOL aborts with IV(1)=65 ("gradient could not be computed").
     * In other words they act de facto as a step limiter that makes the local
     * search viable on stiff problems. This stays as a DELIBERATE bound, not as
     * a finite-difference step. */
    V[36-1] = 3.1623e-4;     /* LMAXS  (step bound; NOT DLTFDJ) */
    V[40-1] = 0.0046;        /* D0INIT (initial scale; NOT DLTFDC) */

    ui[1] = printLevel;

    /* Bounds: B is (2,P) column-major → B[0]=LB[0], B[1]=UB[0], ... The
     * method's box: [lb, ub], or with <log_search> 1 the sampling box NL2SOL then
     * searches (the same space as the global method). */
    B = (double*) malloc(2 * p * sizeof(double));
    counter = 0;

    {
        const double *mlo = exp->test.bench.min_dom, *mhi = exp->test.bench.max_dom;
        hpcopt_sampling_method_box(exp->test.bench.sampling, &mlo, &mhi);
        for (i = 0; i < p; ++i) {
                B[counter++] = mlo[i];
                B[counter++] = mhi[i];
                X[i] = x0[i];
        }
    }



    /*=================================================================
     * LOCAL-SEARCH STOPPING CRITERIA
     *
     * The local search does NOT stop on iterations. It stops on one of these
     * three, all counted in EVALUATIONS or in time:
     *
     *   1. LOCAL evaluation limit .......... <evalmax> from the XML
     *      (local_options). This is the local solver's own parameter. The
     *      calcr_/calcj_ guard watches it against exp->execution.inner_ls_evals,
     *      which counts ALL calls to the objective: residuals and Jacobians
     *      alike.
     *   2. Global method time .............. exp->test.maxtime, via ls_budget.
     *   3. Global method evaluations ....... exp->execution.maxfunevals, idem.
     *
     * Not 3 for saCeSS and COSHADE, whose <maxevaluation> is the run's total
     * over all ranks (ls_budget.c, budget_count_*): a search of theirs is never
     * cut by it. ssm_local_filters (localsolver.f90) lowers the <evalmax> it
     * hands over to the rank's share of the evaluations left, before the search
     * starts, and skips the search when that share is below the floor below.
     *
     * IV(MXITER) is left at 1e10 on purpose: it does NOT stop on iterations.
     * This block used to reason in "minimum iterations" and then convert them to
     * evaluations, which mixed the two units and suggested that the XML's
     * <evalmax> was an iteration limit. Everything here is in evaluations, which
     * is what is actually counted.
     *=================================================================*/
    s_ls_evalmax = 0;   /* by default the XML's <evalmax> rules */

    {
        /* Minimum floor, just so the local search gets to do something useful.
         *
         * The cost of ONE step depends on the solver:
         *   dn2gb: 2 evaluations (1 residual + 1 analytical Jacobian).
         *   dn2fb: p+2, because it builds the Jacobian by perturbing every
         *          parameter (dn2fb.f:35-37; those calls go to IV(NGCALL)).
         *
         * The XML's <evalmax> is fixed and does not depend on the dimension, so
         * on large problems it falls below a SINGLE step: measured on B2 with
         * dn2fb (p=116, evalmax=100) it did not complete even one Jacobian. */
        const long MIN_STEPS_GRAD = LS_NL2SOL_MIN_STEPS_GRAD; /* min steps with analytical Jacobian */
        const long MIN_STEPS_FD   = LS_NL2SOL_MIN_STEPS_FD;   /* min complete Jacobians for dn2fb */

        long evals_per_step = ls_nl2sol_evals_per_step(p, gradient);
        long min_evals  = ls_nl2sol_min_evals(p, gradient);

        if (maxevals < min_evals) {
            static int warned_ev = 0;
            if (!warned_ev) {
                warned_ev = 1;
                fprintf(stderr,
                        "WARNING: <evalmax>=%ld is not enough for nl2sol.%s with dim=%d: "
                        "one step costs %ld evaluations, so it would not even cover %ld. "
                        "Raising the local limit to %ld evaluations. Adjust <evalmax> "
                        "in the XML for a different budget.\n",
                        maxevals, gradient ? "dn2gb" : "dn2fb", p,
                        evals_per_step, gradient ? MIN_STEPS_GRAD : MIN_STEPS_FD,
                        min_evals);
            }
            maxevals = min_evals;
            s_ls_evalmax = maxevals;     /* what the calcr_/calcj_ guard watches */
        }

        /* MXFCAL is NL2SOL's cap on CALCR calls. Our counter also includes the
         * CALCJ ones, so the effective limit is always set by the guard; MXFCAL
         * is left above it so it does not cut in first on its own with a
         * criterion different from ours. */
        IV[17-1] = (int) maxevals;
    }

    /* Start at 1, not 0: the size_r probe above already ran ONE evaluation of
     * this benchmark (at the start point, same objective calcr_/calcj_ call) that
     * was previously not counted anywhere (defect L3). It shares the same
     * counter calcr_/calcj_ use for both the per-search MXFCAL-style guard
     * below and the total handed back through *nevals a few lines down, so
     * crediting it here makes both exactly one evaluation higher, matching
     * what actually ran, with no separate bookkeeping needed. */
    (*exp).execution.inner_ls_evals = 1;
    /* Arm the smart-stopping guard for this local search (time + eval budget). */
    ls_budget_reset((long) maxevals);

    /* Per-local-search state. */
    {
        const char *tr = getenv("NL2SOL_TRACE");
        s_ls_trace = (tr && *tr && *tr != '0') ? 1 : 0;
    }
    s_ls_trace_i = 0;
    s_ls_best_ok = 0;
    s_ls_best_f  = 0.0;
    s_ls_p       = p;
    free(s_ls_best_x);
    s_ls_best_x  = (double *) malloc(p * sizeof(double));
    s_ls_bestc_ok = 0;
    s_ls_bestc_f  = 0.0;
    free(s_ls_bestc_x);
    s_ls_bestc_x  = (double *) malloc(p * sizeof(double));
    s_ls_bycost   = ls_one_process(exp);
    {   /* the classes whose residual-mode value is the cost: calcr_ samples
           the convention at every evaluation while the verdict is open (ls_gn.c) */
        const int conv = ls_gn_convention(exp->test.bench.type);
        s_ls_sample_conv = (s_ls_bycost && (conv == GN_HALF_SSQ || conv == GN_NORM)) ? conv : GN_NONE;
    }


    if (gradient) {
        dn2gb_(&n, &p, X, B, IV, &liv, &lv, V, ui, TY, exp1, NPROC, fitnessfunction);


    } else {
        dn2fb_(&n, &p, X, B, IV, &liv, &lv, V, ui, TY, exp1, NPROC, fitnessfunction);
		

    }


    {   /* Diagnostics: why NL2SOL stopped. IV(1): 3-6 convergence, 7 singular,
         * 8 false, 9 evaluation limit, 10 iteration limit. */
        const char *diag = getenv("NL2SOL_DIAG");
        if (diag && *diag)
            fprintf(stderr, "[nl2sol] alg=%s grad=%d n=%d p=%d MXFCAL=%d -> IV(1)=%d "
                    "niter=%d nfcall=%d ngcall=%d inner=%d\n",
                    gradient ? "dn2gb" : "dn2fb", gradient,
                    n, p, IV[17-1], IV[1-1], IV[31-1], IV[6-1],
                    IV[30-1], (int) exp->execution.inner_ls_evals);
    }

    /* THE BEST POINT THE SEARCH EVALUATED IS WHAT IT RETURNS, whatever ended it.
     * Our budget interrupt (STOP1 in dn2gb.f:141 / dn2fb.f:127) does an
     * immediate RETURN, and at that moment X is the TRIAL point being evaluated:
     * it can be worse than the entry point, or one where the simulation fails
     * outright (IV(1) 1 or 2 = cut off midway). And NL2SOL's own exits do not
     * always leave its best point in X either: on singular convergence
     * (IV(1) = 7) X can be the step of length LMAXS it recomputed for the
     * singular-convergence test, a point it never evaluated -- eckerle4 from
     * (7.08, 13.1, 326.6), on the plateau where the Gaussian misses the data:
     * the start 0.69970, one trial 1.38560, and X at 1.64618, 2.35 times the
     * start (finding B of the NIST verification, 2026-10-23: 311 of the 11 796
     * searches of a 10-s eSS run on eckerle4 handed back a worse point, by up to
     * 12.1 times the start's value above it). The method accepts a local solution only where it improves, so such a
     * search was wasted rather than harmful; it is now never worse than its
     * start, which is the first point it evaluates. calcr_ keeps the best point
     * by ||R||^2, the cost's own order wherever the class's convention holds,
     * and where NL2SOL ends at it the copy below changes nothing (the same
     * doubles).
     *
     * WHERE THE CONVENTION IS BROKEN (ls_gn_offset_broken, a one-process run),
     * NL2SOL minimised 0.5*||R||^2 and not the cost -- PEtab_PL_v4_0_0 with the
     * deployed glue: the 0.5*sum(log(2*pi*sigma^2)) of estimated noise
     * parameters -- so neither its last trial point nor the point it converged
     * to is the one the method wants: the point of the search with the lowest
     * COST is returned, whatever ended the search (calcr_ keeps it; the method
     * still accepts it only where the cost improves). Where it holds, nothing
     * here changes. */
    if (s_ls_bycost && ls_gn_offset_broken() && s_ls_bestc_ok) {
        memmove(X, s_ls_bestc_x, p * sizeof(double));
        if (s_ls_trace)
            fprintf(stderr, "[nl2sol-bestx] IV(1)=%d: the residual convention is broken: returning the "
                    "point of lowest cost seen (%.10g)\n", IV[1-1], s_ls_bestc_f);
    } else if (s_ls_best_ok) {
        if (s_ls_trace && memcmp(X, s_ls_best_x, p * sizeof(double)) != 0)
            fprintf(stderr, "[nl2sol-bestx] IV(1)=%d: returning the best point "
                    "seen (||R||^2=%.10g) instead of NL2SOL's X\n",
                    IV[1-1], s_ls_best_f);
        memmove(X, s_ls_best_x, p * sizeof(double));
    } else {
        /* NOTHING EVALUATED, so nothing to return but the start, as it came. X
           is the start already wherever NL2SOL could not move without an
           evaluation (a first calcr_ stopped or not evaluable); this is for
           the X a non-finite trial point (calcr_'s guard) would otherwise hand
           the method, which is no point at all. */
        memmove(X, x0, p * sizeof(double));
    }

    *nevals = *nevals + exp->execution.inner_ls_evals;

    setcomputeopt_(exp, 1, 0, 0, 0, 0);

    memmove(x0, X, p * sizeof(double));

    free(B);
    free(X);
    free(IV);
    free(V);
    free(ui);
    free(TY);
}

/**
 * @brief this method configures all the parameters to call nl2sol local solver
 * @param exp experiment_total struct, the main struct of program.
 * @param idp parallel identification number.
 * @return void function pointer of evaluation function of the selected
 * benchmark.
*/
/* MIND THE TYPES: localsolver.f90 passes local_solver_vars%evals_per_iter,
 * which is a 4-byte INTEGER (scattersearchtypes.f90:40), not INTEGER(C_LONG).
 * Declaring it `long *` here reads 4 bytes of garbage in the high half: the cast
 * to int for MXFCAL masked the problem, but any 64-bit comparison against
 * maxevals gave a huge value. `iter` IS INTEGER(C_LONG). */
/* Residual-based solvers (nl2sol, fides.gn) assume that the cost the global
 * algorithm minimises IS the sum of squares of the residuals handed to them. If
 * it is not, they minimise A DIFFERENT FUNCTION from the one being evaluated,
 * and silently so: every local search "improves" something eSS knows nothing
 * about.
 *
 * This is not hypothetical. AMIGO picks its cost function AT RUN TIME from the
 * model's PEcost_type field (benchmark_functions_SystemBiology.c:259):
 *
 *     lsq :  cost = sum( ((y_sim - y_obs) * Q)^2 )    <- MULTIPLIES by Q
 *     llk :  cost = sum( ((y_sim - y_obs) / Q)^2 )    <- DIVIDES by Q
 *
 * but calcramigo_ (AMIGO_pe.c:43) and calcjamigo_ (:128) build residuals and
 * Jacobian ALWAYS with the lsq convention. Under `llk` the difference is not a
 * global scale factor: it is Q^4 at EACH data point, so it is not even
 * monotonic -- lowering sum((d*Q)^2) can raise sum((d/Q)^2).
 *
 * Measured with validation/test_amigo_integrity.py: nfkb, B2, B3, B4, B5 and B6
 * satisfy cost == sum(r^2), i.e. they use lsq. B1 could not be measured (its
 * evaluation exceeds the harness time limit). Today the risk is theoretical for
 * the known benchmarks and real for any new model that comes with llk.
 *
 * And a PEtab problem that ESTIMATES its noise parameters (PEtab_PL_v4_0_0)
 * breaks the HALF_SSQ convention the same silent way: its cost is
 * 0.5 sum(r^2) + 0.5 sum(log(2 pi sigma^2)) with sigma a function of x, which
 * nl2sol and fides.gn do not see -- they push sigma up -- and the cost goes
 * negative where they cannot follow it (negative-cost audit 2026-10-23).
 *
 * WHAT IS COMPARED. At the start point of a residual-solver search, while the
 * verdict is open (ls_gn_offset_needed), the cost in cost-only mode and the
 * residuals in residual mode, at the same point -- two dedicated evaluations,
 * which the method does not count, with the class's convention judged by
 * ls_gn_offset_sample (ls_gn.c): SSQ/NORM, the cost is sum(r^2) / ||R|| within
 * 5 % at every sample; HALF_SSQ, cost - 0.5 sum(r^2) is the same constant at
 * every sample. The cost is asked for ALONE because that is the only mode in
 * which AMIGO computes it: with residuals asked for, benchmark_amigo_dl.c
 * returns sum(r^2) as the value, so the single (cost and residuals) evaluation
 * this used to make compared sum(r^2) with itself and could never see an AMIGO
 * model on llk. At most LS_GN_OFFSET_TRIES tries per process (ls_gn_offset_try),
 * counted whether or not they give a sample, so at most 4 x LS_GN_OFFSET_SAMPLES
 * evaluations over the whole run. In a one-process run nl2sol also samples
 * HALF_SSQ and NORM at its own evaluations (calcr_, at no cost), so there a
 * broken convention is seen within the first search; only the start points,
 * far apart, close the verdict as holding. It does NOT abort: it warns, once
 * (ls_gn_offset_warn), and from then on, in a one-process run, NL2SOL_pe
 * returns the point of each search with the lowest cost (ls_gn_offset_broken).
 *
 * Rank 0 only, as before. In saCeSS rank 0 searches nothing, so the check is
 * the sequential methods' (ScatterSearch, shade); in eSSm, aCeSS_dist and CeSS
 * rank 0 searches like the other ranks and is the one that checks. With more
 * than one process the verdict only warns: nl2sol's ranking stays by ||R||^2
 * on every rank (ls_one_process), so the ranks keep one rule. */
static void ls_check_residual_convention(experiment_total *exp,
                                         void *(*fitnessfunction)(double*, void*),
                                         double *x0)
{
    output_function *res;
    double f = 0.0, ssq = 0.0, ref = 0.0, got = 0.0, *xn;
    int i, n, pass, have_f = 0, have_r = 0;
    const int conv = ls_gn_convention(exp->test.bench.type);

    if (exp->execution.idp != 0) return;     /* see above: rank 0 */
    if (conv == GN_NONE || !ls_gn_offset_try()) return;

    n = exp->test.bench.dim;

    xn = hpcopt_eval_point(exp, x0, n, "ls_check_residual_convention (the method's point, before E)");
    hpcopt_check_box(exp, xn, n, "ls_check_residual_convention (start point)");
    /* pass 0: the cost alone; pass 1: the residuals */
    for (pass = 0; pass < 2; pass++) {
        setcomputeopt_(exp, pass == 0, pass == 1, 0, 0, 0);
        res = (output_function *) fitnessfunction(xn, (void *) exp);
        if (res == NULL) continue;
        if (pass == 0) {
            f = res->value;
            have_f = 1;
        } else if (res->R != NULL && res->size_r > 0) {
            for (i = 0; i < res->size_r; i++) ssq += res->R[i] * res->R[i];
            have_r = 1;
        }
        deallocateoutputfunction_(res, exp);
    }
    hpcopt_eval_point_release(x0, xn);
    setcomputeopt_(exp, 1, 1, 0, 0, 0);      /* the mode this check has always left behind */

    if (!have_f || !have_r) return;
    if (ls_gn_offset_sample(conv, f, ssq, &ref, &got) == LS_GN_OFFSET_BROKEN)
        ls_gn_offset_warn(conv, exp->test.bench.type, ref, got, "the start point of a search");
}


void callnl2sol_(void * exp1_, void *(*fitnessfunction)(double*, void*),
         double *x0, long *neval, int *maxevals, long *iter, int *NPROC, int *opt) {
    experiment_total *exp1;

    exp1 = (experiment_total *) exp1_;  
    ls_check_residual_convention(exp1, fitnessfunction, x0);
    NL2SOL_pe(x0, *opt, neval, exp1, (long) *maxevals, *iter, NPROC,fitnessfunction);
	


}

int calcr_(int *n, int *p, double *x, int *nf, double *r__, int *lty,
           double *ty, void* exp1, int *stop, int *NPROC,
           void *(*fitnessfunction)(double*, void*))
{
    int i;
    experiment_total *exp = (experiment_total *) exp1;
    output_function *res;
    double *xn;

    /* A TRIAL POINT THAT IS NOT A POINT IS NEITHER EVALUATED NOR COUNTED: the
     * search ends here, and NL2SOL_pe hands back the best point it evaluated.
     *
     * WHERE IT COMES FROM. NL2SOL's Levenberg-Marquardt step (DL7MST, called by
     * DL7MSB from DG7ITB) estimates the smallest singular value of the
     * triangular factor of the scaled Jacobian with DL7SVN, which tests for a
     * diagonal entry that is exactly zero and divides by any other. A Jacobian
     * whose columns are not zero but sit at the bottom of the double range --
     * gauss1-3 with a Gaussian term centred far outside the data, b7 = 1622,
     * b8 = 51.6: exp(-(x - b7)^2/b8^2) is 1e-307 at x = 250 and underflows
     * to 0 below, so the columns of b6, b7 and b8 hold subnormals and zeros --
     * gives diagonal entries near 1e-305: B / L(j,j) overflows to Inf, Inf * 0
     * is NaN, and the step, so the trial point, is NaN in every coordinate
     * (traced with FE_INVALID trapped: the first invalid operation is in
     * DL7SVN, 2026-11-13). An exactly zero column does not do it: DL7SVN
     * returns 0 for it and the step is finite (gauss1 with b4 = 600, b5 = 5:
     * singular convergence, IV(1) = 7). Before this guard the NaN point went to
     * the objective, which the NIST port answers "not evaluable" (NF = 0);
     * NL2SOL shortened the step -- NaN again -- and the search spent its whole
     * budget there and returned its start point (finding A of the NIST
     * verification, 2026-10-23: every run of gauss1-3 and mgh10 with eSS +
     * nl2sol.dn2gb, ~200 evaluations a search). Nothing a search could still
     * do from there: NL2SOL keeps proposing the step it built from the same
     * factor. The guard is the wrapper's; PORT itself is not edited. */
    {
        int k_, nonfinite = 0;
        for (k_ = 0; k_ < *p; k_++)
            if (!isfinite(x[k_])) nonfinite++;
        if (nonfinite > 0) {
            static int warned_nf = 0;
            if (!warned_nf) {
                warned_nf = 1;
                fprintf(stderr, "WARNING: nl2sol proposed a trial point that is not finite (%d of %d "
                        "coordinates): it is not evaluated and the search ends at the best point it "
                        "evaluated (said once per process).\n", nonfinite, *p);
            }
            *stop = 1;
            return 1;
        }
    }

    /* Check eval limit and the global time/eval budget — signal NL2SOL to stop */
	if (exp->execution.inner_ls_evals >= (s_ls_evalmax > 0 ? s_ls_evalmax
	                                     : exp->methodScatterSearch->loptions->evalmax)
	    || ls_budget_stop(exp1, LS_T_SAFETY)) {
			*stop = 1;
			return 1;
	}


    setcomputeopt_(exp, 0, 1, 0, 0, 0);

    exp->execution.inner_ls_evals++;
    /* x is NL2SOL's iterate, in the method's coordinates (with <log_search> 1 the
       sampling space's); the residuals are taken at its natural image xn. */
    xn = hpcopt_eval_point(exp, x, exp->test.bench.dim, "calcr_ (the method's point, before E)");
    hpcopt_check_box(exp, xn, exp->test.bench.dim, "calcr_ (nl2sol residuals)");
    res = (output_function *) fitnessfunction(xn, (void *) exp);
    hpcopt_eval_point_release(x, xn);
    hpcopt_anytime_eval(exp, exp, res->value, ANYTIME_SITE_NL2SOL_R);   /* counted, residual mode */

    /* r__ has *n slots, the ones NL2SOL reserved from the size_r of the FIRST
     * evaluation. Copying res->size_r without checking overflows if the
     * benchmark returns more (B6 only knows its residual count after evaluating),
     * and leaves a stale tail if it returns fewer. Same family of defect as the
     * calcramigo_ overflow fixed in 8a45b41. */
    if (res->size_r != *n) {
        static int warned_n = 0;
        if (!warned_n) {
            warned_n = 1;
            fprintf(stderr, "WARNING: calcr_ expected %d residuals and the benchmark "
                    "returned %d. The common ones are copied; the rest of r__ is "
                    "zeroed so no data from the previous evaluation is left.\n",
                    *n, res->size_r);
        }
    }
    /* Point status, read from what the benchmark returned and BEFORE r__ is
     * touched: calcramigo_ writes DBL_MAX into the residuals of the experiment
     * whose integration failed (AMIGO_pe.c:39). That vector is not an
     * evaluation, it is a penalty, and ||R||^2 overflows to +inf. No residuals
     * at all is no evaluation either. */
    {
        int nbad = 0, k;
        int ncopy = (res->size_r < *n) ? res->size_r : *n;
        int failed;
        double f = 0.0;
        for (k = 0; k < ncopy; k++) {
            double v = res->R[k];
            if (!(v > -DBL_MAX && v < DBL_MAX)) nbad++;   /* NaN, inf or DBL_MAX */
            else f += v * v;
        }
        failed = (res->size_r <= 0 || nbad > 0);

        if (s_ls_trace) {
            double dx = 0.0;
            int nanx = 0;
            for (k = 0; k < s_ls_p; k++) {
                if (x[k] != x[k]) { nanx++; continue; }
                if (s_ls_best_ok) {
                    double d = fabs(x[k] - s_ls_best_x[k]);
                    if (d > dx) dx = d;
                }
            }
            fprintf(stderr, "[calcr] i=%ld nf=%d nanx=%d nbad=%d f=%.10g dxmax_vs_best=%.3e\n",
                    ++s_ls_trace_i, *nf, nanx, nbad, nbad ? INFINITY : f, dx);
        }

        if (failed) {
            /* NOT AN EVALUATION: NF = 0, AND r__ LEFT EXACTLY AS IT WAS. NF = 0
             * is NL2SOL's own "R cannot be computed at X" (dn2gb.f and dn2fb.f:
             * IF (NF .GT. 0) ... ELSE IV(TOOBIG) = 1), and PORT's contract is to
             * "simply set NF to 0 and return": r__ is the array in which NL2SOL
             * keeps the residuals of the point it is at, and it records which
             * evaluation they came from (IV(NF1), drn2gb.f) only for a successful
             * one. After a failed trial it still takes r__ for the accepted
             * point's residuals: asked for the Jacobian there (NF1 == NFGCAL) it
             * copies r__ into RD and steps from it. This function used to copy
             * the failed vector in first, so that step was built from DBL_MAX and
             * came out NaN -- measurement V, 2026-10-21, AMIGO B4 with eSS +
             * nl2sol.dn2gb: [calcr] nf=13 nbad=156, [calcj] nf_in=12, then every
             * iterate NaN, 1098 of the search's 1147 residual calls wasted until
             * MXFCAL ended it, and ERROR[60] on x[0] = -nan with HPCOPT_CHECK_BOX=1.
             * (NL2SOL's own RLIMIT test sets TOOBIG for such a vector anyway, which
             * is why NF = 0 alone changed nothing.) Not the best point either. */
            *nf = 0;
        } else {
            for (i = 0; i < ncopy; i++) r__[i] = res->R[i];
            for (i = ncopy; i < *n; i++) r__[i] = 0.0;
            /* THE BEST POINT, BY ||R||^2, as it always was: the cost's own order
             * wherever the class's convention holds (SSQ; HALF_SSQ with a
             * constant offset; NORM, sqrt being monotone). */
            if (s_ls_best_x && (!s_ls_best_ok || f < s_ls_best_f)) {
                s_ls_best_ok = 1;
                s_ls_best_f  = f;
                memmove(s_ls_best_x, x, (size_t) s_ls_p * sizeof(double));
            }
            /* AND BY THE COST, res->value, which the residual-mode evaluation
             * reports for PEtab (parPE's own cost of the point) and VEP (the
             * Python cost); a value that is not finite is never the best. Kept
             * at every evaluation, read only where the convention is found
             * broken (NL2SOL_pe): there the smaller ||R||^2 can be the WORSE
             * cost -- PEtab_PL_v4_0_0, whose cost carries the
             * 0.5 sum(log(2 pi sigma^2)) of estimated noise parameters -- and a
             * verdict that comes in the middle of a search still finds every
             * point of it ranked. */
            if (s_ls_bestc_x && res->value > -DBL_MAX && res->value < DBL_MAX
                && (!s_ls_bestc_ok || res->value < s_ls_bestc_f)) {
                s_ls_bestc_ok = 1;
                s_ls_bestc_f  = res->value;
                memmove(s_ls_bestc_x, x, (size_t) s_ls_p * sizeof(double));
            }
            /* THE CONVENTION, SAMPLED HERE, at no cost, where the residual-mode
             * value is the cost (HALF_SSQ, NORM; NL2SOL_pe sets
             * s_ls_sample_conv in a one-process run), while the verdict is
             * open: a broken one is seen within the first search instead of at
             * the start of the second. These samples break, they never close
             * (ls_gn_offset_probe, ls_gn.c). The whole vector or no sample. */
            if (s_ls_sample_conv != GN_NONE && res->size_r == *n && ls_gn_offset_needed()) {
                double ref = 0.0, got = 0.0;
                if (ls_gn_offset_probe(s_ls_sample_conv, res->value, f, &ref, &got) == LS_GN_OFFSET_BROKEN)
                    ls_gn_offset_warn(s_ls_sample_conv, exp->test.bench.type, ref, got, "an nl2sol evaluation");
            }
        }
    }

    deallocateoutputfunction_(res, exp1);
    return 1;
}

int calcj_(int *n, int *p, double *x, int *nf, double *dr__,
           int *lty, double *ty, void *exp1, int *stop, int *NPROC,
           void *(*fitnessfunction)(double*, void*))
{
    int i;
    experiment_total *exp = (experiment_total *) exp1;
    output_function *res;
    double *xn;

    /* A point that is not finite: no Jacobian either (see calcr_). NL2SOL asks
       for one only at a point whose residuals it accepted, so this never fires
       after calcr_'s guard; it is here so that no NaN reaches the objective by
       either door. */
    {
        int k_;
        for (k_ = 0; k_ < *p; k_++)
            if (!isfinite(x[k_])) {
                *stop = 1;
                return 1;
            }
    }

    /* Check eval limit and the global time/eval budget — signal NL2SOL to stop --
       and, a Jacobian being the costly evaluation, the time the last one took:
       none is started that would end past <maxtime> (ls_budget_deriv_refuse). */
	if (exp->execution.inner_ls_evals >= (s_ls_evalmax > 0 ? s_ls_evalmax
	                                     : exp->methodScatterSearch->loptions->evalmax)
	    || ls_budget_stop(exp1, LS_T_SAFETY)
	    || ls_budget_deriv_refuse(exp1, LS_DERIV_JACOBIAN)) {
			*stop = 1;
			return 1;
	}
	
    /* The Jacobian is taken at x itself, the point calcr_ took the residuals
     * at. Until 2026-10 the search was translated and this was the one
     * evaluation that forgot to undo it (d8b5854): NL2SOL received residuals
     * and a Jacobian from two different points -- IV(1)=65 on parPE, false
     * convergence on VEP and B6. With <log_search> 1 both are taken at E(x),
     * the same natural image calcr_ evaluates, and the Jacobian is turned into
     * the one NL2SOL works with, d r / d y, below. */

    setcomputeopt_(exp, 0, 0, 1, 0, 0);

    exp->execution.inner_ls_evals++;
    xn = hpcopt_eval_point(exp, x, exp->test.bench.dim, "calcj_ (the method's point, before E)");
    hpcopt_check_box(exp, xn, exp->test.bench.dim, "calcj_ (nl2sol Jacobian)");
    res = (output_function *) fitnessfunction(xn, (void *) exp);
    ls_budget_deriv_done(LS_DERIV_JACOBIAN);
    hpcopt_eval_point_release(x, xn);
    hpcopt_anytime_eval(exp, exp, res->value, ANYTIME_SITE_NL2SOL_J);   /* counted, Jacobian mode */

    if (res->size_j > 0) {
        /* dr__ has n*p slots. Same care as in calcr_: copying size_j blindly
         * overflows if the benchmark returns a larger Jacobian. */
        long ncell = (long) (*n) * (long) (*p);
        long ncopy = (res->size_j < ncell) ? (long) res->size_j : ncell;
        if ((long) res->size_j != ncell) {
            static int warned_j2 = 0;
            if (!warned_j2) {
                warned_j2 = 1;
                fprintf(stderr, "WARNING: calcj_ expected a Jacobian of %ld cells "
                        "(%d x %d) and the benchmark returned %d. The common ones are copied.\n",
                        ncell, *n, *p, res->size_j);
            }
        }
        /* A JACOBIAN THAT IS NOT ONE is no evaluation either: a cell that is NaN,
           infinite or DBL_MAX (the sensitivities failed where the residuals did
           not) is NF = 0, as calcr_ says for its vector -- *nf is IV(NFGCAL), and
           dn2gb.f turns IV(NFGCAL) = 0 into IV(TOOBIG) -- with NL2SOL's array left
           as it was, calcr_'s contract. */
        int jfailed = 0;
        for (long k = 0; k < ncopy && !jfailed; k++)
            if (!(res->J[k] > -DBL_MAX && res->J[k] < DBL_MAX)) jfailed = 1;
        if (jfailed) {
            *nf = 0;
        } else {
            for (long k = 0; k < ncopy; k++) dr__[k] = res->J[k];
            for (long k = ncopy; k < ncell; k++) dr__[k] = 0.0;
            /* <log_search> 1: the benchmark differentiated with respect to x and
               NL2SOL steps in y, so column j times dx_j/dy_j (= exp(y_j) for a log
               variable), the chain rule. Nothing in the natural variant. */
            hpcopt_sampling_jacobian_to_method(exp->test.bench.sampling, x, dr__, *n);
        }
    } else {
        /* Without a Jacobian, dr__ cannot be written. It used to be left
         * UNTOUCHED and NL2SOL carried on with a stale or zeroed Jacobian,
         * silently. NL2SOL's own protocol is used: *nf is IV(NFGCAL), and
         * dn2gb.f:151 checks IF (IV(NFGCAL).EQ.0) IV(TOOBIG)=1 -> IV(1)=65. */
        *nf = 0;
        {
            static int warned_j = 0;
            if (!warned_j) {
                warned_j = 1;
                fprintf(stderr,
                        "WARNING: nl2sol.dn2gb asked for a Jacobian and there is none "
                        "(size_j=0): either the benchmark exposes no sensitivities, or the "
                        "sensitivity failed at this point (J zero or non-finite). NL2SOL is "
                        "signalled with NF=0; if this is the initial point it will abort "
                        "with IV(1)=65. Use nl2sol.dn2fb, which builds the Jacobian by "
                        "finite differences.\n");
            }
        }
    }

    /* Diagnostics: NL2SOL passes IV(NFGCAL) as *nf and then checks
     * IF (IV(NFGCAL).EQ.0) IV(TOOBIG)=1 -> IV(1)=65. Shows who sets it to 0 and
     * whether the Jacobian arrives empty or non-finite. */
    {
        const char *diag = getenv("NL2SOL_DIAG");
        if (diag && *diag) {
            int nfin = 0, njnan = 0;
            for (i = 0; i < res->size_j; i++)
                if (res->J[i] != res->J[i] || res->J[i] > 1e300 || res->J[i] < -1e300) njnan++;
                else if (res->J[i] != 0.0) nfin++;
            fprintf(stderr, "[calcj] nf_in=%d size_j=%d nozero=%d non_finite=%d\n",
                    *nf, res->size_j, nfin, njnan);
        }
    }

    deallocateoutputfunction_(res, exp1);

    return 1;
}


void initlocalsolvervarsess_(void* exp1_){
    experiment_total *exp1;
    local_solver *local_s;

    exp1 = (experiment_total *) exp1_;    
    local_s = exp1->ls;
    local_s->counter = 0;
    local_s->total_local = 0.0;
    local_s->sucess_local = 0.0;
    local_s->state_ls = 0;
    local_s->sucess_interval = 0;
    local_s->num_ls = 0;
}


void addlocalscounteress_(void* exp1_){
    experiment_total *exp1;
    local_solver *local_s;

    exp1 = (experiment_total *) exp1_;    
    local_s = exp1->ls;
    local_s->counter++;
}


void setentervalueess_( void *exp1_, double *fval){
    experiment_total *exp1;
    local_solver *local_s;

    exp1 = (experiment_total *) exp1_;    
    local_s = exp1->ls;
    
    (*local_s).enter_value = *fval;
}




/* The point entering a local solver comes from the eSS refset and MUST lie
 * inside the problem box. FIDES is the only one that validates it: it aborts
 * with exceeded_boundary at the initial point. NLopt and CMA-ES do not look (they
 * clamp silently), so if the refset carries out-of-box points it goes unnoticed.
 * This check makes it visible on all three paths. Enabled with HPCOPT_BOUNDCHK=1
 * and line-capped so it does not flood the log. */
static void ls_bound_check(const char *who, experiment_total *exp1,
                           const double *x0, const double *XL, const double *XU)
{
    static int nlines = 0;
    const char *flag = getenv("HPCOPT_BOUNDCHK");
    int i, n, outside = 0;

    if (flag == NULL || *flag != '1') return;

    n = exp1->test.bench.dim;
    for (i = 0; i < n; i++) {
        /* !(XL <= x0 <= XU), the test hpcopt_check_box makes: a NaN, which every
           comparison answers false, is outside too. `x0 < XL || x0 > XU` let a
           start point with a NaN through unreported. */
        if (!(x0[i] >= XL[i] && x0[i] <= XU[i])) {
            outside++;
            if (nlines < 40) {
                nlines++;
                fprintf(stderr, "BOUNDCHK[%s] i=%d x0=%.17g XL=%.17g XU=%.17g\n",
                        who, i, x0[i], XL[i], XU[i]);
            }
        }
    }
    if (outside > 0)
        fprintf(stderr, "BOUNDCHK[%s] %d/%d components outside the box\n",
                who, outside, n);
    fflush(stderr);
}


/* --- BEGIN ls_box (extracted by validation/run_all_tests.sh) ---
 *
 * THE COORDINATES OF A DERIVATIVE-FREE LOCAL SEARCH: the box, scaled to width 1.
 *
 *     d = (x - x0) / (XU - XL),   in [(XL - x0)/w, (XU - x0)/w],
 *
 * per coordinate, anchored at the start x0 (on [XL, XU]) so that d = 0 gives back
 * x0 itself -- in (x - XL)/w a box like PLANG's [-1e24, 2] holds the start to 1e8
 * -- and the point x0 + w*d put back on [XL, XU], which the product can leave by
 * an ulp. XL/XU are the method's box: [lb, ub], or with <log_search> 1 the
 * sampling box, and x the method's point, which the evaluation then takes to
 * natural coordinates (E) like every other.
 *
 * WHY. A search that steps in the method's own coordinates takes the same step
 * in a coordinate a millionth of a unit wide as in one a million units wide,
 * unless every one of its tests and steps is per coordinate. CMA-ES's
 * termination tests are absolute (its condition-number test stopped every
 * search at generation 0 on AMIGO B2, widths 1.03e-4 to 5.6e7: callcmaes_), and
 * NLopt's PRAXIS takes ONE step size, the smallest of the per-coordinate ones
 * (callnlopt_dfo). In box units every coordinate is one wide and an absolute
 * tolerance is a fraction of the box.
 *
 * A coordinate whose bounds coincide is not a coordinate of the search: it
 * keeps its value and the search runs over the m others (c-cmaes' boundary
 * transformation ended the process on lb == ub, BOBYQA refuses XL == XU). */
typedef struct {
    int     m;        /* the free coordinates: the dimension of the search       */
    int    *idx;      /* idx[j]: the method's coordinate of search coordinate j  */
    double *w;        /* XU - XL of each                                         */
    double *lo, *hi;  /* the search box: (XL - x0)/w and (XU - x0)/w             */
} ls_box_t;

/* x0 is the anchor, inside [XL, XU] (the caller clamps it). 0, or -1 when out of
   memory. */
static int ls_box_make(ls_box_t *b, int n, const double *XL, const double *XU,
                       const double *x0)
{
    int i;
    b->m = 0;
    b->idx = (int *) malloc((size_t) (n > 0 ? n : 1) * sizeof(int));
    b->w   = (double *) malloc((size_t) (n > 0 ? n : 1) * sizeof(double));
    b->lo  = (double *) malloc((size_t) (n > 0 ? n : 1) * sizeof(double));
    b->hi  = (double *) malloc((size_t) (n > 0 ? n : 1) * sizeof(double));
    if (b->idx == NULL || b->w == NULL || b->lo == NULL || b->hi == NULL) return -1;
    for (i = 0; i < n; i++) {
        double w = XU[i] - XL[i];
        /* `w > 0` false for a fixed coordinate and for a NaN; an infinite width
           (the setup refuses non-finite bounds, ERROR[61]) is no search box. */
        if (!(w > 0.0) || !isfinite(w)) continue;
        b->idx[b->m] = i;
        b->w[b->m]   = w;
        b->lo[b->m]  = (XL[i] - x0[i]) / w;
        b->hi[b->m]  = (XU[i] - x0[i]) / w;
        b->m++;
    }
    return 0;
}

/* The method's point of the search point d: the anchor where d is not
   searched, anchor + w*d on [XL, XU] where it is. A NaN stays a NaN. */
static void ls_box_point(const ls_box_t *b, int n, const double *XL, const double *XU,
                         const double *x0, const double *d, double *x)
{
    int i, j;
    for (i = 0; i < n; i++) x[i] = x0[i];
    for (j = 0; j < b->m; j++) {
        double v;
        i = b->idx[j];
        v = x0[i] + b->w[j] * d[j];
        if (v < XL[i]) v = XL[i];
        else if (v > XU[i]) v = XU[i];
        x[i] = v;
    }
}

static void ls_box_free(ls_box_t *b)
{
    free(b->idx); free(b->w); free(b->lo); free(b->hi);
}
/* --- END ls_box --- */

/* --- BEGIN nlopt_dfo (extracted by validation/run_all_tests.sh) ---
 *
 * THE DERIVATIVE-FREE NLopt SEARCHES: nlopt.SBPLX, nlopt.BOBYQA, nlopt.PRAXIS.
 * callnlopt_ hands them here once it has the algorithm and the time cap; the
 * gradient pair (LBFGS, VAR1) stays in callnlopt_. What this path does that the
 * shared one did not, each measured on the 27 NIST StRD problems from their two
 * official start points (S2, 2026-10-21, runs/nist_base) or on the families:
 *
 * - THE BOX SCALED TO WIDTH 1 (ls_box). PRAXIS takes ONE step size, and NLopt
 *   gives it the SMALLEST of the per-coordinate default steps (initial_step,
 *   optimize.c:107) -- a quarter of the narrowest box, or 0.75 of the distance
 *   of the closest coordinate to its bound. On misra1a (widths 2365 and 0.0054)
 *   that is 1e-3 of the wide coordinate, and PRAXIS stopped on xtol at f 19.5
 *   from start1 against a certified 0.1246. SBPLX and BOBYQA scale their steps
 *   per coordinate already, and NLopt's default initial step is the same
 *   fraction of the box in either set of coordinates, so for them the scaling
 *   changes only that the tolerances below are fractions of the box.
 * - PRAXIS UNBOUNDED, THROUGH A BOUNDARY TRANSFORMATION. PRAXIS has no bounds:
 *   NLopt returns HUGE_VAL for a trial outside them without calling the
 *   objective (f_bound, optimize.c:60), and PRAXIS's line search turned those
 *   infinities into NaN iterates -- 10 of the 54 NIST searches ended on
 *   ERROR[60], x = nan everywhere, which reached the objective because f_bound's
 *   own test is false for a NaN. PRAXIS now searches R^m and every point it
 *   tries is mapped into the box by c-cmaes' boundary transformation (the
 *   identity inside, a quadratic fold at each bound: callcmaes_ uses it the
 *   same way), so no trial is refused and no infinity is made.
 * - THE COUNT IS THE CALLS. inner_ls_evals was nlopt_get_numevals, and PRAXIS
 *   counts every f_bound call, refused trials included, and not the
 *   evaluation after its random step (praxis.c:292): 42 of the 54 NIST searches
 *   reported another number than the objective calls made. The evaluations are
 *   counted here, at the objective, and the budget is enforced on that count
 *   (nlopt_force_stop at <evalmax>), so NLopt's own count can only be a looser
 *   cap.
 * - ON THE BOX. BOBYQA rescales x by the initial steps and back
 *   (nlopt_rescale/unscale), and the product left the box by an ulp: 3 NIST
 *   searches ended on ERROR[60] with x[4] = 0.15529016878999996 against
 *   lb = 0.15529016878999999. Every point is put back on [XL, XU] by ls_box_point
 *   before it is evaluated.
 * - A POINT THAT CANNOT BE EVALUATED is handed to NLopt as worse than every
 *   value the search has seen (nlopt_dfo_substitute), finite: DBL_MAX in
 *   BOBYQA's quadratic model or PRAXIS's parabola overflows to inf and then NaN.
 * - THE BEST POINT EVALUATED is what the search hands back, never a point NLopt
 *   did not evaluate, and never one worse than the start.
 * - PRAXIS's random steps come from NLopt's generator, which seeds itself from
 *   the clock unless nlopt_srand was called (optimize.c:414): seeded here from
 *   <seed>, per rank and per search, as callcmaes_ does (hpcopt_seed_for). */
typedef struct {
    void *(*func)(double*, void*);
    experiment_total *exp;
    nlopt_opt opt;
    int dim;                          /* the method's coordinates               */
    const ls_box_t *box;              /* the searched ones, and the scaling      */
    const double *XL, *XU, *anchor;   /* the method's box and the start on it    */
    cmaes_boundary_transformation_t *bt;   /* PRAXIS: R^m into the search box   */
    double *d;                        /* scratch: the point in the search box    */
    double *x;                        /* scratch: the method's point             */
    long calls, maxcalls;             /* objective calls made, and allowed       */
    int capped;                       /* the evaluation cap ended the search     */
    int seen;                         /* a finite value has been seen            */
    double fbest, fworst;             /* of the finite values seen               */
    double *xbest;                    /* the method's point of fbest             */
} nlopt_dfo_ctx;

/* What a point that cannot be evaluated (or is not evaluated) is worth to NLopt:
   worse than everything the search has seen, by the spread of what it has seen
   and at least by the magnitude of the worst (so a search whose values are all
   1e-10 is not handed a 1), and finite. DBL_MAX when nothing finite has been
   seen yet -- the start itself could not be evaluated, and there is nothing to
   search from. */
static double nlopt_dfo_substitute(const nlopt_dfo_ctx *c)
{
    double span;
    if (!c->seen) return DBL_MAX;
    span = c->fworst - c->fbest;
    if (fabs(c->fworst) > span) span = fabs(c->fworst);
    if (!(span > 0.0)) span = 1.0;
    return c->fworst + span;
}

static double fitnessfunction_nlopt_dfo(unsigned n, const double *v, double *grad, void *data)
{
    nlopt_dfo_ctx *c = (nlopt_dfo_ctx *) data;
    experiment_total *exp = c->exp;
    output_function *res;
    double value, *xn;
    int i;

    (void) grad;   /* derivative-free: NLopt never asks */
    if (c->calls >= c->maxcalls) {
        /* past the cap: not evaluated, and the search is told to end */
        c->capped = 1;
        if (c->opt != NULL) nlopt_force_stop(c->opt);
        return nlopt_dfo_substitute(c);
    }
    /* NLopt's point -> the search box -> the method's point */
    if (c->bt != NULL)
        cmaes_boundary_transformation(c->bt, v, c->d, (unsigned long) n);
    else
        for (i = 0; i < (int) n; i++) c->d[i] = v[i];
    ls_box_point(c->box, c->dim, c->XL, c->XU, c->anchor, c->d, c->x);
    for (i = 0; i < c->dim; i++)
        if (c->x[i] != c->x[i]) return nlopt_dfo_substitute(c);   /* a NaN point is not evaluated */

    /* c->x is the method's point (natural, or with <log_search> 1 the sampling
       space's); the objective gets its natural image, E (hpcopt_eval_point). */
    xn = hpcopt_eval_point(exp, c->x, c->dim, "fitnessfunction_nlopt_dfo (the method's point, before E)");
    hpcopt_check_box(exp, xn, c->dim, "fitnessfunction_nlopt_dfo");
    res = (output_function *) c->func(xn, (void *) exp);
    hpcopt_eval_point_release(c->x, xn);
    c->calls++;
    hpcopt_anytime_eval(exp, exp, res->value, ANYTIME_SITE_NLOPT);   /* cost mode: recorded */
    value = res->value;
    deallocateoutputfunction_(res, exp);

    if (value > -DBL_MAX && value < DBL_MAX) {
        if (!c->seen || value < c->fbest) {
            c->fbest = value;
            memcpy(c->xbest, c->x, (size_t) c->dim * sizeof(double));
        }
        if (!c->seen || value > c->fworst) c->fworst = value;
        c->seen = 1;
    } else {
        value = nlopt_dfo_substitute(c);   /* NaN, +-inf, DBL_MAX: not a value */
    }
    if (c->calls >= c->maxcalls) {
        c->capped = 1;
        if (c->opt != NULL) nlopt_force_stop(c->opt);
    }
    return value;
}

/* PRAXIS's step, in box units: "about the maximum distance from the initial
   guess to the minimum" (praxis.c:105). A quarter of the box is NLopt's own
   default step for every other algorithm (nlopt_set_default_initial_step), and
   what the search is handed is a point of the method's reference set, not of
   the whole box: a tenth. */
#define NLOPT_DFO_PRAXIS_STEP 0.1

static void callnlopt_dfo(experiment_total *exp1, void *(*fitnessfunction)(double*, void*),
                          double *x0, double *F0, long *neval, int maxevals,
                          double *XU, double *XL, int alg_id, nlopt_algorithm alg, double cap)
{
    const int dim = exp1->test.bench.dim;
    const int praxis = (alg == NLOPT_LN_PRAXIS);
    ls_box_t box;
    nlopt_dfo_ctx c;
    cmaes_boundary_transformation_t bt;
    double *anchor = (double *) malloc((size_t) dim * sizeof(double));
    double *v, f = 0.0;
    nlopt_result result = NLOPT_SUCCESS;
    int i, m;

    memset(&c, 0, sizeof c);
    for (i = 0; i < dim && anchor != NULL; i++)
        anchor[i] = (x0[i] < XL[i]) ? XL[i] : ((x0[i] > XU[i]) ? XU[i] : x0[i]);
    if (anchor == NULL || ls_box_make(&box, dim, XL, XU, anchor) != 0) {
        fprintf(stderr, "ERROR: out of memory setting up an NLopt local search (dim=%d)\n", dim);
        exit(1);
    }
    m = box.m;
    c.func = fitnessfunction;
    c.exp = exp1;
    c.dim = dim;
    c.box = &box;
    c.XL = XL; c.XU = XU; c.anchor = anchor;
    c.maxcalls = (maxevals > 0) ? (long) maxevals : LONG_MAX;
    c.d = (double *) malloc((size_t) (m > 0 ? m : 1) * sizeof(double));
    c.x = (double *) malloc((size_t) dim * sizeof(double));
    c.xbest = (double *) malloc((size_t) dim * sizeof(double));
    v = (double *) malloc((size_t) (m > 0 ? m : 1) * sizeof(double));
    if (c.d == NULL || c.x == NULL || c.xbest == NULL || v == NULL) {
        fprintf(stderr, "ERROR: out of memory setting up an NLopt local search (dim=%d)\n", dim);
        exit(1);
    }
    memcpy(c.xbest, anchor, (size_t) dim * sizeof(double));

    exp1->execution.inner_ls_evals = 0;
    ls_budget_reset((long) maxevals);   /* the guard's state is this search's (see callnlopt_) */

    if (m == 0) {
        /* Every coordinate is fixed: the start is the answer. */
        c.opt = NULL;
        c.maxcalls = 1;
        for (i = 0; i < 1; i++) v[i] = 0.0;
        f = fitnessfunction_nlopt_dfo(0, v, NULL, &c);
    } else {
        for (i = 0; i < m; i++) v[i] = 0.0;               /* the start, d = 0 */
        c.opt = nlopt_create(alg, (unsigned) m);
        if (praxis) {
            /* R^m: no bounds for NLopt to refuse a trial against */
            cmaes_boundary_transformation_init(&bt, box.lo, box.hi, (unsigned long) m);
            c.bt = &bt;
            for (i = 0; i < m; i++) c.d[i] = 0.0;
            cmaes_boundary_transformation_inverse(&bt, c.d, v, (unsigned long) m);   /* the start: d = 0 */
            nlopt_set_initial_step1(c.opt, NLOPT_DFO_PRAXIS_STEP);
            {
                static long s_praxis_search;
                long seed = hpcopt_seed_for(exp1, -1L, exp1->execution.idp, (int) s_praxis_search);
                s_praxis_search++;
                if (seed >= 0) nlopt_srand((unsigned long) seed);
            }
        } else {
            nlopt_set_lower_bounds(c.opt, box.lo);
            nlopt_set_upper_bounds(c.opt, box.hi);
        }
        nlopt_set_min_objective(c.opt, fitnessfunction_nlopt_dfo, (void *) &c);
        /* NLopt's own count can only lag the calls (PRAXIS's random-step
           evaluation is not in it), so this is a looser cap than the one the
           objective enforces. */
        if (maxevals > 0) nlopt_set_maxeval(c.opt, maxevals);
        if (cap < 1.0e30) nlopt_set_maxtime(c.opt, cap);
        /* NO ABSOLUTE ftol. It was 1e-12, as callnlopt_ below set it for all five
           ids until the gradient pair dropped it too (282fa19): a step that
           changed the cost by less than 1e-12 ended the search, whatever the
           cost's scale. From |f| = 1 up the relative test binds first and the
           absolute one never mattered; below 1 the absolute one binds first,
           and too early: on NIST StRD lanczos2 (certified SSR 2.2e-11) PRAXIS
           stopped on it (result 3, FTOL_REACHED) at f = 2.5e-9, LRE -2.0, and
           at 2.22996e-11, LRE 5.1, without it (block 1nd, case tiny). What is
           left -- ftol_rel, and xtol in box units -- is free of the cost's
           and the coordinates' scales; <evalmax> and the clock bound the
           search as before. */
        nlopt_set_ftol_rel(c.opt, 1e-12);
        nlopt_set_ftol_abs(c.opt, 0.0);
        nlopt_set_xtol_rel(c.opt, 1e-10);
        /* BOBYQA: NO ABSOLUTE xtol EITHER. NLopt gives each coordinate a default
           step of a quarter of its box, or 0.75 of the distance to the nearer
           bound when that is less (nlopt_set_default_initial_step); BOBYQA
           rescales the coordinates so the steps are equal, s_j = dx_j / dx_0, and
           stops when its trust radius reaches rhoend = max(xtol_rel * rhobeg,
           max_j xtol_abs / s_j) (bobyqa.c:3125). A start next to a bound in one
           coordinate makes that s_j tiny and rhoend larger than rhobeg, and BOBYQA
           returns right after its 2n+1 initial interpolation points: on PLANG
           4.0.0 in natural coordinates (three coordinates have a -1e24 sentinel
           lower bound and an upper bound of a few units below zero, so a start
           a unit or so inside such a box is ~1e-24 box widths from its upper
           bound) both BOBYQA searches of S2's 600 s runs
           ended after 591 = 2*294 + 3 evaluations, result 1 and 4 (block 1nd,
           case nearbound). Without it rhoend is xtol_rel * rhobeg;
           SBPLX and PRAXIS do not rescale, and keep their absolute xtol, in box
           units. */
        nlopt_set_xtol_abs1(c.opt, (alg == NLOPT_LN_BOBYQA) ? 0.0 : 1e-10);
        result = nlopt_optimize(c.opt, v, &f);
        nlopt_destroy(c.opt);
        if (praxis) cmaes_boundary_transformation_exit(&bt);
    }

    /* The best point evaluated, as a point of the method; the start when nothing
       could be evaluated. */
    memcpy(x0, c.xbest, (size_t) dim * sizeof(double));
    *F0 = c.seen ? c.fbest : DBL_MAX;
    exp1->execution.inner_ls_evals = c.calls;
    *neval = *neval + c.calls;

    printf("NLopt alg=%d result=%d fval=%.10e local_evals=%ld%s\n",
           alg_id, result, *F0, exp1->execution.inner_ls_evals,
           c.capped ? " evalmax_reached=1" : "");

    ls_box_free(&box);
    free(anchor); free(c.d); free(c.x); free(c.xbest); free(v);
    setcomputeopt_(exp1, 1, 0, 0, 0, 0);
}
/* --- END nlopt_dfo --- */


/* The method's point of NLopt's iterate z when LBFGS and VAR1 search in the
 * units of the box (callnlopt_): x_i = zs_i z_i, clamped into [xl_i, xu_i]
 * against the last bit of rounding, and while z_i is still z0_i the start value
 * x0_i itself -- x0_i / zs_i * zs_i need not give back x0_i, and the start point
 * is the one point whose cost the method already knows, so it is evaluated, and
 * handed back when nothing better was found, exactly as it came. */
static void nlopt_box_unscale(const nlopt_interface_data *d, unsigned n, const double *z, double *x)
{
    unsigned i;
    for (i = 0; i < n; i++) {
        double v;
        if (z[i] == d->z0[i]) {
            x[i] = d->x0[i];
            continue;
        }
        v = d->zs[i] * z[i];
        if (v < d->xl[i]) v = d->xl[i];
        if (v > d->xu[i]) v = d->xu[i];
        x[i] = v;
    }
}


/* MIND THE TYPE OF maxevals. localsolver.f90 passes
 * local_solver_vars%evals_per_iter, which is a 4-byte INTEGER
 * (scattersearchtypes.f90:40). Declaring it `long *` here reads 8 bytes: the
 * upper 4 are the adjacent field (n_minimum), so what arrives is
 * evalmax + n_minimum*2^32.
 *
 * This is neither theoretical nor equally severe at the three sites: in
 * callnlopt_ the cast to int truncated it and masked the problem, but in
 * callfides_ the 64-bit value is used WHOLE in ls_budget_reset, which armed the
 * budget with ~4e9 evaluations -- meaning fides' evaluation cap was DEAD -- and
 * in callcmaes_ it arrived as garbage in stopMaxFunEvals.
 *
 * Same defect already fixed in callnl2sol_ (see :353). `iter` IS INTEGER(C_LONG)
 * and stays a long. */
void callnlopt_(void *exp1_, void *(*fitnessfunction)(double*, void*),
                double *x0, double *F0, long *neval, int *maxevals,
                long *iter, double *XU, double *XL, int *algo)
{
    experiment_total *exp1 = (experiment_total *) exp1_;
    int dim = exp1->test.bench.dim;
    int alg_id = *algo;
    short gradient;

    ls_bound_check("nlopt", exp1, x0, XL, XU);

    nlopt_interface_data data_func;
    data_func.func = fitnessfunction;
    data_func.exp  = exp1;
    data_func.guard   = 0;
    data_func.opt     = NULL;
    data_func.made    = 0;
    data_func.cap     = 0;
    data_func.refused = 0;
    data_func.nonfinite = 0;
    data_func.zs = data_func.z0 = data_func.x0 = data_func.xl = data_func.xu = NULL;
    data_func.xm = NULL;
    double *zbuf = NULL, *z = NULL;   /* the box-scaled search of LBFGS and VAR1, below */

    nlopt_algorithm alg;
    if      (alg_id == 0) { alg = NLOPT_LN_SBPLX;       setcomputeopt_(exp1, 1, 0, 0, 0, 0); }
    else if (alg_id == 1) { alg = NLOPT_LN_BOBYQA;   	setcomputeopt_(exp1, 1, 0, 0, 0, 0); }
    else if (alg_id == 2) { alg = NLOPT_LN_PRAXIS;      setcomputeopt_(exp1, 1, 0, 0, 0, 0); }
    /* The gradient-based ones ask for cost + gradient and NOTHING else. LBFGS
     * also used to ask for the Hessian (hess=1), which it does not use: it
     * approximates the curvature with its own limited memory. On AMIGO a
     * Gauss-Newton Hessian costs one Jacobian call PER PARAMETER, the same
     * pattern that already ate the whole budget through RDREQ in NL2SOL. */
    else if (alg_id == 3) { alg = NLOPT_LD_LBFGS;       setcomputeopt_(exp1, 1, 0, 0, 0, 1); }
    else if (alg_id == 4) { alg = NLOPT_LD_VAR1;        setcomputeopt_(exp1, 1, 0, 0, 0, 1); }
    /* There was no `else`. An id outside 0..4 left `alg` holding whatever the
     * stack had, and nlopt_create() was called with it: on a good day that
     * value is not a valid nlopt_algorithm and nlopt_create returns NULL, so
     * every call below runs on a null handle; on a bad day it IS a valid one
     * and the local search quietly runs a different algorithm from the one the
     * input asked for, which nothing downstream can tell apart from a bad
     * result. The five ids come from localsolver.f90, one per `nlopt.<NAME>`
     * branch, so anything else is an input mistake -- reported the way this
     * file reports every other bad input (a named message on stderr), not with
     * an abort that would throw away a campaign with hours behind it. The
     * search simply does not run: x0, F0 and neval go back exactly as they
     * arrived, the same state a local search that improved nothing leaves. */
    else {
        fprintf(stderr, "ERROR: callnlopt_ was given algorithm id %d, which is not "
                "one of the five it knows (0 SBPLX, 1 BOBYQA, 2 PRAXIS, 3 LBFGS, "
                "4 VAR1). The local search was NOT run and the starting point is "
                "returned unchanged; check <solver> in the input.\n", alg_id);
        fflush(stderr);
        /* The count belongs to THIS local search, and this one spent nothing.
         * Every successful path sets it (to 0 on entry, then to
         * nlopt_get_numevals), but this one returned before reaching either,
         * so inner_ls_evals still held whatever the PREVIOUS local search had
         * left in it -- and it is read by the calcr_/calcj_ budget guard and
         * reported as this search's evaluation count. An input naming a bad
         * algorithm id would have produced one stale number per search, all
         * equal, for the life of the run. */
        exp1->execution.inner_ls_evals = 0;
        return;
    }

    /* Smart stopping: cap this local search at the remaining GLOBAL time budget
     * so it cannot overrun the queue wall. NLopt checks its own wall-clock, so
     * this is zero per-eval overhead.
     *
     * WHAT IS NOT ZERO IS PASSING THE REMAINING TIME THROUGH. NLopt reads a
     * non-positive maxtime as NO LIMIT -- the vendored manual,
     * lib/nlopt/share/man/man3/nlopt.3:596-606: "Stop when the optimization
     * time (in seconds) exceeds maxtime. ... Criterion is disabled if maxtime
     * is non-positive." -- and ls_budget_time_left CLAMPS AT 0. So a local
     * search that eSS starts when the run budget is already spent was armed
     * with maxtime = 0 and ran with no time limit whatsoever: the one case the
     * cap exists for was the one case it was removed in. On VEP P1, where a
     * finite-difference gradient costs 85 s, that is what the LBFGS and VAR1
     * overruns of up to 63 s past <maxtime> in task 2.8 look like
     * (internal note 2026-09-12-phase2-smoke).
     *
     * ls_budget_nlopt_maxtime returns -1 for that case -- do not run at all,
     * there being no such thing as a useful cap below half a second when the
     * clock is only read between evaluations -- and the seconds left otherwise.
     *
     * The check sits BEFORE nlopt_create, so the skip has nothing to free (the
     * same shape as the unknown-algorithm branch above), and AFTER the
     * algorithm dispatch, so a <solver> naming an id this function does not
     * know is still reported instead of being hidden by a spent budget. */
    double tl  = ls_budget_time_left(exp1, LS_T_SAFETY);
    double cap = ls_budget_nlopt_maxtime(tl);
    if (cap < 0.0) {
        /* stdout, not stderr: a spent budget is a normal outcome of a bounded
         * run, and the line takes the place of the "NLopt alg=..." line that
         * this search would otherwise have printed on the same stream. */
        printf("local search skipped: run time budget spent (remaining %.2f s)\n", tl);
        fflush(stdout);
        /* x0 and F0 go back exactly as they arrived -- the state a local search
         * that improved nothing leaves -- and the evaluation count is THIS
         * search's, which spent none. Leaving it would report the previous
         * search's count as this one's (see the unknown-algorithm branch). */
        exp1->execution.inner_ls_evals = 0;
        /* The dispatch above armed cost+gradient (ids 3, 4) for a search that
         * is not going to happen; every other exit from this function restores
         * the default compute options, and so must this one. */
        setcomputeopt_(exp1, 1, 0, 0, 0, 0);
        ls_budget_reset((long) *maxevals);
        /* AFTER the reset, which clears the flag: this search never ran, and
         * improvelocalsolver_ must record it as ran=0 so that a post-fix
         * `improved %` is comparable with the pre-fix one. */
        ls_budget_mark_search_skipped();
        return;
    }

    /* The derivative-free three take their own path: callnlopt_dfo above. */
    if (alg_id <= 2) {
        callnlopt_dfo(exp1, fitnessfunction, x0, F0, neval, *maxevals, XU, XL, alg_id, alg, cap);
        return;
    }

    nlopt_opt opt = nlopt_create(alg, dim);
    nlopt_set_lower_bounds(opt, XL);
    nlopt_set_upper_bounds(opt, XU);
    nlopt_set_min_objective(opt, fitnessfunction_nlopt, (void *) &data_func);
    nlopt_set_maxeval(opt, (int) *maxevals);
    /* 1.0e30 is ls_budget_time_left's "no time budget configured" sentinel:
     * then, and only then, nlopt is deliberately left without a time limit. */
    if (cap < 1.0e30) nlopt_set_maxtime(opt, cap);
    nlopt_set_ftol_rel(opt, 1e-12);
    nlopt_set_xtol_rel(opt, 1e-10);
    /* NO ABSOLUTE TOLERANCES FOR THE GRADIENT SOLVERS. |delta f| < 1e-12 and
     * |delta x_i| < 1e-10 (every i) are statements about the units of the
     * problem, not about convergence: on a cost that goes to 0 -- VEP's ||R||,
     * NIST's lanczos1-3 (certified sums of squares 1.4e-25 to 1.6e-8) -- the
     * first stops LBFGS and VAR1 at f ~ 1e-7 with the gradient still pointing
     * downhill (FTOL_REACHED, from both official start points), and the second
     * is coarser than a parameter of order 1e-9 can tolerate. The relative
     * tests above stay, and luksan's own gradient test (1e-8) still ends a
     * search at a stationary point. Only the gradient pair gets here: the
     * derivative-free three took callnlopt_dfo above, which has no absolute ftol
     * either (260d1a6). The branch that kept both absolute tolerances for them
     * was unreachable once the two NLopt branches were merged, and is gone. */
    {
        /* AND THE SEARCH IN THE BOX'S UNITS. LBFGS and VAR1 start from the
         * identity as their curvature model, so their first steps are the
         * gradient's in whatever units the problem has, and a range of units
         * they do not recover from: NIST's boxes are [b/10, 10 b] around the
         * certified b, and misra1a's two ranges differ by 4e5. From NIST's start
         * points LBFGS missed the certified value on 25 of the 54 solves and VAR1
         * on 29, most of them stagnating far from it -- FTOL_REACHED at a sum of
         * squares of 19.5 on misra1a, certified 0.1245 -- where NL2SOL, whose
         * Gauss-Newton step is the same in any units, missed 2 (S3, 2026-10-21).
         * NLopt iterates z = x / s instead, s the range ub - lb of each
         * coordinate of the method's box (the sampling box in the log variant,
         * whose ranges are of one order already): the same problem with every
         * range of length 1, on which LBFGS misses 8 and VAR1 9 -- bennett5,
         * enso and mgh10 from both start points, eckerle4 and mgh17 from start 1
         * (local minima and flat valleys), and VAR1 lanczos3 from start 1 in its
         * last digits. A product
         * and no shift, so that nothing is lost to cancellation next to a bound
         * far from 0; the objective is handed the method's point and NLopt the
         * gradient times s (fitnessfunction_nlopt).
         * A coordinate whose range is no scale stays in its own units (s = 1):
         * a fixed one, and one wider than zmax -- the PEtab -1e24 sentinels, and
         * PLANG v4.0.0's natural-scale parameters over up to 17 orders of
         * magnitude, where a range says nothing about the value (the log
         * variant's case).
         *
         * The relative x test is in the box's units too, as it was before the
         * search was: NLopt's xtol_rel compares sum |dx_i| with xtol_rel *
         * sum |x_i|, so in x the largest coordinates decide it -- AMIGO B2's run
         * from 1e-6 to 5.6e7, and LBFGS stopped on XTOL_REACHED after 5
         * evaluations from a random point, every step of the small, sensitive
         * parameters lost next to |x|_1 ~ 1e8. Weight 1 in z is 1 / (ub - lb) in
         * x; a coordinate left in its own units keeps that weight, and a fixed or
         * unbounded one does not count. */
        const double zmax = 1e10;
        int i;
        zbuf = (double *) malloc((size_t) 7 * (size_t) dim * sizeof(double));
        if (zbuf != NULL) {
            double *zs = zbuf, *z0 = zbuf + dim, *zl = zbuf + 3 * dim, *zu = zbuf + 4 * dim, *w = zbuf + 5 * dim;
            z = zbuf + 2 * dim;
            for (i = 0; i < dim; i++) {
                double r = XU[i] - XL[i];
                int scaled = (r > 0.0 && r <= zmax);
                zs[i] = scaled ? r : 1.0;
                z0[i] = x0[i] / zs[i];
                z[i]  = z0[i];
                zl[i] = XL[i] / zs[i];
                zu[i] = XU[i] / zs[i];
                w[i]  = scaled ? 1.0 : ((r > 0.0 && isfinite(r)) ? 1.0 / r : 0.0);
            }
            nlopt_set_lower_bounds(opt, zl);
            nlopt_set_upper_bounds(opt, zu);
            nlopt_set_x_weights(opt, w);
            data_func.zs = zs;
            data_func.z0 = z0;
            data_func.x0 = x0;
            data_func.xl = XL;
            data_func.xu = XU;
            data_func.xm = zbuf + 6 * dim;
        }
    }


    exp1->execution.inner_ls_evals = 0;

    /* THE GRADIENT SOLVERS ASK THE GUARD BEFORE EVERY EVALUATION. NLopt reads
     * its clock and its evaluation count only between iterations, and a luksan
     * line search (LBFGS, VAR1) makes up to ten cost-and-gradient evaluations
     * without looking: on AMIGO B2 in the log variant (S3, 2026-10-21) the one
     * LBFGS search of a 600-s run took B2 from 2390.47 to 259.22 and was still
     * in a line search when its cap -- maxtime minus a flat 3 s -- ran out: its
     * last evaluations ended at 597.9, 599.5, 601.2 and 602.8 s, so the cost
     * evaluation that hands a search's result to the method came after
     * <maxtime>, was refused, and the run ended at 2390.47. ls_budget_stop keeps
     * the reserve the other local solvers keep (the flush allowance plus twice
     * its estimate of one evaluation, here a gradient), so the search ends
     * while there is time for that evaluation. The evaluation cap is held
     * exactly, by the count of evaluations made: NLopt's maxeval is only read
     * between iterations too (12 evaluations on a cap of 6 with every
     * line-search trial rejected), and the guard reads its own cap only at its
     * checkpoints, whose stride a cheap objective makes long. A refused
     * callback evaluates nothing (fitnessfunction_nlopt) and force-stops the
     * search, which then hands back its last accepted point.
     *
     * The derivative-free three do not come here: callnlopt_dfo counts and caps
     * its own calls and arms NLopt's clock. */
    data_func.guard = 1;
    data_func.opt   = (void *) opt;
    data_func.cap   = (long) *maxevals;
    /* The reset arms the guard for this search -- its call counter, cost
     * estimate and check stride -- with the search's evaluation cap, and makes
     * the LS_AUDIT `ran` flag this search's (<finish> can name another solver). */
    ls_budget_reset((long) *maxevals);

    /* In the box's units (above), NLopt iterates z, and its result goes back to
       the method's coordinates; F0 is the cost of that point either way. */
    nlopt_result result = nlopt_optimize(opt, (z != NULL) ? z : x0, F0);
    if (z != NULL) nlopt_box_unscale(&data_func, (unsigned) dim, z, x0);
    free(zbuf);

    /* NLopt counts the evaluations itself (fitnessfunction_nlopt does not touch
     * the counter); copy the count out instead of incrementing per call, and
     * report the same number everywhere. The callbacks the guard refused are
     * in NLopt's count and are not evaluations: nothing was computed. */
    exp1->execution.inner_ls_evals = (long) nlopt_get_numevals(opt) - data_func.refused;
    if (exp1->execution.inner_ls_evals < 0) exp1->execution.inner_ls_evals = 0;
    *neval = *neval + exp1->execution.inner_ls_evals;

    /* The suffixes only when the guard refused something or a point was not
       evaluable for a non-finite cost or gradient: the line is otherwise the one
       it always was. */
    printf("NLopt alg=%d result=%d fval=%.10e local_evals=%ld", alg_id, result, *F0,
           exp1->execution.inner_ls_evals);
    if (data_func.refused > 0) printf(" refused=%ld", data_func.refused);
    if (data_func.nonfinite > 0) printf(" nonfinite=%ld", data_func.nonfinite);
    printf("\n");

    nlopt_destroy(opt);
    setcomputeopt_(exp1, 1, 0, 0, 0, 0);
}


double fitnessfunction_nlopt(unsigned n, const double *x, double *grad,
                             void *data)
{
    nlopt_interface_data *myData = (nlopt_interface_data *) data;
    experiment_total *exp = myData->exp;
    output_function *res;
    double value, *xn;

    /* The gradient solvers' guard (see callnlopt_): when the time or the
     * evaluation budget of this search is spent, nothing is evaluated -- the
     * point is reported not evaluable, which NLopt's line search rejects --
     * and the search is told to stop. Not counted, nor in the anytime record:
     * no evaluation happened. */
    if (myData->guard) {
        /* the cap first, and the guard asked only when the cap allows: one
           question per evaluation, as everywhere else */
        int stop = (myData->cap > 0 && myData->made >= myData->cap);
        if (!stop) stop = ls_budget_stop((void *) exp, LS_T_SAFETY);
        /* AN ITERATE THAT IS NOT A POINT IS NOT EVALUATED EITHER. A NaN in
           NLopt's iterate -- what a non-finite gradient leaves in its line
           search -- went to the objective as it came: the clamps into the box
           compare, and every comparison with a NaN is false. hpcopt_check_box
           does see it (its test is !(lb <= x <= ub)) and ends the run with
           ERROR[60], but only where HPCOPT_CHECK_BOX=1 is set; it is off by
           default. A NaN is no point of the box, and nothing an objective computes from
           one can be used. No such call is made; the search stops, as on a
           spent budget. */
        if (!stop) {
            unsigned i;
            for (i = 0; i < n; i++)
                if (!isfinite(x[i])) { stop = 1; break; }
        }
        /* and a gradient whose last one took longer than the time left before
           <maxtime> is not started: it would end past it (ls_budget_deriv_refuse) */
        if (!stop && grad != NULL) stop = ls_budget_deriv_refuse((void *) exp, LS_DERIV_GRADIENT);
        if (stop) {
            myData->refused++;
            if (myData->opt != NULL) nlopt_force_stop((nlopt_opt) myData->opt);
            if (grad) memset(grad, 0, n * sizeof(double));
            return DBL_MAX;
        }
        myData->made++;
    }

    /* x is NLopt's iterate, and xm the method's point -- natural, or with
     * <log_search> 1 the sampling space's, whose box callnlopt_ was handed
     * (problem1%XL/XU are the method's box, chargebounds_): x itself, or for
     * LBFGS and VAR1, which search in the box's units, zs * x (callnlopt_,
     * nlopt_box_unscale). The objective gets xm's natural image xn, as in
     * calcr_. The identity in the natural variant: xn is xm itself and nothing
     * is copied. */
    const double *xm = x;
    if (myData->zs != NULL) {
        nlopt_box_unscale(myData, n, x, myData->xm);
        xm = myData->xm;
    }
    xn = hpcopt_eval_point(exp, (double *) xm, (int) n, "fitnessfunction_nlopt (the method's point, before E)");
    hpcopt_check_box(exp, xn, (int) n, "fitnessfunction_nlopt");

    if (grad) {
        /* Cost + gradient in one call */
        res = (output_function *) myData->func(xn, (void *) exp);
        if (myData->guard) ls_budget_deriv_done(LS_DERIV_GRADIENT);
        hpcopt_eval_point_release(xm, xn);
        hpcopt_anytime_eval(exp, exp, res->value, ANYTIME_SITE_NLOPT);   /* gradient mode: counted */
        value = res->value;
        /* A benchmark that does not provide a gradient (or a failed simulation)
         * returns g == NULL: memcpy from NULL would segfault. Report a zero
         * gradient with a large finite value so the line search rejects this
         * trial point instead of treating it as a stationary point. */
        if (res->g != NULL && res->size_grad == (int) n) {
            memcpy(grad, res->g, n * sizeof(double));
            /* <log_search> 1: the benchmark differentiated with respect to x and
               NLopt steps in y, so d f / d y_j = d f / d x_j * dx_j/dy_j (exp(y_j)
               for a log variable) -- the chain rule calcj_ applies to NL2SOL's
               Jacobian, here on the gradient, the 1 x n Jacobian of the cost.
               Nothing at all in the natural variant. */
            hpcopt_sampling_jacobian_to_method(exp->test.bench.sampling, xm, grad, 1);
            /* and NLopt steps in z = xm / zs: d f / d z_j = d f / d xm_j * zs_j */
            if (myData->zs != NULL) {
                unsigned j;
                for (j = 0; j < n; j++) grad[j] *= myData->zs[j];
            }
            /* A GRADIENT THAT IS NOT FINITE IS NO GRADIENT, and neither is any
             * gradient at a point whose cost is not finite. luksan's line search
             * interpolates with the directional derivative at the trial point it
             * rejects, so what the benchmark wrote there -- 2 J^T R with failed
             * residuals, a sensitivity that diverged, or a large one the chain
             * rule or the box's scale took past DBL_MAX -- becomes its next step:
             * a NaN or infinite one, and a NaN iterate (above). Such a point is
             * not evaluable, with the zero gradient the branch below writes, and
             * counted (the NLopt line's "nonfinite="). */
            {
                unsigned j;
                int finite = isfinite(value);
                for (j = 0; finite && j < n; j++)
                    if (!isfinite(grad[j])) finite = 0;
                if (!finite) {
                    memset(grad, 0, n * sizeof(double));
                    value = DBL_MAX;
                    myData->nonfinite++;
                }
            }
        } else {
            /* No usable gradient. Returning a ZERO gradient with a finite value
             * tells NLopt "you are at a stationary point", and L-BFGS stops
             * declaring success: a false optimum, silently. Same mistake already
             * corrected on the AMIGO path, where g = 2*J^T R came out zero when
             * the sensitivity failed and was indistinguishable from an optimum.
             *
             * The point is marked as unusable with a huge value: NLopt rejects it
             * in the line search and carries on, instead of stopping. The
             * gradient is left at zero only because something has to be written;
             * what decides is the value. */
            memset(grad, 0, n * sizeof(double));
            value = DBL_MAX;
            static int warned_g = 0;
            if (!warned_g) {
                warned_g = 1;
                fprintf(stderr,
                        "WARNING: the benchmark provides no gradient at this point "
                        "(size_grad=%d, expected %u). The point is marked as "
                        "non-evaluable instead of reporting a zero gradient, which "
                        "NLopt would read as an optimum.\n", res->size_grad, n);
            }
        }
        /* Never hand a non-finite objective to NLopt: it breaks the line
         * search. Clamp to a large finite penalty (failed ODE integration
         * yields +inf through ||R||^2 with DBL_MAX residuals). */
        /* `value > DBL_MAX` catches +inf but NEVER a NaN: every comparison
           against NaN is false, so a NaN objective went straight into
           NLopt, where it is neither better nor worse than anything and
           the line search behaves erratically. isfinite covers NaN and
           both infinities, and DBL_MAX is already this file's convention
           for "point not usable". */
        if (!isfinite(value)) value = DBL_MAX;
    } else {
        /* Cost only: no algorithm that comes here asks for it since the
           derivative-free three have their own objective (fitnessfunction_nlopt_dfo);
           kept, with E, for a call NLopt makes without a gradient. */
        res = (output_function *) myData->func(xn, (void *) exp);
        hpcopt_eval_point_release(xm, xn);
        hpcopt_anytime_eval(exp, exp, res->value, ANYTIME_SITE_NLOPT);   /* cost mode: recorded */
        value = res->value;
        if (!isfinite(value)) value = DBL_MAX;     /* nor +inf nor NaN into NLopt */
    }

    deallocateoutputfunction_(res, exp);
    return value;
}



/*=================================================================
 * FIDES: interior reflective trust region (Coleman-Li)
 *=================================================================*/

/* Isolated C++ wrapper; see include/method_module/fides_wrap.hpp for why the
 * interface is flat, and why its names are fidescpp_*: fidesc (src/fidesc),
 * linked into the same binary, defines fides_minimize. */
int  fidescpp_minimize(int n, double *x, double *fval,
                       const double *lb, const double *ub,
                       void (*eval)(const double*, double*, double*, double*, void*),
                       void *ctx, int use_gn, int maxiter, double maxtime_s,
                       long *nevals_out, int *niter_out);
const char *fidescpp_status_str(int code);

/* Wrapper-specific codes, outside the range of fides::ExitStatus. */
#define FIDES_NO_EVALUABLE      (-6)
#define FIDES_BUDGET            (-7)

/* --- BEGIN gn_shared (extracted by validation/run_all_tests.sh) ---
 * What every fides callback shares: dsyrk_, the gradient's chain rule
 * (fides_gradient_to_method) and the Gauss-Newton Hessian of one evaluation
 * (ls_gn_hessian_assemble). Block 1fs extracts it inside the fides block. */

/* BLAS dsyrk (openblas is already linked). Used for the Gauss-Newton Hessian:
 * the triple loop is O(m*n^2) and on B1 (n=1759, m=5280) that is 1.6e10
 * operations PER EVALUATION. With dsyrk it is a single BLAS call. */
extern void dsyrk_(const char *uplo, const char *trans, const int *n,
                   const int *k, const double *alpha, const double *a,
                   const int *lda, const double *beta, double *c,
                   const int *ldc);

/* The Gauss-Newton scale comes from the PROBLEM CLASS, declared in ls_gn.c and
 * read here through ls_gn_convention(exp->test.bench.type).
 *
 * What used to be here was a classifier that took the first fides.gn
 * evaluation, computed the ratio f/sum(r^2), matched it against three windows,
 * and cached the verdict -- the "unrecognised" one too -- in a file-static for
 * the life of the process. The ratio is not a constant of the problem: on PEtab
 * it reads 0.50 at a typical point but 1.27 near x = 0, where the additive
 * 0.5*sum(log(2*pi*sigma^2)) term dominates. A run whose first local search
 * started there classified a HALF_SSQ problem as unrecognised, used alpha = 2
 * for every Hessian it ever built, and never revisited the decision.
 *
 * ls_check_residual_convention above still compares f against sum(r^2), but
 * only to WARN when a benchmark contradicts its own class (an AMIGO model
 * configured with PEcost_type = llk). It is not the source of alpha. */


typedef struct {
    void *(*func)(double*, void*);
    experiment_total *exp;
    int budget_exhausted;      /* the guard cut the search, not the algorithm */
} fides_ctx;

/* <log_search> 1: the gradient the benchmark took with respect to x, turned into
 * the one fides steps with, d f / d y = D d f / d x with D = diag(dx_j/dy_j)
 * (exp(y_j) = x_j + shift_j for a LOG variable, 1 for a linear or fallback one:
 * hpcopt_sampling_dxdy). Nothing at all in the natural variant. */
static void fides_gradient_to_method(const hpcopt_sampling_space *s, const double *y,
                                     double *g, int n)
{
    int j;
    if (!hpcopt_sampling_search_log(s)) return;
    for (j = 0; j < n; j++) g[j] *= hpcopt_sampling_dxdy(s, j, y[j]);
}

/* THE GAUSS-NEWTON HESSIAN OF ONE EVALUATION, into H (n x n, every entry
 * written), from the Jacobian the objective returned in res. x is the method's
 * point, value the cost and g the gradient in the method's coordinates, as the
 * caller hands them to its optimizer: the NORM correction reads both. Returns
 * 0, or -1 when res holds no Jacobian of n columns -- H is then all zeros and
 * the caller marks the point non-evaluable and says why, in its own words.
 * res->J is turned into J_y in place under <log_search> 1; res stays the
 * caller's to free. `who` names the solver in the one warning given here.
 *
 * Gauss-Newton: H = alpha*J^T*J (alpha = 2 for a sum of squares).
 *
 * THE JACOBIAN IS COLUMN-MAJOR: J(i,j) = J[i + j*m], i residual, j
 * parameter. This is not a matter of opinion, the benchmark itself
 * documents it in setup_benchmarks.c ("Jacobian (column-major)",
 * "g[j] = sum_i J[i + j*m] * r[i]") and it is the natural layout,
 * because what fills it is `calcj_`, a Fortran routine written for
 * NL2SOL.
 *
 * Here it was read as if it were ROW-MAJOR (trans="N", lda=n). With
 * m != n -- which is the case practically always: B2 has n=116 and
 * m=110 -- that indexes with the wrong stride and the Hessian comes out
 * GARBAGE, not a transpose or a factor: values unrelated to 2*J^T*J. The
 * correct way to ask for J^T*J with a column-major m x n J is trans="T"
 * and lda=m.
 *
 * dsyrk fills only one triangle; it is symmetrised afterwards.
 *
 * MIND THE DIRECTION OF THE COPY. In column-major, element (i,j) lives
 * at H[j*n+i], so uplo="U" leaves the positions H[j*n+i] with i<j filled
 * and H[i*n+j] EMPTY. The copy has to go from the filled ones to the
 * empty ones. It was the other way round: it wrote H[j*n+i] = H[i*n+j],
 * i.e. it overwrote with zeros (from the memset) exactly what dsyrk had
 * just computed, and the Hessian ended up DIAGONAL -- only the diagonal
 * survived, which the loop never touches because j starts at i+1.
 *
 * With a diagonal Hessian this was not Gauss-Newton but a per-coordinate
 * scaling: still a descent direction (which is why it did not blow up and
 * even won on AMIGO B4), but it loses all cross curvature. Hence
 * 'fides.gn' being the WORST of the four solvers on VEP, which are least
 * squares and exactly where GN should dominate: on VEP P1 it ran ONE
 * search of 1242 iterations without converging (max_time, fval=20.2)
 * while 'fides' with BFGS converged in ~99 iterations to 3.1e-09.
 * Verified with validation/test_gn_hessian.c.
 *
 * The result is symmetric bit for bit (the mirror copies, it does not
 * recompute), so its row-major and column-major layouts are one array. */
static int ls_gn_hessian_assemble(experiment_total *exp, const char *who, const double *x,
                                  output_function *res, int n, double value, const double *g,
                                  double *H)
{
    memset(H, 0, (size_t) n * n * sizeof(double));
    if (res->J != NULL && res->size_j > 0 && (res->size_j % n) == 0) {
        const int m = res->size_j / n;
        const double beta = 0.0;
        const int conv = ls_gn_convention(exp->test.bench.type);
        /* alpha follows from the convention, it is NOT always 2. See
         * ls_gn.c. */
        double alpha = ls_gn_alpha(conv);
        int i, j;

        /* GN_NONE means the class has no residuals and Gauss-Newton is not
         * defined for it. input_module.c refuses fides.gn for those classes
         * (ERROR[47]), so this is unreachable from an XML run; it is kept
         * for a caller that reaches callfides_ some other way. 2*J^T*J on a
         * Jacobian that does exist is still a descent direction, which is a
         * better defect than aborting mid-campaign -- but it is said out
         * loud. */
        if (conv == GN_NONE) {
            static int warned_conv = 0;
            if (!warned_conv) {
                warned_conv = 1;
                fprintf(stderr, "WARNING: %s has no Gauss-Newton convention "
                        "declared for typebench '%s'. Falling back to hess=2*J^T*J; "
                        "if the problem does not minimise sum(r^2) the Hessian comes "
                        "out badly scaled.\n", who,
                        exp->test.bench.type ? exp->test.bench.type : "(null)");
            }
        }

        /* <log_search> 1: the Hessian is built from the Jacobian fides steps
           with, J_y = J_x D -- column j times dx_j/dy_j, the chain rule
           calcj_ applies for NL2SOL -- and the NORM correction below takes
           the gradient in y the same way, so (J_y^T J_y - g_y g_y^T)/||R||.
           In place: res is the caller's to free. Nothing in the natural
           variant. */
        hpcopt_sampling_jacobian_to_method(exp->test.bench.sampling, x, res->J, m);
        dsyrk_("U", "T", &n, &m, &alpha, res->J, &m, &beta, H, &n);
        for (i = 0; i < n; i++)
            for (j = i + 1; j < n; j++)
                H[i * n + j] = H[j * n + i];

        /* f = ||R||  =>  hess f ~= (J^T J - g g^T) / ||R||, with ||R|| = f.
         * Applied AFTER dsyrk because it needs the complete gradient.
         * Without this the Hessian comes out ~1/(2||R||) times too small: on
         * VEP, with ||R|| ~ 3.6e-09 near the optimum, about 1e8 times. Such a
         * Hessian makes the quadratic model promise huge steps that are then
         * rejected, the trust region shrinks, and the search spends hundreds
         * of iterations without progress. Measured: on VEP P1 every search
         * died at max_time after 400-640 iterations without converging. */
        if (conv == GN_NORM && value > 0.0 && isfinite(value)) {
            const double inv = 1.0 / value;
            for (i = 0; i < n; i++)
                for (j = 0; j < n; j++)
                    H[j * n + i] = (H[j * n + i] - g[i] * g[j]) * inv;
        }
        return 0;
    }
    return -1;
}
/* --- END gn_shared --- */

static void fides_eval_cb(const double *x, double *f, double *g, double *H,
                          void *ctx_)
{
    fides_ctx *c = (fides_ctx *) ctx_;
    experiment_total *exp = c->exp;
    const int n = exp->test.bench.dim;
    output_function *res;
    double value, *xn;
    int cost_mode[5] = { 1, 0, 0, 0, 0 };    /* the mode to put back after a cost alone */
    /* what the objective computes when fides asks for the derivatives: the
       Jacobian of the Gauss-Newton Hessian (H given), or the gradient */
    const int deriv_kind = (H != NULL) ? LS_DERIV_JACOBIAN : LS_DERIV_GRADIENT;

    /* Budget by EVALUATIONS, same as calcr_/calcj_. fides has no maxeval
     * option, so it is given maxiter, and until now we relied on it spending
     * exactly one evaluation per iteration. That holds today, but it is an
     * accident of the algorithm, not a contract: a rejected step or an extra
     * reflection would break the budget without warning. `ls_budget_stop` watches
     * both things -- the evaluation counter that callfides_ armed with
     * ls_budget_reset, and the global time -- and when it says time is up NO
     * evaluation happens: the stop is answered -- DBL_MAX with zero derivatives,
     * fides_wrap.hpp -- and fides ends on that iteration at its best point. The
     * same answer when fides asks for the derivatives and the last evaluation of
     * that kind took longer than the time left before <maxtime>
     * (ls_budget_deriv_refuse): it would end past it. */
    if (ls_budget_stop((void *) exp, LS_T_SAFETY) ||
        (g != NULL && ls_budget_deriv_refuse((void *) exp, deriv_kind))) {
        c->budget_exhausted = 1;
        *f = DBL_MAX;
        if (g != NULL) memset(g, 0, n * sizeof(double));
        if (H != NULL) memset(H, 0, (size_t) n * n * sizeof(double));
        /* NOT AN EVALUATION, AND NOT COUNTED AS ONE: the objective was not
           called. inner_ls_evals -- what callfides_ adds to the run's count --
           and the anytime record count the evaluations past this test only, the
           way calcr_/calcj_ and callcmaes_ count past theirs and dhc and misqp
           take the guard's refusals back out (localsolver.f90). */
        return;
    }
    exp->execution.inner_ls_evals++;

    /* x is fides' iterate, in the method's coordinates: natural, or with
       <log_search> 1 the sampling space's -- the box callfides_ hands fides is
       the method's (problem1%XL/XU) -- and the objective gets its natural image
       xn, as in calcr_/calcj_. The derivatives come back with respect to x and
       are turned into the ones fides steps with below (the chain rule). */
    xn = hpcopt_eval_point(exp, (double *) x, n, "fides_eval_cb (the method's point, before E)");
    hpcopt_check_box(exp, xn, n, "fides_eval_cb");

    /* THE COST ALONE when g is NULL: fides_wrap.cpp asks for it first at every
       trial point, and for the derivatives only where fides can take the step
       (fides_wrap.hpp). On AMIGO the cost with its sensitivities can cost four
       orders of magnitude more than the cost alone exactly where the model is
       hardest to integrate: B2, ScatterSearch + fides, seed 1, the cost of fides'
       first trial point failed in 0.10 s and the cost with sensitivities ran for
       1208 s and failed too -- the run that ended 1265 s into a 120 s budget. In
       the mode of the global phase, so the anytime record takes it as a cost;
       callfides_' mode is put back right after. */
    if (g == NULL) {
        cost_mode[0] = exp->execution.compute_costfunction;
        cost_mode[1] = exp->execution.compute_residual;
        cost_mode[2] = exp->execution.compute_jacobian;
        cost_mode[3] = exp->execution.compute_hessian;
        cost_mode[4] = exp->execution.compute_gradient;
        setcomputeopt_(exp, 1, 0, 0, 0, 0);
    }
    res = (output_function *) c->func(xn, (void *) exp);
    if (g != NULL) ls_budget_deriv_done(deriv_kind);
    hpcopt_eval_point_release(x, xn);
    hpcopt_anytime_eval(exp, exp, res->value, ANYTIME_SITE_FIDES);   /* recorded in cost mode, else counted */
    value = res->value;
    /* A POINT THAT CANNOT BE EVALUATED IS +inf HERE, not DBL_MAX: DBL_MAX is the
       stop the guard answers above, and fides_wrap.cpp ends the search on it,
       where a point the model cannot evaluate is a rejected step and the search
       goes on (fides_wrap.hpp). The objective's own "not evaluable" -- NaN, an
       infinity, +-DBL_MAX (AMIGO's failed integration, the PEtab seam) -- is
       that point. */
    if (!(value > -DBL_MAX && value < DBL_MAX)) value = INFINITY;
    if (g == NULL) {
        setcomputeopt_(exp, cost_mode[0], cost_mode[1], cost_mode[2], cost_mode[3], cost_mode[4]);
        *f = value;
        deallocateoutputfunction_(res, exp);
        return;
    }

    /* Without a usable gradient the point is marked non-evaluable, a zero
     * gradient is NOT returned: a null gradient with a finite value is
     * indistinguishable from a stationary point and the optimizer stops
     * declaring success. Same convention as the NLopt path. */
    if (res->g != NULL && res->size_grad == n) {
        memcpy(g, res->g, n * sizeof(double));
        fides_gradient_to_method(exp->test.bench.sampling, x, g, n);
    } else {
        memset(g, 0, n * sizeof(double));
        value = INFINITY;
        {
            static int warned = 0;
            if (!warned) {
                warned = 1;
                fprintf(stderr, "WARNING: fides asked for a gradient and the benchmark "
                        "does not provide one (size_grad=%d, expected %d). The point is "
                        "marked as non-evaluable.\n", res->size_grad, n);
            }
        }
    }

    /* Gauss-Newton: H from J in the class's convention, the chain rule
       included (ls_gn_hessian_assemble, above). */
    if (H != NULL && ls_gn_hessian_assemble(exp, "fides.gn", x, res, n, value, g, H) != 0) {
        value = INFINITY;     /* not evaluable, as above: a rejected step */
        {
            static int warned_j = 0;
            if (!warned_j) {
                warned_j = 1;
                fprintf(stderr, "WARNING: fides.gn asked for a Jacobian and there "
                        "is none (size_j=%d, dim=%d). Use plain 'fides', which "
                        "approximates the Hessian with BFGS and only needs the "
                        "gradient.\n",
                        res->size_j, n);
            }
        }
    }

    *f = value;

    deallocateoutputfunction_(res, exp);
}

/* The status a fides local search reports, given the raw code fides returned,
 * whether the per-evaluation guard cut the search, and the best value reached.
 *
 * The budget wins over every code fides can return. When the guard fires,
 * fides_eval_cb answers DBL_MAX without evaluating anything, so a search that
 * ALREADY had a finite best sees two iterations with the same value, fides
 * computes a difference of 0 < fatol and terminates with code 1 -- ftol, a
 * convergence it never reached. The wrapper's own recode does not catch that
 * one either: it fires only when the best is not finite (-6). So until this
 * function existed, a local search killed by the clock was tabulated as a
 * convergence and the only thing saying otherwise was the budget_exhausted=1
 * suffix on the printed line, which no collector read. Whatever fides called
 * it, what stopped the search was the budget.
 *
 * Extracted VERBATIM by validation/run_all_tests.sh (block 1g) into
 * validation/test_fides_exit.c, so the rule cannot be tested in copy while the
 * shipped one rots.
 */
static int fides_final_status(int code, int budget_exhausted, double fbest)
{
    if (budget_exhausted)
        return FIDES_BUDGET;

    /* Belt-and-braces duplicate of fides_wrap.cpp:152, which already maps a
     * convergence code carrying a non-evaluable best (fbest == DBL_MAX) to
     * FIDES_NO_EVALUABLE before it returns. Reached through fidescpp_minimize this
     * second rule is therefore UNREACHABLE. It is kept so the decision is
     * complete on its own -- the unit test drives fides_final_status directly,
     * with no wrapper in front of it -- and so a future caller that does not go
     * through fides_wrap cannot lose the convention.
     *
     * It must stay restricted to the three convergence codes 1, 2 and 3. On the
     * exception path fides_wrap returns -100 without ever writing *fval, so the
     * fbest this function is handed there is STALE: whatever the caller had in
     * *F0 before the search. Widening the rule to -100 would relabel an
     * exception as a non-evaluable point on the strength of a value that says
     * nothing about the search that just failed. */
    if ((code == 1 || code == 2 || code == 3) && !(fbest < DBL_MAX))
        return FIDES_NO_EVALUABLE;

    return code;
}

/* mode: 0 = Hessian from fides' internal BFGS (gradient only)
 *       1 = exact Gauss-Newton Hessian 2*J^T*J (also requests the Jacobian) */
/* MIND THE TYPE OF maxevals. localsolver.f90 passes
 * local_solver_vars%evals_per_iter, which is a 4-byte INTEGER
 * (scattersearchtypes.f90:40). Declaring it `long *` here reads 8 bytes: the
 * upper 4 are the adjacent field (n_minimum), so what arrives is
 * evalmax + n_minimum*2^32.
 *
 * This is neither theoretical nor equally severe at the three sites: in
 * callnlopt_ the cast to int truncated it and masked the problem, but in
 * callfides_ the 64-bit value is used WHOLE in ls_budget_reset, which armed the
 * budget with ~4e9 evaluations -- meaning fides' evaluation cap was DEAD -- and
 * in callcmaes_ it arrived as garbage in stopMaxFunEvals.
 *
 * Same defect already fixed in callnl2sol_ (see :353). `iter` IS INTEGER(C_LONG)
 * and stays a long. */
void callfides_(void *exp1_, void *(*fitnessfunction)(double*, void*),
                double *x0, double *F0, long *neval, int *maxevals,
                long *iter, double *XU, double *XL, int *mode)
{
    experiment_total *exp1 = (experiment_total *) exp1_;
    const int dim = exp1->test.bench.dim;
    const int use_gn = (*mode != 0);
    fides_ctx ctx;
    long nevals = 0, refused;
    int niter = 0, code, raw_code;
    char exit_suffix[96];
    double maxtime_s;

    ctx.func = fitnessfunction;
    ctx.exp  = exp1;
    ctx.budget_exhausted = 0;

    ls_bound_check("fides", exp1, x0, XL, XU);
    if (use_gn) {
        /* Printed BEFORE the first evaluation, because that is now when it is
         * known: the convention is a property of the class, not of the point.
         * The old message could only appear after an evaluation had been
         * classified, and said nothing at all when the classification failed. */
        static int announced = 0;
        if (!announced) {
            announced = 1;
            printf("fides.gn: cost convention for typebench '%s' = %s\n",
                   exp1->test.bench.type ? exp1->test.bench.type : "(null)",
                   ls_gn_convention_name(ls_gn_convention(exp1->test.bench.type)));
            fflush(stdout);
        }
        ls_check_residual_convention(exp1, fitnessfunction, x0);
    }

    /* (exp, cost, residuals, Jacobian, Hessian, gradient). The struct's Hessian
     * is NOT requested: in GN mode we build it here from J, which is a single
     * sensitivity solve instead of one per parameter. */
    /* In GN mode the RESIDUALS are requested too (2nd argument). They no longer
     * decide the Hessian's scale -- that is ls_gn_convention(bench.type), fixed
     * before the first evaluation -- but they are what
     * ls_check_residual_convention compares the cost against, and they cost no
     * extra simulation: whatever produces the Jacobian already computes them in
     * the same pass (on parPE, g_eval_jac returns J and R together). */
    if (use_gn) setcomputeopt_(exp1, 1, 1, 1, 0, 1);
    else        setcomputeopt_(exp1, 1, 0, 0, 0, 1);

    exp1->execution.inner_ls_evals = 0;

    /* Same global budget as the rest of the local solvers. */
    maxtime_s = ls_budget_time_left(exp1, LS_T_SAFETY);
    ls_budget_reset((long) *maxevals);

    code = fidescpp_minimize(dim, x0, F0, XL, XU, fides_eval_cb, (void *) &ctx,
                             use_gn, (int) *maxevals, maxtime_s, &nevals, &niter);

    /* THE EVALUATIONS THIS SEARCH MADE, and only those: inner_ls_evals, which
     * fides_eval_cb increments past the guard and nowhere else. `nevals` is
     * fides' count of callbacks, and a callback the guard refused evaluated
     * nothing -- it answers the stop sentinel at once. Adding it put points
     * nobody evaluated into /global/n_eval, and through the record's count of
     * them into the anytime record's n_eval (measurement T, 2026-10-20; B2 fides.gn at
     * 120 s: a final refinement started past the budget printed local_evals=2
     * for two refusals and no evaluation). Every other local solver counts past
     * its guard: calcr_/calcj_ and callcmaes_ ask before they count, dhc and
     * misqp take the guard's refusals back out (localsolver.f90). */
    refused = nevals - exp1->execution.inner_ls_evals;
    if (refused < 0) refused = 0;
    *neval = *neval + exp1->execution.inner_ls_evals;

    /* The reason for stopping matters: a `point_not_evaluable` because the
     * benchmark provides no derivatives and one because the budget ran out are
     * not the same thing, and they would read identically in the table.
     *
     * And this was not theoretical. In job 9122983, 100% of VEP's -6 codes were
     * searches that eSS launched with the global time ALREADY exhausted and that
     * the guard rejects at the first evaluation (niter=1, local_evals=2): 36 out
     * of P3's 61. They measure NOTHING about fides and were counted as a
     * derivative failure, which made P3 look like 41% useful codes when among
     * those that actually ran it was 100%. Conflating "the point cannot be
     * evaluated" with "there is no budget left" is exactly the kind of lie this
     * branch is after.
     *
     * The line marker stays: it also applies to searches that DID run and were
     * truncated, where the code is set by fides -- and those were exactly the
     * ones the first version of this recode missed, because it only fired on
     * -6. The rule now lives in fides_final_status, which has a unit test. */
    raw_code = code;
    code = fides_final_status(code, ctx.budget_exhausted, *F0);

    /* The recode is deliberately lossy: it answers what STOPPED the search, not
     * what fides called it. Keep the raw code on the line as well, so a reader
     * can still tell apart a search the guard cut (raw=1, ftol it never reached)
     * from one fides itself ended, and so the recode can be audited from the log
     * instead of trusted. The exit=<code> (<name>) prefix the collectors parse
     * is unchanged, and the suffix stays empty -- byte for byte the old line --
     * whenever nothing was recoded and the budget held. */
    exit_suffix[0] = 0;
    if (ctx.budget_exhausted || code != raw_code)
        snprintf(exit_suffix, sizeof exit_suffix, "%s raw=%d",
                 ctx.budget_exhausted ? " budget_exhausted=1" : "", raw_code);
    /* local_evals is what the search evaluated; the callbacks the guard refused
       are said apart, when there were any, so the line still adds up to what
       fides itself counted. */
    if (refused > 0) {
        size_t used = strlen(exit_suffix);
        snprintf(exit_suffix + used, sizeof exit_suffix - used, " refused=%ld", refused);
    }

    printf("fides gn=%d exit=%d (%s) fval=%.10e niter=%d local_evals=%ld%s\n",
           use_gn, code, fidescpp_status_str(code), *F0, niter, exp1->execution.inner_ls_evals,
           exit_suffix);

    setcomputeopt_(exp1, 1, 0, 0, 0, 0);
}


/* --- BEGIN fidesc adapter (extracted by validation/run_all_tests.sh, block 1fc) ---
 *
 * fidesc AS A LOCAL SOLVER: 'fidesc' and 'fidesc.gn'.
 * fidesc is the bit-exact C translation of fides 0.8.2 vendored in src/fidesc.
 * 'fidesc' is FIDES_FUN_FG with fidesc's BFGS; 'fidesc.gn' is FIDES_FUN_FGH with
 * no scheme and the Gauss-Newton matrix of the class's convention, built here by
 * ls_gn_hessian_assemble (the gn_shared region above, which fides.gn uses too).
 * RES mode is not used: it imposes 0.5 sum(r^2), which is wrong for PEtab v4 and
 * another function for VEP. One optimizer per search.
 *
 * What the fides-cpp wrapper needed and this does not: the stop sentinel (the
 * monitor ends the search), the trial clamp (fidesc projects trials as fides
 * does), cost-increase-as-rejection (fides 0.8.2 never accepts an increase),
 * fatol = DBL_MIN, gatol = 0, the forced FULL subspace and the 1 s maxtime
 * floor: fidesc runs with fides' defaults, and two budgets, maxiter and
 * maxtime. */

#define FIDESC_EXCEPTION     (-100)   /* fidesc returned an error: the status is logged */
#define FIDESC_EVAL_OK       0
#define FIDESC_EVAL_BAD      1        /* the objective could not give what was asked */
#define FIDESC_EVAL_REFUSED  2        /* a guard refused: nothing was evaluated */

typedef struct {
    void *(*func)(double*, void*);
    experiment_total *exp;
    long maxevals;             /* the search's evaluation cap, *maxevals */
    double accepted;           /* fidesc's accepted value; +inf until the monitor's first call */
    int budget_exhausted;      /* a guard refused an evaluation */
    int cap_stop;              /* the monitor ended the search on maxevals */
} fidesc_ctx;

/* THE ANSWER FOR A POINT THAT IS NOT EVALUATED: f = +inf and NaN derivatives.
 * fidesc rejects such a trial step (and at x0 ends the search in its setup with
 * not_finite); the callback still returns 0, because a non-zero return aborts
 * the search (FIDES_ERR_CALLBACK, fidesc.h). */
static void fidesc_not_evaluable(int n, double *f, double *g, double *H)
{
    size_t k;

    *f = INFINITY;
    for (k = 0; k < (size_t) n; k++) g[k] = NAN;
    if (H != NULL)
        for (k = 0; k < (size_t) n * (size_t) n; k++) H[k] = NAN;
}

/* THE COST ALONE at a trial point, in the global phase's mode, so the anytime
 * record takes it as a cost, with the search's mode put back after it. Guarded
 * by ls_budget_stop; a refused call is not counted. x is in the method's
 * coordinates and the objective gets its natural image (E). */
static int fidesc_eval_cost(fidesc_ctx *c, const double *x, double *cost)
{
    experiment_total *exp = c->exp;
    const int n = exp->test.bench.dim;
    output_function *res;
    double *xn;
    int mode[5];

    if (ls_budget_stop((void *) exp, LS_T_SAFETY)) {
        c->budget_exhausted = 1;
        return FIDESC_EVAL_REFUSED;
    }
    exp->execution.inner_ls_evals++;
    xn = hpcopt_eval_point(exp, (double *) x, n, "fidesc_eval_cost (the method's point, before E)");
    hpcopt_check_box(exp, xn, n, "fidesc_eval_cost");
    mode[0] = exp->execution.compute_costfunction;
    mode[1] = exp->execution.compute_residual;
    mode[2] = exp->execution.compute_jacobian;
    mode[3] = exp->execution.compute_hessian;
    mode[4] = exp->execution.compute_gradient;
    setcomputeopt_(exp, 1, 0, 0, 0, 0);
    res = (output_function *) c->func(xn, (void *) exp);
    hpcopt_eval_point_release(x, xn);
    hpcopt_anytime_eval(exp, exp, res->value, ANYTIME_SITE_FIDESC);   /* cost mode: recorded */
    setcomputeopt_(exp, mode[0], mode[1], mode[2], mode[3], mode[4]);
    *cost = res->value;
    deallocateoutputfunction_(res, exp);
    return (*cost > -DBL_MAX && *cost < DBL_MAX) ? FIDESC_EVAL_OK : FIDESC_EVAL_BAD;
}

/* THE COST WITH ITS DERIVATIVES, in the search's mode: the gradient, in the
 * method's coordinates (fides_gradient_to_method), and with H the Gauss-Newton
 * matrix (ls_gn_hessian_assemble). Guarded by ls_budget_stop and, before the
 * objective call, by ls_budget_deriv_refuse (block 1b); a refused call is not
 * counted. A value the objective could not compute (DBL_MAX, NaN, an infinity)
 * or a missing derivative is answered as not evaluable. */
static int fidesc_eval_full(fidesc_ctx *c, const double *x, double *f, double *g, double *H)
{
    experiment_total *exp = c->exp;
    const int n = exp->test.bench.dim;
    const int deriv_kind = (H != NULL) ? LS_DERIV_JACOBIAN : LS_DERIV_GRADIENT;
    output_function *res;
    double value, *xn;
    int rc = FIDESC_EVAL_OK;

    if (ls_budget_stop((void *) exp, LS_T_SAFETY) ||
        ls_budget_deriv_refuse((void *) exp, deriv_kind)) {
        c->budget_exhausted = 1;
        fidesc_not_evaluable(n, f, g, H);
        return FIDESC_EVAL_REFUSED;
    }
    exp->execution.inner_ls_evals++;
    xn = hpcopt_eval_point(exp, (double *) x, n, "fidesc_eval_full (the method's point, before E)");
    hpcopt_check_box(exp, xn, n, "fidesc_eval_full");
    res = (output_function *) c->func(xn, (void *) exp);
    ls_budget_deriv_done(deriv_kind);
    hpcopt_eval_point_release(x, xn);
    hpcopt_anytime_eval(exp, exp, res->value, ANYTIME_SITE_FIDESC);   /* not cost mode: counted */
    value = res->value;
    if (!(value > -DBL_MAX && value < DBL_MAX)) rc = FIDESC_EVAL_BAD;
    if (rc == FIDESC_EVAL_OK) {
        if (res->g != NULL && res->size_grad == n) {
            memcpy(g, res->g, n * sizeof(double));
            fides_gradient_to_method(exp->test.bench.sampling, x, g, n);
        } else {
            static int warned_g = 0;
            rc = FIDESC_EVAL_BAD;
            if (!warned_g) {
                warned_g = 1;
                fprintf(stderr, "WARNING: fidesc asked for a gradient and the benchmark "
                        "does not provide one (size_grad=%d, expected %d). The point is "
                        "marked as non-evaluable.\n", res->size_grad, n);
            }
        }
    }
    if (rc == FIDESC_EVAL_OK && H != NULL &&
        ls_gn_hessian_assemble(exp, "fidesc.gn", x, res, n, value, g, H) != 0) {
        static int warned_j = 0;
        rc = FIDESC_EVAL_BAD;
        if (!warned_j) {
            warned_j = 1;
            fprintf(stderr, "WARNING: fidesc.gn asked for a Jacobian and there is none "
                    "(size_j=%d, dim=%d). Use plain 'fidesc', which approximates the "
                    "Hessian with BFGS and only needs the gradient.\n", res->size_j, n);
        }
    }
    if (rc == FIDESC_EVAL_OK) *f = value;
    else fidesc_not_evaluable(n, f, g, H);
    deallocateoutputfunction_(res, exp);
    return rc;
}

/* fidesc's objective (fides_fgh_fn). x0 -- the accepted value is still +inf --
 * is one full evaluation. Every later point is evaluated COST FIRST: the cost
 * alone, and the derivatives only when it is below the accepted value. fides
 * 0.8.2 rejects every step whose cost is not below it, and a rejected finite
 * trial and a non-finite one leave the radius and the iterate the same
 * (fidesc loop.c: fx_update_tr_radius, fx_check_convergence), so the +inf
 * answer changes no iterate -- except where the subproblem's qpval is NaN.
 * test_fidesc_cb.c compares whole runs against full evaluation. */
static int fidesc_cb(const double *x, double *f, double *g, double *H, void *ctx_)
{
    fidesc_ctx *c = (fidesc_ctx *) ctx_;
    const int n = c->exp->test.bench.dim;
    double cost;

    if (c->accepted < INFINITY) {
        if (fidesc_eval_cost(c, x, &cost) != FIDESC_EVAL_OK || !(cost < c->accepted)) {
            fidesc_not_evaluable(n, f, g, H);
            return 0;
        }
    }
    (void) fidesc_eval_full(c, x, f, g, H);
    return 0;
}

/* fidesc's monitor (fides_monitor_fn), called at every loop head where fidesc
 * goes on, never in its setup. It keeps the accepted value for the callback and
 * stops the search (status ok, exitflag max_iter, stopped = 1) when a guard
 * refused an evaluation or the search has made maxevals evaluations, cost-only
 * ones included. It asks no budget function: the guard counts every call it is
 * asked as an evaluation, so it stays in the callback (block 1fc pins this). */
static int fidesc_monitor(const fides_progress *p, void *ctx_)
{
    fidesc_ctx *c = (fidesc_ctx *) ctx_;

    c->accepted = p->fval;
    if (c->budget_exhausted) return 1;
    if (c->exp->execution.inner_ls_evals >= c->maxevals) {
        c->cap_stop = 1;
        return 1;
    }
    return 0;
}

/* THE CODE A fidesc SEARCH REPORTS, in this order: -7 when a guard refused an
 * evaluation or the cap stopped it (whatever fidesc called it); -6 when the
 * setup ran and no finite point was seen (x0 not evaluable); fidesc's exitflag
 * when it returned ok or RuntimeError (1 ftol, 2 xtol, 3 gtol, -1 max_iter,
 * -2 max_time, -3 not_finite, -4 exceeded_boundary, -5 delta_too_small); -100
 * for any other error (LinAlgError, MemoryError, ...). */
static int fidesc_exit_code(int status, const fides_result *r, int budget_exhausted, int cap_stop)
{
    if (budget_exhausted || cap_stop) return FIDES_BUDGET;
    if (r->initialized && !(r->fval_min < INFINITY)) return FIDES_NO_EVALUABLE;
    if (status == FIDES_OK || status == FIDES_ERR_RUNTIME) return r->exitflag;
    return FIDESC_EXCEPTION;
}

/* The name of a code, as fides-cpp's fides_status_str names it. */
static const char *fidesc_exit_str(int code)
{
    switch (code) {
        case    1: return "ftol";
        case    2: return "xtol";
        case    3: return "gtol";
        case    0: return "did_not_run";
        case   -1: return "max_iter";
        case   -2: return "max_time";
        case   -3: return "not_finite";
        case   -4: return "exceeded_boundary";
        case   -5: return "delta_too_small";
        case   -6: return "point_not_evaluable";
        case   -7: return "budget_exhausted";
        case -100: return "exception";
        default:   return "unknown";
    }
}

/* The problem, the scheme and the options of one search. fides' defaults but
 * two budgets: maxiter = the evaluation cap, and maxtime = the time left, with
 * ls_budget_time_left's no-limit 1.0e30 handed over as INFINITY. */
static void fidesc_configure(int use_gn, int maxevals, double t, fidesc_ctx *c,
                             fides_fun *fun, fides_hessian_update *hu, fides_options *opt)
{
    memset(fun, 0, sizeof *fun);
    fun->kind = use_gn ? FIDES_FUN_FGH : FIDES_FUN_FG;
    fun->fgh  = fidesc_cb;
    fun->ctx  = (void *) c;
    fides_hessian_update_init(hu, use_gn ? FIDES_HU_NONE : FIDES_HU_BFGS);
    fides_options_default(opt);
    opt->maxiter = (double) maxevals;
    opt->maxtime = (t >= 1.0e30) ? INFINITY : t;
}

/* The line the collectors parse, fides-cpp's format; -100 adds fidesc's status. */
static void fidesc_log_line(int use_gn, int code, double fval, long niter, long evals, int status)
{
    printf("fidesc gn=%d exit=%d (%s) fval=%.10e niter=%ld local_evals=%ld%s",
           use_gn, code, fidesc_exit_str(code), fval, niter, evals,
           code == FIDES_BUDGET ? " budget_exhausted=1" : "");
    if (code == FIDESC_EXCEPTION) printf(" status=%s", fides_status_name(status));
    printf("\n");
    fflush(stdout);
}

/* mode: 0 = 'fidesc' (BFGS), 1 = 'fidesc.gn' (Gauss-Newton). The parameters are
 * callfides_' own, types included: maxevals is the 4-byte
 * local_solver_vars%evals_per_iter (see the note above callfides_). iter is not
 * written, as in callfides_. x0 and F0 become fidesc's best point whenever it
 * saw a finite one; *neval grows by the evaluations made. */
void callfidesc_(void *exp1_, void *(*fitnessfunction)(double*, void*),
                 double *x0, double *F0, long *neval, int *maxevals,
                 long *iter, double *XU, double *XL, int *mode)
{
    experiment_total *exp1 = (experiment_total *) exp1_;
    const int dim = exp1->test.bench.dim;
    const int use_gn = (*mode != 0);
    fidesc_ctx ctx;
    fides_fun fun;
    fides_hessian_update hu;
    fides_options opt;
    fides_optimizer *o = NULL;
    fides_result r;
    double t;
    int status, code, k;

    (void) iter;
    ctx.func = fitnessfunction;
    ctx.exp = exp1;
    ctx.maxevals = (long) *maxevals;
    ctx.accepted = INFINITY;
    ctx.budget_exhausted = 0;
    ctx.cap_stop = 0;

    ls_bound_check("fidesc", exp1, x0, XL, XU);
    if (use_gn) {
        static int announced = 0;
        if (!announced) {
            announced = 1;
            printf("fidesc.gn: cost convention for typebench '%s' = %s\n",
                   exp1->test.bench.type ? exp1->test.bench.type : "(null)",
                   ls_gn_convention_name(ls_gn_convention(exp1->test.bench.type)));
            fflush(stdout);
        }
        ls_check_residual_convention(exp1, fitnessfunction, x0);
    }
    /* (exp, cost, residuals, Jacobian, Hessian, gradient), as callfides_. */
    if (use_gn) setcomputeopt_(exp1, 1, 1, 1, 0, 1);
    else        setcomputeopt_(exp1, 1, 0, 0, 0, 1);
    exp1->execution.inner_ls_evals = 0;
    ls_budget_reset((long) *maxevals);
    t = ls_budget_time_left(exp1, LS_T_SAFETY);
    if (ls_budget_nlopt_maxtime(t) < 0.0) {
        /* No time left: no optimizer, nothing evaluated, x0 and F0 as they
         * came. After the reset, which clears the flag, as in callnlopt_.
         * The line says fval=DBL_MAX, as callfides_ does: no search ran, and
         * *F0 is not necessarily set by the caller (an earlier version logged
         * it and printed garbage such as 8.4879831639e-312). */
        ls_budget_mark_search_skipped();
        fidesc_log_line(use_gn, FIDES_BUDGET, DBL_MAX, 0L, 0L, FIDES_OK);
        setcomputeopt_(exp1, 1, 0, 0, 0, 0);
        return;
    }
    fidesc_configure(use_gn, *maxevals, t, &ctx, &fun, &hu, &opt);
    status = fides_create(&o, dim, 0, XL, XU, &fun, use_gn ? NULL : &hu, &opt);
    if (status != FIDES_OK) {
        /* NaN bounds, lb > ub, NOMEM: no search, and no fides_result to read;
         * fval=DBL_MAX on the line, as on the no-time path above. */
        fidesc_log_line(use_gn, FIDESC_EXCEPTION, DBL_MAX, 0L, 0L, status);
        setcomputeopt_(exp1, 1, 0, 0, 0, 0);
        return;
    }
    fides_set_monitor(o, fidesc_monitor, (void *) &ctx);
    status = fides_minimize(o, x0, NULL, 0u, &r);
    /* THE BEST POINT, on every end that saw one (fidesc tracks only points
     * whose f, g and H are finite); read before fides_destroy frees it. */
    if (r.fval_min < INFINITY) {
        for (k = 0; k < dim; k++) x0[k] = r.x_min[k];
        *F0 = r.fval_min;
    }
    code = fidesc_exit_code(status, &r, ctx.budget_exhausted, ctx.cap_stop);
    fides_destroy(o);
    *neval = *neval + exp1->execution.inner_ls_evals;
    fidesc_log_line(use_gn, code, *F0, r.iterations, exp1->execution.inner_ls_evals, status);
    setcomputeopt_(exp1, 1, 0, 0, 0, 0);
}
/* --- END fidesc adapter --- */


/* --- BEGIN cmaes_initial_sigma (extracted by validation/run_all_tests.sh) ---
 *
 * THE INITIAL STEP SIZE OF A CMA-ES LOCAL SEARCH.
 *
 * callcmaes_ used to set `sigma[i] = (XU[i] - XL[i]) / 4.0` under a comment
 * that says "As local solver, we use a smaller sigma to search locally". A
 * quarter of the box is not a smaller sigma. It is pycma's recommendation for
 * a GLOBAL search started from an arbitrary point, and a local solver is not
 * started from an arbitrary point: the eSS hands it a refset member that has
 * already survived a selection. Starting a search there with a global step
 * throws the point away and re-searches the whole box on the local search's
 * budget.
 *
 * That was the diagnosis. It was then MEASURED -- two replicates of three
 * rules x three seeds on VEP P1, six draws per rule, plus two replicates of
 * three rules x two seeds on BBOB f1/f15 -- and the measurement does NOT
 * support it as the cause of the 2.8 finding
 * (internal note 2026-09-13-cmaes-sigma):
 *
 *   - On VEP P1 the effect is real, consistent and small. Every summary
 *     favours a smaller step (median final cost 2.514e-2 for range4, 2.451e-2
 *     range10, 2.394e-2 local; improved fraction 9.2 %, 10.9 %, 13.7 %) and
 *     none of it reaches significance: Mann-Whitney U against range4 is 27 for
 *     range10 and 25 for local, where n=6 vs 6 needs U >= 31 at the two-sided
 *     5 % level. The shift is 2-5 % of a quantity whose own spread across
 *     draws is 13 %.
 *   - On BBOB it shows up clearly: f15 (multimodal) has range4 worst at every
 *     one of four order statistics, mean gap to the optimum 8.54 against 5.22
 *     (range10) and 4.73 (local); f1 reaches the optimum under all three.
 *
 * What DOES bound cmaes on VEP P1 is the budget: 100 % of 414 searches end on
 * `maxevals` under every rule, none on a convergence test, because <evalmax>
 * is 8500 for an 85-dimensional problem -- 100*dim, 500 generations at lambda
 * 17. And 45 % of the LS_AUDIT rows are searches that never ran at all: past
 * maxtime - LS_T_SAFETY the ls_budget guard returns at generation 0 and the
 * point goes straight back, which is most of what 2.8 read as "94 % gave the
 * point back unchanged".
 *
 * So `range4` stayed the default in 2026-09. The pre-registered bar was
 * "improved % up and final cost down on all three VEP seeds", and it turned out
 * not to be testable as written: cmaes seeded itself from the clock (see the
 * seed note below), so three seeds were three independent draws and not three
 * paired comparisons. The rule is selectable, which is what lets a later
 * measurement change the answer and keeps every campaign recorded against
 * range/4 reproducible by name (HPCOPT_CMAES_SIGMA=range4). A bare fraction of
 * the box is accepted as well, so a fourth rule needs no fourth name.
 *
 * THE DEFAULT IS `local` SINCE 2026-10-21. That measurement was made on a search
 * that did not yet run in box units (it does since 6ca5027: the step is now a
 * fraction of every coordinate's width with an isotropic covariance) and at a
 * budget of 100*dim. At the programme's 10*dim (internal note 2026-10-21-cmaes-dfo)
 * the difference is no longer small: of the local searches ScatterSearch made on
 * B4, B6 and VEP P1/P2/P4 in both search spaces in 60 s, 21 of 93 improved their
 * start point with range4, 33 of 83 with range10 and 62 of 93 with local; on the
 * 54 NIST StRD searches from the official start points 34, 40 and 41 reach
 * LRE >= 4. A twentieth of the box is still a step CMA-ES's own step-size
 * control can grow from when the start is far from the optimum.
 */
#define CMAES_SIGMA_RULE_ENV     "HPCOPT_CMAES_SIGMA"
#define CMAES_SIGMA_RULE_DEFAULT "local"
#define CMAES_SIGMA_LOCAL_FRAC   0.05
/* The floor under one coordinate's initial step. A coordinate whose bounds
 * coincide would otherwise hand c-cmaes a 0, and a 0 there is not "hold this
 * coordinate fixed".
 *
 * What it actually does, from the c-cmaes source rather than from the shape of
 * the expression: cmaes_init sums the squares of the standard deviations into
 * `trace` and sets rgD[i] = rgInitialStds[i] * sqrt(N/trace) (cmaes.c:305,
 * 369) -- a MULTIPLICATION, so this is not a division by zero. A single
 * zero-width coordinate gives rgD[i] = 0, hence minEW = min(rgD)^2 = 0
 * (cmaes.c:374), and cmaes_TestForTermination then tests
 * maxEW >= minEW * dMaxSignifKond (cmaes.c:1592), which with minEW = 0 is true
 * at the first check: the search stops on ConditionNumber before it has taken
 * a step, and the log says "maximal condition number reached" about a box the
 * input declared degenerate. Two further consequences if EVERY coordinate is
 * zero-width: `trace` is 0, so sqrt(N/trace) is infinity and rgD becomes NaN;
 * and cmaes.c:856 does divide by rgD[i].
 *
 * 1e-12 cannot bind on a box wider than 4e-12, so `range4` reproduces every
 * recorded campaign exactly. */
#define CMAES_SIGMA_MIN          1e-12

/* Resolve HPCOPT_CMAES_SIGMA to a rule name.
 *
 * Anything that is not a rule this file implements resolves to the default and
 * is NOT an error: a misspelt env var must not be able to disarm the local
 * search. It must also not be able to turn it into a no-op, which is why the
 * numeric form is restricted to (0, 1] -- 0 would give a search that cannot
 * move and would read, from the outside, exactly like a converged one. strtod
 * parses "nan" and "inf" too; both fail those comparisons. */
static const char *cmaes_sigma_rule_name(const char *requested)
{
    if (requested && *requested) {
        if (!strcmp(requested, "range4") ||
            !strcmp(requested, "range10") ||
            !strcmp(requested, "local"))
            return requested;
        {
            char *end = NULL;
            double frac = strtod(requested, &end);
            if (end && *end == '\0' && frac > 0.0 && frac <= 1.0)
                return requested;
        }
        /* Set, and not a rule this file implements. The fallback to the default
         * stays -- a misspelt env var must not be able to hand CMA-ES a step of
         * 0, and aborting a campaign over an environment variable would be
         * worse than ignoring it -- but it is no longer silent. Without this
         * line a run started with HPCOPT_CMAES_SIGMA=range_4 is filed under a
         * rule it never used, and nothing in the log contradicts the filing.
         *
         * Once per process, not once per local search: the eSS starts tens of
         * thousands of them. Same rule as the misqp evaluation-cap warning in
         * localsolver.f90. Note this also fires for a numeric value outside
         * (0, 1], e.g. "2" or "-0.1", which is the intent: those are refused,
         * not clamped. */
        {
            static int warned = 0;
            if (!warned) {
                warned = 1;
                fprintf(stderr,
                        "WARNING: %s=\"%s\" is not a CMA-ES initial-step rule. The rules are "
                        "range4, range10, local, or a bare fraction of the box in (0, 1]. "
                        "Falling back to \"%s\" for the whole run.\n",
                        CMAES_SIGMA_RULE_ENV, requested, CMAES_SIGMA_RULE_DEFAULT);
                fflush(stderr);
            }
        }
    }
    return CMAES_SIGMA_RULE_DEFAULT;
}

/* The per-coordinate initial step.
 *
 * PER COORDINATE, not one scalar: VEP P1 is 84 coordinates of width 5 and one
 * of width 2, and c-cmaes takes an array precisely so that a box which is not
 * a cube does not get the same step in every direction.
 *
 * `x0` is where the search starts. None of the three rules uses it -- they are
 * fractions of the box -- but the right step for a local search is a property
 * of the point as much as of the box, and the natural scale is the spread of
 * the eSS refset around it. That is not reachable from here: the refset lives
 * in the Fortran side (scattersearchtypes.f90) and is never handed to the C
 * local-solver interfaces, only the single point is. `x0` stays in the
 * signature to say where such a rule would enter. */
static void cmaes_initial_sigma(int dim, const double *lb, const double *ub,
                                const double *x0, double *sigma,
                                const char *rule)
{
    double frac;
    int i;

    (void) x0;

    /* RE-RESOLVED, not trusted. The one call site passes a name that already
     * came through cmaes_sigma_rule_name, and resolving an already-resolved
     * name returns it unchanged, so this costs one strcmp chain per local
     * search. What it buys is that the `else` branch below can no longer be
     * reached with a string strtod does not parse -- which would give frac 0,
     * hence CMAES_SIGMA_MIN in every coordinate, hence a search that cannot
     * move and reads from the outside exactly like a converged one. That is
     * the failure this whole task was chasing, and a future caller should not
     * be one forgotten line away from reintroducing it. */
    rule = cmaes_sigma_rule_name(rule);

    if (!strcmp(rule, "range4"))            frac = 0.25;
    else if (!strcmp(rule, "range10"))      frac = 0.10;
    else if (!strcmp(rule, "local"))        frac = CMAES_SIGMA_LOCAL_FRAC;
    else                                    frac = strtod(rule, NULL);

    for (i = 0; i < dim; i++) {
        sigma[i] = frac * (ub[i] - lb[i]);
        /* Also catches a NaN, which no comparison would. */
        if (!(sigma[i] > CMAES_SIGMA_MIN)) sigma[i] = CMAES_SIGMA_MIN;
    }
}
/* --- END cmaes_initial_sigma --- */

/* THE COORDINATES CMA-ES SEARCHES: the box scaled to width 1 (ls_box above).
 *
 * c-cmaes was handed the method's coordinates as they are, with the step of
 * each coordinate proportional to its width (cmaes_initial_sigma). It turns
 * those steps into one sigma and a diagonal covariance whose condition number
 * is the squared ratio of the widest step to the narrowest, and
 * cmaes_TestForTermination stops the search when maxEW >= minEW *
 * dMaxSignifKond, dMaxSignifKond = 2^53 / 1000 = 9.01e12 (cmaes.c:320, 1592) --
 * a test it makes before the first generation. Every box whose widths differ
 * by more than sqrt(9.01e12) = 3e6 therefore stopped every local search at
 * generation 0, one evaluation (the start) long: AMIGO B2, widths 1.03e-4 to
 * 5.6e7, maxEW/minEW 2.9e23 (measurement T, 2026-10-20: "maximal condition number
 * 9.01e+12" on every search); PLANG 3.0.0 and its [0, 1e-7] parameter, 2.7e15;
 * PLANG 3.1.0 and 4.0.0 and their -1e24 bounds. Below that ratio the same
 * anisotropy still cost: on NIST misra1a (widths 2365 and 0.0054) the search
 * stopped on ConditionNumber after 36 generations, f = 29.2 against a
 * certified 0.1246.
 *
 * CMA-ES is invariant under a linear change of coordinates when its initial
 * distribution changes with them; its termination tests and the boundary
 * transformation are not -- TolX, NoEffectCoordinate and the condition number
 * are absolute, the transformation's quadratic margins are (1 + |bound|)/20.
 * In box units the initial distribution is the one the per-coordinate rule
 * always meant (step = fraction * width), now with an isotropic covariance,
 * and every test c-cmaes makes is relative to the box. */

/* THE STOPPING TESTS ON THE COST, RELATIVE BELOW 1. c-cmaes' TolFun (the range
 * of the recent best values and of the population, cmaes.c:1552) and
 * TolFunHist (the range of the recent best values, :1564) compare the costs
 * with constants, pycma's 1e-11 and 1e-12: they are absolute, where CMA-ES is
 * otherwise invariant under any increasing transformation of the cost -- it
 * only ranks the values. A cost whose range was below them stopped the search
 * however far from the optimum it was in relative terms: on NIST StRD lanczos2
 * (certified SSR 2.2e-11) at f = 1.9e-8, LRE -2.9, and on lanczos3 at LRE 2.5
 * (block 1cm, case tiny). Both are scaled with the best cost so far when it is
 * below 1 and kept as they were from 1 up, so they are never looser than
 * before; of the programme's families only VEP P1 reaches costs below 1. At a
 * best cost of 0 only an exactly flat population stops the search; <evalmax>,
 * TolX and the clock end it as before. */
#define CMAES_TOLFUN     1e-11
#define CMAES_TOLFUNHIST 1e-12
static void cmaes_cost_tolerances(cmaes_t *evo, double best_f)
{
    double s = fabs(best_f);
    if (!(s < 1.0)) s = 1.0;   /* from 1 up, a NaN, and DBL_MAX (nothing evaluated yet) */
    evo->sp.stopTolFun = CMAES_TOLFUN * s;
    evo->sp.stopTolFunHist = CMAES_TOLFUNHIST * s;
}

/*=================================================================
 * CMA-ES interface for eSS local solver
 *=================================================================*/
/* MIND THE TYPE OF maxevals. localsolver.f90 passes
 * local_solver_vars%evals_per_iter, which is a 4-byte INTEGER
 * (scattersearchtypes.f90:40). Declaring it `long *` here reads 8 bytes: the
 * upper 4 are the adjacent field (n_minimum), so what arrives is
 * evalmax + n_minimum*2^32.
 *
 * This is neither theoretical nor equally severe at the three sites: in
 * callnlopt_ the cast to int truncated it and masked the problem, but in
 * callfides_ the 64-bit value is used WHOLE in ls_budget_reset, which armed the
 * budget with ~4e9 evaluations -- meaning fides' evaluation cap was DEAD -- and
 * in callcmaes_ it arrived as garbage in stopMaxFunEvals.
 *
 * Same defect already fixed in callnl2sol_ (see :353). `iter` IS INTEGER(C_LONG)
 * and stays a long. */
void callcmaes_(void *exp1_, void *(*fitnessfunction)(double*, void*),
                double *x0, double *F0, long *neval, int *maxevals,
                long *iter, double *XU, double *XL)
{
    experiment_total *exp1 = (experiment_total *) exp1_;
    int dim = exp1->test.bench.dim;
    int i, m;
    int verbose = exp1->methodScatterSearch->loptions->iterprint;

    cmaes_t evo;
    cmaes_boundary_transformation_t boundaries;
    ls_box_t box;
    double *arFunvals, *x_in_bounds, *const *pop;
    int lambda, counteval = 0;

    /* sigma, xstart and x_in_bounds live in the search's coordinates (m of
       them); anchor and x_eval are points of the method (dim). */
    double *sigma = (double *) malloc((size_t) dim * sizeof(double));
    double *xstart = (double *) malloc((size_t) dim * sizeof(double));
    double *anchor = (double *) malloc((size_t) dim * sizeof(double));
    double *x_eval = (double *) malloc((size_t) dim * sizeof(double));

    ls_bound_check("cmaes", exp1, x0, XL, XU);

    /* THE ANCHOR of the search coordinates (ls_box_t above): the start, on
       [XL, XU]. call_local_solver hands a start inside the box (with
       HPCOPT_CHECK_BOX=1 it checks); a start outside it would put d = 0 outside
       the search box, whose inverse boundary transformation is a NaN. */
    for (i = 0; i < dim; i++)
        anchor[i] = (x0[i] < XL[i]) ? XL[i] : ((x0[i] > XU[i]) ? XU[i] : x0[i]);
    if (sigma == NULL || xstart == NULL || anchor == NULL || x_eval == NULL ||
        ls_box_make(&box, dim, XL, XU, anchor) != 0) {
        fprintf(stderr, "ERROR: out of memory setting up a CMA-ES local search (dim=%d)\n", dim);
        exit(1);
    }
    m = box.m;

    /* The initial step, one per search coordinate; see cmaes_initial_sigma
     * above for the rules and for the default (local, since 2026-10-21). Each search
     * coordinate is one box wide, so the rule's fraction of the box is the
     * step itself (sigma0 on the done line is in box units). The boundary
     * transformation below keeps every sample in the search box, exactly as
     * pycma's BoundTransform does. */
    const char *sigma_rule =
        cmaes_sigma_rule_name(getenv(CMAES_SIGMA_RULE_ENV));
    double sigma0 = 0.0;
    cmaes_initial_sigma(m, box.lo, box.hi, NULL, sigma, sigma_rule);
    for (i = 0; i < m; i++) sigma0 += sigma[i];
    if (m > 0) sigma0 /= m;  /* average sigma, for the one-line log below */

    if (m == 0) {
        /* Every coordinate is fixed: there is nothing to search, and the start
           is the answer. Its cost is what the search hands back, as below. */
        setcomputeopt_(exp1, 1, 0, 0, 0, 0);
        ls_budget_reset(0);   /* the guard's flags describe this search: it ran, and did not ask */
        double *xn0 = hpcopt_eval_point(exp1, anchor, dim, "callcmaes_ (the method's point, before E)");
        hpcopt_check_box(exp1, xn0, dim, "callcmaes_ (start point)");
        output_function *res0 = (output_function *) fitnessfunction(xn0, (void *) exp1);
        hpcopt_eval_point_release(anchor, xn0);
        hpcopt_anytime_eval(exp1, exp1, res0->value, ANYTIME_SITE_CMAES);
        *F0 = isfinite(res0->value) ? res0->value : DBL_MAX;
        deallocateoutputfunction_(res0, exp1);
        memcpy(x0, anchor, (size_t) dim * sizeof(double));
        exp1->execution.inner_ls_evals = 1;
        *neval = *neval + 1;
        printf("CMA-ES done: sigma_rule=%s sigma0=%.4e fval=%.10e evals=1 gens=0 seed=0 "
               "sigma=0 stop: no free coordinate (every XL == XU)\n", sigma_rule, sigma0, *F0);
        ls_box_free(&box);
        free(sigma); free(xstart); free(anchor); free(x_eval);
        return;
    }

    /* The boundary transformation of the search box (pycma's BoundTransform),
       and the start in its pre-image: the inverse of d = 0. */
    cmaes_boundary_transformation_init(&boundaries, box.lo, box.hi,
                                       (unsigned long) m);
    x_in_bounds = cmaes_NewDouble(m);
    for (i = 0; i < m; i++) x_in_bounds[i] = 0.0;
    cmaes_boundary_transformation_inverse(&boundaries, x_in_bounds,
                                          xstart, (unsigned long) m);

    /* THE SEED. cmaes_init used to be called with inseed = 0, and c-cmaes
     * reads a 0 as "pick your own": cmaes_readpara_SupplementDefaults sets
     * seed = labs(100*time(NULL)+clock()) (cmaes.c:2792), after busy-waiting
     * for the clock to tick. So the XML <seed> never reached CMA-ES and no
     * cmaes run in this tree was ever repeatable -- which is how task 2.13
     * came to run its whole A/B twice and pool the draws: with three <seed>
     * values it had three independent samples, not three paired comparisons.
     * Every cmaes row in MATRIZ_SOLVERS.md and in the phase-2 tables is a
     * single clock-seeded draw that reads as if the seed controlled it.
     *
     * hpcopt_seed_for is the derivation <seed> already uses for every other
     * stream in the run (common_solver_operations.c, commit 63fdb90): the
     * user's seed plus 7919*rank plus 104729*restart. `restart` here counts
     * this rank's cmaes local searches, so each search gets its own
     * reproducible stream rather than replaying one, and the fallback is 0 --
     * which is exactly the clock path above, unchanged, for a run that gives
     * no <seed>.
     *
     * The counter is a function static: one local search at a time per MPI
     * rank (the LS is not OpenMP-parallel), the same assumption ls_budget.c
     * makes. With n_run > 1 it keeps counting across the runs of one process,
     * so run 2 draws different streams from run 1 -- still deterministic, and
     * distinct, which is what repetitions are for. */
    static long s_cmaes_search;
    long cmaes_seed = hpcopt_seed_for(exp1, 0L, exp1->execution.idp,
                                      (int) s_cmaes_search);
    s_cmaes_search++;

    /* Initialize CMA-ES in pre-image space, "non" = no parameter file */
    arFunvals = cmaes_init(&evo, m, xstart, sigma, cmaes_seed, 0, "non");

    /*
     * Stopping criteria matching pycma defaults:
     *   tolfun     = 1e-11 (times the best cost below 1: cmaes_cost_tolerances)
     *   tolfunhist = 1e-12 (likewise)
     *   tolx       = 1e-11
     *   maxiter    = 100 + 150*(N+3)^2 / sqrt(popsize)
     *   maxfevals  = from caller
     */
    lambda = (int) cmaes_Get(&evo, "lambda");
    double default_maxiter = 100.0 + 150.0 * (m + 3) * (m + 3) / sqrt((double)lambda);

    /* CMA-ES capped evaluations and iterations but had NO time limit, and it
       was the only local solver that never armed the shared budget: nl2sol does
       it at :291 and fides at :1185. So a search started near the end of the
       run kept going past the global maxtime and died against the queue wall
       instead of returning its best point.
       Armed with no evaluation cap (0, LS_NO_EVAL_CAP in localsolver.f90): the
       guard is asked before EVERY evaluation below, and this function counts
       them itself, exactly, against *maxevals -- a cap in the guard too would
       only stop the search one stride early. The guard is asked for the run's
       clock. */
    ls_budget_reset(0);

    evo.sp.stopMaxFunEvals = (double) *maxevals;
    evo.sp.stopMaxIter = (*iter > 0) ? (double) *iter : default_maxiter;
    cmaes_cost_tolerances(&evo, DBL_MAX);   /* 1e-11 and 1e-12 until a cost below 1 is seen */
    evo.sp.stopTolX = 1e-11;
    evo.sp.stopTolUpXFactor = 1e3;
    /* THE EIGENDECOMPOSITION ON ITS SCHEDULE, NOT ON THE CLOCK. c-cmaes skips
       cmaes_UpdateEigensystem whenever eigendecompositions have taken more than
       updateCmode.maxtime (default 0.20) of the CPU time so far (cmaes.c, "return
       on time percentage"), and samples from the stale eigensystem meanwhile. On
       a cheap objective that is most generations, and WHICH ones depends on the
       machine's timing: the same seeded search took 889, 937 and 937 evaluations
       in three processes (block 1cm, case repeat), so the <seed> that reaches
       CMA-ES since task 2.13 did not make a search repeatable. 1.0 turns the time
       test off (`maxtime < 1.00`); the generation-modulo schedule, which depends
       on nothing but the search, is kept. On an ODE or PEtab objective the
       eigendecomposition is a negligible fraction and nothing changes. */
    evo.sp.updateCmode.maxtime = 1.0;

    setcomputeopt_(exp1, 1, 0, 0, 0, 0);
    exp1->execution.inner_ls_evals = 0;

    /* The best point evaluated, as a point of the method. */
    double best_f = DBL_MAX;
    double *best_x = (double *) malloc(dim * sizeof(double));
    memcpy(best_x, anchor, dim * sizeof(double));

    /* THE RUN'S CLOCK, BEFORE EVERY EVALUATION, the start's included. It was
       asked once per generation, at the top of the loop below, so a search the
       budget ran out on finished the generation it had begun: lambda
       evaluations past <maxtime> -- 21 of PLANG 4.0.0's at dim 294 -- where
       every other wrapper stops within one (calcr_/calcj_, fides_eval_cb, dhc,
       NLopt's own clock). Breaking out of a generation is safe: the loop then
       ends without cmaes_UpdateDistribution, which is the only reader of the
       arFunvals entries not written, exactly as the <evalmax> stop does. */
    int budget_stop = ls_budget_stop(exp1_, LS_T_SAFETY);
    if (!budget_stop) {
        /* Evaluate the initial point. The start (the anchor: x0 on [XL, XU])
         * and every point CMA-ES samples are the method's; CMA-ES's own space
         * is the pre-image of cmaes_boundary_transformation over the search
         * box, which ls_box_point maps back. (Until 2026-10 the search was
         * translated and CMA-ES was the one local solver that did not undo it
         * before evaluating -- VEP P1, job 9260368 -- the defect d8b5854 had
         * fixed in calcj_.) With <log_search> 1 the method's points are the
         * sampling space's, and the objective gets their natural image E. */
        double *xn0 = hpcopt_eval_point(exp1, anchor, dim, "callcmaes_ (the method's point, before E)");
        hpcopt_check_box(exp1, xn0, dim, "callcmaes_ (start point)");
        output_function *res0 = (output_function *)
            fitnessfunction(xn0, (void *) exp1);
        hpcopt_eval_point_release(anchor, xn0);
        hpcopt_anytime_eval(exp1, exp1, res0->value, ANYTIME_SITE_CMAES);
        /* A non-finite start value has to be kept out of best_f: every later
           comparison against a NaN is false, so nothing would ever replace it
           and the search would return the point it began with. DBL_MAX loses
           to the first real evaluation, which is the intent. */
        best_f = isfinite(res0->value) ? res0->value : DBL_MAX;
        deallocateoutputfunction_(res0, exp1);
        exp1->execution.inner_ls_evals++;
        counteval++;
        cmaes_cost_tolerances(&evo, best_f);
    }

    if (verbose) {
        printf("CMA-ES init: dim=%d searched=%d lambda=%d sigma0=%.4e f0=%.10e maxiter=%.0f\n",
               dim, m, lambda, sigma0, best_f, evo.sp.stopMaxIter);
        printf("CMA-ES x0[0..2] = %.6e %.6e %.6e\n",
               x0[0], dim > 1 ? x0[1] : 0.0, dim > 2 ? x0[2] : 0.0);
        printf("CMA-ES bounds[0] = [%.4e, %.4e]\n", XL[0], XU[0]);
    }

    int generation = 0;

    while (!budget_stop && !cmaes_TestForTermination(&evo)) {

        pop = cmaes_SamplePopulation(&evo);
        lambda = (int) cmaes_Get(&evo, "lambda");

        double gen_best = DBL_MAX;

        for (i = 0; i < lambda; i++) {

            if (ls_budget_stop(exp1_, LS_T_SAFETY)) {
                budget_stop = 1;
                if (s_ls_trace)
                    fprintf(stderr, "[cmaes] global budget exhausted after %d "
                            "generations, returning best f=%.10g\n",
                            generation, best_f);
                break;
            }

            /* Into the search box (same as pycma BoundTransform), then to the
               method's point. */
            cmaes_boundary_transformation(&boundaries, pop[i],
                                          x_in_bounds,
                                          (unsigned long) m);
            ls_box_point(&box, dim, XL, XU, anchor, x_in_bounds, x_eval);

            double *xn = hpcopt_eval_point(exp1, x_eval, dim, "callcmaes_ (the method's point, before E)");
            hpcopt_check_box(exp1, xn, dim, "callcmaes_ (sampled point)");
            output_function *res = (output_function *)
                fitnessfunction(xn, (void *) exp1);
            hpcopt_eval_point_release(x_eval, xn);
            hpcopt_anytime_eval(exp1, exp1, res->value, ANYTIME_SITE_CMAES);
            /* A NaN here reached cmaes_UpdateDistribution, which weighs
               the whole population: one unusable point was enough to
               corrupt the covariance update, and it never showed up as an
               error. best_f below was already safe by accident -- a NaN
               fails every comparison -- but arFunvals was not. */
            arFunvals[i] = isfinite(res->value) ? res->value : DBL_MAX;

            if (res->value < gen_best) gen_best = res->value;

            if (res->value < best_f) {
                best_f = res->value;
                memcpy(best_x, x_eval, dim * sizeof(double));
            }

            deallocateoutputfunction_(res, exp1);
            exp1->execution.inner_ls_evals++;
            counteval++;

            if (counteval >= (int) *maxevals) break;
        }

        if (budget_stop || counteval >= (int) *maxevals) break;

        cmaes_UpdateDistribution(&evo, arFunvals);
        generation++;
        cmaes_cost_tolerances(&evo, best_f);   /* for the termination test the loop makes next */

        if (verbose && (generation % verbose == 0)) {
            printf("CMA-ES gen=%d evals=%d sigma=%.4e "
                   "gen_best=%.10e overall_best=%.10e\n",
                   generation, counteval, evo.sigma,
                   gen_best, best_f);
        }
    }

    memcpy(x0, best_x, dim * sizeof(double));
    *F0 = best_f;
    *neval = *neval + (long) counteval;

    /* What ended the search: the run's clock (the guard), then <evalmax>, then
       whichever of c-cmaes' own tests holds. The budget used to be reported as
       "maxevals", or as nothing at all. */
    const char *stop_reason = budget_stop ? "budget (the run's time)"
                            : (counteval >= (int) *maxevals) ? NULL
                            : cmaes_TestForTermination(&evo);
    /* Read back, not assumed: c-cmaes replaces a 0 with the clock and halves
     * anything above 2e9 (cmaes.c:2401-2424), so the number on the line below
     * is the seed the search really used and a log is enough to repeat it. */
    unsigned int cmaes_seed_used = evo.sp.seed;
    /* One line per local search, and the initial step rule is on it: which
       sigma rule was in force is the first thing anyone comparing two
       campaigns needs, and it is recoverable from nowhere else. */
    printf("CMA-ES done: sigma_rule=%s sigma0=%.4e fval=%.10e evals=%d "
           "gens=%d seed=%ld sigma=%.4e stop: %s\n",
           sigma_rule, sigma0, *F0, counteval, generation,
           (long) cmaes_seed_used, evo.sigma,
           stop_reason ? stop_reason : "maxevals");

    if (verbose) {
        printf("CMA-ES xbest[0..2] = %.6e %.6e %.6e\n",
               best_x[0], dim > 1 ? best_x[1] : 0.0,
               dim > 2 ? best_x[2] : 0.0);
    }

    cmaes_exit(&evo);
    cmaes_boundary_transformation_exit(&boundaries);
    ls_box_free(&box);
    free(x_in_bounds);
    free(sigma);
    free(xstart);
    free(anchor);
    free(x_eval);
    free(best_x);

    setcomputeopt_(exp1, 1, 0, 0, 0, 0);
}
