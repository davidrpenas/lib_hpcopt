/**
 * @file evaluationinterface.c
 * @author David R. Penas
 * @brief File containing functions about the evaluation of objective function.
 */


#include <structure_paralleltestbed.h>
#include <configuration.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>
#include <def_errors.h>
#include <configuration.h>
#include <time.h>  
#include <common_solver_operations.h>
#include <solversinterface.h>
#include "ls_budget.h"
#include "sampling_space.h"
#include "anytime.h"

/* Reserve (seconds) before maxtime for the global phase to flush + return. */
#define GLOBAL_T_SAFETY 3.0

void deallocateoutputfunction_(output_function *res, void *data) {
    if (!res) return;
    if (res->R)    free(res->R);
    if (res->J)    free(res->J);
    if (res->g) free(res->g);
    if (res->hess) free(res->hess);
    free(res);
}


void DE_correction_bounds(double *X, int D, double* Xl, double* Xu) {
    register int i;
    int counter,max_counter;

    counter=0;
    max_counter=5;

    for (i = 0; i < D; i++) {
    	if (Xl[i] == Xu[i]) {
            X[i] = Xl[i];
        } else {
	    counter = 0;
            while ((X[i] < Xl[i] || X[i] > Xu[i]) && (counter < max_counter)) {
                if (X[i] < Xl[i]) X[i] = 2.0 * Xl[i] - X[i];
                if (X[i] > Xu[i]) X[i] = 2.0 * Xu[i] - X[i];
		counter++;
            }
	    if (counter >= max_counter) {
 	        if (X[i] < Xl[i]) {
        	    X[i] = Xl[i];
            	}
            	else if (X[i] > Xu[i]) {
                    X[i] = Xu[i];
		}
            }
        }
    }
 
}


void DE_correction_bounds2(double *X, int D, double* Xl, double* Xu) {
    register int i;

    for (i = 0; i < D; i++) {
    	if (Xl[i] == Xu[i]) {
            X[i] = Xl[i];
        } else {
            if (X[i] < Xl[i]) {
                X[i] = Xl[i];
            }
            else if (X[i] > Xu[i]) {
                X[i] = Xu[i];
            }
        }
    }
 
}

/* The bound correction the global evaluation entry applies (clamp for
   family_slave 0, reflection for 1), on its own, for a caller that has to hold
   the point the objective saw without evaluating it again: COSHADE's master,
   for the initial rows its workers evaluated. */
void hpcopt_correct_point_(void *exp1_, double *x, int *n, double *xl, double *xu)
{
    experiment_total *exp1 = (experiment_total *) exp1_;
    if (exp1->execution.family_slave == 0) DE_correction_bounds2(x, *n, xl, xu);
    else if (exp1->execution.family_slave == 1) DE_correction_bounds(x, *n, xl, xu);
}


/* ---- HPCOPT_CHECK_BOX ------------------------------------------------------
 * A debug switch, read once per process: at setup (setup_benchmark_hpc calls
 * hpcopt_box_check_refresh before any OpenMP region), or on first use by a
 * caller with no setup (the unit tests). With HPCOPT_CHECK_BOX=1 every point
 * handed to the objective and every start point handed to a local solver is
 * compared with the problem's own box, and the first one outside it ends the
 * run with ERROR[60], naming the method, the call site and the variable. Off --
 * the default -- it costs one integer test and changes nothing, which is what
 * lets a run with it off stay bit-identical.
 *
 * The box is the one the input declared, as hpcopt_setup_sampling_space copied
 * it (sampling->lb/ub). The test is !(lb <= x <= ub), so a NaN is outside: a NaN
 * reaching the objective is a defect too. The evaluation entries call it AFTER
 * their bound correction, on the point the objective is about to see. */
static int s_check_box = -1;      /* -1: the environment has not been read yet */

void hpcopt_box_check_refresh(void)
{
    const char *v = getenv("HPCOPT_CHECK_BOX");
    s_check_box = (v != NULL && strcmp(v, "1") == 0) ? 1 : 0;
}

int hpcopt_box_check_enabled(void)
{
    if (s_check_box < 0) hpcopt_box_check_refresh();
    return s_check_box;
}

/* The test itself, against a given box: the problem's own for a point the
   objective is about to see (hpcopt_check_box), the method's for a point of the
   method (check_method_box: a local solver's start point, and with <log_search> 1
   the method's point before E). One body, one message. */
static void check_box_in(experiment_total *exp1, const double *x, int n,
                         const double *lb, const double *ub, int m, const char *site)
{
    const char *method = "unknown";
    int i, first = -1, outside = 0;

    if (lb == NULL || ub == NULL) return;
    if (n > m) n = m;
    for (i = 0; i < n; i++) {
        if (!(x[i] >= lb[i] && x[i] <= ub[i])) {
            if (first < 0) first = i;
            outside++;
        }
    }
    if (outside == 0) return;
    if (exp1->methodScatterSearch != NULL && exp1->methodScatterSearch->eSSversion != NULL)
        method = exp1->methodScatterSearch->eSSversion;
    fprintf(stderr, "%s\n*\tHPCOPT_CHECK_BOX: method %s, site %s, rank %d: %d of %d variable(s) "
            "outside the box; first x[%d] = %.17g, box [%.17g, %.17g]\n",
            error60, method, site, exp1->execution.idp, outside, n, first,
            x[first], lb[first], ub[first]);
    fflush(stderr);
#ifdef MPI2
    {
        int up = 0;
        MPI_Initialized(&up);
        if (up) MPI_Abort(MPI_COMM_WORLD, 60);
    }
#endif
    exit(60);
}

void hpcopt_check_box(experiment_total *exp1, const double *x, int n, const char *site)
{
    if (!hpcopt_box_check_enabled() || exp1 == NULL || x == NULL) return;
    if (exp1->test.bench.sampling != NULL)
        check_box_in(exp1, x, n, exp1->test.bench.sampling->lb, exp1->test.bench.sampling->ub,
                     exp1->test.bench.sampling->n, site);
    else
        check_box_in(exp1, x, n, exp1->test.bench.min_dom, exp1->test.bench.max_dom,
                     exp1->test.bench.dim, site);
}

/* A point of the METHOD against the method's box: [lb, ub] -- the problem's box,
   so this is hpcopt_check_box exactly -- or, with <log_search> 1, the sampling
   box the method searches. */
static void check_method_box(experiment_total *exp1, const double *x, int n, const char *site)
{
    const hpcopt_sampling_space *s;
    const double *lo, *hi;

    if (!hpcopt_box_check_enabled() || exp1 == NULL || x == NULL) return;
    s = exp1->test.bench.sampling;
    if (s == NULL) { hpcopt_check_box(exp1, x, n, site); return; }
    lo = s->lb;
    hi = s->ub;
    hpcopt_sampling_method_box(s, &lo, &hi);
    check_box_in(exp1, x, n, lo, hi, s->n, site);
}

/* The Fortran side: call_local_solver (localsolver.f90) hands over the start
   point it is about to pass on and the solver's name, a blank-padded Fortran
   string whose length gfortran passes as a trailing hidden size_t. The start
   point is the method's, so it is held to the method's box. */
void hpcopt_check_box_ls_(void *exp1_, double *x0, int *n, const char *solver, size_t solver_len)
{
    experiment_total *exp1 = (experiment_total *) exp1_;
    char site[96];
    size_t k, len = (solver_len > 40) ? 40 : solver_len;

    if (!hpcopt_box_check_enabled()) return;
    for (k = 0; k < len && solver[k] != '\0' && solver[k] != ' '; k++) ;
    snprintf(site, sizeof site, "call_local_solver (start point of %.*s)", (int) k, solver);
    check_method_box(exp1, x0, *n, site);
}

/* E AT AN OBJECTIVE CALL. The point the
   objective is to be given for the method's point x: in the natural variant x
   itself -- the same pointer, nothing copied, so <log_search> 0 evaluates exactly
   what it always did -- and with <log_search> 1 a natural copy made by E
   (hpcopt_sampling_method_to_natural), which the caller hands to
   hpcopt_eval_point_release once the objective has returned. With
   HPCOPT_CHECK_BOX=1 the method's point is checked first, against the sampling
   box: E puts its image on [lb, ub], and would otherwise hide a point of the
   wrong space. A fresh copy per call, not a static buffer: the global
   entry runs inside OpenMP regions. x holds the space's n variables. */
double *hpcopt_eval_point(experiment_total *exp1, double *x, int n, const char *site)
{
    const hpcopt_sampling_space *s = (exp1 != NULL) ? exp1->test.bench.sampling : NULL;
    double *xn;

    if (!hpcopt_sampling_search_log(s) || x == NULL) return x;
    check_method_box(exp1, x, n, site);
    xn = (double *) malloc((size_t) s->n * sizeof(double));
    if (xn == NULL) {
        fprintf(stderr, "ERROR: out of memory mapping a point to natural coordinates for the objective.\n");
        exit(1);
    }
    hpcopt_sampling_method_to_natural(s, x, xn);
    return xn;
}

void hpcopt_eval_point_release(const double *x, double *xn)
{
    if (xn != x) free(xn);
}


/* Fortran calls this without an explicit interface, so every argument arrives
   by reference. Taking D by value as a double shifted the whole argument list
   (D came from xmm0, Xl/Xu picked up the wrong pointers), corrupting the heap.
   Match the int* convention used by callfitnessfunctionfortranopenmp_ and friends. */
void shadebounds_(double *X, double *pX, int *D, double* Xl, double* Xu ){
int j;


  for (j = 0; j < *D; j++) {
      if (X[j] < Xl[j]) {
          X[j]= (Xl[j] + pX[j]) / 2.0;
      }
      else if (X[j] > Xu[j]) {
          X[j]= (Xu[j] + pX[j]) / 2.0;
      }
  }
}

/* `output_function.g` carries two different things depending on who produced it.
 *
 *  - Every built-in benchmark (AMIGO, PEtab/parPE, the Python interface) puts
 *    the objective GRADIENT there and declares its length in size_grad, which
 *    is dim. localsolvers.c checks `size_grad == n` before touching it.
 *  - A user objective written against benchmarks/customized/example.c puts the
 *    NONLINEAR CONSTRAINT vector there -- equalities first, then inequalities,
 *    which is the layout init_inequality_constraints builds CL/CU for -- and
 *    leaves size_grad at 0.
 *
 * The eSS penalty path took g as constraints unconditionally, so a constrained
 * run on a benchmark that provides derivatives penalised the first ineq+neq
 * components of the gradient, and an objective that provides neither left nlc
 * exactly as the allocation left it: uninitialised. Take g as constraints only
 * when it is not declared to be a gradient, and leave nlc defined either way.
 *
 * nlc has nconst = ineq + neq elements: that is what ssm_evalfc allocates and
 * what ssm_penalty_function matches against size(CL)/size(CU). */
static void fill_nlc(double *nlc, const output_function *res, experiment_total *exp1) {
    int nc, i;

    if (nlc == NULL) return;

    nc = exp1[0].test.ineq + exp1[0].test.neq;
    for (i = 0; i < nc; i++) nlc[i] = 0.0;

    if (res != NULL && res->g != NULL && res->size_grad == 0) {
        for (i = 0; i < nc; i++) nlc[i] = res->g[i];
    }
}


double callfitnessfunctionfortranopenmp_(void *(*fitnessfunction)(double*, void *), void *exp1_, 
                double *U, int *D, double *Xl, double *Xm,double*nlc, int *idp) {

    experiment_total *exp1;
    output_function *res;
    double value;
    double *X;
    
    exp1 = (experiment_total *) exp1_;

    if (exp1->execution.family_slave  == 0 ) {
      DE_correction_bounds2(U, *D, Xl, Xm);
    }
    else if (exp1->execution.family_slave  == 1 ) { 
      DE_correction_bounds(U, *D, Xl, Xm);
    } 

    
    /* Smart stopping (global phase): this is the entry point eSS actually uses
     * (ssm_evalfc -> callfitnessfunctionfortranopenmp_). Once the global time or
     * evaluation budget is spent, skip the (possibly very heavy) objective and
     * report a penalty so the remaining evaluations are instant and the
     * between-iteration stop fires immediately.
     *
     * The penalty is DBL_MAX, which is what this library means by "this point
     * was not evaluated": evaluation_failed() rejects it and ssm_evalfc keeps
     * it out of the reference set. A skipped point must not be able to become
     * the answer, and a finite penalty could. nlc is filled with zeros for the
     * same reason it is on the success path: ssm_penalty_function reads it
     * whatever this returns.
     *
     * The skip is MARKED rather than left to be recognised by its value. A
     * model that cannot be evaluated returns the same DBL_MAX on purpose, and
     * the two must be counted apart: one is a failed evaluation, the other is
     * no evaluation at all. ssm_evalfc asks ls_budget_last_skipped. */
    if (budget_global_exhausted(exp1, GLOBAL_T_SAFETY)) {
        ls_budget_mark_skipped();
        fill_nlc(nlc, NULL, exp1);
        return budget_penalty_value();
    }
    ls_budget_mark_evaluated();

    /* U is the method's point, as the bound correction above left it -- in place,
       so the caller holds the corrected point too -- and nothing touches it
       afterwards. In the natural variant it is the problem's natural point and the
       objective sees U itself (X == U). With <log_search> 1 U lies in the sampling
       space, corrected in its box (Xl/Xm are the method's box), and the objective
       sees its natural image X = E(U). */
    X = hpcopt_eval_point(exp1, U, *D, "callfitnessfunctionfortranopenmp_ (the method's point, before E)");
    hpcopt_check_box(exp1, X, *D, (exp1->execution.family_slave == 1)
                     ? "callfitnessfunctionfortranopenmp_ (global phase, after DE_correction_bounds)"
                     : "callfitnessfunctionfortranopenmp_ (global phase, after DE_correction_bounds2)");

    res = (output_function *) fitnessfunction(X,  &(exp1[*idp] ));
    hpcopt_eval_point_release(U, X);
    /* The anytime record (src/output/anytime.c): this evaluation, as it returns. */
    hpcopt_anytime_eval(exp1, &exp1[*idp], res->value, ANYTIME_SITE_GLOBAL);


    fill_nlc(nlc, res, exp1);
   
    value=res->value;

    deallocateoutputfunction_(res,exp1);
    
    return value; 
}






double callfitnessfunctionfortranopenmp2_(void *(*fitnessfunction)(double*, void *), void *exp1_, double *U,double*nlc, int *idp) {

    experiment_total *exp1;
    output_function *res;
    double value;
    double *X;
    
    exp1 = (experiment_total *) exp1_;

    /* Smart stopping (local solvers dhc/misqp evaluate through here). */
    if (budget_global_exhausted(exp1, GLOBAL_T_SAFETY)) {
        ls_budget_mark_skipped();
        fill_nlc(nlc, NULL, exp1);
        return budget_penalty_value();
    }
    ls_budget_mark_evaluated();

    /* dhc's point is the method's: natural, or with <log_search> 1 the sampling
       space's (dhc's unit box is built on problem1%XL/XU, the method's box), and
       the objective sees its natural image. */
    X = hpcopt_eval_point(exp1, U, exp1->test.bench.dim,
                          "callfitnessfunctionfortranopenmp2_ (dhc, the method's point, before E)");
    hpcopt_check_box(exp1, X, exp1->test.bench.dim,
                     "callfitnessfunctionfortranopenmp2_ (dhc/misqp, no bound correction)");


    res = (output_function *) fitnessfunction(X, &(exp1[*idp]));
    hpcopt_eval_point_release(U, X);
    /* The anytime record: dhc and misqp find their improvements here. */
    hpcopt_anytime_eval(exp1, &exp1[*idp], res->value, ANYTIME_SITE_FORTRAN_LS);
   
    fill_nlc(nlc, res, exp1);

    value=res->value;

    deallocateoutputfunction_(res,exp1);
   
    return value; 
}

