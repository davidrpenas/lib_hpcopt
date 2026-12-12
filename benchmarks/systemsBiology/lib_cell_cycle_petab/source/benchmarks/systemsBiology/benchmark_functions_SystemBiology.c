#include <stdlib.h>
#include <string.h>
#include <float.h>
#include "parpe_benchmarks.h"
#include <stdio.h>
#include <time.h>
#include <setup_benchmarks.h>
#include <structure_paralleltestbed.h>

/* What the caller wants computed. The values travel to eval_cost_PL_* as an
 * argument instead of being read back out of the environment there, and they
 * are defined once, in the header below, so that this side of the call and the
 * five eval_cost_PL_* cannot drift apart. */
#include "parPE/parpe_eval_modes.h"

/* The third parameter is the OUT pointer for the residual vector: every
 * eval_cost_PL_* declares it double**, and this pointer declared it double*,
 * which every build reported as -Wincompatible-pointer-types on the five
 * assignments and on the call. Same type as the functions it points at. */
void (*functionPtr)(double *, double *, double **, int*, double *, int *, int);
/* Analytical residual Jacobian. Only v3.0.0 has one for now; for the others
 * it stays NULL and evalSB_jacobian_raw returns size 0. */
void (*jacPtr)(double *, double **, int *, double **, int *) = NULL;

int load_benchmark_SystemBiology(int i) {
    jacPtr = NULL;   /* set only where an analytical Jacobian exists */
   
    // PARPE PROBLEMS
    if (i == 0) {
    	parpe_type = parpe_type_PL_v3_0_0;
    	parpe_VTR_default = parpe_VTR_default_PL_v3_0_0;
    	parpe_jf = parpe_jf_PL_v3_0_0;
	string_h5 = string_h5_PL_v3_0_0;
	return_benchmark = return_benchmark_PL_v3_0_0;
	dim = 143;
	load_proplem_PL_3_0_0(string_h5);
	functionPtr = eval_cost_PL_3_0_0;
	jacPtr = eval_jac_PL_3_0_0;
    }
    else if (i == 1) {
        parpe_type = parpe_type_PL_v3_0_1;
        parpe_VTR_default = parpe_VTR_default_PL_v3_0_1;
        parpe_jf = parpe_jf_PL_v3_0_1;
        string_h5 = string_h5_PL_v3_0_1;
        return_benchmark = return_benchmark_PL_v3_0_1;
	dim = 132;
	load_proplem_PL_3_0_1(string_h5);
	functionPtr = eval_cost_PL_3_0_1;
	jacPtr = eval_jac_PL_3_0_1;
    }
    else if (i == 2) {
        parpe_type = parpe_type_PL_v3_1_0;
        parpe_VTR_default = parpe_VTR_default_PL_v3_1_0;
        parpe_jf = parpe_jf_PL_v3_1_0;
        string_h5 = string_h5_PL_v3_1_0;
        return_benchmark = return_benchmark_PL_v3_1_0;
	dim = 158;
	load_proplem_PL_3_1_0(string_h5);
        functionPtr = eval_cost_PL_3_1_0;
	jacPtr = eval_jac_PL_3_1_0;
    }
    else if (i == 3) {
        parpe_type = parpe_type_PL_v3_2_0;
        parpe_VTR_default = parpe_VTR_default_PL_v3_2_0;
        parpe_jf = parpe_jf_PL_v3_2_0;
        string_h5 = string_h5_PL_v3_2_0;
        return_benchmark = return_benchmark_PL_v3_2_0;
	dim = 177;
	load_proplem_PL_3_2_0(string_h5);
	functionPtr = eval_cost_PL_3_2_0;
	jacPtr = eval_jac_PL_3_2_0;
    }
    else if (i == 4) {
        parpe_type = parpe_type_PL_v4_0_0;
        parpe_VTR_default = parpe_VTR_default_PL_v4_0_0;
        parpe_jf = parpe_jf_PL_v4_0_0;
        string_h5 = string_h5_PL_v4_0_0;
        return_benchmark = return_benchmark_PL_v4_0_0;
	dim = 294;
	load_proplem_PL_4_0_0(string_h5);
	functionPtr = eval_cost_PL_4_0_0;
	jacPtr = eval_jac_PL_4_0_0;
    }


    return 1;
    
}


void* cost_eval_petab(double *U) {
    output_function *res;

    res = (output_function *) calloc(1,sizeof(output_function));

    /* PARPE_OPTION_SOLVE says what the caller wants: evalSB_ sets 1 (cost only),
     * evalSB_residuals sets 2, and benchmark_cellcycle_petab_dl.c sets 0 for the
     * gradient path. It used to be read only inside eval_cost_PL_*, and only to
     * decide whether to add the residual pass: the gradient was computed ALWAYS,
     * so every cost-only evaluation -- the whole global phase and every
     * derivative-free local solver -- paid for an adjoint sensitivity solve.
     *
     * The mode now travels as an argument, and the gradient buffer is allocated
     * only when a gradient was asked for. An absent buffer is also what keeps
     * the callee from writing a gradient nobody requested, and size_gradient
     * stays at 0 so that a buffer of zeros cannot pass for a real gradient.
     *
     * An unset variable means gradient mode, which is what every mode did
     * before this change. */
    const char *env_mode = getenv("PARPE_OPTION_SOLVE");
    int mode = PARPE_EVAL_GRADIENT;
    if (env_mode != NULL) {
        if      (env_mode[0] == '1') mode = PARPE_EVAL_COST;
        else if (env_mode[0] == '2') mode = PARPE_EVAL_RESIDUALS;
    }

    double fvalue = 0.0;
    double *gradient = NULL;
    double *residual = NULL;
    int size_residual = 0;
    /* How many gradient entries came back. The callee sets it; it is never
     * inferred from the contents of the buffer. A point can have a finite
     * cost and no derivative -- in PEtab_PL_v4_0_0 that is what a converging
     * forward pass and a failing backward pass leave behind -- and that is a
     * DIFFERENT answer from a point that cannot be evaluated at all, which is
     * DBL_MAX. Reading the two apart from the numbers in `gradient` would be
     * one field with two meanings; the size is its own field. */
    int size_gradient = 0;

    res->size_gradient = 0;
    if (mode == PARPE_EVAL_GRADIENT)
        gradient = (double *) calloc((size_t) dim, sizeof(double));

    functionPtr(U, &fvalue, &residual, &size_residual, gradient, &size_gradient, mode );

    res->size_gradient = size_gradient;
    if (size_gradient == 0 && gradient != NULL) {
        /* Asked for, not produced: release the buffer instead of handing back
         * a calloc'd row of zeros under a size that claims it is a gradient. */
        free(gradient);
        gradient = NULL;
    }

    /* Non-evaluable point. Two things can happen when the AMICI simulation of a
     * point fails, and both end up here:
     *   - eval_cost_PL_* caught the exception and wrote DBL_MAX (v4.0.0
     *     estimates the noise parameters, so the global phase samples sigma = 0
     *     and AMICI throws "Encountered sigma <= 0 in sigmay!");
     *   - parPE handled it itself and returned +infinity with the gradient left
     *     at the NAN it was initialised with.
     * Either way the SIZES must come out at 0: the gradient buffer is calloc'd
     * here and parPE's is full of NANs, so leaving size_gradient at dim would
     * hand the solvers something that looks like a gradient and is not -- the
     * same "J identically zero" trap benchmark_cellcycle_petab_dl.c already
     * guards against for the Jacobian. DBL_MAX with no derivatives is the
     * convention calcr_ uses in localsolvers.c for a point that was not
     * evaluated.
     *
     * fvalue itself is NOT rewritten. +infinity and NaN have to reach the eSS
     * guard in funcevalinterface.f90 as they are: that guard counts them as
     * failed evaluations and keeps them out of the refset, and DBL_MAX is
     * deliberately not in it. The local solvers clamp +infinity to DBL_MAX
     * themselves (localsolvers.c:972,977,1069).
     *
     * The test is written so that NaN falls inside it: !(x < DBL_MAX) is true
     * for NaN, for +infinity and for DBL_MAX, while `x >= DBL_MAX` would let a
     * NaN through -- every comparison against a NaN is false. */
    if (!(fvalue < DBL_MAX)) {
        free(gradient);
        gradient = NULL;
        res->size_gradient = 0;
        if (residual != NULL) { free(residual); residual = NULL; }
        size_residual = 0;
    }

    res->gradient = gradient;
    res->value = fvalue;
    res->size_r = size_residual;
    res->R = residual;

    return ((void *) res);

}




/* Residual Jacobian: a flat signature, no mirror struct. Returns J in
 * COLUMN-MAJOR order, m x dim, and the residuals of the SAME pass, so that the
 * two agree. If the benchmark has no analytical Jacobian, *size_jac stays 0
 * and nl2sol.dn2gb detects it and says so. */
void evalSB_jacobian_raw(double *U, double **jac, int *size_jac,
                         double **res, int *size_res) {
    *jac = NULL; *size_jac = 0;
    *res = NULL; *size_res = 0;
    if (jacPtr == NULL) return;
    jacPtr(U, jac, size_jac, res, size_res);
}

void* evalSB_(double *U) {
    setenv("PARPE_OPTION_SOLVE","1",1);
    setenv("PARPE_LOG_SIMULATIONS","0",1);
    setenv("PARPE_NO_DEBUG","1",1);
    return cost_eval_petab(U);
}


void* evalSB_residuals(double *U, void* data) {

    setenv("PARPE_OPTION_SOLVE","2",1);
    return cost_eval_petab(U);

}


