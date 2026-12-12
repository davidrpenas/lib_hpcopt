#include <stdlib.h>
#include <string.h>
#include <AMIGO_problem.h>
#include <ggn.h>
#include <amigoRHS_CIRCADIAN.h>
#include <amigoRHS_3step.h>
#include <amigoRHS_NFKB.h>
#include <amigoRHS_B1.h>
#include <amigoRHS_B2.h>
#include <amigoRHS_B3.h>
#include <amigoRHS_B4.h>
#include <amigoRHS_B5.h>
#include <math.h>
#include "source/include/setup_benchmarks.h"
#include <stdio.h>
#include <structure_paralleltestbed.h>


int load_benchmark_SystemBiology_AMIGO(int current_bench) {
	setup_benchmark(current_bench);
}

void* evalSB_(double *U, void *data) {
    experiment_total *exp1 = (experiment_total *) data;
    int n_pars   = exp1->test.bench.dim;
    int size_res = return_size_residual();

    output_function *result = (output_function *) calloc(1, sizeof(output_function));
    if (!result) return NULL;

    /* Default sizes to 0 — only filled if requested */
    result->size_r    = 0;
    result->size_j    = 0;
    result->size_grad = 0;
    result->size_hess = 0;
    result->R    = NULL;
    result->J    = NULL;
    result->g = NULL;
    result->hess = NULL;


    if (exp1->execution.compute_hessian) {
        /* f + gradient + GN Hessian in one shot (1 calcr + 1 calcj) */
        result->g = (double *) malloc(n_pars * sizeof(double));
        result->hess = (double *) malloc(n_pars * n_pars * sizeof(double));
        compute_obj_grad_hess(U, n_pars, size_res,
                              &result->value, result->g, result->hess);
        result->size_grad= n_pars;
        result->size_hess = n_pars * n_pars;

    } else if (exp1->execution.compute_costfunction &&
               exp1->execution.compute_gradient) {
        /* f + gradient (1 calcr + 1 calcj) */
        result->value     = evaluate(U);
        result->g      = compute_gradient(U, n_pars, size_res);
        result->size_grad = n_pars;

    } else if (exp1->execution.compute_residual &&
               exp1->execution.compute_jacobian) {
        /* residuals + Jacobian (for NL2SOL with analytic J) */
        result->R      = compute_residuals(U, n_pars, size_res);
        result->size_r = size_res;
        result->J      = compute_jacobian(U, n_pars, size_res);
        result->size_j = size_res * n_pars;

    } else if (exp1->execution.compute_residual) {
        /* residuals only (for NL2SOL without analytic J) */
        result->R      = compute_residuals(U, n_pars, size_res);
        result->size_r = size_res;

    } else if (exp1->execution.compute_jacobian) {
        /* Jacobian only */
        result->J      = compute_jacobian(U, n_pars, size_res);
        result->size_j = size_res * n_pars;

    } else {
        /* default: just cost function */
        result->value = evaluate(U);
    }

    return (void *) result;
}
char * getnameSB(int id){
    char * name;

    name = (char) calloc(500,sizeof(char) );
    if (id == 0) name = "Circadian problem";
    else if (id == 1) name = "3-step-pathway problem";
    else if (id == 2) name = "NfkB problem";
    else if (id == 3) name = "B1 problem";
    else if (id == 4) name = "B2 problem";
    else if (id == 5) name = "B3 problem";
    else if (id == 6) name = "B4 problem";
    else if (id == 7) name = "B5 problem";
    else if (id == 8) name = "B6 problem";
    else  name = "SB problem";


    return name;
}





