/**
 * @file setup_benchmarks.h
 * @author David R. Penas
 * @brief Header file for benchmark setup and Fides integration functions.
 */

#ifndef SETUP_H
#define SETUP_H

#include <AMIGO_problem.h>

/*=========================================================================
 * Global variables (External access)
 *=========================================================================*/
extern double *min_dom;
extern double *max_dom;
extern int id_problem;
extern int dim;
extern AMIGO_problem *amigo;
extern int use_amigo;
extern int estime_init_cond;

/*=========================================================================
 * Setup & Evaluate
 *=========================================================================*/
void setup_benchmark(int id);
double evaluate(double *solution);

/*=========================================================================
 * Fides Integration & Calculus
 *=========================================================================*/
int return_size_residual(void);
int return_size_jacobian(void);
int return_size_gradient(void);
int return_size_hessian_aprox(void);

double* compute_residuals(double *theta, int n_pars, int size_res);
double* compute_jacobian(double *theta, int n_pars, int size_res);
double* compute_gradient(double *theta, int n_pars, int size_res);
double* compute_hessian_gn(double *theta, int n_pars, int size_res);
int compute_obj_grad_hess(double *theta, int n_pars, int size_res, 
                          double *fval, double *grad, double *hess);

/*=========================================================================
 * AMIGO model accessors
 *=========================================================================*/
int return_nstate(int n_model);
int return_ntimes(int n_model);
int return_nobs(int n_model);
double** return_nexp_data(int n_model);
double** return_Q(int n_model);
double** return_sim_res(int n_model);

/*=========================================================================
 * Bounds & Domains
 *=========================================================================*/
void return_bounds(double *ub, double *lb);

// Prototypes for internal bound helpers (if called from other files)
void return_lb(int id, int dim, double *lb);
void return_ub(int id, int dim, double *ub);

#endif /* SETUP_H */
