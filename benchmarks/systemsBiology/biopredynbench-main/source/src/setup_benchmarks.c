/**
 * @file setup_benchmarks.c
 * @author David R. Penas
 * @brief File containing functions about the load for different benchmarks.
 *
 * New functions for Fides integration:
 *   compute_gradient()     - returns g = J^T r   (length n_pars)
 *   compute_hessian_gn()   - returns H = J^T J   (n_pars x n_pars)
 *   compute_obj_grad_hess()- computes f, g, H in one shot (1 calcr + 1 calcj)
 */

#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
#include <benchmark_functions_SystemBiology.h>
#include <AMIGO_problem.h>
#include <AMIGO_pe.h>

/*=========================================================================
 * Global variables
 *=========================================================================*/
double *min_dom;
double *max_dom;
int id_problem = 0;
int dim = 0;

AMIGO_problem *amigo;
int use_amigo = 0;
int estime_init_cond = 0;

/*=========================================================================
 * Setup & evaluate
 *=========================================================================*/

void setup_benchmark(int id) {   
    // CONTROL ID 
    
    /// select a specific system biology problem:
    /// current_bench = 0 --> CIRCADIAN PROBLEM
    /// current_bench = 1 --> step PATHWAY PROBLEM
    /// current_bench = 2 --> NFKB PROBLEM
    /// current_bench = 3 --> B1 BIOPREDYN PROBLEM
    /// current_bench = 4 --> B2 BIOPREDYN PROBLEM
    /// current_bench = 5 --> B3 BIOPREDYN PROBLEM
    /// current_bench = 6 --> B4 BIOPREDYN PROBLEM
    /// current_bench = 7 --> B5 BIOPREDYN PROBLEM
    /// current_bench = 8 --> B6 BIOPREDYN PROBLEM
    printf("load_benchmark_SystemBiology %d\n", id);
    load_benchmark_SystemBiology(id);
    id_problem = id;
    
}

double evaluate(double *solution) {
    return evalSBAMIGO_(solution);
}

/*=========================================================================
 * Helper: total number of residuals across all experiments
 *=========================================================================*/
int return_size_residual(void) {
    int total = 0;
    for (int i = 0; i < amigo->n_models; ++i) {
        total += amigo->amigo_models[i]->n_observables
               * amigo->amigo_models[i]->n_times;
    }
    return total;
}

/*=========================================================================
 * Residuals   r(theta)
 *
 * Wraps calcramigo_.  Returns allocated vector of length size_res.
 * Caller must free().
 *=========================================================================*/
double* compute_residuals(double *theta, int n_pars, int size_res) {
    int m = size_res, n = n_pars;
    int nf = 0, lty = 0, stop = 0, NPROC = 1;
    double *ty = NULL;

    double *r = (double *) malloc(m * sizeof(double));
    if (!r) return NULL;

    calcramigo_(&m, &n, theta, &nf, r, &lty, ty, amigo, &stop, &NPROC);
    return r;
}

/*=========================================================================
 * Jacobian   J(theta)    (size_res x n_pars, column-major)
 *
 * Wraps calcjamigo_ which internally uses CVODES forward sensitivity.
 * J[i + j*m] = dr_i / dtheta_j
 * Caller must free().
 *=========================================================================*/
double* compute_jacobian(double *theta, int n_pars, int size_res) {
    int m = size_res, n = n_pars;
    int nf = 0, lty = 0, stop = 0, NPROC = 1;
    double *ty = NULL;

    double *J = (double *) malloc((long)m * n * sizeof(double));
    if (!J) return NULL;

    calcjamigo_(&m, &n, theta, &nf, J, &lty, ty, amigo, &stop, &NPROC);
    return J;
}

/*=========================================================================
 * Gradient   g = J^T r    (length n_pars)
 *
 * For least-squares  f(theta) = 1/2 sum r_i^2  =>  grad f = J^T r
 *
 * Cost: 1x calcramigo_ + 1x calcjamigo_
 *       (= 1 ODE simulation + 1 forward sensitivity)
 *
 * Caller must free().
 *=========================================================================*/
double* compute_gradient(double *theta, int n_pars, int size_res) {
    int m = size_res, n = n_pars;
    int nf, lty = 0, stop = 0, NPROC = 1;
    double *ty = NULL;

    double *r    = (double *) malloc(m * sizeof(double));
    double *J    = (double *) malloc((long)m * n * sizeof(double));
    double *grad = (double *) calloc(n, sizeof(double));

    if (!r || !J || !grad) {
        free(r); free(J); free(grad);
        return NULL;
    }

    /* residuals */
    nf = 0;
    calcramigo_(&m, &n, theta, &nf, r, &lty, ty, amigo, &stop, &NPROC);

    /* Jacobian (column-major) */
    nf = 0;
    calcjamigo_(&m, &n, theta, &nf, J, &lty, ty, amigo, &stop, &NPROC);

    /* g[j] = sum_i J[i + j*m] * r[i] */
    for (int j = 0; j < n; j++) {
        double s = 0.0;
        const double *col = J + (long)j * m;
        for (int i = 0; i < m; i++) {
            s += col[i] * r[i];
        }
        grad[j] = s;
    }

    free(r);
    free(J);
    return grad;
}

/*=========================================================================
 * Gauss-Newton Hessian   H = J^T J   (n_pars x n_pars, row-major)
 *
 * Drops the second-order term  sum r_i * H_i  which is small near the
 * optimum.  This is the standard approximation used by Fides/GN.
 *
 * Cost: 1x calcjamigo_  (= 1 forward sensitivity)
 *
 * Symmetric: only upper triangle computed, then mirrored.
 * Caller must free().
 *=========================================================================*/
double* compute_hessian_gn(double *theta, int n_pars, int size_res) {
    int m = size_res, n = n_pars;
    int nf = 0, lty = 0, stop = 0, NPROC = 1;
    double *ty = NULL;

    double *J = (double *) malloc((long)m * n * sizeof(double));
    double *H = (double *) calloc((long)n * n, sizeof(double));

    if (!J || !H) {
        free(J); free(H);
        return NULL;
    }

    /* Jacobian (column-major) */
    calcjamigo_(&m, &n, theta, &nf, J, &lty, ty, amigo, &stop, &NPROC);

    /* H[j,k] = sum_i J[i,j] * J[i,k]  —  exploit symmetry */
    for (int j = 0; j < n; j++) {
        const double *cj = J + (long)j * m;
        for (int k = j; k < n; k++) {
            const double *ck = J + (long)k * m;
            double s = 0.0;
            for (int i = 0; i < m; i++) {
                s += cj[i] * ck[i];
            }
            H[j * n + k] = s;
            H[k * n + j] = s;
        }
    }

    free(J);
    return H;
}

/*=========================================================================
 * Combined:  f + gradient + GN Hessian  in a single call
 *
 * More efficient than calling the three separately because the Jacobian
 * (the expensive part — forward sensitivity) is computed only ONCE and
 * reused for both g = J^T r  and  H = J^T J.
 *
 * Parameters:
 *   theta [in]   parameter vector            (length n_pars)
 *   n_pars       number of parameters
 *   size_res     number of residuals
 *   fval  [out]  objective  f = 1/2 r^T r
 *   grad  [out]  gradient   g = J^T r         (pre-allocated, length n_pars)
 *   hess  [out]  GN Hessian H = J^T J         (pre-allocated, n_pars*n_pars, row-major)
 *
 * Returns 0 on success, -1 on failure.
 *=========================================================================*/
int compute_obj_grad_hess(double *theta, int n_pars, int size_res,
                          double *fval, double *grad, double *hess) {
    int m = size_res, n = n_pars;
    int nf, lty = 0, stop = 0, NPROC = 1;
    double *ty = NULL;

    double *r = (double *) malloc(m * sizeof(double));
    double *J = (double *) malloc((long)m * n * sizeof(double));
    if (!r || !J) { free(r); free(J); return -1; }

    /* 1. Residuals */
    nf = 0;
    calcramigo_(&m, &n, theta, &nf, r, &lty, ty, amigo, &stop, &NPROC);

    /* 2. Jacobian (single forward sensitivity solve — the costly step) */
    nf = 0;
    calcjamigo_(&m, &n, theta, &nf, J, &lty, ty, amigo, &stop, &NPROC);

    /* 3. Objective:  f = 1/2 r^T r */
    double f = 0.0;
    for (int i = 0; i < m; i++) f += r[i] * r[i];
    *fval = 0.5 * f;

    /* 4. Gradient:  g[j] = sum_i J[i,j] * r[i] */
    for (int j = 0; j < n; j++) {
        double s = 0.0;
        const double *cj = J + (long)j * m;
        for (int i = 0; i < m; i++) s += cj[i] * r[i];
        grad[j] = s;
    }

    /* 5. GN Hessian:  H[j,k] = sum_i J[i,j] * J[i,k] */
    for (int j = 0; j < n; j++) {
        const double *cj = J + (long)j * m;
        for (int k = j; k < n; k++) {
            const double *ck = J + (long)k * m;
            double s = 0.0;
            for (int i = 0; i < m; i++) s += cj[i] * ck[i];
            hess[j * n + k] = s;
            hess[k * n + j] = s;
        }
    }

    free(r);
    free(J);
    return 0;
}

/*=========================================================================
 * AMIGO model accessors
 *=========================================================================*/
int return_nstate(int n_model)      { return amigo->amigo_models[n_model]->n_states; }
int return_ntimes(int n_model)      { return amigo->amigo_models[n_model]->n_times; }
int return_nobs(int n_model)        { return amigo->amigo_models[n_model]->n_observables; }
double** return_nexp_data(int n_model) { return amigo->amigo_models[n_model]->exp_data; }
double** return_Q(int n_model)         { return amigo->amigo_models[n_model]->Q; }
double** return_sim_res(int n_model)   { return amigo->amigo_models[n_model]->sim_results; }

/*=========================================================================
 * Bounds  (keep your existing bound_b1_ ... bound_b6_ implementations)
 *=========================================================================*/
/* ... bound_b1_ through bound_b6_ unchanged ... */

void return_bounds(double *ub, double *lb) {
    return_lb(id_problem, dim, lb);
    return_ub(id_problem, dim, ub);
}


/*=========================================================================
 * Memory sizing helpers for Fides/Optimization buffers
 *=========================================================================*/

/**
 * @brief Returns the total number of elements in the Jacobian matrix.
 * Dimensions: m (residuals) x n (parameters)
 * Storage: Typically column-major as per AMIGO/CVODES convention.
 */
int return_size_jacobian() {
    int m = return_size_residual();
    return m * dim;
}

/**
 * @brief Returns the total number of elements in the Gradient vector.
 * Dimensions: n (parameters) x 1
 */
int return_size_gradient() {
    return dim;
}

/**
 * @brief Returns the total number of elements in the Gauss-Newton Hessian approximation.
 * Dimensions: n (parameters) x n (parameters)
 * Storage: Square symmetric matrix.
 */
int return_size_hessian_aprox() {
    return dim * dim;
}
