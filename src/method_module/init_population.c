/* src/method_module/init_population.c
   The collective initial population of COSHADE.
   Column-major nvar x n0 so that Fortran reads X(nvar, n0) unchanged. */
#include <stdlib.h>
#include <string.h>
#include <gsl/gsl_qrng.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include "init_population.h"
#include "structure_paralleltestbed.h"

int init_population_sobol_blocks(int nvar)
{
    if (nvar <= 0) return 0;
    return (nvar + INIT_POP_SOBOL_MAXDIM - 1) / INIT_POP_SOBOL_MAXDIM;
}

int init_population_generate(int nvar, int n0, int n_given,
                             const double *lb, const double *ub,
                             gsl_rng *r, double *X, int *perm_out)
{
    int n_s, n_gen, nblocks, b, i, j, k;
    int *perm;
    double *pt;
    gsl_qrng **q;

    if (nvar <= 0 || n0 < 3 || n_given < 0 || n_given > n0 || lb == NULL || ub == NULL || r == NULL || X == NULL)
        return 1;
    n_s   = n0 / 3;                 /* Sobol block and opposition block */
    n_gen = n0 - n_given;           /* columns this routine writes: 0..n_gen-1 */
    if (2 * n_s > n_gen) return 1;  /* only when n_given > n0/3: the caller gives too many */

    /* 1. Uniform region: columns 2n_s .. n_gen-1 (the given ones, n_gen..n0-1, are already there). */
    for (j = 2 * n_s; j < n_gen; ++j)
        for (i = 0; i < nvar; ++i)
            X[(size_t) j * nvar + i] = lb[i] + gsl_rng_uniform(r) * (ub[i] - lb[i]);

    /* 2. Opposition of the uniform region, column by column. n_s <= n0 - 2n_s always. */
    for (j = 0; j < n_s; ++j)
        for (i = 0; i < nvar; ++i)
            X[(size_t) (n_s + j) * nvar + i] = lb[i] + ub[i] - X[(size_t) (2 * n_s + j) * nvar + i];

    /* 3. Sobol: one generator per block of at most 40 coordinates, over a
          random permutation of the coordinates (identity when one block). */
    nblocks = init_population_sobol_blocks(nvar);
    perm = (int *) malloc(sizeof(int) * (size_t) nvar);
    q    = (gsl_qrng **) malloc(sizeof(gsl_qrng *) * (size_t) nblocks);
    pt   = (double *) malloc(sizeof(double) * INIT_POP_SOBOL_MAXDIM);
    if (perm == NULL || q == NULL || pt == NULL) { free(perm); free(q); free(pt); return 1; }
    for (i = 0; i < nvar; ++i) perm[i] = i;
    if (nblocks > 1) gsl_ran_shuffle(r, perm, (size_t) nvar, sizeof(int));
    for (b = 0; b < nblocks; ++b) {
        int dim_b = nvar - b * INIT_POP_SOBOL_MAXDIM;
        if (dim_b > INIT_POP_SOBOL_MAXDIM) dim_b = INIT_POP_SOBOL_MAXDIM;
        q[b] = gsl_qrng_alloc(gsl_qrng_sobol, (unsigned int) dim_b);
        if (q[b] == NULL) {
            int c;
            for (c = 0; c < b; ++c) gsl_qrng_free(q[c]);
            free(perm); free(q); free(pt);
            return 1;
        }
    }
    for (j = 0; j < n_s; ++j) {
        for (b = 0; b < nblocks; ++b) {
            int dim_b = nvar - b * INIT_POP_SOBOL_MAXDIM;
            if (dim_b > INIT_POP_SOBOL_MAXDIM) dim_b = INIT_POP_SOBOL_MAXDIM;
            gsl_qrng_get(q[b], pt);
            for (k = 0; k < dim_b; ++k) {
                i = perm[b * INIT_POP_SOBOL_MAXDIM + k];
                X[(size_t) j * nvar + i] = lb[i] + pt[k] * (ub[i] - lb[i]);
            }
        }
    }
    for (b = 0; b < nblocks; ++b) gsl_qrng_free(q[b]);
    if (perm_out != NULL) memcpy(perm_out, perm, sizeof(int) * (size_t) nvar);
    free(perm); free(q); free(pt);
    return 0;
}

/* Fortran entry: the rank's own GSL stream (seeded by <seed> per rank). */
void initpopulationgenerate_(void *exp1_, int *nvar, int *n0, int *n_given,
                             double *lb, double *ub, double *X,
                             int *nblocks, int *ierr)
{
    experiment_total *exp1 = (experiment_total *) exp1_;
    *nblocks = init_population_sobol_blocks(*nvar);
    /* exp1->random is declared const gsl_rng * (structure_paralleltestbed.h:308),
       but it is the rank's own mutable GSL stream: getrngrandomserial_
       (common_solver_operations.c:292) draws from this same field via
       gsl_rng_uniform, which advances its internal state. Cast away the
       const to match gsl_rng_uniform()'s own (non-const) signature. */
    *ierr = init_population_generate(*nvar, *n0, *n_given, lb, ub,
                                      (gsl_rng *) exp1->random, X, NULL);
}
