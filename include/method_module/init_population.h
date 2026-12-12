/* include/method_module/init_population.h */
#ifndef HPCOPT_INIT_POPULATION_H
#define HPCOPT_INIT_POPULATION_H
#include <gsl/gsl_rng.h>

/* GSL 1.14: gsl_qrng_sobol is defined up to 40 dimensions. Above that the
   matrix is built from independent 40-dim Sobol generators over a random
   permutation of the coordinates. */
#define INIT_POP_SOBOL_MAXDIM 40

int init_population_generate(int nvar, int n0, int n_given,
                             const double *lb, const double *ub,
                             gsl_rng *r, double *X, int *perm_out);
int init_population_sobol_blocks(int nvar);

void initpopulationgenerate_(void *exp1_, int *nvar, int *n0, int *n_given,
                             double *lb, double *ub, double *X,
                             int *nblocks, int *ierr);
#endif
