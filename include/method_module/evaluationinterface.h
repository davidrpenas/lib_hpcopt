#include <stddef.h>
void deallocateoutputfunction_(output_function *, void *);

void DE_correction_bounds(double *, int, double* , double* );

void DE_correction_bounds2(double *X, int D, double* Xl, double* Xu);

/* The global entry's bound correction on its own (family_slave 0 clamps, 1
   reflects): COSHADE's master applies it to the initial rows its workers
   evaluated. Fortran, implicit interface. */
void hpcopt_correct_point_(void *, double *, int *, double *, double *);

double callfitnessfunctionfortranopenmp2_(void *(*fitnessfunction)(double*, void *), void *, double *,double*, int *);

double callfitnessfunctionfortranopenmp_(void *(*fitnessfunction)(double*, void *), void *, double *, int *, double *, double *, double*, int *);

/* HPCOPT_CHECK_BOX=1 (debug): end the run with ERROR[60] when a point outside the
   problem's box reaches the objective or a local solver. evaluationinterface.c. */
void hpcopt_box_check_refresh(void);
int  hpcopt_box_check_enabled(void);
void hpcopt_check_box(experiment_total *, const double *, int, const char *);
void hpcopt_check_box_ls_(void *, double *, int *, const char *, size_t);

/* E at an objective call (<log_search>): the
   point the objective is to be given for the method's point x -- x itself in the
   natural variant, a natural copy in the log variant, which goes back through
   hpcopt_eval_point_release once the objective has returned. The last argument
   names the site for HPCOPT_CHECK_BOX. evaluationinterface.c. */
double *hpcopt_eval_point(experiment_total *, double *, int, const char *);
void    hpcopt_eval_point_release(const double *, double *);
