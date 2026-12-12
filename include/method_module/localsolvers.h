#include <structure_paralleltestbed.h>

/*=================================================================
 * NLopt interface types and forward declarations
 *=================================================================*/
typedef struct {
    void *(*func)(double*, void*);
    experiment_total *exp;
    /* The gradient solvers' per-evaluation guard (fitnessfunction_nlopt):
       before each evaluation, the search's evaluation cap (`made` of `cap`)
       and ls_budget_stop; force-stop `opt` (an nlopt_opt, void * so that this
       header needs no nlopt.h) when either says stop, and count the callbacks
       refused, which were never evaluations. */
    int guard;
    void *opt;
    long made, cap, refused;
    /* evaluations whose cost or gradient was not finite, handed to NLopt as a
       point not evaluable (fitnessfunction_nlopt) */
    long nonfinite;
    /* LBFGS and VAR1 iterate z, the method's point in the units of its box
       (callnlopt_): x_i = zs_i z_i, clamped into [xl_i, xu_i], and x0_i itself,
       bit for bit, while z_i is still z0_i (nlopt_box_unscale); xm holds the
       point of the current z. zs == NULL: NLopt's iterate is the method's point. */
    const double *zs, *z0, *x0, *xl, *xu;
    double *xm;
} nlopt_interface_data;

									
int dn2fb_(int *, int *, double *, double *, int *, int *, int *, double *,
           int *, double *, void* , int *, void *(*fitnessfunction)(double*, void*));

int dn2gb_(int *, int *, double *, double *, int *, int *, int *, double *,
           int *, double *, void* , int *, void *(*fitnessfunction)(double*, void*));

void callnl2sol_(void *, void *(*fitnessfunction)(double*, void*),double *, long *, int *, long *, int *, int *);

void NL2SOL_pe(double *, int, long *, void *, long, long, int *, void *(*fitnessfunction)(double*, void*));
			      
int calcr_(int *, int *, double *, int *, double *, int *, double *, void* , int *, int *, void *(*fitnessfunction)(double*, void*));

int calcj_(int *, int* , double *, int *, double *, int *, double *, void*, int *, int *, void *(*fitnessfunction)(double*, void*));

/* maxevals is INTEGER(4) on the Fortran side (evals_per_iter), not long: see
 * the note in localsolvers.c. Declaring it long* here silences the compiler
 * and reads 4 bytes past the end. */
void callnlopt_(void *, void *(*fitnessfunction)(double*, void*),
                double *, double *, long *, int *,
                long *, double *, double *, int *);

double fitnessfunction_nlopt(unsigned , const double *, double *, void *);

void callcmaes_(void *, void *(*fitnessfunction)(double*, void*),
                double *, double *, long *, int *,
                long *, double *, double *);
