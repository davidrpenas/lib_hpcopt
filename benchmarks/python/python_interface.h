


int init_python(const char *string1, const char *string2, void *data);

void* call_to_obj_function_python(double *x, void *data); 

int end_python( void *data );

/* 1 if the gradient comes from the analytic residual Jacobian, 0 if it is built
 * by central finite differences (the module exposes no Jacobian, or
 * HPCOPT_VEP_FD_GRAD forces the fallback). Only meaningful after init_python;
 * --derivcheck-vep labels its dump with it. */
int python_gradient_is_analytic(void);

/* params_true from the loaded module, malloc-ed (caller frees), or NULL when the
 * module does not define it. For validation tooling only. */
double *python_reference_point(int *n);

/* What ||R|| says about a point on the analytic gradient path g = J^T R/||R||.
 * USABLE: build the gradient. EXACT_ZERO: the residuals vanish, the gradient is
 * exactly zero and the point is the optimum. NON_EVALUABLE: ||R|| is NaN or
 * infinite, the simulation failed -- expose NO gradient and hand the solvers
 * DBL_MAX, never a zero gradient, which they would read as a stationary point. */
#define VEP_NORM_USABLE        0
#define VEP_NORM_EXACT_ZERO    1
#define VEP_NORM_NON_EVALUABLE 2
int vep_norm_verdict(double nrm);

