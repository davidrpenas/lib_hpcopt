/* Exported twins of the static inline helpers of src/pyops.h (P1a plan, Task 2).
 * They exist for the L0 tests only (harness/tests/test_c_pyops.py): each one calls its
 * helper and nothing else, so the test exercises exactly the code the P1 units inline. */
#include "fidesc_internal.h"
#include "pyops.h"

double fx_l0_py_max2(double a, double b) { return fx_py_max2(a, b); }
double fx_l0_py_min2(double a, double b) { return fx_py_min2(a, b); }
double fx_l0_np_maximum(double a, double b) { return fx_np_maximum(a, b); }
double fx_l0_np_minimum(double a, double b) { return fx_np_minimum(a, b); }
double fx_l0_np_clip(double x, double lo, double hi) { return fx_np_clip(x, lo, hi); }
double fx_l0_np_spacing(double x) { return fx_np_spacing(x); }
double fx_l0_np_sign(double x) { return fx_np_sign(x); }
double fx_l0_np_sign_plus_eq0(double g) { return fx_np_sign_plus_eq0(g); }
double fx_l0_np_nanmin2(double a, double b) { return fx_np_nanmin2(a, b); }
double fx_l0_sp_diag_mul(double d, double x) { return fx_sp_diag_mul(d, x); }
double fx_l0_pow2(double x) { return fx_pow2(x); }
double fx_l0_cabs(double re, double im) { return fx_cabs(re, im); }
double fx_l0_np_frexp_scale(double m) { return fx_np_frexp_scale(m); }
int fx_l0_np_argmin(int n, const double *a, int inc) { return fx_np_argmin(n, a, inc); }
double fx_l0_np_add_reduce(int n, const double *a, int inc) { return fx_np_add_reduce(n, a, inc); }

int fx_l0_np_consts(double *out)
{
    out[0] = FX_NP_EPS;
    out[1] = FX_NP_SQRT_EPS;
    out[2] = FX_NP_TINY;
    out[3] = FX_NP_EIG_RTOL;
    out[4] = FX_NP_RTOL4;
    return 5;
}
