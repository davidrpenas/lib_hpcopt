/* Checks the guard added by the phase-3 gate amendment (fix 1) at
 * benchmarks/python/python_interface.c, call_to_obj_function_python:
 *
 *     } else if (exp1->execution.compute_gradient) {
 *
 * used to be unguarded, so a point whose residuals came back non-finite
 * (point_not_evaluable == 1, set by the vep_norm_verdict check earlier in the
 * same function) still fell into the central-finite-difference fallback and
 * came back with a full gradient (size_grad == size_x) and res->g != NULL --
 * the exact "false success" shape vep_norm_verdict exists to prevent, just
 * reached through the OTHER branch (the one grad_from_jacobian does not
 * guard). The value itself was already DBL_MAX by the time this ran, so the
 * defect could not be seen by looking at the cost alone: only size_grad/g show
 * it.
 *
 * This links the REAL benchmarks/python/python_interface.c (needs Python.h
 * and libpython3.9, hence load_binary_env) against a two-line stub Python
 * module (vep_gradient_guard_stub.py, alongside this file) whose
 * residuals_function returns a NaN. No residuals_jacobian_function is
 * defined, so vep_analytic_gradient_available() is false and the run takes
 * the grad_from_jacobian == 0 path -- the one the unguarded "else if" used to
 * mishandle.
 *
 * Run from validation/ with PYTHONPATH set to validation/ itself (or wherever
 * vep_gradient_guard_stub.py lives), e.g.:
 *
 *   gcc -O0 -Wall -o t test_vep_gradient_guard.c ../benchmarks/python/python_interface.c \
 *       -I../include -I../include/method_module -I../include/method_module/eSS \
 *       -I../include/input -I../include/structure_data -I../include/output \
 *       -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob \
 *       -I../benchmarks/systemsBiology -I../benchmarks/customized -I../benchmarks/python \
 *       -I$PYTHON_INC -L$PYTHON_LIB -lpython3.9 -lm && PYTHONPATH=. ./t
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#include <structure_paralleltestbed.h>
#include <python_interface.h>

#define DIM 2

int main(void)
{
    experiment_total exp1;
    double x[DIM] = {0.3, -0.5};
    output_function *res;
    int failures = 0;

    memset(&exp1, 0, sizeof(exp1));
    exp1.test.bench.dim              = DIM;
    exp1.execution.compute_residual  = 1;
    exp1.execution.compute_gradient  = 1;
    exp1.execution.compute_jacobian  = 0;

    if (!init_python("vep_gradient_guard_stub", "cost_function", &exp1)) {
        printf("FAIL: init_python returned failure\n");
        return 1;
    }
    if (exp1.execution.pFunc == NULL) {
        printf("FAIL: cost_function was not found -- is PYTHONPATH pointing "
               "at vep_gradient_guard_stub.py?\n");
        return 1;
    }

    res = (output_function *) call_to_obj_function_python(x, &exp1);
    if (res == NULL) {
        printf("FAIL: call_to_obj_function_python returned NULL\n");
        return 1;
    }

    if (res->g != NULL) {
        printf("FAIL: res->g = %p, expected NULL -- a non-evaluable point "
               "(NaN residual) must not hand back a gradient\n",
               (void *) res->g);
        failures++;
    } else {
        printf("ok  : res->g == NULL\n");
    }

    if (res->size_grad != 0) {
        printf("FAIL: res->size_grad = %d, expected 0\n", res->size_grad);
        failures++;
    } else {
        printf("ok  : res->size_grad == 0\n");
    }

    if (res->value != DBL_MAX) {
        printf("FAIL: res->value = %.17g, expected DBL_MAX (the "
               "non-evaluable-point convention)\n", res->value);
        failures++;
    } else {
        printf("ok  : res->value == DBL_MAX\n");
    }

    free(res->g);
    free(res->R);
    free(res->J);
    free(res->hess);
    free(res);
    end_python(&exp1);

    if (failures) {
        printf("FAIL: %d check(s) failed -- the non-evaluable point took the "
               "finite-difference gradient fallback\n", failures);
        return 1;
    }
    printf("ok  : non-evaluable residual leaves g == NULL, size_grad == 0 "
           "(fix 1 guard holds)\n");
    return 0;
}
