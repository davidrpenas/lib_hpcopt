/*
 * vep_norm_verdict: the VEP analytic-gradient path's verdict on ||R||.
 *
 * The defect this pins (audit 2026-09-11, review of task 3.3): ||R|| == 0 and
 * ||R|| non-finite shared one `else` branch in call_to_obj_function_python, and
 * that branch returned a gradient of ZEROS. For ||R|| == 0 that is right -- the
 * residuals vanish, f is at its floor, the point is the optimum. For a NaN in R
 * -- a simulation that failed -- a zero gradient is the classic false optimum:
 * fitnessfunction_nlopt copies it into NLopt, L-BFGS reads "stationary point"
 * and stops, declaring success at a point the model could not evaluate. The
 * non-evaluable case must expose NO gradient and the DBL_MAX value convention
 * instead.
 *
 * The function body is extracted VERBATIM from benchmarks/python/python_interface.c
 * by validation/run_all_tests.sh, so this test cannot drift from the shipped
 * code the way a re-implementation would -- and python_interface.c itself needs
 * Python.h and an interpreter to link, which is exactly why the decision was
 * pulled out into a free function.
 */
#include <math.h>
#include <stdio.h>
#include <float.h>

#include "python_interface.h"       /* VEP_NORM_* */
#include "vep_norm_verdict.inc"     /* the function, extracted from the source */

static int failures = 0;

static void expect(const char *what, double nrm, int want)
{
    int got = vep_norm_verdict(nrm);
    if (got != want) {
        printf("FAIL: vep_norm_verdict(%s) = %d, expected %d\n", what, got, want);
        failures++;
    } else {
        printf("ok  : vep_norm_verdict(%s) = %d\n", what, got);
    }
}

int main(void)
{
    /* The ordinary case: a finite positive norm, gradient J^T R/||R||. */
    expect("1.0", 1.0, VEP_NORM_USABLE);
    expect("1e-300", 1e-300, VEP_NORM_USABLE);
    expect("DBL_MAX", DBL_MAX, VEP_NORM_USABLE);

    /* The true zero: exactly 0.0 and nothing else. */
    expect("0.0", 0.0, VEP_NORM_EXACT_ZERO);
    expect("-0.0", -0.0, VEP_NORM_EXACT_ZERO);

    /* The defect. A NaN must NOT come out as the zero-gradient case. */
    expect("NAN", (double) NAN, VEP_NORM_NON_EVALUABLE);
    expect("0.0/0.0", sqrt(-1.0), VEP_NORM_NON_EVALUABLE);
    expect("+inf", (double) INFINITY, VEP_NORM_NON_EVALUABLE);

    /* ||R|| is a norm, so it is never negative; if one ever arrives, it is not
     * a norm and the point is not evaluable either. */
    expect("-1.0", -1.0, VEP_NORM_NON_EVALUABLE);

    /* And the property the callback relies on, stated directly: only an exact
     * zero may produce a zero gradient. */
    if (vep_norm_verdict((double) NAN) == VEP_NORM_EXACT_ZERO) {
        printf("FAIL: a NaN norm is treated as the exact-zero optimum\n");
        failures++;
    }

    if (failures == 0)
        printf("VEP NORM VERDICT: ALL GREEN\n");
    else
        printf("VEP NORM VERDICT: %d FAILURE(S)\n", failures);
    return failures ? 1 : 0;
}
