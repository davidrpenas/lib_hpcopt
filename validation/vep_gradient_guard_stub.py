# Stub Python "module" for validation/test_vep_gradient_guard.c.
#
# residuals_function returns a NaN entry -- the simulation-failed case
# vep_norm_verdict reads as VEP_NORM_NON_EVALUABLE -- while cost_function stays
# perfectly finite and differentiable everywhere. That mismatch is exactly what
# call_to_obj_function_python's finite-difference fallback cannot tell apart
# from a healthy point once it is reached: py_eval_cost never looks at R, so a
# central-difference gradient on cost_function alone always "succeeds",
# gradient value and all. The guard has to come from the verdict on R, not from
# whether the fallback happens to produce numbers -- which is why this stub
# deliberately does NOT make cost_function blow up too.
#
# No residuals_jacobian_function is defined, so g_py_jac_func stays NULL and
# vep_analytic_gradient_available() is false: this exercises the
# grad_from_jacobian == 0 path, i.e. the "else if (compute_gradient)" fallback
# that fix 1 (phase-3 gate amendment) guards on !point_not_evaluable.


def cost_function(params):
    return float(sum(p * p for p in params))


def residuals_function(params):
    return [float("nan"), 1.0]
