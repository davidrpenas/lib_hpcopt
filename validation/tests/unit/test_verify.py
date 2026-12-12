import numpy as np
from derivcheck.verify import (verify_gradient, verify_jacobian,
                               verify_hessian, verify_lsq_identities)
from derivcheck.references import Rosenbrock, LinearLSQ

def test_gradient_passes_on_correct():
    p = Rosenbrock(2); res = verify_gradient(p, np.array([0.4, 0.2]))
    assert res["passed"] and res["max_rel"] < 1e-6

def test_jacobian_and_lsq_identities_pass():
    p = LinearLSQ(6, 3, seed=7); x = np.array([0.1, -0.2, 0.3])
    assert verify_jacobian(p, x)["passed"]
    assert verify_lsq_identities(p, x)["passed"]

def test_hessian_pass_and_symmetric():
    p = Rosenbrock(2); res = verify_hessian(p, np.array([0.5, 0.5]))
    assert res["passed"] and res["sym_err"] < 1e-8
