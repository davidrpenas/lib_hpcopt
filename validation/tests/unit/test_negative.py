import numpy as np
from derivcheck.references import Rosenbrock, LinearLSQ, BrokenGradient, BrokenJacobian
from derivcheck.verify import verify_gradient, verify_jacobian
from derivcheck.runner import run_provider

def test_flipped_gradient_is_rejected():
    p = BrokenGradient(Rosenbrock(2), flip_index=0)
    assert not verify_gradient(p, np.array([0.4, 0.2]))["passed"]

def test_scaled_jacobian_is_rejected():
    p = BrokenJacobian(LinearLSQ(6, 3, seed=1), scale=1.5)
    assert not verify_jacobian(p, np.array([0.1, 0.2, 0.3]))["passed"]

def test_run_provider_rejects_broken_gradient():
    out = run_provider(BrokenGradient(Rosenbrock(2)), n_random=3)
    assert out["all_passed"] is False

def test_run_provider_rejects_broken_jacobian_without_crash():
    # BrokenJacobian has no gradient (None); run_provider must skip the LSQ
    # identity check and still reject via the Jacobian check, not crash.
    out = run_provider(BrokenJacobian(LinearLSQ(8, 4, seed=0)), n_random=3)
    assert out["all_passed"] is False
