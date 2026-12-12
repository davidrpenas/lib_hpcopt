import numpy as np
from derivcheck.finite_diff import (central_fd_grad, complex_step_grad,
                                    central_fd_jacobian, fd_hessian_from_grad)
from derivcheck.references import Rosenbrock, LinearLSQ

def test_complex_step_matches_analytic_rosenbrock():
    p = Rosenbrock(2); x = np.array([0.3, -0.7])
    assert np.allclose(complex_step_grad(p.cost, x), p.gradient(x), rtol=1e-10)

def test_central_fd_grad_close():
    p = Rosenbrock(2); x = np.array([0.3, -0.7])
    assert np.allclose(central_fd_grad(p.cost, x), p.gradient(x), rtol=1e-5)

def test_fd_jacobian_matches_A():
    p = LinearLSQ(6, 3, seed=4); x = np.zeros(3)
    assert np.allclose(central_fd_jacobian(p.residual, x), p.jacobian(x), atol=1e-6)

def test_fd_hessian_symmetric_and_close():
    p = Rosenbrock(2); x = np.array([0.5, 0.5])
    H = fd_hessian_from_grad(p.gradient, x)
    assert np.allclose(H, H.T)
    assert np.allclose(H, p.hessian(x), rtol=1e-3, atol=1e-3)
