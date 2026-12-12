import numpy as np
from derivcheck.references import Rosenbrock, Sphere, LinearLSQ

def test_rosenbrock_gradient_at_optimum_is_zero():
    p = Rosenbrock(dim=2)
    g = p.gradient(p.optimum())
    assert np.linalg.norm(g) < 1e-10

def test_sphere_hessian_is_2I():
    p = Sphere(dim=5)
    H = p.hessian(np.random.default_rng(0).standard_normal(5))
    assert np.allclose(H, 2.0 * np.eye(5))

def test_linear_lsq_identities():
    # For f = 1/2||Ax-b||^2 : residual r=Ax-b, J=A, grad=J^T r, cost=1/2||r||^2
    p = LinearLSQ(m=8, n=4, seed=1)
    x = np.random.default_rng(2).standard_normal(4)
    r, J = p.residual(x), p.jacobian(x)
    assert np.allclose(p.gradient(x), J.T @ r)
    assert np.isclose(p.cost(x), 0.5 * r @ r)
    assert J.shape == (8, 4)
