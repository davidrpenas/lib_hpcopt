import numpy as np
from .provider import ProblemProvider

class Rosenbrock(ProblemProvider):
    is_holomorphic = True
    def __init__(self, dim=2):
        super().__init__()
        assert dim >= 2 and dim % 2 == 0
        self.name = f"rosenbrock{dim}"
        self.dim = dim
        self.lb = np.full(dim, -5.0); self.ub = np.full(dim, 10.0)
    def cost(self, x):
        x = np.asarray(x)
        # No float() cast: preserve complex dtype so complex-step differentiation works.
        return np.sum(100.0*(x[1::2]-x[0::2]**2)**2 + (1-x[0::2])**2)
    def gradient(self, x):
        x = np.asarray(x); g = np.zeros_like(x, dtype=x.dtype)
        a = x[0::2]; b = x[1::2]
        g[0::2] = -400.0*a*(b-a**2) - 2.0*(1-a)
        g[1::2] = 200.0*(b-a**2)
        return g
    def hessian(self, x):
        x = np.asarray(x); n = self.dim; H = np.zeros((n, n))
        for k in range(0, n, 2):
            a = x[k]; b = x[k+1]
            H[k, k]     = 1200.0*a**2 - 400.0*b + 2.0
            H[k, k+1]   = -400.0*a
            H[k+1, k]   = -400.0*a
            H[k+1, k+1] = 200.0
        return H
    def optimum(self): return np.ones(self.dim)

class Sphere(ProblemProvider):
    is_holomorphic = True
    def __init__(self, dim=5):
        super().__init__()
        self.name = f"sphere{dim}"; self.dim = dim
        self.lb = np.full(dim, -10.0); self.ub = np.full(dim, 10.0)
    def cost(self, x):     return np.sum(np.asarray(x)**2)
    def gradient(self, x): return 2.0*np.asarray(x)
    def hessian(self, x):  return 2.0*np.eye(self.dim)
    def optimum(self):     return np.zeros(self.dim)

class LinearLSQ(ProblemProvider):
    is_lsq = True
    is_holomorphic = True
    def __init__(self, m=8, n=4, seed=0):
        super().__init__()
        self.name = f"linlsq_{m}x{n}"; self.dim = n
        rng = np.random.default_rng(seed)
        self.A = rng.standard_normal((m, n)); self.b = rng.standard_normal(m)
        self.lb = np.full(n, -10.0); self.ub = np.full(n, 10.0)
    def residual(self, x): return self.A @ np.asarray(x) - self.b
    def jacobian(self, x): return self.A.copy()
    def cost(self, x):     r = self.residual(x); return 0.5*r@r
    def gradient(self, x): return self.jacobian(x).T @ self.residual(x)
    def hessian(self, x):  return self.A.T @ self.A
    def optimum(self):     return np.linalg.lstsq(self.A, self.b, rcond=None)[0]

class BrokenGradient(ProblemProvider):
    """Wraps a provider but corrupts one gradient component (sign flip)."""
    def __init__(self, base, flip_index=0):
        super().__init__()
        self.base = base; self.flip = flip_index
        self.name = base.name + "_brokengrad"; self.dim = base.dim
        self.lb = base.lb; self.ub = base.ub
        self.is_holomorphic = False; self.exact_thresh = base.exact_thresh
    def cost(self, x):     return self.base.cost(x)
    def gradient(self, x):
        g = np.array(self.base.gradient(x), float); g[self.flip] *= -1.0; return g
    def optimum(self):     return self.base.optimum()

class BrokenJacobian(ProblemProvider):
    """Wraps an LSQ provider but scales the Jacobian (wrong)."""
    def __init__(self, base, scale=1.5):
        super().__init__()
        self.base = base; self.scale = scale
        self.name = base.name + "_brokenjac"; self.dim = base.dim; self.is_lsq = True
        self.lb = base.lb; self.ub = base.ub
    def cost(self, x):     return self.base.cost(x)
    def residual(self, x): return self.base.residual(x)
    def jacobian(self, x): return self.scale * np.asarray(self.base.jacobian(x))
