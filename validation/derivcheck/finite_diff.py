import numpy as np

# THE STEP IS rel * scale[i], AND scale IS NOT ALWAYS max(1, |x_i|).
#
# That default is right for a variable of order one and wrong by orders of
# magnitude for one that is not. A NIST StRD parameter can be 4.6e-05
# (misra1a's b2, whose whole box is [4.6e-05, 5.5e-03]): max(1, |x|) is 1
# there, so the "step" at rel = 1e-6 is 1e-6 -- twenty times the parameter
# itself, and far enough away that the difference quotient is not a derivative
# of anything. The measured result was a Jacobian "error" of 1.6e-01 against a
# Jacobian that is analytically exact.
#
# So `scale` is a parameter. None keeps the old rule exactly, which is what
# every provider in references.py wants (their boxes are [-10, 10] and
# [-5, 10]); a provider that knows its own scales passes them -- see
# ProblemProvider.fd_scale and derivcheck/providers/nist.py, which uses
# max(|x_i|, a small fraction of the box) so that the step is relative to the
# parameter and still defined where the parameter is zero.
def _scale_of(x, scale):
    x = np.asarray(x, float)
    if scale is None:
        return np.maximum(1.0, np.abs(x))
    sc = np.asarray(scale, float)
    if sc.shape != x.shape:
        raise ValueError("fd scale has shape %s, the point has %s"
                         % (sc.shape, x.shape))
    return sc

def central_fd_grad(f, x, rel=1e-6, scale=None):
    x = np.asarray(x, float); n = x.size; g = np.empty(n)
    sc = _scale_of(x, scale)
    for i in range(n):
        h = rel * sc[i]
        xp = x.copy(); xm = x.copy(); xp[i] += h; xm[i] -= h
        g[i] = (f(xp) - f(xm)) / (2.0*h)
    return g

def complex_step_grad(f, x, h=1e-20):
    x = np.asarray(x, float); n = x.size; g = np.empty(n)
    for i in range(n):
        xp = x.astype(complex); xp[i] += 1j*h
        g[i] = f(xp).imag / h
    return g

def central_fd_jacobian(r, x, rel=1e-6, scale=None):
    x = np.asarray(x, float); n = x.size
    r0 = np.asarray(r(x)); m = r0.size
    J = np.empty((m, n))
    sc = _scale_of(x, scale)
    for i in range(n):
        h = rel * sc[i]
        xp = x.copy(); xm = x.copy(); xp[i] += h; xm[i] -= h
        J[:, i] = (np.asarray(r(xp)) - np.asarray(r(xm))) / (2.0*h)
    return J

def fd_hessian_from_grad(grad_fn, x, rel=1e-5):
    x = np.asarray(x, float); n = x.size; H = np.empty((n, n))
    for i in range(n):
        h = rel * max(1.0, abs(x[i]))
        xp = x.copy(); xm = x.copy(); xp[i] += h; xm[i] -= h
        H[:, i] = (np.asarray(grad_fn(xp)) - np.asarray(grad_fn(xm))) / (2.0*h)
    return 0.5*(H + H.T)

def grad_step_sweep(f, x, hs, scale=None):
    return [central_fd_grad(f, x, rel=h, scale=scale) for h in hs]
