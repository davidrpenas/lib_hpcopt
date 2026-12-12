import numpy as np

class ProblemProvider:
    """Abstract problem. Subclasses fill only what they can; missing -> None."""
    name: str = "abstract"
    dim: int = 0
    is_lsq: bool = False
    is_holomorphic: bool = False   # True -> complex-step reference is valid
    exact_thresh: bool = True      # True -> analytic-exact thresholds apply
    # THE LEAST-SQUARES CONVENTION OF THIS PROVIDER, and the reason it is a
    # number rather than an assumption. f = lsq_factor * sum(r^2), and therefore
    # g = 2 * lsq_factor * J^T r. The providers in references.py minimise half
    # the sum of squares, which is 0.5 and was hard-coded in verify.py; the NIST
    # family (providers/nist.py) minimises the sum itself, because the NIST
    # certified values ARE sums of squares, and declares 1.0. A harness that
    # assumed one convention would report a factor of two in a library that has
    # none -- which is exactly the defect the GN convention table in
    # src/method_module/ls_gn.c exists to retire, so it is not reintroduced here.
    lsq_factor: float = 0.5
    # A gate tighter than the per-kind defaults in verify.py, for a provider
    # that can promise it. None -> the defaults. It never LOOSENS anything:
    # verify.py takes the smaller of this and its own threshold.
    strict_max_rel = None

    def __init__(self):
        self.lb = None
        self.ub = None

    # True -> verify_gradient picks the best step of the sweep SEPARATELY FOR
    # EACH COMPONENT instead of one step for the whole vector by median. The
    # default is one step, which is right when every variable has a comparable
    # sensitivity and wrong when they do not: a NIST gradient has components
    # differing by ten orders of magnitude, and the step that resolves one is
    # pure truncation error for another. A sweep exists to find the step that
    # works; nothing says it has to be the same step for every component.
    fd_per_component = False

    def deriv_floor(self, kind, x, ref):
        """The magnitude BELOW WHICH an entry of `ref` carries no information,
        used as the denominator floor of the relative error.

        Default 1e-8, absolute, which is what this harness has always used. It
        is right for a derivative whose entries are all of order one and
        meaningless for one whose entries span 1e-7 to 1e+08 -- there the
        smallest entries are below the finite-difference noise of the largest
        and an entry-wise relative test measures the noise. A provider that
        knows the scale of its own derivatives says so here; `kind` is
        "gradient" or "jacobian" and `ref` is the finite-difference reference.
        """
        return 1e-8

    def fd_scale(self, x):
        """Per-component finite-difference step scale, or None for the default
        max(1, |x_i|). A provider whose variables are not of order one has to
        say so: see the comment in derivcheck/finite_diff.py."""
        return None

    def cost(self, x):      raise NotImplementedError
    def gradient(self, x):  return None
    def residual(self, x):  return None
    def jacobian(self, x):  return None
    def hessian(self, x):   return None
    def optimum(self):      return None
