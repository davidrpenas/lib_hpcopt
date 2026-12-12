import numpy as np
from .finite_diff import (central_fd_grad, complex_step_grad,
                          central_fd_jacobian, fd_hessian_from_grad, grad_step_sweep)

DEFAULT_SWEEP = np.logspace(-3, -9, 13)

def _rel(a, b, floor=1e-8):
    # Mixed absolute/relative tolerance: near-zero reference components (e.g. the
    # gradient at an optimum, deliberately in the point battery) are judged by
    # absolute error via the floor, avoiding a spurious relative-error blow-up.
    return np.abs(a - b) / np.maximum(np.abs(b), floor)

EPS = np.finfo(float).eps

def _unresolved(stack, rel_stack, den, gate, noise=None):
    """Which entries the FINITE DIFFERENCE has not determined, from the sweep.

    `stack` holds the finite-difference estimate at each step of the sweep and
    `rel_stack` the relative error it gave. For each entry the winning step is
    the one with the smallest error, and the UNCERTAINTY of the reference there
    is how much the estimate moves at the neighbouring steps: on a plateau it
    moves by almost nothing, and off a plateau it moves by a lot. An entry
    whose reference moves by more than the gate allows is not evidence about
    the library either way, and counting it as a failure would be reporting the
    arithmetic of the check rather than the derivative. It is EXCLUDED and
    COUNTED; a check that resolves nothing fails, because then there is no
    evidence at all.

    AND WHY THE SCATTER IS NOT THE WHOLE UNCERTAINTY. `noise` is the rounding
    error of the difference quotient itself, eps*|f| / h: the value the estimate
    cannot be more accurate than, whatever the sweep does. It is needed because
    an estimate that is exactly 0.0 at every step has a scatter of exactly
    zero -- a perfect plateau at a value carrying no information. gauss1 at one
    of its box points has six gradient components between 1e-98 and 1e-12
    beside two of 1e+03 and 1e+06; the cost does not change measurably along
    any of the six, so every step returns 0.0, and the scatter alone called
    that converged.

    WHY THE NEIGHBOURS OF THE WINNER AND NOT THE WHOLE SWEEP. The first version
    of this took the smallest difference between consecutive estimates over the
    entire sweep, and it never fired: gauss1's smallest gradient component
    (1.5e-07, next to one of 3.6e+06) has a cost difference that UNDERFLOWS for
    every step below 1e-05, so the sweep ends in a run of exact zeros -- a
    perfect plateau, nine steps wide, at the wrong value. Zero agrees with zero.
    The estimate that actually won has to be the one whose stability is
    measured.

    This cannot hide a wrong derivative that the finite differences CAN see: an
    entry with a real plateau has a tiny uncertainty and stays in, and a
    library value 1% away from a converged reference then fails as it should.
    """
    nh = stack.shape[0]
    if nh < 2:
        return np.zeros(stack.shape[1], bool)
    k = rel_stack.argmin(axis=0)
    idx = np.arange(stack.shape[1])
    lo = np.maximum(k - 1, 0)
    hi = np.minimum(k + 1, nh - 1)
    unc = np.maximum(np.abs(stack[k, idx] - stack[lo, idx]),
                     np.abs(stack[k, idx] - stack[hi, idx]))
    if noise is not None:
        unc = np.maximum(unc, np.asarray(noise)[k, idx])
    return unc > gate * den


def _max_gate(prov, default):
    """The gate on the WORST component. A provider may tighten it and may not
    loosen it: strict_max_rel is a promise the provider makes about itself, and
    a promise that made a check weaker would not be one."""
    strict = getattr(prov, "strict_max_rel", None)
    return default if strict is None else min(default, float(strict))


def verify_gradient(prov, x, sweep=None):
    x = np.asarray(x, float)
    g_a = np.asarray(prov.gradient(x), float)
    exact_max = 1e-6; ode_median = 1e-5
    if prov.is_holomorphic:
        g_ref = complex_step_grad(prov.cost, x)
        rel = _rel(g_a, g_ref, floor=prov.deriv_floor("gradient", x, g_ref))
        return {"kind": "gradient", "name": prov.name, "median_rel": float(np.median(rel)),
                "max_rel": float(rel.max()), "best_h": 0.0, "worst_comp": int(rel.argmax()),
                "per_comp": rel.tolist(),
                "passed": bool(rel.max() < _max_gate(prov, exact_max))}
    sweep = DEFAULT_SWEEP if sweep is None else sweep
    sc = prov.fd_scale(x)
    if sc is None:
        sc = np.maximum(1.0, np.abs(x))
    f_at_x = float(np.real(prov.cost(x)))
    rels = []
    raw_fd = []
    for g_fd, h in zip(grad_step_sweep(prov.cost, x, sweep, scale=sc), sweep):
        raw_fd.append((g_fd, float(h)))
        rels.append((float(h), _rel(g_a, g_fd, floor=prov.deriv_floor("gradient", x, g_fd))))
    if prov.fd_per_component:
        # ONE STEP PER COMPONENT. Each component keeps the best step the sweep
        # found for IT -- see ProblemProvider.fd_per_component. best_h is then
        # the step that won for the component that ends up worst, which is the
        # only one a single number can honestly name.
        stack = np.vstack([r for _, r in rels])
        best_rel = stack.min(axis=0)
        gate = _max_gate(prov, max(exact_max*100, 1e-3))
        den = np.maximum(np.abs(g_a), prov.deriv_floor("gradient", x, g_a))
        noise = np.vstack([EPS * abs(f_at_x) / (h * sc) for _, h in raw_fd])
        skip = _unresolved(np.vstack([fd for fd, _ in raw_fd]), stack, den,
                           gate, noise=noise)
        n_unres = int(skip.sum())
        if skip.all():
            # NOTHING TO COMPARE AGAINST. Reported as a skip and not as a pass:
            # the runner counts them and fails a provider that has no evidence
            # left. bennett5 at the bottom corner of its box is the case -- the
            # model there is (b2+x)^(-1/b3) with 1/b3 = 10.7, and no step of the
            # sweep gives a difference quotient stable to the gate in ANY
            # direction.
            return {"kind": "gradient", "name": prov.name, "median_rel": 0.0,
                    "max_rel": 0.0, "best_h": 0.0, "worst_comp": -1,
                    "per_comp": [], "fd_unresolved": n_unres, "skipped": True,
                    "passed": True}
        else:
            best_rel = np.where(skip, 0.0, best_rel)
            best = float(np.median(best_rel[~skip]))
            best_h = float(sweep[int(stack.argmin(axis=0)[int(best_rel.argmax())])])
    else:
        n_unres = 0
        best = np.inf; best_h = None; best_rel = None
        for h, rel in rels:
            m = float(np.median(rel))
            if m < best: best, best_h, best_rel = m, h, rel
    thr = exact_max if prov.exact_thresh else ode_median
    passed = (best < thr) and (best_rel.max() < _max_gate(prov, max(thr*100, 1e-3)))
    return {"kind": "gradient", "name": prov.name, "median_rel": best,
            "max_rel": float(best_rel.max()), "best_h": best_h,
            "worst_comp": int(best_rel.argmax()), "per_comp": best_rel.tolist(),
            "fd_unresolved": n_unres,
            "passed": bool(passed)}

def verify_jacobian(prov, x, sweep=None):
    x = np.asarray(x, float)
    J_a = np.asarray(prov.jacobian(x), float)
    sc = prov.fd_scale(x)
    if sc is None:
        sc = np.maximum(1.0, np.abs(x))

    def one(rel_step):
        J_fd = central_fd_jacobian(prov.residual, x, rel=rel_step, scale=sc)
        floor = prov.deriv_floor("jacobian", x, J_fd)
        return _rel(J_a.ravel(), J_fd.ravel(),
                    floor=np.asarray(floor).ravel() if np.ndim(floor) else floor)

    n_unres = 0
    if not prov.fd_per_component:
        rel = one(1e-6)
        best_h = 1e-6
    else:
        # THE SAME SWEEP THE GRADIENT GETS, AND FOR THE SAME REASON. A single
        # step of 1e-6 is a choice, and for a stiff column it is the wrong one:
        # bennett5's (b2+x)^(-1/b3) has a b3 derivative that carries a factor
        # 1/b3^2, so at the bottom of that box the truncation error of a 1e-6
        # step is five orders of magnitude worse than what a shorter step gives.
        # Each entry keeps the best step of the sweep, which is what a sweep is
        # for; a check that fixed the step would be reporting the step.
        sweep = DEFAULT_SWEEP if sweep is None else sweep
        R_abs = np.abs(np.asarray(prov.residual(x), float))
        raw, rl, noise = [], [], []
        for h in sweep:
            J_fd = central_fd_jacobian(prov.residual, x, rel=h, scale=sc)
            raw.append(J_fd.ravel())
            # The rounding of ONE residual divided by the step of ONE column.
            noise.append((EPS * np.outer(R_abs, 1.0 / (h * sc))).ravel())
            fl = prov.deriv_floor("jacobian", x, J_fd)
            rl.append(_rel(J_a.ravel(), J_fd.ravel(),
                           floor=np.asarray(fl).ravel() if np.ndim(fl) else fl))
        stack = np.vstack(rl)
        rel = stack.min(axis=0)
        gate = _max_gate(prov, 1e-5)
        fl = prov.deriv_floor("jacobian", x, J_a)
        den = np.maximum(np.abs(J_a).ravel(),
                         np.asarray(fl).ravel() if np.ndim(fl) else fl)
        # The same convergence test as the gradient's, entry by entry: a
        # bennett5 Jacobian column at the bottom of its box has every entry
        # around 1e-12, which is the rounding of the residuals divided by the
        # step -- the central difference there is measuring its own noise.
        skip = _unresolved(np.vstack(raw), stack, den, gate,
                           noise=np.vstack(noise))
        n_unres = int(skip.sum())
        if skip.all():
            return {"kind": "jacobian", "name": prov.name, "max_rel": 0.0,
                    "best_h": 0.0, "fd_unresolved": n_unres, "skipped": True,
                    "passed": True}
        rel = np.where(skip, 0.0, rel)
        best_h = float(sweep[int(stack.argmin(axis=0)[int(rel.argmax())])])
    return {"kind": "jacobian", "name": prov.name, "max_rel": float(rel.max()),
            "best_h": best_h, "fd_unresolved": n_unres,
            "passed": bool(rel.max() < _max_gate(prov, 1e-5))}

def verify_hessian(prov, x):
    x = np.asarray(x, float)
    H_a = np.asarray(prov.hessian(x), float)
    H_fd = fd_hessian_from_grad(prov.gradient, x)
    rel = _rel(H_a.ravel(), H_fd.ravel())
    sym_err = float(np.max(np.abs(H_a - H_a.T)))
    min_eig = float(np.min(np.linalg.eigvalsh(0.5*(H_a + H_a.T))))
    return {"kind": "hessian", "name": prov.name, "max_rel": float(rel.max()),
            "sym_err": sym_err, "min_eig": min_eig,
            "passed": bool(rel.max() < 1e-3 and sym_err < 1e-8)}

def verify_lsq_identities(prov, x):
    """f == c * r.r and g == 2c * J^T r, from the SAME evaluation.

    c is prov.lsq_factor (see derivcheck/provider.py): 0.5 for a provider that
    minimises half the sum of squares, 1.0 for one that minimises the sum. Both
    identities are checked against the same c, which is the point -- a cost in
    one convention and a gradient in the other is a Newton step of the wrong
    length, and it is invisible in any single check taken on its own."""
    x = np.asarray(x, float)
    r = np.asarray(prov.residual(x)); J = np.asarray(prov.jacobian(x))
    g = np.asarray(prov.gradient(x))
    c = float(getattr(prov, "lsq_factor", 0.5))
    # THE DENOMINATOR IS PER COMPONENT AND HAS A FLOOR, because g is a sum of
    # terms that cancel. At a certified point every component of g is zero to
    # within rounding while the terms that build it are of order 1e+04, so
    # dividing the difference by max|g| reports how well two orderings of the
    # same cancelling sum agree -- a property of floating-point addition, not of
    # the library. prov.deriv_floor supplies the size of those terms; the
    # default 1e-8 leaves the synthetic providers where they were.
    den = np.maximum(np.abs(g), prov.deriv_floor("gradient", x, g))
    e_grad = float(np.max(np.abs(g - 2.0*c*(J.T @ r)) / den))
    e_cost = float(abs(prov.cost(x) - c*(r@r)) / max(abs(prov.cost(x)), 1e-12))
    return {"kind": "lsq_identity", "name": prov.name, "grad_vs_JTr": e_grad,
            "cost_vs_halfRR": e_cost, "max_rel": float(max(e_grad, e_cost)),
            "lsq_factor": c,
            "passed": bool(e_grad < 1e-8 and e_cost < 1e-8)}
