import numpy as np

def point_battery(prov, n_random=8, seed=0):
    lb = np.asarray(prov.lb, float); ub = np.asarray(prov.ub, float)
    pts = []
    xo = prov.optimum()
    if xo is not None:
        pts.append(("optimum", np.clip(np.asarray(xo, float), lb, ub)))
    rng = np.random.default_rng(seed)
    # Latin Hypercube in the box; log-space where bounds are strictly positive
    cuts = (np.arange(n_random) + rng.random(n_random)) / n_random
    for k in range(n_random):
        u = rng.permutation(cuts)  # one stratified coordinate per dim
        u = u[:lb.size] if u.size >= lb.size else rng.random(lb.size)
        x = lb + u * (ub - lb)
        pts.append((f"lhs_{k}", np.clip(x, lb, ub)))
    eps = 1e-9 * (ub - lb + 1.0)
    pts.append(("bound_lo", lb + eps))
    pts.append(("bound_hi", ub - eps))
    return pts
