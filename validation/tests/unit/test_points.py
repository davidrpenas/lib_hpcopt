import numpy as np
from derivcheck.points import point_battery
from derivcheck.references import Rosenbrock

def test_battery_within_bounds_and_labeled():
    p = Rosenbrock(2); pts = point_battery(p, n_random=5, seed=1)
    labels = [lbl for lbl, _ in pts]
    assert "optimum" in labels and "bound_lo" in labels and "bound_hi" in labels
    assert sum(l.startswith("lhs_") for l in labels) == 5
    for _, x in pts:
        assert np.all(x >= p.lb) and np.all(x <= p.ub)
