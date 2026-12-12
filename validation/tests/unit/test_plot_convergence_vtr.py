"""tools/plot_convergence.py: the VTR line is drawn only where it does not stretch the axis.

The campaigns run with <vtr> -1e100 (no target), and results.h5 stores it as each worker's VTR attribute. The
plot drew it with axhline whenever the axis was linear, so the y axis of every linear plot ran down to -1e100 and
the curves were a flat line at the top: PEtab_PL_v4_0_0 (negative costs), VEP P1 (costs reaching 0) and any run
whose costs span less than the 50x that switches the axis to log. The line is drawn only when the VTR is near the
data (within the data's own range of it, or of its decades on a log axis).
"""
import importlib.util
import os

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, "..", "..", "..", "tools", "plot_convergence.py")

pytest.importorskip("matplotlib")
pytest.importorskip("h5py")


def load_tool():
    spec = importlib.util.spec_from_file_location("plot_convergence", TOOL)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def worker(fx, vtr):
    fx = np.asarray(fx, dtype=float)
    n = fx.size
    return dict(label="rank 1", t=np.linspace(0.5, 10.0, n), fx=fx, ne=np.arange(1, n + 1, dtype=float) * 10,
                best=float(fx.min()), vtr=vtr, master=False)


def drawn(pc, tmp_path, monkeypatch, workers):
    """The axes of the time plot, captured where plot() would close the figure."""
    figs = []
    monkeypatch.setattr(pc.plt, "close", lambda fig=None: figs.append(fig))
    pc.plot(workers, "t", "time (s)", "convergence_time", str(tmp_path), False)
    assert len(figs) == 1
    return figs[0].axes[0]


def vtr_lines(ax, vtr):
    return [l for l in ax.lines if len(l.get_ydata()) == 2 and all(y == vtr for y in l.get_ydata())]


@pytest.mark.parametrize("what,fx", [
    ("negative costs (PEtab_PL_v4_0_0)", [7000.0, 120.0, -3.5, -8578.5]),
    ("costs reaching 0 (VEP P1)", [30.0, 2.5, 0.0]),
    ("positive costs over less than 50x (a linear axis)", [40.0, 12.0, 1.5]),
])
def test_a_far_vtr_does_not_stretch_the_axis(tmp_path, monkeypatch, what, fx):
    pc = load_tool()
    ax = drawn(pc, tmp_path, monkeypatch, [worker(fx, -1e100)])
    lo, hi = ax.get_ylim()
    span = max(fx) - min(fx)
    assert lo >= min(fx) - span and hi <= max(fx) + span, \
        "%s: the y axis is [%g, %g] for data in [%g, %g]" % (what, lo, hi, min(fx), max(fx))
    assert not vtr_lines(ax, -1e100), "%s: the VTR -1e100 is drawn" % what


def test_a_vtr_near_the_data_is_still_drawn(tmp_path, monkeypatch):
    pc = load_tool()
    # log axis: positive costs over five decades, the target one decade under them
    ax = drawn(pc, tmp_path, monkeypatch, [worker([250.0, 3.5, 0.0025], 1e-4)])
    assert ax.get_yscale() == "log"
    assert vtr_lines(ax, 1e-4), "a VTR a decade below a log plot's data is drawn"
    # linear axis: a target inside the data's range
    ax = drawn(pc, tmp_path, monkeypatch, [worker([30.0, 2.5, 0.0], 0.0)])
    assert vtr_lines(ax, 0.0), "a VTR of 0 on costs that reach 0 is drawn"


def test_vtr_near_data_rule():
    pc = load_tool()
    near = pc.vtr_near_data
    fx = np.array([7000.0, -8578.5])
    assert not near(-1e100, fx, False)
    assert near(-9000.0, fx, False)
    assert not near(None, fx, False) and not near(float("nan"), fx, False)
    pos = np.array([250.0, 0.0025])          # five decades, 10^-2.6 .. 10^2.4
    assert near(1e-6, pos, True)             # within five decades below them
    assert not near(1e-8, pos, True) and not near(1e-30, pos, True)
    assert not near(-1.0, pos, True)         # a log axis cannot show it


def test_vtr_near_data_ignores_values_that_are_not_finite():
    """The data's range is that of its finite values: an inf (a failed evaluation still the best of a worker)
    made the span infinite and every finite VTR near, -1e100 included; NaN and -inf the same."""
    pc = load_tool()
    near = pc.vtr_near_data
    fx = np.array([7000.0, np.inf, -8578.5, np.nan])
    assert not near(-1e100, fx, False)
    assert near(-9000.0, fx, False)
    assert not near(-1e100, np.array([np.inf, 5.0, 3.0]), False)
    assert not near(1e-30, np.array([250.0, np.inf, 0.0025]), True)
    assert not near(0.0, np.array([np.inf, np.nan]), False)  # nothing finite to be near
