#!/usr/bin/env python3
"""
Convergence plots from a lib_hpcopt results.h5

Usage:
    python3 plot_convergence.py <results.h5> [-o OUTDIR] [--show]

Produces (PNG + PDF):
    convergence_time.{png,pdf}   best objective vs wall-clock time
    convergence_evals.{png,pdf}  best objective vs number of evaluations

Reads the layout written by src/output/output_hdf5.c:
    /worker_<i>                       attrs: idp, is_master, dim, VTR, maxtime, ...
    /worker_<i>/convergence/{time,fx,n_eval}      (live improvements; may be empty)
    /worker_<i>/csv/convergence/{Time,BestFx,N_evals}  (embedded CSV; slaves)
    /worker_<i>/best/{fx,time,n_eval,x}
Falls back from the live group to the embedded CSV automatically.
"""
import argparse
import os
import sys

import h5py
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Fixed categorical order (validated: CVD-safe, chroma/lightness in band).
# Never cycled: beyond 6 workers we fall back to composite encoding via dashes.
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300"]
DASHES = [(None, None), (6, 2), (2, 2), (8, 2, 2, 2), (1, 1.6), (10, 3)]
INK, MUTED, GRID = "#1b1b1a", "#5c5c58", "#e4e4e1"


def _get(grp, *names):
    """First present, non-empty dataset among names (case tolerant)."""
    for n in names:
        if n in grp:
            a = np.asarray(grp[n][()]).ravel()
            if a.size:
                return a.astype(float)
    return None


def read_workers(path):
    """-> list of dicts {label, t, fx, ne, best, vtr, master}"""
    out = []
    with h5py.File(path, "r") as f:
        keys = sorted((k for k in f if k.startswith("worker_")),
                      key=lambda s: int(s.split("_")[1]))
        for k in keys:
            g = f[k]
            t = fx = ne = None
            if "convergence" in g:                       # live improvements
                c = g["convergence"]
                t, fx, ne = _get(c, "time"), _get(c, "fx"), _get(c, "n_eval")
            if fx is None and "csv/convergence" in g:    # embedded CSV fallback
                c = g["csv/convergence"]
                t = _get(c, "Time", "time")
                fx = _get(c, "BestFx", "bestfx")
                ne = _get(c, "N_evals", "n_evals")
            if fx is None or fx.size == 0:
                continue
            best = float(g["best/fx"][()]) if "best/fx" in g else float(np.min(fx))
            out.append(dict(
                label=f"rank {int(g.attrs.get('idp', k.split('_')[1]))}"
                      + (" (master)" if int(g.attrs.get("is_master", 0)) else ""),
                t=t, fx=fx, ne=ne, best=best,
                vtr=float(g.attrs["VTR"]) if "VTR" in g.attrs else None,
                master=bool(int(g.attrs.get("is_master", 0))),
            ))
    return out


def _style(ax, xlabel, ylabel, title, ylog):
    ax.set_xlabel(xlabel, color=MUTED, fontsize=10)
    ax.set_ylabel(ylabel, color=MUTED, fontsize=10)
    ax.set_title(title, color=INK, fontsize=12, pad=12, loc="left")
    if ylog:
        ax.set_yscale("log")
    ax.grid(True, which="major", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=9)


def vtr_near_data(vtr, fx, ylog):
    """Whether the VTR line belongs on the plot of the values fx: only when it is near them.

    The campaigns' <vtr> is -1e100 (no target) and results.h5 stores it on every worker; drawn with axhline it
    stretched every linear axis down to -1e100 and left the curves as a flat line at the top (negative costs,
    costs reaching 0, any run whose costs span less than the 50x that makes the axis log). Near is within one
    data range of the data on a linear axis, and within the data's decades (at least one) of them on a log one,
    which cannot show a VTR <= 0 at all. The range is that of the FINITE values: one inf (a worker whose best
    is still a failed evaluation) made the span infinite and every finite VTR, -1e100 included, near."""
    if vtr is None or not np.isfinite(vtr) or fx is None:
        return False
    fx = np.asarray(fx, dtype=float)
    fx = fx[np.isfinite(fx)]
    if fx.size == 0:
        return False
    lo, hi = float(np.min(fx)), float(np.max(fx))
    if ylog:
        if vtr <= 0 or lo <= 0:
            return False
        llo, lhi = np.log10(lo), np.log10(hi)
        span = max(lhi - llo, 1.0)
        return bool(llo - span <= np.log10(vtr) <= lhi + span)
    span = hi - lo
    if span == 0:
        span = max(abs(hi), 1.0)
    return bool(lo - span <= vtr <= hi + span)


def plot(workers, xkey, xlabel, fname, outdir, show):
    series = [w for w in workers if w.get(xkey) is not None and w[xkey].size]
    if not series:
        print(f"  (no data for {xlabel}; skipped)")
        return
    fig, ax = plt.subplots(figsize=(8.2, 5.0), dpi=140)

    # positive-only data -> log scale reads the orders of magnitude that matter
    allfx = np.concatenate([w["fx"] for w in series])
    ylog = bool(np.all(allfx > 0)) and (allfx.max() / max(allfx.min(), 1e-300) > 50)

    for i, w in enumerate(series):
        c = SERIES[i % len(SERIES)]
        d = DASHES[i % len(DASHES)]
        x, y = w[xkey], w["fx"]
        o = np.argsort(x)
        line, = ax.step(x[o], y[o], where="post", color=c, linewidth=2.0,
                        label=w["label"], solid_capstyle="round")
        if d[0] is not None:
            line.set_dashes(list(d))
        # direct label at the end of each curve (secondary encoding: identity is
        # never carried by color alone)
        ax.annotate(w["label"], (x[o][-1], y[o][-1]), color=c, fontsize=8.5,
                    xytext=(4, 0), textcoords="offset points",
                    va="center", ha="left", clip_on=False)

    vtr = next((w["vtr"] for w in series if w["vtr"] is not None), None)
    if vtr_near_data(vtr, allfx, ylog):
        ax.axhline(vtr, color=MUTED, linewidth=1.2, linestyle=":", zorder=1)
        ax.annotate("VTR", (ax.get_xlim()[0], vtr), color=MUTED, fontsize=8.5,
                    xytext=(2, 3), textcoords="offset points")

    _style(ax, xlabel, "best objective f(x)", "Convergence", ylog)
    ax.legend(frameon=False, fontsize=9, labelcolor=MUTED, loc="best")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        p = os.path.join(outdir, f"{fname}.{ext}")
        fig.savefig(p, bbox_inches="tight", facecolor="white")
        print(f"  escrito {p}")
    if show:
        plt.show()
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("h5")
    ap.add_argument("-o", "--outdir", default=None)
    ap.add_argument("--show", action="store_true")
    a = ap.parse_args()

    outdir = a.outdir or os.path.dirname(os.path.abspath(a.h5)) or "."
    os.makedirs(outdir, exist_ok=True)

    workers = read_workers(a.h5)
    if not workers:
        print(f"ERROR: no convergence data in {a.h5}", file=sys.stderr)
        print("       (groups /worker_*/convergence and /csv/convergence are empty)",
              file=sys.stderr)
        sys.exit(1)

    print(f"{a.h5}: {len(workers)} worker(s) with convergence data")
    for w in workers:
        print(f"  {w['label']:<18} points={w['fx'].size:<6} best={w['best']:.6g}")
    plot(workers, "t", "time (s)", "convergence_time", outdir, a.show)
    plot(workers, "ne", "evaluations", "convergence_evals", outdir, a.show)


if __name__ == "__main__":
    main()
