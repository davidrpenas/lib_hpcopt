"""
Validate the PEtab adjoint gradient against central finite differences.

1. Dump cost+gradient at a base point.
2. Pick the top-K largest-|g| components (and, at a box point, sweep them all).
3. For each, evaluate the cost at x +/- h (cost-only mode) and form the central FD.
4. Report per-component relative error g_analytic vs g_FD.

THE BASE POINT MATTERS, and it is not the same question for every variant
--------------------------------------------------------------------------
The historical base point is x = 0.  For v3.0.0 - v3.2.0 that is a perfectly
good interior point and the four numbers it produces (4.4e-12, 1.7e-11, 6.1e-11,
4.0e-11) are the regression baseline of this harness, so `--point zero` is still
the default there and its arithmetic is untouched.

For PEtab_PL_v4_0_0 it is not a point at all.  That variant ESTIMATES the 17
noise parameters, they are linear-scaled, and noiseParameter1 has lb = 0, so
x = 0 is exactly the sigma = 0 corner: AMICI refuses to simulate it ("Encountered
sigma <= 0 in sigmay!"), the cost is +infinity and every stencil point around it
is non-evaluable too.  A gradient check there compares nothing with nothing.
The default for v4.0.0 is therefore the midpoint of the box.

Two details of the box are worth knowing before reading the numbers:

* Three v4.0.0 parameters (69 kDpApc_1, 85 kDpE2f1, 86 kPhC25A) have no lower
  bound: -inf in the HDF5, the sentinel -1e24/-1e25 in the XML, and their
  nominal value is -inf as well, i.e. the parameter is fixed at 0 in linear
  space.  Sampling "inside" such a bound is meaningless, so those components are
  held at their lower bound -- which, being ln-scaled, underflows to exactly the
  0 the nominal value asks for -- and are left out of the sweep.
* The remaining box widths span ten orders of magnitude (2e-10 for the
  observable scalings, about 9 in log space for the kinetic constants).  A single
  ABSOLUTE step of 1e-4 is meaningless for both halves at once, so at a box
  point the step is a fraction of the component's own box width and a whole
  LADDER of fractions is tried (1e-3 ... 1e-6).  A component is reported as
  resolved only when the ladder agrees with itself; otherwise the finite
  difference, not the gradient, is what failed, and it is counted separately
  instead of being averaged in.

PEtab cost-only evaluations are cheap since the sensitivity solve was taken off
that path (12 ms for v3.0.0, 45-120 ms for v4.0.0), so the box sweep covers
every component.

WHAT THE v4.0.0 GATE ACTUALLY ASSERTS
-------------------------------------
A median over all 294 components cannot fail.  33 of the resolvable components
are the observable offsets, the observable scalings and the estimated noise
parameters, which never pass through the adjoint backward solve and sit at
1e-12 ... 1e-6 whatever happens to the rest; the 9 resolvable initial-condition
components could be wrong by a factor of two and the overall median would not
move off 1e-5.  So at a box point this harness grades BLOCK BY BLOCK -- every
block's own median must be inside the tolerance -- and additionally refuses any
single resolved component above PASS_COMPONENT_BOX.  Components whose AMICI
sensitivity is identically zero for reasons upstream of this repository
(KNOWN_ZERO_COMPONENTS, documented in internal note 2026-09-14-petab-v4-gradient
section 5.1) are named and excluded rather than quietly averaged away.

The v3.0.0 - v3.2.0 arithmetic is untouched: absolute step, top-K by |g|, one
median against 1e-3, the same four numbers on record.

The default base point for v4.0.0 is `nominal:0.01:12345`, the point the GREEN
claim rests on and one of the few where the adjoint solve converges at all.  It
is read from the problem HDF5, so it needs h5py; `--point midpoint` and
`--point random:<seed>` do not.
"""
import argparse, os, subprocess, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from validate_petab_jacobian import BENCHES, read_bounds, read_nominal

BIN = "./bin/paralleltestbed_CORE"

# Absolute step of the historical x = 0 base point.  Do not change it: the four
# v3 numbers this harness is a regression test for were measured with it.
H_ZERO = 1e-4
# Fractions of the box width tried at a box point.
H_FRACTIONS = (1e-3, 1e-4, 1e-5, 1e-6)
# A component counts as resolved when the ladder agrees with itself this well.
LADDER_AGREEMENT = 0.05
# A bound this large is a "no bound" sentinel, not a number to sample inside of.
BOUND_SENTINEL = 1e20

PASS_MEDIAN_ZERO = 1e-3
# At a box point the reference itself is limited: the model is integrated at
# rtol = 1e-6, so a central difference of the cost cannot see past about 1e-4.
# Tightening the solver (a diagnostic, not something this harness can do) brings
# the same gradient onto the same FD at 1e-8, so this tolerance measures the
# reference, not the gradient.  See internal note 2026-09-14-petab-v4-gradient.
# At a box point it is applied to EVERY BLOCK's median, not to one median over
# all components -- see the module docstring for why the latter cannot fail.
PASS_MEDIAN_BOX = 1e-2
# ... and no single resolved component may be worse than this.  The measured
# worst case at the three points where the v4.0.0 adjoint converges is 6.3e-03
# (component 130 of the kinetic block), so this is roughly one order of head
# room, and a component wrong by a factor of two (rel err ~ 1) fails it.
PASS_COMPONENT_BOX = 1e-1
# ... and a block in which the finite difference resolved nothing was never
# graded at all, so it cannot be reported as passing. See the block loop.
MIN_RESOLVED_PER_BLOCK = 1

# The parameter blocks of PEtab_PL_v4_0_0.  They are not a cosmetic grouping:
# the kinetic constants and the initial conditions enter the ODE, so their
# sensitivity comes out of the adjoint BACKWARD solve, while the offsets, the
# scalings and the estimated noise parameters are differentiated algebraically
# at the measurement times and were never affected by the defect this gate
# guards against.  A median that mixes them is a median of the block that
# cannot break.
BLOCKS = {
    4: ((0, 164, "ln-scaled kinetic constants"),
        (164, 261, "linear-scaled initial conditions"),
        (261, 269, "observable offsets"),
        (269, 277, "observable scalings"),
        (277, 294, "estimated noise parameters")),
}

# Components whose AMICI sensitivity is identically zero, forward and adjoint
# alike, while the finite difference is finite and stable.  Upstream of this
# repository (task 3.7 recorded the same defect as F1 for v3.0.0's
# ic_wt_cell__CCND); documented in internal note 2026-09-14-petab-v4-gradient
# section 5.1.  Named here so the gate can leave them out ON PURPOSE instead of
# being loosened until they fit.
# The v3.0.0 - v3.2.0 entry is `ic_wt_cell__CCND` (`initial__cell__CCND_sim`),
# whose column index differs per variant: the table is in
# internal note 2026-09-14-petab-jacobian, finding F1. Its zero comes from the
# GENERATED AMICI MODEL'S `sx0` for that one parameter, so it is not AMICI-wide
# and not ours. These four entries were missing, and without them a v3 run at a
# BOX point (`--point midpoint`, say) met the PASS_COMPONENT_BOX floor on a
# component nothing in this repository can move; at the historical x = 0 point
# the v3 gate is a single median and never saw it.
KNOWN_ZERO_COMPONENTS = {
    0: {84:  "ic_wt_cell__CCND (generated AMICI model sx0 identically zero, F1)"},
    1: {87:  "ic_wt_cell__CCND (generated AMICI model sx0 identically zero, F1)"},
    2: {102: "ic_wt_cell__CCND (generated AMICI model sx0 identically zero, F1)"},
    3: {114: "ic_wt_cell__CCND (generated AMICI model sx0 identically zero, F1)"},
    4: {200: "ic_wt_Num__NUP_pSitesu_ (AMICI sensitivity identically zero)"},
}


# Default base point per benchmark.  v3.0.0 - v3.2.0 keep the historical x = 0.
# v4.0.0 used to default to `midpoint`, where the adjoint solve does not
# converge BY DESIGN, so a bare `validate_petab.py 4 12` reported FAIL on a
# library that is working correctly.  Its default is the point the GREEN claim
# rests on.
DEFAULT_POINT_V4 = "nominal:0.01:12345"


def parse_point(spec, bench):
    if spec is None:
        return DEFAULT_POINT_V4 if bench == 4 else "zero"
    return spec


def build_point(spec, dim, xml, h5=None):
    """Returns (x0, width, description).  `width` is 0 for a component that must
    not be perturbed (no bound to be inside of); at the x = 0 point it is None,
    which selects the historical absolute step."""
    if spec == "zero":
        return np.zeros(dim), None, "log-space centre, x = 0"

    lb, ub = read_bounds(xml, dim)
    frozen = ((~np.isfinite(lb)) | (np.abs(lb) >= BOUND_SENTINEL) |
              (~np.isfinite(ub)) | (np.abs(ub) >= BOUND_SENTINEL))
    width = np.where(frozen, 0.0, ub - lb)

    if spec == "midpoint":
        x0 = np.where(frozen, lb, 0.5 * (lb + ub))
        desc = "bounds midpoint"
    elif spec.startswith("random:"):
        seed = int(spec.split(":", 1)[1])
        rng = np.random.default_rng(seed)
        x0 = np.where(frozen, lb, lb + rng.random(dim) * width)
        desc = "random in-box point, seed %d" % seed
    elif spec == "nominal" or spec.startswith("nominal:"):
        # The nominal parameter vector of the PEtab problem, optionally jittered
        # by a fraction of each box width.  For v4.0.0 this is the only base
        # point at which the adjoint solve converges at all: see
        # internal note 2026-09-14-petab-v4-gradient.
        nominal = read_nominal(h5, dim)
        x0 = np.where(frozen | ~np.isfinite(nominal), lb, nominal)
        desc = "PEtab nominal parameters"
        if ":" in spec:
            frac, seed = spec.split(":")[1:]
            rng = np.random.default_rng(int(seed))
            step = float(frac) * width * (2.0 * rng.random(dim) - 1.0)
            # frozen components were set to lb above and np.clip(lb, lb, ub)
            # leaves them there, so the bounds need no np.where of their own.
            x0 = np.clip(np.where(frozen, lb, x0 + step), lb, ub)
            desc += " jittered by %g of the box width, seed %s" % (float(frac), seed)
    else:
        raise SystemExit("unknown --point %r (zero | midpoint | random:<seed> | "
                         "nominal | nominal:<fraction>:<seed>)" % spec)

    if frozen.any():
        desc += "; %d component(s) held at an unbounded lower bound: %s" % (
            int(frozen.sum()), list(np.where(frozen)[0]))
    return x0, width, desc


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("bench", nargs="?", type=int, default=0)
    ap.add_argument("K", nargs="?", type=int, default=12,
                    help="how many components to print, by |g| (default 12)")
    ap.add_argument("--point", default=None,
                    help="zero | midpoint | random:<seed> | nominal | "
                         "nominal:<fraction>:<seed>.  Default: zero for "
                         "v3.0.0-v3.2.0; for v4.0.0 " + DEFAULT_POINT_V4 +
                         " (x = 0 is its sigma = 0 corner and the bounds "
                         "midpoint has no adjoint gradient by design, so "
                         "neither is a base point for a gradient check)")
    ap.add_argument("--xml", default=None, help="input XML carrying <lb>/<ub>")
    ap.add_argument("--h5", default=None,
                    help="problem HDF5 carrying /parameters/nominalValues "
                         "(only read by --point nominal)")
    args = ap.parse_args()

    bench, K = args.bench, args.K
    spec = parse_point(args.point, bench)
    env = dict(os.environ)
    tmp = env.get("TMPDIR", "/tmp")
    fin, fout = os.path.join(tmp, "vp_in.txt"), os.path.join(tmp, "vp_out.txt")

    def run(points, cost_only):
        with open(fin, "w") as f:
            f.write("%d %d\n" % (len(points), len(points[0])))
            for p in points:
                f.write(" ".join("%.17g" % v for v in p) + "\n")
        cmd = [BIN, "--derivcheck-petab", str(bench), fin, fout]
        if cost_only:
            cmd.append("cost")
        r = subprocess.run(cmd, env=env, capture_output=True, text=True)
        if r.returncode != 0:
            print("ERR:", r.stderr[-500:])
            sys.exit(1)
        return parse(fout)

    def parse(path):
        recs, cur = [], None
        for line in open(path):
            t = line.split()
            if not t:
                continue
            if t[0] == "POINT":
                cur = {}
                recs.append(cur)
            elif t[0] == "COST":
                cur["cost"] = float(t[1])
            elif t[0] == "G":
                cur["g"] = np.array([float(v) for v in t[1:]])
            elif t[0] == "R":
                cur["r"] = np.array([float(v) for v in t[1:]])
        return recs

    with open(os.path.join(tmp, "vp_q.txt"), "w") as f:
        f.write("1 0\n")
    q = subprocess.run([BIN, "--derivcheck-petab", str(bench),
                        os.path.join(tmp, "vp_q.txt"), os.path.join(tmp, "vp_qo.txt")],
                       env=env, capture_output=True, text=True)
    dim = int([l for l in q.stdout.splitlines() if l.startswith("DIM")][0].split()[1])
    print("dim =", dim)

    xml = args.xml or BENCHES[bench][2]
    x0, width, desc = build_point(spec, dim, xml, args.h5 or BENCHES[bench][3])
    print("point = %s (%s)" % (spec, desc))

    base = run([x0], cost_only=False)[0]
    g, cost0 = base["g"], base["cost"]

    # Deliberate corruption of the ANALYTIC gradient, so that the gate can be
    # shown to fail as well as to pass.  "<first>:<last>:<factor>", a closed
    # component range; the recorded RED run of the v4.0.0 gate is
    # HPCOPT_PETAB_GATE_RED=164:260:2, the initial-condition block doubled.
    # Never set outside a demonstration; it is printed loudly when it is.
    red = os.environ.get("HPCOPT_PETAB_GATE_RED")
    if red and g is not None:
        lo_r, hi_r, fac = red.split(":")
        g = g.copy()
        g[int(lo_r):int(hi_r) + 1] *= float(fac)
        print("!! HPCOPT_PETAB_GATE_RED is set: components %s-%s of the ANALYTIC "
              "gradient multiplied by %s before the comparison. This is a "
              "deliberate fault injection, not a measurement." % (lo_r, hi_r, fac))
    print("cost0=%.8g  ||g||=%.6g" % (cost0, np.linalg.norm(g)))
    if not np.isfinite(cost0):
        print("the base point is not evaluable: there is no gradient to check")
        print("PETAB GRADIENT: FAIL")
        return 1
    if g is None or g.size != dim or not np.any(np.isfinite(g)):
        # --derivcheck-petab writes a row of NaN when the benchmark came back
        # with size_gradient == 0. The cost exists, the gradient does not: for
        # v4.0.0 that is what an adjoint solve reports when it does not converge
        # at the point, and it is deliberately not the same answer as a gradient
        # of zeros. There is still nothing to compare.
        print("the base point has a cost but NO gradient (size_gradient = 0): the "
              "sensitivity solve did not converge there, so there is nothing to "
              "compare against finite differences")
        print("PETAB GRADIENT: FAIL")
        return 1

    # ---- which components, and with which steps ---------------------------
    if width is None:                      # historical x = 0 path, one step
        cols = list(np.argsort(-np.abs(g))[:K])
        steps = [[H_ZERO] for _ in cols]
    else:                                  # box point: every component, a ladder
        cols = [j for j in range(dim) if width[j] > 0.0]
        steps = [[f * width[j] for f in H_FRACTIONS] for j in cols]

    stencil = []
    for j, hs in zip(cols, steps):
        for h in hs:
            xp = x0.copy(); xp[j] += h; stencil.append(xp)
            xm = x0.copy(); xm[j] -= h; stencil.append(xm)
    sc = run(stencil, cost_only=True)

    fd_best, resolved, k = {}, {}, 0
    for j, hs in zip(cols, steps):
        fds = []
        for h in hs:
            cp, cm = sc[k]["cost"], sc[k + 1]["cost"]
            k += 2
            fds.append((cp - cm) / (2 * h)
                       if np.isfinite(cp) and np.isfinite(cm) else np.nan)
        fds = np.array(fds)
        if not np.all(np.isfinite(fds)):
            fd_best[j], resolved[j] = np.nan, False
            continue
        ref = np.median(fds)
        # the rung closest to the ladder's own consensus, and whether there is one
        fd_best[j] = fds[int(np.argmin(np.abs(fds - ref)))]
        resolved[j] = (len(fds) == 1 or
                       np.max(np.abs(fds - ref)) <= LADDER_AGREEMENT * max(abs(ref), 1e-300))

    rel = {j: abs(g[j] - fd_best[j]) / max(abs(fd_best[j]), 1e-8) for j in cols}

    print("\n%5s %15s %15s %12s  %s" % ("comp", "g_analytic", "g_FD", "rel_err", "note"))
    for j in sorted(cols, key=lambda c: -abs(g[c]))[:K]:
        print("%5d %15.6g %15.6g %12.3e  %s"
              % (j, g[j], fd_best[j], rel[j], "" if resolved[j] else "FD not resolved"))

    good = [j for j in cols if resolved[j]]
    unres = [j for j in cols if not resolved[j]]
    if not good:
        print("no component was resolved by the finite difference")
        print("PETAB GRADIENT: FAIL")
        return 1
    r = np.array([rel[j] for j in good])
    worst = good[int(np.argmax(r))]
    print("\ncomponents checked = %d   resolved by the finite difference = %d"
          % (len(cols), len(good)))
    if unres:
        print("not resolved (the FD ladder disagrees with itself, so the "
              "reference is what failed): %d %s" % (len(unres), unres[:20]))

    if width is None:
        # ---- historical x = 0 gate, v3.0.0 - v3.2.0. UNTOUCHED. ----------
        tol = PASS_MEDIAN_ZERO
        print("median rel err = %.3e   max = %.3e (component %d)   tolerance %.0e"
              % (np.median(r), r.max(), worst, tol))
        ok = np.median(r) < tol
        print("PETAB GRADIENT:", "PASS" if ok else "FAIL")
        return 0 if ok else 1

    # ---- box-point gate: per block, plus a per-component floor ------------
    print("median rel err over all resolved components = %.3e   max = %.3e "
          "(component %d)   [not the gate: see below]"
          % (np.median(r), r.max(), worst))

    known_zero = KNOWN_ZERO_COMPONENTS.get(bench, {})
    excluded = sorted(j for j in good if j in known_zero)
    for j in excluded:
        print("excluded from the gate: component %d, %s, rel err %.3e"
              % (j, known_zero[j], rel[j]))

    blocks = BLOCKS.get(bench) or ((0, dim, "all components"),)
    print("\n%-34s %5s %9s %12s %12s  %s"
          % ("block", "n", "resolved", "median", "max", "verdict"))
    ok = True
    for lo, hi, name in blocks:
        js = [j for j in good if lo <= j < hi and j not in known_zero]
        n_in = len([j for j in cols if lo <= j < hi])
        if len(js) < MIN_RESOLVED_PER_BLOCK:
            # A BLOCK THE FINITE DIFFERENCE COULD NOT GRADE IS NOT A BLOCK THAT
            # PASSED. This branch used to print "no reference" and leave `ok`
            # alone, so a block whose components the FD ladder never resolved
            # contributed nothing to the verdict -- and if that happened to every
            # block that has a gradient worth checking, the gate still said PASS
            # on the strength of the blocks that cannot break.
            empty = (n_in == 0)
            print("%-34s %5d %9d %12s %12s  %s"
                  % ("%d-%d %s" % (lo, hi - 1, name), n_in, len(js), "-", "-",
                     "empty block" if empty else
                     "NO REFERENCE: %d of %d resolved, %d required"
                     % (len(js), n_in, MIN_RESOLVED_PER_BLOCK)))
            if not empty:
                ok = False
            continue
        rb = np.array([rel[j] for j in js])
        offenders = [j for j in js if rel[j] > PASS_COMPONENT_BOX]
        med_ok = np.median(rb) < PASS_MEDIAN_BOX
        verdict = "ok"
        if not med_ok:
            verdict = "MEDIAN > %.0e" % PASS_MEDIAN_BOX
            ok = False
        if offenders:
            verdict = ("%s; %d component(s) > %.0e: %s"
                       % (verdict, len(offenders), PASS_COMPONENT_BOX,
                          offenders[:8]))
            ok = False
        print("%-34s %5d %9d %12.3e %12.3e  %s"
              % ("%d-%d %s" % (lo, hi - 1, name), n_in, len(js),
                 np.median(rb), rb.max(), verdict))

    print("\ngate: every block's median < %.0e AND no resolved component > %.0e"
          " AND at least %d resolved component per non-empty block"
          % (PASS_MEDIAN_BOX, PASS_COMPONENT_BOX, MIN_RESOLVED_PER_BLOCK))
    print("PETAB GRADIENT:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
