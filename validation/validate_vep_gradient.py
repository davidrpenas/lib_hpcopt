#!/usr/bin/env python3
"""Validate the VEP (pythonNLP) objective gradient.

The VEP cost is f(x) = ||R(x)||, so the gradient is g = J^T R / ||R||, with J the
analytic residual Jacobian the P1-P4 modules expose as
`residuals_jacobian_function`.  The interface used to build g by central finite
differences instead: 2*dim cost evaluations.  Measured by this script (P1-P4,
dim 85, once numba has compiled): 0.34-0.43 s per finite-difference gradient
against 0.06-0.13 s per analytic one, 3.4-5.7x per point.  An earlier note here
claimed ~100 s per FD gradient -- that was the JIT compile of the FIRST call
read as the steady-state cost, and the --fd layer below refutes it on every run
by printing both times.  Speed is the smaller half of the win: the analytic
gradient is EXACT, while the stencil carries an O(h^2) + O(eps/h) error that a
line search feels first near a minimum, exactly where it has to decide whether
it has converged.

Two layers. The second one costs an extra run of every problem, not the three
orders of magnitude this line used to claim:

  default (login gate, < 2 min)
      Runs `--derivcheck-vep` once per problem and checks, per point:
        * the interface really took the analytic path (GRADMODE analytic),
        * the sizes agree (size_j == m*dim, size_grad == dim),
        * the premise holds: COST == ||R|| to round-off (if f were not ||R||,
          J^T R/||R|| would be the gradient of another function),
        * the identity g*||R|| == J^T R, with J^T R recomputed by the dump tool
          from an independent Jacobian call.  A transposed read of the
          column-major J, a missing division or a wrong m all break it.
        * the ||R|| == 0 guard: at params_true the residuals vanish and the
          gradient must be exactly zero rather than 0/0.

  --fd (~40 s for P1-P4, and it runs inside validation/run_all_tests.sh)
      Runs each problem a second time with HPCOPT_VEP_FD_GRAD=1, which forces
      the old central-difference path, and compares the two gradients:
      relative error on ||g|| <= 1e-6 and per-component median <= 1e-5.  It is
      cheap enough for the login-node suite because a VEP evaluation costs ~2 ms
      once numba has compiled; it was left to the queue while the ~100 s figure
      above was believed.

Usage (from the repository root):
    python3 validation/validate_vep_gradient.py [--fd] [--problems 1,2,3,4]
                                                [--bin bin/paralleltestbed_CORE]
No numpy: the dump carries only dim-sized vectors, and the gate environment that
runs the CORE binary is not the one that owns the scientific stack.
"""
import argparse
import math
import os
import re
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

# Tolerances. The analytic layer is an algebraic identity between two
# computations of the same quantity, so it is checked at round-off; the FD layer
# compares against a stencil whose own error is O(h^2)+O(eps/h) ~ 1e-6 relative.
TOL_IDENT_REL = 1e-9     # ||g*||R|| - J^T R|| / ||J^T R||
TOL_COST_REL = 1e-12     # |COST - ||R||| / ||R||
TOL_FD_NORM = 1e-6       # | ||g_an|| - ||g_fd|| | / ||g_fd||
TOL_FD_MEDIAN = 1e-5     # median per-component relative error


def norm(v):
    return math.sqrt(sum(c * c for c in v))


def median(v):
    s = sorted(v)
    n = len(s)
    if n == 0:
        return 0.0
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def parse_dump(path):
    """Parse a --derivcheck-vep dump into a header dict and a list of points."""
    head = {}
    points = []
    cur = None
    with open(path) as fh:
        for line in fh:
            tok = line.split()
            if not tok:
                continue
            key = tok[0]
            if key == "DIM":
                # DIM <n> NP <np> BENCH <id> GRADMODE <analytic|fd>
                head = {"dim": int(tok[1]), "np": int(tok[3]),
                        "bench": int(tok[5]), "gradmode": tok[7]}
            elif key == "POINT":
                cur = {"idx": int(tok[1])}
                points.append(cur)
            elif cur is None:
                continue
            elif key == "X":
                cur["x"] = [float(v) for v in tok[1:]]
            elif key == "COST":
                cur["cost"] = float(tok[1])
            elif key == "NORMR":
                # NORMR <v> M <m> SIZEJ <sj> SIZEG <sg>
                cur["normr"] = float(tok[1])
                cur["m"] = int(tok[3])
                cur["size_j"] = int(tok[5])
                cur["size_g"] = int(tok[7])
            elif key == "G":
                cur["g"] = [float(v) for v in tok[1:]]
            elif key == "JTR":
                cur["jtr"] = [float(v) for v in tok[1:]]
            elif key == "TIMES":
                # TIMES cost <s> grad <s> res <s> jac <s>
                cur["t"] = {tok[i]: float(tok[i + 1]) for i in range(1, len(tok), 2)}
    return head, points


def run_dump(binary, bench, out, force_fd, verbose):
    env = dict(os.environ)
    if force_fd:
        env["HPCOPT_VEP_FD_GRAD"] = "1"
    else:
        env.pop("HPCOPT_VEP_FD_GRAD", None)
    cmd = [binary, "--derivcheck-vep", str(bench), "auto", out]
    t0 = time.time()
    p = subprocess.run(cmd, cwd=ROOT, env=env, stdout=subprocess.PIPE,
                       stderr=subprocess.PIPE, universal_newlines=True)
    dt = time.time() - t0
    if verbose or p.returncode != 0:
        sys.stdout.write(p.stderr)
    return p.returncode, dt


def check_table_in_sync():
    """The dump tool keeps its own bench_id -> module table; setup_benchmarks_HPC.c
    keeps the one the real runs use.  Two tables that drift apart would have the
    validation bless a module the optimiser never loads, so compare them here."""
    pat = re.compile(r'current_bench\s*==\s*(\d+)\)\s*name_file\s*=\s*"([^"]+)"')
    prod = dict((int(a), b) for a, b in pat.findall(
        open(os.path.join(ROOT, "src", "setup_benchmarks_HPC.c")).read()))
    tool_src = os.path.join(ROOT, "src", "derivcheck_vep.c")
    if not os.path.exists(tool_src):
        return ["src/derivcheck_vep.c does not exist"]
    tool = dict((int(a), b) for a, b in re.findall(
        r'\{\s*(\d+)\s*,\s*"([^"]+)"\s*\}', open(tool_src).read()))
    bad = []
    for bid, name in sorted(tool.items()):
        if prod.get(bid) != name:
            bad.append("bench %d: the tool loads %s, setup_benchmarks_HPC.c loads %s"
                       % (bid, name, prod.get(bid)))
    return bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", default=os.path.join("bin", "paralleltestbed_CORE"))
    ap.add_argument("--problems", default="1,2,3,4")
    ap.add_argument("--fd", action="store_true",
                    help="also run the finite-difference path and compare (slow)")
    ap.add_argument("--keep", default=None, help="directory to keep the dumps in")
    ap.add_argument("-v", "--verbose", action="store_true")
    args = ap.parse_args()

    binary = args.bin if os.path.isabs(args.bin) else os.path.join(ROOT, args.bin)
    if not os.path.exists(binary):
        print("SKIP: %s not built" % args.bin)
        return 0

    fail = 0
    for msg in check_table_in_sync():
        print("FAIL: " + msg)
        fail = 1

    outdir = args.keep or tempfile.mkdtemp(prefix="vepgrad_")
    if not os.path.isdir(outdir):
        os.makedirs(outdir)

    for bench in [int(b) for b in args.problems.split(",")]:
        tag = "P%d" % bench
        out = os.path.join(outdir, "vep_%s_analytic.txt" % tag)
        rc, dt = run_dump(binary, bench, out, force_fd=False, verbose=args.verbose)
        if rc != 0:
            print("FAIL: %s: --derivcheck-vep returned %d "
                  "(the dump mode does not exist, or the run failed)" % (tag, rc))
            fail = 1
            continue
        head, pts = parse_dump(out)
        if not pts:
            print("FAIL: %s: the dump has no points" % tag)
            fail = 1
            continue
        if head.get("gradmode") != "analytic":
            print("FAIL: %s: the interface reports GRADMODE=%s; the analytic Jacobian "
                  "path is not the one in use" % (tag, head.get("gradmode")))
            fail = 1
        dim = head["dim"]
        print("--- %s  dim=%d  points=%d  (dump in %.1f s)" % (tag, dim, len(pts), dt))

        for pt in pts:
            i = pt["idx"]
            g, jtr, nr = pt["g"], pt["jtr"], pt["normr"]
            if len(g) != dim or pt["size_g"] != dim:
                print("FAIL: %s pt%d: size_grad=%d, expected %d"
                      % (tag, i, pt["size_g"], dim))
                fail = 1
                continue
            if pt["m"] > 0 and pt["size_j"] != pt["m"] * dim:
                print("FAIL: %s pt%d: size_j=%d, expected m*dim=%d"
                      % (tag, i, pt["size_j"], pt["m"] * dim))
                fail = 1
            if any(not math.isfinite(c) for c in g):
                print("FAIL: %s pt%d: the gradient has non-finite components" % (tag, i))
                fail = 1
                continue

            if nr == 0.0:
                # params_true: the observations were generated there, so R is
                # exactly zero and ||R|| is not differentiable.  The guard must
                # return an exact zero, never 0/0.
                if any(c != 0.0 for c in g):
                    print("FAIL: %s pt%d: ||R||=0 and the gradient is not zero "
                          "(max |g|=%.3e)" % (tag, i, max(abs(c) for c in g)))
                    fail = 1
                else:
                    print("ok  : %s pt%d: ||R||=0 -> g=0 exactly (guard)" % (tag, i))
                continue

            if abs(pt["cost"] - nr) > TOL_COST_REL * nr:
                print("FAIL: %s pt%d: COST=%.17g but ||R||=%.17g; f is not ||R|| and "
                      "J^T R/||R|| is then the gradient of another function"
                      % (tag, i, pt["cost"], nr))
                fail = 1

            # g*||R|| == J^T R
            diff = [g[k] * nr - jtr[k] for k in range(dim)]
            rel = norm(diff) / norm(jtr) if norm(jtr) > 0 else norm(diff)
            ok = rel <= TOL_IDENT_REL
            print("%s: %s pt%d: ||R||=%.6g |g|=%.6g  identity rel=%.2e"
                  % ("ok  " if ok else "FAIL", tag, i, nr, norm(g), rel))
            if not ok:
                fail = 1

        if args.fd:
            outf = os.path.join(outdir, "vep_%s_fd.txt" % tag)
            rc, dtf = run_dump(binary, bench, outf, force_fd=True, verbose=args.verbose)
            if rc != 0:
                print("FAIL: %s: the forced-FD dump returned %d" % (tag, rc))
                fail = 1
                continue
            headf, ptsf = parse_dump(outf)
            if headf.get("gradmode") != "fd":
                print("FAIL: %s: HPCOPT_VEP_FD_GRAD=1 did not select the FD path "
                      "(GRADMODE=%s)" % (tag, headf.get("gradmode")))
                fail = 1
            for pa, pf in zip(pts, ptsf):
                if pa["x"] != pf["x"]:
                    print("FAIL: %s pt%d: the two runs used different points"
                          % (tag, pa["idx"]))
                    fail = 1
                    continue
                if pa["normr"] == 0.0:
                    continue          # ||R||=0: f is not differentiable there
                ga, gf = pa["g"], pf["g"]
                na, nf = norm(ga), norm(gf)
                dn = abs(na - nf) / nf if nf > 0 else abs(na - nf)
                comp = [abs(ga[k] - gf[k]) / max(abs(gf[k]), 1e-8) for k in range(dim)]
                med, mx = median(comp), max(comp)
                ok = dn <= TOL_FD_NORM and med <= TOL_FD_MEDIAN
                print("%s: %s pt%d vs FD: rel(||g||)=%.2e median_rel=%.2e max_rel=%.2e"
                      "  [t_analytic=%.2fs t_fd=%.2fs]"
                      % ("ok  " if ok else "FAIL", tag, pa["idx"], dn, med, mx,
                         pa.get("t", {}).get("grad", float("nan")),
                         pf.get("t", {}).get("grad", float("nan"))))
                if not ok:
                    fail = 1

    print("VEP GRADIENT: " + ("ALL GREEN" if fail == 0 else "FAILURES"))
    return fail


if __name__ == "__main__":
    sys.exit(main())
