"""
Integrity test for the flag-gated AMIGO derivative eval -- NUMERICAL, not just sizes.

Why this file was rewritten (audit 2026-07-28): the previous version probed a
hardcoded x = 0.5 and asserted only SIZES. For B2 that point is infeasible, so the
ODE fails, every residual is DBL_MAX, cost is +inf and the gradient is identically
zero -- and the test still reported "PASS". It validated plumbing on garbage.

This version, for every benchmark whose XML supplies bounds, evaluates at an
IN-BOUNDS point (geometric mean of the bounds, the sensible interior point when
parameters span orders of magnitude) and asserts:

  size_r == m, size_j == m*dim, size_grad == dim   (plumbing, as before)
  cost, R, g all FINITE and no DBL_MAX in R        (the simulation really ran)
  cost == ||R||^2                                  (cost/derivative path agree)
  g == 2 * J^T R                                   (the factor-2 convention holds)
  g != 0                                           (not a degenerate/false stationary point)

and, when the benchmark shared library exposes its own compute_gradient, that
this independent gradient agrees with the 2 J^T R the solvers are given.

Benchmarks with no XML bounds fall back to the legacy probe and are reported as
PLUMBING-ONLY so the weaker guarantee is visible instead of implied.

Two defects of this harness itself, both fixed here (audit 2026-09-11, D7):

  * The bounds XML was picked by <id> alone. <id> is not a key: id 0 is the
    circadian AMIGO benchmark in inputs/template_circadian_sacess.xml and the
    6-parameter customized example in inputs/AMIGO/TEMPLATE_CONSTRAINTS_EXAMPLE.xml,
    and the glob happened to hand over the second, so circadian was probed with
    6 of its 13 parameters and the binary answered "dim mismatch: file=6
    model=13" -- a red line about the harness, read for weeks as a red line
    about circadian. (Same trap for id 3: B1 and TEMPLATE_BBOB.xml.) The XML is
    now selected by <typebench> AND <id>, from a sorted glob so the choice is
    deterministic, and the file actually used is printed.
  * Known failures used to be indistinguishable from new ones, so the suite
    could never exit 0 and nobody could tell a regression from the standing
    CVODES front. --expected-fail lists the benchmarks whose failure is known
    and documented; they print as KNOWN FAIL and do not affect the exit code.

Usage: python3 validation/test_amigo_integrity.py     (from the repo root)
       python3 validation/test_amigo_integrity.py --expected-fail B1,B3
Exit 0 = no UNEXPECTED failure.

B1 and B3 were the standing known failures (an identically zero Jacobian) until
the sensitivity fixes of 2026-10-22 (internal note 2026-10-22-amigo-sensitivities);
the default list is now empty. HPCOPT_AMIGO_SO, passed through to the binary,
selects the libAMIGObench.so under test (run_all_tests.sh block 3 builds one
from the checkout with tools/build_amigo_so.sh).
"""
import argparse
import glob
import os
import re
import subprocess
import sys

import numpy as np

# $HPCOPT_BIN overrides which binary is measured -- the CMake build's
# bin/paralleltestbed_CORE_cmake, a pinned bin/CORE_*. Default unchanged.
BIN = os.environ.get("HPCOPT_BIN", "./bin/paralleltestbed_CORE")
env = dict(os.environ)
env["LD_LIBRARY_PATH"] = ("/opt/cesga/2020/software/Core/python/3.9.9/lib:"
                          + env.get("LD_LIBRARY_PATH", ""))

NAMES = {0: "circadian", 1: "3step", 2: "nfkb", 3: "B1", 4: "B2",
         5: "B3", 6: "B4", 7: "B5", 8: "B6"}

# The <typebench> the AMIGO benchmarks above are declared with. Any other value
# describes a different problem family that merely shares an <id>.
AMIGO_TYPEBENCH = "systemBiology_AMIGO"

# Where bounds XMLs live. Sorted, so a benchmark with several templates always
# gets the same one and a PASS is reproducible.
XML_GLOBS = ("inputs/AMIGO/TEMPLATE_*.xml", "inputs/*.xml")

# Dumping J costs m*dim numbers as text; skip the value-level test above this.
# The estimate used at the call site is dim*dim, because m is not known until the
# binary has run.  B1 is what sets the bar: dim = 1759, so the estimate is 3.09 M
# elements, the dump is hundreds of megabytes of "%.17g " and the subprocess very
# nearly exhausted the 900 s timeout below before the harness could parse any of
# it.  It goes through check_plumbing instead, which says so in its message.
MAX_J_ELEMS = 1_500_000

# GREF (the benchmark library's own compute_gradient) and G (2 J^T R) are two
# computations of the same quantity through different code, each paying for its
# own solve; a loose bound still catches a factor of 2, a transposed read or the
# gradient of another function, which is what this cross-check is for.
TOL_GREF_REL = 1e-3


def xml_bounds():
    """bench_id -> (lb, ub, source_file) from the AMIGO templates.

    Selected by <typebench> AND <id>: see the module docstring for what <id>
    alone did to circadian.
    """
    out = {}
    files = []
    for pat in XML_GLOBS:
        files.extend(glob.glob(pat))
    for f in sorted(set(files)):
        try:
            s = open(f, encoding="latin-1").read()
            mtb = re.search(r"<typebench>\s*(\S+)\s*</typebench>", s)
            if not mtb or mtb.group(1) != AMIGO_TYPEBENCH:
                continue
            mid = re.search(r"<id>\s*(\d+)\s*</id>", s)
            mlb = re.search(r"<lb>(.*?)</lb>", s, re.S)
            mub = re.search(r"<ub>(.*?)</ub>", s, re.S)
            if not (mid and mlb and mub):
                continue
            lb = np.array([float(v) for v in mlb.group(1).replace("\n", " ").split(",")])
            ub = np.array([float(v) for v in mub.group(1).replace("\n", " ").split(",")])
            if lb.size == ub.size and lb.size:
                out.setdefault(int(mid.group(1)), (lb, ub, f))
        except Exception:
            continue
    return out


def run_dump(bench, x):
    _td = os.environ.get("TMPDIR", "/tmp")
    pin, pout = f"{_td}/integ_{bench}.txt", f"{_td}/integ_{bench}_o.txt"
    with open(pin, "w") as f:
        f.write(f"1 {x.size}\n" + " ".join(f"{v:.17g}" for v in x) + "\n")
    r = subprocess.run([BIN, "--derivcheck", str(bench), pin, pout],
                       env=env, capture_output=True, text=True, timeout=900)
    if r.returncode != 0:
        return None, f"exit {r.returncode}: {r.stderr.strip()[-120:]}"
    rec = {}
    for line in open(pout):
        t = line.split()
        if not t:
            continue
        if t[0] == "DIM":
            rec["dim"], rec["m"] = int(t[1]), int(t[3])
        elif t[0] == "COST":
            rec["c"] = float(t[1])
        elif t[0] == "GSTATUS":
            rec["gstatus"] = t[1]
        elif t[0] == "G":
            rec["g"] = np.array([float(v) for v in t[1:]])
        elif t[0] == "GREF":
            rec["gref"] = np.array([float(v) for v in t[1:]])
        elif t[0] == "R":
            rec["r"] = np.array([float(v) for v in t[1:]])
        elif t[0] == "J":
            rec["J"] = np.array([float(v) for v in t[1:]])
    return rec, None


def run_flags(bench):
    r = subprocess.run([BIN, "--derivcheck-flags", str(bench)],
                       env=env, capture_output=True, text=True, timeout=900)
    if r.returncode != 0:
        return None, f"exit {r.returncode}"
    dim, rows = None, {}
    for line in r.stdout.splitlines():
        m = re.search(r"dim=(\d+)", line)
        if m:
            dim = int(m.group(1))
        p = [q.strip() for q in line.split("|")]
        if len(p) == 5 and p[1] in ("set", "0"):
            rows[p[0]] = (p[1], int(p[2]), int(p[3]), int(p[4]))
    return (dim, rows), None


def check_numeric(bench, lb, ub, src):
    x = np.sqrt(np.maximum(lb, 0) * np.maximum(ub, 0))
    bad = ~np.isfinite(x) | (x <= 0)
    x[bad] = 0.5 * (lb[bad] + ub[bad])          # non-positive bounds -> arithmetic mean
    rec, err = run_dump(bench, x)
    if err:
        return False, f"bounds from {src}: {err}"
    dim, m = rec["dim"], rec["m"]
    r, g, c = rec["r"], rec["g"], rec["c"]
    p = []
    # MANDATORY, not defaulted.  src/derivcheck_amigo.c prints GSTATUS on every
    # dump; a dump without it is an old binary or a truncated file, and reading
    # that as "ok" is exactly the assumption this harness exists to refuse -- it
    # would grade the G line as a gradient when the run never said it was one.
    if "gstatus" not in rec:
        return False, ("bounds from %s: the dump has no GSTATUS line (stale "
                       "binary or truncated output)" % src)
    gstatus = rec["gstatus"]
    if gstatus != "ok":
        # The dump says the production path refused to expose a gradient here,
        # which is the honest report of a failed sensitivity and NOT the same
        # thing as a gradient that happens to be zero.
        p.append(f"no gradient exposed ({gstatus})")
    if r.size != m:                 p.append(f"size_r {r.size} != {m}")
    if g.size != dim:               p.append(f"size_grad {g.size} != {dim}")
    if not np.isfinite(c):          p.append(f"cost not finite ({c})")
    if not np.all(np.isfinite(r)):  p.append("R has non-finite entries")
    if not np.all(np.isfinite(g)):  p.append("g has non-finite entries")
    if (np.abs(r) > 1e307).any():   p.append("R contains DBL_MAX (the ODE failed)")
    if gstatus == "ok" and np.all(g == 0):
        p.append("g identically ZERO (false stationary point)")
    if np.isfinite(c):
        ssq = float(np.sum(r.astype(float) ** 2))
        if not np.isclose(c, ssq, rtol=1e-6):
            p.append(f"cost {c:.6g} != ||R||^2 {ssq:.6g}")
    if "J" in rec and rec["J"].size == m * dim:
        Jm = rec["J"].reshape(m, dim, order="F")
        g2 = 2.0 * (Jm.T @ r)
        rel = np.abs(g - g2) / np.maximum(np.abs(g2), 1e-8)
        if np.median(rel) > 1e-8:
            p.append(f"g != 2*J^T R (median rel {np.median(rel):.2e})")
    elif "J" in rec:
        p.append(f"size_j {rec['J'].size} != m*dim {m*dim}")
    # Cross-check against the benchmark library's own gradient when it has one.
    # G is built by the framework from R and J; GREF is computed inside
    # libAMIGObench.so. Two routes to the same number, so a disagreement means
    # one of them is wrong.
    # ...AND ONLY WHERE THERE IS A GRADIENT TO CROSS-CHECK.  When gstatus is not
    # "ok" the dump writes G as a row of zeros (there is no g to print), so the
    # comparison below would measure that placeholder against a perfectly good
    # library gradient and report a disagreement of 1.00e+00 on top of the
    # "no gradient exposed" line that already says what happened.
    extra = ""
    if gstatus == "ok" and "gref" in rec and rec["gref"].size == dim \
            and np.all(np.isfinite(rec["gref"])):
        gr = rec["gref"]
        den = float(np.linalg.norm(gr))
        relg = float(np.linalg.norm(g - gr)) / den if den > 0 else float(np.linalg.norm(g - gr))
        extra = f" gref_rel={relg:.2e}"
        if relg > TOL_GREF_REL:
            p.append(f"2*J^T R disagrees with the library compute_gradient "
                     f"(rel {relg:.2e} > {TOL_GREF_REL:g})")
    if p:
        return False, f"dim={dim} m={m} [{src}]: " + "; ".join(p)
    return True, (f"dim={dim} m={m} cost={c:.6g} ||g||={np.linalg.norm(g):.4g}"
                  f"{extra} (finite, consistent) [{src}]")


def check_plumbing(bench):
    res, err = run_flags(bench)
    if err:
        return False, err
    dim, rows = res
    if dim is None or not rows:
        return False, "output could not be parsed"
    p = []
    cst = rows.get("global/derivfree (cost)")
    if cst and (cst[1] or cst[2] or cst[3]):
        p.append(f"cost-only mode leaks derivatives {cst}")
    rr = rows.get("NL2SOL calcr_ (res)")
    m = rr[1] if rr else 0
    if rr and (rr[1] <= 0 or rr[2] or rr[3]):
        p.append(f"residual mode {rr}")
    jj = rows.get("NL2SOL calcj_ (jac)")
    if jj and jj[2] != m * dim:
        p.append(f"size_j {jj[2]} != m*dim {m*dim}")
    gg = rows.get("LBFGS/VAR1 (grad)")
    if gg and (gg[3] != dim or gg[1] != m):
        p.append(f"gradient mode {gg}")
    if p:
        return False, "; ".join(p)
    return True, f"dim={dim} m={m} size_j={m*dim} (PLUMBING ONLY: no XML bounds)"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--expected-fail", default="",
                    help="comma-separated benchmark names whose failure is known and "
                         "documented (default: none; B1,B3 until 2026-10-22). "
                         "They print as KNOWN FAIL and do not set the exit code.")
    args = ap.parse_args()
    expected = {s.strip() for s in args.expected_fail.split(",") if s.strip()}
    unknown = expected - set(NAMES.values())
    if unknown:
        print("FAIL harness: --expected-fail names no benchmark: "
              + ", ".join(sorted(unknown)))
        sys.exit(2)

    bounds = xml_bounds()
    unexpected = 0
    known = 0
    for b in sorted(NAMES):
        name = NAMES[b]
        try:
            if b in bounds:
                lb, ub, src = bounds[b]
                if lb.size * lb.size > MAX_J_ELEMS:       # huge model (B1)
                    ok, msg = check_plumbing(b)
                    msg += " [large model: values not checked]"
                else:
                    ok, msg = check_numeric(b, lb, ub, src)
            else:
                ok, msg = check_plumbing(b)
        except subprocess.TimeoutExpired:
            ok, msg = False, "TIMEOUT"
        except Exception as e:                            # noqa: BLE001
            ok, msg = False, f"exception: {e}"
        if ok:
            note = " (listed in --expected-fail, and it passed)" if name in expected else ""
            print(f"PASS {name}: {msg}{note}")
        elif name in expected:
            known += 1
            print(f"KNOWN FAIL {name}: {msg}")
        else:
            unexpected += 1
            print(f"FAIL {name}: {msg}")
    tail = f" ({known} known failure{'s' if known != 1 else ''})" if known else ""
    print("=== integrity:",
          ("NO UNEXPECTED FAILURE" + tail) if unexpected == 0
          else f"{unexpected} UNEXPECTED FAILURE(S){tail}", "===")
    sys.exit(0 if unexpected == 0 else 1)


if __name__ == "__main__":
    main()
