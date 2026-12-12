"""
The Jacobian AMIGO hands the derivative-based local solvers, against finite
differences of the residuals, on BioPreDyn B5, B3 and B1: the three problems
on which every derivative-based local solver failed until 2026-10-21
(internal note 2026-10-22-amigo-sensitivities).

It builds libAMIGObench.so from THIS checkout (tools/build_amigo_so.sh) unless
--so names one, builds validation/amigo_jac_probe.c, and for each case

  1. evaluates R and J at the benchmark's own integrator settings: what NL2SOL,
     fides, LBFGS and VAR1 are given;
  2. computes central finite differences of R at a TIGHTER reference tolerance,
     with two steps, and keeps the columns where the two agree: a column the
     differences cannot resolve says nothing about J (B5's Hill functions of
     states at ~1e-75 make a few of its columns unresolvable at any step);
  3. evaluates J at that reference tolerance too (B5 and B3: on B1 one such
     Jacobian costs ~3 min),

and asserts that J is finite, that the sensitivity solve succeeded, and

  J at the reference tolerance vs the reference differences
      median column error <= 1e-2, gradient cosine >= 0.9999  (the method)
  J at the benchmark's tolerances vs the same differences
      median column error <= 5e-2, gradient cosine >= 0.99  (what a solver
      gets; it also carries the integration error of the benchmark's
      tolerances, B5's atol is 1e-3)

on the columns the differences resolve (the gradient is 2 J^T R over them).

Two more checks ride along, because they need nothing but the probe:
  * the costs at the fixed points of fixtures/amigo/cost_reference.txt are, to
    the last bit, those of the library every campaign since 2026-09-14 used:
    the sensitivity fixes must not move the objective;
  * AMIGO_MAXERRFAILS reaches the integrator (input_AMIGO.c used to overwrite
    it with the file's value).

Usage (from the repository root, gcc and a python with numpy loaded):
    python3 validation/test_amigo_sensitivities.py [--so LIB] [--cases B5,B3,B1] [--keep DIR]
Exit 0 = every check passed.
"""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
FIX = os.path.join(HERE, "fixtures", "amigo")
AMIGO_SRC = os.path.join(ROOT, "benchmarks/systemsBiology/biopredynbench-main/source")

# bench id, point, reference integrator settings (rtol, atol, maxsteps), columns
# (None = all), FD steps. The reference tolerances are the tightest at which
# the point still integrates: B5's model fails below atol 1e-7 at some points,
# B1's box points do not converge at all under tightening (hence a good point).
CASES = {
    "B5": dict(bench=7, point="camp_best", ref=("1e-9", "1e-7", None), cols=None, refjac=True),
    "B3": dict(bench=5, point="matlab_best", ref=("1e-10", "1e-10", "100000"), cols=None, refjac=True),
    # B1: one Jacobian at its reference tolerance costs ~3 min, so B1 is checked at
    # its own tolerances only (the method itself is checked on B5 and B3).
    "B1": dict(bench=3, point="sacess_best", ref=("1e-8", "1e-10", "100000"), cols="B1_columns.txt", refjac=False),
}
STEPS = (1e-4, 1e-3)
TOL_SELF = 1e-2          # the two FD steps agree within this: the column is resolved
TOL_MED_REF = 1e-2
TOL_COS_REF = 0.9999
TOL_COS_BENCH = 0.99
TOL_MED_BENCH = 5e-2

# The probe is linked like the CORE binary (libAMIGObench.so declares only libc).
OPENBLAS = "/opt/cesga/2020/gentoo/22072020/usr/lib64/libopenblas.so.0"

failures = []


def check(ok, msg):
    print(("PASS " if ok else "FAIL ") + msg)
    if not ok:
        failures.append(msg)
    return ok


def run(cmd, env=None, cwd=ROOT, timeout=3600):
    r = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        raise RuntimeError("%s -> rc %d\n%s%s" % (" ".join(cmd), r.returncode, r.stdout[-2000:], r.stderr[-2000:]))
    return r.stdout


def build_probe(work):
    exe = os.path.join(work, "amigo_jac_probe")
    blas = os.environ.get("HPCOPT_BLAS_LIB", OPENBLAS if os.path.exists(OPENBLAS) else "-lopenblas")
    inc = ["-I" + os.path.join(AMIGO_SRC, d) for d in
           ("lib/libAMIGO/include/include_amigo", "lib/libAMIGO/include/include_cvodes", "include",
            "benchmarks/systemsBiology")]
    lib = os.path.join(AMIGO_SRC, "lib")
    run(["gcc", "-O2", "-o", exe, os.path.join(HERE, "amigo_jac_probe.c")] + inc +
        ["-no-pie", "-rdynamic", "-Wl,--whole-archive", lib + "/hdf5-1.8.12/lib/libhdf5.a",
         lib + "/gsl-1.14/lib/libgsl.a", lib + "/gsl-1.14/lib/libgslcblas.a", "-Wl,--no-whole-archive",
         blas, "-lz", "-lm", "-ldl", "-lpthread"])
    return exe


def layout(d):
    exps = []
    for line in open(os.path.join(d, "layout.txt")):
        t = line.split()
        if t[0] == "DIM":
            dim, m = int(t[1]), int(t[3])
        elif t[0] == "EXP":
            exps.append(dict(zip(t[0::2], t[1::2])))
    return dim, m, exps


def probe(exe, so, bench, points, out, mode, extra=(), env_extra=None):
    os.makedirs(out, exist_ok=True)
    env = dict(os.environ)
    env["OPENBLAS_NUM_THREADS"] = "1"
    for k in ("AMIGO_RTOL", "AMIGO_ATOL", "AMIGO_MAXSTEPS", "AMIGO_MAXERRFAILS"):
        env.pop(k, None)
    env.update(env_extra or {})
    return run([exe, so, str(bench), points, out, mode] + list(extra), env=env)


def ref_env(ref):
    rt, at, ms = ref
    e = {"AMIGO_RTOL": rt, "AMIGO_ATOL": at}
    if ms:
        e["AMIGO_MAXSTEPS"] = ms
    return e


def point_file(work, prob, name):
    src = os.path.join(FIX, "points_%s.txt" % prob)
    for line in open(src):
        if line.split()[0] == name:
            p = os.path.join(work, "pt_%s_%s.txt" % (prob, name))
            open(p, "w").write(line)
            return p
    raise KeyError("%s has no point %s" % (src, name))


def case(exe, so, work, prob, c):
    print("--- %s at %s" % (prob, c["point"]))
    pts = point_file(work, prob, c["point"])
    d = os.path.join(work, prob)
    probe(exe, so, c["bench"], pts, d + "_bench", "eval")
    dim, m, _ = layout(d + "_bench")
    # A Jacobian that is already unusable at the benchmark's own tolerances fails
    # the case here: the reference below would only add time (the library before
    # 2026-10-22 takes hours over B3's sensitivities at rtol 1e-10).
    Jb = np.fromfile(os.path.join(d + "_bench", c["point"] + ".J.bin"), "<f8")
    nonfinite = int(np.sum(~np.isfinite(Jb)))
    if nonfinite or not np.any(Jb):
        check(nonfinite == 0, "%s, benchmark tolerance: J finite (%d non-finite of %d)" % (prob, nonfinite, Jb.size))
        check(bool(np.any(Jb)), "%s, benchmark tolerance: the sensitivity solve produced a Jacobian "
                                "(not identically zero)" % prob)
        return
    if c["cols"]:
        cols = [int(v) for v in open(os.path.join(FIX, c["cols"])).read().split()]
    else:
        cols = list(range(dim))
    cfile = os.path.join(work, "cols_%s.txt" % prob)
    open(cfile, "w").write(" ".join(map(str, cols)) + "\n")
    env = ref_env(c["ref"])
    if c["refjac"]:
        probe(exe, so, c["bench"], pts, d + "_ref", "eval", env_extra=env)
    F = []
    for h in STEPS:
        probe(exe, so, c["bench"], pts, d + "_fd%g" % h, "fd", [cfile, repr(h)], env_extra=env)
        F.append(np.fromfile(os.path.join(d + "_fd%g" % h, c["point"] + ".fd.bin"), "<f8").reshape((m, -1), order="F"))

    def J_R(tag):
        J = np.fromfile(os.path.join(d + tag, c["point"] + ".J.bin"), "<f8").reshape((m, dim), order="F")
        R = np.fromfile(os.path.join(d + tag, c["point"] + ".R.bin"), "<f8")
        return J, R

    keep = []
    for k, j in enumerate(cols):
        b, b2 = F[0][:, k], F[1][:, k]
        nb = np.linalg.norm(b)
        if nb > 0 and np.all(np.isfinite(b)) and np.all(np.isfinite(b2)) and np.linalg.norm(b - b2) / nb <= TOL_SELF:
            keep.append(k)
    check(len(keep) >= max(5, len(cols) // 4),
          "%s: the reference differences resolve %d of %d columns" % (prob, len(keep), len(cols)))
    for tag, label in ((("_ref", "reference tolerance"),) if c["refjac"] else ()) + (("_bench", "benchmark tolerance"),):
        J, R = J_R(tag)
        finite = np.all(np.isfinite(J))
        check(finite, "%s, %s: J finite (%d non-finite of %d)" % (prob, label, int(np.sum(~np.isfinite(J))), J.size))
        check(np.any(J != 0), "%s, %s: the sensitivity solve produced a Jacobian (not identically zero)" % (prob, label))
        if not finite or not keep:
            continue
        Jc = J[:, [cols[k] for k in keep]]
        Fc = F[0][:, keep]
        err = np.linalg.norm(Jc - Fc, axis=0) / np.linalg.norm(Fc, axis=0)
        gJ, gF = 2 * Jc.T @ R, 2 * Fc.T @ R
        cos = float(gJ @ gF / (np.linalg.norm(gJ) * np.linalg.norm(gF))) if np.any(gJ) and np.any(gF) else 0.0
        msg = "%s, %s: column error median %.2e max %.2e, gradient cosine %.6f" % (
            prob, label, float(np.median(err)), float(err.max()), cos)
        if tag == "_ref":
            check(np.median(err) <= TOL_MED_REF and cos >= TOL_COS_REF, msg)
        else:
            check(np.median(err) <= TOL_MED_BENCH and cos >= TOL_COS_BENCH, msg)


def cost_lock(exe, so, work):
    print("--- the objective: costs at fixed points against the deployed library's")
    want = {}
    for line in open(os.path.join(FIX, "cost_reference.txt")):
        t = line.split()
        if t and not t[0].startswith("#"):
            want[(t[0], t[1])] = (int(t[2]), t[3])
    probs = sorted({p for p, _ in want})
    for prob in probs:
        bench = [b for (p, _), (b, _) in want.items() if p == prob][0]
        out = probe(exe, so, bench, os.path.join(FIX, "points_%s.txt" % prob), os.path.join(work, "cost_" + prob), "cost")
        got = {t[1]: t[2] for t in (l.split() for l in out.splitlines()) if t and t[0] == "COST"}
        for (p, name), (_, v) in sorted(want.items()):
            if p == prob:
                check(got.get(name) == v, "%s %s: cost %s (deployed library: %s)" % (prob, name, got.get(name), v))


def maxerrfails(exe, so, work):
    print("--- AMIGO_MAXERRFAILS reaches the integrator")
    d = os.path.join(work, "env")
    probe(exe, so, 7, os.path.join(FIX, "points_B5.txt"), d, "layout", env_extra={"AMIGO_MAXERRFAILS": "7"})
    _, _, exps = layout(d)
    vals = sorted({e["MAXERRFAILS"] for e in exps})
    check(vals == ["7"], "B5 with AMIGO_MAXERRFAILS=7: max_error_test_fails %s" % ",".join(vals))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--so", help="the libAMIGObench.so to test (default: built from this checkout)")
    ap.add_argument("--cases", default="B5,B3,B1")
    ap.add_argument("--no-cost-lock", action="store_true")
    ap.add_argument("--keep", help="keep the work files in this directory")
    a = ap.parse_args()
    work = a.keep or tempfile.mkdtemp(prefix="amigo_sens_", dir=os.environ.get("TMPDIR"))
    os.makedirs(work, exist_ok=True)
    try:
        so = a.so
        if not so:
            print(run(["bash", os.path.join(ROOT, "tools/build_amigo_so.sh"), os.path.join(work, "so")]).strip())
            so = os.path.join(work, "so", "libAMIGObench.so")
        print("library under test:", so)
        exe = build_probe(work)
        maxerrfails(exe, so, work)
        if not a.no_cost_lock:
            cost_lock(exe, so, work)
        for prob in [p for p in a.cases.split(",") if p]:
            case(exe, so, work, prob, CASES[prob])
    finally:
        if not a.keep:
            shutil.rmtree(work, ignore_errors=True)
    print("=== amigo sensitivities:", "ALL PASSED" if not failures else "%d FAILURE(S)" % len(failures), "===")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
