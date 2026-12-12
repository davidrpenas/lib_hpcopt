#!/usr/bin/env python3
"""validation/test_amigo_time_guard.py -- block 3t: an AMIGO evaluation does not outlive <maxtime>.

    test_amigo_time_guard.py lib --so LIB [--keep DIR]        (gcc; no CORE binary)
    test_amigo_time_guard.py run OUTDIR BINARY [BINARY ...]   (the CORE binary's environment,
                                                               HPCOPT_AMIGO_SO = the library under test)
    test_amigo_time_guard.py check OUTDIR                      (the gate python)

One AMIGO evaluation is one CVODES solve per experiment, and on BioPreDyn B4 a solve can run for
minutes: the step size collapses (to ~1e-322 at a fixed t in a state solve, which then takes the 1e6
steps of ivp_maxnumsteps, ~50 s, before it fails; to ~1e-12 in a forward-sensitivity solve, whose steps
cost about ten times as much) and nothing outside the solve could end it, so the run went past its
<maxtime> and its queue limit (internal note 2026-10-22-amigo-time-bound). The library now asks the
host's "is the run's time up?" (amigo_set_time_guard) as a solve starts and every 64 calls of the
right-hand side, and ends the solve as a failed one on a yes; the CORE binary answers from <maxtime>
(ls_budget_deadline_passed) and reports such an evaluation not evaluable.

lib    builds validation/amigo_time_guard_probe.c against LIB and checks, with guards of the probe's own:
         1. LIB exports amigo_set_time_guard;
         2. a guard that never says yes changes nothing: the cost, the residuals and the Jacobian at
            fixed points of B2, B4, B5, nfkb, 3step and circadian, byte for byte against no guard at all,
            and the costs against fixtures/amigo/cost_reference.txt (the deployed library's bits);
         3. a guard that says yes from the start: the cost DBL_MAX, every residual DBL_MAX, the
            Jacobian zero, every solve counted failed, at once;
         4. a guard that says yes 1 s after the call began, on fixtures/amigo/points_B4_slow.txt:
            state_collapse, whose state solve collapses at t = 2.47 and runs to the step limit (~50 s),
            and sens_slow, whose sensitivity solve takes ~43 s where its state solve takes 0.5 s: each
            solve in progress at 1 s is stopped there (returns within 1.6 s), not evaluable, and
            sens_slow's residuals, which end before 1 s, are untouched;
         5. through the CORE binary's own evaluator (evalSBAMIGO_wrapper of benchmark_amigo_dl.c,
            compiled into validation/amigo_dl_eval_probe.c with ls_budget.c): a gradient at B4's guess
            is the cost, the residuals and a gradient, and a Jacobian alone (NL2SOL's) is handed on;
            at res_fail, whose state solve fails in 4 ms, a gradient makes no sensitivity solve after
            it (that solve ground for ~6 min); a gradient at sens_slow with a 1-s <maxtime> armed is
            cut at 1 s and reported not evaluable as a whole, and stderr says so.
run    derives from inputs/AMIGO/TEMPLATE_B4_SACESS.xml a ScatterSearch run without local search,
       <maxtime> 4 s, whose two <point>s are B4's geometric mean (evaluable, ~2 ms) and state_collapse,
       and runs it with the first sequential build among the BINARYs, HPCOPT_ANYTIME_ALL=1, in a working
       directory of its own; OUTDIR/{input.xml, stdout, stderr, rc, wall, run/, cwd/}, or OUTDIR/SKIP.
check  rc 0, no ERROR line; the run ended within 6 s of its <maxtime> (it took ~55 s while the
       collapsing solve could not be stopped); stderr says an evaluation was stopped at <maxtime>; the
       anytime record passes validation/check_anytime.py and holds no row after <maxtime>; the best
       value is the geometric mean's.

Exit 0 when every check passes (or there is nothing to run), 1 otherwise.
"""
import argparse
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
FIX = os.path.join(HERE, "fixtures", "amigo")
AMIGO_SRC = os.path.join(ROOT, "benchmarks/systemsBiology/biopredynbench-main/source")
OPENBLAS = "/opt/cesga/2020/gentoo/22072020/usr/lib64/libopenblas.so.0"
DBL_MAX = sys.float_info.max

# fixed points for the "never" check: (problem, bench id, point, also the Jacobian)
NEVER_POINTS = (("B4", 6, "guess", True), ("B4", 6, "geo", True), ("B2", 4, "guess", True),
                ("B5", 7, "camp_best", True), ("nfkb", 2, "guess", True), ("3step", 1, "guess", True),
                ("circadian", 0, "geo", True))
AFTER = 1.0          # the "after" guard's yes, s after the call began
SLACK = 0.6          # how long past the yes a solve may take to stop (one check per 64 RHS calls)
E2E_MAXTIME = 4
E2E_OVER = 6.0       # the run must end within this many s of its <maxtime>
TEMPLATE = os.path.join("inputs", "AMIGO", "TEMPLATE_B4_SACESS.xml")

FAILS = []


def ok(cond, what):
    print("%-4s: %s" % ("ok" if cond else "FAIL", what))
    if not cond:
        FAILS.append(what)
    return cond


def note(what):
    print("      " + what)


def points_line(prob, name, fname=None):
    src = os.path.join(FIX, fname or ("points_%s.txt" % prob))
    for line in open(src):
        if line.split() and line.split()[0] == name:
            return line
    raise KeyError("%s has no point %s" % (src, name))


# ---------------------------------------------------------------------------
# lib
# ---------------------------------------------------------------------------

def build_probe(work):
    exe = os.path.join(work, "amigo_time_guard_probe")
    blas = os.environ.get("HPCOPT_BLAS_LIB", OPENBLAS if os.path.exists(OPENBLAS) else "-lopenblas")
    inc = ["-I" + os.path.join(AMIGO_SRC, d) for d in
           ("lib/libAMIGO/include/include_amigo", "lib/libAMIGO/include/include_cvodes", "include",
            "benchmarks/systemsBiology")]
    lib = os.path.join(AMIGO_SRC, "lib")
    cmd = (["gcc", "-O2", "-o", exe, os.path.join(HERE, "amigo_time_guard_probe.c")] + inc +
           ["-no-pie", "-rdynamic", "-Wl,--whole-archive", lib + "/hdf5-1.8.12/lib/libhdf5.a",
            lib + "/gsl-1.14/lib/libgsl.a", lib + "/gsl-1.14/lib/libgslcblas.a", "-Wl,--no-whole-archive",
            blas, "-lz", "-lm", "-ldl", "-lpthread"])
    r = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError("probe build failed:\n" + r.stderr[-3000:])
    return exe


def probe(exe, so, bench, line, out, mode, guard, timeout=300):
    """Runs the probe on one point; returns (parsed fields of its COST/EVAL line or None, stdout)."""
    os.makedirs(out, exist_ok=True)
    pts = os.path.join(out, "%s.pt" % line.split()[0])
    open(pts, "w").write(line)
    env = dict(os.environ)
    env["OPENBLAS_NUM_THREADS"] = "1"
    for k in ("AMIGO_RTOL", "AMIGO_ATOL", "AMIGO_MAXSTEPS", "AMIGO_MAXERRFAILS"):
        env.pop(k, None)
    t0 = time.time()
    try:
        r = subprocess.run([exe, so, str(bench), pts, out, mode, guard], cwd=ROOT, env=env,
                           capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return None, "did not return within %d s" % timeout
    if r.returncode != 0:
        return None, "rc %d: %s" % (r.returncode, (r.stdout + r.stderr)[-500:])
    for l in r.stdout.splitlines():
        t = l.split()
        if t and t[0] in ("COST", "EVAL"):
            d = {"name": t[1]}
            if t[0] == "COST":
                d["cost"] = t[2]
                rest = t[3:]
            else:
                rest = t[2:]
            for k, v in zip(rest[0::2], rest[1::2]):
                d[k] = v
            d["wall"] = time.time() - t0
            d["nohook"] = "NOHOOK" in r.stdout
            return d, r.stdout
    return None, r.stdout[-500:]


def same_bytes(a, b):
    return os.path.exists(a) and os.path.exists(b) and open(a, "rb").read() == open(b, "rb").read()


def build_dl_probe(work):
    """validation/amigo_dl_eval_probe.c with the CORE binary's AMIGO evaluator and time guards compiled in."""
    exe = os.path.join(work, "amigo_dl_eval_probe")
    blas = os.environ.get("HPCOPT_BLAS_LIB", OPENBLAS if os.path.exists(OPENBLAS) else "-lopenblas")
    inc = ["-I" + os.path.join(ROOT, d) for d in
           ("include", "include/method_module", "include/method_module/eSS", "include/input",
            "include/structure_data", "include/output", "include/error", "include/method_module_fortran",
            "benchmarks/bbob", "benchmarks/systemsBiology", "benchmarks/customized")]
    lib = os.path.join(AMIGO_SRC, "lib")
    cmd = (["gcc", "-O2", "-o", exe, os.path.join(HERE, "amigo_dl_eval_probe.c"),
            os.path.join(ROOT, "src/method_module/benchmark_amigo_dl.c"),
            os.path.join(ROOT, "src/method_module/ls_budget.c")] + inc +
           ["-no-pie", "-rdynamic", "-Wl,--whole-archive", lib + "/hdf5-1.8.12/lib/libhdf5.a",
            lib + "/gsl-1.14/lib/libgsl.a", lib + "/gsl-1.14/lib/libgslcblas.a", "-Wl,--no-whole-archive",
            blas, "-lz", "-lm", "-ldl", "-lpthread"])
    r = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError("amigo_dl_eval_probe build failed:\n" + r.stderr[-3000:])
    return exe


def dl_eval(exe, so, bench, line, work, mode, maxtime=None, timeout=300):
    """One point through evalSBAMIGO_wrapper: (fields of its DLEVAL line, or None, and a note)."""
    pts = os.path.join(work, "dl_%s.pt" % line.split()[0])
    open(pts, "w").write(line)
    env = dict(os.environ)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env.pop("HPCOPT_AMIGO_SO", None)        # amigo_dl_open would load that one instead of `so`
    cmd = [exe, so, str(bench), pts, mode] + ([repr(maxtime)] if maxtime else [])
    try:
        r = subprocess.run(cmd, cwd=ROOT, env=env, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return None, "did not return within %d s" % timeout
    if r.returncode != 0:
        return None, "rc %d: %s" % (r.returncode, (r.stdout + r.stderr)[-500:])
    for l in r.stdout.splitlines():
        t = l.split()
        if t and t[0] == "DLEVAL":
            rb, rs = t[5].split("/")
            return {"value": float(t[3]), "R_bad": int(rb), "R_size": int(rs), "J": int(t[7]), "g": int(t[9]),
                    "seconds": float(t[11]), "stderr": r.stderr}, ""
    return None, r.stdout[-500:]


def do_lib(so, work):
    exe = build_probe(work)
    print("library under test: %s (md5 %s)" % (so, hashlib.md5(open(so, "rb").read()).hexdigest()))

    print("--- 1. the entry point")
    r = subprocess.run([exe, so, "6", "/dev/null", work, "hook", "none"], cwd=ROOT, capture_output=True, text=True)
    ok(r.stdout.strip() == "HOOK 1", "the library exports amigo_set_time_guard (%s)" % r.stdout.strip())

    print("--- 2. a guard that never says yes changes nothing")
    want = {}
    for l in open(os.path.join(FIX, "cost_reference.txt")):
        t = l.split()
        if t and not t[0].startswith("#"):
            want[(t[0], t[1])] = t[3]
    for prob, bench, name, jac in NEVER_POINTS:
        line = points_line(prob, name)
        got = {}
        for g in ("none", "never"):
            d, txt = probe(exe, so, bench, line, os.path.join(work, "c_" + g), "cost", g)
            got[g] = d
            if d is None:
                ok(False, "%s %s, guard %s: the cost probe failed (%s)" % (prob, name, g, txt))
        if got["none"] and got["never"]:
            ref = want.get((prob, name))
            ok(got["never"]["cost"] == got["none"]["cost"] and (ref is None or got["none"]["cost"] == ref),
               "%s %s: the cost with a guard that never says yes, %s, is the cost with none, %s%s" % (
                   prob, name, got["never"]["cost"], got["none"]["cost"],
                   "" if ref is None else " (deployed library: %s)" % ref))
            ok(int(got["never"]["asked"]) > 0 and got["never"]["yes"] == "0",
               "%s %s: and the guard was asked (%s times)" % (prob, name, got["never"]["asked"]))
        if jac:
            ev = {}
            for g in ("none", "never"):
                d, txt = probe(exe, so, bench, line, os.path.join(work, "e_" + g), "eval", g)
                ev[g] = d
                if d is None:
                    ok(False, "%s %s, guard %s: the eval probe failed (%s)" % (prob, name, g, txt))
            if ev["none"] and ev["never"]:
                ok(same_bytes(os.path.join(work, "e_none", name + ".R.bin"), os.path.join(work, "e_never", name + ".R.bin"))
                   and same_bytes(os.path.join(work, "e_none", name + ".J.bin"), os.path.join(work, "e_never", name + ".J.bin")),
                   "%s %s: the residuals and the Jacobian, byte for byte the same (guard asked %s + %s times)" % (
                       prob, name, ev["never"]["R_asked"], ev["never"]["J_asked"]))

    print("--- 3. a guard that says yes from the start")
    for prob, bench, name in (("B4", 6, "geo"), ("B2", 4, "guess")):
        line = points_line(prob, name)
        d, txt = probe(exe, so, bench, line, os.path.join(work, "c_always"), "cost", "always")
        if ok(d is not None, "%s %s: the cost probe ran (%s)" % (prob, name, "" if d else txt)):
            c = float(d["cost"])
            ok(c >= DBL_MAX and float(d["seconds"]) < 0.5 and d["yes"] == "1",
               "%s %s: the cost is not evaluable (%s) and comes back at once (%s s)" % (prob, name, d["cost"], d["seconds"]))
        d, txt = probe(exe, so, bench, line, os.path.join(work, "e_always"), "eval", "always")
        if ok(d is not None, "%s %s: the eval probe ran (%s)" % (prob, name, "" if d else txt)):
            ok(d["R_failed"] == "1" and int(d["R_bad"]) > 0 and d["J_failed"] == "1" and d["J_nonzero"] == "0"
               and d["J_nonfinite"] == "0" and float(d["R_seconds"]) < 0.5 and float(d["J_seconds"]) < 0.5,
               "%s %s: the residuals are DBL_MAX (%s), the Jacobian zero, both solves failed, at once (%s s, %s s)" % (
                   prob, name, d["R_bad"], d["R_seconds"], d["J_seconds"]))

    print("--- 4. a guard that says yes %.0f s after the call began, on two B4 points that take ~50 s" % AFTER)
    guard = "after:%g" % AFTER
    line = points_line("B4", "state_collapse", "points_B4_slow.txt")
    d, txt = probe(exe, so, 6, line, os.path.join(work, "c_after"), "cost", guard, timeout=150)
    if ok(d is not None, "state_collapse: the cost probe ran (%s)" % ("" if d else txt)):
        s = float(d["seconds"])
        ok(d["yes"] == "1" and AFTER <= s <= AFTER + SLACK and float(d["cost"]) >= DBL_MAX,
           "state_collapse: the state solve in progress at %g s is stopped there (%.3f s) and the cost is not "
           "evaluable (%s)%s" % (AFTER, s, d["cost"], " -- NO GUARD IN THIS LIBRARY" if d["nohook"] else ""))
    line = points_line("B4", "sens_slow", "points_B4_slow.txt")
    d, txt = probe(exe, so, 6, line, os.path.join(work, "e_after"), "eval", guard, timeout=150)
    if ok(d is not None, "sens_slow: the eval probe ran (%s)" % ("" if d else txt)):
        s = float(d["J_seconds"])
        ok(d["R_yes"] == "0" and d["R_failed"] == "0" and d["R_bad"] == "0" and float(d["R_seconds"]) < AFTER,
           "sens_slow: its residuals end before the yes and are untouched (%s s)" % d["R_seconds"])
        ok(d["J_yes"] == "1" and AFTER <= s <= AFTER + SLACK and d["J_failed"] == "1" and d["J_nonzero"] == "0",
           "sens_slow: the sensitivity solve in progress at %g s is stopped there (%.3f s), the Jacobian zero%s" % (
               AFTER, s, " -- NO GUARD IN THIS LIBRARY" if d["nohook"] else ""))

    print("--- 5. the CORE binary's evaluator (evalSBAMIGO_wrapper, benchmark_amigo_dl.c)")
    dl = build_dl_probe(work)
    m = None
    d, txt = dl_eval(dl, so, 6, points_line("B4", "guess"), work, "grad")
    if ok(d is not None, "B4 guess, a gradient: the evaluator ran (%s)" % ("" if d else txt)):
        m = d["R_size"]
        ok(d["R_bad"] == 0 and d["g"] == 117 and d["J"] == -1 and d["value"] < DBL_MAX,
           "B4 guess, a gradient: the cost (%r), the residuals and a gradient of 117, no Jacobian handed on" % d["value"])
    d, txt = dl_eval(dl, so, 6, points_line("B4", "guess"), work, "jac")
    if ok(d is not None, "B4 guess, a Jacobian alone (NL2SOL's calcj_): the evaluator ran (%s)" % ("" if d else txt)):
        ok(m is not None and d["J"] == m * 117 and d["R_size"] == -1,
           "B4 guess, a Jacobian alone: the Jacobian is handed on (%d entries)" % d["J"])
    d, txt = dl_eval(dl, so, 6, points_line("B4", "res_fail", "points_B4_slow.txt"), work, "grad", timeout=60)
    if ok(d is not None, "res_fail, a gradient: the evaluator returned (%s)" % ("" if d else txt)):
        ok(d["value"] >= DBL_MAX and d["g"] == -1 and d["J"] == -1 and d["seconds"] < 2.0,
           "res_fail, a gradient: the state solve fails (cost %r) and no sensitivity solve is made after it "
           "(%.3f s; it ground for ~6 min)" % (d["value"], d["seconds"]))
    line = points_line("B4", "sens_slow", "points_B4_slow.txt")
    d, txt = dl_eval(dl, so, 6, line, work, "grad", maxtime=AFTER, timeout=150)
    if ok(d is not None, "sens_slow, a gradient, <maxtime> %g s: the evaluator returned (%s)" % (AFTER, "" if d else txt)):
        ok(d["value"] >= DBL_MAX and d["R_bad"] == d["R_size"] and d["R_size"] > 0 and d["J"] == -1 and d["g"] == -1
           and AFTER <= d["seconds"] <= AFTER + SLACK,
           "sens_slow, a gradient cut by the deadline at %g s (%.3f s): not evaluable as a whole -- cost %r, every "
           "residual DBL_MAX (%d of %d), no Jacobian, no gradient" % (AFTER, d["seconds"], d["value"], d["R_bad"], d["R_size"]))
        ok("[amigo_dl] <maxtime> reached during an AMIGO evaluation" in d["stderr"],
           "sens_slow: and the evaluator says so on stderr")


# ---------------------------------------------------------------------------
# run (the binary's environment)
# ---------------------------------------------------------------------------

def derive_input():
    with open(os.path.join(ROOT, TEMPLATE)) as f:
        s = f.read()
    geo = points_line("B4", "geo").split()[1:]
    slow = points_line("B4", "state_collapse", "points_B4_slow.txt").split()[1:]
    edits = (
        (r'<method name="[^"]*">', '<method name="ScatterSearch">'),
        (r"<output>[^<]*</output>",
         "<output> 0 </output>\n        <hdf5_output> 1 </hdf5_output>\n        <seed> 20261022 </seed>"),
        (r"<local_search>[^<]*</local_search>", "<local_search> 0 </local_search>"),
        (r"<maxtime>[^<]*</maxtime>", "<maxtime> %d </maxtime>" % E2E_MAXTIME),
        (r"<vtr>[^<]*</vtr>", "<vtr> -1e100 </vtr>"),
        (r"</ub>", "</ub>\n        <point> %s </point>\n        <point> %s </point>" % (",".join(geo), ",".join(slow))),
    )
    for rx, new in edits:
        s, n = re.subn(rx, lambda _m, new=new: new, s)
        if n != 1:
            raise RuntimeError("%s: %r matched %d time(s), expected once" % (TEMPLATE, rx, n))
    return s


def do_run(outdir, binaries):
    from test_log_search_anytime import pick_sequential
    os.chdir(ROOT)
    os.makedirs(outdir, exist_ok=True)
    b = pick_sequential([os.path.abspath(x) for x in binaries])
    if b is None:
        open(os.path.join(outdir, "SKIP"), "w").write("no sequential build among %s\n" % binaries)
        print("SKIP: no sequential CORE binary among %s (give HPCOPT_SEQ_BIN)" % " ".join(binaries))
        return 0
    so = os.environ.get("HPCOPT_AMIGO_SO", "")
    open(os.path.join(outdir, "BINARY"), "w").write("%s %s\nHPCOPT_AMIGO_SO=%s\n" % (
        b, hashlib.md5(open(b, "rb").read()).hexdigest(), so))
    cwd = os.path.join(outdir, "cwd")
    os.makedirs(cwd)
    for link in ("lib", "benchmarks"):
        os.symlink(os.path.join(ROOT, link), os.path.join(cwd, link))
    inp = os.path.join(outdir, "input.xml")
    open(inp, "w").write(derive_input())
    env = dict(os.environ)
    for k in ("HPCOPT_SHADE_NP0", "HPCOPT_HDF5", "HPCOPT_JSON", "LSBUDGET_GLOBAL"):
        env.pop(k, None)
    env.update({"HPCOPT_ANYTIME_ALL": "1", "OMP_NUM_THREADS": "1"})
    t0 = time.time()
    with open(os.path.join(outdir, "stdout"), "wb") as out, open(os.path.join(outdir, "stderr"), "wb") as err:
        p = subprocess.Popen([b, inp, os.path.join(outdir, "run")], cwd=cwd, env=env, stdin=subprocess.DEVNULL,
                             stdout=out, stderr=err)
        try:
            rc = p.wait(timeout=E2E_MAXTIME + 300)
        except subprocess.TimeoutExpired:
            p.kill()
            rc = 124
            p.wait()
    wall = time.time() - t0
    open(os.path.join(outdir, "rc"), "w").write("%d\n" % rc)
    open(os.path.join(outdir, "wall"), "w").write("%.3f\n" % wall)
    print("      %s: rc %d after %.1f s (<maxtime> %d s; HPCOPT_AMIGO_SO=%s)" % (b, rc, wall, E2E_MAXTIME, so or "unset"))
    return 0


# ---------------------------------------------------------------------------
# check (the gate python)
# ---------------------------------------------------------------------------

def do_check(outdir):
    if os.path.exists(os.path.join(outdir, "SKIP")):
        print("SKIP: " + open(os.path.join(outdir, "SKIP")).read().strip())
        return
    import h5py
    rc = int(open(os.path.join(outdir, "rc")).read())
    wall = float(open(os.path.join(outdir, "wall")).read())
    err = open(os.path.join(outdir, "stderr"), errors="replace").read()
    ok(rc == 0, "the run ends with rc 0 (%d)" % rc)
    ok(not re.search(r"^\s*\*?\s*ERROR", err, re.M), "no ERROR line on stderr")
    ok(wall <= E2E_MAXTIME + E2E_OVER,
       "the run ends within %.0f s of its <maxtime> of %d s: %.1f s (the collapsing state solve takes ~50 s)"
       % (E2E_OVER, E2E_MAXTIME, wall))
    ok("[amigo_dl] <maxtime> reached during an AMIGO evaluation" in err,
       "stderr says an evaluation in progress at <maxtime> was stopped")
    run = os.path.join(outdir, "run")
    r = subprocess.run([sys.executable, os.path.join(HERE, "check_anytime.py"), run], capture_output=True, text=True)
    ok(r.returncode == 0, "validation/check_anytime.py passes on the run (%s)" % (r.stdout.strip().splitlines() or [""])[-1])
    with h5py.File(os.path.join(run, "results.h5"), "r") as f:
        a = f["worker_0"]["anytime"]
        t = [x.item() for x in a["time"][()]]
        fx = [x.item() for x in a["fx"][()]]
        best = float(f["global"]["fx"][()])
    ok(len(t) > 0 and max(t) <= E2E_MAXTIME, "the anytime record holds rows (%d) and none after <maxtime> (last %.3f s)"
       % (len(t), max(t) if t else -1))
    geo = None
    for l in open(os.path.join(FIX, "cost_reference.txt")):
        s = l.split()
        if len(s) == 4 and s[0] == "B4" and s[1] == "geo":
            geo = float(s[3])
    ok(geo is not None and fx and min(fx) == geo and best == geo,
       "the best value is the geometric mean's, %r (record %r, /global %r)" % (geo, min(fx) if fx else None, best))


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("lib")
    a.add_argument("--so", required=True)
    a.add_argument("--keep")
    a = sub.add_parser("run")
    a.add_argument("outdir")
    a.add_argument("binaries", nargs="+")
    a = sub.add_parser("check")
    a.add_argument("outdir")
    args = ap.parse_args()
    if args.cmd == "lib":
        work = args.keep or tempfile.mkdtemp(prefix="amigo_tg_", dir=os.environ.get("TMPDIR"))
        os.makedirs(work, exist_ok=True)
        try:
            do_lib(os.path.abspath(args.so), work)
        finally:
            if not args.keep:
                shutil.rmtree(work, ignore_errors=True)
    elif args.cmd == "run":
        return do_run(os.path.abspath(args.outdir), args.binaries)
    else:
        do_check(os.path.abspath(args.outdir))
    print("=== amigo time guard (%s): %s ===" % (args.cmd, "ALL PASSED" if not FAILS else "%d FAILURE(S)" % len(FAILS)))
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
