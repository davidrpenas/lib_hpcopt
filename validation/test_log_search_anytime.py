#!/usr/bin/env python3
"""validation/test_log_search_anytime.py -- block 1la: the log variant and the anytime record, together.

    test_log_search_anytime.py run   OUTDIR BINARY [BINARY ...]     (the binary's environment)
    test_log_search_anytime.py check OUTDIR                          (the gate python: h5py)

The 2026-10-20 campaign runs eSS and eLSHADE+ in both search spaces -- <log_search> 0 and 1, from
feat/log-search -- and credits every run with what its anytime record (feat/anytime-trace) says it had
found by its <maxtime>. Each branch tests its own feature; this block holds the two to each other on
the campaign's own kind of run: AMIGO B2 (116 parameters, all drawn in log), the shipped template,
time-bounded, HPCOPT_CHECK_BOX=1. Four runs side by side, seed 20260901 (the campaign's first):

  ess_log       ScatterSearch + dhc, <log_search> 1
  ess_normal    the same with <log_search> 0
  shade_log     shade on the roulette <local_solvers> dhc, nl2sol.dn2gb (an empty <solver>),
                <log_search> 1, HPCOPT_SHADE_NP0=100
  shade_normal  the same with <log_search> 0

run    takes the first sequential build among the BINARYs (input_harness.detect_build: ScatterSearch and
       shade run only there), derives the four inputs from inputs/AMIGO/TEMPLATE_B2_SACESS.xml the way
       the campaign's runner does (<maxtime> 120 s, LA_MAXTIME overrides it), and runs them at once, each
       in a working directory of its own with links to lib/ and benchmarks/, with HPCOPT_ANYTIME_ALL=1
       (every counted evaluation in anytime_all_id0.csv). It leaves OUTDIR/<case>/{input.xml, stdout,
       stderr, rc, cwd/, run/} and OUTDIR/BINARY; with no sequential build, OUTDIR/SKIP.
check  every run: rc 0 and no ERROR line on stderr (the box checker's included); nothing written into
       its working directory; the line '* LOG SEARCH ENABLED: ...' once, word for word, in a log run and
       never in a normal one; 'NP0 = 100 (HPCOPT_SHADE_NP0)' once on stdout and once in logfile_id0 of a
       shade run and never in an eSS one; log_search (1 or 0) and shade_np0 (100 on shade, absent on eSS)
       as root attributes of results.h5 and run keys of results.json; /worker_0/anytime there, not
       empty, and the same rows as workers[0].anytime; validation/check_anytime.py --require-equal on
       the run directory (R1-R7 and, instrumented, I1-I3: the record is exactly the running minimum of
       the evaluations and counts what the method counts); its last fx == /global/fx; every x of
       results.h5 and results.json inside [lb, ub]. Every pair of twins: their first 100 evaluations
       (eSS's diverse set, shade's population of 100) are the same costs in the same order -- both
       spaces draw the same points and the log variant evaluates their natural images -- and so are
       their records over those evaluations.

So it fails if either feature breaks the other: an evaluation of the log variant that misses the hooks
(I2, I3), a record of anything but the cost of the natural point (the twins, R4), an output map that lets
a log coordinate out (x in [lb, ub]), a log-space population that ignores HPCOPT_SHADE_NP0 (the line,
the attribute, the twins' 100 evaluations), or a binary that has only one of the two features. Exit 0
when every check passes or there is nothing to run, 1 otherwise.
"""
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import time
import xml.etree.ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

TEMPLATE = os.path.join("inputs", "AMIGO", "TEMPLATE_B2_SACESS.xml")
SEED = 20260901
NP0 = 100
PAIR = "dhc, nl2sol.dn2gb"
# name: (method, <log_search>, extra environment)
CASES = (
    ("ess_log",      "ScatterSearch", 1, {}),
    ("ess_normal",   "ScatterSearch", 0, {}),
    ("shade_log",    "shade",         1, {"HPCOPT_SHADE_NP0": str(NP0)}),
    ("shade_normal", "shade",         0, {"HPCOPT_SHADE_NP0": str(NP0)}),
)
TWINS = (("ess_log", "ess_normal"), ("shade_log", "shade_normal"))
# the first evaluations both twins make from the same draws: eSS's <ndiverse> 100, shade's population
SHARED_EVALS = 100
LOG_LINE = ("* LOG SEARCH ENABLED: <log_search> 1: %s searches the sampling space (%d variable(s) as "
            "log(x + shift), %d linearly); the objective and every output get natural x")
NP0_LINE = "NP0 = %d (HPCOPT_SHADE_NP0)" % NP0
DBL_MAX = sys.float_info.max

FAILS = []
CHECKS = [0]


def ok(cond, what):
    CHECKS[0] += 1
    print("%-4s: %s" % ("ok" if cond else "FAIL", what))
    if not cond:
        FAILS.append(what)
    return cond


def note(what):
    print("      " + what)


def maxtime():
    return int(os.environ.get("LA_MAXTIME", "120"))


# ---------------------------------------------------------------------------
# run (the binary's environment: no h5py needed)
# ---------------------------------------------------------------------------

def derive_input(method, log_search, tmax):
    """The template with the campaign runner's edits, each made exactly once (a template that moved
    must fail here, not run something else)."""
    with open(os.path.join(ROOT, TEMPLATE)) as f:
        s = f.read()
    solver = ("<solver> dhc </solver>" if method == "ScatterSearch"
              else "<solver></solver>\n            <local_solvers> %s </local_solvers>" % PAIR)
    edits = (
        (r'<method name="[^"]*">', '<method name="%s">' % method),
        (r"<log_scale>[^<]*</log_scale>",
         "<log_scale> 1 </log_scale>\n        <log_search> %d </log_search>" % log_search),
        (r"<output>[^<]*</output>",
         "<detail_output> 1 </detail_output>\n        <hdf5_output> 1 </hdf5_output>\n"
         "        <json_output> 1 </json_output>\n        <seed> %d </seed>" % SEED),
        (r"<maxtime>[^<]*</maxtime>", "<maxtime> %d </maxtime>" % tmax),
        (r"<vtr>[^<]*</vtr>", "<vtr> -1e100 </vtr>"),
        (r"<solver>[^<]*</solver>", solver),
    )
    for rx, new in edits:
        s, n = re.subn(rx, lambda _m, new=new: new, s)
        if n != 1:
            raise RuntimeError("%s: %r matched %d time(s), expected once" % (TEMPLATE, rx, n))
    for must in ("<local_search> 1 </local_search>", "<verbose> 1 </verbose>"):
        if must not in s:
            raise RuntimeError("%s no longer has %s" % (TEMPLATE, must))
    return s


def pick_sequential(binaries):
    import input_harness as H
    for b in binaries:
        if not os.access(b, os.X_OK):
            print("      %s: not an executable, skipped" % b)
            continue
        try:
            build = H.detect_build(b, os.path.join(ROOT, H.PROBE_INPUT))
        except RuntimeError as e:
            print("      %s: %s" % (b, e))
            continue
        print("      %s: %s build" % (b, build))
        if build == "seq":
            return b
    return None


def do_run(outdir, binaries):
    os.chdir(ROOT)          # --dump-config needs lib/misqp on its relative rpath
    os.makedirs(outdir, exist_ok=True)
    b = pick_sequential([os.path.abspath(x) for x in binaries])
    if b is None:
        open(os.path.join(outdir, "SKIP"), "w").write("no sequential build among %s\n" % binaries)
        print("SKIP: no sequential CORE binary among %s (give HPCOPT_SEQ_BIN)" % " ".join(binaries))
        return 0
    with open(b, "rb") as f:
        md5 = hashlib.md5(f.read()).hexdigest()
    open(os.path.join(outdir, "BINARY"), "w").write("%s %s\n" % (b, md5))
    tmax = maxtime()
    procs = []
    t0 = time.time()
    for name, method, ls, extra in CASES:
        d = os.path.join(outdir, name)
        cwd = os.path.join(d, "cwd")
        os.makedirs(cwd)
        for link in ("lib", "benchmarks"):
            os.symlink(os.path.join(ROOT, link), os.path.join(cwd, link))
        inp = os.path.join(d, "input.xml")
        with open(inp, "w") as f:
            f.write(derive_input(method, ls, tmax))
        env = dict(os.environ)
        for k in ("HPCOPT_SHADE_NP0", "HPCOPT_HDF5", "HPCOPT_JSON"):
            env.pop(k, None)
        env.update({"HPCOPT_CHECK_BOX": "1", "HPCOPT_ANYTIME_ALL": "1", "OMP_NUM_THREADS": "1"})
        env.update(extra)
        out = open(os.path.join(d, "stdout"), "wb")
        err = open(os.path.join(d, "stderr"), "wb")
        p = subprocess.Popen([b, inp, os.path.join(d, "run")], cwd=cwd, env=env, stdin=subprocess.DEVNULL,
                             stdout=out, stderr=err)
        procs.append((name, p, out, err))
    print("      %d runs started (%s, <maxtime> %d s, seed %d)" % (len(procs), b, tmax, SEED))
    for name, p, out, err in procs:
        try:
            rc = p.wait(timeout=tmax + 600)
        except subprocess.TimeoutExpired:
            p.kill()
            rc = p.wait()
            rc = 124 if rc == 0 else rc
        out.close()
        err.close()
        open(os.path.join(outdir, name, "rc"), "w").write("%d\n" % rc)
        print("      %s: rc %d after %.0f s" % (name, rc, time.time() - t0))
    return 0


# ---------------------------------------------------------------------------
# check (the gate python)
# ---------------------------------------------------------------------------

def read(path, mode="r"):
    with open(path, mode) as f:
        return f.read()


def box_of(inp):
    prob = ET.parse(inp).getroot().find("problem")
    lb = [float(v) for v in prob.find("lb").text.split(",")]
    ub = [float(v) for v in prob.find("ub").text.split(",")]
    return lb, ub


def outside(vec, lb, ub):
    """how many entries of one point are outside the box (or not finite), and the first"""
    bad = [(i, v) for i, v in enumerate(vec) if not (math.isfinite(v) and lb[i] <= v <= ub[i])]
    return len(bad), (bad[0] if bad else None)


def points_h5(f):
    """every dataset named x in results.h5, as lists of points"""
    found = []

    def visit(name, obj):
        if name.split("/")[-1] == "x" and hasattr(obj, "shape") and len(obj.shape) in (1, 2):
            a = obj[()]
            rows = [list(map(float, a))] if a.ndim == 1 else [list(map(float, r)) for r in a]
            found.append(("/" + name, rows))
    f.visititems(visit)
    return found


def points_json(node, path="", found=None):
    """every array named x in results.json, as lists of points"""
    found = [] if found is None else found
    if isinstance(node, dict):
        for k, v in node.items():
            if k == "x" and isinstance(v, list):
                rows = v if (v and isinstance(v[0], list)) else [v]
                found.append((path + "/x", [[float("nan") if e is None else float(e) for e in r] for r in rows]))
            else:
                points_json(v, path + "/" + k, found)
    elif isinstance(node, list):
        for i, v in enumerate(node):
            points_json(v, "%s[%d]" % (path, i), found)
    return found


def all_rows(rundir):
    """anytime_all_id0.csv as (fx, recordable, site) per counted evaluation, in order"""
    p = os.path.join(rundir, "anytime_all_id0.csv")
    if not os.path.exists(p):
        return None
    rows = []
    for ln in read(p).splitlines()[1:]:
        t, n, fx, r, s = ln.split(",")
        rows.append((float(fx), int(r), int(s)))
    return rows


def check_case(outdir, name, method, ls, extra, tmax):
    import h5py
    d = os.path.join(outdir, name)
    run = os.path.join(d, "run")
    rc = int(read(os.path.join(d, "rc")).strip())
    out = read(os.path.join(d, "stdout"), "rb").decode("utf-8", "replace")
    err = read(os.path.join(d, "stderr"), "rb").decode("utf-8", "replace")
    errors = [l for l in err.splitlines() if "ERROR[" in l]
    tag = "%s (%s, <log_search> %d%s)" % (name, method, ls, ", HPCOPT_SHADE_NP0=%d" % NP0 if extra else "")
    print("--- " + tag)
    ok(rc == 0 and not errors, "%s: rc 0 and no ERROR line on stderr (rc %d%s)"
       % (name, rc, ", " + errors[0] if errors else ""))
    left = sorted(os.listdir(os.path.join(d, "cwd")))
    ok(left == ["benchmarks", "lib"], "%s: nothing written into the working directory (%s)" % (name, left))

    lb, ub = box_of(os.path.join(d, "input.xml"))
    want = LOG_LINE % (method, len(lb), 0)
    got = [l for l in out.splitlines() if l.startswith("* LOG SEARCH ENABLED")]
    if ls:
        ok(got == [want], "%s: stdout says '* LOG SEARCH ENABLED: ...' once, word for word (%d line(s)%s)"
           % (name, len(got), "" if got == [want] else ": %r" % got[:2]))
    else:
        ok(not got, "%s: no LOG SEARCH line in the normal variant (%d)" % (name, len(got)))
    np0_out = [l for l in out.splitlines() if l.strip().startswith("NP0 =")]
    logf = os.path.join(run, "logfile_id0")
    np0_log = [l for l in read(logf, "rb").decode("utf-8", "replace").splitlines()
               if l.startswith("NP0 =")] if os.path.exists(logf) else []
    if method == "shade":
        ok(np0_out == [NP0_LINE] and np0_log == [NP0_LINE],
           "%s: '%s' once on stdout and once in logfile_id0 (%d / %d)" % (name, NP0_LINE, len(np0_out),
                                                                          len(np0_log)))
    else:
        ok(not np0_out and not np0_log and "HPCOPT_SHADE_NP0" not in out,
           "%s: no NP0 line and no HPCOPT_SHADE_NP0 warning (the variable is not set for eSS)" % name)

    h5p, jsp = os.path.join(run, "results.h5"), os.path.join(run, "results.json")
    if not ok(os.path.exists(h5p) and os.path.exists(jsp), "%s: results.h5 and results.json written" % name):
        return None
    with open(jsp) as fh:
        j = json.load(fh)
    with h5py.File(h5p, "r") as f:
        a = f.attrs
        lsa = int(a["log_search"]) if "log_search" in a else None
        npa = int(a["shade_np0"]) if "shade_np0" in a else None
        jr = j.get("run", {})
        ok(lsa == ls and jr.get("log_search") == ls,
           "%s: log_search %d, the root attribute and run key (%r / %r)" % (name, ls, lsa, jr.get("log_search")))
        if method == "shade":
            ok(npa == NP0 and jr.get("shade_np0") == NP0,
               "%s: shade_np0 %d, the root attribute and run key (%r / %r)" % (name, NP0, npa, jr.get("shade_np0")))
        else:
            ok(npa is None and "shade_np0" not in jr, "%s: no shade_np0 on an eSS run (%r / %r)"
               % (name, npa, jr.get("shade_np0")))

        g = f["global"]
        gfx = float(g["fx"][()])
        rec = None
        if "worker_0" in f and "anytime" in f["worker_0"]:
            an = f["worker_0"]["anytime"]
            rec = {k: [v.item() for v in an[k][()]] for k in ("time", "n_eval", "fx")}
        ok(rec is not None and len(rec["fx"]) > 0,
           "%s: /worker_0/anytime is there and not empty (%s rows)" % (name, len(rec["fx"]) if rec else "no"))
        jw = (j.get("workers") or [{}])[0].get("anytime")
        ok(rec is not None and jw == rec, "%s: results.json workers[0].anytime holds the same rows" % name)
        if rec and rec["fx"]:
            ok(rec["fx"][-1] == gfx, "%s: the last anytime fx == /global/fx (%r / %r)" % (name, rec["fx"][-1], gfx))
            note("%d rows, the last at %.3f s (n_eval %d); /global/fx %r, /global/n_eval %d, totaltime %.3f s"
                 % (len(rec["fx"]), rec["time"][-1], rec["n_eval"][-1], gfx, int(g["n_eval"][()]),
                    float(g["totaltime"][()])))

        pts = points_h5(f)
    pts_j = points_json(j)
    nbad, first, total = 0, None, 0
    for where, rows in pts + pts_j:
        for r in rows:
            total += 1
            if len(r) != len(lb):
                nbad += 1
                first = first or (where, "a point of %d entries" % len(r))
                continue
            k, f1 = outside(r, lb, ub)
            if k:
                nbad += 1
                first = first or (where, "x[%d] = %r, box [%r, %r]" % (f1[0], f1[1], lb[f1[0]], ub[f1[0]]))
    ok(total > 0 and nbad == 0, "%s: every x in [lb, ub]: %d point(s) in %d h5 dataset(s) and %d json array(s)%s"
       % (name, total, len(pts), len(pts_j), "" if not nbad else "; %d outside, first %s: %s" % (nbad, first[0],
                                                                                              first[1])))

    p = subprocess.run([sys.executable, os.path.join(HERE, "check_anytime.py"), run,
                        "--stdout", os.path.join(d, "stdout"), "--require-equal", "--maxtime", str(tmax)],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    txt = p.stdout.decode("utf-8", "replace")
    ok(p.returncode == 0, "%s: check_anytime.py --require-equal passes (rc %d)" % (name, p.returncode))
    for ln in txt.splitlines():
        if ln.startswith("FAIL") or ln.startswith("      ") or not p.returncode == 0:
            print("        | " + ln)
    calls = sum(1 for l in out.splitlines() if "Call to local solver" in l)
    note("local searches: %d (stdout 'Call to local solver' lines)" % calls)
    return all_rows(run), rec


def do_check(outdir):
    if os.path.exists(os.path.join(outdir, "SKIP")):
        print("SKIP: %s" % read(os.path.join(outdir, "SKIP")).strip())
        return 0
    if not ok(os.path.exists(os.path.join(outdir, "BINARY")), "the run phase left its runs in %s" % outdir):
        return 1
    print("      binary: %s" % read(os.path.join(outdir, "BINARY")).strip())
    tmax = maxtime()
    got = {}
    for name, method, ls, extra in CASES:
        got[name] = check_case(outdir, name, method, ls, extra, tmax)
    print("--- the twins")
    for a, b in TWINS:
        ra, rb = got.get(a), got.get(b)
        if not (ra and rb and ra[0] is not None and rb[0] is not None):
            ok(False, "%s / %s: both instrumented (anytime_all_id0.csv) -- nothing to compare" % (a, b))
            continue
        ea, eb = ra[0], rb[0]

        def same(u, v):     # (fx, recordable, site); a failed evaluation's NaN equals the other's NaN
            return u[1:] == v[1:] and (u[0] == v[0] or (math.isnan(u[0]) and math.isnan(v[0])))
        common = 0
        while common < min(len(ea), len(eb)) and same(ea[common], eb[common]):
            common += 1
        ok(common >= SHARED_EVALS,
           "%s / %s: the first %d evaluations are the same costs in the same order (the same draws, "
           "evaluated at the same natural points): they agree on %d" % (a, b, SHARED_EVALS, common))
        pa = [(n, fx) for n, fx in zip(ra[1]["n_eval"], ra[1]["fx"]) if n <= SHARED_EVALS]
        pb = [(n, fx) for n, fx in zip(rb[1]["n_eval"], rb[1]["fx"]) if n <= SHARED_EVALS]
        ok(pa and pa == pb, "%s / %s: so are their records over them (%d rows)" % (a, b, len(pa)))
    print("\n%s: %d checks, %d failed" % ("PASSED" if not FAILS else "FAILED", CHECKS[0], len(FAILS)))
    return 1 if FAILS else 0


def main(argv):
    if len(argv) >= 4 and argv[1] == "run":
        return do_run(os.path.abspath(argv[2]), argv[3:])
    if len(argv) == 3 and argv[1] == "check":
        return do_check(os.path.abspath(argv[2]))
    print(__doc__.split("\n\n")[0])
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
